#!/usr/bin/env python3
"""verify_all.py -- PC-4908 (PC-004908) exact verifier.

Standalone, stdlib-only, zero-network, single-threaded.
All arithmetic is exact (fractions.Fraction and Gaussian rationals).
The only irrational number used (ln 2) is enclosed in a proved rational interval.

Run:  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py

Sections
  A  CODATA 2022 constants (consistency of the NIST values used).
  B  Theorem 1 (zero trace of a spin-vector operator on a spin-complete space),
     checked in an exact 2-electron / 3-orbital full-CI space, including a
     spin-complete subspace built from complex (unitary-rotated) orbitals.
  C  Proposition 2 (exact two-multiplet S0/T1 model): S0 and the SO-active T1
     component have equal and opposite PV shifts; zero-sum over the 4 states.
  D  Theorem 3 (antisymmetric second-order PV flux between spin-free clusters).
  E  Lemma 4 (vibrational averaging): exact harmonic-oscillator moments.
  F  Audit of published vertical PV shifts with opposite signs; Delta-nu in Hz.
  G  Line-width obstruction: CH2ICl A-band data (SHA-256 pinned), FWHM lower
     bound, Cramer-Rao photon-number lower bound.
  M  Negative controls: >= 8 mutations; every one must be detected.
"""
import copy
import hashlib
from fractions import Fraction as Fr
from itertools import combinations


# ----------------------------------------------------------------------------
# Exact Gaussian-rational numbers
# ----------------------------------------------------------------------------
class C:
    __slots__ = ("r", "i")

    def __init__(self, r=0, i=0):
        self.r = Fr(r)
        self.i = Fr(i)

    def __add__(self, o):
        o = cc(o)
        return C(self.r + o.r, self.i + o.i)

    __radd__ = __add__

    def __sub__(self, o):
        o = cc(o)
        return C(self.r - o.r, self.i - o.i)

    def __rsub__(self, o):
        return cc(o) - self

    def __mul__(self, o):
        o = cc(o)
        return C(self.r * o.r - self.i * o.i, self.r * o.i + self.i * o.r)

    __rmul__ = __mul__

    def __neg__(self):
        return C(-self.r, -self.i)

    def conj(self):
        return C(self.r, -self.i)

    def __truediv__(self, o):
        o = cc(o)
        d = o.r * o.r + o.i * o.i
        n = self * o.conj()
        return C(n.r / d, n.i / d)

    def iszero(self):
        return self.r == 0 and self.i == 0

    def __eq__(self, o):
        o = cc(o)
        return self.r == o.r and self.i == o.i

    def __hash__(self):
        return hash((self.r, self.i))

    def __repr__(self):
        return "(%s%s%si)" % (self.r, "-" if self.i < 0 else "+", abs(self.i))


def cc(x):
    return x if isinstance(x, C) else C(x, 0)


ZERO = C(0)
I = C(0, 1)


def mat(n, m=None):
    m = n if m is None else m
    return [[C(0) for _ in range(m)] for _ in range(n)]


def matmul(A, B):
    n, k, m = len(A), len(B), len(B[0])
    R = mat(n, m)
    for a in range(n):
        Ra = R[a]
        Aa = A[a]
        for b in range(k):
            x = Aa[b]
            if x.iszero():
                continue
            Bb = B[b]
            for c in range(m):
                if not Bb[c].iszero():
                    Ra[c] = Ra[c] + x * Bb[c]
    return R


def dagger(A):
    return [[A[j][i].conj() for j in range(len(A))] for i in range(len(A[0]))]


def trace(A):
    t = C(0)
    for k in range(len(A)):
        t = t + A[k][k]
    return t


def is_hermitian(A):
    n = len(A)
    return all(A[i][j] == A[j][i].conj() for i in range(n) for j in range(n))


def vdot(u, v):  # <u|v>
    s = C(0)
    for a, b in zip(u, v):
        s = s + a.conj() * b
    return s


def matvec(A, v):
    return [sum((A[i][j] * v[j] for j in range(len(v))), C(0)) for i in range(len(A))]


def solve_exact(G, X):
    """Return G^{-1} X by exact Gauss-Jordan elimination (G invertible)."""
    n = len(G)
    A = [list(G[i]) + list(X[i]) for i in range(n)]
    for col in range(n):
        piv = next(r for r in range(col, n) if not A[r][col].iszero())
        A[col], A[piv] = A[piv], A[col]
        p = A[col][col]
        A[col] = [x / p for x in A[col]]
        for r in range(n):
            if r != col and not A[r][col].iszero():
                f = A[r][col]
                A[r] = [a - f * b for a, b in zip(A[r], A[col])]
    return [row[n:] for row in A]


# ----------------------------------------------------------------------------
# Exact decimal formatting (deterministic, no floats)
# ----------------------------------------------------------------------------
def sci(x, sig=4):
    x = Fr(x)
    if x == 0:
        return "0"
    s = "-" if x < 0 else ""
    x = abs(x)
    e = 0
    while x >= 10:
        x /= 10
        e += 1
    while x < 1:
        x *= 10
        e -= 1
    q = x * 10 ** (sig - 1)
    n = q.numerator // q.denominator
    if 2 * (q - n) >= 1:
        n += 1
    if n >= 10 ** sig:
        n //= 10
        e += 1
    d = str(n)
    return "%s%s.%se%+03d" % (s, d[0], d[1:], e)


# ----------------------------------------------------------------------------
# Configuration (inputs). Mutations perturb copies of this dictionary.
# ----------------------------------------------------------------------------
BASE = {
    # --- A: CODATA 2022 (read from physics.nist.gov on 2026-12-31) ---------
    "Eh_over_h_Hz": Fr("6.5796839204999e15"),      # u = 0.0000000000072e15
    "Eh_over_h_unc": Fr("0.0000000000072e15"),
    "Eh_in_eV": Fr("27.211386245981"),             # u = 0.000000000030
    "Eh_in_eV_unc": Fr("0.000000000030"),
    "e_C": Fr("1.602176634e-19"),                  # exact
    "h_Js": Fr("6.62607015e-34"),                  # exact
    "c_ms": Fr(299792458),                         # exact
    "NA": Fr("6.02214076e23"),                     # exact
    # --- B/C/D: model operators (spin-free spatial parts) ------------------
    "pv_scalar": Fr(0),          # spin-scalar admixture in H_PV (must be 0)
    "so_imag": True,             # T-even SO: imaginary-antisymmetric spatial part
    "model_states": ("g", "e", "u1", "u2"),  # eigenstates summed in Prop. 2
    "Delta": Fr(3),
    "flux_abs_den": False,       # use |E_M - E_N| in flux (wrong) if True
    # --- E ------------------------------------------------------------------
    "q2_shift": Fr(1, 2),        # <q^2>_v = v + q2_shift
    # --- F: Delta-nu prefactor ----------------------------------------------
    "dnu_factor": 2,
    "flip_CHFClI_1a": False,
    # --- G ------------------------------------------------------------------
    "spectrum_tamper": False,
    "ln2_hi": Fr(6932, 10000),
}


# ============================================================================
# Section A: constants
# ============================================================================
def check_A(cfg, log):
    ok = True
    e_over_h = cfg["e_C"] / cfg["h_Js"]                      # Hz per eV, exact
    prod = cfg["Eh_in_eV"] * e_over_h
    # combined standard uncertainty (linear sum, conservative)
    tol = cfg["Eh_in_eV_unc"] * e_over_h + cfg["Eh_over_h_unc"]
    diff = abs(prod - cfg["Eh_over_h_Hz"])
    ok_A1 = diff <= tol
    log.append(("A1", ok_A1, "Eh/h = (Eh in eV)*(e/h) within u: |diff|=%s Hz, tol=%s Hz"
                % (sci(diff, 3), sci(tol, 3))))
    ok_A2 = sci(e_over_h, 10) == "2.417989242e+14"
    log.append(("A2", ok_A2, "e/h (exact) = %s Hz per eV" % sci(e_over_h, 12)))
    return ok and ok_A1 and ok_A2


# ============================================================================
# Section B: full-CI machinery (2 electrons, K spatial orbitals)
# ============================================================================
K = 3
NSO = 2 * K   # spin-orbital p = 2*o + s, s=0 alpha (up), s=1 beta (down)
DETS = list(combinations(range(NSO), 2))
DIDX = {d: n for n, d in enumerate(DETS)}

HALF = Fr(1, 2)
SX = [[C(0), C(HALF)], [C(HALF), C(0)]]
SY = [[C(0), C(0, -HALF)], [C(0, HALF), C(0)]]
SZ = [[C(HALF), C(0)], [C(0), C(-HALF)]]
SPIN = (SX, SY, SZ)


def apply_pq(p, q, det):
    """a_p^dagger a_q |det>  ->  (sign, newdet) or None."""
    if q not in det:
        return None
    lst = list(det)
    pos = lst.index(q)
    sign = -1 if pos % 2 else 1
    lst.pop(pos)
    if p in lst:
        return None
    n_less = sum(1 for x in lst if x < p)
    sign *= -1 if n_less % 2 else 1
    lst.append(p)
    return sign, tuple(sorted(lst))


def many_body(h):
    """N-electron matrix of the one-body operator sum_pq h[p][q] a_p^+ a_q."""
    n = len(DETS)
    M = mat(n)
    for j, d in enumerate(DETS):
        for p in range(NSO):
            for q in range(NSO):
                if h[p][q].iszero():
                    continue
                r = apply_pq(p, q, d)
                if r is None:
                    continue
                s, nd = r
                i = DIDX[nd]
                M[i][j] = M[i][j] + h[p][q] * s
    return M


def spin_vector_op(Ks, scalar=None, imag=True):
    """h = sum_k A_k (x) s_k  (+ optional spin-scalar S (x) 1).
    imag=True : A_k = i*K_k with K_k real antisymmetric (T-even, Hermitian).
    imag=False: A_k = K_k^sym real symmetric (T-odd, Hermitian) -- mutation.
    """
    h = mat(NSO)
    for k in range(3):
        Kk = Ks[k]
        for o1 in range(K):
            for o2 in range(K):
                if imag:
                    a = C(0, Kk[o1][o2])
                else:
                    a = C(abs(Kk[o1][o2]) + (1 if o1 == o2 else 0))
                for s1 in range(2):
                    for s2 in range(2):
                        v = a * SPIN[k][s1][s2]
                        if not v.iszero():
                            p, q = 2 * o1 + s1, 2 * o2 + s2
                            h[p][q] = h[p][q] + v
    if scalar is not None:
        for o1 in range(K):
            for o2 in range(K):
                v = C(scalar[o1][o2])
                if not v.iszero():
                    for s in range(2):
                        h[2 * o1 + s][2 * o2 + s] = h[2 * o1 + s][2 * o2 + s] + v
    return h


def antisym(a, b, c):
    return [[Fr(0), Fr(a), Fr(b)], [Fr(-a), Fr(0), Fr(c)], [Fr(-b), Fr(-c), Fr(0)]]


# spatial parts (arbitrary exact rationals; no physical meaning beyond structure)
K_SO = (antisym(Fr(3, 7), Fr(-1, 5), Fr(2, 9)),
        antisym(Fr(-2, 3), Fr(1, 4), Fr(5, 11)),
        antisym(Fr(1, 6), Fr(4, 13), Fr(-3, 8)))
K_PV = (antisym(Fr(1, 3), Fr(2, 5), Fr(-1, 7)),
        antisym(Fr(5, 9), Fr(-3, 10), Fr(1, 2)),
        antisym(Fr(-4, 7), Fr(1, 11), Fr(2, 3)))
S_SCALAR = [[Fr(1), Fr(1, 2), Fr(0)], [Fr(1, 2), Fr(-1, 3), Fr(1, 5)], [Fr(0), Fr(1, 5), Fr(2, 7)]]


def build_ops(cfg):
    sc = None
    if cfg["pv_scalar"] != 0:
        sc = [[cfg["pv_scalar"] * x for x in row] for row in S_SCALAR]
    hPV = spin_vector_op(K_PV, scalar=sc, imag=True)
    hSO = spin_vector_op(K_SO, imag=cfg["so_imag"])
    return many_body(hPV), many_body(hSO)


def build_S2():
    """Total S^2 = S_- S_+ + S_z^2 + S_z in the determinant basis."""
    hp = mat(NSO)
    hm = mat(NSO)
    hz = mat(NSO)
    for o in range(K):
        hp[2 * o][2 * o + 1] = C(1)        # a+_{o,alpha} a_{o,beta}
        hm[2 * o + 1][2 * o] = C(1)
        hz[2 * o][2 * o] = C(HALF)
        hz[2 * o + 1][2 * o + 1] = C(-HALF)
    Sp, Sm, Sz = many_body(hp), many_body(hm), many_body(hz)
    A = matmul(Sm, Sp)
    B = matmul(Sz, Sz)
    n = len(DETS)
    return [[A[i][j] + B[i][j] + Sz[i][j] for j in range(n)] for i in range(n)]


def unit(d):
    v = [C(0) for _ in DETS]
    v[DIDX[d]] = C(1)
    return v


def rotated_config_space(U, occ):
    """Span of the 4 determinants of the open-shell configuration occ=(o1,o2)
    built from rotated spatial orbitals phi'_o = sum_r U[r][o] phi_r
    (same rotation for both spins: a spin-free unitary)."""
    def so_coeffs(o, s):
        c = [C(0) for _ in range(NSO)]
        for r in range(K):
            c[2 * r + s] = U[r][o]
        return c

    vecs = []
    o1, o2 = occ
    for s1 in range(2):
        for s2 in range(2):
            a = so_coeffs(o1, s1)
            b = so_coeffs(o2, s2)
            v = [C(0) for _ in DETS]
            for n, (p, q) in enumerate(DETS):
                v[n] = a[p] * b[q] - a[q] * b[p]
            vecs.append(v)
    return vecs


def subspace_trace(V, vecs):
    """Tr(P V) for P the orthogonal projector onto span(vecs): Tr(G^{-1} X)."""
    m = len(vecs)
    G = [[vdot(vecs[i], vecs[j]) for j in range(m)] for i in range(m)]
    Vv = [matvec(V, v) for v in vecs]
    X = [[vdot(vecs[i], Vv[j]) for j in range(m)] for i in range(m)]
    return trace(solve_exact(G, X))


def check_B(cfg, log, cache):
    PV, SO = cache["ops"]
    ok = True
    # B1 Hermiticity
    b1 = is_hermitian(PV) and is_hermitian(SO)
    log.append(("B1", b1, "H_PV and H_SO full-CI matrices (%d x %d) are Hermitian" % (len(DETS), len(DETS))))
    # B2 Theorem 1 on the full CI space
    t = trace(PV)
    b2 = t.iszero()
    log.append(("B2", b2, "Theorem 1: Tr(H_PV) over full CI space = %s" % (t,)))
    # B3 Theorem 1 on a spin-complete subspace built from complex orbitals
    U = [[C(Fr(3, 5)), C(Fr(-4, 5)), C(0)],
         [C(Fr(4, 5)), C(Fr(3, 5)), C(0)],
         [C(0), C(0), C(1)]]
    R2 = [[C(1), C(0), C(0)],
          [C(0), C(Fr(5, 13)), C(Fr(-12, 13))],
          [C(0), C(Fr(12, 13)), C(Fr(5, 13))]]
    Ph = [[C(Fr(3, 5), Fr(4, 5)), C(0), C(0)],
          [C(0), C(Fr(5, 13), Fr(-12, 13)), C(0)],
          [C(0), C(0), C(Fr(8, 17), Fr(15, 17))]]
    Uc = matmul(Ph, matmul(U, R2))          # exact unitary, genuinely complex (phases act first)
    uu = matmul(dagger(Uc), Uc)
    unitary = all(uu[i][j] == (C(1) if i == j else C(0)) for i in range(K) for j in range(K))
    vecs = rotated_config_space(Uc, (0, 1))
    tr_sc = subspace_trace(PV, vecs)
    diag_nonzero = any(not (vdot(v, matvec(PV, v)) / vdot(v, v)).iszero() for v in vecs)
    b3 = unitary and tr_sc.iszero() and diag_nonzero
    log.append(("B3", b3, "Theorem 1 on spin-complete span of 4 determinants of complex rotated orbitals: "
                "trace = %s (single-determinant diagonals nonzero: %s)" % (tr_sc, diag_nonzero)))
    # B4 necessity: a single determinant of complex orbitals is NOT spin-complete -> nonzero
    t1 = subspace_trace(PV, vecs[:1])
    b4 = not t1.iszero()
    log.append(("B4", b4, "Control: 1-dim (spin-incomplete) subspace gives nonzero trace %s" % sci(t1.r, 6)))
    # B5 spin structure: S0 diagonal zero; T1 internal block zero (orbital quenching)
    S2 = build_S2()
    S0 = unit((0, 1))                     # |0a 0b>
    Tp = unit((0, 2))                     # |0a 1a>
    Tm = unit((1, 3))                     # |0b 1b>
    T0 = None
    for sg in (1, -1):
        v = unit((0, 3))
        w = unit((1, 2))
        cand = [a + b * sg for a, b in zip(v, w)]
        if matvec(S2, cand) == [x * 2 for x in cand]:
            T0 = cand
    trip = [Tp, T0, Tm]
    trip_ok = T0 is not None and all(matvec(S2, t) == [x * 2 for x in t] for t in trip)
    sing_ok = all(x.iszero() for x in matvec(S2, S0))
    zero_S0 = vdot(S0, matvec(PV, S0)).iszero() and vdot(S0, matvec(SO, S0)).iszero()
    zero_TT = all(vdot(a, matvec(Op, b)).iszero() for Op in (PV, SO) for a in trip for b in trip)
    coupl = any(not vdot(t, matvec(PV, S0)).iszero() for t in trip) and \
        any(not vdot(t, matvec(SO, S0)).iszero() for t in trip)
    b5 = trip_ok and sing_ok and zero_S0 and zero_TT and coupl
    log.append(("B5", b5, "S^2 eigen-check of S0/T1; <S0|V|S0>=0, <T1|V|T1>=0 (3x3 block), S0-T1 coupling nonzero "
                "[%s,%s,%s,%s,%s]" % (trip_ok, sing_ok, zero_S0, zero_TT, coupl)))
    return ok and b1 and b2 and b3 and b4 and b5


# ============================================================================
# Section C: exact two-multiplet model (Proposition 2)
# ============================================================================
def check_C(cfg, log):
    D = cfg["Delta"]
    a = [Fr(4, 3), Fr(4, 3), Fr(2, 3)]          # |a| = 2
    b = [Fr(1, 5), Fr(-2, 7), Fr(3, 11)]        # arbitrary PV coupling vector
    na2 = sum(x * x for x in a)
    H = [[Fr(0)] + a] + [[a[k]] + [D if j == k else Fr(0) for j in range(3)] for k in range(3)]
    B = [[Fr(0)] + b] + [[b[k]] + [Fr(0)] * 3 for k in range(3)]
    ah = [x / 2 for x in a]                     # unit vector a/|a| (|a|=2)
    vecs = {
        "g": ([Fr(2)] + [-x for x in ah], Fr(-1)),
        "e": ([Fr(1)] + [2 * x for x in ah], Fr(4)),
        "u1": ([Fr(0), Fr(1), Fr(-1), Fr(0)], Fr(3)),
        "u2": ([Fr(0), Fr(1), Fr(1), Fr(-4)], Fr(3)),
    }

    def mv(M, v):
        return [sum(M[i][j] * v[j] for j in range(4)) for i in range(4)]

    def dot(u, v):
        return sum(x * y for x, y in zip(u, v))

    eig_ok = all(mv(H, v) == [lam * x for x in v] for v, lam in vecs.values())
    orth = all(dot(vecs[p][0], vecs[q][0]) == 0 for p in vecs for q in vecs if p < q)
    log.append(("C1", eig_ok and orth, "4x4 model (Delta=%s, |a|=2): eigenpairs E=-1,4,3,3 exact and orthogonal" % D))
    # degenerate pair: PV block must vanish (first-order degenerate PT)
    blk = [[dot(vecs[p][0], mv(B, vecs[q][0])) for q in ("u1", "u2")] for p in ("u1", "u2")]
    blk_ok = all(x == 0 for r in blk for x in r)
    shifts = {k: dot(v, mv(B, v)) / dot(v, v) for k, (v, _) in vecs.items()}
    ab = dot(a, b)
    root = Fr(5)                                # sqrt(Delta^2 + 4|a|^2) for Delta=3,|a|=2
    root_ok = root * root == D * D + 4 * na2
    formula_ok = root_ok and shifts["g"] == -2 * ab / root and shifts["e"] == 2 * ab / root
    total = sum(shifts[k] for k in cfg["model_states"])
    zs_ok = total == 0
    log.append(("C2", blk_ok, "PV block on degenerate T1-perp pair = 0  -> shifts(u1,u2) = %s, %s"
                % (shifts["u1"], shifts["u2"])))
    log.append(("C3", formula_ok, "E_PV(g) = -2a.b/sqrt(D^2+4|a|^2) = %s ; E_PV(e) = %s = -E_PV(g)"
                % (shifts["g"], shifts["e"])))
    log.append(("C4", zs_ok, "Zero-sum over states %s : %s" % (",".join(cfg["model_states"]), total)))
    # perturbative limit: exact/pert ratio^2 = D^2/(D^2+4 t^2 |a|^2) -> 1, with |1-ratio| <= 2 t^2 |a|^2 / D^2
    lim_ok = True
    for t in (Fr(1, 10), Fr(1, 100), Fr(1, 1000)):
        x = 4 * t * t * na2 / (D * D)
        r2 = 1 / (1 + x)                        # ratio^2, ratio in (0,1]
        lo = 1 - x / 2                          # claim ratio >= 1 - x/2  <=> ratio^2 >= (1-x/2)^2 (lo>0)
        lim_ok = lim_ok and lo > 0 and r2 >= lo * lo and r2 <= 1
    log.append(("C5", lim_ok, "Exact shift / 2nd-order shift = D/sqrt(D^2+4t^2|a|^2) in [1-2t^2|a|^2/D^2, 1] for t=0.1,0.01,0.001"))
    # Delta-nu for the S0 -> T1(SO-active) line, model units
    dnu_e = 2 * (shifts["e"] - shifts["g"])
    log.append(("C6", dnu_e == -4 * shifts["g"], "S0->T1(a) : h*Dnu = 2(E_e-E_g) = -4 E_g = %s (twice the ground-only value)" % dnu_e))
    return eig_ok and orth and blk_ok and formula_ok and zs_ok and lim_ok and dnu_e == -4 * shifts["g"]


# ============================================================================
# Section D: antisymmetric second-order PV flux (Theorem 3)
# ============================================================================
def check_D(cfg, log, cache):
    PV, SO = cache["ops"]
    eps = [Fr(0), Fr(7, 5), Fr(10, 3)]
    clusters = {}
    for n, d in enumerate(DETS):
        conf = tuple(sorted(p // 2 for p in d))
        clusters.setdefault(conf, []).append(n)
    confs = sorted(clusters)
    E = {c: sum(eps[o] for o in c) for c in confs}
    distinct = len(set(E.values())) == len(confs)
    spin_complete = all(len(clusters[c]) == (1 if c[0] == c[1] else 4) for c in confs)
    # within-cluster blocks
    inner_pv0 = all(sum((PV[i][i] for i in clusters[c]), C(0)).iszero() for c in confs)
    inner_so0 = all(SO[i][j].iszero() for c in confs for i in clusters[c] for j in clusters[c])

    def F(M, N):
        s = C(0)
        for i in clusters[M]:
            for j in clusters[N]:
                s = s + PV[i][j] * SO[j][i]
        den = E[M] - E[N]
        if cfg["flux_abs_den"]:
            den = abs(den)
        return 2 * s.r / den

    Fm = {(M, N): F(M, N) for M in confs for N in confs if M != N}
    anti = all(Fm[(M, N)] == -Fm[(N, M)] for M in confs for N in confs if M != N)
    S = {M: sum((PV[i][i] for i in clusters[M]), C(0)).r + sum(Fm[(M, N)] for N in confs if N != M) for M in confs}
    tot = sum(S.values())
    gs = min(confs, key=lambda c: E[c])
    opp = [M for M in confs if S[M] * S[gs] < 0]
    log.append(("D1", distinct and spin_complete, "6 spin-free clusters (configurations) with distinct energies; each spin-complete"))
    log.append(("D2", inner_pv0 and inner_so0, "Tr(P_M H_PV P_M)=0 for all M (Thm 1); P_M H_SO P_M = 0 (orbital quenching)"))
    log.append(("D3", anti, "Flux antisymmetry F_MN = -F_NM for all 30 ordered pairs"))
    log.append(("D4", tot == 0, "Sum over clusters of second-order PV shifts S_M = %s" % tot))
    log.append(("D5", S[gs] != 0 and len(opp) > 0,
                "Ground cluster %s: S = %s ; clusters of opposite sign: %s" % (gs, sci(S[gs], 6), opp)))
    for M in confs:
        log.append(("  ", True, "  S%s = %s" % (M, sci(S[M], 6))))
    return distinct and spin_complete and inner_pv0 and inner_so0 and anti and tot == 0 and S[gs] != 0 and len(opp) > 0


# ============================================================================
# Section E: harmonic-oscillator moments (Lemma 4)
# ============================================================================
def check_E(cfg, log):
    # dimensionless q = (a + a^dagger)/sqrt(2).  q^2 = (a+a^+)^2/2: its diagonal elements and the
    # squared moduli of its off-diagonal elements are rational, so <q^2>_v and <q^4>_v are exact.
    def q2_elem(n):
        # diagonal element <n|q^2|n> = <n|(a+a^+)^2|n>/2 = (2n+1)/2 (exact)
        return Fr(2 * n + 1, 2)

    ok = True
    rows = []
    for v in range(0, 6):
        q2 = q2_elem(v)
        # <v|q^4|v> = sum_m |<m|q^2|v>|^2 ; |<v+-2|q^2|v>|^2 = (v+1)(v+2)/4 , v(v-1)/4 (rational squares)
        q4 = q2 * q2 + Fr((v + 1) * (v + 2), 4) + Fr(v * (v - 1), 4)
        claim2 = v + cfg["q2_shift"]
        claim4 = Fr(6 * v * v + 6 * v + 3, 4)
        ok = ok and q2 == claim2 and q4 == claim4
        rows.append("v=%d:<q2>=%s,<q4>=%s" % (v, q2, q4))
    log.append(("E1", ok, "Harmonic moments <q^2>_v = v+1/2, <q^4>_v = (6v^2+6v+3)/4 : " + "; ".join(rows[:3]) + " ..."))
    # Lemma 4 corollary for the quadratic model E(q) = c0 + c2 q^2 (+ odd terms):
    # sign of <E>_v equals sign of c0  iff  |c0| > |c2| (v+1/2) when signs of c0,c2 differ.
    c0, c2 = Fr(-1), Fr(3, 10)
    keep = [v for v in range(6) if (c0 + c2 * (v + Fr(1, 2))) < 0]
    ok2 = keep == [0, 1, 2]
    log.append(("E2", ok2, "Example c0=-1, c2=+3/10: sign kept for v in %s, lost for v>=3" % keep))
    return ok and ok2


# ============================================================================
# Section F: audit of published vertical PV shifts (values in hartree)
# ============================================================================
# Sources: [K22] Kuroda, Oho, Senami, Sunaga, arXiv:2108.01228v1 = PRA 105, 012820 (2022), Table X (FFPT).
#          [K23] Kuroda, Sunaga, Senami, arXiv:2211.12010v2 = JPSJ 92, 124301 (2023), Tables I-III (FFPT totals),
#                excitation energies quoted in Sec. IV.B.
AUDIT = [
    # (label, source, E_g, E_e, excitation energy eV or None)
    ("CHFClBr GS->1a", "K23 Tab.I", "-5.10e-18", "2.15e-16", "4.960"),
    ("CHFClI  GS->1a", "K23 Tab.II", "-4.32e-17", "9.16e-16", "3.667"),
    ("CHFBrI  GS->1a", "K23 Tab.III", "-8.91e-17", "8.60e-16", "3.577"),
    ("CHFBrI  GS->2a", "K23 Tab.III", "-8.91e-17", "1.26e-15", "3.578"),
    ("H2S2 90deg GS->ES1b", "K22 Tab.X", "-1.38e-18", "3.72e-16", None),
    ("H2Se2 90deg GS->ES1a", "K22 Tab.X", "-8.10e-17", "2.20e-14", None),
    ("H2Te2 90deg GS->ES1b", "K22 Tab.X", "-2.23e-15", "2.36e-13", None),
    ("H2Te2 45deg GS->ES1b", "K22 Tab.X", "-2.72e-14", "3.14e-14", None),
    ("H2O2 115deg GS->ES1a", "K22 Tab.X", "4.08e-19", "-2.11e-19", None),
]
# Claimed results (printed in README.md), 4 significant digits, Hz
CLAIM_DNU = {
    "CHFClBr GS->1a": "2.896e+00",
    "CHFClI  GS->1a": "1.262e+01",
    "CHFBrI  GS->1a": "1.249e+01",
    "CHFBrI  GS->2a": "1.775e+01",
    "H2S2 90deg GS->ES1b": "4.913e+00",
    "H2Se2 90deg GS->ES1a": "2.906e+02",
    "H2Te2 90deg GS->ES1b": "3.135e+03",
    "H2Te2 45deg GS->ES1b": "7.711e+02",
    "H2O2 115deg GS->ES1a": "-8.146e-03",
}


def audit_rows(cfg):
    rows = []
    for lab, src, g, e, ex in AUDIT:
        Eg, Ee = Fr(g), Fr(e)
        if cfg["flip_CHFClI_1a"] and lab.startswith("CHFClI"):
            Ee = -Ee
        dnu = cfg["dnu_factor"] * (Ee - Eg) * cfg["Eh_over_h_Hz"]
        nu = Fr(ex) * cfg["e_C"] / cfg["h_Js"] if ex else None
        rows.append((lab, src, Eg, Ee, dnu, nu))
    return rows


def check_F(cfg, log, cache):
    ok = True
    rows = audit_rows(cfg)
    cache["audit"] = rows
    for lab, src, Eg, Ee, dnu, nu in rows:
        opp = Eg * Ee < 0
        add = abs(Ee - Eg) == abs(Ee) + abs(Eg)        # magnitudes add  <=> opposite signs
        claim = sci(dnu, 4) == CLAIM_DNU[lab]
        good = opp and add and claim
        ok = ok and good
        extra = ""
        if nu is not None:
            extra = " ; nu=%s Hz ; Dnu/nu=%s" % (sci(nu, 5), sci(dnu / nu, 3))
        ratio = (Ee - Eg) / (-Eg)
        log.append(("F", good, "%-22s [%s] Eg=%s Ee=%s  Dnu=2(Ee-Eg)/h=%s Hz ; (Ee-Eg)/(-Eg)=%s%s"
                    % (lab, src, sci(Eg, 3), sci(Ee, 3), sci(dnu, 4), sci(ratio, 3), extra)))
    return ok


# ============================================================================
# Section G: A-band width of CH2ICl (proxy for C-I n->sigma* upper states)
# ============================================================================
# Verbatim bytes of CH2ICl_Rattigan(1997)_298K_235-390nm(meas).txt, MPI-Mainz UV/VIS Spectral Atlas
# (data of Rattigan, Shallcross, Cox, J. Chem. Soc. Faraday Trans. 93, 2839 (1997), doi:10.1039/A701529A).
SPECTRUM_BYTES = (
    b"235\t1.951e-19\r\n240\t3.060e-19\r\n245\t4.404e-19\r\n250\t6.084e-19\r\n255\t8.075e-19\r\n"
    b"260\t1.004e-18\r\n265\t1.152e-18\r\n270\t1.206e-18\r\n275\t1.145e-18\r\n280\t9.878e-19\r\n"
    b"285\t7.785e-19\r\n290\t5.654e-19\r\n295\t3.862e-19\r\n300\t2.519e-19\r\n305\t1.631e-19\r\n"
    b"310\t1.071e-19\r\n315\t7.012e-20\r\n320\t4.687e-20\r\n325\t3.149e-20\r\n330\t2.083e-20\r\n"
    b"335\t1.363e-20\r\n340\t8.770e-21\r\n345\t5.450e-21\r\n350\t3.240e-21\r\n355\t2.170e-21\r\n"
    b"360\t1.330e-21\r\n365\t8.100e-22\r\n370\t4.800e-22\r\n375\t2.700e-22\r\n380\t1.700e-22\r\n"
    b"385\t8.000e-23\r\n390\t6.000e-23\r\n"
)
SPECTRUM_SHA256 = "cf385ad244784b32f2093251f084fb1aa124403ee2651734d15e039eb1c514f6"


def ln2_lower_upper(nterms=40):
    """ln 2 = sum_{k>=1} 1/(k 2^k); tail after n terms <= 1/((n+1) 2^n)."""
    s = sum(Fr(1, k * 2 ** k) for k in range(1, nterms + 1))
    return s, s + Fr(1, (nterms + 1) * 2 ** nterms)


def check_G(cfg, log, cache):
    data = SPECTRUM_BYTES
    if cfg["spectrum_tamper"]:
        data = data.replace(b"285\t7.785e-19", b"285\t5.785e-19")
    h = hashlib.sha256(data).hexdigest()
    g1 = h == SPECTRUM_SHA256
    log.append(("G1", g1, "SHA-256 of embedded Rattigan(1997) 298 K CH2ICl data = %s" % h[:16]))
    pts = []
    for line in data.decode("ascii").split("\r\n"):
        if line:
            w, s = line.split("\t")
            pts.append((Fr(w), Fr(s)))
    peak = max(pts, key=lambda p: p[1])
    half = peak[1] / 2
    above = [p for p in pts if p[1] >= half]
    contiguous = [p[0] for p in above] == [Fr(x) for x in range(int(above[0][0]), int(above[-1][0]) + 1, 5)]
    lo_nm, hi_nm = above[0][0], above[-1][0]
    g2 = peak == (Fr(270), Fr("1.206e-18")) and (lo_nm, hi_nm) == (Fr(250), Fr(285)) and contiguous
    c = cfg["c_ms"]
    W = c / (lo_nm * Fr(1, 10 ** 9)) - c / (hi_nm * Fr(1, 10 ** 9))   # Hz, lower bound on FWHM
    Wcm = Fr(10 ** 7) / lo_nm - Fr(10 ** 7) / hi_nm
    log.append(("G2", g2, "Peak %s cm^2 at %s nm; samples >= half-max form contiguous run %s-%s nm" %
                (sci(peak[1], 4), peak[0], lo_nm, hi_nm)))
    log.append(("G3", g2, "FWHM >= c/250nm - c/285nm = %s Hz = %s cm^-1" % (sci(W, 4), sci(Wcm, 4))))
    # ln 2 enclosure
    l_lo, l_hi = ln2_lower_upper()
    g4 = Fr(6931, 10000) < l_lo and l_hi < cfg["ln2_hi"]
    log.append(("G4", g4, "ln 2 in [%s, %s + %s] (40-term series + tail bound); used upper bound %s" %
                (sci(l_lo, 12), sci(l_lo, 12), sci(l_hi - l_lo, 3), cfg["ln2_hi"])))
    # Cramer-Rao: Gaussian profile, FWHM >= W, N events: std(centre) >= sigma/sqrt(N), sigma = FWHM/sqrt(8 ln2)
    # To resolve Dnu at 1 sigma: N >= FWHM^2/(8 ln2 Dnu^2) >= W^2/(8 ln2_hi Dnu^2)
    rows = cache["audit"]
    dnu = next(r[4] for r in rows if r[0].startswith("CHFClI"))
    Nmin = W * W / (8 * cfg["ln2_hi"] * dnu * dnu)
    mol = Nmin / cfg["NA"]
    g5 = sci(Nmin, 4) == "2.455e+25" and sci(mol, 4) == "4.076e+01"
    log.append(("G5", g5, "CHFClI GS->1a with CH2ICl-like band: N_events >= %s (= %s mol) for 1-sigma Dnu=%s Hz" %
                (sci(Nmin, 4), sci(mol, 4), sci(dnu, 4))))
    ratio = dnu / W
    log.append(("G6", ratio < Fr(1, 10 ** 12), "Dnu/FWHM <= %s" % sci(ratio, 3)))
    return g1 and g2 and g4 and g5 and ratio < Fr(1, 10 ** 12)


# ============================================================================
# Driver
# ============================================================================
SECTIONS = ("A", "B", "C", "D", "E", "F", "G")


def run_all(cfg):
    log = []
    cache = {"ops": build_ops(cfg)}
    res = {}
    res["A"] = check_A(cfg, log)
    res["B"] = check_B(cfg, log, cache)
    res["C"] = check_C(cfg, log)
    res["D"] = check_D(cfg, log, cache)
    res["E"] = check_E(cfg, log)
    res["F"] = check_F(cfg, log, cache)
    res["G"] = check_G(cfg, log, cache)
    return res, log


MUTATIONS = [
    ("m01", "add spin-scalar part (1/3)*S(x)1 to H_PV", {"pv_scalar": Fr(1, 3)}),
    ("m02", "SO spatial part real-symmetric (T-odd) instead of imaginary-antisymmetric", {"so_imag": False}),
    ("m03", "drop the SO-active upper state e from the zero-sum", {"model_states": ("g", "u1", "u2")}),
    ("m04", "change spin-free gap Delta 3 -> 4 in the 4x4 model", {"Delta": Fr(4)}),
    ("m05", "flux denominator |E_M-E_N| instead of (E_M-E_N)", {"flux_abs_den": True}),
    ("m06", "harmonic moment <q^2>_v = v (drop zero-point 1/2)", {"q2_shift": Fr(0)}),
    ("m07", "Delta-nu without the factor 2 (Dnu=(Ee-Eg)/h)", {"dnu_factor": 1}),
    ("m08", "flip sign of published CHFClI 1a shift", {"flip_CHFClI_1a": True}),
    ("m09", "perturb Eh/h to 6.57968392e15 Hz", {"Eh_over_h_Hz": Fr("6.57968392e15")}),
    ("m10", "tamper one cross-section value (285 nm)", {"spectrum_tamper": True}),
    ("m11", "use ln2 upper bound 0.6930 (below true ln 2)", {"ln2_hi": Fr(6930, 10000)}),
]


def main():
    print("PC-4908 verify_all.py -- exact verifier (Fractions / Gaussian rationals)")
    print("=" * 78)
    res, log = run_all(BASE)
    for tag, ok, msg in log:
        mark = "PASS" if ok else "FAIL"
        if tag.strip():
            print("[%s] %-3s %s" % (mark, tag, msg))
        else:
            print("           %s" % msg)
    all_ok = all(res[s] for s in SECTIONS)
    print("-" * 78)
    print("Sections: " + " ".join("%s=%s" % (s, "ok" if res[s] else "FAIL") for s in SECTIONS))
    print("=" * 78)
    print("Negative controls (each mutation must make at least one section fail)")
    detected = 0
    for mid, desc, delta in MUTATIONS:
        cfg = copy.deepcopy(BASE)
        cfg.update(delta)
        r, _ = run_all(cfg)
        failed = [s for s in SECTIONS if not r[s]]
        if failed:
            detected += 1
        print("  %s %-70s -> %s (failed: %s)" % (mid, desc, "DETECTED" if failed else "MISSED",
                                                    ",".join(failed) if failed else "-"))
    print("=" * 78)
    nm = len(MUTATIONS)
    if all_ok and detected == nm and nm >= 8:
        print("RESULT: ALL CHECKS PASSED; %d/%d negative-control mutations detected." % (detected, nm))
    else:
        print("RESULT: FAILURE (checks ok=%s, mutations detected %d/%d)." % (all_ok, detected, nm))
        raise SystemExit(1)


if __name__ == "__main__":
    main()
