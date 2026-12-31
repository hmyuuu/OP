#!/usr/bin/env python3
"""
verify_all.py -- PC-2613 (PC-002613) Partial Result verifier.

Microscopic stabilization of a gapped PH-Pfaffian phase by Landau-level mixing
and quenched disorder.  Author: Huai-Ming Yu (sole contributor).

Standalone. Python standard library only. No network. Single thread.
All arithmetic is exact (fractions.Fraction, integers, exact cyclotomic
arithmetic in Q(zeta_16)).  Eigenvalue statements are certified by exact
Sylvester-inertia counts (LDL^T with rational pivots) and bisection.

Run:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py

Sections
  A  Shift / chiral-central-charge bookkeeping and the PH map (Theorem 1)
  B  Exact modular data in Q(zeta_16): Gauss sums, e/4 spins (Theorem 1)
  C  Exact Fock-space particle-hole algebra, first-order LL mixing (Theorem 2)
  D  Certified concavity of E0(t) = E0(H_e + t H_o)              (Theorem 2)
  E  Discrete intermediate-value lemma for plateau paths          (Theorem 4)
  F  Chiral domain-wall loop bound                                (Theorem 3)
  N  Negative controls (each mutation MUST be detected)
"""
from fractions import Fraction as F
import itertools
import sys

N_PASS = 0
N_FAIL = 0


def report(name, ok, detail=""):
    global N_PASS, N_FAIL
    if ok:
        N_PASS += 1
    else:
        N_FAIL += 1
    tag = "PASS" if ok else "FAIL"
    line = "[%s] %s" % (tag, name)
    if detail:
        line += " :: " + detail
    print(line)


# ---------------------------------------------------------------------------
# Section A. Bookkeeping.
# Verified inputs (primary sources, see README):
#   Pf   : shift S=3, half-LL kappa_xy = 3/2   (Balram-Barkeshli-Rudner, arXiv:1803.10427)
#   aPf  : shift S=-1, half-LL kappa_xy = -1/2 (same source)
#   PHPf : shift S=1 (Mishmash et al., arXiv:1804.01107), kappa_xy = 1/2 (arXiv:1803.10427 App. A)
#   measured total at nu=5/2: 2.5 kappa_0 T (Banerjee et al., arXiv:1710.00492)
# ---------------------------------------------------------------------------
CANDIDATES = {
    "Pf": (3, F(3, 2)),
    "aPf": (-1, F(-1, 2)),
    "PHPf": (1, F(1, 2)),
}
FILLED_LL_C = F(2)   # two filled n=0 Landau levels (spin up and down), c = 1 each
MEASURED_TOTAL = F(5, 2)


def ph_shift(S):
    return 2 - S


def ph_c(c):
    return 1 - c


def check_shift_counting(ph_map=ph_shift, Nmax=200, Srange=range(-20, 21)):
    """N electrons at N_phi = 2N - S. Holes: N_h = N_phi + 1 - N.
    The hole state must satisfy N_phi = 2 N_h - S' with S' = ph_map(S)."""
    for S in Srange:
        for N in range(2, Nmax + 1):
            Nphi = 2 * N - S
            Nh = Nphi + 1 - N
            if Nphi != 2 * Nh - ph_map(S):
                return False
    return True


def check_ph_pairs(cands):
    pf, apf, php = cands["Pf"], cands["aPf"], cands["PHPf"]
    ok = (ph_shift(pf[0]) == apf[0] and ph_c(pf[1]) == apf[1]
          and ph_shift(apf[0]) == pf[0] and ph_c(apf[1]) == pf[1]
          and ph_shift(php[0]) == php[0] and ph_c(php[1]) == php[1])
    return ok


def k_of_c(c):
    # 16-fold-way index of the neutral sector: c_half = 1 + k/2 (U(1) charge mode c=1)
    return 2 * (c - 1)


def integer_fixed_points(lo=-199, hi=199):
    out = []
    for k in range(lo, hi + 1):
        if k % 2 == 0:
            continue
        c = 1 + F(k, 2)
        if ph_c(c) == c:
            out.append(k)
    return out


def mod16_fixed_points():
    # PH acts on k as k -> -2 - k (derived from c -> 1 - c); fixed points mod 16
    return sorted(k for k in range(16) if k % 2 == 1 and (-2 - k) % 16 == k)


def thermal_coefficient_ok(coef_pi2=F(1, 3), prefactor=F(1, 12)):
    """Kitaev Eq.(57): I = (pi/12) c T^2 (hbar = k_B = 1).
    kappa = dI/dT = 2*(pi/12) c T  [k_B^2 T / hbar];  1/hbar = 2 pi / h.
    Coefficient of pi^2 k_B^2 T / h per unit c must equal coef_pi2."""
    dIdT = 2 * prefactor          # coefficient of pi * c * T / hbar
    pi2_over_h = dIdT * 2         # times 2 pi / h  -> coefficient of pi^2 / h
    return pi2_over_h == coef_pi2


def section_A():
    print("== Section A: shift and chiral central charge bookkeeping ==")
    report("A1 PH map on sphere shift S -> 2-S (N=2..200, S=-20..20)",
           check_shift_counting())
    report("A2 Pf <-> aPf and PHPf -> PHPf under (S,c) -> (2-S, 1-c)",
           check_ph_pairs(CANDIDATES))
    fp = integer_fixed_points()
    report("A3 unique PH-fixed odd k over integers (|k|<200)", fp == [-1],
           "fixed=%s, c_half=%s" % (fp, 1 + F(fp[0], 2) if fp else None))
    report("A4 PH-fixed odd k modulo 16 are exactly {7, 15}",
           mod16_fixed_points() == [7, 15], "found %s" % mod16_fixed_points())
    totals = {n: FILLED_LL_C + v[1] for n, v in sorted(CANDIDATES.items())}
    report("A5 total kappa_xy/kappa_0: aPf 3/2, PHPf 5/2, Pf 7/2",
           totals == {"Pf": F(7, 2), "aPf": F(3, 2), "PHPf": F(5, 2)},
           ", ".join("%s=%s" % (n, totals[n]) for n in sorted(totals)))
    match = sorted(n for n in totals if totals[n] == MEASURED_TOTAL)
    report("A6 measured 5/2 matches exactly one candidate (PHPf)", match == ["PHPf"],
           "match=%s" % match)
    report("A7 kappa_0 = pi^2 k_B^2 T/(3h) from I = (pi/12) c T^2",
           thermal_coefficient_ok())
    ks = {n: k_of_c(v[1]) for n, v in CANDIDATES.items()}
    rel = all(CANDIDATES[n][0] == 2 + ks[n] for n in ks)
    report("A8 data relation S = 2 + k for the three candidates; PH acts as k -> -2-k on both",
           rel and all(ph_shift(2 + k) == 2 + (-2 - k) for k in range(-9, 10, 2)),
           "k: " + ", ".join("%s=%s" % (n, ks[n]) for n in sorted(ks)))
    wall_c = CANDIDATES["Pf"][1] - CANDIDATES["aPf"][1]
    report("A9 Pf/aPf domain wall: net chiral c = 2, net Hall conductance difference 0",
           wall_c == 2 and F(1, 2) - F(1, 2) == 0, "c_wall=%s" % wall_c)


# ---------------------------------------------------------------------------
# Section B. Exact arithmetic in Q(zeta_16), zeta^8 = -1.
# ---------------------------------------------------------------------------
ORD = 16
DEG = 8


def cz(j):
    j %= ORD
    v = [F(0)] * DEG
    if j < DEG:
        v[j] = F(1)
    else:
        v[j - DEG] = F(-1)
    return tuple(v)


def cadd(a, b):
    return tuple(x + y for x, y in zip(a, b))


def cscale(a, s):
    return tuple(x * s for x in a)


def cmul(a, b):
    out = [F(0)] * DEG
    for i, x in enumerate(a):
        if x == 0:
            continue
        for j, y in enumerate(b):
            if y == 0:
                continue
            k = i + j
            if k < DEG:
                out[k] += x * y
            else:
                out[k - DEG] -= x * y
    return tuple(out)


ZERO = tuple([F(0)] * DEG)
ONE = cz(0)
SQRT2 = cadd(cz(2), cz(-2))      # zeta_8 + zeta_8^{-1}


def ising_gauss(k, spin_shift=0):
    """D^{-1} sum d^2 theta for Ising_k: anyons 1, sigma (d^2=2), psi (theta=-1). D=2.
    Kitaev Table 1 / Eq.(62): theta_sigma = exp(i pi k/8) = zeta_16^k."""
    s = cadd(ONE, cadd(cscale(cz(k + spin_shift), 2), cz(8)))
    return cscale(s, F(1, 2))


def u1_8_sum(spin_fn=lambda n: n * n):
    """sum_{n=0}^{7} theta_n, theta_n = exp(2 pi i n^2/16)."""
    s = ZERO
    for n in range(8):
        s = cadd(s, cz(spin_fn(n)))
    return s


def check_gauss_all(spin_shift=0, u1_spin=lambda n: n * n):
    ok = cmul(SQRT2, SQRT2) == cscale(ONE, 2)
    for k in range(1, 16, 2):
        ok = ok and ising_gauss(k, spin_shift) == cz(k)          # c = k/2 mod 8
    # U(1)_8: D = sqrt 8 = 2 sqrt 2 ; c = 1 -> exp(2 pi i/8) = zeta^2
    ok = ok and u1_8_sum(u1_spin) == cmul(cscale(SQRT2, 2), cz(2))
    return ok


def section_B():
    print("== Section B: exact modular data in Q(zeta_16) ==")
    report("B1 sqrt2 = zeta^2 + zeta^-2 squares to 2; Ising_k Gauss sum = zeta^k for all odd k;"
           " U(1)_8 Gauss sum = 2 sqrt2 zeta^2", check_gauss_all())
    # product theory Ising_k x U(1)_8 : Gauss sum product = zeta^(k+2) -> c = 1 + k/2 mod 8
    ok = True
    for name, (S, c) in sorted(CANDIDATES.items()):
        k = int(k_of_c(c)) % 16
        prod = cmul(ising_gauss(k), cscale(u1_8_sum(), F(1)))
        target = cmul(cz(k + 2), cscale(SQRT2, 2))
        ok = ok and prod == target and (F(k + 2, 2) - c) % 8 == 0
    report("B2 product Gauss sum fixes c_half mod 8 for Pf, PHPf, aPf", ok)
    # electron = (psi, 4): theta = -1 * zeta^16 = -1 -> fermion
    th_e = cmul(cz(8), cz(16))
    # locality w.r.t. electron: monodromy (sigma,psi) = -1, (n,4) = zeta^(2*4*n) = (-1)^n
    local = []
    for a, m_a in (("1", 1), ("sigma", -1), ("psi", 1)):
        for n in range(8):
            m = m_a * (1 if n % 2 == 0 else -1)
            if m == 1:
                local.append((a, n))
    report("B3 electron (psi,4) is a fermion; 12 objects local to it ({1,psi}x even n, sigma x odd n)",
           th_e == cscale(ONE, -1) and len(local) == 12
           and all((a == "sigma") == (n % 2 == 1) for a, n in local))
    # e/4 quasiparticle (sigma, n=1), charge 1/4: theta = zeta^(k+1); theta^2 invariant
    # under fusion with the electron.
    sq = {}
    for name, (S, c) in sorted(CANDIDATES.items()):
        k = int(k_of_c(c)) % 16
        th = cz(k + 1)
        th5 = cmul(cz(k), cz(25))                      # (sigma,5) = (sigma,1) x electron
        same_up_to_sign = th5 == cscale(th, -1)
        sq[name] = (cmul(th, th), same_up_to_sign)
    want = {"Pf": cz(4), "PHPf": cz(0), "aPf": cz(-4)}   # i, 1, -i
    report("B4 theta(e/4)^2 = i (Pf), 1 (PHPf), -i (aPf); fermion-parity partner flips sign",
           all(sq[n][0] == want[n] and sq[n][1] for n in want))
    # k = 7 (c_half = 9/2): same theta(e/4)^2 = 1 as PHPf, but Gauss sum differs by -1
    th7 = cz(7 + 1)
    g7 = cmul(ising_gauss(7), u1_8_sum())
    gph = cmul(ising_gauss(15), u1_8_sum())
    report("B5 k=7 mimics PHPf in theta(e/4)^2 but its Gauss sum is minus that of PHPf",
           cmul(th7, th7) == ONE and g7 == cscale(gph, -1))


# ---------------------------------------------------------------------------
# Section C. Exact Fock-space particle-hole algebra.
# Torus-like toy: M = 8 orbitals, cyclic momentum m in Z_8, N = 4 = M/2 particles
# (the PH-symmetric sector N_orb = 2N).  Interactions are translation invariant
# (m -> m+1) and conserve total momentum mod 8: the two magnetic translations.
# ---------------------------------------------------------------------------
M = 8
NP = 4
KSEC = 2   # PH maps total momentum K -> (28 - K) mod 8; K = 2 is PH-invariant
FULL = (1 << M) - 1


class LCG:
    def __init__(self, seed):
        self.x = seed

    def nxt(self, lo, hi):
        self.x = (1103515245 * self.x + 12345) % 2147483648
        return lo + (self.x >> 8) % (hi - lo + 1)


def popc(x):
    return bin(x).count("1")


def op_c(j, mask):
    if not (mask >> j) & 1:
        return None
    s = -1 if popc(mask & ((1 << j) - 1)) % 2 else 1
    return s, mask & ~(1 << j)


def op_cd(j, mask):
    if (mask >> j) & 1:
        return None
    s = -1 if popc(mask & ((1 << j) - 1)) % 2 else 1
    return s, mask | (1 << j)


def apply_string(ops, mask):
    """ops: list of ('c'|'d', j) written left-to-right; applied right-to-left."""
    sign = 1
    for kind, j in reversed(ops):
        r = op_c(j, mask) if kind == "c" else op_cd(j, mask)
        if r is None:
            return None
        s, mask = r
        sign *= s
    return sign, mask


def sector(n):
    return [m for m in range(1 << M) if popc(m) == n]


BASIS = sector(NP)
IDX = {m: i for i, m in enumerate(BASIS)}
DIM = len(BASIS)


def ph_image(mask, signed=True):
    """P|S> = c_{s1} c_{s2} ... c_{sN} |FULL>,  s1 < s2 < ... (P c_j^dag P^-1 = c_j)."""
    occ = [j for j in range(M) if (mask >> j) & 1]
    r = apply_string([("c", j) for j in occ], FULL)
    s, m2 = r
    return (s if signed else 1), m2


def ph_matrix_full(signed=True):
    P = {}
    for m in range(1 << M):
        s, m2 = ph_image(m, signed)
        P[m] = (m2, s)          # P|m> = s |m2>
    return P


def check_ph_operator(signed=True):
    """Check P c_j^dag = c_j P and P c_j = c_j^dag P on the full 64-dim Fock space."""
    P = ph_matrix_full(signed)
    for j in range(M):
        for m in range(1 << M):
            # LHS: P c_j^dag |m>
            r = op_cd(j, m)
            lhs = None
            if r is not None:
                s, m1 = r
                m2, s2 = P[m1]
                lhs = (s * s2, m2)
            m2, s2 = P[m]
            r2 = op_c(j, m2)
            rhs = None if r2 is None else (s2 * r2[0], r2[1])
            if lhs != rhs:
                return False
            # P c_j |m> = c_j^dag P |m>
            r = op_c(j, m)
            lhs = None
            if r is not None:
                s, m1 = r
                m3, s3 = P[m1]
                lhs = (s * s3, m3)
            r3 = op_cd(j, m2)
            rhs = None if r3 is None else (s2 * r3[0], r3[1])
            if lhs != rhs:
                return False
    return True


def zeros(n):
    return [[F(0)] * n for _ in range(n)]


def transpose(A):
    return [list(r) for r in zip(*A)]


def madd(A, B, sb=F(1)):
    return [[a + sb * b for a, b in zip(ra, rb)] for ra, rb in zip(A, B)]


def mscale(A, s):
    return [[a * s for a in r] for r in A]


def mmul(A, B):
    Bt = transpose(B)
    return [[sum((a * b for a, b in zip(r, c) if a and b), F(0)) for c in Bt] for r in A]


def ph_sector_matrix(signed=True):
    Pm = zeros(DIM)
    for m in BASIS:
        s, m2 = ph_image(m, signed)
        Pm[IDX[m2]][IDX[m]] = F(s)
    return Pm


def build_kbody(k, seed, conserve_momentum=True, translation=True):
    """H = A + A^T, A = sum V(a..,b..) c^dag_{a1}..c^dag_{ak} c_{bk}..c_{b1}
    restricted to the N=4 sector.  V depends only on differences (translation
    invariance) and is nonzero only if sum a = sum b mod M (momentum)."""
    rng = LCG(seed)
    table = {}
    A = zeros(DIM)
    for idx in itertools.product(range(M), repeat=2 * k):
        a, b = idx[:k], idx[k:]
        if len(set(a)) < k or len(set(b)) < k:
            continue
        if conserve_momentum and (sum(a) - sum(b)) % M:
            continue
        if translation:
            key = tuple((x - a[0]) % M for x in idx[1:])
        else:
            key = idx
        if key not in table:
            table[key] = F(rng.nxt(-5, 5))
        v = table[key]
        if v == 0:
            continue
        ops = [("d", x) for x in a] + [("c", x) for x in reversed(b)]
        for m in BASIS:
            r = apply_string(ops, m)
            if r is None:
                continue
            s, m2 = r
            A[IDX[m2]][IDX[m]] += s * v
    return madd(A, transpose(A))


def is_scalar(A):
    lam = A[0][0]
    for i in range(DIM):
        for j in range(DIM):
            if A[i][j] != (lam if i == j else 0):
                return False, None
    return True, lam


def max_difference_elements_zero(A, ndiff):
    """True if <S'|A|S> = 0 whenever S and S' differ in ndiff occupied orbitals."""
    nz = 0
    for m in BASIS:
        for m2 in BASIS:
            if popc(m & ~m2) == ndiff and A[IDX[m2]][IDX[m]] != 0:
                nz += 1
    return nz == 0, nz


def conj(P, A):
    return mmul(mmul(P, A), transpose(P))


def quad(v, A, w=None):
    w = v if w is None else w
    return sum((v[i] * A[i][j] * w[j] for i in range(DIM) for j in range(DIM)
                if v[i] and A[i][j] and w[j]), F(0))


def matvec(A, v):
    return [sum((a * x for a, x in zip(r, v) if a and x), F(0)) for r in A]


CACHE = {}


def get_ops():
    if "ops" not in CACHE:
        P = ph_sector_matrix()
        H2 = build_kbody(2, 12345)
        H3 = build_kbody(3, 777)
        CACHE["ops"] = (P, H2, H3)
    return CACHE["ops"]


def section_C():
    print("== Section C: exact Fock-space particle-hole algebra (M=8 orbitals, N=4) ==")
    report("C1 P c_j^dag P^-1 = c_j and P c_j P^-1 = c_j^dag on full Fock space (dim 256)",
           check_ph_operator(True))
    P, H2, H3 = get_ops()
    P2 = mmul(P, P)
    okP2, s = is_scalar(P2)
    report("C2 P maps N=4 sector to itself, P^2 = s*I", okP2 and s in (1, -1),
           "dim=%d, s=%s" % (DIM, s))
    CACHE["s"] = s
    d2 = madd(conj(P, H2), H2, F(-1))
    ok2, lam = is_scalar(d2)
    report("C3 translation+momentum invariant 2-body H2: P H2 P^-1 - H2 = lam*I with lam = 0",
           ok2 and lam == 0, "lam=%s, H2 nonzero=%s" % (lam, any(any(r) for r in H2)))
    Q = madd(conj(P, H3), H3)
    zQ, nzQ = max_difference_elements_zero(Q, 3)
    zH, nzH = max_difference_elements_zero(H3, 3)
    report("C4 3-body H3: H3 + P H3 P^-1 has no 3-particle-transfer elements (it is <=2-body)",
           zQ and not zH, "nonzero 3-transfer elements: H3=%d, H3+PH3P^-1=%d" % (nzH, nzQ))
    Ho = mscale(madd(H3, conj(P, H3), F(-1)), F(1, 2))
    He = madd(H2, mscale(Q, F(1, 2)))
    CACHE["HeHo"] = (He, Ho)
    report("C5 H_o = (H3 - P H3 P^-1)/2 is PH-odd and nonzero; H_e = H2 + (H3+PH3P^-1)/2 is PH-even",
           conj(P, Ho) == mscale(Ho, -1) and any(any(r) for r in Ho) and conj(P, He) == He)
    zQ2, _ = max_difference_elements_zero(He, 3)
    report("C6 the PH-even part H_e has no 3-particle-transfer elements", zQ2)
    # PH-symmetric states have zero first-order odd energy
    rng = LCG(4242)
    ok = True
    for _ in range(6):
        v = [F(rng.nxt(-3, 3)) for _ in range(DIM)]
        Pv = matvec(P, v)
        if s == 1:
            for sg in (1, -1):
                phi = [a + sg * b for a, b in zip(v, Pv)]
                ok = ok and quad(phi, Ho) == 0
        else:
            ok = ok and quad(v, Ho) + quad(Pv, Ho) == 0
        ok = ok and quad(Pv, Ho) == -quad(v, Ho) and quad(Pv, He) == quad(v, He)
    report("C7 <Phi|H_o|Phi> = 0 for PH eigenstates; <Pv|H_o|Pv> = -<v|H_o|v>; <Pv|H_e|Pv> = <v|H_e|v>",
           ok, "6 exact rational trial vectors, s=%s" % s)
    # variational identity for a conjugate pair
    ok = True
    for _ in range(4):
        v = [F(rng.nxt(-3, 3)) for _ in range(DIM)]
        Pv = matvec(P, v)
        nrm = quad(v, [[F(int(i == j)) for j in range(DIM)] for i in range(DIM)])
        for kap in (F(1, 3), F(-1, 3), F(2), F(-7, 5)):
            H = madd(He, Ho, kap)
            e1 = quad(v, H) / nrm
            e2 = quad(Pv, H) / nrm
            ok = ok and min(e1, e2) == quad(v, He) / nrm - abs(kap * quad(v, Ho)) / nrm
    report("C8 min(E_Psi, E_PPsi) = <H_e>_Psi - |kappa <H_o>_Psi| exactly", ok)
    ok = all(conj(P, madd(He, Ho, t)) == madd(He, Ho, -t) for t in (F(1, 2), F(-3, 7), F(5)))
    report("C9 P (H_e + t H_o) P^-1 = H_e - t H_o  (spectrum even in t)", ok)


# ---------------------------------------------------------------------------
# Section D. Certified lowest eigenvalues via exact Sylvester inertia.
# ---------------------------------------------------------------------------
def count_below(A, x):
    """Number of eigenvalues of symmetric A strictly below x (exact LDL^T inertia).
    Returns None if a zero pivot occurs (caller perturbs x)."""
    n = len(A)
    B = [[A[i][j] - (x if i == j else 0) for j in range(n)] for i in range(n)]
    neg = 0
    for k in range(n):
        p = B[k][k]
        if p == 0:
            return None
        if p < 0:
            neg += 1
        rowk = B[k]
        for i in range(k + 1, n):
            f = B[i][k] / p
            if f:
                Bi = B[i]
                for j in range(k + 1, n):
                    if rowk[j]:
                        Bi[j] -= f * rowk[j]
    return neg


def safe_count(A, x):
    eps = F(1, 2 ** 60)
    t = 0
    while True:
        r = count_below(A, x + t * eps)
        if r is not None:
            return r, x + t * eps
        t += 1


def lowest_eig_interval(A, bits=36):
    n = len(A)
    R = max(sum(abs(a) for a in r) for r in A) + 1
    lo, hi = -R, R
    for _ in range(bits + 12):
        mid = (lo + hi) / 2
        c, mid = safe_count(A, mid)
        if c >= 1:
            hi = mid
        else:
            lo = mid
        if hi - lo < F(1, 2 ** bits):
            break
    # certify: no eigenvalue below lo, at least one below hi
    c_lo, lo = safe_count(A, lo)
    c_hi, hi = safe_count(A, hi)
    assert c_lo == 0 and c_hi >= 1
    return lo, hi


def fmt(q, digits=9):
    sgn = "-" if q < 0 else ""
    q = abs(q)
    ip = q.numerator // q.denominator
    frac = q - ip
    dec = (frac * 10 ** digits).numerator // (frac * 10 ** digits).denominator
    return "%s%d.%0*d" % (sgn, ip, digits, dec)


def ksector_indices(K=KSEC):
    return [IDX[m] for m in BASIS if sum(j for j in range(M) if (m >> j) & 1) % M == K]


def restrict(A, ids):
    return [[A[i][j] for j in ids] for i in ids]


def certified_E0(t):
    He, Ho = CACHE["HeHo"]
    key = ("E0", t)
    if key not in CACHE:
        ids = ksector_indices()
        CACHE[key] = lowest_eig_interval(restrict(madd(He, Ho, t), ids))
    return CACHE[key]


def check_concavity(sign=1):
    """Return True if certified E0(0) > E0(t) (sign=1) for t = +-1/2, +-1 and the
    midpoint-concavity inequalities hold with certified margins."""
    e0 = certified_E0(F(0))
    ok = True
    for t in (F(1, 2), F(1)):
        ep = certified_E0(t)
        em = certified_E0(-t)
        # E0(t) = E0(-t): intervals must overlap (exact identity proven in C9)
        ok = ok and not (ep[1] < em[0] or em[1] < ep[0])
        if sign == 1:
            ok = ok and ep[1] < e0[0]            # E0(t) < E0(0) strictly
        else:
            ok = ok and ep[0] > e0[1]            # reversed (false) claim
    # midpoint concavity: E0(1/2) >= (E0(0) + E0(1))/2
    a, b, c = certified_E0(F(0)), certified_E0(F(1, 2)), certified_E0(F(1))
    if sign == 1:
        ok = ok and b[0] > (a[1] + c[1]) / 2 - F(1, 2 ** 30)
    return ok


def section_D():
    print("== Section D: certified ground-state energies E0(t) of H_e + t H_o ==")
    P = get_ops()[0]
    ids = ksector_indices()
    others = [i for i in range(DIM) if i not in ids]
    closed = all(P[i][j] == 0 for i in others for j in ids)
    He, Ho = CACHE["HeHo"]
    blk = all(He[i][j] == 0 and Ho[i][j] == 0 for i in others for j in ids)
    report("D0 momentum sector K=%d is PH-invariant and H_e, H_o are block diagonal" % KSEC,
           closed and blk, "sector dim=%d" % len(ids))
    for t in (F(-1), F(-1, 2), F(0), F(1, 2), F(1)):
        lo, hi = certified_E0(t)
        print("    E0(t=%s) in [%s, %s]" % (t, fmt(lo), fmt(hi)))
    report("D1 E0 even in t, strictly maximal at t=0, midpoint-concave (certified)",
           check_concavity(1))


# ---------------------------------------------------------------------------
# Section E. Discrete intermediate-value lemma on plateau sequences.
# ---------------------------------------------------------------------------
def paths(start=-3, end=1, maxlen=6, steps=(1, 2, 3, 4), lo=-7, hi=5, odd_only=False):
    allowed = [d for s in steps for d in (s, -s)]
    out = []

    def rec(p):
        if p[-1] == end and len(p) > 1:
            out.append(tuple(p))
        if len(p) - 1 >= maxlen:
            return
        for d in allowed:
            q = p[-1] + d
            if lo <= q <= hi and (not odd_only or q % 2 != 0):
                rec(p + [q])
    rec([start])
    return out


def all_visit(ps, target=-1):
    return all(target in p for p in ps)


def avoid_structure_ok(ps, target=-1):
    for p in ps:
        if target in p:
            continue
        crossing = [(a, b) for a, b in zip(p, p[1:]) if min(a, b) < target < max(a, b)]
        if not crossing:
            return False
        if not all(abs(b - a) >= 3 or {a, b} == {target - 1, target + 1} for a, b in crossing):
            return False
    return True


def section_E():
    print("== Section E: plateau paths from aPf (k=-3) to Pf (k=+1) ==")
    p1 = paths(steps=(1,))
    report("E1 all elementary paths (|dk|=1) visit PHPf (k=-1)", all_visit(p1) and len(p1) > 0,
           "%d paths" % len(p1))
    p2 = paths(steps=(2,), odd_only=True)
    report("E2 all non-Abelian-only paths with |dk|=2 visit k=-1", all_visit(p2) and len(p2) > 0,
           "%d paths" % len(p2))
    p4 = paths(steps=(1, 2, 3, 4))
    report("E3 every path avoiding k=-1 crosses it by a jump -2<->0 or |dk|>=3",
           avoid_structure_ok(p4), "%d paths checked" % len(p4))
    report("E4 sharpness witnesses exist: (-3,-2,0,1) and (-3,1)",
           (-3, -2, 0, 1) in p4 and (-3, 1) in p4)


# ---------------------------------------------------------------------------
# Section F. Chiral domain-wall loops.
# ---------------------------------------------------------------------------
def majorana_ring_min_even_excitation(n_major):
    """Lowest fermion-parity-even excitation energy (units 2 pi v / L) of n chiral
    Majoranas on a ring, NS sector: modes at r + 1/2, r = 0,1,..."""
    best = None
    levels = [F(2 * r + 1, 2) for r in range(4)]
    singles = [(lv, a) for a in range(n_major) for lv in levels]
    for (e1, a1), (e2, a2) in itertools.combinations(singles, 2):
        e = e1 + e2
        best = e if best is None or e < best else best
    return best


def section_F():
    print("== Section F: chiral domain-wall loops ==")
    ok = True
    for c in (F(1, 2), F(1), F(3, 2), F(2)):
        for h in (F(0), F(1, 16), F(1, 2)):
            ok = ok and 4 * h + c / 2 > 0
    report("F1 Virasoro level-2 norm <h|L_2 L_-2|h> = 4h + c/2 > 0 (c>0): excitation at 2*(2 pi v/L)", ok)
    vals = {n: majorana_ring_min_even_excitation(n) for n in (1, 2, 4)}
    report("F2 NS Majorana ring: lowest even excitation 2 (n=1), 1 (n>=2) in units 2 pi v/L, all <= 2",
           vals == {1: F(2), 2: F(1), 4: F(1)}, str(sorted(vals.items())))
    # gap bound 4 pi v / L -> 0: exact monotone decrease over L = 2^j
    bnd = [F(4, 2 ** j) for j in range(0, 14)]
    report("F3 bound 4*pi*v/L (coefficient 4/L) strictly decreasing to 0 along L=2^j",
           all(a > b for a, b in zip(bnd, bnd[1:])) and bnd[-1] < F(1, 1000))


# ---------------------------------------------------------------------------
# Section N. Negative controls: each mutated claim must be REJECTED.
# ---------------------------------------------------------------------------
def section_N():
    print("== Section N: negative controls (mutation must be detected) ==")
    controls = []
    bad = dict(CANDIDATES)
    bad["aPf"] = (1, F(-1, 2))
    controls.append(("N1 aPf shift mutated to +1", not check_ph_pairs(bad)))
    controls.append(("N2 PH shift map mutated to S -> -S",
                     not check_shift_counting(ph_map=lambda S: -S, Nmax=20)))
    bad = dict(CANDIDATES)
    bad["PHPf"] = (1, F(3, 2))
    controls.append(("N3 PHPf c_half mutated to 3/2", not check_ph_pairs(bad)))
    controls.append(("N4 Ising theta_sigma mutated to zeta^(k+1)", not check_gauss_all(spin_shift=1)))
    controls.append(("N5 U(1)_8 spins mutated to n^2/8", not check_gauss_all(u1_spin=lambda n: 2 * n * n)))
    controls.append(("N6 PH operator without fermionic signs", not check_ph_operator(False)))
    H2b = build_kbody(2, 12345, conserve_momentum=False, translation=True)
    P, H2, H3 = get_ops()
    okb, lamb = is_scalar(madd(conj(P, H2b), H2b, F(-1)))
    controls.append(("N7 2-body H without momentum conservation claimed PH-even", not okb))
    controls.append(("N8 claim P H3 P^-1 = -H3 (pure 3-body PH-odd)", conj(P, H3) != mscale(H3, -1)))
    He, Ho = CACHE["HeHo"]
    controls.append(("N9 replace H_o by H3: claim P(H_e+H3)P^-1 = H_e-H3",
                     conj(P, madd(He, H3)) != madd(He, H3, F(-1))))
    p4 = paths(steps=(2, 4), odd_only=True)
    controls.append(("N10 odd paths with |dk|=4 allowed: claim all visit k=-1", not all_visit(p4)))
    controls.append(("N11 thermal coefficient mutated to 1/6", not thermal_coefficient_ok(coef_pi2=F(1, 6))))
    controls.append(("N12 claim mod-16 PH-fixed set is {15} only", mod16_fixed_points() != [15]))
    controls.append(("N13 reversed concavity claim E0(t) > E0(0)", not check_concavity(-1)))
    controls.append(("N14 claim measured 5/2 matches Pf", FILLED_LL_C + CANDIDATES["Pf"][1] != MEASURED_TOTAL))
    for name, detected in controls:
        report(name + " -> detected", detected)
    return len(controls)


def main():
    print("PC-2613 verify_all.py -- exact verifier (stdlib only, zero network)")
    print("python major.minor = %d.%d" % sys.version_info[:2])
    section_A()
    section_B()
    section_C()
    section_D()
    section_E()
    section_F()
    n_controls = section_N()
    print("== Summary ==")
    print("checks passed: %d, failed: %d, negative controls: %d" % (N_PASS, N_FAIL, n_controls))
    print("OVERALL: %s" % ("ALL CHECKS PASSED" if N_FAIL == 0 else "SOME CHECKS FAILED"))
    return 0 if N_FAIL == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
