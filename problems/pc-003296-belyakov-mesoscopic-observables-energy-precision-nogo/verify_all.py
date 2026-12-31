#!/usr/bin/env python3
"""verify_all.py -- exact verifier for the PC-3296 partial result.

Physics Commons card PC-3296 (PC-003296): Belyakov's formula for mesoscopic
one-body observables in the true ground state of a dilute spin-1/2 Fermi gas.

Contributor: Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu

What this script checks (all exact: Python ints / fractions.Fraction, plus
rigorous rational interval enclosures of pi; no floats are used in any check):

  Part I  -- exact fermionic Fock-space identities and inequalities that the
             proof of Theorem A (proof.md) uses, tested on a toy lattice model
             (4-site ring, spin 1/2, closed shells N_up = 3, N_down = 1, a
             non-negative even pair potential).  Every identity in the proof is
             an operator identity valid for any one-particle space; the toy
             model is a finite instance where both sides can be computed
             exactly in Gaussian-integer arithmetic.
  Part II -- exact bookkeeping: exponents, volume constants (with pi tracked
             symbolically and enclosed by a rigorous interval), the Markov
             selection step, and the window constant of Corollary C.
  Part III-- negative controls: >= 8 deliberate mutations; each must make
             its target check FAIL.  The script exits 0 only if every check
             passes AND every mutation is detected.

Run:  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
Stdlib only, no network, single thread, deterministic output.
"""

import sys
from fractions import Fraction as Fr
from itertools import combinations

# ----------------------------------------------------------------------------
# Gaussian integers as (re, im) tuples of Python ints
# ----------------------------------------------------------------------------

def gadd(a, b):
    return (a[0] + b[0], a[1] + b[1])

def gsub(a, b):
    return (a[0] - b[0], a[1] - b[1])

def gmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])

def gconj(a):
    return (a[0], -a[1])

def gabs2(a):
    return a[0] * a[0] + a[1] * a[1]

def gscale(c, a):
    return (c * a[0], c * a[1])

GZERO = (0, 0)
IPOW = [(1, 0), (0, 1), (-1, 0), (0, -1)]  # i^0, i^1, i^2, i^3

# ----------------------------------------------------------------------------
# Toy model: ring Z_L with L = 4 sites, plane waves e_k(x) = i^{k x} / 2
# modes: index = 4*sigma + k, sigma in {0 (up), 1 (down)}, k in {0,1,2,3}
# ----------------------------------------------------------------------------

L = 4
NMODES = 8
UP, DOWN = 0, 1

def mode(k, s):
    return 4 * s + k

def mode_k(i):
    return i % 4

def mode_s(i):
    return i // 4

# dispersion eps(k) = 2 - 2 cos(2 pi k / 4): values 0, 2, 4, 2 (exact integers)
EPS = [0, 2, 4, 2]

# non-negative even pair potential on Z_4
VPOT = [3, 1, 2, 1]          # V(0), V(1), V(2), V(3) = V(-1)
VL1 = sum(VPOT)              # ||V||_1 = 7

N_UP, N_DOWN = 3, 1
# closed shells: Fermi sea up = {0,1,3} (eps 0,2,2), down = {0} (eps 0)
BF = {mode(0, UP), mode(1, UP), mode(3, UP), mode(0, DOWN)}
# chemical potentials inside the shell gaps: up gap (2,4) -> 3, down gap (0,2) -> 1
MU = {UP: 3, DOWN: 1}

def popcount(m):
    return bin(m).count("1")

SECTOR = [m for m in range(1 << NMODES)
          if popcount(m & 0x0F) == N_UP and popcount(m >> 4) == N_DOWN]

def total_momentum(m):
    return sum(mode_k(i) for i in range(NMODES) if (m >> i) & 1) % 4

# ----------------------------------------------------------------------------
# Fock-space vectors: dict mask -> Gaussian integer
# Convention: mask <-> a*_{i1} a*_{i2} ... |0>, i1 < i2 < ...  (Jordan-Wigner)
# ----------------------------------------------------------------------------

def sign_below(mask, i):
    return -1 if popcount(mask & ((1 << i) - 1)) % 2 else 1

def ann(i, vec):
    out = {}
    for m, c in vec.items():
        if (m >> i) & 1:
            nm = m ^ (1 << i)
            v = gscale(sign_below(m, i), c)
            out[nm] = gadd(out.get(nm, GZERO), v)
    return out

def vinner(u, v):
    s = GZERO
    for m, c in u.items():
        d = v.get(m)
        if d is not None:
            s = gadd(s, gmul(gconj(c), d))
    return s

def vnorm2(u):
    return sum(gabs2(c) for c in u.values())

def vlincomb(terms):
    out = {}
    for coef, vec in terms:
        if coef == GZERO:
            continue
        for m, c in vec.items():
            out[m] = gadd(out.get(m, GZERO), gmul(coef, c))
    return out

def gamma_perm(perm, vec):
    """Gamma(U) for the one-body unitary U e_i = e_{perm[i]} (perm = involution)."""
    out = {}
    for m, c in vec.items():
        occ = [i for i in range(NMODES) if (m >> i) & 1]
        img = [perm[i] for i in occ]
        # sign of sorting img (count inversions)
        inv = 0
        for a in range(len(img)):
            for b in range(a + 1, len(img)):
                if img[a] > img[b]:
                    inv += 1
        nm = 0
        for j in img:
            nm |= 1 << j
        out[nm] = gadd(out.get(nm, GZERO), gscale(-1 if inv % 2 else 1, c))
    return out

class State:
    """Precomputes a_i Psi and a_i a_j Psi for exact expectation values."""

    def __init__(self, vec):
        self.vec = vec
        self.a1 = [ann(i, vec) for i in range(NMODES)]
        self.a2 = [[ann(i, self.a1[j]) for j in range(NMODES)] for i in range(NMODES)]
        self.norm2 = vnorm2(vec)

    def apply2(self, f, g):
        """a(f) a(g) Psi; f, g one-particle vectors (lists of 8 Gaussian ints)."""
        terms = []
        for i in range(NMODES):
            if f[i] == GZERO:
                continue
            for j in range(NMODES):
                if g[j] == GZERO:
                    continue
                terms.append((gmul(gconj(f[i]), gconj(g[j])), self.a2[i][j]))
        return vlincomb(terms)

    def apply1(self, f):
        terms = [(gconj(f[i]), self.a1[i]) for i in range(NMODES) if f[i] != GZERO]
        return vlincomb(terms)

    def occ(self, i):
        return vnorm2(self.a1[i])

# one-particle vectors (scaled by 2 so that all entries are Gaussian integers)
def delta_vec(x, s):
    """2 * delta_{x,s} in the plane-wave basis: entry at (k,s) is i^{-k x}."""
    f = [GZERO] * NMODES
    for k in range(4):
        f[mode(k, s)] = IPOW[(-k * x) % 4]
    return f

def proj_vec(x, S):
    """2 * P_S delta_{x,up}; S = set of up-mode indices."""
    f = [GZERO] * NMODES
    for i in S:
        f[i] = IPOW[(-mode_k(i) * x) % 4]
    return f

def uproj_vec(x, S, perm):
    """2 * U^* P_S delta_{x,up}: entry i^{-s x} placed at perm[s]."""
    f = [GZERO] * NMODES
    for i in S:
        f[perm[i]] = gadd(f[perm[i]], IPOW[(-mode_k(i) * x) % 4])
    return f

def kvec(x, S, perm):
    a = uproj_vec(x, S, perm)
    b = proj_vec(x, S)
    return [gsub(a[i], b[i]) for i in range(NMODES)]

def zero_vec():
    return [GZERO] * NMODES

def vsum(f, g):
    return [gadd(f[i], g[i]) for i in range(NMODES)]

def expect4(st, f1, f2, f3, f4):
    """16 * <Psi, a*(f1) a*(f2) a(f3) a(f4) Psi> with scaled f's (exact Gaussian int)."""
    return vinner(st.apply2(f2, f1), st.apply2(f3, f4))

def to_fr(g, den):
    return (Fr(g[0], den), Fr(g[1], den))

def vexp(st):
    """<Psi, V Psi> (exact Fraction; real)."""
    tot = GZERO
    for x in range(L):
        for y in range(L):
            v = VPOT[(x - y) % L]
            if v == 0:
                continue
            for s in (UP, DOWN):
                for t in (UP, DOWN):
                    dx, dy = delta_vec(x, s), delta_vec(y, t)
                    tot = gadd(tot, gscale(v, expect4(st, dx, dy, dy, dx)))
    assert tot[1] == 0
    return Fr(tot[0], 32)  # 1/2 * 1/16

def kin(st):
    return sum(EPS[mode_k(i)] * st.occ(i) for i in range(NMODES))

def nexc(st, i):
    return st.norm2 - st.occ(i) if i in BF else st.occ(i)

def number(st):
    return sum(st.occ(i) for i in range(NMODES))

# ----------------------------------------------------------------------------
# Leg expansion of Gamma(U)^* V Gamma(U)
# legs: 1 = a*_x (x,sigma), 2 = a*_y (y,tau), 3 = a_y (y,tau), 4 = a_x (x,sigma)
# choice c in {0,1}^4: c_l = 1 replaces delta by K delta (only if leg spin is up)
# ----------------------------------------------------------------------------

def leg_terms(st, S, perm, repl="K"):
    """Return dict: tuple c -> 32 * (sum over x,y,sigma,tau of 1/2 V term) as Gaussian int.

    repl = "K": c_l = 1 uses K delta; "P": uses P delta; "UP": uses U^*P delta.
    """
    out = {}
    for x in range(L):
        for y in range(L):
            v = VPOT[(x - y) % L]
            if v == 0:
                continue
            for s in (UP, DOWN):
                for t in (UP, DOWN):
                    base = {1: delta_vec(x, s), 2: delta_vec(y, t),
                            3: delta_vec(y, t), 4: delta_vec(x, s)}
                    pos = {1: x, 2: y, 3: y, 4: x}
                    spin = {1: s, 2: t, 3: t, 4: s}
                    for c in range(16):
                        bits = tuple((c >> (l - 1)) & 1 for l in (1, 2, 3, 4))
                        ok = True
                        fs = {}
                        for l in (1, 2, 3, 4):
                            if bits[l - 1]:
                                if spin[l] != UP:
                                    ok = False
                                    break
                                if repl == "K":
                                    fs[l] = kvec(pos[l], S, perm)
                                elif repl == "P":
                                    fs[l] = proj_vec(pos[l], S)
                                else:
                                    fs[l] = uproj_vec(pos[l], S, perm)
                            else:
                                fs[l] = base[l]
                        if not ok:
                            continue
                        val = gscale(v, expect4(st, fs[1], fs[2], fs[3], fs[4]))
                        out[bits] = gadd(out.get(bits, GZERO), val)
    return out

# ----------------------------------------------------------------------------
# deterministic pseudo-random Gaussian-integer states (64-bit LCG)
# ----------------------------------------------------------------------------

class LCG:
    def __init__(self, seed):
        self.s = seed % (1 << 64)

    def nxt(self):
        self.s = (6364136223846793005 * self.s + 1442695040888963407) % (1 << 64)
        return self.s >> 33

    def small(self):
        return int(self.nxt() % 7) - 3

def random_state(seed, momentum=None):
    r = LCG(seed)
    vec = {}
    for m in SECTOR:
        c = (r.small(), r.small())
        if momentum is not None and total_momentum(m) != momentum:
            continue
        if c != GZERO:
            vec[m] = c
    return vec

FFG_MASK = (1 << mode(0, UP)) | (1 << mode(1, UP)) | (1 << mode(3, UP)) | (1 << mode(0, DOWN))

def swap_perm(pairs):
    perm = list(range(NMODES))
    for p, q in pairs:
        perm[p], perm[q] = q, p
    return perm

# ----------------------------------------------------------------------------
# reporting
# ----------------------------------------------------------------------------

RESULTS = []

def report(name, ok, detail=""):
    RESULTS.append((name, bool(ok)))
    tag = "PASS" if ok else "FAIL"
    line = "[%s] %s" % (tag, name)
    if detail:
        line += " :: " + detail
    print(line)
    return bool(ok)

# ============================================================================
# Part I checks (each takes a `mut` flag used by the negative controls)
# ============================================================================

STATES = {
    "rand_general": random_state(11),
    "rand_P0": random_state(23, momentum=0),
    "rand_P1": random_state(37, momentum=1),
    "rand_P3": random_state(41, momentum=3),
    "FFG": {FFG_MASK: (1, 0)},
}
MOMENTUM_EIGEN = ["rand_P0", "rand_P1", "rand_P3", "FFG"]

# swap sets on up-modes (indices 0..3 = k 0..3, spin up)
# B_F(up) = {0,1,3}, outside = {2}
SWAPS = {
    "opp(1<->2)": [(mode(1, UP), mode(2, UP))],
    "same(0<->1)": [(mode(0, UP), mode(1, UP))],
    "two(0<->2,1<->3)": [(mode(0, UP), mode(2, UP)), (mode(1, UP), mode(3, UP))],
}

_ST_CACHE = {}

def st_of(name):
    if name not in _ST_CACHE:
        _ST_CACHE[name] = State(STATES[name])
    return _ST_CACHE[name]

def check_T1_conjugation(mut=None):
    """Gamma(U)^* n_k Gamma(U) = n_{pi(k)} (expectations, all modes, all states)."""
    ok = True
    for sname in STATES:
        st = st_of(sname)
        for wname, pairs in SWAPS.items():
            perm = swap_perm(pairs)
            phi = State(gamma_perm(perm, st.vec))
            for i in range(NMODES):
                target = perm[i] if mut != "T1_identity" else i
                if phi.occ(i) != st.occ(target):
                    ok = False
    return ok

def check_T2_swap_rules(mut=None):
    """n_exc after swap: same type -> n_exc(p'); opposite type -> 1 - n_exc(p')."""
    ok = True
    for sname in STATES:
        st = st_of(sname)
        for wname, pairs in SWAPS.items():
            perm = swap_perm(pairs)
            phi = State(gamma_perm(perm, st.vec))
            for p, q in pairs:
                for a, b in ((p, q), (q, p)):
                    same = (a in BF) == (b in BF)
                    if same or mut == "T2_wrong_rule":
                        pred = nexc(st, b)
                    else:
                        pred = st.norm2 - nexc(st, b)
                    if nexc(phi, a) != pred:
                        ok = False
    return ok

def check_T3_kinetic_identity(mut=None):
    """<T> - T_FFG |Psi|^2 = sum_k |eps_k - mu_sigma| n_exc(k) (mu in the shell gap)."""
    mu = dict(MU)
    if mut == "T3_mu_outside_gap":
        mu[UP] = 5
    tffg = sum(EPS[mode_k(i)] for i in BF)
    ok = True
    for sname in STATES:
        st = st_of(sname)
        lhs = kin(st) - tffg * st.norm2
        rhs = sum(abs(EPS[mode_k(i)] - mu[mode_s(i)]) * nexc(st, i) for i in range(NMODES))
        if lhs != rhs:
            ok = False
    return ok

def check_T4_expansion(mut=None):
    """<Gamma(U)Psi, V Gamma(U)Psi> = sum over leg choices of K-expansion terms."""
    ok = True
    for sname in STATES:
        st = st_of(sname)
        for wname, pairs in SWAPS.items():
            perm = swap_perm(pairs)
            S = [i for pr in pairs for i in pr]
            lhs = vexp(State(gamma_perm(perm, st.vec)))
            terms = leg_terms(st, S, perm, "K")
            tot = GZERO
            for bits, val in terms.items():
                if mut == "T4_drop_oneK" and sum(bits) == 1:
                    continue
                tot = gadd(tot, val)
            if tot[1] != 0 or Fr(tot[0], 32) != lhs:
                ok = False
    return ok

def check_T5_momentum_vanishing(mut=None):
    """In a momentum eigenstate each one-leg U^*P term vanishes; R_1 = -sum_l O_l(P)."""
    ok = True
    names = MOMENTUM_EIGEN if mut != "T5_non_eigenstate" else ["rand_general"]
    for sname in names:
        st = st_of(sname)
        for wname, pairs in SWAPS.items():
            perm = swap_perm(pairs)
            if mut == "T5_fixed_point":
                perm = list(range(NMODES))
            S = [i for pr in pairs for i in pr]
            tUP = leg_terms(st, S, perm, "UP")
            tP = leg_terms(st, S, perm, "P")
            tK = leg_terms(st, S, perm, "K")
            for bits in tUP:
                if sum(bits) == 1 and tUP[bits] != GZERO:
                    ok = False
            r1 = GZERO
            o = GZERO
            for bits in tK:
                if sum(bits) == 1:
                    r1 = gadd(r1, tK[bits])
                    o = gadd(o, tP[bits])
            if gadd(r1, o) != GZERO:
                ok = False
    return ok

def one_leg_parts(st, Pset):
    """Return (32*O_1(P), 16*A, 16*B) for leg 1 (a*(P delta_x) in creation x up)."""
    O = GZERO
    A = GZERO
    B = GZERO
    for x in range(L):
        for y in range(L):
            v = VPOT[(x - y) % L]
            if v == 0:
                continue
            px = proj_vec(x, Pset)
            dx = delta_vec(x, UP)
            for t in (UP, DOWN):
                dy = delta_vec(y, t)
                O = gadd(O, gscale(v, expect4(st, px, dy, dy, dx)))
                A = gadd(A, gscale(v, expect4(st, px, dy, dy, px)))
                B = gadd(B, gscale(v, expect4(st, dx, dy, dy, dx)))
    return O, A, B

def check_T6_trace_bound(mut=None):
    """A(P) = sum_tau sum V |a_{y tau} a(P delta_x) Psi|^2 <= omega ||V||_1 N, omega=|Omega|/L."""
    ok = True
    sets = [[mode(0, UP)], [mode(1, UP), mode(2, UP)], [mode(k, UP) for k in range(4)]]
    for sname in STATES:
        st = st_of(sname)
        N = number(st)
        for Om in sets:
            _, A, _ = one_leg_parts(st, Om)
            assert A[1] == 0
            omega = Fr(len(Om), L) if mut != "T6_drop_omega" else Fr(1, L)
            if Fr(A[0], 16) > omega * VL1 * N:
                ok = False
    return ok

def check_T7_cauchy_schwarz(mut=None):
    """|O_1(P)|^2 <= A B / 4 and the per-placement bounds on R_2, R_3, R_4."""
    ok = True
    for sname in STATES:
        st = st_of(sname)
        N = number(st)
        Nup = sum(st.occ(mode(k, UP)) for k in range(4))
        n2 = st.norm2
        for wname, pairs in SWAPS.items():
            perm = swap_perm(pairs)
            S = [i for pr in pairs for i in pr]
            M = len(pairs)
            m = Fr(M, L)
            # one-leg Cauchy-Schwarz
            O, A, B = one_leg_parts(st, S)
            Of = to_fr(O, 32)
            absO2 = Of[0] ** 2 + Of[1] ** 2
            fac = Fr(1, 4) if mut != "T7_cs_factor" else Fr(1, 64)
            if absO2 > fac * Fr(A[0], 16) * Fr(B[0], 16):
                ok = False
            # B_upup = sum V |a_{y up} a_{x up} Psi|^2
            Bup = GZERO
            for x in range(L):
                for y in range(L):
                    v = VPOT[(x - y) % L]
                    dx, dy = delta_vec(x, UP), delta_vec(y, UP)
                    Bup = gadd(Bup, gscale(v, expect4(st, dx, dy, dy, dx)))
            Bupf = Fr(Bup[0], 16)
            terms = leg_terms(st, S, perm, "K")
            for bits, val in terms.items():
                k = sum(bits)
                tv = to_fr(val, 32)
                a2 = tv[0] ** 2 + tv[1] ** 2
                if k == 2:
                    if bits in ((1, 1, 0, 0), (0, 0, 1, 1)):
                        if a2 > (4 * m) ** 2 * L * VL1 * Bupf * n2:
                            ok = False
                    elif bits in ((1, 0, 1, 0), (0, 1, 0, 1)):
                        if a2 > (4 * m * VL1 * Nup) ** 2:
                            ok = False
                    else:  # (1,0,0,1) summed over tau, (0,1,1,0) summed over sigma
                        if a2 > (4 * m * VL1 * N) ** 2:
                            ok = False
                elif k == 3:
                    if a2 > Fr(1, 4) * (8 * m) ** 3 * VL1 ** 2 * L * Nup * n2:
                        ok = False
                elif k == 4:
                    if a2 > (Fr(1, 2) * (8 * m) ** 2 * VL1 * L * n2) ** 2:
                        ok = False
    return ok

def check_T8_knorm(mut=None):
    """max_x |K delta_x|^2 <= 8 m, m = M / L (M = number of swapped pairs)."""
    ok = True
    for wname, pairs in SWAPS.items():
        perm = swap_perm(pairs)
        S = [i for pr in pairs for i in pr]
        m = Fr(len(pairs), L)
        bound = 8 * m if mut != "T8_knorm_2m" else 2 * m
        for x in range(L):
            kv = kvec(x, S, perm)
            val = Fr(sum(gabs2(c) for c in kv), 4)
            if val > bound:
                ok = False
    return ok

def check_T9_averaging(mut=None):
    """E_S[O_1(P_S)] over uniform M-subsets S of Omega equals (M/|Omega|) O_1(P_Omega)."""
    ok = True
    Om = [mode(k, UP) for k in range(4)]
    for sname in ["rand_general", "rand_P1", "FFG"]:
        st = st_of(sname)
        full, _, _ = one_leg_parts(st, Om)
        for M in (1, 2, 3):
            subs = list(combinations(Om, M))
            acc = (Fr(0), Fr(0))
            for S in subs:
                o, _, _ = one_leg_parts(st, list(S))
                acc = (acc[0] + Fr(o[0], 32), acc[1] + Fr(o[1], 32))
            avg = (acc[0] / len(subs), acc[1] / len(subs))
            den = len(Om) if mut != "T9_wrong_factor" else len(Om) - 1
            pred = (Fr(M, den) * Fr(full[0], 32), Fr(M, den) * Fr(full[1], 32))
            if avg != pred:
                ok = False
    return ok

def check_T10_ffg_interaction(mut=None):
    """<V>_FFG <= (1/2) ||V||_1 rho^2 L (rho = N/L); also <T> >= T_FFG for all states."""
    st = st_of("FFG")
    rho = Fr(N_UP + N_DOWN, L)
    c = Fr(1, 2) if mut != "T10_quarter" else Fr(1, 4)
    ok = vexp(st) <= c * VL1 * rho ** 2 * L
    tffg = sum(EPS[mode_k(i)] for i in BF)
    for sname in STATES:
        s2 = st_of(sname)
        if kin(s2) < tffg * s2.norm2:
            ok = False
    return ok

# ============================================================================
# Part II: exact bookkeeping
# ============================================================================

def pi_interval():
    """Rigorous rational enclosure of pi via Machin: pi = 16 atan(1/5) - 4 atan(1/239)."""
    def atan_inv(n, terms):
        # alternating series; partial sums S_{2j} and S_{2j+1} bracket the limit
        s = Fr(0)
        sums = []
        for j in range(terms):
            s += Fr((-1) ** j, (2 * j + 1) * n ** (2 * j + 1))
            sums.append(s)
        return min(sums[-2:]), max(sums[-2:])
    a_lo, a_hi = atan_inv(5, 24)
    b_lo, b_hi = atan_inv(239, 8)
    return 16 * a_lo - 4 * b_hi, 16 * a_hi - 4 * b_lo

def check_T11_pi(mut=None):
    lo, hi = pi_interval()
    ok = lo < hi and hi - lo < Fr(1, 10 ** 30)
    ok = ok and Fr(314159265358979, 10 ** 14) < hi and lo < Fr(314159265358980, 10 ** 14)
    return ok

class PiMono:
    """c * pi^n with c rational (exact symbolic monomial)."""

    def __init__(self, c, n):
        self.c, self.n = Fr(c), n

    def __mul__(self, o):
        if isinstance(o, PiMono):
            return PiMono(self.c * o.c, self.n + o.n)
        return PiMono(self.c * Fr(o), self.n)

    def __truediv__(self, o):
        if isinstance(o, PiMono):
            return PiMono(self.c / o.c, self.n - o.n)
        return PiMono(self.c / Fr(o), self.n)

    def __eq__(self, o):
        return self.c == o.c and self.n == o.n

def check_T12_volumes(mut=None):
    """Mode densities (per volume, per spin sigma) with k_F^3 = 6 pi^2 rho_sigma.

    omega_in   = vol{|k| <= k_F/2} / (2pi)^3          = rho_sigma / 8  = rho / 16
    omega_out  = vol{3k_F/2 <= |k| <= 2k_F} / (2pi)^3  = 37 rho_sigma / 8
    omega_half = (1/2) vol{|k-q| <= R} / (2pi)^3       = R^3 / (12 pi^2)
    and k_F^3 = 3 pi^2 rho for rho_sigma = rho/2 (card's k_F).
    """
    ball = PiMono(Fr(4, 3), 1)            # (4/3) pi r^3 (coefficient of r^3)
    kF3 = PiMono(6, 2)                     # k_F^3 / rho_sigma
    cube = PiMono(8, 3)                    # (2 pi)^3
    w_in = ball * Fr(1, 8) * kF3 / cube
    w_out = ball * (Fr(8) - Fr(27, 8)) * kF3 / cube
    w_half = ball * Fr(1, 2) / cube
    target_in = Fr(1, 8) if mut != "T12_omega_in" else Fr(1, 4)
    ok = (w_in == PiMono(target_in, 0))
    ok = ok and (w_out == PiMono(Fr(37, 8), 0))
    ok = ok and (w_half == PiMono(Fr(1, 12), -2))
    ok = ok and (kF3 * Fr(1, 2) == PiMono(3, 2))   # 6 pi^2 (rho/2) = 3 pi^2 rho
    # far-mode occupation constant: total <= ||V|| rho^2 / k_F^2 and omega_in = rho/16
    # => average <= 16 ||V|| rho / k_F^2
    ok = ok and (Fr(1) / (target_in * Fr(1, 2)) == 16)
    return ok

def check_T13_exponents(mut=None):
    """Linear exponent inequalities, verified at both endpoints of alpha in [0, 1/27].

    excess terms (per volume), with m ~ rho^{5/3+3a}:
      kinetic      m * rho^{2/3}                    -> 7/3 + 3a
      one-leg      m * rho^{3/2} * omega_b^{-1/2}   -> 8/3 + 3a/2   (omega_b ~ rho^{1+3a})
      R2           m * rho                          -> 8/3 + 3a
      R3           m^{3/2} rho^{1/2}                -> 3 + 9a/2
      R4           m^2                              -> 10/3 + 6a
    required: kinetic exponent is the smallest (dominant) and > 7/3 (=> o(rho^{7/3}));
    deviation exponent 5/3+3a; m <= omega_b needs 5/3+3a > 1+3a;
    BGLL error 5/3+1/9 subleading needs 3a < 1/9;
    comparison with BGLL energy precision 7/3+1/120 (holds iff a > 1/360).
    """
    hi = Fr(1, 27) if mut != "T13_alpha_range" else Fr(1, 4)
    ok = True
    for a in (Fr(0), hi):
        kinx = Fr(7, 3) + 3 * a
        others = [Fr(8, 3) + Fr(3, 2) * a, Fr(8, 3) + 3 * a, 3 + Fr(9, 2) * a, Fr(10, 3) + 6 * a]
        ok = ok and all(kinx < e for e in others)
        ok = ok and (Fr(5, 3) + 3 * a > 1 + 3 * a)
        ok = ok and (Fr(5, 3) + Fr(1, 9) >= Fr(5, 3) + 3 * a)
        # one-leg exponent derivation: (5/3+3a) + 3/2 - (1+3a)/2
        ok = ok and (Fr(5, 3) + 3 * a + Fr(3, 2) - (1 + 3 * a) / 2 == Fr(8, 3) + Fr(3, 2) * a)
    # strict: at a = 1/27 itself BGLL error equals the scale; the open range is fine
    ok = ok and (Fr(7, 3) + 3 * Fr(1, 360) == Fr(7, 3) + Fr(1, 120))
    # far-region occupation: 16||V|| rho / k_F^2 ~ rho^{1/3} -> 0
    ok = ok and (1 - Fr(2, 3) == Fr(1, 3))
    return ok

def check_T14_markov(mut=None):
    """Two-variable Markov selection: for X, D >= 0 with means EX, ED, some outcome has
    X <= t EX and D <= t ED when t = 3 (exhaustive over small uniform distributions);
    with t = 3/2 a counterexample exists."""
    t = Fr(3) if mut != "T14_t_small" else Fr(3, 2)
    vals = range(0, 4)
    ok = True
    for n in (1, 2, 3):
        outcomes = [(x, d) for x in vals for d in vals]
        for combo in combinations(outcomes, n):
            EX = Fr(sum(o[0] for o in combo), n)
            ED = Fr(sum(o[1] for o in combo), n)
            good = any(o[0] <= t * EX and o[1] <= t * ED for o in combo)
            if not good:
                ok = False
    return ok

def check_T15_window_constant(mut=None):
    """Corollary C: from (2pi)^3 m (1-o(1)) <= 2 eta + 6 C1 m rho^{2/3} / mu, dividing by m
    gives mu <= 6 C1 rho^{2/3} / (2pi)^3 (1+o(1)).  Check the algebra symbolically:
    the window constant is c* = 6 C1 / (8 pi^3); with C1 = max((C0+1)^2, 4 (3 pi^2)^{2/3}).
    Also check the Markov factor: X = dE1 + dE2 <= 3 E[X] with E[X] <= 2 C1 m rho^{2/3} (1+o(1))
    gives dE1 + dE2 <= 6 C1 m rho^{2/3} (1+o(1)) (a bound on the SUM of the two excesses)."""
    markov = Fr(3) if mut != "T15_markov" else Fr(1)
    sum_bound = markov * 2       # 3 * (E[dE1] + E[dE2]) <= 3 * 2 C1 m rho^{2/3}
    ok = sum_bound == 6
    # window: (2pi)^3 <= sum_bound * C1 rho^{2/3} / mu  <=>  mu <= 6 C1 rho^{2/3}/(2pi)^3
    lo, hi = pi_interval()
    cstar_coeff_hi = Fr(sum_bound) / (8 * lo ** 3)   # upper bound for 6/(2pi)^3
    ok = ok and cstar_coeff_hi < Fr(1, 41)                   # 6 / 248.05... = 0.02418...
    ok = ok and Fr(sum_bound) / (8 * hi ** 3) > Fr(1, 42)
    return ok

def check_T16_lattice_count(mut=None):
    """Sanity (not used as a proof step): number of Z^3 points in a ball of radius r around
    a generic center approaches (4/3) pi r^3; relative error < 3% at r = 24."""
    lo, hi = pi_interval()
    r = 24
    cx, cy, cz = Fr(1, 3), Fr(1, 7), Fr(2, 5)
    cnt = 0
    for i in range(-r - 1, r + 2):
        for j in range(-r - 1, r + 2):
            for k in range(-r - 1, r + 2):
                if (i - cx) ** 2 + (j - cy) ** 2 + (k - cz) ** 2 <= r * r:
                    cnt += 1
    vol_lo = Fr(4, 3) * lo * r ** 3
    vol_hi = Fr(4, 3) * hi * r ** 3
    tol = Fr(3, 100) if mut != "T16_tol" else Fr(1, 10 ** 6)
    return (1 - tol) * vol_lo <= cnt <= (1 + tol) * vol_hi

CHECKS = [
    ("T1  Gamma(U)* n_k Gamma(U) = n_pi(k)", check_T1_conjugation),
    ("T2  n_exc swap rules (same type / opposite type)", check_T2_swap_rules),
    ("T3  kinetic excess = sum |eps-mu| n_exc (mu in shell gap)", check_T3_kinetic_identity),
    ("T4  exact leg expansion of Gamma(U)* V Gamma(U)", check_T4_expansion),
    ("T5  one-leg U*P terms vanish in momentum eigenstates; R1 = -sum O_l(P)", check_T5_momentum_vanishing),
    ("T6  fermionic trace bound A(P) <= omega ||V||_1 N", check_T6_trace_bound),
    ("T7  Cauchy-Schwarz bounds: one-leg, R2, R3, R4", check_T7_cauchy_schwarz),
    ("T8  |K delta_x|^2 <= 8 m", check_T8_knorm),
    ("T9  random-subset averaging of the linear one-leg term", check_T9_averaging),
    ("T10 <V>_FFG <= ||V||_1 rho^2 L / 2 and <T> >= T_FFG", check_T10_ffg_interaction),
    ("T11 rigorous rational enclosure of pi (Machin)", check_T11_pi),
    ("T12 mode-density constants (pi tracked exactly)", check_T12_volumes),
    ("T13 exponent bookkeeping for alpha in (0, 1/27)", check_T13_exponents),
    ("T14 two-variable Markov selection (t = 3)", check_T14_markov),
    ("T15 summed excess factor 6 and window constant 6/(2pi)^3", check_T15_window_constant),
    ("T16 lattice-point count sanity (not a proof step)", check_T16_lattice_count),
]

MUTATIONS = [
    ("M1  T1 with identity instead of pi", check_T1_conjugation, "T1_identity"),
    ("M2  T2 opposite-type rule replaced by same-type rule", check_T2_swap_rules, "T2_wrong_rule"),
    ("M3  T3 with mu_up outside the shell gap", check_T3_kinetic_identity, "T3_mu_outside_gap"),
    ("M4  T4 dropping the one-K terms", check_T4_expansion, "T4_drop_oneK"),
    ("M5  T5 on a non-momentum-eigenstate", check_T5_momentum_vanishing, "T5_non_eigenstate"),
    ("M6  T5 with a fixed-point 'swap' (pi = id)", check_T5_momentum_vanishing, "T5_fixed_point"),
    ("M7  T6 without the factor omega = |Omega|/L", check_T6_trace_bound, "T6_drop_omega"),
    ("M8  T7 with Cauchy-Schwarz constant 1/64 instead of 1/4", check_T7_cauchy_schwarz, "T7_cs_factor"),
    ("M9  T8 with 2m instead of 8m", check_T8_knorm, "T8_knorm_2m"),
    ("M10 T9 with averaging factor M/(|Omega|-1)", check_T9_averaging, "T9_wrong_factor"),
    ("M11 T10 with constant 1/4 instead of 1/2", check_T10_ffg_interaction, "T10_quarter"),
    ("M12 T12 with omega_in = rho_sigma/4", check_T12_volumes, "T12_omega_in"),
    ("M13 T13 with alpha up to 1/4", check_T13_exponents, "T13_alpha_range"),
    ("M14 T14 with Markov factor t = 3/2", check_T14_markov, "T14_t_small"),
    ("M15 T15 with Markov factor 1", check_T15_window_constant, "T15_markov"),
    ("M16 T16 with tolerance 1e-6", check_T16_lattice_count, "T16_tol"),
]

def main():
    print("PC-3296 verifier: exact checks for Theorem A / Proposition B / Corollary C")
    print("toy model: ring L=%d, spin 1/2, N_up=%d, N_down=%d, V=%s, ||V||_1=%d, sector dim=%d"
          % (L, N_UP, N_DOWN, VPOT, VL1, len(SECTOR)))
    lo, hi = pi_interval()
    print("pi enclosure width < 1e-30: %s" % (hi - lo < Fr(1, 10 ** 30)))
    print("-- Part I/II: checks --")
    all_ok = True
    for name, fn in CHECKS:
        all_ok &= report(name, fn())
    print("-- Part III: negative controls (each must FAIL its target check) --")
    detected = 0
    for name, fn, flag in MUTATIONS:
        res = fn(flag)
        det = not res
        detected += det
        print("[%s] %s" % ("DETECTED" if det else "MISSED", name))
    nmut = len(MUTATIONS)
    print("checks passed: %d/%d" % (sum(1 for _, ok in RESULTS if ok), len(RESULTS)))
    print("mutations detected: %d/%d" % (detected, nmut))
    final = all_ok and detected == nmut and nmut >= 8
    print("OVERALL: %s" % ("PASS" if final else "FAIL"))
    return 0 if final else 1

if __name__ == "__main__":
    sys.exit(main())
