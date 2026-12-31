#!/usr/bin/env python3
# verify_all.py -- PC-1278 (PC-001278) partial result verifier.
# Standalone. Python standard library only. No network. Single thread.
# All arithmetic is exact (fractions.Fraction) except the explicitly marked
# interval enclosures of sqrt and log, which are rigorous rational brackets.
#
# Run:  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
# Exit status 0 means every check passed and every negative control was caught.

import sys
from fractions import Fraction as F
from math import comb, factorial

PASSED = []
FAILED = []


def check(name, cond):
    (PASSED if cond else FAILED).append(name)
    print(("PASS  " if cond else "FAIL  ") + name)
    return cond


def fs(x, nd=6):
    """Deterministic decimal rendering of a Fraction (round half away from 0)."""
    x = F(x)
    sgn = "-" if x < 0 else ""
    x = abs(x)
    scaled = x * 10 ** nd
    q = scaled.numerator // scaled.denominator
    if scaled - q >= F(1, 2):
        q += 1
    s = str(q).rjust(nd + 1, "0")
    return sgn + s[:-nd] + "." + s[-nd:]


# ---------------------------------------------------------------------------
# Part A. Exact Morse moments of the Morse variable u = 1 - exp(-a q).
# Units: hbar^2/(2 mu) = 1, a = 1. Morse V = D (1 - y)^2, y = exp(-x).
# lambda = sqrt(2 mu D)/(a hbar), so D = lambda^2 in these units.
# Bivariate polynomials in (m, t), m = n + 1/2, t = 1/lambda.
# ---------------------------------------------------------------------------

def padd(a, b, s=1):
    r = dict(a)
    for k, v in b.items():
        r[k] = r.get(k, 0) + s * v
    return {k: v for k, v in r.items() if v != 0}


def pmul(a, b):
    r = {}
    for (i, j), v in a.items():
        for (k, l), w in b.items():
            r[(i + k, j + l)] = r.get((i + k, j + l), 0) + v * w
    return {k: v for k, v in r.items() if v != 0}


def pscale(a, c):
    return {k: v * c for k, v in a.items() if v * c != 0}


def peval(p, m, t):
    return sum(v * F(m) ** i * F(t) ** j for (i, j), v in p.items())


def y_moments_poly(K, y1=None, rec_shift=0):
    """Hypervirial recursion for Y_k = <y^k>, y = exp(-x).
    Derived identity (proof.md, Lemma 1):
      2 D (k+1) Y_{k+2} = 2 D (2k+1) Y_{k+1} + (2 k (E-D) + k^3/2) Y_k,
    with D = lambda^2, E - D = -(lambda - m)^2. Dividing by 2 D:
      (k+1) Y_{k+2} = (2k+1) Y_{k+1} + (-k (1 - m t)^2 + k^3 t^2 / 4) Y_k.
    Y_0 = 1, Y_1 = 1 - m t (Hellmann-Feynman, Lemma 2).
    rec_shift and y1 exist only for negative controls."""
    one = {(0, 0): F(1)}
    Y1 = {(0, 0): F(1), (1, 1): F(-1)} if y1 is None else y1
    Y = [one, Y1]
    omt2 = pmul({(0, 0): F(1), (1, 1): F(-1)}, {(0, 0): F(1), (1, 1): F(-1)})
    for k in range(0, K - 1):
        term = padd(pscale(omt2, -k), {(0, 2): F(k ** 3, 4)})
        nxt = padd(pscale(Y[k + 1], 2 * k + 1 + rec_shift), pmul(term, Y[k]))
        Y.append(pscale(nxt, F(1, k + 1)))
    return Y


def u_moments_poly(K, **kw):
    Y = y_moments_poly(K + 1, **kw)
    U = []
    for k in range(K + 1):
        p = {}
        for j in range(k + 1):
            p = padd(p, pscale(Y[j], comb(k, j) * (-1) ** j))
        U.append(p)
    return U


def rising(x, j):
    r = F(1)
    for i in range(j):
        r *= x + i
    return r


def laguerre_coeffs(n, al):
    # generalized Laguerre L_n^{al}(z) = sum_i (-1)^i binom(n+al, n-i) z^i / i!
    cs = []
    for i in range(n + 1):
        b = F(1)
        for tt in range(1, n - i + 1):
            b *= F(al + i + tt) / tt
        cs.append(F((-1) ** i) * b / factorial(i))
    return cs


def y_moments_laguerre(lam, n, K, norm_shift=0):
    """Independent route: exact Morse eigenfunctions.
    psi_n ~ z^s exp(-z/2) L_n^{2s}(z), z = 2 lam y, s = lam - n - 1/2, dx = -dz/z.
    <y^k> = [sum_p S_p Gamma(2s+k+p)] / [(2 lam)^k sum_p S_p Gamma(2s+p)],
    S = coefficients of (L_n^{2s})^2. Gamma ratios are rising factorials."""
    lam = F(lam)
    s = lam - n - F(1, 2)
    assert s > 0
    c = laguerre_coeffs(n, 2 * s)
    sq = [F(0)] * (2 * n + 1)
    for i, a in enumerate(c):
        for j, b in enumerate(c):
            sq[i + j] += a * b
    den = sum(sq[p] * rising(2 * s, p + norm_shift) for p in range(len(sq)))
    out = []
    for k in range(K + 1):
        num = sum(sq[p] * rising(2 * s, k + p) for p in range(len(sq)))
        out.append(num / den / (2 * lam) ** k)
    return out


def u_from_y(Yv, K):
    return [sum(comb(k, j) * (-1) ** j * Yv[j] for j in range(k + 1)) for k in range(K + 1)]


KMAX = 8
UPOLY = u_moments_poly(KMAX)

# Closed forms claimed in proof.md (Theorem 1), as functions of (m, t).
CLOSED = {
    1: lambda m, t: m * t,
    2: lambda m, t: m * t,
    3: lambda m, t: t ** 2 * (12 * m ** 2 - 1) / 8 - t ** 3 * m * (4 * m ** 2 - 1) / 8,
    4: lambda m, t: t ** 2 * (12 * m ** 2 + 3) / 8 - t ** 3 * m * (4 * m ** 2 + 3) / 8,
}

# Transition moments Delta_k^{0->1} and Delta_k^{0->2} (Theorem 1, Corollary 3).
DELTA01 = {1: lambda t: t, 2: lambda t: t,
           3: lambda t: 3 * t ** 2 - F(3, 2) * t ** 3,
           4: lambda t: 3 * t ** 2 - 2 * t ** 3}
DELTA02 = {1: lambda t: 2 * t, 2: lambda t: 2 * t,
           3: lambda t: 9 * t ** 2 - F(15, 2) * t ** 3,
           4: lambda t: 9 * t ** 2 - F(17, 2) * t ** 3}

LAMS = [F(23, 6), F(7), F(10), F(85), F(511, 6), F(493, 2), F(1000)]


def check_closed_forms(U=UPOLY, closed=CLOSED):
    ok = True
    for k, fk in closed.items():
        for mm in [F(1, 2), F(3, 2), F(5, 2), F(7, 3)]:
            for tt in [F(1, 7), F(1, 10), F(2, 85), F(1, 1000)]:
                if peval(U[k], mm, tt) != fk(mm, tt):
                    ok = False
    # polynomial identity: compare coefficient dictionaries directly
    ref3 = {(2, 2): F(3, 2), (0, 2): F(-1, 8), (3, 3): F(-1, 2), (1, 3): F(1, 8)}
    ref4 = {(2, 2): F(3, 2), (0, 2): F(3, 8), (3, 3): F(-1, 2), (1, 3): F(-3, 8)}
    ok = ok and U[1] == {(1, 1): F(1)} and U[2] == {(1, 1): F(1)}
    ok = ok and U[3] == ref3 and U[4] == ref4
    return ok


def check_two_routes(U=UPOLY, norm_shift=0):
    ok = True
    for lam in LAMS:
        for n in [0, 1, 2]:
            if lam - n - F(1, 2) <= 0:
                continue
            Yl = y_moments_laguerre(lam, n, KMAX, norm_shift=norm_shift)
            Ul = u_from_y(Yl, KMAX)
            for k in range(KMAX + 1):
                if Ul[k] != peval(U[k], n + F(1, 2), 1 / lam):
                    ok = False
    return ok


def check_deltas(U=UPOLY, d01=DELTA01, d02=DELTA02):
    ok = True
    for lam in LAMS:
        t = 1 / lam
        for k in range(1, 5):
            d1 = peval(U[k], F(3, 2), t) - peval(U[k], F(1, 2), t)
            d2 = peval(U[k], F(5, 2), t) - peval(U[k], F(1, 2), t)
            ok = ok and d1 == d01[k](t) and d2 == d02[k](t)
    return ok


print("=" * 78)
print("PC-1278 verifier: exact Morse-moment theory of vibrational PV shifts")
print("=" * 78)
print("[A] Morse moments <u^k>_n, u = 1 - exp(-a q), m = n + 1/2, t = 1/lambda")
for k in range(1, 5):
    terms = sorted(UPOLY[k].items(), key=lambda x: (x[0][1], x[0][0]))
    print("    <u^%d> = " % k + " + ".join("(%s) m^%d t^%d" % (v, i, j) for (i, j), v in terms))
check("A1 hypervirial closed forms for <u^1..u^4> (polynomial identity in m,t)", check_closed_forms())
check("A2 hypervirial route == exact Laguerre-integral route, k<=8, n=0,1,2, 7 lambdas",
      check_two_routes())
check("A3 Delta_k^{0->1} and Delta_k^{0->2} closed forms, k=1..4", check_deltas())
t = F(1, 85)
print("    example lambda=85: Delta^{01}_k (k=1..6) =",
      [str(peval(UPOLY[k], F(3, 2), t) - peval(UPOLY[k], F(1, 2), t)) for k in range(1, 7)])

# ---------------------------------------------------------------------------
# Part B. Exactness of the second-order perturbation formula (Theorem 2).
# Physical units with symbols (a, D, mu, hbar) all exact rationals.
# E_PV(q) = c0 + c1 u + c2 u^2, u = 1 - exp(-a q).
# Derivatives at q=0: P' = c1 a, P'' = a^2 (2 c2 - c1).
# Morse: mu w^2 = 2 D a^2, V''' = -6 D a^3, lambda = sqrt(2 mu D)/(a hbar),
# hbar/(mu w) = 1/(lambda a^2).  We keep lambda as a free rational and
# set hbar/(mu w) = 1/(lambda a^2) (identity, proof.md eq. (2.3)).
# Printed formula (Darquie et al. 2010, p.10):
#   Delta nu ~ hbar/(mu w) [ P^[2] - P^[1] V^[3] /(mu w^2) ]   (energy units)
# Exact theory:  h Delta nu = 2 (c1 Delta_1 + c2 Delta_2 + ...).
# ---------------------------------------------------------------------------

def printed_formula(c1, c2, a, D, lam, convention="derivative"):
    hb_muw = 1 / (lam * a * a)
    muw2 = 2 * D * a * a
    P1 = c1 * a                     # first derivative
    P2 = a * a * (2 * c2 - c1)      # second derivative
    V3 = -6 * D * a ** 3            # third derivative
    if convention == "maclaurin":   # strict Taylor-coefficient reading
        P2, V3 = P2 / 2, V3 / 6
    return hb_muw * (P2 - P1 * V3 / muw2)


def exact_shift(cs, lam, delta=DELTA01):
    t = 1 / F(lam)
    return 2 * sum(c * delta[k](t) for k, c in cs.items())


def check_vpt_exact(convention="derivative"):
    ok = True
    vals = [F(-3, 7), F(5, 11), F(13, 2), F(-1, 9)]
    for c1 in vals:
        for c2 in vals:
            for a in [F(2), F(7, 3)]:
                for D in [F(1, 5), F(40)]:
                    for lam in [F(85), F(493, 2)]:
                        lhs = printed_formula(c1, c2, a, D, lam, convention)
                        rhs = exact_shift({1: c1, 2: c2}, lam)
                        ok = ok and lhs == rhs
    return ok


print("[B] Second-order formula vs exact Morse result")
check("B1 printed formula (derivative reading) == exact 2(c1+c2)/lambda for all test data",
      check_vpt_exact("derivative"))
check("B2 strict MacLaurin-coefficient reading is NOT exact (differs)",
      not check_vpt_exact("maclaurin"))
lam = F(511, 6)
c3_corr = 2 * DELTA01[3](1 / lam)
c4_corr = 2 * DELTA01[4](1 / lam)
print("    lambda=511/6: exact extra terms h dnu = 2(c1+c2)/lam + c3*%s + c4*%s" % (fs(c3_corr, 9), fs(c4_corr, 9)))
check("B3 cubic/quartic u-terms enter only at O(1/lambda^2): 2*Delta_3 = 6/lam^2 - 3/lam^3",
      c3_corr == 6 / lam ** 2 - 3 / lam ** 3)

# Corollary 3: overtone ratio.
def overtone_ratio_ok(cs, lam):
    return exact_shift(cs, lam, DELTA02) == 2 * exact_shift(cs, lam, DELTA01)

check("B4 nu_PV(0->2) == 2 nu_PV(0->1) exactly for u-quadratic E_PV (Cor. 3)",
      all(overtone_ratio_ok({1: F(p), 2: F(q)}, L) for p in [-3, 1, 7] for q in [-2, 5] for L in LAMS))
check("B5 ratio test detects u-cubic content (c3 != 0 breaks the ratio)",
      not overtone_ratio_ok({1: F(1), 2: F(1), 3: F(1)}, F(85)))
lamx = F(85)
print("    0->2 minus 2*(0->1) per unit c3 at lambda=85: %s ; per unit c4: %s" % (
    DELTA02[3](1 / lamx) * 2 - 4 * DELTA01[3](1 / lamx), DELTA02[4](1 / lamx) * 2 - 4 * DELTA01[4](1 / lamx)))

def overtone_dev_ok():
    ok = True
    for L in LAMS:
        t = 1 / L
        for c3 in [F(0), F(2), F(-5, 3)]:
            for c4 in [F(0), F(7), F(-1, 4)]:
                cs = {1: F(1, 3), 2: F(-2), 3: c3, 4: c4}
                dev = exact_shift(cs, L, DELTA02) - 2 * exact_shift(cs, L, DELTA01)
                ok = ok and dev == 2 * (c3 + c4) * (3 * t ** 2 - F(9, 2) * t ** 3)
    return ok


check("B6 h nu(0->2) - 2 h nu(0->1) == 2 (c3 + c4)(3/lam^2 - 9/(2 lam^3)) exactly (u-degree <= 4)",
      overtone_dev_ok())

# ---------------------------------------------------------------------------
# Part C. CC-ready quadrature (Theorem 4): weights for single-point E_PV values
# at nodes u_j. h Delta nu = 2 sum_j w_j E_PV(u_j) exact for deg <= N-1 in u.
# ---------------------------------------------------------------------------

def poly_mul_lin(p, r):
    # p(u) * (u - r), p as coefficient list ascending
    out = [F(0)] * (len(p) + 1)
    for i, c in enumerate(p):
        out[i + 1] += c
        out[i] -= r * c
    return out


def lagrange_basis(nodes):
    basis = []
    for j, uj in enumerate(nodes):
        p = [F(1)]
        den = F(1)
        for i, ui in enumerate(nodes):
            if i != j:
                p = poly_mul_lin(p, ui)
                den *= (uj - ui)
        basis.append([c / den for c in p])
    return basis


def delta_all(lam, K):
    t = 1 / F(lam)
    return [F(0)] + [peval(UPOLY[k], F(3, 2), t) - peval(UPOLY[k], F(1, 2), t) for k in range(1, K + 1)]


def weights(nodes, lam):
    Dk = delta_all(lam, len(nodes) + 2)
    return [sum(c * Dk[k] for k, c in enumerate(b)) for b in lagrange_basis(nodes)]


def check_quadrature(nodes, lam, w=None):
    w = weights(nodes, lam) if w is None else w
    Dk = delta_all(lam, len(nodes) + 2)
    ok = True
    for k in range(len(nodes)):  # exact for u^k, k <= N-1
        ok = ok and sum(wj * uj ** k for wj, uj in zip(w, nodes)) == Dk[k]
    return ok


print("[C] CC-ready quadrature weights (exact rational)")
lam = F(511, 6)
r = F(1, 9)
n3 = [-r, F(0), r]
w3 = weights(n3, lam)
check("C1 3-point weights reproduce exact functional for 1, u, u^2", check_quadrature(n3, lam, w3))
w3_closed = [(F(-1) / (2 * r) + 1 / (2 * r * r)) / lam, -1 / (lam * r * r), (1 / (2 * r) + 1 / (2 * r * r)) / lam]
check("C2 3-point weights equal closed form w+-=(+-1/(2r)+1/(2r^2))/lam, w0=-1/(lam r^2)", w3 == w3_closed)
check("C3 sum|w| == 2/(lam r^2) for 0<r<1 (noise amplification)",
      sum(abs(x) for x in w3) == 2 / (lam * r * r))
print("    lambda=511/6, r=1/9: w = %s ; sum|w| = %s" % ([fs(x) for x in w3], fs(sum(abs(x) for x in w3))))
n5 = [-2 * r, -r, F(0), r, 2 * r]
w5 = weights(n5, lam)
check("C4 5-point weights exact for 1,u,...,u^4", check_quadrature(n5, lam, w5))
D_ = delta_all(lam, 6)
trunc3_c3 = D_[3] - r * r * D_[1]
trunc3_c4 = D_[4] - r * r * D_[2]
check("C5 3-point truncation coefficients: c3*(Delta3 - r^2 Delta1), c4*(Delta4 - r^2 Delta2)",
      sum(wj * uj ** 3 for wj, uj in zip(w3, n3)) == r * r * D_[1]
      and sum(wj * uj ** 4 for wj, uj in zip(w3, n3)) == r * r * D_[2])
print("    3-point truncation per unit c3: %s, per unit c4: %s" % (fs(trunc3_c3, 9), fs(trunc3_c4, 9)))
print("    5-point sum|w| = %s" % fs(sum(abs(x) for x in w5)))

# Interval enclosures of the geometry displacements Q_+- = -sqrt(lam) ln(1 -+ r).
def sqrt_bracket(x, iters=80):
    lo, hi = F(0), max(F(1), F(x))
    for _ in range(iters):
        mid = (lo + hi) / 2
        if mid * mid <= x:
            lo = mid
        else:
            hi = mid
    return lo, hi


def log1p_bracket(x, N=40):
    # ln(1+x) for |x| <= 1/2: alternating/geometric tail bound |R_N| <= |x|^(N+1)/((N+1)(1-|x|))
    x = F(x)
    assert abs(x) <= F(1, 2)
    s = sum(F((-1) ** (k + 1)) * x ** k / k for k in range(1, N + 1))
    tail = abs(x) ** (N + 1) / ((N + 1) * (1 - abs(x)))
    return s - tail, s + tail


def imul(a, b):
    c = [a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]]
    return min(c), max(c)


sl = sqrt_bracket(lam)
Qp = imul(sl, tuple(sorted((-log1p_bracket(-r)[1], -log1p_bracket(-r)[0]))))
Qm = imul(sl, tuple(sorted((-log1p_bracket(r)[1], -log1p_bracket(r)[0]))))
check("C6 interval enclosures of displacements are tight (< 1e-12 wide)",
      Qp[1] - Qp[0] < F(1, 10 ** 12) and Qm[1] - Qm[0] < F(1, 10 ** 12))
print("    nodes u=+-1/9 at lambda=511/6 -> Q_+ in [%s, %s], Q_- in [%s, %s] (dimensionless normal coord.)"
      % (fs(Qp[0], 8), fs(Qp[1], 8), fs(Qm[0], 8), fs(Qm[1], 8)))

# ---------------------------------------------------------------------------
# Part D. Published data (transcribed from primary sources; see README).
# ---------------------------------------------------------------------------
# Darquie et al., Chirality 22, 870 (2010), arXiv:1007.3352v1, Table II (Hz).
DARQUIE = [("5", 884, "-3.085", "-1.152"), ("6", 1019, "-2.077", "-2.386"),
           ("10", 1012, "-1.585", "-0.102"), ("10b", 1012, "-1.021", "-0.084"),
           ("12", 1027, "+0.157", "+0.069")]
# Sunaga & Saue, Mol. Phys. 119, e1974592 (2021), arXiv:2107.00682, Table 1.
# E_PV (E_h) for H2O2, H2S2, H2Se2, H2Te2, H2Po2 and printed err (%).
SS_CCSD = ["-5.917E-19", "-2.166E-17", "-2.463E-15", "-3.536E-14", "-1.337E-12"]
SS = {
    "MP2": (["-6.525E-19", "-2.067E-17", "-2.191E-15", "-3.236E-14", "-1.390E-12"], ["-10.3", "4.6", "11.1", "8.5", "-3.9"]),
    "HF": (["-6.808E-19", "-2.160E-17", "-2.301E-15", "-3.403E-14", "-1.467E-12"], ["-15.0", "0.3", "6.6", "3.8", "-9.7"]),
    "LDA": (["-6.581E-19", "-2.659E-17", "-2.910E-15", "-4.164E-14", "-1.308E-12"], ["-11.2", "-22.7", "-18.2", "-17.7", "2.2"]),
    "BLYP": (["-6.303E-19", "-2.663E-17", "-2.864E-15", "-4.095E-14", "-1.324E-12"], ["-6.5", "-22.9", "-16.3", "-15.8", "1.0"]),
    "B3LYP": (["-6.515E-19", "-2.576E-17", "-2.796E-15", "-4.032E-14", "-1.372E-12"], ["-10.1", "-18.9", "-13.5", "-14.0", "-2.6"]),
    "CAMB3LYP": (["-6.627E-19", "-2.621E-17", "-2.941E-15", "-4.263E-14", "-1.515E-12"], ["-12.0", "-21.0", "-19.4", "-20.5", "-13.3"]),
    "PBE": (["-6.269E-19", "-2.498E-17", "-2.653E-15", "-3.814E-14", "-1.261E-12"], ["-5.9", "-15.3", "-7.7", "-7.8", "5.7"]),
    "PBE0": (["-6.487E-19", "-2.404E-17", "-2.570E-15", "-3.729E-14", "-1.313E-12"], ["-9.6", "-11.0", "-4.4", "-5.4", "1.8"]),
}
# Saleh et al., Chirality 30, 147 (2018), arXiv:1803.02770v1, Table 2.
# (molecule, mode, harm, fund, hFF, aFF, PV, shift Hz)
SALEH18 = [
    ("4-c1", "asym", 986, 982, "B3LYP", "B3LYP", "B3LYP", "0.078"),
    ("4-c1", "asym", 986, 982, "B3LYP", "B3LYP", "PBE", "0.166"),
    ("4-c1", "asym", 986, 980, "B3LYP", "PBE", "PBE", "0.163"),
    ("4-c1", "asym", 951, 944, "PBE", "PBE", "PBE", "0.195"),
    ("4-c1", "asym", 986, 982, "B3LYP", "B3LYP", "HF", "-0.828"),
    ("4-c1", "asym", 986, 966, "B3LYP", "HF", "HF", "-0.833"),
    ("4-c1", "asym", 1106, 1102, "HF", "HF", "HF", "-0.211"),
    ("4-c1", "sym", 1022, 1010, "B3LYP", "B3LYP", "B3LYP", "0.150"),
    ("4-c1", "sym", 1022, 1010, "B3LYP", "B3LYP", "PBE", "0.019"),
    ("4-c1", "sym", 1022, 969, "B3LYP", "PBE", "PBE", "0.055"),
    ("4-c1", "sym", 980, 968, "PBE", "PBE", "PBE", "0.036"),
    ("4-c1", "sym", 1022, 1010, "B3LYP", "B3LYP", "HF", "0.478"),
    ("4-c1", "sym", 1022, 1160, "B3LYP", "HF", "HF", "0.052"),
    ("4-c1", "sym", 1174, 1165, "HF", "HF", "HF", "0.344"),
    ("4-c2", "asym", 985, 981, "B3LYP", "B3LYP", "B3LYP", "-0.119"),
    ("4-c2", "asym", 985, 981, "B3LYP", "B3LYP", "PBE", "-0.237"),
    ("4-c2", "asym", 985, 979, "B3LYP", "PBE", "PBE", "-0.234"),
    ("4-c2", "asym", 950, 944, "PBE", "PBE", "PBE", "-0.271"),
    ("4-c2", "asym", 985, 981, "B3LYP", "B3LYP", "HF", "0.836"),
    ("4-c2", "asym", 985, 966, "B3LYP", "HF", "HF", "0.839"),
    ("4-c2", "asym", 1106, 1102, "HF", "HF", "HF", "0.219"),
    ("4-c2", "sym", 1021, 1010, "B3LYP", "B3LYP", "B3LYP", "-0.170"),
    ("4-c2", "sym", 1021, 1010, "B3LYP", "B3LYP", "PBE", "-0.049"),
    ("4-c2", "sym", 1021, 974, "B3LYP", "PBE", "PBE", "-0.086"),
    ("4-c2", "sym", 979, 966, "PBE", "PBE", "PBE", "-0.084"),
    ("4-c2", "sym", 1021, 1010, "B3LYP", "B3LYP", "HF", "-0.708"),
    ("4-c2", "sym", 1021, 1138, "B3LYP", "HF", "HF", "-0.182"),
    ("4-c2", "sym", 1175, 1165, "HF", "HF", "HF", "-0.056"),
]


def dec(s):
    s = s.replace("+", "") if s.startswith("+") else s
    if "E" in s:
        mant, ex = s.split("E")
        return F(mant) * F(10) ** int(ex)
    return F(s)


def half_ulp(s):
    # printed as d.ddd E k  ->  true value within +- 5 * 10^(k-4)
    mant, ex = s.split("E")
    return F(5) * F(10) ** (int(ex) - 4)


def pct_interval(v, c):
    """Rigorous interval for 100(1 - E_M/E_CC) given 4-significant-digit
    printed E_M = v and E_CC = c (both negative here)."""
    M, C = abs(dec(v)), abs(dec(c))
    hM, hC = half_ulp(v), half_ulp(c)
    rlo, rhi = (M - hM) / (C + hC), (M + hM) / (C - hC)
    return 100 * (1 - rhi), 100 * (1 - rlo)


def check_ss_transcription(ss=SS, ccsd=SS_CCSD):
    """Each printed err (rounded to 0.1, so +-0.05) must be compatible with
    the interval implied by the rounded printed energies."""
    ok = True
    for meth, (vals, errs) in ss.items():
        for v, e, c in zip(vals, errs, ccsd):
            lo, hi = pct_interval(v, c)
            if not (lo - F(5, 100) <= F(e) <= hi + F(5, 100)):
                ok = False
    return ok


print("[D] Published data integrity")
check("D1 Sunaga-Saue Table 1: all 40 printed err(%) inside the interval implied by printed E_PV",
      check_ss_transcription())
ratios = {(meth, i): dec(v) / dec(SS_CCSD[i]) for meth, (vals, _) in SS.items() for i, v in enumerate(vals)}
eps_bench = max(abs(x - 1) for x in ratios.values())
arg = max(ratios, key=lambda k: abs(ratios[k] - 1))
check("D2 max |E_M/E_CCSD - 1| over all 40 entries == 497/2166 (BLYP, H2S2)",
      eps_bench == F(497, 2166) and arg == ("BLYP", 1))
eps_hf_b3 = max(abs(ratios[(m, i)] - 1) for m in ("HF", "B3LYP") for i in range(5))
print("    eps_bench(all methods) = %s ; eps(HF,B3LYP only) = %s" % (fs(eps_bench), fs(eps_hf_b3)))
eps_bench_hi = max(max(abs(lohi / 100) for lohi in pct_interval(v, SS_CCSD[i]))
                   for meth, (vals, _) in SS.items() for i, v in enumerate(vals))
print("    rigorous upper bound on eps_bench allowing for 4-digit rounding: %s" % fs(eps_bench_hi))
check("D2b rounding-safe eps_bench upper bound < 0.2302", eps_bench_hi < F(2302, 10000))
check("D3 all E_PV ratios positive (no sign change vs CCSD in benchmark)", all(x > 0 for x in ratios.values()))

# ---------------------------------------------------------------------------
# Part E. Scale-only impossibility (Theorem 5).
# Hypothesis H(eps): E_M(q) = s_M E_CC(q) + c_M along the mode, same vibrational
# functional, |s_M - 1| <= eps. Then nu_M = s_M nu_CC. Two methods HF, DFT
# consistent with one nu_CC iff nu_HF/nu_DFT in [(1-eps)/(1+eps), (1+eps)/(1-eps)].
# ---------------------------------------------------------------------------

def eps_star(a, b):
    a, b = F(a), F(b)
    if a * b <= 0:
        return None  # impossible for every eps < 1
    R = max(a / b, b / a)
    return (R - 1) / (R + 1)


def consistent(a, b, eps):
    a, b = F(a), F(b)
    if a * b <= 0:
        return False
    rho = a / b
    return (1 - eps) / (1 + eps) <= rho <= (1 + eps) / (1 - eps)


def min_shape(a, b, eps):
    """S(eps) = min over x real, s1,s2 in [1-eps,1+eps] of |a - s1 x| + |b - s2 x|.
    Each term is convex piecewise linear in x on x>=0 and on x<=0; minimum at a
    breakpoint x in {a/(1+-eps), b/(1+-eps)} or x = 0."""
    a, b = F(a), F(b)
    lo, hi = 1 - eps, 1 + eps

    def dist(c, x):
        ends = sorted((lo * x, hi * x))
        if c < ends[0]:
            return ends[0] - c
        if c > ends[1]:
            return c - ends[1]
        return F(0)

    cands = [F(0), a / lo, a / hi, b / lo, b / hi]
    return min(dist(a, x) + dist(b, x) for x in cands)


print("[E] Scale-only impossibility for HF/DFT pairs (Darquie et al. 2010, Table II)")
ok_e = True
for name, freq, hf, dft in DARQUIE:
    es = eps_star(dec(hf), dec(dft))
    S = min_shape(dec(hf), dec(dft), eps_bench)
    flag = "EXCLUDED at eps_bench" if not consistent(dec(hf), dec(dft), eps_bench) else "consistent at eps_bench"
    print("    cmpd %-4s %4d cm-1 HF %7s DFT %7s : eps* = %s (%s); min shape error S = %s Hz"
          % (name, freq, hf, dft, fs(es) if es is not None else "none(<1)", flag, fs(S)))
check("E1 compound 10: eps* == 1483/1687 exactly", eps_star(dec("-1.585"), dec("-0.102")) == F(1483, 1687))
check("E2 compound 10 excluded under H(eps_bench) and under H(1/2) and H(4/5)",
      not consistent(dec("-1.585"), dec("-0.102"), eps_bench)
      and not consistent(dec("-1.585"), dec("-0.102"), F(1, 2))
      and not consistent(dec("-1.585"), dec("-0.102"), F(4, 5)))
check("E3 compounds 5, 10, 10b, 12 excluded at eps_bench; compound 6 consistent",
      [consistent(dec(h), dec(d), eps_bench) for _, _, h, d in DARQUIE] == [False, True, False, False, False])
S10 = min_shape(dec("-1.585"), dec("-0.102"), eps_bench)
check("E4 compound 10 min shape error S(eps_bench) == 1.585*(1-e)/(1+e) - 0.102 with e=eps_bench",
      S10 == F(1585, 1000) * (1 - eps_bench) / (1 + eps_bench) - F(102, 1000))
print("    compound 10: S(eps_bench) = %s Hz = %s" % (fs(S10), S10))

print("[E'] Same-vibration pairs (Saleh et al. 2018, hFF = aFF = B3LYP): scale test")
SAME_VIB = [("4-c1", "asym"), ("4-c1", "sym"), ("4-c2", "asym"), ("4-c2", "sym")]


def same_vib(mol, mode, pv):
    for r_ in SALEH18:
        if r_[0] == mol and r_[1] == mode and r_[4] == "B3LYP" and r_[5] == "B3LYP" and r_[6] == pv:
            return dec(r_[7])


res_hf, res_pbe = [], []
for mol, mode in SAME_VIB:
    b3, hf, pbe = same_vib(mol, mode, "B3LYP"), same_vib(mol, mode, "HF"), same_vib(mol, mode, "PBE")
    e1, e2 = eps_star(hf, b3), eps_star(pbe, b3)
    res_hf.append(consistent(hf, b3, eps_bench)); res_pbe.append(consistent(pbe, b3, eps_bench))
    print("    %s %-4s: HF vs B3LYP eps* = %s ; PBE vs B3LYP eps* = %s"
          % (mol, mode, fs(e1) if e1 is not None else "none (sign flip)", fs(e2) if e2 is not None else "none (sign flip)"))
check("E5 HF vs B3LYP at fixed vibration: scale-consistent in 0 of 4 modes at eps_bench", res_hf == [False] * 4)
check("E6 PBE vs B3LYP at fixed vibration: scale-consistent in 0 of 4 modes at eps_bench", res_pbe == [False] * 4)

# ---------------------------------------------------------------------------
# Part F. Factorial decomposition of Saleh et al. 2018 Table 2 (Theorem 6).
# Linear functional: nu = L_{hFF,aFF}[E_PV^{PV-method}].
# ---------------------------------------------------------------------------

def row(mol, mode, h, a, p, data=SALEH18):
    for r_ in data:
        if r_[0] == mol and r_[1] == mode and r_[4] == h and r_[5] == a and r_[6] == p:
            return dec(r_[7])
    raise KeyError((mol, mode, h, a, p))


print("[F] Factorial decomposition of Saleh et al. 2018 Table 2 (Hz)")
modes = [("4-c1", "asym"), ("4-c1", "sym"), ("4-c2", "asym"), ("4-c2", "sym")]
elec_hf, elec_pbe, aff_hf, hff_hf = [], [], [], []
for mol, mode in modes:
    base = row(mol, mode, "B3LYP", "B3LYP", "B3LYP")
    e_hf = row(mol, mode, "B3LYP", "B3LYP", "HF") - base
    e_pbe = row(mol, mode, "B3LYP", "B3LYP", "PBE") - base
    a_hf = row(mol, mode, "B3LYP", "HF", "HF") - row(mol, mode, "B3LYP", "B3LYP", "HF")
    h_hf = row(mol, mode, "HF", "HF", "HF") - row(mol, mode, "B3LYP", "HF", "HF")
    tot = row(mol, mode, "HF", "HF", "HF") - base
    elec_hf.append(e_hf); elec_pbe.append(e_pbe); aff_hf.append(a_hf); hff_hf.append(h_hf)
    print("    %s %-4s: PV-method B3LYP->HF %s | B3LYP->PBE %s | aFF B3LYP->HF %s | hFF B3LYP->HF %s | total %s"
          % (mol, mode, fs(e_hf, 3), fs(e_pbe, 3), fs(a_hf, 3), fs(h_hf, 3), fs(tot, 3)))
    check("F0 telescoping identity %s %s: total == PV + aFF + hFF" % (mol, mode), tot == e_hf + a_hf + h_hf)
check("F1 min |PV-method effect B3LYP->HF| == 0.328 Hz", min(abs(x) for x in elec_hf) == F(328, 1000))
check("F2 max |PV-method effect B3LYP->PBE| == 0.131 Hz < 0.328 Hz",
      max(abs(x) for x in elec_pbe) == F(131, 1000))
signflip = [(mol, mode) for (mol, mode) in modes
            if row(mol, mode, "B3LYP", "B3LYP", "B3LYP") * row(mol, mode, "B3LYP", "B3LYP", "HF") < 0]
check("F3 sign flip B3LYP vs HF PV-method at fixed vibration in 2 of 4 modes (4-c1 asym, 4-c2 asym)",
      signflip == [("4-c1", "asym"), ("4-c2", "asym")])
lam_rows = {}
for mol, mode in modes:
    for r_ in SALEH18:
        if r_[0] == mol and r_[1] == mode and r_[4] == "B3LYP" and r_[5] == "B3LYP" and r_[6] == "B3LYP":
            lam_rows[(mol, mode)] = F(r_[2], r_[2] - r_[3])
print("    Morse lambda = harm/(harm-fund) for B3LYP/B3LYP rows:",
      {k[0] + " " + k[1]: str(v) for k, v in lam_rows.items()})
check("F4 lambda values (Morse model) for B3LYP rows: 493/2, 511/6, 985/4, 1021/11",
      [lam_rows[m] for m in modes] == [F(493, 2), F(511, 6), F(985, 4), F(1021, 11)])
# anharmonic lever 3/(2 sqrt(lambda)) enclosures
for m_ in modes:
    lo, hi = sqrt_bracket(lam_rows[m_])
    print("    %s %-4s: 3/(2 sqrt(lambda)) in [%s, %s]" % (m_[0], m_[1], fs(F(3, 2) / hi, 6), fs(F(3, 2) / lo, 6)))

# ---------------------------------------------------------------------------
# Part G. Precision budget (Corollary 7).
# 3-point stencil u = 0, +-r with lambda r^2 = 1 has sum|w| = 2, so
# |delta(h nu)| <= 2 * 2 * eps = 4 eps for independent point errors <= eps.
# ---------------------------------------------------------------------------
print("[G] Precision budget for CC single points")
gap10 = (dec("-0.102") - dec("-1.585")) / 2
eps10 = gap10 / 4
gap_dft = min(abs(x) for x in elec_pbe) / 2
eps_dft = gap_dft / 4
print("    compound 10 half-gap HF/DFT = %s Hz -> per-point eps < %s Hz" % (fs(gap10), fs(eps10)))
print("    smallest B3LYP/PBE PV-method gap/2 = %s Hz -> per-point eps < %s Hz" % (fs(gap_dft), fs(eps_dft)))
check("G1 per-point tolerance for compound 10 == 1483/8000 Hz", eps10 == F(1483, 8000))
check("G2 per-point tolerance to separate B3LYP from PBE == 11/1000 Hz", eps_dft == F(11, 1000))
check("G3 amplification identity: lambda r^2 = 1 => sum|w| = 2 (exact at lambda=81, r=1/9)",
      sum(abs(x) for x in weights([-F(1, 9), F(0), F(1, 9)], F(81))) == 2)

# ---------------------------------------------------------------------------
# Part H. Negative controls: each mutation must make a check fail.
# ---------------------------------------------------------------------------
print("[H] Negative controls (each mutated input must be rejected)")
mutations = []
mutations.append(("M1 Hellmann-Feynman sign flipped: Y1 = 1 + m t",
                  lambda: check_closed_forms(u_moments_poly(KMAX, y1={(0, 0): F(1), (1, 1): F(1)}))))
mutations.append(("M2 hypervirial coefficient (2k+1) -> (2k+2)",
                  lambda: check_two_routes(u_moments_poly(KMAX, rec_shift=1))))
mutations.append(("M3 Laguerre normalization shifted by one Gamma step",
                  lambda: check_two_routes(UPOLY, norm_shift=1)))
bad01 = dict(DELTA01); bad01[3] = lambda t: 3 * t ** 2
mutations.append(("M4 Delta_3 with t^3 term dropped", lambda: check_deltas(UPOLY, bad01, DELTA02)))
bad02 = dict(DELTA02); bad02[4] = lambda t: 9 * t ** 2 - 8 * t ** 3
mutations.append(("M5 Delta_4^{0->2} coefficient 17/2 -> 8", lambda: check_deltas(UPOLY, DELTA01, bad02)))
mutations.append(("M6 MacLaurin reading of printed formula claimed exact",
                  lambda: check_vpt_exact("maclaurin")))
w_bad = list(w3); w_bad[1] = w_bad[1] * F(101, 100)
mutations.append(("M7 3-point centre weight perturbed by 1%", lambda: check_quadrature(n3, lam, w_bad)))
ss_bad = {k: (list(v[0]), list(v[1])) for k, v in SS.items()}
ss_bad["B3LYP"][0][3] = "-4.302E-14"
mutations.append(("M8 Sunaga-Saue B3LYP/H2Te2 digit transposition", lambda: check_ss_transcription(ss_bad)))
mutations.append(("M9 compound 10 DFT value 0.102 -> 1.020 makes pair scale-consistent at eps_bench",
                  lambda: not consistent(dec("-1.585"), dec("-1.020"), eps_bench)))
sal_bad = [list(x) for x in SALEH18]
sal_bad[11][7] = "0.378"   # 4-c1 sym, hFF=aFF=B3LYP, PV=HF: 0.478 -> 0.378


def min_elec_hf(data):
    return min(abs(row(mo, md, "B3LYP", "B3LYP", "HF", data) - row(mo, md, "B3LYP", "B3LYP", "B3LYP", data))
               for mo, md in modes)


check("F1b min |PV-method effect| recomputed by helper == 0.328 Hz", min_elec_hf(SALEH18) == F(328, 1000))
mutations.append(("M10 Saleh 4-c1 sym HF PV-method value 0.478 -> 0.378 (F1 must fail)",
                  lambda: min_elec_hf(sal_bad) == F(328, 1000)))
mutations.append(("M11 overtone ratio claimed with c3 != 0",
                  lambda: overtone_ratio_ok({1: F(1), 2: F(1), 3: F(1)}, F(85))))
mutations.append(("M12 eps* formula with (R-1)/R instead of (R-1)/(R+1)",
                  lambda: (lambda R: (R - 1) / R)(F(1585, 102)) == F(1483, 1687)))
caught = 0
for name, fn in mutations:
    res = fn()
    det = (res is False)
    caught += det
    print(("CAUGHT  " if det else "MISSED  ") + name)
check("H0 all %d negative controls caught (>= 8 required)" % len(mutations),
      caught == len(mutations) and len(mutations) >= 8)

print("=" * 78)
print("SUMMARY: %d checks passed, %d failed; %d/%d mutations caught"
      % (len(PASSED), len(FAILED), caught, len(mutations)))
print("VERDICT: " + ("ALL CHECKS PASSED" if not FAILED else "FAILURES PRESENT"))
sys.exit(0 if not FAILED else 1)
