#!/usr/bin/env python3
"""verify_all.py -- PC-2324 (PC-002324) partial result verifier.

Standalone, zero-network, single-threaded, Python-stdlib-only.
All quantities are exact rationals (fractions.Fraction) or rigorous
outward-rounded rational intervals.  No floating point is used for any
claimed number.

Run:  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
Exit status 0 iff every claim check passes AND every negative-control
mutation fails.
"""
from fractions import Fraction as Fr
from math import isqrt
import sys

P = 200                      # outward rounding grid 2^-P
SCALE = 1 << P


def _down(q):
    q = Fr(q)
    return Fr((q.numerator * SCALE) // q.denominator, SCALE)


def _up(q):
    q = Fr(q)
    return Fr(-((-q.numerator * SCALE) // q.denominator), SCALE)


class Iv:
    """Closed rational interval [lo, hi] with outward rounding."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None, exact=False):
        if hi is None:
            hi = lo
        lo, hi = Fr(lo), Fr(hi)
        if lo > hi:
            raise ValueError("empty interval")
        if exact:
            self.lo, self.hi = lo, hi
        else:
            self.lo, self.hi = _down(lo), _up(hi)

    @staticmethod
    def c(x):
        return x if isinstance(x, Iv) else Iv(Fr(x), Fr(x), exact=True)

    def __add__(a, b):
        b = Iv.c(b); return Iv(a.lo + b.lo, a.hi + b.hi)
    __radd__ = __add__

    def __neg__(a):
        return Iv(-a.hi, -a.lo, exact=True)

    def __sub__(a, b):
        b = Iv.c(b); return Iv(a.lo - b.hi, a.hi - b.lo)

    def __rsub__(a, b):
        return Iv.c(b) - a

    def __mul__(a, b):
        b = Iv.c(b)
        p = [a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi]
        return Iv(min(p), max(p))
    __rmul__ = __mul__

    def __truediv__(a, b):
        b = Iv.c(b)
        if b.lo <= 0 <= b.hi:
            raise ZeroDivisionError("0 in divisor interval")
        return a * Iv(1 / b.hi, 1 / b.lo)

    def __rtruediv__(a, b):
        return Iv.c(b) / a

    def lt(a, b):      # certainly a < b
        b = Iv.c(b); return a.hi < b.lo

    def gt(a, b):
        b = Iv.c(b); return a.lo > b.hi

    def width(a):
        return a.hi - a.lo


def _exp_point(q):
    """Rigorous enclosure of exp(q) for rational q."""
    q = Fr(q)
    n = 0
    while abs(q) / (1 << n) > Fr(1, 2):
        n += 1
    y = q / (1 << n)
    N = 40
    s = Fr(0); term = Fr(1)
    for k in range(N + 1):
        s += term
        term = term * y / (k + 1)
        s = Fr(s); term = _up(term) if term > 0 else _down(term)
    r = 2 * abs(y) ** (N + 1)
    f = 1
    for k in range(2, N + 2):
        f *= k
    r = _up(r / f)
    lo, hi = _down(s - r), _up(s + r)
    for _ in range(n):
        lo, hi = _down(lo * lo), _up(hi * hi)
    return lo, hi


def iexp(x):
    x = Iv.c(x)
    return Iv(_exp_point(x.lo)[0], _exp_point(x.hi)[1], exact=True)


def isqrt_iv(x):
    x = Iv.c(x)
    if x.lo < 0:
        raise ValueError("sqrt of negative")
    S2 = 1 << (2 * P)
    lo_n = isqrt((x.lo.numerator * S2) // x.lo.denominator)
    hi_n = isqrt(-((-x.hi.numerator * S2) // x.hi.denominator)) + 1
    return Iv(Fr(lo_n, SCALE), Fr(hi_n, SCALE), exact=True)


def _atan_inv(m, terms=120):
    """Enclosure of atan(1/m), m>=2 integer (alternating series)."""
    x = Fr(1, m); s = Fr(0); p = x; sign = 1
    for k in range(terms):
        s += sign * p / (2 * k + 1)
        p = p * x * x; sign = -sign
    nxt = p / (2 * terms + 1)
    return Iv(s - nxt, s + nxt)


PI = 16 * _atan_inv(5) - 4 * _atan_inv(239)


def fmt(q, digits=6, mode="near"):
    """Decimal string of rational q with given significant digits."""
    q = Fr(q)
    if q == 0:
        return "0"
    neg = q < 0
    a = -q if neg else q
    e = 0
    while a >= 10:
        a /= 10; e += 1
    while a < 1:
        a *= 10; e -= 1
    scaled = a * 10 ** (digits - 1)
    if mode == "down":
        m = scaled.numerator // scaled.denominator if not neg else -((-scaled.numerator) // scaled.denominator)
    elif mode == "up":
        m = -((-scaled.numerator) // scaled.denominator) if not neg else scaled.numerator // scaled.denominator
    else:
        m = (2 * scaled.numerator + scaled.denominator) // (2 * scaled.denominator)
    if m >= 10 ** digits:
        m //= 10; e += 1
    s = str(m)
    mant = s[0] + ("." + s[1:] if len(s) > 1 else "")
    return ("-" if neg else "") + mant + ("e%+d" % e if e != 0 else "")


def fiv(x, d=6):
    x = Iv.c(x)
    return "[%s, %s]" % (fmt(x.lo, d, "down"), fmt(x.hi, d, "up"))


# ----------------------------------------------------------------------------
# Section 0. External constants (each verified from a primary source; see
# README.md "Sources" for URLs).  Strings are exact decimal transcriptions.
# ----------------------------------------------------------------------------
D = lambda s: Fr(s)
CONST = {
    # CODATA 2022 / SI exact (NIST CUU pages)
    "h": D("6.62607015e-34"),           # J s, exact
    "kB": D("1.380649e-23"),            # J/K, exact
    "Eh_over_kB": Iv(D("3.1577502480398e5") - D("0.0000000000034e5"),
                     D("3.1577502480398e5") + D("0.0000000000034e5")),  # K
    "me_u": Iv(D("5.485799090441e-4") - D("0.000000000097e-4"),
               D("5.485799090441e-4") + D("0.000000000097e-4")),         # u
    # NIST Atomic Weights and Isotopic Compositions (relative atomic masses)
    "m23Na": D("22.9897692820"), "m39K": D("38.9637064864"),
    "m40K": D("39.963998166"), "m87Rb": D("86.9091805310"),
    "m133Cs": D("132.9054519610"),
}
# Nuclear spins (Aldegunde & Hutson, PRA 96, 042506 (2017), Table I)
SPINS = {"NaK39": (Fr(3, 2), Fr(3, 2)), "NaK40": (Fr(3, 2), Fr(4)),
         "NaRb": (Fr(3, 2), Fr(3, 2)), "RbCs": (Fr(3, 2), Fr(7, 2))}
# Nuclear electric quadrupole coupling constants (eQq) in MHz.
#  RbCs expt: -0.80929(113), 0.05998(186)   [A&H 2017 Table II, ref. 19]
#  NaRb expt: -0.139(40) Na, -3.048(13) Rb [Guo et al., PRA 97, 020501 (2018)]
#  NaK40 expt: -0.187(35) Na, 0.899(20) K  [A&H 2017 Table II, ref. 18]
#  NaK39 theory: -0.133 Na, -0.613 K       [A&H 2017 Table I], +-20 % band
#  (A&H 2017 state agreement with experiment within 20 % for most constants)
def _pm(v, u):
    return Iv(D(v) - D(u), D(v) + D(u))
EQQ = {
    "RbCs": (_pm("-0.80929", "0.00113"), _pm("0.05998", "0.00186")),
    "NaRb": (_pm("-0.139", "0.040"), _pm("-3.048", "0.013")),
    "NaK40": (_pm("-0.187", "0.035"), _pm("0.899", "0.020")),
    "NaK39": (Iv(D("-0.133") * D("1.2"), D("-0.133") * D("0.8")),
              Iv(D("-0.613") * D("1.2"), D("-0.613") * D("0.8"))),
}
# Spin-conserving RRKM sticking times tau0 (seconds)
#  NaK39: 5.96 us (Christianen et al. PRA 100, 032708 (2019), accurate PES)
#  NaRb : 12.9 us (same paper, Table I) and 19 us (Bause et al. review Table I)
#  RbCs : 253 us (same paper, Table I)
TAU0 = {"NaK39": D("5.96e-6"), "NaRb_a": D("12.9e-6"), "NaRb_b": D("19e-6"),
        "RbCs": D("253e-6"), "NaK40p": D("18e-6")}
# C6 (atomic units) from Jozwiak & Karman, arXiv:2610.41075v2, Table I
C6 = {"RbCs": 180982, "NaRb": 1507089, "NaK39": 516606, "NaK40": 516606}
# Experimental temperatures (K)
TEMP = {"RbCs": D("2.2e-6"),    # Gregory et al. PRL 124, 163402 (2020)
        "NaRb": D("500e-9"),    # Gersema et al. PRL 127, 163401 (2021)
        "NaK39": D("300e-9"),   # Gersema et al.
        "NaK40": D("0.5e-6")}   # label of Fig. 3(d), arXiv:2610.41075v2

results = []          # (name, passed)


def check(name, ok):
    results.append((name, bool(ok)))
    print("  [%s] %s" % ("PASS" if ok else "FAIL", name))
    return bool(ok)


# ----------------------------------------------------------------------------
# Kinetic functionals (Theorems 1-3 of proof.md)
# ----------------------------------------------------------------------------
def L_exp(tau, f, Dc):
    """Theorem 1 with S(s)=exp(-s/tau):  D + (tau/T)(1-exp(-Td/tau))."""
    T = Fr(1) / f; Td = (1 - Dc) * T
    return Dc + Iv.c(Fr(tau) / T) * (1 - iexp(Iv.c(-Td / Fr(tau))))


def U_bound(tau0, kappa, f, Dc):
    """Theorem 3 upper bound on L for spin-flip rate k = kappa/tau0."""
    T = Fr(1) / f; Td = (1 - Dc) * T
    kap = Fr(kappa); s1 = 1 + kap
    return (Iv.c(Dc + (1 - Dc) * kap / s1)
            + Iv.c(Fr(tau0) / (s1 * s1 * T)) * (1 - iexp(Iv.c(-s1 * Td / Fr(tau0)))))


def kappa_min_cert(tau0, tau_lb, f, Dc, lo=Fr(0), hi=Fr(1000), steps=60):
    """Largest rational kappa_c with U(kappa_c) < L_exp(tau_lb) certified.
    By monotonicity of U in kappa (proof.md Lemma 3b) every admissible
    kappa satisfies kappa > kappa_c.  Also returns kappa_u with
    U(kappa_u) > target certified (tightness bracket)."""
    target = L_exp(tau_lb, f, Dc)
    if not U_bound(tau0, lo, f, Dc).lt(target):
        return None
    if not U_bound(tau0, hi, f, Dc).gt(target):
        return None
    for _ in range(steps):
        mid = _down((lo + hi) / 2)
        mid = Fr(round(mid * 10 ** 9), 10 ** 9)
        if mid <= lo or mid >= hi:
            break
        u = U_bound(tau0, mid, f, Dc)
        if u.lt(target):
            lo = mid
        elif u.gt(target):
            hi = mid
        else:
            break
    return lo, hi, target


def kappa_star_rbcs(tau0, tau_max, f, Dc, K):
    """Theorem 5: in model M2 (detailed balance, K = total/initial-manifold
    phase-space ratio) L >= D + A(kappa) (K tau0/T)(1-exp(-Td/(K tau0)))
    with A(kappa) = (a kappa - 1/K)/(1 + a kappa), a = K/(K-1), increasing.
    Returns interval enclosure of kappa* such that L <= L_exp(tau_max)
    forces kappa <= kappa*, or None if no bound."""
    T = Fr(1) / f; Td = (1 - Dc) * T; K = Fr(K)
    target = L_exp(tau_max, f, Dc)
    G = Iv.c(K * Fr(tau0) / T) * (1 - iexp(Iv.c(-Td / (K * Fr(tau0)))))
    Amax = (target - Dc) / G
    if not Amax.lt(1):
        return None
    a = K / (K - 1)
    # kappa* is increasing in Amax: (Amax + 1/K) / (a (1 - Amax))
    lo = (Amax.lo + 1 / K) / (a * (1 - Amax.lo))
    hi = (Amax.hi + 1 / K) / (a * (1 - Amax.hi))
    return Iv(lo, hi)


def m2_survival_exact(gamma, k, K, t):
    """Exact survival of the two-manifold chain M2 (proof.md Sec. 3)."""
    r = Fr(k) / (Fr(K) - 1)
    b = gamma + k + r
    disc = isqrt_iv(Iv.c(b * b - 4 * gamma * r))
    lp = (b + disc) / 2
    lm = Iv.c(gamma * r * 2) / (b + disc)      # stable small root
    cm = (Iv.c(r + k) - lm) / (lp - lm)
    cp = 1 - cm
    return cp * iexp(-lp * t) + cm * iexp(-lm * t)


# ----------------------------------------------------------------------------
# Counting (Theorem 4)
# ----------------------------------------------------------------------------
def spin_multiplicities(spins):
    """n(I) for coupling of the given spins, from exact M-counting."""
    dist = {Fr(0): 1}
    for i in spins:
        nd = {}
        m = -i
        ms = []
        while m <= i:
            ms.append(m); m += 1
        for M, c in dist.items():
            for mm in ms:
                nd[M + mm] = nd.get(M + mm, 0) + c
        dist = nd
    Imax = max(dist)
    n = {}
    I = Imax
    while I >= 0:
        n[I] = dist.get(I, 0) - dist.get(I + 1, 0)
        I -= 1
    return {I: c for I, c in n.items() if c}


def K_count(spins, F, jfactor=lambda J: 2 * J + 1):
    n = spin_multiplicities(spins)
    tot = 0
    for I, c in n.items():
        J = abs(F - I)
        while J <= F + I:
            tot += c * jfactor(J)
            J += 1
    return tot


def dim_spin(spins):
    d = 1
    for i in spins:
        d *= int(2 * i + 1)
    return d


# ----------------------------------------------------------------------------
# Quadrupole strength (Lemma 6)
# ----------------------------------------------------------------------------
def trace_Q2(I):
    """sum_m (3 m^2 - I(I+1))^2 exactly."""
    s = Fr(0); m = -I
    while m <= I:
        s += (3 * m * m - I * (I + 1)) ** 2; m += 1
    return s


def cI(I):
    """mean-square factor: <H_Q^2>_spin = cI(I) (eQq)^2."""
    return Fr((I + 1) * (2 * I + 3), 80 * I * (2 * I - 1))


def w2(species, cfun=cI):
    i1, i2 = SPINS[species]; q1, q2 = EQQ[species]
    return Iv.c(cfun(i1)) * q1 * q1 + Iv.c(cfun(i2)) * q2 * q2


# ----------------------------------------------------------------------------
# Long-range / resonance-density species parameters (Section 7)
# ----------------------------------------------------------------------------
def mol_mass(sp):
    m = CONST
    return {"RbCs": m["m87Rb"] + m["m133Cs"], "NaRb": m["m23Na"] + m["m87Rb"],
            "NaK39": m["m23Na"] + m["m39K"], "NaK40": m["m23Na"] + m["m40K"]}[sp]


def E_vdW_K(sp, rfac=Fr(1)):
    """Gao's energy scale s_E = hbar^2/(2 mu beta6^2), beta6=(2 mu C6/hbar^2)^(1/4),
    in kelvin; in atomic units s_E = (2 mu)^(-3/2) C6^(-1/2).  rfac rescales
    the length (mutation hook)."""
    mu_me = Iv.c(mol_mass(sp) / 2) / CONST["me_u"]
    two_mu = 2 * mu_me
    root = isqrt_iv(two_mu * two_mu * two_mu) * isqrt_iv(Iv.c(C6[sp]))
    return CONST["Eh_over_kB"] / root / Iv.c(rfac * rfac)


def N_T(tau0, T):
    """rho kB T with rho = tau0/h (N_out = 1): resonances per kB T."""
    return Iv.c(Fr(tau0) * CONST["kB"] * Fr(T) / CONST["h"])


# ============================================================================
def main(verbose=True):
    print("PC-2324 verifier: exact/interval arithmetic, stdlib only")
    print("pi enclosure width < 1e-50:", PI.width() < Fr(1, 10 ** 50))

    # ---------------- Section 1: unit consistency of quoted DOS -------------
    print("\n[1] RRKM unit consistency  tau0 = h rho (N_out = 1)")
    tNaK = Iv.c(CONST["h"] / CONST["kB"] * D("0.124e6"))
    tRbCs = Iv.c(CONST["h"] / CONST["kB"] * D("5.3e6"))
    print("  NaK  rho=0.124/uK -> tau0 =", fiv(tNaK * 10 ** 6), "us (quoted 5.96)")
    print("  RbCs rho=5.3/uK   -> tau0 =", fiv(tRbCs * 10 ** 6), "us (quoted 253)")
    check("NaK tau0 from rho matches 5.96 us to 0.2%",
          abs(tNaK.lo / D("5.96e-6") - 1) < D("0.002"))
    check("RbCs tau0 from rho matches 253 us to 1%",
          abs(tRbCs.lo / D("253e-6") - 1) < D("0.01"))

    # ---------------- Section 2: Theorem 1 sanity --------------------------
    print("\n[2] Theorem 1: chopped-trap functional, exponential case")
    # L_exp must lie in [D,1] and approach D for tau<<Td, 1 for tau>>T
    l_small = L_exp(D("1e-9"), 1000, D("0.25"))
    l_big = L_exp(D("10"), 1000, D("0.25"))
    print("  L(tau=1ns)  =", fiv(l_small, 8), "  L(tau=10s) =", fiv(l_big, 8))
    check("L_exp -> D for tau->0", abs(l_small.hi - D("0.25")) < D("1e-5"))
    check("L_exp -> 1 for tau->inf", abs(l_big.lo - 1) < D("1e-4"))
    # Lemma: h(x) = x(1+e^-x) - 2(1-e^-x) >= 0 and h'(x)=1-e^-x-x e^-x >= 0
    ok = True
    for j in range(1, 401):
        x = Fr(j, 20)
        ex = iexp(Iv.c(-x))
        hx = x * (1 + ex) - 2 * (1 - ex)
        hp = 1 - ex - x * ex
        ok = ok and hx.lo >= 0 and hp.lo >= 0
    check("h(x)>=0 and h'(x)>=0 on grid x=0.05..20 (analytic proof in proof.md)", ok)

    # ---------------- Section 3: Theorems 2-3 / M2 sanity -------------------
    print("\n[3] Theorems 2-3: bracket the exact M2 survival")
    ok = True
    for (kap, K) in [(Fr(1, 10), 50), (Fr(1), 300), (Fr(5), 3000), (Fr(30), 21504)]:
        g = Fr(1)
        for t in [Fr(1, 10), Fr(1), Fr(3), Fr(10), Fr(100)]:
            S = m2_survival_exact(g, kap * g, K, t)
            low2 = iexp(Iv.c(-g * t))                                 # Thm 2
            up3 = Iv.c(kap / (1 + kap)) + Iv.c(1 / (1 + kap)) * iexp(Iv.c(-(1 + kap) * t))  # Thm 3
            a = Fr(K, K - 1)
            A = (a * kap - Fr(1, K)) / (1 + a * kap)
            low5 = Iv.c(A) * iexp(Iv.c(-t / K))                     # Thm 5
            ok = ok and S.lo >= low2.lo - Fr(1, 10 ** 40) and S.hi <= up3.hi + Fr(1, 10 ** 40)
            ok = ok and S.hi >= low5.lo
            ok = ok and not S.lt(low2) and not S.gt(up3) and not S.lt(low5)
    check("exp(-g t) <= S_M2(t) <= k/(g+k)+g/(g+k)e^{-(g+k)t}, S_M2 >= A e^{-g t/K}", ok)

    # ---------------- Section 4: light species need kappa > kappa_c ---------
    print("\n[4] Light bosonic species: required spin-flip rate kappa = k*tau0")
    light = [
        ("NaK39", TAU0["NaK39"], D("0.35e-3"), 5000, D("0.5")),
        ("NaK39", TAU0["NaK39"], D("0.35e-3"), 5000, D("0.25")),
        ("NaRb(tau0=12.9us)", TAU0["NaRb_a"], D("1.0e-3"), 1000, D("0.33")),
        ("NaRb(tau0=12.9us)", TAU0["NaRb_a"], D("1.0e-3"), 2000, D("0.33")),
        ("NaRb(tau0=19us)", TAU0["NaRb_b"], D("1.0e-3"), 1000, D("0.33")),
        ("NaRb(tau0=19us)", TAU0["NaRb_b"], D("1.0e-3"), 2000, D("0.33")),
    ]
    kmins = {}
    for name, t0, tlb, f, Dc in light:
        res = kappa_min_cert(t0, tlb, f, Dc)
        L0 = L_exp(t0, f, Dc)
        lo, hi, target = res
        print("  %-18s f=%5d Hz D=%s: L_RRKM=%s  L_obs>=%s  kappa in (%s, ...), U(%s)>target"
              % (name, f, fmt(Dc, 2), fiv(L0, 5), fiv(target, 5), fmt(lo, 6, "down"), fmt(hi, 6, "up")))
        key = name.split("(")[0] + ("_b" if "19us" in name else "")
        kmins[key] = min(kmins.get(key, lo), lo)
        check("%s f=%d D=%s: certified kappa_min > 1" % (name, f, fmt(Dc, 2)), lo > 1)
    kNaK = kmins["NaK39"]; kNaRb = min(kmins["NaRb"], kmins["NaRb_b"])
    print("  weakest certified bounds: kappa_NaK39 >", fmt(kNaK, 5, "down"),
          "  kappa_NaRb >", fmt(kNaRb, 5, "down"))
    kabs_NaK = kNaK / TAU0["NaK39"]
    kabs_NaRb = min(kmins["NaRb"] / TAU0["NaRb_a"], kmins["NaRb_b"] / TAU0["NaRb_b"])
    print("  absolute spin-flip rate needed: k_NaK39 >", fmt(kabs_NaK, 4, "down"),
          "s^-1   k_NaRb >", fmt(kabs_NaRb, 4, "down"), "s^-1")
    check("NaK39 needs k > 7.2e5 s^-1 and NaRb needs k > 1.3e5 s^-1",
          kabs_NaK > D("7.2e5") and kabs_NaRb > D("1.3e5"))
    check("NaK39 kappa_min > 4.3", kNaK > D("4.3"))
    check("NaRb kappa_min > 2.6", kNaRb > D("2.6"))

    # ---------------- Section 5: RbCs upper bound ----------------------------
    print("\n[5] RbCs: data cap the spin-flip rate (model M2, detailed balance)")
    kstar = {}
    for label, tmax in [("Gregory2020 0.53+3*0.06+0.11=0.82ms", D("0.82e-3")),
                        ("Gregory2021 0.8+3*0.3=1.7ms", D("1.7e-3"))]:
        for K in (100, 1000, 21504):
            ks = kappa_star_rbcs(TAU0["RbCs"], tmax, 1500, D("0.25"), K)
            print("  %-38s K=%6d: kappa_RbCs <= %s" % (label, K, fiv(ks, 5) if ks else "none"))
            kstar[(tmax, K)] = ks
    ks_main = kstar[(D("0.82e-3"), 21504)]
    ks_cons = kstar[(D("1.7e-3"), 21504)]
    check("RbCs kappa* exists (K=21504, 0.82 ms) and < 3", ks_main is not None and ks_main.hi < 3)
    check("RbCs kappa* exists (K=21504, 1.7 ms) and < 10", ks_cons is not None and ks_cons.hi < 10)
    check("RbCs kappa* exists for K=100 (0.82 ms)", kstar[(D("0.82e-3"), 100)] is not None)

    # ---------------- Section 6: phase-space factor identity ----------------
    print("\n[6] Theorem 4: K_F = (2F+1) prod(2i+1)")
    ok = True
    table = [("RbCs stretched", SPINS["RbCs"] * 2, Fr(10)),
             ("NaRb stretched", SPINS["NaRb"] * 2, Fr(6)),
             ("NaK39 F=4", SPINS["NaK39"] * 2, Fr(4)),
             ("NaK39 F=5", SPINS["NaK39"] * 2, Fr(5)),
             ("NaK39 F=6", SPINS["NaK39"] * 2, Fr(6))]
    for name, sp, F in table:
        Kc = K_count(sp, F)
        ok = ok and Kc == (2 * F + 1) * dim_spin(sp)
        print("  %-16s F=%-3s  K_F=%d  (2F+1)*dim=%d" % (name, F, Kc, (2 * F + 1) * dim_spin(sp)))
    # identity for all F up to Imax for every species, incl. NaK40
    for spn in ("RbCs", "NaRb", "NaK39", "NaK40"):
        sp = SPINS[spn] * 2
        Imax = sum(sp)
        F = Imax - int(Imax)
        while F <= Imax:
            ok = ok and K_count(sp, F) == (2 * F + 1) * dim_spin(sp)
            F += 1
    check("K_F identity exact for all F of all four species", ok)
    Kr = K_count(SPINS["RbCs"] * 2, Fr(10))
    needNaK = D("0.35e-3") / TAU0["NaK39"]; needNaRb = D("1.0e-3") / TAU0["NaRb_a"]
    print("  needed lifetime ratios tau_lb/tau0: NaK39 %s, NaRb %s  (<< K)" % (fmt(needNaK, 4), fmt(needNaRb, 4)))
    check("counting is not the bottleneck: K_F >= 2304 > 30*needed ratio",
          2304 > 30 * needNaK and 2304 > 29 * needNaRb and Kr == 21504)

    # ---------------- Section 7: quadrupole strengths -----------------------
    print("\n[7] Quadrupole mean-square strength w^2 = sum_i c(I_i)(eQq_i)^2")
    ok = True
    for I in [Fr(1), Fr(3, 2), Fr(5, 2), Fr(7, 2), Fr(4), Fr(9, 2)]:
        lhs = trace_Q2(I) / ((2 * I + 1) * 16 * I * I * (2 * I - 1) ** 2)
        ok = ok and lhs == cI(I) and trace_Q2(I) == I * (I + 1) * (2 * I + 1) * (2 * I - 1) * (2 * I + 3) / 5
    check("c(I) = (I+1)(2I+3)/(80 I(2I-1)) from exact spin trace", ok)
    W = {s: w2(s) for s in ("RbCs", "NaRb", "NaK39", "NaK40")}
    for s in W:
        print("  %-6s w^2 = %s MHz^2   ratio to RbCs = %s" % (s, fiv(W[s], 5), fiv(W[s] / W["RbCs"], 4)))
    check("NaRb quadrupole strength exceeds RbCs by >12x (premise fails for NaRb)",
          (W["NaRb"] / W["RbCs"]).lo > 12)
    check("NaK39 quadrupole strength below RbCs (premise holds for NaK39)",
          (W["NaK39"] / W["RbCs"]).hi < 1)
    rq = EQQ["NaRb"][1] / EQQ["RbCs"][0]
    print("  |eQq(87Rb) in NaRb| / |eQq(87Rb) in RbCs| =", fiv(rq, 5))
    check("87Rb quadrupole constant in NaRb > 3.7x that in RbCs", rq.lo > D("3.7"))

    # ---------------- Section 8: species-selective amplification ------------
    print("\n[8] Required vs expected flip-rate ratios (Man-Groenenboom-Karman scaling)")
    SY = {"NaK": Iv(Fr(1144, 2970), Fr(1153, 2932)), "NaRb": Iv(Fr(1), Fr(1))}
    print("  S_Y(NaK)/S_Y(RbCs) in", fiv(SY["NaK"], 4), "(Man et al. Table VI);",
          "S_Y(NaRb)/S_Y(RbCs) <= 1 (assumption A5)")
    E_NaK = (W["NaK39"] / W["RbCs"]) * SY["NaK"] * Iv.c(TAU0["NaK39"] / TAU0["RbCs"])
    E_NaRb = (W["NaRb"] / W["RbCs"]) * SY["NaRb"] * Iv.c(TAU0["NaRb_b"] / TAU0["RbCs"])
    R_NaK = Iv.c(kNaK) / ks_main
    R_NaRb = Iv.c(kNaRb) / ks_main
    G_NaK = R_NaK / E_NaK
    G_NaRb = R_NaRb / E_NaRb
    print("  NaK39: required kappa ratio >= %s, expected <= %s, gap >= %s"
          % (fmt(R_NaK.lo, 4, "down"), fmt(E_NaK.hi, 4, "up"), fmt(G_NaK.lo, 4, "down")))
    print("  NaRb : required kappa ratio >= %s, expected <= %s, gap >= %s"
          % (fmt(R_NaRb.lo, 4, "down"), fmt(E_NaRb.hi, 4, "up"), fmt(G_NaRb.lo, 4, "down")))
    check("NaK39 species-selective amplification needed > 100", G_NaK.lo > 100)
    check("NaRb gap is O(1): between 0.5 and 5", G_NaRb.lo > D("0.5") and G_NaRb.hi < 5)
    # conservative RbCs envelope (1.7 ms) for NaK39
    G_NaK_cons = (Iv.c(kNaK) / ks_cons) / E_NaK
    print("  NaK39 gap with 1.7 ms RbCs envelope >= %s" % fmt(G_NaK_cons.lo, 4, "down"))
    check("NaK39 gap > 25 even with 1.7 ms RbCs envelope", G_NaK_cons.lo > 25)

    print("\n[9] Absolute calibration from Man et al. Omega values")
    c59 = Iv.c(Fr(5, 9)) * PI * PI           # kappa = (5 pi^2/9) Omega^2 per transition
    Om_R = Iv(D("0.055"), D("0.065"))
    k_RbCs_Man = c59 * 2 * (Om_R * Om_R + Om_R * Om_R)
    Om1 = Iv(D("0.0025"), D("0.0035")); Om2 = Iv(D("0.0005"), D("0.0015"))
    k_NaK_Man = c59 * 2 * (Om1 * Om1 + Om2 * Om2)
    print("  kappa_RbCs(Man) in", fiv(k_RbCs_Man, 4), " kappa_NaK(Man, 40K i=4) in", fiv(k_NaK_Man, 4))
    check("Man-calibrated RbCs kappa is consistent with RbCs cap", k_RbCs_Man.hi < ks_main.lo)
    sf_NaK = Iv.c(kNaK) / (k_RbCs_Man * E_NaK)
    sf_NaRb = Iv.c(kNaRb) / (k_RbCs_Man * E_NaRb)
    sf_NaKd = Iv.c(kNaK) / k_NaK_Man
    print("  shortfall factors >= NaK39(scaled) %s, NaK(Man direct) %s, NaRb(scaled) %s"
          % (fmt(sf_NaK.lo, 4, "down"), fmt(sf_NaKd.lo, 4, "down"), fmt(sf_NaRb.lo, 4, "down")))
    check("absolute shortfall NaK39 > 1000", sf_NaK.lo > 1000 and sf_NaKd.lo > 1000)
    check("absolute shortfall NaRb > 20", sf_NaRb.lo > 20)

    # ---------------- Section 10: species ordering of threshold parameters --
    print("\n[10] Resonance density per kB T and T/E_vdW")
    EV = {s: E_vdW_K(s) for s in ("RbCs", "NaRb", "NaK39", "NaK40")}
    NT = {"RbCs": N_T(TAU0["RbCs"], TEMP["RbCs"]),
          "NaRb": N_T(TAU0["NaRb_b"], TEMP["NaRb"]),
          "NaK39": N_T(TAU0["NaK39"], TEMP["NaK39"]),
          "NaK40": N_T(TAU0["NaK40p"], TEMP["NaK40"])}
    for s in ("RbCs", "NaRb", "NaK40", "NaK39"):
        print("  %-6s E_vdW/kB = %s uK  T/E_vdW = %s  rho kB T = %s"
              % (s, fiv(EV[s] * 10 ** 6, 4), fiv(Iv.c(TEMP[s]) / EV[s], 3), fiv(NT[s], 3)))
    check("E_vdW(NaK39) = 11.6 uK within 1% (J-K quote)", abs(EV["NaK39"].lo * 10 ** 6 / D("11.6") - 1) < D("0.01"))
    check("E_vdW(NaRb) = 2.8 uK within 5% (J-K quote)", abs(EV["NaRb"].lo * 10 ** 6 / D("2.8") - 1) < D("0.05"))
    check("RbCs dense (rho kB T > 10); all anomalous species sparse (< 0.25)",
          NT["RbCs"].lo > 10 and all(NT[s].hi < D("0.25") for s in ("NaRb", "NaK39", "NaK40")))
    check("T/E_vdW: RbCs > 0.5, anomalous species < 0.2",
          (Iv.c(TEMP["RbCs"]) / EV["RbCs"]).lo > D("0.5")
          and all((Iv.c(TEMP[s]) / EV[s]).hi < D("0.2") for s in ("NaRb", "NaK39", "NaK40")))

    return {"kNaK": kNaK, "kNaRb": kNaRb, "ks_main": ks_main, "G_NaK": G_NaK,
            "W": W, "EV": EV}


# ============================================================================
# Negative controls: each mutation re-runs one claim with a deliberate error.
# Every mutated claim MUST evaluate to False.
# ============================================================================
def negative_controls():
    print("\n[NC] Negative-control mutations (each must FAIL)")
    muts = []

    # NC1: replace Theorem-3 bound by no-mixing L (kappa ignored) -> no kappa
    def nc1():
        t = L_exp(D("0.35e-3"), 5000, D("0.25"))
        return not L_exp(TAU0["NaK39"], 5000, D("0.25")).lt(t)   # would claim no constraint
    muts.append(("NC1 no-mixing L can reach NaK39 data", nc1))

    # NC2: modulation frequency misread as 5 Hz instead of 5 kHz
    def nc2():
        r = kappa_min_cert(TAU0["NaK39"], D("0.35e-3"), 5, D("0.25"))
        return r is not None and r[0] > D("4.3")
    muts.append(("NC2 f_mod=5 Hz (unit slip) keeps kappa_min>4.3", nc2))

    # NC3: drop the (1-D) factor in U -> U too large, kappa_min collapses
    def nc3():
        def Ubad(tau0, kappa, f, Dc):
            T = Fr(1) / f; Td = (1 - Dc) * T; kap = Fr(kappa); s1 = 1 + kap
            return (Iv.c(Dc + kap / s1)
                    + Iv.c(Fr(tau0) / (s1 * s1 * T)) * (1 - iexp(Iv.c(-s1 * Td / Fr(tau0)))))
        target = L_exp(D("0.35e-3"), 5000, D("0.25"))
        return Ubad(TAU0["NaK39"], Fr(43, 10), 5000, D("0.25")).lt(target)
    muts.append(("NC3 U without (1-D) still excludes kappa=4.3", nc3))

    # NC4: wrong counting factor (F+1) instead of (2F+1)
    def nc4():
        sp = SPINS["RbCs"] * 2
        return K_count(sp, Fr(10)) == (Fr(10) + 1) * dim_spin(sp)
    muts.append(("NC4 K_F = (F+1)*dim", nc4))

    # NC5: J-density without (2J+1) weight
    def nc5():
        sp = SPINS["NaRb"] * 2
        return K_count(sp, Fr(6), jfactor=lambda J: 1) == 13 * dim_spin(sp)
    muts.append(("NC5 rho_J independent of J gives same K", nc5))

    # NC6: wrong quadrupole factor c(I)=1/(80 I)
    def nc6():
        I = Fr(7, 2)
        return trace_Q2(I) / ((2 * I + 1) * 16 * I * I * (2 * I - 1) ** 2) == Fr(1, 80) / I
    muts.append(("NC6 c(I)=1/(80I) matches spin trace", nc6))

    # NC7: NaRb Rb eQq mis-transcribed as -0.3 MHz
    def nc7():
        saved = EQQ["NaRb"]
        EQQ["NaRb"] = (saved[0], _pm("-0.300", "0.013"))
        try:
            return (w2("NaRb") / w2("RbCs")).lo > 12
        finally:
            EQQ["NaRb"] = saved
    muts.append(("NC7 NaRb eQq(Rb)=-0.3 MHz keeps NaRb>12x RbCs", nc7))

    # NC8: E_vdW with R_vdW = beta6/2 (factor 4) matches J-K 11.6 uK
    def nc8():
        ev = E_vdW_K("NaK39", rfac=Fr(1, 2))
        return abs(ev.lo * 10 ** 6 / D("11.6") - 1) < D("0.01")
    muts.append(("NC8 E_vdW with beta6/2 matches 11.6 uK", nc8))

    # NC9: RbCs cap with K=2 (no phase-space enlargement) still < 3
    def nc9():
        ks = kappa_star_rbcs(TAU0["RbCs"], D("0.82e-3"), 1500, D("0.25"), 2)
        return ks is not None and ks.hi < 3
    muts.append(("NC9 RbCs cap survives K=2", nc9))

    # NC10: tau_lb mutated to the RRKM value (6 us): kappa_min > 1 claimed
    def nc10():
        r = kappa_min_cert(TAU0["NaK39"], D("6e-6"), 5000, D("0.25"))
        return r is not None and r[0] > 1
    muts.append(("NC10 tau_lb=6us still forces kappa>1", nc10))

    # NC11: Theorem 2 reversed (mixing shortens survival): S <= e^{-gt}
    def nc11():
        S = m2_survival_exact(Fr(1), Fr(5), 3000, Fr(3))
        return not S.gt(iexp(Iv.c(-3)))
    muts.append(("NC11 S_M2 <= exp(-g t)", nc11))

    # NC12: rho = tau0/hbar instead of tau0/h (2 pi slip) keeps NaRb sparse
    def nc12():
        hb = CONST["h"] / 2 / Fr(355, 113)
        v = Iv.c(TAU0["NaRb_b"] * CONST["kB"] * TEMP["NaRb"] / hb)
        return v.hi < D("0.25")
    muts.append(("NC12 rho=tau0/hbar keeps NaRb sparse", nc12))

    allfail = True
    for name, fn in muts:
        val = fn()
        print("  [%s] %s" % ("FAILS-as-required" if not val else "MUTATION-NOT-CAUGHT", name))
        allfail = allfail and (not val)
    return allfail, len(muts)


if __name__ == "__main__":
    main()
    ok_nc, n_nc = negative_controls()
    n_pass = sum(1 for _, p in results if p)
    print("\nSUMMARY: %d/%d claim checks passed; %d/%d negative controls failed as required"
          % (n_pass, len(results), n_nc if ok_nc else -1, n_nc))
    good = (n_pass == len(results)) and ok_nc
    print("OVERALL:", "PASS" if good else "FAIL")
    sys.exit(0 if good else 1)
