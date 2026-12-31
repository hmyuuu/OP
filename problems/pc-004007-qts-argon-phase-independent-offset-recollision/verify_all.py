#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
verify_all.py -- PC-4007 (PC-004007) verifier.

Claims under test (Partial Result, revised after review of Issue #15889):
  * 2.4 um: >= 73 % of the phase-independent Ar2+ offset vanishes for near-CP
    light (recollision-type).
  * 1.77 um: the two-color background does NOT depend on polarization, so it is
    NOT mainly recollision (recollision share <= 15 %, or <= 27 % if the other channels
    are up to 1.13x stronger in CP).  The earlier recollision claim is withdrawn.
  * NIR tunnelling of XUV-made ground-state Ar+ is excluded; IR-assisted XUV
    production of bright Ar+* is NOT excluded at 1.77 um; XUV-XUV ionization of
    Ar+ is open and is bounded by intensity and delay scaling.
  * No tested launch-profile limit reproduces the measured offset fractions.

Design rules:
  * Python standard library only (fractions). No network. Single thread.
  * Every inequality is checked with exact rationals or with outward-rounded
    rational interval arithmetic (precision 2^-200). Floats are used only to
    PRINT numbers, never to decide a check.
  * Digitized experimental inputs are entered as rational intervals whose
    widths are the stated digitization uncertainties (see proof.md, Sec. 1.1).
  * At the end, 19 negative controls (deliberate mutations of inputs or of
    physics) are run; each one MUST make its target check fail.

Run:  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
"""

from fractions import Fraction as Fr

# ---------------------------------------------------------------------------
# 0. Outward-rounded rational interval arithmetic
# ---------------------------------------------------------------------------
PREC = 200
SC = 1 << PREC


def rdn(x):
    x = Fr(x)
    return Fr((x.numerator * SC) // x.denominator, SC)


def rup(x):
    x = Fr(x)
    return Fr(-((-x.numerator * SC) // x.denominator), SC)


def F(s):
    """Exact rational from a decimal string or int."""
    return Fr(s)


class Iv(object):
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        if hi is None:
            hi = lo
        lo = Fr(lo)
        hi = Fr(hi)
        if lo > hi:
            raise ValueError("empty interval")
        self.lo = lo
        self.hi = hi

    @staticmethod
    def c(x):
        return x if isinstance(x, Iv) else Iv(Fr(x))

    def r(self):
        return Iv(rdn(self.lo), rup(self.hi))

    def __add__(self, o):
        o = Iv.c(o)
        return Iv(self.lo + o.lo, self.hi + o.hi).r()

    __radd__ = __add__

    def __neg__(self):
        return Iv(-self.hi, -self.lo)

    def __sub__(self, o):
        o = Iv.c(o)
        return Iv(self.lo - o.hi, self.hi - o.lo).r()

    def __rsub__(self, o):
        return Iv.c(o) - self

    def __mul__(self, o):
        o = Iv.c(o)
        p = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return Iv(min(p), max(p)).r()

    __rmul__ = __mul__

    def __truediv__(self, o):
        o = Iv.c(o)
        if o.lo <= 0 <= o.hi:
            raise ZeroDivisionError("interval division by interval containing 0")
        return self * Iv(Fr(1) / o.hi, Fr(1) / o.lo)

    def __rtruediv__(self, o):
        return Iv.c(o) / self

    def sq(self):
        if self.lo >= 0:
            return Iv(self.lo * self.lo, self.hi * self.hi).r()
        if self.hi <= 0:
            return Iv(self.hi * self.hi, self.lo * self.lo).r()
        return Iv(0, max(self.lo * self.lo, self.hi * self.hi)).r()

    def pos(self):
        return self.lo > 0

    def __repr__(self):
        return "[%s, %s]" % (fmt(self.lo), fmt(self.hi))


def fmt(x, d=6):
    return format(float(x), ".%dg" % d)


def ivfmt(v, d=4):
    v = Iv.c(v)
    return "[%s, %s]" % (fmt(v.lo, d), fmt(v.hi, d))


def lt(a, b):   # certified a < b
    return Iv.c(a).hi < Iv.c(b).lo


def le(a, b):   # certified a <= b
    return Iv.c(a).hi <= Iv.c(b).lo


# --- isqrt based square root ------------------------------------------------
def _isqrt(n):
    if n < 0:
        raise ValueError
    if n == 0:
        return 0
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            return x
        x = y


def sqrt_lo(q):
    q = Fr(q)
    n = (q.numerator * SC * SC) // q.denominator
    return Fr(_isqrt(n), SC)


def sqrt_hi(q):
    q = Fr(q)
    n = -((-q.numerator * SC * SC) // q.denominator)
    s = _isqrt(n)
    if s * s < n:
        s += 1
    return Fr(s, SC)


def isqrt_iv(v):
    v = Iv.c(v)
    if v.lo < 0:
        raise ValueError("sqrt of negative")
    return Iv(sqrt_lo(v.lo), sqrt_hi(v.hi))


# --- exp / log ------------------------------------------------------------
TINY = Fr(1, 1 << (PREC + 20))


def _exp_pos(x):
    """Enclosure of exp(x) for rational x >= 0."""
    x = Fr(x)
    k = 0
    y = x
    while y > Fr(1, 2):
        y /= 2
        k += 1
    s = Fr(1)
    term = Fr(1)
    n = 0
    while True:
        n += 1
        term = term * y / n
        s += term
        if term * y < TINY:
            break
    tail = 2 * term * y / (n + 1)   # remainder bound (y <= 1/2)
    v = Iv(rdn(s), rup(s + tail))
    for _ in range(k):
        v = v * v
    return v


def exp_q(x):
    x = Fr(x)
    if x >= 0:
        return _exp_pos(x)
    v = _exp_pos(-x)
    return Iv(Fr(1) / v.hi, Fr(1) / v.lo).r()


def exp_iv(v):
    v = Iv.c(v)
    return Iv(exp_q(v.lo).lo, exp_q(v.hi).hi)


def _atanh_iv(t):
    t = Fr(t)
    s = Fr(0)
    p = t
    t2 = t * t
    n = 0
    while True:
        s += p / (2 * n + 1)
        p *= t2
        n += 1
        if abs(p) < TINY:
            break
    tail = abs(p) / ((2 * n + 1) * (1 - t2))
    return Iv(rdn(s - tail), rup(s + tail))


LN2 = _atanh_iv(Fr(1, 3)) * 2


def log_q(y):
    y = Fr(y)
    if y <= 0:
        raise ValueError("log of non-positive")
    m = 0
    while y > Fr(4, 3):
        y /= 2
        m += 1
    while y < Fr(2, 3):
        y *= 2
        m -= 1
    t = (y - 1) / (y + 1)
    return _atanh_iv(t) * 2 + LN2 * m


def log_iv(v):
    v = Iv.c(v)
    return Iv(log_q(v.lo).lo, log_q(v.hi).hi)


def pow_iv(a, b):
    """a^b for positive interval a and interval b."""
    return exp_iv(Iv.c(b) * log_iv(a))


def asinh_iv(g):
    g = Iv.c(g)
    if g.lo < 0:
        raise ValueError
    lo = log_iv(Iv(g.lo) + isqrt_iv(Iv(g.lo).sq() + 1)).lo
    hi = log_iv(Iv(g.hi) + isqrt_iv(Iv(g.hi).sq() + 1)).hi
    return Iv(lo, hi)


# --- pi, cos, sin -----------------------------------------------------------
def _atan_inv(n):
    """atan(1/n) for integer n>1 as an interval."""
    x = Fr(1, n)
    s = Fr(0)
    p = x
    k = 0
    while True:
        s += (p if k % 2 == 0 else -p) / (2 * k + 1)
        p *= x * x
        k += 1
        if p < TINY:
            break
    tail = p / (2 * k + 1)
    return Iv(rdn(s - tail), rup(s + tail))


PI = _atan_inv(5) * 16 - _atan_inv(239) * 4
TWOPI = PI * 2


def cos_sin_iv(x):
    """Enclosures of (cos x, sin x) for rational x."""
    x = Fr(x)
    k = int(round(float(x / TWOPI.lo))) if x != 0 else 0
    y = Iv(x) - TWOPI * k
    c = Iv(0)
    s = Iv(0)
    term = Iv(1)
    n = 0
    bound = max(abs(y.lo), abs(y.hi))
    while True:
        if n % 4 == 0:
            c = c + term
        elif n % 4 == 1:
            s = s + term
        elif n % 4 == 2:
            c = c - term
        else:
            s = s - term
        n += 1
        term = term * y / n
        mag = bound ** n
        fact = 1
        for j in range(2, n + 1):
            fact *= j
        if n > 8 and Fr(mag, 1) / fact < TINY:
            break
    tail = Fr(bound ** n) / fact
    return Iv(c.lo - tail, c.hi + tail), Iv(s.lo - tail, s.hi + tail)


# ---------------------------------------------------------------------------
# 1. Physical constants (SI exact definitions + CODATA 2018)
# ---------------------------------------------------------------------------
H_PLANCK = F("6.62607015e-34")         # exact
C_LIGHT = F("299792458")               # exact
E_CHARGE = F("1.602176634e-19")        # exact
HC_EV_NM = H_PLANCK * C_LIGHT / E_CHARGE * F("1e9")   # exact rational eV*nm
E_H = Iv(F("27.211386245935"), F("27.211386246041"))  # Hartree in eV (CODATA 2018 +-2 sigma)
T_AU_S = Iv(F("2.4188843265852e-17"), F("2.4188843265862e-17"))  # a.u. of time
EPS0 = Iv(F("8.8541878125e-12"), F("8.8541878131e-12"))
E_AU = Iv(F("5.14220674755e11"), F("5.14220674771e11"))   # V/m
# LP intensity -> peak field: I = (1/2) eps0 c E0^2  =>  I_au in W/cm^2
I_AU = (EPS0 * C_LIGHT * E_AU.sq() / 2) / F("1e4")


def photon_eV(lam_nm):
    return HC_EV_NM / Fr(lam_nm)


def omega_au(lam_nm):
    return Iv(photon_eV(lam_nm)) / E_H


def field_LP(I_TW):
    """Peak field (a.u.) of a linearly polarized pulse of peak intensity I."""
    return isqrt_iv(Iv(Fr(I_TW) * F("1e12")) / I_AU)


def field_CP(I_TW):
    """Constant field magnitude (a.u.) of a circularly polarized pulse, same I."""
    return field_LP(I_TW) / isqrt_iv(Iv(2))


def Up_eV(I_TW, lam_nm):
    w = omega_au(lam_nm)
    return field_LP(I_TW).sq() / (w.sq() * 4) * E_H


# ---------------------------------------------------------------------------
# 2. Atomic data (NIST ASD, retrieved 2026-12-31)
# ---------------------------------------------------------------------------
IP_AR = F("15.7596119")        # Ar I limit, eV
IP_ARP = F("27.62967")         # Ar II limit (Ar III 3p4 3P2), eV
AR3_1D2 = F("1.737019")        # Ar III 3p4 1D2
AR3_1S0 = F("4.12442")         # Ar III 3p4 1S0
AR3_3S3P5 = F("14.109466")     # Ar III 3s3p5 3P2
AR2_2S = F("13.4797526")       # Ar II 3s3p6 2S1/2
# all Ar II levels below 16.5 eV (NIST): used to prove the 13.48-16.41 eV gap
AR2_BELOW_16p5 = [F("0"), F("0.17749368"), F("13.4797526"), F("16.40650186"),
                  F("16.42557623"), F("16.44411446"), F("16.45737782")]
# lowest-J member of every Ar II term up to 20.3 eV (NIST)
AR2_TERMS = [
    ("3s3p6 2S", F("13.4797526")),
    ("3p4(3P)3d 4D", F("16.40650186")),
    ("3p4(3P)4s 4P", F("16.64385439")),
    ("3p4(3P)4s 2P", F("17.140027439")),
    ("3p4(3P)3d 4F", F("17.62885633")),
    ("3p4(3P)3d 2P", F("17.94175110")),
    ("3p4(3P)3d 4P", F("18.25395203")),
    ("3p4(1D)4s 2D", F("18.426549103")),
    ("3p4(3P)3d 2F", F("18.495869040")),
    ("3p4(3P)3d 2D", F("18.656521057")),
    ("3p4(1D)3d 2G", F("19.11606897")),
    ("3p4(3P)4p 4P", F("19.222902151")),
    ("3p4(3P)4p 4D", F("19.49453389")),
    ("3p4(3P)4p 2D", F("19.680048951")),
    ("3p4(3P)4p 2P", F("19.801086565")),
    ("3p4(3P)4p 4S", F("19.96749907")),
    ("3p4(3P)4p 2S", F("19.972538226")),
    ("3p4(1D)3d 2F", F("20.24656525")),
]
E_BRIGHT_MIN = AR2_TERMS[1][1]  # lowest Ar II level above 3s3p6 2S

# ---------------------------------------------------------------------------
# 3. Experimental conditions and digitized data (see proof.md Sec. 1.1)
# ---------------------------------------------------------------------------
LAM_177 = 1770
LAM_24 = 2400
LAM_177_RANGE = (1760, 1780)
LAM_24_RANGE = (2380, 2420)
I_177_LP = [F("13.5"), 17, F("20.5"), 24, F("27.5"), 31, 34]
I_177_ALL = I_177_LP + [38, 41]
I_24_LP = [13, 14, 16, 21, 26, 31, 36]

# relative XUV photon numbers S_q (thesis Fig. 3.5, 1.77 um; Fig. 5.17, 2.4 um)
S177 = {19: F("1.45e-2"), 21: F("1.7e-2"), 23: F("3.0e-2"), 25: F("2.8e-3"),
        27: F("2.8e-4"), 29: F("1.15e-4"), 31: F("7.3e-5"), 33: F("5.6e-5"),
        35: F("6.8e-5"), 37: F("6.0e-5"), 39: F("7.9e-5"), 41: F("7.7e-5"),
        43: F("1.94e-5"), 45: F("3.0e-6")}
S24 = {24: F("1.8e-2"), 26: F("0.20"), 28: F("0.14"), 30: F("0.23"),
       32: F("0.32"), 34: F("1.3e-2"), 36: F("8.9e-4"), 38: F("4.3e-4"),
       40: F("1.0e-4"), 42: F("2.7e-5"), 44: F("1.1e-5"), 46: F("1.3e-5"),
       48: F("3.7e-6"), 52: F("3.6e-6"), 54: F("6.7e-6"), 56: F("4.3e-6")}
S24_NONDET_MAX = F("1.0e-6")   # conservative upper limit for H58, H60, H62
SPEC_ERR = F("1.3")            # multiplicative digitization uncertainty


def S_iv(tab, q, err=None):
    e = SPEC_ERR if err is None else err
    return Iv(tab[q] / e, tab[q] * e)


# thesis Fig. 4.6 (1.77 um): (I, NIR-only, min, max), arb. units, abs. unc.
FIG46 = [(F("13.5"), F("0"), F("0.30"), F("0.62")),
         (F("17"), F("0"), F("0.57"), F("1.20")),
         (F("20.5"), F("0"), F("0.80"), F("1.82")),
         (F("24"), F("0.03"), F("1.35"), F("2.70")),
         (F("27.5"), F("0.25"), F("2.00"), F("5.05")),
         (F("31"), F("1.30"), F("2.90"), F("5.70")),
         (F("34"), F("2.10"), F("4.80"), F("9.10"))]


def fig46_unc(v):
    return F("0.05") + v * F("0.04")


def fig46_iv(v):
    u = fig46_unc(v)
    return Iv(max(Fr(0), v - u), v + u)


# thesis Fig. 4.4 (1.77 um, 24 TW): XUV+NIR Ar2+, NIR-only Ar2+, Ar+ (36Ar*300 .. 40Ar)
FIG44_AR2 = Iv(F("0.13"), F("0.21"))
FIG44_AR2_NIR = Iv(F("0.002"), F("0.003"))
FIG44_ARP = Iv(F("350"), F("800"))
# N+(I)/N+(13.5 TW) <= N+(I)/N+(XUV only); Fig. 4.4: N+(XUV only) ~ 500, N+(24 TW)
# ~ 650-800, N+(34-41 TW) <= ~1000 (saturated). Bounds below are generous.
NPLUS_RATIO_34_VS_13p5 = F("3")
NPLUS_RATIO_24_VS_13p5 = F("1.6")

# thesis Fig. 4.11 (1.77 um, ~25 TW): LP min, LP max, CP level
FIG411_LPMIN = Iv(F("0.94"), F("1.06"))
FIG411_CP = Iv(F("1.01"), F("1.13"))      # mean CP level
FIG411_CPMIN = Iv(F("0.94"), F("1.06"))   # minimum of the CP trace (sinusoidal fit)
# suppression of the 2w modulation LP -> CP: thesis text "factor of 7", BNL slide
# "factor of 8"; the interval is wider than both
FIG411_MOD_SUPPR = Iv(F("5"), F("10"))
K_CP_MAX = F("1.13")   # largest CP/LP enhancement of a non-recollision channel (see C16)

# PRL Fig. 3 / thesis Fig. 5.26 (2.4 um, 13 TW): offset relative to model peak
PRL3_OFFSET_FRAC = Iv(F("0.14"), F("0.20"))
# PRL Fig. 5 (2.4 um, 14 TW): LP minimum, NIR-only LP, CP level (absolute arb.)
PRL5_LPMIN = Iv(F("0.15"), F("0.25"))
PRL5_NIR_LP = Iv(F("0"), F("0.02"))
PRL5_CP = Iv(F("0.01"), F("0.035"))

# literature cross-section envelopes (Mb), deliberately generous
SIG_AR_MIN = F("25")      # Ar total, 15.8-17.6 eV (Samson & Stolte: ~29-36 Mb)
SIG_3S_MAX = F("10")      # Ar 3s (+3s3p6np resonances), 27-32 eV, harmonic-averaged (true <~2)
SIG_3S_DATA = F("2")      # about 2x the largest measured Ar 3s value (1.04 Mb, 29-38 eV)
SIG_SAT_MAX = F("4")      # bright Ar+* production, 32-43 eV
SIG_ARP_PEAK = F("200")   # Ar+ photoionization: above every measured 10 meV peak (~165 Mb)
SIG_ARP_AVG = F("40")     # Ar+ photoionization averaged over a harmonic (21.4 Mb at 29.5 eV)
SIG_DPI_MAX = F("2")      # Ar2+ direct double photoionization, 43-60 eV

# digitized harmonic field amplitudes and spectral phases (rad)
# 1.77 um: thesis Fig. 3.7(c);  2.4 um: sqrt(S_q) from Fig. 5.17, phases
# cumulated from RABBITT phases of Fig. 5.18(b)
AMP177 = {19: (F("0.72"), F("0")), 21: (F("0.80"), F("0")), 23: (F("1.0"), F("0.65")),
          25: (F("0.32"), F("2.0")), 27: (F("0.12"), F("1.9")), 29: (F("0.08"), F("2.2")),
          31: (F("0.06"), F("2.4")), 33: (F("0.058"), F("3.0")), 35: (F("0.065"), F("3.8")),
          37: (F("0.07"), F("5.2")), 39: (F("0.078"), F("6.6")), 41: (F("0.077"), F("8.6"))}
AMP24 = {26: (F("0.447"), F("0")), 28: (F("0.374"), F("0")), 30: (F("0.480"), F("0.8")),
         32: (F("0.566"), F("2.2")), 34: (F("0.114"), F("3.75")),
         36: (F("0.0298"), F("3.65")), 38: (F("0.0207"), F("7.15"))}

# pulse/model parameters for tunnelling upper bounds
T_PULSE_FS = F("200")     # >= 3x the NIR FWHM (60 fs at 1.77 um)
B_SAFETY = F("10")        # covers PPT pre-exponential factors
G_LM_MAX = F("5")         # (2l+1) for l <= 2, m = 0
GAMMA_MIN_12 = F("0.8856")  # min of Gamma on [1,2] is 0.885603...

# ---------------------------------------------------------------------------
# 4. Tunnelling-rate machinery (ADK with PPT exponent), interval valued
# ---------------------------------------------------------------------------


def gamma_lower(x):
    """Lower bound of Gamma(x) for x an interval inside [1, 5]."""
    x = Iv.c(x)
    if x.lo < 1 or x.hi > 5:
        raise ValueError("gamma_lower domain")
    prod = Iv(1)
    y = x
    while y.hi > 2:
        if y.lo < 2:
            # split-free crude handling: use y>=1 product lower bound 1
            break
        y = y - 1
        prod = prod * y
    return prod.lo * GAMMA_MIN_12


def g_keldysh(gm):
    """PPT exponent factor g(gamma) (interval)."""
    gm = Iv.c(gm)
    s = isqrt_iv(gm.sq() + 1)
    a = asinh_iv(gm)
    inner = (1 + Fr(1) / (gm.sq() * 2)) * a - s / (gm * 2)
    return inner * Fr(3) / (gm * 2)


def u_func(gm):
    """u(gamma) = (gamma*sqrt(1+gamma^2) - asinh(gamma)) / gamma^2."""
    gm = Iv.c(gm)
    s = isqrt_iv(gm.sq() + 1)
    return (gm * s - asinh_iv(gm)) / gm.sq()


def tunnel(Ip_eV, Z, Fpk, lam_nm, cycle_avg):
    """Upper bound on the total ionization probability over T_PULSE_FS.
    Returns dict with W (a.u.), P upper bound, exponent, gamma, monotonic flag."""
    Ip = Iv.c(Ip_eV) / E_H
    kap = isqrt_iv(Ip * 2)
    k3 = kap * kap * kap
    nst = Iv(Z) / kap
    w = omega_au(lam_nm)
    gm = w * kap / Fpk
    gg = g_keldysh(gm)
    expo = k3 * 2 / (Fpk * 3) * gg
    two_n = nst * 2
    C2 = exp_iv(two_n * LN2) / (nst * gamma_lower(two_n))
    pref = C2 * G_LM_MAX * Ip * pow_iv(k3 * 2 / Fpk, two_n - 1)
    W = pref * exp_iv(-expo) * B_SAFETY
    if cycle_avg:
        W = W * isqrt_iv(Fpk * 3 / (PI * k3))
    T = Iv(T_PULSE_FS * F("1e-15")) / T_AU_S
    P = W * T
    # monotonicity of the rate in F on (0, Fpk]: (kappa^2/omega) u(gamma_pk) > 2n*-1
    mono = lt(two_n - 1, kap.sq() / w * u_func(gm))
    return {"W": W, "P": P, "expo": expo, "gamma": gm, "mono": mono, "nst": nst}


def F_bsi(Ip_eV, Z):
    Ip = Iv.c(Ip_eV) / E_H
    return Ip.sq() / (4 * Z)


# ---------------------------------------------------------------------------
# 5. Claims
# ---------------------------------------------------------------------------
RESULTS = []


QUIET = [False]


def report(cid, ok, text):
    RESULTS.append((cid, ok))
    if not QUIET[0]:
        print("[%s] %s  %s" % ("PASS" if ok else "FAIL", cid, text))
    return ok


def q_min_reaching(E, lam_nm, parity):
    """Smallest harmonic order q of given parity ('odd' or 'even') with q*hw >= E."""
    hw = photon_eV(lam_nm)
    q = 1 if parity == "odd" else 2
    while q * hw < E:
        q += 2
    return q


def claim_C1(e2s=AR2_2S, levels=AR2_BELOW_16p5):
    """Thresholds and the dark-doorway final-state shift (exact)."""
    E3s = IP_AR + e2s
    Eb = IP_AR + E_BRIGHT_MIN
    Edpi = IP_AR + IP_ARP
    ip_1D = IP_ARP + AR3_1D2 - e2s
    ip_1S = IP_ARP + AR3_1S0 - e2s
    ip_3P = IP_ARP + AR3_3S3P5 - e2s
    gap = all(not (e2s < x < E_BRIGHT_MIN) for x in levels)
    ok = (E3s == F("29.2393645") and Eb == F("32.16611376") and
          Edpi == F("43.3892819") and ip_1D == F("15.8869364") and
          min(ip_1D, ip_1S, ip_3P) == ip_1D and gap and
          E_BRIGHT_MIN - e2s > F("2.9"))
    return report("C1", ok,
                  "E(3s-hole)=%s eV, E(lowest bright Ar+*)=%s eV, E(Ar2+)=%s eV; "
                  "min one-electron Ip(2S->Ar2+)=%s eV (to 3p4 1D); no Ar II level in "
                  "(13.4798, 16.4065) eV" % (fmt(E3s, 9), fmt(Eb, 10), fmt(Edpi, 9), fmt(ip_1D, 9)))


def claim_C2(lam177=LAM_177_RANGE, lam24=LAM_24_RANGE, e3s=None):
    """Harmonic gating, robust over the wavelength ranges."""
    E3s = (IP_AR + AR2_2S) if e3s is None else e3s
    Eb = IP_AR + E_BRIGHT_MIN
    Ed = IP_AR + IP_ARP
    ok = True
    rows = []
    for lam in lam177:
        qs = (q_min_reaching(E3s, lam, "odd"), q_min_reaching(Eb, lam, "odd"),
              q_min_reaching(Ed, lam, "odd"))
        rows.append(("1.77um@%dnm" % lam, qs))
        ok = ok and qs == (43, 47, 63)
    for lam in lam24:
        qs = (q_min_reaching(E3s, lam, "even"), q_min_reaching(Eb, lam, "even"),
              q_min_reaching(Ed, lam, "even"))
        rows.append(("2.4um@%dnm" % lam, qs))
        ok = ok and qs[0] == 58 and qs[1] in (62, 64) and qs[2] in (84, 86)
    det177 = max(S177)
    det24 = max(S24)
    ok = ok and det177 == 45 and det24 == 56
    # within detected spectra: 2.4 um none >= E3s; 1.77 um some >= E3s, none >= Eb
    for lam in lam24:
        ok = ok and det24 * photon_eV(lam) < E3s
    for lam in lam177:
        ok = ok and det177 * photon_eV(lam) < Eb and 43 * photon_eV(lam) >= E3s
        ok = ok and 41 * photon_eV(lam) < E3s
    return report("C2", ok,
                  "no IR photons: first harmonic reaching (3s-hole, bright Ar+*, Ar2+): %s; highest "
                  "detected: H45 (1.77um, %s eV), H56 (2.4um, %s eV)" %
                  ("; ".join("%s q=%s" % r for r in rows),
                   fmt(45 * photon_eV(LAM_177), 5), fmt(56 * photon_eV(LAM_24), 5)))


def claim_C3():
    """Laser parameters reproduce the published Up values; classical energy budget."""
    checks = []
    up24 = Up_eV(13, LAM_24)
    up177_31 = Up_eV(31, LAM_177)
    up177_34 = Up_eV(34, LAM_177)
    up177_135 = Up_eV(F("13.5"), LAM_177)
    checks.append(le(Iv(F("6.85")), up24) and le(up24, Iv(F("7.15"))))
    checks.append(le(Iv(F("8.95")), up177_31) and le(up177_31, Iv(F("9.25"))))
    checks.append(le(Iv(F("9.8")), up177_34) and le(up177_34, Iv(F("10.2"))))
    KMAX = Iv(F("3.17"), F("3.18"))   # classical maximum return energy / Up (3.1731...)
    e24 = KMAX * up24
    e135 = KMAX * up177_135
    checks.append(lt(e24, Iv(IP_ARP)) and lt(Iv(E_BRIGHT_MIN), e24))
    checks.append(lt(e135, Iv(AR2_2S)))
    # independent check of the 3.17 lower bound: launch phase 0.3155 rad after crest
    p0 = F("0.3155")
    c0, s0 = cos_sin_iv(p0)

    def xret(ph):
        c, s = cos_sin_iv(ph)
        return c - c0 + (Iv(ph) - p0) * s0

    a, b = F("4.392"), F("4.393")
    root_bracket = xret(a).hi < 0 < xret(b).lo or xret(a).lo > 0 > xret(b).hi
    ke_lo = None
    if root_bracket:
        # KE/Up = 2 (sin ph - sin p0)^2, ph in [a,b]: sin decreasing there? use endpoints
        sa = cos_sin_iv(a)[1]
        sb = cos_sin_iv(b)[1]
        d_lo = min((sa - s0).sq().lo, (sb - s0).sq().lo)
        ke_lo = 2 * d_lo
    checks.append(root_bracket and ke_lo is not None and ke_lo >= F("3.17"))
    ok = all(checks)
    return report("C3", ok,
                  "Up(2.4um,13TW)=%s eV, Up(1.77um,31TW)=%s, Up(1.77um,34TW)=%s; "
                  "3.17Up(2.4um,13TW)=%s eV in (16.41, 27.63); 3.17Up(1.77um,13.5TW)=%s eV "
                  "< 13.48 eV; trajectory check KE_ret/Up >= %s" %
                  (ivfmt(up24), ivfmt(up177_31), ivfmt(up177_34), ivfmt(e24), ivfmt(e135),
                   fmt(ke_lo if ke_lo is not None else 0, 6)))


def obi_cut_E(Fv, Z=2):
    """Excitation energy above which an Ar+ level is over the barrier at field F."""
    ipmax = isqrt_iv(Fv * (4 * Z)) * E_H
    return Iv(IP_ARP) - ipmax


def claim_C4(cp_factor_sqrt2=True, Z=2):
    """Over-the-barrier (OBI) map of Ar+ levels for LP and CP conditions."""
    ok = True
    # (a) every level with E >= 16.96 eV is OBI in LP at every measured LP condition
    fmin = min([field_LP(I).lo for I in I_24_LP] + [field_LP(I).lo for I in I_177_LP])
    cut_all = obi_cut_E(Iv(fmin), Z)
    ok = ok and le(cut_all, Iv(F("16.96")))
    # (b) 2.4 um, 14 TW CP: OBI iff E_j >= E_cut, E_cut in [18.47, 18.49]
    f24cp = field_LP(14) / isqrt_iv(Iv(2)) if cp_factor_sqrt2 else field_LP(14)
    cut24 = obi_cut_E(f24cp, Z)
    ok = ok and le(Iv(F("18.47")), cut24) and le(cut24, Iv(F("18.49")))
    below = [n for n, e in AR2_TERMS[1:] if lt(Iv(e), cut24)]
    ok = ok and len(below) == 7
    # (c) 1.77 um, 25 TW CP: E_cut in [17.04, 17.07]
    f177cp = field_LP(25) / isqrt_iv(Iv(2)) if cp_factor_sqrt2 else field_LP(25)
    cut177 = obi_cut_E(f177cp, Z)
    ok = ok and le(Iv(F("17.04")), cut177) and le(cut177, Iv(F("17.07")))
    # (d) 2S doorway (Ip_eff >= 15.887 eV) and ground Ar+ never OBI (any condition)
    fmax = max([field_LP(I).hi for I in I_177_ALL] + [field_LP(I).hi for I in I_24_LP])
    ok = ok and lt(Iv(fmax), F_bsi(IP_ARP + AR3_1D2 - AR2_2S, Z))
    ok = ok and lt(Iv(fmax), F_bsi(IP_ARP, Z))
    return report("C4", ok,
                  "LP: all Ar+ levels with E>=%s eV are over-the-barrier at every measured "
                  "LP point; CP(2.4um,14TW) cut E=%s eV (%d bright terms below it); "
                  "CP(1.77um,25TW) cut E=%s eV; 2S doorway and ground Ar+ never OBI "
                  "(max field %s a.u.)" %
                  (fmt(cut_all.hi, 5), ivfmt(cut24, 6), len(below), ivfmt(cut177, 6),
                   fmt(fmax, 5)))


def claim_C5(ip_2s=None):
    """Tunnelling upper bounds: ground Ar+ and the dark 3s-hole doorway."""
    ip2s = (IP_ARP + AR3_1D2 - AR2_2S) if ip_2s is None else ip_2s
    ok = True
    lines = []
    worst_ground = Iv(0)
    for lam, Is in ((LAM_177, I_177_ALL), (LAM_24, I_24_LP)):
        for I in Is:
            t = tunnel(IP_ARP, 2, field_LP(I), lam, True)
            ok = ok and t["mono"]
            if t["P"].hi > worst_ground.hi:
                worst_ground = t["P"]
    ok = ok and worst_ground.hi < F("1e-12")
    lines.append("ground Ar+: P<=%s (all LP points up to 41 TW)" % fmt(worst_ground.hi, 3))
    t24 = tunnel(ip2s, 2, field_LP(24), LAM_177, True)
    t135 = tunnel(ip2s, 2, field_LP(F("13.5")), LAM_177, True)
    t34 = tunnel(ip2s, 2, field_LP(34), LAM_177, True)
    t2414 = tunnel(ip2s, 2, field_LP(14), LAM_24, True)
    tcp = tunnel(ip2s, 2, field_CP(25), LAM_177, False)
    tcp24 = tunnel(ip2s, 2, field_CP(14), LAM_24, False)
    for t in (t24, t135, t34, t2414, tcp, tcp24):
        ok = ok and t["mono"]
    ok = ok and t24["P"].hi < F("3e-3") and t135["P"].hi < F("1e-5")
    ok = ok and t2414["P"].hi < F("1e-5") and tcp["P"].hi < F("1e-5")
    ok = ok and tcp24["P"].hi < F("1e-10")
    lines.append("3s-hole doorway (Ip_eff=%s eV): P<= %s (1.77um,24TW,LP), %s (13.5TW), "
                 "%s (34TW, reported only), %s (2.4um,14TW,LP), %s (1.77um,25TW,CP), "
                 "%s (2.4um,14TW,CP)" %
                 (fmt(ip2s, 7), fmt(t24["P"].hi, 3), fmt(t135["P"].hi, 3), fmt(t34["P"].hi, 3),
                  fmt(t2414["P"].hi, 3), fmt(tcp["P"].hi, 3), fmt(tcp24["P"].hi, 3)))
    return report("C5", ok, "; ".join(lines)), t24["P"]


def r_off_min_24():
    """Lower bound on the 1.77 um, 24 TW offset per Ar+ (Figs. 4.4 + 4.6)."""
    I, nir, mn, mx = FIG46[3]
    phi = (fig46_iv(mn) - fig46_iv(nir)) / (fig46_iv(mx) - fig46_iv(nir))
    phi_lo = phi.lo
    num = FIG44_AR2 - FIG44_AR2_NIR
    return Iv(phi_lo) * num / FIG44_ARP, phi


def barrier_drop(Fv):
    """Lowering 2 sqrt(Z F) (eV) of the escape barrier of the first electron, Z = 1."""
    return isqrt_iv(Iv.c(Fv)) * 2 * E_H


def open_orders(tab, lam, E, Fv, qmin):
    """Detected orders q >= qmin whose deficit E - q hw is below the barrier drop."""
    drop = barrier_drop(Fv)
    out = []
    for q in sorted(tab):
        deficit = E - q * photon_eV(lam)
        if q >= qmin and le(Iv(deficit), drop):
            out.append(q)
        elif q >= qmin and not lt(drop, Iv(deficit)):
            raise ValueError("undecided barrier comparison")
    return out


def flux_ratio(tab, qs, qref):
    tot = Iv(0)
    for q in qs:
        tot = tot + S_iv(tab, q)
    return tot / S_iv(tab, qref)


def claim_C6(p2s_24):
    """3s-hole doorway budget at 1.77 um, 24 TW, without and with IR assistance."""
    roff, phi = r_off_min_24()
    num = Iv(0)
    for q in (39, 41, 43, 45):
        num = num + S_iv(S177, q)
    frac = num / S_iv(S177, 23)
    n3s = frac * SIG_3S_MAX / SIG_AR_MIN
    r3s = n3s * Iv(p2s_24.hi)
    share = r3s / roff
    # IR-assisted creation: every harmonic within the barrier drop of 29.24 eV
    qs = open_orders(S177, LAM_177, IP_AR + AR2_2S, field_LP(24), 25)
    fr = flux_ratio(S177, qs, 23)
    sh_ir = fr * SIG_3S_MAX / SIG_AR_MIN * Iv(p2s_24.hi) / roff
    sh_ir2 = fr * SIG_3S_DATA / SIG_AR_MIN * Iv(p2s_24.hi) / roff
    ok = share.hi < F("0.15") and qs[0] == 31 and sh_ir.hi < F("0.40") and \
        sh_ir2.hi < F("0.08")
    return report("C6", ok,
                  "R_off(1.77um,24TW) >= %s per Ar+ (offset fraction %s); 3s-hole "
                  "population <= %s per Ar+; R_3s <= %s => share <= %s (H39-H45, 10 Mb); with "
                  "IR-assisted creation from all H>=%d: share <= %s (10 Mb), <= %s (2 Mb)" %
                  (fmt(roff.lo, 3), ivfmt(phi, 3), fmt(n3s.hi, 3), fmt(r3s.hi, 3),
                   fmt(share.hi, 3), qs[0], fmt(sh_ir.hi, 3), fmt(sh_ir2.hi, 3)))


def claim_C7():
    """Hidden-flux requirement WITHOUT IR assistance (1.77 um). See C15 for the
    IR-assisted case, which removes this exclusion for bright doorways."""
    roff, _ = r_off_min_24()
    f_sat = roff.lo * SIG_AR_MIN / SIG_SAT_MAX
    f_dpi = roff.lo * SIG_AR_MIN / SIG_DPI_MAX
    s41 = S_iv(S177, 41)
    s43 = S_iv(S177, 43)
    s45 = S_iv(S177, 45)
    rr = max((s45 / s43).hi, (s43 / s41).hi)
    tail = s45.hi * rr / (1 - rr)
    f_ext = Iv(tail) / S_iv(S177, 23)
    meas_3s = (s43 + s45) / S_iv(S177, 23)
    ok = rr < 1 and f_sat > 4 * f_ext.hi / F("1.4") and f_ext.hi < f_sat
    ratio = Fr(f_sat) / f_ext.hi
    return report("C7", ok,
                  "no IR assistance: bright-doorway route needs >= %s of the H23 photon number above 32.17 eV "
                  "(DPI route: >= %s above 43.39 eV); geometric extrapolation of the "
                  "measured cutoff (decay ratio <= %s per order) gives <= %s, i.e. "
                  "required/extrapolated >= %s; measured content 29.2-31.5 eV: %s" %
                  (fmt(f_sat, 3), fmt(f_dpi, 3), fmt(rr, 3), fmt(f_ext.hi, 3), fmt(ratio, 3),
                   ivfmt(meas_3s, 3)))


def claim_C8(cp=PRL5_CP, lpmin=PRL5_LPMIN):
    """2.4 um polarization test (PRL Fig. 5)."""
    off = lpmin - PRL5_NIR_LP
    share = cp / off
    ok = share.hi < F("0.30")
    # CP-unsaturated sequential classes need photons >= 32.17 eV (q>=64 at 2.4 um)
    # or are the dark 2S doorway; check the photon requirement exceeds detected range
    ok = ok and q_min_reaching(IP_AR + E_BRIGHT_MIN, LAM_24_RANGE[0], "even") > max(S24)
    ok = ok and q_min_reaching(IP_AR + AR2_2S, LAM_24_RANGE[0], "even") > max(S24)
    return report("C8", ok,
                  "PRL Fig.5 (2.4um,14TW): CP/LP-offset <= %s; saturated sequential "
                  "doorways and XUV-only channels give equal LP and CP yields => they "
                  "carry <= %s of the 2.4um offset; without IR assistance a CP-sensitive "
                  "sequential channel needs the 2S doorway (q>=%d) or a bright doorway "
                  "(q>=%d); highest detected harmonic q=%d (IR-assisted case: C15, C16)" %
                  (fmt(share.hi, 3), fmt(share.hi, 3),
                   q_min_reaching(IP_AR + AR2_2S, LAM_24_RANGE[0], "even"),
                   q_min_reaching(IP_AR + E_BRIGHT_MIN, LAM_24_RANGE[0], "even"), max(S24)))


def claim_C9(ratio_34=NPLUS_RATIO_34_VS_13p5, ratio_24=NPLUS_RATIO_24_VS_13p5):
    """1.77 um intensity scaling of channels with a fixed yield per ion."""
    I0, n0, mn0, mx0 = FIG46[0]
    I6, n6, mn6, mx6 = FIG46[6]
    I3, n3, mn3, mx3 = FIG46[3]
    O135 = fig46_iv(mn0) - fig46_iv(n0)
    O135 = Iv(max(Fr(0), O135.lo), O135.hi)
    O34 = fig46_iv(mn6) - fig46_iv(n6)
    O24 = fig46_iv(mn3) - fig46_iv(n3)
    share34 = Iv(ratio_34) * O135 / O34
    pred_cp24 = Iv(ratio_24) * O135 / O24
    meas_cp = FIG411_CP / FIG411_LPMIN
    # field ordering used in the argument: |E_CP(25TW)| < E_LP,peak(13.5TW)
    order = lt(field_CP(25), field_LP(F("13.5")))
    ok = share34.hi < F("0.5") and lt(pred_cp24, meas_cp) and order
    return report("C9", ok,
                  "offset growth O(34)/O(13.5) >= %s while N+ grows <= %s: N+-proportional "
                  "(saturated or XUV-only) channels carry <= %s of the 34 TW offset and <= %s "
                  "of the 24 TW offset; measured CP/LP background at 25TW is %s => such "
                  "channels alone do not account for the polarization-independent background" %
                  (fmt((O34 / O135).lo if O135.hi > 0 else 0, 3), fmt(ratio_34, 3),
                   fmt(share34.hi, 3), fmt(pred_cp24.hi, 3), ivfmt(meas_cp, 3)))


_FLOOR_CACHE = {}


def floor_ratio(amps, qs, step, K=360):
    """Memoized floor_ratio_eval (pure function of its arguments)."""
    key = (tuple((q, amps[q]) for q in qs), step, K)
    if key not in _FLOOR_CACHE:
        _FLOOR_CACHE[key] = floor_ratio_eval(amps, qs, step, K)
    return _FLOOR_CACHE[key]


def floor_ratio_eval(amps, qs, step, K=360):
    """Certified bounds on min/max of r(th)=|sum a_q e^{i(m th+phi_q)}|^2 over a period.
    Returns (lower bound of min/max, upper bound of min/max)."""
    q0 = min(qs)
    ms = [(q - q0) // step for q in qs]
    cs = []
    for q in qs:
        a, ph = amps[q]
        c, s = cos_sin_iv(ph)
        cs.append((Iv(a) * c, Iv(a) * s))
    M = Fr(0)
    for i, qi in enumerate(qs):
        for j, qj in enumerate(qs):
            M += amps[qi][0] * amps[qj][0] * (ms[i] - ms[j]) ** 2
    h = Fr(rup(TWOPI.hi / K))
    w1 = cos_sin_iv(h)
    wr, wi = Iv(1), Iv(0)
    vals = []
    for k in range(K + 1):
        # powers of w = e^{i k h}
        pr, pi_ = Iv(1), Iv(0)
        zr, zi = Iv(0), Iv(0)
        mmax = max(ms)
        powers = []
        for m in range(mmax + 1):
            powers.append((pr, pi_))
            pr, pi_ = pr * wr - pi_ * wi, pr * wi + pi_ * wr
        for (cr, ci), m in zip(cs, ms):
            br, bi = powers[m]
            zr = zr + (cr * br - ci * bi)
            zi = zi + (cr * bi + ci * br)
        vals.append(zr.sq() + zi.sq())
        wr, wi = wr * w1[0] - wi * w1[1], wr * w1[1] + wi * w1[0]
    err = M * h * h / 8
    mn_lo = min(v.lo for v in vals) - err
    mx_hi = max(v.hi for v in vals) + err
    mn_hi = min(v.hi for v in vals)
    mx_lo = max(v.lo for v in vals)
    lower = mn_lo / mx_hi if mn_lo > 0 else Fr(0)
    upper = mn_hi / mx_lo
    return lower, upper


def claim_C10(ar177=None, ar24=None):
    """Launch-rate floor of the argon-ionizing part of the measured APTs."""
    ar177 = [23, 25, 27, 29, 31, 33, 35, 37, 39, 41] if ar177 is None else ar177
    ar24 = [32, 34, 36, 38] if ar24 is None else ar24
    full177 = sorted(AMP177)
    full24 = sorted(AMP24)
    a_lo, _ = floor_ratio(AMP177, ar177, 2)
    _, f_up = floor_ratio(AMP177, full177, 2)
    b_lo, _ = floor_ratio(AMP24, ar24, 2)
    _, g_up = floor_ratio(AMP24, full24, 2)
    _, h_up = floor_ratio(AMP24, [30] + ar24, 2)
    ok = a_lo > F("0.12") and f_up < F("0.01") and b_lo > F("0.30") and \
        g_up < F("0.001") and h_up < F("0.001")
    return report("C10", ok,
                  "min/max of XUV launch rate: 1.77um full APT <= %s, 1.77um H>=23 only >= %s; "
                  "2.4um full APT <= %s, H>=32 only >= %s, H>=30 <= %s" %
                  (fmt(f_up, 3), fmt(a_lo, 3), fmt(g_up, 3), fmt(b_lo, 3), fmt(h_up, 3)))


def claim_C11(rec177=None):
    """Wavelength contrast of the high-energy APT content vs offset contrast."""
    c41 = (S_iv(S177, 41) / S_iv(S177, 23)).lo
    c56 = (S_iv(S24, 56) / S_iv(S24, 32)).hi
    c3s_177 = ((S_iv(S177, 43) + S_iv(S177, 45)) / S_iv(S177, 23)).lo
    c3s_24 = (Iv(3 * S24_NONDET_MAX) / S_iv(S24, 32)).hi
    contrast = min(c41 / c56, c3s_177 / c3s_24)
    _, phi = r_off_min_24()
    frac177_hi = Fr(0)
    frac177_lo = Fr(10)
    for (I, nir, mn, mx) in FIG46:
        ph = (fig46_iv(mn) - fig46_iv(nir)) / (fig46_iv(mx) - fig46_iv(nir))
        frac177_hi = max(frac177_hi, ph.hi)
        frac177_lo = min(frac177_lo, ph.lo)
    off_ratio_hi = frac177_hi / PRL3_OFFSET_FRAC.lo
    needed = contrast / off_ratio_hi
    # polarization-independent part of the offset fraction at each wavelength
    rec = recollision_share_177()[1].hi if rec177 is None else rec177
    pi177 = (1 - rec) * frac177_lo
    pi24 = (PRL5_CP / (PRL5_LPMIN - PRL5_NIR_LP)).hi * PRL3_OFFSET_FRAC.hi
    ok = contrast > 30 and needed > 5 and frac177_lo > PRL3_OFFSET_FRAC.hi and \
        pi177 > 3 * pi24
    return report("C11", ok,
                  "high-energy APT content 1.77um/2.4um >= %s; offset fraction 1.77um in "
                  "[%s, %s] vs 2.4um %s (ratio <= %s); ONE leakage origin at both "
                  "wavelengths would need the recollision peak per Ar+ to be >= %s x larger "
                  "at 1.77um; polarization-independent offset fraction: >= %s (1.77um) vs "
                  "<= %s (2.4um)" % (fmt(contrast, 3), fmt(frac177_lo, 3), fmt(frac177_hi, 3),
                                 ivfmt(PRL3_OFFSET_FRAC, 3), fmt(off_ratio_hi, 3), fmt(needed, 3),
                                 fmt(pi177, 3), fmt(pi24, 3)))


# thesis Fig. 4.10 (1.77 um, 31 TW, coarse large-delay scan, units 1e4 counts)
FIG410_END = Iv(F("0.95"), F("1.06"))     # mean of the two points at +26..+28 cycles
FIG410_NEG = Iv(F("0.64"), F("0.74"))     # mean of the seven points at -18..-9 cycles
FIG410_NIRLINE = Iv(F("0.84"), F("0.90"))  # dashed NIR-only line
FIG410_PEAK_MIN = F("3.20")               # largest data point (true QTS maximum >= it)


def claim_C12(y_end=FIG410_END):
    """Persistence bound on long-lived (>= 1 ps) doorways at 1.77 um, 31 TW."""
    I, n, mn, mx = FIG46[5]
    phi = (fig46_iv(mn) - fig46_iv(n)) / (fig46_iv(mx) - fig46_iv(n))
    base_lo = min(FIG410_NEG.lo, FIG410_NIRLINE.lo)
    base_hi = FIG410_NIRLINE.hi
    off_lo = phi.lo * (FIG410_PEAK_MIN - base_hi)
    # convention A (thesis text: positive delay = XUV first)
    shA_cons = (y_end.hi - base_lo) / off_lo
    shA_line = (y_end.hi - FIG410_NIRLINE.lo) / off_lo
    # convention B (axis label t_XUV - t_NIR: negative delay = XUV first)
    shB = (FIG410_NEG.hi - base_lo) / off_lo
    ok = off_lo > 0 and shA_cons < F("0.70") and shA_line < F("0.40") and shB < F("0.20")
    return report("C12", ok,
                  "offset(31TW) >= %s (fig units, offset fraction >= %s); long-lived doorway "
                  "share <= %s (XUV-first = positive delay, baseline from the scan's own "
                  "negative-delay points), <= %s (baseline = NIR-only line), <= %s "
                  "(XUV-first = negative delay)" %
                  (fmt(off_lo, 3), fmt(phi.lo, 3), fmt(shA_cons, 3), fmt(shA_line, 3),
                   fmt(shB, 3)))


def claim_C13(fig46=None):
    """1.77 um: the offset fraction phi = (min-NIR)/(max-NIR) stays in a narrow band
    while the offset itself grows by a large factor (offset tracks recollision)."""
    rows = FIG46 if fig46 is None else fig46
    phis = []
    for (I, n, mn, mx) in rows:
        ph = (fig46_iv(mn) - fig46_iv(n)) / (fig46_iv(mx) - fig46_iv(n))
        phis.append(ph)
    lo = min(ph.lo for ph in phis)
    hi = max(ph.hi for ph in phis)
    O0 = fig46_iv(rows[0][2]) - fig46_iv(rows[0][1])
    O6 = fig46_iv(rows[-1][2]) - fig46_iv(rows[-1][1])
    growth = O6.lo / O0.hi
    spread = hi / lo
    ok = growth > 6 and spread < 3 and lo > F("0.25")
    return report("C13", ok,
                  "1.77um, 13.5-34 TW: offset grows >= %s x, but offset/modulation stays in "
                  "[%s, %s] (spread <= %s x); central values %s (a scaling fact only: it does "
                  "not identify recollision, see C14)" %
                  (fmt(growth, 3), fmt(lo, 3), fmt(hi, 3), fmt(spread, 3),
                   ", ".join(fmt((r[2] - r[1]) / (r[3] - r[1]), 2) for r in rows)))


def recollision_share_177(cpmin=FIG411_CPMIN, k=K_CP_MAX):
    """(CP background)/(LP minimum) and the resulting recollision share x of the LP
    offset.  With O_CP <= (1-x) O k + x O / s, k = largest CP/LP ratio of the other
    channels and s = suppression of recollision in CP:
    x <= (k - O_CP/O_LP) / (k - 1/s)."""
    ratio = cpmin / FIG411_LPMIN          # not subtracting NIR-only LP is conservative
    x_hi = (k - ratio.lo) / (k - 1 / FIG411_MOD_SUPPR.lo)
    x_hi = min(Fr(1), max(Fr(0), x_hi))
    return ratio, Iv(0, x_hi)


def claim_C14(cpmin=FIG411_CPMIN):
    """Reviewer point 1: polarization test of the two-color background at 1.77 um."""
    ratio, x1 = recollision_share_177(cpmin, Fr(1))
    x = recollision_share_177(cpmin)[1]
    ok = ratio.lo > F("0.85") and x1.hi < F("0.15") and x.hi < F("0.27")
    return report("C14", ok,
                  "Fig.4.11 / BNL slide (1.77um, 25TW): CP background / LP minimum in %s "
                  "while the 2w modulation drops 7-8 x => recollision share of the 1.77um "
                  "offset <= %s (other channels not stronger in CP), <= %s (up to %s x stronger); "
                  "the recollision-type claim for 1.77um is withdrawn" %
                  (ivfmt(ratio, 3), fmt(x1.hi, 3), fmt(x.hi, 3), fmt(K_CP_MAX, 3)))


def n_ir_min(E, q, lam):
    """Smallest n >= 0 with (q + n) hw >= E (weak-field photon count)."""
    n = 0
    while (q + n) * photon_eV(lam) < E:
        n += 1
    return n


def claim_C15(n_allowed=99, e_bright=None):
    """Reviewer point 2a: IR-assisted XUV production of excited Ar+ (energy, budget)."""
    Eb = (IP_AR + E_BRIGHT_MIN) if e_bright is None else e_bright
    E3s = IP_AR + AR2_2S
    n = dict((q, n_ir_min(Eb, q, LAM_177)) for q in (41, 43, 45))
    ok = n == {41: 5, 43: 3, 45: 1} and n[45] <= n_allowed
    ok = ok and n_ir_min(Eb, 45, 1760) == 1 and n_ir_min(Eb, 45, 1780) == 2
    ok = ok and n_ir_min(E3s, 41, LAM_177) == 1 and n_ir_min(E3s, 56, LAM_24) == 1
    ok = ok and n_ir_min(Eb, 56, LAM_24) == 7
    e46 = 46 * photon_eV(LAM_177)
    roff, _ = r_off_min_24()
    need = roff.lo * SIG_AR_MIN / SIG_SAT_MAX      # flux ratio needed at 4 Mb
    f45 = flux_ratio(S177, [45], 23)
    f4345 = flux_ratio(S177, [43, 45], 23)
    share45 = f45.hi / need
    ok = ok and share45 < F("0.45") and f4345.lo > need     # H43+H45: NOT excluded
    qs = open_orders(S177, LAM_177, Eb, field_LP(24), 25)
    fb = flux_ratio(S177, qs, 23)
    sig_need = roff.lo * SIG_AR_MIN / fb.hi
    # central values: phi=1.32/2.67, Ar2+ = 0.1675, Ar+ = 575, sigma_Ar = 33 Mb
    roff_c = F("1.32") / F("2.67") * F("0.1675") / 575
    sig_c = roff_c * 33 * S177[23] / sum(S177[q] for q in qs)
    q24 = open_orders(S24, LAM_24, Eb, field_LP(14), 34)
    fb24 = flux_ratio(S24, q24, 32)
    ok = ok and qs[0] == 35 and q24[0] == 48 and fb.lo / need > 1 and \
        (fb / fb24).lo > 50 and sig_need < F("0.2")
    return report("C15", ok,
                  "H45+1 IR photon = %s eV > %s eV (IR photons to bright Ar+*: H45 %d, H43 %d, "
                  "H41 %d; H56 at 2.4um %d; to the 3s hole: H41 1, H56 1); H45 alone at 4 Mb "
                  "<= %s of the 24TW offset, but H43+H45 flux %s >= required %s => NOT "
                  "excluded; over-the-barrier set H>=%d (drop %s eV): needs effective cross "
                  "section >= %s Mb (central %s Mb); same content at 2.4um (H>=%d) is >= %s x "
                  "smaller, <= %s of H32" %
                  (fmt(e46, 7), fmt(Eb, 7), n[45], n[43], n[41], n_ir_min(Eb, 56, LAM_24),
                   fmt(share45, 3), ivfmt(f4345, 3), fmt(need, 3), qs[0],
                   ivfmt(barrier_drop(field_LP(24)), 4), fmt(sig_need, 3), fmt(sig_c, 3),
                   q24[0], fmt((fb / fb24).lo, 3), fmt(fb24.hi, 3)))


def acos_iv(rho):
    """Enclosure of acos(rho) for an interval rho inside [0, 1) (bisection on cos)."""
    def one(x, want_low):
        a, b = Fr(0), Fr(8, 5)            # cos(0)=1 > x >= 0 > cos(1.6)
        for _ in range(24):
            m = (a + b) / 2
            c = cos_sin_iv(m)[0]
            if c.lo > x:
                a = m
            elif c.hi < x:
                b = m
            else:
                break
        return a if want_low else b
    rho = Iv.c(rho)
    return Iv(one(rho.hi, True), one(rho.lo, False))


def open_fraction(deficit, Fpk, cp):
    """Fraction of the NIR cycle in which 2 sqrt(|F(t)|) >= deficit (over-the-barrier
    escape in the instantaneous field).  CP: |F| = Fpk/sqrt2 at all times."""
    if deficit <= 0:
        return Iv(1)
    fc = (Iv(deficit) / E_H / 2).sq()
    if cp:
        f = Fpk / isqrt_iv(Iv(2))
        if le(fc, f):
            return Iv(1)
        if lt(f, fc):
            return Iv(0)
        raise ValueError("undecided")
    if lt(Fpk, fc):
        return Iv(0)
    return acos_iv(fc / Fpk) * 2 / PI


def assisted_ratio(tab, lam, qs, F1, cp1, F2, cp2):
    """Range of sum S_q w1_q / sum S_q w2_q when every S_q varies independently within
    x/: SPEC_ERR.  A linear-fractional function has its extrema at box vertices."""
    Eb = IP_AR + E_BRIGHT_MIN
    w1 = [open_fraction(Eb - q * photon_eV(lam), F1, cp1) for q in qs]
    w2 = [open_fraction(Eb - q * photon_eV(lam), F2, cp2) for q in qs]
    lo = hi = None
    for bits in range(1 << len(qs)):
        a_lo = a_hi = b_lo = b_hi = Fr(0)
        for i, q in enumerate(qs):
            sv = tab[q] * SPEC_ERR if (bits >> i) & 1 else tab[q] / SPEC_ERR
            a_lo += sv * w1[i].lo
            a_hi += sv * w1[i].hi
            b_lo += sv * w2[i].lo
            b_hi += sv * w2[i].hi
        if b_lo == 0:
            raise ZeroDivisionError("no open harmonic")
        lo = a_lo / b_hi if lo is None else min(lo, a_lo / b_hi)
        hi = a_hi / b_lo if hi is None else max(hi, a_hi / b_lo)
    return Iv(lo, hi)


def claim_C16(ratio_34=NPLUS_RATIO_34_VS_13p5, ratio_24=NPLUS_RATIO_24_VS_13p5,
              cp_field=True):
    """Polarization and intensity dependence of the IR-assisted channel (models)."""
    qs = [33, 35, 37, 39, 41, 43, 45]
    f25 = field_LP(25) if cp_field else field_LP(5)
    cplp = assisted_ratio(S177, LAM_177, qs, f25, True, field_LP(25), False)
    g34 = assisted_ratio(S177, LAM_177, qs, field_LP(34), False, field_LP(F("13.5")), False)
    g24 = assisted_ratio(S177, LAM_177, qs, field_LP(24), False, field_LP(F("13.5")), False)
    cp24 = assisted_ratio(S24, LAM_24, [48, 52, 54, 56], field_LP(14), True,
                          field_LP(14), False)
    meas = FIG411_CPMIN / FIG411_LPMIN
    I0, n0, mn0, mx0 = FIG46[0]
    O0 = fig46_iv(mn0) - fig46_iv(n0)
    O3 = fig46_iv(FIG46[3][2]) - fig46_iv(FIG46[3][1])
    O6 = fig46_iv(FIG46[6][2]) - fig46_iv(FIG46[6][1])
    sh34 = g34.hi * ratio_34 * O0.hi / O6.lo
    sh24 = g24.hi * ratio_24 * O0.hi / O3.lo
    # scalar n-photon model: LP average <cos^2n> = C(2n,n)/4^n, CP = 2^-n
    pert = []
    c = Fr(1)
    for n in range(1, 8):
        c = c * Fr(2 * n - 1, 2 * n)
        pert.append(Fr(1, 2 ** n) / c)
    ok = cplp.lo <= meas.hi and cplp.hi >= meas.lo and cplp.lo > F("0.9") and \
        cplp.hi <= K_CP_MAX and \
        cp24.lo > PRL5_CP.hi / PRL5_LPMIN.lo and sh34 < F("0.85") and sh24 < F("0.75") and \
        pert[0] == 1 and pert[1] == Fr(2, 3) and pert[2] == Fr(2, 5) and \
        pert[1] < meas.lo and pert[6] < F("0.04")
    return report("C16", ok,
                  "IR-assisted channel, over-the-barrier model: CP/LP yield %s at 1.77um,25TW "
                  "(measured background %s) and %s at 2.4um,14TW (measured <= %s); share of the "
                  "1.77um offset <= %s at 24TW and <= %s at 34TW; scalar n-photon model: CP/LP = "
                  "1, 2/3, 2/5 for n=1,2,3 and %s for n=7" %
                  (ivfmt(cplp, 3), ivfmt(meas, 3), ivfmt(cp24, 3),
                   fmt((PRL5_CP / (PRL5_LPMIN - PRL5_NIR_LP)).hi, 3), fmt(sh24, 3),
                   fmt(sh34, 3), fmt(pert[6], 3)))


def claim_C17(ip_arp=IP_ARP, nir_fraction=None):
    """Reviewer point 2b: sequential XUV-XUV ionization Ar -> Ar+ -> Ar2+."""
    ok = True
    q177 = [q for q in sorted(S177) if q * photon_eV(LAM_177) >= ip_arp]
    q24 = [q for q in sorted(S24) if q * photon_eV(LAM_24) >= ip_arp]
    ok = ok and q177 == [41, 43, 45] and q24 == [54, 56]
    for lam in LAM_177_RANGE:
        ok = ok and 41 * photon_eV(lam) >= ip_arp > 39 * photon_eV(lam)
    for lam in LAM_24_RANGE:
        ok = ok and 54 * photon_eV(lam) >= ip_arp > 52 * photon_eV(lam)
    if not q177:
        return report("C17", False, "channel closed")
    # required fraction P1 of argon atoms ionized by the XUV pulse.  H39 is included
    # (it reaches the threshold from 2P1/2 at 1760 nm, or with one IR photon).
    roff, _ = r_off_min_24()
    fr = flux_ratio(S177, [39] + q177, 23)
    p1_hard = roff.lo * SIG_AR_MIN / (fr.hi * SIG_ARP_PEAK)
    p1_avg = roff.lo * SIG_AR_MIN / (fr.hi * SIG_ARP_AVG)
    # (i) NIR-independent yield cannot exceed the 13.5 TW offset
    O = [fig46_iv(r[2]) - fig46_iv(r[1]) for r in FIG46]
    sh24 = O[0].hi / O[3].lo
    sh34 = O[0].hi / O[6].lo
    # (ii) an XUV-only yield is present at every delay, also at -18..-9 cycles (31 TW)
    I, n, mn, mx = FIG46[5]
    phi = (fig46_iv(mn) - fig46_iv(n)) / (fig46_iv(mx) - fig46_iv(n))
    rho = (fig46_iv(n) / fig46_iv(mx)).lo if nir_fraction is None else nir_fraction
    M = FIG410_PEAK_MIN
    delay = (FIG410_NEG.hi - rho * M) / (phi.lo * (1 - rho) * M)
    delay0 = FIG410_NEG.hi / (phi.lo * M)
    ok = ok and sh24 < F("0.35") and sh34 < F("0.20") and delay < F("0.20") and \
        delay0 < 1 and p1_hard > F("5e-4")
    return report("C17", ok,
                  "XUV-XUV: open for %s at 1.77um and %s at 2.4um; polarization-independent, "
                  "so <= the C8 limit at 2.4um; at 1.77um a NIR-independent yield is <= %s of the "
                  "offset at 24TW, <= %s at 34TW, and <= %s at 31TW from the negative-delay yield "
                  "(<= %s with no NIR subtraction); full 24TW offset needs an XUV-ionized argon "
                  "fraction >= %s (200 Mb peak) or >= %s (40 Mb average) per pulse" %
                  ("+".join("H%d" % q for q in q177), "+".join("H%d" % q for q in q24),
                   fmt(sh24, 3), fmt(sh34, 3), fmt(delay, 3), fmt(delay0, 3),
                   fmt(p1_hard, 3), fmt(p1_avg, 3)))


def claim_C18(meas24=PRL3_OFFSET_FRAC, floors=None):
    """Reviewer point 3: the launch-profile limits do NOT match the measured offsets."""
    ar177 = [23, 25, 27, 29, 31, 33, 35, 37, 39, 41]
    if floors is None:
        a_lo = floor_ratio(AMP177, ar177, 2)
        b_lo = floor_ratio(AMP24, [32, 34, 36, 38], 2)
        full24 = floor_ratio(AMP24, sorted(AMP24), 2)[1]
        floors = (a_lo[0], a_lo[1], b_lo[0], full24)
    a, a_up, b, g = floors
    cen = [(r[2] - r[1]) / (r[3] - r[1]) for r in FIG46]
    over = b > meas24.hi                       # 2.4 um: lower bound above the data
    under = 2 * a_up < min(cen)                # 1.77 um: floor below half of the data
    ok = over and under and g < meas24.lo
    return report("C18", ok,
                  "launch-profile limits vs data: 2.4um H>=32 floor >= %s EXCEEDS measured %s "
                  "(ratio >= %s), so this limit is ruled out; 1.77um H>=23 floor in [%s, %s] is "
                  "less than half of the central offsets [%s, %s]; no match at either wavelength" %
                  (fmt(b, 3), ivfmt(meas24, 3), fmt(b / meas24.hi, 3), fmt(a, 3), fmt(a_up, 3),
                   fmt(min(cen), 2), fmt(max(cen), 2)))


def info_floor_sensitivity(n_samples=200, grid=360):
    """NOT a certified claim: float Monte-Carlo of the launch-rate floor under
    digitization errors (amplitude x exp(U[-0.3,0.3]), phase + U[-0.6,0.6] rad)."""
    import cmath
    import math
    import random
    rng = random.Random(4007)
    cases = [("1.77um H>=23", AMP177, [23, 25, 27, 29, 31, 33, 35, 37, 39, 41]),
             ("1.77um all  ", AMP177, sorted(AMP177)),
             ("2.4um H>=32 ", AMP24, [32, 34, 36, 38]),
             ("2.4um H>=30 ", AMP24, [30, 32, 34, 36, 38])]
    ths = [2 * math.pi * k / grid for k in range(grid)]
    print("INFO (float Monte-Carlo, not certified): launch-rate min/max under "
          "digitization errors, %d samples: 5th pct / median / 95th pct" % n_samples)
    for name, amps, qs in cases:
        q0 = min(qs)
        res = []
        for _ in range(n_samples):
            pert = {}
            for q in sorted(amps):
                a, ph = amps[q]
                pert[q] = (float(a) * math.exp(rng.uniform(-0.3, 0.3)),
                           float(ph) + rng.uniform(-0.6, 0.6))
            vals = []
            for t in ths:
                z = 0j
                for q in qs:
                    a, ph = pert[q]
                    z += a * cmath.exp(1j * (((q - q0) // 2) * t + ph))
                vals.append(abs(z) ** 2)
            res.append(min(vals) / max(vals))
        res.sort()
        print("     %s  %.2g / %.2g / %.2g" % (name, res[n_samples // 20], res[n_samples // 2],
                                               res[(19 * n_samples) // 20]))


# ---------------------------------------------------------------------------
# 6. Main run
# ---------------------------------------------------------------------------
def main():
    print("PC-4007 verifier: sequential channels for the QTS Ar2+ offset")
    print("interval precision 2^-%d; pi in %s; I_au in %s W/cm^2" %
          (PREC, ivfmt(PI, 12), ivfmt(I_AU, 9)))
    print("hc = %s eV nm (exact SI); hw(1770nm)=%s eV; hw(2400nm)=%s eV" %
          (fmt(HC_EV_NM, 12), fmt(photon_eV(LAM_177), 9), fmt(photon_eV(LAM_24), 9)))
    print("-" * 78)
    claim_C1()
    claim_C2()
    claim_C3()
    claim_C4()
    _, p2s24 = claim_C5()
    claim_C6(p2s24)
    claim_C7()
    claim_C8()
    claim_C9()
    claim_C10()
    claim_C11()
    claim_C12()
    claim_C13()
    claim_C14()
    claim_C15()
    claim_C16()
    claim_C17()
    claim_C18()
    print("-" * 78)
    info_floor_sensitivity()
    print("-" * 78)
    n_ok = sum(1 for _, ok in RESULTS if ok)
    print("CLAIMS: %d/%d verified" % (n_ok, len(RESULTS)))
    all_ok = n_ok == len(RESULTS)

    print("-" * 78)
    print("NEGATIVE CONTROLS (each mutation must make its target check FAIL)")
    saved = list(RESULTS)
    controls = []

    def control(name, fn):
        before = len(RESULTS)
        QUIET[0] = True
        r = fn()
        QUIET[0] = False
        ok = RESULTS[before][1] if len(RESULTS) > before else r
        del RESULTS[before:]
        failed = not ok
        controls.append(failed)
        print("  [%s] %s" % ("FAILED-AS-EXPECTED" if failed else "DID-NOT-FAIL", name))

    control("N1 3s-hole level misplaced at 12.9 eV (threshold 28.66 eV)",
            lambda: claim_C1(e2s=F("12.9")))
    control("N2 driver at 2.30-2.34 um instead of 2.38-2.42 um",
            lambda: claim_C2(lam24=(2300, 2340)))
    control("N3 drop the 1/sqrt(2) circular-polarization field factor",
            lambda: claim_C4(cp_factor_sqrt2=False))
    control("N4 use Z=1 (neutral-like) barrier for the Ar+ -> Ar2+ step",
            lambda: claim_C4(Z=1))
    control("N5 ignore the final-state shift: Ip(2S->Ar2+) = 27.63-13.48 = 14.15 eV",
            lambda: claim_C5(ip_2s=IP_ARP - AR2_2S)[0])
    control("N6 assume CP level equals the LP offset at 2.4 um (as at 1.77 um)",
            lambda: claim_C8(cp=Iv(F("0.15"), F("0.25"))))
    control("N7 count the sub-threshold H21 as an argon-ionizing harmonic",
            lambda: claim_C10(ar177=[21, 23, 25, 27, 29, 31, 33, 35, 37, 39, 41]))
    control("N8 allow the Ar+ yield to grow 10x between 13.5 and 34 TW",
            lambda: claim_C9(ratio_34=F("10")))
    control("N9 count H30 (0.26 eV below threshold) as ionizing in the 2.4 um floor",
            lambda: claim_C10(ar24=[30, 32, 34, 36, 38]))
    control("N10 let the long-delay yield stay at the overlap minimum (2.25e4)",
            lambda: claim_C12(y_end=Iv(F("2.20"), F("2.30"))))
    control("N11 replace the 34 TW offset by a NIR-independent (13.5 TW-sized) offset",
            lambda: claim_C13(fig46=FIG46[:6] + [(F("34"), F("2.10"), F("2.40"), F("9.10"))]))
    control("N12 [point 1] use the MIR-alone CP signal (zero) as the two-color background",
            lambda: claim_C14(cpmin=Iv(F("0"), F("0.05"))))
    control("N13 [point 1] assume 80 % of the 1.77 um offset is recollision",
            lambda: claim_C11(rec177=F("0.8")))
    control("N14 [point 2] forbid IR photons (H45 alone cannot reach 32.17 eV)",
            lambda: claim_C15(n_allowed=0))
    control("N15 [point 2] bright threshold misplaced at 33.0 eV",
            lambda: claim_C15(e_bright=F("33.0")))
    control("N16 [point 2] CP intensity of 5 instead of 25 TW/cm^2 for the IR-assisted channel",
            lambda: claim_C16(cp_field=False))
    control("N17 [point 2] claim that no detected harmonic ionizes Ar+ (threshold 31.6 eV)",
            lambda: claim_C17(ip_arp=F("31.6")))
    control("N18 [point 2] drop the NIR-only yield from the negative-delay test",
            lambda: claim_C17(nir_fraction=Fr(0)))
    control("N19 [point 3] pretend the measured 2.4 um offset fraction reaches 0.40",
            lambda: claim_C18(meas24=Iv(F("0.14"), F("0.40"))))
    RESULTS[:] = saved
    n_fail = sum(1 for x in controls if x)
    print("NEGATIVE CONTROLS: %d/%d failed as expected" % (n_fail, len(controls)))
    print("-" * 78)
    if all_ok and n_fail == len(controls):
        print("OVERALL: ALL CLAIMS VERIFIED; ALL NEGATIVE CONTROLS FAILED AS EXPECTED")
        return 0
    print("OVERALL: VERIFICATION INCOMPLETE")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
