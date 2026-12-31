#!/usr/bin/env python3
"""
scratch/mix.py -- PC-4497 exploration helper (NOT certified; float quadrature).

This file is self-contained: Python standard library only, no network,
no other local files.  It is also the helper module that scratch/needk.py
and scratch/combk.py load by explicit file path (so they work under
`python3 -I -B`, which does not put the script directory on sys.path).

Model.  Orientation-averaged 229Th O-center M1 line, eq. (1) of proof.md:
  D(x) = sum_{s,n} int_0^1 deta p(eta) W_{s,n}(eta) f(|x|/A)/(2A),
  A = |a_{s,n}(eta)|,  a = s r/4 - mu~_n/40,  W = 1/6 + s mu~_n/60
(weight formula and branch coefficients as in arXiv:2610.11010).
x is the detuning in units of nu-scale = kappa * (EFG width parameter).
Radial laws f(R) of |U|:
  * 5D Cauchy (gam=1, sig=0):   f = (16/3pi) R^4/(1+R^2)^3
  * Cauchy5(gam) + Gauss5(sig): 5D Hankel transform of exp(-gam t - sig^2 t^2/2)
  * pure isotropic Gaussian (Czjzek, gam=0, sig=1): f = R^4 exp(-R^2/2)/(3 sqrt(pi/2))
The observed line is D convolved with a scalar kernel K (Lorentz or Gauss).
For each kernel the nu-scale is fitted so that the outer FWHM is 1.062 MHz
(X2 O-center, Table 1 of arXiv:2604.16640).

Run standalone:  python3 -I -B scratch/mix.py
It prints the Cauchy self-check and the dip contrast at a 10 kHz Lorentz
kernel for several tensor-disorder mixtures (proof.md Sec. 4, first table).
"""
import math
import sys

R_Q = 0.57005          # Q_m/Q_g (arXiv:2604.16640)
TARGET = 1.062         # MHz, X2 O-center FWHM (Table 1 of arXiv:2604.16640)


# ---------------------------------------------------------------------------
# Branch structure
# ---------------------------------------------------------------------------
def roots(eta):
    """normalized ground eigenvalues mu~ (roots of x^3 - 84 x - 160 tau)"""
    M = math.sqrt(1 + eta * eta / 3)
    tau = (1 - eta * eta) / M ** 3
    c = 2 * math.sqrt(28)
    arg = (3 * 160 * tau / (2 * 84)) * math.sqrt(3 / 84)
    ph = math.acos(arg)
    return [c * math.cos(ph / 3 - 2 * math.pi * k / 3) for k in range(3)]


def branches(eta, r=R_Q):
    out = []
    for mu in roots(eta):
        for s in (1, -1):
            a = s * r / 4 - mu / 40
            W = 1 / 6 + s * mu / 60
            out.append((a, W, s, mu))
    return out


def peta(e):
    """isotropic (Czjzek / Le Caer) marginal density of eta"""
    return 3 * e * (1 - e * e / 9) * (1 + e * e / 3) ** -2.5


def gl(n):
    """Gauss-Legendre nodes and weights on [-1, 1]"""
    xs = []
    ws = []
    for i in range(1, n + 1):
        x = math.cos(math.pi * (i - 0.25) / (n + 0.5))
        for _ in range(100):
            p0, p1 = 1.0, x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < 1e-15:
                break
        xs.append(x)
        ws.append(2 / ((1 - x * x) * dp * dp))
    return xs, ws


# mixing measure over eta (48-point Gauss-Legendre on [0,1])
X48, W48 = gl(48)
ET = [(x + 1) / 2 for x in X48]
WE = [w / 2 for w in W48]
MIX = []
for _e, _w in zip(ET, WE):
    for _a, _W, _s, _mu in branches(_e):
        MIX.append((abs(_a), _w * peta(_e) * _W))


# ---------------------------------------------------------------------------
# Line shape, convolution, contrast, width fit
# ---------------------------------------------------------------------------
def Dline(x, fR):
    x = abs(x)
    return sum(m / (2 * A) * fR(x / A) for A, m in MIX)


def fC(R):
    return 16 / (3 * math.pi) * R ** 4 / (1 + R * R) ** 3


def table(fR, h=0.0025, X=30.0):
    n = int(X / h)
    return h, [Dline(i * h, fR) for i in range(n + 1)]


def conv(tab, K, nu):
    """trapezoid convolution of the tabulated even profile with kernel K at nu"""
    h, T = tab
    n = len(T) - 1
    s = 0.0
    for i in range(-n, n + 1):
        wgt = 0.5 if abs(i) == n else 1.0
        s += wgt * T[abs(i)] * K(nu - i * h)
    return s * h


def lor(w):
    """Lorentzian with HWHM w"""
    return lambda x: w / math.pi / (x * x + w * w)


def gau(sig):
    """Gaussian with standard deviation sig"""
    return lambda x: math.exp(-x * x / (2 * sig * sig)) / (sig * math.sqrt(2 * math.pi))


def contrast(K, tab):
    """returns (center, peak, peak position, contrast = 1 - center/peak)"""
    c = conv(tab, K, 0.0)
    best = max((conv(tab, K, v / 200), v / 200) for v in range(10, 120, 2))
    v0 = best[1]
    lo = v0 - 0.01
    hi = v0 + 0.01
    for _ in range(25):
        m1 = lo + (hi - lo) / 3
        m2 = hi - (hi - lo) / 3
        if conv(tab, K, m1) < conv(tab, K, m2):
            lo = m1
        else:
            hi = m2
    pk = conv(tab, K, (lo + hi) / 2)
    return c, pk, (lo + hi) / 2, 1 - c / pk if pk > c else 0.0


def outer_fwhm(tab, K, s):
    """outer FWHM in MHz of D_s(nu) = D(nu/s)/s convolved with K (MHz units)"""
    Ks = lambda x: s * K(s * x)
    pk = max(conv(tab, Ks, v / 100) for v in range(0, 60))
    hm = pk / 2
    lo, hi = 0.15, 6.0
    for _ in range(30):
        m = (lo + hi) / 2
        if conv(tab, Ks, m) > hm:
            lo = m
        else:
            hi = m
    return 2 * lo * s


def solve(tab, K, target=TARGET):
    """nu-scale s (MHz) such that the observed outer FWHM equals target"""
    lo, hi = 0.2, 3.0
    for _ in range(22):
        m = (lo + hi) / 2
        if outer_fwhm(tab, K, m) < target:
            lo = m
        else:
            hi = m
    return (lo + hi) / 2


# ---------------------------------------------------------------------------
# Radial laws
# ---------------------------------------------------------------------------
def fR_voigt(gam, sig, Rmax=40.0, dR=0.02):
    """radial density of |U| for U = Cauchy5(gam) + Gauss5(sig), 5D Hankel transform
    of the characteristic function phi(t) = exp(-gam t - sig^2 t^2/2)"""
    T = 1.0
    while math.exp(-gam * T - sig * sig * T * T / 2) > 1e-17:
        T *= 1.2
    n = int(T / 0.004) + 1
    h = T / n
    ts = [i * h for i in range(n + 1)]
    ph = [math.exp(-gam * t - sig * sig * t * t / 2) * t * t for t in ts]
    pre = (2 * math.pi) ** -2.5 * math.sqrt(2 / math.pi) * (8 * math.pi ** 2 / 3)
    out = []
    for j in range(int(Rmax / dR) + 1):
        r = j * dR
        if r == 0:
            out.append(0.0)
            continue
        s = 0.0
        for i in range(1, n + 1):
            t = ts[i]
            x = r * t
            g = (math.sin(x) / x - math.cos(x)) if x > 1e-3 else x * x / 3
            s += (0.5 if i == n else 1.0) * ph[i] * g
        out.append(pre * r * r * s * h)
    return dR, out


def interp(tab, tailc):
    dR, T = tab
    Rmax = dR * (len(T) - 1)

    def f(R):
        if R >= Rmax:
            return tailc / (R * R)
        i = int(R / dR)
        u = R / dR - i
        return T[i] * (1 - u) + T[i + 1] * u
    return f


def radial_law(gam, sig):
    """f(R) for the tensor-disorder model (gam, sig); gam = 0 means pure Gaussian"""
    if gam == 0:
        nrm = 3 * math.sqrt(math.pi / 2)
        return lambda R: R ** 4 * math.exp(-R * R / 2) / nrm
    return interp(fR_voigt(gam, sig), 16 / (3 * math.pi) * gam)


def model_name(gam, sig):
    if gam == 0:
        return "pure isotropic Gaussian (Czjzek)"
    if sig == 0:
        return "5D Cauchy (point defects only)"
    return "Cauchy + Gaussian, sigma = %g gamma" % (sig / gam)


# ---------------------------------------------------------------------------
def main():
    # self-check: the Hankel route reproduces the closed-form 5D Cauchy radial law
    tb = fR_voigt(1.0, 0.0, Rmax=5, dR=0.5)
    print([(round(t, 6), round(fC(i * 0.5), 6)) for i, t in enumerate(tb[1])])
    K = lor(0.005)  # 10 kHz FWHM Lorentz (MHz)
    cases = [(1.0, 0.0), (1.0, 0.5), (1.0, 1.0), (1.0, 2.0), (1.0, 4.0), (0.0, 1.0)]
    for gam, sig in cases:
        tab = table(radial_law(gam, sig), h=0.004, X=25.0)
        s = solve(tab, K)
        Ks = lambda x: s * K(s * x)
        c, pk, vp, C = contrast(Ks, tab)
        print('gam=%.1f sig=%.1f : scale=%.3f MHz contrast=%.3f peaks +-%.3f MHz' % (gam, sig, s, C, vp * s))
        sys.stdout.flush()


if __name__ == "__main__":
    main()
