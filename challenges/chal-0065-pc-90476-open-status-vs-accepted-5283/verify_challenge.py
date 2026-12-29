#!/usr/bin/env python3
"""Certified check behind the challenge to PC-90476 (Python 3 standard library only).

Run:  python3 -I -B verify_challenge.py

The card asks: is E(X) >= E(U) for every n >= 2, 1 <= k <= n-1, 0 < d <= 1 and every
multiset X?  It says "We do not have the bound up to d=1".  Accepted result #5283 proves the
inequality on the whole range.  Its written proof reduces the question to scalar inequalities.
This program certifies those scalar inequalities again.  It shares no code with #5283.

All numbers are intervals with integer endpoints in units of 2^-P.  Every rounding goes outward.
Floats only choose trial points.  No float enters a certified bound.

What the program does NOT do: it does not check the written reduction (sections 2-6 of the
proof in #5283).  That part is a proof for a reader.
"""
import math
import sys
import time
from fractions import Fraction as Fr

P = 96
ONE = 1 << P
DEN = 5 << 40                      # times t, s are integers in units of 1/DEN


class I:
    """Closed interval [lo, hi] / 2^P."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi

    def __add__(self, o):
        return I(self.lo + o.lo, self.hi + o.hi)

    def __sub__(self, o):
        return I(self.lo - o.hi, self.hi - o.lo)

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __mul__(self, o):
        a, b, c, d = self.lo, self.hi, o.lo, o.hi
        if a >= 0 and c >= 0:
            return I((a * c) >> P, -((-b * d) >> P))
        q = (a * c, a * d, b * c, b * d)
        return I(min(q) >> P, -((-max(q)) >> P))

    def __truediv__(self, o):
        assert o.lo > 0
        return self * I((ONE << P) // o.hi, -((-ONE << P) // o.lo))

    def hull(self, o):
        return I(min(self.lo, o.lo), max(self.hi, o.hi))


def q(x, y=1):
    """Exact rational x/y as an interval."""
    f = Fr(x) / y
    n = f.numerator << P
    return I(n // f.denominator, -((-n) // f.denominator))


ZERO, UNIT = q(0), q(1)


def dec(v, nd=7):
    """Decimal text of an endpoint.  For display only."""
    return f"{v / ONE:.{nd}g}"


def _atan_inv(m):
    """Integer enclosure of atan(1/m) by the alternating series."""
    s, t, j = 0, ONE // m, 0
    while t:
        s += (-1) ** j * (t // (2 * j + 1))
        t //= m * m
        j += 1
    return I(s - 2 * j - 4, s + 2 * j + 4)


_p, _r = _atan_inv(5), _atan_inv(239)
PI = I(16 * _p.lo - 4 * _r.hi, 16 * _p.hi - 4 * _r.lo)
A = PI * q(1, 2)                   # the constant a = pi/2
A2 = A * A


def _taylor(y, first):
    """sin (first=1) or cos (first=0) for an interval 0 <= y < 1.  Alternating remainder."""
    y2, term, s, j = y * y, (y if first else UNIT), ZERO, first
    sign = 1
    while term.hi > 4:
        s = s + term if sign > 0 else s - term
        term = term * y2 * q(1, (j + 1) * (j + 2))
        sign, j = -sign, j + 2
    return I(s.lo - term.hi - 4, s.hi + term.hi + 4)


_sin = {}


def SIN(x):
    """sin(pi x / 2) for an integer x in units of 1/DEN or for a Fraction x."""
    v = _sin.get(x)
    if v is None:
        f = (Fr(x, DEN) if isinstance(x, int) else x) % 4
        sg = 1
        if f >= 2:
            f, sg = f - 2, -1
        if f > 1:
            f = 2 - f
        v = _taylor(A * q(f), 1) if f <= Fr(1, 2) else _taylor(A * q(1 - f), 0)
        v = I(max(v.lo, 0), min(v.hi, ONE))
        v = _sin[x] = v if sg > 0 else -v
    return v


def COS(x):
    return SIN(x + (DEN if isinstance(x, int) else 1))


def _exp_small(y):
    s = t = UNIT
    j = 1
    while t.hi > 4:                # 0 <= y <= 1/64: the terms fall by more than 64 each
        t = t * y * q(1, j)
        s = s + t
        j += 1
    return I(s.lo, s.hi + 8)


E64 = _exp_small(q(1, 64))


def EXPN(f):
    """exp(-f) for a Fraction f >= 0."""
    m = math.floor(f * 64)
    if m > 64 * 90:
        return I(0, 2)             # e^-90 < 2^-96 * 2
    base, acc = E64, _exp_small(q(f - Fr(m, 64)))
    while m:
        if m & 1:
            acc = acc * base
        base, m = base * base, m >> 1
    return UNIT / acc


# ------------------------------------------------------------------ functions h and phi
class H:
    """h(t) = sin(at) + cos(at) - 1 on [0,1]."""

    def __init__(self):
        self.half = self.val(DEN // 2)

    def val(self, t):
        return SIN(t) + COS(t) - UNIT

    def O(self, p, r):             # integral of h over [p, r]
        return (COS(p) - COS(r) + SIN(r) - SIN(p)) / A - q(r - p, DEN)

    def S(self, p, r, x):          # integral of h(t) sin(a(t + x))
        w, half = q(r - p, DEN), q(1, 2)
        ss = half * (COS(x) * w - (SIN(2 * r + x) - SIN(2 * p + x)) / PI)
        cs = half * (SIN(x) * w + (COS(2 * p + x) - COS(2 * r + x)) / PI)
        return ss + cs - (COS(p + x) - COS(r + x)) / A


class Phi:
    """phi_lam(t) = (cosh(lam/2) - cosh(lam(t-1/2))) / (lam sinh(lam/2)), lam > 0 rational.
    It is written with exp(-lam t) and exp(-lam (1-t)) only."""

    def __init__(self, lam):
        self.f, self.l, self.e = lam, q(lam), {}
        self.nu = self.l * self.l + A2
        ex = EXPN(lam)
        self.top = UNIT + ex
        self.N = UNIT / (self.l * (UNIT - ex))
        self.c1 = self.l * self.top / (UNIT - ex)          # lam coth(lam/2)
        self.half = self.val(DEN // 2)
        self.A1 = self.O(0, DEN)
        self.Ah = self.S(0, DEN, 0) + self.S(0, DEN, DEN) - self.A1
        self.Gc = q(2) * A * self.S(0, DEN, DEN)

    def E(self, t):                # exp(-lam t)
        v = self.e.get(t)
        if v is None:
            v = self.e[t] = EXPN(self.f * Fr(t, DEN))
        return v

    def val(self, t):
        return self.N * (self.top - self.E(t) - self.E(DEN - t))

    def O(self, p, r):
        w = self.E(p) - self.E(r) + self.E(DEN - r) - self.E(DEN - p)
        return self.N * (self.top * q(r - p, DEN) - w / self.l)

    def S(self, p, r, x):
        def prim(t):               # antiderivative of (e^{-lam t} + e^{-lam(1-t)}) sin(a(t+x)), times nu
            sn, cs = SIN(t + x), COS(t + x)
            return self.E(DEN - t) * (self.l * sn - A * cs) - self.E(t) * (self.l * sn + A * cs)
        flat = (COS(p + x) - COS(r + x)) / A
        return self.N * (self.top * flat - (prim(r) - prim(p)) / self.nu)


class Phi0:
    """The limit phi_0(t) = t(1-t).  Exact polynomial moments, only what the first cell needs."""

    def __init__(self):
        # int t(1-t) sin(at) = int t(1-t) cos(at) = 2/a^3 - 1/a^2 on [0,1]
        m = q(2) / (A * A * A) - UNIT / A2
        self.half, self.A1 = q(1, 4), q(1, 6)
        self.Ah = m + m - self.A1
        self.Gc = q(2) * A * m


hh = H()
h_A1 = hh.O(0, DEN)
h_Ah = hh.S(0, DEN, 0) + hh.S(0, DEN, DEN) - h_A1
h_Gc = q(2) * A * hh.S(0, DEN, DEN)
DELTA = DEN >> 30


def kern(s, t):                    # r(t) + r(s-t) - 1 = 1 - sin(at) - sin(a(s-t))
    return UNIT - SIN(t) - SIN(s - t)


_cut = {}


def cut(s):
    """Left end of the set in (s/2, s) where kern > 0 (trial point, certified to +-DELTA)."""
    if s not in _cut:
        if 3 * s <= 2 * DEN:
            _cut[s] = s // 2
        else:
            x = s / DEN
            t = x / 2 + math.acos(1 / (2 * math.sin(math.pi * x / 4))) * 2 / math.pi
            t = round(t * DEN)
            assert kern(s, t - DELTA).hi < 0 < kern(s, t + DELTA).lo
            _cut[s] = t
    return _cut[s]


def Dfun(f, s):
    """D_s[f] = 4 int_s^1 r W + 4 int_cut^s kern W,   W(t) = f(min(t, 1/2)).
    With the approximate cut this is a lower bound of D_s[f] for f >= 0, and it misses at most 8*DELTA."""
    mid, m = DEN // 2, cut(s)

    def piece(p, r, second):
        tot = ZERO
        for lo, hi, flat in ((p, min(r, mid), False), (max(p, mid), r, True)):
            if hi <= lo:
                continue
            if flat:
                v = q(hi - lo, DEN) - (COS(lo) - COS(hi)) / A
                if second:
                    v = v - (COS(lo - s + 2 * DEN) - COS(hi - s + 2 * DEN)) / A
                tot = tot + f.half * v
            else:
                v = f.O(lo, hi) - f.S(lo, hi, 0)
                if second:
                    v = v - f.S(lo, hi, 2 * DEN - s)
                tot = tot + v
        return tot
    return q(4) * (piece(s, DEN, False) + piece(m, s, True))


_phi, _dh, _dp = {}, {}, {}


def phi(l):
    if l not in _phi:
        _phi[l] = Phi(l) if l > 0 else Phi0()
    return _phi[l]


def Dh(s):
    if s not in _dh:
        _dh[s] = Dfun(hh, s) + q(8 * DELTA, DEN)
    return _dh[s]


def Dphi(l, s):
    if (l, s) not in _dp:
        _dp[l, s] = Dfun(phi(l), s)
    return _dp[l, s]


def theta_low(l0, l1):
    """Lower bound of theta_inf(lam) = (a lam + a^2)/(lam + lam coth(lam/2)) on [l0, l1]."""
    return I((((A * q(l0) + A2) / (q(l1) + phi(l1).c1))).lo, 0).lo


_sp = {}


def slope(f, s):
    """-d/ds D_s[f] for even s <= 2/3:  2 (1 - 2 sin(as/2)) f(s/2) + 4a int_{s/2}^s cos(a(s-t)) W dt."""
    mid, v = DEN // 2, q(2) * (UNIT - q(2) * SIN(s // 2)) * f.val(s // 2)
    v = v + q(4) * A * f.S(s // 2, min(s, mid), DEN - s)
    return v + q(4) * f.half * SIN(s - mid) if s > mid else v


def slope_h(s):
    if s not in _sp:
        _sp[s] = slope(hh, s)
    return _sp[s]


def slope_phi(l0, l1, s):
    """Range of the same functional of phi_lam over lam in [l0, l1] (its kernel is >= 0)."""
    for l in (l0, l1):
        if l and (l, s) not in _sp:
            _sp[l, s] = slope(phi(l), s)
    lo = _sp[l1, s]
    if l0:
        return I(lo.lo, _sp[l0, s].hi)
    ex = EXPN(l1)                                  # phi_0 <= phi_lam sinh(lam/2)/(lam/2)
    return I(lo.lo, (lo * (UNIT - ex) / (q(l1) * EXPN(l1 / 2))).hi)


def short_cell(l0, l1, s0, s1):
    """Lower bound of nu (K - alpha s - D(s)) for lam in [l0,l1], theta in [theta_inf, a], s in [s0,s1].

    theta: the convex term (a-theta)^2 is replaced by its tangent at theta = a - dl, which lies below it.
    Then, for fixed (lam, s), the expression is a quadratic in theta with leading coefficient <= 0, so
    its minimum is at the ends of the theta range.
    s <= 2/3: at both ends -D_s is convex in s, because the s-derivative of slope() is
    (1 - 2 sin(as/2)) W'(s/2) + 4a int_0^{s/2} cos(au) W'(s-u) du >= 0.  So a tangent in s is a lower bound.
    s >= 2/3: D_s is nonincreasing in s, so D at the left end is used."""
    f0, f1 = phi(l0), phi(l1)      # f0 >= phi_lam >= f1 pointwise
    c0 = f0.c1 if l0 else q(2)
    c1 = I(c0.lo, f1.c1.hi)
    nu = I(q(l0 * l0).lo + A2.lo, q(l1 * l1).hi + A2.hi)
    convex = 3 * s1 <= 2 * DEN
    sc = (s0 + s1) // 4 * 2 if convex else s0
    w = q(DEN - sc, DEN) if convex else I(q(DEN - s1, DEN).lo, q(DEN - s0, DEN).hi)
    worst, loss, tl = None, 1.2 * (s1 - s0) / DEN, theta_low(l0, l1)
    dl = (A.lo - tl) // 16
    dl = I(dl, dl)
    for th in (A, I(tl, tl)):
        sq = -(dl * dl) if th is A else dl * (q(2) * (A - th) - dl)
        g = h_Gc - th * I(f1.Gc.lo, f0.Gc.hi)
        area = h_A1 - th * I(f1.A1.lo, f0.A1.hi)
        val = (sq * w / nu).lo + (w * g).lo - h_Ah.hi + (th * f1.Ah).lo
        val += ((th * c1 - A2) * area / nu).lo - Dh(sc).hi + (th * Dphi(l1, sc)).lo
        if convex:
            sl = slope_h(sc) - th * slope_phi(l0, l1, sc) - g - sq / nu
            hw = q(max(s1 - sc, sc - s0), DEN)
            drop = (I(0, max(-sl.lo, sl.hi)) * hw).hi
            val, loss = val - drop, (drop / ONE if worst is None else max(loss, drop / ONE))
        worst = val if worst is None else min(worst, val)
    return worst, loss


def certify_short(target=0):
    """Claim 3: nu (K - alpha s - D(s)) > target for all lam > 0, 0 < d <= 1, 0 <= s <= 4/5."""
    s_top, s_mid, low, cells = 4 * DEN // 5, 2 * DEN // 3 // 2 * 2, None, 0
    edges = [Fr(0)] + [Fr(1, 4) * 2 ** j for j in range(15)]        # 0, 1/4, ..., 4096
    stack = [(edges[i], edges[i + 1], s0, s1) for i in range(len(edges) - 1)
             for s0, s1 in ((0, s_mid), (s_mid, s_top))]
    while stack:
        l0, l1, s0, s1 = stack.pop()
        v, loss_s = short_cell(l0, l1, s0, s1)
        cells += 1
        if v > target:
            low = v if low is None else min(low, v)
            continue
        assert cells < 60000, "no certificate"
        f0, f1 = phi(l0), phi(l1)                                    # split the direction that costs more
        loss_l = (f0.Gc.hi - f1.Gc.lo + f0.Ah.hi - f1.Ah.lo) / ONE
        if loss_l > loss_s:
            lm = (l0 + l1) / 2
            stack += [(l0, lm, s0, s1), (lm, l1, s0, s1)]
        else:
            sm = (s0 + s1) // 4 * 2
            stack += [(l0, l1, s0, sm), (l0, l1, sm, s1)]
    # lam >= 4096: C int v >= 0 and theta (Ah + D)[phi] >= 0 are dropped, theta <= a
    f, ncell = phi(edges[-1]), 2048
    for j in range(ncell):
        s0, s1 = s_top * j // ncell // 2 * 2, s_top * (j + 1) // ncell // 2 * 2 + 2
        v = (q(DEN - s1, DEN) * (h_Gc - A * f.Gc)).lo - h_Ah.hi - Dh(s0).hi
        assert v > target, "no certificate at large lam"
        low, cells = min(low, v), cells + 1
    return low, cells


X3 = 3 * DEN // 10
KAPPA = q(4552, 10000)


def Rf(f):
    """2a [ sin(0.3a) f(0.3) - a int_0^0.3 cos(at) f ], split as (positive part, negative part)."""
    return q(2) * A * SIN(X3) * f.val(X3), q(2) * A2 * f.S(0, X3, DEN)


class _Phi0v(Phi0):
    def val(self, t):
        x = Fr(t, DEN)
        return q(x * (1 - x))

    def S(self, p, r, x):          # only int_0^0.3 t(1-t) cos(at) dt is used
        assert (p, r, x) == (0, X3, DEN)
        t = q(3, 10)
        g, g1 = q(21, 100), q(4, 10)              # g = t - t^2, g' = 1 - 2t, g'' = -2
        up = g * SIN(X3) / A + g1 * COS(X3) / A2 + q(2) * SIN(X3) / (A2 * A)
        assert t.lo > 0
        return up - UNIT / A2


def certify_kappa(kappa=KAPPA):
    """Claim 4: R > kappa M for all lam > 0 and all theta in [theta_inf, a].  Linear in theta."""
    hp, hn = Rf(hh)
    base = hp - hn - kappa * hh.half
    low, cells = None, 0
    edges = [Fr(0)] + [Fr(1, 4) * 2 ** j for j in range(12)]
    stack = [(edges[i], edges[i + 1]) for i in range(len(edges) - 1)]
    while stack:
        l0, l1 = stack.pop()
        f0, f1 = (phi(l0) if l0 else _Phi0v()), phi(l1)
        up = Rf(f0)[0].hi - Rf(f1)[1].lo - (kappa * f1.half).lo      # upper bound of R[phi]-kappa phi(1/2)
        v = min((base - th * I(up, up)).lo for th in (A, I(theta_low(l0, l1), theta_low(l0, l1))))
        cells += 1
        if v > 0:
            low = v if low is None else min(low, v)
        else:
            assert cells < 20000, "no certificate"
            lm = (l0 + l1) / 2
            stack += [(l0, lm), (lm, l1)]
    v = (base - A * Rf(phi(edges[-1]))[0]).lo                         # lam >= 512
    assert v > 0
    return min(low, v), cells + 1


def certify_constants():
    """The constant in (5.2) at x = 1/5 is below 0.4552, and the two bounds of Claim 5."""
    x, eta = q(1, 5), SIN(Fr(1, 10)) + SIN(Fr(7, 10)) - UNIT
    y = A2 * x * x * q(1, 2)
    c52 = q(2) * (A2 * x * q(1, 3) + q(1, 40) * A2 * A2 * x * x / (y + eta))
    trig = A * (SIN(X3) + COS(X3)) - q(2)
    low = None
    for j in range(40):                                              # p in [0.4, 0.5]
        p0, p1 = Fr(4, 10) + Fr(j, 400), Fr(4, 10) + Fr(j + 1, 400)
        v = (q(4) * SIN(2 * p0 - Fr(3, 10)) - q(3) * SIN(p1) - SIN(1 - p0)).lo
        low = v if low is None else min(low, v)
    return c52, trig, low


# ------------------------------------------------------------------ direct energies
def energy(n, k, d, X, M):
    """Enclosure of E(X) = sum_{m>=1} |a_m|^2 / m.  Terms m <= M by closed form; the tail is at most
    n^4 / (16 pi^2 d^2 M^4), because |ghat| <= 4c/w^2 (variation of g') and |sum_j| <= n."""
    d, X, tot = Fr(d), [Fr(x) for x in X], ZERO
    assert len(X) == n and 0 < d <= min(k, n - k)
    mult = {}
    for x in X:
        mult[x % n] = mult.get(x % n, 0) + 1
    grid = sorted(mult.items()) == [(Fr(j), 1) for j in range(n)]
    c = PI / q(2 * d)
    for m in range(1, M + 1):
        if grid and m % n:
            continue                                                 # geometric sum is exactly zero
        w, u = PI * q(2 * m, n), Fr(4 * m, n)                        # w t = (pi/2)(u t)
        # rho = int_0^d c cos(ct) e^{-iwt} dt = c (c e^{-iwd} + i w)/(c^2 - w^2)
        if 4 * d * m == n:                                           # w = c, removable
            re, im = PI * q(1, 4), -q(1, 2)
        else:
            pos = 4 * d * m < n
            den = c * c - w * w if pos else w * w - c * c
            re, im = c * c * COS(u * d) / den, c * (w - c * SIN(u * d)) / den
            if not pos:
                re, im = -re, -im
        z = u * (k + d) / 2
        im2 = SIN(z) * re + COS(z) * im                              # ghat = (2/w) Im(e^{iw(k+d)/2} rho)
        g = q(2) * im2 / w
        cs = sn = ZERO
        for x, mu in mult.items():
            cs, sn = cs + q(mu) * COS(u * x), sn + q(mu) * SIN(u * x)
        tot = tot + g * g * (cs * cs + sn * sn) * q(1, m)
    tot = tot * q(1, n * n)
    tail = q(Fr(n) ** 4 / (16 * d * d * Fr(M) ** 4)) / (PI * PI)
    return I(max(tot.lo, 0), tot.hi + tail.hi)


CHECKS = 0


def ok(cond, text):
    global CHECKS
    if not cond:
        print("FAIL:", text)
        print("RESULT: NOT CONFIRMED")
        sys.exit(1)
    CHECKS += 1
    print("  [ok]", text)


def main():
    print("PC-90476: the card's open question against accepted result #5283\n")

    print("1. What the listed results cover, on the card's own range 0 < d <= 1")
    card = (Fr(0), Fr(1))
    r4277, r5283 = (Fr(0), Fr(1, 25)), (Fr(0), Fr(1))
    ok(r4277[1] < card[1], "#4277 alone (d <= 1/25) leaves 1/25 < d <= 1 open")
    ok(r5283[0] <= card[0] and card[1] <= r5283[1], "#5283 (0 < d <= 1, all n, k, X) leaves nothing open")

    print("\n2. The scalar inequalities behind #5283, certified again over their whole range")
    ok(PI.lo < PI.hi < PI.lo + 2000, f"pi enclosed, width {PI.hi - PI.lo} units of 2^-{P}")
    c52, trig, c5 = certify_constants()
    ok(c52.hi < KAPPA.lo, f"near-unit pairs: constant (5.2) <= {dec(c52.hi)} < 0.4552")
    ok(trig.lo > 0 and c5 > 0, f"Claim 5: both bounds positive, at least {dec(trig.lo, 4)} and {dec(c5, 4)}")
    v, n4 = certify_kappa()
    ok(v > 0, f"Claim 4: R > 0.4552 M for every rate and every 0 < d <= 1 ({n4} cells)")
    v, n3 = certify_short()
    ok(v > 0, f"Claim 3: short pairs pay for themselves for every rate, 0 < d <= 1, 0 <= s <= 4/5 ({n3} cells)")

    print("\n3. Direct energy enclosures with the full tail, at widths the card calls unresolved")
    cases = [
        (2, 1, "1", ["0", "9/10"]), (3, 1, "1", ["0", "11/10", "2"]), (3, 2, "3/4", ["0", "0", "3/2"]),
        (4, 2, "1", ["0", "1/2", "2", "5/2"]), (4, 1, "9/10", ["0", "1", "2", "14/5"]),
        (5, 2, "1", ["0", "1", "21/10", "3", "4"]), (5, 3, "1/2", ["0", "4/5", "2", "3", "21/5"]),
        (6, 3, "1", ["1/10", "9/10", "21/10", "29/10", "41/10", "49/10"]),
        (9, 4, "1", ["1/10", "51/50", "191/100", "59/20", "102/25", "127/25", "119/20", "691/100", "401/50"]),
    ]
    for n, k, d, X in cases:
        e, u = energy(n, k, Fr(d), X, 60 * n), energy(n, k, Fr(d), range(n), 60 * n)
        ok(e.lo > u.hi, f"n={n} k={k} d={d}: E(X)/E(U) >= {dec((I(e.lo, e.lo) / I(u.hi, u.hi)).lo, 5)} > 1")

    print("\n4. Negative controls (a false statement must be rejected)")
    for n, k, d, X in [(9, 4, "7/4", [Fr(x, 100) for x in (10, 102, 191, 295, 408, 508, 595, 691, 802)]),
                       (6, 3, "11/5", [Fr(x, 10) for x in (1, 9, 21, 29, 41, 49)])]:
        e, u = energy(n, k, Fr(d), X, 60 * n), energy(n, k, Fr(d), range(n), 60 * n)
        ok(e.hi < u.lo, f"d={d} > 1, outside the card: the comparison fails, E(X)-E(U) <= {dec(e.hi - u.lo, 4)}")
    f, s = phi(Fr(1, 64)), 2 * DEN // 5
    area = h_A1 - A * f.A1
    up = (q(DEN - s, DEN) * (h_Gc - A * f.Gc) - h_Ah + A * f.Ah + (A * f.c1 - A2) * area / f.nu
          - (Dh(s) - q(8 * DELTA, DEN)) + A * (Dphi(Fr(1, 64), s) + q(8 * DELTA, DEN))).hi
    ok(0 < up < q(1, 500).lo, f"Claim 3 with margin 0.002 is false: value <= {dec(up, 5)} at rate 1/64, d=1, s=2/5")
    f = phi(Fr(4096))
    hp, hn = Rf(hh)
    fp, fn = Rf(f)
    val = hp - hn - A * (fp - fn) - q(53, 100) * (hh.half - A * f.half)
    ok(val.hi < 0, "Claim 4 with 0.53 in place of 0.4552 is false at rate 4096")
    bad = None
    try:
        certify_kappa(q(53, 100))
    except AssertionError:
        bad = True
    ok(bad, "the certifier itself rejects the corrupted constant 0.53")

    print(f"\n{CHECKS} checks passed.")
    print("Every inequality that #5283 needs holds on all of 0 < d <= 1.")
    print("Together with the written reduction in #5283, the card's question is answered: yes.")
    print("The page text 'Open: no solution is known' is out of date.")
    print("RESULT: CHALLENGE CONFIRMED")


if __name__ == "__main__":
    t0 = time.time()
    main()
    print(f"time {time.time() - t0:.1f} s", file=sys.stderr)
