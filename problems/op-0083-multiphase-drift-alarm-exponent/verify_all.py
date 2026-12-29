#!/usr/bin/env python3
"""Exact checks for proof.md (OP-0083, partial result).   python3 -I -B verify_all.py
Standard library only. All comparisons use Fractions or rational intervals with outward rounding.
A failed check raises Reject and the exit code is non-zero. Floats are used only for printing."""
import math
import random
import sys
from fractions import Fraction as Fr

if not __debug__:
    raise SystemExit("run without -O")


class Reject(Exception):
    pass


def need(ok, msg):
    if not ok:
        raise Reject(msg)


# ---------- rational intervals, endpoints rounded outward to multiples of 2^-BITS ----------
BITS = 110
ONE = 1 << BITS


class I:
    def __init__(s, lo, hi=None):
        hi = lo if hi is None else hi
        s.lo = Fr(math.floor(Fr(lo) * ONE), ONE)
        s.hi = Fr(math.ceil(Fr(hi) * ONE), ONE)

    def __add__(s, o):
        o = iv(o)
        return I(s.lo + o.lo, s.hi + o.hi)

    def __neg__(s):
        return I(-s.hi, -s.lo)

    def __sub__(s, o):
        return s + (-iv(o))

    def __rsub__(s, o):
        return iv(o) - s

    def __mul__(s, o):
        o = iv(o)
        p = [s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi]
        return I(min(p), max(p))

    def inv(s):
        need(s.lo > 0 or s.hi < 0, "interval division by zero")
        return I(1 / s.hi, 1 / s.lo)

    def __truediv__(s, o):
        return s * iv(o).inv()

    __radd__, __rmul__ = __add__, __mul__


def iv(x):
    return x if isinstance(x, I) else I(x)


def atan_inv(n, terms=90):
    """enclosure of arctan(1/n), alternating series"""
    t = sum(Fr((-1) ** k, (2 * k + 1) * n ** (2 * k + 1)) for k in range(terms))
    e = Fr(1, (2 * terms + 1) * n ** (2 * terms + 1))
    return I(t - e, t + e)


PI = atan_inv(5) * 16 - atan_inv(239) * 4


def sincos_pt(x):
    """enclosures of sin, cos at a rational point, |x| <= 4 (Taylor with remainder)"""
    need(abs(x) <= 4, "argument too large")
    x = Fr(x)
    r = [I(0), I(0)]
    t = I(1)
    for k in range(48):
        r[k % 2] = r[k % 2] + (t if (k // 2) % 2 == 0 else -t)
        t = t * x / (k + 1)
    e = max(abs(t.lo), abs(t.hi)) * 2
    return r[1] + I(-e, e), r[0] + I(-e, e)


def sincos(x):
    """x a thin interval: Lipschitz enclosure"""
    m, w = (x.lo + x.hi) / 2, (x.hi - x.lo) / 2
    s, c = sincos_pt(m)
    return s + I(-w, w), c + I(-w, w)


def tan_pt(x):
    s, c = sincos_pt(x)
    return s / c


# ---------- L_d and its minimiser ----------
def minimiser(d):
    """thin enclosure of u in (0, pi/2d) with d sin^2 u = cos^2(du). The left side increases, the right side decreases."""
    lo, hi = Fr(0), PI.lo / (2 * d)
    for _ in range(80):
        m = Fr(math.floor((lo + hi) / 2 * ONE), ONE)
        s, c = sincos_pt(m)[0], sincos_pt(d * m)[1]
        f = s * s * d - c * c
        if f.hi < 0:
            lo = m
        elif f.lo > 0:
            hi = m
        else:
            break
    return I(lo, hi)


def L_value(d, u=None):
    u = u or minimiser(d)
    s, c = sincos(u)
    S, C = sincos(u * d)
    return S / C + c / s


def L_at_least(d, bound, n=4000):
    """prove tan(du)+cot(u) >= bound on (0, pi/2d): on [a,b] it is >= tan(da)+cot(b)"""
    end = PI.hi / (2 * d)
    stack = [(end * k / 16, end * (k + 1) / 16) for k in range(16)]
    steps = 0
    while stack:
        a, b = stack.pop()
        steps += 1
        need(steps < n, "L_d bound not proved")
        s, c = sincos_pt(b)
        lower = (c / s).lo
        if d * a < PI.lo / 2:
            s, c = sincos_pt(d * a)
            if c.lo > 0:
                lower += (s / c).lo
        else:
            continue
        if lower < bound:
            m = (a + b) / 2
            sm, cm = sincos_pt(m)
            sd, cd = sincos_pt(d * m)
            if cd.lo > 0:
                need((sd / cd + cm / sm).hi >= bound, "certified point below the claimed bound")
            stack += [(a, m), (m, b)]


# ---------- Theorem A: dual certificate ----------
class Cert:
    def __init__(s, d, scale=Fr(1)):
        s.d, s.u = d, minimiser(d)
        si, co = sincos(s.u)
        s.s2, s.L = si * si, L_value(d, s.u)
        s.A = co / si / (s.L * d) * scale

    def mu(s, tau):
        """mu(tau), tau a thin interval"""
        out = []
        for i in range(s.d):
            q = sincos(tau - PI * Fr(i, s.d))[0]
            q = q * q
            out.append(s.A * q / (q - s.s2))
        return out


def algebra(sign=1):
    """identities (A5) and (A6) of proof.md on a rational grid larger than their degrees"""
    vals = [Fr(1, 3), Fr(1, 2), Fr(1), Fr(3, 2), Fr(5, 2)]
    for X in vals:
        for Y in vals:
            for X0 in vals:
                for Y0 in vals:
                    s2, C2 = 1 / (1 + Y0 * Y0), 1 / (1 + X0 * X0)
                    S2 = 1 - C2
                    K = C2 / s2 * X0 / Y0                       # d tan u tan du with d = C2/s2
                    sn, cd = 1 / (1 + Y * Y), 1 / (1 + X * X)
                    G = sn * ((1 - cd) - S2) - K * cd * (sn - s2)
                    r = X0 / Y0
                    need(G == sn * cd * C2 * (X * X + r * Y * Y - X0 * X0 - sign * X0 * Y0), "identity (A5)")
                    need((X * X + r * Y * Y) * (1 + 1 / r) - (X + Y) ** 2 == (X - r * Y) ** 2 / r, "identity (A6)")


def shift_identity(d):
    """sum_i 1/(sin^2(th-i pi/d) - sin^2 v) = d sin(2dv)/(sin 2v (sin^2 d th - sin^2 d v)), at sample points, intervals"""
    for th, v in ((Fr(1, 7) / d, Fr(1, 2) / d), (Fr(4, 3) / d, Fr(2, 3) / d), (Fr(1, 9) / d, Fr(6, 5) / d)):
        lhs = I(0)
        sv = sincos_pt(v)[0]
        for i in range(d):
            q = sincos(iv(th) - PI * Fr(i, d))[0]
            lhs = lhs + (q * q - sv * sv).inv()
        a, b = sincos_pt(d * th)[0], sincos_pt(d * v)[0]
        rhs = sincos_pt(2 * d * v)[0] * d / (sincos_pt(2 * v)[0] * (a * a - b * b))
        diff = lhs - rhs
        need(diff.lo <= 0 <= diff.hi and diff.hi - diff.lo < Fr(1, 10 ** 15), "shift identity")


def certificate(d, scale=Fr(1), pts=60):
    """(A1)-(A3) at sample points of every kind; returns the implied lower bound 1/L_d on C"""
    c = Cert(d, scale)
    tol = Fr(1, 10 ** 15)
    end = PI / (2 * d)
    m = c.mu(end)                                              # switching pole
    tot = sum(m[1:], m[0])
    need(all(q.lo > 0 for q in m) and tot.hi <= 1 + tol, "sum of mu at a switching pole exceeds 1")
    for k in range(-pts, pts + 1):                             # inside the two intervals of arm 0
        th = end * Fr(2 * k + (1 if k < pts else 0), 2 * pts + 1)
        if abs(k) <= pts:
            qs = []
            for i in range(1, d):
                q = sincos(th - PI * Fr(i, d))[0]
                q = q * q
                qs.append(c.A * q / (q - c.s2))
            need(all(q.lo > 0 for q in qs), "mu_j <= 0 for another arm")
            need(sum(qs[1:], qs[0]).hi <= 1 + tol, "sum of mu over the other arms exceeds 1")
    lam = c.A * c.s2 / sincos(c.u * 2)[0]
    return lam * (2 * d)


def admissible_pole_test(d, trials, rng, cheat=False):
    """a.mu(tau) <= max(0, max a) for random poles allowed (or, with cheat, forbidden) by the pattern"""
    c = Cert(d)
    for _ in range(trials):
        i = rng.randrange(d)
        kind = rng.randrange(3)
        a = [Fr(rng.randint(-20, 20), 7) for _ in range(d)]
        if cheat:
            tau = PI * Fr(i, d) + c.u * Fr(9, 10)
            a = [Fr(0)] * d
            a[i] = Fr(-1)
        elif kind == 0:                                        # inside an interval of arm i
            a[i] = Fr(0)
            tau = PI * Fr(i, d) + PI / (2 * d) * Fr(rng.randint(-99, 99), 100)
        elif kind == 1:                                        # at i pi/d
            a[i] = -abs(a[i])
            tau = PI * Fr(i, d)
        else:                                                  # at (i+1/2) pi/d
            a[i], a[(i + 1) % d] = abs(a[i]), abs(a[(i + 1) % d])
            tau = PI * Fr(2 * i + 1, 2 * d)
        val = I(0)
        for j in range(d):
            if a[j] != 0:
                q = sincos(tau - PI * Fr(j, d))[0]
                q = q * q
                val = val + c.A * q / (q - c.s2) * a[j]
        need(val.hi <= max(Fr(0), max(a)) + Fr(1, 10 ** 12), "pole gains more than it costs")


# ---------- known d = 3 bounds, re-derived ----------
def ellipsoid(d, q, beta, claim):
    v = 1 + (d - 1) * beta
    need(q > 0 and beta < 1 and v > 0 and 1 + (d - 2) * beta > 0, "not positive definite")
    need(d * q <= 1 and d * q * q * v <= (1 - d * q) ** 2, "ellipsoid leaves the simplex")
    need(4 * q * q * (1 - beta) * v / (1 + (d - 2) * beta) >= claim ** 2, "claimed rate too large")
    need(q <= Fr(1, d), "centre coordinate exceeds 1/d")      # Theorem B, step 1


# ---------- Theorem C: exact block test ----------
def block_test(n, a, eps):
    """silent iff #alarms <= 2an. Exact tails for i.i.d. blocks with P(alarm|0)=a, P(silent|drift)=eps."""
    kmax = math.floor(2 * a * n)
    p0 = sum(math.comb(n, k) * a ** k * (1 - a) ** (n - k) for k in range(kmax + 1))
    miss = sum(math.comb(n, k) * (1 - eps) ** k * eps ** (n - k) for k in range(kmax + 1))
    return p0, miss, n - kmax


def block_check(n, a, eps, power=None):
    p0, miss, k = block_test(n, a, eps)
    need(p0 >= 1 - a, "silence probability too small")
    need(miss <= 2 ** n * eps ** (power or k), "miss bound violated")
    need(k >= (1 - 2 * a) * n, "exponent")


def run(name, f):
    f()
    print("   PASS", name)


def main():
    rng = random.Random(83)
    fl = lambda x, n=6: f"{float(x):.{n}f}"
    print("0. Interval arithmetic")
    need(PI.hi - PI.lo < Fr(1, 10 ** 25) and PI.lo > Fr(314159265358979, 10 ** 14) and PI.hi < Fr(314159265358980, 10 ** 14), "pi")
    s, c = sincos_pt(Fr(7, 5))
    one = s * s + c * c
    need(one.lo <= 1 <= one.hi and one.hi - one.lo < Fr(1, 10 ** 25), "sin^2+cos^2")
    print("   PASS pi and sin^2+cos^2 enclosed to 1e-25")

    print("1. Theorem A (the regular curve is optimal for its covering pattern)")
    run("identities (A5), (A6) on a 5^4 rational grid", algebra)
    for d in (2, 3, 4, 5, 10):
        shift_identity(d)
    print("   PASS shift identity (A2) for d = 2,3,4,5,10")
    for d in (2, 3, 4, 5, 10, 15):
        lb = certificate(d, pts=60 if d < 10 else 15)
        L = L_value(d)
        diff = lb * L - 1
        need(diff.lo <= 0 <= diff.hi and diff.hi - diff.lo < Fr(1, 10 ** 12), "certificate value is not 1/L_d")
        print(f"   PASS d = {d:2d}: mu feasible at all sample points, 2C >= 2/L_d = {fl(2 / float(L.lo))}")
    for d in (2, 3, 5):
        admissible_pole_test(d, 300, rng)
    print("   PASS 900 random admissible poles: a.mu(tau) <= max(0, max a)")

    print("2. Bounds for d = 3 (known, re-derived)")
    run("kappa_3 >= 0.4377 (ellipsoid)", lambda: ellipsoid(3, Fr(2268504, 10 ** 7), Fr(-1695, 10 ** 4), Fr(4377, 10 ** 4)))
    run("kappa_3 <= 0.4502 (regular curve, L_3 >= 2/0.4502)", lambda: L_at_least(3, 2 / Fr(4502, 10 ** 4)))

    print("3. Theorem B (centrally symmetric strategies have rate <= 2/d)")
    need(L_value(15).hi < 15, "L_15 < 15")
    run("L_15 < 15", lambda: None)
    t = tan_pt(Fr(13, 10))
    need(t.hi + Fr(16 * 10, 13) < 16 and Fr(10, 13) < 1, "uniform bound")
    run("L_d <= tan(1.3) + d/1.3 < d for every d >= 16", lambda: None)
    for d in range(1, 15):
        L_at_least(d, Fr(d))
    print("   PASS L_d >= d for d = 1..14, so d = 15 is the first case")
    n = 1000
    ellipsoid(n * n, Fr(1, n * n + n), Fr(0), Fr(2, n * n + n))
    need(Fr(2 * n * n, n * n + n) > Fr(1998, 1000), "asymptotic")
    run("beta = 0 ellipsoid: d*kappa_d > 1.998 at d = 10^6, so the constant 2 is sharp", lambda: None)

    print("4. Theorem C (limit for vanishing false-alarm level): exact block tests")
    for n, a, e in ((100, Fr(1, 10), Fr(1, 50)), (400, Fr(1, 20), Fr(1, 1000)), (30, Fr(1, 5), Fr(1, 9))):
        block_check(n, a, e)
        print(f"   PASS n = {n}, a = {a}, eps = {e}")

    print("5. Theorem D (sub-additivity of 1/kappa)")
    k1, k2 = Fr(1), Fr(6005, 10 ** 4)
    need((k1 * k2 / (k1 + k2)) < Fr(4377, 10 ** 4), "splitting is not better than the ellipsoid here")
    print(f"   PASS splitting 3 = 1 + 2 gives {fl(k1 * k2 / (k1 + k2), 4)} < 0.4377 (consistent)")
    prev = Fr(0)
    for d in (1, 2, 3, 4, 5, 10, 15, 40):
        v = L_value(d).inv() * (2 * d) if d > 1 else I(1)
        need(v.lo > prev and v.hi < PI.lo, "d*2/L_d")
        prev = v.hi
    print("   PASS d*(2/L_d) increases along d = 1,2,3,4,5,10,15,40 and stays below pi")

    print("6. Negative controls (each must be rejected)")
    tests = [
        ("identity (A5) with a wrong sign", lambda: algebra(-1)),
        ("certificate scaled up by 0.1 percent (would prove C > 1/L_3)", lambda: certificate(3, Fr(1001, 1000))),
        ("forbidden pole: arm i crosses inside its own interval", lambda: admissible_pole_test(3, 1, rng, cheat=True)),
        ("claim kappa_3 >= 0.4378 from the ellipsoid", lambda: ellipsoid(3, Fr(2268504, 10 ** 7), Fr(-1695, 10 ** 4), Fr(4378, 10 ** 4))),
        ("ellipsoid that leaves the simplex", lambda: ellipsoid(3, Fr(23, 100), Fr(-1695, 10 ** 4), Fr(4377, 10 ** 4))),
        ("claim kappa_3 <= 0.4501 from the regular curve", lambda: L_at_least(3, 2 / Fr(4501, 10 ** 4))),
        ("claim L_15 >= 15", lambda: L_at_least(15, Fr(15))),
        ("claim L_14 < 14", lambda: need(L_value(14).lo < 14, "L_14 is at least 14")),
        ("block test with a too large exponent", lambda: block_check(100, Fr(1, 10), Fr(1, 50), power=100)),
        ("block test with too few blocks", lambda: block_check(3, Fr(1, 10), Fr(1, 50))),
    ]
    for name, t in tests:
        try:
            t()
        except Reject as e:
            print(f"   PASS rejected: {name} ({e})")
        else:
            raise SystemExit("negative control accepted: " + name)
    print("ALL CHECKS PASSED")
    print("STATUS: partial result. kappa_3 is NOT determined; 0.4377 <= kappa_3 <= 0.4502 is unchanged.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
