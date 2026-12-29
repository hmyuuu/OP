#!/usr/bin/env python3
"""Verifier for: can fewer than 25 identical pulses cancel every pulse error
through sixth order?  Python 3 standard library only, single thread.

Default run : checks every stated bound and example, and the negative controls.
--candidate FILE : checks a claimed answer (JSON, see sources.md section 6).

A pulse is [[a, b e^{i phi}], [-b* e^{-i phi}, a*]].  With b divided out, the
(1,1) entry of the N-pulse product is a polynomial in a and a*.  "Order r"
means: every coefficient of total degree <= r is zero.
"""
import argparse
import cmath
import json
import math
import random
import sys
from fractions import Fraction

if not __debug__:
    raise SystemExit("run without -O: the checks must stay active")

PASS = 0


def check(name, ok):
    global PASS
    if not ok:
        print("FAIL  " + name)
        raise SystemExit(1)
    PASS += 1
    print("ok %2d  %s" % (PASS, name))


# ------------------------------------------------------------------ exact rings
def poly_divmod(num, den):
    num = list(num)
    q = [0] * max(1, len(num) - len(den) + 1)
    for i in range(len(num) - len(den), -1, -1):
        c = Fraction(num[i + len(den) - 1]) / den[-1]
        q[i] = c
        if c:
            for j, d in enumerate(den):
                num[i + j] -= c * d
    return q, num[:len(den) - 1]


def cyclotomic(m):
    p = [-1] + [0] * (m - 1) + [1]
    for d in range(1, m):
        if m % d == 0:
            p, r = poly_divmod(p, cyclotomic(d))
            assert not any(r)
    while p[-1] == 0:
        p.pop()
    return [int(x) for x in p]


class Cyclo:
    """Q(zeta_M); a phase is an exponent of zeta_M."""

    def __init__(self, m):
        self.m, self.f = m, cyclotomic(m)
        self.n = len(self.f) - 1
        self.pw = []
        for e in range(m):
            _, r = poly_divmod([0] * e + [1] + [0] * self.n, self.f)
            self.pw.append([int(x) for x in r])
        self.zero = [0] * self.n
        self.one = self.pw[0]

    def add(self, x, y):
        return [a + b for a, b in zip(x, y)]

    def neg(self, x):
        return [-a for a in x]

    def mul(self, x, y):
        out = self.zero
        for i, a in enumerate(x):
            if a:
                for j, b in enumerate(y):
                    if b:
                        w = a * b
                        out = [o + w * t for o, t in zip(out, self.pw[(i + j) % self.m])]
        return out

    def phase(self, k):
        return self.pw[k % self.m], self.pw[-k % self.m]

    def is_zero(self, x):
        return not any(x)


class RealField:
    """Q[g]/(f) with i adjoined; elements are (re, im), each a list."""

    def __init__(self, f):
        self.f, self.n = [Fraction(x) for x in f], len(f) - 1
        self.zero = (self.red([0]), self.red([0]))
        self.one = (self.red([1]), self.red([0]))

    def red(self, p):
        p = [Fraction(x) for x in p] + [Fraction(0)] * self.n
        return poly_divmod(p, self.f)[1]

    def rmul(self, x, y):
        out = [Fraction(0)] * (2 * self.n)
        for i, a in enumerate(x):
            for j, b in enumerate(y):
                out[i + j] += a * b
        return self.red(out)

    def add(self, x, y):
        return tuple([a + b for a, b in zip(u, v)] for u, v in zip(x, y))

    def neg(self, x):
        return tuple([-a for a in u] for u in x)

    def mul(self, x, y):
        rr, ii = self.rmul(x[0], y[0]), self.rmul(x[1], y[1])
        ri, ir = self.rmul(x[0], y[1]), self.rmul(x[1], y[0])
        return ([a - b for a, b in zip(rr, ii)], [a + b for a, b in zip(ri, ir)])

    def is_zero(self, x):
        return not any(x[0]) and not any(x[1])


class Floats:
    zero, one = 0j, 1 + 0j
    add = staticmethod(lambda x, y: x + y)
    neg = staticmethod(lambda x: -x)
    mul = staticmethod(lambda x, y: x * y)


def expand(R, units, maxdeg):
    """Coefficients {(i, j): c} of a^i a*^j in U_11, for i + j <= maxdeg.
    units: list of pairs (e^{i phi_k}, e^{-i phi_k})."""
    r0, r1 = {(0, 0): R.one}, {}
    for z, zc in units:
        n0, n1 = {}, {}

        def put(d, key, v):
            if key[0] + key[1] <= maxdeg:
                d[key] = R.add(d[key], v) if key in d else v
        for (i, j), v in r0.items():
            put(n0, (i + 1, j), v)
            put(n1, (i, j), R.mul(v, z))
        for (i, j), v in r1.items():
            put(n0, (i, j), R.neg(R.mul(v, zc)))
            put(n1, (i, j + 1), v)
        r0, r1 = n0, n1
    return r0


def exact_order(R, units, cap):
    """Largest r <= cap such that all coefficients of degree <= r vanish; -1 if none."""
    co = expand(R, units, cap)
    bad = [i + j for (i, j), c in co.items() if not R.is_zero(c)]
    return (min(bad) - 1) if bad else cap


def cyc_order(nums, den, cap):
    """Phases nums[k]*pi/den."""
    R = Cyclo(2 * den)
    return exact_order(R, [R.phase(k) for k in nums], cap)


# --------------------------------------------------------------- published data
U5a = ([0, 5, 2, 5, 0], 6)
U5b = ([0, 11, 2, 11, 0], 6)
U13a = ([0, 9, 42, 11, 8, 37, 2, 37, 8, 11, 42, 9, 0], 24)
U13b = ([0, 33, 42, 35, 8, 13, 2, 13, 8, 35, 42, 33, 0], 24)
U25a = ([0, 5, 2, 5, 0, 11, 4, 1, 4, 11, 2, 7, 4, 7, 2, 11, 4, 1, 4, 11, 0, 5, 2, 5, 0], 6)
U25b = ([0, 11, 2, 11, 0, 5, 4, 7, 4, 5, 2, 1, 4, 1, 2, 5, 4, 7, 4, 5, 0, 11, 2, 11, 0], 6)

# Palindrome of 23 pulses, phases in units of pi (first 12 of 23).  Numerical only.
NEAR23 = [0.0, 0.5928319407071285, 1.7739933913094319, 1.6760462918464327,
          0.2732400099403094, 1.7862525930709126, 1.0566584778243850,
          0.2008515927564076, 0.9117809532613137, 0.9252786090646623,
          0.2685901782469955, 1.1116714397867327]


def float_units(phases_pi):
    return [(cmath.exp(1j * math.pi * p), cmath.exp(-1j * math.pi * p)) for p in phases_pi]


def residual(phases_pi, r):
    return sum(abs(c) ** 2 for c in expand(Floats, float_units(phases_pi), r).values())


# ----------------------------------------------------- polygon form, sources.md 2
def third_order_forms(p, q, add, mul, neg, conj, zero):
    """p: m+1 odd-position units, q: m even-position units, both summing to 0.
    Returns the four third-order coefficients up to a common sign."""
    m = len(q)
    P, Q = [zero], [zero]
    for x in p:
        P.append(add(P[-1], x))
    for x in q:
        Q.append(add(Q[-1], x))
    f1 = f2 = g1 = g2 = zero
    two = lambda x: add(x, x)
    for j in range(1, m + 1):
        qc = conj(q[j - 1])
        f1 = add(f1, mul(qc, mul(P[j], P[j])))
        g1 = add(g1, two(mul(mul(P[j], qc), Q[j - 1])))
        g2 = add(g2, mul(qc, mul(Q[j - 1], Q[j - 1])))
    for j in range(m + 1):
        pc = conj(p[j])
        if 1 <= j <= m - 1:
            f2 = add(f2, mul(pc, mul(Q[j], Q[j])))
        g1 = add(g1, add(mul(pc, mul(P[j], P[j])), two(P[j])))
        if j < m:
            g2 = add(g2, add(two(mul(mul(P[j], pc), Q[j])), two(Q[j])))
    return f1, f2, g1, g2


def closed_polygon(n, rng):
    while True:
        z = [cmath.exp(2j * math.pi * rng.random()) for _ in range(n - 2)]
        s = -sum(z)
        if 1e-3 < abs(s) < 2:
            h = math.sqrt(1 - abs(s) ** 2 / 4) * 1j * s / abs(s)
            return z + [s / 2 + h, s / 2 - h]


def phases_from_polygons(p, q):
    """Inverse of the map in sources.md section 2 (radians)."""
    n = len(p) + len(q)
    t = [cmath.phase(p[k // 2] if k % 2 == 0 else q[k // 2]) for k in range(n)]
    nu = -sum((-1) ** k * t[k] for k in range(n))
    a = [0.0]
    for k in range(n - 1):
        a.append(t[k] + nu - a[-1])
    a.append(0.0)
    return [(a[k + 1] - a[k]) * (1 if k % 2 == 0 else -1) for k in range(n)]


def polygon_form_test():
    rng = random.Random(72)
    worst = 0.0
    for m in range(2, 7):
        for _ in range(20):
            p = closed_polygon(m + 1, rng)
            q = closed_polygon(m, rng) if m > 2 else [1 + 0j, -1 + 0j]
            co = expand(Floats, float_units([x / math.pi for x in phases_from_polygons(p, q)]), 3)
            f = third_order_forms(p, q, lambda x, y: x + y, lambda x, y: x * y,
                                  lambda x: -x, lambda x: x.conjugate(), 0j)
            worst = max(worst, abs(co[1, 0]), abs(co[0, 1]))
            for key, v in zip(((3, 0), (0, 3), (2, 1), (1, 2)), f):
                worst = max(worst, abs(abs(co[key]) - abs(v)))
    return worst


# ---------------------------------------------------------------- N = 7, exact
def exclude_seven():
    R = Cyclo(6)
    w, wb, one, mone = R.pw[2], R.pw[4], R.one, R.neg(R.one)
    conj_tab = {tuple(R.pw[e]): R.pw[-e % 6] for e in range(6)}
    # conjugation, linear over Q in the basis 1, zeta: zeta* = 1 - zeta
    conj = lambda x: [x[0] + x[1], -x[1]]
    assert all(conj(list(k)) == v for k, v in conj_tab.items())
    q = [one, w, wb]
    cases = [[wb, R.neg(wb), one, mone], [mone, R.neg(wb), one, wb]]
    out = []
    for p in cases:
        s = R.zero
        for x in p:
            s = R.add(s, x)
        assert R.is_zero(s)
        f = third_order_forms(p, q, R.add, R.mul, R.neg, conj, R.zero)
        assert R.is_zero(f[1])          # the a*^3 condition fixed the ratio p1/p2
        out.append([R.is_zero(x) for x in f])
    return out


# -------------------------------------------------- N = 9, disc branch-and-bound
SLACK = 1e-9     # far above the accumulated rounding error of a few hundred flops


class Disc:
    __slots__ = ("c", "r")

    def __init__(self, c, r=0.0):
        self.c, self.r = complex(c), r

    def __add__(self, o):
        return Disc(self.c + o.c, self.r + o.r)

    def __mul__(self, o):
        return Disc(self.c * o.c, abs(self.c) * o.r + abs(o.c) * self.r + self.r * o.r)

    def __neg__(self):
        return Disc(-self.c, self.r)

    def conj(self):
        return Disc(self.c.conjugate(), self.r)

    def may_be_zero(self):
        return abs(self.c) <= self.r + SLACK

    def may_be_unit(self):
        return abs(self.c) - self.r <= 1 + SLACK and abs(self.c) + self.r >= 1 - SLACK


D0, D1 = Disc(0), Disc(1)
ARGS = (Disc.__add__, Disc.__mul__, Disc.__neg__, Disc.conj, D0)


def arc(t, h):
    return Disc(cmath.exp(1j * t), h)        # chord <= arc length


def nine_polygons(case, a, b, g, h):
    """Discs for (p, q) with q1 = p1 = 1, y = e^{ia}, p2 = e^{ib}, p0 = e^{ig}."""
    y = arc(a, h)
    q = {1: [D1, -D1, y, -y], 2: [D1, y, -D1, -y], 3: [D1, y, -y, -D1]}[case]
    Q2 = D0 if case == 1 else D1 + y
    Q3 = -q[3]
    p2 = arc(b, h)
    p3 = (-(D1 + p2.conj() * (Q2 * Q2))).conj() * (Q3 * Q3)
    if g is None:
        return p2, p3, None, None
    p0 = arc(g, h)
    p4 = -(p0 + D1 + p2 + p3)
    return p2, p3, [p0, D1, p2, p3, p4], q


def exclude_nine(case, use_mixed=True, hmin=1e-3):
    """True, boxes: no solution.  False, boxes: a box survived to size hmin."""
    pi = math.pi
    stack = [(pi * (2 * i + 1) / 16, pi * (2 * j + 1) / 8, None, pi / 8)
             for i in range(8) for j in range(8)]
    count = 0
    while stack:
        a, b, g, h = stack.pop()
        count += 1
        p2, p3, p, q = nine_polygons(case, a, b, g, h)
        if not p3.may_be_unit():
            continue
        if g is None:
            if h > 0.1:
                stack += [(a + s * h / 2, b + t * h / 2, None, h / 2) for s in (-1, 1) for t in (-1, 1)]
            else:
                n = math.ceil(pi / h)
                stack += [(a, b, (2 * i + 1) * pi / n, h) for i in range(n)]
            continue
        if not p[4].may_be_unit():
            continue
        f = third_order_forms(p, q, *ARGS)
        if not f[0].may_be_zero():
            continue
        if use_mixed and not (f[2].may_be_zero() and f[3].may_be_zero()):
            continue
        if h < hmin:
            return False, count
        stack += [(a + s * h / 2, b + t * h / 2, g + u * h / 2, h / 2)
                  for s in (-1, 1) for t in (-1, 1) for u in (-1, 1)]
    return True, count


def disc_containment_test():
    rng = random.Random(9)
    for _ in range(3000):
        case, h = rng.randint(1, 3), 10 ** rng.uniform(-3, -0.5)
        a, b, g = (rng.uniform(0, 2 * math.pi) for _ in range(3))
        _, _, p, q = nine_polygons(case, a, b, g, h)
        box = third_order_forms(p, q, *ARGS)
        x = [t + rng.uniform(-h, h) for t in (a, b, g)]
        _, _, p, q = nine_polygons(case, x[0], x[1], x[2], 0.0)
        for d, e in zip(box, third_order_forms(p, q, *ARGS)):
            if abs(d.c - e.c) > d.r + SLACK:
                return False
    return True


# ----------------------------------------------------------- candidate checking
def horner(f, x):
    v = Fraction(0)
    for c in reversed(f):
        v = v * x + c
    return v


def check_candidate(data):
    """Returns (accepted, message).  Exact arithmetic only."""
    try:
        kind = data["format"]
        if kind == "roots_of_unity":
            m, ks = data["M"], data["k"]
            if type(m) is not int or not 1 <= m <= 5000 or any(type(k) is not int for k in ks):
                return False, "M must be an integer in 1..5000 and every k an integer"
            R = Cyclo(m)
            units = [R.phase(k) for k in ks]
        elif kind == "real_field":
            f = [Fraction(x) for x in data["f"]]
            lo, hi = (Fraction(x) for x in data["root_interval"])
            if len(f) < 2 or f[-1] == 0 or lo >= hi or horner(f, lo) * horner(f, hi) >= 0:
                return False, "f has no certified real root in root_interval"
            R = RealField(f)
            units = []
            for cs in data["cos_sin"]:
                c, s = R.red(cs[0]), R.red(cs[1])
                z, zc = (c, s), (c, [-x for x in s])
                if not R.is_zero(R.add(R.mul(z, zc), R.neg(R.one))):
                    return False, "a pair does not satisfy cos^2 + sin^2 = 1"
                units.append((z, zc))
        else:
            return False, "unknown format"
    except (KeyError, TypeError, ValueError, ZeroDivisionError, IndexError) as e:
        return False, "malformed candidate: " + repr(e)
    n = len(units)
    if n % 2 == 0:
        return False, "even length: the perfect-pulse limit does not invert"
    if n > 23:
        return False, "length %d is not below 25" % n
    r = exact_order(R, units, 6)
    if r < 6:
        return False, "length %d cancels only through order %d" % (n, r)
    return True, "length %d cancels every error through order 6: the answer is YES" % n


# ------------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate")
    args = ap.parse_args()
    if args.candidate:
        with open(args.candidate) as fh:
            ok, msg = check_candidate(json.load(fh))
        print(("ACCEPTED: " if ok else "REJECTED: ") + msg)
        return 0 if ok else 1

    print("A. Published sequences, exact cyclotomic arithmetic")
    for name, seq, order in (("U5a", U5a, 2), ("U5b", U5b, 2), ("U13a", U13a, 4),
                             ("U13b", U13b, 4), ("U25a", U25a, 8), ("U25b", U25b, 8)):
        got = cyc_order(seq[0], seq[1], order + 2)
        check("%s: %d pulses, cancels through order %d and not order %d"
              % (name, len(seq[0]), order, order + 2), got == order)
    nest = lambda inner, outer: [(x + y) % 12 for y in outer for x in inner]
    check("U25a is U5a nested in U5b, and U25b is U5b nested in U5a",
          nest(U5a[0], U5b[0]) == U25a[0] and nest(U5b[0], U5a[0]) == U25b[0])

    print("B. Structure")
    rng = random.Random(1)
    odd_only = all((i + j) % 2 == 1 for n in (3, 5, 7, 9) for (i, j) in
                   expand(Floats, float_units([rng.random() for _ in range(n)]), n))
    check("odd length: only odd total degrees occur", odd_only)
    even0 = all(abs(abs(expand(Floats, float_units([2 * rng.random() for _ in range(n)]), 0)[0, 0]) - 1) < 1e-12
                for n in (2, 4, 6, 8))
    check("even length: the degree-0 term has modulus 1, so no inversion", even0)
    counts = [sum(d + 1 for d in range(1, r + 1, 2)) for r in (2, 4, 6, 8)]
    check("complex conditions for orders 2, 4, 6, 8 are 2, 6, 12, 20", counts == [2, 6, 12, 20])
    w = polygon_form_test()
    check("polygon form of the third-order conditions matches the expansion", w < 1e-9)

    print("C. Lower bounds")
    # N = 3: the even class is one unit vector.  N = 5: q = (1, -1), so the a*^3
    # coefficient is conj(p1)*1, of modulus 1.
    rng = random.Random(5)
    m3 = min(abs(expand(Floats, float_units([2 * rng.random() for _ in range(3)]), 1)[0, 1]) for _ in range(200))
    check("N=3: one first-order coefficient always has modulus 1", abs(m3 - 1) < 1e-12)
    p = closed_polygon(3, rng)
    f = third_order_forms(p, [1 + 0j, -1 + 0j], lambda x, y: x + y, lambda x, y: x * y,
                          lambda x: -x, lambda x: x.conjugate(), 0j)
    check("N=5: with order 2 cancelled, one third-order coefficient has modulus 1", abs(abs(f[1]) - 1) < 1e-12)
    seven = exclude_seven()
    check("N=7: both remaining exact cases violate a third-order condition",
          len(seven) == 2 and all(not all(z) for z in seven))
    check("disc arithmetic contains 3000 sampled exact values", disc_containment_test())
    for case in (1, 2, 3):
        ok, n = exclude_nine(case)
        check("N=9, quadrilateral type %d: order 4 excluded (%d boxes)" % (case, n), ok)

    print("D. Near miss with 23 pulses (floating point, not a proof)")
    near = NEAR23 + NEAR23[-2::-1]
    s = residual(near, 6)
    check("23-pulse palindrome: sum of squared coefficients through order 6 is %.3e" % s,
          len(near) == 23 and 7.1e-12 < s < 7.2e-12)

    print("E. Candidate checker accepts correct input of both formats up to its order test")
    ok, msg = check_candidate({"format": "roots_of_unity", "M": 12, "k": U5a[0]})
    check("U5a parsed, reported order 2", not ok and "only through order 2" in msg)
    half, r3 = ["1/2"], ["0", "1/2"]                       # g = sqrt(3)
    mr3 = ["0", "-1/2"]
    real = {"format": "real_field", "f": ["-3", "0", "1"], "root_interval": ["1", "2"],
            "cos_sin": [[["1"], ["0"]], [mr3, half], [half, r3], [mr3, half], [["1"], ["0"]]]}
    ok, msg = check_candidate(real)
    check("U5a over Q(sqrt 3) parsed, reported order 2", not ok and "only through order 2" in msg)
    R = Cyclo(12)
    check("the order test itself reaches 6 on U25a", exact_order(R, [R.phase(k) for k in U25a[0]], 6) == 6)

    print("F. Negative controls (each must be rejected)")
    bad = list(U25a[0])
    bad[7] += 1
    check("U25a with one phase changed by pi/6 loses order 2", cyc_order(bad, 6, 8) < 2)
    bad = list(U13a[0])
    bad[6] += 1
    check("U13a with one phase changed by pi/24 loses order 4", cyc_order(bad, 24, 4) < 4)
    check("23 pulses cut from U25a rejected",
          not check_candidate({"format": "roots_of_unity", "M": 12, "k": U25a[0][:23]})[0])
    ok, msg = check_candidate({"format": "roots_of_unity", "M": 12, "k": U25a[0]})
    check("U25a rejected as an answer: too long", not ok and "not below 25" in msg)
    ok, msg = check_candidate({"format": "roots_of_unity", "M": 2000, "k": [round(1000 * x) for x in near]})
    check("rounded near miss rejected", not ok and "only through order" in msg)
    ok, msg = check_candidate({"format": "roots_of_unity", "M": 12, "k": [0, 3, 0, 3]})
    check("even length rejected", not ok and "even" in msg)
    broken = json.loads(json.dumps(real))
    broken["cos_sin"][1][1] = ["1/3"]
    ok, msg = check_candidate(broken)
    check("cos^2 + sin^2 != 1 rejected", not ok and "cos^2" in msg)
    broken = json.loads(json.dumps(real))
    broken["root_interval"] = ["2", "3"]
    ok, msg = check_candidate(broken)
    check("interval without a root rejected", not ok and "root" in msg)
    ok, msg = check_candidate({"format": "decimal", "phases": near})
    check("decimal phases rejected", not ok and "unknown format" in msg)
    survived = [not exclude_nine(c, use_mixed=False)[0] for c in (1, 2, 3)]
    check("N=9 search without the two mixed conditions no longer excludes everything", any(survived))

    print("RESULT: ALL %d CHECKS PASSED" % PASS)
    print("Proved here: no sequence of 9 or fewer pulses reaches order 4; 25 pulses reach order 8.")
    print("Not decided here: whether 11 to 23 pulses can reach order 6.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
