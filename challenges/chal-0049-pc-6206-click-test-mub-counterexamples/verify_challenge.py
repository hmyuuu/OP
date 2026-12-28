#!/usr/bin/env python3
"""Certified check for the challenge to PC-6206 (click-test model, two unbiased bases).

Standard library only, one thread. All inequalities use outward-rounded integer
intervals or exact fractions. No floating-point number enters a verdict.

Scope: the counterexamples of the challenge at the listed (d, eps); the qubit
statement for all eps in [0.067, 1/2]; the qubit average-fidelity remark at eps = 1/5.
Not in scope: optimality of any state, and the complete-measurement models for d >= 3.

Run:  python3 -I -B verify_challenge.py
"""
from fractions import Fraction as Fr
from math import isqrt
import sys

BITS = 80
ONE = 1 << BITS


class CheckFailed(Exception):
    pass


def need(cond, msg):
    """Like assert, but also active under python -O."""
    if not cond:
        raise CheckFailed(msg)


# ---------------------------------------------------------------- intervals
class I:
    """Closed interval [lo, hi] / 2**BITS with outward rounding."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi

    @staticmethod
    def of(x):
        if isinstance(x, I):
            return x
        x = Fr(x)
        n = x.numerator * ONE
        return I(n // x.denominator, -((-n) // x.denominator))

    def __add__(self, o):
        o = I.of(o)
        return I(self.lo + o.lo, self.hi + o.hi)
    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, o):
        return self + (-I.of(o))

    def __rsub__(self, o):
        return I.of(o) - self

    def __mul__(self, o):
        o = I.of(o)
        p = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return I(min(p) >> BITS, -((-max(p)) >> BITS))
    __rmul__ = __mul__

    def sq(self):
        a, b = abs(self.lo), abs(self.hi)
        hi = max(a, b)
        lo = 0 if self.lo <= 0 <= self.hi else min(a, b)
        return I((lo * lo) >> BITS, -((-(hi * hi)) >> BITS))

    def sqrt(self):
        need(self.hi >= 0, "square root of a negative interval")
        lo, hi = max(self.lo, 0) << BITS, self.hi << BITS
        r = isqrt(hi)
        return I(isqrt(lo), r if r * r == hi else r + 1)

    def inv(self):
        need(self.lo > 0, "reciprocal needs a positive interval")
        return I(ONE * ONE // self.hi, -((-ONE * ONE) // self.lo))

    def contains(self, x):
        x = Fr(x) * ONE
        return self.lo <= x <= self.hi

    def width(self):
        return Fr(self.hi - self.lo, ONE)

    def below(self, x):
        return self.hi < Fr(x) * ONE

    def above(self, x):
        return self.lo > Fr(x) * ONE


def dec(x, up, n=6):
    """Directed decimal string of a 2**BITS-scaled integer."""
    t = x * 10 ** n
    q = -((-t) >> BITS) if up else t >> BITS
    s = "-" if q < 0 else ""
    q = abs(q)
    return f"{s}{q // 10 ** n}.{q % 10 ** n:0{n}d}"


# ------------------------------------------------ roots of unity (certified)
def arctan_inv(n):
    """Enclosure of arctan(1/n) from two consecutive alternating partial sums."""
    s, k, term = Fr(0), 0, Fr(1, n)
    while term > Fr(1, ONE * 2 ** 12):
        s += term / (2 * k + 1) * (-1) ** k
        k += 1
        term /= n * n
    nxt = s + term / (2 * k + 1) * (-1) ** k
    return min(s, nxt), max(s, nxt)


_a, _b = arctan_inv(5), arctan_inv(239)
PI = (16 * _a[0] - 4 * _b[1], 16 * _a[1] - 4 * _b[0])


def cos_sin(num, den):
    """Enclosures of cos and sin of 2*pi*num/den by Taylor sums with remainder."""
    num %= den
    if 2 * num > den:
        num -= den
    x = (2 * PI[0] * Fr(num, den), 2 * PI[1] * Fr(num, den))
    m, rad = (x[0] + x[1]) / 2, abs(x[1] - x[0]) / 2
    m = Fr(round(m * 2 ** 120), 2 ** 120)
    rad += Fr(1, 2 ** 119)
    c, s, t = Fr(0), Fr(0), Fr(1)
    for k in range(48):
        if k % 2 == 0:
            c += t * (-1) ** (k // 2)
        else:
            s += t * (-1) ** (k // 2)
        t = t * m / (k + 1)
    err = 2 * abs(t) + rad
    return tuple(I(I.of(v - err).lo, I.of(v + err).hi) for v in (c, s))


# ----------------------------------------------------- complex interval vectors
def cmul(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def cadd(a, b):
    return a[0] + b[0], a[1] + b[1]


def conj(a):
    return a[0], -a[1]


def inner(a, b):
    r = (I.of(0), I.of(0))
    for x, y in zip(a, b):
        r = cadd(r, cmul(conj(x), y))
    return r


def abs2(z):
    return z[0].sq() + z[1].sq()


def scale(c, v):
    return [(c * x[0], c * x[1]) for x in v]


def targets(d):
    comp = [[(I.of(int(j == k)), I.of(0)) for k in range(d)] for j in range(d)]
    norm = I.of(d).sqrt().inv()
    roots = [cos_sin(k, d) for k in range(d)]
    four = [[(norm * roots[j * k % d][0], norm * roots[j * k % d][1])
             for k in range(d)] for j in range(d)]
    return comp, four


# --------------------------------------------------------------- click attack
def tilted_test(psi, u, eps):
    """Best allowed click vector: psi itself if it is within the rule, else the
    unit vector m with |<u|m>|^2 = 1-eps, tilted from target u towards psi."""
    a = inner(u, psi)
    if abs2(a).above(1 - eps):
        return psi
    rest = [cadd(x, cmul((-a[0], -a[1]), y)) for x, y in zip(psi, u)]
    n2 = sum((abs2(x) for x in rest), I.of(0))
    p = abs2(a)
    root_keep, root_tilt = I.of(1 - eps).sqrt(), I.of(eps).sqrt()
    if p.above(0):                                  # match the phase of <u|psi>
        s = p.sqrt().inv()
        phase = (a[0] * s, a[1] * s)
    else:                                           # overlap is zero: phase is free
        phase = (I.of(1), I.of(0))
    along = [cmul(phase, x) for x in u]
    side = scale(n2.sqrt().inv(), rest)
    return [cadd(x, y) for x, y in zip(scale(root_keep, along), scale(root_tilt, side))]


def check_test(m, u, eps, tol=Fr(1, 2 ** 40)):
    """The two rules of the card: unit click vector, fidelity at least 1-eps.

    A tilted test meets the fidelity rule with equality, so the enclosure must
    contain 1-eps or lie above it."""
    n = sum((abs2(x) for x in m), I.of(0))
    need(n.contains(1) and n.width() < tol, "click vector is not normalized")
    f = abs2(inner(u, m))
    need(f.width() < tol and (f.contains(1 - eps) or f.above(1 - eps)),
         "fidelity is below 1-eps")


def attack(amps, eps):
    """Enclosure of W for the product state psi x psi* with explicit tilted tests."""
    d = len(amps)
    n2 = sum(Fr(x) ** 2 + Fr(y) ** 2 for x, y in amps)
    psi = scale(I.of(n2).sqrt().inv(), [(I.of(x), I.of(y)) for x, y in amps])
    psi_b = [conj(x) for x in psi]
    total = I.of(0)
    for basis in targets(d):
        for u in basis:
            m = tilted_test(psi, u, eps)
            check_test(m, u, eps)
            m_b, u_b = [conj(x) for x in m], [conj(x) for x in u]
            check_test(m_b, u_b, eps)               # Bob: conjugate target and test
            total = total + abs2(inner(m, psi)) * abs2(inner(m_b, psi_b))
    return total


# ---------------------------------- ceiling for the card's one-parameter state
def click_max(p, eps):
    """Largest click probability when the ideal probability is p (Cauchy-Schwarz)."""
    lo, hi = max(p.lo, 0), min(p.hi, ONE)

    def at(x):
        q = I(x, x)
        if x * eps.denominator >= (eps.denominator - eps.numerator) * ONE:
            return I.of(1)
        v = ((q * (1 - eps)).sqrt() + ((1 - q) * eps).sqrt()).sq()
        return I(v.lo, min(v.hi, ONE))
    return I(at(lo).lo, at(hi).hi)                  # increasing in p


def family_value(t, d, eps):
    """W-enclosure for nu|0> + mu(|1>+...+|d-1>), with the best allowed tests.

    nu = (1-t^2)/(1+t^2) and sqrt(d-1) mu = 2t/(1+t^2), t in [-1, 1].
    This covers nu >= 0 and both signs of mu."""
    den = (1 + t.sq()).inv()
    nu, s = (1 - t.sq()) * den, 2 * t * den
    p0 = nu.sq()
    q0 = (nu + I.of(d - 1).sqrt() * s).sq() * Fr(1, d)
    total = I.of(0)
    for x in (p0, q0):
        x = I(max(x.lo, 0), min(x.hi, ONE))
        total = total + click_max(x, eps).sq()
        total = total + (d - 1) * click_max((1 - x) * Fr(1, d - 1), eps).sq()
    return total


def certify_ceiling(d, eps, ceiling, max_cells=60000):
    """Prove family_value < ceiling for all t in [-1, 1] by subdivision."""
    stack = [(Fr(k, 32), Fr(k + 1, 32)) for k in range(-32, 32)]
    cells = 0
    while stack:
        a, b = stack.pop()
        cells += 1
        if cells > max_cells:
            raise CheckFailed("ceiling not proved within the cell budget")
        mid = (a + b) / 2
        if family_value(I.of(mid), d, eps).above(ceiling):
            raise CheckFailed("ceiling is false")
        if not family_value(I(I.of(a).lo, I.of(b).hi), d, eps).below(ceiling):
            stack += [(a, mid), (mid, b)]
    return cells


def sampled_best(d, eps, n=1500):
    return max(family_value(I.of(Fr(k, n)), d, eps).lo for k in range(-n, n + 1))


# ----------------------------------------------------------------------- data
E10, E17, E26 = Fr(1, 10), Fr(1, 17), Fr(1, 26)
CASES = [  # d, eps, amplitudes (re, im), exact W or None, ceiling of the card's family
    (2, E10, [(1, 0), (0, 1)], Fr(64, 25), Fr("2.3486")),
    (3, E10, [(0, 0), (1, 0), (-1, 0)], Fr(129, 50), Fr("2.5612")),
    (4, E10, [(1, 0), (0, 0), (1, 0), (0, 0)], Fr(13, 5), Fr("2.5489")),
    (5, E10, [(1, 0), (1, 0), (0, 0), (0, 0), (0, 0)], None, Fr("2.5507")),
    (6, E10, [(1, 0), (0, 0), (0, 0), (1, 0), (0, 0), (0, 0)], None, Fr("2.5913")),
    (7, E10, [(0, 0), (-1, 0), (0, -1), (2, 3), (-3, 0), (1, -1), (0, 1)], None, Fr("2.6300")),
    (8, E10, [(1, 0), (-2, 3), (0, -1), (0, 1), (1, 0), (-2, 3), (0, -1), (0, -1)], None, Fr("2.6677")),
    (3, E17, [(0, 0), (1, 0), (-1, 0)], None, Fr("2.1492")),
    (4, E26, [(1, 0), (0, 0), (1, 0), (0, 0)], None, Fr("1.9053")),
]


def must_fail(label, fn):
    try:
        fn()
    except CheckFailed as e:
        print(f"  rejected as required: {label} ({e})")
        return
    raise CheckFailed("negative control was accepted: " + label)


def two_level_value(d, eps):
    """(1+u)^2 + 2(d-2)eps^2 with u = 2 sqrt(eps(1-eps)), for d = 2, 3, 4."""
    u = 2 * I.of(eps * (1 - eps)).sqrt()
    return (1 + u).sq() + 2 * (d - 2) * eps * eps


def main():
    print("Scope: click-test model of PC-6206, 0 <= eps <= 1/d; plus one qubit remark.\n")
    print("[1] Explicit product states against the card's construction")
    print("    d  eps    W of our state      card's construction   gap at least")
    for d, eps, amps, exact, ceiling in CASES:
        need(0 < eps <= Fr(1, d), "eps outside the card's range")
        w = attack(amps, eps)
        if exact is not None:
            need(w.contains(exact) and w.width() < Fr(1, 2 ** 30), "exact value not matched")
        if d <= 4:
            v = two_level_value(d, eps)
            need(max(v.lo, w.lo) <= min(v.hi, w.hi), "closed form not matched")
        cells = certify_ceiling(d, eps, ceiling)
        need(w.above(ceiling), "no counterexample")
        gap = w.lo - I.of(ceiling).hi
        print(f"    {d}  {str(eps):5}  >= {dec(w.lo, False)}"
              f"{'  (= ' + str(exact) + ')' if exact is not None else '':12}"
              f"  < {float(ceiling):.4f} ({cells} cells)   {dec(gap, False)}")

    print("\n[2] The ceilings are tight: some member of the family comes within 0.0003")
    for d, eps, _, _, ceiling in CASES:
        need(sampled_best(d, eps) > (ceiling - Fr(3, 10000)) * ONE, "ceiling is loose")
    print("    ok for all rows")

    print("\n[3] Qubits, all eps from 0.067 to 1/2: the circular state always wins")
    h = Fr(1, 2)
    need(4 * Fr(67, 1000) * (1 - Fr(67, 1000)) >= h * h, "u >= 1/2 fails at eps = 0.067")
    # F'(y) <= (1-2u^2-u)/2 = (1-2u)(1+u)/2 <= 0 for u >= 1/2, so F decreases.
    # A quadratic identity is settled by three points.
    need(all(1 - 2 * x * x - x == (1 - 2 * x) * (1 + x) for x in (Fr(0), h, Fr(1))),
         "factorization of 1-2u^2-u")
    # Independent look at the same fact: values of F for real states stay below 2F(0).
    for eps in (Fr(67, 1000), E10, Fr(1, 5), Fr(3, 10), Fr(2, 5), Fr(1, 2)):
        top = (1 + 2 * I.of(eps * (1 - eps)).sqrt()).sq()
        circ = attack([(1, 0), (0, 1)], eps)
        need(max(top.lo, circ.lo) <= min(top.hi, circ.hi), "(1+u)^2 not matched")
        need(circ.above(Fr(sampled_best(2, eps), ONE) + Fr(1, 100)), "real state wins")
        print(f"    eps={str(eps):8} circular {dec(circ.lo, False)}   "
              f"best sampled member of the card's family {dec(sampled_best(2, eps), False)}")
    print("\n[4] Qubits, average-fidelity model, eps = 1/5: the literal construction misses 2")
    eps = Fr(1, 5)
    a, u = 1 - 2 * eps, Fr(4, 5)
    need(u * u == 4 * eps * (1 - eps), "u is not exact")
    literal = Fr(3, 2) + a * u
    need(literal == Fr(99, 50), "literal value")
    fid = (2 + I.of(2).sqrt()) * Fr(1, 4)
    need(fid.above(1 - eps), "aligned test breaks the fidelity rule")
    print(f"    construction with fidelity exactly 4/5: W <= {literal} < 2")
    print(f"    aligned projective tests: fidelity >= {dec(fid.lo, False)} > 4/5, W = 2")

    print("\n[5] Negative controls")
    e100 = Fr(1, 100)
    for d, _, amps, _, _ in CASES[:3]:
        must_fail(f"d={d}, eps=1/100 claimed as a counterexample",
                  lambda d=d, amps=amps: need(attack(amps, e100).lo > sampled_best(d, e100),
                                              "our state loses here"))
    must_fail("ceiling 2.3480 for d=2", lambda: certify_ceiling(2, E10, Fr("2.3480")))
    must_fail("d=2 state with the factor i removed",
              lambda: need(attack([(1, 0), (1, 0)], E10).above(Fr("2.3486")), "W is only 2.29"))
    psi = scale(I.of(2).sqrt().inv(), [(I.of(1), I.of(0)), (I.of(0), I.of(1))])
    target = targets(2)[0][0]
    must_fail("click test with fidelity 0.85 instead of 0.90",
              lambda: check_test(tilted_test(psi, target, Fr(3, 20)), target, E10))
    must_fail("click vector longer than one",
              lambda: check_test(scale(I.of(Fr(11, 10)), tilted_test(psi, target, E10)), target, E10))

    print("\nRESULT: CHALLENGE CONFIRMED")


if __name__ == "__main__":
    try:
        main()
    except CheckFailed as exc:
        print("RESULT: CHECK FAILED:", exc)
        sys.exit(1)
