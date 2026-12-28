#!/usr/bin/env python3
"""Checks for: "Can fewer than 24 rotations form an exact qubit 3-design?"

Python 3 standard library only. All decisive checks use exact arithmetic.

  python3 -I verify_proposal.py                    run the benchmark checks
  python3 -I verify_proposal.py --candidate FILE   check a proposed design

A qubit gate U = r0 I + i (r1 X + r2 Y + r3 Z) is a unit vector r in R^4, up
to sign.  N gates form a unitary 3-design iff, for every monomial of degree 6,
the average over the N vectors equals the average over the sphere S^3.

Candidate file (JSON). Coordinates lie in Q(theta), theta a real algebraic
number, and are lists of rational coefficients [c0, c1, ...] = c0 + c1 theta + ...
  {"minpoly": ["-2", "0", "1"],        # theta^2 - 2, constant term first
   "root": ["1", "2"],                 # interval with a sign change
   "points": [[["1"],["0"],["0"],["0"]], ...]}      # unit vectors in R^4
The default run does not decide the open question.
"""
import cmath
import itertools
import json
import math
import sys
from fractions import Fraction as F

FAILED = []


def check(name, ok):
    print(("PASS  " if ok else "FAIL  ") + name)
    if not ok:
        FAILED.append(name)


def reject(name, accepted):
    check("negative control rejected: " + name, not accepted)


# ---------------------------------------------------------------- moments
def dfact(n):
    return 1 if n <= 0 else n * dfact(n - 2)


def sphere_moment(e):
    """Average of x^e over S^3."""
    if any(a % 2 for a in e):
        return F(0)
    den = 1
    for i in range(sum(e) // 2):
        den *= 4 + 2 * i
    return F(math.prod(dfact(a - 1) for a in e), den)


def monomials(deg):
    return [e for e in itertools.product(range(deg + 1), repeat=4) if sum(e) == deg]


# ------------------------------------------------- the real field Q(theta)
class Field:
    def __init__(self, minpoly, lo, hi):
        p = [F(c) for c in minpoly]
        while p and p[-1] == 0:
            p.pop()
        if len(p) < 2:
            raise ValueError("minpoly must have degree at least 1")
        self.p = [c / p[-1] for c in p]
        self.n = len(p) - 1
        self.lo, self.hi = F(lo), F(hi)
        if self.lo > self.hi or self.at(self.lo) * self.at(self.hi) > 0:
            raise ValueError("root interval shows no sign change")

    def at(self, x):
        v = F(0)
        for c in reversed(self.p):
            v = v * x + c
        return v

    def red(self, a):
        a = list(a)
        while len(a) > self.n:
            c = a.pop()
            if c:
                k = len(a) - self.n
                for i in range(self.n):
                    a[k + i] -= c * self.p[i]
        return tuple(a + [F(0)] * (self.n - len(a)))

    def elt(self, cs):
        return self.red([F(c) for c in cs])

    def mul(self, a, b):
        r = [F(0)] * (2 * self.n - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    r[i + j] += x * y
        return self.red(r)

    @staticmethod
    def add(a, b):
        return tuple(x + y for x, y in zip(a, b))

    def rat(self, q):
        return self.elt([q])

    def nonzero(self, a, steps=200):
        """True if a(theta) != 0 is proved by interval bisection."""
        if not any(a):
            return False
        for _ in range(steps):
            lo = hi = F(0)
            for c in reversed(a):
                q = (lo * self.lo, lo * self.hi, hi * self.lo, hi * self.hi)
                lo, hi = min(q) + c, max(q) + c
            if lo > 0 or hi < 0:
                return True
            mid = (self.lo + self.hi) / 2
            if self.at(self.lo) * self.at(mid) <= 0:
                self.hi = mid
            else:
                self.lo = mid
        return False


def is_design(K, pts, t, weights=None):
    """Exact test: distinct unit vectors up to sign, all degree-2t moments."""
    N = len(pts)
    if N == 0:
        return False, "no points"
    w = weights or [F(1, N)] * N
    if len(w) != N or any(x <= 0 for x in w) or sum(w) != 1:
        return False, "bad weights"
    one = K.rat(1)

    def dot(a, b):
        s = K.rat(0)
        for x, y in zip(a, b):
            s = K.add(s, K.mul(x, y))
        return s

    for v in pts:
        if len(v) != 4 or dot(v, v) != one:
            return False, "a point is not a unit vector in R^4"
    for a, b in itertools.combinations(pts, 2):
        s = dot(a, b)
        gap = K.add(one, tuple(-x for x in K.mul(s, s)))
        if not K.nonzero(gap):
            return False, "two points give the same gate"
    pw = []
    for v in pts:
        row = []
        for x in v:
            col = [one]
            for _ in range(2 * t):
                col.append(K.mul(col[-1], x))
            row.append(col)
        pw.append(row)
    for e in monomials(2 * t):
        s = K.rat(0)
        for wi, row in zip(w, pw):
            m = K.rat(wi)
            for j in range(4):
                if e[j]:
                    m = K.mul(m, row[j][e[j]])
            s = K.add(s, m)
        if s != K.rat(sphere_moment(e)):
            return False, "moment %s is wrong" % (e,)
    return True, "ok"


# ------------------------------------------------------------ benchmarks
def tetrahedral(K):
    """12 rotations: the 24-cell up to sign."""
    pts = [tuple(K.rat(int(i == j)) for j in range(4)) for i in range(4)]
    h = F(1, 2)
    pts += [tuple(K.rat(x) for x in (h, a * h, b * h, c * h))
            for a, b, c in itertools.product((1, -1), repeat=3)]
    return pts


def qmul(K, a, b):
    a0, a1, a2, a3 = a
    b0, b1, b2, b3 = b
    M = K.mul

    def s(*terms):
        r = K.rat(0)
        for sg, x in terms:
            r = K.add(r, tuple(sg * y for y in x))
        return r
    return (s((1, M(a0, b0)), (-1, M(a1, b1)), (-1, M(a2, b2)), (-1, M(a3, b3))),
            s((1, M(a0, b1)), (1, M(a1, b0)), (1, M(a2, b3)), (-1, M(a3, b2))),
            s((1, M(a0, b2)), (-1, M(a1, b3)), (1, M(a2, b0)), (1, M(a3, b1))),
            s((1, M(a0, b3)), (1, M(a1, b2)), (-1, M(a2, b1)), (1, M(a3, b0))))


def clifford(K):
    """24 rotations of the cube; theta = sqrt 2."""
    T = tetrahedral(K)
    g = (K.elt([0, F(1, 2)]), K.elt([0, F(1, 2)]), K.rat(0), K.rat(0))
    return T + [qmul(K, g, v) for v in T]


def rotated_fibre(K, pts):
    """Turn the four points of the Hopf fibre through 1 by an angle with
    cosine 3/5.  The other 20 points stay.  This is not a group."""
    out, moved = [], 0
    r = (K.rat(F(3, 5)), K.rat(F(4, 5)), K.rat(0), K.rat(0))
    for v in pts:
        if not any(v[2]) and not any(v[3]):
            out.append(qmul(K, r, v))
            moved += 1
        else:
            out.append(v)
    return out, moved


def scott11():
    """Weighted 11-point 2-design, Eq. (5.38) of Scott (2008).
    Coordinates 1/sqrt3 and sqrt(2/3) lie in Q(sqrt2 + sqrt3)."""
    K = Field([1, 0, -10, 0, 1], 3, 4)
    th = K.elt([0, 1])
    th3 = K.mul(K.mul(th, th), th)
    r2 = tuple((x - 9 * y) / 2 for x, y in zip(th3, th))
    r3 = tuple((11 * y - x) / 2 for x, y in zip(th3, th))
    assert K.mul(r2, r2) == K.rat(2) and K.mul(r3, r3) == K.rat(3)
    a = tuple(x / 3 for x in r3)
    b = K.mul(r2, a)
    neg = lambda x: tuple(-y for y in x)
    z = K.rat(0)
    pts = [(K.rat(1), z, z, z),
           (z, a, a, a), (z, neg(a), a, a), (z, a, neg(a), a), (z, a, a, neg(a))]
    for j in range(1, 4):
        for s in (b, neg(b)):
            v = [a, z, z, z]
            v[j] = s
            pts.append(tuple(v))
    return K, pts, [F(1, 16)] + [F(3, 32)] * 10


# ------------------------------------------ exact weighted 23-point design
def weighted23(p=F(1, 36), q=F(1, 20), w=F(2, 45), torus=F(2, 3), plane=F(1, 6)):
    """Exact test in complex coordinates z1 = r0 + i r1, z2 = r2 + i r3.

    * 4 lines (0, e^{i k pi/4}), total weight `plane`
    * 15 lines (e^{ia}, e^{ib})/sqrt2 with 6a = 0, 3a + 5b = 0 mod 2 pi,
      total weight `torus`
    * lines (e^{ix/2}, 0) at x = 0, pi, +-X with cos X = 1/4 and
      weights p, q, w, w  (angles x = 0 and pi are the lines 1 and i)
    Returns True iff all moments z1^a z1*^b z2^c z2*^d, a+b+c+d = 6, agree."""
    if p + q + 2 * w + torus + plane != 1:
        return False
    cosX = F(1, 4)
    ch = [F(1), cosX]
    for _ in range(2):
        ch.append(2 * cosX * ch[-1] - ch[-2])
    for a, b, c, d in monomials(6):
        m, n = a - b, c - d
        got = F(0)
        if a + b == 0 and n % 8 == 0:
            got += plane
        # character (m,n) is trivial on the orbit iff (m,n) in <(6,0),(3,5)>
        if n % 5 == 0 and (m - 3 * (n // 5)) % 6 == 0:
            got += torus / 8
        if c + d == 0:
            k = abs(m) // 2
            got += p + q * (-1) ** k + 2 * w * ch[k]
        want = F(0)
        if m == 0 and n == 0:
            want = F(math.factorial(a) * math.factorial(c), math.factorial(a + c + 1))
        if got != want:
            return False
    return True


def weighted23_points():
    pts = [(0j, cmath.exp(1j * k * math.pi / 4), 1 / 24) for k in range(4)]
    seen = []
    for j in range(6):
        a = 2 * math.pi * j / 6
        for k in range(5):
            b = (2 * math.pi * k - 3 * a) / 5
            v = (cmath.exp(1j * a) / math.sqrt(2), cmath.exp(1j * b) / math.sqrt(2))
            if all(abs(v[0] + u[0]) + abs(v[1] + u[1]) > 1e-9 for u in seen):
                seen.append(v)
    pts += [(u[0], u[1], 2 / 45) for u in seen]
    X = math.acos(0.25)
    pts += [(cmath.exp(0.5j * x), 0j, w) for x, w in
            ((0, 1 / 36), (math.pi, 1 / 20), (X, 2 / 45), (-X, 2 / 45))]
    return [((z.real, z.imag, u.real, u.imag), w) for z, u, w in pts]


# ------------------------------------------------ exact lower-bound proof
def pmul(p, q):
    r = [F(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] += a * b
    return r


def zonal(k):
    """U_{2k}(x)/(2k+1) as a polynomial in s = x^2."""
    P = [[F(1)], [F(0), F(2)]]
    for _ in range(2, 2 * k + 1):
        c = [F(0)] + [2 * x for x in P[-1]]
        for i, x in enumerate(P[-2]):
            c[i] -= x
        P.append(c)
    return [x / (2 * k + 1) for x in P[2 * k][::2]]


def lp_bound(a, b, r, t=3):
    """f(s) = (s-a)^2 (s-b)^2 (r-s) >= 0 on [0,1].  If the zonal coefficients
    f_{2k}, k > t, are <= 0 and f_0 > 0, every (weighted) t-design has
    N >= f(1)/f_0.  Returns that bound, or None if a condition fails."""
    if r < 1:
        return None
    f = pmul(pmul(pmul([-a, 1], [-a, 1]), pmul([-b, 1], [-b, 1])), [r, F(-1)])
    c = [F(0)] * len(f)
    p = list(f)
    for k in range(len(f) - 1, -1, -1):
        z = zonal(k)
        c[k] = p[k] / z[k]
        for i in range(k + 1):
            p[i] -= c[k] * z[i]
    if any(p) or c[0] <= 0 or any(x > 0 for x in c[t + 1:]):
        return None
    return sum(f) / c[0]


# --------------------------------------------------------------- candidate
def load_candidate(data):
    K = Field(data["minpoly"], *data["root"])
    return K, [tuple(K.elt(x) for x in v) for v in data["points"]]


def judge(data):
    """(accepted, message): accepted means an exact 3-design with N < 24."""
    try:
        K, pts = load_candidate(data)
        ok, why = is_design(K, pts, 3)
    except (ValueError, KeyError, TypeError, ZeroDivisionError) as err:
        return False, "malformed: %s" % err
    if not ok:
        return False, why
    if len(pts) >= 24:
        return False, "valid 3-design, but N = %d is not below 24" % len(pts)
    return True, "exact qubit 3-design with N = %d < 24" % len(pts)


def as_json(K, pts):
    return {"minpoly": [str(c) for c in K.p], "root": [str(K.lo), str(K.hi)],
            "points": [[[str(c) for c in x] for x in v] for v in pts]}


def main():
    print("1. Conventions")
    s_mom = [sphere_moment((2 * k, 0, 0, 0)) for k in (1, 2, 3)]
    check("averages of s, s^2, s^3 on S^3 are 1/4, 1/8, 5/64", s_mom == [F(1, 4), F(1, 8), F(5, 64)])
    check("|tr U|^2t averages are 1, 2, 5 for t = 1, 2, 3",
          [4 ** k * m for k, m in zip((1, 2, 3), s_mom)] == [1, 2, 5])

    print("2. Known equal-weight designs")
    K2 = Field([-2, 0, 1], 1, 2)
    T, C = tetrahedral(K2), clifford(K2)
    check("12 tetrahedral rotations are a 2-design", len(T) == 12 and is_design(K2, T, 2)[0])
    check("24 Clifford rotations are a 3-design", len(C) == 24 and is_design(K2, C, 3)[0])
    R, moved = rotated_fibre(K2, C)
    check("a non-group set of 24 rotations is a 3-design", moved == 4 and is_design(K2, R, 3)[0])
    half = lambda v: tuple(tuple(x) for x in v)
    group_closed = all(any(qmul(K2, half(a), half(b)) in (v, tuple(tuple(-x for x in c) for c in v))
                           for v in R) for a in R[:6] for b in R[:6])
    check("that set is not closed under multiplication", not group_closed)

    print("3. Known weighted designs")
    K11, P11, W11 = scott11()
    check("Scott's weighted 11 points are a 2-design", is_design(K11, P11, 2, W11)[0])
    check("weighted 23 points match all degree-6 moments (exact)", weighted23())
    P23 = weighted23_points()
    err = max(abs(sum(w * math.prod(x ** k for x, k in zip(v, e)) for v, w in P23)
                  - float(sphere_moment(e))) for e in monomials(6))
    sep = max(abs(sum(x * y for x, y in zip(u, v))) for (u, _), (v, _) in itertools.combinations(P23, 2))
    check("explicit coordinates: 23 distinct points, moment error < 1e-14 (float cross-check)",
          len(P23) == 23 and err < 1e-14 and sep < 0.99)

    print("4. Lower bound")
    a, b, r = F(1, 120), F(5, 13), F(571, 390)
    bound = lp_bound(a, b, r)
    print("      certificate gives N >= %s = %.4f" % (bound, float(bound)))
    check("exact certificate proves N >= 21, also with weights", bound is not None and bound > 20)
    check("the bound does not contradict 23 or 24 points", bound < 23)

    print("5. Groups of order 21, 22, 23")
    # finite rotation groups of these orders: cyclic, or dihedral of order 22
    def cyclic_power(n):  # average of |tr|^6 = (2 cos)^6 over C_n
        return sum(math.comb(6, j) for j in range(7) if (j - 3) % n == 0)
    vals = {"C21": F(cyclic_power(21)), "C22": F(cyclic_power(22)), "C23": F(cyclic_power(23)),
            "D11": F(cyclic_power(11), 2)}
    check("|tr|^6 averages 20, 20, 20, 10 differ from 5, so no group works",
          list(vals.values()) == [20, 20, 20, 10])

    print("6. Negative controls")
    reject("12 tetrahedral rotations as a 3-design", is_design(K2, T, 3)[0])
    reject("24 Clifford rotations as a 4-design", is_design(K2, C, 4)[0])
    reject("23 of the 24 Clifford rotations (every choice)",
           any(is_design(K2, C[:i] + C[i + 1:], 3)[0] for i in range(24)))
    reject("Scott's 11 points with equal weights", is_design(K11, P11, 2)[0])
    reject("23 points with weights 1/36 and 1/20 exchanged", weighted23(p=F(1, 20), q=F(1, 36)))
    reject("tampered certificate with r < 1", lp_bound(a, b, F(9, 10)) is not None)
    reject("tampered certificate with a positive f_8", lp_bound(a, b, F(3, 2)) is not None)
    reject("candidate: the 24 Clifford rotations (N not below 24)", judge(as_json(K2, C))[0])
    reject("candidate: 23 Clifford rotations", judge(as_json(K2, C[:23]))[0])
    reject("candidate: a repeated gate, up to sign",
           judge(as_json(K2, C[:22] + [tuple(tuple(-x for x in c) for c in C[0])]))[0])
    bad = as_json(K2, C[:23])
    bad["points"][0][0] = ["2"]
    reject("candidate: a vector that is not a unit vector", judge(bad)[0])
    bad = as_json(K2, C[:23])
    bad["root"] = ["2", "3"]
    reject("candidate: an interval without a root", judge(bad)[0])

    print("Open: whether N = 21, 22 or 23 is possible with equal weights.")
    if FAILED:
        print("RESULT: %d CHECK(S) FAILED" % len(FAILED))
        return 1
    print("RESULT: ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--candidate":
        with open(sys.argv[2]) as fh:
            good, msg = judge(json.load(fh))
        print(("ACCEPTED: " if good else "REJECTED: ") + msg)
        sys.exit(0 if good else 1)
    if len(sys.argv) != 1:
        print(__doc__)
        sys.exit(2)
    sys.exit(main())
