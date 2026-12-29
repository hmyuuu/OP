#!/usr/bin/env python3
"""Checks for the proposal 'How rarely can N photons miss a drift when they watch many phases at once?'

Usage:  python3 -I -B verify_proposal.py
        python3 -I -B verify_proposal.py --candidate curve.json

Standard library only. Parts 1-4 and 7 use exact rational arithmetic. Parts 5-6 are floating point.
Notation: Delta = {mu_i >= 0, sum mu_i <= 1}; kappa_d = decay rate of the missed-alarm probability.
"""
import cmath
import json
import math
import sys
from fractions import Fraction as Fr

if not __debug__:
    raise SystemExit("run without -O")


class Reject(Exception):
    pass


def need(ok, msg):
    if not ok:
        raise Reject(msg)


# ---------- exact polynomials (coefficient lists, lowest degree first) ----------
def pmul(p, q):
    r = [Fr(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] += a * b
    return r


def padd(p, q, s=1):
    n = max(len(p), len(q))
    return [(p[i] if i < len(p) else Fr(0)) + s * (q[i] if i < len(q) else Fr(0)) for i in range(n)]


def peval(p, x):
    r = Fr(0)
    for c in reversed(p):
        r = r * x + c
    return r


def bernstein(p, lo, hi):
    """Bernstein coefficients of p on [lo, hi]. All >= 0 proves p >= 0 there."""
    n = len(p) - 1
    q = [Fr(0)]
    for c in reversed(p):                       # q(t) = p(lo + (hi-lo) t)
        q = padd(pmul(q, [lo, hi - lo]), [c])
    q = q[:n + 1] + [Fr(0)] * (n + 1 - len(q))
    return [sum(Fr(math.comb(j, k), math.comb(n, k)) * q[k] for k in range(j + 1)) for j in range(n + 1)]


def halves(b):
    """de Casteljau split at the midpoint."""
    left, right, cur = [b[0]], [b[-1]], b
    while len(cur) > 1:
        cur = [(x + y) / 2 for x, y in zip(cur, cur[1:])]
        left.append(cur[0])
        right.append(cur[-1])
    return left, right[::-1]


def covered(polys, lo, hi, depth=0):
    """Prove: at every point of [lo, hi] at least one polynomial is >= 0."""
    stack = [([bernstein(p, lo, hi) for p in polys], 0)]
    while stack:
        bs, dep = stack.pop()
        if any(min(b) >= 0 for b in bs):
            continue
        if all(b[0] < 0 for b in bs) or all(b[-1] < 0 for b in bs) or dep > 40:
            return False
        parts = [halves(b) for b in bs]
        stack.append(([p[0] for p in parts], dep + 1))
        stack.append(([p[1] for p in parts], dep + 1))
    return True


# ---------- 1. two phases: exact arithmetic in Q(sqrt 5) ----------
class Q5:
    def __init__(self, a, b=0):
        self.a, self.b = Fr(a), Fr(b)

    def __add__(self, o):
        return Q5(self.a + o.a, self.b + o.b)

    def __sub__(self, o):
        return Q5(self.a - o.a, self.b - o.b)

    def __mul__(self, o):
        return Q5(self.a * o.a + 5 * self.b * o.b, self.a * o.b + self.b * o.a)

    def inv(self):
        n = self.a ** 2 - 5 * self.b ** 2
        return Q5(self.a / n, -self.b / n)

    def __eq__(self, o):
        return self.a == o.a and self.b == o.b

    def __float__(self):
        return float(self.a) + float(self.b) * math.sqrt(5)


def two_phases(shift=Fr(0)):
    one, two = Q5(1), Q5(2)
    phi = Q5(Fr(1, 2), Fr(1, 2))
    ip = phi.inv()
    # achievability: matrix A = [[a, b], [b, a]], sqrt(a) = 1/(2 phi), b = -a/phi^3
    root_a = ip * Q5(Fr(1, 2))
    a = root_a * root_a
    beta = Q5(-1) * ip * ip * ip + Q5(shift)
    # support condition 2 sqrt(a) + sqrt(2a(1+beta)) = 1, squared
    lhs = two * a * (one + beta)
    rhs = (one - two * root_a) * (one - two * root_a)
    need(lhs == rhs, "ellipse does not touch the third side of the triangle")
    s = a * (one - beta * beta)
    phi5 = phi * phi * phi * phi * phi
    need(s * phi5 == one, "s is not phi^-5")
    # converse: g(T) = tan(2u) + cot(u) = (1+T^2)/(T(1-T^2)); minimum at T^2 = sqrt5 - 2, value phi^(5/2)
    T2 = Q5(-2, 1)
    # stationarity of log g: 2T^2/(1+T^2) - 1 + 2T^2/(1-T^2) = 0
    st = two * T2 * (one + T2).inv() - one + two * T2 * (one - T2).inv()
    need(st == Q5(0), "not a stationary point")
    g2 = (one + T2) * (one + T2) * (T2 * (one - T2) * (one - T2)).inv()
    need(g2 == phi5, "minimum squared is not phi^5")
    return 2 * float(phi) ** -2.5


# ---------- 2. ellipsoid lower bounds ----------
def ellipsoid_bound(d, q, beta, claim):
    """A = q^2((1-beta) I + beta J), centre m = (q,...,q). Proves kappa_d >= claim."""
    v = 1 + (d - 1) * beta
    need(q > 0 and beta < 1 and v > 0 and 1 + (d - 2) * beta > 0, "A is not positive definite")
    need(1 - d * q >= 0 and d * q * q * v <= (1 - d * q) ** 2, "ellipsoid leaves the simplex")
    s = q * q * (1 - beta) * v / (1 + (d - 2) * beta)   # 1/(A^-1)_11
    need(4 * s >= claim ** 2, "claimed rate is too large")


# ---------- 3. regular-curve upper bounds ----------
def regular_bound(d, claim):
    """Prove tan(d u) + cot(u) >= 2/claim on (0, pi/2d), i.e. kappa_d <= claim."""
    L = 2 / claim
    re, im = [Fr(1)], [Fr(0)]                           # (1+iT)^d
    for _ in range(d):
        re, im = padd(re, pmul([Fr(0), Fr(1)], im), -1), padd(im, pmul([Fr(0), Fr(1)], re))
    T = [Fr(0), Fr(1)]
    p = padd(padd(pmul(T, im), re), pmul([Fr(0), L], re), -1)
    hi = Fr(math.ceil(math.tan(math.pi / 2 / d) * 10 ** 6), 10 ** 6)
    if d == 1:
        # tan u + cot u = (1+T^2)/T ; use T <-> 1/T symmetry
        hi = Fr(1)
    else:
        need(peval(re, hi) < 0, "interval does not reach pi/2d")
    need(covered([p], Fr(0), hi), "curve enters the window")


# ---------- 4. general curves (also --candidate) ----------
def curve_bound(poles, vectors):
    """Curve x(y) = sum_j a_j (1 + b_j y)/(b_j - y), y real. Returns proved bound kappa_d <= 2*cost."""
    b = [Fr(v) for v in poles]
    a = [[Fr(v) for v in w] for w in vectors]
    J, d = len(b), len(a[0])
    need(J == len(a) and J >= 2 and len(set(b)) == J and all(len(w) == d for w in a), "bad shape")
    need(all(any(x != 0 for x in w) for w in a), "zero vector")
    need(all(sum(w[i] for w in a) == 0 for i in range(d)), "vectors do not sum to zero")
    D = [Fr(1)]
    for v in b:
        D = pmul(D, [v, Fr(-1)])
    N = []
    for i in range(d):
        tot = [Fr(0)] * (J + 1)
        for j in range(J):
            t = pmul([a[j][i]], [Fr(1), b[j]])
            for k in range(J):
                if k != j:
                    t = pmul(t, [b[k], Fr(-1)])
            tot = padd(tot, t)
        N.append(tot)
    for flip in (False, True):                          # chart |y| <= 1, then y = 1/w with |w| <= 1
        DD = D[::-1] if flip else D
        NN = [n[::-1] if flip else n for n in N]
        D2 = pmul(DD, DD)
        polys = []
        for n in NN:
            nd = pmul(n, DD)
            polys.append(padd(nd, D2, -1))              # x_i >= 1
            polys.append(padd([-c for c in nd], D2, -1))  # x_i <= -1
        cuts = {Fr(-1), Fr(1)}
        for v in b:
            if flip and v == 0:
                continue
            w = 1 / v if flip else v
            if abs(w) < 1:
                cuts.add(w)
        cuts = sorted(cuts)
        for lo, hi in zip(cuts, cuts[1:]):
            need(covered(polys, lo, hi), "curve enters the window")
    return 2 * sum(max(Fr(0), max(w)) for w in a)


def regular_curve(d, scale, offset=0.137, digits=10 ** 5):
    """Rational version of the regular curve: poles alternate every pi/2d."""
    c = Fr(scale)
    b, a = [], []
    for k in range(2 * d):
        ang = offset + k * math.pi / (2 * d)
        b.append(Fr(round(digits / math.tan(ang)), digits))
        if k % 2 == 0:
            a.append([-c if i == k // 2 else Fr(0) for i in range(d)])
        else:
            a.append([c / d] * d)
    return b, a


# ---------- 5. the curve inequality on explicit functions ----------
def curve_points(d, n=20000):
    L = min(math.tan(d * u) + 1 / math.tan(u) for u in
            (math.pi / 2 / d * (k + .5) / 20000 for k in range(20000)))
    for k in range(n):
        t = math.pi * (k + .5) / n + 1e-7
        yield [-(math.tan(d * t) + 1 / math.tan(t - i * math.pi / d)) / L for i in range(d)], L


def ellipse_f(x, X, q, beta):
    d = len(x)
    s = q * q * (1 - beta) * (1 + (d - 1) * beta) / (1 + (d - 2) * beta)
    S = sum(x)
    Q = q * q * ((1 - beta) * sum(v * v for v in x) + beta * S * S)
    return abs(cmath.cos(X * cmath.sqrt(Q - s)))


def jensen_gap(d, X, f):
    """(average of log|f| over the curve) + X/L - log|f(0)|  must be >= 0."""
    tot = n = 0
    for x, L in curve_points(d):
        tot += math.log(max(f(x), 1e-300))
        n += 1
    return tot / n + X / L - math.log(f([0.0] * d))


# ---------- 6. smallest failure probability of the estimation version, finite N ----------
def estimation_failure(d, N, delta):
    """Smallest eigenvalue of 1 - (window operator) on all n with sum n_i <= N."""
    idx = [()]
    for _ in range(d):
        idx = [t + (k,) for t in idx for k in range(N + 1 - sum(t))]
    s = [delta / math.pi] + [math.sin(k * delta) / (math.pi * k) for k in range(1, N + 1)]
    m = len(idx)
    A = [[(1.0 if i == j else 0.0) - math.prod(s[abs(p - q)] for p, q in zip(idx[i], idx[j]))
          for j in range(i + 1)] for i in range(m)]
    for i in range(m):                                  # Cholesky in place
        Ai = A[i]
        for j in range(i):
            Aj = A[j]
            Ai[j] = (Ai[j] - sum(map(float.__mul__, Ai[:j], Aj[:j]))) / Aj[j]
        Ai[i] = math.sqrt(Ai[i] - sum(v * v for v in Ai[:i]))
    v = [1.0] * m
    lam = 0.0
    for _ in range(25):
        for i in range(m):
            v[i] = (v[i] - sum(map(float.__mul__, A[i][:i], v[:i]))) / A[i][i]
        for i in range(m - 1, -1, -1):
            v[i] /= A[i][i]
            vi = v[i]
            for j in range(i):
                v[j] -= A[i][j] * vi
        nrm = math.sqrt(sum(x * x for x in v))
        lam = 1 / nrm
        v = [x / nrm for x in v]
    return lam


UPPER = {1: Fr(1), 3: Fr(4502, 10000), 4: Fr(3662, 10000), 5: Fr(3112, 10000), 10: Fr(1842, 10000)}
LOWCLAIM = {3: Fr(4377, 10000), 4: Fr(3470, 10000), 5: Fr(2886, 10000), 10: Fr(1594, 10000)}
BETA = {3: Fr(-1695, 10000), 4: Fr(-1337, 10000), 5: Fr(-1, 9), 10: Fr(-619, 10000)}


def rational_q(d, beta):
    v = 1 + (d - 1) * beta
    return Fr(math.floor(10 ** 7 / (d + math.sqrt(d * v)) - 1), 10 ** 7)


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "--candidate":
        with open(sys.argv[2]) as fh:
            c = json.load(fh)
        try:
            k = curve_bound(c["poles"], c["vectors"])
        except Reject as e:
            print("REJECTED:", e)
            return 1
        d = len(c["vectors"][0])
        L = min(math.tan(d * u) + 1 / math.tan(u) for u in
                (math.pi / 2 / d * (j + .5) / 200000 for j in range(200000)))
        print(f"VALID: d = {d}, proved kappa_{d} <= {k} = {float(k):.8f}")
        print(f"conjectured value 2/L_{d} = {2 / L:.8f}:",
              "CONJECTURE DISPROVED" if float(k) < 2 / L - 1e-9 else "conjecture not contradicted")
        return 0
    if len(sys.argv) != 1:
        raise SystemExit(__doc__)

    print("1. Two phases, exact arithmetic in Q(sqrt5)")
    print(f"   PASS lower and upper bound coincide: kappa_2 = 2 phi^(-5/2) = {two_phases():.8f}")

    print("2. Lower bounds from ellipsoids (exact rational certificates)")
    ellipsoid_bound(1, Fr(1, 2), Fr(0), Fr(1))
    print("   PASS kappa_1 >= 1")
    for d in (3, 4, 5, 10):
        ellipsoid_bound(d, rational_q(d, BETA[d]), BETA[d], LOWCLAIM[d])
        print(f"   PASS kappa_{d} >= {float(LOWCLAIM[d]):.4f}   (separate probes: {1 / d:.4f})")

    print("3. Upper bounds from the regular curve (exact rational certificates)")
    for d in (1, 3, 4, 5, 10):
        regular_bound(d, UPPER[d])
        print(f"   PASS kappa_{d} <= {float(UPPER[d]):.4f}")

    print("4. General curve checker (the --candidate routine)")
    k = curve_bound([1, -1], [["1/2", "1/2"], ["-1/2", "-1/2"]])
    need(k == 1, "line curve")
    print("   PASS straight line, two poles, d = 2: kappa_2 <= 1")
    for d, sc in ((2, Fr(3004, 10000)), (3, Fr(2252, 10000)), (4, Fr(1832, 10000))):
        k = curve_bound(*regular_curve(d, sc))
        print(f"   PASS rounded regular curve, d = {d}: kappa_{d} <= {float(k):.4f}")

    print("5. Curve inequality tested on explicit functions, X = 12 (floating point)")
    for d, be in ((2, -(math.sqrt(5) - 2)), (3, -0.1695)):
        q = 1 / (d + math.sqrt(d * (1 + (d - 1) * be)))
        g = jensen_gap(d, 12.0, lambda x: ellipse_f(x, 12.0, q, be))
        need(g > -1e-2, "curve inequality violated")
        print(f"   PASS d = {d}, ellipsoid function: inequality holds within 0.01")
    mus = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (.5, .5, 0), (.2, .3, .4), (.1, .1, .1), (0, .6, .2)]
    cs = [1, -.7, .4, .9, -1.1, .6, .5, -.8]
    g = jensen_gap(3, 12.0, lambda x: abs(sum(c * cmath.exp(12j * sum(m * v for m, v in zip(mu, x)))
                                              for c, mu in zip(cs, mus))))
    need(g > -1e-2, "curve inequality violated")
    print(f"   PASS d = 3, eight-term exponential sum: slack {g:.2f}")

    print("6. Estimation version, smallest failure probability at finite N (floating point)")
    for d, N, de, ref in ((1, 20, 1.0, 7.261098e-9), (2, 10, 1.0, 1.6174821e-2), (3, 8, 1.0, None), (3, 12, 1.0, 4.4418826e-2)):
        p = estimation_failure(d, N, de)
        need(ref is None or abs(p / ref - 1) < 1e-5, "eigenvalue mismatch")
        print(f"   PASS d = {d}, N = {N:2d}, delta = {de}: {p:.5e}")

    print("7. Negative controls (each must be rejected)")
    b3, a3 = regular_curve(3, Fr(2252, 10000))
    bad = [list(w) for w in a3]
    bad[0][0] -= Fr(1, 100)
    tests = [
        ("d = 2 ellipse with a shifted tilt", lambda: two_phases(Fr(1, 1000))),
        ("claim kappa_3 >= 0.4378 from the ellipsoid", lambda: ellipsoid_bound(3, rational_q(3, BETA[3]), BETA[3], Fr(4378, 10000))),
        ("ellipsoid that leaves the simplex", lambda: ellipsoid_bound(3, Fr(23, 100), BETA[3], Fr(4377, 10000))),
        ("claim kappa_3 <= 0.4501 from the regular curve", lambda: regular_bound(3, Fr(4501, 10000))),
        ("claim kappa_4 <= 0.3661 from the regular curve", lambda: regular_bound(4, Fr(3661, 10000))),
        ("regular curve d = 3 shrunk by 0.2 percent", lambda: curve_bound(*regular_curve(3, Fr(22475, 100000)))),
        ("curve with one pole moved", lambda: curve_bound([b3[0] - Fr(3, 2)] + b3[1:], a3)),
        ("curve whose vectors do not sum to zero", lambda: curve_bound(b3, bad)),
    ]
    for name, t in tests:
        try:
            t()
        except Reject as e:
            print(f"   PASS rejected: {name} ({e})")
        else:
            raise SystemExit("negative control accepted: " + name)
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
