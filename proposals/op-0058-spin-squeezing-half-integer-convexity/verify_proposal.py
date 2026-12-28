#!/usr/bin/env python3
"""Exact benchmark checks for the half-integer extreme-spin-squeezing convexity problem.

Python standard library only, one thread, no files, no network.

    E(c,lam) = lowest eigenvalue of (Jx-c)^2 - lam*Jz,   e(lam) = min over real c of E(c,lam)
    G_J(X) = F_J(sqrt X) is convex  <=>  s -> e(sqrt s) is convex   (proof in proposal.md)

In the Jx basis the matrix is tridiagonal: diagonal (m-c)^2, squared off-diagonals
s*(J(J+1)-m(m+1))/4 with s = lam^2.  Floating point only PROPOSES bounds.  Every accepted
bound L <= e <= U is certified in rational arithmetic:
  * E(c) <= U  iff some leading principal minor of M(c)-U is <= 0 (Sylvester);
  * E(c) > L for ALL real c, if M(0)-L is positive definite and det(M(c)-L), an even
    polynomial in c, has no root with c^2 >= 0 (Sturm count).
The finite checks are NOT a proof for all J, nor for all s at one J.

Usage:  python3 -I verify_proposal.py
        python3 -I verify_proposal.py --counterexample J s1 s2 s3     (rationals, s1<s2<s3)
The second form exits 0 only if it certifies that e(sqrt s) is NOT convex on the triple,
which would disprove the conjecture for that J.
"""
import math
import sys
from fractions import Fraction as Q

PASSED = 0


def check(name, ok, detail=""):
    global PASSED
    if not ok:
        raise SystemExit("FAIL  " + name + "  " + detail)
    PASSED += 1
    print("PASS  " + name + ("  [" + detail + "]" if detail else ""))


# ---------- spin data ----------
def spin(J):
    n = int(2 * J) + 1
    m = [Q(-J) + k for k in range(n)]
    w = [(J * (J + 1) - m[k] * (m[k] + 1)) / 4 for k in range(n - 1)]
    return m, w


# ---------- polynomials, coefficient lists, lowest degree first ----------
def trim(p):
    while p and p[-1] == 0:
        p.pop()
    return p


def padd(a, b, k=Q(1)):
    r = [Q(0)] * max(len(a), len(b))
    for i, x in enumerate(a):
        r[i] += x
    for i, x in enumerate(b):
        r[i] += k * x
    return trim(r)


def pmul(a, b):
    if not a or not b:
        return []
    r = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] += x * y
    return trim(r)


def primitive(p):
    """Positive rescaling to coprime integers (keeps signs)."""
    if not p:
        return p
    den = math.lcm(*(x.denominator for x in p))
    z = [int(x * den) for x in p]
    g = math.gcd(*z)
    return [Q(x // g) for x in z]


def prem(a, b):
    a = a[:]
    while len(a) >= len(b):
        f, d = a[-1] / b[-1], len(a) - len(b)
        for i, y in enumerate(b):
            a[i + d] -= f * y
        a.pop()
        trim(a)
    return a


def roots_nonneg(p):
    """Number of distinct real roots in [0, infinity), by Sturm's theorem."""
    p = trim(p[:])
    zero = 0
    while p[0] == 0:
        p, zero = p[1:], 1
    seq = [primitive(p), primitive(trim([i * x for i, x in enumerate(p)][1:]))]
    while seq[-1]:
        seq.append(primitive([-x for x in prem(seq[-2], seq[-1])]))
    seq.pop()

    def changes(v):
        v = [x for x in v if x]
        return sum((x > 0) != (y > 0) for x, y in zip(v, v[1:]))
    return zero + changes([q[0] for q in seq]) - changes([q[-1] for q in seq])


# ---------- certified bounds ----------
def positive_definite(diag, off2):
    a, b = Q(1), diag[0]
    if b <= 0:
        return False
    for k in range(1, len(diag)):
        a, b = b, diag[k] * b - off2[k - 1] * a
        if b <= 0:
            return False
    return True


def upper_ok(J, s, c, U):
    m, w = spin(J)
    return not positive_definite([(x - c) ** 2 - U for x in m], [s * x for x in w])


def det_in_c2(J, s, L):
    m, w = spin(J)
    a, b = [Q(1)], trim([m[0] ** 2 - L, -2 * m[0], Q(1)])
    for k in range(1, len(m)):
        d = trim([m[k] ** 2 - L, -2 * m[k], Q(1)])
        a, b = b, padd(pmul(d, b), a, -s * w[k - 1])
    if any(b[i] != 0 for i in range(1, len(b), 2)):
        raise ArithmeticError("determinant is not even in c")
    return b[::2]


def lower_ok(J, s, L):
    m, w = spin(J)
    return (positive_definite([x * x - L for x in m], [s * x for x in w])
            and roots_nonneg(det_in_c2(J, s, L)) == 0)


# ---------- floating-point proposer ----------
def fE(J, s, c):
    m, w = spin(J)
    d = [(float(x) - c) ** 2 for x in m]
    o = [float(s) * float(x) for x in w]
    r = 2 * math.sqrt(max(o))
    lo, hi = min(d) - r, min(d)
    for _ in range(60):
        mid = (lo + hi) / 2
        q, ok = d[0] - mid, True
        for k in range(1, len(d)):
            if q <= 0:
                ok = False
                break
            q = d[k] - mid - o[k - 1] / q
        if ok and q > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def propose(J, s):
    top, n = min(float(J), 3.0), 48
    v = [(fE(J, s, top * i / n), top * i / n) for i in range(n + 1)]
    c = min(v)[1]
    lo, hi = max(c - top / n, 0.0), min(c + top / n, top)
    g = (math.sqrt(5) - 1) / 2
    for _ in range(38):
        a, b = hi - g * (hi - lo), lo + g * (hi - lo)
        if fE(J, s, a) < fE(J, s, b):
            hi = b
        else:
            lo = a
    return min(min(v), (fE(J, s, (lo + hi) / 2), (lo + hi) / 2))


EPS = Q(1, 10 ** 9)


def bracket(J, s):
    e, c = propose(J, s)
    c, e = Q(round(c * 10 ** 7), 10 ** 7), Q(round(e * 10 ** 13), 10 ** 13)
    L, U = e - EPS, e + EPS
    if not upper_ok(J, s, c, U):
        raise SystemExit("FAIL  upper bound J=%s s=%s" % (J, s))
    if not lower_ok(J, s, L):
        raise SystemExit("FAIL  lower bound J=%s s=%s" % (J, s))
    return L, U, c


def strictly_convex(s, lower, upper):
    """Certify f(s1) < chord for three abscissae, from lower and upper bounds."""
    t = (s[2] - s[1]) / (s[2] - s[0])
    return upper[1] < t * lower[0] + (1 - t) * lower[2]


def violates(s, lower, upper):
    t = (s[2] - s[1]) / (s[2] - s[0])
    return lower[1] > t * upper[0] + (1 - t) * upper[2]


def counterexample(J, S):
    if (2 * J).denominator != 1 or (2 * J) % 2 != 1 or J < Q(3, 2) or not 0 < S[0] < S[1] < S[2]:
        return False
    B = [bracket(J, s) for s in S]
    return violates(S, [b[0] for b in B], [b[1] for b in B])


def main():
    half = Q(1, 2)
    tiny = Q(1, 10 ** 12)

    print("--- A. Solvable benchmarks")
    for lam in (Q(1, 5), Q(1, 2), Q(9, 10)):
        s = lam * lam
        # det(M(c)+s/4) is a perfect square in c^2 with root c^2=(1-s)/4: value attained, never crossed
        d = det_in_c2(half, s, -s / 4)
        r = (1 - s) / 4
        check("J=1/2, lambda=%s: e = -lambda^2/4 exactly" % lam,
              d == [r * r, -2 * r, Q(1)] and lower_ok(half, s, -s / 4 - tiny))
    for lam, X in ((Q(2, 3), Q(4, 5)), (Q(6, 5), Q(12, 13)), (Q(3, 8), Q(3, 5))):
        root = 2 * lam / X                                  # sqrt(1+4 lam^2)
        y = {Q(4, 5): Q(3, 5), Q(12, 13): Q(5, 13), Q(3, 5): Q(4, 5)}[X]   # sqrt(1-X^2)
        e, F = (1 - root) / 2, (1 - y) / 2
        ok = (root ** 2 == 1 + 4 * lam ** 2 and y ** 2 == 1 - X ** 2 and F - lam * X == e
              and upper_ok(Q(1), lam ** 2, Q(0), e) and lower_ok(Q(1), lam ** 2, e - tiny))
        check("J=1, lambda=%s: F_1(%s) = %s, optimum at c=0" % (lam, X, F), ok)

    print("--- B. Small-lambda coefficient  e ~ -lambda^2 (J(J+1)/2 - 1/8), half-integer J")
    for J in (Q(3, 2), Q(5, 2), Q(7, 2), Q(9, 2)):
        m, w = spin(J)
        i = m.index(half)
        coeff = w[i] + w[i - 1]                              # both gaps equal 1 at c=1/2
        others = [(w[k] if k < len(w) else 0) + (w[k - 1] if k else 0) for k in range(len(m))]
        s = Q(1, 10 ** 6)
        L, U = -coeff * s - 40 * J ** 4 * s * s, -coeff * s + 40 * J ** 4 * s * s
        check("J=%s: coefficient %s" % (J, coeff),
              coeff == J * (J + 1) / 2 - Q(1, 8) == max(others)
              and lower_ok(J, s, L) and upper_ok(J, s, half, U))

    print("--- C. Certified strict convexity of s -> e(sqrt s) on a finite grid")
    grid = [Q(k, 4) for k in (1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 16, 24)]   # lambda*J
    for J in (Q(3, 2), Q(5, 2), Q(7, 2), Q(9, 2)):
        S = [(g / J) ** 2 for g in grid]
        B = [bracket(J, s) for s in S]
        good = [strictly_convex(S[i:i + 3], [b[0] for b in B[i:i + 3]], [b[1] for b in B[i:i + 3]])
                for i in range(len(S) - 2)]
        broken = sum(b[2] > Q(1, 1000) for b in B)
        check("J=%s: %d brackets of width 2e-9, %d consecutive triples" % (J, len(B), len(good)),
              all(good) and 0 < broken < len(B),
              "%d grid points on the c>0 branch, %d at c=0" % (broken, len(B) - broken))

    print("--- D. Negative controls: each false claim must be rejected")
    J, s = Q(3, 2), Q(1, 25)
    L, U, c = bracket(J, s)
    check("lower bound raised above the minimum is rejected", not lower_ok(J, s, U + Q(1, 10 ** 6)))
    check("upper bound pushed below the minimum is rejected", not upper_ok(J, s, c, L - Q(1, 10 ** 6)))
    m, w = spin(J)
    wrong = U + Q(1, 10)
    check("forcing <Jx>=0 at J=3/2 misses the optimum by more than 1/10",
          positive_definite([x * x - wrong for x in m], [s * x for x in w])
          and not lower_ok(J, s, wrong))
    S = [Q(1, 10), Q(2, 10), Q(3, 10)]
    v = [-x / 4 for x in S]
    check("strict convexity at J=1/2 is rejected (e is linear in s)", not strictly_convex(S, v, v))
    # NJP reports that F_J(X^(1/alpha)) is not convex for alpha > 2.  Exact alpha=3 example, J=1/2.
    x = [Q(0), Q(1, 10), Q(1, 5)]
    check("exponent alpha=3 is not convex at J=1/2",
          violates([a ** 3 for a in x], [a * a / 2 for a in x], [a * a / 2 for a in x]))
    # A tridiagonal matrix without SU(2) weights: diagonal 0,1,1 and off-diagonal^2 s, 50 s.
    # det(M-E) = -E(1-E)^2 + E*50 s - (1-E) s.
    diag, off = [Q(0), Q(1), Q(1)], [Q(1), Q(50)]
    S = [Q(1, 1000), Q(5, 1000), Q(9, 1000)]
    lo, up = [], []
    for t in S:
        a, b = Q(-10), Q(0)
        for _ in range(50):
            mid = (a + b) / 2
            if positive_definite([d - mid for d in diag], [t * o for o in off]):
                a = mid
            else:
                b = mid
        lo.append(a)
        up.append(b)
    check("generic tridiagonal matrix violates convexity, so the property is not automatic",
          violates(S, lo, up) and not strictly_convex(S, lo, up))

    check("counterexample mode refuses a triple that satisfies convexity",
          not counterexample(Q(3, 2), [Q(1, 10), Q(2, 5), Q(1)]))
    check("counterexample mode refuses an integer spin and an unordered triple",
          not counterexample(Q(2), [Q(1, 10), Q(2, 5), Q(1)])
          and not counterexample(Q(3, 2), [Q(1), Q(2, 5), Q(1, 10)]))

    print("\nALL %d CHECKS PASSED" % PASSED)
    print("Scope: finite certified benchmarks only. The question for every half-integer J is not decided.")


if __name__ == "__main__":
    if len(sys.argv) == 1:
        main()
    elif len(sys.argv) == 6 and sys.argv[1] == "--counterexample":
        found = counterexample(Q(sys.argv[2]), [Q(a) for a in sys.argv[3:]])
        print("COUNTEREXAMPLE CERTIFIED" if found else "NOT A CERTIFIED COUNTEREXAMPLE")
        sys.exit(0 if found else 1)
    else:
        sys.exit(__doc__)
