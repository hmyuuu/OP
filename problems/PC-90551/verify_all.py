#!/usr/bin/env python3
"""Exact finite tests of selected identities in the accompanying partial proof."""
from fractions import Fraction as F
from itertools import product
from math import comb, prod

if not __debug__:
    raise SystemExit("Optimization is disabled for verification. Run without -O.")


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def must_fail(name, test):
    try:
        test()
    except AssertionError:
        print("PASS negative control rejected |", name)
        return
    raise AssertionError("negative control unexpectedly passed: " + name)


def transpose(a):
    return list(map(list, zip(*a)))


def diag(d):
    return [[F(x) if i == j else F(0) for j in range(len(d))]
            for i, x in enumerate(d)]


def eye(n):
    return diag([1] * n)


def add(a, b):
    return [[x + y for x, y in zip(row, other)] for row, other in zip(a, b)]


def scale(x, a):
    return [[F(x) * y for y in row] for row in a]


def dot(*matrices):
    a = matrices[0]
    for b in matrices[1:]:
        check(len(a[0]) == len(b), "incompatible matrix dimensions")
        a = [[sum(x*y for x, y in zip(row, col)) for col in transpose(b)]
             for row in a]
    return a


def inv(a):
    n = len(a)
    x = [[F(v) for v in row] + unit for row, unit in zip(a, eye(n))]
    for j in range(n):
        k = next(k for k in range(j, n) if x[k][j])
        x[j], x[k] = x[k], x[j]
        x[j] = [v / x[j][j] for v in x[j]]
        for i in range(n):
            if i != j:
                x[i] = [u - x[i][j] * v for u, v in zip(x[i], x[j])]
    y = [row[n:] for row in x]
    check(dot(a, y) == eye(n), "inverse residual")
    return y


def compress(a, w):
    return dot(a, diag(w), transpose(a))


def resolvent_test():
    # Nonorthogonal, dependent columns, a tiny positive weight, and a zero weight.
    a = [[1, F(3, 5), 0, F(-3, 5), 1],
         [0, F(4, 5), 1, F(4, 5), 0]]
    w = [F(1, 3), F(2, 3), F(1, 2**50), 1-F(1, 2**50), F(0)]
    s = [1, 1, -1, -1, -1]
    cases = 0
    for root in [F(1, 3), F(1, 64)]:
        eta = root**2
        extended = a + scale(root, eye(len(w)))
        g = compress(extended, w)
        signed = compress(extended, [v*b for v, b in zip(w, s)])
        for t in [F(1, 2**65), F(1, 2**50), F(2, 7), F(1), F(2**17)]:
            r = inv(add(g, scale(t, eye(len(g)))))
            direct = [row[:2] for row in scale(t, dot(r, signed, r))[:2]]
            m = compress(a, [v/(t+eta*v) for v in w])
            n = compress(a, [b*t*v/(t+eta*v)**2 for v, b in zip(w, s)])
            h = inv(add(eye(2), m))
            check(direct == dot(h, n, h), "compressed resolvent")
            check(direct == transpose(direct), "Hermitian compression")
            for v in w:
                x = eta*v/t
                check(x/(1+x) == eta*v/(t+eta*v), "first coefficient")
                check(0 <= x/(1+x)**2 == eta*t*v/(t+eta*v)**2 <= F(1, 4),
                      "second coefficient")
            cases += 1
    print("PASS padded resolvent and coefficient identities |", cases, "cases")
    must_fail("missing right inverse", lambda: check(direct == dot(h, n), "sandwich"))


def cmul(a, b):
    return (a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0])


def conjugate(a):
    return (a[0], -a[1])


def pair_test():
    # Rotations of a rank-one density, mixed with its diagonal.
    droot = [F(x, 5) for x in [1, 2, 2, 4]]
    d = [x*x for x in droot]
    phases = [(1, 0), (0, 1), (-1, 0), (F(3, 5), F(-4, 5))]
    check(sum(d) == 1, "normalization")
    pairs = 0
    for visibility in [F(1), F(2, 5), F(0)]:
        total = F(0)
        for i, j in product(range(4), repeat=2):
            k = F(1) if i == j else visibility
            phase = cmul(phases[i], conjugate(phases[j]))
            re, im = (k*droot[i]*droot[j]*v for v in phase)
            den = d[i]+d[j]
            total += den/8
            px = F(1, 2)+re/den
            py = F(1, 2)-im/den
            pz = d[i]/den
            check(all(0 <= p <= 1 for p in [px, py, pz]), "control probabilities")
            root = droot[i]*droot[j]/den
            check(root**2 == pz*(1-pz), "ratio denominator")
            cr, ci = (2*px-1)/(2*root), (1-2*py)/(2*root)
            check(cr**2+ci**2 <= 1, "disk")
            check((cr*droot[i]*droot[j], ci*droot[i]*droot[j]) == (re, im),
                  "complex matrix reconstruction")
            if im:
                witness = (py, den, im)
            pairs += 1
        check(total == 1, "ordered-pair normalization")
    print("PASS interference reconstruction |", pairs, "ordered pairs in 3 states")
    py, den, im = witness
    must_fail("Pauli Y sign reversed",
              lambda: check((py-F(1, 2))*den == im, "Y sign"))


def signs_test():
    # Eight inputs on three bits, eight degree-at-most-three monomials.
    a = [F(v, 5) for v in (1, -2, 2, 4, 0, 0, 0, 0)]
    patterns = set()
    moments = F(0)
    for seed in range(256):
        signs = tuple((-1)**sum((seed >> j) & 1 for j in range(8) if j & i == j)
                      for i in range(8))
        patterns.add(signs)
        probabilities = []
        for u in range(8):
            v = sum(x*y*(-1)**bin(i & u).count("1")
                    for i, (x, y) in enumerate(zip(a, signs)))
            probabilities.append(v*v/8)
        check(sum(probabilities) == 1, "Hadamard norm")
        moments += sum(p*p for p in probabilities)
    check(len(patterns) == 256, "sign independence")
    avg = moments/256
    check(avg == (3-2*sum(v**4 for v in a))/8 <= F(3, 8), "fourth moment")
    print("PASS random sign flattening | 256 seeds, mean collision", avg)


def tv(p, q):
    return sum(abs(x-y) for x, y in zip(p, q))/2


def prefix_test():
    # A two-bit conditional label, including a zero-probability prefix.
    values = [F(i, 3) for i in range(4)]
    total = 0
    for a, b, c, x, y, z in product(values, repeat=6):
        p = [(1-a)*(1-b), (1-a)*b, a*(1-c), a*c]
        q = [(1-x)*(1-y), (1-x)*y, x*(1-z), x*z]
        check(tv(p, q) <= abs(a-x)+(1-a)*abs(b-y)+a*abs(c-z), "prefix bound")
        top = sorted(range(4), key=lambda j: -p[j])[:2]
        tail = 1-sum(p[j] for j in top)
        beta = F(1, 7)
        lost = sum(v for v, w in zip(p, q) if w < beta)
        check(lost <= tail+2*beta+tv(p, q), "routing loss")
        check(sum(min(beta, w) for w in q) <= 1, "routing contraction")
        for w in q:
            check(w*beta/max(beta, w) == beta*min(1, w/beta), "mask dilation")
        total += 1
    print("PASS conditional prefixes and routing |", total, "cases")


def entropy_test():
    # Formal logarithms of positive rationals as prime exponent vectors.
    def log_terms(coef, v, acc):
        if not coef:
            return
        check(v > 0, "log argument")
        for u, sign in [(v.numerator, 1), (v.denominator, -1)]:
            j = 2
            while u > 1:
                while u % j == 0:
                    acc[j] = acc.get(j, F(0)) + sign*coef
                    u //= j
                j += 1

    count = 0
    for p, q in product([F(i, 8) for i in range(9)], repeat=2):
        r = min(1-F(1, 64), max(F(1, 64), q))
        a = {}
        log_terms(p-q, (1-r)/r, a)
        for t, sign in [(p, -1), (q, 1)]:
            for x, y in [(t, r), (1-t, 1-r)]:
                log_terms(sign*x, x/y, a)
                log_terms(-sign*x, x, a)
        check(all(v == 0 for v in a.values()), "entropy gradient identity")
        count += 1
    # The two uniform slack checks use only rational upper/lower bounds.
    check(2*(F(3, 4)-F(1, 64))**2-F(3, 64)-F(1, 2) >= F(1, 8),
          "correlation slack")
    check(F(1, 2)+F(3, 32)+F(7, 32)+F(1, 8) < 1, "trace budget")
    print("PASS entropy identity with formal logarithms |", count, "pairs, slack bounds")


def hash_test():
    words = list(product((0, 1), repeat=3))
    matrices = list(product(words, repeat=2))
    def apply(rows, u):
        return tuple(sum(i*j for i, j in zip(row, u)) % 2 for row in rows)

    law = {u: prod(F(1, 4) if b else F(3, 4) for b in u) for u in words}
    check(sum(law.values()) == 1, "key law")
    collisions = {(u, v): 0 for u in words for v in words if u != v}
    decoded_mass = F(0)
    inequalities = 0
    for rows in matrices:
        t = {u: apply(rows, u) for u in words}
        for u, v in collisions:
            collisions[u, v] += int(t[u] == t[v])
        fibers = {y: [u for u in words if t[u] == y] for y in sorted(set(t.values()))}
        decode = {y: min(fiber, key=lambda u: (-law[u], u)) for y, fiber in fibers.items()}
        error = sum(law[u] for u in words if decode[t[u]] != u)
        decoded_mass += 1-error
        check(sum(F(1, 8) for _ in fibers) <= F(4, 8), "uniform guessing bound")
        # For each deterministic strategy, unrestricted fields have no effect.
        # Invalid outputs can only lower its acceptance.
        for choice in product(words, repeat=len(fibers)):
            answer = dict(zip(fibers, choice))
            accepted = sum(law[u] for u in words if answer[t[u]] == decode[t[u]])
            recovered = sum(law[u] for u in words if answer[t[u]] == u)
            check(accepted <= recovered+error, "acceptance versus recovery")
            inequalities += 1
    check(set(collisions.values()) == {len(matrices)//4}, "universal collision rate")
    print("PASS hash decoding | 64 matrices,", inequalities,
          "strategies, mean correctness", decoded_mass/len(matrices))
    must_fail("dropping the honest decoding error",
              lambda: check(decoded_mass == len(matrices), "decoding is not perfect"))


def one_sided_test():
    count = 0
    for g in [F(1), F(1, 4), F(1, 37)]:
        b = 16/g
        # Work in units of u. Cover both sides of all breakpoints.
        def phi(t):
            return min(1, t/b)*min(1, max(0, b*(t-1)))

        grid = sorted(set([F(0), 1/b, 1-1/b, F(1), 1+1/(2*b), 1+1/b,
                           1+2/b, b/2, b-1/b, b, b+1/b, 2*b, b**2]))
        for x, y in product(grid, repeat=2):
            diff = abs(phi(x)-phi(y))
            check(diff <= 2*abs(x-y), "linear weight error")
            check(x*diff <= 8*abs(x-y), "mass-weighted coefficient error")
        for x in grid:
            for v in [F(i, 64) for i in range(65)] + [1/b, 1/(2*b), 2/b]:
                lhs = phi(x)*(x*v*v-v)
                rhs = (x*v-min(x, 1))/b-x/b**2
                check(lhs >= rhs, "one-sided lower bound")
                count += 1
        for r in [1, 2, 19]:
            xi = g*g/(4096*r)
            check((11*g/16-1/b)/(r*b)-4*xi-g*g/(128*r) >= g*g/(64*r),
                  "one-sided margin")
    print("PASS one-sided coefficient and trace bounds |", count, "scalar cases")
    # With an unused label the unweighted trace sum need not reflect the true law.
    w = [F(1), F(0)]
    a = [F(0), F(1)]
    must_fail("unweighted trace estimate on a null label",
              lambda: check(sum(a) <= sum(p*q for p, q in zip(w, a)), "null label"))
    for c in [2, 4, 8]:
        for n in [2, 4, 8]:
            a = F(1, c)
            true_accept = sum(F(1, n)*a*a for _ in range(n))
            mixed_accept = n*a/(n*c)
            check(true_accept == mixed_accept == a*a, "boundary example")
    print("PASS one-sided boundary equality | 9 dimensions")


def walk_test():
    # The planar rotation (2 Pi - I)J and the normalized geometric sum.
    count = 0
    for x, y in [(F(-1), F(0)), (F(-3, 5), F(4, 5)), (F(0), F(1)),
                 (F(5, 13), F(12, 13)), (F(1), F(0))]:
        j = [[x, y], [y, -x]]
        w = dot(diag([1, -1]), j)
        check(dot(j, j) == eye(2) == dot(w, transpose(w)), "walk unitarity")
        prob = (1+x)/2
        for k in [1, 2, 8, 32]:
            for theta in [F(1, 16), F(1, 2)]:
                def f(v):
                    return max(0, v-theta)
                mean = sum(comb(k, i)*prob**i*(1-prob)**(k-i)*f(F(2*i, k)-1)
                           for i in range(k+1))
                check((mean-f(x))**2 <= F(1, k), "walk filter variance")
                count += 1
    for c in [F(2), F(10), F(201, 2)]:
        for m in [F(0), c/3, c]:
            d = (c-m)/(1+c)
            k = 128
            avg = sum(d**j for j in range(k))/k
            check((avg*k/(1+c))*(1+m) == 1-d**k, "inverse scale")
    print("PASS walk filter and truncated inverse |", count, "filter cases")


def main():
    resolvent_test()
    pair_test()
    signs_test()
    prefix_test()
    entropy_test()
    hash_test()
    walk_test()
    one_sided_test()
    print("All finite checks passed. The asymptotic security proof is mathematical.")


if __name__ == "__main__":
    main()
