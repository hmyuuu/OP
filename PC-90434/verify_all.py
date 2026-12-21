#!/usr/bin/env python3
"""Exact certificates and finite regression checks for the QFT gate bound."""

from fractions import Fraction as F
from itertools import product
from math import ceil, comb, isqrt

if not __debug__:
    raise SystemExit("Run without -O or -OO.")


def check(condition, why):
    if not condition:
        raise ArithmeticError(why)


def reject(name, test):
    try:
        test()
    except ArithmeticError:
        print("Negative control rejected:", name)
        return
    raise ArithmeticError("negative control passed: " + name)


# Every operation in the certificate, including the quadrature, is rational.
Q = 10**15


def down(x):
    return F((x.numerator * Q) // x.denominator, Q)


def up(x):
    return -down(-x)


def root(x):
    x = F(x)
    k = isqrt((x.numerator * Q * Q) // x.denominator)
    return F(k, Q), F(k + 1, Q)


def asin(x, count=26):
    """Positive Taylor series. The next term bounds the tail after scaling."""
    check(0 <= x <= F(1, 2), "arcsine domain")
    term, total = x, F(0)
    for j in range(count):
        total += term
        term *= x*x * F((2*j + 1)**2, (2*j + 2)*(2*j + 3))
    return down(total), up(total + term/(1 - x*x))


PL, PU = (6*t for t in asin(F(1, 2), 32))


def angle_upper(corr_lo):
    # arccos(r) = 2 asin(sqrt((1-r)/2))
    return 2 * asin(root((1 - corr_lo)/2)[1])[1] / PL


def edge_lo(d, a):
    return (root(d-1)[0] + root(a-1)[0]) / root(d*a)[1]


def pair_lo(d, a, b):
    return ((root(a-1)[0] + root(b-1)[0]) / root(d-1)[1]
            + F(d-2, d-1)) / root(a*b)[1]


def h_four():
    m = 2048
    width = F(2, 3)
    lo = hi = F(0)
    for i in range(m):
        t = F(2*i+1, 3*m)
        al, au = asin(t/(1 + 2*t), 12)
        dl, du = root(1 - t*t)
        lo += down((PL/2 - au)/du)
        hi += up((PU/2 - al)/dl)
    # |(arccos(t/(1+2t)) / sqrt(1-t^2))''| <= 40.
    err = 40*width**3 / (24*m*m)
    lo, hi = lo*width/m - err, hi*width/m + err
    return F(5, 8)-3*hi/(PL*PL), F(5, 8)-3*lo/(PU*PU)


def constants():
    check(F("3.14159265") < PL < PU < F("3.14159266"), "pi")
    h_lo, h_hi = h_four()
    check(F(".3186602") < h_lo <= h_hi < F(".3186604"), "H")
    c_lo, c_hi = (h/(1-(F(1, 3)-h)/2) for h in (h_lo, h_hi))
    check(F(".321015") < c_lo < c_hi < F(".321016"), "C")
    check(1 + 1/c_hi > F("4.1151"), "main lower bound")
    print("Rational quadrature (2048 intervals): 0.3186602 < H < 0.3186604")
    print("0.321015 < C < 0.321016; 1 + 1/C > 4.1151")
    reject("1 + 1/C >= 4.1152",
           lambda: check(1 + 1/c_lo >= F("4.1152"), "coefficient too large"))
    check(angle_upper(edge_lo(3, 3)) < F(".10818"), "edge 33")
    check(angle_upper(edge_lo(3, 4)) < F(".13743"), "edge 34")
    # e(d,d)^2 = 4(d-1)/d^2. For d=4 the angle is exactly pi/6.
    d = 4
    check(F(4*(d-1), d*d) == F(3, 4), "squared 44 correlation")
    cubic_pairs = [F(".18644"), F(".21186"), F(".23607")]
    for a, b in product((3, 4), repeat=2):
        check(angle_upper(pair_lo(3, a, b)) < cubic_pairs[a+b-6], "cubic pair")
        if a == b == 4:
            check((2 + F(2, 3))/4 == F(2, 3), "quartic pair 44")
        else:
            check(pair_lo(4, a, b) >= F(2, 3)+F(8-a-b, 21), "quartic pair")
    check(1/(14*PU*root(5)[1]) > F(".01"), "quartic slope")
    check((F(1, 6) - F(".13743"))/2 >= F(".0146"), "edge slope")
    c3 = F(".155")
    transfer = F(".0106")
    check(c3 <= c_lo/2, "candidate coefficient")
    check(F(".01")+c_lo/2*F(".0046") >= transfer, "transfer at degree 4")
    rounded = [F(x) for x in (".14679", ".16010", ".17320", ".18609")]
    for m in range(4):
        b = ((3-m)*F(".10818")+m*F(".13743"))/2
        h = (F((3-m)*(2-m), 2)*cubic_pairs[0] + m*(3-m)*cubic_pairs[1]
             + F(m*(m-1), 2)*cubic_pairs[2])/4
        check(2*c3*b + (1-2*c3)*h <= rounded[m] <= c3 + m*transfer,
              "transfer at degree 3")
    check(F(1, 3)-2*F(1, 21)-6*F(1, 21)**2 > 0, "positive definite")
    check(F(2, 3)+F(2, 21)-F(8, 15) < F(1, 3)-F(2, 21), "partial correlation")
    pure = F(".13983")/(1-2*(F(".16227")-F(".13983")))
    check(1 + 1/(2*pure) > F("4.415"), "pure cubic")
    for d in (3, 4):
        for k in range(d//2 + 1, d+1):
            # Both sides are affine in C, so testing both endpoints suffices.
            for c4 in (c_lo, c_hi):
                fee = c3 if k <= 3 else c4
                target = 2*c3 if d == 3 else c4/2
                check(fee <= target*(k - F(d, 2)), "quota fee")
    print("All edge, neighbor, interpolation and degree-transfer bounds passed")
    print("Pure cubic specialization: coefficient > 4.415")


def finite_widths():
    for n, size, expected in ((128, 5, 244), (1024, 10, 2493), (4096, 16, 10808)):
        b = 3*(size-1)
        q, r = divmod(2*n, b)
        mean_abs = F(sum(comb(q, j)*abs(b*(2*j-q)+r)
                         for j in range(q+1)), 2**q)
        check(mean_abs**2 <= q*b*b + r*r <= 2*n*b, "weight second moment")
        bound = ceil(3*n - 1 - (2*n)//size - 2*mean_abs)
        check(bound == expected, "finite width bound")
        print("Finite bound for n = %d, L = %d: g - a >= %d" % (n, size, bound))


def mod_rank(mat, p):
    rows = [row[:] for row in mat]
    r = 0
    for j in range(len(rows[0])):
        piv = next((i for i in range(r, len(rows)) if rows[i][j] % p), None)
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        v = rows[r]
        inv = pow(v[j], p-2, p)
        for i in range(r+1, len(rows)):
            row = rows[i]
            a = row[j]*inv % p
            if a:
                for z in range(j, len(v)):
                    row[z] = (row[z]-a*v[z]) % p
        r += 1
        if r == len(rows):
            break
    return r


def qft_checks():
    p = 257
    check(all(p % i for i in range(2, isqrt(p)+1)), "prime modulus")
    count = 0
    for n in range(1, 6):
        N = 1 << n
        w = pow(3, 256//N, p)
        check(pow(w, N//2, p) == p-1, "primitive root")
        phase = [pow(w, i, p) for i in range(N)]
        # Construct the full Fourier tensor directly. Bit i of x is at 2i,
        # bit n-1-i of y at 2i+1. No factorization is used for the rank.
        values = []
        for z in range(N*N):
            x = sum(((z >> (2*i)) & 1) << i for i in range(n))
            y = sum(((z >> (2*i+1)) & 1) << (n-1-i) for i in range(n))
            values.append(phase[(x*y) % N])
        for mask in range(N*N):
            left, right, walk = [0], [0], [0]
            for i in range(n):
                pair = (mask >> (2*i)) & 3
                walk.append(walk[-1] + (pair & 1) + (pair >> 1) - 1)
            for j in range(2*n):
                sub = left if (mask >> j) & 1 else right
                sub += [z | (1 << j) for z in sub]
            expected = n-max(walk)+min(walk)
            mat = [[values[i+j] for j in right] for i in left]
            check(mod_rank(mat, p) == 1 << expected, "Fourier flattening")
            a = len(left).bit_length()-1
            check(2*expected >= min(a, 2*n-a), "small cut bound")
            count += 1
    print("Fourier ranks over F_257: all", count, "cuts for n = 1,...,5 passed")
    reject("constant phase in the one-bit transform",
           lambda: check(mod_rank([[1, 1], [1, 1]], p) == 2, "rank loss"))


def walk_checks(n, edges):
    """Direct nonbacktracking probabilities on the graph, without unfolding."""
    arcs = [(i, j) for u, v in edges for i, j in ((u, v), (v, u))]
    out = [[k for k, (u, _) in enumerate(arcs) if u == v] for v in range(n)]
    deg = [len(row) for row in out]
    comparisons = 0
    for r in (3, 8, 15):
        w = [i*(r+1-i) for i in range(1, r+1)]
        mass = sum(a*a for a in w)
        shifts = [F(sum(a*b for a, b in zip(w, w[h:])), mass) for h in (1, 2)]
        coeffs = []
        for v in range(n):
            walk = [F(int(u == v), deg[v]) for u, _ in arcs]
            probabilities = [F(0)]*n
            for a in w:
                nxt = [F(0)]*len(arcs)
                for j, (_, u) in enumerate(arcs):
                    probabilities[u] += walk[j]*F(a*a, mass)
                    for k in out[u]:
                        if k != (j ^ 1):
                            nxt[k] += walk[j]/(deg[u]-1)
                walk = nxt
            check(sum(probabilities) == 1, "walk mass")
            coeffs.append([root(x) for x in probabilities])

        def compare(u, v, bound_hi):
            # A rational lower enclosure of the measured inner
            # product. The examples below have strict slack.
            lo = sum(x[0]*y[0] for x, y in zip(coeffs[u], coeffs[v]))
            check(lo >= bound_hi, "folded walk comparison")

        for v, row in enumerate(out):
            d = deg[v]
            for j in row:
                u = arcs[j][1]
                a = deg[u]
                edge_hi = (root(d-1)[1]+root(a-1)[1])/root(d*a)[0]
                compare(v, u, shifts[0]*edge_hi)
                comparisons += 1
                for k in row:
                    if k >= j:
                        continue
                    z = arcs[k][1]
                    b = deg[z]
                    branches = (root(a-1)[1]+root(b-1)[1])/root(d-1)[0]
                    other = F(d-2, d-1)*(1-F(w[0]**2, mass))
                    compare(u, z, (branches*shifts[1]+other)/root(a*b)[0])
                    comparisons += 1
    return comparisons


def law_checks():
    # In each graph test every first signing, and every second signing
    # paired with its global negative. This covers arbitrary symmetric
    # second laws by taking mixtures.
    graphs = [
        (4, [(i, j) for i in range(4) for j in range(i)]),
        (5, [(i, j) for i in range(5) for j in range(i)]),
        (4, [(0, 0), (0, 1), (0, 2), (1, 2), (1, 3), (2, 3), (2, 3)]),
        (2, [(0, 1)] * 4),
    ]
    total = comparisons = 0
    for n, edges in graphs:
        degrees = [sum(e.count(i) for e in edges) for i in range(n)]
        check(set(degrees) <= {3, 4}, "sample degrees")
        comparisons += walk_checks(n, edges)

        def cut(bits):
            return sum(bits[i] != bits[j] for i, j in edges)

        for first in product((0, 1), repeat=n):
            k = [sum(e.count(i) for e in edges if first[e[0]] != first[e[1]])
                 for i in range(n)]
            candidates = [i for i in range(n) if 2*k[i] > degrees[i]]
            conflict = [(i, j) for i, j in edges
                        if i in candidates and j in candidates and first[i] != first[j]]
            for bits in product((0, 1), repeat=len(candidates)):
                second = dict(zip(candidates, bits))
                both = sum(cut([second[i] ^ s if i in second else first[i]
                                for i in range(n)]) for s in (0, 1))
                budget = 2*cut(first) - sum(2*k[i]-degrees[i] for i in candidates)
                budget += 2*sum(second[i] != second[j] for i, j in conflict)
                check(both <= budget, "simultaneous changes")
                total += 1
    print("Nonbacktracking edge and neighbor correlations:", comparisons, "passed")
    print("Exhaustive two-stage cut accounting:", total, "signing pairs passed")
    for d in (3, 4):
        for signs in product((-1, 1), repeat=d-2):
            j = signs.count(1)
            cost = [F(min(i, d-i), 2) for i in range(d+1)]
            diff = cost[j+2]+cost[j]-2*cost[j+1]
            target = F(-1, 2) if d == 3 else -(j == 1)
            check(diff == target, "Gaussian sign interpolation coefficient")
    for r in range(2, 33):
        w = [i*(r+1-i) for i in range(1, r+1)]
        mass = sum(a*a for a in w)
        check(30*mass == (r+1)**5-(r+1), "weight mass")
        for shift in (1, 2):
            gram = sum(a*b for a, b in zip(w, w[shift:]))
            check((mass-gram)*(r+1)**2 <= 5*shift**2*mass, "shift error")
    print("Discrete sign derivatives and polynomial weight identities passed")


if __name__ == "__main__":
    constants()
    finite_widths()
    qft_checks()
    law_checks()
    print("PASS")
