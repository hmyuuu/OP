#!/usr/bin/env python3
"""Reproduce the finite certificates and tests accompanying the PC-5702 proof."""
import os
import sys

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[variable] = "1"

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product


class CheckFailure(Exception):
    pass


def check(condition, message):
    if not condition:
        raise CheckFailure(message)


def must_fail(name, test):
    try:
        test()
    except CheckFailure:
        print("PASS negative control (rejected):", name)
        return
    raise CheckFailure("negative control passed unexpectedly: " + name)


def ceildiv(a, b):
    return (a + b - 1) // b


def convolution(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out


def field_upper():
    # Probability units are 1/S. For a bin with left endpoint a/n,
    # exp(-a^2/(2*n^2)) <= (1+a^2/(2*n^2*2^18))^(-2^18).
    S, n, l = 10**16, 200, 18
    k = 13 * n // 2
    base = 2 * n * n * (1 << l)
    v = [0]
    for a in range(k):
        upper = ceildiv(S * base, base + a * a)
        for _ in range(l):
            upper = ceildiv(upper * upper, S)
        if a == k - 1:
            mass = ceildiv(4 * upper * n, 5 * a)
        else:
            mass = ceildiv(4 * upper, 5 * n)
        v.append(mass)
    check(sum(v) >= S and len(v) == k + 1, "bad bin masses")
    s = convolution(v, v)
    u = convolution(s, s)
    check(sum(s) == sum(v)**2 and sum(u) == sum(v)**4, "convolution")
    for j in range(len(u) - 2, -1, -1):
        u[j] += u[j + 1]
    numerator = sum(x * u[max(0, k - i)]**2 for i, x in enumerate(s))
    denominator = S**10  # two shared and two sets of four private variables
    check(25 * numerator < denominator, "insufficient bound at h=13/2")
    print("PASS z=6, h=13/2, grid=1/200, integer Gaussian upper sum")
    print("  b_6(13/2)^2 <=", str(ceildiv(numerator * 10**12,
                                           denominator)) + "/1000000000000")
    print("  25 times the upper sum <=", str(ceildiv(25 * numerator * 10**9,
                                                        denominator)) + "/1000000000 < 1")
    must_fail("same upper sum would certify a factor of 26",
              lambda: check(26 * numerator < denominator, "false numerical bound"))


# Elements of Q(sqrt(5)) as (a,b) denoting a+b*sqrt(5).
ZERO = (F(0), F(0))
ONE = (F(1), F(0))


def plus(x, y):
    return (x[0] + y[0], x[1] + y[1])


def times(x, y):
    a, b = x
    c, d = y
    return (a * c + 5 * b * d, a * d + b * c)


def ge(x, y):
    a, b = x[0] - y[0], x[1] - y[1]
    if b == 0:
        return a >= 0
    if b > 0:
        return a >= 0 or 5 * b * b >= a * a
    return a >= 0 and a * a >= 5 * b * b


def ring_weight(n, i, j):
    # rho=2, weight normalized to one at nearest neighbors.
    r = min(j - i, n - (j - i))
    if n == 5:
        return [None, ONE, (F(3, 2), F(-1, 2))][r]
    if n == 6:
        return [None, ONE, (F(1, 3), F(0)), (F(1, 4), F(0))][r]
    raise CheckFailure("unsupported ring")


def enumerate_degrees(n, z, relaxed, wrong_kernel=False):
    # Cut between n-1 and 0. First side starts at 0, second at n-1.
    # Last key slot counts edges from an odd ring's fixed vertex to side 1.
    half = n // 2
    fixed = half if n % 2 else None
    cap = [2 * z if relaxed and i == fixed else z for i in range(n)]
    table = {(0,) * (n + 1): ONE}
    for i, j in combinations(range(n), 2):
        crossing = i < half and j >= n - half
        w = ring_weight(n, i, j)
        if wrong_kernel and crossing and i != n - 1 - j:
            w = times(w, (F(100), F(0)))
        choices = z if relaxed and crossing else 1
        coefficients = [ONE]
        for m in range(1, choices + 1):
            coeff = times(coefficients[-1], w)
            coefficients.append((coeff[0] / m, coeff[1] / m))
        new = dict(table)
        for key, value in table.items():
            limit = min(choices, cap[i] - key[i], cap[j] - key[j])
            for m in range(1, limit + 1):
                out = list(key)
                out[i] += m
                out[j] += m
                if j == fixed and i < half:
                    out[n] += m
                k = tuple(out)
                new[k] = plus(new.get(k, ZERO), times(value, coefficients[m]))
        table = new
    return table


def reflection(n, z, wrong_kernel=False):
    half = n // 2
    simple = enumerate_degrees(n, z, False, wrong_kernel)
    relaxed = enumerate_degrees(n, z, True, wrong_kernel)
    sums = defaultdict(lambda: ZERO)
    for key, value in relaxed.items():
        sums[key[:-1]] = plus(sums[key[:-1]], value)
    checked = 0
    for key, val in simple.items():
        b, q = key[:-1], key[-1]
        left, right = b[:half], b[n-half:]
        middle1 = (2*q,) if n % 2 else ()
        middle2 = (2*(b[half]-q),) if n % 2 else ()
        r1 = left + middle1 + left[::-1]
        r2 = right[::-1] + middle2 + right
        check(ge(relaxed.get(key, ZERO), val), "relaxation inequality")
        check(ge(times(sums[r1], sums[r2]), times(val, val)),
              "reflection Cauchy-Schwarz failed")
        checked += 1
    if not wrong_kernel:
        check(checked > 10, "missing degree vectors")
        # Independent count of regular labelled graphs ignoring weights.
        edges = list(combinations(range(n), 2))
        regular_sum = ZERO
        count = 0
        for chosen in combinations(edges, n*z//2):
            degree = [0] * n
            for a, b in chosen:
                degree[a] += 1
                degree[b] += 1
            if degree == [z]*n:
                val = ONE
                for a, b in chosen:
                    val = times(val, ring_weight(n, a, b))
                regular_sum = plus(regular_sum, val)
                count += 1
        by_table = ZERO
        for key, val in simple.items():
            if key[:-1] == (z,)*n:
                by_table = plus(by_table, val)
        check(regular_sum == by_table, "regular graph weights")
        check(count == {(5, 2): 12, (6, 2): 70, (6, 3): 70}[(n, z)],
              "regular graph count")
        print("PASS reflection, N=%d z=%d: %d degree/split cases, %d regular graphs"
              % (n, z, checked, count))



SIGNS = tuple(product((-1, 1), repeat=2))


def collective(table):
    # Use the ordering of the four energies alone.
    gaps = []
    for t in (-1, 1):
        lo = (table[1, t], table[-1, -t])
        hi = (table[1, -t], table[-1, t])
        if max(lo) < min(hi):
            gaps.append(abs(lo[0] - lo[1]))
    check(len(gaps) <= 1, "ambiguous sector gap")
    return gaps[0] if gaps else None


def check_tables():
    total = 0
    for values in product(range(-4, 5), repeat=4):
        E = dict(zip(SIGNS, values))
        u = -sum(i * E[i, j] for i, j in SIGNS)
        v = -sum(j * E[i, j] for i, j in SIGNS)
        K = -sum(i * j * E[i, j] for i, j in SIGNS)
        # u,v,K are 4 times the effective fields and coupling.
        g = collective(E)
        check((g is not None) == (max(abs(u), abs(v)) < abs(K)),
              "effective coupling criterion")
        if g is not None:
            check(2*g == abs(u + (1 if K > 0 else -1)*v), "gap formula")
            for side in (0, 1):
                low = [min(E[pair] for pair in SIGNS if pair[side] == s)
                       for s in (-1, 1)]
                check(g == abs(low[1] - low[0]), "single-site gap")
        total += 1
    print("PASS collective criterion, root gaps and strict ties: %d energy tables" % total)


def check_classes():
    # Include arbitrary three-spin energy landscapes with degenerate minima.
    states = list(product((-1, 1), repeat=3))
    total = 0
    for values in product(range(3), repeat=8):
        low = min(values)
        gs = states[values.index(low)]
        gaps, minimizes = [], []
        for i in range(3):
            opposite = [a for a in range(8) if states[a][i] != gs[i]]
            constrained = min(values[a] for a in opposite)
            gaps.append(constrained - low)
            minimizes.append({a for a in opposite if values[a] == constrained})
        for i, j in combinations(range(3), 2):
            table = {}
            for state, e in zip(states, values):
                pair = (state[i], state[j])
                table[pair] = min(table.get(pair, e), e)
            g = collective(table)
            same = gaps[i] > 0 and gaps[j] > 0 and minimizes[i] == minimizes[j]
            check(same == (g is not None and g > 0), "positive class identity")
        total += 1
    print("PASS positive-gap classes: %d three-spin landscapes including ties" % total)


def component(z):
    size = z + 2
    edges = set()
    for base in (0, size):
        group = list(range(base, base + size))
        edges.update(combinations(group, 2))
        if z % 2 == 0:
            for u in group[::2]:
                edges.remove((u, u + 1))
            edges.remove((base, base + 2))
        else:
            edges.remove((base, base + 1))
            edges.remove((base, base + 2))
            for u in group[3::2]:
                edges.remove((u, u + 1))
    edges.add((0, size))
    if z % 2 == 0:
        edges.add((2, size + 2))
    return sorted(edges)


def verify_graph(z, edges):
    m = z + 2
    check(len(edges) == len(set(edges)), "repeated edge")
    adj = [set() for _ in range(2*m)]
    for i, j in edges:
        check(0 <= i < j < 2*m, "bad endpoints")
        adj[i].add(j)
        adj[j].add(i)
    check(all(len(neighbors) == z for neighbors in adj), "degree violation")
    seen = {0}
    for _ in range(2*m):
        seen.update(set().union(*(adj[v] for v in seen)))
    check(len(seen) == 2*m, "disconnected graph")
    check((0, m) in edges and sum(i < m <= j for i, j in edges) == 2 - z % 2,
          "wrong bridges")


def check_witness(z):
    m = z + 2
    n = 2 * m
    edges = component(z)
    verify_graph(z, edges)
    # First Hamiltonian h=1. A balanced planted vector gives an atom.
    tau = (1,) * m + (-1,) * m
    bonds = [(i, j, (n+1)*tau[i]*tau[j]) for i, j in edges]
    # Second Hamiltonian h=64*z. All spectator bonds zero except one
    # incident to 0. The free bond equals 1 and the pair gap should be 2.
    h = 64*z
    x = next(j for i, j in edges if i == 0 and j != m)
    A, P = {}, {}
    ground = -len(edges)*(n+1)
    count = 0
    for sigma in product((-1, 1), repeat=n):
        pair = (sigma[0], sigma[m])
        mag = sum(sigma)
        ea = -sum(J*sigma[i]*sigma[j] for i, j, J in bonds) - mag
        ep = 4*h*sigma[0]*sigma[m] - sigma[0]*sigma[x] - h*mag
        A[pair] = min(ea, A.get(pair, ea))
        P[pair] = min(ep, P.get(pair, ep))
        check(ea >= ground, "unexpected lower energy")
        if ea == ground:
            count += 1
            check(sigma == tau or sigma == tuple(-s for s in tau),
                  "unintended minimizing configuration")
    check(count == 2 and collective(A) == 0, "atom witness")
    check(collective(P) == 2, "positive-bin witness")
    print("PASS isolated component, z=%d: %d spins, %d states, gaps 0 and 2"
          % (z, n, 2**n))


def main():
    check(sys.flags.optimize == 0, "run with optimization disabled")
    field_upper()
    for n, z in ((5, 2), (6, 2), (6, 3)):
        reflection(n, z)
    must_fail("non-reflection-positive crossing weights",
              lambda: reflection(6, 2, wrong_kernel=True))
    check_tables()
    check_classes()
    for z in range(2, 7):
        check_witness(z)
    must_fail("missing bridge in degree-six witness",
              lambda: verify_graph(6, [e for e in component(6) if e != (2, 10)]))
    print("All finite checks passed. The general graph and gap bounds use the written proof.")


if __name__ == "__main__":
    main()
