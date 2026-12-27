#!/usr/bin/env python3
"""Exact, offline finite certificates for PC-305. Run with standard Python 3.8+."""
import os
import sys

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[variable] = "1"

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import gcd


class CertificateError(Exception):
    pass


def check(test, description):
    if not test:
        raise CertificateError(description)


def reject_bad(name, func, *args):
    try:
        func(*args)
    except CertificateError as exc:
        print("Negative control rejected ({}) | {}".format(name, exc))
        return
    raise CertificateError("accepted bad certificate " + name)


G = range(16)
ALL = (1 << 16) - 1


def size(mask):
    return bin(mask).count("1")


def members(mask):
    return tuple(i for i in G if mask & (1 << i))


def bits(indices):
    return sum(1 << i for i in set(indices))


def contained(x, y):
    return (x & y) == x


def comm(i, j):
    return -1 if i and j and i != j else 1


def h(i, j):
    return comm(i // 4, j // 4) * comm(i % 4, j % 4)


H = [[h(i, j) for j in G] for i in G]
# Negative eigenvalue locations of the partial transpose of a Bell projector,
# after relabeling each output Bell index by the singlet shift.
CROSS = [bits(j for j in G if (i // 4 == j // 4) ^ (i % 4 == j % 4))
         for i in G]


def ppt_uniform(s):
    return all(2 * size(s & c) <= size(s) for c in CROSS)


def verify_frame():
    for i, j in product(G, repeat=2):
        check(sum(H[i][k] * H[k][j] for k in G) == 16 * (i == j), "H square")
        for k in G:
            check(H[i][j ^ k] == H[i][j] * H[i][k], "bicharacter")
    # Check also the signs in the crossing rule using the swap eigenvalue
    # on Bell states. The antisymmetric Bell state has label 2 (Y).
    for i, j in product(G, repeat=2):
        u = i ^ j ^ 10
        sign = (-1 if u // 4 == 2 else 1) * (-1 if u % 4 == 2 else 1)
        check(sign == 1 - 2 * ((CROSS[i] >> j) & 1), "PPT crossing")


def pauli_action(label, state):
    """Computational basis action as (output label, exponent of i modulo 4)."""
    out = phase = 0
    for p, b in ((label // 4, state // 2), (label % 4, state % 2)):
        out = 2*out + (b ^ int(p in (1, 2)))
        phase += int(p == 2) + 2*b*int(p in (2, 3))
    return out, phase % 4


def verify_phases():
    # Check the step that simultaneously underlies the environment untwisting
    # and the swap contraction, including the imaginary entries of Y.
    for j, a, b in product(G, G, range(4)):
        r, e = pauli_action(j, b)
        t, f = pauli_action(a, r)
        out, g = pauli_action(j, t)
        target, phase = pauli_action(a, b)
        check(out == target and (e + f + g - phase) % 4 == (2 if H[j][a] < 0 else 0),
              "Pauli conjugation phases")


def verify_filter(s, rays):
    check(s in rays and size(s) == 6, "filter needs a sextet")
    labels = members(s)
    # For diagonal Y compute Y^2, X^{-2} and N'(I) on basis populations.
    y2 = (4, 1, 1, 1)
    out = [F(0)] * 4
    for b in range(4):
        targets = [pauli_action(j, b)[0] for j in labels]
        norm = F(sum(y2[t] for t in targets), len(labels))
        check(norm == (F(5, 2) if b == 1 else F(3, 2)), "normalizing filter")
        for t in targets:
            out[t] += y2[t] / (norm * len(labels))
    check(sum(out) == 4 and out[0] == F(32, 15), "nonunital filtered example")
    print("Filtered PPT example | first diagonal entry of image of I is 32/15")


def extreme_rays():
    """Intersect the orthant with all 16 PPT halfspaces by double description.

    Keys are primitive integer rays. Each value is the bitset of tight
    inequalities, first the coordinates, then the added PPT inequalities.
    """
    rays = {tuple(int(i == j) for i in G): ALL ^ (1 << j) for j in G}
    for step, cross in enumerate(CROSS):
        c = members(cross)
        score = {v: sum(v) - 2 * sum(v[i] for i in c) for v in rays}
        plus = [v for v in rays if score[v] > 0]
        minus = [v for v in rays if score[v] < 0]
        flag = 1 << (16 + step)
        new = {v: z | (flag if score[v] == 0 else 0)
               for v, z in rays.items() if score[v] >= 0}
        for v, w in product(plus, minus):
            common = rays[v] & rays[w]
            if size(common) < 14:
                continue
            if any(u != v and u != w and contained(common, z)
                   for u, z in rays.items()):
                continue
            a = [score[v] * y - score[w] * x for x, y in zip(v, w)]
            divisor = 0
            for x in a:
                divisor = gcd(divisor, x)
            check(divisor > 0, "zero cut ray")
            ray = tuple(x // divisor for x in a)
            tight = common | flag
            check(ray not in new or new[ray] == tight, "active set conflict")
            new[ray] = tight
        rays = new
    check(all(set(v) <= {0, 1} for v in rays), "nonuniform extreme ray")
    result = sorted(bits(i for i in G if v[i]) for v in rays)
    check(Counter(map(size, result)) == {4: 60, 6: 192}, "extreme rays")
    return result


def verify_rays(rays):
    for s in rays:
        labels = members(s)
        check(ppt_uniform(s), "non-PPT vertex")
        for a in G:
            lhs = sum(H[i][a ^ i] for i in labels if (a ^ i) in labels)
            rhs = sum(H[a][i] for i in labels)
            check(lhs == rhs, "transpose simulator")
        if len(labels) == 4:
            d = [i ^ labels[0] for i in labels]
            check(all(i ^ j in d and H[i][j] == 1 for i, j in product(d, repeat=2)),
                  "noncommuting translated quartet")


def verify_signs(s, y, x, z, u, v):
    check(H[x][z] == -1, "commuting generators")
    check(u in (-1, 1) and v in (-1, 1), "non-sign")
    check(s & bits([y, y ^ x, y ^ z, y ^ x ^ z]) == 1 << y, "non-singleton")
    for j in members(s):
        check(H[j][y] == (u * H[j][y ^ x] + v * H[j][y ^ z]
                           - u * v * H[j][y ^ x ^ z]), "false row identity")


def activation_masks():
    # For a given singleton and dual coset, generate all subsets of the
    # largest possible support that retain the singleton. All inherit (5).
    yes = {}
    for x, z in combinations(G, 2):
        if H[x][z] != -1:
            continue
        for u, v in product((1, -1), repeat=2):
            allowed = bits(j for j in G if H[j][x] != -u or H[j][z] != -v)
            for y in members(allowed):
                free = allowed & ~bits([y, y ^ x, y ^ z, y ^ x ^ z])
                largest = free | (1 << y)
                cert = (y, x, z, u, v)
                verify_signs(largest, *cert)
                subset = free
                while True:
                    yes.setdefault(subset | (1 << y), cert)
                    if not subset:
                        break
                    subset = (subset - 1) & free
    return yes


def orbit(s):
    # Arbitrary permutations of single-qubit Paulis are realized up to
    # phase by translations and Clifford permutations. Include factor swap.
    labels = members(s)
    for a, b in product(permutations(range(4)), repeat=2):
        yield bits(4 * a[i // 4] + b[i % 4] for i in labels)
        yield bits(4 * b[i % 4] + a[i // 4] for i in labels)


SPECIAL = (0, 1, 2, 3, 4, 5, 6, 8, 9, 10, 15)
AMPLITUDES = (-1, 1, 1, 2, -1, 1, 1, -1, 1, 1, -1)
RESIDUAL = [(1, 2, 5, 6), (0, 2, 8, 10), (0, 6, 9, 15),
            (4, 5, 8, 9), (1, 4, 10, 15)]


def verify_special(quartets, amplitudes):
    check(len(amplitudes) == len(SPECIAL), "bad length")
    d = dict(zip(SPECIAL, amplitudes))
    for i in G:
        check(sum(H[i][j] * d[j] for j in d) == -4 * d.get(i, 0),
              "failed swap eigenvector")
    check(all(bits(z) in quartets for z in RESIDUAL), "bad residual quartet")
    for j in G:
        check(2 * d.get(j, 0)**2 + 3 * sum(j in z for z in RESIDUAL)
              == 8 * (j in SPECIAL), "bad AD decomposition")
    special = set(orbit(bits(SPECIAL)))
    check(len(special) == 96 and all(ppt_uniform(s) for s in special), "rank 11 orbit")
    return special


def quartet_cover(s, quartets):
    """Phase I simplex, then check the exact nonnegative decomposition afresh."""
    cols = [z for z in quartets if contained(z, s)]
    rows = members(s)
    m = len(cols)
    # Append artificial variables, initially basic. Maximize minus their sum.
    a = [[F((z >> i) & 1) for z in cols] + [F(int(i == j)) for j in rows] + [F(1)]
         for i in rows]
    basis = [m + i for i in range(len(rows))]
    while True:
        col = next((c for c in range(m + len(rows))
                    if sum(r[c] for j, r in zip(basis, a) if j >= m) > (c >= m)), None)
        if col is None:
            break
        _, _, pivot = min((r[-1] / r[col], j, i)
                          for i, (j, r) in enumerate(zip(basis, a)) if r[col] > 0)
        basis[pivot] = col
        a[pivot] = [x / a[pivot][col] for x in a[pivot]]
        for i, r in enumerate(a):
            if i != pivot and r[col]:
                a[i] = [x - r[col] * y for x, y in zip(r, a[pivot])]
    coeffs = [(cols[j], r[-1]) for j, r in zip(basis, a) if j < m]
    check(all(z in quartets and w >= 0 for z, w in coeffs), "negative cover weight")
    for i in G:
        check(sum(w for z, w in coeffs if z & (1 << i)) == ((s >> i) & 1),
              "incorrect fractional cover")


EXPECTED = {
    # EB only, all activate, both behaviors, uniform PPT, uniform activate
    4: (60, 0, 0, 60, 0),
    5: (0, 0, 0, 0, 0),
    6: (120, 192, 0, 312, 192),
    7: (960, 1920, 0, 0, 0),
    8: (1110, 7200, 0, 2550, 1440),
    9: (160, 4320, 5760, 160, 0),
    10: (16, 960, 6912, 4768, 960),
    11: (0, 0, 4368, 1056, 0),
    12: (0, 0, 1820, 1820, 0),
    13: (0, 0, 560, 560, 0),
    14: (0, 0, 120, 120, 0),
    15: (0, 0, 16, 16, 0),
    16: (0, 0, 1, 1, 0),
}


def covered_sets(generators):
    # Nonempty unions. All summands can be given strictly positive weights.
    out = {0}
    for g in generators:
        out.update([s | g for s in out])
    out.remove(0)
    return out


def classify(rays, quartets, special, yes):
    sixes = [z for z in rays if size(z) == 6]
    possible = covered_sets(rays)
    admits_ad = covered_sets(quartets + sorted(special))
    check(admits_ad <= possible, "AD support infeasible")
    check(not admits_ad.intersection(yes), "positive and AD certificates conflict")
    check(admits_ad | (possible & yes.keys()) == possible, "unresolved support")
    check(all(s in yes for s in sixes), "unverified sextet")
    counts = {r: [0] * 5 for r in range(4, 17)}
    uniform_eb = set()
    for s in range(1, ALL + 1):
        uniform = ppt_uniform(s)
        check(not uniform or s in possible, "missing uniform support")
        if s not in possible:
            continue
        row = counts[size(s)]
        has_six = any(contained(z, s) for z in sixes)
        if s in yes:
            check(has_six, "activating support has no sextet")
            verify_signs(s, *yes[s])
            row[1] += 1
        elif has_six:
            row[2] += 1
        else:
            row[0] += 1
        if uniform:
            row[3] += 1
            if s in yes:
                row[4] += 1
            elif s not in special:
                uniform_eb.add(s)
    pending = uniform_eb.copy()
    nreps = 0
    while pending:
        s = min(pending)
        quartet_cover(s, quartets)
        eq = set(orbit(s))
        check(eq <= uniform_eb, "quartet cover orbit conflict")
        pending -= eq
        nreps += 1
    check({r: tuple(x) for r, x in counts.items()} == EXPECTED, "count mismatch")
    print("All 65535 nonempty masks checked | {} PPT supports".format(len(possible)))
    print("rank   EB-only  all-activate  both   uniform-PPT  uniform-activate")
    for r, row in counts.items():
        print("{:4d} {:9d} {:13d} {:5d} {:13d} {:17d}".format(r, *row))
    totals = [sum(x) for x in zip(*counts.values())]
    print(" all {:9d} {:13d} {:5d} {:13d} {:17d}".format(*totals))
    print("Uniform negative certificates | {} quartet mixtures ({} orbits), {} swap extensions"
          .format(len(uniform_eb), nreps, len(special)))
    # A rank-nine example. The same support admits an EB distribution
    # and the stated strictly positive perturbation of an activating vertex.
    s9 = bits([0, 1, 2, 3, 4, 5, 6, 8, 11])
    a9 = [bits(z) for z in [(0, 1, 4, 5), (0, 2, 4, 6), (0, 3, 8, 11)]]
    v9 = bits([0, 1, 4, 6, 8, 11])
    check(all(z in quartets for z in a9) and a9[0] | a9[1] | a9[2] == s9,
          "rank-nine EB example")
    check(v9 in sixes and contained(v9, s9) and s9 not in yes, "rank-nine active example")
    print("Rank-nine pair | common support, EB and activating choices verified")


def rates():
    # ln 2 >= 2/3 by the midpoint bound for the integral of 1/x on [1,2].
    # Eve's domination constant is 9. Both helper and prior have weight 1/2.
    coeff = F(1, 4) * 8 * F(3, 2)
    check(coeff == 3, "quadratic cost")
    for n in range(6, 11):
        p = F(1, n)
        t = p / 24
        gap = t * p / 4 - coeff * t*t
        check(gap == p*p / 192 and gap / 2 >= F(1, 38400), "uniform bound")
    delta = F(1, 2**20)
    robust = (1 - delta) * F(1, 6**2 * 192) - delta - 2 * (20 + 2) * delta
    check(robust > F(1, 10000), "perturbed sextet bound")
    print("Uniform one-use Q lower bound with E4 x E7 | 1/38400")
    print("Perturbed sextet private gap lower bound | {} > 1/10000".format(robust))
    # For n=2m+1, bound sum_{j>=0} min(1, 2^(k-2j)).
    def constant(k):
        start = k // 2 + 1
        return start + F(2**k, 4**start) * F(4, 3)
    check((constant(2), constant(3)) == (F(7, 3), F(8, 3)), "geometric constants")
    # Squared central-binomial induction: ((2m+1)/(2m+2))^2 <= (m+1)/(m+2).
    # Check the polynomial identity of degree at most three at four points.
    for m in range(4):
        check(4*(m+1)**3 - (2*m+1)**2 * (m+2) == 3*m + 2, "binomial identity")
    m = 2**40
    n = 2*m + 1
    cost = 2 * (constant(2) + constant(3)) / 2**20
    check(F(1, 38400) - cost > F(1, 100000), "qubit block rate")
    print("Uniform qubit half-erasure | Ic > 1/100000 in {} uses of the pair".format(2*n))


def main():
    if sys.flags.optimize:
        raise SystemExit("Refusing optimized Python. Use ordinary Python 3.")
    verify_frame()
    verify_phases()
    rays = extreme_rays()
    verify_rays(rays)
    print("PPT rays | 60 commuting quartets, 192 sextets, 252 transpose simulations")
    quartets = [s for s in rays if size(s) == 4]
    special = verify_special(quartets, AMPLITUDES)
    yes = activation_masks()
    classify(rays, quartets, special, yes)
    rates()
    s = bits([0, 1, 2, 4, 9, 14])
    verify_signs(s, 0, 3, 5, -1, 1)
    verify_filter(s, rays)
    reject_bad("flipped sign", verify_signs, s, 0, 3, 5, -1, -1)
    reject_bad("corrupted AD vector", verify_special, quartets, (1,) + AMPLITUDES[1:])
    print("PASS | exact finite certificates and rational bounds")


if __name__ == "__main__":
    main()
