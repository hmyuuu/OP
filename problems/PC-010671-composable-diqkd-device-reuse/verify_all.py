#!/usr/bin/env python3
"""Exact finite checks for the DIQKD resource proof. Uses Python 3 stdlib only."""

from fractions import Fraction as F
from itertools import permutations, product
from math import comb

if not __debug__:
    raise SystemExit("Run without -O or -OO.")


class CheckFailure(Exception):
    pass


def check(condition, reason):
    if not condition:
        raise CheckFailure(reason)


def negative(label, fn, *args):
    try:
        fn(*args)
    except CheckFailure as exc:
        print("REJECT (expected) {}: {}".format(label, exc))
    else:
        raise CheckFailure("negative control unexpectedly passed: " + label)


def transpose(a):
    return tuple(zip(*a))


def mul(a, b):
    cols = transpose(b)
    return tuple(tuple(sum(x * y for x, y in zip(r, c)) for c in cols) for r in a)


def neg(a):
    return tuple(tuple(-x for x in r) for r in a)


def tensor(a, b):
    return tuple(tuple(x * y for x in ra for y in rb) for ra in a for rb in b)


def honest_square():
    i = ((1, 0), (0, 1))
    x = ((0, 1), (1, 0))
    z = ((1, 0), (0, -1))
    j = mul(z, x)
    one = tensor(i, i)
    rows = (
        (neg(tensor(z, i)), neg(tensor(i, z)), tensor(z, z)),
        (tensor(i, x), tensor(x, i), tensor(x, x)),
        (tensor(z, x), tensor(x, z), neg(tensor(j, j))),
    )
    phi = tuple((int(k == l),) for k in range(4) for l in range(4))
    for row in rows:
        for a in row:
            check(a == transpose(a) and mul(a, a) == one, "bad reflection")
            check(mul(tensor(a, transpose(a)), phi) == phi, "intersection")
    for lines, target in [(rows, one), (transpose(rows), neg(one))]:
        for line in lines:
            for a, b, c in permutations(line):
                check(mul(a, b) == mul(b, a), "line commutator")
                check(mul(mul(a, b), c) == target, "line parity")
    # Bell contraction and correction for each basis state, omitting common 1/2.
    for p in (i, x, z, mul(x, z)):
        for b in range(2):
            residual = tuple((transpose(p)[b][k],) for k in range(2))
            check(mul(transpose(p), residual) == ((1-b,), (b,)), "Bell identity")
    print("PASS honest magic square, 9 intersections and 8 Bell basis cases")


WORD = (("BD", 23), ("AB", 11), ("AB", 21), ("AB", 31), ("AB", 33),
        ("AB", 32), ("AB", 22), ("AD", 23), ("AB", 12), ("AB", 13))


def word_check(word):
    check([sum(p == pair for p, _ in word) for pair in ("AB", "AD", "BD")]
          == [8, 1, 1], "wrong disagreement counts")
    triples = tuple(permutations((1, 2, 3)))
    for row, col in product(triples, repeat=2):
        sign = 1
        for player in "ABD":
            stack = []
            for pair, ij in word:
                if player not in pair:
                    continue
                i, j = divmod(ij, 10)
                stack.append((row[i - 1], col[j - 1]))
                if len(stack) >= 2 and stack[-1] == stack[-2]:
                    del stack[-2:]
                if player != "D" and len(stack) >= 3:
                    tail = stack[-3:]
                    k = 0 if player == "A" else 1
                    if len(set(tail)) == 3 and len({t[k] for t in tail}) == 1:
                        del stack[-3:]
                        if player == "B":
                            sign = -sign
            check(not stack, "uncancelled letters for " + player)
        check(sign == -1, "word sign")


def path_form(gap):
    # To obtain delta >= gap need a path eigenvalue bound of 36 gap / 10.
    n = 10
    a = [[F(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        j = (i + 1) % n
        a[i][i] += 1
        a[j][j] += 1
        a[i][j] += -1 if j else 1
        a[j][i] += -1 if j else 1
    for i in range(n):
        a[i][i] -= 36 * gap / n
    for k in range(n):
        pivot = a[k][k]
        check(pivot > 0, "nonpositive shifted path pivot at index " + str(k))
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                a[i][j] -= a[i][k] * a[k][j] / pivot


def check_converse():
    # Two seeds, three key values. Each local law has denominator two.
    laws = [p for p in product(range(3), repeat=3) if sum(p) == 2]
    count = 0
    for a, b, c, d in product(laws, repeat=4):
        real = [F(a[k] * b[k] + c[k] * d[k], 8) for k in range(3)]
        err = 1 - sum(real)
        for q in (F(0), F(1, 2), F(1)):
            tv = 1 - sum(min(r, q/3) for r in real)
            check(tv >= 1 - F(2, 3) - err, "record bound")
            count += 1
    print("PASS record inequality on {} exact product mixtures/ideal laws".format(count))


def require_entropy(numerator, denominator, bits):
    check(numerator << bits <= denominator, "collision cost exceeds 2^-" + str(bits))


def check_profile(lengths, traffic, target, m, h, rec_per_block):
    nblocks = len(lengths)
    leaves = nblocks << traffic
    bits = m
    reserve = None
    sum_bound = F(0)
    for j, key in enumerate(lengths, 1):
        r = key + (m if j < nblocks else 0)
        bits += r
        slack = j * h - bits
        if reserve is None:
            reserve = slack
        check(slack == reserve and key > 0, "prefix budget")
        sum_bound += F((1 << r) - 1, 1 << r) * F(1, 1 << slack)
    check(bits == sum(lengths) + nblocks*m, "syndrome accounting")
    rec = nblocks * rec_per_block
    privacy_squared = leaves * sum_bound / 4
    total = F(1, 1 << target)
    check(rec < total and privacy_squared < (total - rec)**2, "total error")
    privacy_bits = 69 if nblocks == 16 else 66
    check(privacy_squared <= F(1, 1 << (2 * privacy_bits)), "privacy bound")
    print("PASS N={} B={} syndrome={} reserve={} keys={} distance<2^-{}".format(
        nblocks, traffic, m, reserve, sum(lengths), target))


def binary_remainder(a, b):
    while a.bit_length() >= b.bit_length():
        a ^= b << (a.bit_length() - b.bit_length())
    return a


def check_decoder():
    poly = 0x1100b
    check(poly == 2**16 + 2**12 + 2**3 + 2 + 1, "field polynomial")
    for divisor in range(2, 512):
        check(binary_remainder(poly, divisor) != 0, "reducible field polynomial")
    # A full orbit of u verifies the exp/log tables, used only to speed up testing.
    exp, log = [], [-1] * 65536
    x = 1
    for k in range(65535):
        check(x and log[x] == -1, "short orbit")
        exp.append(x)
        log[x] = k
        x = binary_remainder(x << 1, poly)
    check(x == 1, "orbit closure")
    exp += exp

    def times(x, y):
        return exp[log[x]+log[y]] if x and y else 0

    def moments(points):
        sums = [0] * 64
        for point in points:
            power = 1
            for k in range(64):
                sums[k] ^= power
                power = times(power, point)
        return sums

    def solve(sums, t):
        rows = [sums[i:i+t+1] for i in range(t)]
        for k in range(t):
            pivot = next((j for j in range(k, t) if rows[j][k]), None)
            if pivot is None:
                return None
            rows[pivot], rows[k] = rows[k], rows[pivot]
            inverse = exp[65535 - log[rows[k][k]]]
            rows[k] = [times(v, inverse) for v in rows[k]]
            for j in range(t):
                if j != k and rows[j][k]:
                    c = rows[j][k]
                    rows[j] = [a ^ times(c, b) for a, b in zip(rows[j], rows[k])]
        return [row[-1] for row in rows]

    tests = [[], [0], [65535], [0, 3, 57, 6311, 65222],
             [0] + [123 + 1733*i for i in range(31)]]
    for points in tests:
        raw = moments(points)
        s = [v if k == 0 or k % 2 else 0 for k, v in enumerate(raw)]
        for k in range(2, 64, 2):
            s[k] = times(s[k//2], s[k//2])
        check(s == raw and s[0] in (0, 1), "moment compression")
        if not points:
            check(not any(s), "empty set")
            continue
        # At the true size the proof guarantees this particular system suffices.
        coeff = solve(s, len(points))
        check(coeff is not None, "singular true system")
        roots = []
        for v in range(65536):
            y = 1
            for c in reversed(coeff):
                y = times(y, v) ^ c
            if y == 0:
                roots.append(v)
        check(roots == points and moments(roots) == s, "candidate recovery")
    print("PASS 510 field divisions, full orbit, recovery at sizes 0,1,1,5,32")


def check_toeplitz():
    n, r = 5, 3
    for x in range(1, 1 << n):
        counts = [0] * (1 << r)
        for seed in range(1 << (n + r - 1)):
            y = 0
            for i in range(r):
                parity = sum(((x >> j) & 1) * ((seed >> (i-j+n-1)) & 1)
                             for j in range(n)) % 2
                y |= parity << i
            counts[y] += 1
        check(counts == [1 << (n-1)] * (1 << r), "Toeplitz difference")
    print("PASS Toeplitz 3x5: every nonzero input, every seed")


def budgets():
    n, d, m, h = 65536, 32, 475, 2189
    v = sum(comb(n, k) for k in range(d + 1))
    check((1 << 394) < v <= (1 << 395) and v << 80 <= 1 << m, "volume")
    z = F(1, 28)
    base = 1 - F(1, 37) * (1 - z)
    check(base == F(1009, 1036), "base")
    num = base.numerator**n * z.denominator**(2*d)
    den = base.denominator**n * z.numerator**(2*d)
    require_entropy(num, den, h)
    print("PASS exact volume 2^394<V<=2^395 and collision cost <=2^-2189")
    negative("extra entropy bit", require_entropy, num, den, h + 1)
    keys = [967] + [1714]*14 + [2189]
    check(sum(keys) == 27152, "full key count")
    rec = F(v, 1 << m)
    check_profile(keys, 128, 68, m, h, rec)
    check_profile([560], 1024, 65, m, h, rec)
    efficient = [731] + [1596]*14 + [2189]
    check(sum(efficient) == 25264 and 1 + 16*d + 80 == 593, "efficient count")
    check_profile(efficient, 128, 68, 593, h, F(1, 1 << 80))
    negative("overspent access budget", check_profile, keys, 131, 68, m, h, rec)


# Real symmetric 2 x 2 matrices represented by (a,b,c) for [[a,b],[b,c]].
def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def scale(k, a):
    return tuple(k * x for x in a)


def diff(a, b):
    return add(a, scale(-1, b))


def inner(a, b):
    return a[0]*b[0] + 2*a[1]*b[1] + a[2]*b[2]


def total_matrix(items):
    acc = (0, 0, 0)
    for item in items:
        acc = add(acc, item)
    return acc


def check_handover():
    """A two-command, two-reply qubit assemblage. Exact primal/upper certificates."""
    one = (1, 0, 1)
    axes = [(1, 0, -1), (0, 1, 0)]

    def psd(m):
        a, b, c = m
        return a >= 0 and c >= 0 and a*c >= b*b

    def state(u, v, k):
        return scale(F(1, 8), add(one, scale((-1)**(v+k), axes[u])))

    upper = lower = 0
    for k in (0, 1):
        root = scale(F(1, 8), one)
        upper += inner(root, one)
        for u in (0, 1):
            # With the reply discarded both commands have the same root.
            check(add(state(u, 0, k), state(u, 1, k)) == scale(F(1, 4), one),
                  "coarse handover")
            children = []
            for v in (0, 1):
                a = state(u, v, k)
                avg = scale(F(1, 2), add(state(u, v, 0), state(u, v, 1)))
                delta = diff(a, avg)
                g = scale(F(1, 2), a)
                check(psd(a) and psd(g) and psd(diff(g, delta)), "leaf certificate")
                children.append(g)
                if u == 0:
                    effect = scale(4, a)
                    check(psd(effect) and psd(diff(one, effect)), "handover effect")
                    lower += inner(effect, delta)
            check(psd(diff(root, total_matrix(children))), "command certificate")
    check(upper == lower == F(1, 2), "replacement distance")
    print("PASS (11) qubit handover: matching certificates 1/2, coarse distance 0")


def affine_seeds():
    # F1 maps 1 to 2 bits, F2 maps 2 to 1 bit.
    for a, b in product(range(4), repeat=2):
        f1 = (b, a ^ b)
        for c, d, e in product(range(2), repeat=3):
            f2 = tuple((c*x) ^ (d*y) ^ e for x, y in product(range(2), repeat=2))
            yield f1, f2


def tiny_tree():
    """Directly form hybrid states, trace pairings and the two CS factors.

    K1 is released, command u is measured on the reference in a basis chosen
    by K1 and the seed, the reply v has 1+u choices, C2 is transmitted, then
    s is 1 (abort) or 2 (success). Each Alice prefix consists of bits x,t.
    The first syndrome is empty, the second is t. This checks Sections 6-7
    for a toy assemblage, not the game or a full DIQKD implementation.
    """
    seeds = list(affine_seeds())
    check(len(set(seeds)) == 128, "affine family")
    paths = [(u, v, s) for u in (0, 1) for v in range(1+u) for s in (1, 2)]
    ns = len(seeds)
    paths_count = len(paths)
    prob = {u: F(sum(p[0] == u for p in paths), paths_count) for u in (0, 1)}
    check(prob == {0: F(1, 3), 1: F(2, 3)}, "leaf weights")
    # Matrices in units of 1/32. The marginal sigma is I/2, so f=2 tr(B^2).
    units = 32
    hist = list(product(range(2), repeat=2))
    data = {}
    for u, v, s in paths:
        blocks = {}
        for x, t in hist:
            sign = (-1)**t
            axis = (x + v + s) % 2
            pure = (1, sign, 1) if axis else (1 + sign, 0, 1 - sign)
            a, b, c = blocks[x, t] = scale(2 // (1+u), pure)
            check(a >= 0 and c >= 0 and a*c >= b*b, "positive blocks")
        data[u, v, s] = blocks
    for u, x in hist:
        marginal = total_matrix(data[p][x, t] for p in paths if p[0] == u
                                for t in (0, 1))
        check(marginal == (8, 0, 8), "causal marginal")
    check(mul(((2, 0), (0, 0)), ((1, 1), (1, 1))) !=
          mul(((1, 1), (1, 1)), ((2, 0), (0, 0))), "noncommuting test")

    def collision(matrices):
        return F(2*sum(inner(m, m) for m in matrices), units**2)

    q = {}
    for u in (0, 1):
        for j in (1, 2):
            groups = [total_matrix(data[p][h] for p in paths if p[0] == u and p[2] >= j
                                   for h in hist if h[:j] == pref)
                      for pref in product(range(2), repeat=j)]
            q[u, j] = collision(groups)
    q1, q2 = [max(q[u, j] for u in (0, 1)) for j in (1, 2)]
    rhs9 = 4*F(3, 4)*q1 + 8*F(1, 2)*q2
    lhs9, lhs10 = F(0), F(0)
    mass0, mass1, tv = F(0), F(0), F(0)
    for p in paths:
        u, v, s = p
        blocks = data[p]
        alphabet = 4 if s == 1 else 8
        ide = total_matrix(blocks.values())
        xgroups = [add(blocks[x, 0], blocks[x, 1]) for x in (0, 1)]
        rhs8 = F(3, 4)*collision(xgroups)*F(4, alphabet)
        if s == 2:
            rhs8 += F(1, 2)*collision(blocks.values())
        norm, cross = 0, 0
        for f1, f2 in seeds:
            for y in range(alphabet):
                group1 = y if s == 1 else y >> 1
                selected = [h for h in hist if f1[h[0]] ^ h[1] == group1]
                mid = scale(4, total_matrix(blocks[h] for h in selected))
                selected = [h for h in selected if s == 1 or f2[2*h[0]+h[1]] == y % 2]
                ref = scale(alphabet, total_matrix(blocks[h] for h in selected))
                delta = diff(ref, ide)
                norm += inner(delta, delta)
                cross += inner(diff(ref, mid), diff(mid, ide))
                k1 = group1 >> 1
                sign = (-1)**u
                # effect for command u in units of 1/2
                effect = ((1, sign, 1) if k1 ^ (f1[0] & 1)
                          else (1 + sign, 0, 1 - sign))
                denom = 2 * ns * alphabet * units
                mass0 += F(inner(effect, ide), denom)
                mass1 += F(inner(effect, ref), denom)
                tv += F(abs(inner(effect, delta)), 2 * denom)
                lhs10 += F(effect[0] + effect[2], 4 * alphabet * ns) / prob[u]
        check(cross == 0, "hybrid orthogonality")
        lhs8 = F(2*norm, ns * (units * alphabet)**2)
        check(lhs8 <= rhs8, "per-path collision bound (8)")
        lhs9 += prob[u]*alphabet*lhs8
    check(mass0 == mass1 == 1, "trace normalizations")
    check(0 < lhs9 <= rhs9, "weighted bound (9)")
    check(lhs10 == paths_count, "dual bound (10)")
    check(0 < 4*tv**2 <= lhs9*lhs10, "trace pairing")
    print("PASS toy tree: {} leaves, {} affine seed pairs, TV={}".format(
        paths_count, ns, tv))
    print("PASS orthogonality, (8), (9) {} <= {}, (10) {} = L".format(
        lhs9, rhs9, lhs10))


def main():
    honest_square()
    word_check(WORD)
    path_form(F(1, 37))
    print("PASS 36 relabellings, word=-I, 10 positive rational pivots, gap>=1/37")
    negative("wrong third-party index", word_check, (("BD", 22),) + WORD[1:])
    negative("stronger path certificate 1/36", path_form, F(1, 36))
    check_converse()
    tiny_tree()
    check_handover()
    check_decoder()
    check_toeplitz()
    budgets()
    print("All finite checks passed. Universal statements require the proof.")


if __name__ == "__main__":
    main()
