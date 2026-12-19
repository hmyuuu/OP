#!/usr/bin/env python3
"""Exact finite regression checks for the proof. Python 3.10+, stdlib."""
import sys
from fractions import Fraction
from itertools import product

if sys.flags.optimize:
    raise SystemExit("Run without -O or -OO")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def negative(label, test):
    try:
        test()
    except ValueError as error:
        print(f"EXPECTED REJECTION  {label}  ({error})")
    else:
        raise RuntimeError(f"negative control passed incorrectly: {label}")


def parity(x):
    return x.bit_count() & 1


def xor_sum(seq):
    z = 0
    for v in seq:
        z ^= v
    return z


def span(gens):
    result = {0}
    for g in gens:
        result |= {x ^ g for x in result}
    return sorted(result)


def basis(rows):
    b = {}
    for x in rows:
        while x:
            i = x.bit_length() - 1
            if i not in b:
                b[i] = x
                break
            x ^= b[i]
    return list(b.values())


def check_norm_graph():
    # Odd cyclic permutation on three bits plus two fixed bits.
    def t(x):
        return (x & 24) | ((x << 1) & 6) | ((x >> 2) & 1)

    for x in range(32):
        ys = [y for y in range(32) if t(y) == y and
              any(x ^ y == z ^ t(z) for z in range(32))]
        require(ys == [x ^ t(x) ^ t(t(x))], "cyclic norm graph")
    print("PASS  odd cyclic norm graph, all 32 inputs")


# F4 = F2[t]/(t^2 + t + 1) represented as integers with low bit first.
def mul(a, b):
    c = (a if b & 1 else 0) ^ ((a << 1) if b & 2 else 0)
    return c ^ (7 if c & 4 else 0)


def check_algebra():
    # Y = F4^2 + F2. Matrices given as their 32-entry evaluation tables.
    ops = set()
    for a, b in product(range(4), range(2)):
        ops.add(tuple(mul(a, x & 3) | (mul(a, (x >> 2) & 3) << 2)
                      | ((x & 16) if b else 0) for x in range(32)))
    compose = lambda g, h: tuple(g[i] for i in h)
    center = {g for g in ops if all(compose(g, h) == compose(h, g) for h in ops)}
    algebra = {g for g in center if all(compose(g, h) in center for h in center)}
    require(len(algebra) == 8, "multiplier algebra")
    zero = (0,) * 32
    pairs = [(g, h) for g in algebra - {zero} for h in algebra - {zero}
             if compose(g, h) == zero]
    require(bool(pairs), "missing zero divisors")
    for g, h in pairs:
        t = max(([i for i in range(32) if not op[i]] for op in (g, h)), key=len)
        require(t == list(range(16)), "wrong kernel")
        field = {op[:16] for op in algebra}
        require(len(field) == 4, "wrong field size")
        require(all(set(op) == set(t) for op in field if any(op)),
                "nonunit in restricted algebra")
    print(f"PASS  multiplier and kernel restriction, {len(pairs)} zero-divisor pairs")


# Tensor basis indices are three bits. Each component selects 1 or t.
def pure(a, b, c):
    return sum(1 << (i + 2*j + 4*k)
               for i, j, k in product(range(2), repeat=3)
               if ((a >> i) & (b >> j) & (c >> k) & 1))


def tensor_product_table():
    basis_products = [[pure(*(mul(1 << ((i >> p) & 1), 1 << ((j >> p) & 1))
                              for p in range(3))) for j in range(8)] for i in range(8)]
    support = [[i for i in range(8) if x >> i & 1] for x in range(256)]
    right = [[xor_sum(row[j] for j in support[y]) for y in range(256)]
             for row in basis_products]
    return [[xor_sum(right[i][y] for i in support[x]) for y in range(256)]
            for x in range(256)]


def check_ring():
    # Four evaluations: the last two factors admit independent Frobenius twists.
    r = tensor_product_table()
    base = []
    for i in range(8):
        a, b, c = [1 << ((i >> p) & 1) for p in range(3)]
        base.append(sum(mul(a, mul(b if j == 0 else mul(b, b),
                                   c if k == 0 else mul(c, c))) << (2 * (j + 2*k))
                        for j, k in product(range(2), repeat=2)))
    phi = [xor_sum(base[i] for i in range(8) if x >> i & 1) for x in range(256)]
    require(len(set(phi)) == 256, "evaluation is not bijective")
    for x, y in product(range(256), repeat=2):
        actual = sum(mul((phi[x] >> s) & 3, (phi[y] >> s) & 3) << s
                     for s in (0, 2, 4, 6))
        require(phi[r[x][y]] == actual, "incorrect product on three axes")
    e = phi.index(1)
    chi = [parity(v & 0x55) for v in phi]
    require(chi[e] == 1, "wrong sign on idempotent")
    weights = [sum((-1)**chi[r[z][b]] for z in range(256)) for b in range(256)]
    require(weights == [256] + [0]*255, "character identity")
    bits = [x for x in range(256) if r[e][x] == x == r[x][x]]
    require(set(bits) == {0, e}, "Boolean restriction")
    # Use every physical tensor coefficient against an array with k=2.
    # Compare (X box Y) box Z with direct expansion into three single-axis
    # contractions at the 8 output basis coordinates of each R entry.
    x, y, z = [53, 166], [199, 37], [62, 97]
    w = [[r[a][b] for b in y] for a in x]
    for i, j, k in product(range(2), repeat=3):
        actual = r[w[i][j]][z[k]]
        expected = 0
        for u, v, t in product(range(8), repeat=3):
            if (x[i] >> u) & (y[j] >> v) & (z[k] >> t) & 1:
                expected ^= pure(*(mul(mul(1 << ((u >> a) & 1), 1 << ((v >> a) & 1)),
                                        1 << ((t >> a) & 1)) for a in range(3)))
        require(expected == actual, "entangled coefficient contraction")
    # Logical sign is (-1)^(decision AND u AND v).
    vals = []
    for b in bits:
        total = 0
        for u, v in product(bits, repeat=2):
            for h in range(256):
                total += weights[h ^ r[b][u]] * (-1)**chi[r[h][v]]
        vals.append(total // 256)
    require(vals == [4, 2], "logical signed sum")
    print("PASS  F4 tensor cube, all 65536 products and 256 character sums")
    print("PASS  cubic contraction, non-pure tensor entries, amplitudes", vals)


def check_vector_fill():
    # 7 positions. Check matrix has the seven nonzero binary triples as columns.
    # One position carries a full two-bit vector.
    best = {}
    for w in product(range(4), repeat=7):
        s0 = xor_sum(i for i, v in enumerate(w, 1) if v & 1)
        s1 = xor_sum(i for i, v in enumerate(w, 1) if v & 2)
        key = (s0, s1)
        cost = sum(bool(v) for v in w)
        best[key] = min(best.get(key, 8), cost)
    require(len(best) == 64, "incomplete vector syndrome set")
    for (s, t), weight in best.items():
        require(weight == len(basis([s, t])) <= (s | t).bit_count(), "joint filling")
    print("PASS  vector-position filling, 16384 words, 64 syndromes")


def check_nested_output():
    # Cosets on four positions. A fresh mask adds 1111, the bit adds 0011.
    # Repeated lift of the *retained* variable, including masks at every level.
    def expand(x):
        return xor_sum(3 << (4*i) for i in range(x.bit_length()) if x >> i & 1)

    signal, masks, length = 1, [], 1
    for depth in range(1, 4):
        signal = expand(signal)
        masks = [expand(v) for v in masks] + [15 << (4*i) for i in range(length)]
        length *= 4

        def leaks(subset):
            rows = [v & subset for v in masks]
            return len(basis(rows)) != len(basis(rows + [subset & signal]))

        def predicts(subset, d):
            if d == 0:
                return bool(subset & 1)
            width = 4**(d-1)
            child = [predicts((subset >> (i*width)) & ((1 << width)-1), d-1)
                     for i in range(4)]
            return any(child[:2]) and any(child[2:])

        witness = 1
        for i in range(depth):
            witness |= witness << (2 * 4**i)
        require(witness.bit_count() == 2**depth and leaks(witness), "privacy boundary")
        require(all(not leaks(witness ^ (1 << i)) for i in range(length)
                    if witness >> i & 1), "improper boundary witness")
        if depth < 3:
            for subset in range(1 << length):
                leak = leaks(subset)
                require(leak == predicts(subset, depth), "nested privacy recursion")
                require(not leak or subset.bit_count() >= 2**depth, "privacy loss")
        else:
            # Check 64 cyclic shifts of 64 deterministic masks and all prefixes
            # of the exact minimum-size witness after independent within-pair swaps.
            for word in range(64):
                x = (0x9e3779b97f4a7c15 * word) % (1 << 64)
                for _ in range(64):
                    require(leaks(x) == predicts(x, depth), "three nested projections")
                    x = (x >> 1) | ((x & 1) << 63)
            bits = [i for i in range(64) if witness >> i & 1]
            for choices in range(256):
                x = 0
                for j, bit in enumerate(bits):
                    x |= 1 << (bit ^ ((choices >> j) & 1))
                    require(leaks(x) == (j == 7), "three-level privacy boundary")
    print("PASS  nested output masks, all 65536 depth-two sets, depth-three boundary 8")


def check_physical():
    # A = affine functions evaluated on the 15 nonzero points of F2^4.
    # B = linear functions. The class bit is the constant term.
    n = 15
    one = (1 << n) - 1
    b = span(sum(((i >> j) & 1) << (i - 1) for i in range(1, n + 1))
             for j in range(4))
    a = b + [one ^ v for v in b]
    label = {x: i // len(b) for i, x in enumerate(a)}
    dual = [x for x in range(1 << n) if all(parity(x & v) == 0 for v in b)]
    dual_trivial = [x for x in dual if parity(x) == 0]
    checks = basis(dual_trivial)
    require(len(checks) == 10, "wrong check rank")
    require(min(x.bit_count() for x in dual if parity(x)) == 3, "dual distance")
    for i in range(n):
        for j in range(n):
            mask = (1 << i) | (1 << j)
            require(sorted(x & mask for x in b) == sorted((one ^ x) & mask for x in b),
                    "two-position privacy")
    for x, y, o in product(a, repeat=3):
        require(parity(x & y & o) == label[x]*label[y]*label[o], "CCZ descent")

    def syndrome(x):
        return sum(parity(x & c) << i for i, c in enumerate(checks))

    def fourier(s):
        return sum(1 - 2 * parity(s & p) for p in range(1 << len(checks)))

    require([fourier(s) for s in range(1024)] == [1024] + [0]*1023, "check phases")
    # Sum each check ancilla by Fourier orthogonality. A Z fault there
    # specifies a shifted syndrome. Enumerate the full allowed coset directly.
    def history(ex=0, ey=0, xo=0, zx=0, zy=0, zo=0, flip=0):
        xx = [v for v in range(1 << n) if syndrome(v) == syndrome(ex)]
        yy = [v for v in range(1 << n) if syndrome(v) == syndrome(ey)]
        require(len(xx) == len(yy) == len(a), "bad coset")
        return [sum(1 - 2 * parity((x & y & (o ^ xo)) ^ (x & zx) ^
                                   (y & zy) ^ (o & zo) ^ ((x & y) & flip))
                    for x in xx for y in yy) for o in a]

    def probabilities(real, imag=None):
        imag = imag or [0]*len(a)
        mass = [0, 0]
        for o, u, v in zip(a, real, imag):
            mass[label[o]] += u*u + v*v
        return None if not sum(mass) else Fraction(mass[1], sum(mass))

    ideal = history()
    require(ideal == [1024]*16 + [512]*16, "wrong output amplitudes")
    wanted = Fraction(1, 5)
    require(probabilities(ideal) == wanted, "ideal conditional ratio")
    histories = [ideal, history(zx=1), history(zy=8), history(zo=32),
                 history(xo=2), history(ex=4), history(ey=16), history(flip=64)]
    # All output classes, off-diagonal terms included. A check syndrome
    # shift here can require several physical check-bit faults.
    for u, v in product(histories, repeat=2):
        gram = [sum(x*y for x, y, o in zip(u, v, a) if label[o] == j)
                for j in (0, 1)]
        require(gram[0] == 4*gram[1], "cross-term invariance")
    for j, u in enumerate(histories):
        for k, v in enumerate(histories):
            re = [3*x - 2*y for x, y in zip(u, v)]
            im = [x + 5*y for x, y in zip(u, v)]
            require(probabilities(re, im) in (None, wanted), f"coherent pair {j},{k}")
    require(probabilities(histories[1]) is None, "destroyed branch should vanish")
    print("PASS  15-bit CSS example, 32768 CCZ triples, 64 doubled-history pairs")
    print("PASS  coherent Gaussian-integer superpositions, conditional acceptance 1/5")
    logical_z = history(zx=7)
    wrong = probabilities(logical_z)
    require(wrong == 1, "negative fixture failed to implement logical Z")
    negative("weight-three logical Z on a summed word",
             lambda: require(wrong == wanted, f"conditional acceptance {wrong} != {wanted}"))


def check_input():
    # H on three bits then sign (-1)^(b u v), H on u,v, condition u=v=0.
    # Add 200 independent fair postselections by exact probability scaling.
    path = {}
    for b, u, v in product(range(2), repeat=3):
        path[b, u, v] = (-1)**(b*u*v)
    p = [Fraction(sum(path[b, u, v]*path[b, s, t]
                      for u, v, s, t in product(range(2), repeat=4)), 2**205)
         for b in (0, 1)]
    require(p[1] / sum(p) == Fraction(1, 5), "double path probabilities")
    require(p[1]**2 / sum(x*x for x in p) == Fraction(1, 17), "squared weights")
    worst = Fraction(197**2, 197**2 + 103**2)
    require(worst > Fraction(3, 5), "precision loss")
    print(f"PASS  rare branch p=5/2^203, original 1/5, compiled 1/17, gap bound {worst}")


def check_gate_description_model():
    bound = 200*(Fraction(101, 100)*Fraction(6, 5))**100 / 2**50
    require(bound < Fraction(1, 1000), "coherent majority bound")
    # Reflection check on an exactly rational unit vector.
    v = [Fraction(a, 13) for a in (3, 4, 12, 0)]
    w = [int(i == 0) - v[i] for i in range(4)]
    matrix = [[int(i == j) - w[i]*w[j]/(1-v[0]) for j in range(4)] for i in range(4)]
    require([row[0] for row in matrix] == v, "wrong first column")
    for i, j in product(range(4), repeat=2):
        require(sum(row[i]*row[j] for row in matrix) == int(i == j), "reflection")
    print("PASS  rational reflection and coherent majority bound < 1/1000")


if __name__ == "__main__":
    check_norm_graph()
    check_algebra()
    check_ring()
    check_vector_fill()
    check_nested_output()
    check_physical()
    check_input()
    check_gate_description_model()
    print("All finite checks passed, including the required negative control.")

