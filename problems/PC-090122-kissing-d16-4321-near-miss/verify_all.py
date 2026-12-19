#!/usr/bin/env python3
"""Exact replay for PC-90122. Optional --vectors emits only the coordinate file."""
import sys
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import isqrt
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without -O or -OO.")


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def support_vector(indices, values):
    v = [0] * 16
    for i, value in zip(indices, values):
        v[i] = value
    return tuple(v)


def hyperplanes():
    for mask in range(1, 16):
        for bit in (0, 1):
            yield tuple(i for i in range(16) if bin(mask & i).count("1") % 2 == bit)


def signs(n, parity=None):
    for row in product((1, -1), repeat=n):
        if parity is None or row.count(-1) % 2 == parity:
            yield row


def shell(parity):
    for pair in combinations(range(16), 2):
        for a, b in signs(2):
            yield support_vector(pair, (2*a, 2*b))
    for plane in hyperplanes():
        for s in signs(8, parity):
            yield support_vector(plane, s)


# The first digit of an F4 pair occupies the two low bits.
def omega(v):
    table = (0, 2, 3, 1)
    return table[v % 4] + 4 * table[v // 4]


def vectors():
    for i, j in combinations(range(16), 2):
        yield support_vector((i, j), (1, 1))
        h = omega(i ^ j)
        x = [1] * 16
        x[i] = x[j] = -1000
        x[i ^ h] = x[j ^ h] = -1
        yield tuple(x)
        for a, b in ((i, j), (j, i)):
            x = [-1047206091460] * 16
            x[a], x[b] = 200004421164663, -200024226373301
            x[a ^ h], x[b ^ h] = -2199310765929, 104898583009
            yield tuple(x)
    for plane in hyperplanes():
        for s in signs(8, 1):
            k = s.count(-1)
            if k == 3:
                yield support_vector(plane, s)
                continue
            plus, minus, zero = {
                1: (99992786350869, -107050583995758, -2000417060459),
                5: (99508351191037, -100915369873287, -1161097328756),
                7: (100000306237054, -101412196992486, -705945377716),
            }[k]
            x = [zero] * 16
            triple_sum = 0
            for i, sign in zip(plane, s):
                x[i] = plus if sign == 1 else minus
                if sign == 1:
                    triple_sum ^= i
            if k == 5:
                require(x[triple_sum] == minus, "invalid fourth point")
                x[triple_sum] = -100000193898026
            yield tuple(x)
    yield (1,) * 16


def vector_text(rows):
    return "".join(" ".join(map(str, row)) + "\n" for row in rows)


# Exhaustive loop. The unrolled dot product keeps the replay fast on Python 3.
def scan(rows):
    require(all(len(x) == 16 and all(type(a) is int for a in x) for x in rows),
            "need integer 16-tuples")
    norm = [dot(x, x) for x in rows]
    require(min(norm) > 0, "zero vector")
    pairs = above = equal = count = 0
    num, den, witness = 0, 1, None
    for i, x in enumerate(rows):
        a,b,c,d,e,f,g,h,j,k,l,m,n,o,p,q = x
        nx = norm[i]
        for r in range(i):
            y = rows[r]
            t = (a*y[0] + b*y[1] + c*y[2] + d*y[3] + e*y[4] + f*y[5] +
                 g*y[6] + h*y[7] + j*y[8] + k*y[9] + l*y[10] + m*y[11] +
                 n*y[12] + o*y[13] + p*y[14] + q*y[15])
            pairs += 1
            if t <= 0:
                continue
            u, v = t*t, nx*norm[r]
            if 4*u < v:
                continue
            if 4*u == v:
                equal += 1
            else:
                above += 1
            comparison = u*den - num*v
            if comparison > 0:
                num, den, count, witness = u, v, 1, (r+1, i+1)
            elif comparison == 0:
                count += 1
    require(witness is not None, "expected a pair with cosine >= 1/2")
    require(num < den, "repeated ray")
    return pairs, above, equal, Fraction(num, den), count, witness


def check_bound(rows):
    result = scan(rows)
    require(result[3] < Fraction(50525087025905, 10**14)**2, "cosine bound failed")
    return result


def negative_control(rows):
    # Move the last vector almost onto the first. The rays remain distinct.
    bad = tuple(1000*a + b for a, b in zip(rows[0], rows[-1]))
    try:
        check_bound([rows[0], bad])
    except ValueError as exc:
        require(str(exc) == "cosine bound failed", "wrong reason for rejection")
        print("Negative control: near-duplicate direction rejected by cosine bound.")
    else:
        raise ValueError("negative control passed")


def check_main(rows):
    require(len(rows) == 4321, "row count")
    path = Path(__file__).with_name("vectors.txt")
    if path.exists():
        require(path.read_bytes() == vector_text(rows).encode("ascii"),
                "coordinate file differs from construction")
    result = check_bound(rows)
    pairs, above, equal, c2, count, witness = result
    require(pairs == 9333360, "pair count")
    require((above, equal, count, witness) == (267600, 140280, 240, (481, 4321)),
            "pair statistics")
    require(c2 == Fraction(332808514811763493601249082409,
                           1303707874186124460052667298224), "exact maximum")
    print("Integer vectors: 4321 in dimension 16")
    print("Unordered pairs:", pairs)
    print("Pairs above 1/2:", above)
    print("Pairs at 1/2:", equal)
    print("Pairs attaining maximum:", count)
    print("First maximizing pair (1-based):", witness)
    print("c^2 =", c2)
    unit = 10**16
    lo = isqrt(c2.numerator * unit**2 // c2.denominator)
    require(Fraction(lo, unit)**2 < c2 < Fraction(lo+1, unit)**2, "bracket")
    print(f"0.{lo:016d} < c < 0.{lo+1:016d}")
    base = Fraction(512082177483362, 10**15)
    require(1000 * (Fraction(lo+1, unit) - Fraction(1, 2)) <
            435 * (base - Fraction(1, 2)), "improvement fraction")
    print("Reduction of the proposal's quoted excess over 1/2: > 56.5%")
    negative_control(rows)

def check_binary_shells():
    planes = list(hyperplanes())
    require(len(set(planes)) == 30, "planes")
    for size, target in ((1, 15), (2, 7), (3, 3)):
        require(all(sum(set(c).issubset(h) for h in planes) == target
                    for c in combinations(range(16), size)), "design counts")
    even = set(shell(0))
    odd = set(shell(1))
    for code, y, peak, multiplicity in (
            (even, (-3,) + (1,)*15, 8, 135), (odd, (1,)*16, 6, 240)):
        require(len(code) == 4320 and all(dot(v, v) == 8 for v in code), "shell")
        histogram = Counter(dot(y, v) for v in code)
        require(max(histogram) == peak and histogram[peak] == multiplicity,
                "shell height or multiplicity")
    # A single 2-plane Walsh transform suffices, by affine conjugacy.
    def transform(v):
        out = []
        for i in range(0, 16, 4):
            a,b,c,d = v[i:i+4]
            out.extend((a+b+c+d, a-b+c-d, a+b-c-d, a-b-c+d))
        require(all(z % 2 == 0 for z in out), "nonintegral transform")
        return tuple(z//2 for z in out)
    require({transform(v) for v in even} == even, "Walsh symmetry")
    masks = [sum(1 << i for i in h) for h in planes]
    weights = Counter(bin(x).count("1") for x in range(1 << 16)
                      if all(bin(x & m).count("1") % 2 == 0 for m in masks))
    require(sum(weights.values()) == 2048 and min(w for w in weights if w) == 4,
            "odd-shell extra directions")
    print("Barnes-Wall: Walsh symmetry checked, witness c^2 = 1/3 at 135 pairs.")
    print("Odd shell: witness c^2 = 9/32 at 240 pairs, 2048 compatible sign vectors.")


def check_latin_example():
    # Entries in C are doubled, entries in D multiplied by sqrt(2).
    axes = [[tuple(2 * int(k == i) for k in range(4)) for i in range(4)]]
    axes += [[(1,) + s for s in signs(3, parity)] for parity in (0, 1)]
    def bit(r, v, j):
        if r == 0:
            return int(v[0] == v[j] == 0)
        return int(v[j] < 0)
    levels = {}
    for j in (1, 2, 3):
        other = tuple(k for k in (1, 2, 3) if k != j)
        records = {}
        for pair in ((0, j), other):
            for s in signs(2):
                v = [0]*4
                for i, value in zip(pair, s):
                    v[i] = value
                bits = []
                for r, basis in enumerate(axes):
                    vals = [abs(dot(v, x)) for x in basis]
                    require(sorted(vals) == [0, 0, 2, 2], "D versus C")
                    top = {bit(r, x, j) for x, value in zip(basis, vals) if value}
                    require(len(top) == 1, "top set")
                    bits.append(next(iter(top)))
                records[tuple(v)] = tuple(bits)
        require(Counter(records.values()) == Counter({b: 2 for b in
                product(range(2), repeat=3) if sum(b) % 2 == 0}), "D orientations")
        levels[j] = records
    for r, basis in enumerate(axes):
        require(all(sum(bit(r, x, j) for j in levels) % 2 == int(r == 2)
                    for x in basis), "partition parity")
    # Example with the same binary Latin rule in each basis and edge swap 1 <-> 2.
    pi = {1: 2, 2: 1, 3: 3}
    cubes = []
    for r, basis in enumerate(axes):
        cube = [w for w in product(basis, repeat=4)
                if all(sum(bit(r, x, j) for x in w) % 2 == 1 for j in (1, 2))]
        require(len(cube) == 64 and all(len({w[:i]+w[i+1:] for w in cube}) == 64
                for i in range(4)), "Latin property")
        cubes.append(cube)
    valid = {}
    for q in product(levels, repeat=4):
        if any(pi[q[i]] == q[j] for i,j in combinations(range(4), 2)):
            continue
        patterns = [Counter(tuple(bit(r, v, j) for v,j in zip(w, q)) for w in cube)
                    for r, cube in enumerate(cubes)]
        total = 0
        for bits in product(*(set(levels[j].values()) for j in q)):
            high = list(zip(*bits))
            if any(p[h] for p, h in zip(patterns, high)):
                continue
            for p, h in zip(patterns, high):
                triples = sum(n for w,n in p.items()
                              if sum(a != b for a,b in zip(w,h)) == 1)
                require(triples == 32, "three-high multiplicity")
            total += 16  # one independent sign per block
        if total:
            valid[q] = total
    require(valid == {(1,)*4: 1024, (2,)*4: 1024}, "Latin maximizing directions")
    # Check the four chamber rays of the block estimate, squared and cleared.
    for a,b,c,d in ((1,0,0,0), (1,1,0,0), (2,1,1,0), (3,1,1,1)):
        gap = (17*a+7*b+7*c+d)**2 - 288*(a*a+b*b+c*c+d*d)
        require(gap >= 0 and (gap == 0) == (a == b), "chamber estimate")
    print("Latin example: 3 cubes checked, 2 level tuples, 2048 optimal insertions.")


def main():
    rows = list(vectors())
    if sys.argv[1:] == ["--vectors"]:
        sys.stdout.write(vector_text(rows))
        return
    require(len(sys.argv) == 1, "usage: verify_all.py [--vectors]")
    print("Scope: exact 4321-point near miss and finite checks for the fixed-shell proofs.")
    check_main(rows)
    check_binary_shells()
    check_latin_example()
    print("PASS. This does not determine the kissing number.")


if __name__ == "__main__":
    main()
