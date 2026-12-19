#!/usr/bin/env python3
"""Finite, exact checks for the compiler in proof.md. Python 3 stdlib only."""
import os
import sys
from fractions import Fraction as Q
from itertools import combinations

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"

if sys.flags.optimize:
    raise SystemExit("Run without -O or -OO")


def check(condition, message):
    if not condition:
        raise ValueError(message)


def expect_rejection(label, procedure):
    try:
        procedure()
    except ValueError as error:
        print("NEGATIVE CONTROL rejected:", label, "-", error)
        return
    raise RuntimeError("negative control survived: " + label)


def weight(a):
    return bin(a).count("1")


def bit(a, b):
    return weight(a & b) % 2


def sign(a, b):
    return 1 - 2 * bit(a, b)


def span(rows):
    words = {0}
    for h in rows:
        words |= {i ^ h for i in words}
    return words


def syndrome(rows, word):
    return sum(bit(h, word) << i for i, h in enumerate(rows))


def fwht(vec):
    """Unnormalised integer Hadamard transform."""
    y = vec[:]
    stride = 1
    while stride < len(y):
        for j in range(0, len(y), 2 * stride):
            for k in range(j, j + stride):
                u, v = y[k], y[k + stride]
                y[k], y[k + stride] = u + v, u - v
        stride *= 2
    return y


class Basis:
    def __init__(self, name, size, rows, opposite, logical):
        self.name = name
        self.size = size
        self.rows = rows
        self.w = max(map(weight, rows))
        self.logical = logical
        self.words = range(1 << size)
        self.syn = [syndrome(rows, z) for z in self.words]
        self.code = [z for z in self.words if not self.syn[z]]
        self.cosets = [[z for z in self.code if bit(logical, z) == value]
                       for value in (0, 1)]
        check(set(self.cosets[0]) == span(opposite), "CSS quotient kernel")
        self.d = min(map(weight, self.cosets[1]))
        # Find the least-weight error for every syndrome and tie-break by index.
        self.leaders = {}
        for z in sorted(self.words, key=lambda t: (weight(t), t)):
            self.leaders.setdefault(self.syn[z], z)
        self.dist = [weight(self.leaders[s]) for s in self.syn]
        self.label = [bit(logical, z ^ self.leaders[self.syn[z]]) for z in self.words]
        self.near = [[min(weight(z ^ x) for x in group) for z in self.words]
                     for group in self.cosets]
        for z in self.words:
            check(self.dist[z] == min(c[z] for c in self.near), "nearest distance")
            check(self.dist[z] == self.near[self.label[z]][z], "nearest label")
        self.rho = min(Q(size * weight(s), len(rows) * weight(e))
                       for s, e in self.leaders.items() if s)
        print("CSS", name, "length", size, "kernel size", len(self.code),
              "logical distance", self.d, "row weight", self.w, "rho", self.rho)


def shor():
    # Shor [[9,1,3]]. The Z checks compare bits of each triple.
    hz = [mask << start for start in (0, 3, 6) for mask in (3, 6)]
    hx = [0b000111111, 0b111111000]
    kz, kx = 0b001001001, 0b111
    check(all(not bit(z, x) for z in hz for x in hx), "CSS commutation")
    check(bit(kz, kx) == 1, "dual logical pair")
    return Basis("Z", 9, hz, hx, kz), Basis("X", 9, hx, hz, kx)


def channel(zc, xc):
    """Verify (3) as equality of effects, not just on encoded inputs.

    In the physical W basis, sum the projectors onto all inverse-corrected
    logical eigenvectors, one vector per syndrome pair and logical outcome.
    Integer amplitudes share one common denominator for each basis.
    """
    n = len(zc.words)
    n0 = len(zc.cosets[0])
    check(n0 == len(zc.cosets[1]), "coset sizes")
    for basis in (zc, xc):
        denominator = n0 if basis is zc else 2 * n * n0
        for result in (0, 1):
            effect = [[0] * n for _ in range(n)]
            for ez in zc.leaders.values():
                for ex in xc.leaders.values():
                    vec = [0] * n
                    for u in (0, 1):
                        factor = int(result == u) if basis is zc else sign(result, u)
                        for y in zc.cosets[u]:
                            # Inverse of X(ez)Z(ex) is Z(ex)X(ez).
                            vec[y ^ ez] = factor * sign(ex, y ^ ez)
                    if basis is xc:
                        vec = fwht(vec)
                    support = [(i, a) for i, a in enumerate(vec) if a]
                    check(sum(a * a for _, a in support) == denominator, "normalization")
                    for i, a in support:
                        row = effect[i]
                        for j, b in support:
                            row[j] += a * b
            for i, row in enumerate(effect):
                target = [0] * n
                target[i] = denominator * int(basis.label[i] == result)
                check(row == target, "logical channel mismatch")
        print("PASS (3)", basis.name, "both effects,", 2 * n * n, "matrix entries")


def block_masks(n, m):
    return [((1 << min(m, n - first)) - 1) << first for first in range(0, n, m)]


def batched(basis, m):
    """Exhaust all words for both nonconstant one-bit decision predicates.

    For a bad y there is exactly one opposite, accepting label. Use the actual
    distance to that coset in place of tau*M to check the strongest version.
    """
    size, syn, d, dist = basis.size, basis.syn, basis.d, basis.dist
    masks = block_masks(size, m)
    w = basis.w
    # Check all random rows simultaneously, with one bit per row.
    row_count = len(basis.rows)
    counts = list(map(weight, range(1 << row_count)))
    # Rearranged (5), with rho represented as an exact rational.
    lhs = (w + 1) * size * basis.rho.denominator
    rhs = row_count * basis.rho.numerator
    checked = applicable = 0
    least = row_count
    for diff in basis.words:
        changed = [diff & block for block in masks]
        syndromes = [syn[t] for t in changed]
        change_union = 0
        for s in syndromes:
            change_union |= s
        total_dist = sum(dist[t] for t in changed)
        eq_count = sum(counts[s] for s in syndromes)
        for y in basis.words:
            x = y ^ diff
            direct = syn[y]
            # With SV's checkpoint distribution, keep the numerator of
            # the rejection probability with denominator 2*r*row_count.
            checkpoint = len(masks) * counts[direct]
            z = y
            for change in changed:
                z ^= change
                direct |= syn[z]
                checkpoint += counts[syn[z]]
            fail = syn[y] | change_union
            check(z == x and fail == direct, "shared rows vs checkpoint tests")
            check(counts[syn[y]] + eq_count <= (w + 1) * counts[fail],
                  "row multiplicity bound")
            checked += 1
            t = basis.near[1 - basis.label[y]][x]
            if t >= d:
                continue
            applicable += 1
            gap = min(d - m, d - t)
            check(dist[y] + total_dist >= gap, "distance certificate")
            check(counts[fail] * lhs >= rhs * gap, "row soundness (5)")
            check(checkpoint >= counts[fail], "checkpoint distribution")
            check(checkpoint * lhs >= rhs * gap, "single-checkpoint lower bound")
            least = min(least, counts[fail])
    check(applicable and least > 0, "empty test or undetected switch")
    print("PASS (4)-(5) and single checkpoint", basis.name, "m", m, "pairs", checked, "nonvacuous",
          applicable, "min rejection", Q(least, row_count))


def boundary(basis):
    word = min(basis.cosets[1], key=lambda z: (weight(z), z))
    check(weight(word) == basis.d, "minimum logical word")
    check(basis.label[0] != basis.label[word], "label change")
    # y = 0, x = word. For singleton blocks the full test detects it.
    full = 0
    for i in range(basis.size):
        full |= basis.syn[word & (1 << i)]
    check(full != 0, "missing intermediate failure")
    endpoints = basis.syn[0] | basis.syn[word]
    expect_rejection(basis.name + " endpoints alone",
                     lambda: check(endpoints != 0, "logical change went undetected"))
    # With the support placed in one d-bit block, even all checkpoints pass.
    blocks = [word] + [1 << i for i in range(basis.size) if not (word >> i) & 1]
    bad = 0
    for block in blocks:
        bad |= basis.syn[word & block]
    expect_rejection(basis.name + " a block contains a logical support",
                     lambda: check(bad != 0, "no parity detects the single-block change"))


# Real signed Paulis encoded by (-1)^s X(x) Z(z).
def prod(p, q):
    s, x, z = p
    t, a, b = q
    return s ^ t ^ bit(a, z), x ^ a, z ^ b


def neg(p):
    return p[0] ^ 1, p[1], p[2]


def square(a, b, wrong=False):
    star = 1 << 4
    A, B, D, E = (0, 0, star), (0, 0, a), (0, b, 0), (0, star, 0)
    C, F = prod(A, B), prod(D, E)
    G, H, I = neg(prod(A, D)), neg(prod(B, E)), neg(prod(C, F))
    if wrong:
        I = neg(I)
    grid = [(A, B, C), (D, E, F), (G, H, I)]
    for axis, lines in enumerate((grid, zip(*grid))):
        for line in lines:
            for p, q in combinations(line, 2):
                check(prod(p, q) == prod(q, p), "line commutation")
            for p in line:
                check(prod(p, p) == (0, 0, 0), "cell is a reflection")
            check(prod(prod(line[0], line[1]), line[2]) == (axis, 0, 0),
                  "line sign")


def calibration():
    odd = 0
    for a in range(16):
        for b in range(16):
            if bit(a, b):
                square(a, b)
                odd += 1
            else:
                z, x = (0, 0, a), (0, b, 0)
                check(prod(z, x) == prod(x, z), "even dot product")
    # Verify the formal word substitutions, independent of the honest matrices.
    line_sign = {"ABC": 1, "DEF": 1, "GHI": 1, "ADG": -1, "BEH": -1, "CFI": -1}
    substitutions = [("AD", "G"), ("BE", "H"), ("GH", "I"), ("I", "CF"),
                     ("C", "AB"), ("F", "DE")]
    word, scalar, uses = "ADBE", 1, 1  # one final E cancellation
    for before, after in substitutions:
        uses += len(word) - word.index(before) - len(before)
        scalar *= line_sign.pop("".join(sorted(before + after)))
        word = word.replace(before, after, 1)
    check((word, scalar, uses, line_sign) == ("ABDE", -1, 4, {}), "braiding chain")
    check((104 - 36)**2 >= 16**2 * 18, "calibration constant")
    check(Q(1, 4) / (104**2 + 4) == Q(1, 43280), "soundness constant")
    print("PASS (7)-(10) grid", odd, "odd pairs,", 256 - odd,
          "even pairs, six substitutions, gap 1/43280")
    expect_rejection("wrong last cell", lambda: square(1, 1, wrong=True))


# Small rational matrices, acting on a column vector from the left.
def tr(a):
    return list(zip(*a))


def mul(a, b):
    cols = tr(b)
    return [[sum(x * y for x, y in zip(row, col)) for col in cols] for row in a]


def diff(a, b, s=1):
    return [[x - s * y for x, y in zip(ra, rb)] for ra, rb in zip(a, b)]


def linear(mats, coeffs):
    return [[sum(c * v for c, v in zip(coeffs, entries))
             for entries in zip(*rows)] for rows in zip(*mats)]


def gram(a):
    return mul(tr(a), a)


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def outer(r):
    return [[x * y for y in r] for x in r]


def fourier(name, u, ideal):
    # All identities checked as Grams, hence for every input state.
    n = len(u)
    ix = range(n)
    check(gram(u) == eye(n), "Bob basis")
    pz = [outer(row) for row in eye(n)]
    px = [outer(row) for row in u]
    zr = [linear(pz, [sign(a, j) for j in ix]) for a in ix]
    xr = [linear(px, [sign(b, j) for j in ix]) for b in ix]
    v = [row for j in ix for row in mul(xr[j], pz[j])]
    check(gram(v) == eye(n), "isometry")
    for j in ix:
        target = [row if i // n == j else [0]*n for i, row in enumerate(v)]
        check(mul(v, pz[j]) == target, "exact Z measurement")
    by_b = []
    for b in ix:
        ideal_xv = [v[(i ^ (b * n))] for i in range(n * n)]
        lhs = gram(diff(mul(v, xr[b]), ideal_xv))
        terms = [gram(diff(mul(zr[a], xr[b]), mul(xr[b], zr[a]), sign(a, b)))
                 for a in ix]
        check(lhs == linear(terms, [Q(1, n)]*n), "first Fourier identity")
        by_b.append(lhs)
    avg = linear(by_b, [Q(1, n)]*n)
    terms = []
    for j in ix:
        proj = [[Q(sign(j, row ^ col), n) for col in ix] for row in ix]
        kron = [[proj[i // n][k // n] if i % n == k % n else 0
                 for k in range(n * n)] for i in range(n * n)]
        terms.append(gram(diff(mul(v, px[j]), mul(kron, v))))
    check(avg == linear(terms, [1]*n), "second Fourier identity")
    trace = sum(avg[i][i] for i in ix)
    check((trace == 0) == ideal, "nontrivial Fourier example")
    print("PASS operator Parseval identities,", name, "error Gram trace", trace)


def correction():
    n = 4
    h = [[Q(sign(i, j), 2) for j in range(n)] for i in range(n)]
    for p in range(n):
        for q in range(n):
            u = [[sign(q, j) if i == j ^ p else 0 for j in range(n)]
                 for i in range(n)]
            for basis, mask in ((eye(n), p), (h, q)):
                for j in range(n):
                    test = outer(basis[j])
                    check(mul(tr(u), mul(test, u)) == outer(basis[j ^ mask]),
                          "Pauli frame convention")
    print("PASS correction rule for 16 two-qubit Paulis in both bases")


def main():
    zc, xc = shor()
    channel(zc, xc)
    for basis in (zc, xc):
        for m in (1, 2):
            batched(basis, m)
        boundary(basis)
    calibration()
    ix = range(4)
    fourier("ideal", [[Q(sign(i, j), 2) for j in ix] for i in ix], True)
    fourier("identical bases", eye(4), False)
    a = (1, 2, 3, 4)
    r = [[int(i == j) - Q(a[i]*a[j], 15) for j in ix] for i in ix]
    fourier("rational reflection", r, False)
    correction()
    print("PASS all finite checks (no computational security claim)")


if __name__ == "__main__":
    main()

