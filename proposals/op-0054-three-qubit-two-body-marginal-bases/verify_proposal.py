#!/usr/bin/env python3
"""Checks for: can six orthonormal bases reveal every two-qubit marginal of three qubits?

Run: python3 -BIS -W error verify_proposal.py     (standard library, one thread)

All arithmetic is exact (integers, Gaussian integers, Fractions). The script certifies
6 <= M_min <= 7. It does NOT decide whether six bases suffice.
"""
from fractions import Fraction as Fr
from itertools import combinations, product


def need(ok, message):
    # explicit raise, so python -O cannot remove a check
    if not ok:
        raise SystemExit("FAIL: " + message)


# Gaussian integers are pairs (re, im). One-qubit eigenvectors, not normalised.
def gmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


EIG = {("X", 0): ((1, 0), (1, 0)), ("X", 1): ((1, 0), (-1, 0)),
       ("Y", 0): ((1, 0), (0, 1)), ("Y", 1): ((1, 0), (0, -1)),
       ("Z", 0): ((1, 0), (0, 0)), ("Z", 1): ((0, 0), (1, 0))}


def kron(vectors):
    out = [(1, 0)]
    for v in vectors:
        out = [gmul(a, b) for a in out for b in v]
    return out


def inner(v, w):
    re = im = 0
    for a, b in zip(v, w):
        x = gmul((a[0], -a[1]), b)
        re, im = re + x[0], im + x[1]
    return re, im


def apply(word, v):
    """Pauli string times a vector; qubit 0 is the leftmost letter."""
    n, out = len(word), [None] * len(v)
    for x, a in enumerate(v):
        y, phase = x, (1, 0)
        for q, letter in enumerate(word):
            bit = (x >> (n - 1 - q)) & 1
            if letter in "XY":
                y ^= 1 << (n - 1 - q)
            if letter == "Y":
                phase = gmul(phase, (0, -1 if bit else 1))
            if letter == "Z" and bit:
                phase = gmul(phase, (-1, 0))
        out[y] = gmul(phase, a)
    return out


def words(n):
    return ["".join(w) for w in product("IXYZ", repeat=n)]


def weight(w):
    return sum(c != "I" for c in w)


def is_basis(vectors):
    d = len(vectors[0])
    return len(vectors) == d and all(
        (inner(v, w) == (0, 0)) == (i != j) for i, v in enumerate(vectors) for j, w in enumerate(vectors))


def expectations(v, ws):
    """Exact Pauli expectation values of a vector, normalised by its length."""
    norm, out = inner(v, v)[0], []
    for w in ws:
        re, im = inner(v, apply(w, v))
        need(im == 0, "expectation value must be real")
        out.append(Fr(re, norm))
    return out


def reduce_rows(rows):
    """Row echelon form over Q, as {pivot column: row}."""
    piv = {}
    for r in rows:
        r = clear(r, piv)
        p = next((i for i, x in enumerate(r) if x), None)
        if p is not None:
            piv[p] = [x / r[p] for x in r]
    return piv


def clear(r, piv):
    r = list(r)
    for p in sorted(piv):
        if r[p]:
            c = r[p]
            r = [x - c * y for x, y in zip(r, piv[p])]
    return r


def analyse(settings, n):
    """Return (number of covered targets of weight 1 or 2, dimension of the span)."""
    ws = words(n)
    rows = [expectations(v, ws) for basis in settings for v in basis]
    piv = reduce_rows(rows)
    covered = 0
    for k, w in enumerate(ws):
        if 0 < weight(w) <= 2:
            unit = [Fr(int(i == k)) for i in range(len(ws))]
            covered += not any(clear(unit, piv))
    return covered, len(piv)


# --- the seven adaptive settings -------------------------------------------
def adaptive(first, u, plus, minus):
    """Measure qubit `first` along u. Then the next two qubits (cyclically) are
    measured along plus = (a, b) or minus = (a, b), depending on the outcome."""
    out = []
    for s, a, b in product((0, 1), repeat=3):
        axes = minus if s else plus
        v = [None] * 3
        v[first] = EIG[u, s]
        v[(first + 1) % 3] = EIG[axes[0], a]
        v[(first + 2) % 3] = EIG[axes[1], b]
        out.append(kron(v))
    return out


def fixed(axes):
    return [kron([EIG[c, b] for c, b in zip(axes, bits)]) for bits in product((0, 1), repeat=len(axes))]


RULE_A = ("Z", ("X", "Z"), ("Y", "Y"))
RULE_B = ("X", ("Z", "X"), ("Y", "Y"))
SEVEN = [adaptive(q, *RULE_A) for q in range(3)] + [adaptive(q, *RULE_B) for q in range(3)] + [fixed("YYY")]
TARGETS = 36            # 9 one-qubit and 27 two-qubit Pauli strings


def seven_settings():
    need(sum(0 < weight(w) <= 2 for w in words(3)) == TARGETS, "number of targets")
    need(all(is_basis(b) for b in SEVEN), "each setting must be an orthogonal basis")
    got = analyse(SEVEN, 3)
    need(got == (TARGETS, 50), "seven settings " + str(got))
    print("PASS upper bound: seven adaptive Pauli settings determine all 36 one- and two-qubit Pauli averages; span dimension 50")
    three = [[x for w, x in zip(words(3), expectations(v, words(3))) if weight(w) == 3] for b in SEVEN for v in b]
    need(len(reduce_rows(three)) == 13, "dimension of the three-body parts")
    print("PASS counting argument: three-body parts span 13 dimensions, and 49 - 13 = 36")
    counts = [analyse(SEVEN[:i] + SEVEN[i + 1:], 3)[0] for i in range(7)]
    need(max(counts) < TARGETS, "a six-setting subset passed")
    print("PASS negative control: removing any one setting fails; covered targets", counts)
    frozen = [adaptive(q, u, p, p) for u, p, m in (RULE_A, RULE_B) for q in range(3)] + [fixed("YYY")]
    got = analyse(frozen, 3)[0]
    need(got < TARGETS, "settings without feed-forward passed")
    print("PASS negative control: the same settings without feed-forward cover only", got, "of 36")


def lower_bound():
    # A basis gives 8 probabilities with fixed sum, so at most 7 new real numbers.
    need(all(analyse([b], 3)[1] == 8 for b in SEVEN), "one basis spans 8 dimensions with the identity")
    need(5 * 7 < TARGETS <= 6 * 7, "dimension count")
    print("PASS lower bound: 5 x 7 = 35 < 36, so at least six bases; 6 x 7 = 42 does not exclude six")


def commuting_limit():
    """Largest commuting set of Pauli strings of weight 1 or 2 (a lower bound on alpha)."""
    ws = [w for w in words(3) if 0 < weight(w) <= 2]
    ok = {(a, b): sum(x != y and "I" not in (x, y) for x, y in zip(a, b)) % 2 == 0 for a in ws for b in ws}
    best = 0

    def grow(size, rest):
        nonlocal best
        best = max(best, size)
        for i, w in enumerate(rest):
            if size + len(rest) - i > best:
                grow(size + 1, [x for x in rest[i + 1:] if ok[w, x]])
    grow(0, ws)
    need(best == 6, "commuting set " + str(best))
    need(TARGETS <= 5 * 7 + best, "structural bound")
    print("PASS structural bound of arXiv:2610.36525 is satisfied at six: 36 <= 5 x 7 + 6, so it does not exclude six")


def nonadaptive():
    # rows of a 9 x 4 orthogonal array, restricted to three qubits
    nine = [fixed("XYZ"[i] + "XYZ"[j] + "XYZ"[(i + j) % 3]) for i, j in product(range(3), repeat=2)]
    need(analyse(nine, 3)[0] == TARGETS, "nine Pauli settings")
    need(max(analyse(nine[:i] + nine[i + 1:], 3)[0] for i in range(9)) < TARGETS, "eight of nine passed")
    print("PASS known benchmark: nine fixed Pauli settings work, and no eight of these nine do")


def two_qubits():
    # five mutually unbiased bases, as joint eigenbases of commuting Pauli pairs
    groups = [("XI", "IX"), ("YI", "IY"), ("ZI", "IZ"), ("XY", "YZ"), ("YX", "ZY")]
    bases = []
    for g, h in groups:
        vecs = []
        for s, t in product((1, -1), repeat=2):
            for start in range(4):        # project a unit vector on the joint eigenspace
                v = [(int(i == start), 0) for i in range(4)]
                for p, sign in ((g, s), (h, t)):
                    w = apply(p, v)
                    v = [(a[0] + sign * b[0], a[1] + sign * b[1]) for a, b in zip(v, w)]
                if any(x != (0, 0) for x in v):
                    vecs.append(v)
                    break
        need(is_basis(vecs), "two-qubit basis")
        bases.append(vecs)
    need(analyse(bases, 2) == (15, 16), "five two-qubit bases")
    need(all(analyse(list(c), 2)[0] < 15 for c in combinations(bases, 4)), "four two-qubit bases passed")
    print("PASS smaller case: two qubits need and reach five bases; every four of these five fail")


if __name__ == "__main__":
    seven_settings()
    lower_bound()
    commuting_limit()
    nonadaptive()
    two_qubits()
    print("Scope: certified bracket 6 <= M_min <= 7. Whether six bases suffice stays OPEN.")
