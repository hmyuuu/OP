#!/usr/bin/env python3
"""Exact checks for the proposal: five-dimensional anticoherent subspace at spin 11/2?

Standard library only.  Run:   python3 -I verify_proposal.py
Test a claimed subspace with:  python3 -I verify_proposal.py --candidate FILE

FILE is JSON: a list of 5 vectors.  Each vector has 12 entries, for
m = 11/2, 9/2, ..., -11/2.  An entry is a string such as "0", "-3/5",
"2*sqrt(7)" or "1/3+sqrt(2)", or a pair ["real part", "imaginary part"].
Vectors do not need to be normalized or orthogonal.

The default run checks the known bounds.  It does not decide the question.
"""
import json
import re
import sys
from fractions import Fraction as Q
from itertools import permutations
from math import comb

FAILED = []


def report(name, ok):
    print(("PASS  " if ok else "FAIL  ") + name)
    if not ok:
        FAILED.append(name)


# ---------- exact numbers: sums of rational multiples of square roots ----------
def split_square(n):
    """n = s*s*r with r squarefree."""
    s, r, p = 1, 1, 2
    while p * p <= n:
        e = 0
        while n % p == 0:
            n //= p
            e += 1
        s *= p ** (e // 2)
        r *= p ** (e % 2)
        p += 1
    return s, r * n


class Surd:
    """Finite sum  q_r*sqrt(r), r squarefree.  It is zero only if every q_r is zero."""

    def __init__(self, terms=None):
        self.t = {r: q for r, q in (terms or {}).items() if q}

    @staticmethod
    def root(n, q=1):
        s, r = split_square(n)
        return Surd({r: Q(q) * s})

    def __add__(self, o):
        t = dict(self.t)
        for r, q in o.t.items():
            t[r] = t.get(r, Q(0)) + q
        return Surd(t)

    def __neg__(self):
        return Surd({r: -q for r, q in self.t.items()})

    def __sub__(self, o):
        return self + (-o)

    def __mul__(self, o):
        out = Surd()
        for a, p in self.t.items():
            for b, q in o.t.items():
                out = out + Surd.root(a * b, p * q)
        return out

    def zero(self):
        return not self.t


ZERO, ONE = Surd(), Surd({1: Q(1)})


def cmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def cadd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def conj(a):
    return (a[0], -a[1])


def czero(a):
    return a[0].zero() and a[1].zero()


# ---------- the definition: all matrix elements of Jz, J+ and J- vanish ----------
def inner(u, v):
    s = (ZERO, ZERO)
    for a, b in zip(u, v):
        s = cadd(s, cmul(conj(a), b))
    return s


def jz(v):
    n = len(v) - 1
    return [cmul((Surd({1: Q(n - 2 * i, 2)}), ZERO), v[i]) for i in range(n + 1)]


def jminus(v):
    n = len(v) - 1
    return [(ZERO, ZERO)] + [
        cmul((Surd.root((i + 1) * (n - i)), ZERO), v[i]) for i in range(n)]


def independent(vs):
    """Gram determinant is not zero."""
    k = len(vs)
    g = [[inner(u, v) for v in vs] for u in vs]
    det = (ZERO, ZERO)
    for p in permutations(range(k)):
        sign = 1
        for a in range(k):
            for b in range(a):
                if p[b] > p[a]:
                    sign = -sign
        term = (Surd({1: Q(sign)}), ZERO)
        for a in range(k):
            term = cmul(term, g[a][p[a]])
            if czero(term):
                break
        det = cadd(det, term)
    return not czero(det)


def anticoherent_subspace(vs, dim, k):
    """True if vs is a basis of a k-dimensional subspace with P J_a P = 0."""
    if len(vs) != k or any(len(v) != dim for v in vs):
        return False
    for u in vs:
        for v in vs:
            # J+ needs no extra test: <u|J+|v> is the conjugate of <v|J-|u>.
            if not czero(inner(u, jz(v))) or not czero(inner(u, jminus(v))):
                return False
    return independent(vs)


def vec(dim, entries):
    """entries: {index: (sign, n)} means sign*sqrt(n) at that index."""
    v = [(ZERO, ZERO)] * dim
    for i, (s, n) in entries.items():
        v[i] = (Surd.root(n, s), ZERO)
    return v


EXAMPLE_4_OF_12 = [
    vec(12, {0: (1, 4), 3: (1, 1), 9: (1, 7)}),
    vec(12, {11: (1, 4), 8: (-1, 1), 2: (1, 7)}),
    vec(12, {1: (1, 8), 4: (-1, 11), 7: (1, 35)}),
    vec(12, {10: (1, 8), 7: (1, 11), 4: (-1, 35)}),
]
# The next two examples are Eqs. (D10) and (D7) of Phys. Rev. A 111, 022435 (2025), rescaled.
EXAMPLE_4_OF_10 = [
    vec(10, {3: (1, 5), 7: (-1, 3)}),
    vec(10, {2: (1, 3), 6: (1, 5)}),
    vec(10, {4: (1, 18), 8: (1, 45)}),
    vec(10, {1: (1, 45), 5: (-1, 18)}),
]
EXAMPLE_4_OF_10[2][0] = EXAMPLE_4_OF_10[3][9] = (Surd.root(5), Surd.root(28))
EXAMPLE_3_OF_7 = [
    vec(7, {0: (1, 2), 5: (1, 3)}),
    vec(7, {1: (-1, 3), 6: (1, 2)}),
    vec(7, {3: (1, 1)}),
]
EXAMPLE_4_OF_11 = [
    vec(11, {5: (1, 1)}),
    vec(11, {0: (1, 1), 10: (1, 1)}),
    vec(11, {2: (1, 2), 7: (1, 3)}),
    vec(11, {3: (1, 3), 8: (-1, 2)}),
]
EXAMPLE_3_OF_9 = [
    vec(9, {0: (1, 1), 8: (1, 1)}),
    vec(9, {2: (1, 1), 6: (1, 1)}),
    vec(9, {4: (1, 1)}),
]
EXAMPLE_2_OF_5 = [vec(5, {0: (1, 1), 4: (1, 1)}), vec(5, {2: (1, 1)})]


# ---------- rational form of the spin matrices (basis |i>/sqrt(C(N,i))) ----------
def mm(a, b):
    n = len(a)
    out = [[Q(0)] * n for _ in range(n)]
    for i in range(n):
        for l in range(n):
            if a[i][l]:
                for k in range(n):
                    if b[l][k]:
                        out[i][k] += a[i][l] * b[l][k]
    return out


def lin(*pairs):
    n = len(pairs[0][1])
    return [[sum((c * m[i][k] for c, m in pairs), Q(0)) for k in range(n)] for i in range(n)]


def rational_spin(n):
    d = n + 1
    z = [[Q(n - 2 * i, 2) if i == k else Q(0) for k in range(d)] for i in range(d)]
    p = [[Q(n - k + 1) if i == k - 1 else Q(0) for k in range(d)] for i in range(d)]
    m = [[Q(k + 1) if i == k + 1 else Q(0) for k in range(d)] for i in range(d)]
    return z, p, m


def sandwich(x, spin):
    """sum_a J_a X J_a"""
    z, p, m = spin
    return lin((Q(1), mm(mm(z, x), z)), (Q(1, 2), mm(mm(p, x), m)), (Q(1, 2), mm(mm(m, x), p)))


def spin_ok(n):
    z, p, m = rational_spin(n)
    one = [[Q(i == k) for k in range(n + 1)] for i in range(n + 1)]
    j = Q(n, 2)
    return (lin((Q(1), mm(p, m)), (Q(-1), mm(m, p))) == lin((Q(2), z))
            and lin((Q(1), mm(z, p)), (Q(-1), mm(p, z))) == p
            and sandwich(one, (z, p, m)) == lin((j * (j + 1), one)))


def recoupling_ok(n, factor=lambda j, L: j * (j + 1) - Q(L * (L + 1), 2)):
    """sum_a J_a T J_a = [j(j+1)-L(L+1)/2] T for T = (J+)^L, all L = 0..2j."""
    spin = rational_spin(n)
    t = [[Q(i == k) for k in range(n + 1)] for i in range(n + 1)]
    for L in range(n + 1):
        if not any(any(r) for r in t):
            return False
        if sandwich(t, spin) != lin((factor(Q(n, 2), L), t)):
            return False
        t = mm(t, spin[1])
    return True


def dimension_allowed(n, k):
    """Weights A_L >= 0 (L>=2) with sum A_L = k-k^2/D and sum L(L+1)A_L = 2j(j+1)k."""
    j, d = Q(n, 2), n + 1
    return 2 * j * (j + 1) * k <= n * (n + 1) * (k - Q(k * k, d))


# ---------- the equality case k = j ----------
def top_rank_form_ok(n):
    """S_ik = (-1)^k w_i w_k t_(i-k), w_i^2 = C(N,i), is a tensor of rank L = 2j."""
    spin, j = rational_spin(n), Q(n, 2)
    for d in range(-n, n + 1):
        # In the rational basis S becomes (-1)^k C(N,k) t_(i-k).
        s = [[Q((-1) ** k * comb(n, k)) if i - k == d else Q(0) for k in range(n + 1)]
             for i in range(n + 1)]
        if sandwich(s, spin) != lin((j * (j + 1) - Q(n * (n + 1), 2), s)):
            return False
    return True


def diagonal_formula_ok(n):
    """(S^2)_ii = C(N,i) sum_l C(N,l) |t_(i-l)|^2 for a Hermitian S (Gaussian integers)."""
    t = {0: (3, 0)}
    for d in range(1, n + 1):
        re_, im_ = (d * d) % 7 - 3, (5 * d) % 11 - 4
        t[d], t[-d] = (re_, im_), ((-1) ** d * re_, -(-1) ** d * im_)
    for i in range(n + 1):
        re_ = im_ = 0
        for l in range(n + 1):
            a, b = t[i - l], t[l - i]
            f = (-1) ** (i + l) * comb(n, i) * comb(n, l)
            re_ += f * (a[0] * b[0] - a[1] * b[1])
            im_ += f * (a[0] * b[1] + a[1] * b[0])
        right = comb(n, i) * sum(comb(n, l) * (t[i - l][0] ** 2 + t[i - l][1] ** 2)
                                 for l in range(n + 1))
        if (re_, im_) != (right, 0):
            return False
    return True


def certificate_ok(n, y):
    """Integers y_0..y_j that contradict the diagonal equations when t_N = 0.

    Equation i:  sum_l C(N,l) x_|i-l| - (-1)^i b t_0 = g / C(N,i),  x_d >= 0, g > 0, x_N = 0.
    """
    if n % 2 or len(y) != n // 2 + 1:
        return False
    for d in range(n):
        if sum(y[i] * sum(comb(n, l) for l in range(n + 1) if abs(i - l) == d)
               for i in range(len(y))) < 0:
            return False
    return (sum((-1) ** i * c for i, c in enumerate(y)) == 0
            and sum(Q(c, comb(n, i)) for i, c in enumerate(y)) < 0)


CERTIFICATES = {
    4: [-1, 8, 1, -5, 3],
    5: [-1, 10, 0, -6, 5, 0],
    6: [-1, 12, 0, -3, 7, -3, 0],
    7: [-1, 14, 0, 0, 0, -8, 7, 0],
    8: [-1, 16, 0, 0, 0, -2, 0, -7, 8],
    9: [-1, 18, 0, 0, 0, 0, 0, -9, 10, 0],
    10: [-1, 20, 0, 0, 0, -2, 0, 0, 0, -8, 11],
}


# ---------- candidate files ----------
TERM = re.compile(r"([+-]?)(?:(\d+(?:/\d+)?)(?:\*sqrt\((\d+)\))?|sqrt\((\d+)\))")


def parse_real(s):
    s, pos, out = str(s).replace(" ", ""), 0, Surd()
    if not s:
        raise ValueError("empty entry")
    while pos < len(s):
        m = TERM.match(s, pos)
        if not m or (pos and not m.group(1)):
            raise ValueError("cannot read exact number: " + s)
        q = Q(m.group(2) or 1) * (-1 if m.group(1) == "-" else 1)
        out = out + Surd.root(int(m.group(3) or m.group(4) or 1), q)
        pos = m.end()
    return out


def parse_candidate(data):
    return [[(parse_real(e[0]), parse_real(e[1])) if isinstance(e, list)
             else (parse_real(e), ZERO) for e in v] for v in data]


def check_candidate(path):
    try:
        with open(path) as f:
            vs = parse_candidate(json.load(f))
    except (ValueError, OSError, IndexError, TypeError, ZeroDivisionError) as e:
        print("CANDIDATE REJECTED:", e)
        return 1
    if anticoherent_subspace(vs, 12, 5):
        print("CANDIDATE ACCEPTED: exact five-dimensional anticoherent subspace at spin 11/2")
        return 0
    print("CANDIDATE REJECTED: not five independent vectors of length 12 with P J_a P = 0")
    return 1


def main():
    print("-- Known subspaces (exact square roots)")
    report("spin 11/2: a subspace of dimension 4 exists", anticoherent_subspace(EXAMPLE_4_OF_12, 12, 4))
    a, b, c, d = EXAMPLE_4_OF_12
    i_ = (ZERO, ONE)
    mixed = [[cadd(x, cmul(i_, y)) for x, y in zip(a, c)], b,
             [cadd(cmul(i_, x), y) for x, y in zip(d, c)], d]
    report("spin 11/2: the same subspace in a complex non-orthogonal basis",
           anticoherent_subspace(mixed, 12, 4))
    report("spin 5: a subspace of dimension 4 exists", anticoherent_subspace(EXAMPLE_4_OF_11, 11, 4))
    report("spin 9/2: the published subspace of dimension 4", anticoherent_subspace(EXAMPLE_4_OF_10, 10, 4))
    report("spin 3: the published subspace of dimension 3", anticoherent_subspace(EXAMPLE_3_OF_7, 7, 3))
    report("spin 4: a subspace of dimension 3 exists", anticoherent_subspace(EXAMPLE_3_OF_9, 9, 3))
    report("spin 2: a subspace of dimension 2 exists", anticoherent_subspace(EXAMPLE_2_OF_5, 5, 2))

    print("-- Upper bound k <= j")
    report("spin matrices: commutators and Casimir, 2j = 1..12", all(spin_ok(n) for n in range(1, 13)))
    report("recoupling identity for every tensor rank, 2j = 2..12",
           all(recoupling_ok(n) for n in range(2, 13)))
    report("the weights allow k exactly when k <= j, 2j = 2..40",
           all(dimension_allowed(n, k) == (2 * k <= n) for n in range(2, 41) for k in range(1, n + 1)))
    report("spin 11/2: dimension 5 passes this bound, dimension 6 does not",
           dimension_allowed(11, 5) and not dimension_allowed(11, 6))

    print("-- The case k = j is impossible for j = 4..10")
    report("form of a tensor of rank 2j, j = 4, 5, 6", all(top_rank_form_ok(2 * j) for j in (4, 5, 6)))
    report("diagonal of the square, j = 4..10", all(diagonal_formula_ok(2 * j) for j in range(4, 11)))
    for j, y in CERTIFICATES.items():
        report("integer certificate excludes dimension %d at spin %d" % (j, j), certificate_ok(2 * j, y))

    print("-- Negative controls (each must be rejected)")
    bad = [list(v) for v in EXAMPLE_4_OF_12]
    bad[1] = vec(12, {11: (1, 4), 8: (1, 1), 2: (1, 7)})
    report("wrong sign in the spin-11/2 example", not anticoherent_subspace(bad, 12, 4))
    bad = [list(v) for v in EXAMPLE_4_OF_12]
    bad[0] = vec(12, {0: (1, 4), 3: (1, 1), 9: (1, 6)})
    report("wrong weight in the spin-11/2 example", not anticoherent_subspace(bad, 12, 4))
    bad = [list(v) for v in EXAMPLE_4_OF_10]
    bad[2][0] = (Surd.root(33), ZERO)
    report("published spin-9/2 example without its complex phase", not anticoherent_subspace(bad, 10, 4))
    report("four vectors presented as dimension 5", not anticoherent_subspace(EXAMPLE_4_OF_12, 12, 5))
    twice = EXAMPLE_4_OF_12 + [EXAMPLE_4_OF_12[0]]
    report("a repeated fifth vector", not anticoherent_subspace(twice, 12, 5))
    extra = [vec(12, {i: (1, 1), 11 - i: (s, 1)}) for i in range(6) for s in (1, -1)]
    report("the example plus any of 12 simple fifth vectors",
           not any(anticoherent_subspace(EXAMPLE_4_OF_12 + [e], 12, 5) for e in extra))
    eigen = [vec(12, {i: (1, 1)}) for i in range(0, 10, 2)]
    report("five Jz eigenstates", not anticoherent_subspace(eigen, 12, 5))
    report("single coherent state", not anticoherent_subspace([vec(12, {0: (1, 1)})], 12, 1))
    report("recoupling identity with L(L+1) in place of L(L+1)/2",
           not recoupling_ok(11, lambda j, L: j * (j + 1) - L * (L + 1)))
    report("published value floor(j+1) at spins 1..10",
           not any(dimension_allowed(2 * j, j + 1) for j in range(1, 11)))
    report("no certificate at spin 2, where dimension 2 exists",
           not any(certificate_ok(4, [a, b, c]) for a in range(-9, 10)
                   for b in range(-9, 10) for c in range(-9, 10)))
    report("certificate for spin 4 with one entry changed", not certificate_ok(8, [-1, 8, 1, -5, 4]))
    report("certificate offered for half-integer spin 11/2", not certificate_ok(11, [-1, 8, 1, -5, 3, 0]))
    try:
        parse_candidate([["0.123"]])
        decimal_ok = False
    except ValueError:
        decimal_ok = True
    report("decimal input in a candidate file", decimal_ok)

    print()
    print("Open: is the largest dimension at spin 11/2 equal to 4 or 5?")
    if FAILED:
        print("RESULT: %d CHECK(S) FAILED" % len(FAILED))
        return 1
    print("RESULT: ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--candidate":
        sys.exit(check_candidate(sys.argv[2]))
    if len(sys.argv) != 1:
        print(__doc__)
        sys.exit(2)
    sys.exit(main())
