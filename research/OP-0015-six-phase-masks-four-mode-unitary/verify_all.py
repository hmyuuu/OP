#!/usr/bin/env python3
"""Exact, offline checks for the four-mode optical depth proposal.

No arguments: check the mathematics and exercise deliberate failures.
--proposal: also validate the neighboring issue draft and test damaged copies.
--check-swap: read six rows of four integer exponents from JSON on stdin.
Rows run from the leftmost mask D6 to the rightmost mask D1.
All certificate arithmetic is exact. This does not decide universality.
"""
import os
for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[variable] = "1"

import argparse
from fractions import Fraction
from functools import reduce
from itertools import permutations
import json
from pathlib import Path
import re
import sys


class Rejected(ValueError):
    pass


def require(ok, reason):
    if not ok:
        raise Rejected(reason)


def negative(name, function, expected):
    try:
        function()
    except Rejected as error:
        require(str(error) == expected, "wrong rejection for " + name + ": " + str(error))
        print("REJECT (expected) " + name + " | " + str(error))
    else:
        raise Rejected("accepted a failing control: " + name)


# A monomial has exponents (k, a, b, c, d) for zeta=exp(i*pi/4)
# and four independent unit phases. Reduce zeta^4 = -1, but never
# reduce the independent phase powers modulo any integer.
class Poly:
    def __init__(self, terms=()):
        data = {}
        for key, coeff in terms:
            sign, k = divmod(key[0], 4)
            key = (k,) + key[1:]
            data[key] = data.get(key, 0) + (-coeff if sign % 2 else coeff)
        self.data = {key: v for key, v in data.items() if v}

    def __add__(self, other):
        return Poly(list(self.data.items()) + list(other.data.items()))

    def __neg__(self):
        return Poly((key, -c) for key, c in self.data.items())

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        return Poly((tuple(x+y for x, y in zip(k, h)), a*b)
                    for k, a in self.data.items() for h, b in other.data.items())

    def star(self):
        return Poly((tuple(-v for v in key), c) for key, c in self.data.items())

    def __eq__(self, other):
        return isinstance(other, Poly) and self.data == other.data


def z(k, denominator=1):
    return Poly([((k, 0, 0, 0, 0), Fraction(1, denominator))])


def variable(j):
    return Poly([((0,) + tuple(int(j == i) for i in range(4)), 1)])


ix = range(4)
zero, one, half, imag = Poly(), z(0), z(0, 2), z(2)


def matrix(entry):
    return [[entry(r, c) for c in ix] for r in ix]


def diag(values):
    return matrix(lambda r, c: values[r] if r == c else zero)


def perm(images):
    return matrix(lambda r, c: one if images[c] == r else zero)


def adj(A):
    return matrix(lambda r, c: A[c][r].star())


def matmul(A, B):
    return matrix(lambda r, c: sum((A[r][k]*B[k][c] for k in ix), zero))


def product(*matrices):
    return reduce(matmul, matrices)


def trace(A):
    return sum((A[j][j] for j in ix), zero)


def paired(A):
    order = [0, 2, 1, 3]
    return matrix(lambda r, c: A[order[r]][order[c]])


I = perm([0, 1, 2, 3])
X = perm([1, 2, 3, 0])
J = perm([0, 3, 2, 1])
P = perm([0, 1, 3, 2])
F = matrix(lambda r, c: z(-2*r*c, 2))
q = [variable(j) for j in ix]
D = diag(q)


def g(A):
    return trace(product(A, X, adj(A), X))


def check_five():
    require(product(F, adj(F)) == I and product(F, F) == J and
            product(J, J) == I and product(F, J) == adj(F), "Fourier convention")
    C = product(F, D, adj(F))
    require(product(C, X) == product(X, C), "shift commutation")
    require(product(J, C, J) == product(F, product(J, D, J), adj(F)),
            "reversed circulant")
    require(product(J, D, J) == diag([q[0], q[3], q[2], q[1]]), "reversed mask")
    require(g(D) == zero, "diagonal trace")
    require(g(product(D, P)) == q[2]*q[3].star(), "rephased swap trace")
    require(g(product(D, P))*g(product(D, P)).star() == one, "trace modulus")
    # |g(Q)-g(W)| <= (||Q||_F + ||W||_F) ||Q-W||_F for 4x4 unitaries.
    gap_squared = Fraction(1, (2+2)**2 * (2*4))
    require(gap_squared == Fraction(1, 128), "normalized gap")
    print("PASS Fourier sign, unitarity, reversal, symbolic circulant commutation")
    print("PASS five masks | g(D)=0, g(diag(q)P)=q3*conj(q4), squared chordal gap >= 1/128")


# The exponent rows below follow note [74] of arXiv:2510.19397v3.
A = [0, -1, 2, 1]
B = [0, -2, 0, -2]
R = [0, 3, 0, -3]
swap_rows = [A, B, [-a for a in A], A, [-b for b in B], R]


def masks(rows):
    require(type(rows) is list and len(rows) == 6, "expected six masks")
    for row in rows:
        require(type(row) is list and len(row) == 4, "expected four entries per mask")
        require(all(type(v) is int for v in row), "expected integer exponents")
    return [diag([z(v % 8) for v in row]) for row in rows]


def synthesize(rows):
    first, *rest = masks(rows)
    out = first
    for mask in rest:
        out = product(out, F, mask)
    return out


def check_swap(rows):
    require(synthesize(rows) == P, "exact swap mismatch")


def shift_masks(rows, a, b):
    # X^a U X^b. Move each shift through its nearest mask, then use
    # X^a F = F diag(i^(a*k)) and F X^b = diag(i^(-b*k)) F.
    m = [row[:] for row in rows]
    m[0] = [rows[0][(k-a) % 4] for k in ix]
    m[1] = [rows[1][k]+2*a*k for k in ix]
    m[-2] = [rows[-2][k]-2*b*k for k in ix]
    m[-1] = [rows[-1][(k+b) % 4] for k in ix]
    return m


def check_permutations():
    # Two quadratic-phase seeds and the paper's swap. Compare every
    # product directly to an independently constructed permutation matrix.
    reached = set()
    flat = [0]*4
    seeds = []
    for sign in (1, -1):
        h = [sign*k*k for k in ix]
        H = diag([z(v) for v in h])
        scalar = diag([z(sign)] * 4)
        require(product(H, F, H, F, H) == product(scalar, F if sign == 1 else adj(F)),
                "quadratic phase identity")
        rows = [[u-sign for u in h], h, h, flat, flat, flat]
        seeds.append((rows, [(sign*k) % 4 for k in ix], 4))
    seeds.append((swap_rows, [0, 1, 3, 2], 16))
    for rows, mapping, expected in seeds:
        orbit = set()
        for a in ix:
            for b in ix:
                target = tuple((mapping[(k+b) % 4]+a) % 4 for k in ix)
                require(synthesize(shift_masks(rows, a, b)) == perm(target),
                        "permutation witness mismatch")
                orbit.add(target)
        require(len(orbit) == expected and reached.isdisjoint(orbit), "wrong shift orbit")
        reached.update(orbit)
    require(reached == set(permutations(ix)), "missing permutation")
    print("PASS six masks | quadratic identities, disjoint orbits 4+4+16, 24 permutations (48 products)")


def check_seven():
    # Compare both sides of the paired-basis identities as Laurent
    # polynomials in u=exp(i*alpha), v=exp(i*beta), with no sampling.
    u, v = q[:2]
    ca, cb = [(t+t.star())*half for t in (u, v)]
    sa, sb = [(t-t.star())*z(-2, 2) for t in (u, v)]
    rotation = [[ca, zero, -sa, zero], [zero, cb, zero, -sb],
                [sa, zero, ca, zero], [zero, sb, zero, cb]]
    h = (z(1)+z(-1))*half
    Q = [[h, h, zero, zero], [h, -h, zero, zero],
         [zero, zero, imag*h, h], [zero, zero, imag*h, -h]]
    require(product(Q, adj(Q)) == I, "pair basis")
    C = product(F, diag([u, v, u.star(), v.star()]), adj(F))
    require(paired(C) == product(Q, rotation, adj(Q)), "cosine-sine circulant")
    T = product(F, diag([u, u.star(), u, u.star()]), adj(F))
    require(T == matrix(lambda r, c: ca if r == c else
                        imag*sa if (r-c) % 4 == 2 else zero), "common mixer")
    # Eq. (10) to seven masks: test the placement of the residual J.
    rows = [[k*k + (j+1)*k + j for k in ix] for j in range(7)]
    a, l, b, m, c, n, d = [diag([z(k) for k in row]) for row in rows]
    raw = product(a, F, l, adj(F), b, F, m, adj(F), c, F, n, adj(F), d)
    flip = lambda Z: product(J, Z, J)
    converted = product(a, F, l, F, flip(b), F, flip(m), F, c, F, n, F, flip(d))
    require(product(raw, J) == converted and raw != converted, "residual reversal")
    print("PASS seven masks | symbolic pair identities and one exact reversal test")


HEADINGS = ["Field", "Statement", "Best known result", "Why it matters",
            "How an answer can be checked", "Sources", "Materials", "Tools used",
            "AI trajectory", "Contributors", "Confirmation", "Credit consent"]


def check_draft(doc):
    require(doc.startswith("# [New problem] "), "wrong title prefix")
    require(re.findall(r"^### (.+)$", doc, re.M) == HEADINGS, "wrong issue headings")
    sections = dict(zip(HEADINGS, re.split(r"^### .+$", doc, flags=re.M)[1:]))
    require(all(v.strip() for v in sections.values()), "empty section")
    require("D_6 F D_5 F D_4 F D_3 F D_2 F D_1" in sections["Statement"],
            "wrong six-mask product")
    require(r"6\le M_{\min}\le7" in sections["Best known result"],
            "missing depth bracket")
    for identifier in ("2510.19397v3", "2002.01371v5"):
        require("https://arxiv.org/pdf/" + identifier in sections["Sources"],
                "missing versioned PDF")
    require(doc.count("- [ ] ") == 4 and not re.search(r"\[[xX]\]", doc),
            "consent must be left to the contributor")


def run(include_draft):
    check_five()
    check_swap(swap_rows)
    print("PASS six masks | note [74] realizes P=(3 4) exactly, including global phase")
    check_permutations()
    check_seven()
    for label, index, value in [("one phase changed", 1, -1),
                                ("global phase changed", None, 1)]:
        bad = [row[:] for row in swap_rows]
        if index is None:
            bad[0] = [j+value for j in bad[0]]
        else:
            bad[1][index] = value
        negative(label, lambda: check_swap(bad), "exact swap mismatch")
    negative("wrong depth", lambda: check_swap(swap_rows[:-1]), "expected six masks")
    negative("ragged mask", lambda: check_swap([A[:3]]+swap_rows[1:]),
             "expected four entries per mask")
    negative("boolean phase", lambda: check_swap([[False]+A[1:]]+swap_rows[1:]),
             "expected integer exponents")
    negative("flat masks", lambda: check_swap([[0]*4 for _ in range(6)]),
             "exact swap mismatch")
    if include_draft:
        draft = Path(__file__).with_name("proposal.md").read_text(encoding="utf-8")
        check_draft(draft)
        print("PASS issue title, 12 ordered headings, depth, PDF links and pending consent")
        for key, value, error in [
            ("### Sources", "### Bibliography", "wrong issue headings"),
            ("D_6 F D_5", "D_5", "wrong six-mask product"),
            (r"6\le M_", r"5\le M_", "missing depth bracket"),
            ("pdf/2510.19397v3", "pdf/2510.19397v2", "missing versioned PDF"),
            ("- [ ] ", "- [x] ", "consent must be left to the contributor")]:
            negative("altered draft " + key.strip(),
                     lambda: check_draft(draft.replace(key, value, 1)), error)
    print("PASS baseline and controls only | six-mask universality remains undecided here")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--proposal", action="store_true")
    group.add_argument("--check-swap", action="store_true")
    args = parser.parse_args()
    try:
        if args.check_swap:
            check_swap(json.load(sys.stdin))
            print("PASS exact swap witness only")
        else:
            run(args.proposal)
    except (ValueError, OSError) as exc:
        sys.exit("FAIL " + str(exc))
