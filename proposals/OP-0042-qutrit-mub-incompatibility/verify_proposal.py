#!/usr/bin/env python3
"""Check the four-qutrit-basis benchmark or a strict upper witness, exactly.

Default: run the benchmark and negative controls. With --witness, read one JSON
object from stdin, with keys E, X, Y. E and X are four lists of 1..9 matrices
each, indexed by setting then outcome. Y is a single matrix. Each matrix is
three rows of three entries. An entry is an integer, a rational string such
as "2/3", or [a,b,c,d] for a+b*w+c*sqrt(5)+d*w*sqrt(5), w=exp(2*pi*i/3).
Use integers or rational strings for coefficients. No floating-point inputs.
X and Y need not be normalized. Exit 0 in this mode requires a strict witness.
"""
import json
import sys
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from typing import NamedTuple


def require(ok, message):
    if not ok:
        raise ValueError(message)


class F(NamedTuple):
    # w^2 = -1-w. The real subfield has b=d=0.
    a: Q = 0
    b: Q = 0
    c: Q = 0
    d: Q = 0

    def __add__(self, y):
        return F(self.a+y.a, self.b+y.b, self.c+y.c, self.d+y.d)

    def __sub__(self, y):
        return F(self.a-y.a, self.b-y.b, self.c-y.c, self.d-y.d)

    def __mul__(self, y):
        if isinstance(y, (int, Q)):
            return F(*(t*y for t in self))
        a, b, c, d = self
        e, f, g, h = y
        return F(a*e-b*f+5*(c*g-d*h), a*f+b*(e-f)+5*(c*h+d*(g-h)),
                 a*g-b*h+c*e-d*f, a*h+b*(g-h)+c*f+d*(e-f))

    def conj(self):
        return F(self.a-self.b, -self.b, self.c-self.d, -self.d)

    def sign(self):
        require(self.b == self.d == 0, "expected a real scalar")
        a, c = self.a, self.c
        if not a or not c or (a > 0) == (c > 0):
            return (a+c > 0) - (a+c < 0)
        dominant = a if a*a > 5*c*c else c
        return (dominant > 0) - (dominant < 0)


Z, ONE, W, ROOT = F(), F(1), F(0, 1), F(0, 0, 1)
R = range(3)
L = (F(3)+ROOT)*Q(1, 2)
M = (F(3)-ROOT)*Q(1, 2)
ETA = L*Q(1, 4)


def matrix(f):
    return tuple(tuple(f(i, j) for j in R) for i in R)


I = matrix(lambda i, j: F(int(i == j)))
ZERO = matrix(lambda i, j: Z)


def scale(c, A):
    return matrix(lambda i, j: A[i][j]*c)


def add(*As):
    return matrix(lambda i, j: sum((A[i][j] for A in As), Z))


def sub(A, B):
    return matrix(lambda i, j: A[i][j]-B[i][j])


def mul(A, B):
    return matrix(lambda i, j: sum((A[i][k]*B[k][j] for k in R), Z))


def trace(A):
    return sum((A[i][i] for i in R), Z)


def det(A):
    (a,b,c),(d,e,f),(g,h,i) = A
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)


def hermitian(A):
    return all(A[i][j] == A[j][i].conj() for i in R for j in R)


def psd(A):
    # For a Hermitian 3x3 matrix all seven principal minors must be nonnegative.
    return (hermitian(A) and all(A[i][i].sign() >= 0 for i in R)
            and all((A[i][i]*A[j][j]-A[i][j]*A[j][i]).sign() >= 0
                    for i, j in ((0,1), (0,2), (1,2)))
            and det(A).sign() >= 0)


def strings(E):
    return product(*(range(len(row)) for row in E))


def selected(E, j):
    return add(*(row[a] for row, a in zip(E, j)))


def dual_gap(E, X, Y):
    """Positive iff this feasible witness strictly rules out ETA."""
    require(len(E) == len(X) == 4 and hermitian(Y), "settings or Y invalid")
    denom = Z
    for effects, tests in zip(E, X):
        require(1 <= len(effects) == len(tests) <= 9, "bad outcome count")
        require(add(*effects) == I, "POVM normalization failed")
        for A, B in zip(effects, tests):
            require(psd(A) and psd(B), "effect or witness is not PSD")
            denom = denom + trace(mul(A, B))
    require(denom.sign() > 0, "zero dual denominator")
    for j in strings(X):
        require(psd(sub(Y, selected(X, j))), "dual PSD failed at " + str(j))
    return ETA*denom - trace(Y)


def certify(E, X, Y):
    require(dual_gap(E, X, Y).sign() > 0, "no strict improvement over benchmark")


def bases():
    A = [[matrix(lambda i, j: F(int(i == j == a))) for a in R]]
    roots = (ONE, W, W*W)
    for b in R:
        A.append([matrix(lambda i, j: roots[(b*(i*i-j*j)+a*(i-j)) % 3]*Q(1, 3))
                  for a in R])
    return A


def parent(E):
    # The two characteristic polynomials are z(z-2)^2 and
    # (z-1)(z-L)(z-M). Only the latter contributes to the parent.
    G, counts = {}, Counter()
    inv = (F(5)-ROOT)*Q(1, 10)  # 1/((L-1)(L-M))
    require((L-ONE)*(L-M)*inv == ONE and L*M == ONE and L+M == F(3),
            "spectral constants")
    for j in strings(E):
        S = selected(E, j)
        D = det(S)
        require(trace(S) == F(4) and trace(mul(S, S)) == F(8) and D in (Z, ONE),
                "unexpected characteristic polynomial")
        counts[D] += 1
        if D == Z:
            G[j] = ZERO
            continue
        P = scale(inv, mul(sub(S, I), sub(S, scale(M, I))))
        require(trace(P) == ONE and mul(P, P) == P and mul(S, P) == scale(L, P),
                "top projector failed")
        G[j] = scale(Q(1, 24), P)
    require(counts == {Z: 9, ONE: 72}, "wrong multiplicities")
    return G


def check_parent(E, G, eta):
    require(set(G) == set(strings(E)) and all(psd(A) for A in G.values()),
            "invalid parent effects")
    require(add(*G.values()) == I, "parent normalization failed")
    for x, row in enumerate(E):
        for a, A in enumerate(row):
            H = add(*(B for j, B in G.items() if j[x] == a))
            require(psd(sub(H, scale(eta, A))), "marginal PSD failed")
            target = add(scale(ETA, A), scale((ONE-ETA)*Q(1, 2), sub(I, A)))
            require(H == target, "unexpected exact marginal")


def reject(test, expected):
    try:
        test()
    except ValueError as exc:
        require(str(exc).startswith(expected), "wrong rejection: " + str(exc))
        print("EXPECTED FAIL:", exc)
        return
    raise ValueError("negative control was accepted")


def benchmark():
    E = bases()
    for x, row in enumerate(E):
        for a, A in enumerate(row):
            require(trace(A) == ONE and mul(A, A) == A and hermitian(A), "projector")
            for y, other in enumerate(E):
                for b, B in enumerate(other):
                    overlap = F(int(a == b)) if x == y else F(Q(1, 3))
                    require(trace(mul(A, B)) == overlap, "overlap")
    print("PASS: 12 rank-one projectors, all 144 ordered overlaps")
    G = parent(E)
    check_parent(E, G, ETA)
    print("PASS: 81 strings, det counts 0:9 and 1:72, 72 nonzero effects")
    print("PASS: parent PSD, sum I, all 12 exact marginals and PSD slacks")
    Y = scale(L, I)
    require(dual_gap(E, E, Y) == Z, "benchmark duality gap")
    print("PASS: 81 dual PSD constraints, exact gap zero, eta = (3+sqrt(5))/8")
    reject(lambda: check_parent(E, G, ETA+F(Q(1, 1000))), "marginal PSD")
    reject(lambda: certify(E, E, sub(Y, scale(Q(1, 1000), I))), "dual PSD")
    reject(lambda: certify(E, E, Y), "no strict improvement")
    print("PASS: fixed benchmark only. The universal four-POVM bound remains untested.")


def entry(x):
    def rational(t):
        require(type(t) in (int, str), "use integers or rational strings")
        return Q(t)
    if isinstance(x, list):
        require(len(x) == 4, "expected four field coefficients")
        return F(*(rational(t) for t in x))
    return F(rational(x))


def parse_matrix(A):
    require(isinstance(A, list) and len(A) == 3 and
            all(isinstance(row, list) and len(row) == 3 for row in A), "matrix shape")
    return matrix(lambda i, j: entry(A[i][j]))


def family(rows):
    require(isinstance(rows, list) and len(rows) == 4, "expected four settings")
    require(all(isinstance(row, list) and 1 <= len(row) <= 9 for row in rows),
            "expected 1..9 outcomes per setting")
    return [[parse_matrix(A) for A in row] for row in rows]


if __name__ == "__main__":
    try:
        if len(sys.argv) == 1:
            benchmark()
        elif sys.argv[1:] == ["--witness"]:
            data = json.load(sys.stdin)
            require(isinstance(data, dict) and set(data) == {"E", "X", "Y"}, "keys E, X, Y")
            certify(family(data["E"]), family(data["X"]), parse_matrix(data["Y"]))
            print("PASS: strict counterexample to the proposed universal bound")
        else:
            raise ValueError("usage: verify_proposal.py [--witness]")
    except (ValueError, ZeroDivisionError, TypeError) as exc:
        sys.exit("REJECT: " + str(exc))
