#!/usr/bin/env python3
"""Independent exact checks for PC-003114. Python 3.9+, standard library only.

No network, external data, floats or optional assertion statements. Gaussian
integers are pairs of ints. Phase polynomials are in Q[(Z/5Z)^3].
Universal quantifiers and probabilistic existence are proved in proof.md.
"""
from fractions import Fraction as F
from itertools import product
from math import factorial, comb, prod
import sys

I = range(3)
PAIRS = list(product(I, repeat=2))
N = range(9)
OFF = [(a, b) for a, b in PAIRS if a != b]
A0, B0, C0, Z0 = [F(x, 450) for x in (49, 28, 73, 37)]
HALF = F(1, 2)
T0 = F(1, 10800000)
NC = 108000000


class Failure(Exception):
    pass


def check(ok, message):
    if not ok:
        raise Failure(message)


def mat(n, entry):
    return [[entry(i, j) for j in range(n)] for i in range(n)]


def eye(n):
    return mat(n, lambda i, j: int(i == j))


def tr(m):
    return sum(m[i][i] for i in range(len(m)))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def transpose(m):
    return [list(x) for x in zip(*m)]


def mm(a, b):
    return [[dot(row, col) for col in zip(*b)] for row in a]


def lin(*terms):
    return mat(len(terms[0][1]), lambda i, j: sum(c*m[i][j] for c, m in terms))


def positive(m, label):
    # Rational Schur complements, testing strict positive definiteness.
    check(m == transpose(m), "asymmetry")
    a = [list(map(F, row)) for row in m]
    while a:
        t = a[0][0]
        check(t > 0, label)
        a = [[row[j]-row[0]*a[0][j]/t for j in range(1, len(a))] for row in a[1:]]


def idx(i, j):
    return i*3+j


def state(a, b, c, z):
    m = mat(9, lambda i, j: 0)
    for i, j in PAIRS:
        r = idx(i, j)
        m[r][r] = (a, b, c)[(j-i) % 3]
        if i != j:
            m[idx(i, i)][idx(j, j)] = z
    return m


def pt(m):
    return [[m[idx(i, l)][idx(k, j)] for k, l in PAIRS] for i, j in PAIRS]


def realign(m):
    return [[m[idx(i, j)][idx(k, l)] for j, l in PAIRS] for i, k in PAIRS]


def conditional(m, e):
    return mat(3, lambda j, l: sum(m[idx(i, j)][idx(k, l)]*e[k][i] for i, k in PAIRS))


def witness():
    # An explicit matrix, independent of computing a polar decomposition.
    first = (4, -3, 12)
    return [[F(first[(j-i) % 3], 13) if i == k and j == l
             else int(i == j and k == l and i != k)
             for j, l in PAIRS] for i, k in PAIRS]


W = witness()
D = state(0, 0, 0, 1)
WHITE = lin((F(1, 9), eye(9)))
FLAT = state(*([F(1, 9)]*4))


def score(m):
    return sum(dot(x, y) for x, y in zip(W, realign(m)))


def algebra():
    # Degree <=2 per variable. Equality on a full three-point grid proves
    # the following polynomial identities for arbitrary real parameters.
    for a, b, c, z in product((-1, 0, 1), repeat=4):
        m = state(a, b, c, z)
        s = a+b+c
        h2 = a*a+b*b+c*c-a*b-b*c-c*a
        check(tr(m) == 3*s and 2*h2 == (a-b)**2+(b-c)**2+(c-a)**2, "trace/discriminant")
        for v, val in [([1, 1, 1], a+2*z), ([1, -1, 0], a-z), ([0, 1, -1], a-z)]:
            x = [v[i] if i == j else 0 for i, j in PAIRS]
            check([dot(row, x) for row in m] == [val*t for t in x], "spectrum")
        perm = [0, 4, 8] + [p for i in I for p in (idx(i, (i+1)%3), idx((i+1)%3, i))]
        block = mat(9, lambda i, j: a*int(i == j) if min(i, j) < 3 else
                    (0 if (i-3)//2 != (j-3)//2 else (z if i != j else (b if i%2 else c))))
        g = pt(m)
        check([[g[i][j] for j in perm] for i in perm] == block, "PT blocks")
        r = realign(m)
        L = mat(3, lambda i, j: (a, b, c)[(j-i)%3])
        check(r == [[L[i][j] if i == k and j == l else z*int(i == j and k == l)
                     for j, l in PAIRS] for i, k in PAIRS], "realignment")
        check(mm(transpose(L), L) == mat(3, lambda i, j:
              F(s*s-h2, 3)+h2*int(i == j)), "singular values")
        u = 2*z-a
        check(3*((b-u)*(c-u)-(a-z)**2) == (s-3*z)**2-h2, "separable threshold")
        check(4*(s-F(3, 2)*a)**2-4*h2 == 12*b*c-3*a*a, "endpoint")
        check(m == lin((9*u, FLAT), (1, state(2*(a-z), b-u, c-u, a-z))), "split")
    for i, j in PAIRS:
        e = mat(3, lambda k, l: int((i, j) == (k, l)))
        check(conditional(D, e) == lin((int(i != j), transpose(e))), "conditional basis")
    print("PASS symbolic slice, PPT blocks, realignment, threshold, conditional map")


def twist_average(x):
    # Independent opposite phases, exact character orthogonality.
    return [[x[i][j]*x[k][l]*int(all((int(p == i)-int(p == j)-int(p == k)
             +int(p == l)) % 5 == 0 for p in I)) for k, l in PAIRS] for i, j in PAIRS]


def ensembles():
    flat = twist_average(mat(3, lambda i, j: F(1, 3)))
    check(flat == FLAT, "flat twirl")
    for sign in (-1, 1):
        pairs = []
        for i in I:
            j = (i+1) % 3
            x = mat(3, lambda a, b: 0)
            x[i][i], x[i][j], x[j][i], x[j][j] = 2, 1, 4*sign, 2*sign
            check(x[i][i]*x[j][j] == x[i][j]*x[j][i], "product factorization")
            pairs.append(twist_average(x))
        total = lin(*[(1, x) for x in pairs])
        check(total == state(8, 1, 16, 4*sign), "pair twirl")
    check(lin((HALF, flat), (F(1, 150), total)) == state(A0, B0, C0, Z0), "boundary")
    print("PASS opposite-phase product ensembles, both coherence signs, boundary weight 1/2")


def strict_ppt(m):
    check(tr(m) == 1, "trace")
    positive(m, "state fails strict positivity")
    positive(pt(m), "partial transpose fails strict positivity")


def ball():
    check(mm(transpose(W), W) == eye(9), "noncontractive witness")
    check(A0+B0+C0 == F(1, 3) and (A0*A0+B0*B0+C0*C0-A0*B0-A0*C0-B0*C0)
          == F(39, 450)**2 and 3*Z0 == F(1, 3)-F(39, 450), "Z")
    check(9*(2*Z0-A0) == HALF, "w")
    check(score(WHITE) == F(1, 3) and score(D) == 6, "witness slope")
    check(sum(dot(row, row) for row in W) == 9, "HS norm")
    check(F(9, 100) < F(1, 9), "separable noise")
    for t in (F(0), T0, F(1, 100)):
        m = state(A0, B0, C0, Z0+t)
        strict_ppt(m)
        check(score(m) == 1+6*t, "gain")
        center = lin((1-t, m), (t, WHITE))
        strict_ppt(center)
        # Residual divided by t is affine and decreasing. Endpoints suffice.
        check(score(center)-3*t/100 >= 1+5*t, "ball score")
        check(6*(1-t)-1+F(1, 3)-F(3, 100) >= 5, "slope")
    check(Z0+F(1, 100) < A0 and (Z0+F(1, 100))**2 < B0*C0, "PPT interval")
    check(mm(D, D) == lin((1, D), (2, state(1, 0, 0, 0))), "D minimal polynomial")
    print("PASS strict PPT interval, rational orthogonal witness, full trace-norm balls")


def plus(a, b, mod=False):
    return tuple((x+y) % 5 if mod else x+y for x, y in zip(a, b))


def neg(a):
    return tuple(-x for x in a)


ZERO = (0, 0, 0)
U = [tuple(u) for u in eye(3)]
CHARS = [ZERO]+[plus(U[i], neg(U[j])) for i, j in OFF]


def frame():
    # Verify [partial_i, multiplication_j] and the weighted-adjoint
    # identity on all monomials needed, not just on a test input.
    support = {plus((1, 1, 1), c) for c in CHARS}
    weight = lambda x: prod(factorial(y) for y in x)
    check(len(support) == 7 and all(weight(x) == (1 if x == (1, 1, 1) else 2)
                                    for x in support), "base frame")
    for maximum in (6, 24):
        for x in support:
            for i, j in PAIRS:
                y = plus(x, U[j])
                check(weight(y) == y[j]*weight(x), "weighted adjoint")
                check(y[i]-x[i] == int(i == j), "commutator")
        support = {plus(x, u) for x in support for u in U}
        check(max(map(weight, support)) == maximum, "factorial cap")
        check(len({tuple(i % 5 for i in x) for x in support}) == len(support), "aliasing")
    check(F(2, 9*3*6) == F(1, 81) and F(2, 9*9*24) == F(1, 972)
          and F(1, 3*24) == F(1, 72), "frame constants")
    check(81**2*972*72 <= 3*12400**2, "sandwich")
    check(81+2*972+2*12400 <= 27000, "budget")
    print("PASS fifth-root orthogonality, factorial adjoints, Gram bounds 81/972/72")

# All functions on the phase ensemble below use exact Fourier coefficients.
def char(c):
    return {plus(c, ZERO, True): F(1)}


ONE = char(ZERO)


def add(*terms):
    out = {}
    for scale, poly in terms:
        for k, x in poly.items():
            out[k] = out.get(k, F(0))+scale*x
    return {k: v for k, v in out.items() if v}


def times(a, b):
    out = {}
    for x, v in a.items():
        for y, w in b.items():
            k = plus(x, y, True)
            out[k] = out.get(k, F(0))+v*w
    return {k: v for k, v in out.items() if v}


def born(e):
    return add(*[(F(e[j][i], 3), char(plus(U[i], neg(U[j])))) for i, j in PAIRS])


def moment(p):
    # B_ij = v_j / (3 v_i). Extract E[p B_ij] by the constant term.
    return mat(3, lambda i, j: p.get(plus(U[i], neg(U[j]), True), F(0))/3)


def solve(a, b):
    aug = [list(row)+[x] for row, x in zip(a, b)]
    for j in range(len(aug)):
        k = next((k for k in range(j, len(aug)) if aug[k][j]), None)
        check(k is not None, "singular interpolation")
        aug[j], aug[k] = aug[k], aug[j]
        aug[j] = [x/aug[j][j] for x in aug[j]]
        for i in range(len(aug)):
            if i != j:
                aug[i] = [x-aug[i][j]*y for x, y in zip(aug[i], aug[j])]
    return [r[-1] for r in aug]


def fit(q, target):
    # Solve in characters rather than in an orthonormal matrix basis.
    project = lambda m: [m[0][0]]+[m[i][j] for i, j in OFF]
    cols = [project(moment(times(q, char(c)))) for c in CHARS]
    coef = solve(transpose(cols), project(target))
    p = add(*[(v, char(c)) for v, c in zip(coef, CHARS)])
    check(moment(times(q, p)) == target, "fit")
    return p


def safe(p):
    check(all(x == p.get(plus(neg(k), ZERO, True)) for k, x in p.items()), "not real")
    check(sum(map(abs, p.values())) < 1, "negative density risk")


def transfer(broken=False):
    # Two incompatible decompositions of one singular, non-diagonal effect.
    def proj(x):
        return mat(3, lambda i, j: F(x[i]*x[j], dot(x, x)))
    left, right = proj(U[0]), proj(U[1])
    a, b = proj([1, 1, 0]), proj([1, -1, 0])
    check(sum(born(b).values()) == 0, "missing zero test")
    splits = [[(F(2, 3), a), (F(1, 3), b)],
              [(F(1, 3), m) for m in (left, right, a)]]
    e = lin(*splits[0])
    q = born(e)
    delta = lin((F(1, 27000), D))
    full = lin((1, FLAT), (1, delta))
    h = fit(q, conditional(delta, e))
    check(bool(h), "zero parent correction")
    safe(h)
    parent = times(q, add((1, ONE), (1, h)))
    check(moment(parent) == conditional(full, e), "parent")
    bob = proj([1, -2, 1])
    success = tr(mm(bob, moment(parent)))
    check(success > 0, "empty branch")
    for children in splits:
        check(lin(*children) == e, "split")
        rows = []
        for p, child in children:
            qi = born(child)
            ci = lin((1, conditional(delta, child)), (-1, moment(times(qi, h))))
            rows.append((p, child, qi, ci))
        densities = []
        for i, (p, child, qi, ci) in enumerate(rows):
            pieces = [(1, h)]
            for l, (_, _, ql, cl) in enumerate(rows):
                r = rows[l][0]
                hil = fit(times(qi, ql), lin((1, ci), (-1, cl)))
                if broken and i < l:
                    r = -r
                pieces.append((r, times(ql, hil)))
            hi = add(*pieces)
            safe(hi)
            densities.append((p, times(qi, add((1, ONE), (1, hi)))))
        check(add(*densities) == parent, "pointwise conservation")
        for (_, child, _, _), (_, den) in zip(rows, densities):
            check(moment(den) == conditional(full, child), "child conditional state")
        check(sum(p*tr(mm(bob, moment(den))) for p, den in densities) == success, "herald")
    print("PASS exact conditional transfer on two splits with zero weights and Bob filter")


def allocations(cap):
    # Each mask corresponds to its own tensor word. Include the full
    # 100-copy example by grouping words of equal Hamming weight.
    w = HALF
    alpha = w/27000
    x = T0/alpha
    check(cap*T0 <= w/54000, "copy cutoff exceeded")
    remaining = F(1)
    for j in range(1, cap+1):
        check(x**j*alpha**j == T0**j, "mixed word")
        remaining -= comb(cap, j)*x**j
    check(remaining > 0 and remaining == 2-(1+x)**cap, "reference allocation")
    check(1/(108000*T0) == 100 and x*100 == HALF, "cutoff")
    print("PASS subset allocation through 100 copies including all binomial terms")


# Gaussian-integer arithmetic for the probe and the decoder.
def gm(a, b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def gs(a, sign):
    return (a[0]*sign, a[1]*sign)


def gsum(seq):
    r = s = 0
    for a, b in seq:
        r += a
        s += b
    return r, s


def probe(broken=False):
    # At most three indices occur per independent sign vector in (6).
    # d=3 includes all equality patterns. Check every component for the
    # full law and for every shifted block of the sparse law.
    signs = list(product((-1, 1), repeat=3))
    masks = [tuple((-1)**(sum(x*y for x, y in zip(a, b)) % 2)
                   for b in ((0, 1), (1, 0), (1, 1))) for a in product((0, 1), repeat=2)]
    check(mm(transpose(masks), masks) == lin((4, eye(3))) and
          all(sum(x) == 0 for x in zip(*masks)), "masks")
    data = {}
    for s, t in product(signs, repeat=2):
        for c in ((1, 0), (0, 1)):
            v = [(a+c[0]*b, c[1]*b) for a, b in zip(s, t)]
            p = [gm(v[j], (v[i][0], -v[i][1])) for i, j in PAIRS]
            check(sum(p[idx(i, i)][0] for i in I) <= 12, "effect normalization")
            chi = [gs(c, (s[a]*t[b] if broken else t[a]*s[b])) for a, b in PAIRS]
            data[s, t, c] = (p, [gm(x, y) for x in chi for y in p])

    def verify(rows):
        count = len(rows)
        check([gsum(col) for col in zip(*(r[0] for r in rows))] ==
              [(2*count*int(i == j), 0) for i, j in PAIRS], "probe mean")
        check([gsum(col) for col in zip(*(r[1] for r in rows))] ==
              [(count*int(i == j), 0) for i, j in product(N, repeat=2)], "decoder indices")

    verify(list(data.values()))
    shift = lambda s, m: tuple(a*b for a, b in zip(s, m))
    for s, t in product(signs, repeat=2):
        verify([data[shift(s, r), shift(t, u), c]
                for r, u, c in product(masks, masks, ((1, 0), (0, 1)))])
    print("PASS Gaussian-integer sign decoder and all shifted mask blocks in dimension 3")


def parameters():
    # Base and coefficient of growth for the two affine-vs-exponential
    # inequalities. Use positive partial sums to certify all logarithms.
    check(sum(F(5**i, factorial(i)) for i in range(10)) > 129 and
          sum(F(2**i, factorial(i)) for i in range(3)) > 3, "log majorants")
    for a, b in ((0, 384), (4096*5, 4096*6)):
        check(9**6 > a+6*b and 8*(a+6*b) > b, "inductive net/tail bound")
    check(2*64**2 == 4*2048 and 2*2048 == 4096, "deviation/net constants")
    check(36*16*(F(1, 4)+3*F(3, 64)) == 225, "Bell constant")
    check(F(5, 1)/(1+F(5, 100)) > 4, "rate")
    m = 2160000
    check(5*T0*m == 1 and NC == 50*m, "upper parameters")
    lower = sum(F(comb(m, k), m**k) for k in range(4))
    check(lower > F(5, 2) and F(5, 2)**50 > 225*NC**2, "violation")
    print("PASS Bell constant 225, settings bound 8*3^(12n), rate and binomial gain")
    print("CERTIFIED t=1/10800000: 100 < K_f <= K_0 <= 108000000")


def tree(broken=False):
    # Q[omega], omega^2 = -1-omega. Check twirling and inverse on all
    # matrix units for every retained shift, for either orientation.
    zeta = [(1, 0), (0, 1), (-1, -1)]
    def unit(action, i, j):
        r, s = action
        return ((i+r) % 3, (j+r) % 3, (s*(i-j)) % 3)

    for i, j in PAIRS:
        for r, s in PAIRS:
            u, v, k = unit((r, s), i, j)
            a, b, l = unit((-r, -s), u, v)
            check((a, b, (k+l) % 3) == (i, j, 0), "key inverse")
            rows = {p: [] for p in PAIRS}
            for x, y in PAIRS:
                u, v, k = unit((r+x, s+(0 if broken else y)), i, j)
                rows[u, v].append(zeta[k])
            for a, b in PAIRS:
                check(gsum(rows[a, b]) == (3*int(i == j and a == b), 0), "key twirl")
    m = state(A0, B0, C0, Z0+T0)
    for i, j in PAIRS:
        for marginal in (sum(m[idx(i, k)][idx(j, k)] for k in I),
                         sum(m[idx(k, i)][idx(k, j)] for k in I)):
            check(marginal == F(int(i == j), 3), "edge marginal")
    # A path on four vertices has two independent labels per edge.
    # For all nonempty proper vertex sets, each intact edge loses a label.
    edges = [(0, 1), (1, 2), (2, 3)]
    for edge in edges:
        flags = set(range(4))-set(edge)
        assignments = list(product(PAIRS, repeat=len(flags)))
        hits = sum(all(g == (0, 0) for g in row) for row in assignments)
        check(F(hits, len(assignments)) == F(1, 9**(4-2)), "flag event")
    for mask in range(1, 15):
        kept = {v for v in range(4) if (mask >> v) & 1}
        check(any(len(set(e) & kept) == 1 for e in edges), "uncrossed cut")
        lost = []
        for edge in edges:
            if set(edge) <= kept:
                missing = set(range(4))-kept-set(edge)
                check(bool(missing), "missing key")
                lost.append((edge, min(missing)))
        check(len(set(lost)) == len(lost), "key reuse")
    print("PASS exact qutrit key inversion, conditional twirl, edge marginals, tree cuts")


def reject_if_no_gain():
    check(score(state(A0, B0, C0, Z0)) > 1, "no strict gain")


def reject_too_few():
    # For n=100, u=1+6t, the binomial sum is bounded above geometrically.
    x = 600*T0
    check(x < 1, "bad test")
    check(1/(1-x) > 225*100**2, "insufficient amplified score")


CONTROLS = {
    "ppt": (lambda: strict_ppt(state(A0, B0, C0, F(46, 450))),
            "partial transpose fails strict positivity"),
    "boundary": (reject_if_no_gain, "no strict gain"),
    "transfer": (lambda: transfer(True), "pointwise conservation"),
    "budget": (lambda: allocations(101), "copy cutoff exceeded"),
    "decoder": (lambda: probe(True), "decoder indices"),
    "copies": (reject_too_few, "insufficient amplified score"),
    "key": (lambda: tree(True), "key twirl"),
}


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "--negative" and sys.argv[2] in CONTROLS:
        name = sys.argv[2]
        try:
            CONTROLS[name][0]()
        except Failure as error:
            print("REJECTED", name, "-", error)
            return 1
        print("UNEXPECTED ACCEPTANCE", name)
        return 0
    if len(sys.argv) != 1:
        print("Usage: python3 verify_all.py [--negative NAME]")
        return 2
    algebra()
    ensembles()
    ball()
    frame()
    transfer()
    allocations(100)
    probe()
    parameters()
    tree()
    for name, (test, reason) in CONTROLS.items():
        try:
            test()
        except Failure as error:
            check(str(error) == reason, "wrong rejection reason: "+str(error))
            print("REJECTED", name, "-", reason)
        else:
            raise Failure("negative control accepted: "+name)
    print("ALL CHECKS PASSED, 7 negative controls rejected")
    return 0


if __name__ == "__main__":
    sys.exit(main())
