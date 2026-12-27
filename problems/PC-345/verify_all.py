#!/usr/bin/env python3
"""Exact finite checks accompanying the Hardy slice and projection proofs."""
import os
import sys
from fractions import Fraction as F
from itertools import product
from math import isqrt

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"
if not __debug__:
    sys.exit("Run without -O or -OO.")


class Invalid(ValueError):
    pass


def require(condition, message):
    if not condition:
        raise Invalid(message)


def reject(label, fn):
    try:
        fn()
    except Invalid as exc:
        print("Negative control rejected |", label, "|", exc)
        return
    raise RuntimeError("Negative control incorrectly accepted: " + label)


def psd(matrix):
    """Exact Schur complements. Zero pivots must have zero remaining row."""
    a = [list(map(F, row)) for row in matrix]
    n = len(a)
    require(all(len(row) == n for row in a), "not square")
    require(all(a[i][j] == a[j][i] for i in range(n) for j in range(i)), "asymmetry")
    rank = 0
    for k in range(n):
        pivot = a[k][k]
        require(pivot >= 0, "negative Gram pivot")
        if not pivot:
            require(not any(a[k][k:]), "nonzero row at null pivot")
            continue
        rank += 1
        for i in range(k + 1, n):
            if a[i][k]:
                ratio = a[i][k] / pivot
                for j in range(k + 1, n):
                    a[i][j] -= ratio * a[k][j]
    return rank


def cell(a, b, q):
    return (q, a - q, b - q, 1 - a - b + q)


def target(n, t):
    a = [F(2, 3)] + [2*t] * n
    return {(i, j): cell(a[i], a[j], (F(1, 3) if i == 0 else t) if i == j else F(0))
            for i, j in product(range(n + 1), repeat=2)}


def check_ns(box):
    alice, bob = {}, {}
    for (i, j), values in box.items():
        require(sum(values) == 1 and min(values) >= 0, "invalid probabilities")
        q, u, v, _ = values
        require(alice.setdefault(i, q+u) == q+u, "Alice marginal changed")
        require(bob.setdefault(j, q+v) == q+v, "Bob marginal changed")
    require(len(box) == len(alice)*len(bob), "missing input pairs")


J = ((0, 2, 0), (0, 0, 2), (-1, 1, 1))
M = ((2, 1, 1), (1, 2, 1), (1, 1, 1))


def reduced(n, t, r, c):
    diag = (r, r, c)
    for a, b in ([(-1, 0)] if n > 1 else []) + [(n-1, 3*n*t)]:
        psd([[M[i][j] + (a*diag[i] if i == j else 0)
              - b*sum(x*y for x, y in zip(J[i], J[j])) for j in range(3)]
             for i in range(3)])


def full_certificate(n, t, r, c):
    # Basis X,Y,Z followed by U_i,V_i,W_i. No use of the small-block PSD test.
    m = 3*(n+1)
    g = [[F(0) for _ in range(m)] for _ in range(m)]
    for i in range(3):
        g[i][i] = F(1, 3)
    for i in range(3, m):
        for j in range(3):
            g[i][j] = g[j][i] = t*J[i % 3][j]
        for j in range(3, m):
            if i//3 == j//3:
                g[i][j] = t*M[i % 3][j % 3]
            elif i % 3 == j % 3:
                g[i][j] = t*(r, r, c)[i % 3]
    rank = psd(g)

    def dot(a, b):
        return sum((x*y*g[i][j] for i, x in a.items() for j, y in b.items()), F(0))

    def minus(a, b):
        return {k: a.get(k, 0)-b.get(k, 0) for k in a.keys() | b.keys()
                if a.get(k, 0) != b.get(k, 0)}

    def basis(*indices):
        return dict.fromkeys(indices, 1)

    def project(src, span, out):
        # The proposed images here are sums of the indicated basis vectors.
        require(set(out) <= set(span), "image outside proposed span")
        require(all(dot(minus(src, out), basis(k)) == 0 for k in span),
                "projection residual not orthogonal")

    state = basis(0, 1, 2)
    aa = [basis(0, 1)] + [basis(3*i) for i in range(1, n+1)]
    bb = [basis(0, 2)] + [basis(3*i+1) for i in range(1, n+1)]
    sa = [(0, 1)] + [(3*i, 3*i+2) for i in range(1, n+1)]
    sb = [(0, 2)] + [(3*i+1, 3*i+2) for i in range(1, n+1)]
    events = []
    box = target(n, t)
    for i, j in box:
        project(state, sa[i], aa[i])
        project(state, sb[j], bb[j])
        w = basis(0 if i == 0 else 3*i+2) if i == j else {}
        project(bb[j], sa[i], w)
        project(aa[i], sb[j], w)
        vecs = [w, minus(aa[i], w), minus(bb[j], w),
                minus(minus(state, aa[i]), minus(bb[j], w))]
        for z, vec in enumerate(vecs):
            require(dot(vec, state) == dot(vec, vec) == box[i, j][z], "event identity")
            for x, y, a, b, other in events:
                if (i == x and z//2 != a) or (j == y and z % 2 != b):
                    require(dot(vec, other) == 0, "exclusive pair not orthogonal")
            events.append((i, j, z//2, z % 2, vec))
    return rank


def qubit_table():
    # Unnormalized state coefficients (1,1,1,0), squared norm three.
    coeff = (1, 1, 1, 0)
    anchor = ((1, 0), (0, 0))
    active = ((F(1, 2), F(-1, 2)), (F(-1, 2), F(1, 2)))
    idle = ((0, 0), (0, 0))
    ident = ((1, 0), (0, 1))
    flags = (anchor, active, idle)

    def expect(a, b):
        return F(sum(coeff[x]*coeff[y]*a[x//2][y//2]*b[x % 2][y % 2]
                     for x, y in product(range(4), repeat=2)), 3)

    return {(i, j): cell(expect(a, ident), expect(ident, b), expect(a, b))
            for i, a in enumerate(flags) for j, b in enumerate(flags)}


QUBIT = qubit_table()


def decomposition(n, t, missing=None, omit_unmatched=False):
    """Compare every probability to a mixture of explicit strategies."""
    box = target(n, t)
    if missing is not None:
        side, label = missing
        box = {ij: v for ij, v in box.items() if ij[side] != label}
    computed = {ij: [F(0)]*4 for ij in box}
    mass = F(0)

    def classical(weight, fa, fb):
        nonlocal mass
        require(weight >= 0, "negative mixture weight")
        mass += weight
        for (i, j), values in computed.items():
            values[2*(i not in fa)+(j not in fb)] += weight

    def qubit(weight, active):
        nonlocal mass
        require(weight >= 0, "negative qubit mixture weight")
        mass += weight
        types = [0]+[1 if i == active else 2 for i in range(1, n+1)]
        for (i, j), values in computed.items():
            for z, p in enumerate(QUBIT[types[i], types[j]]):
                values[z] += weight*p

    if missing is None:
        for i in range(1, n+1):
            qubit(12*t, i)
        qubit(1-12*n*t, None)
    elif label:
        for i in range(1, n+1):
            if i != label:
                qubit(12*t, i)
        for x, y in ((0, 0), (0, 1), (1, 0)):
            a, b = ({0} if x == 0 else set()), ({0} if y == 0 else set())
            if not omit_unmatched:
                if side == 0 and (x, y) == (1, 0):
                    b.add(label)
                if side == 1 and (x, y) == (0, 1):
                    a.add(label)
            classical(2*t, a, b)
    else:
        def add(weight, a, b):
            classical(weight, a, b) if side == 0 else classical(weight, b, a)
        labels = set(range(1, n+1))
        for i in labels:
            add(t, {i}, {i})
        add(t, labels, set())
        add(F(1, 3)-(n+1)*t, set(), set())
        add(t, set(), labels | {0})
        add(F(2, 3)-t, set(), {0})
    require(mass == 1, "weights do not sum to one")
    require(all(tuple(computed[ij]) == values for ij, values in box.items()),
            "restricted table mismatch")


def root_bounds(a, scale=10**16):
    require(a >= 0, "negative radicand")
    r = isqrt(a.numerator*scale**2//a.denominator)
    lo, hi = F(r, scale), F(r+1, scale)
    require(lo**2 <= a < hi**2, "bad square-root enclosure")
    return lo, hi


def noisy(n, weight):
    box = {ij: tuple((1-weight)*p + weight/4 for p in row)
           for ij, row in target(n, F(1, 12*n-6)).items()}
    check_ns(box)
    require(all(min(row) > 0 for row in box.values()), "not full support")
    q = lambda i, j: box[i, j][0]
    _, u, v, d = box[0, 0]
    labels = range(1, n+1)
    total = sum(q(i, i) for i in labels)
    delta = sum(q(i, j) for i in labels for j in labels if i < j)
    left = sum(q(i, 0) for i in labels)
    right = sum(q(0, j) for j in labels)
    low = max(0, root_bounds(total)[0] - 3*root_bounds(delta)[1])**2
    high = (u+v)/8+2*(left+right)+sum(root_bounds(x)[1] for x in (left*v, right*u, d))
    require(low > high, "no strict noisy exclusion certified")
    return int((low-high)*10**6)


def test_tables():
    require(QUBIT[1, 1] == (F(1, 12), F(1, 12), F(1, 12), F(3, 4)), "qubit cell")
    for n in range(1, 9):
        decomposition(n, F(1, 12*n))
        decomposition(n, F(1, 31*n))
    print("Exact qubit probabilities and 16 quantum mixtures checked")
    for n in range(2, 9):
        t, r, c = F(1, 12*n-6), F(1, (2*n-1)*(n-1)), F(1, 4*(n-1))
        check_ns(target(n, t))
        require(n*t - F(1, 12) == F(1, 12*(2*n-1)), "wrong quantum gap")
        reduced(n, t, r, c)
        rank = full_certificate(n, t, r, c)
        for deletion in product(range(2), range(n+1)):
            decomposition(n, t, deletion)
        margin = noisy(n, F(1, 40000*n**4))
        print(f"n={n} t={t} T={n*t} AQ rank={rank} deletions={2*(n+1)} "
              f"noisy gap >= {margin}/1000000")
    print("3 by 3 settings, white noise 1/10000, gap >= %d/1000000" % noisy(2, F(1, 10000)))
    for n in (9, 10, 12, 16, 64, 1000, 10**6):
        reduced(n, F(1, 12*n-6), F(1, (2*n-1)*(n-1)), F(1, 4*(n-1)))
    print("Reduced AQ tests also passed through n=1000000 (selected sizes)")
    reject("indefinite AQ completion", lambda: full_certificate(2, F(1, 18), F(1, 3), F(1, 2)))
    reject("unmatched marginal omitted", lambda: decomposition(3, F(1, 30), (0, 2), True))
    reject("above-threshold qubit mixture", lambda: decomposition(2, F(1, 18)))
    reject("white noise alone", lambda: noisy(2, F(1)))


def aq_line(n, t):
    """Equation (8), comparing with the stationary product without radicals."""
    if n == 1:
        return 12*t <= 1
    T = n*t
    A, E, b = 3*n-12*T, n-9*T, n-1
    if E <= 0 or A <= 2:
        return False
    cap = (A-2)/b
    if cap < 2:
        return False
    if cap*cap*E <= 2*A:
        return (A-b*cap)*(E-2*b/cap) >= 2*(1-6*T)**2
    return A*E >= 2*(b+abs(1-6*T))**2


def test_boundaries():
    for n in range(2, 101):
        require(aq_line(n, F(1, 12*n-6)), "scalar AQ test disagrees with certificate")
        require(not aq_line(n, F(1, 6)), "invalid AQ upper test")
    for n, t in [(2, F(1, 16)), (12, F(1, 36))]:
        require(aq_line(n, t), "AQ boundary rejected")
        full_certificate(n, t, F(12*n*t-1, n-1) if n == 2 else F(1, 3),
                         F(1, 5) if n == 2 else F(1, 4))
    require(not aq_line(2, F(1, 15)), "cap branch accepted infeasible t")
    require(not aq_line(12, F(1, 35)), "stationary branch accepted infeasible t")
    require(32*9 == 2*(11+1)**2, "n=12 boundary equality")
    # The limiting root is (21 - 5 sqrt(17))/24. Represent a+b sqrt(17) by (a,b).
    a, b = F(21, 24), F(-5, 24)
    require((1-63*a+36*(a*a+17*b*b), -63*b+72*a*b) == (0, 0), "AQ limit")
    lo, hi = root_bounds(F(17))
    require(F(16, 1000) < a+b*hi < a+b*lo < F(17, 1000), "wrong AQ root")
    for i in range(11):
        t = F(i, 100)
        require((3-12*t)*(1-9*t)-2*(1+6*t)**2 == 1-63*t+36*t*t,
                "limit discriminant")
    # Two rational sides of the ML intersection. Check the Gram inequalities
    # at a feasible rate, and the two incompatible bounds just above it.
    for n in range(1, 101):
        lo, hi = root_bounds(F(n*(n+3)))
        xl, xh = -2/(n+1+lo), -2/(n+1+hi)
        first = lambda x: (n+2)/(3*n*(3*x*x-4*x+4))
        second = lambda x: 1/(3*(2+x)**2)
        require(first(xl) <= second(xl) and first(xh) >= second(xh), "ML crossing")
        t = min(first(xl), second(xl))
        psd([[n+1-3*n*t*(2*xl*xl+4), 1-3*n*t*(xl*xl-4*xl)],
             [1-3*n*t*(xl*xl-4*xl), n+1-3*n*t*(2*xl*xl+4)]])
        require(max(first(xh), second(xl))-t < F(1, 10**14), "wide ML interval")
    print("AQ scalar branches, rank certificate at n=12 t=1/36, limit root, ML crossings n=1..100 checked")


def test_projection():
    # Determinant after multiplying Hessian by the cube of its denominator.
    # Both sides have individual degrees <= 6. Integer interpolation grid.
    for x, y, c in product(range(7), repeat=3):
        p, m, a = x*y, x+y, c*(x+y+c)
        h11, h22 = -2*y*(y+c)*(y+1), -2*x*(x+c)*(x+1)
        h12 = (2*y+c)*(x*y+x+y+c)-2*y*(y+c)*(x+1)
        require(h12 == (2-c)*p+a, "mixed derivative")
        require(h11*h22-h12*h12 == 4*p*(p+a)*(p+m)+4*c*p*p-(a-c*p)**2,
                "Hessian determinant identity")
    count = 0
    for l, m, n in product(range(1, 6), repeat=3):
        s, u, v = F(l*l), F(m*m), F(n*n)
        den = (s+u)*(s+v)
        for j in range(11):
            c = F(j, 11)
            K = u*v+s*(u+v)+c*s*s
            h = s*u*v/K
            w = (1-c)*s*l*m*n/K
            require(w*w == (1-c)**2*s*h*h/(u*v), "attaining anchor mass")
            for z in (F(0), F(1, 7), w, w+1):
                pure = (s*z+l*m*n)**2/den
                gap = z*z/(1-c)+h-pure
                require(gap == K*(z-w)**2/((1-c)*den), "square completion")
                count += 1
            if c*s*s >= u*v:
                require(K*K >= (s*(u+v))**2, "clamp sign")
                require((K-s*(u+v))**2-4*c*s*s*u*v == (u*v-c*s*s)**2,
                        "clamp comparison")
    # A clamped, positive-d instance with z=2 < s=3, u=v=1 and c=1/4.
    z, u, v, c = F(2), F(1), F(1), F(1, 4)
    h = z*u*v/(u*v+z*(u+v)+c*z*z)
    d = (1-c)**2*z*h*h/(u*v)
    require(c*z*z == u*v and d == F(1, 8), "clamped branch")
    # sqrt(d)=sqrt(2)/4, sqrt(zuv)=sqrt(2).
    require(F(2)*(z/4+1)**2/((z+u)*(z+v)) == h+d/(1-c) == F(1, 2),
            "positive d attainment")
    require(F(1, 2)/(3+u+v+d) == F(4, 41), "normalized success")
    print(f"Projection: 343 determinant identities, {count} square completions, clamped example 4/41")


def main():
    test_tables()
    test_boundaries()
    test_projection()
    print("PASS: all finite checks, including four expected rejections")


if __name__ == "__main__":
    main()
