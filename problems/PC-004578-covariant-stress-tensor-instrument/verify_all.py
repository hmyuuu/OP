#!/usr/bin/env python3
"""Exact checks for PC-4578. Python 3 stdlib, no input files or network."""
import os

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"
if not __debug__:
    raise SystemExit("Refusing optimized mode (-O or -OO). Run without optimization.")

from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, factorial


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def negative(name, predicate):
    """An invalid instance must fail the same predicate as a valid instance."""
    if predicate:
        raise RuntimeError("Negative control was accepted: " + name)
    print("REJECTED as required  " + name)


def dot(v, w):
    return sum(x*y for x, y in zip(v, w))


def transpose(a):
    return tuple(zip(*a))


def matmul(a, b):
    cols = transpose(b)
    return tuple(tuple(dot(row, col) for col in cols) for row in a)


def add(a, b):
    return tuple(tuple(x+y for x, y in zip(u, v)) for u, v in zip(a, b))


def scale(a, c):
    return tuple(tuple(c*x for x in row) for row in a)


def eye(d):
    return tuple(tuple(int(i == j) for j in range(d)) for i in range(d))


def kron(a, b):
    return tuple(tuple(x*y for x in row for y in line) for row in a for line in b)


def bracket(a, b):
    return add(matmul(a, b), scale(matmul(b, a), -1))


def rank(a):
    a = [list(map(F, row)) for row in a]
    r = 0
    for j in range(len(a[0])):
        pivot = next((i for i in range(r, len(a)) if a[i][j]), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        for i in range(r+1, len(a)):
            c = a[i][j] / a[r][j]
            a[i] = [v-c*w for v, w in zip(a[i], a[r])]
        r += 1
    return r


I = eye(2)
Z = ((1, 0), (0, -1))
X = ((0, 1), (1, 0))
ZERO = scale(I, 0)


def continuous_checks():
    # Unnormalized g-hat and its derivative on [-1,1].
    def integral(power, offset):
        return sum((-1)**k * comb(power, k) * F(2, 2*k+offset+1)
                   for k in range(power+1))

    g2 = integral(4, 0)
    vg = 16 * integral(2, 2) / g2
    # I_n = integral_0^infty x^n exp(-x^2) dx, divided by sqrt(pi).
    moments = {0: F(1, 2)}
    for n in (2, 4, 6):
        moments[n] = F(n-1, 2)*moments[n-2]
    h2 = moments[4]
    vh = (4*moments[2]-4*moments[4]+moments[6])/h2
    check((g2, h2, vg, vh) == (F(256, 315), F(3, 8), 3, F(7, 6)), "pointer integrals")
    print(f"PASS continuous pointers  squared norms before scaling = {g2}, {h2}*sqrt(pi), variances = {vg}, {vh}")

    # For 10 coordinates, classify all 100 ordered contributions by whether
    # supports of amplitude differences can meet a given Fourier region.
    def frequency_class(i, j):
        # Supports of G_i^* G_j are contained in supp(G_j) - supp(G_i).
        # None denotes an unbounded endpoint.
        def band(k, index):
            return (4, None) if k == index else (-1, 1)
        signs = []
        for k in range(10):
            a, b = band(k, i)
            c, d = band(k, j)
            low = None if b is None else c-b
            high = None if d is None else d-a
            if high is not None and high < -2:
                signs.append("-")
            elif low is not None and low > 2:
                signs.append("+")
            elif (low, high) == (-2, 2):
                signs.append("0")
            elif (low, high) == (None, None):
                signs.append("*")
            else:
                raise ValueError("nonseparated Fourier band")
        return "".join(signs)

    blocks = set()
    for i, j in product(range(10), repeat=2):
        block = frequency_class(i, j)
        if i == j:
            check(block[i] == "*" and block.count("0") == 9, "diagonal band")
        else:
            check(block[i] == "-" and block[j] == "+" and block.count("0") == 8, "ordered band")
        blocks.add(block)
    check(len(blocks) == 100, "band classification")

    # Actual continuous mixed block at (-4,4) for two noncommuting projections.
    # On q in [4,5] the cosine is negative up to 3*pi/2 and then <=1.
    # Only need cos(q)<=0 on [17/4,9/2] using 3<pi<4.
    lo, hi = F(17, 4), F(9, 2)
    check(4 < lo < hi < 5 and F(4, 2) < lo and hi <= F(3*3, 2), "cosine interval")
    check(g2 <= 1 and 2*h2 <= 1, "lower bounds for Fourier normalization")
    lower = (hi-lo)*(1-(hi-4)**2)**2*(lo-4)**2*(1-(hi-4)**2/2)
    p, q = scale(add(I, Z), F(1, 2)), scale(add(I, X), F(1, 2))
    check(matmul(p, p) == p and matmul(q, q) == q, "projection witnesses")
    gap = lower**2*abs(bracket(p, q)[0][1])/2
    check(lower == F(63, 8192) and gap > 0, "strict ordered product witness")
    print(f"PASS 10 diagonal and 90 ordered blocks, continuous d=2 order gap in entry (0,1) >= {gap}")


def tensor_checks():
    # Columns are the four V's. L is a proper boost in the 01 plane.
    t = F(1, 2)
    v = ((1, 1, 1, 1), (0, t, 0, 0), (0, 0, t, 0), (0, 0, 0, t))
    boost = ((F(5, 3), F(4, 3), 0, 0), (F(4, 3), F(5, 3), 0, 0),
             (0, 0, 1, 0), (0, 0, 0, 1))
    metric = ((-1, 0, 0, 0),) + eye(4)[1:]
    inv = matmul(matmul(metric, transpose(boost)), metric)
    check(matmul(inv, boost) == eye(4), "Lorentz transformation")
    labels = [(i, j) for i in range(4) for j in range(i, 4)]

    def pull(frame, tensor):
        return matmul(matmul(transpose(frame), tensor), frame)

    coeff = []
    for i, j in labels:
        tensor = tuple(tuple(int((m, n) in ((i, j), (j, i))) for n in range(4)) for m in range(4))
        obs = pull(v, tensor)
        check(pull(matmul(boost, v), pull(inv, tensor)) == obs, "tensor covariance")
        coeff.append(tuple(obs[k][l] for k, l in labels))
    check(rank(coeff) == 10, "tensor basis")
    vectors = transpose(v)
    db = []
    for i, j in labels:
        u, w = vectors[i], vectors[j]
        d = u[0]*w[0]-dot(u[1:], w[1:])
        b = tuple(u[0]*w[k]+w[0]*u[k] for k in range(1, 4))
        check(d > 0, "timelike basis")
        db.append((d, b))
    vals = []
    for (d, b), (e, c) in combinations(db, 2):
        a = tuple(d*y-e*x for x, y in zip(b, c))
        value = d*dot(c, a)-e*dot(b, a)
        check(value == dot(a, a) and value > 0, "classical bracket")
        vals.append(value)
    check(len(vals) == 45, "pair count")
    print(f"PASS tensor rank 10, rational boost on 10 basis tensors, 45 positive limits, minimum = {min(vals)}")
    flat_width_check(vals)


def flat_width_check(vals):
    """Track constants in the classical bracket estimate for all 0 < r <= 1.

    Derivative bounds are coefficients after extracting the stated powers
    of r and sqrt(volume). All wave-evolution inequalities are in the proof.
    """
    df = 2*factorial(2)
    ddf = 2*factorial(2)+8*factorial(3)+4*factorial(4)
    check((df, ddf) == (4, 148), "bump bounds")
    check(min(vals) == F(1, 4) and max(vals) <= 4, "test slope range")
    slope, q = 2, 3
    j = F(3, 2)*slope + q
    s = slope + F(5, 4)*q
    ds = F(5, 4)*slope
    check(max(j, s) <= 6, "affine coefficients")
    u = df*j + q + slope
    du = ddf*j + df*slope + df*(q+slope) + slope
    dw = df*6 + ds
    ddw = ddf*6 + 2*df*ds
    check((u, du, ddw) == (29, 918, 908) and dw <= 27, "spatial derivatives")
    alpha = u + (u+du) + (6+3*ddw)
    xi = u + 6 + (6+dw)
    check(alpha <= 4000 and xi <= 70, "pullback estimates")
    eps = F(1, 2**27)  # epsilon / r^2
    check(6+70*eps < 7 and eps < F(1, 2), "time width")
    err = 2*(4000*7+29*70)*eps*(2**3 * 3**3)
    check(err < F(1, 8) and all(v-err > v/2 for v in vals), "finite smearing")
    print(f"PASS flat epsilon/r^2 = {eps}, all 45 finite-width bracket quotients >= {min(vals)-err}")


# Exact two-coordinate Fourier series on the circle, with normalized Haar measure.
# Terms are keyed by integer frequency pairs. Coefficients are real matrices.
g = {-1: F(2, 3), 0: F(1, 3), 1: F(2, 3)}
h = {4: F(3, 5), 5: F(4, 5)}


def amplitude(p, q, high):
    series = {}
    ident = eye(len(p))
    for j, op in enumerate((p, q)):
        check(matmul(op, op) == ident and transpose(op) == op, "symmetric involution")
        # Shifting h by pi*(I-op)/2 multiplies frequency m by op**m.
        for m, n in product(high, g):
            key = (m, n) if j == 0 else (n, m)
            weight = high[m]*g[n]
            term = scale(op if m % 2 else ident, weight)
            series[key] = add(series[key], term) if key in series else term
    return series  # 1/sqrt(2) outside


def effects(series):
    out = {}
    for (a, b), left in series.items():
        for (c, d), right in series.items():
            key = (c-a, d-b)
            term = scale(matmul(transpose(left), right), F(1, 2))
            out[key] = add(out.get(key, ZERO), term)
    return out


def fourier_checks():
    coeff = effects(amplitude(Z, X, h))
    check(coeff[0, 0] == I, "integral of K* K")
    for (a, b), op in coeff.items():
        check(coeff[-a, -b] == transpose(op), "Hermitian coefficients")
    for j, op in enumerate((Z, X)):
        for k in range(-6, 7):
            gh = sum(g[m]*g.get(m+k, 0) for m in g)
            hh = sum(h[m]*h.get(m+k, 0) for m in h)
            expected = scale(add(scale(I, gh), scale(op if k % 2 else I, hh)), F(1, 2))
            check(coeff.get((k, 0) if j == 0 else (0, k), ZERO) == expected, "marginal")
    check(bracket(coeff[1, 0], coeff[0, 1]) != ZERO, "incompatible marginals")
    # Independently reconstruct the (-5,+5) coefficient without expanding K* K.
    def factor(op):
        return add(scale(I, F(2, 5)), scale(op, F(4, 15)))
    check(coeff[-5, 5] == scale(matmul(factor(Z), factor(X)), F(1, 2)), "mixed order")
    print("PASS circle model  exact completeness, both marginal series, mixed (-5,5) block")
    negative("reversed ordered block", coeff[-5, 5] == scale(matmul(factor(X), factor(Z)), F(1, 2)))
    bad = effects(amplitude(Z, X, {0: F(3, 5), 1: F(4, 5)}))
    negative("overlapping pointer bands", bad[0, 0] == I)


def history_checks():
    # One spatial coordinate in an ultrastatic flat torus of side 100.
    # Two chains feed a common future, with a near-null pair at indices 0 and 4.
    points = [(0, 0), (1, 10), (2, 0), (3, 10), (F(9999, 1000), 10), (20, 5)]
    labels = range(len(points))
    def gap(i, j):
        t, s = points[i]
        u, v = points[j]
        return abs(s-v)-abs(t-u)
    radii = [min([F(1)] + [abs(gap(i, j)) for j in labels if i != j])*F(1, 8) for i in labels]

    def separated(rs):
        for i, j in combinations(labels, 2):
            t, s = points[i]
            u, v = points[j]
            if not t < u or min(rs[i], rs[j]) <= 0:
                return False
            if gap(i, j) > 0:
                if max(u-(t-4*rs[i]), t-(u-4*rs[j])) >= abs(s-v):
                    return False
            elif t + abs(s-v) >= u-4*rs[j]:
                return False
        return True

    check(separated(radii) and min(radii) == F(1, 8000), "diamond gaps")
    print(f"PASS 15 pairs of diamonds, minimum radius = {min(radii)}")
    negative("fixed radius across nearly null centres", separated([F(1, 8)]*len(points)))

    def lifted(op, axis):
        return kron(op, I) if axis == 0 else kron(I, op)

    def site(i):
        if i == 5:
            return kron(Z, X), kron(X, I)
        axis = 0 if points[i][1] == 0 else 1
        return lifted(Z, axis), lifted(X, axis)

    for i, j in combinations(labels, 2):
        if gap(i, j) > 0:
            for a, b in product(site(i), site(j)):
                check(matmul(a, b) == matmul(b, a), "all spacelike Fourier modes commute")
    # Evaluate at actual circle points exp(i z) = +/-1, retaining 1/sqrt(2)
    # per amplitude as a separate common normalization.
    outcomes = [(1, 1), (1, -1), (-1, 1), (1, 1), (-1, -1), (-1, 1)]
    ops = []
    for i, (x, y) in enumerate(outcomes):
        op = scale(eye(4), 0)
        for (a, b), coeff in amplitude(*site(i), h).items():
            op = add(op, scale(coeff, x**(a % 2)*y**(b % 2)))
        ops.append(op)
    rho = tuple(tuple(F(x*y, 30) for y in range(1, 5)) for x in range(1, 5))

    def path(order):
        w = eye(4)
        state, density = rho, F(1)
        for i in order:
            w = matmul(ops[i], w)
            nxt = scale(matmul(matmul(ops[i], state), transpose(ops[i])), F(1, 2))
            prob = sum(nxt[j][j] for j in range(4))
            check(prob > 0, "positive conditional density")
            state = scale(nxt, 1/prob)
            density *= prob
        raw = scale(matmul(matmul(w, rho), transpose(w)), F(1, 2**len(order)))
        check(raw == scale(state, density), "conditional telescoping")
        return w, density, state

    edges = [(i, j) for i, j in combinations(labels, 2) if gap(i, j) < 0]
    orders = [o for o in permutations(labels) if all(o.index(i) < o.index(j) for i, j in edges)]
    ref = path(tuple(labels))
    check(len(orders) == 10 and all(path(o) == ref for o in orders), "all extensions")
    print(f"PASS all {len(orders)} linear extensions, identical products, posteriors and joint density {ref[1]}")
    other = path((2, 1, 0, 3, 4, 5))
    negative("reversing timelike events gives equal density", ref[1] == other[1])
    negative("reversing timelike events gives equal posterior", ref[2] == other[2])


if __name__ == "__main__":
    continuous_checks()
    tensor_checks()
    fourier_checks()
    history_checks()
    print("ALL CHECKS PASSED (exact identities and finite witnesses, analytic arguments in proof.md)")

