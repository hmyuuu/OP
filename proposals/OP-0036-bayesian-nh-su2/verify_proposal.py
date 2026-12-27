#!/usr/bin/env python3
"""Exact rational checks for the two-Bell Bayesian rotation problem. Python 3.9+.

No sampling, floating point, numerical SDP or external data. The script bounds
both optima from outside. It does not decide whether they coincide.
"""
from fractions import Fraction as F
from itertools import product

I = range(16)
J = range(3)
PAIRS = list(product(range(4), repeat=2))
HALF = F(1, 2)


def check(test, reason):
    if not test:
        raise ValueError(reason)


def negative_control(test, expected):
    try:
        test()
    except ValueError as err:
        if str(err) != expected:
            raise
        print("Expected failure caught:", err)
    else:
        raise RuntimeError("Negative control unexpectedly passed")


def atan_bounds(n):
    # Even number of alternating terms gives a lower bound on atan(1/n).
    v = sum(F((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(16))
    return v, v + F(1, 33*n**33)


def inputs():
    # R = pi/4 = 4 atan(1/5) - atan(1/239), by Machin's identity.
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    lo, hi = 4*a-d, 4*b-c
    # Under density 3 r^2/R^3, C_m = E cos(mr).
    # Use outward rational endpoints, including dependence on both powers.
    c2 = (3/(2*hi)-3/(4*lo**3), 3/(2*lo)-3/(4*hi**3))
    c4 = (-3/(8*lo**2), -3/(8*hi**2))
    scale = 10**16
    def enclose(x):
        return F((x[0]*scale)//1, scale), F(-((-x[1]*scale)//1), scale)
    return enclose(c2), enclose(c4), enclose((lo**2/5, hi**2/5))


def moments(c2, c4, noise=HALF):
    # In the phased Bell basis the pure vector is (cos r, n sin r).
    # E[r sin(2r)]=3 C_2/2, E[r sin(4r)]=3(1+C_4)/4 by parts.
    s2, s4 = 3*c2/2, 3*(1+c4)/4
    radial = {(0, 0): F(1), (2, 0): (1+c2)/2, (2, 2): (1-c2)/2,
              (4, 0): (3+4*c2+c4)/8, (4, 2): (1-c4)/8,
              (4, 4): (3-4*c2+c4)/8, (2, 1): s2/2,
              (4, 1): s2/4+s4/8, (4, 3): s2/4-s4/8}

    def avg(indices, axis):
        # axis=0 for A, 1..3 for B_i. Odd angular moments vanish.
        spatial = tuple(i for i in indices if i)
        angles = spatial + ((axis,) if axis else ())
        counts = [angles.count(i) for i in (1, 2, 3)]
        if any(k % 2 for k in counts):
            return F(0)
        # Nonzero second moments = 1/3. Fourth = 1/5 or 1/15.
        denom = {0: 1, 2: 3, 4: 5 if 4 in counts else 15}[len(angles)]
        return radial[len(indices), len(spatial)] / denom

    a, b = noise/4, 1-noise
    def entry(row, col, axis):
        u, v = row
        w, z = col
        return (a*a*(u == w)*(v == z)*avg((), axis)
                + a*b*((u == w)*avg((v, z), axis) + (v == z)*avg((u, w), axis))
                + b*b*avg((u, w, v, z), axis))

    return [[[entry(row, col, i) for col in PAIRS] for row in PAIRS]
            for i in range(4)]


def mat(f):
    return [[f(i, j) for j in I] for i in I]


def mul(a, b):
    return mat(lambda i, j: sum(a[i][k]*b[k][j] for k in I if a[i][k]))


def inner(a, b):
    return sum(a[i][j]*b[i][j] for i in I for j in I)


def validate(ms, c2):
    for k, m in enumerate(ms):
        check(sum(m[i][i] for i in I) == int(k == 0), "wrong trace")
        for i, j in product(I, repeat=2):
            x, y = PAIRS[i]
            u, v = PAIRS[j]
            check(m[i][j] == m[j][i] == m[4*y+x][4*v+u], "symmetry")
        # Partial trace over the second pair must reproduce the first.
        for x, y in product(range(4), repeat=2):
            marginal = sum(m[4*x+t][4*y+t] for t in range(4))
            if k:
                target = c2/8 if {x, y} == {0, k} else 0
            else:
                target = (F(1, 8) + ((1+c2)/4 if x == 0 else (1-c2)/12))*(x == y)
            check(marginal == target, "single-pair marginal")
    a = ms[0]
    # E Tr(tau_theta^2) = (5/8)^2 + 3(1/8)^2. Independent draws
    # would give Tr((E tau_theta)^2), strictly smaller.
    check(sum(a[4*i+j][4*j+i] for i, j in PAIRS) == F(7, 16),
          "wrong shared-parameter swap expectation")
    check(all(a[i][i] > sum(abs(a[i][j]) for j in I if i != j) for i in I),
          "positive definiteness by diagonal dominance")


def solve(rows):
    # Gauss-Jordan on an augmented rational matrix.
    for i in range(len(rows)):
        pivot = next(j for j in range(i, len(rows)) if rows[j][i])
        rows[i], rows[pivot] = rows[pivot], rows[i]
        rows[i] = [v/rows[i][i] for v in rows[i]]
        for j, row in enumerate(rows):
            if i != j and row[i]:
                rows[j] = [v-row[i]*w for v, w in zip(row, rows[i])]
    return [r[-1] for r in rows]


def sld_gain(a, bs):
    # Solve A H_i + H_i A = 2 B_i in a sparse symmetric basis.
    # Check the entire equation afterwards, including omitted coordinates.
    gain = F(0)
    for b in bs:
        pairs = [(i, j) for i in I for j in range(i, 16) if b[i][j]]
        def coeff(i, j, k, l):
            return (a[i][k]*(j == l) + (i == k)*a[l][j]
                    + (a[i][l]*(j == k) + (i == l)*a[k][j])*(k != l))
        values = solve([[coeff(i, j, k, l) for k, l in pairs] + [2*b[i][j]]
                        for i, j in pairs])
        h = mat(lambda i, j: F(0))
        for (i, j), value in zip(pairs, values):
            h[i][j] = h[j][i] = value
        ah = mul(a, h)
        check(mat(lambda i, j: ah[i][j] + ah[j][i]) == mat(lambda i, j: 2*b[i][j]),
              "SLD residual")
        gain += inner(h, b)
    return gain/3


def projectors():
    # Product of two orthonormal four-outcome readouts in the phased basis.
    local = [(1, x, y, x*y) for x, y in product((-1, 1), repeat=2)]
    vectors = [[u[i]*v[j] for i, j in PAIRS] for u, v in product(local, repeat=2)]
    check(all(sum(x*y for x, y in zip(u, v)) == 16*(i == j)
              for i, u in enumerate(vectors) for j, v in enumerate(vectors)),
          "readout basis")
    return [mat(lambda i, j: F(w[i]*w[j], 16)) for w in vectors]


def measurement(ms, effects):
    # Freeze one rational estimator at the centre of the moment rectangle.
    estimates = [[inner(m, e)/inner(ms[0], e) for m in ms[1:]] for e in effects]
    def combine(weights):
        return mat(lambda i, j: sum(w*e[i][j] for w, e in zip(weights, effects)))
    x = [combine([v[k] for v in estimates]) for k in J]
    l = [[combine([v[k]*v[h] for v in estimates]) for h in J] for k in J]
    for k, h in product(J, repeat=2):
        check(l[k][h] == l[h][k] == mul(x[k], x[h]), "projective Schur identity")
    return estimates, x, l


def risk_shift(ms, effects, estimates, x, l):
    a, *bs = ms
    via_blocks = sum(inner(a, l[k][k])-2*inner(bs[k], x[k]) for k in J)/3
    direct = F(0)
    for e, v in zip(effects, estimates):
        p = inner(a, e)
        check(p > 0, "outcome probability")
        direct += sum(p*v[k]**2-2*v[k]*inner(bs[k], e) for k in J)
    check(direct/3 == via_blocks, "Bayes risk mismatch")
    return via_blocks


def show(q, upper=False):
    scale = 10**11
    n = -((-q*scale)//1) if upper else (q*scale)//1
    return f"{n//scale}.{n%scale:011d}"


def main():
    c2, c4, prior = inputs()
    u, v = sum(c2)/2, sum(c4)/2
    ms = moments(u, v)
    effects = projectors()
    estimates, x, l = measurement(ms, effects)
    check(all(sum(t*t for t in w) <= 5*prior[0] for w in estimates), "estimate outside ball")
    lower, upper = [], []
    # Affine moments. The relaxed optimum after dropping off-diagonal
    # constraints is concave (infimum of affine functions). A fixed physical
    # strategy is affine. Hence both outer bounds hold over the rectangle.
    for p, q in product(c2, c4):
        corner = moments(p, q)
        validate(corner, p)
        lower.append(prior[0]-sld_gain(corner[0], corner[1:]))
        upper.append(prior[1]+risk_shift(corner, effects, estimates, x, l))
    lo, hi = min(lower), max(upper)
    check(0 < lo < hi < prior[0], "nontrivial benchmark")
    print("PASS  4 rational corners, 16x16 moments, partial traces and symmetries")
    print("PASS  shared parameter: swap expectation 7/16 at each corner")
    print("PASS  12 exact SLD equations and 16 projective outcomes")
    print("PASS  9 Schur block identities and two evaluations of the same risk")
    print("Prior risk in [" + show(prior[0]) + ", " + show(prior[1], True) + "]")
    print(show(lo), "<= R_NH <= R_physical <= R_product <=", show(hi, True))
    check(moments(u, v, F(1)) == [mat(lambda i, j: F(int(i == j), 16))]
          + [mat(lambda i, j: F(0))]*3, "complete depolarization")
    print("PASS  lambda=1: A=I/16, all B_i=0, both optima equal prior risk")
    wrong = [mat(lambda i, j: 4*ms[0][i][j])] + ms[1:]
    negative_control(lambda: validate(wrong, u), "wrong trace")
    marginal = [sum(ms[0][4*i+t][4*i+t] for t in range(4)) for i in range(4)]
    independent = mat(lambda i, j: marginal[i//4]*marginal[i%4]*(i == j))
    negative_control(lambda: validate([independent] + ms[1:], u),
                     "wrong shared-parameter swap expectation")
    # Decrease (L_11)_{00} only. The Schur complement now has a negative
    # diagonal, so the putative moments cannot come from any measurement.
    def schur_test(entry):
        check(entry >= sum(t*t for t in x[0][0]), "negative Schur diagonal")
    schur_test(l[0][0][0][0])
    negative_control(lambda: schur_test(l[0][0][0][0]-F(1, 1024)),
                     "negative Schur diagonal")
    print("PASS  sanity checks only. Equality at lambda=1/2 remains undecided.")


if __name__ == "__main__":
    main()
