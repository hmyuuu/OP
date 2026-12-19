#!/usr/bin/env python3
"""Exact algebra checks for PC-845. This is not a formal verification of the PDE."""
import os
import sys
from fractions import Fraction as Q
from itertools import combinations_with_replacement

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"


def check(condition, label):
    if not condition:
        raise ValueError(label)


def must_fail(test, label):
    try:
        test()
    except ValueError as error:
        if str(error) != label:
            raise
        print("NEGATIVE CONTROL rejected:", label)
        return
    raise RuntimeError("negative control passed: " + label)


# Sparse commuting polynomials over Z. A variable (component, sorted directions)
# denotes a jet of B (0,1,2) or w (3). Variables 4,5,6 are spatial coordinates.
axes = range(3)
zero = {}


def var(c):
    return {((c, ()),): 1}


def collect(terms):
    result = {}
    for monomial, value in terms:
        key = tuple(sorted(monomial))
        result[key] = result.get(key, 0) + value
    return {key: val for key, val in result.items() if val}


def add(*args):
    return collect(item for poly in args for item in poly.items())


def minus(a):
    return {m: -c for m, c in a.items()}


def mul(a, b):
    return collect((m + n, c * d) for m, c in a.items() for n, d in b.items())


def partial(poly, direction):
    def terms():
        for m, coefficient in poly.items():
            for pos, (c, inds) in enumerate(m):
                rest = m[:pos] + m[pos + 1:]
                if c < 4:
                    jet = (c, tuple(sorted(inds + (direction,))))
                    yield rest + (jet,), coefficient
                elif c == 4 + direction:
                    yield rest, coefficient
    return collect(terms())


def diff(v, directions):
    for i in directions:
        v = tuple(partial(a, i) for a in v)
    return v


def plus(*vectors):
    return tuple(add(*terms) for terms in zip(*vectors))


def neg(v):
    return tuple(minus(a) for a in v)


def scale(a, v):
    return tuple(mul(a, b) for b in v)


def dot(a, b):
    return add(*(mul(a[i], b[i]) for i in axes))


cycles = ((0, 1, 2), (1, 2, 0), (2, 0, 1))


def cross(a, b):
    return tuple(add(mul(a[j], b[k]), minus(mul(a[k], b[j])))
                 for i, j, k in cycles)


def curl(a):
    return tuple(add(partial(a[k], j), minus(partial(a[j], k)))
                 for i, j, k in cycles)


def grad(p):
    return tuple(partial(p, i) for i in axes)


def div(v):
    return add(*(partial(v[i], i) for i in axes))


def lap(v):
    return plus(*(diff(v, (i, i)) for i in axes))


def adv(v, u):
    return plus(*(scale(v[i], diff(u, (i,))) for i in axes))


def vector_checks():
    B = tuple(var(i) for i in axes)
    w = var(3)
    J = curl(B)
    check(not div(J), "div curl")
    check(curl(J) == plus(grad(div(B)), neg(lap(B))), "curl curl")
    hall = curl(cross(J, B))
    rhs = plus(adv(B, J), neg(adv(J, B)), scale(div(B), J))
    check(hall == rhs, "Hall transport signs including div B correction")
    # Include the correction for unrestricted jets in the scalar identity.
    norm2 = dot(B, B)
    time_half = dot(B, plus(lap(B), neg(hall)))
    squared_gradient = add(*(dot(diff(B, (i,)), diff(B, (i,))) for i in axes))
    stretch = dot(B, adv(B, J))
    correction = mul(div(B), dot(B, J))
    balance = add(time_half, squared_gradient, stretch, correction)
    check(add(balance, balance) == add(lap((norm2,))[0], dot(J, grad(norm2))),
          "maximum principle identity")
    print("PASS  curl, transport and scalar energy identities on unrestricted jets")
    count = 0
    orders = set()
    for directions in combinations_with_replacement(axes, 4):
        u = diff(B, directions)
        h = diff(J, directions)
        leading = cross(h, B)
        remainder = plus(diff(cross(J, B), directions), neg(leading))
        for entry in remainder:
            for monomial in entry:
                orders.add(tuple(sorted(len(inds) for c, inds in monomial)))
        test = curl(scale(w, u))
        boundary = cross(grad(w), u)
        check(test == plus(scale(w, h), boundary), "weighted curl rule")
        check(dot(test, leading) == dot(boundary, leading), "principal cancellation")
        check(bool(dot(boundary, leading)), "nontrivial cutoff term")
        count += 1
    check(count == 15 and orders == {(1, 4), (2, 3)}, "fourth-order commutators")
    print("PASS  all 15 fourth partials, principal cancellation and cutoff term")
    print("PASS  commutator orders", sorted(orders))
    label = "discarding the weighted Hall boundary term"
    must_fail(lambda: check(not dot(test, leading), label), label)


def exponents():
    m, dim, beta = 4, 3, 4
    # w=(1+u)^(-beta), u=|z-x|^2/r^2. Multiply r E_r/E by
    # (1+u) at the integrand level and compare both coefficients.
    power = 2*m - dim
    coefficients = (power, power + 2*beta)
    check(coefficients == (5, 13), "radius derivative")
    check(2*beta > dim, "integrable weight")
    check([k-m+Q(dim, 2) for k in (1, 2)] == [Q(-3, 2), Q(-1, 2)],
          "weighted annular kernel exponents")
    check(1 + 2*Q(-1, 2) == 0, "low cutoff power of M")
    check(1 + 2*(2-m+Q(dim, 2)) == 0, "high cutoff power of A")
    print("PASS  weight derivative in [5,13], kernel powers -3/2 and -1/2, band cutoffs")
    for n, reciprocal in ((5, lambda j: Q(1, 2)), (3, lambda j: Q(j, 6))):
        for j in range(1, n):
            h = lambda i: Q(i*(n-i), 2)
            check(2*h(j)-h(j-1)-h(j+1) == 1, "discrete convexity correction")
            check(reciprocal(j-1)+reciprocal(j+1) == 2*reciprocal(j),
                  "weighted Holder equality")
            check(reciprocal(j-1) + reciprocal(j) <= 2*reciprocal(j),
                  "weight derivative Holder bound")
    check(Q(1, 6)+Q(1, 3) == Q(1, 2), "L6 times L3")
    check(sum(Q(i, 3) for i in (1, 2)) == 1, "one factor each of A and rG")
    # A <= C M^(1/5) (F+M)^(4/5). Lower bound for (F+M)^2/A^2.
    theta = Q(m, m+1)
    a_power = 2/theta-2
    m_power = -2*(1-theta)/theta
    check((a_power, m_power) == (Q(1, 2), Q(-1, 2)), "damping powers")

    def absorption(p):
        check(a_power*p + m_power >= 2, "threshold M^4 absorbing M^2")
    absorption(5)
    check(a_power*5 + m_power == 2, "borderline power")
    print("PASS  weighted interpolation, commutator pairing and M^5 threshold")
    must_fail(lambda: absorption(4), "threshold M^4 absorbing M^2")
    # In q Y'=P-N-2A'/A with P,N,A'/A nonnegative, the coefficients
    # 1/q, -1/q, -2/q are monotone, so both endpoints certify the interval.
    for q in coefficients:
        check(Q(1, q) <= Q(1, 5) and -Q(1, q) <= -Q(1, 13)
              and -Q(2, q) <= 0, "moving scale signs")
    # Formal powers of M after multiplying by M^{-2}.
    check(2-2 == 0 and 1-2 == -1 and -2 < 0, "normalization")
    print("PASS  signs in upper bound for Y' on the whole radius derivative interval")


def examples():
    x, y, z = (var(i+4) for i in axes)
    psi = mul(add(mul(x, x), minus(mul(y, y))), z)
    b = (partial(psi, 1), minus(partial(psi, 0)), zero)
    check(div(b) == zero and lap(b) == (zero,)*3, "solenoidal harmonic core")
    check(curl(b) == (add(x, x), minus(add(y, y)), zero), "linear core current")
    check(partial(curl(b)[0], 0) == {(): 2}, "current gradient")
    # Consecutive shells and annuli are related by fixed ratios.
    check(Q(1, 4) < Q(1, 2), "disjoint shell condition")
    check(Q(2, 1)/Q(1, 2) < 8, "at most one lacunary pair per annulus")
    for base in (4, 8):
        check(Q(1, base**2)*base**2 == 1, "second-derivative scaling")
    print("PASS  harmonic core, shell and lacunary examples")


def planar_and_slow_checks():
    # A third-direction jet derivative carries one power of epsilon after
    # z -> epsilon*z. Extract the complete list of powers in the residual.
    def order_z(monomial):
        return sum(indices.count(2) for c, indices in monomial)

    def horizontal(poly):
        return {m: value for m, value in poly.items() if order_z(m) == 0}

    B = tuple(var(i) for i in axes)
    J = curl(B)
    Qfull = curl(cross(J, B))
    convection = adv(B, B)
    check(Qfull == curl(convection), "curl of convective derivative")
    flux = tuple(add(*(partial(mul(B[i], B[j]), i) for i in axes))
                 for j in axes)
    check(flux == plus(convection, scale(div(B), B)), "tensor divergence")
    Qplanar = tuple(horizontal(p) for p in Qfull)
    b_grad_c = horizontal(convection[2])
    check(Qplanar[:2] == (partial(b_grad_c, 1), minus(partial(b_grad_c, 0))),
          "planar horizontal flux")
    check(all(c in (0, 1) for m in Qplanar[2] for c, inds in m),
          "vertical Hall term independent of vertical field")
    check(horizontal(adv(J, B)[2]) == zero, "horizontal current tangent to c")
    residual = plus(Qfull, neg(Qplanar), neg(diff(B, (2, 2))))
    check({order_z(m) for poly in residual for m in poly} == {1, 2},
          "slow residual carries vertical derivatives")
    print("PASS  flux divergence, planar components and slow residual powers 1 and 2")

    # Coefficients of epsilon in the divergence of the corrected initial data.
    a = B[:2]
    q = add(partial(a[0], 0), partial(a[1], 1))
    horizontal_part = add(*(partial(partial(a[i], 2), i) for i in (0, 1)))
    vertical_part = partial(q, 2)
    check(add(minus(horizontal_part), vertical_part) == zero, "slow divergence")
    label = "wrong sign in slow divergence correction"
    must_fail(lambda: check(add(horizontal_part, vertical_part) == zero, label), label)

    loss = Q(1, 2)  # vertical L2 scaling
    check(min(k-loss for k in (1, 2)) == Q(1, 2), "residual L2 gain")
    check(Q(5, 4) == 1/(1-Q(1, 5)), "D^(5/4) in planar decay")
    check(1/(Q(5, 4)-1) == 4, "squared norm decay t^-4")
    low = 1 + Q(2, 2)
    high = low - 4
    check(-low/2 == -2-high/2 == -1, "split planar gradient decay")
    check(3-Q(2, 2)-1 == 1, "kernel L1 vertical L2 horizontal")
    print("PASS  divergence correction, residual sqrt(epsilon), decay and kernel powers")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O or -OO")
    vector_checks()
    exponents()
    examples()
    planar_and_slow_checks()
    print("All exact algebra checks passed. Analytic estimates require the proof.")
