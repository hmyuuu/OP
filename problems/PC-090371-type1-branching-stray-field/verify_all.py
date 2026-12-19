#!/usr/bin/env python3
"""Exact finite checks for proof.md. This is not a continuum proof checker."""
import os
import sys
from fractions import Fraction as F
from itertools import product

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"
if not __debug__ or sys.flags.optimize:
    raise SystemExit("Refusing optimized Python. Run without -O or -OO.")


class Mismatch(Exception):
    pass


def equal(actual, expected, label):
    if actual != expected:
        raise Mismatch(f"{label}: got {actual!r}, expected {expected!r}")


def reject(label, function, *args):
    try:
        function(*args)
    except Mismatch:
        print(f"PASS  negative control rejected ({label})")
        return
    raise Mismatch("negative control escaped detection: " + label)


def exponents():
    d = F(8, 5)
    b = 2 - d
    time = F(7, 5)
    mass = d / time
    action = 2 - time
    equal(b, F(2, 5), "field exponent")
    equal(mass, F(8, 7), "mass exponent")
    equal(action / time, F(3, 7), "action per path")
    equal(1 - mass / 2, F(3, 7), "integrated perimeter")
    equal((1 + F(3, 7)) * (d - 1) / 2, F(3, 7), "bootstrap")
    equal(1 + d * F(3, 4), 2*d - 1, "cloud cost")
    equal(2 - 1/d, F(11, 8), "self interaction")
    equal(1 / (2 - 1/d - F(1, 2)), mass, "mass comparison")
    equal({d/2 + time, d + action, 2*d - 1}, {F(11, 5)}, "balanced costs")
    equal(1 - time, -b, "tilt cutoff cost")
    equal(d + 2 - b, 2*d, "cross estimate")
    equal((2*d - 2, d - b), (F(6, 5),)*2, "contact dimension")
    equal(b + 2*d - 2, d, "shape observable")
    equal((d > 1, d < 2), (True, True), "symmetry exponents")
    print("PASS  mass, action, perimeter, field, contact and shape exponents")
    alpha = d - F(3, 2)
    delta = b/(1+alpha)
    equal(alpha, F(1, 10), "annulus Hölder exponent")
    equal(2-d-F(1, 2), -alpha, "dyadic shell")
    equal(2-d+F(1, 2), 1-alpha, "differentiated shell")
    equal({alpha*delta, b-delta}, {F(2, 55)}, "thin-annulus interpolation")
    print("PASS  dyadic shell, density regularity and cross-density exponents")


# Sparse polynomials in (x, y, a). The derivative of p/Q^(n/2)
# has numerator Q*partial_j p - n*x_j*p over Q^((n+2)/2).
zero = (0, 0, 0)
one = {zero: F(1)}


def add(*polys):
    out = {}
    for p in polys:
        for k, v in p.items():
            out[k] = out.get(k, F(0)) + v
    return {k: v for k, v in out.items() if v}


def scale(p, c):
    return {k: v*c for k, v in p.items() if v*c}


def shift(p, j, degree=1):
    out = {}
    for k, v in p.items():
        powers = list(k)
        powers[j] += degree
        out[tuple(powers)] = v
    return out


def deriv(p, j):
    return shift({k: v*k[j] for k, v in p.items() if k[j]}, j, -1)


def numerator(p, n, j):
    dp = deriv(p, j)
    return add(*(shift(dp, k, 2) for k in range(3)), scale(shift(p, j), -n))


def check_kernel(coefficient):
    a = shift(one, 2)
    xy2 = add(shift(one, 0, 2), shift(one, 1, 2))
    a2 = shift(one, 2, 2)
    equal(numerator(one, 1, 2), scale(a, -1), "Coulomb derivative")
    equal(numerator(a, 3, 2), add(xy2, scale(a2, coefficient)), "Poisson derivative")
    for p, n in ((one, 1), (a, 3)):
        second = [numerator(numerator(p, n, j), n+2, j) for j in range(3)]
        equal(add(*second), {}, "harmonicity")
    laplace_xy = add(*(numerator(numerator(one, 1, j), 3, j) for j in (0, 1)))
    equal(laplace_xy, numerator(a, 3, 2), "horizontal Laplacian")
    wd = numerator(numerator(a, 3, 2), 5, 2)
    equal(wd, shift(add(scale(xy2, -9), scale(a2, 6)), 2), "W derivative")


def check_height(factor):
    # At a point source, polar integration gives
    # pi*int P_h^2 dx = h^2/4 * int_(h^2)^infty u^-3 du.
    for h in (F(1, 32), F(2, 5), F(1), F(19, 7)):
        lhs = h*h/4 * (h*h)**-2 / 2
        rhs = 1/(2*(factor*h)**2)  # pi*P_(factor*h)(0)
        equal(lhs, rhs, "Poisson height")


def check_mixed(sign):
    # One-dimensional displacements of a finite planar configuration
    # on the x axis. Only interactions between distinct groups are used.
    groups = (((-8, 2), (-5, 1)), ((0, 4), (2, 3)), ((9, 1), (11, 3)))

    def pair(i, j, z):
        return sum(F(a*b, abs(x-y-z)) for x, a in groups[i] for y, b in groups[j])

    def full(z):
        return sum(pair(i, j, z[i]-z[j]) for i in range(3) for j in range(i+1, 3))

    def cut(indices, z):
        return sum(pair(i, j, z) for i in indices for j in range(3) if j not in indices)

    original = full([0, 0, 0])
    for i, j in product(range(3), repeat=2):
        if i == j:
            continue
        for u, v in product((-1, 0, 1), repeat=2):
            shifts = [0, 0, 0]
            shifts[i], shifts[j] = u, v
            single = cut([i], u) - cut([i], 0) + cut([j], v) - cut([j], 0)
            mixed = pair(i, j, u-v) - pair(i, j, u) - pair(i, j, -v) + pair(i, j, 0)
            equal(full(shifts)-original, single+sign*mixed, "two shifts")
            equal(cut([i], u)+cut([j], u)-cut([i, j], u),
                  pair(i, j, u)+pair(i, j, -u), "cut symmetrization")


def plus(x, y):
    return tuple(a+b for a, b in zip(x, y))


def mul(c, x):
    return tuple(c*a for a in x)


def diff(x, y):
    return plus(x, mul(-1, y))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def sq(x):
    return dot(x, x)


def weighted(values, weights):
    return tuple(sum(w*v[j] for w, v in zip(weights, values)) for j in (0, 1))


def check_transfer(sign):
    # Centered incoming histories, nontrivial common segment and unequal masses.
    weights = [F(1), F(2), F(3)]
    start = [(-4, 2), (2, 2), (0, -2)]
    middle = [(1, 0), (1, 0), (2, 5)]
    y1, y2 = (3, -2), (1, 4)
    ratio = F(25, 16)
    d = diff(y2, y1)
    total = sum(weights)
    f = [F(-2), F(4), F(-2)]
    signed = [w*v for w, v in zip(weights, f)]
    equal(weighted(start, weights), (0, 0), "barycenter")
    equal(sum(signed), 0, "weight variation")
    for tau, frac in product((F(2, 7), F(3), F(16, 5)), (F(1, 3), F(3, 4))):
        def action(wts, displacement, multiplier):
            val = F(0)
            for w, x, z in zip(wts, start, middle):
                mid = plus(z, mul(frac, displacement))
                end = plus(y1, displacement)
                val += multiplier*w*(sq(diff(mid, x))/(frac*tau)
                                     + sq(diff(end, mid))/((1-frac)*tau))
            return val
        raw = action(weights, (0, 0), 1)
        transferred = action(weights, d, ratio)
        equal(transferred-ratio*raw, ratio*total*(sq(y2)-sq(y1))/tau, "drift cost")
        delta = action(signed, d, ratio) - ratio*action(signed, (0, 0), 1)
        equal(delta, sign*2*ratio*dot(d, weighted(start, signed))/tau, "drift variation")
        # Shift the starting side by -z while fixing the end.
        z = (F(1, 5), F(-3, 7))
        equal(action(weights, z, 1)-raw, total*(sq(z)+2*dot(z, y1))/tau, "cut shift")


def check_geometry():
    # Centered similarities, including an orientation reversal.
    def rot(x):
        return (-x[1], x[0])

    def reflect(x):
        return (x[1], x[0])

    p = (3, -7)
    for l0, li in product((F(1, 2), F(1), F(7, 3)), repeat=2):
        def g(x):
            return plus(p, mul(li/l0, reflect(rot(x))))
        for x in ((0, 0), (2, 3), (F(1, 7), F(-13, 11))):
            equal(mul(1/li, reflect(diff(g(x), p))), mul(1/l0, rot(x)), "T_i g = T_0")
            equal(sq(diff(g(x), g((0, 0)))), (li/l0)**2*sq(x), "similarity ratio")
    # An isometry fixing the line direction and translating transversely
    # produces a nonzero transverse translation on squaring.
    for sign in (-1, 1):
        def h(x):
            return (sign*x[0]+3, x[1]+7)
        for x in ((0, 0), (2, 4)):
            equal(diff(h(h(x)), x), ((sign+1)*3, 14), "transverse translation")


def check_profiles():
    # Two sites at scaled distance 3a/2, so the denominator with
    # height 2a is the cube of 5a/2. Suppress 1/(2*pi) everywhere.
    # Each row gives the weights at the two sites for one group.
    groups = ((F(1, 6), F(1, 12)), (F(1, 4), F(0)), (F(1, 6), F(1, 3)))
    total = tuple(map(sum, zip(*groups)))
    equal(sum(total), 1, "profile mass")
    for base, factor in product((F(1, 3), F(1, 2), F(2)), (F(1, 2), F(1), F(2))):
        R, a = base**5, factor**5
        mass_unit, amplitude = base**8, factor**2

        def kernel(height, i, j):
            hyp = 2*height if i == j else F(5, 2)*height
            return 2*height/hyp**3

        def integrate(left, right, fn):
            return sum(left[i]*right[j]*fn(i, j) for i, j in product(range(2), repeat=2))

        J = lambda x, y, h: integrate(x, y, lambda i, j: kernel(h, i, j))
        disk = lambda x, y: integrate(x, y, lambda i, j: int(i == j))
        field = (base*factor)**2*J(total, total, a*R)
        pairs = disk(total, total)/mass_unit
        full = mul(1/mass_unit, total)
        from_shapes = F(0)
        counts = F(0)
        for row in groups:
            rho = mul(1/mass_unit, row)
            from_shapes += sum(row)*amplitude*J(rho, full, a)/sum(rho)
            counts += sum(row)*disk(rho, full)/sum(rho)
        equal(from_shapes, field, "field profile")
        equal(counts, pairs, "disk profile")
    print("PASS  9 exact two-site field and pair-count profile comparisons")


def main():
    exponents()
    check_kernel(-2)
    check_height(2)
    print("PASS  symbolic harmonicity, Poisson derivatives, W derivative and height 2h")
    check_mixed(1)
    print("PASS  cut symmetrization and 54 ordered two-shift comparisons")
    check_transfer(-1)
    print("PASS  cut tilt, transfer cost and signed first variation")
    check_geometry()
    print("PASS  similarity normalization and transverse translation checks")
    check_profiles()
    reject("wrong Poisson numerator", check_kernel, -1)
    reject("height h instead of 2h", check_height, 1)
    reject("reversed mixed correction", check_mixed, -1)
    reject("reversed transfer drift", check_transfer, 1)
    print("PASS  all finite checks. The full coefficient question remains open.")


if __name__ == "__main__":
    main()
