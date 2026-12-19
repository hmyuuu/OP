#!/usr/bin/env python3
"""Exact finite checks for PC-3916. No files, network, or third-party modules."""
import sys
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial
from itertools import product, combinations_with_replacement

if not __debug__:
    raise SystemExit("Run without -O or -OO.")


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def negative(label, test):
    try:
        test()
    except ValueError as exc:
        require(str(exc) == label, "wrong failure in control: " + str(exc))
        print("EXPECTED FAIL (negative control) " + label)
    else:
        raise RuntimeError("negative control passed: " + label)


# Polynomials in increasing powers, always with rational coefficients.
def poly(values):
    a = list(map(Q, values)) or [Q(0)]
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return tuple(a)


def plus(*args):
    a = [Q(0)] * max(map(len, args))
    for p in args:
        for i, c in enumerate(p):
            a[i] += c
    return poly(a)


def times(*args):
    a = poly([1])
    for p in args:
        c = [Q(0)] * (len(a) + len(p) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(p):
                c[i + j] += x * y
        a = poly(c)
    return a


def diff(p):
    return poly(i * p[i] for i in range(1, len(p)))


def integral(p):
    return sum(c / (i + 1) for i, c in enumerate(p))


def check_smooth():
    # a = exp(-v/2), y = 2 exp(h) - 1 on the moving shell.
    a = poly([Q(1, 2), 0, 0, 5, -Q(15, 2), 3])
    linear = poly([1, 1])
    da = diff(a)
    require(da == times([15], [0, 0, 1], [1, -1], [1, -1]), "monotonicity")
    require((a[0], sum(a)) == (Q(1, 2), 1), "endpoint values")
    for d in (da, diff(da)):
        require(d[0] == 0 and sum(d) == 0, "C2 extension")
    g = plus([1], times([-1], a, a))
    jac = times([Q(1, 2)], linear, linear)
    gm = times(jac, diff(g), diff(g))
    target = times([4], jac, da, da)
    require(gm == times(target, a, a), "Mayer and force variance relation")
    # Independently check the Fourier moment via G=e^(h/2)g including
    # the plateau y<0 with total e^h dh weight 1/2.
    gg = plus(times([Q(1, 2)], g), times(linear, diff(g)))
    mass = (g[0] ** 2 + integral(times(g, g))) / 2
    moment = mass / 4 + g[0] ** 2 / 8 + integral(times(gg, gg)) / 2
    require(moment == integral(gm), "spectral first moment")
    require(0 < moment < integral(target), "positive variance gap")
    print("PASS smooth profile, m0 =", mass)
    print("  GMCT kernel(0)/mu =", moment)
    print("  DMFE kernel(0)/mu =", integral(target))
    print("  difference        =", integral(target) - moment)
    negative("equal smooth variances", lambda:
             require(moment == integral(target), "equal smooth variances"))


def check_geometry():
    # Determinant of the quadratic form for the retained MCT wave number.
    v = poly([0, 1])
    a = times([1, -1], [1, -1])
    det = plus(times(plus([1], times([-1], a)),
                     plus([1], times([-Q(1, 2)], a))), times([-1], v))
    require(det == times([Q(1, 2)], v, v, [1, -1], [3, -1]), "determinant")
    # Verify split and deletion identities with an independent explicit p^2.
    count = 0
    for x, r, j, spectator in product(
            (Q(1, 30), Q(1), Q(5, 2), Q(13)),
            (Q(1, 100), Q(1, 4), Q(1), Q(6)),
            range(-12, 13), (Q(0), Q(1, 64), Q(7))):
        w = Q(j, 12)
        u = r * r
        p2 = (x - r*w)**2 + u*(1-w*w)
        e = x*x + spectator
        ep = p2 + u + spectator
        require(ep - ((1-w*w)*e + u) == (r-x*w)**2 + w*w*spectator,
                "split identity")
        require(p2 >= (1-w*w)**2 * (x*x + u/2), "retained leg bound")
        for removed in (p2, u, spectator):
            left = ep - removed
            require(left >= u*(1-w*w), "deleted leg bound")
            if removed <= Q(1, 64) and u >= Q(1, 16):
                require(left >= (1-w*w)*(e + u/2), "good split bound")
        count += 1
    print("PASS polynomial determinant and", count, "rational split cases")


def check_support(max_q):
    cap = Q(9, 4)
    require(2 * max_q**2 < cap, "ordinary energy budget")
    require(7 + max_q**2 < 9 and 9 + max_q**2 < 16, "child length caps")
    # d >= 400 on the restricted angular set. All inequalities below then
    # follow at larger d as well, since 3/sqrt(d) decreases.
    require(2*(1-Q(3, 20)) >= 1, "child minimum")
    require((1 - max_q*Q(3, 20))/(1 + max_q) >= Q(1, 4), "other angle")
    require(10 + max_q < 20 and max_q < 2, "MCT upper endpoint")
    require((Q(5, 2)-cap)/(9-cap) == Q(1, 27), "A good fraction")
    require(5 - cap/2 - Q(9, 10) > cap, "B deletion")
    require(5 + (5-cap)/2 == Q(51, 8) < 7, "B survivor mean")


def check_closures():
    check_support(Q(21, 20))
    # Exact finite adversarial multisets, including both small-count cases.
    vals = (4, 9, 10, 18, 20, 27, 28, 29, 36)  # quarter units
    checked = [0, 0]
    for n in range(1, 9):
        for a in combinations_with_replacement(vals, n):
            total = sum(a)
            if total > 20*n:
                continue
            eligible = [x for x in a if x <= 28]
            require(7*len(eligible) >= 2*n, "eligible fraction")
            # Simulate the limiting angle, q^2 = 9/8, providing an upper
            # envelope on both ordinary child squares on the positive sector.
            for x in set(eligible):
                b = list(a)
                b.remove(x)
                b.extend((Q(9, 2), x+Q(9, 2)))
                require(max(b) <= 36 and sum(b) <= 20*(n+1), "A pre-delete")
                usable = sum(total+9-y <= 20*n for y in b)
                require(27*usable >= n+1, "A surviving fraction")
                checked[0] += 1
            if n > 1:
                for i in range(1, (n+9)//10 + 1):
                    kept = a[:n-i] + a[n-i+1:]
                    require(sum(kept)+9 <= 20*n, "B post-delete budget")
                    cnt = sum(y <= 28 for y in kept)
                    require(56*cnt >= 5*(n-1), "B split fraction")
                    checked[1] += 1
    print("PASS closure support, A cases =", checked[0], "B cases =", checked[1])
    negative("ordinary energy budget", lambda: check_support(Q(11, 10)))


def check_transfer():
    # The angular integral in (6) at an integer exponent s has a beta ratio.
    # Also check the squared product of the actual denominators in (8).
    count = 0
    for d in (40, 41, 64, 91, 128, 256):
        ratio = Q(1)
        for s in range(1, d//4+1):
            ratio *= Q(d+2-2*s, d-1-2*s)
            require(ratio < 4, "angular beta moment")
        for m in (1, 2, 3, 4, 5, 8, 11, 20, d//2, d, 2*d, 5*d):
            ell = min(m//2, d//8)
            height = Q(1)
            denom_sq = Q(1)
            for _ in range(ell):
                denom_sq *= height
                height += Q(1, 2)
            require(height <= Q(d, 4), "angular exponent")
            denom_sq *= height**(2*(m-2*ell))
            for _ in range(ell):
                require(height >= Q(3, 2), "descending exponent")
                denom_sq *= height**3
                height -= Q(1, 2)
            lower = Q(factorial(ell)**2, 4**ell) * (1+Q(ell, 2))**(m-2*ell)
            require(height == 1 and denom_sq >= lower**2, "transfer denominators")
            require(lower >= Q(min(m, d), 128)**m, "sample transfer bound")
            count += 1
    print("PASS angular beta moments and", count, "transfer products")


def check_density():
    # Put u=1/4+r^2. u dnu = dr/pi, so integration of
    # 1/(z+1/2+2r^2) gives 1/(2 sqrt(1+2z)). For the reflected
    # resolvent independently use 2 alpha(alpha+1)=z and mass 1/z.
    for b in (Q(5, 4), Q(3, 2), Q(2), Q(7), Q(19, 3)):
        z = (b*b-1)/2
        alpha = (b-1)/2
        coeff = Q(1)/(2*b)
        require(4*coeff**2*2*(z+Q(1, 2)) == 1, "spectral integral")
        require(2*(alpha*alpha+alpha) == z, "reflected drift")
        require(alpha/z == 1/(1+b) > coeff, "frequency gap")
        if z == Q(3, 2):
            require((coeff, alpha/z) == (Q(1, 4), Q(1, 3)), "fixed frequency")
    print("PASS hard-sphere friction at z=3/2, GMCT 1/4 versus DMFE 1/3")


def check_resummation(shift):
    # Expand the limiting transport recursion itself in mu. For an arbitrary
    # discrete positive measure the continuum formula predicts the same
    # exponential with its own total mass. E here is already a squared length.
    for weights in (((1, Q(1)),), ((1, Q(1, 3)), (7, Q(2, 3))),
                    ((1, Q(3, 11)), (3, Q(1, 5)), (5, Q(1, 7)))):
        mass = sum(w for u, w in weights)

        @lru_cache(None)
        def y(n, e):
            if n == 0:
                return Q(1, e)
            return sum(w*u*y(n-1, e+shift*u) for u, w in weights) / e

        inverse = [Q(1)]
        for n in range(1, 17):
            got = sum(w*u*y(n-1, shift*u) for u, w in weights)
            require(got == (mass/2)**n / factorial(n), "transport coefficient")
            inverse.append(got)
            require(sum(inverse[k]*(-mass/2)**(n-k)/factorial(n-k)
                        for k in range(n+1)) == 0, "reciprocal transport")
    print("PASS 48 exact transport coefficients and reciprocal series")


def check_quench(transverse=True):
    # Pathwise finite sums for (20)-(23). Use impulses before the step
    # and a force-shift perturbation during it, hence J(i,k+1) in MR.
    steps = 13
    dt = Q(1, 20)
    p = [Q((i*i + 2*i) % 9 - 10, 11) for i in range(steps)]
    q = [Q((5*i + 1) % 13 - 7, 6) for i in range(steps)]
    d = {}
    mr = {}
    kappa = [(p[i]+q[i])/2 for i in range(steps)]
    for i in range(steps):
        jac = Q(1)
        for s in range(i, -1, -1):
            if s < i:
                mr[i, s] = q[i]*q[s]*jac
                jac *= 1 - 2*dt*q[s]
            d[i, s] = -(int(transverse)*p[i] + q[i]*jac)
            expanded = -2*kappa[i] + 2*dt*sum(mr[i, k] for k in range(s, i))
            require(d[i, s] == expanded, "quench response with transverse trace")
    for i, j in product(range(steps), range(steps+1)):
        # Assign the diagonal cross term to the later/equal force.
        direct = dt*sum(p[i]*p[v] + 2*d[max(i, v), min(i, v)] for v in range(j))
        r1 = dt*sum(d[v, i] for v in range(i, j))
        source = 2*r1 - 2*kappa[i]*(2*dt*min(i, j))
        # The impulse in cell v is included in step k iff v <= k.
        # The overlap is the number of cells through k, capped by j.
        source += 2*dt*sum(mr[i, k]*(2*dt*min(k+1, j)) for k in range(i))
        source += 2*dt*sum(p[i]*p[v]/2 for v in range(j))
        require(source == direct, "quench covariance summation order")
    print("PASS quench tangent telescoping and", steps*(steps+1),
          "two-time coefficient checks")


def main():
    check_geometry()
    check_closures()
    check_transfer()
    check_smooth()
    check_density()
    check_resummation(2)
    negative("transport coefficient", lambda: check_resummation(1))
    check_quench()
    negative("quench response with transverse trace", lambda: check_quench(False))
    print("PASS all finite checks, 4 negative controls rejected")


if __name__ == "__main__":
    main()
