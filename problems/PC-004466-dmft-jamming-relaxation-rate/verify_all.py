#!/usr/bin/env python3
"""Exact finite checks for PC-4466. The infinite-time arguments are in proof.md.

All test inputs are synthetic. The switching masks test propagator identities
and are not a quadrature rule for actual DMFT sample paths.
"""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial


def require(ok, description):
    if not ok:
        raise ValueError(description)


def must_reject(label, attempt):
    try:
        attempt()
    except ValueError as err:
        print("PASS negative control |", label, "| rejected:", err)
        return
    raise RuntimeError("negative control was accepted: " + label)


def gaussian_moment(k):
    if k % 2:
        return F(0)
    return F(factorial(k), 2**(k // 2) * factorial(k // 2))


def tilt_checks():
    # E[exp(-a Z - a^2/2) (Z+a)^k] by differentiating exp(t^2/2)
    # at t=-a, with its exponential prefactor canceled.
    for a in (F(-5, 3), F(0), F(3, 7), F(2)):
        derivatives = [F(1), -a]
        for j in range(1, 12):
            derivatives.append(-a * derivatives[-1] + j * derivatives[-2])
        for k in range(13):
            answer = sum(comb(k, j) * a**(k-j) * derivatives[j]
                         for j in range(k + 1))
            require(answer == gaussian_moment(k), "tilted moment")
    require(gaussian_moment(8) == 105, "Gaussian Holder constant")
    require(gaussian_moment(2)/2 == F(1, 2), "one-sided projection")
    print("PASS Gaussian tilt | 52 centered moments through degree 12")


def kernel_checks(count, alpha, step, corrupt=False):
    # All binary masks of length count. Their masses are unequal and positive.
    masks = list(product((0, 1), repeat=count))
    masses = [alpha * F(i + 1, len(masks)*(len(masks)+1)//2)
              for i in range(len(masks))]
    require(sum(masses) == alpha and step*(1+alpha) < 1, "Euler input")
    free = (0,) * count
    killed = (1,) * count
    # Each column is an impulse injected just after step j.
    response = {m: {} for m in masks}
    memory = {}
    kappa = []
    for i in range(count):
        for j in range(i):
            memory[i, j] = sum(mass*m[i]*m[j]*response[m][i, j]
                               for m, mass in zip(masks, masses))
        kappa.append(step * sum(memory[i, j] for j in range(i)))
        c = sum(mass*m[i] for m, mass in zip(masks, masses))
        p = F(0)
        for m, mass in zip(masks, masses):
            gi = response[m]
            slope = 1 - step*sum(gi[i, j]*m[j] for j in range(i))
            require((1-step*(1+alpha))**i <= slope <= 1, "gap slope")
            p += mass*m[i]*slope
            gi[i+1, i] = F(1)
            for j in range(i):
                gi[i+1, j] = ((1-step*(kappa[i]+m[i])) * gi[i, j]
                              + step**2 * sum(memory[i, l]*gi[l, j]
                                              for l in range(j+1, i)))
        require(c - p == kappa[i], "row sum")
        g, d = response[free], response[killed]
        for j in range(i):
            b = sum(mass*m[i]*response[m][i, j]
                    for m, mass in zip(masks, masses))
            require(0 <= memory[i, j] <= b <= c, "kernel order")
            if corrupt:
                b = memory[i, j]  # erroneous extra initial indicator
            require((g[i+1, j]-g[i, j])/step == p*g[i, j]-b,
                    "free response derivative")
        for j in range(1, i+1):
            val = ((1-step*kappa[j])*g[i+1, j]
                   + step**2 * sum(g[i+1, l]*memory[l, j]
                                   for l in range(j+1, i+1)))
            require(g[i+1, j-1] == val, "backward free recursion")
        for m, gi in response.items():
            for j in range(i+1):
                val = g[i+1, j] - step*sum(gi[i+1, l]*m[l]*g[l, j]
                                            for l in range(j+1, i+1))
                require(val == gi[i+1, j], "Duhamel relation")
                require(0 < d[i+1, j] <= val <= g[i+1, j] <= 1,
                        "ordered propagators")
                for l in range(j+1, i):
                    # Restart at l. An injection present at l has column l-1.
                    require(gi[i+1, j] >= gi[i+1, l-1]*gi[l, j],
                            "restart comparison")
    return len(masks)*count*(count+1)//2


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def energy_checks():
    # Finite affine Gaussian-coordinate analog at a single time.
    # The input q is nonnegative, qdot is restricted to its active entries.
    # Use rational unit directions and norms to avoid all rounding.
    trials = 0
    for i, scale, shift in product(range(1, 13), (F(2, 3), F(7, 4)),
                                   (F(0), F(2, 5), F(-1, 6))):
        direction = [F(2*i, 1+i*i), F(i*i-1, 1+i*i), F(0)]
        q = [scale*x for x in direction]
        p = sum(q)
        matrix = [[F((a+1)*(b+2)-i, 17) + shift*(b-1) + int(a == b)
                   for b in range(3)] for a in range(3)]

        def adjoint(x):
            return [dot(col, x) for col in zip(*matrix)]

        v = adjoint(q)
        qdot = [-dot(row, v) if q[j] else F(0)
                for j, row in enumerate(matrix)]
        vdot = [a+p*b for a, b in zip(adjoint(qdot), v)]
        norm2 = dot(q, q)
        r = dot(v, v)/norm2
        gdot = [(a+r*b)/scale for a, b in zip(qdot, q)]
        require(dot(q, qdot) == -dot(v, v), "energy dissipation")
        require(dot(v, vdot) == -dot(qdot, qdot)+p*dot(v, v),
                "velocity dissipation")
        rdot = 2*(dot(v, vdot)-r*dot(q, qdot))/norm2
        require(dot(direction, gdot) == 0, "unit direction")
        require(rdot == 2*p*r-2*dot(gdot, gdot), "quotient derivative")
        require(2*dot(q, qdot)/norm2 == -2*r, "energy rate factor")
        trials += 1
    print("PASS dissipation and normalized rate |", trials, "rational tests")


def series_checks():
    # Exponential generating coefficients of exp((1+c)t)d_c(t).
    # Convolution of divided powers adds one to the sum of degrees.
    for c in (F(0), F(1, 5), F(4, 5), F(1), F(13, 5)):
        coeff = [F(1), F(0)]
        for j in range(79):
            coeff.append(c*sum(coeff[l]*coeff[j-l] for l in range(j+1)))
        for j, value in enumerate(coeff):
            k = j//2
            expected = F(0) if j % 2 else c**k * F(comb(2*k, k), k+1)
            require(value == expected, "Catalan response series")
    print("PASS response convolution | 5 contact indices, degrees 0 through 80")


def slow_checks():
    total = 0
    for i in range(1, 21):
        root = F(i, 21)
        c = root**2
        edge = (1-root)**2
        for j in range(21):
            a = c + F(j, 20)*(root-c)
            rate = (1-a)*(1-c/a)
            require(a*a-(1+c-rate)*a+c == 0, "resolvent equation")
            require(0 <= rate <= edge and a*a <= c, "physical branch")
            require((a-c)**2 <= c*rate, "older response test")
            deficit = (1-a)**2-rate
            require(deficit == (1-a)*(c/a-a), "older response deficit")
            require(edge-rate == a*deficit**2/((1-a)**2*(root+a)**2),
                    "edge separation")
            require((1+root)**2/(2*(1-c)**2) == 1/(2*edge),
                    "energy time conversion")
            total += 1
    print("PASS slow contribution and edge identities |", total, "rational tests")


def comparison_checks(sign=1):
    # Test the gap and velocity expansions on a weighted finite space
    # (equal masses here). The matrix is arbitrary, so no Gaussian
    # quadrature or solution of the dynamics enters this test.
    offset = [F(-2), F(-1, 3), F(1, 4)]
    mat = [[F(2*i-3*j+1, 5) for j in range(3)] for i in range(3)]

    def difference(u, v):
        return [x-y for x, y in zip(u, v)]

    def evaluate(f, shift):
        h = [x-shift+v+dot(row, f)+dot(f, f)/2
             for x, v, row in zip(offset, f, mat)]
        q = [max(-x, F(0)) for x in h]
        v = [qi+dot(col, q)+sum(q)*fi
             for qi, col, fi in zip(q, zip(*mat), f)]
        return h, q, v

    total = 0
    f0 = [F(1, 3), F(2, 5), F(4, 9)]
    h0, q0, v0 = evaluate(f0, F(0))
    for i, j, k in product(range(5), range(5), range(-2, 3)):
        f = [F(i, 3), F(j, 5), F(3, 7)]
        delta = F(k, 7)
        h, q, v = evaluate(f, delta)
        df, dh = difference(f, f0), difference(h, h0)
        dv, dq = difference(v, v0), difference(q, q0)
        require(dot(dq, dh) <= -dot(dq, dq), "negative-part inequality")
        rhs = dot(dq, dh)+sign*delta*sum(dq)+(sum(q)+sum(q0))*dot(df, df)/2
        require(dot(df, dv) == rhs, "density comparison identity")
        tangent = [a+dot(row, df)+dot(f0, df)
                   for a, row in zip(df, mat)]
        require(all(x-y+delta == dot(df, df)/2
                    for x, y in zip(dh, tangent)), "terminal gap expansion")
        total += 1
    print("PASS density comparison and terminal gap expansion |", total, "tests")


def main():
    print("PC-4466 | exact finite consistency checks | Python standard library")
    tilt_checks()
    entries = sum(kernel_checks(7, a, h) for a, h in
                  [(F(1, 3), F(1, 4)), (F(2), F(1, 5)), (F(11, 4), F(1, 6))])
    print("PASS switching response, sign, restart, row identities |",
          entries, "propagator entries")
    must_reject("replace B by M", lambda: kernel_checks(4, F(1), F(1, 3), True))
    energy_checks()
    series_checks()
    slow_checks()
    comparison_checks()
    must_reject("reverse log-density shift", lambda: comparison_checks(-1))
    print("All finite checks passed. Continuum estimates and limits require the proof.")


if __name__ == "__main__":
    main()
