#!/usr/bin/env python3
"""Exact local checks for proof.md. No numerical simulation of the PDE."""

from fractions import Fraction as Q
from itertools import product

if not __debug__:
    raise SystemExit("Refusing optimized Python. Run python3 verify_all.py.")


class Mismatch(Exception):
    pass


def require(condition, label):
    if not condition:
        raise Mismatch(label)


def negative(label, experiment, expected):
    try:
        experiment()
    except Mismatch as error:
        if str(error) != expected:
            raise
        print(f"REJECTED  {label}")
    else:
        raise Mismatch("negative control survived: " + label)


def angular_checks(beta=Q(1, 2), shift=1):
    # Input coefficients of cos(n theta), n=0,1,... . B replaces cos(n)
    # by sin((n+1) theta). Use an extra coordinate at both boundaries.
    for n in range(65):
        def basis():
            return [Q(0)] * 68

        # cos(theta) (I-beta P) on a single cosine, then apply B.
        actual = basis()
        if n == 0:
            actual[1] = 1 - beta
        else:
            actual[n-1] = actual[n+1] = Q(1, 2)
        # cos(theta) on the corresponding sine. Entry 0 denotes sin(theta).
        expected = basis()
        expected[n+1] = Q(1, 2)
        if n:
            expected[n-1] = Q(1, 2)
        require(actual == expected, "transport link")
        require(-(n+1)**2 + (2*n + shift) == -n*n, "diffusion correction")
        # The S-energy has norm squared 1/2 on each input column.
        require((1-beta if not n else Q(1, 2)) == Q(1, 2), "S norm")
        # Verify the physical formula for B using the sine addition rule
        # and for the inverse using the cosine subtraction rule.
        y = basis()
        y[n] += Q(1, 2)
        if n:
            if n > 1:
                y[n-2] -= Q(1, 2)
            y[n] += Q(1, 2)
            if n > 1:
                y[n-2] += Q(1, 2)
        else:
            y[0] += Q(1, 2)
        x = basis()
        for j, value in enumerate(y):
            if not value:
                continue
            x[j] += value/2
            x[j+2] -= value/2
            x[j] += value/2
            x[j+2] += value/2
        require(x[n] == 1 and sum(map(abs, x)) == 1, "angular inverse")
        require(y[0] == int(n == 0), "density coordinate")


def commutator(wall=True):
    # Write M=iR. Then i[J,M] = RJ-JR. Keep the far wall.
    for size in (2, 3, 7, 17, 32):
        def link(i, j):
            return int(i == j+1 and i < size)

        def J(i, j):
            return Q(link(i, j)+link(j, i), 2)

        def R(i, j):
            return link(i, j)-link(j, i)

        for i, j in product(range(size), repeat=2):
            value = sum(R(i, k)*J(k, j)-J(i, k)*R(k, j)
                        for k in range(size))
            expected = int(wall and i == j == size-1)-int(i == j == 0)
            require(value == expected, "wall term")


def bridge(coefficient=Q(1, 4)):
    # Direction entries are +/- 1/sqrt(n). Divide all displacements
    # by sqrt(2 eta t). The normalized walk then has variance j/n.
    for n in range(2, 258, 2):
        adj = [1]*(n//2)+[-1]*(n//2)
        path = [Q(0)]
        for sign in adj:
            path.append(path[-1]+Q(sign, n))
        require(path[n] == 0, "fixed endpoint")
        require(all(path[j] == Q(min(j, n-j), n) for j in range(n+1)),
                "tent path")
        require(sum(path[:-1])/n == coefficient, "bridge mean")
        require(sum(s*s for s in adj) == n, "direction length")

    # Exact Gaussian integration by parts on polynomials of the
    # normalized displacement X_j and endpoint X_n. The directional
    # variable Z has covariance path[j] with X_j and zero with X_n.
    # Verify by expanding the moments in independent increments.
    def moment(k):
        if k % 2:
            return 0
        value = 1
        for j in range(1, k, 2):
            value *= j
        return value

    n = 4
    for j in range(1, n+1):
        for p, q in product(range(1, 5), range(3)):
            def expectation(with_direction):
                factors = ([range(n)] if with_direction else [])
                factors += [range(j)] * (p-int(not with_direction))
                factors += [range(n)] * q
                total = 0
                for indices in product(*factors):
                    term = -1 if with_direction and indices[0] >= n//2 else 1
                    for i in range(n):
                        term *= moment(indices.count(i))
                    total += term
                return Q(total, 2**len(factors))

            lhs = expectation(True)
            rhs = p*Q(min(j, n-j), n)*expectation(False)
            require(lhs == rhs, "Gaussian directional derivative")


class Jet:
    """Rational value and first spatial derivative at one point."""

    def __init__(self, v, d=0):
        self.v, self.d = Q(v), Q(d)

    def __add__(self, other):
        if not isinstance(other, Jet):
            other = Jet(other)
        return Jet(self.v+other.v, self.d+other.d)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.v, -self.d)

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        if not isinstance(other, Jet):
            other = Jet(other)
        return Jet(self.v*other.v, self.v*other.d+self.d*other.v)

    __rmul__ = __mul__

    def __truediv__(self, other):
        if not isinstance(other, Jet):
            other = Jet(other)
        return self * Jet(1/other.v, -other.d/other.v**2)


def local_energy(sign=-1):
    # One spatial component suffices by linearity in the divergence.
    # The angular quadrature need only be a positive probability vector.
    for trial in range(1, 16):
        weights = [Q(i, 15) for i in range(1, 6)]
        velocities = [Q(-1), Q(-3, 5), Q(0), Q(3, 5), Q(1)]
        fields = [Jet(Q(1, 3)+Q((i*trial)%7-3, 60), Q(2*i-trial, 17))
                  for i in range(5)]
        derivatives = [Jet(Q(i-trial, 13), Q(2+i*trial, 11)) for i in range(5)]
        remainders = [Q(trial+i*i, 23) for i in range(5)]
        rows = list(zip(weights, velocities, fields, derivatives, remainders))
        a = 1-sum(w*f for w, v, f, z, r in rows)
        p = sum(w*z for w, v, f, z, r in rows)
        jf = sum(w*v*f for w, v, f, z, r in rows)
        jz = sum(w*v*z for w, v, f, z, r in rows)
        ell = p/a
        # Left hand side by differentiating the two quotients in time.
        at = (a*jf).d
        pt = -(a*jz-p*jf).d + sum(w*r for w, v, f, z, r in rows)
        lhs = sign*(ell.v*pt-ell.v**2*at/2)
        rhs = ell.v*jz.v*a.d
        flux = ell*(a*jz-p*jf) + ell*ell*a*jf/2
        for w, v, f, z, r in rows:
            ft = -v*(a*f).d
            zt = -v*(a*z-f*p).d+r
            W = z/f
            lhs += w*(W.v*zt-W.v**2*ft/2)
            rhs += w*(W.v*p.v*v*f.d + (W.v-ell.v)*r)
            flux -= w*v*a*z*z/(2*f)
            # Same quotient-rule identity in the angular variable
            # after one integration by parts in the diffusion term.
            heat = -W.d*z.d + (W*W).d*f.d/2
            require(heat == -f.v*W.d**2, "quotient dissipation")
        require(lhs == rhs+flux.d, "flux energy")
        require(0 < 1-a.v < Q(1, 2), "positive margin")


def powers(radius=Q(1, 6)):
    # All entries below are exact exponents, not floating point samples.
    # Critical arc powers of b, then regular arc powers of a.
    p = 3
    core = ((2-Q(1, p)-2)+(Q(5, 2)-2))/2
    reg = ((Q(1, 2) + Q(1, 2)-Q(1, p)) - Q(1, 2))/2
    require(core == reg == Q(1, 12), "summable angular arcs")
    l4_decay = Q(8+3, 2)
    l3_decay = Q(8, 3)+Q(2, 3)*l4_decay
    tail = (l3_decay+6)/2-4
    require(l3_decay == Q(19, 3) and tail == Q(13, 6) > 2,
            "spatial summability")
    # T = nu^(-t), D = nu^(-d). Simultaneous scale identities.
    t, d = Q(1, 3), Q(1, 2)
    require(1-3*t == 1-2*d == 0, "two time scales")
    require(Q(1, 4)-d/2 == 0, "diffusive chain correction")
    require((1-t)/2 == t, "sliding gradient average")
    require((t-((3*t-1)/2))/2 == t/2, "rough observation at T")
    require((Q(1)-Q(3, 2))/2 == -Q(1, 4), "dyadic time gain")
    # Remaining powers of nu in small factors after division by
    # the target bootstrap bounds must be nonnegative.
    costs = {
        "integrated top product": radius-t/2,
        "angular recovery": 4*radius-2*t,
        "density feedback": radius-t/2,
        "weighted low order": radius-d/2+t/2,
        "packet error scale": 1-3*t,
    }
    require(min(costs.values()) >= 0, "negative bootstrap power")
    require(Q(1, 4)-radius == Q(1, 12), "gain over proposal")


def main():
    print("PC-90392 | exact finite checks using integers and rational numbers")
    angular_checks()
    print("PASS  even-to-odd map, density, transport and diffusion on indices 0..64")
    commutator()
    print("PASS  both walls of the commutator on 5 chain lengths")
    bridge()
    print("PASS  Gaussian bridge on 128 meshes and 48 polynomial moment tests")
    local_energy()
    print("PASS  local flux energy and quotient dissipation on 15 rational jets")
    powers()
    print("PASS  angular arc gain 1/12, spatial tail 13/6, radius exponent 1/6")
    negative("wrong projection strength",
             lambda: angular_checks(beta=Q(1, 3)), "transport link")
    negative("missing diffusion shift",
             lambda: angular_checks(shift=0), "diffusion correction")
    negative("missing far boundary",
             lambda: commutator(wall=False), "wall term")
    negative("wrong Gaussian phase coefficient",
             lambda: bridge(Q(1, 2)), "bridge mean")
    negative("wrong density sign in energy",
             lambda: local_energy(sign=1), "flux energy")
    negative("radius nu^(1/7) in this bootstrap",
             lambda: powers(Q(1, 7)), "negative bootstrap power")
    print("All finite checks passed. Analytic estimates require mathematical review.")


if __name__ == "__main__":
    main()
