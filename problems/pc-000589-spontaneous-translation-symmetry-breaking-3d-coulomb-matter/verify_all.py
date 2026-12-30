"""PC-589. Independent exact algebra checks, not a formal continuum proof.

Python standard library only. No input files, configuration, network or RNG.
The mutation suite changes one formula at a time and requires rejection at
a specified check. Neither optimization flags nor Python asserts are used.
"""
from fractions import Fraction as Q
from itertools import product
from math import factorial


class Rejection(Exception):
    pass


def require(condition, label):
    if not condition:
        raise Rejection(label)


def kernel(change):
    # Units of pi. Integrate two cross sections (s^2-z^2) from r/2 to s.
    # Dictionary index j means s^(3-j) r^j.
    lens = {}
    for z, a in ((0, 1), (2, -1)):
        c = Q(2 * a, z + 1)
        lens[0] = lens.get(0, 0) + c
        lens[z + 1] = -c / 2**(z + 1)
    if change == "wrong cap":
        lens[3] *= 2
    # Integrate against s^-5 from r/2 to infinity. The result is c/r.
    c = sum(v * 2**(1+j) / (1+j) for j, v in lens.items())
    require(c == 1, "overlap normalization")
    # Same integral from 1 to infinity when r <= 2.
    u = {j: v / (j+1) for j, v in lens.items()}
    require(u == {0: Q(4, 3), 1: -Q(1, 2), 3: Q(1, 48)}, "inner potential")
    require(sum(v * 2**j for j, v in u.items()) == Q(1, 2), "join value")
    require(sum(j * v * 2**(j-1) for j, v in u.items() if j) == -Q(1, 4),
            "join derivative")
    # r*(-Laplacian U) in dimension 3.
    p = {j-1: -j * (j+1) * v for j, v in u.items() if j}
    require(p == {0: Q(1), 2: -Q(1, 4)}, "radial Laplacian")
    # Symbolic integration by parts of t^3 int_0^2 p(r) sin(tr) dr.
    # Keys = (frequency basis, degree of t).
    def deriv_at(order, x):
        return sum(v * factorial(j) / factorial(j-order) * x**(j-order)
                   for j, v in p.items() if j >= order)

    coeff = {("1", 2): deriv_at(0, 0), ("c", 2): -deriv_at(0, 2),
             ("s", 1): deriv_at(1, 2), ("c", 0): deriv_at(2, 2),
             ("1", 0): -deriv_at(2, 0)}
    if change == "Fourier sign":
        coeff["s", 1] *= -1
    # Taylor coefficients of numerator, divided by t^4 after cancellations.
    poly = [Q(0)] * 9
    for (kind, degree), a in coeff.items():
        for j in range(len(poly) - degree):
            if (kind == "1" and j == 0 or kind == "s" and j % 2 == 1
                    or kind == "c" and j % 2 == 0):
                poly[degree + j] += a * (-1)**(j//2) * Q(2**j, factorial(j))
    require(poly[:5] == [0, 0, 0, 0, 1], "zero-frequency limit")
    require({k: v for k, v in coeff.items() if v} ==
            {("1", 2): 1, ("s", 1): -1, ("1", 0): Q(1, 2),
             ("c", 0): -Q(1, 2)}, "radial transform")
    # Substitute sin(2t)=2SC and cos(2t)=1-2S^2. The numerator
    # t^2-2tSC+S^2 equals (t-SC)^2+S^4 modulo C^2=1-S^2.
    # Independent differential check of the tail-integral formula.
    # d/dt [numerator / t^4] * t^5 = -4 (sin(t)-t cos(t))^2.
    diff = {}

    def add(k, v):
        diff[k] = diff.get(k, Q(0)) + v

    for (kind, degree), a in coeff.items():
        add((kind, degree), (degree-4)*a)
        if kind == "s":
            add(("c", degree+1), 2*a)
        if kind == "c":
            add(("s", degree+1), -2*a)
    require({k: v for k, v in diff.items() if v} ==
            {("1", 0): -2, ("c", 0): 2, ("s", 1): 4, ("1", 2): -2,
             ("c", 2): -2}, "Fourier tail derivative")
    require(u[0] / 2 == Q(2, 3) and 2 * 2 * u[0] == Q(16, 3),
            "self term and attraction")
    return "lens integral, radial Laplacian, Fourier numerator, tail derivative"


def stability(change):
    penalty = 1 if change == "reduce attraction" else 2
    # Exact polynomial coefficient identity for m,n >= 1.
    # Order n^2, nm, m^2, n, m, 1. RHS (m-n-1)^2 + n-1.
    left = (1, -2, 1, -1+2*penalty, -2, 0)
    sq = (-1, 1, -1)
    a, b, c = sq
    right = (a*a, 2*a*b, b*b, 2*a*c+1, 2*b*c, c*c-1)
    require(left == right, "ball polynomial")
    for n, m in product(range(65), repeat=2):
        lhs = (n-m)**2 - n - m
        rhs = m*(m >= 2) - 2*penalty*n*(m >= 1)
        require(lhs >= rhs, "count inequality")
        if not n and m >= 2:
            require(lhs-rhs == m*(m-2), "nuclear axis")
        if not m:
            require(lhs-rhs == n*(n-1), "electron axis")
    return "all-degree count identity and 4225 count pairs"


def localization(change):
    # A finite cyclic test of independent thinning and the autocorrelation
    # decomposition in (7). Signed positions 0 and 1 include both species.
    prob = tuple(Q(i, 5) for i in (5, 4, 2, 0, 0, 1, 3))
    size = len(prob)
    pos = (0, 1, 3, 4, 6)
    charge = (1, -1, -1, 1, -1)
    ids = range(len(pos))
    pairs = [(i, j) for i in ids for j in ids if i < j]
    norm = sum(prob)
    h = [sum(p * prob[(x+y) % size] for x, p in enumerate(prob)) / norm
         for y in range(size)]

    def term(i, j):
        d = abs(pos[i]-pos[j])
        return Q(charge[i]*charge[j], min(d, size-d))

    localized = Q(0)
    nuclear = Q(0)
    for center in range(size):
        mass = Q(0)
        for keep in product((0, 1), repeat=len(pos)):
            pr = Q(1)
            for x, bit in zip(pos, keep):
                f = prob[(x-center) % size]
                pr *= f if bit else 1-f
            mass += pr
            localized += pr * sum(term(i, j) for i, j in pairs if keep[i] and keep[j])
            nuclear += pr * sum(keep[i] for i in ids if charge[i] < 0)
        require(mass == 1, "thinning law")
    require(nuclear/norm == 3, "chemical normalization")
    total = sum(term(i, j) for i, j in pairs)
    residual = sum(term(i, j)*(h[0]-h[(pos[i]-pos[j]) % size]) for i, j in pairs)
    sign = 1 if change == "add remainder" else -1
    require(localized/norm == total - (1-h[0])*total + sign*residual,
            "sliding remainder")
    # Ground-energy comparisons at mu and mu +/- t for a finite model.
    examples = [(Q(n, 3), Q(n*n-7*n+1, 11)) for n in range(9)]
    vol = Q(11, 4)
    for mu, step in product((Q(-1), Q(0), Q(1, 3)), (Q(1, 7), Q(1, 2))):
        def pressure(x):
            return max(x*m-e for m, e in examples) / vol
        p = pressure(mu)
        up = vol*(pressure(mu+step)-p)/step
        down = vol*(p-pressure(mu-step))/step
        for count, energy in examples:
            loss = energy - mu*count + vol*p
            require(loss >= step*max(0, count-up, down-count), "slope slack")
    return "224 thinnings, signed pair remainder, pressure slacks"


def scales(change):
    # Coefficients of Q^2 and Q in the upper bound on S times shell energy.
    retained = Q(1, 3) if change == "small shell" else Q(3, 4)
    pair = 1/(2*retained)
    require(pair-1 < 0 and -pair <= 0, "neutralization sign")
    require(1/Q(5, 3) + 1/Q(5, 2) == 1 and Q(5, 2) < 3,
            "kinetic absorption")
    boundary = 2*Q(1, 4) + 3*Q(3, 4)
    require(boundary == Q(11, 4) < 3, "boundary layer")
    # Supremum in (5) for the normalized empirical charge.
    powers = [2*3 - k - 2*3 for k in (2, 4)]
    require(max(powers) < -1, "integer radius summability")
    # The normalized field integral in (19) is over a ball growing like R^3.
    gradient_power = -2 if change == "field volume" else -3
    require(gradient_power + 3 <= 0, "field averaging")
    return "shell coefficient -1/3, layer 11/4, charge powers -2,-4, field volume"


def small_probe(change):
    # delta=eps^a and J=eps^-b. Calculate powers from the norm and volume factors.
    a = Q(3, 10)
    b = Q(13, 10)
    moment = Q(5, 3)
    if change == "thick near region":
        a = Q(1, 5)
    if change == "oversized sector":
        b = Q(2)
    if change == "weak moment":
        moment = Q(3, 2)
    dim = 3
    lead = dim-1
    mode_l2 = Q(dim, 2)
    orders = (mode_l2-1+dim, mode_l2+a*(dim-1),
              mode_l2-a+b*(moment-1), dim-a-b/2)
    require(0 < a < 1 and b > 0, "separation")
    for label, power in zip(("near", "annulus", "high sector", "low sector"), orders):
        require(power > lead, label)
    require(min(orders)-lead == Q(1, 20), "strict margin")
    return "probe orders " + ", ".join(map(str, orders)) + " vs 2, margin 1/20"


def act(state, operators):
    """Apply +i (create) or -i (annihilate), listed leftmost first, 1-based."""
    sign = 1
    for op in reversed(operators):
        bit = 1 << (abs(op)-1)
        if bool(state & bit) == (op > 0):
            return None, 0
        if bin(state & (bit-1)).count("1") % 2:
            sign = -sign
        state ^= bit
    return state, sign


def fermions(change):
    # All matrix units B_ij, all basis vectors of a 6-mode exterior algebra.
    # Distinct rational site distances and a nonzero soft self value.
    modes = tuple(range(1, 7))
    sites = tuple(range(1, 10))
    states = range(1 << len(modes))
    nuclei = (7, 8)
    moved = (7, 9)
    x = {i: i*i + i for i in sites}
    w = {(i, j): Q(1, 2+abs(x[i]-x[j])) for i in sites for j in sites}
    occ = {n: tuple(i for i in modes if n & (1 << (i-1))) for n in states}

    def energy(n, nuc):
        charges = [(i, 1) for i in occ[n]] + [(i, -1) for i in nuc]
        return sum(a*b*w[i, j] for k, (i, a) in enumerate(charges)
                   for j, b in charges[:k])

    def potential(n, i):
        return sum(w[i, j] for j in occ[n]) - sum(w[i, j] for j in nuclei)

    ee = {n: energy(n, ()) for n in states}
    total = {n: energy(n, nuclei) for n in states}
    possible = 0
    for n in states:
        delta = ((8, 1), (9, -1))
        linear = sum(a*potential(n, i) for i, a in delta)
        quad = sum(a*b*w[i, j] for i, a in delta for j, b in delta)
        half = Q(1) if change == "double move" else Q(1, 2)
        require(energy(n, moved) - total[n] == linear + half*quad, "move energy")
        for j in modes:
            rem, sg = act(n, (-j,))
            removed = sum(act(n, (-j, -k))[1]**2 for k in modes)
            require(removed == (len(occ[n])-1)*sg**2, "sector contraction")
            if sg:
                for u in sites:
                    correction = 0 if change == "keep self field" else w[u, j]
                    require(potential(rem, u) == potential(n, u)-correction,
                            "field pull-through")
            for i in modes:
                out, s = act(n, (i, -j))
                # Test both orders of the CAR including forbidden occupations.
                other, sp = act(n, (-j, i))
                require(s+sp == int(i == j) and (not s or not sp or other == out),
                        "CAR")
                rhs = Q(0)
                for k in modes:
                    target, weight = act(n, (k, i, -j, -k))
                    require(weight == 0 or target == out, "spectator target")
                    kernel = w[i, k] - w[j, k]
                    if change == "omit outgoing term":
                        kernel = w[i, k]
                    rhs += weight*kernel
                direct = s*(ee[out]-ee[n]) if s else 0
                require(direct == rhs, "pair commutator")
                if not s:
                    continue
                possible += 1
                # Discrete fundamental theorem on the path of sites from 1.
                def segment(k):
                    return sum(potential(rem, u+1)-potential(rem, u)
                               for u in range(1, k))
                val = segment(i)-segment(j)
                if change == "reverse field":
                    val = -val
                require(total[out]-total[n] == val, "signed spectator difference")
    return ("2304 Fock columns, %d allowed replacements, 64 nuclear moves"
            % possible)


SUITES = (kernel, stability, localization, scales, small_probe, fermions)
CONTROLS = (
    (kernel, "wrong cap", "overlap normalization"),
    (kernel, "Fourier sign", "zero-frequency limit"),
    (stability, "reduce attraction", "ball polynomial"),
    (localization, "add remainder", "sliding remainder"),
    (scales, "small shell", "neutralization sign"),
    (scales, "field volume", "field averaging"),
    (small_probe, "thick near region", "annulus"),
    (small_probe, "oversized sector", "low sector"),
    (small_probe, "weak moment", "high sector"),
    (fermions, "double move", "move energy"),
    (fermions, "keep self field", "field pull-through"),
    (fermions, "omit outgoing term", "pair commutator"),
    (fermions, "reverse field", "signed spectator difference"),
)


def main():
    print("PC-589 | exact algebra and finite-model checks")
    for suite in SUITES:
        print("PASS", suite(None))
    for suite, change, expected in CONTROLS:
        try:
            suite(change)
        except Rejection as error:
            if str(error) != expected:
                raise
            print("REJECT", change, "|", expected)
        else:
            raise RuntimeError("mutation survived: " + change)
    print("PASS %d suites, %d mutations rejected at intended checks" %
          (len(SUITES), len(CONTROLS)))
    print("Analytic limit arguments require mathematical review.")


if __name__ == "__main__":
    main()

