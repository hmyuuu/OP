"""Exact arithmetic checks accompanying PC-012133.

No file access, random inputs, network, or third-party packages.
These are algebra checks, not a proof assistant for analysis.
"""
from fractions import Fraction as F
from itertools import product
from math import factorial


class Failure(Exception):
    pass


def check(condition, label):
    if not condition:
        raise Failure(label)


def normalize(kinetic=F(1, 2), spins=2):
    # Hartree y=2x, magnetic potential scales like momentum.
    dilation = F(2)
    energy = dilation
    check(kinetic * dilation**2 == energy, "kinetic scaling")
    check(dilation**4 / dilation**3 == energy, "field energy scaling")
    check(energy * spins * F(1, 8) / 2 == F(1, 4), "Scott normalization")
    # Integral of the signed phase space symbol at v=1, times pi^2.
    coeff = spins * F(4, 8) * (F(1, 5) - F(1, 3))
    check(coeff == -F(2, 15), "signed Weyl coefficient")
    # Independent hydrogen check at mu=1/(4 n^2).
    # Weyl radial beta integral B(1/2,7/2)/pi from the half-integer formula.
    beta_over_pi = F(factorial(6), 4**3 * factorial(3)**2)
    for n in (1, 2, 3, 5, 8, 23, 101):
        mu = F(1, 4*n*n)
        trace = sum(spins*k*k*(mu - F(1, 4*k*k)) for k in range(1, n+1))
        weyl = coeff * 4 * (2*n) * beta_over_pi
        check(trace - weyl == F(1, 4) + F(1, 12*n), "hydrogen sum")
    return "Hartree scaling, spin, signed Weyl integral, 7 hydrogen sums"


def response(square=1, cross=2, delta_sign=-1):
    # Per unit 4*pi, moments of the ball and coarea moments on its boundary.
    # For an isotropic second moment only diagonal entries remain.
    for rad in (F(1, 3), F(1), F(11, 5)):
        ball = rad**3 / 3
        boundary_diag = rad**2 * rad**2 / (2 * rad) / 3
        for i, j in product(range(3), repeat=2):
            ij = int(i == j)
            check(2 * boundary_diag * ij == ij * ball, "coarea moment")
            # The spin trace is common, curl Pauli matrix is traceless.
            current = ij * (2*square*ball + delta_sign*cross**2*boundary_diag)
            check(current == 0, "current cancellation")
    # Hamiltonian flow, d/dt (x dot xi), p^2=1/r at zero.
    for r in (F(1, 5), F(2), F(91)):
        check(2/r - r/r**2 == 1/r > 0, "zero energy nonreturn")
    return "27 tensor coefficients and zero-energy virial sign"


def scales(resolvent_weight=F(1, 4), high_power=F(4, 5)):
    # Entries are powers of the dilation r. h=r^-1/2 and d=rD.
    h = F(-1, 2)
    resolvent = 2*(F(1, 2)+resolvent_weight) - 1
    check(resolvent == -h, "threshold resolvent exponent")
    # h^-2 rows at width h times e/h give h^-3 e.
    check(-2*h + resolvent == -3*h, "small-window row bound")
    check(2*(1+F(1, 2))-3 == 0, "gradient invariance")
    powers = (
        (-F(3, 2), F(1, 2), 1, F(1, 4), 0),
        (-F(3, 5), high_power, 1, F(1, 10), F(3, 5)),
        (-3, 0, 2, F(1, 2), 0),
        (-F(6, 5), F(3, 5), 2, F(1, 5), F(6, 5)),
    )
    for hp, dp, bp, rp, surplus in powers:
        # h^hp b^bp d^dp divided by r, then set D=b^2 sqrt(r).
        check(hp*h + dp - 1 == rp, "patch unscaling")
        check(rp + dp/2 == F(1, 2), "matching radius exponent")
        check(bp + 2*dp - 2 == surplus, "field surplus exponent")
    check(-1 - h == h, "sharp tail power")
    check(-1 - 2*h == 0, "field cost after dilation")
    check(4*h - 3*h == h, "inner IMS power")
    # At r=R physical B=b^2 sqrt(R) and scaled t=b/h.
    check(1 + F(1, 2) == -3*h, "response scale")
    return "Besov weights and all four terms of (7) through (11)"


def dyadic(small_gain=1):
    # e=2^-k, h=2^-m, epsilon=2^-j. Include the exact infinite tail.
    # Sum e/h for k>=m, and h/e for k<m after min(u^2,v^2)<=uv.
    for m in (0, 1, 4, 9, 25):
        h = F(1, 2**m)
        start = m + 12
        low = sum((F(1, 2**k)/h)**small_gain for k in range(m, start))
        low += 2*F(1, 2**start)/h
        check(low == 2, "low spectral bands")
        upper = sum(h*2**k for k in range(m))
        check(upper == 1-h, "commutator bands")
        for j in (1, 2, 4, 13, 31):
            eps = F(1, 2**j)
            total = F(0)
            for k in range(m+j+1):
                e = F(1, 2**k)
                total += min(e, eps*h)/e * min(1, e/h)
            total += eps  # k>m+j
            check(total == eps*(j+3-h), "omitted susceptibility bands")
            # Dyadic e from t^2 h up, t^2=2^-j, for (17).
            norm = sum(min(F(1), F(1, 2**k)/h)*2**k for k in range(m+j+1))
            check(norm*h == j+2-h, "diagonal local norm")
    return "25 dyadic sums with closed tails, including (17) and (19)"


def transpose(a):
    return [list(col) for col in zip(*a)]


def mul(a, b):
    check(len(a[0]) == len(b), "matrix dimensions")
    return [[sum(x*y for x, y in zip(r, c)) for c in zip(*b)] for r in a]


def add(a, b):
    return [[x+y for x, y in zip(r, s)] for r, s in zip(a, b)]


def scale(c, a):
    return [[c*x for x in r] for r in a]


def unit(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]


def inverse2(a):
    (x, y), (z, w) = a
    return scale(F(1)/(x*w-y*z), [[w, -y], [-z, x]])


def block_diag_energy(mat, energies):
    return sum(x*mat[i][i] for i, x in enumerate(energies))


def graphs(gap_sign=-1, projector_sign=-1, linear_factor=2, metric=1):
    # Graph over two occupied into three empty states. No eigensolver.
    # Each input uses distinct gaps and nonorthogonal columns.
    occupied = (F(-7, 3), F(-1, 5))
    empty = (F(1, 9), F(3, 2), F(8, 5))
    energies = occupied + empty
    for seed in (1, 3, 7):
        ell = [[F((-1)**(i+j)*(seed+i+2*j), 1+seed+i+3*j)
                for j in range(2)] for i in range(3)]
        k = [[ell[i][j]/(empty[i]+gap_sign*occupied[j])
              for j in range(2)] for i in range(3)]
        gap = [[empty[i]-occupied[j] for j in range(2)] for i in range(3)]
        check(all(gap[i][j]*k[i][j] == ell[i][j]
                  for i, j in product(range(3), range(2))), "Sylvester gap")
        def en(a):
            return sum(gap[i][j]*a[i][j]**2
                       for i, j in product(range(3), range(2)))
        x = en(k)
        hs2 = sum(y*y for row in k for y in row)
        for u in (F(1, 128), F(1, 12), F(2, 3)):
            m = inverse2(add(unit(2), scale(metric*u*u, mul(transpose(k), k))))
            frame = unit(2) + scale(projector_sign*u, k)
            g = mul(mul(frame, m), transpose(frame))
            check(g == transpose(g) and mul(g, g) == g, "graph projection")
            p = [[F(i == j and i < 2) for j in range(5)] for i in range(5)]
            q = add(g, scale(-1, p))
            d = block_diag_energy(q, energies)
            check(d == block_diag_energy(mul(q, q), tuple(map(abs, energies))),
                  "defect energy")
            lower = [r[:2] for r in g[2:]]
            check(en(lower) <= d <= u*u*x, "graph cost bounds")
            pair = sum(ell[i][j]*lower[i][j]
                       for i, j in product(range(3), range(2)))
            check(2*u*pair == -2*d, "graph sign")
            error = linear_factor*u*pair + 2*u*u*x
            check(0 <= error <= 2*u**4*hs2*x, "graph linear error")
            delta = add(mul(k, m), scale(-1, k))
            check(en(delta) <= (u*u*hs2)**2*x, "weighted graph remainder")
            # q contraction across both sides using a nonprojector test as well.
            for v in (F(1, 7), F(2, 3), F(1)):
                mixed = add(scale(v, g), scale(1-v, p))
                z = add(mixed, scale(-1, p))
                e = block_diag_energy(z, energies)
                check(block_diag_energy(mul(z, z), tuple(map(abs, energies))) <= e,
                      "contraction inequality")
                check(e + 2*u*v*pair >= -u*u*x, "response lower square")
    return "9 graph projections, 27 contractions, weighted gap inequalities"



def localization(cutoff_sign=1, tail_power=2):
    # Values of cos and sin and their derivatives at a transition.
    # Check the pointwise Pauli IMS form: the mixed terms vanish for any u, Du.
    for num in range(1, 10):
        v = F(num, 10)
        c, s = (1-v*v)/(1+v*v), 2*v/(1+v*v)
        angle = F(num+3, 7)
        dc, ds = -s*angle, cutoff_sign*c*angle
        check(c*c+s*s == 1 and c*dc+s*ds == 0, "partition current")
        for z, dz in ((F(2), F(-1)), (F(-1, 7), F(5, 8))):
            lhs = (dc*z+c*dz)**2 + (ds*z+s*dz)**2
            check(lhs == dz**2+angle**2*z**2, "IMS sign and square")
        for r in (2, 4, 16, 128):
            mass = c*c*F(1, (r//2)**tail_power)+s*s*F(1, r**tail_power)
            check(F(1, r*r) <= mass <= F(4, r*r), "IMS allocation")
    # Summing two successive square-root scales costs <4 times the initial term.
    check(F(1, 2) < F(3, 4)**2, "geometric square-root sum")
    # Abstract completion, diagonal occupations do not require projections.
    for v, w in product((F(0), F(1, 4), F(1)), repeat=2):
        check(0 <= c*c*v+s*s*w <= 1, "completion positivity")
    return "9 rational transitions, 18 IMS identities, 36 allocations"


def endpoint(cost_sign=1):
    # Affine cost in inverse coupling. The rising slope of the cost accounts
    # for the upper bound on the dyadic increment.
    for k, b in product((F(1, 8), F(1, 19), F(1, 257)),
                        (F(0), F(1, 17), F(1, 211))):
        change = cost_sign*(b*b/k - b*b/(2*k))
        check(change == b*b/(2*k), "field comparison sign")
        # A nonnegative loss eps*b can lower by at most eps^2*k/4.
        eps = F(3, 23)
        check(b*b/k-eps*b+eps**2*k/4 == (b-eps*k/2)**2/k,
              "field square completion")
        for j in (1, 8, 40):
            check(sum(k/2**l for l in range(1, j+1))+k/2**j == k,
                  "endpoint telescoping")
    return "9 inverse-cost differences and 27 telescoping sums"


def main():
    print("PC-012133 | Partial Result | deterministic exact arithmetic")
    for test in (normalize, response, scales, dyadic, graphs, localization, endpoint):
        print("PASS", test())
    # Require rejection by the named test, not merely an exception somewhere.
    mutations = (
        (normalize, {"kinetic": F(1)}, "kinetic scaling"),
        (normalize, {"spins": 1}, "Scott normalization"),
        (response, {"square": 0}, "current cancellation"),
        (response, {"delta_sign": 1}, "current cancellation"),
        (scales, {"resolvent_weight": F(1, 2)}, "threshold resolvent exponent"),
        (scales, {"high_power": F(3, 5)}, "patch unscaling"),
        (dyadic, {"small_gain": 0}, "low spectral bands"),
        (graphs, {"gap_sign": 1}, "Sylvester gap"),
        (graphs, {"projector_sign": 1}, "graph sign"),
        (graphs, {"metric": 0}, "graph projection"),
        (graphs, {"linear_factor": 1}, "graph linear error"),
        (localization, {"cutoff_sign": -1}, "partition current"),
        (localization, {"tail_power": 1}, "IMS allocation"),
        (endpoint, {"cost_sign": -1}, "field comparison sign"),
    )
    for test, changes, target in mutations:
        try:
            test(**changes)
        except Failure as exc:
            check(str(exc) == target, "wrong mutation detector")
            key, value = next(iter(changes.items()))
            print("REJECTED", f"{key}={value}", "|", target)
        else:
            raise Failure("surviving mutation")
    print(f"PASS | {len(mutations)} of {len(mutations)} negative controls rejected")
    print("Scope: algebra and finite models only. Analytic proof requires expert review.")


if __name__ == "__main__":
    main()
