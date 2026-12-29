#!/usr/bin/env python3
"""Standalone exact checker of the finite certificates in PC-12906.

Only the standard library. No file reads, floats, networking or random sampling.
A selected mutation must exit nonzero. The default run demands all rejections.
This does not verify external theorems, limit arguments, or Gaussianity of modes.
"""
import sys
from fractions import Fraction as Q
from math import comb, factorial


class Failure(Exception):
    pass


def require(ok, label):
    if not ok:
        raise Failure(label)


def mul(p, q):
    out = [Q(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i + j] += x*y
    return tuple(out)


def val(p, x):
    y = Q(0)
    for c in reversed(p):
        y = x*y + c
    return y


def derive(p):
    return tuple(i*c for i, c in enumerate(p) if i)


def add(p, q):
    return tuple((p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0)
                 for i in range(max(len(p), len(q))))


def geometry(bad):
    # All expressed in units of r. Cuboid diameter d >= side.
    side = 256 if bad != "wall" else 200
    require(side > 2*(100 + 6), "cuboid covers lifted target")
    # 4R >= 2d, and center separation <= d/2 + 100.
    require(Q(3, 2)*side >= 100 + 4, "denominator contains anchor neighborhood")
    require(10*10 > 5*5 + 1 and 6*6 > 5*5 + 1 and 8*10 < 100,
            "lifted interior and product inclusions")
    require(2 + 1 < 4 and 1 + 1 < 4, "point and mass submean balls")
    require(1 + Q(1, 8) < Q(5, 4) and 2*Q(5, 4) < 3, "small ball doubling")
    # For R >= 2B+4+T, R-B >= T and R-B >= R/2.
    R = (4, 2, 1)  # coefficients in the basis (1, B, T)
    for deduction in ((0, -1, -1), (0, -2, 0)):
        require(min(add(R, deduction)) >= 0, "far part")
    # §8: actual radius needed for the final doubling R -> 2R.
    big = 64
    disk = 8
    require(2*big*disk + disk**2 < big**2 and 1+big < 128,
            "complex Poisson extension")
    require(2 < 4 < 5 < 7 < disk and 2*5 < 4**2, "Blaschke estimates")
    cover = 1025 if bad != "lift" else 1023
    radii = [2]
    while radii[-1] < 256:
        radii.append(2*radii[-1])
    require(radii[-1] == 256 and all(4*r <= 512 and 8*r < cover
                                    for r in radii[:-1]), "Wang dilation")


def scales(bad):
    # Recover the powers from the two simultaneous balances, independently
    # of the substitution h=x^12. δ=(h/δ)^(1/2); L^(-2)=h^(1/2).
    delta = Q(1, 3)
    L = Q(-1, 4)
    r = delta - L
    a = r/2
    threshold = 2*delta - L
    require(tuple(12*i for i in (delta, L, r, threshold)) == (4, -3, 7, 11),
            "band exponents")
    require(delta+r == L+2*r == threshold, "Taylor terms balance")
    require(1-L == Q(5, 4) and -2*L > delta and r > a > 0, "log absorption")
    # A sufficient rational small-h condition for both uses of LMNN.
    # h=x^12, x<=1/4 gives a=x^(7/2)<=1/128.
    a0 = Q(1, 128)
    require(a0*a0 == Q(1, 4)**7 and 40*a0 < Q(5, 4) and 40*a0 <= 2,
            "scale nesting")
    # Formal affine polynomials in n, no evaluation at sample dimensions.
    doubled = (8 if bad != "doubling" else 7, 1)
    loss = add(doubled, (0, -1))
    require(loss == (8, 0) and Q(loss[0], 2)*a == 2*r, "submean exponent")
    require(Q(5, 4)/2 == Q(5, 8), "dyadic stop")
    # Sum at g=2^j delta by geometric recurrences.
    c1 = 2/(1-Q(1, 2))
    c2 = 1/(1-Q(1, 4))
    require((c1, c2) == (4, Q(4, 3) if bad != "dyadic" else Q(3, 2)),
            "dyadic coefficients")
    require((1-delta)/2 == delta and (delta-1)/2 == -delta, "root and AM-GM")
    # All h-only penalties have exponent >= 1/3 after log absorption.
    # e and 1/k are free nonnegative parameters, so test separately.
    for p, logarithm in [(1, True), (-2*L, True), (threshold-r, False),
                         ((1-delta)/2, False), (1+delta-1, False)]:
        require(p > delta if logarithm else p >= delta, "decay exponent")
    for p, logarithm in [(0, True), (-r, False), (-1, False)]:
        require(p > -1 if logarithm else p >= -1, "error coefficient")
    # Dual identity for all beta, then a primal witness with matching value.
    # beta/3 and 1-beta as polynomials of degree one in beta.
    p, q = (0, delta), (1, -1)
    dual = add(mul((Q(3, 4),), p), mul((Q(1, 4),), q))
    require(dual == (Q(1, 4), 0), "dual power bound")
    beta = Q(3, 4) if bad != "balance" else Q(2, 3)
    require(val(p, beta) == val(q, beta) == dual[0] <= 2*beta, "power balance")


def band(bad):
    # Integrate the derivative of the two affine clipping pieces exactly.
    # On the active strip, numerator of div calculation multiplied by h G^2:
    # G (grad f dot normal) - f (grad G dot normal).
    jump = 1 - (-1) if bad != "jump" else 1
    require(val((0, 1), 1)-val((0, 1), -1) == jump, "sign jump")
    require(Q(1, jump)*2 == 1, "unit mass of symmetric averaging")
    cutoff = (-1, 1)
    require((val(cutoff, 1), val(cutoff, 2), derive(cutoff)) == (0, 1, (1,)),
            "cutoff endpoints")
    # quotient logarithmic derivative: numerator z(t)=f+tG, denominator G+tD.
    # Derive coefficients of the first-order term for formal G,f,D by the
    # product rule. Polynomial keys are exponents of (G, f, D).
    linear = {(2, 0, 0): 1, (0, 1, 1): -1 if bad != "quotient" else 1}
    # (f/G + t*linear/G^2)*(G+tD) = f+tG mod t^2.
    linear[(0, 1, 1)] += 1
    require({k: v for k, v in linear.items() if v} == {(2, 0, 0): 1},
            "quotient derivative")



def sign_certificate(bad):
    # A power pair (a,b) stands for h^a tau^b. Check the packing and
    # angular-loss exponents separately, including all shell indices.
    L = (Q(-1, 3), Q(1, 3))
    tau = (0, 1)
    first = add(tau, mul((-2,), L))
    second = add(L, (1, 0))
    require(first == second == (Q(2, 3), Q(1, 3)), "sign cutoff balance")
    # G <= 2^j h L, r_j = 2^-j h, so the linear term has zero j-exponent.
    theta_power = -2 if bad != "angle" else -1
    exponent = 1 + theta_power
    require(1 + (-1) == 0 and exponent < 0, "summable angular loss")
    step = Q(2)**exponent
    require(1/(1-step) == 2, "angular geometric sum")
    # In q and (1+|log q|) powers, tau is bounded by a constant times H'.
    h = (Q(3, 5), Q(-1, 5) if bad != "log" else Q(1, 5))
    error = add(mul((first[0],), h), (0, first[1]))
    data = add((1, 0), mul((-1,), h))
    require(error == data == (Q(2, 5), Q(1, 5)), "sign logarithm balance")
    require(h[0] > 0 and 2*h[0] > data[0], "cosine remainder")
    # Marginal beta integrals: a_s = Γ(s/2)/(sqrt(pi)Γ((s+1)/2)).
    # Independent route computes a_s from its base cases and recurrence
    # a_(s+2) = a_s*s/(s+1). Compare products including formal pi powers.
    angular = {1: (Q(1), 0), 2: (Q(2), -1)}
    for s in range(1, 129):
        if s > 2:
            v, p = angular[s-2]
            angular[s] = (v*Q(s-2, s-1), p)
        m = s//2
        half = Q(factorial(2*m), 4**m * factorial(m))
        coeff, power = angular[s]
        if s % 2:
            rho, t = factorial(m)/half, -1
        else:
            rho, t = half/factorial(m-1), 0
        require((coeff*rho, power+t) == (1, -1), "angular target times sqrt(s)")
    # Taylor inversion 1-cos(u) = u^2/2 + O(u^4):
    # multiplying the leading mismatch angle squared by 1/2 recovers
    # the projected covariance deficit 1/(2s), after multiplication by s.
    require(Q(1, factorial(2)) * 1 == Q(1, 2), "angle inversion")

def norm_and_reference(bad):
    # Compute rho^2 with pi-power tracked separately. First route uses
    # Gaussian radial moments and Gamma(m+1/2) via factorials.
    # Second route integrates the t density after x=sqrt(s)*tan(theta).
    # I_s = integral_0^(pi/2) cos^(s-1) theta dtheta, omitting pi^parity.
    I = {1: (Q(1, 2), 1), 2: (Q(1), 0)}
    for s in range(1, 129):
        if s > 2:
            prev, pi_power = I[s-2]
            I[s] = (prev * Q(s-2, s-1), pi_power)
        m = s//2
        half = Q(factorial(2*m), 4**m * factorial(m))
        if s % 2:
            gamma_sq = ((factorial(m)/half)**2/s, -2)
        else:
            gamma_sq = ((half/factorial(m-1))**2/s, 0)
        c, power = I[s]
        student_sq = (1/(4*s*c*c), -2*power)
        require(student_sq == gamma_sq, "Gaussian vs Student normalization")
        if s == 2:
            require(gamma_sq == (Q(1, 8), 0), "planar constant")
    # Induction identity for arbitrary s: (s+1)^2/[s(s+2)] times
    # s(s+2) equals (s+1)^2, both on the angular and Gamma routes.
    numerator = mul((1, 1), (1, 1))
    denominator = mul((0, 1), (2, 1))
    require(add(numerator, (-1,)) == denominator, "parity step")
    # Convexity in t=x^2/s: alpha(alpha+1)>0, for s>=2.
    # Express s=2+y, y>=0. Integrate the tangent monomial over x/h in [0,1].
    alpha = (Q(3, 2), Q(1, 2))
    require(all(v > 0 for v in mul(alpha, add(alpha, (1,)))), "curvature sign")
    require(mul(alpha, (Q(1, 3),)) == (Q(1, 2), Q(1, 6)), "tangent integral")
    # Verify the endpoint examples by exact integration by parts, independent
    # of expanding the integrand. Store I_m(z)/z as a polynomial in z^2.
    expected = {2: Q(1, 9), 4: Q(25**2, 17**3),
                6: Q(1141 if bad != "endpoint" else 1140, 3125)**2}
    h = Q(1, 2)
    primitive = (Q(1),)
    factor = (Q(1),)
    verified = []
    for m in range(1, 4):
        s = 2*m
        if m > 1:
            factor = mul(factor, (1, -1))
            primitive = mul((Q(1, s-1),),
                            add(factor, mul((s-2,), primitive)))
        # Differentiate z * primitive(z^2) and compare with binomial theorem.
        require(tuple((2*i+1)*v for i, v in enumerate(primitive)) ==
                tuple((-1)**i * comb(m-1, i) for i in range(m)), "antiderivative")
        z2 = h*h/(s+h*h)
        normal = val(primitive, 1)
        require(normal == I[s][0], "beta integral")
        ratio = val(primitive, z2)/(2*h*normal)
        require(ratio > 0 and z2*ratio**2 == expected[s], "positive endpoint")
        verified.append(z2*ratio**2)
        bias = Q(s+1, 6*s)*h*h
        rho2 = 1/(4*s*normal**2)
        require(0 < 1-bias < 1 and rho2*(1-bias)**2 <= expected[s] <= rho2,
                "endpoint inside tangent bounds")
    return verified


TESTS = [
    ("lift and packing geometry", geometry),
    ("two scales, dyadic sums and optimal power balance", scales),
    ("symmetric band and quotient rule", band),
    ("angular loss, sign rate and sphere normalization", sign_certificate),
    ("Gaussian and Student constants, parity and endpoint integrals", norm_and_reference),
]
MUTATIONS = {
    "wall": "cuboid covers lifted target",
    "lift": "Wang dilation",
    "doubling": "submean exponent",
    "dyadic": "dyadic coefficients",
    "balance": "power balance",
    "jump": "sign jump",
    "quotient": "quotient derivative",
    "angle": "summable angular loss",
    "log": "sign logarithm balance",
    "endpoint": "positive endpoint",
}


def check(bad=None, report=False):
    for name, test in TESTS:
        test(bad)
        if report:
            print("PASS", name)


def main(args):
    if args:
        if len(args) != 2 or args[0] != "--mutate" or args[1] not in MUTATIONS:
            print("Usage: python3 verify_all.py [--mutate NAME]")
            print("Names:", ", ".join(MUTATIONS))
            return 2
        check(args[1])
        return 0
    check(report=True)
    print("Exact squared band averages at h=1/2:", ", ".join(map(str, norm_and_reference(None))))
    print("Normalization cross-check: s=1 through 128 (s=1 is an induction base)")
    for name, label in MUTATIONS.items():
        try:
            check(name)
        except Failure as error:
            require(str(error) == label, "unexpected rejection of " + name)
            print("REJECT", name, "-", label)
        else:
            raise Failure("mutation survived: " + name)
    print("PASS all finite certificates and", len(MUTATIONS), "negative controls")
    print("Scope: exact algebra only. The analytical proofs require human review.")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main(sys.argv[1:]))
    except Failure as error:
        print("FAIL", error)
        sys.exit(1)
