#!/usr/bin/env python3
"""Exact, offline counterexample to the uniform upper bound on PC-90431."""
import sys
from fractions import Fraction as F

if not __debug__ or sys.flags.optimize:
    sys.exit("Refusing optimized Python (-O or -OO). Run without optimization.")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def test_cost(n, epsilon, eigenvalues):
    """For rho = sigma = I/2**n, both test probabilities equal mean(eigenvalues)."""
    dim = 1 << n
    require(len(eigenvalues) == dim, "wrong test dimension")
    require(all(0 <= x <= 1 for x in eigenvalues), "test is not an effect")
    cost = sum(eigenvalues, F(0)) / dim
    # The type I constraint is also a lower bound on the type II objective.
    # This covers arbitrary effects, including non-diagonal ones.
    require(cost >= 1 - epsilon, "test violates the acceptance constraint")
    require(cost == 1 - epsilon, "feasible test misses the exact minimum")
    return cost


def neg_log2_dyadic(x):
    require(x.numerator == 1 and x > 0, "expected a reciprocal power of two")
    exponent = x.denominator.bit_length() - 1
    require(1 << exponent == x.denominator, "denominator is not a power of two")
    return exponent


def witness(n, t):
    # n is 1 or 2. Only the scalar L has to grow to defeat any constant.
    require(n in (1, 2) and type(t) is int and t > 0, "invalid parameters")
    dim = 1 << n
    log_n = n.bit_length() - 1
    L = n * t**3
    epsilon = 1 - F(1, 1 << L)
    require(0 < epsilon < 1, "epsilon outside the open interval")
    beta = test_cost(n, epsilon, [1 - epsilon] * dim)
    dh = neg_log2_dyadic(beta)
    require(dh == L, "wrong hypothesis-testing divergence")

    # Both hypotheses have trace one and agree exactly. D, D_max and D^infty
    # are zero. Cube the claimed shape to avoid irrational intermediate terms.
    f_cubed = n**2 * log_n**3 * neg_log2_dyadic(1 - epsilon)
    f = n * t * log_n
    require(f**3 == f_cubed, "incorrect evaluation of the upper error term")
    return L, dh, f


def certify_failure(dh, f, proposed):
    require(proposed >= 0 and dh > proposed * f, "upper bound is not violated")


def unbounded_ratio():
    """Prove the n=2 identity in t via exact monomial coefficients and powers."""
    # Represent a monomial c*t**p by (c, p). On t > 0 a positive cube root
    # is unique. L = 2*t**3, and f**3 = n**2 * log2(n)**3 * L = 4*L.
    dh_coeff, dh_power = 2, 3
    cube = (4 * dh_coeff, dh_power)
    f_coeff, f_power = 2, 1
    require((f_coeff**3, 3 * f_power) == cube, "wrong positive cube root")
    ratio = (F(dh_coeff, f_coeff), dh_power - f_power)
    require(ratio == (1, 2), "D_H/f must equal t^2 identically")
    require(ratio[0] > 0 and ratio[1] > 0, "ratio is not unbounded")
    return ratio


def control(name):
    # Run the very same certificate checks on deliberately invalid claims.
    if name == "underaccept":
        test_cost(2, F(3, 4), [F(1, 8)] * 4)
    elif name == "nonoptimal":
        test_cost(2, F(3, 4), [F(1, 2)] * 4)
    elif name == "equality":
        _, dh, f = witness(2, 2)
        certify_failure(dh, f, 4)
    else:
        raise ValueError("unknown control")


CONTROLS = {
    "underaccept": "test violates the acceptance constraint",
    "nonoptimal": "feasible test misses the exact minimum",
    "equality": "upper bound is not violated",
}


def main():
    if len(sys.argv) != 1:
        if len(sys.argv) == 3 and sys.argv[1] == "--negative-control":
            control(sys.argv[2])
            print("negative control was unexpectedly accepted", file=sys.stderr)
            sys.exit(2)
        sys.exit("Usage: python3 verify_challenge.py [--negative-control NAME]")

    print("PC-90431 | identical singleton qubit hypotheses | exact arithmetic")
    print("rho_n = sigma_n = I/2^n, d=2, C=2, D_infinity=0")
    # At n=1 the log(n) factor makes every proposed finite constant irrelevant.
    L, dh, f = witness(1, 1)
    require((L, dh, f) == (1, 1, 0), "n=1 contradiction missing")
    print("n=1, epsilon=1/2: D_H=1, f=0, upper bound fails for every finite C'")
    print("n=2, epsilon=1-2^(-L)")
    print("t | L | D_H | f | required C' >= | rejected C'")
    coefficient, power = unbounded_ratio()
    for t in (1, 2, 4, 8, 16, 32):
        L, dh, f = witness(2, t)
        required = F(dh, f)
        require(required == coefficient * t**power, "wrong ratio")
        proposed = t**2 - 1
        certify_failure(dh, f, proposed)
        print(t, L, dh, f, required, proposed, sep=" | ")

    # This algebra, not extrapolation from the table, gives unboundedness.
    # For any integer t>=1, L=2*t^3, f^3=4*L, so f=2*t and D_H/f=t^2.
    print("For every positive integer t: D_H/f = t^2. No finite uniform C' exists.")
    for name, expected in CONTROLS.items():
        try:
            control(name)
        except ValueError as err:
            require(str(err) == expected, "control failed for the wrong reason")
            print("REJECTED", name, "-", err)
        else:
            raise RuntimeError("negative control was accepted: " + name)
    print("PASS | uniform finite-n claim refuted | fixed-epsilon question untouched")


if __name__ == "__main__":
    try:
        main()
    except ValueError as exc:
        sys.exit("REJECTED: " + str(exc))
