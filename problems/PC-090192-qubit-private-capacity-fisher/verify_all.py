#!/usr/bin/env python3
"""Check the finite algebra in the PC-90192 partial result with exact arithmetic.

Run with Python 3. No additional files or packages are read. This verifies
algebra and numerical brackets, not the entropy or complex analysis proofs.
"""
from fractions import Fraction as F
from itertools import product
import sys


class Failure(Exception):
    pass


def require(condition, message):
    if not condition:
        raise Failure(message)


def negative_control(label, function):
    try:
        function()
    except Failure as error:
        print("PASS negative control -", label, "rejected (" + str(error) + ")")
        return
    raise Failure(label + " incorrectly passed")


# Gaussian integer arithmetic for multiplying Pauli matrices.
ONE, NEG, ZERO, POS_I, NEG_I = (1, 0), (-1, 0), (0, 0), (0, 1), (0, -1)
PAULI = (
    ((ONE, ZERO), (ZERO, ONE)),
    ((ZERO, ONE), (ONE, ZERO)),
    ((ZERO, NEG_I), (POS_I, ZERO)),
    ((ONE, ZERO), (ZERO, NEG)),
)


def mul(z, w):
    return (z[0]*w[0] - z[1]*w[1], z[0]*w[1] + z[1]*w[0])


def add(z, w):
    return (z[0]+w[0], z[1]+w[1])


def matmul(A, B):
    return tuple(tuple(add(mul(A[i][0], B[0][j]), mul(A[i][1], B[1][j]))
                       for j in range(2)) for i in range(2))


def trace_word(*indices):
    M = PAULI[0]
    for i in indices:
        M = matmul(M, PAULI[i])
    r, s = add(M[0][0], M[1][1])
    require(r % 2 == 0 and s % 2 == 0, "nonintegral normalized Pauli trace")
    return (r//2, s//2)


axes = range(1, 4)
indices = range(4)
V = {(i, a, b): trace_word(a, i, b)
     for i, a, b in product(axes, indices, indices)}
B = {(i, j, a): trace_word(j, a, i, a)
     for i, j, a in product(axes, axes, indices)}


def check_operators():
    for i in axes:
        for a, b in product(indices, repeat=2):
            r, s = V[i, a, b]
            require((r, -s) == V[i, b, a], "Hermiticity")
            require(r*r+s*s == int((a ^ b) == i), "Pauli support")
            sign = (-1 if a else 1)*(-1 if b else 1)
            require((sign*r, -sign*s) == (-r, -s), "antiunitary sign")
        for j, a in product(axes, indices):
            sign = 1 if a in (0, i) else -1
            require(B[i, j, a] == (sign*int(i == j), 0), "Bloch action")
    print("PASS exact Pauli traces, Hermiticity, disjoint support and antiunitary")


def gaps(p):
    """Evaluate F_B-F_E directly from Pauli traces and the SLD equation."""
    require(len(p) == 4 and min(p) >= 0 and sum(p) == 1, "invalid channel law")
    result = []
    for i in axes:
        lam = sum(p[a]*B[i, i, a][0] for a in indices)
        fisher = F(0)
        for a, b in product(indices, repeat=2):
            if p[a]*p[b]:
                r, s = V[i, a, b]
                # |(V_i)_ab|^2 has rational value even for irrational Kraus entries.
                fisher += 2*p[a]*p[b]*(r*r+s*s)/(p[a]+p[b])
        require(0 <= fisher <= 1, "SLD information outside [0,1]")
        j, k = [h for h in axes if h != i]
        reduced = sum(4*p[a]*p[b]/(p[a]+p[b])
                      for a, b in ((0, i), (j, k)) if p[a]+p[b])
        require(reduced == fisher, "pair reduction")
        result.append(lam**2-fisher)
    return tuple(result)


def dep(q):
    return (1-q, q/3, q/3, q/3)


def two(q):
    return (1-q, q/2, q/2, F(0))


def cubic(q):
    return ((32*q-144)*q+144)*q-27


def quadratic(q):
    return q*q-7*q+2


def check_identities():
    # Polynomial identity tests by unisolvence. The only variable pair-sum
    # denominators remaining after cancellation are 3-2q and 2-q.
    # Both cleared numerators have degree at most 3, so 4 points suffice.
    for i in range(9):
        q = F(i, 8)
        require(all(9*(3-2*q)*g == -cubic(q) for g in gaps(dep(q))),
                "depolarizing cubic identity")
        x, y, z = gaps(two(q))
        require(x == y and (2-q)*x == (1-q)*quadratic(q),
                "two-Pauli quadratic identity")
        require(z == (1-2*q)**2-q == (1-q)*(1-4*q), "third axis")
    # For X and Z, pair-sum denominators cancel after substituting
    # independent error probabilities. Bidegree at most (2,2) remains.
    grid = [F(i, 8) for i in range(5)]
    for a, b in product(grid, repeat=2):
        x, _, z = gaps(((1-a)*(1-b), a*(1-b), a*b, (1-a)*b))
        require(x == z == (1-2*a)**2+(1-2*b)**2-1, "independent errors")
    # Lower derivative bound for the cubic on [0, 1/4].
    require(144-288*F(1, 4) > 0, "cubic derivative bound")
    require(cubic(0) < 0 < cubic(F(1, 4)), "cubic root count")
    require(2*F(1, 3)-7 < 0 and quadratic(0) > 0 > quadratic(F(1, 3)),
            "quadratic root count")
    require(quadratic(F(1, 4)) > 0, "third axis not excluded at crossing")
    print("PASS polynomial identities, root uniqueness, third axis and independent flips")


def check_positive(p):
    g = max(gaps(p))
    require(g > 0, "no strict SLD advantage")
    return g


def check_bracket(law, lo, hi, boundary, poly, orientation, name):
    a, b = F(lo), F(hi)
    require(0 < a < b < boundary, "bracket outside non-antidegradable region")
    require(orientation*poly(a) < 0 < orientation*poly(b), "wrong root bracket")
    check_positive(law(a))
    require(max(gaps(law(b))) < 0, "upper endpoint still permits SLD advantage")
    print("PASS", name, "root in (" + lo + ", " + hi + ")")


def check_cutoffs():
    check_bracket(dep, "0.24365184707501544683", "0.24365184707501544684",
                  F(1, 4), cubic, 1, "depolarizing q")
    check_bracket(lambda p: dep(3*p/4),
                  "0.32486912943335392911", "0.32486912943335392912",
                  F(1, 3), lambda p: cubic(3*p/4), 1, "depolarizing p")
    check_bracket(two, "0.29843788128357565675", "0.29843788128357565676",
                  F(1, 3), quadratic, -1, "two-Pauli q")
    # Cubitt-Ruskai-Smith expression for these laws at their crossings.
    for p in (dep(F(1, 4)), two(F(1, 3))):
        weights = [x for x in p[1:] if x]
        require(p[0] >= max(weights) and len(set(weights)) == 1, "equal weights")
        size = len(weights)
        require(sum(weights)+size*(size-1)//2*weights[0] == F(1, 2),
                "antidegradability boundary")
    print("PASS antidegradability crossings q = 1/4 and 1/3")


def check_constants():
    # For 0 < delta <= 1/8: k >= 64.  The expected loss coefficient
    # 1 + exp(1)*(1 + 2k) <= 4 + 6k, using exp(1) < 3.
    require(4+6*64 < 16*64 and 6 < 16, "log loss bound")
    # exp(1/64)-1 <= 1/63, compared after squaring the positive sides.
    require(F(1, 63) < (F(1, 4)-F(1, 128))**2, "interior value bound")
    # All inequalities here are polynomial of degree at most 2.
    for delta in (F(0), F(1, 16), F(1, 8)):
        f, d = 1-8*delta, 1-3*delta
        require((d*(1-delta)-f)/4 == delta+3*delta**2/4, "decay gap")
        require((1-delta)**2-d == delta*(1+delta), "tail slack")
        require(f/4+delta == F(1, 4)-delta, "arc coefficient")
    print("PASS finite proof constants for tail, tensor norm and half disk")


def rate_parameters(law, q, previous, name):
    require(q > previous, "comparison point does not improve reported value")
    p = law(q)
    g = check_positive(p)
    axis = 1+gaps(p).index(g)
    b = (2*(p[0]+p[axis])-1)**2
    f = 1-g/b
    require(0 <= f < 1, "rescaled Eve information")
    delta = (1-f)/8
    C = 16/delta**2
    L = 0
    while 2**L < 2*C+3:
        L += 1
    K = -(-(64*(4+L)) // delta)
    require(delta*(K-1) < 64*(4+L) <= delta*K, "integer K")
    require(F(L, 2)+1-delta*K/64 < -2, "half-disk contradiction")
    mu = min(x for x in p if x)
    # With R^2 >= 4 the second term in (6) dominates at these examples.
    require(K >= 1 and (mu*delta)**2 <= b, "block length dominance")
    # Bound n by a power of two without materializing it.
    extra = 0
    while 2**extra * (mu*delta)**2 < 1:
        extra += 1
    require(1 <= 2**extra * (mu*delta)**2 < 2, "rounded block size")
    print("PASS", name, "q =", q, "gap =", g, "f =", f,
          "mu =", mu, "L =", L, "K =", K, "log2(n) =", 4*K+extra)


def check_surface():
    # Interior rational cube. After clearing (1-x^2) the difference
    # has degree <=4 in x and <=2 in y,z. Interpolation verifies the
    # identity without assuming that the physical law is interior.
    grid = [F(i, 8) for i in range(-2, 3)]
    for x, y, z in product(grid, repeat=3):
        p = ((1+x+y+z)/4, (1+x-y-z)/4,
             (1-x+y-z)/4, (1-x-y+z)/4)
        gx, gy, _ = gaps(p)
        require((1-x*x)*(gx+1-x*x-y*y) == (z-x*y)**2, "x gap")
        require((1-y*y)*(gy+1-x*x-y*y) == (z-x*y)**2, "y gap")
    # Rational unit circle points x >= y. Each isometry column below
    # is displayed as a 2x2 amplitude matrix scaled up by sqrt(2).
    for t in (F(0), F(1, 10), F(1, 4), F(2, 5)):
        x, y = (1-t*t)/(1+t*t), 2*t/(1+t*t)
        require(x >= y and x*x+y*y == 1, "unit circle")
        require((1-x*y)**2-(x-y)**2 == (x*y)**2, "Choi minor")
        A = ((0, 1), (1, 0))
        B = ((x-y, 0), (0, x+y))

        def marginal(U, V):
            return tuple(tuple(sum(U[i][k]*V[j][k] for k in range(2))*F(1, 2)
                               for j in range(2)) for i in range(2))

        half = F(1, 2)
        require(marginal(A, A) == ((half, 0), (0, half)), "zero input")
        require(marginal(B, B) == ((half-x*y, 0), (0, half+x*y)), "one input")
        require(marginal(A, B) == ((0, (x+y)/2), ((x-y)/2, 0)), "coherences")
        require(marginal(B, A) == ((0, (x-y)/2), ((x+y)/2, 0)), "adjoint")
    print("PASS singular-value gap identities and symmetric boundary marginals")


def check_extension():
    # Clear 1-C. Polynomials in A,C of degree at most 2 per variable.
    # Identities on a rectangular grid prove them throughout the domain.
    for A, C in product((F(1, 4), F(1, 3), F(1, 2), F(3, 4)),
                        (F(0), F(1, 8), F(1, 6), F(1, 4))):
        B = 1-A
        D = A*B/(1-C)
        require(C <= D <= min(A, B), "infeasible extension norm")
        require((1-C)*(D-C) == (A-C)*(B-C), "D-C identity")
        require((1-C)*(A-D) == A*(A-C), "A-D identity")
        require((1-C)*(B-D) == B*(B-C), "B-D identity")
        # Factor the two radii into nonnegative multiples of sqrt(A(B-C)).
        require((A-C)/(1-C)+B/(1-C) == 1, "disk sum")
    print("PASS pure-output symmetric extension identities")


def main():
    if sys.flags.optimize:
        raise SystemExit("Refusing optimized execution. Run python3 verify_all.py")
    check_operators()
    check_identities()
    check_cutoffs()
    check_constants()
    rate_parameters(dep, F(24365, 100000), F("0.22662194"), "depolarizing")
    rate_parameters(two, F(29843, 100000), F("0.27599385"), "two-Pauli")
    check_surface()
    check_extension()
    negative_control("depolarizing q=0.244", lambda: check_positive(dep(F("0.244"))))
    negative_control("two-Pauli q=0.30", lambda: check_positive(two(F("0.30"))))
    negative_control("false bracket", lambda: check_bracket(
        dep, "0.240", "0.242", F(1, 4), cubic, 1, "false"))
    print("All finite checks passed. Analytic steps require mathematical review.")


if __name__ == "__main__":
    main()
