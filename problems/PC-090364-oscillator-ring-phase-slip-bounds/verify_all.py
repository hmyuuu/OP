#!/usr/bin/env python3
"""Exact auxiliary checks for the late-winding-changes proof. No dependencies.

The tests cover scalar margins, some symbolic identities and examples of the
volume argument. They do not formalize the analysis or estimate the compactness
constant in the eight-unit theorem. Run with Python 3 and no optimization.
"""

from fractions import Fraction as Q
from itertools import product
from math import factorial
import sys


class CheckError(Exception):
    pass


def require(condition, name):
    if not condition:
        raise CheckError(name)


def must_reject(name, check, expected):
    try:
        check()
    except CheckError as exc:
        require(str(exc) == expected, "wrong rejection for " + name)
        print("REJECTED negative control - " + name)
        return
    raise CheckError("accepted negative control - " + name)


def exp_upper(x, n=16):
    # First omitted term times a geometric series bounds the entire tail.
    x = Q(x)
    require(0 <= x < n + 2, "exponential series domain")
    return (sum(x**j / factorial(j) for j in range(n + 1))
            + x**(n + 1) / factorial(n + 1) / (1 - x / (n + 2)))


def atan_bounds(x):
    # Eight terms ending with a negative term, then one more positive term.
    x = Q(x)
    require(0 < x < 1, "arctan series domain")
    lo = sum((-1)**j * x**(2*j+1) / (2*j+1) for j in range(8))
    return lo, lo + x**17 / 17


def constants():
    # 4 atan(1/5) - atan(1/239) has tangent one and lies in (0,pi/2).
    u, v = Q(1, 5), Q(1, 239)
    t = 2*u / (1-u*u)
    t = 2*t / (1-t*t)
    require((t-v)/(1+t*v) == 1 and 4*u < 1 and v < u, "Machin identity")
    a, b = atan_bounds(u)
    d, e = atan_bounds(v)
    require(3 < 16*a-4*e and 16*b-4*d < Q(22, 7), "pi enclosure")
    require(exp_upper(2) < Q(15, 2), "exp(2)")
    require(Q(7, 3)**2 > 5, "cosine range")
    print("PASS rational enclosures - 3 < pi < 22/7, exp(2) < 15/2")


C = Q(1, 3)                  # upper bound for c
S = Q(47, 50)                # strict lower bound for s
PI = Q(22, 7)                # strict upper bound for pi
EPS = Q(1, 4096)


def crossing():
    require(S*S < 1-C*C and 2+2*C <= 3, "trigonometric and speed bounds")
    require(Q(2*3**3, 6) <= 9 and Q(6*3**4, 12) <= 41, "Taylor factors")
    # h <= H*c and delta/h^2 = c^2/1024. Divide the inequalities by c^2.
    H = Q(1, 1024)
    delta_ratio = H**2 * C**2 / 1024
    require(H*C < Q(1, 2) and H**2/1024 == Q(1, 2**30), "sample scale")
    require(3*H*C/1024 + 9*H**2 < Q(1, 4096), "first difference")
    require(Q(12, 1024)+41*H**2 < Q(1, 64), "second difference")
    require(Q(1, 4096)+6*C*delta_ratio < Q(1, 2048), "cosine difference")
    require((1-Q(1, 8*3))/2 > Q(1, 3), "half sum")
    require(3*PI/4096 < Q(1, 256), "half difference")
    require(Q(1, 8)+2*C**2/256 < Q(1, 4), "doubling angle L")
    require((PI/6+Q(1, 8))**2 < Q(3, 4), "L at 2 pi/3")
    require(3*Q(1, 3) > Q(1, 2)+Q(1, 8), "L at 5 pi/6")
    force = 2-2/(1+S)-6*delta_ratio-2*C/256
    require(force > Q(9, 10), "difference of adjacent velocities")
    require(Q(9, 20)-Q(3, 256)-2*C/4096 > Q(1, 64), "acceleration gap")
    # Endpoint contradiction after taking a limit, not a value of rho or c0.
    require(Q(19, 4) > 3*PI/2 and 8 > 2*PI, "endpoint excursion")
    print("PASS crossing tests - centered differences, force, endpoint excursion")


def polynomial_identities():
    # Test multivariate polynomial identities on unisolvent grids.
    # Q = c^2. The cleared Fourier identity has degrees <= (2,2) in Q,r.
    for q, r in product(range(3), repeat=2):
        f = q*(1-r)**2+(1-q)*(1-r*r)
        require((1-2*q)*(f-1) == q*q-((1-2*q)*r+q)**2, "Fourier identity")
    require(1/(1-2*C**2) < 2, "quadratic exponential bound")
    # y=cos X, v=|sin X|. Each degree is <=2 before imposing circle equations.
    for c, s, y, v in product(range(3), repeat=4):
        sigma = 2+2*c*y-2*s*v
        squares = (y+c)**2+(v-s)**2
        require(sigma-squares == 2-y*y-v*v-c*c-s*s, "deficit identity")
    require((1+C)**2 < 2 and 1-2*C-C*C > 0, "other deficit branch")
    # Gap column times three test-vector entries, degree <=1 per variable.
    for c, s, y, v, l, m, r in product(range(2), repeat=7):
        col = (c*y-s*v)*l - 2*c*y*m + (c*y+s*v)*r
        require(col == c*y*(l-2*m+r)+s*v*(r-l), "adjoint stencil")
    print("PASS polynomial identities - Fourier square, deficit, adjoint stencil")


def local_loss(eps):
    require(5*C/4 <= Q(5, 12) and Q(5, 12)**2+Q(9, 10)**2 < 1,
            "good sine")
    require(S*Q(9, 10)-C*Q(5, 12) > Q(7, 10), "directed entries")
    require(Q(1, 8)-eps*C**2 > Q(1, 9), "central weight")
    require(9*16 == 144 and Q(1, 4)/exp_upper(Q(2, 3)) > Q(3, 32)
            and Q(3, 4)/exp_upper(2) > Q(3, 32), "input duration")
    low = Q(7, 10)*Q(3, 32)*(1-576*eps) - (1+Q(21, 40))*eps*C**2
    require(low > Q(1, 20), "neighbor weight")
    require(20*16 == 320 and C**2/(2*Q(7, 10)/20) <= 2, "exceptional time")
    B = Q(2, 25)
    require(322*eps < B, "bad set budget")
    require(Q(9, 10)*(4*Q(9, 10)-Q(1, 2)) > Q(27, 10), "alternating drift")
    margin = Q(27, 10)*(Q(1, 2)-B)-4*B-Q(1, 2)
    require(margin > 0 and margin**2 > 40*B*eps, "clipping contradiction")
    return low


def growth():
    low = local_loss(EPS)
    require(EPS*4/9 == Q(1, 9216) and 8*EPS/9 == Q(1, 4608), "exponent gain")
    require(exp_upper(EPS*C*C/3) < 2, "remainder interval")
    require(3*exp_upper(1)/16 < Q(3, 5) and Q(3, 5)**17/(1-Q(3, 5)) < 1,
            "distant row sum")
    require((2*17+1)*2+1 == 71 and 71*2 < 12**2, "operator norm")
    require(2*(12*exp_upper(2))**2 < 128**2
            and exp_upper(2+2*C**4) < 128, "one-unit time shift")
    require(3*(1+2*2**2)*128**2 < 1024**2, "leaf norm")
    require(4-C*C/4608 > 3 and 4 < 6, "rate comparison")
    require(Q(2**(2*34-60), 9*2) > 14, "shrinking-window union bound")
    print("PASS growth bounds - neighbor weight >= %s, gamma = 4 - c^2/4608" % low)


def endpoint_mode():
    # Period four covers all residues for any multiple of four.  At c=0,
    # cos X_j is zero and sin X_j = (-1)^j. Differentiate the two cosines.
    s = (1, -1, 1, -1)
    z = (1, 1, -1, -1)
    require(sum(s) == sum(z) == 0, "period sums")
    for i in range(4):
        j = (i+1) % 4
        require(-s[j] == s[i], "symmetric endpoint edge")
        require(-s[j]*z[j]+s[i-1]*z[i-1] == 2*z[i], "endpoint eigenvalue")
    print("PASS endpoint growth example - sum-zero eigenmode with eigenvalue 2")


def volume_margin(power):
    require(2*(1-Q(2, 3)+Q(1, 5)) == Q(16, 15), "bump integral")
    require((2*PI)**2*8 < 512, "bump height")
    # c^4 w^2 and R cancel exactly from p B_* ||DG||^2.
    upper = Q(512 * 2**30 * 1024**2, 2**power)
    require(upper < 1, "strict positivity margin")
    return upper


def transpose(a):
    return list(zip(*a))


def mul(a, b):
    cols = transpose(b)
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in a]


def diagonal(values):
    n = len(values)
    return [[values[i] if i == j else 0 for j in range(n)] for i in range(n)]


def standard(weights):
    n = 2*len(weights)
    a = [[0]*n for _ in range(n)]
    for j, w in enumerate(weights):
        a[2*j][2*j+1] = w
        a[2*j+1][2*j] = -w
    return a


def pfaffian(a):
    # Signed coefficient of the top wedge divided by k!, expanded at row 0.
    if not a:
        return 1
    result = 0
    for i in range(1, len(a)):
        if a[0][i]:
            keep = [j for j in range(1, len(a)) if j != i]
            sub = [[a[r][j] for j in keep] for r in keep]
            result += (-1)**(i+1)*a[0][i]*pfaffian(sub)
    return result


def coupled_volume(k, slopes=(4, -2)):
    """Integrate a family of folded coupled maps exactly on unit tori.

    G = P^-1 H(Px), P=(I+U)(I+U)^T for U the superdiagonal shift.
    H acts separately with the indicated even integer slopes on half intervals.
    Every branch gives uniform target law since each half maps over the whole
    circle an integer number of times. Thus a height-four test on a quarter
    of each target pair has independent weights 0 or 4 on each branch.
    The maps are piecewise linear, so the integral is a finite sum.
    """
    n = 2*k
    a = [[int(j-i in (0, 1)) for j in range(n)] for i in range(n)]
    b = [[(-1)**(j-i) if j >= i else 0 for j in range(n)] for i in range(n)]
    p = mul(a, transpose(a))
    inverse = mul(transpose(b), b)
    require(mul(inverse, p) == diagonal([1]*n), "unimodular conjugation")
    require(all(x != 0 and x % 2 == 0 for x in slopes), "branch uniformity")
    branches = [mul(inverse, mul(diagonal(d), p)) for d in product(slopes, repeat=n)]
    frob2 = max(sum(x*x for row in m for x in row) for m in branches)
    q = 1+4*frob2    # use p in (11) equal to 1/q
    base = standard([q]*k)
    total = 0
    top = 0
    count = 0
    for jac in branches:
        for weights in product((0, 4), repeat=k):
            omega = mul(transpose(jac), mul(standard(weights), jac))
            diff = [[x-y for x, y in zip(r, s)] for r, s in zip(base, omega)]
            signed = pfaffian(diff)
            require(signed > 0, "pointwise positivity")
            mass = 3**weights.count(0)
            total += mass*signed
            top += mass*pfaffian(omega)
            count += 1
    den = 2**n * 4**k
    require(total == den*(q-1)**k, "integrated volume")
    require(top == den, "integrated top coefficient")
    return count


def main():
    if not __debug__ or sys.flags.optimize:
        raise SystemExit("Run without -O or -OO.")
    constants()
    crossing()
    polynomial_identities()
    growth()
    endpoint_mode()
    print("PASS uniform positivity check - p B_* ||DG||^2 <= %s" % volume_margin(60))
    for k in (1, 2, 3):
        n = coupled_volume(k)
        print("PASS signed volume identity - dimension %d, %d exact cases" % (2*k, n))
    must_reject("excessive local gain", lambda: local_loss(Q(1, 3900)), "bad set budget")
    must_reject("lost strict positivity bound", lambda: volume_margin(59),
                "strict positivity margin")
    must_reject("degree changed by replacing slope 4 with 6",
                lambda: coupled_volume(2, (6, -2)), "integrated volume")
    print("PASS all auxiliary checks. Compactness and the all-size argument are analytic.")


if __name__ == "__main__":
    main()
