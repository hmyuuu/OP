"""Exact arithmetic companion for PC-003297, equations in proof.md.

No file inputs, auxiliary processes, third-party modules, randomness or floats.
Finite audits of constants and algebra do not prove the analytic estimates.
"""
from collections import defaultdict
from fractions import Fraction as F
from math import ceil, comb, factorial


class Rejected(Exception):
    pass


def require(ok, reason):
    if not ok:
        raise Rejected(reason)


def constants(d, s, mutation=""):
    """Construct (2) and check local numerical majorants in proof order."""
    alpha = 2*s
    q = F(d)/alpha
    n = ceil((d+1)/alpha)
    N = d+2
    L = N+1
    k = 2*L+4 - (mutation == "short Fourier decay")
    m = 4*k
    radius = 8 if mutation == "oversize disk" else 32
    loss = 648 if mutation == "double stable lower bound" else 1296
    U = 2**d*(1+d*factorial(n)+(3*N)**2*(8*N)**N
              + 6*factorial(N)*radius**N*d*4**N/(2-alpha))
    B = loss*128**d*U/(s*(1-s))
    A = 2*(2*m)**ceil(q)
    M0 = (m+k)**k*(k+5)**2
    E = (2*k)**k*k*k*8**k*M0
    C = A*(1+B)**2*2**(k+1)*E
    if mutation == "omit one outer kernel":
        C /= 1+B

    require(0 < s < 1 and alpha*n >= d+1 and N-d > alpha, "radial tails")
    # Lower factors for one jump, no competitors, remaining sum, Gaussian.
    stable = F(1, 2)*F(1, 4)*F(1, 27)*F(1, 2)*F(1, 3)*F(1, 128**d)
    require(B*stable*s*(1-s) >= U, "stable kernel")
    perturb = 2*F(1, radius)+F(1, radius**2)
    require(perturb <= F(1, 2) and 2*perturb <= F(1, 4), "complex radius")
    require(3*F(5, 4) <= 6, "Cauchy prefactor")
    # Independent low and high radius bounds using pi <= 4.
    low = 2**d*(2*N)**d*(3*N)**2*4**N
    high = 6*factorial(N)*radius**N*d*2**d*4**N/(N-d-alpha)
    origin = 2**d*(1+d*factorial(n))
    require(U >= origin+low+high, "oscillatory envelope")
    coeff = [(-1)**(N-j)*comb(N, j) for j in range(N+1)]
    for degree in range(N+1):
        moment = sum(c*j**degree for j, c in enumerate(coeff))
        require(moment == (factorial(N) if degree == N else 0), "forward difference")
    require(abs(sum(c*(-1)**j for j, c in enumerate(coeff))) == 2**N,
            "difference multiplier")

    require(m >= 4 and A >= 2*(2*m)**ceil(q), "time comparison")
    require(k-(2*L+2) >= 2 and m >= 4*k, "Fourier integrability")
    require(k*k+2*(k+4)+8 <= (k+5)**2, "weighted derivative bound")
    # Check each factor in the chain rule on y^r, a polynomial identity in r.
    op = [1]
    for j in range(k+1):
        require(sum(map(abs, op)) <= (m+k)**k, "chain coefficients")
        for r in range(j+1):
            val = sum(c*F(-r, m)**i for i, c in enumerate(op))
            require(val == comb(r, j)*factorial(j), "chain rule")
        op = [-j*x-m*y for x, y in zip(op+[0], [0]+op)]

    # Both half-lines, support length 2, and drop 1/(2 pi) from (14).
    fourier = 2*2*E*2**(2*L+2)*(1+F(1, k-2*L-3))
    require(C >= fourier*A*(1+B)**2, "relative error budget")
    require(2*C >= 4*k and 1+2*C+q >= 3+4*s/d, "exponent regime")
    return (k, m, C)


def extension(k, mutation=""):
    """Columns of the polynomial extension map for arbitrary Taylor data."""
    norms = [0, 0]
    for j in range(k):
        h = [0]*(2*k)
        end = k-j-(mutation == "drop last Taylor term")
        for t in range(end):
            for r in range(k+1):
                h[j+t+r] += comb(k+t-1, t)*(-1)**r*comb(k, r)
        for i in range(k):
            require(h[i] == int(i == j), "Taylor matching")
            require(sum(comb(r, i)*h[r] for r in range(i, len(h))) == 0,
                    "zero extension")
        norms[0] += sum(map(abs, h))
        norms[1] += sum(abs(h[r])*comb(r, k)*factorial(k) for r in range(k, len(h)))
    require(norms[0] <= k*k*8**k and norms[1] <= (2*k)**k*k*k*8**k,
            "extension cost")


def beta_integral(i, j):
    # Integral of x^i (1-x)^j from 0 to 1 by binomial expansion.
    return sum(F((-1)**t*comb(j, t), i+t+1) for t in range(j+1))


def duhamel(n, mutation=""):
    """Compare coefficients of (ia)^n/n! in (11) as noncommuting words."""
    poly = defaultdict(F)
    sign = 1 if mutation == "flip second insertion" else -1
    # The integration variables are t and r/t in the unit triangle.
    for a in range(n):
        c = n-1-a
        weight = beta_integral(c, a)*factorial(n)/(factorial(a)*factorial(c))
        for letter, u in (("P", 1), ("Q", -1)):
            poly["P"*a+letter+"P"*c] += weight*u
        for b in range(n-1-a):
            c = n-2-a-b
            weight = (beta_integral(b+c+1, a)*beta_integral(c, b)*factorial(n)
                      / (factorial(a)*factorial(b)*factorial(c)))
            for first, u in (("P", 1), ("Q", -1)):
                for last, v in (("P", 1), ("Q", -1)):
                    poly["P"*a+first+"Q"*b+last+"P"*c] += sign*weight*u*v
    require({w: z for w, z in poly.items() if z} == {"P"*n: 1, "Q"*n: -1},
            "Duhamel identity")


def time_splits(m, mutation=""):
    """Check telescoping decompositions used to discard nonnegative kernels."""
    for i in range(1, m-1):
        r = m-i-1
        terms = defaultdict(int)
        for prefix, length, suffix in (("", i, "P"*(r+1)),
                                       ("Q"*i, 1, "P"*r),
                                       ("Q"*(i+1), r, "")):
            terms[prefix+"P"*length+suffix] += 1
            terms[prefix+"Q"*length+suffix] -= 1
        require({w: z for w, z in terms.items() if z} == {"P"*m: 1, "Q"*m: -1},
                "time telescope")
    for i in range(m):
        for j in range(m-i):
            if i == j == 0:
                pairs = [(F(1, 2), F(1, 2))]
            elif i*j == 0:
                pairs = [(1, i+j)]
            else:
                pairs = [(i+1, j), (i, j+1+(mutation == "extra time step"))]
            for used, free in pairs:
                require(free >= F(1, 2) and free <= m-used <= 2*m*free,
                        "comparison time")

def phase(q, mutation=""):
    # q times radial integral after t=|xi|^alpha, divided by the ball prefactor.
    def moment(g):
        return q*sum((-1)**i*comb(g, i)/(q+i) for i in range(g+1))

    for g in range(2, 14):
        p = g+q+(mutation == "wrong density exponent")
        require(g*moment(g-1) == p*moment(g), "phase recursion")


def multiply(a, b):
    return tuple(sum(a[2*i+t]*b[2*t+j] for t in range(2))
                 for i in range(2) for j in range(2))


def cap_test(mutation=""):
    """Independent exact piecewise-polynomial check of the trace variation.

    H(b)=diag(min(b,5),min(b,7))-[[1,-1],[-1,1]] is positive for b>=3.
    H(b) need not commute with its derivative.
    """
    ident = (1, 0, 0, 1)
    zero = (0, 0, 0, 0)
    for g in (2, 3, 6, 11):
        for a, b in ((3, 5), (5, 7), (7, 9)):
            mask = (int(a < 5), 0, 0, int(a < 7))
            fixed = (4-5*mask[0], 1, 1, 6-7*mask[3])

            def trace_at(t):
                h = tuple(x+t*y for x, y in zip(fixed, mask))
                power = ident
                for _ in range(g):
                    power = multiply(power, h)
                return power[0]+power[3]

            powers = [ident]
            for _ in range(g-1):
                constant = [multiply(x, fixed) for x in powers]+[zero]
                linear = [zero]+[multiply(x, mask) for x in powers]
                powers = [tuple(u+v for u, v in zip(x, y))
                          for x, y in zip(constant, linear)]
            test = mask[::-1] if mutation == "swap level sets" else mask
            integral = sum(g*(x[0]*test[0]+x[3]*test[3])*F(b**j-a**j, j)
                           for j, x in enumerate(powers, 1))
            require(integral == trace_at(b)-trace_at(a), "cap variation")


def deficit_powers(d, s, mutation=""):
    """Audit (24)-(25) symbolically in gamma via pairs (constant, slope)."""
    alpha = 2*s
    q = d/alpha
    # Exponent of b in the low-height range 0 < b <= 1.
    # R_b has exponent -gamma/d. The ball volume must cover b^(-p).
    ball = (d*F(-1)/alpha, d*F(-1, d))
    require(ball == (-q, -1), "ball volume")
    tail = d+alpha-(mutation == "weaken spatial decay")
    kernel = (q, tail/d)
    # Two kernels, volume, killing factor b, time b^-1, b^beta, layer width b.
    factors = [kernel, kernel, ball, (1, 0), (-1, 0), (-1, 1), (1, 0)]
    total = tuple(map(sum, zip(*factors)))
    rate = 1+2*alpha/d
    require(total == (q, 1+rate), "rank power")
    # Strip l_gamma from the two terms in the convexity argument.
    for gamma in range(2, 15):
        first = F(2**(gamma-1), 2**(gamma+1))
        required = (F(1, 2)-first)/2**(gamma-1)
        require(first == F(1, 4) and required == F(1, 2**(gamma+1)),
                "rank mass")


def example(mutation=""):
    _, _, c = constants(1, F(1, 2), mutation)
    gamma = 10**(87 if mutation == "lower example" else 88)
    require(F(1, 2) >= c/(gamma-1), "example margin")
    return 1+2*c


def controls():
    trials = (
        (example, "double stable lower bound", "stable kernel"),
        (example, "oversize disk", "complex radius"),
        (example, "short Fourier decay", "Fourier integrability"),
        (example, "omit one outer kernel", "relative error budget"),
        (example, "lower example", "example margin"),
        (lambda x: extension(12, x), "drop last Taylor term", "Taylor matching"),
        (lambda x: duhamel(5, x), "flip second insertion", "Duhamel identity"),
        (lambda x: time_splits(48, x), "extra time step", "comparison time"),
        (lambda x: phase(F(3, 2), x), "wrong density exponent", "phase recursion"),
        (lambda x: deficit_powers(3, F(1, 4), x), "weaken spatial decay", "rank power"),
        (cap_test, "swap level sets", "cap variation"),
    )
    for routine, mutation, reason in trials:
        try:
            routine(mutation)
        except Rejected as error:
            require(str(error) == reason, "unexpected reason for "+mutation)
            print("REJECTED", mutation, "->", reason)
        else:
            raise RuntimeError("surviving mutation "+mutation)
    return len(trials)


def main():
    print("PC-003297 | exact finite arithmetic checks | Partial Result")
    dimensions = (1, 2, 3, 4, 8)
    orders = (F(1, 20), F(1, 4), F(1, 3), F(1, 2), F(3, 4), F(99, 100))
    for d in dimensions:
        for s in orders:
            k, m, _ = constants(d, s)
            phase(d/(2*s))
            deficit_powers(d, s)
        extension(k)
        time_splits(m)
    print("PASS 30 rational parameter pairs, kernel and Fourier budgets, phase recursion")
    print("PASS deficit scaling, rank exponent and rank mass checks")
    print("PASS extension jets and time splittings for dimensions 1, 2, 3, 4, 8")
    for n in range(1, 17):
        duhamel(n)
    print("PASS noncommuting Duhamel coefficients through order 16")
    cap_test()
    print("PASS 12 exact cap variation integrals")
    threshold = example()
    require(10**87 < threshold < 10**88, "example bracket")
    print("PASS d=1 s=1/2 threshold 1+2C =", threshold)
    print("PASS gamma >= 10^88 gives C/(gamma-1) < 1/2 in this example")
    count = controls()
    print("PASS", count, "negative controls rejected for the intended reasons")
    print("Analytic estimates and infinite-dimensional arguments require review of proof.md.")


if __name__ == "__main__":
    main()
