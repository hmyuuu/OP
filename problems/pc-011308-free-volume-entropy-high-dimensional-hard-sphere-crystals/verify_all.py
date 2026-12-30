"""Finite certificates for PC-11308. Python 3, standard library, exact rationals."""
from fractions import Fraction as Q
from itertools import product
from math import comb

D = 10**9
R0 = Q(24, 25)
C0 = Q(527, 1152)
ALPHA = Q(62290, 10**6)
BETA = Q(62288, 10**6)
B0 = Q("1.320395")
B = Q("1.3204")
GAMMA = Q(3, 10**6)
ROWS = (
    ("0", "1.01501"), ("0.01", "1.023"), ("0.05", "1.0598"),
    ("0.10", "1.1194"), ("0.15", "1.2056"), ("0.20", "1.355"),
    ("0.22", "1.4645"), ("0.23", "1.552"), ("0.24", "1.721"),
    ("0.242", "1.807"),
)


class Rejected(Exception):
    pass


def require(test, name):
    if not test:
        raise Rejected(name)


def log_small(x):
    """Outward enclosure from 40 terms of the atanh series on [1,2]."""
    require(1 <= x <= 2, "log domain")
    z = (x-1)/(x+1)
    power, lo = z, Q(0)
    for j in range(40):
        lo += 2*power/(2*j+1)
        power *= z*z
    return lo, lo + 2*power/(81*(1-z*z))


def log_bounds(x):
    x = Q(x)
    require(x > 0, "positive log input")
    k = 0
    while x < 1:
        x *= 2
        k -= 1
    while x > 2:
        x /= 2
        k += 1
    a, b = log_small(x)
    l, h = log_small(Q(2))
    lo, hi = a + min(k*l, k*h), b + max(k*l, k*h)
    require(0 <= hi-lo < Q(1, 10**32), "log precision")
    return lo, hi


def geometry(factor=4):
    # Polynomial identities by tensor interpolation. Evaluation sets have
    # more points in each coordinate than the separate polynomial degrees.
    for s2, v, t2 in product(range(1, 4), repeat=3):
        require(4*s2*v - (s2+v-t2)**2 == 4*t2*v - (s2-t2-v)**2,
                "lens identity")
    # Variables e, a=A^2, u. Separate degrees <= 2, 2, 3 after clearing
    # the denominator 4a. Evaluate the two branches as polynomials.
    for e, a, u in product(range(3), range(1, 4), range(4)):
        t, y = 1-e, 4*a*u-1
        h = 2-e*(1+factor*a*u)
        require(1-t*t-4*a*e*e*u == e*h, "curvature numerator")
        require((1-u)*(16*a*t*t*u-h*h) ==
                (1-u)*(4*t*y-e*e*y*y), "curvature expansion")
        require(t*y-4*a*u*t*t == t*(4*a*e*u-1), "second branch")
        require((4*a-1)**2 - 16*a*(1-u)*y == (8*a*u-4*a-1)**2,
                "quadratic maximum")


def spectral(beta=BETA, size=D):
    require(1-1/(2*R0**2) == C0 and 0 < R0 < 1, "cap cosine")
    # x^4 (1-x)^4 = (1+x^2) Q(x) - 4. Integrating gives 22/7 - pi.
    poly = (4, 0, -4, 0, 5, -4, 1)
    coeff = [0]*9
    for j, a in enumerate(poly):
        coeff[j] += a
        coeff[j+2] += a
    coeff[0] -= 4
    require(coeff == [0, 0, 0, 0, 1, -4, 6, -4, 1], "pi integral")
    require(sum(Q(v, i+1) for i, v in enumerate(poly)) == Q(22, 7)
            and Q(22, 7)**2 < 10, "pi bound")
    require((ALPHA-beta)*size >= 1000 and beta > 0, "block length")
    half = beta*(1+beta)/(1+2*beta)**2
    cosine = 1-Q(5, 10**6)
    require(1-Q(10, 2*1001**2) > cosine > 0, "sine test")
    require(4*half*cosine**2 > (C0+Q(1, 10**6))**2, "eigenvalue gap")
    # Difference of binomials in h_i, factored by (n+i-3)!/(i! (n-1)!).
    # Check squared recurrences by tensor interpolation after clearing
    # denominators. Individual degrees in i,n are at most 7.
    for i, n in product(range(8), range(4, 12)):
        a = n+2*i-2
        diff = (n+i-1)*(n+i-2)-i*(i-1)
        next_diff = (n+i)*(n+i-1)-(i+1)*i
        up, down = next_diff*(n+i-2), diff*(i+1)
        edge = (i+1)*(n+i-2)
        require(edge*up*a*a == (n+i-2)**2*down*a*(a+2),
                "upper recurrence")
        require(edge*down*(a+2)**2 == (i+1)**2*up*a*(a+2),
                "lower recurrence")
        require((n+i-2)+i == a, "diagonal evaluation")
        d = n-1
        require((i+1)*(n+i-2) == i*(i+d)+d-1 and
                a*(a+2) == (2*i+d)**2-1, "edge reduction")
    # Independent dimension calculation against actual binomial differences.
    for n in (5, 9, 25, 101, size+1):
        def h(i):
            return comb(n+i-1, i) - (comb(n+i-3, i-2) if i >= 2 else 0)
        for i in range(20):
            b2 = Q((i+1)*(n+i-2), (n+2*i-2)*(n+2*i))
            require(b2*Q(h(i+1), h(i)) == Q(n+i-2, n+2*i-2)**2,
                    "dimension ratio up")
            require(b2*Q(h(i), h(i+1)) == Q(i+1, n+2*i)**2,
                    "dimension ratio down")


def code_rate(alpha=ALPHA):
    require(0 < alpha < 1, "degree cutoff")
    gap = (log_bounds(B0*R0)[0] - (1+alpha)*log_bounds(1+alpha)[1]
           + alpha*log_bounds(alpha)[0])
    require(gap > Q(37, 10**7), "code rate")


def load(base=B, size=D):
    require(size >= 8, "local lemma range")
    require(B0/base < 1-GAMMA, "shell margin")
    require(Q(5, size) < GAMMA, "load derivative")
    h = (log_bounds(128*10**6*B0**3)[1] + 5*log_bounds(size)[1]
         - GAMMA*(size-3))
    require(h < 0, "incident load")
    # Affine shell prefactor, tested at its left endpoint and in slope.
    require(8+Q(7, 3)*(4-3) <= 16 and Q(7, 3) < 4, "summed shells")
    require(Q(8)*16*10**6 == 128*10**6, "load constant")
    require(4*Q(1, 8) <= Q(1, 2), "avoidance product")


def bernstein_positive(f, lo, hi, depth=0):
    """Enclose a polynomial of degree <= 3 by the convex hull of its controls."""
    a, b, c, d = (f(lo + (hi-lo)*Q(j, 3)) for j in range(4))
    require(min(a, b, c, d) > 0, "collision margin")
    # 27*b = 8*a + 12*p + 6*q + d, similarly with reversed controls.
    s, t = 27*b-8*a-d, 27*c-a-8*d
    p, q = (2*s-t)/18, (2*t-s)/18
    if min(p, q) > 0:
        return 1, depth
    require(depth < 20, "inconclusive cubic")
    mid = (lo+hi)/2
    u, j = bernstein_positive(f, lo, mid, depth+1)
    v, k = bernstein_positive(f, mid, hi, depth+1)
    return u+v, max(j, k)


def row(e, a, base=B):
    require(0 <= e < 1 and a > Q(1, 2), "row domain")
    require(2*e*a < 1, "assignment disjointness")
    split = min(Q(1), (2-e)/(4*e*a*a)) if e else Q(1)
    def margin(u, active):
        term = 2-e*(1+4*a*a*u) if active else Q(0)
        return 1 - base**2*4*(1-u)*((1-e)**2*u-term**2/(16*a*a))
    count, depth = bernstein_positive(lambda u: margin(u, True), Q(0), split)
    if split < 1:
        require(margin(split, True) == margin(split, False), "branch continuity")
        k, j = bernstein_positive(lambda u: margin(u, False), split, Q(1))
        count, depth = count+k, max(depth, j)
    return count, depth


def contact(pin=Q(1, 4)):
    require(0 < pin <= Q(1, 2), "pinned pair")
    # For z=A^(-2) in [0,4], (1-z/4)^2 - [1-(1-pin)^2*z]
    # is z times an affine expression with nonnegative slope.
    require((1-pin)**2 >= Q(1, 2), "mixed projection")
    # tau <= 1/64 < J(1/2) and the simple Gaussian tail constants.
    require(Q(2, 128) <= Q(1, 64) < (log_bounds(2)[0]-Q(1, 2))/2,
            "Gaussian margin")
    require(Q(2, 128) <= Q(1, 2), "log tail")
    require(Q(4**2, 4) > 2, "annulus loss")


def close_bound(claim=Q("1.015")):
    a = Q(ROWS[0][1])
    require(B*(1-1/(4*a*a)) < 1, "tangent limit")
    require(a*(1-(1+Q(2, D))/D) > claim, "normalization loss")


def negative_controls():
    # The same routines must reject each mutation for the designated reason.
    cases = (
        ("drop transverse factor", lambda: geometry(2), "curvature numerator"),
        ("short spectral block", lambda: spectral(size=10**7), "block length"),
        ("smaller edge parameter", lambda: spectral(Q("0.06228")), "eigenvalue gap"),
        ("higher polynomial degree", lambda: code_rate(Q("0.0624")), "code rate"),
        ("shrink shell base", lambda: load(B0), "shell margin"),
        ("too small dimension", lambda: load(size=10**7), "incident load"),
        ("inflate tangent radius", lambda: row(Q(0), Q("1.016")), "collision margin"),
        ("inflate curved radius", lambda: row(Q(".24"), Q("1.75")), "collision margin"),
        ("overlapping assignments", lambda: row(Q(".25"), Q(2)), "assignment disjointness"),
        ("loose exceptional sites", lambda: contact(Q(1, 2)), "mixed projection"),
        ("omit finite loss", lambda: close_bound(Q("1.01501")), "normalization loss"),
    )
    for name, run, reason in cases:
        try:
            run()
        except Rejected as error:
            require(str(error) == reason, "unexpected rejection for "+name)
            print("REJECT", name, "-", reason)
        else:
            raise Rejected("mutation survived: "+name)
    return len(cases)


def main():
    print("PC-11308 | exact rational finite certificates")
    geometry()
    print("PASS lens, both curvature branches, and tangent maximum")
    spectral()
    code_rate()
    print("PASS spherical code: block 1000, gap > 1/10^6, log slack > 37/10^7")
    load()
    print("PASS incident probability sum < 1/d for d >= 1000000000")
    for gap, radius in ROWS:
        count, depth = row(Q(gap), Q(radius))
        print(f"PASS e0={gap} A={radius} cubic pieces={count} depth={depth}")
    contact()
    close_bound()
    print("PASS projection and Gaussian margins, a_d > 1.015 at stated dimensions")
    n = negative_controls()
    print(f"PASS all {len(ROWS)} rows and {n} expected rejections")
    print("Scope: finite inequalities only. The limiting arguments are in proof.md.")


if __name__ == "__main__":
    main()

