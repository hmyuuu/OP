"""Finite checks for PC-12465. Python 3.8+, standard library, no input or network.

All arithmetic is integer, rational, or outward-rounded rational interval
arithmetic. Infinite limits and the conditional QCD hypotheses are outside
the scope of this program. A mutation counts only at its intended check.
"""
from fractions import Fraction as F
from math import factorial, prod


class CheckFailure(Exception):
    pass


def require(condition, label):
    if not condition:
        raise CheckFailure(label)


def blade(word):
    """Multiply Euclidean gamma words by inserting into a sorted blade."""
    sign, indices = 1, []
    for i in word:
        if sum(j > i for j in indices) % 2:
            sign = -sign
        if i in indices:
            indices.remove(i)
        else:
            indices.append(i)
            indices.sort()
    return sign, tuple(indices)


def clifford_and_matching(variant=""):
    for i in range(1, 5):
        for j in range(1, 5):
            a, b = blade((i, j)), blade((j, i))
            require(a[1] == b[1] and a[0] + b[0] == 2 * (i == j),
                    "Clifford relations")
    vertices = {1: (1, 3), 4: (4, 3)}
    if variant == "wrong_plane":
        vertices[4] = (4, 2)
    signs = {}
    for a, vertex in vertices.items():
        require(blade((3,) + vertex[::-1] + (3,)) == blade(vertex),
                "screening reflection")
        signs[a] = []
        for i in range(1, 5):
            sign, axis = blade(vertex + (i,) + vertex)
            require(axis == (i,), "diagonal action")
            signs[a].append(sign)
            for j in range(1, 5):
                s, trace_blade = blade(vertex + (i,) + vertex + (j,))
                trace = 0 if trace_blade else 4*s
                require(trace == 4*sign*(i == j), "loop trace")
        # Mixed-propagator contraction. Eliminate 1 by sum p_i^2/E^2=1.
        require(all(signs[a][2] + signs[a][i-1] == 2*(i == a)
                    for i in (1, 2, 4)), "mixed propagator")
    require(signs == {1: [1, -1, 1, -1], 4: [-1, -1, 1, 1]}, "tensor signs")
    # Fourier coefficient of each independent t_mu, in units Q^(-2).
    order = (1, 4) if variant == "reversed" else (4, 1)
    coeff = [-2 * (signs[order[0]][j] - signs[order[1]][j]) *
             (1 - 2*(j == 2)) for j in range(4)]
    require(sum(coeff) == 0, "trace projection")
    require(coeff == [4, 0, 0, -4], "polarization order")
    t = [F(1, 4)]*3 + [F(-3, 4)]
    require(sum(x*y for x, y in zip(coeff, t)) == 4, "enthalpy matching")
    kernel_mass = F(2-1, 2)  # integral of (cos(t)-cos(2t))/(pi*t^2)
    require(coeff[0]*kernel_mass == 2, "Fourier increment")


def renormalization(variant=""):
    nc, nf, tf = 3, 2, F(1, 2)
    cf = F(nc*nc-1, 2*nc)
    beta0 = (11*nc-4*nf*tf)/3
    require(beta0 == F(29, 3), "beta function")
    a, b = 4*cf, 2*nf*tf
    matrix = ((-a, b), (a, -b if variant != "leak" else b))
    require(all(sum(column) == 0 for column in zip(*matrix)), "stress conservation")
    kappa = (a if variant == "gluon" else b)/(a+b)
    eta = 2*(a+b)/(3*beta0)
    delta = (1 if variant == "single" else 2)*F(8, 3)/(2*beta0)
    for row in matrix:
        require(row[0]*kappa + row[1]*(1-kappa) == 0, "fixed fraction")
    require((kappa, eta, delta) == (F(3, 11), F(44, 87), F(8, 29)),
            "two-current running")
    require(0 < delta < eta < 1 and 1-delta == F(21, 29), "scale hierarchy")
    require(2*kappa == F(6, 11) and 2*kappa*delta == F(48, 319),
            "latent heat bound")
    # Choose a=(101/100)^87 so that both a^eta and a^delta are exact.
    root = F(101, 100)
    power = 87*eta
    require(power.denominator == 1, "rational test scale")
    factor = root**int(power)
    w, correction = F(29, 31), F(-1, 7)
    scaled = w + correction/factor
    require((factor*scaled-(w+correction))/(factor-1) == w,
            "two-scale cancellation")


def matsubara(variant=""):
    # H(x)*sinh(x)=1. Solve triangular equations for H through x^9.
    h = {}
    for n in range(0, 11, 2):
        h[n-1] = F(n == 0) - sum(h[j]*F(1, factorial(n-j)) for j in h)
    require(h[-1] == 1 and h[1] == F(-1, 6) and h[3] == F(7, 360),
            "odd frequencies")
    # Integrate (E^2-c*u^2)*exp(-x*E) from |u| to infinity.
    c = 2 if variant == "angular" else 3
    terms = {r-3: ((1-c)*r*(r-1)-2*r+2)*v for r, v in h.items()}
    require(terms[-4] == terms[-2] == 0, "Matsubara poles")
    # Independent ideal-gas normalization after stripping pi^2*Nc*Nf*T^4.
    energy = 2*factorial(3)*(1-F(1, 2**3))/90
    require(-terms[0] == 2*F(4, 3)*energy == F(14, 45), "free slope")


def filter_coefficients(k, r):
    rates = [j**r for j in range(1, k+1)]
    coeff = [prod(F(i, i-j) for i in rates if i != j) for j in rates]
    return rates, coeff


def filter_identities(variant=""):
    for r in (3, 4, 5):
        for k in range(1, 19):
            rates, coeff = filter_coefficients(k, r)
            if k == 9 and r == 4 and variant == "residues":
                coeff[0] += F(1, 1024)
                coeff[1] -= F(1, 1024)
            require(sum(coeff) == 1, "partition of unity")
            for n in range(1, k):
                require(sum(a*i**n for a, i in zip(coeff, rates)) == 0,
                        "flatness moments")
            require(sum(a*(-i)**k for a, i in zip(coeff, rates)) ==
                    -factorial(k)**r, "simplex coefficient")
            # Same-denominator polynomial identity. Degree <= k-1 after
            # multiplying by prod(s+rate), so k distinct tests suffice.
            for s in range(1, k+1):
                require(sum(a*F(j, s+j) for a, j in zip(coeff, rates)) ==
                        prod(F(j, s+j) for j in rates), "convolution residues")
            _, quadratic = filter_coefficients(k, 2)
            for j, (a, q) in enumerate(zip(coeff, quadratic), start=1):
                qbound = F(2*factorial(k)**2, factorial(k-j)*factorial(k+j))
                require(abs(q) == qbound <= 2, "quadratic weights")
                require(abs(a)*2**((r-2)*(j//2)) <= qbound,
                        "geometric weights")


# Bounds in units of 2^(-160). Division rounds out at every squaring.
UNIT = 1 << 160


def exp_minus(x):
    require(x >= 0, "positive exponential argument")
    shifts = 0
    while x > F(1, 4):
        x /= 2
        shifts += 1
    term = total = F(1)
    for j in range(1, 36):
        term *= -x/j
        total += term
    # Alternating, decreasing terms. Orders 35 and 36 bracket exp(-x).
    lo = (total*UNIT).__floor__()
    hi = ((total-term*x/36)*UNIT).__ceil__()
    for _ in range(shifts):
        lo, hi = lo*lo//UNIT, (hi*hi + UNIT-1)//UNIT
    require(0 <= lo <= hi <= UNIT, "exponential interval")
    return F(lo, UNIT), F(hi, UNIT)


def filter_box(t, rates, coeff):
    lo, hi = F(0), F(0)
    for j, a in zip(rates, coeff):
        x = j*t
        l1, h1 = exp_minus(x)
        l2, h2 = exp_minus(2*x)
        left, right = a*(l1-h2)/x, a*(h1-l2)/x
        lo, hi = lo+min(left, right), hi+max(left, right)
    return lo, hi


def interval_filter(variant=""):
    rates, a = filter_coefficients(12, 3)
    if variant == "absolute":
        a = list(map(abs, a))
    # Three distinct positions relative to one moving band.
    low, high = F(1, 4096), F(32)
    p, q = filter_box(low, rates, a)
    require(1 - factorial(12)**2*(2*low)**12 <= p <= q <= 1, "flat end")
    m, n = filter_box(F(1), rates, a)
    s, t = filter_box(high, rates, a)
    require(0 < s <= t < F(1, 10**12) < m <= n < p, "monotone intervals")
    require(p-t > 1-F(1, 10**12) and q-s <= 1, "band weight")
    require(max(q-p, n-m, t-s) < F(1, 10**36), "interval precision")


def solve(matrix, rhs):
    n = len(rhs)
    a = [list(map(F, row)) + [F(x)] for row, x in zip(matrix, rhs)]
    for i in range(n):
        pivots = [j for j in range(i, n) if a[j][i]]
        require(pivots, "independent samples")
        j = pivots[0]
        a[i], a[j] = a[j], a[i]
        a[i] = [x/a[i][i] for x in a[i]]
        for j in range(n):
            if i != j:
                a[j] = [x-a[j][i]*y for x, y in zip(a[j], a[i])]
    return [row[-1] for row in a]


def cancellation(variant=""):
    # Finite example of the compensation step in section 7.
    # Use x=exp(-z) rational so the exact sampling matrix is rational.
    samples = [F(1, 2), F(1, 3), F(2, 5), F(3, 4)]
    masses = [2, 3, 4, 5, 6]
    upper = [19, 37]
    tail = [F(1, 19), F(1, 74)]
    matrix = [masses] + [[x**m for m in masses] for x in samples]
    rhs = [F(3, 5)] + [-sum(w*x**m for w, m in zip(tail, upper)) for x in samples]
    adjust = solve(matrix, rhs)
    if variant == "atom":
        adjust[2] += F(1, 997)
    change = adjust + tail
    poles = masses + upper
    base = [1+3*abs(a) for a in adjust] + [F(0), F(0)]
    shifted = [b+3*w for b, w in zip(base, change)]
    require(min(shifted) >= 0 and min(base) >= 0, "positive measures")
    for x in samples:
        require(sum((s-b)*x**m for s, b, m in zip(shifted, base, poles)) == 0,
                "sample invisibility")
    require(sum(w*m for w, m in zip(change, poles)) == F(21, 10),
            "compensated moment")


def divided_differences(variant=""):
    nodes = [F(16+i*i, 17) for i in range(11)]
    for n in range(len(nodes)):
        xs = nodes[:n+1]
        coeff = [1/prod((x-y for y in xs if x != y), start=F(1)) for x in xs]
        if variant == "node" and n == 5:
            coeff[-1] = -coeff[-1]
        for p in range(n+1):
            require(sum(a*x**p for a, x in zip(coeff, xs)) == int(p == n),
                    "divided differences")
    # Kink at T=2. Check the right-minus-left enthalpy jump for a test slope.
    star, slope = F(2), F(3, 7)
    w_left = 4*star**4
    w_right = star*(4*star**3+slope)
    require((w_right-w_left)*F(48, 319) == F(288, 2233), "phase jump")


def table_check(variant=""):
    # arXiv:2501.12675v4 Table III, 32^3, am=0.00500, T>165 MeV.
    # Tuples contain Nt, T, printed (A-X_t), printed error.
    rows = [(14, 189, -315, 127), (12, 220, -252, 112),
            (10, 264, -100, 28), (8, 330, -56, 26)]
    if variant == "errorbar":
        rows[-1] = (8, 330, -56, 25)
    data = [(t, -d, s) for _, t, d, s in rows]
    require([F(x, t) for t, x, _ in data] ==
            [F(5, 3), F(63, 55), F(25, 66), F(28, 165)], "mass ratios")
    q, left, right = max((F(x*v-y*t, s*v+u*t), t, v)
                         for t, x, s in data for v, y, u in data)
    require((q, left, right) == (F(15561, 7804), 189, 330), "interval optimum")
    lower = max((x-q*s)/t for t, x, s in data)
    upper = min((x+q*s)/t for t, x, s in data)
    require(lower == upper == F(7651, 23412), "interval witness")
    require(max(abs(x-t*lower)/s for t, x, s in data) == q, "primal residual")
    require(max(F(x, s) for t, x, s in data) == F(25, 7), "zero residual")


CHECKS = [
    (clifford_and_matching, "Clifford signs, reflection, loop trace, Fourier coefficient 4"),
    (renormalization, "kappa=3/11 eta=44/87 delta=8/29 slope=6/11 band=48/319"),
    (matsubara, "free slope / (Nc Nf pi^2 T^4) = 14/45"),
    (filter_identities, "54 filters (r=3,4,5 and k=1..18), moments and residues"),
    (interval_filter, "outward intervals for P_12 at 1/4096, 1, 32 (r=3)"),
    (cancellation, "positive atomic compensation at 4 exact Laplace samples"),
    (divided_differences, "divided differences through order 10 and pressure kink"),
    (table_check, "Table III boxes: q=15561/7804 r=7651/23412 q(0)=25/7"),
]

MUTATIONS = [
    (clifford_and_matching, "wrong_plane", "screening reflection"),
    (clifford_and_matching, "reversed", "polarization order"),
    (renormalization, "leak", "stress conservation"),
    (renormalization, "gluon", "fixed fraction"),
    (renormalization, "single", "two-current running"),
    (matsubara, "angular", "Matsubara poles"),
    (filter_identities, "residues", "flatness moments"),
    (interval_filter, "absolute", "flat end"),
    (cancellation, "atom", "sample invisibility"),
    (divided_differences, "node", "divided differences"),
    (table_check, "errorbar", "interval optimum"),
]


def main():
    print("PC-12465 | Partial Result | exact finite checks")
    for test, description in CHECKS:
        test()
        print("PASS", description)
    for test, mutation, expected in MUTATIONS:
        try:
            test(mutation)
        except CheckFailure as exc:
            require(str(exc) == expected, "unexpected rejection: " + mutation)
            print("REJECT", mutation, "-", expected)
        else:
            raise CheckFailure("mutation survived: " + mutation)
    print("PASS", len(CHECKS), "groups,", len(MUTATIONS), "negative controls rejected")
    print("No test of nonperturbative QCD inputs or of the existence of T_*.")


if __name__ == "__main__":
    main()
