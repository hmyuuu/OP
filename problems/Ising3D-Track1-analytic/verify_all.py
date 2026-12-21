"""Exact checks for the Track 1 spherical-spin identities. No external files."""
import sys

if not __debug__ or sys.flags.optimize:
    raise SystemExit("REFUSED: run without -O or -OO")

import os
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, factorial

for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[var] = "1"


class Failure(Exception):
    pass


def require(ok, detail):
    if not ok:
        raise Failure(detail)


def reject(label, operation):
    try:
        operation()
    except Failure as exc:
        print("EXPECTED REJECTION |", label, "|", exc)
        return
    raise Failure("negative control survived: " + label)


def wick(n):
    if n % 2:
        return 0
    return factorial(n) // (2**(n//2) * factorial(n//2))


# Free 2 x 2 x 2 box. Coupling is specified by exp(J) = 2.
# It is an algebraic test fixture with no critical-temperature input.
N = 8
EDGES = [(x, x ^ d) for x in range(N) for d in (1, 2, 4) if x < (x ^ d)]
BONDS = [(1 << x) | (1 << y) for x, y in EDGES]
PROFILES = ((1,)*8, (0, 1, 2, 1, 1, 2, 1, 0))


def spin_table():
    rows = []
    for spins in product((-1, 1), repeat=N):
        weight = 1
        for i, j in EDGES:
            weight *= 8 if spins[i] == spins[j] else 2
        rows.append((spins, weight))
    return rows


def high_temperature():
    # 4 cosh J = 5 and 4 sinh J = 3.
    z = [0]*(1 << N)
    z[0] = 1
    for edge in BONDS:
        z = [5*z[x] + 3*z[x ^ edge] for x in range(1 << N)]
    return z


def all_spin_correlations(rows, z):
    for mask, exact in enumerate(z):
        total = 0
        for spins, weight in rows:
            sign = 1
            for i in range(N):
                if mask & (1 << i):
                    sign *= spins[i]
            total += weight*sign
        require(total == (exact << N), "spin/current source sum")

    @lru_cache(None)
    def wick_bound(mask):
        if not mask:
            return F(1)
        start = mask & -mask
        rest = mask ^ start
        total = F(0)
        while rest:
            bit = rest & -rest
            rest ^= bit
            total += F(z[bit | start], z[0])*wick_bound(mask ^ start ^ bit)
        return total

    for mask, weight in enumerate(z):
        require(0 <= F(weight, z[0]) <= wick_bound(mask), "pairing majorant")
    print("PASS | cube states, bond sets, source masks | 256 4096 256")


def component_masks(mask):
    parts = [1 << i for i in range(N)]
    for k, (a, b) in enumerate(EDGES):
        if mask & (1 << k):
            united = parts[a] | parts[b]
            for j in range(N):
                if united & (1 << j):
                    parts[j] = united
    return sorted(set(parts))


@lru_cache(None)
def four_marks(w, vertices):
    # Ordered marks with replacement. Multiplicity matters at equal sites.
    count = [0]*(1 << N)
    count[0] = 1
    for _ in range(4):
        new = [0]*(1 << N)
        for mask, n in enumerate(count):
            if n:
                for i, u in enumerate(w):
                    if vertices & (1 << i):
                        new[mask ^ (1 << i)] += u*n
        count = new
    return count


def connected_currents():
    """Compute weighted all-connected sums without the fourth moment formula.

    On each edge, sum two currents before splitting. In units of 1/16
    the empty, positive-even and odd weights are 16,18,30. A nonempty
    edge admits a fair parity bit for the first color. For a graph with c
    components and feasible sources the parity constraint costs 2^(c-N).
    """
    require(len(BONDS) == 12, "not a cube")
    meeting = [0]*len(PROFILES)
    empty = 0
    cases = 0
    for support in range(1 << len(BONDS)):
        parts = component_masks(support)
        # On a fixed support choose which edges have odd total multiplicity.
        states = [(0, 16**(len(BONDS)-support.bit_count()))]
        for j, edge in enumerate(BONDS):
            if support & (1 << j):
                states = [(b ^ flip, mass*factor) for b, mass in states
                          for flip, factor in ((0, 18), (edge, 30))]
        cases += len(states)
        divisor = 1 << (N-len(parts))
        totals = {}
        for b, mass in states:
            totals[b] = totals.get(b, 0)+mass
        require(all(m % divisor == 0 for m in totals.values()), "split multiplicity")
        empty += totals.get(0, 0)//divisor
        for widx, w in enumerate(PROFILES):
            for part in parts:
                # For four endpoints in a single component both color
                # parities are feasible. The total boundary is their XOR.
                marks = four_marks(w, part)
                meeting[widx] += sum(mass*marks[b] for b, mass in totals.items())//divisor
    require(cases == 3**12, "incomplete union enumeration")
    print("PASS | two-current union support and parity patterns |", cases)
    return empty, meeting


def current_identity(hit, z0, m2, m4):
    # m2 and m4 are unnormalized moments in current units.
    require(2*hit == 3*m2*m2-z0*m4, "connected-current identity")


def moments(rows, weights, z0, hit):
    raw = [0]*13
    polynomial = [0]*(sum(weights)+1)
    for spins, mass in rows:
        value = sum(a*x for a, x in zip(weights, spins))
        for k in range(len(raw)):
            raw[k] += mass*value**k
        polynomial[(sum(weights)-value)//2] += mass
    require(all(t % (1 << N) == 0 for t in raw), "wrong moment scale")
    raw = [t >> N for t in raw]
    require(raw[0] == z0 and not any(raw[1::2]), "spin symmetry")
    current_identity(hit, z0, raw[2], raw[4])
    meet = F(hit, raw[2]**2)
    require(0 < meet < 1, "degenerate current experiment")
    m = [F(t, z0) for t in raw]
    normalized = [m[j]/m[2]**(j//2) for j in range(13)]
    require(normalized[4] == 3-2*meet, "binder conversion")
    cumulants = [F(0)]
    for k in range(1, 13):
        cumulants.append(normalized[k]-sum(
            comb(k-1, j-1)*cumulants[j]*normalized[k-j] for j in range(1, k)))
    powers = {k: F((-1)**(k-1)*k, factorial(2*k))*cumulants[2*k]
              for k in range(2, 7)}
    require(6*powers[2] == meet, "zero sum conversion")
    require(15-180*powers[2]+240*powers[3] == normalized[6], "sixth moment")
    require(2*powers[2]**2 <= powers[3] and powers[3]**2 <= powers[2]**3,
            "Lee-Yang norm bounds")
    gap = normalized[6] - 15 + 30*meet
    require(gap >= F(40, 3)*meet**2 and 6*gap**2 <= 1600*meet**3,
            "cubic spectral inequality")
    require(all(powers[i] > 0 for i in powers), "zero powers sign")
    require(all(powers[i]*powers[i+2] >= powers[i+1]**2 for i in (2,3,4)),
            "Hankel minors")
    determinant = (powers[2]*powers[4]*powers[6]+2*powers[3]*powers[4]*powers[5]
                   -powers[4]**3-powers[3]**2*powers[6]-powers[2]*powers[5]**2)
    require(determinant >= 0, "Hankel determinant")
    print("PASS | profile", "".join(map(str, weights)), "| exact meeting probability", meet)
    return raw, polynomial


def trim(p):
    while p and not p[-1]:
        p.pop()
    return p


def remainder(a, b):
    a = a[:]
    while len(a) >= len(b):
        coeff = a[-1]/b[-1]
        shift = len(a)-len(b)
        for i, v in enumerate(b):
            a[shift+i] -= v*coeff
        trim(a)
    return a


def unit_circle(poly):
    # For a reciprocal polynomial of degree 2n, express z^-n P(z)
    # in x = z + z^-1. Count roots strictly between -2 and 2.
    require(poly == poly[::-1] and len(poly)%2 == 1 and poly[0] > 0,
            "fugacity symmetry")
    n = len(poly)//2
    p = [F(poly[n])] + [F(0)]*n
    prev, curr = [2], [0, 1]
    for j in range(1, n+1):
        for k, val in enumerate(curr):
            p[k] += poly[n+j]*val
        nxt = [0]+curr
        for k, val in enumerate(prev):
            nxt[k] -= val
        prev, curr = curr, nxt
    seq = [p, [i*x for i, x in enumerate(p) if i]]
    while True:
        rest = remainder(seq[-2], seq[-1])
        if not rest:
            break
        seq.append([-c for c in rest])

    def variations(x):
        signs = []
        for term in seq:
            value = sum(v*x**i for i, v in enumerate(term))
            if value:
                signs.append(value > 0)
        return sum(a != b for a, b in zip(signs, signs[1:]))

    require(variations(-2)-variations(2) == n, "circle root count")
    for point in (-2, 2):
        require(sum(v*point**i for i, v in enumerate(p)) != 0, "endpoint root")
    print("PASS | unit-circle zeros via rational Sturm chain |", 2*n)



def binomial_tail(alpha, n, multiply_by=1):
    """Bracket T_Y(2n) by comparing 2^alpha with rational endpoints."""
    product_n, odd_sum = F(1), F(0)
    b = F(1)
    for j in range(1, 2*n+1):
        b = b*(alpha+1-j)/j
        new = product_n*(1-alpha/j)
        require(product_n-new == abs(b), "binomial telescoping")
        if j % 2:
            odd_sum += b
        product_n = new
    # 2^alpha T_Y = 2^alpha - 2*odd_sum
    lower = 2*odd_sum + multiply_by*product_n
    upper = 2*odd_sum + multiply_by*product_n*(1+alpha/(2*n+1))
    power = 2**alpha.numerator
    require(lower**alpha.denominator <= power <= upper**alpha.denominator,
            "linear spectral tail normalization")


def leading_coefficients():
    # Independent Wick enumeration by cross-pair number. This checks the
    # single-collision combinatorics on the Gaussian control, not Ising data.
    for p, q in product(range(13), repeat=2):
        moments = [comb(p, i)*comb(q, i)*factorial(i)*wick(p-i)*wick(q-i)
                   for i in range(min(p, q)+1)]
        require(sum(moments) == wick(p+q), "Wick polynomial at coincidence")
        require(sum(i*m for i, m in enumerate(moments)) ==
                (p*q*wick(p+q-2) if p*q else 0), "cross-pair derivative")
        require(-(p+2)*q+2*(p+1)*(q+1)-p*(q+2) == 2,
                "weighted increment identity")
    print("PASS | cross-pair derivatives and weighted increment monomials | 169")


def cutoff(m, alpha, base, radius, ell):
    # L = base^denominator gives exactly L^-alpha = base^-numerator.
    require(m > 0 and 0 < alpha < 1 and base >= 1 and radius >= 1 and ell > 0,
            "invalid cutoff input")
    first = F(2*m*m*radius**(2*m-2), base**alpha.numerator)
    return first if m == 1 else first + F(8*wick(2*m+2*ell), radius**(2*ell))


def radial_checks():
    # Rational examples test the formulas throughout the allowed range.
    # None of these choices estimates a dimension of the critical theory.
    cases = 0
    for a in (F(1, 5), F(2, 5), F(1, 2), F(2, 3), F(4, 5), F(9, 10)):
        for n in (1, 2, 3, 7, 16, 32, 128):
            binomial_tail(a, n)
            cases += 1
            # The upper binomial remainder also fits the m=1 cutoff
            # estimate. Raise the inequality to the rational denominator.
            prod = F(1)
            for i in range(1, 2*n+1):
                prod *= 1-a/i
            num, den = a.numerator, a.denominator
            require((prod*(1+a/(2*n+1)))**den * n**num <= 2**den,
                    "linear finite cutoff")
    print("PASS | rational linear-spectrum remainder checks |", cases)
    reject("double the predicted linear tail", lambda: binomial_tail(F(2, 3), 8, 2))
    leading_coefficients()
    for m in range(1, 7):
        for d in (2, 3, 5, 9):
            a = F(1, d)
            for radius in (2, 4, 8, 16):
                # R=L^(alpha/(2m)), ell=1
                val = cutoff(m, a, radius**(2*m), radius, 1)
                expect = F(2*m*m+(8*wick(2*m+2) if m > 1 else 0), radius**2)
                require(val == expect, "cutoff exponent")
    print("PASS | cutoff specializations | 96")
    reject("endpoint outside integrable cusp regime",
           lambda: cutoff(2, F(1), 4, 2, 1))


def h_values(delta, b):
    u = (2-b)/(2+b)
    v = 1-4*b/(b+2)+4*b/(b+4)
    d = delta
    h1 = d*(4*d-b-2)/(3*(b+2))
    h2 = (d*(d+2)*(d*d-1)/60 + d*d*(d+2)*(d-1)*u/15
          + d*d/4*(1-2*(d+2)/3+(d+2)**2*(1+2*v)/15))
    return h1, h2


def scalar_series(delta, b):
    # Expand each three-point factor as (1-2*x*r+r^2)^(-delta/2).
    # The radial chord moment of order 2k in units of 2 is b/(b+2k).
    u = 1-2*b/(b+2)
    v = 1-4*b/(b+2)+4*b/(b+4)
    angular = {(0, 0): F(1), (0, 2): F(1, 3), (1, 1): u/3,
               (0, 4): F(1, 5), (1, 3): u/5, (2, 2): (1+2*v)/15}
    terms = []
    coeff = F(1)
    for k in range(5):
        for j in range(k+1):
            if 2*k-j <= 4:
                terms.append((2*k-j, j, coeff*comb(k, j)*(-2)**j))
        coeff *= (-delta/2-k)/(k+1)
    values = [F(0)]*5
    for (r, i, c), (s, j, d) in product(terms, repeat=2):
        if r+s <= 4 and (r+s)%2 == 0:
            values[r+s] += c*d*angular[tuple(sorted((i, j)))]
    require(values[0] == 1, "primary normalization")
    return values[2], values[4]


def descendant_check():
    # After clearing (b+2)(b+4), degrees are at most 4 in delta and
    # 2 in b. Equality on this grid therefore proves the identities.
    for i, j in product(range(1, 6), range(1, 4)):
        d, b = F(i), F(j)
        require(scalar_series(d, b) == h_values(d, b), "integrated descendants")
    # On b=4*delta-2 the cleared h2 identity has degree at most six.
    for i in range(1, 8):
        d = F(i, 4)
        h1, h2 = h_values(d, 4*d-2)
        require(h1 == 0 and 10*(2*d+1)*h2 == d*(d-1)*(2*d-1),
                "vanishing first descendant")
    print("PASS | scalar descendant polynomial identities | 15 grid points and 7 specializations")
    d = F(3, 4)
    reject("discard level four when level two vanishes",
           lambda: require(h_values(d, 4*d-2) == (0, 0), "nonzero level-four term"))


def main():
    rows = spin_table()
    z = high_temperature()
    all_spin_correlations(rows, z)
    empty, meetings = connected_currents()
    require(empty == z[0]**2, "empty split normalization")
    for w, hit in zip(PROFILES, meetings):
        raw, poly = moments(rows, w, z[0], hit)
        unit_circle(poly)
    reject("erase a connected configuration",
           lambda: current_identity(meetings[-1]-1, z[0], raw[2], raw[4]))
    reject("wrong factor in the switching formula",
           lambda: current_identity(2*meetings[-1], z[0], raw[2], raw[4]))
    reject("antiferromagnetic test polynomial", lambda: unit_circle([1, 4, 1]))
    radial_checks()
    descendant_check()
    print("PASS | all exact finite checks and six expected rejections")
    print("Scope: no test of the continuum construction or estimate of critical data.")


if __name__ == "__main__":
    main()

