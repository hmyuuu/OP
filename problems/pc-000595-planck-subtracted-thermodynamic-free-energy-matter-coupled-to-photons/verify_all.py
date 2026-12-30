"""PC-595 finite proof audit. No input files, network, randomness or floating point.

The analytic limit arguments are in proof.md. This checks their finite algebra,
the explicit separation certificate and deliberate mutations of the formulas.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations, product
from math import gcd


class Failure(Exception):
    pass


def require(ok, test):
    if not ok:
        raise Failure(test)


def prime_base(d):
    """Prime p if d is a positive power of p, otherwise 0."""
    if d == 1:
        return 0
    f = 2
    while f*f <= d and d % f:
        f += 1
    if f*f > d:
        return d
    while d % f == 0:
        d //= f
    return f if d == 1 else 0


def rational_shells(den):
    # Minimal common denominator iff the four integers have gcd one.
    for i, j, k in combinations_with_replacement(range(den, 200*den+1), 3):
        if gcd(gcd(i, j), gcd(k, den)) == 1:
            yield (F(i, den), F(j, den), F(k, den))


def assigned_shells(count):
    primes = []
    k = 2
    while len(primes) < count:
        if prime_base(k) == k:
            primes.append(k)
        k += 1
    triples = [(F(200),)*3, (F(1),)*3]
    den = 1
    while len(triples) < count:
        for t in rational_shells(den):
            triples.append(t)
            if len(triples) == count:
                break
        den += 1
    return dict(zip(primes, triples))


def sampling(mutation):
    shapes = assigned_shells(206)
    require([shapes[p] for p in (2, 3, 5, 7)] ==
            [(200,)*3, (1,)*3, (1, 1, 1), (1, 1, 2)], "shell assignments")
    require(list(shapes.values())[201:204] ==
            [(1, 1, 200), (1, 2, 2), (1, 2, 3)], "ordering")
    require(next(rational_shells(2)) == (1, 1, F(3, 2)), "least denominator")
    for den in range(2, 11):
        first = next(rational_shells(den))
        require(first == (1, 1, 1+F(1, den)), "first triple")
    a, c, d = list(shapes.values())[203]
    for r in (F(1), F(3, 2), F(2), F(5, 2), F(3), F(4)):
        inside = (r <= a or c <= r <= d)
        if mutation == "filled-gap":
            inside = r <= d
        require(inside == (r in (1, 2, F(5, 2), 3)), "separate shell")
    require(all(prime_base(d) == 0 for d in (1, 6, 10, 12, 18, 35)), "mixed denominators")
    checks = 0
    norms = {i*i+j*j+k*k for i, j, k in product(range(9), repeat=3)} - {0}
    for p in (2, 3, 5, 7, 11, 13):
        for j in range(1, 6):
            size2 = p**(2*j)
            for norm in sorted(norms | {size2, size2*p, size2//p, size2+1}):
                frac = F(norm, size2)
                d = frac.numerator if mutation == "numerator" else frac.denominator
                tag = prime_base(d)
                # Independent criterion on the original integer norm.
                expected = 0 if norm % size2 == 0 else p
                require(tag == expected, "prime-power sampling")
                require(shapes.get(tag, shapes[2]) == (shapes[2] if expected == 0 else shapes[p]),
                        "sampled triple")
                checks += 1
    # A direct yes/no witness for the same scaled norm on the two families.
    for prime, expected in ((2, True), (3, False)):
        for j in range(1, 9):
            L = prime**j
            normalized = F((L-1)**2, L**2)
            a, c, d = shapes[prime_base(normalized.denominator)]
            require(a == c == d, "special ball")
            radius = a
            # 6 (L-1)/L < |k| < 8 (L-1)/L.
            require((8*(L-1) <= L*radius if expected else 6*(L-1) >= L*radius),
                    "pointwise shell witness")
    require(1112*6**2 > 200**2, "exceptional sphere bound")
    for j in range(1, 101):
        points = (2*j+1)**3-(2*j-1)**3
        constant = 25 if mutation == "small-shell" else 26
        require(points == 24*j*j+2 and points <= constant*j*j, "infrared shell")
    return checks


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def transpose(A):
    return tuple(zip(*A))


def mul(A, B):
    return tuple(tuple(dot(row, col) for col in transpose(B)) for row in A)


def trace(A):
    return sum(A[i][i] for i in range(len(A)))


def cross_matrix(n):
    x, y, z = n
    return ((0, -z, y), (z, 0, -x), (-y, x, 0))


def geometry(mutation):
    count = 0
    for v in ((1, 0, 0), (1, 2, 2), (2, -3, 6), (0, 3, 4)):
        norm = {1: 1, 9: 3, 49: 7, 25: 5}[dot(v, v)]
        for perm in sorted(set(permutations(v))):
            n = tuple(F(i, norm) for i in perm)
            require(dot(n, n) == 1, "unit direction")
            C = cross_matrix(n)
            fn = 0 if mutation == "longitudinal" else 1
            P = tuple(tuple(F(int(i == j))-fn*n[i]*n[j] for j in range(3))
                      for i in range(3))
            require(mul(C, transpose(C)) == P, "transverse covariance")
            curl = mul(C, C)
            require(mul(curl, transpose(curl)) == P == mul(P, P), "curl covariance")
            require(trace(P) == 2 and dot(curl[2], curl[2]) == 1-n[2]**2, "curl row")
            require(all(dot(n, col) == 0 for col in transpose(P)), "divergence")
            count += 1
    return count


# A Pauli matrix maps each basis spin to another with a phase i**exponent.
def apply_pauli(bits, i, axis):
    old = (bits >> i) & 1
    if axis == 0:
        return bits ^ (1 << i), 0
    if axis == 1:
        return bits ^ (1 << i), 1+2*old
    return bits, 2*old


def cycle_ids(perm):
    ids = {}
    for i in range(len(perm)):
        j = i
        while j not in ids:
            ids[j] = i
            j = perm[j]
    return ids


def spin_traces(mutation):
    count = 0
    for size in range(1, 5):
        for perm in permutations(range(size)):
            ids = cycle_ids(perm)
            dim = 1 << len(set(ids.values()))
            basis = [(x, sum(((x >> i) & 1) << perm[i] for i in range(size)))
                     for x in range(1 << size)]
            require(sum(x == y for x, y in basis) == dim, "spin permutation")
            ops = list(product(range(size), range(3)))
            for j, v in ops:
                once = [(x, *apply_pauli(y, j, v)) for x, y in basis]
                bins = [0]*4
                for x, y, phase in once:
                    if x == y:
                        bins[phase] += 1
                require(bins[0] == bins[2] and bins[1] == bins[3], "one spin insertion")
                for i, u in ops:
                    bins = [0]*4
                    for x, y, phase in once:
                        z, phase2 = apply_pauli(y, i, u)
                        if z == x:
                            bins[(phase+phase2) % 4] += 1
                    same = (i == j) if mutation == "diagonal-only" else ids[i] == ids[j]
                    expected = dim if same and u == v else 0
                    require((bins[0]-bins[2], bins[1]-bins[3]) == (expected, 0),
                            "two spin insertions")
                    count += 1
    return count


def coherent_square(mutation):
    # Exact complex rationals represented by (real part, imaginary part).
    g = F(1, 100)
    r = (F(1, 7), F(5, 3), F(43), F(200))
    gamma = ((F(3), F(4)), (F(-3, 2), F(7)), (F(0), F(-3)), (F(5), F(0)))
    sign = -1 if mutation == "no-conjugate" else 1
    z = [(-g*x/k, sign*g*y/k) for (x, y), k in zip(gamma, r)]
    D = sum(dot(t, t)/k for t, k in zip(gamma, r))
    energy = sum(k*dot(t, t) for k, t in zip(r, z))
    spin = 2*g*sum(x*u-y*v for (x, y), (u, v) in zip(gamma, z))
    require(energy == g*g*D and spin+energy == -g*g*D, "displaced energy")
    # Cauchy via weighted squared minors for a complex linear combination.
    weights = [q for k in r for q in (k, k)]
    field = [F(v) for v in (3, 7, -4, 6, 5, 1, -3, 4)]
    shift = [v for t in z for v in t]
    G = sum(a*a/w for a, w in zip(field, weights))
    slack = G*energy-dot(field, shift)**2
    minors = sum((field[i]*shift[j]*weights[j]-field[j]*shift[i]*weights[i])**2
                 /(weights[i]*weights[j]) for i in range(8) for j in range(i))
    require(slack == minors and slack >= 0, "weighted Cauchy")
    require(2*2**2 == (4 if mutation == "one-orbit" else 8), "two mean-field costs")


def integrate(poly, a, b):
    return sum(F(c, d+1)*(b**(d+1)-a**(d+1)) for d, c in enumerate(poly))


def separation(mutation):
    # All decimals used in the proof are represented as exact rationals.
    pmin, pmax = F(3), F(4)
    g = F(1, 100)
    alpha = g*g
    a, eps, b = F(1, 400), F(1, 10**7), F(200)
    require(alpha < F(1, 98) and alpha**2 < F(39, 40*468), "stability")
    require(F(1, 98)**2 < F(39, 40*468), "generic stability")
    # Truncated positive series for exp(1), plus the elementary 3 < pi < 4.
    require(1+1+F(1, 2) > 2 and (1-eps)*pmin**2/a**2 > 1, "sine tail")
    # Bound coth(r/2) <= 1 + 2/r, total transverse rank two.
    vb = 2/pmin*integrate([0, 0, 2, 1], 0, 1)
    require(vb == F(11, 18) and vb < 1, "low magnetic variance")
    hardy = (alpha**2/eps)*(F(1, 2) if mutation == "hardy" else 1)
    require(eps*hardy >= alpha**2, "Hardy-Young determinant")
    prefactor = 2 * 2**3 * 2**6
    require(prefactor == 2**10, "trace multiplicities")
    upper = 10+3*alpha/2+3*eps*pmax**2/a**2+hardy
    require(upper < 11, "upper bound")
    fmin = 1-3*b*b*a*a/8
    require(fmin == F(29, 32) and fmin > 0, "orbital form factor")
    # In spherical integration dOmega = 2*pi du, u = cos(theta).
    angular = integrate([1, 0, -1], -1, 1)
    if mutation == "isotropic-spin":
        angular = F(2)
    require(angular == F(4, 3), "spin angular integral")
    D = angular/(2*pmax)*integrate([0, 0, 1], 0, b)*fmin**2
    G = 2/pmin*integrate([1], 0, b)
    W = 2/pmin*integrate([2, 1], 0, b)
    require(D == 2*b**3*fmin**2/(9*pmax) and G == 2*b/pmin and
            W == (b*b+4*b)/pmin, "radial normalizations")
    multiplier = 1-8*alpha*G
    require(multiplier > 0, "positive displacement multiplier")
    gain = F(1, 2) if mutation == "half-gain" else F(1)
    lower = alpha*(gain*multiplier*D-2*W)
    require(lower > 25 and lower-upper > 19, "strict separation")
    return lower, upper, lower-upper


def frequency_checks(mutation):
    # Formal polynomial identity in x=r^2 and y=omega^2 certifying
    # w_l |m_l - 1|^2 <= 2/r^3 after clearing positive denominators.
    coefficients = {}
    for i, j in ((1, 0), (0, 1)):
        for a, b in ((2, 0), (0, 1)):
            key = (i+a, j+b)
            coefficients[key] = coefficients.get(key, 0)+1
    coefficients[2, 1] -= 2 if mutation == "double-weight" else 1
    require(coefficients == {(3, 0): 1, (2, 1): 0, (1, 1): 1, (0, 2): 1},
            "frequency polynomial")
    total = 0
    for r in (F(1), F(3, 2), F(10), F(200), F(1000)):
        for omega in (F(-19), F(0), F(7, 5), r, r**2, r**3):
            den = r**4+omega**2
            w = 2*r/(r*r+omega**2)
            mx = r**4/den
            my = r**2*omega/den * (-1 if mutation == "time-sign" else 1)
            require(r**2*mx+omega*my == r**2 and r**2*my-omega*mx == 0,
                    "longitudinal identity")
            err = (mx-1)**2+my**2
            require(err == omega**2/den and w*err <= 2/r**3, "frequency error")
            require(4*r*r/den <= 4/r**2, "endpoint term")
            if omega:
                require(w*err <= 2*r/omega**2, "frequency tail")
            total += 1
    # Coefficient in units of pi times the Coulomb trace.
    bracket = F(1) if mutation == "unit-bracket" else F(2)
    for beta, mass, Z, K in product((F(1), F(1, 7), F(11, 2)),
                                    (F(1), F(7, 3), F(1836)), (1, 2, 7), (1, 3, 17)):
        electron = -F(1, 2)*bracket*beta*2
        spin = F(1, 2)*bracket*beta*2
        nuclear = -F(1, 2)*bracket*beta*2*Z**2/mass
        if mutation == "nuclear-spin":
            nuclear += spin*Z**2/mass
        answer = 4*(Z*K*(electron+spin)+K*nuclear)
        require(electron+spin == 0 and answer == -8*beta*K*Z**2/mass < 0,
                "nuclear remainder")
    return total


def shell_scaling(mutation):
    # Verify the dilation isometry, including Jacobian and curl, with the
    # constant factor 1/(4 pi^2) omitted. omega is a formal real frequency.
    checks = 0
    for a, u, beta, omega in product((F(1, 5), F(1), F(200)),
                                     (F(1, 7), F(1, 2), F(1)),
                                     (F(1), F(19, 3)), (F(0), F(-8), F(97, 2))):
        r = a*u
        weight = 2*r/(beta*(r*r+omega**2))
        jacobian = a**(2 if mutation == "jacobian" else 3)
        scaled = 2*jacobian/(beta*(a*a*u*u+omega**2))
        require(a**3*weight/r == scaled, "ball dilation")
        require(r**2*scaled == a**3*r*weight, "dilated curl")
        checks += 1
    # A shell of width h has volume of first order in h. Divide out 4*pi.
    for b, h in product((F(1), F(93, 2), F(199)), (F(1, 10), F(1, 10**5))):
        val = integrate([0, 0, 1], b, b+h)
        require(val/h == b*b+b*h+h*h/3, "shell derivative")
    return checks


def main():
    print("PC-595 | exact finite audit | mathematical proof in proof.md")
    print("prime-power denominator checks:", sampling(None))
    print("transverse and curl directions:", geometry(None))
    print("two-insertion spin traces through four particles:", spin_traces(None))
    coherent_square(None)
    print("displaced spin energy and two orbital costs: PASS")
    low, high, gap = separation(None)
    print("lower bound at radius 200:", low)
    print("upper bound at radius 1:", high)
    print("certified gap bound:", gap, "> 19")
    print("frequency identities:", frequency_checks(None))
    print("ball dilation identities:", shell_scaling(None))
    print("frequency polynomial and residual -8*pi*beta*K*Z^2*R_C/M: PASS")
    controls = (
        (sampling, "filled-gap", "separate shell"),
        (sampling, "numerator", "prime-power sampling"),
        (sampling, "small-shell", "infrared shell"),
        (geometry, "longitudinal", "transverse covariance"),
        (spin_traces, "diagonal-only", "two spin insertions"),
        (coherent_square, "no-conjugate", "displaced energy"),
        (coherent_square, "one-orbit", "two mean-field costs"),
        (separation, "hardy", "Hardy-Young determinant"),
        (separation, "isotropic-spin", "spin angular integral"),
        (separation, "half-gain", "strict separation"),
        (frequency_checks, "double-weight", "frequency polynomial"),
        (frequency_checks, "time-sign", "longitudinal identity"),
        (frequency_checks, "unit-bracket", "nuclear remainder"),
        (frequency_checks, "nuclear-spin", "nuclear remainder"),
        (shell_scaling, "jacobian", "ball dilation"),
    )
    for test, mutation, reason in controls:
        try:
            test(mutation)
        except Failure as exc:
            require(str(exc) == reason, "unintended rejection for "+mutation)
            print("REJECT", mutation, "|", reason)
        else:
            raise Failure("mutation survived: "+mutation)
    print("PASS |", len(controls), "of", len(controls), "negative controls rejected")
    print("Scope: exact algebra and bounds only. Analytic theorems require review.")


if __name__ == "__main__":
    main()
