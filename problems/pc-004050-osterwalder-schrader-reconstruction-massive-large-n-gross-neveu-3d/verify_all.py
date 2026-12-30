#!/usr/bin/env python3
"""Exact finite checks for PC-4050. No file access, downloads or random draws."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial, prod


class CheckFailure(Exception):
    pass


def require(condition, message):
    if not condition:
        raise CheckFailure(message)


def control(name, function, *args):
    try:
        function(*args)
    except CheckFailure as failure:
        print("REJECT", name, "-", str(failure))
        return 1
    raise CheckFailure("mutation escaped: " + name)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def mm(a, b):
    return [[dot(row, col) for col in zip(*b)] for row in a]


def plus(a, b, scale=1):
    return [[x+scale*y for x, y in zip(ra, rb)] for ra, rb in zip(a, b)]


def identity(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]


def inverse(a):
    n = len(a)
    b = [list(map(F, row)) + unit for row, unit in zip(a, identity(n))]
    for i in range(n):
        j = next(j for j in range(i, n) if b[j][i])
        b[i], b[j] = b[j], b[i]
        b[i] = [x/b[i][i] for x in b[i]]
        for j in range(n):
            if j != i:
                b[j] = [x-b[j][i]*y for x, y in zip(b[j], b[i])]
    return [r[n:] for r in b]


def ldlt(matrix):
    """Symmetric elimination over the rationals, no pivot tolerances."""
    a = [list(map(F, row)) for row in matrix]
    n = len(a)
    require(all(a[i][j] == a[j][i] for i in range(n) for j in range(i)),
            "reflection matrix not Hermitian")
    pivots = []
    for i in range(n):
        p = a[i][i]
        require(p > 0, "nonpositive exact pivot")
        pivots.append(p)
        for j in range(i+1, n):
            if a[j][i]:
                factor = a[j][i]/p
                for k in range(i+1, n):
                    a[j][k] -= factor*a[i][k]
    return pivots


def resolvent(mutation=""):
    d = [[3, 1, -2, 0], [-1, 4, 2, 1], [2, -2, 3, -1], [0, -1, 1, 2]]
    c = inverse(d)
    eye = identity(4)
    for t in (F(1, 11), F(-2, 7), F(3, 19)):
        v = [[t*[2, -1, 4, 3][i] if i == j else F(0) for j in range(4)]
             for i in range(4)]
        r = inverse(plus(d, v))
        require(mm(d, r) == plus(eye, mm(v, r), -1), "left equation")
        require(mm(r, d) == plus(eye, mm(r, v), -1), "right equation")
        both = plus(plus(d, v, 1 if mutation == "contact" else -1),
                    mm(mm(v, r), v))
        require(mm(mm(d, r), d) == both, "two-sided Dirac contact identity")
        expansion = plus(plus(c, mm(mm(c, v), c), -1),
                         mm(mm(mm(mm(c, v), r), v), c))
        require(expansion == r, "second resolvent expansion")


def bubble(mutation=""):
    # A three-dimensional centered periodic grid. Rational profile, spin two.
    grid = tuple(product(range(-1, 2), repeat=3))
    data = {}
    for p in grid:
        chi = (F(1), F(1), F(2, 3), F(0))[dot(p, p)]
        den = dot(p, p) + chi*chi
        v = chi**2/den
        u = tuple(chi*x/den for x in p)
        require(dot(u, u)+v*v == v, "trace/norm relation")
        data[p] = (u, v)
    b = F(1, 7)
    size = len(grid)
    tadpole = 2*sum(v for u, v in data.values())/size
    values = []
    for q in grid:
        loop = square = 0
        for p in grid:
            k = tuple((x+y+1) % 3 - 1 for x, y in zip(p, q))
            u, v = data[p]
            w, z = data[k]
            loop += v*z + (1 if mutation == "sign" else -1)*dot(u, w)
            square += sum((x-y)**2 for x, y in zip(u, w))+(v+z)**2
        val = b+tadpole+2*loop/size
        require(val == b+square/size, "bubble sum of squares")
        require(b <= val <= b+2*tadpole, "precision interval")
        values.append(val)
    return min(values), max(values)


def projections(mutation=""):
    # A real 4 by 4 Euclidean Clifford representation.
    z = [[1, 0], [0, -1]]
    x = [[0, 1], [1, 0]]

    def kron(a, b):
        return [[u*v for u in ra for v in rb] for ra in a for rb in b]

    g0, g1, g2 = kron(z, identity(2)), kron(x, z), kron(x, x)
    # Use the Hermitian Hamiltonian form via a unitary rotation of spatial
    # generators.  If g_j = -i gamma_j gamma_0, then both formulas in
    # (11) are (1 +/- g0/E + (p1*g1+p2*g2)/E)/2.
    for p, q, energy in [(2, 2, 3), (4, 8, 9), (0, 0, 1), (-2, 2, 3)]:
        require(1+p*p+q*q == energy**2, "mass shell")
        for sign in (-1, 1):
            matrix = plus(plus(plus(identity(4), g0, F(sign, energy)),
                               g1, F(p, energy)), g2, F(q, energy))
            div = 3 if mutation == "scale" else 2
            proj = [[entry/div for entry in row] for row in matrix]
            require(mm(proj, proj) == proj, "free projector idempotence")
            require(sum(proj[i][i] for i in range(4)) == 2, "free rank")
            require(proj == list(map(list, zip(*proj))), "free symmetry")


def estimates(mutation=""):
    # Strict slack of the good set, density remainder, tail and graph powers.
    exponent = 25 if mutation == "scale" else 30
    require(F(3, 2)+5 <= 7 and 7 < exponent, "Neumann series scale")
    require(6+3*7-exponent <= -3, "log determinant error bound")
    require(3*7-exponent < 0 and 2*5-1 > 6, "resolvent and tail powers")
    for length in range(2 if mutation == "double" else 4, 42, 2):
        require(2*F(length, length-1) < 3, "alternating cycle integrability")
    # A finite spectral quadrature checks the imaginary-part algebra, not
    # the dispersion integral.  The open continuum in the proof is essential.
    for real, imag in product((-9, -4, 0, 2, 11), (1, 2, 5)):
        re, im = F(1, 7), F(0)
        for mass in (3, 4, 7, 11):
            den = (real+mass**2)**2+imag**2
            re += F((real+4)*(real+mass**2)+imag**2, den)
            im += F(imag*(mass**2-4), den)
        require(im > 0 and -im/(re*re+im*im) < 0, "Stieltjes half-plane sign")


def two_sites(mutation=""):
    """Full finite polynomial integral testing the signs of (4),(5),(14).

    One component per site per flavor. Antisymmetric hopping of magnitude u.
    Compare Grassmann mass derivatives to the exact shifted Gaussian integral.
    """
    count = 0
    for root in (2, 3):
        n, lam, u = root**2, F(1, root), F(2, 3)
        t = 1/(1+u*u)
        a = t+F(3, 5)
        mass = 1-t/a
        mean = (-1 if mutation != "shift" else 1)*n*lam*t/a
        variance = 1/a

        @lru_cache(None)
        def bare(i, j):
            # (-d_1)^i (-d_2)^j (m_1 m_2 + u^2)^N at equal masses.
            return (-1)**(i+j)*sum(
                comb(n, k)*u**(2*(n-k))*mass**(2*k-i-j)
                * comb(k, i)*factorial(i)*comb(k, j)*factorial(j)
                for k in range(max(i, j), n+1))

        @lru_cache(None)
        def direct_density(i, j):
            return sum(bare(i+2*p, j+2*q)*(lam**2/(2*a))**(p+q)
                       / (factorial(p)*factorial(q))
                       for p in range((n-i)//2+1) for q in range((n-j)//2+1))

        @lru_cache(None)
        def gaussian(r):
            if r == 0:
                return F(1)
            if r == 1:
                return mean
            return mean*gaussian(r-1)+(r-1)*variance*gaussian(r-2)

        @lru_cache(None)
        def scalar(k, r):
            # E[(1+lambda phi)^k :phi^r:_{1/a}] for the shifted Gaussian.
            return sum(comb(k, h)*lam**h*comb(r, 2*j)*prod(range(1, 2*j, 2))
                       *(-variance)**j*gaussian(h+r-2*j)
                       for h in range(k+1) for j in range(r//2+1))

        for p, q in product(range(5), repeat=2):
            direct_y = (-lam/a)**(p+q)*sum(
                comb(p, i)*comb(q, j)*(n*t)**(p+q-i-j)*direct_density(i, j)
                for i in range(p+1) for j in range(q+1))
            auxiliary = sum(comb(n, k)*u**(2*(n-k))*scalar(k, p)*scalar(k, q)
                            for k in range(n+1))
            require(auxiliary == direct_y, "quartic/auxiliary integral mismatch")
            count += 1
    return count


def midpoint(mutation=""):
    for x, y in product((F(-5, 7), F(2, 9), F(7, 3)), repeat=2):
        m = (x+y)/2
        u = (y-x)/2
        for a, b, c in ((2, 1, 4), (1, 3, 1), (0, -2, 7)):
            linear = a+(b+c)*m
            if mutation != "zeroth":
                linear += u*(c-b)
            require(linear == a+b*x+c*y, "midpoint fails to remove first jet")
            require(x*y-m*m == -u*u, "midpoint remainder")


# Finite model of the limiting algebra. A and its conjugate have point
# coefficients a. Two equation tests h1,h2 occur in each field type.
# Four independent fermion point directions, three correlated scalar
# coordinates shared by reflection. The symbol 0 is a spectator point.
A = (1, 1, -1, 2)
H1 = (0, 1, 1, 0)
H2 = (0, 0, 1, 1)
TEST = {1: A, 2: A, 3: H1, 4: H2, 5: H1, 6: H2}
PSI = {1, 3, 4}
UNIT = (0, 0, 0, 0)  # lambda degree, then the three scalar exponents
WORDS = [w for n in range(7) for w in combinations(range(1, 7), n)]


def orientation(a, b):
    # A negative label means reflected, hence opposite field type.
    left = (abs(a) in PSI) == (a > 0)
    right = (abs(b) in PSI) == (b > 0)
    if left == right:
        return 0
    return 1 if left else -1


def monomial(degree, points):
    return (degree,) + tuple(points.count(i) for i in range(1, 4))


def nonzero(p):
    return {k: v for k, v in p.items() if v}


@lru_cache(None)
def pair(a, b, mode):
    """Signed conditional covariance table, centered on each side."""
    orient = orientation(a, b)
    if not orient:
        return {}
    out = defaultdict(int)
    eq = int(abs(a) > 2)+int(abs(b) > 2)
    internal = a*b > 0
    first = a if orient == 1 else b
    # The internal covariance on the reflected side is the transpose.
    # One off-diagonal entry makes subtraction visible in the contact kernel.
    second = b if orient == 1 else a
    links = [(i, i, i+1 if internal else (1 if first > 0 else -1))
             for i in range(4)]
    if internal:
        links.append((1, 3, 2) if first > 0 else (3, 1, 2))
    for i, j, value in links:
        mult = orient*TEST[abs(first)][i]*TEST[abs(second)][j]
        if not mult:
            continue
        if internal and i == j and eq == 2 and mode not in ("residual", "omit"):
            out[monomial(1, (i,))] -= mult
        if internal and eq == 0:
            continue
        points = ((i,) if abs(first) > 2 else ()) + ((j,) if abs(second) > 2 else ())
        out[monomial(eq, points)] += mult*value*(-1)**eq
        if internal and eq == 2 and mode != "unsubtracted":
            out[monomial(2, ())] -= mult*value*(1+(i == j))
    return nonzero(out)


@lru_cache(None)
def wick(word, mode):
    """Pfaffian recursion, retaining the complete polynomial in lambda."""
    if not word:
        return {UNIT: 1}
    if len(word) % 2:
        return {}
    result = defaultdict(int)
    for j in range(1, len(word)):
        p = pair(word[0], word[j], mode)
        if not p:
            continue
        q = wick(word[1:j]+word[j+1:], mode)
        sign = (-1)**(j-1)
        for (d, x, y, z), coeff in p.items():
            for (e, u, v, w), other in q.items():
                result[d+e, x+u, y+v, z+w] += sign*coeff*other
    return nonzero(result)


@lru_cache(None)
def scalar_moment(powers):
    # Gaussian covariance delta_ij + 1. Pair one chosen slot recursively.
    if not any(powers):
        return 1
    i = next(j for j, n in enumerate(powers) if n)
    counts = list(powers)
    counts[i] -= 1
    total = 0
    for j, n in enumerate(counts):
        if n:
            counts[j] -= 1
            total += n*(1+(i == j))*scalar_moment(tuple(counts))
            counts[j] += 1
    return total


@lru_cache(None)
def contact(word, k):
    """Independent matching enumeration. Keys are scalar slots and wedge."""
    if k == 0:
        return {((), word): 1}
    if len(word) < 2*k:
        return {}
    a = word[0]
    out = defaultdict(int)
    for (scalars, letters), value in contact(word[1:], k).items():
        out[scalars, (a,)+letters] += value
    if a > 2:
        for j, b in enumerate(word[1:], 1):
            if b <= 2 or not orientation(a, b):
                continue
            for i in (1, 2, 3):
                factor = (-1)**j*orientation(a, b)*TEST[a][i]*TEST[b][i]
                if factor:
                    for (s, w), value in contact(word[1:j]+word[j+1:], k-1).items():
                        out[tuple(sorted((i,)+s)), w] += factor*value
    return nonzero(out)


def apply_contact(vector, k):
    out = defaultdict(int)
    for word, coeff in vector.items():
        for key, value in contact(word, k).items():
            out[key] += coeff*value
    return nonzero(out)


def nested():
    for word in WORDS:
        for k in range(3):
            out = defaultdict(int)
            for (s, w), coeff in contact(word, k).items():
                for (t, remaining), value in contact(w, 1).items():
                    out[tuple(sorted(s+t)), remaining] += coeff*value
            expected = {key: (k+1)*v for key, v in contact(word, k+1).items()}
            require(nonzero(out) == expected, "nested contact identity")


def levels():
    entries = []
    for word in WORDS:
        h = tuple(i for i in word if i > 2)
        vec = {word: 1}
        if h == (4, 5):
            # h2*h1 - h1*h2 vanishes on the diagonal, leaving a two-null word.
            vec[tuple(i for i in word if i <= 2)+(3, 6)] = -1
        k = max(j for j in range(3) if apply_contact(vec, j))
        entries.append((vec, len(h)-k, apply_contact(vec, k)))
    require([sum(d == j for _, d, _ in entries) for j in range(3)] == [4, 28, 32],
            "unexpected level multiplicities")
    return entries


def direct(left, right, mode):
    a, d, _ = left
    b, e, _ = right
    powers = defaultdict(int)
    for w, x in a.items():
        for v, y in b.items():
            reflect = tuple(-j for j in (w if mode == "reverse" else reversed(w)))
            sign = (-1)**len(w)
            for key, coeff in wick(reflect+v, mode).items():
                powers[key[0]] += x*y*sign*coeff*scalar_moment(key[1:])
    require(all(not value or key >= d+e for key, value in powers.items()),
            "spurious lower power of lambda")
    return powers[d+e]


def projected(left, right):
    # First remove exactly the maximal contacts on each side, then contract
    # residual fermions without any contact terms and evaluate Gaussian slots.
    total = 0
    for (s, w), x in left[2].items():
        for (t, v), y in right[2].items():
            extra = monomial(0, s+t)
            sign = (-1)**len(w)
            for key, value in wick(tuple(-j for j in reversed(w))+v, "residual").items():
                powers = tuple(key[i]+extra[i] for i in (1, 2, 3))
                total += x*y*sign*value*scalar_moment(powers)
    return total


def gram(entries, mode="full"):
    matrix = []
    for left in entries:
        row = []
        for right in entries:
            actual = direct(left, right, mode)
            require(actual == projected(left, right), "two Gram computations disagree")
            row.append(actual)
        matrix.append(row)
    return ldlt(matrix)


def split(word, count, bad=False):
    """Exterior coproduct into an ordered removed and a remaining subword."""
    for positions in combinations(range(len(word)), count):
        parity = sum(j-i for i, j in enumerate(positions))
        yield (tuple(word[j] for j in positions),
               tuple(x for j, x in enumerate(word) if j not in positions),
               1 if bad else (-1)**parity)


def coproduct(bad=False):
    for w in WORDS:
        for count in range(len(w)+1):
            for k in (1, 2):
                left, right = defaultdict(int), defaultdict(int)
                for removed, remainder, sign in split(w, count, bad):
                    for (s, v), coeff in contact(remainder, k).items():
                        left[s, removed, v] += sign*coeff
                for (s, v), coeff in contact(w, k).items():
                    for removed, remainder, sign in split(v, count):
                        right[s, removed, remainder] += sign*coeff
                require(nonzero(left) == nonzero(right), "contact/coproduct sign")


def main():
    print("PC-4050 | exact finite checks | Partial Result")
    resolvent()
    projections()
    print("PASS resolvent (3 rational couplings), Dirac projections (8 cases)")
    low, high = bubble()
    print("PASS bubble identity (27 shifts), precision range", low, high)
    estimates()
    print("PASS joint-limit powers, cycle inequalities and spectral sign samples")
    midpoint()
    print("PASS midpoint subtraction and", two_sites(), "two-site density moments (N=4,9)")
    nested()
    coproduct()
    print("PASS nested contacts and all word splits on 64 exterior monomials")
    entries = levels()
    pivots = gram(entries)
    print("PASS two constructions of 4096 leading Gram entries")
    print("PASS level counts 4,28,32 | LDL pivots", len(pivots),
          "| smallest", min(pivots), "| determinant", prod(pivots))
    failures = [
        ("flip Dirac contact", resolvent, "contact"),
        ("flip bubble vector trace", bubble, "sign"),
        ("wrong projector denominator", projections, "scale"),
        ("weaken N scaling", estimates, "scale"),
        ("allow two-edge internal cycle", estimates, "double"),
        ("wrong scalar shift", two_sites, "shift"),
        ("zeroth-order subtraction", midpoint, "zeroth"),
        ("drop exterior shuffle sign", coproduct, True),
        ("omit scalar contact", gram, entries, "omit"),
        ("skip same-side subtraction", gram, entries, "unsubtracted"),
        ("skip reflected word reversal", gram, entries, "reverse"),
    ]
    count = sum(control(*case) for case in failures)
    require(count == len(failures) and count >= 5, "negative controls")
    print("PASS", count, "of", len(failures), "negative controls rejected")
    print("Finite checks only. Analytic limits require proof.md. Fixed-N OS remains open.")


if __name__ == "__main__":
    main()

