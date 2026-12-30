"""Finite checks for PC-4736. Pure Python, deterministic, no file or network I/O."""
from fractions import Fraction as F
from itertools import product, permutations
from math import factorial, comb

# Use explicit checks, so an optimized interpreter cannot discard them.
class FailedCheck(Exception):
    pass


def require(condition, name):
    if not condition:
        raise FailedCheck(name)


def multiply(values):
    out = F(1)
    for x in values:
        out *= x
    return out


def negative(name, function):
    try:
        function()
    except FailedCheck as error:
        print("REJECT", name, "|", error)
        return
    raise RuntimeError("surviving mutation " + name)


def direction(t):
    return (1 - t*t)/(1 + t*t), 2*t/(1 + t*t)


def det(a, b):
    return a[0]*b[1] - a[1]*b[0]


def chord_checks(whole=False, jacobian=-4):
    points = [direction(F(j, 11)) for j in range(1, 18)]
    if whole:
        points += [(-x, -y) for x, y in points]
    seen = set()
    for x, y in points:
        require(x*x + y*y == 1, "unit shell")
    for a, b in permutations(points, 2):
        diff = a[0]-b[0], a[1]-b[1]
        require(diff not in seen, "ordered chord collision")
        seen.add(diff)
        # Differentiate the two characteristic polynomials by exact
        # central differences, keeping the total frequency fixed.
        z = a[0]+b[0], a[1]+b[1]

        def polys(x, y):
            return (z[0]-x)**2 + (z[1]-y)**2 - 1, x*x + y*y - 1

        def derivative(dx, dy):
            right = polys(b[0]+dx, b[1]+dy)
            left = polys(b[0]-dx, b[1]-dy)
            return tuple((u-v)/2 for u, v in zip(right, left))

        require(det(derivative(1, 0), derivative(0, 1)) == jacobian*det(a, b),
                "graph Jacobian")
        if not whole:
            require(det(a, b) != 0, "transversality")
    return len(seen)


# Laurent polynomials of four independent uniform phases. Expectation is
# exactly the coefficient of exponent zero, with no quadrature error.
ZERO = (0,)*4
AMPL = (F(1, 5), F(2, 5), F(2, 5), F(4, 5))


def add(a, b):
    c = dict(a)
    for k, v in b.items():
        c[k] = c.get(k, 0) + v
    return {k: v for k, v in c.items() if v}


def scale(a, r):
    return {k: v*r for k, v in a.items() if v*r}


def times(a, b):
    c = {}
    for i, u in a.items():
        for j, v in b.items():
            k = tuple(x+y for x, y in zip(i, j))
            c[k] = c.get(k, 0) + u*v
    return {k: v for k, v in c.items() if v}


def conjugate(a):
    return {tuple(-j for j in i): v for i, v in a.items()}


def moment(a):
    return a.get(ZERO, F(0))


def variable(indices, weights=AMPL):
    return {tuple(int(i == j) for j in range(4)): weights[i] for i in indices}


def energy(z):
    return times(z, conjugate(z))


def actual_real_square(z):
    # X = (Z + conjugate Z)/sqrt(2)
    y = add(z, conjugate(z))
    return scale(times(y, y), F(1, 2))


def spectrum_checks(pair_factor=1, correction=F(3, 2), centered=True):
    require(sum(x*x for x in AMPL) == 1, "normalization")
    counts = 0
    for weights in (AMPL, (F(2, 7), F(-1, 4), F(5, 9), F(-3, 8))):
        for start in range(4):
            for end in range(start+1, 5):
                indices = range(start, end)
                z = variable(indices, weights)
                q = energy(z)
                mass = sum(weights[j]**2 for j in indices)
                diag = sum(weights[j]**4 for j in indices)
                diff = add(q, {ZERO: -mass}) if centered else q
                require(moment(diff) == 0, "invariant subtraction")
                require(moment(times(diff, diff)) == pair_factor*(mass**2-diag),
                        "ordered off-diagonal variance (17)")
                require(moment(times(q, q)) == 2*mass**2-diag, "complex fourth")
                x2 = actual_real_square(z)
                require(moment(x2) == mass, "real variance")
                require(moment(times(x2, x2)) == 3*mass**2-correction*diag,
                        "real atom correction (18)")
                counts += 1
    left, right = energy(variable([0, 1])), energy(variable([2, 3]))
    require(moment(times(left, right)) == moment(left)*moment(right),
            "transverse product (16)")
    # The three dyadic layers telescope exactly.
    allq = energy(variable(range(4)))
    coarse = add(left, right)
    const = {ZERO: F(1)}
    increments = [add(allq, scale(coarse, -1)), add(coarse, scale(const, -1))]
    require(moment(times(*increments)) == 0, "dyadic orthogonality (14)")
    require(add(add(*increments), const) == allq, "refinement")
    return counts


def random_atomic_spectrum(include_diagonal=False):
    # A uniform choice of a single cell, with mass one there, passes
    # off-diagonal domination, despite its large diagonal second moment.
    n = 8
    for i, j in product(range(n), repeat=2):
        if i != j or include_diagonal:
            eij = sum(F(int(i == k == j), n) for k in range(n))
            require(eij <= F(1, n*n), "diagonal must be excluded in (3)")


def inverse_product(q):
    return 1/multiply(1+x for x in q)


def phase_grid_checks():
    # Independent fourth roots. The q_j and their degree-two moments here
    # use exponents of absolute value <=2. The rational function is checked
    # for this discrete ensemble, without assuming exact circle quadrature.
    roots = ((1, 0), (0, 1), (-1, 0), (0, -1))
    weights = AMPL
    for cells in (((0, 1, 2, 3),), ((0, 1), (2, 3)), ((0,), (1,), (2,), (3,))):
        s = [sum(weights[i]**2 for i in cell) for cell in cells]
        r = sum(x*x for x in s) - sum(x**4 for x in weights)
        total, mse = F(0), F(0)
        for sample in product(roots, repeat=4):
            q = [sum(sum(weights[i]*sample[i][d] for i in cell)**2
                     for d in range(2)) for cell in cells]
            total += inverse_product(q)
            mse += sum((x-y)**2 for x, y in zip(q, s))
        require(mse/256 == r, "phase-grid quadratic error")
        require(0 <= total/256 - inverse_product(s) <= r, "product bound (19)")
    return 3*256


# Enclosures are exact pairs of rational endpoints. The alternating tail
# starts after index 32, where successive moduli decrease for x <= 2.
def exp_minus(x):
    x = F(x)
    require(0 <= x <= 2, "exponential range")
    upper = sum((-x)**k/factorial(k) for k in range(33))
    return upper-x**33/factorial(33), upper


def log_one_plus(x):
    x = F(x)
    require(0 <= x <= 2, "log range")
    z = x/(2+x)
    lower = 2*sum(z**j/j for j in range(1, 64, 2))
    return lower, lower+2*z**65/(65*(1-z*z))


def defect_checks(ignore_atoms=False):
    lo, hi = exp_minus(1)
    require(F(367879, 10**6) < lo < hi < F(367880, 10**6), "Gaussian interval")
    atom = F(1, 2) if not ignore_atoms else hi
    require(atom-hi > F(13, 100), "plane wave defect")
    require((1+exp_minus(2)[0])/2-hi > F(19, 100), "variance mixture defect")
    require(lo - hi*hi >= hi*hi/2, "slope at two in stability estimate")
    require(18/lo**2 <= 6*(1/hi+2/hi**2)+9/hi**2, "fourth stability constant")
    for m in range(1, 33):
        x = F(m, 16)
        a, b = log_one_plus(x)
        require(x-b >= x*x/6 and x-a <= x*x/2, "phi estimates")
        for n in range(1, 17):
            y = F(n, 16)
            if x+y <= 2:
                c, d = log_one_plus(y)
                e, f = log_one_plus(x+y)
                require(a+c-f >= 0 and b+d-e <= x*y, "atom splitting")
    # One diffuse half and a single atom of mass 1/2. Put the atom in
    # the first cell. Compare the finite product to (2) and the (3) cost
    # using the true off-diagonal mass of this deterministic measure.
    a, b = exp_minus(F(1, 2))
    for n in (1, 2, 4, 8, 16, 32, 64, 128):
        cells = [F(1, 2*n)]*n
        cells[0] += F(1, 2)
        prod = inverse_product(cells)
        budget = (sum(s*s for s in cells)-F(1, 4))/2
        require(prod >= b*F(2, 3) and prod-a*F(2, 3) <= budget, "diffuse/atomic split")
        require(F(n, n+1)**n >= hi, "finite Jensen floor")
        large = n**3
        # pi > 3, hence this rational majorant implies the Fejer bound.
        require(F(2, 9)*(F(large, (large+1)**2)+F(1, large)) <= F(1, large+1),
                "Fejer tail")
        require(F(8*n, large+1) <= F(9, n*n), "jet replacement rate")
    return "0.367879 < exp(-1) < 0.367880"


def circle_series_checks(variance=F(1, 2)):
    # Average cos(theta)^(2k) by the central Laurent coefficient.
    coeff = []
    for k in range(9):
        term = F((-2)**k*comb(2*k, k), 4**k*factorial(2*k))
        require(term == F((-1)**k, 2**k*factorial(k)**2), "circle series")
        coeff.append(term)
    require(coeff[1] == -variance, "Gaussian exponent in (25)")
    require(coeff[2]-coeff[1]**2/2 == F(-1, 16), "logarithm coefficient")


def pentagon_checks(break_relation=False):
    # t_j = pi/10+j*pi/5, relation v0-v1+v2-v3+v4=0.
    # In Z[X]/(X^4-X^3+X^2-X+1), the five powers have
    # these coordinates. They are also the independent phase exponents.
    powers = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    powers.append((-1, 1, -1, 1))
    if break_relation:
        powers[-1] = (-1, 1, 1, 1)

    def exponent(m):
        return tuple(sum(powers[j][k]*m[j] for j in range(5)) for k in range(4))

    checked = 0
    # Enumerate all products of up to four possibly conjugated factors.
    for length in range(1, 5):
        for word in product(range(10), repeat=length):
            m = tuple(word.count(j)-word.count(j+5) for j in range(5))
            require((exponent(m) == ZERO) == (m == (0,)*5), "low-order pairing")
            checked += 1
    require(exponent((1, -1, 1, -1, 1)) == ZERO, "fifth-order predictor")
    return checked


def block_checks(square_norm=2):
    # A discrete martingale with the Gaussian first four moments.
    # Use weights 1/6, 2/3, 1/6 at -1, 0, 1, hence variance 1/3.
    atoms = [(-1, F(1, 6)), (0, F(2, 3)), (1, F(1, 6))]
    variance = F(1, 3)
    total, total4, centered2 = F(0), F(0), F(0)
    w = (F(1, 2), F(2, 3), F(3, 4), F(4, 5))
    for sample in product(atoms, repeat=4):
        p = multiply(pair[1] for pair in sample)
        x = [pair[0] for pair in sample]
        total += p*sum(x)**2
        total4 += p*sum(x)**4
        centered2 += p*sum(a*(b*b-variance) for a, b in zip(w, x))**2
    require(total == 4*variance and total4 == 3*total**2, "fourth block moment")
    require(centered2 == square_norm*variance**2*sum(a*a for a in w),
            "weighted centered-square norm in (22)")


def main():
    print("PC-4736 | exact finite checks | stdlib")
    print("PASS graph derivatives and unique directed chords:", chord_checks())
    print("PASS Laurent moment cases and dyadic orthogonality:", spectrum_checks())
    random_atomic_spectrum()
    print("PASS moving atom, off-diagonal comparison")
    print("PASS discrete phase configurations:", phase_grid_checks())
    print("PASS defect, splitting, stability and jet bounds:", defect_checks())
    circle_series_checks()
    print("PASS circle series through order 8 and log correction")
    print("PASS pentagon words through degree 4:", pentagon_checks())
    block_checks()
    print("PASS prediction block and weighted square variance")
    mutations = [
        ("reverse Jacobian sign", lambda: chord_checks(jacobian=4)),
        ("use the full circle", lambda: chord_checks(whole=True)),
        ("count unordered pairs", lambda: spectrum_checks(pair_factor=F(1, 2))),
        ("drop invariant energy", lambda: spectrum_checks(centered=False)),
        ("drop atomic fourth term", lambda: spectrum_checks(correction=0)),
        ("impose diagonal domination", lambda: random_atomic_spectrum(True)),
        ("ignore atoms in the defect", lambda: defect_checks(True)),
        ("double Gaussian exponent", lambda: circle_series_checks(F(1))),
        ("flip pentagon phase", lambda: pentagon_checks(True)),
        ("halve centered variance", lambda: block_checks(1)),
    ]
    for name, function in mutations:
        negative(name, function)
    print("PASS negative controls:", len(mutations), "of", len(mutations))
    print("Finite identities only. Analytic arguments require mathematical review.")


if __name__ == "__main__":
    main()
