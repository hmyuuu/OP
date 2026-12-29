"""Finite, exact checks for PC-10083. No external inputs or numerical libraries.

These are algebraic cross-checks of the proof and finite examples, not mechanical
proofs of convergence, association or a thermodynamic limit.
"""
from fractions import Fraction as Q
from itertools import product
from math import factorial


class Rejected(Exception):
    pass


def require(predicate, reason):
    if not predicate:
        raise Rejected(reason)


def add(poly, key, value):
    v = poly.get(key, 0) + value
    if v:
        poly[key] = v
    else:
        poly.pop(key, None)


def multiply(a, b):
    c = {}
    for u, x in a.items():
        for v, y in b.items():
            add(c, tuple(i + j for i, j in zip(u, v)), x * y)
    return c


def replica(mutation=""):
    # Fourier variables for U(f),V(f),U(g),V(g).  No approximation of pi.
    def difference(index):
        out = {}
        for branch in (1, -1):
            for charge in (1, -1):
                v = [0] * 4
                v[index:index+2] = [charge, branch * charge]
                add(out, tuple(v), Q(branch, 2))
        return out

    left = multiply(difference(0), difference(2))
    sign = -1 if mutation == "replica" else 1
    right = {(i, j, k, l): Q(sign*i*j*k*l, 4)
             for i, j, k, l in product((-1, 1), repeat=4)}
    require(left == right, "replica-difference identity")

    # The two single-site weights must combine to 2 cos U cos V.
    joint = {(s, s*t): Q(1, 2) for s, t in product((-1, 1), repeat=2)}
    prod = multiply({(s, 0): Q(1, 2) for s in (-1, 1)},
                    {(0, s): Q(1, 2) for s in (-1, 1)})
    require(joint == {u: 2*x for u, x in prod.items()}, "replica weight")

    # Every symbolic covariance entry in -sigma C sigma /2 plus Wick terms.
    wick = Q(1, 4) if mutation == "wick" else Q(1, 2)
    count = 0
    for n in range(1, 8):
        for charges in product((-1, 1), repeat=n):
            weights = {}
            for i, s in enumerate(charges):
                add(weights, (i, i), wick)
                for j, t in enumerate(charges):
                    add(weights, tuple(sorted((i, j))), -Q(s*t, 2))
            expected = {(i, j): -charges[i]*charges[j]
                        for i in range(n) for j in range(i+1, n)}
            require(weights == expected, "Wick diagonal and Yukawa pair coefficients")
            count += 1
    return "16 Fourier monomials and %d charge lists" % count


# Check the degree-three logarithmic flow two independent ways.
# A Fourier series is indexed by (coupling degree, time degree, p1, p2).
ORDER = 3
TIME = 5


def bilinear(p, q):
    return 3*p[0]*q[0] - p[0]*q[1] - p[1]*q[0] + 2*p[1]*q[1]


def truncated_product(a, b):
    c = {}
    for (i, s, x, y), u in a.items():
        for (j, t, z, w), v in b.items():
            if i+j <= ORDER and s+t <= TIME:
                add(c, (i+j, s+t, x+z, y+w), u*v)
    return c


def flow(mutation=""):
    modes = {(1, 0): Q(1, 2), (-1, 0): Q(1, 2),
             (0, 1): Q(-2, 3), (0, -1): Q(-2, 3),
             (1, -1): Q(3, 7), (-1, 1): Q(3, 7)}
    initial = {(1, 0, x, y): c for (x, y), c in modes.items()}
    # First method: exponentiate the initial potential, propagate each
    # Fourier mode exactly by a formal Gaussian and take the logarithm.
    exp_minus_one = {}
    power = {(0, 0, 0, 0): Q(1)}
    for degree in range(1, ORDER+1):
        power = truncated_product(power, initial)
        for (k, _, x, y), coeff in power.items():
            generator = Q(-bilinear((x, y), (x, y)), 2)
            for t in range(TIME+1):
                add(exp_minus_one, (k, t, x, y),
                    coeff * generator**t / factorial(t) / factorial(k))
    log = {}
    power = {(0, 0, 0, 0): Q(1)}
    for degree in range(1, ORDER+1):
        power = truncated_product(power, exp_minus_one)
        for key, coeff in power.items():
            add(log, key, coeff * Q((-1)**(degree+1), degree))

    # Second method: Taylor coefficients from the signed joining in (7).
    layers = [dict() for _ in range(TIME+1)]
    layers[0] = {(1, x, y): c for (x, y), c in modes.items()}
    join = Q(1, 2) if mutation == "flow" else -Q(1, 2)
    for t in range(TIME):
        nxt = layers[t+1]
        for (i, x, y), c in layers[t].items():
            add(nxt, (i, x, y), -c * bilinear((x, y), (x, y)) / (2*(t+1)))
        for s in range(t+1):
            for (i, x, y), u in layers[s].items():
                for (j, z, w), v in layers[t-s].items():
                    if i+j <= ORDER:
                        add(nxt, (i+j, x+z, y+w),
                            join * u*v * bilinear((x, y), (z, w)) / (t+1))
    rec = {(i, t, x, y): c for t, layer in enumerate(layers)
           for (i, x, y), c in layer.items()}
    require(rec == log, "heat logarithm versus signed joining flow")
    # Formal Hessian of exp(U+g). Index 0 denotes the probe gradient.
    residue = {}
    for i, j in product(range(4), repeat=2):
        key = tuple(sorted((i, j)))
        add(residue, key, -Q(1, 2))
        if i*j and i+j <= 3:
            add(residue, key, Q(1, 2))
    expected = {(0, 0): -Q(1, 2)}
    for i in range(1, 4):
        expected[0, i] = -Q(1, 2) if mutation == "probe" else -1
        for j in range(i, 4):
            if i+j >= 4:
                expected[i, j] = -Q(1, 2) if i == j else -1
    require(residue == expected, "probe and degree-four to degree-six defect")
    return "%d nonzero rational coefficients, time order %d" % (len(rec), TIME)


def powers(mutation=""):
    # All powers are affine in d. Endpoint signs prove strict positivity
    # on the entire open interval unless both endpoint values vanish.
    end = Q(8, 5) if mutation == "threshold" else Q(3, 2)
    def ex(n, d):
        return 2*(n-1)-n*d

    def list_powers(d):
        neutral = 0 if mutation == "neutral" else 1
        damping = 0 if mutation == "odd" else d
        vals = [ex(2, d)+2*d, ex(2, d)+neutral, ex(3, d)+damping]
        for i in range(1, 4):
            vals.append(2+ex(i, d))
            for j in range(1, 4):
                exponent = 2+ex(i, d)+ex(j, d)
                require(exponent == ex(i+j, d), "joining homogeneity")
                if i+j >= 4:
                    vals.append(exponent)
        return vals

    table = list(zip(list_powers(Q(0)), list_powers(end)))
    require(all(min(x, y) >= 0 and max(x, y) > 0 for x, y in table),
            "positive powers on the open d interval")
    require(ex(2, Q(0)) == 2 and ex(2, Q(1)) == 0, "first-order range")
    # Test all allowed charged lists, with both possible cancellations.
    lists = [s for n in (1, 2, 3) for s in product((-1, 1), repeat=n)]
    for s in lists:
        if len(s) == 3:
            require(sum(s)**2 >= 1, "odd damping")
        for t in lists:
            # In a local kernel expansion K(x+y), a neutral row and/or
            # column kills every term constant in the corresponding offset.
            for a, b in product(range(3), repeat=2):
                if (sum(s) == 0 and a == 0) or (sum(t) == 0 and b == 0):
                    term = sum(si*tj*(i+1)**a*(j+1)**b
                               for i, si in enumerate(s) for j, tj in enumerate(t))
                    require(term == 0, "neutral finite differences")
    return "%d affine powers over 0 < d < 3/2 and %d list pairs" % (len(table), len(lists)**2)


def order_checks(mutation=""):
    # F=S+H, G=2S.  The allowed discrete slopes are in [-s,s].
    g = Q(3, 2) if mutation == "order" else Q(2)
    for u in (-1, 1):
        require(1+u >= 0 and g-1-u >= 0, "both increasing paths")
    factor = (Q(1, 2)*(2*g)**2 + Q(1, 2)*2**2)/2
    require(factor == 5, "Cauchy-Schwarz concentration coefficient")
    # Inclusion-exclusion coefficients in the local factorial inversion.
    from math import comb
    for n in range(25):
        for j in range(n+1):
            coefficient = sum(comb(n-j, k-j)*(-1)**(k-j) for k in range(j, n+1))
            require(coefficient == int(j == n), "local subset inversion")
        require(sum(comb(n, j)*2**j for j in range(n+1)) == 3**n, "count tail")
    return "association constant 5 and subset inversion through 24 points"


def matrix_bound(mutation=""):
    # Exact LDL test of l^2 times the rectangular Neumann graph Laplacian
    # minus the projection off constants, for representative tile meshes.
    num = 0
    for n in range(1, 6):
        for width in (n, 2*n):
            size = width*n
            mat = [[Q(1, size)-int(i == j) for j in range(size)]
                   for i in range(size)]
            coeff = 0 if mutation == "block" else width**2
            for i in range(size):
                for delta in (1 if i % width + 1 < width else 0,
                              width if i+width < size else 0):
                    if delta:
                        j = i+delta
                        mat[i][i] += coeff
                        mat[j][j] += coeff
                        mat[i][j] -= coeff
                        mat[j][i] -= coeff
            for k in range(size):
                pivot = mat[k][k]
                require(pivot >= 0, "block Poincare pivot")
                if not pivot:
                    require(all(mat[j][k] == 0 for j in range(k+1, size)),
                            "zero pivot has zero column")
                    continue
                for i in range(k+1, size):
                    t = mat[i][k] / pivot
                    for j in range(k+1, i+1):
                        mat[i][j] -= t*mat[j][k]
            num += 1
    return "%d exact positive-semidefinite block tests" % num


def numerical(mutation=""):
    # pi < 22/7 follows by integrating x^4(1-x)^4/(1+x^2)>0.
    rem = [Q(0)]*4 + [Q(1), Q(-4), Q(6), Q(-4), Q(1)]
    integral = Q(0)
    for deg in range(8, 1, -1):
        integral += rem[deg] / (deg-1)
        rem[deg-2] -= rem[deg]
        rem[deg] = Q(0)
    require(rem[:2] == [-4, 0] and integral == Q(22, 7), "pi certificate")
    require(integral**2/2 < 5 and integral/16 < Q(1, 4), "heat and entropy constants")
    kap = Q(1, 4096)
    beta2 = kap / 65536
    c2 = kap / (16 if mutation == "mass" else 1024)
    lo, hi = kap/2, 2*kap
    require(1/(1-beta2/4) <= 2, "short-time bracket integral")
    # Gaussian quadratic tail and E0 geometry.
    alpha = Q(1, 8) if mutation == "tail" else Q(1, 16)
    norm_bound, trace_per_area = 4, 4
    require(2*alpha*norm_bound <= Q(1, 2), "quadratic exponential domain")
    require(2*alpha*trace_per_area <= Q(1, 2), "log determinant cost")
    require(alpha/9 == Q(1, 144) and (1+2*Q(1, 3))**2 < 3, "bad-block threshold")
    require(hi/2 + beta2/4 <= Q(1, 288), "rare branch of maximum")
    loss = 2*hi**2+5*c2+(2+hi/2)*beta2
    require(loss < kap/8 and lo/2-loss >= kap/8, "uniform disseminated-event cost")
    # e>2. Replace delta^(1/20) by a dyadic upper bound without floats.
    cost = kap/(8*beta2)
    divisor = 40960 if mutation == "contour" else 20
    power = int(cost // divisor)
    ratio = Q(48, 2**power)
    require(ratio < 1 and 100*ratio/(1-ratio) < Q(1, 16), "contour series")
    delta = Q(1, 2**int(cost))
    require(1-2*(Q(1, 16)+2*delta) >= Q(1, 2), "clipped correlation")
    prob = (Q(1, 2)-Q(1, 4))/(1-Q(1, 4))/2
    require(prob >= Q(1, 6), "positive clipped magnetization event")
    return "gap >= kappa/8, cost >= %s, contour ratio <= 48/2^%s" % (cost, power)


def tilings(mutation=""):
    # Exhaust every sign pattern of a four-by-four torus. For each edge
    # record its endpoints and its two incident plaquettes as bit masks.
    n = 4
    def site(x, y):
        return (x % n)+n*(y % n)
    incidence = []
    counts = [0]*(n*n)
    double = [set() for _ in range(4)]
    for x, y in product(range(n), repeat=2):
        for dx, dy in ((1, 0), (0, 1)):
            i, j = site(x, y), site(x+dx, y+dy)
            counts[i] += 1
            counts[j] += 1
            tiling = 2*dy+((x if dx else y) % 2)
            require(not ({i, j} & double[tiling]), "double tiles are disjoint")
            double[tiling].update((i, j))
            faces = (1 << site(x, y)) ^ (1 << site(x-dy, y-dx))
            incidence.append((i, j, faces))
    require(all(len(s) == n*n for s in double), "double tiles cover")
    require(max(counts)*(1+len(double)) == 20, "edge to tile multiplicity")
    if mutation == "parity":
        incidence.pop()
    patterns = 1 << (n*n)
    for colors in range(patterns):
        parity = 0
        for i, j, mask in incidence:
            if ((colors >> i) ^ (colors >> j)) & 1:
                parity ^= mask
        require(parity == 0, "dual degree parity")
    return "%d torus colorings and five tile classes" % patterns


def main():
    tests = (replica, flow, powers, order_checks, matrix_bound, numerical, tilings)
    print("PC-10083 | exact finite verification | Partial Result")
    for test in tests:
        print("PASS", test())
    changes = ((replica, "replica"), (replica, "wick"), (flow, "flow"),
               (flow, "probe"), (powers, "neutral"), (powers, "odd"),
               (powers, "threshold"), (order_checks, "order"),
               (matrix_bound, "block"), (numerical, "mass"), (numerical, "tail"),
               (numerical, "contour"), (tilings, "parity"))
    for test, change in changes:
        try:
            test(change)
        except Rejected as exc:
            print("REJECT", change, "|", exc)
        else:
            raise RuntimeError("undetected negative control: " + change)
    print("PASS %d suites | %d/%d negative controls rejected" %
          (len(tests), len(changes), len(changes)))
    print("Scope: finite identities and bounds only. Analytic proofs require review.")


if __name__ == "__main__":
    main()

