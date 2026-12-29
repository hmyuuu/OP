"""PC-11716. Deterministic finite certificates for the accompanying proof.

No spectral data, files, randomness, floating point, subprocesses or network.
All arithmetic is integer or rational. This is not a PDE proof assistant.
"""

from fractions import Fraction as Q
from itertools import product
from math import comb, factorial


class Failure(Exception):
    """A mathematical check failed. The argument names the failed invariant."""


def require(condition, label):
    if not condition:
        raise Failure(label)


def geometry(lower=Q(3, 4), upper=Q(39, 50), corner=Q(3, 10)):
    gap = Q(3, 10)
    require(lower < Q(19, 25) < upper < Q(4, 5) < Q(9, 10) < 1,
            "uniform interior segment")
    require(corner < 1 and lower > 0 and corner > 0, "positive radii")
    require(2 * lower**2 > 1, "diagonal row coverage")
    require(lower + corner > 1, "axial row coverage")
    require(2 - 2 * upper > gap and 2 - 2 * corner > gap,
            "like obstacle gaps")
    require((upper + corner + gap)**2 < 2, "mixed obstacle gap")
    return "strict horizon inequalities, interior segment, length gap 3/10"


def symmetry(swap_sign=-1):
    # Coefficients of each jet relative to the original and swapped patches.
    # The character on unswapped images is the sign of the first coordinate.
    gram = [[0, 0], [0, 0]]
    for swap, sx, sy in product(range(2), (-1, 1), (-1, 1)):
        row = (0, sx) if swap else (sx, 0)
        for i, j in product(range(2), repeat=2):
            gram[i][j] += row[i] * row[j]
    require(gram == [[4, 0], [0, 4]], "orbit bilinear form")
    # Quarter-turn (x,y) -> (-y,x) sends (u,v) to (-v,u).
    # Check equality of both coefficients for the two linear basis vectors.
    for u, v in ((1, 0), (0, 1)):
        for cos, sin in ((1, 0), (0, 1)):
            a = cos * u + sin * v
            b = -sin * u + cos * v
            U, V = swap_sign * v, u
            require((cos * U + sin * V, -sin * U + cos * V) == (-b, a),
                    "quarter-turn partner")
    return "eight images, sector Gram matrix 4 I, quarter-turn identity"


def accumulate(poly, key, value):
    poly[key] = poly.get(key, 0) + value
    if not poly[key]:
        del poly[key]


def derivative(poly, axis):
    # Basis x^a y^b (x^2+y^2)^p (log r)^l, r = hypot(x,y).
    result = {}
    for (a, b, p, l), c in poly.items():
        powers = [a, b]
        if powers[axis]:
            exponent = powers[axis]
            powers[axis] -= 1
            accumulate(result, (*powers, p, l), c * exponent)
        extra = [a, b]
        extra[axis] += 1
        if p:
            accumulate(result, (*extra, p - 1, l), 2 * p * c)
        if l:
            accumulate(result, (*extra, p - 1, l - 1), l * c)
    return result


def laplacian(poly):
    result = {}
    for axis in (0, 1):
        for key, c in derivative(derivative(poly, axis), axis).items():
            accumulate(result, key, c)
    # Use x^2 = r^2 - y^2 to get a canonical representative.
    normal = {}
    for (a, b, p, l), c in result.items():
        k = a // 2
        for j in range(k + 1):
            key = (a % 2, b + 2*j, p + k - j, l)
            accumulate(normal, key, c * comb(k, j) * (-1)**j)
    return normal


def poisson(log_coeff=Q(-1, 2)):
    # Suppress the common factor 1/pi. Separate powers 0 and 1 of lambda.
    lead = {(0, 1, -1, 0): 1}
    corr = {(0, 1, 0, 1): log_coeff}
    require(not laplacian(lead), "harmonic Poisson term")
    require(laplacian(corr) == {key: -c for key, c in lead.items()},
            "Helmholtz pole cancellation")
    # At y=0 the outward derivative is minus the y derivative.
    def trace(poly):
        return {(a + 2*p, l): -c for (a, b, p, l), c
                in derivative(poly, 1).items() if b == 0}
    require(trace(lead) == {(-2, 0): -1} and trace(corr) == {(0, 1): Q(1, 2)},
            "off-pole normal derivative")
    return "formal Laplacian and outward derivative, log coefficient +lambda/(2 pi)"


def bracket(second_sign=1):
    # Expand A(h).B(0) + A(0).B(h) with B=f R A through degree 2.
    # A=(x,y), and a monomial is keyed by the jet indices of x,y,f.
    out = [{}, {}, {}]
    for i, j, k in product(range(3), repeat=3):
        if j == k == 0:
            accumulate(out[i], (i, j, k), -1)
        if i == k == 0:
            accumulate(out[j], (i, j, k), 1)
        if i == 0 and j + k <= 2:
            accumulate(out[j+k], (i, j, k), -second_sign)
        if j == 0 and i + k <= 2:
            accumulate(out[i+k], (i, j, k), second_sign)
    require(out == [{}, {}, {(0, 1, 1): -1, (1, 0, 1): 1}],
            "second variation determinant")
    return "jet coefficients 0, 0, -f' det(A,A')"


def semicircle(shift=5):
    # m[2l] from the normalized semicircle density by integration by parts.
    moment = Q(1)
    total = Q(0)
    sums = []
    for ell in range(10):
        if ell:
            moment *= Q(2*ell - 1, 2*ell + 2)
        term = moment * (-shift**2)**ell / factorial(2*ell)
        direct = Q((-shift**2)**ell, 4**ell * factorial(ell) * factorial(ell+1))
        require(term == direct, "semicircle moment")
        total += term
        sums.append(total)
    # From ell >= 2 the ratio is at most shift^2 / (4*3*4).
    require(shift**2 < 48, "alternating tail monotonicity")
    require(sums[9] < sums[8] < 0, "negative translated correlation")
    require(Q(-132, 1000) < sums[9] and sums[8] < Q(-131, 1000),
            "correlation enclosure")
    return "shift 5 correlation in [%s, %s]" % (sums[9], sums[8])


def words(prefix, limit):
    # Canonical labels in order of first use. Only forbid A B A B for A != B.
    yield prefix
    if len(prefix) == limit:
        return
    for new in range(max(prefix) + 2):
        if new == prefix[-1]:
            continue
        if any(prefix[i] == prefix[k] != new and prefix[j] == new
               for i in range(len(prefix)) for j in range(i+1, len(prefix))
               for k in range(j+1, len(prefix))):
            continue
        yield from words(prefix + (new,), limit)


def mergers(omit_last=False):
    counts = [0] * 9
    lifts = 0
    for word in words((0,), len(counts)):
        m = len(word) - 1
        d = 1 + max(word)
        counts[m] += 1
        require(2*d-1 >= len(word), "noncrossing length")
        # One bit per adjacent pair chooses which label supplies the right core.
        for mask in range(1 << m):
            parent = list(range(2*d))

            def root(v):
                while parent[v] != v:
                    v = parent[v]
                return v

            rank = 0
            for i in range(m - int(omit_last)):
                u, v = word[i:i+2]
                if (mask >> i) & 1:
                    u, v = v, u
                a, b = root(u), root(v+d)
                if a != b:
                    parent[a] = b
                    rank += 1
            require(rank >= d-1 and 2*rank >= m, "independent mergers")
            lifts += 1
    require(counts == [1, 1, 2, 4, 9, 21, 51, 127, 323], "word enumeration")
    return "%d noncrossing words of lengths 1..9, %d edge orientations" % (
        sum(counts), lifts)


def phase_choices(real_only=False):
    # Exact circle directions with a common integer scale 5.
    directions = [(5, 0), (-5, 0), (0, 5), (0, -5),
                  (3, 4), (-3, 4), (-3, -4), (3, -4)]
    require(all(x*x + y*y == 25 for x, y in directions), "unit directions")
    amps = (1, 2, 3, 5)
    mass = 5 * sum(amps)
    cases = 0
    for rays in product(directions, repeat=len(amps)):
        vectors = [(a*x, a*y) for a, (x, y) in zip(amps, rays)]
        totals = [sum(abs(vec[k]) for vec in vectors) for k in (0, 1)]
        axis = 0 if real_only or totals[0] >= totals[1] else 1
        plus = [0, 0]
        minus = [0, 0]
        for vec in vectors:
            target = plus if vec[axis] >= 0 else minus
            target[0] += vec[0]
            target[1] += vec[1]
        diff = sum((plus[k]-minus[k])**2 for k in (0, 1))
        require(4 * diff >= mass**2, "phase separation")
        for offset in ((0, 0), (1, -7), (-17, 21), (22, 11)):
            norm = max(sum((p[k]+offset[k])**2 for k in (0, 1))
                       for p in (plus, minus))
            require(16 * norm >= mass**2, "baseline separation")
            cases += 1
    return "%d phase and fixed-background choices, separation factors 1/2 and 1/4" % cases


def thinning(missing=False):
    cases = 0
    for b in range(1, 33):
        step = (2*b + 1) if missing else b
        for start in range(b):
            for count in range(2*b, 9*b + 1):
                marks = (start + count)//step - start//step
                require(2*b*b*marks >= b*count, "sparse plateau mass")
                cases += 1
    return "%d consecutive index blocks, marked weight >= b times count / 2" % cases


def inverse_moments(reverse_shift=False):
    # A finite signed measure supplies exact moments, including odd ones.
    # The Taylor operation uses only moments through degree M-1.
    M = 15
    rule = [(Q(-2), Q(2)), (Q(1, 3), Q(-1)), (Q(3, 2), Q(3, 4))]
    weights = [sum(w * y**j for y, w in rule) / factorial(j) for j in range(M)]
    inverse = [1 / weights[0]]
    for j in range(1, M):
        inverse.append(-sum(weights[l]*inverse[j-l] for l in range(1, j+1))
                       / weights[0])
    checks = 0
    for ell in range(M):
        for L in (Q(1, 7), Q(1), Q(13, 3)):
            for k in (Q(-7, 3), Q(0), Q(11, 2)):
                # Test monomial k^ell by applying B(L d/dk) then direct shifts.
                value = Q(0)
                for y, w in rule:
                    x = k - L*y if reverse_shift else k + L*y
                    for j in range(ell+1):
                        value += (w * inverse[j] * L**j * factorial(ell)
                                  * x**(ell-j) / factorial(ell-j))
                require(value == k**ell, "adjoint Taylor inverse")
                checks += 1
    return "%d exact shift tests through polynomial degree %d" % (checks, M-1)


def quartic_test(order=4):
    # Finite-order representative of the compact bump x^20 (1-x)^20,
    # extended by zero. At the tested orders there are no endpoint terms.
    zeta = {20+i: (-1)**i * comb(20, i) for i in range(21)}
    for i in range(order):
        zeta = {power-1: power*c for power, c in zeta.items()}
    moments = [sum(Q(c, power+j+1) for power, c in zeta.items())
               for j in range(5)]
    require(all(x == 0 for x in moments[:4]), "quartic annihilation")
    require(moments[4] == Q(24 * factorial(20)**2, factorial(41)),
            "nontrivial fourth moment")
    # Translation and dilation of this cutoff, followed by differentiation.
    # Pair with K^j and integrate by parts on the compact support.
    tests = 0
    for q, width in ((Q(3, 7), Q(2, 5)), (Q(11), Q(7, 2))):
        for d in range(1, 16):
            for j in range(5):
                paired = Q(0)
                if j >= d:
                    paired = ((-1)**d * factorial(j) * width / factorial(j-d)
                              * sum(comb(j-d, i) * q**(j-d-i) * width**i
                                    * moments[i] for i in range(j-d+1)))
                require(paired == 0, "dilated polynomial annihilation")
                tests += 1
    return "%d translated and dilated polynomial pairings, degrees 0..4" % tests


def random_signs(cross_factor=4):
    # Enumerate the full sign cube. The first vector plays the role of the mean.
    vectors = [(2, -1, 4), (1, 0, 3), (2, 4, -1), (-3, 1, 1),
               (4, 1, -3), (0, 1, 1), (-2, -3, 0), (1, 0, 1)]

    def dot(x, y):
        return sum(a*b for a, b in zip(x, y))

    M = sum(dot(v, v) for v in vectors)
    predicted = M**2 + cross_factor * sum(
        dot(v, w)**2 for i, v in enumerate(vectors) for w in vectors[:i])
    values = []
    for signs in product((-1, 1), repeat=len(vectors)-1):
        out = [sum(s*v[j] for s, v in zip((1,)+signs, vectors)) for j in range(3)]
        values.append(dot(out, out))
    n = len(values)
    require(sum(values) == n*M, "sign second moment")
    require(sum(x*x for x in values) == n*predicted, "sign fourth moment")
    require(predicted <= 3*M*M and 12*sum(2*x >= M for x in values) >= n,
            "sign probability bound")
    return "%d sign patterns with a fixed mean, moments and probability bound" % n


def main():
    checks = [geometry, symmetry, poisson, bracket, semicircle, mergers,
              phase_choices, thinning, inverse_moments, quartic_test, random_signs]
    print("PC-11716 | Partial Result | exact finite checks")
    for routine in checks:
        print("PASS", routine.__name__, "-", routine())
    mutants = [
        (geometry, {"lower": Q(7, 10)}, "diagonal row coverage"),
        (geometry, {"corner": Q(1, 5)}, "axial row coverage"),
        (geometry, {"upper": Q(79, 100), "corner": Q(1, 3)}, "mixed obstacle gap"),
        (symmetry, {"swap_sign": 1}, "quarter-turn partner"),
        (poisson, {"log_coeff": Q(1, 2)}, "Helmholtz pole cancellation"),
        (bracket, {"second_sign": -1}, "second variation determinant"),
        (semicircle, {"shift": 1}, "negative translated correlation"),
        (mergers, {"omit_last": True}, "independent mergers"),
        (phase_choices, {"real_only": True}, "phase separation"),
        (thinning, {"missing": True}, "sparse plateau mass"),
        (inverse_moments, {"reverse_shift": True}, "adjoint Taylor inverse"),
        (quartic_test, {"order": 3}, "quartic annihilation"),
        (random_signs, {"cross_factor": 2}, "sign fourth moment"),
    ]
    for number, (routine, changes, expected) in enumerate(mutants, 1):
        try:
            routine(**changes)
        except Failure as exc:
            require(str(exc) == expected, "wrong mutation failure: " + str(exc))
            print("REJECT %02d" % number, routine.__name__, "-", expected)
        else:
            raise Failure("surviving mutation: " + expected)
    print("PASS | %d positive groups | %d rejected mutations" % (
        len(checks), len(mutants)))
    print("Scope: finite identities and bounds only. Analytic proof in proof.md.")


if __name__ == "__main__":
    main()

