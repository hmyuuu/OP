"""Offline exact finite checks for PC-13175. No files, threads or network."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations, product
from math import comb, factorial, prod


class Discrepancy(Exception):
    pass


def check(condition, message):
    if not condition:
        raise Discrepancy(message)


# Integers a + b sqrt(2). All divisions in the spectral test are cleared.
zero, one, root = (0, 0), (1, 0), (0, 1)
u = (-1, 1)  # e^(-2K)


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def scale(a, x):
    return a * x[0], a * x[1]


def sub(x, y):
    return x[0] - y[0], x[1] - y[1]


def mul(x, y):
    a, b = x
    c, d = y
    return a*c + 2*b*d, a*d + b*c


def power(x, n):
    a = one
    for _ in range(n):
        a = mul(a, x)
    return a


def total(xs):
    a = zero
    for x in xs:
        a = add(a, x)
    return a


def sign(p):
    return (-1)**sum(x > y for j, y in enumerate(p) for x in p[:j])


def det_ring(cols):
    ans = zero
    for p in permutations(range(len(cols))):
        term = one
        for j, i in enumerate(p):
            term = mul(term, cols[j][i])
        ans = add(ans, scale(sign(p), term))
    return ans


def secular(n, mutant=""):
    # 2*P_n(y/2)/(1+sqrt(2)) in ascending powers of y.
    prev = [scale(2, u)]
    curr = [scale(-2, mul(root, u)), one]
    if mutant == "phase":
        curr[0] = scale(-1, mul(root, u))
    for _ in range(1, n):
        nxt = [zero] + curr
        for i, term in enumerate(prev):
            nxt[i] = sub(nxt[i], term)
        prev, curr = curr, nxt
    return curr


def test_secular(mutant=""):
    for n in range(1, 13):
        polynomial = secular(n, mutant)
        # Evaluate at y=4-z-1/z and clear z^n, testing >2n values.
        for z in range(2, 2*n+4):
            y_num = 4*z - z*z - 1
            left = total(scale(y_num**i*z**(n-i), x)
                         for i, x in enumerate(polynomial))
            d = scale(z-1, root)
            first = sub(one, mul(d, d))
            second = scale(z, d)
            a, b = one, u
            for _ in range(n):
                a, b = (add(mul(first, a), mul(second, b)),
                        sub(scale(z*z, b), mul(second, a)))
            # 1-r^2 = 2/(1+sqrt(2)) with r=sqrt(2)-1.
            check(left == sub(a, mul(u, b)), "secular polynomial")
    return "12 polynomial identities, degrees through 24 after clearing"


def test_spectrum(mutant=""):
    for n in range(1, 6):
        pol = secular(n)

        def by_y(v):
            shifted = [zero] + v[:-1]
            return [sub(x, mul(v[-1], pol[i])) for i, x in enumerate(shifted)]

        states = list(product((-1, 1), repeat=n))
        size = len(states)
        raw = []
        for x in states:
            v = sum(i != j for i, j in zip(x, x[1:]))
            if mutant == "extra-end":
                v += x[-1] != x[0]
            raw.append([power(u, v+sum(i != j for i, j in zip(x, y)))
                        for y in states])
        # Square of geometric mean of eigenvalues by tensor product determinant.
        geom2 = mul(power(u, n-1), power(sub(one, mul(u, u)), n))
        matrix = raw
        basis = [one] + [zero]*(n-1)
        older = [scale(2, x) for x in basis]
        current = [sub(scale(4, x), y) for x, y in zip(basis, by_y(basis))]
        for length in range(1, 7):
            # 2*cosh(length*gamma) via recurrence, y=2*cos(theta).
            f = current.copy()
            f[0] = add(f[0], (2, 0))
            cols = [f]
            for _ in range(n-1):
                cols.append(by_y(cols[-1]))
            # Determinant of multiplication modulo pol = product over roots.
            prediction = mul(power(geom2, length), det_ring(cols))
            trace = total(matrix[i][i] for i in range(size))
            check(mul(trace, trace) == prediction, "transfer trace")
            if length < 6:
                matrix = [[total(mul(x, y) for x, y in zip(row, col))
                           for col in zip(*raw)] for row in matrix]
            older, current = current, [
                sub(sub(scale(4, x), y), w)
                for x, y, w in zip(current, by_y(current), older)]
    return "30 transfer traces, heights 1..5 and lengths 1..6"


def pairing(values, kernel, signed=True):
    if not values:
        return 1
    x = values[0]
    return sum(((-1)**(i-1) if signed else 1)*kernel(x, values[i]) *
               pairing(values[1:i]+values[i+1:], kernel, signed)
               for i in range(1, len(values)))


def test_boundary(mutant=""):
    for n in (2, 4, 6, 8):
        points = tuple(i*i+2*i for i in range(n))
        pf = pairing(points, lambda x, y: F(1, y-x), mutant != "pf-sign")
        haf = pairing(points, lambda x, y: F(1, (y-x)**2), False)
        check(pf > 0 and pf*pf == haf, "boundary Pfaffian square")
        if n <= 6:
            # Degree n/2 in exp(-t*sum mu_i mu_j/(x_i-x_j)^2).
            # Odd sign projection selects one incidence per vertex.
            coefficient = F(0)
            for signs in product((-1, 1), repeat=n):
                base = sum(F(-signs[i]*signs[j], (points[i]-points[j])**2)
                           for i in range(n) for j in range(i))
                coefficient += prod(signs)*base**(n//2)
            coefficient /= factorial(n//2) * 2**n
            check(coefficient == (-1)**(n//2)*haf, "boundary charge sum")
    return "4 Pfaffian squares and 3 leading charge coefficients"


def kernel(r):
    # r = exp(-alpha*gap/2), alpha=1
    return r/(1-r*r)


@lru_cache(None)
def wedges(word, bad):
    # Recursively normal order the leftmost creation/annihilation operator.
    if not word:
        return (((), F(1)),)
    x, tail = word[0], word[1:]
    out = {}
    for unpaired, c in wedges(tail, bad):
        out[(x,)+unpaired] = c
        for i, y in enumerate(unpaired):
            key = unpaired[:i]+unpaired[i+1:]
            factor = (1 if bad else (-1)**i)*kernel(y/x)
            out[key] = out.get(key, 0) + c*factor
    return tuple(out.items())


def wedge_inner(a, b):
    if len(a) != len(b):
        return 0
    return sum(sign(p)*prod(kernel(a[i]*b[j]) for i, j in enumerate(p))
               for p in permutations(range(len(a))))


def test_gram(mutant=""):
    for n, m in product(range(6), repeat=2):
        left = tuple(F(1, 2+i) for i in range(n))
        right = tuple(F(1, 3+2*i) for i in range(m))
        # Increasing exp(time/2), including the reflected left list.
        pts = left[::-1]+tuple(1/x for x in right)
        ref = pairing(pts, lambda x, y: kernel(x/y))
        bad = mutant == "wedge-sign"
        calc = sum(c*d*wedge_inner(a, b) for a, c in wedges(left, bad)
                   for b, d in wedges(right, bad))
        check(ref == calc, "reflected Gram identity")
    return "36 reflected word pairings, lengths 0..5"


def subsets(mask):
    x = mask
    while x:
        yield x
        x = (x-1) & mask


@lru_cache(None)
def partitions(mask):
    if not mask:
        return ((),)
    bit = mask & -mask
    return tuple((piece,)+rest for piece in subsets(mask) if piece & bit
                 for rest in partitions(mask ^ piece))


def log_coeff(moments, mask):
    return sum((-1)**(len(p)-1)*factorial(len(p)-1) *
               prod(moments[t] for t in p) for p in partitions(mask))


def test_lists(mutant=""):
    # Local two-state Markov example with exact single-site conditional kernels.
    # Protect radius 1. Label j has center centers[j] and reads at most
    # the center and its right neighbor. Connected components of size >1
    # are left untouched in the transformed moments.
    centers = (1, 2, 4, 6, 7)
    count = 1 << len(centers)
    neighbors = [sum(1 << j for j, y in enumerate(centers)
                     if x != y and abs(x-y) <= 2) for x in centers]
    groups = []
    for mask in range(count):
        bits = [i for i in range(len(centers)) if mask >> i & 1]
        isolated = [i for i in bits if not neighbors[i] & mask]
        connected = (len(bits) < 2 or
                     all(centers[y]-centers[x] <= 2 for x, y in zip(bits, bits[1:])))
        groups.append((bits, isolated, connected))
    original = [0]*count
    transformed = [0]*count
    all_zeros = 0
    for spins in product((-1, 1), repeat=9):
        w = 3**sum(a == b for a, b in zip(spins, spins[1:]))
        f, g = [], []
        for i, x in enumerate(centers):
            fac = spins[x+1] if i % 2 == 0 else 1
            f.append(spins[x]*fac)
            # Equal neighbors give conditional mean +/- (9-1)/(9+1).
            q = F(1, 2) if mutant == "cut-kernel" else F(2, 5)
            g.append(q*(spins[x-1]+spins[x+1])*fac)
        values = []
        for mask, (bits, isolated, connected) in enumerate(groups):
            original[mask] += w*prod(f[i] for i in bits)
            moment = prod(g[i] if i in isolated else f[i] for i in bits)
            transformed[mask] += w*moment
            values.append(moment)
        logs = [0]+[log_coeff(values, mask) for mask in range(1, count)]
        for mask in range(1, count):
            if not groups[mask][2]:
                check(logs[mask] == 0, "disconnected logarithm")
                all_zeros += 1
            rec = sum(prod(logs[t] for t in p) for p in partitions(mask))
            check(rec == values[mask], "pointwise exponential recovery")
    check(original == transformed, "conditional integral preservation")
    return f"32 list integrals on 512 states, {all_zeros} disconnected coefficients"


def cylinder_data():
    # Rational Boltzmann ratios on a 4 x 3 cylinder. Negative plaquette
    # coupling, two different pair couplings and exp(field)=3/2.
    width, height = 4, 3
    def at(i, j):
        return j*width + i % width
    horiz = [(at(i, j), at(i+1, j)) for i in range(width) for j in range(height)]
    vert = [(at(i, j), at(i, j+1)) for i in range(width) for j in range(height-1)]
    faces = [e + tuple(k+width for k in e) for e in horiz if e[0] < 8]
    bonds = (horiz[10], vert[0], horiz[4], vert[5])
    # Store sums indexed by magnetization and square-free bond mask.
    data = {m: [0]*16 for m in range(-12, 13, 2)}
    for s in product((-1, 1), repeat=12):
        w = 3**sum(s[i] == s[j] for i, j in horiz)
        w *= 5**sum(s[i] == s[j] for i, j in vert)
        w *= 2**sum(prod(s[i] for i in face) < 0 for face in faces)
        row = data[sum(s)]
        terms = [w]
        for i, j in bonds:
            terms += [x*s[i]*s[j] for x in terms]
        for i, v in enumerate(terms):
            row[i] += v
    check(all(row == data[-m] for m, row in data.items()), "spin flip")
    return data


@lru_cache(None)
def get_data():
    return cylinder_data()


def test_tilt(mutant=""):
    data = get_data()
    degree = 6
    # Scale both observables and magnetic insertion exactly with a=2^(-8).
    a = F(1, 256)
    field_unit = F(1, 32768)
    check(field_unit**8 == a**15, "mesh power")
    for pole in (F(1), F(3, 2)):
        weights = {m: pole**m for m in data}
        z = sum(row[0]*weights[m] for m, row in data.items())
        moment = [[sum(weights[m]*row[s]*m**n for m, row in data.items()) *
                   field_unit**n / (z*a**bin(s).count("1"))
                   for n in range(degree+1)] for s in range(16)]

        @lru_cache(None)
        def joint(s, n):
            # Pick one distinguished bond. Its cumulant block can take
            # any subset of the n labeled copies of the magnetization.
            v = moment[s][n]
            for piece in subsets(s):
                if not piece & (s & -s):
                    continue
                for j in range(n+1):
                    if piece != s or j != n:
                        v -= comb(n, j)*joint(piece, j)*moment[s ^ piece][n-j]
            return v

        def times(a1, b1):
            return [sum(a1[j]*b1[n-j] for j in range(n+1))
                    for n in range(degree+1)]

        # Independent route using ordinary Taylor coefficients and a
        # set-partition cumulant after division by the tilted denominator.
        quot = []
        for s in range(16):
            seq = []
            for n in range(degree+1):
                val = moment[s][n]/factorial(n)
                if mutant == "diagonals" and n == 2:
                    val -= 6*moment[s][0]*field_unit**2
                if mutant != "denominator":
                    val -= sum(seq[n-j]*moment[0][j]/factorial(j)
                               for j in range(1, n+1))
                seq.append(val)
            quot.append(seq)
        for s in (3, 7, 15):
            answer = [F(0)]*(degree+1)
            for p in partitions(s):
                val = [F(1)]+[F(0)]*degree
                for piece in p:
                    val = times(val, quot[piece])
                factor = (-1)**(len(p)-1)*factorial(len(p)-1)
                if mutant == "partition" and len(p) > 2:
                    factor = (-1)**(len(p)-1)
                for n in range(degree+1):
                    answer[n] += factor*val[n]
            for n, coeff in enumerate(answer):
                check(coeff*factorial(n) == joint(s, n), "tilted cumulant")
                if pole == 1 and n % 2:
                    check(coeff == 0, "odd response")
            # The centered second and third cumulants are moments.
            # At order four subtract the three pair products.
            def centered(mask):
                return sum(moment[t][0]*prod(-moment[1 << j][0]
                           for j in range(4) if (mask ^ t) >> j & 1)
                           for t in [0]+list(subsets(mask)))
            cen = centered(s)
            if s == 15:
                cen -= sum(centered(b)*centered(15 ^ b) for b in (3, 5, 9))
            check(cen == answer[0], "same-state centering")
    return "4096 states, two fields, 42 coefficients of orders 2..4"


def test_powers(mutant=""):
    d, eta, p = F(1, 8), F(1, 8), F(15, 8)
    if mutant == "summed-field":
        p = F(1)
    check(2-d == p and 2*p > 2 and p > 1, "flow exponent margins")
    check(d+eta < 1 and F(3, 2) < 2, "boundary and bond integrability")
    check(F(1, 4)+F(2, 3)+F(1, 12) == 1, "Holder exponents")
    check(4*d < 1 and 8*d < 2, "graph kernels")
    return "exact scaling, collision and contraction exponents"


def main():
    tests = [test_secular, test_spectrum, test_boundary, test_gram, test_lists,
             test_tilt, test_powers]
    print("PC-13175 | exact finite checks | integer and rational arithmetic")
    for test in tests:
        print("PASS", test.__name__, "-", test())
    failures = [
        (test_secular, "phase", "secular polynomial"),
        (test_spectrum, "extra-end", "transfer trace"),
        (test_boundary, "pf-sign", "boundary Pfaffian square"),
        (test_gram, "wedge-sign", "reflected Gram identity"),
        (test_lists, "cut-kernel", "conditional integral preservation"),
        (test_tilt, "denominator", "tilted cumulant"),
        (test_tilt, "diagonals", "tilted cumulant"),
        (test_tilt, "partition", "tilted cumulant"),
        (test_powers, "summed-field", "flow exponent margins"),
    ]
    for test, mutation, expected in failures:
        try:
            test(mutation)
        except Discrepancy as exc:
            if str(exc) != expected:
                raise
            print("REJECT", mutation, "-", expected)
        else:
            raise Discrepancy("undetected mutation " + mutation)
    print(f"PASS {len(tests)} positive families and {len(failures)} negative controls")
    print("Finite checks only. External estimates and limiting arguments require proof review.")


if __name__ == "__main__":
    main()
