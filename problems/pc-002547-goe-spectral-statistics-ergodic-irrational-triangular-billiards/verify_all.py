"""PC-2547 exact finite checks. No data files, floating point, network or workers."""
from collections import Counter
from fractions import Fraction as F
from math import gcd, isqrt

ZERO, ONE = F(0), F(1)


class Rejected(Exception):
    pass


def check(ok, label):
    if not ok:
        raise Rejected(label)


def reference(n, include_diagonal=False):
    cap = 6 * n
    counts = Counter()
    for m in range(1, isqrt(cap) + 1):
        hi = min(m - 1 + int(include_diagonal), isqrt(cap - m*m))
        for l in range(1, hi + 1):
            counts[m*m+l*l] += 1
    seq = sorted(counts.elements())
    check(len(seq) >= 2*n, "reference cutoff")
    a, b = seq[n-1], seq[2*n-1]
    check((len(seq), a, b) == (153878, 167765, 335029), "reference endpoints")
    jumps = sum(a < e <= b for e in counts)
    pairs = sum(p*p for e, p in counts.items() if a < e < b)
    check((jumps, pairs) == (36555, 160899), "reference pair counts")
    check(sum(x == y for x, y in zip(seq[n-1:2*n-1], seq[n:2*n]))
          == n-jumps, "index window")
    return a, b, jumps, pairs


def kernel(d, length, linear=-9):
    z = abs(F(d, length))
    return length * max(ZERO, 1-z)**3 * (2 + linear*z - 3*z*z) / 30


def finite(a, b, jumps, pairs, factor=1000):
    n, length, threshold = 65536, F(1, 4), F(1, 200)
    delta = F(1, factor*n)
    # Square rational bounds to enclose the area and perimeter coefficients.
    check((F(22, 7)/8)**2 < F(2, 5)**2 * (1-delta**2), "area bound")
    check((F(7, 2)/4)**2 < 1-delta, "perimeter bound")
    check((1-delta)*a > 10000 and F(3, 8)-F(1, 200) > F(1, 3),
          "derivative bound")
    width = F(2, 5)*2*delta*b
    sep = (1-2*delta*b)/3
    check(width < threshold and sep > length, "separation")
    check(F(n-jumps, n) > F(11, 25) > 2*threshold, "gap separation")
    upper = F(2, 5)*(b-a+2*delta*b)
    ratio = pairs*kernel(width, length)/upper/(length/15)
    check(ratio > F(21, 10), "rigidity separation")
    return width, sep, ratio


def direct_residual(points, start, length):
    # Subtract the fitted constant and centered linear term on [0,1].
    # At quadrature endpoints only the limit from the current piece matters.
    r = [F(y-start, length) for y in points if start <= y <= start+length]
    sq = sum((1-max(x, y) for x in r for y in r), ZERO)
    avg = sum((1-x for x in r), ZERO)
    centered = sum((x*(1-x)/2 for x in r), ZERO)
    return sq - avg*avg - 12*centered*centered


def integrated_fit(points, length):
    # Six-point closed Newton-Cotes, exact through degree five.
    knots = sorted({y-t for y in points for t in (0, length)})
    weights = (19, 75, 50, 50, 75, 19)
    total = ZERO
    for a, b in zip(knots, knots[1:]):
        for j, weight in enumerate(weights):
            u = a + F(j, 5)*(b-a)
            total += F(weight, 288)*(b-a)*direct_residual(points, u, length)
    return total


def count_cost(points, length, adjacent):
    knots = sorted({y-i*length for y in points for i in range(2+int(adjacent))})
    total = ZERO
    for a, b in zip(knots, knots[1:]):
        mid = F(a+b, 2)
        c = sum(mid < y <= mid+length for y in points)
        if adjacent:
            c -= sum(mid+length < y <= mid+2*length for y in points)
        total += (b-a)*c*c
    return total


def observables(linear=-9, haar=4):
    for j in range(6):
        weights = (19, 75, 50, 50, 75, 19)
        check(sum(w*F(k, 5)**j for k, w in enumerate(weights)) == F(288, j+1),
              "quadrature")
    tests = [(0,), (0, 0, 1, 3, 3), (F(-1, 2), 0, F(1, 5), F(1, 5), 1, F(7, 4))]
    trials = 0
    for points in tests:
        for s in (F(1, 4), F(1), F(3, 2), F(9, 2)):
            rhs = sum(kernel(x-y, s, linear) for x in points for y in points)
            check(integrated_fit(points, s) == rhs, "projection kernel")
            v = count_cost(points, s, False)
            check(v == sum(max(ZERO, s-abs(x-y)) for x in points for y in points),
                  "pair overlap")
            check(haar*v-count_cost(points, 2*s, False) == count_cost(points, s, True),
                  "adjacent counts")
            # For the void formula use a window longer than s.
            full = tuple(points) + (points[-1]+2*s,)
            knots = sorted({u for x in full for u in (x, x-s)
                            if full[0] <= u <= full[-1]-s})
            void = sum((b-a for a, b in zip(knots, knots[1:])
                        if not any(F(a+b, 2) < x <= F(a+b, 2)+s for x in full)), ZERO)
            check(void == sum(max(ZERO, b-a-s) for a, b in zip(full, full[1:])),
                  "void formula")
            trials += 1
    return trials


def mellin(cubic=1):
    # Also checks the Taylor coefficients of H and J at zero frequency.
    def transform(p):
        return 2*(F(1, p+1)-F(2, p+2)+F(cubic, p+4))
    for p in range(17):
        check((p+1)*(p+2)*(p+4)*transform(p) == -2*(p-2), "Euler identity")
    check(transform(1) == F(1, 15) and transform(2) == 0, "normalization")
    check(-transform(4)/12 == F(1, 720) and -F(4-2**4, 12) == 1,
          "zero frequency")


def sin_int(k):
    return F(2, k) if k % 2 else ZERO


def coscos(p, q):
    # Integral on 0<y<x<pi in the basis (1, pi^2).
    if q:
        return (sin_int(q+p)+sin_int(q-p))/(2*q), ZERO
    if p:
        return F(-2 if p % 2 else 0, p*p), ZERO
    return ZERO, F(1, 2)


def sinsin(p, q):
    if not q:
        return ZERO
    return (sin_int(p)-(sin_int(p+q)+sin_int(p-q))/2)/q


def orbit(pair):
    m, l = pair
    return ((m, l, 1), (l, m, -1))


def direct_entry(row, col):
    # pi^2 times the two perturbation coefficients. Act on the column
    # by -(d_xx-d_yy) and -2d_xy, then integrate the products exactly.
    diag, pi2, shear = ZERO, ZERO, ZERO
    for a, b, r in orbit(row):
        for m, l, c in orbit(col):
            for i in (-1, 1):
                for j in (-1, 1):
                    p, q = a+i*m, b+j*l
                    val, extra = coscos(p, q)
                    weight = r*c*i*j*(m*m-l*l)
                    diag += weight*val
                    pi2 += weight*extra
                    shear -= 2*r*c*m*l*sinsin(p, q)
    check(pi2 == 0, "zero constant mode")
    return diag, shear


def waves(pair):
    for m, l, c in orbit(pair):
        for i in (-1, 1):
            for j in (-1, 1):
                yield i*m, j*l, -i*j*c


def reflected_entry(row, col, sign=1):
    diag, shear = ZERO, ZERO
    for a, b, r in waves(row):
        for m, l, c in waves(col):
            p, q = a-m, b-l
            if (p+q) % 2:
                diag += sign*F(-r*c*(a*m-b*l), 2*(p+q)*(p-q))
            if p % 2 and q % 2:
                shear += F(-r*c*(a*l+b*m), 2*p*q)
    return diag, shear


def fourier(sign=1):
    modes = [(m, l) for m in range(2, 11) for l in range(1, m) if m*m+l*l <= 100]
    modes.sort(key=lambda p: (p[0]*p[0]+p[1]*p[1], p))
    energies = [m*m+l*l for m, l in modes]
    check(energies.count(65) == 2, "degenerate eigenspace")
    matrix = []
    for i, row in enumerate(modes):
        entries = []
        for j, col in enumerate(modes):
            val = reflected_entry(row, col, sign)
            check(direct_entry(row, col) == val, "folded matrix")
            b, c = val
            entries.append((2*b+c)/1000 + (energies[i] if i == j else 0))
        matrix.append(entries)
    check(matrix == [list(x) for x in zip(*matrix)], "symmetry")
    return matrix, energies



def inertia(matrix, x):
    # Unpivoted exact LDL on prescribed nonsingular test cuts.
    a = [list(row) for row in matrix]
    n = len(a)
    negative = 0
    for i in range(n):
        a[i][i] -= x
    for i in range(n):
        pivot = a[i][i]
        check(pivot != 0, "LDL pivot")
        negative += int(pivot < 0)
        for j in range(i+1, n):
            factor = a[i][j]/pivot  # Only the upper triangle is updated.
            for k in range(j, n):
                a[j][k] -= factor*a[i][k]
    return negative


def charpoly(matrix):
    # Independent check via the integer characteristic polynomial of scale*H.
    n, scale = len(matrix), 10  # Cuts are in tenths.
    for row in matrix:
        for entry in row:
            d = entry.denominator
            scale *= d // gcd(d, scale)
    a = [[int(v*scale) for v in row] for row in matrix]
    sparse = [[(j, v) for j, v in enumerate(row) if v] for row in a]
    b = [[int(i == j) for j in range(n)] for i in range(n)]
    poly = [1]
    for k in range(1, n+1):
        cols = list(zip(*b))
        b = [[sum(v*col[j] for j, v in row) for col in cols] for row in sparse]
        coeff, rem = divmod(-sum(b[i][i] for i in range(n)), k)
        check(rem == 0, "integral characteristic coefficients")
        poly.append(coeff)
        for i in range(n):
            b[i][i] += coeff
    check(not any(any(row) for row in b), "Cayley-Hamilton")
    return scale, poly


def root_count(scale, poly, x):
    # Descartes is exact when all roots are real. Count positive roots
    # of det((scale*x-z)I - scale*H) by translating with Horner's rule.
    u = scale*x
    check(u.denominator == 1, "integral cut")
    p = [1]
    for c in poly[1:]:
        p = [u.numerator*v-w for v, w in zip(p+[0], [0]+p)]
        p[0] += c
    check(p[0] != 0, "cut misses spectrum")
    signs = [v > 0 for v in p if v]
    return sum(a != b for a, b in zip(signs, signs[1:]))


def check_inertia(matrix, energies):
    # B = (pi^2/1000) [[2,1],[1,-2]]. Only a finite compression here.
    cuts = [F(i, 10) for i in (49, 51, 131, 369, 401, 499, 501, 648, 649,
                              650, 651, 652, 735, 848, 849, 850, 851, 852, 990)]
    counts = []
    scale, poly = charpoly(matrix)
    for x in cuts:
        count = inertia(matrix, x)
        check(count == root_count(scale, poly, x), "independent root count")
        counts.append(count)
        ref = sum(e <= x for e in energies)
        ids = [j for j, e in enumerate(energies) if abs(e-x) > F(1, 20)]
        d = len(energies)-len(ids)
        hs = ZERO
        for i in ids:
            for j in ids:
                val = matrix[i][j] - (energies[i] if i == j else 0)
                hs += val*val/abs((energies[i]-x)*(energies[j]-x))
        check(abs(count-ref) <= 2*d+hs, "finite inertia comparison")
        # delta < 1/40 by pi < 22/7 and sqrt(5) < 5/2.
        check(sum(41*e <= 40*x for e in energies) <= count
              <= sum(39*e <= 40*x for e in energies), "min-max comparison")
    check(counts == sorted(counts), "count monotonicity")
    return counts


def lattice():
    # Check the overlap step of (5) by independent event and pair summations.
    # Use J=[R^2,2R^2], C1=1. Both perpendicular signs are included.
    trials, overlaps = 0, 0
    for r in (16, 32, 48):
        lo, hi = r*r, 2*r*r
        cap = isqrt(hi+r)
        points = [(i, j, i*i+j*j) for i in range(-cap, cap+1)
                  for j in range(-cap, cap+1) if lo-r <= i*i+j*j <= hi+r]
        for a, b in ((1, 0), (1, 1), (2, 1), (-1, 3), (0, -2), (3, 3)):
            for s, big in ((1, 1), (1, r), (2, 4), (4, 4), (2, r//2)):
                events = Counter()
                members = []
                for i, j, e in points:
                    f = (i+a)**2+(j+b)**2
                    left, right = max(e-s, f-big, lo), min(e+s, f+big, hi)
                    if left < right:
                        events[left] += 1
                        events[right] -= 1
                        members.append((left, right, i, j, e))
                total, last, height = 0, lo, 0
                for pos in sorted(events):
                    total += (pos-last)*height**2
                    height += events[pos]
                    last = pos
                check(height == 0, "event cancellation")
                pair_sum = 0
                for l, u, i, j, e in members:
                    for ll, uu, ii, jj, ee in members:
                        length = min(u, uu)-max(l, ll)
                        if length <= 0:
                            continue
                        pair_sum += length
                        overlaps += 1
                        check(abs(e-ee) <= 2*s and length <= 2*s, "overlap support")
                        if (i*b-j*a >= 0) == (ii*b-jj*a >= 0):
                            h2 = (i-ii)**2+(j-jj)**2
                            check(h2*(a*a+b*b) <= (10*big)**2, "same side chord")
                            if h2:
                                g = gcd(i-ii, j-jj)
                                check(((e-ee)-h2) % (2*g) == 0, "primitive line")
                check(total == pair_sum, "strip second moment")
                trials += 1
    return trials, overlaps


def divisors(n):
    for d in range(1, isqrt(n)+1):
        if n % d == 0:
            yield d
            if d*d != n:
                yield n//d


def mobius(m):
    k, val = 2, 1
    while k*k <= m:
        if m % k == 0:
            m //= k
            val *= -1
            if m % k == 0:
                return 0
        k += 1
    return -val if m > 1 else val


def arithmetic(two_sign=-1):
    cap = 4096
    radius = isqrt(cap)
    reps = Counter(i*i+j*j for i in range(-radius, radius+1)
                   for j in range(-radius, radius+1) if 0 < i*i+j*j <= cap)
    chi = lambda m: (0, 1, 0, -1)[m % 4]
    tau = [0] + [sum(1 for _ in divisors(m)) for m in range(1, cap+1)]
    # Coefficients of L_chi^2 / (zeta(2s) (1+2^-s)).
    g = [0]*(cap+1)
    for k in range(1, radius+1):
        scale, sign = k*k, mobius(k)
        while scale <= cap:
            for m in range(1, cap//scale+1):
                g[m*scale] += sign*chi(m)*tau[m]
            scale *= 2
            sign *= two_sign
    for m in range(1, cap+1):
        check(reps[m] == 4*sum(chi(d) for d in divisors(m)), "two squares")
        rhs = 16*sum(g[d]*tau[m//d] for d in divisors(m))
        check(reps[m]**2 == rhs, "diagonal series")
        odd, power = m, 1
        while odd % 2 == 0:
            power *= 2
            odd //= 2
        c1 = abs(2*power-3)*sum(divisors(odd))
        c2 = sum((-1)**(m+d)*d for d in divisors(m))
        check(c1 == c2, "shift coefficient")
    return cap


def growing_lengths(alternating=True):
    # Integrate k=K_1 and check the off-diagonal rearrangement in Section 5.
    coefficients = [2, -15, 30, -20, 0, 3]
    check(sum(F(c, 30*(i+1)) for i, c in enumerate(coefficients)) == 0,
          "zero kernel integral")
    for j in range(7):
        z = F(j, 6)
        check(sum(F(c, 30)*z**i for i, c in enumerate(coefficients)) ==
              kernel(z, ONE), "kernel coefficients")
    lengths = (F(5, 2), F(7), F(71, 5), F(64), F(257, 2))
    for y in lengths:
        cap = y.numerator // y.denominator
        k = [kernel(h/y, ONE) for h in range(cap+1)]
        lhs, rhs = ZERO, ZERO
        for h in range(1, cap+1):
            odd = h
            while odd % 2 == 0:
                odd //= 2
            lhs += F(8*abs(2*(h//odd)-3)*sum(divisors(odd)), h)*k[h]
        for r in range(1, cap+1):
            base = sum(k[r::r], ZERO)
            alt = sum(((-1)**d*k[r*d] for d in range(1, cap//r+1)), ZERO)
            check(alt == 2*sum(k[2*r::2*r], ZERO)-base, "even index sum")
            inner = alt if alternating and r % 2 == 0 else base
            rhs += F(8, r)*inner
        check(lhs == rhs, "growing-length divisor sum")
    return len(lengths)


def controls(data):
    cases = (
        ("include diagonal modes", "reference endpoints", lambda: reference(65536, True)),
        ("enlarge shape range", "separation", lambda: finite(*data, factor=100)),
        ("drop pair multiplicity", "rigidity separation",
         lambda: finite(*data[:3], data[2]-1)),
        ("change kernel coefficient", "projection kernel", lambda: observables(linear=-8)),
        ("change adjacent weight", "adjacent counts", lambda: observables(haar=3)),
        ("reverse cubic sign", "Euler identity", lambda: mellin(-1)),
        ("reverse reflection sign", "folded matrix", lambda: fourier(-1)),
        ("reverse local factor at 2", "diagonal series", lambda: arithmetic(1)),
        ("erase alternating signs", "growing-length divisor sum",
         lambda: growing_lengths(False)),
    )
    for mutation, expected, test in cases:
        try:
            test()
        except Rejected as exc:
            check(str(exc) == expected, "unexpected failure in " + mutation)
            print("REJECTED", mutation, "|", expected)
        else:
            raise Rejected("mutation survived: " + mutation)
    return len(cases)


def main():
    print("PC-2547 | Partial Result | deterministic exact finite checks")
    data = reference(65536)
    print("window n=65536 | endpoints, transitions, interior ordered pairs:", *data)
    width, sep, ratio = finite(*data)
    print("group width <=", width, "| separation >=", sep)
    print("gaps <= 1/200:", 65536-data[2], "of 65536 | GOE probability <= 1/100")
    print("D_n(1/4) / ((1/4)/15) >=", ratio, "> 21/10")
    print("exact integrated projection, overlap, adjacent and void cases:", observables())
    mellin()
    print("Euler identity on degrees 0..16 and low-frequency constants: PASS")
    matrix, energies = fourier()
    print("folded vs direct triangle entries:", len(energies)**2, "x 2 coefficients")
    print("finite compression LDL = polynomial root counts:", *check_inertia(matrix, energies))
    print("strip tests, positive ordered overlaps:", *lattice())
    print("representations, diagonal series and shift identities through:", arithmetic())
    print("zero kernel integral and rearranged growing-length sums:", growing_lengths())
    rejected = controls(data)
    print("PASS |", rejected, "negative controls rejected at their intended checks")
    print("Finite certificate and identities only. Fixed-shape GOE remains open.")


if __name__ == "__main__":
    main()

