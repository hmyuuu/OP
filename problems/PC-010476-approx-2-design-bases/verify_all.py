#!/usr/bin/env python3
"""PC-10476 certificates. Python 3.10+ standard library, no data files or floats.
Run with OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 verify_all.py
"""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import lcm

if not __debug__:
    raise SystemExit("Do not disable assertions.")

# (dimension, number of bases) -> (error, Cayley denominator, packed generators).
# Each row stores imaginary diagonal followed by the real and imaginary parts
# of strict upper entries, in lexicographic (i,j) order.
# fmt: off
WITNESSES = {
    (4, 3): ("707/1000", 1000, [
        [-194, -152, -254, 54, -327, 635, 283, -729, -345, 293, -106, -459, -322, 489, -146, -57],
        [-82, -202, -183, -40, -343, 173, -39, -465, 49, -31, -255, -117, -199, -410, -159, 340],
    ]),
    (5, 3): ("823/1000", 2000, [
        [-470, -13, -427, -425, 97, -993, 164, 926, 164, -528, -74, 956, 374, 102, -244, 860, -101, -187, 410, -1156, 414, 155, 674, -313, 543],
        [465, -10, 24, 407, 388, -1083, -174, -145, -55, -415, 71, 445, -562, -175, -771, 230, 780, 520, 228, -249, -539, 727, 490, -743, -93],
    ]),
    (6, 4): ("713/1000", 10000, [
        [-676, 257, 2406, -635, -1278, -340, -2808, -50, -1006, -3017, 988, 3940, 1266, -3373, 3451, -555, 66, -4913, -1329, 1350, -1870, 2061, -3979, 1579, -1422, 1720, -4133, -2345, -2028, -2032, 1780, -4303, 4273, 88, -3934, 1283],
        [-1333, 6044, 1032, -835, 2232, 4781, -126, 5395, -930, 3922, 1867, 1560, -1949, -1185, -602, -3545, 3861, -4496, -4397, 681, -2521, 3605, 5058, -2626, 476, 2209, -2036, -121, -3415, 849, -2662, -3257, -168, 154, -1193, 3998],
        [-102, 1669, 813, -1963, 74, 2695, -1411, 1158, 3605, -1727, 2503, -1741, 3268, 2476, 3269, 3362, 3829, -1577, -657, 2723, -2163, 2867, 3643, 1355, 3017, 643, -3212, -22, 716, -2002, -3111, 1568, -3944, 1640, -1643, 915],
    ]),
    (6, 5): ("67/125", 10000, [
        [1558, 1346, -21, 4991, -770, 998, 5367, -374, 1148, 271, 3912, -4516, -1576, -50, 2560, 4242, 160, 5330, -1282, -856, 1087, -4396, 2879, -597, 3500, 3851, -1499, 2162, -688, 2945, 4651, 37, -2583, -94, 3645, 723],
        [-1278, 440, -1392, -2135, -2048, -3831, -177, -3257, -1546, -2101, 4273, -2455, 2163, -1876, -3482, 2338, 4818, -900, -1524, 4145, -1536, 1275, -1768, 1916, -2968, -2633, 3003, -858, 914, 2115, -2243, -2366, -1061, 718, -2945, 2434],
        [-3788, -2145, -1767, 241, 894, -697, -5185, -2139, -1951, -1113, 571, -6374, 2646, 3507, 2482, -294, -545, -937, -1924, -525, 2498, -2675, 4580, 2792, -476, -4467, 2998, 4198, 1380, 5208, -761, -2854, 1859, -3972, 651, -653],
        [-1805, -552, 1074, 473, 149, -519, -2407, -200, -595, 650, 2748, 4902, -4667, -1632, 2142, 4839, -2670, -1944, -2909, 2626, -3314, -1048, -2960, -742, 5321, 1092, -3843, 1490, 3948, -490, 1395, 1463, -196, -2481, -1551, 4238],
    ]),
    (6, 6): ("99/250", 5000, [
        [-2407, 293, 348, 1296, 1247, -518, -420, 1317, 1124, -1224, -1502, 392, -110, 1995, -19, 1509, -229, 1969, 2707, -484, -208, -673, -2078, 166, 983, -400, 1202, 100, -1817, 33, -1825, -1192, -6, -638, -1420, 1459],
        [-1385, 737, 1421, 1780, 894, 2066, 2243, 1275, 1069, 2217, -363, -1560, -110, 1198, -751, 2330, -1819, -77, 421, -223, 2454, 905, -1652, 857, 595, -1570, -166, -2197, 1167, -100, -1875, -1231, 2003, -1261, 588, -315],
        [-1743, 1674, 349, -604, 775, 973, -1896, -228, 189, -1051, 2027, 595, 1277, 231, 1977, -911, -773, -1073, -1847, 1626, 620, -1240, 1195, 1702, 1210, -1441, 1484, 236, 1579, -1283, 1374, 463, -1819, -867, 1204, 1707],
        [-690, 1888, 2040, -1253, -363, 548, 951, 894, -292, 1637, 1191, 1032, 333, 2574, 102, 2375, -349, 1992, -557, -1370, -1222, 859, -596, 1251, -2612, 204, -1649, -1764, -569, -2307, 869, -1505, -1446, 71, 151, 10],
        [862, 1314, -190, -816, -1030, -605, -1689, -1506, 1701, 850, 26, -920, 999, -901, 1424, -320, -852, -101, -1823, -603, -1429, 415, 1017, 77, 1164, -1115, 1084, 863, 173, -1691, 1931, -28, 489, 882, -981, -1700],
    ]),
    (6, 7): ("219/1000", 2000, [
        [165, -962, -920, 100, -449, 428, -396, -467, -841, -477, 849, -31, -401, -377, -591, -620, 496, 738, -823, -419, 139, -805, -538, 80, -202, -109, 456, -992, 748, -218, -889, -321, 87, -1039, -394, 284],
        [-142, -34, -384, -520, -186, -222, 581, -372, 335, 589, -289, 240, -976, -540, 774, 921, -1022, -534, 548, 386, 674, -26, 145, -565, 88, 770, -522, -488, 855, -81, 535, -762, -1093, 300, 69, -284],
        [294, 193, -697, 147, -144, 951, -729, -679, 365, 952, 229, 20, 735, 256, 481, 976, -565, -240, -581, -451, 457, -199, 241, -696, 297, 816, 608, -338, 21, -452, 714, 297, -691, 971, -429, 555],
        [-358, 816, -572, -485, 194, -237, 114, 579, -1232, -226, -534, -1336, -715, -301, -669, 1212, -684, -753, -431, -808, -285, -316, 3, -664, 1164, -684, 18, 633, -1051, -522, -178, -557, 411, -221, 661, -494],
        [-439, -85, 548, -496, -861, -592, 1108, 392, -406, -529, -738, 616, -37, 200, 84, -1158, 288, -773, -1, 247, -832, -346, -21, -77, -11, 726, -568, 119, -210, 731, 135, 821, -59, -611, -17, -817],
        [323, -22, 23, 1065, -239, -731, -536, -152, -544, 9, -674, 358, 28, 883, -229, -878, -142, -741, 298, 872, -410, -367, -604, 239, 602, -734, 129, -142, 1158, 437, 112, 722, -226, -88, -411, 785],
    ]),
}

# fmt: on


def bound2(d, m):
    """Parity-corrected lower bound on the squared relative error."""
    s = d * (d + 1) // 2
    return Q(s, 2 * (s // 2)) * Q((d - 1) * (d + 1 - m), 2 * d * m)


# Gaussian integers as pairs, since Python complex would round large entries.
Z, ONE = (0, 0), (1, 0)
RAD = 1  # a+b*sqrt(-RAD), changed locally to 3 for the doubled example


def plus(z, w):
    return z[0] + w[0], z[1] + w[1]


def minus(z, w):
    return z[0] - w[0], z[1] - w[1]


def bar(z):
    return z[0], -z[1]


def scale(c, z):
    return c * z[0], c * z[1]


def mul(z, w):
    a, b = z
    c, d = w
    return a * c - RAD * b * d, a * d + b * c


def norm2(z):
    return z[0] ** 2 + RAD * z[1] ** 2


def dot(v, w):
    a = b = 0
    for (x, y), (r, s) in zip(v, w):
        a += x * r + RAD * y * s
        b += y * r - x * s
    return a, b  # v times conjugate of w


def strip(t, i):
    return t[:i] + t[i + 1 :]


def cayley(d, L, values):
    """Return columns of det(LI-K) U, and their common squared norm."""
    assert len(values) == d * d
    ix = tuple(range(d))
    K = [[Z] * d for _ in ix]
    it = iter(values)
    for i in ix:
        K[i][i] = (0, next(it))
    for i, j in combinations(ix, 2):
        x, y = next(it), next(it)
        K[i][j], K[j][i] = (x, y), (-x, y)
    A = [[minus((L * (i == j), 0), K[i][j]) for j in ix] for i in ix]

    @lru_cache(None)
    def det(rows, cols):
        if not rows:
            return ONE
        ans = Z
        for pos, j in enumerate(cols):
            z = mul(A[rows[0]][j], det(rows[1:], strip(cols, pos)))
            ans = (minus if pos % 2 else plus)(ans, z)
        return ans

    D = det(ix, ix)
    assert norm2(D) > 0
    cols = []
    for j in ix:
        v = []
        for i in ix:
            cofactor = scale((-1) ** (i + j), det(strip(ix, j), strip(ix, i)))
            v.append(minus(scale(2 * L, cofactor), D if i == j else Z))
        # Independently verify the Cayley equation.
        assert all(dot(A[i], list(map(bar, v))) == mul(D, plus((L * (i == j), 0), K[i][j])) for i in ix)
        cols.append(v)
    det.cache_clear()
    return cols, norm2(D)


def pivots(H):
    """Signs via exact fraction-free Hermitian elimination.
    Count positive leading principal minors before the first nonpositive one.
    The input stores the lower triangle only. Each tested integer is a minor.
    """
    a = [row[:] for row in H]
    n = len(a)
    prev = 1
    for k in range(n):
        pivot, im = a[k][k]
        assert im == 0
        if pivot <= 0:
            return k, pivot
        for i in range(k + 1, n):
            for j in range(k + 1, i + 1):
                v = minus(scale(pivot, a[i][j]), mul(a[i][k], bar(a[j][k])))
                x, r = divmod(v[0], prev)
                y, t = divmod(v[1], prev)
                assert r == t == 0
                a[i][j] = x, y
        prev = pivot
    return n, prev


def check_quadratic(d, bases, eps):
    """Direct moments in a non-normalized symmetric basis. No spectral estimates."""
    m = len(bases)
    ix = range(d)
    rays = []
    for cols, N in bases:
        assert len(cols) == d and N > 0 and all(len(v) == d for v in cols)
        assert all(
            dot(v, w) == (N * (i == j), 0) for i, v in enumerate(cols) for j, w in enumerate(cols)
        )
        rays.extend((v, N) for v in cols)
    assert all(norm2(dot(v, w)) < L * M for (v, L), (w, M) in combinations(rays, 2))
    pairs = list(combinations_with_replacement(ix, 2))
    s = len(pairs)
    r = [1 if i == j else 2 for i, j in pairs]
    H = [[Z] * (i + 1) for i in range(s)]
    common = lcm(*(N * N for cols, N in bases))
    first = [[Z] * d for _ in ix]
    for cols, N in bases:
        rows = list(zip(*cols))
        for i in ix:
            for j in ix:
                first[i][j] = plus(first[i][j], scale(common // N, dot(rows[i], rows[j])))
        F = [[scale(r[a], mul(v[i], v[j])) for v in cols] for a, (i, j) in enumerate(pairs)]
        for i in range(s):
            for j in range(i + 1):
                H[i][j] = plus(H[i][j], scale(common // (N * N), dot(F[i], F[j])))
    assert all(first[i][j] == (common * m * (i == j), 0) for i in ix for j in ix)
    assert sum(H[i][i][0] // r[i] for i in range(s)) == m * d * common

    def side(sign, e):
        # sign +1 tests the lower inequality, -1 the upper.
        p, q = e.numerator, e.denominator
        B = [[scale(sign * q * (d + 1), v) for v in row] for row in H]
        for i in range(s):
            B[i][i] = plus(B[i][i], (2 * m * common * r[i] * (p - sign * q), 0))
        return pivots(B)

    left, right = side(1, eps), side(-1, eps)
    assert left[0] == right[0] == s
    return side


def finite_certificates():
    print("Rational bases | exact unitarity, distinct rays, first moment, strict operator bounds")
    for (d, m), (tol, L, entries) in WITNESSES.items():
        e = Q(tol)
        ix = range(d)
        bases = [([[(int(i == j), 0) for i in ix] for j in ix], 1)]
        bases += [cayley(d, L, row) for row in entries]
        assert len(bases) == m
        side = check_quadratic(d, bases, e)
        s = d * (d + 1) // 2
        prev = bound2(d, m - 1)
        assert (m - 1) * d < s or e * e < prev
        reason = "rank" if (m - 1) * d < s else f"previous error^2 >= {prev}"
        print(f"d={d} m={m} rays={d * m} eps={e} positive minors={s}+{s} | {reason}")
        if (d, m) == (6, 7):
            tests = [side(sign, Q(218, 1000)) for sign in [1, -1]]
            assert any(det < 0 for _, det in tests)
            print(
                "CONTROL same 7 bases at eps=109/500: FAIL as expected | negative minors",
                [(label, i + 1) for label, (i, det) in zip(["lower", "upper"], tests) if det < 0],
            )


def field(q):
    """Small finite fields with a polynomial basis in increasing powers."""
    mods = {4: (2, 0b111), 8: (2, 0b1011), 9: (3, 10), 16: (2, 0b10011), 32: (2, 0b100101)}
    p, mod = mods.get(q, (q, q))

    def add(x, y):
        if p == 2:
            return x ^ y
        if q == 9:
            return (x + y) % 3 + 3 * ((x // 3 + y // 3) % 3)
        return (x + y) % q

    def times(x, y):
        if q == 9:  # i^2 = -1
            a, b, c, d = x % 3, x // 3, y % 3, y // 3
            return (a * c - b * d) % 3 + 3 * ((a * d + b * c) % 3)
        if p != 2:
            return x * y % q
        out = 0
        while y:
            if y & 1:
                out ^= x
            x <<= 1
            if x >= q:
                x ^= mod
            y >>= 1
        return out

    def tr(x):
        t = 0
        power = 1
        while power < q:
            t = add(t, x)
            y = 1
            for _ in range(p):
                y = times(y, x)
            x, power = y, power * p
        assert t < p
        return t

    F = range(q)
    assert all({times(a, x) for x in F} == set(F) for a in F if a)
    assert any(tr(x) for x in F)
    return p, add, times, tr


def cyc_product(x, y):
    n = len(x)
    return [sum(x[j] * y[(i - j) % n] for j in range(n)) for i in range(n)]


def cyc_equal(x, c):
    # At a prime-order primitive root, equality to c iff x-c is constant.
    return x[0] - c == x[1] and len(set(x[1:])) == 1


def gram_check(q, slopes):
    """Build tensor-square Gram directly from individual rays at prime roots."""
    p, add, times, tr = field(q)
    F = range(q)
    rays = [[tr(times(x, add(times(a, x), b))) for x in F] for a in slopes for b in F]
    size = len(rays)
    A = [[None] * size for _ in rays]
    for i, v in enumerate(rays):
        for j, w in enumerate(rays):
            h = [0] * p
            for a, b in zip(v, w):
                h[(b - a) % p] += 1
            auto = cyc_product(h, [h[-k] for k in range(p)])
            assert cyc_equal(auto, q * q if i == j else 0 if i // q == j // q else q)
            A[i][j] = cyc_product(h, h)
            if i == j:
                A[i][j][0] -= q * q
    # A=q^2(Gram-I); check (Gram-I)^2=(m-1)I/q.
    for i, j in combinations_with_replacement(range(size), 2):
        row = [cyc_product(A[i][k], A[k][j]) for k in range(size)]
        if not cyc_equal(list(map(sum, zip(*row))), (len(slopes) - 1) * q**3 * (i == j)):
            return False
    return True


def sharp_examples():
    print("Prime-power examples | direct cyclotomic Gram checks")
    for q, slopes in [(3, [0, 1]), (7, [0, 1, 2, 4])]:
        assert gram_check(q, slopes)
        assert bound2(q, len(slopes)) == Q(len(slopes) - 1, q)
        print(f"d={q} slopes={slopes} | (Gram-I)^2={bound2(q, len(slopes))} I, optimal")
    assert not gram_check(7, [0, 1, 2, 3])
    print("CONTROL d=7 slopes=[0, 1, 2, 3]: FAIL as expected | squared deviation is not scalar")
    assert gram_check(5, [0, 1])  # the two deleted bases for d=5, m=4
    assert Q(1, 4) + Q(3, 4) * Q(9, 20) < Q(3, 5)  # 1/sqrt(5) < 9/20
    assert Q(1, 5) < Q(9, 20) ** 2 and Q(3, 5) ** 2 < bound2(5, 3)
    print("d=5 deleted pair | (Gram-I)^2=1/5 I, four-base error=(1+3/sqrt(5))/4")
    for d in range(2, 257):
        assert bound2(d, d) == Q(d * (d + 1) // 2, 2 * (d * (d + 1) // 4)) * Q(d - 1, 2 * d * d)
        assert (Q(d - 1, 2 * d) ** 2 > bound2(d, d)) == (d >= 4)
        assert (d * (d + 1) // 2 - d) * Q(1, d) == d * Q(d - 1, 2 * d)
    assert Q(3, 8) ** 2 < bound2(4, 3)
    assert Q(2, 5) ** 2 < bound2(5, 4)
    assert Q(1, 4) + Q(3, 4) * Q(2, 5) > Q(1, 2) and Q(1, 2) ** 2 > bound2(5, 4)
    assert Q(2, 5) ** 2 < Q(1, 5)
    for d in [4, 5, 6, 7]:
        print(
            f"d={d} exclusion levels |",
            ", ".join(f"m={m}: eps^2>={bound2(d, m)}" for m in range((d + 2) // 2, d + 1)),
        )


def complete_moment(d):
    """Build the complete moment in raw ordered tensor coordinates.
    Verify its entries and the unscaled sum with the coordinate basis removed.
    Each flat entry is represented by its phase exponent, ignoring 1/sqrt(d).
    """
    p, add, mul_field, trace = field(d)
    phases = []
    F = range(d)
    if p == 2:
        order = 4

        def exponent(a, b, x):
            terms = [1 << i for i in range(d.bit_length() - 1) if x & (1 << i)]
            linear = 2 * trace(mul_field(x, b))
            return (
                linear
                + sum(
                    (1 if y == z else 2) * trace(mul_field(a, mul_field(y, z)))
                    for y, z in combinations_with_replacement(terms, 2)
                )
            ) % 4

        def equals(counts, target):
            return counts[0] - counts[2] == target and counts[1] == counts[3]
    else:
        order = p

        def exponent(a, b, x):
            return trace(add(mul_field(a, mul_field(x, x)), mul_field(x, b)))

        equals = cyc_equal
    for a, b in product(F, repeat=2):
        phases.append(tuple(exponent(a, b, x) for x in F))
    for i, j in combinations_with_replacement(range(d * d), 2):
        v, w = phases[i], phases[j]
        diffs = [(x - y) % order for x, y in zip(v, w)]
        counts = [diffs.count(t) for t in range(order)]
        squared = cyc_product(counts, [counts[-t] for t in range(order)])
        assert equals(squared, d * d if i == j else 0 if i // d == j // d else d)
    for i, j, k, l in product(F, repeat=4):
        counts = [0] * order
        for v in phases:
            counts[(v[i] + v[j] - v[k] - v[l]) % order] += 1
        # 2 Pi_sym - sum |ii><ii|, with omitted factor 1/d^2.
        target = d * d * ((i == k and j == l) + (i == l and j == k) - (i == j == k == l))
        assert equals(counts, target)
    # All terms from the coordinate basis have weight 1; the full sum is 2 Pi_sym.
    print(f"d={d} | all {d + 1} bases MUB, all {d**4} tensor entries OK before/after deletion")


def rational_selection(q, K, S):
    """Independent lexicographic selection using I-C[S,S]^2 only.
    q*(I-C^2) = q*I-K K^T after the sign conjugation in section 3.
    """
    h = len(S)

    def det(A):
        if not A:
            return 1
        if len(A) == 1:
            return A[0][0]
        a = [row[:] for row in A]
        div = 1
        for k in range(len(A) - 1):
            pivot = a[k][k]
            if not pivot:
                return 0  # Inputs are PSD, a zero pivot implies singularity.
            assert pivot > 0
            for i in range(k + 1, len(A)):
                for j in range(k + 1, len(A)):
                    a[i][j], r = divmod(pivot * a[i][j] - a[i][k] * a[k][j], div)
                    assert r == 0
            div = pivot
        return a[-1][-1]

    for R in combinations(range(q + 1), h):
        A = [[q * (a == b) - sum(K[a][t] * K[b][t] for t in R) for b in R] for a in R]
        D = det(A)
        if not D:
            continue
        cof = sum(det([strip(row, i) for row in strip(A, i)]) for i in range(h))
        if q * cof <= h * h * D:
            assert R == S
            print(f"q={q} | selected half={S}, trace((I-C_S^2)^-1)={Q(q * cof, D)} <= {h * h}")
            return
    raise AssertionError("No half-set selected")


def odd_selection(q):
    """Test the coefficient and trace bounds over exact quadratic rings."""
    _, add, times, _ = field(q)
    F, L = range(q), range(q + 1)
    h = (q + 1) // 2
    minus_one = next(i for i in F if add(1, i) == 0)
    squares = {times(x, x) for x in F}

    def chi(x):
        return 0 if not x else 1 if x in squares else -1

    sigma = chi(minus_one)

    def entry(a, b):
        if a == b:
            return 0
        if a == q or b == q:
            return 1 if b == q else sigma
        return chi(add(b, times(minus_one, a)))

    K = [[entry(a, b) for b in L] for a in L]
    assert all(sum(x * y for x, y in zip(K[i], K[j])) == q * (i == j) for i in L for j in L)

    # Represent a+b*t by (a,b), where t^2=sigma*q.  Either sign of t
    # just swaps the projection and its complement for the norm test.
    def prod(x, y):
        return x[0] * y[0] + sigma * q * x[1] * y[1], x[0] * y[1] + x[1] * y[0]

    @lru_cache(None)
    def determinant(I, J):
        if not I:
            return ONE
        v = Z
        for k, j in enumerate(J):
            x = (q * (I[0] == j), K[I[0]][j])
            t = prod(x, determinant(I[1:], strip(J, k)))
            v = (minus if k % 2 else plus)(v, t)
        return v

    sets = list(combinations(L, h))
    minors = {S: determinant(S, S) for S in sets}  # multiplied by (2q)^h
    inv = {S: tuple(i for i in L if i not in S) for S in sets}
    W, Y = Z, Z
    coeff = [[Z] * (q + 1) for _ in L]
    good = 0
    choice = None

    def nonnegative(x):
        a, b = x
        if sigma == -1:
            assert b == 0
            return a >= 0
        if a * b >= 0:
            return a >= 0 and b >= 0
        return a * (a * a - q * b * b) >= 0

    for S in sets:
        T = inv[S]
        ab = prod(minors[S], minors[T])
        W = plus(W, ab)
        num = Z
        for i, j in enumerate(S):
            R = strip(S, i)
            dR = scale(2 * q, determinant(R, R))
            rhs = minors[S]
            for k in T:
                changed = minors[tuple(sorted(R + (k,)))]
                rhs = plus(rhs, changed)
                coeff[j][k] = plus(coeff[j][k], prod(minors[T], changed))
            assert dR == rhs
            num = plus(num, prod(minors[T], dR))
        Y = plus(Y, num)
        # Count one member of each unordered pair and test both traces.
        if S[0] == 0 and nonnegative(ab) and not nonnegative(scale(-1, ab)):
            other = Z
            for i in range(h):
                R = strip(T, i)
                other = plus(other, prod(minors[S], scale(2 * q, determinant(R, R))))
            if nonnegative(minus(scale(4 * h * h, ab), plus(num, other))):
                good += 1
                if choice is None:
                    choice = (S if q in S else T)[:-1]
                    rational_selection(q, K, S)
    values = {coeff[j][k] for j in L for k in L if j != k}
    assert len(values) == 1
    B = values.pop()
    assert nonnegative(W) and not nonnegative(scale(-1, W))
    assert nonnegative(minus(W, scale(2, B)))
    assert Y == plus(scale(h, W), scale(q * (q + 1), B))
    assert nonnegative(minus(scale(2 * h * h, W), Y)) and good
    determinant.cache_clear()
    print(
        f"q={q} h={h} | Z>0, 2B<=Z, cofactor sum OK, good unordered partitions = {good}/{len(sets) // 2}"
    )
    return choice


def even_checks(d):
    """Full finite-field block checks. Also test the actual perturbed moment at d=4."""
    p, _, times, tr = field(d)
    assert p == 2
    F = range(d)
    r = d.bit_length() - 1
    h = d // 2
    H = [a for a in F if tr(a) == 0]
    assert len(H) == h

    def signs(x):
        return (-1) ** tr(x)

    def sq(x):
        return times(x, x)

    def qphase(a, x):
        bits = [1 << i for i in range(r) if (x >> i) & 1]
        return (
            sum(tr(times(a, sq(b))) for b in bits)
            + 2 * sum(tr(times(a, times(b, c))) for b, c in combinations(bits, 2))
        ) % 4

    ph = [[qphase(a, x) for x in F] for a in F]
    assert all(
        (ph[a][x] + ph[a][y] - ph[a][x ^ y]) % 4 == 2 * tr(times(a, times(x, y)))
        for x, y, a in product(F, repeat=3)
    )
    # In each nonzero block, row orthogonality across all slopes follows from distinct field labels.
    assert len({sq(x) for x in F}) == d
    assert all(sum(signs(times(a, x)) for a in F) == d * (x == 0) for x in F)
    labels = [sum(3**i * ((times(sq(x), x) >> i) & 1) for i in range(r)) for x in F]
    B = 3**r
    assert max(labels) * 2 < B
    good = bad = 0
    for t in range(1, d):
        reps = [x for x in F if x < (x ^ t)]
        z = [sq(x) ^ times(t, x) for x in reps]
        assert len(set(z)) == h
        values = [labels[x] + labels[x ^ t] for x in reps]
        assert len(set(values)) == h
        cols = [tuple(signs(times(a, b)) for b in z) for a in H]
        mult = 2 if 1 in z else 1
        assert all(cols.count(col) == mult for col in cols)
        rows = list(zip(*cols))
        assert all(rows.count(row) == mult for row in rows)
        assert all(sum(x * y for x, y in zip(u, v)) == 0 for u, v in combinations(set(cols), 2))
        if mult == 2:
            bad += 1
            j = next(a for a in F if times(a, sq(t)) == 1)
            assert all(cols[i] == cols[H.index(a ^ j)] for i, a in enumerate(H))
            assert all(rows[i] == rows[z.index(b ^ 1)] for i, b in enumerate(z))
        else:
            good += 1
    assert (good, bad) == (h, h - 1)
    # Check rational estimates used in the perturbation proof.
    u = Q(1, 8 * (d + 1))
    gap = Q(1, 65536 * (d + 1) ** 2 * B**2 * d**2)
    # eta <= u/2 <= 1/80, sqrt(eta) <= 1/8.
    y = u / 2
    assert y <= Q(1, 80) and y <= Q(1, 8) ** 2
    assert y / (1 - y) + Q(1, 8) / (1 - y) ** 2 + (1 + y) / (1 - y) ** 3 - 1 < Q(1, 2)
    assert 2 / (1 - 2 * u) <= 2 + Q(1, d + 1)
    assert gap == (u / (32 * B * d)) ** 2
    assert (2 + Q(1, d + 1)) * Q(d + 1, d + 2) <= 2 - gap
    assert Q(d + 1, d + 2) * 2 * (u / (32 * B * d)) ** 2 >= gap
    print(f"d={d} | {good} unitary blocks, {bad} paired blocks, separated labels, gap={gap}")
    if d == 4:
        # Exact powers of (L+i)/(L-i)=(L+i)^2/(L^2+1).
        L = 32 * (d + 1) * d * B
        base = (L * L - 1, 2 * L)
        den = L * L + 1
        powers = [ONE]
        for _ in range(max(H) * max(labels)):
            powers.append(mul(powers[-1], base))
        roots = [ONE, (0, 1), (-1, 0), (0, -1)]
        bases = [([[(int(i == j), 0) for i in F] for j in F], 1)]
        for a in H:
            cols = []
            for b in F:
                v = []
                for x in F:
                    k = a * labels[x]
                    z = mul(powers[k], roots[ph[a][x]])
                    v.append(scale(signs(times(b, x)) * den ** (a * max(labels) - k), z))
                cols.append(v)
            bases.append((cols, d * den ** (2 * a * max(labels))))
        check_quadratic(d, bases, 1 - gap)
        print("d=4 perturbed powers | exact full moment positive minors=10+10")


def mub_obstructions():
    """Check the generic characteristic polynomial in Laurent variables.
    Monomials are t^n times exp(i*(a A + b B + c C)), stored as (n,a,b,c).
    """
    from collections import Counter
    from itertools import permutations

    def determinant(edges):
        ans = Counter()
        for p in permutations(range(4)):
            inv = sum(p[i] > p[j] for i, j in combinations(range(4), 2))
            e = [0] * 4
            sign = (-1) ** inv
            for i, j in enumerate(p):
                if i == j:
                    e[0] += 1
                else:
                    sign *= -1
                    if (i, j) in edges:
                        k, v = edges[i, j]
                        e[k] += v
                    elif (j, i) in edges:
                        k, v = edges[j, i]
                        e[k] -= v
            ans[tuple(e)] += sign
        return {a: b for a, b in ans.items() if b != 0}

    got = determinant({(1, 2): (1, 1), (2, 3): (2, 1), (3, 1): (3, 1)})
    want = {(4, 0, 0, 0): 1, (2, 0, 0, 0): -6, (0, 0, 0, 0): 3}
    for w in product([0, 1], repeat=3):
        if not any(w):
            continue
        for sign in (1, -1):
            want[(sum(w) % 2,) + tuple(sign * v for v in w)] = -1
    assert got == want
    # Check the rim factorization identically by interpolation. Coefficients
    # have degree <=4 in both t and the rim cosine, so 5x5 points suffice.
    for t, r in product(range(5), repeat=2):
        assert t**4 - 6 * t * t + 8 * r**3 * t + 9 - 12 * r * r == (t * t + 2 * r * t - 3) * (
            t * t - 2 * r * t + 4 * r * r - 3
        )

    def poly(w):
        return 625 * w * w + 225 * w - 594

    lo, hi = Q(9, 10), Q(91, 100)
    assert poly(lo**2) < 0 < poly(hi**2)
    assert 2 * lo > Q(6, 5) and 25 * lo**2 > 9
    for w in [Q(0), Q(1, 2), Q(1)]:
        assert (25 * w - 9) ** 2 - 225 * (3 - 3 * w) == poly(w)
    # r* + sqrt(3-3 r*^2) < sqrt(3), and b(r*) > 707/1000.
    assert 3 - 3 * lo**2 < Q(76, 100) ** 2 and (hi + Q(76, 100)) ** 2 < 3
    assert (Q(12, 5) * (Q(707, 1000) + Q(1, 4)) - lo) ** 2 < 3 + lo**2
    print("d=4 MUB triples | Laurent determinant and balanced rim factorization OK")
    # A 3x3 symmetric sign matrix for d=5, either triangle sign.
    for a, b, c in product([1, -1], repeat=3):
        for x in range(-1, 3):
            assert x**3 - 3 * x - 2 * a * b * c == (x - 2 * a * b * c) * (x + a * b * c) ** 2
    assert Q(823, 1000) ** 2 < Q(4, 5)
    print("d=5 MUB triples | both triangle spectra give error^2=4/5")


def doubled_checks(q, slopes):
    """Check both Fourier restrictions, block labels and uniform norm bounds."""
    p, add, times, tr = field(q)
    F, d, k = range(q), 2 * q, (q - 1) // 2
    assert len(slopes) == k and all(s in F for s in slopes)
    neg = [next(y for y in F if add(x, y) == 0) for x in F]
    R = {add(times(x, x), times(x, x)) for x in F if x}
    N = set(F) - R - {0}
    assert len(R) == len(N) == k
    # Each restricted Gram entry is (q*delta-1 +/- G(2)*chi(b-a))/(2q).
    # Check this at the p-th root via exact counts, entry by entry.
    G = [0] * p
    for x in F:
        G[tr(add(times(x, x), times(x, x)))] += 1
    sq = {times(x, x) for x in F}
    K = []
    for a in slopes:
        row = []
        for b in slopes:
            v = add(b, neg[a])
            sign = 0 if not v else 1 if v in sq else -1
            row.append(sign)
            for residual, factor in [(R, 1), (N, -1)]:
                parts = [-sign * factor * x for x in G]
                for j in residual:
                    parts[tr(times(j, v))] += 2
                assert cyc_equal(parts, q * (a == b) - 1)
        K.append(row)
    # Verify singular-value bounds for both Gram matrices by Sylvester.
    # Test both signs directly using G(2)^2=chi(-1)*q.
    h = k + 1
    sig = Q(1, 2 * h)
    t2 = q if neg[1] in sq else -q
    for factor in [1, -1]:

        def mulg(z, w):
            return (z[0] * w[0] + t2 * z[1] * w[1], z[0] * w[1] + z[1] * w[0])

        @lru_cache(None)
        def minor(I, J, factor=factor):
            if not I:
                return ONE
            v = Z
            for a, j in enumerate(J):
                i = I[0]
                y = ((4 * h * h * q - 2 * q) * (i == j) - 4 * h * h, 4 * h * h * factor * K[i][j])
                v = (minus if a % 2 else plus)(v, mulg(y, minor(I[1:], strip(J, a))))
            return v

        for n in range(1, k + 1):
            a, b = minor(tuple(range(n)), tuple(range(n)))
            if t2 < 0:
                assert not b and a > 0
            else:
                assert a > 0 and a * a > t2 * b * b
        minor.cache_clear()
    # Every frequency in R occurs twice. Within each pair the phase
    # exponents on the chosen slope subset differ, even for nonprime q.
    for s, j in product(F, [0, 1]):
        half = next(x for x in F if add(x, x) == s)
        freq = {}
        for x, i in product(F, [0, 1]):
            y = add(s, neg[x])
            if (x, i) > (y, i ^ j):
                continue
            w = add(x, neg[half])
            a = add(times(w, w), times(w, w))
            freq.setdefault(a, []).append(i * (x + 1) + (i ^ j) * (y + 1))
        assert set(freq) == R | {0}
        assert all(len(freq[a]) == len(set(freq[a])) == 2 for a in R)
        assert len(freq[0]) == 2 - j
        assert all(0 <= n <= 2 * q for vals in freq.values() for n in vals)
    L = 128 * q * (d + 1)
    delta = Q(8 * q, L)
    gap = sig**4 / (2048 * L**2)
    assert 2 * (2 * delta + delta**2) <= Q(1, d + 1)
    assert Q(d + 1, d + 2) * (2 + Q(1, d + 1)) <= 2 - gap
    assert Q(d + 1, d + 2) * (sig**2 / (32 * L)) ** 2 >= gap
    assert 1 + 2 * 13 * L / sig**2 < 32 * L / sig**2
    print(f"d={d} | slopes={slopes} Fourier restrictions and all labels OK, gap={gap}")
    if q == 3:
        # Exact arithmetic in Z[sqrt(-3)]. (L+sqrt(-3))/(L-sqrt(-3)).
        global RAD
        RAD = 3
        try:
            D = L**2 + 3
            powers = [ONE]
            for _ in F:
                powers.append(mul(powers[-1], (L * L - 3, 2 * L)))
            roots2 = [(2, 0), (-1, 1), (-1, -1)]
            bases = [([[(int(i == j), 0) for i in range(d)] for j in range(d)], 1)]
            for a in F:
                cols = []
                for b, c in product(F, [0, 1]):
                    v = []
                    for x, i in product(F, [0, 1]):
                        exponent = i * (x + 1) * (a in slopes)
                        z = mul(powers[exponent], roots2[(a * x * x + b * x) % q])
                        v.append(scale((-1) ** (i * c) * D ** (q - exponent), z))
                    cols.append(v)
                bases.append((cols, 4 * d * D ** (2 * q)))
            check_quadratic(d, bases, 1 - gap)
            print("d=6 doubled construction | exact full moment positive minors=21+21")
        finally:
            RAD = 1


if __name__ == "__main__":
    finite_certificates()
    sharp_examples()
    for d0 in (2, 3, 4, 5, 7, 8, 9):
        complete_moment(d0)
    mub_obstructions()
    print("Odd prime powers | exact projection-minor calculations")
    selections = {q: odd_selection(q) for q in (3, 5, 7, 9, 11, 13)}
    print("Twice odd prime powers | Fourier restrictions and perturbed blocks")
    for q0, selected in selections.items():
        doubled_checks(q0, selected)
    print("Powers of two | exact character and perturbation checks")
    for d0 in (4, 8, 16, 32):
        even_checks(d0)
    print("PASS | all checks passed, both negative controls rejected")
