"""PC-90397. Standalone continuum certificates, standard library only.

Float code only proposes trial functions. All checks after conversion to
fixed-point nodes use integers with directed rounding. See proof.md.
"""

import math as m
from functools import lru_cache
from itertools import accumulate, combinations, pairwise
from math import pi

if not __debug__:
    raise SystemExit("Run with optimizations disabled")


def need(condition, reason):
    if not condition:
        raise ValueError(reason)


# Directed integer intervals, endpoints divided by S.
S = 10**30


class I:
    __slots__ = ("hi", "lo")

    def __init__(self, lo, hi=None):
        self.lo = lo
        self.hi = lo if hi is None else hi
        if self.lo > self.hi:
            raise ArithmeticError("reversed interval")

    def __add__(self, other):
        if type(other) is int:
            return I(self.lo + other * S, self.hi + other * S)
        return I(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if type(other) is int:
            if other >= 0:
                return I(self.lo * other, self.hi * other)
            return I(self.hi * other, self.lo * other)
        x, y, z, w = self.lo, self.hi, other.lo, other.hi
        vals = (x * z, x * w, y * z, y * w)
        return I(min(vals) // S, -(-max(vals) // S))

    __rmul__ = __mul__

    def recip(self):
        need(self.lo > 0 or self.hi < 0, "division by interval containing zero")
        return I(S * S // self.hi, -(-S * S // self.lo))

    def __truediv__(self, other):
        if type(other) is int and other > 0:
            return I(self.lo // other, -(-self.hi // other))
        return self * as_interval(other).recip()

    def __rtruediv__(self, other):
        return self.recip() * other

    def widen(self, units):
        return I(self.lo - units, self.hi + units)


def as_interval(x):
    if type(x) is int:
        return I(x * S)
    need(isinstance(x, I), "non-integer in exact calculation")
    return x


one = I(S)
root = m.isqrt(2 * S * S)
SQ2 = I(root, root + 1)


def atan_inv(d):
    need(d >= 5, "arctangent tail")
    return sum(
        (-1) ** j * one / ((2 * j + 1) * d ** (2 * j + 1)) for j in range(24)
    ).widen(1)


PI = 16 * atan_inv(5) - 4 * atan_inv(239)


def exp_neg(x):
    x = as_interval(x)
    need(0 <= x.lo <= x.hi <= 1024 * S, "exp range")
    t = -x / 8192
    v = one
    for j in range(20, 0, -1):
        v = 1 + v * t / j
    v = v.widen(1)
    for _ in range(13):
        v = v * v
    return I(max(0, v.lo), v.hi)


@lru_cache(None)
def trig(j, L, cosine):
    # sin or cos of pi*j/L via reduction, then Taylor for cos
    j %= 2 * L
    if not cosine:
        return trig(L // 2 - j, L, True)
    if j > L:
        return trig(2 * L - j, L, True)
    if j > L // 2:
        return -trig(L - j, L, True)
    x = PI * j / L
    v = one
    y = x * x
    for r in range(24, 0, -1):
        v = 1 - v * y / ((2 * r) * (2 * r - 1))
    return v.widen(1)


def coth(x):
    t = exp_neg(2 * x)
    return (1 + t) / (1 - t)


def csch(x):
    t = exp_neg(x)
    return 2 * t / (1 - t * t)


@lru_cache(None)
def load(j):
    return 2 * csch(one * j / 2) / PI if j % 2 else I(0)


def base():
    # Difference for a zero interface. Omitted terms j>=65.
    return sum(
        8 * (coth(one * j / 2) - coth(one * (3 * j) / 2)) / (PI * j)
        for j in range(1, 65, 2)
    ).widen(10**4)


def outward(x, up=True):
    t = -(-x // 10**20) if up else x // 10**20
    prefix = "-" if t < 0 else ""
    return prefix + f"{abs(t) // 10**10}.{abs(t) % 10**10:010d}"


# ----- Floating point proposals only -----
def trisolve(diag, off, b):
    d = list(diag)
    y = list(b)
    for i, e in enumerate(off):
        s = e / d[i]
        d[i + 1] -= s * e
        y[i + 1] -= s * y[i]
    y[-1] /= d[-1]
    for i in reversed(range(len(off))):
        y[i] = (y[i] - off[i] * y[i + 1]) / d[i]
    return y


def transforms(L, dual):
    # DCT-I or DST-I via even/odd FFT
    N = 2 * L
    need(N & (N - 1) == 0, "FFT size")
    rev = [int(format(i, f"0{N.bit_length() - 1}b")[::-1], 2) for i in range(N)]
    roots = [m.cos(2 * pi * k / N) - 1j * m.sin(2 * pi * k / N) for k in range(N // 2)]

    def transform(values):
        v = values[1:-1][::-1]
        u = values + (v if dual else [-x for x in v])
        a = [u[k] for k in rev]
        h = 1
        while h < N:
            for q in range(0, N, 2 * h):
                a[q], a[q + h] = a[q] + a[q + h], a[q] - a[q + h]
                b = h + q
                step = N // (2 * h)
                for j in range(1, h):
                    t = a[b + j] * roots[step * j]
                    a[q + j], a[b + j] = a[q + j] + t, a[q + j] - t
            h *= 2
        if dual:
            return [x.real * 0.5 for x in a[: L + 1]]
        return [-x.imag * 0.5 for x in a[: L + 1]]

    return transform


def propose(N, L, dual, iters=14):
    trans = transforms(L, dual)
    h = 2 / N
    d = 2 * pi / L
    systems = []
    for j in range(L + 1):
        th = j * pi / L
        a = 0.5 * j
        w = 0.5 if j in (0, L) else 1.0
        sinc = m.sin(th / 2) / (th / 2) if j else 1.0
        mass = (2 + m.cos(th)) / 3
        stiffness = 8 * m.sin(th / 2) ** 2 / d**2
        D = mass / h + stiffness * h / 3
        E = -mass / h + stiffness * h / 6
        Y = (
            a * m.tanh(a) * sinc**4 / w
            if dual
            else a / m.tanh(a) * sinc**4
            if j
            else 0.0
        )
        force = (
            2 / pi / m.sinh(a) * sinc**2 * (m.tanh(a) if dual else 1.0)
            if j % 2
            else 0.0
        )
        systems.append(
            (
                [D + Y] + [2 * D] * (N - 1) + ([D] if dual and j > 0 else []),
                E,
                force,
                w / pi,
            )
        )
    data = [[0.0] * (L + 1) for _ in range(N + 1)]
    # Chebyshev semi-iteration
    prev = data
    q = 0.0
    for step in range(iters):
        rhs = [[0.0] * (L + 1) for _ in range(N + 1)]
        for i in range(N):
            f = 0.5 if i < N // 2 else -0.5
            x, y = data[i : i + 2]
            r, s = rhs[i : i + 2]
            for j in range(L):
                t = f * (y[j + 1] - x[j])
                u = f * (y[j] - x[j + 1])
                r[j] -= t
                s[j + 1] += t
                s[j] -= u
                r[j + 1] += u
        for r in rhs:
            if dual:
                r[0] *= 2
                r[-1] *= 2
            else:
                r[0] = r[-1] = 0.0
        spec = []
        for j, col in enumerate(zip(*map(trans, rhs))):
            diag, e, force, factor = systems[j]
            vec = [x * factor for x in col[: len(diag)]]
            vec[0] += force
            if not dual and j in (0, L):
                sol = [0.0] * (N + 1)
            else:
                sol = trisolve(diag, [e] * (len(diag) - 1), vec)
                if len(sol) == N:
                    sol.append(0.0)
                if j in (0, L):
                    sol = [x * 2 for x in sol]
            spec.append(sol)
        q = 1.0 if step == 0 else 4 / 3 if step == 1 else 1 / (1 - q / 8)
        nxt = [
            [q * x + (1 - q) * p for x, p in zip(trans(list(vec)), old)]
            for vec, old in zip(zip(*spec), prev)
        ]
        prev, data = data, nxt
    return data


def propose_even(M, N, L, shifts):
    # A preconditioned iteration on an average of auxiliary shifted turns.
    # It does not matter how close this comes to an optimum.
    h = 2 / M
    aa = [j + 0.5 for j in range(L)]
    T = [[2 * a / pi / (a * a - n * n) for a in aa] for n in range(1, N + 1)]
    diag, off, force = [], [], []
    for a in aa:
        d = 1 / h + 2 * a * a * h / 3
        diag.append([d + a / m.tanh(a)] + [2 * d] * (M - 1))
        off.append([-1 / h + a * a * h / 3] * (M - 1))
        force.append([2 / pi / m.sinh(a)] + [0.0] * (M - 1))

    def even(g):
        sols = [trisolve(d, o, y) for d, o, y in zip(diag, off, zip(*g))]
        return list(zip(*sols)) + [(0.0,) * L]

    source = list(zip(*force))
    f = even(source)
    words = [[1 if i < M // 2 + s else -1 for i in range(M)] for s in shifts]
    for _ in range(9):
        W = []
        for n, tn in enumerate(T, 1):
            k = m.sqrt(2) * n
            d = k / m.tanh(k * h)
            e = -k / m.sinh(k * h)
            a = m.tanh(k * h / 2) / k
            c = 2 * (h - 2 * a) / h**2
            b = [sum(x * y for x, y in zip(tn, row)) for row in f]
            w = [0.0] * (M + 1)
            for ss in words:
                rhs = [0.0] * (M + 1)
                for i, v in enumerate(ss):
                    u = 2 * a * (b[i + 1] - b[i]) / h
                    rhs[i] += v * n * (-b[i] - u)
                    rhs[i + 1] += v * n * (b[i + 1] - u)
                z = trisolve(
                    [d + n / m.tanh(n)] + [2 * d] * (M - 1), [e] * (M - 1), rhs[:-1]
                ) + [0.0]
                for i, v in enumerate(ss):
                    u = 2 * a * (z[i] + z[i + 1]) / h
                    inc = c * (b[i + 1] - b[i])
                    w[i] += v * n * (-z[i] + u) - inc
                    w[i + 1] += v * n * (z[i + 1] - u) + inc
            W.append(w)
        g = [
            [
                q + sum(x * y for x, y in zip(row, col)) / len(words)
                for q, col in zip(line, zip(*T))
            ]
            for line, row in zip(source, zip(*W))
        ]
        f = even(g)
    return f


# ----- Verification of the single turn -----
Z = 10**13


def fixed(data):
    return [[round(x * Z) for x in row] for row in data]


def check_mesh(data, dual):
    N, L = len(data) - 1, len(data[0]) - 1
    need(N > 0 and N % 2 == 0 and L % 2 == 0 and L >= 128, "mesh shape")
    need(
        all(len(r) == L + 1 and all(type(x) is int for x in r) for r in data),
        "mesh entries",
    )
    if not dual:
        need(
            not any(data[-1]) and not any(r[0] or r[-1] for r in data),
            "nonzero primal boundary",
        )
    X = Y = XY = 0
    for i in range(N):
        v = 1 if i < N // 2 else -1
        row, nxt = data[i : i + 2]
        for j in range(L):
            a, b, c, d = row[j], row[j + 1], nxt[j], nxt[j + 1]
            x, y, w = c + d - a - b, b + d - a - c, d + a - b - c
            X += 3 * x * x + w * w
            Y += 3 * y * y + w * w
            XY += v * x * y
    h, d = 2 * one / N, 2 * PI / L
    energy = (d / h * X + 2 * h / d * Y - 6 * one * XY) / (12 * Z * Z)
    V = data[0]
    rem = one * sum((a - b) ** 2 for a, b in pairwise(V)) / (Z * Z) / (PI * d)
    interface = I(0)
    for j in range(1, L + 1):
        a = one * j / 2
        t = trig(j, 2 * L, False) / (PI * j / (2 * L))
        # double the sum to use integer endpoint weights
        coef = sum(
            (2 if 0 < r < L else 1) * x * trig(j * r, L, dual) for r, x in enumerate(V)
        )
        b = coef * t * t / (Z * L)
        rem -= a * a * b * b
        ell = load(j)
        if dual:
            interface += (ell - a * b) * (ell - a * b) / (a * coth(a))
        else:
            interface += a * coth(a) * b * b - 2 * ell * b
    need(rem.hi >= 0, "Parseval tail sign")
    # Both tails bounded by coth(L/2)*(2/L)*rem plus the bore load tail.
    # Primal cross term is absorbed separately by 2ab <= eps*a^2+b^2/eps.
    eps = one / 10**8
    upper_tail = (1 + eps) * coth(one * L / 2) * 2 * I(
        max(0, rem.hi)
    ) / L + one / 10**30
    val = energy + PI * (interface + I(-1, upper_tail.hi))
    return base() - val if dual else base() + val


# ----- Verification of an upper bound for a continuum of inputs -----
def odd_gain(b, n, k, h, robin, signs=None):
    """Squared dual norm of n integral(b z' - b' z) with unit cell signs."""
    M = len(b) - 1
    D = k * coth(k * h)
    e = -k * csch(k * h)
    a = 1 / (k * coth(k * h / 2))
    diag = [D + robin] + [2 * D] * (M - 1)
    rhs = [I(0)] * (M + 1)
    gain = I(0)
    for i in range(M):
        db = (b[i + 1] - b[i]) / h
        u = 2 * a * db
        sign = 1 if signs is None else signs[i]
        need(sign in (-1, 1), "invalid gain reference")
        rhs[i] += sign * n * (-b[i] - u)
        rhs[i + 1] += sign * n * (b[i + 1] - u)
        gain += 2 * (h - 2 * a) * db * db
    # Last node is fixed zero. Eliminate the remaining nodes left to right.
    for i in range(M):
        need(diag[i].lo > 0, "nonpositive pivot")
        gain += rhs[i] * rhs[i] / diag[i]
        if i + 1 < M:
            diag[i + 1] -= e * e / diag[i]
            rhs[i + 1] -= e * rhs[i] / diag[i]
    return gain


def hull(x, y):
    return I(min(x.lo, y.lo), max(x.hi, y.hi))


def add_kernel(K, b, k, n, r, h, sub):
    """Entry units are S**(-3). Returns a common rounding allowance."""
    length = len(K)
    scale = PI * n * n / (2 * k * (1 + r * exp_neg(4 * k)))
    step = exp_neg(k * h / sub)
    powers = [one]
    for _ in range(2 * length):
        powers.append(powers[-1] * step)
    low, high = [], []
    for p in powers[: length + 1]:
        c = scale * p
        low.append(max(0, c.lo))
        high.append(c.hi)
    first, second = [], []
    for i in range(len(b) - 1):
        delta = b[i + 1] - b[i]
        slope = delta / h
        for u in range(sub):
            j = i * sub + u
            x = k * (b[i] + delta * u / sub)
            y = k * (b[i] + delta * (u + 1) / sub)
            z = 2 * (length - j)
            # Normalize the two factors at the left and right endpoint
            # respectively. Their unscaled derivatives have sign b and -b.
            if min(x.lo, y.lo) >= 0 or max(x.hi, y.hi) <= 0:
                A0 = x - slope - r * powers[2 * j] * (x + slope)
                A1 = (y - slope - r * powers[2 * j + 2] * (y + slope)) / step
                B0 = (x + slope + powers[z] * (x - slope)) / step
                B1 = y + slope + powers[z - 2] * (y - slope)
                first.append(hull(A0, A1))
                second.append(hull(B0, B1))
            else:
                t = hull(x, y)
                stretch = hull(one, 1 / step)
                first.append(
                    (
                        t
                        - slope
                        - r * hull(powers[2 * j], powers[2 * j + 2]) * (t + slope)
                    )
                    * stretch
                )
                second.append(
                    (t + slope + hull(powers[z - 2], powers[z]) * (t - slope)) * stretch
                )
    # For gaps > stop, charge a uniform pessimistic error, even if positive.
    stop = next((i for i, x in enumerate(high) if x <= 10**12), length)
    bound1 = max(max(abs(x.lo), abs(x.hi)) for x in first)
    bound2 = max(max(abs(x.lo), abs(x.hi)) for x in second)
    second = [(x.lo, x.hi) for x in second]
    for i, u in enumerate(first):
        a, b1 = u.lo, u.hi
        row = K[i]
        for j in range(i, min(i + stop + 1, length)):
            c, d = second[j]
            ab = a * c if a >= 0 and c >= 0 else min(a * c, a * d, b1 * c, b1 * d)
            row[j] += ab * (low[j - i + 1] if ab >= 0 else high[j - i + 1])
    return 0 if stop == length else bound1 * bound2 * max(high[stop:])


def graph(data, N, sub):
    M, L = len(data) - 1, len(data[0])
    need(M > 0 and M % 2 == 0 and sub > 0, "graph dimensions")
    need(
        all(len(r) == L and all(type(x) is int for x in r) for r in data)
        and not any(data[-1]),
        "even field trace or coefficients",
    )
    h, size = 2 * one / M, M * sub
    K = [[0] * size for _ in range(size)]
    cost = I(0)
    for i, line in enumerate(zip(*data)):
        j = 2 * i + 1
        a, f0 = one * j / 2, one * line[0] / Z
        cost += a * coth(a) * f0 * f0 - 2 * load(j) * f0
        dx = sum((u - v) ** 2 for u, v in pairwise(line))
        mass = sum(u * u + u * v + v * v for u, v in pairwise(line))
        cost += (dx / h + 2 * a * a * h * mass / 3) / (Z * Z)
    allowance = 0
    signs = [1] * (M // 2) + [-1] * (M // 2)
    gain_difference = I(0)
    for n in range(1, N + 1):
        k, robin = SQ2 * n, n * coth(n)
        r = (k - robin) / (k + robin)
        T = [4 * (2 * j + 1) / (PI * ((2 * j + 1) ** 2 - 4 * n * n)) for j in range(L)]
        b = [sum(x * t for x, t in zip(row, T)) / Z for row in data]
        ref_gain = odd_gain(b, n, k, h, robin)
        cost -= ref_gain
        gain_difference += odd_gain(b, n, k, h, robin, signs) - ref_gain
        allowance += add_kernel(K, b, k, n, r, h, sub)
    # Round down and impose pairwise concavity of the fractional cut.
    for i in range(size):
        for j in range(i, size):
            K[i][j] = (K[i][j] - allowance) // (S * S)
    for i in range(size):
        for j in range(i + 1, size):
            K[i][j] = min(K[i][j], (K[i][i] + K[j][j]) // 2)
    # Independent check on the sign and normalization of the kernel.
    half = size // 2
    crossing = sum(sum(row[half:]) for row in K[:half])
    exact = PI * gain_difference
    need(0 < 4 * crossing <= exact.lo * half**2, "single-turn cut check")
    return base() + PI * cost, K


def cumulative(values):
    return list(accumulate(sorted(values), initial=0))


def cut_bound(K, split, guard):
    """Minimize a lower bound. guard <= plus count in first half <= m-guard."""
    M = len(K) // 2
    need(0 < split < M and 0 <= guard <= M // 2, "cut parameters")
    first = [cumulative(K[i][j] for i in range(min(j, split))) for j in range(2 * M)]
    second = [cumulative(K[i][j] for i in range(split, j)) for j in range(2 * M)]
    # Cost through split, indexed by plus count.
    d = [0]
    for j in range(split):
        r = first[j]
        d = (
            [0]
            + [min(d[a] + r[a], d[a - 1] + r[j - a + 1]) for a in range(1, j + 1)]
            + [0]
        )
    result = None
    # Exchange the labels if necessary to have >= half plus on this prefix.
    for b in range((split + 1) // 2, split + 1):
        minus = split - b
        # After split, track only counts that can still meet the constraints.
        g = {0: d[b]}
        for j in range(split, 2 * M):
            i = j - split
            remaining = 2 * M - 1 - j
            lo = max(0, M - remaining - b)
            hi = min(i + 1, M - b)
            if j < M:
                lo = max(lo, guard - (M - 1 - j) - b)
                hi = min(hi, M - guard - b)
            plus_price = first[j][minus]
            minus_price = first[j][b]
            row = second[j]
            nxt = {}
            for a in range(lo, hi + 1):
                if a in g:
                    nxt[a] = g[a] + minus_price + row[a]
                if a - 1 in g:
                    val = g[a - 1] + plus_price + row[i + 1 - a]
                    if a not in nxt or val < nxt[a]:
                        nxt[a] = val
            g = nxt
            if not g:
                break
        if M - b in g:
            x = g[M - b]
            result = x if result is None else min(result, x)
    need(result is not None, "empty DP")
    return result


def universal(M, N, L, sub, shifts, split, guard):
    data = fixed(propose_even(M, N, L, shifts))
    ref, K = graph(data, N, sub)
    cut = cut_bound(K, split, guard)
    cells = M * sub // 2
    reduction = 4 * cut // (cells * cells)
    print(
        "Reference upper",
        outward(ref.hi),
        "cut discount lower",
        outward(reduction, False),
    )
    print(
        "Half-grid",
        cells,
        "split",
        split,
        "guard",
        guard,
        "D upper",
        outward(ref.hi - reduction),
        flush=True,
    )
    return ref.hi - reduction


def controls():
    # Try the prefix recursion on signed examples and compare with enumeration.
    for m0 in range(2, 7):
        labels = list(range(2 * m0))
        K = [[(17 * i + 11 * j + i * j) % 29 - 13 for j in labels] for i in labels]
        words = []
        for pos in combinations(labels, m0):
            count = sum(i < m0 for i in pos)
            value = sum(
                K[i][j]
                for i in labels
                for j in labels[i + 1 :]
                if (i in pos) != (j in pos)
            )
            words.append((min(count, m0 - count), value))
        for guard in range(m0 // 2 + 1):
            best = min(x for t, x in words if t >= guard)
            for cut in range(1, m0):
                need(cut_bound(K, cut, guard) <= best, "DP exceeds exhaustive minimum")
    print("Signed cut tests passed for 4 through 12 cells")
    bad = [[0] * 129 for _ in range(3)]
    bad[1][-1] = 1
    try:
        check_mesh(bad, False)
    except ValueError as exc:
        need(str(exc) == "nonzero primal boundary", "wrong rejection")
        print("Negative control rejected as expected -", exc)
    else:
        raise ValueError("invalid trace accepted")
    try:
        graph([[1], [0], [1]], 1, 1)
    except ValueError as exc:
        need(str(exc) == "even field trace or coefficients", "wrong rejection")
        print("Negative control rejected as expected -", exc)
    else:
        raise ValueError("invalid even field accepted")


def main():
    controls()
    lower = check_mesh(fixed(propose(192, 512, True)), True).lo
    upper = check_mesh(fixed(propose(192, 512, False)), False).hi
    print(
        "Single turn D(P) in", outward(lower, False), "to", outward(upper), flush=True
    )
    need(
        9073869 * S < 10**8 * lower <= 10**8 * upper < 9088308 * S,
        "single-turn enclosure",
    )
    print("All histories")
    full = universal(96, 144, 30, 8, list(range(-5, 8)), 331, 0)
    need(upper < full and 10**6 * full < 93705 * S, "full bound")
    need(1000 * full < 1033 * lower, "relative bound")
    print("Histories with |p(2)| <= 17/24")
    shifts = list(range(-12, -4)) + list(range(5, 15))
    restricted = universal(80, 100, 20, 6, shifts, 205, 35)
    need(24 * (240 - 2 * 35) == 17 * 240, "midpoint conversion")
    need(10**6 * restricted < 90619 * S and restricted < lower, "restricted bound")
    print("PASS - global ratio below 1.033 and strict comparison for |p(2)| <= 17/24")


if __name__ == "__main__":
    main()
