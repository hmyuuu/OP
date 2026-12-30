"""Exact finite audits for PC-15457. See proof.md for the all-size proof."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb, factorial

BASE = 2048
PACK = 25
DECAY = 32
BITS = (0, 1)
FLAGS = tuple(product(BITS, repeat=4))
SIDES = ((-1, 0), (1, 0), (0, -1), (0, 1))


class Rejected(Exception):
    pass


def check(test, message):
    if not test:
        raise Rejected(message)


def negative(label, experiment):
    try:
        experiment()
    except Rejected as error:
        print("REJECT", label, "-", error)
        return
    raise RuntimeError("undetected mutation: " + label)


def hcode(sign, b, t, g):
    return 1 + g + 2 * (1 + sign + 3 * (b + 2 * t))


def vcode(sign, l, r, a, d):
    return 1 + a + 2 * d + 4 * (1 + sign + 3 * (l + 2 * r))


def coding(pack=PACK, base=BASE, decay=DECAY):
    hc = {hcode(s, *q) for s in (-1, 0, 1) for q in product(BITS, repeat=3)}
    vc = {vcode(s, *q) for s in (-1, 0, 1) for q in product(BITS, repeat=4)}
    check(hc == set(range(1, 25)), "horizontal alphabet")
    check(vc == set(range(1, 49)), "vertical alphabet")
    for h, v in product(range(-24, 25), range(-48, 49)):
        m = h + pack * v
        check((m == 0) == (h == v == 0), "packed residual collision")
        check(abs(m) < base, "carry possible")
    check(16 * 13 * 8 * 2 < 2**decay, "logarithm disk")
    check(base**2 < 2**decay, "fourth derivative majorant")


@lru_cache(None)
def tiles(flags, bug=""):
    """Tuples (west, east, south, north, power of z, power of exp(i*pi/8))."""
    l, r, b, t = flags
    result = []
    for w, e, s, n in product((-1, 0, 1), repeat=4):
        if (b and s) or (t and n) or (l and w < 0) or (r and e < 0):
            continue
        flux = (-w, e, -s, n)  # positive out
        if flux.count(1) != flux.count(-1) or flux.count(1) > 1:
            continue
        used = flux.count(1)
        turn = 0
        if used:
            u, v = SIDES[flux.index(-1)], SIDES[flux.index(1)]
            turn = u[1] * v[0] - u[0] * v[1]
        if bug == "phase":
            turn = 0
        for a, d, g in product(BITS, repeat=3):
            if (b and (a or d)) or (l and g) or (not r and d):
                continue
            if not (b or t) and g:
                continue
            aa = a + (w == 1) if l else max(a, int(w == -1))
            dd = d + (r and e == 1)
            gg = max(g, used) if b or t else 0
            if aa > 1 or dd > 1:
                continue
            if t and (dd != r or (not aa and (l or bug != "cut"))):
                continue
            if r and (b or t) and not gg and bug != "row":
                continue
            result.append((0 if l else hcode(w, b, t, g),
                           0 if r else hcode(e, b, t, gg),
                           0 if b else vcode(s, l, r, a, d),
                           0 if t else vcode(n, l, r, aa, dd),
                           used, turn))
    return tuple(result)


@lru_cache(None)
def by_input(flags, swap, bug):
    table = defaultdict(list)
    for w, e, s, n, k, tau in tiles(flags, bug):
        if swap:
            w, e, s, n = s, n, w, e
        table[w, s].append((e, n, k, tau))
    return dict(table)


def reduce_phase(total):
    # exp(i*pi/8)^8 = -1. Return sparse coefficients in the power basis.
    out = Counter()
    for (degree, turn), value in total.items():
        out[degree, turn % 8] += (-1 if turn % 16 >= 8 else 1) * value
    return {key: n for key, n in out.items() if n}


def contracted(width, height, cap=None, bug=""):
    """Sweep decoded tiles in a rectangle. Keep full turn residues until the end."""
    swap = width > height
    cols, rows = (height, width) if swap else (width, height)
    blank = (0,) * cols
    states = {(blank, 0, 0, 0): 1}
    for j, i in product(range(rows), range(cols)):
        x, y = (j, i) if swap else (i, j)
        flags = (int(x == 0), int(x+1 == width), int(y == 0), int(y+1 == height))
        table = by_input(flags, swap, bug)
        new = defaultdict(int)
        for (front, left, k, turn), value in states.items():
            for right, up, inc, tau in table.get((left, front[i]), ()):
                if cap is not None and k + inc > cap:
                    continue
                f = front[:i] + (up,) + front[i+1:]
                new[f, right, k+inc, (turn+tau) % 16] += value
        states = new
    check(all(f == blank and not a for f, a, _, _ in states), "unclosed exterior")
    total = {(k, turn): n for (_, _, k, turn), n in states.items()}
    return reduce_phase(total), sum(total.values())


def rectangle_paths(w, h):
    """Independent DFS. Index x + w*y, record only westward crossings."""
    tally = Counter()
    bottom = (1 << w) - 1
    top = bottom << (w * (h-1))
    cuts = (1 << (w-1)) - 1

    def visit(x, y, mask, west, size):
        if x == w-1 and west == cuts and mask & bottom and mask & top:
            tally[size, 0] += 1
        for dx, dy in SIDES:
            a, b = x+dx, y+dy
            if 0 <= a < w and 0 <= b < h:
                bit = 1 << (a + w*b)
                if not mask & bit:
                    visit(a, b, mask | bit, west | ((1 << a) if dx < 0 else 0), size+1)

    for row in range(h):
        visit(0, row, 1 << (w * row), 0, 1)
    return dict(tally)


def audit_rectangle(w, h, bug=""):
    actual, raw = contracted(w, h, bug=bug)
    clean = rectangle_paths(w, h)
    check(actual == clean, "rectangle %dx%d differs from DFS" % (w, h))
    return sum(clean.values()), raw - sum(clean.values())


def pair(x, y):
    return (x+y) * (x+y+1) // 2 + x


def cost(x, y):
    return (1+x+y)**2


def spectrum(x, y, bug=""):
    """No decoding or boundary prefilter. Literal Fourier modes of one factor."""
    sw = x == y == 0
    result = Counter()
    if not sw:
        result[0, 0, 0, 0] += 1
    for flags in FLAGS:
        if bool(flags[0] and flags[2]) != sw:
            continue
        for w, e, s, n, k, tau in tiles(flags):
            a, b = (x, y) if bug == "shift" else (x+1, y)
            freq = (e * BASE**pair(a, b) + PACK * n * BASE**pair(x, y+1)
                    - (w + PACK*s) * BASE**pair(x, y))
            result[freq, cost(x, y), k, tau] += 1
    return result


def pair_product(a, b):
    out = defaultdict(Counter)
    for (f, d, k, t), m in a.items():
        for (g, h, l, u), n in b.items():
            out[f+g][d+h, k+l, (t+u) % 16] += m*n
    return out


def direct_angle(bug=""):
    west = pair_product(spectrum(0, 0, bug), spectrum(0, 1, bug))
    east = pair_product(spectrum(1, 0, bug), spectrum(1, 1, bug))
    total = Counter()
    for f, left in west.items():
        if -f in east:
            for (d, k, t), m in left.items():
                for (h, l, u), n in east[-f].items():
                    total[(d+h, k+l), t+u] += m*n
    reduced = reduce_phase(total)
    check(reduced == {((1, 1), 0): 1, ((5, 2), 0): 2}, "literal angular projection")
    return sum(map(len, west.values())) + sum(map(len, east.values()))


def unrestricted(side, bug=""):
    """Integer Fourier multiplication. Allow all flags, origins excepted.

    Once an index has been processed, all subsequent shifts are multiples
    of the next power of BASE. Only delete modes that cannot return to 0.
    """
    data = {(0, 0, 0, 0): 1}
    order = sorted(product(range(side), repeat=2), key=lambda p: pair(*p))
    for x, y in order:
        modulus = BASE ** (pair(x, y)+1)
        modes = defaultdict(list)
        for (a, d, k, t), n in spectrum(x, y).items():
            if bug == "missing" and (x, y) == (1, 1) and not d:
                continue
            modes[(-a) % modulus].append((a, d, k, t, n))
        nxt = defaultdict(int)
        for (f, q, j, u), m in data.items():
            for a, d, k, t, n in modes[f % modulus]:
                nxt[f+a, q+d, j+k, (u+t) % 16] += m*n
        data = nxt
    actual = {((d, k), t): n for (f, d, k, t), n in data.items() if f == 0}
    predicted = Counter()
    for w, h in product(range(1, side+1), repeat=2):
        charge = sum((1+x+y)**2 for x, y in product(range(w), range(h)))
        for (k, _), n in rectangle_paths(w, h).items():
            predicted[(charge, k), 0] += n
    check(reduce_phase(actual) == predicted, "unrestricted Fourier polynomial")
    return sum(actual.values()), sum(predicted.values())


def direct_bridges(bound):
    # Half-plane search. No cut/flag test. Invert the renewal convolution.
    values = [1] + [0] * bound
    seen = {(0, 0)}

    def grow(x, y, xmax, length):
        if length and x == xmax:
            values[length] += 1
        if length == bound:
            return
        for dx, dy in SIDES:
            v = x+dx, y+dy
            if v[0] > 0 and v not in seen:
                seen.add(v)
                grow(*v, max(xmax, v[0]), length+1)
                seen.remove(v)
    grow(0, 0, 0, 0)
    irr = [0]
    for n in range(1, bound+1):
        irr.append(values[n] - sum(irr[k] * values[n-k] for k in range(1, n)))
    return values, irr


def audit_triangle(bound):
    bridges, irr = direct_bridges(bound)
    totals = Counter()
    marked = Counter()
    for w in range(1, bound+1):
        for h in range(1, bound+2-w):
            if 3*w-2 > bound:
                continue  # three crossings of each internal cut, plus entry
            data, _ = contracted(w, h, bound)
            charge = sum(cost(x, y) for x, y in product(range(w), range(h)))
            for (n, tau), count in data.items():
                check(not tau and count > 0 and n >= w+h-1, "triangle support")
                totals[n] += count
                marked[charge, n] += count
    check(irr == [totals[n] for n in range(bound+1)], "renewal inversion")
    return bridges, irr, marked


def angle_laplace(marked, bug=""):
    # Finite polynomial at z=3/8. Form the polynomial multiplying exp(-s)
    # by projecting the Taylor terms of exp(s/q), then take its moments.
    z = Q(3, 8)
    polynomial = Counter()
    expected = Q(0)
    for (d, n), count in sorted(marked.items()):
        mass = count * z**n
        expected += mass
        index = d + int(bug == "index")
        radius = Q(1, 2**DECAY)
        denom = factorial(index)
        if bug == "factorial":
            denom = 1
        polynomial[index] += mass * radius**(d-index) / denom
    restored = sum(v*factorial(j) for j, v in polynomial.items())
    check(restored == expected, "Borel mode restoration")
    # Independently form the primitive as C-exp(-s)*P and differentiate.
    high = max(polynomial)
    cumul = Q(0)
    P = [Q(0)]*(high+2)
    for j in range(high, -1, -1):
        cumul += polynomial[j]*factorial(j)
        P[j] = cumul / factorial(j)
    check(P[0] == expected and
          all(P[j]-(j+1)*P[j+1] == polynomial[j] for j in range(high+1)),
          "integrated angular modes")
    check(expected < 1, "finite mass")
    return expected


def primitives(bug=""):
    # Each interval contributes half of each endpoint via the Wronskian.
    for size in range(1, 13):
        weights = [Q(0)] * (size+1)
        weights[0] = Q(0) if bug == "half" else Q(1, 2)
        for j in range(size):
            weights[j] += Q(1, 2)
            weights[j+1] += Q(1, 2)
        check(weights == [Q(1)]*size + [Q(1, 2)], "endpoint normalization")
    # Derivative of the primitive J for each positive angular index d:
    # e^-s s^d/d! = d/ds [1 - exp(-s) sum_{j=0}^d s^j/j!].
    for d in range(1, 40):
        c = [Q(1, factorial(i)) for i in range(d+1)] + [Q(0)]
        check([c[i]-(i+1)*c[i+1] for i in range(d+1)] ==
              [Q(0)]*d+[Q(1, factorial(d))], "primitive derivative")


def spatial_modes(limit):
    # No length cutoff. A rectangle of side h costs at least 1^2+...+h^2.
    side = 0
    while sum(j*j for j in range(1, side+2)) <= limit:
        side += 1
    masses = Counter()
    for w, h in product(range(1, side+1), repeat=2):
        charge = sum(cost(x, y) for x, y in product(range(w), range(h)))
        if charge > limit:
            continue
        paths = rectangle_paths(w, h)
        check(contracted(w, h)[0] == paths, "complete spatial modes")
        for (k, _), count in paths.items():
            masses[charge] += count * Q(3, 8)**k
    return masses


def taylor_audit(masses, order, bug=""):
    # Ordinary Taylor coefficients at u=0 for m=8/3. Include every spatial
    # degree that can enter these coefficients, independent of length.
    one = [Q(1)] + [Q(0)] * order

    def plus(a, b):
        return [x+y for x, y in zip(a, b)]

    def times(a, b):
        return [sum(a[j]*b[n-j] for j in range(n+1)) for n in range(order+1)]

    def inverse(a):
        out = [Q(1)/a[0]]
        for n in range(1, order+1):
            out.append(-out[0]*sum(a[j]*out[n-j] for j in range(1, n+1)))
        return out

    def exponential(a):
        check(a[0] == 0, "Taylor exponent constant")
        out = [Q(1)]
        for n in range(1, order+1):
            out.append(sum(j*a[j]*out[n-j] for j in range(1, n+1))/n)
        return out

    def derivative(a):
        return [j*a[j] for j in range(1, order+1)] + [Q(0)]

    # A by the binomial expansion of (q^-1 - 1)^j.
    A = [sum(v*comb(j, d)*(-1)**(j-d) for d, v in masses.items() if d <= j)
         * Q(1, factorial(j)) for j in range(order+1)]
    # J independently using q/(1-q) in (6). For degree d the series
    # is exp(-u) times the exponential tail starting with u^(d+1)/(d+1)!.
    tail = [Q(sum(v for d, v in masses.items() if d < j), factorial(j))
            for j in range(order+1)]
    J = times(tail, [Q((-1)**j, factorial(j)) for j in range(order+1)])
    check(J[0] == 0 and derivative(J)[:-1] == A[:-1], "angular primitive (6)")
    den = plus(one, J)
    slope = derivative(times(J, inverse(den)))
    norm = den if bug == "square" else times(den, den)
    check(times(slope, norm)[:-1] == A[:-1], "bounded primitive (7)")
    shift = J[:]
    shift[0] -= 1
    Y = [Q(0)] + shift[:-1]
    ep, em = exponential(Y), exponential([-v for v in Y])
    sigma = inverse(plus(one, em))
    # 4 cosh^2(Y/2) = exp(Y) + 2 + exp(-Y).
    lhs = times(derivative(sigma), plus(plus(ep, em), plus(one, one)))
    rhs = shift if bug == "chain" else plus(shift, [Q(0)] + A[:-1])
    check(sigma[0] == Q(1, 2) and lhs[:-1] == rhs[:-1], "direct primitive (8)")


def main():
    print("PC-15457 | exact finite audits")
    coding()
    primitives()
    sizes = [sum(len(tiles(f)) for f in FLAGS if bool(f[0] and f[2]) == sw)
             for sw in (True, False)]
    check([len(tiles(f)) for f in FLAGS] ==
          [26, 18, 14, 2, 34, 11, 9, 0, 17, 5, 5, 1, 21, 3, 3, 1], "tuple table")
    print("tile summands (corner, ordinary):", *sizes)
    print("packed residuals:", 49*97, "max:", 24+48*PACK, "base:", BASE)
    print("2x2 unrestricted Fourier audit, half-product terms:", direct_angle())
    raw, kept = unrestricted(4)
    print("4x4 unrestricted Fourier audit, projected:", raw, "survivors:", kept)
    count = clean = extra = 0
    for w, h in product(range(1, 6), repeat=2):
        accepted, cancelled = audit_rectangle(w, h)
        count += 1
        clean += accepted
        extra += cancelled
        if (w, h) == (2, 3):
            check((accepted, cancelled) == (2, 4), "worked cycle example")
        if (w, h) in ((1, 1), (2, 3), (3, 4), (4, 4), (5, 5)):
            print("%dx%d survivors %d cancelled %d" % (w, h, accepted, cancelled))
    check(extra > 0, "loop cancellation coverage")
    print("rectangles:", count, "survivors:", clean, "cancelled:", extra)
    bridges, irr, marked = audit_triangle(12)
    print("all bridges, lengths 0..12:", *bridges)
    print("irreducibles, lengths 1..12:", *irr[1:])
    print("nonzero (charge, length) pairs:", len(marked))
    print("restored mass through length 12 at z=3/8:", angle_laplace(marked))
    masses = spatial_modes(96)
    taylor_audit(masses, 96)
    print("full spatial degrees through 96 at m=8/3:", *sorted(masses))
    print("equations (6)-(8) derivative identities through order 95: PASS")
    print("negative controls")
    negative("drop the half endpoint", lambda: primitives("half"))
    negative("overlap the packed codes", lambda: coding(pack=24))
    negative("allow a radix carry", lambda: coding(base=1224))
    negative("insufficient damping", lambda: coding(decay=22))
    negative("shift east phase", lambda: direct_angle("shift"))
    negative("require a nonempty interior factor", lambda: unrestricted(4, "missing"))
    negative("omit cut test", lambda: audit_rectangle(2, 1, "cut"))
    negative("permit empty extreme rows", lambda: audit_rectangle(1, 2, "row"))
    negative("suppress local turns", lambda: audit_rectangle(5, 5, "phase"))
    negative("omit Borel factorial", lambda: angle_laplace(marked, "factorial"))
    negative("shift Borel index", lambda: angle_laplace(marked, "index"))
    negative("drop denominator square", lambda: taylor_audit(masses, 12, "square"))
    negative("omit u A", lambda: taylor_audit(masses, 12, "chain"))
    print("PASS | finite checks only | 13 mutations rejected")


if __name__ == "__main__":
    main()
