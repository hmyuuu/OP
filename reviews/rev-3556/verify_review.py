#!/usr/bin/env python3
"""Independent diagnostics for PC-90384, submission 3556. Python 3.10+, stdlib.

Run without options for positive checks and all rejection controls.
--pinned-dir DIR additionally authenticates the proof and replay inputs, read
only. No downloads or execution of supplied files. --table emits the independent
height table for comparison. --mutant NAME must exit 1 for each bad variant.
"""
import argparse
import hashlib
import sys
from decimal import Decimal as D, localcontext
from fractions import Fraction as R
from itertools import combinations, product
from math import gcd, isqrt
from pathlib import Path

COMMIT = "52714bb6b50319d991ed539dc96e335452ca2441"
BLOBS = {
    "submission/proof.md": "87d9dfd15881562e10476f9654f33be81be548e5",
    "submission/heights.py": "ff4266a70d10bb97937eab25b9d20496a96c6ef3",
    "submission/packets.py": "65dec22f383a243bb6e16b924db2dee89a3b861c",
    "check_output.txt": "921c755a82d74b3aa3f7f26e58e12079209d8bfb",
}


class Failure(Exception):
    pass


def check(ok, message):
    if not ok:
        raise Failure(message)


def authenticate(root):
    for name, expected in BLOBS.items():
        data = (root / name).read_bytes()
        oid = hashlib.sha1(b"blob %d\0" % len(data) + data).hexdigest()
        check(oid == expected, f"Git blob mismatch for {name}")
    print(f"PASS  {len(BLOBS)} Git blobs at {COMMIT}")


def det(u, v):
    return u[0] * v[1] - u[1] * v[0]


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def norm(u):
    return dot(u, u)


def gap(u, v):
    return R(det(u, v)**2, norm(u) * norm(v))


def cross(v):
    a, b, c, d = v
    num, den = det(a, d) * det(b, c), det(a, c) * det(b, d)
    check(den - num == det(a, b) * det(c, d), "Plucker relation")
    return R(num, den)


def height_key(r):
    a, d = r.numerator, r.denominator
    return max(abs(a), d, abs(a-d))


def prime_max(n):
    return max((p for p in range(2, n+1)
                if n % p == 0 and all(p % i for i in range(2, isqrt(p)+1))),
               default=1)


def axis_height(r, cap=9):
    """Factor opposite minors, whose three products have a common scale.

    For axes, slope one, slope r the absolute minors are a,b,c,d,e,f
    in lexicographic order. (a*f,b*e,c*d) = g*(|A-D|,D,|A|).
    These identities reconstruct the last two rays with their given signs.
    """
    A, D0 = r.numerator, r.denominator

    def pairs(n):
        return [(j, n//j) for j in range(1, cap+1)
                if n % j == 0 and n//j <= cap]

    best = None
    for g in range(1, cap**2 // height_key(r) + 1):
        choices = [pairs(g*i) for i in (abs(A-D0), D0, abs(A))]
        for (a, f), (b, e), (c, d) in product(*choices):
            x2, y2, w2 = R(a*b, d), R(a*d, b), R(b*d, a)
            last = e**2 / y2 + c**2 / x2
            check(w2 * e**2 / y2 * (r-1)**2 == f*f, "fourth ray")
            bound = max(x2, y2, 2*w2, last)
            if bound <= cap and (best is None or bound < best):
                best = bound
    return best


def table():
    slopes = {R(a, d) for d in range(1, 6) for a in range(-5, 10)
              if a not in (0, d)}
    return {r: axis_height(r) for r in sorted(slopes)}


def heights(mut=None):
    results = table()
    check((len(results), sum(h is not None for h in results.values())) == (51, 43),
          "cap counts")
    for r, h in results.items():
        if h is None:
            continue
        a, d = r.numerator, r.denominator
        v = [(1, 0), (0, 1), (1, 1), (d, a)]
        alpha2 = min(gap(*p) for p in combinations(v, 2))
        check(cross(v) == r and h**2 >= max(1/alpha2, height_key(r)), "height lower")
        check(h >= prime_max(abs(a*d*(a-d))) and
              h*h*alpha2 <= 64 * height_key(r)**2, "prime or upper bound")
    check([results[r] for r in (-1, 2, R(3, 2), R(5, 3), R(9, 5), -5)]
          == [2, 4, 6, 6, R(15, 2), 6], "height samples")
    # All vectors below carry a common factor 1/sqrt(5).
    bad = [(5, 0), (0, 5), (1, 1), (1, -5)]
    minors = [R(det(*p), 5) for p in combinations(bad, 2)]
    check(max(map(norm, bad)) == 26 and cross(bad) == -5, "false cap witness")
    tested = minors[:-1] if mut == "drop-minor" else minors
    check(any(x.denominator != 1 for x in tested), "spurious H=26/5 accepted at -5")
    return "51 slopes by opposite-minor factorization, 43 feasible, H(-5)=6"


def sequences(mut=None):
    for p in (2, 3, 5, 13, 47, 127, 257, 509, 1009, 7919):
        check(all(p % j for j in range(2, isqrt(p)+1)), "prime input")
        v = [(p, 0), (0, p), (p, p), (p, 2*p+1)]
        check(all(det(*xy) % p == 0 for xy in combinations(v, 2)), "scaled lattice")
        check(max(map(norm, v)) <= 10*p*p and cross(v) == 2 + R(1, p)
              and height_key(cross(v)) == 2*p+1, "linear example")
    cancellations = set()
    for n in range(2, 2002):
        v = [(n, 1), (-1, n), (n, n+1), (n+1, 2*n)]
        r = cross(v)
        num = (2*n*n-n-1) * (n*n+n+1)
        den = n**3 * (n+3)
        g = gcd(num, den)
        check(r == R(num, den) and gcd(num, n) == 1, "ratio formula")
        check((70 if mut == "cancel" else 140) % g == 0, f"cancellation divisor {g}")
        check(max(map(norm, v)) <= 7*n*n and n**4 <= height_key(r)*140,
              "square-root growth")
        cancellations.add(g)
    check(cancellations == {i for i in range(1, 141) if 140 % i == 0},
          "divisor coverage")
    return "10 primes, 2000 integral examples, all 12 divisors of 140 attained"


def angles(mut=None):
    M = 10**9
    pool = [(0, 1), (1, 0), (1, 1), (1, -1), (2, 1), (-3, 2),
            (M, 1), (M, 2), (1, M), (3, 4)]
    cases = list(combinations(pool, 4))
    N = 10**40
    cases.append(((1, 0), (N, 1), (0, 1), (-1, N)))
    ties = 0
    count = 0
    for index, v in enumerate(cases):
        edges = sorted((gap(*p), p) for p in combinations(v, 2))
        x, edge = edges[0]
        y = edges[1][0]
        ties += int(index < 210 and x == y)
        if mut == "ignore-ties":
            y = min(s for s, _ in edges if s > x)
        for z in v:
            old = [p for p in v if p != z]
            alpha = min(gap(*pair) for pair in combinations(old, 2))
            nu = min(gap(z, p) for p in old)
            # The canonical representatives have common scale given by
            # the linear dependence with coefficients [bc],[ca],[ab].
            weights = [abs(det(old[i-2], old[i-1])) for i in range(3)]
            cap = max(norm(u)*w*w for u, w in zip(old, weights))
            H0 = R(cap, weights[0]*weights[1]*weights[2])
            check(1 <= alpha * H0**2 <= 4, "canonical triple")
            check(min(alpha, nu) == x and alpha <= 4*y, "deletion converse")
            for K in (3, 9, 27, 3**12):
                F2 = max(K**2/x, K**4/y)
                check(4*max(K**4/alpha, K**2/nu) >= F2, "lower scale")
                if z in edge:
                    check(nu == x and alpha >= y, "second gap must count multiplicity")
                    check(max(K**4*H0**2, K**2/nu) <= 4*F2, "upper scale")
                count += 1
    check((count, ties) == (3376, 7), "angle coverage")
    return "3360 marked cases (7 tied quadruples) plus 16 near-degenerate tie cases"


# Work exactly in Z[sqrt(2)] with a common denominator 2**depth.
def mul(u, v):
    a, b = u
    c, d = v
    return a*c + 2*b*d, a*d + b*c


def inner(left, right):
    a = b = 0
    for u, v in zip(left, right):
        x, y = mul(u, v)
        a += x
        b += y
    return a, b


def expand(signs):
    coeff = [(1, 0)]
    for j, s in enumerate(signs):
        step = 3**j
        out = [(0, 0)] * (len(coeff) + 2*step)
        for i, u in enumerate(coeff):
            for k, c in enumerate(((-s, 0), (0, 1), (s, 0))):
                a, b = mul(u, c)
                x, y = out[i + k*step]
                out[i + k*step] = (x+a, y+b)
        coeff = out
    return coeff


def rows(mut=None):
    for depth in range(1, 6):
        K, scale = 3**depth, 4**depth
        family = [expand(s) for s in product((-1, 1), repeat=depth)]
        if mut == "flip-phase":
            # Flipping both outer columns preserves Gram, weights and parity.
            for row in family:
                for index in (0, -1):
                    a, b = row[index]
                    row[index] = (-a, -b)
        ref = family[0]
        for i, row in enumerate(family):
            check(len(row) == K and all(u != (0, 0) for u in row), "support")
            for j, other in enumerate(family[:i+1]):
                check(inner(row, other) == (scale * (i == j), 0), "Gram")
            check(all(mul(x, x) == mul(y, y) for x, y in zip(row, ref)), "weights")
            # All Laurent coefficients of |P|^2, using symmetry for negative lags.
            for lag in range(1, K):
                check(inner(row, row[lag:]) == inner(ref, ref[lag:]),
                      f"exceptional modulus changes at lag {lag}")
            check(row == family[-1-i][::-1], "parity")
            w = [mul(u, u)[0] for u in row]
            check(sum((i-K//2)*p for i, p in enumerate(w)) == 0, "mean")
            var = R(sum((i-K//2)**2*p for i, p in enumerate(w)), scale)
            check(var == R(K*K-1, 8 if mut == "variance" else 16),
                  f"index variance is {var} at K={K}")
    return "b=1..5 exact Gram, weights, every modulus coefficient, parity and variance"


def coordinates(mut=None):
    # In x/ell coordinates the Weyl phase in turns is a*(x+b/2).
    def phase(v, x):
        return v[0] * (x + v[1]/2)

    grid = list(product((R(-2, 5), R(1, 3), R(7, 4)), repeat=2))
    s = R(11, 23)
    for p, v in product(grid, repeat=2):
        lhs = phase(p, s) + phase(v, s+p[1])
        rhs = phase(v, s) + phase(p, s+v[1])
        check(lhs-rhs == det(v, p) * (-1 if mut == "shift" else 1), "Weyl shift sign")
    # Reindex a single summand in the cell Fourier series.
    u = R(-3, 11)
    for a, b, n in product(range(-3, 4), repeat=3):
        direct = a*(s+n+R(b, 2)) - n*u
        via_cell = -(n+b)*u + a*s + b*u + R(a*b, 2)
        check((direct-via_cell).denominator == 1, "Zak phase")
    for a, b, c, d in product(range(-3, 4), repeat=4):
        if a*d-b*c != 1:
            continue
        # Columns (a,c), (b,d) of the physical basis, S is its inverse.
        S = ((d, -b), (-c, a))
        ST = S if mut == "transpose" else tuple(zip(*S))
        check(norm((ST[0][0], ST[1][0])) == b*b+d*d, "physical potential coefficient")
        for x, y in grid:
            g = (dot(S[1], (x, y)), -dot(S[0], (x, y)))
            check(tuple(dot(t, g) for t in ST) == (y, -x), "adapted gradient")
    return "Weyl shifts, integer Zak phase and physical gradient in nonsymmetric frames"


def center(mut=None):
    # Divide the form by 2*pi, use arbitrary nonzero first moment along the shift.
    offsets = (-4, -1, 0, 2, 7)
    moment = R(7, 5)

    def form(a):
        return 8 + 2*moment*a + a*a

    total = 0
    for counts in product(range(5), repeat=len(offsets)):
        if sum(counts) != 8:
            continue
        w = [R(k, 8) for k in counts]
        avg = dot(w, offsets)
        var = dot(w, [(x-avg)**2 for x in offsets])
        diff = sum(p*q*(x-y)**2 for x, p in zip(offsets, w)
                   for y, q in zip(offsets, w)) / 2
        check(diff == var and var >= R(1, 4), "pair variance inequality")
        check(dot(w, list(map(form, offsets))) ==
              form(0 if mut == "no-center" else avg) + var, "seed centering")
        total += 1
    return f"{total} weight vectors including unused offsets, nonzero seed mean"


def spacing_input(K, N):
    # Normalize time by q=t/sqrt(N^2+1). All the circular shifts are rational
    # for rational q. Both the time window and the margin have rational 4th powers.
    s = N*N + 1
    B4 = max(4*K**4, K*K*s)
    q4 = R(B4, K**4 * s*s)
    shifts = ((1, 1), (N, 1), (N-1, 2), (N+1, 2))
    return q4, [(h, R(l*l, 32**4 * B4)) for h, l in shifts]


def misses(q, K, shifts):
    for k in range(1, K):
        for h, e4 in shifts:
            a = (k*h*q.numerator) % q.denominator
            distance = min(a, q.denominator-a)
            if distance**4 * e4.denominator <= e4.numerator * q.denominator**4:
                return k
    return None


def fraction_estimate(K, N):
    """Separate numerical check of the reported rounded diagnostics only.

    In q coordinates use a sweep of signed endpoints, then add the entire
    lengths for long runs with the paper's cutoff. No outward rounding here.
    """
    q4, shifts = spacing_input(K, N)

    def fourth(r):
        return (D(r.numerator)/r.denominator).sqrt().sqrt()

    with localcontext() as ctx:
        ctx.prec = 60
        top = fourth(q4)
        bottom = top/2
        events = []
        length = D(0)
        for h, e4 in shifts:
            e = fourth(e4)
            for scale in range(h, K*h, h):
                first, last = int(bottom*scale-e), int(top*scale+e)
                if last-first > 60:
                    length += (last-first+1)*2*e/scale
                    continue
                for j in range(first, last+1):
                    left, right = max(bottom, (j-e)/scale), min(top, (j+e)/scale)
                    if left < right:
                        events.extend(((left, 1), (right, -1)))
        active, prev = 0, bottom
        for x, sign in sorted(events):
            if active:
                length += x-prev
            active += sign
            prev = x
        check(active == 0, "sweep did not close")
        return length / bottom


def spacing(mut=None):
    if mut == "adjacent":
        q4, shifts = spacing_input(9, 3)
        q = R(2, 7)
        check(q4/16 <= q**4 <= q4 and misses(q, 2, shifts) is None, "control setup")
        k = misses(q, 9, shifts)
        check(k is None, f"nonadjacent modular collision at k={k}")
    values = []
    for K in (3, 9, 27, 81):
        for N in (3, 2*K-1, 2*K, 2*K+1, 10**6, 10**12, 10**40):
            q4, shifts = spacing_input(K, N)
            den = 10**55
            upper = R(isqrt(isqrt(int(q4*den**4))), den)
            # A decimal grid aliases the large powers of ten in this test.
            for j in range(1009, 504, -1):
                q = upper * j / 1009
                if misses(q, K, shifts) is None:
                    check(q4/16 <= q**4 <= q4, "time window")
                    break
            else:
                raise Failure(f"no rational step for {(K,N)}")
            if N < 10**40:
                values.append(fraction_estimate(K, N))
    lo, hi = min(values), max(values)
    check(lo > 0 and hi < D(5)/8, "forbidden fraction")
    check((round(lo, 10), round(hi, 10)) == (D("0.0000002763"), D("0.0990492643")),
          "rounded diagnostic extrema")
    return f"28 exact spacing witnesses, 24 sweeps, extrema {lo:.10f}, {hi:.10f}"


def fragmented(mut=None):
    # One rotated reading in turns. Put zero-trace cosine lobes on the
    # intervals, with arbitrary nonzero amplitudes. Repeated arcs are allowed
    # within a packet. The total real support length exceeds 1/J.
    width = R(1, 10)
    starts = [x + k for k in (0, 2) for x in (R(-1, 20), R(2, 5))]
    offsets = (0, R(1, 3), R(2, 3))
    if mut == "wrap":
        offsets = (0, R(1, 3), 1)
    distances = [abs(a-b+x-y) for a, b in combinations(offsets, 2)
                 for x, y in product(starts, repeat=2)]
    check(min(distances) >= width, "real supports overlap")
    check(min(abs(u - round(u)) for u in distances) >= width,
          "real separation lost after wrapping")
    delta = min(abs(a-b) for a, b in combinations(offsets, 2))
    # Divide energies by pi/2, take |p|=|D|=1 in this reading.
    check(len(starts)*width > R(1, 3) and 1/width**2 >= max(9, 1/delta**2),
          "component Dirichlet check")
    return "fragmented single reading, 4 lobes per packet including a wrapped arc"


def constants(mut=None):
    # Endpoint values for the worst ratios in the analytic estimates.
    m, K = 2, 3
    check(4*(1+R(1, 8*m)) < 5 and R(5, 8) < 1, "return bound")
    check(R(K*K-1, 4) > R(K*K, 9), "balanced AM-GM")
    check(8 < (12*m*K)**2, "cell inclusion")
    divisor = 22 if mut == "width" else 24
    check(2*16**2 < divisor**2, "projected diameter exceeds spacing allowance")
    cost = R(divisor**2, 4) + (R(2, K**2)+R(1, 8))/m**2
    check(cost < 146 and 146*3**2*2 == 2628, "upper constant")
    check(R(1, 3)/2 == R(1, 6) and 324+50+1 == 375, "remaining constants")
    check(R(40, 32*9) > R(1, 9), "impossible packing")
    return f"limiting upper coefficient <= {cost} < 146, quadruple coefficient 2628"


TESTS = (coordinates, fragmented, center, rows, spacing, heights, sequences, angles, constants)
MUTANTS = {
    "shift": (coordinates, "Weyl shift sign"),
    "transpose": (coordinates, "physical potential coefficient"),
    "wrap": (fragmented, "real separation"),
    "no-center": (center, "seed centering"),
    "flip-phase": (rows, "exceptional modulus"),
    "variance": (rows, "index variance"),
    "adjacent": (spacing, "nonadjacent modular collision"),
    "drop-minor": (heights, "spurious H"),
    "cancel": (sequences, "cancellation divisor"),
    "ignore-ties": (angles, "second gap"),
    "width": (constants, "projected diameter"),
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pinned-dir", type=Path, help="read-only pin check")
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--table", action="store_true")
    modes.add_argument("--mutant", choices=MUTANTS)
    args = parser.parse_args()
    if args.pinned_dir:
        authenticate(args.pinned_dir)
    if args.table:
        for slope, h in table().items():
            print(slope, h)
        return 0
    if args.mutant:
        MUTANTS[args.mutant][0](args.mutant)
        print("SURVIVED", args.mutant)
        return 0
    for test in TESTS:
        print("PASS ", test())
    for name, (test, expected) in MUTANTS.items():
        try:
            test(name)
        except Failure as exc:
            if not str(exc).startswith(expected):
                raise
            print("REJECT", name, "-", exc)
        else:
            raise Failure(f"mutant survived {name}")
    print(f"PASS  {len(TESTS)} groups, {len(MUTANTS)} intentional mutations rejected")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Failure as error:
        print("FAIL", error, file=sys.stderr)
        sys.exit(1)
