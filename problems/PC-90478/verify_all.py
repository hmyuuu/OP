#!/usr/bin/env python3
"""Finite exact checks for PC-90478. No network, files, packages, or randomness."""
import sys
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial

if not __debug__:
    raise SystemExit("Run without -O or -OO.")


def require(value, why):
    if not value:
        raise ArithmeticError(why)


def negative_control(label, test):
    try:
        test()
    except ArithmeticError as exc:
        print("NEGATIVE control rejected:", label, "-", exc)
        return
    raise ArithmeticError("negative control unexpectedly passed: " + label)


def rank(rows):
    piv = {}
    for v in rows:
        while v:
            i = v.bit_length()
            if i not in piv:
                piv[i] = v
                break
            v ^= piv[i]
    return len(piv)


def span(rows):
    out = [0]
    for v in rows:
        out.extend([v ^ u for u in out])
    return out


def signed(mask, t):
    return (mask & ((1 << t) - 1)).bit_count() - (mask >> t).bit_count()


def mul(z, w):
    # Z[sqrt(2)] or Q[sqrt(2)]
    a, b = z
    c, d = w
    return a*c + 2*b*d, a*d + b*c


def nonnegative(a, b):
    # Exact sign of a + b sqrt(2).
    if a >= 0:
        return b >= 0 or a*a >= 2*b*b
    return b > 0 and 2*b*b >= a*a


COS2 = [(2, 0), (0, 1), (0, 0), (0, -1),
        (-2, 0), (0, -1), (0, 0), (0, 1)]


def exact_f(phases):
    a, b = len(phases), 0
    for u, v in combinations(phases, 2):
        c, d = COS2[(u-v) % 8]
        a += c
        b += d
    return a, b


def paired_count(N, t):
    # Insert occurrences of each configuration independently into both lists.
    row = [1] + [0]*t
    for _ in range(N):
        row = [sum(comb(i, j)**2 * row[i-j] for j in range(i+1))
               for i in range(t+1)]
    return row[t]


def column_counts(t):
    # Counts in (1) for n=1,2,3 using bitsets of compatible neighbors.
    cols = [v for v in range(1 << (2*t)) if signed(v, t) % 8 == 0]
    adj = [sum(1 << j for j, u in enumerate(cols) if signed(u & v, t) % 4 == 0)
           for v in cols]
    triangles = 0
    for a in adj:
        b = a
        while b:
            low = b & -b
            triangles += (a & adj[low.bit_length()-1]).bit_count()
            b ^= low
    return len(cols), sum(a.bit_count() for a in adj), triangles


def phases_and_moments():
    counts = {t: column_counts(t) for t in range(1, 7)}
    for n in range(1, 4):
        N = 1 << n
        E = list(combinations(range(n), 2))
        configs = list(product(range(2), repeat=n))
        pairs = [[x[i]*x[j] for i, j in E] for x in configs]
        # Check the raw spin and character formulas on each coordinate.
        for x in configs:
            z = [1-2*i for i in x]
            for i in range(n):
                require(z[i]-1 == -2*x[i], "field change of variables")
            for i, j in E:
                require(z[i]*z[j]-1 == 2*(-x[i]-x[j]+2*x[i]*x[j]),
                        "edge change of variables")
        sums = [[0, 0] for _ in range(7)]
        total = zeros = 0
        for c in product(range(4), repeat=len(E)):
            quad = [2*sum(a*b for a, b in zip(c, z)) for z in pairs]
            for b in product(range(8), repeat=n):
                values = [q + sum(a*y for a, y in zip(b, x))
                          for q, x in zip(quad, configs)]
                value = exact_f(values)
                if any(c) or any(b):
                    a0, b0 = value
                    require(nonnegative(N*N-2*a0, F(N*N, 2)-2*b0),
                            "overlap exceeds cos(pi/8)^2")
                total += 1
                zeros += value == (0, 0)
                term = (1, 0)
                for t in range(1, 7):
                    term = mul(term, value)
                    sums[t][0] += term[0]
                    sums[t][1] += term[1]
        require(total == 2**(n*n+2*n), "class count")
        extra = []
        for t in range(1, 7):
            count = counts[t][n-1]
            require(sums[t] == [total*count, 0], "raw and replica moments disagree")
            extra.append(count - paired_count(N, t))
            require(extra[-1] >= 0, "paired lower bound")
        require(counts[2][n-1] == 2*N*N-N, "exact second moment")
        print(f"n={n} reduced instances={total} zeros={zeros} "
              f"orders 1..6 unpaired={extra}")
    negative_control("all contributing tuples pair at t=4",
                     lambda: require(counts[4][2] == paired_count(8, 4),
                                     "nonzero unpaired count at n=3"))
    return counts


def all_systematic(t, r):
    # RREF pivot positions in the original signed coordinate order.
    for piv in combinations(range(2*t), r):
        free = [i for i in range(2*t) if i not in piv]
        choices = [[x for x in range(1 << len(free)) if x.bit_count() % 2 and
                    all(j > i or not (x >> a & 1) for a, j in enumerate(free))]
                   for i in piv]

        def visit(rows):
            if len(rows) == r:
                basis = [(1 << i) | sum((1 << j) for a, j in enumerate(free)
                                         if x >> a & 1) for i, x in zip(piv, rows)]
                yield rows, basis
            else:
                for x in choices[len(rows)]:
                    if all((x & u).bit_count() % 2 == 0 for u in rows):
                        yield from visit(rows + [x])
        yield from visit([])


def double_minor(rows, width):
    r = len(rows)
    cols = [sum(1 << i for i, x in enumerate(rows) if x >> j & 1)
            for j in range(width)]
    for R in range(r//2, -1, -1):
        masks = [sum(1 << i for i in a) for a in combinations(range(r), R)]
        for J in combinations(cols, R):
            good = [mask for mask in masks if rank(x & mask for x in J) == R]
            for I in good:
                for K in good:
                    if I & K:
                        continue
                    outside = ((1 << r)-1) ^ (I | K)
                    S = span(J)
                    for v in cols:
                        residuals = []
                        for mask in (I, K):
                            w = next(x for x in S if (v ^ x) & mask == 0)
                            residuals.append(((v ^ w) & outside).bit_count())
                        require(min(residuals) <= 1, "maximal minor residual")
                    return R
    raise ArithmeticError("missing empty minor")


def subspaces():
    for t in range(1, 5):
        nspaces = nbases = paired = 0
        for r in range(t+1):
            d = t-r
            for rows, basis in all_systematic(t, r):
                nspaces += 1
                W = span(basis)
                require(len(set(W)) == 1 << r, "invalid basis")
                R = double_minor(rows, t+d)
                # Sum the bias upper bounds in Q[sqrt(2)].
                a = b = F(0)
                matrices = []
                for v in W:
                    pol = [sum(((u & v & w).bit_count() % 2) << j
                               for j, w in enumerate(basis)) for u in basis]
                    matrices.append(pol)
                    h = rank(pol)
                    if h % 2:
                        b += F(1, 1 << ((h+1)//2))
                    else:
                        a += F(1, 1 << (h//2))
                    bias = sum((-1)**((signed(v & x, t)//2) % 2) for x in W)
                    require(bias*bias*(1 << h) <= len(W)**2, "quadratic bias")
                c, e = F(1 << (d+r)), F(0)
                for _ in range(R):
                    c, e = mul((c, e), (F(3, 4), F(1, 8)))
                require(nonnegative(c-a, e-b), "rank estimate (4)")
                if d == 0 and all(not any(M) for M in matrices):
                    labels = Counter(sum(((x >> i) & 1) << j
                                         for j, x in enumerate(basis))
                                     for i in range(2*t))
                    require(len(labels) == t and set(labels.values()) == {2},
                            "product-closed classification")
                weight_ok = sum(1 << i for i, x in enumerate(W)
                                if signed(x, t) % 8 == 0)
                if d == 0 and weight_ok.bit_count() == len(W) and all(
                        not any(M) for M in matrices):
                    paired += 1
                    continue
                compat = [sum(1 << i for i, x in enumerate(W)
                              if signed(v & x, t) % 4 == 0) for v in W]
                best = 0
                for idx in combinations(range(1, len(W)), r):
                    if rank(idx) != r:
                        continue
                    nbases += 1
                    allowed = weight_ok
                    for i in idx:
                        allowed &= compat[i]
                    best = max(best, allowed.bit_count())
                require(nonnegative(a-best, b), "basis fraction (3)")
                require((best**64 << (1+d+R)) <= 2**(64*t), "contraction (5)")
        require(paired == factorial(t), "permutation space count")
        print(f"t={t} self-orthogonal spaces={nspaces} permutation spaces={paired} "
              f"other unordered bases={nbases}")


def lag(j):
    # Polynomial in the basis x^r/r!, padded on demand.
    return [(-1)**r * comb(j, r) for r in range(j+1)] if j >= 0 else []


def integral(u, v, h=0):
    require(h in (0, 1), "invalid shift")
    return sum(a*b*comb(r+l, r)*(1 if h == 0 else r+l+1)
               for r, a in enumerate(u) for l, b in enumerate(v))


def polynomials():
    for i in range(21):
        u = lag(i)
        for j in range(21):
            require(integral(u, lag(j)) == int(i == j), "orthogonality")
        prev, now, nxt = lag(i-1)+[0, 0], u+[0], lag(i+1)
        for r in range(i+2):
            require(r*now[r-1] ==
                    (2*i+1)*now[r] - (i+1)*nxt[r] - i*prev[r], "recurrence")
            if r <= i:
                require((r+1)*now[r+1] + (i-r)*now[r] == 0, "ODE")
    for d in (1, 2, 3, 20, 32, 40, 60, 80, 100):
        Q = [sum((d-j)*lag(j)[r] for j in range(r, d)) for r in range(d)]
        s0 = F(integral(Q, Q), d*d)
        s1 = F(integral(Q, Q, 1), d*d)
        require(s0 == F((d+1)*(2*d+1), 6*d), "Q mass")
        require(s1 == F(d+1, 2*d), "Q first moment")
        if d % 20 == 0:
            t = d//20
            require(s0-F(20*t, 3)*s1 >= F(19*t, 6), "small-value certificate")
            require(F((d+1)**2, 4) <= 111*t*t, "small-value maximum")
        if d == 32:
            gap = s0/8-F(5, 3)*s1
            require(gap > F(1, 2), "collision separation")
            print("Q32 separation lower bound =", gap)
    c = F(1, 1 << 16)
    require(24*c-(1-c)/64 <= -F(1, 80), "exponent in (2)")
    require(2*15**16 <= 16**16, "rational rank contraction")
    require(F(1, 3)-F(1, 64) > F(9, 16)**2, "high degree count")
    require(2*F(29, 64)+F(1, 64) <= F(15, 16), "row and column bounds")
    require(2*20+1 <= 2**8, "polynomial moment range")
    gamma = (F(1, 40)-F(1, 2**17))/2 - F(1, 256)
    require(gamma > F(1, 128), "robust witness correlation (13)")
    print("Laguerre identities and constants passed; t times correlation >=", gamma)


def fourier_check(counts):
    # Independently form the actual input-frequency dictionaries for n=3.
    # Retain distinct lists without further filtering. This tests the finite
    # pairing estimates, not the large-n existence of reference sets.
    configs = list(product(range(2), repeat=3))
    N = len(configs)
    features = [tuple([-y for y in x] + [-a-b+2*a*b for a, b in combinations(x, 2)])
                for x in configs]
    diff = [[tuple((a-b) % 8 for a, b in zip(u, v)) for v in features]
            for u in features]
    zero = (0,)*6
    powers = [Counter({zero: 1})]
    for j in range(1, 4):
        q = Counter()
        for old, weight in powers[-1].items():
            for row in diff:
                for delta in row:
                    q[tuple((a+b) % 8 for a, b in zip(old, delta))] += weight
        powers.append(q)
        require(q[zero] == counts[j][-1], "zero mode")
        require(sum(z*z for z in q.values()) == counts[2*j][-1], "Parseval")
        distinct = Counter()
        for pos in combinations(range(N), j):
            for neg in combinations([a for a in range(N) if a not in pos], j):
                freq = tuple(sum(diff[a][b][u] for a, b in zip(pos, neg)) % 8
                             for u in range(6))
                distinct[freq] += factorial(j)**2
        L = Counter()
        for r, coeff in enumerate(lag(j)):
            for key, val in powers[r].items():
                L[key] += F(coeff*val, factorial(r)*N**r)
        T = {key: F((-1)**j * val, factorial(j)*N**j)
             for key, val in distinct.items()}
        distance2 = sum((c-T.get(key, 0))**2 for key, c in L.items())
        norm2 = sum(x*x for x in T.values())
        inner = sum(L[key]*val for key, val in T.items())
        good = F(sum(distinct.values()), N**(2*j))
        errors = [counts[t][-1]-paired_count(N, t) for t in range(1, 2*j+1)]
        require(norm2 <= 1 + F(errors[-1], factorial(j)**2*N**(2*j)),
                "T norm inequality")
        penalty = sum(F(comb(j, r)*errors[r+j-1],
                        factorial(j)*factorial(r)*N**(r+j)) for r in range(j))
        require(inner >= good-penalty, "mixed pairing inequality")
        require(distance2 == sum(c*c for c in L.values())-2*inner+norm2,
                "squared difference")
        print(f"n=3 j={j} Fourier modes of X^j={len(q)} "
              f"distinct-list fraction={good} squared distance={distance2}")


def affine_and_cross():
    # Confirm that fixing the neighboring columns and edge frequencies
    # determines the unknown column for every small affine basis.
    for j in (1, 2):
        size = 1 << (2*j)
        edges = [[(-signed(x, j)-signed(y, j)+2*signed(x & y, j)) % 8
                  for y in range(size)] for x in range(size)]
        tested = 0
        for S in combinations(range(size), 2*j+1):
            if rank(x ^ S[0] for x in S) < 2*j:
                continue
            tested += 1
            codes = {tuple(edges[x][y] for x in S) for y in range(size)}
            require(len(codes) == size, "reference recovery")
        print(f"j={j} affinely spanning reference bases={tested}")

    def unique_cross(rows, k):
        for delta in product((-1, 0, 1), repeat=len(rows)):
            if not any(delta):
                continue
            if all(sum(d*(2*((y >> j) & 1)-1) for d, y in zip(delta, rows)) % 8 == 0
                   for j in range(k)):
                raise ArithmeticError("extra prefix difference " + str(delta))

    tested = 0
    for k in range(2, 6):
        for t in range(1, k):
            for rows in combinations(range(1, 1 << k), t):
                if rank(rows+((1 << k)-1,)) == t+1:
                    unique_cross(rows, k)
                    tested += 1
    print("regular suffix sets checked =", tested)
    negative_control("drop the all-ones condition", lambda: unique_cross((1, 2), 2))


def accuracy_reduction():
    # One coordinate of a quadruple of uniform shifts. Counts tensorize.
    rows = [(a, b, c, (b+c-a) % 4) for a, b, c in product(range(4), repeat=3)]
    for i, j in combinations(range(4), 2):
        hist = Counter((u[i], u[j]) for u in rows)
        require(len(hist) == 16 and set(hist.values()) == {4}, "pair law")
    hist = Counter(((b+2*u[0]) % 8, (u[1]-u[0]) % 4, (u[2]-u[0]) % 4)
                   for b in range(8) for u in rows)
    require(len(hist) == 8*4*4 and set(hist.values()) == {4}, "two-bit law")
    # The raw lifted data must realize a uniform fiber of the reduction.
    for n in (1, 2, 3):
        E = list(combinations(range(n), 2))
        b = [(3*i+1) % 8 for i in range(n)]
        c = [(j-i) % 4 for i, j in E]
        raw = set()
        for highs in product((0, 1), repeat=len(E)):
            w = [x+4*y for x, y in zip(c, highs)]
            star = [sum(x for e, x in zip(E, w) if i in e) for i in range(n)]
            v = [(-x-y) % 8 for x, y in zip(b, star)]
            require([(-x-y) % 8 for x, y in zip(v, star)] == b, "lift fields")
            require([x % 4 for x in w] == c, "lift edges")
            raw.add(tuple(v+w))
        require(len(raw) == 2**len(E), "fiber size")

    # Compare exact complex sums in the integer basis 1,zeta,zeta^2,zeta^3.
    def amplitude(exps):
        coeff = [0]*4
        for x in exps:
            coeff[x % 4] += (1 if x % 8 < 4 else -1)
        return tuple(coeff)

    def base(b, c, u):
        return [(b[0]+2*u[0])*x+(b[1]+2*u[1])*y+2*c*x*y
                for x, y in product(range(2), repeat=2)]

    checks = zeros = 0
    shifts = list(product(range(4), repeat=2))
    for b in product(range(8), repeat=2):
        for c in range(4):
            vals = [exact_f(base(b, c, u)) for u in shifts]
            require(sum(x for x, _ in vals) == 4*len(shifts)
                    and sum(y for _, y in vals) == 0, "shift normalization")
    for a, b in product(rows, repeat=2):
        u = list(zip(a, b))
        fields = ((a[0]+3*b[1]) % 8, (a[1]-b[2]) % 8)
        edge = (a[2]+b[3]) % 4
        shifted = [base(fields, edge, z) for z in u]
        for new_fields, phases in [((4,), (0, 4)), ((6,), (0, 6)),
                                   ((0, 4), (0, 0, 4, 4))]:
            expected = [v+q for lst, q in zip(shifted, phases) for v in lst]
            actual = []
            for x, y in product(range(2), repeat=2):
                for bits in product(range(2), repeat=len(new_fields)):
                    exponent = (fields[0]+2*a[0])*x+(fields[1]+2*b[0])*y+2*edge*x*y
                    for i, bit in enumerate(bits):
                        exponent += bit*(new_fields[i]+2*((a[i+1]-a[0]) % 4)*x
                                         +2*((b[i+1]-b[0]) % 4)*y)
                    actual.append(exponent)
            require(amplitude(expected) == amplitude(actual), "ancilla interference")
            checks += 1
            zeros += amplitude(actual) == (0, 0, 0, 0)
    require(zeros > 0, "missing successful-zero test")
    print(f"shift laws and normalization passed; interference identities={checks} "
          f"including zeros={zeros}")
    # A mixed moment within a group. The constraint u0+u3 = u1+u2
    # can allow nonmatching terms in E[z0 z3 conjugate(z1 z2)].
    for n in range(1, 6):
        configs = list(range(1 << n))
        hits = 0
        for x, y in product(configs, repeat=2):
            for v, w in {(x, y), (y, x)}:
                # Coefficients of the three independent shifts in the phase.
                if all(all(d % 4 == 0 for d in (a-b, b-c, b-e))
                       for i in range(n) for a, b, c, e in
                       [tuple((p >> i) & 1 for p in (x, y, v, w))]):
                    hits += 1
        require(hits == 2**n, "parallelogram residual")
    require(16**2*F(1, 2**32)*2**17 < F(1, 2), "Taylor remainder ratio")
    require(16**2*F(1, 2**32) < F(1, 200), "truncated moment exponent")
    require(2**20//2**16 == 16, "smoothing cutoff")
    for C in (1, 2, 5, 10):
        B = 20*(C+5)
        A0 = 16*B+20
        K = 2*A0+C+12
        require(5+2*A0-K == -C-7, "grid loss")
        require(B//4 > C+4, "tail exponent using log(2) > 1/2")
    # Check dyadic rounding and a projection step at both relative endpoints.
    for j in range(1, 200):
        mag = F(j, 21)
        for factor in (F(3, 4), F(5, 4)):
            sq = factor*mag**2
            dy = F(1)
            while dy*dy < sq:
                dy *= 2
            while dy*dy >= 4*sq:
                dy /= 2
            require(4*mag <= 8*dy <= 20*mag, "dyadic interval")
    for norm_sq in range(1, 5):
        for violation in (F(1, 5), F(2, 3), F(20)):
            # Witness with margin one against the half-space normal.
            before = (violation+1)**2/norm_sq
            after = F(1, norm_sq)
            require(before-after >= violation**2/4, "projection decrease")
    print("mixed-moment residual, Taylor constants, dyadic bounds and projections passed")


def main():
    counts = phases_and_moments()
    subspaces()
    polynomials()
    fourier_check(counts)
    affine_and_cross()
    accuracy_reduction()
    print("PASS: all finite checks passed; both false strengthenings rejected.")


if __name__ == "__main__":
    main()

