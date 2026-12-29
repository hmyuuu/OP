"""Finite exact checks for PC-14433. Standard library, no auxiliary files."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, gcd, isqrt


class FailedCheck(Exception):
    pass


def require(test, reason):
    if not test:
        raise FailedCheck(reason)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def signs(n):
    return product((-1, 1), repeat=n)


def ensemble(n):
    for values in signs(n * (n + 1) // 2):
        a = [[0] * n for _ in range(n)]
        for (i, j), s in zip(((i, j) for i in range(n) for j in range(i, n)), values):
            a[i][j] = a[j][i] = s
        yield a


def check_sign(a):
    n = len(a)
    require(all(len(row) == n for row in a), "shape")
    require(all(x in (-1, 1) for row in a for x in row), "alphabet")
    require(all(a[i][j] == a[j][i] for i in range(n) for j in range(i)), "symmetry")


def pivots(rows):
    """Integer elimination with primitive rows. Returns independent column indices."""
    if not rows:
        return []
    a = [list(row) for row in rows]
    m, n = len(a), len(a[0])
    cols = []
    for j in range(n):
        r = len(cols)
        i = next((h for h in range(r, m) if a[h][j]), None)
        if i is None:
            continue
        a[i], a[r] = a[r], a[i]
        p, top = a[r][j], a[r][j + 1:]
        for h in range(r + 1, m):
            v = a[h][j]
            if not v:
                continue
            tail = [p * x - v * y for x, y in zip(a[h][j + 1:], top)]
            g = gcd(*tail)
            if g > 1:
                tail = [x // g for x in tail]
            a[h][j:] = [0] + tail
        cols.append(j)
        if len(cols) == m:
            break
    return cols


def nullity(a, root):
    n = len(a)
    return n - len(pivots([[x - root * (i == j) for j, x in enumerate(row)]
                           for i, row in enumerate(a)]))


def inverse(a):
    n = len(a)
    w = [[Q(x) for x in row] + [Q(i == j) for j in range(n)]
         for i, row in enumerate(a)]
    for j in range(n):
        i = next((k for k in range(j, n) if w[k][j]), None)
        require(i is not None, "principal pivot")
        w[i], w[j] = w[j], w[i]
        w[j] = [x / w[j][j] for x in w[j]]
        for k in range(n):
            if k != j:
                w[k] = [x - w[k][j] * y for x, y in zip(w[k], w[j])]
    return [row[n:] for row in w]


def check_elimination(a, beta, scalar, spoil=False):
    n = len(a)
    g = [[beta * a[i][j] + scalar * (i == j) for j in range(n)] for i in range(n)]
    err = [[dot(a[i], a[j]) - g[i][j] for j in range(n)] for i in range(n)]
    basis = pivots(err)
    inv = inverse([[err[i][j] for j in basis] for i in basis])
    fractional = False
    for i in range(n):
        if i in basis:
            continue
        c = [dot([err[i][b] for b in basis], col) for col in zip(*inv)]
        if spoil and c:
            c[0] += 1
        fractional |= any(x.denominator > 1 for x in c)
        v = [a[i][j] - dot(c, [a[b][j] for b in basis]) for j in range(n)]
        for j in range(n):
            rhs = g[i][j] - dot(c, [g[b][j] for b in basis])
            require(dot(v, a[j]) == rhs, "eliminated Gram identity")
    return len(basis), fractional


def check_cubes_and_gram():
    n = 4
    ranks = Counter()
    fractions = 0
    for a in ensemble(n):
        for beta, scalar in ((0, 0), (0, 4), (1, 2), (-2, 0)):
            p, f = check_elimination(a, beta, scalar)
            ranks[p] += 1
            fractions += int(f)
            if (beta, scalar) == (1, 2):
                require(p == n - nullity(a, 2) - nullity(a, -1), "two roots")
    require(set(ranks) == set(range(n + 1)) and fractions, "rank coverage")
    # All affine fibers of each sampled linear map, including empty sets of rows.
    cube = list(signs(n))
    tests = 0
    for k in range(4):
        for rows in combinations(cube, k):
            fibers = Counter(tuple(dot(x, y) for y in rows) for x in cube)
            require(max(fibers.values()) <= 2 ** (n - len(pivots(rows))), "cube fiber")
            tests += 1
    print("Gram elimination: %d cases, %d fractional, ranks 0..4" %
          (sum(ranks.values()), fractions))
    print("Affine sign-cube maps: %d passed" % tests)


def gram_det(rows):
    if not rows:
        return 1
    g = [[dot(v, w) for w in rows] for v in rows]

    def det(a):
        if not a:
            return 1
        return sum((-1)**j * x * det([r[:j] + r[j+1:] for r in a[1:]])
                   for j, x in enumerate(a[0]))
    return det(g)


def check_flag(rows):
    # Squared Gram-Schmidt lengths obtained from exact prefix covolumes.
    k = len(rows)
    cov2 = [gram_det(rows[:j]) for j in range(k + 1)]
    require(min(cov2) >= 1, "independent flag")
    delta2 = cov2[-1]
    for j, x in enumerate(rows):
        require(cov2[j+1] <= k * delta2 * cov2[j], "projected length")
        require(dot(x, x) <= k*k*delta2, "flag length")


def check_lattice():
    zero = (0, 0, 0)
    lines = [v for v in product(range(-4, 5), repeat=3)
             if v > zero and gcd(*v) == 1 and dot(v, v) <= 16]
    # In dimension 3 at R=2, f<=0 allows a line of squared length <=4
    # or a plane of primitive normal squared length <=16. This list is exhaustive.
    candidates = [(0, zero, 1), (3, zero, 1)]
    candidates += [(1, v, dot(v, v)) for v in lines if dot(v, v) <= 4]
    candidates += [(2, v, dot(v, v)) for v in lines]

    def inside(v, w):
        d, x, _ = v
        e, y, _ = w
        return d == 0 or e == 3 or v == w or (d == 1 and e == 2 and dot(x, y) == 0)

    def pot(v):
        return Q(v[2], 4**v[0])

    def best(w):
        choices = [v for v in candidates if all(inside(v, t) for t in w)]
        m = min(map(pot, choices))
        tied = [v for v in choices if pot(v) == m]
        u = max(tied, key=lambda v: v[0])
        require(all(inside(v, u) for v in tied), "largest minimizer")
        return u

    cuts = [(2, v, dot(v, v)) for v in lines]
    first = [best([x]) for x in cuts]
    start = best([])
    jumps = 0
    for i, j in combinations(range(len(cuts)), 2):
        end = best([cuts[i], cuts[j]])
        for mid in (first[i], first[j]):
            require(inside(end, mid) and inside(mid, start), "nested minimizers")
            require(pot(start) <= pot(mid) <= pot(end) <= 1, "potential chain")
            require(pot(end)/pot(mid) == Q(4**(mid[0]-end[0])*end[2], mid[2]),
                    "dual volume ratio")
            jumps += int(mid[0] - end[0] > 1)
    require(jumps > 0, "rank jumps exercised")
    for flag in ([(1, 0, 0)], [(1, 1, 0), (1, 0, 1)],
                 [(1, 1, 0), (1, 0, 1), (0, 1, 1)]):
        check_flag(flag)
    print("Lattice potential: %d spaces, %d chains, %d multiple drops, 3 flags" %
          (len(candidates), len(cuts)*(len(cuts)-1), jumps))


def charpoly(a):
    """Newton identities from integer traces. Coefficients in descending order."""
    n = len(a)
    coeff = [1]
    traces = []
    power = a
    for k in range(1, n + 1):
        traces.append(sum(power[i][i] for i in range(n)))
        c = -dot(coeff, traces[::-1])
        require(c % k == 0, "Newton divisibility")
        coeff.append(c // k)
        if k < n:
            power = [[dot(row, col) for col in a] for row in power]  # a symmetric
    return coeff


def roots(poly, n):
    result = Counter()
    for r in range(-n, n + 1):
        while len(poly) > 1:
            out = [poly[0]]
            for c in poly[1:]:
                out.append(c + r * out[-1])
            if out[-1]:
                break
            result[r] += 1
            poly = out[:-1]
    return result


def parity(spec, n):
    require(sum(v for r, v in spec.items() if r % 2) == n % 2, "root parity")


def record_bound(total, count, weight):
    require(count * (1 << weight) <= total, "record bound")


def check_ensemble(n):
    records = Counter()
    weights = {}
    integral = 0
    total = 1 << (n*(n+1)//2)
    for a in ensemble(n):
        poly = charpoly(a)
        require([x % 2 for x in poly] == [1, n % 2] + [0]*(n-1), "modulo two")
        spec = roots(poly, n)
        if sum(spec.values()) != n:
            continue
        integral += 1
        parity(spec, n)
        marks = []
        by_step = Counter()
        for r, m in spec.items():
            profile = [nullity([row[:k] for row in a[:k]], r) for k in range(n+1)]
            require(profile[-1] == m, "multiplicity")
            require(all(abs(x-y) <= 1 for x, y in zip(profile, profile[1:])), "interlacing")
            for j in range(1, m):
                k = max(i for i in range(n) if profile[i] == j)
                require(profile[k+1] == j+1, "last increase")
                old = [[a[h][l] - r*(h == l) for l in range(k)] for h in range(k)]
                require(len(pivots(old + [a[k][:k]])) == k-j, "orthogonality")
                by_step[k] += j
                marks.append((r, j, k))
        require(all(cost <= k for k, cost in by_step.items()), "joint dimension")
        key = tuple(spec.items()), tuple(marks)
        records[key] += 1
        weights[key] = sum(comb(m, 2) for m in spec.values())
        require(sum(by_step.values()) == weights[key], "exposure exponent")
    for key, count in records.items():
        record_bound(total, count, weights[key])
    print("n=%d: %d/%d integral, %d exposure records" %
          (n, integral, total, len(records)))
    return integral


def partial(t, m):
    if m == 144:
        # A 12 by 12 array over the residues modulo 11, tensored with itself.
        residues = {i*i % 11 for i in range(1, 11)}
        h = [[1]*12] + [[1] + [1 if (i-j) % 11 in residues else -1
                               for j in range(11)] for i in range(11)]
        check_array(h)
        return [[h[i//12][j//12]*h[i%12][j%12] for j in range(m)] for i in range(t)]
    require(0 < t <= m and m & (m-1) == 0, "Walsh shape")
    return [[(-1)**((i & j).bit_count() % 2)
             for j in range(m)] for i in range(t)]


def check_array(T):
    t, m = len(T), len(T[0])
    require(all(len(row) == m and all(abs(x) == 1 for x in row) for row in T),
            "array shape")
    require(all(dot(T[i], T[j]) == m * (i == j)
                for i in range(t) for j in range(i+1)), "partial Gram")


def block(q, u):
    p = q // 2
    e = p % u
    a = p // u - e
    require(2*p == q and p >= u*u and a >= 0, "block size")
    x = [[0]*p for _ in range(p)]
    offset = 0
    for size in [u]*a + [u+1]*e:
        for i in range(offset, offset+size):
            for j in range(offset, offset+size):
                x[i][j] = int(size == u or i != j)
        offset += size
    require(offset == p and all(sum(row) == u for row in x), "regular X")
    d = [[1 if i//p == j//p else 2*x[i%p][j%p]-1
          for j in range(q)] for i in range(q)]
    out = [[d[i//2][j//2] for j in range(2*q)] for i in range(2*q)]
    require(all(sum(row) == 4*u for row in out), "paired row sum")
    return out


def assemble(ell, u, T):
    t, m, b = len(T), len(T[0]), ell-u
    n = 21*ell-u
    require(t+m == 10*ell and b >= 1, "three sizes")
    a = [[1]*n for _ in range(n)]
    for start, q in ((0, t), (2*t, m)):
        for i, row in enumerate(block(q, u)):
            a[start+i][start:start+2*q] = row
    for i in range(2*t):
        for j in range(2*m):
            a[i][2*t+j] = a[2*t+j][i] = T[i//2][j//2] * (-1)**((i+j) % 2)
    for i in range(n):
        a[i][i ^ 1 if i < 2*(t+m) else i] -= 2
    return a


def predict(ell, u, m):
    """Eigenvalues using only sizes, without the assembled matrix or its rows."""
    t, b, h = 10*ell-m, ell-u, isqrt(m)
    require(h*h == m and h > 1 and 0 < t <= m, "square width")
    values = [2+2*h]*t + [2-2*h]*t + [2]*(m-t)
    values += [-2]*(b-1) + [4*u-2, b+4*ell-2, -4*b-2]
    for q in (t, m):
        p = q//2
        e, a = p % u, p//u-p % u
        # Remove one copy of the constant eigenvector of X.
        other = [u]*(a+e-1) + [0]*(a*(u-1)) + [-1]*(e*u)
        require(len(other) == p-1, "X multiplicities")
        values.append(2*q-4*u-2)
        for mu in other:
            values.extend([4*mu-2, -4*mu-2])
    return Counter(values)


def split_action(a, pairs):
    """Exact change of basis to pair sums and differences, without normalizing."""
    n = len(a)
    swap = [i ^ 1 if i < 2*pairs else i for i in range(n)]
    require(all(a[i][j] == a[swap[i]][swap[j]] for i in range(n) for j in range(n)),
            "commuting involution")
    first = list(range(0, 2*pairs, 2))
    rest = list(range(2*pairs, n))
    plus = [[a[i][j] + a[i][j+1] for j in first] + a[i][2*pairs:]
            for i in first + rest]
    minus = [[a[i][j] - a[i][j+1] for j in first] for i in first]
    return plus, minus


def check_spectrum(a, spec, pairs=0):
    check_sign(a)
    n = len(a)
    require(sum(spec.values()) == n and 0 not in spec, "nonzero roots")
    require(sum(k*v for k, v in spec.items()) == sum(a[i][i] for i in range(n)),
            "trace")
    require(sum(k*k*v for k, v in spec.items()) == n*n, "energy")
    parity(spec, n)
    parts = split_action(a, pairs) if pairs else [a]
    for k, multiplicity in sorted(spec.items()):
        require(sum(nullity(block, k) for block in parts) == multiplicity,
                "eigenspace dimension")


def histogram(a):
    # Absolute off-diagonal entries of A^2 are invariant as a multiset
    # under simultaneous signed permutations. Count using Hamming distances.
    bits = [sum(1 << j for j, s in enumerate(row) if s > 0) for row in a]
    return Counter(abs(len(a)-2*(x^y).bit_count()) for x, y in combinations(bits, 2))


def check_construction():
    for ell, u, m in [(2, 1, 16), (3, 2, 16), (3, 1, 16), (8, 2, 64), (17, 3, 144)]:
        t = 10*ell-m
        spec = predict(ell, u, m)
        old = None
        for variant in (0, 1):
            T = partial(t, m)
            if variant:
                if u == 1:
                    for row in T:
                        row[0], row[1] = row[1], row[0]
                else:
                    T[-1] = partial(t+1+(m == 144), m)[-1]
            check_array(T)
            a = assemble(ell, u, T)
            require([[a[2*i][2*t+2*j] for j in range(m)] for i in range(t)] == T,
                    "array recovery")
            check_spectrum(a, spec, t+m if m >= 64 else 0)
            require(a != old, "injection")
            if old is not None:
                require(histogram(a) != histogram(old), "distinct signed orbits")
            old = a
        n = len(a)
        if n == 354:
            require(spec[2] == spec[-2] == 121, "two large multiplicities")
        print("Inequivalent cospectral pair: n=%d, array=%dx%d, m(+2)=%d, m(-2)=%d, outside=%d" %
              (n, t, m, spec[2], spec[-2], n-spec[2]-spec[-2]))


def check_rounding():
    # Test the all-order rounding rule at n=2^k and a rational proxy gamma=1/16.
    # This tests feasibility only. No lower bound for c_* is needed.
    # The asymptotic condition t/2 >= u^2 can fail for smaller k.
    for k in range(36, 113):
        n = 1 << k
        lo, hi = 0, n
        while lo + 1 < hi:
            mid = (lo+hi)//2
            if mid**3 >= n:
                hi = mid
            else:
                lo = mid
        ell = (n+hi+20)//21
        u, b = 21*ell-n, n-20*ell
        z = n//(16*k)
        m = 4*isqrt((10*ell-z)//4)**2
        t = 10*ell-m
        require(lo**3 < n <= hi**3 and hi <= u < hi+21, "cube rounding")
        require(2*(t+m)+b == n and b > 0 and m >= t >= z and not t % 2,
                "rounded sizes")
        require(isqrt(m)**2 == m and not m % 4 and t-z < 4*isqrt(m)+4,
                "square rounding")
        require(min(t, m)//2 >= u*u, "rounded regular blocks")
        s = 4*u
        require(s+b == (b+4*ell)-4*b and s*b-20*ell*b == -4*b*(b+4*ell),
                "quotient roots")
    print("Parameter rounding and quotient: 77 exact powers of two")


def check_constant():
    # Alternating arctan interval and the identity pi/4=4 atan(1/5)-atan(1/239).
    def atan_bounds(q):
        low = sum(Q((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(12))
        return low, low + Q(1, 25*q**25)

    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    low, high = 16*a-4*d, 16*b-4*c
    require(Q(2701898, 10**7) < 8/(3*high**2) < 8/(3*low**2) < Q(2701899, 10**7),
            "semicircle constant")
    print("Semicircle constant: 0.2701898 < 8/(3*pi^2) < 0.2701899")


def negative_controls():
    def reject(label, reason, fn):
        try:
            fn()
        except FailedCheck as exc:
            require(str(exc) == reason, "unexpected rejection of " + label)
            print("REJECT " + label + " [" + reason + "]")
            return
        raise FailedCheck("negative control accepted: " + label)

    T = partial(4, 16)
    clean = assemble(2, 1, T)
    spec = predict(2, 1, 16)
    T[0][0] *= -1
    reject("damaged array", "partial Gram", lambda: check_array(T))
    # This injection still preserves symmetry, sign entries, trace and energy.
    reject("damaged embedding", "eigenspace dimension",
           lambda: check_spectrum(assemble(2, 1, T), spec))
    changed = [row[:] for row in clean]
    changed[0][1] *= -1
    reject("one-sided edit", "symmetry", lambda: check_sign(changed))
    changed[0][1] = changed[1][0] = 3
    reject("wrong pair correction", "alphabet", lambda: check_sign(changed))
    reject("nonsquare width", "square width", lambda: predict(3, 1, 20))
    reject("wrong pivot coefficient", "eliminated Gram identity",
           lambda: check_elimination([[1]*3 for _ in range(3)], 0, 0, True))
    reject("singular pivot", "principal pivot", lambda: inverse([[1, 1], [1, 1]]))
    reject("dependent flag", "independent flag", lambda: check_flag([(1, 1), (2, 2)]))
    reject("two odd roots", "root parity", lambda: parity({-1: 1, 1: 1}, 2))
    reject("overweight record", "record bound", lambda: record_bound(16, 3, 3))


def main():
    print("PC-14433 | finite exact verification")
    check_cubes_and_gram()
    check_lattice()
    counts = [check_ensemble(n) for n in range(1, 6)]
    require(counts == [2, 4, 40, 80, 2464], "exhaustive counts")
    check_construction()
    check_rounding()
    check_constant()
    negative_controls()
    print("PASS | all finite checks passed and 10 negative controls rejected")


if __name__ == "__main__":
    main()
