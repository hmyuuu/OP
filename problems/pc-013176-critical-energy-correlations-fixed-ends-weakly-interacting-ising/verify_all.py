"""Exact finite checks for PC-013176. Run with Python 3.10+ in isolated mode."""
from fractions import Fraction as Q
from itertools import product
from math import prod


def check(ok, description):
    if not ok:
        raise AssertionError(description)


def mutation(name, wrong, correct):
    check(wrong != correct, "undetected mutation " + name)
    print("REJECT", name)


def signed(bit):
    return 1 - 2 * (bit & 1)


def parity(mask):
    return mask.bit_count() & 1


def zeros(n):
    return [[Q(0) for _ in range(n)] for _ in range(n)]


def identity(n):
    a = zeros(n)
    for j in range(n):
        a[j][j] = Q(1)
    return a


def plus(a, b, c=1):
    return [[x + c*y for x, y in zip(row, col)] for row, col in zip(a, b)]


def scale(a, c):
    return [[c*x for x in row] for row in a]


def tr(a):
    return list(map(list, zip(*a)))


def mul(a, b):
    bt = list(zip(*b))
    return [[sum((x*y for x, y in zip(row, col) if x and y), Q(0))
             for col in bt] for row in a]


def inverse(a):
    n = len(a)
    m = [row[:] + ii for row, ii in zip(a, identity(n))]
    for i in range(n):
        p = next(p for p in range(i, n) if m[p][i])
        m[p], m[i] = m[i], m[p]
        m[i] = [x / m[i][i] for x in m[i]]
        for j in range(n):
            if j != i and m[j][i]:
                m[j] = [x - m[j][i]*y for x, y in zip(m[j], m[i])]
    return [row[n:] for row in m]


def pfaffian(a):
    m = [row[:] for row in a]
    v = Q(1)
    for i in range(0, len(m), 2):
        j = next((j for j in range(i+1, len(m)) if m[i][j]), None)
        if j is None:
            return Q(0)
        if j != i+1:
            m[j], m[i+1] = m[i+1], m[j]
            for row in m:
                row[j], row[i+1] = row[i+1], row[j]
            v = -v
        pivot = m[i][i+1]
        v *= pivot
        for j in range(i+2, len(m)):
            for k in range(j+1, len(m)):
                m[j][k] += (m[i][k]*m[i+1][j]-m[i][j]*m[i+1][k])/pivot
                m[k][j] = -m[j][k]
    return v


# Vertices are numbered in row-major order. Edges store start, end,
# direction and seam bit mask. A planar dual has a face at (x+1/2,y+1/2).
def edges(n, m, torus):
    out = []
    for y in range(m):
        for x in range(n):
            i = y*n+x
            out.append((i, y*n+(x+1) % n, 0, int(x == n-1)))
            if torus or y+1 < m:
                out.append((i, (i+n) % (n*m), 1, 2*int(y == m-1)))
    return out


def index(es, n, x, y, d):
    return next(i for i, (u, _, direction, _) in enumerate(es)
                if u == y*n+x and direction == d)


def boundaries(es, mask):
    vertices = cuts = 0
    for i, (u, v, _, cut) in enumerate(es):
        if mask >> i & 1:
            vertices ^= (1 << u) ^ (1 << v)
            cuts ^= cut
    return vertices, cuts


def cycles(es):
    # Enumerate the nullspace of the incidence matrix over F2.
    pivots = {}
    out = [0]
    for i, (u, v, _, _) in enumerate(es):
        bits, path = (1 << u) ^ (1 << v), 1 << i
        while bits:
            j = bits.bit_length()-1
            if j not in pivots:
                pivots[j] = bits, path
                break
            b, q = pivots[j]
            bits ^= b
            path ^= q
        if not bits:
            out += [g ^ path for g in out]
    return out


def action(es, nsites, sign, weights, wrong=False):
    a = zeros(4*nsites)

    def place(i, j, x):
        a[i][j] += x
        a[j][i] -= x

    for base in range(0, 4*nsites, 4):
        for i, j, x in [(0, 1, 1), (2, 3, 1), (0, 2, 1),
                        (1, 2, 1 if wrong else -1), (0, 3, 1), (1, 3, 1)]:
            place(base+i, base+j, Q(x))
    for (i, j, d, cut), w in zip(es, weights):
        place(4*i+2*d, 4*j+2*d+1, w*signed(parity(cut & ~sign)))
    return a


def check_polygon():
    cases = 0
    for n, m, torus in [(4, 2, False), (4, 3, True)]:
        es = edges(n, m, torus)
        weights = [Q(1+(3*i) % 7, 11) for i in range(len(es))]
        sums = [Q(0)] * (4 if torus else 2)
        for g in cycles(es):
            vertices, h = boundaries(es, g)
            check(vertices == 0, "noncycle")
            val = prod(w for i, w in enumerate(weights) if g >> i & 1)
            for p in range(len(sums)):
                sums[p] += val*signed(int(h == 3) ^ parity(h & p))
        for p, target in enumerate(sums):
            actual = pfaffian(action(es, n*m, p, weights)) * signed(n*m)
            check(actual == target, "Pfaffian graph polynomial")
            cases += 1
    print("PASS exact inhomogeneous graph/Pfaffian identities:", cases)
    mutation("reverse one onsite coupling",
             pfaffian(action(es, n*m, 0, weights, True))*signed(n*m), sums[0])
    mutation("drop torus intersection sign",
             sum(prod(w for i, w in enumerate(weights) if g >> i & 1)
                 for g in cycles(es)), sums[0])


def krylov_sum(p, q):
    # Sum powers 0 through q-1 and return also the q-th power.
    a = identity(len(p))
    b = zeros(len(p))
    for _ in range(q):
        b = plus(b, a)
        a = mul(a, p)
    return a, b


def check_gaussian():
    n, m = 4, 3
    size = n*m
    unit = identity(size)
    eye = identity(2*size)
    es = edges(n, m, False)
    t = Q(1, 3)
    u = (1-t)/(1+t)
    for p in (0, 1):
        a = action(es, size, p, [(t, u)[d] for _, _, d, _ in es])
        h = [4*i+j for j in (0, 1) for i in range(size)]
        v = [i+2 for i in h]

        def block(rows, cols):
            return [[a[i][j] for j in cols] for i in rows]

        cross = block(h, v)
        schur = plus(block(v, v), mul(tr(cross), mul(inverse(block(h, h)), cross)))
        tx, ty = zeros(size), zeros(size)
        for i, j, d, cut in es:
            (tx, ty)[d][i][j] = Q(signed(parity(cut & ~p)))
        horizontal = plus(unit, tx, t)
        small = mul(horizontal, tr(horizontal))
        big = zeros(2*size)
        target = zeros(2*size)
        c1, c2 = (1-u)**2, (1-t)**2
        lap = plus(scale(unit, 2*(c1+c2)), plus(tx, tr(tx)), -c1)
        lap = plus(lap, plus(ty, tr(ty)), -c2)
        for k in (0, 1):
            for i in range(size):
                for j in range(size):
                    row, col = i+k*size, j+k*size
                    big[row][col] = small[i][j]
                    target[row][col] = lap[i][j]
                    if i//n == (0 if k else m-1):
                        target[row][col] -= u**2*small[i][j]
        d = scale(mul(big, mul(schur, schur)), -1)
        check(d == target, "squared Schur operator")
        gauss = scale(inverse(schur), -1)
        # At r=2 the Fejer power is (1-D/D0)^20.
        f, polynomial = krylov_sum(plus(eye, d, -Q(1, 32)), 20)
        high = scale(mul(mul(big, schur), polynomial), Q(1, 32))
        low = mul(gauss, f)
        check(plus(low, high) == gauss, "polynomial split")
        mass = zeros(2*size)
        for i in range(size):
            mass[i][size+i] = Q(1, 71)
            mass[size+i][i] = -Q(1, 71)
        fac = plus(eye, mul(high, mass), -1)
        q = mul(mass, inverse(fac))
        lhs = mul(inverse(plus(eye, mul(low, q), -1)), low)
        rhs = scale(mul(mul(fac, inverse(plus(schur, mass))), f), -1)
        check(lhs == rhs, "terminal covariance")
        check(pfaffian(plus(schur, mass))/pfaffian(schur) ==
              (pfaffian(plus(inverse(high), mass, -1))/pfaffian(inverse(high))) *
              (pfaffian(plus(inverse(low), q, -1))/pfaffian(inverse(low))),
              "Gaussian scalar factorization")
    print("PASS both strip signs: Schur square, q=20 split, mass covariance and scalar")
    wrong = [row[:] for row in target]
    wrong[size-1][size-1] += u**2*small[size-1][size-1]
    mutation("omit upper-wall diagonal correction", wrong, d)
    mutation("omit high covariance factor in mass response",
             scale(mul(inverse(plus(schur, mass)), f), -1), lhs)


def local_column(width, height, cut_sign, y0):
    # Sparse integer column, plus input. At t=1/3 use 36D and 36PA.
    # Divide only implicitly by (36 D0)^20, with D0=32.
    # The returned matrix is PA (1-F_2)/D = C_{<2}.
    base = 36*32

    def put(acc, x, y, v):
        if 0 <= y < height:
            turn, x = divmod(x, width)
            if turn & 1:
                v *= cut_sign
            acc[x, y] = acc.get((x, y), 0)+v

    def lift_current(acc, x, y, coeff, side, center):
        put(acc, x-1, y, coeff*side)
        put(acc, x, y, coeff*center)
        put(acc, x+1, y, coeff*side)

    power = {(0, y0): 1}
    summed = {}
    for _ in range(20):
        # Horner recurrence for sum (base I-36D)^j base^(19-j).
        summed = {k: base*v for k, v in summed.items()}
        nxt = {}
        for (x, y), v in power.items():
            put(summed, x, y, v)
            lift_current(nxt, x, y, v, 9, base-50)
            put(nxt, x, y+1, 16*v)
            put(nxt, x, y-1, 16*v)
            if y == height-1:
                lift_current(nxt, x, y, v, 3, 10)
        power = nxt
    diag, cross = {}, {}
    for (x, y), v in summed.items():
        put(diag, x-1, y, 12*v)
        put(diag, x+1, y, -12*v)
        put(cross, x, y, 32*v)
        lift_current(cross, x, y+1, v, -6, -20)
    # Return in coordinates lifted about x=0; undo seam transport.
    return {(i, x if 2*x < width else x-width, y-y0):
            v*(cut_sign if 2*x >= width else 1)
            for i, a in enumerate((diag, cross)) for (x, y), v in a.items() if v}


def check_locality():
    bulk = local_column(64, 64, 1, 32)
    wall = local_column(64, 64, 1, 63)
    check(max(abs(x)+abs(y) for _, x, y in bulk) == 21, "support of high part")
    check(bulk == local_column(64, 64, -1, 32) == local_column(96, 96, 1, 48),
          "flat transport off wall")
    check(wall == local_column(64, 64, -1, 63) == local_column(96, 96, 1, 95),
          "flat transport at wall")
    print("PASS lifted polynomial covariance: bulk and upper end, both signs, range 21")
    mutation("omit transport across the cut",
             {k: (-v if k[1] < 0 else v) for k, v in bulk.items()}, bulk)
    mutation("truncate a plane column at the wall", {k: v for k, v in bulk.items()
                                                       if k[2] <= 0}, wall)


def bond_bits(es, spins, twist):
    return sum(1 << i for i, (u, v, _, cut) in enumerate(es)
               if ((spins >> u) ^ (spins >> v) ^ parity(cut & twist)) & 1)


def weights(es):
    return [sum(1 << j for j, e in enumerate(es) if e[2] == d)
            for d in (0, 1)]


def factor(bits, directions, denoms):
    return prod(base**((~bits & mask).bit_count())
                for base, mask in zip(denoms, directions))


def local_terms(es, n):
    def edge(x, y, d):
        return 1 << index(es, n, x, y, d)

    return [(edge(n-1, 0, 1) | edge(n-1, 1, 0), 2),
            (edge(n-1, 1, 0) | edge(n-1, 2, 0), -3),
            (edge(n-1, 0, 1) | edge(0, 1, 1), 1)]


def interaction(bits, terms):
    return prod(7 + c*signed(parity(bits & mask)) for mask, c in terms)


def check_interacting_torus():
    n, m = 4, 3
    es = edges(n, m, True)
    dirs = weights(es)
    terms = local_terms(es, n)
    # Spin sums divided by exp(sum K) and multiplied by 7^3.
    # tanh(K) = (1/3,1/2), exp(-2K) = (1/2,1/3).
    raw = []
    for twist in range(4):
        total = 0
        for spins in range(1 << (n*m)):
            bits = bond_bits(es, spins, twist)
            total += factor(bits, dirs, (2, 3))*interaction(bits, terms)
        raw.append(Q(total, 6**(n*m)))
    expected = sum(signed(int(b == 3))*x for b, x in enumerate(raw))/2
    toggles = [(0, 1)]
    union = [(0, 1)]
    for mask, c in terms:
        toggles = [(g, 7*k) for g, k in toggles] + [(g ^ mask, c*k) for g, k in toggles]
        union = [(g, 7*k) for g, k in union] + [(g | mask, c*k) for g, k in union]
    vals = [0, 0]
    dual = 0
    mapping = []
    for i, _, d, _ in es:
        x, y = i % n, i // n
        mapping.append(index(es, n, x if d else (x+1) % n,
                             (y+1) % m if d else y, 1-d))
    for g in cycles(es):
        h = boundaries(es, g)[1]
        sign = signed(int(h == 3))
        for a, table in enumerate((toggles, union)):
            vals[a] += sign * sum(k*factor(g ^ mask, dirs, (3, 2)) for mask, k in table)
        broken = sum(1 << j for i, j in enumerate(mapping) if g >> i & 1)
        dual += sign * factor(broken, dirs, (2, 3))*interaction(broken, terms)
    # F normalization is 2^(nm) / (4*3)^(nm), after integer denominators.
    f_aa, bad = (Q(x, 6**(n*m)) for x in vals)
    d_aa = Q(dual, 6**(n*m))
    check(f_aa == expected == d_aa, "interacting torus AA identity")
    print("PASS AA torus: spin twists = primal toggles = dual contours:", f_aa)
    mutation("use union on overlapping chains", bad, expected)


def moments_add(vec, bits, marks, weight):
    for i, mask in enumerate(marks):
        vec[i] += signed(parity(mask & bits))*weight


def connected(mom):
    m = [Q(x, mom[0]) for x in mom]
    return (m[3]-m[1]*m[2],
            m[7]-m[1]*m[6]-m[2]*m[5]-m[4]*m[3]+2*m[1]*m[2]*m[4])


def check_fixed():
    n, m = 4, 3
    es = edges(n, m+1, False)
    ds = edges(n, m, False)
    directions = weights(es)
    terms = local_terms(es, n)
    marks = [0]
    for x, y, d in [(3, 1, 0), (1, 1, 1), (0, 2, 0)]:
        bit = 1 << index(es, n, x, y, d)
        marks += [q | bit for q in marks]
    direct, aa, pp = ([0]*8 for _ in range(3))
    for state in range(1 << (n*(m-1))):
        bits = bond_bits(es, state << n, 0)
        moments_add(direct, bits, marks, factor(bits, directions, (2, 3))*interaction(bits, terms))
    mapping = [index(es, n, (u % n+1-d) % n, u//n+d, 1-d)
               for u, _, d, _ in ds]
    for g in cycles(ds):
        bits = sum(1 << j for i, j in enumerate(mapping) if g >> i & 1)
        w = factor(bits, directions, (2, 3))*interaction(bits, terms)
        moments_add(aa, bits, marks, w)
        moments_add(pp, bits, marks, w*signed(boundaries(ds, g)[1]))
    check([2*x for x in direct] == [x+y for x, y in zip(aa, pp)], "projected moments")
    exact = connected(direct)
    check(all(exact), "vanishing cumulant test")
    print("PASS fixed ends: 8 unnormalized moments; cumulants of orders 2 and 3")
    print(" ", *exact)
    mutation("discard the P sector", connected(aa), exact)
    mutation("average normalized cumulants instead of partition functions",
             tuple(Q(aa[0]*x+pp[0]*y, aa[0]+pp[0])
                   for x, y in zip(connected(aa), connected(pp))), exact)


def check_ratio():
    # Grid cosines for N=4 lie in Q(sqrt(2)), represented by pairs.
    def times(x, y):
        a, b = x
        c, d = y
        return a*c+2*b*d, a*d+b*c

    def add(x, y):
        return x[0]+y[0], x[1]+y[1]

    def by(x, c):
        return (x[0]*c, x[1]*c)

    n, m = 4, 3
    es = edges(n, m, False)
    ts = (Q(1, 3), Q(2, 5), Q(3, 7))
    for t in ts:
        u = (1-t)/(1+t)
        c1, c2 = (1-u)**2, (1-t)**2
        one = (Q(1), Q(0))
        for p, grid in enumerate(([(0, Q(1, 2)), (0, -Q(1, 2))]*2,
                                  [(1, 0), (0, 0), (-1, 0), (0, 0)])):
            det = one
            for cosine in grid:
                diagonal = add(by(one, 2*c2+2*c1), by(cosine, -2*c1))
                b = by(add(by(one, 1+t*t), by(cosine, 2*t)), 1/(1+t)**2)
                prev, cur = one, diagonal
                for _ in range(1, m):
                    prev, cur = cur, add(times(diagonal, cur), by(prev, -c2*c2))
                det = times(det, add(cur, by(times(b, prev), -c2)))
            pf = pfaffian(action(es, n*m, p, [(t, u)[d] for _, _, d, _ in es]))
            check(det == (pf*pf, 0), "sector determinant")
        check(2*(1-t*t)/(1+t)**2 == 2*u and 4*t/(1+t)**2 == 1-u*u,
              "matching amplitudes")
    print("PASS sector determinants over Q(sqrt(2)) and amplitudes:", len(ts), "anisotropies")


if __name__ == "__main__":
    check_polygon()
    check_gaussian()
    check_locality()
    check_interacting_torus()
    check_fixed()
    check_ratio()
    print("PASS all finite checks; 9 mutations rejected. No asymptotic claims tested.")

