"""Exact finite checks accompanying the PC-247 argument. Python 3 standard library."""
import os
import sys
from fractions import Fraction as F
from itertools import combinations, permutations, product
from collections import Counter
from math import prod

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"


class CheckFailure(Exception):
    pass


def require(condition, message):
    if not condition:
        raise CheckFailure(message)


def negative(label, function, *args):
    try:
        function(*args)
    except CheckFailure as err:
        print("PASS negative control -", label, "rejected (" + str(err) + ")")
    else:
        raise CheckFailure("negative control survived: " + label)


def zero(n):
    return [[0] * n for _ in range(n)]


def psd(matrix, strict=False):
    """Symmetric Schur elimination with exact zero-pivot checks."""
    a = [list(map(F, row)) for row in matrix]
    n = len(a)
    require(all(len(row) == n for row in a), "square matrix required")
    require(all(a[i][j] == a[j][i] for i in range(n) for j in range(i)),
            "asymmetric matrix")
    for i in range(n):
        p = a[i][i]
        require(p > 0 or (not strict and p == 0), "bad pivot")
        if p == 0:
            require(not any(a[i][i + 1:]), "nonzero row at null pivot")
            continue
        for j in range(i + 1, n):
            if a[j][i]:
                ratio = a[j][i] / p
                for k in range(i + 1, n):
                    a[j][k] -= ratio * a[i][k]


def check_gram(gram, h, count, c, f):
    indices = list(product(range(h), repeat=2))
    diff = zero(h*h)
    for m, (i, j) in enumerate(indices):
        for n, (u, v) in enumerate(indices):
            bound = c * (i == j and u == v) + f * (m == n)
            diff[m][n] = bound - F(gram[m][n], count)
    psd(diff)


def projection(h, signs_on=True):
    # D=2 and L=h, so K has two basis vectors.
    d, k = 2, 2
    m = d*h
    first, eve, bob = zero(m), zero(m*m), zero(h*h)
    total = 0
    signs = (1, -1) if signs_on else (1,)
    for left in combinations(range(m), h):
        row = [int(i not in left) for i in range(m)]
        for s in product(signs, repeat=m):
            total += 1
            nonzero = []
            for i, j in product(range(m), repeat=2):
                entry = s[i] * s[j] * (row[i] == row[j])
                first[i][j] += entry
                if entry:
                    nonzero.append((i*m+j, entry))
            for i, x in nonzero:
                for j, y in nonzero:
                    eve[i][j] += x*y
            # k times the retained kernel, directly from the signed rows.
            vectors = []
            for i, j in product(range(h), repeat=2):
                vec = [0] * (d*d)
                for t in range(k):
                    a, b = i*k+t, j*k+t
                    vec[row[a]*d+row[b]] += s[a]*s[b]
                vectors.append(vec)
            for i, x in enumerate(vectors):
                for j, y in enumerate(vectors):
                    bob[i][j] += sum(a*b for a, b in zip(x, y))
    require(all(first[i][j] == total*(i == j)
                for i, j in product(range(m), repeat=2)), "first moment differs from identity")
    check_gram(eve, m, total, F(1), F(2, d))
    check_gram(bob, h, total*k*k, F(1, d), F(2, k))
    # Exact reversed-pair identities before the two inequalities.
    p = F(h-1, m-1)
    for x, y, u, v in product(range(m), repeat=4):
        expected = int(x == y and u == v)
        if x != y and ((x, y) == (u, v) or (x, y) == (v, u)):
            expected += p
        require(F(eve[m*x+y][m*u+v], total) == expected, "Eve Gram entry")
    for x, y, u, v in product(range(h), repeat=4):
        expected = F(int(x == u and y == v), k)
        expected += p * (x == y and u == v) * (1 - F(int(x == u), k))
        expected += p * F(int(x == v and y == u and x != y), k)
        require(F(bob[h*x+y][h*u+v], total*k*k) == expected, "Bob Gram entry")
    print(f"PASS projection - D=2 L={h}, {total} labeled signed partitions, both Gram identities and PSD bounds")


def parity(x):
    return bin(x).count("1") % 2


def code(rows):
    # M=7, cutoff s=1. Check all conditional means, not just minimum weight.
    classes = {}
    for x in range(128):
        key = tuple(parity(x & row) for row in rows)
        classes.setdefault(key, []).append(x)
    require(len(classes) == 2**len(rows), "linear map not onto")
    low = [0] + [1 << i for i in range(7)]
    for members in classes.values():
        for u, v in combinations(low, 2):
            mean_numerator = sum((-1)**parity((u ^ v) & x) for x in members)
            require(mean_numerator == 0, "low-weight character survives")
    print("PASS distance code - 8 cosets, 28 off-diagonal characters per coset")


def tables():
    n = 5
    supports = []
    laws = []
    for index in range(1, n+1):
        x = F(index, 8*(n+1))
        y = x + F(1, 8)
        p = (y*y - F(1, 64)) / (y*y - x*x)
        require(0 < p < 1, "radius probabilities")
        law = {F(1, 2)+sgn*r: prob/2 for sgn in (-1, 1)
               for r, prob in ((x, p), (y, 1-p))}
        supports.extend(law)
        flags = tuple(sum(prob*(a if i else 1-a)*(a if j else 1-a)
                          for a, prob in law.items()) for i, j in product((0, 1), repeat=2))
        laws.append(flags)
    require(len(set(laws)) == 1 and sum(laws[0]) == 1, "table leakage")
    require(min(abs(a-b) for a, b in combinations(supports, 2)) >= F(1, 8*(n+1)),
            "table separation")
    aa, bb = supports[::4], supports[1::4]
    charge = sum(a/4 + (a*a+b*b)/4 for a, b in zip(aa, bb))
    for order in permutations(bb):
        reward = sum(a*(F(1, 4)+b/2) for a, b in zip(aa, order))
        loss = sum((a-b)**2 / 4 for a, b in zip(aa, order))
        require(charge-reward == loss, "quadratic charge")
    print("PASS tables - 5 disjoint supports, equal pair-flag laws, 120 permutation charge identities")


def repeated_matches():
    # All partial assignments, all flag masks, and the exact sampling law.
    n = 4
    patterns = list(product((0, 1), repeat=n))
    weights = [[prod(3 if x == y else 1 for x, y in zip(mask, r)) for mask in patterns]
               for r in patterns]
    count = 0
    for assignment in product(range(-1, n), repeat=n):
        freqs = Counter(i for i in assignment if i >= 0)
        extra = sum(num-1 for num in freqs.values())
        losses = []
        for mask in patterns:
            reached = {i for i, bit in zip(assignment, mask) if bit and i >= 0}
            losses.append(sum(mask)-len(reached))
        for row in weights:
            loss_num = sum(a*b for a, b in zip(row, losses))
            require(16*loss_num >= extra * 4**n, "primary-pair penalty")
            count += 1
    print(f"PASS repeated matches - {count} assignment and flag cases, exact mask expectations")



def prediction_derivative():
    """Check the mixed row/column sampling identity in (17) on a correlated law."""
    n = 3
    gamma = F(1, 3)
    signs = list(product((-1, 1), repeat=n))
    # Row signs have full support, column signs include a repeated row and a parity.
    weights = list(range(1, 9))
    atoms = []
    for x, weight in zip(signs, weights):
        y = (x[1], -x[1], x[0]*x[2])
        for noise in signs:
            v = tuple(b*z for b, z in zip(y, noise))
            p = F(weight, sum(weights)) * prod((1+gamma*z)/2 for z in noise)
            atoms.append((x, y, v, p))
    require(sum(atom[3] for atom in atoms) == 1, "atom normalization")
    full = (1 << n)-1
    masks = range(full+1)
    groups = {}
    for a, b in product(masks, repeat=2):
        buckets = {}
        for x, y, v, p in atoms:
            key = tuple(x[i] for i in range(n) if a >> i & 1)
            key += tuple(v[j] for j in range(n) if b >> j & 1)
            if key not in buckets:
                buckets[key] = [F(0), [F(0)]*n, [F(0)]*n, zero(n)]
            g = buckets[key]
            g[0] += p
            for i in range(n):
                g[1][i] += p*x[i]
                g[2][i] += p*y[i]
                for j in range(n):
                    g[3][i][j] += p*x[i]*y[j]
        groups[a, b] = list(buckets.values())

    moments, covariances = {}, {}
    for a, b in product(masks, repeat=2):
        # M_c omits each predicted bit from the row mask even if it was read.
        moments[a, b] = sum(u[i]**2/p for i in range(n)
                            for p, u, _, _ in groups[a & ~(1 << i), b])
        total = F(0)
        for p, u, v, uv in groups[a, b]:
            for i, j in product(range(n), repeat=2):
                if a >> i & 1 or b >> j & 1:
                    continue
                cov = uv[i][j]/p-u[i]*v[j]/(p*p)
                total += p*cov**2/(1-(gamma*v[j]/p)**2)
        covariances[a, b] = total
    for s, q in ((F(1, 8), F(1, 4)), (F(1, 3), F(1, 5)), (F(2, 5), F(3, 7))):
        lhs = derivative = F(0)
        for a, b in product(masks, repeat=2):
            i, j = bin(a).count("1"), bin(b).count("1")
            w = s**i*(1-s)**(n-i)*q**j*(1-q)**(n-j)
            lhs += w*covariances[a, b]
            derivative += w*(j/q-(n-j)/(1-q))*moments[a, b]
        rhs = (1-s)*(1-q)*derivative/gamma**2
        require(lhs == rhs and rhs > 0, "mixed sampling derivative")
    print("PASS prediction derivative - 64 atoms, 64 mask pairs, 3 rational density pairs")


def signed_perms(d):
    for perm in permutations(range(d)):
        for signs in product((1, -1), repeat=d):
            yield perm, signs


def outer_add(matrix, vec, weight=1):
    for i, x in vec:
        for j, y in vec:
            matrix[i][j] += weight*x*y


def check_choi(j, d):
    for i, x in product(range(d), repeat=2):
        require(sum(j[i*d+a][x*d+a] for a in range(d)) == (i == x), "trace preservation")
        require(sum(j[a*d+i][a*d+x] for a in range(d)) == (i == x), "unitality")
    require(all(j[i*d+a][k*d+b] == j[a*d+i][b*d+k]
                for i, a, k, b in product(range(d), repeat=4)), "adjoint symmetry")
    psd(j, strict=True)


def embedding():
    # Input P has two dimensions. R is six-dimensional with two unused slots.
    # V is a rational amplitude damping isometry with surviving amplitude 3/5.
    d, a, r, e = 8, 2, 6, 2
    size = d*d
    raw = zero(size)
    formula = zero(size)
    trials = 0
    twirls = list(signed_perms(4))
    for perm, signs in signed_perms(e):
        # Columns below are multiplied by 5, all entries integral.
        def basis(index, coefficient):
            v = [0]*r
            b, z = divmod(index, 2)
            v[b*2+perm[z]] = signs[z]*coefficient
            return v

        def add(x, y):
            return [u+v for u, v in zip(x, y)]

        v = [basis(0, 5), add(basis(2, 3), basis(1, 4))]
        l = [add(basis(2, -4), basis(1, 3)), basis(3, 5),
             [0, 0, 0, 0, 5, 0], [0, 0, 0, 0, 0, 5]]
        basis_cols = v+l
        for i, j in product(range(r), repeat=2):
            require(sum(p*q for p, q in zip(basis_cols[i], basis_cols[j])) == 25*(i == j),
                    "orthogonal completion")
        fwd = [(i*d+a+x, F(v[i][x], 5)) for i in range(a) for x in range(r) if v[i][x]]
        rev = [((z % d)*d+z//d, p) for z, p in fwd]
        outer_add(formula, fwd, F(1, 8))
        outer_add(formula, rev, F(1, 8))
        c = [[int(i == j)-F(sum(col[i]*col[j] for col in v), 25)
              for j in range(r)] for i in range(r)]
        for i, j, x, y in product(range(r), repeat=4):
            formula[(a+i)*d+a+x][(a+j)*d+a+y] += c[j][i]*c[x][y]/(8*(r-a))

        # Independently average every orthogonal conjugation. The Choi vectors
        # use input-first ordering. All entries use denominator 25.
        for mp, sg in twirls:
            vec = []
            for i, j in product(range(r), repeat=2):
                value = sum(sg[t]*l[mp[t]][j]*l[t][i] for t in range(4))
                if value:
                    vec.append(((a+i)*d+a+j, value))
            for eta, nu in product((1, -1), repeat=2):
                entries = vec + [(z, int(p*25)*eta) for z, p in fwd]
                entries += [(z, int(p*25)*nu) for z, p in rev]
                outer_add(raw, entries)
                trials += 1
    actual = [[F(x, trials*625) for x in row] for row in raw]
    require(actual == formula, "mixture does not equal block formula")
    # A separate partial trace of the original V checks the forward block.
    kraus = (((1, 0), (0, F(3, 5))), ((0, F(4, 5)), (0, 0)))
    for i, j, x, y in product(range(a), range(a), range(r), range(r)):
        target = 0
        if x < 4 and y < 4 and x % 2 == y % 2:
            target = F(sum(op[x//2][i]*op[y//2][j] for op in kraus), e)
        require(actual[i*d+a+x][j*d+a+y] == target, "forward twirl")
    omega = F(1, 64)
    mixed = [[(1-omega)*actual[i][j] + omega*F(int(i == j), d)
              for j in range(size)] for i in range(size)]
    check_choi(mixed, d)
    dist2 = sum((mixed[i][j]-F(int(i == j), d))**2
                for i, j in product(range(size), repeat=2))
    require(dist2 <= 3*(F(4*a*a, e)+F(2*a, r)+F(2*a, d)), "Frobenius bound")
    print(f"PASS embedding - {trials} orthogonal conjugations, exact forward/adjoint blocks")
    print(f"PASS mixed Choi - {size} by {size}, positive definite, TP, unital, self-adjoint, kappa={d*dist2}")
    mixed[0][0] += F(1, 1000)
    negative("altered Choi diagonal", check_choi, mixed, d)


def thresholds(gap):
    # Worst rounding error, estimator error, realization error and transfer.
    high_min = -gap/8 - 4
    low_max = -gap + 5
    require(high_min > -gap/2 + 1 and low_max < -gap/2 - 1,
            "no guaranteed separation")


def main():
    if sys.flags.optimize:
        raise SystemExit("Refusing optimized Python. Run without -O or -OO.")
    print("PC-247 | exact finite checks | no numerical entropy evaluation")
    projection(2)
    projection(3)
    negative("unsigned projection", projection, 2, False)
    code((0b1010101, 0b1100110, 0b1111000))
    negative("distance-one row", code, (1, 0b1100110, 0b1111000))
    tables()
    repeated_matches()
    prediction_derivative()
    embedding()
    thresholds(F(128))
    print("PASS gap - strict separation already at G=128, both margins increase with G")
    negative("gap too small", thresholds, F(8))
    print("PASS all finite checks. No verification of the infinite reduction or Lean proof is implied.")


if __name__ == "__main__":
    main()

