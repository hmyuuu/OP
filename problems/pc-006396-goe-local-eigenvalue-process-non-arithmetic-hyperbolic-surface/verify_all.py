"""PC-006396. Deterministic checks of finite steps in proof.md.

Run with python3 -I -B verify_all.py. No data files or numerical libraries.
Analytic assertions, external theorems and unbounded families require the proof.
"""
from fractions import Fraction as Rat
from itertools import combinations, product
from math import comb, gcd, isqrt, prod


class FailedCheck(Exception):
    pass


def require(condition, label):
    if not condition:
        raise FailedCheck(label)


def is_prime(p):
    return p >= 2 and all(p % i for i in range(2, isqrt(p) + 1))


def base(primes, twist):
    W = 84 * 2
    edges = list(combinations(range(4), 2))
    labels = [tuple(i for i, e in enumerate(edges) if v in e) for v in range(4)]
    require(len(set(labels)) == 4 and all(len(t) == 3 for t in labels), "pants labels")
    require(len(primes) == len(edges) and all(u > W and is_prime(u) for u in primes),
            "cuff primes")
    scale = 10 * W * max(primes)
    for i, u in enumerate(primes):
        require(W * Rat(u, scale) <= Rat(1, 10), "short powers")
        for j, v in enumerate(primes):
            if i != j:
                require(all(k * u % v for k in range(1, W + 1)), "cuff separation")
    require((2 * twist) % 1 != 0, "reflection compatibility")
    return W, scale


class Field:
    """Ternary coefficient vectors as integers, constant coefficient first.

    relation encodes z^k. Certify all nonzero elements in a single z-cycle.
    """
    def __init__(self, k, relation):
        self.k = k
        self.q = 3**k
        self.powers = []
        self.logs = {}
        a = 1
        while a and a not in self.logs:
            self.logs[a] = len(self.powers)
            self.powers.append(a)
            carry, rest = divmod(3 * a, self.q)
            a = rest
            for _ in range(carry):
                a = self.add(a, relation)
        require(a == 1 and len(self.powers) == self.q - 1, "primitive polynomial")

    def add(self, a, b):
        c, place = 0, 1
        while a or b:
            c += place * ((a + b) % 3)
            a, b, place = a // 3, b // 3, place * 3
        return c

    def mul(self, a, b):
        if not a or not b:
            return 0
        return self.powers[(self.logs[a] + self.logs[b]) % (self.q - 1)]

    def trace(self, a):
        s = 0
        for _ in range(self.k):
            s = self.add(s, a)
            a = self.mul(a, self.mul(a, a))
        require(s < 3, "prime-field trace")
        return s


def affine(field):
    q, add, mul = field.q, field.add, field.mul
    G = list(product(range(1, q), range(q)))
    H = set(product((1, 2), range(3)))
    one = (1, 0)

    def compose(g, h):
        return mul(g[0], h[0]), add(mul(g[0], h[1]), g[1])

    def inverse(g):
        a = field.powers[-field.logs[g[0]]]
        return a, mul(2, mul(a, g[1]))

    seen, stack = {one}, [one]
    while stack:
        g = stack.pop()
        for s in ((3, 0), (1, 1)):
            h = compose(g, s)
            if h not in seen:
                seen.add(h)
                stack.append(h)
    require(seen == set(G), "monodromy generators")
    normalizer, core = set(), set(H)
    for g in G:
        inv = inverse(g)
        require(compose(g, inv) == compose(inv, g) == one, "affine inverse")
        conj = {compose(compose(g, h), inv) for h in H}
        if conj == H:
            normalizer.add(g)
        core.intersection_update(conj)
    require(normalizer == H and core == {one}, "normalizer and core")

    # Build left cosets explicitly and evaluate the permutation character
    # on *every* group element, independently of the proposed decomposition.
    reps, owner = [], {}
    for g in G:
        if g not in owner:
            for h in H:
                owner[compose(g, h)] = len(reps)
            reps.append(g)
    n = len(reps)
    require(n * len(H) == len(G) and len(owner) == len(G), "coset index")
    L = (q - 1) // 2
    perm, aug = {}, {}
    for g in G:
        perm[g] = sum(owner[compose(g, r)] == i for i, r in enumerate(reps))
        aug[g] = sum(add(mul(g[0], x), g[1]) == x for x in range(q)) - 1
    require(sum(v * v for v in aug.values()) == len(G), "augmentation irreducible")
    m = Rat(sum(perm[g] * aug[g] for g in G), len(G))
    require(m == (q - 3) // 6, "fixed multiplicity")
    require(all(perm[g] == m * aug[g] + L * (g[0] in (1, 2)) for g in G),
            "all permutation character values")
    require(Rat(m * (q - 1), n) == 1 - Rat(3, q), "forced Weyl fraction")
    # Double coset enumeration, including the involution g -> inverse(g).
    todo, rank, fixed = set(G), 0, 0
    while todo:
        g = min(todo)
        dc = {compose(compose(a, g), b) for a in H for b in H}
        require(dc <= todo, "double coset partition")
        todo.difference_update(dc)
        rank += 1
        fixed += inverse(g) in dc
    require(rank == L + m * m and fixed == gcd(2, L) + m and fixed < rank,
            "ordered-pair reversal")
    return n, L, int(m), rank, fixed


def hit_bound(n, L, m, rank, fixed, numerator, lower):
    require((n, L, m, rank, fixed) == (117, 13, 4, 29, 5), "affine dimensions")
    require(numerator == 26 + len({min(j, (-j) % L) for j in range(L)}),
            "conjugate pairing")
    c = Rat(numerator, n)
    s = (1 - c) / 2
    require(0 < s <= Rat(1, 2) and 4 * n * c * c >= 1, "support range")
    require((1 + 2 * n, c, s, c * s) == (235, Rat(11, 39), Rat(14, 39), Rat(154, 1521)),
            "hit bound")
    require(s - s*s == lower and lower - c*s == Rat(196, 1521), "GOE separation")
    return c, s, c*s, lower, lower - c*s


def check_block_counts(seq, k):
    counts = []
    for size in range(1, k + 1):
        blocks = {}
        for i in range(len(seq)):
            key = tuple(seq[(i + t) % len(seq)] for t in range(size))
            blocks[key] = blocks.get(key, 0) + 1
        require(all(blocks.get(w, 0) == 3**(k-size) - int(not any(w))
                    for w in product(range(3), repeat=size)), "trace blocks")
        counts.append(blocks.get((0,)*size, 0))
    return counts


def block_form(seq, size, weight=3):
    """Exact LDL test of 2 l^2 times (14) minus the off-Z_l norm.

    A cycle is tridiagonal with a wrap edge. Eliminate nodes in order,
    retaining one final diagonal and one wrap coupling (Schur complements).
    """
    n = len(seq)
    b = 2 * size**2
    diagonal = [b * (2 + weight * int(bool(x))) -
                int(any(seq[(i + j) % n] for j in range(size)))
                for i, x in enumerate(seq)]
    pivot, last, wrap = Rat(diagonal[0]), Rat(diagonal[-1]), Rat(-b)
    for i in range(n - 2):
        require(pivot > 0, "block form positivity")
        last -= wrap**2 / pivot
        wrap = b * wrap / pivot
        pivot = diagonal[i+1] - Rat(b*b) / pivot
    wrap -= b
    require(pivot > 0 and pivot*last - wrap**2 > 0, "block form positivity")


def trace_sequence(field):
    return tuple(field.trace(x) for x in field.powers)


def find_field(k):
    for relation in range(1, 3**k):
        if relation % 3:
            try:
                return Field(k, relation)
            except FailedCheck as err:
                if str(err) != "primitive polynomial":
                    raise
    raise FailedCheck("no primitive polynomial")


def matrix(d, entry):
    return tuple(tuple(entry(i, j) for j in range(d)) for i in range(d))


def multiply(A, B, p):
    cols = tuple(zip(*B))
    return tuple(tuple(sum(a*b for a, b in zip(row, col)) % p
                       for col in cols) for row in A)


def scale(A, s, p):
    return tuple(tuple((v*s) % p for v in row) for row in A)


def determinant(A, p):
    rows = [list(row) for row in A]
    delta, n = 1, len(A)
    for j in range(n):
        h = next((i for i in range(j, n) if rows[i][j] % p), None)
        if h is None:
            return 0
        if h != j:
            rows[h], rows[j] = rows[j], rows[h]
            delta = -delta
        delta = delta * rows[j][j] % p
        inv = pow(rows[j][j], -1, p)
        for i in range(j + 1, n):
            factor = rows[i][j]*inv % p
            if factor:
                for k in range(j, n):
                    rows[i][k] = (rows[i][k] - factor * rows[j][k]) % p
    return delta


def projective(A, p):
    v = next(x for row in A for x in row if x)
    return scale(A, pow(v, -1, p), p)


def adjoint(d, p, shear=1, drop_fourier=False):
    require(is_prime(d) and d >= 5 and is_prime(p) and (p-1) % (d*d) == 0,
            "prime progression")
    w = next(i for i in range(2, p) if pow(i, d, p) == 1)

    def word(a, b):
        return matrix(d, lambda i, j: pow(w, b*j, p) if i == (j+a) % d else 0)

    X, Z = word(1, 0), word(0, 1)
    F = matrix(d, lambda i, j: pow(w, i*j, p))
    Q = matrix(d, lambda i, j: pow(w, shear*j*(j-1)//2, p) if i == j else 0)
    detF = determinant(F, p)
    require(all(determinant(A, p) == 1 for A in (X, Z, Q)), "unit determinants")
    require(any(pow(i, d, p)*detF % p == 1 for i in range(1, p)), "Fourier lift")
    require(multiply(F, F, p) == matrix(d, lambda i, j: d if (i+j) % d == 0 else 0),
            "Fourier square")

    def rotate(a, b):
        return -b % d, a

    def add_first(a, b):
        return a, (b+a) % d

    distinct = set()
    for a, b in product(range(d), repeat=2):
        W = word(a, b)
        x, z = pow(w, (-b) % d, p), pow(w, a, p)
        distinct.add((x, z))
        require(multiply(X, W, p) == scale(multiply(W, X, p), x, p)
                and multiply(Z, W, p) == scale(multiply(W, Z, p), z, p),
                "adjoint joint lines")
        require(sum(W[i][i] for i in range(d)) % p == d * int(a == b == 0),
                "trace-zero lines")
        for A, action in ((F, rotate), (Q, add_first)):
            require(projective(multiply(A, W, p), p)
                    == projective(multiply(word(*action(a, b)), A, p), p),
                    "projective action")
    require(len(distinct) == d*d, "distinct weights")
    moves = (add_first,) if drop_fourier else (rotate, add_first)
    seen, stack = {(1, 0)}, [(1, 0)]
    while stack:
        pair = stack.pop()
        for move in moves:
            y = move(*pair)
            if y not in seen:
                seen.add(y)
                stack.append(y)
    require(len(seen) == d*d - 1 and (0, 0) not in seen, "transitive orbit")
    return len(seen)


def polynomial_image(d, p, degree_shift=0):
    # A concrete tangent basis of nilpotents. For i<d-1 supplement all
    # off-diagonal units by conjugating E_{i,last} with I + E_{last,i}.
    I = matrix(d, lambda r, s: int(r == s))

    def unit(i, j):
        return matrix(d, lambda r, s: int((r, s) == (i, j)))

    basis = [unit(i, j) for i, j in product(range(d), repeat=2) if i != j]
    for i in range(d - 1):
        S = unit(d-1, i)
        A = matrix(d, lambda r, s: I[r][s] + S[r][s])
        B = matrix(d, lambda r, s: I[r][s] - S[r][s])
        basis.append(multiply(multiply(A, unit(i, d-1), p), B, p))
    zero = matrix(d, lambda r, s: 0)
    require(all(multiply(N, N, p) == zero for N in basis), "nilpotent directions")
    rows = [sum(N, ())[:-1] for N in basis]
    require(determinant(rows, p) != 0, "differential rank")
    D = d*d - 1
    b = D * (d-1)
    s = (p-1)//b + degree_shift
    require(b*s < p <= b*(s+1), "polynomial degree cutoff")
    bound = comb(D+s, D)
    require(bound * (2*b)**D * prod(range(1, D+1)) >= p**D, "monomial count")
    return s, bound


def flag_count(d, p):
    # An orbit with no stabilizer amounts to a d-subset of Z/(p-1)
    # with sum 0 mod d and no nonzero period, up to translation.
    # With d prime the periodic subsets are the cosets of the order-d
    # subgroup. Here d^2 divides p-1, so they all satisfy the sum test.
    M = p - 1
    dp = [[0]*d for _ in range(d+1)]
    dp[0][0] = 1
    for j in range(M):
        for r in range(min(d, j+1), 0, -1):
            for a in range(d):
                dp[r][(a+j) % d] += dp[r-1][a]
    require(sum(dp[d]) == comb(M, d), "subset recurrence")
    free, rem = divmod(dp[d][0] - M//d, M)
    require(free > 0 and rem == 0, "free torus orbits")
    order = p**(d*(d-1)//2) * prod(p**i - 1 for i in range(2, d+1)) // d
    triangular = p**(d*(d-1)//2) * M**(d-1) // d
    degree = prod(sum(p**i for i in range(j)) for j in range(2, d+1))
    require(degree * triangular == order and free * degree**2 <= order, "flag degrees")
    D = d*d-1
    require(Rat(D - d + 1, 2*D) == Rat(d, 2*(d+1)), "exponent")
    return free


CUFFS = (173, 179, 181, 191, 193, 197)


def main():
    print("PC-006396 | Partial Result | exact finite checks")
    W, scale_factor = base(CUFFS, Rat(1, 3))
    print(f"PASS base genus=3 index_bound={W} denominator={scale_factor}")
    field = Field(3, 5)  # z^3 = z + 2, hence z^3-z+1 = 0
    facts = affine(field)
    print("PASS affine q=27 n=%d lines=%d copies=%d orbitals=%d reversible=%d" % facts)
    lower = Rat(350, 1521)
    c, s, upper, sine, gap = hit_bound(*facts, 33, lower)
    print(f"PASS genus=235 c={c} length={s} upper={upper} GOE_lower={sine} gap={gap}")
    for k in (3, 4, 5, 6):
        f = field if k == 3 else find_field(k)
        seq = trace_sequence(f)
        counts = check_block_counts(seq, k)
        for size in range(1, k+1):
            block_form(seq, size)
        print(f"PASS q={f.q} zero_block_counts={counts} positive_forms={k}")
    for d, p in ((5, 101), (5, 601), (7, 1667), (11, 1453)):
        orbit = adjoint(d, p)
        cutoff, bound = polynomial_image(d, p)
        free = flag_count(d, p)
        print(f"PASS d={d} p={p} orbit={orbit} degree_cutoff={cutoff} "
              f"monomials={bound} free_flag_orbits={free}")
    # Run the same validators on corrupted data. A mutation must be
    # rejected for its designated reason. Any unrelated exception escapes.
    t = trace_sequence(field)
    controls = [
        ("duplicated cuff", "cuff separation",
         lambda: base(CUFFS[:-1]+(173,), Rat(1, 3))),
        ("half twist", "reflection compatibility",
         lambda: base(CUFFS, Rat(1, 2))),
        ("nonprimitive field generator", "primitive polynomial",
         lambda: Field(3, 4)),
        ("change forced multiplicity", "affine dimensions",
         lambda: hit_bound(117, 13, 3, 29, 5, 33, lower)),
        ("count conjugates twice", "conjugate pairing",
         lambda: hit_bound(*facts, 39, lower)),
        ("overstate target bound", "GOE separation",
         lambda: hit_bound(*facts, 33, lower + Rat(1, 1521))),
        ("alter one trace", "trace blocks",
         lambda: check_block_counts(((t[0]+1) % 3,) + t[1:], 3)),
        ("delete pin potential", "block form positivity",
         lambda: block_form(t, 3, weight=0)),
        ("reverse the shear", "projective action",
         lambda: adjoint(5, 101, shear=-1)),
        ("remove Fourier move", "transitive orbit",
         lambda: adjoint(5, 101, drop_fourier=True)),
        ("excess polynomial degree", "polynomial degree cutoff",
         lambda: polynomial_image(5, 101, 1)),
    ]
    for name, expected, mutate in controls:
        try:
            mutate()
        except FailedCheck as exc:
            if str(exc) != expected:
                raise
            print(f"REJECT {name} [{expected}]")
        else:
            raise FailedCheck("mutation accepted: " + name)
    print(f"PASS all finite checks and {len(controls)} required rejections")
    print("Scope: no verification of infinite-family proofs or analytic inputs.")
    print("Open: existence of a fixed admissible surface with the Sine_1 limit.")


if __name__ == "__main__":
    main()

