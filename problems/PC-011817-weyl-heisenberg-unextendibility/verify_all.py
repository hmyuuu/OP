#!/usr/bin/env python3
"""Exact checks for PC-11817. Python 3.9+, standard library only.

The finite-field checks are exhaustive for the listed q. The prime-square
checks exercise identities in the general proof, which is independent of code.
"""
import os
for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"

from fractions import Fraction
from itertools import combinations, permutations
from math import comb, isqrt
import sys


def check(ok, message):
    if not ok:
        raise AssertionError(message)


def prime(p):
    return p >= 2 and all(p % i for i in range(2, isqrt(p) + 1))


def vanishes(p, exponents):
    """Does sum(zeta_(p^2)^e) vanish? Use Phi_(p^2) exactly."""
    counts = [0] * (p*p)
    for e in exponents:
        counts[e % (p*p)] += 1
    return all(counts[i] == counts[i % p] for i in range(p*p))


def flat_fourier(p, exponents):
    # Autocorrelations for a length-p sequence of p^2-th roots.
    return all(vanishes(p, [exponents[(j+k) % p] - exponents[j]
                             for j in range(p)]) for k in range(1, p))


def check_grid(p):
    points = [(r, s) for r in range(p) for s in range(p)]
    lines = [[r for r, s in points]] + [
        [(j*r - s) % p for r, s in points] for j in range(p)]
    for labels in lines:
        check(all(labels.count(x) == p for x in range(p)), "line size")
    for i in range(len(points)):
        for j in range(i):
            check(sum(row[i] == row[j] for row in lines) == 1, "line incidence")
    # On each Zak ket the Fourier coefficient is a geometric sum, with
    # surviving phase -rk. Check the exponents, including the wrap.
    for r, s in points:
        for k in range(p*p):
            exps = [(p*s*t - (r+p*t)*k) % (p*p) for t in range(p)]
            if k % p == s:
                check(all(e == (-r*k) % (p*p) for e in exps), "Zak phase")
            else:
                check(len(set(exps)) == p and all(e % p == exps[0] % p for e in exps),
                      "Zak cancellation")
    if p == 2:
        ratios = [e for e in range(4) if flat_fourier(2, [0, e])]
        check(ratios == [1, 3], "length two ratios")
        check(all((a-b-c+d) % 4 != 1 for a in ratios for b in ratios
                  for c in ratios for d in ratios), "order four twist")
    else:
        check(Fraction(1, 2*(p-1)) > Fraction(1, p*(p-1)), "valuation gap")


def check_fourier_reduction(p):
    # Lagrange interpolation on F_p. The coefficient of T^j in
    # 1-(T-s)^(p-1) extracts the contribution of the sample at s.
    lagrange = [[(int(j == 0) - comb(p-1, j)*pow(-s, p-1-j, p)) % p
                 for s in range(p)] for j in range(p)]
    check(2*p - 2*(p-1) > 0, "tail exponent")
    for i in range(p):
        leading = [0]*p
        for ell in range(p):
            if i + 2*ell > 2*(p-1):
                break
            vals = [sum(pow(n, i, p)*comb(n*s, ell) for n in range(p)) % p
                    for s in range(p)]
            for j in range(p):
                exponent = i + 2*ell - j - (p-1)
                if exponent > 0:
                    continue
                coeff = sum(u*v for u, v in zip(lagrange[j], vals)) % p
                if exponent < 0:
                    # When j>ell the coefficient is identically zero.
                    check(coeff == 0 and (j > ell or exponent + 2*(p-1) > 0),
                          "negative power of h")
                else:
                    leading[j] = (leading[j] + coeff) % p
        expected = [0]*p
        j = p-1-i
        factorial = 1
        for k in range(1, j+1):
            factorial = factorial*k % p
        expected[j] = -pow(factorial, -1, p) % p
        check(leading == expected, "Fourier reversal")
    for i in range(p):
        for j in range(p):
            check(not (i+j >= p and (p-1-i)+(p-1-j) >= p),
                  "both reduced products could vanish")


def square_checks():
    primes = [p for p in range(2, 24) if prime(p)]
    for p in primes:
        check_grid(p)
        check_fourier_reduction(p)
    print("PASS prime-square identities: p =", *primes)
    print("  line incidences, Zak phases, Fourier reduction, degree bounds, twist gap")
    # The untwisted p by p grid has flat rows and columns. Inserting
    # the actual global Fourier phase destroys flatness for s != 0.
    p = 5
    grid = [[p*(r*r+s*s) for s in range(p)] for r in range(p)]
    check(all(flat_fourier(p, row) for row in grid), "untwisted row")
    check(all(flat_fourier(p, col) for col in zip(*grid)), "untwisted column")
    flags = [flat_fourier(p, [grid[r][s]-r*s for r in range(p)]) for s in range(p)]
    check(flags == [True, False, False, False, False], "twist control")
    print("EXPECTED FAILURE d=25: untwisted chirps pass 5/5 columns, global twist passes 1/5")


def prime_factors(n):
    primes = []
    i = 2
    while i*i <= n:
        if n % i == 0:
            primes.append(i)
            while n % i == 0:
                n //= i
        i += 1
    if n > 1:
        primes.append(n)
    return primes


class BinaryField:
    """GF(2^m), m = ord_q(2). The full multiplicative cycle certifies the field."""
    def __init__(self, q):
        check(prime(q) and q % 2 == 1, "odd prime q")
        m = next(i for i in range(1, q) if pow(2, i, q) == 1)
        n = (1 << m) - 1
        # Binary polynomial moduli when the degree is less than q-1.
        mod = {7: 0b1011, 17: 0x11d, 31: 0b100101}.get(q, (1 << q)-1)
        check(mod.bit_length() == m+1, "degree of modulus")

        def multiply(x, y):
            z = 0
            while y:
                if y & 1:
                    z ^= x
                x <<= 1
                if x > n:
                    x ^= mod
                y >>= 1
            return z

        def power(x, k):
            z = 1
            while k:
                if k & 1:
                    z = multiply(z, x)
                x = multiply(x, x)
                k >>= 1
            return z

        factors = prime_factors(n)
        g = next(x for x in range(2, n+1)
                 if all(power(x, n//r) != 1 for r in factors))
        log, exp = [-1]*(n+1), []
        x = 1
        for j in range(n):
            check(x != 0 and log[x] == -1, "multiplicative cycle")
            log[x] = j
            exp.append(x)
            x = multiply(x, g)
        check(x == 1 and len(exp) == n, "cycle length")
        self.n, self.log, self.exp = n, log, exp*2
        self.q, self.m = q, m
        self.roots = [exp[j*(n//q)] for j in range(q)]
        self.fourier = [[self.roots[(i*j) % q] for i in range(q)] for j in range(q)]

    def kernel(self, columns, rows):
        # Row echelon form over the certified binary field.
        k = len(columns)
        mat = [[self.fourier[b][a] for a in columns] for b in rows]
        lg, ex, n = self.log, self.exp, self.n
        pivots = []
        for j in range(k):
            r = len(pivots)
            for s in range(r, k):
                if mat[s][j]:
                    break
            else:
                continue
            mat[s], mat[r] = mat[r], mat[s]
            u = mat[r]
            inv = n-lg[u[j]]
            for i in range(j, k):
                if u[i]:
                    u[i] = ex[inv+lg[u[i]]]
            for v in mat[r+1:]:
                if v[j]:
                    t = lg[v[j]]
                    for i in range(j, k):
                        if u[i]:
                            v[i] ^= ex[t+lg[u[i]]]
            pivots.append(j)
        basis = []
        for free in range(k):
            if free in pivots:
                continue
            x = [0]*k
            x[free] = 1
            for j, u in reversed(list(zip(pivots, mat))):
                for i in range(j+1, k):
                    if u[i] and x[i]:
                        x[j] ^= ex[lg[u[i]]+lg[x[i]]]
            basis.append(x)
        return basis

    def transform(self, columns, vector, slope):
        # Sum x_i * root^(j*i+slope*i^2).
        q, step, ex, lg = self.q, self.n//self.q, self.exp, self.log
        out = [0]*q
        for i, x in zip(columns, vector):
            if x:
                a = lg[x]
                for j in range(q):
                    out[j] ^= ex[a + step*((i*j + slope*i*i) % q)]
        return out

    def directions(self, basis):
        check(len(basis) <= 2, "kernel dimension exceeds certificate")
        if not basis:
            return
        yield basis[0]
        if len(basis) == 2:
            # [1:0] above, then [t:1]. A rational linear form on a
            # 2-space can only acquire a new zero on a rational line.
            for t in range(self.n+1):
                yield [y ^ (self.exp[self.log[x]+self.log[t]] if x and t else 0)
                       for x, y in zip(*basis)]


def multiply2(A, B):
    # Exact Gaussian-integer arithmetic via pairs, no floating point.
    def entry(i, j):
        x = y = 0
        for k in range(2):
            a, b = A[i][k]
            c, d = B[k][j]
            x += a*c-b*d
            y += a*d+b*c
        return (x, y)
    return [[entry(i, j) for j in range(2)] for i in range(2)]


def adjoint(A):
    return [[(x, -y) for x, y in row] for row in zip(*A)]


def qubit_checks():
    z, e, neg, i, h = (0, 0), (1, 0), (-1, 0), (0, 1), (-1, 1)
    U = [[[e, z], [z, e]], [[e, e], [e, neg]], [[e, i], [e, (0, -1)]]]
    S, inverse_num = [[e, z], [e, h]], [[h, z], [neg, e]]
    for matrices in (U, [[[(x, -y) for x, y in row] for row in M] for M in U]):
        for t in range(3):
            first = set()
            for s in range(3):
                change = multiply2(matrices[s], adjoint(matrices[t]))
                N = multiply2(inverse_num, multiply2(change, S))
                den = 1 + int(s != 0) + int(t != 0)  # twice the valuation
                def residue(pair):
                    x, y = pair
                    norm = x*x+y*y
                    if not norm:
                        return 0
                    val = (norm & -norm).bit_length()-1
                    check(val >= den, "qubit lattice integrality")
                    return int(val == den)
                M = [[residue(pair) for pair in row] for row in N]
                if s == t:
                    check(M == [[1, 0], [0, 1]], "identity basis")
                else:
                    check(M[0][1] == 1 and (M[0][0]*M[1][1] ^ M[1][0]) == 1,
                          "invertible qubit transition")
                    # Rephase the second output so the first column agrees
                    # in both rows. This leaves the first reduced row alone.
                    phase = next(w for w in (e, neg, i, (0, -1))
                                 if multiply2([[e, z], [z, w]], change)[1][0]
                                 == change[0][0])
                    aligned = multiply2([[e, z], [z, phase]], change)
                    N2 = multiply2(inverse_num, multiply2(aligned, S))
                    R = [[residue(pair) for pair in row] for row in N2]
                    check(R == [M[0], [1, 0]], "aligned transition")
                first.add(tuple(M[0]))
            check(first == {(1, 0), (0, 1), (1, 1)}, "three directions")
    print("PASS qubit lattice: 9 basis changes, conjugates and output rephasings")


def affine_reps(q, k):
    # Every k-set with k>=2 can be scaled and translated to contain 0,1.
    if k == 1:
        return [(0,)]
    seen, reps = set(), []
    for tail in combinations(range(2, q), k-2):
        S = (0, 1) + tail
        if S not in seen:
            reps.append(S)
            for x, y in permutations(S, 2):
                a = pow(y-x, -1, q)
                seen.add(tuple(sorted((a*(z-x)) % q for z in S)))
    check(len(seen) == comb(q-2, k-2), "affine coverage")
    return reps


def frobenius_reps(q, m):
    covered, reps = set(), []
    for r in range(1, q):
        if r not in covered:
            reps.append(r)
            covered.update((r*pow(2, t, q)) % q for t in range(m))
    check(len(covered) == len(reps)*m == q-1, "Frobenius coverage")
    return reps


def support_test(q, a, b, c, loss=2):
    check(max(a, b) >= (q-1)//2, f"small maximum: {q}, {a}, {b}")
    check(a+b > q or c >= q-loss,
          f"third support bound failed at q={q} for weights ({a},{b},{c}), lower bound {q-loss}")


def determinant_plan(row_sets, k):
    # An independent check for missed kernels. For fixed ordered columns
    # A, expand along the final column, sharing smaller row sets.
    current = [tuple(sorted(B)) for B in row_sets]
    levels = []
    for size in range(k, 0, -1):
        index = {}
        layer = []
        for S in current:
            terms = []
            for j, b in enumerate(S):
                T = S[:j] + S[j+1:]
                terms.append((b, index.setdefault(T, len(index))))
            layer.append(terms)
        current = list(index)
        levels.append(layer)
    check(current == [()], "empty determinant")
    return levels[::-1]


def determinant_zeros(field, A, plan):
    # Determinants as bit polynomials in GF(2)[X]/(X^q-1). Addition is
    # XOR, signs disappear, multiplication by a monomial is rotation.
    q = field.q
    mask = (1 << q)-1
    prev = [1]
    for a, layer in zip(A, plan):
        shifts = [(a*b) % q for b in range(q)]
        values = []
        for terms in layer:
            det = 0
            for b, idx in terms:
                v = prev[idx]
                s = shifts[b]
                det ^= ((v << s) & mask) ^ (v >> (q-s))
            values.append(det)
        prev = values
    for det in prev:
        value = 0
        while det:
            bit = det & -det
            value ^= field.roots[bit.bit_length()-1]
            det ^= bit
        yield value == 0


def binary_nullity(field, A, B):
    # Over GF(2), expand each column times 1,theta,...,theta^(m-1).
    # These elements form a basis since theta has degree ord_q(2).
    m, q = field.m, field.q
    pivots = {}
    for a in A:
        for r in range(m):
            z = 0
            for b in B:
                z = (z << m) | field.roots[(a*b+r) % q]
            while z:
                j = z.bit_length()
                if j not in pivots:
                    pivots[j] = z
                    break
                z ^= pivots[j]
    check(len(pivots) % m == 0, "binary rank")
    return len(A) - len(pivots)//m


def check_q(q):
    field = BinaryField(q)
    cosets = frobenius_reps(q, field.m)
    total = one = two = directions = 0
    smallest_max, smallest_third = q+1, q+1
    for k in range(1, (q+1)//2):
        reps = affine_reps(q, k)
        row_sets = [tuple(r*b % q for b in B) for B in reps for r in cosets]
        plan = determinant_plan(row_sets, k)
        for A in reps:
            zeros = list(determinant_zeros(field, A, plan))
            check(len(zeros) == len(row_sets), "determinant count")
            for B, singular in zip(row_sets, zeros):
                total += 1
                basis = field.kernel(A, B)
                check(bool(basis) == singular, "determinant disagrees with elimination")
                if singular:
                    check(binary_nullity(field, A, B) == len(basis), "nullity mismatch")
                one += len(basis) == 1
                two += len(basis) == 2
                for x in field.directions(basis):
                    directions += 1
                    transform = field.transform(A, x, 0)
                    check(all(transform[j] == 0 for j in B), "kernel residual")
                    a, b = sum(map(bool, x)), sum(map(bool, transform))
                    check(0 < a <= k and 0 < b <= q-k, "kernel weights")
                    c = min(sum(map(bool, field.transform(A, x, l))) for l in range(1, q))
                    support_test(q, a, b, c)
                    smallest_max = min(smallest_max, max(a, b))
                    smallest_third = min(smallest_third, c)
    print(f"PASS q={q:2} d={2*q:2} m={field.m:2} blocks={total:6} "
          f"nullity1={one:3} nullity2={two} directions={directions:4} "
          f"min_max={smallest_max if directions else '-'} "
          f"min_third={smallest_third if directions else '-'}")


def support_barrier():
    # At q=31 the first support bound itself breaks down.
    field = BinaryField(31)
    check(field.roots[1] == 2, "expected the polynomial generator")
    A = (0, 3, 5, 10, 12, 16, 21, 22, 24, 25, 27, 29)
    y = field.transform(A, [1]*len(A), 0)
    support = tuple(j for j in range(31) if y[j])
    check(support == (7, 11, 13, 14, 19, 21, 22, 25, 26, 28), "q=31 witness")
    check(max(len(A), len(support)) < 15, "q=31 obstruction")
    print("METHOD LIMIT q=31: weights (12,10) violate the required pair maximum of 15")


def control():
    # Counterexample to strengthening q-2 to q-1 over GF(2^8).
    field = BinaryField(17)
    A = (0, 1, 2, 3, 5, 6, 12, 14)
    B = (0, 3, 6, 12, 13, 2, 5, 8)
    basis = field.kernel(A, B)
    check(len(basis) == 2, "control rank")
    for x in field.directions(basis):
        a = sum(map(bool, x))
        b = sum(map(bool, field.transform(A, x, 0)))
        for l in range(1, 17):
            c = sum(map(bool, field.transform(A, x, l)))
            if a+b <= 17 and c == 15:
                print(f"Control q=17: A={A}, x={tuple(x)}, slope={l}, weights={(a,b,c)}")
                support_test(17, a, b, c)
                support_test(17, a, b, c, loss=1)
    raise RuntimeError("missing control witness")


def main():
    if sys.argv[1:] == ["--fail-control"]:
        control()
    check(len(sys.argv) == 1, "usage: verify_all.py [--fail-control]")
    print("Exact checks for PC-11817 (Python standard library, single thread)")
    square_checks()
    qubit_checks()
    for q in (3, 5, 7, 11, 13, 17, 19):
        check_q(q)
    print("PASS cross-check: polynomial determinants for every block, binary ranks for all singular blocks")
    support_barrier()
    try:
        control()
    except AssertionError as exc:
        if not str(exc).startswith("third support bound failed"):
            raise
        print("EXPECTED FAILURE:", exc)
    else:
        raise AssertionError("false strengthening accepted")
    print("PASS all checks; both negative controls rejected as expected")


if __name__ == "__main__":
    main()
