"""Exact finite checks accompanying the partial result for PC-14871.

No external input or packages. All nonintegral arithmetic uses Fraction.
This checks algebraic steps, not a random matrix limit.
"""
from fractions import Fraction as Q
from itertools import permutations
from math import factorial, prod


class FailedCheck(Exception):
    pass


def check(condition, reason):
    if not condition:
        raise FailedCheck(reason)


def zeros(n, m):
    return [[Q(0)] * m for _ in range(n)]


def transpose(matrix):
    return [list(col) for col in zip(*matrix)]


def dot(u, v):
    return sum((x * y for x, y in zip(u, v) if x and y), Q(0))


def apply(matrix, v):
    return [dot(row, v) for row in matrix]


def multiply(a, b):
    cols = transpose(b)
    return [[dot(row, col) for col in cols] for row in a]


def shifted(s, q):
    return [[Q(i == j) - q * x for j, x in enumerate(row)]
            for i, row in enumerate(s)]


def solve(a, v):
    rows = [row[:] + [x] for row, x in zip(a, v)]
    n = len(rows)
    for i in range(n):
        check(rows[i][i] != 0, "zero pivot in test system")
        pivot = rows[i][i]
        rows[i] = [x / pivot for x in rows[i]]
        for j in range(n):
            if i != j and rows[j][i]:
                c = rows[j][i]
                rows[j] = [x - c * y for x, y in zip(rows[j], rows[i])]
    return [row[-1] for row in rows]


def positive_definite(m):
    # Exact successive Schur complements, with symmetry checked separately.
    check(transpose(m) == m, "form is not symmetric")
    a = [row[:] for row in m]
    for i in range(len(a)):
        check(a[i][i] > 0, "nonpositive Schur pivot")
        for j in range(i + 1, len(a)):
            if a[j][i]:
                factor = a[j][i] / a[i][i]
                for k in range(i + 1, len(a)):
                    a[j][k] -= factor * a[i][k]


def dist(i, j, n):
    return min(abs(i - j), n - abs(i - j))


W, N, n = 4, 53, 20
M = 2 * n


def original():
    s = zeros(N, N)
    for i in range(N):
        for j in range(i):
            if dist(i, j, N) <= W:
                s[i][j] = s[j][i] = Q(36 + ((7*i + 3*j) % 5), 360)
    for i in range(N):
        s[i][i] = 1 - sum(s[i])
    check(all(sum(row) == 1 for row in s), "original row sums")
    check(all(Q(1, 12) <= s[i][j] <= Q(1, 4)
              for i in range(N) for j in range(N) if dist(i, j, N) <= W),
          "original core bounds")
    return s


def closure(bad=False):
    h = original()
    k = zeros(M, M)
    for i in range(n):
        for j in range(n):
            k[i][j] = k[M-1-i][M-1-j] = h[i][j]
    for side in (range(W), range(n-W, n)):
        d = {i: 1 - sum(k[i]) for i in side}
        total = sum(d.values()) + int(bad)
        for i in side:
            for j in side:
                k[i][M-1-j] = k[M-1-j][i] = d[i]*d[j]/total
    check(k == transpose(k), "seam symmetry")
    check(all(sum(row) == 1 for row in k), "seam normalization")
    check(all(k[i][:n] == h[i][:n] for i in range(n)), "interior altered")
    for i in range(M):
        for j in range(M):
            r = dist(i, j, M)
            check(0 <= k[i][j] <= Q(1, 2), "seam upper bound")
            check(r > 3 or k[i][j] >= Q(1, 100), "seam core")
            check(r <= 2*W or k[i][j] == 0, "seam range")
    return h, k


def factorization(s, bad=False):
    # Blocks of two. Coordinate slots 2j and 2j+1 represent p_j and
    # residual amplitude z_j in (z_j,-z_j). sqrt(W)=2.
    blocks = M // 2
    b = zeros(M, M)
    for j in range(blocks):
        for i in (0, 1):
            b[2*j][2*j+i] = Q(-1)
            b[2*j][(2*j+2+i) % M] = Q(1)
            b[2*j+1][2*j+i] = Q((-1)**i, 2)
    t = zeros(M, M)
    for i in range(M):
        for l in range(i + 1, M):
            if not s[i][l]:
                continue
            u, v = i // 2, l // 2
            z = [Q(0)] * M
            z[2*u+1] -= (-1)**i
            z[2*v+1] += (-1)**l
            step = (v - u) % blocks
            if step > blocks // 2:
                step -= blocks
            for edge in range(min(u, u+step), max(u, u+step)):
                z[2*(edge % blocks)] = Q(1 if step > 0 or bad else -1, 2)
            active = [j for j, x in enumerate(z) if x]
            for j in active:
                for k in active:
                    t[j][k] += s[i][l] * z[j] * z[k]
    lap = shifted(s, Q(1))
    check(multiply(transpose(b), multiply(t, b)) == lap, "block path factorization")
    # Coercivity even on the extra, constant-increment direction.
    for sign, bound in [(1, Q(1, 1000)), (-1, Q(100))]:
        a = [[sign * (x - (bound * (1 + i % 2) if i == j else 0))
              for j, x in enumerate(row)] for i, row in enumerate(t)]
        positive_definite(a)
    positive_definite(shifted(s, Q(-1)))
    return b, t


def kernel(s, b, t, bad=False):
    for q in [Q(37, 38), Q(-5, 6)]:
        for x in (0, n//2, n-1):
            src = [row[x] for row in s]
            u = solve(shifted(s, q), [q*y for y in src])
            alpha = 1/q - 1
            check(sum(u) == 1/alpha, "resolvent constant mode")
            f = [y-alpha*z for y, z in zip(src, u)]
            check(apply(shifted(s, Q(1)), u) == f, "resolvent forcing")
            flux = apply(t, apply(b, u))
            for j in range(M//2):
                a = 2*j
                expected = (-2 if bad else 2) * (flux[a-2] - flux[a])
                check(expected == f[a]+f[a+1], "flux divergence")
                check(flux[a+1] == f[a]-f[a+1], "residual projection")


def restriction(h, k, bad=False):
    # Identity with actual inverses of matrices at a real point outside
    # the spectra. The polynomial identity is independent of the point.
    z = Q(5, 3)
    def embed(a):
        return a[:n] + [Q(0)]*(M-n)
    def hz(a):
        return [[v - z*(i == j) for j, v in enumerate(row)]
                for i, row in enumerate(a)]
    for r in [0, n-1, n, N-1]:
        src = [Q(int(r == i)) for i in range(N)]
        gh = solve(hz(h), src)
        kp = apply(k, embed(gh))
        ph = embed(apply(h, gh))
        diff = [x-y for x, y in zip(kp, ph)]
        check(not any(diff[W:n-W] + diff[n+W:M-W]), "strip support")
        rhs = [x + (-y if bad else y) for x, y in zip(embed(src), diff)]
        check(solve(hz(k), rhs) == embed(gh), "restricted resolvent sign")


def diagonal_identity(bad=False):
    # Exact integration in (11), including nonsymmetric atoms. For f(x)=x^j
    # the two t integrals are 1/(j-1) and 1/(j*(j-1)).
    for law in [[(-2, Q(1,3)), (1, Q(2,3))],
                [(Q(-1,3), Q(3,5)), (0, Q(1,10)), (Q(2,3), Q(3,10))]]:
        def moment(j):
            return sum(p*x**j for x, p in law)
        v = moment(2)
        check(moment(1) == 0 and v > 0 and moment(3) != 0, "test law")
        for j in range(15):
            lhs = j * moment(j-1) if j else Q(0)
            rhs = moment(j+1)/v
            if j >= 2:
                i0 = Q(1, j-1)
                i1 = i0 if bad else Q(1, j*(j-1))
                rhs += j*(j-1)*(i0*moment(j-1) - i1*moment(j+1)/v)
            check(lhs == rhs, "diagonal integral remainder")


def partitions(k):
    if not k:
        yield ()
        return
    for part in partitions(k-1):
        yield part + ((k-1,),)
        for j in range(len(part)):
            yield part[:j] + (part[j]+(k-1,),) + part[j+1:]


def distinct(bad=False):
    # Equal values in different slots are retained as distinct labels.
    levels = [-2, -2, 0, 1, 3, 4]
    for k in range(1, 7):
        vals = [[(x-j)**2+1 for x in levels] for j in range(k)]
        direct = sum(prod(vals[j][i] for j, i in enumerate(ids))
                     for ids in permutations(range(len(levels)), k))
        formula = 0
        for part in partitions(k):
            term = 1
            for block in part:
                mu = (-1)**(len(block)-1)*(1 if bad else factorial(len(block)-1))
                term *= mu*sum(prod(vals[j][i] for j in block)
                               for i in range(len(levels)))
            formula += term
        check(direct == formula, "distinct-index partition coefficients")


def partitions_of_int(total, lower=1):
    if total == 0:
        yield ()
    for j in range(lower, total+1):
        for rest in partitions_of_int(total-j, j):
            yield (j,) + rest


def counts(bad=False):
    # Additivity proves the exponent test for all multiplicities:
    # r=2 has slack and adding one position increases that slack by 3/4.
    check(1-2 <= -Q(2,4) and 1-Q(1,4) > 0, "repeat induction")
    for p in range(17):
        for parts in partitions_of_int(p):
            singles = parts.count(1)
            m = len(parts) - singles
            for a in range(singles+1):
                b = singles-a
                raw = -p+b+m+Q(3*a, 4)-Q(b, 4)
                if bad:
                    raw += Q(a, 2)
                factored = -Q(a+b, 4) + sum(1-r for r in parts if r >= 2)
                check(raw == factored and raw <= -Q(p,4), "singleton cancellation")
                check(2*b+p-singles <= 2*p, "derivative count")


def lagrange(bad=False):
    for p in [1, 2, 3, 7, 16, 33]:
        nodes = list(range(1, p+1))
        weights = [prod((Q(-j, i-j) for j in nodes if j != i), start=Q(1))
                   for i in nodes]
        if bad and p > 1:
            weights[-1] = abs(weights[-1])
        for r in range(p):
            check(sum(w*i**r for w, i in zip(weights, nodes)) == int(r == 0),
                  "signed kernel moments")


def scales(bad=False):
    # Short ring exponent m=1-d/4. Both margins divide by d to
    # affine expressions, positive at the endpoints d=0 and d=1/2.
    for d in [Q(0), Q(1,2)]:
        m = 1 - d/4
        zeta = d/16
        delta0 = d/32
        check(1-m*(1+zeta) == d*(Q(3,16)+d/64), "bandwidth margin")
        check((-1+d)+m*(1-delta0) == d*(Q(23,32)+d/128), "spectral margin")
        check(m - (1-d/2) == d/4, "spatial separation")
    for denom in [8, 16, 64, 1024, 65536]:
        gamma = Q(1,4)-Q(1,denom)
        theta = Q(1,4)-Q(1,2*denom)
        if bad:
            gamma = Q(1,4)
        target = 6
        p = (target+2)*2*denom
        check(-p*(Q(1,4)-gamma)+gamma < -target-1, "small-scale Taylor margin")
        check(-p*(Q(1,4)-theta) < -target-1, "large-scale Taylor margin")
        j = 16
        check(theta/2 > theta/3 and 1-theta-j*theta/2 < -theta/2,
              "almost analytic cutoff")
        check(Q(1,16)-theta/4 == Q(1,8*denom), "matrix element exponent")
        check(Q(1,8)-theta/2 == Q(1,4*denom), "intensity exponent")
        check(theta-1 < -theta/2, "bulk density variation")


def main():
    print("PC-14871 | exact finite checks")
    h, k = closure()
    print("PASS  reflected stochastic closure on a rough band")
    b, t = factorization(k)
    print("PASS  full block form, coercivity and negative spectral gap")
    kernel(k, b, t)
    print("PASS  Green kernel, mean, block flux and projection")
    restriction(h, k)
    print("PASS  restricted resolvent identity and seam support")
    for f, name in [
        (diagonal_identity, "diagonal integration on two skew atomic laws"),
        (distinct, "factorial traces with repeated eigenvalues"),
        (counts, "all multiplicity patterns through order 16"),
        (lagrange, "signed dilation moments through order 32"),
        (scales, "short-ring margins, smoothing and rate")]:
        f()
        print("PASS  " + name)
    controls = [
        ("seam normalization", lambda: closure(True)),
        ("block path factorization", lambda: factorization(k, True)),
        ("flux divergence", lambda: kernel(k, b, t, True)),
        ("restricted resolvent sign", lambda: restriction(h, k, True)),
        ("diagonal integral remainder", lambda: diagonal_identity(True)),
        ("distinct-index partition coefficients", lambda: distinct(True)),
        ("singleton cancellation", lambda: counts(True)),
        ("signed kernel moments", lambda: lagrange(True)),
        ("small-scale Taylor margin", lambda: scales(True))]
    for reason, f in controls:
        try:
            f()
        except FailedCheck as exc:
            if str(exc) != reason:
                raise
            print("REJECTED  corrupted " + reason)
        else:
            raise FailedCheck("negative control survived: " + reason)
    print("9 groups passed | 9 negative controls rejected")
    print("Scope: finite algebra only. Analytic and probabilistic arguments require review.")


if __name__ == "__main__":
    main()
