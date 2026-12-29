"""Exact arithmetic checks for PC-13575. No I/O except deterministic stdout."""

from fractions import Fraction as Q
from itertools import product
from math import comb, factorial


class Rejected(Exception):
    pass


def require(condition, reason):
    if not condition:
        raise Rejected(reason)


failures = []


def negative(name, check):
    # Only an explicit mathematical rejection counts. A runtime error is fatal.
    try:
        check()
    except Rejected as err:
        failures.append(name)
        print("REJECT", name, "-", str(err))
    else:
        raise RuntimeError("undetected negative control " + name)


def tr(A):
    return sum(A[i][i] for i in range(len(A)))


def transpose(A):
    return list(map(list, zip(*A)))


def mul(A, B):
    require(len(A[0]) == len(B), "matrix size")
    columns = transpose(B)
    return [[sum(x*y for x, y in zip(row, col)) for col in columns] for row in A]


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def power(A, n):
    B = eye(len(A))
    for _ in range(n):
        B = mul(B, A)
    return B


def norm2(A):
    return sum(a*a for row in A for a in row)


def pd(A):
    # Symmetric elimination without square roots.
    require(A == transpose(A), "nonsymmetric Gram")
    while A:
        require(A[0][0] > 0, "nonpositive Schur pivot")
        A = [[A[i][j] - Q(A[i][0]*A[0][j], A[0][0])
              for j in range(1, len(A))] for i in range(1, len(A))]


def check_constants():
    # The upper endpoint dominates the Taylor tail by a geometric series.
    def exp_bounds(x, n=12):
        partial = sum(x**i / factorial(i) for i in range(n+1))
        return partial, partial + x**(n+1) / factorial(n+1) / (1-x/(n+2))

    lo, hi = exp_bounds(Q(1))
    require(lo**3 > 9 and hi < 3, "exponential tail constants")
    require(exp_bounds(Q(1, 2))[1] + 1 < 3, "lambda bound")
    eta = Q(1, 16)
    require(4*eta/(1-4*eta**2) < Q(1, 2), "chart too large")
    # cosh(x) <= 1/(1-x^2), |sinh(z)| <= |z|/(1-|z|^2).
    x = Q(1, 4)
    require(1/(1-x*x) < 2*(2-1/(1-x*x)), "complex tanh bound")
    require(Q(1, 3)/(1-Q(1, 4)) < 1, "log Taylor tail")
    print("PASS rational analytic bounds and chart collar")


def cell(A, B):
    # A and B are lists of transfer matrices indexed by a transverse symbol.
    return [[sum(a[i][k]*b[j][l] for a, b in zip(A, B))
             for k, l in product(range(2), repeat=2)]
            for i, j in product(range(2), repeat=2)]


def square_torus(A, B, C, D):
    L, R = cell(A, B), cell(C, D)
    return tr(mul(L, transpose(R)))


def two_cuts(bad_sign=False, bad_reflection=False):
    # Exact finite tensor model of the two cuts. Compute S explicitly and
    # independently by doubling and changing transfer direction.
    empty = [[[1, 1], [0, 2]], [[0, 2], [1, 1]], [[2, 0], [1, 2]]]
    hole = [[[2, 0], [2, 3]], [[0, 3], [2, 1]], [[3, 1], [0, 2]]]
    A = [[[hole[p][i][j]-empty[p][i][j] for j in range(2)]
          for i in range(2)] for p in range(3)]
    T = cell(A, A)
    F = norm2(T)
    total = 0
    for bits in product(range(2), repeat=4):
        sign = (-1)**sum(bits)
        if bad_sign and not any(bits):
            sign *= -1
        total += sign*square_torus(*[hole if b else empty for b in bits])
    require(F == total and F > 0, "four-hole inclusion-exclusion")
    for n in range(1, 5):
        S2 = overlap = Z = 0
        for word in product(range(3), repeat=2*n):
            transfer = eye(2)
            for k, symbol in enumerate(word):
                a = A[symbol]
                transfer = mul(transfer, transpose(a) if k % 2 else a)
            amplitude = tr(transfer)
            exterior = 1 + sum(word)
            S2 += amplitude**2
            overlap += amplitude*exterior
            Z += exterior**2
        pair = mul(T, T if bad_reflection else transpose(T))
        require(S2 == tr(power(pair, n)), "orthogonal cut trace mismatch")
        require(overlap**2 <= Z*S2 <= Z*F**n, "two-cut bound")
    return F


def state_map(d, size, scale, b):
    # lambda^D exp(b K) on divided derivatives, columns indexed by r.
    return [[scale**(d+i)*comb(2*d+r-1, r-i)*b**(r-i) if i <= r else Q(0)
             for r in range(size)] for i in range(size)]


def M(d, size, s):
    return state_map(d, size, (1/s-s)/2, (1/s+s)/2)


def scale_identity(sign=-1):
    for d in (1, 2, 5, 9):
        for h in (Q(7, 8), Q(31, 32), Q(5, 6)):
            change = state_map(d, 8, h+1/h, sign)
            require(mul(M(d, 8, h), change) == M(d, 8, h*h),
                    "descendant change of scale")


def B_entry(d, k, r):
    # Coefficient of z^r in the first generating function of (13).
    return 2**d*(-1)**r*sum(comb(k, j)*comb(2*d+k+r-j-1, r-j)
                            for j in range(min(k, r)+1))


def W_entry(d, k, r, s):
    return (1-s*s)**d*sum((-1)**j*comb(k, j)*comb(2*d+k+r-j-1, r-j)
                           * s**(k+r-2*j) for j in range(min(k, r)+1))


def compare_charts(omit_damping=False):
    for d in (1, 2, 4):
        for s in (Q(31, 33), Q(5, 7)):
            B = [[B_entry(d, k, r) for r in range(7)] for k in range(11)]
            direct = mul(B, M(d, 7, s))
            for k in range(11):
                for r in range(7):
                    weight = 1 if omit_damping else s**(d+k)
                    require(direct[k][r]*weight == W_entry(d, k, r, s),
                            "Möbius disk coefficient mismatch")


def truncated_gram(d, E, R, s, omit_metric=False):
    # Common integer denominator for all coefficients of the truncated W.
    size = E-d+1
    p, q = s.numerator, s.denominator
    m = R-d + size-1
    den = (q**(2*d+m))**2
    powers = [p**i*q**(m-i) for i in range(m+1)]
    G = [[0]*size for _ in range(size)]
    for k in range(R-d+1):
        w = [(q*q-p*p)**d*sum((-1)**j*comb(k, j)*comb(2*d+k+r-j-1, r-j)
                               * powers[k+r-2*j] for j in range(min(k, r)+1))
             for r in range(size)]
        metric = 1 if omit_metric else comb(2*d+k-1, k)
        for i, j in product(range(size), repeat=2):
            G[i][j] += metric*w[i]*w[j]
    N = [[den*comb(2*d+i-1, i) if i == j else 0 for j in range(size)]
         for i in range(size)]
    pd([[2*G[i][j]-N[i][j] for j in range(size)] for i in range(size)])
    pd([[5*N[i][j]-4*G[i][j] for j in range(size)] for i in range(size)])


def nbin_cdf(d, H, s):
    # k failures before 2d successes. Complement via <=2d-1 successes.
    if H < d:
        return 0, 1
    a = s.numerator**2
    b = s.denominator**2
    N = H+d
    k = 2*d
    small = sum(comb(N, j)*(b-a)**j*a**(k-1-j) for j in range(k))
    den = b**N
    return den-a**(N-k+1)*small, den


def probability_tests():
    for d, s in ((1, Q(3, 5)), (4, Q(7, 8))):
        for R in (d, d+3, d+12):
            summed = sum(comb(2*d+k-1, k)*W_entry(d, k, 0, s)**2
                         for k in range(R-d+1))
            require(summed == Q(*nbin_cdf(d, R, s)), "CDF identity")
    for d in (1, 4, 9, 16, 25):
        # a=1/(32d), t=2 atanh(a)>2a so this integer R suffices.
        s = Q(32*d-1, 32*d+1)
        R = 16*d*(5*d+3)
        num, den = nbin_cdf(d, R, s)
        require(0 <= num <= den and 8*num > 7*den, "primary tail")
        # Record an exact floor in parts per million. No floating point.
        low, unit = nbin_cdf(d, 8*d*d, s)
        require(2*low < unit, "low window too large")
        print("PASS d=%d R=%d mass>7/8 low-window-ppm=%d" %
              (d, R, 10**6*low//unit))


def residue_test(misaligned=False):
    # Two already weighted rank-one primary residues. Both pass every
    # single-residue eigenvalue check even in the negative control.
    a, b = (Q(3, 5), Q(4, 5)) if misaligned else (Q(9, 41), Q(40, 41))
    X = [[1, a], [0, b]]
    A = mul(X, transpose(X))
    require(a*a+b*b == 1 and b != 0, "single residue or rank")
    # For this symmetric 2x2 matrix, tr=2, det=b^2 and roots 1+-a.
    require(tr(A) == 2 and A[0][0]*A[1][1]-A[1][0]**2 == b*b, "spectrum")
    require(Q(1, 2) <= 1-abs(a) and 1+abs(a) <= Q(5, 4),
            "joint primary spectrum outside frame bounds")


def inverse(A):
    n = len(A)
    B = [[Q(x) for x in a+b] for a, b in zip(A, eye(n))]
    for i in range(n):
        pivot = next((k for k in range(i, n) if B[k][i]), None)
        require(pivot is not None, "rank-deficient probes")
        B[i], B[pivot] = B[pivot], B[i]
        B[i] = [x/B[i][i] for x in B[i]]
        for j in range(n):
            if i != j:
                B[j] = [x-B[j][i]*y for x, y in zip(B[j], B[i])]
    return [row[n:] for row in B]


def transform(T, A):
    # Apply the same change of coordinates on three tensor legs.
    indices = list(product(range(len(T)), repeat=3))
    return [[[sum(A[i][p]*A[j][q]*A[k][r]*T[p][q][r] for p, q, r in indices)
              for k in range(len(A))] for j in range(len(A))] for i in range(len(A))]


def recovery(corrupt=False, lose_rank=False):
    # Finite rational fixture with multiplicity two and nonorthogonal columns.
    X = [[2, 1], [-1, 3], [4, 2], [1, 0]]
    if lose_rank:
        X = [[x, 2*x] for x, _ in X]
    R = mul(X, transpose(X))
    L = mul(inverse(mul(transpose(X), X)), transpose(X))
    require(mul(L, X) == eye(2), "one-leg inverse")
    # A row not in the initial probe list, from its mixed annulus row.
    new = [[3, -4]]
    require(mul(mul(new, transpose(X)), transpose(L)) == new, "mixed row")
    require(mul(mul(L, R), transpose(L)) == eye(2), "Gram whitening")
    T = [[[2, -1], [-1, 5]], [[-1, 5], [5, 6]]]
    amplitudes = transform(T, X)
    if corrupt:
        amplitudes[0][1][2] += 1
    require(transform(amplitudes, L) == T, "three-leg tensor mismatch")


def main():
    print("PC-13575 exact checks")
    check_constants()
    print("PASS two cuts n=1..4 square=%d" % two_cuts())
    scale_identity()
    compare_charts()
    print("PASS change of scale and 462 independent disk entries")
    s = Q(31, 33)
    truncated_gram(1, 4, 368, s)
    truncated_gram(4, 7, 608, s)
    print("PASS full truncated Gram inequalities d=1,4 four columns each")
    probability_tests()
    recovery()
    residue_test()
    print("PASS joint primary spectrum, mixed annulus and three-leg inversion")
    negative("wrong empty-torus sign", lambda: two_cuts(bad_sign=True))
    negative("unreflected transfer", lambda: two_cuts(bad_reflection=True))
    negative("wrong K sign", lambda: scale_identity(1))
    negative("missing radial factor", lambda: compare_charts(True))
    negative("missing descendant metric", lambda: truncated_gram(1, 4, 368, s, True))
    negative("insufficient cutoff", lambda: truncated_gram(1, 4, 3, s))
    negative("misaligned residues", lambda: residue_test(True))
    negative("lost multiplicity", lambda: recovery(lose_rank=True))
    negative("corrupted trilinear coefficient", lambda: recovery(corrupt=True))
    require(len(failures) == 9, "negative control count")
    print("PASS all finite checks with 9 expected rejections")


if __name__ == "__main__":
    main()
