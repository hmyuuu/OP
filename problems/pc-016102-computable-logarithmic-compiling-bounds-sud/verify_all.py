#!/usr/bin/env python3
"""PC-16102. Exact arithmetic for the finite certificates in proof.md.
No files, network, external packages, numeric approximations or worker threads.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb, isqrt


class InvalidCertificate(Exception):
    pass


def require(condition, reason):
    if not condition:
        raise InvalidCertificate(reason)


# p, real-coordinate sum, final low odd degree, strict raw tail bound,
# maximum arbitrary extras, strict upper ceilings for raw HS^2 at k=3,5,...
ROWS = (
    (29, 102, 7, Q(94, 5), 0, (5, 41, 213)),
    (61, 278, 7, Q(67, 2), 1, (127, 86, 297)),
    (157, 1082, 23, Q(661, 10), 10,
     (405, 274, 790, 733, 908, 1169, 2621, 2921, 3680, 4146, 1871)),
)
B = Q(13, 20)


def prime(p):
    return p > 1 and all(p % a for a in range(2, isqrt(p) + 1))


def shell(p):
    require(prime(p) and p % 4 == 1, "LPS prime hypothesis")
    r = isqrt(p)
    even = range(-2 * (r // 2), r + 1, 2)
    return tuple((a, b, c, d) for a in range(1, r + 1, 2)
                 for b, c, d in product(even, repeat=3)
                 if a*a + b*b + c*c + d*d == p)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def inspect(p, points, total):
    require(len(points) == p + 1 and len(set(points)) == p + 1,
            "shell cardinality")
    require(all(dot(v, v) == p and v[0] > 0 and v[0] % 2 == 1 and
                all(x % 2 == 0 for x in v[1:]) for v in points),
            "positive-real lift and parity")
    require(tuple(map(sum, zip(*points))) == (total, 0, 0, 0),
            "defining block")
    require(set(points) == {(a, -b, -c, -d) for a, b, c, d in points},
            "inverse closure")


def hilbert_schmidt(p, points, last):
    # C_k(t) = p^k U_k(t/p) evaluated at t = real part of x* y
    # for the unnormalized integral quaternions. Include ordered pairs.
    hist = Counter(dot(x, y) for x in points for y in points)
    require(hist[p] == len(points) and hist[-p] == 0, "diagonal counts")
    numerators = [0] * (last + 1)
    for t, count in hist.items():
        prev, current = 0, 1
        for k in range(last + 1):
            numerators[k] += count * current
            prev, current = current, 2*t*current - p*p*prev
    return tuple(Q(a, p**k) for k, a in enumerate(numerators))


def gaussian_product(x, y):
    a, b = x
    c, d = y
    return a*c - b*d, a*d + b*c


def matrix_crosscheck(p, points, last, hs):
    # Independently form the symmetric powers in a monomial basis.
    # Columns are the expansions of (zX - conjugate(w)Y)^(k-j)
    # times (wX + conjugate(z)Y)^j. Conjugate pairs cancel imaginary
    # parts in the sum. The basis need not be orthonormal for tr(S^2).
    degrees = range(1, last+1, 2)
    matrices = {k: [[0]*(k+1) for _ in range(k+1)] for k in degrees}
    for a, b, c, d in points:
        columns = [[(1, 0)]]
        for k in range(1, last+1):
            new = []
            for j in range(k+1):
                if j == 0:
                    col, x, y = columns[0], (a, b), (-c, d)
                else:
                    col, x, y = columns[j-1], (c, d), (a, -b)
                poly = []
                carry = (0, 0)
                for coeff in col:
                    re, im = gaussian_product(x, coeff)
                    poly.append((re + carry[0], im + carry[1]))
                    carry = gaussian_product(y, coeff)
                poly.append(carry)
                new.append(poly)
                if k % 2:
                    for i, (real, _) in enumerate(poly):
                        matrices[k][i][j] += real
            columns = new
    for k, matrix in matrices.items():
        square_trace = sum(matrix[i][j]*matrix[j][i]
                           for i in range(k+1) for j in range(k+1))
        require(Q(square_trace, p**k) == hs[k], "symmetric-power trace")


def low_test(hs, last, caps, z):
    require(last >= 3 and last % 2 == 1 and len(hs) > last and
            len(caps) == (last - 1)//2, "coverage of low odd degrees")
    for k, cap in zip(range(3, last + 1, 2), caps):
        require(0 <= hs[k] < cap < z*z, "low odd Hilbert-Schmidt bound")


def tail_test(p, last, z):
    n = p + 1
    dim = last + 3
    require(z > 0 and 4*p < z*z, "even sector")
    # Raw squared tail bound = n^2/(2D) + 2*n*(1-1/(2D))*sqrt(p).
    rhs = 2*dim*z*z - n*n
    require(rhs > 0 and rhs*rhs > 4*p*n*n*(2*dim - 1)**2,
            "infinite odd tail")


def dominance(p, total, z, extras):
    require(total > 0 and extras >= 0 and z > 0 and
            total*total > p*(z + 2*extras)**2, "strict sector separation")


def norm_test(p, total, extras, bound):
    # (1 + total/sqrt(p) + j) / (p+2+j), for every permitted j.
    for j in range(extras + 1):
        rhs = bound*(p + 2 + j) - (1 + j)
        require(rhs > 0 and total*total < p*rhs*rhs, "full norm ceiling")


def length_test(bound, q):
    require(0 < bound < 1 and q >= 1 and bound**q < Q(1, 10000),
            "small-ball length certificate")


def different_norms(p, total):
    # Both lists have one I and two copies per projective shell entry.
    # ++ has defining sum 1+2T/sqrt(p), +- bounded by 1+4sqrt(p).
    require(2*total > 4*p, "separation at identical balanced moments")


def hemisphere_test(m, alpha):
    # Integrate the polynomial of Corollary 6.2 in two ways.
    # The coordinate has even moments Catalan(j) / 4^j.
    def moment(j):
        return Q(comb(2*j, j), (j+1)*4**j)

    term = Q(1, 4)
    value = Q(0)
    for i in range(m+1):
        direct = Q(comb(2*i, i), 4**i) * sum(
            (-1)**j * comb(i, j) * moment(j+1) for j in range(i+1))
        require(term == direct, "coordinate moment recurrence")
        value += term
        term *= Q(2*i+1, 2*i+2) * Q(2*i+3, 2*i+6)
    require(value > max(alpha, Q(3, 8)), "strict density margin")
    return value


def negative(label, reason, function, *args):
    try:
        function(*args)
    except InvalidCertificate as exc:
        require(str(exc) == reason, "wrong rejection for " + label)
        print("REJECT", label, "|", exc)
    else:
        raise InvalidCertificate("accepted mutation " + label)


def main():
    print("PC-16102 | exact integer and rational certificate checks")
    checked = {}
    for p, total, last, z, extras, caps in ROWS:
        pts = shell(p)
        inspect(p, pts, total)
        hs = hilbert_schmidt(p, pts, last)
        matrix_crosscheck(p, pts, last, hs)
        require(hs[0] == (p+1)**2 and hs[1] == Q(2*total**2, p),
                "independent checks at degrees zero and one")
        low_test(hs, last, caps, z)
        tail_test(p, last, z)
        dominance(p, total, z, extras)
        norm_test(p, total, extras, B)
        different_norms(p, total)
        print(f"PASS p={p} n={len(pts)} T={total} | raw HS^2 ceilings {caps}")
        print(f"     odd tail D>={last+3} | other raw norms < {z} | extras 0..{extras}")
        print(f"     identical balanced moments | 2T={2*total} > 4p={4*p}")
        checked[p] = pts, hs
    print("PASS direct symmetric powers agree with all tested odd character sums")
    length_test(B, 22)
    print("PASS full norm < 13/20 | (13/20)^22 < 1/10000 | q=22 for every M>=1")
    require(Q(1, 20) + Q(19, 20*8) < Q(14, 33)**2,
            "sign optimization threshold")
    print("PASS b<=1/20 | nondefining squared bound <= 27/160 < (14/33)^2")
    c12 = hemisphere_test(12, Q(2, 5))
    print(f"PASS rational norm construction | c_12={c12} > 2/5")

    pts, hs = checked[29]
    p, total, last, z, extras, caps = ROWS[0]
    print("Negative controls (each must fail at its indicated check)")
    negative("composite shell", "LPS prime hypothesis", shell, 25)
    negative("deleted point", "shell cardinality", inspect, p, pts[1:], total)
    flipped = (tuple(-x for x in pts[0]),) + pts[1:]
    negative("one antipodal lift", "positive-real lift and parity", inspect,
             p, flipped, total)
    negative("wrong scalar sum", "defining block", inspect, p, pts, total+1)
    negative("missing k=7", "coverage of low odd degrees", low_test,
             hs, last, caps[:-1], z)
    negative("k=7 HS^2 < 212", "low odd Hilbert-Schmidt bound", low_test,
             hs, last, (5, 41, 212), z)
    negative("tail starts at D=8", "infinite odd tail", tail_test, p, 5, z)
    negative("eleventh extra at p=157", "strict sector separation",
             dominance, 157, 1082, Q(661, 10), 11)
    negative("norm < 16/25 at p=29", "full norm ceiling", norm_test,
             p, total, 0, Q(16, 25))
    negative("q=21 with same volume test", "small-ball length certificate",
             length_test, B, 21)
    negative("m=11 for alpha=2/5", "strict density margin",
             hemisphere_test, 11, Q(2, 5))
    negative("altered character sum", "symmetric-power trace",
             matrix_crosscheck, p, pts, 3, hs[:3] + (hs[3]+1,))
    print("PASS 3 shells and 12 expected rejections")
    print("Scope: finite arithmetic only. See proof.md for analytic inputs and reductions.")


if __name__ == "__main__":
    main()
