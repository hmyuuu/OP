#!/usr/bin/env python3
"""Exact checks for the optical SSH dimer-order proof. Python 3, stdlib only.

The parameter inequalities below concern the full stated region. Finite
operator and counting tests are additional regression checks. This program
does not replace the operator, probability, or limiting arguments.
"""
import os
import sys

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[variable] = "1"

from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement, product


class Failure(Exception):
    pass


def require(condition, message):
    if not condition:
        raise Failure(message)


def negative(name, expected, action):
    try:
        action()
    except Failure as error:
        require(str(error) == expected, "unexpected failure in " + name)
        print("EXPECTED REJECTION |", name, "|", error)
        return
    raise Failure("negative control passed: " + name)


def p2(exponent):
    return F(2) ** exponent


def check_static(A):
    # Sections 1 and 3. Bounds apply simultaneously to 0 < a <= A.
    # The inequality 2xy <= x+y on [0,1]^2 is multi-affine.
    for x, y in product((0, 1), repeat=2):
        require(2*x*y <= x+y, "product of neighboring errors")
    require(6**2 >= (2*2)**2 * 2, "2v <= 6uv when u >= 1/(2 sqrt(2))")
    c = 6 * F(3, 2)
    require(c == 9 and c >= 3, "distance constant")
    l2_loss = c*c * 3 * 3  # three terms, each used three times
    require(l2_loss == 729 and F(1, 2)/l2_loss >= p2(-11),
            "trace defect coefficient")
    # alpha*d^2 + b*a^2 >= sqrt(2)*a*d by the discriminant.
    alpha, b = p2(-12), p2(11)
    require(4*alpha*b >= 2 and p2(-11)-alpha >= p2(-12),
            "Young inequality")
    # Delta_i^2 <= 2d_i^2 + 8 I_i, paid for by d_i^2/4096 + 2a I_i.
    require(2*A/4 <= p2(-12) and F(8, 4) <= 2, "signed wells")
    # Reserve a^2 sum Delta_i^2 >= a^2 (sum x_i^2 - L).
    require(F(1, 4)-A >= F(1, 8) and b+1 <= p2(12), "confinement")
    return F(1, 8), p2(12)


def check_constants(A, ratio):
    require(A > 0 and ratio > 0, "positive parameters")
    local, error = check_static(A)
    # Equation (14), with T=1/nu. Both exponents are expressed in a/nu.
    delta = F(1, 8)
    r = delta/2
    require(2*delta < 1 and 2*r == delta, "compatible triples")
    potential = local*r*r
    brownian = r*r / (32*F(1, 2))  # b_* times nu
    drift = r*r / (8*F(1, 2))
    require(drift >= brownian and brownian >= A*potential,
            "bridge and local exponents")
    require(potential == p2(-11) and brownian == p2(-12), "slab cost")
    # (2^m+4^m) <= 6^m. Four sites per tile give a factor 4 in
    # the extensive error. n>=8 gives 4^(4/n)<=4.
    gap = potential-4*error*A
    require(gap > 0, "nonpositive net defect cost")
    require(gap/ratio >= 2048, "insufficient net exponent")
    prefactor = 4*(1+3*(2+4))
    require(prefactor == 76, "all-bad prefactor")
    # exp(1)>2, and the exponent is negative. No rounded transcendental.
    tile = p2(-1024)
    require(prefactor * p2(2-2048) < tile, "all-bad probability")
    q = p2(-256)
    require(q**4 == tile, "four residues")
    # 2(2l+3)^2 <= 50 l^2 for l>=1. l^2<=4^l follows by induction.
    require(2*(2+3)**2 == 50 and (1+1)**2 <= 4, "walk count")
    qroot = p2(-64)
    require(qroot**4 == q, "four incident edges")
    geom = 4*4*2*qroot  # l^2 bound, directed walks, choices of endpoints
    require(0 < geom < 1, "geometric series")
    tail = 50*geom/(1-geom)
    require(tail == F(50, 2**59-1) and tail < p2(-50), "cycle bound")
    exceptional = p2(-49)
    require(tail+q <= exceptional, "label error")
    # Equation (19). For |a|<=1, 0.5 x^2 - 4 |x| + 8 >= 0.
    require(A <= 1 and 4**2 <= 4*F(1, 2)*8, "quadratic moment bound")
    require(A*ratio <= 1 and 4*(2 + 8 + F(1, 2)) <= 64,
            "moment after Jensen, using log(4)<2")
    main_term = (1-2*delta)/2 * (1-exceptional)
    margin = main_term-F(1, 3)
    require(margin > 0 and margin**2 > 64*exceptional,
            "staggered path average")
    require(2*F(1, 3) == F(2, 3), "field slope")
    return gap/ratio


def parameters():
    A, ratio = p2(-26), p2(-23)
    exponent = check_constants(A, ratio)
    t, g, omega = F(1), F(1, 2), p2(-28)
    J = 4*g*g/omega
    a, nu = t/J, omega/J
    require(0 < a < A and 0 < nu/a < ratio, "example in open interior")
    require(2*(g/J)**2 == nu/2 and nu/2 * (nu/2) == nu**2/4,
            "coordinate change")
    print("PASS | parameter region and example | a =", a, "| nu/a =", nu/a)
    print("PASS | static, bridge, entropy and contour constants"
          " | minimum net exponent =", exponent)
    print("PASS | exact squared margin for E|M| > 1/3 | field slope >= 2/3")
    negative("enlarge a cutoff to 2^-24", "nonpositive net defect cost",
             lambda: check_constants(p2(-24), ratio))
    negative("enlarge frequency ratio to 2^-20", "insufficient net exponent",
             lambda: check_constants(A, p2(-20)))


def count_bits(s):
    return bin(s).count("1")


def fermion_move(s, i, j):
    if not (s >> i & 1) or s >> j & 1:
        return None
    sign_count = count_bits(s & ((1 << i)-1))
    s ^= 1 << i
    sign_count += count_bits(s & ((1 << j)-1))
    return s | (1 << j), (-1)**sign_count


def spin_move(s, i, j):
    if not (s >> i & 1) or s >> j & 1:
        return None
    return s ^ (1 << i) ^ (1 << j)


def seam_test(L, apply_sign):
    total = 0
    for s in range(1 << L):
        n = count_bits(s)
        for b in range(L):
            i, j = b, (b+1) % L
            for src, dst in ((i, j), (j, i)):
                result = spin_move(s, src, dst)
                amplitude = -1 if apply_sign and b == L-1 and n % 2 == 0 else 1
                expected = None if result is None else (result, amplitude)
                require(fermion_move(s, src, dst) == expected, "fermion seam mismatch")
                total += 1
    return total


def reflection_test(k):
    # Sites 0,...,k-1 on the left, 2k-1,...,k on the right.
    # Identify a state with left bits and reflected, flipped right bits.
    def index(s):
        right = sum((1-((s >> (2*k-1-i)) & 1)) << i for i in range(k))
        return s & ((1 << k)-1), right

    def act(s, i, create):
        if ((s >> i) & 1) == create:
            return None
        return s ^ (1 << i)

    total = 0
    for s in range(1 << (2*k)):
        lft, rgt = index(s)
        for i in (0, k-1):
            j = 2*k-1-i
            for create in (0, 1):
                hop = spin_move(s, j, i) if create else spin_move(s, i, j)
                left, right = act(lft, i, create), act(rgt, i, create)
                prediction = None if None in (left, right) else (left, right)
                require((None if hop is None else index(hop)) == prediction,
                        "cut operator is not mirrored")
                total += 1
        for i in range(k-1):
            j = 2*k-1-i
            for src, dst in ((j, j-1), (j-1, j)):
                hop = spin_move(s, src, dst)
                ref = spin_move(rgt, 2*k-1-dst, 2*k-1-src)
                require((None if hop is None else index(hop)) ==
                        (None if ref is None else (lft, ref)),
                        "internal reflection mismatch")
                total += 1
    return total


def check_geometry():
    for L in (8, 10, 16):
        for j in range(L):
            neighbors = lambda i: {(i-1) % L, (i+1) % L}
            require(neighbors(j-1) & neighbors(j+1) == {j}, "two-step path")
    # Verify the staggered label rule for the two good patterns on an edge.
    patterns = [(1, 0, 1), (0, 1, 0)]
    for p, q in product(patterns, repeat=2):
        require(p[::-1] == p, "spatial reflection of a good triple")
        if p[1:] == q[:-1]:
            require(p[0]-p[1] == -(q[0]-q[1]), "space-label compatibility")
    directed = seam_test(8, True)
    mirrored = reflection_test(4)
    print("PASS | L=8 occupation basis | directed hops =", directed,
          "| reflected transitions =", mirrored)
    negative("omit the fermionic seam sign", "fermion seam mismatch",
             lambda: seam_test(8, False))


def invert(matrix):
    n = len(matrix)
    rows = [row[:] + [F(i == j) for j in range(n)] for i, row in enumerate(matrix)]
    for i in range(n):
        scale = rows[i][i]
        require(scale > 0, "nonpositive precision pivot")
        rows[i] = [e/scale for e in rows[i]]
        for j in range(n):
            if j != i:
                b = rows[j][i]
                rows[j] = [x - b*y for x, y in zip(rows[j], rows[i])]
    return [row[n:] for row in rows]


def mesh_moments(h, nu, a):
    n = len(h)
    # Build the Hessian directly from the exponent in Section 4.
    K = [[F(0)] * n for _ in range(n)]
    for i, dt in enumerate(h):
        K[i][i] += 2*dt
        j = (i+1) % n
        c = 2/(nu*nu*dt)
        for k, l in ((i, j), (j, i)):
            K[k][k] += c
            K[k][l] -= c
    C = invert(K)
    for i in range(n):
        require(sum(K[i]) == 2*h[i], "precision row sum")
        require(sum(2*C[i][j]*h[j]*a for j in range(n)) == a,
                "cut mean")
        for j in range(n):
            require(sum(K[i][k]*C[k][j] for k in range(n)) == int(i == j),
                    "inverse covariance")
            require(C[i][j] == C[j][i] and C[i][j] >= 0, "covariance sign")

    @lru_cache(None)
    def wick(indices):
        if not indices:
            return F(1)
        first, rest = indices[0], indices[1:]
        return a*wick(rest) + sum(C[first][j]*wick(rest[:k]+rest[k+1:])
                                  for k, j in enumerate(rest))
    num = 0
    for degree in range(1, 9):
        for inds in combinations_with_replacement(range(n), degree):
            require(wick(inds) >= 0, "negative mixed cut moment")
            num += 1
    return num


def check_mesh():
    h = [F(1, 7), F(1, 5), F(2, 3), F(1, 3), F(2, 7)]
    num = mesh_moments(h, F(3, 5), F(1, 10))
    print("PASS | nonuniform five-time Gaussian mesh | moments through degree 8 =", num)
    negative("reverse the cut mean", "negative mixed cut moment",
             lambda: mesh_moments(h, F(3, 5), F(-1, 10)))


def chessboard():
    # A symbol stands for one column. Its value is the mark count.
    # The two copies of a half must retain total weight and lose cut changes.
    def changes(s):
        return sum(x != y for x, y in zip(s, s[1:]+s[:1]))

    cases = 0
    for n in (2, 4, 6, 8):
        for s in product(range(3), repeat=n):
            # By rotation it suffices to test the cut just before column 0.
            m = n//2
            a, b = s[:m], s[m:]
            left, right = a+a[::-1], b[::-1]+b
            lost = int(s[0] != s[-1])+int(s[m-1] != s[m])
            require(sum(left)+sum(right) == 2*sum(s), "duplicated mark count")
            require(changes(left)+changes(right) == 2*(changes(s)-lost),
                    "reflected change count")
            cases += 1
    print("PASS | chessboard reflection identities | cyclic words =", cases)


def main():
    if not __debug__ or sys.flags.optimize:
        raise SystemExit("Run without -O or -OO.")
    parameters()
    check_geometry()
    check_mesh()
    chessboard()
    print("PASS | all exact checks and expected rejections completed")


if __name__ == "__main__":
    main()
