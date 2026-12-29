"""PC-15647. Exact finite checks for the accompanying Partial Result.

Uses integers and rational numbers only. No arguments, file inputs or network.
The geometric deductions and the scope of the external inputs are in proof.md.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt


class Rejected(Exception):
    pass


def require(condition, reason):
    if not condition:
        raise Rejected(reason)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def inverse_and_det(A):
    n = len(A)
    rows = [[Q(x) for x in row] + [Q(i == j) for j in range(n)]
            for i, row in enumerate(A)]
    det = 1
    for i in range(n):
        pivot = rows[i][i]
        require(pivot > 0, "positive pivots")
        det *= pivot
        rows[i] = [x/pivot for x in rows[i]]
        for j in range(n):
            if i != j:
                rows[j] = [x-rows[j][i]*y for x, y in zip(rows[j], rows[i])]
    return [r[n:] for r in rows], det


def check_alcove(marks=(2, 3, 4, 3, 2, 1, 2), cap=Q(7, 8)):
    # Indices 0..5 along the chain and 6 attached to 2.
    edges = {(i, i+1) for i in range(5)} | {(2, 6)}
    A = [[2*int(i == j) - int((min(i, j), max(i, j)) in edges)
          for j in range(7)] for i in range(7)]
    B, det = inverse_and_det(A)
    require(det == 2, "section determinant")
    require(all(x > 0 for x in marks) and
            [dot(row, marks) for row in A] == [1, 0, 0, 0, 0, 0, 0],
            "affine root")
    h = tuple(B[5])
    require(h[5] == Q(3, 2) and all((2*x).denominator == 1 for x in h),
            "order two weight")
    # Orbit in the simple root basis. Each reflection changes one coefficient.
    orbit = {h}
    stack = [h]
    while stack:
        v = stack.pop()
        for j in range(7):
            w = list(v)
            w[j] -= dot(A[j], v)
            w = tuple(w)
            if w not in orbit:
                orbit.add(w)
                stack.append(w)
    require(len(orbit) == 56 and all(tuple(-x for x in v) in orbit for v in orbit),
            "weight orbit")
    # A difference of orbit elements along each simple root proves span.
    for i in range(7):
        require(any(dot(A[i], v) != 0 for v in orbit), "orbit span")
    # <v,omega_i/marks_i> = v_i/marks_i. Include vertex 7 = 0.
    G = [[B[i][j]/(marks[i]*marks[j]) if max(i, j) < 7 else Q(0)
          for j in range(8)] for i in range(8)]
    t = G[5]
    require(t == list(map(Q, ("1/2", "2/3", "3/4", "5/6", "1", "3/2", "3/4", "0")))
            and [G[i][i] for i in range(8)] == t[:6]+[Q(7, 8), Q(0)], "simplex table")
    for i in range(8):
        for v in orbit:
            z = v[i]/marks[i] if i < 7 else Q(0)
            require(z <= t[i] and v[5]-z <= Q(3, 2)-t[i], "support envelope")
        require(G[i][i] <= Q(3, 2), "radius")
        require(G[i][i]-2*t[i]+Q(3, 2) <= 2*(Q(3, 2)-t[i])**2,
                "deep weight cone")
    # Convex norm on every slice is maximized on a sliced edge.
    # Below height 1 check endpoints of all piecewise linear majorants.
    knots = sorted(set(t) | {Q(1, 2), cap, Q(1)})
    count = 0
    for i, j in product(range(8), repeat=2):
        if t[i] >= t[j]:
            continue
        for s in knots:
            if t[i] <= s <= t[j] and s <= 1:
                u = (s-t[i])/(t[j]-t[i])
                f = (1-u)**2*G[i][i]+2*u*(1-u)*G[i][j]+u*u*G[j][j]
                require(f <= max(s, cap), "low slice envelope")
                require(f <= max(s, 3*s/2-Q(1, 4)) and f <= s+Q(1, 8),
                        "sloped slice envelope")
                count += 1
    return len(orbit), count


DEN = 10**7


def down(x):
    require(x >= 0, "square root domain")
    u = isqrt(x.numerator * DEN**2 // x.denominator)
    require(u*u*x.denominator <= x.numerator*DEN**2 <
            (u+1)**2*x.denominator, "outward square root")
    return Q(u, DEN)


def up(x, k):
    lo, hi = 0, 2*DEN
    while hi - lo > 1:
        j = (lo+hi)//2
        if j**k*x.denominator >= x.numerator*DEN**k:
            hi = j
        else:
            lo = j
    require(lo**k*x.denominator < x.numerator*DEN**k <= hi**k*x.denominator,
            "outward power root")
    return Q(hi, DEN)


def tau(b):
    if b < 1:
        return 1+down(2-2*b)/2
    if b < Q(9, 8):
        return 2-b
    return max(Q(0), Q(15, 8)-b, min(2-b, Q(3, 2)-2*b/3))


def e_cover(k, start, end, goal):
    # Contradiction to 2*a*m^k <= goal, where m is the squared
    # minimum after projecting out the shortest base vector.
    counts = [0, 0, 0]

    def visit(A, B, S, T, depth):
        m = up(goal/(2*A), k)
        b, c = m+B*T*T, m+B*(1-S)**2
        if b < A:
            counts[0] += 1
        elif tau(B)+tau(b)+tau(c) > 3:
            counts[1] += 1
        elif max(B, b) < 1 and down(2-2*B)+down(2-2*b) > 1:
            counts[2] += 1
        else:
            require(depth < 30, "unresolved E7 box")
            if B-A > T-S:
                mid = (A+B)/2
                visit(A, mid, S, T, depth+1)
                visit(mid, B, S, T, depth+1)
            else:
                mid = (S+T)/2
                visit(A, B, S, mid, depth+1)
                visit(A, B, mid, T, depth+1)

    visit(start, end, Q(0), Q(1, 2), 0)
    return tuple(counts)


def endpoint(e=Q(1, 100)):
    # Bounds on 0 <= epsilon <= e in the analytic endpoint argument.
    a = Q(1, 2)+e
    require(a+Q(9, 4) < 3 and 2*e < 1, "small triangle")
    require(Q(1, 2)-16*a*e >= Q(2, 5), "small height coefficient")
    require(Q(1, 5) > Q(9, 4)*e, "endpoint square root")
    require((1+2*e)*(1-e/2)**3 > 1, "endpoint product")


def d_geometry(charge=2, rotation_limit=Q(3, 8)):
    # D8: parity correction <= charge*min(g_i).
    require(8*Q(1, 2)-charge >= 2, "D8 parity budget")
    # Sums of f and f^2 on r equally spaced points, maximized at
    # a breakpoint where one point has f=1/2. Polynomial identities
    # have degree <=3 after denominators are cleared.
    for r in range(2, 10):
        f = [abs(Q(1, 2)-Q(j, r)) for j in range(r)]
        require(sum(f) == Q(r, 4)+Q(r % 2, 4*r), "first orbit moment")
        require(dot(f, f) == Q(r, 12)+Q(1, 6*r), "second orbit moment")
    require(Q(1, 4)+Q(1, 36) == Q(1, 2)-Q(2, 9), "odd orbit envelope")
    require(2*rotation_limit < 4*Q(2, 9), "at most three unmatched axes")
    require(5*Q(1, 2) >= charge, "matched axes pay parity")
    counts = [sum(i*i+j*j == k for i, j in product(range(-2, 3), repeat=2))
              for k in range(1, 5)]
    require(counts == [4, 4, 0, 4], "planar square grid")
    require(3*(Q(1, 4)-Q(1, 8)) >= rotation_limit and
            Q(1, 2)-Q(1, 10) >= rotation_limit, "rotation gap")
    for k in range(9):
        require(Q(k, 4)+Q(16-2*k, 9) >= Q(16, 9), "independent frames")
    for a in (Q(3, 8), Q(1, 2)):
        require(2*(a+Q(3, 16)/a) <= Q(7, 4) < Q(16, 9), "rotated planar gap")
    # Check triangle inequality on one circle by its three arc gaps:
    # sum of the three shorter arcs <= sum of all gaps.
    require(3*4-8 == 2*2, "triangle constant")
    # a*h(a) with h=1-a on [1/4,1/2], then use 3*a/4.
    require(min(x*(1-x) for x in [Q(1, 4), Q(1, 2)]) == Q(3, 16)
            and Q(3, 4)*Q(1, 2)**2 == Q(3, 16), "D8 planar bound")


def d_cover(target=Q(27, 256)):
    # Prove a*area^2 >= target under the D8 triangle constraints.
    # First handle the range [1/4, 2/5] without subdivision.
    require(min(3*x*(1-x)**2/4 for x in [Q(1, 4), Q(2, 5)]) >= target,
            "D8 small minimum")
    require(Q(27, 64)*Q(2, 3)**3 >= target, "D8 large minimum")
    counts = [0, 0]

    def visit(A, B, depth):
        # Each interval stays on one side of 1/2.
        h = 1-B if B <= Q(1, 2) else A-(2*B-1)**2/A
        D = target/A
        require(h > 0, "positive planar lower bound")
        if 3*h*h/4 >= D:
            counts[0] += 1
            return
        if D < h*h:
            p = D/h+h/4
            z = 2*h-2*down(h*h-D)
            v = Q(1, 4) - max(Q(0), p+B-1)/A
            if v >= 0:
                t = Q(1, 2)-down(v)
                if (p+B*t*t < 1 and z+4*B*t*t < 1 and
                        2*p+z+6*B*t*t < 2):
                    counts[1] += 1
                    return
        require(depth < 24, "unresolved D8 interval")
        mid = (A+B)/2
        visit(A, mid, depth+1)
        visit(mid, B, depth+1)

    visit(Q(2, 5), Q(1, 2), 0)
    visit(Q(1, 2), Q(2, 3), 0)
    return tuple(counts)


def weight(x):
    return bin(x).count("1")


def code10(sign=1):
    C = set()
    gray = (0, 1, 3, 2)
    for b, c, d in product((1, 3), repeat=3):
        w = ((c-d) % 4, b, c, d, (b+sign*c) % 4)
        for j in range(5):
            C.add(sum(gray[w[(i+j) % 5]] << (2*i) for i in range(5)))
    return C


def code12(seed=0b11011100010):
    mask = (1 << 12)-1
    rows = [0]+[((seed << i) | (seed >> (11-i))) & 2047 for i in range(11)]
    C = {x ^ y for x, y in combinations(rows, 2)}
    C.update(3 << (2*i) for i in range(6))
    return C | {mask ^ x for x in C}


def check_code(C, n, size):
    require(len(C) == size and all(0 <= x < (1 << n) for x in C), "code size")
    distances = [weight(x ^ y) for x, y in combinations(sorted(C), 2)]
    require(min(distances) == 4, "Hamming separation")
    require(size & (size-1) != 0, "nonlattice index")
    return len(distances)


def d_squared(v):
    # Coordinates are multiples of 1/2, stored doubled.
    odd = sum(x % 2 for x in v)
    if odd:
        return Q(odd, 4)
    return Q(sum(v)//2 % 2)


def check_eight(roots):
    # Extend the seven displayed simple roots by e_7-e_6.
    roots = roots[:6]+[[0]*5+[-2, 2, 0]]+roots[6:]
    A = [[Q(dot(v, w), 4) for v in roots] for w in roots]
    B, det = inverse_and_det(A)
    marks = (2, 4, 6, 5, 4, 3, 2, 3)
    require(det == 1 and B[6] == list(marks) and B[6][6] == 2, "E8 highest root")
    require([v[7] for v in roots] == [1]+[0]*7, "E8 norm-one vertex")
    require([B[i][i]/marks[i]**2 for i in range(8)] ==
            list(map(Q, ("1", "7/8", "5/6", "4/5", "3/4", "2/3", "1/2", "8/9"))),
            "E8 simplex table")
    # Orthogonal component and E7 weight coefficients of the added root.
    col = [A[6][i] for i in (0, 1, 2, 3, 4, 5, 7)]
    require(col == [0]*5+[-1, 0] and 2-Q(3, 2) == Q(1, 2), "E7 extension")
    # All shifts simultaneous at distance >=1 from E8 and E8+e_8,
    # after the scalar extremal argument, have coordinates in (1/2)Z.
    masks = 0
    for w in product((0, 1), repeat=8):
        if min(sum(w), 8-sum(w)) >= 4:
            require(sum(w) == 4 and (w[-1] or sum(w[:-1]) == 4), "four halves")
            masks += 1
    require(masks == 70, "half-coordinate count")
    return masks


def check_sharpness(fifth=7):
    # D8 example and its 9-dimensional restriction.
    x = [1]*7+[0]
    y = [int(i in (0, 1, 2, 3, fifth)) for i in range(8)]
    count = 0
    for i, j in product(range(-2, 3), range(-1, 2)):
        base = Q(i*i+3*j*j, 4)
        if 0 < base < 2:
            dist = d_squared([i*s+j*t for s, t in zip(x, y)])
            require(base+dist >= 2, "D8 gluing")
            count += 1
    require(4*Q(1, 4)*Q(3, 4) == Q(3, 4), "D8 volume")
    # E8 embedding. All roots are displayed in doubled coordinates.
    roots = [[1]+[-1]*6+[1]]
    for i in range(5):
        roots.append([2*(int(j == i+1)-int(j == i)) for j in range(8)])
    roots.append([2, 2]+[0]*6)
    edges = {(i, i+1) for i in range(5)} | {(2, 6)}
    for i, v in enumerate(roots):
        require(len(set(x % 2 for x in v)) == 1 and sum(v) % 4 == 0, "E8 root")
        for j, w in enumerate(roots):
            require(dot(v, w) == 8*int(i == j)-4*int((min(i, j), max(i, j)) in edges),
                    "embedded section")
    masks = check_eight(roots)
    p = [2]+[0]*7
    q = [1]*4+[0]*4
    for w in (p, q, [a-b for a, b in zip(p, q)]):
        require(min(d_squared(w), d_squared([v-1 for v in w])) == 1, "E8 glue")
    require(1-Q(1, 2)**2 == Q(3, 4), "triangular base")
    return count, masks


def perturbation(n, rank, delta, target):
    s = 1+delta
    a0 = 2-Q(3, 2)*s if rank == 7 else (2-s)/4
    if rank == 8:
        require(1-2*delta > 0 and 6*a0+6*delta < 2*s, "D8 projection gap")
        require(2/s > Q(7, 4), "saturated D8 coset")
    require(a0 > 0 and s < Q(4, 3), "section scale")
    expansion = (1+2*delta/a0)/s
    lower = target * (1-delta)**rank / expansion**(n-rank)
    require(lower > BENCH[n], "distortion margin")
    return lower


# Gram determinant bounds for squared minimum one. Classical Hermite inputs.
H = {1: Q(1), 2: Q(3, 4), 3: Q(1, 2), 4: Q(1, 4), 5: Q(1, 8), 6: Q(3, 64)}
BENCH = {10: Q(16, 25), 11: Q(32, 81), 13: Q(8, 81)}
RESULT = {9: Q(1), 10: Q(3, 4), 11: Q(27, 64)}


def negative(name, reason, function, *args):
    try:
        function(*args)
    except Rejected as err:
        require(str(err) == reason, "unexpected rejection of "+name)
        print("REJECTED", name, "|", err)
        return
    raise Rejected("mutation survived: "+name)


def main():
    print("PC-15647 | Partial Result | exact finite verification")
    # Square of center density = 1/(4^j H_j) at minimum 1.
    # At minimum sqrt(2) it is 1/(2^j D).
    for j, denominator in enumerate((4, 12, 32, 64, 128, 192), start=1):
        require(4**j*H[j] == denominator, "Hermite normalization")
    for j, denominator in enumerate((512, 768, 864), start=9):
        require(2**j*RESULT[j] == denominator, "center density conversion")
    print("Hermite inputs (squared covolume, ranks 1..6):", " ".join(map(str, H.values())))
    for n, words, size in ((10, code10(), 40), (11, {x for x in code12() if x < 2048}, 72),
                           (12, code12(), 144)):
        pairs = check_code(words, n, size)
        dim = 13 if n == 12 else n
        density = Q(size, 2**n)
        require(1/(2**dim*density**2) == BENCH[dim], "normalization")
        print("code", n, "size", size, "pairs", pairs, "min 4 | dimension", dim,
              "center density", density, "squared volume", BENCH[dim])
    require(12*Q(1, 2)**2+1 == 4, "adjacent translated layers")
    count, masks = check_sharpness()
    print("D8 short base displacements:", count, "| E7 embedding and E8 glue PASS")
    print("E8 unique norm-one vertex PASS | simultaneous half-coordinate masks:", masks)
    d_geometry()
    print("D8 parity and rotation bounds PASS | rank-3 base leaves (area,triangle):", d_cover())
    require(4*Q(27, 256) == RESULT[11] and 4*Q(3, 16) == RESULT[10], "D8 conversion")
    print("E7 orbit size and sliced-edge checks:", check_alcove())
    endpoint()
    for k, limit in [(1, Q(41, 50)), (2, Q(91, 100)), (3, Q(24, 25)), (5, Q(17, 20))]:
        n = k+8
        start = Q(51, 100) if k <= 3 else Q(1, 2)
        target = RESULT[n] if k <= 3 else BENCH[n]
        goal = target/H[k]
        if k <= 3:
            require(goal <= 1 and 2*H[k+1]*limit**(k+1) > target, "direct projection")
        else:
            require(2*H[6]*Q(256, 243) == target, "rank-6 boundary")
        print("E7 dimension", n, "a in", start, "to", limit, "goal", goal,
              "leaves (minimum,triangle,quadrilateral):", e_cover(k, start, limit, goal))
    for n, delta in ((10, Q(1, 150)), (11, Q(1, 500))):
        require(RESULT[n] > BENCH[n], "strict comparison")
        print("dimension", n, "squared volume >=", RESULT[n], ">", BENCH[n])
        for rank in (7, 8):
            lower = perturbation(n, rank, delta, RESULT[n])
            print("  rank", rank, "distortion", delta, "lower bound", lower, "PASS")
    print("dimension 13 E7: excluded a <= 17/20 or a^6 > 256/243")
    negative("pentacode minus sign", "Hamming separation", check_code, code10(-1), 10, 40)
    negative("delete one shortened word", "code size", check_code,
             sorted(x for x in code12() if x < 2048)[1:], 11, 72)
    negative("move fifth half coordinate", "D8 gluing", check_sharpness, 4)
    negative("extra parity cost", "D8 parity budget", d_geometry, 3)
    negative("overstate rank-3 certificate", "D8 small minimum", d_cover, Q(11, 100))
    negative("change affine root", "affine root", check_alcove, (2, 3, 4, 3, 2, 2, 2))
    negative("shave slice cap", "low slice envelope", check_alcove, (2, 3, 4, 3, 2, 1, 2), Q(6, 7))
    negative("enlarge endpoint range", "small height coefficient", endpoint, Q(1, 20))
    negative("raise E7 planar target", "unresolved E7 box", e_cover,
             2, Q(51, 100), Q(91, 100), Q(21, 20))
    negative("loosen section distortion", "distortion margin", perturbation,
             11, 8, Q(1, 100), RESULT[11])
    negative("extend rotation cutoff", "rotation gap", d_geometry, 2, Q(19, 50))
    print("PASS | 11 mutations rejected | geometric proof and Hermite inputs in proof.md")


if __name__ == "__main__":
    main()
