"""Exact certificates for the scalar deductions and continuous test families.

No external files, network, floats, packages or subprocesses. The geometry,
compactness and measure arguments are proved in proof.md.
"""

from fractions import Fraction as R
from itertools import permutations, product


class Rejected(Exception):
    pass


def require(test, label):
    if not test:
        raise Rejected(label)


class Form(tuple):
    """A linear form in an ordered list of independent variables."""
    def __add__(self, other):
        return Form(x+y for x, y in zip(self, other))

    def __sub__(self, other):
        return Form(x-y for x, y in zip(self, other))

    def __mul__(self, k):
        return Form(x*k for x in self)

    __rmul__ = __mul__

    def __truediv__(self, k):
        return self * R(1, k)


def certify(target, *terms):
    """Check membership in the positive cone of the given premise forms."""
    total = Form(R(0) for x in target)
    for weight, premise in terms:
        require(weight >= 0, "negative multiplier")
        total = total + weight * premise
    require(total == target, "linear identity")


def scales(shift=2, speed=2, bad_weight=False):
    t, E, e, d, r, F, V = [
        Form(R(i == j) for i in range(7)) for j in range(7)
    ]
    b, u = (t-e)/2, (t+E)/2
    H, K = E+e, E-e
    # Premises in (4), the corner bound, and minimality of the chosen side.
    upper, lower, corner, order = u-r-d, F-r-d-b, 2*r-F, E-3*e
    certify(H-4*d, (2, upper), (2, lower), (2, corner))
    certify(E, (R(3, 4), H), (R(1, 4), order))
    certify(K, (R(2, 3), E), (R(1, 3), order))
    require(H+K == 2*E, "energy split")
    # V = F_i^Q(t/2). Separate the two absolute-value branches.
    target = V-t+H/2-shift*d
    certify(target, (1, V-F+speed*(r-t/2)), (1, lower), (1, upper))
    certify(target, (1, V-F+speed*(t/2-r)), (4, lower),
            (3, corner), (2, d), (R(-1 if bad_weight else 1, 2), order))
    require(H+2*(V-t/2)-t-4*d == 2*target, "transfer")


def poles(collision_extra=4):
    # Coefficients in t, delta=1-2t, H_X, H_Y, K_X, K_Y.
    t, d, hx, hy, kx, ky = [
        Form(R(i == j) for i in range(6)) for j in range(6)
    ]
    H, K = (hx, hy), (kx, ky)
    total = hx+hy+kx+ky
    for q in product(range(2), repeat=2):
        row = [H[i]+K[q[i]]-t-4*int(q[i] == i)*d for i in range(2)]
        if q[0] != q[1]:
            certify(total-2*t, (1, row[0]), (1, row[1]),
                    (4*sum(q[i] == i for i in range(2)), d))
        else:
            i = q[0]
            certify(total-t-collision_extra*d,
                    (1, row[i]), (1, H[1-i]), (1, K[1-i]))


def integral(knot=R(4, 9), claim=R(233, 288)):
    require(0 < knot < R(1, 2) and 2*knot == 4-7*knot, "envelope knot")
    def primitive(x):
        return 4*x-7*x*x/2
    lower = knot*knot + primitive(R(1, 2))-primitive(knot)
    require(lower == R(17, 72), "integral")
    # An H contribution has coefficient 1, K has coefficient 2 or 0.
    # Both are nonnegative and H+K = 2E.
    baseline = 2*3*R(1, 2)**2/2
    require(claim == baseline + lower/4, "area constant")
    return lower, claim


def atan_bounds(n):
    # Alternating series for arctan(1/n). Last included pair brackets it.
    s = R(0)
    for k in range(12):
        prev = s
        s += R((-1)**k, (2*k+1)*n**(2*k+1))
    return s, prev


def constants(area):
    # Machin formula, checked also by exact tangent addition.
    u = R(1, 5)
    for _ in range(2):
        u = 2*u/(1-u*u)
        require(0 < u < 2, "quadrant")
    require((u-R(1, 239))/(1+u/239) == 1, "Machin identity")
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    lo, hi = 16*a-4*d, 16*b-4*c
    require(3 < lo < hi < R(22, 7), "pi enclosure")
    require(hi/4 < 1/area < lo/2 < hi/2 < 2, "squared bounds")


def gap_tests():
    # A failure at a deletion uses the two incident gaps. Disjoint pairs
    # cannot both exceed pi. Exhaust the combinatorics of sections 2.2.
    counts = []
    for n in (4, 5):
        pairs = [{i, (i-1) % n} for i in range(n)]
        masks = [m for m in range(1 << n)
                 if all(pairs[i] & pairs[j] for i in range(n) for j in range(i)
                        if m >> i & 1 and m >> j & 1)]
        covers = [(a, b) for a in masks for b in masks if (a | b) == (1 << n)-1]
        if n == 4:
            adjacent = {sum(1 << i for i in s) for s in pairs}
            require(all(a in adjacent and b in adjacent and not (a & b)
                        for a, b in covers), "four edges")
        else:
            require(not covers, "five edges")
        counts.append(len(covers))
    require(counts == [4, 0], "deletion counts")
    return counts


def grid(perm):
    # Coordinates and costs in units of 1/n. Each row i carries uniform
    # mass along the descending diagonal of the cell in column perm[i].
    n = len(perm)
    require(sorted(perm) == list(range(n)), "permutation")
    return [[i+j-2*sum(k < j for k in perm[:i]) for j in range(n+1)]
            for i in range(n+1)]


def recover(g):
    n = len(g)-1
    ans = []
    for i in range(n):
        row = [g[i+1][j]+g[i][j+1]-g[i][j]-g[i+1][j+1] for j in range(n)]
        require(sorted(row) == [0]*(n-1)+[2], "mixed mass")
        ans.append(row.index(2))
    ans = tuple(ans)
    require(grid(ans) == g, "boundary or marginal")
    return ans


def pairing(g, perm):
    # n^2 times the integral of g against this descending-diagonal law.
    # The restriction to each such diagonal is affine (possibly constant).
    twice = sum(g[i+1][j]+g[i][j+1] for i, j in enumerate(perm))
    require(twice % 2 == 0, "parity")
    return twice//2


def energy(perm, g):
    inv = sum(v > w for i, v in enumerate(perm) for w in perm[i+1:])
    value = pairing(g, perm)
    require(value == len(perm)+2*inv, "discordance")
    return value


def tie_check(dp, dq, dh, loss):
    require(dh+loss >= dp+dq, "tie inequality")


def family(n):
    indices = range(n+1)
    data = []
    for perm in permutations(range(n)):
        g = grid(perm)
        require(recover(g) == perm, "rank reconstruction")
        data.append((perm, g, energy(perm, g)))
    count = positive = 0
    for (P, p, dp), (Q, q, dq) in product(data, repeat=2):
        require(pairing(p, Q) == pairing(q, P), "reciprocity")
        # At fixed x,y the two costs are concave within each z-cell,
        # so the continuous minimum occurs at a grid vertex in z.
        h = [[min(p[i][k]+q[k][j] for k in indices) for j in indices]
             for i in indices]
        H = recover(h)
        dh = energy(H, h)
        loss = 0
        for i in range(n):
            for j in range(n):
                # The k-th candidate is affine throughout the xy-cell.
                # Verify exact attainment over the two closed triangles
                # split along its descending diagonal by checking vertices.
                def winners(x, y):
                    return {k for k in indices if p[x][k]+q[k][y] == h[x][y]}
                mid = winners(i+1, j) & winners(i, j+1)
                require(mid & winners(i, j), "lower triangle")
                require(mid & winners(i+1, j+1), "upper triangle")
                if j != H[i]:
                    continue
                # On the open diagonal the optimal grid vertices are
                # precisely mid. Concavity implies no wider minimizer span.
                left, right = min(mid), max(mid)
                for block in (P[i], Q.index(j)):
                    require(left <= block and block+1 <= right, "rank bracket")
                loss += right-left
        tie_check(dp, dq, dh, loss)
        positive += int(dp+dq > dh)
        count += 1
    return count, positive


def main():
    print("PC-10091 | exact arithmetic | geometric arguments in proof.md")
    print("PASS deletion covers (4, 5 edges) =", tuple(gap_tests()))
    scales()
    poles()
    print("PASS two linear branches and all four pole assignments")
    lower, area = integral()
    constants(area)
    print("PASS envelope integral =", lower, "| area threshold =", area)
    print("PASS squared estimates pi/4 < 288/233 < pi/2 < 2")
    cases = [family(n) for n in range(1, 5)]
    print("PASS continuous block examples (pairs, positive deficit) =", cases)
    require(sum(count for count, _ in cases) == 617, "case count")
    # For one fully reversed block, p=q=h is the maximal tent.
    # Its diagonal law has D=1 and the minimizing span is 1 a.e.
    bad = grid((0, 1))
    bad[1][1] += 1
    mutations = [
        ("negative dual weight", lambda: scales(bad_weight=True), "negative multiplier"),
        ("altered scale transfer", lambda: scales(shift=3), "linear identity"),
        ("altered chord Lipschitz factor", lambda: scales(speed=1), "linear identity"),
        ("extra collision gain", lambda: poles(5), "linear identity"),
        ("wrong crossing point", lambda: integral(knot=R(3, 7)), "envelope knot"),
        ("inflated area", lambda: integral(claim=R(234, 288)), "area constant"),
        ("corrupt rectangle mass", lambda: recover(bad), "mixed mass"),
        ("discarded tie loss", lambda: tie_check(1, 1, 1, 0), "tie inequality"),
    ]
    for name, check, expected in mutations:
        try:
            check()
        except Rejected as exc:
            require(str(exc) == expected, "wrong rejection reason")
            print("EXPECTED FAIL |", name, "|", exc)
        else:
            raise Rejected("mutation passed: "+name)
    print("PASS | all certificates checked |", len(mutations), "negative controls rejected")


if __name__ == "__main__":
    main()

