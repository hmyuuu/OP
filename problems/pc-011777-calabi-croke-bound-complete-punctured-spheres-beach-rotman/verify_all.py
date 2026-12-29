"""PC-11777. Exact finite proof checks. No input, filesystem or network."""
from fractions import Fraction as Q
from itertools import combinations, product


class Rejected(Exception):
    """A particular proof obligation failed."""


def require(condition, obligation):
    if not condition:
        raise Rejected(obligation)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def solve(rows):
    # Rational Gaussian elimination, including singular active sets.
    m = [list(map(Q, a)) + [Q(b)] for a, b in rows]
    for j in range(len(m)):
        i = next((i for i in range(j, len(m)) if m[i][j]), None)
        if i is None:
            return None
        m[j], m[i] = m[i], m[j]
        pivot = m[j][j]
        m[j] = [x/pivot for x in m[j]]
        for i in range(len(m)):
            if i != j:
                c = m[i][j]
                m[i] = [x-c*y for x, y in zip(m[i], m[j])]
    return tuple(row[-1] for row in m)


def basis(n, i):
    return tuple(int(j == i) for j in range(n))


def vertices(dim, constraints):
    # All polytopes here are bounded by nonnegativity and unit sums/bounds.
    ineq = list(constraints)
    for j in range(dim):
        ineq.append((tuple(-x for x in basis(dim, j)), 0))
    result = set()
    for rows in combinations(ineq, dim):
        p = solve(rows)
        if p is not None and all(dot(a, p) <= b for a, b in ineq):
            result.add(p)
    require(bool(result), "nonempty feasible polytope")
    return sorted(result)


def h_vertices(k, wrong_longest=False):
    # Sum h_i=1. Split at 1/2 to verify a minimum of two affine costs.
    ones = (1,)*k
    ineq = [(ones, 1), ((-1,)*k, -1)]
    longest = 0 if wrong_longest else k-1
    for j in range(k):
        if j != longest:
            ineq.append((tuple(x-y for x, y in zip(basis(k, j),
                                                       basis(k, longest))), 0))
    ans = set()
    for sign in (1, -1):
        rows = ineq + [(tuple(sign*x for x in basis(k, k-1)), Q(sign, 2))]
        ans.update(vertices(k, rows))
    return sorted(ans)


def wd_vertices(k, omit=False):
    # w_1,...,w_k,d_2,...,d_k. d_i is bounded by both routes on G.
    n = 2*k-1
    rows = [((1,)*k+(0,)*(k-1), 1)]
    for j in range(1, k):
        for route in (range(j), range(j, k)):
            if omit and j == 1 and 0 in route:
                continue
            a = list(basis(n, k+j-1))
            for i in route:
                a[i] = -1
            rows.append((a, 0))
    return vertices(n, rows)


def inverse(word):
    return [-e for e in reversed(word)]


def shifts(word):
    return [word[i:]+word[:i] for i in range(len(word))]


def reduce_loop(word):
    stack = []
    for e in word:
        if stack and e == -stack[-1]:
            stack.pop()
        else:
            stack.append(e)
    while len(stack) > 1 and stack[0] == -stack[-1]:
        stack = stack[1:-1]
    return stack


def diagrams(k, flip=False):
    # Directed edges. A,B,C are H vertices. The first G vertex equals A.
    edges = {}
    H, G, T, U, D, R = [], [], [], [], [], []

    def edge(a, b):
        i = 1+len(edges)//2
        edges[i], edges[-i] = (a, b), (b, a)
        return i

    h = list("ABC"[:k])
    g = list("Abc"[:k])
    for i in range(k):
        j = (i+1) % k
        H.append(edge(h[i], h[j]))
        G.append(edge(g[i], g[j]))
        R.append(edge("O", h[i]))
        D.append([edge(h[i], g[i])] if i else [])

    for i in range(k):
        j = (i+1) % k
        T.append([R[i], H[i], -R[j]])
        U.append([H[i]]+D[j]+[-G[i]]+inverse(D[i]))
    if flip:
        U[0][1] *= -1
    Ufirst = H[:-1]+D[-1]+inverse(G[:-1])
    Tfirst = [R[0]]+H[:-1]+[-R[-1]]
    P = H[:-1]+D[-1]+[G[-1]]
    for word in T+U+[H, G, P, Ufirst, Tfirst]:
        require(all(edges[a][1] == edges[b][0]
                    for a, b in zip(word, word[1:]+word[:1])), "oriented joins")

    def glues(a, b, c):
        for left in shifts(a):
            for right in shifts(b):
                if edges[left[0]][0] == edges[right[0]][0]:
                    if reduce_loop(left+right) in shifts(c):
                        return True
        return False

    triples = [(Tfirst, T[-1], H), (G, Ufirst, P), (P, U[-1], H)]
    if k == 3:
        triples += [(T[0], T[1], Tfirst), (U[0], U[1], Ufirst)]
    for a, b, c in triples:
        # Any two labels suffice after orientation and cyclic cancellation.
        require(glues(a, b, c) and glues(c, inverse(b), a)
                and glues(inverse(a), c, b), "triangle reduction")
    return len(triples)


def sector_costs(k, coeff=Q(2, 3), omit=False, wrong_longest=False):
    # h=1, r>=1/2. RHS=4r+coeff. Left slopes are all <=4,
    # so r=1/2 suffices. All other cost checks are affine on split polytopes.
    hs, data = h_vertices(k, wrong_longest), wd_vertices(k, omit)
    limit = 2+coeff
    maximum = 0
    for h, v in product(hs, data):
        w, d = v[:k], (Q(0),)+v[k:]
        total = sum(w)
        front = sum(h[:-1])
        u = [h[i]+w[i]+d[i]+d[(i+1) % k] for i in range(k)]
        ufirst = front+sum(w[:-1])+d[-1]
        mixed = front+d[-1]+w[-1]
        costs = [2+min(front, h[-1]), total+ufirst, mixed+1]
        if k == 3:
            costs += [2+front, u[0]+u[1]]
        require(all(u[i] <= h[i]+total for i in range(k)), "radial joins")
        require(max(costs) <= limit, "sector budget")
        maximum = max(maximum, max(costs))
    return len(hs), len(data), maximum


def plane_integral(coeff=Q(2, 3)):
    # Set B=1 and integrate the two lines up to their intersection.
    end = Q(1, 4)
    cross = 1/(4+2*coeff)
    area = cross**2 + (end-cross)*(2*cross)/2
    require(2*cross == (1-4*cross)/coeff, "intersection")
    require(area == Q(3, 64) and 8*area < 1, "plane area")
    require(1/area < 32, "plane improvement")
    return area


def tent_area(centers):
    # Exact upper envelope via the breakpoints of all affine pieces.
    pieces = []
    points = set()
    for x, h in centers:
        x, h = Q(x), Q(h)
        for m, a, b in [(2, x-h/2, x), (-2, x, x+h/2)]:
            pieces.append((m, h-m*x, a, b))
            points.update([a, b])
    for (m, b, l, r), (n, d, s, t) in combinations(pieces, 2):
        if m != n:
            x = (d-b)/(m-n)
            if max(l, s) <= x <= min(r, t):
                points.add(x)
    xs = sorted(points)

    def val(t):
        return max([Q(0)]+[h-2*abs(t-x) for x, h in centers])

    return sum((b-a)*(val(a)+val(b))/2 for a, b in zip(xs, xs[1:]))


def seam_checks(radius=Q(3, 5), shift=Q(1, 5), gap=Q(19, 100)):
    margin = (1-radius-shift)/2
    require(margin > 0, "interior seam parameters")
    base = [(0, 2)]
    cost = tent_area(base+[(margin, 2)])-2
    require(cost == 2*margin-margin**2/2 and cost > gap, "separated signs")
    # Equalizing the two seam costs at s=shift forces a second tent.
    for sign in [-1, 1]:
        x = sign*(1+shift)/2
        h = 2-2*abs((1-shift)/2)
        extra = tent_area(base+[(x, h)])-2
        require(extra > gap, "balanced seam parameters")
    # Affine traces at all extreme allowed s, plus the middle.
    for s in [-radius-shift, Q(0), radius+shift]:
        hi, lo = (s+1)/2, (s-1)/2
        require(hi > 0 > lo, "seam roles")
        # u on left/top and right/bottom. v has the reflected hits.
        require(hi-(1-abs(hi)) == lo+(1-abs(lo)) == s, "diagonal hits")
    return cost, extra


def crossing_checks(shared=True):
    # Enumerate sign assignments. Costs X,Y for two loops, x,y for
    # shortest seam loops. Verify (5) on both absolute-value branches.
    # If any cost exceeds 4, (5) is automatic, so clip the polytope there.
    tested = 0
    for a, b in product((-1, 1), repeat=2):
        rows = [(basis(4, i), cap) for i, cap in enumerate((4, 4, 2, 2))]
        rows.extend([((-1, 0, 1, 0), 0), ((0, -1, 0, 1), 0)])
        if shared and a != b:
            rows.append(((-1, -1, 0, 0), -4))
        if a != 1:
            rows.append(((-1, 0, -1, 0), -4))
        if b != -1:
            rows.append(((0, -1, 0, -1), -4))
        for sign in (-1, 1):
            split = rows+[((0, 0, sign, -sign), 0)]
            for X, Y, x, y in vertices(4, split):
                require(X+Y+abs(x-y) >= 4, "intersection obstruction")
                tested += 1
    return tested


def diagonal_area(k=Q(5, 4), det=2, r=Q(3, 5)):
    # C=2 sqrt(2). Complete the square in q after Young's inequality.
    # 2p + k*p*q <= p^2 + (1+k*q/2)^2.
    coeff = 1-k*k/4
    require(coeff > 0 and (5 + k*k/(4*coeff))**2 < 32,
            "single slice calibration")
    matrix = ((1, 1), (1, -1))
    actual = abs(matrix[0][0]*matrix[1][1]-matrix[1][0]*matrix[0][1])
    require(actual == det, "square Jacobian")
    outside = (2-2*r)**2/det
    single = 2*(2*r)*(2-2*r)/det
    both = (2*r)**2/det
    require(outside+single+both == 2 and min(single, both) > 0, "square cells")
    lower = 2*r*(4+4-2*r)/2
    require(lower == 8*r-2*r**2, "coarea integral")
    # Divide by 2 sqrt(2). Represent a+b sqrt(2) as two rationals.
    a, b = outside, (lower+k*single)/4
    require((a, b) == (Q(8, 25), Q(33, 25)), "cylinder area")
    ub = Q(219, 100)-a
    require(ub > 0 and ub**2 > 2*b*b and a < 2 and (2-a)**2 < 2*b*b,
            "strict area window")
    return a, b


def action_checks(factor=2, sides=2):
    # Factor multiplying the single pass action. Integrals reduced using
    # quarter-circle area pi/4 and the beta integral pi.
    mass = Q(factor, 4)/2
    # xi=pi*c/L. Integral in units L^2/pi of (1-2xi)_+.
    endpoint = Q(1, 2)
    triangle = endpoint-endpoint**2
    require(mass == triangle == Q(1, 4), "action mass")
    # P = R + c*Theta after clearing the radial square root.
    # In y=(c/F)^2 the coefficient vectors are for polynomials in y.
    r_num, c_theta_num = (factor, -factor), (0, factor)
    require(tuple(a+b for a, b in zip(r_num, c_theta_num)) == (2, 0),
            "period identity")
    # A full oscillation crosses each hemispherical profile twice. Under
    # x=(z^2-c^2)/(1-c^2) the Jacobian contributes the factor 1/2.
    period_pi = Q(2*sides, 2)
    require(period_pi == 2 and period_pi**2/4 == 1, "round period")
    for k in (1, 2):
        # 4/(4+2*k*eps^2) >= 1-k*eps^2/2, by positive remainder.
        # Coefficients of 4 - (4 + 2*k*t)*(1 - k*t/2), t=eps^2.
        area = [4, 2*k]
        lower = [1, -Q(k, 2)]
        remainder = [4, 0, 0]
        for i, x in enumerate(area):
            for j, y in enumerate(lower):
                remainder[i+j] -= x*y
        require(remainder == [0, 0, k*k], "cusp limit")
    # pi<22/7 from the positive integral x^4(1-x)^4/(1+x^2).
    # Perform exact polynomial division and integrate the quotient.
    a = list(map(Q, (0, 0, 0, 0, 1, -4, 6, -4, 1)))
    integral = Q(0)
    for i in range(8, 1, -1):
        c = a[i]
        integral += c/(i-1)
        a[i] -= c
        a[i-2] -= c
    require(a == [-4]+[0]*8 and integral == Q(22, 7) and integral**2 < 12,
            "strict comparison with target")
    return mass


def main():
    print("PC-11777 | Partial Result | exact finite checks")
    for k in (2, 3):
        words = diagrams(k)
        h, wd, bound = sector_costs(k)
        print(f"PASS plane k_rays={k} triangles={words} "
              f"vertex_pairs={h}*{wd} max_cost_at_h=2r=1 -> {bound}")
    print(f"PASS plane area / B^2 = {plane_integral()} at threshold")
    c, e = seam_checks()
    print(f"PASS excess above tent for sign separation {c}, for balance {e}")
    print(f"PASS crossing inequality (5) on {crossing_checks()} vertices "
          "across 8 cases")
    a, b = diagonal_area()
    print(f"PASS diagonal area threshold at B=4 is {a} + ({b}) sqrt(2)")
    print("PASS cylinder squared constant 400/(8+33 sqrt(2)) < 8")
    print(f"PASS rotational action mass / A = {action_checks()}, "
          "round period / pi = 2, pi < 22/7 < 2 sqrt(3)")
    controls = [
        ("reverse connector", lambda: diagrams(3, flip=True), "oriented joins"),
        ("place longest arc first", lambda: sector_costs(3, wrong_longest=True),
         "sector budget"),
        ("reduce sector coefficient", lambda: sector_costs(3, coeff=Q(3, 5)),
         "sector budget"),
        ("remove radial route", lambda: sector_costs(3, omit=True),
         "radial joins"),
        ("widen slice interval", lambda: seam_checks(radius=Q(7, 10)),
         "separated signs"),
        ("remove shared point", lambda: crossing_checks(shared=False),
         "intersection obstruction"),
        ("overcharge single slice", lambda: diagonal_area(k=Q(4, 3)),
         "single slice calibration"),
        ("omit Jacobian factor", lambda: diagonal_area(det=1),
         "square Jacobian"),
        ("count one radial pass", lambda: action_checks(factor=1),
         "action mass"),
        ("count one hemisphere", lambda: action_checks(sides=1), "round period"),
    ]
    for name, mutate, expected in controls:
        try:
            mutate()
        except Rejected as exc:
            if str(exc) != expected:
                raise
            print(f"REJECT {name} | {exc}")
        else:
            raise RuntimeError("undetected mutation: "+name)
    print(f"PASS {len(controls)}/{len(controls)} negative controls rejected")
    print("Scope: algebra, diagrams and budgets only. Geometry requires review.")


if __name__ == "__main__":
    main()

