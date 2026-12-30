"""Exact finite checks for PC-12949. No files, network, stochastic or parallel work."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, factorial


def check(ok, label):
    if not ok:
        raise AssertionError(label)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def mul(c, a):
    return tuple(c * x for x in a)


def sub(a, b):
    return add(a, mul(-1, b))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def det(a, b, c):
    return sum(a[i] * (b[(i+1) % 3]*c[(i+2) % 3] -
                       b[(i+2) % 3]*c[(i+1) % 3]) for i in range(3))


def expanding(fault=""):
    count = 0
    for (a, b), t, eps, g in product(
            [(F(3, 5), F(4, 5)), (F(-5, 13), F(12, 13)), (F(1), F(0))],
            [0, F(1, 7), F(5, 3), 100], [F(1, 32), F(1, 101)], [1, 3, 9]):
        n, u, z = (a, b, 0), (-b, a, 0), (0, 0, 1)
        s = F(t) / (1 + t)
        d = 1 - s
        yj = (1, -3, F(1, 9))
        yi = add(yj, mul(eps*d, n))
        wi = (F(3, 7), F(-1, 2), 2)
        wj = add(wi, add(mul(g, n), u))
        vi, vj = add(yi, mul(d, wi)), add(yj, mul(d, wj))
        # Free position and velocity obtained from the physical initial state.
        x0 = sub(yi, mul(s, wi))
        check(add(x0, wi) == vi and add(x0, mul(t, vi)) == mul(1/d, yi),
              "free transform")
        check(d*(1+t) == 1 and mul(1/d, sub(yi, yj)) == mul(eps, n),
              "phase determinant and contact")
        q = dot(sub(wj, wi), n) - (0 if fault == "no shrink" else eps)
        physical = dot(sub(vj, vi), n)
        check(physical == d*q > 0, "incoming speed")
        Wi = add(wi, mul(q, n))
        Wj = sub(wj, mul(q, n))
        Ui, Uj = add(yi, mul(d, Wi)), add(yj, mul(d, Wj))
        check(Ui == add(vi, mul(physical, n)) and Uj == sub(vj, mul(physical, n)),
              "physical impulse")
        check(add(Ui, Uj) == add(vi, vj) and
              dot(Ui, Ui)+dot(Uj, Uj) == dot(vi, vi)+dot(vj, vj),
              "elastic invariants")
        delta = dot(Wi, Wi)+dot(Wj, Wj)-dot(wi, wi)-dot(wj, wj)
        check(delta == (2 if fault == "energy sign" else -2)*eps*q,
              "peculiar energy")
        check(dot(sub(Wi, Wj), n)+eps == q, "outward boundary speed")
        jac = det(mul(eps*d, u), mul(eps*d, z), sub(sub(wj, wi), mul(eps, n)))
        k = d if fault == "area power" else d*d
        check(jac == eps**2*k*q, "contact Jacobian")
        check(k*d**2 == d*d**3, "kinetic time change")
        count += 1
    return count


def connected(n, edges):
    reached = {0}
    for _ in range(n):
        for i, j in edges:
            if i in reached or j in reached:
                reached.update((i, j))
    return len(reached) == n


def void_terms(n, edges, fault=""):
    """Number of spanning histories from the earliest-permitted-hit recursion."""
    def visit(allowed):
        if len(allowed) == n:
            return 1
        total = 0
        for child in range(n):
            if child in allowed:
                continue
            hits = [k for k, (i, j) in enumerate(edges)
                    if (child == i and j in allowed and k < allowed[j]) or
                       (child == j and i in allowed and k < allowed[i])]
            if hits:
                key = min(hits)
                nxt = {i: (old if fault == "ignore cutoff" else min(key, old))
                       for i, old in allowed.items()}
                nxt[child] = key if fault == "truncate new" else len(edges)
                total += visit(nxt)
        return total
    return (-1)**(n-1) * visit({0: len(edges)})


def void_test(fault=""):
    # Independent connected-subgraph inclusion-exclusion for each hit graph.
    count = 0
    for n in range(1, 6):
        pairs = list(combinations(range(n), 2))
        for mask in range(1 << len(pairs)):
            edges = [e for k, e in enumerate(pairs) if (mask >> k) & 1]
            direct = sum((-1)**k for k in range(n-1, len(edges)+1)
                         for subgraph in combinations(edges, k)
                         if connected(n, subgraph))
            for order in (edges, edges[::-1]):
                check(void_terms(n, order, fault) == direct, "void coefficient")
                count += 1
    return count


def ordered_trees(n):
    for tree in combinations(combinations(range(n), 2), n-1):
        if connected(n, tree):
            yield from permutations(tree)


def retained(edges):
    active, keep = {0}, set()
    for k in reversed(range(len(edges))):
        i, j = edges[k]
        if i in active or j in active:
            active.update((i, j))
            keep.add(k)
    return keep


def witness(n, edges, mask):
    # Exact affine line offsets at integer event times, with axis normals
    # oriented into the approaching hemisphere. Initial axis components
    # differ across labels and each positive event swaps two components.
    vel = [[(i+1)**(a+1) for a in range(3)] for i in range(n)]
    offset = [[0]*3 for _ in range(n)]
    differences = []
    weight = 1
    for k, (i, j) in enumerate(edges):
        t = k+1
        a = k % 3
        diff = sub(vel[j], vel[i])
        differences.append(add(mul(t, diff), sub(offset[j], offset[i])))
        weight *= abs(diff[a])
        if mask >> k & 1:
            vel[i][a], vel[j][a] = vel[j][a], vel[i][a]
            offset[i][a] -= t*diff[a]
            offset[j][a] += t*diff[a]
        else:
            weight *= -1
    return differences, vel[0], offset[0], weight


def tree_test(fault=""):
    summary, flips = [], 0
    for n in range(2, 6):
        full = kept = 0
        for edges in ordered_trees(n):
            full += 1
            missing = set(range(n-1)) - retained(edges)
            if not missing:
                kept += 1
                continue
            k = (min if fault == "early flip" else max)(missing)
            check(0 not in edges[k] and
                  all(set(edges[k]).isdisjoint(e) for e in edges[k+1:]),
                  "last outside edge")
            for mask in range(1 << (n-1)):
                if mask >> k & 1:
                    continue
                left = witness(n, edges, mask)
                right = witness(n, edges, mask ^ (1 << k))
                check(left[:3] == right[:3] and left[3] == -right[3] != 0,
                      "opposite point-tree terms")
                flips += 1
        check(full == n**(n-2)*factorial(n-1), "ordered trees")
        check(kept == factorial(n-1)**2, "decreasing trees")
        summary.append((n, full, kept))
    return summary, flips


def constants(fault=""):
    cuts = 0
    for n in range(2, 66):
        m = n-1
        check(n**(2*m) <= 36**m*factorial(m)**2, "simplex bound")
        for a in range(1, n):
            b = n-a
            factor = comb(n-1, a-1)*(1 if fault == "no partner" else b)
            check(F(factor, factorial(m)) ==
                  F(1, factorial(a-1)*factorial(b-1)), "cut factorial")
            cuts += 1
    check(64*2*36*2 == 9216 and 9216*2 < 100000, "geometric budget")
    # In (19) write tau=z^4. The r-th power of z is 3r-4.
    for r in range(2, 101):
        power = 4*(r-1) - (3 if fault == "overtilt" else 1)*r
        check(power >= 2+3*(r-2), "collision-label tilt")
    count = 0
    for L, x, y in product(range(2, 17), [F(i, 9) for i in range(10)],
                           [F(j, 13) for j in range(14)]):
        # y=p^(1/L), x includes the constant. Young's inequality.
        c = 1 if fault == "weak Young" else 2**(L-1)
        check(2*L*x*y**(L-1) <= (L-1)*y**L + 2*c*x**L,
              "moment closure")
        count += 1
    return cuts, count


def placement(fault=""):
    # A discrete translation-invariant sequential placement with overlaps
    # between forbidden sets. Check (21) by exact conditioning on all prefixes.
    size = 13
    leaves = {(): F(1)}
    for i in range(3):
        nxt = {}
        for past, prob in leaves.items():
            forbidden = {(x + (i-j)**2) % size for j, x in enumerate(past)}
            for y in range(size):
                if y not in forbidden:
                    nxt[past+(y,)] = prob/(size-len(forbidden))
        leaves = nxt
    check(sum(leaves.values()) == 1, "placement normalization")
    for i in range(3):
        hist = [F(0)]*size
        for row, prob in leaves.items():
            hist[row[i]] += prob
        check(hist == [F(1, size)]*size, "translation invariance")
    # Compare scalar covariances on pairs of events. Each accumulator
    # stores prefix mass and the two unnormalized conditional probabilities.
    checks = 0
    for first, second in [(0, 1), (0, 2), (1, 2)]:
        for target in (0, 1, 3, 4):
            acc = {}
            joint = F(0)
            for row, prob in leaves.items():
                left, right = row[first] == 0, row[second] == target
                if left and right:
                    joint += prob
                for k in range(second+2):
                    t = acc.setdefault(row[:k], [F(0), F(0), F(0)])
                    t[0] += prob
                    if left:
                        t[1] += prob
                    if right:
                        t[2] += prob
            total = F(0)
            for key, (mass, u, v) in acc.items():
                if not key or (fault == "omit increment" and len(key) == 1):
                    continue
                m0, u0, v0 = acc[key[:-1]]
                total += mass*(u/mass-u0/m0)*(v/mass-v0/m0)
            check(total == joint-F(1, size**2), "conditional covariance")
            checks += 1
    # Reflection uses a non-unit normal divided by its squared norm.
    w, u, normal = (1, 0, 0), (-1, 0, 0), (-1, 1, 0)
    impulse = F(dot(sub(u, w), normal), dot(normal, normal))
    check(impulse > 0 and add(w, mul(impulse, normal)) == (0, 1, 0),
          "off-support gain")
    return len(leaves), checks


def main():
    print("PC-12949 | deterministic finite checks | integers and rational numbers")
    print("PASS expanding contact and free motion:", expanding())
    print("PASS ordered hit graphs vs inclusion-exclusion:", void_test())
    summary, flips = tree_test()
    print("PASS (vertices, ordered trees, decreasing trees):", summary)
    print("PASS exact paired signed histories:", flips)
    cuts, grid = constants()
    print("PASS cut multiplicities:", cuts, "| Young grid:", grid)
    print("PASS factorial bound through 64 links, geometric budget, label tilt")
    paths, identities = placement()
    print("PASS placement paths:", paths, "| covariances:", identities, "| off-support gain")
    controls = [(expanding, "no shrink"), (expanding, "energy sign"),
                (expanding, "area power"), (void_test, "ignore cutoff"),
                (void_test, "truncate new"), (tree_test, "early flip"),
                (constants, "no partner"), (constants, "overtilt"),
                (constants, "weak Young"), (placement, "omit increment")]
    for test, fault in controls:
        try:
            test(fault)
        except AssertionError as exc:
            print("REJECT", fault, "|", exc)
        else:
            raise AssertionError("surviving mutation: "+fault)
    print("PASS all", len(controls), "negative controls rejected")
    print("Scope: finite checks only. Analytic limit arguments require review.")


if __name__ == "__main__":
    main()
