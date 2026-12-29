"""Offline finite certificates for PC-7505. No numerical fit or input files."""
from fractions import Fraction as F
from math import isqrt
from itertools import product


class Reject(Exception):
    pass


def require(test, reason):
    if not test:
        raise Reject(reason)


def transpose(a):
    return [list(row) for row in zip(*a)]


def mul(a, b):
    bt = transpose(b)
    return [[sum(x*y for x, y in zip(row, col)) for col in bt] for row in a]


def linear(a, b, scale):
    return [[x + scale*y for x, y in zip(ra, rb)] for ra, rb in zip(a, b)]


def diag(entries):
    return [[F(x if i == j else 0) for j in range(len(entries))]
            for i, x in enumerate(entries)]


def unit(n):
    return diag([1]*n)


def inverse(a):
    n = len(a)
    rows = [u[:] + v for u, v in zip(a, unit(n))]
    for i in range(n):
        pivot = next((j for j in range(i, n) if rows[j][i]), None)
        require(pivot is not None, "singular inverse")
        rows[i], rows[pivot] = rows[pivot], rows[i]
        rows[i] = [v / rows[i][i] for v in rows[i]]
        for j in range(n):
            if j != i:
                rows[j] = [x - rows[j][i]*y for x, y in zip(rows[j], rows[i])]
    ans = [row[n:] for row in rows]
    require(mul(ans, a) == unit(n), "inverse residual")
    return ans


def inertia(matrix):
    """Strictly negative and zero indices via rational congruences."""
    a = [[F(x) for x in row] for row in matrix]
    require(a == transpose(a), "inertia symmetry")
    neg = 0
    while a:
        n = len(a)
        i = next((i for i in range(n) if a[i][i]), None)
        if i is None:
            # Replace one basis vector by a sum to expose a nonzero diagonal.
            pair = next(((j, k) for j in range(n) for k in range(j) if a[j][k]), None)
            if pair is None:
                return neg, n
            i, k = pair
            a[i] = [x+y for x, y in zip(a[i], a[k])]
            for row in a:
                row[i] += row[k]
        p = a[i][i]
        neg += int(p < 0)
        rest = [j for j in range(n) if j != i]
        a = [[a[j][k]-a[j][i]*a[i][k]/p for k in rest] for j in rest]
    return neg, 0


def penalty(mutation):
    # Six-cycle in cells of sizes 1, 2, 3. Unused slots have energy 1.
    groups = [[0], [3, 4], [6, 7, 8]]
    active = sum(groups, [])
    dummies = [1, 2, 5]
    s = unit(9)
    g = diag([int(i in dummies) for i in range(9)])
    for group in groups:
        for j in group[1:]:
            s[j][group[0]] = F(1)
    for i, j in zip(active, active[1:]+active[:1]):
        g[i][i] += 1
        g[j][j] += 1
        g[i][j] -= 1
        g[j][i] -= 1
    a = mul(transpose(s), mul(g, s))
    mass = mul(transpose(s), s)
    if mutation == "mass":
        mass = unit(9)
    p = [s[i] for i in active[::2]+dummies]
    cases = [(F(1, 2), (1, 0)), (F(1), (1, 5)), (F(3, 2), (6, 0))]
    for energy, expected in cases:
        base = linear(a, mass, -energy)
        require(inertia(base) == expected, "site congruence")
        shifted = linear(base, mul(transpose(p), p), 12)
        require(inertia(shifted) == (0, 0), "penalty positivity")
        w = mul(p, mul(inverse(shifted), transpose(p)))
        test = linear(unit(len(p)), w, -11 if mutation == "penalty" else -12)
        require(inertia(test) == expected, "penalty removal")
    require(inertia([[0, 2], [2, 0]]) == (1, 0), "off-diagonal pivot")
    return "3 threshold tests, including a 5-dimensional kernel"


def grid(mutation):
    # Q[alpha] with alpha^2 = 1-alpha. Coordinates in the v0,v1 basis.
    def prod(x, y):
        a, b = x
        c, d = y
        return a*c+b*d, a*d+b*c-b*d

    def add(x, y):
        return x[0]+y[0], x[1]+y[1]

    z, o, a, n, b = (0, 0), (1, 0), (0, 1), (-1, 0), (0, -1)
    vectors = [(o, z), (z, o), (n, a), (b, b), (a, n)]
    if mutation == "direction":
        vectors[3] = (b, a)
    for j in range(5):
        for i in range(2):
            require(add(vectors[j-1][i], vectors[(j+1) % 5][i])
                    == prod(a, vectors[j][i]), "pentagrid recurrence")
    for i in range(2):
        for j in range(2):
            total = z
            for v in vectors:
                # Twice the Euclidean Gram matrix is [[2,alpha],[alpha,2]].
                coord = add(add(v[j], v[j]), prod(a, v[1-j]))
                total = add(total, prod(v[i], coord))
            require(total == (5*int(i == j), 0), "tight frame")
    # Exact nearest integer to q*alpha via floor((q*sqrt(5)-q+1)/2).
    # Compare the nonzero integer norm and a uniform elementary lower bound.
    for q in range(1, 4097):
        p = (isqrt(5*q*q)-q+1)//2
        norm = prod((-p, q), (-p-q, -q))
        require(norm == (p*p+p*q-q*q, 0) and norm[0] != 0, "integer norm")
        require(0 <= p <= q and abs(norm[0]) <= 2*q, "conjugate bound")
    return "5 exact directions, tight frame, 4096 integer norms"


def two_modes(mutation):
    cases = zeroes = changes = 0
    for t, detune, ix, iy, b in product(
            [F(3, 2), F(2), F(5, 2)], [F(-1, 8), F(0), F(1, 8)],
            range(-4, 5), range(-4, 5), [F(0), F(1, 16), F(1, 8)]):
        x, y = F(ix, 32), F(iy, 16)
        lam = t*t/4-detune
        d0, d1 = (x-t/2)**2+y*y-lam, (x+t/2)**2+y*y-lam
        q = x*x + y*y + detune
        rad = (t*x)**2 + b*b
        if mutation == "splitting":
            rad = (t*x)**2 - b*b
        require(q*q-rad == d0*d1-b*b and 2*q == d0+d1, "pair polynomial")
        neg, null = inertia([[d0, b], [b, d1]])
        expected = (int(q < 0 or q*q < rad) + int(q < 0 and q*q > rad),
                    int(q*q == rad) + int(q == rad == 0))
        require((neg, null) == expected, "square-root threshold")
        if d0*d1 and d0*d1 != b*b:
            jumps = neg-int(d0 < 0)-int(d1 < 0)
            require(jumps == (1 if q > 0 else -1)*int(0 < d0*d1 < b*b),
                    "lens sign")
            changes += int(bool(jumps))
        cases += 1
        zeroes += int(null > 0)
    require(zeroes > 0 and changes > 0, "coverage")
    return f"{cases} pair cases, {zeroes} singular, {changes} strict changes"


def weighted(mutation):
    # Exact compression-free finite analogue of section 9. The diagonal
    # entries have perfect-square absolute values, so no rounding is needed.
    total = nontrivial = 0
    tau = F(1, 16)
    for signs, coupling, noise in product(product([-1, 1], repeat=4),
                                         [0, 1, 2, 3], [0, 1, 9, 33]):
        ref = diag([s*j*j for j, s in enumerate(signs, 1)])
        ref[0][1] = ref[1][0] = F(coupling)
        ref[2][3] = ref[3][2] = F(6)
        err = diag([F(0)]*4)
        err[0][2] = err[2][0] = F(noise, 16)
        err[1][3] = err[3][1] = F(-noise, 32)
        weight = diag([F(1, i) for i in range(1, 5)])
        nr = mul(weight, mul(ref, weight))
        ne = mul(weight, mul(err, weight))
        require(inertia(ref) == inertia(nr), "normalized inertia")
        actual = linear(ref, err, 1)
        neg, null = inertia(actual)
        lower = inertia(linear(nr, unit(4), 3*tau))[0]
        high = inertia(linear(nr, unit(4), -3*tau))
        upper = sum(high)
        bad = inertia(linear(diag([tau*tau]*4), mul(ne, ne), -1))[0]
        hs = sum(x*x for row in ne for x in row)
        if mutation == "weight":
            hs = sum(err[i][j]**2 for i in range(4) for j in range(4))
        require(hs == sum(err[i][j]**2/F((i+1)**2*(j+1)**2)
                          for i in range(4) for j in range(4)), "weighted sum")
        require(bad*tau*tau <= hs, "trace Chebyshev")
        require(lower-bad <= neg <= neg+null <= upper+bad, "inertia sandwich")
        nontrivial += int(0 < bad < 4)
        total += 1
    require(nontrivial > 0, "perturbation coverage")
    return f"{total} weighted tests, {nontrivial} intermediate ranks"


def fourth_bounds(x):
    scale = 1 << 44
    floor = isqrt(isqrt(x.numerator * scale**4 // x.denominator))
    lo, hi = F(floor, scale), F(floor+1, scale)
    require(lo**4 <= x < hi**4, "fourth root enclosure")
    return lo, hi


def profile(mutation):
    # The universal value P_1(0,1). Split at 1, substitute x=u^2
    # and x=1/u^2. Rationalizing fourth-root differences removes the
    # improper endpoint. All denominator factors are increasing on [0,1].
    bins = 2048
    scale = 10**9
    lower = upper = 0
    for i in range(bins):
        a, b = F(i, bins), F(i+1, bins)
        lo = fourth_bounds(1+a**4)[0]
        hi = fourth_bounds(1+b**4)[1]
        left = (2*a / ((hi**2+b*b)*(hi+b)) + 2 / ((hi**2+1)*(hi+1)))
        right = (2*b / ((lo**2+a*a)*(lo+a)) + 2 / ((lo**2+1)*(lo+1)))
        require(0 < left <= right, "integrand interval")
        lower += (scale*left).__floor__()
        upper += (scale*right).__ceil__()
    factor = 2 if mutation == "orientation" else 4
    low, high = F(factor*lower, bins*scale), F(factor*upper, bins*scale)
    # Independent coarse bounds by integration on [0,1] and [1,infty).
    # First piece >= 1-2/3, second >= 2/(4*2^(3/4)) > 1/4.
    # First piece <= 1+1/12-2/3, second <= 1/2 by concavity.
    require(F(7, 3) < low <= high < F(11, 3), "profile normalization")
    require(high-low < F(1, 100), "profile enclosure width")
    return f"P_1(0,1) in [{(low*10000).__floor__()}/10000, {(high*10000).__ceil__()}/10000]"


def powers(mutation):
    # Formal valuations in r. K=r^(-k), tau=r^t, eta=r^e.
    k = F(5, 16)
    t = F(1, 16)
    e = F(25, 16)
    if mutation == "cutoff":
        k += F(1, 32)
    if mutation == "tolerance":
        t -= F(1, 32)
    alpha = F(3, 2)
    # Pair integral: X=b^x, match X^(5/2) and b^2/sqrt(X).
    x = F(2, 3)
    require(F(5, 2)*x == 2-x/2 == F(5, 3), "profile balance")
    # At first high shell J=K the cutoff a_J has valuation 1-t+k.
    cutoff = 1-t+k
    if mutation == "tail":
        cutoff += F(1, 16)
    errors = [
        ("diagonal deletion", e, 0),
        ("lens extension", 2-k, 4),
        ("parabolic approximation", 2-x/2, 10),
        ("pair layer", alpha+t, 4),
        ("small shifts", 2-2*t, 7),
        ("low transverse", 2-k-2*t, 6),
        ("discarded high tangencies", alpha*cutoff-k, 0),
        ("retained high shifts", 2-2*t+k-cutoff/2, 6),
        ("frozen coefficient", F(9, 5)-2*t, 6),
        ("union insertion", 2-k, 5),
    ]
    require(2-e > t and 1 > 2*k and t > 0, "normalization margins")
    for label, exponent, logs in errors:
        require(exponent > e or (exponent == e and logs <= 6), label)
    require((1-k)/2 > F(1, 4), "interval slope")
    require((2+alpha)/2 == F(7, 4) and (2+e)/2 == F(57, 32), "energy conversion")
    require((2+e)/2 - F(7, 4) == F(1, 32), "gain")
    require(F(7, 4) < F(16, 9) < (2+e)/2, "example scale")
    logs_h = 9 if mutation == "typical" else 11
    # Per-shell Fourier loss 3 coordinates x Gevrey order 2; two size sums.
    logs_abs = 3*2 + 2
    loss = 3 + 2*(logs_abs-logs_h)
    require(loss <= -3, "exceptional fraction")
    return f"{len(errors)} error powers, r^{e}, E^{(2+e)/2}, exceptional log^{loss}"


def edge_checks(mutation):
    # Product of cross differences for the nested layers of C6, and
    # the localization identity on scalar rational endpoint data.
    layers = [[0, 1, 3, 4], [1, 3]]
    ordered = 1
    for a in layers:
        for b in layers:
            prod = 1
            for x in a:
                for y in b:
                    if x != y:
                        prod *= abs(x-y)
            require(prod >= 1, "nonzero cross product")
            ordered *= prod
    spec = [0, 1, 1, 3, 3, 4]
    direct = 1
    for x in spec:
        for y in spec:
            if x != y:
                direct *= abs(x-y)
    require(ordered == direct, "layer multiplicities")
    count = 0
    for x, y, u, v in product(range(-2, 3), repeat=4):
        lhs = (x-y)*(u*u*x-v*v*y)
        rhs = (u*x-v*y)**2 - (u-v)**2*x*y
        if mutation == "localization":
            rhs += 2*(u-v)**2*x*y
        require(lhs == rhs, "cutoff identity")
        count += 1
    return f"{count} cutoff identities, ordered product {ordered}"


def main():
    print("PC-7505 | Partial Result | exact finite checks")
    for check in (grid, penalty, two_modes, weighted, profile, powers, edge_checks):
        print("PASS", check.__name__, "|", check(None))
    mutants = [
        (grid, "direction", "pentagrid recurrence"),
        (penalty, "mass", "site congruence"),
        (penalty, "penalty", "penalty removal"),
        (two_modes, "splitting", "pair polynomial"),
        (weighted, "weight", "weighted sum"),
        (profile, "orientation", "profile normalization"),
        (powers, "cutoff", "low transverse"),
        (powers, "tolerance", "pair layer"),
        (powers, "tail", "retained high shifts"),
        (powers, "typical", "exceptional fraction"),
        (edge_checks, "localization", "cutoff identity"),
    ]
    for check, mutant, target in mutants:
        try:
            check(mutant)
        except Reject as exc:
            require(str(exc) == target, "wrong rejection for " + mutant + ": " + str(exc))
            print("REJECT", mutant, "|", target)
        else:
            raise Reject("undetected mutation " + mutant)
    print("PASS", len(mutants), "negative controls")
    print("Scope: finite identities and bounds only. Analytic proof requires review.")


if __name__ == "__main__":
    main()

