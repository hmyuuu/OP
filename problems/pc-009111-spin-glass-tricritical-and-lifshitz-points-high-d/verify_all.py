"""Offline exact checks for PC-9111. Run with Python 3.9 or newer."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt, prod


class Failure(Exception):
    pass


def require(test, label):
    if not test:
        raise Failure(label)


def exp_bounds(x):
    """Enclose exp(x), x >= 0. Geometric majorant on the Taylor tail."""
    x = Q(x)
    require(0 <= x <= 16, "exp-domain")
    term = total = Q(1)
    for j in range(1, 101):
        term *= x / j
        total += term
    first = term * x / 101
    hi = total + first / (1 - x / 102)
    grid = 10**32
    lo_tick = (total * grid).__floor__()
    hi_tick = (hi * grid).__ceil__()
    require(hi_tick - lo_tick <= 2, "Taylor enclosure width")
    return Q(lo_tick, grid), Q(hi_tick, grid)


def mgf_upper(law, t):
    if law == "G":
        return exp_bounds(t * t / 2)[1]
    require(law == "S", "bond law")
    lo, hi = exp_bounds(t)
    return (hi + 1 / lo) / 2


# Dimensions and exact decimal parameters H, b, u in scaled integers.
ROWS = (
    ("G", 7, 123, 572, 130),
    ("G", 8, 134, 542, 118),
    ("G", 9, 144, 516, 108),
    ("S", 7, 112, 768, 139),
    ("S", 8, 123, 701, 126),
    ("S", 9, 134, 649, 115),
)


def ceiling(row, cut=2, rho=Q(19, 20)):
    law, d, h10, b1000, u1000 = row
    D, H, b, u = 2*d, Q(h10, 10), Q(b1000, 1000), Q(u1000, 1000)
    require(0 < b <= 1 and 0 < u < 1 and 0 < rho < 1, "parameters")
    e = exp_bounds(b * H)[0]
    m = mgf_upper(law, b)
    z = mgf_upper(law, cut*b)
    ratios = []
    for k in range(D + 1):
        # Square to avoid any numerical square root.
        r2 = (2 * m**(D-k) / (e*u*(1-u)**(D-k)))**2 * (1+z**k)/2
        require(r2 < rho**2, "degree certificate")
        ratios.append(r2)
    worst = max(ratios)
    require(worst == max(ratios[0], ratios[-1]), "convexity endpoints")
    ppm = isqrt((10**12 * worst).__floor__()) + 1
    require(worst < Q(ppm, 10**6)**2 < rho**2, "display enclosure")
    return ppm


def components(n, edges):
    labels = list(range(n))
    for i, j in edges:
        a, b = labels[i], labels[j]
        if a != b:
            labels = [a if v == b else v for v in labels]
    return [tuple(i for i in range(n) if labels[i] == v)
            for v in sorted(set(labels))]


def subsets(edges):
    for size in range(len(edges)+1):
        yield from combinations(edges, size)


def graph_checks():
    """All connected labeled graphs on 1..5 vertices, including odd cycles."""
    count = trees = 0
    for n in range(1, 6):
        possible = list(combinations(range(n), 2))
        for edges in subsets(possible):
            if len(edges) < n-1 or len(components(n, edges)) != 1:
                continue
            deg = [sum(i in e for e in edges) for i in range(n)]
            tau = sum(len(components(n, t)) == 1
                      for t in combinations(edges, n-1))
            require(prod(k+1 for k in deg) <= 8**n * 2**(n-1) * tau,
                    "tree multiplicity")
            for z in (2, 7):
                total = sum(z**sum(s[i] != s[j] for i, j in edges)
                            for s in product((1, -1), repeat=n))
                require(total**2 <= 2**n * prod(1+z**k for k in deg),
                        "pattern inequality")
            count += 1
            trees += tau
    require(count == 772 and trees == 1+1+6+16*8+125*64, "graph coverage")
    return count, trees


def parent_check(denominator=1):
    # Unconditional independent open probabilities stand in for their caps.
    checked = 0
    for n in (2, 3, 4):
        edges = list(combinations(range(n), 2))
        for numerators in product((1, 3), repeat=len(edges)):
            p = dict(zip(edges, numerators))
            connected_mass = sum(
                prod(p[e] if e in chosen else 5-p[e] for e in edges)
                for chosen in subsets(edges) if len(components(n, chosen)) == 1)
            bound = prod(min(Q(1), Q(sum(p[e] for e in edges if i in e),
                                      5 * denominator)) for i in range(1, n))
            require(Q(connected_mass, 5**len(edges)) <= bound, "parent cap")
            checked += 1
    return checked


def edge_interpolation(change=0):
    # Threshold integral for integer heights. The formulas are homogeneous.
    count = 0
    for x, y, ss, aa in product(range(9), range(9), (-1, 1), (-1, 1)):
        actual = 0
        for level in range(1, 9):
            ix, iy = x >= level, y >= level
            new = aa if ix and iy else ss if not (ix or iy) else 0
            actual += ss - new
        coeff = max(x, y) * ss - (1+change)*min(x, y) * aa
        require(actual == coeff, "interpolation identity")
        require(coeff**2 <= 2*(x*x+y*y), "quadratic charge")
        count += 1
    return count


def pair_weights(s, t, edges, occupied, power):
    # beta = log(2), field one, bonds +/-1. Multiply every edge weight by 4
    # and every joint site weight by 4, keeping integers throughout.
    w = 2**(2*len(s)+sum(s)+sum(t))
    for i, j, J in edges:
        interaction = J*(s[i]*s[j]+t[i]*t[j])
        if s[i] != t[i] and s[j] != t[j]:
            if (i, j) in occupied:
                w *= (2**power-1) if interaction == 2 else 0
            # A closed disagreement edge has scaled weight one.
        else:
            if (i, j) in occupied:
                return 0
            w *= 2**(2+interaction)
    return w


def replica_checks(power=4):
    # Frustrated plaquette, plus all other sign patterns on that plaquette.
    spins = list(product((-1, 1), repeat=4))
    pairs = [(0, 1), (1, 2), (2, 3), (3, 0)]
    checked = swaps = 0
    for bonds in product((-1, 1), repeat=4):
        edges = [(i, j, J) for (i, j), J in zip(pairs, bonds)]
        for s, t in product(spins, repeat=2):
            direct = 2**(16 + sum(s) + sum(t) +
                         sum(J*(s[i]*s[j]+t[i]*t[j]) for i, j, J in edges))
            expanded = 0
            for occupied in subsets(pairs):
                weight = pair_weights(s, t, edges, occupied, power)
                if not weight:
                    continue
                expanded += weight
                for block in components(4, occupied):
                    if s[block[0]] == t[block[0]]:
                        continue
                    a, b = list(s), list(t)
                    for i in block:
                        a[i], b[i] = b[i], a[i]
                    require(weight == pair_weights(a, b, edges, occupied, power),
                            "cluster swap")
                    swaps += 1
            require(direct == expanded, "edge expansion")
            checked += 1
    return checked, swaps


def constants(tree_base=64, interval=256, tilt=2, high=8192):
    # Rational sufficient checks for constants in Sections 5 to 7.
    lo, hi = exp_bounds(1)
    require(lo > 2 and hi**2 < 8, "exp bounds")
    require(4*2*hi**2 <= tree_base, "tree constant")
    require(2*tree_base*Q(1, 1024) <= Q(1, 8), "animal decay")
    # pi < 4 suffices in the sinc integral.
    require(8**2 * 256 * 4 <= interval**2, "sinc integral")
    require(interval*2*4 <= 2048, "interval summation")
    require(-tilt + Q(tilt**2, 4) <= -1, "low variance tilt")
    require(2048 * hi**2 * 4 <= 2**17, "small internal energy")
    require(hi * 64*4 <= 1024 and hi*8 <= 1024, "large internal energy")
    require(Q(1, 2**62)+Q(2**17, 2**32) < Q(1, 2048), "constant slack")
    require(4*hi/high**2 + Q(6, high) < Q(1, 1024), "all-temperature bound")


def negative_controls():
    law, d, h, b, u = ROWS[0]
    tests = [
        ("lower field", "degree certificate",
         lambda: ceiling((law, d, h-10, b, u))),
        ("triple cut cost", "degree certificate",
         lambda: ceiling(ROWS[-1], cut=3)),
        ("overstate decay", "degree certificate",
         lambda: ceiling(ROWS[1], rho=Q(9, 10))),
        ("halve parent cap", "parent cap", lambda: parent_check(2)),
        ("drop minimum term", "interpolation identity",
         lambda: edge_interpolation(-1)),
        ("wrong open weight", "edge expansion", lambda: replica_checks(3)),
        ("smaller tree base", "tree constant", lambda: constants(tree_base=48)),
        ("narrow sinc bound", "sinc integral", lambda: constants(interval=128)),
        ("weaker tilt", "low variance tilt", lambda: constants(tilt=1)),
        ("halve uniform field", "all-temperature bound", lambda: constants(high=4096)),
    ]
    for name, expected, run in tests:
        try:
            run()
        except Failure as error:
            require(str(error) == expected, "unexpected failure in "+name)
            print("REJECT", name, "-", expected)
        else:
            raise Failure("mutation passed: "+name)
    return len(tests)


def main():
    print("PC-9111 | exact rational certificates and finite checks")
    degrees = 0
    for row in ROWS:
        ppm = ceiling(row)
        law, d, h, b, u = row
        print(f"{law} d={d} H={h}/10 b={b}/1000 u={u}/1000 "
              f"max ratio < {ppm}/1000000")
        degrees += 2*d+1
    print("PASS", degrees, "degree inequalities below 19/20")
    print("PASS connected graphs and spanning trees:", *graph_checks())
    print("PASS parent cap examples:", parent_check())
    print("PASS interpolation examples:", edge_interpolation())
    print("PASS plaquette weights and cluster swaps:", *replica_checks())
    constants()
    print("PASS rational bounds on proof constants")
    print("PASS negative controls rejected:", negative_controls())
    print("PASS finite checks only | asymptotic argument in proof.md")


if __name__ == "__main__":
    main()
