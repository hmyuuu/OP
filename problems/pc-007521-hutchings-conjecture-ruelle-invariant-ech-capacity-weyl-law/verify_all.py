"""Offline arithmetic checks for PC-7521. No numerical ECH oracle is used."""
from fractions import Fraction as F
from math import comb, gcd, isqrt

HALF = F(1, 2)


class Failure(Exception):
    pass


def check(ok, label):
    if not ok:
        raise Failure(label)


def floor(x):
    return x.numerator // x.denominator


def ceil(x):
    return -floor(-x)


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def mul(c, a):
    return (c * a[0], c * a[1])


def det(a, b):
    return a[0] * b[1] - a[1] * b[0]


def sides(poly):
    return zip(poly, poly[1:] + poly[:1])


def area(poly):
    return HALF * sum(det(a, b) for a, b in sides(poly))


def orient(a, b, z):
    return det(sub(b, a), sub(z, a))


def mixed(T, P, factor=1):
    # Outward support evaluated on (dy, -dx) for each CCW edge.
    return factor * sum(max(det(v, sub(b, a)) for v in T)
                        for a, b in sides(P))


def inside(poly, z):
    return all(orient(a, b, z) >= 0 for a, b in sides(poly))


def containment_test(factor=1):
    triangles = [
        [(0, 0), (1, 0), (0, 1)],
        [(2, -3), (5, 1), (0, 4)],
        [(-1, 2), (6, 3), (12, 4)],  # twice area 1
        [(F(2, 5), 0), (F(4, 3), F(5, 7)), (0, F(1, 2))],
    ]
    polys = [[(4, -2)], [(-1, -1), (2, 4)],
             [(-2, -1), (2, -2), (3, 1), (0, 4), (-2, 2)],
             [(0, 0), (3, 0), (3, 4), (0, 4)]]
    cases = 0
    for T in triangles:
        check(area(T) > 0, "orientation")
        for P in polys:
            L = mixed(T, P, factor)
            check(L == mixed(P, T), "mixed symmetry")
            lam = L / (2 * area(T))
            # Solve two supporting-line equations, then test all three.
            equations = []
            for a, b in sides(T):
                dx, dy = sub(b, a)
                rhs = max(dy*x - dx*y for x, y in P) - lam * det(a, b)
                equations.append(((dy, -dx), rhs))
            (u, c), (v, d) = equations[:2]
            z = ((v[1]*c - u[1]*d)/det(u, v), (u[0]*d - v[0]*c)/det(u, v))
            K = [add(z, mul(lam, a)) for a in T]
            check(all(min(orient(a, b, p) for p in P) == 0
                      for a, b in sides(K)), "three supports")
            check(all(inside(K, p) for p in P), "containment")
            if not lam:
                check(P == [z], "point case")
            cases += 1
    return cases


def psi(x, closed=True):
    if not closed and x == floor(x):
        return -HALF
    return HALF - (x - floor(x))


def block_test(closed=True):
    cases = 0
    for q in range(1, 18):
        for p in range(-q, q + 1):
            if gcd(p, q) != 1:
                continue
            for c in (F(0), F(3, 11), -F(1, q), F(13, 17)):
                total = sum(psi(c + F(i*p, q), closed) for i in range(q))
                check(total == psi(q*c), "sawtooth endpoint")
                for sign in (-1, 1):
                    Q = 3*q + 5
                    slope = F(p, q) + F(sign, q*Q)
                    value = sum(psi(c + i*slope, closed) for i in range(q))
                    check(value <= HALF + F(2*q, Q), "block inequality")
                    cases += 1
    return cases


def chart(T):
    for j in range(4):
        R = [(y-j*x, x) for x, y in T]
        if all(abs(y-v) <= 3*abs(x-u) and x != u
               for (x, y), (u, v) in sides(R)):
            return R
    raise Failure("four charts")


def columns(T):
    R = chart(T)
    total = F(0)
    integral_sum = F(0)
    for n in range(ceil(min(x for x, y in R)), floor(max(x for x, y in R))+1):
        ys = [y + F(n-x, u-x)*(v-y) for (x, y), (u, v) in sides(R)
              if min(x, u) <= n <= max(x, u)]
        l, u = min(ys), max(ys)
        count = u-l+psi(u)+psi(-l)
        check(count == floor(u)-ceil(l)+1, "closed column")
        total += count
        integral_sum += u-l
    check(abs(integral_sum - abs(area(T))) <= 18, "trapezoid error")
    return total


def column_test():
    cases = 0
    for T in ([(0, 0), (1, 0), (0, 1)], [(0, 0), (3, 1), (-1, 2)],
              [(2, 1), (3, 1), (10, 2)], [(0, 3), (0, 0), (1, 4)]):
        for z in ((0, 0), (F(2, 7), F(-1, 3)), (F(-3, 2), 1)):
            for lam in (F(1, 7), F(1), F(5, 2), F(7)):
                K = [add(z, mul(lam, v)) for v in T]
                brute = sum(inside(K, (x, y))
                            for x in range(ceil(min(x for x, y in K)),
                                           floor(max(x for x, y in K))+1)
                            for y in range(ceil(min(y for x, y in K)),
                                           floor(max(y for x, y in K))+1))
                check(brute == columns(K), "independent lattice count")
                cases += 1
    return cases


def simplex_test(coefficient=HALF):
    # Exact rational slopes. The O(1) allowance is 26 + sum(q)/2.
    for d in (1, 2, 17, 257):
        T = [(0, 0), (d, 0), (0, d)]
        R = chart(T)
        main = 0
        qs = 0
        for (x, y), (u, v) in sides(R):
            q = F(y-v, x-u).denominator
            qs += q
            main += F(abs(x-u), q)
        count = columns(T)
        check(main == 3*d and count == (d+1)*(d+2)//2, "simplex count")
        check(count <= area(T)+coefficient*main+26+HALF*qs, "boundary half")
    return 4


def farey_test():
    cases = 0
    for Q in (7, 19, 53, 101):
        d = 1
        while d <= Q:
            vals = sorted(F(p, q) for q in range(d, min(2*d, Q+1))
                          for p in range(-2*q, 2*q+1) if gcd(p, q) == 1)
            check(all(b-a >= F(1, 4*d*d) for a, b in zip(vals, vals[1:])),
                  "Farey separation")
            for lo in (F(-1), F(1, 29), F(2, 3)):
                for width in (F(1, Q*Q), F(3, Q), F(1, 2)):
                    hits = sum(lo-F(1, a.denominator*Q) <= a <=
                               lo+width+F(1, a.denominator*Q) for a in vals)
                    check(hits <= 1 + 4*d*d*(width + F(2, d*Q)), "arc count")
                    cases += 1
            d *= 2
    return cases


# Exact univariate polynomials stored in ascending degree order.
def plus(*polys):
    return [sum(p[i] for p in polys if i < len(p))
            for i in range(max(map(len, polys)))]


def scale(a, p):
    return [a*x for x in p]


def times(p, q):
    result = [F(0)]*(len(p)+len(q)-1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            result[i+j] += x*y
    return result


def derivative(p):
    return [i*p[i] for i in range(1, len(p))]


def value(p, x):
    out = 0
    for a in reversed(p):
        out = a + x*out
    return out


def integral(p):
    return sum(F(x, i+1) for i, x in enumerate(p))


def bernstein(p, a, b):
    # p(a+(b-a)t) in the Bernstein basis of degree len(p)-1.
    n = len(p)-1
    local = [sum(p[j]*comb(j, i)*a**(j-i) for j in range(i, n+1))*(b-a)**i
             for i in range(n+1)]
    return [sum(local[i]*F(comb(k, i), comb(n, i)) for i in range(k+1))
            for k in range(n+1)]


RADIUS = [1, 1, -3, 2]
XP = times(RADIUS, [1, -1])
YP = times(RADIUS, [0, 1])
VOL = HALF*integral(times(RADIUS, RADIUS))


def dynamics_test(rotation_sign=-1):
    graph = [1, -F(3, 2), F(3, 2), -1]
    fp = derivative(graph)
    check(value(graph, 0) == 1 and value(graph, 1) == 0 and
          integral(graph) == HALF, "example volume")
    check(plus(fp, scale(3, times([-HALF, 1], [-HALF, 1])), [F(3, 4)])
          == [0, 0, 0], "example slope")
    check(derivative(fp) == [3, -6], "simple inflection")
    dx, dy = derivative(XP), derivative(YP)
    delta = plus(times(XP, dy), scale(-1, times(YP, dx)))
    check(not any(plus(delta, scale(-1, times(RADIUS, RADIUS)))), "Delta=r^2")
    check(min(bernstein(RADIUS, 0, 1)) > 0, "radial positivity")
    check(integral(plus(dy, scale(rotation_sign, dx))) == 2, "rotation sign")
    dr = derivative(RADIUS)
    curvature = plus(scale(2, times(dr, dr)),
                     scale(-1, times(RADIUS, derivative(dr))))
    actual = plus(times(dx, derivative(dy)), scale(-1, times(dy, derivative(dx))))
    check(not any(plus(actual, scale(-1, curvature))), "curvature identity")
    check(value(curvature, 0)*value(curvature, 1) < 0, "mixed radial example")
    return VOL



def radial(s, r):
    return (r*(1-s), r*s)


def signed_chord(a, b):
    # det(b-a, gamma(s)-a) as a polynomial.
    dx, dy = sub(b, a)
    return plus(scale(dx, YP), scale(-dy, XP), [det(a, b)])


def edge_cost(x, y, t):
    """Minimize a valid bound among reduced approximants with q<=128."""
    # Convert differences to a common positive denominator for the search.
    D = x.denominator*y.denominator // gcd(x.denominator, y.denominator)
    X, Y = abs(int(x*D)), int(y*D)
    check(X > 0, "nonvertical")
    best_a, best_b = None, None
    for q in range(1, 129):
        p = (2*q*Y+X)//(2*X)
        rem = abs(q*Y-p*X)
        if q*rem > X or gcd(p, q) != 1:
            continue
        # |X|/(2Dq) + 2*rem/D + q/t, taking 1/Q=rem/X.
        a = (X+4*q*rem)*t + 2*q*q*D
        b = 2*q*D*t
        if best_a is None or a*best_b < b*best_a:
            best_a, best_b = a, b
    return F(best_a, best_b)


def triangle_lower(T, t, units):
    A = abs(area(T))
    n = floor(t*t*A)
    R = chart(T)
    loss = F(52, t) + sum(edge_cost(x-u, y-v, t) for (x, y), (u, v) in sides(R))
    # Round downward and use nonnegativity as well.
    return n, max(0, floor(units*(2*t*A-loss)))


def mesh_test(shift=1):
    N = 2
    t, B, units = N**16, 2, 10**8
    h, g = F(1, N**7), F(1, N**9)
    nodes = [F(0)] + [F(i*N+1, N**8) for i in range(1, N**7)] + [F(1)]
    for s in nodes[1:-1]:
        check(s.denominator == N**8, "radial denominator")
    stats = []
    for sign in (-1, 1):
        total_area, index, count, lower = F(0), 0, 0, 0
        U = VOL if sign < 0 else HALF*B*B-VOL
        for left, right in zip(nodes, nodes[1:]):
            params = [left+(right-left)*F(j, N*N) for j in range(N*N+1)]
            chain = [radial(s, value(RADIUS, s)+sign*shift*16*g*g) for s in params]
            for a, b, s0, s1 in zip(chain, chain[1:], params, params[1:]):
                coeffs = bernstein(signed_chord(a, b), s0, s1)
                check(all(sign*c > 0 for c in coeffs), "chord side")
                check(det(a, b) > 0, "radial ordering")
            # Order boundary counterclockwise, in both complementary regions.
            if sign < 0:
                poly = [(F(0), F(0))] + chain
            else:
                poly = [radial(left, B), radial(right, B)] + list(reversed(chain))
            mid = HALF*(left+right)
            z = radial(mid, value(RADIUS, mid)+sign*h)
            sector_area = F(0)
            for a, b in sides(poly):
                twice = orient(a, b, z)
                check(twice > 0, "visibility")
                sector_area += HALF*twice
                n, lo = triangle_lower([a, b, z], t, units)
                count += 1
                index += n
                lower += lo
            check(sector_area == area(poly), "fan area")
            total_area += sector_area
        check(0 < U-total_area < 64*g*g, "discarded area")
        check(0 <= t*t*total_area-index < count and index <= t*t*U,
              "allocation floors")
        stats.append((count, index, F(lower, units)))
    k = ceil(t*t*VOL)
    d = B*t
    ell = d*(d+3)//2-k
    check(stats[0][1] <= k and stats[1][1] <= ell, "index budgets")
    lower, upper = stats[0][2], d*B-stats[1][2]
    check(0 < lower <= upper < d*B, "finite sandwich")
    root = isqrt(floor(4*k*VOL*units*units))
    check(root*root <= 4*k*VOL*units*units < (root+1)**2, "root enclosure")
    lo, hi = lower-F(root+1, units), upper-F(root, units)
    return (stats[0][0], stats[1][0], k, ell, floor(1000*lo), ceil(1000*hi))


def rate_test(short_Q=6):
    # Powers of N. The short-edge exclusion bound uses the number per sector.
    t, h, g, qrad, qlong, qshort, boundary = 16, 7, 9, 8, 8, 3, 6
    terms = {
        "area": t-2*g,
        "triangles": g-t,
        "radial": max(h-qrad, h+qrad-t),
        "long": max(h-qlong, h+qlong-t),
        "long window": h-qlong,
        "short union": g-h+qshort-short_Q,
        "short count": g-h-qshort,
        "short remainder": g+short_Q-t,
        "short width": g-h-short_Q,
        "chord remainder": g+boundary-t,
        "chord width": -boundary,
    }
    check(max(terms.values()) <= -1, "mesh powers")
    for eta in (F(1), HALF, F(1, 3), F(1, 7)):
        D = 2*eta
        check(max(2*D-min(g, boundary)*eta, -D) == -2*eta,
              "angular powers")
    return len(terms)


def ball_test(last_shift=0):
    # Enumerate the unit ball spectrum by total degrees without index formulas.
    spec = sorted(x+y for x in range(100) for y in range(100-x))
    for d in range(1, 99):
        start, end = d*(d+1)//2, d*(d+3)//2 + last_shift
        check(spec[start-1] < spec[start] == spec[end] < spec[end+1],
              "plateau endpoint")
        check((F(d)+F(3, 2))**2-2*end == F(9, 4), "ball correction")
    # A rational-square model of the Cauchy difference after squaring once.
    for a, b, x, y in ((1, 3, 5, 17), (7, 8, 30, 29), (4, 5, 12, 15)):
        check((a*a+b*b)*(x*x+y*y)-(a*x+b*y)**2 == (a*y-b*x)**2,
              "Cauchy difference")
    return 98


def negative(label, function, value, expected):
    try:
        function(value)
    except Failure as error:
        check(str(error) == expected, "unexpected failure in " + label)
        print("REJECTED", label, "-", expected)
    else:
        raise Failure("mutation survived: " + label)


def main():
    print("PC-7521 | Partial Result | exact finite checks")
    print("PASS mixed lengths and three supporting lines:", containment_test())
    print("PASS perturbed rational blocks:", block_test())
    print("PASS closed column counts versus enumeration:", column_test())
    print("PASS sharp simplex boundary checks:", simplex_test())
    print("PASS Farey blocks and interval counts:", farey_test())
    print("PASS graph and radial identities; radial area =", dynamics_test())
    print("PASS mesh exponents:", rate_test())
    print("PASS ball plateaus:", ball_test())
    ni, no, k, ell, lo, hi = mesh_test()
    print("PASS Bernstein arc signs, visibility, areas and floors")
    print("Triangles inside =", ni, "outside =", no)
    print("Budgets k =", k, "ell =", ell)
    print("Finite radial example, using the ECH inputs and triangle bound:")
    print(str(lo)+"/1000 <= e_k <= "+str(hi)+"/1000")
    mutations = [
        ("double action", containment_test, 2, "mixed symmetry"),
        ("drop closed endpoints", block_test, False, "sawtooth endpoint"),
        ("quarter perimeter", simplex_test, F(1, 4), "boundary half"),
        ("reverse second frequency", dynamics_test, 1, "rotation sign"),
        ("swap inward and outward offsets", mesh_test, -1, "chord side"),
        ("undersize short-edge Q", rate_test, 4, "mesh powers"),
        ("advance terminal index", ball_test, 1, "plateau endpoint"),
    ]
    for mutation in mutations:
        negative(*mutation)
    print("PASS", len(mutations), "negative controls")
    print("Finite arithmetic only. See proof.md for ECH inputs and limits.")


if __name__ == "__main__":
    main()

