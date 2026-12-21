"""Check the new local inequalities and final interval using exact arithmetic."""
import sys

if not __debug__ or sys.flags.optimize:
    raise SystemExit("REFUSED: run without -O or -OO")

import os
from fractions import Fraction as Q
from itertools import product, combinations, permutations
from functools import lru_cache

for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[var] = "1"


class Failure(Exception):
    pass


def require(ok, why):
    if not ok:
        raise Failure(why)


def reject(label, fn):
    try:
        fn()
    except Failure as e:
        print("EXPECTED REJECTION |", label, "|", e)
        return
    raise Failure("mutant passed: " + label)


SCALE = 10**12
NUM, DEN = 187, 877
PANELS = 7
W = dict(S=1127558275, A=544046375, U=544046375, T=94806903, Z=0)
OMEGA = dict(S=998874, A=999457, U=999457, T=999906, Z=1000000)
U = Q(1182583, 250000)
SIGNS = (-1, 1)
PAIRS = tuple(product(SIGNS, repeat=2))
MARKS = tuple(product((0, 1), repeat=2))
BOTH = (1, 1)
ALL = tuple(product(MARKS, repeat=5))


def orbit(h):
    o, ring = h[0], h[1:]
    for reverse_axis in (False, True):
        for turn in range(4):
            for flip in (-1, 1):
                a = (o,) + tuple(ring[(turn+flip*j) % 4] for j in range(4))
                yield tuple(p[::-1] for p in a) if reverse_axis else a


REP = {h: min(orbit(h)) for h in ALL}
REPS = sorted(set(REP.values()))


def contract(k, steps):
    """Four-ray transfer around the axial bond. E,N use one common scale."""
    D, u, s = DEN*steps, NUM*steps, NUM*k
    states = tuple(product(PAIRS, repeat=2))

    def edge(x, y, a=1, b=1):
        return D + (s if a*b else u)*x*y

    def rung(x, a=BOTH):
        return edge(x[0], x[1], a[0], a[1])

    def links(x, y, a=BOTH, b=BOTH):
        return edge(x[0], y[0], a[0], b[0])*edge(x[1], y[1], a[1], b[1])

    def column(x, a=BOTH):
        return rung(x[0], a)*links(x[0], x[1], a)

    def adjacent(x, y, a=BOTH, b=BOTH):
        return links(x[0], y[0], a, b)*links(x[1], y[1])

    # Integrate an unmarked outer column (all marks one) once per ray.
    # C[x,y] connects marked column x to unmarked column y.
    C = {a: [[adjacent(x, y, a) for y in states] for x in states] for a in MARKS}
    weights = [column(x) for x in states]
    W = {a: [[c*v for c, v in zip(row, weights)] for row in C[a]] for a in MARKS}
    radial = {a: [sum(row) for row in W[a]] for a in MARKS}
    ray = {a: [column(x, a)*cost for x, cost in zip(states, radial[a])] for a in MARKS}

    # Each corner extends through a square of columns. Condition on
    # its inner column y and diagonally opposite outer column z.
    # The other two columns are now independent, giving a square.
    branch = [[sum(i*j for i, j in zip(row, other)) for other in C[BOTH]]
              for row in W[BOTH]]
    square = [sum(v*x*x for x, v in zip(row, weights)) for row in branch]
    corner = {a: [[c*v for c, v in zip(row, square)] for row in W[a]] for a in MARKS}

    @lru_cache(None)
    def bridge(a, b):
        # The corner between consecutive rays.
        return [[sum(i*j for i, j in zip(x, y)) for y in C[b]] for x in corner[a]]

    @lru_cache(None)
    def diag(hubs, axis, o, a):
        return [links(x[0], hubs, a)*links(x[1], axis, BOTH, o)*cost
                for x, cost in zip(states, ray[a])]

    @lru_cache(None)
    def arc(hubs, axis, o, a, b, c):
        # Keep the two end columns. Sum the middle column.
        d = diag(hubs, axis, o, b)
        left = [[i*j for i, j in zip(row, d)] for row in bridge(a, b)]
        right = bridge(c, b)
        return [[sum(i*j for i, j in zip(row, other)) for other in right]
                for row in left]

    def total(hubs, h):
        o, a, b, c, d = h
        ans = 0
        for axis in PAIRS:
            left = arc(hubs, axis, o, a, b, c)
            right = arc(hubs, axis, o, a, d, c)
            da, dc = diag(hubs, axis, o, a), diag(hubs, axis, o, c)
            ans += links(hubs, axis, BOTH, o) * sum(
                x * sum(y*i*j for y, i, j in zip(dc, lrow, rrow))
                for x, lrow, rrow in zip(da, left, right))
        return ans

    result = {}
    for h in REPS:
        pos, neg = total((1, 1), h), total((1, -1), h)
        require(pos >= neg > 0, "invalid spin sum")
        result[h] = (pos+neg, pos-neg)
    for func in (arc, diag, bridge):
        func.cache_clear()
    return result


def zero_panel_audit(first, D):
    # At s=0 enumerate all spins with mark zero, and the right hub.
    # Spins with mark one remaining after this step are independent.
    directions = ((1, 0), (0, 1), (-1, 0), (0, -1))
    center = (0, 0)
    pairs = [(center, x) for x in directions]
    for i, (a, b) in enumerate(directions):
        c, d = directions[(i+1) % 4]
        pairs.extend([((a, b), (2*a, 2*b)), ((a, b), (a+c, b+d)),
                      ((c, d), (a+c, b+d))])
    axial = [((0, 0, t), (0, 0, t+1)) for t in (-1, 1)]
    axial.extend([((*x, t), (*x, t+1)) for x in directions for t in (-1, 0, 1)])
    cross = [((*x, t), (*y, t)) for x, y in pairs for t in (-1, 0, 1, 2)]
    marked_sites = [(0, 0, -1), (0, 0, 2)] + [(*x, t) for x in directions for t in (0, 1)]
    left, right = (0, 0, 0), (0, 0, 1)
    A = NUM*(D//DEN)
    for h in REPS:
        free = [v for v, m in zip(marked_sites, sum(h, ())) if m == 0]
        active = [(x,y) for x,y in axial+cross if x in free or y in free]
        direct, rest = [], {}
        fixed = set(free) | {left, right}
        for x, y in active:
            if x not in fixed:
                x,y = y,x
            if y in fixed:
                direct.append((x,y))
            else:
                rest.setdefault(y, []).append(x)
        even = odd = 0
        for spins in product(SIGNS, repeat=len(free)+1):
            values = dict(zip(free+[right], spins))
            values[left] = 1
            term = 1
            for x,y in direct:
                term *= D + A*values[x]*values[y]
            for near in rest.values():
                a = b = 1
                for x in near:
                    a *= D + A*values[x]
                    b *= D - A*values[x]
                term *= a+b
            even += term
            odd += spins[-1]*term
        scale = D**(202-len(active)) * 2**(100-len(fixed)-len(rest))
        require((scale*even, scale*odd) == first[h], "independent zero panel")
    print("PASS | independent s=0 contractions |", len(first))


def panel_table(panels=PANELS):
    # Lower numerator quadrature at local coordinates -2/3,0,2/3.
    # Upper Simpson quadrature on N*(E+s*N). Cauchy-Schwarz combines them.
    steps = 6*panels
    D = DEN*steps
    lower = {h: 0 for h in REPS}
    for i in range(panels):
        base = 6*i
        if i == 0:
            end = contract(0, steps)
        start = end
        lo, mid, hi, end = (contract(base+j, steps) for j in (1, 3, 5, 6))
        if i == 0:
            zero_panel_audit(start, D)
            require(start[(BOTH,)*5] == (2**99 * D**202, 0), "s=0 scale")
        if i+1 == panels:
            require(len(set(end.values())) == 1, "s=u depends on marks")
        for h in REPS:
            def nd(tab, j):
                e, n = tab[h]
                return n*(D*e+NUM*(base+j)*n)
            a = 3*lo[h][1] + 2*mid[h][1] + 3*hi[h][1]
            b = nd(start, 0) + 4*nd(mid, 3) + nd(end, 6)
            require(b > 0, "bad panel denominator")
            lower[h] += SCALE*NUM*6*D*a*a // (DEN*panels*64*b)
    return {h: lower[REP[h]] for h in ALL}


def kind(x, y):
    # Index zero is opposite axial, the others go around the square.
    if x == 0 or y == 0:
        return "S" if x == y else "A"
    return "U" if x == y else "Z" if (x-y) % 4 == 2 else "T"


def patterns():
    for h in ALL:
        a, b = zip(*h)
        i = 5*a[0] + sum(a[1:])
        j = 5*b[0] + sum(b[1:])
        shapes = [kind(x, y) for x in range(5) if a[x] for y in range(5) if b[y]]
        yield h, i, j, shapes, sum(a) >= 2 and sum(b) >= 2


def vertices():
    for n in range(2, 7):
        for dirs in combinations(range(6), n):
            t = {d: n-1+4*int((d ^ 1) in dirs) for d in dirs}
            for pair in combinations(dirs, 2):
                yield tuple(t[d] for d in pair), tuple(t[d] for d in dirs if d not in pair)


# Qiu's archived fixed point data. The arrays are absolute multiplier
# numerators grouped by row family, plus the high caps in units of 1e-9.
# https://doi.org/10.5281/zenodo.24487984 (CC BY 4.0, see proof.md)
NUMERATORS = (
    [1071539252911451797928, 1087460036860345832607, 937304795833293610548, 667005249193396296351,
     249497332456719654503, 1230554568412735373227, 361875961310916092775, 775096905648652181889,
     121916839247414678439, 75642483353275192004, 234131349585700043736, 370897918353975261865,
     78280668373021940763, 60793934412474612076, 301047915289739310000, 74039631270959822405,
     182198706002670076776, 981261297430622096980, 2738351191833421437434, 435598266971820064000,
     143100613328456000000, 145985772119230997758, 658942012596907784290, 1325280627583113468365,
     106551232015505054869, 701239137369656161003, 4279795277116947353605, 1446704360004574953485,
     1192618810470281680311, 143100613328456000000, 1081256607384980598950, 786159173348971810570,
     1371261627219929620000, 5366272999817100000000, 352921887621304610000, 143100613328456000000,
     5273143764615700813252, 566678428780685760000, 501505758700973722780, 4118793403126284820000,
     2366489079434415705098, 347203247248742853157, 1884456201769104950000, 859176082424049824000,
     11700872074874529638, 110103633191077310841, 90511137930248420000, 4267349727337888205,
     118921761298026760416, 337562254840001449468, 552287408275849586018, 607894571520350980089,
     320792848478916338595, 153030740526427549037, 128042010574865912721, 70945474034418614659,
     105501714229777492508, 26999204130943112831, 21137767233856222957, 100113672049157801139,
     28262567895713386627, 66690001657986988302, 413458187267058003105, 8852257603228286331,
     298140915767855056645, 436897709978725774765, 1074884122422544460586, 347124631349295532642,
     88663798450061383325, 36294966310029616420, 229780965727478318937, 46315461545318085421,
     143100613328456000000, 12777024462257850872, 50195294811762514778, 457208802856960173467,
     15854099063082974183, 89437883330285000000, 399794064215200387432, 21884215808130781567,
     10996548743648535263, 17505265489973363739, 338202308108266301042, 271423494632132339735,
     1165873949791953231963, 83451948899602353406, 25964783459921702578, 74093401326417989747,
     158392380643888140274, 89437883330285000000, 49930558677104871178, 89437883330285000000,
     177444760527285440000, 36625278300745024982, 580358257124856173719, 179892478630692013823,
     83238013482676311686, 16667787038045241056, 800842333755918027476, 361761069405990008664,
     2383984667745412732, 139701973761905170000, 89437883330285000000, 29290334388215023676],
    [1166120088043, 166851097822804293073224, 70150738107922225172013, 121577305835288807506303,
     10128584655796641629413],
    [101981242378554148281, 649279376220400451631, 17898201886596637858, 204135761712272390721],
    [134425138645418355, 294823038609951474, 3983295009880903045, 1503593919395419306,
     354495994367917626, 495396435766448615, 222593004032413308],
)
MULT_DEN = 17887576666057000 * 10**6
RADIUS = Q("27212378958299176613404234000821344256713731569716387436574616390958823842883452838041257028899535607/501925455931029405206488222255434576483270601669908830627360878101372379176294678528000000000000000000000000000")
BASE = Q(3775, 2386)
TARGET = BASE-Q(12, 10**10)
CAP = {0:12867,1:-29557,3:-360,6:-14779,7:-338,15:-402,22:-10316,23:602,24:51,25:-27,27:-359,30:-3019,60:-271,105:-27142}


def corner_classes():
    def move(x, p, t):
        return sum(((x >> i) & 1) << (t ^ sum(((i >> j) & 1) << p[j]
                   for j in range(3))) for i in range(8))
    cls = {}
    for x in CAP:
        orb = {move(x, p, t) ^ u for p in permutations(range(3))
               for t in range(8) for u in (0, 255)}
        require(x == min(orb), "incorrect source representative")
        for b in orb:
            cls[b] = x
    require(len(cls) == 256, "incomplete corner partition")
    return cls


# Directed source-class inequalities, in the same units as CAP.
FLOW = [(0, 1, 378138), (3, 1, 41021), (6, 22, 52080), (7, 3, 2683),
        (7, 6, 60850), (7, 15, 204), (22, 105, 53548), (23, 22, 110838),
        (24, 1, 47866), (25, 6, 288663), (25, 30, 63627), (27, 7, 3029),
        (60, 25, 8300)]


def corner_odds(r):
    z = 1/r
    F = lambda x: (z+x)/(1+z*x)
    l = F(z**5)
    a = F(z**4 * F(l*l*z**3))
    inner = (a**3+z**3)/(1+z**3*a**3)
    p = z**6/(1+z**6)
    b = [F(z**(4-2*k)*F(l**5)) for k in range(5)]
    prob = [p**k*(1-p)**(9-k) for k in range(10)]
    odds = Q(0)
    for bits in product(range(2), repeat=9):
        t = [bits[2*i]+bits[2*i+1]+bits[6+i]+bits[6+((i+1)%3)] for i in range(3)]
        x = b[t[0]]*b[t[1]]*b[t[2]]
        odds += prob[sum(bits)]*((x-z**3)/(1-z**3*x))
    return odds*inner


def cap_test(ratio):
    cls = corner_classes()
    sizes = {x: list(cls.values()).count(x) for x in CAP}
    cost = {x: Q(CAP[x]) for x in CAP}
    for x, y, w in FLOW:
        require(w >= 0 and any(cls[x ^ (1 << i)] == y for i in range(8)), "illegal flow")
        cost[x] -= ratio*w/sizes[x]
        cost[y] += Q(w, sizes[y])
    require(max(cost.values()) < -367, "cap exceeds -367 nano-units")
    return max(cost.values())


def slope():
    # y = log r. Bound the conditional standard deviation of H_I/2.
    lo, hi = Q(1582, 1000), Q(1583, 1000)
    require(lo < TARGET < BASE < hi, "slope interval")
    def mean(h, r):
        return Q(h, 2)*(r**h-1)/(r**h+1)
    for h in (0, 2, 4, 6):
        require(h*h*lo**h/(1+lo**h)**2 < Q(204, 100), "variance")
        if h >= 2:
            require(mean(h, hi)-mean(h-2, lo) < Q(6, 5), "mean gap")
    sd = Q(51, 10)
    require(6*Q(204, 100) + 9*Q(6, 5)**2 < sd**2, "energy spread")
    require(3+4/(lo**2-1) < 6 and 8*lo**2/(lo**2-1)**2 < 9, "reflection factors")
    require([len(g) for g in NUMERATORS] == [104, 5, 4, 7], "row coverage")
    tr, spec, refl, delete = (Q(sum(g), MULT_DEN) for g in NUMERATORS)
    require(144*tr+228*spec+57792*refl+14208*delete < 8326, "baseline row totals")
    jac = (2*sd*tr + (sd + Q(84, 1000)*(9+2*sd))*spec
           + 112*(6*sd+9)*refl + 32*(2*36+75)*delete)
    require(jac < 420, "row slope")
    require(18+24*6+8*6+12*6+6*(2*6+16) <= 468, "field slope")
    dy = (BASE-TARGET)/TARGET
    require(Q(71, 1000) + jac*dy < Q(72, 1000), "residual range")
    return jac + 468*Q(72, 1000)


def star_geometry():
    # Test one corner. All others are its images under coordinate reflections.
    z = (1, 1, 1)
    def move(x, i, d):
        return tuple(a + d*(i == j) for j, a in enumerate(x))
    def near(x):
        return {move(x, i, s) for i in range(3) for s in SIGNS}
    corners = set(product(SIGNS, repeat=3))
    out = {x: {move(x, i, x[i]) for i in range(3)} for x in corners}
    first = near(z)
    second = {move(z, i, 2*d) for i in range(3) for d in SIGNS}
    # Bonds to an outer neighbor of a corner have been replaced by columns.
    def adj(x):
        return {y for y in near(x) if y not in out.get(x, ()) and x not in out.get(y, ())}
    leaves = {y for x in second for y in adj(x) if y not in first}
    core = first | second | leaves | {z}
    special = set().union(*(out[x] for x in corners if x != z))
    require(len(core) == 34 and len(leaves) == 21, "wrong star size")
    require(core.isdisjoint(special), "another source touches star")
    for x in leaves:
        require(len(adj(x)) == 6 and len(adj(x) & core) == 1, "illegal leaf")
    for x in second:
        require(len(adj(x) & leaves) == (2 if x in corners else 5), "leaf count")
        require(len(adj(x) & first) == 1, "arm count")
    for x in first:
        require(len(adj(x) - core) == 4, "fixed neighbor count")
    groups = [adj(x) - core for x in out[z]]
    nine = set().union(*groups)
    require(len(nine) == 9 and nine.isdisjoint(special | out[z] | corners), "biased site")
    require(all(len(adj(y)) == 6 and not adj(y) & nine for y in nine), "site interaction")
    require(all(len(a & b) == 1 for a, b in combinations(groups, 2)), "shared pair")
    require(not set.intersection(*groups), "triple overlap")
    print("PASS | star sites, leaves, favorable exterior sites | 34 21 9")


def upper():
    star_geometry()
    beta = corner_odds(TARGET)
    require(beta > Q(7, 100), "source odds")
    cap = cap_test(Q(7, 100))
    rate = slope()
    require(rate < 454 and RADIUS < Q(1, 10**10), "sensitivity or input radius")
    loss = RADIUS+rate*(BASE-TARGET)/TARGET
    require(cap/10**9+loss < -Q(2, 10**8), "ordered sign margin")
    print("PASS | source odds floor(10^9 b), worst cap in nano-units |",
          10**9*beta//1, cap)
    print("PASS | log-r slope upper 454, ordered residual strictly below -2e-8")
    reject("weaker source odds with same flow", lambda: cap_test(Q(5, 100)))
    reject("doubled displacement with same budget", lambda: require(
        cap/10**9+2*loss < 0, "budget exhausted"))
    return TARGET


P = (0, 4457490847, 2907193683, 1458974468, 0,
     4457490847, 2907193683, 1649525419, 861351935, 87879025)
C = (0, 0, 2498223577, 2205594677, 1162792184,
     0, 2498223577, 2396145628, 2024144119, 1495392586)
GAMMA, THETA = 8914981680, 1204741502
BUDGET = (0, 1000, 2000, 3289, 4578)
R_LO = Q(154204179, 10**8)
OLD_LO = Q(275442362401406827838944754146320499627,
           178669509598593172161055245853679500373)
OLD_HI = Q(18874999999514449, 11930000000000000)


def geometry():
    sides = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    links = set()
    cols = {(0, 0)}
    def link(a, b):
        require(sum(abs(x-y) for x,y in zip(a,b)) == 1, "non-neighbor link")
        cols.update((a, b))
        links.add(tuple(sorted((a, b))))
    for i, u in enumerate(sides):
        v = sides[(i+1) % 4]
        def at(x, y):
            return (x*u[0]+y*v[0], x*u[1]+y*v[1])
        link((0, 0), u)
        link(u, at(2, 0))
        link(u, at(1, 1))
        link(v, at(1, 1))
        for a in (at(2, 1), at(1, 2)):
            link(at(1, 1), a)
            link(a, at(2, 2))
    require(cols == set(product(range(-2, 3), repeat=2)), "missing column")
    require(3*len(cols)-1 + 4*len(links) == 202, "edge count")
    require(len(REPS) == 123 and len(ALL) == 1024, "orbit count")
    require(all(h in set(orbit(REP[h])) for h in ALL), "wrong orbit")
    print("PASS | comparison graph sites, edges, patterns, orbits | 100 202 1024 123")


def row_check(table, gamma=GAMMA):
    path_slack, chord_slack, vertex_slack = [], [], []
    require(min(P+C) >= 0 and min(W.values()) >= 0, "negative charge")
    for h, i, j, shapes, both in patterns():
        for tau in shapes:
            path_slack.append(table[h]-P[i]-P[j]-W[tau])
        if both:
            chord_slack.append(table[h]-C[i]-C[j])
    for a, b in vertices():
        row = sum(P[i] for i in a)+sum(C[j] for j in b)
        vertex_slack.append(2000*(row-gamma) + THETA*BUDGET[len(b)])
    rows = (path_slack, chord_slack, vertex_slack)
    counts = tuple(map(len, rows))
    require(counts == (6400, 676, 240), "wrong number of inequalities")
    slacks = tuple(map(min, rows))
    require(min(slacks) >= 0, "infeasible local charge")
    print("PASS | path, chord, vertex rows |", counts)
    print("PASS | minimum slacks in grid units (last multiplied by 2000) |", slacks)


def contact_check(budget):
    for a, b in product(range(5), repeat=2):
        if a+b <= 4:
            require(Q(5, 4)**budget[a+b] <= Q(25, (5-a)*(5-b))**1000,
                    "directional budget exceeded")
    require((5/U)**2000 < Q(5, 4)**497, "growth interpolation")
    for kind, cost in W.items():
        x = Q(cost, SCALE)
        require(1-x+x*x/2 <= Q(OMEGA[kind], 10**6) <= 1, "shape weight")
    require(0 < Q(THETA, SCALE) < Q(1, 5), "invalid Holder exponent")


def threshold(r):
    x = Q(GAMMA, SCALE)-Q(497, 2000)*Q(THETA, SCALE)
    t = (r-1)/(r+1)
    require(x > 0 and t >= Q(NUM, DEN), "invalid reference interval")
    require(t*U < 1+x+x*x/2+x**3/6, "susceptibility bound lost")


def lower():
    geometry()
    contact_check(BUDGET)
    reject("inflated two-way budget", lambda: contact_check((0,1000,2000,3289,4580)))
    table = panel_table()
    require(table[(BOTH,)*5] == 2990785173, "full pattern audit")
    print("PASS | panels, minimum and maximum floor sums |", PANELS,
          min(table.values()), max(table.values()))
    row_check(table)
    reject("inflated vertex gain", lambda: row_check(table, GAMMA+100))
    threshold(R_LO)
    reject("push lower endpoint too far", lambda: threshold(R_LO+Q(1, 10**7)))
    print("PASS | strict high-temperature convergence bound at", R_LO)
    return R_LO


def half_log(r, terms=24):
    u = (r-1)/(r+1)
    require(0 < u < Q(1, 4), "logarithm range")
    value = sum(u**(2*k+1)/(2*k+1) for k in range(terms))
    error = u**(2*terms+1)/((2*terms+1)*(1-u*u))
    require(0 < error < Q(1, 10**30), "log truncation budget")
    return value, value + error


def report(lo, hi):
    l, h = half_log(lo)[0], half_log(hi)[1]
    low_text, high_text = "0.2165536879706", "0.2293910291335"
    require(Q(low_text) < l < h < Q(high_text), "outward decimal enclosure")
    require(OLD_LO < lo < hi < OLD_HI, "no strict nesting")
    require(l-half_log(OLD_LO)[1] > Q(13338, 10**8), "lower improvement")
    require(half_log(OLD_HI)[0]-h > Q(36, 10**11), "upper improvement")
    require(h-l < Q(99,100)*(half_log(OLD_HI)[0]-half_log(OLD_LO)[1]),
            "width reduction below one percent")
    print("PASS | new r endpoints |", lo, hi)
    print("PASS |", low_text, "< beta_c <", high_text)
    print("PASS | strict improvement at both ends, beta width reduced by > 1 percent")
    print("PASS | all new checks and five expected rejections")
    print("Inputs assumed: Qiu arXiv:2611.31872v1 and archived fixed-point certificates.")
    print("The 16-step transfer and the original shell-word traversals are not rerun.")


if __name__ == "__main__":
    lower_end = lower()
    upper_end = upper()
    report(lower_end, upper_end)

