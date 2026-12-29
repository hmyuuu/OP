"""PC-16190. Exact local spin calculations, no input files or nonstandard modules."""
from itertools import permutations, combinations, product
from collections import Counter
from math import comb, gcd
from fractions import Fraction as F


def check(test, label):
    if not test:
        raise AssertionError(label)


def dot(v, w):
    return sum(a*w.get(m, 0) for m, a in v.items())


def sing(edges):
    v = {0: 1}
    for i, j in edges:
        v = {m | (1 << k): a*s for m, a in v.items()
             for k, s in [(i, 1), (j, -1)]}
    return v


def act(v, edges):
    # 4 H = sum (2 swap - I)
    y = {}
    for m, a in v.items():
        if not a:
            continue
        h = len(edges)
        for i, j in edges:
            if ((m >> i) ^ (m >> j)) & 1:
                h -= 2
                t = m ^ (1 << i) ^ (1 << j)
                y[t] = y.get(t, 0) + 2*a
        y[m] = y.get(m, 0) + h*a
    return y


def z2(m, sites):
    return sum(2*((m >> i) & 1) - 1 for i in sites)


def raise_spin(v, n):
    y = {}
    for m, a in v.items():
        for i in range(n):
            t = m | (1 << i)
            if m != t:
                y[t] = y.get(t, 0) + a
    return y


def combine(*terms):
    y = {}
    for b, v in terms:
        for m, a in v.items():
            y[m] = y.get(m, 0) + b*a
    return y


I = range(4)
PAIRS = list(permutations(I, 2))
BRIDGES = [(PAIRS.index((i, j)), PAIRS.index((j, i)))
           for i, j in combinations(I, 2)]
TRI = [(i, j) for i, j in combinations(range(12), 2) if i//3 == j//3]
EDGES = {'T': BRIDGES + TRI, 'R': [(i, (i+1) % 6) for i in range(6)],
         'Q': list(combinations(I, 2))}


def inertia(A):
    # Fraction-free symmetric elimination. No zero leading minor permitted.
    neg, prev = 0, 1
    for k, row in enumerate(A):
        piv = row[k]
        check(piv != 0, 'leading minor')
        neg += (piv*prev < 0)
        for i in range(k+1, len(A)):
            ri = A[i]
            for j in range(i, len(A)):
                ri[j], rem = divmod(piv*ri[j] - row[i]*row[j], prev)
                check(rem == 0, 'fraction-free division')
        prev = piv
    return neg


def below(name, threshold):
    # Simultaneously diagonalize the Klein group and bit complement on T.
    n = {'T': 12, 'R': 6}[name]
    masks = {sum(1 << i for i in c) for c in combinations(range(n), n//2)}
    order = 8 if name == 'T' else 1
    def move(m, g):
        if name == 'R':
            return m
        k = g & 3
        t = sum(1 << PAIRS.index((i ^ k, j ^ k))
                for p, (i, j) in enumerate(PAIRS) if (m >> p) & 1)
        return t ^ ((1 << n)-1 if g & 4 else 0)
    orbits = []
    todo = masks.copy()
    while todo:
        line = [move(min(todo), g) for g in range(order)]
        orbits.append(line)
        todo.difference_update(line)
    total = count = 0
    for chi in range(order):
        basis = []
        for line in orbits:
            v = {}
            for g, m in enumerate(line):
                v[m] = v.get(m, 0) + (-1)**bin(g & chi).count('1')
            if any(v.values()):
                basis.append(v)
        total += len(basis)
        p, q = threshold.numerator, threshold.denominator
        A = [[q*dot(w, u) - p*dot(v, u) for u in basis]
             for v in basis for w in [act(v, EDGES[name])]]
        check(all(A[i][j] == A[j][i] for i in range(len(A)) for j in range(i)),
              'symmetry')
        count += inertia(A)
    check(total == len(masks), 'complete parity decomposition')
    return count


def primitive(v):
    div = gcd(*v.values())
    return {m: a//div for m, a in v.items() if a}


def ground(name, lo, steps):
    edges = EDGES[name]
    n = 12 if name == 'T' else 6
    hi = len(edges)
    v = sing(BRIDGES if name == 'T' else edges[::2])
    w = combine((2, act(v, edges)), (-hi-lo, v))
    for _ in range(1, steps):
        v, w = w, combine((4, act(w, edges)), (-2*(hi+lo), w),
                          (-(hi-lo)**2, v))
    # Round, then project exactly to S=0 with polynomial in 4 S_tot^2.
    shift = max(0, max(map(abs, w.values())).bit_length()-130)
    v = {m: a >> shift for m, a in w.items()}
    all_pairs = list(combinations(range(n), 2))
    for j in range(1, n//2+1):
        v = combine((3*n-4*j*(j+1), v), (2, act(v, all_pairs)))
    v = primitive(v)
    check(not any(raise_spin(v, n).values()), 'S=0')
    norm = dot(v, v)
    w = act(v, edges)
    b = F(dot(v, w), norm)
    res2 = F(dot(w, w), norm) - b*b
    return v, b, res2


def inverse_poly(b, lo, hi, degree):
    # q = 2*128^d*(hi-lo)^d T_d((2s-hi-lo)/(hi-lo))
    m = hi-lo
    a, q = [2], [-2*(hi+lo), 4]
    for _ in range(1, degree):
        q, a = [4*x - 2*(hi+lo)*y - m*m*z
                for x, y, z in zip([0]+q, q+[0], a+[0, 0])], q
    q = [x << (7*degree) for x in q]
    p = [0]*degree
    carry = 0
    for j in range(degree-1, -1, -1):
        carry = b.numerator*carry // b.denominator - q[j+1]
        p[j] = carry
    den = q[0]-b*p[0]
    # (s-b)p(s) = den - q(s) + rounding errors
    err = F(2*(128*m)**degree + 64**degree, 1)/abs(den)
    return p, den, err


def transpose(A):
    return list(zip(*A))


def mul(A, B):
    cols = transpose(B)
    return [[sum(a*b for a, b in zip(row, col)) for col in cols] for row in A]


def trace_pair(C, A, B):
    P = mul(C, B)
    Z = P if A is B and len(C) == len(C[0]) else mul(transpose(C), A)
    return sum(p*z for u, v in zip(P, transpose(Z)) for p, z in zip(u, v))


def gram(vecs, sites=None):
    # Equal columns can be grouped prior to the sum over physical spin masks.
    rows = {}
    for m in set().union(*vecs):
        col = tuple(v.get(m, 0) for v in vecs)
        if next((a for a in col if a), 0) < 0:
            col = tuple(-a for a in col)
        rows[col] = rows.get(col, 0) + (1 if sites is None else z2(m, sites))
    A = [[0]*len(vecs) for _ in vecs]
    for col, mult in rows.items():
        if mult:
            for i, u in enumerate(col):
                v = u*mult
                for j in range(i, len(col)):
                    A[i][j] += v*col[j]
    for i in range(len(A)):
        for j in range(i):
            A[i][j] = A[j][i]
    return A


def channel(v, b, name, sites, with_Q, degree):
    edges = EDGES[name]
    n = 6 if name == 'R' else 12
    # X_i = (4 H)^i (2 A_z) v, in the m=0 component of spin 1
    vecs = [{m: a*z2(m, sites) for m, a in v.items()}]
    for i in range(1, degree):
        vecs.append(act(vecs[-1], edges))
    G = gram(vecs)
    W = gram([raise_spin(x, n) for x in vecs], sites)
    L = -9 if name == 'R' else -21
    if with_Q:
        # 4H_T + 4H_Q restricted to an excited spin-1 tetrahedron
        p, den, err = inverse_poly(b-4, L, len(edges), degree)
        C = [[a] for a in p]
        G2, W2, norm = [[1]], [[2]], dot(v, v)
    else:
        p, den, err = inverse_poly(2*b, 2*L, 2*len(edges), degree)
        C = [[comb(i+j, i)*p[i+j] if i+j < degree else 0
              for j in range(degree)] for i in range(degree)]
        G2, W2, norm = G, W, dot(v, v)**2
    var = F(3*G[0][0]*G2[0][0], 16*norm)
    chi = F(3*sum(c*G[0][i]*G2[0][j] for i, row in enumerate(C)
                  for j, c in enumerate(row)), 4*norm*den)
    metric = F(3*trace_pair(C, G, G2), norm*den*den)
    cubic = F(-6*trace_pair(C, W, W2), 16*norm*den*den)
    return var, chi, metric, cubic, err


def spectral(v, b):
    # Spectral mass, first moment, inverse moment of one triangle.
    u = {m: a*z2(m, (0, 1, 2)) for m, a in v.items()}
    y = u
    norm = 4*dot(v, v)
    p, den, err = inverse_poly(b, -21, 18, 104)
    check(err < F(1, 10**17), 'triangle inverse residual')
    moments = []
    for j in range(len(p)):
        moments.append(dot(u, y))
        y = act(y, EDGES['T'])
    mass = F(moments[0], norm)
    first = F(moments[1] - b*moments[0], 4*norm)
    inv = F(4*sum(a*x for a, x in zip(p, moments)), den*norm)
    return mass, first, inv


def cycle_value(mass, gap):
    total = 0
    for order in permutations(range(6)):
        cut = set()
        d = F(1)
        for i in order[:5]:
            cut.symmetric_difference_update((i, (i+1) % 6))
            d *= sum(1 if k % 2 else gap for k in cut)
        total += 1/d
    return total*mass**3/243


def ring_separation(eta=F(4, 3), floor=F(-2952, 1000), grid=64):
    # Positive definite grid tangents to floor + eta*m^2.
    edges = EDGES['R']
    for k in range(7):
        masks = [sum(1 << i for i in u) for u in combinations(range(6), k)]
        vec = [{m: 1} for m in masks]
        A = [[dot(w, u) for u in vec] for v in vec
             for w in [combine((11, act(v, edges[::2])), (10, act(v, edges[1::2])))]]
        for j in range(grid+1):
            t = F(j, grid)
            diag = [eta*(t*t - t*z2(m, (1, 2)) - F(1, 4*grid**2)) - floor
                    for m in masks]
            scale = 40
            for x in diag:
                scale = scale*x.denominator//gcd(scale, x.denominator)
            B = [[(scale//40)*x for x in row] for row in A]
            for i, x in enumerate(diag):
                B[i][i] += int(x*scale)
            check(inertia(B) == 0, 'field inequality')

E = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]


def sub(x, y):
    return tuple(a-b for a, b in zip(x, y))


def strip(x):
    return (x[0] % 2, (x[1]+x[2]) % 3, x[2] % 2)


def hexagon(z, face):
    return tuple((sub(sub(z, E[i]), E[j]), j) for i, j in permutations(face, 2))


def hard():
    opts = {}
    for z in product(range(2), range(3), range(2)):
        for f in combinations(I, 3):
            h = frozenset((strip(x), i) for x, i in hexagon(z, f))
            check(len(h) == 6, 'ring size')
            for s in h:
                opts.setdefault(s, []).append((h, strip(z), f))

    def rec(occupied, taken):
        if len(occupied) == 48:
            yield taken
        else:
            for h, z, f in opts[min(set(opts)-occupied)]:
                if not h & occupied:
                    yield from rec(occupied | h, taken+[(z, f)])
    return list(rec(set(), []))


def geometry(L, template):
    def mod(x):
        return tuple(a % L for a in x)

    def special(x):
        return len({a % 2 for a in x}) == 1

    N = 4*L**3
    active = {}
    for z in product(range(L), repeat=3):
        faces = ([f for v, f in template if strip(z) == v] if template
                 else (list(combinations(I, 3)) if special(z) else []))
        for f in faces:
            for x, i in hexagon(z, f):
                active.setdefault((mod(x), i), []).append((z, f if template else 'T'))
    owners = {}
    for x in product(range(L), repeat=3):
        for i in I:
            p = x, i
            members = active.get(p, [])
            if template:
                check(len(members) == 1, 'hard cover')
            elif special(x):
                check(not members, 'external tetrahedron')
                members = [(x, 'Q')]
            else:
                check(len(members) == 2 and members[0] == members[1], 'two faces per spin')
            owners[p] = members[0]
    links = {}
    internal = Counter()
    types = Counter()
    for u in product(range(L), repeat=3):
        for up, sides in enumerate([[(u, i) for i in I],
                                    [(mod(sub(u, E[i])), i) for i in I]]):
            counts = Counter(owners[s] for s in sides)
            for c, size in counts.items():
                internal[c] += comb(size, 2)
            if len(counts) == 1:
                check(not template and not up and special(u), 'Q location')
                continue
            check(len(counts) == 2, 'binary connector')
            a, b = counts.keys()
            check(b not in links.get(a, {}), 'unique connector')
            links.setdefault(a, {})[b] = counts[a]
            links.setdefault(b, {})[a] = counts[b]
            types[up, tuple(sorted(counts.values()))] += 1
    for a, neighbors in links.items():
        check(all(not (neighbors.keys() & links[b].keys()) for b in neighbors),
              'triangle-free')
        name = 'R' if template else a[1]
        ports = {'R': [2]*6, 'T': [2]*6+[3]*4, 'Q': [1]*4}
        check(sorted(neighbors.values()) == ports[name], 'port multiset')
        check(internal[a] == len(EDGES[name]), 'internal bonds')
    if template:
        check(types == {(0, (2, 2)): N//4, (1, (2, 2)): N//4}, 'R links')
    else:
        check(types == {(0, (2, 2)): 3*N//16, (1, (1, 3)): N//4}, 'M links')
        # The length-six loop test uses L=12 to avoid wrapping in the rescaled lattice.
        qsites = {a for a in links if a[1] == 'Q'}
        common = {}
        for a in qsites:
            common[a] = {}
            for t in links[a]:
                for b in (qsites & links[t].keys()) - {a}:
                    check(b not in common[a], 'no Q-T square')
                    common[a][b] = t
        directed = 0
        for a in qsites:
            for b, t in common[a].items():
                for c in common[a].keys() & common[b].keys():
                    if common[a][c] != t:
                        directed += 1
        check(directed == 6*N//4, 'diamond hexagons')


def lattice_checks():
    covers = hard()
    check(len(covers) == 12, 'hard-cover count')
    for template in covers:
        geometry(6, template)
    geometry(12, None)
    print('Geometry: 12/12 hard templates L=6; M L=12; simple, triangle-free.')
    print('M diamond hexagons: 1728, density 1/4.')
    return covers[0]

def fixed(a, places=11):
    s = str(abs(a)).rjust(places+1, '0')
    return ('-' if a < 0 else '') + s[:-places] + '.' + s[-places:]


def enclosure(x, rad, places=11):
    scale = 10**places
    return '['+fixed((x-rad)*scale//1, places)+', '+fixed(-((-(x+rad)*scale)//1), places)+']'


def publish(label, x, rad, low, high, places=11):
    check(F(low) < x-rad and x+rad < F(high), label)
    print(label, enclosure(x, rad, places))


def local(name, threshold):
    check(below(name, F(threshold)) == 1, 'one low eigenvalue')
    v, b, r = ground(name, threshold, 180)
    check(b < threshold-1 and 0 <= r < F(1, 10**54), 'local residual')
    print(name, 'unique ground, 4E', enclosure(b, F(1, 10**27)),
          'next 4E >', threshold)
    return v, b


def coefficient(vals, mult):
    var, chi, metric, cubic, err = vals
    check(err < F(1, 10**16), 'pair inverse residual')
    check(chi > 0 and cubic < 0 and var*metric >= chi**2, 'channel signs/metric')
    return tuple(mult*x for x in (var, chi, metric, cubic))


def totals(bare, vec):
    _, chi, _, c = vec
    return bare-chi, bare-chi+c, 2*chi-3*c



def direct_ring_pair(v, b, answer):
    # Independent contraction in the 12-spin basis, all four cross bonds.
    edges = EDGES['R'] + [(i+6, j+6) for i, j in EDGES['R']]
    link = list(product((0, 1), (6, 7)))
    vv = {i+(j << 6): x*y for i, x in v.items() for j, y in v.items()}
    x = act(vv, link)
    p, den, _ = inverse_poly(2*b, -18, 12, 56)
    r = {}
    for a in reversed(p):
        r = combine((1, act(r, edges)), (a, x))
    n = dot(vv, vv)
    values = (F(dot(x, x), 32*n), F(dot(x, r), 8*den*n),
              F(dot(r, r), 2*den*den*n), F(dot(r, act(r, link)), 8*n*den*den))
    check(values == answer, 'ring pair direct contraction')
    print('RR cross-check: four explicit bonds, all four finite-polynomial contractions identical.')


def response_checks():
    t, bt = local('T', -21)
    r, br = local('R', -9)
    vtt = coefficient(channel(t, bt, 'T', BRIDGES[0], False, 92), F(3, 16))
    vtq = coefficient(channel(t, bt, 'T', [0, 1, 2], True, 60), F(1, 4))
    vr = coefficient(channel(r, br, 'R', (0, 1), False, 56), F(1, 2))
    direct_ring_pair(r, br, vr)
    vm = tuple(x+y for x, y in zip(vtt, vtq))
    print('Per site: variance, positive chi, metric, signed cubic')
    unit = F(1, 10**13)
    for label, vec in [('RR', vr), ('TT', vtt), ('TQ', vtq), ('M ', vm)]:
        print(label, *(enclosure(x, 2*unit) for x in vec))
    rb, mb = br/24, (bt-6)/64
    r2, r3, rw = totals(rb, vr)
    m2, m3, mw = totals(mb, vm)
    rad = 40*unit
    publish('R bare', rb, unit, '-0.467130', '-0.467129')
    publish('M bare', mb, unit, '-0.450058', '-0.450057')
    publish('M-R bare', mb-rb, rad, '0.017072', '0.017073')
    publish('M-R quadratic at one', m2-r2, rad, '0.002616', '0.002618')
    publish('R cubic polynomial at one', r3, rad, '-0.485805', '-0.485804')
    publish('M cubic polynomial at one', m3, rad, '-0.486824', '-0.486823')
    publish('M-R cubic at one', m3-r3, rad, '-0.001019', '-0.001018')
    publish('R external gain polynomial', rw, rad, '0.039814', '0.039815')
    publish('M external gain polynomial', mw, rad, '0.079632', '0.079633')
    publish('M minus twice R external polynomial', mw-2*rw, rad, '0.0000035', '0.0000037')
    share = (vtq[1]-vtq[3])/(vm[1]-vm[3])
    publish('TQ fraction of M cubic gain', share, 1000*unit, '0.952', '0.953')
    w, a, h = spectral(t, bt)
    print('Triangle spectral mass, first, inverse')
    print(*(enclosure(x, unit) for x in (w, a, h)))
    check(w-unit > F('0.38524') and (a+unit)/(w-unit) < F('1.5196'),
          'lower cycle envelope')
    check((a+unit)*(h+unit) < F('0.39208')**2 and
          (a-unit)/(h+unit) > F('1.4930')**2, 'upper cycle envelope')
    kmin = cycle_value(F('0.38524'), F('1.5196'))
    kmax = cycle_value(F('0.39208'), F('1.4930'))
    check(F('0.0006292') < kmin < kmax < F('0.0006952'), 'cycle coefficient')
    print('Three-Q coefficient K in (0.0006292, 0.0006952); norm density < 0.00002173.')
    check(kmax/32 < F('0.00002173'), 'norm density')
    return rb, mb


def witness_Q(a, c1, c3):
    for ell, c in [(F(1, 2), c1), (F(3, 2), c3)]:
        check(a > 0 and 2*c-a >= 0 and (2*c-a)**2 >= a*a + ell*ell,
              'dimer field bound')


def r_cap(d, u):
    return F(3, 4)*(F('2.952') - 3*(F('1.1')*d+u))


def m_cap(k, c):
    return F('.872') + F('.378')*(F(1, 2)-2*c) - F('.8')*(F(1, 4)+k)


def r_floor(d, u, g):
    return -(d+u)/2-g-r_cap(d, u)/4


def m_floor(b, k, c, g):
    return -(3*b+k)/8-3*c/4-g-m_cap(k, c)/4


def corners(f, center, eps):
    return min(f(*(c+s*eps for c, s in zip(center, signs)))
               for signs in product([-1, 1], repeat=len(center)))


def full_coupling(rb, mb):
    ring_separation()
    witness_Q(F('.8'), F('.872'), F('1.25'))
    print('Ring field: all 455 fixed-magnetization blocks positive; dimer field: both spins pass.')
    d, u, gr, pr = map(F, ('.5039', '.3834', '.0095', '.0318'))
    b, k, c, gm, pm = map(F, ('.5825', '.6179', '.1443', '.0003', '.1076'))
    rr = -(d+u)/2-gr-pr
    mm = -(3*b+k)/8-3*c/4-gm-3*pm/4
    check(rr == F('-.48495') and mm == F('-.48490'), 'figure arithmetic')
    print('Illustrative figure centers only (R,M):', rr, mm)
    print('Internal cost at centers, R and M:',
          enclosure(-(d+u)/2-rb, F(1, 10**13)),
          enclosure(-(3*b+k)/8-3*c/4-gm/4-mb, F(1, 10**13)))
    check(4*pr-r_cap(d, u) == F('.0230025') and
          3*pm-m_cap(k, c) == F('.0652108'), 'witness margins')
    print('Up-contact witness margins R 0.0230025, M 0.0652108.')
    fr = corners(lambda d, u, p: (4*p-r_cap(d, u))/2, (d, u, pr), F('.001'))
    fm = corners(lambda k, c, p: (3*p-m_cap(k, c))/F('.8'), (k, c, pm), F('.001'))
    check(fr > F('.0071') and fm > F('.0758'), 'entangled fractions')
    print('Box +/-0.001 including pink: entangled up-contact fractions R > 0.0071, M > 0.0758.')
    for key, f, x, expected, robust in [
        ('R', r_floor, (d, u, gr), '-.479199375', '-.480380625'),
        ('M', m_floor, (b, k, c, gm), '-.468597300', '-.470608300')]:
        lo = corners(f, x, F('.001'))
        check(f(*x) == F(expected) and lo == F(robust), 'separable energy floor')
        print(key, 'separable floor at centers', expected, 'box +/-0.001', robust)


def negatives(template):
    def must_fail(label, fn, reason):
        try:
            fn()
        except AssertionError as e:
            check(str(e) == reason, 'unexpected failure '+label)
            print('REJECT', label)
            return
        raise AssertionError('mutation survived '+label)

    must_fail('delete one ring orbit', lambda: geometry(6, template[1:]), 'hard cover')
    must_fail('double one ring orbit', lambda: geometry(6, template+template[:1]), 'hard cover')
    must_fail('false R spectral threshold', lambda: local('R', -12), 'one low eigenvalue')
    r, b, _ = ground('R', -9, 180)
    must_fail('one-step inverse', lambda: coefficient(
        channel(r, b, 'R', (0, 1), False, 1), F(1, 2)), 'pair inverse residual')
    must_fail('raise field floor', lambda: ring_separation(floor=F('-2.9')), 'field inequality')
    must_fail('inflate polarization price', lambda: ring_separation(eta=F(2)), 'field inequality')
    must_fail('lower spin-3/2 allowance', lambda: witness_Q(
        F('.8'), F('.872'), F('1.24')), 'dimer field bound')
    must_fail('suppress cycle mass', lambda: check(
        cycle_value(F('.3'), F('1.5196')) > F('.0006292'), 'cycle coefficient'),
        'cycle coefficient')


if __name__ == '__main__':
    print('PC-16190 | exact checks | Partial Result')
    template = lattice_checks()
    rb, mb = response_checks()
    full_coupling(rb, mb)
    negatives(template)
    print('PASS | 8 negative controls rejected | no unit-coupling series remainder claimed')

