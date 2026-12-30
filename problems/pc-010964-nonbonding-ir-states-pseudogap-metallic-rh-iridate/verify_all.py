"""PC-10964. Offline exact checks of published-figure summaries and random-alloy bounds."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, gcd

# Twice the centre rows in the JPEG of Fig. 4(c), consecutive columns.
# Within each block the order is X blue, X gold, kF blue, kF green, kF gold.
TRACE = {
    2630: (
        (676, 670, 660, 654, 647, 640, 633, 630, 631, 634),
        (633, 631, 623, 619, 614, 613, 613, 612, 615, 616),
        (1095, 1099, 1105, 1110, 1114, 1118, 1120, 1123, 1126, 1129),
        (1069, 1069, 1067, 1066, 1066, 1066, 1066, 1067, 1067, 1067),
        (1153, 1153, 1153, 1153, 1153, 1154, 1154, 1155, 1155, 1154),
    ),
    2670: (
        (642, 641, 639, 637, 635, 636, 641, 645, 651, 661),
        (623, 622, 622, 620, 618, 616, 613, 611, 610, 611),
        (1084, 1087, 1088, 1085, 1081, 1078, 1076, 1075, 1075, 1075),
        (1058, 1057, 1056, 1054, 1054, 1054, 1054, 1055, 1057, 1059),
        (1149, 1150, 1152, 1155, 1159, 1163, 1166, 1169, 1171, 1173),
    ),
    2710: (
        (696, 693, 688, 686, 685, 688, 692, 698, 702, 705),
        (642, 644, 646, 647, 647, 648, 648, 648, 649, 652),
        (1073, 1084, 1087, 1089, 1092, 1088, 1087, 1076, 1072, 1068),
        (1069, 1068, 1069, 1069, 1069, 1069, 1069, 1068, 1068, 1070),
        (1195, 1197, 1197, 1199, 1199, 1199, 1199, 1199, 1199, 1198),
    ),
    2785: (
        (763, 769, 773, 779, 784, 788, 792, 792, 795, 797),
        (797, 804, 808, 811, 814, 818, 820, 823, 827, 830),
        (1109, 1104, 1097, 1090, 1087, 1093, 1101, 1116, 1125, 1134),
        (1215, 1221, 1225, 1230, 1233, 1240, 1242, 1247, 1249, 1252),
        (1302, 1305, 1310, 1313, 1315, 1317, 1320, 1320, 1321, 1323),
    ),
    2816: (
        (852, 849, 851, 854, 858, 862, 863, 865, 878, 880, 882, 882, 881, 879),
        (890, 891, 893, 894, 896, 896, 897, 897, 901, 902, 903, 905, 905, 905),
        (1263, 1269, 1274, 1280, 1286, 1293, 1304, 1307, 1310, 1315, 1317, 1320, 1322, 1321),
        (1331, 1333, 1336, 1338, 1342, 1344, 1344, 1345, 1355, 1357, 1359, 1361, 1362, 1364),
        (1362, 1363, 1364, 1365, 1365, 1365, 1366, 1367, 1368, 1370, 1371, 1373, 1374, 1374),
    ),
    2847: (
        (891, 893, 894, 897, 898, 899, 900, 900, 900, 900, 899, 899, 899, 898, 897, 897, 897, 897, 899, 899, 900, 901, 903),
        (912, 913, 913, 913, 914, 915, 915, 915, 915, 915, 915, 915, 915, 915, 915, 916, 916, 916, 916, 915, 915, 915, 916),
        (1353, 1352, 1352, 1351, 1351, 1351, 1351, 1351, 1351, 1353, 1355, 1358, 1362, 1363, 1365, 1366, 1366, 1367, 1367, 1367, 1367, 1367, 1367),
        (1371, 1372, 1372, 1372, 1372, 1373, 1373, 1373, 1373, 1373, 1373, 1373, 1373, 1373, 1373, 1373, 1373, 1373, 1373, 1373, 1373, 1373, 1373),
        (1380, 1380, 1380, 1380, 1380, 1380, 1380, 1380, 1380, 1380, 1380, 1380, 1380, 1380, 1380, 1380, 1380, 1380, 1380, 1380, 1380, 1380, 1380),
    ),
}
NAMES = ('X-blue', 'X-gold', 'F-blue', 'F-green', 'F-gold')
ZERO = (451, 458, 684, 687, 690)


class Failed(Exception):
    pass


def check(condition, detail):
    if not condition:
        raise Failed(detail)


def fixed(x, digits=6):
    """Nearest, ties upwards. Used for display only."""
    t = 10**digits
    n = (F(x)*t + F(1, 2)) // 1
    sign = '-' if n < 0 else ''
    return f'{sign}{abs(n)//t}.{abs(n)%t:0{digits}d}'


def totals(start):
    k = max(j for j in TRACE if j <= start)
    piece = [r[start-k:start-k+10] for r in TRACE[k]]
    check(all(len(r) == 10 for r in piece), 'window truncated')
    return tuple(map(sum, piece))  # units of 1/20 pixel


def heights(i, anchor=2630, shift=0):
    # A, B-, B+, C (single mean straddling zero), baseline
    rows = [totals(k)[i] for k in (anchor, 2785, 2851+2*shift, 2818+shift)]
    return tuple(F(r, 20) for r in rows) + (F(ZERO[i]),)


def features(h, c_factor=2):
    a, b, p, c, z = h
    return z-a, 2*z-b-p, c_factor*(z-c)


def low_drops(i, anchor, shift, radius, c_factor=2):
    centre = heights(i, anchor, shift)
    vals = []
    for delta in product((-radius, radius), repeat=5):
        a, b, c = features(tuple(x+y for x, y in zip(centre, delta)), c_factor)
        check(a > 0, 'nonpositive normalization')
        vals.append(((a-b)/a, (b-c)/a))
    return tuple(map(min, zip(*vals)))


def losses(anchor=2630, shift=0, radius=0, c_factor=2):
    late = low_drops(2, anchor, shift, radius, c_factor)[1]
    early = [low_drops(i, anchor, shift, radius)[0] for i in (1, 4)]
    return tuple(e+late for e in early)


def certify_losses(anchor=2630, shift=0, radius=3, c_factor=2):
    s = losses(anchor, shift, radius, c_factor)
    check(min(s) > 1, 'no strict separation')
    return s


def det(rows):
    # Three vectors minus the fourth. All entries are integers.
    a, b, c = [[v-w for v, w in zip(row, rows[3])] for row in rows[:3]]
    return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3])
               for i in range(3))


def rank_bounds(last, radius, duplicate=False):
    rows = [totals(x)[2:] for x in (2630, 2710, 2785, last)]
    if duplicate:
        rows[1] = rows[0]
    n = 20*radius
    values = [det([[v+offset[3*i+j] for j, v in enumerate(row)]
                   for i, row in enumerate(rows)])
              for offset in product((-n, n), repeat=12)]
    return tuple(F(k, 20**3) for k in (det(rows), min(values), max(values)))


def certify_rank(last, radius, duplicate=False):
    r = rank_bounds(last, radius, duplicate)
    check(r[1] > 0, 'determinant not certified positive')
    return r


def two_shapes(lo=F(1, 6), hi=F(5, 4)):
    # Solve a three-observable cone membership problem for each geometry.
    for i in range(5):
        a, b, c = features(heights(i))
        v = (b-c-lo*(a-c))/(hi-lo)
        u = a-c-v
        check(min(u, v, c) > 0, 'nonpositive shape coefficient')
        check((u+v+c, lo*u+hi*v+c, c) == (a, b, c), 'bad decomposition')


def figure():
    print('Fig. 4(c)  A, B, C in pixels  |  lower bound 1-C/A (nominal)')
    for i, name in enumerate(NAMES):
        a, b, c = features(heights(i))
        print(f'{name:7s}  {fixed(a,2):>6}  {fixed(b,2):>6}  {fixed(c,2):>6}  |  {fixed(1-c/a)}')
    check(features(heights(1)) == (F('148.55'), F('50.95'), F('17.60')), 'X data')
    check(features(heights(2)) == (F('127.05'), F('137.90'), F('67.40')), 'crossing data')
    print('Lower bounds on loss sums  X-gold/F-blue, F-gold/F-blue')
    for anchor, radius in ((2630,0), (2630,2), (2630,3), (2670,2), (2710,1)):
        vals = certify_losses(anchor, 0, radius)
        print(f'anchor={anchor} radius={radius}  ', *(fixed(v) for v in vals))
    joint = list(zip(*(certify_losses(2630, j, 2) for j in range(-2,3))))
    print('minimum over centre shifts -2..2, radius=2  ', *(fixed(min(v)) for v in joint))
    late = low_drops(2, 2630, 0, 2)[1]
    ratios = [late/(1-low_drops(i,2630,0,2)[0]) for i in (1,4)]
    check(ratios[0] > F('1.20') and ratios[1] > F('1.32'), 'shape-ratio bounds')
    print('required B/A shape ratios, radius=2  ', *(fixed(r) for r in ratios))
    two_shapes()
    print('two shared residual shapes plus constant metal: 5 exact triple fits')
    for last in (2818, 2860):
        vals = certify_rank(last, 3)
        check(rank_bounds(last, 4)[1] < 0, 'missing determinant sign change')
        print(f'kF determinant last={last}: centre, min, max (4096 corners, radius=3)  ',
              *(fixed(v) for v in vals))


P = F(3, 20)
Q = 1-P
TARGET = 1-2*P


def ring(d):
    return [(x, y) for x in range(-d, d+1) for y in range(-d, d+1)
            if abs(x)+abs(y) == d]


def masks(a, b):
    return [sum(1 << i for i, (u, v) in enumerate(ring(b))
                if abs(x-u)+abs(y-v) == 1) for x, y in ring(a)]


def unions(maps):
    out = [0]
    for m in maps:
        out += [x | m for x in out]
    return out


def unforced(skip_outer=False):
    # Exact weighted sum on 41 sites, grouped by second-shell mask.
    # All masses are integers, with denominator 20 per random site.
    a, b, c = masks(1, 2), masks(3, 2), masks(3, 4)
    check([len(ring(i)) for i in range(5)] == [1, 4, 8, 12, 16], 'ring counts')
    check(all(m.bit_count() == 3 for m in a), 'inner neighbourhood')
    check(all(z.bit_count()+w.bit_count() == 4 for z,w in zip(b,c)), 'outer neighbourhood')
    u, v = unions(c), unions(b)
    joint = []
    for m in range(1 << 12):
        n = m.bit_count() + (0 if skip_outer else u[m].bit_count())
        joint.append(17**n * 20**(28-n))
    inner = []
    for s in range(256):
        blocked = sum(bool(m & s) for m in a)
        inner.append(3**(4-blocked) * 20**blocked)
    total = direct = 0
    for s in range(256):
        choices = unions([1 << i for i, m in enumerate(b) if (m & s).bit_count() == 1])
        coeff = [joint[m] for m in choices]
        # Invert Pr(all events in a subset succeed) to Pr(exact success set).
        stride = 1
        while stride < len(choices):
            for j in range(len(choices)):
                if j & stride == 0:
                    coeff[j] -= coeff[j+stride]
            stride *= 2
        check(min(coeff) >= 0 and sum(coeff) == 20**28, 'event masses')
        w = 3**(1+s.bit_count()) * 17**(8-s.bit_count())
        total += w*sum(h*inner[s & ~v[m]] for m, h in zip(choices, coeff))
        direct += w*inner[s]
    check(F(direct,20**13) == F(1155176976094083,81920000000000000), 'one-round count')
    return F(total,20**41)


def check_count(skip_outer=False):
    d = unforced(skip_outer)
    check(F('0.00137672534') < d < F('0.00137672535'), 'two-round probability')
    return d


def paths(axial=F(1,2)):
    # Enumerate the five-site free event and all 256 distance-two shells.
    inner = masks(2,1)
    check(sorted(m.bit_count() for m in inner) == [1]*4 + [2]*4, 'path multiplicities')
    value = F(0)
    for s in range(1,256):
        amp = max((axial if m.bit_count() == 1 else F(1))
                  for j,m in enumerate(inner) if (s >> j) & 1)
        value += amp**2 * P**s.bit_count() * Q**(8-s.bit_count())
    value *= Q**5
    check(value == Q**5*(1-Q**4)*(1+Q**4/4), 'free-site two-step moment')
    return value


def second(beta, interaction, detuning=0):
    return 9+(4*abs(beta)+F(interaction,2)+abs(detuning))**2


def leakage_test(d, path_weight, eps):
    # Strict contradiction to sqrt(path_weight) <= sqrt(left)+sqrt(right).
    beta, g = F(3,4), 6
    left = 32*(4+4*beta**2+F(g,2)**2)*eps
    right = second(beta,g)*(d+eps)
    margin = path_weight-left-right
    check(margin > 0 and margin**2 > 4*left*right, 'leakage threshold too strong')


def interval_bound(d, halfwidth=F(3,20)):
    check(0 <= halfwidth < 2, 'invalid narrow interval')
    limit = TARGET+d-Q**5*(2-halfwidth)**2/second(F(3,4),6,1)
    check(limit < F('0.67520'), 'interval cap')
    return limit


def alloy():
    d = check_count()
    f = paths()
    print('iid p=3/20  unforced probability =', d)
    print('kernel dimension/N asymptotic bounds  0.700000000000',fixed(TARGET+d,12))
    print('free density, path weight  ', fixed(Q**5,12),fixed(f,12))
    for beta, g, cap in ((0,0,'0.67474'), (0,6,'0.68806'), (F(3,4),6,'0.69605'),
                         (F(3,4),8,'0.69725'), (F(3,4),18,'0.69981')):
        limit = TARGET+d-f/second(beta,g)
        check(limit < F(cap) < TARGET, 'total weight cap')
        print(f'beta={beta} U/t={g}  total dark cap {fixed(limit,10)}')
    leakage_test(d, f, F(1,10000))
    print('beta=3/4 U/t=6  weight 0.70 requires leakage per site > 0.0001 asymptotically')
    print('beta=3/4 U/t=6  interval cap, halfwidth/t=0.15, detuning/t<=1  ',
          fixed(interval_bound(d),10))
    return d, f


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def matvec(mat, vec):
    return [dot(row, vec) for row in mat]


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def integer_orthogonal(rows):
    # Exact Gram-Schmidt, primitive integer directions, no square roots.
    basis = []
    for row in rows:
        v = row[:]
        for w in basis:
            s = dot(v, w)
            if s:
                h = dot(w,w)
                v = [h*x-s*y for x,y in zip(v,w)]
                scale = gcd(*v)
                if scale:
                    v = [x//scale for x in v]
        if any(v):
            basis.append(v)
    check(all(dot(v,w) == 0 for v,w in combinations(basis,2)), 'basis orthogonality')
    return basis


def complement(basis, x):
    y = list(map(F, x))
    for v in basis:
        factor = F(dot(v,x), dot(v,v))
        y = [a-factor*b for a,b in zip(y,v)]
    check(all(not dot(v,y) for v in basis), 'projector')
    return y


def inverse(mat):
    # Fraction-free elimination followed by a checked exact inverse.
    n = len(mat)
    work = [row+e for row,e in zip(mat,identity(n))]
    prev = 1
    for k in range(n):
        pivot = work[k][k]
        check(pivot > 0, 'positive pivot')
        for i in range(n):
            if i == k:
                continue
            scales = [pivot*a-work[i][k]*b for a,b in zip(work[i],work[k])]
            check(all(v % prev == 0 for v in scales), 'non-exact division')
            work[i] = [v//prev for v in scales]
        prev = pivot
    result = [row[n:] for row in work]
    check(all(dot(a,b) == prev*(i==j) for i,a in enumerate(mat)
              for j,b in enumerate(result)), 'inverse residual')
    return result, prev


def orbits():
    seen = set()
    for r in combinations(range(20),3):
        if r in seen:
            continue
        orbit = {tuple(sorted((u+s*(i%4))%4+4*((v+t*(i//4))%5) for i in r))
                 for u,v,s,t in product(range(4),range(5),(-1,1),(-1,1))}
        check(orbit.isdisjoint(seen), 'overlapping orbits')
        seen.update(orbit)
        yield r, len(orbit)
    check(len(seen) == comb(20,3), 'all configurations')


def hamiltonian(r):
    def entry(i,j):
        if i==j:
            return -300 if i in r else -200
        dx, dy = (i%4-j%4)%4, (i//4-j//4)%5
        nearx, neary = dx in (1,3), dy in (1,4)
        if (nearx and not dy) or (neary and not dx):
            return 100
        if nearx and neary and i not in r and j not in r:
            return -75
        return 0
    return [[entry(i,j) for i in range(20)] for j in range(20)]


def subspaces(h, r):
    unit = identity(len(h))
    rows = [unit[i] for i in r]
    rows += [h[i] for i in r]
    krows = integer_orthogonal(rows)
    # Span of the block Krylov sequence from the Rh orbitals.
    old_rank = len(krows)
    while True:
        enlarged = rows+[matvec(h, v) for v in rows[-len(r):]]
        drows = integer_orthogonal(enlarged)
        if len(drows) == len(h) or len(drows) == old_rank:
            break
        old_rank = len(drows)
        rows = enlarged
    # Direct check of invariance and containment.
    check(all(not any(complement(drows,matvec(h,v))) for v in drows), 'invariance')
    check(all(not any(complement(drows,v)) for v in krows), 'nesting')
    h0 = [[x if x != -75 else 0 for x in row] for row in h]
    check(all(not any(complement(drows,matvec(h0,v))) for v in drows),
          'separate invariance under axial hopping')
    return krows,drows


def projected(vec, kr, dr):
    k = complement(kr,vec)
    d = complement(dr,vec)
    b = [x-y for x,y in zip(vec,k)]
    return [list(map(F,vec)), k, b, d]


def cell(omit_cross=False):
    # Use pi*A with Lorentzian HWHM eta in meV. Units 1/eV.
    eta = 20
    waves = [[[(-1)**i for i in range(20)]],
             [[(1,0,-1,0)[i%4] for i in range(20)],
              [(0,1,0,-1)[i%4] for i in range(20)]]]
    for vectors, energy in zip(waves,(100,0)):
        check(sum(dot(v,v) for v in vectors)==20, 'wave normalization')
        check(all(matvec(hamiltonian(()),v)==[energy*x for x in v] for v in vectors), 'clean band')
    energies = (-200, -115, -35, -15, 0)
    spec = {(a,e):[F(0)]*5 for a in range(2) for e in energies}
    dims = {}
    count = 0
    for r, mult in orbits():
        h = hamiltonian(r)
        kr, dr = subspaces(h,r)
        key = (20-len(kr), 20-len(dr))
        dims[key] = dims.get(key,0)+mult
        count += 1
        modes = [[projected(v,kr,dr) for v in group] for group in waves]
        check(not any(modes[0][0][3]), 'nonzero invariant X component')
        for j, channel in enumerate(modes[1]):
            expected = channel[0] if all(i%2 != j for i in r) else [0]*20
            check(channel[3] == expected and not any(matvec(h,channel[3])),
                  'invariant F component')
        for energy in energies:
            w = [[h[i][j]-energy*(i==j) for j in range(20)] for i in range(20)]
            mat = [[dot(x,y)+eta**2*(i==j) for j,y in enumerate(w)] for i,x in enumerate(w)]
            num, den = inverse(mat)
            for a, group in enumerate(modes):
                sums = spec[a,energy]
                for vs in group:
                    z = [matvec(num,v) for v in vs]
                    full,k,b,d = [dot(v,y) for v,y in zip(vs,z)]
                    cross = 2*dot(vs[1],z[2]) if not omit_cross else F(0)
                    check(full == k+b+cross and min(full,k,b,d) >= 0 and k >= d,
                          'spectral decomposition')
                    for j,v in enumerate([full,k,b,cross,d]):
                        sums[j] += v*F(1000*eta*mult, den*20*comb(20,3))
    check(count == 23, 'orbit count')
    check(dims == {(14,2):800, (14,4):80, (14,5):240, (14,8):20}, 'dimensions')
    for e in energies:
        check(spec[0,e][4] == 0 and spec[1,e][4] == F(2,19)*F(1000*eta,e*e+eta*eta),
              'invariant spectral weights')
    x = spec[0,0]
    check(x[1] > F(4,5)*x[0] and x[3] > 0 and spec[1,-200][3] < 0,
          'projection and interference')
    print('4x5 orbits',count,'(dim K, dim D): multiplicity',sorted(dims.items()))
    print('pi*A in 1/eV   energy(meV)     total        K        other     cross       D')
    for (idx,e), row in sorted(spec.items()):
        print(f'{"X" if idx==0 else "F":1} {e:4}',*(fixed(v).rjust(11) for v in row))
    return spec, dims


def sampling(L=256):
    n = L*L
    bound = n*F(2*L-1,2*L)**(3*n//20)
    check(bound < F(3,10000), 'sampling bound')
    return fixed(bound,12)


def negative_controls(d, f):
    cases = [
        ('drop the interference term', lambda: cell(True)),
        ('shrink the sampling lattice at fixed guarantee', lambda: sampling(64)),
        ('repeat the first energy row', lambda: certify_rank(2818, 3, True)),
        ('widen determinant box to four pixels', lambda: certify_rank(2818, 4)),
        ('triple instead of double central mean', lambda: certify_losses(c_factor=3)),
        ('widen loss box to four pixels', lambda: certify_losses(radius=4)),
        ('force both fitted residuals below unit B/A', lambda: two_shapes(hi=F(9,10))),
        ('ignore outer-shell Rh neighbours', lambda: check_count(True)),
        ('double axial amplitude', lambda: paths(F(1))),
        ('strengthen leakage threshold tenfold', lambda: leakage_test(d, f, F(1,1000))),
        ('retain narrow cap at wider halfwidth', lambda: interval_bound(d, F(1))),
    ]
    for title, test in cases:
        try:
            test()
        except Failed as exc:
            print('REJECT', title, '-', exc)
        else:
            raise Failed('undetected mutation: '+title)
    print(f'PASS: exact arithmetic, {len(cases)} negative controls rejected')


if __name__ == '__main__':
    figure()
    cell()
    print('L=256 fixed-count exceptional sample probability bound at beta=0  ',sampling())
    negative_controls(*alloy())
