"""PC-11338. Reproduce the finite certificates in proof.md. Python 3.8+."""
from fractions import Fraction as F
from math import isqrt
from itertools import product


class Failure(Exception):
    pass


def need(b, message):
    if not b:
        raise Failure(message)


# Endpoints rounded OUT, including intermediates. Never use binary floats.
SCALE = 10**36


def down(q):
    return F((q*SCALE)//1, SCALE)


def up(q):
    return -down(-q)


class I:
    def __init__(self, l, h=None):
        self.l = down(F(l))
        self.h = up(F(l if h is None else h))
        need(self.l <= self.h, 'backwards interval')

    def __neg__(self):
        return I(-self.h, -self.l)

    def __add__(self, b):
        b = interval(b)
        return I(self.l + b.l, self.h + b.h)

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-interval(b))

    def __rsub__(self, b):
        return (-self) + b

    def __mul__(self, b):
        b = interval(b)
        terms = [x*y for x in (self.l, self.h) for y in (b.l, b.h)]
        return I(min(terms), max(terms))

    __rmul__ = __mul__

    def __truediv__(self, b):
        b = interval(b)
        need(b.l*b.h > 0, 'zero in divisor')
        return self * I(1/b.h, 1/b.l)

    def __rtruediv__(self, b):
        return interval(b) / self

    def root(self):
        need(self.l >= 0, 'negative radicand')
        lo = isqrt((self.l*SCALE*SCALE)//1)
        hi = isqrt((self.h*SCALE*SCALE)//1)+1
        return I(F(lo, SCALE), F(hi, SCALE))


def interval(x):
    return x if isinstance(x, I) else I(x)


def sq(x):
    return x*x


def atan(x):
    # Alternating partial sums through degree 95 and 97.
    x = interval(x)
    need(0 <= x.l <= x.h <= F(1, 3), 'atan domain')
    p, v = x, I(0)
    for k in range(48):
        v += p/(2*k+1)
        p = -p*x*x
    return I(v.l, (v+p/97).h)


PI = 16*atan(F(1, 5)) - 4*atan(F(1, 239))


def exp_pos(x):
    y = interval(x)/64
    need(0 <= y.l <= y.h <= 1, 'exp domain')
    term, s = I(1), I(1)
    for j in range(1, 37):
        term = term*y/j
        s += term
    # Remainder bounded by twice the next term.
    s = I(s.l, (s+2*term*y/37).h)
    for _ in range(6):
        s = sq(s)
    return s


def fixed(q, n=8, upper=False):
    q = F(q)
    units = 10**n
    u = -((-q*units)//1) if upper else (q*units)//1
    return ('-' if u < 0 else '')+str(abs(u)//units)+'.'+str(abs(u)%units).zfill(n)


def show(x, n=8):
    return '['+fixed(x.l, n)+', '+fixed(x.h, n, True)+']'


# arXiv:2511.01623 Table 5, Pi33, [err], Pi88/3, [err], units 1e-5.
HALF = F(1, 2)
DATA = {
    0: (0, 0, '0', '0'),
    HALF: (2310, 20, '479.1', '7.3'),
    1: (3258, 19, '740.4', '9.3'),
    2: (4256, 23, '1041.5', '9.0'),
    3: (4835, 25, '1228.2', '9.5'),
    4: (5257, 20, '1364.3', '9.6'),
    6: (5829, 21, '1552.6', '8.9'),
    9: (6390, 24, '1736.5', '9.2'),
    12: (6784, 25, '1869.9', '9.7'),
}
M0, M1 = F('.1349'), F('.1351')
M = I(M0, M1)
T = 4*sq(M)
SLOPE = I('1.60', '2.10')


def polarization(k, spread=3):
    v, e, w, f = map(F, DATA[k])
    z, r = v+w, spread*(e+f)
    return I(z-r, z+r)/100000


def hvp(coeffs):
    need(sum(coeffs.values()) == 0, 'constant subtraction did not cancel')
    return 12*sq(PI)*sum((v*polarization(k) for k, v in coeffs.items()), I(0))


def budget(a, b):
    return hvp({a: -1, b: 1})


def A(c):
    return (T.root()+(T+c).root())/2


def r(c):
    return c/(4*sq(A(c)))


def jet(a, b):
    # g(0)^2 and g'(0)/g(0)
    u2 = PI*T*(b-a)/(128*sq(A(a)*A(b)))
    D = -F(3, 2)-r(a)-r(b)+4*T*SLOPE
    need(D.h < 0, 'unexpected jet sign')
    return u2, D


def energy_peak(a, b):
    return (((I((a+b)**2 + 12*a*b)).root()-a-b)/6).root()


def audit_normalization(divisor=128, jac_power=3):
    # Check the boundary identity for generic rational half-angle pairs,
    # including a=0 and the beta^2 slack factor. Compare directly to d s/d theta.
    for a, b in [(0, HALF), (1, 9), (2, 9), (4, 12), (6, 12)]:
        for sin, cos in [(F(3, 5), F(4, 5)), (F(12, 13), F(5, 13))]:
            t = I('.0729')
            s = t/sq(cos)
            jac = t*sin/cos**jac_power
            direct = PI*jac*F(sin**3, 4)*(b-a)/((s+a)*(s+b))
            def factor(k):
                z = (t.root()+(t+k).root())/2
                q = k/(4*sq(z))
                return sq(z)*(1+2*q*(2*sq(cos)-1)+sq(q))
            outer = PI*t*(b-a)*(2*sin)**4*(2*cos)/(divisor*factor(a)*factor(b))
            diff = outer-direct
            need(diff.l <= 0 <= diff.h and diff.h-diff.l < F(1, 10**30),
                 'phase space or Jacobian')
            for c, d in [(1, F('.45')), (3, F('.84')), (HALF, F('.19'))]:
                e = factor(c-2*d)/(2*factor(c))-(HALF-d/(s+c))
                need(e.l <= 0 <= e.h, 'slack factor')
            e = (HALF-t/(2*s))-sq(sin)/2
            need(e.l <= 0 <= e.h, 'threshold slack')


# Physical floors. Constants in the rational minorants of proof.md.
def settings(a):
    contact = {1: (3, F('.466')), 2: (HALF, F('.19'))}.get(a, (1, F('.269')))
    wide = (3, F('.84')) if a == 1 else (1, F('.45'))
    return contact, wide, (0, 2*sq(M0))


def wide_polynomial(c, d):
    # P(y) = 2m(y-m)(y^2+c)-dy^2 >=0 throughout [2m,infinity).
    # Bernstein coefficients on [2m,2] by subdivision and Taylor tail.
    m = M0
    def value(y):
        return 2*m*(y-m)*(sq(y)+c)-d*sq(y)
    def deriv(y):
        return 2*m*(3*sq(y)-2*m*y+c)-2*d*y
    for j in range(64):
        x, y = [2*m+(2-2*m)*k/64 for k in (j, j+1)]
        need(min(value(x), value(x)+(y-x)*deriv(x)/3,
                 value(y)-(y-x)*deriv(y)/3, value(y)) >= 0, 'wide minorant')
    need(min(value(2), deriv(2), 12*m-2*sq(m)-d, 2*m) >= 0, 'wide tail')


def minorants():
    for a in (1, 2, 4, 6):
        (c, d), (v, w), (o, e) = settings(a)
        need(0 < d and d*d <= 4*c*sq(M0), 'self minorant')
        need(c >= 2*d and v >= 2*w, 'slack sign')
        wide_polynomial(v, w)
        need(o == 0 and e == 2*sq(M0), 'tetrahedral minorant')


def coefficients(a, b, c, d, q, flip=False):
    # For h=d/(s+c), integral K_ab (h-q) R equals 12 pi^2 sum coeff Pi.
    u = -d/(c-a)+q
    v = d/(c-b)-q
    return {a: u, b: v if not flip else -v, c: -u-v}


def check_poles(a, b, c, d, q, flip=False):
    terms = coefficients(a, b, c, d, q, flip)
    for s in (F(1, 8), F(1), F(13), F(1000)):
        got = -sum(v/(s+k) for k, v in terms.items())
        want = (b-a)/((s+a)*(s+b))*(d/(s+c)-q)
        need(got == want, 'partial fractions')


def joint(a, b, c, d, q):
    check_poles(a, b, c, d, q)
    u2, D = jet(a, b)
    if c == 0:  # 1/2 - 2m^2/s, m the actual mass
        u2, D = u2/8, D-1
    else:
        u2, D = u2*sq(A(c-2*d)/A(c))/2, D+r(c-2*d)-r(c)
    excess = u2*(1+sq(D))
    return hvp(coefficients(a, b, c, d, q))+excess


# Rounded down goals: pi fraction, self contact, 90 degree and tetrahedral tails.
ROWS = {
    (1, 9):  (153, 690, 1180, 289),
    (2, 9):  (120, 613, 913, 230),
    (4, 12): (85, 499, 805, 167),
    (6, 12): (70, 419, 676, 136),
}


def broad_rows():
    for (a, b), floors in ROWS.items():
        B = budget(a, b)
        u2, D = jet(a, b)
        p = u2*(1+sq(D))/B
        need(B.l > 0 and p.l >= F(floors[0], 10000), 'broad pion floor')
        print('K(%d,%d) mode_Q=%s  total=%s  pion certificate=%s' %
              (a, b, show(energy_peak(a, b), 4), show(B, 5), show(p, 6)))
        margins = []
        for (c, d), n in zip(settings(a), floors[1:]):
            gap = joint(a, b, c, d, F(n, 10000))
            need(gap.l > 0, 'joint floor '+str((a, b, n, show(gap, 10))))
            margins.append(fixed(gap.l))
        print('  lower x 10000 (p, self, T90, Ttet) =', *floors,
              ' | joint margins >=', *margins)
        floor = F(floors[0], 10000)
        print('  a_E >=', fixed((3*floor-1)/2, 5), '| endpoint(-1) >=',
              fixed(floor/2, 5), '| V(120 < chi < 180 deg) <=', fixed((1-floor)/2, 5))


def arc_moments(low, high):
    # Positive-angle arc and its reflection, C.M. energies low to high.
    def halfpoint(Q):
        q = T.root()/(Q*Q-T).root()
        return atan(q), 2*q/(1+sq(q))
    x, y = halfpoint(low)
    X, Y = halfpoint(high)
    return 2*(x-X)/PI, (Y-y)/PI


def tilted(a, b, low, high, L, sign=1):
    alpha, beta = arc_moments(low, high)
    need(alpha.l > 0 and beta.h < 0, 'arc orientation')
    u2, D = jet(a, b)
    return u2*exp_pos(alpha*L)*(1+sq(D+sign*beta*L))


def window(a, b, low, high, L, sign=1):
    gap = tilted(a, b, low, high, L, sign)-budget(a, b)
    need(gap.l > 0, 'tilted norm below budget')
    return 1/exp_pos(I(L)), gap


def compact_rows():
    alpha, beta = arc_moments(1, 3)
    print('Q in [1,3]  alpha='+show(alpha)+'  beta='+show(beta))
    for a, b, L, floor in [(0, HALF, F('16.5'), F(68, 10**9)),
                           (2, 9, F('26'), F(510, 10**14)),
                           (4, 12, F('28.3'), F(512, 10**15))]:
        p, gap = window(a, b, 1, 3, L)
        need(p.l >= floor, 'direct compact fraction')
        print('  K(%s,%s) L=%s  p >= %s  norm margin >= %s' %
              (a, b, fixed(L, 1), fixed(p.l, 15), fixed(gap.l)))
        if a == 0:
            need(p.l > F(68, 10**9), 'auxiliary fraction')
            flat = p.l/19
            need(flat >= F(35, 10**10), 'flat fraction')
            print('  flat R dQ via K(0,1/2) p >=', fixed(flat, 15))
    # A narrower window and a shorter tilt that fails even for the whole box.
    p, gap = window(0, HALF, 1, 2, F(22))
    need(p.l >= F(278, 10**12), 'narrow window fraction')
    print('Q in [1,2]  K(0,1/2) L=22  p >=', fixed(p.l, 15),
          ' norm margin >=', fixed(gap.l))
    need((tilted(0, HALF, 1, 3, 15)-budget(0, HALF)).h < 0, 'root lower bracket')


def transfer_rows():
    # For the 1-3 window, use the K(0,1/2) budget for three other weights.
    # A lower log tilt, increasing with Q. Sum jumps to avoid cancellation.
    cases = [
        ('flat', None, [30, 25, 20, 16, 12, 9, 6, 3], '18.6', 83),
        ('K(2,9)', (2, 9), [22, 17, 13, 9, 7, 5, 3, 2], '18', 152),
        ('K(4,12)', (4, 12), [27, 20, 16, 12, 9, 6, 4, 2], '18.3', 112),
    ]
    def weight(Q, poles):
        s = Q*Q
        if poles is None:
            return Q*(s+HALF)
        a, b = poles
        need(min(a, b) > HALF, 'weight monotonicity')
        return s*(s+HALF)/((s+a)*(s+b))
    for name, poles, offsets, power, digits in cases:
        L, prev, l0, l1 = F(power), F(0), I(0), I(0)
        need(len(offsets) == 8, 'incomplete partition')
        for j, n in enumerate(offsets):
            Q = 1+F(j, 4)
            w = weight(Q, poles)/weight(F(3), poles)
            step = L-F(n, 10)
            need(step > prev and (w*exp_pos(I(F(n, 10)))).l >= 1, 'unsafe tilt')
            x, y = arc_moments(Q, 3)
            l0 += (step-prev)*x
            l1 += (step-prev)*y
            prev = step
        u2, D = jet(0, HALF)
        gap = u2*exp_pos(l0)*(1+sq(D+l1))-budget(0, HALF)
        need(gap.l > 0, 'transfer margin')
        pf = F(digits, 10**10)
        need((1/exp_pos(I(L))).l >= pf, 'transfer floor')
        print('  clipped', name, 'L='+power, 'p >=', fixed(pf, 10),
              ' norm margin >=', fixed(gap.l))
    r0 = M0/3
    need(22*M1 <= 3 < 23*M0, 'multiplicity')
    need(2*r0*(1-r0) > F('.0858') and 2*sq(r0) > F('.00404'), 'compact tails')


def extremizer():
    # Exact synthetic arc at rational cosine endpoints, L=4.
    # Independently integrate the two-mode numerator on the arc and complement.
    m = I('.135')
    a = I(1)/3
    b = -I(3).root()/(2*PI)
    L = 4
    e = exp_pos(I(L))
    u2 = m
    D = -2
    v = D+L*b
    n = u2*exp_pos(a*L)
    B = n*(1+sq(v))
    M = n*(a*(1+sq(v))+2*b*v)/e
    N = n*((1-a)*(1+sq(v))-2*b*v)
    residual = B-M-N
    achieved = M/(M+residual)
    diff = achieved-1/e
    need(min(M.l, N.l, residual.l) > 0, 'extremizer positivity')
    need(diff.l <= 0 <= diff.h and diff.h-diff.l < F(1, 10**29), 'extremizer ratio')
    print('Synthetic extremizer, achieved share =', show(achieved, 13))


def histogram(event, self_pairs=True, ordered=True):
    # Directions in these rational fixtures all have unit length.
    need(sum(w for w, n in event) == 1, 'fixture normalization')
    counts = {}
    for i, (u, n) in enumerate(event):
        for j, (v, m) in enumerate(event):
            if (not self_pairs and i == j) or (not ordered and i > j):
                continue
            x = sum(p*q for p, q in zip(n, m))
            counts[x] = counts.get(x, F(0)) + u*v
    need(sum(counts.values()) == 1, 'histogram normalization')
    return counts


PAIR = [(HALF, (i, 0, 0)) for i in (1, -1)]


def events():
    need(histogram(PAIR) == {-1: HALF, 1: HALF}, 'two body')
    tri = [(F(3, 12), (1, 0, 0)), (F(4, 12), (0, 1, 0)),
           (F(5, 12), (-F(3, 5), -F(4, 5), 0))]
    hist = histogram(tri)
    need(hist == {1: F(25, 72), 0: F(1, 6), -F(3, 5): F(5, 24),
                  -F(4, 5): F(5, 18)}, 'triangle')
    octa = [(F(1, 6), tuple((k == j)*i for k in range(3)))
            for i in (1, -1) for j in range(3)]
    need(histogram(octa) == {1: F(1, 6), 0: F(2, 3), -1: F(1, 6)}, 'right angles')
    # Rational Gram matrix of a regular tetrahedron on the unit sphere.
    need((4+12*F(-1, 3)) == 0, 'simplex')
    for k in (2, 3, 4):
        need(F(1, k)-(1-F(1, k))/3 >= 0, 'Caratheodory')
    # Pointwise spin and harmonic checks on a nonsymmetric event.
    c2 = sum(p*(3*x*x-1)/2 for x, p in hist.items())
    for axis in range(3):
        a = sum(w*(3*sq(n[axis])-1) for w, n in tri)/2
        need(-HALF <= a <= 1 and sq(a) <= c2, 'spin bound')
    print('Ordered pairs: line, triangle, octahedron and simplex checks passed')


def box_check(spread):
    # Exhaust corners for a nontrivially signed linear combination.
    co = coefficients(2, 9, 1, F('.45'), F('.0913'))
    bound = sum(v*polarization(k, spread) for k, v in co.items())
    tested = []
    for signs in product((-1, 1), repeat=2*len(co)):
        val = F(0)
        for j, (k, v) in enumerate(co.items()):
            z, e, w, f = map(F, DATA[k])
            val += v*(z+3*e*signs[2*j]+w+3*f*signs[2*j+1])/100000
        tested.append(val)
    need(bound.l <= min(tested) and bound.h >= max(tested), 'uncovered box corner')
    need(max(tested)-min(tested) > bound.h-bound.l-F(1, 10**30), 'loose enclosure')


def atanh(x):
    # Apply the half-argument identity four times before using the series.
    need(0 < x.l and x.h < 1, 'atanh domain')
    for _ in range(4):
        x = x/(1+(1-sq(x)).root())
    need(x.h < F(1, 3), 'atanh reduction')
    a, total = x, I(0)
    for j in range(40):
        total += a/(2*j+1)
        a = a*sq(x)
    return 16*I(total.l, (total+a/(81*(1-sq(x)))).h)


def poly_product(p, q):
    out = [F(0)]*(len(p)+len(q)-1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i+j] += x*y
    return out


def witness_pion(c, t, h, k, end=1):
    # |1+h z+k z^2|^2 at cos(theta) = 1-2 y^2, in powers of y^2.
    q = [sq(1+h+k), -4*h*(1+k)-16*k, 16*k]
    poly = poly_product([0, 0, 16, -32, 16], q)
    D = I(1+t/c)
    end = interval(end)
    moment = atanh(end/D.root())/D.root()
    power = end
    integral = I(0)
    for j, coeff in enumerate(poly):
        if j:
            moment = D*moment-power/(2*j-1)
            power *= sq(end)
        need(moment.l > 0, 'integral sign')
        integral += coeff*moment
    ans = 100000*integral/(24*sq(PI))
    need(ans.l > 0 and ans.h-ans.l < F(1, 10**22), 'pion witness precision')
    return ans


def four_body(normal):
    # Each triple divided by sqrt(norm) is a unit vector. The z-axis spin
    # projector will also give zero a_E on the tetrahedron by isotropy.
    if normal:
        vecs, norm = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0)], 1
    else:
        vecs = [(x, y, x*y) for x, y in product((-1, 1), repeat=2)]
        norm = 3
    need(all(sum(col) == 0 for col in zip(*vecs)), 'momentum closure')
    freq = {}
    for v, w in product(vecs, repeat=2):
        x = F(sum(i*j for i, j in zip(v, w)), norm)
        freq[x] = freq.get(x, 0)+F(1, 16)
    spin = sum(3*F(v[2]**2, norm)-1 for v in vecs)/8
    tail = sum(v for x, v in freq.items() if x <= F(-1, 3))
    mid = sum(v for x, v in freq.items() if F('-.4') <= x <= F('-.3'))
    return spin, tail, mid


def witness(scale=1):
    mass, h, k = F('.135'), F('-1.46'), F('.64')
    t = 4*sq(mass)
    need(M.l <= mass <= M.h and SLOPE.l <= (2+h)/(4*t) <= SLOPE.h,
         'witness charge and mass')
    need(1+2*h+3*k == 0, 'witness threshold derivative')
    vector = [(F('.8'), 2745*scale), (F('1.001'), 812), (F('8.999'), 3317), (40, 1452)]
    scalar = [(F('.7'), 346), (F('1.001'), 727), (5, 881), (50, 1286)]
    need(all(s > 16*sq(mass) and v > 0 for s, v in vector+scalar),
         'four-particle support')
    def extra(c, atoms):
        return sum(F(c)*v/(s+c) for s, v in atoms)
    max_v, max_s = F(0), F(0)
    pion = {}
    for c, row in DATA.items():
        if c == 0:
            continue
        v, e, w, f = map(F, row)
        pion[c] = witness_pion(c, t, h, k)
        dev = (pion[c]+extra(c, vector)-v)/e
        max_v = max(max_v, abs(dev.l), abs(dev.h))
        max_s = max(max_s, abs(extra(c, scalar)-w)/f)
    need(max_v < F('.23') and max_s < F('.17'), 'joint moment witness')
    rate = pion[9]-pion[2]
    p = rate/(rate+extra(9, vector+scalar)-extra(2, vector+scalar))
    tetra, plane = four_body(False), four_body(True)
    need(tetra == (0, F(3, 4), F(3, 4)) and plane == (-HALF, F(1, 4), 0),
         'four-particle angular fixture')
    da, dt, dm = [x-y for x, y in zip(tetra, plane)]
    need(da == dt, 'tail and spin separation')
    separation = (1-p)*da
    need(p.l > 0 and separation.l > F('.47'), 'angular witness separation')
    print('Feasible spectrum | max deviations in quoted errors <=',
          fixed(max_v, 5, True), fixed(max_s, 5, True))
    print('  K(2,9) witness p =', show(p), '| Ttet and a_E separations =',
          show(separation))


    atoms = [(s, v) for s, v in vector+scalar if 1 <= s <= 9]
    def clipped(c):
        def upto(s):
            return witness_pion(c, t, h, k, (1-I(t)/s).root())
        return upto(9)-upto(1)
    part = clipped(9)-clipped(2)
    cut = part/(part+extra(9, atoms)-extra(2, atoms))
    need(0 < cut.l <= cut.h < F('.012'), 'compact angular witness')
    need((dm*(1-cut)).l > F('.74'), 'interior bin separation')
    print('  K(2,9) clipped p =', show(cut), '| Ttet and a_E separations =',
          show((1-cut)*da), '| interior bin =', show(dm*(1-cut)))


def negative_controls():
    tests = [
        ('double phase space', lambda: audit_normalization(divisor=64)),
        ('wrong angular Jacobian', lambda: audit_normalization(jac_power=2)),
        ('flip a pole residue', lambda: check_poles(2, 9, 1, F('.45'), F('.0913'), True)),
        ('overstate 90-degree minorant', lambda: wide_polynomial(1, HALF)),
        ('reverse first arc moment', lambda: window(0, HALF, 1, 3, F('16.5'), -1)),
        ('understate input errors', lambda: box_check(1)),
        ('double first residual mass', lambda: witness(2)),
        ('omit self-pairs', lambda: histogram(PAIR, self_pairs=False)),
        ('count unordered pairs', lambda: histogram(PAIR, ordered=False)),
        ('raise tetrahedral bound',
         lambda: need(joint(2, 9, 0, 2*sq(M0), F('.0231')).l > 0, 'insufficient margin')),
    ]
    for label, test in tests:
        try:
            test()
        except Failure as err:
            print('REJECT:', label, '-', err)
        else:
            raise Failure('negative control survived: '+label)
    print('Negative controls rejected:', len(tests))


def main():
    print('PC-11338 | interval certificates conditional on proof.md inputs')
    need(F('3.14159265358979323846') < PI.l < PI.h < F('3.14159265358979323847'), 'pi')
    need(SLOPE.l <= F('.430')/(6*sq(F('.19732698'))) <= SLOPE.h, 'slope units')
    audit_normalization()
    minorants()
    box_check(3)
    print('Phase space, kernel identities, polynomial minorants and box corners passed')
    broad_rows()
    compact_rows()
    transfer_rows()
    extremizer()
    events()
    witness()
    negative_controls()
    print('PASS | finite calculations only; no gauge ensembles generated')


if __name__ == '__main__':
    main()
