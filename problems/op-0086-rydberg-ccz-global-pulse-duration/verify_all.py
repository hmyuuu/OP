#!/usr/bin/env python3
"""OP-0086. Rigorous bounds, Python standard library, no search or floating point."""
from fractions import Fraction
from math import factorial, isqrt, prod
from pathlib import Path

from threshold import verify_threshold

HERE = Path(__file__).resolve().parent
Q = 10**80


class Rejected(Exception):
    pass


def require(ok, msg):
    if not ok:
        raise Rejected(msg)


def fmt(n, digits=20):
    """Truncate an integer in units of 1/Q for display."""
    return ('-' if n < 0 else '') + str(abs(n)//Q) + '.' + str(abs(n)%Q).zfill(80)[:digits]


class I:
    """Closed intervals [l/Q,h/Q]. Only ever round out."""
    __slots__ = ('l', 'h')

    def __init__(self, l, h):
        require(l <= h, 'unordered endpoints')
        self.l, self.h = l, h

    def __neg__(self):
        return I(-self.h, -self.l)

    def __add__(self, y):
        y = box(y)
        return I(self.l + y.l, self.h + y.h)

    __radd__ = __add__

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return y + (-self)

    def __mul__(self, y):
        if type(y) is int:
            if y >= 0:
                return I(self.l*y, self.h*y)
            return -self * (-y)
        a, b, c, d = self.l, self.h, y.l, y.h
        p = a*c, a*d, b*c, b*d
        return I(min(p)//Q, -((-max(p))//Q))

    __rmul__ = __mul__

    def __truediv__(self, y):
        if type(y) is int and y > 0:
            return I(self.l//y, -((-self.h)//y))
        y = box(y)
        if y.h < 0:
            return (-self)/(-y)
        require(y.l > 0, 'division by interval containing zero')
        return I(self.l*Q//(y.h if self.l >= 0 else y.l),
                 -((-self.h*Q)//(y.l if self.h >= 0 else y.h)))

    def __rtruediv__(self, y):
        return box(y)/self

    def __abs__(self):
        if self.l >= 0:
            return self
        if self.h <= 0:
            return -self
        return I(0, max(-self.l, self.h))

    def __pow__(self, n):
        require(type(n) is int and n >= 0, 'invalid power')
        x = box(1)
        for _ in range(n):
            x = x*self
        return x

    def sqrt(self):
        require(self.l >= 0, 'negative radicand')
        return I(isqrt(self.l*Q), isqrt(self.h*Q)+1)

    def __repr__(self):
        unit = 10**60
        return '['+fmt(self.l//unit*unit)+', '+fmt(-((-self.h)//unit)*unit)+']'


def box(x):
    if isinstance(x, I):
        return x
    if type(x) is int:
        return I(x*Q, x*Q)
    require(type(x) in (str, Fraction), 'unexpected scalar')
    f = Fraction(x)
    return box(f.numerator)/f.denominator


def pi():
    def atan(q):
        a = sum(Fraction((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(64))
        return I(box(a).l, box(a + Fraction(1, 129*q**129)).h)
    return 16*atan(5)-4*atan(239)


PI = pi()
P2 = PI*PI


def trig(x):
    """Return (cos,sin); both degree 24 Taylor polynomials at x/2^k."""
    k = 0
    while abs(x).h > Q//16:
        x = x/2
        k += 1
    z = -x*x
    c, s = box(1), box(1)
    for j in range(24, 0, -2):
        c = 1 + c*z/(j*(j-1))
        if j <= 22:
            s = 1 + s*z/(j*(j+1))
    e = (abs(x)**25/factorial(25)).h
    err = I(-e, e)
    c, s = c+err, x*s+err
    for _ in range(k):
        c, s = c*c-s*s, 2*c*s
    return c, s


# -------- Lower certificate. See proof.md for the contour and tail formulas.
LOWER = '10.813394220002'
SHIFT = box('30.385')
V = box('0.794942')
B = box('0.6066855')
N = 512
ORDER = 9


def read_nodes():
    return [box(int(n))/10**7 for n in (HERE/'nodes.txt').read_text().split()]


def power_sums(n, length):
    """Intervals for sum_{j>n} (j*pi)^(-2k), k=1,...,length."""
    # -2 times the complete sums are the nonconstant coefficients of x cot x.
    a = [Fraction(1)]
    for k in range(1, length+1):
        a.append(Fraction((-1)**k, factorial(2*k)) -
                 sum(a[k-i]*Fraction((-1)**i, factorial(2*i+1))
                     for i in range(1, k+1)))
    sums = [box(-x/2) for x in a[1:]]
    for j in range(1, n+1):
        u = 1/(P2*(j*j))
        term = u
        for i in range(length):
            sums[i] -= term
            term *= u
    require(all(z.l > 0 for z in sums), 'unresolved power sum')
    return sums


def tail(w, changes, n=N, order=ORDER):
    """Two positive sums. Last coefficient encloses the whole series remainder."""
    u = I(0, (1/(P2*(n+1)**2)).h)
    # Multiply f by (1-a*u)/(1-b*u), with u ranging over the interval above.
    def times(f, a, b):
        den = 1-b*u
        require(den.l > 0, 'tail denominator')
        g = [f[0]]
        t = f[0]
        for x in f[1:-1]:
            g.append(x+(b-a)*t)
            t = x+b*t
        g.append(f[-1]+(b-a)*(t+u*f[-1])/den)
        return g

    f = [box(1)] + [box(0)]*order
    for j in range(1, 5):
        f = times(f, P2*j*j, box(0))
    for j, delta in enumerate(changes, 5):
        f = times(f, P2*j*j, P2*j*j+SHIFT-delta)
    for k in (0, 1, 1, 2, 2, 3, 3):
        f = times(f, box(0), SHIFT+k*w)
    p = times(f, SHIFT+2*w, box(0))
    q = times(f, box(0), SHIFT+2*w)
    powers = power_sums(n, order+3)
    a = sum(x*y for x, y in zip(p, powers))
    b = sum(x*y for x, y in zip(q, powers[2:]))
    return (1+B*B)*a/(B*w), (w*w*b-a)/(B*w)


def lower(duration, changes):
    require(0 < len(changes) < N-4, 'node count')
    w = (box(duration)/2)**2
    X = [w, 2*w, 3*w]
    m = len(changes)+4
    base = [P2*j*j-SHIFT for j in range(1, m+1)]
    moved = [P2*j*j-d for j, d in enumerate(changes, 5)]
    chain = [box(0)] + X + moved + [P2*(m+1)**2-SHIFT]
    require(all(a.h < b.l for a, b in zip(chain, chain[1:])), 'pole order')

    # h(s), h'(s)/h(s) at zero and the three double poles.
    def eval_h(s):
        x = (s+SHIFT).sqrt()
        c, t = trig(x)
        y = t/x
        d = (c/t-1/x)/(2*x)
        for a in base[:4]:
            y /= s-a
            d -= 1/(s-a)
        for a, r in zip(base[4:], moved):
            y *= (s-r)/(s-a)
            d += 1/(s-r)-1/(s-a)
        return y, d

    h0 = eval_h(box(0))[0]
    a = 1/(prod(X)**2*h0)
    L = [box(0), 3*a, box(0), -2*a]
    for k, s in enumerate(X, 1):
        h, dh = eval_h(s)
        diff = [s-y for i, y in enumerate(X, 1) if i != k]
        z = 1/(s*prod(diff)**2*h)
        L[0] += (2-k)*z/w
        L[2] -= (2-k)*z/w
        L[int(k == 2)] += z*(1/s+dh+sum(2/x for x in diff))

    # Residues at simple poles. Majorize their moduli by A0+A2*v^2.
    A0, A2 = tail(w, changes)
    for j in range(5, N+1):
        if j <= m:
            s = moved[j-5]
            x = (s+SHIFT).sqrt()
            # h'(s) by omitting the vanishing numerator factor.
            hp = trig(x)[1]/x
            for a in base[:4]:
                hp /= s-a
            for i, (a, r) in enumerate(zip(base[4:], moved), 5):
                hp *= (s-r)/(s-a) if i != j else 1/(s-a)
        else:
            s = P2*j*j-SHIFT
            hp = box((-1)**j)/(2*(s+SHIFT))
            for a in base[:4]:
                hp /= s-a
            for a, r in zip(base[4:], moved):
                hp *= (s-r)/(s-a)
        d = (s/w-2)**2
        t = (d+(1-d)*V*V).sqrt()
        weight = 1/abs(s*prod(s-x for x in X)**2*hp)
        A0 += weight*(d+t*t)/(2*t)
        A2 += weight*(1-d)/(2*t)

    p = L[:]
    p[0] -= A0
    p[2] -= A2
    # A positive lower bound on p for every -1 <= v <= 1.
    a, b, c, d = p
    value = a+V*(b+V*(c+V*d))
    slope = b+V*(2*c+V*3*d)
    curvature = c+(2*V+I(-Q, Q))*d
    require(curvature.l > 0, 'curvature')
    margin = value-abs(slope)**2/(4*curvature)
    require(margin.l > 0, 'phase separation')
    return p, value, slope, curvature, margin


# -------- Upper certificate. Eight blocks, seven relative phase shifts and S.
class C:
    __slots__ = ('r', 'i')

    def __init__(self, r, i=0):
        self.r, self.i = box(r), box(i)

    def __neg__(self):
        return C(-self.r, -self.i)

    def __add__(self, y):
        return C(self.r+y.r, self.i+y.i)

    def __sub__(self, y):
        return C(self.r-y.r, self.i-y.i)

    def __mul__(self, y):
        return C(self.r*y.r-self.i*y.i, self.r*y.i+self.i*y.r)

    def bar(self):
        return C(self.r, -self.i)

    def scale(self, x):
        return C(self.r*x, self.i*x)

    def times_i(self):
        return C(-self.i, self.r)


def cis(x):
    return C(*trig(x))


UNIT = C(1), C(0)
ZERO = C(0), C(0)


def compose(left, right):
    # Pairs represent [[g,-conj(r)],[r,conj(g)]], valid also for derivatives.
    a, b = left
    c, d = right
    return a*c-b.bar()*d, b*c+a.bar()*d


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def ramps(duration, vertices):
    """Return eight block products and time derivatives in each sector."""
    n = len(vertices)-1
    require(n > 0 and n % 8 == 0, 'ramp count')
    data = []
    for x, y in zip(vertices, vertices[1:]):
        z = (y-x)/2
        data.append((z, cis(z), -cis(-(x+y)/2).times_i()))
    answer = []
    for k in range(1, 4):
        da = box(k).sqrt()/(2*n)
        a = da*box(duration)
        blocks = []
        p, dp = UNIT, ZERO
        for j, (z, e, f) in enumerate(data, 1):
            w2 = a*a+z*z
            w = w2.sqrt()
            c, s = trig(w)
            sinc = s/w
            dc = -sinc*a*da
            dsinc = (c-sinc)*a*da/w2
            seg = e*C(c, -z*sinc), f.scale(a*sinc)
            dseg = e*C(dc, -z*dsinc), f.scale(da*sinc+a*dsinc)
            dp = add(compose(seg, dp), compose(dseg, p))
            p = compose(seg, p)
            if j % (n//8) == 0:
                blocks.append((p, dp))
                p, dp = UNIT, ZERO
        answer.append(blocks)
    return answer


def evaluate(blocks, shifts):
    require(len(shifts) == 7, 'phase shift count')
    es = [cis(-box(t)) for t in shifts]+[C(1)]
    G, R, DG, DR = [], [], [], []
    for sector in blocks:
        p = UNIT
        derivatives = [ZERO]*8
        for j, (((a, b), (da, db)), e) in enumerate(zip(sector, es)):
            seg = a, b*e
            derivatives = [compose(seg, y) for y in derivatives]
            if j < 7:
                derivatives[j] = compose((C(0), -seg[1].times_i()), p)
            derivatives[7] = add(derivatives[7], compose((da, db*e), p))
            p = compose(seg, p)
        G.append(p[0])
        R.append(p[1])
        DG.append([x for x, y in derivatives])
        DR.append([y for x, y in derivatives])
    F = [r.r for r in R]+[r.i for r in R]
    J = [[x.r for x in row] for row in DR]+[[x.i for x in row] for row in DR]
    h = G[0].bar()
    phases = []
    for k, sign, power in [(2, -1, h), (3, 1, h*h)]:
        y = G[k-1].scale(sign)
        p = y*power*h
        phases.append(p.r)
        F.append(p.i)
        J.append([(d.scale(sign)*power*h + (y*power*b.bar()).scale(k)).i
                  for d, b in zip(DG[k-1], DG[0])])
    return F, J, phases


def approximate_inverse(J):
    """Rational inverse of rounded entries. Never assumed exact for J."""
    rows = [[Fraction((x.l+x.h)*10**25//(2*Q), 10**25) for x in row] +
            [Fraction(int(i == j)) for j in range(8)] for i, row in enumerate(J)]
    for j in range(8):
        k = max(range(j, 8), key=lambda i: abs(rows[i][j]))
        rows[j], rows[k] = rows[k], rows[j]
        pivot = rows[j][j]
        require(pivot != 0, 'singular rounded Jacobian')
        rows[j] = [x/pivot for x in rows[j]]
        for i in range(8):
            if i != j:
                rows[i] = [x-rows[i][j]*y for x, y in zip(rows[i], rows[j])]
    return [[box(Fraction(x*10**25//1, 10**25)) for x in row[8:]] for row in rows]


S0 = '10.8133942200059712338257428543960'
OFFSETS = ['0.0000000012260188880552469742040',
           '-0.0000000002668520976864504131666',
           '-0.0000000000089039940122410743099',
           '-0.0000000003749103305993732692091',
           '0.0000000006128293493322441216344',
           '0.0000000002507031075975768684994',
           '-0.0000000000374153379629633871436']
UPPER = '10.813394220006'


def norm(xs):
    return sum(abs(x)**2 for x in xs).sqrt()


def certify(data, A, limit):
    F, J, phases = data
    rho = box('1e-24')
    eta = norm(F)
    a = norm(x for row in A for x in row)
    eps = norm(sum(x*y for x, y in zip(row, col))-int(i == j)
               for i, row in enumerate(J) for j, col in enumerate(zip(*A)))
    radius = a*rho
    contraction = eps+10000*a*a*rho
    require((box(S0)-radius).l > 0 and (box(S0)+radius).h < 11*Q, 'time domain')
    require((eta+contraction*rho).h < rho.l, 'contraction test')
    require(all((x-48*radius).l > 0 for x in phases), 'gate signs')
    require((box(S0)+radius).h < box(limit).l, 'upper endpoint')
    return eta, a, eps, radius, contraction, phases


def negative(name, reason, test):
    try:
        test()
    except Rejected as err:
        require(str(err) == reason, 'unexpected failure of '+name+': '+str(err))
        print('PASS  Rejected', name, '(%s)' % reason)
        return
    raise Rejected('negative control accepted: '+name)


def rotating_blocks(duration, vertices):
    """Second implementation. Leave the state in a rotating frame within blocks."""
    n = len(vertices)-1
    length = n//8
    answer = []
    for k in (1, 2, 3):
        a = box(k).sqrt()*duration/(2*n)
        blocks = []
        for first in range(0, n, length):
            g, r = cis(-vertices[first]/2), C(0)
            for j in range(first, first+length):
                z = (vertices[j+1]-vertices[j])/2
                b = (z*z+a*a).sqrt()
                c, s = trig(b)
                # Multiply by cos(b) I - i sinc(b) [[z,a],[a,-z]].
                x, y = g.scale(z)+r.scale(a), g.scale(a)-r.scale(z)
                g, r = g.scale(c)-x.times_i().scale(s/b), r.scale(c)-y.times_i().scale(s/b)
            end = cis(vertices[first+length]/2)
            blocks.append((g*end, r*end.bar()))
        answer.append(blocks)
    return answer


def direct_values(blocks, shifts):
    """Real gate equations from direct state propagation, with no derivatives."""
    G, R = [], []
    for sector in blocks:
        g, r = C(1), C(0)
        for (a, b), angle in zip(sector, shifts+[box(0)]):
            v = b*cis(-angle)
            g, r = a*g-v.bar()*r, v*g+a.bar()*r
        G.append(g)
        R.append(r)
    h = G[0].bar()
    return ([x.r for x in R]+[x.i for x in R] +
            [-(G[1]*h*h).i, (G[2]*h*h*h).i])


def check_secants(vertices, center):
    F, J, _ = center
    delta = box('1e-14')
    base = rotating_blocks(box(S0), vertices)
    shifts = list(map(box, OFFSETS))
    y = direct_values(base, shifts)
    require(all((x-z).l <= 0 <= (x-z).h for x, z in zip(F, y)), 'endpoint overlap')
    require((box(S0)+delta).h < 11*Q, 'secant domain')
    quotients = []
    for j in range(8):
        offsets = shifts[:]
        if j < 7:
            offsets[j] += delta
            f = direct_values(base, offsets)
        else:
            f = direct_values(rotating_blocks(box(S0)+delta, vertices), offsets)
        quotients.append([(x-z)/delta for x, z in zip(f, y)])

    def test(matrix):
        for j, column in enumerate(quotients):
            bound = norm(x-row[j] for x, row in zip(column, matrix))
            require(bound.h < (5000*delta).l, 'derivative bound')

    test(J)
    print('PASS  Rotating-frame endpoint overlap and all eight secant bounds')
    wrong = [row[:] for row in J]
    wrong[0][7] += box('1e-5')
    negative('damaged duration derivative', 'derivative bound', lambda: test(wrong))


def report_lower(duration, nodes):
    poly, value, slope, quad, margin = lower(duration, nodes)
    require(margin.l > box('1e-15').h, 'reported sharp margin')
    print('PASS  Excluded S <=', duration, 'with', len(nodes), 'moved nodes')
    for i, x in enumerate(poly):
        print('      p%d in' % i, x)
    print('      p(V) in', value, '  derivative in', slope)
    print('      quadratic coefficient in', quad)
    print('      certified uniform lower bound >=', fmt(margin.l))


def main():
    print('OP-0086   exact integer interval verification')
    verify_threshold()
    nodes = read_nodes()
    require(len(nodes) == 80, 'expected 80 nodes')
    report_lower(LOWER, nodes)
    vertices = [box(int(x))/10**13 for x in (HERE/'ramps.txt').read_text().split()]
    require(len(vertices) == 3073, 'expected 3073 vertices')
    blocks = ramps(S0, vertices)
    center = evaluate(blocks, OFFSETS)
    A = approximate_inverse(center[1])
    eta, a, eps, radius, rate, phases = certify(center, A, UPPER)
    require(eta.h < box('2e-31').l and a.h < 54*Q and eps.h < box('2e-23').l
            and radius.h < box('5.4e-23').l and rate.h < box('3e-17').l
            and min(x.l for x in phases) > box('0.99').h, 'reported pulse bounds')
    print('PASS  Exact gate near', len(vertices)-1, 'linear phase ramps')
    print('      center duration', S0)
    for label, x in zip(['residual', 'inverse norm', 'inverse defect',
                         'parameter radius', 'contraction'], [eta, a, eps, radius, rate]):
        print('     ', label, '<=', fmt(-((-x.h)//10**40)*10**40, 40))
    print('      center real parts in', *phases)
    require(box(LOWER).h < (box(S0)-radius).l, 'inconsistent bracket')
    require((box(UPPER)-box(LOWER)).h == box('4e-12').l, 'width')
    check_secants(vertices, center)
    negative('sharp certificate at 10.81435', 'phase separation',
             lambda: lower('10.81435', nodes))
    negative('sharp certificate at '+UPPER, 'phase separation',
             lambda: lower(UPPER, nodes))
    negative('first node shifted by one', 'phase separation',
             lambda: lower(LOWER, [nodes[0]+1]+nodes[1:]))
    negative('first node below the targets', 'pole order',
             lambda: lower(LOWER, [box(200)]+nodes[1:]))
    changed = evaluate(blocks, ['0.01']+OFFSETS[1:])
    negative('perturbed first block', 'contraction test',
             lambda: certify(changed, A, UPPER))
    negative('zero inverse', 'contraction test',
             lambda: certify(center, [[box(0)]*8 for _ in range(8)], UPPER))
    F, J, signs = center
    flip = [1]*6+[-1, 1]
    wrong_gate = ([x*s for x, s in zip(F, flip)],
                  [[x*s for x in row] for row, s in zip(J, flip)],
                  [-signs[0], signs[1]])
    negative('opposite sign for sector two', 'gate signs',
             lambda: certify(wrong_gate, approximate_inverse(wrong_gate[1]), UPPER))
    negative('claiming the upper witness below 10.8', 'upper endpoint',
             lambda: certify(center, A, '10.8'))
    print('ALL CHECKS PASSED')
    print(LOWER, '< S_min <', UPPER)


if __name__ == '__main__':
    main()
