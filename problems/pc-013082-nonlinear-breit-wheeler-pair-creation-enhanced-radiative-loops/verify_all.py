#!/usr/bin/env python3
"""Offline rational interval certificates for the transverse one-loop photon chain."""
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial as fac, comb, isqrt

SCALE = 10**60


def require(test, reason):
    if not test:
        raise AssertionError(reason)


def ceildiv(a, b):
    return -((-a) // b)


class I:
    """Endpoints are signed integers in units of 10^-60."""
    __slots__ = ('l', 'u')

    def __init__(self, v=0, upper=None):
        if upper is not None:
            self.l, self.u = v, upper
        elif isinstance(v, I):
            self.l, self.u = v.l, v.u
        else:
            f = Q(v) * SCALE
            self.l = f.numerator // f.denominator
            self.u = ceildiv(f.numerator, f.denominator)
        require(self.l <= self.u, 'ordered endpoints')

    def __neg__(self):
        return I(-self.u, -self.l)

    def __add__(self, y):
        if isinstance(y, C):
            return NotImplemented
        y = I(y)
        return I(self.l + y.l, self.u + y.u)

    __radd__ = __add__

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        if isinstance(y, C):
            return NotImplemented
        y = I(y)
        t = (self.l*y.l, self.l*y.u, self.u*y.l, self.u*y.u)
        return I(min(t)//SCALE, ceildiv(max(t), SCALE))

    __rmul__ = __mul__

    def __truediv__(self, y):
        y = I(y)
        require(y.l*y.u > 0, 'division excludes zero')
        return self * I(SCALE**2 // y.u, ceildiv(SCALE**2, y.l))

    def __rtruediv__(self, y):
        return I(y) / self

    def __pow__(self, n):
        if n < 0:
            return 1 / (self**(-n))
        z = I(1)
        for _ in range(n):
            z = z * self
        return z

    def rad(self):
        return I(-max(-self.l, self.u), max(-self.l, self.u))

    def sqrt(self):
        require(self.l >= 0, 'nonnegative')
        return I(isqrt(self.l*SCALE), isqrt(self.u*SCALE)+1)

    def within(self, a, b):
        return I(a).u < self.l and self.u < I(b).l

    def box(self, d=15):
        def fmt(n):
            a, b = divmod(abs(n), 10**d)
            return ('-' if n < 0 else '') + str(a) + '.' + str(b).zfill(d)
        t = SCALE // 10**d
        return '[' + fmt(self.l//t) + ', ' + fmt(ceildiv(self.u, t)) + ']'


class C:
    __slots__ = ('r', 'i')

    def __init__(self, r=0, i=0):
        if isinstance(r, C):
            self.r, self.i = r.r, r.i
        else:
            self.r, self.i = I(r), I(i)

    def __neg__(self):
        return C(-self.r, -self.i)

    def __add__(self, y):
        y = C(y)
        return C(self.r + y.r, self.i + y.i)

    __radd__ = __add__

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        if not isinstance(y, C):
            return C(self.r*y, self.i*y)
        return C(self.r*y.r - self.i*y.i, self.i*y.r + self.r*y.i)

    __rmul__ = __mul__

    def __truediv__(self, y):
        if not isinstance(y, C):
            return C(self.r/y, self.i/y)
        return (self*C(y.r, -y.i))/(y.r**2 + y.i**2)

    def inflate(self, e):
        t = I(e).rad()
        return self + C(t, t)

    def bound(self):
        v = max(-self.r.l, self.r.u)+max(-self.i.l, self.i.u)
        return I(v, v)

    def box(self):
        return self.r.box() + ' + i' + self.i.box()


def atan_inv(n):
    v = sum(Q((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(52))
    return I(v) + I(Q(1, 105*n**105)).rad()


def log_small(x):
    require(1 <= x <= 2, 'log reduction')
    u = I((x-1)/(x+1))
    s = I(0)
    for j in range(69, -1, -1):
        s = s*u*u + Q(2, 2*j+1)
    return u*s + I(Q(3, 3**141)).rad()


LOG2 = log_small(Q(2))


def logq(x):
    x, n = Q(x), 0
    require(x > 0, 'positive log argument')
    while x < 1:
        x *= 2
        n -= 1
    while x >= 2:
        x /= 2
        n += 1
    return log_small(x) + n*LOG2


def cube3():
    a, b = SCALE, 2*SCALE
    while b-a > 1:
        m = (a+b)//2
        if m**3 < 3*SCALE**3:
            a = m
        else:
            b = m
    return I(a, b)


def gammas():
    # Integrate the Taylor polynomial of exp(-t) on [0,125] exactly.
    a = b = c = d = Q(0)
    for j in range(551):
        v = Q((-125)**j, fac(j))
        a += v*15/(3*j+1)
        b += v*75/(3*j+2)
        c += v*125/(j+1)
        d += v*125/(j+1)**2
    err = (I(800*Q(125**551, fac(551)) + 126*Q(3, 8)**125)).rad()
    return I(a)+err, I(b)+err, I(d)-logq(125)*c+err


PI = 16*atan_inv(5) - 4*atan_inv(239)
G13, G23, EU = gammas()
ROOT = I(3).sqrt()
CB = cube3()
LN3 = logq(3)
CONST = (LN3 + 2*EU)/3
KAP = 2/(3*PI)
THETA = PI/3
LAM = Q(1, 137)
DEG = 8
R = 12


@lru_cache(None)
def phase(t):
    # w^(t/2), w=exp(i*pi/3)
    j = t % 12
    cos = (I(1), ROOT/2, I(1)/2, I(0), -I(1)/2, -ROOT/2)
    def f(k):
        return cos[k % 6] * (-1 if k % 12 >= 6 else 1)
    return C(f(j), f(3-j))


@lru_cache(None)
def moment(h):
    require(h > 0, 'positive moment')
    if h > 3:
        return (h-3)*moment(h-3)
    return (G13/(CB**2), G23/CB, I(1))[h-1]


@lru_cache(None)
def beta(t):
    # B(t/3,t/3) for regular integer t.
    if t in (1, 2, 3):
        return (G13**2/G23, 3*G23**2/G13, I(1))[t-1]
    if t > 3:
        return beta(t-3)*Q(t-3, 2*(2*t-3))
    require(t % 3 != 0, 'beta pole isolated')
    return beta(t+3)*Q(2*(2*t+3), t)


def harmonic(k):
    return sum((Q(1, i) for i in range(1, k+1)), Q(0))


def leading(d):
    return -KAP*phase(4)*moment(2)*(beta(2)+d*beta(5))


def universal():
    require(PI.within('3.14159', '3.14160') and
            (G13*G23*ROOT/(2*PI)).within('0.999999999999', '1.000000000001'),
            'gamma reflection')
    require(CONST.within('.75', '.76') and (CONST**2+THETA**2).u < I('1.4').l**2//SCALE,
            'finite part')
    require(moment(1).within('1.28', '1.29') and moment(2).within('.93', '.94')
            and beta(1).within(5, '5.3'), 'moment and beta bounds')
    for d, r, t in [(-1, '.17533', '.30368'), (2, '.26300', '.45553')]:
        k = leading(d)
        require(k.r.within(r, Q(r)+Q(1, 10**5)) and
                (-k.i).within(t, Q(t)+Q(1, 10**5)), 'limiting pole')
    require((2*leading(2)-3*leading(-1)).bound().u < I('1e-23').l, '3:2 ratio')
    c = Q(2, 3)
    require((KAP*Q(25, 18)*Q(3, 2)).u < I('.5').l, 'coefficient majorant')
    for j, lim in enumerate(('.24', '.56', '.43', '.15')):
        v = I(0)
        for n in range(2, 41):
            v += KAP*(Q(4, 3)*c*(n-1)+Q(n, 2))*c**(n-1)*moment(n-1)*Q(comb(n,j), fac(n))
        # binom(n,j)/(2(n-1)) <= n for j <= 2.
        if j < 3:
            v += c**40*(41/(1-c) + c/(1-c)**2)
        else:
            require(c*Q(42,41)**2 < Q('.71'), 'geometric tail for n squared')
            v += c**40*41**2/Q('.29')
        require(v.within(0, lim), 'higher derivatives')
    def end(a):
        return KAP*a*(-3*logq(a)+2+9*Q(126,100))
    require(end(Q(1,64)).u < I('.086').l and end(Q(1,512)).u < I('.014').l,
            'endpoint bound')
    def deriv(h):
        return KAP*(Q(4,3)+(h+Q('1.4')+Q(10,9))/2+Q(9,128))+Q('.56')
    require((deriv(logq(512))/128).u < I('.015').l, 'contraction')
    require(Q('1.29')*(Q(3,2)*Q('5.3')+3) < Q(33,2)
            and 3*Q('5.3')+6 < 22, 'mixed derivative constants')
    require((KAP*Q(33,2)).u < I('3.51').l, 'mixed estimate')
    for den, lo, hi in [(64, '.34', '-.05'), (512, '.62', '-.09')]:
        e = I('3.51')/den + Q('.005')*I('.24')
        require((KAP*(Q(5,18)+(logq(den)-Q('.76'))/2)-e).l > I(lo).u
                and (-KAP*THETA/2+e).u < I(hi).l, 'secant signs')
    require((3*KAP*(PI/3-I('1.5')*Q('2.52')/64)).l > I('.62').u and
            (3*KAP*(PI/3+I('1.5')*Q('2.52')/512*3*PI/2)).u < I('.70').l,
            'on-shell width derivative')
    require((KAP*22*Q('.005')).u < I('.024').l, 'off-shell derivative')
    require((Q('.015') / Q('.985') * (KAP*(6+3*logq(512))+Q('.024')+2*KAP*Q('.63'))).u
            < I('.09').l, 'implicit derivative')
    require(Q('.62')/64 > Q('.015')*Q('.63') and
            Q('.62')*Q('.28') + Q('.09')*Q('.15') > Q('.70')/4, 'end signs')
    den = Q('.985')
    require(Q('.43')/den**2 < Q('.45') and
            Q('.15')/den**2 + Q('.43')**2/(128*den**3) < Q('.16'), 'pole remainder')
    require((Q(1,9)+Q('3.51')/64+Q('.86')*Q('.005'))/den**2 < Q('.176')
            and 1/den < Q('1.016') and 1/Q('1.015') > den, 'residue amplitude')
    tail = Q('1.016')*Q('.63')/Q('.995')**2 + Q('.176')/Q('.995')
    require(((2*Q('.45')+2*Q('.16')+4*tail)/PI).u < I('1.5').l, 'Fourier bound')
    for j,low in [(1, Q('.53')), (2, Q('.28'))]:
        require(sum((-j*Q('.63'))**k/fac(k) for k in range(10)) > low, 'exponential')
        require(Q('1.5')/(j*den*low) < Q('2.9'), 'relative amplitude')
    require(2*Q('2.9')/(1-Q('2.9')/128**2) < 6, 'two-time estimate')
    require((Q('.527')+Q('.086'))/den < Q('.63') and
            Q('.086')+Q('.015')*Q('.63') < Q('.096') and
            Q('.014')+Q('.015')*Q('.63') < Q('.0235'), 'fixed point domain')
    print('PASS  moments, limiting modes, analytic bounds, contraction and crossing signs')


@lru_cache(None)
def pieces(h, t):
    # For T(h,t/3), precompute (twice exponent, constant, log coefficient).
    terms = []
    for j in range(2*R):
        if not h and not j:
            continue
        v = t-j
        pole = (v <= 0 and v % 3 == 0)
        m = j//2
        if j % 2 and not pole:
            continue
        if not j % 2:
            coef = phase(j)*Q((-1)**m, fac(m))*moment(h+m)
            if pole:
                k = -v//3
                require((h+m)%3 == 0, 'integer digamma')
                psi = harmonic((h+m)//3-1)
                amp = coef * (3*comb(2*k,k))
                base = harmonic(m) - CONST - psi/3 + Q(4,3)*(harmonic(k)-harmonic(2*k))
                terms.append((j, amp*base, -amp))
            else:
                terms.append((j, coef*beta(v), C()))
        else:
            k = -v//3
            require((h+m-1)%3 == 0, 'half-integer gamma product')
            l = (h+m-1)//3
            # Gamma(-m-1/2) M(h+m+1/2)
            rat = Q(1)
            for i in range(m+1):
                rat *= Q(-2, 2*i+1)
            for i in range(l):
                rat *= Q(3*(2*i+1), 2)
            terms.append((j, phase(j)*(3*comb(2*k,k))*PI/ROOT*rat, C()))
    q = Q(t,3)+Q(1,6)
    rat = Q(40)
    for i in range(1, R//3*2+1):
        rat *= 2*max(1, abs(1+Q(1,2)/(q-i)))
    for i in range(1, R+1):
        rat /= i-Q(1,4)
    err = rat*(1+moment(h+R))
    return terms, err


def coefficients(a, d, mutation=''):
    a = Q(a)
    require(0 < a <= Q(1,64), 'field range')
    logw = C(logq(a), THETA)
    powers = [I(1), I(a).sqrt()]
    for j in range(2, 2*R):
        powers.append(powers[j-2]*a)

    def T(h, t):
        terms, err = pieces(h, t)
        v = C()
        for j, c, r in terms:
            if mutation == 'omit half-integer poles' and j % 2:
                continue
            v += (c+r*logw)*powers[j]
        return v.inflate(err*powers[2*R-2])

    if mutation == 'swap modes':
        d = 1-d
    coeff = []
    for n in range(DEG+1):
        main = T(n+2, n+2)+d*T(n+2, n+5)
        if n and mutation == 'freeze transverse part':
            main = C()
        if n and mutation != 'omit scalar part':
            main -= (3*n)*T(n-1, n+5)
        value = -phase(2*n+4)*KAP*main/fac(n)
        if n == 1 and mutation != 'omit scalar part':
            v = logw + CONST + Q(10,9)
            if mutation == 'flip log':
                v -= 2*logw.r
            value -= KAP*v/2
        if mutation == 'conjugate continuation':
            value = C(value.r, -value.i)
        coeff.append(value)
    return coeff


def poly(coef, x):
    y = C()
    for c in reversed(coef):
        y = y*x+c
    return y


def solve(g, d):
    require(64*LAM <= g <= 4, 'pole domain')
    coef = coefficients(LAM/Q(g), d)
    # The exact root is within 0.63 * 0.015^12 of the twelfth iterate from zero.
    p = C()
    for _ in range(12):
        require(p.bound().u*LAM < I('.01').l, 'iterate inside certified series domain')
        p = poly(coef, p*LAM).inflate(I('.24')*I('.01')**(DEG+1))
    p = p.inflate(I('.63')*I('.015')**12)
    require(p.bound().u*LAM < I('.01').l, 'pole inside certified series domain')
    dp = poly([j*coef[j] for j in range(1,DEG+1)], p*LAM).inflate(I('.56')*I('.01')**DEG)
    residue = C(1)/(1-LAM*dp)
    return coef[0], p, residue


def airy_integrals():
    """Independent on-shell check. Expand Im f' by its ODE on a truncated interval."""
    x0 = Q(1, 48**3)
    r0 = 48**2*LAM
    rt = (1-4*I(x0)).sqrt()

    @lru_cache(None)
    def scaled_integral(t):
        p = Q(t,3)
        if t > 0:
            cut = sum(2*comb(2*j,j)*x0**j/(p+j) for j in range(18))
            tail = 2*(4*x0)**18/(1-4*x0)
            return (48**t)*beta(t)-cut+I(tail).rad()
        if t == 0:
            z = (1+rt)/(1-rt)
            return 2*I(logq(Q(z.l,SCALE)).l, logq(Q(z.u,SCALE)).u)
        return ((4*p+2)*x0*scaled_integral(t+3)-2*rt)/p

    c = [-ROOT*moment(2)/2, I(0), r0**2*ROOT*moment(1)/4]
    for n in range(3,303):
        c.append(c[n-3]*(r0**3/(n*(n-2))))
    require(r0**3/(303*301) < Q(1,2), 'Airy tail ratio')
    tail = sum(2*t.rad().u for t in c[300:])
    small = I(-tail, tail)
    endpoint = (sum(c[:300])+small).rad()
    require(endpoint.u < I('1e-18').l, 'Airy endpoint')
    val = []
    for t in (2,5):
        middle = sum(c[n]*scaled_integral(t-2*n) for n in range(300))/48**t
        val.append(middle+(small+endpoint)*beta(t))
    return val


def check_controls():
    # A mutated kernel must fail the actual fixed point equation on the correct box.
    x = solve(1,-1)[1]

    def residual_test(change):
        a = coefficients(LAM, -1, change)
        err = I('.24')*I('.01')**(DEG+1)
        defect = (poly(a, x*LAM)-x).inflate(err)
        return defect.r.l <= 0 <= defect.r.u and defect.i.l <= 0 <= defect.i.u

    require(residual_test(''), 'unmutated Dyson residual')
    for change in ('swap modes', 'omit half-integer poles', 'omit scalar part',
                   'flip log', 'conjugate continuation', 'freeze transverse part'):
        require(not residual_test(change), 'negative control escaped: '+change)
        print('REJECT  '+change+' (Dyson residual excludes zero)')


def show_cases():
    a0, a1 = airy_integrals()
    for d in [-1,2]:
        v, y, z = solve(1,d)
        independent = KAP*(a0+d*a1)
        gap = (independent-v.i)
        require(gap.l <= 0 <= gap.u and gap.within('-1e-16', '1e-16'),
                'Airy and Mellin enclosures agree')
        require((v.i-y.i).l > 0 and (y.i-leading(d).i).l > 0, 'width ordering at g=1')
        require(all(t.u-t.l < SCALE//10**16 for t in [v.r,v.i,y.r,y.i,z.r,z.i]),
                'pole precision')
        ref = {-1: ('0.3036898468', '0.2988277329', '0.3000475182',
                    '3.2011272149', '3.2011272153'),
                2: ('0.4555347702', '0.4505847427', '0.4527804082',
                    '1.9932957869', '1.9932957873')}[d]
        for val, left in zip((-leading(d).i, -v.i, -y.i), ref[:3]):
            require(val.within(left, Q(left)+Q(1,10**10)), 'reported width interval')
        print('d =',d,'   lambda = 1/137   g = 1')
        print('  K             ',leading(d).box())
        print('  G(a,0)        ',v.box())
        print('  Im G via ODE  ',independent.box())
        print('  pole Y        ',y.box())
        print('  residue       ',z.box())
        print('  width gain    ',(v.i-y.i).box())
        estimate = -y.i+I(6*LAM**2).rad()
        require((estimate+v.i).l > 0 and (estimate+leading(d).i).u < 0,
                'two-time estimator bracket')
        print('  two-time width',estimate.box(9))
        lo, hi = Q(1), Q(4)
        for _ in range(33):
            mid = (lo+hi)/2
            delta = leading(d).i - solve(mid,d)[1].i
            if delta.l > 0:
                hi = mid
            elif delta.u < 0:
                lo = mid
            else:
                raise AssertionError('bisection ambiguous')
        for e, sign in [(lo,-1),(hi,1)]:
            require(((leading(d).i - solve(e,d)[1].i)*sign).l > 0, 'crossing bracket')
        require(Q(ref[3]) <= lo < hi <= Q(ref[4]), 'reported crossing interval')
        print('  crossing g    ',I(I(lo).l, I(hi).u).box(10))


if __name__ == '__main__':
    universal()
    show_cases()
    check_controls()
    print('PASS  both modes, independent on-shell check, poles, residues, crossings, 6 controls')
