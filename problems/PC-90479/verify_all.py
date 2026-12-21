#!/usr/bin/env python3
"""PC-90479. Integer interval certificates. No network or external packages."""
from math import isqrt, comb
from itertools import product
from fractions import Fraction as Q
from functools import lru_cache


def check(test, why):
    if not test:
        raise ArithmeticError(why)


S = 10**32


class I:
    """[l/S,h/S]. All non-interval operands in arithmetic must be integers."""
    __slots__ = ('l', 'h')

    def __init__(self, l, h):
        self.l, self.h = l, h
        if l > h:
            raise ArithmeticError('reversed interval')

    def __add__(self, b):
        if isinstance(b, int):
            return I(self.l+b*S, self.h+b*S)
        return I(self.l+b.l, self.h+b.h)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.h, -self.l)

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return b + (-self)

    def __mul__(self, b):
        if isinstance(b, int):
            return I(self.l*b, self.h*b) if b >= 0 else I(self.h*b, self.l*b)
        l, h, u, v = self.l, self.h, b.l, b.h
        if l >= 0 and u >= 0:
            return I(l*u//S, -(-h*v//S))
        t = (l*u, l*v, h*u, h*v)
        return I(min(t)//S, -(-max(t)//S))

    __rmul__ = __mul__

    def __truediv__(self, b):
        if isinstance(b, int):
            check(b > 0, 'bad denominator')
            return I(self.l//b, -(-self.h//b))
        check(b.l > 0, 'divisor not positive')
        return I(self.l*S//(b.h if self.l >= 0 else b.l),
                 -(-self.h*S//(b.l if self.h >= 0 else b.h)))

    def __pow__(self, n):
        if n == 2:
            return self*self
        check(isinstance(n, int) and n >= 0, 'bad power')
        a = one
        for _ in range(n):
            a = a*self
        return a

    def root(self):
        check(self.l >= 0, 'sqrt domain')
        return I(isqrt(self.l*S), isqrt(self.h*S)+1)

    def log(self):
        return I(logpoint(self.l)[0], logpoint(self.h)[1]) / LN2

    def negexp(self):
        # Taylor enclosure for exp(-z), 0 <= z <= 1, followed by squaring.
        check(0 <= self.l <= self.h <= 256*S, 'exp domain')
        x = self/256
        y = one
        for j in range(32, 0, -1):
            y = 1-x*y/j
        y += I(-1, 1)  # S/33! < 1
        for _ in range(8):
            y = y*y
        return y


one = I(S, S)
zero = I(0, 0)


def frac(a, b=1):
    return (one*a)/b


def rational(x):
    return frac(x.numerator, x.denominator)


def top(*args):
    return I(max(a.l for a in args), max(a.h for a in args))


def ln12(a, b):
    # 1 <= a/b <= 2. Use terms 0..32 of 2*atanh((a-b)/(a+b)).
    # Propagate lower fixed-point approximations. The argument is rounded
    # down by < 1/S. Its square loses < 2/S, each subsequent odd power
    # loses < 4/S by induction. Series tail < 1/S.
    x = (a-b)*S//(a+b)
    u = x*x//S
    t, val = x, 0
    for j in range(1, 66, 2):
        val += t//j
        t = t*u//S
    return I(2*val, 2*val+400)


LN2 = ln12(2, 1)


@lru_cache(8192)
def logpoint(n):
    check(n > 0, 'log domain')
    k = n.bit_length()-S.bit_length()
    a, b = n << max(0, -k), S << max(0, k)
    if a < b:
        k -= 1
        a *= 2
    check(b <= a <= 2*b, 'normalization')
    z = ln12(a, b)+LN2*k
    return z.l, z.h


def ent(v):
    return -sum(x*x.log() for x in v if x.h != 0)


def h(x):
    return ent((x, 1-x))


def report(label, z, places=8):
    d = 10**places
    a, b = z.l*d//S, -(-z.h*d//S)
    def fmt(n):
        return ('-' if n < 0 else '')+str(abs(n)//d)+'.'+str(abs(n)%d).zfill(places)
    print(label, '['+fmt(a)+', '+fmt(b)+']')


def atan_inv(n):
    partial = sum(Q((-1)**i, (2*i+1)*n**(2*i+1)) for i in range(32))
    return rational(partial)+I(0, 1)


PI = 16*atan_inv(5)-4*atan_inv(239)


def sinpi(j, n):
    j %= 2*n
    if j > n:
        return -sinpi(j-n, n)
    j = min(j, n-j)
    if j == 0:
        return zero
    x = PI*j/n
    y = one
    for k in range(41, 2, -2):
        y = 1-x*x*y/(k*(k-1))
    return x*y+I(-1, 1)  # (pi/2)^43/43! < 1/S


def bins(noise, n, width):
    check(noise >= Q(3, 10) and noise <= Q(4,5), 'Fourier tail domain')
    # Fold the signed syndrome onto [0,1/2]. At j >= 15 the
    # absolute Fourier tail is < 10^-40, even after folding.
    coef = [2*(PI*rational(noise)*j*j/2).negexp()/(PI*j) for j in range(1, 15)]
    # width is the reciprocal of the half-width in lattice units.
    check(width > 14, "width denominator")
    for j in range(1,15):
        arg = frac(j,width)
        coef[j-1] *= sinpi(j,width)/(PI*arg*(1-arg*arg))
    sn = [sinpi(i, 2*n) for i in range(4*n)]
    b = []
    for i in range(n):
        terms = [x*(sn[((i+1)*j)%(4*n)]-sn[(i*j)%(4*n)])
                 for j, x in enumerate(coef, 1)]
        d = frac(1, 2*n)+sum(terms[1::2])+I(-1, 1)
        u = sum(terms[::2])+I(-1, 1)
        b.append((d+u, d-u))
    mass = sum(p+q for p, q in b)
    check(mass.l <= S <= mass.h and all(q.l > 0 and p.l > 0 for p,q in b), 'bad bins')
    return b


def order(p):
    # The order is a protocol choice, even when two enclosures overlap.
    a,c,d,b = sorted(p, key=lambda x: x.l+x.h, reverse=True)
    return a,b,c,d


def recur(p):
    a,b,c,d = p
    s = (a+b)**2+(c+d)**2
    return s, [x/s for x in (a*a+b*b,2*a*b,c*c+d*d,2*c*d)]


def vv(p):
    a,b,c,d = p
    def g(b,c,d):
        return ((c+d)*(a+b))*(h(a/(a+b))+h(c/(c+d)))/2
    return 1-ent(p)+top(g(b,c,d), g(c,b,d), g(d,b,c))


def cosets(p):
    # Both bit parities even. The phase string is known modulo 1111.
    # Return s^2 times the conditional 3-pair entropy.
    a,b,c,d = p
    s = (a+b)**2+(c+d)**2
    def products(x,y):
        return x*x,x*y,y*y
    rows = [products(a,b), products(c,d)]
    values = []
    for i,j,m in ((0,0,1),(0,1,2),(1,1,1)):
        x,y,z = rows[i]
        u,v,w = rows[j]
        for r,k in ((x*u+z*w,1),(x*v+z*v,2),(x*w+z*u,1),
                    (y*u+y*w,2),(2*y*v,2)):
            values.append((r,m*k))
    total = sum(x*k for x,k in values)
    check(total.l <= (s*s).h and total.h >= (s*s).l, 'coset mass')
    return -sum(k*x*(x/(s*s)).log() for x,k in values)


def four(p, s, post):
    # Two four-pair choices. Destructive total parity or compressed total parity.
    a,b,c,d = p
    f = 2*(a+b)*(c+d)
    e = s*s+f*f
    v = top(zero, vv(post))
    destructive = (2*s*f*v+3*s*s-cosets(p)-e*h(s*s/e))/4
    g = 1-(h(a/(a+b))+h(c/(c+d)))/2
    even = 2-h((a+b)**2/s)-2*((a+b)**2*h(a/(a+b))+(c+d)**2*h(c/(c+d)))/s
    compressed = (s*f*(v+g+even)+2*(s*s*even+f*f*g)-ent([s*s,f*f,2*s*f]))/4
    return destructive, compressed


def yield_for(p, depth):
    m, best = one, zero
    for _ in range(depth+1):
        p = order(p)
        if p[0].h <= S//2 or min(x.l for x in p) < 10**17:
            break  # discard or use a previously certified choice
        s,q = recur(p)
        best = top(best, m*vv(p))
        if 68*S < p[0].l*100 < 99*S:
            best = top(best, *(m*x for x in four(p,s,q)))
        m = m*s/2
        p = q
    return best


def grid(x, n, depth, width=512):
    b = bins(x,n,width)
    ans = zero
    seed = False
    for i,(a,b1) in enumerate(b):
        for j,(c,d) in enumerate(b[:i+1]):
            z = (a+b1)*(c+d)
            p = [u/z for u in (a*c,a*d,b1*c,b1*d)]
            if not seed:
                q = p
                for _ in range(12):
                    if max(u.l for u in q) > 9*S//10:
                        seed = True
                        break
                    _,q = recur(order(q))
            ans += (1 if i==j else 2)*z*yield_for(p,depth)
    check(seed, 'no unassisted seed certified')
    return ans

def thermal(x):
    # monotone extension for arguments whose intervals touch 1
    def point(u):
        if u <= S:
            return zero
        y = I(max(2,u-S),max(2,u-S))/2
        return (1+y)*(1+y).log()-y*y.log()
    return I(0 if x.l <= S+1 else point(x.l).l, point(x.h).h)


def gaussian(eta, b, amplifier, target):
    k0 = 1/eta if amplifier else eta
    d0 = abs(k0-1)
    w = 2*b+1
    k, d = rational(k0), rational(d0)
    l = rational(k0/d0).log()-thermal(frac(w))
    limit = 2
    while rational(k0*(d0*limit+k0*w)/(d0*(k0*limit+d0*w-1))).log().h >= target.l:
        limit *= 2
    @lru_cache(None)
    def contrib(v):
        x = rational(v)
        s = ((d*x+(1+k)*w)**2-4*k*(w*w-1)).root()
        delta = d*x+(k-1)*w
        return l+thermal((s+delta)/2)+thermal((s-delta)/2), thermal(k*x+d*w)
    stack = [(Q(1),Q(limit))]
    leaves = 0
    low = 0
    while stack:
        a,z = stack.pop()
        left,sub = contrib(a)
        right,_ = contrib(z)
        low = max(low, (left-sub).l)
        if (right-sub).h >= target.l:
            check(z-a > Q(1,10**12), 'Gaussian comparison inconclusive')
            m = (a+z)/2
            stack.extend(((a,m),(m,z)))
        else:
            leaves += 1
    print('  '+('amplifier' if amplifier else 'attenuator'),
          'cutoff', limit, 'intervals', leaves, 'sample lower', str(low*10**7//S)+'/10^7')
    return low


def audit_parities():
    p = [frac(i,20) for i in (15,1,3,1)]
    s,q = recur(p)
    ps = [0]*4
    for i,j in product(range(4), repeat=2):
        if i//2 == j//2:
            ps[(i&2)+((i^j)&1)] += p[i]*p[j]
    for x,y in zip(ps,q):
        check((x-s*y).l <= 0 <= (x-s*y).h, 'recurrence labels')
    out, parity = {}, [zero]*4
    for w in product(range(4), repeat=4):
        prob = one
        for j in w:
            prob = prob*p[j]
        xs = tuple(j//2 for j in w)
        zs = tuple(j%2 for j in w)
        bit = 2*(xs[0]^xs[1])+(xs[2]^xs[3])
        parity[bit] += prob
        if bit == 0:
            lab = xs[:3]+tuple(z^zs[3] for z in zs[:3])
            out[lab] = out.get(lab,zero)+prob
    for x,y in zip(parity,(s*s,s*(1-s),s*(1-s),(1-s)**2)):
        check((x-y).l <= 0 <= (x-y).h, 'four-pair parity')
    delta = s*s*ent(x/(s*s) for x in out.values())-cosets(p)
    check(delta.l <= 0 <= delta.h and len(out)==32, 'four-pair entropy')
    print('PASS 256 four-pair label strings and recurrence')


# Photon counting comparison at eta = 99/100 and b = 31.
# t = 99/100 or 100/99, G = 131/100 or 131/99.
# A = (G-t) * denominator, B = (G-1) * denominator.
NMAX, GAP, MMAX = 64, 40, 160
T = 10**12


def ceildiv(a,b):
    return -(-a//b)


def fock_upper(aa, bd, c2, divisor, den):
    # aa and bd stand for the integer products of diagonal weights.
    # den contains the common denominator of their square roots.
    al = isqrt(aa)
    bl = isqrt(bd)
    ch = isqrt(c2//divisor)+1
    if ch <= bl:
        return 0
    # z <= 1 exactly by positivity. Overestimate each factor.
    z = min(T,ceildiv(T*(ch-bl),al+bl))
    z2 = ceildiv(z*z,T)
    q = 723*T*T + 121*T*z2 + 156*z2*z2
    return ceildiv((al+bl+2)*z2*q,1000*T*T*den)


def fock_test(denom):
    A, B = 131-9900//denom, 131-denom
    G = Q(131,denom)
    tau = Q(9900,denom**2)
    u = tau/G
    z = Q(5,4)
    def gen(x):
        return 1/(G-(G-1)*x)
    def phi(x):
        return (1-u)*x+u*gen(x)
    gap_tail = gen(z)*gen(1/z)*(phi(z)*phi(1/z))**NMAX*phi(1/z)**GAP
    check(phi(1/z)<1 and phi(z)*phi(1/z)>=1 and gap_tail<Q(9,100),'gap tail')
    y = Q(3,2)
    m_tail = gen(y)*(1-u+u*y*gen(y))**NMAX/y**MMAX
    check(m_tail<Q(1,10**10),'output tail')
    factor = 9900-A*B
    p131 = [131**j for j in range(NMAX+MMAX+2*GAP+2)]
    def rows(g, nmax, mmax):
        row = [comb(m+g,g)*B**m for m in range(mmax)]
        yield row
        for n in range(1,nmax+1):
            r = [comb(n+g,g)*A**n]
            for m in range(1,mmax):
                v, rem = divmod((n+g)*(A*row[m]+factor*row[m-1]), n)
                check(rem==0,'nonintegral Fock coefficient')
                r.append(B*r[-1]+v)
            yield r
            row = r
    D = list(rows(0,NMAX+GAP,MMAX+GAP))
    best = (0,0,0)
    for g in range(1,GAP):
        cn = [comb(m+g,g) for m in range(MMAX)]
        f = 9900**g
        for n,row in enumerate(rows(g,NMAX,MMAX)):
            if n < 5 and g <= 3:
                for m in range(6):
                    direct = cn[n]*sum(comb(n,i)*comb(m+g,i+g)*A**(n-i)*B**(m-i)*9900**i
                                       for i in range(min(n,m)+1))
                    check(row[m]==direct,'Fock polynomial identity')
            weights = [0]*g
            running, peak = 0, 0
            for m,c in enumerate(row):
                aa = D[n][m]*D[n+g][m+g]
                bd = D[n][m+g]*D[n+g][m]
                v = fock_upper(aa,bd,c*c*f,cn[n]*cn[m],p131[n+m+g+1])
                running += v-weights[m%g]
                weights[m%g] = v
                peak = max(peak,running)
            best = max(best,(peak*denom,n,g))
    check(Q(best[0],T)+Q(1,10**5)<Q(297,1000), 'Fock finite envelope')
    print('  G=131/'+str(denom), 'finite window bound', str(best[0])+'/10^12',
          'plus < 0.00001 tail. All gaps >= 40 below 0.30.')

def fock_limit(k):
    a = 63*abs(1-k)
    alpha, beta = rational((a*a-(1-k)**2)/8), rational(k/2)
    # The integral of exp(-x^2/8) / sqrt(2*pi) from 0 to t.
    def mass(t):
        z = t*t/8
        term = total = one
        for j in range(1,41):
            term = -term*z/j
            total += term/(2*j+1)
        return t*total/(2*PI).root()  # even Taylor upper bound
    hi = 0
    for i in range(600):
        t, y = frac(i,100), frac(i+1,100)
        u, v = (alpha*t*t).negexp(), (beta*y*y).negexp()
        z = top(zero,(u-v)/(1+v))
        r = z*z
        # (1+v)*z^(2j) decreases in v, so use the right endpoint.
        w = mass(y)*(1+v)*r*(723+121*r+156*r*r)/1000
        hi = max(hi,w.h)
    hi = max(hi,(36*alpha).negexp().h)
    check(1000*hi < 292*S, 'Fock limit envelope')
    print('  gain',k,'large-level limsup below',str(ceildiv(hi*100000,S))+'/10^5')


def exponent():
    rt = frac(2).root()
    z = ((4*rt-2).root()-rt)/2
    q = 1+z*z
    x,y = (1-z*z)/2,(1-z)**2/2
    for u in [x+y+z-1, 2*z/q-x, 2*x*y/q-z, 2*(1-z)/q-rt,
              2*(x+z*z)/q-1, -4*(1-z*z)*(y-x)/(q**3)-(2-rt)]:
        check(u.l <= 0 <= u.h,'fixed point algebra')
    check(x.h<3*S//5 and z.l>S//5 and y.l>z.h, 'permutation mixture')
    rho = -2*(q/4).log()
    check(rho.l > frac(382637782,100000000).h and rho.h < frac(382637783,100000000).l,
          'exponent')
    report('Threshold exponent',rho)


def claim(z, q):
    check(z.l>rational(q).h,'rate does not clear target')


def main():
    if not __debug__:
        raise SystemExit('Please run without -O or -OO.')
    check(LN2.l>693*S//1000 and PI.l>314*S//100 and PI.h<315*S//100,'series constants')
    check((PI*16**2/4+PI/8-frac(1,2)).h < 201*S, 'grid energy')
    check(((PI*16**2/4+PI/8+frac(1,2))*4/3-1).h < 269*S, 'input energy')
    audit_parities()
    exponent()
    for eta,b,minimum,cap in [(Q(3,4),1,6157560,5591),
                             (Q(99,100),31,31504543,24310),
                             (Q(99,100),39,16542212,1000)]:
        noise = (1-eta)*(1+b)
        print('eta',eta,'b',b,'additive variance',noise)
        z = grid(noise,40,5)
        report('  grid rate (40 bins, half-width 1/512, depth <= 5)',z)
        small = grid(noise,16,5,16)
        report('  grid rate (16 bins, half-width 1/16, depth <= 5)',small)
        claim(small, Q({1:6030988,31:31081839,39:16272386}[b],10**8))
        claim(z,Q(minimum,10**8))
        if b == 1:
            try:
                claim(z,Q(62,1000))
            except ArithmeticError:
                check(z.h<frac(62,1000).l, 'negative control overlap')
                print('  PASS negative control rejected grid rate > 0.062')
            else:
                raise ArithmeticError('negative control accepted')
        target = frac(cap,100000)
        lo = gaussian(eta,b,True,target)
        gaussian(eta,b,False,target)
        check(z.l>target.h, 'no separation')
        if b==1:
            check(lo>frac(55908,1000000).h,'Gaussian lower witness')
        report('  upper target for both Gaussian optimizations',target)
        plob = -rational(1-eta).log()-b*rational(eta).log()-thermal(frac(2*b+1))
        check(z.h < plob.l,'PLOB sanity check')
        check(plob.h < frac({1:415038,31:673429,39:462903}[b],10**6).l, 'PLOB enclosure')
        report('  PLOB',plob)
    print('Fock/Bell comparison at eta=99/100, b=31, input n=0..64 and n tending to infinity')
    for d in (100,99):
        fock_test(d)
        fock_limit(Q(9900,d*d))
    print('PASS all certificates')


if __name__ == '__main__':
    main()
