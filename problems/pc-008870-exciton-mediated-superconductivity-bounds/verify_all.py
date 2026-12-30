#!/usr/bin/env python3
"""PC-008870. Reproduce numerical certificates with integers and rationals only."""
from fractions import Fraction as F
from math import isqrt
from functools import lru_cache

def check(ok, name):
    if not ok:
        raise ValueError(name)

def up(n, d):
    return -((-n)//d)

def decimal(n, q, k=8, upper=False):
    a = up(n*10**k, q) if upper else n*10**k//q
    b, c = divmod(abs(a), 10**k)
    return ('-' if a < 0 else '') + str(b) + '.' + str(c).zfill(k)

# Directed enclosures in units 1/H. No floating-point literals.
H = 10**80
class Ball:
    def __init__(self, a, b):
        check(a <= b, 'ordered interval')
        self.a, self.b = a, b
    def __neg__(self):
        return Ball(-self.b, -self.a)
    def __add__(self, other):
        y = val(other)
        return Ball(self.a+y.a, self.b+y.b)
    __radd__ = __add__
    def __sub__(self, other):
        return self+(-val(other))
    def __rsub__(self, other):
        return val(other)+(-self)
    def __mul__(self, other):
        y = val(other)
        c = [i*j for i in (self.a,self.b) for j in (y.a,y.b)]
        return Ball(min(c)//H,up(max(c),H))
    __rmul__ = __mul__
    def __truediv__(self, other):
        y = val(other)
        check(y.a*y.b>0, 'nonzero denominator')
        return self*Ball(H*H//y.b, up(H*H,y.a))
    def __rtruediv__(self, other):
        return val(other)/self
    def __pow__(self,n):
        check(n>=0,'nonnegative exponent')
        z = val(1)
        for _ in range(n):
            z = z*self
        return z
    def __lt__(self,y):
        return self.b < val(y).a
    def __gt__(self,y):
        return self.a > val(y).b

def val(x):
    if isinstance(x, Ball):
        return x
    f = F(x)*H
    return Ball(f.numerator//f.denominator,up(f.numerator,f.denominator))

def root(x):
    y=val(x)
    return Ball(isqrt(H*y.a), isqrt(H*y.b)+1)

def series(z,sign):
    # atan or atanh. 0<=z<=1/2. Tail after 140 terms < 2^-280.
    check(0<=z.a and 2*z.b<=H+1, 'series radius')
    a,b=z.a,z.b
    p,q=a*a//H,up(b*b,H)
    lo=hi=0
    for j in range(1,280,2):
        if sign==1 or j%4==1:
            lo+=a//j
            hi+=up(b,j)
        else:
            lo-=up(b,j)
            hi-=a//j
        a,b=a*p//H,up(b*q,H)
        if b<=1: # geometric remainder at most two final units
            break
    return Ball(lo-2,hi+2)

PI=16*series(val(1)/5,-1)-4*series(val(1)/239,-1)
LOG2=2*series(val(1)/3,1)
def atan(x):
    x=val(x)
    if x.a>H:
        return PI/2-atan(1/x)
    if 2*x.b>H:
        return 2*series(x/(1+root(1+x*x)),-1)
    return series(x,-1)

def log(x):
    x=val(x)
    check(x.a>0,'log domain')
    k=x.a.bit_length()-H.bit_length()
    p=val(2**k) if k>=0 else val(1)/(2**(-k))
    if x.a<p.b:
        k-=1
        p=p/2
    y=x/p
    return k*LOG2+2*series((y-1)/(y+1),1)

def constant():
    # S(32) via odd powers. tan(z) = sum_j T_j z^(2j-1).
    n=32
    s=sum(atan(32/(PI*j))/j for j in range(1,2*n,2))
    coeff=[F(0),F(1)]
    # Tail of the arctangent at odd j >=65 through power 33.
    for k in range(1,18):
        if k>=2:
            coeff.append(sum(coeff[i]*coeff[k-i] for i in range(1,k))/(2*k-1))
        odd=(PI/2)**(2*k)*coeff[k]/2
        tail=odd-sum(val(1)/(j**(2*k)) for j in range(1,2*n,2))
        s+=(-1)**(k-1)*(32/PI)**(2*k-1)*tail/(2*k-1)
    # First omitted negative term and 0 < delta(32) < 2 exp(-32)/32.
    err=(32/PI)**35/(35*35*64**35)
    check((val(2718)/1000)**32>75*10**12,'exp bound')
    return 4/PI*(s+Ball(-err.b,0))-log(32)+Ball(-H//10**15,0)

C=constant()
def S(r):
    check(r.a>=8*H,'stiffness domain')
    # 2 exp(-r)/r, using e > 2.718
    n=min(100,r.a//H)
    return log(r)+C+Ball(0,up(2*H*1000**n,n*2718**n))
def mu(t):
    if t<1:
        y=root(1-t*t)
        return atan(y/t)/(PI*y)
    if t>1:
        y=root(t*t-1)
        return log(t+y)/(PI*y)
    check(t.a==H==t.b,'mu boundary')
    return 1/PI

def ratio(t):
    return 1+(1-2*t/PI)/(t*t*mu(t))-2/(t*t)

def obj(eta,t):
    r=val(eta)*t*t
    a=mu(t)
    v=S(r)
    n=min(100,r.a//H)
    tanh=Ball(H-up(2*H*1000**n,2718**n),H)
    return a*v/PI, t*(t*a-1/PI)/((1-t*t)*a)+2*tanh/v

def peak(eta,center):
    # Maximum bracket by log concavity and one upper tangent.
    t=val(center)
    e=val('0.000001')
    check(obj(eta,t-e)[1]>0 and obj(eta,t+e)[1]<0,'peak slopes')
    y,g=obj(eta,t)
    # |log(t*/t)| <= e/(t-e), exp(x) <= 1/(1-x)
    err=Ball(0,max(-g.a,g.b))*e/(t-e)
    check(err<1,'tangent radius')
    return Ball(y.a,(y/(1-err)).b)

def spectral_claim(eta='12188.08347', upper='12188.08348'):
    a=peak(eta,'0.56910716')
    b=peak(upper,'0.56910716')
    check(a<1,'subcritical endpoint')
    check(b>1,'supercritical endpoint')

def angular(limit='0.318'):
    check(ratio(val(4))<1/PI,'angular envelope at 4')
    check(val(limit)<1/PI,'normalized rank target')
    f=obj(21,val('1.9'))[0]
    check(obj(21,val(4))[1]<0,'large angle parameter slope')
    for l,r in [(4,5),(5,8),(8,12)]:
        check(obj(21,val(l))[0]*(1+PI*ratio(val(r)))/2<f,'angular tail')
    check(obj(21,val(12))[0]*PI/2<f,'unbounded angular tail')
    check(mu(root(val(8)/21))*2*atan(21/PI)/PI < f,'small odd band')
    check(S(val(21))>PI,'odd large band')
    t=root(val(320000)/12200)
    check(obj(12200,t)[1]<0,'large bandwidth slope')
    check(obj(12200,t)[0]*PI/2<obj(12200,val('0.57'))[0],'large bandwidth tail')

# Exact block enclosures. D is the weight scale, J is the vector scale.
D=10**12
J=10**5
G=J*J
CUTS=[8,16,40,90,190,365,665,1100,1800,2900,4500,6800,10200,
      14800,20900,28400,38000,50000,65000,83000,105000,132000,
      164000,201000,244000,290000,320000]
def blocks(R):
    def weight(p):
        return (4/PI*atan(R/(PI*p))/p).b
    cells=[]
    w=[]
    i=0
    while i<60*R:
        j=max(i+1,23*i//20)
        l,r=2*i+1,2*j-1
        cells.append((l,r))
        w.append(up(D*(j-i)*(weight(l)+weight(r)),2*H))
        i=j
    cells.append((2*i+1,None))
    w.append(up(D*(R/(PI*PI*i)).b,H))
    return cells,w

def freqgrid(end, factor=13):
    # x is stored in 10^-6 units. Rounding down only shortens a step.
    a=[50000]
    while a[-1]<end*10**6:
        a.append(a[-1]*factor//10)
    return a

def mesh_check(a):
    check(a[0]<=50000,'infrared endpoint')
    check(all(0<x<y and 10*y<=13*x for x,y in zip(a,a[1:])),'log mesh')
    check(log(val(13)/10)<val('0.263'),'mesh log')
    check((val(2)/(3*root(3)))*val('0.263')**2/8<val('0.0034'),'spline error')

def ranges(cells):
    # For i >= j, min/max of twice difference and twice sum.
    rs=[]
    for i,(p,q) in enumerate(cells):
        if q is None:
            break
        rs.append([(max(0,p-b),p+a,q-a,q+b) for a,b in cells[:i+1]])
    return rs

def matrix(rs,x,ceil_bit=1):
    # Lower/upper bounds in units G. Floored g, upper = ceil(floored mean) + 1.
    denom=4*x*x
    cache={}
    for row in rs:
        for box in row:
            for z in box:
                if z not in cache:
                    k=z*z*10**12
                    cache[z]=G*k//(k+denom)
    a=cache
    rows=[ [((a[b]+a[c])//2,(a[d]+a[e]+ceil_bit)//2+1)
             for b,c,d,e in row] for row in rs]
    n=len(rows)
    rows.append([(0,G)]*(n+1))
    return rows

def test_enclosures(ceil_bit=1):
    # Direct rational evaluations independent of the integer block formulas.
    # i=4, j=0 at x=1/20 needs the upper half-unit rounding.
    p=[0,1,2,3,4,5,8,14,27]
    cells=[(2*a+1,2*b-1) for a,b in zip(p,p[1:])]
    rs=ranges(cells)
    for x in [50000, 1098765, 37000000]:
        M=matrix(rs,x,ceil_bit)
        y=F(x,10**6)
        f=[F(k*k)/(y*y+k*k) for k in range(2*p[-1])]
        for i,row in enumerate(M[:-1]):
            for j,(l,r) in enumerate(row):
                for a in range(p[i],p[i+1]):
                    for b in range(p[j],p[j+1]):
                        c=G*(f[abs(a-b)]+f[a+b+1])/2
                        check(l<=c<=r,'block rounding')

def residual(M,w,infinite=False):
    # Pick ANY vector. Power steps only help find one. No spectral
    # approximation or normalization assertion is used in the proof.
    n=len(w)
    v=[0]*n if infinite else [J]*n
    if not infinite:
        for _ in range(2):
            z=[a*b for a,b in zip(w,v)]
            y=[0]*n
            for i,row in enumerate(M):
                zi=z[i]
                for j,(l,r) in enumerate(row):
                    c=(l+r)//2
                    y[i]+=c*z[j]
                    if j<i:
                        y[j]+=c*zi
            norm=isqrt(sum(a*b for a,b in zip(y,z)))
            v=[(b+norm//2)//norm for b in y]
    acc=0
    for i,row in enumerate(M):
        b=v[i]
        u=0
        for j,(l,r) in enumerate(row):
            c=b*v[j]
            d=max(r-c,c-l)
            u+=w[j]*d*d*(1 if i==j else 2)
        acc+=w[i]*u
    return acc

def rank_certificate():
    check(CUTS[0]==8 and CUTS[-1]==320000,'band coverage')
    check(all(x<y for x,y in zip(CUTS,CUTS[1:])),'ordered band cells')
    mesh_check(freqgrid(100))
    # Second derivative of g in log x bounded by 2/(3 sqrt(3)).
    # Additional 0.0034 in normalized norm covers interpolation.
    count=0
    worst=0
    print('Even s-wave certificate. R interval, nodes, upper / S (rounded up)')
    for L,R in zip(CUTS,CUTS[1:]):
        boxes,w=blocks(R)
        rs=ranges(boxes)
        xx=freqgrid(2*R)
        mesh_check(xx)
        mx=0
        for x in xx:
            M=matrix(rs,x)
            mx=max(mx,residual(M,w))
        # All x >= last: 0 <= C(x) <= C(last), v=0.
        mx=max(mx,residual(M,w,True))
        count+=len(xx)
        bound=val(F(isqrt(mx)+1,D*G))/Ball(S(val(L)).a,S(val(L)).a)+val('0.0034')
        print('%7d %7d %3d  %s'%(L,R,len(xx),decimal(bound.b,H,7,True)),flush=True)
        check(bound<val('0.318'),'even s-wave normalized')
        worst=max(worst,bound.b)
    print('All %d nodes plus both tails. Max <=' % count,decimal(worst,H,7,True))

# Off-shell bounds. Units: nm and eV. The constants are external inputs.
def span(l,h):
    return Ball(val(l).a,val(h).b)
RY=span('13.60569311','13.60569314')
A0=span('0.0529177210','0.0529177212')
E=2*RY*A0
TEMP=val(F(300*1380649,1602176634*10))
# 300 k_B/e = 300*(1.380649/1.602176634)*10^-4 eV
def material(mass='0.8',kappa='4.5',n0='0.690'):
    check(TEMP>val('0.02585199') and TEMP<val('0.02585201'),'units')
    check(E>val('1.4399645') and E<val('1.4399646'),'Coulomb convention')
    n=8*TEMP*val(mass)/(PI*2*RY*A0*A0)
    check(n>val(n0),'BKT density')
    check(RY*val(mass)/(val(kappa)**2*TEMP)<21,'mass dielectric box')
    check(8*TEMP>val('0.2068') and 8*TEMP<val('0.2069'),'Fermi threshold')
    check(RY/TEMP<527 and 23*RY/TEMP<val('12188.08347'),'mass translation')
    return n

def laguerre(a,n=40):
    # A_k=k! q^k L_k(-a), B_k=k! q^k Q_k(a) for a=p/q>0.
    p,q=a.numerator,a.denominator
    check(p>0 and n>=1,'positive argument')
    c,d,b,e=1,p+q,0,q
    norm=q
    for i in range(1,n):
        f=(2*i+1)*q+p
        g=(i*q)**2
        c,d=d,f*d-g*c
        b,e=e,f*e-g*b
        norm*=(i+1)*q
    check(d>=norm,'Laguerre scale')
    hi=1-a*F(e,d)
    lo=hi-F(norm*norm,d*d)
    return Ball(val(lo).a,val(hi).b)

def B(d='0.90',k='4.5',r='4.5'):
    return E*laguerre(2*F(k)*F(d)/F(r))/(8*val(k)*val(d)*TEMP)

def static_cases(edge='0.9088',limit='0.430'):
    check(B('0.9086')>val('0.5') and B(edge)<val('0.5'),'distance transition')
    check(B('1')<val(limit),'single spacer')
    check(B('1.5')*2<val('0.442'),'double spacer')
    check(B('1.6','3','6')<val('0.459'),'wide input box')
    check(B()>val('0.507'),'static test inconclusive at 0.90')

def dispersive(qcut='2.5',omega='2'):
    k=val('4.5')
    rho=k*val(qcut)
    h=(6/val(omega))**2
    c1=2*k+(h-2)*k*k+(1-k)*rho
    c2=1+2*k*h-k*k+(1-k)*rho
    check(c1>0 and c2>0,'dispersion polynomial')
    # Bare vacuum above qcut at d=1. Taylor lower sum for exp(2 qcut).
    x=2*val(qcut)
    term=total=val(1)
    for j in range(1,40):
        term=term*x/j
        total=total+term
    cap=B('1')+E/(8*TEMP*total)
    check(cap<val('0.477'),'ultraviolet remainder')
    return cap

@lru_cache(maxsize=None)
def values(omega,N):
    # At d=0.9 and k=r=4.5. Monotone J, rational outward argument bounds.
    scale=E/(8*val('4.5')*val('0.9')*TEMP)
    z=(2*PI*TEMP/val(omega))**2
    lower=F(z.a//10**64,10**16)
    upper=F(up(z.b,10**64),10**16)
    return [scale*Ball(laguerre(F(9,5)*(1+upper*j*j)).a,
                       laguerre(F(9,5)*(1+lower*j*j)).b) for j in range(2*N)]

def transfer(omega,N=256):
    b=values(omega,N)
    # HS tail is bounded by monotonicity and sum_{l>m} l^-2 <= 1/m.
    m=2*N-1
    hs=b[0]**2/3+4/(PI**2)*(sum(b[j]**2/(j*j) for j in range(1,m+1))
                              +Ball(0,(b[m]**2/m).b))
    # Integer trial vectors sqrt(p_i)*v_i in even and odd subspaces.
    Q=10**15
    l=[x.a*Q//H for x in b]
    u=[up(x.b*Q,H) for x in b]
    p=[4/(PI**2*(2*i+1)**2) for i in range(N)]
    w=[x.a*Q//H for x in p]
    rays=[]
    for parity in [1,-1]:
        v=[(l[i]+l[i+1])*(1 if parity==1 else 2*i+1) for i in range(N)]
        den=sum(up(x.b*Q,H)*y*y for x,y in zip(p,v))
        z=[a*c for a,c in zip(v,w)]
        num=0
        for i in range(N):
            for j in range(i+1):
                c=l[i-j]+(l[i+j+1] if parity==1 else -u[i+j+1])
                # True kernel differences are nonnegative.
                num+=(1 if i==j else 2)*z[i]*z[j]*max(0,c)
        rays.append(val(F(num,Q**2*den)))
    check(rays[0]>0 and rays[1]>0,'parity witnesses')
    high=root(hs-Ball(rays[1].a,rays[1].a)**2)
    return Ball(rays[0].a,high.b)

def dynamic_cases(left='3.87',right='3.88'):
    data=[transfer(z) for z in ('2',left,right)]
    check(data[0]<val('0.493'),'two eV budget')
    check(data[1]<val('0.5'),'dynamic upper')
    check(data[2]>val('0.5'),'dynamic lower')
    return data

def controls():
    cases=[
        ('too short spacer',lambda:static_cases(edge='0.90'),'distance transition'),
        ('too low cap',lambda:static_cases(limit='0.42'),'single spacer'),
        ('high threshold called safe',lambda:spectral_claim(eta='12188.08348'),'subcritical endpoint'),
        ('low threshold called unstable',lambda:spectral_claim(upper='12188.08347'),'supercritical endpoint'),
        ('bad normalized constant',lambda:angular(limit='0.319'),'normalized rank target'),
        ('missing grid point',lambda:mesh_check([50000,84500]),'log mesh'),
        ('too high density claim',lambda:material(n0='0.7'),'BKT density'),
        ('frequency crossing reversed',lambda:dynamic_cases(right='3.87'),'dynamic lower'),
        ('premature momentum cutoff',lambda:dispersive('1'),'ultraviolet remainder'),
        ('weakened spectral restriction',lambda:dispersive(omega='4'),'dispersion polynomial'),
        ('round upper mean down',lambda:test_enclosures(0),'block rounding'),
    ]
    for name,test,reason in cases:
        try:
            test()
        except ValueError as exc:
            check(str(exc)==reason,'unrelated failure in '+name)
            print('REJECTED',name,'-',reason)
        else:
            raise RuntimeError('undetected mutation '+name)
    print(len(cases),'negative controls rejected for the specified reasons')

def show(name,x,k=9):
    print(name,'in ['+decimal(x.a,H,k)+', '+decimal(x.b,H,k,True)+']')

def main():
    print('PC-008870 | Partial Result | deterministic rational enclosures')
    show('kBT at 300 K, eV',TEMP,12)
    show('BKT lower density at m/m_e=0.8, nm^-2',material())
    static_cases()
    for d in ['0.90','0.9086','0.9088','1','1.5']:
        show('B at d='+d+' nm',B(d))
    show('B with kappa=3, r0=6 nm, d=1.6 nm',B('1.6','3','6'))
    show('Dispersive upper certificate, bare beyond 2.5 nm^-1',dispersive())
    for omega,x in zip(('2','3.87','3.88'),dynamic_cases()):
        show('Sup incremental norm, d=0.90 nm, Omega='+omega+' eV',x)
    show('S logarithmic constant',C,13)
    spectral_claim()
    angular()
    print('Angular and odd-sector inequalities passed')
    for a,t in [('21','1.90699543'),('527','0.92879024'),
                ('12188.08347','0.56910716'),('12188.08348','0.56910716')]:
        show('Projected supremum H('+a+')',peak(a,t),12)
    test_enclosures()
    print('Direct small-block rational cross-checks passed')
    rank_certificate()
    controls()
    print('PASS | numerical certificates only | physical hypotheses remain conditional')

if __name__=='__main__':
    main()
