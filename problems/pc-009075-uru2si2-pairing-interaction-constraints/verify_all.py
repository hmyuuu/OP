#!/usr/bin/env python3
"""Exact outward certificates for PC-009075. No inputs, files or network."""
from fractions import Fraction as F
from math import isqrt

# Energies in 0.001 meV, squared energies in 10^-6 meV^2,
# momenta in 0.001 inverse angstrom, velocities in 0.1 meV angstrom.
U = 10**6
S = 10**16 * U   # reciprocal of squared integer energy to fixed point
H = 10
L = 2*H+1
M_MAX = 1024*U
T_MIN = 812
T_MAX = 128000
B_MAX = 160*U

def up(a,b):
    return -(-a//b)

def contrast(s,a,b):
    # upper bound for C(s), with a=None for the satellite estimate
    if a is None:
        return up(S*b, s*(s+b))
    return up(S*a*b*(2*s+a+b), s*(s+a)*(s+b)*(s+a+b))

def normal(s,a,b):
    # lower bound for N(s)
    if a is None:
        return S*(2*s+b)//(s*(s+b))
    return S*(2*s+a+b)*(s*(s+a+b)+(s+a)*(s+b))//(s*(s+a)*(s+b)*(s+a+b))

def schur(p,total,w):
    H=len(w)-1
    # Find h>=1, nonincreasing up to H, then flat. Test every row.
    if total < w[0]:
        return True
    if p[0]+p[1] >= w[0] or total >= w[-1]:
        return False
    h=[10**15]*(H+1)
    for it in range(18):
        v=[]
        for i in range(H+1):
            z=total*h[H]
            for j in range(H):
                z+=(p[abs(i-j)]+p[i+j+1])*(h[j]-h[H])
            v.append(z)
        if all(z < r*t for z,r,t in zip(v,w,h)):
            return True
        if it>=2 and all(z >= r*t for z,r,t in zip(v,w,h)):
            return False
        y=[up(z,r) for z,r in zip(v,w)]
        if y[0]==0:
            return False
        h=[max(1,up(vv*10**15,y[0])) for vv in y]
        if any(t<s for t,s in zip(h,h[1:])):
            return False
    return False

def test_box(a,b,m,M,t,T,g,G,num,den):
    # num/den is the bare cost per unit of static row weight
    p=[contrast(m+i*t*(i*t+2*g),a,b) for i in range(L)]
    # Integrate l^-4 after several dyadic blocks
    tail=0
    j=L
    while j<16*L:
        tail+=j*contrast(m+j*t*(j*t+2*g),a,b)
        j*=2
    tail+=up(S*b,3*t**4*(j-1)**3)
    total=2*(sum(p)+tail)-p[0]
    n0=normal(M,a,b)
    w=[n0+n0*num//den]
    if total<w[0]:
        return True
    if p[0]+p[1]>=w[0]:
        return False
    z=n0
    for i in range(1,H+1):
        z+=2*normal(M+i*T*(i*T+2*G),a,b)
        w.append(z+n0*num*(2*i+1)//den)
    return schur(p,total,w)

def cover(R,mode,num,den):
    # R is a sphere radius. The sweep parameter u describes the in-plane
    # share of the mean squared radii measured in units of the cap R^2.
    sat=mode=='S'
    gap,g0,g1={'Z':(1900,800,1000),'W':(1650,0,1000),'S':(4000,600,800)}[mode]
    def bounds(u,v):
        a=None if sat else up((2*242*R)**2*v,100*U)
        b=up((2*332*R)**2*(U-u),100*U)
        d=590*U-2*R*(isqrt(v*U)+1)
        return a,b,(23*d)**2//(U*U) if sat else 0
    stack=[(0,U,gap*gap+g0*g0,M_MAX,T_MIN,T_MAX,g0,g1)]
    boxes=0
    while stack:
        u,v,m,M,t,T,g,G=stack.pop()
        a,b,shift=bounds(u,v)
        m=max(m,gap*gap+g*g+shift)
        if m>M:
            continue
        boxes+=1
        if test_box(a,b,m,M,t,T,g,G,num,den):
            continue
        # Heuristics only. Children cover the closed parent box, with
        # endpoints shared. Failing to close a box is fatal.
        options=[((M-m)*U//m,2),((T-t)*U//(t+g),4),
                 ((G-g)*U//(t+g),6),((v-u)*(1 if sat else 2),0)]
        x=[u,v,m,M,t,T,g,G]
        _,i=max(((s,i) for s,i in options if x[i+1]-x[i]>1),default=(0,-1))
        if i<0:
            raise ArithmeticError((mode,R,num,den,x,a,b,boxes))
        mid=isqrt(x[i]*x[i+1]) if i in (2,4) else (x[i]+x[i+1])//2
        mid=max(x[i]+1,min(mid,x[i+1]-1))
        lo=x.copy()
        lo[i+1]=x[i]=mid
        stack.extend((x,lo))
    return boxes

def require(condition, msg):
    if not condition:
        raise AssertionError(msg)

def fixed(x,upper=False):
    f=x*(S//U)
    return up(f.numerator,f.denominator) if upper else f.numerator//f.denominator

def rayleigh(p,w,head):
    # On a finite support a single trial vector suffices for a lower bound.
    # Its construction can round arbitrarily. Check the quotient exactly.
    h=[10**12]*head
    for _ in range(16):
        v=[sum((p[abs(i-j)]+p[i+j+1])*h[j] for j in range(head))
           for i in range(head)]
        y=[max(1,z//r) for z,r in zip(v,w)]
        h=[max(1,z*10**12//y[0]) for z in y]
    a=sum((p[abs(i-j)]+p[i+j+1])*h[j]*h[i]
          for i in range(head) for j in range(head))
    b=sum(z*z*r for z,r in zip(h,w))
    return F(a,b)

TLO,THI=F(812164,U),F(812165,U)

def cost(n,lam,h,upper):
    z=n[0]
    w=[]
    for i in range(h):
        if i:
            z+=2*n[i]
        b=n[0]*(2*i+1)*lam.denominator
        w.append(z+(up(b,lam.numerator) if upper else b//lam.numerator))
    return w

def critical(lam,above,h=64):
    # At onset in model B the pairing numerator is P, cost from P+Q.
    # above=True tests a coupling above onset.
    def pq(l,t,c):
        x=F(23,10)**2+(F(9,10)+l*t)**2+3
        return 2*x/(x*x-1), x/(2*(x*x-c))
    c0,c1=F(171572,10**6),F(171573,10**6)
    p=[fixed(pq(l,THI if above else TLO,c0)[0],not above)
       for l in range(2*h+1)]
    n=[fixed(sum(pq(l,TLO if above else THI,c1 if above else c0)),above)
       for l in range(h+1)]
    w=cost(n,lam,h+1,above)
    if above:
        return rayleigh(p,w,h)>1
    tail=fixed(2/(TLO**2*(2*h)),True)
    return schur(p,2*(sum(p)+tail)-p[0],w)

def witness(R,mode,lam):
    # Opposite sheet signs on a C4 star. Second radius is 999/1000
    # of the first. Use the Z peak alone with upper velocities.
    r=F(R,1000)
    d,g=(F(19,10),F(4,5)) if mode=='Z' else (F(33,20),F(0))
    X=F(242,10)**2*r*r*F(11,20)
    Z=F(332,10)**2*r*r*F(9,20)
    f=F(999,1000)
    a,b=4*f*X,4*f*Z
    m=d*d+(1-f)**2*(X+Z)
    h=32
    def terms(i,t):
        s=m+(g+i*t)**2
        return (1/s,1/(s+a),1/(s+b),1/(s+a+b))
    p=[]
    for i in range(2*h):
        e,j,k,q=terms(i,THI)
        p.append(fixed(e-j-k+q))
    n=[fixed(sum(terms(i,TLO)),True) for i in range(h)]
    return rayleigh(p,cost(n,lam,h,True),h)

def physical_scales():
    # Alternating brackets on Machin's formula.
    def at(q,n):
        return sum(F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(n))
    pl=16*at(5,12)-4*at(239,7)
    ph=16*at(5,13)-4*at(239,6)
    kb=F(13806490,1602176634)*10
    require(TLO<3*pl*kb<3*ph*kb<THI,'thermal scale')
    require(F(T_MIN,1000)<TLO,'sweep start')
    require(F(59,100)<2*pl*401/4128<2*ph*413/4128<F(67,100),
            'satellite location')
    require(F(44,1000)**2>F(1,237)**2*100,'ring in-plane radius')
    r2=F(100,237**2)+F(2,65**2)
    require(F(47,1000)**2<r2<F(48,1000)**2,'ring sphere')
    # Onsager circular radii, hbar from the SI definition of h.
    for freq,j in [(90,52),(200,77),(400,110),(1100,182)]:
        c=4*freq*F(1602176634,662607015)*F(1,10**6)
        require(F(j,1000)**2<pl*c<ph*c<F(j+2,1000)**2,
                'Onsager units')
    require((2*332*190)**2<=100*B_MAX,'b envelope')
    require(4400**2+1000**2+up((242*(670+380))**2,100)+B_MAX<M_MAX,
            'base envelope')
    require(B_MAX<T_MAX**2 and 4*(M_MAX+B_MAX)<2*T_MAX**2,'hot tail')
    require(F(2828427,2000000)**2<2<F(2828428,2000000)**2,
            'sqrt two enclosure')
    require(F(707,1000)**2<F(1,2)<F(708,1000)**2,'angular cosine')
    require(F(83,100)+F(7,10)*F(20,81)>1,'mix bracket')
    require(F(1,4)*F(708,1000)<F(18,100),'weak channel bound')
    # Sufficient derivative margin from (2l+1)^2 <= 2l(4l+1/2)
    # or (l-1)(4l+1) >= 0. Check the limiting l=1 equality.
    require((2+1)**2==2*(4+F(1,2)),'temperature derivative margin')
    require(F(1,4)*(1-1/F(91,10)**2)>F(20,81),'mix ratio')
    require(1-F(708,1000)/4==F(823,1000),'lower mix')
    require(F(1,4)*(F(708,1000))<F(823,1000),'positive comparison')
    require(F(5,4)/F(91,10)<F(1,4),'odd harmonic cap')
    require(F(1,8)+F(708,1000)/4<F(31,100),'B row cap')
    x=F(91,10)
    for z in [F(171572,U),F(171573,U)]:
        n=2*x/(x*x-1)+x/(2*(x*x-z))
        for p in [F(823,1000),F(83,100)]:
            dv=2*(p-F(1,16))*(1/(x-1)-1/(x+1))/n
            require(F(133,1000)<dv<F(136,1000),'vertical transport contrast')

# An exact element of Q(sqrt(2)) is a pair (a,b) for a+b*sqrt(2).
def add(x,y):
    return (x[0]+y[0],x[1]+y[1])

def scale(k,x):
    return (k*x[0],k*x[1])

def cos8(j):
    return [(1,0),(0,F(1,2)),(0,0),(0,F(-1,2)),(-1,0),
            (0,F(-1,2)),(0,0),(0,F(1,2))][j%8]

def table(p,vertical=2,lose=False):
    # Group the actual angular transform by the squared dispersive shift.
    a={}
    for j,s,w in [(0,-1,p),(4,1,p),(2,1,1-p),(2,-1,1-p),
                  (1,-1,F(1,4)),(3,1,F(1,4))]:
        for i in set((j,(-j)%8)):
            if lose and j==1 and i==7:
                continue
            z=add((2+(vertical if s<0 else 0),0),scale(-2,cos8(i)))
            for k in range(5):
                for e in range(2):
                    key=(k,e,z)
                    wt=w if j in (0,4) else w/2
                    v=scale(wt*s**e,cos8(k*i))
                    a[key]=add(a.get(key,(0,0)),v)
    return {key:v for key,v in a.items() if v!=(0,0)}

def harmonics(vertical=2,lose=False,sign=1):
    # Check affine dependence by the two endpoints. Each row below gives
    # the coefficients of the poles 2,4,4-sqrt(2),2+sqrt(2).
    for p in (F(0),F(1)):
        a=table(p,vertical,lose)
        def row(k,e):
            return [a.get((k,e,z),(0,0))
                    for z in [(2,0),(4,0),(4,-1),(2,1)]]
        def r(x):
            return (x,0)
        q=F(1,4)
        c=(0,F(sign,8))
        for k in range(5):
            for e in range(2):
                if k==0:
                    expected=[r(1-p+p*(-1)**e),r(p+(1-p)*(-1)**e),
                              r(q*(-1)**e),r(q)]
                elif k==2:
                    expected=[r(p*(-1)**e-(1-p)),r(p-(1-p)*(-1)**e),
                              r(0),r(0)]
                elif k==4:
                    expected=[r(1-p+p*(-1)**e),r(p+(1-p)*(-1)**e),
                              r(-q*(-1)**e),r(-q)]
                else:
                    b=scale(1 if k==1 else -1,c)
                    expected=[r(p*(-1)**e),r(-p),scale((-1)**e,b),scale(-1,b)]
                require(row(k,e)==expected,'harmonic or pole mismatch')

def sector_split():
    # The poles on oblique edges are independent of p. A transfer
    # between sublattices contributes the same coefficient both ways.
    # The axial and diagonal rows can therefore be tuned separately.
    aa,dd=table(F(0)),table(F(1,8))
    for key in set(aa)|set(dd):
        k,e,z=key
        if z[1]!=0 or (k,e)==(0,0):
            require(aa.get(key)==dd.get(key),'sublattice invariance')
    for z in [(2,0),(4,0)]:
        require(aa[2,0,z]==(-1,0) and dd[2,0,z]==(F(-3,4),0),
                'B1g and B2g splitting')
    # Angular quartic for a normalized doublet. The three independent
    # averages f_x^4, f_y^4, f_x^2 f_y^2 use exact squared cosines.
    xx=[cos8(j)[0]**2+2*cos8(j)[1]**2 for j in range(8)]
    require(sum(x*x for x in xx)==3 and sum(x*(1-x) for x in xx)==1,
            'quartic angular average')

def identities(bad=False):
    # Check the mixed finite difference and integer enclosure independently.
    for s,a,b in [(3,4,2),(8000123,4213041,60307421),(3,0,1)]:
        c=F(1,s)-F(1,s+a)-F(1,s+b)+F(-1 if bad else 1,s+a+b)
        n=F(1,s)+F(1,s+a)+F(1,s+b)+F(1,s+a+b)
        require(contrast(s,a,b)-1<S*c<=contrast(s,a,b),'mixed difference')
        require(normal(s,a,b)<=S*n<normal(s,a,b)+1,'normal sum')
        require(contrast(s,None,b)-1<S*(F(1,s)-F(1,s+b))<=contrast(s,None,b),
                'vertical difference')

def weak():
    # Bound the entire Eg block of B even dropping bare cost and Q in L.
    h=20
    def fun(l,t):
        x=F(23,10)**2+(F(9,10)+l*t)**2+3
        return 2*x/(x*x-1)
    c=F(31,100)
    p=[fixed(fun(l,TLO)*c,True) for l in range(2*h+1)]
    w=[fixed(fun(0,THI)+2*sum(fun(j,THI) for j in range(1,i+1)))
       for i in range(h+1)]
    tail=fixed(c*2/(TLO**2*(2*h)),True)
    return schur(p,2*(sum(p)+tail)-p[0],w)

def controls():
    def lower(l):
        require(critical(l,False),'lower critical enclosure')
    def upper(l):
        require(critical(l,True),'upper critical enclosure')
    def example(l):
        require(witness(190,'Z',l)>1,'attainment')
    trials=[
        ('shift reflected vertical pole',lambda:harmonics(vertical=3)),
        ('delete one oblique edge',lambda:harmonics(lose=True)),
        ('reverse first angular harmonic',lambda:harmonics(sign=-1)),
        ('reverse fourth corner of contrast',lambda:identities(bad=True)),
        ('raise lower critical endpoint to 0.95',lambda:lower(F(95,100))),
        ('lower upper critical endpoint to 0.90',lambda:upper(F(9,10))),
        ('weaken two-sheet witness to 1.50',lambda:example(F(3,2)))]
    for label,trial in trials:
        try:
            trial()
        except AssertionError as err:
            print('REJECT',label,'|',str(err))
        else:
            raise AssertionError('mutation survived: '+label)
    print('PASS negative controls',len(trials))

def main():
    print('PC-009075 | Partial Result | integer and rational certificates')
    physical_scales()
    harmonics()
    sector_split()
    identities()
    print('PASS scales, transfer identities and 10 angular Fourier rows (k=0..4, e=0,1)')
    require(critical(F(923,1000),False),'critical lower')
    require(critical(F(924,1000),True),'critical upper')
    require(weak(),'model B Eg exclusion')
    print('PASS T=1.5 K | 0.923 < lambda_c < 0.924 | B Eg excluded at any scale')
    print('PASS vertical transport contrast in (0.133,0.136)')
    print('PASS mixture bracket 1-sqrt(2)/8 < p* < 0.83 and crossing margins')
    for mode,r,num,den in [('W',82,0,1),('Z',110,0,1),('W',100,1,4),
                           ('W',190,20,21),('Z',190,20,33)]:
        b=cover(r,mode,num,den)
        c=cover(r,'S',num,den)
        limit=str(F(den,num)) if num else 'unbounded'
        print('PASS',mode+'+S','R_milli',r,'lambda_cap',limit,
              'tested boxes',b,c)
    for mode,r,lam in [('W',84,100),('Z',113,200),('W',100,F(43,10)),
                       ('W',190,F(28,25)),('Z',190,F(7,4))]:
        v=witness(r,mode,lam)
        j=v.numerator*10**6//v.denominator
        require(j>10**6,'two-sheet trial')
        print('PASS trial',mode,'R_milli',r,'lambda',lam,'quotient >=',str(j)+'/1000000')
    controls()
    print('PASS all numerical claims tested | model assumptions require physical input')

if __name__=='__main__':
    main()
