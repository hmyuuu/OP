#!/usr/bin/env python3
"""Offline numerical certificate for PC-007961. No data files, network or floats."""
from fractions import Fraction as Q
from math import factorial
from functools import lru_cache
from itertools import combinations

class Rejected(Exception):
    pass

def require(value, message):
    if not value:
        raise Rejected(message)

def floor(x):
    return x.numerator // x.denominator

def ceil(x):
    return -floor(-x)

SCALE = 10**23

class I:
    """Closed rational interval. Only trim and rendering deliberately round."""
    __slots__ = ('lo','hi')
    def __init__(self, lo, hi=None):
        self.lo, self.hi = Q(lo), Q(lo if hi is None else hi)
        require(self.lo <= self.hi, 'interval ordering')

    def trim(self):
        return I(Q(floor(self.lo*SCALE),SCALE), Q(ceil(self.hi*SCALE),SCALE))

    def __add__(self, y):
        y = iv(y)
        return I(self.lo+y.lo,self.hi+y.hi)
    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi,-self.lo)

    def __sub__(self, y):
        return self + (-iv(y))

    def __rsub__(self, y):
        return iv(y) + (-self)

    def __mul__(self, y):
        y = iv(y)
        ends = [a*b for a in (self.lo,self.hi) for b in (y.lo,y.hi)]
        return I(min(ends),max(ends))
    __rmul__ = __mul__

    def __truediv__(self, y):
        y = iv(y)
        require(y.lo*y.hi>0, 'no division by zero')
        return self * I(1/y.hi,1/y.lo)

    def __rtruediv__(self, y):
        return iv(y)/self

    def __pow__(self, n):
        require(isinstance(n,int) and n>=0, 'nonnegative integer power')
        if n==0:
            return I(1)
        a,b = self.lo**n,self.hi**n
        return I(0 if n%2==0 and self.lo<=0<=self.hi else min(a,b), max(a,b))

    def mag(self):
        return max(abs(self.lo),abs(self.hi))

    def show(self, digits=7):
        return '['+down(self.lo,digits)+', '+up(self.hi,digits)+']'

def iv(x):
    return x if isinstance(x,I) else I(x)

def dec(n,d):
    a,b=divmod(abs(n),10**d)
    return ('-' if n<0 else '')+str(a)+'.'+str(b).zfill(d)

def down(x,d=7):
    return dec(floor(x*10**d),d)

def up(x,d=7):
    return dec(ceil(x*10**d),d)

def pm(x):
    return I(-x,x)

def atan_inv(m):
    n=24
    v=sum(Q((-1)**j,(2*j+1)*m**(2*j+1)) for j in range(n))
    return v+pm(Q(1,(2*n+1)*m**(2*n+1)))

PI=(16*atan_inv(5)-4*atan_inv(239)).trim()
H=Q('6.62607015e-34')
U=I('1.66053e-27','1.66055e-27')
C=299792458
KB=Q('1.380649e-23')
NM=Q('1e-9')
M=24000000
D=266*NM
RC=100*NM
RAD=17*NM
TAU=(M*U*D**2/H).trim()
MU=I('.995','1.005')
LAM=Q('3e-17')
ERR=Q('.004')
P=(0,2,9,21,23)
SIG=(1,-1,-1,1,-1)
PRE=Q(12,7)
LO,HI=Q(1,7),Q(13,7)
RA,RB=Q(1,2),Q(1,12)
SLOPES={Q(3,16),Q(1,2),Q(7,24),Q(23,96),Q(1,12),Q(19,48)}
# Declared per-edge affine noise allowances, indexed by (order, 14*s).
KAP={(1,2):1,(2,9):4,(3,21):16,(4,23):14,(1,7):5,(2,19):24,
     (1,12):23,(2,14):11}

def exp_poly(x, integrate=False):
    # exp(-x) or integral from 0 to 1 of exp(-x*t^2) dt.
    require(0<=x<=10,'exponential domain')
    n=56
    term=Q(1)
    s=term
    for j in range(1,n+1):
        term*= -x/j
        s+=term/(2*j+1 if integrate else 1)
    rem=abs(term)*x/(n+1)/(2*n+3 if integrate else 1)
    return (s+pm(rem)).trim()

@lru_cache(None)
def epoint(x,integrate):
    return exp_poly(x,integrate)

def ex(x,integrate=False):
    x=iv(x).trim()
    return I(epoint(x.hi,integrate).lo,epoint(x.lo,integrate).hi)

def point_loss(s):
    return 1-ex((s*D/(2*RC))**2,True)

@lru_cache(None)
def trig(s, odd):
    # Maclaurin through degree 55, real argument, all derivatives <= 1.
    x=(PI*s).trim()
    val=I(0)
    for j in range(odd,56,2):
        val+=(-1)**(j//2)*x**j/factorial(j)
    return (val+pm(x.mag()**56/factorial(56))).trim()

@lru_cache(None)
def bessel(n,x):
    # Series for integer J_n at a point, 32 terms and a geometric tail.
    require(n>=0 and abs(x)<=5, 'Bessel domain')
    term=(x/2)**n/factorial(n)
    y=term
    for j in range(1,32):
        term*= -x*x/(4*j*(n+j))
        y+=term
    rho=x*x/(4*32*(n+32))
    return (y+pm(abs(term)*rho/(1-rho))).trim()

def coeff(n,s,phi,width):
    # Actual argument phi' sin(pi*s/mu) around the central signed x.
    sn,cs=trig(s,1),trig(s,0)
    a=phi*sn
    x=(a.lo+a.hi)/2
    h=PI.hi*s*(1/MU.lo-1)
    ds=cs.mag()*h+h*h/2
    dx=(a.hi-a.lo)/2+phi*ds+width*min(1,sn.mag()+ds)
    y=bessel(n,x)
    deriv=(bessel(n-1,x)-bessel(n+1,x))/2
    return y,(y+pm(deriv.mag()*dx+dx*dx/4)).trim()

def factors(n,r,det):
    v=(r*5)**2+((1-r)*det)**2+2**2
    return ex((n*2*PI/266)**2*v/2)

def loss(s,lam,gas):
    # Encloses the triangular path average, per second.
    u=s/MU
    env=gas+5*10**9*(D*u)**2/3
    sphere=1-RAD**2/(2*RC**2)
    csl=lam*M**2*MU**2*point_loss(u)*I(sphere,1)
    return env.trim(),csl.trim()

def environmental_checks(out):
    # Sufficient planning conditions. These are NOT material measurements.
    require(2100*4*PI.lo*RAD**3/3 > M*MU.hi*U.hi,'sphere radius')
    require(Q('4.2556')<TAU.lo<=TAU.hi<Q('4.2558'),'Talbot time')
    gas=4*Q('9e-14')/(KB*20)*PI*RAD**2*470
    b=KB*20*2*PI/(H*C)
    pol=4*PI*RAD**3
    # zeta(p) <= 1 + 2^-p + integral_2^infty u^-p du
    z=lambda p: 1+Q(1,2**p)+Q(1,(p-1)*2**(p-1))
    absorb=2*C/PI**2*(pol/10)/6*factorial(5)*z(6)*b**6
    scatter=C/PI**2*pol**2/(6*PI)*2*factorial(8)*z(9)*b**9
    ray=Q(4,3)*(PI*RAD/D)**3*Q('.28')*Q('4.33')
    require(gas.hi<Q('.00056'),'gas allocation')
    require((absorb+scatter).hi<3500000000,'thermal allocation')
    require(ray.hi<Q('.0131'),'pulse scattering scale')
    # Planning scales at nominal mass. The command phase is discretized
    # separately from calibrated random jitter.
    v=H/(4*PI*(M*U)*(4*NM))
    kick=H/(M*U*D)
    require((v*104).hi<Q('37e-6'),'free expansion scale')
    require((4+Q('4.33'))*PI.hi/16384<Q('.0016'),'command grid')
    fluence=Q('4.30')*H*C/(4*PI**2*(Q('16.3')*NM)**3*Q('.27'))
    out('Planning scales: rms speed [um/s] '+(v*10**6).show(5)+
        ', recoil [nm/s] '+(kick*10**9).show(4)+
        ', antinode fluence [J/m^2] '+fluence.show())
    out('Talbot time [s] '+TAU.show())
    out('Planning caps: gas [1/s] <= '+up(gas.hi,9)+
        ', thermal [1/(m^2 s)] <= '+str(ceil((absorb+scatter).hi))+
        ', Rayleigh antinode mean <= '+up(ray.hi))

def geometry(out):
    a,b=RA,RB
    require(LO/RB==PRE and LO==(P[1]-P[0])/Q(14) and
            LO*D==38*NM and HI*D==494*NM,'common timing and separation')
    v=lambda r:(1/r,1/(1-r))
    u,w=v(a),v(b)
    A,B=w[0]-u[0],w[1]-u[1]
    require(A+B==Q(100,11) and A*A-B*B==Q(12000,121), 'tomography rank')
    # A common stationary kernel has an identifiable shell integral.
    # Bound a homogeneous central-mass CSL scenario separately from mixtures.
    l,h=LO,HI
    f=h*point_loss(h)-l*point_loss(l)
    g=(A+B)*TAU*LAM*M**2*f
    g=g*I(1-RAD**2/(2*RC**2),1)
    require(g.lo>Q('.74') and g.hi<Q('.81'),'CSL shell')
    out('Three-row determinant '+str(A*A-B*B)+
        ', central-mass CSL shell log loss '+g.show())

def curvature(out,weights=(9,-44,40,-5)):
    knots=[Q(i,7) for i in (1,6,8,13)]
    require(all(sum(w*s**p for w,s in zip(weights,knots))==0
                for p in (0,1,3)), 'curvature nuisance cancellation')
    accum=[x*point_loss(x) for x in knots]
    k=I(0)
    for j in range(3):
        dx=knots[j+1]-knots[j]
        coeff_j=-sum(weights[:j+1])*dx/10
        require(coeff_j==[Q(-9,14),1,Q(-5,14)][j],'curvature normalization')
        k+=coeff_j*(accum[j+1]-accum[j])/dx*I(1-RAD**2/(2*RC**2),1)
    k=k*LAM*M**2
    sensitivity=2*sum(abs(x) for x in weights)/(10*TAU*Q(100,11))
    require(Q('.00399')<k.lo<=k.hi<Q('.00435') and
            sensitivity.hi<Q('.507'),'curvature gap')
    out('Optional eight-cell curvature [1/s] '+k.show(9)+
        ', log error multiplier <= '+up(sensitivity.hi))

def witness(out,det,gas,phi,blur,nw,signs):
    w=I(1)
    robust=Q(1)
    rows=set()
    maxt=Q(0)
    for i,j in combinations(range(5),2):
        n=j-i
        s=Q(P[j]-P[i],14)
        r=s/(n*PRE)
        rows.add(r)
        T=PRE*TAU/(1-r)
        maxt=max(maxt,T.hi)
        require(0<r<1 and n*r*PRE==s,'reachable chord')
        c=signs[i]*signs[j]
        ideal,jbox=coeff(n,s,phi,Q('.03'))
        w+=Q(2,5)*c*ideal
        env,col=loss(s,LAM,gas)
        total=T.hi*(env.hi+col.hi)
        k=Q(KAP[(n,int(14*s))],1000)
        require(total*r/2<=k<=Q('.024'),'post-flight allowance')
        trans=factors(n,r,det).lo*ex(total).lo
        m=(c*jbox).hi+blur
        z=max(m,m*trans)+ERR
        zrob=(1+k)*(z+ERR)+k
        robust+=Q(2,5)*zrob
        out('  '+str(i)+str(j)+'  sign='+str(c)+'  n='+str(n)+'  s='+str(s)+'  r='+str(r)+
            '  k='+up(k,3)+'  signed mean <= '+up(z))
    require(rows==SLOPES and maxt<Q('14.60'),'witness flight geometry')
    require(Q('-.534')<w.lo<=w.hi<Q('-.533'),'ideal signed score')
    require(robust<=Q('-.21'),'robust witness gap')
    # Shifted and reweighted single-shot score ranges over < 8.25.
    length=8*(1+Q('.024'))+4*ERR*Q('.024')
    require(length<Q('8.25'),'score range')
    power=2*nw*Q('.105')**2/Q('8.25')**2
    require(power>7,'witness sample size')
    out('Ideal score '+w.show()+', corrected score <= '+up(robust)+
        ', Hoeffding exponent >= '+down(power))
    return maxt*nw

def ratio(out,lam,gas,det,blur,nc,theta,phi):
    env=[]; csl=[]; tmax=Q(0)
    for s,sign in [(LO,1),(HI,-1)]:
        _,B=coeff(1,s,phi,Q('.03'))
        B=sign*B+pm(blur)
        require(Q('.55')<=B.lo<=B.hi<=Q('.61'),'grating response')
        for r in (RA,RB):
            T=TAU*s/(r*(1-r))
            tmax+=T.hi
            A=factors(1,r,det)
            require(A.lo>=Q('.98'),'row response')
            e,c=loss(s,lam,gas)
            env.append((T*e).hi)
            csl.append(T*c)
            out('  s='+str(s)+'  r='+str(r)+'  T [s] '+T.show(4)+
                '  env <= '+up(env[-1])+'  CSL '+csl[-1].show())
    require(tmax<146,'four-cell flight time')
    # Cell order (low,short), (low,long), (high,short), (high,long).
    a=env[0]+env[3]
    b=csl[0].lo+csl[3].lo
    c=csl[1].hi+env[1]+csl[2].hi+env[2]
    fourth_lin=Q('.98')*Q('.55')*ex(env[3]).lo-ERR
    fourth_alt=Q('.61')*ex(csl[3].lo).hi+ERR
    require(fourth_lin>Q('.481') and fourth_alt<Q('.204'),'long exposure separation')
    out('Long cell: linear >= '+down(fourth_lin)+', CSL <= '+up(fourth_alt))
    pref=(Q('.98')*Q('.55'))**2
    # Only the marginal first moments must be balanced by row/column.
    eps=ERR+(1-Q('.98'))*(Q('.61')-Q('.55'))/4
    penalty=(1+theta)*(2*Q('.61')*eps+eps**2)
    lin=pref*(ex(a).lo-theta)-penalty
    alt=pref*(theta*ex(c).lo-ex(b).hi)-penalty
    require(lin>Q('.038') and alt>Q('.038'),'product margin')
    exponent=nc*Q('.038')**2/(2*(1+theta**2))
    require(exponent>7,'product sample size')
    out('Product contrast: linear >= '+down(lin)+', CSL <= '+up(-alt)+
        ', Hoeffding exponent >= '+down(exponent))
    return tmax*nc

def verify(out,det=8,gas=Q('.0006'),phi=Q('4.30'),blur=Q('.020'),
           nw=22500,nc=15000,lam=LAM,theta=Q('.733'),signs=SIG,
           weights=(9,-44,40,-5)):
    require(ex(7).hi<Q('.001'),'exponential threshold')
    environmental_checks(out)
    geometry(out)
    curvature(out,weights)
    out('Delayed-choice edges')
    a=witness(out,det,gas,phi,blur,nw,signs)
    out('Four-cell attenuation scan')
    b=ratio(out,lam,gas,det,blur,nc,theta,phi)
    require(a+b<30*86400,'exposure')
    out('Trials '+str(nw+4*nc)+', serial free-flight days <= '+up((a+b)/86400,4))
    light=M//20
    require(light*MU.lo>=10**6 and lam*20**3*light**3==lam*M**3,'mass similarity')
    fall=Q('9.81')*(a/nw/20)**2/2
    require(fall<Q("2.62"),'short-drop witness')
    out('Scaled witness at '+str(light)+' u: T [s] <= '+up(a/nw/20,5)+
        ', ballistic drop [m] <= '+up(fall,4))

def main():
    print('PC-007961 | Partial Result | exact rational enclosures')
    verify(print)
    controls=[
        ('distorted curvature weights',dict(weights=(9,-43,39,-5)),'curvature nuisance cancellation'),
        ('flip middle coefficient',dict(signs=(1,-1,1,1,-1)),'ideal signed score'),
        ('coarse readout 30 nm',dict(det=30),'robust witness gap'),
        ('pulse error 0.08',dict(blur=Q('.08')),'robust witness gap'),
        ('gas tenfold',dict(gas=Q('.006')),'post-flight allowance'),
        ('witness 500 shots',dict(nw=500),'witness sample size'),
        ('linear substituted for CSL',dict(lam=Q(0)),'long exposure separation'),
        ('misplaced product cut',dict(theta=Q('.95')),'product margin'),
        ('scan 1000 per cell',dict(nc=1000),'product sample size')]
    for label,opts,reason in controls:
        try:
            verify(lambda line: None,**opts)
        except Rejected as exc:
            if str(exc)!=reason:
                raise
            print('REJECTED | '+label+' | '+str(exc))
        else:
            raise RuntimeError('negative control accepted: '+label)
    print('PASS | conditional design only | no measurements')

if __name__=='__main__':
    main()
