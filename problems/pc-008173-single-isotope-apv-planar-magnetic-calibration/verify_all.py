#!/usr/bin/env python3
"""PC-008173. Exact arithmetic for the conditional Ba+ construction.
No inputs, packages, network, threads, external files, or random choices.
The design witness is synthetic. See proof.md for the hypotheses.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial, isqrt

def check(ok, what):
    if not ok:
        raise ValueError(what)

def dec(x, places=9, up=True):
    """Directed decimal for nonnegative rational numbers."""
    check(x >= 0, "display sign")
    k = 10**places
    v = -((-x*k)//1) if up else (x*k)//1
    return "%d.%0*d" % (v//k, places, v % k)

def root(x, up=True):
    grid = 10**55
    n = isqrt((x*grid**2)//1)
    return Q(n + int(up and n*n != x*grid**2), grid)

# Closed rational intervals, endpoints rounded out after each operation.
GRID = 10**66
class I:
    def __init__(self, a, b=None):
        if b is None:
            b = a
        self.l = Q((Q(a)*GRID)//1, GRID)
        self.h = Q(-((-Q(b)*GRID)//1), GRID)
        check(self.l <= self.h, "ordered endpoints")
    def __neg__(self):
        return I(-self.h, -self.l)
    def __add__(self, x):
        x = box(x)
        return I(self.l+x.l, self.h+x.h)
    __radd__ = __add__
    def __sub__(self, x):
        return self + (-box(x))
    def __rsub__(self, x):
        return -self + x
    def __mul__(self, x):
        x = box(x)
        p = [i*j for i in (self.l,self.h) for j in (x.l,x.h)]
        return I(min(p), max(p))
    __rmul__ = __mul__
    def __truediv__(self, x):
        x = box(x)
        check(x.l*x.h > 0, "nonzero interval")
        return self*I(1/x.h,1/x.l)
    def mag(self):
        return max(abs(self.l), abs(self.h))
    def inside(self, l, h):
        return l <= self.l and self.h <= h

def box(x):
    return x if isinstance(x,I) else I(x)

@lru_cache(maxsize=512)
def trig(x, sin):
    # Taylor at zero through degree 48, remainder <= |x|^49/49!.
    x = box(x)
    check(x.mag() <= 4, "trig range")
    p = I(0)
    for j in range(48,-1,-1):
        a = Q((-1)**(j//2),factorial(j)) if j%2 == int(sin) else 0
        p = p*x + a
    r = x.mag()**49/factorial(49)
    return p + I(-r,r)

def sn(x): return trig(x, True)
def cs(x): return trig(x, False)

a,b,d,h,l = map(Q, ("1.076873986311804","3.464101615137754",
                      "2.028757838110434","2.449489742783178",
                      "2.455643862879440"))
A,H,L = map(Q, ("2.109334978344740","1.114882363792268","1.578762516344612"))
delta, mass, outside = Q(1,80), Q("1.1"), Q("1e-11")
tol = Q("1e-13")
wB = 4*A/b**2
wD = 2*H/h
one = (Q(1), Q("5.75"), Q("4.47"))
two = (Q("0.5"), Q("2.38"), Q("1.69"))

def stencil(angle=d):
    t = delta**2
    s = Q("0.9999")
    check(s*s <= 1-t, "axial cosine")
    fs = [(A,a,cs(a),sn(a),1,Q("0.61")),
          (H,angle,sn(angle),-cs(angle),Q("0.5"),Q("0.88")),
          (L,l,sn(l),-cs(l),Q("1.5"),Q("1.75"))]
    for scale,x,f,g,deriv,rem in fs:
        check((scale*f-1).mag() < tol, "filter normalization")
        check((scale*x*g/2-deriv).mag() < tol, "axial slope")
        check(scale*(x*x/s**2+x/s**3)/8 < rem, "axial second derivative")
    check(abs(b*b/12-1)<tol and abs(h*h/6-1)<tol, "transverse slope")
    check(b**4/360 < Q(".41") and h**4/120 < Q(".31")
          and Q(16,24) < Q(".67"), "transverse remainder")
    # f=1+ct+e_f, g=1-jw+e_g. 0<=w<=t. |g|<=1.
    def product(c,j,cf,cg):
        return c*j+cf+(1+c*t)*cg
    for c,cf,cg in [(1,Q(".61"),Q(".41")), (Q(".5"),Q(".88"),Q(".31"))]:
        check(product(c,1,cf,cg)+1/(1-t)<4, "magnetic Taylor constant")
    # sqrt(1-t)/(1-2Z) remainder via multiplication by (1-2Z)
    xrem = (1/(8*s**3)+3)/(1-2*t)
    check(product(Q("1.5"),2,Q("1.75"),Q(".67"))+xrem+
          Q(1,6)+2/(1-2*t)<16, "electric Taylor constant")
    lb = 1+2*wB+wD
    le = L+1
    check(root(Q(3))*lb < one[1] and root(Q(3))*le < one[2], "raw L1")
    check(Q(3,2)*(1+Q(3,4)*wB**2+wD**2/4) < two[1]
          and Q(3,2)*(L**2/4+Q(1,2)) < two[2], "raw squared L2")
    geomB = mass*6*t*(4*t**2+4*tol) + (1+lb)*outside
    geomE = mass*(16*t**2+4*tol) + (1+le)*outside
    return geomB,geomE

# Each row gives group, number of real settings, final area multiplier,
# sqrt(number of shots per real setting), effective complex transfer error.
groups = [
    ("Vs",4,10**8,1800,Q("4e-12")),
    ("Bs",44,2*10**6,2000,Q("1.5e-10")),
    ("Es",24,16,1000,Q("3e-5")),
    ("Vc",4,1000,600,Q("1e-6")),
    ("Bc",44,10,800,Q("5e-5")),
    ("Ec",24,16,600,Q("5e-5"))]
P, M = Q("3e-8"),Q(".006")
bias = Q("2e-5")
def pilot_levels(area):
    k = 0
    while 2**k < 4*area:
        k += 1
    return k

def check_coverage(g):
    nreal = sum(n*(1+pilot_levels(x)) for _,n,x,_,_ in g)
    check(nreal <= 4320 and min(q for _,_,_,q,_ in g)>=600, "shot domain")
    check(root(Q(2))*(Q(".024")+Q(".001"))/Q(".9")<Q(".04"),"pilot radius")
    check(sn(Q(".375")).l>Q(".36") and cs(1).l>0, "pilot induction")
    check(sn(Q(".75")).h+root(Q(2))*(Q(6,600)+bias)/Q(".9")<Q(".699"),
          "final radius")
    den=1-Q(".699")**2
    check(1/root(den,False)<Q("1.4") and Q(".699")/(den**2*root(den,False))<4,
          "inverse derivatives")
    check(root(Q(2))*Q("1.4")/Q(".9") < Q("2.2")
          and 4/Q(".9")**2 < 5, "raw remainder")
    check(root(Q(2))*Q("3.3")*Q("1.4")/Q(".9") < Q("7.26"),"row coefficient")
    def exp_low(x):
        return sum(x**j/factorial(j) for j in range(60))
    fail = 2*nreal/exp_low(Q(18)) + 8/exp_low(Q("3.3")**2/2)
    check(fail < Q(".035"), "joint tail")
    check(2*nreal/exp_low(Q(18)) < Q(".0001"), "individual settings tail")
    return fail

def budget(g=groups, tail=outside, bcap=Q("3e-7"), verbose=False):
    geomB,geomE = stencil()
    geomB += (tail-outside)*(2+2*wB+wD)
    geomE += (tail-outside)*(2+L)
    fail = check_coverage(g)
    shots=0
    time_area=0
    errors=[]
    if verbose:
        print("cone+tail B,E errors <=",dec(geomB,15),dec(geomE,12))
        print("joint probability of accepting a wrong bound <=",dec(fail))
    for j in (0,3):
        v=0
        det=M*geomB+P*geomE
        for i,mult in enumerate((1,M,P)):
            name,n,x,q,transfer = g[j+i]
            k=pilot_levels(x)
            shots += n*(q**2+62500*k)
            time_area += n*x*(q**2+62500*(1-Q(1,2**k)))
            v += mult**2*two[i]/(x*q)**2
            det += mult*one[i]*(transfer+(Q("2.2")*bias+5*(Q(6,q)+bias)**2)/x)
        stat=Q("7.26")*root(v)
        errors.append(stat+det)
        if verbose:
            print(g[j][0][1],"row linear, remainder+systematics, total <=",
                  *(dec(val,16) for val in (stat,det,stat+det)))
    rs,rc = errors
    e0,e1,b1 = Q(".98"),Q(".01"),Q(".95")
    check(e0>bcap*e1/b1, "determinant")
    dp=(rs+bcap*rc/b1)/(e0-bcap*e1/b1)
    dm=(rc+e1*dp)/b1
    check(Q("2.8e-8")+dp<P and Q(".005")+dm<M,"scale closure")
    lower=Q("2.4e-8")-dp
    check(lower>0 and dp/lower<Q(".0035"), "fractional target")
    if verbose:
        print("|p error|, |m error| <=",dec(dp,16),dec(dm,12))
        print("fractional error vs true |p| <=",dec(dp/lower,10))
        ref=(1+dp/lower)*(1+Q(".0008"))-1
        check(ref<Q(".0035"),"additional reference")
        print("with hypothetical 0.0008 reference bound <=",dec(ref,10))
        print("binary shots including pilots =",shots)
        print("total interrogation area <=",dec(time_area,1))
        print("interrogation seconds at Omega*=30000000 rad/s <=",dec(time_area/30000000,2))
    return dp,dm

def separation():
    # Uniform lower bound for 0<T<=delta^2 (T=sine-aperture squared).
    # Check the coefficients in the four-direction determinant and its
    # perturbation bound, and evaluate the four targets at the endpoint.
    T = delta**2
    low = Q(".9999")
    check(low**2<=1-T and low*root(Q(1,8),False)>Q(1,3),"D leverage")
    # Target entries <= 1.01. Diagonal product difference >= .06 T^2.
    check(1/(1-T)<Q("1.01") and low**2/16>Q(".06"), "minor size")
    check(4*Q("1.01")/100 + 2*T*T/10000 < Q(".06"),"minor perturbation")
    def target(t,w):
        return I(root(1-t,False), root(1-t))/(1-t+w)
    f,g = [[target(t,w) for w in (T/8,T/4)] for t in (T/2,T)]
    check((f[1]*g[0]-f[0]*g[1]).l>Q(".06")*T*T, "minor sign")
    print("separable D worst error lower bound at 1/80 >=",dec(T**3/300,19,False))

# Gaussian rational intervals. Rebuild the synthetic measurements from
# individual transverse modes and rephase each of the two raw lines.
class C:
    def __init__(self,r=0,i=0):
        self.r,self.i=box(r),box(i)
    def __add__(self,z):
        z=cpx(z)
        return C(self.r+z.r,self.i+z.i)
    __radd__=__add__
    def __neg__(self):
        return C(-self.r,-self.i)
    def __sub__(self,z):
        return self+(-cpx(z))
    def __mul__(self,z):
        z=cpx(z)
        return C(self.r*z.r-self.i*z.i,self.r*z.i+self.i*z.r)
    __rmul__=__mul__
    def __truediv__(self,z):
        z=cpx(z)
        den=z.r*z.r+z.i*z.i
        w=self*C(z.r,-z.i)
        return C(w.r/den,w.i/den)
    def mag(self):
        return root(self.r.mag()**2 + self.i.mag()**2)
    def low(self):
        def near(x):
            return max(0,x.l,-x.h)
        return root(near(self.r)**2 + near(self.i)**2,False)

def cpx(z): return z if isinstance(z,C) else C(z)
J=C(0,1)
rt3=C(I(root(Q(3),False),root(Q(3))))
signs=(-1,1)
u,v=Q(25599,25601),Q(320,25601)
lam,p0,m0=Q(1,1250),Q("2.5e-8"),Q(".004")

def modes():
    main,hidden=[],[]
    for s in signs:
        for t in signs:
            n=(s*u,s*t*v,0)
            main.append((n,(0,0,1),C(Q(1,4))))
            hidden.append((n,(-s*t*v,s*u,0),J*(lam/4)))
            hidden.append(((s*u,0,s*t*v),(0,-s,0),J*(lam*(1-2*v*v)/(4*u))))
    return main,hidden

def check_axis(hidden):
    check(u**2+v**2==1 and v<delta and 1+lam*(1+(1-2*v*v)/u)<mass, "cone witness")
    for s in signs:
        # All modes in this group have exactly the same axial phase.
        g=[[Q(0) for _ in range(3)] for _ in range(3)]
        for n,e,w in hidden:
            if n[0]!=s*u:
                continue
            check(sum(x*x for x in n)==sum(y*y for y in e)==1 and
                  sum(x*y for x,y in zip(n,e))==0,"transverse witness")
            # Exact symbolic weights (do not use rounded interval endpoints).
            wt=lam/4 if n[2]==0 else lam*(1-2*v*v)/(4*u)
            check((w-J*wt).mag()<Q("1e-40"), "mode weight")
            for i in range(3):
                for j in range(3):
                    g[i][j] += wt*n[i]*e[j]
        check(all(g[i][j]+g[j][i]==0 for i in range(3) for j in range(3)),
              "axis invisibility")
        check(g[0][1]-g[1][0]==lam*v*v, "hidden curl")

def field(waves, x, y):
    # symmetric gradient coordinates D,S,X,Y, Gzz, Ez, and cBz
    out=[C() for _ in range(7)]
    for (r,t,z),(f,g,k),w in waves:
        theta=r*x+t*y
        phase=w*C(cs(theta),sn(theta))
        for j,fac in enumerate((r*f-t*g,r*g+t*f,r*k+z*f,t*k+z*g,z*k,k,r*g-t*f)):
            out[j]=out[j]+phase*fac
    return out

def sample(waves,reverse=False,swap=False):
    raw=[[],[],[]]
    def xy(x,y):
        D,S=field(waves,x,y)[:2]
        rp,rm=(D+J*S)/rt3,(D-J*S)/rt3
        raw[1].extend((rp,rm))
        if swap:
            rp,rm=rm,rp
        return (rp+rm)*rt3/2,(rp-rm)*rt3/(J*2)
    def electric(x,y,j):
        # D' of a 45 degree frame is X or Y. For X take y'= (x-z)/sqrt(2),
        # for Y take y'= (y-z)/sqrt(2).
        fields=field(waves,x,y)
        D=fields[j]
        # Gxx+Gyy+Gzz=0. S'=Gii-Gzz, i=x or y.
        S=(fields[0]*(1 if j==2 else -1)-fields[4]*3)/2
        rp,rm=(D+J*S)/rt3,(D-J*S)/rt3
        raw[2].extend((rp,rm))
        return (rp+rm)*rt3/2
    _,_,_,_,zz,e0,b0=field(waves,0,0)
    V=J*e0*p0+b0*m0
    raw[0]=[V+J*zz,V-J*zz]
    B=xy(0,0)[1]
    E=C()
    for s in signs:
        B=B-xy(s*a,0)[1]*(wB/2)
        E=E-J*electric(0,s,3)*(Q(s,2))
        for t in signs:
            B=B+xy(s*a,t*b)[1]*(wB/4)
            B=B+xy(s*d,t*h)[0]*(wD*s*t/4)*(-1 if reverse else 1)
            E=E-J*electric(s*l,2*t,2)*(L*s/4)
    check([len(z) for z in raw]==[2,22,12],"pair inventory")
    return ((raw[0][0]+raw[0][1])/2,B,E), raw, b0,e0

def witness(reverse=False,swap=False,drop=False,report=False):
    main,hidden=modes()
    check_axis(hidden)
    science=main+hidden
    cal=[((1,0,0),(0,1,0),C(1))]
    S,raw_s,Bs,Es=sample(science,reverse,swap)
    F,raw_c,Bc,Ec=sample(cal)
    vs,bs,es=S
    vc,bc,ec=F
    check((Bs-J*(2*lam*v*v)).mag()<Q("1e-40") and
          (Es-1).mag() < Q("1e-40"),"center")
    false=m0*2*lam*v*v/p0
    check(Q(".039")<false<Q(".04"),"uncorrected bias")
    gb,ge=stencil()
    check((bs-Bs).mag()<gb and (bc-Bc).mag()<gb,"magnetic reconstruction")
    check((es-Es).mag()<ge and (ec-Ec).mag()<ge,"electric reconstruction")
    if drop:
        bs=C()
    ph=(vs*bc-vc*bs)/(J*(es*bc-ec*bs))
    mh=(es*vc-ec*vs)/(es*bc-ec*bs)
    check((ph-p0).mag()/p0<Q(".000001") and (mh-m0).mag()<Q("1e-9"),"pilot inversion")
    # Nonvacuity. Include ALL counts in the individual six-unit Hoeffding
    # bands, which also contain nearest integer means. Use fixed offsets
    # by componentwise quantization of the synthetic effective couplings.
    row=[]
    for (_,n,x,q,_),data in zip(groups,raw_s+raw_c):
        check(n==len(data)*2,"count inventory")
        for raw in data:
            def off(t):
                return -Q((t.l*2*x+Q(1,2))//1,2*x)
            check((raw+C(off(raw.r),off(raw.i))).mag()*x<Q(".36"),"offset grid")
        er=root(Q(2))*Q(6,q)/Q(".9")
        check(er+Q(".36")<Q(".699") and
              root(Q(2))*Q(6,250)/Q(".9")+Q(".18")<Q(".32"),"count bands")
        row.append(Q("1.4")*er*one[len(row)%3]/x)
    v1,b1,e1,v2,b2,e2=row
    check(bs.mag()+b1<Q("3e-7") and bc.low()-b2>Q(".95") and
          es.low()-e1>Q(".98") and ec.mag()+e2<Q(".01"), "field gates over bands")
    zs=v1+b1*mh.mag()+e1*ph.mag()
    zc=v2+b2*mh.mag()+e2*ph.mag()
    dp=(zs+Q("3e-7")*zc/Q(".95"))/(Q(".98")-Q("3e-7")*Q(".01")/Q(".95"))
    dm=(zc+Q(".01")*dp)/Q(".95")
    check(ph.low()-dp>Q("2.4e-8") and ph.mag()+dp<Q("2.8e-8") and
          mh.mag()+dm<Q(".005"), "fitted gates over bands")
    if report:
        print("synthetic axis-invisible fractional bias >=",dec(false,10,False))
        print("synthetic |B filter error| <=",dec((bs-Bs).mag(),18))
        print("synthetic |E filter error| <=",dec((es-Es).mag(),14))
        print("synthetic noiseless corrected fractional error <=",dec((ph-p0).mag()/p0,14))
        print("synthetic acceptance probability > 0.9999 at fixed offsets, zero biases")

def changed(index, slot, val):
    g=[list(row) for row in groups]
    g[index][slot]=val
    return g

def main():
    print("PC-008173 | partial result | no experimental data")
    separation()
    witness(report=True)
    budget(verbose=True)
    tests=[
        ("mistuned axial baseline",lambda:stencil(d+Q(".01")),"filter normalization"),
        ("reversed D correction",lambda:witness(reverse=True),"magnetic reconstruction"),
        ("swapped science helicities",lambda:witness(swap=True),"magnetic reconstruction"),
        ("drop M1 subtraction",lambda:witness(drop=True),"pilot inversion"),
        ("larger stray spectrum",lambda:budget(tail=Q("2e-9")),"fractional target"),
        ("smaller science sample",lambda:budget(changed(0,3,700)),"fractional target"),
        ("poorer E2 transfer",lambda:budget(changed(1,4,Q("1e-9"))),"fractional target"),
        ("relax magnetic null",lambda:budget(bcap=Q("4e-6")),"fractional target"),
        ("insufficient inverse margin",lambda:budget(changed(3,3,500)),"shot domain")]
    for name,fn,expected in tests:
        try:
            fn()
        except ValueError as exc:
            check(str(exc)==expected, name+" failed for unexpected reason: "+str(exc))
            print("REJECT",name,"|",str(exc))
        else:
            raise ValueError("surviving mutation: "+name)
    print("PASS | conditional mathematics only |",len(tests),"negative controls")

if __name__=="__main__":
    main()
