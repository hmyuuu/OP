#!/usr/bin/env python3
"""Independent PC-1039 audit. Python 3.11+, standard library only, no network.
Optional --pinned-dir reads the specified source tree as data, never executes it.
No file arguments are required for the analytic counterchecks, dual bounds,
or negative controls. --mutate NAME intentionally fails a selected check.
"""
import argparse
import hashlib
import json
import math
import re
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from pathlib import Path
from math import comb, factorial, isqrt

getcontext().prec = 72
PI0 = F("3.14159265358979323846264338327950288419716939937510")
PI1 = PI0 + F(1, 10**50)
A = F(4, 3)
Q = F(15, 23)
P = F(45, 53)
T = F(289, 42)
weights = ((4300,0,0,963,0,0,253,299,0,0,973),(231,1000,0,0,0,322))
mutations = ('weight','kernel','domain','corner','even','threshold','norm','kappa')
def require(cond, reason):
    if not cond:
        raise ValueError(reason)

def decimal(x):
    return D(x.numerator)/D(x.denominator) if isinstance(x,F) else D(x)

def sqrtlo(x, scale=10**34):
    return F(isqrt(x.numerator*scale**2//x.denominator), scale)

def sqrthi(x):
    return sqrtlo(x)+F(1,10**34)

def chi(x):
    return x+math.sqrt(x*x-1)

def triangle(d,t,a,b):
    return (t-a-b)**2-4*a*b*(1+F(t)/d)

def check_pi():
    # Machin formula and alternating partial sums
    def atan(n):
        lo=sum(F((-1)**k,(2*k+1)*n**(2*k+1)) for k in range(40))
        return lo,lo+F(1,81*n**81)
    a,b=atan(5)
    c,d=atan(239)
    require(PI0<16*a-4*d<16*b-4*c<PI1, "pi endpoints")

def bases(s):
    def interval(a,b):
        return a+sqrtlo(a*a-1),b+sqrthi(b*b-1)
    tel=F(4*s,s-16)
    z=1+2*tel/(s-4)
    v=1+F(32,s-4)
    zl,zh=interval(z,z)
    vl,vh=interval(v,v)
    a,b=vl/zh,vh/zl
    return [(a,b),interval(2*a-1,2*b-1),interval(a,b),interval(2*a*a-1,2*b*b-1)]

def geometry():
    # At s=12, t=64 the smaller b root at a=400 is >4.
    # At t=12 in the crossed case this directly contradicts the purported cap.
    a,b,d,t=400,5,8,64
    mid=t+a+2*t*a//d
    K=triangle(d,t,a,b)
    require(K>0 and b<mid and a>t, "spurious branch test")
    print(f"D witness (12,64;400,5): K={K}, root midpoint={mid}, b below both roots, a>64")
    print("D as written accepts it, theta_a + theta_b <= theta_t rejects it.")
    require(triangle(T-4,64,F(11,2),F(11,2))==0 and
            triangle(T-4-F(1,1000),64,F(11,2),F(11,2))<0, "sharp corner")
    require(F(16*64,60)==F(256,15) and F(4*52**2,12**2)==F(676,9), "strip")
    mid=F(64+4)+F(2*64*4,12)
    sm=mid-sqrtlo(mid**2-(64-4)**2)
    require(sm<F("17.676823")<F(64,3),"physical cap")
    print(f"physical s_m(16,64) <= {float(sm):.12f}  t_min={T}  s_max(16)=676/9")
    for s in [48,64]:
        tel=F(4*s,s-16)
        r=chi(1+32/(s-4))/chi(1+float(2*tel/(s-4)))
        print(f"s={s} tel={tel} R={r:.10f} B_all={chi(2*r-1):.10f} B_even={chi(r):.10f} B_even^2={chi(r)**2:.10f}")
    reff=chi(1+16/30)/chi(1+float(T)/30)
    print(f"effective squared Chebyshev factor at 289/42 = {chi(reff)**2:.10f}")
    # Q2=((3z^2-1)/2) log((1+u)/(1-u)) - 3z/2. Coeff of u^n, n>=3 odd.
    def c(n):
        return F(3,4*(n+2))+F(1,2*n)+F(3,4*(n-2))
    require((c(3),c(5))==(F(16,15),F(16,35)), "Q2 expansion")
    print("Q2((u+1/u)/2) = (16/15)u^3 + (16/35)u^5 + ...  (infinite series)")
    ceiling=2*math.sqrt(1.5*5.5)+8*math.asinh(math.sqrt(1.5)/2)
    print(f"threshold ceiling={ceiling:.10f}  fraction={8.450578/ceiling:.8%}")
    print("using rounded D2 alone:",5*(D("2.66")-D("0.969885")))

def kernel(v,s,t,sign=1):
    u=4-s-t
    a=1/(v-s)+1/(v-u)-1/(v-A)-1/(v-2*A+t)
    b=1/(v-t)+1/(v-2*A+t)-2/(v-A)
    require(a==sign*(2*v+t-4)*(s-A)*(s+t-2*A)/((v-s)*(v-u)*(v-A)*(v-2*A+t)) and
            b==2*(t-A)**2/((v-t)*(v-2*A+t)*(v-A)) and
            a+b==sum((x-A)**2/(v-x) for x in [s,u,t])/(v-A)**2, "Roy kernel identity")

def moments(w,h):
    # Beta moments of the positive weight in u. The returned list includes ds.
    n=len(w)-1
    require(min(w)>=0 and sum(w)>0,"negative or null Bernstein weight")
    m=[sum(F(comb(n,k)*b*factorial(k+1+j)*factorial(n+1-k),factorial(n+3+j))
           for k,b in enumerate(w)) for j in range(h+1)]
    return [v/(2*m[0]) for v in m]

def legendre_checks():
    for v in map(F,['4.01','5','11','12','4000']):
        for s in map(F,['4.1','6','9','11.5']):
            for z in (F(0),F(2,3),F(1)):
                kernel(v,s,(s-4)*(z-1)/2)
    for j in range(2,151,2):
        require(sum(F(comb(j,k)*comb(j+k,k), (k+1)*(-2)**k) for k in range(j+1))==0, "PV residue")
    for v in range(200,4001):
        for j in range(2,28,2):
            require((j*(j+1)<=0.16*(v-4))==(25*j*(j+1)<=4*(v-4)), "spin cut")
    print("60 exact Roy checks, zero PV residues through J=150, floating spin cut checked on integer grid")

def large_v(i,w):
    m=moments(w,14)
    c0=4*A*A*m[0]+32*A*m[1]+64*m[2]
    # integrate c_1 times |t|^k with |t|=4u(1-z)
    def ck(k):
        return 2*4**k*((2*A*A*m[k]+24*A*m[k+1]+64*m[k+2])/(k+1)
                       -(8*A*m[k+1]+32*m[k+2])/(k+2))
    c1=ck(0)
    c2=2*(A*A*m[0]+4*A*m[1]+F(16,3)*m[2])
    require((c0,c1,c2)==[(F(293270912,16890615),F(377834528,16890615),F(11368336,2412945)),
                           (F(5426624,299655),F(6989936,299655),F(162816,33295))][i],"moment mismatch")
    v=F(4000)
    l1=(v-A)**2/((v+8)*(v-2*A))
    l2=(v-A)**2/((v+4)*(v-2*A))
    h1=v*(v-2)/((v-12)*(v-2*A-4))
    a=F(9,25)*l1*c1+l2*c2
    b=l2*c2*sum(F(64,25)**k/factorial(k)**2 for k in range(9))-h1*c1
    require(a/PI1>F(["4.056424","4.222711"][i]) and b>F(["4.587287","4.652220"][i]),"large-v constants")
    # Alternate middle-range proof. c_k >= 1 - (k^3-k)/(3M).
    # The negative correction for the K1 factor uses |P| <= 1.
    pos=[ck(k)/factorial(k)**2 for k in range(12)]
    ii=[c2*A**k/factorial(k)**2 for k in range(9)]
    lb=10**6
    for j in range(16,256):
        x=F(j,100)
        y=x+F(1,100)
        def low(k):
            return max(0,1-F(k**3-k,3*3996)/x)
        term=sum(z*(low(k)*x**k if k%2==0 else -y**k) for k,z in enumerate(pos))
        term+=l2*sum(z*low(k)*x**k for k,z in enumerate(ii))
        lb=min(lb,term-max(h1-1,1-l1)*c1)
    require(lb>0,"middle large-v positivity")
    print(f"W{i+1}: moments={c0},{c1},{c2}  C1/C2={float(c1/c2):.9f}")
    print(f"    1a={float(a):.10f}, linear={float(a/PI1):.10f}, 1b={float(b):.10f}, independent 1c >= {math.floor(lb*10**6)/1e6:.6f}")

def power(w):
    n=len(w)-1
    a=[F(0)]*(n+3)
    for k,b in enumerate(w):
        for j in range(n+2-k):
            a[k+1+j]+=(-1)**j*b*comb(n,k)*comb(n+1-k,j)
    norm=16*sum(z/(i+1) for i,z in enumerate(a))
    return [z/norm for z in a]

def pvpoly(a):
    return [sum(a[k]/(k-j) for k in range(j+1,len(a))) for j in range(len(a)-1)]

def derivative(a):
    return [j*z for j,z in enumerate(a) if j]

def evalpoly(a,x):
    y=0
    for c in reversed(a):
        y=y*x+c
    return y

def bern_bound(a):
    n=len(a)-1
    return max(abs(sum(a[i]*F(comb(k,i),comb(n,i)) for i in range(k+1))) for k in range(n+1))

def dual(i,w,n=4096):
    # Independent enclosures using first-order Taylor bounds with global
    # Bernstein second-derivative bounds. Decimal ln and sqrt round to nearest.
    # 72 significant digits, absolute padding 1e-32 before each cell sum.
    a=power(w)
    b=pvpoly(a)
    g=[F(0)]+[z/k for k,z in enumerate(a) if k]
    p=pvpoly(g)
    A0=decimal(A)
    pi=decimal(PI0)
    def box(c):
        vals=list(map(decimal,c))
        der=list(map(decimal,derivative(c)))
        half=decimal(bern_bound(derivative(derivative(c))))/2
        def at(x,h):
            f=evalpoly(vals,x)
            r=(abs(evalpoly(der,x))+half*h)*h
            return f-r,f+r
        return at
    wa,ba=box(a),box(b)
    g1=decimal(sum(g))
    g,p=[list(map(decimal,x)) for x in (g,p)]
    lo=hi=D(0)
    # r=sqrt(u), the jump cell is enclosed on both sides.
    prev=D(0)
    for j in range(n):
        r=D(j+1)/n
        l,h=prev*prev,r*r
        x=(l+h)/2
        rad=(h-l)/2
        v=4+8*x
        y=-v/8
        sm=(g1-evalpoly(g,y))*(1-1/y).ln()-evalpoly(p,y)
        # |d sm/dv| <= 1/(2v^2) from normalization.
        err=4*rad/(4+8*l)**2
        wl,wh=wa(x,rad)
        wl=max(wl,0)
        pl,ph=ba(x,rad)
        if j in (0,n-1):
            t=h if not j else 1-l
            bound=decimal(bern_bound(derivative(a)))*t*(-t.ln()-(1-t).ln())
            loglo,loghi=-bound,bound
        else:
            ll=(l/(1-l)).ln()
            lh=(h/(1-h)).ln()
            loglo,loghi=min(wl*ll,wh*ll),max(wl*lh,wh*lh)
        bl=(2*(sm-err)-D("1.5")/(4+8*l-A0)+loglo-ph)/pi
        bh=(2*(sm+err)-D("1.5")/(4+8*h-A0)+loghi-pl)/pi
        if i:
            if l<=D("0.1875"): bh+=D("0.2")
            if h<=D("0.1875"): bl+=D("0.2")
        # hypot(w,b)-b is increasing in w >= 0 and decreasing in b.
        lo+=8*(2+4*l).sqrt()*((wl*wl+bh*bh).sqrt()-bh)-D("1e-32")
        hi+=8*(2+4*h).sqrt()*((wh*wh+bl*bl).sqrt()-bl)+D("1e-32")
        prev=r
    lo,hi=lo/n,hi/n
    print(f"D{i+1} independent bounds ({n} cells): {lo:.12f} .. {hi:.12f} [display rounded]")
    require(hi<D(["2.747521","0.969885"][i]),"dual objective too large")
    return hi

def power_kernel(alpha,N):
    # H(p)=p^3 sum_{n=2,4,...} c_n p^(n-2) from Neumann's integral for Q.
    # Integrate x^n P_j using Rodrigues and integration by parts.
    out=[F(0)]*(N-1)
    for n in range(2,N+1,2):
        b=F(1,n+1)
        for k,ak in enumerate(alpha,1):
            j=2*k
            if j>n: break
            b*=F(n-j+2,n+j+1)
            out[n-2]+=b*ak
    return out

def integer_bern(coeff,q,scale):
    # Convert power series on [0,q] to Bernstein form with fixed-point error
    # <= 2^degree/scale. Round down before Pascal accumulation.
    n=len(coeff)-1
    row=[math.floor(scale*c*q**i/comb(n,i)) for i,c in enumerate(coeff)]
    out=[]
    while row:
        out.append(row[0])
        row=[x+y for x,y in zip(row,row[1:])]
    return out

def split(row,r=F(1,2)):
    left,right=[],[]
    a,b=r.numerator,r.denominator
    while row:
        left.append(row[0])
        right.append(row[-1])
        row=[((b-a)*x+a*y)//b for x,y in zip(row,row[1:])]
    return left,right[::-1]

def convolution(x,y):
    z=[0]*(len(x)+len(y)-1)
    for i,a in enumerate(x):
        if a:
            for j,b in enumerate(y):
                if b: z[i+j]+=a*b
    return z

S=10**144
def tail_norms(alpha,c):
    # Uniform error on t>=16 after truncation at n=160. |moment| <= 1.
    N=160
    c=c[:N-1]
    err=27000*sum(map(abs,alpha))*Q**N/(1-Q)
    require(err<F(1,10**14),"tail bound")
    row=integer_bern(convolution(c,[27000,-81000,81000,-27000]),Q,S)
    stack=[(row,0)]
    best=0
    tol=S//10**9
    while stack:
        a,level=stack.pop()
        best=max(best,abs(a[0]),abs(a[-1]))
        if max(max(a),-min(a))>best+tol:
            require(level<40,"subdivision limit")
            stack.extend((sub,level+1) for sub in split(a))
    error=err+F(2**len(row)+40*len(row),S)
    inf=(F(best,S)-error,F(best+tol,S)+error)
    # dt*t^2 H^2 = 30^3 p^2 (1-p)^2 P(p)^2 dp.
    # Integrate a squared integer polynomial rather than sampling a norm.
    r=[math.floor(v*S*Q**i) for i,v in enumerate(c)]
    f=convolution(r,[23,-15])
    ss=27000*Q**3*sum(F(z,j+3) for j,z in enumerate(convolution(f,f)))/(23*S)**2
    delta=(err+F(27000*N,S))*sqrthi(F(1,3*16**3))
    l2=(sqrtlo(ss)-delta,sqrthi(ss)+delta)
    return inf,l2

def elastic(alpha,c,n=1024):
    # A monotone polynomial minorant for H. Each omitted moment is bounded
    # by 1, use one uniform tail allowance over the full elastic strip.
    row=integer_bern([0]*3+c,P,S)
    rhs=split(row,Q/P)[1]
    fuzz=2**len(row)+len(row)
    require(all(y-x>fuzz for x,y in zip(rhs,rhs[1:])), "H truncation not increasing")
    err=sum(map(abs,alpha))*P**(len(c)+4)/(1-P)
    minimum=F(rhs[0],S)-err
    require(minimum>0,"H not positive")
    # Outward Darboux sums in t with Horner evaluation at rational p^2.
    fc=[math.floor(x*S) for x in c[::2]]
    def term(t):
        z=30/(30+t)
        a,b=z.numerator**2,z.denominator**2
        v=0
        for h in reversed(fc):
            v=v*a//b+h
        # floors from coefficients and Horner evaluation <= 2*len(fc).
        w=t*(3*t-16)
        return (F(v,S)*z**3-err)/sqrthi(w), (F(v+2*len(fc),S)*z**3+err)/sqrtlo(w)
    l,u=0,0
    step=(16-T)/n
    for j in range(n+1):
        x,y=term(T+j*step)
        if j: l+=math.floor(x*S)
        if j<n: u+=math.ceil(y*S)
    return minimum, F(l,S)*step, F(u,S)*step

def summarize(alpha,verbose=True):
    c=power_kernel(alpha,352)
    ninf,n2=tail_norms(alpha,c)
    h,raw,rawhi=elastic(alpha,c)
    if verbose:
        print(f"K={len(alpha)} H>={math.floor(h*10**13)/1e13:.13f} Ninf~{float(ninf[0]):.10f} N2~{float(n2[0]):.10f} "
              f"raw in ({math.floor(raw*10**9)/1e9:.9f}, {math.ceil(rawhi*10**9)/1e9:.9f})")
    return ninf,n2,h,raw,rawhi

def gauss(n):
    def poly(x):
        p,q=1.,x
        for k in range(2,n+1):
            p,q=q,((2*k-1)*x*q-(k-1)*p)/k
        return q, n*(p-x*q)/(1-x*x)
    for i in range(n):
        x=math.cos(math.pi*(i+.75)/(n+.5))
        for j in range(7):
            p,d=poly(x)
            x-=p/d
        yield (1+x)*.5,1/((1-x*x)*poly(x)[1]**2)

def dual_sample(i,w,n=144):
    # Independent numerical quadrature. Remove the Cauchy singularity by
    # subtracting the value of the polynomial at the moving pole.
    nodes=list(gauss(n))
    coeff=list(map(float,power(w)))
    data=[(x,h,evalpoly(coeff,x)) for x,h in nodes]
    edges=[0,math.sqrt(3/16),1] if i else [0,1]
    total=0
    for left,right in zip(edges,edges[1:]):
        for y,h in nodes:
            r=left+(right-left)*y
            x=r*r
            v=4+8*x
            wv=evalpoly(coeff,x)
            integ=math.fsum(dx*((wu-wv)/(x-u)+2*wu/u*math.log1p(8*u/v)) for u,dx,wu in data)
            b=(integ+wv*math.log(x/(1-x))-1.5/(v-4/3))/math.pi
            if i and left==0: b+=.2
            total+=8*math.sqrt(2+4*x)*(math.hypot(wv,b)-b)*h*(right-left)
    return total

def probe(n):
    # Floating-point independent diagnostic only. The z integral of the
    # pole term is (1+x) P'_j(x)/(j(j+1)d x) with x=1-8u/d.
    ga=list(gauss(n))
    def leg(x,limit):
        p,q=1.,x
        a,b=0.,1.
        for k in range(2,limit+1):
            p,q,a,b=q,((2*k-1)*x*q-(k-1)*p)/k,b,((2*k-1)*(q+x*b)-(k-1)*a)/k
            if k%2==0: yield k,q,b
    def weight(c,u):
        k=len(c)-1
        return sum(comb(k,j)*x*u**(j+1)*(1-u)**(k+1-j) for j,x in enumerate(c))
    masses=[[w*weight(c,u) for u,w in ga] for c in weights]
    vals=[]
    for v in [4.05,4.5,5.2,6,7,8,10,11.99,12,12.5,15,24,60,200,800,4000]:
        d=v-4
        limit=36 if v<12 else min(150,2*(int(1.2*math.sqrt(d))+6))
        ref=list(leg(1+8/(3*d),limit))
        rows=[]
        for u,_ in ga:
            x=1-8*u/d
            vals0=[(1+x)*der/(j*(j+1)*d*x*ref[j//2-1][1]) for j,_,der in leg(x,limit)]
            for z,w in ga:
                t=4*u*(z-1)
                c=1/(v+8*u+t)-1/(v-4/3)
                b=1/(v-t)-2/(v-4/3)
                for k,(j,p,_) in enumerate(leg(1+2*t/d,limit)):
                    ratio=p/ref[k][1]
                    vals0[k]+=w*(c*ratio+b+(1-ratio)/(v-8/3+t))
            rows.append(vals0)
        for wm in masses:
            for k in range(limit//2):
                vals.append(math.fsum(a*r[k] for a,r in zip(wm,rows))/(2*sum(wm)))
    return vals

def screening(alpha,result,row,d2):
    ninf,n2,h,raw,rawhi=result
    coeff=120*PI1**2*sum(a for a in alpha if a>0)/sqrtlo(F(15,16))
    def val(key):
        return F(row[key])
    require(h>val('min_HK_el_lo'),"minimum H")
    require(val("max_abs_alpha_hi")>=max(map(abs,alpha)), "alpha maximum")
    for name,sub,nrm in [('inf','M3',ninf),('L2','L2',n2)]:
        low,high=nrm
        check_norm(low,high,val('N_'+name+'_lo'),val('N_'+name+'_hi'))
        mu=raw/high
        require(mu>=val('mu_'+sub+'_lo'),"mu lower bound")
        check_kappa(coeff,low,val("kappa_"+sub+"_hi"))
        require(mu*(5*(F("2.66")-d2))**2>=val(sub+"_lb_at_lam266_eps0"),"remainder at 2.66")
    mu=raw/ninf[1]
    require(mu*(5*(F("2.661336")-d2))**2>val("M_crit_for_2p661336_lo"),"strict critical threshold")
    for m in (1,10):
        require(d2+sqrthi(m/mu)/5 < val(f"lam_ub_at_M{m}_eps0"),"conditional lambda")
    return raw/ninf[1],rawhi/ninf[0]

def check_norm(a,b,l,h):
    require(0<l<=a<=b<=h, "norm interval excludes independent result")

def check_kappa(num,den,ub):
    require(num<=den*ub,"kappa upper bound fails")

def readnum(cell):
    x=cell.replace('*','').replace('$','').strip()
    x=re.sub(r'\\times\s*10\^\{([^}]+)\}',r'e\1',x)
    return [F(y.strip()) for y in x.strip("[]").split(",")]

def audit_pinned(path,d2):
    def contents(name):
        p=path/name
        require(p.resolve().is_relative_to(path.resolve()),'input symlink outside root')
        return p.read_bytes()
    source=contents("proof.md").decode()
    cfg=json.loads(contents("certificate.json"))
    out=json.JSONDecoder().raw_decode(contents('check_output.txt').decode())[0]
    candidate=json.loads(contents("candidate.json"))
    for s in (48,64):
        tab=out['theorem3']['aks_bases'][str(s)]
        for key,(low,high) in zip(('R','B_all','B_even','B_even_sq'),bases(s)):
            require(F(tab[key+'_lo'])<=low<=high<=F(tab[key+'_hi']),"Chebyshev factors")
    print("All 8 radical enclosures verified by integer square roots.")
    rows=[line.strip('|').split('|') for line in source.splitlines() if re.match(r'^\| [1-8] \| ',line)]
    require(len(rows)==len(cfg['theorem3']['kernels'])==len(out['theorem3']['kernels'])==8,"K coverage")
    require(F(cfg["theorem2"]["gamma"])==F(1,5),"threshold penalty")
    for i,w in enumerate(weights,1):
        a=cfg[f"theorem{i}"]
        require(tuple(a['bernstein_int'])==w and a['zero_at_4'] and a['b_end']==1,"weights")
    fields=("K Jmax el_boxes_verified min_HK_el_lo N_inf_lo N_inf_hi N_L2_lo N_L2_hi "
            "mu_M3_lo mu_L2_lo kappa_M3_hi kappa_L2_hi lam_ub_at_M1_eps0 lam_ub_at_M10_eps0 "
            "M3_lb_at_lam266_eps0 L2_lb_at_lam266_eps0 M_crit_for_2p661336_lo").split()
    limits=[]
    for i,(cells,entry,row) in enumerate(zip(rows,cfg["theorem3"]["kernels"],out["theorem3"]["kernels"]),1):
        require(entry['K']==i==row['K'] and entry['Jmax']==2*i==row['Jmax'],"spin indices")
        alpha=list(map(F,entry["alpha_dec"]))
        require(len(alpha)==i,"coefficient count")
        nums=[x for cell in cells for x in readnum(cell)]
        require(nums==[F(row[k]) for k in fields],f"proof table row {i}")
        limits.append(screening(alpha,summarize(alpha),row,d2))
    print("Table: 8 x 14 non-index cells match numerically (136 entries including K and interval endpoints)")
    print("Independent checks passed for all H, both norms, both mu and kappa, conditional limits and remainder bounds.")
    lo,hi=limits[-1][0]/limits[-2][1],limits[-1][1]/limits[-2][0]
    require(lo>4 and hi<6,"actual mu ratio")
    print(f"Actual mu8/mu7 bracket, rounded out: {math.floor(lo*1000)/1000} .. {math.ceil(hi*1000)/1000}")
    print("runtime fields: candidate",candidate['verification']['elapsed_sec'],"log",out['elapsed_sec'])
    for name,expected in {
        "verify.py":"36e5fcca99365346d9a99ada14ed414836f7d39afe8aba01cd2827cf55700c12",
        "verify.sh":"db668f213c42fc6ca020031819937f11ca8f7a51ca3be1097f0655403bc5ff85",
        "certificate.json":"cd54fbdb08715f753043ee460fcdc3a4becee656e3e7f4dd484445b16b3d68d8",
        "proof.md":"b9186f096f9e20ff5f6eccbaa065b017f9fe1a9e392716c5cff2ab5f09c07fd8",
        "candidate.json":"3251693f783e8605350a720a61dcdf056c51639e3f7232f7aa638b52b399c941",
        "check_output.txt":"4c1280438a48f6a353e5af52aa493eee9a4dcb35d03982eb8e5ec702971f9aef",
    }.items():
        require(hashlib.sha256(contents(name)).hexdigest()==expected, f"pin mismatch {name}")
    print("Six core source hashes match the reviewed archive.")

def physical(a,b,wrong=False):
    # Fixed d=8 t=64. K>=0, b below the midpoint selects b<=b^-.
    return (a>=4 and b>=4 and (wrong or a<=64) and
            b<=64+17*a and triangle(8,64,a,b)>=0)

def mutations_test(name):
    if name=='weight':
        large_v(0,(4301,)+weights[0][1:])
    elif name=='kernel':
        kernel(F(7),F(11),F(-2),-1)
    elif name=='domain':
        require(not physical(400,5,True), "spurious branch passed the uncorrected cut")
    elif name=='corner':
        require(triangle(T-F(1,100)-4,64,F(11,2),F(11,2))>=0, "earlier square corner outside support")
    elif name=='even':
        require(sum(F(comb(3,k)*comb(3+k,k),(k+1)*(-2)**k) for k in range(4))==0, "odd spin leaves PV residue")
    elif name=='threshold':
        require(5*(D('2.66')-D('0.969885'))>=D('8.450578'),"printed D2 alone is insufficient")
    elif name=='norm':
        # For alpha=1/3600 the maximum is 1 at p=0.
        alpha=[F(1,3600)]
        norm,_=tail_norms(alpha,power_kernel(alpha,160))
        check_norm(*norm,F(99,100),F(999,1000))
    elif name=='kappa':
        # Use K=1's N_hi to divide the positive spin sum. The limiting
        # value at infinity gives 1, an upper bound follows independently.
        alpha=[F("2.777777777778e-04")]
        norm,_=tail_norms(alpha,power_kernel(alpha,160))
        wrong=120*PI1**2*alpha[0]/sqrtlo(F(15,16))/F("1.00000001")
        check_kappa(120*PI0**2*alpha[0]/sqrthi(F(15,16)),norm[1],wrong)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pinned-dir',type=Path)
    parser.add_argument('--mutate',choices=mutations)
    args=parser.parse_args()
    if args.mutate:
        try: mutations_test(args.mutate)
        except ValueError as e:
            print(f"REJECTED {args.mutate}: {e}")
            return 1
        print("ERROR: mutant survived")
        return 2
    check_pi()
    geometry()
    require(not physical(400,5) and physical(5,5), "physical branch")
    legendre_checks()
    for i,w in enumerate(weights):
        large_v(i,w)
        upper=dual(i,w)
        sample=dual_sample(i,w)
        require(abs(sample-[2.731418,0.959566][i])<0.000002,"GL objective diagnostic")
        print(f"    GL144 principal-value subtraction diagnostic: {sample:.10f}")
    require(5*(D('2.66')-upper)>D('8.450578'),"threshold consequence")
    p1,p2=probe(36),probe(56)
    require(min(p2)>0 and max(abs(x/y-1) for x,y in zip(p1,p2))<0.01,"spin probe")
    print(f"Finite-spin diagnostic only: {len(p2)} values of Phi/P(x0), minimum {min(p2):.8g}, "
          f"max relative GL36/56 difference {max(abs(x/y-1) for x,y in zip(p1,p2)):.3g}")
    if args.pinned_dir:
        audit_pinned(args.pinned_dir,F(upper))
    else:
        print("No pinned directory. Checking the analytic alpha_1=1/3600 example only.")
        inf,n2,*_=summarize([F(1,3600)])
        check_norm(*inf,F(99,100),F(10001,10000))
    for name in mutations:
        try: mutations_test(name)
        except ValueError: continue
        raise RuntimeError("mutant survived: "+name)
    print("All 8 negative controls failed as expected. Numerical audit complete. Proof gaps remain.")
    return 0

if __name__=='__main__':
    raise SystemExit(main())
