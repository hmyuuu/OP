#!/usr/bin/env python3
"""PC-008198. Offline certificate. Only integers and fractions. See proof.md."""
from fractions import Fraction as Q
from math import factorial, isqrt, lcm
from functools import lru_cache

def require(ok, label):
    if not ok:
        raise ValueError(label)

def down(x, scale):
    return (x*scale)//1

def rootlo(x):
    require(x >= 0, "nonnegative radicand")
    return Q(isqrt(down(x, 10**30)), 10**15)

def root(x):
    return rootlo(x) + Q(1, 10**15)

def fmt(x, digits=6, upper=False):
    m = 10**digits
    n = -down(-x,m) if upper else down(x,m)
    return ('-' if n<0 else '')+str(abs(n)//m)+'.'+str(abs(n)%m).zfill(digits)

# mm, inverse mm. Taylor variable k / K.
K, N, SCALE = 32, 300, 10**50
A, B, H = Q(1,4), Q(3,4), Q(5,2)
GRID = 200
LOW, HIGH = 140, 190
PI = Q(31415926535, 10**10)
PIHI = PI + Q(1,10**10)
MU = Q(12566370, 10**13)
MUHI = Q(12566372, 10**13)
PHI = Q(662607015, 2*1602176634)*Q(1,10**14)
KB = Q(1380649,10**29)
ERR = Q(1,10**32)
WHOLE = (1000,1000,1000,650,430,290,210,150,115,90)
INNER = (1000,1000,1000,700,500,0,0,0,0,0)
OUTER = (0,0,0,0,0,330,240,180,140,110)
PROFILES = (WHOLE, INNER, OUTER)

def integral(c, power):
    return sum(Q(v,1000)*((Q(i+1,4)**(power+1)-Q(i,4)**(power+1))/(power+1))
               for i,v in enumerate(c))

def kinetic(c):
    return integral(tuple(Q(x*x,1000) for x in c),3)

def midpoint_power(n, start, stop, count):
    # Exact average of the n-th powers on a midpoint grid of rational endpoints.
    first=start+(stop-start)/(2*count)
    stride=(stop-start)/count
    den=lcm(first.denominator,stride.denominator)
    a,b=int(first*den),int(stride*den)
    return Q(sum(pow(a+b*j,n) for j in range(count)),count*den**n)

def bessel(c=None, filaments=False):
    # F for a uniform pack, or J for the trial K_theta = c(r)*r.
    z = [0]*(N+1)
    mul = Q(K,2)
    for i in range(N//2):
        n=2*i+1
        moment = ((B**(n+2)-A**(n+2))/((n+2)*(B-A)) if c is None
                  else integral(c,n+2))
        if c is None and filaments:
            moment = midpoint_power(n+1,A,B,10)
        z[n] = down(mul*moment,SCALE)
        mul *= Q(-K*K,4*(i+1)*(i+2))
    return z

def exponential(distance, average=False):
    # exp(-k distance) or its average over [0,distance]
    num,den=-K*distance.numerator,distance.denominator
    out=[]
    x,y=SCALE,1
    for j in range(N+1):
        out.append(x//y)
        x*=num
        y*=den*(j+1+int(average))
    return out

def times(p,q):
    a=[0]*(len(p)+len(q)-1)
    right=[(i,x) for i,x in enumerate(q) if x]
    for j,y in enumerate(p):
        if y:
            for i,x in right:
                a[i+j]+=x*y
    return a

# Exact antiderivatives of polynomial products. m= -1 is safe because p(0)=0.
L = lcm(*range(1,5*N+3))
DIV = [0]+[L//i for i in range(1,5*N+3)]
def moments(p, count, m=0):
    require(m in (-1,0,1) and (m!=-1 or p[0]==0),"integrable polynomial")
    require(len(p)+count+m-1<len(DIV),"common denominator")
    terms=[(i+1+m,x*K**(1+m)) for i,x in enumerate(p) if x]
    return [sum(x*DIV[i+n] for i,x in terms) for n in range(count)]

def plain(p, factors, m=0):
    return Q(moments(p,1,m)[0], L*SCALE**factors)

def table(p,factors,m,stop):
    v=moments(p,N+1,m)
    den=L*SCALE**(factors+1)
    return [Q(sum(x*y for x,y in zip(v,decay(j))),den) for j in range(stop+1)]

@lru_cache(None)
def decay(j):
    return exponential(Q(j,GRID))

# Round rational results outwards before enumeration.
def lo(x):
    return Q(down(x,10**14),10**14)

def hi(x):
    return -lo(-x)

def attenuation(j):
    t=Q(K*j,GRID)
    return 1/(1+t+t*t/2+t**3/6+t**4/24)

def compute(filaments=False):
    require(K*max(H,2*Q(HIGH,GRID),Q(5,2))<=80, "Taylor arguments")
    require(6*Q(80**(N+1),factorial(N+1))+Q(N+1,SCALE)<Q(1,10**42),
            "Taylor and coefficient errors")
    # Each true factor has magnitude at most 6, derivatives of F,J <= 16
    # with respect to k. For m=-1 one F/k is bounded with the same method.
    require(5*20**4*K**2*Q(1,10**42)<ERR,"integrated error")
    f=bessel(filaments=filaments)
    axial=exponential(H,True)
    if filaments:
        axial=[down(Q((-K)**n,factorial(n))*midpoint_power(n,Q(0),H,80),SCALE)
               for n in range(N+1)]
    d=times(f,axial)
    pair=times(d,d)
    if filaments:
        require(K*A>=2,"large argument Bessel bound")
        def tail(m):
            return (A+B)/(2*H**2*(2-m)*K**(2-m))
    else:
        rem=(B*B-A*A)/(2*(B-A)**2)-plain(times(f,f),2,1)+ERR
        require(0<rem<1,"coil Hankel tail")
        def tail(m):
            return rem/(H*H*K**(3-m))
    c={}
    for m in (-1,0,1):
        raw=table(pair,4,m,2*HIGH)
        base=tail(m)
        c[m]=[(lo(v-ERR),hi(v+ERR+base*attenuation(j))) for j,v in enumerate(raw)]
        require(all(a>0 and a<b for a,b in c[m]),"positive moments")
    trials=[]
    for pr in PROFILES:
        j=bessel(pr)
        jj=times(j,j)
        t=kinetic(pr)
        remain=t-plain(jj,2,1)+ERR
        require(0<remain<t,"trial Hankel tail")
        u=hi(plain(jj,2)+ERR+remain/K)
        bb=table(times(d,j),3,0,HIGH)
        base=root(tail(-1)*remain)
        b=[lo(x-ERR-base*attenuation(i)) for i,x in enumerate(bb)]
        require(min(b)>0,"positive overlaps")
        trials.append((t,u,b))
    return c,trials

def cells():
    # h <= g. Each cell meets the closed slab, including its boundary.
    for i in range(HIGH//2+1):
        for j in range(max(i,LOW-i-2),min(HIGH-1,HIGH-i)+1):
            yield i,j

def evaluate(c,trials,region=None,repair=Q(13,5),maxradius=Q(1,100),cap=Q(1,20),loss=1):
    C,R,I=c[0],c[-1],c[1]
    minima = {}
    def observe(key,value):
        if key not in minima or value<minima[key]:
            minima[key]=value
    count=0
    # Trial patch repair constants
    c0=repair
    ell=hi(2*maxradius/PI)
    t,u,_=trials[0]
    cost=hi(ell*t*(2*root(c0)+c0))
    z=hi(ell*root(c0*t))
    c1=Q(25,24)
    ell1=hi(Q(8,1000)/PI)
    cost1=hi(ell1*t*(2*root(c1)+c1))
    z1=hi(ell1*root(c1*t))
    for i,j in (cells() if region is None else region):
        count+=1
        s0=max(LOW,i+j)
        s1=min(HIGH,i+j+2)
        m,mp=C[s1][0],C[s0][1]
        d,p=C[2*i][1],C[2*j][1]
        q=max(Q(1),rootlo(d/p))
        diff=d+q*q*p-2*q*m
        require(diff>=0,"positive difference bound")
        norm=4*q*mp
        dz=root(I[2*i][1])
        pz=root(I[2*j][1])
        observe("field",-dz*pz/m)
        observe("asym",-root(d*p)/m)
        for k,(tt,uu,b) in enumerate(trials):
            a=b[i+1]+q*b[j+1]
            observe("budget"+str(k),(a*a/(diff+cap*norm)-uu)/tt)
            observe("jump"+str(k),(a*a/(uu+Q(76,100)*tt)-diff)/norm)
            if k==0:
                a0=a-z*(dz+q*pz)
                require(a0>0,"positive repaired overlap")
                observe("holes",(a0*a0/(u+cost+Q(76,100)*c0*t)-diff)/norm)
                observe("holebudget",(a0*a0/(diff+cap*norm)-u-cost)/t/c0)
                a1=a-z1*(dz+q*pz)
                require(a1>0,"positive island overlap")
                observe("spots",(a1*a1/(u+cost1+Q(76,100)*c1*t)-diff)/norm)
                dr,pr=R[2*i][1],R[2*j][1]
                qr=max(Q(1),rootlo(dr/pr))
                da=b[i+1]+qr*b[j+1]
                delta=dr+qr*qr*pr-2*qr*R[s1][0]
                require(delta>=0,"positive kinetic difference bound")
                # convex after multiplying by u + t*lambda
                for lam in (Q(5,2),Q(9)):
                    observe("uniform"+str(lam),(da*da/(u+lam*t)-(1+loss**2)*delta/lam)/(4*qr*mp))
    return count,minima

def series_tests():
    def atan(n):
        r=sum(Q((-1)**k,(2*k+1)*n**(2*k+1)) for k in range(12))
        return r,r+Q(1,25*n**25)
    a,b=atan(5),atan(239)
    require(PI < 16*a[0]-4*b[1] < 16*a[1]-4*b[0] < PIHI,"Machin")
    def j(n):
        z=sum(Q((-1)**m,factorial(m)*factorial(m+n)) for m in range(10))
        return z,z+Q(1,factorial(10)*factorial(n+10))
    j0,j1=j(0),j(1)
    # y=sqrt(x)J1(x). At 2, y'=sqrt(2)*(J0-J1/4).
    require(0<j1[0] and 0<j0[0]-j1[1]/4,"Bessel initial signs")
    require(2*j1[1]**2+2*(j0[1]-j1[0]/4)**2/Q(13,16)<1,"Bessel energy")
    require(all(len(c)==10 and 0<=min(c)<=max(c)<=1000 for c in PROFILES),
            "profile envelope")
    require(all(a>=b for a,b in zip(WHOLE,WHOLE[1:])),"trace monotonicity")

def jump(T=26):
    x=1000*PHI**2/(4*PIHI*MUHI*KB*T)
    y=1000*PHI**2/(4*PI*MU*KB*T)
    require(Q(75,100)<x<y<Q(76,100),"jump scale")
    return x,y

# Fig. S6. Inclusive extrema of selected green pixels, x=587..597 (zero based).
RUNS=((25,38),(25,38),(25,37),(25,37),(25,37),(25,37),
      (25,38),(25,38),(25,38),(25,37),(25,36))
def plot(runs=RUNS):
    require(len(runs)==11 and all(a<=b for a,b in runs),"plot support")
    require(587<Q(4*119+26*664,30)<Q(4*120+26*665,30)<597,"26 K bracket")
    # 2 pixels extra below trace, highest possible unity and smallest tick span.
    f=Q(max(y for x,y in runs)+2-30,539-31)
    require(f<Q(2,100),"graphical plateau")
    return f

def voltage(c, turns=800):
    def factor(pi,mu):
        return 2*pi*20000*10*pi*mu*turns**2/1000
    a,b=factor(PI,MU)*c[0][LOW][0],factor(PIHI,MUHI)*c[0][HIGH][1]
    require(a>6 and b<5,"voltage bracket")
    return a,b

def coverage(candidates):
    independent={(i,j) for j in range(HIGH) for i in range(j+1)
                 if i+j<=HIGH and i+j+2>=LOW}
    require(set(candidates)==independent and len(candidates)==len(independent),
            "gap coverage")

def strips(field, excess=120, pitch=Q(1,4000), base=Q(76,100)):
    upper=field*(pitch**2/base+Q(25,excess))/PI**2
    require(upper<Q(41,1000),"parallel strip upper bound")
    return upper

def geometry():
    # 1% disks in square cells of 10 um, collar radius 4 um.
    require(Q(1,16)/PI < Q(1,49),"disk and collar")
    require((1+Q(1,49))/(1-Q(1,49))==Q(25,24),"collar cost")
    require((1+Q(4,9))/(1-Q(4,9))==Q(13,5),"general repair cost")
    require(Q(5,Q(1,4000)).denominator==1 and Q(5,Q(1,100)).denominator==1,
            "matched finite histograms")
    require(Q(1,100)*12000==120,"band excess")
    w=Q(920,10**6)
    tr=integral(tuple(Q(x*x,1000) for x in WHOLE),2)/(PI*kinetic(WHOLE))
    factor=Q(1,2)+w*tr
    require(factor<Q(501,1000),"line sampling bound")
    need=Q(29,10)-Q(76,100)
    require(need/factor>Q(17,4),"line cost threshold")
    for ratio,bound in [(10,Q(31,100)),(100,Q(28,1000))]:
        require(need/((ratio-1)*Q(76,100))>bound,"weak fraction")
    return factor

def cert(m):
    require(m['field']>-Q(194,100) and m['asym']>-Q(135,100),"source norms")
    for i, (a,b) in enumerate([(290,340),(117,120),(133,130)]):
        require(m['budget'+str(i)]>Q(a,100),"length budget")
        require(m['jump'+str(i)]>Q(b,1000),"jump screening")
    require(m['holes']>Q(10,100) and m['holebudget']>Q(105,100),"island bound")
    require(m['spots']>Q(33,100),"matched islands")
    require(min(m["uniform5/2"],m["uniform9"])>Q(5,100),"uniform endpoints")

def negative(c,trials,values):
    def reject(name, fn, why):
        try:
            fn()
        except ValueError as e:
            require(str(e)==why,"unexpected failure "+name+" "+str(e))
            print("REJECT",name,"("+why+")")
        else:
            raise AssertionError("negative control survived: "+name)
    def altered(**changes):
        _,m=evaluate(c,trials,region=[(0,189)],**changes)
        cert(m)
    altered()
    reject("26 K changed to 20 K",lambda:jump(20),"jump scale")
    reject("green band extended down",lambda:plot(RUNS[:-1]+((25,63),)),
           "graphical plateau")
    reject("turn count halved",lambda:voltage(c,400),"voltage bracket")
    reject("drop one gap cell",lambda:coverage(list(cells())[1:]),"gap coverage")
    reject("allow 12 percent shielding",lambda:altered(cap=Q(3,25)),"length budget")
    reject("island radius ratio 4/5",lambda:altered(repair=Q(41,9)),"island bound")
    reject("loss ratio raised to 3",lambda:altered(loss=3),"uniform endpoints")
    reject("tenfold smaller strip cost",lambda:strips(-values["field"],12),
           "parallel strip upper bound")

def main():
    print("PC-008198 | Partial Result | exact rational bounds")
    print("Plot inputs are transcriptions. Physical and calibration assumptions are conditional.")
    series_tests()
    x,y=jump()
    print("Lambda_jump(26 K) mm in ["+fmt(x,8)+", "+fmt(y,8,True)+"]")
    print("Fig S6 graphical deficit <=",fmt(plot(),6,True),"| assumed absolute shield <= 0.05")
    eta=Q(135,100)*(Q(101,100)**2-1)
    require(eta+(1+eta)*Q(2,100)<Q(5,100),"source perturbation")
    print("For 1% source errors and true shield <= 2%, nominal shield <=",
          fmt(eta+(1+eta)*Q(2,100),7,True))
    coverage(list(cells()))
    print("K=32/mm, degree=300, integrated error per cut integral <= 1e-32")
    for f in (False,True):
        print("Winding:", "10 x 80 midpoint turns" if f else "uniform rectangle")
        c,trials=compute(f)
        x,y=voltage(c)
        print("Bare uV at 0.70 mm >=",fmt(x),", at 0.95 mm <=",fmt(y,6,True))
        n,m=evaluate(c,trials)
        require(n==4385,"cell count")
        cert(m)
        print("Gap cells",n,"| field ratio <=",fmt(-m["field"],6,True),
              "| magnetic norm ratio <=",fmt(-m["asym"],6,True))
        for i,name in enumerate(("whole","inner","outer")):
            t,u,b=trials[i]
            print(name,"t =",str(t),"U <=",fmt(u,8,True),
                  "b(0) >=",fmt(b[0],8),"b(0.95) >=",fmt(b[HIGH],8))
            print(name,"shield at 0.76 mm >=",fmt(m["jump"+str(i)]),
                  "| necessary mean mm >=",fmt(m["budget"+str(i)]))
        print("Uniform endpoint shields >=",fmt(m["uniform5/2"]),fmt(m["uniform9"]))
        print("Isolated defects shield >=",fmt(m["holes"]),
              "| required matrix cap mm >=",fmt(m["holebudget"]))
        print("Matched 1%: disk shield >=",fmt(m["spots"]),
              "| absolute band shield <=",fmt(strips(-m["field"],pitch=Q(1,100)),6,True))
        require(strips(-m["field"])<Q(41,1000),"small pitch bands")
    print("Line sampling factor <=",fmt(geometry(),7,True),"| necessary line excess > 4.25 mm")
    for nm in (250,540,920):
        pitch=Q(nm,10**9)
        jc_hi=PHI/(PI*MU*pitch*Q(425,100000))
        jc_lo=PHI/(PIHI*MUHI*pitch*Q(120,1000))
        jc_hi_ex=PHI/(PI*MU*pitch*Q(120,1000))
        print(nm,"nm: necessary jc <",fmt(jc_hi,6,True),
              "A/m; example jc in ["+fmt(jc_lo,7)+", "+fmt(jc_hi_ex,7,True)+"] A/m")
    print("Negative controls on physical inputs, coverage and discrete winding bounds")
    negative(c,trials,m)
    print("PASS | two windings | eight negative controls rejected")
if __name__=='__main__':
    main()
