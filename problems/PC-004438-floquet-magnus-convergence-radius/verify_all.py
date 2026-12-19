#!/usr/bin/env python3
"""PC-4438. Standalone rational certificates. Python 3.10+."""
import os
import sys
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[key] = "1"
if not __debug__:
    raise SystemExit("Optimization disabled for certification. Run without -O.")
import math
from fractions import Fraction as Q
from itertools import combinations, permutations

def check(cond, msg="certificate failed"):
    if not cond:
        raise ValueError(msg)

def dec(x, places=25):
    y=abs(x.numerator)*10**places//x.denominator
    return ("-" if x<0 else "") + str(y//10**places)+"."+str(y%10**places).zfill(places)

def rational_pi():
    def bounds(k):
        s=sum(Q((-1)**j, (2*j+1)*k**(2*j+1)) for j in range(100))
        return s,s+Q(1,201*k**201)
    a,b=bounds(5)
    c,d=bounds(239)
    return 16*a-4*d,16*b-4*c

PL,PU=rational_pi()
def asymptotic_checks():
    # Dual potentials on the de Bruijn graph
    z=[10,25,40,35,5,0,0,0,10,20,8,3,5,13,0,0,
       10,25,35,25,15,0,0,0,10,20,18,3,5,3,0,0]
    def test(z):
        for i in range(64):
            a,b,c,d,e,f=[(i>>k)&1 for k in range(6)]
            w=10*(c!=d and a+e==b+f)-40*c*d-32*c*e+40*c-15
            check(z[i//2]>=z[i%32]+w,"invalid neutral-hop potential")
    test(z)
    try:
        test([0]*32)
    except ValueError:
        print("Negative control PASS. Zero potential rejected.")
    else:
        raise ValueError("negative control accepted")
    x=Q(1,3)
    t=1+2*x*x
    trial=-Q(3,5)+(-4*x/t+(4*x**4+Q(32,5)*x*x)/t**2)/3
    check(trial<-Q(79,100))
    B=Q(26,25)*Q(100,81)+Q(16,25)*Q(64,81)
    C=Q(8,25)**2*Q(512,81)
    check(192*B/C==Q(33975,64))
    print("All 64 neutral-hop inequalities PASS. Trial energy density",trial)
    print("Fourth-order squared upper bound",192*B/C)

# Each orbit coordinate stores the common amplitude at each word.

def matrices(L):
    idx={}
    reps=[]
    sizes=[]
    mask=(1<<L)-1
    def rot(a,i):
        return ((a<<i)&mask)|(a>>(L-i))
    for c in combinations(range(L),L//3):
        a=sum(1<<i for i in c)
        if a in idx: continue
        ar=sum(1<<(L-i-1) for i in c)
        orb={rot(b,i) for b in (a,ar) for i in range(L)}
        for b in orb: idx[b]=len(reps)
        reps.append(a); sizes.append(len(orb))
    h=[]
    v=[]
    for i,a in enumerate(reps):
        nn=L-2*(a^rot(a,1)).bit_count()
        nnn=L-2*(a^rot(a,2)).bit_count()
        v.append(nnn)
        row={i:5*nn+4*nnn}
        for j in range(L):
            b=rot(3,j)
            if (b&a).bit_count()==1:
                k=idx[b^a]
                row[k]=row.get(k,0)-5
        h.append(row)
    return h,v,sizes

def order_for(h):
    d={i:set(r)-{i} for i,r in enumerate(h)}
    p=[]
    while d:
        k=min(d,key=lambda i:len(d[i]))
        r=d.pop(k)
        p.append(k)
        if len(r)==len(d):
            p.extend(d)
            break
        for x in r:
            d[x].update(r);d[x].difference_update((k,x))
    return p
def negative(h,sizes,p,sign,shift):
    # positive factor Z = 1000*2^48
    perm={x:j for j,x in enumerate(p)}
    d=[{perm[j]:sign*a*sizes[i]*200*(1<<48) for j,a in h[i].items() if perm[j]>=perm[i]} for i in p]
    for j,i in enumerate(p):
        d[j][j]-=sizes[i]*shift*(1<<48)
    m=0
    for i,row in enumerate(d):
        pv=row.pop(i)
        if not pv: raise ArithmeticError()
        m+=pv<0
        l=sorted(row.items())
        for z,(j,a) in enumerate(l):
            r=d[j]
            for k,b in l[z:]:
                r[k]=r.get(k,0)-a*b//pv
        row.clear()
    return m

P=10**165
def cmul(z,w):return ((z[0]*w[0]-z[1]*w[1])//P,(z[0]*w[1]+z[1]*w[0])//P)
def cadd(z,w):return(z[0]+w[0],z[1]+w[1])
def csub(z,w):return(z[0]-w[0],z[1]-w[1])
def cdiv(z,w):
    a,b=z;x,y=w
    return ((a*x+b*y)*P//(x*x+y*y),(b*x-a*y)*P//(x*x+y*y))
def mm(a,b):
    r=[]
    for u in a:
        row=[]
        for v in zip(*b):
            x=y=0
            for (p,q),(c,d) in zip(u,v):
                x+=p*c-q*d
                y+=p*d+q*c
            row.append((x//P,y//P))
        r.append(row)
    return r
def delta(L,t):
    h,v,s=matrices(L)
    n=len(s)
    I=[[(P*int(i==j),0) for j in range(n)] for i in range(n)]
    def expm(l):
        mat=[[l*h[i].get(j,0)+(5-l)*4*v[i]*(i==j) for j in range(n)] for i in range(n)]
        check(max(sum(map(abs,r)) for r in mat)<=1000)
        # exp(-i t M/50)
        r=I
        for k in range(300,0,-1):
            w=[]
            for i,row in enumerate(mat):
                out=[]
                for j,col in enumerate(zip(*r)):
                    a=sum(c*x for c,(x,y) in zip(row,col))
                    b=sum(c*y for c,(x,y) in zip(row,col))
                    out.append((P*(i==j)+(t[1]*a+t[0]*b)//(50*k*P),(t[1]*b-t[0]*a)//(50*k*P)))
                w.append(out)
            r=w
        return r
    u=mm(expm(6),expm(4))
    r=I;tr=[]
    for _ in range(2*n-1):
        tr.append((sum(row[i][0] for i,row in enumerate(r)),sum(row[i][1] for i,row in enumerate(r))))
        r=mm(u,r)
    z=(0,0)
    for p in permutations(range(n)):
        a=(P,0)
        for j,i in enumerate(p): a=cmul(a,tr[i+j])
        inv=sum(s>b for j,s in enumerate(p) for b in p[j+1:])
        z=csub(z,a) if inv%2 else cadd(z,a)
    return z


centers={
6:(7755548218849397282118651532357448487471336544892786904575932204442500,
   294465901046899961412805074967222822863372338909241350955294137948422),
9:(4504496373938342637349488363791802897249301447651741207420839848682798,
   1115054540310103884113686596297080751972481924901383354524775865022)}
def small_root(L,W,d):
    x,y=centers[L]
    t=x*10**95,y*10**95
    check(10**69< x < 8*10**69 and 0<y<3*10**68)
    h=P//10**55
    f=delta(L,t)
    df=cdiv(csub(delta(L,cadd(t,(h,0))),f),(h,0))
    check((abs(f[0])+abs(f[1]))*10**60<P and abs(df[0])>10*P)
    a,b=Q(x,10**70),Q(y,10**70)
    r=a*a+b*b
    check((2*PU*a/r-W)**2+(2*PU*b/r)**2<(d-Q(1,100))**2)
    R=Q(math.isqrt((x*x+y*y)*10**20),10**80)
    print("  simple upper-half t root",dec(a,48),"+ i",dec(b,48),"(center truncated)")
    return R-Q(2,10**45),R+Q(2,10**45)

# Fixed-point trial construction. The residual checks below are independent
# of how the guesses are generated.

S=1<<128
pi=3141592653589793238462643383279502884197169399375*S//10**48
data={6:(-5438,2654,3400),9:(-7748,6204,3500),12:(-10159,11723,2800),
      15:(-12605,17101,2400),18:(-15066,22505,2100),21:(-17535,27904,1850)}
check(pi<=PL*S and pi+1>PU*S)
def scale(x,c):return [a*c//S for a in x]
def add(x,y,c=S):return [a+b*c//S for a,b in zip(x,y)]
def dot(x,y):return sum(a*b*c for a,b,c in zip(x,y,sizes))//S
def length(x):return math.isqrt(sum(a*a*c for a,c in zip(x,sizes)))
def normalize(x):return [a*S//b for b in [length(x)] for a in x]
def setup(L):
    global h,v,sizes,n,links,diag
    h,v,sizes=matrices(L)
    n=len(h)
    links=[[j for j,z in row.items() if j!=i for _ in range(-z//5)] for i,row in enumerate(h)]
    diag=[row[i] for i,row in enumerate(h)]
def mv(x):
    return [a*b-5*sum(map(x.__getitem__,r)) for a,b,r in zip(x,diag,links)]
def edge(L,sgn):
    a,b,g=data[L]
    c=S*(a+b-sgn*g)//2000; w=S*(b-a-g+10)//2000
    x=[S if sgn<0 or i==0 else 0 for i in range(n)]
    y=[sgn*(z*S-5*c*t)//(5*w) for z,t in zip(mv(x),x)]
    for _ in range(200):
        x,y=y,[sgn*2*(z*S-5*c*t)//(5*w)-d for z,t,d in zip(mv(y),y,x)]
    y=normalize(y)
    z=mv(y); e=dot(y,z)//5
    return y,e
def F(x,q,energy,steps,detail=False):
    def factor(r,xi,yi):
        # H_{+/-}=(r/5)H + (1-r/5)(4/5)Z for r=6,4.
        d=[(a*r+4*b*(5-r))*S-25*energy for a,b in zip(diag,v)]
        k=pi*S//(50*q)
        def av(x,j):
            return [k*(a*b-5*r*S*sum(map(x.__getitem__,row)))//(j*S*S) for a,b,row in zip(d,x,links)]
        xx,yy=xi,yi
        for j in range(steps,0,-1):
            xx,yy=([a+b for a,b in zip(xi,av(yy,j))],[a-b for a,b in zip(yi,av(xx,j))])
        return xx,yy
    xr,xi=factor(6,x,[0]*n)
    f,_=factor(4,xr,xi)
    return (f,xr,xi) if detail else f
def solve(L,u,v,a,b,steps=23,iters=13):
    w=b-a; c=(b+a)//2; q=w
    def proj(x):
        return add(add(x,u,-dot(x,u)),v,-dot(x,v))
    def op(x):
        return [(2*(z*S-5*c*y))//(5*w) for z,y in zip(mv(x),x)]
    def fix(x):
        # approximate inverse by Chebyshev semi-iteration
        r=S-2*data[L][2]*S*S//(1000*w)
        x0=[0]*n; x1=scale(x,2*S**3//(2*S*S-r*r))
        p0=S;p1=2*S**3//(r*r)-S
        for _ in range(5):
            p2=2*p1*(2*S*S-r*r)//(r*r)-p0
            z=op(op(x1))
            x0,x1=x1,[z1+(p0*(z1-z0)+4*p1*S*S*(a+b-z1)//(r*r))//p2 for a,b,z0,z1 in zip(x,z,x0,x1)]
            p0,p1=p1,p2
        return proj(scale(add(x1,op(op(x1)),273*S//1000),993*S//1000))
    z=[add(u,v,1*S),add(u,v,-S)]; e=[c,c]
    for k in range(iters):
        d=[]
        for i in range(2):
            f=F(z[i],q,e[i],steps)
            l=dot(f,u)*q//pi; m=(1-2*i)*dot(f,v)*q//pi
            d.append(l+m)
            e[i]+=(l-m)//2
            z[i]=add(z[i],fix(proj(f)),-S)
        q-=(d[0]+d[1])//2
    return u,v,a,b,q,e,z

def norm_sq(x):
    return sum(m*a*a for m,a in zip(sizes,x))

def static(L):
    setup(L)
    check(n=={6:3,9:7,12:29,15:111,18:561,21:2829}[L])
    check(sum(sizes)==math.comb(L,L//3))
    for i,row in enumerate(h):
        for j,val in row.items():
            check(val*sizes[i]==sizes[j]*h[j][i])
            if j!=i:
                check(val<0 and val%5==0 and abs(v[i]-v[j])<=8)
    a0,b0,g=data[L]
    u,a=edge(L,-1)
    y,b=edge(L,1)
    for x,e,e0 in ((u,a,a0),(y,b,b0)):
        check(abs(norm_sq(x)-S*S)*10**30<=S*S)
        residual=[S*z-5*e*c for z,c in zip(mv(x),x)]
        check(norm_sq(residual)*10**54 < S**4)
        check(abs(1000*e-e0*S)<2*S)
    check(n*n<10**7)
    p=order_for(h)
    check(sorted(p)==list(range(n)))
    for sign,shift in ((1,a0+g),(-1,-b0+g)):
        check(negative(h,sizes,p,sign,shift)==1)
    if L==9:
        for i,t in enumerate([-7745,-4200,-1460,-955,940,2430,6205]):
            check(negative(h,sizes,p,1,t-5)==i and negative(h,sizes,p,1,t)==i+1)
    return u,y,a,b

def up_sqrt(x):
    return Q(math.isqrt((x.numerator*10**60)//x.denominator)+1,10**30)

def isolation(L,u,y,a,b):
    d,r={6:(1300,649),9:(650,45),12:(650,30),15:(420,22),
         18:(420,19),21:(420,17)}[L]
    d,r=Q(d,1000),Q(r,1000)
    g=Q(data[L][2]-10,1000)
    W=Q(b-a,S)
    eta=Q(1,10**25)
    z=2*PU/(W-eta-d)/25
    def row_power(i,row,k):
        return sum(abs(c)*abs(v[i]-v[j])**k for j,c in row.items())
    D1=max(row_power(i,row,1) for i,row in enumerate(h))
    D2=max(row_power(i,row,2) for i,row in enumerate(h))
    dv=max(abs(v[i]-v[j]) for i,row in enumerate(h) for j in row)
    # e^x <= 1/(1-x) and a sharper series majorant from the linear term
    check(dv*z<1)
    m=z*z*D2/10*(1+dv*z/(1-dv*z/2))
    M=D1*z/5+m
    check(g-d>2*M and d>2*r and W>4*d)
    if L==6:
        check(M<r)
    else:
        def comm(x):
            return [sum(val*(v[i]-v[j])*x[j] for j,val in row.items())
                    for i,row in enumerate(h)]
        cx,cy=comm(u),comm(y)
        A=up_sqrt(Q(norm_sq(cx)+norm_sq(cy),25*S*S))+eta
        B=abs(Q(sum(s*t*k for s,t,k in zip(sizes,u,cy)),5*S*S))+eta
        E=z*A*up_sqrt(Q(1,3))+m*up_sqrt(Q(1,5))
        J=z*B*up_sqrt(Q(1,3))+2*m/3
        check(g-d-r>M and J+E*E/(g-d-r-M)<r)
        if L==9:
            check(M<Q(65,100) and m<Q(41,1000))
            check(m/3+M*M/3/(g-d-Q(1,5)-M)<Q(1,5))
        else:
            check(4*r*(d+r)/(d-Q(5,1000))**2<Q(24,100))
    return W,d

def moment(x,r):
    # 25 H_{+/-} = r*5H + (5-r)*4 Z
    return sum(m*t*(r*b+(5-r)*4*w*t)
               for t,b,w,m in zip(x,mv(x),v,sizes))

def root(L,u,y,a,b,W):
    _,_,_,_,q,e,z=solve(L,u,y,a,b)
    q0=Q(q,S)
    beta=Q(abs(e[0]-e[1]),2*S)
    check(abs(q0-W)<Q(4,1000) and 20<q0<46)
    check(Q(1,10**18)<beta<Q(11,10**6))
    slopes=[]
    for x,en in zip(z,e):
        check(S*S < norm_sq(x)<4*S*S)
        check(abs(Q(2*en-a-b,2*S))<Q(5,1000))
        for r in (6,4):
            # weighted operator norm by absolute row sums
            for i,row in enumerate(h):
                d0=r*row[i]+4*(5-r)*v[i]
                off=r*sum(abs(c) for j,c in row.items() if j!=i)
                check((abs(d0)+off)*S<25*q)
                check(PU*(abs(d0*S-25*en)+S*off)<100*q)
        f,xr,xi=F(x,q,en,43,True)
        err=Q(length(f)+1,S)+Q(1,10**29)
        check(20000*err*q0<PL*beta,"half-period residual too large")
        deriv=Q(moment(x,6)+moment(xr,4)+moment(xi,4),50*norm_sq(x))
        slopes.append((Q(en,S)-deriv)/q0)
    check(abs(slopes[0]-slopes[1]) < Q(5,1000),"slope condition")
    print("  q0",dec(q0,27),"beta",dec(beta,27),"residual and slope PASS")
    return 2*PL/(q0+beta/20),2*PU/(q0-beta/20)

# 0=I, 1=n, 2=raising, 3=lowering, 4=I-n, -1=zero
tab=((0,1,2,3),(1,1,2,-1),(2,-1,-1,1),(3,3,4,-1))
def local_comm(word):
    out={}
    def inc(t,k,b):
        if k==0:return
        if 4 in t:
            j=t.index(4)
            inc(t[:j]+(0,)+t[j+1:],k,b)
            inc(t[:j]+(1,)+t[j+1:],-k,b)
        else:
            i=0;j=len(t)
            while i<j and not t[i]:i+=1
            while i<j and not t[j-1]:j-=1
            key=(t[i:j],b)
            out[key]=out.get(key,0)+k
    t=(0,0)+word+(0,0)
    for step,a,b,k,l in [(1,1,1,4,0),(1,2,3,-1,0),(1,3,2,-1,0),(2,1,1,4,1)]:
        for i in range(2-step,len(t)-2):
            j=i+step
            c,d=t[i],t[j]
            x,y,u,v=tab[c][a],tab[d][b],tab[a][c],tab[b][d]
            if (x,y)==(u,v):continue
            if x>=0 and y>=0:inc(t[:i]+(x,)+t[i+1:j]+(y,)+t[j+1:],k,l)
            if u>=0 and v>=0:inc(t[:i]+(u,)+t[i+1:j]+(v,)+t[j+1:],-k,l)
    return tuple((t,b,k) for (t,b),k in out.items() if k)

def grow(polys):
    # cache only for a single level
    cache={}
    ans={}
    for prefix,poly in polys.items():
        a={};b={}
        for t,c in poly.items():
            if t not in cache:cache[t]=local_comm(t)
            for u,f,k in cache[t]:
                r=b if f else a
                r[u]=r.get(u,0)+c*k
        for ix,v in enumerate([a,b]):
            ans[prefix*2+ix]={t:c for t,c in v.items() if c}
    return ans

def orth(poly,m):
    out={}
    for word,k in poly.items():
        positions=[j for j,a in enumerate(word) if a==1]
        power=m+1-len(positions)
        check(sum(a!=0 for a in word)<=m+1, 'support degree')
        c=k*3**power
        for mask in range(1<<len(positions)):
            u=list(word)
            for i,j in enumerate(positions):
                if mask>>i&1:u[j]=0
            i=0;j=len(u)
            while i<j and not u[i]:i+=1
            while i<j and not u[j-1]:j-=1
            t=tuple(u[i:j])
            out[t]=out.get(t,0)+c
    if out.get((),0):raise ValueError('scalar')
    return {t:c for t,c in out.items() if c}

def base():
    return {0:{(1,1):4,(2,3):-1,(3,2):-1}}

def log_word(bits):
    n=len(bits)
    a=[[0]*(n+1) for _ in range(n+1)]
    a[0][0]=1
    for j in range(1,n+1):
        for i in range(j-1,-1,-1):
            # compute (j-i)! [bits[i:j]] exp(6A+4B) exp(4A+4B)
            # Split at all possible starts of the last nonempty factor.
            c=product[bits[i:j]]*math.comb(j,i)
            for k in range(i+1):a[j][k+1]+=c*a[i][k]
    v=math.lcm(*range(1,n+1))
    return sum((-1)**(k-1)*z*(v//k) for k,z in enumerate(a[n]) if k)

class WordProduct(dict):
    def __missing__(self,word):
        total=0
        t=1
        for j in range(len(word)+1):
            total+=math.comb(len(word),j)*t*4**(len(word)-j)
            if j<len(word):t*=4 if word[j] else 6
        self[word]=total
        return total
product=WordProduct()
def momentpoly(m,p):
    polys={k:orth(a,m) for k,a in p.items()}
    # Each normalized power of 3 is restored in the final denominator.
    def bits(i,n):return tuple((i>>j)&1 for j in range(n-1,-1,-1))
    j=2*m-1
    D=math.factorial(j)*math.lcm(*range(1,j+1))
    ans=0
    # Gram matrix in the (I,3n-I,raising,lowering) basis
    for key,poly in polys.items():
        vec={s:a*2**(s.count(1)+s.count(2))*3**(m+1-s.count(2)-s.count(3)) for s,a in poly.items()}
        for h,q in polys.items():
            if h<key:continue
            if len(q)<=len(vec):
                inner=sum(vec.get(s,0)*a for s,a in q.items())
            else:
                inner=sum(q.get(s,0)*a for s,a in vec.items())
            if not inner:continue
            def lw(l,r):
                # first pair AB or BA in each bracket
                s=bits(l,m)[2:]
                t=bits(r,m)[:1:-1]
                return sum((1-2*i)*(1-2*k)*(10-2*k)*log_word((i,1-i)+s+t+(1-k,)) for i in (0,1) for k in (0,1))
            ans+=inner*(lw(key,h)+(lw(h,key) if key!=h else 0))
    return Q((-1)**(m+1)*ans,3**(3*m+3)*D*m*j*10**(2*m))


def thermodynamic_upper():
    # Thermodynamic limits of the even Taylor coefficients per site.
    B=Q(1208,675)
    A=Q(100,81)+Q(16,25)*Q(64,81)
    cs=[B,A-B/2]
    r=Q(11928,10000)
    p=base()
    for m in range(2,10):
        p=grow(p)
        if m==2:
            check(not p[0])
            p={1:p[1]}  # keep only left-nested words starting in AB
        c=momentpoly(m,p)
        if m==2:
            check(c==-Q(8,25)**2*Q(512,81)/192, 'independent fourth order')
        cs.append(c*r**(2*m-2))
        print('  phase square coefficient per site, degree',2*m,c,flush=True)
    witness=[1000,-445,353,-176,65,65,-176,353,-445,1000]
    form=sum(x*y*cs[abs(i-j)] for i,x in enumerate(witness)
             for j,y in enumerate(witness))
    check(-242<form<-241,'Toeplitz witness')
    print('Toeplitz form in (-242,-241). limsup R/hbar <= 1.1928',flush=True)

def main():
    asymptotic_checks()
    thermodynamic_upper()
    for L in data:
        args=static(L)
        W,d=isolation(L,*args)
        print("L",L,"dimension",n,"static gap and isolation PASS. W",dec(W,15))
        lo,hi=small_root(L,W,d) if L<=9 else root(L,*args,W)
        check(lo*(W-Q(1,10**25))>2*PU*Q(9995,10000))
        check(hi*(W+Q(1,10**25))<2*PL*Q(10003,10000))
        print("  R/hbar between",dec(lo,25),"and",dec(hi+Q(1,10**25),25))
        print("  L R/hbar between",dec(L*lo,11),"and",dec(L*hi+Q(1,10**11),11),flush=True)
    print("All finite certificates PASS.")

if __name__=="__main__":
    main()
