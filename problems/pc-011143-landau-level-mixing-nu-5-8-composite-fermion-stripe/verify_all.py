"""PC-11143. Integer certificate for projected density response on a magnetic torus."""
from itertools import combinations
from math import isqrt
from fractions import Fraction as F

M = 16
P = 168
U = 1 << P
PI = 3141592653589793238462643383279502884197169399375105820974944592*U//10**63
FULL = (1 << M)-1
S = 900
L = 72
R = 43

def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)

def root(x):
    return isqrt(x*U)

def dot(a,b):
    return sum(x*y for x,y in zip(a,b)) >> P

def normalize(a):
    r = isqrt(sum(x*x for x in a))
    return [x*U//r for x in a]

def expneg(x):
    # output m * 2**(-e) in units U
    t = y = U
    for i in range(1,56):
        t = (-t*x)//(U*i*4096)
        y += t
    e=0
    for _ in range(12):
        y = (y*y)>>P
        e*=2
        if y<U//2:
            y*=2
            e+=1
    return y,e

c = root(2*U+root(2*U))//2
d = root(2*U-root(2*U))//2
e = root(2*U)//2
COS = [U,c,e,d,0,-d,-e,-c,-U,-c,-e,-d,0,d,e,c]
SIN = COS[12:] + COS[:12]
def tables(ax,ay,width,S,R):
    # relative oscillator transfer, sum positive and negative u by conjugation
    dx=root(PI*ay//(8*ax))
    dy=root(PI*ax//(8*ay))
    srts=[root(i*U) for i in range(S+1)]
    grid=[[0]*256 for _ in range(S+2)]
    imag=[[0]*256 for _ in range(S+2)]
    for v in range(-(R*U//dy),R*U//dy+1):
        y=v*dy
        for u in range(R*U//dx+1):
            if u==v==0: continue
            x=u*dx
            q2=(x*x+y*y)>>P
            q=root(q2)
            if q>R*U: continue
            a,k=expneg(q2//2+(q*width>>P))
            a=a*U//(M*q)
            b=0
            i=(v%16)*16+(u%16)
            # last row is the derivative of the s=0 amplitude in aspect
            deriv=(a*(x*x-y*y)*(U+q2+(q*width>>P))*ay)//((2*ax*q2*U*U)<<k)
            grid[-1][i]+=deriv
            if u: grid[-1][(v%16)*16+((-u)%16)]+=deriv
            for s in range(S+1):
                if s:
                    a,b=(a*y+b*x)//srts[s],(-a*x+b*y)//srts[s]
                    sh=max(abs(a),abs(b)).bit_length()-P
                    if sh>0:
                        a >>= sh
                        b >>= sh
                        k -= sh
                if k>P and s*U>q2: break
                check(k>=0,"oscillator scaling")
                grid[s][i]+=a>>k
                if u:
                    j=(v%16)*16+((-u)%16)
                    grid[s][j]+=a>>k
                    imag[s][i]+=b>>k
                    imag[s][j]-=b>>k
    out=[]
    for h,z in zip(grid,imag):
        A=[]
        for v in range(16):
            r=v*16
            for t in range(16):
                A.append(sum(h[r+j]*COS[j*t%16]-z[r+j]*SIN[j*t%16] for j in range(16))>>P)
        sign_s=(-1)**len(out) if len(out)<=S else 1
        A=[(A[16*i+j]+sign_s*A[16*(-i%16)+(-j%16)])//2 for i in range(16) for j in range(16)]
        if sign_s<0:
            for k in range(256):
                j=16*(-(k//16)%16)+(-k%16)
                if k<=j: A[j]=-A[k]
        out.append([A[16*i+j]-A[16*j+i] for i in range(16) for j in range(16)])
    return out[:-1],out[-1]

def bits(n):
    return [i for i in range(M) if n>>i&1]

def sign(n,i):
    return 1-2*((n&((1<<i)-1)).bit_count()%2)

def moves(states,one=False):
    idx={} if one else {n:i for i,n in enumerate(states)}
    tr=[]
    for j,n in enumerate(states):
        for a,b in combinations(bits(n),2):
            m=n^(1<<a)^(1<<b)
            t=-sign(n,a)*sign(n,b)
            for d in bits(FULL^m):
                c=(a+b-d)%16
                if one:
                    i=idx.setdefault((m|(1<<d),c),len(idx))
                    s=t*sign(m,d)
                else:
                    if c>=d or m>>c&1: continue
                    i=idx[m|(1<<c)|(1<<d)]
                    s=t*sign(m,d)*sign(m,c)
                tr.append((i,j,16*((c-a)%16)+(c-b)%16,s))
    return tr,len(idx)

def dense(tr,n,A):
    H=[[0]*n for i in range(n)]
    for i,j,k,s in tr: H[i][j]+=s*A[k]
    check(all(H[i][j]==H[j][i] for i in range(n) for j in range(i)),"Hermiticity")
    return H

def orbits(states,par):
    idx={m:i for i,m in enumerate(states)}
    B=[]
    for i,n in enumerate(states):
        j=idx[((n&255)<<8)+(n>>8)]
        t=par*(-1)**((n&255).bit_count())
        if i<j: B.append([(i,e),(j,t*e)])
        elif i==j and t==1: B.append([(i,U)])
    return B

def restrict(H,B):
    return [[sum(a*b*H[i][j] for i,a in r for j,b in s)>>(2*P) for r in B] for s in B]

def lift(x,B,n):
    y=[0]*n
    for v,r in zip(x,B):
        for i,a in r: y[i]=v*a>>P
    return y

def sparse(H):
    return [[(j,a) for j,a in enumerate(r) if a] for r in H]

def act(H,x):
    return [sum(a*x[j] for j,a in r)>>P for r in H]

def rayleigh(H,x):
    return dot(x,act(H,x))*U//dot(x,x)

def guess(A):
    # Lanczos and a conjugate-gradient residual correction generate
    # a trial vector only. Neither convergence history is trusted.
    n=len(A)
    a=[]; b=[0]; vs=[]
    z=[0]*n
    x=normalize([((i+1)**5%173-86)*U for i in range(n)])
    for _ in range(95):
        vs.append(x)
        y=[h-(b[-1]*v>>P) for h,v in zip(act(A,x),z)]
        a.append(dot(x,y))
        y=[h-(a[-1]*v>>P) for h,v in zip(y,x)]
        b.append(isqrt(sum(t*t for t in y)))
        z,x=x,normalize(y)
    lo,hi=-16*U,16*U
    while hi-lo>1:
        f=(lo+hi)//2
        t=U
        for ai,bi in zip(a,b):
            t=ai-f-bi*bi//t
            if t<=0: break
        if t<=0: hi=f
        else: lo=f
    t=U
    diag=[]
    for ai,bi in zip(a,b):
        t=ai-lo-bi*bi//t
        diag.append(t)
    z=[0]*n
    t=U
    for i in reversed(range(len(a))):
        z=[h+t*v for h,v in zip(z,vs[i])]
        if i: t=-t*b[i]//diag[i-1]
    g=normalize(z)
    f=rayleigh(A,g)
    r=[(f*v>>P)-a for a,v in zip(act(A,g),g)]
    m=isqrt(sum(t*t for t in r))
    r=normalize(r)
    d=r[:]
    y=[0]*n
    for _ in range(60):
        h=dot(g,d)
        v=[t+((h*u-f*w)>>P) for t,u,w in zip(act(A,d),g,d)]
        rr=dot(r,r)
        if rr<U//10**40: break
        step=rr*U//dot(d,v)
        y=[z+(step*t>>P) for z,t in zip(y,d)]
        r=[z-(step*t>>P) for z,t in zip(r,v)]
        beta=dot(r,r)*U//rr
        d=[z+(beta*t>>P) for z,t in zip(r,d)]
    g=normalize([z+(m*t>>P) for z,t in zip(g,y)])
    return rayleigh(A,g),g

def one_shifts(tab,states,vecs):
    tr,n=moves(states,True)
    out=[]
    for g in vecs:
        rows=[{} for i in range(n)]
        for i,j,k,s in tr:
            if k//16>k%16:
                k=(k%16)*16+k//16
                s=-s
            r=rows[i]
            r[k]=r.get(k,0)+s*g[j]
        rows=[list(r.items()) for r in rows if r]
        ans=[]
        for s in range(1,L+1):
            A=tab[s]
            y=[sum(a*A[j] for j,a in r)>>P for r in rows]
            ans.append(-dot(y,y)//(s<<s))
        out.append(ans)
    return out

def double_shifts(tab,tr,gs):
    # Pair contractions grouped by their two displacements
    coeff=[0]*256
    g,h=gs
    for i,j,k,t in tr:
        coeff[k]+=t*(g[i]*g[j]-h[i]*h[j])
    shifts=[]
    for s in range(2,len(tab)):
        A=tab[s]
        total=0
        for v in range(16):
            for t in range(v):
                x=sum(A[(j+v)%16*16+(j+t)%16]*A[j*16+(j+v+t)%16] for j in range(16))
                total+=x*(coeff[16*v+t]-coeff[16*t+v])
        shifts.append((-total*((1<<(s-1))-1))//(s<<(s+3*P)))
    return shifts

def probe(states,r):
    return [[sum(a[r*j%M] for j in bits(n)) for n in states] for a in (COS,SIN)]

def coupling(states,g,h,r):
    return sum(dot(h,[a*b>>P for a,b in zip(x,g)])**2 for x in probe(states,r))>>P

centers=[(1229674001743813084623346247525682771,U),(1298324451766600870723895648406049855,0)]

def positive(H,cut,g=None):
    # Symmetric elimination with integer floors. Lower triangle only.
    n=len(H)
    A=[[v>>80 for v in row] for row in H]
    for i in range(n):
        A[i][i]-=cut>>80
        if g:
            for j in range(i+1):
                A[i][j]+=(g[i]*g[j])>>(P+80)
    for k in range(n):
        d=A[k][k]
        check(d>0,"inertia")
        for i in range(k+1,n):
            a=A[i]
            v=a[k]
            if v:
                for j in range(k+1,i+1):
                    a[j]-=v*A[j][k]//d

def checkpoint(x,w):
    den=10**36
    print("w =",w//U,"  a0 =",str(x)[0]+"."+str(x)[1:],"  root radius 1e-30",flush=True)
    tab,dtab=tables(x,den,w,S,R)
    gs=[]; fs=[]; slopes=[]
    for K in (1,0):
        states=[n for n in range(FULL+1) if n.bit_count()==6 and sum(bits(n))%M==K]
        tr,n=moves(states)
        H=dense(tr,n,tab[0])
        if K:
            Hp=sparse(dense(tr,n,dtab))
            masks,edges=states,tr
        for par in (1,-1):
            B=orbits(states,par)
            D=restrict(H,B)
            if K:
                A=sparse(D)
                f,g=guess(A)
                trial(A,f,g)
                if w and par==1:
                    reject('wrong eigenvalue',trial,A,f+U//10**5,g)
                    reject('omitted deflation',positive,D,f+U//1000)
                    reject('doubled vector',trial,A,f,[2*t for t in g])
                positive(D,f+U//1000,g)
                gs.append(lift(g,B,n))
                fs.append(f)
                slopes.append(rayleigh(Hp,gs[-1]))
            else:
                positive(D,fs[0]+U//1000)
    check(abs(fs[0]-fs[1])<U//10**32,'crossing')
    sl=slopes[0]-slopes[1]
    print("  all four reduced blocks certified, separation > 0.00099",flush=True)
    slope=box(sl)
    check(F(-28,1000)<slope[0]<slope[1]<F(-26,1000),'transversality')
    show("aspect slope",slope,10)
    wc=[]
    for r in (1,3,5,7):
        c=coupling(masks,*gs,r)
        a,k=expneg(PI*r*r*den//(16*x))
        wc.append(box(c*a>>(k+P)))
        show("physical density weight r="+str(r),wc[-1],9)
    contrast(wc)
    if w:
        reject('exchanged density probes',contrast,[wc[1],wc[0],*wc[2:]])
        bad=tab[0].copy()
        bad[30]+=U
        reject('nonreciprocal pair entry',dense,edges,len(masks),bad)
    d=double_shifts(tab,edges,gs)
    hd=[]
    for st in (masks,[FULL^m for m in masks]):
        a,b=one_shifts(tab,st,gs)
        hd.append([i-j for i,j in zip(a,b)])
    report(slope,w,d,*hd)
    if w:
        reject('PH copy of single-excitation sector',split_test,hd[0],hd[0])
        reject('omit single virtual s=1',split_test,[0]+hd[0][1:],[0]+hd[1][1:])
        reject('reverse resolvent sign',split_test,[-i for i in hd[0]],[-i for i in hd[1]])
        direct=direct_second(tab[2],[FULL^m for m in masks],gs)
        reject('halve all double amplitudes',double_test,[i//4 for i in d],direct)
        double_test(d,direct)

def trial(A,f,g):
    check(abs(dot(g,g)-U)<U//10**40,'norm')
    check(max(abs(a-(b*f>>P)) for a,b in zip(act(A,g),g))<U//10**38,'residual')

def contrast(weights):
    check(weights[0][0]>F(17,100) and weights[1][0]>7*weights[0][1]
          and max(i[1] for i in weights[2:])<F(1,5000),'wavevector contrast')

def split_test(h6,h10):
    check(sum(h6)<0<sum(h10) and h6[0]<0<h10[0],'PH and s=1 signs')

def direct_second(A,masks,gs):
    # Check PH transfer and normalization on actual N=10 determinants:
    # both particles in level one, c<d, amplitude sqrt(2)/2, cost 2.
    norms=[]
    for g in gs:
        rows={}
        for n,t in zip(masks,g):
            for a,b in combinations(bits(n),2):
                m=n^(1<<a)^(1<<b)
                coeff=-t*sign(n,a)*sign(n,b)
                for c in range(M):
                    d=(a+b-c)%M
                    if c<d:
                        key=(m,c,d)
                        rows[key]=rows.get(key,0)+coeff*A[(c-a)%M*M+(c-b)%M]
        norms.append(sum(x*x for x in rows.values()))
    return (norms[1]-norms[0])//(4*U**3)

def double_test(d,direct):
    check(abs(d[0]-direct)<U//10**20,'direct two-particle contraction')

def reject(name,test,*args):
    try:
        test(*args)
    except ArithmeticError as exc:
        print("  rejected",name,"("+str(exc)+")")
    else:
        raise AssertionError("mutation escaped: "+name)

EPS=F(1,10**13)
def box(a,r=EPS):
    return F(a,U)-r,F(a,U)+r

def show(label,v,n=8):
    a,b=v
    def fixed(t):
        return ('-' if t<0 else '')+str(abs(t)//10**n)+'.'+str(abs(t)%10**n).zfill(n)
    print("  "+label+" ["+fixed(a*10**n//1)+", "+fixed(-(-b*10**n//1))+"]")

def scaled(v,positive):
    a,b=positive
    check(0<a<=b,'interval denominator')
    values=[x/y for x in v for y in positive]
    return min(values),max(values)

def ratio(s,t):
    # h_2 = 2/t. Conditioned binomial mass with one or two indices equal to 2.
    if s==2: return F(1)
    if s==4: return (4+3*t)/7
    mass=F(s*(s-1),2**s-2)
    return 1+mass*(s*t/((s-2)*t+2)-1)

def report(slope,w,d,h6,h10):
    split_test(h6,h10)
    tail=F(1,10**15) if w else F(8,100000)
    stail=F(1,10**15)
    den=(-slope[1],-slope[0])
    show("double, s=2..900",box(sum(d),len(d)*EPS),10)
    show("5/8 minus 3/8, harmonic fan",box(sum(h10)-sum(h6),2*(L*EPS+stail)),9)
    for name,h,sg in (("3/8",h6,-1),("5/8",h10,1)):
        show(name+" single s=1",box(h[0]),10)
        show(name+" single all",box(sum(h),len(h)*EPS+stail),10)
        total=box(sum(h)+sum(d),(len(h)+len(d))*EPS+tail+stail)
        show(name+" harmonic gap slope",total)
        show(name+" harmonic root slope",scaled(total,den))
        stable=F(sg*(h[0]+d[0]),U)-2*EPS-3*(
           F(sum(map(abs,h[1:]))+sum(map(abs,d[1:])),U)+(L+S)*EPS+tail+stail)
        check(stable>0,'fan lower bound')
        print("  "+name+" signed margin for gaps >= n/3 exceeds",stable*10**6//1,"micro-units")
        # Upper bound on dB/dt, using absolute values except for d_3 and d_4
        upper=F(h[1],U)+EPS+max(0,F(d[1],U)+EPS)*F(2,3)+(F(d[2],U)+EPS)*F(3,7)
        upper+=F(2,5)*(F(sum(map(abs,d[3:])),U)+S*EPS)+F(2,S+1)*tail
        check(upper<0,'isolated-level monotonicity')
        print("  "+name+" isolated-level derivative below", -(-upper*10**6//1),"micro-units")
        if sg==1:
            def test(t):
                t=F(t)
                b=F(sum(h)+(t-1)*h[1],U)
                r=(L+t)*EPS+stail
                for s,x in enumerate(d,2):
                    m=ratio(s,t)
                    b+=m*F(x,U)
                    r+=m*EPS
                r+=F(S+1,S-1)*tail
                return b-r,b+r
            lo,hi=(17,19) if w else (22,27)
            for t in (lo,hi):
                v=test(t)
                show("5/8 gap slope at t="+str(t),v)
                check(v[0]>0 if t==lo else v[1]<0,"isolated level crossing")

def constants():
    # Machin identity with alternating-series remainders
    def atan(m):
        t=sum(F((-1)**j,(2*j+1)*m**(2*j+1)) for j in range(60))
        return t,t+F(1,121*m**121)
    a,b=atan(5)
    c,d=atan(239)
    check(PI<=U*(16*a-4*d)<U*(16*b-4*c)<PI+1,'pi floor')
    check((P,R,L,S)==(168,43,72,900),'certificate parameters')
    check(F(2719,1000)**276*F(625,901)**901 < F(4,10**12)**2,'Poisson upper')
    check(F(2718,1000)**(-864)*F(1764,900)**900 < F(1,10**55)**2,'Poisson lower')
    check(50*F(4,10**12)+53*F(1000,2718)**25<F(1,10**8),'smooth norm')
    check(F(2*45**2*25,2**L)<F(1,10**15),'single tail')
    check(F(15,901*10**16)<F(1,10**15),'soft double tail')
    check(3*(F(44,175)+F(1,10**4))/11<F(69,1000),'contact norm')
    check((F(263,1000)+F(4,10**8))**2/901 < F(8,10**5),'bare double tail')

if __name__=='__main__':
    constants()
    print("PC-11143 | M=16 | fixed point 168 bits | all-LL enclosures")
    for x,w in centers:
        checkpoint(x,w)
    print("PASS | two interactions | nine negative controls rejected")
