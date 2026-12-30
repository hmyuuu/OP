#!/usr/bin/env python3
"""PC-008015. Integer enclosures. No inputs, network, subprocesses or threads."""
from fractions import Fraction as F
from math import comb, factorial, isqrt
from itertools import combinations_with_replacement as multisets
from functools import lru_cache

Q = 1 << 256

def check(test, why):
    if not test:
        raise ArithmeticError(why)

def ceil(a,b):
    return -((-a)//b)

class I:
    __slots__ = ('l','h')
    def __init__(self,l,h):
        self.l,self.h=l,h
    def __add__(self,o):
        if type(o) is int:
            return I(self.l+Q*o,self.h+Q*o)
        return I(self.l+o.l,self.h+o.h)
    __radd__=__add__
    def __neg__(self):
        return I(-self.h,-self.l)
    def __sub__(self,o):
        return self+(-o)
    def __rsub__(self,o):
        return -self+o
    def __mul__(self,o):
        if type(o) is int:
            if o<0: return (-self)*(-o)
            return I(self.l*o,self.h*o)
        v=(self.l*o.l,self.l*o.h,self.h*o.l,self.h*o.h)
        return I(min(v)//Q,ceil(max(v),Q))
    __rmul__=__mul__
    def __truediv__(self,o):
        if type(o) is int:
            check(o>0,'bad integer divisor')
            return I(self.l//o,ceil(self.h,o))
        if o.h<0: return (-self)/(-o)
        check(o.l>0,'zero in divisor')
        return self*I(Q*Q//o.h,ceil(Q*Q,o.l))
    def sqrt(self):
        check(self.h>=0,'negative upper squared norm')
        return I(isqrt(max(0,self.l)*Q),isqrt(self.h*Q)+1)
    def mid(self):
        return (self.l+self.h)//2
    def widen(self,e):
        return I(self.l-e,self.h+e)

def point(t):
    return I(t,t)

def iv(x):
    x=F(x)
    return I(x.numerator*Q//x.denominator,ceil(x.numerator*Q,x.denominator))

def root(x):
    a=isqrt(x.numerator*Q*Q//x.denominator)
    return I(a,a+1)

def fmt(v,places=9):
    p=10**places
    def part(x):
        return ('-' if x<0 else '')+str(abs(x)//p)+'.'+str(abs(x)%p).zfill(places)
    l,h=v.l*p//Q,ceil(v.h*p,Q)
    check(h-l<=2,'wide result')
    return '['+part(l)+','+part(h)+']'

def dot(u,v):
    return sum((a*b for a,b in zip(u,v)),point(0))

def matvec(M,u):
    return [dot(row,u) for row in M]

def norm(u):
    return dot(u,u).sqrt()

def logsmall(x):
    # log(x) = 2 atanh((x-1)/(x+1)).
    z=(x-1)/(x+1)
    check(3*max(-z.l,z.h)<=Q+10,'log range')
    z2=z*z
    t=z
    a=point(0)
    for j in range(90):
        a+=t/(2*j+1)
        t=t*z2
    check(4*Q*100**181<299**181,'log remainder')
    return (a*2).widen(1)

def logpos(x):
    check(x.l>0,'log of nonpositive interval')
    k=x.mid().bit_length()-Q.bit_length()
    y=x/(1<<k) if k>=0 else x*(1<<-k)
    return logsmall(y)+k*logsmall(iv(2))

@lru_cache(None)
def basis(n,d,K):
    return [tuple(s.count(j) for j in range(d+1)) for s in multisets(range(d+1),n) if sum(s)==K]

@lru_cache(None)
def beta(p,q,t):
    # Integral from 0 to t of x^p (1-x)^q, also for q negative at the half cut.
    if q<0:
        check(p+q>=0 and t==F(1,2),'unexpected negative moment')
        # The only negative power used here is -1 for j=D+1.
        check(q==-1,'power')
        return logsmall(iv(2))-iv(sum(t**r/r for r in range(1,p+1)))
    return sum((-1)**i*comb(q,i)*t**(p+i+1)/(p+i+1) for i in range(q+1))

def contact(n,D,K,cap,mutation=''):
    d=K if cap else D
    t=F(1,2) if cap else F(1)
    states=basis(n,d,K)
    index={s:i for i,s in enumerate(states)}
    B=[beta(j,D-j,t) for j in range(d+1)]
    C=[beta(l,2*D-l,t) - (2*beta(l+1,2*D-l,t) if cap and mutation!='flat' else 0)
       for l in range(2*d+1) if l<=K]
    M=[[point(0) for _ in states] for _ in states]
    for col,s in enumerate(states):
        for a,b in multisets([i for i,f in enumerate(s) if f],2):
            u=list(s)
            num=u[a]
            u[a]-=1
            num*=u[b]
            u[b]-=1
            if not num: continue
            l=a+b
            for c in range(max(0,l-d),l//2+1):
                e=l-c
                v=u.copy()
                v[c]+=1
                val=num*v[c]
                v[e]+=1
                val*=v[e]
                row=index[tuple(v)]
                factor=(1 if a==b or mutation=='orders' else 2)*(1 if c==e else 2)
                prod=B[a]*B[b]*B[c]*B[e] if all(type(B[j])==F for j in (a,b,c,e)) else None
                if prod is None:
                    den=iv(1)
                    for j in (a,b,c,e):
                        den*=B[j] if isinstance(B[j],I) else iv(B[j])
                    term=iv(C[l]*factor/2)*(iv(val)/den).sqrt()
                else:
                    term=root((C[l]*factor/2)**2*val/prod)
                M[row][col]+=term
    return states,M

# Midpoint calculations below ONLY propose vectors and separators.
# Exact acceptance is by interval residuals and inertia on the original matrices.
def ld(A,x):
    n=len(A)
    L=[[0]*n for _ in range(n)]
    d=[]
    for i in range(n):
        u=L[i]
        v=[]
        for j in range(i):
            y=A[i][j]-sum(a*b for a,b in zip(v,L[j]))//Q
            u[j]=(Q*y)//d[j]
            v.append(y)
        z=A[i][i]-x-sum(a*b for a,b in zip(v,u))//Q
        d.append(z if z else 1)
    return L,d

def iterate(A,shift):
    L,d=ld(A,shift)
    n=len(A)
    u=[Q*(j+2)**2 for j in range(n)]
    for _ in range(15):
        for j in range(n):
            u[j]-=sum(L[j][i]*u[i] for i in range(j))//Q
        u=[x*Q//b for x,b in zip(u,d)]
        for i in reversed(range(n)):
            u[i]-=sum(L[j][i]*u[j] for j in range(i+1,n))//Q
        b=max(map(abs,u))
        u=[x*Q//b for x in u]
    return u

def seed(A,j,bits):
    b=max(sum(map(abs,row)) for row in A)+1
    lo,hi=-b,b
    for _ in range(bits):
        x=(lo+hi)//2
        if sum(t<0 for t in ld(A,x)[1])>j: hi=x
        else: lo=x
    return (lo+hi)//2

def inertia(M,x):
    n=len(M)
    a=[row[:i+1] for i,row in enumerate(M)]
    neg=0
    for k in range(n):
        z=a[k][k]-point(x)
        check(z.l>0 or z.h<0,'inertia unresolved')
        neg+=z.h<0
        for i in range(k+1,n):
            if a[i][k].l==a[i][k].h==0: continue
            w=a[i][k]/z
            for j in range(k+1,i+1):
                a[i][j]-=w*a[j][k]
    return neg

def certify(M,r,shifts=None,mutation=''):
    A=[[v.mid() for v in row] for row in M]
    n=len(A)
    check(n>=r,'dimension')
    if shifts is None:
        shifts=[seed(A,j,21 if n>50 else 37) for j in range(min(n,r+1))]
    fences=[(a+b)//2 for a,b in zip(shifts,shifts[1:])]
    for j,x in enumerate(fences):
        check(inertia(M,x)==j+1,'wrong inertia')
    out=[]
    for j in range(r):
        w=iterate(A,shifts[j])
        if mutation=='vector': w[0]+=Q
        v=list(map(point,w))
        size=norm(v)
        v=[u/size for u in v]
        y=matvec(M,v)
        e=point(dot(v,y).mid())
        rad=norm([a-b*e for a,b in zip(y,v)]).h
        sep=min(([e.l-fences[j-1]] if j else [])+([fences[j]-e.l] if j<len(fences) else []))
        check(rad*10**16<sep,'uncertified eigenpair')
        err=ceil(2*rad*Q,sep)
        out.append((e.widen(rad),[a.widen(err) for a in v]))
    return out

def spin_test(N,D,S,v):
    R={}
    for s,x in zip(S,v):
        for j in range(1,D+1):
            if not s[j]:continue
            t=list(s)
            t[j]-=1
            t[j-1]+=1
            k=tuple(t)
            R[k]=R.get(k,point(0))+root(F(s[j]*t[j-1]*j*(D-j+1)))*x
    check(norm(list(R.values())).h<Q,'not certified singlet')

def schmidt(N,S,v,K,A,mutation=''):
    n=N//2
    D=N-2
    idx=dict(zip(S,v))
    t=F(1,2)
    p=[beta(j,D-j,t)/beta(j,D-j,F(1)) for j in range(D+1)]
    if mutation=='swap': p=p[::-1]
    def pad(a):
        return (a+(0,)*(D+1))[:D+1]
    B=basis(N-n,D,N*D//2-K)
    def entry(a,b):
        if any(a[D+1:]): return point(0)
        a=pad(a)
        w=F(1)
        for i,(x,y) in enumerate(zip(a,b)):
            w*=(1 if mutation=='split' else comb(x+y,x))*p[i]**x*(1-p[i])**y
        return root(w)*idx[tuple(x+y for x,y in zip(a,b))]
    C=[[entry(a,b) for b in B] for a in A]
    return [[-dot(u,w) for w in C] for u in C]

def observables(E,W,H):
    e=[-x for x,v in E]
    b=[x for x,v in W]
    L=[logpos(e[0]/x) for x in e[1:]]
    fid=dot(E[0][1],W[0][1])
    v=E[0][1]
    excess=(dot(v,matvec(H,v))-b[0])/(b[1]-b[0])
    return [e[0],L[0]/L[1],(b[1]-b[0])/(b[2]-b[0]),fid*fid,excess]


def algebra():
    # Independent small checks for the fusion arithmetic.
    def edge(n): return (n-1)**2//2
    def a(k): return (k-1)*(k-2)//2 if k else 0
    count=0
    for n in range(2,201):
        check(a(n)<=edge(n),'unsaturated case')
        for k in range(2,n):
            q,r=divmod(n,k)
            d=q*a(k)+a(r)+k*k*comb(q,2)+k*q*r
            check(d<=edge(n),'collapse case')
            free=8*q-(0 if r else 4)
            check(q>=2 or r>0,'grid reserves')
            # For t=8q, h=4q, l=4. The two reserve conventions differ.
            check(free-4*q+1>=2*q,'grid degree count')
            count+=1
    print('Fusion budget through n=200:',count,'saturated cases')
    # Local patch constants, R=4, exp(4)>sum of first 9 terms.
    e4=sum(F(4**i,factorial(i)) for i in range(9))
    check(3-F(7)/e4>F(14,5),'patch margin')
    # Integral of x^i exp(-2x) on [0,4] is i!/2^(i+1)
    # times one minus the first i+1 Poisson(8) probabilities.
    for i in range(3):
        tail=1-sum(F(8**j,factorial(j)) for j in range(i+1))/e4**2
        check(F(factorial(i),2**(i+1))*tail>F(1,5),'contact moment')
    check(2*(1-13/e4)>1,'second orbital')
    check(5*F(11,10)**2<7 and 5*F(11,10)**2/4<2,'channel bounds')
    check((root(F(7))+iv(F(11,5))*root(F(2))).h<6*Q,'cross term')
    b=F(1,100000)
    check(768*b<F(39,100) and 36*240*b<(F(39,100)-768*b)**2,'contact margin')
    print('Patch constants and contact lower bound arithmetic: PASS')
    # Beta on the hemisphere vs the binomial tail. BW moments must be positive.
    count=0
    for D in range(2,25):
        for j in range(D+1):
            t=F(1,2)
            val=beta(j,D-j,t)/beta(j,D-j,F(1))
            tail=F(sum(comb(D+1,r) for r in range(j+1,D+2)),2**(D+1))
            check(val==tail,'cap probability')
            check(beta(j,2*D-j,t)>2*beta(j+1,2*D-j,t),'contact sign')
            count+=1
    print('Independent binomial and beta checks:',count)

def assert_window(x,lo,hi,why):
    check(x.l>iv(lo).h and x.h<iv(hi).l,why)

def reject(name,fn):
    try:
        fn()
    except ArithmeticError as e:
        print('REJECT',name,'-',str(e))
    else:
        raise ArithmeticError('mutation survived: '+name)

def main():
    print('PC-008015 | integer interval certificate | precision 256 fractional bits')
    algebra()
    print('Sector columns: K dim lambda1 rEH rBW F1 excess mean3')
    controls=[]
    for N,guess in [(6,[107143191,130952349]),(8,[194499007,218894435])]:
        D=N-2
        n=N//2
        S,M=contact(N,D,N*D//2,False)
        g,v=certify(M,1,[x*Q//10**7 for x in guess])[0]
        spin_test(N,D,S,v)
        print('N',N,'M=0 dim',len(S),'unique singlet ground energy',fmt(g))
        for K in ([3,4] if N==6 else [4,5,6,7]):
            a,H=contact(n,D,K,True)
            R=schmidt(N,S,v,K,a)
            E=certify(R,3)
            W=certify(H,3)
            z=observables(E,W,H)
            B=sum((dot(u,w)*dot(u,w) for _,u in E for _,w in W),point(0))/3
            check(z[1].h+Q//25<z[2].l or z[2].h+Q//25<z[1].l,'ratio separation')
            check(z[3].h<97*Q//100 and z[4].l>Q//25,'state separation')
            print(K,len(a),*[fmt(x) for x in z+[B]])
            if K>D:
                leakage=sum((x*x for s,x in zip(a,W[0][1]) if any(s[D+1:])),point(0))
                check(leakage.l>0,'expected extended-band weight')
                print('  BW1 probability outside physical band',fmt(leakage))
            if N==8 and K==6:
                def tests(a=a,H=H,R=R,E=E,W=W,S=S,v=v):
                    def test_contact(mut):
                        _,J=contact(4,6,6,True,mut)
                        check(all(J[i][j].l<=J[j][i].h for i in range(len(J)) for j in range(len(J))),'broken symmetry')
                        val=observables(E,certify(J,3),J)
                        assert_window(val[2],F(73417,100000),F(73418,100000),'BW ratio outside certificate')
                    def test_cut(mut):
                        R1=schmidt(8,S,v,6,a,mut)
                        lam=-certify(R1,1)[0][0]
                        assert_window(lam,F(7925,100000),F(7926,100000),'Schmidt weight outside certificate')
                    reject('omit BW weight',lambda: test_contact('flat'))
                    reject('drop ordered annihilations',lambda: test_contact('orders'))
                    reject('omit boson splitting factors',lambda: test_cut('split'))
                    reject('exchange the two cap probabilities',lambda: test_cut('swap'))
                    reject('perturb BW vector',lambda: certify(H,1,mutation='vector'))
                    reject('put both spectral seeds below zero',lambda: certify(H,1,[-2*Q,-Q]))
                controls.append(tests)
    for test in controls: test()
    print('PASS | 6 sectors | 6 mutations rejected | analytic limits require proof.md')

if __name__=='__main__':
    main()
