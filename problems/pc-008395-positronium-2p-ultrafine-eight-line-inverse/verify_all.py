#!/usr/bin/env python3
"""PC-8395. Offline certificates for static crossed-field spectral inversion.
All data below are synthetic. MHz units. No third-party dependencies.
"""
from fractions import Fraction as Q
from math import isqrt, factorial, comb, prod
from itertools import permutations
from functools import lru_cache

def require(condition, message):
    if not condition:
        raise ValueError(message)

def number(x, digits=6):
    x = Q(x)
    n = round(abs(x) * 10**digits)
    return ('-' if x < 0 and n else '') + str(n//10**digits) + '.' + str(n%10**digits).zfill(digits)

# Fixed-denominator closed intervals. All endpoints, including square roots,
# are rounded outwards. Textual decimal displays never feed back into a check.
SCALE = 10**25

class I:
    __slots__ = ('lo','hi')

    def __init__(self, x=0, y=None):
        if isinstance(x, I):
            self.lo, self.hi = x.lo,x.hi
        else:
            a = Q(x)*SCALE
            b = a if y is None else Q(y)*SCALE
            require(a <= b, 'interval order')
            self.lo, self.hi = a//1,-(-b//1)

    @staticmethod
    def raw(l,h):
        out = object.__new__(I)
        out.lo,out.hi = l,h
        return out

    def __neg__(self):
        return I.raw(-self.hi,-self.lo)

    def __add__(self,b):
        if isinstance(b,Jet): return NotImplemented
        b = iv(b)
        return I.raw(self.lo+b.lo,self.hi+b.hi)

    __radd__ = __add__

    def __sub__(self,b):
        return self+(-b)

    def __rsub__(self,b):
        return (-self)+b

    def __mul__(self,b):
        if isinstance(b,Jet): return NotImplemented
        b = iv(b)
        ll,lh,hl,hh = self.lo*b.lo,self.lo*b.hi,self.hi*b.lo,self.hi*b.hi
        return I.raw(min(ll,lh,hl,hh)//SCALE,-(-max(ll,lh,hl,hh)//SCALE))

    __rmul__ = __mul__

    def recip(self):
        require(self.lo*self.hi>0,'interval division by zero')
        return I.raw(SCALE**2//self.hi,-(-SCALE**2//self.lo))

    def __truediv__(self,b):
        if isinstance(b,Jet): return NotImplemented
        return self*iv(b).recip()

    def __rtruediv__(self,b):
        return b*self.recip()

    def __pow__(self,n):
        require(n==2, 'only squares supported')
        a,b = self.lo**2,self.hi**2
        return I.raw((0 if self.lo<=0<=self.hi else min(a,b)//SCALE),
                     -(-max(a,b)//SCALE))

    def sqrt(self):
        require(self.lo>0,'positive square root required')
        return I.raw(isqrt(self.lo*SCALE),1+isqrt(self.hi*SCALE))

    def mid(self): return Q(self.lo+self.hi,2*SCALE)
    def mag(self): return Q(max(-self.lo,self.hi),SCALE)
    def lower(self): return Q(self.lo,SCALE)
    def upper(self): return Q(self.hi,SCALE)
    def has(self,x): return self.lower()<=x<=self.upper()
    def inside(self,l,h): return Q(l)<self.lower() and self.upper()<Q(h)
    def __repr__(self):
        return '['+number(self.lower(),9)+', '+number(self.upper(),9)+']'

def iv(x): return x if isinstance(x,I) else I(x)
def box(x,e): return I(Q(x)-Q(e),Q(x)+Q(e))

class Jet:
    """First derivatives by interval forward accumulation."""
    __slots__ = ('v','g')
    def __init__(self,v,g):
        self.v,self.g = iv(v),g

    def __neg__(self):
        return Jet(-self.v,[-x for x in self.g])

    def __add__(self,b):
        if isinstance(b,Jet):
            return Jet(self.v+b.v,[x+y for x,y in zip(self.g,b.g)])
        return Jet(self.v+b,self.g)
    __radd__ = __add__
    def __sub__(self,b): return self+(-b)
    def __rsub__(self,b): return (-self)+b
    def __mul__(self,b):
        if isinstance(b,Jet):
            return Jet(self.v*b.v,[x*b.v+self.v*y for x,y in zip(self.g,b.g)])
        return Jet(self.v*b,[x*b for x in self.g])
    __rmul__ = __mul__
    def recip(self):
        val = self.v.recip()
        return Jet(val,[-x*(val**2) for x in self.g])
    def __truediv__(self,b):
        return self*(b.recip() if isinstance(b,Jet) else iv(b).recip())
    def __rtruediv__(self,b): return self.recip()*b
    def __pow__(self,n):
        require(n==2, 'only squares supported')
        return Jet(self.v**2,[2*self.v*x for x in self.g])
    def sqrt(self):
        val = self.v.sqrt()
        return Jet(val,[x/(2*val) for x in self.g])

def jets(values):
    return [Jet(x,[I(int(i==j)) for j in range(len(values))]) for i,x in enumerate(values)]

# Independent forward calculation. Direct Cartesian Hamiltonian with the
# bare triplet S as frequency origin. Order is stated in proof.md.
def matrices(target=Q('0.074'),k1=Q('1120.0112'),k2=Q(1120),
             k0=Q('1119.9888'),f=Q(80),d=Q('0.002'),levels=None):
    a,b,c = Q(18498),Q(13012),Q(8627)
    s = (a+3*b+5*c)/9-target
    if levels is not None: a,b,c,s=levels
    w,v = (b+c)/2,(b-c)/2
    t,u = (k2+k1)/2,(k2-k1)/2
    p,q = (k0-k2)/3,(k0+2*k2)/3
    L = (a-c)/3
    B = [[w,-v,t],[-v,w+d,u],[t,u,s]]
    D = [[w,-v,f],[-v,w,0],[f,0,0]]
    C = [[c+L,L,L,p,f],[L,c+L,L,p,0],[L,L,c+L+d,q,0],
         [p,p,q,s+d,0],[f,0,0,0,0]]
    return B,D,C

@lru_cache(None)
def terms(n):
    return [(p,(-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n)))
            for p in permutations(range(n))]

def det(M):
    total=0
    for p,sgn in terms(len(M)):
        t=sgn
        for i,j in enumerate(p):
            if not isinstance(M[i][j],I) and M[i][j]==0:
                t=0
                break
            t=t*M[i][j]
        total=total+t
    return total

def shift(M,x):
    return [[x-v if i==j else -v for j,v in enumerate(row)] for i,row in enumerate(M)]

def minor(M,i,j):
    return [row[:j]+row[j+1:] for k,row in enumerate(M) if k!=i]

def isolate(M,brackets):
    # The characteristic polynomial is evaluated via exact rational integer
    # interpolation on n+1 nodes, to avoid a costly determinant per bisection.
    n=len(M)
    coeff=[det(shift(M,Q(i))) for i in range(n+1)]
    for k in range(1,n+1):
        for j in range(n,k-1,-1):
            coeff[j]=(coeff[j]-coeff[j-1])/k
    require(coeff[-1]==1 and len(brackets)==n,'degree')
    def p(x):
        y=coeff[-1]
        for i in reversed(range(n)): y=y*(x-i)+coeff[i]
        return y
    out=[]
    for lo,hi in brackets:
        l,h = Q(lo),Q(hi)
        require(l<h and (not out or out[-1].upper()<l),'separated brackets')
        fl=p(l)
        require(fl*p(h)<0,'characteristic sign')
        for _ in range(62):
            m=(l+h)/2
            if p(m)*fl>0: l=m
            else: h=m
        out.append(I(l,h))
    return out

BRACKETS=(
    [(7000,8800),(9800,11700),(12000,15000)],
    [(-4,0),(8000,9000),(12000,14000)],
    [(-5,0),(7400,8500),(8600,8800),(10500,12400),(17800,19500)])
def forward(**options):
    mats=matrices(**options)
    B,D,C=[isolate(M,b) for M,b in zip(mats,BRACKETS)]
    r=-D[0]
    data=[x+r for x in B+D[1:]+[C[1],C[3],C[4]]]
    return mats,(B,D,C),data,r

def vector(M,x,j):
    # A nonzero column of adj(xI-M), normalized.
    A=shift(M,x)
    col=[(-1)**(i+j)*det(minor(A,j,i)) for i in range(len(M))]
    norm=sum(u**2 for u in col).sqrt()
    return [u/norm for u in col]

def visibility(mats,roots,include_extra=True):
    B,D,C=mats
    X,Y,W=roots
    init=vector(D,Y[0],2)
    vecs=([vector(B,x,1) for x in X]+[vector(D,x,0) for x in Y[1:]]+
          [vector(C,W[i],1) for i in ((1,3,4) if include_extra else (4,))])
    amp=([init[2]*u[1] for u in vecs[:3]]+
         [init[2]*u[0]+init[0]*u[2] for u in vecs[3:5]]+
         [init[2]*u[1]+init[1]*u[4] for u in vecs[5:]])
    strength=[x**2 for x in amp]
    # Bound width-induced shifts of real parts in the stipulated pole model.
    errors=[]
    gaps=[]
    for vec,rr,k in zip([init]+vecs,[Y]+[X]*3+[Y]*2+[W]*3,[0,0,1,2,1,2]+([1,3,4] if include_extra else [4])):
        gap=min(
            ((rr[k]-u)**2).sqrt().lower() for j,u in enumerate(rr) if j!=k)
        pop=Q(0) if rr is X else (vec[-1]**2).upper()
        if rr is W:
            pop=min(pop,(C[0][4]/W[k]).mag()**2)
        variance=(Q(1,10)**2+30**2*pop) if vec is not init else (Q(301,10)**2*((vec[0]**2+vec[1]**2).upper()))
        require(gap>60,'width separation')
        error=variance/(gap-60)
        if rr is W:
            # Separate the far S-like pole in the resolvent estimate.
            f=C[0][4]
            amp=(f/W[k]).mag()
            proj=sum((f/u).mag()**2 for j,u in enumerate(W) if j not in (0,k))
            near2=(Q(1,10)+30*amp*I(proj).sqrt().upper())**2
            far2=(Q(1,10)+30*amp)**2
            fg=(W[k]-W[0]).lower()
            require(fg>=gap,'far gap')
            error=min(error,(near2/(gap-30)+far2/(fg-30))/(1-Q(30)/(gap-30)))
        errors.append(error)
        gaps.append(gap)
    return strength, min(gaps), max(errors[1:])+errors[0]

# Inverse calculation. Inputs are B1,B2,B3,D1,D2,C_low,C_s,C_high,d.
CENTER=list(map(Q,('8391.699990','11109.208157','13325.314749',
                   '8627.987698','13012.862753','8330.587532',
                   '11425.757124','18556.119376','0.002')))
SIX=(0,1,2,3,4,7,8)
def common(r,Y):
    x,y,z,j,k=Y[:5]
    d=Y[-1]
    w=(j+k-r)/2
    v2=w*((k-j)**2-r**2)/(4*(w-r))
    v=v2.sqrt()
    F=r*(w**2-v2)/w
    s=x+y+z-2*w-d
    def p(t): return (t-x)*(t-y)*(t-z)
    def dp(t): return (t-x)*(t-y)+(t-y)*(t-z)+(t-z)*(t-x)
    t=w+d
    N=2*((t-s)*d-v2-dp(t))
    return w,v,F,s,p,N

def c_terms(x,r,c,s,F,d):
    m=x-c
    h=F/(x-r)
    h0=h*m/(2*m-h)
    den=(3*m-h0)/2-d
    eps=(d-h0)/den
    for hval in (m,m-h,m-d):
        vv=hval.v if isinstance(hval,Jet) else hval
        require(vv.lo*vv.hi>0,'C Schur pivots')
    return x-d+(m-d)*eps,x-s-d,den,eps

def six(X):
    # X = r, six centers, d, alpha, beta. Assumed k1/k2=1+alpha,
    # k0/k2=1+beta. All coupling signs on the positive branch.
    r,*Y,alpha,beta=X
    l,d=Y[-2:]
    w,v,F,s,p,N=common(r,Y)
    b,c=w+v,w-v
    U=N/(1+(1+alpha)**2)
    t=w+d
    G=p(t)+(t-s)*v**2+U*(d*alpha**2/2+v*alpha*(2+alpha))/2
    O,n,den,eps=c_terms(l,r,c,s,F,d)
    a=O-U*(1+beta+eps)**2/(3*(n-U/den))
    return G,(a+3*b+5*c)/9-s,(a,b,c,s,F,U)

def eight(X):
    r,a,k0,*Y=X
    d=Y[-1]
    w,v,F,s,p,N=common(r,Y)
    b,c=w+v,w-v
    e=c+d/2
    g=2*v
    H=2*p(e)+(e-s)*d**2/2
    T=H-g*N/2
    V=g**2+d**2
    # Positive root orientation. The other solution would require k1*k2<0.
    sq=(V*(N/2)**2-T**2).sqrt()
    product=(d*T+g*sq)/V
    alt=(d*T-g*sq)/V
    require((product.v if isinstance(product,Jet) else product).lo>0 and
            (alt.v if isinstance(alt,Jet) else alt).hi<0,'coupling branch')
    U=N/2+(g*T-d*sq)/V
    k2=U.sqrt()
    residual=[]
    for x in Y[5:8]:
        O,n,den,eps=c_terms(x,r,c,s,F,d)
        residual.append((O-a)*(n-U/den)-(k0+k2*eps)**2/3)
    return residual,(a+3*b+5*c)/9-s,(a,b,c,s,F,U,N-U)

def six_root(data,alpha,beta):
    rest=list(map(iv,[*data,alpha,beta]))
    l,h=Q('.01'),Q('1.4')
    def fn(x): return six([I(x)]+rest)[0]
    fl,fh=fn(l),fn(h)
    require(fh.hi<0<fl.lo,'scalar bracket')
    # Retain endpoints of opposite sign even for interval-valued input.
    for _ in range(60):
        m=(l+h)/2
        fm=fn(m)
        if fm.lo>0: l=m
        elif fm.hi<0: h=m
        else: break
    r=I(l,h)
    G,delta,other=six([r]+rest)
    require(G.has(0),'scalar residual')
    return r,delta,other

def six_box(e=Q('.04'),rho=Q('.00025'),de=Q('.001')):
    inputs=[box(CENTER[i],e if i!=8 else de) for i in SIX]+[box(0,rho)]*2
    r=I('.01','1.4')
    G,D,other=six(jets([r]+inputs))
    left,right=[six([I(x)]+inputs)[0] for x in (Q('.01'),Q('1.4'))]
    require(right.hi<0<left.lo and G.g[0].hi<0,'six-line existence and uniqueness')
    gain=[y-D.g[0]*x/G.g[0] for x,y in zip(G.g[1:],D.g[1:])]
    return gain,G.g[0],other

def mul(A,B):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]

def inverse(A):
    # Only used on point rational matrices as a preconditioner.
    n=len(A)
    M=[row+[Q(int(i==j)) for j in range(n)] for i,row in enumerate(A)]
    for i in range(n):
        require(M[i][i]!=0,'pivot')
        M[i]=[x/M[i][i] for x in M[i]]
        for j in range(n):
            if i!=j: M[j]=[x-M[j][i]*y for x,y in zip(M[j],M[i])]
    return [row[n:] for row in M]

EST=list(map(Q,('.617','18498.617','1119.99')))
RAD=list(map(Q,('.035','.040','.220')))
EIGHT_ERROR=Q('.002')
D_ERROR=Q('.0001')
def eight_box(err=EIGHT_ERROR,de=D_ERROR,rad=RAD):
    R0,_,_=eight(jets([*EST,*CENTER]))
    M=inverse([[x.mid() for x in row.g[:3]] for row in R0])
    X=[box(u,h) for u,h in zip(EST,rad)]
    Y=[box(x,e) for x,e in zip(CENTER,[err]*8+[de])]
    R,D,other=eight(jets(X+Y))
    MR=mul(M,[row.g for row in R])
    A=[[int(i==j)-x for j,x in enumerate(row[:3])] for i,row in enumerate(MR)]
    B=[[-x for x in row[3:]] for row in MR]
    shift0=[row[0] for row in mul(M,[[f.v] for f in R0])]
    # Weighted infinity norm contraction and parameter-uniform self map.
    q=max(sum(x.mag()*r for x,r in zip(row,rad))/h for row,h in zip(A,rad))
    size=[(z.mag()+sum(x.mag()*e for x,e in zip(row,[err]*8+[de]))+
           sum(x.mag()*r for x,r in zip(ar,rad)))/h
          for z,row,ar,h in zip(shift0,B,A,rad)]
    require(q<1 and max(size)<1,'eight-line contraction')
    # Enclose dX/dY solving J=A J+B column by column by a norm ball
    # and four interval fixed point refinements.
    norms=[max(x.mag()/h for x,h in zip(col,rad))/(1-q) for col in zip(*B)]
    J=[[box(0,h*n) for n in norms] for h in rad]
    for _ in range(4):
        J=[[x+y for x,y in zip(a,b)] for a,b in zip(mul(A,J),B)]
    gain=[x+y for x,y in zip(D.g[3:],mul([D.g[:3]],J)[0])]
    return q,max(size),gain,other,M

WIDE=list(map(Q,('.6','5','12')))
BIG=Q('.040')
DBIG=Q('.001')

def refine_eight(values,M,steps=6):
    # Interval Newton enclosure using an already established root box.
    X=[box(u,h) for u,h in zip(EST,WIDE)]
    Y=list(map(iv,values))
    for i,x in enumerate(Y):
        require((x-CENTER[i]).mag()<=(BIG if i<8 else DBIG),'outside data box')
    for _ in range(steps):
        mid=[I(x.mid()) for x in X]
        R,_,_=eight(jets(X+Y))
        MR=mul(M,[row.g[:3] for row in R])
        A=[[int(i==j)-x for j,x in enumerate(row)] for i,row in enumerate(MR)]
        residual=eight(mid+Y)[0]
        corr=mul(M,[[x] for x in residual])
        err=mul(A,[[x-m] for x,m in zip(X,mid)])
        new=[m-y[0]+v[0] for m,y,v in zip(mid,corr,err)]
        X=[I(max(x.lower(),y.lower()),min(x.upper(),y.upper())) for x,y in zip(X,new)]
    R,D,other=eight(X+Y)
    require(all(u.has(0) for u in R),'eight-line residual')
    return X,D,other

def null_test(other,extra):
    # C2 and D1 refer to different polarizations. Eliminate the high
    # submatrices before subtracting their scalar root equations.
    a,b,c,s,F,U,*tail=[x.v for x in other]
    k2=U.sqrt()
    if extra:
        r=box(EST[0],WIDE[0])
        k0=box(EST[2],WIDE[2])
    else:
        r=I('.01','1.4')
        k0=k2*box(1,'.00025')
    d=box(CENTER[-1],DBIG)
    L=(a-c)/3
    p,q=(k0-k2)/3,(k0+2*k2)/3
    h=F/2
    xD=box(CENTER[3],BIG)
    RD=1/(xD-b)
    def RC(t):
        A=t-L-d
        B=c+t-s-d
        Z=A*B-q**2
        denom=(t-2*L)*Z-2*(L**2*B+2*L*p*q+p**2*A)
        return Z/denom
    t=box(0,2)
    rc=RC(t)
    tD=h/(xD-r-h*RD)
    diff=tD*h*(rc-RD)/(c+t-r-h*rc+tD)
    require(rc.lo>0 and RD.hi<0 and (c+t-r-h*rc).lo>0,'null test denominator')
    return rc,RD,diff*10**6

def uniform_visibility(roots,other,extra):
    # Use conservative, independent bounds. In the bare S frame the
    # variation of each block has norm <100 MHz by the triangle inequality.
    a,b,c,s,F,U,*tail=[x.v for x in other]
    k2=U.sqrt()
    if extra:
        r=box(EST[0],WIDE[0])
        k0=box(EST[2],WIDE[2])
        k1=tail[0].sqrt()
    else:
        r=I('.01','1.4')
        k0=k1=k2*box(1,'.00025')
    f=F.sqrt()
    levels=[u-r for u in (a,b,c,s)]
    d=box(CENTER[-1],DBIG)
    mats=matrices(k1=k1,k2=k2,k0=k0,f=f,d=d,levels=levels)
    dm=max((x-y).mag() for x,y in zip(levels,(18498,13012,8627,Q(100669,9)-Q('.074'))))
    dk=max((x-y).mag() for x,y in zip((k0,k1,k2),(Q('1119.9888'),Q('1120.0112'),1120)))
    norm=dm+dk+(f-80).mag()+DBIG
    require(norm<(85 if extra else 75),'block displacement')
    # Match the recovered eigenvalues to the unperturbed order using
    # disjoint Weyl intervals. Retain the coarse bounds on unused roots.
    rr=[[x+box(0,100) for x in group] for group in roots]
    for group in rr:
        require(all(x.hi<y.lo for x,y in zip(group,group[1:])),'Weyl order')
    slots=[(0,0),(0,1),(0,2),(1,1),(1,2),(2,1),(2,3),(2,4)]
    require((-r).inside(rr[1][0].lower(),rr[1][0].upper()),'initial label')
    rr[1][0]=-r
    for i,(g,k) in enumerate(slots):
        if not extra and i in (5,6): continue
        x=box(CENTER[i],BIG)-r
        require(x.inside(rr[g][k].lower(),rr[g][k].upper()),'root label')
        rr[g][k]=x
    # Approximate C2 eigenvector (1,-1,0,0,f/c). Here c is bare.
    bc=levels[2]
    eps=F.upper()/bc.lower()
    require(bc.lo>0 and eps<2,'C2 residual')
    close=bc+box(0,eps)
    require(close.inside(rr[2][2].lower(),rr[2][2].upper()),'C2 order')
    rr[2][2]=close
    _,_,split=null_test(other,extra)
    require(split.inside(0,622 if extra else 803),'cross-polarization splitting')
    init=vector(mats[1],rr[1][0],2)
    node=vector(mats[2],close,1)
    weight=(init[2]*node[1]+init[1]*node[4])**2
    require(weight.lower()>Q('.35'),'C2 strength')
    print('  C2-D1 (Hz)',split,'  C2 strength',weight)
    if extra:
        require((rr[2][3]-rr[2][2]).lower()>2000 and
                (rr[2][4]-rr[2][3]).lower()>2000,'weak line isolation')
        require(all((y-x).lower()>293 for group in rr for x,y in zip(group,group[1:])),
                'line profile separation')
    return norm,visibility(mats,rr,extra)

def signs(gain):
    require(all(x.lo*x.hi>0 for x in gain),'monotonicity')
    return [1 if x.lo>0 else -1 for x in gain]

def corner6(sgn,e,rho=Q('.00001'),de=D_ERROR):
    mid=[CENTER[i] for i in SIX]+[0,0]
    Y=[x+y*r for x,y,r in zip(mid,sgn,[e]*6+[de,rho,rho])]
    return six_root(Y[:7],*Y[7:])[1]

def corner8(sgn,e,M,de=D_ERROR):
    Y=[x+y*r for x,y,r in zip(CENTER,sgn,[e]*8+[de])]
    return refine_eight(Y,M)[1]

def limits(corner,sgn,e):
    lo,hi=corner([-x for x in sgn],e),corner(sgn,e)
    require(lo.hi<hi.lo,'ordered extrema')
    return 1000*lo,1000*hi,500*(hi-lo)

def table_row(name,values):
    print(name,' '.join(number(x.mid(),6) for x in values))

def check_sharp(name,corner,sgn,e,expected,tests):
    result=limits(corner,sgn,e)
    require(all((u-Q(x)).mag()<Q('0.000001') for u,x in zip(result,expected)),
            'sharp interval endpoints')
    table_row(name+' at '+number(1000*e,3)+' kHz (min max radius in kHz)',result)
    for hz in tests:
        val=limits(corner,sgn,Q(hz,10**6))[2]
        require((val.upper()<37 if hz==tests[0] else val.lower()>37),
                '37 kHz threshold')
        table_row('  radius at '+str(hz)+' Hz/line (kHz)',[val])

def check_design(roots,other,extra):
    norm,(strength,gap,err)=uniform_visibility(roots,other,extra)
    require(min(x.lower() for x in strength)>Q('.026') and gap>(293 if extra else 2200),
            'weak or overlapping in-block transition')
    floors=['.40','.20','.36','.49','.49']+(['.063','.026'] if extra else [])+['.32']
    require(all(x.lower()>Q(y) for x,y in zip(strength,floors)),'strength floors')
    require(1000*err<(Q('.098') if extra else Q('.038')),'width error')
    print('  block norm upper (MHz)',number(norm),
          '  gap lower (MHz)',number(gap))
    print('  E1 strength lower bounds (rounded)', ' '.join(number(x.lower()) for x in strength))
    print('  real pole difference error upper (Hz)',number(10**6*err))

def validate_identity(Y,r,truth,k0=Q('1119.9888'),triplet_weight=5):
    # This test is independent of the nonlinear root search. Use the known
    # injected parameters, invert B,D and evaluate the three C equations.
    R,_,other=eight([r,18498+r,I(k0)]+Y)
    a,b,c,s,F,U,V=other
    delta=(a+3*b+triplet_weight*c)/9-s
    require(all(x.has(0) for x in R),'C secular identity')
    for test,target in zip([b-r,c-r,F,U,V,delta],
                           [13012,8627,80**2,1120**2,Q('1120.0112')**2,truth]):
        require(test.has(target) and (test-target).mag()<Q('0.00001'),'inverse mismatch')

def negative_controls(Y,r):
    truth=Q('.074')
    def change(i,x):
        z=Y[:]
        z[i]=x
        return z
    swapped=Y[:]
    swapped[1],swapped[6]=Y[6],Y[1]
    tests=[
        ('reverse the ultrafine sign', lambda: validate_identity(Y,r,-truth)),
        ('use weight 3 for J=2', lambda: validate_identity(Y,r,truth,triplet_weight=3)),
        ('erase initial Stark dressing', lambda: validate_identity(Y,I(0),truth)),
        ('reverse the axial shift', lambda: validate_identity(change(8,-Y[8]),r,truth)),
        ('exchange singlet-region polarizations',lambda: validate_identity(swapped,r,truth)),
        ('force k0 to k2',lambda: validate_identity(Y,r,truth,k0=1120)),
        ('pull the low C line by 1 kHz',lambda: validate_identity(change(5,Y[5]+Q('.001')),r,truth)),
        ('pull the high D line by 1 kHz',lambda: validate_identity(change(4,Y[4]+Q('.001')),r,truth)),
    ]
    validate_identity(Y,r,truth)
    for label,test in tests:
        try:
            test()
        except ValueError as exc:
            require(str(exc) in ('C secular identity','inverse mismatch'),'unexpected control failure')
            print('  REJECT',label,'('+str(exc)+')')
        else:
            raise ValueError('mutation survived: '+label)

def profiles(mats,roots,strength):
    # Direct peak bias on the example, using all four y-channel lines.
    init=vector(mats[1],roots[1][0],2)
    omitted=vector(mats[2],roots[2][2],1)
    w2=(init[2]*omitted[1]+init[1]*omitted[4])**2
    weights=[strength[5],w2,*strength[6:]]
    poles=roots[2][1:]
    def deriv(t,second=False):
        result=I(0)
        for u,w in zip(poles,weights):
            x=poles[0]+t-u
            den=625+x**2
            if second: result+=w*(3*x**2-625)/(den**2*den)
            else: result-=w*x/(den**2)
        return result
    l,h=Q(0),Q('.1')
    require(deriv(l).lo>0>deriv(h).hi and deriv(I(l,h),True).hi<0,'peak maximum')
    for _ in range(34):
        mid=(l+h)/2
        val=deriv(mid)
        if val.lo>0: l=mid
        elif val.hi<0: h=mid
        else: break
    require(Q('.051')<l<h<Q('.052'),'peak pulling')
    table_row('Lorentzian example C1 maximum offset (kHz)',[1000*I(l,h)])
    # Odd stencil, two adjacent ninth forward differences.
    weights=[42,-48,27,-8,1]
    taps=[-x for x in reversed(weights)]+[0]+weights
    diff=[(-1)**(9-i)*comb(9,i) for i in range(10)]
    require(taps==[x+y for x,y in zip([0]+diff,diff+[0])],'stencil signs')
    require(all(sum(w*i**n for i,w in zip(range(-5,6),taps))==0 for n in range(9)),
            'background cancellation')
    H=10
    g=50
    factors=[g*g+(j*H)**2 for j in range(1,6)]
    slope=4*factorial(9)*H**9*g**2*sum(Q(1,y) for y in factors)/prod(factors)
    direct=sum(Q(4*w*j*H*g*g,(g*g+(j*H)**2)**2) for j,w in enumerate(weights,1))
    require(slope==direct and 24**4>H**2*(2*H)**2,'stencil slope')
    minimum=slope-Q(24*sum(map(abs,weights)),24**3)*Q('.1')**2
    dist=Q(290)-50-Q('.1')
    tail=2*H**9*factorial(10)*g*g/dist**11
    gradient=minimum*Q('.063')-11*tail/dist
    require(gradient>Q('.0005') and tail/gradient<Q('.00025'),'uniform tail rejection')
    far=Q(1900)-50-Q('.1')
    weak=2*H**9*factorial(10)*g*g/far**11
    weak_gradient=minimum*Q('.026')-11*weak/far
    require(weak_gradient>Q('.00020') and weak/weak_gradient<Q('.000001'),
            'weak channel tail bound')
    print('Ten-sample slope lower (strong lines)',number(gradient,9),'  ideal offset upper (Hz)',number(tail*10**6/gradient))
    print('Ten-sample slope lower (weak C3)',number(weak_gradient,9),'  ideal offset upper below 1 Hz')

def angular_reduction():
    """Exact 16-state check of all generators, independent of secular formulas."""
    axes='xyz'
    labels=[i+j for i in axes for j in axes]+['p'+i for i in axes]+['S'+i for i in axes]+['Ss']
    groups=[['yz','zy','py'],['xy','yx','Sy'],['xx','yy','zz','pz','Sx'],
            ['xz','zx','px','Sz','Ss']]
    require(sorted(sum(groups,[]))==sorted(labels),'Cartesian basis')
    def parts(i,j,k,l):
        tr=Q(int(i==j and k==l),3)
        identity=int(i==k and j==l)
        swap=int(i==l and j==k)
        return tr,Q(identity-swap,2),Q(identity+swap,2)-tr
    for index in range(13):
        a,b,c,s,k0,k1,k2,d,f,r,fs,ks,rs=[Q(int(index==i)) for i in range(13)]
        H={u:{v:Q(0) for v in labels} for u in labels}
        def link(u,v,w):
            H[u][v]=H[v][u]=w
        for i in axes:
            H['p'+i]['p'+i]=s+d*(i=='z')
            H['S'+i]['S'+i]=r
            link('S'+i,'x'+i,f)
            for j in axes:
                for k in axes:
                    link(i+j,'p'+k,sum(x*y for x,y in zip(parts(i,j,k,'z'),[k0,k1,k2])))
                    for l in axes:
                        H[i+j][k+l]=sum(x*y for x,y in zip(parts(i,j,k,l),[a,b,c]))
                H[i+j][i+j]+=d*(i=='z')
        link('Ss','px',fs)
        link('Ss','Sz',ks)
        H['Ss']['Ss']=rs
        for group in groups:
            require(all(H[u][v]==0 for u in group for v in labels if v not in group),
                    'block leakage')
        blocks=matrices(k0=k0,k1=k1,k2=k2,d=d,f=f,levels=(a,b,c,s))
        blocks[1][-1][-1]=blocks[2][-1][-1]=r
        for group,block in zip(groups,blocks):
            require([[H[u][v] for v in group] for u in group]==block,'matrix reduction')
    for axis,group,slots in zip('zxy',groups,[(None,None,1),(2,None,0),(None,4,1)]):
        paths={}
        for i in axes+'s':
            u='S'+i
            v=axis+i if i!='s' else 'p'+axis
            paths[u],paths[v]=v,u
        for src,dst in zip(groups[1],slots):
            require(paths.get(src)==(None if dst is None else group[dst]),'dipole selection')
    print('Cartesian reduction | 16 states, 13 independent coefficients, 3 probe maps')

def main():
    print('PC-008395 | Partial Result | SYNTHETIC SPECTRA ONLY')
    print('Exact rationals and outward intervals, MHz unless marked. Displays rounded.')
    angular_reduction()
    mats,roots,data,r=forward()
    Y=data+[I(CENTER[-1])]
    require(all((x-y).mag()<Q('0.0000005') for x,y in zip(Y,CENTER)),'rounded data')
    table_row('B1 B2 B3 D1 D2 C1 C3 C4',data)
    strength,gap,err=visibility(mats,roots)
    table_row('Design E1 strengths',strength)
    require(gap>297 and 10**6*err<73,'design width test')
    sep=10**6*(roots[2][2]-roots[1][1])
    require(sep.inside(150,151),'design C2-D1')
    table_row('Design C2-D1 (Hz)',[sep])
    print('Design minimum gap (MHz)',number(gap),'  pole error upper (Hz)',number(10**6*err))
    profiles(mats,roots,strength)
    # Both maps are tested against the independently isolated spectra.
    for truth,f in [(Q(0),72),(Q('-.100'),65),(Q('.074'),80),(Q('.350'),90)]:
        _,_,lines,ri=forward(target=truth,f=Q(f))
        rec=six_root(lines[:5]+[lines[7],Y[8]],Q('.00001'),-Q('.00001'))[1]
        require(rec.has(truth) and (rec-truth).mag()<Q('1e-10'),'six recovered target')
        R,d8,_=eight([ri,18498+ri,I('1119.9888')]+lines+[Y[8]])
        require(all(z.has(0) for z in R) and d8.has(truth) and
                (d8-truth).mag()<Q('1e-10'),'eight off-center identity')
        table_row('Injected / six inverse / eight identity (kHz)',
                  [I(1000*truth),1000*rec,1000*d8])

    print('SIX | +/-40 kHz, d +/-1 kHz, ratios +/-250 ppm')
    g6,slope,phys6=six_box()
    s6=signs(g6)
    require(s6==[1,-1,1,-1,1,1,-1,-1,-1] and slope.inside(-4350000,-4330000),
            'six gradient')
    gain=sum(x.mag() for x in g6[:6])
    require(gain<Q('3.21') and g6[6].mag()<Q('.258') and
            g6[7].inside(-940,-927) and g6[8].inside(-13,-12),'six sensitivities')
    print('  G_r',slope,'  line gain upper',number(gain),'  signs',''.join('+' if x>0 else '-' for x in s6))
    print('  ratio sensitivities',g6[7],g6[8])
    check_design(roots,phys6,False)
    yy=[CENTER[i] for i in SIX]
    vals=[]
    for ppm in (-40,0,40,90):
        rr,t,pr=six_root(yy,Q(ppm,1000000),Q(0))
        require(pr[-2].lo>0 and pr[-1].lo>0,'physical witness')
        table_row('  same six, alpha ppm '+str(ppm)+' (r MHz, delta kHz)',[rr,1000*t])
        vals.append(1000*t)
    require((vals[0]-vals[2]).lower()>Q('74.68') and vals[1].lower()>83 and vals[3].hi<0,
            'six-line ambiguity')
    check_sharp('  +/-10 ppm, d +/-0.1 kHz',corner6,s6,Q('.005'),
                ('57.756518','108.659789','25.451635'),(8617,8618))

    print('EIGHT | +/-40 kHz, d +/-1 kHz, free positive couplings')
    q,sz,g8,phys8,M=eight_box(BIG,DBIG,WIDE)
    s8=signs(g8)
    gain=sum(x.mag() for x in g8[:8])
    require(q<Q('.056') and sz<Q('.661') and gain<Q('16.42') and g8[-1].mag()<Q('1.81')
            and s8==[1,-1,-1,1,1,-1,1,1,1],'wide contraction and gradient')
    require(phys8[-1].v.lo>0 and phys8[-2].v.lo>0 and phys8[-3].v.lo>0,'positive powers')
    print('  contraction',number(q),'  image radius',number(sz),'  gain upper',number(gain),
          '  signs',''.join('+' if x>0 else '-' for x in s8))
    check_design(roots,phys8,True)
    _,rec8,_=refine_eight(Y,M)
    require(rec8.has(Q('.074')) and (rec8-Q('.074')).mag()<Q('1e-10'),'eight independent inversion')
    table_row('  exact / rounded spectrum inverse (kHz)',[1000*rec8,1000*refine_eight(CENTER,M)[1]])
    q,sz,small,tight,_=eight_box()
    split=null_test(tight,True)[2]
    require(split.inside(130,174),'tight null test')
    print('  +/-2 kHz C2-D1 (Hz)',split)
    require(q<Q('.003') and sz<Q('.657') and sum(x.mag() for x in small[:8])<Q('15.64'),
            'small contraction')
    print('  +/-2 kHz contraction',number(q),'  image radius',number(sz),
          '  gain upper',number(sum(x.mag() for x in small[:8])))
    check_sharp('  d +/-0.1 kHz',lambda s,e:corner8(s,e,M),s8,EIGHT_ERROR,
                ('42.640280','105.368372','31.364046'),(2361,2362))
    wide=limits(lambda s,e:corner8(s,e,M,DBIG),s8,BIG)
    require(wide[0].upper()<-551 and wide[1].lower()>699,'wide domain crosses zero')
    table_row('  wide range (min max kHz)',wide[:2])
    print('Negative controls')
    negative_controls(Y,r)
    print('PASS | 8 mutations rejected | conditional mathematics only, no experimental value')

if __name__=='__main__':
    main()
