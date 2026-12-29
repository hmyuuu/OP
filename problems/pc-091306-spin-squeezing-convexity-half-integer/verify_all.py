#!/usr/bin/env python3
"""Certified verifier for: G_J is convex on [0,1] for every half-integer J >= 3/2.   (proof.md)

Python standard library only (3.10+), one thread, no files, no network.      Runtime: several minutes.

    python3 -I verify_all.py               full run, exits 0 and prints ALL CHECKS PASSED
    python3 -I verify_all.py --part k n    only every n-th slab of section 4 (k = 0..n-1); prints PART DONE

What is certified, and how (section numbers of proof.md in brackets)
  1  Discriminant identity Phi = -2cos(2 pi c) and curvature formula, against the spin matrices   [cross-check]
  2  Step 1: no minimiser with c != 0 when g >= 4 and mu/2g is above the stated caps              [Sec. 7]
  3  Final inequality for all g >= 8                                                              [Sec. 8]
  4  Inequality (C1) or (C2) for 0 < g <= 8 on a complete cover by boxes                          [Sec. 6]
  5  Negative controls: false statements must be rejected

Numbers: Taylor jets of Phi are computed in integer fixed point (96 fractional bits).  All truncations
are bounded by explicit majorants.  Box tests use double-precision affine forms whose radii contain the
truncation bounds and an allowance for rounding.
"""
import math, sys, time
from fractions import Fraction as Fr
from operator import mul
PI = math.pi

# ------------------------------------------------------------------ fixed-point truncated polynomials
B=96; S=320; K=60
ONE=1<<B
def pi_int(bits):
    g=bits+20
    def at(n):
        x=(1<<g)//n; s=x; k=1; sg=-1
        while x: x//=n*n; k+=2; s+=sg*(x//k); sg=-sg
        return s
    return (4*(4*at(5)-at(239)))>>20
HP=pi_int(B+40)>>1                       # pi/2, scale 2^(B+40)
def _tab():
    pw=[1<<(B+40)]
    for k in range(1,K+3): pw.append((pw[-1]*HP>>(B+40))//k)   # (pi/2)^k/k!
    cos=[0]*(K+1);sin=[0]*(K+1);sn2=[0]*(K+1)
    for k in range(K+1):
        if k%2==0:
            sg=-1 if k%4==2 else 1
            cos[k]=sg*pw[k]>>40
            if k: sn2[k]=(-sg*(pw[k]<<(k-1)))>>40       # sin^2=(1-cos2x)/2
        else: sin[k]=(1 if k%4==1 else -1)*pw[k]>>40
    return cos,sin,sn2
COS,SIN,SN2=_tab()
HP2=(HP*HP>>(B+80)); 
class Ring:
    """truncated polynomials in 4 variables (degrees <= D), packed in one integer"""
    def __init__(s,D):
        s.D=D; s.st=[]; x=S
        for d in D: s.st.append(x); x*=2*d+1
        s.tot=x//S
        s.keep=[(i,j,k,l) for l in range(D[3]+1) for k in range(D[2]+1) for j in range(D[1]+1) for i in range(D[0]+1)]
        s.off_all=sum(1<<(S*q+S-1) for q in range(s.tot))
        s.pos=[sum(a*b for a,b in zip(m,s.st)) for m in s.keep]
        s.M={}
    def rs(s,v,b):                       # divide by 2^b (floor in each slot) and truncate degrees
        if b not in s.M:
            low=(1<<(S-b))-1
            s.M[b]=(sum(low<<p for p in s.pos),sum(1<<(p+S-1-b) for p in s.pos))
        m,o=s.M[b]
        return (((v+s.off_all)>>b)&m)-o
    def mul(s,x,y): return s.rs(x*y,B)
    def coefs(s,v):
        v+=s.off_all; h=1<<(S-1); w=S//8
        by=v.to_bytes(s.tot*w+1,"little")
        return {m:int.from_bytes(by[p//8:p//8+w],"little")-h for m,p in zip(s.keep,s.pos)}
NB=80
def half(R,c,kap,sgn,K,sb=6):
    """y''=(V-E)y ; V=-g cos+nu g^2/4 sin^2+i g sqrt(zeta) sin ; E=E0+e-kap*gam ; c,kap integers /64 (nu,zeta /2^NB)"""
    E0,g0,n0,z0=c; e,g,m,w=R.st; out=[]
    D=R.D
    G=lambda v:(g0*v+((v<<sb)<<g))
    for ini in((1,0),(0,1)):
        a=[ini[0]*ONE, HP>>40 if ini[1] else 0]; b=[0,0]
        for k in range(K-1):
            Ca=Cb=Qa=Qb=Sa=Sb=0
            for i in range(k+1):
                x,y=a[k-i],b[k-i]
                if i%2==0:
                    if x: Ca+=COS[i]*x; Qa+=SN2[i]*x
                    if y: Cb+=COS[i]*y; Qb+=SN2[i]*y
                else:
                    if y: Sb+=SIN[i]*y
                    if x: Sa+=SIN[i]*x
            res=[]
            f=HP2//((k+1)*(k+2))
            for C_,Q_,Y,T,isb in((Ca,Qa,a[k],Sb,0),(Cb,Qb,b[k],Sa,1)):
                if not(C_ or Q_ or Y or T): res.append(0); continue
                C_=R.rs(C_,B) if C_ else 0
                v=-sgn*G(C_)-E0*Y-((Y<<sb)<<e)+(kap*Y<<g)     # scale 64
                if T:
                    T=R.rs(T,B); T=R.rs(G(T),sb)
                    if isb: v+=sgn*(T<<sb)
                    else:
                        T=R.rs(z0*T+((T<<NB)<<w),NB)
                        v-=sgn*(T<<sb)
                if Q_ and (n0 or D[2]):
                    Q_=R.rs(G(R.rs(G(R.rs(Q_,B)),sb)),sb)
                    Q_=n0*Q_+((Q_<<NB)<<m if D[2] else 0)
                    v+=R.rs(Q_,NB+2-sb)
                v=R.rs(v,sb)
                res.append(R.rs(v*f,B) if v else 0)
            a.append(res[0]); b.append(res[1])
        inv=(1<<(2*B+40))//HP
        out.append([sum(a),sum(b),R.rs(sum(k*v for k,v in enumerate(a))*inv,B),R.rs(sum(k*v for k,v in enumerate(b))*inv,B)])
    return out
# y=a+i sqrt(zeta) b : a''=q a - zeta g sin b ; b''=q b + g sin a
def jet(R,c,kap,K,sb=6):
    M=half(R,c,kap,1,K,sb); N=half(R,c,kap,-1,K,sb); w=R.st[3]; z0=c[3]
    P=lambda X,i,j:(X[i][j],X[i][j+1])
    om=lambda v:R.rs(z0*v+((v<<NB)<<w),NB) if v else 0
    add=lambda x,y:(x[0]+y[0],x[1]+y[1])
    mul=lambda x,y:(R.rs(x[0]*y[0],B)-om(R.rs(x[1]*y[1],B)),R.rs(x[0]*y[1]+x[1]*y[0],B))
    re=lambda x,y:R.rs(x[0]*y[0],B)+om(R.rs(x[1]*y[1],B))
    # g sin b sign: for the expansion at pi both g cos and g sin flip; xi*(b) with b computed for -g equals
    # i xi b exactly, conj -> -b
    m1,m2,d1,d2=P(M,0,0),P(M,1,0),P(M,0,2),P(M,1,2)
    cj=lambda x:(x[0],-x[1])
    n1,n2,e1,e2=cj(P(N,0,0)),cj(P(N,1,0)),cj(P(N,0,2)),cj(P(N,1,2))
    T11=add(mul(e2,m1),mul(n2,d1)); T12=add(mul(e2,m2),mul(n2,d2))
    T21=add(mul(e1,m1),mul(n1,d1)); T22=add(mul(e1,m2),mul(n1,d2))
    return R.coefs(2*(re(T11,T22)+re(T12,T21)))

# ------------------------------------------------------------------ error bounds, cells, box test
def series(E,g,mu,om,K,N=170):
    """majorant w''=Q w, scaled Taylor terms at pi/2: W, tail"""
    x=PI/2; xi=math.sqrt(om)
    c=[0.]*N; t=1.
    for k in range(N):
        if k: t*=x/k
        c[k]=(g*t if k%2==0 else xi*t)+(mu/8*t*2.**k if k%2==0 else 0)
    c[0]+=E+mu/8
    W=0;T=0
    for a0,a1 in((1.,0.),(0.,x)):
        w=[a0,a1]
        for k in range(N-2): w.append(x*x/((k+1)*(k+2))*sum(c[i]*w[k-i] for i in range(k+1)))
        W=max(W,sum(w),sum(k*v for k,v in enumerate(w))/x); T=max(T,sum(w[K+1:]),sum(k*v for k,v in enumerate(w) if k>K)/x)
    return W,T
UP=1+1e-12
def Llow(g): return -g+(math.sqrt(1+8*g)-1)/4                 # E>=L(g), decreasing in g
def Uup(g,nu):                                                  # E<=U
    u=min(.25-g/2,.5-.5*math.sqrt(1+g*g))
    if g>=2: u=min(u,-g+1.001*math.sqrt((g+nu*g*g/2)/2))
    return u
class Cell:
    def __init__(s,D,E0,g0,n0,z0,re,rg,rn,rz,kap=51,K=50,sig=False):
        s.sig=sig; s.D=D; s.c=(E0,g0,n0,z0); s.r=(re,rg,rn,rz)
        if sig: kap=0
        s.k=kap/64; s.E0,s.g0,s.n0,s.z0=E0/64,g0/64,n0/2**NB,z0/2**NB
        co=jet(Ring(D),s.c,kap,K)
        c={}
        for m,v in co.items():
            if sig:
                if m[1]%2:
                    assert abs(v)<1<<60 or sum(m)>K//2-3; continue
                m=(m[0],m[1]//2,m[2],m[3])
            c[m]=v/ONE
        s.build(c); s.tail(K)
    def d(s,c,ax,shift=True):
        o={}
        for m,v in c.items():
            if m[ax]:
                t=list(m);t[ax]-=1;o[tuple(t)]=v*m[ax]
        return o
    def lin(s,*ps):
        o={}
        for p,k in ps:
            for m,v in p.items(): o[m]=o.get(m,0)+k*v
        return o
    def build(s,c):
        d=s.d; E=d(c,0); Z=d(c,3)
        G=(lambda p:d(p,1)) if s.sig else (lambda p:s.lin((d(p,1),1),(d(p,0),s.k)))
        g=G(c); gg=G(g)
        if not s.sig:
            sh={(m[0],m[1]+1,m[2],m[3]):v for m,v in gg.items()}
            gg=s.lin((gg,s.g0),(sh,1),(g,-1))
        s.P=[c,E,g,d(E,0),G(E),gg,Z,d(Z,0),G(Z)]
        mons=sorted(set(m for p in s.P for m in p))
        s.T=[(m,[p.get(m,0.) for p in s.P]) for m in mons]
    def tail(s,K):
        re,rg,rn,rz=s.r; E0,g0,n0,z0,k=s.E0,s.g0,s.n0,s.z0,s.k
        base=math.sqrt((n0*g0*g0/8-E0)**2+g0*g0/2+(n0*g0*g0/8)**2/2)
        als=[(0,0,0),(1,0,0),(0,1,0),(2,0,0),(1,1,0),(0,2,0),(0,0,1),(1,0,1),(0,1,1)]
        best={a:math.inf for a in als}
        nD=s.D[1]//2 if s.sig else s.D[1]
        def ser(D,rho,a):
            f=lambda n:[1,n,n*(n-1)][a]*rho**n
            full=[1/(1-rho),rho/(1-rho)**2,2*rho*rho/(1-rho)**3][a]
            n=D+1; rat=rho*[1,(n+1)/n,(n+1)/max(n-1,1e-9)][a]
            return full,(f(n)/(1-rat) if rat<1 else math.inf)
        for RE in(1.5,2.5,4,6):
            for Rg in(1.5,2.5,4,6,9):
                for Rn in((0,) if rn==0 else (.25,.5,1,2)):
                    for Rz in(.05,.1,.25,.5,1,2):
                        if RE<=re or Rg<=rg or Rz<=rz or(rn and Rn<=rn): continue
                        Gm=g0+Rg
                        q=base+RE+Rg*math.sqrt(.5+k*k)+((n0+Rn)*Gm**2-n0*g0*g0)/8+2/PI*Gm*math.sqrt(z0+Rz)
                        M=2*math.exp(2*PI*math.sqrt(q))*1.0001
                        rho=[re/RE,(rg/Rg)**2 if s.sig else rg/Rg,rn/Rn if rn else 0,rz/Rz]
                        rr=[re,rg*rg if s.sig else rg,1,rz]
                        DD=[s.D[0],nD,s.D[2],s.D[3]]
                        S_=[[ser(DD[i],rho[i],a) if rho[i] else ((1,0) if a==0 else (0,0)) for a in(0,1,2)] for i in range(4)]
                        for a in als:
                            al=(a[0],a[1],0,a[2]); F=[S_[i][al[i]] for i in range(4)]
                            t=0
                            for i in range(4):
                                p=F[i][1]
                                for j in range(4):
                                    if j!=i: p*=F[j][0]
                                t+=p
                            t*=M
                            for i in range(4): t/=rr[i]**al[i]
                            if t<best[a]: best[a]=t
        gm=g0+rg+.25
        W,T=series(abs(E0)+re+.25+k*(rg+.25),gm,(n0+rn)*gm*gm,(z0+rz+.05)*gm*gm,K)
        eps=100*W**3*T+2.**-60*W**4
        s.eps=eps
        cf={0:1,1:4,2:32}
        b={a:best[a]+eps*cf[a[0]+a[1]]*(20 if a[2] else 1) for a in als}
        if s.sig: t=[b[a] for a in als]
        else:
            g=b[0,1,0]+k*b[1,0,0]; gg=b[0,2,0]+2*k*b[1,1,0]+k*k*b[2,0,0]
            t=[b[0,0,0],b[1,0,0],g,b[2,0,0],b[1,1,0]+k*b[2,0,0],(g0+rg)*gg+g,b[0,0,1],b[1,0,1],b[0,1,1]+k*b[1,0,1]]
        s.t=t
class A:
    """affine form c + sum g_i d_i + [-r,r], |d_i|<=1"""
    __slots__=("c","g","r")
    def __init__(s,c,g=(0.,0.,0.,0.),r=0.): s.c=c;s.g=g;s.r=r
    def rad(s): return (abs(s.g[0])+abs(s.g[1])+abs(s.g[2])+abs(s.g[3])+s.r)*(1+1e-13)+1e-15*abs(s.c)
    def lo(s): return s.c-s.rad()
    def hi(s): return s.c+s.rad()
    def __add__(s,o): return A(s.c+o.c,tuple(a+b for a,b in zip(s.g,o.g)),s.r+o.r+1e-15*(abs(s.c)+abs(o.c)+s.rad()+o.rad()))
    def k(s,k): return A(s.c*k,tuple(a*k for a in s.g),(s.r+1e-15*(abs(s.c)+s.rad()))*abs(k))
    def __mul__(s,o):
        a,b=s.c,o.c; p=s.rad();q=o.rad()
        return A(a*b,tuple(a*y+b*x for x,y in zip(s.g,o.g)),(abs(a)*o.r+abs(b)*s.r+p*q)*(1+1e-13)+1e-15*(abs(a)+p)*(abs(b)+q))
    def inv(s):
        a=s.c;p=s.rad(); assert abs(a)>p
        t=1/a; # 1/(a+d)=t-t^2 d + d^2/(a^2(a+d))
        return A(t,tuple(-t*t*x for x in s.g),(t*t*s.r+p*p*t*t/(abs(a)-p))*(1+1e-13)+1e-15*abs(t))
def prep(C):
    mons=[m for m,_ in C.T]; C.mons=mons
    C.rows=[[cs[i] for _,cs in C.T] for i in range(9)]
    rr=[C.r[0],C.r[1]**2 if C.sig else C.r[1],C.r[2],C.r[3]]
    # cell-wide bounds of second derivatives  H[i][(a,b)] : |d_a d_b P_i| on the cell
    pw=[[(x if x else 0.)**k if k else 1. for k in range(20)] for x in rr]
    H=[]
    act=[a for a in range(4) if rr[a]]
    C.act=act
    for i in range(9):
        h={}
        for ia,a in enumerate(act):
            for b in act[ia:]:
                t=0.
                for m,c in zip(mons,C.rows[i]):
                    if not c: continue
                    n=list(m);f=n[a];n[a]-=1
                    if f<=0: continue
                    f*=n[b]; n[b]-=1
                    if f<=0: continue
                    t+=abs(c)*f*pw[0][n[0]]*pw[1][n[1]]*pw[2][n[2]]*pw[3][n[3]]
                h[a,b]=t*(1+1e-9)*(.5 if a==b else 1.)
        H.append(h)
    C.H=H
    C.ab=[sum(abs(c)*pw[0][m[0]]*pw[1][m[1]]*pw[2][m[2]]*pw[3][m[3]] for m,c in zip(mons,C.rows[i])) for i in range(9)]
def evA(C,box):
    x=[(b[0]+b[1])/2 for b in box]; r=[(b[1]-b[0])/2*(1+1e-13) for b in box]
    P=[[1.] for _ in range(4)]
    for i in range(4):
        for k in range(1,20 if i<2 else 10): P[i].append(P[i][-1]*x[i])
    p,q,s,t=P; V=[]
    V.append([p[a]*q[b]*s[c]*t[d] for a,b,c,d in C.mons])
    for ax in range(4):
        if ax not in C.act: V.append(None); continue
        ri=r[ax]
        if ax==0: V.append([ri*a*p[a-1]*q[b]*s[c]*t[d] if a else 0. for a,b,c,d in C.mons])
        elif ax==1: V.append([ri*b*p[a]*q[b-1]*s[c]*t[d] if b else 0. for a,b,c,d in C.mons])
        elif ax==2: V.append([ri*c*p[a]*q[b]*s[c-1]*t[d] if c else 0. for a,b,c,d in C.mons])
        else: V.append([ri*d*p[a]*q[b]*s[c]*t[d-1] if d else 0. for a,b,c,d in C.mons])
    out=[]
    for i in range(9):
        w=C.rows[i]
        rem=C.t[i]+1e-12*C.ab[i]
        for (a,b),h in C.H[i].items(): rem+=h*r[a]*r[b]
        out.append(A(sum(map(mul,w,V[0])),tuple(sum(map(mul,w,v)) if v else 0. for v in V[1:]),rem))
    return out,x,r
K1=8*PI*PI*(1-1e-12); K2=6*(1+1e-12)      # constants of (C1), (C2)
def test(C,box):
    if C.sig:
        g=(math.sqrt(max(box[1][0],0)),math.sqrt(box[1][1]))
    else: g=(C.g0+box[1][0],C.g0+box[1][1])
    nu=(C.n0+box[2][0],C.n0+box[2][1]); ze=(C.z0+box[3][0],C.z0+box[3][1])
    if nu[1]<=0 or ze[1]<0 or ze[0]>nu[1]/4*UP: return 'x'
    k=C.k; e=(C.E0+box[0][0]+k*C.g0,C.E0+box[0][1]+k*C.g0)
    if e[0]>Uup(g[0],nu[1])+k*g[1]+1e-9 or e[1]<Llow(g[1])+k*g[0]-1e-9: return 'x'
    (P,PE,PG,PEE,PEG,G2,PZ,PZE,PZG),x,r=evA(C,box)
    if P.lo()>2 or P.hi()<-2: return 'x'
    if PE.hi()>=0: return False
    if C.sig: Ps,PEs,Pss,PZs=PG,PEG,G2,PZG
    else:
        G=A(C.g0+x[1],(0.,r[1],0.,0.),1e-15); h=G.k(2).inv()
        Ps,PEs,PZs=PG*h,PEG*h,PZG*h; Pss=G2*h*h*h.k(2)
    u=(Ps*PE.inv()).k(-1)
    Z=u*(u*PEE+PEs.k(2))+Pss
    if Z.lo()<=0: return False
    Y=u*PZE+PZs
    n=A(C.n0+x[2],(0.,0.,r[2],0.),1e-15*nu[1]); nY=n*Y
    if (Z.k(K1)+(nY*nY).k(-1)).lo()>1e-6: return True
    if PZ.lo()>0 and (Z*PZ*PZ+(Y*Y).k(-K2)).lo()>1e-6: return True
    return False
def run(C,box,maxn=4000):
    prep(C); st=[box];n=0;ok=0
    while st:
        b=st.pop(); n+=1
        if n>maxn: return n,ok,b
        r=test(C,b)
        if r=='x': continue
        if r: ok+=1; continue
        w=[(b[i][1]-b[i][0])/C.r[i]*(1,1,1,.5)[i] if C.r[i] else 0 for i in range(4)]
        if C.sig: w[1]=(b[1][1]-b[1][0])/C.r[1]**2
        i=w.index(max(w)); m=(b[i][0]+b[i][1])/2
        for q in((b[i][0],m),(m,b[i][1])):
            t=list(b);t[i]=q;st.append(t)
    return n,ok,None

# ------------------------------------------------------------------ explicit estimates for large g
d=1.0001; d3=3.0001; W3=2**20
def yref(G):
    """lower bounds of y2(pi), y2'(pi) for y''=(G(1-cos x)-d sqrt(G/2))y ; G rational"""
    R=Ring((0,0,0,0)); g0=math.floor(G*W3); G=g0/W3
    E0=math.ceil((-G+d*math.sqrt(G/2))*W3)+1
    M=half(R,(E0,g0,0,0),0,1,60,20); N=half(R,(E0,g0,0,0),0,-1,60,20)
    f=lambda v:v/ONE
    m2,d2=f(M[1][0]),f(M[1][2]); n1,n2,e1,e2=f(N[0][0]),f(N[1][0]),f(N[0][2]),f(N[1][2])
    W,T=series(abs(E0/W3),G,0,0,60); er=10*W*T+1e-9*W*W
    return e2*m2+n2*d2-er, e1*m2+n1*d2-er, G
def growth(theta,Pend):
    A,Bp,G=yref(2/theta**2); th=math.sqrt(2/G)*(1+1e-12); A/=math.sqrt(th)
    P=min(4/th,Pend); w=min(math.sqrt(P-d),Bp/A)
    return th,w,w*A*A
fm=lambda m:(1+4*m)/(1+m)**1.5
def S1(g0,ma,mb):
    th,w,K=growth(math.sqrt(2/g0)*(fm(mb) if mb<=1.25 else fm(1.25))*(1+1e-9),4*math.sqrt(g0/(2*(1+mb))))
    assert w*PI/2*(g0*(1+ma)/2)**.25>=.5
    c=1-d*math.sqrt((1+mb)/(2*g0)); l=PI*(g0*(1+ma)/2)**.25-PI/math.sqrt(th)
    if l<-1e-6: raise ValueError
    return ma*math.sqrt(2/(g0*(1+mb)))*K*math.exp(2*w*l)*c*c/(4*PI*math.sqrt(d)*(c+ma))
def S1tail(g0,M):
    gM=max(g0,8*M); th,w,K=growth(math.sqrt(2/gM)*fm(1.25)*(1+1e-9),4*math.sqrt(4*gM/(8+gM)))
    assert w*PI/2*(gM/2)**.25>=1
    c=1-d*math.sqrt(1/(2*gM)+1/16); l=PI*(gM/2)**.25-PI/math.sqrt(th)
    return M/(1+M)*4/math.sqrt(gM*(8+gM))*K*math.exp(2*w*l)*c*c/(4*PI*math.sqrt(d))
# ------------------------------------------------------------------ cover plan
# rows: left end of g-slab, degrees (E,g,nu,zeta), centre 64*E0, radius of e
PLAN = {
 'N2': [
  (0, (7, 14, 0, 4), -6, 0.114),
  (0.5, (8, 9, 0, 5), -10, 0.147),
  (0.75, (8, 8, 0, 5), -19, 0.158),
  (1, (8, 8, 0, 5), -28, 0.176),
  (1.25, (9, 9, 0, 4), -37, 0.199),
  (1.5, (9, 9, 0, 4), -47, 0.225),
  (1.75, (8, 8, 0, 5), -57, 0.254),
  (2, (8, 9, 0, 4), -73, 0.199),
  (2.25, (8, 9, 0, 4), -84, 0.21),
  (2.5, (8, 8, 0, 5), -96, 0.221),
  (2.75, (9, 9, 0, 4), -108, 0.233),
  (3, (9, 9, 0, 4), -120, 0.246),
  (3.25, (9, 10, 0, 4), -132, 0.26),
  (3.5, (9, 10, 0, 4), -144, 0.274),
  (3.75, (9, 9, 0, 5), -156, 0.288),
 ],
 'N3': [
  (0, (7, 14, 0, 4), -6, 0.114),
  (0.5, (8, 8, 0, 4), -10, 0.147),
  (0.75, (8, 8, 0, 4), -19, 0.158),
  (1, (8, 8, 0, 4), -28, 0.176),
  (1.25, (8, 8, 0, 4), -37, 0.199),
  (1.5, (8, 8, 0, 4), -47, 0.225),
  (1.75, (9, 9, 0, 4), -57, 0.254),
  (2, (8, 8, 0, 4), -75, 0.161),
  (2.25, (8, 9, 0, 4), -87, 0.166),
  (2.5, (8, 9, 0, 4), -99, 0.171),
  (2.75, (8, 9, 0, 4), -111, 0.176),
  (3, (9, 9, 0, 4), -124, 0.183),
  (3.25, (8, 8, 0, 4), -136, 0.19),
  (3.5, (8, 8, 0, 4), -149, 0.196),
  (3.75, (8, 8, 0, 4), -162, 0.203),
 ],
 'N4': [
  (0, (7, 14, 0, 4), -6, 0.114),
  (0.5, (8, 8, 0, 4), -10, 0.147),
  (0.75, (7, 8, 0, 4), -19, 0.158),
  (1, (8, 8, 0, 3), -28, 0.176),
  (1.25, (8, 9, 0, 3), -37, 0.199),
  (1.5, (9, 9, 0, 3), -47, 0.225),
  (1.75, (8, 8, 0, 3), -57, 0.254),
  (2, (7, 8, 0, 3), -76, 0.147),
  (2.25, (7, 8, 0, 3), -88, 0.15),
  (2.5, (7, 8, 0, 3), -100, 0.152),
  (2.75, (8, 8, 0, 3), -113, 0.155),
  (3, (8, 8, 0, 3), -125, 0.159),
  (3.25, (8, 8, 0, 3), -138, 0.163),
  (3.5, (8, 8, 0, 3), -151, 0.167),
  (3.75, (8, 8, 0, 3), -164, 0.172),
 ],
 'N5': [
  (0, (7, 14, 0, 4), -6, 0.114),
  (0.5, (8, 8, 0, 3), -10, 0.147),
  (0.75, (8, 8, 0, 3), -19, 0.158),
  (1, (8, 8, 0, 3), -28, 0.176),
  (1.25, (8, 8, 0, 3), -37, 0.199),
  (1.5, (8, 8, 0, 3), -47, 0.225),
  (1.75, (8, 8, 0, 3), -57, 0.254),
  (2, (7, 7, 0, 3), -76, 0.141),
  (2.25, (7, 7, 0, 3), -88, 0.142),
  (2.5, (7, 7, 0, 3), -101, 0.144),
  (2.75, (7, 7, 0, 3), -113, 0.145),
  (3, (7, 8, 0, 3), -126, 0.148),
  (3.25, (7, 8, 0, 3), -139, 0.151),
  (3.5, (7, 8, 0, 3), -152, 0.154),
  (3.75, (7, 8, 0, 3), -165, 0.157),
 ],
 'N6': [
  (0, (7, 14, 0, 4), -6, 0.114),
  (0.5, (8, 8, 0, 3), -10, 0.147),
  (0.75, (8, 8, 0, 3), -19, 0.158),
  (1, (8, 8, 0, 3), -28, 0.176),
  (1.25, (8, 8, 0, 3), -37, 0.199),
  (1.5, (8, 8, 0, 3), -47, 0.225),
  (1.75, (8, 8, 0, 3), -57, 0.254),
  (2, (7, 7, 0, 3), -77, 0.137),
  (2.25, (7, 7, 0, 3), -89, 0.138),
  (2.5, (7, 7, 0, 3), -101, 0.139),
  (2.75, (7, 7, 0, 3), -114, 0.14),
  (3, (7, 7, 0, 3), -126, 0.142),
  (3.25, (7, 7, 0, 3), -139, 0.144),
  (3.5, (7, 7, 0, 3), -152, 0.146),
  (3.75, (7, 7, 0, 3), -165, 0.149),
 ],
 'N7': [
  (0, (7, 14, 0, 4), -6, 0.114),
  (0.5, (8, 8, 0, 3), -10, 0.147),
  (0.75, (7, 8, 0, 3), -19, 0.158),
  (1, (8, 8, 0, 3), -28, 0.176),
  (1.25, (8, 8, 0, 3), -37, 0.199),
  (1.5, (8, 8, 0, 3), -47, 0.225),
  (1.75, (8, 8, 0, 3), -57, 0.254),
  (2, (7, 7, 0, 3), -77, 0.135),
  (2.25, (7, 7, 0, 3), -89, 0.135),
  (2.5, (7, 7, 0, 3), -101, 0.136),
  (2.75, (7, 7, 0, 3), -114, 0.136),
  (3, (7, 7, 0, 3), -127, 0.138),
  (3.25, (7, 7, 0, 3), -139, 0.14),
  (3.5, (7, 7, 0, 3), -152, 0.142),
  (3.75, (7, 7, 0, 3), -165, 0.145),
 ],
 'N8+': [
  (0, (6, 12, 2, 2), -6, 0.114),
  (0.5, (8, 9, 3, 3), -10, 0.147),
  (0.75, (8, 9, 3, 3), -19, 0.158),
  (1, (8, 9, 3, 3), -28, 0.176),
  (1.25, (9, 9, 3, 3), -37, 0.199),
  (1.5, (9, 9, 3, 3), -47, 0.225),
  (1.75, (9, 9, 3, 3), -57, 0.254),
  (2, (8, 8, 3, 3), -77, 0.134),
  (2.25, (8, 8, 3, 3), -89, 0.134),
  (2.5, (8, 9, 3, 3), -101, 0.134),
  (2.75, (8, 9, 3, 3), -114, 0.134),
  (3, (7, 8, 4, 3), -127, 0.136),
  (3.25, (7, 8, 4, 3), -140, 0.137),
  (3.5, (8, 8, 4, 3), -153, 0.14),
  (3.75, (8, 8, 4, 3), -166, 0.142),
 ],
 'B': [
  (4, (8, 8, 3, 2), -179, 0.136),
  (4.25, (8, 8, 3, 2), -192, 0.137),
  (4.5, (8, 8, 3, 2), -206, 0.138),
  (4.75, (8, 8, 3, 2), -219, 0.139),
  (5, (7, 8, 2, 2), -233, 0.137),
  (5.25, (8, 8, 2, 2), -246, 0.138),
  (5.5, (8, 8, 2, 2), -260, 0.139),
  (5.75, (8, 8, 2, 2), -274, 0.139),
  (6, (7, 8, 2, 2), -287, 0.139),
  (6.25, (7, 8, 2, 2), -301, 0.14),
  (6.5, (7, 8, 2, 2), -315, 0.14),
  (6.75, (7, 8, 2, 2), -329, 0.141),
  (7, (7, 8, 2, 2), -343, 0.141),
  (7.25, (7, 8, 2, 2), -357, 0.141),
  (7.5, (7, 8, 2, 2), -370, 0.142),
  (7.75, (7, 8, 2, 2), -384, 0.142),
 ],
}

CAP=((4,.01),(5,.003),(6,.001),(7,.0005))        # mu/(2g) below these values for g >= 4,5,6,7 (section 2)

COUNT=0
def check(name,ok,info=""):
    global COUNT
    if not ok: print("FAIL  "+name+"  "+info); sys.exit(1)
    COUNT+=1; print("PASS  "+name+("  ["+info+"]" if info else ""),flush=True)

def slab(tag,g1,D,E0,re,maxn=4000,claim=None):
    """certify one slab; returns (ok, boxes, certified boxes)"""
    if tag=="B":
        cap=max(c for c in CAP if c[0]<=g1)[1]; n1,n2=Fr(0),Fr(2*cap/g1*(1+1e-9))
    elif tag=="N8+": n1,n2=Fr(0),Fr(1,64)
    else: n1=n2=Fr(1,int(tag[1:])**2)
    sig=g1==0
    rn=float(n2-n1)/2*(1+1e-9); rz=float(n2)/8*(1+1e-9)
    n0=round((n1+n2)/2*2**NB); z0=round(n2/8*2**NB)
    # the e-window must contain L <= E <= U on the whole slab (L,U decrease in g)
    k=0 if sig else 51/64; w=.5 if sig else .25; gc=0 if sig else g1+.125; M=400
    c0=E0/64+k*gc
    for i in range(M):
        a,b=g1+w*i/M,g1+w*(i+1)/M
        if Uup(a,float(n2))+k*b>c0+re-1e-9 or Llow(b)+k*a<c0-re+1e-9: return False,-1,0
    C=Cell(D,E0,int(gc*64),n0,z0,re,.5 if sig else .125,rn,rz,K=50 if sig else 60,sig=sig)
    r=run(C,[(-re,re),(0.,.25) if sig else (-.125,.125),(-rn,rn),(-rz,rz)],maxn)
    return r[2] is None,r[0],r[1]

def spin_ground(N,c,lam,which=0):
    """eigenvalue number `which` of (Jx-c)^2-lam Jz, J=N-1/2, by Sturm bisection"""
    J=N-.5; n=2*N; dg=[(-J+i-c)**2 for i in range(n)]; o=[lam*lam*(N*N-(i-N+1)**2)/4 for i in range(n-1)]
    lo,hi=-lam*N-1,(J+abs(c))**2+lam*N+1
    for _ in range(70):
        x=(lo+hi)/2; cnt=0; p=1.
        for i in range(n):
            p=dg[i]-x-(o[i-1]/p if i else 0.)
            if p==0: p=1e-300
            cnt+=p<0
        if cnt>which: hi=x
        else: lo=x
    return (lo+hi)/2
def phi(E,g,nu,ze):
    q=2**40; f=lambda x,s:round(Fr(x)*s)
    return jet(Ring((0,0,0,0)),(f(E,q),f(g,q),f(nu,2**NB),f(ze,2**NB)),0,60,40)[0,0,0,0]/ONE
def minimise(N,lam):
    a,b=0.,.5; r=(5**.5-1)/2
    for _ in range(60):
        x,y=b-r*(b-a),a+r*(b-a)
        if spin_ground(N,x,lam)<=spin_ground(N,y,lam): b=y
        else: a=x
    return (a+b)/2

def section1():
    print("--- 1. Cross-checks against the spin matrices (floating point, independent of the proof)")
    worst=0.; cnt=0
    for N,c,lam in((2,.3,.5),(2,.45,.9),(3,.1,.4),(4,.25,.7),(6,.4,.3)):
        for w in range(2*N):
            E=spin_ground(N,c,lam,w); worst=max(worst,abs(phi(E,lam*N,1/N**2,(c/N)**2)+2*math.cos(2*PI*c))); cnt+=1
    check("Phi(E) = -2cos(2 pi c) at all %d eigenvalues of 5 spin matrices"%cnt,worst<1e-6,"max error %.1e"%worst)
    # e''(s) by differences of the matrix problem versus the formula used in the proof
    for N,g in((2,1.0),(2,1.3),(4,1.5)):
        s=(g/N)**2; h=1e-3*s; c=minimise(N,g/N); t=c*c
        ev=lambda ds,dt:spin_ground(N,math.sqrt(t+dt),math.sqrt(s+ds)); k=2e-3*max(t,.02)
        E0=ev(0,0); Ess=(ev(h,0)-2*E0+ev(-h,0))/h**2; Ett=(ev(0,k)-2*E0+ev(0,-k))/k**2
        Est=(ev(h,k)-ev(h,-k)-ev(-h,k)+ev(-h,-k))/(4*h*k)
        nu=1/N**2; ze=nu*t
        D=(6,6,0,4); C=Cell(D,round(E0*64),round(g*64),2**NB//N**2,round(Fr(ze)*2**NB),.03,.03,0,.002,kap=0,K=60)
        prep(C); x=(E0-C.E0,g-C.g0,0,ze-C.z0); P=[a.c for a in evA(C,[(v,v) for v in x])[0]]
        p,PE,PG,PEE,PEG,G2,PZ,PZE,PZG=P
        u=-PG/(2*g)/PE; Z=u*u*PEE+2*u*PEG/(2*g)+G2/(4*g**3); Y=u*PZE+PZG/(2*g)
        th=2*PI*c; ht=4*PI**2*math.sin(th)/th; a=(nu*PZ-ht)/ht
        r1=Ess*nu*nu*-PE/Z-1; r2=Est*nu*-PE/(nu*Y)-1
        check("N=%d g=%.1f: critical equation, E_ss and E_ts formulas"%(N,g),max(abs(a),abs(r1),abs(r2))<2e-3 and Ett>0 and Ess*Ett>Est**2,
              "c*=%.4f, E_ts^2/(E_ss E_tt)=%.3f"%(c,Est**2/(Ess*Ett)))

def geo(a,b,q):
    r=[a]
    while r[-1]<b: r.append(min(b,r[-1]*q))
    return list(zip(r,r[1:]))
def section2():
    print("--- 2. Step 1: S(g,m) >= 1 excludes c != 0  (m = mu/2g; valid for all g >= g0)")
    v=[S1(4,a,b) for a,b in geo(.01,.5,1.35)]; check("g >= 4, 0.01 <= m <= 0.5",min(v)>1,"min S = %.2f"%min(v))
    v=S1tail(4,.5); check("g >= 4, m >= 0.5",v>1,"S = %.2f"%v)
    for g0,a,b in((5,.003,.01),(6,.001,.003),(7,.0005,.001),(8,.0002,.0005)):
        v=min(S1(g0,x,y) for x,y in geo(a,b,1.5)); check("g >= %d, %g <= m <= %g"%(g0,a,b),v>1,"min S = %.2f"%v)
    th,w,K=growth(.5*fm(.0002)*(1+1e-9),4*math.sqrt(8/(2*1.0002)))
    c=1-d*math.sqrt(1.0002/16); l=PI*4**.25-PI/math.sqrt(th)
    v=.0002*math.sqrt(2/(8*1.0002))*K*math.exp(2*w*l)*c*c/(4*PI*math.sqrt(d)*(c+.0002))
    check("g >= 8, 0.0016/g <= m <= 0.0002, hence mu < 0.0032",v>1 and w*PI/2*2**.5>=1.5,"S = %.2f"%v)

def below(x,odd,g=Fr(8),n=14):
    """number of Neumann eigenvalues of -u''-g cos u on (-pi,pi) below x (one parity), exact pivots"""
    cnt=0;p=None
    for k in range(n):
        dg=Fr(2*k+1,2)**2+(g/2 if k==0 else 0) if odd else Fr(k*k)
        o2=g*g/4*(2 if k==1 and not odd else 1)
        p=dg-x-(o2/p if p is not None else 0); cnt+=p<0
    nxt=Fr(2*n+1,2)**2 if odd else Fr(n*n)
    assert p>=g/2 and nxt-x>=g                 # all later pivots stay >= g/2
    return cnt
def section3():
    print("--- 3. Final inequality for all g >= 8")
    def quot(l):                               # Rayleigh quotients of the two trial functions on |x|<=l
        e=math.exp(-l*l/2); r=math.sqrt(PI)
        return (1+e*e*2*l**3/3/(r-e*e/l-2*e*math.sqrt(2*PI)),
                3+e*e*2*l**5/5/(r/2-e*e*(l+1/(2*l))-2*e*math.sqrt(2*PI)))
    l=lambda g:PI*(g/2)**.25*(1-1e-12)          # both quotients decrease in l for l >= pi
    check("trial-function constants of (5.2),(5.3)",quot(l(2))[0]<1.001 and quot(l(4))[0]<1.0001 and quot(l(8))[1]<3.0001,
          "%.6f, %.6f, %.6f"%(quot(l(2))[0],quot(l(4))[0],quot(l(8))[1]))
    n=(Fr(283,100),Fr(454,100),Fr(605,100))
    v=[below(2*x-8,0)+below(2*x-8,1) for x in n]
    check("Neumann levels at g=8: n_2,n_3,n_4 >= -8+2*(2.83,4.54,6.05)",all(a<=j for a,j in zip(v,(1,2,3))),"counts %s"%v)
    s=2.; n2,n3,n4=map(float,n)
    low=lambda k2:max((n4-d3)*s,(1-d3/n4)*k2)
    T=1/((n3-d3)*s)+1/((n4-d3)*s)+sum(2/low((q+.5)**2) for q in range(2,50))+2/(1-d3/n4)/50
    de=.4; ok=1/de-1/((n2-d)*s-de)-T>0
    C=1/de+sum(1/((v-d)*s) for v in(n2,n3,n4))+sum(1/max((n4-d)*s,(1-d/n4)*(j-1)**2/4) for j in range(5,100))+4/(1-d/n4)/98.5
    check("spectral sum C_1(a) <= 4.05",ok and C<4.05,"C = %.3f"%C); C=4.05
    mu=.0032;g=8.;q=C*(mu/2+math.sqrt(mu)/2);y=math.exp(q);m=.0002
    c=1-d*math.sqrt((1+m)/(2*g)); rho=(1-q*y)*c*c/(2*g*(c+m))
    br=C/(2*g*g)+1/(4*g**3)+y*mu*C**3*(1/4+C/48)/g+mu/g**2*y*(C*C/8+C**3/48)
    th,w,K=growth(.5,8.); B8=PI*.5/math.sqrt(d)*K
    lhs=36*g**3*(1/g**2+br/rho)**2; rhs=B8*(1-q*y)*(c-.5)
    check("36 g^3 (1/g^2 + ell)^2 < B (1-qy)(X-1/2) at g=8, ratio decreasing in g",lhs<rhs and w*PI/2*2**.5>=3.5,"%.3g < %.3g, B >= %.3g"%(lhs,rhs,B8))

def section4(part=0,parts=1):
    print("--- 4. Complete cover of 0 < g <= 8  (nu = 1/N^2, N = J+1/2)")
    jobs=[(t,)+r for t in PLAN for r in PLAN[t]]
    names={"N8+":"J >= 15/2 (all nu <= 1/64)","B":"every J, mu/2g below the caps of section 2"}
    for t in PLAN:
        gs=[r[0] for r in PLAN[t]]
        want=[4+i/4 for i in range(16)] if t=="B" else [0]+[i/4 for i in range(2,16)]
        assert gs==want                          # slabs [0,1/2],[1/2,3/4],...,[15/4,4]  or  [4,17/4],...,[31/4,8]
        tot=ok=cnt=0
        for i,j in enumerate(jobs):
            if j[0]!=t or i%parts!=part: continue
            good,n,o=slab(*j); tot+=n; ok+=o; cnt+=1
            if not good: check("slab %s g=%g"%(t,j[1]),False)
        if parts==1 or tot: check("%-4s %s: g in %s"%(t,names.get(t,"J = %d/2"%(2*int(t[1:])-1) if t[1:].isdigit() else ""),"[4,8]" if t=="B" else "(0,4]"),
              True,"%d slabs, %d boxes, %d certified, rest excluded"%(cnt,tot,ok))

def section5():
    global K1,K2
    print("--- 5. Negative controls: each false claim must be rejected")
    tight=[r for r in PLAN["N2"] if r[0]==1.25][0]
    a,b=K1,K2; K1,K2=a/3,b*3
    r=slab("N2",*tight,maxn=600); K1,K2=a,b
    check("(C1),(C2) strengthened by a factor 3 are not certified at J=3/2",not r[0])
    r=slab("N1",1.0,(9,9,0,8),-28,.32,maxn=600)
    check("J=1/2 is not certified (G is linear there, so strict convexity is false)",not r[0] and r[1]>0)
    r=slab("N2",1.25,(3,3,0,2),tight[2],tight[3],maxn=600)
    check("too low Taylor degrees are not certified (truncation bounds are active)",not r[0])
    r=slab("N2",tight[0],tight[1],tight[2]+20,tight[3])
    check("a cell that misses part of the energy window is rejected",r==(False,-1,0))
    check("step 1 is not claimed for small mu: S(4, 0.001) < 1",S1(4,.001,.00135)<1)
    E=spin_ground(2,.3,.5)
    check("identity fails for a wrong spin (N=3 potential, N=2 energy)",abs(phi(E,1.0,1/9,.09/9)+2*math.cos(.6*PI))>1e-2)
    check("Neumann count rejects a level set too high (n_2 >= -8+2*2.9)",below(Fr(-22,10),0)+below(Fr(-22,10),1)>1)

if __name__=="__main__":
    if len(sys.argv)==4 and sys.argv[1]=="--part":
        section4(int(sys.argv[2]),int(sys.argv[3])); print("PART DONE")
    elif len(sys.argv)==2 and sys.argv[1]=="--quick":
        section1();section2();section3();section5(); print("QUICK DONE (section 4 not run)")
    elif len(sys.argv)==1:
        section1();section2();section3();section4();section5()
        print("\nALL CHECKS PASSED"); print("%d checks"%COUNT)
    else: sys.exit(__doc__)
