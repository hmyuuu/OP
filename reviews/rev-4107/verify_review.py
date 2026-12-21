#!/usr/bin/env python3
"""Independent PC-10058 audit. Python 3.9+ standard library. No downloads.
Default: construct new witnesses from scratch. With --pinned-dir DIR: also
audit DIR/certificate.json as untrusted data. No submitted code is loaded.
Rational checks stay enabled under python -O. Floats guide witness searches
and illustrate a separate numerical profile. They never certify inequalities.
"""
import argparse
import hashlib
import json
import math
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement as multisets, product
from math import comb, factorial, isqrt, prod
from pathlib import Path


class Failure(ValueError):
    pass


def need(condition, reason):
    if not condition:
        raise Failure(reason)


def reject(name, fn, why):
    try:
        fn()
    except Failure as error:
        need(why in str(error), 'unexpected failure: ' + str(error))
        print('REJECTED', name, '|', error)
        return
    raise Failure('mutation survived: ' + name)


def approx(q):
    return '%.13g' % q


tau, delta, c4 = F(37,1000), F(317,250000), F(35,27)
X, Y, xf, xm, y0, dj = F(6,25), F(1,25), F(47,500), F(7,50), F(3,1000), F(33,10000)
B, K0 = F(7,3), F(201,100)
a0, a1, a2 = F(-349326320,6605027), F(2073785,46189), F(-228308787,6605027)
b0, b1 = F(-172,63), F(143,63)


def core():
    # An independent pi interval: atan(1/2)+atan(1/3)=pi/4.
    def atan(n, count):
        return sum(F((-1)**i, (2*i+1)*n**(2*i+1)) for i in range(count))
    pl, ph = (4*(atan(2,n)+atan(3,n)) for n in (60,61))
    need(3 < pl < ph < F(22,7) and ph-pl < F(1,10**36), 'pi bracket')
    def moment(d,k):
        return F(prod(range(1,2*k,2)),prod(range(d,d+2*k,2)))
    m2,m4,m6 = (moment(4,k) for k in (1,2,3))
    h3 = m6-m4+m2/4
    need((m2,m4,m6,h3)==(F(1,4),F(1,8),F(5,64),F(1,64)), 'S3 moments')
    hemi = F(2,5)**2+9*F(1,5)**2
    need(hemi==F(13,25) and 1-c4*hemi==F(44,135), 'hemisphere')
    def ratio(t,eps):
        c = c4/(1-t)
        den = (1-t)*(1-hemi*c)+eps
        num = (1-t)*(m2-c*m4)*F(9,16)
        need(num==(19-54*t)/384 and num>0 and den==F(44,135)-t+eps>0, 'ratio')
        return num/den
    new,old,threshold = ratio(tau,delta),ratio(F(7,200),F(1173,10**6)),ratio(F(0),F(0))
    need(c4/(1-tau)==F(35000,26001) and c4/(1-F(7,200))==F(7000,5211), 'kernel')
    need((new,old,threshold)==(F(9563625,62681888),F(9624375,63093368),F(855,5632)), 'coefficient')
    need(comb(6,3)==20,'rank')
    def bounds(label,q,lo,hi):
        l,r=q*pl**2,q*ph**2
        need(F(lo)<l<r<F(hi), 'decimal '+label)
        print(label, q, '* pi^2 strictly in', (lo,hi))
    bounds('new',new,'1.505844804648','1.505844804649')
    bounds('prior',old,'1.505527076280','1.505527076281')
    bounds('gain',new-old,'0.0003177283','0.0003177284')
    bounds('threshold',threshold,'1.4983152988','1.4983152989')
    for root,lo,hi in [(500,'1.5058327579','1.5058327580'),(1000,'1.5058417929','1.5058417930')]:
        bounds('N='+str(root**3-1), new*(1-F(1,root**2))**2, lo,hi)
        need(F(lo)>old*ph**2,'finite comparison')
    # Only the last division, conditional on the cited MTM upper-bound table.
    rho=F(1,10000)
    den=F(16244732386428635624191-13450377808507490-102847152124336616,10**22)+3*rho
    upper=(ph**2/4+rho*ph/(2*F(266903011,10**9)))/den
    need(den>0 and upper < F('1.5189856861370'), 'MTM upper division')
    print('MTM upper table implies final division below 1.5189856861370')
    # At correlation t, conditional averaging a harmonic cubic gives
    # t^3 - t(1-t^2) = 2t^3-t, half each of cos(phi), cos(3phi).
    dual=F(9,8)
    mix=(dual+1)/2
    w=mix/dual
    need(w==F(17,18) and mix*8==F(17,2) and F(1,32)/4==h3/2, 'circle')
    alpha,beta = m2-c4*m4,c4*F(6,4*6*8)
    drop=alpha+w*beta-tau/4
    a=4*(alpha-w*beta)
    c=1-c4*hemi-8*mix*beta*F(9,16)
    b=2*beta/h3
    need(F(175,864)-8*mix*beta*F(9,16)==F(245,27648)
         and a-F(41,216)==F(35,3888) and F(245,27648)==F(63,64)*F(35,3888),'spectral comparison')
    need(drop>0 and a>tau and (a,c,b)==(F(773,3888),F(18281,138240),F(140,27)), 'spectral')
    H=lambda x:c-tau-(a-tau)*(1-x)**2
    vertex=(b*(F(1,10)+Y)-2*(a-tau))/(b/2-2*(a-tau))
    sx,sy=H(X)+delta,H(vertex)+b*(vertex/2-F(1,10)-Y)**2+delta
    need(X/2-F(1,10)<=Y and b/4>a-tau and 0<vertex<X and min(sx,sy)>0,'spectral cuts')
    print('spectral margins',approx(sx),approx(sy),'vertex',approx(vertex),'discarded coefficient',approx(drop))
    print('gain at X',approx(beta*(63-64*(1-X)**2)/288),'phi(xf)',approx(phi(xf)),'phi(X)',phi(X))
    reject('raise claimed decimal',lambda: need(new*ph**2>F('1.505844804649'),'outside pi bracket'),'outside')


@lru_cache(None)
def interpolation(n,offset,left,right):
    """Rows turn n+1 values at offset+i into Bernstein coefficients.
    Send x=(left+right*t)/(1+t) through the Lagrange polynomials,
    clear (1+t)^n and divide the coefficient of t^j by C(n,j).
    """
    columns=[]
    for i in range(n+1):
        p=[1]
        for k in range(n+1):
            if k==i:
                continue
            a,b=left-offset-k,right-offset-k
            p=[a*v+b*u for u,v in zip([0]+p,p+[0])]
        den=(-1)**(n-i)*factorial(i)*factorial(n-i)
        columns.append([F(v,den*comb(n,j)) for j,v in enumerate(p)])
    return list(zip(*columns))


def transform(rows,values):
    return [sum(a*b for a,b in zip(row,values) if a and b) for row in rows]


def bern_min(func,lo,hi,n=6,parts=1):
    # Sample n+1 exact values per segment. Degree follows from the formula.
    matrix=interpolation(n,0,0,n)
    step=(hi-lo)/(parts*n)
    values=[func(lo+step*i) for i in range(parts*n+1)]
    return min(min(transform(matrix,values[i:i+n+1])) for i in range(0,n*parts,n))


def meridians():
    # X=(1-rho^5)/5 and Y=z-2z^3/3+z^5/5, multiplied by 15D.
    def XY(s):
        w=1+s*s
        return w**5,3*(w**5-(1-s*s)**5),15*(2*s)*w**4-10*(2*s)**3*w**2+3*(2*s)**5
    def H(u,v):
        a,b,c=XY(u*v)
        d,e,f=XY(v)
        plus=b*d+a*e
        num=6000*a*d*plus-700*(b*d-a*e)**2-100*(c*d+a*f)**2-201*plus**2
        return F(num,v*v)
    # Numerator degree <=(20,40), O(v^2). Grid avoids v=0.
    table=[[H(u,v) for u in range(21)] for v in range(1,40)]
    half,quarter=F(1,2),F(1,4)
    mins=[]
    for a,b,c,d in [(half,1,0,1),(0,half,0,half),(0,quarter,half,1),(quarter,half,half,1)]:
        rows=interpolation(20,0,a,b)
        cols=interpolation(38,1,c,d)
        arr=[transform(rows,t) for t in table]
        grid=[transform(cols,t) for t in zip(*arr)]
        need(grid[0][0]==(H(a,c) if c else 90000*(a-1)**2), 'H corner')
        mins.append(min(map(min,grid)))
    need([math.floor(v) for v in mins]==[0,7236,12970,9956], 'H Bernstein')
    print('H four minima', *mins)
    # At two identical full intervals X=1/5 and Y=8/15.
    reject('K0=3 at two full intervals',lambda:need(F(8,15)**2+3*F(1,5)**2<=F(2,5),'interval surplus'),'surplus')


# Sparse polynomials in either three spatial variables or seven coefficients.
def add(*terms):
    z=defaultdict(int)
    for p in terms:
        for k,v in p.items():
            z[k]+=v
    return {k:v for k,v in z.items() if v}


def scale(p,s):
    return {k:v*s for k,v in p.items() if v*s}


def mul(p,q):
    out=defaultdict(int)
    for i,a in p.items():
        for j,b in q.items():
            out[tuple(x+y for x,y in zip(i,j))]+=a*b
    return {k:v for k,v in out.items() if v}


@lru_cache(None)
def monomial(index):
    if any(t%2 for t in index):
        return F(0)
    return F(prod(prod(range(1,n,2)) for n in index),prod(range(1,sum(index)+2,2)))


def ip(p,q):
    return sum(v*monomial(k) for k,v in mul(p,q).items())


def integrate(p):
    return sum(v*monomial(k) for k,v in p.items())


def harmonic_check():
    # Real solid harmonics ordered by azimuthal frequency. Pairwise orthogonal.
    xyz=[{tuple(int(i==j) for j in range(3)):1} for i in range(3)]
    x,y,z=xyz
    xx,yy,zz=[mul(t,t) for t in xyz]
    q2=[add(scale(zz,2),scale(xx,-1),scale(yy,-1)),mul(x,z),mul(y,z),add(xx,scale(yy,-1)),mul(x,y)]
    m1=add(scale(zz,4),scale(xx,-1),scale(yy,-1))
    basis=[mul(z,add(scale(zz,2),scale(add(xx,yy),-3))),mul(x,m1),mul(y,m1),
           mul(z,q2[3]),mul(z,q2[4]),mul(x,add(xx,scale(yy,-3))),mul(y,add(yy,scale(xx,-3)))]
    for group in [basis,q2]:
        for i,p in enumerate(group):
            lap=defaultdict(int)
            for k,v in p.items():
                for j,n in enumerate(k):
                    if n>=2:
                        key=list(k)
                        key[j]-=2
                        lap[tuple(key)]+=v*n*(n-1)
            need(not any(lap.values()) and ip(p,p)>0 and all(ip(p,q)==0 for q in group[:i]),'harmonic basis')
    def project(p,group):
        return add(*(scale(b,ip(p,b)/ip(b,b)) for b in group))
    def labels(group,order):
        return {tuple(I.count(j) for j in range(7)):
                scale(group[I],F(factorial(order),prod(factorial(I.count(j)) for j in range(7))))
                for I in group}
    def powers(d):
        out={}
        for ids in multisets(range(7),d):
            poly={(0,0,0):1}
            for i in ids:
                poly=mul(poly,basis[i])
            out[ids]=poly
        return labels(out,d)
    def norm2(coeff):
        pairs=list(coeff.items())
        ans=defaultdict(int)
        for i,(k,p) in enumerate(pairs):
            for j,(l,q) in enumerate(pairs[:i+1]):
                ans[tuple(a+b for a,b in zip(k,l))]+=(1 if i==j else 2)*ip(p,q)
        return {k:v for k,v in ans.items() if v}
    h,h2,h3=(powers(d) for d in (1,2,3))
    N={k:integrate(v) for k,v in h2.items() if integrate(v)}
    N2=mul(N,N)
    V=add(norm2(h2),scale(N2,-1))
    W={k:project(v,q2) for k,v in h2.items()}
    Q={}
    for i,p in h.items():
        for j,q in W.items():
            key=tuple(a+b for a,b in zip(i,j))
            Q[key]=add(Q.get(key,{}),project(mul(p,q),basis))
    Q2=norm2(Q)
    D2=norm2({k:add(p,scale(project(p,basis),-1)) for k,p in h3.items()})
    need(norm2(W)==add(scale(N2,b0),scale(V,b1)), 'quartic projection')
    N3,NV=mul(N2,N),mul(N,V)
    def identity(a):
        need(D2==add(scale(N3,a0),scale(NV,a),scale(Q2,a2)), 'sextic coefficients')
    identity(a1)
    # Tensor T extracted from the coefficient of each homogeneous monomial.
    def tensor(i,j,k):
        ijk=(i,j,k)
        powers=tuple(ijk.count(m) for m in range(3))
        factor=F(prod(factorial(t) for t in powers),6)
        return {l:p[powers]*factor for l,p in h.items() if powers in p}
    L={(i,j):add(*(mul(tensor(i,k,l),tensor(j,k,l)) for k,l in product(range(3),repeat=2)))
       for i,j in product(range(3),repeat=2)}
    tr=add(*(L[i,i] for i in range(3)))
    tr2=add(*(mul(p,p) for p in L.values()))
    need(N==scale(tr,F(2,35)) and norm2(h2)==add(scale(mul(tr,tr),F(4,715)),scale(tr2,F(24,5005))),'tensor identities')
    need((F(4,715)+F(24,5005)/3)/F(2,35)**2-1==-b0/b1==F(172,143),'chi lower')
    weights=Counter(map(sum,multisets(range(-3,4),6)))
    need((weights[0],weights[1])==(58,55),'weights')
    (a,b,c),(d,e,f),(g,i,j)=[[p.get(tuple(6*int(k==n) for k in range(7)),0) for p in (N3,NV,Q2)] for n in (0,3,5)]
    det=a*(e*j-f*i)-b*(d*j-f*g)+c*(d*i-e*g)
    need(det==F(-33554432,15650083589765625),'invariant determinant')
    print('S2 identities, all 28/210/924 degree 2/4/6 coefficients, weights 58-55, determinant',det)
    # One rational harmonic near the exploratory log's chi^2=1.28.
    n,v,d=[sum(c*F(6177,10000)**k[5] for k,c in p.items() if k[0]+k[5]==degree)
           for degree,p in [(2,N),(4,V),(6,D2)]]
    print('Example only, chi^2',approx(v/n**2),'Gamma',approx(d/(v*n)),'g0',approx(gamma(v/n**2)))
    reject('a1 increased by 1/46189',lambda:identity(a1+F(1,46189)),'sextic')


def phi(x):
    return x*x*(9+x)/27


def dphi(x):
    return x*(6+x)/9


# Maximize the horizontal and vertical quadratic forms directly.
def horizontal(v):
    return 3*c4+v+v*v/(1-tau-v)


C0=horizontal(F(7,9)-F(2,9))
C1=horizontal(F(7,9))
Dv=c4-1+tau+(1-tau)**2/(F(2,9)-tau)


def P(x,y,K,C):
    return ((1-c4*F(13,25))-(1-x)**2+c4*((F(2,5)-y)**2+(F(3,5)-x+y)**2)
            -tau*x*(2-x)-C*y*(x-y)/3-(Dv+C*C/(18*c4))*y*y
            -F(4,9)*(x-y)+2*K*(x-y)**2/27)


def dy(x,y,K,C):
    return (P(x,y+1,K,C)-P(x,y-1,K,C))/2


def jcoef(x,K):
    return F(4,9)-4*K*x/27


def tangent(T,A):
    r=77*T/6
    need(0<=r<1 and 0<=A<B and B*T<1 and B-(B-A)*(1-r)**2<=K0
         and (7+A)/5+2*(B-A)*T<=2 and A/5+(B-A)*T<1,'tangent hypotheses')


def coarse():
    need(0<tau<F(2,9) and C0==F(185,36)+F(25,16)*F(4,9)*tau/(F(4,9)-tau)
         and C1==F(42,9)+F(49,81)/(F(2,9)-tau)
         and Dv==F(259,54)+F(49,4)*F(2,9)*tau/(F(2,9)-tau),'square completions')
    need(0<xf<xm<X<1 and phi(xf)<y0<phi(X)<Y and dphi(X)==F(104,625),'cuts')
    need((7+K0)/5<2 and K0/5<1 and B*11==2/F(6,77),'two-interval bounds')
    tangent(xm/3,F(0))
    need(F(3,2)*(B+F(9,2))/(1-B*xf/3)**2 < 12 and dy(0,1,B+12,C1)<dy(0,0,B+12,C1),'generic lemma slopes')
    print('square completions C0 C1 Dv',C0,C1,Dv)
    for lo,hi,K,fn in [(F(0),xf,B,lambda x:y0),(xf,xm,B,phi),(xm,X,K0,phi)]:
        need(dy(0,0,K,C0)==F(26,27)>max(dy(1,0,K,C0),dy(0,1,K,C0))
             and jcoef(X,K)>=dphi(X),'coarse slopes')
        m=bern_min(lambda x:P(x,fn(x),K,C0)+delta,lo,hi,2 if lo==0 else 6,16)
        n=bern_min(lambda x:P(x,Y,K,C0)+delta,lo,hi,2,16)
        need(min(m,n)>0,'coarse endpoint')
        print('coarse',lo,hi,'low/high',approx(m),approx(n))
    need(dy(xf,y0,B,C0)>0 and jcoef(xf,B)>dphi(xf),'large j derivative')
    jmin=bern_min(lambda x:P(x,phi(x),B,C0)+delta+dj*(jcoef(x,B)-dphi(x)),F(0),xf,6,128)
    need(jmin>0,'large j branch')
    print('large j, entire [0,0.094], margin',approx(jmin))
    reject('omit j credit',lambda:need(P(F(7,200),phi(F(7,200)),B,C0)+delta>=0,'coarse deficit at x=0.035'),'coarse deficit')


def gamma(t):
    return (a0+a1*t+a2*(b0+b1*t)**2)/t


def dg(t):
    return a2*b1*b1-(a0+a2*b0*b0)/t**2


def chi_grid():
    end=F(3,2)
    need(a2<0 and a0+a2*b0*b0<0 and max(gamma(end),dg(end))<0,'concavity')
    pts=[-b0/b1]+[F(i,240) for i in range(289,361)]
    cells={}
    unit=10**6
    for i,(l,r) in enumerate(zip(pts,pts[1:])):
        t=(l+r)/2
        upper=gamma(t)+abs(dg(t))*(r-l)/2
        if upper<0:
            continue
        m=F(isqrt(int(unit**2*l)),unit)
        p=F(isqrt(int(unit**2*r))+1,unit)
        g=F(int(unit*upper)+1,unit)
        need(1<m and m*m<=l<r<=p*p and p<6/m and g>=upper,'chi rounding')
        cells[i]=(m,p,g)
    need(len(cells)==67 and list(cells)==list(range(67)), 'chi cover')
    print('chi^2 cover',len(pts)-1,'active',len(cells),'excluded from',pts[67],'to',end)
    return pts,list(cells),list(cells.values())


def setup(l,r,k):
    K=B+k
    T=(r-phi(r))/3
    t=max(F(0),(l-y0-dj)/3)
    need(0<=t<=T and 77*T<6 and phi(r)<=y0,'theta range')
    A=B-(B-K0)/(1-77*T/6)**2
    tangent(T,A)
    dymin=dy(r,y0,K,C1)
    need(dy(0,0,K,C1)==F(26,27)>max(dy(1,0,K,C1),dy(0,1,K,C1))
         and 0<dymin<=1 and jcoef(r,K)>=dphi(r),'fine slopes')
    q=A+F(9,2)*dymin*(1-dphi(r))
    need(0<q and (B+7+max(1,(A+7)/q)*k)*T<2,'positive harmonic norm')
    return t,T,A,q,k


def cubic_positive(a,b,c,d,l,r):
    """Strict positivity at endpoints and each possible interior minimum.
    All arguments rational. Clear coefficient denominators once.
    """
    den=math.lcm(*(z.denominator for z in (a,b,c,d)))
    a,b,c,d=(z.numerator*(den//z.denominator) for z in (a,b,c,d))
    for z in (l,r):
        u,v=z.numerator,z.denominator
        if ((a*u+b*v)*u+c*v*v)*u+d*v**3<=0:
            return False
    if not a:
        return b<=0 or not l<F(-c,2*b)<r or 4*b*d>c*c
    D=b*b-3*a*c
    if D<=0:
        return True
    # The minimum has 3*a*z+b=sqrt(D). Locate it by squared comparisons.
    u,v=sorted((3*a*l+b,3*a*r+b))
    if v<=0 or v*v<=D or (u>=0 and u*u>=D):
        return True
    s=27*a*a*d+2*b**3-9*a*b*c
    return s>0 and s*s>4*D**3


def check_cell(param,cell,witness,where):
    t,T,A,q,k=param
    m,p,g=cell
    lam,c0,c1,c2=witness
    d=(p+1/m)*T
    need(lam>d,'lambda threshold '+where)
    gap=2*m-p*B*T-lam*k-g*T*(2-B*T)/(lam-d)-c0-c2
    need(gap>0,'covariance gap '+where)
    for theta in (t,T):
        for name,l,r,h,e in [('1',-1/m,p,theta*A,7*theta),('2a',m,p,F(0),F(0)),('2b',p,6/m,theta*A,F(0))]:
            # Bound the integrand by e*(p-Z) + 2*(u0+u1 Z)*u
            # - (v0+v1 Z)*u^2. Check the 2x2 determinant after
            # subtracting from the proposed polynomial.
            v0,v1=lam*q-(h+e)*p,h+e
            u0,u1=e*p,1-B*theta-e
            w0,w1=c0-u0,c1+e
            need(v0+v1*l>0 and v1>=0,'curvature '+where)
            valid=cubic_positive(v1*c2,v0*c2+v1*w1-u1*u1,
                                 v0*w1+v1*w0-2*u0*u1,v0*w0-u0*u0,l,r)
            need(valid,'determinant '+name+' '+where)
    return gap


def pinned(directory,grid):
    pts,active,cells=grid
    raw=(directory/'certificate.json').read_bytes()
    cert=json.loads(raw)
    def read(z,scale=1):
        return F(*z) if isinstance(z,list) else F(z,scale)
    need([read(cert[s]) for s in ('tau','delta','X','Y','x_fine','x_mid','Y0','dj')]==
         [tau,delta,X,Y,xf,xm,y0,dj], 'parameter mismatch')
    need([cert[s] for s in ('param_scale','chi_scale','u_scale','k_scale')]==[10**7,10**6,1000,1000],'scales')
    need(list(map(read,cert['chi_t_pts']))==pts and cert['chi_active_indices']==active,'chi grid mismatch')
    rows=cert['intervals']
    def cover(rs):
        last=0
        for row in rs:
            l,r=read(row['u_lo'],1000),read(row['u_hi'],1000)
            need(l==last and l<r,'noncontiguous x partition')
            need(row['k']>=0 and len(row['cells'])==(len(cells) if row['k'] else 0),'wrong cell count')
            last=r
        need(last==xf and len(rs)==60,'x cover')
    cover(rows)
    checks=zeros=0
    margins=[]
    least=(F(10),)
    first=None
    for i,row in enumerate(rows):
        l,r=read(row['u_lo'],1000),read(row['u_hi'],1000)
        k=F(row['k'],1000)
        param=setup(l,r,k)
        margin=bern_min(lambda x:P(x,phi(x),B+k,C1)+delta,l,r,6,16)
        need(margin>0,'fine target '+str(i))
        margins.append((margin,i,l,r,k))
        if not k:
            zeros+=1
            need(r<=F(11,500),'zero k range')
            continue
        for j,(cell,w) in enumerate(zip(cells,row['cells'])):
            witness=tuple(F(z,10**7) for z in w)
            gap=check_cell(param,cell,witness,str((i,j)))
            if first is None:
                first=(param,cell,witness)
            if gap<least[0]:
                least=(gap,i,j,param,cell,witness)
            checks+=6
    need((zeros,checks)==(5,22110),'coverage count')
    m,i,l,r,k=min(margins)
    print('pinned rows',len(rows),'zero k',zeros,'max k',max(a[4] for a in margins),'determinants',checks)
    print('pinned fine minimum',approx(m),'row',i,'interval',l,r,'k',k)
    g,ii,jj,param,cell,w=least
    print('pinned minimum gap',approx(g),'row/cell',ii,jj,'(zero-based)')
    need(m>F(2,10**6) and g>F(201,10**6),'reported margins')
    need(hashlib.sha256(raw).hexdigest()=='74f4fb1dc73fc8aa5bbbb47e1b51908605ab677b1fcba278562d5ffc09e1d0c4','pin digest')
    print('pinned certificate sha256',hashlib.sha256(raw).hexdigest())
    reject('delete x row 1',lambda:cover(rows[:1]+rows[2:]),'partition')
    reject('delete first chi witness',lambda:cover(rows[:5]+[dict(rows[5],cells=rows[5]['cells'][1:])]+rows[6:]),'cell count')
    reject('tightest gap c0 + 0.001',lambda:check_cell(param,cell,(w[0],w[1]+F(1,1000),*w[2:]),str((ii,jj))),'gap')
    p0,cell0,w0=first
    reject('c0 = -1',lambda:check_cell(p0,cell0,(w0[0],F(-1),*w0[2:]),'(5,0)'),'determinant')
    reject('c1 - 0.1',lambda:check_cell(p0,cell0,(w0[0],w0[1],w0[2]-F(1,10),w0[3]),'(5,0)'),'determinant 2b')
    reject('lambda = 0',lambda:check_cell(p0,cell0,(F(0),*w0[1:]),'(5,0)'),'threshold')
    reject('delta - 0.000003',lambda:need(min(P(t,phi(t),B+k,C1)+delta-F(3,10**6) for t in (l,r))>=0,'fine endpoint row '+str(i)),'fine endpoint')
    print('Pinned data PASS')


def fit_parabola(grid):
    """Approximate dual simplex on 3 atoms, E[Z]=0, E[Z^2]=1.
    Interpolate their heights. Insert the point with greatest error,
    dropping whichever atom exhausts its probability first.
    """
    basis=[grid[0],(0.,max(v for x,v in grid if x==0)),grid[-1]]
    for _ in range(40):
        (x,f),(y,g),(z,h)=basis
        d=(g-f)/(y-x)
        c2=((h-g)/(z-y)-d)/(z-x)
        c1=d-c2*(x+y)
        c0=f-x*(c1+x*c2)
        v,w=max(grid,key=lambda pair:pair[1]-pair[0]*(c1+pair[0]*c2))
        if w-v*(c1+v*c2)<=c0+1e-10:
            return c0,c1,c2
        # Evaluate Lagrange polynomials at v and at the target moments.
        ratios=[]
        for i,(a,b,c) in enumerate([(x,y,z),(y,z,x),(z,x,y)]):
            if (v-b)*(v-c)*(a-b)*(a-c)>0:
                ratios.append(((1+b*c)/((v-b)*(v-c)),i))
        basis[min(ratios)[1]]=(v,w)
    raise Failure('dual simplex stalled')


def discover(param,cell,n=48):
    """Find independent rational witnesses. No certificate input."""
    t,T,A,q,k=map(float,param)
    m,p,g=map(float,cell)
    d=(p+1/m)*T
    budget=2*m-p*float(B)*T
    # For each theta upper-bound branch, maximize in u on the search grid.
    data=[]
    for i in range(n*2+1):
        z=-1/m+(p+1/m)*i/n if i<=n else p+(6/m-p)*(i-n)/n
        data.append((z,i<=n))
    data.extend([(0.,True),(p,False),(m,False)])
    lines=[]
    for z,left in data:
        v=max(p-z,0.)*7 if left else 0.
        w=v+(p-z)*A if left or z>p else 0.
        lines.append((z,v,((1-float(B)*t)*z+t*v)**2,t*w,((1-float(B)*T)*z+T*v)**2,T*w))
    def score(lam):
        L=lam*q
        if lam<=d or L<=T*(p+1/m)*(7+A):
            return (-100.,lam,0.,0.,0.)
        pts=[(z,max(t*v+b/(L-c),T*v+e/(L-f))) for z,v,b,c,e,f in lines]
        c0,c1,c2=fit_parabola(pts)
        return (budget-k*lam-g*T*(2-float(B)*T)/(lam-d)-c0-c2,lam,c0,c1,c2)
    # Simple approximate first guess. For difficult cells maximize slack
    # in one dimension. The returned result is always checked exactly.
    guess=min(.44,d*.55+math.sqrt((1/q+2*g*T)/k))
    best=score(guess)
    if best[0]<.003:
        step=.04
        for _ in range(9):
            x=best[1]
            best=max(best,score(x-step),score(x+step))
            if best[0]>.003:
                break
            step*=.5
    slack,lam,c0,c1,c2=best
    return tuple(F(round(u*10**10),10**10) for u in (lam,c0+slack/2,c1,c2))


def rebuild(cells):
    # Piecewise uniform, independently chosen mesh. The smallest k needed
    # at each Bernstein ordinate follows from linearity in k.
    cuts=[F(0),F(21,1000)]+[F(i,1000) for i in range(22,33)]+[F(i,2000) for i in range(65,97)]+[F(i,1000) for i in range(49,61)]+[F(i,1000) for i in range(62,95,2)]
    need(cuts[0]==0 and cuts[-1]==xf and all(l<r for l,r in zip(cuts,cuts[1:])),'new partition')
    gaps=[]
    mins=[]
    count=0
    for l,r in zip(cuts,cuts[1:]):
        nodes=[l+(r-l)*j/6 for j in range(7)]
        base=transform(interpolation(6,0,0,6),[P(x,phi(x),B,C1)+delta for x in nodes])
        slope=transform(interpolation(6,0,0,6),[2*(x-phi(x))**2/27 for x in nodes])
        need(all(b>=0 for b in slope),'Bernstein slopes')
        k=max([F(0)]+[F(math.ceil(10**6*(F(1,10**7)-v)/b),10**6) for v,b in zip(base,slope) if b])
        minimum=bern_min(lambda x:P(x,phi(x),B+k,C1)+delta,l,r)
        need(minimum>0,'new polynomial target')
        mins.append(minimum)
        param=setup(l,r,k)
        if not k:
            continue
        for j,cell in enumerate(cells):
            label='x=[%s,%s], chi=%d'%(l,r,j)
            for n in (48,128,384):
                w=discover(param,cell,n)
                try:
                    gap=check_cell(param,cell,w,label)
                    break
                except Failure:
                    if n==384:
                        raise
            gaps.append(gap)
            count+=6
    need(len(gaps)==4690 and count==6*len(gaps),'new witness count')
    reject('erase regenerated majorant',lambda:check_cell(param,cell,(w[0],0,0,0),label),'determinant')
    print('Offline regeneration PASS | x intervals',len(cuts)-1,'new witnesses',len(gaps),
          'determinants',count,'min P+delta coefficient ~',approx(min(mins)),'gap min',approx(min(gaps)))


def profile(c,n):
    """Exploratory only. Gauss-Legendre integration over height and longitude,
    solving the stationary cubic in tan(b) using the hyperbolic formula.
    All sphere moments divided by mu. No global optimality is assumed.
    """
    def nodes():
        for i in range(1,n+1):
            x=math.cos(math.pi*(i-.25)/(n+.5))
            for _ in range(9):
                p,q=1.,x
                for j in range(2,n+1):
                    p,q=q,((2*j-1)*x*q-(j-1)*p)/j
                slope=n*(p-x*q)/(1-x*x)
                x-=q/slope
            yield (x+1)/2,1/((1-x*x)*slope*slope)
    samples=list(nodes())
    grid=[(z*(1-z*z)*math.sin(math.pi*u/2)/2,w*v) for z,w in samples for u,v in samples]
    M,R,J,H=.95,.397,.553,.04
    for _ in range(200):
        a,b=M-c*R,M-c*J
        scale=2*math.sqrt(b/(3*a))
        factor=18*c*H/(scale*b)
        m=j=h=0.
        for xyz,weight in grid:
            tan=scale*math.sinh(math.asinh(factor*xyz)/3)
            cos=1/math.sqrt(1+tan*tan)
            s=tan*cos
            m+=weight*cos**3
            j+=weight*.6*cos**5
            h+=weight*xyz*(3*s-2*s**3+.6*s**5)
        if abs(H-h)<1e-13:
            break
        M,R,J,H=m,m-j,j,h
    return (1-c/2)*9*math.pi**2/(64*(m*m-c*((m-j)**2+j*j-6*h*h)))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--pinned-dir',type=Path,help='read certificate.json, never run any code there')
    args=ap.parse_args()
    core()
    meridians()
    harmonic_check()
    coarse()
    grid=chi_grid()
    reject('cubic with positive endpoints but negative interior',
           lambda:need(cubic_positive(1,0,-3,1,F(0),F(2)),'interior minimum'),'interior')
    reject('reflected cubic',lambda:need(cubic_positive(-1,0,3,1,F(-2),F(0)),'interior minimum'),'interior')
    if args.pinned_dir is not None:
        pinned(args.pinned_dir,grid)
    rebuild(grid[2])
    print('Independent exact checks PASS')
    for c in (7000/5211,1.36,1.365,1.37):
        print('Exploratory O_h, c=%.9f, ratios n=16/24: %.9f %.9f'%(c,profile(c,16),profile(c,24)))


if __name__=='__main__':
    main()
