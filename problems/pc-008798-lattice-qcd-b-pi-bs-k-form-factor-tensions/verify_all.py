#!/usr/bin/env python3
"""PC-008798. Exact rational checks on published lattice summaries."""
from fractions import Fraction as Q
from math import isqrt
from itertools import product

def check(ok, msg):
    if not ok:
        raise ValueError(msg)

def v(s):
    return list(map(Q,s.split()))

def corr(s, n):
    r = [[Q(i==j) for j in range(n)] for i in range(n)]
    it = iter(v(s))
    for i in range(n):
        for j in range(i+1,n):
            r[i][j] = r[j][i] = next(it)
    check(next(it,None) is None, 'correlation count')
    return r

def cov(sd, r):
    return [[a*b*x for b,x in zip(sd,row)] for a,row in zip(sd,r)]

def add(A,B):
    return [[a+b for a,b in zip(x,y)] for x,y in zip(A,B)]

def dot(a,b):
    check(len(a)==len(b),"dot dimensions")
    return sum(x*y for x,y in zip(a,b))

def mv(A,x):
    return [dot(row,x) for row in A]

def tr(A):
    return list(map(list,zip(*A)))

def mm(A,B):
    return [mv(tr(B),row) for row in A]

def push(X,C):
    return mm(mm(X,C),tr(X))

def eyes(n):
    return [[Q(i==j) for j in range(n)] for i in range(n)]

def inv(A):
    n = len(A)
    check(A==tr(A),'asymmetric')
    a = [x+y for x,y in zip(A,eyes(n))]
    for i in range(n):
        p = a[i][i]
        check(p>0,'nonpositive pivot')
        a[i] = [x/p for x in a[i]]
        for j in range(n):
            if j!=i:
                k=a[j][i]
                a[j]=[x-k*y for x,y in zip(a[j],a[i])]
    return [row[n:] for row in a]

def root(x,scale=10**18):
    check(x>=0, 'negative radicand')
    a=Q(isqrt(int(x*scale**2)),scale)
    check(a*a<=x<(a+Q(1,scale))**2,'sqrt')
    return a

# pi F = arXiv:1503.07839 Table XIV
fp = (v(".407 -.65 -.46 .4 .507 -1.77 1.27 4.2"),
      v(".015 .16 .88 1.3 .022 .18 .81 1.4"),
      corr(""".451 .161 .102 .331 .346 .292 .216
              .757 .665 .430 .817 .854 .699
              .988 .482 .847 .951 .795
              .484 .833 .913 .714
              .447 .359 .189
              .827 .500
              .838""",8))
# K F = arXiv:1901.02561 Tables IX-X
fk = (v(".3623 -.9559 -.8525 .2785 .1981 -.1661 -.6430 -.3754"),
      v(".0178 .1307 .4783 .6892 .0101 .1130 .4385 .4535"),
      corr(""".6023 .0326 -.1288 .7122 .6035 .5659 .5516
              .4735 .2677 .7518 .9086 .9009 .8903
              .9187 .5833 .7367 .7340 .7005
              .4355 .5553 .5633 .5461
              .8667 .7742 .7337
              .9687 .9359
              .9899""",8))
# J = arXiv:2203.04938 Tables V-VI
jp = (v("19.15 23.65 26.40"),v("1.165 2.600 6.597 .500 .703 .937"),
      [(v(".067 .152 .423 .019 .026 .036"),
        corr(""".957 .901 .799 .728 .663
                .989 .758 .720 .662
                .708 .682 .639
                .971 .921
                .943""",6)),
       (v(".099 .229 .631 .027 .037 .043"),
        corr(""".996 .969 .761 .675 .692
                .981 .737 .650 .663
                .682 .590 .604
                .992 .996
                .996""",6))])
# R15 = arXiv:1501.05373 Tables VI,VIII
rp_y = v("1.21 2.27 4.11 .46 .68 .92")
rp_s = [x*y/100 for x,y in zip(rp_y,v("7.9 5.9 12.4 7.3 4.6 3.3"))]
rp_e = [root((x*y/100)**2-z**2) for x,y,z in
        zip(rp_y,v("10.6 8.4 14.3 13.6 9.6 7.6"),rp_s)]
rp = (v("19 22.6 25.1"),rp_y,
      [(rp_s,corr(""".868 .045 .663 .586 .541
                     .239 .591 .654 .616
                     .176 .188 .283
                     .822 .836
                     .941""",6)),
       (rp_e,corr(""".897 .245 .702 .663 .645
                     .427 .639 .725 .719
                     .289 .342 .448
                     .840 .840
                     .948""",6))])
# K H = arXiv:2303.11285 Table 1
hk = (v("17 20.36 23.73"),v(".968 1.567 3.24 .513 .623 .819"),
      [(v(".051 .071 .15 .025 .030 .038"),
        corr(""".9276 .5854 .4293 .3864 .3486
                .8047 .4346 .4136 .3645
                .4033 .3707 .3129
                .9646 .8713
                .9552""",6))])

# R23 primary, arXiv:2303.11280 Tables VII, VIII
rsc=corr(""".8254 .6976 .7540 .7212
            .5165 .7632 .8008
            .8118 .7117
            .9699""",5)
rk=(v("17.6 20.8 23.4"),v(".9878 2.9301 .5594 .6843 .8397"),
    [(v(".0377 .0743 .0141 .0133 .0167"),rsc),
     (v(".0407 .0698 .0116 .0139 .0180"),rsc),
     (v(".0240 .0700 .0139 .0172 .0213"),
      corr(""".9974 .9461 .9419 .9368
              .9229 .9178 .9115
              .9999 .9995
              .9998""",5))])
mp = v("5.279 .13957 5.325")
mk = v("5.36682 .493677 5.32465 5.68 5.27931 .1349766")
cases = {'J':(mp,fp,jp),'R15':(mp,fp,rp),'H':(mk,fk,hk),'R23':(mk,fk,rk)}

def rows(m,ts,vec):
    M,h,P = m[:3]
    out=[]
    for t in vec+ts:
        z=zmap(m,t)
        if len(out)<len(vec):
            row=[(z**i-(-1)**i*Q(i,4)*z**4)/(1-t/P**2) for i in range(4)]+[Q(0)]*4
        else:
            den=1 if len(m)==3 else 1-t/m[3]**2
            row=[Q(0)]*4+[z**i/den for i in range(4)]
        out.append(row)
    return out

def project(m,ts,vec,kind):
    M,h=m[:2]
    d=M*M-h*h
    I=eyes(len(ts)+len(vec))
    if kind=='0':
        return I[len(vec):]
    if kind=='+':
        return I[:len(vec)]
    if kind=='all':
        return I
    out=[]
    for i,t in enumerate(vec):
        e=(M*M+h*h-t)/(2*M)
        a,b = (-2*M*(e*e-h*h)/t,(M-e)*d/t) if kind=='T' else (1+d/t,-d/t)
        out.append([a*x+b*y for x,y in zip(I[i],I[len(vec)+ts.index(t)])])
    return out

def sample(c,kind):
    m,(u,s,r),(t,y,parts)=cases[c]
    vec=t if len(y)==6 else [t[0],t[2]]
    L=project(m,t,vec,kind)
    B=mm(L,rows(m,t,vec))
    C=total(parts)
    return mv(B,u),push(B,cov(s,r)),mv(L,y),push(L,C)



def times(k,w):
    return [k*x for x in w]

def plus(x,y):
    return [a+b for a,b in zip(x,y)]

def sub(x,y):
    return [a-b for a,b in zip(x,y)]

def total(parts):
    C=cov(*parts[0])
    for pair in parts[1:]:
        C=add(C,cov(*pair))
    return C

def test_design(c,i,j,m=None):
    orig,(u,s,r),(t,y,parts)=cases[c]
    m=m or orig
    vec=t if len(y)==6 else [t[0],t[2]]
    W=rows(m,t,t)
    P=[project(m,t,vec,k) for k in ('T','S','0')]
    T,S=[mm(project(m,t,t,k),W) for k in ('T','S')]
    O=[Q(0)]*8
    # Absolute derivative bound for the source design with respect to z.
    M,h,Pole=m[:3]
    for x,rt,rs in zip(t,project(m,t,t,'T'),project(m,t,t,'S')):
        check(0<1/(1-x/Pole**2)<20 and (len(m)==3 or 0<1/(1-x/m[3]**2)<5),'pole factors')
        check(max(map(abs,rt+rs))<10,'projection weights')
    if c!='R23':
        X=[[T[i],T[j]]]
        Y=[P[0][i],P[0][j]]
        coeff=Q(1)
    else:
        M,h=m[:2]
        E=(M*M+h*h-t[i])/(2*M)
        coeff=(M-E)/(M*M-h*h)
        b=(E*E-h*h)/(M*M-h*h)
        check(abs(coeff)<1 and abs(b)<1,'partial projection')
        X=[[times(coeff,T[i]),T[j],O],[times(b,S[i]),O,S[j]]]
        Y=[P[2][i],P[0][1],P[1][1]]
    return X,Y,coeff

def radii(c,stress):
    if c=='J':
        e=v(".0005 .005 .005 .05 .0005 .005 .005 .05")
        return (e,e,Q('.0005'),Q('.0005')) if stress else ([Q(0)]*8,)*2+(Q(0),Q(0))
    e=[Q('.00005') if stress else Q(0)]*8
    return e,e,e[0],e[0]

def maxvar(weights,parts,dd,ds,dr):
    ans=0
    for sd,cor in parts:
        x=[w*s for w,s in zip(weights,sd)]
        z=[abs(w)*h+d*(s+h) for w,s,d,h in zip(weights,sd,dd,ds)]
        y=mv(cor,x)
        M=[abs(t)+e for t,e in zip(x,z)]
        ans+=dot(x,y)+2*dot(z,list(map(abs,y)))+sum(z)**2+dr*(sum(M)**2-dot(M,M))
    return ans

def make_test(c,i,j,stress=False,m=None):
    _,(u,s,r),(_,y,parts)=cases[c]
    X,Y,alpha=test_design(c,i,j,m)
    du,ds,dr,dy=radii(c,stress)
    n=len(Y)
    A=cov(s,r)
    B=push(Y,total(parts))
    inv(B)
    # X has repeated rows or zero rows. Check only independent rows.
    frows=[row for H in X for row in H if any(row)]
    inv(push(frows,A))
    # coefficient error in the design, covering algebraic z
    dx=Q(1,10**10)
    def weights(k):
        return [[sum(p*H[l][h] for p,H in zip(k,X)) for h in range(8)] for l in range(n)]
    def pivot(k,eps):
        W=weights(k)
        d=sub(mv(W,u),mv(Y,y))
        V=add(push(W,A),B)
        d[0]+=eps*k[0]*alpha
        d[1]-=eps*k[0]
        return d,V
    def weight(k,eps):
        d,V=pivot(k,eps)
        return [Q(round(x*1000),1000) for x in mv(inv(V),d)]
    def lower(w,k,eps,h=Q(1)):
        f=mv(tr(weights(k)),w)
        g=times(h,mv(tr(Y),w))
        e=dx*sum(map(abs,w))*sum(k)
        d=dot(f,u)-dot(g,y)-dot(list(map(abs,f)),du)-e*(sum(map(abs,u))+sum(du))-dy*sum(map(abs,g))
        d-=eps*k[0]*(alpha*abs(w[0])+abs(w[1]))
        a=maxvar(f,[(s,r)],[e]*8,ds,dr)
        b=maxvar(g,parts,[Q(0)]*len(y),[dy]*len(y),dy)
        return 2*d-a-b
    return pivot,weight,lower,n

def cover(model,eps,level,depth=16):
    pivot,weight,lower,n=model
    # high-T and, for the mixed test, high-S separately control gain >= 2
    for j in range(n-1):
        k=[Q(0)]*(n-1)
        k[j]=Q(2)
        unit=eyes(n)[j+1]
        d,V=pivot(k,eps)
        w=times(d[j+1]/V[j+1][j+1],unit)
        check(d[j+1]>0 and lower(w,k,eps)>level,'tail at 2')
        # Divide the one-coordinate residual by gain/2. h=2/gain lies in [0,1].
        check(lower(w,k,eps,Q(0))>level,'tail at infinity')
    def box(a,b,r):
        m=[(x+y)/2 for x,y in zip(a,b)]
        w=weight(m,eps)
        if all(lower(w,k,eps)>level for k in product(*zip(a,b))):
            return 1
        check(r>0,'dual cover unresolved')
        pick=max(range(len(a)),key=lambda l:b[l]-a[l])
        left,right=b[:],a[:]
        left[pick]=right[pick]=m[pick]
        return box(a,left,r-1)+box(right,b,r-1)
    return box([Q(0)]*(n-1),[Q(2)]*(n-1),depth*(n-1))

def zmap(m,t):
    M,h,P=m[:3]
    cut=(M+h)**2 if len(m)==3 else (m[4]+m[5])**2
    a=root(cut-t)
    b=root(root(cut*(cut-(M-h)**2)))
    z=Q(round((a-b)*10**15/(a+b)),10**15)
    def poly(x):
        return (1+x)**4*cut*(cut-(M-h)**2)-(1-x)**4*(cut-t)**2
    d=Q(1,10**15)
    check(abs(z)<Q('.9') and poly(z-d)<0<poly(z+d),'z bracket')
    return z

def common(m,ts,vec,n,scalar):
    M,h,P=m[:3]
    z0=zmap(m,Q(0))
    def B(z):
        return [z**i-(-1)**(n+i)*Q(i,n)*z**n for i in range(n)]
    out=[]
    for t in vec:
        out.append(times(1/(1-t/P**2),B(zmap(m,t)))+[Q(0)]*(n-1))
    for t in ts:
        z=zmap(m,t)
        w=(z/z0)**(n-1)
        g=1/(1-t/m[3]**2) if scalar else Q(1)
        out.append(times(g,times(w,B(z0))+[z**j-w*z0**j for j in range(n-1)]))
    return out

def tilt(m,ts,vec):
    M,h=m[:2]
    def row(t,sg):
        E=(M*M+h*h-t)/(2*M)
        fac=(M-E)/(M*M-h*h) if sg else Q(1)/(2*M)
        return [fac,fac*(E-h)]
    return [row(x,False) for x in vec]+[row(x,True) for x in ts]

def data(channel,inner=False):
    f,g=('J','R15') if channel=='pi' else ('R23','H')
    m,(u,s,r),(ts,_,_)=cases[f]
    if inner:
        ts=v("19.5 22.5 25.5" if channel=='pi' else "19 21 23.4")
    X=rows(m,ts,ts)
    res={'F':(ts,ts,mv(X,u),push(X,cov(s,r)))}
    for c in (f,g):
        _,_,(t,y,parts)=cases[c]
        vec=t if len(y)==6 else [t[0],t[2]]
        res[c]=(t,vec,y,total(parts))
    return m,res

def global_fit(m,res,n,scalar,shift=''):
    metric=[]
    output=[]
    block=[]
    for c,(ts,vec,y,C) in res.items():
        D=common(m,ts,vec,n,scalar)
        if shift:
            U=tilt(m,ts,vec) if shift==c else [[Q(0),Q(0)] for _ in y]
            D=[a+b for a,b in zip(D,U)]
        metric.append(inv(C))
        output.append(y)
        block.append(D)
    R=[mm(tr(d),p) for d,p in zip(block,metric)]
    A=[mm(r,d) for r,d in zip(R,block)]
    b=[mv(r,y) for r,y in zip(R,output)]
    S=inv([list(map(sum,zip(*rows_))) for rows_ in zip(*A)])
    beta=mv(S,list(map(sum,zip(*b))))
    chi=Q(0)
    for D,y,P in zip(block,output,metric):
        e=sub(y,mv(D,beta))
        chi+=dot(e,mv(P,e))
    return chi,sum(map(len,output))-len(beta),beta,S

def target(m,n,sc,channel):
    if channel=='pi':
        r=common(m,v("19.15 23.65"),[],n,sc)
        return sub(r[1],r[0])+[Q(0)]*2
    return common(m,v("20.8"),[],n,sc)[0]+[Q(0)]*2

def fixed_zero(q,d,b,S,m,n,sc,target0):
    w=common(m,[Q(0)],[],n,sc)[0]+[Q(0)]*(len(b)-2*n+1)
    z=dot(w,b)
    h=mv(S,w)
    v0=dot(w,h)
    diff=target0-z
    return q+diff**2/v0,d+1,plus(b,times(diff/v0,h)),add(S,[times(-a/v0,h) for a in h])

plans=[
 ('J',0,2,False,'0','10.82'),
 ('J',0,2,True,'0','8.60'),
 ('J',0,2,False,'.049','7.4'),
 ('J',0,2,True,'.020','7.4'),
 ('J',0,1,True,'0','7.4'),
 ('J',0,1,False,'0','9.42'),
 ('H',1,2,False,'0','9.75'),
 ('R23',1,2,False,'0','19.15'),
 ('R23',1,2,True,'0','17.0'),
 ('R23',1,2,False,'.036','9.5'),
 ('R23',1,2,True,'.032','9.5')]

def fmt(x,n=5):
    # Rounding once, with decimal ties to even.
    k=round(x*10**n)
    return ('-' if k<0 else '')+str(abs(k)//10**n)+'.'+str(abs(k)%10**n).zfill(n)

def show(vv,n=5):
    return ' '.join(fmt(x,n) for x in vv)

def qstat(d,V):
    return dot(d,mv(inv(V),d))

def expminus(x):
    # Reciprocal of a positive Taylor partial sum is an upper bound.
    term=Q(1)
    total=term
    for j in range(1,61):
        term=term*x/j
        total+=term
    return 1/total

def tail(d,x):
    if d==2:
        return expminus(x/2)
    if d==3:
        return expminus(x/2)*Q('.8')*(x+1)/root(x)
    check(d==10,'tail dimension')
    return expminus(x/2)*sum((x/2)**j/f for j,f in enumerate([1,1,2,6,24]))

def prob_checks():
    for d,x,y in [(2,'7.4','.025'),(3,'9.5','.025'),(2,'8.6','.014'),
                  (3,'17','.00072'),(3,'8.5','.04'),(10,'23.3','.01')]:
        check(tail(d,Q(x))<Q(y),'tail bound '+x)
    t=Q('2.15')
    check(Q('.8')*expminus(t*t/2)/t<Q('.04'),'normal tail')

def pole(m,F):
    M,h,P=m[:3]
    p=P**2
    top=(M-h)**2
    ep=(M*M+h*h-p)/(2*M)
    k=2*M*(h*h-ep*ep)/p
    check(0<top<p and k>0,'pole order')
    b,s,r=F
    z=zmap(m,p)
    basis=[z**j-(-1)**j*Q(j,4)*z**4 for j in range(4)]+[Q(0)]*4
    R=dot(b,basis)
    sigma=root(dot(basis,mv(cov(s,r),basis)))
    check(Q('.58')<R<Q('.64'),'residue scale')
    vals=[]
    for bottom in [0,14]:
        a=root(p-bottom)+Q(1,10**18)
        b0=root(p-top)
        delta=(a-b0)/(a+b0)
        check(0<delta<1,'delta')
        factor=(m[3]**2-p)/(m[3]**2-top) if len(m)>3 else Q(1)
        err=k*p*factor*(top-bottom)*delta**2/(2*(p-top)*(p-bottom))
        vals.append(err)
    return k,R,sigma,vals

def pole_checks():
    print('Pole benchmark: k, BCL residue and sd, degree-2 upper bounds for t_min=0,14')
    for c,nom,rob,cap0,cap in [('J','.049','.020','.01520','.00880'),
                               ('R23','.036','.032','.01946','.00668')]:
        m,F,_=cases[c]
        k,R,s,vals=pole(m,F)
        check(vals[0]<Q(cap0) and vals[1]<Q(cap),'pole envelope')
        print(c,show([k,R,s],6),'<',cap0,cap,'required (1+row norm)*|R| >',
              show([Q(int(Q(a)/Q(cap)*10000),10000) for a in (nom,rob)],4),'(nominal, box)')

def diagnostic(c):
    out=[]
    for kind in ('all','+','0','T','S'):
        a,A,b,B=sample(c,kind)
        inv(A)
        inv(B)
        out.append(qstat(sub(a,b),add(A,B)))
    return out

def check_diagnostic(c):
    ref={'J':'25.5165 4.7725 11.6534 12.9040 3.8346',
         'R15':'3.3283 .4594 1.9697 2.2310 .5048',
         'H':'13.7365 6.1936 11.9037 13.3352 2.5630',
         'R23':'41.9934 .1440 22.8327 22.7310 2.8857'}
    values=diagnostic(c)
    check(all(abs(x-y)<Q('.000051') for x,y in zip(values,v(ref[c]))),'matched discrepancy '+c)
    return values

def check_basis(m,t):
    V=project(m,t,t,'T')
    W=project(m,t,t,'S')
    M,h=m[:2]
    I=eyes(2*len(t))
    for i,x in enumerate(t):
        E=(M*M+h*h-x)/(2*M)
        check(plus(V[i],times(M-E,W[i]))==times(2*M,I[i]),'vector inversion')
        check(plus(times(M-E,V[i]),times(E*E-h*h,W[i]))==times(M*M-h*h,I[i+len(t)]),'scalar inversion')

def local():
    print('Matched chi2: joint, vector, scalar, temporal, spatial')
    for c,(m,F,(t,y,parts)) in cases.items():
        check_basis(m,t)
        print(c,show(check_diagnostic(c),4))
        for k in ('0','T','S'):
            a,A,b,B=sample(c,k)
            print(' ',k,'F',show(a),'other',show(b))
    print('Dual certificates: partner, indices, rounding, eps, strict chi2 floor, cells')
    for c,i,j,stress,e,level in plans:
        model=make_test(c,i,j,stress)
        count=cover(model,Q(e),Q(level),12)
        print(c,i,j,'box' if stress else 'center',e,level,count)
    print('Nominal witnesses: partner, indices, gains, chi2')
    for c,i,j,k,w in [('J',0,2,'.91108','10.826'),('J',0,1,'.94383','9.428'),
                      ('H',1,2,'1.0177','9.758'),('R23',1,2,'1.123924 1.0238','19.157')]:
        d,C=make_test(c,i,j)[0](v(k),0)
        x=qstat(d,C)
        check(x<Q(w),'upper witness')
        print(c,i,j,k,fmt(x,7))
    print('Alternative pion mass conventions: box floor with eps=.015')
    for m in [v('5.279 .1349766 5.325'),v('5.280 .14 5.324')]:
        n=cover(make_test('J',0,2,True,m),Q('.015'),Q('7.4'))
        print(show(m,7),'7.4',n)

def direct_fit_check(m,res,n,sc,loc,fit):
    # Parameterize the exact anchor constraint independently by dropping b+_0.
    chi,d,x,U=fixed_zero(*fit,m,n,sc,Q('.3'))
    w=common(m,[Q(0)],[],n,sc)[0]+[Q(0)]*2
    check(w[0]==1,'leading BCL weight')
    Z=[times(-1,w[1:])]+eyes(len(w)-1)
    score=[Q(0)]*(len(w)-1)
    value=Q(0)
    for c,(ts,vec,y,C) in res.items():
        D=common(m,ts,vec,n,sc)
        Ushift=tilt(m,ts,vec) if c==loc else [[Q(0)]*2 for _ in y]
        D=[a+b for a,b in zip(D,Ushift)]
        r=sub(y,mv(D,x))
        u=mv(inv(C),r)
        score=plus(score,mv(tr(mm(D,Z)),u))
        value+=dot(r,u)
    check(value==chi and not any(score),'constrained normal equations')
    return x,U

def check_curves(m,res,ch,n,sc,fits):
    loc='J' if ch=='pi' else 'F'
    check(all(Q(5)<row[0]<Q(75) for row in fits.values()),'grid fit range')
    x,U=direct_fit_check(m,res,n,sc,loc,fits[loc])
    print('  example at .30 on',loc,'coefficients then shift',show(x,6))
    t=v('19.15 23.65 26.40') if ch=='pi' else v('17.6 20.8 23.4')
    W=[row+[Q(0)]*2 for row in common(m,t,t,n,sc)]
    C=push(W,U)
    print('  mean + then 0',show(mv(W,x),6))
    print('  conditional sd',show([root(row[i]) for i,row in enumerate(C)],6))
    print('  conditional covariance upper including diagonal',
          show([row[j] for i,row in enumerate(C) for j in range(i,len(row))],10))

def anchored(m,n,sc,channel,fit):
    # Profile exactly over the stress bracket. The objective is quadratic,
    # the fitted functional affine, and the conditional variance constant.
    q,d,b,S=fit
    w=common(m,[Q(0)],[],n,sc)[0]+[Q(0)]*2
    z=dot(w,b)
    nearest=max(Q('.2'),min(Q('.4'),z))
    cmin=fixed_zero(*fit,m,n,sc,nearest)[0]
    a=target(m,n,sc,channel)
    chosen=[]
    for value in v('.2 .3 .4'):
        chi,df,x,U=fixed_zero(*fit,m,n,sc,value)
        check(dot(w,x)==value and all(p==0 for p in mv(U,w)),'anchor constraint')
        check(cmin<=chi,'profile')
        chosen.append((chi,dot(a,x),dot(a,mv(U,a))))
    check(df in (9,10) and chosen[0][2]==chosen[1][2]==chosen[2][2],'anchor df/variance')
    check(chosen[0][1]+chosen[2][1]==2*chosen[1][1],'linearity')
    sd=root(chosen[0][2])
    h=Q('2.15')*(sd+Q(1,10**18))
    L=min(o[1] for o in chosen)-h
    H=max(o[1] for o in chosen)+h
    return cmin,z,chosen,sd,(L,H)

def all_fits():
    print('3-source GLS. F grid A=matched or B=interior. Scalar factor P=5.68 or N=none.')
    print('channel grid order factor df: chi2 without shift, with shift on each block')
    print('  shifted: raw f(0), raw target(sd), raw shift [intercept slope], anchored minimum chi2,')
    print('  chi2(.2 .3 .4), targets(.2 .3 .4), anchored sd, retained outer interval or drop')
    for ch in ('pi','K'):
        bag={}
        for inner in (False,True):
            m,res=data(ch,inner)
            grid='B' if inner else 'A'
            variants=[(3,False),(4,False)] if ch=='pi' else [(3,True),(4,True),(4,False)]
            for n,sc in variants:
                k=common(m,[Q(0)],[Q(0)],n,sc)
                check(k[0]==k[1],'kinematic zero')
                raw=global_fit(m,res,n,sc)
                fits={loc:global_fit(m,res,n,sc,loc) for loc in res}
                check(all(f[0]<=raw[0] and f[1]+2==raw[1] for f in fits.values()),'nested fits')
                print(ch,grid,n,'P' if sc else 'N',raw[1],fmt(raw[0],4),
                      ' '.join(loc+'='+fmt(f[0],4) for loc,f in fits.items()))
                if n!=4:
                    continue
                check(raw[0]>(28 if ch=='pi' else 43),'unshifted joint tension')
                if not inner and (sc or ch=='pi'):
                    check_curves(m,res,ch,n,sc,fits)
                for loc,f in fits.items():
                    q,d,b,S=f
                    a=target(m,n,sc,ch)
                    mn,z,chosen,sd,interval=anchored(m,n,sc,ch,f)
                    keep=mn<=Q('23.3')
                    if keep:
                        bag.setdefault(loc,[]).append(interval)
                    print(' ',loc,fmt(z),fmt(dot(a,b))+'('+fmt(root(dot(a,mv(S,a))))+')',
                          show(b[-2:]),fmt(mn,4),show([u[0] for u in chosen],4),
                          show([u[1] for u in chosen]),fmt(sd),show(interval) if keep else 'drop')
        check(set(bag)==({'F','J','R15'} if ch=='pi' else {'F','R23'}),'retained locations')
        for loc,intervals in bag.items():
            lo=min(a for a,b in intervals)
            hi=max(b for a,b in intervals)
            print('location hull',ch,loc,show([lo,hi],7))
            a,b={'pi':{'F':('.2001','.2484'),'J':('.2474','.3054'),'R15':('.2012','.2328')},
                 'K':{'F':('.6462','.7199'),'R23':('.5745','.6266')}}[ch][loc]
            check(Q(a)<lo<hi<Q(b),'outward location hull')
            if ch=='K':
                check(lo>Q('.645') if loc=='F' else hi<Q('.627'),'kaon gap')

def controls():
    # Mutate real inputs in isolated copies. A regression or domain check must fail.
    from copy import deepcopy
    failures=[]
    def reject(name,action):
        try:
            action()
        except ValueError as err:
            failures.append(name)
            print('rejected',name,'|',err)
        else:
            raise RuntimeError('mutation survived: '+name)
    for c,mode in [('J','drop J systematics'),('J','flip BCL scalar slope'),
                   ('R15','swap scalar nodes'),('H','decorrelate HPQCD'),
                   ('R23','change scalar pole'),('R23','zero cross block'),
                   ('R23','inflate middle error')]:
        orig=cases[c]
        m,(u,s,r),(t,y,parts)=deepcopy(orig)
        try:
            if mode=='drop J systematics':
                parts.pop()
            elif mode=='flip BCL scalar slope':
                u[5]*=-1
            elif mode=='swap scalar nodes':
                y[-1],y[-2]=y[-2],y[-1]
            elif mode=='decorrelate HPQCD':
                parts[0]=(parts[0][0],eyes(6))
            elif mode=='change scalar pole':
                m[3]=Q('5.63')
            elif mode=='zero cross block':
                for sd,cor in parts:
                    for i in range(2):
                        for j in range(2,5):
                            cor[i][j]=cor[j][i]=Q(0)
            elif mode=='inflate middle error':
                parts[0][0][3]*=2
            cases[c]=(m,(u,s,r),(t,y,parts))
            reject(mode,lambda:check_diagnostic(c))
        finally:
            cases[c]=orig
    reject('impossible pi floor 11',lambda:cover(make_test('J',0,2),Q(0),Q(11),8))
    check(len(failures)==8,'control count')

if __name__=='__main__':
    print('PC-008798 | Partial Result | deterministic rational verifier')
    prob_checks()
    print('Gaussian tail upper bounds passed')
    local()
    pole_checks()
    all_fits()
    controls()
    print('PASS | published inputs assumed | no inference of microscopic cause')

