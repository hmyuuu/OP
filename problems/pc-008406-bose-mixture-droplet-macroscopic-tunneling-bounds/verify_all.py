"""Offline interval certificate for PC-008406. Python 3.10+, no dependencies."""
from math import factorial, isqrt
from fractions import Fraction as Rat

UNIT = 10**48

class Failure(Exception):
    pass

def check(ok, msg):
    if not ok:
        raise Failure(msg)

def raw(m, r):
    z = object.__new__(Ball)
    z.m, z.r = m, r
    return z

def ends(l, u):
    check(l <= u, "reversed bounds")
    return raw((l+u)//2, (u-l+1)//2)

def show(i, digits=14):
    a = abs(i)
    return ('-' if i < 0 else '') + str(a//UNIT) + '.' + str(a%UNIT).zfill(48)[:digits]

class Ball:
    """Closed [(m-r)/UNIT,(m+r)/UNIT]. No binary floats."""
    __slots__ = ('m','r')

    def __init__(self, x):
        if isinstance(x, int):
            self.m, self.r = x*UNIT, 0
        else:
            x = Rat(x)*UNIT
            self.m = round(x)
            self.r = int(self.m != x)

    @property
    def lo(self):
        return self.m-self.r

    @property
    def hi(self):
        return self.m+self.r

    def __repr__(self):
        return show(self.m,20)+' +/- '+str(self.r)+'e-48'

    def __add__(self, b):
        if isinstance(b,int):
            return raw(self.m+b*UNIT,self.r)
        return raw(self.m+b.m,self.r+b.r)
    __radd__ = __add__

    def __neg__(self):
        return raw(-self.m,self.r)

    def __sub__(self,b):
        return self + (-b)

    def __rsub__(self,b):
        return b + (-self)

    def __mul__(self, b):
        if isinstance(b,int):
            return raw(self.m*b,self.r*abs(b))
        m,n = self.m,b.m
        r,t = self.r,b.r
        return raw(m*n//UNIT, (abs(m)*t+(abs(n)+t)*r)//UNIT+2)
    __rmul__ = __mul__

    def inv(self):
        check(abs(self.m)>self.r, "zero divisor")
        return ends(UNIT**2//self.hi, UNIT**2//self.lo+1)

    def __truediv__(self,b):
        if isinstance(b,int):
            return raw(self.m//b,self.r//abs(b)+2)
        return self*b.inv()

    def __rtruediv__(self,b):
        return self.inv()*b

    def __pow__(self,n):
        if n < 0:
            return (self.inv())**(-n)
        if n == 0:
            return ONE
        if n == 1:
            return self
        x = self**(n//2)
        return x*x*self if n%2 else x*x

    def sqrt(self):
        check(self.lo>=0, "negative radicand")
        return ends(isqrt(self.lo*UNIT), isqrt(self.hi*UNIT)+1)

    def rad(self, x):
        check(x.hi>=0,"negative padding")
        return raw(self.m, self.r+x.hi)

    def mid(self):
        return raw(self.m,0)

    def mag(self):
        return raw(abs(self.m)+self.r,0)

B = Ball
Z, ONE, RHO = B(0), B(1), B('.01')

def expneg(x):
    # alternating series on [0,1], then repeated squaring
    check(0 <= x.lo and x.hi <= 64*UNIT,"exp range")
    u = x/64
    a = ONE
    for n in range(44,0,-1):
        a = ONE-a*u/n
    return a.rad(B('1e-48'))**64

def atanrec(n):
    t = B(1)/n
    y = Z
    for i in range(40):
        y += t/(2*i+1)
        t = -t/(n*n)
    return y.rad(t.mag())

PI = 16*atanrec(5)-4*atanrec(239)

# Local jets in z=(x-x0)/rho and y=(k-k0)/rho, up to total degree two.
# x is the central amplitude or the asymptotic amplitude.
J0 = (Z,)*6
def const(x):
    return (x,Z,Z,Z,Z,Z)

def add(p,q):
    return tuple(a+b for a,b in zip(p,q))

def sc(p,h):
    return tuple(a*h for a in p)

def mul(p,q):
    a,b,c,d,e,f = p
    g,h,i,j,k,l = q
    return (a*g, a*h+b*g, a*i+c*g, a*j+b*h+d*g,
            a*k+b*i+c*h+e*g, a*l+c*i+f*g)

def size(p):
    return raw(sum(abs(a.m)+a.r for a in p),0)

def pad(p,r):
    return tuple(a.rad(r) for a in p)

def conv(p,q,i):
    lo,hi = max(0,i+1-len(q)),min(i+1,len(p))
    out = J0
    for j in range(lo,hi):
        out = add(out,mul(p[j],q[i-j]))
    return out

def missing(p,q,d):
    """Uncomputed product degrees > d for finite series of nonnegative bounds."""
    ss = [Z]
    for x in reversed(q):
        ss.append(ss[-1]+x)
    return sum((a*ss[min(len(q),max(0,len(q)+i-d-1))]
                for i,a in enumerate(p)),Z)

def jval(p,err):
    # endpoint evaluation
    return pad(tuple(sum(col,Z) for col in zip(*p)),err)

def jinteg(p,err,s,h,power):
    # h integral_0^1 (s+h t)^power p(t) dt, power 1 or 2
    out = J0
    for i,a in enumerate(p):
        if power==1:
            coeff = s/(i+1)+h/(i+2)
        else:
            coeff = s*s/(i+1)+2*s*h/(i+2)+h*h/(i+3)
        out = add(out,sc(a,coeff))
    return sc(pad(out,(s.mag()+h.mag())**power*err/(len(p)+1)),h)

def step(s,h,w,v,K,d):
    # P=phi, D=P^2, C=P^3, E=P^4, F=P+K(5E-6C)
    origin = s.m==s.r==0
    q = Z if origin else h/s
    p = [v,J0] if origin else [sc(w,s.inv())]
    if not origin:
        p.append(sc(add(v,sc(p[0],-1)),q))
    D,C,E,F = [],[],[],[]
    for i in range(d+1):
        D.append(conv(p,p,i))
        C.append(conv(D,p,i))
        E.append(conv(D,D,i))
        F.append(add(p[i],mul(K,add(sc(E[i],5),sc(C[i],-6)))))
        if i+2<=d:
            if origin:
                a = sc(F[i],h*h/((i+2)*(i+3)))
            else:
                force = add(F[i],sc(F[i-1],q)) if i else F[i]
                a = add(sc(force,h*h/((i+1)*(i+2))),sc(p[i+1],-q))
            p.append(a)
    pn,dn,fn = ([size(x) for x in seq] for seq in (p,D,F))
    A,H,J = sum(pn,Z),sum(dn,Z),size(K)
    td = missing(pn,pn,d)
    tc = missing(dn,pn,d)+td*A
    te = missing(dn,dn,d)+td*(2*H+td)
    tf = J*(6*tc+5*te)
    # Contraction in l1 of Taylor coefficients of degree > d.
    Q = q.mag()
    alpha = h*h/(d*(d+1))
    resid = Q*pn[d]+alpha*((1+Q)*(tf+fn[d]+fn[d-1])+Q*fn[d-2])
    err = 5*resid
    R = A+err
    lip = 1+J*(18*R**2+20*R**3)
    check((Q+alpha*(1+Q)*lip).hi<B('.8').lo,"Taylor contraction")
    tD = td+err*(A+R)
    tF = tf+lip*err
    # tD and tF enclose all omitted terms since the true jets match through d.
    w1 = sc(jval(p,err),s+h)
    v1 = add(v,jinteg(F,tF,s,h,1))
    dnstep = jinteg(D,tD,s,h,2)
    # integrate s^2 phi^6 using only the value channel
    e = [a[0] for a in E]
    z = [a[0] for a in D]
    six = [sum((e[j]*z[i-j] for j in range(i+1)),Z) for i in range(d+1)]
    tE = missing(dn,dn,d)+tD*(2*H+tD)
    t6 = missing([a.mag() for a in e],[a.mag() for a in z],d)
    t6 += tE*(H+tD)+sum((a.mag() for a in e),Z)*tD
    loss = jinteg([const(x) for x in six],t6,s,h,2)[0]
    return w1,v1,dnstep,loss,(s,h,p,err,D,tD)

S = 26

def tail_checks():
    """Cover the inequalities for the infinite endpoint in A2 and A5."""
    check(Rat(1,factorial(45))<Rat(1,UNIT),"exponential remainder")
    k = B('.350')
    u = expneg(B(S))
    check(RHO.m==UNIT//100 and RHO.r==0 and S==26,"tail scales")
    K = k**-2+2*RHO/k**3+3*RHO**2/k**4
    check(K.hi<9*UNIT and (B('.67')+RHO).hi<=B('.68').lo,"tail jet norms")
    check(9*(Rat(5,S**3)+Rat(6,S**2)) < Rat('.09'),"tail image")
    check(9*(Rat(20,S**3)+Rat(18,S**2)) < Rat('.26'),"tail contraction")
    check((u**2).hi<RHO.lo and (B('.68')+u**2).hi<UNIT,"tail positivity")
    # With |b'|<4, bound |F_m/w|/u by intercept + slope*s.
    intercept = (4*B('.67')+500*u**2+B('1.5')/k)/B('1.28')
    slope = 1/(k*B('1.28'))
    check(max(intercept.hi,slope.hi)<20*UNIT,"tail flux")

def mesh(inner):
    if inner:
        return [B('.125')]+[B(Rat(1,32>>i)) for i in range(3) for _ in range(4)]
    return ([-ONE]*(S-6)+[-B('.5')]*4+[-B('.25')]*8+[-B('.125')]*8)

def side(inner,x,k,d=30):
    X = (x,RHO,Z,Z,Z,Z)
    K = (k**-2,Z,-2*RHO/k**3,Z,Z,3*RHO**2/k**4)
    if inner:
        w,v,I,L,s = J0,X,J0,Z,Z
    else:
        s = B(S)
        u = expneg(s)
        lead = sc(X,u)
        w = pad(lead,u**3)
        v = pad(sc(lead,-1),u**3)
        I = pad(sc(mul(lead,lead),-ONE/2),u**4)
        L = Z.rad(u**6)
    cells = []
    for h in mesh(inner):
        w,v,m,l,cell = step(s,h,w,v,K,d)
        cells.append((cell,I))
        I,L,s = add(I,m),L+l,s+h
    check(s.lo==s.hi==UNIT,"mesh end")
    U = (k**-3,Z,-3*RHO/k**4,Z,Z,6*RHO**2/k**5)
    factor = 4*PI*(1 if inner else -1)
    return w,v,sc(mul(U,I),factor),L*factor/k**3,cells


def solve2(M,Y):
    (a,b),(c,d) = M
    u,v = Y
    det = a*d-b*c
    return ((d*u-b*v)/det,(a*v-c*u)/det)

def dot(u,v):
    return sum((a*b for a,b in zip(u,v)),Z)

def jet3(i,o,sign):
    # Combine functions of (a,k) and (b,k) in the order a,b,k.
    f = sc(o,sign)
    val = i[0]+f[0]
    g = (i[1]/RHO,f[1]/RHO,(i[2]+f[2])/RHO)
    H = ((2*i[3],Z,i[4]),(Z,2*f[3],f[4]),(i[4],f[4],2*(i[5]+f[5])))
    return val,g,tuple(sc(row,RHO**-2) for row in H)

def fold(x):
    a,b,k = x
    i,o = side(True,a,k),side(False,b,k)
    w,v,n = [jet3(i[j],o[j],sign) for j,sign in enumerate((-1,-1,1))]
    M = (w[1][:2],v[1][:2])
    T = solve2(M,(-w[1][2],-v[1][2]))+(ONE,)
    F = (w[0],v[0],dot(n[1],T))
    j3 = []
    for r in range(3):
        dT = solve2(M,(-dot(w[2][r],T),-dot(v[2][r],T)))
        j3.append(dot(n[2][r],T)+dot(n[1][:2],dT))
    J = (w[1],v[1],tuple(j3))
    return F,J,n[0],dot(j3,T)/k**2,T,i[3]+o[3],i,o

def inverse(M):
    rows = [[Rat(x.m,UNIT) for x in row]+[Rat(i==j) for j in range(3)]
            for i,row in enumerate(M)]
    for j in range(3):
        q = rows[j][j]
        rows[j] = [x/q for x in rows[j]]
        for i in range(3):
            if i!=j:
                rows[i] = [a-rows[i][j]*b for a,b in zip(rows[i],rows[j])]
    return [[B(y).mid() for y in row[3:]] for row in rows]


CENTER = tuple(map(B,['.60306106410712630282','.65887177447187897035',
                      '.35007325773638341881']))
RAD = B('1e-17')

def enclose(x,l,u,msg):
    check(x.lo>B(l).hi and x.hi<B(u).lo,msg)

def certify_root(center=CENTER):
    box = [x.rad(RAD) for x in center]
    enclose(box[0],'.60','.61','origin amplitude range')
    enclose(box[1],'.65','.67','tail amplitude range')
    enclose(box[2],'.350','.351','decay constant range')
    f = fold(center)[0]
    F,J,n,d,T,L,i,o = fold(box)
    C = inverse(J)
    for r,row in enumerate(C):
        norm = sum(((int(r==j)-dot(row,col)).mag()
                    for j,col in enumerate(zip(*J))),Z)
        check(norm.hi < B('.001').lo, "Jacobian contraction")
        check((dot(row,f).mag()+norm*RAD).hi < RAD.lo, "Newton self-map")
    return box,n,d,T,L,i,o

def span(p,t):
    return ends(p[0].lo+sum(min(0,x.lo) for x in p[1:])-t.hi,
                p[0].hi+sum(max(0,x.hi) for x in p[1:])+t.hi)

def sturm(i,o):
    for side0 in (i,o):
        for (s,h,p,t,D,r),I in side0[-1]:
            enclose(span([a[0] for a in p],t),0,'.7',"positive profile")
            if side0 is o:
                check(span([a[1] for a in p],t).lo>0,"exterior Jacobi field")
    check(i[0][1].hi<0, "interior Jacobi zero")
    W = i[0][1]*o[1][1]-i[1][1]*o[0][1]
    check(W.lo>0, "Jacobi Wronskian")
    check((B('2.16')/B('.350')**2-1).hi<(4*PI**2).lo, "zero separation")

def times_s(p,s,h):
    return [a*s+b*h for a,b in zip(p+[Z],[Z]+p)]

def square_int(q):
    return sum((a*b/(i+j+1) for i,a in enumerate(q) for j,b in enumerate(q)),Z)

def quotient_int(f,tf,g,tg):
    # Integral on [0,1] of (f/g)^2. Polynomial long division at t=0
    # only supplies a trial Q. Certify via the full residual f-gQ.
    q = []
    for j in range(len(f)):
        q.append((f[j]-sum((g[z]*q[j-z] for z in range(1,min(len(g),j+1))),Z))/g[0])
    low = span(g,tg)
    check(low.lo>0,"flux denominator")
    res = tf+tg*sum((a.mag() for a in q),Z)
    for j in range(len(g)+len(q)-1):
        e = f[j] if j<len(f) else Z
        e -= sum((g[z]*q[j-z] for z in range(max(0,j-len(q)+1),min(j+1,len(g)))),Z)
        res += e.mag()
    error = res/raw(low.lo,0)
    return square_int(q).rad(error*(2*sum((a.mag() for a in q),Z)+error))

def masscell(cell,I,k,dx):
    s,h,p,tp,D,td = cell
    def channel(j):
        return times_s(times_s([a[j] for a in D],s,h),s,h)
    def integ(j):
        return [I[j]]+[h*a/(r+1) for r,a in enumerate(channel(j))]
    a,b,c = (integ(j) for j in range(3))
    y = times_s(channel(0),s,h)
    f = [((v*dx+z)/RHO+(r-3*u)/k)/2 for u,v,z,r in zip(a,b,c,y)]
    g = times_s([e[0] for e in p],s,h)
    R = s.mag()+h.mag()
    tf = td*R**2*(h.mag()*((dx.mag()+1)/RHO+3/k)+R/k)/2
    tg = tp*R
    if s.m==0:
        # s=h*t, f starts with t^3 and g with t. Divide both by t.
        # All omitted powers have degree >=1, so their l1 bounds still work.
        f,g = f[1:],g[1:]
    return h.mag()*quotient_int(f,tf,g,tg)

def inertia(i,o,k,T):
    check(T[1].mag().hi<4*UNIT,"tail derivative")
    m = sum((masscell(cell,I,k,dx) for part,dx in zip((i,o),T[:2])
             for cell,I in part[-1]),Z)
    # |flux/w| <= 20(s+1) exp(-s), s >= S
    tail = 400*expneg(B(2*S))*((S+1)**2+(S+1)+1)
    return 4*PI*m.rad(tail)/k**7


def nth(x,m):
    check(x.lo>=0 and m>=2,"root range")
    def flo(a):
        a = a*UNIT**(m-1)
        l,u = 0,1<<((a.bit_length()+m-1)//m)
        while u-l>1:
            c=(l+u)//2
            if c**m <= a:
                l=c
            else:
                u=c
        return l
    return ends(flo(x.lo),flo(x.hi)+1)

def coeffs(m,d):
    C = B('9.6')*nth(B(32),4)*m.sqrt()/nth(d**3,4)
    W = nth(d/(8*m*m),4)
    return C,W

# Density units 1e14 cm^-3; length units micrometers; time in seconds.
N1,N2,XI,TAU = B('3.3'),B('4.9'),B('1.96'),B('.0024')
NT = N1+N2
ETA = NT*100*XI**3

def rates(c,w,gap=3,k3=B('.1')):
    # k3 is in units of 1e-28 cm^6/s
    u = nth(ETA/c**4,5)
    omega = w/TAU/nth(c*ETA,5)
    G = omega*(15/(2*PI)).sqrt()
    Lmin = (B('1.5')*nth((PI/2)**4,3)*B('.16')/B('1.35'))
    Lmin = (Lmin**3).sqrt()
    lam = k3*NT**2*ETA*Lmin/3
    lam1 = B('3.5')*N1**3/NT*ETA*Lmin/3
    def count(b):
        return u*nth(B(b)**4,5)
    def action(x):
        return nth((x/u)**5,4)
    def freq(b):
        return omega*nth(b,5)
    def rate(b):
        return G*nth(b**7,10)*expneg(b)
    table = []
    for b in (8,12,16,20,24):
        table.append((b,count(b),freq(B(b)),rate(B(b))))
    def pack(lo,hi,mult=1,loss=None):
        if loss is None:
            loss=lam
        q,x,top,visits = ONE,count(lo),count(hi),0
        while x.lo<=top.hi:
            check(x.hi<top.lo, "packing cardinality")
            q *= loss/(loss+mult*rate(action(x)))
            x += gap
            visits += 1
        return visits,1-q
    return Lmin,lam,lam1,table,pack,count,rate,action


def interval(x,places):
    step = 10**(48-places)
    return '['+show(x.lo//step*step,places)+', '+show(-(-x.hi//step)*step,places)+']'

def pois(mu,slots):
    # Rational upper bound. Avoid the fixed-point precision floor.
    return Rat(expneg(B(mu)/8).hi,UNIT)**8 * sum(
        Rat(mu**j,factorial(j)) for j in range(slots))

def negative(name,fn,reason):
    try:
        fn()
    except Failure as exc:
        check(str(exc)==reason,"unexpected rejection "+name)
        print("REJECT",name,"("+reason+")")
    else:
        raise Failure("mutation survived "+name)

def checkmass(m):
    enclose(m,'2335.6248','2335.6250','inertia')

def checkband(c,w,**changes):
    L,r,r1,table,pack,*_ = rates(c,w,**changes)
    enclose(r,'2559.43','2559.44','loss intensity')
    check(pack(8,24)[0]==6,'visit count')
    enclose(pack(8,24,2)[1],'8.996e-6','8.997e-6','race bound')

def checkaction(c):
    enclose(c,'3.4447482','3.4447484','bounce coefficient')

def validate_stationary(k,n,L):
    enclose(n,'18.65005519417','18.65005519418','critical number')
    enclose(L,'.32101709610','.32101709611','density integral')
    amin = 2*k*k*n/3
    check((L/amin).hi<B('.36').lo,'metastable energy')

def main():
    print("PC-008406 | Partial Result | integer interval arithmetic")
    tail_checks()
    print("PASS tail contraction and derivative bounds at s >= 26")
    box,n,d,T,L,i,o = certify_root()
    k = box[2]
    sturm(i,o)
    print("PASS matching + fold contraction < 0.001; positive profile; radial index 1")
    validate_stationary(k,n,L)
    enclose(d,'2191.814062','2191.814064','curvature')
    m = inertia(i,o,k,T)
    checkmass(m)
    c,w = coeffs(m,d)
    checkaction(c)
    enclose(w,'.084183480','.084183484','frequency')
    enclose(c/w**5,'814747','814748','frequency action')
    for name,x,p in [('k',k,16),('mu',-k*k/2,16),('N_tilde_c',n,12),
                     ('N_tilde_second_mu',d,7),('integral_phi6',L,12),
                     ('mass_lambda',m,5),('C',c,8),('W',w,9),
                     ('C/W^5',c/w**5,2)]:
        print(name,interval(x,p))
    checkband(c,w)
    Lmin,r,r1,table,pack,count,rate,action = rates(c,w)
    enclose(Lmin,'.184950','.184951','Sobolev floor')
    enclose(r1,'5838','5839','component intensity')
    print("Nominal K-39 scenario | illustrative scales, no laboratory error budget")
    for name,x,p in [('eta',ETA,6),('N_c_atoms',ETA*n,6),
                     ('integral_floor',Lmin,8),('lambda_floor_per_s',r,5),
                     ('lambda_fold_per_s',r*L/Lmin,5),('lambda_111_floor_per_s',r1,5)]:
        print(name,interval(x,p))
    print("B  excess_atoms  omega_per_s  rate_per_s (printed prefactor)")
    for b,x,y,z in table:
        enclose(action(x),b-1,b+1,'action roundtrip')
        check(action(x).lo<=b*UNIT<=action(x).hi,"inverse")
        print(b,interval(x,5),interval(y,5),interval(z,14))
    print("excess_atoms  B  rate_per_s")
    for x in (12,16,20,24):
        b = action(B(x))
        print(x,interval(b,5),interval(rate(b),14))
    print("Lower B (upper 24)  visits  packed upper envelope: printed, doubled, doubled with 111")
    for a,visits,limit in [(8,6,'9e-6'),(12,4,'2.15e-7'),(16,3,'4.76e-9'),(20,2,'1.011e-10')]:
        v,p = pack(a,24)
        q,h = pack(a,24,2)[1],pack(a,24,2,r1)[1]
        check(v==visits and q.hi<B(limit).lo,'probability ceiling')
        print(a,v,interval(p,15),interval(q,15),interval(h,15))
    print("Doubled with 1000-fold lower intensity",interval(pack(8,24,2,r/1000)[1],10))
    check(pack(8,24,2,r/1000)[1].hi<B('.009').lo,'loss reduction')
    published = rates(B('3.38'),coeffs(B(2240),B(2190))[1])[4]
    print("Using C=3.38 and original W, doubled",interval(published(8,24,2)[1],13))
    check(published(8,24,2)[1].hi<B('9.26e-6').lo,'rounded constants')
    ymax = table[-1][2]
    check((r/ymax).lo>280*UNIT and pois(280,6)<Rat('4e-112'),'phase exposure')
    check(count(24).hi<30*UNIT and (r/(3*ymax)).lo>94*UNIT
          and pois(94,10)<Rat('3e-29'),'readout delay')
    print("PASS conditional one-radian probability < 4e-112")
    print("PASS conditional cubic readout probability < 3e-29 given exit")
    print("Negative controls")
    negative('shift matching amplitude by 1e-8',
             lambda:certify_root((CENTER[0]+B('1e-8'),*CENTER[1:])), 'Newton self-map')
    negative('use binding threshold',lambda:validate_stationary(k,B('22.65'),L),
             'critical number')
    negative('use uniform saturation density',lambda:validate_stationary(k,n,n),
             'density integral')
    negative('quarter the mass',lambda:checkmass(m/4),'inertia')
    negative('omit return leg of bounce',lambda:checkaction(c/2),'bounce coefficient')
    negative('one-atom spacing',lambda:checkband(c,w,gap=1),'visit count')
    negative('count atoms as events',lambda:checkband(c,w,k3=B('.3')),'loss intensity')
    negative('double frequency prefactor',lambda:checkband(c,2*w),'race bound')
    print("PASS certificate and 8 negative controls. No experimental claim.")

if __name__=='__main__':
    main()
