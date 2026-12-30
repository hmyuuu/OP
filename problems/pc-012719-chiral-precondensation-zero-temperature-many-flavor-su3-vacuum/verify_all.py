#!/usr/bin/env python3
"""PC-12719. Validated ODE integration and an infinite-time trapping test.
All enclosures use integer endpoints in units 2^-110. No external data.
"""
from fractions import Fraction as Q
from math import isqrt

U = 1 << 110

def check(ok, reason):
    if not ok:
        raise ArithmeticError(reason)

class I:
    __slots__ = ("l", "h")
    def __init__(self, l, h):
        if l > h:
            raise ArithmeticError("invalid interval")
        self.l, self.h = l, h
    def __repr__(self):
        return f"[{self.l},{self.h}]*2^-110"
    def __add__(x, y):
        if type(y) is int:
            return I(x.l+y*U, x.h+y*U)
        if type(y) is not I:
            return NotImplemented
        return I(x.l+y.l, x.h+y.h)
    __radd__ = __add__
    def __neg__(x):
        return I(-x.h, -x.l)
    def __sub__(x, y):
        return x+(-y)
    def __rsub__(x, y):
        return (-x)+y
    def __mul__(x, y):
        if type(y) is int:
            return I(x.l*y,x.h*y) if y>=0 else I(x.h*y,x.l*y)
        if type(y) is not I:
            return NotImplemented
        a,b,c,d=x.l*y.l,x.l*y.h,x.h*y.l,x.h*y.h
        return I(min(a,b,c,d)//U, -(-max(a,b,c,d)//U))
    __rmul__ = __mul__
    def __truediv__(x, y):
        if type(y) is int:
            check(y>0, "divisor")
            return I(x.l//y, -(-x.h//y))
        if type(y) is not I:
            return NotImplemented
        return x*inv(y)
    def mid(x):
        m=(x.l+x.h)//2
        return I(m,m)
    def mag(x):
        return max(-x.l,x.h)
    def inside(x,y):
        return y.l<x.l and x.h<y.h
    def wide(x, r):
        return I(x.l-r,x.h+r)

def q(a,b=1):
    v=Q(a)/b
    return I(v.numerator*U//v.denominator,-((-v.numerator*U)//v.denominator))

def rng(a,b):
    return I(q(a).l,q(b).h)

def inv(x):
    if type(x) is Jet:
        return Jet("inv",x)
    check(x.l>0,"pole")
    return I(U*U//x.h,-((-U*U)//x.l))

# The expression tree is built once per power series. Variable coefficients
# are appended in ascending order. The nonlinear nodes memoize their prefixes.
class Jet:
    __slots__=("op","x","y","c")
    def __init__(self, op, x, y=None):
        self.op,self.x,self.y=op,x,y
        self.c=[x] if op=="var" else []
    def __add__(x,y):
        return Jet("+" if type(y) is Jet else "shift",x,y)
    __radd__=__add__
    def __neg__(x):
        return x*(-1)
    def __sub__(x,y):
        return x+(-y)
    def __rsub__(x,y):
        return (-x)+y
    def __mul__(x,y):
        return Jet("*" if type(y) is Jet else "scale",x,y)
    __rmul__=__mul__
    def __truediv__(x,y):
        return x*q(1,y)
    def __getitem__(self,j):
        c=self.c
        if j<len(c):
            return c[j]
        op,x,y=self.op,self.x,self.y
        check(j==len(c) and op!="var","series order")
        if op=="+":
            z=x[j]+y[j]
        elif op=="scale":
            z=x[j]*y
        elif op=="shift":
            z=x[j] if j else x[0]+y
        elif op=="*":
            z=sum(x[i]*y[j-i] for i in range(j+1))
        else:
            check(op=='inv','unknown node')
            z=inv(x[0]) if not j else -c[0]*sum(x[i]*c[j-i] for i in range(1,j+1))
        c.append(z)
        return z

def gauge(n):
    return 11-2*n/3,102-38*n/3,q(2857,2)-5033*n/18+325*n*n/54

Dbox=q(57,4)

def flow(n,v,D=Dbox):
    """Infrared-time ODE, Eqs. (3)-(4). D is the box coefficient."""
    a,x,w,A,B=v
    b0,b1,b2=gauge(n)
    z=inv(1+w)
    b=1-2*x
    f=1-q(2,5)*n*x*z*z
    S=4*(n*n+1)*A+8*n*B
    H=(n*n+4)*A*A+4*n*A*B+3*B*B
    K=6*A*B+2*n*B*B
    return [4*a*a*(b0+2*a*(b1+2*a*b2)),
            x*(32*a-12*x-4*n*x*z*z)+D*a*a*w,
            (2-12*x)*w+b*S*z*z-12*f*x,
            -24*x*A-8*b*z*z*z*H,
            12*f*x*x-24*x*B-8*b*z*z*z*K]

def jac(n,v):
    """Derivative with respect to (a,x,w,A,B) at the chosen box coefficient."""
    a,x,w,A,B=v
    b0,b1,b2=gauge(n)
    z=inv(1+w)
    zz=z*z
    b=1-2*x
    p=q(2,5)*n
    f=1-p*x*zz
    S=4*(n*n+1)*A+8*n*B
    H=(n*n+4)*A*A+4*n*A*B+3*B*B
    K=6*A*B+2*n*B*B
    g=8*b*zz*z
    O=q(0)
    return [
        [8*a*(b0+3*a*b1+8*a*a*b2),O,O,O,O],
        [32*x+2*Dbox*a*w,32*a-24*x-8*n*x*zz,8*n*x*x*zz*z+Dbox*a*a,O,O],
        [O,-12*w-2*S*zz-12+24*p*x*zz,2-12*x-2*b*S*zz*z-24*p*x*x*zz*z,
         4*(n*n+1)*b*zz,8*n*b*zz],
        [O,-24*A+16*zz*z*H,3*g*z*H,-24*x-g*(2*(n*n+4)*A+4*n*B),-g*(4*n*A+6*B)],
        [O,24*f*x-12*p*zz*x*x-24*B+16*zz*z*K,24*p*x*x*x*zz*z+3*g*z*K,
         -6*g*B,-24*x-g*(6*A+4*n*B)]]

def series(n,v,d,steps):
    y=[Jet("var",c) for c in v]
    f=flow(n,y)
    for j in range(d):
        for k,F in enumerate(f):
            y[k].c.append(F[j]/((j+1)*steps))
    return [u.c for u in y]

def tube(n,v,steps):
    T=I(0,U)
    y=v
    for _ in range(12):
        r=[c+T*(f/steps) for c,f in zip(v,flow(n,y))]
        if all(t.inside(u) for t,u in zip(r,y)):
            return y
        y=[t.wide((t.h-t.l)//8+10) for t in r]
    raise ArithmeticError("tube")

def dot(v,w):
    return sum(a*b for a,b in zip(v,w))

def flavor_column(n,v):
    a,x,w,A,B=v
    z=inv(1+w)
    b=1-2*x
    return [4*a*a*(-q(2,3)+2*a*(-q(38,3)+2*a*(-q(5033,18)+325*n/27))),
            -4*x*x*z*z,
            b*(8*n*A+8*B)*z*z+q(24,5)*x*x*z*z,
            -8*b*z*z*z*(2*n*A*A+4*A*B),
            -q(24,5)*x*x*x*z*z-16*b*z*z*z*B*B]

def transport(M,sources):
    # Signed generators of the error. Each input coefficient ranges over
    # [-1,1]. Round matrix-vector products down, charging one ulp per term.
    out=[]
    for row in M:
        terms=[(m,x) for m,x in zip(row,sources) if m]
        vals=[0]*len(sources[0])
        for k,x in terms:
            vals=[a+k*b for a,b in zip(vals,x)]
        out.append([a//U for a in vals])
    return out

class Orbit:
    """m + E [-1,1]^l encloses (a,x,w,A,B,n), see proof Section 7.1."""
    def __init__(self,n,initial):
        self.m=[i.mid() for i in initial+[n]]
        self.E=[[i.h-c.l if j==k else 0 for j in range(6)]
                for k,(i,c) in enumerate(zip(initial+[n],self.m))]
        self.v=[c.wide(sum(map(abs,row))) for c,row in zip(self.m,self.E)]
    def step(self,d,steps):
        v,n=self.v[:5],self.v[5]
        y=tube(n,v,steps)
        first=series(n,v,d-1,steps)
        rem=series(n,y,d,steps)
        m,N=self.m[:5],self.m[5]
        M=[]
        err=[]
        new=[]
        for i,(t,h,J,jn,F) in enumerate(zip(first,rem,jac(n,v),flavor_column(n,v),flow(N,m))):
            r=[a/steps for a in J+[jn]]
            r[i]=r[i]+1
            row=[a.mid().l for a in r]
            M.append(row)
            # Charge the interval part of the first-order Jacobian to new columns.
            spread=sum((a.h-c)*(u.h-e.l) for a,c,u,e in zip(r,row,self.v,self.m))
            val=m[i]+F/steps+sum(t[2:])+h[-1]
            center=val.mid()
            new.append(center)
            err.append(val.h-center.l+spread//U+1+len(self.E[0]))
        self.E=transport(M,self.E)+[self.E[-1]]
        for j,r in enumerate(self.E):
            r.extend([e if i==j else 0 for i,e in enumerate(err)])
        self.m=new+[N]
        self.v=[c.wide(sum(map(abs,row))) for c,row in zip(self.m,self.E)]
        # Horner range including the order-d Lagrange remainder.
        path=[]
        for t,r in zip(first,rem):
            z=r[-1]
            for a in reversed(t):
                z=a+I(0,U)*z
            path.append(z)
        return path


def tr(M):
    return list(zip(*M))

def mm(M,N):
    return [[dot(row,col) for col in tr(N)] for row in M]

def solve(M,y):
    a=[list(r)+[c] for r,c in zip(M,y)]
    for i in range(len(a)):
        j=next(j for j in range(i,len(a)) if a[j][i])
        a[i],a[j]=a[j],a[i]
        a[i]=[z/a[i][i] for z in a[i]]
        for k in range(len(a)):
            if k!=i:
                a[k]=[u-a[k][i]*z for u,z in zip(a[k],a[i])]
    return [r[-1] for r in a]

def quad(P,x):
    return sum(u*dot(row,x) for row,u in zip(P,x))

J5=range(5)
def metric(M):
    # Propose an ellipsoid via a small rational Lyapunov equation.
    H=[[Q(a.mid().l*100000//U,100000) for a in row] for row in M]
    idx=[(i,j) for i in J5 for j in range(i,5)]
    system=[]
    for i,j in idx:
        r=[Q(0) for _ in idx]
        for k in J5:
            r[idx.index(tuple(sorted([i,k])))]+=H[k][j]
            r[idx.index(tuple(sorted([j,k])))]+=H[k][i]
        system.append(r)
    vals=solve(system,[-int(i==j) for i,j in idx])
    P=[[vals[idx.index(tuple(sorted([i,j])))] for j in J5] for i in J5]
    invdiag=[solve(P,[int(i==j) for i in J5])[j] for j in J5]
    check(min(invdiag)>0,"inverse diagonal")
    return [[q(a) for a in row] for row in P],[isqrt(d.numerator*U*U//d.denominator)+1 for d in invdiag]

def positive(M):
    # Symmetric elimination with interval pivots.
    R=[list(row) for row in M]
    for i in J5:
        if R[i][i].l<=0:
            return False
        for j in range(i+1,5):
            a=R[j][i]/R[i][i]
            for k in range(i+1,5):
                R[j][k]=R[j][k]-a*R[i][k]
    return True

anchors={
    'fold':("0.02898972","0.15440101","12.380008","-0.00001102","0.07685480"),
    9: ("0.040901408","0.12992702","2.976344","-0.00031663","0.06102093"),
    10:("0.030412155","0.15238114","10.429195","-0.00001747","0.07571825")}
def trap(j,n,v,R,scale,rate):
    """Verify the inward boundary condition of Section 7.2 on a full box."""
    center=list(map(q,anchors[j]))
    def scaled(y):
        return [[u*t/s for u,s in zip(row,scale)] for row,t in zip(jac(n,y),scale)]
    P,idg=metric(scaled(center))
    check(positive(P),"metric")
    box=[c.wide(-((-r*R.h)//(U*s))) for c,r,s in zip(center,idg,scale)]
    vec=[(u-c)*s for u,c,s in zip(v,center,scale)]
    V=quad(P,vec)
    F=quad(P,[u*s for u,s in zip(flow(n,center),scale)])
    G=mm(P,scaled(box))
    W=[[-G[i][k]-G[k][i]-rate*P[i][k] for k in J5] for i in J5]
    check(V.h<(R*R).l,"entry")
    check(positive(W),"contraction")
    check((4*F).h<(rate*rate*R*R).l,"residual")
    return box

# Local fold range, distinct from the two integer neighborhoods.
nf=rng("10.1700","10.1704")
def dsens(n,y,v,m):
    J=jac(n,y)
    H=flavor_column(n,y)
    def inc(v):
        return [(dot(row,v)+b)/m for row,b in zip(J,H)]
    T=I(0,U)
    box=v
    for _ in range(20):
        t=[c+T*z for c,z in zip(v,inc(box))]
        if all(a.inside(b) for a,b in zip(t,box)):
            return [c+z for c,z in zip(v,inc(box))],box
        box=[u.wide((u.h-u.l)//4+10) for u in t]
    raise ArithmeticError('sensitivity')

def structural(n,y,initial=False):
    a,x,w,A,B=y
    z=inv(1+w)
    L=A+B/n
    check(a.l>0 and x.l>0 and (1-6*x).l>0, "gauge and Yukawa")
    check((1-q(2,5)*n*x*z*z).l>0,"fermion weight")
    check((w+q(1,20)).l>0 and (A+q(1,500)).l>0,"regulator margin")
    if initial:
        g=flow(n,y)
        check(g[4].l>0 and (g[3]+g[4]/n).l>0 and w.l>q(".02").h,"quartic generation")
    else:
        check(B.l>0 and L.l>q(".00002").h,"quartic stability")
    gamma=4-n-6*n*x+4*(1-2*x)*n*(n-1)*(B-A)*z*z*z
    check(gamma.h<0,"anomaly growth")

def tail(j,n,orb,elapsed):
    for _ in range(384-elapsed):
        y=orb.step(11,32)
        structural(n,y)
        check(y[2].l>0,"late crossing")
    R=q({9:'.05',10:'.10','fold':'.05'}[j])
    y=trap(j,n,orb.v[:5],R,[1000,100,3 if j==9 else 1,5000,100],q(1,4))
    structural(n,y)
    check(y[2].l>U,"symmetric tail")
    print("  s >= 12: invariant ellipsoid, w > 1, contraction certified")

def matching(mass=q(3,50),radius=0):
    return [c.wide(radius) for c in (q(1,40),q(1,10),mass)]+[q(0),q(0)]

def window(j,control=False):
    r={9:"0.0001",10:"0.0005"}[j]
    n=q(j).wide(q(r).h)
    orb=Orbit(n,matching(q(".09" if control else ".06"),q("0.0000001").h))
    start,end={9:(8,38),10:(11,18)}[j]
    print("n = %d +/- %s, w0 = %s +/- 1e-7"%(j,r,"0.09" if control else "0.06"))
    for i in range(64):
        left=orb.v[2]
        y=orb.step(10,64)
        structural(n,y,i==0)
        a,x,w,A,B=y
        if control or i<start or i>end:
            check(w.l>0,"unbroken segment")
        elif start<i<end:
            check(w.h<0,"broken segment")
        else:
            right=orb.v[2]
            at_zero=flow(n,[a,x,q(0),A,B])[2]
            if i==start:
                check(left.l>0 and right.h<0 and at_zero.h< -q(".04").h,"onset")
            else:
                light=(1-2*x)*2*(n*n+2)*(A+B/n)-12*(1-q(2,5)*n*x)*x
                radial=(1-2*x)*4*(n*n+1)*(A+B/n)-12*(1-q(2,5)*n*x)*x
                check(radial.h < -q(".20").h,"radial trace sign")
                check(left.h<0 and right.l>0 and at_zero.l>q(".03").h,"restoration")
                check(light.h < -q(".28").h,"light trace sign")
    if control:
        print("  w > 0 throughout [0,1]")
    else:
        print("  onset in (%d/64,%d/64), melt in (%d/64,%d/64)"%(start,start+1,end,end+1))
        print("  at melt: w' > 0.03, same-state sigma+pions < -0.28, full radial only < -0.20")
    tail(j,n,orb,32)

def fold():
    print("n in [10.1700,10.1704], central matching data")
    orb=Orbit(nf,matching())
    v=[q(0)]*5
    for i in range(50):
        left=orb.v[:5]
        y=orb.step(7,200)
        structural(nf,y,i==0)
        v,bx=dsens(nf,y,v,200)
        if 43<=i<47:
            check(dot(jac(nf,y)[2],flow(nf,y)).l>U,"fold convexity")
            check(bx[2].l>q(".003").h,"flavor derivative")
            if i==43:
                check(flow(nf,left)[2].h<0,"left slope")
            if i==46:
                check(flow(nf,orb.v[:5])[2].l>0,"right slope")
        else:
            check(y[2].l>0,"outside fold")
    for edge,neg in [("10.1700",True),("10.1704",False)]:
        z=Orbit(q(edge),matching())
        for _ in range(45):
            z.step(7,200)
        w=z.v[2]
        slope=flow(q(edge),z.v[:5])[2]
        if neg:
            check(w.h< -q("0.000001").h,"lower parameter sign")
        else:
            check((w-slope*slope/2).l>q("0.000001").h,"upper parameter sign")
    print("  unique fold at s in (0.215,0.235), w_ss > 1 and w_n > 0.003")
    tail("fold",nf,orb,8)


def projection(n,t,A,B,mutation=""):
    # Direct block traces in canonical real coordinates at diag(t).
    rho=sum(u*u for u in t)
    t2=sum(u**4 for u in t)
    diag=[]
    for i,u in enumerate(t):
        diag.extend([(2*rho+4*u*u)*A+6*u*u*B,2*rho*A+2*u*u*B])
        for v in t[:i]:
            for sign in (1,-1):
                e=2*rho*A+2*B*(u*u+v*v+sign*u*v)
                diag.extend([e,e])
    tr2=sum(a*a for a in diag)+16*A*A*(rho*rho-t2)
    S=4*(n*n+1)*A+(4 if mutation=="partner multiplicity" else 8)*n*B
    H=(n*n+4)*A*A+4*n*A*B+3*B*B
    K=(3 if mutation=="mixed quartic" else 6)*A*B+2*n*B*B
    check(len(diag)==2*n*n and sum(diag)==S*rho,"linear trace")
    check(tr2==8*(H*rho*rho+K*t2),"quadratic trace")
    P=4*(n*n+1)*H+8*n*K
    coeff=10 if mutation=="anisotropy" else 12
    check(4*(n*n+1)*P==(n*n+4)*S*S+4*coeff*(n*n-1)**2*B*B,
          "square completion")
    L=Q(B,n)+A
    split=2*(n*n+2)*L+2*L+(n*n-1)*(2*L+Q(4*B,n))
    check(split==S,"mode split")

def exact_tests():
    for n in range(8,12):
        for t in [[1]*n,[1]+[0]*(n-1),list(range(1,n+1))]:
            for A,B in [(1,0),(0,1),(-2,3)]:
                projection(n,t,A,B)
        # At diagonal fields the complementary determinant minors give
        # opposite signs for the two possible Kronecker contractions.
        t=list(range(1,n+1))
        prod=1
        for u in t:
            prod*=u
        for A,B in [(3,-2),(0,1),(1,0)]:
            c=sum((2*A*i*j-2*B*i*j)*(prod//(i*j)) for i in t for j in t if i!=j)
            check(c==2*(A-B)*n*(n-1)*prod,"determinant contraction")
    # AD test of all six hand-coded derivative columns at two regular rational states.
    for n,v in [(q(9),list(map(q,anchors[9]))),
                (q('10.17'),list(map(q,['.025','.05','-.013','-.0004','.007'])))]:
        deriv=[r+[p] for r,p in zip(jac(n,v),flavor_column(n,v))]
        for j in range(6):
            inputs=[Jet("var",c) for c in v+[n]]
            for k,u in enumerate(inputs):
                u.c.append(q(int(k==j)))
            for i,F in enumerate(flow(inputs[5],inputs[:5])):
                _=F[0]
                gap=F[1]-deriv[i][j]
                check(gap.l<=0<=gap.h and gap.mag()<10**8,"Jacobian")
    # Multiply the lower bound minus 64 by (n^2+1), shift n=9+t.
    # Check all coefficients by exact interpolation at four integers.
    for x0 in [0,1]:
        vec=[]
        for n0 in (9,10,11,12):
            M=n0*n0+1
            vec.append((96*n0*(1-2*x0)-288-64)*M-72*(7*M+9)*(1-Q(2,5)*n0*x0))
        c=solve([[Q(t**j) for j in range(4)] for t in range(4)],vec)
        check(all(d>0 for d in c),"contact bound")
        # Use the difference as well, since the expression is affine in x.
        if x0==0:
            c0=c
        else:
            check(all(u>v for u,v in zip(c,c0)),"contact slope")
    # Exact scale and constant inequalities used for the global bounds.
    check(q(4*9*19,16*3).l==Dbox.l==Dbox.h,"gauge box normalization")
    check(10**2*Q(4,3)**9<40**2,"determinant norm")
    check(Q(95,100)-2*Q(132,1000)-32*Q(4,10000)>0,"inner Hessian bound")
    check(Q(3,8)>Q(132,1000)+Q(4,10000),"outer Hessian bound")
    check(2*Q(2,100000)>Q(1,200000),"radial convexity")
    print("PASS block traces, mode split, square completion, determinant and derivative tests")
    print("PASS contact lower bound for n >= 9 and global stability constants")

def mutated(case):
    if case in ("partner multiplicity","mixed quartic","anisotropy"):
        projection(9,list(range(1,10)),2,3,case)
    elif case=="missing box source":
        n=q(9)
        y=matching()
        inputs=[Jet("var",c) for c in y]
        for k,u in enumerate(inputs):
            u.c.append(q(int(k==2)))
        fx=flow(n,inputs,D=0)[1]
        _=fx[0]
        gap=fx[1]-jac(n,y)[1][2]
        check(gap.l<=0<=gap.h,"Yukawa derivative")
    elif case=="heavier starting meson":
        z=Orbit(q(9),matching(q(".09")))
        for _ in range(16):
            z.step(10,64)
        check(z.v[2].h<0,"broken segment")
    elif case=="negative adjoint quartic":
        y=list(map(q,anchors[9]))
        y[4]=-y[4]
        structural(q(9),y)
    elif case=="shifted infrared state":
        y=list(map(q,anchors[9]))
        y[2]=y[2]+1
        trap(9,q(9),y,q(".05"),[1000,100,3,5000,100],q(1,4))
    elif case=="excessive contraction rate":
        y=list(map(q,anchors[10]))
        trap(10,q(10),y,q(".1"),[1000,100,1,5000,100],q(20))

def negatives():
    cases=[("partner multiplicity","linear trace"),
           ("mixed quartic","quadratic trace"),
           ("anisotropy","square completion"),
           ("missing box source","Yukawa derivative"),
           ("heavier starting meson","broken segment"),
           ("negative adjoint quartic","quartic stability"),
           ("shifted infrared state","entry"),
           ("excessive contraction rate","contraction")]
    for case,reason in cases:
        try:
            mutated(case)
        except ArithmeticError as exc:
            if str(exc)!=reason:
                raise
            print("REJECT %s (%s)"%(case,reason))
        else:
            raise ArithmeticError("mutation survived: "+case)
    print("PASS %d/%d negative controls rejected"%(len(cases),len(cases)))

if __name__=="__main__":
    print("PC-12719 | Partial Result | specified projected flow only")
    exact_tests()
    negatives()
    window(9)
    window(10)
    window(9,control=True)
    fold()
    print("PASS finite trajectories and infinite infrared tails")

