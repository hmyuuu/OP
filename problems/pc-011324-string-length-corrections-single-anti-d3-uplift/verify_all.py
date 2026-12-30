"""Offline finite certificates for PC-11324. All interval endpoints are scaled integers."""
from fractions import Fraction as F
from itertools import permutations, product
from math import comb, factorial, isqrt

D = 10**52


def check(ok, what):
    if not ok:
        raise AssertionError(what)


class I:
    __slots__ = ('l', 'u')

    def __init__(self, x=0, upper=None):
        if upper is None:
            x = F(x) * D
            self.l, self.u = x // 1, -((-x) // 1)
        else:
            self.l, self.u = x, upper
            check(x <= upper, "interval order")

    def __add__(self, b):
        b = box(b)
        return I(self.l + b.l, self.u + b.u)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.u, -self.l)

    def __sub__(self, b):
        return self + (-box(b))

    def __rsub__(self, a):
        return box(a) - self

    def __mul__(self, b):
        if isinstance(b, int):
            a, c = self.l*b, self.u*b
            return I(min(a,c), max(a,c))
        b = box(b)
        vals = (self.l*b.l, self.l*b.u, self.u*b.l, self.u*b.u)
        return I(min(vals)//D, -((-max(vals))//D))

    __rmul__ = __mul__

    def __truediv__(self, b):
        if isinstance(b, int) and b > 0:
            return I(self.l//b, -((-self.u)//b))
        b = box(b)
        check(b.l > 0, "positive denominator")
        return self * I(D*D//b.u, -((-D*D)//b.l))

    def __rtruediv__(self, a):
        return box(a) / self

    def __pow__(self, n):
        check(n >= 0, "nonnegative power")
        if n == 0:
            return I(1)
        if n == 1:
            return self
        y = self**(n//2)
        return y*y*self if n % 2 else y*y

    def root(self, degree):
        check(self.l >= 0, "root domain")
        def floor_root(n):
            if degree == 2:
                return isqrt(n)
            b = 1 << ((n.bit_length()+degree-1)//degree)
            while b**degree > n:
                b = ((degree-1)*b + n//b**(degree-1))//degree
            check(b**degree <= n < (b+1)**degree, "root bracket")
            return b
        m = D**(degree-1)
        return I(floor_root(self.l*m), floor_root(self.u*m)+1)

    def inside(self, lo, hi):
        return self.l > I(lo).u and self.u < I(hi).l

    def show(self, places=7):
        s = 10**places
        def fmt(n):
            t = abs(n)
            return ('-' if n < 0 else '') + str(t//s) + '.' + str(t%s).zfill(places)
        return '[' + fmt(self.l*s//D) + ', ' + fmt(-((-self.u*s)//D)) + ']'


def box(x):
    return x if isinstance(x, I) else I(x)


def atan_inv(n):
    a = sum(F((-1)**k, (2*k+1)*n**(2*k+1)) for k in range(40))
    return I(I(a).l, I(a+F(1,81*n**81)).u)


PI = 16*atan_inv(5) - 4*atan_inv(239)


def integral():
    # Taylor integration of x a(x) c(x)^(1/3) / b(x)^3, see proof.
    N, K = 52, 256
    common = factorial(K+3)*8**K
    weights = []
    for j in range(N+1):
        row = []
        for n in range(j+j%2, K+1, 2):
            p = comb(n,j) * (common//(8**(n-j)*factorial(n+3)))
            row.append((n-j, (n+2)*p, (n+2)*(n+3)*p, (2**(n+3))*p))
        weights.append(row)
    def coeff(v):
        # Positivity at midpoint plus one bounds the positive tail.
        return I(v*D//common, -((-v*D)//common) + D//10**45)
    total = I()
    for k in range(120):
        u = 2*k+1
        m = I(F(u,8))
        powers = [1]
        for n in range(K):
            powers.append(powers[-1]*u)
        a, b, c = [], [], []
        for row in weights:
            av = bv = cv = 0
            for e, p, q, r in row:
                t = powers[e]
                av += t*p
                bv += t*q
                cv += t*r
            a.append(coeff(av))
            b.append(coeff(bv))
            c.append(coeff(cv))
        w = [c[0].root(3)]
        for n in range(1,N+1):
            w.append(sum((4*j-3*n)*c[j]*w[n-j] for j in range(1,n+1))/(3*n*c[0]))
        y = [sum(a[j]*w[n-j] for j in range(n+1)) for n in range(N+1)]
        for _ in range(3):
            for n in range(N+1):
                y[n] = (y[n] - sum(b[j]*y[n-j] for j in range(1,n+1)))/b[0]
        y = [m*y[n] + (y[n-1] if n else 0) for n in range(N+1)]
        total += sum(2*y[n] / ((n+1)*8**(n+1)) for n in range(0,N+1,2))
    error = I(F(30*256, 2**N)).u
    return total + I(-error, error + D//10**14)


def trig(x):
    check(x.inside('-1.6','1.6'), "trig domain")
    y = -x*x
    def series(s):
        t = I(1)
        for k in range(20,0,-1):
            t = 1 + y*t/((2*k+s)*(2*k+s-1))
        return t*(x if s else 1) + I(-10**12, 10**12)
    return series(1), series(0)


def interval(a, b):
    return I(box(a).l,box(b).u)


def coeffs():
    return [interval(F(x)-F(1,100), F(x)+F(1,100)) for x in
            '8.825 1.891 2.448 8.696 32.61 2.174 14.64 18.65'.split()]


def sv(x,a,b,C):
    c1,c2,c3,c4,c5,c6,c7,c8 = C
    s,h = trig(x)
    t = h/s
    v = s*s
    q = a-x+s*h
    r = q/v
    m = (b*v*v+q*q).root(2)
    W = m+q
    A = c3-c1 + (c4-2*c2)*t**2 - c2*t**4 + c5*t**4*r*r - c6*t**3*r
    J = c7 + c8*t/s
    AA = -(1+t*t)*(2*(c4-2*c2)*t - 4*c2*t**3 + 4*c5*t**3*r*r-3*c6*t*t*r)
    AA -= (2+2*t*r)*(2*c5*t**4*r-c6*t**3)
    wp = 2*v*(b*s*h-W)/m
    hp = (wp+2*v)*A + m*AA-2*v*J-q*c8*(1+2*t*t)/s
    return W/(2*a), (m*A+q*J)/(2*a), hp, m, W, wp


def crit(x,b):
    s,h = trig(x)
    return x - s*h + (b*s*h-s**3/h)/2


def root_angle(M,sgn,b):
    a = PI/M
    l,h = (I('0.35'),I('0.78')) if sgn>0 else (I('0.79'),I('1.1'))
    for _ in range(42):
        x = I((l.l+h.u)//2,(l.l+h.u)//2)
        y = sgn*(crit(x,b)-a)
        if y.u < 0:
            l=x
        elif y.l > 0:
            h=x
        else:
            break
    check((sgn*(crit(l,b)-a)).u < 0 < (sgn*(crit(h,b)-a)).l, "stationary bracket")
    check((h-l).u < D//10**8, "stationary precision")
    return interval(l,h)


def pairs(M,b,C):
    a = PI/M
    l,h = (root_angle(M,j,b) for j in (1,-1))
    z,k = sv(l,a,b,C)[:2]
    y,v = sv(h,a,b,C)[:2]
    check((y-z).l > 0 and (v-k).u < 0, "barrier signs")
    print(M,'angles',l.show(),h.show(),'V',z.show(),y.show(),'barrier',(y-z).show(),
          'H/(2a)',k.show(3),v.show(3),'slope',(v-k).show(3))


def onset(b,C):
    for M,lo,hi,x in [(13,'41','41.4','.78104'), (16,'17','17.3','.74456'),
                       (18,'13.8','14','.72032'), (20,'11.9','12.1','.69792')]:
        a=PI/M
        left,right = (root_angle(M,j,b) for j in (1,-1))
        def deriv(angle,X):
            _,_,hp,_,_,wp=sv(angle,a,b,C)
            return hp+wp*I(X)**2
        check(deriv(I(x),hi).l>0,"onset witness")
        todo = [interval(left,right)]
        leaves=0
        while todo:
            angle=todo.pop()
            if angle.u-angle.l < D//16 and deriv(angle,lo).u<0:
                leaves+=1
                continue
            check(angle.u-angle.l > D//10**7, "onset lower bound")
            mid=(angle.u+angle.l)//2
            todo.extend((I(angle.l,mid),I(mid,angle.u)))
        print("M",M,"first-hemisphere onset X in ("+lo+", "+hi+")","cells",leaves)


def gradient(b,C,limit=38):
    # H on stationary locus, bound -dH/dpsi. Substitute u=t^2.
    c1,c2,c3,c4,c5,c6,c7,c8=C
    A = [c3-c1,c4-2*c2+c5/4+c6/2,-c2-b*c5/2-b*c6/2,b*b*c5/4]
    P = A+[I()]
    for i in range(4):
        P[i+1] += b*A[i]
    P[0] -= c7
    P[1] += b*c7
    # H = P/(2*t*(1+u)) + c8*(b*u-1)/(2*sqrt(1+u))
    R = [I() for _ in range(6)]
    for i,p in enumerate(P):
        R[i] += (2*i-1)*p
        R[i+1] += (2*i-3)*p
    R[1] -= 2*limit
    R[2] -= 2*limit
    # t*sqrt(1+u) >= u. large interval tail shifted u=4+v
    T = R[:]
    T[2] += c8*(2*b+1)
    T[3] += c8*b
    for i in range(6):
        check(sum(T[j]*comb(j,i)*4**(j-i) for j in range(i,6)).l>0,"gradient tail")
    for n in range(512):
        l = I(F(n,128))
        # sqrt(u*(1+u)) >= sqrt(l*(1+l)) + (u-l)
        Q = T[:]
        d = c8*((l*(1+l)).root(2)-l)
        Q[1] += (2*b+1)*d
        Q[2] += b*d
        shifted = [sum(Q[j]*comb(j,i)*l**(j-i) for j in range(i,6)) / 128**i for i in range(6)]
        check((shifted[0]+sum(I(min(0,z.l),0) for z in shifted[1:])).l>0, "gradient core")


def slope_test(x,a,b,C,part):
    s,h = trig(x-PI/2)
    s,h = h,-s
    c1,c2,c3,c4,c5,c6,c7,c8=C
    v = s*s
    q = a-x+s*h
    qp = -2*v
    m2 = b*v*v + q*q
    if m2.l <= 0:
        return False
    m = m2.root(2)
    mp = 2*v*(b*s*h-q)/m
    eta = interval(0,12)
    A0 = c3-c1
    A2 = c4-2*c2
    if part in (0,3):
        # sign after multiplication by s^9, continuous up to the pole
        y = A0*s**8 + A2*h**2*s**6-c2*h**4*s**4+c5*h**4*q*q-c6*h**3*q*s**3
        dy = (-2*A2*h*s**6+4*c2*h**3*s**4-4*c5*h**3*q*q+3*c6*h*h*q*s**3)*s
        dy += (8*A0*s**7+6*A2*h*h*s**5-4*c2*h**4*s**3-3*c6*h**3*q*v)*h
        dy += (2*c5*h**4*q-c6*h**3*s**3)*qp
        z = c7*v+c8*h
        dz = 2*c7*s*h-c8*s
        p = m*(s*dy-8*h*y)+s*mp*y+s**6*((s*qp-2*h*q)*z+s*q*dz)
        p += s**9*eta*(mp+qp)
        return (p+13*s**9).u<0 if part==0 else p.l>0
    t = h/s
    r = q/v
    tp = -1-t*t
    rp = -2-2*t*r
    J = c7+c8*t/s
    jp = -c8*(1+2*t*t)/s
    A = A0 + A2*t*t-c2*t**4+c5*t**4*r*r-c6*t**3*r
    At = 2*A2*t-4*c2*t**3+4*c5*t**3*r*r-3*c6*t*t*r
    Ar = 2*c5*t**4*r-c6*t**3
    ap = At*tp+Ar*rp
    if part==1:
        return (mp*A+m*ap+qp*J+q*jp+eta*(mp+qp)).u < -13*D
    att = 2*A2-12*c2*t*t+12*c5*t*t*r*r-6*c6*t*r
    atr = 8*c5*t**3*r-3*c6*t*t
    arr = 2*c5*t**4
    app = att*tp*tp+2*atr*tp*rp+arr*rp*rp-2*At*t*tp-2*Ar*(tp*r+t*rp)
    jpp = c8*t*(5+6*t*t)/s
    mpp = (4*s*h*(b*s*h-q)+2*v*(b*(h*h-v)-qp)-mp*mp)/m
    qpp = -4*s*h
    second = mpp*A+2*mp*ap+m*app+qpp*J+2*qp*jp+q*jpp+eta*(mpp+qpp)
    return second.l > 0


def cover(b,C):
    ds = (I(),I('0.35'),PI/2,I('1.8'),PI)
    for part,(l,u) in enumerate(zip(ds,ds[1:])):
        todo = [(interval(l,u), interval(PI/20,PI/13))]
        leaves = 0
        while todo:
            x,a = todo.pop()
            if slope_test(x,a,b,C,part):
                leaves += 1
                continue
            wx,wa=x.u-x.l,a.u-a.l
            check(wx > D//10**6, 'slope at '+x.show()+' a='+a.show())
            if wx*3>=wa:
                mid=(x.l+x.u)//2
                todo.extend([(I(x.l,mid),a),(I(mid,x.u),a)])
            else:
                mid=(a.l+a.u)//2
                todo.extend([(x,I(a.l,mid)),(x,I(mid,a.u))])
        print('part',part,'boxes',leaves)


# Gaussian integers. Work in units f=3 so e=4.
def mul(z,w):
    x,y=z
    a,b=w
    return (x*a-y*b,x*b+y*a)


def scale(k,z):
    return (k*z[0],k*z[1])


def total(zs):
    x=y=0
    for a,b in zs:
        x+=a
        y+=b
    return (x,y)


def eps(p):
    if len(set(p)) != len(p):
        return 0
    return (-1)**sum(y<x for i,x in enumerate(p) for y in p[i+1:])


def tensor(mut=""):
    U = range(6)
    G = dict.fromkeys(product(U,repeat=3),(0,0))
    for bits in product(range(2),repeat=3):
        v = tuple(2*j+k for j,k in enumerate(bits))
        phases = [(1,0),(0,1),(-1,0),(0,-1)]
        z = scale(3-2*sum(bits), phases[sum(bits)])
        for p in permutations(range(3)):
            G[tuple(v[i] for i in p)] = scale(eps(p),z)
    norm = sum(x*x+y*y for x,y in G.values())
    check(norm==144, "flux norm")
    S = {}
    for p in G:
        S[p] = total(scale(eps(p+l),G[l]) for l in permutations(U,3))
        check(S[p]==mul((0,-6),G[p]), "duality")
    def bilinear(V):
        return {(i,j):total(mul(V[i,k,l],V[j,k,l]) for k,l in product(U,repeat=2))
                for i,j in product(U,repeat=2)}
    B = bilinear(G)
    for (i,j),z in B.items():
        w = mul((1-i%2,i%2),(1-j%2,j%2))
        expected = scale(16,w) if i//2==j//2 else (0,0)
        check(z==expected, "G bilinear")
    E = [4*(i%2) for i in U]
    if mut=="warp":
        E = [3*(i%2) for i in U]
    EB = total(scale(E[i],B[i,i]) for i in U)
    check(EB==(-192,0), "electric Hessian")
    mag = total(scale(eps((j,k,l,m,n,i))*E[i],mul(G[i,j,k],G[l,m,n]))
                for i,j,k,l,m,n in permutations(U))
    if mut=="magnetic":
        mag=scale(-1,mag)
    for sigma in (1,-1):
        orientation = 1 if mut=="projector" else sigma
        # 12 P_sigma G
        proj = {p:total([scale(6,G[p]),mul((0,-orientation),S[p])]) for p in G}
        L = bilinear(proj)
        quartic = total(mul(L[i,j],L[j,i]) for i,j in L)
        check(quartic==(0,0), "quartic")
        rg = total(scale(-4*E[i],L[i,i]) for i in U)
        wsign = -sigma if mut=="WZ" else sigma
        fg = mul((0,-1),total([scale(-24,mag),mul((0,144*wsign),EB)]))
        target=(768 if sigma<0 else 0,0)
        check(rg==scale(144,target), "curvature vertex")
        check(fg==scale(72,target), "five-form vertex")
        if sigma == -1:
            gamma = (F(rg[0],144) + F(fg[0],72))/4**2
    return gamma


def normalization(gamma,mut=""):
    # Ratios of disk coefficients to pi^2 e^2 alpha'^2/g_s
    CC = 1 if mut=="conjugate" else 2
    leading = 1 if mut=="tension" else 2
    charged = -F(1,64)*CC*F(1,6)*gamma/leading
    reference = -F(3,24)
    check(charged/reference==2, "disk ratio")
    return charged/reference


def tests(b,C,gamma):
    def reject(label,fn,reason):
        try:
            fn()
        except AssertionError as err:
            check(str(err)==reason, "unexpected failure")
            print('REJECT',label,'/',reason)
        else:
            raise AssertionError("surviving mutation " + label)
    for mut,reason in [('warp','electric Hessian'),('magnetic','five-form vertex'),
                       ('WZ','five-form vertex'),('projector','curvature vertex')]:
        reject(mut,lambda:tensor(mut),reason)
    for mut in ('conjugate','tension'):
        reject(mut,lambda:normalization(gamma,mut),'disk ratio')
    reject("gradient 40",lambda:gradient(b,C,40),"gradient core")
    bad=C[:]
    bad[4]=-bad[4]
    reject("negative c5", lambda:gradient(b,bad),"gradient tail")
    reject("b0 fourth power squared",lambda:root_angle(13,-1,b*b),"stationary bracket")


def uplift(c,ratio):
    # Bound E1/disk - (1-3gs/pi), uniformly in C0.
    xmax=F(266,1000)
    t=2*PI/xmax
    q=1/sum(t**n/factorial(n) for n in range(80))
    tail=24*q*(1+q)/(1-q)**3
    check(tail.u < D*2//10**9, "modular tail")
    print('E1/disk nonperturbative remainder < 2e-9')
    for M,v in [(16,'1.051'),(16,'0.913'),(18,'0.796'),(20,'0.808'),
                (16,'0.746'),(13,'3.449')]:
        X=interval(F(v)-F(1,2000),F(v)+F(1,2000))
        gs=X/M
        check(gs.u<=I(xmax).l and (X*X).u<12*D,"parameter box")
        disk=-ratio*c/(X*X)
        dressed=disk*(1-3*gs/PI+I(-tail.u,tail.u))
        check(dressed.u < 0,"charged sign")
        print("M",M,"X",v,"charged disk",disk.show(4),"E1",dressed.show(4),
              "positivity threshold",(-1-dressed).show(4))


def main():
    check(PI.inside('3.14159265358979323846264338327950288',
                    '3.14159265358979323846264338327950289'),"Machin")
    check(F(8*62**258, factorial(258))*F(4,3)<F(1,10**45), "coefficient cutoff")
    check(F(8,5)**42/factorial(42)<F(1,10**40),"trig cutoff")
    z=integral()
    check(z.inside('0.71804978146','0.71804978147'),"warp integral")
    beta=(I(4)/3).root(3)*z.root(2)
    b=beta**2
    c=2*PI**2/(9*z**3)
    e=16/(9*beta**3)
    c_alt=PI**2*e**2/8
    check((c-c_alt).inside('-0.000000001','0.000000001'),"curvature")
    print('PC-11324 | protected vertices and truncated five-brane model')
    print("I0",z.show(12),"b0^2",beta.show(12),"c",c.show(10))
    gamma=tensor()
    ratio=normalization(gamma)
    print("anti pi^2 Gamma2/e^2 =",gamma,"| Gamma4 = 0 | D3 both zero")
    uplift(c,ratio)
    C=coeffs()
    gradient(b,C)
    print("stationary-locus angular derivative < -38 (512 cells + tail)")
    a=crit(PI/4,b)
    _,_,hp,m,w,_=sv(PI/4,a,b,C)
    shift=hp*m*m/w/PI
    check(shift.inside('-6.26','-6.19'), "fold response")
    print("critical p/M",(a/PI).show(9),"fold slope",shift.show(6))
    for M in (13,16,18,20):
        pairs(M,b,C)
    cover(b,C)
    onset(b,C)
    print("H + X^2 W | slope < -13 to pi/2, convex to 1.8, increasing to pi")
    tests(b,C,gamma)
    print("PASS | 9 mutations rejected. No bound on physical omitted terms.")


if __name__=="__main__":
    main()
