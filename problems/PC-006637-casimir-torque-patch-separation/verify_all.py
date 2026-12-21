#!/usr/bin/env python3
"""PC-6637. Run with ordinary Python 3. All bounds use integers or rationals."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial, isqrt

if not __debug__:
    raise SystemExit("Refusing -O")

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

# Closed intervals on a fixed grid. Multiplication and division round out.
S = 10**28
class I:
    __slots__ = ("l", "h")
    def __init__(self, l, h):
        if l > h:
            raise ValueError("reversed interval")
        self.l, self.h = l, h

    def __neg__(self):
        return I(-self.h, -self.l)

    def __add__(self, other):
        if type(other) is int:
            return I(self.l + other*S, self.h + other*S)
        return I(self.l + other.l, self.h + other.h)
    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        if type(other) is int:
            if other < 0:
                return -self * (-other)
            return I(self.l * other, self.h * other)
        l, h, a, b = self.l, self.h, other.l, other.h
        if l >= 0 and a >= 0:
            return I(l*a//S, -((-h*b)//S))
        v = l*a, l*b, h*a, h*b
        return I(min(v)//S, -((-max(v))//S))
    __rmul__ = __mul__

    def __truediv__(self, other):
        if type(other) is int:
            if other <= 0:
                raise ValueError("expected positive integer")
            return I(self.l//other, -((-self.h)//other))
        a, b = other.l, other.h
        if b < 0:
            return (-self) / (-other)
        if a <= 0:
            raise ValueError("division across zero")
        return I(self.l*S//(b if self.l >= 0 else a),
                 -((-self.h*S)//(a if self.h >= 0 else b)))

    def __rtruediv__(self, other):
        return num(other) / self

    def sq(self):
        a, b = self.l**2, self.h**2
        return I(0 if self.l <= 0 <= self.h else min(a,b)//S, -((-max(a,b))//S))

    def sqrt(self):
        return I(isqrt(self.l*S), isqrt(self.h*S)+1)

    def plusminus(self, rad):
        return I(self.l - rad.h, self.h + rad.h)

    def bound(self):
        return max(-self.l, self.h)

    def show(self, digits=10):
        t = 10**digits
        def fmt(j):
            return ('-' if j < 0 else '') + str(abs(j)//t) + '.' + str(abs(j)%t).zfill(digits)
        return '[' + fmt(self.l*t//S) + ', ' + fmt(-((-self.h*t)//S)) + ']'

def num(x):
    a = F(x)*S
    return I(a.numerator//a.denominator, -((-a.numerator)//a.denominator))

def certify(x, low, high, name):
    require(F(low)*S <= x.l <= x.h <= F(high)*S, name + " outside target")

def negexp(x):
    # exp(-x), 0 <= x <= 128
    require(0 <= x.l and x.h <= 128*S, "exp range")
    y = x/128
    v = num(1)
    for j in range(26, 0, -1):
        v = 1 + (v*y)/j
    v = 1 / v.plusminus(num(F(3, factorial(27))))
    for j in range(7):
        v = v.sq()
    return v

def atan_inv(m):
    n = 24
    return num(sum(F((-1)**j, (2*j+1)*m**(2*j+1)) for j in range(n))).plusminus(
        num(F(1,(2*n+1)*m**(2*n+1))))

PI = 16*atan_inv(5)-4*atan_inv(239)
# Frequency in 10^14 rad/s. All lengths below in nm. Torque in 10^-26 N m.
KT = num('1.380649')*300000
XI = 4*PI.sq()*KT/662607015*100
# kBT = 414194.7 * 1e-26 J, h = 662607015 * 1e-42 J s
STEP = 640*XI*100000/299792458
HEIGHTS = (320,400,480,560,640)
SCALE = 4*KT*72**3/640**3
E0 = num('8.8541878128')  # in 10^-12 F/m

def eps(omega, ci, cu, wi, wu):
    return 1+num(ci)/(1+(omega/num(wi)).sq())+num(cu)/(1+(omega/num(wu)).sq())

@lru_cache(None)
def matrix(n, mode):
    # Exact rows times 2^(2n+1). mode 0 longitudinal, 1 transverse.
    return tuple(tuple(comb(l+j,l+mode) << (2*n-l-j)
                       for j in range(1,n+1)) for l in range(1,n+1))

@lru_cache(None)
def truncation(n, mode, ftop):
    # Bound |b_l| at all l>n, then propagate this boundary error to l=1.
    f = F(ftop,100)
    u = f**(n+2)/(1-f)
    for m in range(1,n+1):
        r = F(m,m+1)
        u += f**(m+1)*r**n * (F(m,(m+1)**2)+F(n+1,(m+1)**3)
                              if not mode else F(1,(m+1)**3))
    D = 1 << (2*n+1)
    mat = matrix(n, mode)
    tail = [D-(0 if mode else D >> (l+1))-sum(row)
            for l,row in enumerate(mat,1)]
    require(min(tail) >= 0, "negative omitted row")
    w = [S]*n
    for _ in range(56):
        w = [-((-ftop*(S*t + sum(a*x for a,x in zip(row,w))))//(100*D))
             for row,t in zip(mat,tail)]
    return num(u)*I(0,w[0])

def response(e, mode, static, high=False):
    n, top = (116,50) if static else ((16,25) if high else (72,38))
    require(e.l > S and ((e-1)/(e+1)).h*100 <= top*S, "sphere contraction")
    f = [(e-1)*l/((e+1)*l+1) for l in range(1,n+1)]
    D = 1 << (2*n+1)
    mat = matrix(n,mode)
    # A single approximate fixed point suffices. Bound the exact residual.
    v = [0]*n
    def rhs(v):
        out = []
        for l,(row,fl) in enumerate(zip(mat,f)):
            a = sum(coef*x for coef,x in zip(row,v))
            value = (S*D if l == 0 else 0) + (-a if mode else a)
            out.append(fl*I(value//D, -((-value)//D)))
        return out
    for _ in range(48):
        u = rhs(v)
        resid = max((x-I(y,y)).bound() for x,y in zip(u,v))
        if resid < 10**12:
            break
        v = [(x.l+x.h)//2 for x in u]
    else:
        u = rhs(v)
        resid = max((x-I(y,y)).bound() for x,y in zip(u,v))
    return I(v[0],v[0]).plusminus(I(0,2*resid)+truncation(n,mode,top))

def legendre(x):
    a,b = num(1),x
    for n in range(2,21):
        a,b = b, ((2*n-1)*x*b-(n-1)*a)/n
    return a,b

@lru_cache(None)
def gauss():
    # All 20 roots in disjoint sign brackets, with analytic weights.
    brackets = []
    s = 1
    for i in range(1,101):
        t = legendre(num(i)/100)[1]
        require(t.l > 0 or t.h < 0, "scan")
        if s*t.l < 0:
            brackets.append(((i-1)*S//100,i*S//100,s))
            s = -s
    require(len(brackets)==10, "Gauss root count")
    out = []
    for lo,hi,sgn in brackets:
        for _ in range(57):
            mid = (lo+hi)//2
            y = legendre(I(mid,mid))[1]*sgn
            if y.l > 0:
                lo = mid
            elif y.h < 0:
                hi = mid
            else:
                break
        x = I(lo,hi)
        require(hi-lo < 10**11, "wide root")
        p19 = legendre(x)[0]
        w = (1-x.sq())/(200*p19.sq())
        out.extend(((x,w),(-x,w)))
    require(sum(w for x,w in out).l <= 2*S <= sum(w for x,w in out).h,"weights")
    return out

@lru_cache(None)
def angles(m):
    if m==1:
        return (num(1)/2,)
    out = []
    for x in angles(m//2):
        y = x.sqrt()
        out.extend(((1+y)/2,(1-y)/2))
    return tuple(out)

def angular_nodes(a,delta):
    u = a/delta
    v = I(min(S,u.l),min(S,u.h))
    rho = 1+v+(v*(2+v)).sqrt()
    m = 1
    while rho.l**(2*m) < 10**22*S**(2*m):
        m *= 2
    return [(x,x*(1-x),x/a) for x in angles(m)]

def kernel(t,a,delta,nodes):
    p = t.sq()
    s2 = 1+(a-1)*p
    s = s2.sqrt()
    A,B = s/(s+a),p/(1+s)
    ab = A-B
    gap = ab.sq()
    result = num(0)
    for x,xy,xa in nodes:
        X = B+ab*x
        se = (s2+delta*(p+(1-p)*xa)).sqrt()
        result += (X.sq()-gap*xy)/(s+se+delta*X)
    return result*delta/len(nodes)

def integrate(n,a,delta):
    require(a.l>=S and 0<delta.l and delta.h<=3500*S, "plate domain")
    nodes = angular_nodes(a,delta)
    if n==0:
        k = kernel(num(0),a,delta,nodes)
        return [k*320**3/d**3 for d in HEIGHTS] # prime weight included
    require(delta.h <= 400*S, "positive frequency contrast")
    start = STEP*n
    stop = num(42)
    values = [num(0) for d in HEIGHTS]
    while start.h < stop.l:
        end = start*13/10
        if end.h >= stop.l:
            end = stop
        c,h = (end+start)/2,(end-start)/2
        require(h.l > 0 and 2*h.h*100 <= 28*c.l, "panel ratio")
        for x,w in gauss():
            r = c+h*x
            val = kernel(STEP*n/r,a,delta,nodes)*r.sq()*w*h
            f = negexp(r/4)
            ex = f.sq().sq()
            for i in range(len(values)):
                values[i] += val*ex
                ex = ex*f
        start = end
    require(start.l==stop.l==start.h,"endpoint")
    return values

def prediction():
    certify(STEP,'.525','.53',"step")
    require(79*STEP.h < 42*S < 80*STEP.l,"cutoff")
    # Error in dimensionless sum, including prime and sphere difference.
    tail = negexp(num(42))*2*(42**2+2*42+2+2*(42**3+3*42**2+6*42+6))
    angular = num(F(80*2*2*2*100000,10**22-1))
    radial = num(F(80*2*42*2*10000)*F(28,100)**40/F(72,100))
    err = tail+angular+radial
    certify(err,0,'1e-12',"quadrature and tail")
    total = [num(0) for d in HEIGHTS]
    point = [num(0) for d in HEIGHTS]
    data = []
    for n in range(80):
        omega = XI*n
        a = eps(omega,'145','4.064','.850','89.6')
        b = eps(omega,'3595','4.128','.850','84.1')
        e = eps(omega,'.829','1.098','.867','203.4')
        Dl = response(e,0,n==0)
        Dt = response(e,1,n==0)
        D = Dl-Dt
        g = (e-1)/(e+2)
        simple = g/(1-g/4)-g/(1+g/8)
        require(0 < D.l < D.h < 2*S,"dimer")
        data.append((a,b-a,D))
        values = integrate(n,a,b-a)
        for i,v in enumerate(values):
            total[i] += D*v
            point[i] += simple*v
        if n==0:
            static = SCALE*total[1].plusminus(angular)
            D0 = D
            print("Static b_L, b_T, D:",Dl.show(12),Dt.show(12),D.show(12))
    C = [SCALE*x.plusminus(err) for x in total]
    P = [SCALE*x.plusminus(err) for x in point]
    print("Quadrature + tail bound (dimensionless):",err.show(16))
    print("d/nm    C/(1e-26 N m)             bead dipoles only")
    for d,c,p in zip(HEIGHTS,C,P):
        print(d,c.show(9),p.show(9))
    print("400 nm zero mode (same units):",static.show(10))
    print("C / bead-dipole result at 400 nm:",(C[1]/P[1]).show(8))
    for a,target in zip(C,["45.3727652","20.3707615","10.3880089","5.7991955","3.4648401"]):
        certify(a,F(target)-F("5e-8"),F(target)+F("5e-8"),"CP coefficient")
    certify(static,".07307985",".07307986","zero-frequency term")
    certify(C[1]/P[1],"1.0543204","1.0543205","sphere correction")
    return C,D0,data,static


# (free image, error, signed Fourier wavenumbers in millionths, saturated
# error signs (0 = variable), dual candidate, RMS certificate endpoints).
# In the free-image cases the first dual entry is determined exactly.
CASES = (
    (False, "0", [135336,598662,598862,1386084,1386284], [],
     "110.302136666 -779.407527495 2111.837105492 -2521.877024788 1114.264298332",
     "17.3568", "17.3569"),
    (True, "0", [-208827,-209027,-593977,-594177], [],
     "0 -461.876993344 942.835680595 -782.980643330 208.044830803",
     "8.30148", "8.30153"),
    (False, "0.2", [258956,259156,921273,921473], [1,-1,1,1,0],
     "19.277266648 -53.480070844 36.784660436 8.685823273 0",
     "13.93114","13.93119"),
    (True, "0.2", [-281336], [1,-1,0,0,0],
     "0 -14.912853597 0 0 0", "6.17595","6.17597")
)
H = tuple(F(5,m)**3 for m in range(4,9))

def linear_solve(columns, rhs):
    require(len(columns)==len(rhs)==5, "system size")
    M = [list(r)+[v] for r,v in zip(zip(*columns),rhs)]
    for i in range(5):
        k = max(range(i,5),key=lambda k:M[k][i].bound())
        M[i],M[k] = M[k],M[i]
        pivot = M[i][i]
        M[i] = [v/pivot for v in M[i]]
        for j in range(5):
            if j != i:
                f = M[j][i]
                M[j] = [v-f*t for v,t in zip(M[j],M[i])]
    return [r[-1] for r in M]

def signal_column(B, signed_u):
    u = num(abs(signed_u))/10**6
    a = B*u.sq()*(1 if signed_u > 0 else -1)
    return [a*negexp(u*m) for m in range(4,9)]

def primal(C,B,image,error,modes,signs):
    cols = [signal_column(num(1),u) for u in modes]
    n = len(cols)
    if image:
        cols.append([num(x) for x in H])
    fixed = [num(0)]*5
    for j,s in enumerate(signs):
        if s:
            fixed[j] = s*error
        else:
            cols.append([num(int(i==j)) for i in range(5)])
    b = [t-a for t,a in zip(C,fixed)]
    sol = linear_solve(cols,b)
    sol[:n] = [v/B for v in sol[:n]]
    require(all(x.l>0 for x in sol[:n]),"negative variance")
    if image:
        require(sol[n].l>0,"image sign")
    for x in sol[n+int(image):]:
        require(x.bound() <= error.l,"free error too large")
    # Use the transposed solve to bound the sum without interval dependency.
    dual = linear_solve(list(zip(*cols)), [num(int(i<n)) for i in range(5)])
    obj = sum(a*w for a,w in zip(b,dual))/B
    direct = sum(sol[:n])
    require(max(obj.l,direct.l)<=min(obj.h,direct.h),"dual basis")
    print("  variances (mV^2)",*(a.show(4) for a in sol[:n]))
    if image:
        print("  image at 400 nm",sol[n].show(6))
    if signs:
        print("  nonsaturated errors",*(a.show(6) for a in sol[n+int(image):]))
    return obj.sqrt()

def check_norm(B,Y,limit):
    # Certify |B u^2 sum y_m exp(-m u)| on [0,8] by Taylor intervals.
    # Beyond 8, u^2 exp(-4u) is decreasing.
    norm = I(0,sum(v.bound() for v in Y))
    require((B*64*negexp(num(32))*norm).h < limit.l, "far tail")
    stack = [(0,8*S)]
    count = 0
    while stack:
        l,h = stack.pop()
        mid = (l+h)//2
        count += 1
        require(h-l>10**9 and count<50000, "dual norm not certified")
        u = I(mid,mid)
        w = I(0,h-mid)
        f = g = r = num(0)
        z = negexp(u)
        zz = z.sq().sq()
        for m,y in enumerate(Y,4):
            v = zz*y
            f += v*u.sq()
            g += v*u*(2-u*m)
            # |d2(u^2 exp(-m u))| <= exp(-m*l) (2+4mh+m^2 h^2)
            r += I(0,y.bound())*(2+4*m*I(h,h)+(m*I(h,h)).sq())
            zz = zz*z
        r = r*negexp(I(l,l)*4)
        upper = B*(I(0,f.bound())+w*I(0,g.bound())+w.sq()*r/2)
        if upper.h > limit.l:
            require((B*f).l<=limit.h and (B*f).h>=-limit.h,"dual violation")
            stack.extend(((l,mid),(mid,h)))
    return count

def dual_bound(C,B,image,error,candidate):
    y = [F(s) for s in candidate.split()]
    if image:
        y[0] = -sum(w*h for w,h in zip(y[1:],H[1:]))/H[0]
        require(sum(w*h for w,h in zip(y,H))==0,"image not nulled")
    Y = [num(w) for w in y]
    limit = num('1.000004')
    count = check_norm(B,Y,limit)
    print("  dual norm <= 1.000004, subintervals tested",count)
    return ((sum(v*w for v,w in zip(C,Y))-error*num(sum(map(abs,y))))/limit).sqrt()

def patches(C,D0):
    B = 4*PI*E0*72**3*D0/(160**2*10)
    single = (C[1]/(B*4*negexp(num(2))/25)).sqrt()
    certify(single,"9.35362","9.35364","single height")
    print("B in torque units per mV^2",B.show(9))
    print("400 nm only, image removed, exact data: RMS mV",single.show(8))
    for image,err,modes,signs,candidate,low,high in CASES:
        print("Five heights, image", "free" if image else "removed", "error",err)
        upper = primal(C,B,image,num(err),modes,signs)
        lower = dual_bound(C,B,image,num(err),candidate)
        bounds = I(lower.l,upper.h)
        print("  minimum RMS mV",bounds.show(7))
        certify(bounds, low,high,"voltage")
    return B


# The full height curve. y = q/(xi_1/c). At fixed n let p=(n/y)^2.
# Tabulate interval bounds on the divided difference [K(p)-K(0)]/p.
def divided_table(a,delta,count):
    if delta.l>0:
        v = a/delta
        v = I(min(v.l,S),min(v.h,S))
    else:
        require(delta.l >= -S//100 and delta.h < 0, "negative contrast")
        v = num(1)
    rho = 1+v+(v*(2+v)).sqrt()
    m = 1
    while rho.l**(2*m) < 10**15*S**(2*m):
        m *= 2
    require(a.l>=S and a.h<=21*S and delta.h<=400*S, "divided kernel range")
    A0 = 1/(a+1)
    base = num(0)
    nodes = []
    for x in angles(m):
        c = x/a
        E = (1+delta*c).sqrt()
        X0 = A0*x
        H0 = 1+E+delta*X0
        L0 = A0.sq()*x*(2*x-1)/H0
        base += L0
        nodes.append((x,x*(1-x),1-x,E,X0,L0,a-1+delta*(1-c)))
    err = I(0,delta.bound())*num(F(2*200000,10**15-1))
    K0 = (delta*base/m).plusminus(err)
    R = []
    for j in range(count):
        p = (I(j*S,(j+1)*S)/count).sq()
        s = (1+(a-1)*p).sqrt()
        ds = (a-1)/(1+s)
        dA = a*ds*A0/(s+a)
        dB = 1/(s+1)
        A = s/(s+a)
        g = (1-p)/(s+a)
        dg = -(1+ds*A0)/(s+a)
        val = num(0)
        for x,xy,y,E,X0,L0,w in nodes:
            X = x*A+y*p*dB
            dX = x*dA+y*dB
            dF = (X+X0)*dX-(g+A0)*dg*xy
            se = (E.sq()+p*w).sqrt()
            dH = ds+w/(E+se)+delta*dX
            val += (dF-L0*dH)/(s+se+delta*X)
        R.append((delta*val/m).plusminus(err))
    return K0,R

def area(events):
    # Midpoint coefficients are integers in units 1/S. Integrate the
    # absolute value of f + g/y^2 on each breakpoint interval.
    f,g = events[F(0)]
    t = F(0)
    val = num(0)
    for u in sorted(events)[1:]:
        if g==0:
            z = num(abs(f)*(u-t)/S)
        elif (f*t*t+g)*(f*u*u+g) >= 0:
            z = num(abs(f*(u-t)+g*(1/t-1/u))/S)
        else:
            z = num((abs(f)*(u+t)+abs(g)*(1/t+1/u))/S)
            z -= (I(abs(f),abs(f))*I(abs(g),abs(g))).sqrt()*4
        val += z
        df,dg = events[u]
        f,g = f+df,g+dg
        t = u
    require(f==0,"constant tail")
    return val+num(abs(g)/t/S)

def continuum(B,data,static):
    # n>400 coefficient bounds, n^2/(1+(n*w0/w)^2) increases to (w/w0)^2.
    def scaled(ci,wi):
        z = (num(wi)/XI).sq()
        return num(ci)*z*I((160000/(160000+z)).l,S)
    dd = scaled(3450,'.85')+scaled('4.128','84.1')-scaled('4.064','89.6')
    certify(dd,-200,0,"tail contrast")
    certify(scaled('.829','.867')+scaled('1.098','203.4'),0,7500,"silica tail")
    certify(scaled(145,'.85')+scaled('4.064','89.6'),0,6400,"plate tail")
    # |D| <= (1/2)(2500/n^2)^2. |K0|+sup|R| <= 0.6 |delta|.
    const = num(2500**2*100)*6/10
    integral_err = const/(4*400**4)
    limit_err = const/(5*400**5)
    events = {F(0):[0,0]}
    lim = num(0)
    def event(z,df,dg):
        pair = events.setdefault(z,[0,0])
        pair[0] += df
        pair[1] += dg
    def split(v):
        mid = (v.l+v.h)//2
        return mid,I(0,v.h-mid)
    for n in range(1,401):
        if n<len(data):
            a,delta,D = data[n]
        else:
            w = XI*n
            a = eps(w,'145','4.064','.850','89.6')
            delta = eps(w,'3595','4.128','.850','84.1')-a
            e = eps(w,'.829','1.098','.867','203.4')
            D = response(e,0,False,True)-response(e,1,False,True)
        m = 128 if n<=18 else 64 if n<=48 else 32 if n<=79 else 12 if n<=150 else 6
        k,R = divided_table(a,delta,m)
        lim += D*k
        f,r = split(-D*k)
        integral_err += n*r
        event(F(0),f,0)
        event(F(n),-f,0)
        last = 0
        for j in range(m,0,-1):
            g,r = split(D*R[j-1])
            event(F(n*m,j),0,n*n*(g-last))
            integral_err += r*n/m
            last = g
    integral = area(events).plusminus(integral_err)
    scale = SCALE*64
    image = 2*scale*lim.plusminus(limit_err)/125
    # The zero mode contributes to the constant only.
    a0,d0,D0 = data[0]
    Kstatic = kernel(num(0),a0,d0,angular_nodes(a0,d0))
    image += scale*D0*Kstatic.plusminus(num("3e-17"))/125
    V = (integral*scale*STEP/(4*B)).sqrt()
    print("All heights, limiting image at 400 nm",image.show(7))
    print("  residual L1 in y",integral.show(7),"error ceiling",integral_err.show(7))
    print("  minimum RMS mV",V.show(6))
    certify(image,"16.602","16.638","limiting image")
    certify(V,"30.08","30.96","continuum RMS")
    # Moment needed if that entire image term is from a permanent axial dipole.
    moment = (2*KT*B*image/static).sqrt()*16/1000000  # in 10^-25 C m
    print("  axial dipole for this image in 1e-25 C m",moment.show(6))
    certify(moment,".71",".73","moment")


def controls(B):
    # Dimensionless: torque 10^-26 N m, field 6250 V/m, dipole 1.6e-30 C m.
    # Polarizability unit 2.56e-34 F m^2.
    L = response(num("2.927"),0,True)
    alpha = 8*PI*E0*72**3*L/256000
    G = 256000/(32*PI*E0*320**3)
    beta = alpha*G
    certify(beta,0,".0013","electrostatic feedback")
    a = (1+beta).sq()/B
    b = (1+beta)/(1-beta)
    eta = num(".12")
    delta = num(2).sqrt()*eta/10
    dw = b*delta
    err = eta+3*delta+a*delta.sq()/4+G*(2000+dw)*dw
    certify(err,0,".172","corrected torque error")
    print("Max alpha, G upper estimate, beta upper estimate",alpha.show(6),G.show(10),beta.show(8))
    print("Inverse norm ceilings for M and L",a.show(8),b.show(8))
    print("Conditional recovery error ceiling",err.show(8),"in 1e-26 N m")

# Small exact-arithmetic test of the bias and polarity reconstruction.
# Vectors are column tuples. All matrix entries are fractions.
def add(x,y):
    return tuple(a+b for a,b in zip(x,y))
def mul(c,x):
    return tuple(c*t for t in x)
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def mv(A,x):
    return tuple(dot(r,x) for r in A)
def tr(A):
    return tuple(zip(*A))
def mm(A,B):
    return tuple(mv(tr(B),r) for r in A)
def sub(A,B):
    return tuple(add(r,mul(-1,t)) for r,t in zip(A,B))
def inv(A):
    (a,b),(c,d)=A
    det = a*d-b*c
    require(det != 0,"singular matrix")
    return ((d/det,-b/det),(-c/det,a/det))

def synthetic(omit_image=False):
    J = ((F(0),F(-1)),(F(1),F(0)))
    R = ((F(3,5),-F(4,5)),(F(4,5),F(3,5)))
    G = ((F(1,3),F(0)),(F(0),F(1,5)))
    Q = mm(mm(R,((F(2),F(0)),(F(0),F(4)))),tr(R))
    H = inv(sub(Q,G))
    Qdot = sub(mm(J,Q),mm(Q,J))
    M = tuple(mul(F(-1,2),r) for r in mm(mm(H,Qdot),H))
    L = mm(H,sub(mm(Q,J),mm(J,G)))
    p = mv(R,(F(3),F(-2)))
    E = (F(11,3),F(-5))
    c = F(-17,5)
    b = F(7)
    def raw(field,sign,power):
        # Stationary energy derivative holding total dipole fixed.
        ps = mul(sign,p)
        d = mv(H,add(field,mv(Q,ps)))
        u = add(d,mul(-1,ps))
        optical = power*(F(59,3)+sign*F(13,7)+field[0]**2)
        return c+optical+dot(mv(J,ps),mv(Q,u))-dot(u,mv(Qdot,u))/2
    def read(bias):
        field = add(E,bias)
        v1,v2 = [2*raw(field,s,1)-raw(field,s,2) for s in (1,-1)]
        return ((v1+v2)/2,(v1-v2)/2)
    zero = read((0,0))[0]
    diffs = [mul(1/(2*b), add(read(x),mul(-1,read(mul(-1,x)))))
             for x in ((b,0),(0,b))]
    s,t = tr(diffs)
    e = mul(F(1,2),mv(inv(M),s))
    w = mv(inv(L),t)
    require(e==E and w==mv(H,mv(Q,p)), "moment or field recovery")
    result = zero-dot(e,mv(M,e))
    if not omit_image:
        result -= dot(w,mv(G,mv(J,w)))
    require(result==c,"wrong torque after subtraction")
    print("Exact synthetic recovery (20 readings):",result)

def must_fail(name,func,expected):
    try:
        func()
    except ValueError as ex:
        require(str(ex)==expected, "wrong rejection")
        print("Negative control rejected:",name,"--",ex)
    else:
        raise ValueError("accepted negative control: "+name)

def main():
    C,D0,data,static = prediction()
    B = patches(C,D0)
    continuum(B,data,static)
    controls(B)
    synthetic()
    must_fail("omit permanent image",lambda: synthetic(True),"wrong torque after subtraction")
    must_fail("claim 9 mV sufficient at 400 nm",
              lambda: certify((C[1]/(B*4*negexp(num(2))/25)).sqrt(),0,9,"RMS"),
              "RMS outside target")
    print("PASS: model enclosures and algebra only. No measurement supplied.")

if __name__ == "__main__":
    main()
