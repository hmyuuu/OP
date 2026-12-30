#!/usr/bin/env python3
"""PC-13497. Exact integer and rational certificates. No files, network or threads."""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt

U = 10**9
R_UP = F(8315,1000)


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def times(a, b):
    """Product of closed intervals in units of 1/U, rounded out."""
    l, r = a
    v, w = b
    e, f, g, h = l*v, l*w, r*v, r*w
    return min(e,f,g,h)//U, (max(e,f,g,h)+U-1)//U


def square(a):
    l, r = a
    return max(l,-r,0)**2//U, (max(-l,r)**2+U-1)//U


@lru_cache(None)
def cospi(i, n):
    """cos(pi*i/n), dyadic denominator, 0 <= i <= n."""
    if i == 0:
        return U, U
    if 2*i == n:
        return 0, 0
    if 2*i > n:
        l, r = cospi(n-i, n)
        return -r, -l
    l, r = cospi(i, n//2)
    return isqrt(U*(U+l)//2), min(U, 1+isqrt(U*(U+r)//2))


@lru_cache(None)
def angle(i, n):
    """cos and sin on [i*pi/n,(i+1)*pi/n]."""
    a = cospi(i+1, n)[0], cospi(i, n)[1]
    j = min(i, n-1-i)
    b = cospi(n//2-j, n)[0], cospi(n//2-j-1, n)[1]
    return a, b


def pitch(lo, hi):
    c = lo, hi
    c2 = square(c)
    gam = isqrt(U*(U-c2[1])), 1+isqrt(U*(U-c2[0]))
    coeff = U-2*hi, U-2*lo
    dr = ((U-lo)*(2*U+lo)+U-1)//U
    ds = 3*(U-lo)
    return c, c2, gam, coeff, dr*dr, ds*ds


@lru_cache(32768)
def row(i, n, params):
    """Each entry encloses (z, z^2-c^2, z-c), z = cos(X), cos(X +/- phi)."""
    c, c2, gam, _, _, _ = params
    x, u = angle(i, 2*n)
    xl, xr = x
    cl, cr = c
    x2 = square(x)
    out = [(x, (x2[0]-c2[1], x2[1]-c2[0]), (xl-cr,xr-cl))]
    l, r = times(c,x)
    d, e = times(c,(xl-U,xr-U))
    a, b = times(gam,u)
    p, q = times((U-2*c2[1],U-2*c2[0]),square(u))
    v, w = times((a,b),(2*l,2*r))
    out.append(((l-b,r-a),(p-w,q-v),(d-b,e-a)))
    out.append(((l+a,r+b),(p+v,q+w),(d+a,e+b)))
    return out


@lru_cache(32768)
def column(j, n):
    y, sy = angle(j,n)
    return y, (y[0]-U,y[1]-U), square(sy)


def envelopes(data, col, params):
    """Lower bounds for normalized endpoint exchange costs R, S."""
    z, (p,q), (d,e) = data
    y, ym, (vl,vr) = col
    (cl,cr), _, _, coeff, dr2, ds2 = params
    a,b = times(z,y)
    l,r = times(z,ym)
    # Intersect zy-c with z(y-1)+(z-c).
    l,r = max(l+d,a-cr), min(r+e,b-cl)
    rr = max(0,p+l,-q-r)**2*U//dr2
    f,g = times(coeff,(l,r))
    real = max(0,2*p+f-vr,-2*q-g+vl)
    m,h = times(coeff,z)
    imag = max(0,y[0]+m,-y[1]-h)
    ss = (real**2*U + vl*imag**2)//ds2
    return rr,ss


def pair(g, p, q, gap):
    a = (p+q)//2
    prod = (160**2*g+gap*U)*255*a//256
    base = isqrt(prod)
    small = min(p,q)
    soft = min(isqrt(prod+r*r*a*a)-r*a + (r-2)*small for r in (2,4,6,8,10))
    return soft,base


def energies(i,j,n,params):
    """Lower energies in kelvin times U for the softer and harder partners."""
    u,v,w = row(i,n,params)
    col = column(j,2*n)
    a,b = envelopes(u,col,params)
    p,q = envelopes(v,col,params)
    r,s = envelopes(w,col,params)
    l,h = pair(a,p,r,150)
    v,w = pair(b,q,s,218)
    return min(l,v),min(h,w)


@lru_cache(None)
def kernel(i):
    """Upper bound times U for f(x) at x >= i/64."""
    # f(x) = 1 / sum_{m>=0} 2 x^(2m)/(2m+2)!
    term = total = U
    for m in range(1,28):
        term = term*i*i//(64**2*(2*m+1)*(2*m+2))
        total += term
    return (U*U+total-1)//total


def loss_table():
    """For each bin i, upper-bound x^3 f(x) times U for all x >= i/64."""
    n = 40*64
    tab = [0]*(n+1)
    tab[n] = 40**3*kernel(n)  # decreasing beyond x = 40
    for i in range(n-1,-1,-1):
        value = ((i+1)**3*kernel(i)+64**3-1)//64**3
        tab[i] = max(tab[i+1],value)
    return tab


def integrate(lo,hi,depth,temps):
    params = pitch(lo,hi)
    total = [0]*len(temps)
    loss = loss_table()
    loss_sum = zero_sum = covered = 0
    stack = [(0,0,0),(0,0,1)]
    boxes = 0
    while stack:
        d,i,j = stack.pop()
        n = 1<<d
        soft,hard = energies(i,j,n,params)
        boxes += 1
        if d < depth and soft*1000 < temps[-1]*U*(8+2*(depth-d)):
            stack.extend((d+1,2*i+di,2*j+dj) for di in (0,1) for dj in (0,1))
            continue
        area = 1<<(2*(depth-d))
        covered += area
        ih = hard*64000//(350*U)
        loss_sum += area*loss[min(ih,40*64)]
        zero_sum += area*kernel(ih)
        for k,t in enumerate(temps):
            total[k] += area*(kernel(soft*64000//(t*U))+kernel(hard*64000//(t*U)))
    require(covered == 2*4**depth, "area")
    scale = R_UP/(covered*U)
    return (boxes, [scale*v*F(1000,t)**2/2 for v,t in zip(total,temps)],
            scale*zero_sum*F(1000,350)**2, scale*loss_sum*F(100,150**2))


# Algebra and additional certificates. All decimals passed as strings are exact.
LO, HI = 540000000, 552000000
C_MIN, C_MAX = F(LO,U), F(HI,U)
PI_L, PI_H = F("3.14159"), F("3.14160")
Z_L, Z_H = F("1.20205"), F("1.20206")
S3_L, S3_H = F("1.73205"), F("1.73206")
R_GAS = F("1.380649") * F("6.02214076")
TARGET = F(".026")


def constants():
    def atan_bounds(n):
        v = sum(F((-1)**k, (2*k+1)*n**(2*k+1)) for k in range(8))
        return v, v+F(1,17*n**17)
    a,b = atan_bounds(5)
    d,e = atan_bounds(239)
    require(PI_L < 16*a-4*e < 16*b-4*d < PI_H, "pi")
    z = sum(F(1,j**3) for j in range(1,101))
    require(Z_L < z+F(1,2*101**2) < z+F(1,20000) < Z_H, "zeta")
    require(S3_L**2 < 3 < S3_H**2 and 8 < R_GAS < R_UP, "constants")


def algebra(mutation=""):
    # Degree <= 4 separately in x, y and c. Five distinct nodes per axis.
    grid = [F(i,4) for i in range(-2,3)]
    for x in grid:
        for y in grid:
            s = 2*x*x-1+2*x*y
            p = 2*y*y-1+2*(4*x**3-3*x)*y
            t = 8*x**4-8*x*x+1+2*(2*x*x-1)*(2*y*y-1)
            sign = 1 if mutation=="shell sign" else -1
            require(t == 2*s**2-2*s+sign*2*p-3, "third shell")
            for c in grid:
                w = c+F(1,2)
                dq = s-(2*c*c+2*c-1)
                dp = p-(1+8*c**3-6*c)
                slope = (2 if mutation=="pitch derivative" else 3)*(2*c-1)
                real = 2*(x*x-c*c)+(1-2*c)*(x*y-c)+y*y-1
                imag2 = (1-y*y)*((1-2*c)*x+y)**2
                if mutation=="omit imaginary square":
                    imag2 = 0
                require(real**2+imag2 == dq**2-w*(dp-slope*dq), "square identity")
    # The cone Hessian determinant equals E_+ E_- after cancellation
    # of the longitudinal coordinate denominator.
    for a in grid:
        for b in grid:
            for d in grid:
                for m in grid:
                    ra = (1-m*m)*a
                    rb = b+m*m*a/(1-m*m)
                    shift = 0 if mutation=="no Doppler term" else (m*d)**2
                    det = ra*rb-shift
                    require(det == (1-m*m)*a*b+m*m*(a+d)*(a-d), "cone determinant")


def gap_bounds(offset=218):
    c = C_MAX
    r2 = c**2*(2*c+1)**4/(2+c)**2
    s2 = (2*c+1)**2*(4*c**2-1)**2/9
    require((1+r2)/2 < F(".96") and (1+s2)/2 < F(".52"), "gap endpoints")
    require(144/F(".96")==150 and 144*F(".44")/F(".96")**2 >= offset-150,
            "gap tangent")


def square_root_bounds(x):
    v = isqrt(x.numerator*U**2//x.denominator)
    return F(v,U),F(v+1,U)


def stiffness(c):
    rx = (1+2*c)**2*(1+c)/(4*(1-c)*(2+c)**2)
    sx = (1+2*c)**2*(1+c)/(36*(1-c))
    sy = (1+2*c)**2/12
    return rx,sx,sy


PREF_LO = R_GAS*3*Z_L*S3_L/(2*PI_H)
PREF_HI = R_GAS*3*Z_H*S3_H/(2*PI_L)


def tuning():
    rx,sx,sy = stiffness(C_MIN)
    require(rx>F(".561") and sx>F(".40") and sy>F(".36"), "curvatures")
    bound = (PREF_HI/(TARGET*160**2*F(255,256)))**2
    require(bound/(sx*sy)<F(".0011"), "coarse mixing")
    require((1-F(".0011"))*rx>F(".56"), "refined curvature")
    lam = F(".00078")
    require(bound/(F(".56")*sy)<lam, "refined mixing")
    ratio = (2*C_MAX+1)*lam/(lam+9*(1-lam)/(4*(2+C_MAX)**2))
    require(ratio < F(".005"), "exchange tuning")


def reference(branches=1):
    # Independent zero-field J1/J3=-1/5 example. Monotone endpoint arithmetic.
    d, j = F(".8"), F("22.8")
    a,b = F(".5458039891"),F(".5458039892")
    eq = lambda c: 32*c**3-8*c-(2+4*c)/5
    require(C_MIN<a<b<C_MAX and eq(a)<0<eq(b), "pitch bracket")
    def span(c):
        z = 2*c**2-1
        return 2*j*(3*F(4,5)+(z+2*c)/5-(2*z*z-1+2*z))
    # Bound each increasing piece at endpoints, even though span is stationary.
    def cross(c,t):
        return span(c)+2*j*((2*t*t-1+2*t)-(2*c*c-1+2*c))/5
    hl,hh = cross(b,a),cross(a,b)
    require(F("183.27")<hl<hh<F("183.28"), "exchange span")
    ll = 36*j*(1-b)**2/((b+F(1,2))*hh)
    lh = 36*j*(1-a)**2/((a+F(1,2))*hl)
    require(F(".8834")<ll<lh<F(".8835"), "mixing weight")
    def r(c):
        return c*c*(2*c+1)**4/(2+c)**2
    def s(c):
        return (2*c+1)**2*(4*c*c-1)**2/9
    gap_lo = d*hl*(1+(1-lh)*r(a)+ll*s(a))
    gap_hi = d*hh*(1+(1-ll)*r(b)+lh*s(b))
    require(F("12.80")**2<gap_lo<gap_hi<F("12.81")**2, "reference gap")
    ra,sa,ya = stiffness(a)
    rb,sb,yb = stiffness(b)
    xl,xh = (1-lh)*ra+ll*sa, (1-ll)*rb+lh*sb
    yl,yh = ll*ya,lh*yb
    al = branches*PREF_LO/(hh*(hh+2*d)*square_root_bounds(xh*yh)[1])
    ah = branches*PREF_HI/(hl*(hl+2*d)*square_root_bounds(xl*yl)[0])
    require(F(".0006537")<al<ah<F(".0006539"), "reference coefficient")
    require((1-(10/(hl+2*d))**2)**(-1)<F("1.003"), "reference field ratio")


def hs_and_mixture(divisor=6):
    # Stiffness ratio kappa <= 4. A sharp example has eigenvalues 1,4,4.
    require((4+4)*F(1,2)*(1+2*F(1,4))<=divisor, "circular trial denominator")
    gain = (26*PI_L**2/(36*Z_H)-1)/divisor
    require(gain>F(".82"), "HS enhancement")
    margin = F(".82")*(TARGET-F(".0135"))-F(".00060")-TARGET/20
    require(margin/F("1.82")>F(".175")*TARGET, "residual")
    require(margin/F(".82")>F(".39")*TARGET, "invariant residual")


def check_kernel(step=0):
    # Independent rational lower bounds using exp upper bounds at positive x.
    for i in (1,32,64,127,256,512):
        x = F(i,64)
        term = total = F(1)
        for j in range(1,60):
            term = term*x/j
            total += term
        upper = total + term*x/60/(1-x/61)
        require(1>=F(kernel(i+step),U)>=x*x*upper/(upper-1)**2, "kernel enclosure")


def check_boxes():
    """Exact rational circles, independent exchange and energy evaluations."""
    n = 2048
    params = pitch(LO, HI)
    c, gamma = F(407,745), F(624,745)
    require(C_MIN < c < C_MAX and c*c+gamma*gamma == 1, "rational pitch")
    w = c+F(1,2)
    def locate(cosine):
        lo, hi = 0, 2*n
        while hi-lo > 1:
            mid = (lo+hi)//2
            left,right = cospi(mid,2*n)
            if cosine*U > right:
                hi = mid
            else:
                require(cosine*U < left, "ambiguous test point")
                lo = mid
        return lo
    for t in (F(1,400), F(1,9), F(2,5), F(13,24), F(9,10)):
        x,u = (1-t*t)/(1+t*t), 2*t/(1+t*t)
        i = locate(x)
        for v in (F(1,400), F(1,12), F(1,3), F(2,3), F(3,2), F(7)):
            y = (1-v*v)/(1+v*v)
            j = locate(y)
            exact = []
            for z,box in zip((x,c*x-gamma*u,c*x+gamma*u), row(i,n,params)):
                for value,(left,right) in zip((z,z*z-c*c,z-c),box):
                    require(left<=value*U<=right, "shifted enclosure")
                ds = 2*(z*z+z*y-c*c-c)
                dp = 2*y*y-1+2*(4*z**3-3*z)*y-(1+8*c**3-6*c)
                r = ds**2/(4*(1-c)**2*(2+c)**2)
                s = (ds**2-w*(dp-3*(2*c-1)*ds))/(9*(1-c)**2)
                er,es = envelopes(box,column(j,2*n),params)
                require(0<=er<=U*r and 0<=es<=U*s, "exchange enclosure")
                exact.append((r,s))
            soft,hard = energies(i,j,n,params)
            for weight in (0,F(1,3),1):
                g,p,q = [r*(1-weight)+s*weight for r,s in exact]
                a = (p+q)/2
                span,field = 180, F(49,5)
                m = field/(span+2)
                center2 = (1-m*m)*span*a*(span*g+2)+(m*span*a)**2
                shift = m*span*abs(p-q)/2
                require(0<=soft<=hard and (F(soft,U)+shift)**2<=center2
                        and F(hard,U)**2<=center2, "energy enclosure")


def negative_controls():
    cases = [
        ("reverse second-shell sign", lambda: algebra("shell sign"), "third shell"),
        ("change pitch derivative", lambda: algebra("pitch derivative"), "square identity"),
        ("drop imaginary square", lambda: algebra("omit imaginary square"), "square identity"),
        ("erase Doppler shift", lambda: algebra("no Doppler term"), "cone determinant"),
        ("raise gap tangent endpoint", lambda: gap_bounds(219), "gap tangent"),
        ("count two spiral branches", lambda: reference(2), "reference coefficient"),
        ("replace kappa+2 by kappa+1", lambda: hs_and_mixture(5), "circular trial denominator"),
        ("round kernel argument upward", lambda: check_kernel(1), "kernel enclosure"),
    ]
    for label,run,expected in cases:
        try:
            run()
        except ArithmeticError as err:
            require(str(err)==expected, "unexpected failure in "+label)
            print("REJECT", label, "|", expected)
        else:
            raise ArithmeticError("mutation survived: "+label)


def up(x):
    n = -((-x.numerator*10**9)//x.denominator)
    return "%d.%09d" % divmod(n,10**9)


def main():
    constants()
    algebra()
    gap_bounds()
    tuning()
    reference()
    check_kernel()
    check_boxes()
    print("PC-13497 | Partial Result | integer and rational bounds")
    print("PASS shell, square, cone, gap, stiffness, tuning, kernel and enclosure checks")
    print("Reference H in (183.27,183.28) K, gap in (12.80,12.81) K")
    print("Reference alpha(0) in (0.0006537,0.0006539), alpha(h)/alpha(0) < 1.003")
    print("Finite alpha >= 0.026 requires 0 < lambda < 0.00078 and 0 < 2-J2/J3 < 0.005")
    temps = list(range(350,501,10))
    boxes, caps, zero, loss = integrate(LO,HI,11,temps)
    require(zero<F(".0135") and loss<F(".00060"), "zero-field or loss bound")
    print("PASS pitch [0.540,0.552], depth 11,",boxes,"boxes visited")
    print("Molar C/T^2 in J mol^-1 K^-3 | rounded upward")
    print("350 mK | zero field <=",up(zero),"| maximum decrease <=",up(loss))
    for k in range(1,len(temps)):
        t = temps[k]
        cap = caps[k]*F(t,temps[k-1])**2
        require(cap<F(".0145"), "uniform thermal bound")
        print("%d-%d mK | |h| <= 10 K | <= %s" % (temps[k-1],t,up(cap)))
    hs_and_mixture()
    print("PASS HS gain > 0.82 and conditional residual fractions > 0.175 and > 0.39")
    negative_controls()
    print("PASS all certificates and 8 negative controls")


if __name__ == "__main__":
    main()
