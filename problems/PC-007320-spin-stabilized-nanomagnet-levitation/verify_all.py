#!/usr/bin/env python3
"""PC-7320. Python 3.9+, standard library. No data files, integration or sampling."""
import sys
from fractions import Fraction as F
from math import isqrt

if not __debug__:
    raise SystemExit("Run without -O or -OO.")


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def interval(a):
    return a if isinstance(a, I) else I(a)


class I:
    """Closed rational intervals. Only sqrt rounds and always outwards."""
    def __init__(self, a, b=None):
        self.l, self.h = F(a), F(a if b is None else b)
        check(self.l <= self.h, "reversed interval")

    def __neg__(self):
        return I(-self.h, -self.l)

    def __add__(self, other):
        v = interval(other)
        return I(self.l+v.l, self.h+v.h)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-interval(other))

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        v = interval(other)
        a, b, c, d = self.l*v.l, self.l*v.h, self.h*v.l, self.h*v.h
        return I(min(a, b, c, d), max(a, b, c, d))

    __rmul__ = __mul__

    def inv(self):
        check(self.l*self.h > 0, "division by interval containing zero")
        return I(1/self.h, 1/self.l)

    def __truediv__(self, other):
        return self * interval(other).inv()

    def __rtruediv__(self, other):
        return other * self.inv()

    def __pow__(self, n):
        check(n >= 0 and isinstance(n, int), "nonnegative integral powers")
        if not n:
            return I(1)
        a, b = self.l**n, self.h**n
        return I(0 if n % 2 == 0 and self.l <= 0 <= self.h else min(a, b), max(a, b))

    def sqrt(self):
        check(self.l >= 0, "sqrt")
        scale = 10**30

        def down(x):
            return isqrt(x.numerator * scale**2 // x.denominator)
        return I(F(down(self.l), scale), F(down(self.h)+1, scale))

    def absmax(self):
        return max(abs(self.l), abs(self.h))

    def show(self, digits=6):
        scale = 10**digits

        def fmt(n):
            return ("-" if n < 0 else "") + str(abs(n)//scale) + "." + str(abs(n)%scale).zfill(digits)
        return "[" + fmt(self.l*scale//1) + ", " + fmt(-(-self.h*scale//1)) + "]"


W, gamma, G, C, g = 10**7, 176*10**9, 10000, 10**6, F("9.81")
Ms, rho, K = 1400000, 8900, 450000
beta = F(W, gamma)
a = F(Ms, rho)
A = F(2*K, Ms)/beta
U0 = a*G**2/(beta*W**2)
k = g/(2*a*G)
c = a*C/(2*W**2)
U, V = U0*(1+k*k), 2*k*U0
sag = (g/a)**2/(2*C)
eta = F(".01")


def inertia(radius_nm):
    return 5*a*10**18/(2*gamma*W*radius_nm**2)


def disp(x, j):
    """psi and first two derivatives below the pole."""
    x = interval(x)
    y = x*x+c
    p = j-x*x/A
    check(interval(p).l > 0, "pole")
    w = V**2/(x*x*y*y)
    b = (1+w).sqrt()
    h = 1-2*V**2/y**3
    val = x*b + U/y - x*x/p
    first = h/b - 2*U*x/y**2 - 2*x*j/p**2
    second = (12*V**2*x/y**4/b + h*w*(1/x+2*x/y)/b**3
              + 2*U*(3*x*x-c)/y**3 - 2*j*(j+3*x*x/A)/p**3)
    return val, first, second


def fold(radius, center, sign):
    j = inertia(F(radius))
    h = F(1, 10**9)
    x = I(F(center)-h, F(center)+h)
    check((sign*disp(x.l, j)[1]).h < 0 < (sign*disp(x.h, j)[1]).l, "stationary bracket")
    return (beta*disp(x, j)[0]-sag)*10**6


def conservative():
    check(0 < c < F("1e-6") and F("1.7e-5") < V < F("1.8e-5")
          and F("2.7") < U < 3 and (U-V)/c > A, "shape hypotheses")
    lo, hi = F("5.46178338"), F("5.46178339")
    jc = I(inertia(hi), inertia(lo))
    x = I("2.8080603", "2.8080605")
    check(disp(x.l, jc)[2].l > 0 > disp(x.h, jc)[2].h, "maximum bracket")
    y = F("2.80806042")
    check(disp(y, jc.h)[1].l > 0, "critical radius lower witness")
    _, val, slope = disp(y, jc.l)
    check((val+slope*(x-y)).h < 0, "critical radius upper tangent")
    print("Conservative cusp: R/nm in", I(lo, hi).show(8), "bias/uT in",
          ((beta*disp(x, jc)[0]-sag)*10**6).show(5))
    # Compare the approximate intersection of Eqs. 22-23 (zero gravity).
    b1 = I("150.77829", "150.77830")/10**6
    check(b1.l**3 < 27*a*G**2/(4*gamma**2) < b1.h**3, "approximate lower edge")
    approx = (5*a/(8*gamma**2*b1)).sqrt()*10**9
    print("Approximate intersection R/nm", approx.show(5),
          "cusp increase (%)", ((I(lo, hi)/approx-1)*100).show(4))
    print("R/nm, lower and upper conservative edges in uT")
    for R, left, right in [
        ("2", "1.809065270", "27.854614538"),
        ("2.5", "1.834141766", "17.829862024"),
        ("3", "1.867968170", "12.363624009"),
        ("3.5", "1.913610320", "9.044668695"),
        ("4", "1.976704206", "6.858651863"),
        ("4.5", "2.069294316", "5.310742431"),
        ("5", "2.226365947", "4.111432820"),
        ("5.4", "2.546994185", "3.155230214"),
        ("5.45", "2.685307346", "2.947013670")]:
        lm, rm = fold(R, left, 1), fold(R, right, -1)
        check(0 < lm.l < lm.h < rm.l < rm.h < 10**6*(A*beta-sag), "fold separation")
        print(R, lm.show(4), rm.show(4))


def box(B, j, freq, anis=A, damping=eta, u=U, v=V, curv=c, max_rate=10,
        cap=F("1e-5")):
    """Bounds on W*Re(s) = offset + rot*Gamma_r + cm*Gamma_t.
    Rates and W in inverse seconds. Inputs may themselves be intervals."""
    z = I(0, cap)
    drag = I(0, F(max_rate, W))

    def evaluate(x, side):
        x = interval(x)
        # s = z - i*x. q2, t2, d2 and td2 are squared moduli.
        qr = z*(z+drag)-x*x-curv
        q2 = qr**2 + x*x*(2*z+drag)**2
        tr = (z*(z+drag)-x*x)/j
        ti = -x*(2*z+drag)/j
        t2 = tr**2+ti**2
        dr, di = anis+damping*z, -damping*x
        d2 = dr**2+di**2
        td2 = (dr+tr)**2+(di+ti)**2
        correction = (t2/td2.sqrt()).h
        base = B-x-tr+I(-correction, correction)+u*qr/q2
        if interval(anis).l == interval(anis).h:
            base = B-x-(tr*d2+dr*t2)/td2+u*qr/q2
        # On broad intervals, bound -Re(DT/(D+T)) below by zero.
        if side:
            fm = (base+2*x).l
        else:
            check((tr*d2+dr*t2).h < 0 and qr.h < 0, "signs in F-")
            fm = (B+x-u/(-qr)).l
        check(fm > 0, "F- nonzero")
        if side:
            err = (v*v/q2/fm).h
            check((side*base).l > err, "real side sign")
            return
        vmax = (v/q2.sqrt()/fm).h
        weight = I(1, 1+vmax*vmax)
        h = u*weight + 2*v*I(-vmax, vmax)
        # Stable interval evaluation of x / |Q|^2.
        xq = 1/(x**3*((1+(curv-z*(z+drag))/(x*x))**2+((2*z+drag)/x)**2))
        ratio = d2/td2
        if interval(anis).l != interval(anis).h:
            mag = (t2/td2).sqrt().h
            ratio = I(1-mag, 1+mag)**2
        rot, cm = x*weight*ratio/j, xq*h
        offset = W*x*weight*damping*t2/td2
        slope = I(1-vmax*vmax, 1)-2*(rot+cm)
        check(slope.l > 0 and min(offset.l, rot.l, cm.l) > 0, "positive growth coefficients")
        check((offset+max_rate*(rot+cm)).h < W*cap*slope.l, "imaginary side sign")
        return offset/slope, rot/slope, cm/slope

    evaluate(freq.l, 1)
    evaluate(freq.h, -1)
    return evaluate(freq, 0)


def bias(b):
    return (b/F(10**6)+sag)/beta


def rates():
    print("Damped R/nm, b/uT, vacuum rate /s, rotational and translational coefficients")
    for R, b, y in [
        ("2.5", 150, "2.20945990"), ("2.5", 200, "3.70109006"),
        ("2.5", 250, "4.98317303"), ("2.5", 300, "6.33294138"),
        ("2.5", 400, "9.57468546"), ("2.5", 500, "15.59905996"),
        ("3", 250, "5.55188225"), ("3.5", 250, "7.14657932"),
        ("5", 130, "2.89899336")]:
        eps = F("1e-7")
        out = box(bias(b), inertia(F(R)), I(F(y)-eps, F(y)+eps))
        print(R, b, *(i.show(8) for i in out))
        if R == "2.5" and b == 250:
            z, r, t = out
            cross = z/(r+t)
            print("Equal-drag crossover /s", cross.show(8))
            pi = I("3.14159", "3.14160")
            gas = 3/(2*pi*rho*F("2.5e-9"))*(2*pi*F(".004")/(F("8.314")*4)).sqrt()
            print("He scale /(s Pa)", gas.show(3), "crossover in units of 1e-7 mbar",
                  (cross/gas*10**5).show(4))
    print("Whole parameter box, rate coefficients")
    full = box(bias(I(200, 300)), inertia(I("2.25", "2.75")), I("3.3", "7.25"),
               2*I(100000, 800000)/(Ms*beta), I(".005", ".03"), cap=F(".0001"))
    print(*(i.show(10) for i in full))
    print("Kustura Fig. 3 geometry, g=0, gas=0, rate /s")
    a3 = F(2200000, 10000)
    j3 = 5*a3/(gamma*W*(F("2e-9")**2+F("1e-9")**2))
    print(box(F("0.0005")/beta, j3, I("9.47547", "9.47548"), F(200000, 2200000)/beta,
              u=a3*G**2/(beta*W**2), v=0, curv=a3*C/(2*W**2), max_rate=0)[0].show(6))


# Finite-time certificate. Operators are 2 by 10 matrices of real rationals.
L = [[F(i, 10**18) for i in row] for row in [
    [200663665355869056, 54258889, 10888491, -40267994837692560,
     999938539981666688, -613632130130, 999999930235616128, 1,
     -139386478261423136, 613902512456],
    [-54259236, 200662385951311040, 40268251582651984, 10888422,
     613632215827, 999938679501868800, 1, 1000000069764383872,
     -613902598112, -139386458813000928]]]
x0 = F("4.983173032581261")
j0, B0 = inertia(F("2.5")), bias(250)
ka = F(20)
eye = [[F(i == j) for j in range(10)] for i in range(10)]
q, p, u, ell, w = [eye[i:i+2] for i in range(0, 10, 2)]


def mul(a, m):
    return [[a*i for i in row] for row in m]


def add(*mats):
    return [[sum(t) for t in zip(*rows)] for rows in zip(*mats)]


def J(m):
    return [[-i for i in m[1]], m[0]]


def N(m):
    return [mul(1+k, m)[0], mul(1-k, m)[1]]


def dot(m, n):
    return [[sum(x*y for x, y in zip(r, s)) for s in zip(*n)] for r in zip(*m)]


def prod(m, n):
    check(len(m[0]) == len(n), "product dimensions")
    return dot(list(zip(*m)), n)


def gram(m):
    return dot(m, m)


def pd(mat):
    mat = [list(r) for r in mat]
    while mat:
        if mat[0][0] <= 0:
            return False
        mat = [[a-b[0]*c/mat[0][0] for a, c in zip(b[1:], mat[0][1:])]
               for b in mat[1:]]
    return True


def quadratic():
    diff = add(u, mul(-1, w))
    return add(mul(1/U0, gram(p)), mul(-c/U0, gram(q)),
               mul(-1, dot(N(q), u)), mul(-1, dot(u, N(q))),
               mul(-B0, gram(u)), mul(j0, gram(ell)), mul(A, gram(diff)),
               mul(ka, gram(L)))


def linear_matrix(t, r):
    force = mul(-1, J(add(N(q), mul(B0, u))))
    wp = mul(j0, J(ell))
    h = add(force, mul(A, J(add(u, mul(-1, w)))), mul(-eta, J(wp)))
    up = mul(1/(1+eta**2), add(h, mul(eta, J(h))))
    return (p + add(mul(c, q), mul(U0, N(u)), mul(-t, p)) + up
            + add(force, mul(-1, up), mul(-r, ell)) + wp)


def linear_error():
    return add(prod(L, linear_matrix(F(0), F(0))), mul(x0, J(L)))


def determinant(mat):
    a = [row[:] for row in mat]
    d = F(1)
    for i in range(len(a)):
        pivot = next((b for b in range(i, len(a)) if a[b][i]), None)
        if pivot is None:
            return F(0)
        if i != pivot:
            d = -d
            a[i], a[pivot] = a[pivot], a[i]
        d *= a[i][i]
        for b in range(i+1, len(a)):
            fac = a[b][i]/a[i][i]
            for m in range(i+1, len(a)):
                a[b][m] -= fac*a[i][m]
    return d


def polynomial_identity():
    # Compare two degree-ten polynomials at eleven distinct rational points.
    for t, r in [(F(0), F(0)), (F(7, W), F(3, W))]:
        mat = linear_matrix(t, r)
        for s in range(11):
            Q, T, D = s*(s+t)-c, s*(s+r)/j0, A+eta*s
            Y = D+T
            poly = ((B0*Y-D*T)*Q+U*Y)**2+(s*Y*Q)**2-(V*Y)**2
            det = determinant(add(mul(s, eye), mul(-1, mat)))
            check(det*(1+eta**2) == j0**2*poly, "matrix versus reduced polynomial")
    print("Exact degree-ten identity verified for nominal zero and unequal gas drags.")


def block(m, i):
    return [row[2*i:2*i+2] for row in m]

qc, pc, uc, lc, wc, dc, ac, ec = map(F, ("2.10", "1.71", ".686", ".193", ".686",
                                           ".00941", ".282", "1.4e-10"))
lp, ll, lw, ld = map(F, (".0403", "1.0001", ".1394", ".0000615"))


def matrices():
    P = quadratic()
    check(pd(P), "positive quadratic form")
    for mat, bound in zip([q, p, u, ell, w, add(u, mul(-1, w)), L, linear_error()],
                          [qc, pc, uc, lc, wc, dc, ac, ec]):
        check(pd(add(mul(bound**2, P), mul(-1, gram(mat)))), "relative matrix norm")
    for m, bound in [(block(L, 1), lp), (block(L, 3), ll), (block(L, 4), lw),
                     (add(block(L, 2), mul(-1, block(L, 3))), ld)]:
        check(pd(add(mul(bound**2, [r[:2] for r in eye[:2]]), mul(-1, gram(m)))),
              "block norm")
    print("Quadratic form, all 8 relative norms and 4 block norms verified.")


def sqrtup(x):
    return interval(x).sqrt().h


def budget(limit, duration, initial, rate, axial=None):
    H, T, h0 = F(limit), F(duration), F(initial)
    Z = H
    Q, P, M, E, Nn, delta, amp = [b*H for b in [qc, pc, uc, lc, wc, dc, ac]]
    f = sqrtup(C*beta)/G
    d = g/a/interval(C*beta).sqrt().l
    check(max(M, Nn) < F(".01"), "chart")
    h, n = F(".501")*M**2, F(".501")*Nn**2
    if axial is not None:
        Z = min(H, F(axial)+T*sqrtup(2*c)*(h*(H+d)+f*M*Q/2))
    dh = (M+Nn)*delta/(2-h-n)
    dist = sqrtup(delta**2+dh**2)
    mis = dist**2/2
    field = Z**2/2+d*Z+c*Q**2/(2*U0)
    gradient = f*Z/2
    m0 = 1+k+gradient
    rem = B0*h*h+2*h*field+2*gradient*Q*M
    lower = H**2-rem-A*delta**2*dist**2/4
    upper0 = h0**2+rem+A*dh**2
    loss = (upper0+ka*amp**2)/2
    lz = (E*Nn+dist*sqrtup(eta*T*loss))/(1-n)
    gas = F(rate)/W
    # Remainders relative to the zero-gas linear equations.
    Rp = U0*gradient*M+c*h*Q+gas*P
    RF = (h*m0+gradient)*Q+field*M
    Rw = j0*(n*E+lz*Nn)
    Ra = A*(mis*delta+n*delta+dh*Nn)
    Rg = (gradient*Q + A*mis*Nn
          + (M*m0*Q+h*(B0+field)+field+2*A*mis+j0*(M*E+lz))*M)
    Ru = (RF+Ra+eta*Rg+eta**2*j0*(h*E+lz*M))/(1+eta**2)
    Ra_total = ec*H + lp*Rp + ll*(RF+gas*E) + lw*Rw + ld*Ru
    end = upper0+2*ka*amp*T*Ra_total
    return end/H**2, lower/H**2, lz


def confinement():
    matrices()
    pi = I("3.14159", "3.14160")
    print("Nonlinear H, T, axial cap at release, upper and lower at exit / H^2,"
          " |ell_z| max in units of 1e-9")
    for H, T, ax in [(".002", 3200, None), (".001", 8000, None),
                     (".000005", 1600000, None), (".000075", 1600000, ".000001")]:
        top, bottom, spin = budget(H, T, F(H)/2, ".1", ax)
        check(top < bottom, "nonlinear first-exit gap")
        print(H, T, ax, I(top).show(6), I(bottom).show(6), I(spin*10**9).show(5))
    print("Reference period counts (transverse, axial)")
    for T in (2500, 3200, 8000, 1600000):
        print(T, (T*I(U0/(F(".00025")/beta)-c).sqrt()/(2*pi)).show(3),
              (T*I(2*c).sqrt()/(2*pi)).show(3))
    check(12*(12+F(10, W))/j0 < B0 < A and 12**2 > c, "spin deletion")
    print("Without spin gyroscopic term: positive rate > 1.2e8/s.")
    chi = F(".69")
    check(B0+1/(4*j0)-U/(F(".25")+c) < 0 and 3*F(".25") > c
          and 1/j0+4*(U-V)/(4+c)**2 > chi and B0-(U+V)/4 > 5*chi
          and B0-(U+V)/25 > j0*chi**2/4, "classical rotating control")
    print("Classical top unstable up to 0.69 S, corresponding to MHz",
          (chi*j0*W/(2*pi*10**6)).show(4))
    tilt = [F(0)]*10
    tilt[4] = tilt[8] = F(".1")
    check(prod(prod([tilt], quadratic()), list(zip(tilt)))[0][0] < F(".25"),
          "nonzero common-tilt release")
    axial = I(beta/C).sqrt()
    for H, radial_nm, axial_nm in [(".002", ".024", "15.1"), (".15", "1.8", "1140")]:
        check(qc*F(H)*beta/G*10**9 < F(radial_nm)
              and (axial*F(H)*10**9).h < F(axial_nm), "physical excursions")
    print("Nonzero release and SI excursion conversions verified.")


def gas_noise():
    # Compare exponent to -10 using log(1+y)<=log(4)<1.4.
    theta = F(4)*F("1.380649e-23")/(Ms*beta*4*F("3.14159")*F("2.5e-9")**3/3)
    check(theta < F("10.61"), "four kelvin")
    theta = F("10.61")
    factor = ka*(U0*lp**2+ll**2/j0)
    for rate, T, H, b in [(".06", 2500, ".15", 2700), (".00006", 1600000, ".125", 3600)]:
        drag = F(rate)/W
        growth = 2*ka*ac*(ec+drag*(lp*pc+ll*lc))
        tr = 2*theta*drag*(6+2*factor)
        norm = 2*theta*drag*(1+factor)
        den = 1+2*norm*b*T
        check(den < 4 and growth*T < 1, "exponential bound")
        exp_bound = b*F(".03")**2 + tr*F("1.4")/(2*norm) - b*(1-growth*T)*F(H)**2/den
        print("Linear gas noise: drag <=", rate, "T", T, "H", H, "log-probability bound",
              I(exp_bound).show(5))
        check(exp_bound < -10, "noise bound")


def negative_controls():
    check(not pd(add(quadratic(), mul(-ka, gram(L)))), "energy alone must fail")
    print("Negative control PASS: energy alone fails positive definiteness.")
    try:
        box(bias(550), j0, I("4.98317293", "4.98317313"))
    except ArithmeticError as error:
        check(str(error) == "real side sign", "unexpected error")
        print("Negative control PASS: 550 uT fails the nominal slow-mode bracket.")
    else:
        raise ArithmeticError("bad bias accepted")


# Complex interval Taylor polynomials with constant coefficient first.
def pconst(x, y=0):
    return [(interval(x), interval(y))]


def psum(*terms):
    result = [(I(0), I(0))]*max(map(len, terms))
    for term in terms:
        for m, (x, y) in enumerate(term):
            r, i = result[m]
            result[m] = r+x, i+y
    return result


def pmul(*terms):
    result = pconst(1)
    for term in terms:
        new = [(I(0), I(0))]*(len(result)+len(term)-1)
        for m, (x, y) in enumerate(term):
            for n, (a1, b1) in enumerate(result):
                r, i = new[m+n]
                new[m+n] = r+x*a1-y*b1, i+x*b1+y*a1
        result = new
    return result


def fast():
    drag = pconst(I(0, F(10, W)))
    for R, b, z, x in [("2.5", 120, ".748789", "1.599368"),
                       ("2.5", 550, "5.140514", "17.834766"),
                       ("4", 250, "3.508538", "6.905301")]:
        s = pconst(z, -F(x))+pconst(1)
        Q = psum(pmul(s, psum(s, drag)), pconst(-c))
        T = pmul(s, psum(s, drag), pconst(1/inertia(F(R))))
        D = psum(pconst(A), pmul(s, pconst(eta)))
        Y = psum(T, D)

        def numerator(h):
            return psum(pmul(psum(pconst(bias(b)), pmul(s, pconst(0, -h))), Y, Q),
                        pmul(pconst(-1), T, D, Q), pmul(pconst(U), Y))

        det = psum(pmul(numerator(1), numerator(-1)), pmul(pconst(-V**2), Y, Y))
        coeff = [(r**2+i**2).sqrt() for r, i in det]
        radius = F(".0001")
        check(coeff[1].l*radius > sum(d.h*radius**n for n, d in enumerate(coeff) if n != 1),
              "Taylor disk")
        print("Rapid mode, R/nm", R, "b/uT", b, "growth /s in",
              ((I(z)+I(-radius, radius))*W).show(1))


if __name__ == "__main__":
    conservative()
    polynomial_identity()
    rates()
    fast()
    confinement()
    gas_noise()
    negative_controls()
    print("All checks passed.")
