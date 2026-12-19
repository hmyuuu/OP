#!/usr/bin/env python3
"""PC-2032. Outward integer intervals. Run with python3 verify_all.py."""
from fractions import Fraction as Q

if not __debug__:
    raise SystemExit("Refusing optimized mode (-O or -OO).")


class Failure(Exception):
    pass


def require(ok, message):
    if not ok:
        raise Failure(message)


D = 10**54


def ceildiv(a, b):
    return -((-a) // b)


class I:
    """Closed interval [lo/D, hi/D]. Only rational input is allowed."""
    def __init__(self, x, hi=None):
        if hi is not None:
            self.lo, self.hi = x, hi
        else:
            require(isinstance(x, (int, Q, str)), "non-rational input")
            v = Q(x) * D
            self.lo = v.numerator // v.denominator
            self.hi = ceildiv(v.numerator, v.denominator)
        require(self.lo <= self.hi, "empty interval")

    def __add__(self, other):
        b = iv(other)
        return I(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-iv(other))

    def __rsub__(self, other):
        return iv(other) + (-self)

    def __mul__(self, other):
        b = iv(other)
        p = [x*y for x in (self.lo, self.hi) for y in (b.lo, b.hi)]
        return I(min(p)//D, ceildiv(max(p), D))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = iv(other)
        require(b.lo*b.hi > 0, "denominator contains zero")
        return self * I(D*D//b.hi, ceildiv(D*D, b.lo))

    def __rtruediv__(self, other):
        return iv(other) / self

    def __pow__(self, n):
        require(isinstance(n, int) and n >= 0, "invalid power")
        z = I(1)
        for _ in range(n):
            z = z*self
        return z

    def __lt__(self, other):
        return self.hi < iv(other).lo

    def __gt__(self, other):
        return iv(other).hi < self.lo


def iv(x):
    return x if isinstance(x, I) else I(x)


def box(a, b):
    return I(iv(a).lo, iv(b).hi)


def inside(x, a, b, tag):
    require(iv(a) < x and x < iv(b), tag)


def show(x, places=6):
    def fixed(k):
        s = str(abs(k)).zfill(places+1)
        return ("-" if k < 0 else "") + s[:-places] + "." + s[-places:]
    f = 10**places
    return "[" + fixed(x.lo*f//D) + ", " + fixed(ceildiv(x.hi*f, D)) + "]"


def exp_point(k):
    if k < 0:
        return 1 / exp_point(-k)
    require(k <= 32*D, "exp range")
    y = I(k, k) / 64
    term = s = I(1)
    for j in range(1, 45):
        term = term*y / j
        s += term
    # Tail begins at j=45. Each subsequent ratio is <1/2.
    s += I(0, (2*term*y/45).hi)
    for _ in range(6):
        s = s*s
    return s


def exp(x):
    x = iv(x)
    return I(exp_point(x.lo).lo, exp_point(x.hi).hi)


def sc(x):
    e = exp(x)
    return (e-1/e)/2, (e+1/e)/2


def tanh(x):
    s, c = sc(x)
    return s/c


def shc_and_prime(x):
    s, c = sc(x)
    return s/x, (x*c-s)/(x*x)


def line(x, omega, T):
    """Return K, S_equal, S_opposite. Differentiate K analytically."""
    a, b = x/(2*T), omega/(2*T)
    sa, ca = sc(a)
    sb, cb = sc(b)
    p, dp = shc_and_prime(2*a+b)
    m, dm = shc_and_prime(2*a-b)
    den = 8*x*x*T*ca*ca*cb
    K = ((p+m)/2-sb/b)/den
    xKx = a*(dp+dm)/den - (2+2*a*sa/ca)*K
    C = (sa/ca)/(2*x) * (sb/cb) / (2*T*ca*ca*omega)
    return K, K-C, K-C+xKx


W = Q(37, 2)
ALPHA = Q(5, 13)
L, H = 1, 8
T0, T1 = I("1.005"), I("1.02")
ETA = box("0.1", "0.25")
MICRO = 10**6


def coeff(omega, T, alpha=ALPHA):
    ka, sa, _ = line(5, omega, T)
    kb, _, ob = line(20, omega, T)
    S = sa + W*ob
    V = W*kb - alpha*ka
    return tuple(MICRO*z for z in (ka, W*kb, S, V, S+V))


def active(omega, T, eta):
    return 1/(1 + exp(omega*eta/T))


def geometry():
    # k, k+Q cosines. Bounds on sqrt using integer squares.
    roots = []
    for n, lo in [(2, 1414213), (7, 2645751), (962, 31016124)]:
        require(lo**2 < n*10**12 < (lo+1)**2, "root bracket")
        roots.append(box(Q(lo, 10**6), Q(lo+1, 10**6)))
    r2, r7, r962 = roots
    u, v, s = (3*r7-2)/12, (r7+1)/4, (r7-1)/4
    w = r2/2-r962/24
    reps = [(u, v), (-u, -s), (w, r2/2), (-w, -r2/2)]
    for j, (x, y) in enumerate(reps):
        inside(x, -1, 1, "kx")
        inside(y, -1, 1, "ky")
        require(x < y or y < x, "generic D4 orbit")
        for a, b in reps[:j]:
            require((x < a or a < x or y < b or b < y) and
                    (x < b or b < x or y < a or a < y), "overlapping orbits")
    # d's in units of 1/24 are -10,-2 and -sqrt(962),+sqrt(962).
    require(Q(2*10*2,104) == ALPHA and Q(2*962,104) == W, "geometry")
    require(Q(8*104,24**2) == Q(13,9), "normalization")
    require(32*(1+W) < 25**2 and Q(962,8*104) < 2, "source bounds")
    print("Geometry OK: 32 distinct momenta, alpha=5/13, W=37/2.")


def free(T):
    return tanh(5/(2*T))/10 + W*tanh(20/(2*T))/40


def slope(T):
    return sum(w/(4*T*T*sc(x/(2*T))[1]**2) for x, w in ((5, 1), (20, W)))


def remainders():
    # Cauchy and radial bounds, including the spectator variant.
    g = Q(1, 10**12)
    R = 512
    z = (R*g)**2
    require(Q(114, R)*Q(100,99) < Q(23,100), "fixed T disk")
    require(exp("0.23") < I("1.26"), "Duhamel")
    require(Q(114,R)/Q("0.9899") + Q(1300,10000)/(Q("0.9899")*Q("0.99"))
            < Q("0.37"), "complex T disk")
    require(exp("0.37") < I("1.45"), "complex T log bound")
    require(exp("0.60") > 1/I("0.55"), "log bound")
    require(2*R**2*z/(1-z) < Q("1e-12"), "D perturbation")
    require(4*R**4*z/(1-z) < Q("1e-7"), "D_y perturbation")
    require(2*R**2*10000*z/(1-z) < Q("1e-8"), "T slope perturbation")
    require(2*R**6*g*g/(1-z) < Q("4e-8"), "pair remainder / g^2")
    require(100*R**4*g*g/(1-z) < Q("1e-10"), "bubble remainder / g^2")
    require(128*g+2*z/(1-z) < Q("1e-9"), "area error")
    require(1+W < 20 and (1+W)**2 > 10*32, "fourth moments")
    require(free(I(1)) > I("0.56") and free(I(1))-free(I(2)) > I("0.01"),
            "large r, large T")
    require(free(I("0.99"))-free(I(1)) > I("0.00005"), "lower endpoint")
    u = I("1.25")
    require(tanh(u)-u/sc(u)[1]**2 > I("0.49"), "radial numerator")
    require(Q(49,100)*10/(4*80**3) > Q("2e-6"), "radial convexity")
    require(1/(16*sc(5/I("1.98"))[1]**2) > I("0.001"), "free slope")
    inside(slope(box("0.999999", "1.000001")), "0.006647", "0.006649", "slope")
    print("Uniform analytic bounds OK for 0 < g <= 1e-12.")


def sign_test(low, high):
    require(low[3] < -100 and high[3] > 70, "vertex reversal")
    inside(low[4], -78, "-77.7", "low total")
    inside(high[4], 90, "90.4", "high total")


def atan_inv(q):
    # Alternating series at 1/q. Bracket by two consecutive sums.
    a = sum(Q((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(48))
    return box(a, a+Q(1,97*q**97))


def direct(x, sigma, omega, T, pi, N=192):
    """Enclose (6) and (9) directly. sigma is the product of energy signs."""
    require(N % 2 == 0 and T.lo >= D and x in (5,20), "tail assumptions")
    w = [pi*T*(2*j+1) for j in range(N)]
    b = [1/(x*x+t*t) for t in w]
    d0 = 2*omega*tanh(omega/(2*T))
    lines = [d0/(omega**2+(pi*T*(2*j))**2) for j in range(2*N)]
    # For positive i,j (frequency indices starting at 0), combine both
    # signs of frequency j. Take positive sums first, round only once.
    def positive_sums(hi):
        def side(a):
            return a.hi if hi else a.lo
        B = list(map(side, b))
        d = list(map(side, lines))
        c = [v*side(t) for v,t in zip(B,w)]
        k = m0 = m1 = m2 = 0
        for i, bi in enumerate(B):
            u = v = r = 0
            for j, bj in enumerate(B):
                dn, dp = d[abs(i-j)], d[i+j+1]
                u += bj*(dn+dp)
                v += c[j]*dn
                r += c[j]*dp
            k += bi*u
            m0 += bi*bi*u
            m1 += bi*c[i]*v
            m2 += bi*c[i]*r
        return k, m0, m1, m2
    lo, hi = positive_sums(False), positive_sums(True)
    k, m0, m1, m2 = [I(a//D**j, ceildiv(b1,D**j))
                      for a,b1,j in zip(lo,hi,(2,3,5,5))]
    K = 2*T*T*k
    S = 4*T*T*(sigma*x*x*m0-m1+m2)
    A = 6*N
    f = Q(1,2*x)
    uk = Q(4,A**2)*Q(2,3*A) + Q(8*omega,A**2)*f*f
    us = (Q(4,A)*Q(4,6*A*A) +
          16*omega*(2+Q(x*x,A*A))*Q(1,6*A*A)*f/x)
    return K+box(0,uk), S+box(-us,us)


def direct_checks():
    pi = 16*atan_inv(5)-4*atan_inv(239)
    inside(pi,"3.14159265","3.14159266","pi bound")
    for t in (I(1),T0,T1):
        rows = []
        for y in (L,H):
            k1, s1 = direct(5,1,y,t,pi)
            k2, s2 = direct(20,-1,y,t,pi)
            S = s1+W*s2
            V = W*k2-ALPHA*k1
            row = [MICRO*a for a in (k1,W*k2,S,V,S+V)]
            for a,b in zip(row, coeff(y,t)):
                require(a.lo <= b.lo and b.hi <= a.hi, "sum/closed-form mismatch")
            require((row[3] < 0 and row[4] < 0) if y == L else
                    (row[3] > 0 and row[4] > 0), "sum sign test")
            rows.append(row)
        delta = rows[0][2] - rows[1][2]
        require(delta < 0 if t.lo == T1.lo else delta > 0, "sum crossing")
        print("Direct sums at T=%s: 10^6 (S_L-S_H)" % show(t,3),show(delta,3))


def run():
    geometry()
    remainders()
    low, high = (coeff(y, I(1)) for y in (L, H))
    sign_test(low, high)
    print("T=1, coefficients times 10^6: K_A, W K_B, S, V, S+V")
    for y, row in zip((L, H), (low, high)):
        print("Omega=%d:" % y, *(show(x) for x in row))
    for y, row, a, b in ((L, low, "-0.0118", "-0.0116"),
                         (H, high, "0.0135", "0.0137")):
        leading = row[4]/(MICRO*slope(I(1)))
        actual = (row[4]+box("-0.04", "0.04"))/box(6646,6650)
        inside(actual, a, b, "transition change")
        print("Omega=%d: leading Tc coefficient" % y, show(leading, 9),
              "finite-g (Tc-1)/g^2", show(actual, 8))
    for t, direction in ((T0, 1), (T1, -1)):
        sl, sh = coeff(L, t)[2], coeff(H, t)[2]
        diff = sl-sh
        alt = active(L, t, ETA)*sl - active(H, t, ETA)*sh
        require(direction*diff > (8 if direction == 1 else 14), "bubble bracket")
        require(direction*alt > (5 if direction == 1 else 6), "area variant bubble bracket")
        print("T=%s: 10^6 (S_L-S_H)" % show(t, 3), show(diff),
              "active variant", show(alt))
    T = box(T0, T1)
    for eta, direction in ((I("0.1"), -1), (I("0.25"), 1)):
        def area(y):
            return active(y, T, eta)*tanh(y/(2*T))
        da = area(L)-area(H)
        require(direction*da > I("0.07" if direction < 0 else "0.06"), "area bracket")
        print("eta=%s: area difference at g=0" % show(eta, 2), show(da))
    require(active(H,I(1),ETA) > I("0.11"), "active lower bound")
    require(tanh(H/(2*T1)) > I("0.99"), "positive high area")
    # Direct interval enclosures, including every intermediate temperature.
    for i in range(30):
        t = box(Q(2010+i,2000), Q(2011+i,2000))
        vl, vh = (coeff(y, t)[3] for y in (L, H))
        require(vl < -90 and vh > 60, "normal-state vertex signs")
    print("Vertex signs certified on [1.005, 1.020].")
    direct_checks()
    # Falsify the witness after making the A edge equally same-sign.
    control = [coeff(y, I(1), 1) for y in (L,H)]
    require(all(row[3] < 0 for row in control), "control must lack reversal")
    try:
        sign_test(*control)
    except Failure as err:
        require(str(err) == "vertex reversal", "wrong negative control")
        print("Negative control alpha=1 rejected:", err)
    else:
        raise Failure("negative control accepted")
    print("PASS")


if __name__ == "__main__":
    run()
