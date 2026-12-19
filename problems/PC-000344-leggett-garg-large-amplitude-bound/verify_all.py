#!/usr/bin/env python3
"""Rational checks for the PC-344 bounds. No data files, network or dependencies."""
import sys
if sys.flags.optimize:
    raise SystemExit("Refusing optimized Python. Run without -O or -OO.")
from fractions import Fraction as Q
from math import factorial, isqrt


def require(test, message):
    if not test:
        raise ValueError(message)


def check_between(x, lo, hi, label):
    x = interval(x)
    require(Q(lo) < x.lo <= x.hi < Q(hi), label)


class I:
    """Closed rational interval."""
    def __init__(self, lo, hi=None):
        self.lo = Q(lo)
        self.hi = self.lo if hi is None else Q(hi)
        require(self.lo <= self.hi, "reversed interval")

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, other):
        other = interval(other)
        return I(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        o = interval(other)
        products = (self.lo*o.lo, self.lo*o.hi, self.hi*o.lo, self.hi*o.hi)
        return I(min(products), max(products))

    __rmul__ = __mul__

    def __truediv__(self, other):
        o = interval(other)
        require(o.lo > 0 or o.hi < 0, "zero in denominator")
        return self * I(1/o.hi, 1/o.lo)

    def __rtruediv__(self, other):
        return interval(other) / self


def interval(x):
    return x if isinstance(x, I) else I(x)


def root(x):
    x = interval(x)
    require(x.lo >= 0, "negative square root")
    scale = 10**32
    def lower(q):
        return isqrt(q.numerator * scale**2 // q.denominator)
    return I(Q(lower(x.lo), scale), Q(lower(x.hi)+1, scale))


def atan_inv(m):
    s = sum(Q((-1)**j, (2*j+1)*m**(2*j+1)) for j in range(32))
    return I(s, s + Q(1, 65*m**65))


PI = 16*atan_inv(5) - 4*atan_inv(239)
K = root(2/PI)
A = 2*root(2)/PI
check_between(PI, "3.141592653589793238462643383279", "3.141592653589793238462643383280", "pi")
check_between(K, ".797", ".798", "normal slope")
check_between(A, ".9", ".901", "prefactor")


def exp_lower(x, n=60):
    require(x >= 0, "exp sign")
    x = Q(x)
    return sum(x**i/factorial(i) for i in range(n+1))


def trig(x, sin=True):
    x = Q(x)
    require(abs(x) <= 18, "trig argument")
    s = sum((-1)**(i//2)*x**i/factorial(i) for i in range(int(sin), 101, 2))
    radius = abs(x)**101/factorial(101)
    return I(s-radius, s+radius)


N = 48
TAIL = 2*Q(6**(N+1), factorial(N+1))
require(TAIL < Q(1, 10**24), "series tail")
ERR = I(-TAIL, TAIL)


def f(x):
    x = Q(x)
    require(0 <= x <= 6, "f argument")
    s, term = Q(1), Q(1)
    for n in range(1, N+1):
        term *= x/n
        s += (-1)**((n-1)//2) * term/(2*n-1)
    return 4*K*x - 4*root(x)*(s+ERR)/PI


def df(x):
    return f(x)/x + 2*(trig(x, False)-trig(x))/(PI*root(x))


def h(x):
    return 3*f(x)-f(3*x)


def slope(x):
    return df(x)-df(3*x)


def check_profile():
    # On [0,.01], |L(x)| <= 1/(1-x). Else use linear interpolation.
    require(4*Q(798,1000)/100 + 4*Q(1,10)*Q(100,99)/3 < Q(".17"), "tiny x")
    last = f(Q(".01"))
    for i in range(1,600):
        x, y = Q(i,100), Q(i+1,100)
        right = f(y)
        curv = (2+4*x)/(3*x*root(x))
        e = curv.hi / 80000
        box = I(min(last.lo,right.lo)-e, max(last.hi,right.hi)+e)
        check_between(box, "-.400", ".527", "global profile")
        if y <= Q("1.1") or x >= Q("1.55"):
            require(box.hi < Q(".51"), "positive localization")
        if y <= Q("3.8") or x >= Q("4.5"):
            require(box.lo > Q("-.38"), "negative localization")
        if Q("1.25") <= x and y <= Q("1.5"):
            require(box.lo > Q(".513"), "short edge profile")
        if Q("3.75") <= x and y <= Q("4.5"):
            require(box.hi < Q("-.363"), "long edge profile")
        last = right
    a, b = Q("1.3584951277"), Q("1.3584951278")
    require(slope(a).lo > 0 and slope(b).hi < 0, "stationary bracket")
    require(df(a).hi < 0, "negative tangent slope")
    require((Q(".527")/Q("1.1")+4/(PI*root("1.1"))).hi < 2, "profile derivative")
    # |f'| < 2 on [1.1,4.5], hence |h'| < 12 there with 3x <= 4.5.
    peak = h(a) + I(0, 12*(b-a))
    check_between(peak, "1.975907979", "1.975907982", "optimum")
    print("Profile: 599 interpolation cells, range (-0.400,0.527), localization and noise subranges PASS")
    print("Stationary point in (1.3584951277,1.3584951278), M in (1.975907979,1.975907982)")
    return peak


def check_ideal(M):
    r = 1000
    require(4*r < exp_lower(25)*Q(".000001"), "distant endpoint")
    require(Q(".01") < Q(".0101")-Q(".0101")**3/6, "folded phases")
    c2 = 1-Q(".0101")**2
    require(1/c2**3 < Q("1.001"), "k conversion")
    require((A/root(6)).hi < Q(".368"), "large lambda")
    require((A*Q("2.002")*root(6)).hi < 5, "uniform remainder")
    eps = Q(5,r*r)
    p, n = Q(".527"), Q(".400")
    require(max(3*n+p, 2*p+n+Q(".51"), 3*p+Q(".38"), 3*p+Q(".368"))+4*eps < Q("1.969"),
            "localization gap")
    require((1-Q(".0202")**2/6)*c2 > Q(".999"), "sinc and cosine")
    require(2*Q("1.55")/Q(".999") < Q("3.8"), "ordered path")
    # Centered construction: |theta - pi| < 9/R^2, delta < 17/R^2.
    require(12*Q("1.359") < 17 and 6*Q("1.359") < 9, "centered construction")
    require(Q("4.5")*(81+Q(289,6)) < 600, "lambda approximation")
    require(4*(Q(".527")*Q(81,2)+5+Q(1200,r*r)) < 106, "centered lower error")
    check_between((M+I(-106,20)/8000**2)/8000, ".00024698", ".00024700", "R=8000")
    print("Ideal all phases: M-106/R^2 <= R max(K4-2) <= M+20/R^2 for R >= 1000, constants PASS")
    print("R=8000 ideal optimum: 2.00024698 < K4 < 2.00024700")


def check_source(M):
    # Explicit nominal SI inputs, rounded as in the text.
    mass = Q("1.66053906660e-21")
    w = 2000000
    sigma = root(Q("1.054571817e-34")/(2*mass*w))
    R = Q("3.3e-21")/(mass*w*sigma)
    check_between(sigma, "1.2600e-10", "1.2601e-10", "width")
    check_between(R, "7885", "7887", "momentum conversion")
    signs = [1,1,1,-1]
    for i, s in enumerate(signs):
        require((s*trig(3+i*Q("4.8"))*R).lo > 260, "source endpoint")
    # 16 exp(-16900) < 10^-7000
    require(exp_lower(Q("2.4")) > 10 and exp_lower(100) > 16, "source tail")
    require(((M+Q(20,7885**2))/7885).hi < Q(".000251"), "optimized source bound")
    check_between(sigma/8000, "1.575e-14", "1.576e-14", "edge jitter")
    check_between(8000*sigma, "1.008e-6", "1.009e-6", "classical amplitude")
    scale = Q(10**15,8000**2*w)
    check_between(scale*Q("5.434"), "42.45", "42.46", "time step in fs")
    check_between(scale*(1+3*Q("5.434")), "135", "136", "last pulse in fs")
    check_between(Q(21,305), ".06", ".08", "heating ratio")
    print("Source nominal inputs: 7885 < R < 7887, signs +++-, all means >260 widths in magnitude")
    print("Source timing: |K4-2| < 10^-7000; optimized K4 < 2.000251")


def check_blur():
    # Diffusion horizon <=20, V<=2, gamma<=.08, r in [.19,.20].
    R, r = 7800, Q(".19")
    require(2+4*Q(".08")*20+Q(".2")**2 < 9, "variance budget")
    require(Q(60,R) < Q(".008")-Q(".008")**3/6, "small folded angle")
    require(1-Q(".008")**2/2 > Q(".999"), "cosine")
    require(1-Q(".016")**2/2-9*Q(".016") > 0, "positive covariance")
    require(Q(".016")/r**2 < Q(".45"), "coarse t")
    def t_bound(E):
        b = root(2*E)
        return 2*root(E)/(r*(R*Q(".999")-3*b))
    require(t_bound(90).hi < Q(".013") and t_bound(200).hi < Q(".02"), "refined t")
    require((2*Q("1.5")*6*root(180)/(R*Q(".999"))).hi < r**2, "PSD reserve")
    t, a = Q(".013"), Q("1.5")
    require((90+Q(".5"))*t/2/(1-90*t*t) < Q(".61"), "vertical bracket")
    m = 90*t/(1-a*t)
    require((1-1/exp_lower(a*m))/m/(1+a*t) > Q(".67"), "real bracket")
    require(90/(1+Q(".02")**2) > 89 and 200/(1+Q(".45")**2) > 89, "large energy")
    require((2*Q(".016")/(PI*root(r*r/9))).hi < 1, "vertical prefactor")
    require(exp_lower(11) > 4 and exp_lower(89,220) > 4*10**38, "finite blur tail")
    print("Gaussian jitter 0.19 to 0.20 widths: real covariance construction and 4 exp(-89) < 10^-38 PASS")


def check_crossings():
    d = Q(".016")
    b = Q(".37")
    require((Q(".12")*(PI-2*d)).lo > b, "minimum innovation")
    require(b/4 > 3*d, "active covariance reserve")
    reserve = Q(".16")
    require(root(1+b).lo-1-Q(".16")*d > reserve, "raw covariance gap")
    require(d/reserve < Q(".45"), "coarse ratio across cycles")
    for energy, limit in [(90, ".013"), (200, ".02")]:
        s = root(2*energy)
        ratio = (2*root(energy/reserve)+s)/(7800*Q(".999")-3*s)
        require(ratio.hi < Q(limit), "refined ratio across cycles")
    print("Distinct crossings through phase 20, gamma=0.06..0.08, jitter=0..0.20: K4-2 < 10^-38 PASS")


def scaled_loss(L, nu):
    # Complex power series in rational real and imaginary parts.
    L, nu = Q(L), Q(nu)
    norm2 = nu**4+L**2
    require(0 < L <= 18 and 0 <= nu <= 1, "loss parameters")
    u, v = root((root(norm2)+nu**2)/2), root((root(norm2)-nu**2)/2)
    # sqrt(B)=u-i v. z=L^2/(4B).
    zr, zi = L**2*nu**2/(4*norm2), L**3/(4*norm2)
    pr, pi, sr, si = Q(1), Q(0), Q(1), Q(0)
    for n in range(1,N+1):
        pr, pi = -(pr*zr-pi*zi)/n, -(pi*zr+pr*zi)/n
        sr -= pr/(2*n-1)
        si -= pi/(2*n-1)
    return A*(u*(sr+ERR)+v*(si+ERR))


def check_window():
    R = 7800
    require(4*Q(".08")*19**3/3 < 732, "noise covariance")
    require(Q(19**3,6*R**2)+Q(19,2)*(1+Q(732,R**4)) < 10, "scaled mean")
    require(162+Q(1464+972,R**2)+19*(1+Q(732,R**4)) < 183, "scaled covariance")
    require(Q(5,2)-Q(183,R**2) > Q("2.49") and root(325).hi+Q(183,R**2) < 19, "B modulus")
    require(K.hi*19*Q(19**2,2) < 3000 and (A*root(19)*741).hi < 3000, "loss errors")
    require((A*19/(2*root("2.49"))).hi < 6 and (A/(2*root("2.49"))).hi < Q(".30"), "loss derivatives")
    require((root(2)*(6000+6*20+Q(".30")*183)/R**2).hi < Q(".0002"), "scaled remainder")
    for L, bound in [(5,".202"), (15,".117")]:
        require((A/(2*root(L))).hi < Q(bound), "jitter sensitivity")
    short = I("-.527","-.513")+I("-.202",".202")+I("-.0002",".0002")
    long = I(".363",".400")+I("-.117",".117")+I("-.0002",".0002")
    check_between(long-3*short, "1.17", "2.71", "entire window")
    total = 2*K*I(15,18)+long+3*short
    check_between(total, 21, 29, "loss sum")
    require(((long-3*short)/(2*total)).lo > Q(".020"), "win advantage")
    print("Window R>=7800, steps 5..6, R*r=0..1, V=1..2, gamma=0..0.08: 1.17 < R sqrt(V) (K4-2) < 2.71")
    L = Q("5.434")
    check_between(scaled_loss(L,0) - K*L + f(L/4), "-1e-20", "1e-20", "independent series check")
    for l, lo, hi in [(L,"3.95036","3.95038"),(3*L,"13.30771","13.30773")]:
        check_between(scaled_loss(l,1), lo, hi, "benchmark loss")
    gap = scaled_loss(3*L,1)-3*scaled_loss(L,1)+I("-.0008",".0008")
    check_between(gap/8000, ".0001819", ".0001822", "benchmark coherent")
    check_between(gap/(8000*root("1.86")), ".0001333", ".0001336", "benchmark thermal")
    print("R=8000, L=5.434, R*r=1: 0.0001819 < K4-2 < 0.0001822 (V=1)")
    print("Same point: 0.0001333 < K4-2 < 0.0001336 (V=1.86)")
    n = 50000
    require(exp_lower(2*n*Q(".013")**2) > 20000000, "null tail")
    require(exp_lower(2*n*Q(".007")**2) > 125, "miss tail")
    require(Q(16*8000*n,21) < 305000000, "attempts")
    print("50000 retained mismatches, >=25650 on edge 14: size < 5e-8, power > 0.992 under stated assumptions")


def main():
    peak = check_profile()
    check_ideal(peak)
    check_source(peak)
    check_blur()
    check_crossings()
    check_window()
    try:
        check_between((peak+I(-106,20)/7885**2)/7885, ".49", ".51", "false half-unit excess")
    except ValueError as exc:
        require(str(exc) == "false half-unit excess", "unexpected control failure")
        print("Negative control: claimed excess near 0.50 at R=7885 REJECTED")
    else:
        raise RuntimeError("negative control unexpectedly passed")
    print("All arithmetic checks passed.")


if __name__ == "__main__":
    main()
