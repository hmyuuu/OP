#!/usr/bin/env python3
"""Offline interval certificates for the singlet passage model in proof.md."""
from fractions import Fraction as Q
from math import factorial, isqrt
from functools import lru_cache


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def ceildiv(a, b):
    return -((-a) // b)


class Box:
    """Closed rational intervals. Use only positive denominators."""
    def __init__(self, a, b=None):
        self.l = Q(a)
        self.h = self.l if b is None else Q(b)
        require(self.l <= self.h, "ordered endpoints")

    def __add__(self, y):
        y = box(y)
        return Box(self.l+y.l, self.h+y.h)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.h, -self.l)

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return y + (-self)

    def __mul__(self, y):
        y = box(y)
        v = (self.l*y.l, self.l*y.h, self.h*y.l, self.h*y.h)
        return Box(min(v), max(v))

    __rmul__ = __mul__

    def __truediv__(self, y):
        y = box(y)
        require(y.l > 0, "positive divisor")
        return self * Box(1/y.h, 1/y.l)

    def __rtruediv__(self, y):
        return box(y) / self

    def rounded(self, scale=10**40):
        return Box(Q(self.l*scale//1, scale), Q(-(-self.h*scale//1), scale))

    def inside(self, a, b):
        return Q(a) <= self.l and self.h <= Q(b)

    def overlaps(self, y):
        return self.l <= y.h and y.l <= self.h


def box(y):
    return y if isinstance(y, Box) else Box(y)


def decimal(x, digits, upper):
    n = (x*10**digits)//1 if not upper else -((-x*10**digits)//1)
    a, b = divmod(abs(n), 10**digits)
    return ("-" if n < 0 else "") + str(a) + "." + str(b).zfill(digits)


def show(y, d=12):
    return "[" + decimal(y.l, d, False) + ", " + decimal(y.h, d, True) + "]"


def atan_inv(m):
    s = sum(Q((-1)**i, (2*i+1)*m**(2*i+1)) for i in range(50))
    return Box(s, s+Q(1,101*m**101))


PI = (16*atan_inv(5)-4*atan_inv(239)).rounded()
require(PI.inside("3.14159265358979323846", "3.14159265358979323847"), "pi")


@lru_cache(None)
def expq(x):
    # Nonnegative Taylor terms with a geometric tail, then inversion if needed.
    x = Q(x)
    if x < 0:
        return (1/expq(-x)).rounded()
    require(x <= 32, "exp range")
    term = Q(1)
    total = term
    for k in range(1, 201):
        term *= x/k
        total += term
    return Box(total, total+term).rounded()


# Fixed-point intervals with directed rounding for the many quadrature nodes.
S = 10**106
K = 300


def log_core(p, q):
    # 1 <= p/q <= 2. Atanh series, bounding all rounding and the tail.
    a, b = p-q, p+q
    require(0 <= 3*a <= b, "log range")
    lo, hi = S*a//b, ceildiv(S*a, b)
    a, b = a*a, b*b
    l = h = 0
    for k in range(1, 241, 2):
        l += lo//k
        h += ceildiv(hi, k)
        lo = lo*a//b
        hi = ceildiv(hi*a, b)
    return 2*l, 2*h + 3*hi


L2, H2 = log_core(2, 1)


def bessel_sums(p, q):
    # p/q = x. Enclose sum(p_k), sum(k*p_k), sum(H_k*p_k), sum(k*H_k*p_k).
    require(0 < p <= 128*q, "Bessel argument range")
    a, b = p*p, 4*q*q
    pl = ph = il = ih = S
    cl = ch = jl = jh = hl = hh = dl = dh = 0
    for k in range(1, K+1):
        z = b*k*k
        cl = (cl*k+pl)*a//(z*k)
        ch = ceildiv((ch*k+ph)*a, z*k)
        pl, ph = pl*a//z, ceildiv(ph*a, z)
        il += pl
        ih += ph
        jl += k*pl
        jh += k*ph
        hl += cl
        hh += ch
        dl += k*cl
        dh += k*ch
    # All omitted terms bounded by k^2 p_k, successive ratio <= 4096/300^2.
    tail = K*K*ph
    return il, ih+tail, jl, jh+tail, hl, hh+tail, dl, dh+tail


def k0_constant():
    # Enclose log(64)+gamma via K0(128), with 0 < K0(128) < (3/8)^128.
    i, I, _, _, h, H, _, _ = bessel_sums(128, 1)
    err = ceildiv(S*3**128, 8**128)
    return (h-err)*S//I, ceildiv(H*S, i)


CL, CH = k0_constant()


def fixed_form(p, q):
    # F(x)=x^2 K2(x)/2. Returns two integers in units of 1/S.
    i, I, j, J, h, H, d, D = bessel_sums(p, q)
    a, b, n = p, 128*q, 0
    while a < b:
        a *= 2
        n += 1
    l, u = log_core(a, b)
    l += CL-n*H2
    u += CH-n*L2
    # I0 - 2 D + 2 L J + x^2/2 (H - L I0), capital letters per proof.
    low = (S*h-max(l*i, l*I, u*i, u*I))*p*p
    high = (S*H-min(l*i, l*I, u*i, u*I))*p*p
    den = 2*q*q
    low += den*(S*(i-2*D)+2*min(l*j, l*J, u*j, u*J))
    high += den*(S*(I-2*d)+2*max(l*j, l*J, u*j, u*J))
    low, high = low//(den*S), ceildiv(high, den*S)
    require(0 < low <= high <= S and high-low < S//10**35, "F range and precision")
    return low, high


def form(x):
    l, h = fixed_form(x.numerator, x.denominator)
    return Box(Q(l, S), Q(h, S)).rounded()


N = 24
PANELS = 8
GRID = N*PANELS


def weights():
    # Integrate the cardinal polynomials exactly on [0,N], normalize by N.
    ans = []
    for i in range(N+1):
        c = [1]
        denom = 1
        for k in range(N+1):
            if k != i:
                c = [x-k*y for x,y in zip([0]+c, c+[0])]
                denom *= i-k
        ans.append(sum(Q(v*N**j, (j+1)*denom) for j,v in enumerate(c)))
    for k in range(N+1):
        require(sum(w*i**k for i,w in enumerate(ans)) == Q(N**k, k+1), "panel moment")
    return ans


WEIGHTS = weights()
R = 10**42


def node(z, k):
    # x=1+t^2, t=k/GRID. Enclose both integrands times R.
    a, b = GRID**2 + k*k, GRID**2
    lo, hi = fixed_form(a*z.numerator, b*z.denominator)
    root = isqrt((a+b)*S*S//b)
    # 2 t^2 sqrt(x+1) x^-8 F(zx)^2
    num = 2*k*k*b**7*R
    den = a**8*S**3
    l, h = num*root*lo**2, num*(root+1)*hi**2
    return ((l//den, ceildiv(h, den)), (l*a//(den*b), ceildiv(h*a, den*b)))


def energy_identity(z, enclosure, multiplier=2):
    require(enclosure.overlaps(PI/32*form(multiplier*z)), "energy identity")


@lru_cache(None)
def integrals(z):
    require(Q(1,2) <= z <= 30, "quadrature z")
    panels = 1
    while z*(1+Q(panels, PANELS)**2) < 32:
        panels += 1
    T = Q(panels, PANELS)
    x = z*(1+T*T)
    require(32 <= x <= 50, "tail split")
    # Monotonicity of F and integral of the bare weights < 1.
    tail = (Q(3,8)**32 * Q(32**3+3*32**2+6*32+6, 6))**2
    err = 200*T*factorial(N)*Q(2,GRID)**(N+1)
    # Sum by node index in the panel to avoid rational work in the inner loop.
    sums = [[[0,0] for _ in WEIGHTS] for _ in range(2)]
    for k in range(panels*N+1):
        idx = [k % N] if k < panels*N else []
        if k > 0 and k % N == 0:
            idx.append(N)
        for j, (lo, hi) in enumerate(node(z, k)):
            for i in idx:
                sums[j][i][0] += lo
                sums[j][i][1] += hi
    out = []
    for row in sums:
        total = sum(Box(l,h)*w for (l,h),w in zip(row, WEIGHTS))/(R*PANELS)
        val = (total+Box(-err,err+tail)).rounded()
        require(val.l > 0 and val.h-val.l < Q(1,10**17), "integral enclosure")
        out.append(val)
    energy_identity(z, out[1])
    return tuple(out)


def rising(a, n):
    y = Q(1)
    for i in range(n):
        y *= a+i
    return y


def check_product(index, shape=Q(2), second=Q(4)):
    # Positive moments for the two beta-gamma factorizations.
    for k in range(1, 13):
        u = Q(6-index,2)
        lhs = (rising(4,k)*rising(shape,k)/rising(shape+Q(1,2),k)
               * rising(u,k)/rising(u+Q(3,2),k))
        rhs = rising(2,k) if index == 1 else (
            rising(3,k)*rising(2,k)*rising(second,k)
            / (rising(Q(5,2),k)*rising(second+Q(1,2),k)))
        require(lhs == rhs, "beta-gamma moment")


def constants(nc=3, tf=Q(1,2), fourier=12, phase=4):
    # Multiplying the anomaly and leading logarithm cancels beta_0.
    b0 = Q(11*nc,3)
    c_over_pi = tf/nc * Q(2,nc) * 8/(3*b0) * b0/2
    norm = (fourier*c_over_pi)**2/phase
    require(norm == Q(64,81), "SU(3) normalization")
    require(norm * Q(1,96)*3*Q(3,32) == Q(1,432), "UV energy")
    require(norm * Q(8,105)/12*3 == Q(128,8505), "UV probability")
    return norm


M, F0, TC = Q("3.958"), Q("11.6"), Q(".7463")
TEMPS = [Q(x)*TC for x in ("1.02", "1.24", "1.65")]
DATA = [Q(x) for x in ("22.10", "15.36", "9.47")]
T0,T1,T2 = [M/(2*T) for T in TEMPS]
D1,D2 = T0-T1, T0-T2
B = F0**2/(2*M)
BASE = constants()*(F0/M**3)**2
RLOW = Q("1.561860")
BRACKETS = {Q(1):(Q("3.288414"), Q("3.288415")),
            Q(3,2):(Q("6.452499"), Q("6.452500"))}


def data_test(divisor=2, gap_override=None):
    res = [(v*T**5/divisor-B*expq(-t)).rounded()
           for T,v,t in zip(TEMPS,DATA,(T0,T1,T2))]
    require(all(r.l > 0 for r in res), "positive residuals")
    ratio = res[1]/res[0]
    require(expq(D1*(RLOW-Q("0.000001"))).h < ratio.l
            and ratio.h < expq(D1*RLOW).l, "Jensen mass bracket")
    coeff = (res[0]/(B*expq(-T0))).rounded()
    mix = {}
    for c,(l,h) in BRACKETS.items():
        if gap_override is not None:
            c = gap_override
        u = ratio*expq(-D1*c)
        v = res[2]/res[0]*expq(-D2*c)
        require(1 < u.l and u.h < expq(D1*(l-c)).l, "moment support")
        def test(r):
            return (expq(D2*(r-c))-1)*(u-1)-(expq(D1*(r-c))-1)*(v-1)
        require(test(l).h < 0 < test(h).l, "secant root")
        w = ((u-1)/Box(expq(D1*(l-c)).l-1, expq(D1*(h-c)).h-1)).rounded()
        require(w.l > 0 and w.h < 1, "mixture")
        mix[c] = w
    return coeff, mix


def atom(z, r, j):
    # Unit of residual weight at the longest Euclidean time.
    return expq(T0*(r-1))*integrals(z*r)[j]/r**(5-j)


def envelope(z, j, coeff, mix):
    require(2*z >= T0, "time support")
    pole = integrals(z)[j]
    lower = pole+coeff*atom(z, RLOW, j)
    upper = []
    for c, w in mix.items():
        # Monotone atom. Use the left root endpoint and lower mixture fraction.
        left = BRACKETS[c][0]
        small = atom(z, left, j)
        large = atom(z, c, j)
        require(small.h < large.l, "atom order")
        upper.append(pole+coeff*((1-w.l)*large+w.l*small))
    require(pole.h < lower.l < lower.h < upper[1].l < upper[0].l, "band order")
    return [v*BASE for v in [pole,lower,upper[0],upper[1]]]


def sensitivity(z, j):
    mlo, mhi = M-Q(".047"), M+Q(".047")
    flo, fhi = F0-Q("1.1"), F0+Q("1.1")
    tlo = mlo/(2*Q("1.02")*(TC+Q(".0064")))
    thi = mhi/(2*Q("1.02")*(TC-Q(".0064")))
    require(tlo < thi < 5 and thi <= 2*z, "box time support")
    lo = constants()*(flo/mhi**3)**2
    hi = constants()*(fhi/mlo**3)**2
    g = constants()*(DATA[0]+Q(".71"))*expq(tlo)/(2*tlo)**5
    s = integrals(z)[j]
    c = Q(3,2)
    r = expq(thi*(c-1))*integrals(z*c)[j]/c**(5-j)
    require(g.l > hi and s.l > r.h, "box monotonicity")
    return lo*s, g*s, hi*s+(g-hi)*r


# Table entries in proof.md, units 1e-6. An independent guard on transcription.
TABLE = {
    (Q(3,2),0): ("738.79", "1278.86", "760.11"),
    (Q(3,2),1): ("956.07", "1536.10", "985.86"),
    (Q(2),0): ("355.32", "655.66", "364.26"),
    (Q(2),1): ("438.72", "771.62", "451.81"),
    (Q(4),0): ("14.54", "29.35", "14.66"),
    (Q(4),1): ("16.39", "32.87", "16.56"),
}


def table_test(key, row):
    for i, val in enumerate(TABLE[key]):
        a = Q(val)
        error = (a-row[i+1]*10**6)*(1 if i else -1)
        require(error.inside(0,Q(".01")), "table rounding")


def reject(name, function, reason):
    try:
        function()
    except AssertionError as err:
        require(str(err) == reason, "unexpected mutation failure")
        print("REJECT", name, "|", reason)
        return
    raise AssertionError("mutation survived: "+name)


def main():
    print("PC-12100 | conditional singlet model | rational bounds")
    for j in (0,1):
        check_product(j)
    print("normalization 64/81 | UV constants | beta-gamma moments 1..12 OK")
    coeff, mix = data_test()
    print("A_res/A_pole at t0", show(coeff))
    for gap,w in mix.items():
        print("gap", str(gap), "high atom weight", show(w))
    print("z | S0 | S1 (independent identity checked)")
    for z in map(Q, ("0.5","1","1.5","2","4","8")):
        p,e = integrals(z)
        print(z, show(p,16), show(e,16))
    print("z j | pole | conservative lower | upper c=1 | upper c=3/2")
    for z,j in TABLE:
        row = envelope(z,j,coeff,mix)
        table_test((z,j), row)
        print(z,j,*(show(x,13) for x in row))
    print("Sensitivity box: z j | pole lower | upper c=1 | upper c=3/2")
    for z,j in TABLE:
        print(z,j,*(show(x,13) for x in sensitivity(z,j)))
    print("Negative controls")
    reject("color trace doubled", lambda: constants(tf=Q(1)), "SU(3) normalization")
    reject("Fourier numerator halved", lambda: constants(fourier=6), "SU(3) normalization")
    reject("missing phase-space 2", lambda: constants(phase=2), "SU(3) normalization")
    reject("incorrect gamma shape", lambda: check_product(1,Q(3)), "beta-gamma moment")
    reject("incorrect beta factor", lambda: check_product(0,second=Q(3)), "beta-gamma moment")
    reject("missing midpoint image", lambda: data_test(divisor=1), "Jensen mass bracket")
    reject("incompatible mass gap", lambda: data_test(gap_override=Q(2)), "moment support")
    reject("time outside bound", lambda: envelope(Q(1),0,coeff,mix), "time support")
    reject("wrong Bessel argument", lambda: energy_identity(Q(2),integrals(Q(2))[1],1), "energy identity")
    reject("probability used for energy", lambda: energy_identity(Q(2),integrals(Q(2))[0]), "energy identity")
    print("PASS | arithmetic and consistency only | 10 mutations rejected")


if __name__ == "__main__":
    main()
