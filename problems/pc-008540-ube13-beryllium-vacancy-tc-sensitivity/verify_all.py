"""PC-008540. Rational certificates for the conditional results in proof.md.

No file reads, random draws, numerical libraries, network or worker creation.
The PDF path coordinates are transcriptions, not verified against a remote file.
"""
from fractions import Fraction as F
from math import isqrt
from itertools import product
from bisect import bisect_right

Q = 10**17


def check(condition, label):
    if not condition:
        raise AssertionError(label)


def floor(x):
    return x.numerator // x.denominator


def ceil(x):
    return -floor(-x)


def show_int(n, digits):
    a, b = divmod(abs(n), 10**digits)
    return ("-" if n < 0 else "") + str(a) + "." + str(b).zfill(digits)


class I:
    """Outward rounded rational intervals. No binary float input."""
    def __init__(self, a, b=None):
        if isinstance(a, I) and b is None:
            self.l, self.h = a.l, a.h
            return
        if b is None:
            b = a
        check(all(isinstance(z, (str, int, F)) for z in (a, b)), "type")
        self.l = F(floor(F(a)*Q), Q)
        self.h = F(ceil(F(b)*Q), Q)
        check(self.l <= self.h, "interval order")

    def __add__(self, y):
        y = I(y)
        return I(self.l+y.l, self.h+y.h)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.h, -self.l)

    def __sub__(self, y):
        return self + (-I(y))

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        y = I(y)
        z = [a*b for a in (self.l, self.h) for b in (y.l, y.h)]
        return I(min(z), max(z))

    __rmul__ = __mul__

    def __truediv__(self, y):
        y = I(y)
        check(y.l*y.h > 0, "division domain")
        return self*I(1/y.h, 1/y.l)

    def __rtruediv__(self, y):
        return I(y) / self

    def sqrt(self):
        check(self.l >= 0, "sqrt domain")
        return I(F(isqrt(floor(self.l*Q*Q)), Q),
                 F(isqrt(floor(self.h*Q*Q))+1, Q))

    def fmt(self, places=8):
        k = 10**places
        return "[" + show_int(floor(k*self.l), places) + ", " + show_int(ceil(k*self.h), places) + "]"


def inside(x, lo, hi, label):
    x = I(x)
    check(F(lo) < x.l and x.h < F(hi), label)


def atan_inv(n):
    a = sum(F((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(20))
    return I(a, a + F(1, 41*n**41))


PI = 16*atan_inv(5) - 4*atan_inv(239)
inside(PI, "3.14159265358979", "3.14159265358980", "pi")
R = F("8.31446261815324")
K = 2*PI*R/3
FRACTION = 6/(PI*PI)


def log_point(t):
    check(t >= 1, "log domain")
    n = 0
    while t >= 2:
        n += 1
        t /= 2

    def series(x):
        z = (x-1)/(x+1)
        a = 2*sum(z**(2*j+1)/(2*j+1) for j in range(21))
        return I(a, a + 2*z**43/(43*(1-z*z)))
    return series(t) + n*series(F(2))


def ln(x):
    x = I(x)
    return I(log_point(x.l).l, log_point(x.h).h)


def cos_pi_half(q):
    x = PI*I(q)/2
    check(x.l >= 0 and x.h < 4, "cos domain")
    t = y = I(1)
    for i in range(1, 19):
        t = -t*x*x/((2*i-1)*(2*i))
        y += t
    # Taylor polynomial of degree 37, final odd coefficient is zero.
    return y + I(-1, 1)*t*x*x/(37*38)


def loss_at(a):
    # Midpoint quadrature on the tail [N, infinity); proof.md, appendix.
    check(0 <= a <= 1, "series domain")
    N = 192
    s = 0
    for j in range(N):
        k = 2*j+1
        s += floor(4*a*Q/(k*(k+2*a)))
    top = ln(1 + a/N)
    err = a*(F(1, N**4)+F(1, 3*N**3))/4
    return I(F(s, Q)+top.l-err, F(s+N, Q)+top.h)


def H(g, t):
    a = I(g)/(2*PI*t)
    return I(loss_at(a.l).l, loss_at(a.h).h)


def bracket(fn, lo, hi, label, up=True):
    a, b = F(lo), F(hi)
    check(a < b, "bracket order")
    l, r = I(fn(a)), I(fn(b))
    if not up:
        l, r = -l, -r
    check(l.h < 0 < r.l, label)
    return I(a, b)


def geometry(y="0.1763", z="0.1150"):
    # Distances in units of a, quarter-integer U lattice.
    U = list(product([F(n, 4) for n in range(-3, 6, 2)], repeat=3))
    def d(p, q):
        return sum((a-b)**2 for a, b in zip(p, q))
    pos = (F(0), F(y), F(z))
    near = [p for p in U if d(p, pos) < F(1, 10)]
    check(len(near) == 2 and d(*near) == F(1, 4), "cage adjacency")
    check(all(d(p, (0, 0, 0)) > F(1, 10) for p in U), "central Be")
    bonds = {frozenset((p, q)) for p in near for q in U if d(p, q) == F(1, 4)}
    check(len(bonds) == 11, "bond union")
    check(2*96 == 24*8, "incidence")
    return len(near), len(bonds)


# arXiv:2609.19678, Fig. S2(a). Native PDF coordinates of the two
# solid paths, from the predecessor of 200 K through the successor of 300 K.
RED = """
3484.5,1166.23 3512.25,1163.23 3539.25,1160.23 3566.25,1156.48 3592.5,1154.23
3619.5,1151.98 3647.25,1147.48 3675,1145.23 3702,1142.23 3729.75,1139.98
3758.25,1136.98 3783.75,1133.98 3810.75,1131.73 3837.75,1128.73 3864.75,1127.23
3892.5,1125.73 3921,1121.23 3947.25,1118.98 3975,1116.73 4002.75,1113.73
4030.5,1111.48 4058.25,1109.23 4082.25,1106.98 4110,1103.98 4137.75,1101.73
4165.5,1098.73 4191.75,1097.98 4218,1095.73 4245.75,1093.48 4272.75,1091.98
4299.75,1088.23 4326,1086.73 4353,1084.48 4380.75,1082.98 4409.25,1080.73
4436.25,1077.73 4462.5,1076.98 4490.25,1075.48 4518,1070.98 4546.5,1070.98
4575,1067.98 4603.5,1065.73 4631.25,1064.23 4658.25,1061.23 4685.25,1061.23
4713,1059.73 4741.5,1056.73 4769.25,1054.48 4797,1051.48 4824.75,1050.73
4852.5,1048.48 4878.75,1047.73
"""
GREEN = """
3462,1108.48 3489.75,1105.48 3516,1101.73 3543,1099.48 3569.25,1096.48
3595.5,1093.48 3622.5,1091.23 3650.25,1088.23 3677.25,1085.23 3704.25,1082.23
3729.75,1079.98 3756.75,1076.23 3785.25,1073.98 3813.75,1070.98 3841.5,1067.98
3867.75,1065.73 3894.75,1062.73 3922.5,1060.48 3950.25,1057.48 3976.5,1055.23
4002.75,1053.73 4030.5,1050.73 4058.25,1048.48 4084.5,1045.48 4110.75,1043.23
4137,1041.73 4163.25,1039.48 4190.25,1037.23 4219.5,1034.23 4247.25,1031.98
4274.25,1029.73 4299.75,1027.48 4328.25,1025.98 4353.75,1023.73 4380.75,1021.48
4408.5,1019.23 4434.75,1017.73 4463.25,1014.73 4490.25,1013.23 4516.5,1010.23
4543.5,1010.23 4572.75,1007.23 4599,1004.23 4626.75,1002.73 4655.25,1001.98
4683,998.23 4710.75,997.48 4739.25,995.23 4767.75,993.73 4794.75,991.48
4822.5,989.98 4848.75,988.48 4875.75,986.23
"""


def curve(data):
    p = []
    for item in data.split():
        x, y = map(F, item.split(","))
        p.append(((x-F("708.85"))*300/F("4163.85"),
                  (y-F("620.33"))*32000/F("2924.12")))
    check(all(x[0] < y[0] for x, y in zip(p, p[1:])), "ordered knots")
    check(p[0][0] < 200 < p[1][0] and p[-2][0] < 300 < p[-1][0], "coverage")
    return p


def interp(p, x):
    i = bisect_right([a for a, _ in p], x)
    a, b = p[i-1]
    c, d = p[i]
    return b + (d-b)*(x-a)/(c-a)


def cw_fit(p):
    # Ordinary least squares of inverse chi on T for the inner vertices.
    pts = [(x, 1/y) for x, y in p[1:-1]]
    n = len(pts)
    mx = sum(x for x, y in pts)/n
    my = sum(y for x, y in pts)/n
    b = sum((x-mx)*(y-my) for x, y in pts)/sum((x-mx)**2 for x, y in pts)
    return I(1/(125000*b)).sqrt(), I(mx-my/b)


def residual(p, mu, w, offset):
    A = 125000*F(mu)**2
    e = [y-A/(x+w)-offset for x, y in p]
    # For linear interpolation the convex model lies below its chord.
    h = max(b[0]-a[0] for a, b in zip(p, p[1:]))
    err = A*h*h/(4*(p[0][0]+w)**3)
    return I(min(e), max(e)+err)


def magnetism(offset=673, verbose=False):
    r, g = curve(RED), curve(GREEN)
    check([len(r), len(g)] == [52, 53], "vertex counts")
    xs = sorted({F(200), F(300)} | {x for x, _ in r[1:-1]+g[1:-1]})
    delta = [interp(r, x)-interp(g, x) for x in xs]
    inside(min(delta), "644.850", "644.851", "min delta")
    inside(max(delta), "690.103", "690.104", "max delta")
    inside(delta[-1], "672.133", "672.134", "300 K delta")
    diam = (max(delta)-min(delta))/2
    inside(diam, "22.626", "22.627", "best constant")
    mr, wr = cw_fit(r)
    mg, wg = cw_fit(g)
    inside(mr, "4.157", "4.158", "red moment")
    inside(wr, "-162.42", "-162.41", "red Weiss")
    inside(mg, "3.610", "3.611", "green moment")
    inside(wg, "-106.65", "-106.64", "green Weiss")
    fits = [residual(g, "3.6", 105, 0), residual(r, "4.155", 162, 0),
            residual(r, "3.6", 105, offset)]
    for fit, (left, right) in zip(fits, [("-4.38", "18.10"), ("-14.67", "18.31"),
                                         ("-19.28", "18.66")]):
        inside(fit, left, right, "common moment envelope")
    check(20 < F(".0051")*min(y for x, y in g+r), "relative residual")
    check(all(interp(p, F(200))-interp(p, F(300)) > 1200 for p in (r, g)), "fall")
    if verbose:
        print("S2(a) vertices (interior) red 50 green 51, chi in 1e-6 emu/mol U")
        print("  red-green range", I(min(delta), max(delta)).fmt(3),
              "minimax error", I(diam).fmt(3), "300 K", I(delta[-1]).fmt(3))
        print("  inverse fits (moment, Weiss K) red", mr.fmt(4), wr.fmt(4),
              "green", mg.fmt(4), wg.fmt(4))
        print("  residuals green, red free, red common", *(v.fmt(3) for v in fits))
    return delta[-1]


HI, LO = F(".88"), F(".65")
D = ln(HI/LO)
XMAX, X, GAMMA = F(".013"), F(".012"), F("1.1")
U = K*X/GAMMA


def graph_tc(v):
    return F(".5") + (F(v)-F("620.99"))/6960


def data_checks():
    ticks = ["1666.82", "2218.19", "3193.39", "2430.49", "3266.14"]
    centers = [graph_tc(t) for t in ticks]
    for p, target in zip(centers, (65, 73, 87, 76, 88)):
        check(abs(p - F(target, 100)) < F(".001"), "Tc centers")
    for l, h, a, b in [("1597.07", "1736.59", ".639", ".661"),
                       ("3123.62", "3263.14", ".859", ".881"),
                       ("2148.42", "2287.94", ".719", ".741"),
                       ("2360.72", "2500.24", ".749", ".771"),
                       ("3196.39", "3335.92", ".869", ".891")]:
        check(F(a) < graph_tc(l) < graph_tc(h) < F(b), "Tc whiskers")
    print("3(d) centers (K), bulk left/red/green then micro red/green")
    print(" ", *(I(v).fmt(5) for v in centers))
    moment = lambda y: F("3.2")+(F(y)-F("1772.59"))*F("1.6")/F("1771.88")
    check(moment("2774.04") > F("4.10") and moment("2270.69") < F("3.66"),
          "moment whiskers")
    for y, m in [("2829.57", "4.155"), ("2215.19", "3.6")]:
        check(abs(moment(y)-F(m)) < F(".002"), "S2 moment centers")
    for y, w in [("2220.44", "-162.2"), ("3141.62", "-105")]:
        check(abs(-80+(F(y)-F("3544.47"))*100/F("1610.60")-F(w)) < F(".05"),
              "S2 Weiss centers")
    for x, y, t2 in [("3603.75", "1279.49", ".83"), ("3768", "1275.74", ".88")]:
        check(abs((F(x)-F("19.5")-F("708.75"))*F("1.2")/F("4163.25") - F(t2))
              < F(".005"), "squared T")
        inside((F(y)-F("620.99"))*F("3.6")/F("2923.5"), ".80", ".82", "C/T scale")


def mag_budget(delta, sites=2):
    # SI constants to cgs (erg/G and erg/K), guard digits for mu_B.
    curie = F("6.02214076e23")*F(1,10**42)/(3*F("1.380649e-16"))
    m = I("9.27400","9.27402")
    inside(curie*m*m, ".125", ".1251", "Curie units")
    def m2(L, S, J):
        j = J*(J+1)
        return (1 + (j+S*(S+1)-L*(L+1))/(2*j))**2*j
    two, three = m2(5, 1, F(4)), m2(6, F(3, 2), F(9, 2))
    check((two, three) == (F(64, 5), F(144, 11)), "ionic moments")
    jump = F("4.10")**2-F("3.66")**2
    check(jump == F("3.4144") and jump > three-two, "moment contrast")
    max_jump = sites*XMAX*(three-two)
    check(max_jump < F(".00757"), "local ionic contrast")
    one = 125100*three*XMAX/300
    check(2*one < F("141.932") and 4*one < delta, "single cluster limit")
    inside(delta/one, "9.47", "9.48", "required independent sites")
    inside(delta-one*sites, "530.19", "530.21", "missing susceptibility")
    print("  ionic delta(mu^2) bounded by", I(max_jump).fmt(), "vs", I(jump).fmt(4))
    print("  independent sites/vacancy >=", I(delta/one).fmt(4),
          "excess at 300 K beyond 2 sites", I(delta-one*sites).fmt(3))


def loss_bound(hi, b, p):
    return ln(F(b)/hi)*p/(1-p)


def local(p, q):
    check(p == F(13, 500) and q == F(143, 3000), "support fractions")
    print("Supports (sites, bonds)", p, q)
    for b in (20, 100):
        margins = [loss_bound(HI, b, v) for v in (p, q)]
        need = D/ln(F(b)/LO)
        check(margins[1].h < D.l, "local exclusion")
        print("  B", b, "K: max log losses", *(y.fmt() for y in margins),
              "min fraction", need.fmt(), "site equivalents", (need/XMAX).fmt(4))
    for v, a, b in [(p, 74691, 74692), (q, 374, 375)]:
        bracket(lambda t: loss_bound(HI, t, v)-D, a, b, "B critical")
    for hi, lo, b in [(".859", ".661", 100), (".87", ".73", 20), (".88", ".76", 16)]:
        check(loss_bound(F(hi), b, q).h < ln(F(hi)/F(lo)).l, "pairing sensitivity")
    check(loss_bound(HI, 20, q).l > ln(HI/F(".76")).h, "bond exception")
    check(loss_bound(F(".859"), 100, p).h < ln(F(".859")/F(".741")).l,
          "red green bulk stress")
    check(loss_bound(F(".869"), 100, p).l > ln(F(".869")/F(".771")).h,
          "micro sensitivity")
    print("  Critical B (K), full range: sites (74691,74692) bonds (374,375)")
    # Explicit extended positive interaction example at spacing 5 (125 U).
    pair = [(0, 0, 0), (1, 0, 0)]
    halo = {tuple((r[j]+v[j]) % 5 for j in range(3)) for r in pair
            for v in product(range(-1, 2), repeat=3) if sum(map(abs, v)) <= 1}
    check(len(halo) == 12, "union of first U shells")
    f = D/ln(F(20)/LO) * 125/len(halo)
    inside(f, ".92097", ".92098", "extended example")
    print("  12 sites per 125 U, B=20, local fractional loss", f.fmt())


def rate(hi, lo, left, right, factor=1):
    d = ln(hi/lo)
    return bracket(lambda y: H(factor*y, lo)-d, left, right, "rate root")


def rates():
    print("Temperature pairs (K): log ratio; required scalar rate (K); x_min if rank 1, gamma=1.1")
    for hi, lo, left, right in [
            (".88", ".65", ".27955599", ".27955604"),
            (".87", ".73", ".17350455", ".17350460"),
            (".88", ".76", ".14937738", ".14937743"),
            (".859", ".661", ".24216251", ".24216257")]:
        a, b = F(hi), F(lo)
        g = rate(a, b, left, right)
        print(" ", hi, lo, ln(a/b).fmt(), g.fmt(), (g*GAMMA/K).fmt())
        if lo == ".65":
            req = g
    inside(req/K, ".01605373", ".01605374", "scaled requirement")
    inside(K*XMAX/req, ".809780", ".809781", "rank one gamma")
    inside(req/U, "1.47159", "1.47160", "required weight")
    print("  g*/K", (req/K).fmt(), "gamma limit rank 1", (K*XMAX/req).fmt(6),
          "required weight at .012", (req/U).fmt(6))
    check(H(K*XMAX/F(".8"), LO).l > D.h, "small gamma escape")
    check(H(K*XMAX/F(".9"), LO).h < D.l, "large gamma exclusion")
    inside(U, ".18996", ".18998", "unit scale")
    for b, left, right in [(20, ".19646590", ".19646597"),
                           (100, ".15557499", ".15557506")]:
        need = bracket(lambda g: H(g, LO)+loss_bound(HI, b, 2*XMAX)-D,
                       left, right, "mixed necessity")
        print("  B", b, "site loss + scattering: minimum mean rate", need.fmt())
    def mixed(x):
        return H(K*x/GAMMA, LO) + loss_bound(HI, 20, 2*x) - D
    xc = bracket(mixed, ".01257952", ".01257954", "mixed crossover")
    print("  rank 1 + sites B=20 crossover x", xc.fmt())
    return req


def J(s, b, u=U, w=FRACTION, divisor=3):
    return (1-w)*H(u*s, LO) + w*H(u*(s-I(b)/divisor), LO)


def phase(q):
    c = cos_pi_half(q)
    return (1-c)/2


def twosite(req, divisor=3):
    inside(FRACTION, ".60792", ".60794", "projection")
    check(H(U*F("1.4"), LO).h < D.l, "small v exclusion")
    check(J(1, 0).h < D.l and J(2, 1).l > D.h, "two channels")
    # d=-C for the lower-q edge and d=1 for the upper-q edge.
    def edge(q):
        c = cos_pi_half(q)
        return J(1+c*c, c*c)-D
    def equal(q):
        t = phase(q)
        return J(2*t, t, divisor=divisor)-D
    q0 = bracket(edge, ".4409439", ".4409444", "q low", False)
    q1 = bracket(equal, "1.4411755", "1.4411760", "q high")
    q2 = 2-q0
    a = bracket(lambda t: J(2*t, t)-D, ".81942291", ".81942300", "same phases")
    b = bracket(lambda t: J(2*t, t*(2*t-1))-D, ".78028665", ".78028674", "opposite phases")
    xc = bracket(lambda x: J(2, 1, K*x/GAMMA)-D,
                 ".00983307", ".00983309", "two-site minimum")
    xbest = req*GAMMA/(2*K)
    inside(xbest, ".00882955", ".00882956", "best rank two")
    # Necessary outer intervals for arbitrary gap overlaps of two channels.
    qgenlo = bracket(lambda q: U*(1+cos_pi_half(q)*cos_pi_half(q))-req,
                     ".5180944", ".5180950", "general low", False)
    qgenhi = bracket(lambda q: U*(1-cos_pi_half(q))-req,
                     "1.3126409", "1.3126413", "general high")
    c = FRACTION/3
    qanglo = bracket(lambda q: U*(1+(1-c)*cos_pi_half(q)*cos_pi_half(q))-req,
                     ".4414553", ".4414559", "angular low", False)
    qanghi = bracket(lambda q: U*(1-c/2)*(1-cos_pi_half(q))-req,
                     "1.4400677", "1.4400683", "angular high")
    print("Two-site spherical model (gamma=1.1, x=.012)")
    print("  U (K)", U.fmt(), "projection", FRACTION.fmt(), "loss at double resonance", J(2, 1).fmt())
    xang = req*GAMMA/(K*(2-c))
    inside(xang, ".00982503", ".00982505", "any mixture x bound")
    print("  x lower bounds general rank 2", xbest.fmt(), "spherical", xang.fmt())
    print("  x minimum balanced spherical", xc.fmt())
    print("  general two-channel necessary |q| <=", qgenlo.fmt(7), "or >=", qgenhi.fmt(7))
    print("  any parity mixture necessary |q| <=", qanglo.fmt(7), "or >=", qanghi.fmt(7))
    print("  balanced exact-fit |q| edges", q0.fmt(7), q1.fmt(7), q2.fmt(7))
    print("  sin^2(delta) opposed", b.fmt(), "same", a.fmt(),
          "same local charge magnitude", (q1/2).fmt(7))
    for t in (b, a):
        print("  |level shift| / width", (t/(1-t)).sqrt().fmt(6))
    inside(1-req/(2*U), ".26420", ".26421", "spectral ceiling")
    inside(1-b, ".21971", ".21972", "opposite spectrum")
    inside(1-a, ".18057", ".18058", "equal spectrum")
    inside(X*q1, ".01729", ".01730", "average occupation")
    inside(xc/13*100, ".0756", ".0757", "percent per Be")
    print("  spectral ceiling", (1-req/(2*U)).fmt(), "opposed", (1-b).fmt(),
          "same", (1-a).fmt(), "average shift", (X*q1).fmt())
    print("  q=1 log loss range", I(J(1, F(1, 2)).l, J(1, 0).h).fmt())
    # A concrete same-charge, weaker pair breaker at q=0.
    inside(J(1, 0), ".21282", ".21284", "opposite pi/4")
    check((J(1, 0)+loss_bound(HI, 20, 2*X)).h < D.l, "q one joint exclusion")


def controls():
    trials = [
        ("wrong Be coordinate", lambda: geometry("0"), "cage adjacency"),
        ("omit relative offset", lambda: magnetism(0), "common moment envelope"),
        ("double affected sites", lambda: mag_budget(F("672.13"), 4), "local ionic contrast"),
        ("count shared bond twice", lambda: local(2*XMAX, 4*XMAX), "support fractions"),
        ("factor two in collision rate", lambda: rate(HI, LO, ".27955599", ".27955604", 2), "rate root"),
        ("double parity interference", lambda: twosite(None, F(3, 2)), "q high"),
        ("scalarize collision spectrum", lambda: bracket(
            lambda t: H(U*(2*t-FRACTION*t/3), LO)-D,
            ".81942291", ".81942300", "Jensen shortcut"), "Jensen shortcut"),
        ("drop phase interference", lambda: bracket(
            lambda t: J(2*t, 0)-D, ".78028665", ".78028674", "missing cross term"),
         "missing cross term"),
        ("use Be fraction as x", lambda: local(F(".002"), F(11, 3000)), "support fractions"),
    ]
    for name, test, reason in trials:
        try:
            test()
        except AssertionError as exc:
            check(str(exc) == reason, "unexpected failure: " + name)
            print("  REJECT", name, "-", reason)
        else:
            raise AssertionError("mutation survived: " + name)
    print("PASS:", len(trials), "negative controls rejected")


def main():
    print("PC-008540 | Partial Result | conditional numerical certificates")
    data_checks()
    delta = magnetism(verbose=True)
    mag_budget(delta)
    sites, bonds = geometry()
    local(sites*XMAX, bonds*XMAX/3)
    req = rates()
    twosite(req)
    print("Negative controls")
    controls()
    print("PASS: conditional checks only; no experimental identification")


if __name__ == "__main__":
    main()
