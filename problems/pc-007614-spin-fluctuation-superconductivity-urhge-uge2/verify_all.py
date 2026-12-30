"""PC-007614. Offline interval certificate. Python >=3.8, standard library."""
from fractions import Fraction as Q
from math import isqrt

# Rational endpoints, outward rounding after each interval operation.
D = 10**22


def down(x):
    return Q((x*D)//1, D)


def up(x):
    return -down(-x)


class I:
    def __init__(self, lo, hi=None):
        if isinstance(lo, I):
            self.lo, self.hi = lo.lo, lo.hi
            return
        if isinstance(lo, float) or isinstance(hi, float):
            raise TypeError("no binary float inputs")
        self.lo = down(Q(lo))
        self.hi = up(Q(lo if hi is None else hi))
        if self.lo > self.hi:
            raise ValueError("inverted endpoints")

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, y):
        y = I(y)
        return I(self.lo+y.lo, self.hi+y.hi)

    __radd__ = __add__

    def __sub__(self, y):
        return self + (-I(y))

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        y = I(y)
        vals = [a*b for a in (self.lo, self.hi) for b in (y.lo, y.hi)]
        return I(min(vals), max(vals))

    __rmul__ = __mul__

    def __truediv__(self, y):
        y = I(y)
        if y.lo <= 0 <= y.hi:
            raise ZeroDivisionError
        return self * I(1/y.hi, 1/y.lo)

    def __rtruediv__(self, y):
        return I(y)/self

    def __lt__(self, y):
        return self.hi < I(y).lo

    def __gt__(self, y):
        return self.lo > I(y).hi

    def show(self, n=5):
        base = 10**n

        def fmt(k):
            return ("-" if k < 0 else "") + str(abs(k)//base) + "." + str(abs(k)%base).zfill(n)
        return "["+fmt((self.lo*base)//1)+","+fmt(-((-self.hi*base)//1))+"]"


def root(x):
    x = I(x)
    if x.lo < 0:
        raise ValueError("negative radicand")
    if not x.hi:
        return I(0)
    return I(Q(isqrt((x.lo*D*D)//1), D), Q(isqrt((x.hi*D*D)//1)+1, D))


def basic_log(t):
    # log(t) = 2 atanh(u). Geometric tail after powers 1,3,...,49.
    if not 1 <= t <= 2:
        raise ValueError("log reduction")
    u = (t-1)/(t+1)
    p, a = u, Q(0)
    for j in range(25):
        a += 2*p/(2*j+1)
        p *= u*u
    return I(a, a+2*p/(51*(1-u*u)))


LN2 = basic_log(Q(2))


def log_point(t):
    if t <= 0:
        raise ValueError("log domain")
    k = 0
    while t < 1:
        t *= 2
        k -= 1
    while t > 2:
        t /= 2
        k += 1
    return basic_log(t)+k*LN2


def log(x):
    x = I(x)
    return I(log_point(x.lo).lo, log_point(x.hi).hi)


def exp_point(t):
    if t < 0:
        return 1/exp_point(-t)
    k = 0
    while 2*t > 1:
        t /= 2
        k += 1
    p = a = Q(1)
    for j in range(1, 22):
        p = p*t/j
        a += p
    # First omitted term p*t/22. Subsequent ratios are below 1/2.
    v = I(a, a+2*p*t/22)
    for _ in range(k):
        v *= v
    return v


def exp(x):
    x = I(x)
    return I(exp_point(x.lo).lo, exp_point(x.hi).hi)


def row(seq, n=5):
    return " ".join(I(x).show(n) for x in seq)


class Rejected(Exception):
    pass


def require(test, why):
    if not test:
        raise Rejected(why)


# Figure 8, cond-mat/0412311. x center and y extrema in pre-CTM units.
# For circles: y center in second column, fixed half-height below.
GEO = (
    (("1837.16","5848.89","5895.84"), ("1905.71","5798.14","5845.09"),
     ("1979.29","5847.63","5894.57"), ("2033.85","5861.58","5908.52")),
    (("1832.08","5902.77"), ("1960.26","5929.41"), ("2045.90","5948.44")),
    (("1832.09","6319.51","6353.7678"), ("1880.31","6320.78","6355.0339"),
     ("1964.07","6329.66","6363.9139"), ("2007.21","6319.51","6353.7678"),
     ("2045.91","6286.53","6320.7761")),
    (("1837.16","6415.91","6462.85"), ("1885.36","6447.63","6494.57"),
     ("1964.07","6436.21","6483.15"), ("2014.82","6445.09","6492.03"),
     ("2052.88","6440.01","6486.95"))
)
P = ("0.95", "1.15", "1.20", "1.30")
TC = (I(0,".05"), I(".30",".40"), I(".65",".75"), I(".50",".60"))
LN10 = log(10)


def pressures(mutation, emit):
    rates, full = [], []
    dropped, symbols = [], []
    emit("UGe2  GPa   n   mean R    whole-marker range (s^-1 K^-1)")
    for i, group in enumerate(GEO):
        centers, boxes = [], []
        for datum in group:
            x, y, *rest = map(I, datum)
            temp = exp(LN10*(x-I("1885.36"))/I("497.44"))
            require(I(".76") < temp < I("2.25"), "temperature window")
            if rest:
                yl, yh = y, rest[0]
            else:
                yl, yh = y-I("18.41"), y+I("18.41")
            if mutation == "move square" and i == 2:
                yh += 80
            centers.append((yl+yh)/2)
            boxes.append(I(yl.lo-3, yh.hi+3))
        def rate(y):
            return exp(LN10*(y-I("6564.34"))/I("776.34"))
        avg = sum(centers)/len(centers)
        for y, z in zip(centers, boxes):
            # Disturb the geometric mean by deleting one point, or by
            # changing every plotted position within its graphic envelope.
            shift = LN10*(avg-y)/((len(centers)-1)*I("776.34"))
            dropped.append(max(-shift.lo,shift.hi))
            motion = LN10*(z-y)/I("776.34")
            symbols.append(max(-motion.lo,motion.hi))
        rates.append(rate(avg))
        full.append(rate(I(min(z.lo for z in boxes), max(z.hi for z in boxes))))
        emit(P[i], len(group), rates[-1].show(7), full[-1].show())
    require(full[2] < full[3], "right flank marker order")
    require(full[1] < full[2], "left flank marker order")
    require(full[3]/full[2] > I("1.14"), "marker margin")
    emit("right/peak full range", (full[3]/full[2]).show())
    require(max(dropped) < Q(".05") and max(symbols) < Q(".08"), "graphic stress")
    emit("max |log shift| deletion and symbol bounds",row([max(dropped), max(symbols)],7))
    for x, band in zip(rates, ((".12473",".12475"),(".15096",".15098"),
                               (".50250",".50252"),(".73479",".73481"))):
        require(I(band[0]) < x < I(band[1]), "rate calibration")
    return rates


def bound(r, e, b, B, t):
    # Supremum for the first three pressures. proof.md derives endpoint rule.
    v = exp(e)
    u, s = r[0]/v-b, r[1]*v-b
    ends = (r[2]/v-b, r[2]*v-b)
    require(u > 0 and s > u and s < ends[0], "ordered signal rates")
    f = [(s/u-1)/(1-s/w)*(log(t[2].hi/t[1].lo)+B*log(w/s)) for w in ends]
    return I(max(x.lo for x in f), max(x.hi for x in f))


def test_shape(r, mutation, emit):
    t = list(TC)
    if mutation == "raise censor":
        t[0] = I(0,".16")
    if mutation == "swap transitions":
        t[2], t[3] = t[3], t[2]
    require(t[1] < t[2] and t[2] > t[3], "dome order")
    limit = log(t[1].lo/t[0].hi)
    B = I(3)/2 if mutation != "rapid cutoff" else I(5)
    emit("required log rise >=", limit.show(7))
    for e, blo, bhi, slope, floor in (
            ("0",".06372",".06374","4.19",".1324"),
            (".05",".02985",".02987","2.32",".0807"),
            (".08",".00955",".00957","1.71",".0585")):
        e = I(e)
        m = bound(r,e,I(0),B,t)
        low = t[1].lo*exp(-m)
        require(m < limit, "rise obstruction")
        require(low > I(floor), "censor floor")
        require(bound(r,e,I(0),I(slope),t) < limit, "cutoff slope")
        require(bound(r,e,I(blo),B,t) < limit < bound(r,e,I(bhi),B,t),
                "background bracket")
        emit("log error",e.show(2),"M",m.show(7),"T0 floor K",low.show(7),
             "B >",slope,"b threshold",blo,bhi)
    require(bound(r,I(".094"),0,B,t) < limit < bound(r,I(".095"),0,B,t),
            "stress threshold")
    emit("log error crossing in (0.094,0.095)")
    for e, temp, goal in (("0",(".35",".70",".55"),"1.398"),
                          (".08",(".40",".65",".60"),"1.119")):
        v = exp(I(e))
        s, w, h = r[1]/v, r[2]*v, r[3]/v
        a, c, d = map(I,temp)
        q = (1-w/h)/(w/s-1)
        cut = c/d*exp(q*log(c/a))
        require(cut > I(goal), "right cutoff")
        emit("right cutoff minimum", e, cut.show(7))
    # Conditional longitudinal test given central transition temperatures.
    p = log(I(".7")/I(".55"))/log(2)
    high = p*log(I("1.5")/I(".35"))/log(I("1.5")/I(".55"))
    require(p > I(".347") and high < I(".505"), "longitudinal contrast")
    emit("echo contrast limits for Omega >= 1.5 K",row([p,high],7))
    gain = (I("1.55")/I("1.27"))*(I("1.55")/I("1.27"))
    require(I("1.48") < gain < I("1.50"), "site sensitivity")
    emit("Ge2/possible-Ge1 excess rate factor under equal field noise",gain.show(6))


def damping(r, emit):
    # Bounds for the continuum of damping laws in section 4.
    x, y = log(r[1]/r[0]), log(r[2]/r[1])
    L, limit = log(I("2.5")), log(6)
    ymin = y-2*I(".122")
    require(ymin > I(".958") and exp(I(".958"))-1-I(".958") > 2*L/3,
            "continuum domain")
    require(x > I(".122") and 2*(2*I(".122")-x) < limit, "endpoint domain")
    emit("paramagnon: alpha max, M at 0, T0 floor at 0, log-error crossing")
    for alpha, lo, hi in (("1",".1219",".1220"), ("1.25",".0790",".0791"),
                          ("1.5",".0489",".0490"), ("1.75",".0265",".0266"),
                          ("2",".0091",".0092")):
        a = I(alpha)
        def ceiling(e):
            X = x+2*I(e)
            return ((exp(a*X)-1)/(1-exp(-a*y))*(L+(1+a/2)*y)
                    -(I(1)/4+1/(2*a))*X)
        m = ceiling(0)
        require(m < limit and ceiling(lo) < limit < ceiling(hi), "damping threshold")
        emit(alpha, row([m,I(".30")*exp(-m)],7),lo,hi)


def witness(rates, mutation, emit):
    b = I(".1") if mutation != "omit background" else I(0)
    K, c, omega = I(".02"), I(".36"), I(1100)
    emit("UGe2 conditional witness   r   L   G   F   cutoff K   Tc K")
    states = []
    for p, rate, band in zip(P, rates, TC):
        z = K/(rate-b)
        h = root(1+4*z)
        r = (h-1)/2
        L = log((h+1)/(h-1))/2
        G = h*L-1
        if mutation == "s wave":
            G = L
        require(G > 0 and (h*L-G).lo <= 1 <= (h*L-G).hi, "odd projection")
        F = (c+L)/G
        cutoff = omega*r*root(r)
        pred = cutoff*exp(-F)
        require(band.lo < pred < band.hi, "witness transition")
        emit(p, row((r,L,G,F,cutoff,pred),6))
        states.append((r,cutoff))
    chi = states[2][0]/states[3][0]
    energy = states[3][1]/states[2][1]
    signal = (rates[3]-b)/(rates[2]-b)
    require(chi > I("1.55") and energy < I(".52") and signal > I("1.57"),
            "witness pressure signatures")
    emit("1.30/1.20 susceptibility, cutoff, signal",row([chi,energy,signal],7))
    def shifted(scale):
        h = root(1+4*K/(rates[1]*scale-b))
        r = (h-1)/2
        L = log((h+1)/(h-1))/2
        return omega*r*root(r)*exp(-(c+L)/(h*L-1))
    minus, plus = shifted(I(".95")), shifted(I("1.05"))
    require(minus < TC[1] < plus, "background sensitivity")
    emit("1.15 GPa fixed parameters, rates x0.95 and x1.05",row([minus,plus],7))


# URhGe. Figure 10 of 1503.04520. Bottom of square, top and base of triangle.
RH = (
    ("4","1634.78","2510.91","2480.55"),
    ("6","1693.72","2506.45","2476.08"),
    ("8","1753.56","2576.11","2545.74"),
    ("9","1805.36","2696.68","2666.31"),
    ("10","1853.59","2638.63","2608.26"),
    ("11","1974.16","2766.34","2735.98"),
    ("11.5","2047.39","2916.38","2886.02"),
    ("12","2104.55","2893.16","2862.80")
)
# Rough graphical readouts in sample 1a. Ordered as RH followed by 13.3,14.2 T.
SETS = (
    (I(1), ".190", "2.54 2.54 2.67 2.73 2.79 2.99 3.09 3.29 3.94 3.27"),
    (I("13.7")/13, ".265", "2.53 2.56 2.69 2.78 2.88 3.12 3.32 3.57 3.94 3.27")
)


def urhge(mutation, emit):
    H, X, W = [], [], []
    emit("URhGe NMR   H T   X   W   (W in ms^-1 K^-1)")
    for h, sq, top, base in RH:
        H.append(I(h))
        x = (I(sq)+I("15.1836")-I("1215.04"))/I("552.39")
        echo = ((I(top)+2*I(base))/3-I("2463.62"))/I("308.57")
        w = echo/I("1.55")-x/2000
        require(x > 0 and w > 0, "signal sign")
        X.append(x)
        W.append(w)
        emit(h, row([x,w],6))
    # Ratio, including full triangle heights, +/-1 plotting unit and temperature.
    ea = (I("2766.34")+1-I("2463.62"))/I("308.57")
    eb = (I("2886.02")-1-I("2463.62"))/I("308.57")
    rho = (ea/I("1.5"))/(eb/I("1.6")-I("1.6")/2000)
    require((I(RH[6][1])+I("30.37")+1-I("1215.04"))/I("552.39") < I("1.6"),
            "square upper limit")
    if mutation == "exchange echoes":
        rho = W[6]/W[5]
    require(W[5]/W[6] < rho < I(".771") and X[6] < I("1.6"), "echo ordering")
    k = H[6]/H[5]
    Omin = I(".24")*I(".24")*11/(I("2.2")*I("1.16"))
    Omax = I(".26")*I(".26")*(H[6]*SETS[1][0])/(I("1.8")*I(".97"))
    a, b = I(".08"), I(".31")
    U = root(k+(b*b-k*a*a)/(a*a+Omin))
    V = root(b*b+Omax)
    ratio = 1+log(U)/log(I("1.5")/V)
    ceiling = V*exp(rho*log(U)/(1-rho))
    fraction = (1-1/ratio)/(1-rho)
    require(U < I("1.182") and V < I(".753"), "orbital limits")
    require(ceiling < I("1.32") and fraction < I(".85"), "echo cutoff")
    emit("rho U V coupling-ratio cutoff-ceiling fraction-ceiling",
         row([rho,U,V,ratio,ceiling,fraction],7))
    elasticity = log(ratio)/log(1/rho)
    require(elasticity < I(".83") and ratio*rho < I(".96"), "conversion limits")
    emit("pure echo max power and max high/low gain",row([elasticity,ratio*rho],7))
    for scale, anchor, vals in SETS:
        fields = [s*scale for s in H]+[I("13.3"),I("14.2")]
        mass2 = [I(w)/I("2.93") for w in vals.split()]
        t0 = I(".25")
        cost = [t0*t0*h/(2*m) for h,m in zip(fields,mass2)]
        if mutation == "neglect orbital":
            cost = [I(0)]*len(cost)
        y = root(I(anchor)*I(anchor)+cost[6])
        emit("scale",scale.show(6),"anchor intrinsic K",y.show(6))
        emit("H(T)",row(fields,3))
        for name, rates in (("X",X),("W",W)):
            C = log(y/t0)/(1/rates[0]-1/rates[6])
            cutoff = t0*exp(C/rates[0])
            require(C > 0, "forward calibration")
            out = []
            for s, o in zip(rates+[rates[-1]]*2, cost):
                u = cutoff*exp(-C/s)
                q = u*u-o
                out.append(root(I(max(0,q.lo),max(0,q.hi))))
            require(out[6].lo <= Q(anchor) <= out[6].hi, "anchor")
            if name == "X":
                require(out[5].hi < Q(".001") and out[7] > I(".29"),
                        "X forward pattern")
            else:
                require(out[3] > I(".16") and out[4].hi < Q(".001")
                        and cutoff < I(".70"), "W forward pattern")
            emit(name,"C",C.show(6),"cutoff K",cutoff.show(6))
            emit("Tc(K)",row(out,5))
            req = []
            for i, value in ((8,I(".330")),(9,I(".072"))):
                target = root(cost[i]+value*value)
                require(target < cutoff, "inverse field domain")
                req.append(C/log(cutoff/target)/rates[-1])
            if name == "W":
                require(req[0] > 1 and req[1] > 1, "echo continuation")
            else:
                require(req[0] < 1 and req[1] < 1, "X continuation")
            emit("required/last signal at peak and high edge",row(req,6))


def run(mutation="", emit=print):
    r = pressures(mutation, emit)
    test_shape(r, mutation, emit)
    damping(r,emit)
    witness(r, mutation, emit)
    urhge(mutation, emit)


def main():
    print("PC-007614 | conditional numerical checks | rational intervals")
    run()
    mutations = (("move square","right flank marker order"),
                 ("swap transitions","dome order"),
                 ("raise censor","rise obstruction"),
                 ("rapid cutoff","rise obstruction"),
                 ("omit background","witness transition"),
                 ("s wave","odd projection"),
                 ("exchange echoes","echo ordering"),
                 ("neglect orbital","forward calibration"))
    for name, expected in mutations:
        try:
            run(name, lambda *args: None)
        except Rejected as exc:
            if str(exc) != expected:
                raise
            print("REJECTED", name, "|", exc)
        else:
            raise RuntimeError("surviving mutation "+name)
    print("PASS | 8/8 mutations rejected | no raw data or microscopic validation")


if __name__ == "__main__":
    main()
