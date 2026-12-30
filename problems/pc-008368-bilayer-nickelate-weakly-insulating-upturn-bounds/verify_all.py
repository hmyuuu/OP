#!/usr/bin/env python3
"""PC-008368. Replay finite certificates. No files read, no network, no solver."""
from fractions import Fraction as Q
from math import isqrt
from functools import lru_cache

# P and O: one-based numeric pair ordinal in deposition, temperature, resistivity.
# S: zero-based path vertex (initial move = 0), local X and Y offsets.
# Anchor and intermediate entries alternate, starting with an anchor.
RAW = {
    "P11": """2070 69.9763 0.62414
2023 74.9934 0.6211
1976 80.0175 0.61851
1929 85.0353 0.61646
1882 90.0481 0.61476
1835 95.0551 0.61354
1788 100.009 0.6127
1740 104.954 0.61227
1691 109.975 0.61205
1642 114.998 0.61217
1593 120.02 0.61258
1545 124.953 0.61318
1496 129.978 0.61411
1447 135.013 0.6153
1399 139.964 0.61662
1351 144.931 0.61804
1303 149.988 0.61978
1257 154.956 0.62171
1211 159.989 0.6238
1165 165.014 0.62615
1120 169.948 0.62841
1074 174.993 0.63111
1029 179.951 0.6338
983 185.006 0.63679
938 189.961 0.63977
893 194.931 0.6429
847 200.008 0.64617
802 204.996 0.64967
757 209.999 0.65295
712 215.004 0.65659
667 220.006 0.6603""",
    "P13": """2077 69.9487 0.77857
2031 74.939 0.77373
1984 80.0199 0.76947
1938 84.9832 0.76579
1891 90.0524 0.76272
1845 95.0015 0.76029
1799 99.9557 0.75844
1752 105.001 0.75684
1704 110.011 0.75559
1656 115.078 0.75475
1609 120.04 0.7544
1562 125.006 0.7542
1515 129.976 0.75444
1467 135.059 0.75478
1420 140.047 0.75566
1373 145.032 0.7566
1326 150.011 0.75783
1279 155.001 0.75935
1232 159.998 0.76102
1185 164.978 0.76271
1138 169.988 0.76496
1091 174.998 0.76723
1044 180.02 0.76988
997 185.048 0.77228
951 189.975 0.77506
905 194.92 0.77798
858 199.958 0.78102
811 204.96 0.78436
764 209.974 0.78743
718 214.935 0.79072
672 219.983 0.79451""",
    "S38": """3250 -218.431 -9.658
3247 -218.237 -10.194
3246 -218.099 -10.188
3241 -217.447 -11.053
3239 -216.989 -11.456
3214 -216.428 -12.347
3207 -215.9 -12.785
3202 -215.417 -12.827
3197 -214.845 -13.569
3192 -214.213 -14.292
3188 -213.677 -14.586
3184 -213.102 -14.982
3180 -212.512 -15.619
3177 -212.047 -15.799
3174 -211.569 -15.79
3168 -210.491 -16.609
3162 -209.307 -17.417
3157 -208.248 -17.735
3152 -207.075 -18.55
3145 -205.328 -19.298
3139 -203.787 -19.883
3132 -202.049 -20.226
3125 -200.382 -20.395
3120 -199.233 -20.927
3115 -198.138 -21.274
3101 -195.369 -21.764
3086 -192.749 -22.289
3068 -189.974 -22.289
3047 -187.103 -22.962
3025 -184.369 -23.173
3001 -181.654 -23.362
2975 -178.94 -23.522
2945 -176.127 -23.634
2914 -173.336 -23.623
2881 -170.569 -23.714
2846 -167.791 -24.079
2810 -165.08 -23.914
2732 -159.569 -23.703
2648 -154.007 -23.342
2559 -148.451 -23.162
2467 -142.936 -22.801
2372 -137.393 -22.234
2275 -131.904 -21.717
2176 -126.389 -21.657
2075 -120.838 -20.849
1973 -115.32 -20.282
1870 -109.818 -19.685""",
    "O06": """150 39.3804 1.30095
148 44.9481 1.27633
143 50.5461 1.2576
141 53.499 1.2455
137 59.4023 1.23123
134 63.2069 1.22156
131 69.8203 1.21172
127 73.8893 1.20627
124 78.6878 1.20058
120 84.1552 1.1975
114 89.9492 1.19503
110 95.6044 1.19436
104 100.317 1.1948
99 104.941 1.19644
95 110.179 1.19802
89 114.697 1.20088
84 119.527 1.20534
81 124.376 1.20806
74 129.602 1.21291
69 134.144 1.21916
65 139.853 1.22362
58 145.079 1.23043
53 150.386 1.23792
49 154.911 1.24212
43 159.597 1.24868
38 165.427 1.25685
33 169.831 1.26203
28 174.453 1.2683
24 179.443 1.27526
18 184.897 1.28135
12 189.954 1.28934""",
    "O10": """151 39.9271 2.19582
146 45.0383 2.14475
144 50.4324 2.10193
139 55.5307 2.06179
137 60.529 2.03309
132 66.3139 2.00029
130 71.3826 1.98001
126 75.9115 1.96357
123 79.5687 1.94941
120 84.7016 1.93816
114 90.2221 1.92472
110 94.8016 1.91505
105 99.7266 1.90882
100 104.622 1.90317
96 109.499 1.89865
90 114.349 1.89595
84 119.815 1.89369
80 125.654 1.89289
74 130.23 1.89295
68 135.503 1.89407
65 140.273 1.8949
59 144.889 1.89645
53 149.882 1.89916
50 154.623 1.90083
43 160.002 1.9036
38 165.3 1.90704
33 170.312 1.90919
27 175.445 1.912
23 179.824 1.91423
18 184.317 1.91629
12 189.74 1.91841""",
    "P07": """2047 69.9506 0.15211
1563 119.996 0.17146
651 220.023 0.23717""",
    "P09": """2101 70.0212 0.32804
1640 119.958 0.33688
711 220 0.39526""",
}

# Columns a b u s p [nu]. All input decimals denote rational numbers.
PARAMS = {
    "P11": {
        "H": "0.3550508 0.1593874 0.4887288 66.4528752 1.4789105",
        "W": "0.5119128 0.1484689 0.2623041 23.7267892 1.8837303",
        "I": "0.4025877 0.1338467 0.9504875 68.0121108 1.5635857 0.9674558",
    },
    "P13": {
        "H": "0.1716168 0.2872364 0.9157276 103.5468095 1.0759794",
        "W": "0.6075339 0.1869587 0.2856644 35.3490591 1.7855876",
        "I": "0.4609757 0.1823057 1.0533379 76.1809657 1.3179259 1.1761043",
    },
    "S38": {
        "H": "0.1637644 0.0311134 0.1039737 14.8089571 1.6378205",
        "W": "0.1853812 0.0321167 0.4071616 3.3320527 1.9980901",
        "I": "0.1825817 0.0250663 0.4120471 12.0401061 1.9999993 0.9671862",
    },
    "O06": {
        "H": "0.4540789 0.4743577 1.736871 27.1482219 1",
        "W": "0.7063886 0.5837506 0.4601053 40.1189308 1.6998389",
        "I": "0.9592311 0.3135463 0.4064879 51.2607937 1 2.5566592",
    },
    "O10": {
        "H": "0.8998475 0.437184 4.2317835 10.976575 1.000397",
        "W": "1.0112155 0.907955 0.3720945 39.3874732 1.5611108",
        "I": "1.720802 0.1797001 0.3809099 50.2304418 1.0002674 2.7012178",
    },
}



def check(ok, why):
    if not ok:
        raise AssertionError(why)


class Box:
    """Closed rational intervals, rounded outward only where specified."""
    def __init__(self, a, b=None):
        self.l = Q(a)
        self.h = self.l if b is None else Q(b)
        check(self.l <= self.h, "empty interval")

    def __add__(self, other):
        y = box(other)
        return Box(self.l+y.l, self.h+y.h)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.h, -self.l)

    def __sub__(self, other):
        return self + (-box(other))

    def __rsub__(self, other):
        return box(other) + (-self)

    def __mul__(self, other):
        y = box(other)
        v = (self.l*y.l, self.h*y.l, self.l*y.h, self.h*y.h)
        return Box(min(v), max(v))

    __rmul__ = __mul__

    def inverse(self):
        check(self.l*self.h > 0, "division through zero")
        return Box(1/self.h, 1/self.l)

    def __truediv__(self, other):
        return self * box(other).inverse()

    def __rtruediv__(self, other):
        return box(other) * self.inverse()

    def absmax(self):
        return max(abs(self.l), abs(self.h))


def box(x):
    return x if isinstance(x, Box) else Box(x)


DEN = 10**20


def compact(x):
    a = box(x)
    return Box(Q((a.l*DEN)//1, DEN), Q(-((-a.h*DEN)//1), DEN))


def sqrt(x):
    a = box(x)
    check(a.l >= 0, "negative radicand")
    return Box(Q(isqrt((a.l*DEN*DEN)//1), DEN),
               Q(isqrt((a.h*DEN*DEN)//1)+1, DEN))


def atan_inv(n):
    # Alternating terms through negative term, then one positive remainder bound.
    s = sum(Q((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(20))
    return Box(s, s+Q(1, 41*n**41))


PI = compact(16*atan_inv(5)-4*atan_inv(239))
A2 = 3*PI*PI/4
KAPPA = Q("0.193")
RK = Q("6.62607015e-34") / Q("1.602176634e-19")**2
CONV = PI * RK * Q("6.2") / 10000  # pi times dimensionless sheet G = CONV / rho
COUNT = 6 * 10000 * PI / (Q("6.2") * 2 * RK)


def log_reduced(x):
    check(1 <= x <= 2, "log range")
    t = (x-1)/(x+1)
    v = t
    s = Q(0)
    for k in range(21):
        s += 2*v/(2*k+1)
        v *= t*t
    return compact(Box(s, s+2*v/(43*(1-t*t))))


LN2 = log_reduced(Q(2))


@lru_cache(maxsize=4096)
def log_point(x):
    check(x > 0, "log domain")
    k = x.numerator.bit_length()-x.denominator.bit_length()
    if x < Q(2)**k:
        k -= 1
    return compact(log_reduced(x/Q(2)**k) + k*LN2)


def log(x):
    x = box(x)
    return Box(log_point(x.l).l, log_point(x.h).h)


def exp_point(x):
    if x < 0:
        return compact(exp_point(-x).inverse())
    n = 0
    while x > Q(1, 2):
        n += 1
        x /= 2
    s = v = Q(1)
    for k in range(1, 21):
        v *= x/k
        s += v
    a = compact(Box(s, s+2*v*x/21))
    for _ in range(n):
        a = compact(a*a)
    return a


def exp(x):
    x = box(x)
    return Box(exp_point(x.l).l, exp_point(x.h).h)


def floor_str(x, places=5):
    # Round down even on negative numbers.
    v = (box(x).l * 10**places)//1
    a, b = divmod(abs(v), 10**places)
    return ("-" if v < 0 else "") + str(a) + "." + str(b).zfill(places)


def ceiling(x):
    return -((-x)//1)


def kernel_bound(limit=KAPPA):
    # With u=s/a >=0 the ratio is bounded by the value at a_min.
    # For u>=1 use (1+3/4a)/(2a*sqrt(8)). Else enclose every cell.
    a = sqrt(A2)
    check(((1+3/(4*a))/(2*a*sqrt(8))).h < limit, "tail curvature")
    check((1/(2*a)).h < limit, "negative argument curvature")
    peak = Q(0)
    for j in range(1000):
        u = Box(Q(j, 1000), Q(j+1, 1000))
        f = 1+u*u
        h = (1+3*u/(2*a*f))/(2*a*f*sqrt(f))
        peak = max(peak, h.h)
    check(peak < limit, "curvature cap")
    return peak


def decode(name, source):
    rows = []
    prev = None
    for line in source.splitlines():
        i, x, y = map(Q, line.split())
        check(prev is None or i < prev, "ordinal order")
        prev = i
        if name == "S38":
            x = 200*(x+Q("560.3339")-Q("340.0043"))/Q("221.0641")
            y = (y+Q("141.1026")-Q("50.3269"))/(2*Q("163.9696"))
        check(x > 0 and y > 0 and (not rows or x > rows[-1][0]), "data order")
        rows.append((x, y))
    check(len(rows) == (47 if name == "S38" else 31 if name in PARAMS else 3),
          "wrong sample count")
    return rows


def predict(m, params, t, top, flip=False):
    a, b, u, s, p, *rest = params
    check(min(params) > 0 and 1 <= p <= 2, "profile domain")
    B = a + b*exp(p*log(t/top))
    if m == "H":
        sign = -1 if flip else 1
        z = log(t/s)
        H = (1-sign*z/sqrt(z*z+A2))/2
        return B+u*H
    if m == "W":
        sign = -1 if flip else 1
        g = 1/B - sign*u*log((top*top+s*s)/(t*t+s*s))/2
        check(g.l > 0, "conductance pole")
        return 1/g
    check(m == "I" and len(rest) == 1, "proxy domain")
    return B*(1+u/(1+exp(rest[0]*log(t/s))))


def profile(name, rows, m, params, flip=False):
    top = rows[-1][0]
    cap = {"P11": (150, 260), "P13": (150, 350), "S38": (3700, 5900),
           "O06": (2000, 2700), "O10": (2200, 2600)}[name]
    if m == "W":
        a, b, u, s, p = params
        lo = rows[0][0]
        peak_product = (a+b)*u*log((top*top+s*s)/(lo*lo+s*s))/2
        check(peak_product.h < 1, "conductance pole in window")
    residual = [(predict(m, params, t, top, flip)/r-1).absmax() for t, r in rows]
    maxppm = tuple(ceiling(max(residual[j::2])*10**6) for j in (0, 1))
    check(all(x <= b for x, b in zip(maxppm, cap)), "profile error "+name+"/"+m)
    return maxppm


def neighborhood(x, delta):
    return Box(x-delta, x+delta)


def low_turn(rows, e=Q(".0015"), dt=Q(".03")):
    (a, r), (b, s), (c, t) = [rows[i] for i in (0, 8, 20)]
    lmin = log((b-dt)/(a+dt))
    hmax = log((c+dt)/(b-dt))
    check(min(r-s, s-t) > 2*e, "turn point order")
    dr = (s-t-2*e)/hmax - (r-s+2*e)/lmin
    dg = (1/(t+e)-1/(s-e))/hmax - (1/(s-e)-1/(r+e))/lmin
    check(dr.l > Q(".0002") and (CONV*dg).l > Q("1.98"), "uncut logs")
    return dr, CONV*dg


# x y z (indices in RAW), rho radius, hard gap in kelvin,
# strict lower limits F_soft, A_pair, A_chord, C_chord; nominal temperatures.
TESTS = {
    "P11": (0, 8, 30, ".001", 90, ".068 .121 .317 7.84"),
    "P13": (0, 10, 30, ".001", 100, ".099 .224 .459 7.53"),
    "S38": (8, 20, 42, ".001", 8, ".114 .086 .083 15.96"),
    "O06": (0, 8, 22, ".006", 60, ".186 .700 .972 6.05"),
    "O10": (0, 8, 22, ".010", 60, ".296 1.800 2.117 4.72"),
}


def pair(x, y, r, s, gap):
    # r is a lower endpoint, s an upper endpoint.
    ell = log(y/x)
    U = exp(3*ell/(2*PI))
    hard = (exp(gap/x)+3)/(exp(gap/y)+3)
    check(hard.l > U.h, "hard population test")
    check(r > s, "upturn lost")
    fraction = (r/s-1)/(U-1)
    amplitude = (r-s)*sqrt(ell*ell+4*A2)/ell
    return fraction, amplitude, hard/U


def chord(x, y, z, r, s, t):
    # One adverse corner for both chord inequalities.
    w = (z*z-y*y)/(z*z-x*x)
    L = w*log(y/x)-(1-w)*log(z/y)
    check(L.l > 0, "chord order")
    R = w*r+(1-w)*t-s
    J = (1/s-w/r-(1-w)/t)/L
    return R/(KAPPA*L), CONV*J, R/2


def test_row(rows, test, noisy=True):
    i, j, k, es, gap, limits = test
    (x, r), (y, s), (z, t) = [rows[n] for n in (i, j, k)]
    e = Q(es) if noisy else Q(0)
    f, b, margin = pair(x, y, r-e, s+e, gap)
    a, c, _ = chord(x, y, z, r-e, s+e, t-e)
    check(all(box(q).l > v for q, v in zip((f, b, a, c), map(Q, limits.split()))),
          "budget too small")
    # Mixed allowance C<=6, D_m / g_intrinsic,m <=1/5.
    mixed = (c-6)/CONV * (Q(4, 5)*(s-e))**2/KAPPA
    return f, b, a, c, COUNT*a, max(Q(0), mixed.l), margin


def rung_max(delta, even):
    # Projected pair. even = <(S1+S2)^2>, in hbar^2 units.
    check(0 <= delta <= 1 and 0 <= even <= 2*(1-delta), "rung observables")
    return min(2*delta, 2*(1-delta), 4*even/3, 8*(1-delta)-4*even)


def rung_check(d, w, p):
    triplet = (w-Q(3, 4)*p)/2
    singlet = 1-d-p/2-triplet
    empty = d-p/2
    check(min(empty, p, singlet, triplet) >= 0, "negative sector probability")
    check(empty+p+singlet+triplet == 1 and 2*empty+p == 2*d and
          Q(3, 4)*p+2*triplet == w, "sector identity")


def inventory(data, count=COUNT):
    print("Conditional six equivalent bilayers | q_pair q_chord q_cap")
    for name, test in TESTS.items():
        xsr = Q(".075" if name.startswith("P") else ".38" if name=="S38" else ".21")
        _, b, a, *_ = test_row(data[name], test)
        q, p = count*b, count*a
        cap = 1/(2-xsr)
        detail = ""
        if name.startswith("O"):
            check(p.l > cap, "anneal chord inventory")
            if name == "O10":
                check(q.l > cap, "anneal pair inventory")
            i, j, k = test[:3]
            (x,r), (y,s), (z,t) = [data[name][n] for n in (i,j,k)]
            ell = log(y/x)
            M = ell/sqrt(ell*ell+4*A2)
            w = (z*z-y*y)/(z*z-x*x)
            L = w*ell-(1-w)*log(z/y)
            radius_p = (r-s-M*cap/count)/2
            radius_c = (w*r+(1-w)*t-s-KAPPA*L*cap/count)/2
            detail = "exclusion radii pair/chord " + floor_str(radius_p, 7)+" "+floor_str(radius_c, 7)
        else:
            q0 = max(q.l, p.l)
            check(q0 < cap, "unexpected empty range")
            dmin = q0*(1-xsr)/(2*(1-q0))
            check(dmin > Q({"P11":".106", "P13":".171", "S38":".0166"}[name]),
                  "hole requirement")
            detail = "delta_min >= " + floor_str(dmin, 7)
        print(name, floor_str(q, 6), floor_str(p, 6), floor_str(cap, 6), detail)
    for i in range(21):
        d = Q(i, 20)
        for j in range(21):
            w = (1-d)*Q(j, 10)
            for p in (Q(0), rung_max(d, w)):
                rung_check(d, w, p)
    print("Projected rung endpoints verified on 441 rational (delta, W+) pairs")


def rejects(label, fn, expected):
    try:
        fn()
    except AssertionError as exc:
        check(expected in str(exc), "unexpected failure "+str(exc))
        print("REJECT", label, "-", str(exc))
        return
    raise AssertionError("negative control survived "+label)


def main():
    data = {k: decode(k, v) for k, v in RAW.items()}
    print("PC-008368 | Partial Result | rational interval replay")
    print("Embedded observations", sum(map(len, data.values())), "(conditional on transcription)")
    print("Curvature enclosure < %d / 1000000 < 0.193" % (kernel_bound()*10**6//1+1))
    print("Reference 6.2 nm. Conversion pi*R_K*d/10000 and N=6 unitary factor",
          floor_str(CONV, 7), floor_str(COUNT, 7))
    print("Profiles | upper max relative ppm (anchor, intermediate)")
    for name, fits in PARAMS.items():
        row = []
        for m, s in fits.items():
            v = list(map(Q, s.split()))
            fit, other = profile(name, data[name], m, v)
            row.append("%s %d/%d" % (m, fit, other))
        print(name, " | ".join(row), "| C_fit(W) >=", floor_str(CONV*Q(fits["W"].split()[2])))
    print("S38 slope increase lower bounds Delta_r and pi*Delta_g at radius .0015, dt .03")
    print(*(floor_str(v, 8) for v in low_turn(data["S38"])))
    print("Nominal T. All following decimal lower bounds rounded toward -infinity.")
    print("trace | F_soft A_pair A_chord C_chord q_chord A_mix(6,.2) hard_ratio/U")
    for name, test in TESTS.items():
        for noisy in (False, True):
            v = test_row(data[name], test, noisy)
            print(name, "box " if noisy else "base", *(floor_str(a, 6) for a in v))
    print("Excess over background, critical uniform radius pair/chord, A_chord at +/-1% per ordinate")
    for name, (i, j, k, *_) in TESTS.items():
        (x,r), (y,s), (z,t) = [data[name][n] for n in (i,j,k)]
        _, _, radius = chord(x,y,z,r,s,t)
        large, _, _ = chord(x,y,z,r*Q(".99"),s*Q("1.01"),t*Q(".99"))
        check(large.l > 0, "relative stress test")
        print(name, floor_str((r-s)/2,7), floor_str(radius,7), floor_str(large,6))
    print("P07/P09 signed chord diagnostics A, C, critical common absolute radius")
    for name in ("P07", "P09"):
        out = chord(*[v for col in zip(*data[name]) for v in col])
        print(name, *(floor_str(a, 7) for a in out))
    sr = data["S38"]
    f, a, ratio = pair(sr[0][0], sr[10][0], sr[0][1]-Q(".001"), sr[10][1]+Q(".001"), 3)
    check(f.l > Q(".067") and a.l > Q(".057"), "cold pair")
    print("S38 cold pair (3 K) F_soft A_pair hard_ratio/U", *(floor_str(v, 6) for v in (f, a, ratio)))
    f, a, ratio = pair(neighborhood(sr[0][0], Q(".03")), neighborhood(sr[10][0], Q(".03")),
                       sr[0][1]-Q(".001"), sr[10][1]+Q(".001"), 3)
    check(ratio.l > Q("1.001"), "cold gap calibration")
    print("S38 cold pair with dt .03 and dr .001", *(floor_str(v, 6) for v in (f, a, ratio)))
    # Independent temperature perturbations, on top of the stated S38 ordinate box.
    (x, r), (y, s), (z, t) = [sr[i] for i in (8, 20, 42)]
    x, y, z = [neighborhood(q, Q(".03")) for q in (x, y, z)]
    e = Q(".001")
    a, c, _ = chord(x, y, z, r-e, s+e, t-e)
    check(a.l > Q(".078") and c.l > 15, "vertex calibration")
    print("S38 with dt .03 and dr .001, A_chord C_chord", floor_str(a), floor_str(c))
    inventory(data)
    print("Negative controls")
    p13, p11 = data["P13"], data["P11"]
    def pars(key, m):
        return list(map(Q, PARAMS[key][m].split()))
    rejects("narrow curvature cap", lambda: kernel_bound(Q(".191")), "curvature cap")
    rejects("reverse magnetic log", lambda: profile("P13", p13, "H", pars("P13","H"), True), "profile error")
    rejects("reverse interference", lambda: profile("S38", sr, "W", pars("S38","W"), True), "profile error")
    rejects("swap pressures", lambda: profile("P11", p11, "I", pars("P13","I")), "profile error")
    rejects("wrong oxygen cycle", lambda: profile("O10", data["O10"], "H", pars("O06","H")), "profile error")
    wrong_gap = (*TESTS["P13"][:4], 50, TESTS["P13"][-1])
    rejects("pretend 50 K is hard", lambda: test_row(p13, wrong_gap), "hard population")
    perturbed = sr.copy()
    perturbed[8] = (sr[8][0], sr[8][1]-Q(".002"))
    rejects("move 5 K vertex", lambda: low_turn(perturbed), "uncut logs")
    false_bound = (*TESTS["P11"][:5], ".068 .121 .400 7.84")
    rejects("inflate lower limit", lambda: test_row(p11, false_bound), "budget too small")
    rejects("overfill rung", lambda: rung_check(Q(1, 4), Q(1, 8), Q(1, 4)), "negative sector")
    print("PASS | 15 profile witnesses, 5 budget rows, controls and 9 rejected mutations")
    print("No check of source authenticity, error model or microscopic identification.")


if __name__ == "__main__":
    main()
