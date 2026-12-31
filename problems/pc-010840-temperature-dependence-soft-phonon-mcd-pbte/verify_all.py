#!/usr/bin/env python3
"""Offline checks for PC-10840. No file reads, network or optional packages.
All inputs below are decimal rationals. The theorems and the drawn-curve
facts are checked in exact rational arithmetic. The exact response (9) is
evaluated in IEEE double precision from its partial fractions; those lines
are labeled "float" and are numerical diagnostics, not certificates.
Revision 2: for the two jointly adjusted realizations of (9) supplied by
the reviewer, the ten chord-rule contrasts, their RMS error and the 25 K
off-line ratios are enclosed in exact rational intervals. The poles are
enclosed by Rouche's theorem, the residues by ball arithmetic, and the
logarithms and arctangents by series with explicit tail bounds.
"""
import cmath
from fractions import Fraction as F
from math import cos, isqrt, pi

# (K, x3, y3, x2, y2) in PDF points from top left, error-bar midpoints.
MARKS = (
    ( 12, "352.77693", "254.44433", "362.06130", "252.43650"),
    ( 25, "356.61503", "251.07982", "366.09430", "249.85861"),
    ( 75, "371.37710", "284.46570", "381.60580", "238.51590"),
    (100, "378.75813", "287.72130", "389.36150", "233.36010"),
    (125, "386.13923", "299.69214", "397.11723", "226.65750"),
    (150, "393.52020", "304.02220", "404.87303", "223.04850"),
    (175, "400.90120", "303.95343", "412.62873", "218.92380"),
    (200, "408.28233", "312.18330", "420.38440", "214.79921"),
    (225, "415.66330", "310.07403", "428.14020", "210.67450"),
    (250, "423.04430", "319.32850", "435.89590", "207.06550"),
)
# Fig. 3a. Origin ordinate in points and polyline offsets in millipoints.
# Offsets are (outward, upward) from first vertex. Include first point
# beyond the integration band to permit exact linear interpolation.
LINES = {
    (25, "R"): ("139.24141", """
        0,0 1833,7660 3056,13749 4278,21393 5500,30987 6723,41342 7334,44029 7945,39211
        8556,19572 9167,-8320 9778,-28651 10389,-40126 11001,-46537 11612,-50310
        12223,-52656 12834,-54185 13445,-55219 14056,-55944 15279,-56852 16501,-57377
        18334,-57853 22001,-58479 31168,-59826 35446,-60185 40946,-60384 66614,-60823
        86171,-60614 96338,-60593
        """),
    (25, "L"): ("150.65651", """
        0,0 1222,6052 2445,10597 3056,12282 3667,13493 4278,14105 4889,13924 5500,12693
        6111,10124 6723,6005 7334,366 9778,-26403 10389,-31379 11001,-35362 11612,-38492
        12223,-40932 12834,-42831 13445,-44313 14056,-45476 15279,-47125 16501,-48186
        17723,-48894 19556,-49579 22001,-50139 25057,-50587 29335,-50973 33613,-51123
        39113,-51063 50725,-50873 63559,-50783 80671,-50417 101449,-50321
        """),
    (125, "R"): ("199.12592", """
        0,0 4278,737 9778,1618 11612,2113 13445,2875 14667,3614 15890,4615 17112,5961
        18334,7741 19556,10025 20779,12814 22612,17688 26890,29458 28112,32372 29335,34763
        29946,35650 30557,36248 31168,36483 31779,36280 32390,35578 33002,34350 33613,32620
        34835,28048 36668,20590 37891,16465 39113,13279 40335,10898 41558,9128 42780,7798
        44002,6779 45836,5643 47669,4808 50114,3962 53780,2984 58058,2083 62336,1421
        66614,999 72726,661 84949,17 91060,-226 96338,-229
        """),
    (125, "L"): ("199.38850", """
        0,0 4278,655 7334,1321 9778,2046 12223,3025 14056,3994 15890,5246 17112,6290
        18334,7553 19556,9091 20779,10968 22001,13239 23223,15926 25057,20598 27501,27000
        28724,29512 29335,30383 29946,30902 30557,31003 31168,30640 31779,29798 32390,28509
        33613,24943 36057,17073 37280,13936 38502,11471 39724,9563 40946,8074 42169,6889
        44002,5496 45836,4400 48280,3220 50725,2263 53169,1503 55614,939 58669,492 61725,270
        66614,181 75170,73 80671,-273 87393,-695 92282,-744 99005,-538
        """),
    (250, "R"): ("200.88720", """
        0,0 18334,482 22612,925 26890,1622 32390,2764 37280,3980 40335,4976 42780,6017
        45224,7324 51336,10945 53169,11612 54391,11849 55614,11922 57447,11764 59281,11376
        62947,10290 78837,5363 82504,4489 86171,3877 89838,3499 94727,3252
        """),
    (250, "L"): ("200.61610", """
        0,0 11612,498 17112,929 22612,1582 28724,2526 33613,3491 37280,4461 40335,5506
        44002,7017 48280,8776 50725,9531 52558,9906 54391,10100 56225,10116 58669,9883
        61114,9405 64170,8557 78226,4231 82504,3314 86171,2735 90449,2296 95338,2053
        """),
}
# Fig. 3a dashed 0 T paths at 250 K, strokes 34 (R panel) and 15 (L panel),
# same offset convention. R stops at the panel edge; L continues.
ZERO_FIELD_250 = {
    "R": ("200.76522", """
        0,0 13445,396 19556,781 25057,1327 29335,1934 33002,2670 36057,3528 38502,4429
        40946,5544 44002,7185 48891,9827 50725,10596 52558,11146 54391,11437 56225,11459
        58058,11231 60503,10631 64781,9222 69059,7891 73948,6645 86171,3861 89838,3305
        93504,2974 96338,2848
        """),
    "L": ("200.76522", """
        0,0 13445,396 19556,781 25057,1327 29335,1934 33002,2670 36057,3528 38502,4429
        40946,5544 44002,7185 48891,9827 50725,10596 52558,11146 54391,11437 56225,11459
        58058,11231 60503,10631 64781,9222 69059,7891 73948,6645 86171,3861 89838,3305
        93504,2974 97782,2819 102672,2864 108172,3137 118561,3773 122228,3645 123438,3556
        """),
}
# Fig. 3a stroke width of all six 9 T paths, and points per kS/cm.
STROKE, PT_PER_KS = F("1.5"), F("16.03614")
# Fig. 2d lower panel, error bars of Gamma_TO, page 2 strokes 194-202:
# (K, x, lower end y, length) in points. The 225 K point is not plotted.
WIDTHS = (
    ( 12, "356.22343", "305.38", ".206"),
    ( 25, "360.6908", "303.9106", ".319"),
    ( 75, "377.8731", "296.46803", ".326"),
    (100, "386.4642", "293.5642", ".276"),
    (125, "395.05543", "289.9286", ".389"),
    (150, "403.6465", "285.9748", ".262"),
    (175, "412.2377", "281.58033", ".384"),
    (200, "420.8288", "274.0039", ".776"),
    (250, "438.0111", "264.0903", "2.053"),
)


class Rejected(Exception):
    pass


def check(ok, name):
    if not ok:
        raise Rejected(name)


def dec(x, places=6):
    """Exact rational rounding, ties away from zero. Display only."""
    n = int(abs(x) * 10**places + F(1, 2))
    unit = 10**places
    return ("-" if x < 0 else "") + str(n // unit) + "." + str(n % unit).zfill(places)


def root_box(q):
    n = isqrt(q.numerator * 10**16 // q.denominator)
    a, b = F(n, 10**8), F(n + 1, 10**8)
    check(a*a <= q < b*b, "root enclosure")
    return "[" + dec(a, 8) + "," + dec(b, 8) + ")"


def markers(rows):
    data = {}
    for t, x3, y3, x2, y2 in rows:
        u = (F(x3) - F("349.234")) * 250 / F("73.8103")
        v = 75 + (F(x2) - F("381.6058")) * 175 / F("54.2901")
        check(max(abs(u-t), abs(v-t)) < F(".002"), "temperature registration")
        d = (F("336.174") - F(y3)) / F("307.338")
        f = F(".5") + (F("252.7458") - F(y2)) / F("105.59075")
        check(0 < d < 1 and F(".5") < f < 1, "marker range")
        data[t] = f, d
    check(tuple(data) == (12, 25, 75, 100, 125, 150, 175, 200, 225, 250), "temperatures")
    return data


def polyline(record):
    origin, pairs = record
    pts = []
    for pair in pairs.split():
        dx, dy = map(int, pair.split(","))
        x = F(".5") + (F(dx, 1000) - F("1.4667")) * F(".3") / F("37.5485")
        y = (F("201.34761") - F(origin) + F(dy, 1000)) / F("16.03614")
        check(not pts or pts[-1][0] < x, "ordered vertices")
        pts.append((x, y))
    return pts


def moments(pts, a, b):
    """Integrals against 1 and x for a clipped continuous linear spline."""
    area = first = covered = F(0)
    for (x, y), (u, v) in zip(pts, pts[1:]):
        l, h = max(a, x), min(b, u)
        if l >= h:
            continue
        yl, yh = (y+(v-y)*(j-x)/(u-x) for j in (l, h))
        area += (h-l)*(yl+yh)/2
        first += (h-l)*((2*l+h)*yl+(l+2*h)*yh)/6
        covered += h-l
    check(covered == b-a > 0, "full window coverage")
    return area, first


def window(lines, t, a, b):
    (r, p), (l, q) = (moments(polyline(lines[t, s]), a, b) for s in "RL")
    return r, l, p-q-a*(r-l), b*(r-l)-(p-q)


def ramp(lines, t, a, b, g, threshold, many, report):
    r, l, up, down = window(lines, t, a, b)
    interval = b-a
    if many:
        m_up = m_down = r+l
        k_up = k_down = 2
    else:
        # Affine upper tangent to 1-a/x on I.
        h = F(".80")
        j, k = 1-2*a/h, a/(h*h)
        check(j+k*a == (1-a/h)**2, "nonnegative tangent")
        xr, xl = (moments(polyline(lines[t, s]), a, b)[1] for s in "RL")
        m_up, m_down = max(r+j*l+k*xl, l+j*r+k*xr), max(r, l)
        k_up, k_down = 1+j+k*(a+b)/2, 1
    ep = (up-2*g*m_up)/(interval**2+2*k_up*g*interval)
    em = (down-2*g*m_down)/(interval**2+2*k_down*g*interval)
    eps = min(ep, em)
    check(eps > threshold, "ramp certificate")
    if report:
        print("ramp", t, "mixture" if many else "single", "R L up down eps+ eps-",
              *(dec(x, 8) for x in (r, l, up, down, ep, em)))
    return eps


def spectra(lines, data, g=F(".020"), report=False):
    for t, center in [(25, ".27312"), (125, ".10298"), (250, ".01779")]:
        r, l, _, _ = window(lines, t, F(".5"), F("1.24"))
        d = (r-l)/(r+l)
        check(abs(d-F(center)) < F(".00001"), "displayed areas")
        if t == 250:
            check(data[t][1]-d > F(".036"), "peak and window distinction")
        if report:
            print("window", t, "R L D", dec(r), dec(l), dec(d))
    flank = ramp(lines, 25, F(".60"), F(".90"), g, F(".0407"), False, report)
    ramp(lines, 25, F(".60"), F(".90"), g, F(".0354"), True, report)
    ramp(lines, 125, F(".49"), F("1.24"), g, F(".0092"), False, report)
    # Second 25 K window includes the peak.
    ramp(lines, 25, F(".49"), F("1.24"), g, F(".0187"), False, report)
    r, l, _, _ = window(lines, 250, F(".60"), F(".70"))
    diff = 10*(r-l)
    check(F("-.0521") < diff < F("-.052") and -diff/2 > F(".026"),
          "low-side sign")
    if report:
        print("250 K low-side mean R-L", dec(diff, 8), "eps bound", dec(-diff/2, 8))
    return flank, diff


def full_area(data, g=F(".020"), floor=F(".4"), report=False):
    # Fig. 3c 50 K, nominal 9 T point. This sets context only.
    field = (F("509.4242")-F("484.9848"))*20/F("54.3097")
    split = (F("330.4424")-F("305.8738"))*F(".04")/F("61.8548")
    check(abs(field-9) < F(".001") and F(".0158") < split < F(".016"),
          "splitting reference")
    if report:
        print("50 K reference splitting", dec(split), "| test gyro cap", dec(g))
    upper_sq = g*g/(4*floor*floor+g*g)
    lo = min(d for f, d in data.values()) - F(".011")
    check(lo > F(".043") and upper_sq < F(".025")**2 < lo**2,
          "full area bound")
    if report:
        print("full-area |D| upper", root_box(upper_sq), "marker floor", dec(lo))


def contrast(x):
    return 2*x/(1+x*x)


def vertex_bounds(data, margin=F(".011"), report=False):
    # Undo a contrast of unknown sign and magnitude at most .025.
    b = F(".025")
    cold = data[25][1] - margin
    hot = data[250][1] + margin
    low, high = (cold-b)/(1-b*cold), (hot+b)/(1+b*hot)
    u, v = F(".123"), F(".0455")
    check(data[250][1]-margin > b and low > contrast(u) and
          high < contrast(v) and u/v > F("2.70"), "vertex variation")
    if report:
        print("conditional amplitude u25 > 0.123 and 0 < u250 < 0.0455")


def carrier(f, t, A, scale, offset, c, d):
    # z=f/c+i*y. H=1/(1-z^2). Z_s=1+p*(z+s*d)*H.
    x, y, p = f/c, (t+offset)/scale, A*f/d
    U, V = 1-x*x+y*y, 2*x*y
    h, j = U/(U*U+V*V), V/(U*U+V*V)
    strengths = []
    for s in (1, -1):
        re = 1+p*((x+s*d)*h-y*j)
        im = p*((x+s*d)*j+y*h)
        strengths.append(re*re-im*im)
    r, l = strengths
    check(min(r, l) > 0 and 0 < p < F(".5"), "residue regime")
    # Independent real expansion of the same contrast.
    mean = 1+2*p*(x*h-y*j)+p*p*((1+d*d)*(h*h-j*j)-h)
    halfdiff = 2*p*d*(h+p*(x*(h*h-j*j)-2*y*h*j))
    check(2*mean == r+l and 2*halfdiff == r-l, "complex residue identity")
    return (r-l)/(r+l)


def fits(data, A=F(".35"), scale=F(90), offset=F(30), soft=F(".035085"),
         report=False):
    c, d = F("3.75"), F(".72")
    avg = sum(m for v, m in data.values()) / len(data)
    errors = [[], [], []]
    if report:
        print("K   f0        D         soft      carrier")
    for t, (f, m) in data.items():
        s = contrast(soft/(f*f))
        k = carrier(f, t, A, scale, offset, c, d)
        if report:
            print(str(t).rjust(3), *(dec(q) for q in (f, m, s, k)))
        for seq, z in zip(errors, (avg, s, k)):
            seq.append(abs(z-m))
    bounds = [(".0726", ".0727"), (".0142", ".0143"), (".0115", ".0116")]
    for seq, (a, b), label in zip(errors, bounds, ("constant", "soft", "carrier")):
        mse = sum(q*q for q in seq)/len(seq)
        check(F(a)**2 < mse < F(b)**2, label+" residuals")
        if report:
            print(label, "RMSE", root_box(mse), "max", dec(max(seq), 8))
    check(max(errors[2]) < F(".017"), "maximum carrier residual")
    for t, sign in [(25, 1), (250, -1)]:
        f, m = data[t]
        check(sign*(m-contrast(F(".0353")/f**2)) > F(".026"), "soft minimax")
    check(A*c/d > 1, "sign-test mass and charge regime")


def density(data, cap=F(".5"), report=False):
    d = F(".72")
    def factors(x):
        k = 1-x*x
        b = x/k
        w = (d*d+x*x)/(k*k)
        h = 1/(4*(1+d*d)*(1-x*x/k))
        check(1-2*cap*b-cap*cap*h > 0 and cap*b < 1, "density denominators")
        return ((1-cap*b)/(1+2*cap*b+cap*cap*w),
                (1+cap*b)/(1-2*cap*b-cap*cap*h))
    f, m = data[25]
    v, n = data[250]
    check(m-F(".0105") > F(".266") and n+F(".0101") < F(".065")
          and f < F(".53") and F(".93") < v < F(".9375"), "density input box")
    check(f/F("3.75") < F(".15") and v/F("3.75") < F(".25"), "detuning")
    low, high = factors(F(".25"))[0], factors(F(".15"))[1]
    ratio = F(266, 65)*F(93, 53)*F(15, 16)*low/high
    check(ratio > F("3.044"), "density ratio")
    if report:
        print("density n25/n250 >", dec(F(ratio*10**6//1, 10**6)))


def sign_bounds(c=F("2.5"), f=F(".89"), x=F(".7"), report=False):
    check(c > f > x > 0, "sign regime")
    k = f*f/x-x
    X = x*x/k
    U = c*c-x*x
    lam = c*c/U
    check(X < F("1.14") and lam < F("1.09") and x/(2*k) < 1,
          "phase bounds")
    check((x+X)**2+lam*X**2 < c*c-F("1.48") and lam*X**2 < U
          and (lam-1)*X < F(".60"), "carrier half-plane")
    if report:
        print("sign test Xmax lambda_max Re-denominator upper",
              dec(X), dec(lam), dec((x+X)**2+lam*X**2-c*c))


def drawn_scale(lines, zero, flank, diff, report=False):
    """Sizes of the two drawn-curve tests in Fig. 3a points."""
    low_pt, flank_pt = -diff*PT_PER_KS, flank*PT_PER_KS
    check(low_pt < STROKE and flank_pt < STROKE, "sub-stroke tests")
    # A passive response has Re sigma >= 0 in every circular channel.
    x, y = min(polyline(lines[25, "L"]), key=lambda p: p[1])
    check(F("-.027") < y < diff/2 < 0, "negative drawn conductivity")
    (o1, p1), (o2, p2) = zero["R"], zero["L"]
    shared = p1.split()[:-1]
    check(o1 == o2 and len(shared) == 23 and p2.split()[:23] == shared,
          "zero-field identity")
    tops = {}
    for t in (25, 250):
        tops[t] = [max(polyline(lines[t, s]), key=lambda p: p[1])[0] for s in "RL"]
    check(tops[25][0]-tops[25][1] > F(".024") and tops[250][0] < tops[250][1],
          "peak vertices")
    if report:
        print("drawn scale", dec(PT_PER_KS, 5), "pt per kS/cm | 9 T stroke width",
              dec(STROKE, 1), "pt")
        print("250 K low-side |mean R-L|", dec(low_pt, 3), "pt | 25 K flank eps",
              dec(flank_pt, 3), "pt")
        print("25 K drawn L minimum", dec(y), "kS/cm at", dec(x, 4), "THz")
        print("0 T 250 K R and L paths: 23 shared vertices identical")
        print("highest vertices 25 K R L", dec(tops[25][0]), dec(tops[25][1]),
              "| 250 K R L", dec(tops[250][0]), dec(tops[250][1]))


def linewidths(rows, report=False):
    """Gamma_TO of Fig. 2d (lower panel) in THz; 225 K by linear interpolation."""
    out = {}
    for t, x, y, length in rows:
        u = 10 + (F(x) - F("355.5361")) * 240 / F("82.475")
        check(abs(u - t) < F(".002"), "linewidth registration")
        out[t] = (F("313.674") - F(y) + F(length)/2) / F("214.223")
    out[225] = (out[200] + out[250]) / 2
    if report:
        print("Gamma_TO", " ".join(str(t)+":"+dec(out[t]) for t in sorted(out)))
    return out


# ---- float diagnostics of the exact response (9) ----
C_CYC, D_ELL = F("3.75"), F(".72")
AR = F(".35") * C_CYC / D_ELL       # product a*r fixed by Eq. (11)


def padd(p, q):
    n = max(len(p), len(q))
    return [(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(n)]


def pmul(p, q):
    out = [0j] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i + j] += x * y
    return out


def peval(p, x):
    acc = 0j
    for co in reversed(p):
        acc = acc * x + co
    return acc


def roots(p):
    """Durand-Kerner iteration and three Newton steps for a complex polynomial."""
    mon = [x / p[-1] for x in p]
    zs = [(0.4 + 0.9j) ** i for i in range(len(p) - 1)]
    for _ in range(500):
        new = []
        for i, z in enumerate(zs):
            den = 1 + 0j
            for j, w in enumerate(zs):
                if i != j:
                    den *= z - w
            new.append(z - peval(mon, z) / den)
        step = max(abs(x - y) for x, y in zip(new, zs))
        zs = new
        if step < 1e-15:
            break
    dp = [i * p[i] for i in range(1, len(p))]
    for _ in range(3):
        zs = [z - peval(p, z) / peval(dp, z) for z in zs]
    scale = max(abs(x) for x in p) * max(1, max(abs(z) for z in zs)) ** (len(p) - 1)
    check(all(abs(peval(p, z)) < 1e-12 * scale for z in zs), "root residual")
    return zs


class Rational:
    """Proper N/Q with simple poles; absorption is Re(i N/Q) = -Im(N/Q)."""
    def __init__(self, num, den):
        self.num, self.den = num, den
        self.poles = roots(den)
        dq = [i * den[i] for i in range(1, len(den))]
        self.res = [peval(num, z) / peval(dq, z) for z in self.poles]
        # Causality: every pole lies in the lower half-plane.
        check(all(z.imag < 0 for z in self.poles), "pole half-plane")

    def absorb(self, x):
        return -(peval(self.num, x) / peval(self.den, x)).imag

    def area(self, lo, hi):
        # Each nu - z has constant nonzero imaginary part on [lo, hi], so the
        # principal logarithm is continuous along the path.
        return -sum(rho * (cmath.log(hi - z) - cmath.log(lo - z))
                    for z, rho in zip(self.poles, self.res)).imag

    def chord(self, lo, hi):
        return self.area(lo, hi) - (hi - lo) * (self.absorb(lo) + self.absorb(hi)) / 2

    def half_line(self):
        # Integral over (0, inf). The log of the cutoff has a real
        # coefficient, sum of residues = lim nu N/Q, so it drops out.
        total = sum(self.res)
        check(abs(total.imag) < 1e-9 * abs(total), "real residue sum")
        return sum(rho * cmath.log(-z) for z, rho in zip(self.poles, self.res)).imag

    def peak(self, lo, hi, n=400):
        return max(self.absorb(lo + (hi - lo) * i / n) for i in range(n + 1))


def response(s, a, r, fb, k, g, c, d):
    """Eq. (9) times its denominators: sigma_s/(iF) = N/Q."""
    E = [-fb * fb + 0j, 1j * k, 1 + 0j]          # nu*D_p
    W = [-g * g - c * c + 0j, 2j * g, 1 + 0j]    # z^2 - c^2
    Z = [1j * g + s * d * c, 1 + 0j]             # z + s d c
    den = padd(pmul(E, W), [0, 0, 0] + [-a * a * x for x in Z])
    num = padd(pmul([0j, 1 + 0j], W),
               pmul([-r * r * fb * fb + 0j, 1j * r * r * k, r * r - 2 * a * r + 0j], Z))
    return num, den


def direct9(x, s, a, r, fb, k, g, c, d):
    z = x + 1j * g
    cs = (z + s * d * c) / (z * z - c * c)
    dp = x - fb * fb / x + 1j * k
    return r * r * cs + (1 - a * r * x * cs) ** 2 / (dp - a * a * x * x * cs)


def legendre(n=40):
    xs, ws = [], []
    for i in range(1, n + 1):
        x = cos(pi * (i - .25) / (n + .5))
        for _ in range(100):
            p0, p1 = 1.0, x
            for j in range(2, n + 1):
                p0, p1 = p1, ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
            dp = n * (x * p1 - p0) / (x * x - 1)
            x -= p1 / dp
            if abs(p1 / dp) < 1e-16:
                break
        xs.append(x)
        ws.append(2 / ((1 - x * x) * dp * dp))
    return xs, ws


def quad(fun, lo, hi, panels=64):
    xs, ws = legendre()
    tot = 0.0
    for j in range(panels):
        a, b = lo + (hi - lo) * j / panels, lo + (hi - lo) * (j + 1) / panels
        m, h = (a + b) / 2, (b - a) / 2
        tot += h * sum(w * fun(m + h * x) for x, w in zip(xs, ws))
    return tot


def model(data, widths, a, t):
    """Both helicities of (9) at temperature t, with f_b=f and kappa=Gamma_TO."""
    c, d = float(C_CYC), float(D_ELL)
    f, k = float(data[t][0]), float(widths[t])
    g, r = float(C_CYC * (t + 30) / 90), float(AR / a)
    pair = [Rational(*response(s, float(a), r, f, k, g, c, d)) for s in (1, -1)]
    return pair, f, k, g, r


def contrast_of(pair, f, k, rule, m):
    if rule == "chord":
        S = [L.chord(f - m * k, f + m * k) for L in pair]
    elif rule == "pole":
        S = []
        for L in pair:
            j = min(range(4), key=lambda i: abs(L.poles[i] - complex(f, -k / 2)))
            S.append(pi * L.res[j].real)
    else:
        S = [L.half_line() for L in pair]
    return (S[0] - S[1]) / (S[0] + S[1])


def float_rms(values, data):
    errs = [abs(v - float(data[t][1])) for v, t in zip(values, sorted(data))]
    return (sum(e * e for e in errs) / len(errs)) ** .5, max(errs)


def full_area_part(pair, a, f, k, g, r):
    """Positive-frequency area of (9) minus its first term r^2 C_s."""
    c, d = float(C_CYC), float(D_ELL)
    out = []
    for L, s in zip(pair, (1, -1)):
        carrier = Rational([r * r * (1j * g + s * d * c), r * r + 0j],
                           [-g * g - c * c + 0j, 2j * g, 1 + 0j])
        out.append(L.half_line() - carrier.half_line())
    return (out[0] - out[1]) / (out[0] + out[1])


def exact_fit(data, widths, a=F(1, 5), m=2, rule="chord", report=False):
    temps = sorted(data)
    models = [model(data, widths, a, t) for t in temps]
    for t, (pair, f, k, g, r) in zip(temps, models):
        if t in (25, 250):
            # Independent evaluations: Eq. (9) as written, and quadrature.
            for L, s in zip(pair, (1, -1)):
                for x in (.31, .71, 1.13):
                    v = direct9(x, s, float(a), r, f, k, g, float(C_CYC), float(D_ELL))
                    check(abs(peval(L.num, x) / peval(L.den, x) - v) < 1e-10 * abs(v),
                          "Schur form of (9)")
                lo, hi = f - 2 * k, f + 2 * k
                check(abs(L.area(lo, hi) - quad(L.absorb, lo, hi)) < 1e-10,
                      "partial fractions vs quadrature")
                exact = (1 + r * r - 2 * float(a) * r) / (1 - float(a) ** 2)
                check(abs(sum(L.res) - exact) < 1e-10 * exact, "residue sum")

    def series(name, mm=2):
        if name == "full":
            return [full_area_part(p, a, f, k, g, r) for p, f, k, g, r in models]
        return [contrast_of(p, f, k, name, mm) for p, f, k, g, r in models]
    primary = series(rule, m)
    rms, worst = float_rms(primary, data)
    check(.0114 < rms < .0116 and worst < .021, "exact chord residuals")
    rules = {name: series(name) for name in ("chord", "pole", "full")}
    stats = {name: float_rms(v, data) for name, v in rules.items()}
    check(.0115 < stats["pole"][0] < .0116 and stats["full"][0] > .1,
          "area-rule dependence")
    if report:
        print("float | exact (9): a 1/5 r", dec(AR / a), "c 3.75 d 0.72",
              "gamma c(T+30)/90 f_b f kappa Gamma_TO")
        print("K   (9)chord  (9)pole   (9)full")
        for t, x, y, z in zip(temps, rules["chord"], rules["pole"], rules["full"]):
            print(str(t).rjust(3), "%.6f %.6f %.6f" % (x, y, z))
        for name, label in (("chord", "chord f+-2kappa"), ("pole", "exact pole"),
                            ("full", "full positive-frequency")):
            print("float | (9)", label, "RMSE %.6f max %.6f" % stats[name])
        for mm in (1, 3, 5):
            print("float | (9) chord f+-%dkappa RMSE %.6f max %.6f"
                  % ((mm,) + float_rms(series("chord", mm), data)))
        print("float | checks: poles below axis, residue sums, (9) as written, quadrature")


def theorem4_instance(data, widths, lines, a=F(1, 5), fb=None, report=False):
    """Theorem 4 hypotheses for the 250 K realization, then the predicted sign."""
    f250 = data[250][0] if fb is None else fb
    r, k, g = AR / a, widths[250], C_CYC * (250 + 30) / 90
    check(0 < a < 1 and r >= 1 and 0 < D_ELL <= 1 and C_CYC >= F("2.5")
          and f250 >= F(".89") and k >= 0 and g >= 0, "sign hypotheses")
    c, d = float(C_CYC), float(D_ELL)
    pair = [Rational(*response(s, float(a), float(r), float(f250), float(k), float(g), c, d))
            for s in (1, -1)]
    grid = [.6 + .001 * i for i in range(101)]
    low = min(pair[0].absorb(x) - pair[1].absorb(x) for x in grid)
    check(low > 0, "Theorem 4 instance")
    top = max(y for x, y in polyline(lines[250, "R"]))
    drawn_peak = float(top)
    r6, l6, _, _ = window(lines, 250, F(".6"), F(".7"))
    f, kk, dd = float(data[250][0]), float(k), float(data[250][1])

    def scaled(rr, ll):
        mean = (rr.area(.6, .7) - ll.area(.6, .7)) / .1
        return mean / rr.peak(f - 2 * kk, f + 2 * kk) * drawn_peak
    carrier = scaled(*pair)
    split = float((F("330.4424") - F("305.8738")) * F(".04") / F("61.8548"))
    vertex = []
    for delta in (0.0, split):
        osc = [Rational([0j, amp + 0j], [-f0 * f0 + 0j, 1j * kk, 1 + 0j])
               for amp, f0 in ((1 + dd, f - delta / 2), (1 - dd, f + delta / 2))]
        check(min(osc[0].absorb(x) - osc[1].absorb(x) for x in grid) > 0,
              "vertex low-side sign")
        vertex.append(scaled(*osc))
    if report:
        print("Theorem 4 hypotheses hold at 250 K: a 1/5 r", dec(r), "d 0.72 c 3.75",
              "f_b", dec(f250), "kappa", dec(k), "gamma", dec(g))
        print("float | 250 K min(P_R-P_L) on 0.60-0.70 THz in units of F: %.6f" % low)
        print("float | 250 K mean R-L on 0.60-0.70 THz, model scaled to drawn R peak",
              dec(top), "kS/cm:")
        print("float |   carrier (9) %+.5f | equal-width vertex, split 0 %+.5f,"
              " split 50 K %+.5f | drawn %s kS/cm" % (carrier, vertex[0], vertex[1],
                                                      dec(10 * (r6 - l6), 5)))


def vertex_swap(data, widths, lines):
    """Negative control: L stronger than R in the equal-width vertex picture."""
    f, kk, dd = float(data[250][0]), float(widths[250]), float(data[250][1])
    osc = [Rational([0j, amp + 0j], [-f * f + 0j, 1j * kk, 1 + 0j]) for amp in (1 - dd, 1 + dd)]
    grid = [.6 + .001 * i for i in range(101)]
    check(min(osc[0].absorb(x) - osc[1].absorb(x) for x in grid) > 0, "vertex low-side sign")


def background_scan(data, widths, lines, inflate=1, report=False):
    """Trade-off between the contrast fit and the drawn off-resonance level."""
    drawn = []
    for s in "RL":
        pts = polyline(lines[25, s])
        off = moments(pts, F("1.10"), F("1.24"))[0] / F(".14") * inflate
        drawn.append(off / max(y for x, y in pts))
    rows = []
    for j in range(1, 10):
        a = F(j, 10)
        vals = []
        for t in sorted(data):
            pair, f, k, g, r = model(data, widths, a, t)
            vals.append(contrast_of(pair, f, k, "chord", 2))
            if t == 25:
                ratio = [L.area(1.10, 1.24) / .14 / L.peak(f - 2 * k, f + 2 * k) for L in pair]
        rows.append((a, float_rms(vals, data)[0], ratio))
        if j == 2:
            pts = polyline(lines[25, "R"])
            top = max(y for x, y in pts)
            level = ratio[0] * float(top)
            mean = moments(pts, F("1.10"), F("1.24"))[0] / F(".14")
    good = [row for row in rows if row[1] <= .015]
    near = [row for row in rows if row[2][0] <= 1.1 * float(drawn[0])]
    check(good and near and
          all(rr >= 12 * float(drawn[0]) and ll >= 36 * float(drawn[1]) for a, e, (rr, ll) in good)
          and all(e >= .044 for a, e, ratio in near), "carrier background trade-off")
    if report:
        print("drawn 25 K mean P on 1.10-1.24 THz / highest vertex: R", dec(drawn[0]),
              "L", dec(drawn[1]))
        print("float | a 0.2, 25 K R off-line level scaled to drawn maximum", dec(top, 4),
              "kS/cm: %.3f vs drawn %s kS/cm, difference %.1f pt"
              % (level, dec(mean, 4), (level - float(mean)) * float(PT_PER_KS)))
        print("float | fixed slice: ar 175/96, gamma c(T+30)/90, c 3.75, d 0.72; a varies")
        print("float | a   r          chordRMSE  25K R ratio  25K L ratio")
        for a, e, (rr, ll) in rows:
            print("float |", dec(a, 1), dec(AR / a), "%.6f   %.4f       %.4f" % (e, rr, ll))


# ---- revision 2: interval certificate for jointly adjusted realizations ----
# Reviewer parameter sets for exact (9): label, c, d, a, ar, gamma offset (K),
# gamma divisor (K), then the quoted RMS and 25 K off-line ratios R and L.
JOINT = (
    ("1", "4.63", ".93", ".784", "1.72", "1.1", "89.3", ".0121", ".0071", ".0086"),
    ("2", "3.75", ".72", ".861", "1.833", "0", "93.8", ".0132", ".0067", ".0092"),
)
GRID = 10**40          # rounding grid of the ball and series arithmetic
RHO = F(1, 10**13)     # radius of each certified pole disk


class G:
    """Exact Gaussian rational."""
    __slots__ = ("re", "im")

    def __init__(self, re, im=0):
        self.re, self.im = F(re), F(im)

    @staticmethod
    def of(x):
        return x if isinstance(x, G) else G(x)

    def __add__(self, o):
        o = G.of(o)
        return G(self.re + o.re, self.im + o.im)
    __radd__ = __add__

    def __sub__(self, o):
        o = G.of(o)
        return G(self.re - o.re, self.im - o.im)

    def __rsub__(self, o):
        return G.of(o) - self

    def __mul__(self, o):
        o = G.of(o)
        return G(self.re*o.re - self.im*o.im, self.re*o.im + self.im*o.re)
    __rmul__ = __mul__

    def __truediv__(self, o):
        o = G.of(o)
        n = o.abs2()
        return G((self.re*o.re + self.im*o.im)/n, (self.im*o.re - self.re*o.im)/n)

    def abs2(self):
        return self.re*self.re + self.im*self.im


def gadd(p, q):
    n = max(len(p), len(q))
    return [(p[i] if i < len(p) else G(0)) + (q[i] if i < len(q) else G(0))
            for i in range(n)]


def gmul(p, q):
    out = [G(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i + j] = out[i + j] + x * y
    return out


def geval(p, x):
    acc = G(0)
    for co in reversed(p):
        acc = acc * x + co
    return acc


def sqrt_lo(q):
    return F(isqrt(q.numerator * GRID**2 // q.denominator), GRID)


def sqrt_up(q):
    return F(isqrt(-(-q.numerator * GRID**2 // q.denominator)) + 1, GRID)


def rnd(x):
    return F(round(x * GRID), GRID)


def imul(p, q):
    v = [x*y for x in p for y in q]
    return min(v), max(v)


def atan_series(x, terms):
    """Alternating series for |x| <= 1/2 with its tail bound, x rounded first."""
    x = rnd(x)
    s, p = F(0), x
    for j in range(terms):
        s += (-1)**j * p / (2*j + 1)
        p *= x*x
    tail = abs(x)**(2*terms + 1) / (2*terms + 1) + F(1, GRID)
    return s - tail, s + tail


def machin(m=239):
    # (5+i)^4 (239-i) = 114244 (1+i), so 4 atan(1/5) - atan(1/239) = pi/4.
    z = (G(5, 1)*G(5, 1))*(G(5, 1)*G(5, 1))*G(m, -1)
    check(z.re == z.im > 0, "Machin identity")
    a, b = atan_series(F(1, 5), 40), atan_series(F(1, m), 12)
    return 16*a[0] - 4*b[1], 16*a[1] - 4*b[0]


PI_IV = machin()
ATAN_HALF = atan_series(F(1, 2), 70)


def atan_iv(x):
    """Rigorous enclosure of atan(x) for rational x."""
    if x < 0:
        lo, hi = atan_iv(-x)
        return -hi, -lo
    if x > 1:
        lo, hi = atan_iv(1/x)
        return PI_IV[0]/2 - hi, PI_IV[1]/2 - lo
    if x > F(2, 5):
        lo, hi = atan_series((x - F(1, 2)) / (1 + x/2), 40)
        return ATAN_HALF[0] + lo, ATAN_HALF[1] + hi
    return atan_series(x, 50)


def atanh2(t, terms=30):
    """2 atanh(t) for |t| <= 1/5, with rounding and tail bounds."""
    t = rnd(t)
    s, p = F(0), t
    for j in range(terms):
        s += p / (2*j + 1)
        p *= t*t
    tail = 2*abs(t)**(2*terms + 1) / ((2*terms + 1)*(1 - t*t)) + F(3, GRID)
    return 2*s - tail, 2*s + tail


LN2 = atanh2(F(1, 3), 45)


def ln_iv(x):
    """Rigorous enclosure of ln(x) for rational x > 0."""
    e = x.numerator.bit_length() - x.denominator.bit_length()
    m = x / F(2)**e
    while m > F(3, 2):
        m, e = m/2, e + 1
    while m < F(3, 4):
        m, e = m*2, e - 1
    lo, hi = atanh2((m - 1) / (m + 1))
    l2 = LN2 if e >= 0 else (LN2[1], LN2[0])
    return lo + e*l2[0], hi + e*l2[1]


def taylor_ball(p, z, rho):
    """Ball (center, radius) containing p(w) for every |w - z| <= rho."""
    coef, p = [], list(p)
    while p:
        acc, q = G(0), []
        for co in reversed(p):
            acc = acc*z + co
            q.append(acc)
        coef.append(q[-1])
        p = q[:-1][::-1]
    rad = sum(sqrt_up(t.abs2()) * rho**m for m, t in enumerate(coef) if m)
    return coef[0], rad


def ball_div(num, den):
    (ac, ra), (bc, rb) = num, den
    blo, bup, aup = sqrt_lo(bc.abs2()), sqrt_up(bc.abs2()), sqrt_up(ac.abs2())
    check(blo > rb, "residue denominator")
    q = ac / bc
    return G(rnd(q.re), rnd(q.im)), (ra*bup + aup*rb)/((blo - rb)*blo) + F(2, GRID)


class Certified:
    """N/Q with every pole enclosed by Rouche's theorem and integrals of
    -Im(N/Q) enclosed in exact rational intervals."""
    def __init__(self, num, den, rho=RHO):
        self.num, self.den, self.rho = num, den, rho
        approx = roots([complex(float(z.re), float(z.im)) for z in den])
        zs = [G(F(z.real), F(z.imag)) for z in approx]
        lc = den[-1]
        check(lc.im == 0 and lc.re > 0, "leading coefficient")
        prod = [lc]
        for z in zs:
            prod = gmul(prod, [G(0) - z, G(1)])
        err = gadd(den, [G(0) - x for x in prod])
        check(err[-1].abs2() == 0, "monic error")
        for i, zi in enumerate(zs):
            dist = [sqrt_lo((zi - zj).abs2()) for j, zj in enumerate(zs) if j != i]
            check(all(x > 2*rho for x in dist), "root separation")
            low = lc.re * rho
            for x in dist:
                low *= x - rho
            big = sqrt_up(zi.abs2()) + rho
            high = sum(sqrt_up(e.abs2()) * big**k for k, e in enumerate(err))
            check(high < low, "Rouche root enclosure")
            check(zi.im + 2*rho < 0, "pole half-plane")
        self.poles = zs
        dq = [G(i)*den[i] for i in range(1, len(den))]
        self.res = [ball_div(taylor_ball(num, z, rho), taylor_ball(dq, z, rho))
                    for z in zs]

    def absorb(self, x):
        return -(geval(self.num, G(x)) / geval(self.den, G(x))).im

    def area(self, lo, hi):
        """Interval containing the integral of -Im(N/Q) on [lo, hi]."""
        tot_lo = tot_hi = F(0)
        for z, (rc, rr) in zip(self.poles, self.res):
            y = -z.im
            pert = 4*self.rho/y
            a1, a2 = ln_iv((G(hi) - z).abs2()), ln_iv((G(lo) - z).abs2())
            dln = (a1[0] - a2[1])/2 - pert, (a1[1] - a2[0])/2 + pert
            b1, b2 = atan_iv((lo - z.re)/y), atan_iv((hi - z.re)/y)
            darg = b1[0] - b2[1] - pert, b1[1] - b2[0] + pert
            p = imul((rc.im - rr, rc.im + rr), dln)
            q = imul((rc.re - rr, rc.re + rr), darg)
            tot_lo -= p[1] + q[1]
            tot_hi -= p[0] + q[0]
        return tot_lo, tot_hi

    def chord(self, lo, hi):
        base = (hi - lo) * (self.absorb(lo) + self.absorb(hi)) / 2
        a, b = self.area(lo, hi)
        return a - base, b - base

    def peak(self, lo, hi, n=400):
        return max(self.absorb(lo + (hi - lo) * i / n) for i in range(n + 1))


def response_exact(s, a, r, fb, k, g, c, d):
    """Eq. (9a) with exact Gaussian rational coefficients."""
    E = [G(-fb*fb), G(0, k), G(1)]
    W = [G(-g*g - c*c), G(0, 2*g), G(1)]
    Z = [G(s*d*c, g), G(1)]
    den = gadd(gmul(E, W), [G(0)]*3 + [G(-a*a)*x for x in Z])
    num = gadd(gmul([G(0), G(1)], W),
               gmul([G(-r*r*fb*fb), G(0, r*r*k), G(r*r - 2*a*r)], Z))
    return num, den


def contrast_iv(R, L):
    check(R[0] > 0 and L[0] > 0, "positive chord areas")
    return (R[0] - L[1])/(R[0] + L[1]), (R[1] - L[0])/(R[1] + L[0])


def iv_text(x, places=6):
    return "[" + dec(F(int(x[0]*10**places), 10**places), places) + "," + \
        dec(F(-(-x[1]*10**places // 1), 10**places), places) + "]"


def rounds_to(x, quoted):
    q, h = F(quoted), F(1, 2*10**(len(quoted) - 1))
    return q - h <= x[0] and x[1] < q + h


def joint(data, widths, lines, spec, rho=RHO, chord_m=2, inflate=1, fb250=None,
          float_gamma=1, report=False):
    """Certify one jointly adjusted realization of exact (9)."""
    name, c, d, a, ar, off, scale, q_rms, q_r, q_l = spec
    c, d, a, ar, off, scale = (F(x) for x in (c, d, a, ar, off, scale))
    r = ar / a
    gam = lambda t: c * (t + off) / scale

    def pair(t, fb=None):
        f = data[t][0] if fb is None else fb
        return [Certified(*response_exact(s, a, r, f, widths[t], gam(t), c, d), rho=rho)
                for s in (1, -1)], f, widths[t]
    # Theorem 4 hypotheses at 250 K, exact rationals.
    f250 = data[250][0] if fb250 is None else fb250
    check(0 < a < 1 and r >= 1 and 0 < d <= 1 and c >= F("2.5") and f250 >= F(".89")
          and widths[250] >= 0 and gam(250) >= 0, "sign hypotheses")
    models25, f25, k25 = pair(25)
    # Ten chord-rule contrasts and their RMS error, exact interval arithmetic.
    cons, sq = [], [F(0), F(0)]
    for t in sorted(data):
        (R, L), f, k = pair(t) if t != 25 else (models25, f25, k25)
        lo, hi = f - chord_m*k, f + chord_m*k
        D = contrast_iv(R.chord(lo, hi), L.chord(lo, hi))
        e = D[0] - data[t][1], D[1] - data[t][1]
        e2 = (F(0) if e[0] <= 0 <= e[1] else min(e[0]**2, e[1]**2)), max(e[0]**2, e[1]**2)
        sq = [sq[0] + e2[0], sq[1] + e2[1]]
        cons.append(D)
    width = max(D[1] - D[0] for D in cons)
    check(width < F(1, 10**9), "contrast enclosure width")
    mse = sq[0]/10, sq[1]/10
    rms = sqrt_lo(mse[0]), sqrt_up(mse[1])
    check(rounds_to(rms, q_rms), "quoted joint RMS")
    # 25 K off-line ratio: mean of P on [1.10,1.24] over the 401-point grid peak.
    ratios, gaps, factors = [], [], []
    for L, s in zip(models25, "RL"):
        top = L.peak(f25 - 2*k25, f25 + 2*k25)
        lo, hi = L.area(F("1.10"), F("1.24"))
        ratio = lo / F(".14") / top, hi / F(".14") / top
        pts = polyline(lines[25, s])
        dtop = max(y for x, y in pts)
        dmean = moments(pts, F("1.10"), F("1.24"))[0] / F(".14") * inflate
        gap = ratio[0]*dtop - dmean, ratio[1]*dtop - dmean
        check(max(abs(gap[0]), abs(gap[1])) * PT_PER_KS < STROKE, "off-line level")
        check(ratio[1] < F("2.1") * dmean/dtop and ratio[0] > dmean/dtop/F("2.1"),
              "off-line factor")
        ratios.append(ratio)
        gaps.append(gap)
        factors.append(float(ratio[0] * dtop / dmean))
    check(rounds_to(ratios[0], q_r) and rounds_to(ratios[1], q_l), "quoted off-line ratios")
    # Float evaluator of Section 4 must agree with the certificate.
    fl = []
    for t in sorted(data):
        fp = [Rational(*response(s, float(a), float(r), float(data[t][0]), float(widths[t]),
                                 float(gam(t))*float_gamma, float(c), float(d)))
              for s in (1, -1)]
        fl.append((fp, float(data[t][0]), float(widths[t])))
    for D, (fp, ff, kk) in zip(cons, fl):
        check(abs(contrast_of(fp, ff, kk, "chord", 2) - float((D[0] + D[1])/2)) < 1e-9,
              "float versus interval")
    if report:
        print("set", name, "| c", dec(c, 2), "d", dec(d, 2), "a", dec(a, 3), "ar", dec(ar, 3),
              "r", dec(r), "| gamma c(T+" + dec(off, 1) + ")/" + dec(scale, 1),
              "| f_b f, kappa Gamma_TO, chord f+-2kappa")
        print("  certified contrasts (interval midpoints):",
              " ".join(dec((D[0] + D[1])/2) for D in cons))
        print("  max contrast interval width < 1e-9; float evaluator of Section 4 within 1e-9")
        print("  certified RMS", iv_text(rms, 8), "| quoted 0" + q_rms)
        for s, ratio, gap in zip("RL", ratios, gaps):
            print("  25 K off-line ratio", s, iv_text(ratio, 7), "| level minus drawn",
                  "%+.4f kS/cm = %+.3f pt" % (float(gap[0]), float(gap[0]*PT_PER_KS)))
        print("  25 K off-line ratio / drawn ratio: R %.3f L %.3f"
              " | fixed slice with RMSE <= 0.0126: R >= 12, L >= 36" % tuple(factors))
        pole = [contrast_of(fp, ff, kk, "pole", 2) for fp, ff, kk in fl]
        full = []
        for t, (fp, ff, kk) in zip(sorted(data), fl):
            g, rf, cf, df = float(gam(t)), float(r), float(c), float(d)
            part = []
            for L, s in zip(fp, (1, -1)):
                car = Rational([rf*rf*(1j*g + s*df*cf), rf*rf + 0j],
                               [-g*g - cf*cf + 0j, 2j*g, 1 + 0j])
                part.append(L.half_line() - car.half_line())
            full.append((part[0] - part[1])/(part[0] + part[1]))
        print("float |  exact-pole RMSE %.6f, full positive-frequency RMSE %.6f"
              % (float_rms(pole, data)[0], float_rms(full, data)[0]))
        ten = []
        for t, (ff, m) in data.items():
            ten.append((carrier(ff, t, ar*d/c, scale, off, c, d) - m)**2)
        print("  local approximation (10) at the same parameters: RMSE",
              root_box(sum(ten)/10))
        # Off-line ratios at 125 K, not fitted.
        fp, ff, kk = fl[sorted(data).index(125)]
        o = []
        for L, s in zip(fp, "RL"):
            pts = polyline(lines[125, s])
            o.append((L.area(1.10, 1.24)/.14/L.peak(ff - 2*kk, ff + 2*kk),
                      float(moments(pts, F("1.10"), F("1.24"))[0]/F(".14")
                            / max(y for x, y in pts))))
        print("float |  125 K off-line ratio, model vs drawn: R %.4f vs %.4f, L %.4f vs %.4f"
              % (o[0][0], o[0][1], o[1][0], o[1][1]))
        # 250 K low side: Theorem 4 applies; numbers as in Section 6.
        fp, ff, kk = fl[-1]
        grid = [.6 + .001*i for i in range(101)]
        low = min(fp[0].absorb(x) - fp[1].absorb(x) for x in grid)
        check(low > 0, "Theorem 4 instance")
        top = float(max(y for x, y in polyline(lines[250, "R"])))
        mean = (fp[0].area(.6, .7) - fp[1].area(.6, .7))/.1/fp[0].peak(ff - 2*kk, ff + 2*kk)*top
        print("  Theorem 4 hypotheses hold at 250 K: r", dec(r), "f_b", dec(f250),
              "gamma", dec(gam(250)))
        print("float |  250 K min(P_R-P_L)/F on 0.60-0.70 %.6f, scaled mean R-L %+.5f kS/cm"
              % (low, mean))
    return rms, ratios


def chord_rms(data, widths, c, d, a, ar, off, scale):
    vals = []
    for t in sorted(data):
        f, k, g = float(data[t][0]), float(widths[t]), c*(t + off)/scale
        pair = [Rational(*response(s, a, ar/a, f, k, g, c, d)) for s in (1, -1)]
        vals.append(contrast_of(pair, f, k, "chord", 2))
    return float_rms(vals, data)[0]


def slice_bridge(data, widths, report=False):
    """Move set 2 back to the fixed slice of (11) one ingredient at a time."""
    ar = float(AR)
    rows = [("set 2 as given", 1.833, 0, 93.8),
            ("set 2 with ar 175/96 of (11)", ar, 0, 93.8),
            ("set 2 with gamma c(T+30)/90 of (11)", 1.833, 30, 90),
            ("both, i.e. the fixed slice at a 0.861", ar, 30, 90)]
    out = [chord_rms(data, widths, 3.75, .72, .861, x, o, q) for _, x, o, q in rows]
    check(out[1] < .0135 and min(out[2], out[3]) > .048, "slice bridge")
    if report:
        for (label, *_), e in zip(rows, out):
            print("float |  %s: chord RMSE %.6f" % (label, e))


def joint_all(data, widths, lines, report=False):
    for spec in JOINT:
        joint(data, widths, lines, spec, report=report)
    slice_bridge(data, widths, report=report)


class Poly(dict):
    """Small integer polynomial ring. Sorted letters represent monomials."""
    def __add__(self, other):
        out = Poly(self)
        for key, val in other.items():
            out[key] = out.get(key, 0) + val
            if not out[key]:
                del out[key]
        return out

    def __sub__(self, other):
        return self + Poly({k: -v for k, v in other.items()})

    def __mul__(self, other):
        out = Poly()
        for k, v in self.items():
            for j, w in other.items():
                out = out + Poly({"".join(sorted(k+j)): v*w})
        return out


def identities(mutant=False):
    # D is the bare phonon denominator, u=a*nu, z=nu+i*gamma.
    D, u, z, c, d, r, b = (Poly({ch: 1}) for ch in "Duzcdrb")
    one = Poly({"": 1})
    w = z*z-c*c
    p, m = z+d*c, z-d*c
    # Clear the denominators of the Schur complement in each channel.
    def num(t):
        return w + (r*r*D-r*u-r*u)*t

    def den(t):
        return D*w-u*u*t

    for t in (p, m):
        check(r*r*t*den(t)+(w-r*u*t)*(w-r*u*t) == w*num(t),
              "two appearances of dressed charge")
    check(num(p)*den(m)-num(m)*den(p) == (p-m)*w*(r*D-u)*(r*D-u),
          "difference factorization")
    mixing = one+d*d if mutant else one-d*d
    check((w-b*p)*(w-b*m) == w*((z-b)*(z-b)-c*c)+mixing*b*b*c*c,
          "ellipticity correction")


def run():
    print("PC-10840 | rational checks and float diagnostics | THz, K, kS/cm, pt")
    identities()
    print("PASS | polynomial Schur complement, difference and ellipticity")
    data = markers(MARKS)
    fits(data, report=True)
    full_area(data, report=True)
    vertex_bounds(data, report=True)
    flank, diff = spectra(LINES, data, report=True)
    density(data, report=True)
    sign_bounds(report=True)
    print("-- point 1: size of the drawn-curve tests")
    drawn_scale(LINES, ZERO_FIELD_250, flank, diff, report=True)
    print("-- point 2: exact response (9)")
    widths = linewidths(WIDTHS, report=True)
    exact_fit(data, widths, report=True)
    theorem4_instance(data, widths, LINES, report=True)
    background_scan(data, widths, LINES, report=True)
    print("-- revision 2: jointly adjusted (a, ar, gamma) in exact (9), interval certificate")
    joint_all(data, widths, LINES, report=True)
    bad = list(MARKS)
    bad[0] = (25,) + bad[0][1:]
    flipped = {(t, s): LINES[t, "R" if s == "L" else "L"] for t, s in LINES}
    raised = dict(LINES)
    origin, path = LINES[25, "L"]
    raised[25, "L"] = (str(F(origin) - F(".5")), path)
    edited = dict(ZERO_FIELD_250)
    origin, path = ZERO_FIELD_250["L"]
    edited["L"] = (origin, path.replace("54391,11437", "54391,11537"))
    shifted = (WIDTHS[0][:1] + ("357.22343",) + WIDTHS[0][2:],) + WIDTHS[1:]
    trials = [
        ("reverse ellipticity sign", "ellipticity correction", lambda: identities(True)),
        ("shift temperature", "temperature registration", lambda: markers(bad)),
        ("swap helicities", "displayed areas", lambda: spectra(flipped, data)),
        ("inflate gyro term", "ramp certificate", lambda: spectra(LINES, data, F(".10"))),
        ("softer static floor", "full area bound", lambda: full_area(data, floor=F(".1"))),
        ("widen area tolerance", "vertex variation", lambda: vertex_bounds(data, F(".025"))),
        ("halve soft amplitude", "soft residuals", lambda: fits(data, soft=F(".0175"))),
        ("change scattering law", "carrier residuals", lambda: fits(data, scale=F(70))),
        ("relax density cap", "density ratio", lambda: density(data, F(".65"))),
        ("reduce cyclotron scale", "phase bounds", lambda: sign_bounds(c=F("1.8"))),
        ("raise drawn 25 K L by 0.5 pt", "negative drawn conductivity",
         lambda: drawn_scale(raised, ZERO_FIELD_250, flank, diff)),
        ("edit one 0 T L vertex", "zero-field identity",
         lambda: drawn_scale(LINES, edited, flank, diff)),
        ("shift linewidth marker", "linewidth registration", lambda: linewidths(shifted)),
        ("widen chord to f+-5kappa", "exact chord residuals",
         lambda: exact_fit(data, widths, m=5)),
        ("use full-area rule", "exact chord residuals",
         lambda: exact_fit(data, widths, rule="full")),
        ("lower bare frequency to 0.85", "sign hypotheses",
         lambda: theorem4_instance(data, widths, LINES, fb=F(".85"))),
        ("make L stronger in vertex picture", "vertex low-side sign",
         lambda: vertex_swap(data, widths, LINES)),
        ("inflate drawn background 20x", "carrier background trade-off",
         lambda: background_scan(data, widths, LINES, inflate=20)),
        ("set 2 with the scattering law of (11)", "quoted joint RMS",
         lambda: joint(data, widths, LINES, JOINT[1][:5] + ("30", "90") + JOINT[1][7:])),
        ("set 2 with chord f+-5kappa", "quoted joint RMS",
         lambda: joint(data, widths, LINES, JOINT[1], chord_m=5)),
        ("set 1 with drawn 25 K off-line level 3x", "off-line level",
         lambda: joint(data, widths, LINES, JOINT[0], inflate=3)),
        ("set 1 with quoted R and L ratios swapped", "quoted off-line ratios",
         lambda: joint(data, widths, LINES, JOINT[0][:8] + (JOINT[0][9], JOINT[0][8]))),
        ("set 1 with f_b 0.85 at 250 K", "sign hypotheses",
         lambda: joint(data, widths, LINES, JOINT[0], fb250=F(".85"))),
        ("set 1 with pole disks of radius 1e-18", "Rouche root enclosure",
         lambda: joint(data, widths, LINES, JOINT[0], rho=F(1, 10**18))),
        ("set 2 float evaluator with gamma x1.001", "float versus interval",
         lambda: joint(data, widths, LINES, JOINT[1], float_gamma=1.001)),
        ("Machin identity with 238", "Machin identity", lambda: machin(238)),
    ]
    for label, expected, test in trials:
        try:
            test()
        except Rejected as exc:
            if str(exc) != expected:
                raise
            print("REJECT", label, "|", exc)
        else:
            raise RuntimeError("mutation survived: " + label)
    print("PASS | 10 temperatures, 8 polylines, 9 linewidths, 2 certified joint fits,",
          len(trials), "mutations rejected")


if __name__ == "__main__":
    run()
