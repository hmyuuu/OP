#!/usr/bin/env python3
"""Offline exact certificates for PC-10840. No file reads or optional packages.
All inputs below are decimal rationals. See proof.md for sources and scope.
"""
from fractions import Fraction as F
from math import isqrt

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


def spectra(lines, data, g=F(".020"), report=False):
    for t, center in [(25, ".27312"), (125, ".10298"), (250, ".01779")]:
        r, l, _, _ = window(lines, t, F(".5"), F("1.24"))
        d = (r-l)/(r+l)
        check(abs(d-F(center)) < F(".00001"), "displayed areas")
        if t == 250:
            check(data[t][1]-d > F(".036"), "peak and window distinction")
        if report:
            print("window", t, "R L D", dec(r), dec(l), dec(d))
    ramp(lines, 25, F(".60"), F(".90"), g, F(".0407"), False, report)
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
    print("PC-10840 | rational checks | THz, K, kS/cm")
    identities()
    print("PASS | polynomial Schur complement, difference and ellipticity")
    data = markers(MARKS)
    fits(data, report=True)
    full_area(data, report=True)
    vertex_bounds(data, report=True)
    spectra(LINES, data, report=True)
    density(data, report=True)
    sign_bounds(report=True)
    bad = list(MARKS)
    bad[0] = (25,) + bad[0][1:]
    flipped = {(t, s): LINES[t, "R" if s == "L" else "L"] for t, s in LINES}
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
    print("PASS | 10 temperatures, 6 polylines,", len(trials), "mutations rejected")


if __name__ == "__main__":
    run()
