#!/usr/bin/env python3
"""PC-2607. Run with Python 3, no dependencies or network.
Optionally supply --audit soft.pdf hard.pdf constrained.pdf (specific arXiv
PDFs listed in proof.md). All scientific comparisons use Fraction.
"""
from fractions import Fraction as F
from itertools import combinations
import sys


def require(ok, message):
    if not ok:
        raise ValueError(message)


def fmt(v):
    return f"{float(v):.7f}"   # display only


def values(*args):
    return " ".join(fmt(x) for x in args)


def numbers(line):
    return tuple(map(F, line.split()))


# Figure 2, https://arxiv.org/abs/2409.13369v2. Cold tails of M0--M3.
# Each row is 1000 T (inferred nominal grid), PDF X, PDF Y.
SOFT = [
"""
25 242.526798 311.313452
27 229.085295 292.252114
30 212.283417 270.224948
35 190.681003 242.250206
40 174.479192 222.465963
42 169.078588 215.899183
45 161.877783 207.071583
47 157.587942 201.541925
50 151.796656 194.432185
55 143.548462 184.265419
60 136.674966 175.378436
70 125.873759 161.065973
80 117.772853 150.341867
90 111.472149 141.657029
100 106.431585 134.579403
115 100.514402 126.089561
120 98.870740 123.661126
130 95.962723 119.236448
140 93.470137 115.619481
150 91.309895 112.552984
""",
"""
112 101.571042 330.376313
115 100.514402 316.700545
117 99.840079 308.709807
120 98.870740 298.139566
125 97.358571 280.554463
130 95.962723 263.636146
140 93.470137 235.628106
150 91.309895 213.846099
160 89.419684 195.697664
""",
"""
56 446.408715 242.306278
58 439.813413 224.186703
60 433.657798 210.294018
62 427.899319 197.790895
65 419.926041 185.304304
67 415.007203 176.986457
70 408.155964 167.407148
75 397.955231 154.808877
80 389.029589 144.834983
85 381.154023 136.900863
90 374.153519 130.951357
92 371.566377 128.223887
95 367.889911 125.471127
98 364.438535 122.626212
102 360.152513 119.195938
105 357.152297 116.538092
110 352.515600 113.557696
""",
"""
86 379.688801 327.374120
87 378.257263 320.521314
88 376.858259 314.101880
90 374.153519 300.453456
92 371.566377 288.720748
95 367.889911 271.530462
98 364.438535 255.860690
102 360.152513 236.765187
105 357.152297 222.833573
110 352.515600 203.051238
117 346.690006 181.352873
""",
]

# Figure 2, https://arxiv.org/abs/1805.12378v2. Base, p=.2, p=.8.
# Each row is PDF X, PDF Y in the plot before applying the page matrix.
HARD = [
"""
3651.78 4435.41
3960.98 4553.93
4120.88 4640.99
4284.09 4779.71
4384.07 4903.19
4485.37 5054.15
4485.37 5057.46
4519.47 5119.04
4553.57 5183.59
4588 5242.19
4622.43 5307.41
""",
"""
3651.78 4348.01
3960.98 4411.24
4284.09 4499.3
4622.43 4630.73
4797.55 4721.44
4976.99 4848.57
5086.23 4951.52
5197.47 5085.93
5272.29 5206.1
5348.1 5374.61
""",
"""
3651.78 4302.66
3960.98 4357.94
4284.09 4435.41
4622.43 4549.95
4797.55 4634.04
4976.99 4755.21
5086.23 4854.19
5197.47 4995.22
5272.29 5113.08
5348.1 5264.04
""",
]

# Figure 2, https://arxiv.org/abs/2308.00196v4. Selected marker centres
# in the embedded 11110 x 4130 JPEG, origin upper left. M red, C ochre.
RASTER = {
    "M2": [
        (2022, 1114), (2210, 893), (2301, 757), (2347, 635),
        (2393, 439), (2421, 294), (2441, 158),
    ],
    "C2": [
        (1006, 1138), (1097, 1026), (1192, 901), (1283, 749),
        (1375, 573), (1468, 259),
    ],
    "M3": [
        (1890, 3180), (2058, 3046), (2141, 2959), (2171, 2921),
        (2198, 2879), (2229, 2815), (2263, 2749), (2279, 2711),
        (2311, 2627), (2346, 2522), (2364, 2459), (2397, 2340),
        (2432, 2179),
    ],
    "C3": [
        (1124, 3196), (1210, 3128), (1293, 3050), (1325, 3013),
        (1348, 2987), (1379, 2956), (1397, 2933), (1428, 2892),
        (1450, 2863), (1550, 2703), (1567, 2658), (1584, 2644),
        (1618, 2549), (1635, 2502), (1652, 2430), (1668, 2387),
        (1685, 2333), (1702, 2251), (1719, 2232),
    ],
}


def rows(block):
    return [numbers(line) for line in block.strip().splitlines()]


def increasing(curve):
    require(all(x < u and y < v for (x, y), (u, v) in zip(curve, curve[1:])),
            "nonmonotone curve")


def soft_series(i, block):
    points = {}
    for t, X, Y in rows(block):
        x = (40*(X-F("61.066514"))/F("181.460284") if i < 2
             else 5+10*(X-F("308.698813"))/F("107.107701"))
        require(abs(x-1000/t) < F("0.000002"), "temperature calibration")
        require(t not in points, "duplicate T")
        points[t] = (1000/t, 2+7*(Y-F("53.834876"))/F("277.338385"))
    increasing(list(points.values())[::-1])
    return points


def inv(curve, q):
    for (x, y), (u, v) in zip(curve, curve[1:]):
        if y <= q <= v:
            return x+(u-x)*(q-y)/(v-y)
    raise ValueError("extrapolation")


def fit(curve):
    mean = sum(x for x, y in curve)/len(curve)
    den = sum((x-mean)**2 for x, y in curve)
    return (sum((x-mean)*y for x, y in curve)/den,
            sum(abs(x-mean) for x, y in curve)/den)


def slope(p, q):
    return (q[1]-p[1])/(q[0]-p[0])


def ratios(s0, s1, m0, m1):
    # S/M at common y endpoints. x upper endpoint normalizes the second.
    require(0 < s0 < s1 and 0 < m0 < m1, "unordered crossings")
    raw = (m1-m0)/(s1-s0)
    return raw, raw*s1/m1


def matched_bounds(p, q, ref, err):
    x, y = p
    u, v = q
    require(y+2*err < v, "overlapping response endpoints")
    before = [a for a, b in ref if b+2*err < y]
    after = [a for a, b in ref if b-2*err > v]
    require(before and after, "reference does not bracket matched times")
    left, right = max(before), min(after)
    return ratios(x, u, left, right)


def activation(s, m):
    a, ya = s[35]
    b, yb = s[25]
    x0, y0 = m[112]
    print("2D activation: eps c A0_min Dmax max_retention min_gap_growth min_gap_end")
    for err in [F(0), F(".05"), F(".1")]:
        for c in [2, 3]:
            A0 = (y0-err-c)/x0
            D = (yb-ya+2*err)/(b-a)
            r = (a+(b-a)*D/A0)/b
            growth = (b-a)*(A0-D)
            end = c+b*A0-yb-err
            print(values(err, c, A0, D, r, growth, end))
            require(A0 > D > 0 and a/b < r < F(".79"), "activation bound")
            if c == 2 and err == F(".05"):
                require(r < F(".774") and growth > 7 and end > F("24.49"),
                        "activation thresholds")
            # Equality construction and independent evaluation of its retention.
            w = [(x0, y0-err), (a, c+a*A0), (b, c+a*A0+(b-a)*D)]
            increasing(w)
            A = [(y-c)/x for x, y in w]
            require(min(right/left for left, right in combinations(A, 2)) == r
                    and slope(w[1], w[2]) == D and w[0][1] > yb+err,
                    "sharpness construction")
    print("2D maximum slope ratio without losing activation, eps=.05 c=2:",
          fmt(((yb-ya+F(".1"))/(b-a))/((y0-F(".05")-2)/x0)))
    xalt, yalt = m[120]
    alt = (yalt-F(".05")-2)/xalt
    limit = (a+(yb-ya+F(".1"))/alt)/b
    print("Alternative MC anchor T=.120, eps=.05 c=2, A0_min and max retention",
          values(alt,limit))
    require(limit < F(".778"), "alternative MC anchor")


def soft():
    s, m, s3, m3 = [soft_series(i, block) for i, block in enumerate(SOFT)]
    require(sorted(t for t in s if t < 36) == [25,27,30,35] and min(s3) == 56,
            "crossover count")
    print("Soft spheres. 1000*T, log10(time), cold tails")
    for lab, series in zip(["2S","2M","3S","3M"], [s,m,s3,m3]):
        print(lab, " ".join(f"({t},{fmt(series[t][1])})" for t in sorted(series)))
    fits = [fit([p for t, p in s.items() if 40 <= t <= 60]),
            fit([p for t, p in s.items() if t < 36]),
            fit([p for t, p in m.items() if t < 144]),
            fit([p for t, p in s3.items() if t <= 62])]
    print("OLS slope, L1 sensitivity (2S warm, 2S cold, 2M cold, 3S tail)")
    for pair in fits:
        print(values(*pair))
    threshold = (fits[1][0]-fits[0][0])/(fits[0][1]+fits[1][1])
    print("2S fit ratio and critical uniform ordinate perturbation",
          values(fits[1][0]/fits[0][0], threshold))
    require(F(".018") < threshold < F(".019"), "slope change threshold")
    ref = sorted(m.values())
    print("2D matched time: 1000*T endpoints, linear raw/reduced, monotone upper raw/reduced at eps=.05")
    for i, j in combinations([35,30,27,25], 2):
        p, q = s[i], s[j]
        exact = ratios(p[0], q[0], inv(ref, p[1]), inv(ref, q[1]))
        bounds = matched_bounds(p, q, ref, F(".05"))
        print(i, j, values(*exact, *bounds))
        require(bounds[0] < F(".235") and (bounds[1] < F(".77") or (i,j)==(27,25)),
                "matched time comparison")
        if (i,j) == (35,25):
            require(bounds == (F(25,184), F(5,8)), "full matched window")
            wider = matched_bounds(p, q, ref, F(".1"))
            require(wider[1] < F(".887"), "wide error envelope")
            print("  upper at eps=.1", values(*wider))
    print("2D equal T*/T: raw S, raw M, reduced ratio, ratio upper eps=.05")
    d1, d2 = slope(s[35],s[30]), slope(m[140],m[120])
    r = (s[30][1]-s[35][1]+F(".1"))/(m[120][1]-m[140][1]-F(".1"))
    print(values(d1, d2, 4*d1/d2, r))
    require(r < F(".546"), "scaled comparison")
    print("Common temperatures: dimension, warm/cold 1000*T, raw S/M, growth of log speedup")
    for dim,S,M,i,j in [(2,s,m,140,115), (3,s3,m3,110,90)]:
        delta = M[j][1]-M[i][1]-S[j][1]+S[i][1]
        print(dim, i, j, values(slope(S[i], S[j]),slope(M[i], M[j]),delta))
        require(delta > 1, "shared temperature speedup growth")
    activation(s,m)



def hard():
    def phi(x):
        return F(".54")+F(".12")*(x-F("3490.89"))/F("1979.37")
    def transform(block):
        return [(phi(x), 3+6*(y-F("4264.25"))/F("1376.86")) for x,y in rows(block)]
    raw, p2, p8 = map(transform, HARD)
    require(raw[5][0] == raw[6][0], "MC doublet")
    mc = raw[:5]+[(raw[5][0], (raw[5][1]+raw[6][1])/2)]+raw[7:]
    star = phi(F("5173.3"))
    print("Hard spheres. phi*swap",fmt(star))
    require(p2[-4][0] < star < p2[-3][0] and p8[-3][0] > star, "post-crossover window")
    dx = F(".00003")
    eps = F(".02")
    def interval(curve):
        (a,u),(b,v) = curve[-2:]
        return ((v-u-2*eps)/(b-a+2*dx), (v-u+2*eps)/(b-a-2*dx))
    print("p, last five (phi,y), last D, two-step D, preceding two-step D, final D range, D at y=6.6..7.3")
    result = []
    lo, hi = F("6.6"), F("7.3")
    for p,curve in zip(["0",".2",".8"],[mc,p2,p8]):
        increasing(curve)
        last = slope(*curve[-2:])
        tail = slope(curve[-3],curve[-1])
        prev = slope(curve[-5],curve[-3])
        x1, x2 = inv(curve,lo), inv(curve,hi)
        print(p," ".join(f"({fmt(x)},{fmt(y)})" for x,y in curve[-5:]),
              values(last,tail,prev,*interval(curve),(hi-lo)/(x2-x1)))
        result.append((last,tail,prev,x1,x2))
    print("S/M last, tail, tail/preceding S, matched raw/reduced, stressed last ratio min/max,")
    print("  sign threshold in y (fixed x), stressed min tail/preceding S")
    for (last,tail,prev,x1,x2),curve in zip(result[1:], [p2,p8]):
        lower = interval(curve)[0]/interval(mc)[1]
        upper = interval(curve)[1]/interval(mc)[0]
        width_s = curve[-1][0]-curve[-2][0]
        width_m = mc[-1][0]-mc[-2][0]
        threshold = (last-result[0][0])/(2/width_s+2/width_m)
        min_growth = interval(curve[-3::2])[0]/interval(curve[-5:-2:2])[1]
        print(values(last/result[0][0],tail/result[0][1],tail/prev,
                     *ratios(x1,x2,*result[0][3:]),lower,upper,threshold,min_growth))
        require(0 < threshold < eps and min_growth > F("1.45"),"tail thresholds")
        require(last > result[0][0] and tail > F("1.55")*prev and
                lower < 1 < upper, "hard-sphere sensitivity")
    require(result[2][1] < result[0][1] < result[1][1], "hard-sphere two-step ordering")
    print("common phi speedup growth from second to last shared MC state (p=.2,.8)")
    for curve in [p2,p8]:
        require(mc[1][0] == curve[1][0] and mc[-1][0] == curve[3][0], "phi mismatch")
        print(fmt(mc[-1][1]-mc[1][1]-curve[3][1]+curve[1][1]))


def graph(key):
    # Rational approximations to tick calibrations. See proof for error model.
    if key[1] == "2":
        curve = [(F(X+1214,4625), F(461-Y,230)) for X,Y in RASTER[key]]
    else:
        curve = [(F(X+2692,8480), F(2378-Y,280)) for X,Y in RASTER[key]]
    increasing(curve)
    return curve


def constrained():
    lo, hi = F(-2), F(0)
    print("Extra constraint, fR=1. Dimension, fP, phi(-2), phi(0), raw, reduced")
    for d in "23":
        M,C = graph("M"+d),graph("C"+d)
        for j,curve in enumerate([M,C]):
            x1,x2 = inv(curve,lo),inv(curve,hi)
            print(d,j,values(x1,x2,2/(x2-x1),2*x2/(x2-x1)))
        for dx,dy in [(0,0),(F(".0015"), F(".05")), (F(".0015"), F(".10"))]:
            def limits(curve, level):
                return inv(curve,level-dy)-dx, inv(curve,level+dy)+dx
            a,b = limits(C,lo)
            c,e = limits(C,hi)
            f,g = limits(M,lo)
            h,j = limits(M,hi)
            lower = ratios(a,e,g,h)
            upper = ratios(b,c,f,j)
            print("  dx,dy, lower raw/reduced, upper raw/reduced",values(dx,dy,*lower,*upper))
            if dy <= F(".05"):
                require(upper[1] < 1, "constraint reduced ratio")
        # Monotone crossings only. Use only the four bounding observations.
        # u = horizontal JPEG coordinate. phi=(u+offset)/scale.
        level,offset,idx = ((F("-2.60"),1214,(0,4,1,4)) if d=="2"
                            else (F("-2.33"),2692,(1,11,3,14)))
        i,j,k,l = idx
        eps = F(".05")
        require(M[i][1]+eps < level < C[k][1]-eps
                and C[l][1]+eps < 0 < M[j][1]-eps, "monotonicity witnesses")
        u,v = [RASTER["M"+d][t][0] for t in (i,j)]
        w,z = [RASTER["C"+d][t][0] for t in (k,l)]
        print("  monotone witnesses, low level, pixel u,v,w,z",fmt(level),u,v,w,z)
        for px in [0,3,6]:
            # Allow a DIFFERENT offset in each measurement of the two curves.
            # The same calibration applies to both endpoints of one curve.
            N = offset-20
            P = offset+20
            upper = ratios(w+px+P,z-px+P,u-px+N,v+px+N)
            common = ratios(w+px+P,z-px+P,u-px+P,v+px+P)
            print("  pixels, raw, reduced (separate offsets, common offset)",px,
                  values(*upper,*common[1:]))
            if d == "3":
                require(upper[1] < F(".96"), "3D monotone reduction")
        require(upper[1] > 1 if d=="2" else upper[0] > 1,
                "stress case should leave a sign undecided")



def jpeg_samples(data):
    """DC terms only, for the specific baseline 4:2:0 JPEG (not general)."""
    pos, tables = 2, {}
    while True:
        op = data[pos+1]
        size = int.from_bytes(data[pos+2:pos+4], "big")
        seg = data[pos+4:pos+2+size]
        pos += size+2
        if op == 196:
            table = {}
            code, i = 0, 17
            for length, count in enumerate(seg[1:17], 1):
                code *= 2
                for _ in range(count):
                    table[code+(1 << length)] = seg[i]
                    i += 1
                    code += 1
            tables[seg[0]] = table
        if op == 218:
            break
    d = data[pos:-2].replace(b"\xff\x00", b"\xff")
    bp = 0

    def bit():
        nonlocal bp
        b = (d[bp//8] >> (7-bp%8)) & 1
        bp += 1
        return b

    def symbol(tab):
        v = 1
        while v not in tab:
            v = 2*v+bit()
        return tab[v]

    prev, out = [0,0,0], {}
    for row in range(239):    # stop below last tick used
        for col in range(695):
            for chan, index in [(0,0),(0,1),(0,2),(0,3),(1,0),(2,0)]:
                k = int(chan > 0)
                n = symbol(tables[k])
                v = 0
                for _ in range(n):
                    v = 2*v+bit()
                if n and v < (1 << (n-1)):
                    v -= (1 << n)-1
                prev[chan] += v
                j = 1
                while j < 64:
                    ac = symbol(tables[16+k])
                    if not ac:
                        break
                    j += 1+(ac >> 4)
                    bp += ac % 16
                if col < 180:
                    if chan:
                        out[col,row,chan] = prev[chan]
                    else:
                        out[2*col+index%2,2*row+index//2,0] = prev[0]+128
    return out


def audit(paths):
    import hashlib
    import re
    import zlib
    digests = [
        "b4f9d7d59b7e8fdff47aea7bc69aa6526b5febb8e538069aca374ade57459d28",
        "4f17cf0c7d608c47d93081a18f8177cb6731129153731408a06537ef2c3ab900",
        "428c82935326210d41074e93177975d5f24198fcbb8a0c278de4d863f522ec4d"]
    def payload(i, n):
        with open(paths[i],"rb") as f:
            pdf = f.read()
        require(hashlib.sha256(pdf).hexdigest()==digests[i],"wrong PDF digest")
        p = pdf.index(b"\n%d 0 obj" % n)
        stream = pdf.index(b"stream\n", p)+7
        if i == 2:
            return pdf[stream:stream+1907007]
        return zlib.decompress(pdf[stream:]).decode("latin1")
    s = payload(0,283)
    for mark in ("61.066514 45.04528", "242.526798 45.04528",
                 "308.698813 45.04528", "415.806514 45.04528",
                 "52.946167 53.834876", "52.946167 331.173261"):
        require(mark+" m" in s,"soft ticks")
    for i,block in enumerate(SOFT):
        xy = re.findall(r"1 0 0 1 ([\d.-]+) ([\d.-]+) cm /M%d Do"%i, s)
        require(len(xy)==(35,31,32,30)[i],"marker count")
        a = b = F(0)
        for (t,X,Y),(dx,dy) in zip(rows(block),xy):
            a += F(dx)
            b += F(dy)
            require(max(abs(X-a),abs(Y-b)) <= F(".0000005"),"marker centre")
    h = payload(1,167)
    for mark in ("3490.89 4264.25","5470.26 5641.11","5173.3 4264.25"):
        require(mark+" m" in h,"hard ticks")
    lines = re.findall(r"[\d. ]+ RG\n(.*?\nS)\n[\d. ]+ rg",
                       h[h.index("0.939453 0.890625 0.26001 RG"):],re.S)
    require(len(lines)==7, "hard series count")
    for i,block in zip([0,5,6],HARD):
        xy = re.findall(r"([\d.]+) ([\d.]+) [ml]",lines[i])[2:]
        require(rows(block)==[(F(a),F(b)) for a,b in xy],"hard coordinates")
    dc = jpeg_samples(payload(2,130))
    for x in [636,1100,1564,2020,2484]:
        require(dc[x//8,221,0] < 200, "2D tick")
    for x in [700,1548,2396]:
        require(dc[x//8,473,0] < 200, "3D tick")
    for y in [460,924,1380,2100,2660,3220,3780]:
        require(dc[64,y//8,0] < 150, "ordinate tick")
    for key,markers in RASTER.items():
        for x,y in markers:
            u,v = dc[x//16,y//16,1],dc[x//16,y//16,2]
            require((-65 < u < -35 and 52 < v < 96) if key[0]=="M"
                    else (-70 < u < -60 and 27 < v < 40), "marker chroma")
            # Contrast centroid of 8x8 blocks in a radius of three blocks.
            w = sx = sy = 0
            for i in range(x//8-3,x//8+4):
                for j in range(y//8-3,y//8+4):
                    a,b = 8*i+4-x,8*j+4-y
                    if a*a+b*b <= 24*24:
                        z = max(0,255-dc[i,j,0])
                        w += z
                        sx += a*z
                        sy += b*z
            require(w>0 and max(abs(sx),abs(sy)) < 5*w, "local raster centroid")
    print("PDF audit passed: hashes, vector coordinates, raster ticks, marker colors and local centroids.")


def negative_controls():
    def reject(label, case):
        try:
            case()
        except ValueError as err:
            print("Expected rejection:",label,"-",err)
        else:
            raise RuntimeError("negative control passed: "+label)
    reject("shift a soft marker by 1 PDF unit",
           lambda: soft_series(0, SOFT[0].replace("242.526798","241.526798")))
    reject("invert outside measured range",lambda: inv(graph("M3"), F(2)))
    reject("unmeasured cooler MC point",
           lambda: matched_bounds((1,2),(2,8),[(1,1),(2,7)],F(".05")))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Optimization disabled for verification. Run without -O.")
    if sys.argv[1:]:
        require(len(sys.argv)==5 and sys.argv[1]=="--audit", "see module docstring")
        audit(sys.argv[2:])
    soft()
    hard()
    constrained()
    negative_controls()
    print("PASS: conditional bounds and finite-data calculations only.")

