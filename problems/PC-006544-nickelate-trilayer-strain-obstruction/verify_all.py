#!/usr/bin/env python3
"""Offline PC-6544 checks, Python 3.8+. Optional original-PDF landmark audit."""
import os
import sys

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"

from fractions import Fraction as F
from itertools import product
from math import isqrt
import re
import zlib

if sys.flags.optimize or not __debug__:
    raise SystemExit("Refusing optimized execution (-O or -OO).")


class FailedCheck(ValueError):
    pass


def check(condition, message):
    if not condition:
        raise FailedCheck(message)


def reject(label, reason, test):
    try:
        test()
    except FailedCheck as exc:
        if str(exc) != reason:
            raise RuntimeError("unexpected rejection in " + label) from exc
        print("Negative control rejected:", label, "-", exc)
        return
    raise RuntimeError("false certificate accepted: " + label)


def dec(x, digits=6):
    # Nearest for descriptive numbers only. Endpoints use enclosure().
    return f"{float(x):.{digits}f}"


def enclosure(lo, hi, digits=6):
    """Format an interval outwards, including for negative quantities."""
    check(lo <= hi, "reversed interval")
    k = 10**digits

    def fixed(n):
        whole, part = divmod(abs(n), k)
        return ("-" if n < 0 else "") + f"{whole}.{part:0{digits}d}"

    return "[" + fixed((lo*k)//1) + ", " + fixed(-((-hi*k)//1)) + "]"


def root_bounds(q):
    check(q >= 0, "negative radicand")
    k = 10**12
    n = isqrt((q.numerator * k*k) // q.denominator)
    a, b = F(n, k), F(n+1, k)
    check(a*a <= q < b*b, "square-root enclosure")
    return a, b


def series(s):
    return tuple(map(F, s.split()))


# Figure 4e of Puphal et al. Coordinates in the PDF's local frame.
X0, X20, Y1, Y92 = series("344.402 472.652 174.828 226.277")
GREEN = [series(row) for row in (
    "451.492 212.953 213.777 214.605",
    "463.035 215.395 216.043 216.688",
    "476.500 217.605 218.625 219.645")]
EPS = F(".05")
A0 = F("3.845")
AM2 = F("5.4047") * F("5.45129") / 2


def strain(a):
    return 100 * (a / A0 - 1)


def area(y):
    return 1 - F(".08") * (y-Y1) / (Y92-Y1)


def box(x, eps=EPS):
    return x-eps, x+eps


def instrument(row):
    x, top, center, bottom = row
    ps = [20*(v-l)/(r-l) for v,l,r in product(box(x), box(X0), box(X20))]
    fs = [1-F(".08")*(v-l)/(r-l) for v,l,r in
          product((top-EPS, bottom+EPS), box(Y1), box(Y92))]
    check(X0+EPS < X20-EPS and Y1+EPS < Y92-EPS, "axis directions")
    check(top+EPS < center-EPS and center+EPS < bottom-EPS, "bar order")
    return min(ps), max(ps), min(fs), max(fs)


def geometry():
    print("Room-temperature geometry | nonincreasing area assumed between rows")
    for name, a in zip(("LAO", "SLAO", "YAO"), series("3.787 3.756 3.720")):
        print(" ", name, "nominal", dec(a,3), "A vs 3.845 A:", dec(strain(a)), "%")
    p1, p2, p3 = [instrument(row) for row in GREEN]
    for row, data in zip(GREEN, (p1,p2,p3)):
        print("  p (GPa)", enclosure(*data[:2]), "A/A0 ~", dec(area(row[2])),
              "with bars", enclosure(*data[2:]))
    check(p1[1] < F("17.2") < p2[0] and p2[1] < F("18.9") < p3[0],
          "transport pressures not bracketed")
    check(p1[2] > p2[3] and p2[2] > p3[3], "ordering of area bars")
    for p, left, right in (("17.2",p1,p2), ("18.9",p2,p3)):
        lo, hi = right[2], left[3]
        fl, fh = root_bounds(lo)[0], root_bounds(hi)[1]
        check(F(".964") < fl < fh < F(".970"), "linear strain envelope")
        print(" ", p, "GPa: A/A0", enclosure(lo,hi), "linear strain (%)",
              enclosure(100*(fl-1),100*(fh-1)))
        for name, sq in (("3.845 A",A0*A0), ("monoclinic",AM2)):
            low, high = root_bounds(lo*sq)[0], root_bounds(hi*sq)[1]
            check(F("3.700") < low < high < F("3.731") < F("3.756"), "film spacing")
            if p == "17.2":
                check(F("3.710") < low < high < F("3.730"), "first spacing")
            print("    ", name, "reference, a_eq (A)", enclosure(low,high))
    check(p2[2]*A0**2 < F("3.720")**2 < p1[3]*A0**2, "nominal YAO comparison")
    print("  Nominal YAO in 17.2 GPa bracket for 3.845 A. Coherence not inferred.")
    reject("SLAO matches first pressure bracket", "exceeds upper endpoint",
           lambda: check(F("3.756")**2 <= p1[3]*A0**2, "exceeds upper endpoint"))


# Jiang et al. Fig. S19, energies P, B, R, H in that order.
Y0, Y175 = series("37.3873 248.3639")
E_ROWS = [series(s) for s in (
    "37.3873 165.985 85.0848 249.2672",
    "37.3873 98.373 123.7228 205.7332",
    "37.3873 75.898 199.6238 254.4232")]
T155, T175 = series("27.1096 260.1512")
THETA_Y = [F("254.0688")-dy for dy in
           series("0 58.749 93.106 128.631 159.424 187.280 216.698")]


def gaps(row):
    p,b,r,h = row
    return b-p, r-p, h-p, h-b, h-r, h+p-b-r


def quartic_lower(dm, dz, qm, qz, de, dt):
    # dm,dz = R-P on the same S19B scale. qm,qz = 180 - S19A angle.
    # Each state gets its own energy allowance. Angular allowances apply
    # once to each bend in addition to the coordinate uncertainty.
    check(de >= 0 and dt >= 0 and min(dm[0],dz[0]) > 2*de
          and min(qm[0],qz[0]) > dt, "nonpositive quartic input")
    return ((dm[0]-2*de)/(dz[1]+2*de)
            * ((qz[0]-dt)/(qm[1]+dt))**4)


def structural():
    print("S19A central apical angles (deg), -3 to +3 percent")
    angles = [155+20*(y-T155)/(T175-T155) for y in THETA_Y]
    print(" ", " ".join(dec(t,3) for t in angles))
    check(T155+EPS < T175-EPS and Y0+EPS < Y175-EPS, "S19 axes")
    bends = []
    for y in THETA_Y:
        values = [25-20*(v-l)/(r-l)
                  for v,l,r in product(box(y), box(T155), box(T175))]
        bends.append((min(values),max(values)))
    check(all(a[1]<b[0] for a,b in zip(bends,bends[1:])), "sampled bend order")
    qm, qz = bends[1], bends[3]
    print("  180-angle (deg) at -2%, 0%:", enclosure(*qm), enclosure(*qz))
    print("S19B central meV on common plot basis: B-P R-P H-P H-B H-R H+P-B-R")
    all_ranges = []
    for s,row in zip((-2,0,2),E_ROWS):
        energies = tuple(175*(y-Y0)/(Y175-Y0) for y in row)
        print(" ", s, " ".join(dec(x,3) for x in gaps(energies)))
        trials = []
        for v in product(*(box(y) for y in row), box(Y0), box(Y175)):
            trials.append(tuple(175*g/(v[5]-v[4]) for g in gaps(v[:4])))
        ranges = [(min(z),max(z)) for z in zip(*trials)]
        check(all(a>0 for a,b in ranges), "positive S19B differences")
        all_ranges.append(ranges)
    m,z,p = all_ranges
    check(m[4][0] > F("1.99")*z[4][1] and z[4][0] > p[4][1], "H-R order")
    check(m[3][1] < z[3][0] and z[3][1] < p[3][0], "H-B order")
    for label,idx in (("R-P",1),("H-R",4)):
        print(" ", label, "at -2%, 0%:", enclosure(*m[idx]), enclosure(*z[idx]))
    for de,dt,want in [(0,F(".1"),F("3.10")), (5,F(1),F("1.17"))]:
        lower = quartic_lower(m[1], z[1], qm, qz, de, dt)
        check(lower > want, "quartic test")
        # Normalizing all energies and allowances by the same factor cancels.
        check(quartic_lower(tuple(v/2 for v in m[1]), tuple(v/2 for v in z[1]),
                            qm,qz,F(de,2),dt) == lower, "energy rescaling")
        print("  K(-2%)/K(0) >", dec(want,2), "lower estimate", enclosure(lower,lower),
              "allowances", de, "meV/state,", dec(dt,1), "deg/bend")
    reject("constant effective quartic in wider test", "required ratio exceeds one",
           lambda: check(lower <= 1, "required ratio exceeds one"))


# Zhao and Botana, Fig. 4. Signed pixel differences EF-row minus
# band-row for the bonding (L), antibonding (U), and odd (N) levels.
PANELS = [
    ("-3%", 557, 829, 698, 503, 450, (-28,202,64)),
    ("30 GPa", 554, 696, 701, 370, 451, (2,279,123)),
    ("+3%", 551, 651, 698, 370, 450, (11,252,124))]
D = F(".12")
WIDE = F(".20")


def vertices(panel, cap):
    # Corners in (x,y,z,1/s,d), represented by the original scale s.
    ends = (-cap,cap) if cap else (F(0),)
    return product(*(box(F(x),4) for x in panel[-1]), (120,122), ends)


def spectrum(v):
    """Invert the model with entries H12=H23=t>=0, H13=d."""
    x,y,z,s,d = v
    l,u,n = F(x)/s, F(y)/s, F(z)/s
    outer = n+d
    even = outer+d
    inner = l+u-even
    check(l < even < u and l < n < u, "invalid M-level identification")
    t2 = (even-l)*(u-even)/2
    check(even*inner-2*t2 == l*u and 2*outer+inner == l+u+n, "inversion")
    tr = l+u+n
    check(16*t2-(tr+2*d)**2 == -8*l*u-(3*even-l-u)**2, "PSD polynomial")
    return tr,t2


def costs(v):
    tr,t2 = spectrum(v)
    d = v[4]
    lo,hi = root_bounds(t2)
    b = tr+2*d
    check(b > 0 and lo > 0, "invalid cost domain")
    return ((4*lo-b)/3, (4*hi-b)/3, 1-b/(4*lo), 1-b/(4*hi))


def certify(v, delta, frac):
    tr,t2 = spectrum(v)
    b = tr+2*v[4]
    # Separate tests. Square only after checking the signs. The unsquared
    # margins have minima at vertices by geometric-mean concavity (proof.md).
    check(0 <= frac < 1 and delta >= 0 and b > 0, "invalid test")
    check(16*t2 > (b+3*delta)**2, "overstated mean-shift bound")
    check(16*(1-frac)**2*t2 > b*b, "overstated hopping bound")


def check_pressure_higher(compressed_t2, pressure_t2):
    check(pressure_t2 > compressed_t2, "30 GPa hopping is not larger")


def reversal():
    print("Reviewer check | independent d in [-0.20, 0.20] eV")
    comp = series("-32 206 60 120 +0.20")
    press = series("6 275 119 122 -0.20")
    for panel,point in zip(PANELS[:2],(comp,press)):
        check(point in vertices(panel,WIDE), "counterexample outside box")
        tr,t2 = spectrum(point)
        print(" ", panel[0], "(x,y,z,s,d)", *(int(q) for q in point[:4]),
              dec(point[4],2), "t^2", t2, "t", enclosure(*root_bounds(t2),9),
              "mean ~", dec(tr/3,9))
    tc,c2 = spectrum(comp)
    tp,p2 = spectrum(press)
    check(c2 == F(343,720) and p2 == F(41088,93025), "reviewer t^2 values")
    check(c2 > p2 and tp > tc, "expected reversal with ordered means")
    reject("pressure hopping always higher at |d| <= 0.20 eV", "30 GPa hopping is not larger",
           lambda: check_pressure_higher(c2,p2))


def electronic():
    print("I4/mmm M point | eV relative to each panel EF")
    spans = []
    for panel in PANELS:
        x,y,z = panel[-1]
        v = (F(x),F(y),F(z),121,F(0))
        tr,t2 = spectrum(v)
        print(" ",panel[0],"central d=0 L U N",*(dec(q/121) for q in v[:3]),
              "t",dec(root_bounds(t2)[0]),"mean",dec(tr/3))
        if panel == PANELS[0]:
            c = costs(v)
            check(F(".22230") < c[0] < c[1] < F(".22231") and
                  F(".25320") < c[2] < c[3] < F(".25321"), "central thresholds")
            print("  central PSD costs (mean eV, fractional cut)",dec(c[0]),dec(c[2]))
        vv = list(vertices(panel,D))
        means = [spectrum(a)[0]/3 for a in vv]
        tmin2 = min(spectrum(a)[1] for a in vv)
        # This is an analytic upper bound, not the maximum of vertex values.
        tmax2 = F((y-x+8)**2,8*120**2)
        spans.append((min(means),max(means),tmin2,tmax2))
        print("  mean",enclosure(min(means),max(means)), "t at |d| <= 0.12",
              enclosure(root_bounds(tmin2)[0],root_bounds(tmax2)[1]))
    comp,press,tens = spans
    gap = press[0]-comp[1]
    check(gap == F(827,2196) and gap > F(".37659") and tens[0]-comp[1] > F(".330"),
          "mean separation")
    check_pressure_higher(comp[3],press[2])
    hop_gap = root_bounds(press[2])[0]-root_bounds(comp[3])[1]
    check(hop_gap > F(".02064"), "hopping separation")
    print("  minimum 30 GPa minus -3% mean",gap,"eV (~"+dec(gap,10)+"), independent of d")
    print("  30 GPa minus -3% hopping > 0.02064 eV at |d| <= 0.12 eV")
    for panel in PANELS[:2]:
        for v in vertices(panel,WIDE):
            spectrum(v)
    reversal()


def psd_witness(tr,t2,d):
    # Exact including irrational t. The outer-odd eigenvalue is h-2d.
    # Even block has diagonals h and 2h and off-diagonal sqrt(2)*t.
    h = (tr+2*d)/4
    check(2*(h-d)+2*h == tr, "witness trace")
    check(h >= 0 and h >= 2*d and h*h >= t2, "non-PSD witness")


def psd_frontier():
    print("Compressed panel alone | PSD costs with freely adjustable diagonals")
    print("  |d| cap (eV), minimum mean lift (eV), minimum fractional hopping cut")
    for cap,lower,fraction in (("0",".18393",".21555"), (".12",".11291",".13219"),
                              (".20",".03177",".03845")):
        vv = list(vertices(PANELS[0], F(cap)))
        for v in vv:
            certify(v, F(lower), F(fraction))
            tr,t2 = spectrum(v)
            # At the cut threshold h=t' and at the lift threshold h=t.
            d = v[4]
            h = (tr+2*d)/4
            check(root_bounds(t2)[0] > 2*d, "mean-lift attainment")
            psd_witness(tr,h*h,d)
        bounds = [costs(v) for v in vv]
        best = tuple(min(c[j] for c in bounds) for j in range(4))
        check(best[1] < F(lower)+F(".00001") and best[3] < F(fraction)+F(".00001"),
              "tightness")
        print(" ",dec(F(cap),2),enclosure(*best[:2],9),enclosure(*best[2:],9))
    tight = (F(-24),F(198),F(68),122,D)
    check(costs(tight)[1] < F(".11292") and costs(tight)[3] < F(".13220"),
          "worst corner")
    reject("uniform 0.113 eV bound", "overstated mean-shift bound",
           lambda: certify(tight,F(".113"),0))
    reject("uniform 13.3% cut", "overstated hopping bound",
           lambda: certify(tight,0,F(".133")))

    # First loss of the fixed-trace obstruction. Search both root directions.
    edges = []
    for x,y,z,s,_ in vertices(PANELS[0],F(0)):
        a,b = root_bounds(-8*x*y)
        m = x+y-3*z
        check(a > abs(m), "nominal point outside roots")
        for sign in (1,-1):
            edges.append(((a+sign*m)/(6*s), (b+sign*m)/(6*s),sign,x,y,z,s))
    hit = min(edges)
    below,above = series(".225378308 .225378309")
    check(below < hit[0] < hit[1] < above and hit[2:] == (1,-24,198,68,122),
          "critical d")
    check(min(e[0] for e in edges if e != hit) > hit[1], "edge ordering")
    check((F(198-24+68,122)+2*hit[0])/4 > 2*hit[1], "endpoint attainable")
    for v in vertices(PANELS[0],above):
        tr,t2 = spectrum(v)
        check(tr+2*v[4] > 0 and tr > 6*v[4] and root_bounds(t2)[0] > 2*v[4],
              "domain through threshold")
    for v in vertices(PANELS[0],below):
        certify(v,0,0)
    print("  critical fixed-trace PSD cap",enclosure(*hit[:2],13),
          "eV (~"+dec(hit[0],9)+"), positive d at -24 198 68 122")
    v0 = (*tight[:4],below)
    v1 = (*tight[:4],above)
    psd_witness(*spectrum(v1),above)
    print("  PSD witness at d = 0.225378309 eV verified")
    reject("PSD witness at d = 0.225378308 eV", "non-PSD witness",
           lambda: psd_witness(*spectrum(v0),below))
    reject("strict obstruction through 0.225378309 eV", "overstated mean-shift bound",
           lambda: certify(v1,0,0))


def pdf_stream(path, number):
    # For the three specified arXiv PDFs only. No network access or PDF renderer.
    with open(path, "rb") as f:
        data = f.read(60_000_000)
    key = ("\n%d 0 obj\n" % number).encode()
    i = data.index(key)
    j = data.index(b"stream\n", i)
    header = data[i:j]
    check(b"/FlateDecode" in header, "unexpected PDF filter")
    n = int(re.search(rb"/Length (\d+)",header)[1])
    stream = zlib.decompressobj()
    result = stream.decompress(data[j+7:j+7+n], 3_000_000)
    check(stream.eof, "unexpected stream size or version")
    return result


def audit_pdfs(jiang,puphal,zhao):
    j = " ".join(pdf_stream(jiang,1142).decode("latin1").split())
    p = " ".join(pdf_stream(puphal,675).decode("latin1").split())
    for coord in (Y0,Y175,T155,T175):
        check(str(float(coord))+" cm" in j, "S19 tick missing")
    # Recover vector polyline vertices from absolute origin plus local displacements.
    for col,values in enumerate(zip(*E_ROWS)):
        if col == 0:
            check("395.2837 37.3873 cm 0 0 m" in j, "S19 zero")
            continue
        pat = (r"395\.2837 ("+re.escape(str(float(values[0])))+
               r") cm 0 0 m 109\.323 ([-.\d]+) l 218\.645 ([-.\d]+) l")
        found = re.search(pat,j)
        check(found is not None,"S19 energy path")
        start,d1,d2 = map(F,found.groups())
        check((start,start+d1,start+d2)==values, "energy transcriptions")
    curve = "38.8094 254.0688 cm 0 0 m "
    curve += " ".join("%s -%s l" % (x, str(float(THETA_Y[0]-y))) for x,y in
                      zip(("37.546","75.092","112.638","150.184","187.73","225.277"),
                          THETA_Y[1:]))
    check(curve in j, "S19 angle path")
    for token in ("344.402 232 m","472.652 232 m","341.598 174.828 m","341.598 226.277 m"):
        check(token in p, "pressure tick missing")
    for entry in GREEN:
        x,t,c,b = map(lambda n:str(float(n)),entry)
        check(f"{x} {b} m {x} {c} l" in p and f"{x} {c} m {x} {t} l" in p,
              "pressure error bar")
    for name,num,w,h,x0,yf,xyz in PANELS:
        rgb = pdf_stream(zhao,num)
        check(len(rgb)==3*w*h, "RGB dimensions")
        def black(x,y):
            i = 3*(w*y+x)
            return max(rgb[i:i+3]) < 80
        def count(y):
            return sum(black(x,y) for x in range(w))
        bottom = max(range(h-11,h-4), key=count)
        check(count(yf)>200 and count(89)>500 and count(bottom)>500,"plot frame or zero")
        check(120*5 <= bottom-89 <= 122*5, "pixel scale")
        for v in xyz:
            for x in (x0-5,x0+5):
                ys = [y for y in range(yf-v-6,yf-v+7) if black(x,y)]
                check(ys and abs(F(sum(ys),len(ys))-(yf-v))<=2,"M-point line center")
    print("PDF landmarks passed for S19, 4e and 4a-c (band assignments require interpretation).")


def main():
    if len(sys.argv) != 1:
        check(len(sys.argv)==5 and sys.argv[1]=="--audit-pdfs",
              "usage: verify_all.py [--audit-pdfs JIANG.pdf PUPHAL.pdf ZHAO.pdf]")
        audit_pdfs(*sys.argv[2:])
    geometry()
    structural()
    electronic()
    psd_frontier()
    print("PASS: numerical bounds conditional on stated data and models. No film transition was tested.")


if __name__ == "__main__":
    main()
