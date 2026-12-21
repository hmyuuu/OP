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


def check(condition, message):
    if not condition:
        raise ValueError(message)


def reject(label, test):
    try:
        test()
    except ValueError as exc:
        print("Negative control rejected:", label, "-", exc)
        return
    raise RuntimeError("false certificate accepted: " + label)


def dec(x, digits=6):
    # Display only. Every decision below uses rationals or squared comparisons.
    return f"{float(x):.{digits}f}"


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
    check(top < center < bottom, "bar order")
    return min(ps), max(ps), min(fs), max(fs)


def geometry():
    print("Room-temperature geometric comparison")
    for a in series("3.787 3.756 3.720"):
        print("  nominal", dec(a,3), "A:", dec(strain(a)), "%")
    p1, p2, p3 = [instrument(row) for row in GREEN]
    for row, data in zip(GREEN, (p1,p2,p3)):
        print("  p~", dec(20*(row[0]-X0)/(X20-X0),3),
              "GPa, normalized area", dec(area(row[2])),
              "sensitivity", dec(data[2]), dec(data[3]))
    check(p1[1] < F("17.2") < p2[0] and p2[1] < F("18.9") < p3[0],
          "transport pressures not bracketed")
    check(p1[2] > p2[3] and p2[2] > p3[3], "ordering of area bars")
    for p, left, right in (("17.2",p1,p2), ("18.9",p2,p3)):
        lo, hi = right[2], left[3]
        fl, fh = root_bounds(lo)[0], root_bounds(hi)[1]
        check(F(".964") < fl < fh < F(".971"), "strain envelope")
        print(" ", p, "GPa: relative change (%)", dec(100*(fl-1)), dec(100*(fh-1)))
        for name, sq in (("table",A0*A0), ("monoclinic",AM2)):
            low, high = root_bounds(lo*sq)[0], root_bounds(hi*sq)[1]
            check(F("3.700") < low < high < F("3.731") < F("3.756"), "film spacing")
            if p == "17.2":
                check(F("3.710") < low < high < F("3.730"), "first spacing")
            print("    ", name, "reference (A)", dec(low), dec(high))
    reject("SLAO matches first pressure bracket",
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


def structural():
    print("S19A apical angle (deg) from -3 to +3 percent")
    angles = [155+20*(y-T155)/(T175-T155) for y in THETA_Y]
    print(" ", " ".join(dec(t,3) for t in angles))
    for y,t in zip(THETA_Y, angles):
        for v,l,r in product(box(y), box(T155), box(T175)):
            check(abs(155+20*(v-l)/(r-l)-t) < F(".02"), "angle digitization")
    print("S19B meV/source cell: B-P R-P H-P H-B H-R H+P-B-R")
    all_ranges = []
    for s,row in zip((-2,0,2),E_ROWS):
        energies = tuple(175*(y-Y0)/(Y175-Y0) for y in row)
        print(" ", s, " ".join(dec(x,3) for x in gaps(energies)))
        trials = []
        for v in product(*(box(y) for y in row), box(Y0), box(Y175)):
            trials.append(tuple(175*g/(v[5]-v[4]) for g in gaps(v[:4])))
        ranges = [(min(z),max(z)) for z in zip(*trials)]
        check(all(a>0 for a,b in ranges), "energy order or mode competition")
        all_ranges.append(ranges)
    m,z,p = all_ranges
    check(m[4][0] > 136 and z[4][1] < F("68.2"), "rotation gap")
    check(m[1][0] > F("39.4") and z[1][1] < F("71.8"), "tilt gap")
    check(m[4][0] > F("1.99")*z[4][1] and z[4][0] > p[4][1], "rotation cost")
    check(m[3][1] < z[3][0] and z[3][1] < p[3][0], "tilt cost")
    check(180-angles[1] < F("10.57") and 180-angles[3] > F("16.56"), "angle bounds")
    for de,dt,want in [(0,F(".1"),F("3.10")), (5,F(1),F("1.17"))]:
        lower = ((F("39.4")-2*de)/(F("71.8")+2*de)
                 *((F("16.56")-dt)/(F("10.57")+dt))**4)
        check(lower>want, "quartic test")
        print("  effective quartic ratio >", dec(want,2), "with",
              "state/angle allowances", de, "meV", dec(dt,1), "deg")
    reject("constant effective quartic in wider test",
           lambda: check(lower <= 1, "required ratio exceeds one"))


# Zhao and Botana, Fig. 4. Signed pixel differences EF-row minus
# band-row for the bonding (L), antibonding (U), and odd (N) levels.
PANELS = [
    ("-3%", 557, 829, 698, 503, 450, (-28,202,64)),
    ("30 GPa", 554, 696, 701, 370, 451, (2,279,123)),
    ("+3%", 551, 651, 698, 370, 450, (11,252,124))]
D = F(".12")


def vertices(panel, cap):
    xyz = panel[-1]
    return product(*(box(F(x),4) for x in xyz), (120,122), (-cap,cap))


def spectrum(v):
    x,y,z,s,d = v
    l,u,n = x/s, y/s, z/s
    o = n + 2*d
    check(l < o < u and l < n < u, "invalid M-level identification")
    t2 = (o-l)*(u-o)/2
    i = l+u-o
    check(o*i-2*t2 == l*u, "inversion determinant")
    return l+u+n, t2


def costs(v):
    tr,t2 = spectrum(v)
    d = v[4]
    lo,hi = root_bounds(t2)
    b = tr+2*d
    check(b > 0, "nonpositive adjusted trace")
    return ((4*lo-b)/3, (4*hi-b)/3, 1-b/(4*lo), 1-b/(4*hi))


def certify(v, delta, frac):
    tr,t2 = spectrum(v)
    b = tr+2*v[4]
    # Compare 4t with b + 3 delta, and 4(1-frac)t with b.
    check(0 <= frac < 1 and delta >= 0 and b > 0, "invalid test")
    check(16*t2 > (b+3*delta)**2, "overstated mean-shift bound")
    check(16*(1-frac)**2*t2 > b*b, "overstated hopping bound")


def electronic():
    print("M-point model, central readings, d = 0 (eV)")
    spans = []
    for panel in PANELS:
        x,y,z = panel[-1]
        v = (F(x),F(y),F(z),121,F(0))
        tr,t2 = spectrum(v)
        print(" ",panel[0],"L U N",*(dec(q/121) for q in v[:3]),
              "t",dec(root_bounds(t2)[0]),"mean",dec(tr/3))
        if panel == PANELS[0]:
            c = costs(v)
            check(F(".22230") < c[0] < c[1] < F(".22231") and
                  F(".25320") < c[2] < c[3] < F(".25321"), "central thresholds")
            print("  central thresholds (mean eV, fractional cut)",dec(c[0]),dec(c[2]))
        vv = list(vertices(panel,D))
        means = [spectrum(a)[0]/3 for a in vv]
        tmin2 = min(spectrum(a)[1] for a in vv)
        tmax2 = F((y-x+8)**2,8*120**2)
        spans.append((min(means),max(means),tmin2,tmax2))
        print("  box mean",dec(min(means)),dec(max(means)),
              "t enclosure",dec(root_bounds(tmin2)[0]),dec(root_bounds(tmax2)[1]))
    comp,press,tens = spans
    check(press[0]-comp[1] > F(".376") and tens[0]-comp[1] > F(".330"), "centroid")
    check(press[2] > F(".7218")**2 and comp[3] < F(".7013")**2, "hopping contrast")
    print("  pressure minus compressed mean lower endpoint",dec(press[0]-comp[1]))
    # Yang et al. Table 1, separate 40 GPa model. Transfer hoppings only.
    ty = abs(F("-.684")-4*F(".036"))
    dy = F("-.087")
    target = (4*ty-2*dy)/3
    check(ty == F(".828") and target == F("1.162") and
          target-comp[1] > F(".4675"), "40 GPa hopping transfer")
    print("  40 GPa hopping transfer: required mean",dec(target),
          "minimum increment",dec(target-comp[1]))
    print("Robust frontier: |d| cap, infimum mean lift (eV), infimum fractional cut")
    for cap,lower,fraction in (("0",".18393",".21555"), (".12",".11291",".13219"),
                               (".20",".03177",".03845")):
        vv = list(vertices(PANELS[0], F(cap)))
        for v in vv:
            certify(v, F(lower), F(fraction))
            tr,t2 = spectrum(v)
            # The optimal diagonals reach the upper bound at either threshold.
            check(2*v[4] < root_bounds(t2)[0] and 8*v[4] < tr+2*v[4],
                  "attainment condition")
        bounds = [costs(v) for v in vv]
        best = tuple(min(c[j] for c in bounds) for j in range(4))
        check(best[1] < F(lower)+F(".00001") and best[3] < F(fraction)+F(".00001"),
              "tightness")
        print(" ",cap,dec(best[0],8),dec(best[2],8))
    tight = (F(-24),F(198),F(68),122,D)
    check(costs(tight)[1] < F(".11292") and costs(tight)[3] < F(".13220"),
          "worst corner")
    reject("uniform 0.113 eV bound",lambda: certify(tight,F(".113"),0))
    reject("uniform 13.3% cut",lambda: certify(tight,0,F(".133")))

    # First loss of strict obstruction when the direct-hop box widens.
    edges = []
    for x,y,z,s,_ in vertices(PANELS[0],F(0)):
        a,b = root_bounds(-8*x*y)
        m = x+y-3*z
        check(a > abs(m), "nominal point outside roots")
        for sign in (1,-1):
            edges.append(((a+sign*m)/(6*s), (b+sign*m)/(6*s),sign,x,y,z,s))
    hit = min(edges)
    check(F(".22537830") < hit[0] < hit[1] < F(".22537831") and
          hit[2:] == (1,-24,198,68,122), "critical d")
    check(min(e[0] for e in edges if e != hit) > hit[1], "edge ordering")
    check((F(198-24+68,122)+2*hit[0])/4 > 2*hit[1], "endpoint attainable")
    print("  critical symmetric |d| cap (eV)",dec(hit[0],9))


def witness(a,b,d,lam):
    # Diagonals after subtracting lam. Test all 1x1, 2x2, 3x3 minors.
    u,v,w = a-d,a+b,b-d
    diag = (u+lam,v+lam,w+lam)
    check(sum(diag)==2*(a+b-d)+3*lam, "trace mismatch")
    check(u-a+d == -a+v-b == d-b+w == 0, "equal-vector eigenstate")
    check(min(u,v,w,u*v-a*a,v*w-b*b,u*w-d*d) >= 0, "non-PSD witness")
    check(u*v*w+2*a*b*d-u*b*b-v*d*d-w*a*a == 0, "determinant")


def controls():
    witness(F(3,5),F(7,10),F(1,10),F(-1,5))
    witness(F(3,5),F(7,10),F(21,65),F(0))
    reject("witness past the PSD limit",lambda: witness(F(3,5),F(7,10),F(1,3),F(0)))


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
    controls()
    print("PASS: numerical bounds conditional on stated data and models. No film transition was tested.")


if __name__ == "__main__":
    main()
