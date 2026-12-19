#!/usr/bin/env python3
"""PC-2222. Offline checks with rational endpoints. Python 3, standard library.
Optional --audit-pdf verifies the digitization from source_kao.pdf (see proof).
No test depends on assert or external libraries. No network or output files.
"""
import hashlib
import math
import re
import sys
import zlib
from fractions import Fraction as Q

if not __debug__:
    raise SystemExit("Run without -O or -OO")

def check(ok, label):
    if not ok:
        raise ValueError(label)

def inside(value, lo, hi, label):
    check(Q(lo) < value < Q(hi), label)

def reject(label, fn):
    try:
        fn()
    except ValueError as e:
        check(str(e) == label, "unexpected control failure")
        print("  REJECTED:", label)
        return
    raise RuntimeError("negative control passed: " + label)

# Integer arithmetic for printed decimal rounding, including signs.
def fmt(x, n=6):
    m = round(Q(x) * 10**n)
    a, b = divmod(abs(m), 10**n)
    return ("-" if m < 0 else "") + str(a) + "." + str(b).zfill(n)

def f(c):
    return (2+c)*(1-c)**2/4

def cert_angle(c, low, high):
    # On (0, pi), cos is decreasing. Use a cosine Taylor enclosure.
    def cosine(deg):
        x = Q(deg)*piL/180
        check(0 < x < 3, "Taylor range")
        p = sum((-1)**j*x**(2*j)/math.factorial(2*j) for j in range(15))
        err = x**30/math.factorial(30) + Q(deg)*(piU-piL)/180
        return p-err, p+err
    check(cosine(low)[0] > c > cosine(high)[1], "angle certificate")

def atan_bounds(n):
    a = sum(Q((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(20))
    return a, a+Q(1, 41*n**41)

def log_bounds(x):
    z = (Q(x)-1)/(Q(x)+1)
    check(0 < z < 1, "log range")
    a = 2*sum(z**(2*j+1)/(2*j+1) for j in range(26))
    return a, a+2*z**53/(53*(1-z*z))

# Machin formula and ln(10) = 3 ln 2 + ln(5/4).
p, P = atan_bounds(5)
r, R = atan_bounds(239)
piL, piU = 16*p-4*R, 16*P-4*r
p, P = log_bounds(2)
r, R = log_bounds(Q(5,4))
lnL, lnU = 3*p+r, 3*P+R
check(0 < piU-piL < Q(1,10**26), "pi")
check(0 < lnU-lnL < Q(1,10**25), "log")

# The inputs below are digitizations of the arXiv version, independent of
# the rate estimates. Coordinates are before the common y-translation.
PDF_SHA = "d8d48ed3ec14cbdc64ababd6789d45cbc2429511f493521f1c0d1a7f741e6f77"
TICKS = [
    ("107.777","-185.34","100"), ("226.461","-185.34","300"),
    ("78.063","-155.715","0.1"), ("78.063","-37.031","0.5"),
    ("256.086","-159.918","5"), ("256.086","-32.828","30")]
VERTICES = [
    ("167.121","-62.824","-101.887"),
    ("181.883","-69.832","-100.391"),
    ("196.742","-76","-98.43")]
# threshold, top count, two orthogonal unscaled widths, side count, W, H
MASK = [(5,46438,3473,1574,67687,956,366),
        (20,41378,3471,1570,59369,956,365),
        (40,37546,3468,1567,52450,954,363),
        (60,30672,3461,1558,41502,951,362),
        (80,20417,3449,1551,28603,946,358)]

def audit_pdf():
    with open("source_kao.pdf","rb") as handle:
        blob = handle.read(10000000)
    check(hashlib.sha256(blob).hexdigest() == PDF_SHA, "arXiv PDF digest")
    def stream(number):
        marker = ("\n%d 0 obj" % number).encode()
        start = blob.index(marker) + len(marker)
        cut = blob.index(b"stream\n", start)
        check(b"/FlateDecode" in blob[start:cut], "compression")
        return zlib.decompress(blob[cut+7:blob.index(b"endstream",cut)])
    plot = " ".join(stream(241).decode("ascii").split())
    for x,y,label in TICKS:
        pos = plot.index(x+" "+y+" m")
        check("("+label+")Tj" in plot[pos:pos+250], "axis "+label)
    first, second = plot.split("(Surf)Tj")[1:3]
    for part,col in ((first,1),(second,2)):
        line = part.split(" S Q",1)[0]
        for row in VERTICES:
            check(row[0]+" "+row[col]+" l" in line, "surface vertex")
    def stats(raw, k, a,b):
        check(len(raw) == 1280*1000*3, "raster dimensions")
        amin,bmin,amax,bmax,count = 99999,99999,-99999,-99999,0
        for i,(red,green,blue) in enumerate(zip(raw[::3],raw[1::3],raw[2::3])):
            if green-max(red,blue) > k:
                y,x = divmod(i,1280)
                u,v = a*x+b*y, a*y-b*x
                amin,amax = min(amin,u),max(amax,u)
                bmin,bmax = min(bmin,v),max(bmax,v)
                count += 1
        return count,amax-amin,bmax-bmin
    top,side = stream(168),stream(169)
    for k,*row in MASK:
        check(stats(top,k,4,-3)+stats(side,k,1,0)==tuple(row), "RGB extents")
    print("Source audit passed: SHA-256, Fig. 3 ticks and vertices, Fig. 1 RGB masks.")

def affine(x, a,b, idx):
    left,right = TICKS[a],TICKS[b]
    return (Q(left[2])+(Q(x)-Q(left[idx])) *
            (Q(right[2])-Q(left[2]))/(Q(right[idx])-Q(left[idx])))

def aspect(H,D):
    t = 2*Q(H)/D
    check(0 < t <= 1, "acute branch")
    return (1-t*t)/(1+t*t)

def geom():
    print("Kaolinite geometry (source summaries, no barrier inputs)")
    for m,(x,y,z) in zip((200,225,250),VERTICES):
        lam = affine(x,0,1,0)
        alpha = affine(y,2,3,1)
        h = affine(z,4,5,1)
        check(abs(lam-m)<Q(1,4), "abscissa")
        check(alpha>Q(".368"), "shape violation")
        print("  lambda, alpha, H(A):",fmt(lam),fmt(alpha),fmt(h))
        if m==225:
            inside(alpha,".389",".390","central shape")
            inside(h,"16.70","16.72","height")
    # Conservative allowances for coordinates only, no statistical meaning.
    # Perturb each ordinate by <=0.1 in PDF units. This bound uses
    # independent extremes for numerator and denominator.
    for y, u,v,low,high in [(row[1],2,3,".36",".42") for row in VERTICES]+[
            (VERTICES[1][1],2,3,".388",".391"),
            (VERTICES[1][2],4,5,"16.6","16.8")]:
        L,B=TICKS[u],TICKS[v]
        dy,span=Q(y)-Q(L[1]),Q(B[1])-Q(L[1])
        # With the data point between ticks the interpolated result
        # decreases with either tick coordinate, so both shift together.
        for shift in (Q("-0.2"),Q("0.2")):
            inside(Q(L[2])+(dy+shift)*(Q(B[2])-Q(L[2]))/span,
                   low,high,"tick robustness")
    alpha0 = Q(".388")
    portion = (alpha0-Q(1,4))/Q(3,4)
    check(portion==Q(".184"),"mixture")
    check((alpha0-Q(1,4))/3>Q(".214")**2,"RMS principal fraction")
    print("  Non-cap fraction lower bound at alpha >= 0.388:",fmt(portion))
    h=Q("16.71")
    L=Q("61.84")
    c=aspect(h,L-20)
    cert_angle(c,"77.23","77.24")
    inside(f(c),".33695",".33696","width prediction")
    low=f(aspect(Q("16.6"),L-14))
    high=f(aspect(Q("16.8"),L-26))
    inside(low,".2482",".2483","width sensitivity low")
    inside(high,".4517",".4518","width sensitivity high")
    print("  Span proxy f, sensitivity endpoints:",fmt(f(c)),fmt(low),fmt(high))
    for k,nt,w1,w2,ns,w,height in MASK:
        check(Q(w1,w2)>Q("2.20"),"top view elongated")
        side_c=aspect(height,w)
        inside(f(side_c),".301",".309","side proxy")
        if k==20:
            cert_angle(side_c,"74.73","74.74")
        print("  RGB threshold %2d, top ratio, side f:"%k,fmt(Q(w1,w2)),fmt(f(side_c)))
    # Nominal Ih molecular volume using 18.01528 g/mol.
    v=Q("18.01528")/(Q(".908")*Q(".602214076"))
    inside(v,"32.94","32.95","bulk volume")
    print("  Bulk v (A^3), span-cap volume (A^3):",fmt(v),
          fmt(piL*h*(h*h+3*((L-20)/2)**2)/6,2))
    def cosine(n,v,h,pi):
        q=3*n*v/(pi*h**3)
        return (q-2)/(q+1)
    cv=cosine(225,33,h,piL)
    cv_hi_f=cosine(225,33,h,piU)
    for t in (cv,cv_hi_f):
        cert_angle(t,"100.99","101.00")
        inside(f(t),".64125",".64126","count prediction")
    fmin=f(cosine(250,34,Q("16.6"),piL))
    inside(fmin,".56083",".56084","count bound")
    print("  Count proxy f, common-angle lower bound:",fmt(f(cv)),fmt(fmin))
    return f(c),f(cv),fmin

def rates(fw,fv,fmin):
    print("Published FFS inversion under equal prefactors")
    d=26-Q("5.9299")
    dlo=24-Q("6.5837")
    dhi=28-Q("5.2761")
    centre=1-d*lnL/80
    low=1-dhi*lnU/75
    high=1-dlo*lnL/85
    inside(centre,".42233",".42234","FFS central")
    inside(low,".30235",".30236","FFS lower")
    inside(high,".52820",".52821","FFS upper")
    check(low < fw < high < fmin < fv, "conditional comparison")
    check(fmin-high>Q(".0326"),"minimum discrepancy")
    print("  f, box endpoints:",fmt(centre),fmt(low),fmt(high))
    print("  Count minimum minus box maximum:",fmt(fmin-high))
    vratio=Q(225,500)
    check(vratio==Q(".45"),"size ratio")
    # To have f <= high, c >= -0.03764. This relaxes the upper
    # bound on h at fixed total volume, avoiding numerical root solving.
    c0=Q("-.03764")
    check(f(c0)>high,"inverse bound")
    check(3*250*34*(1-c0)<Q("16.252")**3*piL*(2+c0),"height tolerance")
    print("  For compatibility with the box, Hmean must be < 16.252 A.")
    pw = d-80*(1-fw)/lnL
    pv = d-80*(1-fv)/lnL
    floor=dlo-85*(1-fmin)/lnL
    inside(pw,"-2.97","-2.96","width prefactor")
    inside(pv,"7.60","7.61","count prefactor")
    check(floor>Q("1.204"),"prefactor minimum")
    print("  Required log10 prefactor ratios (span, count, count floor):",
          fmt(pw),fmt(pv),fmt(floor))
    print("  Separate sensitivities (-2, -3.7606 decades in enhancement):",
          fmt(1-(d-2)*lnL/80),fmt(1-(d-Q("3.7606"))*lnL/80))

# Polynomial identities are checked at more rational points than their
# degrees. Optimization of the disk is also checked by two routes.
def identities():
    for h in [Q(j,5) for j in range(1,10)]:
        d=1-h/3
        x=h*(Q(1,3)-h/4+h*h/20)/d
        z=h*h*((Q(1,2)-h/5)/d-((Q(2,3)-h/4)/d)**2)
        check(48*d*d*(x-z)==h*(2-h)**2*(4-h), "cap moments")
        check(0 < z <= x, "principal moments")
        if h==1:
            check(((x-z)/(2*x+z))**2==Q(225,2401),"hemisphere")
        c=1-h
        check(2*(1-c)-c*(1-c*c)==4*f(c),"cap area")
        check(3*h*h*d==4*f(c),"cap volume")
    for c in [Q(j,4) for j in range(-3,4)]:
        for t in [Q(j,5) for j in range(-4,5)]:
            check(4*(f(c)-f(t))==(t-c)*(3-c*c-c*t-t*t),"secant")
            # x = R/Rstar. Unit-radius cap at cosine t with uniform
            # coefficient c over its footprint. Identity after i) area
            # and ii) bulk terms are evaluated without using the deficit.
            x=Q(1)
            v=(1-t)**2*(2+t)*x**3/3  # V/pi
            area=2*x*x*(1-t)
            disk=x*x*(1-t*t)
            val=Q(3,4)*(area-c*disk-2*v)
            check(val==f(t)-Q(3,4)*(c-t)*(1-t*t),"footprint correction")
    print("Cap moments, cap energy, cubic secant identities passed.")

def threshold(c,m):
    return 1-max(c*c,(c*c+c*m+m*m)/3)

def score(c,m,b2,t):
    return f(t)-Q(3,4)*b2*(m-t)

def dual(c,m,u):
    # b^2 = 1-u^2. For positive t the interior root is a minimum.
    b2=1-u*u
    candidates={c,m}
    if c <= -u <= m:
        candidates.add(-u)
    return max((score(c,m,b2,t),t) for t in candidates)

def primal(c,m,u):
    # All stationary points along the three joined cap branches.
    b2=1-u*u
    values=[]
    for t,feasible in ((m,1-m*m<=b2),(c,1-c*c>=b2)):
        if feasible:
            # R=1, ice-water term, wall integral, -2V, in pi units
            wall=m*min(1-t*t,b2)+c*max(Q(0),1-t*t-b2)
            v=(1-t)**2*(2+t)/3
            values.append(Q(3,4)*(2*(1-t)-wall-2*v))
    for h in [1-u,1+u]:
        if b2*(1-m) <= h*h*(1+m) and h*h*(1+c) <= b2*(1-c):
            v=h*(h*h+3*b2)/6
            values.append(Q(3,4)*(b2+h*h-m*b2-2*v))
    return max(values)

def disks():
    print("Localized surface, exact minimax model")
    c,m=Q(0),Q(4,5)
    check(threshold(c,m)==Q(59,75),"threshold")
    b2=Q(1,4)
    small=max(score(c,m,b2,t) for t in (c,m)) # convex here
    check(small==Q(7,20),"small patch")
    check(f(c)-small==Q(3,20),"small patch gap")
    print("  Neutral background, contrast 4/5: threshold b^2 = 59/75")
    print("  b^2 = 1/4: f(angle) =",f(c),"barrier =",small)
    # For a half-filled disk of support with the same contrast,
    # the transfer theorem gives half the uniform-disk deficit.
    partial=f(c)-(f(c)-small)/2
    check(partial==Q(17,40),"half-filled")
    print("  Half area active, arbitrary placement in this disk:",partial)
    c2,m2,u2=Q(-4,5),Q(1,5),Q(3,5)
    pin,t=dual(c2,m2,u2)
    check((pin,t)==(Q(64,125),-u2) and primal(c2,m2,u2)==pin,"pinned")
    print("  Pinned: c* =",t,"f(angle) =",f(t),"barrier =",pin)
    n=0
    for i in range(-9,9):
        for j in range(i+1,10):
            a,z=Q(i,10),Q(j,10)
            B=threshold(a,z)
            check(0<B<=1-a*a,"radius bound")
            check(score(a,z,B,a)==max(f(z),f(a)-Q(3,4)*(1-a*a)*(z-a)),
                  "sharp lower endpoint")
            for k in range(20):
                u=Q(k,20)
                b2=1-u*u
                val,_=dual(a,z,u)
                check(val==primal(a,z,u),"primal-dual agreement")
                check((val==score(a,z,b2,a))==(b2<=B),"radius iff")
                n+=1
    print("  Direct cap branches vs scalar maximum and threshold:",n,"cases")
    print("Negative controls")
    reject("uncorrected 90-degree prediction",
           lambda: check(small==f(c),"uncorrected 90-degree prediction"))
    reject("arbitrary mixture of filled caps at alpha = 0.388",
           lambda: check(Q(".388")<=Q(1,4),
                         "arbitrary mixture of filled caps at alpha = 0.388"))
    def force_outer():
        a=Q(5,6)
        check(score(c,m,a,c)>=f(m),"outer formula above threshold")
    reject("outer formula above threshold", force_outer)


def dense():
    # Fine squares: q = +/-1/2, mean zero, L/Rstar = 1/1000.
    # k is an outward-rounded bound on K/Rstar = 1/(2000 sqrt(2)).
    k=Q("0.000353554")
    check(Q("0.000353553")**2 < Q(1,8000000) < k*k, "square constant")
    delta=Q(1,2)
    eta=3*k/delta**2
    a=3*k/2
    y=f(Q(0))
    lo=y*(1-2*eta)/(1+eta)
    hi=y+a+a*a/(12*y)
    check(Q(".49366")<lo<y<hi<Q(".50054"),"dense bound")
    print("Dense cells: verified 0.49366 < F < 0.50054")
    # Complete the square for the upper bound. For x >= 1 the
    # difference from the envelope is two nonnegative terms.
    for x in [Q(1),Q(5,4),Q(3,2),Q(2),Q(10)]:
        cost=y*(3*x*x-2*x**3)+a*x
        check(hi-cost==3*y*(x-1-a/(6*y))**2+2*y*(x-1)**3,
              "upper-envelope identity")
    # With y = f(c), the uniform surface and bulk contributions are 3y
    # and 2y. Check the lower bound after absorbing the area loss.
    check(lo==3*y/(1+eta)-2*y, "dense absorption")

def main():
    if sys.argv[1:]==["--audit-pdf"]:
        audit_pdf()
    elif sys.argv[1:]:
        raise SystemExit("usage: python3 verify_all.py [--audit-pdf]")
    rates(*geom())
    identities()
    dense()
    disks()
    print("PASS (arithmetic and model checks only)")

if __name__ == "__main__":
    main()
