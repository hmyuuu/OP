#!/usr/bin/env python3
"""PC-2609. Offline verification of conditional inequalities and data reductions.

Inputs transcribed from the figures and tables identified in proof.md. No
statistical interpretation of digitization boxes. Stresses in MPa, times in s.
"""
import os
for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"

import sys
import math
from fractions import Fraction as F

if sys.flags.optimize:
    raise SystemExit("Run without -O or -OO")

def check(ok, why):
    if not ok:
        raise ValueError(why)

def negative(fn, why):
    try:
        fn()
    except ValueError as error:
        check(str(error) == why, "unrelated failure")
        print("Negative control rejected:", why)
        return
    raise RuntimeError("negative control was accepted")

# Each row is (nominal axial rate in 1e-6/s, lower and upper axial stress,
# upper and lower bar rows from Lu Fig.12, then x,y in each of Derlet and
# Maass Fig.1a and b, in hundredths of the PDF stream coordinates).
# Missing plotted point in b at 683 K is not used in the normalization.
data = {
    623: [
        (32,51,90,428,507,185051,623452,433107,565348),
        (100,135,190,308,351,191375,643230,451543,572017),
        (320,340,450,168,201,197776,664616,471397,577766),
        (1000,590,740,88,112,204177,677341,483048,590989),
        (3200,700,910,55,84,210577,681979,487303,611839)],
    643: [
        (100,6,16,711,834,191375,579069,392174,568567),
        (200,19,34,589,665,195246,599651,411069,565156),
        (1000,95,140,356,407,204100,635794,444606,567264),
        (5000,310,400,188,216,213069,662202,469021,578226),
        (10000,470,600,122,149,216902,672090,478143,584282),
        (40000,625,790,78,103,224644,678759,484275,608083)],
    663: [
        (1000,6,14,733,833,204177,576654,390104,567341),
        (5000,39,62,490,549,213069,615404,425711,567494),
        (32000,160,245,267,322,223340,648711,456564,577459),
        (100000,250,360,205,251,229626,658369,465571,593250)],
    683: [
        (10000,10,18,690,760,216902,584741,None,None),
        (100000,98,143,353,402,229626,636369,445219,565080),
        (320000,205,300,234,282,236142,654153,461470,574316)]
}
# MPa s. Inferred from the two-panel normalization, not independent measurements.
E = {623:730000, 643:43000, 663:3700, 683:400}
A, B = F(97,100), F(103,100)
root3 = math.sqrt(3)

def rate(t,i):
    return F(data[t][i-1][0],10**6)

def box(t,i):
    n,lo,hi = data[t][i-1][:3]
    return A*F(n,10**6), B*F(n,10**6), F(lo), F(hi)

def reduction():
    print("Lu and Derlet-Maass plot checks. e in 1/s, axial S in MPa, eta0 in Pa s")
    for t,rows in data.items():
        vals = []
        for i,(_,lo,hi,top,bot,x,y,u,v) in enumerate(rows,1):
            # This part just checks the numerical reading, not the original image.
            el,eh,_,_ = box(t,i)
            e = 10**(-8+12*(x-140246)/153311)
            s = 10**(1+(y-576846)/55192)
            check(el<e<eh and lo<s<hi, "figure a outside box")
            check(lo < 10**(2+(405-bot-5)/371.5) and
                  hi > 10**(2+(405-top+5)/371.5), "Lu bar not covered")
            if u is None:
                print(f"{t} {i}  {e:.5g}  {s:.2f}  unpaired")
                continue
            sh = 10**(2*(u-351048)/102220)
            r = 10**(-2*(v-565195)/98923)
            est = s/(3*e*r)
            check(abs(sh*root3/s-1)<0.02, "stress mismatch across panels")
            check(abs(est/E[t]-1)<0.025, "normalization mismatch")
            vals.append((r,s/root3))
            print(f"{t} {i}  {e:.5g}  {s:.2f}  r={r:.4f}  {est*1e6:.4g}")
        for q in (0.5,0.4):
            j = next((i for i,(r,s) in enumerate(vals) if r<q),len(vals))
            check(j>0 and all(r<q for r,s in vals[j:]),"ambiguous central crossing")
            a = vals[j-1][1]
            b = vals[j][1] if j<len(vals) else math.inf
            print(f"  central q={q} shear bracket ({a:.3f}, {b:.3f}) MPa")

def bracket(t,i,j,width):
    # Returns open interval of admissible levels and axial stress bounds.
    _,ei,si,_ = box(t,i)
    upper = si/(3*ei*E[t]*(1+width))
    if j is None:
        return F(0),upper,si,None
    ej,_,_,sj = box(t,j)
    lower = sj/(3*ej*E[t]*(1-width))
    return lower,upper,si,sj

def show_brackets(q,width,indices):
    blist = {}
    for t,(i,j) in indices.items():
        l,u,lo,hi = bracket(t,i,j,width)
        check(l < q < u, "level not certified")
        blist[t]=(l,u,lo,hi)
        end = 'infinity' if hi is None else f"{hi/root3:.4f}"
        print(f"  {t}  levels ({float(l):.6f}, {float(u):.6f})  shear ({lo/root3:.4f}, {end})")
    return blist

def scaling(t,blist,width,gmin,dmax):
    r = blist[t][2]/blist[663][3]
    v = (1-width)*E[t]/((1+width)*E[663])
    # G needed for delta=7/5. At G<=6/5 check delta < dmax by integer powers.
    check(gmin**7 < r**5*v**2, "insufficient power-law gap")
    g = F(6,5)
    check(v>g and (v/g)**dmax.numerator > (v/r)**dmax.denominator, "exponent bound")
    print(f"  {t}/663  R>{r}  V>={float(v):.5f}  g_needed>{float(r**5*v**2)**(1/7):.6f}"
          f"  delta_max(g<=1.2)={math.log(v/r)/math.log(v/g):.6f}")

def allowed_curve(t,plateau,stresses,q,target,rate_override=None):
    # Witness knots for monotone stress, nonincreasing viscosity in the rate.
    check(len(stresses)==len(data[t]),"missing knot")
    knots = []
    for i,s in enumerate(stresses,1):
        e = (rate_override or {}).get(i,rate(t,i))
        a,b,l,h = box(t,i)
        check(a<=e<=b and l<=s<=h, "knot outside observation")
        knots.append((e,F(s)))
    knots.append((target/(3*q*plateau),target))
    knots.sort()
    e0,s0 = knots[0]
    knots.insert(0,(s0/(6*plateau),s0/2))
    for (e,s),(f,z) in zip(knots,knots[1:]):
        check(0<e<f and 0<s<z, "non-increasing stress")
        check(s*f>=z*e, "viscosity increases")
    check(sum(s==3*q*plateau*e for e,s in knots)==1, "nonunique level")

def stress_tests():
    print("\nInterval results (MPa)")
    q,w = F(2,5), F(1,10)
    print("q=0.40, plateau +/-10%")
    bl = show_brackets(q,w,{623:(3,4),643:(4,6),663:(2,4),683:(3,None)})
    check(max(a for a,b,c,d in bl.values())<F(39,100) and
          min(b for a,b,c,d in bl.values())>F(42,100),"common level range")
    scaling(623,bl,w,F(41,10),F(1049,1000))
    scaling(643,bl,w,F(171,100),F(1161,1000))
    print("q=0.50, plateau +/-10%")
    half = show_brackets(F(1,2),w,{623:(2,4),643:(3,6),663:(2,4)})
    scaling(623,half,w,F(212,100),F(1238,1000))
    print("q=0.45, plateau +/-20%")
    wide = show_brackets(F(45,100),F(1,5),{623:(2,4),643:(3,6),663:(2,4)})
    scaling(623,wide,F(1,5),F(2),F(1248,1000))
    # Simultaneous sharpness of the lower stress and modulus-ratio limits.
    for eps in (F(1),F(1,1000000)):
        allowed_curve(623,657000,[60,160,340,660,800],q,340+eps)
        allowed_curve(663,4070,[11,50,200,360],q,360-eps)
        allowed_curve(623,657000,[60,160,390,740,800],q,740-eps)
        allowed_curve(663,4070,[10,39,160,300],q,39+eps,{3:box(663,3)[1]})
    allowed_curve(643,43000,[12,24,117,352,530,700],q,F(580))
    allowed_curve(683,400,[11,108,250],q,F(320))
    q=F(1,2)
    allowed_curve(623,803000,[60,160,350,660,800],q,F(200))
    allowed_curve(623,657000,[60,160,390,660,800],q,F(500))
    allowed_curve(663,4070,[11,50,200,360],q,F(300))
    print("Both signs at q=0.40 and 0.50 and limiting ratio constructions pass.")
    q=F(2,5)
    negative(lambda:allowed_curve(623,657000,[60,160,340,660,800],q,F(339)),
             "non-increasing stress")

def unanchored():
    # Only assume r>=f at the two low-rate observations, no absolute plateaus.
    a,b,l,_=box(623,1)
    _,d,k,_=box(623,2)
    u,v,h,j=box(663,2)
    z,_,_,s=box(663,4)
    check(s*v/(z*h)<F(1,2),"hot end not below half")
    ua,_,_,sa=box(623,5)
    check(sa*b/(ua*l)<F(1,5),"cold end not below half")
    print("Half level without absolute plateau anchors")
    for f,threshold in [(F('0.76'),F('1.2')),(F('0.80'),F('1.265'))]:
        H=j/(3*u*f)
        M=2*k/(3*d)
        for r,w in [(k/s,l/(3*b*H)),(3*a*f*M/s,M/H)]:
            check(r**5*w**2>threshold**7,"weak fractional plateau test")
            print(f"  f={float(f)}  R>{float(r):.6f}  V>={float(w):.5f}  g_needed>{float(r**5*w**2)**(1/7):.6f}")

def log_bounds(y):
    # Exact rational bounds on log(y) by the atanh series on [1,2].
    check(y>=1, "log argument")
    def small(x):
        z=(x-1)/(x+1)
        lo=2*sum(z**(2*k+1)/(2*k+1) for k in range(15))
        return lo,lo+2*z**31/(31*(1-z*z))
    n=0
    while y>=2:
        y/=2
        n+=1
    a,b=small(F(2))
    c,d=small(y)
    return n*a+c,n*b+d

def shape(t,i,j,k,p0,micro_min):
    # i is a lower-rate witness proving point j has thinned. k is the endpoint.
    _,ei,si,_=box(t,i)
    ej,_,_,sj=box(t,j)
    _,ek,sk,_=box(t,k)
    check(si*ej>sj*ei,"not necessarily thinning")
    R=sk/sj
    W=(ek/ej)/R
    H=10**6*sk/(3*ek)
    check(R>1 and W>1 and H>micro_min,"invalid extremes")
    # For p>=p0, R^p-1 >= x+x^2/2+x^3/6, x=p0 log R.
    x=p0*log_bounds(R)[0]
    check((x+x*x/2+x**3/6)*log_bounds(H)[0]>log_bounds(W)[1], "p bound")
    # For p>=1/2 a rational square-root lower bound suffices.
    scale=10**6
    y=F(math.isqrt(R.numerator*scale**2//R.denominator),scale)
    check(y*y<=R and (y-1)*log_bounds(H/micro_min)[0]>log_bounds(W)[1],"prefactor bound")
    print(f"{t} K  R_min={float(R):.6f}  W_max={float(W):.6f}  H_min={float(H):.5g} Pa s"
          f"  p<{float(p0):.3f} if eta_m<=1 Pa s, eta_m>{micro_min} Pa s if p>=1/2")

def shape_tests():
    print("\nPost-crossover tests")
    shape(623,1,3,4,F(13,100),300000000)
    shape(643,3,4,6,F(164,1000),5700000)
    a,_,_,sa=box(623,2)
    _,b,sb,_=box(623,4)
    c,_,_,sc=box(623,5)
    check(sa/(3*a)<657000, "plateau condition")
    check((b/a)**16 < (c/a)**11, "log-rate weight")
    check(sb**16>sa**5*sc**11, "convexity contradiction absent")
    print(f"623 K  eta_2 <= {float(sa/(3*a))*1e6:.6g} Pa s, convexity cap"
          f" {float(sa**5*sc**11)**(1/16):.4f} MPa < {sb} MPa")
    negative(lambda:check(sb**16<=sa**5*sc**11, "post-branch convexity fails"),
             "post-branch convexity fails")

# Proxy scales. J/(mol of atoms K) and cm^3/(mol of atoms) give MPa for T*S/v.
def calorimetric_range():
    # Concave entropy vs natural log(T), using the Gallino table anchors.
    C=F(222680)
    D=F('16.46')
    c=C/(597*F('20.5'))
    ll,lh=log_bounds(F(10**12*25000))
    al,ah=C/(597*lh),C/(597*ll)
    xl,xh=log_bounds(F(633,597))
    yl,yh=log_bounds(F(690,597))
    zl,zh=log_bounds(F(1198,597))
    check(ah+c*yh<D<al+c*zl,"infeasible calorimetric anchors")
    # Conservative interval arithmetic, including the shared 633 K value.
    lo=1+(D/(ah+c*xh)-1)*(yl-xh)/(zh-xl)
    hi=(ah+c*yh)/(al+c*xl)
    Q=F('30.9452')*690/(F('33.3271')*633)
    check(F('1.039')**2<Q*lo<Q*hi<F('1.076')**2,"concave entropy bound")
    print(f"  Vit-4 calorimetric scenario: S_597={float(al):.5f}, heat capacity gap={float(c):.5f}")
    print(f"  S690/S633 in [{float(lo):.6f}, {float(hi):.6f}] (rounded)")
    print(f"  B690/B633 in [{math.sqrt(Q*lo):.6f}, {math.sqrt(Q*hi):.6f}] (rounded)")
    print(f"  monotone entropy alone: B690/B633 >= {math.sqrt(Q):.6f} (rounded)")
    print(f"  log viscosity ratio at 1198 K: AG={float(C/(1198*D)):.5f} vs 1 Pa s reference={math.log(25000):.5f}")

def thermo():
    print("\nVitreloy 1  T  S_ex  v  T*S_ex/v  scale(G=34 GPa)  scale(AG+VFT,G=34 GPa)  eta_VFT")
    X={}
    ag={}
    for t,y,sc in [(623,F('613.5'),F('3.0')),(643,578,F('3.7')),
                   (663,F('544.5'),F('4.4')),(683,F('517.5'),F('4.9'))]:
        sex=(762-y)*F(10,496)
        check(abs(sex-sc)<F(1,20),"entropy rounding")
        v=60*(F('0.1583')+F('0.000008877')*t)
        # Rational VFT denominator L and corresponding AG energy.
        L=F(22*387,t-387)
        ag[t]=295110/L/v
        X[t]=(v,sc)
        print(f"  {t}  {float(sex):.4f}  {float(v):.5f}  {float(t*sc/v):.3f}"
              f"  {math.sqrt(34000*t*sc/v):.2f}  {math.sqrt(34000*ag[t]):.2f}"
              f"  {4e-5*math.exp(L):.4g}")
    vc,sc=X[623]
    vh,sh=X[663]
    R=F(340,360)
    xmin=F(663,623)*(sh-F('0.2'))/(sc+F('0.2'))*vc/vh
    check(R**2*xmin>F('1.24'),"entropy threshold")
    print(f"  g_needed for direct q tracking: excess nominal {float(R**2*663*sh*vc/(623*sc*vh)):.5f},"
          f" with entropy boxes {float(R**2*xmin):.5f}, AG+VFT {float(R**2*ag[663]/ag[623]):.5f}")
    # Correction for the smooth activation example, eta_m = 4e-5 Pa s.
    mult=log_bounds(F(657000*10**6)*25000)[0]/log_bounds(F(4070*10**6)*25000)[1]
    check(R**2*xmin*mult>F('1.439') and R**2*ag[663]/ag[623]*mult>F('1.204'),
          "smooth threshold")
    print(f"  smooth example, g_needed: excess boxes {float(R**2*xmin*mult):.5f},"
          f" AG+VFT {float(R**2*ag[663]/ag[623]*mult):.5f}")
    print("Vitreloy 4  T  G(GPa)  S_AG+VFT  scale(MPa)  relative to 633 K")
    for t,g in [(633,'33.3271'),(643,'33.00926'),(653,'32.2301'),
                (663,'31.72159'),(673,'31.44534'),(682,'31.37942'),(690,'30.9452')]:
        G=1000*F(g)
        ts=F(222680)*(t-376)/(F('22.1')*376)
        scale2=G*ts/10
        if t==633:
            ref=scale2
        print(f"  {t}  {g}  {float(ts/t):.4f}  {math.sqrt(scale2):.2f}  {math.sqrt(scale2/ref):.5f}")
    check(F('1.06')**2<scale2/ref<F('1.07')**2,"Vit-4 scale ratio")
    calorimetric_range()
    print("Lu pooled fit, q=0.5: %.3f MPa" % (root3*0.5*172/math.log(2)**(1/0.85)))

if __name__=='__main__':
    reduction()
    stress_tests()
    unanchored()
    shape_tests()
    thermo()
    print("\nPASS: conditional numerical checks, including negative controls.")
