#!/usr/bin/env python3
"""Reproduce the rate-level certificates for PC-008550 (revision 2). Python 3.9+, stdlib only.

Revision 2 adds a magnetization check that withdraws the crystal A
three-manifold model as an explanation of pure Sr2RuO4."""
from collections import deque
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt

# arXiv:2611.27240, figures 5 and 6b. Nominal K (LF: mT), error path x,
# marker y, upper and lower error path starts in local plot coordinates.
DATA = """\
A80 0.05 492.01 723.47 699 749.96
A80 0.25 694.04 819.51 795.04 845.04
A80 0.5 946.97 896.52 871.96 923.01
A80 0.75 1199.99 1084.48 1060.97 1110
A80 1 1453.02 1235.51 1212 1259.98
A80 1.25 1706.04 1374.52 1351.98 1398.99
A80 1.5 1960.04 1445.48 1423.03 1468.99
A80 1.75 2212.97 1527.49 1503.98 1551.96
A80 2 2465.99 1469.51 1446.97 1493.02
A200 0.05 492.01 783.47 738.03 830.04
A200 0.05 492.01 727.51 666.99 788.03
A200 0.2 643.04 787.5 741.98 833.99
A200 0.2 643.04 822.5 763.03 883.98
A200 0.4 845.96 783.47 738.03 830.04
A200 0.4 845.96 794.52 734.96 855.03
A200 0.6 1047.98 918.53 873.01 965.02
A200 0.6 1047.98 914.5 855.03 975.98
A200 0.8 1250.99 1060.53 1015.01 1107.02
A200 0.8 1250.99 1053.52 997.03 1110
A200 1 1453.02 1106.49 1060.97 1152.98
A200 1 1453.02 1163.5 1107.02 1219.98
A200 1.2 1655.04 1177.53 1107.02 1249.02
A200 1.2 1656.02 1198.5 1152.98 1244.98
A200 1.4 1857.96 1191.48 1145.96 1237.96
A200 1.6 2060.96 1350.49 1309.01 1394
A200 1.8 2262.99 1347.51 1304.97 1389.96
A200 2 2465.99 1326.46 1284.01 1369
A500 0.05 492.01 695.5 649.98 741.98
A500 0.2 643.04 801.53 756.01 848.02
A500 0.4 845.96 705.49 659.97 751.98
A500 0.6 1047.98 659.54 614.02 706.02
A500 0.8 1250.99 649.54 604.02 696.02
A500 1 1453.02 723.47 678.04 769.96
A500 1.2 1656.02 666.46 621.03 713.04
A500 1.4 1857.96 748.47 703.04 795.04
A500 1.6 2060.96 748.47 703.04 795.04
A500 1.8 2262.99 840.48 795.04 886.96
A500 2 2465.99 925.46 880.03 972.04
A1000 0.05 492.99 624.54 574.99 674.01
A1000 0.2 643.04 610.51 561.04 659.97
A1000 0.4 845.96 663.48 614.02 713.04
A1000 0.6 1047.98 585.51 535.96 634.98
A1000 0.8 1250.99 627.52 579.02 678.04
A1000 1 1453.02 610.51 561.04 659.97
A1000 1.2 1656.02 606.47 557.01 656.99
A1000 1.4 1857.96 723.47 674.01 773.99
A1000 1.6 2060.96 677.52 627.96 728.03
A1000 1.8 2262.99 673.48 624.98 724
A1000 2 2465.99 695.5 646.03 744.96
B200 0.05 492.01 2279.49 2228 2332.02
B200 0.2 643.04 2298.52 2245.98 2350.97
B200 0.4 845.96 2350.53 2298.96 2402.98
B200 0.6 1047.98 2566.47 2514.98 2619
B200 0.8 1250.99 2630.49 2578.04 2683.03
B200 0.9 1352 2410.52 2357.99 2462.97
B200 1 1453.02 2372.46 2320.97 2424.99
B200 1.1 1555.01 2622.51 2571.03 2674.96
B200 1.2 1656.02 2723.46 2671.98 2776
B200 1.32 1777.02 2783.54 2735.04 2832.04
B200 1.7 2161.98 2883.53 2828.01 2940.01
B200 1.9 2364.98 3014.47 2959.04 3070.96
B200 2 2465.99 2950.53 2903 3000
B80 0.05 492.01 2350.53 2298.96 2402.98
B80 0.2 643.04 2320.53 2268.96 2372.98
B80 0.4 845.96 2402.54 2350.97 2454.99
B80 0.6 1047.98 2428.5 2377.02 2481.04
B80 0.7 1149.97 2618.48 2566.99 2671.98
B80 0.8 1250.99 2816.52 2765.03 2868.97
B80 0.9 1352 2936.5 2888 2985
B80 0.95 1403 2965.53 2918 3015
B80 1 1453.02 3006.49 2959.04 3055.96
B80 1.05 1504.01 3096.48 3047.98 3144.98
B80 1.1 1555.01 3100.51 3052.01 3149.02
B80 1.15 1605.02 3137.53 3089.99 3186.99
B80 1.2 1656.02 3096.48 3047.98 3144.98
B80 1.25 1706.04 3122.53 3074.99 3172
B80 1.3 1757.03 3092.53 3045 3142
B80 1.4 1857.96 3152.52 3104.02 3201.03
B80 1.5 1960.04 3227.51 3179.01 3276.02
B80 1.6 2060.96 3111.48 3062.98 3159.98
B80 1.7 2161.98 3193.48 3144.98 3241.99
B80 2 2465.99 3327.5 3279.96 3376.97
LF 0.075 602 2285.49 2202 2371.01
LF 0.1 668 2443.54 2359.96 2528.97
LF 0.2 828.01 2634.48 2520.99 2749.03
LF 0.5 1039.99 3222.47 3145.99 3300.97
LF 1 1199.02 3347.54 3270.97 3426.04
LF 2 1359.02 3388.5 3312.02 3466.03
LF 5 1571 3413.5 3307.98 3521.02
LF 45 2078.02 3623.47 3554 3693.98
LF 55 2124.04 3583.47 3477 3690.04
LF 80 2211.02 3549.53 3444.02 3656.97
LF 200 2422.02 3469.54 3362.98 3576.02
"""
PAD = F("0.12")
SCALE = 10**26

# arXiv:cond-mat/0101367v1 (Minakata and Maeno), Fig. 1, page 6, content
# stream object 94, units before the 0.1 page scale. Pure Sr2RuO4 (x = 0),
# M/H at 10 kOe. Marker bounding-box centre x, y. Panel (a) H || c uses the
# '+' series (two sweeps, all symbols kept). Panel (b) H || ab uses the open
# triangle series. Only symbols in the 1.75-2.25 K and 9.5-10.5 K windows.
MAG = """\
C 1957.19 5468.07
C 1978.79 5468.07
C 1997.99 5468.07
C 2017.19 5468.07
C 2033.99 5465.67
C 2002.79 5417.67
C 1957.19 5468.07
C 1978.79 5468.07
C 1997.99 5468.07
C 2017.19 5465.67
C 2033.99 5465.67
C 2588.39 5420.07
C 2593.19 5420.07
C 2595.59 5420.07
C 2600.39 5420.07
C 2605.19 5420.07
C 2607.59 5420.07
C 2612.39 5417.67
C 2614.79 5417.67
C 2619.59 5417.67
C 2621.99 5417.67
C 2588.39 5417.67
C 2593.19 5417.67
C 2595.59 5417.67
C 2600.39 5417.67
C 2605.19 5417.67
C 2607.59 5417.67
C 2612.39 5417.67
C 2614.79 5417.67
C 2619.59 5417.67
C 2621.99 5417.67
AB 1952.39 4008.87
AB 1973.99 4004.07
AB 1993.19 4006.47
AB 2012.39 4006.47
AB 2029.19 4006.47
AB 2583.59 3956.07
AB 2585.99 3956.07
AB 2590.79 3956.07
AB 2593.19 3956.07
AB 2597.99 3956.07
AB 2602.79 3956.07
AB 2605.19 3956.07
AB 2609.99 3956.07
AB 2612.39 3953.67
AB 2617.19 3953.67
AB 2619.59 3953.67
"""
# x of the 1, 10 and 100 K ticks, y of M/H = 0, drawing units per 1e-3 emu/mol.
PANEL = {"C": (F("1735.19"), F("2606.39"), F("3479.99"), F("5037.27"), 360),
         "AB": (F("1730.39"), F("2601.59"), F("3472.79"), F("3225.27"), 720)}
LN10 = (F("2.302585092994045"), F("2.302585092994046"))
WINDOWS = ((F("1.75"), F("2.25")), (F("9.5"), F("10.5")))
PADM = F("0.02")   # per plotted symbol, in 1e-3 emu/mol
# Sr2RuO4 lattice constants in angstrom, Gardner et al., Physica C 252, 303
# (1995), Table 2: 5 K a=3.8627(4), c=12.7176(8); 300 K a=3.8720(3), c=12.7345(7).
# Low end: 5 K minus three sigma. High end: 300 K plus three sigma.
LATTICE = ((F("3.8615"), F("12.7152")), (F("3.8729"), F("12.7366")))
NA_CM3 = F("0.602214076")   # N_A * 1e-24 cm^3 per angstrom^3, exact SI


class Failed(Exception):
    pass


def check(ok, reason):
    if not ok:
        raise Failed(reason)


def floor(n, d):
    return n // d


def ceil(n, d):
    return -((-n) // d)


def digits(x, n=5, up=False):
    # Decimal display only. Truncate down, or round up as requested.
    a = F(x) * 10**n
    z = (ceil if up else floor)(a.numerator, a.denominator)
    return ("-" if z < 0 else "") + str(abs(z) // 10**n) + "." + str(abs(z) % 10**n).zfill(n)


def bracket(lo, hi, n=5):
    return "[" + digits(lo, n) + ", " + digits(hi, n, True) + "]"


@lru_cache(None)
def exp_bounds(x):
    """Taylor up to degree 20 on [0,1/8], geometric remainder, then square."""
    x = F(x)
    if x < 0:
        a, b = exp_bounds(-x)
        return 1/b, 1/a
    k = 0
    while x > F(1, 8):
        x /= 2
        k += 1
    term = s = F(1)
    for i in range(1, 21):
        term *= x/i
        s += term
    top = s + term*x/21 / (1-x/22)
    l = floor(s.numerator*SCALE, s.denominator)
    h = ceil(top.numerator*SCALE, top.denominator)
    for _ in range(k):
        l, h = l*l//SCALE, ceil(h*h, SCALE)
    return F(l, SCALE), F(h, SCALE)


def cosh_bounds(x):
    a, b = exp_bounds(x)
    c, d = exp_bounds(-x)
    return (a+c)/2, (b+d)/2


def parse(raw=DATA):
    rows = {}
    for line in raw.splitlines():
        k, *nums = line.split()
        t, x, y, top, bottom = map(F, nums)
        check(top < y < bottom and abs(top+bottom-2*y) < 4, "marker/bar disagreement")
        if k == "LF":
            z, scale = 3624, F("36.75")
            # 668 at 0.1 mT, 2262 at 100 mT. Nominal fields within 1%.
            ln10 = F("2.302585092994046")
            a, b = exp_bounds((x-668)*3*ln10/1594)
            check(F("0.99")*t < a/10 <= b/10 < F("1.01")*t, "LF abscissa")
        else:
            check(abs(x-441-F("1012.5")*t) < 2, "TF abscissa")
            z, scale = (1968, F("35.45")) if k[0] == "A" else (3858, F("37.30"))
        rows.setdefault(k, []).append((t, (z-y)/scale, (bottom-top)/(2*scale)))
    check({k:len(v) for k,v in rows.items()} ==
          dict(A80=9, A200=18, A500=11, A1000=11, B80=20, B200=13, LF=11), "series counts")
    return rows


def boxes(rows, k, bars=2):
    out = {}
    for t, y, e in rows[k]:
        a, b = y-bars*e-PAD, y+bars*e+PAD
        if t in out:
            a, b = max(a, out[t][0]), min(b, out[t][1])
        check(a < b, "repeated points incompatible")
        out[t] = a, b
    return out


def contrasts(rows, show=False):
    # Each entry is a coefficient, series, nominal temperature, matching index.
    A = [(1,"A80",".5",0), (-1,"A200","1.2",1), (-1,"A500",".2",0), (1,"A500","1.2",0)]
    B = [(1,"B200","1",0), (-1,"B80","1",0), (-1,"B200",".6",0),
         (1,"B80",".6",0), (-F(".26"),"B200","1.9",0)]
    check(80*F("1.202") < 200*F(".498"), "field scaling order")
    for label, terms in (("A order", A), ("B gap", B)):
        center = radius = norm = 0
        for c,k,t,j in terms:
            y,e = [(y,e) for u,y,e in rows[k] if u == F(t)][j]
            center += c*y
            radius += abs(c)*e
            norm += abs(c)
        margin = center-PAD*norm-2*radius
        critical = (center-PAD*norm)/radius
        check(margin > 0 and critical > F("2.35"), label+" not separated")
        if show:
            print(label, "central", digits(center), "two-bar minimum", digits(margin),
                  "critical multiplier", digits(critical), "uniform extra bias", digits(margin/norm))
    bb = boxes(rows,"B200")
    gap = bb[F(1)][0] - bb[F(".8")][1]
    check(gap > 1, "B nonmonotonicity")
    if show:
        print("B 200 mT rate at 1 K minus 0.8 K, minimum",digits(gap))


def shape(c=F(".26"), show=False):
    # h(z) = coth(z) - z csch^2(z). Small-x and large-x analytic tails.
    z = F(".84")
    a,b = exp_bounds(2*z)
    hp = 8*b/(b-1)**2 * (z*(b+1)/(b-1)-1)
    check(hp*5/2 > F(2,3), "small-x tail")
    # h(k/(2*N)) via E = exp(k/N). Recurrence rounded outward.
    N = 1200
    a,b = exp_bounds(F(1,N))
    al = floor(a.numerator*SCALE,a.denominator)
    bu = ceil(b.numerator*SCALE,b.denominator)
    low, high = [0], [0]
    l = u = SCALE
    last = ceil(4*N*42,25)
    for k in range(1,5*last+1):
        l, u = l*al//SCALE, ceil(u*bu,SCALE)
        # Both coth and csch^2 decrease with E.
        pl = (u+SCALE)*SCALE//(u-SCALE)
        ph = ceil((l+SCALE)*SCALE,l-SCALE)
        ql = (2*k*u*SCALE**2)//(N*(u-SCALE)**2)
        qh = ceil(2*k*l*SCALE**2,N*(l-SCALE)**2)
        low.append(pl-qh)
        high.append(ph-ql)
    check(SCALE-low[8*N] < c*low[8*N], "large-x tail")
    # Min D(y) over all cells intersecting [x,1.68x]. Rolling minimum.
    queue = deque()
    j = N//5
    slack = SCALE
    for i in range(N//5,4*N):
        while j < ceil((i+1)*42,25):
            lower = low[5*j]-high[2*(j+1)]
            while queue and queue[-1][1] >= lower:
                queue.pop()
            queue.append((j,lower))
            j += 1
        while queue[0][0] < i:
            queue.popleft()
        upper = high[5*(i+1)]-low[2*i]
        s = c*low[(26*i)//10] - upper + queue[0][1]
        check(s > 0, "Brillouin envelope fails")
        slack = min(slack,s)
    if show:
        print("h inequality, 4560 x-cells plus two tails, minimum mesh slack",digits(slack/SCALE,7))

@lru_cache(None)
def Q(t,m,outer):
    # Larger Q for impossibility, smaller for feasibility.
    x = F(m)*F("0.67172" if outer else "0.67171")/t
    l,u = cosh_bounds(x/5)
    a,b = cosh_bounds(x*F(".08"))
    return u/a if outer else l/b


def offsets(L,H,m,mono,outer):
    # Exact projection onto d = b_H - b_L in the unbounded-capacity closure.
    lo = max(-b for a,b in L.values())
    hi = min(b for a,b in H.values())
    for t in sorted(L.keys() & H.keys()):
        l,U = L[t]
        h,V = H[t]
        q = Q(t,m,outer)
        r = F(1) if mono else q
        lo = max(lo,h-q*U if h>=q*U else h/q-U)
        hi = min(hi,V-l/r if l<=r*V else r*V-l)
    return lo,hi


def phi(x,q,W):
    return W*q*x/(W+(q-1)*x)


def finite_feasible(L,H,m,W,beta,d):
    # For upward response a feasible y must obey x <= y <= Phi(x).
    check(beta >= 0 and beta+d >= 0, "offset sign")
    def clip(I,b):
        return max(F(0),I[0]-b),min(F(W),I[1]-b)
    for t in sorted(L.keys() | H.keys()):
        l,U = clip(L[t],beta) if t in L else (0,F(W))
        h,V = clip(H[t],beta+d) if t in H else (0,F(W))
        check(l < U and h < V and l < V and h < phi(U,Q(t,m,False),W),
              "capacity witness incompatible")


def finite_lower(L,H,m,W,cut,d):
    # At t=2 exclude beta >= cut. At t=1 exclude beta <= cut if cut>0.
    for t in ([2,1] if cut else [2]):
        q = Q(F(t),m,True)
        x = L[t][1]-cut
        check(0 < x < W and L[t][1] < W, "capacity domain")
        derivative_sign = q*W**2 - (W+(q-1)*x)**2
        check((derivative_sign > 0 if t==2 else derivative_sign < 0), "wrong branch")
        check(phi(x,q,W)-x < H[t][0]-L[t][1]-d, "capacity separation fails")


def magnetism(rows,show=False):
    for bars,lo,hi,mono in [
            (1,"4.46","4.48",False),(1,"16.54","16.55",True),
            (2,"3.40","3.41",False),(2,"8.87","8.89",True),
            (F("2.5"),"2.79","2.81",False),(F("2.5"),"5.69","5.71",True)]:
        L,H = (boxes(rows,k,bars) for k in ("B80","B200"))
        a,b = offsets(L,H,lo,mono,True)
        u,v = offsets(L,H,hi,mono,False)
        check(a > b and u < v, "unbounded moment bracket")
        if show:
            print("B bars",bars,"up" if mono else "either","M in ("+lo+", "+hi+")",
                  "upper witness d",digits((u+v)/2))
    L,H = boxes(rows,"B80"),boxes(rows,"B200")
    for mono,lower in [(False,"1.54"),(True,"5.02")]:
        for drop in sorted(L.keys() | H.keys()):
            A,C = ({t:e for t,e in Z.items() if t!=drop} for Z in (L,H))
            a,b = offsets(A,C,lower,mono,True)
            check(a>b, "single-temperature omission")
        if show:
            print("B deleting any one T,","up" if mono else "either","M >",lower)
    d = min(H[t][1]-L[t][0] for t in L.keys() & H.keys())
    check(d == H[F(".6")][1]-L[F(".6")][0], "offset pivot")
    for W,lo,hi,cut in [(45,"12.87","12.88",F("5.226")),(60,"10.78","10.80",F(0))]:
        finite_lower(L,H,lo,W,cut,d)
        finite_feasible(L,H,hi,W,cut,d-F(".0001"))
        if show:
            print("B up W =",W,"M in ("+lo+", "+hi+")","beta",digits(cut),
                  "d upper witness",digits(d-F(".0001")))
    energy_span(H,F("3.74"),show)


def energy_span(H,span,show=False):
    # s = 1/T. At s=1 the weights on 5/6 and 5/4 are 3/5 and 2/5.
    u,v,w = H[F("1.2")][1],H[F(1)][0],H[F(".8")][1]
    factor = exp_bounds(5*span**2/192)[1]
    check(v>max(u,w) and v**5 > u**3*w**2*factor, "energy curvature bound")
    if show:
        print("B 200 mT energy span / k_B >",digits(span,2),"K")


def three_states(B,t,zeeman=F("16.65"),g=F("6.75")):
    # Terms scaled by the weight of the in-plane level.
    a,b = exp_bounds((zeeman*B-3)/t)
    c,d = exp_bounds((-zeeman*B-3)/t)
    r,s = exp_bounds(-F("2.04")/t)
    j,k = F(".85")*(a+c),F(".85")*(b+d)
    base,amp = F("3.28")*B,F("33.51")
    lo = base + amp*(1+j)/(1+j+g*s)
    hi = base + amp*(1+k)/(1+k+g*r)
    ml = F(".85")*(a-d)/(1+k+g*s)
    mh = F(".85")*(b-c)/(1+j+g*r)
    return lo,hi,ml,mh


def constants():
    """Enclosures of pi, sqrt(3) and the dipolar mu0*M_sat in microtesla."""
    def atan(n):
        # atan(1/n) alternating series and Machin's identity.
        x = sum(F((-1)**i,(2*i+1)*n**(2*i+1)) for i in range(16))
        return x,x+F(1,33*n**33)
    a,b = atan(5)
    c,d = atan(239)
    pl,pu = 16*a-4*d,16*b-4*c
    sl = F(isqrt(3*10**32),10**16)
    su = sl+F(1,10**16)
    # gamma/2pi in MHz/T. lambda_sat = 33510 per second.
    ml = 33510*9*sl/(4*pu**2*F("135.55"))
    mh = 33510*9*su/(4*pl**2*F("135.53"))
    check(97 < ml < mh < 98, "dipolar scale")
    return pl,pu,sl,su,ml,mh


def sample_A(rows,zeeman=F("16.65"),g=F("6.75"),show=False):
    # Version-1 three-manifold model. In-sample TF agreement only. The model
    # is withdrawn by magnetometry() below.
    if show:
        print("A three-manifold model (withdrawn), in-sample TF agreement")
    total = 0
    for name in ["A80","A200","A500","A1000"]:
        B = F(name[1:])/1000
        worst = 0
        for t,y,e in rows[name]:
            l,h,_,_ = three_states(B,t,zeeman,g)
            err = max(abs(y-l),abs(y-h))/e
            check(err < F("1.86"), "three-state TF witness")
            worst = max(worst,err)
            total += err**2
        if show:
            print(name,"max abs residual / half-bar <=",digits(worst,6,True))
    if show:
        print("A sum of squared scaled residuals <=",digits(total,6,True))
        _,_,_,_,ml,mh = constants()
        print("A mu0 M_sat (microtesla)",bracket(ml,mh,3))
        print("A m_z (mu_B)",bracket(zeeman/F(".67172"),zeeman/F(".67171"),4))


def parse_mag(raw=MAG):
    """Fig. 1 symbols sorted into the low and high temperature windows."""
    out = {k:([],[]) for k in PANEL}
    for line in raw.splitlines():
        k,x,y = line.split()
        x,y = F(x),F(y)
        x1,x10,x100,y0,scale = PANEL[k]
        if x < x10:
            u,base = (x-x1)/(x10-x1),1
        else:
            u,base = (x-x10)/(x100-x10),10
        check(u >= 0, "Fig. 1 abscissa")
        lo = base*exp_bounds(u*LN10[0])[0]
        hi = base*exp_bounds(u*LN10[1])[1]
        for j,(a,b) in enumerate(WINDOWS):
            if a <= lo and hi <= b:
                out[k][j].append((y-y0)/scale)
                break
        else:
            raise Failed("Fig. 1 temperature window")
    check([len(v) for k in ("C","AB") for v in out[k]] == [11,20,5,11], "Fig. 1 counts")
    return out


def down(x,n=6):
    x = F(x)*10**n
    return F(floor(x.numerator,x.denominator),10**n)


def up(x,n=6):
    x = F(x)*10**n
    return F(ceil(x.numerator,x.denominator),10**n)


def inplane(t,c,s,z):
    """Longitudinal in-plane polarisation of the version-1 model at 1 T.
    Five states each on +a,-a,+b,-b; c,s,z are (low,high) enclosures of
    cos(phi), sin(phi) and the in-plane Zeeman scale in K/T."""
    def sh(x):
        a,b = exp_bounds(x)
        p,q = exp_bounds(-x)
        return (a-q)/2,(b-p)/2
    def ch(x):
        a,b = exp_bounds(x)
        p,q = exp_bounds(-x)
        return (a+p)/2,(b+q)/2
    j = exp_bounds(-3/t)
    n = exp_bounds(F("-2.04")/t)
    num_lo = (c[0]*sh(z[0]*c[0]/t)[0]+s[0]*sh(z[0]*s[0]/t)[0])/2
    num_hi = (c[1]*sh(z[1]*c[1]/t)[1]+s[1]*sh(z[1]*s[1]/t)[1])/2
    den_lo = (ch(z[0]*c[0]/t)[0]+ch(z[0]*s[0]/t)[0])/2+F("1.7")*j[0]+F("6.75")*n[0]
    den_hi = (ch(z[1]*c[1]/t)[1]+ch(z[1]*s[1]/t)[1])/2+F("1.7")*j[1]+F("6.75")*n[1]
    return num_lo/den_hi,num_hi/den_lo


def magnetometry(raw=MAG,pad=PADM,coupling=F(1),tmax=F("0.4143"),cells=200,show=False):
    data = parse_mag(raw)
    # Published rise, any symbol near 2 K minus any symbol near 10 K, padded.
    rise = {k:(max(v[0])-min(v[1]), max(v[0])-min(v[1])+2*pad) for k,v in data.items()}
    pl,pu,sl,su,ml,mh = constants()
    vol = [a*a*c/2*NA_CM3 for a,c in LATTICE]
    # Saturated M/H at 10 kOe in 1e-3 emu/mol: mu0 M (uT) * V_m / (4 pi 1000).
    S = (ml*vol[0]/(4*pu*1000)/coupling, mh*vol[1]/(4*pl*1000)/coupling)
    # m_ab/m_c = 2 pi/(3 sqrt 3), rounded outward.
    r = (F("1.20919"),F("1.20921"))
    check(3*r[0]*su < 2*pl and 2*pu < 3*r[1]*sl, "moment ratio enclosure")
    z = (F("16.65")*r[0],F("16.65")*r[1])
    def cax(t):
        return three_states(F(1),F(t))[2:]
    # f decreases with T at 1 T (proof.md, Sec. 5.2): bound every window pair.
    lo_c = (cax(WINDOWS[0][1])[0]-cax(WINDOWS[1][0])[1])*S[0]
    check(lo_c > rise["C"][1], "H||c magnetization conflict")
    check((tmax+1)**2 > 2 and tmax < 1, "in-plane angle coverage")
    worst = None
    for k in range(cells):
        t1,t2 = tmax*k/cells,tmax*(k+1)/cells
        c = (down((1-t2*t2)/(1+t2*t2)),up((1-t1*t1)/(1+t1*t1)))
        s = (down(2*t1/(1+t1*t1)),up(2*t2/(1+t2*t2)))
        d = inplane(WINDOWS[0][1],c,s,z)[0]-inplane(WINDOWS[1][0],c,s,z)[1]
        worst = d if worst is None else min(worst,d)
    lo_ab = worst*r[0]*S[0]
    check(lo_ab > rise["AB"][1], "H||ab magnetization conflict")
    if show:
        for k,name in (("C","H||c"),("AB","H||ab")):
            v = data[k]
            print("Fig.1 pure",name,len(v[0]),"symbols 1.75-2.25 K",len(v[1]),"symbols 9.5-10.5 K",
                  "rise",digits(rise[k][0]),"padded <=",digits(rise[k][1],5,True),"(1e-3 emu/mol)")
        print("V_m (cm3/mol)",bracket(vol[0],vol[1],2),
              "saturated M/H at 10 kOe (1e-3 emu/mol)",bracket(S[0],S[1],4))
        c10,c2 = cax(10),cax(2)
        print("model 10 K -> 2 K rise H||c",bracket((c2[0]-c10[1])*S[0],(c2[1]-c10[0])*S[1],4))
        one,zero = (F(1),F(1)),(F(0),F(0))
        h = (F("0.70710"),F("0.70711"))
        check(2*h[0]**2 < 1 < 2*h[1]**2, "1/sqrt2 enclosure")
        for label,c,s in (("H||[100]",one,zero),("H||[110]",h,h)):
            a,b = inplane(F(2),c,s,z),inplane(F(10),c,s,z)
            print("model 10 K -> 2 K rise",label,
                  bracket((a[0]-b[1])*r[0]*S[0],(a[1]-b[0])*r[1]*S[1],4))
        print("model rise T_lo <= 2.25 K, T_hi >= 9.5 K: H||c >=",digits(lo_c,4),
              "every in-plane direction >=",digits(lo_ab,4))
        print("model / published rise H||c >=",digits(lo_c/rise["C"][1],3),
              "H||ab >=",digits(lo_ab/rise["AB"][1],3))
        print("host decrease needed on cooling H||c >=",digits(lo_c-rise["C"][1],4),
              "H||ab >=",digits(lo_ab-rise["AB"][1],4))
        print("H||c conflict survives any per-symbol pad <",digits((lo_c-rise["C"][0])/2,4))
        print("c-axis dipole width equivalent of padded H||c rise <=",
              digits(rise["C"][1]/S[0]*F("33.51"),2,True),"rate units; model 10 K -> 2 K",
              bracket((c2[0]-c10[1])*F("33.51"),(c2[1]-c10[0])*F("33.51"),2))


def lf(rows,fast=F(".5788"),h=F(".0622"),show=False):
    T = boxes(rows,"LF")
    x,a,b = F(".075")**2,F(".1")**2,F(".5")**2
    u = F(".004")
    K = (1+a)*(1+b)/(1-u)**2
    def coeff(v,w,z):
        return K*(v+u)**2/((w-v)*(z-v))
    A,D,E = coeff(x,a,b),coeff(a,x,b),coeff(b,x,a)
    check(A>0 and D<0<E and A+D+E==K and 0<u<1, "LF coefficients")
    for z in (0,1,2):
        check(A*(z+a)*(z+b)+D*(z+x)*(z+b)+E*(z+x)*(z+a)==K*(z-u)**2,
              "LF polynomial")
    rem = D*T[F(".1")][0]+E*T[F(".5")][1]
    bound = A+rem/T[F(".075")][0]
    check(rem>0 and bound < F(".57893"), "LF upper certificate")
    check(0<h<1 and 0<fast<1, "LF witness support")
    worst = 0
    for t,y,e in rows["LF"]:
        val = F("31.704")*(fast*(1+x)/(1+t*t)+(1-fast)*(h*h+x)/(h*h+t*t))
        check(T[t][0]<val<T[t][1], "LF witness outside box")
        other = 33/(1+(t/F(".22"))**2)+6/(1+(t/10)**2)
        worst = max(worst,abs(other-y)/e)
    check(worst < F("1.45"),"two-mode LF witness")
    if show:
        print("LF sup fraction h >= 1 mT",bracket(fast,bound,6))
        print("LF alternate two-mode max scaled residual <=",digits(worst,5,True))


def negatives(rows):
    def control(label,fn,reason):
        try:
            fn()
        except Failed as exc:
            check(str(exc)==reason,"unexpected failure: "+str(exc))
            print("REJECT",label)
            return
        raise Failed("mutation survived: "+label)

    control("move a TF bar to a different temperature",
            lambda:parse(DATA.replace("946.97 896.52","966.97 896.52")),"TF abscissa")
    control("tighten h envelope below its range",lambda:shape(F(".20")),"Brillouin envelope fails")
    control("remove Zeeman splitting",lambda:sample_A(rows,F(0)),"three-state TF witness")
    control("double nonmagnetic degeneracy",lambda:sample_A(rows,g=F("13.5")),"three-state TF witness")
    L,H = boxes(rows,"B80"),boxes(rows,"B200")
    control("undersize B moment at W=45",lambda:finite_feasible(L,H,10,45,F("5.226"),F("2.118")),
            "capacity witness incompatible")
    control("overstate curvature exclusion at 4.0 K",lambda:energy_span(H,F(4)),"energy curvature bound")
    control("raise LF fast share to 60 percent",lambda:lf(rows,fast=F(".6")),"LF witness outside box")
    control("replace narrow LF mode by 0.3 mT",lambda:lf(rows,h=F(".3")),"LF witness outside box")
    control("assume 2.5-fold non-dipolar muon coupling",lambda:magnetometry(coupling=F("2.5")),
            "H||c magnetization conflict")
    control("pad Fig. 1 symbols by 0.08e-3 emu/mol",lambda:magnetometry(pad=F("0.08")),
            "H||c magnetization conflict")
    control("move a 2 K magnetization symbol to 2.4 K",
            lambda:parse_mag(MAG.replace("C 1997.99 5468.07","C 2067.59 5468.07",1)),
            "Fig. 1 temperature window")
    control("stop the in-plane angle scan before [110]",lambda:magnetometry(tmax=F("0.2")),
            "in-plane angle coverage")
    return 12


def main():
    rows = parse()
    print("PC-008550 revision 2 | exact rational checks on digitized figure coordinates")
    print("49 A TF + 33 B TF + 11 B LF | units 0.001/us | pad 0.12")
    shape(show=True)
    contrasts(rows,True)
    magnetism(rows,True)
    sample_A(rows,show=True)
    print("magnetization check, arXiv:cond-mat/0101367 Fig. 1, 10 kOe, pure Sr2RuO4")
    magnetometry(show=True)
    print("RESULT A three-manifold model withdrawn for pure Sr2RuO4: magnetization conflict")
    lf(rows,show=True)
    n = negatives(rows)
    print("PASS |",n,"negative controls rejected | conditional partial result")


if __name__ == "__main__":
    main()
