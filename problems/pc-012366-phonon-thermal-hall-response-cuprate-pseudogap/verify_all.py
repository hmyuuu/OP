"""PC-12366. Exact rational checks. No files, packages, network, or subprocesses."""
from fractions import Fraction as F
from itertools import product
from math import isqrt


class Rejected(Exception):
    pass


def check(ok, tag):
    if not ok:
        raise Rejected(tag)


def fmt(q, n=4):
    k = round(q * 10**n)
    s = str(abs(k)).zfill(n+1)
    return ("-" if k < 0 else "") + s[:-n] + "." + s[-n:]


# Power series or floating point roots are unnecessary. Use integer brackets.
def root_band(d, c):
    r = 1-4*c*c*d*d
    check(c > 0 and 0 < r < 1, "small root domain")
    m = 10**24
    s = isqrt((r.numerator*m*m)//r.denominator)
    check(F(s, m)**2 <= r < F(s+1, m)**2, "radical")
    a = 2*c*d*d/(1+F(s+1, m))
    b = 2*c*d*d/(1+F(s, m))
    check(0 < a <= b < d and b-a < F(1, 10**22), "root enclosure")
    check(a-c*(d*d+a*a) <= 0 <= b-c*(d*d+b*b), "circle root")
    return a, b


# The continuous angular integrals used here have degree at most three.
# Six directions with weight 1/6 integrate these exactly.
dirs = [tuple(s*int(i == j) for i in range(3)) for j in range(3) for s in (1,-1)]
states = list(product((1,-1), dirs))
inds = range(12)


def dot(x, y):
    return sum(a*b for a, b in zip(x,y))


def sine(B):
    t = F(B,30)
    return 2*t/(1+t*t)


def rot(n, axis, eta, B, mut):
    t = F(B,30) if axis == 2 else F(0)
    c, s = eta*(1-t*t)/(1+t*t), 2*t/(1+t*t)
    if mut == "reverse":
        s = -s
    if mut == "unpaired":
        c *= eta
    if mut == "stretch":
        c *= 2
    j, k = (axis+1)%3, (axis+2)%3
    q = list(n)
    q[j], q[k] = c*n[j]-s*n[k], s*n[j]+c*n[k]
    return q


def rates(B, mut):
    # Entries of U-I are the kernel divided by six. Re and Im are rational.
    w = [[F(0) for _ in inds] for _ in inds]
    for axis, eta in product(range(3), (1,-1)):
        re, im = [], []
        for i, (a, out) in enumerate(states):
            r, m = [], []
            for j, (b, inc) in enumerate(states):
                ab = 1 if mut == "common" else a*b
                x = F(-1-3*ab*dot(out,inc),12)
                y = F(1+3*ab*dot(out,rot(inc,axis,eta,B,mut)),12)
                r.append(x+int(i == j))
                m.append(y)
                # integral factor 6 and orientation average 1/6 cancel.
                w[i][j] += x*x+y*y
            re.append(r)
            im.append(m)
        for i in inds:
            for j in range(i+1):
                check(dot(re[i],re[j])+dot(im[i],im[j]) == int(i == j)
                      and dot(re[i],im[j]) == dot(im[i],re[j]), "unitarity")
    for i in inds:
        check(min(w[i]) >= 0 and sum(w[i]) == sum(row[i] for row in w) == 4,
              "collision balance")
    return w


def microscopic(mut=""):
    for B in (15,10,0):
        w = rates(B,mut)
        rev = rates(-B,mut) if B else w
        check(all(w[i][j] == rev[j][i] for i in inds for j in inds), "reciprocity")
        for i,(a,n) in enumerate(states):
            for b,j in product((1,-1),range(3)):
                gain = sum(w[i][k]*m[j] for k,(t,m) in enumerate(states) if b == t)
                J = (n[1],-n[0],0)[j]  # n dot J e_j
                ref = F(a*b,2)*(F(4,3)*n[j]+sine(B)*J/3)
                check(gain == ref, "first harmonic")


# Real pairs for complex numbers, with an independent direct linear solve.
def add(z,w):
    return z[0]+w[0], z[1]+w[1]


def mul(z,w):
    return z[0]*w[0]-z[1]*w[1], z[0]*w[1]+z[1]*w[0]


def inv(z):
    d = dot(z,z)
    return z[0]/d, -z[1]/d


def solve(t1,t2,g,k):
    # Direct inverse in population coordinates, driven equally.
    a, b, c = (1/t1-g/2,-k/2), (g/2,k/2), (1/t2-g/2,-k/2)
    det = add(mul(a,c),mul((-1,0),mul(b,b)))
    return mul(mul((F(1,2),0),add(add(a,c),mul((-2,0),b))), inv(det))


def identities(mut=""):
    for n, m, B in product(range(1,9),range(1,7),(0,10,15,-15)):
        y, h = F(n,4), F(m,6)
        g, k = F(23,1000), F(23,4000)*sine(B)
        z = solve(y+2*h,y,g,k)
        check(solve(y,y,g,k) == (y,0), "dark")
        d = add(z,(-y,0))
        G = (g,k)
        r = mul(G,inv((1-g*y,-k*y)))
        if mut == "bare":
            r = G
        check(add(inv(d),r) == (1/h,0), "inverse circle")
        check(d[0] <= 1/(5*g) and d[1]*B >= 0, "passivity")
        check(solve(y,y+2*h,g,k) == z, "population exchange")
    # The sharp slope bound. Realize both sides of the threshold in 2D.
    # L=[[r,s],[s,1+a-r]], K=vv^t. v=(1,-b)/10.
    for b in (1,2,3,4,5):
        a, r, q = F(1,4), F(5,8), F(1,100)
        s = min(F(3,8), r/b)
        k = q*(1+b*b)
        check(s*s <= (1-r)*(r-a), "Loewner contraction")
        z = q*r*r-2*r*s*q*b+s*s*(k-q)
        check(z == q*max(0,r-F(3,8)*b)**2, "sharp slope")


# arXiv:2003.00111, p.27, Extended Data Fig.6. Coordinates in PDF points.
# Bottom moveto of circular markers, before addition of radius.
raw = {
    "b15": """
    277.2665 663.7274   280.9919 666.4424   284.7098 667.456   288.419 667.4152
    292.1185 666.9972   295.8114 666.1738   301.9504 664.2767   308.0787 662.1494
    314.196 660.1856   320.3063 658.5322   326.4104 657.2036   332.5109 656.209
    339.8216 655.424   347.1207 655.0012   356.9003 651.6255   368.99 651.0717
    """,
    "e15": """
    277.0988 498.3247   280.8262 510.6425   284.546 517.6035   288.257 526.347
    291.9586 531.5571   295.6534 536.317   301.7957 542.1763   307.9271 546.4454
    314.0477 549.7632   320.1611 552.1632   326.2684 553.9377   332.3721 555.1658
    339.6867 556.1653   346.9896 556.9228   356.7743 557.8317   368.8703 558.462
    """,
    "c15": """
    423.8686 638.5444   427.6866 644.0046   431.4935 647.995   435.2838 650.8691
    439.0667 652.7762   442.8312 654.3055   446.5819 655.4941   452.806 657.0612
    459.0019 658.3367   465.1737 659.5334   471.3246 660.7668   477.4591 662.0732
    483.58 663.5319   490.9067 665.562   498.216 667.9161   507.9494 671.4952
    520.1409 676.6396
    """,
    "f15": """
    430.4834 564.3609   434.3013 561.1282   438.1082 563.262   441.8985 563.4523
    445.6815 561.6703   449.4459 561.9163   453.1967 561.5032   459.4208 561.0628
    465.6167 561.3487   471.7884 560.6096   477.9392 560.8514   484.0738 560.9633
    490.1947 561.3688   497.5214 561.0223   504.8308 561.1975   514.5641 561.561
    526.7557 561.5194
    """,
    "b10": """
    277.2741 662.4379   280.9978 665.2386   284.7147 666.4428   288.4226 666.5034
    292.1211 666.1896   295.7878 665.3994   301.9458 663.6849   308.0715 661.6655
    314.2218 659.8077   320.3316 658.2381   326.4142 656.9537   332.4407 655.9581
    339.2924 654.9554   346.5602 654.5875   356.3267 650.8893   368.3814 650.7526
    """,
    "e10": """
    277.1064 495.2702   280.8321 505.1169   284.5509 513.8018   288.2607 521.0941
    291.9612 528.5551   295.6298 533.3885   301.7911 539.9672   307.92 544.768
    314.0735 548.9628   320.1865 551.9316   326.2722 553.3505   332.3019 554.8913
    339.1572 556.045   346.4288 556.8621   356.2004 557.6287   368.2614 558.4753
    """,
    "c10": """
    423.9049 637.4318   427.7202 643.0067   431.5231 647.1269   435.3109 650.0938
    439.0944 651.9954   442.8571 653.6042   446.6064 654.8628   452.827 656.5205
    459.02 657.8704   465.1893 659.1242   471.3383 660.4005   477.4713 661.7643
    483.5886 663.2817   490.9138 665.3713
    """,
    "f10": """
    430.5196 561.7474   434.3349 564.0864   438.1378 563.5634   441.9256 564.7222
    445.7092 561.7575   449.4719 562.1377   453.2212 561.4633   459.4417 560.9649
    465.6347 560.9944   471.8041 560.4343   477.953 560.8514   484.086 560.7734
    490.2033 561.197   497.5286 560.7661
    """,
}

axes = {
    # x0, width per 100 K, y0, points per ordinate unit, approximate radius
    'b': '257.1876 119.7458 593.4372 25.1295 1.1311',
    'c': '407.1692 119.8086 594.4023 43.7643 1.13175',
    'e': '257.0093 119.8086 562.2536 1067.425 1.13175',
    'f': '413.7839 119.8087 562.5073 1067.42 1.13175',
}


def decode(id_, mut):
    o,w,z,d,r = map(F,axes[id_[0]].split())
    if mut == "bottom" and id_[0] == "e":
        r = 0
    xy = list(map(F,raw[id_].split()))
    check(len(xy)%2 == 0, "pairs")
    rows = [(100*(a-o)/w,(b+r-z)/d) for a,b in zip(xy[::2],xy[1::2])]
    check(all(0 < t < u < 100 for (t,_),(u,_) in zip(rows, rows[1:])), "axis")
    return rows


def interpolate(rows, t):
    for (p,a),(q,b) in zip(rows, rows[1:]):
        if p <= t <= q:
            return a+(b-a)*(t-p)/(q-p)
    raise Rejected("extrapolation")


def table(mut=""):
    for B in (15,10):
        b,c,e,f = [decode(j+str(B),mut) for j in 'bcef']
        check(len(b) == len(e) == 16 and len(c) == len(f) == (17 if B==15 else 14),
              "marker count")
        for (s,L),(T,v) in zip(b,e):
            check(abs(T-s)<F("0.001"), "temperature pairing")
            H = -T*v*(B if mut != "no_field" else 1)/1000
            if T > c[-1][0]:
                check(B == 10 and T > 70, "coverage")
                yield B,T,L,None,H,None
                continue
            Y = interpolate(c,T)
            control = interpolate(f,T)*B  # mW m^-1 K^-2 signed
            yield B,T,L,Y,H,control


def fit(mut="", verbose=False):
    nu = F("0.01725")
    g = 4*nu/3
    R = F("4.2")
    err = {}
    rows = list(table(mut))
    if verbose:
        print("B(T)   T(K)     L       Y     |H|mW   model_mW   error%   control/T")
    for B,T,L,Y,H,control in rows:
        if Y is None:
            if verbose:
                print("%2d  %7s %7s    -    %8s    no Y bracket" %
                      (B,fmt(T,3),fmt(L),fmt(1000*H,3)))
            continue
        d = L-Y
        check(d>0 and H>0, "orientation")
        k = nu*sine(B)/3
        if mut == "linear":
            k = F("0.0046")*B/15
        p = (1-g*Y)**2+(k*Y)**2
        A, C = (g-(g*g+k*k)*Y)/p, k/p
        if mut == "scalar":
            d = L
        lo,hi = root_band(d,C)
        # h increases with H in this range. Bound the largest t1.
        check(A>0 and p>0, "positive correction")
        h = 1/(d/(d*d+hi*hi)+A)
        t1 = Y+2*h
        check(0<Y<t1<1/(4*nu), "passive rates")
        # Leading minor and determinant of R M_in - M_out.
        w = (R-1)*g/2
        a, b = R/t1-1/Y-w, (R-1)/Y-w
        check(a>0 and a*b>w*w, "rate contrast")
        check(k*F("0.14")**2/(1-g*Y)**2 < F("0.00001")*T, "near darkness")
        after = max(abs(lo/H-1),abs(hi/H-1))
        err[B,T] = after
        if T < 43:
            check(after<F("0.05724"), "cool comparison")
        if T < 53:
            check(after<F("0.1024"), "extended comparison")
        if verbose:
            print("%2d  %7s %7s %7s %8s  %8s   %7s   %8s" %
                  (B,fmt(T,3),fmt(L),fmt(Y),fmt(1000*H,3),fmt(1000*lo,3),
                   fmt((lo/H-1)*100,3),fmt(control,5)))
    check(len(err)==29 and sum(T<43 for B,T in err)==16 and
          sum(T<53 for B,T in err)==20, "point counts")
    check(F("0.70")<err[15,rows[15][1]]<F("0.72"), "hot failure")
    if verbose:
        for limit in (43,53,100):
            a = [x for (B,T),x in err.items() if T<limit]
            print("T < %d K: %d residuals, max absolute relative %% %s" %
                  (limit,len(a),fmt(max(a)*100,4)))
    return rows


def bounds(rows,mut="",verbose=False):
    # The perturbation boxes are declared sensitivity inputs, not error estimates.
    B,T,L,Y,H,P = rows[0]
    e = F("0.01")
    ratio = (1000*H/T-e)/(abs(P)+e)
    check(B==15 and ratio>73, "commuting threshold")
    _,T1,L1,Y1,H1,_ = rows[1]
    _,T2,L2,Y2,H2,_ = rows[15]
    check(T1<20 and T2>93, "endpoints")
    # Low-T upper and high-T lower inferred C. Widen both D and H.
    D1 = L1*(1-e)-Y1*(1+e)
    D2 = L2*(1+e)-Y2*(1-e)
    Hp = H1+T1*e/1000
    Hm = H2-T2*e/1000
    check(0 < H1-T1*e/1000 < Hp < D1 and 0 < Hm < H2+T2*e/1000 < L2*(1-e)-Y2*(1+e),
          "monotonic boxes")
    obs = (Hm/(D2**2+Hm**2))/(Hp/(D1**2+Hp**2))
    factor = 5 if mut != "weak" else 3
    r = Y2*(1+e)/(factor*D1)
    check(0<r<1, "kinematic domain")
    cap = 1/(1-r)**2
    check(obs>F("2.09") and cap<F("1.70") and obs/cap>F("1.23"),
          "hot obstruction")
    # At fixed measured d, an extra same-sign transverse source: H_pair/H
    # is bounded above by C_pair/C_total for H_pair <= H.
    d1, d2 = L1-Y1, L2-Y2
    delta = H2*(d1*d1+H1*H1)/(H1*(d2*d2+H2*H2))
    floor = 1-1/(delta*(1-Y2/(5*d1))**2)
    check(floor>F("0.55") and 1-cap/obs>F("0.20"), "missing Hall share")
    if verbose:
        print("Commuting lower bound on R^2 =",fmt(ratio))
        print("Hot/cool C ratio at 15 T, perturbed boxes: min %s, cap %s" %
              (fmt(obs),fmt(cap)))
        print("If g does not rise, necessary k ratio at least",fmt(obs/cap))
        print("Minimum additional hot Hall share, central / box lower bounds",
              fmt(floor),fmt(1-cap/obs))


def transfer(rows):
    # Use only 15 T longitudinal input. Keep t1,t2 at fixed T when B changes.
    l15 = [(t,l) for B,t,l,y,h,p in rows if B==15]
    y15 = decode("c15","")
    g, k, j = F("0.023"), F("0.0046"), F("0.00345")
    stats = []
    drift = []
    for B,T,L,Y,H,_ in rows:
        if B != 10:
            continue
        l = interpolate(l15,T)
        y = interpolate(y15,T)
        d = l-y
        a,c = mul((g,k),inv((1-g*y,-k*y)))
        b,e = mul((g,j),inv((1-g*y,-j*y)))
        lo,hi = root_band(d,c)
        u = d/(d*d+hi*hi)+a-b
        v = d/(d*d+lo*lo)+a-b
        check(e<u<=v and 0 < y+2/(u+b) < 1/(3*g), "field transfer")
        errors = []
        for w in (u,v):
            pred_L, pred_H = add((y,0),inv((w,-e)))
            check(abs(pred_L-l)<F("0.0002"), "longitudinal field change")
            errors.append(abs(pred_H/H-1))
        stats.append((T,max(errors)))
        drift.append(abs(L/l-1))
    check(len(stats)==16 and max(drift)>F("0.017"), "longitudinal discrepancy")
    check(max(err for t,err in stats if t<43)<F("0.0444"), "fixed even channels")
    for lim in (43,100):
        print("15 T inputs only, 10 T Hall, T < %d K: max absolute relative %% %s" %
              (lim,fmt(max(err for t,err in stats if t<lim)*100)))
    print("Max observed relative longitudinal shift %, p=0.21",fmt(100*max(drift)))


def sensitivity(rows):
    tests = []
    for B,T,L,Y,H,_ in rows:
        if T>=43:
            continue
        # Over this rectangle s increases with B/B0. C increases in g and k.
        for sign in (-1,1):
            nu = F("0.01725")*(1+sign*F("0.05"))
            t = B/(30*(1-sign*F("0.05")))
            g,k = 4*nu/3, nu*2*t/(3*(1+t*t))
            check(0<t<1 and g*Y<F(1,4) and k*Y<F(1,4), "sensitivity range")
            c = k/((1-g*Y)**2+(k*Y)**2)
            low,high = root_band(L-Y,c)
            tests.append(max(abs(low/H-1),abs(high/H-1)))
    check(max(tests)<F("0.1421"), "parameter rectangle")
    # Exact one-channel model Z=(m-ik)^-1. A fixed k cannot meet both points.
    def inferred(row, factor):
        _,_,L,_,H,_ = row
        h = H*factor
        check(0<h<L, "one channel domain")
        return h/(L*L+h*h)
    check(inferred(rows[0],F("0.77"))>inferred(rows[7],F("1.23")),
          "one channel obstruction")
    print("Cool window, +/-5% parameter rectangle: max relative %",fmt(max(tests)*100))
    print("One channel at 15 T: 23% error bands disjoint in inferred skew rate")


def main():
    microscopic()
    print("PASS unitary kernels, reciprocity, balance and spherical first harmonics")
    identities()
    print("PASS 192 exact matrix solves with circle checks and 5 slope witnesses")
    rows = fit(verbose=True)
    transfer(rows)
    sensitivity(rows)
    bounds(rows,verbose=True)
    tests = [
        (microscopic,"stretch","unitarity"),
        (microscopic,"reverse","first harmonic"),
        (microscopic,"unpaired","first harmonic"),
        (microscopic,"common","first harmonic"),
        (identities,"bare","inverse circle"),
        (fit,"scalar","rate contrast"),
        (fit,"linear","cool comparison"),
        (fit,"bottom","cool comparison"),
        (fit,"no_field","cool comparison"),
        (lambda m: bounds(rows,m),"weak","hot obstruction"),
    ]
    for func,name,reason in tests:
        try:
            func(name)
        except Rejected as exc:
            check(str(exc)==reason, "unexpected rejection of "+name+": "+str(exc))
            print("REJECT", name, "-", reason)
        else:
            raise Rejected("survived: "+name)
    print("PASS all checks, %d negative controls rejected" % len(tests))


if __name__ == "__main__":
    main()
