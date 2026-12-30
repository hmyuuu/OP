#!/usr/bin/env python3
"""PC-009066 | Verify finite witnesses and conditional exclusions offline.

Only integer and rational arithmetic. The few transcendental evaluations have
explicit error allowances proved in proof.md. No fitting or file access.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial

# Published Fig. S4a vector marker centres (x,y), in 0.001 drawing unit.
# The x coordinate is the end x of the first cubic of the circle, the y
# coordinate the initial moveto y. Each series is in increasing energy order.
MARKERS = [
    # e1
    [
        (582402,533461), (593734,539117), (606211,542523), (618688,553852), (630027,556121),
        (641367,562938), (654973,574273), (666320,593559), (678785,606031), (690125,609426),
        (703738,625305), (715082,626449), (727551,632117), (740023,647988), (752500,628699),
        (763832,607156), (775176,589016), (788789,545926), (800129,506242), (811465,454078),
        (823941,406441), (836418,376961), (848883,347469), (860227,325926), (872703,308918),
        (885180,295313), (897648,288500), (908988,286254), (920332,283977), (933934,285113),
        (945273,281711), (957750,282832), (969098,283977), (981563,281711), (994043,282832),
    ],
    # e2
    [
        (582402,958703), (593734,957559), (605078,968895), (618688,971172), (630027,974586),
        (641367,976852), (653840,987059), (666320,1009720), (678785,1017660), (690125,1031290),
        (702605,1039220), (715082,1033550), (727551,1032410), (738891,1021080), (750234,1013140),
        (763832,988180), (775176,958703), (787652,925820), (798996,874785), (811465,821480),
        (823941,786340), (835281,755719), (848883,717172), (860227,696746), (872703,683152),
        (884043,675211), (897648,669531), (908988,662730), (920332,661586), (932809,661586),
        (945273,658199), (957750,657051), (969098,658199), (981563,659320), (994043,660465),
    ],
    # e3
    [
        (582402,1337460), (594867,1347660), (607348,1355620), (619824,1353340), (631160,1355620),
        (643629,1357860), (656109,1364670), (668586,1364670), (679922,1372620), (691262,1385090),
        (704875,1389620), (716207,1382820), (728680,1374880), (741160,1361290), (752500,1341980),
        (764969,1306840), (776313,1284170), (789922,1252390), (801258,1213870), (813738,1176430),
        (825078,1137870), (838684,1109530), (850020,1087980), (861363,1066430), (873836,1057360),
        (886316,1047150), (898785,1042620), (910125,1039220), (922598,1039220), (935070,1035810),
        (946410,1032410), (958887,1033550), (970227,1032410), (983832,1033550), (995176,1035810),
    ],
    # e4
    [
        (584664,1751370), (596008,1759300), (607348,1758180), (620961,1762700), (632289,1761570),
        (644770,1760450), (656109,1761570), (668586,1764960), (681055,1754750), (692398,1760450),
        (704875,1759300), (717340,1743430), (729816,1738890), (741160,1734350), (752500,1701470),
        (766105,1673120), (777445,1633430), (789922,1606220), (802391,1562010), (814867,1532510),
        (826207,1509820), (838684,1479200), (851156,1455400), (862496,1440660), (874977,1428190),
        (886316,1422500), (899914,1416830), (911258,1413430), (922598,1411170), (935070,1410040),
        (947543,1410040), (960027,1411170), (971367,1412310), (983832,1413430), (996313,1412310),
    ],
]

# Six common satellite energies, then first three satellite weights x 10^5
# for arc and split, respectively. Last three solved from moments.
PARAM = [
    ((-290, -85, -80, 25, 120, 285), (1754224, 8290751, 3303396), (1757463, 8239239, 3342278)),
    ((-155, -80, -75, 35, 130, 280), (1317687, 17793276, 400000), (1640430, 16888696, 400000)),
    ((-105, -75, -50, 35, 110, 155), (11528244, 1437151, 14118000), (12058985, 400000, 13775533)),
    ((-82, -30, -22, 96, 122, 212), (21099988, 15638065, 1538901), (21362771, 10373629, 6815690)),
]
WEIGHT = (200, 390, 270, 130)
FORM = tuple(F(v, 1000) for v in (44, 200, 352, 496))
DIAMONDS = ((136680,369987), (146633,373079), (156373,375407), (165595,379573))
TOTAL, GAMMA = 720, 42
SIG, DELTA, TEMP = F('10.65'), F('0.8'), F('1.81')
U = 10**30
ROOT = 39894228040143267794 * 10**10  # 1/sqrt(2 pi), within 1e-20
STEP = 8  # inverse spacing
GRID = range(-160*STEP, 160*STEP+1)
ERR = F(1,100)  # includes quadrature, truncation and rounding


class Rejected(Exception):
    pass


def require(ok, why):
    if not ok:
        raise Rejected(why)


def fmt(x, n=3, up=False):
    # Truncate downward or round upward, never a binary float.
    a = F(x) * 10**n
    m = -((-a)//1) if up else a//1
    return ('-' if m < 0 else '') + str(abs(m)//10**n) + '.' + str(abs(m)%10**n).zfill(n)


def data(j):
    raw = MARKERS[j]
    base = F(sum(y for x,y in raw[-4:]), 4000)
    pts = [(F((x-801449)*100,403894), F(y,1000)-base) for x,y in raw]
    require(len(pts)==35 and all(a[0]<b[0] for a,b in zip(pts,pts[1:])), 'marker ordering')
    require(-55 <= pts[0][0] and pts[-1][0] < 49, 'energy window')
    return pts


def negexp(num, den):
    # U exp(-num/den), absolute error after division by U < 10^-19.
    if num >= 48*den:
        return 0
    a = (num*U)//(den*4096)
    b = U
    for k in range(9, 0, -1):
        b = U - (b*a)//(U*k)
    for _ in range(12):
        b = b*b//U
    return b


def fermi(n, d):
    y = negexp(abs(n), d)
    return (U*(y if n>=0 else U))//(U+y)


def exp_interval(a):
    # positive, small arguments only. Bound geometric tail.
    require(0<=a<=10, 'exp domain')
    q = F(1)
    for k in range(60,0,-1):
        q = 1+q*a/k
    return q, q+2*a**61/factorial(61)


def constants():
    def atan(x):
        z = sum((-1)**n*x**(2*n+1)/(2*n+1) for n in range(20))
        return z, z+x**41/41
    a,b = atan(F(1,5))
    c,d = atan(F(1,239))
    pl,ph = 16*a-4*d,16*b-4*c
    require(2*ph*(ROOT-10**10)**2 < U**2 < 2*pl*(ROOT+10**10)**2, 'normalization')
    require(exp_interval(F(8))[0]**6 > 10**20, 'exponential tail')
    require(exp_interval(F(8))[0]**4 > 10**13, 'Gaussian tail')
    require(exp_interval(F(18**2,8)/F('7.7')**2)[1]<2, '18 meV FWHM conversion')


def witness(j, split):
    grid, a, b = PARAM[j]
    w = WEIGHT[j]
    g = F(45,2)*FORM[j] if split else F(0)
    pts = [(-g,F(w,2)),(g,F(w,2))] if split else [(F(0),F(w))]
    pts += [(F(x),F(y,100000)) for x,y in zip(grid, b if split else a)]
    # Lagrange dual of a 3-by-3 Vandermonde system.
    r = [v-sum(y*x**k for x,y in pts) for k,v in enumerate((TOTAL,0,TOTAL*75**2))]
    for x in grid[3:]:
        l,m = [h for h in grid[3:] if h!=x]
        pts.append((F(x),(r[2]-(l+m)*r[1]+l*m*r[0])/((x-l)*(x-m))))
    return tuple(pts)


def moments(pts,j,split):
    n = len(pts)
    require(n==7+split and len(set(x for x,y in pts))==n, 'support size')
    require(all(y>0 for x,y in pts), 'positive spectral measure')
    require([sum(y*x**r for x,y in pts) for r in range(3)] ==
            [TOTAL,0,TOTAL*5625], 'three bare moments')
    require(sum(y for x,y in pts if abs(x)<20)==WEIGHT[j], 'inner residue')
    g = F(45,2)*FORM[j] if split else 0
    require(min(abs(x) for x,y in pts)==g and
            all(abs(x)==g or abs(x)>=22 for x,y in pts), 'inner pole')
    # Monic orthogonal polynomials on the atomic measure, evaluated at atoms.
    p,old = [F(1)]*n,[F(0)]*n
    norm,prev = F(TOTAL),F(1)
    diag,edge2=[],[]
    for i in range(n):
        alpha=sum(y*x*v*v for (x,y),v in zip(pts,p))/norm
        beta=norm/prev if i else F(0)
        diag.append(alpha)
        if i:
            require(beta>0,'Jacobi link')
            edge2.append(beta)
        old,p=p,[(x-alpha)*v-beta*u for (x,y),v,u in zip(pts,p,old)]
        prev,norm=norm,sum(y*v*v for (x,y),v in zip(pts,p))
    require(norm==0 and diag[0]==0 and edge2[0]==5625,'Jacobi termination')
    # Independently evaluate the J-fraction at 2n distinct
    # real arguments outside the support, using determinant recurrences.
    for z in range(400,400+2*n):
        r=F(0)
        for i in reversed(range(n)):
            r=1/(z-diag[i]-(edge2[i]*r if i<n-1 else 0))
        require(TOTAL*r==sum(y/(z-x) for x,y in pts),'projected resolvent')
    return n


def sector(n, spin=60, pair=45, q=1):
    # Vertices (Nambu bit, x index, y index).
    root=(0,0,0)
    arms=[[(t,(3*(i+1) if t==0 else q+3*i)%8,
            (i+1-t)%2) for i in range(n-1)] for t in range(2)]
    nodes=[root]+arms[0]+arms[1]
    require(len(set(nodes))==2*n-1 and all((t+x+y)%2==0 for t,x,y in nodes),
            'stripe sector')
    require(spin**2+pair**2==75**2 and spin*pair!=0, 'incident hybridization')
    for arm in arms:
        for (t,x,y),(v,a,b) in zip([root]+arm,arm):
            require(((a-x)%8,(b-y)%2)==((3,1) if t==v else (1,0)), 'transfer')
    return len(nodes)

def subgap(j,pct,sigma=None):
    pts=data(j)
    i=(6,5,5,6)[j]
    c,y=pts[18]
    l,u=pts[18-i]
    r,v=pts[18+i]
    a,b=c-l,r-c
    h,H=min(a,b),max(a,b)
    A=1+( (u+10)/(y-10)-1 )*h/a
    B=1+( (v+10)/(y-10)-1 )*h/b
    m=(A+B)/2
    require(min(A,B)>0 and h>0 and y>10,'three point domain')
    if sigma is None:
        t=F(627,1000)
        require(exp_interval(2*t)[1]*A*B<1,'resolution from data')
    else:
        t=h*H/(2*sigma**2)
    n=2*(F('18.5')-abs(c))/H
    p=F(pct,100)
    q0,q1=exp_interval(n*t)
    require(n>1 and (1-p)*((n-1)*q0-(n+1)/q0)>2*p,'monotone certificate')
    require((1-p)*(q0+1/q1)/2+p > m*exp_interval(t)[1], 'subgap weight')
    return pct


def tail_integral(sig,x):
    # F(sig, theta=2, x), standard-normal variable integrated from -8 to 8.
    # Fermi argument is (x+sig*z)/2. Composite Simpson, step 1/64.
    D=64
    a,b=x.numerator,x.denominator
    c,d=sig.numerator,sig.denominator
    s=0
    for i in range(-8*D,8*D+1):
        w=1 if abs(i)==8*D else (4 if i%2 else 2)
        s+=w*negexp(i*i,2*D*D)*fermi(a*d*D+b*c*i,2*b*d*D)
    return F(s*ROOT,3*D*U**3)+F(1,150000)


def wing(j):
    pts=data(j)
    l,L=pts[18]
    r,H=pts[(23,24,24,23)[j]]
    low=(H-10)/(L+10)
    require(l<F('1.5') and r>5 and L>10,'wing geometry')
    pref=exp_interval((r-l)/GAMMA)[1]
    top=F(0)
    bounds=[F(x,100) for x in (0,500,600,650,700,720,740,750,755,760,765,770)]
    for a,b in zip(bounds,bounds[1:]):
        u=l-F('1.5')+b*b/GAMMA
        v=r-F('1.5')+a*a/GAMMA
        denominator=F(1,2)-F(2,5)*max(0,u/b)
        require(denominator>0,'positive denominator')
        top=max(top,pref*tail_integral(b,v)/denominator)
    require(top<low,'minimum linewidth exclusion')
    return fmt(low,5),fmt(top,5,True)


@lru_cache(maxsize=16)
def spectral(pts,occupied=True):
    # Unit-peak Lorentzians. Quantities in fixed point with scale U.
    terms=[(x.numerator,x.denominator,int(y*U)) for x,y in pts]
    out=[]
    for i in GRID:
        total=0
        for a,b,w in terms:
            r=(GAMMA*STEP*b)**2
            total += w*r//(r+(i*b-STEP*a)**2)
        f=fermi(i*TEMP.denominator,STEP*TEMP.numerator) if occupied else U
        mult=1 if abs(i)==160*STEP else (4 if i%2 else 2)
        out.append(mult*total*f)
    return tuple(out)


@lru_cache(maxsize=340)
def kernel(y,sig):
    require(-56<=y<=56 and F('7.5')<=sig<=11, 'kernel domain')
    a,b=y.numerator,y.denominator
    c,d=sig.numerator,sig.denominator
    den=2*(b*STEP*c)**2
    return tuple(negexp(((b*i-STEP*a)*d)**2,den) for i in GRID)


def edc(pts,w,sig=SIG,delta=DELTA,occupied=True):
    k=kernel(w+delta,sig)
    s=sum(u*v for u,v in zip(k,spectral(pts,occupied)))
    return F(s*ROOT,3*STEP*U**4)/sig


def check_curve(pts,j,sig=SIG,delta=DELTA,occupied=True):
    diffs=[]
    model=[]
    for w,y in data(j):
        z=edc(pts,w,sig,delta,occupied)
        diffs.append(abs(z-y))
        require(diffs[-1]+ERR<10, 'EDC tolerance')
        model.append(z)
    return model,max(diffs)+ERR


def edge(j,pts):
    # Two-meV grid for occupied maximum, simple brackets for its half-height.
    ws=list(range(-40,1,2))
    z=[edc(pts,F(w)) for w in ws]
    peak=max(z)
    possible=[w for w,v in zip(ws,z) if v+2*ERR>=peak]
    lo,hi=[('2.0','2.3'),('1.1','1.4'),('0.0','0.3'),('-1.6','-1.3')][j]
    require(edc(pts,F(lo))-ERR>(peak+ERR)/2 and
            edc(pts,F(hi))+ERR<(peak-ERR)/2, 'leading edge')
    return possible,lo,hi


def bare(pts,w,g):
    return sum(v*g*g/(g*g+(w-x)**2) for x,v in pts)


def compare(j):
    a,b=[witness(j,k) for k in (0,1)]
    require([x for x,v in a[1:]]==[x for x,v in b[2:]], 'shared satellites')
    require(all(abs(x)<=300 for x,v in a+b),'tail bound')
    def distance(w):
        return abs(bare(a,w,42)-bare(b,w,42))
    # Interpolation error <= sup |D''| / 8 on each unit interval.
    pad=F(4*TOTAL,8*42**2)
    bound=max(max(distance(w) for w in range(-1000,1))+pad,
              (max(distance(w) for w in range(15))+pad)/2,
              F(TOTAL*42**2,700**2+42**2),TOTAL/(1+exp_interval(F(7))[0]))
    require(bound<7,'all energies occupied contrast')
    print('all energies bound',fmt(bound,4,True),'| scaled A(0), arc/split at 42 then 5',
          *(fmt(bare(p,0,g)/TOTAL,5) for g in (42,5) for p in (a,b)))


def negative(name,func):
    try:
        func()
    except Rejected as e:
        print('REJECT',name,'|',str(e))
        return
    raise Rejected('negative control accepted: '+name)


def main():
    constants()
    print('PC-009066   exact rational / bounded fixed-point verification')
    print('S4a markers, d coordinate, relative S4b LEG [meV], occupied grid peak [meV]')
    for j,(x,y) in enumerate(DIAMONDS):
        pts=data(j)
        d=F(x-133891,197754-133891)
        leg=F((y-DIAMONDS[0][1])*15,413388-375500)
        peak=max(pts,key=lambda p:p[1])[0]
        require(abs(d-FORM[j])<F(1,1000),'form factor')
        print('e'+str(j+1),len(pts),fmt(d,5),fmt(leg),fmt(peak))
    print('Fraction from |true energy| < 20 meV at central marker, lower %')
    print('e1 without width calibration >',subgap(0,17))
    for j in range(4):
        print('e'+str(j+1),'sigma<=10.65 >',subgap(j,(62,57,53,42)[j],SIG),
              'sigma<=7.7 >',subgap(j,(88,85,85,83)[j],F('7.7')))
    print('Positive wing | lower data ratio vs upper theory ratio, floor 42, sigma<=7.7')
    for j in range(4):
        print('e'+str(j+1),*wing(j))
    print('Wide response | poles, max absolute error upper, possible peak grid, half-height bracket')
    for j in range(4):
        models=[]
        for split in (0,1):
            pts=witness(j,split)
            n=moments(pts,j,split)
            sector(n)
            z,err=check_curve(pts,j)
            models.append(z)
            print('e'+str(j+1),('arc','split')[split],n,fmt(err,4,True),*edge(j,pts))
        dist=max(abs(u-v) for u,v in zip(*models))+2*ERR
        require(dist<4,'marker contrast')
        print('pair maximum discrepancy <=',fmt(dist,4,True))
        compare(j)
    print('Mutation controls')
    p=witness(0,0)
    negative('spin link 60 to 55',lambda:sector(7,spin=55))
    negative('uniform for PDW transfer',lambda:sector(8,q=0))
    negative('reverse one weight',lambda:moments(((p[0][0],-p[0][1]),)+p[1:],0,0))
    negative('satellite shift',lambda:moments(p[:-1]+((p[-1][0]+1,p[-1][1]),),0,0))
    negative('exchange arc and split',lambda:moments(witness(3,1),3,0))
    negative('remove occupation',lambda:check_curve(p,0,occupied=False))
    negative('replace wide response by 7.65',lambda:check_curve(p,0,sig=F('7.65')))
    negative('opposite offset',lambda:check_curve(p,0,delta=-DELTA))
    negative('claim 50 percent uncalibrated',lambda:subgap(0,50))
    print('PASS | 140 plotted markers, 280 forward values, 8 lifts, 9 controls')
    print('Conditional on the transcribed plot, error budgets and model assumptions.')


if __name__=='__main__':
    main()
