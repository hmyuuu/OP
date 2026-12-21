#!/usr/bin/env python3
"""PC-90386, review of issue 3456. Python 3.10+ standard library only.

python3 -I -B verify_review.py [--pinned-dir path/to/rheometry-half-loss]
No target code is imported or run. The optional path is a local checkout at
6fae2f0f2737e7dabfae34cde3652929f4ee8cfb. It only adds integrity checks.
The polynomial and the two numerical schedules below are the mathematical
inputs of Zhang and Cui, submission/proof.md lines 44-61, 79 (CC BY 4.0).
https://github.com/DelicateNorman/rheometry-half-loss/tree/6fae2f0f2737e7dabfae34cde3652929f4ee8cfb
"""
import argparse
from bisect import bisect_left
from decimal import Decimal, getcontext
from fractions import Fraction as Q
from hashlib import sha1
from math import comb, isqrt
from pathlib import Path

PINS = {
    "submission/design.py": "dacde8a9e3f009c4f2555dbaee775386e2edd133",
    "submission/compare.py": "a46aad133045e25254e0874c47482acc04504d2c",
    "submission/windows.py": "39ac9d48bd07ededee2cfaa20d6e21a5361fdce8",
    "submission/dual.py": "f5fe0ea11b9c7d4b47ad725de4fd324fddbf9334",
    "submission/reject.py": "773f4cb27a50c7db0b89060f3475461242dadbeb",
    "submission/gaps.py": "a4865fc6c65f708d284ef2a657a9aed34531fb27",
    "submission/residual.py": "22846b9f890f9038c7c618f2ed303bc463b56af0",
    "submission/proof.md": "cc32faf0b5f8afa1ae594cfc2c1ac2aab84fed55",
    "check_output.txt": "fd49d0c09f4dcd41d09b9a361cb98926318afdbe",
}


def require(ok, why):
    if not ok:
        raise ValueError(why)


def pin_check(folder):
    for rel, expected in PINS.items():
        f = folder / rel
        require(not f.parent.is_symlink() and not f.is_symlink(), rel + " symlink")
        b = f.read_bytes()
        digest = sha1(b"blob %d\0" % len(b) + b).hexdigest()
        require(digest == expected, rel + " differs from pinned input")
        print("pin", rel, digest)


def reject(name, label, predicate, diagnostic):
    # In single-control mode apply the positive test to the mutant and
    # exit nonzero on the failed inequality. Normal mode requires rejection.
    if mutation == name:
        if not predicate:
            raise SystemExit("FAIL " + label + " | " + diagnostic)
        raise SystemExit(0)
    if predicate:
        raise ValueError("mutation escaped: " + label)
    print("REJECT", label, diagnostic)


getcontext().prec = 56
S = 10**20


def dec(k, places=12):
    """For reporting only. Rounded down on the scaled integer grid."""
    return f"{Decimal(k * 10**places // S).scaleb(-places):.{places}f}"


def up(k):
    return str(Decimal(-((-k * 10**12) // S)).scaleb(-12))


class Box:
    """Inclusive fixed-point endpoints. Raw constructor takes scaled integers."""
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi):
        if lo > hi:
            raise ArithmeticError("reversed")
        self.lo, self.hi = lo, hi

    def hull(self, other):
        return Box(min(self.lo, other.lo), max(self.hi, other.hi))

    def pad(self, radius):
        return Box(self.lo - radius, self.hi + radius)

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, b):
        if isinstance(b, int):
            return Box(self.lo + b*S, self.hi + b*S)
        return Box(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return -self + b

    def __mul__(self, b):
        if isinstance(b, int):
            return Box(self.lo*b, self.hi*b) if b >= 0 else -self*(-b)
        if self.lo >= 0 and b.lo >= 0:
            return Box(self.lo*b.lo//S, -(-self.hi*b.hi//S))
        p = (self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi)
        return Box(min(p)//S, -(-max(p)//S))

    __rmul__ = __mul__

    def __truediv__(self, b):
        if isinstance(b, int):
            if b <= 0:
                raise ArithmeticError("divisor")
            return Box(self.lo//b, -(-self.hi//b))
        if b.lo <= 0:
            raise ArithmeticError("denominator touches zero")
        return Box(self.lo*S//(b.hi if self.lo >= 0 else b.lo),
                   -(-self.hi*S//(b.lo if self.hi >= 0 else b.hi)))

    def __rtruediv__(self, a):
        return box(a)/self

    def sqrt(self):
        return Box(isqrt(self.lo*S), isqrt(self.hi*S)+1)

    def log(self):
        # Decimal.ln is correctly rounded (nearest even). In this range
        # conversion to Decimal is exact and 1 scaled unit dwarfs 1 ulp.
        if not 1 <= self.lo <= self.hi <= S*S:
            raise ArithmeticError("log domain")
        def end(n):
            return int((Decimal(n)/S).ln()*S)
        a = end(self.lo)
        return Box(a-1, (a if self.lo == self.hi else end(self.hi))+1)


def box(num, den=1):
    if isinstance(num, str):
        num = Q(num)
    if isinstance(num, Q):
        num, den = num.numerator, den*num.denominator
    return Box(num*S//den, -(-num*S//den))


def sq(x):
    return x*x


a, b, outer, top = map(box, ('5.36932', '9.89897', '5.36931', '9.89898'))
D, target = b-a, box('.67620')
PI = Box(314159265358979323846, 314159265358979323847)
control = [0, -18884, -35423, 63157, -37299, 1701, 2452, 2513, 0]
# T in degree 8 Bernstein form, denominator 800000, including affine part.
t_num = [8*(536932+k) + j*452965 for j,k in enumerate(control)]
v_num = [y-x for x,y in zip(t_num,t_num[1:])]  # V has denominator 452965
left = (61695,65671,71104,77630,84881,92499,100148,107534,114414,120600,
        125958,130403,133893,136425,138024,138738,138635,137794,136301,
        134248,131728,128885,126181,123372,120271,116962,113527,110039,
        106561,103151,99856,96716,93763,91020,88505,86229,84245,82761,
        81512,80490,79681)
right = (45313,44523,43905,43449,43144,42976,42930,42989,43138,43359,
         43635,43951,44289,44634,44970,45281,45556,45782,45947,46044,
         46065,46007,45873,45659,45363,44991,44550,44049,43498,42908,
         42291,41659,41025,40398,39789,39206,38653,38137,37654,37200,36764)


def bern(p, j, n):
    d = len(p)-1
    return sum(k * comb(d,i) * j**i * (n-j)**(d-i) for i,k in enumerate(p))


def node(j,n):
    return box(bern(t_num,j,n),800000*n**8), box(bern(v_num,j,n),452965*n**7)


def geometry():
    # Verify the hard-coded pi bracket by Machin's identity. The tangent
    # of 4 atan(1/5) is 120/119, so subtracting atan(1/239) gives pi/4.
    def atan_bounds(q):
        total = sum(Q((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(20))
        return total,total+Q(1,41*q**41)
    x,y = atan_bounds(5)
    z,w0 = atan_bounds(239)
    require(PI.lo < (16*x-4*w0)*S < (16*y-4*z)*S < PI.hi, "pi enclosure")
    # Blossom at the two endpoints with all possible multiplicities.
    p = v_num[:]
    for order,(low,high) in enumerate([('.655','1.16'),('-3.3','3.3'),(-90,90),(-1700,1700)]):
        d = len(p)-1
        hull = []
        for j in range(32):
            for k in range(d+1):
                row = p
                for i in range(d):
                    z = j + (i < k)
                    row = [(32-z)*x+z*y for x,y in zip(row,row[1:])]
                hull.append(Q(row[0],452965*32**d))
        require(Q(str(low)) < min(hull) <= max(hull) < Q(str(high)), "Bernstein hull")
        print("V derivative",order,"hull",dec(box(min(hull)).lo),up(box(max(hull)).hi))
        p = [d*(y-x) for x,y in zip(p,p[1:])]
    require(node(0,1)[1].hi < node(1,2)[1].lo and
            node(1,1)[1].hi < node(1,2)[1].lo, "nonmonotonicity")
    v, w, u, A, width = map(Q, ['.655','1.16','3.3','5.36932','4.52965'])
    m1 = (1700/v+3*u*90/v**2+2*u**3/v**3)/width
    m2 = 90/A+3*width*w*u/A**2+2*width**2*w**3/A**3
    require(m1 < 1088 and m2 < Q('18.981') and m1+15*m2 < 1500, "curvature")
    lip = u/(v*width)
    require(lip < Q("1.113") and lip/v < Q("1.699"), "inverse derivative")
    require(width*v/2-Q('.186')-Q('.1') > Q('1.19'), "core length")
    require(lip/v-Q('.1')-1/Q('.478')+1/Q('2.38') < 0, "left sign")
    require(1/Q('.294')-1/Q('2.38')-Q('1.5')/Q('5.36')-lip/v > 0, "right sign")
    print("curvatures <=",up(box(m1).hi),up(box(m2).hi),
          "inverse slopes <=",up(box(lip).hi),up(box(lip/v).hi))


def layer(tab, i, n):
    k, r = divmod(i*40, n)
    if k == 40:
        return box(tab[k],10**6)
    return box((n-r)*tab[k]+r*tab[k+1], n*10**6)


def mean_log(x,y):
    # Integrated Taylor series of log(1+q v^2). |q|<=.15.
    q = -y/x
    require(max(-q.lo,q.hi)*20 <= 3*S, "series range")
    acc = box(0)
    for k in range(18,0,-1):
        acc = q*(acc+box(1,k*(2*k+1)))
    return (x.log()-acc).pad(S//10**17)


LOG4 = box(4).log()


def totals(c,d,l,r):
    ab = 2*(mean_log(c,l)+mean_log(d,-r))+LOG4
    plus = mean_log(c+d,l-r)
    return ab-2*plus, ab-plus-mean_log(d-c,-l-r)


def core_density(t,c,d):
    return 2*c*d/(PI*t*((sq(t)-sq(c))*(sq(d)-sq(t))).sqrt())


def strip(c,d,l,r,unit,side,sample):
    x, y = l*unit, r*unit
    t = c+x if side == 0 else d-y
    v = sample(t)
    p, step, h = (c,x,l) if side == 0 else (d,-y,r)
    # Tangent of the concave factor, secant of the other, and two moments.
    base = (p+t).sqrt()
    tangent = p/base
    slope = step*(p+2*t)/(2*(p+t)*base)
    if side == 0:
        sec0 = d/(sq(d)-sq(t)).sqrt()
        sec1 = (d-y)/(sq(d-y)-sq(t)).sqrt()
        lower = (d-y)/(sq(d)-sq(t)).sqrt()
    else:
        sec0 = c/(sq(t)-sq(c)).sqrt()
        sec1 = (c+x)/(sq(t)-sq(c+x)).sqrt()
        lower = c/(sq(t)-sq(c)).sqrt()
    factor = D*v/(t*h.sqrt())
    cap = factor*(tangent*(sec0+sec1)/2 + slope*(sec0+3*sec1)/8)
    floor = factor*(c if side == 0 else d-y)*lower/base
    return cap, floor


def windows(n=1600, m=32):
    require(n % 40 == 0 and len(left)==len(right)==41, "window cover")
    for data,limit in ((left,139000),(right,47000)):
        require(0 < min(data) <= max(data) < limit, "layer width")
        require(max(abs(x-y) for x,y in zip(data,data[1:]))*80 < 700000,"layer derivative")
    # |l'|, |h'| < 6, |l''|, |h''| < 15, l,h>5 and h-l>1.29.
    # log of either or their sum has |second derivative|<5, difference <110.
    # Thus |U''| < 135, |(J-kU)''| < 30 + .69*135 < 160.
    require((D*box('1.16')+box('.7')).hi < 6*S and (D*box('3.3')).hi < 15*S,
            "window derivatives")
    require(30/Q('1.29')+(12/Q('1.29'))**2 < 110, "gap curvature")
    require(Q('.15')**19/(19*39*(1-Q('.15'))) < Q('1e-17'), "Taylor tail")
    err = box(160,8*(2*n)**2).hi
    data = []
    for i in range(n+1):
        c,d = node(i,2*n)[0],node(i+n,2*n)[0]
        l,r = layer(left,i,n),layer(right,i,n)
        j,u = totals(c,d,l,r)
        require(u.lo-err > 4*S, "U floor")
        data.append((c,d,l,r,u,j-target*u))
    slack = min(row[5].lo for row in data)-err
    require(slack > S//20000, "J-kU enclosure")
    # Table only chooses a test rank. The Lipschitz error covers every t.
    table = [node(i,32768) for i in range(32769)]
    absc = [p.lo for p,v in table]
    def sample(t):
        k = min(len(absc)-1, bisect_left(absc,(t.lo+t.hi)//2))
        p,v = table[k]
        dist = max(t.hi-p.lo,p.hi-t.lo)
        return v.pad((1113*dist+999)//1000)
    mid, cap, floor = S,S,10*S
    for i in range(n):
        c,d,l,r,u = [x.hull(y) for x,y in zip(data[i][:5],data[i+1][:5])]
        u = u.pad(err)
        for t in (c+l+box('.1'),d-r-box('.1')):
            mid = min(mid,S-(D*box('1.16')*core_density(t,c+l,d-r)/u).hi)
        for k in range(m):
            unit = box(k,m).hull(box(k+1,m))
            for side in (0,1):
                peak,low = strip(c,d,l,r,unit,side,sample)
                cap, floor = min(cap,S-(peak/u).hi),min(floor,low.lo)
    require(mid>0 and cap>0 and floor>box('1.08').hi, "window density")
    print("windows",n,"strip subdivisions",m,"J-kU >=",dec(slack),
          "middle slack >=",dec(mid),"strip slack >=",dec(cap),"strip floor >=",dec(floor))
    c,d,l,r,_,_ = data[0]
    j,u = totals(c,d,l,r)
    excess = j-box('.69')*u
    require(excess.hi < 0, "control sign")
    reject("overclaim","k=0.69 at c=0",excess.lo >= 0,"J-kU <= "+up(excess.hi))
    # At u=0 both endpoint factors are constants. The limit is exact.
    small = l/2
    j,u = totals(c,d,small,r)
    q = D*node(0,1)[1]*d/((2*c*small*(sq(d)-sq(c))).sqrt()*u)
    require(q.lo>S and (j-target*u).lo>0,"narrow-strip control prerequisites")
    reject("half-layer","L(0)/2, objective still passes",q.hi<=S,"limiting cap ratio >= "+dec(q.lo))


def floor_core(n=192):
    # Enclose V on [i/(2n),(i+2)/(2n)] from either side of the center.
    points = [node(j,2*n) for j in range(2*n+1)]
    spans = [p[0].hull(q[0]) for p,q in zip(points,points[1:])]
    rad = box('3.3').hi//(2*n)+1
    bound = 10*S
    for i in range(n):
        c,d = spans[i],spans[i+n]
        for j in range(n):
            t = spans[i+j].hull(spans[i+j+1])
            v = points[i+j+1][1].pad(rad)
            # Positive factors on the physical part of the box.
            den = (sq(t)-sq(c)).hi*(sq(d)-sq(t)).hi
            root = Box(isqrt(den),isqrt(den)+1)
            bound = min(bound,(2*D*v*c*d/(PI*t*root)).lo)
    require(bound > box('1.08').hi,"core floor")
    print("core",n,"by",n,"floor >=",dec(bound))


def transport(n=512):
    h = n//2
    require(n==2*h,"even mesh")
    scale = 10**9
    # Exact rational nodes. After clearing denominators a two-point
    # divided difference is just an integer quotient, even near the diagonal.
    den, vden = 800000*n**8, 452965*n**7
    t = [bern(t_num,i,n) for i in range(n+1)]
    v = [bern(v_num,i,n) for i in range(n+1)]
    vp = [7*(y-x) for x,y in zip(v_num,v_num[1:])]
    om = [scale*den*y//(x*vden) for x,y in zip(t,v)]
    require(0 < min(om) <= max(om) < scale, "positive log derivatives")
    sqt = [sq(box(x,den)) for x in t]
    gains = [[10*scale]*h for _ in range(2)]
    for i in range(h):
        for side, base, idx in [(0,a,i),(1,b,i+1+h)]:
            z = (box(t[idx],den)/base).sqrt().sqrt()
            power = sq(base)*z
            terms = []
            for _ in range(4):
                terms.append(power)
                power = power*sq(z)
            for j in range(h):
                point = sqt[i+j+(2 if side==0 else 0)]
                rate = sum(point/(p-point if side else point-p) for p in terms)/2
                gains[side][j] = min(gains[side][j],rate.lo*scale//S)
    require(min(map(min,gains))>scale,"g lower bound")
    error = Q(3*1500,8*n*n)
    require(error < Q('.003'),"interpolation")
    cube = [x**3 for x in t]
    square = [x*x for x in t]
    for side,sign in enumerate([1,-1]):
        A = [[0]*(n+1) for _ in t]
        for i in range(n+1):
            diag = (Q(n*bern(vp,i,n),v[i])*Q(100000,452965)
                    -3*Q(v[i]*den,vden*t[i]))
            A[i][i] = int(sign*diag*scale//1)*scale
            for j in range(i):
                numer = 2*den*(v[i]*cube[j]-v[j]*cube[i])
                denom = vden*t[i]*t[j]*(square[i]-square[j])
                A[i][j] = A[j][i] = (sign*scale*numer//denom)*scale
        g = gains[side]
        edge = [g[0]]+[min(x,y) for x,y in zip(g,g[1:])]+[g[-1]]
        lowest, pointwise = None, None
        for k in range(h+1):
            weights = om[k:k+h+1]
            for j,g0 in enumerate(edge):
                row = A[k+j][k:k+h+1]
                z = [x+g0*y for x,y in zip(row,weights)]
                small = min(z)
                trapezoid = 2*sum(z)-z[0]-z[-1]
                score = 46*n*small+54*trapezoid
                if lowest is None or score < lowest:
                    lowest = score
                if pointwise is None or small < pointwise:
                    pointwise = small
        nodal = Q(lowest,100*n*scale**2)
        require(nodal>Q('.009') and nodal>error, "integrated transport")
        print("transport",sign,"rows",(h+1)**2,"nodal >=",dec(box(nodal).lo),
              "after interpolation >=",dec(box(nodal-error).lo))
        # The mutation is a change to this sufficient test, not a
        # counterexample to the original game.
        reject("no-average-plus" if side==0 else "no-average-minus",
               "price every rank at the minimum, sign "+str(sign),
               Q(pointwise,scale**2)>error,
               "minimum lower sample "+dec(box(pointwise,scale**2).lo))


def physical(x):
    v = 2*box(x+1,x+16).sqrt()
    return (1+v)/(1-v)


def residual(extreme, opposite, point, beta):
    # twice atanh of a scaled cross-ratio, evaluated by two log ratios
    x = (point-extreme) if point.lo>extreme.hi else (extreme-point)
    y = (point-opposite) if point.lo>opposite.hi else (opposite-point)
    u = (x/y).sqrt()
    v = u*(opposite/extreme).sqrt()
    return ((1+v)/(1-v)).log()+(beta-1)*((1+u)/(1-u)).log()


def cost(e,f,beta,h,direction,count=256):
    """Integral of S dt. Linear interpolation in x=s^2 with exact weights."""
    if h.hi == 0:
        return box(0)
    delta = (1-beta)*e*f
    center = e if direction<0 else f
    require(0<h.lo<=h.hi<=S//8 and (f-e).lo>2*S and
            0<delta.lo<=delta.hi<100*S,"quadrature hypotheses")
    require((sq(e-h)-delta).lo>0 if direction<0 else (sq(f)-delta).lo>0,
            "strip sign")
    # g=q*R, q=t-delta/t, R=[(t+e)(t+f)(f-e+hx)]^(-1/2).
    # For 5<t,e,f<10, q in (0,10), |q'|<=.625, |q''|<=.025.
    # R<1/14, |(log R)'|<=.04375, |(log R)''|<=.00211,
    # so |g''|<.01. Linear remainder <=.01*(2/count)^2/8.
    def value(i):
        z = h*box(i*i,count*count)
        t = center+direction*z
        return (t-delta/t)/((t+e)*(t+f)*(f-e+z)).sqrt()
    total, prev = box(0),value(0)
    for j in range(count):
        k = j+1
        curr = value(k)
        # Integrate 1-s^2 and s^2(1-s^2) on [j/count,k/count].
        m0 = box(3*count**2-k**3+j**3,3*count**3)
        m1 = box(5*count**2*(k**3-j**3)-3*(k**5-j**5),15*count**5)
        w = (m1*count**2-m0*j**2)/(2*j+1)
        total += (m0-w)*prev+w*curr
        prev = curr
    return 4*h*h.sqrt()*total.pad(box(1,300*count**2).hi)


def split(c,d,L,R,p,extra=None):
    e,f = c+L,d-R
    require(5*S<c.lo and d.hi<10*S and (f-e).lo>0,"split geometry")
    l,r,y = 1/sq(f),1/sq(e),1/sq(c)
    beta = (2*e*f/(e+f)).log()*2 / (4*(1-sq(y))/(r-l)).log()
    moment = (l*r).sqrt()+(beta-1)*(l+r)/2
    gain = y*(beta*y-moment)
    require((e/f+beta).lo>S and gain.lo>0, "dual sign")
    charge = p*(cost(e,f,beta,L,-1)+cost(e,f,beta,R,1))
    slack = None
    if extra is not None:
        sc = residual(r,l,y,beta)
        sd = residual(l,r,1/sq(d),beta)
        slack = ((f-a-L)*sc-R*sd).lo
        require(min(sc.lo,sd.lo,slack,extra.lo)>0, "prefix bound")
        charge += extra*sc
    plain = beta+charge
    return plain/(1+gain/(2*d.log())),plain,slack


def dual():
    a0,b0 = physical(1),physical(2)
    require(outer.hi<a0.lo<=a0.hi<a.lo<b.hi<b0.lo<=b0.hi<top.lo, "physical endpoints")
    print("physical t intervals",dec(a0.lo),up(a0.hi),dec(b0.lo),up(b0.hi))
    require((Q('.025')+2*Q('.625')*Q('.04375')+
             10*(Q('.00211')+Q('.04375')**2))/14 < Q('.01'),"strip curvature")
    zero = box(0)
    cut = box('7.6312')
    free = [split(c,d,zero,zero,zero) for c,d in [(outer,cut),(cut,top)]]
    m = box('7.6498')
    p1,p2 = box('.22231'),box('.23')
    require((1/(2*(b-m))).hi<p1.lo and (1/(2*(b-m-box('.075')))).hi<p2.lo,
            "increasing caps")
    inc = [split(outer,m,box('.125'),box('.045'),p1),
           split(m,top,box('.075'),zero,p2)]
    start,end = box('7.6087'),box('7.63415')
    require(((a0+b0)/2).hi<end.lo, "median coverage")
    decs = [split(outer,start,zero,box('.045'),1/(2*(start-box('.045')-a)))]
    for i in range(96):
        x,d = [start+(end-start)*j/96 for j in (i,i+1)]
        p = 1/(2*(top-x))
        decs.append(split(outer,d,box('.074'),box('.047'),p,box('.5')-p*(x-a)))
    for group,rows,goal in [('general',free,'.678106'),('increasing',inc,'.676094'),
                             ('decreasing',decs,'.676176')]:
        high = max(x.hi for x,_,_ in rows)
        require(high<box(goal).lo, "dual " + group)
        print(group,len(rows),"max <=",up(high),"first two <=",*(up(x.hi) for x,_,_ in rows[:2]))
        if group=='decreasing':
            print("decreasing peak >= ",dec(max(x.lo for x,_,_ in rows)),
                  "min prefix slack >=",dec(min(z for _,_,z in rows[1:])))
            require(max(x.lo for x,_,_ in rows)>box('.676174').hi,"decreasing diagnostic")
    require(any(x.lo>box('.676094').hi for _,x,_ in inc), "gain control sign")
    reject("no-gain","drop Green gain from increasing scores",
           all(x.hi<box('.676094').lo for _,x,_ in inc),
           "uncorrected max >= "+dec(max(x.lo for _,x,_ in inc)))
    # Earlier local caps from #3445, before and after the #3447 repair.
    m = box('7.647')
    for c,d,L,R,goal in [(outer,m,box('.12'),box('.04'),'.6762692'),
                         (m,top,box('.075'),zero,'.6762662')]:
        fixed,old,_ = split(c,d,L,R,box('.235'))
        require(fixed.hi<box(goal).lo and old.lo>box('.67627').hi, "old-cap audit")
        print("historical split without gain >=",dec(old.lo),"with gain <=",up(fixed.hi))
    m = box('7.63205')
    for c,d in [(a,m),(m,b)]:
        H = (4/(1/sq(c)-1/sq(d))).log()
        result = 2*(2*c*d/(c+d)).log()/H
        require(H.lo>2*S and result.lo>box('.67804').hi,"extreme halves")
        print("extreme half only, H >=",dec(H.lo),"objective >=",dec(result.lo))
    require((box('.678106')-target).hi==box('.001906').lo and
            target.lo>box('.67618').hi>box('.676094').hi, "comparison")


def predecessor(n=4000):
    """The earlier 0.67545 is an attribution in the paper, not a hypothesis."""
    L = [13506,12750,12075,11468,10921,10424,9973,9560,9182,8834,8513]
    R = [5193,5047,4913,4789,4675,4569,4470,4377,4290,4208,4131]
    eps,w,goal = box('.00223'),D/2,box('.67545')
    low,high = box('.989'),box('1.011')
    require((1-eps*D).lo>low.hi and (1+eps*D).hi<high.lo, "Titov derivative")
    kappa = low*(a+low*w)/(high*(a+high*w))
    rate = box(2).log()/(1+high*w/a).log()
    require(kappa.lo>box('.96').hi and rate.lo>box('1.92').hi and
            (kappa*rate).lo>box('1.84').hi, "Titov gain")
    for expr,lim in [(2-a/(a+b),'1.65'),(eps*b/sq(low),'.024'),
                     (2*high*b/(a*low),'3.78'),(2*high*w/(a*box(2).log()),'1.25'),
                     ((box('1.65')+box('.024')*box('4.78'))/box('.97'),'1.82')]:
        require(expr.hi < box(lim).lo,"compression constants")
    require(n%10==0, "old knots")
    def interpolate(seq,i):
        j = min(9,i*10//n)
        return box(seq[j]*n+(seq[j+1]-seq[j])*(i*10-j*n),100000*n)
    def curve(x):
        return x+eps*(x-a)*(b-x)
    # Direct boxes for caps. Apply the same conservative second derivative
    # bounds as in windows() in the normalized origin i/n.
    prev,slack,maxcap = None,S,0
    err = box(160,8*n*n).hi
    for i in range(n+1):
        z = a+w*i/n
        c,d = curve(z),curve(z+w)
        l,r = interpolate(L,i),interpolate(R,i)
        j,u = totals(c,d,l,r)
        slack = min(slack,(j-goal*u).lo-err)
        row = c,d,l,r,u,1+eps*(a+b-2*z)
        if prev:
            c,d,l,r,u,v = (x.hull(y) for x,y in zip(prev,row))
            z2 = sq(D*v/(2*u.pad(err)))
            A,B = c+l,d-r
            for t in (c,A):
                maxcap = max(maxcap,(z2*2*sq(B)/(l*t*(sq(B)-sq(t)))).hi)
            maxcap = max(maxcap,(z2*sq(2*d*A/B)/(r*(sq(B)-sq(A))*(B+d))).hi)
        prev = row
    require(maxcap<S and slack>box('.000009').hi>(goal*4*(physical(2)-b)/a).hi,
            "earlier arbitrary-loss lower bound")
    print("#3445 windows",n,"objective slack >=",dec(slack),"squared cap <=",up(maxcap))


def power(x,m,n):
    """Positive rational power by bisection of integer inequalities."""
    y = 1/x if m<0 else x
    def endpoint(t):
        lo,hi = 0,1
        value = t**abs(m)*S**n
        def fits(k):
            return k**n*S**abs(m)<=value
        while fits(hi):
            hi *= 2
        while lo+1<hi:
            j = (lo+hi)//2
            if fits(j):
                lo = j
            else:
                hi = j
        return lo
    return Box(endpoint(y.lo),endpoint(y.hi)+1)


def proposal():
    """Audit the quoted 0.64000, with the singularity isolated as in #3379."""
    low,high = 1/sq(physical(2)),1/sq(physical(1))
    require(box('.0102').hi<low.lo and high.hi<box('.035').lo, "band")
    require(((box('.25')-high)/(1+high/4)).lo>high.hi, "contour")
    # exp(.1) < 10/9 by the geometric series.
    for z in (box(9,10),box(160,9)):
        require((5*(z-4)/(3*(z+4))).lo>box('-1.25').hi and
                (5*(z-4)/(3*(z+4))).hi<box('1.25').lo,"shifted poles")
    cut = box('.0171734')
    for l,r in [(low,cut),(cut,high),(low,high)]:
        j = -2*((l.sqrt()+r.sqrt())/2).log()
        bound = j/(4*(1-sq(r))/(r-l)).log()
        if l is low and r is high:
            require(bound.hi<box('.76174').lo and
                    (j/(4/(r-l)).log()).lo>box('.76155').hi,"clean bound")
        else:
            require(bound.hi<box('.67814').lo, "old split")
    n = 1024
    ell, h = box('.01021'),box('.03468')
    require(low.hi<ell.lo<h.hi<high.lo and (-h.log()).lo>3*S, "power-law support")
    c,d = power(ell,-3,5),power(h,-3,5)
    grid = [(c*(n-i)+d*i)/n for i in range(n+1)]
    y = [power(z,-5,3) for z in grid]
    ly = [z.log()*25/16 for z in y]
    tau = box('-.95')
    # Fast lower bound for log distance. Scale to [1,2), then
    # log(1+u) >= u-u^2/2 for the small positive remainder.
    tab = [box(k,1024).log().lo for k in range(1024,2048)]
    ln2 = box(2).log().hi
    def loglow(t):
        require(0<t<S,"far interval")
        shift = S.bit_length()-t.bit_length()
        z = t << shift
        if z<S:
            z *= 2
            shift += 1
        k = z*1024//S
        u = z*1024//k-S
        return tab[k-1024]-shift*ln2+u-(u*u+2*S-1)//(2*S)
    worst = -S
    constant = box(2*n,3).log()
    for i in range(n):
        q = max(i-1,0)
        dy = 5*(c-d)*y[q]/(3*grid[q])
        C = ly[min(i+2,n)]-dy.log()
        require((C+box(n//2).log()).lo>tau.hi,"near envelope")
        score = tau+6*(1+constant+C-tau)/n
        far = 0
        for j in range(n):
            if abs(i-j)<2:
                continue
            dist = y[i].lo-y[j+1].hi if i>j else y[j].lo-y[i+1].hi
            far += max(0,ly[j+1].hi-loglow(dist)-tau.lo)
        worst = max(worst,score.hi+(2*far+n-1)//n)
    require(worst<box('-.011').lo,"old lower bound")
    print("#3379 power-law cells",n,"envelope <=",up(worst),"split and clean bounds pass")


mutation = None


def main():
    global mutation
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pinned-dir',type=Path,help='optional local repository root')
    parser.add_argument('--mutation', choices=['overclaim','half-layer',
                        'no-average-plus','no-average-minus','no-gain'],
                        help='run one intentionally failing test (expected status 1)')
    args = parser.parse_args()
    mutation = args.mutation
    if args.pinned_dir:
        pin_check(args.pinned_dir)
    if mutation:
        if mutation == 'no-gain':
            dual()
        elif mutation.startswith('no-average'):
            transport()
        else:
            windows()
        raise RuntimeError('control did not execute')
    geometry()
    windows()
    floor_core()
    transport()
    dual()
    predecessor()
    proposal()
    print("PASS independent enclosures and five rejected mutations")


if __name__ == '__main__':
    main()
