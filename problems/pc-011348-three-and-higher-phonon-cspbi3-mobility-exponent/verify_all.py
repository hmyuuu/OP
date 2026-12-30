#!/usr/bin/env python3
"""PC-011348. Offline interval certificate. Run with python3 -I -B.
All internal real endpoints are integers in units of 10^-26. No floats.
Source locations, model definitions and derivations are in proof.md.
"""
from fractions import Fraction
from math import isqrt


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


S = 10**26


def up(a, b):
    return -((-a)//b)


def decimal(x, places, upper=False):
    d = S//10**places
    n = up(x, d) if upper else x//d
    return ('-' if n < 0 else '') + str(abs(n)//10**places) + '.' + str(abs(n)%10**places).zfill(places)


def num(x):
    if isinstance(x, I):
        return x
    if isinstance(x, int):
        return I(x*S, x*S)
    a = Fraction(x)*S
    return I(a.numerator//a.denominator, up(a.numerator, a.denominator))


class I:
    __slots__ = ('l','h')

    def __init__(self, l, h):
        check(l <= h, 'empty interval')
        self.l, self.h = l, h

    def __neg__(self):
        return I(-self.h, -self.l)

    def __add__(self, other):
        o = num(other)
        return I(self.l+o.l, self.h+o.h)

    __radd__ = __add__

    def __sub__(self, other):
        return self+(-num(other))

    def __rsub__(self, other):
        return num(other)+(-self)

    def __mul__(self, other):
        o = num(other)
        if self.l >= 0 and o.l >= 0:
            return I(self.l*o.l//S, up(self.h*o.h, S))
        p = (self.l*o.l,self.l*o.h,self.h*o.l,self.h*o.h)
        return I(min(p)//S, up(max(p), S))

    __rmul__ = __mul__

    def __truediv__(self, other):
        o = num(other)
        if o.h < 0:
            return (-self)/(-o)
        check(o.l > 0, 'divisor touches zero')
        return I(self.l*S//(o.h if self.l >= 0 else o.l),
                 up(self.h*S,o.l if self.h >= 0 else o.h))

    def __rtruediv__(self, other):
        return num(other)/self

    def __pow__(self, n):
        check(n >= 0, 'power')
        a = num(1)
        for _ in range(n):
            a = a*self
        return a

    def root(self):
        return I(isqrt(self.l*S), isqrt(self.h*S)+1)

    def show(self, digits=6):
        return '['+decimal(self.l,digits)+', '+decimal(self.h,digits,True)+']'

    def inside(self, a, b):
        return self.l >= num(a).h and self.h <= num(b).l


def log_ratio(p,q):
    # log(p/q) = 2 atanh(t), t=(p-q)/(p+q) in [0,1/3].
    check(q <= p <= 2*q, 'log reduction')
    l, h = (p-q)*S//(p+q), up((p-q)*S,p+q)
    a, b = l*l//S, up(h*h,S)
    lo = hi = 0
    for j in range(1,56,2):
        lo += l//j
        hi += up(h,j)
        l, h = l*a//S, up(h*b,S)
    return I(2*lo, 2*hi+up(9*h,4*57))


LN2 = log_ratio(2,1)


def logpoint(x):
    check(x > 0, 'positive log argument')
    k = x.bit_length()-S.bit_length()
    p,q = x<<max(-k,0), S<<max(k,0)
    if p < q:
        p *= 2
        k -= 1
    return log_ratio(p,q)+k*LN2


def log(x):
    x = num(x)
    return I(logpoint(x.l).l, logpoint(x.h).h)


def exppoint(x):
    if x < 0:
        return 1/exppoint(-x)
    n = max(0, x.bit_length()-S.bit_length()+1)
    a,b = x>>n, up(x,1<<n)
    check(b <= S, 'exp reduction')
    p = q = l = h = S
    for j in range(1,29):
        p,q = p*a//(S*j), up(q*b,S*j)
        l += p
        h += q
    h += up(q,28)  # tail after term 28, ratio <= 1/29
    for _ in range(n):
        l,h = l*l//S, up(h*h,S)
    return I(l,h)


def exp(x):
    x = num(x)
    return I(exppoint(x.l).l,exppoint(x.h).h)


# Public Gamma z components in order Cs Pb Ix Iy Iz, modes 4-15.
VECTORS = """
-0.47063019065769 0.02560349516701 0.19425624192115 0.19425624192115 0.06040096054803
-0.71543234916839 0.03892136343539 0.29530022139900 0.29530022139900 0.09181901619299
0.04320459586585 -0.00235044135162 -0.01783303025013 -0.01783303025013 -0.00554490371036
-0.00000000000000 0.00000000000000 -0.08981641286060 0.08981641286060 0.00000000000000
0.00000000000000 -0.00000000000000 -0.66836205135311 0.66836205135311 -0.00000000000000
0.00000000000000 0.00000000000000 -0.21266212707466 0.21266212707467 0.00000000000000
-0.21183705888254 0.50948883420167 -0.32316193418036 -0.32316193418036 0.21209655113217
-0.08023677158524 0.19297727900262 -0.12240289982619 -0.12240289982619 0.08033505854443
-0.17048189788663 0.41002562943866 -0.26007375741716 -0.26007375741716 0.17069073165461
-0.00111925613230 -0.08881670679425 -0.01933701770532 -0.01933701770532 0.15330774694636
0.00592218768412 0.46994534311002 0.10231567627591 0.10231567627591 -0.81117916145025
-0.00162832743725 -0.12921321258429 -0.02813207412984 -0.02813207412984 0.22303671473531
"""
# mus[130::10] and mus2[13:] rounded to 8 decimal places.
MOBILITY = """
87.45830850 82.38824022
81.09156511 76.19066214
75.69848806 70.93589458
71.07110626 66.42259835
67.05586666 62.50221337
63.53725907 59.06302499
60.42683000 56.01956091
57.65592903 53.30540608
55.17040932 50.86822058
52.92707489 48.66628528
50.89105623 46.66582055
49.03390715 44.83934041
47.33219610 43.16416589
45.76645038 41.62144519
44.32035470 40.19537802
42.98013537 38.87261813
41.73408333 37.64181370
40.57218006 36.49324875
39.48580184 35.41855174
38.46748413 34.41047625
37.51073146 33.46269081
36.60986522 32.56973506
35.75989697 31.72669639
34.95642627 30.92931153
34.19555630 30.17378585
33.47382235 29.45674309
32.78813361 28.77516956
32.13572312 28.12636589
31.51410615 27.50790606
30.92104484 26.91760447
30.35451784 26.35348583
29.81269423 25.81375956
29.29391155 25.29679844
28.79665735 24.80112290
28.31955045 24.32537901
27.86132906 23.86833063
27.42083677 23.42884341
"""

# Numerical convention. SI powers of ten canceled analytically.
# H = h/(1e-34 Js), KB = k_B/(1e-23 J/K), e in 1e-19 C,
# eps0 in 1e-12 F/m, masses in 1e-27 and 1e-31 kg, lengths in A.
def atan_inv(m):
    terms = [Fraction((-1)**k,(2*k+1)*m**(2*k+1)) for k in range(23)]
    return I(num(sum(terms[:-1])).l,num(sum(terms)).h)


PI = 16*atan_inv(5)-4*atan_inv(239)
H, KB, E, EPS, AMU, ME = map(num, ('6.62607015','1.380649','1.602176634',
                                    '8.8541878188','1.66053906892','9.1093837'))
HB = H/(2*PI)
theta = 10*H/KB
vol = num('6.276')**3
die = num('5.964064')
mass = num('0.17')*ME
MI = num('126.904470')
soft = num('0.4027877691')
temps = list(range(140,501,10))


def rounded(x, n=9):
    d = S//10**n
    k = (x.l+d//2)//d
    check(2*max(abs(x.h-d*k),abs(x.l-d*k)) < d, 'rounding cell')
    return I(k*d,k*d)


def modes(mutation):
    V = [list(map(num,row.split())) for row in VECTORS.strip().splitlines()]
    Z = list(map(num,('1.37817','4.84271','-0.77119','-0.77119','-4.67850')))
    if mutation == 'iodine sign':
        Z[-1] = -Z[-1]
    check(sum(Z).inside('0','0'), 'Born neutrality')
    M = [num('132.905452'),num('207.2'),MI,MI,MI]
    weights = [sum(z*u/m.root() for z,u,m in zip(Z,row,M))**2 for row in V]
    P = [sum(weights[i:i+3]) for i in range(0,12,3)]
    check(P[1].inside('-1e-20','1e-20'), 'silent triplet')
    check((sum(P)-sum(z*z/m for z,m in zip(Z,M))).inside('-1e-11','1e-11'),
          'Gamma charge closure')
    TO = list(zip(map(num,('0.2640983126','0.7962454209','2.6266114211')),
                  [P[0],P[2],P[3]]))
    coeff = 10**7*E**2/(EPS*vol*AMU*(2*PI)**2)
    if mutation != 'unscreened splitting':
        coeff = coeff/die
    LO = []
    for i,(f,_) in enumerate(TO):
        a = f.h
        b = TO[i+1][0].l if i < 2 else 10*S
        def secular(t):
            return 1+coeff*sum(p/(w*w-t*t) for w,p in TO)
        for _ in range(46):
            c = (a+b)//2
            r = secular(I(c,c))
            if r.h < 0:
                a = c
            elif r.l > 0:
                b = c
            else:
                break
        check(secular(I(a,a)).h < 0 < secular(I(b,b)).l, 'root bracket')
        l = I(a,b)
        p2 = 1/(coeff**2*sum(p/(w*w-l*l)**2 for w,p in TO))
        LO.append((l,p2))
    check((sum(p for _,p in LO)-sum(P)).inside('-1e-10','1e-10'), 'LO sum')
    check(LO[-1][0].inside('3.9378','3.9379'), 'LO3 calibration')
    return [[(rounded(f,10),rounded(p,11)) for f,p in group] for group in (TO, LO)]


def baseline(mutation=''):
    # Each printed datum is treated as an interval of +/- 0.5e-8.
    err = I(-S//200000000,S//200000000)
    rows = [[num(x)+err for x in row.split()] for row in MOBILITY.strip().splitlines()]
    check(len(rows)==len(temps),'baseline length')
    m1,m12 = zip(*rows)
    B = [b/a for a,b in rows]
    lt = [log(T) for T in temps]
    ctr = [x-sum(lt)/len(lt) for x in lt]
    den = sum(t*t for t in ctr)
    c = [t/den for t in ctr]
    if mutation == 'slope sign':
        c = [-x for x in c]
    check(sum(c).inside('-1e-18','1e-18'), 'centering')
    check(sum(t*x for t,x in zip(c,lt)).inside('0.999999','1.000001'),'slope orientation')
    g1,g12 = [-sum(x*log(y) for x,y in zip(c,m)) for m in (m1,m12)]
    check(g1.inside('.89328','.89329') and g12.inside('.97200','.97202'), 'OLS')
    check(all(b.inside('.85','.95') for b in B), 'retention')
    return m1,m12,B,c,g1,g12


def thermal(f,T):
    a = 1/(exp(theta*f/T)-1)
    return a,a+1


def variance(T):
    return 10*HB*sum(thermal(soft,T))/(4*PI*soft*MI*AMU)


def rate_scale(T):
    # Result in 10^12 s^-1 per numerical K_1(x,T)/sqrt(x).
    Gsq = (E**2/(vol*EPS*die))**2*HB/(4*PI*AMU)
    return 10**11*vol/(2*PI*HB**2)*(2*mass/(KB*T)).root()*Gsq


def spectrum(TO, LO, T, mutation=''):
    # row (positive transfer frequency, absorption and emission weights)
    A,B = thermal(soft,T)
    w = A+B
    simple = []
    triple = []
    expected = num(0)
    for group,n in ((LO,1),(TO,2)):
        for f,p in group:
            a,b = thermal(f,T)
            if n == 1:
                simple.append((f,p*a/f,p*b/f))
            expected += n*p*(a+b)/(3*f)
            if mutation == 'drop TO' and n == 2:
                continue
            factor = n*p/(3*f*w*w)
            mult = 1 if mutation == 'mixed multiplicity' else 2
            for d,plus,minus in ((-2,A*A,B*B),(0,mult*A*B,mult*A*B),(2,B*B,A*A)):
                u = f+d*soft
                L,R = factor*a*minus, factor*b*plus
                if u.h < 0:
                    u = -u
                    if mutation != 'negative sideband':
                        L,R = R,L
                check(u.l > 0,'exactly elastic transfer')
                check((R/L-exp(theta*u/T)).inside('-1e-16','1e-16'),'detailed balance')
                triple.append((u,L,R))
    check((sum(a+b for _,a,b in triple)-expected).inside('-1e-16','1e-16'),
          'three-line weight sum')
    return simple,triple


def gas(z, f):
    r = z/f
    a = log(r.root()+(1+r).root())
    b = num(0) if r.h <= S else log(r.root()+I(max(0,r.l-S), r.h-S).root())
    return (a,b)


def kernel(z, rows):
    return sum(l*a+h*b for f,l,h in rows for a,b in [gas(z,f)])


def finite_range(TO,LO):
    # Eq. (18), isotropic flat example. The direct weight is divided by 9^3.
    cap = 0
    for T in temps:
        one,three = spectrum(TO,LO,T)
        J = num(0)
        for f,l,r in three:
            z = log(T/(theta*f))
            J += (l+r)*(1+I(max(0,z.l),max(0,z.h)))
        eta2 = (num('.08')*variance(T)/variance(300))**2*2/3
        q = J*eta2/(9**3*sum(l+r for f,l,r in one))
        cap = max(cap,q.h)
    check(cap < num('.000758').l, 'finite range budget')
    print('Flat example L=4, |b|=0.08: max J_T/M1 <=', decimal(cap,10,True))


def grid(TO,LO):
    # The monotone kernels are functions of z=x T/theta, common to all T.
    rows = sum(spectrum(TO,LO,300), [])
    nodes = {S//10000,400*S}
    k = min(nodes)
    while k < 400*S:
        nodes.add(k)
        k = k*101//100
    nodes.update(f.l for f,_,_ in rows)
    for k in sorted(nodes):
        z = I(k,k)
        v = [v for f,_,_ in rows for v in gas(z,f)]
        yield z,[x.l for x in v],[x.h for x in v]


def dotpair(v, coef):
    lo = sum(x*y for x,y in zip(v[0],coef[0]))
    hi = sum(x*y for x,y in zip(v[1],coef[1]))
    return I(lo//S,up(hi,S))


def coeffs(rows):
    v = [x for _,a,b in rows for x in (a,b)]
    return [x.l for x in v],[x.h for x in v]


def tail_mass(x):
    return (x*x+2*x+2)*exp(-x)


def packets(nodes, TO, LO, T, B):
    primary,extra = spectrum(TO,LO,T)
    c1,c3 = coeffs(primary),coeffs(extra)
    norm1 = sum(l+r for _,l,r in primary)
    # K1 >= c0 sqrt(x), for x<=1. Also K1 >= c0, for x>=1.
    c0 = sum(l/(1+theta*f/T).root() for f,l,_ in primary)
    result = []
    J = num(0)
    last = None
    for z,v,w in nodes:
        x = z*theta/T
        K = dotpair((v[:6],w[:6]),c1)
        L = dotpair((v[6:],w[6:]),c3)
        m = tail_mass(x)
        if last is None:
            check(x.h < S, 'left cutoff')
            left = x*x/c0
            J += x*(1+x.root())/(c0*c0)
        else:
            oldK,oldL,oldm = last
            weight = oldm-m
            weight = I(max(0,weight.l),weight.h)
            Kbin = I(oldK.l,K.h)
            r = I(oldL.l,L.h)/Kbin
            W = weight/Kbin
            result.append((W.l,W.h,r.l,r.h))
            J += W*(1+x.root())/Kbin
        last = K,L,m
    check(x.l > S, 'right cutoff')
    rest = left+m/K
    J += 2*(x**3+3*x*x+6*x+6)*exp(-x)/(K*K)
    total = I(sum(row[0] for row in result),sum(row[1] for row in result)+rest.h)
    Cmax = norm1*J/(B*total)
    mu = (10000*E/mass)*4/(3*PI.root())*total/rate_scale(T)
    return result,rest.h,total,Cmax,mu


def trial_d(samples, sign, beta):
    # Heuristic search for a useful affine bound. No accuracy assumption.
    l,r = -S//2, 2*S
    data = [(wl+wh,h) for wl,wh,h in samples if wh > S//10**8]
    target = beta*sum(w for w,h in data)
    for _ in range(15):
        d = (l+r)//2
        v = 0
        threshold = 2*d+d*d//S
        for w,h in data:
            if sign*h > 0:
                if sign*d > 0:
                    v += w*S if sign*d >= sign*h else w*d*S//h
            elif sign*(threshold-h) > 0:
                v += w*S
        if sign*(v-target) < 0:
            l = d
        else:
            r = d
    return (l+r)//2


def support(rows,rest,total,B,shift,scale,sign):
    # Bound sign*(R-1) from above. Choose unfavorable h endpoint on each bin.
    if sign > 0:
        samples = [(l,u,shift.l+scale.l*a//S) for l,u,a,b in rows]
    else:
        samples = [(l,u,shift.h+up(scale.h*b,S)) for l,u,a,b in rows]
    check(scale.l >= 0 and shift.l >= -S//2,'rate floor')
    d = trial_d(samples,sign,(B.l+B.h)//2)
    check(-S//2 <= d <= 2*S,'dual search range')
    D = (S+d)**2
    lam = I(sign*S**3//D,up(sign*S**3,D))
    common = ((lam-sign)*B).h
    num_hi = 11*S*rest
    for l,u,h in samples:
        # Exact sup over 0<=v<=1 at v=0,1 or stationary v=d/h.
        rhs = max(0, up(sign*S**2,S+h)-lam.l)
        if 0 < sign*d < sign*h:
            rhs = max(rhs,up(d*d*S*S,abs(h)*D))
        z = common+rhs
        num_hi += z*(u if z >= 0 else l)
    value = up(num_hi,S)
    return (I(value,value)/(B*total)).h


def ratio(rows,rest,total,B,shift,scale):
    args = rows,rest,total,B,shift,scale
    return I(S-support(*args,-1),S+support(*args,1))


def run_model(TO,LO):
    m1,m12,B,c,g1,g12 = baseline()
    print('Common 37-temperature fit: gamma1',g1.show(7),'gamma12',g12.show(7),
          'difference',(g12-g1).show(7))
    print('300 K electron mobilities [cm^2/(V s)]:',m1[16].show(),m12[16].show())
    v0 = variance(300)
    print('300 K silent variance [A^2]:',v0.show(8))
    print('Isotropic |a| at eta=0.04 [A^-2]:',(num('.04')/(num(6).root()*v0)).show(8))
    print('Trace-free a at eta=0.04 [A^-2]:',(num('.04')/(num(3).root()*v0)).show(8))
    nodes = list(grid(TO,LO))
    print('Integration cells excluding two tails:',len(nodes)-1)
    cases = [('.04',1),('.04',0),('.04',-1),('.06',0),('.10',-1)]
    acc = {case:[] for case in cases}
    Ctop = 0
    discrepancy = 0
    for i,T in enumerate(temps):
        rows,rest,total,Cmax,mu = packets(nodes,TO,LO,T,B[i])
        check(mu.l <= m1[i].l and m1[i].h <= mu.h,'mobility normalization')
        val = mu/m1[i]-1
        discrepancy = max(discrepancy,-val.l,val.h)
        Ctop = max(Ctop,Cmax.h)
        t = variance(T)/v0
        for case in cases:
            a,s = case
            eta = num(a)*t
            b = s*num('1.5').root()*eta
            shift = 2*b+b*b
            R = ratio(rows,rest,total,B[i],shift,eta*eta)
            check(R.l > 0, 'positive mobility')
            acc[case].append(R)
        if T == 300:
            one,three = spectrum(TO,LO,T)
            z = num(T)/theta
            K1,K3 = kernel(z,one),kernel(z,three)
            L = kernel(z,three[9:12])
            rate = K1*rate_scale(T)
            print('300 K x=1: Gamma1 [1/ps]',rate.show(),'K3/K1',(K3/K1).show(),
                  'TO1 fraction',(L/K3).show())
            direct = rate_scale(T)*K3*num('.04')**2
            print('300 K x=1 eta=0.04: Gamma3 [1/ps]',direct.show())
            check(rate.inside('277.71','277.72') and direct.inside('8.50','8.53'),
                  'absolute rates')
            check((L/K3).inside('.882','.884'),'soft TO weight')
    check(discrepancy < num('.0032').l, 'linear integration width')
    print('All 37 linear intervals cover the table. Max relative endpoint error <=',
          decimal(discrepancy,7,True))
    print('Uniform C_T upper bound:',decimal(Ctop,7,True))
    check(Ctop < 3*S,'tail certificate constant')
    pos = sum(x for x in c if x.l>0)
    check(all(x.l>0 or x.h<0 for x in c),'fit signs')
    print('Positive OLS coefficient sum:',pos.show(8))
    eps = num('.005')
    q = num('.01')
    bound = pos*log(((1+eps)**2+3*q)/(1-eps)**2)
    print('All-order test eps=0.005 q=0.01: |delta gamma| <=',decimal(bound.h,7,True))
    check(bound.h < num('.08').l,'all-order threshold')
    print('eta  trace sign    R(300 K)    mu(300 K) [cm^2/(V s)]    delta gamma    gamma')
    limits = [('.885','.897','.104','.141'),('.971','.976','.040','.053'),
              ('1.063','1.075','-.049','-.025'),('.938','.948','.086','.114'),
              ('1.047','1.067','.090','.129')]
    for case,(r1,r2,glo,ghi) in zip(cases,limits):
        R = acc[case]
        shift = -sum(x*log(y) for x,y in zip(c,R))
        check(R[16].inside(r1,r2) and shift.inside(glo,ghi),'model enclosures')
        print(case[0],'%+d'%case[1],R[16].show(),(m12[16]*R[16]).show(),
              shift.show(), (g12+shift).show())
    return acc


def dispersive_bound():
    _,_,B,c,_,_ = baseline()
    print('Dispersive construction: variance support (0,6] THz')
    for b in [num('.08'),num('-.08')]:
        ratios = []
        for T,beta in zip(temps,B):
            hi_freq = sum(thermal(num(6),T))/sum(thermal(num(6),300))
            low_freq = num(T)/300
            t = I(min(low_freq.l,hi_freq.l),max(low_freq.h,hi_freq.h))
            h = (1+b*t)**2-1
            check((1+h).inside('.75','1.29'),'dressed floor')
            p,q = 1/(1+beta*h),1/(1+h)
            ratios.append(I(min(p.l,q.l),max(p.h,q.h)))
        shift = -sum(x*log(r) for x,r in zip(c,ratios))
        # Extra rate D with log-weighted mass <= 0.001 M_1.
        loss = log(1+3*num('.001')*num('1.29')/num('.75')**2)
        pad = (sum(x for x in c if x.l > 0)*loss).h
        shifted = shift+I(-pad,pad)
        check(shifted.l > num('.08').h if b.l>0 else shifted.h < num('-.08').l,
              'dispersive counterexample')
        print('b',b.show(2),'limit R300',ratios[16].show(),'limit delta',shift.show(),
              'delta allowing q<=0.001',shifted.show())


def moment_test(mutation=''):
    # Compare Wick reconstruction of <(X + a X^3)(Y + a Y^3)>
    # to an independent recursion for Gaussian joint moments.
    v,r,a = Fraction(7,3),Fraction(2,5),Fraction(-1,5)
    def raw(i,j):
        if i == 0:
            return 1 if j == 0 else (j-1)*v*raw(0,j-2) if j>=2 else 0
        return ((i-1)*v*raw(i-2,j) if i>=2 else 0)+(j*r*raw(i-1,j-1) if j else 0)
    n = 0 if mutation == 'omit contraction' else 3
    m = 1 if mutation == 'omit permutations' else 6
    value = r*(1+n*a*v)**2+m*a*a*r**3
    check(value == raw(1,1)+2*a*raw(1,3)+a*a*raw(3,3),'Wick reconstruction')


def controls(TO,LO):
    moment_test()
    for mutation,test,expected in [
            ('iodine sign',modes,'Born neutrality'),
            ('unscreened splitting',modes,'LO3 calibration'),
            ('slope sign',baseline,'slope orientation'),
            ('omit contraction',moment_test,'Wick reconstruction'),
            ('omit permutations',moment_test,'Wick reconstruction'),
            ('drop TO',lambda m:spectrum(TO,LO,300,m),'three-line weight sum'),
            ('negative sideband',lambda m:spectrum(TO,LO,300,m),'detailed balance'),
            ('mixed multiplicity',lambda m:spectrum(TO,LO,300,m),'three-line weight sum')]:
        try:
            test(mutation)
        except ArithmeticError as exc:
            check(str(exc)==expected,'wrong control failure: '+str(exc))
            print('REJECT',mutation,'by',expected)
        else:
            raise ArithmeticError('mutation survived: '+mutation)


def main():
    print('PC-011348 | conditional dipole SERTA | interval certificate')
    TO,LO = modes('')
    for label,group in [('TO',TO),('LO',LO)]:
        for f,p in group:
            print(label,'THz',f.show(10),'polarity^2 [1/u]',p.show(11))
    run_model(TO,LO)
    dispersive_bound()
    finite_range(TO,LO)
    controls(TO,LO)
    print('PASS | 37 temperatures | 5 local cases | 2 dispersive bounds | 8 rejected controls')


if __name__ == '__main__':
    main()
