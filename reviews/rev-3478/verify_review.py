#!/usr/bin/env python3
"""Review of physics-commons #3478, commit d54afc7e56add29b44ffe93afe1c38f0cc139fec.
Python 3.10+ standard library, offline. Without input, propagate explicit numerical
hypotheses and check the analytic constants. With --pinned-dir REPO also derive
the hypotheses from the two JSON files. Never imports or runs submitted code.
"""
import argparse
from collections import defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
import json
from math import comb, factorial, isqrt
from pathlib import Path


class Failure(Exception):
    pass


def test(ok, reason):
    if not ok:
        raise Failure(reason)


def mutation(label, action, reason):
    try:
        action()
    except Failure as e:
        if str(e) != reason:
            raise
        print("REJECT", label, "->", e)
        return
    raise Failure("mutation passed: " + label)


def floor(x, s):
    return x.numerator * s // x.denominator


def ceil(x, s):
    return -floor(-x, s)


def fmt(x, digits=15):
    # For display only. No comparisons use printed numbers.
    with localcontext() as c:
        c.prec = digits
        return str(Decimal(x.numerator) / Decimal(x.denominator))


class I:
    """Closed rational intervals. Comparisons require strict endpoint separation."""
    def __init__(self, a, b=None):
        self.lo = Q(a)
        self.hi = self.lo if b is None else Q(b)
        test(self.lo <= self.hi, "interval order")

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, other):
        z = box(other)
        return I(self.lo + z.lo, self.hi + z.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-box(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        z = box(other)
        ab = (self.lo*z.lo, self.lo*z.hi, self.hi*z.lo, self.hi*z.hi)
        return I(min(ab), max(ab))

    __rmul__ = __mul__

    def __truediv__(self, other):
        z = box(other)
        test(z.lo*z.hi > 0, "division across zero")
        return self * I(1/z.hi, 1/z.lo)

    def __rtruediv__(self, other):
        return box(other)/self

    def __pow__(self, n):
        test(type(n) is int and n >= 0, "power")
        if not n:
            return I(1)
        a, b = self.lo**n, self.hi**n
        low = 0 if not n%2 and self.lo <= 0 <= self.hi else min(a,b)
        return I(low, max(a,b))

    def __abs__(self):
        return I(0 if self.lo <= 0 <= self.hi else min(abs(self.lo), abs(self.hi)),
                 max(abs(self.lo), abs(self.hi)))

    def __lt__(self, other):
        return self.hi < box(other).lo

    def __gt__(self, other):
        return self.lo > box(other).hi

    def grid(self, s=10**75):
        return I(Q(floor(self.lo,s),s), Q(ceil(self.hi,s),s))

    def show(self, n=15):
        return "[" + fmt(self.lo,n) + ", " + fmt(self.hi,n) + "]"


def box(a):
    return a if isinstance(a,I) else I(a)


def root(x, scale=10**80):
    a = box(x)
    test(a.lo >= 0, "negative radicand")
    return I(Q(isqrt(floor(a.lo,scale**2)),scale),
             Q(isqrt(floor(a.hi,scale**2))+1,scale))


def atan_inverse(k, scale):
    # Compute arctan(1/k) by its alternating series, with integer outward rounding.
    n, power, lo, hi = 0, k, 0, 0
    while True:
        den = power*(2*n+1)
        if den > scale:
            return I(Q(lo-1,scale), Q(hi+1,scale))
        a = (-1)**n * scale
        lo += a//den
        hi -= (-a)//den
        n += 1
        power *= k*k


@lru_cache(None)
def pi_at(scale):
    return (16*atan_inverse(5,scale*10**7)-4*atan_inverse(239,scale*10**7)).grid(scale)


PI = pi_at(10**90)
test(I("3.14159265358979323846264338327950288") < PI < Q(355,113), "Machin")


def exp_positive(x):
    # x >= 0, reduce to [0,1]. Geometric bound from the first omitted term.
    x = box(x)
    test(x.lo >= 0, "exponential range")
    n = max(0, x.hi.numerator.bit_length()-x.hi.denominator.bit_length()+1)
    y = (x/(1 << n)).grid(10**94)
    test(y.hi <= 1, "exponential reduction")
    z = t = I(1)
    for j in range(1,75):
        t = (t*y/j).grid(10**94)
        z += t
    z += I(0, (2*t*y/75).hi)
    for _ in range(n):
        z = (z**2).grid(10**94)
    return z


def shells(n, first, cap):
    # Check both the paper majorant and a larger Cauchy bound. With R=n/sqrt(t)
    # the two generating-function circles have maximum coefficient multiplier
    # n! / R^(2n), since sqrt(a!)/R^a has increasing successive ratios.
    t = 2*PI*first**2
    test(t > 2*n+1, "shell too early")
    decrease = PI*(2*first+1)-Q(2*n+3,first)
    test(decrease > 1, "shell ratio")   # e^(-1) < 1/2
    fac = factorial(n)
    test(fac > (n*n/t)**n, "Cauchy radius")
    base = 16*first*(2*first)**2*(1+n//2)
    paper = base*t**n/fac/exp_positive(t/2-n*n/t)
    independent = base*fac*(t/(n*n))**n/exp_positive(t/2-2*n-n*n/t)
    test(paper < independent < Q(cap), "tail allowance")
    print("shell", first, "degree", n, "2F upper ~", fmt(paper.hi,10),
          "Cauchy tail upper ~", fmt(independent.hi,10))
    return independent.hi


# Read-off boxes for running without external data. The optional run checks
# each of them using the exact integer directions, independent of the replay.
L = Q("1.02037267018399506700076430")
U = Q("1.02037267018399506700076435")
MU = I("1.02037267018399506700076432201449",
       "1.02037267018399506700076432201451")
VAR = I("3.04510e-26", "3.04512e-26")
DENS = tuple(map(Q, ("5.90546e-15","5.03500e-14","3.10930e-13")))
NORM = I(".472348664297", ".472348664299")
MARGIN = Q("6.55e-6")
EPS = Q("1e-8")


def bracket(mu, var, energy, density, lower=L, upper=U, verbose=True):
    test(0 < mu < Q("1.021") and 0 < var < Q("3.046e-26"), "trial spectrum")
    eta, tau, tau2 = density
    test(eta < Q("6e-15") and tau < Q("5.1e-14") and tau2 < Q("3.2e-13"), "defects")
    a = 1/root(1-eta)
    d = a-1
    D = (d*root(energy)+root(PI)*tau*a**3).grid()
    for beta, loss in ((Q("3.55"), Q("2.25")*D**2), (Q("3.9"), D**2+Q("1.1")*d**2)):
        low = mu-var/(beta-mu)
        high = mu+2*d*root(var)+loss
        width = high.hi-low.lo
        dist = D+root(width/Q(".52"))+root("1.021")*width/Q(".52")
        test(lower < low and high < upper, "claimed endpoints")
        test(width < Q("1e-24") and dist < Q("3.42e-13"), "transfer to optimizer")
        if verbose:
            print("beta", fmt(beta), "bound endpoints ~", fmt(low.lo,36), fmt(high.hi,36),
                  "form error <", fmt(dist.hi+Q("1e-23"),14))


def response(err):
    x = Q(".1")+Q(".053")*root(".4")+Q("2.7")*err
    y = Q(".32")+Q(".053")*Q(".4")+Q("5.4")*err*root(".4")
    test(x < Q(".14") and y < Q(".344"), "response transfer")
    print("response with",fmt(err),"~",fmt(x.hi),fmt(y.hi))


def dual_radius(eps):
    radius = Q(".00034")
    test(radius**2-2*Q("2.1e-11")*radius > 5*eps/Q(".47"), "dual radius")
    return radius


def distance(m,g,limit):
    value = (1+Q("1.021")/m+2*root(Q(".021")/m))/(Q(".15")*g)
    test(value < limit, "distance comparison")
    print("m",fmt(m),"distance multiplier ~",fmt(value.hi),"<",limit)


def scalar_checks():
    q = Q
    test(U-L == q("5e-26") and q("1.02037267018399506699") <
         q("1.0203726701839950670002") < L < U < q("1.0203726701839950670008")
         < q("1.02037267018399506704"), "nested records")
    test(1+2*root(PI) < 5 and 5-4*(1-q(".998")**2) > q("4.98"), "embedding")
    # Imported multiplier bootstrap. Evaluate at the largest allowed trial errors.
    t = q("2e-6")
    test(q("4.98")-q("2.221")>q("2.7") and
         q("2.7")*t*t-2*q("1e-6")*t>q("3e-12") and
         q("3e-12")+2*q("1e-6")*t+q("2.221")*t*t<q("16e-12"), "old window")
    test(t+t*t<q("3e-6") and q("4e-6")+root("1.03")*t*t<q("1e-5"), "old norm")
    for e, r2, eta, tau2, M, a, h, l2, k, c, d, target in [
        ("1e-5","1e-12","1.8e-7","2e-5","2.221",".00015","1e-5","3e-6",
         "4e-5","2e-5",".002",".51"),
        ("3.42e-13","3.046e-26","6e-15","3.2e-13","2.121","2.3e-12","1e-12",
         "3.42e-13","1.25e-12","1.7e-12","2e-11",".897")]:
        e,r2,eta,tau2,M,a,h,l2,k,c,d,target = map(q,(e,r2,eta,tau2,M,a,h,l2,k,c,d,target))
        test(M*eta+root((1+eta)*r2)+2*PI*tau2 < a and M+a < q("1.5")**2, "density identity")
        test(M*l2+root(r2) < h and 2*root(PI)*e < k, "differential estimate")
        test(e*(e+2*root(PI)*(h+root(2)*l2)) < k*c, "derivative intercept")
        X = k*(d+c)
        ratio = (a+3*root(X)+X)/d
        test(ratio < target, "multiplier bootstrap")
        print("bootstrap at",fmt(d),"ratio ~",fmt(ratio.hi))
    test(q(".002")+q("3e-12")<q(".004") and q("2e-11")+q("1e-24")<q("2.1e-11"),"transfer")
    slope = NORM+I("-2.1e-11","2.1e-11")
    test(q(".47234866427") < slope < q(".47234866433"), "slope")
    print("slope within",slope.show())
    test(q(".98")-q("2.221")/3>q(".239") and q(".98")-q("2.221")/q("4.9")>q(".52"),"old gaps")
    test(2*slope < q(".946") and q("2.85")+q("1.21")*(q(".946")+EPS)<5,"Pw")
    rad = dual_radius(EPS)
    test(slope-rad > q(".47") and q(".004")+rad < q(".005"),"norm floor")
    test(q(".975")*3-q("1.2")==q("1.725") and q(".975")*5-q("1.2")==q("3.675"),"min-max")
    test(q(".52")-5*rad > q(".518"), "even projection")
    p = rad/(q(".518")*root("4.9"))
    test(p+p**2*root("1.021")/q("4.9") < q(".00031") and
         5-4*(1-q(".996")**2)>q("4.9"), "orientation")
    test(q(".965")-q("2.238")/q("4.9")>q(".5") and 3*q(".965")>q("2.238"), "tilted gaps")
    test(EPS*slope+q("3e-12") < EPS and q(".025")+q(".027")+EPS < q(".053"), "form change")
    response(q(".00032"))
    test(q("1.7")**2/(2*q(".47"))<4 and q(".344")+2*q(".14")**2+4*EPS<q(".39")
         and q(".5")-q(".39")>Q(1,16),"small s")
    test(3*q(".8")-q("1.2")>q("1.020373")*q("1.06")+q(".36")/16+MARGIN and
         MARGIN>q("1.2")*EPS, "outer s")
    test(1+(1/exp_positive(PI/2)-EPS)**2 > q("1.0432") and
         2*q("1.6")*PI*(Q(1,12)-EPS)>q(".837"), "large s")
    y = q("1.0432")**2
    test(q(".9")*q("1.8")/16>q(".08")*q("1.021") and 2*q(".08")>q(".15")
         and q(".15")<q(".837") and y-q("1.021")**2>q(".15")*(y/q(".837")-1),"global")
    for m,g,lim in [(q(3),q(".234"),44),(q("4.9"),q(".52"),18)]:
        test(q(".975")-q("2.221")/m>g,"gap")
        distance(m,g,lim)
    test(q(".52")*q("4.9")/4 == q(".637") and 1+q(".02")+q("1.2")==q("2.22"),"energy")
    # With c=cos(pi f), 4|z1|^2=(1+c)^2 and 4|z2|^2=1-c^2.
    # Laurent coefficients in exp(i pi f). Integration over [-1,1] gives 2*constant.
    a,b = [Q(1,16),Q(1,4),Q(3,8),Q(1,4),Q(1,16)], [-Q(1,16),0,Q(1,8),0,-Q(1,16)]
    test(2*a[0]==Q(1,8) and 2*b[0]==-Q(1,8) and
         [2*(a[j]+b[j]) for j in (0,2,4)]==[0,1,0], "component cancellation")
    mutation("shifted central lower bound", lambda:bracket(MU,VAR,Q("1.03"),DENS,L+Q("2e-26"),U,False),"claimed endpoints")
    mutation("shifted central upper bound", lambda:bracket(MU,VAR,Q("1.03"),DENS,L,U-Q("2e-26"),False),"claimed endpoints")
    mutation("cutoff 10",lambda:shells(412,10,"1"),"shell too early")
    mutation("budget 2e-8 with unchanged radius",lambda:dual_radius(q("2e-8")),"dual radius")
    mutation("response error .004",lambda:response(q(".004")),"response transfer")
    mutation("replace 44 by 42 in comparison",lambda:distance(q(3),q(".234"),42),"distance comparison")
    mutation("replace 18 by 17 in comparison",lambda:distance(q("4.9"),q(".52"),17),"distance comparison")


# Independent matrix elements in radial/azimuthal coordinates. For even d>=0,
# Re <m+d|D|m> = exp(-pi X) Re(j+ik)^d (2pi)^(d/2)
#                  * sqrt(m!/(m+d)!) L_m^d(2pi X), X=j^2+k^2.
# Reverse entries have identical real part. Combine all coefficients first,
# then evaluate by integer Horner. No recurrences in the displacement matrix.
FAC = [factorial(n) for n in range(414)]
GAUSS_DEN = 1 << 5600
GAUSS = [(GAUSS_DEN, GAUSS_DEN)]
DECAY = (1/exp_positive(PI)).grid(10**85)


def gauss(n):
    while len(GAUSS) <= n:
        a,b = GAUSS[-1]
        GAUSS.append((a*DECAY.lo.numerator//DECAY.lo.denominator,
                      -((-b*DECAY.hi.numerator)//DECAY.hi.denominator)))
    return GAUSS[n]


def mul_bounds(a,b,c,d):
    return min(a*c,a*d,b*c,b*d), max(a*c,a*d,b*c,b*d)


@lru_cache(None)
def powers(bits):
    S = 1 << bits
    pi2 = 2*pi_at(S)
    lo,hi = floor(pi2.lo,S),ceil(pi2.hi,S)
    out = [(S,S)]
    for _ in range(412):
        a,b = out[-1]
        out.append((a*lo//S,-((-b*hi)//S)))
    return out


@lru_cache(maxsize=9000)
def facratio(m,d,bits):
    v = isqrt((FAC[m] << (2*bits))//FAC[m+d])
    return v, v+(d!=0)


class Pair:
    def __init__(self, x, y):
        # x,y are maps from actual (even) oscillator index to real coefficient.
        top = max(max(x),max(y))
        bits = 3360 if top>120 else 1200
        S = self.S = 1 << bits
        pp = powers(bits)
        self.memo = {}
        by_d = defaultdict(dict)
        for i,a in x.items():
            for j,b in y.items():
                m,d = min(i,j),abs(i-j)
                v = a*b
                by_d[d][m] = by_d[d].get(m,0)+v
        self.polys = {}
        for d, row in by_d.items():
            test(d%2==0, "even modes")
            size = max(row)+1
            low,high = [0]*size,[0]*size
            for m,c in row.items():
                a,b = facratio(m,d,bits)
                if type(c) is int:
                    a,b = (c*a,c*b) if c>=0 else (c*b,c*a)
                else:
                    v = box(c)*I(a,b)
                    a,b = floor(v.lo,1),ceil(v.hi,1)
                # p! [t^p] L_m^d(t) = (-1)^p binom(m+d,m-p)
                h = comb(m+d,m)
                for p in range(m+1):
                    low[p] += a*h
                    high[p] += b*h
                    h = h*(m-p)//(p+d+1)
            terms = []
            for p in range(size-1,-1,-1):
                a,b = low[p],high[p]
                if p%2:
                    a,b = -b,-a
                l,u = mul_bounds(a,b,*pp[p+d//2])
                den = S*FAC[p]
                terms.append((l//den,-((-u)//den)))
            self.polys[d] = terms

    def __call__(self, j,k):
        j,k = abs(j),abs(k)
        if (j,k) in self.memo:
            return self.memo[j,k]
        X = j*j+k*k
        re,im = 1,0
        lo=hi=0
        for d in range(max(self.polys)+1):
            if re and d in self.polys:
                a=b=0
                for l,u in self.polys[d]:
                    a,b = X*a+l, X*b+u
                lo += re*(a if re>0 else b)
                hi += re*(b if re>0 else a)
            re,im = j*re-k*im, j*im+k*re
        a,b = mul_bounds(lo,hi,*gauss(X))
        den = self.S*GAUSS_DEN
        out = I(Q(a,den),Q(b,den)).grid(10**71)
        self.memo[j,k] = out
        return out

    def apply(self,P):
        return sum((v*self(j,k) for (j,k),v in P.items()),I(0))


def orbits(rows):
    out = {}
    for i,j,b in rows:
        test(i >= j >= 0 and i>0 and (i,j) not in out,"orbit indices")
        for a,c in {(i,j),(j,i)}:
            support = {(a,c),(-a,c),(a,-c),(-a,-c)}
            for key in support:
                out[key] = Q(b)/len(support)
    return out


# Seven coarse orbit amplitudes and the infinitesimal tilt from the prior lemma.
V = orbits([(1,0,".4689576"),(1,1,".11042868"),(2,0,"-.0118604"),
            (2,1,"-.00232644"),(2,2,"-.00011003"),(3,0,".00020371"),(3,1,".00005348")])
V1 = {(0,1):Q(".425"),(0,-1):Q(".425"),(1,0):Q("-.425"),(-1,0):Q("-.425")}


def convolve(P,R):
    out = defaultdict(Q)
    for (i,j),a in P.items():
        for (k,l),b in R.items():
            out[i+k,j+l] += a*b
    return out


def n2(P):
    return sum(x*x for x in P.values())


def modes(c):
    return {2*i:x for i,x in enumerate(c) if x}


def dot(x,y):
    return sum((a*y.get(i,0) for i,a in x.items()),I(0))


def tilt(x,s):
    y = {i:(2*i+1)*v for i,v in x.items()}
    if s:
        for i,v in x.items():
            for j in [i-2,i+2]:
                if j>=0:
                    n = max(i,j)
                    y[j] = y.get(j,0)+s*v*root(n*(n-1),10**180)
    return y


def energy(x,s,P,xx=None,xh=None):
    h = tilt(x,s)
    xx = xx or Pair(x,x)
    xh = xh or Pair(x,h)
    n = n2(x)
    mu = ((dot(x,h)+xx.apply(P))/n).grid()
    sq = (dot(h,h)+2*xh.apply(P)+xx.apply(convolve(P,P)))/n
    return mu,(sq-mu**2).grid(),xx,xh


def defects(xx,n,first,tail):
    vals = [tail]*3
    for j in range(first):
        for k in range(first):
            if not j+k:
                continue
            w = (1 if not j else 2)*(1 if not k else 2)*abs(xx(j,k)).hi/n
            for a,b in enumerate((1,j+k,j*j+k*k)):
                vals[a] += w*b
    return tuple(Q(ceil(v,10**60),10**60) for v in vals)


def check_refined(trial,tail):
    x = modes(trial["c"])
    test(len(trial["c"])==207 and x[0]>0 and all(i%4==0 for i in x),"Fourier class")
    P = orbits([(i,j,Q(b,trial["den"])) for i,j,b in trial["V"]])
    P1 = sum(map(abs,P.values()))
    norm = root(n2(P))
    grad = 4*PI*sum((i*i+j*j)*a*a for (i,j),a in P.items())
    delta = root(sum((P.get(i,0)-V.get(i,0))**2 for i in P.keys()|V.keys()))
    test(len(trial["V"])==27 and P1<Q("1.1") and delta<Q(".01"),"P form bound")
    test(NORM.lo<norm<NORM.hi and grad<Q("2.85"),"P Sobolev data")
    osc = sum((2*i+1)*a*a for i,a in x.items())/Q(n2(x))
    test(osc<Q("1.03"),"trial H")
    print("P support",len(P),"l1",fmt(P1,20),"L2",norm.show(21),"gradient/pi",grad.show(18),
          "distance to V",delta.show(12),"H",fmt(osc,18),flush=True)
    mu,var,xx,xh = energy(x,0,P)
    print("Laguerre mean",mu.show(40),"variance",var.show(25),flush=True)
    test(MU.lo<mu<MU.hi and VAR.lo<var<VAR.hi,"central moments")
    test(abs(xx(0,0)-n2(x)) < Q("1e-65"),"identity displacement")
    sums = defects(xx,n2(x),23,tail)
    print("all three density sums bounded above by",*(fmt(a+Q("1e-31"),16) for a in sums))
    test(all(a<b for a,b in zip(sums,DENS)),"absolute density sums")
    bracket(mu,var,osc,sums)

    def damaged_potential():
        changed = dict(P)
        for a in (-2,2):
            for b in (-2,2):
                changed[a,b] += Q(1,400000)
        _,variance,_,_ = energy(x,0,changed,xx,xh)
        test(0<variance<Q("3.046e-26"),"full residual")

    def damaged_direction():
        y = dict(x)
        y[4] = -y[4]
        # Necessary single displacement moment from the density sum.
        test(abs(Pair(y,y)(1,0))/n2(y)<Q("6e-15"),"first harmonic")

    mutation("add 1e-5 on orbit (2,2)",damaged_potential,"full residual")
    mutation("negate h4",damaged_direction,"first harmonic")


def base_inputs(c,tail):
    x = modes(c)
    n = n2(x)
    test(all(i%4==0 for i in x) and x[0]/root(n) > Q(".998"), "old orientation")
    mu,var,xx,_ = energy(x,0,V)
    sums = defects(xx,n,13,tail)
    test(all(a<Q(b) for a,b in zip(sums,("1.8e-7","8.15e-7","2e-5"))),"old density")
    osc = dot(x,tilt(x,0))/n
    test(osc<Q("1.03") and Q("1.0203726701839")<mu<Q("1.0203726701840") and
         0<var<Q("1e-12"),"old trial")
    lo = mu-var/(Q("3.8")-mu)
    a = 1/root(1-sums[0])
    D = (a-1)*root(osc)+root(PI)*sums[1]*a**3
    loss = 2*(a-1)*root(var)+D**2+Q("1.2")*(a-1)**2
    test(lo>Q("1.0203726701835") and loss<Q("3e-12") and mu+loss<Q("1.0203726701865"),
         "old two-sided test")
    print("inherited mu",mu.show(20),"variance",var.show(13),"density ~",*(fmt(t) for t in sums))
    print("inherited bounds ~",fmt(lo.lo,21),fmt((mu+loss).hi,21))
    # Keep x unnormalized, scale v to the same norm factor. Evaluate every
    # cross term of p+Vv+V1x before dividing its norm squared by n.
    v = {i:a*root(n,10**180)/10000 for i,a in zip((2,6,10,14),(-2143,825,320,83))}
    hv = tilt(v,0)
    hx,tx = tilt(x,0),tilt(x,1)
    lx = {i:a-hx.get(i,0) for i,a in tx.items() if i%4==2}
    p = {i:lx.get(i,0)+hv.get(i,0)-mu*v.get(i,0) for i in lx.keys()|v.keys()}
    vv,vx = Pair(v,v),Pair(v,x)
    squared = (dot(p,p)+2*Pair(p,v).apply(V)+2*Pair(p,x).apply(V1)+
               vv.apply(convolve(V,V))+2*vx.apply(convolve(V,V1))+xx.apply(convolve(V1,V1)))/n
    quad = (dot(v,p)+dot(v,lx)+vv.apply(V)+2*vx.apply(V1))/n
    size = dot(v,hv)/n
    test(0<squared<Q(".01") and quad>Q("-.32") and size<Q(".4"),"four-mode response")
    print("response H, residual^2, quadratic ~",fmt(size.hi),fmt(squared.hi),fmt(quad.lo),flush=True)


def tilted_potential(s):
    return {a:v+s*V1.get(a,0) for a,v in V.items()}


def shape(rows):
    test(len(rows)==12 and rows[0][0]==8092 and rows[-1][0]==600000 and
         all(0<b-a<=160000 for (a,_),(b,_) in zip(rows,rows[1:])), "mesh coverage")


def margins(points,threshold,verbose=True):
    count = 0
    best = Q(1)
    for (s,u),(t,v) in zip(points,points[1:]):
        mid = (s+t)/2
        for a,b in [(s,u),(t,v)]:
            m = b-Q("1.020373")*(1-mid*a)/root(1-mid**2)-a*a/16
            test(m > threshold,"endpoint slack")
            best = min(best,m.lo)
            count += 1
            if verbose:
                print("span",fmt(s),fmt(t),"at",fmt(a),"slack ~",fmt(m.lo))
    test(count==22,"endpoint count")
    print("least slack ~",fmt(best,19))


def mesh(data,tail):
    test(data[0][0]==0 and all(len(c)==60 for _,c in data), "coarse data")
    test(n2(V)<Q(".49")**2 and all(sum(map(abs,tilted_potential(s).values()))<Q("1.2")
                                   for s in (0,Q(".6"))),"coarse norm")
    base_inputs(data[0][1],tail)
    rows = [r for r in data if r[0]>=8092]
    shape(rows)
    points = []
    for k,c in rows:
        s = Q(k,10**6)
        mu,var,_,_ = energy(modes(c),s,tilted_potential(s))
        gap = 5*root(1-s*s)-Q("1.2")-mu
        test(gap>0 and var>0, "mesh spectral separation")
        points.append((s,(mu-var/gap).grid()))
    margins(points,MARGIN)
    mutation("drop an interior node",lambda:shape(rows[:4]+rows[5:]),"mesh coverage")
    mutation("raise minimum slack to 6.56e-6",
             lambda:margins(points,Q("6.56e-6"),False),"endpoint slack")


def read_pinned(folder,name,digest):
    f = folder/name
    test(not f.is_symlink() and not f.parent.is_symlink() and f.is_file(), "expected regular input")
    data = f.read_bytes()
    test(sha256(data).hexdigest()==digest, "pinned file identity: "+name)
    print("SHA256",name,digest)
    return json.loads(data)


def main():
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--pinned-dir",type=Path,help="root containing submission/ and attainment/")
    folder = arg.parse_args().pinned_dir
    print("Independent review #3478. Arithmetic comparisons use outward bounds. Display values rounded.")
    print("Summary hypotheses only" if folder is None else "Full run from pinned JSON, no submitted modules")
    tail0 = shells(118,13,"1e-40")
    tail = shells(412,23,"1e-100")
    shells(412,24,"1e-100")
    bracket(MU,VAR,Q("1.03"),DENS)
    scalar_checks()
    if folder is None:
        print("PASS conditional propagation only. Supply --pinned-dir to recompute the finite data.")
    else:
        trial = read_pinned(folder,"submission/trial.json",
                            "cfa8635a0cb69b98239e67fc98b2e73ea48d89edea7f4415d692df77ab2b9476")
        data = read_pinned(folder,"attainment/witness.json",
                           "20dd5259b25786e4d54defd151a1d2180f9e6cc7d56bf7d278814ba7dc37f676")
        mesh(data,tail0)
        check_refined(trial,tail)
        print("PASS pinned finite estimates, scalar comparisons and 11 expected rejections")


if __name__=="__main__":
    main()
