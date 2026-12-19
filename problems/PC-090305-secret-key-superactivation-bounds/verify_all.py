#!/usr/bin/env python3
"""Exact checks for the finite calculations in the PC-90305 partial result."""
import os
import sys
for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"
if sys.flags.optimize:
    raise SystemExit("Run without -O or -OO")

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import isqrt, prod

TRITS = range(3)
PAIRS = tuple(product(TRITS, repeat=2))
OMEGA = tuple(product(TRITS, repeat=4))  # i,j,k,l
ZERO = F(0)
ONE = F(1)


def check(cond, msg):
    if not cond:
        raise ValueError(msg)


def negative(label, fn):
    try:
        fn()
    except ValueError as exc:
        print("EXPECTED REJECTION", label, "-", exc)
    else:
        raise RuntimeError("Negative control passed: " + label)


def root_bounds(q, digits=28):
    """Closed outward-rounded decimal interval, using only integer squares."""
    q = F(q)
    check(q >= 0, "negative radicand")
    s = 10**digits
    k = isqrt(q.numerator * s*s // q.denominator)
    lo = F(k, s)
    hi = lo if lo*lo == q else F(k+1, s)
    check(lo*lo <= q <= hi*hi, "square root enclosure")
    return lo, hi


def exact_root(q):
    a, b = isqrt(q.numerator), isqrt(q.denominator)
    check(F(a*a, b*b) == q, "not a rational square")
    return F(a, b)


def det(t):
    if not t:
        return ONE
    return sum((-1)**i * t[0][i] * det([r[:i]+r[i+1:] for r in t[1:]])
               for i in range(len(t)))


def psd3(t):
    check(all(t[i][j] == t[j][i] for i,j in PAIRS), "not symmetric")
    for k in (1, 2, 3):
        for rows in combinations(TRITS, k):
            check(det([[t[i][j] for j in rows] for i in rows]) >= 0,
                  "negative principal minor")


def matrix_example():
    l = [[5 + (i == j) for j in TRITS] for i in TRITS]
    d = [[F(8,15) - F(3,5)*(i == j) for j in TRITS] for i in TRITS]
    check(all(sum(row) == 1 for row in d) and det(d) and det(l), "basis")
    check(all(d[i][i] < 0 for i in TRITS), "signed decoder expected")
    p = [[0]*3 for _ in TRITS]
    m = {}
    for i,k in PAIRS:
        n = [l[i][j]*l[k][j] for j in TRITS]
        p[i][k] = sum(n)
        m[i,k] = [F(8*sum(n) - 15*u,9) for u in n]
        a = m[i,k]
        check(min(a)>0 and sum(a)==sum(n), "joint slices")
        check([sum(a[e]*d[e][j] for e in TRITS) for j in TRITS] == n,
              "signed recombination")
        psd3([[(n[j] if j==h else 0) - sum(a[e]*d[e][j]*d[e][h] for e in TRITS)
               for h in TRITS] for j in TRITS])
    u = [[sum(m[i,k][e] for k in TRITS) for e in TRITS] for i in TRITS]
    v = [[sum(m[i,k][e] for i in TRITS) for e in TRITS] for k in TRITS]
    check(sum(map(sum,p))==768 and det(u)*det(v)*det(p)!=0, "regularity")
    print("PASS rank 3: normalization 768, both surjections, signed separator, 9 PSD tests")


def honest(q, swapped=False):
    a,b,c,d = (1-q)/72, (1+7*q)/144, (1-q)/48, (1-q)/96
    if swapped:
        c,d = d,c
    table = {}
    for i,j,k,l in OMEGA:
        w = (a if i==k else b) if j==l else (c if i==k else d)
        table[i,j,k,l] = w
        if not swapped:
            from_state = (q * F(i!=k,6) * F(j==l,3)
                          + (1-q)*F(1+(i==k),12)*(1-F(j==l,3))/8)
            check(w==from_state, "state/table inconsistency")
    check(sum(table.values())==1, "honest mass = "+str(sum(table.values())))
    return table


def symmetric_source(q):
    """Implement the table for parameters where alpha/gamma is rational."""
    p = honest(q)
    g2 = (1-q)/(2*(1+7*q))
    t = exact_root(16*q/(1-q))
    G,L,B,H = [g2*x*x/6 for x in (t+2,t-1,t-2,t+1)]
    joint = {}
    for x, w in p.items():
        i,j,k,l = x
        row = {}
        if j != l:
            # Merge the two equiprobable orientation labels when i != k.
            row[min(i,k), max(i,k), j,l] = w
        elif i==k:
            for a in TRITS:
                row[i,i,a,a] = w * F(4 if a==j else 1,6)
        else:
            for a in TRITS:
                row[i,k,a,a] = w * (G if a==j else L)
                row[k,i,a,a] = w * (B if a==j else H)
        check(sum(row.values()) == w and min(row.values()) >= 0, "Eve row")
        joint[x] = {e:y for e,y in row.items() if y}
    return joint


def check_degradation_Q():
    q = F(16,241)  # alpha/gamma = 16/15, in the nontrivial mixing range
    joint = symmetric_source(q)
    a,b,c,d = (1-q)/72, (1+7*q)/144, (1-q)/48, (1-q)/96
    u,v = (4+12*q)/(6*(1+7*q)), (1+15*q)/(6*(1+7*q))
    lam = 3*u-1
    check(0 < lam < 1 and b < a, "mixture parameters")
    # Use algebraic numbers r + s sqrt(u*v) for the completed slices.
    # Each occurrence is either a rational or a single multiple of sqrt(u*v).
    rad = u*v

    def mul(x,y):
        return (x[0]*y[0]+rad*x[1]*y[1], x[0]*y[1]+x[1]*y[0])

    def nonnegative(x):
        r,s = x
        if s < 0:
            return r>=0 and r*r >= s*s*rad
        return r>=0 or s*s*rad >= r*r

    def kernel(e):
        i,k,j,l = e
        res = {}
        if j==l:
            if i!=k:
                res["common",j] = (ONE,ZERO)
            else:
                for h in TRITS:
                    res["common",h] = (b/a*(lam*(h==j)+(1-lam)/3),ZERO)
                res["local",i,j] = (1-b/a,ZERO)
        else:
            mass = c if i==k else d
            for h in TRITS:
                res["common",h] = (ZERO,b/mass) if h in (j,l) else (b*v/mass,ZERO)
                if i==k:
                    res["local",i,h] = ((a-b)*F(2 if h in (j,l) else 1,6)/mass,ZERO)
            res["rect",j,l] = ((d-b*v)/mass,-2*b/mass)
            if i==k:
                res["point",i,j,l] = ((c-d-(a-b)*F(5,6))/mass,ZERO)
        check(all(nonnegative(x) for x in res.values()), "degradation sign")
        check(tuple(map(sum,zip(*res.values()))) == (1,0), "degradation row")
        return res

    kernels = {e:kernel(e) for row in joint.values() for e in row}
    out = defaultdict(lambda: defaultdict(lambda:(ZERO,ZERO)))
    for cell,row in joint.items():
        i,j,k,l = cell
        for e,mass in row.items():
            for label,(r,s) in kernels[e].items():
                old = out[label][i,j,k,l]
                out[label][i,j,k,l] = old[0]+mass*r, old[1]+mass*s
    for tbl in out.values():
        pivot = next(x for x,w in tbl.items() if w != (0,0))
        i,j,k,l = pivot
        for a0,b0,c0,d0 in OMEGA:
            check(mul(tbl[pivot],tbl[a0,b0,c0,d0]) ==
                  mul(tbl[i,j,c0,d0],tbl[a0,b0,k,l]), "product slice")
    print("PASS symmetric degradation at q=16/241:",len(kernels),"Eve rows,",len(out),"product slices")


def diagonal_data():
    joint = symmetric_source(F(1,5))
    rows = {}
    for j,l in PAIRS:
        row = defaultdict(F)
        for i,k in PAIRS:
            for e,w in joint[i,j,k,l].items():
                row[e] += w
        check(sum(row.values()) == (F(2,15) if j==l else F(1,10)), "filter masses")
        rows[j,l] = row
    d0,d1 = rows[0,0],rows[1,1]
    check(d0.keys()==d1.keys(), "diagonal supports")
    # Sum exact rational terms and rational multiples of sqrt(10).
    rat = irr = ZERO
    ratios = defaultdict(F)
    for e,x in d0.items():
        y = d1[e]
        if e[0] == e[1]:
            rat += exact_root(x*y)
        else:
            r = root_bounds(x*y,18)
            if r[0] == r[1] or x==y:
                rat += exact_root(x*y)
            else:
                irr += exact_root(x*y/10)
        ratios[x/y] += x/F(2,15)
    check((rat,irr) == (F(5,90),F(2,90)), "affinity decomposition")
    check(10*irr**2 > (F(1,10)-rat)**2, "strict filter test failed")
    check(rat+irr*root_bounds(10)[0] > F(1,10), "square-root bound")
    print("PASS q=1/5 alone: affinity (5+2*sqrt(10))/90 > 1/10")
    return ratios


def log2_units(q, scale=10**10):
    """Integer lower and upper bounds for scale*log2(q), q>=1."""
    check(q>=1, "log argument")
    k = q.numerator.bit_length()-q.denominator.bit_length()
    if (1<<k) > q:
        k -= 1
    y = q/(1<<k)
    check(1<=y<2, "log normalization")

    def ln(x):
        z = (x-1)/(x+1)
        a = z
        s = ZERO
        for j in range(12):
            s += 2*a/(2*j+1)
            a *= z*z
        return s, s+2*a/(25*(1-z*z))

    l,h = ln(y)
    l2,h2 = ln(F(2))
    return k*scale + (l*scale)//h2, k*scale - ((-h*scale)//l2)


def rate_Q(ratios):
    powers = {(1,0):4,(-1,0):1,(0,1):8,(0,-1):5,(0,0):6}
    check(ratios=={F(4)**i*F(8,5)**j:F(w,24) for (i,j),w in powers.items()},
          "raw likelihood law")
    data = {(0,0):1}
    for n in range(16):
        nxt = defaultdict(int)
        for (i,j),w in data.items():
            for (a,b),m in powers.items():
                nxt[i+a,j+b] += w*m
        data = dict(nxt)
    check(sum(data.values())==24**16, "likelihood convolution")
    total = 0
    scale = 10**10
    for (i,j),w in data.items():
        rev = data[-i,-j]
        check(F(w,rev) == F(4)**i*F(8,5)**j, "grouped likelihood ratio")
        total += w*log2_units(1+F(rev,w),scale)[0]
    entropy_lo = F(total,scale*24**16)
    def D(n):
        return 4**n+3**n
    err = F(3**16,D(16))
    cost_hi = sum(w*log2_units(1/w,scale)[1] for w in (err,1-err))/scale
    yield_rate = F(7,10)*prod(F(D(2*n),2*D(n)**2) for n in (1,2,4,8))
    check(entropy_lo > F(30423,100000) and cost_hi < F(8029,100000), "entropies")
    rate = yield_rate*((1-err)*entropy_lo-cost_hi)
    check(rate>F(14,10000), "operational rate")
    print("PASS q=1/5 four rounds:",len(data),"likelihood groups, H*>0.30423, h2(error)<0.08029")
    print("PASS rate >", str((rate*10**10)//1)+"/10000000000 bits per original sample")


def bounds_Q():
    # Test the exact polynomials obtained after squaring the two comparisons.
    for i in range(101):
        q = F(i,100)
        a,b,c,d = (1-q)/72, (1+7*q)/144, (1-q)/48, (1-q)/96
        u,v = (4+12*q)/(6*(1+7*q)), (1+15*q)/(6*(1+7*q))
        rad = (1+3*q)*(1+15*q)
        check(u+2*v==1 and (6*(1+7*q))**2*u*v==4*rad, "orientation mixture")
        check(36*(3*a*F(5,6)+6*b*v-3*c-6*d)==-3+7*q and
              (36*12*b)**2*u*v==rad, "positive-filter polynomial")
        check(216*(d-b*v)==2-6*q and (216*2*b)**2*u*v==rad, "separator polynomial")
        check((2-6*q)**2-rad==3*(1-14*q-3*q*q), "lower root polynomial")
        check((3-7*q)**2-rad==4*(2-15*q+q*q), "upper root polynomial")
    lo,hi= root_bounds(13)
    l1,u1=(2*lo-7)/3,(2*hi-7)/3
    lo,hi= root_bounds(217)
    l2,u2=(15-hi)/2,(15-lo)/2
    check(F(1,17)<l1<u1<l2<u2<F(1,5),"Q threshold ordering")
    show_interval("q_minus",l1,u1,10)
    show_interval("q_plus",l2,u2,10)


def matching_check():
    """Verify the uniform estimates and the weights for the matching obstruction."""
    def A(t):
        return 4*t/(t*t+4)
    def B(t):
        return 2*t/(t*t+1)
    def U(t):
        return (t*t+4)/(3*(t*t+2))
    def V(t):
        return (1-U(t))/2
    upper = F(79,50)
    qlim = upper**2/(16+upper**2)
    check(2-15*qlim+qlim**2<0 and F(1,17)<F(7,100), "t endpoint")
    check(F(12,25)<=U(upper)<U(ONE)==F(5,9), "range of u")
    for u in (F(12,25), F(5,9)):
        check(u*(1-u)/2 >= F(7,20)**2, "minimum uv")
    check(F(708,1000)**2>F(1,2), "maximum uv")
    for l,h,m,n in ((ONE,F(3,2),259,258),(F(3,2),upper,302,301)):
        check(F(7,80)*(A(l)+B(h))**2>F(m,1000), "lower contrast")
        check(V(h)+F(708,1000)-3/(h*h+2)<F(n,1000), "upper affinity")
        check(m>n, "contrast gap")
    # Check the orientation formula against the raw table at rational t.
    for t in (F(11,10),F(4,3),F(3,2),F(31,20)):
        q = t*t/(16+t*t)
        joint = symmetric_source(q)
        b = (1+7*q)/144
        for x,y in ((1,0),(0,1),(1,1),(4,5),(13,1)):
            h = F(x-y,x+y)
            for j in TRITS:
                row1,row2 = joint[0,j,1,j],joint[1,j,0,j]
                for a in TRITS:
                    for i,k in ((0,1),(1,0)):
                        orient = 1 if i==0 else -1
                        w = x*row1[i,k,a,a]+y*row2[i,k,a,a]
                        target = U(t)*(1+orient*h*A(t))/2 if a==j else V(t)*(1-orient*h*B(t))/2
                        check(w==b*(x+y)*target, "matching channel")
    print("PASS arbitrary zero-key partner matching: both interval bounds and orientation formula")


def show_interval(name,lo,hi,digits):
    s=10**digits
    k=(lo*s)//1
    check(0<k<s and k<lo*s<=hi*s<k+1, "decimal enclosure "+name)
    print("PASS 0."+str(k).zfill(digits)+" < "+name+" < 0."+str(k+1).zfill(digits))


def werner_example():
    # One rational example strictly between the two Werner endpoints.
    z,t = F(8,7),F(43,10)
    x=(t+1/t)/2
    R=(1+2*z*x)/(2+z*z)
    C=R/(R-1)
    p=(2*R-1)/(2*R+1)
    check(p==F(23846,41261) and R*(2*R-1)>C*C,"nondegradation")
    rows = defaultdict(list)
    for order in permutations(TRITS):
        for sign in (1,-1):
            w = [z if a==2 else ONE for a in order]
            a = [t**sign if i==2 else ONE for i in order]
            for i,k in PAIRS:
                rows[i,k].append(w[i]*w[k]*a[i]/a[k]/(4*(2+z*z)))
    for i,k in PAIRS:
        check(sum(rows[i,k])==(1 if i==k else R),"Werner marginal")
        if i==k:
            continue
        check(sorted(zip(rows[i,k],rows[k,i]))==sorted(zip(rows[k,i],rows[i,k])),
              "sign symmetry")
        moment = sum((a+b)**3/(8*a*b*R) for a,b in zip(rows[i,k],rows[k,i]))
        check(moment==(1+2*z*x**3)/(1+2*z*x) and moment<C*C, "orientation test")
    for j in range(12):
        for i,k in PAIRS:
            check(rows[i,k][j]*rows[0,0][j]==rows[i,0][j]*rows[0,k][j],"rank one")
    print("PASS Werner p=23846/41261: 12 rank-one slices, less noisy, no degradation")


def spectral_identities():
    # Certify the polynomial identity after substituting exponentials.
    # Multiply the cubic Laurent polynomial by (s*t)^3. Degree <=6 per variable.
    for s,t in product(range(1,8),repeat=2):
        a,b,c = [(x+F(1,x))/2 for x in (s,t,s*t)]
        S = a+b+c
        check(a*a+b*b+c*c==1+2*a*b*c, "three hyperbolic cosines")
        check(4*(a**3+b**3+c**3-1)-(S-1)**3==6*(S+1)*(a-1)*(b-1)*(c-1),
              "three-point cubic")
    # Exact Rayleigh bounds for examples of arbitrary input triples.
    for s,t in product((F(1,5),F(3,4),F(1),F(2),F(7)), repeat=2):
        cs=[(a+1/a)/2 for a in (s,t,s*t)]
        for x in (F(1),F(3,2),F(2),F(7,3),F(4)):
            A,B=3*x*x-1,2*x**3
            l,h=root_bounds(A*A+8*B*B)
            lm=(A+h)/2
            a,b,c=[max(0,3*x*x*y-y**3) for y in cs]
            check(a+b+c<=2*B+A and max(a,b,c)<=B, "clipped cosines")
            psd3([[lm,-a,-b],[-a,lm,-c],[-b,-c,lm]])
    print("PASS three-point polynomial on full interpolation grid and 125 spectral checks")


def werner_thresholds():
    def p_of(R):
        return (2*R-1)/(2*R+1)
    def diff(R):
        return R*(2*R-1)-(R/(R-1))**2
    a,b=F(3,2),F(2)
    for _ in range(70):
        m=(a+b)/2
        if diff(m)<0:
            a=m
        else:
            b=m
    check(diff(a)<0<diff(b),"degradation bracket")
    show_interval("p_deg",p_of(a),p_of(b),10)

    def interval(x):
        # Enclose z, R(x), G(R(x)) and G-C^2 by positive interval operations.
        A,B=3*x*x-1,2*x**3
        l,h=root_bounds(A*A+8*B*B,42)
        zl,zh=4*B/(A+h),4*B/(A+l)
        rl,rh=(1+2*zl*x)/(2+zh**2),(1+2*zh*x)/(2+zl**2)
        gl,gh=(1+2*zl*x**3)/(1+2*zh*x),(1+2*zh*x**3)/(1+2*zl*x)
        check(1<rl<=rh and zl<=zh and gl<=gh,"extremizer enclosures")
        check(((1+2*zl*x)*(3*x*x)-(1+2*zh*x**3))/(2+zh*zh) <= (A+h)/4 and
              ((1+2*zh*x)*(3*x*x)-(1+2*zl*x**3))/(2+zl*zl) >= (A+l)/4,
              "supporting line saturation")
        return rl,rh,gl-(rl/(rl-1))**2,gh-(rh/(rh-1))**2

    a,b=F(2),F(3)
    for _ in range(70):
        x=(a+b)/2
        _,_,lo,hi=interval(x)
        if hi<0:
            a=x
        elif lo>0:
            b=x
        else:
            raise ValueError("inconclusive sign for bisection")
    al,ah,_,ga=interval(a)
    bl,bh,gb,_=interval(b)
    check(ga<0<gb and ah<bl, "less-noisy bracket")
    show_interval("p_ln",p_of(al),p_of(bh),10)
    check(p_of(F(2))==F(3,5), "Werner reversed singleton")


def main():
    matrix_example()
    negative("literal PA appendix weights", lambda:honest(F(1,5),swapped=True))
    negative("indefinite covariance",lambda:psd3([[1,2,0],[2,1,0],[0,0,0]]))
    check_degradation_Q()
    ratios = diagonal_data()
    rate_Q(ratios)
    bounds_Q()
    matching_check()
    spectral_identities()
    werner_example()
    werner_thresholds()
    print("All exact finite checks passed. General closure remains open here.")


if __name__ == "__main__":
    main()

