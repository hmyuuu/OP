#!/usr/bin/env python3
"""PC-646. Exact checks of the sufficient condition and small-system controls."""
import sys
if sys.flags.optimize or not __debug__:
    raise SystemExit("REFUSED: optimization (-O or -OO) is not supported")
import os
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[key] = "1"

from fractions import Fraction as Q
from itertools import product
from math import prod

R0 = Q(3011,1250)
TARGET = Q(2414222,10**6)
MARK = Q(167,200)
CELLS = 128


class Failure(Exception):
    pass


def need(ok, msg):
    if not ok:
        raise Failure(msg)


def reject(label, check, why):
    try:
        check()
    except Failure as err:
        need(str(err) == why, "unexpected failure: " + str(err))
        print("NEGATIVE CONTROL rejected", label, "-", err)
        return
    raise Failure("negative control passed: " + label)


def down(x, d=10):
    need(x >= 0, "negative display input")
    a = str(x*10**d//1).zfill(d+1)
    return a[:-d]+"."+a[-d:]


def partitions(n):
    """All partitions of n labelled neighbours, represented by tuples of blocks."""
    if n == 0:
        yield ()
        return
    for pi in partitions(n-1):
        yield pi+((n-1,),)
        for j, b in enumerate(pi):
            yield pi[:j]+(b+(n-1,),)+pi[j+1:]


def classes(k, z):
    # Index 0 is the upward neighbour when z=1. Compress by block sizes.
    return sorted({tuple(sorted((len(block),int(z and 0 in block)) for block in pi))
                   for pi in partitions(k)})


TYPES = [(k,z) for z in (0,1) for k in range(z,z+4)]
GROUPS = {(k,z):classes(k,z) for k,z in TYPES}


def bounds(lo, hi, mark):
    """Upper endpoint ratios. Positive powers use hi above and lo below."""
    b = lo - 1/lo
    v = 1 + (1-mark)*(lo**2-1)
    out = {}
    for (k,z), group in GROUPS.items():
        dmax = cmax = Q(0)
        # D has two signs and at most 4-k exterior D neighbours.
        d = hi**4 + (hi if k>=2 else lo)**(2*k-4)
        for pi in group:
            c = (2/lo)*prod((1+hi**(2*m))/2 for m,h in pi)
            o = b*prod((1+lo**(2*h)*v**(m-h))/2 for m,h in pi)
            dmax = max(dmax,d/o)
            cmax = max(cmax,c/o)
        out[k,z] = (dmax,1+cmax)
    # Forced-open side
    out['forced'] = (Q(0),Q(1))
    return out


def cell(lo, hi, mark, target):
    out = bounds(lo, hi, mark)
    # Check all ordered pairs directly, without relying on a symmetry reduction.
    M = max(hi*(d*e+a*c) + a*e + d*c
            for d,a in out.values() for e,c in out.values())
    delta = (lo-1/lo)/M
    need(0 < delta < 1, "bad probability bound")
    R_con = lo/(1-mark*delta)
    R_sep = (lo+(lo-1+mark)*delta/2)/(1-mark*delta/2)
    need(R_con >= target, "connected comparison")
    need(R_sep >= target, "separated comparison")
    return M,delta,R_con,R_sep


def certificate():
    need([len(list(partitions(k))) for k in range(5)] == [1,1,2,5,15],
         "partition enumeration")
    need(len(TYPES) == 8 and 0 < MARK < 1, "types and marking")
    grid = [R0+(TARGET-R0)*i/CELLS for i in range(CELLS+1)]
    need(grid[0] == R0 and grid[-1] == TARGET and
         all(x<y for x,y in zip(grid,grid[1:])), "interval coverage")
    rows = [cell(l,h,MARK,TARGET) for l,h in zip(grid,grid[1:])]
    print("range",R0,"to",TARGET,"mark",MARK)
    print("side types including forced",len(TYPES)+1,
          "partition shapes",sum(map(len,GROUPS.values())))
    print("closed cells",len(rows),"ordered side pairs per cell",81)
    for i,name in [(1,"delta"),(2,"connected R"),(3,"separated R")]:
        x,j = min((row[i],j) for j,row in enumerate(rows))
        print("min",name,">=",down(x,12),"cell",j)
    print("first cell M <=",Q(-(-rows[0][0]*10**6//1),10**6))
    reject("erase thinning",lambda:cell(grid[0],grid[1],Q(1),TARGET),
           "connected comparison")
    reject("lower the proposed start",lambda:cell(Q(12,5),Q(12,5),MARK,TARGET),
           "connected comparison")


def log_interval(x, n=18):
    # log x = 2 atanh((x-1)/(x+1)), bound the remaining geometric series.
    t = (x-1)/(x+1)
    need(0 < t < 1, "log domain")
    s = sum(2*t**(2*k+1)/(2*k+1) for k in range(n))
    return s, s+2*t**(2*n+1)/((2*n+1)*(1-t*t))


def threshold(r):
    need(r>1 and (r-1)**2>2, "not supercritical in two dimensions")


def scalar_checks():
    threshold(TARGET)
    need(1<R0 and (R0-1)**2<2, "no improvement")
    lo,hi = log_interval(R0)
    _,U = log_interval(TARGET)
    bridge = Q(241,100)
    need((bridge-1)**2<2 and log_interval(bridge)[0]/2>Q(4395643491,10**10),
         "decimal threshold comparison")
    need(Q(4395643490,10**10)<lo/2<hi/2<Q(4395643491,10**10),"beta0 interval")
    need(lo/U > Q(99,100), "field ratio")
    m8 = 1 - (2/(TARGET-1/TARGET))**4
    need(Q(99,100)**8 * m8 > Q(1,4)**8, "magnetization bound")
    print("0.4395643490 < beta0 < 0.4395643491")
    print("R0 < 1+sqrt(2) < target, beta0/K(target) > 99/100")
    print("planar m^8 >=",down(m8,13),"(99/100)^8 m^8 > (1/4)^8")
    reject("subcritical target",lambda:threshold(Q(24142,10000)),
           "not supercritical in two dimensions")



def star_test():
    # Explicitly average over fair cluster colours on one side, including the
    # possibility that the site on the central plane belongs to a neighbour block.
    r = R0
    L = bounds(r,r,MARK)
    u = r*r-1
    b = u/r
    count = 0
    for k,z in TYPES:
        dbar,abar = L[k,z]
        for pi in partitions(k+1):   # label k is the central site
            block = [next(i for i,s in enumerate(pi) if j in s) for j in range(k+1)]
            for statuses in product((0,1,2),repeat=k-z):
                # 0 free, 1 attenuated, 2 forced. Upward is always free.
                rules = (0,)*z + statuses
                c = o = Q(0)
                forced = 2 in rules
                for signs in product((-1,1),repeat=len(pi)):
                    n = [signs[i] for i in block]
                    if not forced:
                        for sign in (-1,1):
                            c += r**(2*sum(t==sign for t in n[:-1]))/r
                    v = b
                    for t,kind in zip(n[:-1],rules):
                        equal = int(t==n[-1])
                        v *= (1+u*equal, 1+u*(1-MARK)*equal, u*MARK*equal)[kind]
                    o += v
                if forced:
                    need(c==0 and o>0,"forced spoke")
                else:
                    need(c <= (abar-1)*o,"closed spoke ratio")
                    for m in range(5-k):
                        # m plus signs out of the 4-k disagreement neighbours
                        d = r**k*(r**(2*m-(4-k))+r**(4-k-2*m))
                        need(d*2**len(pi) <= dbar*o,"disagreement ratio")
                count += 1
    print("star colour averages at R0 incl. forced cases",count)


SQUARE = ((0,1),(2,3),(0,2),(1,3))
GHOST = tuple((i,4) for i in range(4))


def spin_box(t, m, l):
    # Direct original count on 2 x 2 x 3. In each layer every vertex has
    # two lateral exterior neighbours, and top/bottom also have one cap.
    a = sum(s[i]==s[j] for s in (t,m,l) for i,j in SQUARE)
    a += sum(m[i]==t[i] for i in range(4))+sum(m[i]==l[i] for i in range(4))
    return a+3*t.count(1)+2*m.count(1)+3*l.count(-1)


def reflected_box(t, m, l):
    agree = [a==b for a,b in zip(t,l)]
    a = 2*m.count(1)+sum(m[i]==m[j] for i,j in SQUARE)
    for i,j in SQUARE:
        a += 2*(t[i]==t[j]) if agree[i]==agree[j] else 1
    for i in range(4):
        a += 2*(t[i]==m[i]) if agree[i] else 1
        a += 3*(1 if agree[i] else 2*(t[i]==1))
    return a


def connected(mask, pair):
    comp = {pair[0]}
    for _ in range(4):
        for i,(x,y) in enumerate(SQUARE+GHOST):
            if (mask>>i)&1 and (x in comp or y in comp):
                comp.update((x,y))
    return pair[1] in comp


def check_odds(table, r, target):
    worst = None
    for idx,edge in enumerate(SQUARE+GHOST):
        bit = 1<<idx
        ref = target if idx<4 else r**2  # two parallel ghost bonds
        for rest in range(256):
            if rest&bit:
                continue
            q = 1 if connected(rest,edge) else 2
            need(table[rest]>0,"finite energy")
            effective = 1+Q(q*table[rest|bit],table[rest])
            need(effective >= ref,"small-box conditional odds")
            if idx<4 and (worst is None or effective<worst):
                worst = effective
    return worst


def box_test():
    # Given the original spins, unobserved lateral bonds can be integrated.
    # Joint law of the displayed bonds is computed by conditioning on spokes.
    r = R0
    a,b = r.numerator,r.denominator
    p,q = 1-1/r,1-1/r**2
    # Uniform denominators for the four spoke coins, projected bonds and ghost.
    den_s = a*a
    den_j = a**3*MARK.denominator
    def scale(x,den):
        need((x*den).denominator==1,"coin scale")
        return int(x*den)
    qi = scale(q,den_s)
    pi = scale(p,den_j)
    alt = scale(p+(1-p)*q*MARK,den_j)
    rows = list(product((-1,1),repeat=4))
    table = [0]*256
    total = mag = 0
    coin_scale = den_s**8*den_j**4
    for m in rows:
        by_mask = [0]*16
        for t,l in product(rows,repeat=2):
            n = spin_box(t,m,l)
            need(n==reflected_box(t,m,l),"folding identity")
            w = a**n*b**(52-n)
            total += w
            mag += w*m[0]
            for mask in range(16):
                prob = 1
                for i in range(4):
                    on = qi if m[i]==t[i]==l[i] else 0
                    prob *= on if (mask>>i)&1 else den_s-on
                by_mask[mask] += w*prob
        for mask,wt in enumerate(by_mask):
            if wt==0:
                continue
            vals = [wt]
            for i,j in SQUARE:
                both = (mask>>i)&(mask>>j)&1
                rate = (alt if both else pi) if m[i]==m[j] else 0
                vals = [v*(den_j-rate) for v in vals]+[v*rate for v in vals]
            for s in m:
                rate = qi if s==1 else 0
                vals = [v*(den_s-rate) for v in vals]+[v*rate for v in vals]
            table = [v+w for v,w in zip(table,vals)]
    need(sum(table)==total*coin_scale,"joint law normalization")
    lower = sum(w for mask,w in enumerate(table) if connected(mask,(0,4)))
    need(mag*coin_scale>=lower,"projected connectivity")
    least = check_odds(table,r,TARGET)
    print("2x2x3: 4096 spin weights, 256 observed configurations, 1024 odds checks")
    print("small-box min effective interior R >=",down(least,12))
    print("small-box m >=",down(Q(mag,total),12),
          "projected connection >=",down(Q(lower,sum(table)),12))
    reject("excess target on exact box",lambda:check_odds(table,r,Q(3)),
           "small-box conditional odds")


def main():
    print("PC-646 | exact local checks for a sufficient condition for broken translations")
    certificate()
    scalar_checks()
    star_test()
    box_test()
    print("PASS | local certificate and diagnostics. No verdict on the full conjecture.")


if __name__=="__main__":
    main()

