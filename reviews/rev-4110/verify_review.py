#!/usr/bin/env python3
"""Independent checks for Physics Commons #4110. Python 3.10+, standard library.

Run with no arguments. --pinned-dir PATH additionally audits local artifacts
without executing the submission. --mutant NAME deliberately fails one test.
"""
import argparse
import json
import math
from collections import defaultdict
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path

getcontext().prec = 75
C = math.comb
sq = lambda v: sum(x*x for x in v)
dot = lambda x, y: sum(a*b for a, b in zip(x, y))
unit = lambda L, k: [int(i == k) for i in range(L)]
wall = lambda L: [1]*(L//2) + [-1]*(L//2)


def check(ok, why):
    if not ok:
        raise AssertionError(why)


def same(x, y, why):
    check(x == y, f"{why}: {x} != {y}")


def close(x, y, why):
    check(abs(x-y) < 3e-12, f"{why}: {x} != {y}")


def dec(x):
    return D(x.numerator)/x.denominator if isinstance(x, F) else D(x)


def floorval(x, places=12):
    if isinstance(x, (int, F)):
        return D((x*10**places)//1).scaleb(-places)
    return x.quantize(D(1).scaleb(-places), rounding="ROUND_FLOOR")


def bond(v, edge):
    i, j = edge
    w = list(v)
    w[i] = w[j] = F(v[i]+v[j], 2)
    return w


def layer(v, parity):
    # Integer numerators with an implicit additional denominator of two.
    w = [x*2 for x in v]
    for i in range(parity, len(v)-1, 2):
        w[i] = w[i+1] = v[i]+v[i+1]
    return w


def eigen(n, mask):
    return [1-2*((mask >> (n-1-j)) & 1) for j in range(n)]


# Integer numerator a + b sqrt(2), a,b Gaussian integers. For the <=4
# gates tested, even products of four amplitudes are well within 53 bits.
# One power of sqrt(2) is added to the denominator at every gate.
GATES = ((1,0,0,1), (0,1,1,0), (1,-1j,-1j,1), (1,1j,1j,1),
         (1,-1,1,1), (1,1,-1,1))


def axes(gates):
    out = []
    for a,b,c,d in gates:
        den = 2 if a*b else 1
        same(abs(a)+abs(c), den, "first column")
        same(abs(b)+abs(d), den, "second column")
        same(a.conjugate()*b+c.conjugate()*d, 0, "orthogonality")
        off = (a.conjugate()*b-c.conjugate()*d)/den
        out.append((off.real, -off.imag, (abs(a)-abs(c))/den))
    same([sum(v) for v in zip(*out)], [0]*3, "axis mean")
    for i,j in product(range(3), repeat=2):
        same(sum(u[i]*u[j] for u in out), 2*(i==j), "axis moment")
    return out


def gate_checks():
    targets = [(0,0,1),(0,0,-1),(0,1,0),(0,-1,0),(-1,0,0),(1,0,0)]
    same(axes(GATES), targets, "adjoint signs")
    # Left multiplying just gate 6 by Z leaves v* Z v unchanged.
    asym = GATES[:-1] + ((1,1,1,-1),)
    same(axes(asym), targets, "asymmetric ensemble")
    coh = sum(a*c.conjugate()/(2 if a*b else 1) for a,b,c,d in asym)/6
    same(coh, 1/6, "asymmetric coherence")
    # D6 itself acting on |+> in the 01,10 block preserves X on the
    # first four gates, while the last two give opposite Z.
    same(sum(F(int(((a+b)*(a+b).conjugate()-(c+d)*(c+d).conjugate()).real)) / (2 if a*b else 1)
             for a,b,c,d in GATES)/12, 0, "mean X-input Z")
    same(sum(((a+b)*(c+d).conjugate()).real/(2 if a*b else 1)
             for a,b,c,d in GATES)/12, 1/3, "coherent input off-diagonal")
    print("D6 axes and moments OK. Off-diagonal averages: asymmetric |01> = 1/6, D6 |+> = 1/3")


def evolve(psi, n, edge, g):
    i,j = (1 << (n-1-x) for x in edge)
    a,b,c,d = GATES[g]
    v = [(2*y,x) for x,y in psi]
    for base in range(1 << n):
        if base & (i|j):
            continue
        p,q = base+j, base+i
        x,y = (v if g < 2 else psi)[p], (v if g < 2 else psi)[q]
        v[p] = tuple(a*s+b*t for s,t in zip(x,y))
        v[q] = tuple(c*s+d*t for s,t in zip(x,y))
    return v


def statistics(psi, n, den, edge=None):
    # Return unnormalized diagonal coefficients and Bloch length squared.
    prob = []
    for a,b in psi:
        z = a*a.conjugate()+2*b*b.conjugate()
        prob.append((int(z.real), int(2*(a*b.conjugate()).real)))
    same(tuple(map(sum, zip(*prob))), (den,0), "normalization")
    if edge is None:
        return prob, None
    i,j = (1 << (n-1-x) for x in edge)
    z = [0,0]
    off = [0,0]
    for s in range(1 << n):
        if s & (i|j):
            continue
        p,q = s+j,s+i
        a,b = psi[p]
        c,d = (v.conjugate() for v in psi[q])
        off[0] += a*c+2*b*d
        off[1] += a*d+b*c
        for h in (0,1):
            z[h] += prob[p][h]-prob[q][h]
    # Check both coefficients in Q(sqrt(2)) before taking expectations.
    u,v = off
    norm = (z[0]**2+2*z[1]**2+4*int((u*u.conjugate()+2*v*v.conjugate()).real),
            2*z[0]*z[1]+8*int((u*v.conjugate()).real))
    check(0 <= norm[0]+math.sqrt(2)*norm[1] <= den**2+1e-10, "Bloch length")
    return prob, norm


def expectation(prob, diag, den):
    return tuple(F(dot(v,diag),den) for v in zip(*prob))


def average(xs):
    return sum(xs, F())/len(xs)


def moment(xs, ys):
    vals = [(a*c+2*b*d, a*d+b*c) for (a,b),(c,d) in zip(xs,ys)]
    x,y = map(average,zip(*vals))
    same(y, 0, "irrational part of averaged product")
    return x


def mixture(n, weights):
    same(sum(weights.values()),1,"mixture mass")
    return [sum(p*eigen(n,s)[i] for s,p in weights.items()) for i in range(n)]


def matching(actual, required):
    same(actual, required, "charge marginals")


def cut_states(n, init, edges, mu, test_extra):
    p = {init:F(1)}
    for i,j in edges:
        q = defaultdict(F)
        for s,mass in p.items():
            f,g = (1<<(n-1-x) for x in (i,j))
            t = s^(f|g) if bool(s&f) != bool(s&g) else s
            q[s] += mass/2
            q[t] += mass/2
        p = q
    prod = {s:math.prod(F(1+a*b,2) for a,b in zip(eigen(n,s),mu))
            for s in range(1<<n)}
    res = {"ssep":p, "prod":prod}
    if test_extra:
        res["replacement"] = {1:F(1,2),3:F(1,4),15:F(1,4)}
        check(res["replacement"] != p and res["replacement"] != prod,"different state")
    for w in res.values():
        matching(mixture(n,w),mu)
    if test_extra:
        res["issue"] = {3:F(3,4),12:F(1,4)}
        check(mixture(n,res["issue"]) != mu, "audit mismatch missed")
    return res


def circuits(name, n, edges, init, c, d, cut=0, coherent=False, divisor=3):
    M = len(edges)
    mu = [eigen(n,init) if not coherent else [0,0]]
    for e in edges:
        mu.append(bond(mu[-1], e))
    weights = []
    for coeff in (c,d):
        w = [coeff]
        for e in reversed(edges):
            w.insert(0,bond(w[0],e))
        weights.append(w)
    basis = [eigen(n,s) for s in range(1<<n)]
    diag = [[dot(b,o) for b in basis] for o in (c,d)]
    def state(s):
        return [(int(i==s),0) for i in range(1<<n)]
    front = [state(init)]
    if coherent:
        front[0][2] = (1j,0)
    jensen, cov, var, telesc = (F(0) for _ in range(4))
    for k,(a,b) in enumerate(edges):
        den = 2**(k+int(coherent))
        norms = [statistics(v,n,den,(a,b))[1] for v in front]
        same(sum(x[1] for x in norms),0,"Bloch average")
        r2 = F(sum(x[0] for x in norms),den**2*len(front))
        x,y = (w[k+1][a]-w[k+1][b] for w in weights)
        var += x*x*r2/divisor
        cov += x*y*r2/3
        telesc += x*x
        jensen += F((x*(mu[k][a]-mu[k][b]))**2,12)
        front = [evolve(v,n,(a,b),g) for v in front for g in range(6)]
        if k+1 == cut:
            vcut,jcut = var,jensen
    probs = [statistics(v,n,2**(M+int(coherent)))[0] for v in front]
    f,h = [[expectation(p,o,2**(M+int(coherent))) for p in probs] for o in diag]
    means = []
    for obs,vals in zip((c,d),(f,h)):
        m,y = map(average, zip(*vals))
        same((m,y),(dot(mu[-1],obs),0),"mean")
        means.append(m)
    same(moment(f,h)-math.prod(means),cov,"covariance")
    same(moment(f,f)-means[0]**2,var,"variance")
    same(telesc,2*(sq(c)-sq(weights[0][0])),"telescoping")
    ub = F(telesc,3)
    check(0 <= jensen <= var <= ub, "variance bounds")
    results = dict(mean=means[0],var=var,cov=cov,jensen_lb=jensen,universal_ub=ub)
    if cut:
        tail = M-cut
        block = 6**tail
        conditional = [tuple(map(average,zip(*f[i:i+block]))) for i in range(0,len(f),block)]
        same(moment(conditional,conditional)-means[0]**2,vcut,"cut by grouped outputs")
        results.update(var_MS=vcut,jensen_MS=jcut)
        for kind,mix in cut_states(n,init,edges[:cut],mu[cut],name=="n4_M4_DW").items():
            pred = []
            for path in product(range(6),repeat=tail):
                aa = bb = F()
                for s,p in mix.items():
                    if not p:
                        continue
                    v = state(s)
                    for edge,g in zip(edges[cut:],path):
                        v = evolve(v,n,edge,g)
                    a,b = expectation(statistics(v,n,2**tail)[0],diag[0],2**tail)
                    aa += a*p
                    bb += b*p
                pred.append((aa,bb))
            err = [(a-u,b-v) for (a,b),(u,v) in zip(f,pred*len(conditional))]
            mse = moment(err,err)
            check(mse >= vcut >= jcut, "residual")
            results["mse_"+kind] = mse
            if kind=="issue":
                same(mse,F(17,108),"issue MSE")
    print(name,len(front)," ".join(f"{k}={v}" for k,v in results.items()))
    return results


def brute():
    a,b,c = (1,2),(0,1),(2,3)
    z = unit(4,2)
    short = [a,b,c]
    long = short+[a]
    out = {}
    out["n2_M1_sharp"] = circuits("sharp",2,[b],1,[1,0],[0,1])
    out["n4_M3_DW"] = circuits("n4_M3_DW",4,short,3,z,unit(4,0),1)
    out["n4_M4_DW"] = circuits("n4_M4_DW",4,long,3,z,[F(v,4) for v in wall(4)],2)
    out["n4_M4_Neel_Iz"] = circuits("Neel",4,[b,c,a,b],5,[F(v,4) for v in [1,-1]*2],unit(4,1),2)
    extra = circuits("coherent",2,[b],1,[1,0],[0,1],coherent=True)
    same((extra["var"],extra["jensen_lb"]),(F(1,3),0),"coherent state")
    expected = [(F(1,3),-F(1,3)),(F(7,36),-F(1,12)),(F(13,54),-F(5,54)),(F(11,108),-F(17,216))]
    same([(r["var"],r["cov"]) for r in out.values()],expected,"case results")
    return out


def haar_columns():
    # Twirl by independently phasing both rows and columns of a real
    # rotation with uniform t=cos^2(theta), plus two outer-sector phases.
    # Store six times the matrix. Entries are beta integrals.
    cols = {}
    for src in product(range(4),repeat=4):  # ket1, ket2, bra1, bra2
        a,b,c,d = src
        if a+b != c+d or a^b != c^d:
            continue  # equality of occupations at BOTH sites
        col = {}
        if sorted(src[:2]) == sorted(src[2:]):
            choices = [(1,2) if x in (1,2) else (x,) for x in src]
            for dst in product(*choices):
                if sorted(dst[:2]) != sorted(dst[2:]):
                    continue
                ns = sum(x in (1,2) and x==y for x,y in zip(src,dst))
                nf = sum(x!=y for x,y in zip(src,dst))
                check(ns%2==nf%2==0,"phase counts")
                sign = (-1)**sum(x==1 and y==2 for x,y in zip(src,dst))
                # integral of t^(ns/2) (1-t)^(nf/2)
                m = (ns+nf)//2
                col[dst] = sign*(6//((m+1)*C(m,ns//2)))
        cols[src] = col
    same(len(cols),36,"Haar dimension")
    trace = 0
    for x in cols:
        trace += cols[x].get(x,0)
        for y in cols:
            a = cols[x].get(y,0)
            same(a,cols[y].get(x,0),"Haar symmetry")
            same(sum(v*cols[z].get(y,0) for z,v in cols[x].items()),6*a,"Haar square")
    same(trace,96,"six times rank")
    for charge in (False,True):
        vec = {x:((2-2*x[0].bit_count())*(2-2*x[1].bit_count()) if charge else 1)
               if x[:2]==x[2:] else 0 for x in cols}
        for x in cols:
            same(sum(vec[y]*u for y,u in cols[x].items()),6*vec[x],"invariant")
    return cols


def haar():
    cols = haar_columns()
    print("Haar 36x36: symmetric projector, rank=16, I and total charge tensor squares fixed")
    rows = {}
    for L,r in [(4,1),(6,0),(6,1),(6,2)]:
        mid = L//2
        v = {((1<<mid)-1,)*4:1}
        scale = 1
        for s in range(2*r+1):
            for i in range((mid-1+s)%2,L-1,2):
                shift = L-2-i
                nv = defaultdict(int)
                for key,p in v.items():
                    block = tuple((x>>shift)&3 for x in key)
                    for t,b in cols[block].items():
                        k = tuple(x+((j-u)<<shift) for x,j,u in zip(key,t,block))
                        nv[k] += p*b
                v,scale = nv,scale*6
        diag = {(x,y):p for (x,y,u,w),p in v.items() if (x,y)==(u,w)}
        same(sum(diag.values()),scale,"trace")
        def variance(c):
            vals = [dot(c,eigen(L,x)) for x in range(1<<L)]
            m = F(sum(p*vals[x] for (x,y),p in diag.items()),scale)
            return F(sum(p*vals[x]*vals[y] for (x,y),p in diag.items()),scale)-m*m
        z,im = variance(unit(L,mid)),variance(wall(L))/L**2
        g = F(2*C(2*r,r),4**r)
        check(z>=g*g/12 and im>=g*g/(3*L**2) and z>F(1,C(L,mid)+1),"Haar bounds")
        rows[L,r] = z,im
        print(f"Haar L={L} r={r} Z={z} I_DW={im}")
    same(rows[4,1][0],F(13,54),"four sites")
    same([rows[6,i] for i in range(3)],[(F(1,3),F(1,27)),(F(13,54),F(35,972)),
                                         (F(13051,69984),F(43031,1259712))],"six sites")
    return rows


def atan_bounds(q):
    s = sum(F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(40))
    return s,s+F(1,81*q**81)


def constants():
    # Rational enclosures by Machin, Taylor, atanh, and integer square root.
    a,b = atan_bounds(5)
    c,d = atan_bounds(239)
    pl,ph = 16*a-4*d,16*b-4*c
    el = sum(F(1,math.factorial(i)) for i in range(46))
    eh = el+F(2,math.factorial(46))
    ll = sum(F(2,(2*i+1)*3**(2*i+1)) for i in range(50))
    lh = ll+F(3,3**101)
    u = 10**60
    sl = F(math.isqrt(2*u*u),u)
    sh = sl+F(1,u)
    intervals = [(1/(96*ph**2),1/(96*pl**2),"0.001055428996",948),
                 (1/(96*sh),1/(96*sl),"0.007365695637",136),
                 (1/(48*sh),1/(48*sl),"0.014731391274",68),
                 (1/(450*eh**4),1/(450*el**4),"0.000040701419",25000),
                 (1/(6*ph**2*eh**2),1/(6*pl**2*el**2),"0.002285388514",948)]
    for low,high,target,n in intervals:
        check(low>F(1,n) and floorval(low)==floorval(high)==D(target),"constant "+target)
    check(1/(24*ph**2)>F(1,237), "imbalance")
    alpha = 8*lh/pl**2
    same(-floorval(-alpha),D("0.561843942182"),"cos exponent")
    check(el**2>5 and el**4>27 and eh<4, "exponential endpoints")
    slope = ll*(1-alpha/2)-F(2,12)-F(1,13)
    check(slope>F(254,1000), "log derivative")
    # exp(12 ln 2 (1-alpha/2)) > 3*12^2*13/16, via positive partial sum
    x = 12*ll*(1-alpha/2)
    check(sum(x**i/math.factorial(i) for i in range(22))>351,"cubic base")
    for n in range(1,501):
        check(C(2*n,n)**2*4*n >= 16**n,"central binomial")
    print("Rational constant enclosures, 500 binomial checks, cubic base and derivative OK")
    return pl,ph,ll,lh,el,eh


def image_sum(L,r):
    # Sum odd Fourier modes exactly using roots of unity.
    h = L//2
    return F(2*sum((-1 if j%2 else 1)*C(2*r,r+j*h)
                   for j in range(-(r//h),r//h+1)),4**r)


def spectral(bounds):
    pl,ph,ll,lh = bounds[:4]
    rows = {}
    count = 0
    least = 1
    for L in range(2,66,2):
        mid = L//2
        p = (mid-1)%2
        v = wall(L)
        for r in range(max(12,mid**2)+1):
            g = F(v[mid-1]-v[mid],4**r)
            if L in (4,6,8,10,12,14,16,20) and r<=12:
                count += 1
            if r<=12 or r in (mid,L,mid**2):
                same(g,image_sum(L,r),"images")
                close(g,4/L*sum(math.cos(k*math.pi/L)**(2*r) for k in range(1,L,2)),"odd modes")
            if 4*r<=L-2:
                same(g,F(2*C(2*r,r),4**r),"free walk")
            if L==2:
                same(g,2*int(r==0),"L=2")
            elif r<=mid**2:
                check(g*g*8*pl**2*(r+1)>1,"uniform domain wall")
                if r==mid**2:
                    least = min(least,(r+1)*g*g/12)
            if L in (12,20,40,64) and r in (mid,L,mid**2):
                lb,h = g*g/12,F(1,C(L,mid)+1)
                log = dec(lb/h).log10()
                places = 12 if L<=20 else (18 if L==40 else 25)
                rows[L,r] = floorval(lb),-floorval(-h,places),floorval(log,4)
            v = layer(layer(v,p),1-p)
        if L>=12:
            a,b = ll*L**3/(8*ph**2),lh*L**3/(8*pl**2)
            same(int(a),int(b),"cubic cutoff rounding")
            # Stronger sufficient integer comparison after raising to L^2.
            check((16*(C(L,mid)+1))**(L*L) >
                  (3*L*L)**(L*L)*2**(32*int(a)), "cubic cutoff")
    same(count,104,"spectral grid")
    same(floorval(least),D("0.006510416666"),"minimum")
    print("Spectral grid 104/104 and uniform bound for all r<=L^2/4, even L=4..64 OK")
    for (L,r),v in sorted(rows.items()):
        print("table",L,r,*v)
    return rows


def transverse():
    for L,d in [(4,2),(4,3),(6,2),(6,3),(4,4)]:
        x = list(product(range(L),repeat=d))
        v = {a:wall(L)[a[0]] for a in x}
        u = wall(L)
        for _ in range(5):
            for axis in range(d):
                for s in range(2):
                    p = (s+L//2-1)%2 if not axis else s
                    if not axis:
                        u = [F(z,2) for z in layer(u,p)]
                    for a in x:
                        if a[axis]%2==p and a[axis]<L-1:
                            b = a[:axis]+(a[axis]+1,)+a[axis+1:]
                            v[a]=v[b]=F(v[a]+v[b],2)
                    check(all(v[a]==u[a[0]] for a in x),"fiber mean")
    print("Transverse projection checked after every sublayer for five grids, five rounds")


def catalan(r):
    return F(C(4*r-2,2*r-1),2*r*4**(2*r-1))


def half():
    recorded = {}
    tested = 0
    for L in list(range(4,27,2))+[32]:
        M = L//2
        # Propagate every initial unit vector, then read row differences.
        cols = [unit(L,i) for i in range(L)]
        for r in range(1,max(6,M-1)+1):
            cols = [layer(layer(x,0),1) for x in cols]
            denom = 4**r
            ds = [[x[i]-x[i+1] for x in cols] for i in range(0,L,2)]
            trace_num = sum(layer(x,0)[i] for i,x in enumerate(cols))
            mean = (F(trace_num,2*denom)-1)/(L-1)
            tot = F()
            last = F()
            for m,d in enumerate(ds):
                tested += 1
                a = 2*m
                same(sum(d),0,"zero row sum")
                same(d[a],d[a+1],"paired entries")
                ns = F(sq(d),denom**2)
                tot += ns
                w = [math.pi*k/L for k in range(1,M)]
                dct = sum(math.sin((2*m+1)*x)**2*math.sin(2*x)**2*math.cos(x)**(4*r-4)
                          for x in w)*2/L
                close(ns,dct,"DCT bond")
                rest = d[:a]+d[a+2:]
                cond = F((L-2)*sq(rest)-sum(rest)**2,(L-3)*denom**2)
                last += cond/(6*L*(L-1))
                if r<=m<M-r:
                    same(d[a],0,"center")
                    same(ns,catalan(r),"Catalan")
                    check(ns**2*32*r**3 >= 1,"Catalan inequality")
                    check((ns*L/(12*(L-1)))**2*4608*r**3>=1,"local Z")
            close(tot,2*sum(math.sin(x)**2*math.cos(x)**(4*r-2) for x in w),"DCT sum")
            if L>=8*r:
                check(last**2*(96*L)**2*2*r**3 >= 1,"global imbalance")
            if L<=12 and (r in (1,M-1) or L>=8*r):
                # Exhaust the half-filled strings by direct forward evolution.
                means = lbs = one = 0
                for ones in combinations(range(L),M):
                    z = [1-2*(i in ones) for i in range(L)]
                    u = z
                    for _ in range(r):
                        u = layer(layer(u,0),1)
                    means += dot(z,layer(u,0))
                    lbs += sum(((z[j]-z[j+1])*(u[j]-u[j+1]))**2 for j in range(0,L,2))
                    one += (u[2]-u[3])**2
                count = C(L,M)
                same(F(means,2*L*denom*count),mean,"half mean")
                same(F(lbs,12*L*L*denom**2*count),last,"four-spin average")
                local = F(one,12*denom**2*count)
                same(local,F(L*sq(ds[1]),12*(L-1)*denom**2),"local average")
                if L==8 and r==1:
                    print("L=8 T=2 last-layer imbalance",last,"Z2",local)
                    same((last,local),(F(1,420),F(1,42)),"half boundary")
                if r==M-1 and L<=10:
                    print("half",L,"T",r+1,"states",count,"mean",mean,"last",last)
                    recorded[L] = mean,last
    same(recorded[4][1],0,"empty interior")
    print("DCT bonds checked",tested,"Catalan r=1..6",*[str(catalan(i)) for i in range(1,7)])
    return recorded


def choose(n,k):
    return C(n,k) if 0<=k<=n else 0


def delta(m,q):
    return choose(2*m-1,m+q-1)-choose(2*m-1,m+q)


def forward(t,q):
    return 2*choose(2*t,t+q)


def residual(T,r,extra=0,shift=0):
    # Retain both parities. No use of binomial identities to form the sum.
    L = 4*T+2+extra
    j = L//2-1
    data = []
    mu = wall(L)
    for s in range(2*T+1):
        data.append(mu)
        if s<2*T:
            mu = layer(mu,(s+j)%2)
    w = unit(L,j+1)
    sums = [0,0]
    cert = 0
    for s in range(2*T,-1,-1):
        p = (s+j)%2
        if s<=2*(T-r):
            m = T-s//2
            for i in range(p,L-1,2):
                dw = w[i]-w[i+1]
                diff = data[s][i]-data[s][i+1]
                amount = (dw*diff)**2
                sums[s%2] += amount
                if s%2==0:
                    q = (i-j)//2
                    same(diff,forward(T-m,q),"forward index")
                    same(dw,delta(m,q+shift),"backward index")
                    if m<=T//10 and 1<=abs(q)<=math.isqrt(4*m-1)+1:
                        cert += amount
        w = layer(w,p)
    den = 12*16**T
    return F(sums[0],den),F(sum(sums),den),F(cert,den)


def stale(T,r):
    # The recorded trace retains the final profile for every t.
    return sum(F(sum((forward(T,q)*delta(m,q))**2 for q in range(1,m+1)),
                 6*16**(T+m)) for m in range(r,T))


def residual_suite(bounds):
    el = bounds[-2]
    for m in range(1,201):
        q = math.isqrt(4*m-1)+1
        check(4*m<=q*q<=9*m,"ceil endpoints")
        s = sum(delta(m,x) for x in range(1,q+1))
        same(s,C(2*m-1,m)-C(2*m-1,m+q),"tail")
        check(5*s>=2*C(2*m,m),"backward tail bound")
        e = F(sum(delta(m,x)**2 for x in range(1,q+1)),16**m)
        check(e*e*75**2*m**3>=1,"backward energy")
    for t in range(9,201):
        check(C(2*t,t+math.isqrt(t))*el**2>=C(2*t,t),"forward ratio")
    out = {}
    for T,r in [(40,1),(80,1),(80,2),(120,3),(200,1),(200,5)]:
        sub,full,retained = residual(T,r)
        check(full>sub>=retained and (retained*450*T*el**4)**2*r>1,"residual bound")
        ref = F(sum((delta(m,q)*forward(T-m,q))**2 for m in range(r,T)
                    for q in range(1,min(m,T-m)+1)),6*16**T)
        same(sub,ref,"P0 subtotal")
        lb = (-D(4)).exp()/(450*T*D(r).sqrt())
        ratio = dec(sub)/lb
        check(ratio>431,"sample ratio")
        print("residual",T,r,"P0",floorval(sub),"full",floorval(full),
              "retained",floorval(retained),"bound",floorval(lb),"ratio",floorval(ratio,4))
        out[T,r] = floorval(sub),floorval(lb),floorval(ratio,4)
        if T==40:
            same(residual(T,r,2),(sub,full,retained),"other central parity")
            same(floorval(full),D("0.001058851678"),"full both parities")
            same(floorval(stale(T,r)),D("0.000600611004"),"aliased profiles")
            print("Aliasing reproduced",format(dec(stale(T,r)),".12f"))
    return out


def compare_pinned(root, bf, hm, samples, hf, res):
    # Parse data only. Never invoke the submitted code.
    def read(name):
        path = root/name
        check(not path.is_symlink() and not path.parent.is_symlink(),"symlink")
        return path.read_text(encoding="utf-8")
    raw = read("check_output.txt")
    body,tail = raw.split("\nSUMMARY ")
    js,summary = json.loads(body),json.loads(tail)
    same((js["status"],summary["status"]),("PASS","PASS"),"submitted status")
    same(summary["all_exact_assertions_passed"],True,"submission")
    candidate = json.loads(read("candidate.json"))
    same(candidate["solves_full_problem"],False,"partial scope")
    for name,values in bf.items():
        arr = js["theorems_1_and_3_bruteforce"][name]
        for key,x in values.items():
            if key not in ("mse_replacement","mse_issue"):
                same(F(arr[key]),x,name+" "+key)
        same(arr["circuits"],6**arr["M"],"case count")
    obj = js["haar_2copy_matrix"]
    same(obj["matrix_rank"],16,"rank")
    same(F(obj["L4_M4_DW_var"]),hm[4,1][0],"four-site")
    for r in range(3):
        vals = obj["L6_DW_exact"][f"r={r}"]
        g = F(2*C(2*r,r),4**r)
        for key,x in zip(("exact_var","exact_var_IDW","thm2a_lb","thm2d_lb_IDW"),
                         (*hm[6,r],g*g/12,g*g/108)):
            same(F(vals[key]),x,key)
            same(D(vals[key+"_floor"]),floorval(x,10),key+" floor")
        same((F(vals["g_2r"]),F(vals["haar_floor"]),F(vals["mean"])),(g,F(1,21),0),"Haar")
    a = js["theorem_2a_dw_spectral"]
    b = js["theorem_2c_random_half_filling"]
    c = js["theorem_3_residual_bound"]
    for name,expected in [("alpha_cos_ceil","0.561843942182"),("c0_case1_floor","0.002285388514"),
                          ("min_lb_times_rplus1_at_L2_4_floor","0.006510416666")]:
        same(a[name],expected,name)
    for group,key,prefix,value,n in [
            (a,"c0","dw_1d_and_dd_var_lower","0.001055428996",948),
            (b,"c_iz","random_half_filling_Iz_var_lower","0.007365695637",136),
            (b,"c_z","random_half_filling_Z_var_lower","0.014731391274",68),
            (c,"c1","truncation_residual_mse","0.000040701419",25000)]:
        for end,expect in [("_exact_floor",value),("_rational",f"1/{n}")]:
            same(group[key+end],expect,key)
            same(candidate["certified_bounds"][prefix+"_constant"+end],expect,prefix)
    same(a["checked_L_r_pairs"],104,"spectral count")
    table = {(int(k.split(",")[0][2:]),v["r"]):
             tuple(D(v[z]) for z in ("var_lb_floor","haar_floor_ceil","log10_ratio_floor"))
             for k,v in a["sample_table"].items()}
    same(table,samples,"all 12 rows")
    for L,(mean,last) in hf.items():
        v = b["half_filling_bruteforce_checks"][f"L={L},T={L//2}"]
        same((F(v["exact_mean_Iz"]),F(v["exact_last_layer_lb_Iz"]),v["states"],
              D(v["exact_last_layer_lb_Iz_floor"])),(mean,last,C(L,L//2),floorval(last)),"half")
    for r in range(1,7):
        same(F(b["odd_catalan_norm2"][f"r={r}"]),catalan(r),"odd norm")
    same({(v["T"],v["r"]):tuple(D(v[k]) for k in
          ("exact_jensen_ms_floor","closed_form_lb_floor","ratio_floor"))
          for v in c["sample_TR_checks"]},res,"all P0 rows")
    events = [json.loads(line) for line in read("trace/events.jsonl").splitlines()]
    same(len(events),134,"trace count")
    same(sum("truncat" in str(x["notes"]).lower() for x in events),16,"trace flags")
    same(events[-1]["output"].strip(),raw.strip(),"recorded verification")
    print("Pinned data agree with numerical checks. Trace 134 rows, 16 truncation flags.")


def risk_controls():
    # Bounded errors with rare failure can have the claimed MSE and
    # vanishing failure probability. This is a logic check, not circuit data.
    T = 10**6
    mass = F(1,24000*T)
    check(mass > F(1,25000*T) and 1-mass>F(99,100),"rare failures")
    m,t = 5,45
    q = math.isqrt(4*m-1)+1
    check(q<=math.isqrt(t) and 9*m>math.isqrt(t)**2,"floor counterexample")
    delta0 = F(1,100000)
    r = 1/delta0**2
    check(r<1/(25000**2*delta0**4),"coarse RMSE scaling")
    print("Risk checks: m=5,t=45 invalid intermediate floor. RMSE delta/sqrt(T) needs r >= c^2/delta^4.")


def mutant_test(name):
    if name=="axis":
        axes(GATES[:-1]+(GATES[4],))
    elif name=="bloch":
        # Mutate the normalization of the coherent-state variance.
        circuits("mutated",2,[(0,1)],1,[1,0],[0,1],coherent=True,divisor=12)
    elif name=="parity":
        v = layer(layer(wall(8),0),1)
        same(F(v[3]-v[4],4),image_sum(8,1),"central parity")
    elif name=="catalan":
        v = [int(i==4)-int(i==5) for i in range(10)]
        for _ in range(2):
            v = layer(layer(v,1),0)
        same(F(sq(v),4**4),F(C(8,4),5*4**4),"even Catalan substitution")
    elif name=="pascal":
        residual(40,1,shift=1)
    elif name=="stale":
        same(floorval(stale(40,1)),floorval(residual(40,1)[0]),"stale profile")
    elif name=="state":
        mu = bond(bond(wall(4),(1,2)),(0,1))
        matching(mixture(4,{3:F(3,4),12:F(1,4)}),mu)
    elif name=="delta":
        # At delta=1e-5 the claimed r=delta^-2 already contradicts
        # the weaker rational necessary condition for this RMSE.
        d = F(1,100000)
        check(1/d**2>=1/(25000**2*d**4),"delta exponent")
    else:
        raise ValueError(name)


MUTANTS = ("axis","bloch","parity","catalan","pascal","stale","state","delta")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pinned-dir",type=Path)
    parser.add_argument("--mutant",choices=MUTANTS)
    args = parser.parse_args()
    if args.mutant:
        try:
            mutant_test(args.mutant)
        except AssertionError as err:
            print("REJECTED",args.mutant,err)
            return 1
        print("UNDETECTED",args.mutant)
        return 0
    print("Independent review of #4110. Standard library only.")
    gate_checks()
    bf = brute()
    hm = haar()
    bounds = constants()
    samples = spectral(bounds)
    transverse()
    hf = half()
    res = residual_suite(bounds)
    risk_controls()
    if args.pinned_dir:
        compare_pinned(args.pinned_dir,bf,hm,samples,hf,res)
    for name in MUTANTS:
        try:
            mutant_test(name)
        except AssertionError as err:
            print("EXPECTED FAILURE",name,err)
        else:
            raise AssertionError("mutation survived: "+name)
    print("PASS independent identities and bounds. All eight negative controls rejected.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
