#!/usr/bin/env python3
"""Independent, offline checks for PC-010749 issue 4111. Standard library only.

Run with no arguments. --pinned-dir optionally authenticates the seven named
files, never imports or executes them. --mutate NAME runs a single negative
control and must return 1. Analytic arguments are reviewed in review.md.
"""
import argparse
import hashlib
import math
import sys
from fractions import Fraction as F
from itertools import product
from pathlib import Path

PIN = "b5840b310346b28a98f00ab863995e3bfcb75537"
DIGESTS = {
    "proof.md": "cfbc1ebb0cb2b709896d9009e7ea8d009bbb0ba68803518dfaf386a530d95c61",
    "README.md": "bca2c3dbe091b85c50f4a881ce1418d7069ac2f7a0288f1451fdb905df7c3781",
    "log.md": "e33b767d4dfb927fd114d6097d95cdc88d41e5f9a1ac2e8eaa5c253446785c9a",
    "candidate.json": "3b281a0fae58ff1bd7d92a4b647b0222cdd10381f8aa277ce91fcddcc9df7f39",
    "check_output.txt": "82e8a4f8ccef68cf79feb0958c05df64b74740d21aa13d563b4fe6f2b6b42914",
    "verify.py": "1caef2a4822062e8f1029936c6cbcfd5819f89ca05987641b2386e656d59d1f2",
    "verify.sh": "db668f213c42fc6ca020031819937f11ca8f7a51ca3be1097f0655403bc5ff85",
}


class Failure(Exception):
    pass


def check(ok, reason):
    if not ok:
        raise Failure(reason)


def authenticate(root):
    for name, expected in DIGESTS.items():
        p = root / name
        check(not p.is_symlink() and p.is_file(), "missing or linked " + name)
        got = hashlib.sha256(p.read_bytes()).hexdigest()
        check(got == expected, "SHA256 mismatch " + name)
        print("SHA256", got, name)


def count(n):
    k = n // 108
    return (12*k*k - 1) * (8424*k**4 - 2)


def old(n):
    b = 2*(n//58)
    return (b*b - 1)*b**4


def consecutive(values):
    runs = []
    for n in values:
        if not runs or runs[-1][1]+1 != n:
            runs.append([n, n])
        else:
            runs[-1][1] = n
    return runs


def comparisons(mut):
    check(count(108) == 92642 and old(108) == 48 and old(215) == 45360, "first block")
    check(count(1080) == 101003757602 and old(1080) == 2175102720, "sample")
    for n, lo, hi in [(108, "1930", "1930.05"), (1080, "46.435", "46.445")]:
        r = F(count(n), old(n))
        check(F(lo) < r < F(hi), "sample ratio")
        print("n=%d N=%d old=%d ratio=%s" % (n, count(n), old(n), r))
    lo = (12-F(1, 4))*(8424-F(2, 16))
    hi = F(162, 29)**6
    check(lo > 98980 > 30780 > hi, "all-block domination bounds")
    check(all(count(n) > old(n) for n in range(108, 100001)), "domination scan")
    print("All k>=2: N/k^6 >=", lo, "> 98980 and old/k^6 <", hi, "< 30780")
    # On block j, count/j^6 increases, while (step*(1+1/j))^p / j^(6-p)
    # decreases. Check the open upper endpoint of the last block explicitly.
    for fn, step, power, scale, first, permanent in [
        (count,108,2,1,108,108), (count,108,4,12,108,216),
        (count,108,4,1,3996,4212), (old,58,4,1,24418,24534)]:
        if mut == "first-is-forever" and scale == 12:
            permanent = first
        good = lambda n: fn(n)*scale**power > n**power
        stop = permanent + step
        hit = next(n for n in range(step, stop) if good(n))
        misses = [n for n in range(hit, stop) if not good(n)]
        check(hit == first, "first crossing")
        last = misses[-1]+1 if misses else hit
        check(last == permanent, f"all-from {permanent} false, fails at {misses[-1]}" if misses else "threshold")
        check(fn(permanent)*scale**power > stop**power, "open block endpoint")
        print(f"{fn.__name__} > (n/{scale})^{power}: first {hit}, exceptions {consecutive(misses)}, permanent {last}")
    check(17**4 < count(108) and 209**4 < count(108)*12**4 < 210**4, "floored quartic")
    print("n=215:", count(215)*12**4, "<", 215**4, "but", count(215), ">", (215//12)**4)
    print("n=4103:", count(4103), "<", 4103**4)


def constants(mut):
    # Both sides of the count identity are cubics in k^2.
    for k in (1,2,3,4):
        check(count(108*k)==101088*k**6-8424*k**4-24*k**2+2,"expanded count")
    new = F(12*54*156,108**6)
    prior = F(1,29**6)
    check(new == F(13,204073344+(mut=="denominator")), "reduced liminf")
    check(prior == F(1,594823321) and new/prior == F(7732703173,204073344), "old or ratio")
    check(F("6.3702587e-8") < new < F("6.3702588e-8"), "new decimal")
    check(F("1.681171e-9") < prior < F("1.681172e-9"), "prior decimal")
    check(F("37.89178449") < new/prior < F("37.89178450"), "ratio rounding")
    check(F("15.82366772")**6 < 1/new < F("15.82366773")**6, "base rounding")
    check(F("2.1735e-7") < F(1,16*66**3) < F("2.1745e-7"), "old cap")
    print("Exact constants", new, prior, new/prior, "base in (15.82366772,15.82366773)")
    # Enclose sqrt(346) by integer square root. No rounded interval endpoints.
    scale = 10**32
    t = math.isqrt(346*scale**2)
    def parameters(i):
        a = (F(i,scale)-7)/36
        u, beta = (12*a+11)/10, 4*a+3
        return a, u, beta, 12*a+2*u+11
    low, high = parameters(t), parameters(t+1)
    for l,h,s in zip(low, high, ("0.3222520899","1.4867025079","4.2890083597","17.8404300950")):
        check(F(s) < l < h < F(s)+F(1,10**10), "optimizer decimal "+s)
    a,u,b,g = high
    check(max(12*a+3*u+9,16*a+3*u+7) < low[3] and 4*low[0]+low[1]>1, "other facets")
    check(g/b < 6 and 8*a+2*u+b+8 == g == 12*u, "active facets")
    # Polynomial identities for the log-gradient certificate (at both
    # endpoints and a third point, enough for degree <= 2).
    for x in (low[0], high[0], F(0)):
        beta, gamma, poly = 4*x+3, (72*x+66)/5, 144*x*x+56*x-33
        check(5*(gamma*(beta+4*x)-72*x*beta) == -6*poly, "gradient a")
        check(5*(gamma*(beta+1)-22*beta) == 2*poly, "gradient reciprocal degree")
    l = math.prod(low[:3])/g**6
    h = a*u*b/low[3]**6
    check(F("6.3730127e-8") < l < h < F("6.3730128e-8"), "optimum")
    check(F(".999567") < new/h < new/l < F(".999568"), "efficiency")
    print("Envelope optimum in (6.3730127e-8,6.3730128e-8), efficiency in (.999567,.999568)")
    a,u,b = F(7,24), F(7,6), F(7,3)
    check(a*u*b/14**6 == F(1,9483264), "exploratory constant")
    check(F("1.05445e-7") < a*u*b/14**6 < F("1.05455e-7"), "exploratory rounding")
    def budget(a,u,b):
        return max(12*a+2*u+9, 8*a+2*u+b+8, 12*a+3*u+7, 16*a+3*u+5)
    check(budget(a,u,b)==15 and F("6.9704e-8") < a*u*b/15**6 < F("6.9705e-8"), "same ratios")
    a,u,b = F(".335"), F("1.34"), F("2.672")
    check(budget(a,u,b)==F("16.032") and F("7.0635e-8") < a*u*b/budget(a,u,b)**6 < F("7.0645e-8"), "grid point")
    print("Unlocalized arithmetic only: 1/9483264 at 14, same ratios require 15, different grid point gives ~7.064e-8")


def degrees(mut):
    # Each factor is represented by possible (A,C,s), with t exponent
    # bounded by A*k^2+C at z exponent s. Enumerate all product choices.
    one = (0,0,0)
    z2 = [one,(0,0,2)]
    den = {"E":[(48,0,0)], "d":z2, "r":z2, "c":z2+[(0,2,0)],
           "j":z2+[(204,-14,0)], "b":z2+[(0,0,1)]}
    zn = [(102,-1,2),(150,-7,0)]
    terms = {
        "D": ("", [[one,(0,0,1)]]),
        "ZOmega": ("Edrc", [zn,[(0,3,1)]]),
        "J": ("j", [[(204,-12,0)]]),
        "B": ("b" if mut=="uncancel" else "Eb", [[(156,4,0)]]),
        "Z": ("Ed", [zn])}
    goals = [(576,-14),(486,-12),(540,-12),(576,-10),(594,-15)]
    supports = []
    for (name,(cancel,num)),goal in zip(terms.items(),goals):
        factors = [v for key,v in den.items() if key not in cancel]+num
        terms3 = {tuple(map(sum,zip(*choices))) for choices in product(*factors)}
        supports.append(terms3)
        pairs = [(a+36*s,c) for a,c,s in terms3]
        check(goal in pairs and all(a<=goal[0] and a+c<=sum(goal) for a,c in pairs),
              f"{name}: numerator of weight has maximum {max(pairs)}, expected {goal}")
        print(f"6k Phi({name}) <= {goal[0]}k^2{goal[1]:+d} for all k>=1")
    for k in (1,2,3):
        b = 6*k
        def lift(support):
            return max(p%b + p//b + b*s for a,c,s in support for p in range(a*k*k+c+1))
        x = max(map(lift,supports[:4]))
        y = lift(supports[4])
        check(x<=102*k-2 and y<=105*k-2 and x+b-1<=108*k-3, "shear")
        print(f"k={k}: monomial envelope lift U1,U2,Jac*U1 <= {x},{y},{x+b-1}")
    # Test the explicit floor calculation, including the z^2 factor
    # missed in the pin. The symbolic D and B checks above use all factors.
    for k in range(1,21):
        b = 6*k
        for_D = ((48+204)*k*k-14)//b + (7 if mut=="missing-z2" else 9)*b
        check(for_D == (576*k*k-14)//b, f"cleared D floor at k={k} was {for_D}, expected {(576*k*k-14)//b}")
        check(for_D <= (576*k*k-10)//b, "D versus B")
    # In the pullback the added term is divided by kappa.
    pad = 1 if mut=="padding" else 2
    check(pad-1 > 0, "degree-n padding no longer tends to zero in pullback")


# Univariate polynomials in increasing order, exact rational coefficients.
def add(a,b):
    return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0)
            for i in range(max(len(a),len(b)))]


def mul(a,b):
    out = [0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j] += x*y
    return out


def sample(M):
    # m=2, p=1,2. Q has reciprocal roots in pairs and is monic.
    e1, e2 = [1,0,1], [4,0,1]
    E = mul(e1,e2)
    Q = [1]
    for r in [2,F(1,2),3,F(1,3)][:M]:
        Q = mul(Q,[1,-r])
    N = add(add(mul(e1,[4,3]),mul(e2,[1,2])), mul(E,add(Q,[-1,F(1,5)])))
    return E,N


def reduce_poly(p,f):
    p = p[:]
    while len(p)>=len(f):
        c = p.pop()
        for j,x in enumerate(f[:-1]):
            p[len(p)-len(f)+1+j] -= c*x
    return p+[0]*(len(f)-1-len(p))


def eliminate(matrix):
    a = [list(map(F,row)) for row in matrix]
    rank = 0
    for col in range(len(a[0])):
        i = next((j for j in range(rank,len(a)) if a[j][col]),None)
        if i is None:
            continue
        a[rank],a[i] = a[i],a[rank]
        v = a[rank][col]
        a[rank] = [x/v for x in a[rank]]
        for j,row in enumerate(a):
            if j!=rank and row[col]:
                a[j] = [x-row[col]*y for x,y in zip(row,a[rank])]
        rank += 1
        if rank==len(a):
            break
    return rank,a


def fiber(M,K,s):
    E,N = sample(M)
    f = add(N,[-s*x for x in E])
    check(f[-1]==1, "monic fiber")
    d = len(f)-1
    # Solve E*r = t^(K+1) f' in Q[t]/f. Trace of multiplication by r
    # sums r over ALL roots, with multiplicity, without root finding.
    rhs = reduce_poly([0]*(K+1)+[i*f[i] for i in range(1,d+1)],f)
    cols = [reduce_poly([0]*j+E,f) for j in range(d)]
    rank,a = eliminate(zip(*cols,rhs))
    check(rank==d and all(a[i][i]==1 for i in range(d)), "E nonunit")
    r = [row[-1] for row in a]
    return sum(reduce_poly([0]*i+r,f)[i] for i in range(d))


def traces(mut):
    for M,q in [(4,2),(4,3),(4,4),(2,5)]:
        K = M*q + (1 if mut=="trace" else -1)
        diff = [fiber(M,K,s) for s in range(-2,q+4)]
        for _ in range(q):
            diff = [y-x for x,y in zip(diff,diff[1:])]
        top = diff[0]/math.factorial(q)
        check(all(x==diff[0] for x in diff), f"M={M} K={K} q={q} difference of order q+1 is {diff[1]-diff[0]}")
        check(top != 0, "sample unexpectedly degenerate")
        print(f"Trace m=2 M={M} K={K}: exact sampled order-{q+1} differences zero, order-{q}/{q}! = {top}")


def power_series(f,alpha,d):
    # f^alpha from f*y'=alpha*f'*y.
    check(f[0]==1, "series normalization")
    y = [F(1)]
    for k in range(1,d+1):
        y.append(sum(((alpha+1)*i-k)*f[i]*y[k-i] for i in range(1,min(k+1,len(f))))/k)
    return y


def laurent(mut):
    E,N = sample(2)
    e,n = E[::-1],N[::-1]
    # h=1/t, w=h sqrt(e/n). Lagrange inversion for the odd coefficients
    # of h^(8-j)/e^2 uses [h^(l-1)] H'_j (n/e)^(l/2) divided by l.
    rows = []
    for l in range(-5,34,2):
        d = l+6
        base = mul(power_series(n,F(l,2),d),power_series(e,F(-l,2)-3,d))[:d+1]
        row = []
        for j in range(1,15):
            k = l+j-8
            v = mul(base,[(8-j-2*i)*x for i,x in enumerate(e)])
            row.append(v[k]/l if k>=0 else 0)
        rows.append(row)
    for p in (mul(E,add(N,[-2*x for x in E])),mul(N,add(N,[-2*x for x in E]))):
        check(p[0]==0 and all(sum(a*b for a,b in zip(row,p[1:]))==0 for row in rows), "kernel")
    rank = lambda js: eliminate([[row[j-1] for j in js] for row in rows])[0]
    full, small = rank(range(1,15)),rank(range(1,12))
    basis = list(range(1,10))+[11,10 if mut=="kernel" else 13]
    check(full==12 and small==10, "odd Laurent finite rank")
    check(rank(basis)==11, f"turn columns {basis} rank {rank(basis)}, need 11")
    # Distinct odd valuations from independent rows of the truncated jet.
    pivots = []
    for i in range(1,len(rows)+1):
        r = eliminate([[line[j-1] for j in basis] for line in rows[:i]])[0]
        if r>len(pivots):
            pivots.append(-5+2*(i-1))
    powers = [-F(p,2) for p in pivots]
    matrix = [[math.prod(x-r for r in range(i))/F(math.factorial(i)) for x in powers] for i in range(11)]
    check(eliminate(matrix)[0]==11, "limiting jet singular")
    print("Odd Laurent jets m=M=2 q=10: ranks 1..14 = 12, 1..11 = 10, 1..9,11,13 = 11")
    print("Valuations", pivots, "binomial jet rank 11")


def signs(mut):
    # Scale rank r increases away from zero. Store the signed rank and
    # desired sign of W. Merge labels across i only after testing each fiber.
    for m,M,q in [(2,2,2),(3,2,3),(4,6,5),(12,54,156),(48,216,624)]:
        K = M*q-1
        clusters = {}
        for i in range(1,m):
            roots = [(-2*m-1,1)]
            roots += [(-2*j,1) for j in range(1,i)]
            roots += [(1-2*j,-1) for j in range(1,i+1)]
            roots += [(2*j,1) for j in range(i+1,m+1)]
            roots += [(2*j-1,-1) for j in range(i+2,m+1)]
            roots += [(2*m+j,(-1)**(j+1)) for j in range(2,M+1)]
            check(len(dict(roots))==2*m+M-2,"simple real root labels")
            for r,s in roots:
                check(clusters.setdefault(r,s)==s,"inconsistent sign")
        ordered = sorted(clusters)
        check([clusters[r] for r in ordered]==[1,-1]*((4*m+M-6)//2), "sign runs")
        deg = 4*m+M-7-(mut=="sign")
        check(deg>=len(ordered)-1, f"degree {deg} cannot realize {len(ordered)-1} flips")
        check(K%2 and (K+2)-K==2, "separation or parity")
        print(f"m={m} M={M}: {len(roots)} real labels per fiber, {len(ordered)} alternating clusters, degree {deg}")
    # A concrete c=0, m=M=2, K=3. Enclose all energies in [3/4,5/4].
    # Check both ends of every bracket with the literal scale schedule.
    l,A,r,B,L,U = [F(1,8**(2*5**j)) for j in reversed(range(6))]
    def g(x):
        return ((l*A+A*x)/(x*x+l*A) + (r*B+B*x)/(x*x+r*B)
                + (1-x/L)*(1-x/U)-1)
    previous = -1
    for a,b,sgn in [(-4*L,-L/2,1),(-4*l,-l/2,-1),(B/4,2*B,1),(U/2,2*U,-1)]:
        check(sgn*(g(a)-1)>F(1,4) and sgn*(g(b)-1)<-F(1,4), "uniform bracket")
        check(previous < min(a,a**3) and max(b,b**3)<1, "extended segment overlap")
        previous = max(b,b**3)
    print("Four exact opposite-sign brackets, disjoint even after cubing, for every s in [3/4,5/4]")


def passages(mut):
    for K in (3,7,8423):
        c = F(2*K,K-1)
        check(c>2 and 1-2/c==F(1,K), "excursion")
        for t,z in product([F(-1), F(-2,3), F(0), F(3,5), F(1)], [F(-2),F(0),F(2,7)]):
            rho = F(1,13)
            u,uz = z*z/(z*z+rho*rho), 2*z*rho**2/(z*z+rho*rho)**2
            psi,psip = t-t**3, 1-3*t*t
            p = (c-2)*t*t+rho
            lam = p*(1-u)+c*u
            om = 2*z*rho**2*psi/((z*z+rho**2)*(c*z*z+(c-2)*rho**2*t*t+rho**3))
            check(lam*om==uz*psi, "Omega")
            if t or z:
                # chi derivatives after removing the common power of Delta
                check((u+(1-u)*t*t/K)*psi/(c*u+(c-2)*(1-u)*t*t)==psi/c, "chi invariant")
            sig,th = psip+c-p, F(1,17)
            phi = th/(psi*psi+th)
            qlog = (1 if mut=="clock" else -1)*sig*psi/(psi*psi+th)
            # Compare coefficients of t' and z' separately.
            rem = sig*sig+1-sig*u
            check(rem>=F(3,4) and p+phi*(sig*sig+1)-(qlog*psi+psip)*u==lam+phi*rem, "clock derivative")
            check(-psi*uz == -lam*om, "clock z derivative")
        for eta in (-1,1):
            check(eta*eta==1 and K*2-(K-1)==K+1, "excursion sign and power")
            gp = -eta*F(5,3)
            dz_sign = eta if mut!="turn-sign" else -eta
            check(gp*dz_sign*(-1)/(-gp)==eta,"turn orientation")
    print("chi transport, Omega, clock coefficients and oriented kernels passed")
    h,h1,rho,mu = F(1,4),F(5,4),2,4
    check(0<h<1<h1<rho<mu and h1-mu==-F(11,4) and h-1==-F(3,4),"layers")
    powers = [h,mu-h1,1+h,2*rho-2*h1,2*h1-2,2*mu-2-2*rho,2*mu-4,2-h,2*rho-2*h,mu-h,1-2*h,1-h]
    check(powers == [h,F(11,4),h1,F(3,2),F(1,2),2,4,F(7,4),F(7,2),F(15,4),F(1,2),F(3,4)], "scales")
    print("Positive exponents outer / inner / tails:", " ".join(map(str,powers)))
    # At h1: v=h1/mu. The full mu*D/Z term is not O(v^-2).
    check(mu+2*(h1-mu)==-F(3,2), "full inner remainder")
    # At h: d/(h^2+d^2) = d^(1/2)/(1+d^(3/2)).
    for j in (1,3,6,12):
        d,edge = F(1,2**(4*j)), F(1,2**j)
        kernel = d/(edge**2+d*d)
        bound = d if mut=="turn-tail" else d/edge**2
        check(bound/2 <= kernel <= bound, f"turn tail: kernel / proposed bound = {kernel/bound}")
        check(kernel/d >= 2**(2*j-1), "diverging ratio")
    print("Turn tail at h is Theta(d^1/2), integral O(d^3/4). Full inner D term times v^2 has exponent -3/2.")



# Independent interval reproduction of the toy turn calculation in the pin.
# Integer endpoints count units of 10^-100. Each division rounds outwards.
UNIT = 10**100


class Ball:
    def __init__(self, x, hi=None):
        if hi is not None:
            self.lo,self.hi = x,hi
        elif isinstance(x,Ball):
            self.lo,self.hi = x.lo,x.hi
        else:
            value = F(x)*UNIT
            self.lo,self.hi = math.floor(value),math.ceil(value)

    def __neg__(self):
        return Ball(-self.hi,-self.lo)

    def __add__(self, x):
        b = Ball(x)
        return Ball(self.lo+b.lo,self.hi+b.hi)

    __radd__ = __add__

    def __sub__(self, x):
        return self+(-Ball(x))

    def __rsub__(self,x):
        return (-self)+x

    def __mul__(self, x):
        b = Ball(x)
        v = [s*t for s in (self.lo,self.hi) for t in (b.lo,b.hi)]
        return Ball(min(v)//UNIT,-(-max(v)//UNIT))

    __rmul__ = __mul__

    def __truediv__(self,x):
        b = Ball(x)
        check(b.lo*b.hi>0, "interval divisor contains zero")
        return self*Ball(UNIT**2//b.hi,-(-UNIT**2//b.lo))

    def absolute(self):
        return Ball(0 if self.lo<=0<=self.hi else min(abs(self.lo),abs(self.hi)),
                    max(abs(self.lo),abs(self.hi)))


def outer_turn(level,sign):
    # On |t|>=2 the sum of the absolute rational derivative bounds
    # is <= 1.2/4 + 1.06/8. Hence monotonicity in |t|.
    def residual(u):
        x = sign*u
        return (F(5,2)*x*x-F(16,5)*x-level +
                (4+30*x)/(100*x*x+4)+(49+90*x)/(100*x*x+49))
    lo,hi = F(2),F(128)
    check(residual(lo)<0<residual(hi),"outer turn bracket")
    for _ in range(320):
        mid = (lo+hi)/2
        if residual(mid)<0:
            lo = mid
        else:
            hi = mid
    x = sign*Ball(Ball(lo).lo,Ball(hi).hi)
    x2 = x*x
    a,b = x2+F(4,100),x2+F(49,100)
    E,Ep = a*b, 2*x*(a+b)
    gp = 5*x-F(16,5)
    for den,p2,A in [(a,F(4,100),F(3,10)),(b,F(49,100),F(9,10))]:
        gp += (A*den-2*x*(p2+A*x))/(den*den)
    power = Ball(1)
    vals,ders = [],[]
    for j in range(1,6):
        vals.append(power*x/(E*E))
        ders.append(power*(j*E-2*x*Ep)/(E*E*E*gp))
        power = power*x
    return vals,ders


def grid(mut):
    def row(R,s):
        p,m = outer_turn(R+s,1),outer_turn(R+s,-1)
        return [[(a-b)/2 for a,b in zip(x,y)] for x,y in zip(p,m)]
    def target(s,order):
        return sum(F(j+1,2**j)*(j if order else 1)*s**(j-order) for j in range(order,5))
    errors = []
    for R in [100,1000,10000]:
        mat = []
        for i in range(-2,3):
            s = F(i,2)
            mat.append(row(R,s)[0]+[Ball(target(s,0))])
        for i in range(5):
            pivot = mat[i][i]
            mat[i] = [x/pivot for x in mat[i]]
            for j in range(5):
                if i!=j:
                    factor = mat[j][i]
                    mat[j] = [x-factor*y for x,y in zip(mat[j],mat[i])]
        coeff = [r[-1] for r in mat]
        residuals = [[],[]]
        for i in range(18):
            s = F(2*i,17)-1
            for order,vals in enumerate(row(R,s)):
                err = sum(c*v for c,v in zip(coeff,vals))-target(s,order)
                residuals[order].append(err.absolute())
        errors.append([Ball(max(b.lo for b in a),max(b.hi for b in a)) for a in residuals])
    def encl(x):
        scale = 10**15
        return f"[{x.lo*scale//UNIT}, {-(-x.hi*scale//UNIT)}]e-15"
    reported = [("1.918e-3","2.728e-2"),("1.836e-4","2.593e-3"),("1.828e-5","2.580e-4")]
    for i,(e0,e1) in enumerate(errors):
        print("Grid R=%d: max absolute value error %s, derivative error %s"%(10**(i+2),encl(e0),encl(e1)))
        for j,e in enumerate([e0,e1]):
            cut = F(reported[i][j])*UNIT
            if j==0 and i<2 and mut!="rounded-upper":
                check(e.lo>cut, "expected understated value error")
            else:
                check(e.hi<=cut,"printed upper bound too small for the grid")
            if i:
                ratio = errors[i-1][j]/e
                expected = [["10.447","10.521"],["10.045","10.052"]][i-1][j]
                check((ratio-F(expected)).absolute().hi<UNIT//2000,"grid decay rounding")
    print("Reported C0 upper values for R=100,1000 are too small. All four decay factors round correctly.")



TESTS = {
    grid: ["rounded-upper"],
    constants: ["denominator"],
    comparisons: ["first-is-forever"],
    degrees: ["uncancel","padding","missing-z2"],
    signs: ["sign"],
    traces: ["trace"],
    laurent: ["kernel"],
    passages: ["turn-sign","clock","turn-tail"],
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pinned-dir",type=Path)
    parser.add_argument("--mutate",choices=sum(TESTS.values(),[]))
    args = parser.parse_args()
    try:
        if args.pinned_dir:
            authenticate(args.pinned_dir)
        for test,mutants in TESTS.items():
            if not args.mutate or args.mutate in mutants:
                test(args.mutate)
    except (Failure,OSError) as exc:
        print("FAIL",args.mutate or "baseline",str(exc))
        return 1
    if args.mutate:
        print("UNDETECTED",args.mutate)
        return 2
    print("PASS independent checks, including documented counterexamples. No proof formalization.")
    return 0


if __name__=="__main__":
    sys.exit(main())
