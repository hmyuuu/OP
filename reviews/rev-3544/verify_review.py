#!/usr/bin/env python3
"""Offline audit of PC-90393 #3544. Python >=3.10, standard library only.

Default: generated analytic diagnostics, interval tests on the SSH and smooth
meshes, and negative controls. --pinned-dir DIR additionally checks the seven
input records in DIR[/submission]/witnesses_data.json. Does not import or run
the submission. --midpoints FILE adds a diagnostic on exported replay points.
No network, writes, or optional packages. All checks work even under -O.
"""
import argparse
import copy
import hashlib
import json
import math
from decimal import Decimal as Dec, localcontext
from fractions import Fraction
from functools import lru_cache
from pathlib import Path


class Rejected(ValueError):
    pass


def check(ok, message):
    if not ok:
        raise Rejected(message)


def control(name, why, fn):
    try:
        fn()
    except Rejected as exc:
        check(str(exc) == why, f"{name} failed for unexpected reason: {exc}")
        print("REJECT", name, "->", exc)
    else:
        raise Rejected(f"control unexpectedly passed: {name}")


# Endpoints are integers in units 1/S. Each arithmetic operation rounds out.
S = 10**100


def ceildiv(x, y):
    return -((-x) // y)


class I:
    __slots__ = ("l", "h")

    def __init__(self, l, h):
        self.l, self.h = l, h

    def __neg__(self):
        return I(-self.h, -self.l)

    def __add__(self, o):
        o = num(o)
        return I(self.l + o.l, self.h + o.h)

    __radd__ = __add__

    def __sub__(self, o):
        return self + (-num(o))

    def __rsub__(self, o):
        return num(o) + (-self)

    def __mul__(self, o):
        if isinstance(o, int):
            return I(self.l*o, self.h*o) if o >= 0 else I(self.h*o, self.l*o)
        o = num(o)
        p = (self.l*o.l, self.l*o.h, self.h*o.l, self.h*o.h)
        return I(min(p)//S, ceildiv(max(p), S))

    __rmul__ = __mul__

    def __truediv__(self, o):
        if isinstance(o, int) and o > 0:
            return I(self.l//o, ceildiv(self.h, o))
        o = num(o)
        check(o.l > 0 or o.h < 0, "division by interval containing zero")
        return self * I(S*S//o.h, ceildiv(S*S, o.l))

    def __rtruediv__(self, o):
        return num(o) / self

    def __abs__(self):
        return self if self.l >= 0 else -self if self.h <= 0 else I(0, self.mag())

    def mag(self):
        return max(abs(self.l), abs(self.h))

    def mid(self):
        m = (self.l + self.h)//2
        return I(m, m)

    def sqrt(self):
        check(self.l >= 0, "sqrt of negative")
        return I(math.isqrt(self.l*S), math.isqrt(self.h*S)+1)

    def approx(self):
        return (self.l + self.h)/(2*S)


def num(x):
    if isinstance(x, I):
        return x
    if isinstance(x, int):
        return I(x*S, x*S)
    z = Fraction(x)*S
    return I(math.floor(z), math.ceil(z))


def around(r):
    b = num(r).mag()
    return I(-b, b)


def plus_minus(x, r):
    return num(x) + around(r)


def within(x, center, tol, message):
    check((x-num(center)).mag() < num(tol).l, message)


def atan_inverse(n):
    # Alternating series, including the first omitted term as error.
    total = num(0)
    for j in range(160):
        term = num(1) / ((2*j+1)*n**(2*j+1))
        if term.h <= 1:
            return plus_minus(total, term)
        total += (-1)**j * term
    raise Rejected("atan failed to converge")


PI = 16*atan_inverse(5) - 4*atan_inverse(239)
ZERO, ONE = num(0), num(1)


@lru_cache(maxsize=4096)
def at_point(m):
    # On [-7,7] the first omitted powers (degrees 141,140) dominate
    # their alternating tails. Both are smaller than 10^-100.
    check(abs(m) <= 7*S, "angle out of range")
    x = I(m, m)
    u, v = x, ONE
    s, c = u, v
    t = -(x*x)
    for k in range(2, 140, 2):
        u = u*t/(k*(k+1))
        v = v*t/(k*(k-1))
        s, c = s+u, c+v
    return plus_minus(s, I(1, 1)), plus_minus(c, I(1, 1))


def trig(x):
    center = x.mid()
    s, c = at_point(center.l)
    dx = x-center
    e = around(dx*dx/2)
    return s+c*dx+e, c-s*dx+e


def dot(a, b):
    return sum((x*y for x, y in zip(a, b, strict=True)), ZERO)


def mv(a, b):
    return [dot(row, b) for row in a]


def transpose(a):
    return list(zip(*a, strict=True))


def preconditioner(a):
    # Decimal elimination is only a guess. All resulting entries are
    # frozen as exact multiples of 1/S and checked by integer intervals.
    n = len(a)
    with localcontext() as ctx:
        ctx.prec = 86
        t = [[Dec(x.mid().l)/S for x in row] +
             [Dec(int(i == j)) for j in range(n)] for i, row in enumerate(a)]
        for j in range(n):
            k = max(range(j, n), key=lambda i: abs(t[i][j]))
            t[j], t[k] = t[k], t[j]
            d = t[j][j]
            check(d != 0, "singular midpoint")
            t[j] = [x/d for x in t[j]]
            for i in range(n):
                if i != j:
                    mult = t[i][j]
                    t[i] = [x-mult*y for x, y in zip(t[i], t[j])]
        return [[num(x).mid() for x in row[n:]] for row in t]


def defect(c, a):
    cols = transpose(a)
    return max(sum((int(i == j)-dot(row, col)).mag() for j, col in enumerate(cols))
               for i, row in enumerate(c))


def solve(a, b):
    c = preconditioner(a)
    q = defect(c, a)
    check(2*q < S, "linear contraction")
    guess = [x.mid() for x in mv(c, b)]
    res = [x-y for x, y in zip(b, mv(a, guess))]
    err = ceildiv(S*max(x.mag() for x in mv(c, res)), S-q)
    return [x+I(-err, err) for x in guess], q


def kernel(t):
    # f and f' via half angle, also valid for negative arguments
    s, c = trig(t/2)
    h = abs(s)
    check(h.l > 0, "singular angle")
    pure = c/(4*s*h)
    return pure - 2*s*c, (s*s-2)/(8*h*h*h) - (c*c-s*s)


def system(row, radius):
    """Assemble G and J from odd masses on all sites by the chain rule.
    Rows 0,1,...,n of F applied to (0,y,-y) have factors -2,-1,...,-1.
    Also form the even force columns by adding the two unit source fields.
    """
    n, p = row["n"], row["p_idx"]
    fr = row["free_idx"]
    z = [plus_minus(t, radius) for t in row["z0"]]
    xf = {int(i)+1: num(t) for i, t in row["fixed_angles"].items()}
    which = {i+1: j for j, i in enumerate(fr)}
    check(set(xf).isdisjoint(which) and set(xf)|set(which) == set(range(1,n+1))
          and len(which) == 2 and len(z) == n+1, "coordinates")
    x = [ZERO]+[z[which[i]] if i in which else xf[i] for i in range(1,n+1)]
    check(all(a.h < b.l for a, b in zip(x, x[1:]+[PI])), "angle order")
    yc = {i: j+2 for j, i in enumerate(k for k in range(1,n+1) if k != p+1)}
    y = [ZERO]+[z[yc[i]] if i in yc else ONE for i in range(1,n+1)]
    G, J, A = [], [], []
    for i in range(n+1):
        g, jrow, a = ZERO, [ZERO]*(n+1), [ZERO]*(n+1)
        if i:
            a[0] = kernel(x[i])[0]
        for k in range(1,n+1):
            for sign in (1,-1):
                if i == sign*k:
                    continue
                f, df = kernel(x[i]-sign*x[k])
                a[k] += f
                g += sign*y[k]*f
                for idx, col in which.items():
                    factor = int(i == idx)-sign*int(k == idx)
                    jrow[col] += factor*sign*y[k]*df
                if k in yc:
                    jrow[yc[k]] += sign*f
        if i:
            A.append(a)
        scale = 1 if i else 2
        G.append(-g/scale)
        J.append([-v/scale for v in jrow])
    return G, J, A, x, y[1:]


def cartesian(theta, mass):
    pts = [trig(a) for a in theta]
    results = []
    for i, (s, c) in enumerate(pts):
        acc = ZERO
        for j, (v, u) in enumerate(pts):
            if i == j:
                continue
            a, b = s-v, c-u
            d2 = a*a+b*b
            acc += mass[j]*(s*u-c*v)*(1/(d2*d2.sqrt())-1)
        results.append(acc)
    return results


# N: numerator of R upper and D lower in millionths, cyclic count, gap
# comparison as PRINTED in the paper, and rounded residual for diagnostics.
TABLE = {
    9: (1933876,101995,2,"1.17","1.53e-38"),
    11: (3470893,101996,2,".0219","1.05e-38"),
    13: (2772032,105002,4,".0197","3.98e-38"),
    15: (5360321,101995,6,".00724","5.12e-38"),
    17: (4709100,102002,8,".000845","2.98e-38"),
    19: (10991939,104999,10,".00143","1.11e-37"),
    21: (15355362,105001,12,".0701","1.06e-37"),
}
DATA_SHA = "ab1e011651597433c32b89ef60cdd3bf11a8fd94ab39a2ea51732466dee52484"


def gap_sep(x):
    d = 2*(PI-x[-1])
    gaps = [abs(d-(b-a)) for a,b in zip(x,x[1:])]
    z = I(min(g.l for g in gaps), min(g.h for g in gaps))
    check(z.l > 0, "unique gap")
    return z


def witness(row, ratio_limit=None, quiet=False):
    N, n = row["N"], row["n"]
    check(N == 2*n+1 and N in TABLE, "size")
    R, D, changes, sep, _ = TABLE[N]
    p, j = row["p_idx"], row["col_norm"]
    g, jac, _, _, _ = system(row, 0)
    _, J, A, x, y = system(row, "1e-20")
    c = preconditioner(jac)
    eta = max(t.mag() for t in mv(c, g))
    q = defect(c, J)
    check(eta*10**44 < S, "center residual")
    check(q*10**17 < S and eta*10**20+q < S, "box contraction")
    ax = num(row["c"])
    keep = [k for k in range(n) if k != j]
    sub = [a for i,a in enumerate(A) if i != p]
    B = [[a[k+1] for k in keep] for a in sub]
    rhs = [-a[0]*ax-a[j+1] for a in sub]
    means, kappa = solve(B, rhs)
    means.insert(j, ONE)
    v = [num(row["t"])*t for t in y]
    masses = [ax]+[m+sgn*t for sgn in [1,-1] for m,t in zip(means,v)]
    low, high = min(m.l for m in masses), max(m.h for m in masses)
    check(low > 0, "positive masses")
    check(high*10**6 < low*(ratio_limit or R), "R upper")
    d = 2*sum(map(abs,v))/sum(masses)
    check(d.l*10**6 > D*S, "D lower")
    ratio = I(max(m.l for m in masses), high)/I(low,min(m.h for m in masses))
    within(ratio,str(row["R_approx"]),"1e-12","ratio metadata")
    within(d,str(row["D_approx"]),"1e-12","imbalance metadata")
    check(all(abs(t).l > 0 for t in v), "difference signs")
    s = [int(t.l > 0) for t in v]
    s += [1-u for u in reversed(s)]
    sc = sum(i != j for i,j in zip(s, s[1:]+s[:1]))
    check(sc == changes == row["s_chg"], "cyclic count")
    sep_box = gap_sep(x)
    safe = {9:"1.17",11:".0218",13:".0196",15:".00723",17:".000844",
            19:".00143",21:".0700"}
    check(sep_box.l > num(safe[N]).h,"corrected gap bound")
    g0 = num(sep)
    check(sep_box.l > g0.h or sep_box.h < g0.l, "gap comparison undecided")
    forces = cartesian(x+[-a for a in x[1:]], masses)
    check(all(t.l <= 0 <= t.h for t in forces), "full Cartesian consistency")
    if not quiet:
        print(f"N={N:2} eta_bound~{eta/S:.6g} q_bound~{q/S:.6g} kappa_bound~{kappa/S:.6g} "
              f"min_m~{low/S:.10f} R<{R/1e6:.6f} D>{D/1e6:.6f} s={sc} "
              f"gap~{sep_box.approx():.12g} printed_gap>{sep}: {sep_box.l>g0.h} "
              "full_F_box_contains_zero=True")
    return sep_box.l > g0.h


def projected(x):
    # Split the full matrix by adding paired source columns. Use trig
    # differences in Cartesian coordinates to avoid O(n^2) Taylor series.
    pts = [trig(t) for t in x]
    pure, co = [], []
    svec = [s for s,c in pts]
    cvec = [ONE]+[2*c for s,c in pts]
    for i,(s,c) in enumerate(pts):
        row = []
        for j,(v,u) in enumerate([(ZERO,ONE)]+pts):
            value = ZERO
            for sign in ((1,-1) if j else (1,)):
                if j == i+1 and sign == 1:
                    continue
                a, b = s-sign*v, c-u
                d = a*a+b*b
                value += (s*u-sign*c*v)/(d*d.sqrt())
            row.append(value)
        pure.append(row)
        co.append([p-s*b for p,b in zip(row,cvec)])
    return pure, co, svec, cvec


def gram(a):
    g = [[None]*len(a) for _ in a]
    for i in range(len(a)):
        for j in range(i+1):
            g[i][j] = g[j][i] = dot(a[i], a[j])
    return g


def positive_shift(g, x, rhs=None):
    # Symmetric Schur complements. Positive pivots throughout certify
    # positive definiteness. A negative pivot certifies a negative direction.
    B = [r[:] for r in g]
    n = len(g)
    for i in range(n):
        B[i][i] -= x*x
    for k in range(n):
        d = B[k][k]
        if d.h < 0:
            return False
        check(d.l > 0, "unresolved pivot")
        for i in range(k+1,n):
            m = B[k][i]/d
            if rhs is not None:
                rhs[i] -= m*rhs[k]
            for j in range(i,n):
                B[i][j] -= m*B[k][j]
    if rhs is not None:
        for i in reversed(range(n)):
            rhs[i] = (rhs[i]-dot(B[i][i+1:],rhs[i+1:]))/B[i][i]
    return True


def sv_box(g, center, radius):
    lo, hi = center-radius, center+radius
    check(lo.l > 0 and positive_shift(g,lo) and not positive_shift(g,hi),
          "singular value bracket")


def sTv(g, A, s, c):
    w = mv(A,c)
    check(positive_shift(g,ZERO,w), "full row rank")
    return dot(s,w)


def pure_balance(w,x):
    # The pure minimizer x(w) of the research log. No sine subtraction.
    def field(t):
        s,c = trig(t/2)
        h = abs(s)
        return c/(4*s*h), (s*s-2)/(8*h*h*h)
    f, jac = [], []
    for i, t in enumerate(x):
        a,b = field(t)
        val = w[0]*a
        r = [ZERO]*len(x)
        r[i] = w[0]*b
        for j,u in enumerate(x):
            for sign in (1,-1):
                if sign == -1 and i==j:
                    continue
                a,b = field(t+sign*u)
                val += w[j+1]*a
                r[i] += w[j+1]*b
                r[j] += sign*w[j+1]*b
        f.append(val)
        jac.append(r)
    return f,jac


def pure_box(w):
    n = len(w)-1
    x = [(2*(i+1)*PI/(2*n+1)).mid() for i in range(n)]
    for _ in range(40):
        f,J = pure_balance(w,x)
        c = preconditioner(J)
        step = mv(c,f)
        if max(t.mag() for t in step)*10**42 < S:
            break
        # Keep more than half of each gap in one Newton step.
        for _ in range(24):
            y = [(t-d).mid() for t,d in zip(x,step)]
            if all(2*(b-a).l > (v-u).h for a,b,u,v in
                   zip([ZERO]+y,y+[PI],[ZERO]+x,x+[PI])):
                break
            step = [d/2 for d in step]
        else:
            raise Rejected("Newton damping")
        x = y
    else:
        raise Rejected("pure center search")
    box = [plus_minus(t,"1e-36") for t in x]
    check(all(a.h < b.l for a,b in zip([ZERO]+box,box+[PI])), "profile order")
    q = defect(c,pure_balance(w,box)[1])
    check(max(t.mag() for t in step)*10**36+q < S, "pure root inclusion")
    return projected(box)


def profiles():
    # Independently found corners of [1,5]^(n+1). No optimization claim.
    A,_,_,_ = projected([num("2.00655"),num("3.141")])
    sv_box(gram(A),num(".22848718"),num("5e-8"))
    print("log grid n=2 at (2.00655,3.141) sigma_p=0.22848718 +/-5e-8 <0.22849")
    for N,heavy,value,cap in [
        (9,(0,3),"1.96683708",None), (13,(0,5),"1.40876659","1.2825"),
        (17,(0,7),"1.11508839","1.0665"), (21,(1,6,8),".98086081",".9425"),
        (25,(1,8,10),".88543062",".8465")]:
        w = [5 if i in heavy else 1 for i in range(N//2+1)]
        A,_,s,c = pure_box(w)
        t = sTv(gram(A),A,s,c)
        within(t,value,"5e-9","profile enclosure")
        if cap:
            check(t.l > num(cap).h, "log maximum comparison")
        print(f"pure profile N={N} indices_of_5={heavy} sTv={value} +/-5e-9")
    A,_,_,_ = pure_box([5,5,1,1,1])
    sv_box(gram(A),9*num(".06030705"),9*num("5e-9"))
    print("pure profile N=9 indices_of_5=(0,1) sigma_p/N=0.06030705 +/-5e-9 <0.064")


def ssh_gaps(N):
    n = N//2
    w = 2*n//3
    a = [1 if i%2 else 4 for i in range(w)]
    a += [1 if (i-w)%2 == 0 else 4 for i in range(w,n+1)]
    return a


def circular_ratio(a):
    full = a[:-1]+[2*a[-1]]+a[-2::-1]
    return Fraction(max(full),min(full))


def ssh():
    # Data below are published rounded claims, used as test thresholds.
    for N, sv, tv, rat in [(31,".3330","4.7853",8),(51,".3271","4.8224",8),
                           (61,".3419","5.1141",4)]:
        gaps = ssh_gaps(N)
        check(circular_ratio(gaps)==rat, "circular gap ratio")
        x = [PI*sum(gaps[:i])/sum(gaps) for i in range(1,len(gaps))]
        A, _, s, c = projected(x)
        g = gram(A)
        sv_box(g,num(sv),num(".00005"))
        t = sTv(g,A,s,c)
        within(t,tv,".00005","SSH pseudoinverse")
        # Test the complete 1D right kernel using a fixed axial coefficient.
        u, _ = solve([a[1:] for a in A],[-a[0] for a in A])
        check(any(b.h < 0 for b in u), "mixed signs")
        print(f"SSH N={N} full_ratio={rat} sigma in {sv} +/-0.00005 "
              f"sTv~{t.approx():.9f} null_axis=1 negative_component=True")
    control("semicircle used as full N=31 gaps", "circular gap ratio",
            lambda: check(circular_ratio(ssh_gaps(31))==4,"circular gap ratio"))
    # The log's N=41 optimizer coordinates were not supplied. Extrapolate
    # only the explicit recipe, for which floor(2n/3) is odd at this N.
    gaps = ssh_gaps(41)
    x = [PI*sum(gaps[:i])/sum(gaps) for i in range(1,len(gaps))]
    A,_,s,c = projected(x)
    g = gram(A)
    sv_box(g,num("267.58613"),num(".000005"))
    within(sTv(g,A,s,c),".0045148","5e-8","N=41 extrapolation")
    print("N=41 extrapolated rule only: sigma_p~267.58613 sTv~0.0045148")


def smooth():
    rows = [(17,".08549",".08241",".81204"),(31,".09072",".09077",".61900"),
            (61,".09415",".09416",".48854"),(121,".09604",".09604",".40266"),
            (241,".09703",".09703",".34214")]
    eps = num(".000005")
    for N, sp, sc, tv in rows:
        phi = [2*i*PI/N for i in range(1,N//2+1)]
        x = [p+2*trig(p)[0]/5+3*trig(2*p)[0]/20 for p in phi]
        A,B,s,c = projected(x)
        g = gram(A)
        sv_box(g,N*num(sp),N*eps)
        sv_box(gram(B),N*num(sc),N*eps)
        t = sTv(g,A,s,c)
        within(t,tv,eps,"smooth pseudoinverse")
        print(f"smooth N={N:3} sigma_p/N={sp} sigma_c/N={sc} sTv={tv} "
              "(each within 0.000005)")


def replay_points(path):
    # Optional replay export: {"9": [[angle strings], [mass strings]], ...}.
    # Any error from the 78 significant digit export is covered by 1e-72.
    data = json.loads(path.read_text())
    for n, (_,_,_,_,target) in TABLE.items():
        a,b = data[str(n)]
        check(len(a) == len(b) == n, "midpoint count")
        theta,m = ([plus_minus(x,"1e-72") for x in r] for r in (a,b))
        res = list(map(abs, cartesian(theta,m)))
        z = I(max(r.l for r in res),max(r.h for r in res))
        check(z.h <= num("1.11e-37").l, "midpoint residual")
        within(z, target, num("5e-41" if n < 19 else "5e-40"), "printed residual")
        print(f"midpoint N={n:2} max|Fm|~{z.approx():.12g} <=1.11e-37")


def nn(N=21, damage=False):
    m = [1+(7*i+3)%19 for i in range(1+N//2)]
    m += m[:0:-1]
    u = [num(t)/sum(m) for t in m]
    a = [(x*y).sqrt() for x,y in zip(u,u[1:]+u[:1])]
    r = sum(a)/(2*PI)
    gaps = [t/r for t in a]
    W = r*r
    K = num(max(m))/min(m)
    check(W.l >= (1/(4*PI*PI*K)).h,"W lower bound")
    if damage:
        gaps[2] += num(".0001")
        gaps[3] -= num(".0001")
    check(abs(sum(gaps)-2*PI).l == 0, "NN circumference")
    for i in range(N):
        j = (i+1)%N
        t = u[i]*u[j]/(gaps[i]*gaps[i])
        within(t,W,"1e-90","NN edge flow")
    within(W,".019411","5e-7","NN W")
    print(f"NN N={N} W~{W.approx():.11f} edge flow errors <1e-90")


def regular(N, k):
    a = 2*math.pi*k/N
    lam = .5*math.fsum(math.cos(math.pi*j/N)*math.sin(a*j)/
                       math.sin(math.pi*j/N)**2 for j in range(1,1+N//2))
    return a,lam


def quadrature(N,k,drop_tanh=False):
    a,lam = regular(N,k)
    def fn(t):
        v = 1 if drop_tanh else math.tanh(N*t/2)
        return t*v/(math.cosh(t)-math.cos(a))
    h = 1/512
    m = 48*512
    total = h/3*(fn(0)+fn(48)+math.fsum((4 if i%2 else 2)*fn(i*h) for i in range(1,m)))
    err = abs(total*N*N*math.sin(a)/(4*math.pi**2)-lam)
    check(err < 1e-10, "polygon quadrature")
    return err


def window_test(drop_imag=False):
    # A rational signed-asymmetry example with no equilibrium assumption.
    q = [0,2,7,13,18,25,27]
    mass = [3,5,7,4,2,6,1]
    length, r = 32, 5
    overlap = Fraction(0)
    for x,u in zip(q,mass):
        for y,v in zip(q,mass):
            d = min(abs(x-y),length-abs(x-y))
            overlap += Fraction(u*v*length*max(0,r-d),sum(mass)**2*r*r)
    overlap -= 1
    modes = 32768
    def coeff(k):
        t = math.pi*k*r/length
        # Reduce on the integer grid before taking sines and cosines.
        z = sum(m*complex(math.cos(2*math.pi*((k*x)%length)/length),
                          math.sin(2*math.pi*((k*x)%length)/length))
                for x,m in zip(q,mass))/sum(mass)
        return 2*(math.sin(t)/t)**2*(z.real**2+(0 if drop_imag else z.imag**2))
    err = float(overlap)-math.fsum(coeff(k) for k in range(1,modes+1))
    check(-1e-12 <= err <= 2/(modes*(math.pi*r/length)**2)+1e-12,"Fourier energy")
    print(f"moving windows exact energy={overlap} floating spectral tail~{err:.6g}")


def diagnostics():
    check(7**140*S < math.factorial(140), "Taylor tail")
    # 2 atanh(1/3) = log(2). After summing j=0..109, the omitted
    # terms are bounded by 2*3^-221/(1-1/9).
    log2 = sum(2*ONE/((2*j+1)*3**(2*j+1)) for j in range(110))+around(3*ONE/3**221)
    l5 = log2/(2*PI)*(1-PI*PI/150)*(1-1/(50*log2))
    low = 18*num(2).sqrt()/(25*PI*PI)
    check(l5.l > num(".10").h and low.l > num(".103").h, "spectrum constants")
    within(l5,".100085520423715","1e-15","N=5 constant")
    control("printed N=5 prefactor 0.1051","N=5 prefactor",
            lambda: within(l5,".1051",".00005","N=5 prefactor"))
    high = num(3).sqrt()/2 - ONE/8
    control("printed high-mode factor > 3/4","high-mode inequality",
            lambda: check(high.l > num(".75").h,"high-mode inequality"))
    check((num(3).sqrt()/2*num(".99")-ONE/16).l > num(".75").h, "repaired factor")
    print(f"uniform coefficient N=5~{l5.approx():.13f} low~{low.approx():.12f} "
          f"printed high factor~{high.approx():.12f}")
    gain = (100*(2+2*math.pi**2+math.log(2))+math.log(4)-1.5)/math.log(10)
    check(gain > 900, "constant improvement")
    print(f"sign-change constant gain log10(C_old/C_new)~{gain:.8f}")
    # Short-range envelope for the independent infinite-chain argument.
    check((PI*PI/24).h < S, "dimer contraction")
    for m in (1,2,3,10,25):
        g = ssh_gaps(12*m+1)
        check(g[-1]==1 and circular_ratio(g)==4 and g[4*m-1:4*m+1]==[1,1],
              "wall or seam")
    print("N=12m+1 wall geometry sampled, dimer norm bound pi^2/24 < 1")
    nn()
    control("change two NN gaps, preserve circumference","NN edge flow",
            lambda: nn(damage=True))
    window_test()
    control("omit imaginary part","Fourier energy",lambda: window_test(True))
    err = max(quadrature(N,k) for N in (3,5,9,17) for k in range(1,N//2+1))
    print(f"floating integral vs regular sums N=3,5,9,17 all modes max err={err:.3g}")
    control("drop finite-size tanh","polygon quadrature",lambda: quadrature(9,1,True))
    for N in (9,13,17,161):
        vals = [regular(N,k)[1] for k in range(1,N//2+1)]
        check(min(vals)==vals[-1], "sampled Nyquist minimum")
        print(f"floating regular N={N} min/N~{min(vals)/N:.8f} sTv~{N/(2*vals[0]):.8f}")
    control("regular polygon claimed to have unique gap","unique gap",
            lambda: gap_sep([ZERO,2*PI/5,4*PI/5]))


def coverage(rows):
    check([r["N"] for r in rows]==list(TABLE), "witness coverage")


def pinned(directory):
    path = directory/"witnesses_data.json"
    if not path.is_file():
        path = directory/"submission"/path.name
    blob = path.read_bytes()
    check(hashlib.sha256(blob).hexdigest()==DATA_SHA, "pinned data hash")
    rows = json.loads(blob)
    coverage(rows)
    print("Pinned input hash OK. eta,q,kappa and gap diagnostics display approximate values.")
    good = [row["N"] for row in rows if witness(row)]
    check(good == [9,19], "unexpected printed gap results")
    print("PASS 7 exact equilibria. FALSE printed gap inequalities N=11,13,15,17,21")
    # Execute after hash and coverage verification so controls actually
    # exercise the mathematical checks, rather than failing at file identity.
    control("missing last case","witness coverage",lambda: coverage(rows[:-1]))
    def changed(field, value):
        r = copy.deepcopy(rows[0])
        r[field] = value
        witness(r,quiet=True)
    z = rows[0]["z0"][:]
    with localcontext() as ctx:
        ctx.prec = 64
        z[0] = str(Dec(z[0])+Dec("0.0001"))
    control("move one angle by 1e-4","center residual",lambda: changed("z0",z))
    control("reverse free angles","angle order",lambda: changed("free_idx",[3,0]))
    control("nearly symmetric","D lower",lambda: changed("t","0.00001"))
    control("negative axial mass","positive masses",lambda: changed("c","-1"))
    control("false cyclic count","cyclic count",lambda: changed("s_chg",4))
    control("false ratio metadata","ratio metadata",lambda: changed("R_approx",1))
    control("lower R cap by 1e-6","R upper",
            lambda: witness(rows[0],ratio_limit=TABLE[9][0]-1,quiet=True))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pinned-dir",type=Path)
    parser.add_argument("--midpoints",type=Path)
    args = parser.parse_args()
    diagnostics()
    ssh()
    profiles()
    smooth()
    if args.pinned_dir:
        pinned(args.pinned_dir)
    else:
        print("SKIP seven witness boxes (supply --pinned-dir)")
    if args.midpoints:
        replay_points(args.midpoints)
    else:
        print("SKIP replay midpoint residuals (supply --midpoints)")
    print("Audit checks complete. All enabled mutation controls rejected.")


if __name__ == "__main__":
    main()
