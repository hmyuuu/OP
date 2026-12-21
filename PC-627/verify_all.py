#!/usr/bin/env python3
"""PC-627. Check the local comparison certificate, using integers and fractions only."""
import sys
if not __debug__ or sys.flags.optimize:
    raise SystemExit("REFUSED: optimized Python (-O or -OO) is not supported")
import os
for setting in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[setting] = "1"

from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import prod


class Rejected(Exception):
    pass


def need(ok, reason):
    if not ok:
        raise Rejected(reason)


def expect_failure(label, test, message):
    try:
        test()
    except Rejected as error:
        need(str(error) == message, "wrong failure in " + label)
        print("NEGATIVE CONTROL rejected", label, "-", message)
    else:
        raise Rejected("bad control passed " + label)


def floor_decimal(r, digits):
    n = r * 10**digits // 1
    s = str(n).zfill(digits + 1)
    return s[:-digits] + "." + s[-digits:]


H = Q(8, 5)
LEAF = (1 + H**6) / (H + H**5)
SHAPE = (4, 4, 3)
PIN = (1, 1, 1)
SIDES = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
GRID = 200
STEP = Q(1, 8192)       # coordinates on the grid scaled by 200
POWER = 32
TARGET = Q(92, 100000)
G_MAX = Q(78, 100)
CLAIM = Q(1, 1000)


def plus(p, d, sign=1):
    return tuple(a + sign*b for a, b in zip(p, d))


def points(shape):
    return tuple(product(*(range(n) for n in shape)))


def check_geometry():
    sites = set(points(SHAPE))
    inner = [sum(plus(p, d) in sites for p in sites) for d in SIDES]
    need(inner == [36, 36, 32], "internal counts")
    outer = [(p, plus(p, d, s)) for p in sites for d in SIDES for s in (-1, 1)
             if plus(p, d, s) not in sites]
    need(len(outer) == len(set(v for _, v in outer)) == 80, "outward count")
    leaves = {v for p, v in outer if sum(p) % 2}
    need(len(leaves) == 40, "leaf count")
    for v in leaves:
        around = [plus(v, d, s) for d in SIDES for s in (-1, 1)]
        need(not leaves.intersection(around) and len(sites.intersection(around)) == 1,
             "leaf geometry")
    # Normalise each boundary edge by its weight at spin minus.
    weights = [sum(H**(5*t + int(t == spin)) for t in range(2)) for spin in range(2)]
    need(weights[1] / weights[0] == LEAF, "leaf trace")
    print("brick", SHAPE, "internal counts", inner, "outward", len(outer),
          "free leaves", len(leaves), "leaf ratio", LEAF)


def powers(r, degree):
    return [r.numerator**i * r.denominator**(degree-i) for i in range(degree+1)]


@lru_cache(None)
def geometry(shape):
    """A 1 bit is a minus spin. Precompute all coupling-independent layer data."""
    nx, ny, nz = shape
    area = ny*nz
    face = tuple(product(range(ny), range(nz)))
    def bit(mask, y, z):
        return (mask >> (nz*y + z)) & 1
    exts = [powers(r, 2*(ny+nz)+2*area) for r in (H, LEAF)]
    layer = []
    for mask in range(1 << area):
        iy = sum(bit(mask,y,z) == bit(mask,y+1,z) for y,z in face if y+1 < ny)
        iz = sum(bit(mask,y,z) == bit(mask,y,z+1) for y,z in face if z+1 < nz)
        bw = []
        for x in range(nx):
            counts, totals = [0, 0], [0, 0]
            for y,z in face:
                multiplicity = sum((x == 0, x+1 == nx, y == 0, y+1 == ny, z == 0, z+1 == nz))
                k = (x+y+z) % 2
                totals[k] += multiplicity
                counts[k] += multiplicity * (1 - bit(mask,y,z))
            # Keep the constant denominators, independent of all three parameters.
            bw.append(prod(exts[k][counts[k]] // (H,LEAF)[k].denominator**
                           (len(exts[k])-1-totals[k]) for k in range(2)))
        layer.append((iy, iz, tuple(bw)))
    return layer


def transfer(r, shape=SHAPE, pin=PIN):
    """Return four integer endpoint weights and the internal common denominator."""
    nx, ny, nz = shape
    xp, yp, zp = pin
    need(0 <= xp < nx-1 and 0 <= yp < ny-1 and 0 <= zp < nz, "observed sites")
    geom = geometry(shape)
    area = ny*nz
    a, b = powers(r[0], 1)
    ypow = powers(r[1], (ny-1)*nz)
    zpow = powers(r[2], ny*(nz-1))
    spin_y = 1 << ((yp+1)*nz+zp)
    spin_o = 1 << (yp*nz+zp)
    vals = [ypow[j]*zpow[k] for j,k,_ in geom]

    def layer(x):
        return [v*row[2][x] for v,row in zip(vals,geom)]

    def push(v):
        for j in range(area):
            d = 1 << j
            for base in range(0, len(v), 2*d):
                for i in range(base, base+d):
                    l,h = v[i],v[i+d]
                    v[i],v[i+d] = b*l+a*h, a*l+b*h
        return v

    def join(side, x):
        return [u*v for u,v in zip(push(side), layer(x))]

    left = layer(0)
    for x in range(1, xp+1):
        left = join(left, x)
    right = layer(nx-1)
    for x in range(nx-2, xp, -1):
        right = join(right, x)
    out = []
    for sign in (0, 1):
        # Transfer from the plane through the x-neighbour to the pinned plane.
        tail = push([w if bool(i & spin_o) == sign else 0 for i,w in enumerate(right)])
        for other in (0, 1):
            out.append(sum(u*v for i,(u,v) in enumerate(zip(left,tail))
                           if not (i & spin_o) and bool(i & spin_y) == other))
    den = prod(x.denominator**((n-1)*(nx*ny*nz//n)) for x,n in zip(r,shape))
    return tuple(out), den


def check_small():
    # Explicit enumeration of *all* spins on two smaller boxes, with no transfer.
    for shape,pin in [((2,2,2),(0,0,0)), ((3,2,2),(1,0,1))]:
        r = (Q(151,100), Q(31,20), Q(8,5))
        sites = points(shape)
        edges = []
        for p in sites:
            for d,ratio in zip(SIDES,r):
                for s in (-1,1):
                    t = plus(p, d, s)
                    if t not in sites:
                        edges.append((p,None,LEAF if sum(p)%2 else H))
                    elif s > 0:
                        edges.append((p,t,ratio))
        direct = [0]*4
        for row in product((0,1),repeat=len(sites)):
            spin = dict(zip(sites,row))
            spin[None] = 0
            if spin[pin]:
                continue
            k = 2*spin[plus(pin,SIDES[0])] + spin[plus(pin,SIDES[1])]
            direct[k] += prod(x.numerator if spin[p]==spin[t] else x.denominator for p,t,x in edges)
        nums, den = transfer(r,shape,pin)
        need(nums == tuple(direct), "direct spin enumeration")
        need(den == prod(x.denominator for p,t,x in edges if t is not None),
             "internal normalisation")
        print("direct spin sums agree", shape, "assignments", 2**(len(sites)-1))


@lru_cache(None)
def evaluate(coords):
    r = tuple(1+Q(k,GRID) for k in coords)
    (a,b,c,d), scale = transfer(r)
    det, z = a*d-b*c, a+b+c+d
    need(det > 0 and min(a,b,c,d)>0, "positive weights")
    num = Q(4*det,scale**2)*(r[0]-1)**2
    denom = Q(z*z,scale**2)*r[0]**2
    return num,denom,Q(a+b-c-d,z)


def slopes(center):
    at = evaluate(center)[0]
    brackets = []
    for i, x in enumerate(center):
        secant = []
        for sign in (-1,1):
            u = list(center)
            u[i] += sign*STEP
            secant.append(sign*(evaluate(tuple(u))[0]/at-1)*x/STEP)
        lo, hi = secant
        need(0 < lo <= hi, "outward derivative bounds")
        brackets.append((lo*POWER//1, -((-hi*POWER)//1)))
    return brackets


def certify(tangent_bounds, target):
    need(min(tangent_bounds) >= target**POWER, "insufficient tangent margin")


def check_claim(target, g, coefficient):
    p = 1 - 1/H
    upper = p*(1+g)/2
    need(0 < upper < Q(1,2), "edge marginal range")
    four_var = 4*upper*(1-upper)
    need(target >= four_var*coefficient, "variance margin")
    return four_var


def verify_brick():
    a,b,g = evaluate((120,120,120))
    need(0 < g <= G_MAX, "magnetization ceiling")
    print("upper corner, rounded down to 12 places")
    print("  pinned x mean", floor_decimal(g,12))
    print("  pinned xy covariance", floor_decimal(a/b/(1-1/H)**2,12))
    entries = []
    for c in product((105,115),repeat=3):
        A = slopes(c)
        vals = []
        for offsets in product((-5,5),repeat=3):
            v = tuple(x+d for x,d in zip(c,offsets))
            value = (evaluate(c)[0]/evaluate(v)[1])**POWER
            for x,y,(lo,hi) in zip(v,c,A):
                value *= Q(x,y)**(hi if x < y else lo)
            vals.append(value)
        entries.extend(vals)
        print("cell", c, "slope brackets x32", A, "min power / target^32 >=",
              floor_decimal(min(vals)/TARGET**POWER,8))
    need(len(entries)==64 and evaluate.cache_info().currsize==83, "cell coverage")
    # Exchange the two equal-length axes of the actual brick.
    # Remove the prefactors in N and T before testing the symmetry.
    for x,y,z in product((100,110,120),repeat=3):
        n1,t1,_ = evaluate((x,y,z))
        n2,t2,_ = evaluate((y,x,z))
        need(n1*y**2 == n2*x**2 and t1*(GRID+y)**2 == t2*(GRID+x)**2,
             "axis exchange")
    print("axis exchange verified at all 27 grid vertices")
    certify(entries,TARGET)
    four_var = check_claim(TARGET,G_MAX,CLAIM)
    print("83 transfer evaluations, 8 cells, 64 corner inequalities")
    print("p_x^2 times conditional covariance >=",TARGET,"and 4 Var(omega_x) <=",four_var)
    print("response ratio >=",TARGET/four_var,">=", CLAIM)
    expect_failure("overstated tangent target",lambda:certify(entries,Q(1,1000)),
                   "insufficient tangent margin")
    expect_failure("overstated response",lambda:check_claim(TARGET,G_MAX,Q(1,900)),
                   "variance margin")


def fk_sanity():
    # A heterogeneous square. Edge 0 falls, edge 1 rises.
    edges = ((0,1),(0,2),(1,3),(2,3))
    r = (Q(3,2),Q(8,5),Q(13,8),Q(5,3))
    p = tuple(1-1/t for t in r)
    masks = range(16)
    def weight(m, params):
        comps = [{v} for v in range(4)]
        w = 1
        for j,(u,v) in enumerate(edges):
            if (m>>j)&1:
                w *= params[j]-1
                hit = [b for b in comps if u in b or v in b]
                comps = [b for b in comps if b not in hit] + [set.union(*hit)]
        return w * 2**len(comps)

    def dist(params):
        w = [weight(m,params) for m in masks]
        return [z/sum(w) for z in w]

    def expectation(f, law):
        return sum(a*b for a,b in zip(f,law))

    original = dist(r)
    x = [(m&1) for m in masks]
    y = [(m>>1)&1 for m in masks]
    ex = expectation(x,original)
    ey = expectation(y,original)
    def cov(f,g):
        return (expectation([a*b for a,b in zip(f,g)],original)
                -expectation(f,original)*expectation(g,original))
    best = p[0]*cov(x,y)/(p[1]*cov(x,x))
    need(0 < best < 1, "nontrivial optimum")

    def spin_mean(i,j):
        top = bottom = 0
        for s in product((-1,1),repeat=4):
            wt = prod(t if s[v]==s[u] else 1 for (v,u),t in zip(edges,r))
            top += wt*s[i]*s[j]
            bottom += wt
        return top/bottom

    g,h,k = spin_mean(0,1),spin_mean(0,2),spin_mean(1,2)
    need(ex == p[0]*(1+g)/2 and ey == p[1]*(1+h)/2, "FK marginal")
    need(best == p[0]**2*(k-g*h)/(4*ex*(1-ex)), "spin conversion")

    # Raise edge 1, tune edge 0 to preserve its exact marginal.
    raised = (r[0],2,r[2],r[3])
    mass = expectation(x,dist(raised))
    adjusted = 1 + (r[0]-1)*ex*(1-mass)/((1-ex)*mass)
    need(1 < adjusted < r[0], "finite tilt direction")
    balanced = dist((adjusted,)+raised[1:])
    need(expectation(x,balanced) == ex, "balanced tilt")
    def check_derivative(f, c):
        need(p[0]*cov(f,y) >= c*p[1]*cov(f,x), "exchange inequality")

    count = 0
    for code in range(1<<16):
        if any((code>>m)&1 and not (code>>(m|d))&1
               for m in masks for d in (1,2,4,8)):
            continue
        f = [(code>>m)&1 for m in masks]
        check_derivative(f,best)
        need(expectation(f,balanced) >= expectation(f,original), "finite dominance")
        count += 1
    need(count==168, "increasing event count")
    print("square: spin/FK identity, sharp coefficient",best,
          "balanced r0",adjusted,"increasing events",count)
    expect_failure("coefficient above optimum",lambda:check_derivative(x,best+Q(1,10**8)),
                   "exchange inequality")
    def bad_tilt():
        perturbed = dist(((adjusted+1)/2,)+raised[1:])
        need(expectation(x,perturbed) >= ex,"falling edge loses marginal")
    expect_failure("excess finite decrease",bad_tilt,"falling edge loses marginal")


def main():
    print("PC-627 | local derivative and anisotropic brick certificate")
    fk_sanity()
    check_geometry()
    check_small()
    verify_brick()
    print("PASS | exact finite checks only; no across-base-point universality verdict")


if __name__ == "__main__":
    main()
