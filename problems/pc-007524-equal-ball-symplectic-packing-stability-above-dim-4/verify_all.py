"""Exact auxiliary checks for the argument in proof.md. Python standard library."""
from fractions import Fraction as F
from itertools import product
from math import factorial, gcd, isqrt


class Invalid(ValueError):
    pass


def need(value, label):
    if not value:
        raise Invalid(label)


def reject(label, expected, procedure):
    try:
        procedure()
    except Invalid as failure:
        need(str(failure) == expected, "unexpected rejection in " + label)
        print("REJECT  " + label + "  [" + expected + "]")
        return
    raise Invalid("bad certificate accepted in " + label)


# Sparse polynomials over Q, monomials are sorted tuples of variable names.
class P:
    def __init__(self, x):
        if isinstance(x, P):
            self.c = x.c
        elif isinstance(x, dict):
            self.c = {k: F(v) for k, v in x.items() if v}
        elif isinstance(x, str):
            self.c = {(x,): F(1)}
        else:
            need(isinstance(x, (int, F)), "inexact coefficient")
            self.c = {(): F(x)} if x else {}

    def __add__(self, other):
        out = self.c.copy()
        for k, v in P(other).c.items():
            out[k] = out.get(k, 0) + v
        return P(out)

    __radd__ = __add__

    def __neg__(self):
        return P({k: -v for k, v in self.c.items()})

    def __sub__(self, other):
        return self + (-P(other))

    def __rsub__(self, other):
        return P(other) - self

    def __mul__(self, other):
        out = {}
        for i, a in self.c.items():
            for j, b in P(other).c.items():
                k = tuple(sorted(i + j))
                out[k] = out.get(k, 0) + a*b
        return P(out)

    __rmul__ = __mul__

    def __eq__(self, other):
        return self.c == P(other).c

    def nonnegative_coefficients(self):
        return all(v >= 0 for v in self.c.values())


def linear(*terms):
    out = {}
    for coefficient, form in terms:
        for k, x in form.items():
            out[k] = out.get(k, P(0)) + P(coefficient)*x
    return {k: v for k, v in out.items() if v != 0}


def wedge(a, b):
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            if i == j:
                continue
            k = (min(i, j), max(i, j))
            term = x*y if i < j else -x*y
            out[k] = out.get(k, P(0)) + term
    return linear((1, out))


def basis(*names):
    return [{name: P(1)} for name in names]


def pullbacks(time_sign=1, shear_sign=-1, angle_scale=F(1, 3), radial_phase=0):
    # Formal first differentials. No need for dQ to be toric.
    dx, dy, du, dq, dt, ds = basis("x", "y", "u", "Q", "t", "s")
    a, b, c, d, vx, vy, lam = map(P, "a b c d vx vy lambda".split())
    x0 = linear((a, dx), (b, dy))
    y0 = linear((c, dx), (d, dy))
    # alpha is the fixed-time pullback of contraction by the velocity.
    alpha = linear((vx, y0), (-vy, x0))
    dA = linear((3, du))
    dT = linear((time_sign, dA), (-time_sign, dq))
    x1 = linear((1, x0), (vx, dT))
    y1 = linear((1, y0), (vy, dT))
    pulled = linear((1, wedge(x1, y1)), (1, wedge(dq, alpha)))
    wanted = linear((a*d-b*c, wedge(dx, dy)), (1, wedge(dA, alpha)))
    need(pulled == wanted, "variable-time cancellation")
    # The unrotated sector map is checked in the strip coordinates.
    need(3*angle_scale == 1, "sector Jacobian")
    xnew = linear((1, ds), (lam, dy))
    thetanew = linear((1, du), (shear_sign*lam, dt))
    post = linear((1, wedge(xnew, dt)), (1, wedge(dy, thetanew)))
    pre = linear((1, wedge(ds, dt)), (1, wedge(dy, du)))
    need(post == pre, "cut shear")
    # In the changing collar R=R(s,u,b); dA wedge alpha cannot contain du wedge db.
    db, theta = basis("b", "theta")
    rs, ru, rb = map(P, ("Rs", "Ru", "Rb"))
    dR = linear((rs, ds), (ru, du), (rb, db))
    lifted = linear((F(2, 3), theta), (radial_phase, dR))
    actual = linear((1, wedge(dR, theta)), (1, wedge(dA, lifted)))
    horizontal = linear((1, wedge(dR, theta)), (F(2, 3), wedge(dA, theta)))
    need(actual == horizontal, "horizontal collar primitive")


def cover(wind=(1, 1), sector=F(1, 3)):
    degree = 3
    cycles = (*wind, -sum(wind))
    need(gcd(degree, gcd(*wind)) == 1, "connected cover")
    boundary = sum(gcd(degree, w) for w in cycles)
    chi = degree*(1-len(wind))
    twice_genus = 2 - boundary - chi
    need(twice_genus == 2 and boundary == 3, "genus and ends")
    starts = [F(i, degree) for i in range(degree)] + [F(1)]
    need(all(x + sector <= y for x, y in zip(starts, starts[1:])),
         "disjoint open sectors")
    need(sector*degree == 1, "sector coverage")


def flow(threshold=9, slope=F(3, 4)):
    # Dot-product estimate in squared form.
    x, y, u, v, t = map(P, "x y u v t".split())
    cross = x*v-y*u
    dot = x*u+y*v
    need((x*x+y*y)*(u*u+v*v)-dot*dot == cross*cross, "planar Cauchy identity")
    # R=|z|/a=threshold+t, t>=0. Test the cleared bound over the entire ray.
    R = threshold + t
    need(threshold > 1 and (3*slope*(R-1)-2*R).nonnegative_coefficients(),
         "outer radial speed")
    need(F(2, 3) <= slope, "cutoff endpoint")
    # r/a = 1/(2+t), t>=0. (2a-r)-r in units of a/(2+t).
    numerator = 2*(2+t)-2
    need(numerator.nonnegative_coefficients() and numerator.c[()] > 0,
         "puncture repulsion")
    # Height slack = initial slack + roof excess + speed slack times time.
    H, start, excess, speed_gap, T = map(P, ("H", "s0", "excess", "gap", "T"))
    roof = H+slope*T+excess
    end = start+(slope-speed_gap)*T
    need(roof-end == H-start+excess+speed_gap*T, "sloping roof")


def interval_integral(lo, hi, lam):
    return (hi-lo) - lam*(hi*hi-lo*lo)*F(1, 2)


def side(lam):
    ymax = min(F(1), 1/lam)
    return interval_integral(F(0), ymax, lam)


def cut_constants(cap=F(1, 4)):
    low, high = F(3, 4), F(4, 3)
    need(low*high == 1 and 3*cap*high <= 1 and 3*cap <= 1, "simplex budget")
    need(side(low) == F(5, 8) and side(high) == F(3, 8), "endpoint volumes")
    gap = side(low)-side(high)
    # For n>=2 this normalized ratio decreases by cap/(n+1) at each step.
    need(cap*cap/2 < gap and 0 < cap < 1, "prefix gap")
    t = P("t")
    # side(lambda) = 1-lambda/2 below 1 and 1/(2 lambda) above.
    need(2*(1-t*F(1, 2))+t == 2, "swapped volumes")
    # Prefix splitting after the crossing. Verify both choices for the min.
    S, e, slack = map(P, ("prefix", "step", "slack"))
    mid = S+e*F(1, 2)
    need(mid-S == e*F(1, 2), "first margin")
    need(S+e+slack-mid == e*F(1, 2)+slack, "second margin")


def rearrange_box():
    # F is the gauge minus 1 for (1,2)^3. The 1D min-max is attained
    # by centering the two endpoints about 3/2 for 0<=h<=3.
    h, offset = P("h"), P("offset")
    left = F(3, 2)-h*F(1, 2)+offset
    right = left+h
    need(3-2*left == h-2*offset and 2*right-3 == h+2*offset,
         "centered interval optimum")
    # Independent affine roof integration after the three compressions.
    U, lam = P("U"), P("lambda")
    need(3*U-9*lam*U*U*F(1, 2) == interval_integral(P(0), 3*U, lam),
         "cover volume identity")


def cube_check(aux=F(4999, 20000), tau=F(999, 1000), change=0):
    # 384 almost-full balls. Neither assigned fraction is 1/2.
    k, c = 384, F(2499, 10000)
    lam = F(192, 145)
    eps = F(1, 100000)
    eta = F(1, 10**8)
    need(0 < c < aux <= F(1, 4), "auxiliary enlargement")
    need(c < F(9999, 10000)/4, "contained closed cube")
    result = []
    for slope, count in ((lam, 145+change), (1/lam, 239-change)):
        need(F(3, 4) <= slope <= F(4, 3), "slope range")
        need(side(slope) == F(count, k), "cut assignment")
        U = (1-eps)*min(F(1), 1/slope)/3
        B = 1-eps
        need(0 < tau < 1 and aux < tau*min(U, B), "outer collar")
        need(3*U+eta < 1 and 1-slope*(3*U+eta)-eta > 0, "smooth height")
        area = B*interval_integral(0, 3*U, slope)
        cost = count*aux**3/factorial(3)
        gap = area-cost
        need(gap > 0, "positive mean")
        smooth_loss = 3*(slope+1)*eta*U*B
        need(gap > smooth_loss, "height approximation budget")
        result.append(gap)
    need(k*c**3/6 < 1, "strict total volume")
    return k*c**3/6, result


def det(a, b, c):
    return sum(a[j]*(b[(j+1)%3]*c[(j+2)%3]-b[(j+2)%3]*c[(j+1)%3])
               for j in range(3))


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def orient(tet):
    return det(*(sub(p, tet[0]) for p in tet[1:]))


def bary(tet, pt):
    d = orient(tet)
    need(d != 0, "nondegenerate tetrahedron")
    return tuple(orient(tet[:i]+(pt,)+tet[i+1:])/d for i in range(4))


def blend(tet, weights):
    return tuple(sum(w*p[j] for p, w in zip(tet, weights)) for j in range(3))


def cube_inside(tet, center, side_length):
    for signs in product((-1, 1), repeat=3):
        corner = tuple(x+sign*side_length/2 for x, sign in zip(center, signs))
        need(min(bary(tet, corner)) > 0, "fixed interior cube")


def bipyramid(delta=F(1, 200), shift=F(0)):
    # Two tetrahedra with a shared horizontal facet, translated to the
    # positive octant after the calculation. The midpoint of the two tips
    # lies strictly outside the shared triangle.
    O = (F(0),)*3
    X, Y = (F(3, 4), F(0), F(0)), (F(0), F(2, 3), F(0))
    tets = [(O, X, Y, (-F(3, 4), F(0), F(sign))) for sign in (1, -1)]
    vols = [abs(orient(tet))/6 for tet in tets]
    need(vols == [F(1, 12)]*2, "two simplex volumes")
    V = sum(vols)
    old = [(F(1, 14), F(1, 7), F(sign, 7)) for sign in (1, -1)]
    v = []
    for i, tet in enumerate(tets):
        weights = bary(tet, old[i])
        need(min(weights) > 0 and sum(weights) == 1, "apex interior")
        # Squared distances via the squared norms of barycentric gradients.
        base = bary(tet, O)
        unit = [tuple(F(j == k) for j in range(3)) for k in range(3)]
        gradients = [sub(bary(tet, e), base) for e in unit]
        for j in range(4):
            norm2 = sum(g[j]**2 for g in gradients)
            need(weights[j]**2 == norm2/49, "incenter distances")
        v.extend(w*vols[i] for w in weights[:3])
    v.append(V-sum(v))
    # Use compressed counts to test the prefix rule without materializing
    # hundreds of millions of balls.
    count = 999999937
    cap = F(1, 1000)
    single = cap**3/6
    need(V/2 < count*single < V, "dummy-free allocation")
    prefixes = [0]
    for i in range(1, len(v)+1):
        prefixes.append((sum(v[:i])*count)//V)
    need(prefixes[-1] == count, "prefix conservation")
    groups = [b-a for a, b in zip(prefixes, prefixes[1:])]
    target = [V*g/count for g in groups]
    need(all(abs(a-b) < V/count for a, b in zip(target, v)), "rounding")
    need(any(a != b for a, b in zip(v, target)), "nontrivial transfer")
    # The star centered at the shared facet is a spanning tree.
    target[0] += shift
    target[-1] -= shift
    tips = []
    residual = F(0)
    for i, tet in enumerate(tets):
        w = tuple(a/vols[i] for a in target[3*i:3*i+3])
        weights = w+(1-sum(w),)
        need(min(weights) > 0, "transfer positivity")
        apex = blend(tet, weights)
        tips.append(apex)
        for j in range(4):
            before = tet[:j]+(old[i],)+tet[j+1:]
            after = tet[:j]+(apex,)+tet[j+1:]
            volume = abs(orient(after))/6
            need(volume == weights[j]*vols[i], "cone volume")
            if j == 3:
                residual += volume
            center = blend(before, [F(1, 4)]*4)
            cube_inside(before, center, delta)
            cube_inside(after, center, delta)
    need(residual == target[-1], "shared cell volume")
    t = tips[0][2]/(tips[0][2]-tips[1][2])
    point = blend(tips, (1-t, t))
    need(0 < t < 1 and point[2] == 0 and min(bary(tets[0], point)[:3]) > 0,
         "convex crossing")
    need(cap < delta/4 and all(0 < g*single < a for g, a in zip(groups, target)),
         "cell packing strictness")
    return groups


def sqrt_bracket(x, denominator=10**12):
    need(x > 0, "positive radicand")
    a = isqrt((x.numerator*denominator**2)//x.denominator)
    lo, hi = F(a, denominator), F(a+1, denominator)
    need(0 < lo <= hi and lo*lo <= x < hi*hi, "sqrt enclosure")
    return lo, hi


def product_example(extra=0, width=5):
    # Section 7 with p=3/2, n=3. Fix t=1/64, so t^beta=1/4.
    V, t, beta_power = F(2), F(1, 64), F(1, 4)
    k = 12*64**3
    X = F(15)
    need(k*t**3 == 6*V and t == beta_power**3 and (X+1)**3*t**2 == 1,
         "power tail parameters")
    d = width*t
    need(4*t < d < 1, "two wide directions")
    J = X//d
    W = V*(1-beta_power)-2*d-J*V/k
    v = W/k
    need(0 < v < t**3/6, "product ball volume")
    total_low, total_high, count = F(0), F(0), 0
    for j in range(1, J+1):
        x = 1+j*d
        # f(jd)=1/sqrt(x^3). The thin width passes even at equality.
        need(x**3*t**2 <= 1, "thin coordinate width")
        lower, upper = sqrt_bracket(x**3)
        box_min, box_max = d/upper, d/lower
        total_low += box_min
        total_high += box_max
        ratio = box_min/v
        slots = (ratio.numerator-1)//ratio.denominator + extra
        need(0 <= slots*v < box_min and box_min <= (slots+1)*v,
             "strict box budget")
        count += slots
    need(V*(1-beta_power)-2*d <= total_low <= total_high <= V*(1-beta_power),
         "right sum enclosure")
    need(count >= k, "product slot count")
    # (9) for a near-full hypothetical packing: c=1/64, fraction
    # rho=(k-1)/k uses k-1 balls. At D=9, tail = 1/sqrt(16+9).
    rho = F(k-1, k)
    tail = F(1, 5)
    need(tail**2*(X+1+9) == 1 and (k-1)*t**3 == 6*rho*V, "tail fraction")
    bound = (tail-1+rho)*(k-1)/rho
    least = -(-bound.numerator//bound.denominator)
    need(1-rho+rho*(least-1)/(k-1) < tail <= 1-rho+rho*least/(k-1),
         "long image count")
    return J, count, k, least


def main():
    print("PC-7524 | Partial Result | exact auxiliary certificates")
    cover()
    flow()
    print("PASS    degree 3, genus 1, 3 ends; exterior speed <= 3/4")
    pullbacks()
    print("PASS    polynomial two-forms: time shift, sector, collar, cut shear")
    cut_constants()
    rearrange_box()
    print("PASS    cube cut [3/8, 5/8]; simplex bound L/4; volume identity")
    volume, gaps = cube_check()
    print("PASS    384 balls, occupied volume " + str(volume))
    print("        auxiliary volume gaps " + " and ".join(map(str, gaps)))
    groups = bipyramid()
    print("PASS    nonconvex example, exact cell counts " + ", ".join(map(str, groups)))
    boxes, count, k, least = product_example()
    print(f"PASS    p=3/2 product, {boxes} boxes, {count} certified slots for {k} balls")
    print(f"        at capacity 1/64 with {k-1} balls, span > 9 required for >= {least} images")
    controls = [
        ("one extra slot per slab", "strict box budget", lambda: product_example(extra=1)),
        ("missing wide direction", "two wide directions", lambda: product_example(width=3)),
        ("opposite winding", "genus and ends", lambda: cover((1, -1))),
        ("overlapping sectors", "disjoint open sectors", lambda: cover(sector=F(2, 5))),
        ("early exterior bound", "outer radial speed", lambda: flow(8)),
        ("backward time", "variable-time cancellation", lambda: pullbacks(time_sign=-1)),
        ("wrong angle dilation", "sector Jacobian", lambda: pullbacks(angle_scale=F(1, 2))),
        ("wrong shear sign", "cut shear", lambda: pullbacks(shear_sign=1)),
        ("phase depends on radius", "horizontal collar primitive",
         lambda: pullbacks(radial_phase=1)),
        ("inflated capacity", "simplex budget", lambda: cut_constants(F(13, 50))),
        ("no volume slack", "positive mean", lambda: cube_check(aux=F(1, 4))),
        ("collar too broad", "outer collar", lambda: cube_check(tau=F(9, 10))),
        ("misassigned ball", "cut assignment", lambda: cube_check(change=1)),
        ("excessive facet transfer", "transfer positivity",
         lambda: bipyramid(shift=F(1, 12))),
        ("oversized witness cube", "fixed interior cube", lambda: bipyramid(delta=F(1, 5))),
    ]
    for args in controls:
        reject(*args)
    print("PASS    " + str(len(controls)) + " negative controls rejected for the specified reasons")
    print("Scope: algebra and finite examples. The geometric proof requires expert review.")


if __name__ == "__main__":
    main()
