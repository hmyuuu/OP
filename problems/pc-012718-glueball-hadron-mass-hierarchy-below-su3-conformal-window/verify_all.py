"""Finite certificates for PC-12718. Standard library, no I/O except stdout."""
from fractions import Fraction as F
from math import prod


class Rejection(Exception):
    pass


def require(ok, reason):
    if not ok:
        raise Rejection(reason)


def decimal(x, digits, up=False):
    # Directed rounding of a rational, including for negative x.
    x = F(x)
    scale = 10 ** digits
    k = -((-x * scale) // 1) if up else (x * scale) // 1
    return ("-" if k < 0 else "") + str(abs(k) // scale) + "." + str(
        abs(k) % scale).zfill(digits)


def box_string(pair, digits=8):
    return "[" + decimal(pair[0], digits) + ", " + decimal(pair[1], digits, True) + "]"


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def row_times(row, matrix):
    return tuple(dot(row, c) for c in zip(*matrix))


def flavor(n, fault):
    d = n*n - 1
    dim = (1, d, d, F(n*n*(n+1)*(n-3), 4), F(d*(n*n-4), 2),
           F(n*n*(n-1)*(n+3), 4))
    h = (n, F(n, 2), F(n, 2), 1, 0, -1)
    b = (d-1, -1, 1, -1, 1, -1)
    require(sum(dim) == d*d and min(dim) > 0, "dimensions")
    dh, db = [tuple(i*j for i, j in zip(dim, v)) for v in (h, b)]
    hh, hb, bb = dot(h, dh), dot(h, db), dot(b, db)
    det = hh*bb - hb*hb
    require(det > 0 and hh == n*n*d and hb == 2*n*d, "Gram matrix")
    C = [tuple(F(i == j) - 2*((h[i]*bb-b[i]*hb)*dh[j]
                              + (b[i]*hh-h[i]*hb)*db[j])/det
               for j in range(6)) for i in range(6)]
    I = [tuple(F(i == j) for j in range(6)) for i in range(6)]
    require([row_times(row, C) for row in C] == I, "crossing involution")
    X = (F(1, d), F(1, n+2), F(1, n), F(n-3, 4*(n-1)), F(n-2, 2*n),
         F(n*n+n+2, 4*(n+1)*(n+2)))
    require(C[5] == X, "crossed X row")
    e1 = (1, 0, 0, F(d-1-n, 2), F(0), F(d-1+n, 2))
    e2 = tuple(d*(x+i) for x, i in zip(X, I[5]))
    o = tuple(F(u+v, n+d-1) for u, v in zip(dh, db))
    if fault == "crossing":
        o = o[:5]+(-o[5],)
    require(row_times(o, C) == tuple(-z for z in o), "odd crossing")
    require(o[0] == 1 and min(o[:-1]) == o[3] == 0 and
            -o[5] == F(n*n*(n+3), 2*(n+2)), "odd penalty")
    l = (n*n, F(n*n, 4), F(n*n, 4 if fault == "spin" else 12), 1, 0, 1)
    for e in e1, e2:
        require(e[0] == 1 and min(e) >= 0 and row_times(e, C) == e, "even row")
        require(dot(e, l) == 2*d+(F(n*n, 4)-1)*e[1]+(F(n*n, 12)+1)*e[2]+e[4],
                "Goldstone cost")
    return dot(e1, l), dot(e2, l), -o[-1]


def poly_mul(a, b):
    out = [F(0)]*(len(a)+len(b)-1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            out[i+j] += u*v
    return out


def check_numerator(nodes, coeff, numerator, reason):
    require(len(set(nodes)) == len(nodes) and min(nodes) > 0, "nodes")
    out = [F(0)]*len(nodes)
    for j, c in enumerate(coeff):
        term = [c]
        for i, a in enumerate(nodes):
            if i != j:
                term = poly_mul(term, [a, 1])
        out = [u+v for u, v in zip(out, term)]
    require(sum(coeff) == 0 and out == numerator+[0]*(len(nodes)-len(numerator)), reason)


def kernel(nodes, w):
    return w**(len(nodes)//2)*prod((1+a)/(w+a) for a in nodes)


def window(m, fault):
    qs = [F(9)]+[F(j, j-1) for j in range(2, m+1)]
    nodes = qs + [1/q for q in qs]
    fac = prod(1+a for a in nodes)
    coeff = [(-a)**m*fac/prod(b-a for b in nodes if b != a) for a in nodes]
    if fault == "window":
        coeff[0], coeff[1] = coeff[1], coeff[0]
    check_numerator(nodes, coeff, [0]*m+[fac], "window polynomial")
    for q in qs:
        diff = poly_mul([q, 1], [1/q, 1])
        diff[1] -= (1+q)*(1+1/q)
        require(diff == [1, -2, 1], "window contraction")
    # Check both cut kernels by using the two denominators of (2)
    # at z=i*sqrt(a) and reducing to real coefficients.
    for t in (F(1, 3), F(1), F(7, 4)):
        w = t*t
        even = sum(c*2*t/(2*w*(w+a)) for a, c in zip(nodes, coeff))
        odd = sum(-c*a/(w*(w+a)) for a, c in zip(nodes, coeff))
        require(t*even == odd == kernel(nodes, w), "subtracted kernels")
    return nodes, coeff


def atan_inv(d, n=27):
    # Alternating series, first omitted term bounds the remainder.
    s = sum(F((-1)**i, (2*i+1)*d**(2*i+1)) for i in range(n))
    t = s + F((-1)**n, (2*n+1)*d**(2*n+1))
    return min(s, t), max(s, t)


def pi_bounds():
    # Machin identity: tan(4 atan(1/5) - atan(1/239)) = 1.
    u = F(1, 5)
    for _ in range(2):
        u = 2*u/(1-u*u)
    require((u-F(1, 239))/(1+u/239) == 1, "Machin tangent")
    a, b = atan_inv(5), atan_inv(239)
    lo, hi = 16*a[0]-4*b[1], 16*a[1]-4*b[0]
    require(3 < lo <= hi < F(22, 7) and hi-lo < F(1, 10**32), "pi bounds")
    return lo, hi


def log_bounds(a):
    # log(a) = 2 atanh((a-1)/(a+1)), bounded by a geometric tail.
    if a < 1:
        lo, hi = log_bounds(1/a)
        return -hi, -lo
    z = (a-1)/(a+1)
    n = 160
    low = sum(2*z**(2*i+1)/(2*i+1) for i in range(n))
    return low, low+2*z**(2*n+1)/((2*n+1)*(1-z*z))


def design(nodes, coeff, costs, fault):
    require(coeff == [F(-3645, 476), F(1200, 119), F(45, 476), F(-300, 119)],
            "four-node coefficients")
    lo = hi = F(0)
    for a, c in zip(nodes, coeff):
        z = [-c*u for u in log_bounds(a)]
        lo += min(z)
        hi += max(z)
    require(F("8.29595") < lo <= hi < F("8.29596") and hi-lo < F(1, 10**26),
            "log integral")
    pi = pi_bounds()
    g, radius, k = F(1, 1000), F(1, 20), 12
    q = g/radius
    center = 1-g*g/4
    top, bottom = center+radius, center-radius
    arc_bound = 3 if fault == "arc" else 2
    bracket = (1+q)**(-k)-arc_bound*F(1, 2)**(k//2)/(1-q)
    require(0 < q < 1 and bottom > 0 and bracket > F("0.7566"), "arc attenuation")
    kmin = min(kernel(nodes, t*t) for t in (bottom, top))
    mult = 1 if fault == "multiplicity" else 5
    P = tuple(32*b*b*mult*g*kmin*bracket**2 for b in pi)
    L = tuple(b/top for b in P)
    require(P[0] > F("0.9010") and L[0] > F("0.8581"), "tensor area")
    result = ["J2 = "+box_string((lo, hi)), "P = "+box_string(P),
              "P/a_plus = "+box_string(L)]
    for label, cost, low, high, tol in [
            ("e_*", costs[0], "0.3249", "0.3250", "0.026"),
            ("e_X", costs[1], "0.7581", "0.7582", "0.0049")]:
        profile = (cost*lo/(1024*pi[1]), cost*hi/(1024*pi[0]))
        require(F(low) < profile[0] <= profile[1] < F(high), "profile")
        err = F(tol) + (F("0.01") if fault == "precision" else 0)
        worst = profile[1]+err*sum(map(abs, coeff))
        require(worst < L[0], "finite error margin")
        result.append(label+" profile = "+box_string(profile)+
                      ", including errors <= "+decimal(worst, 8, True))
    return result


def multiply(a, b):
    return tuple(row_times(r, b) for r in a)


def transpose(a):
    return tuple(zip(*a))


def cluster(fault):
    # Set R=1, u=(z-Xc)/i. Imaginary displacements become real.
    # S=B3 B2 B1, with two coincident zeros and noncommuting projections.
    vectors = [(1, 0), (1, 0), (F(3, 5), F(4, 5))]
    P = [tuple(tuple(a*b for b in v) for a in v) for v in vectors]
    heights = [F(1, 20000), F(1, 20000), F(1, 10000)]
    identity = ((F(1), F(0)), (F(0), F(1)))
    require(multiply(P[0], P[2]) != multiply(P[2], P[0]), "noncommuting example")
    require(all(multiply(p, p) == p == transpose(p) for p in P), "projections")

    def factor(j, u, inverse=False):
        a = heights[j]
        scale = 2*a/(u-a) if inverse else -2*a/(u+a)
        return tuple(tuple(identity[r][s]+scale*P[j][r][s]
                           for s in range(2)) for r in range(2))

    def product_at(u, first=0, inverse=False):
        result = identity
        for j in range(first, 3):
            f = factor(j, u, inverse)
            if inverse and fault == "order":
                result = multiply(f, result)
            else:
                result = multiply(result, f) if inverse else multiply(f, result)
        return result

    for j, a in enumerate(heights):
        for row in product_at(a, j):
            require(dot(row, vectors[j]) == 0, "successive null vectors")
    # Entry numerators after clearing the common denominators are
    # degree <=6, so seven regular evaluations prove these identities.
    for u in map(F, range(1, 8)):
        S, inverse = product_at(u), product_at(u, inverse=True)
        require(multiply(S, inverse) == identity, "division order")
        require(transpose(product_at(-u)) == inverse, "reflected unitarity")
        for j in range(3):
            require(multiply(product_at(u, j), factor(j, u, True))
                    == product_at(u, j+1), "zero removal")
    # Recover 1/u coefficient of (S^-1)11 with interpolation: the
    # numerator after subtracting one is a polynomial of degree <= 2.
    vals = []
    for u in map(F, (1, 2, 3)):
        vals.append((product_at(u, inverse=True)[0][0]-1)*prod(u-y for y in heights))
    Y = sum(a*p[0][0] for p, a in zip(P, heights))
    tau, delta, eps = sum(heights), max(heights), F(1, 200)
    if fault == "projection":
        Y = tau
    require((vals[0]-2*vals[1]+vals[2])/2 == 2*Y and Y/tau == F(17, 25),
            "projected area")
    require(delta+2*tau < eps < 1, "cluster contour")
    a = eps*((1-eps)**(-12)-1)/(eps-delta-2*tau)
    b = 2*tau/(64*Y*(1-delta-2*tau))
    require(a+b < 1 and (1-a-b)**2 > F("0.78346"), "cluster lower bound")
    return "cluster area / (pi Y0) >= "+decimal((1-a-b)**2, 8)


def lattice(fault):
    # Integer lattice masses in units of 10^-5. Add the asymmetric
    # systematic to the statistical half-width on its indicated side.
    p = (13950-56, 13950+56)
    sig = (11200-1700-3300, 11200+1700)
    rho = (22250-240, 22250+240)
    baryon = (32020-220, 32020+220)
    if fault == "scalar":
        sig = (sig[0], 21000)
    require(sig[1]**2 < 2*p[0]**2 and 2*p[1]**2 < rho[0]**2
            and rho[1] < 2*p[0], "mass ordering")
    out = []
    for label, center, mass, rounded, endpoints in [
            ("sigma/rho", 22250, rho, "0.50337", "[0.27567, 0.58610]"),
            ("sigma/N", 32020, baryon, "0.34978", "[0.19230, 0.40567]")]:
        ratio = F(11200, center)
        box = (F(sig[0], mass[1]), F(sig[1], mass[0]))
        require(abs(ratio-F(rounded)) < F(1, 200000) and
                box_string(box, 5) == endpoints, "mass ratios")
        out.append(label+" = "+box_string((ratio, ratio))+", box "+box_string(box))
    onset = (2*F(sig[0]**2, p[1]**2)-1, 2*F(sig[1]**2, p[0]**2)-1)
    central = 2*F(11200**2, 13950**2)-1
    require(onset[0] < 0 < central < onset[1] < 1 and
            F("0.289") < central < F("0.2895"), "interior cut")
    out.append("two-scalar onset = "+box_string((central, central))+
               ", box "+box_string(onset))
    nodes = list(map(F, (2, 3, 4, 5)))
    coeff = list(map(F, (116, -702, 1176, -590)))
    if fault == "massive":
        coeff = [-c for c in coeff]
    check_numerator(nodes, coeff, [0, -108, 120, 0], "massive numerator")
    require(sum(c/a for a, c in zip(nodes, coeff)) == 0, "massive subtraction")
    require(120*(1+F(9, 10))/prod(a-1 for a in nodes) == F(19, 2),
            "interior correction")

    def Q(w):
        return 120*w*(w-F(9, 10))/prod(w+a for a in nodes)

    for label, mass, tb, wb, bound in [
            ("sigma", sig, (-91, -56), (32, 82), F(640000000, 57290504817)),
            ("rho", rho, (23, 32), (5, 10), F(50000, 453747))]:
        tl = F(mass[0]**2, 2*p[1]**2)-1
        th = F(mass[1]**2, 2*p[0]**2)-1
        wl, wh = sorted((tl*tl, th*th))
        require(tb[0] < 100*tl < 100*th < tb[1] and tl*th > 0
                and wb[0] < 100*wl < 100*wh < wb[1], "pole intervals")
        l, u, v = F(wb[0], 100), F(wb[1], 100), F(max(map(abs, tb)), 100)
        floor = 120*l*(F(9, 10)-u)/(v*prod(u+a for a in nodes))
        require(floor == bound > 0, "massive residue bound")
        for t in tl, th:
            # Pair evaluated at the four imaginary arguments, normalized by pi.
            lhs = -sum(c*t/(a*(t*t+a)) for a, c in zip(nodes, coeff))
            require(lhs == Q(t*t)/t and (lhs if t < 0 else -lhs) >= bound,
                    "pole-pair kernel")
        out.append("t_"+label+" in "+box_string((tl, th))+", square in "+box_string((wl, wh)))
    return out


def certificates(fault=None):
    costs = flavor(8, fault)
    require(costs == (126, 294, F(176, 5)), "eight flavor constants")
    for n in range(4, 17):
        flavor(n, fault)
    pairs = [window(m, fault) for m in range(2, 9)]
    out = ["PASS exact crossing and costs n=4..16, n=8 costs 126, 294, penalty 176/5",
           "PASS rational window identities m=2..8 and both cut kernels"]
    out.extend(design(*pairs[0], costs, fault))
    out.append(cluster(fault))
    out.extend(lattice(fault))
    out.append("PASS massive sign window and both residue coefficients")
    return out


def main():
    print("PC-12718 | finite certificates | directed decimal enclosures")
    for line in certificates():
        print(line)
    mutations = [
        ("crossing", "odd crossing"),
        ("spin", "Goldstone cost"),
        ("window", "window polynomial"),
        ("arc", "arc attenuation"),
        ("multiplicity", "tensor area"),
        ("precision", "finite error margin"),
        ("order", "division order"),
        ("projection", "projected area"),
        ("scalar", "mass ordering"),
        ("massive", "massive numerator"),
    ]
    for change, expected in mutations:
        try:
            certificates(change)
        except Rejection as exc:
            require(str(exc) == expected, "unexpected failure: "+change)
            print("REJECT "+change+" | "+expected)
        else:
            raise RuntimeError("mutation survived: "+change)
    print("PASS all finite checks and "+str(len(mutations))+" negative controls")


if __name__ == "__main__":
    main()
