#!/usr/bin/env python3
"""Exact finite checks for PC-007885. No external data or numerical libraries."""
from fractions import Fraction as Q
from math import comb


class FailedCheck(Exception):
    pass


def need(test, name):
    if not test:
        raise FailedCheck(name)


def eye(n):
    return [[Q(i == j) for j in range(n)] for i in range(n)]


def transpose(a):
    return list(map(list, zip(*a)))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def inner(a, b):
    return sum(dot(x, y) for x, y in zip(a, b))


def mul(a, b):
    cols = transpose(b)
    return [[dot(row, col) for col in cols] for row in a]


def scale(x, a):
    return [[x*t for t in row] for row in a]


def add(a, b):
    return [[x+y for x, y in zip(v, w)] for v, w in zip(a, b)]


def kron(a, b):
    return [[x*y for x in v for y in w] for v in a for w in b]


def block(a, b, c, d):
    return [x+y for x, y in zip(a+c, b+d)]


def inverse_det(a):
    n = len(a)
    rows = [v+w for v, w in zip(a, eye(n))]
    det = Q(1)
    for i in range(n):
        j = next(j for j in range(i, n) if rows[j][i])
        if j != i:
            rows[i], rows[j] = rows[j], rows[i]
            det = -det
        p = rows[i][i]
        det *= p
        rows[i] = [x/p for x in rows[i]]
        for j in range(n):
            if j != i:
                t = rows[j][i]
                rows[j] = [x-t*y for x, y in zip(rows[j], rows[i])]
    return [v[n:] for v in rows], det


I = eye(4)
Z = [[1, 0], [0, -1]]
X = [[0, 1], [1, 0]]
E = [[0, 1], [-1, 0]]
J = kron(eye(2), E)
# Gamma_j = i**phase_j times the following real signed permutation.
generators = [kron(Z, eye(2)), kron(scale(-1, E), X),
              kron(scale(-1, E), E), kron(scale(-1, E), Z)]
phases = [0, 1, 0, 1]
table = [[1, 4, 6, 4, 1], [1, -2, 0, 2, -1], [1, 0, -2, 0, 1],
         [1, 2, 0, -2, -1], [1, -4, 6, -4, 1]]
grades = [bin(i).count("1") for i in range(16)]
mult = [comb(4, r) for r in range(5)]


def algebra(mutation=""):
    gen = generators[:]
    if mutation == "pion":
        gen[3] = gen[1]
    jmat = I if mutation == "j" else J
    need(mul(jmat, jmat) == scale(-1, I), "Kramers square")
    for i, a in enumerate(gen):
        sign = (-1)**phases[i]
        need(mul(a, a) == scale(sign, I), "involutions")
        need(transpose(a) == scale(sign, a), "Hermiticity")
        need(mul(jmat, a) == scale(sign, mul(a, jmat)), "reality")
        for b in gen[:i]:
            need(mul(a, b) == scale(-1, mul(b, a)), "Clifford")
    basis = []
    for mask in range(16):
        b = I
        for i, a in enumerate(gen):
            if (mask >> i) & 1:
                b = mul(b, a)
        basis.append(b)
        f = mul(b, jmat)
        sign = -1 if grades[mask] in (0, 1, 4) else 1
        need(transpose(f) == scale(sign, f), "pair transpose")
    need(scale(-1, basis[15]) == kron(X, eye(2)), "volume element")
    for a in (basis[1], kron(X, eye(2))):
        # U=(1+i a)/sqrt(2). Split U J U^t into real and imaginary parts.
        need(mul(mul(a, jmat), transpose(a)) == jmat, "rotation real")
        need(mul(a, jmat) == mul(jmat, transpose(a)), "rotation imaginary")
    t = [row[:] for row in table]
    if mutation == "transform":
        t[1][3] *= -1
    for i, a in enumerate(basis):
        sums = [0]*5
        for j, b in enumerate(basis):
            need(inner(a, b) == 4*(i == j), "trace basis")
            prod = mul(a, b)
            sign = inner(prod, mul(b, a))/4
            need(abs(sign) == 1, "commutation sign")
            sums[grades[j]] += sign
        need(sums == t[grades[i]], "grade transform")
    need(mul(t, t) == scale(16, eye(5)), "inverse transform")
    for r in range(5):
        col = [Q(row[r], mult[r]) for row in t]
        d1, d4 = 1-col[1], 1-col[4]
        # Linear inequalities on the five rays imply them on the cone.
        need(abs(col[2]-col[3]) <= d1 and 0 <= d4 <= 4*d1, "spread")
        need(d4 == 2*(r % 2) and (d1 == 0) == (r == 0), "null test")
    return basis


def catalan_moment(k):
    if k % 2:
        return Q(0)
    j = k//2
    return Q(comb(2*j, j), (j+1)*4**j)


def quadrature(mutation=""):
    nodes = []
    for j in range(-4, 5):
        t = Q(j, 5)
        c, s = 2*t/(1+t*t), (1-t*t)/(1+t*t)
        need(c*c+s*s == 1, "unit rotor")
        nodes.append((c, s))
    v = [[c**i for c, s in nodes] for i in range(9)]
    moments = list(map(catalan_moment, range(9)))
    if mutation == "rotor":
        moments[4] = Q(1, 9)
    inv, _ = inverse_det(v)
    weights = [dot(row, moments) for row in inv]
    # Check by the integration-by-parts recurrence, independent of Catalans.
    actual = [dot(row, weights) for row in v]
    need(actual[0] == 1 and all(x == 0 for x in actual[1::2]), "Haar parity")
    for k in range(2, 9, 2):
        need((k+2)*actual[k] == (k-1)*actual[k-2], "Haar recurrence")
    return [(c, s, w) for (c, s), w in zip(nodes, weights)]


def two_slices(basis, quad, z, g, mutation=""):
    """Integrate two spins with the full squared determinant; no Fourier trick."""
    responses = [Q(0)]*5
    partition = Q(0)
    for c, s, weight in quad:
        r = generators[0]
        q = add(scale(c, r), scale(s, generators[2]))
        corner = z if mutation == "time" else -z
        m = block(add(I, scale(g, r)), scale(z, I), scale(corner, I),
                  add(I, scale(g, q)))
        green, det = inverse_det(m)
        need(mul(m, green) == eye(8), "matrix inverse")
        target = ((1-g*g)**2+2*z*z*(1+g*g*c)+z**4)**2
        need(det == target, "antiperiodic determinant")
        masses = [Q(0)]*5
        wick = [Q(0)]*5
        for x in (0, 4):
            for y in (0, 4):
                a = [row[y:y+4] for row in green[x:x+4]]
                for b, grade in zip(basis, grades):
                    masses[grade] += (inner(b, a)/4)**2 / 2
                    f = mul(b, J)
                    # Sum F_ij G_ik G_jl F_kl, directly in position space.
                    source = transpose(f) if mutation == "wick" else f
                    wick[grade] += inner(f, mul(mul(a, source), transpose(a)))/(8*mult[grade])
        for j in range(5):
            prediction = sum(Q(table[j][i], mult[i])*masses[i] for i in range(5))
            need(wick[j] == prediction, "direct Wick tensor")
            responses[j] += weight*det**2*wick[j]
        partition += weight*det**2
    need(partition > 0, "partition")
    c0, c1, c2, c3, c4 = [x/partition for x in responses]
    need(c0 > 0 and abs(c2-c3) <= c0-c1 and 0 <= c0-c4 <= 4*(c0-c1),
         "integrated spread")
    lhs = (c0-c4)/c0
    rhs = (1 if mutation == "eom" else 2)*g*g/(1+z*z+g*g)
    need(lhs == rhs, "kinetic sum rule")
    return (c0-c1)/c0, lhs


def projection(mutation=""):
    """Constant O(4) field, N=4, K=2I. One and two radial shells."""
    n, g, k = 4, Q(1, 2), Q(2)
    ratios = []
    for radii in ((1,), (1, 2)):
        # G = a I + b n_hat.Gamma, E[n_hat_i**2]=1/4
        raw = [k*k-(g*r)**2 for r in radii]
        probs = [x**(4*n) for x in raw]
        def avg(vals):
            return dot(probs, vals)/sum(probs)
        b = [-g*r/x for r, x in zip(radii, raw)]
        prop = avg([k/x for x in raw])
        meson = n*avg([r*r for r in radii])/4
        mixed = n*avg([u*r for u, r in zip(b, radii)])/4
        vertex = mixed/(prop**2*meson)
        bound = Q(2, n)*prop**4*4*meson*vertex**2
        if mutation == "vertex":
            bound *= n
        exact = 2*avg([u*u for u in b])
        need(0 < bound <= exact, "three-point bound")
        need((bound == exact) == (len(radii) == 1), "projection residual")
        ratios.append(bound/exact)
    return ratios


def pi_bounds():
    # Alternating atan series in Machin's identity, enclosed by adjacent sums.
    def arc(q):
        a = sum(Q((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(6))
        return a, a+Q(1, 13*q**13)
    lo, hi = arc(5)
    l2, h2 = arc(239)
    return 16*lo-4*h2, 16*hi-4*l2


def down(x, places=8):
    return format_fixed((x*10**places).__floor__(), places)


def up(x, places=8):
    return format_fixed((x*10**places).__ceil__(), places)


def format_fixed(i, places):
    return str(i//10**places)+"."+str(i % 10**places).zfill(places)


def certificate(mutation=""):
    pl, pu = pi_bounds()
    need(3 < pl < pu < Q(22, 7), "pi")
    m = 512
    g = Q(1, 2048 if mutation == "coupling" else 4096)
    kappa = Q(1, 8192)
    a = Q(1, 24)
    need(pl/m-(pu/m)**3/6 > Q(3, m) >= g/a, "thermal gap")
    zl, zh = Q(15, 16), Q(17, 16)
    for width, c, density in [(Q(1, 8), Q(13, 20), 1),
                               (Q(1, 4), Q(11, 12), 2)]:
        need(2*(max((1+width)/zl-1, 1-(1-width)/zh)+Q(1, 8)) <= c,
             "cosine enclosure")
        need(4 < density**2*(pl*zl)**2*(1-c*c), "DOS upper")
    need(2/(pu*zh) > Q(1, 2), "DOS lower")
    need(Q(7, 8)*4/pu**2 > Q(1, 3), "all frequencies")
    need(Q(7, 8)*(1-Q(1, 8)**2/12) > Q(3, 4), "small frequencies")
    need(19*pu/m < Q(1, 8) < 21*pl/m, "frequency count")

    def harmonic(j):
        return sum(Q(1, 2*i+1) for i in range(j))
    root_lo, root_hi = Q(12, 7), Q(7, 4)
    need(root_lo**2 < 3 < root_hi**2, "sqrt bounds")
    bp_lo = 16*harmonic(10)/(17*pu)
    bp_hi = 4*harmonic(10)/root_lo
    ball = 2*root_hi*harmonic(m//2)+4*(8-4)+16
    need(Q(3, 5) < bp_lo < bp_hi < 5 and ball < 46, "bubble bounds")
    s = 9
    need(s*s*bp_lo > ball and 3**2 > bp_hi, "window ratio")
    b = 8*kappa+8*a*a/(1-a)
    h = b+8*kappa+8*a*a/(1-a)**2
    d = (h+b)/3
    y = a*s*(1+2*d)/(1-a*a)
    e = 2*d+a*y
    u = 3*g
    need(h < Q(32, 1000) and d < Q(16, 1000), "curvature margin")
    need(y < Q(388, 1000) and e < Q(48, 1000), "resolvent margin")
    need(2*y < 1-e and u*y < 1, "maximizing rotation")
    lower = (1-e)**2/((1+u*y)**2+u*u*(1+e)**2)
    upper = (1+e)**2/(1-u*y)**2
    need(Q(9, 10) < lower < upper < Q(11, 10), "relative error")
    connected = 2/(1+(y/(1-e))**2)
    saturation = 1-(a*y/(1-e))**2
    wlow = ((1-e)**2-(a*y)**2)/(1+u*y)**4
    whigh = (1+e)**2/(1-u*y)**4
    need(a*a/(1-a*a) < 1 and 2*d < 1, "amputation")
    need(connected > Q(171, 100), "connected contrast")
    need(saturation > Q(9997, 10000), "projection saturation")
    need(Q(9, 10) < wlow < whigh < Q(11, 10), "dressed exchange")
    dlo, dhi = 2*g*g*Q(3, 5)*lower, 2*g*g*5*upper
    need(Q(64, 10**9) < dlo < dhi < Q(66, 10**8), "absolute splitting")

    need(7**2 > ball, "root bound")
    err = g*g*(7+1)*ball*(1+2*d)/(1-a*a)
    need(err < Q(1, 10000), "filling error")
    ratio = Q(527, 512)
    need(zh*Q(31, 32) >= ratio and zl*Q(33, 32)*ratio <= 1,
         "endpoint fugacities")
    need(sum(comb(m, j)*(ratio-1)**j for j in range(3)) > 109, "occupation")
    endpoint = Q(33, 64)*Q(109, 110)-Q(1, 10000)
    requested = Q(52 if mutation == "filling" else 51, 100)
    need(endpoint > requested, "filling coverage")
    return [
        "B_P in ["+down(bp_lo)+", "+up(bp_hi)+"], B <= "+up(ball),
        "h <= "+up(h)+", d <= "+up(d)+", e <= "+up(e)+", y <= "+up(y),
        "Delta/(2*g^2*B_P) in ["+down(lower)+", "+up(upper)+"]",
        "at |g|=1/4096, Delta in ["+down(dlo, 12)+", "+up(dhi, 12)+"]",
        "connected Delta in ["+down(connected)+", 2], C4^c/C0^c <= -"+down(connected-1),
        "fraction from dressed bound >= "+down(saturation),
        "mean dressed exchange/g^2 in ["+down(wlow)+", "+up(whigh)+"]",
        "|n-n_free| <= "+up(err)+", high filling and low vacancy >= "+down(endpoint)
    ]


def main():
    basis = algebra()
    print("PC-007885 | Partial Result | exact rational checks")
    print("PASS Clifford algebra, reality, rotations, 256 grade signs, spread cone")
    quad = quadrature()
    print("PASS S^3 quadrature through degree 8")
    for z, g in [(Q(1), Q(0)), (Q(1), Q(1, 2)), (Q(3, 2), Q(2, 3)),
                 (Q(5, 4), Q(-1, 3))]:
        r1, r4 = two_slices(basis, quad, z, g)
        print("PASS two slices  z=%s  g=%s  D1/C0=%s  D4/C0=%s" % (z, g, r1, r4))
    r1, r2 = projection()
    print("PASS dressed bound / D4  one shell=%s  two shells=%s" % (r1, r2))
    print("PASS thermodynamic example, outward rounding")
    for line in certificate():
        print("  "+line)
    tests = [
        (algebra, "pion", "Clifford"),
        (algebra, "j", "Kramers square"),
        (algebra, "transform", "grade transform"),
        (quadrature, "rotor", "Haar recurrence"),
        (projection, "vertex", "three-point bound"),
        (certificate, "coupling", "thermal gap"),
        (certificate, "filling", "filling coverage")
    ]
    def altered_pair(mutation):
        return two_slices(basis, quad, Q(1), Q(1, 2), mutation)
    tests += [(altered_pair, "time", "antiperiodic determinant"),
              (altered_pair, "wick", "direct Wick tensor"),
              (altered_pair, "eom", "kinetic sum rule")]
    for fn, change, reason in tests:
        try:
            fn(change)
        except FailedCheck as exc:
            if str(exc) != reason:
                raise
            print("REJECT %-10s %s" % (change, reason))
        else:
            raise FailedCheck("surviving mutation: "+change)
    print("PASS all finite checks and %d negative controls" % len(tests))
    print("Analytic proof and applicability to QCD require human review.")


if __name__ == "__main__":
    main()

