"""Finite certificates for the random-wave screen construction. Python 3.9+."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial, isqrt


class Mismatch(Exception):
    pass


def require(ok, detail):
    if not ok:
        raise Mismatch(detail)


def transpose(a):
    return list(zip(*a))


def mul(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in transpose(b)]
            for row in a]


def diag(d):
    return [[x if i == j else 0 for j in range(len(d))]
            for i, x in enumerate(d)]


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def prod(xs):
    out = 1
    for v in xs:
        out *= v
    return out


def registers(mut):
    # Scalar Rademacher moments are falling-factorial polynomials.
    # DP assigns labelled slots among the registers, forcing even occupancy.
    counts = [1] + [0]*12
    first = [0]*13
    for r in range(1, 8):
        counts = [sum(comb(n, j)*counts[n-j] for j in range(0, n+1, 2))
                  for n in range(13)]
        direct = [sum(sum(bits)**n for bits in product((-1, 1), repeat=r))
                  for n in range(13)]
        require(all(c*2**r == d for c, d in zip(counts, direct)), "bit moments")
        for n in range(1, 7):
            if n == r:
                # Term with n distinct active bits, by inclusion-exclusion.
                first[n] = sum((-1)**(n-i)*comb(n, i) *
                               Q(sum(sum(z)**(2*n) for z in product((-1, 1), repeat=i)),
                                 2**i) for i in range(n+1))
    for n in range(1, 7):
        wick = prod(range(1, 2*n, 2)) + int(mut == "extra Wick pair" and n == 3)
        require(first[n] == factorial(n)*wick, "leading Wick coefficient")
    return "bit moments through degree 12 and six Gaussian leading coefficients"


def matrix_tests(mut):
    # A finite, rational, noncommuting analogue. Two independent modes per
    # species. Direct sums over the bit states equal the full identity trace.
    h = [[Q(v, 2) for v in row] for row in
         ((1, 1, 1), (1, -1, 1), (1, 1, -1), (1, -1, -1))]
    require(mul(transpose(h), h) == diag([1]*3), "frame")
    waves = (((2, -1), (3, 1), (-1, 2), (1, 4)),
             ((-1, 3), (2, -2), (4, 1), (3, 2)),
             ((4, 1), (2, 5), (3, -2), (-1, 3)))
    cov = [mul(v, transpose(v)) for v in waves]
    weights = [(1, 2, 3), (4, 1, -1), (2, 3, 5),
               (-3, 2, 1), (1, -4, 2), (5, 2, 1)]
    tests = [diag(d) for d in weights]
    kernels = [mul(mul(h, t), transpose(h)) for t in tests]
    vals = {}
    for word in ("AA", "AABB", "ABBA", "ABAB", "ABCCBA"):
        n, labels = len(word), sorted(set(word))
        body = 0
        for signs in product((-1, 1), repeat=2*len(labels)):
            ops = {}
            for j, name in enumerate(labels):
                v = [a*signs[2*j] + b*signs[2*j+1] for a, b in waves[j]]
                ops[name] = mul(transpose(h), mul(diag(v), h))
            out = diag([1]*3)
            for i, name in enumerate(word):
                out = mul(mul(out, ops[name]), tests[i])
            body += trace(out)
        direct = Q(body, 3 * 4**len(labels))
        topology = "ABBA" if mut == "uncross OTOC" and word == "ABAB" else word
        pairs = [(topology.index(a), topology.rindex(a)) for a in labels]
        graph = 0
        for pos in product(range(4), repeat=n):
            edges = prod(kernels[i][pos[i]][pos[(i+1) % n]] for i in range(n))
            graph += edges * prod(cov[k][pos[i]][pos[j]]
                                  for k, (i, j) in enumerate(pairs))
        denom = 4 if mut == "position dimension" else 3
        require(direct == Q(graph, denom), "matrix trace vs " + word)
        vals[word] = direct
    require(vals["ABAB"] != vals["ABBA"], "degenerate test")
    return "five matrix traces, including ABAB = " + str(vals["ABAB"])


def fusion(mut):
    # x,y,z stand for exp(pi*k), exp(pi*m), exp(pi*l). Work with k*m*l*N.
    def tanh(t):
        return (t-1)/(t+1)

    def sinh(t):
        return (t-1/t)/2

    samples = tuple(map(Q, (2, 3, 5, 11))) + (Q(9, 8),)
    for x, y, z in product(samples, repeat=3):
        sine = (tanh(x*y/z)+tanh(x*z/y)+tanh(y*z/x)
                + (1 if mut == "sine sum sign" else -1)*tanh(x*y*z))/2
        # The square root of the product of the four exponential arguments is x^2.
        coshes = prod(1+x*y**i*z**j for i, j in product((-1, 1), repeat=2))/(16*x*x)
        gamma = sinh(x)*sinh(y)*sinh(z)/(2*coshes)
        require(sine == gamma > 0, "fusion density")
    for y, d in product(samples, (Q(1, 5), Q(1), Q(4, 3))):
        # z = x*d; take highest powers of x in both formulas, stripping m.
        jump = (tanh(y*d)-tanh(d/y))/4
        denominator = (1+y/d)*(1+1/(y*d))
        lead = sinh(y)/(d*denominator)
        require(jump == lead, "heavy jump")
    return "125 fusion triples and 15 heavy jump limits"


def gauges(mut):
    # Pairs denote exact Laurent monomials coefficient * pi**degree.
    def times(*args):
        return prod(a[0] for a in args), sum(a[1] for a in args)

    def power(a, n):
        return a[0]**n, n*a[1]

    split, vertex, radial = (Q(1), -1), (Q(1, 2), -1), (Q(1, 2), -1)
    haar = times(radial, power(split, -3), power(vertex, -2))
    require(haar == (2, 4), "triple gauge")
    tetra = times(haar, power(split, 6), power(vertex, 4))
    c = (Q(1, 2), -4) if mut != "bare 6j measure" else (Q(1), 0)
    require(tetra == times(c, radial, radial), "stripped crossing kernel")
    field2 = times(c, (Q(2), 1))
    for n, base in ((1, radial), (2, tetra)):
        require(times(c, power(field2, n), power(c, -2*n), base) == (1, 0),
                "raw density")
    # Count actual poles from incident graph edges after fixing one star.
    edges = list(combinations(range(4), 2))
    fixed = edges[:3]
    free = edges[3:]
    poles = [(a, b) for a, b in combinations(edges, 2) if set(a) & set(b)]
    if mut == "double boundary pole":
        poles.append((fixed[0], free[0]))
    margins = []
    for anchor in [None]+fixed:
        for n in range(1 if anchor else 2, 4):
            for group in combinations(free, n):
                cluster = set(group) | {anchor}
                singular = sum(a in cluster and b in cluster for a, b in poles)
                margins.append(2*(n-int(anchor is None))-singular)
    require(min(margins) > 0, "absolute boundary integral")
    return "theta and tetrahedron constants, " + str(len(margins)) + " collision tests"


def cs(e):
    return (e + 1/e)/2, (e - 1/e)/2


def circle(t):
    return (1-t*t)/(1+t*t), 2*t/(1+t*t)


def dot(a, b):
    return a[0]*b[0] - sum(x*y for x, y in zip(a[1:], b[1:]))


def geometry(mut):
    cases = 0
    for R, A, B in product(map(Q, (2, 5, 13)), repeat=3):
        cr, sr = cs(R)
        ca, sa = cs(A)
        cb, sb = cs(B)
        for v, w, p in product((Q(1, 4), Q(2)), (Q(2, 3), Q(3)), (Q(0), Q(1), Q(2))):
            ct, st = circle(v)
            cf, sf = circle(w)
            cp, sp = circle(p)
            x1, x2 = (1, 0, 0, 0), (cr, sr, 0, 0)
            x3 = (cr*ca-sr*sa*ct, sr*ca-cr*sa*ct, sa*st, 0)
            x4 = (cb, sb*cf, sb*sf*cp, sb*sf*sp)
            require(all(dot(x, x) == 1 for x in (x1, x2, x3, x4)), "unit norm")
            r2, u2 = 2*sa**2*(1-ct), 2*sb**2*(1-cf)
            require(dot(x1, x3) == cs(R/A)[0]+sr*r2/(2*sa), "first diagonal")
            require(dot(x2, x4) == cs(R/B)[0]+sr*u2/(2*sb), "second diagonal")
            quartic = 0 if mut == "drop quartic" else cr*r2*u2/(4*sa*sb)
            D = (cs(A*B/R)[0] + cs(R/B)[1]*r2/(2*sa) + cs(R/A)[1]*u2/(2*sb)
                 + quartic - sa*st*sb*sf*cp)
            require(dot(x3, x4) == D, "hyperboloid boost")
            cases += 1
    return str(cases) + " rational hyperbolic quadrilaterals"


def log_interval(x):
    # log(x) = 2 atanh((x-1)/(x+1)), rigorous absolute geometric tail.
    y = (x-1)/(x+1)
    require(abs(y) < Q(1, 10), "log domain")
    approx = 2*sum(y**n/n for n in (1, 3, 5, 7))
    err = 2*abs(y)**9/(9*(1-y*y))
    return approx-err, approx+err


def phase(mut):
    # R=A=B=t; r0,u0 are limiting chord radii. Compute D directly in
    # Lorentz coordinates. No floating point, even for acosh.
    cases = 0
    for K, lam, r0, u0, v in product((10**5, 10**7), (Q(1, 3), Q(2)),
                                     (Q(1), Q(3, 2)), (Q(1, 2), Q(2)), (Q(0), Q(2))):
        exp_t = 2*K/lam
        c, s = cs(exp_t)
        ct, st = circle(r0/(2*s))
        cf, sf = circle(u0/(2*s))
        cp, sp = circle(v)
        x3 = (c*c-s*s*ct, s*c-c*s*ct, s*st, 0)
        x4 = (c, s*cf, s*sf*cp, s*sf*sp)
        C = dot(x3, x4)
        arg = C**2-1
        scale = 10**40
        floor = isqrt(arg.numerator*scale**2//arg.denominator)
        lo = K*log_interval((C+Q(floor, scale))/exp_t)[0]
        hi = K*log_interval((C+Q(floor+1, scale))/exp_t)[1]
        target = -lam*r0*u0*cp
        if mut == "half shock scale":
            target /= 2
        require(lo <= hi and hi-lo < Q(1, 10**24), "interval width")
        require(target-Q(200, K) <= lo and hi <= target+Q(200, K),
                "transverse phase")
        cases += 1
    # (4/pi^5)*(K*b/4)^4*b^-3*(2/(K^2*b))*4*exp(-2t)
    # times the envelope (2*pi)^3, in units lambda^2/pi^2.
    pref = Q(4, 4**4) * 2 * 4 * Q(1, 4) * 2**3
    require(pref == Q(1, 4), "Fourier pairing coefficient")
    return str(cases) + " certified acosh phases and Fourier prefactor"


def moments(mut):
    # Radial ODE in Y=cosh(r)-1: Y(Y+2)g''+3(Y+1)g'+(1+m^2)g=0.
    # Compare its coefficients on Y=|z|^2/2 to J0 averaged with K_im^2.
    # The latter moments are the gamma-product integral, by recurrence.
    for m in (Q(1, 5), Q(1), Q(3, 2), Q(19, 3)):
        a = Q(1)
        for n in range(1, 9):
            a *= -(n*n+m*m)/(n*(2*n+1))
            bessel_moment = Q(4**n*factorial(n)**2, factorial(2*n+1)) * prod(
                j*j+m*m for j in range(1, n+1))
            coeff = Q((-1)**n, 4**n*factorial(n)**2)
            if mut == "wrong Bessel curvature" and n == 1:
                coeff *= 2
            require(a/2**n == coeff*bessel_moment, "wave moment")
    return "32 radial ODE vs Bessel coefficients"


def triangles(mut):
    # Exponential lengths, strict triangle inequalities. Eq. (20) and
    # the bound governing cancellation between nearly axial configurations.
    count = 0
    for u, p, q in product(range(2, 10), repeat=3):
        if not (u < p*q and p < u*q and q < u*p):
            continue
        U, P, R = Q(u), Q(p), Q(q)
        cu, su = cs(U)
        cp, sp = cs(P)
        cq, _ = cs(R)
        axial = (cu*cp-cq)/su
        ch2 = cp**2 - axial**2
        radial = (cs(P*R)[0]-cu)*(cu-cs(P/R)[0])/su**2
        require(ch2 == radial+1 and ch2 > 1, "triangle altitude")
        plus = U*cp-cq
        minus = U*cq-cp
        require(plus*minus == U*su**2*ch2, "Fermi projection")
        small = U/(2*P)*(1-P/(U*R))
        large = U*P/2*(1-R/(U*P))
        if mut == "discard axial term":
            small = Q(0)
        require(large+small == plus, "axial decomposition")
        require(0 < small*ch2 <= 2*plus, "axial term bound")
        count += 1
    return str(count) + " Fermi coordinate triangles"


def mean_checks(mut):
    # Polynomial Gram inversion for both one-sided and centered averaging.
    # Null moments reproduce any polynomial below the stated order.
    for n in (4, 9, 16):
        for base in (-1, 0):
            def moment(k):
                return Q(1-base**(k+1), k+1)
            aug = [[moment(i+j) for j in range(n)]+[Q(int(i == 0))]
                   for i in range(n)]
            for i in range(n):
                d = aug[i][i]
                require(d > 0, "Gram pivot")
                aug[i] = [a/d for a in aug[i]]
                for j in range(n):
                    if i != j:
                        b = aug[j][i]
                        aug[j] = [x-b*y for x, y in zip(aug[j], aug[i])]
            coeff = [row[-1] for row in aug]
            if mut == "lose mean moment":
                coeff[0] += 1
            for k in range(n):
                # Test translated monomials (3+2*x)^k by direct convolution.
                value = sum(c*comb(k, j)*3**(k-j)*2**j*moment(i+j)
                            for i, c in enumerate(coeff) for j in range(k+1))
                require(value == 3**k, "moment reproduction")
    for legs in product(range(1, 6), repeat=4):
        jump = sum(abs(legs[i]-legs[i-1]) for i in range(4))
        freq = sum(legs[::2])-sum(legs[1::2])
        require(2*abs(freq) <= jump, "strip exponent")
    return "six averaging rules and 625 cyclic jump inequalities"


CHECKS = (registers, matrix_tests, fusion, gauges, geometry, phase, moments, triangles, mean_checks)
CONTROLS = (
    (triangles, "discard axial term", "axial decomposition"),
    (mean_checks, "lose mean moment", "moment reproduction"),
    (registers, "extra Wick pair", "leading Wick coefficient"),
    (matrix_tests, "uncross OTOC", "matrix trace vs ABAB"),
    (matrix_tests, "position dimension", "matrix trace vs AA"),
    (fusion, "sine sum sign", "fusion density"),
    (gauges, "bare 6j measure", "stripped crossing kernel"),
    (gauges, "double boundary pole", "absolute boundary integral"),
    (geometry, "drop quartic", "hyperboloid boost"),
    (phase, "half shock scale", "transverse phase"),
    (moments, "wrong Bessel curvature", "wave moment"),
)


def main():
    print("PC-14113 | deterministic finite certificates")
    for check in CHECKS:
        print("PASS", check(None))
    for check, mutation, expected in CONTROLS:
        try:
            check(mutation)
        except Mismatch as exc:
            if str(exc) != expected:
                raise
            print("REJECT", mutation, "|", expected)
        else:
            raise Mismatch("undetected mutation: " + mutation)
    print("PASS", len(CHECKS), "groups and", len(CONTROLS), "negative controls")
    print("Analytic limit arguments are in proof.md.")


if __name__ == "__main__":
    main()
