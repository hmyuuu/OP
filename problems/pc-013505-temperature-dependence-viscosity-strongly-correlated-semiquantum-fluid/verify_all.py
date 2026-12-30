"""PC-13505. Reproduce the algebraic and finite-window certificates.
Only integers and rational numbers are used, including for interval endpoints.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import factorial, isqrt


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def scaled(x, up=False, unit=10**8):
    p = -((-x * unit) // 1) if up else (x * unit) // 1
    return ("-" if p < 0 else "") + str(abs(p) // unit) + "." + str(abs(p) % unit).zfill(8)


def report(name, lo, hi):
    require(lo <= hi, "reversed endpoints")
    print(name, "[" + scaled(lo) + ", " + scaled(hi, True) + "]")


def atan_bounds(m):
    # Alternating series, ending on a negative term.
    a = sum(F((-1)**j, (2*j+1)*m**(2*j+1)) for j in range(16))
    return a, a + F(1, 33*m**33)


def pi_interval():
    # tan(4 atan(1/5))=120/119. Subtracting atan(1/239) gives pi/4.
    t = F(1, 5)
    for _ in range(2):
        t = 2*t/(1-t*t)
    require((t - F(1, 239))/(1+t/239) == 1, "Machin identity")
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    return 16*a-4*d, 16*b-4*c


PLO, PHI = pi_interval()


def moment(i, j):
    # Mean of cos^(2i) sin^(2j) on the circle.
    return F(factorial(2*i)*factorial(2*j),
             4**(i+j)*factorial(i)*factorial(j)*factorial(i+j))


def coefficients(fault=""):
    u2 = moment(1, 1)
    wick = 1 if fault == "wick" else 2
    b = F(1, 2) if fault == "electric sign" else F(-1, 2)
    # Opposite-sign pair amplitude in magnitude = (1+b)/2 times cos sin.
    tt = wick*u2
    pp = wick*2*((1+b)/2)**2*u2
    require((tt, pp) == (F(1, 4), F(1, 32)), "slow tensor weights")
    require((tt/4, pp/4) == (F(1, 16), F(1, 128)), "temporal logs")
    # tt/4 multiplies 1/(2*pi*nu), pp/4 multiplies 1/(pi*D).
    beta = F(1) if fault == "acoustic" else F(1, 2)
    cross = 2/(3-beta)
    require(cross == F(4, 5) and cross*pp/4 == F(1, 160), "spatial log")
    require(8*moment(2, 1)*F(3, 16) == F(3, 32), "small-z term")
    for r in (F(5, 4), F(7, 3), F(13)):
        alpha = r*r-1
        m2 = (1-1/r)/alpha
        m4 = (F(1, 2)-m2)/alpha
        require(8*(m2-m4) == 4/(1+r)**2, "angular reduction")


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def length(k):
    n = isqrt(dot(k, k))
    require(n*n == dot(k, k) and n, "nonintegral radius")
    return n


def axis(k, label):
    x, y = k
    r = length(k)
    if label == 'T':
        return (-F(y, r), F(x, r), F(0))
    if label == 'X':
        return (F(0), F(0), F(1))
    return (F(x, r), F(y, r), F(0))


def triads(fault=""):
    # Direct trilinear evaluation, dropping i and multiplying the whole
    # triad by sqrt(product of the radii of X legs).
    for a, b in [((161, 240), (320, -240)), ((3, 4), (0, -4)),
                 ((-3, 0), (0, 4)), ((5, 12), (9, -12)),
                 ((-7, 24), (7, 0)), ((1, 0), (1, 0))]:
        k = [a, b, (-a[0]-b[0], -a[1]-b[1])]
        r = [length(t) for t in k]
        norms = [F(0)]*3
        for labels in product('TLX', repeat=3):
            w = [axis(t, u) for t, u in zip(k, labels)]
            sq = 1
            for t, u in enumerate(labels):
                if u == 'X':
                    sq *= r[t]
            pieces = [F(0)]*3
            for i in range(3):
                if labels[i] != 'T':
                    continue
                j, l = (i+1) % 3, (i+2) % 3
                pieces[i] = (dot(w[i], w[j])*dot(k[i], w[l])
                             + dot(w[i], w[l])*dot(k[i], w[j]))/2
                if labels[j] == labels[l] == 'X':
                    pieces[i] = -dot(w[i], k[j])*(r[l]-r[j])/2
            rest = sum(r[i] for i in range(3) if labels[i] != 'T')
            total = sum(pieces)
            if rest:
                for i in range(3):
                    if labels[i] != 'T':
                        pieces[i] = (-1 if fault != "completion" else 1)*total*r[i]/rest
            require(sum(pieces) == 0, "energy cycle")
            for i in range(3):
                norms[i] += pieces[i]**2/sq
        require(all(m <= 4*n*n for m, n in zip(norms, r)), "vertex bound")
    require(F(3, 4)+F(9, 4)+4*F(1, 4) == 4, "completion norm count")


def solve(a, b):
    # Elimination for strictly positive symmetric part.
    n = len(a)
    rows = [list(row)+[v] for row, v in zip(a, b)]
    for i in range(n):
        z = rows[i][i]
        require(z != 0, "zero pivot")
        rows[i] = [x/z for x in rows[i]]
        for j in range(n):
            if j != i and rows[j][i]:
                f = rows[j][i]
                rows[j] = [x-f*y for x, y in zip(rows[j], rows[i])]
    return [row[-1] for row in rows]


def mode_test(fault=""):
    # Two independently evaluated pair resolvents, Cartesian and spectral.
    v, d, c, s = F(2), F(3), F(7), F(11)
    k = (161, 240)
    for p in [(320, -240), (-320, -240), (-161, -240)]:
        q = k[0]+p[0]
        r, t = length(k), length(p)
        er, et = isqrt(r), isqrt(t)
        require((er**2, et**2) == (r, t), "rational oscillators")
        if q:
            electric = (F(k[1], r)+F(p[1], t))*er*et/(2*q)
            require(electric == F(k[1]*(t-r), 2*q*er*et), "force identity")
        else:
            electric = -F(k[0]*k[1], 2*r*r)
        stress = [[F(0), F(1, 2), F(0)], [F(1, 2), F(0), F(0)],
                  [F(0), F(0), electric]]
        def oscillator(u):
            ell, x = axis(u, 'L'), axis(u, 'X')
            n = length(u)
            def entry(i, j):
                return (n*n*(v*(i == j)+(d-v)*(ell[i]*ell[j]+x[i]*x[j])),
                        c*isqrt(n)*(ell[i]*x[j]+x[i]*ell[j]))
            return [[entry(i, j) for j in range(3)] for i in range(3)]
        ak, ap = oscillator(k), oscillator(p)
        pair = list(product(range(3), repeat=2))
        mat = [[F(0)]*18 for _ in range(18)]
        rhs = [stress[i][j] for i, j in pair]+[F(0)]*9
        for m, (i, j) in enumerate(pair):
            for n, (a, b) in enumerate(pair):
                x, y = [ak[i][a][h]*(j == b)+ap[j][b][h]*(i == a) for h in range(2)]
                mat[m][n] = mat[m+9][n+9] = x+s*(m == n)
                mat[m][n+9], mat[m+9][n] = -y, y
        cart = dot(rhs, solve(mat, rhs))
        def eig(u, j):
            return axis(u, 'T') if not j else (*axis(u, 'L')[:2], F(j))
        spec = F(0)
        for i, j in product((0, 1, -1), repeat=2):
            a, b = eig(k, i), eig(p, j)
            e = -electric if fault == "pair sign" else electric
            w = ((a[0]*b[1]+a[1]*b[0])/2 + e*a[2]*b[2])**2/(dot(a, a)*dot(b, b))
            rate = d*2 if fault == "linewidth" else d
            h = s+(rate if i else v)*r*r+(rate if j else v)*t*t
            omega = c*(er*i+et*j)
            spec += w*h/(h*h+omega*omega)
        require(cart == spec, "Cartesian vs spectral resolvent")


def radical(a, unit=1 << 48):
    n = isqrt(a.numerator*unit*unit // a.denominator)
    return F(n, unit), F(n+1, unit)


def phi_one(n=8192):
    # u=1/(1+y^2).  f=1-4/(1+sqrt(1+alpha))^2 increases.
    # Bound f/(2u) by separately bounding its factors on each cell.
    unit = 1 << 48
    low = high = 0
    left = F(0)
    for i in range(1, n+1):
        if i == n:
            lo = hi = F(1)
        else:
            al, ah = radical(F(i**5, n**4*(n-i)))
            rl = radical(1+al)[0]
            rh = radical(1+ah)[1]
            lo, hi = 1-4/(1+rl)**2, 1-4/(1+rh)**2
        low += (left*unit)//(2*i)
        if i == 1:
            # f<=alpha/2, and alpha/u is increasing.
            high += -((-ah*unit)//4)
        else:
            high += -((-hi*unit)//(2*(i-1)))
        left = lo
    return F(low, unit), F(high, unit)


N = 32
PAIRS = tuple((x, y, x*x+y*y, (1-x)**2+y*y)
              for x in range(-N, N+1) for y in range(-N, N+1)
              if 0 < x*x+y*y <= N*N and 0 < (1-x)**2+y*y <= N*N)


@lru_cache(None)
def transverse(v, s, fault=""):
    acc = F(0)
    for x, y, r, t in PAIRS:
        square = F(y*y*(2*x-1)**2, 4*r*t)
        if fault == "wrong projector":
            square = F((x*(1-x)+y*y)**2, 4*r*t)
        acc += 2*square/(s+v*(r+t))
    return acc/(4*PHI**2), acc/(4*PLO**2)


@lru_cache(None)
def other_modes(fault=""):
    # Uniform in D.  Use gap lower bound and |d h/ds|<=1/omega^2.
    c = 100000 if fault == "small c" else 1000000
    require(182**2 >= N**3, "gap rounding")
    U = V = F(0)
    for x, y, r, t in PAIRS:
        require(abs(r-t) == abs(2*x-1) > 0, "odd wave number gap")
        inv = F(4*182, c*abs(2*x-1))
        require(inv >= F(1, c), "mixed gap")
        U += inv/2
        V += 60*inv**2
    factor = F(3, 2)/(4*PLO**2)
    return factor*U, factor*V


BANDS = [(F(232, 10000), F(237, 10000)), (F(488, 10000), F(506, 10000)),
         (F(976, 10000), F(1050, 10000))]


def finite(fault="", verbose=False):
    require(PLO > 3 and PHI < F(22, 7), "pi bounds")
    require(sum(F(4**i, factorial(i)) for i in range(5)) > 32, "log 32 < 4")
    # Differentiation, cubic Wick norm and tensor bound from (15).
    require(2**2*factorial(3)*4 == 96, "chaos norm")
    require(96*F(1, 2)*F(1, 2)*2/PLO**2 < 16, "box bound")
    require(F(12)/PLO < 16, "continuum bound")
    require(len(PAIRS) == 3142, "pair count")
    U, V = other_modes("small c" if fault == "small c" else "")
    if verbose:
        report("Non-TT kernel cap", F(0), U)
        report("Non-TT contrast cap", F(0), V)
        print("Ordered pairs", len(PAIRS))
    require(U < F(45, 10000) and V < F(184, 10**6), "non-TT caps")
    for j, (lo, hi, g2) in enumerate([(F(1), F(1), F(1, 10**6)),
                                      (F(499, 1000), F(501, 1000), F(2, 10**6)),
                                      (F(1, 4), F(1, 4), F(2, 10**6))]):
        tag = "wrong projector" if fault == "wrong projector" else ""
        a, b = transverse(lo, 4, tag), transverse(lo, 64, tag)
        aa, bb = transverse(hi, 4, tag), transverse(hi, 64, tag)
        factor = 16*g2*6/(lo/2)**2
        if fault == "strong fluctuations":
            factor *= 1000
        err = V+factor*(a[1]+b[1]+2*U)
        # The TT difference is decreasing in v term by term.
        m, M = aa[0]-bb[1]-err, a[1]-b[0]+err
        if verbose:
            report("Contrast / T, nu in ["+str(lo)+", "+str(hi)+"]", m, M)
        require(BANDS[j][0] < m <= M < BANDS[j][1], "finite contrast band")
    base = BANDS[0]
    for j, (a, b) in enumerate(BANDS[1:]):
        m, M = 2*a/base[1], 2*b/base[0]
        if verbose:
            report("Raw contrast ratio, hypothesis "+str(j+1), m, M)
        bound = [(411, 437), (823, 906)][j]
        require(F(bound[0], 100) < m < M < F(bound[1], 100), "ratio")
    cap = F(3*(2*N+1)**2, 2*36*64)
    require(cap < 3 and 2*F(3, 10**6) < F(1, 1000), "one-rate calibration")
    require(2*BANDS[1][0]-base[1]/2 > F(85, 1000), "two-rate separation")


@lru_cache(None)
def split_costs(vmin, vmax, s, c):
    # Eq. (20). All terms are positive. The bound allows zero charge damping.
    area = 1/(4*PLO**2)
    count = (2*N+1)**2 * area
    B = H = K = F(0)
    for x, y, r, t in PAIRS:
        aa = F(y*y*(2*x-1)**2, 4*r*t)
        # b/a = sqrt(kp)/(k+p) <= 1/2. Opposite modes have total weight <= a^2.
        h2 = F(3, 2*c*c) + aa*F(4*182, c*abs(2*x-1))**2
        B += r*(2*aa)/(s+vmin*(r+t))**2/(s+vmin*t)
        H += h2*(s+2*vmax*(r+t))
        K += r*h2/s
    return 48*count*area*B, area*H, 48*count*area*K


def split_damping(fault="", verbose=False):
    c = 10**4 if fault == "slow plasma" else 10**6
    bands = [(F(228, 10000), F(236, 10000)), (F(453, 10000), F(503, 10000)),
             (F(85, 1000), F(103, 1000))]
    for j, (vmin, vmax, g2) in enumerate([(F(1), F(1), F(1, 10**4)),
                                          (F(499, 1000), F(501, 1000), F(2, 10**4)),
                                          (F(1, 4), F(1, 4), F(2, 10**4))]):
        b4, h4, k4 = split_costs(vmin, vmax, 4, c)
        b64, h64, k64 = split_costs(vmin, vmax, 64, c)
        m = (transverse(vmax, 4)[0] - transverse(vmax, 64)[1]
             - g2*(b4+k64) - h64)
        M = (transverse(vmin, 4)[1] - transverse(vmin, 64)[0]
             + g2*(b64+k4) + h4)
        if verbose:
            report("Split damping, contrast / T, case "+str(j), m, M)
        require(bands[j][0] < m < M < bands[j][1], "split damping band")
    require(2*bands[1][1]/bands[0][0] < F(45, 10), "inverse upper")
    require(2*bands[2][0]/bands[0][1] > F(72, 10), "quadratic lower")
    require(2*F(3, 10**4) < F(1, 1000), "split one-rate calibration")
    require(2*bands[1][0]-bands[0][1]/2 > F(78, 1000), "split separation")


def corrector(fault=""):
    # Exact polynomial bookkeeping for rotating one of two X legs in (21).
    # A and B are the two frequencies, a and b their wave numbers in c=1 units.
    for A, B in product((F(1, 2), F(2), F(7)), repeat=2):
        if B > A:
            continue
        R = F(-2, 3)
        # In a basis with the factors of i accounted for by rotation,
        # the substitution from L to X acts by A and X to L by B.
        h = R/A if fault == "rotation" else -R/A
        require(R + h*A == 0 and (B*h)**2 <= R**2, "cubic cancellation")
        a, b = A*A, B*B
        for k in (a+b, a-b, a):
            require((k/a)**2 <= 4 and (b/a)**2 <= 1, "spectator bounds")
    # x^2 + y^2 >= (x+y)^2/2 for longitudinal split, in each component.
    for x, y in product(range(-6, 7), repeat=2):
        require(2*(x*x+y*y)-(x+y)**2 == (x-y)**2, "split inequality")
    deg4 = F(3*factorial(4)*4*(4+1+2), factorial(3))
    deg2 = F(2**2*factorial(3)*4, factorial(2))
    require((deg4, deg2, deg4+deg2) == (336, 48, 384), "mixed-degree cost")
    for vertex, b0, prefactor in ((96, 24, 384), (384, 96, 1536)):
        require(F(vertex, 2*2) == b0 and 16*b0 == prefactor, "radial lower bound")
    # Verify the variational inequalities with noncommuting symmetric and
    # skew parts, including zero damping on an oscillator coordinate.
    for s in (F(1, 32), F(1), F(4)):
        for charge in (F(0), F(1, 3), F(1)):
            M = [s+1, s+2-charge, s+charge, s+4]
            skew = [[0, 0, 0, 2], [0, 0, 7, -1], [0, -7, 0, 4], [-2, 1, -4, 0]]
            mat = [[M[i]*(i == j)-k for j, k in enumerate(row)]
                   for i, row in enumerate(skew)]
            force = [F(1), F(3, 2), F(-2), F(0)]
            w = solve(mat, force)
            val = dot(force, w)
            def norm(u):
                return sum(m*x*x for m, x in zip(M, u))
            def invnorm(u):
                return sum(x*x/m for m, x in zip(M, u))
            require(val == norm(w), "resolvent energy")
            for test in ([F(1)/M[0], F(0), F(0), F(0)],
                         [F(0), force[2]/7, -force[1]/7, F(0)], w):
                rot = [dot(row, test) for row in skew]
                low = 2*dot(force, test)-norm(test)-invnorm(rot)
                high = invnorm([x+y for x, y in zip(force, rot)])+norm(test)
                require(low <= val <= high, "variational brackets")


def main():
    print("PC-13505 | exact rational certificates")
    coefficients()
    triads()
    mode_test()
    print("PASS angular moments, powers, energy cycles, 18x18 pair inversions")
    corrector()
    print("PASS split-damping variational brackets and cubic correction factors")
    lo, hi = phi_one()
    report("Phi(1)", lo, hi)
    require(0 < lo < hi < 1 and hi-lo < F(1, 1000), "crossover integral")
    finite(verbose=True)
    split_damping(verbose=True)
    tests = [(coefficients, "wick"), (coefficients, "electric sign"),
             (coefficients, "acoustic"), (triads, "completion"),
             (mode_test, "pair sign"), (mode_test, "linewidth"),
             (finite, "wrong projector"), (finite, "small c"),
             (finite, "strong fluctuations"), (split_damping, "slow plasma"),
             (corrector, "rotation")]
    for fn, fault in tests:
        try:
            fn(fault)
        except AssertionError as e:
            print("REJECT", fault, "-", str(e))
        else:
            raise AssertionError("mutation survived: "+fault)
    print("PASS all certificates and", len(tests), "negative controls")


if __name__ == "__main__":
    main()
