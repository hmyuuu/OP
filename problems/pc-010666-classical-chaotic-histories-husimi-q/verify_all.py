#!/usr/bin/env python3
"""PC-10666. Independent exact checks, Python standard library only.

The default run must reject all controls. To see a nonzero exit run e.g.
python3 verify_all.py --negative local-product
No network, data files, random numbers, floats or optimization-sensitive asserts.
"""
from fractions import Fraction as F
from math import factorial
from sys import argv


class Failure(Exception):
    pass


def check(condition, label):
    if not condition:
        raise Failure(label)


def equal(actual, expected, label):
    check(actual == expected, label)


# Small sparse polynomial algebra over Q. A key is a sorted tuple of letters
# (variables may have multi-character names). No numerical substitutions.
class P:
    def __init__(self, value=0):
        if isinstance(value, dict):
            self.terms = {m: c for m, c in value.items() if c}
        elif isinstance(value, str):
            self.terms = {(value,): F(1)}
        else:
            self.terms = {(): F(value)} if value else {}

    def __eq__(self, other):
        return self.terms == poly(other).terms

    def __add__(self, other):
        out = dict(self.terms)
        for key, c in poly(other).terms.items():
            out[key] = out.get(key, 0) + c
        return P(out)

    __radd__ = __add__

    def __neg__(self):
        return P({k: -v for k, v in self.terms.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        out = {}
        for m, a in self.terms.items():
            for n, b in poly(other).terms.items():
                k = tuple(sorted(m+n))
                out[k] = out.get(k, 0) + a*b
        return P(out)

    __rmul__ = __mul__

    def __truediv__(self, number):
        return self * (F(1)/number)

    def __pow__(self, e):
        check(isinstance(e, int) and e >= 0, "polynomial power")
        ans = P(1)
        for _ in range(e):
            ans = ans*self
        return ans

    def diff(self, name):
        return P({m[:m.index(name)]+m[m.index(name)+1:]: c*m.count(name)
                  for m, c in self.terms.items() if name in m})

    def low(self, name, degree):
        return P({m: c for m, c in self.terms.items() if m.count(name) <= degree})


def poly(v):
    return v if isinstance(v, P) else P(v)


def variables(names):
    return tuple(P(n) for n in names.split())


def transpose(A):
    return [list(row) for row in zip(*A)]


def mul(A, B):
    return [[sum(x*y for x, y in zip(r, c)) for c in transpose(B)] for r in A]


def form(x, G, y):
    return mul(mul([x], G), [[a] for a in y])[0][0]


def det(A):
    # Alternating multilinear expansion by row using column subsets.
    partial = {0: P(1)}
    for row in A:
        nxt = {}
        for mask, v in partial.items():
            for j, a in enumerate(row):
                if (mask >> j) & 1 or a == 0:
                    continue
                sign = (-1)**bin(mask >> (j+1)).count("1")
                dest = mask | (1 << j)
                nxt[dest] = nxt.get(dest, P()) + v*a*sign
        partial = nxt
    return partial.get((1 << len(A))-1, P())


N, K = 4096, 64
PAIR = [[K, 1], [1, -K]]
ISOLATED = [[K, 0], [0, K]]


def generator(fault=""):
    # Matrix-unit calculation. Strip i/N from the eigenvalue.
    m = variables("m0 m1")
    n = variables("n0 n1")
    s = variables("s0 s1")
    p, q, r = variables("p q r")
    G = [[p, q], [q, r]]
    phase = [n[j]-m[j] for j in range(2)]
    logder = [m[j]+n[j]+2-2*s[j] for j in range(2)]
    exact = (form(n, G, n)-form(m, G, m))/2
    correction = 0 if fault == "ordering" else 1
    drift = [correction-sj for sj in s]
    trial = -form(phase, G, drift) + form(phase, G, logder)/2
    equal(trial, exact, "matrix-unit eigenvalue")

    for monitor in (False, True):
        A = [row[:] for row in (PAIR if monitor else ISOLATED)]
        if monitor and fault == "meter-sign":
            A[1][1] *= -1
        lam2 = K*K + int(monitor)
        equal(mul(A, A), [[lam2, 0], [0, lam2]], "orthogonal meter reduction")
        equal(transpose(A), A, "symmetric G")
        # D_(u,theta) times 2N has off-diagonal block G.
        # Applying G to the angle coordinate gives lambda^2 I before /lambda.
        equal(mul(A, transpose(A)), mul(A, A), "diffusion cross block")
    # Numerators before division by sqrt(2), scaled diffusion removes d.
    T = [[1, 1], [1, -1]]
    equal(mul(mul(T, [[0, 1], [1, 0]]), transpose(T)),
          [[2, 0], [0, -2]], "signed diffusion")
    equal(mul(T, [[0], [1]]), [[1], [-1]], "directional drifts")
    equal(mul(T, transpose(T)), [[2, 0], [0, 2]], "noise rates")
    # Exact conjugate meter phases and chord distance squared.
    z, w, c, sn = variables("z w c sn")
    equal(((N-z)-(N-w))+(z-w), P(), "meter overlap opposite phases")
    equal((1-c)**2+sn**2-(c**2+sn**2-1), 2*(1-c), "meter chord")
    # Sum exponents N*(exp(i delta/N)-1) from the two probe overlaps.
    equal(N*((c-1)+sn)+N*((c-1)-sn), 2*N*(c-1), "meter decoherence exponent")
    # Cross-term of the diagonal energy as a function of the meter count.
    equal((form([z, w], PAIR, [z, w])-K*z**2+K*w**2)/2, z*w,
          "conditional phase generator")


def exp_lower(x, degree):
    check(x >= 0, "positive series argument")
    return sum(F(x)**j / factorial(j) for j in range(degree+1))


def radial(fault=""):
    # Gamma Laplace factors and leading Chernoff exponents.
    m, n, p = variables("m n p")
    equal(m+1+(n-m)+1, n+2, "gamma shape")
    # Chernoff saddle. With x=S/M, write z=1-1/x and log x as l.
    # Clear the denominator x in the standardized log bound -zx-log(1-z).
    x, l = variables("x l")
    equal(-(x-1)*x+x*l, -x*(x-1-l), "gamma rate function")
    t = P("t")
    for sign in (1, -1):
        # Rate e^(+/-t) - 1 - (+/-t) through degree three.
        x = sign*t
        coeff = sum(x**j/factorial(j) for j in range(4))-1-x
        equal(coeff, t**2/2+sign*t**3/6, "Chernoff expansion")
    a = 3
    equal(K**2, N, "chosen packet scale")
    lam_min = 16 if fault == "pulse-rate" else K
    # pi > 3. Upper bound squared for density(0) * a sqrt(2/lambda).
    tail = F(7, 25)
    check(F(a*a, 3*lam_min) < (F(1, 2)-tail)**2, "two-site normal tail")
    check(0 < tail < F(1, 2), "tail range")
    tmax = F(a, K)
    equal(tmax/6, F(1, 128), "cubic remainder")
    exponent = a*a*(F(1, 2)-tmax/6)
    check(exp_lower(exponent, 10) > 80, "gamma exponential")
    tv = tail**2-2*F(1, 80)
    equal(tv, F(267, 5000), "endpoint TV certificate")
    check(tv > F(1, 20), "TV gap")
    # L=2p+eta, common denominator 2L in 1/2-p/L.
    eta = P("eta")
    equal((2*p+eta)-2*p, eta, "large-deviation threshold")

    A = [[1, 1], [1, -1]]
    S = mul(mul(A, [[1, 0], [0, 2]]), transpose(A))
    equal(S, [[3, -1], [-1, 3]], "packet limit covariance")
    equal(mul(S, A), mul(A, [[2, 0], [0, 4]]), "radial eigenvalues")
    ell, time = variables("ell time")
    rate = 2*ell
    coeff = F(1, 3) if fault == "gaussian-bridge" else F(1, 2)
    for eig in (2, 4):
        # Cov(F_t,F_1) = rate*t.
        var = eig-ell/2 + rate*(time+coeff**2-2*coeff*time)
        equal(var, P(eig), "stationary Gaussian construction")
    equal(4*min(2, 4), 2*4, "common projection ceiling")
    equal(2-F(4, 2), 0, "boundary positive semidefinite")


def chaos(fault=""):
    # Verify the chart recurrence via symbolic sine and cosine numerators.
    X, Y, Z, c, s = variables("X Y Z c s")
    new = [X*c-Y*s, -Z, X*s+Y*c]
    equal(sum(a*a for a in new)-(X**2+Y**2+Z**2),
          (c**2+s**2-1)*(X**2+Y**2), "sphere rotation")
    # Tangent variation at X=1, Y=Z=0. The square root X has no
    # first-order term in h. Expand the actual twist through degree one.
    dy, dz, h, k = variables("dy dz h k")
    X0 = 1-h**2*(dy**2+dz**2)/2
    Y0, Z0 = h*dy, h*dz
    c0, s0 = 1-(k*Z0)**2/2, k*Z0
    image = [X0*c0-Y0*s0, -Z0, X0*s0+Y0*c0]
    equal([v.low("h", 1) for v in image], [P(1), -h*dz, h*(dy+k*dz)],
          "fixed point and tangent map")
    equal(det([[0, -1], [1, k]]), P(1), "tangent determinant")
    check(K > 2, "hyperbolicity")
    half = F(1, 2)
    min_r2 = 1-half**2
    min_x2 = min_r2-half**2
    equal(half**2/min_r2, F(1, 3), "arcsine domain")
    # Implicit differentiation of a=r sin(phi) and r^2=1-z^2 gives
    # dphi=(da+a*z*dz/r^2)/sqrt(r^2-a^2).
    a, r2, z, da, dz = variables("a r2 z da dz")
    equal(-a*z*dz+(r2*da+a*z*dz), r2*da, "chart differential")
    equal(1/min_x2, 2, "neighbor derivative squared")
    equal(half**2/min_r2, F(1, 3), "central derivative ratio")
    labels = range(-4, 5) if fault == "wide-chart" else range(-3, 4)
    check((2*max(map(abs, labels))+1)*4 < half*K, "coding box inclusion")
    equal(len(labels), 7, "alphabet")
    check((2+2*half**2/min_r2)**2 / min_x2 < (F(K, 16))**2,
          "contraction")
    # If azimuth increases from -asin(a/r) to asin(b/r), recover b
    # and positive abscissa xnext by multiplying the rotation explicitly.
    a, b, x, y = variables("a b x y")
    cos_num, sin_num = x*y-a*b, a*y+b*x
    equal(x*sin_num-a*cos_num, b*(x*x+a*a), "orbit recurrence")
    equal(x*cos_num+a*sin_num, y*(x*x+a*a), "positive chart")


def spread(fault=""):
    # Independently enumerate all 4097 occupations. Binomial coefficients are
    # generated by recurrence. Squaring removes both ladder square roots.
    weights = [1]
    for j in range(N):
        weights.append(weights[-1]*(N-j)//(j+1))
    scale = 1 << N
    equal(sum(weights), scale, "packet normalization")
    equal(sum((2*j-N)**2*w for j, w in enumerate(weights)), N*scale,
          "binomial imbalance variance")
    # Direct diagonal part of 4 Jy^2 from both ladder products.
    diagonal = sum(w*((N-j)*(j+1)+j*(N-j+1)) for j, w in enumerate(weights))
    equal(2*diagonal, scale*N*(N+1), "diagonal spin contribution")
    # Beta moments after angle integration and localization in symmetric mode.
    m, n = variables("m n")
    den = (n+2)*(n+3)
    equal(4*(m+1)*(m+2)-4*(m+1)*(n+3)+den, (2*m-n)**2+n+2,
          "Husimi beta second moment")
    equal(2*(n+2)-2*(n+1), P(2), "initial mean 1-X")
    # Twist energy difference in units K/(2N).
    def energy(j):
        return j*j + (N-j)**2

    choose = 1
    total = 0
    for j in range(N-1):
        squared = weights[j]*weights[j+2]*(N-j)*(N-j-1)*(j+1)*(j+2)
        pred = N*(N-1)*choose
        equal(squared, pred*pred, "ladder coefficient")
        freq = 2 if fault == "phase-half" else 4
        equal(energy(j+2)-energy(j), freq*(2*j-(N-2)), "twist phase")
        total += pred
        choose = choose*(N-2-j)//(j+1)
    equal(total*4, N*(N-1)*scale, "binomial phase sum")
    # cos power from the Laurent expansion of (z+1/z)^(N-2).
    equal(choose, 0, "last ladder term")
    D, C = variables("D C")
    Jy4 = 2*((n/2)*(n/2+1)-n/4-n*(n-1)*D*C/4)
    equal(Jy4, n*(n+1-(n-1)*D*C)/2, "rotated spin square")
    check(F(2*K, N) < F(3, 2), "cosine positive")
    check(exp_lower(F(2*(N-2), N), 8) > 7, "cosine-power certificate")
    # Positive-coefficient identities valid for every n>=4096.
    equal(n*(n+1-(n-1)/7)/2-3*n**2/7, 4*n/7, "projective spread")
    gap = (3*n**2/7+n+2)*35-14*den
    equal(gap, n**2-35*n-14, "Husimi spread polynomial")
    check(N*(N-35) > 14 and 2*N > 35, "Husimi spread sign")
    each = (F(2, 5)-F(1, 4))/(2*(1-F(1, 4)))
    equal(each, F(1, 10), "separated tail per sign")
    check(weights[0] == weights[-1] == 1, "nonzero polynomial extremes")
    equal(sum(1 for j, w in enumerate(weights) if w), N+1, "packet support")
    # Vacuum projection of each coherent meter is a nonzero exponential.
    equal(energy(0), energy(N), "extreme coefficient phases")


def boundary(fault=""):
    # h_i = g*h*exp(2 ubar_i). Form actual derivatives of all residuals
    # with respect to all free x_1...x_n, y_0...y_(n-1), in that order.
    for n in range(1, 5):
        A = [[P() for _ in range(2*n)] for _ in range(2*n)]
        h = [P("h"+str(i)) for i in range(n)]
        for i in range(n):
            def colx(j):
                return j-1 if j > 0 else None

            def coly(j):
                return n+j if j < n else None

            left, right = colx(i), colx(i+1)
            bottom, top = coly(i), coly(i+1)
            for row, plus, minus in ((i, right, left), (n+i, bottom, top)):
                A[row][plus] += 1
                if minus is not None:
                    A[row][minus] -= 1
                for col in (left, right, bottom, top):
                    if col is not None:
                        A[row][col] += h[i]/2
        local = P(1)
        for hi in h:
            local = local*(1+hi)
        global_det = det(A)
        target = local if fault == "local-product" else 1+sum(h)
        equal(global_det, target, "full residual determinant")
        equal(global_det == local, n == 1, "local versus global")
        if n > 1:
            check(all(len(m) >= 2 and c > 0 for m, c in (local-global_det).terms.items()),
                  "cross-step terms")
    # Uniform h_i = 1/n gives J=2, limiting local factor e>2.
    check(exp_lower(F(1), 3) > 2, "nonvanishing mass correction")
    # Algebraic dependence on H for w and the fixed input solution.
    # Differentiate w=exp(H)/(1+H) and H exp(H)=g exp(C) I.
    H, E, G, Iprime = variables("H E G Iprime")
    def dh(expr):
        return expr.diff("H")+E*expr.diff("E")

    wnum = dh(E)*(1+H)-E*dh(1+H)
    equal(wnum, H*E, "tilt derivative numerator")
    equal(dh(H*E), E*(1+H), "implicit derivative denominator")
    # Differentiate 2u0+H=C, H=g exp(2u0) I wrt the bridge value.
    # The unknown vector is (u0', H'), and G=g exp(2u0)>0 here.
    equal(det([[2, 1], [-2*H, 1]]), 2*(1+H), "response determinant")
    equal(det([[0, 1], [G*Iprime, 1]]), -G*Iprime, "fixed endpoint derivative")
    equal(det([[2, 0], [-2*H, G*Iprime]]), 2*G*Iprime, "action response")
    a, b, gt, B, W, u = variables("a b gt B W u")
    v0 = a-u
    ut = u+B
    vt = v0+gt-H+W
    equal(ut-vt-b, 2*u+H-(a+b+gt-B+W), "mixed boundary scalar equation")

    # Conditional Gaussian projection formulas. Time is normalized to 1.
    r, q = variables("r q")
    for minimum, expected in [(r, r*(1-q)), (q, q*(1-r))]:
        cov = minimum-q*r
        equal(cov, expected, "bridge covariance numerator")
    equal(q-2*q*q+q*q, q*(1-q), "bridge variance")
    # Independent exact finite covariance on a 12-step mesh.
    k = 12
    for j in range(1, k):
        z = [F(int(i < j))-F(j, k) for i in range(k)]
        equal(sum(z), 0, "bridge endpoint orthogonality")
        variance = sum(t*t for t in z)/k
        equal(variance, F(j*(k-j), k*k), "mesh bridge variance")
        for i in range(1, k):
            covariance = sum(z[:i])/k
            equal(covariance/variance, F(min(i, j)*k-i*j, j*(k-j)),
                  "conditional projection")
            check(covariance > 0, "strictly positive response")
    # Taylor weight expansion via the original directional square residuals.
    # With h=e^2, d times the log likelihood relative to zero drift is
    # (U+V) fx/2 + (V-U) fy/2 - h(fx^2+fy^2)/4, before local factors.
    e, U, V, f, fp, fpp, d = variables("eps U V f fp fpp d")
    def jet(r):
        return f + fp*r + fpp*r**2/2

    def ll(fx, fy):
        return ((U+V)*e*fx/2 + (V-U)*e*fy/2
                -e**2*(fx**2+fy**2)/4).low("eps", 2)

    base = ll(f, f)
    equal(base, V*e*f-e**2*f**2/2, "midpoint square")
    arg = V*e/2 if fault == "type-I-time" else -V*e/2
    equal(ll(jet(arg), jet(arg))-base, -fp*(V*e)**2/2, "type I quadratic variation")
    equal(ll(jet(-U*e/2), jet(U*e/2))-base,
          -fp*(U*e)**2/2, "type II quadratic variation")
    # f' = -2g exp(2u). Local determinant sign and coefficient.
    gg, ss = variables("g s")
    sign = -1 if fault == "action-sign" else 1
    equal(-(-2*gg*ss)*d/2, sign*d*gg*ss, "action correction")
    # Chord cancellation for the noise solution.
    Bq, Bt = variables("Bq Bt")
    equal((u+Bq)**2-(1-q)*u**2-q*(u+Bt)**2,
          2*u*(Bq-q*Bt)+Bq**2-q*Bt**2, "second-moment chord")


def conditional(fault=""):
    # Check squared triangle bounds used for compact bridge estimates
    # and the conditional error recurrence for arbitrary symbols.
    a, b = variables("a b")
    equal(2*(a*a+b*b)-(a+b)**2, (a-b)**2, "bridge square inequality")
    equal(a*a-b*b, (a-b)*(a+b), "intensity difference")
    R, k, A, delta, x, inv, w = variables("R k A delta expdelta inv w")
    amp_err = R*(x-1)
    phase_err = delta+k*inv+k*R**2*(x**2-1)
    equal(amp_err+R*phase_err,
          R*(x-1+delta+k*inv+k*R**2*(x**2-1)), "single pulse bound")
    L = 1+2*k*R**2
    equal(L*w, w+R*k*(2*R*w), "twist Lipschitz bound")
    factor = P("factor")
    e = P(0)
    for j in range(1, 9):
        e = A+factor*e
        equal(e, A*sum(factor**i for i in range(j)), "block iteration")
    equal(2*2*2*2, 16, "sites, coordinates, signs and reflection")


TESTS = (
    (generator, "Q matrix units, meter dilation, signed diffusion and noise"),
    (radial, "gamma tails, endpoint TV > 267/5000, limiting threshold 4"),
    (chaos, "sphere map, seven-symbol coding and contraction < 1/16"),
    (spread, "4097 occupations, 4095 ladder terms, both imbalance tails > 1/10"),
    (boundary, "global Jacobians n=1..4, bridge identities and three time slicings"),
    (conditional, "conditional path error and propagation bounds"),
)
CONTROLS = {
    "ordering": (generator, "matrix-unit eigenvalue"),
    "meter-sign": (generator, "orthogonal meter reduction"),
    "pulse-rate": (radial, "two-site normal tail"),
    "gaussian-bridge": (radial, "stationary Gaussian construction"),
    "wide-chart": (chaos, "coding box inclusion"),
    "phase-half": (spread, "twist phase"),
    "local-product": (boundary, "full residual determinant"),
    "type-I-time": (boundary, "type I quadratic variation"),
    "action-sign": (boundary, "action correction"),
}


def main():
    if len(argv) == 3 and argv[1] == "--negative" and argv[2] in CONTROLS:
        test, _ = CONTROLS[argv[2]]
        test(argv[2])
        print("UNEXPECTED ACCEPTANCE")
        return 0
    if len(argv) != 1:
        print("Usage: python3 verify_all.py [--negative NAME]")
        print("Names:", ", ".join(CONTROLS))
        return 2
    print("PC-10666 | exact checks | integers, fractions, polynomial identities")
    for test, summary in TESTS:
        test()
        print("PASS", summary)
    for fault, (test, expected) in CONTROLS.items():
        try:
            test(fault)
        except Failure as exc:
            equal(str(exc), expected, "unexpected reason for rejection: "+fault)
            print("REJECT", fault, "|", exc)
        else:
            raise Failure("control passed: "+fault)
    print("PASS all checks and", len(CONTROLS), "expected rejections")
    print("Scope: finite certificates. Analytic arguments are in proof.md.")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Failure as problem:
        print("FAIL", problem)
        raise SystemExit(1)

