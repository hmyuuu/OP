"""Exact algebraic and interval checks for PC-15848. Python standard library only."""
from fractions import Fraction as F
from math import factorial


class Rejected(Exception):
    """A named certificate condition failed."""


def require(ok, name):
    if not ok:
        raise Rejected(name)


class Poly:
    """Sparse polynomial over Q. A monomial is a sorted tuple of symbols."""

    def __init__(self, data):
        if isinstance(data, dict):
            self.terms = {m: F(c) for m, c in data.items() if c}
        else:
            self.terms = {(): F(data)} if data else {}

    @staticmethod
    def lift(x):
        return x if isinstance(x, Poly) else Poly(x)

    def __add__(self, other):
        result = self.terms.copy()
        for m, a in self.lift(other).terms.items():
            result[m] = result.get(m, 0) + a
        return Poly(result)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -c for m, c in self.terms.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        out = {}
        for m, c in self.terms.items():
            for n, a in self.lift(other).terms.items():
                key = tuple(sorted(m + n))
                out[key] = out.get(key, 0) + c * a
        return Poly(out)

    __rmul__ = __mul__

    def __pow__(self, n):
        require(isinstance(n, int) and n >= 0, "nonnegative polynomial power")
        result = Poly(1)
        for _ in range(n):
            result = result * self
        return result

    def __truediv__(self, number):
        return self * (F(1) / number)

    def __eq__(self, other):
        return self.terms == self.lift(other).terms

    def diff(self, symbol):
        out = {}
        for m, c in self.terms.items():
            if symbol in m:
                i = m.index(symbol)
                out[m[:i] + m[i + 1:]] = m.count(symbol) * c
        return Poly(out)

    def at(self, **values):
        out = Poly(0)
        for m, c in self.terms.items():
            term = Poly(c)
            for symbol in m:
                term *= values.get(symbol, var(symbol))
            out += term
        return out

    def constant(self):
        require(all(not m for m in self.terms), "all variables evaluated")
        return self.terms.get((), F(0))

    def cubic_reduce(self):
        # The only free variable must be X with X^3 = 2.
        result = Poly(0)
        for m, a in self.terms.items():
            require(all(i == "X" for i in m), "cubic field variables")
            n, j = divmod(len(m), 3)
            result += a * 2**n * var("X")**j
        return result


def var(name):
    return Poly({(name,): 1})


def symbols(names):
    return tuple(var(n) for n in names.split())


def det3(matrix):
    a, b, c = matrix
    return sum(a[j] * (b[(j + 1) % 3] * c[(j + 2) % 3] -
                       b[(j + 2) % 3] * c[(j + 1) % 3]) for j in range(3))


def arithmetic_and_twist(sign=1):
    a, b, c, X = symbols("a b c X")
    basis = [Poly(1), X, X**2]
    matrix = [[sum(coef*(u*v).cubic_reduce().terms.get(("X",)*i, 0)
                   for u, coef in zip(basis, (a,b,c)))
               for v in basis] for i in range(3)]
    require(det3(matrix) == a**3 + 2*b**3 + 4*c**3 - 6*a*b*c,
            "algebraic norm")
    x, y, z = symbols("x y z")
    total = X*x - X**2*y + z
    model = total + (x*x+y*y)/2
    h = model + sign*model**2/2
    names = ("x", "y", "z")
    origin = dict.fromkeys(names, 0)
    for name in names:
        require(h.diff(name).at(**origin) == total.diff(name), "frequency")
    matrix = [[h.diff(i).diff(j).at(**origin) for j in names] for i in names]
    require(det3(matrix) == 1, "twist determinant")
    v = (x, y, z)
    require(sum(v[i]*matrix[i][j]*v[j] for i in range(3) for j in range(3)) ==
            x*x+y*y+total**2, "positive twist factorization")
    require(h.at(z=-(model-z)) == 0, "zero energy lift")


def resonance(sign=-1):
    # L = k' B k, H = b' B k, G = b' B b.
    L, H, G, dL, dH, N = symbols("L H G dL dH N")
    # L*v = L*b + sign*H*k. Work after clearing denominators.
    require(L*H + sign*H*L == 0, "tangency")
    vv = L*L*G + 2*sign*L*H*H + H*H*L
    bv = L*G + sign*H*H
    require(vv == L*bv, "projected twist")
    # dH and dL denote differentiation along v.
    correction = dH*L - H*dL
    phase_gradient = N*L*bv + correction
    require(phase_gradient == N*vv + correction, "phase differential")
    u, z, U, Z = symbols("u z U Z")
    # Directional differentiation of the angular part of -L*M*P.
    numerator = L*z-H*u
    require(numerator.diff("u")*U + numerator.diff("z")*Z == L*Z-H*U,
            "kick direction")
    require(numerator.at(u=0,z=0) == 0, "section value")
    # On D = 0 the gradient of D*F/L has k-contraction F.
    D, f, t = symbols("D f t")
    require(((D+t*L)*f).diff("t").at(D=0,t=0) == L*f, "sheet clock")
    require((D*f).diff("f").at(D=0) == 0, "sheet action invariance")


PERIOD = 2**128
RATIO = 2**100
LAMBDA = (F(RATIO) - F(1, RATIO)) / (2*PERIOD)
OFFSET = (F(RATIO) + F(1, RATIO)) / (2*PERIOD)


def clock(offset=OFFSET, half_width=LAMBDA/2, period=PERIOD):
    lam = LAMBDA
    require(offset > lam > 0 and offset**2 - lam**2 == F(1, period**2),
            "clock period")
    require(offset + lam < 3*lam and 3*lam < F(1, 4), "unit time arc")
    require(0 < half_width < lam, "gate isolation")
    # Tangent substitution dt = dx / (pi * ((a+l) + (a-l)x^2)).
    x = var("x")
    denominator = offset*(1+x*x)+lam*(1-x*x)
    require(denominator == (offset+lam)+(offset-lam)*x*x, "clock integral")


def curved(correction=1, kick_sign=-1):
    # A second certificate with a genuinely varying c(J).
    x, y, n = symbols("x y n")
    q = 13
    N = PERIOD
    y0 = F(1, 512)
    f = -F(1,100) - y/4 + y*y/2
    fp = f.diff("y")
    beta = -1 - y0 - fp.at(y=y0).constant()/(q*N)
    g = (x+f)**2/2 - F(7,q)*x + beta*y + y*y/2
    D = q*g.diff("x")+7
    L = q*q*g.diff("x").diff("x")
    H = q*g.diff("x").diff("y")
    require(D.at(x=-f) == 0 and L == q*q, "curved sheet")
    require(H == q*fp, "mixed derivative")
    v1 = kick_sign*fp
    require((D.diff("x")*v1+D.diff("y")).at(x=-f) == 0, "curved tangency")
    require((g.diff("x").diff("x")*g.diff("y").diff("y") -
             g.diff("x").diff("y")**2).at(x=-f) == 1, "curved convexity")
    S = (N*g.diff("y")+fp/q).at(x=-f)
    M = N+F(correction,q)
    require(S.diff("y") == M, "phase correction")
    yy = y0 + n/M
    xx = -f.at(y=yy)
    require(D.at(x=xx,y=yy) == 0, "parametric resonance")
    require(xx.diff("n")*M == v1.at(y=yy), "curved generator")
    require(S.at(y=yy) == -N+n, "integer phase for all kicks")
    require(yy.at(n=N//16).constant() < F(1,8), "curved range")


def cube_interval(bits=240):
    low, high = 2**bits, 2**(bits+1)
    target = 2 << (3*bits)
    while high - low > 1:
        mid = (low+high)//2
        if mid**3 < target:
            low = mid
        else:
            high = mid
    return F(low, 2**bits), F(high, 2**bits)


def enclose(poly, bounds):
    lo, hi = bounds
    require(0 < lo < hi and lo**3 < 2 < hi**3, "root enclosure")
    left = right = F(0)
    for m, c in poly.cubic_reduce().terms.items():
        a, b = c * lo**len(m), c * hi**len(m)
        left += min(a,b)
        right += max(a,b)
    return left, right


def inside(pair, left, right, name):
    require(left < pair[0] <= pair[1] < right, name)


def fixed_distance(kicks=PERIOD//128, delta=F(1,PERIOD), phase=0,
                   bounds=None, p=63):
    if bounds is None:
        bounds = cube_interval()
    X, n = symbols("X n")
    N = PERIOD
    alpha, beta = X, -X*X
    x = F(63,50)-alpha
    require(50*(alpha+x)-p == 0, "initial divisor")
    inside(enclose(x, bounds), F(78,10**6), F(80,10**6), "positive first action")
    # This signed integer chooses the first allowed return phase.
    j = -540057125901961694081759686441399827479
    y = (F(j)+phase)/N - beta + delta*n
    y0 = y.at(n=0)
    inside(enclose(y0-4*x, bounds), 0, F(1,N), "initial action window")
    require(N*(beta+y) == j+n, "integer phase recurrence")
    require(delta > 0 and 0 < kicks < N, "forward time budget")
    z = -(alpha*x + beta*y + (x*x+y*y)/2)
    # y increases, and dz/dy stays positive over the whole interval.
    inside(enclose(y0, bounds), F(3,10000), F(4,10000), "initial second action")
    inside(enclose(y.at(n=kicks), bounds), 0, F(1,100), "last second action")
    require(z.diff("n") == -delta*(beta+y), "lift derivative")
    inside(enclose((-beta-y).at(n=kicks), bounds), 1, 2, "lift monotonicity")
    inside(enclose(z.at(n=0), bounds), F(4,10000), F(5,10000), "positive lift")
    inside(enclose(z.at(n=kicks), bounds), 0, F(1,50), "lift range")
    rho2 = 2*(x+y+z)
    start = enclose(rho2.at(n=0), bounds)
    end = enclose(rho2.at(n=kicks), bounds)
    require(end[0] > 4*start[1], "strict doubling")
    inside(start, F(1593,10**6), F(1594,10**6), "start radius squared")
    inside(end, F(41955,10**6), F(41956,10**6), "end radius squared")
    # In model (16), omega_d=1 and Z=0, so elapsed time is 2*pi*N*kicks.
    require(8*N*kicks < N**2, "physical time bound")


def positive_coefficients(poly, name):
    require(poly.terms.get((), 0) > 0 and all(a >= 0 for a in poly.terms.values()),
            name)


def budgets(width=F(1,4), step=F(1,32), size=10):
    # Exponents of Q, with d=3+D and m <= Q^step.
    # Check uniform strict margins by nonnegative coefficients in D.
    d = 3+var("D")
    t = d
    inverse_R = d + F(1,2)
    small = size*(d+1)
    positive_coefficients(20*(d+1)-d/4-small, "Fourier size")
    positive_coefficients(Poly(width-F(1,8)), "Fourier strip")
    positive_coefficients(Poly(F(1,2)-step-width), "rotation bracket")
    positive_coefficients(small-t-2*step-2*inverse_R, "Cartesian bracket")
    positive_coefficients(small-t-step-3*inverse_R, "map displacement")
    require(F(1,16*2) <= step and F(1,16) < F(1,8), "tail versus iterations")


def log_budgets(beta_max=F(1,28), contour=128):
    # Section 3.1, uniform in d=3+D and tau=d-1+U.
    D, U, v, h = symbols("D U v h")
    d = 3+D
    tau = d-1+U
    z = tau+1
    require(12-14*beta_max > 11, "Taylor margin")
    # After multiplying by z, bound kappa*(tau+d+2)+2*beta below 6.
    positive_coefficients((6-2*beta_max)*z-2*(tau+d+2), "Lie loss")
    # With c2=beta/contour the high-mode power is at least
    # contour/16 - kappa*d. It must strictly exceed 3.
    positive_coefficients((F(contour,16)-3)*z-2*d, "contour loss")
    # Positive distance h of s below 1+z/2. Choose beta < 2*h/z.
    # v = 2*h - z*beta. Check cleared smoothing margin.
    order = 1+z/2-h
    require(z-(2*h-v)-2*(order-1) == v, "log smoothing")
    # At or above the crossover h=s-1-z/2. The derivative cost
    # in the localization exponent is at most kappa.
    require(2*(z/2+h)-z == 2*h, "endpoint localization")
    # For tau=d-1 at the endpoint in Theorem 4, z=d. The same
    # contour coefficient works with a fixed log radius Y.
    require(Poly(F(contour,16)-2-3).constant() > 0, "Beurling mode tail")
    require(2*(1+d/2) == d+2, "critical power")
    require((d+2)*(d/2+h)-d*(1+d/2+h) == 2*h, "fixed norm margin")
    # Each fixed exponential localization cost is beaten by the extra log.
    # If r <= 2^-j then log(1/r) >= j/2, from integral_1^2 (1/x) dx >= 1/2.
    for c, cost in ((F(1,100),10**6), (F(7,29),F(33,125)), (F(2),F(9))):
        j = int(4*cost/c)+1
        require(c*j/2 > 2*cost, "endpoint log absorption")


def exponents(multiplier=2):
    # Work with z=tau+1, kappa=2/z and b=min(kappa,(1+kappa)/s).
    z, s, w = symbols("z s w")
    # kappa=multiplier/z, so r^2 * (r^-kappa)^(tau+1) has
    # zero power exactly when z*2-multiplier*(tau+1) vanishes.
    tau = z-1
    require(2*z-multiplier*(tau+1) == 0, "first averaging balance")
    # Clear the denominators z and s in the width and smoothing conditions.
    # Low-s branch: s=1+z/2-w, w>=0. High-s branch: s=1+z/2+w.
    require((z-2*(s-1)).at(s=1+z/2-w) == 2*w, "full width smoothing")
    require((2*s-(z+2)).at(s=1+z/2+w) == 2*w, "shrinking tube")
    require(s*(z+2)-(z+2) == (s-1)*(z+2), "smoothing equality")
    require(((z+2)*(s-1)-z*s).at(s=1+z/2+w) == 2*w, "cutoff crossover")
    # Cauchy losses in the action extension. z >= 3, width exponent <= 2/z.
    positive_coefficients(((12-4)*z-12).at(z=3+w), "action derivatives")
    for tau, order, expected in [(2,F(1),F(2,3)), (2,F(5,2),F(2,3)),
                                 (2,F(5),F(1,3)), (4,F(7,2),F(2,5))]:
        kappa = F(2,tau+1)
        require(min(kappa,(1+kappa)/order) == expected, "quoted lower exponent")
        if order > 1:
            require(max(1/(order-1),(1+kappa)/order) == expected,
                    "quoted upper exponent")


def cutoff():
    for M in (1, 3, 11, 29):
        acc = 1
        for j in range(1, 101):
            acc *= M+j
            require(acc*factorial(M) == factorial(M+j), "cutoff derivative product")
            require(acc <= (2**(M+j))*factorial(j), "cutoff binomial bound")


def main():
    print("PC-15848 | exact algebra and interval certificates")
    cases = [
        ("cubic norm, twist and energy factor", arithmetic_and_twist),
        ("resonant vector and Hamiltonian kick", resonance),
        ("rational clock period and gate separation", clock),
        ("curved sheet, symbolic action and phase in the kick number", curved),
        ("positive actions and radius doubling over 2^121 kicks", fixed_distance),
        ("second averaging powers for every d >= 3", budgets),
        ("logarithmic normalization and endpoint localization", log_budgets),
        ("smoothing and sharpness exponents", exponents),
        ("cutoff product checks", cutoff),
    ]
    for label, fn in cases:
        fn()
        print("PASS", label)
    print("N = 2^128 | physical time < N^2")
    print("initial radius squared in (1593, 1594) / 1000000")
    print("final radius squared in (41955, 41956) / 1000000")
    mutations = [
        ("twist determinant", lambda: arithmetic_and_twist(sign=-1)),
        ("tangency", lambda: resonance(sign=1)),
        ("clock period", lambda: clock(period=PERIOD+1)),
        ("gate isolation", lambda: clock(half_width=2*LAMBDA)),
        ("phase correction", lambda: curved(correction=0)),
        ("curved tangency", lambda: curved(kick_sign=1)),
        ("root enclosure", lambda: fixed_distance(bounds=(F(5,4),F(1251,1000)))),
        ("initial divisor", lambda: fixed_distance(p=62)),
        ("integer phase recurrence", lambda: fixed_distance(delta=F(1,PERIOD+1))),
        ("strict doubling", lambda: fixed_distance(kicks=1)),
        ("rotation bracket", lambda: budgets(width=F(1,2))),
        ("map displacement", lambda: budgets(size=F(7,2))),
        ("Taylor margin", lambda: log_budgets(beta_max=F(1,10))),
        ("contour loss", lambda: log_budgets(contour=64)),
        ("first averaging balance", lambda: exponents(multiplier=3)),
    ]
    for condition, fn in mutations:
        try:
            fn()
        except Rejected as exc:
            if str(exc) != condition:
                raise
            print("REJECT", condition)
        else:
            raise RuntimeError("negative control passed: "+condition)
    print(f"PASS | {len(cases)} groups | {len(mutations)} negative controls rejected")
    print("Scope: finite certificates and symbolic identities. See proof.md for analysis.")


if __name__ == "__main__":
    main()
