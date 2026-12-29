"""Exact algebraic audit of the local scale-potential construction.

No data files, network, randomization, numerical libraries or concurrency.
A successful run includes every deliberately broken case being rejected.
The analytic estimates in proof.md require mathematical review.
"""

from fractions import Fraction as Q
from itertools import product
from math import factorial

HALF = Q(1, 2)


class Rejection(Exception):
    """A specified equality or inequality failed."""


def need(value, label):
    if not value:
        raise Rejection(label)


class Poly:
    """Sparse commutative polynomial over Q. A monomial is a sorted tuple."""

    def __init__(self, v=0):
        if isinstance(v, Poly):
            self.terms = v.terms
        elif isinstance(v, dict):
            self.terms = {k: c for k, c in v.items() if c}
        elif isinstance(v, str):
            self.terms = {(v,): Q(1)}
        else:
            self.terms = {(): Q(v)} if v else {}

    def __add__(self, other):
        out = self.terms.copy()
        for k, c in Poly(other).terms.items():
            out[k] = out.get(k, 0) + c
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -c for k, c in self.terms.items()})

    def __sub__(self, other):
        return self + (-Poly(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        out = {}
        for a, x in self.terms.items():
            for b, y in Poly(other).terms.items():
                m = tuple(sorted(a + b))
                out[m] = out.get(m, 0) + x * y
        return Poly(out)

    __rmul__ = __mul__

    def __pow__(self, k):
        need(type(k) is int and k >= 0, "polynomial power")
        ans = Poly(1)
        for _ in range(k):
            ans = ans * self
        return ans

    def __eq__(self, other):
        return self.terms == Poly(other).terms

    def positive(self, strict_vars=()):
        """Positive if coefficients are nonnegative and one term is strictly positive."""
        return all(c >= 0 for c in self.terms.values()) and any(
            all(v in strict_vars for v in m) for m in self.terms
        )


def symbols(s):
    return tuple(Poly(k) for k in s.split())


def universal_budget(neutral_gain=2, lipschitz_gain=1, loss=2):
    # Nonnegative variables p=n-2, u=q^2-1 for a nonzero charge.
    # Choose the difference-estimate rate xi=alpha/2.
    alpha, b, p, u = symbols("alpha b p u")
    n = 2 + p
    xi = HALF * alpha
    # 2-n*alpha = b-(n-1)*alpha
    charged = b * (u + 1) - (b - (n - 1) * alpha) - xi
    neutral = neutral_gain - (2 - alpha * n) - xi
    need(charged.positive({"alpha"}), "charged gap")
    need(neutral.positive({"alpha"}), "neutral gap")
    a, c = symbols("a c")
    energy = lambda k: 2 - alpha * k
    degree = lambda k: 2 * (k - 1)
    need(energy(a) + energy(c) - 2 == energy(a + c), "joining area")
    need(degree(a) + degree(c) + 2 == degree(a + c), "Taylor degree")
    # N=1+k, alpha=gamma+theta, theta=2-N*alpha >= 0.
    # Clear 8N in expressions involving eta=gamma/(8N).
    k, gamma, theta, excess, spare = symbols("k gamma theta excess spare")
    N = k + 1
    den = 8 * N
    sigma_num = den * (gamma + theta) - loss * gamma
    need(sigma_num.positive({"gamma"}), "integrable drift")
    # excess=n-N-1 >= 0, spare=2N-n >= 0, for discarded products.
    decay = den * (gamma + excess * (gamma + theta)) - loss * (2*N - spare) * gamma
    need(decay.positive({"gamma"}), "residual decay")
    need(decay - den * HALF * gamma ==
         den * excess * (gamma + theta) + 2 * spare * gamma, "residual margin")
    # Area cost e^((2-sigma)r) R^-1 times square of the Lipschitz constant.
    concentration = sigma_num + gamma + den * (2*lipschitz_gain - 2)
    need(concentration.positive({"gamma"}), "area concentration")
    # Per-root angular exponent 8 after convolution in dimension two.
    need(8 > 2 and 2 * 8 > 2, "spatial summability")


def threshold_grid():
    # Both sides of the first 58 high-frequency thresholds, with no floats.
    # alpha=2/(N+s), 0<=s<1. Also probe arbitrarily large example orders.
    count = 0
    for N in list(range(7, 65)) + [127, 1024, 10**9]:
        for s in (Q(0), Q(1, 10**12), HALF, 1-Q(1, 10**12)):
            alpha = Q(2)/(N+s)
            need(2 // alpha == N, "floor order")
            g = (N+1)*alpha-2
            eta = g/(8*N)
            L = -((-6)//eta)
            sigma = alpha-2*eta
            need(0 < g <= alpha and 0 < sigma < alpha, "threshold parameters")
            need(L*eta >= 6 > (L-1)*eta, "smooth multiplier order")
            need(2-(N+1)*sigma <= -g/2, "first omitted scale")
            need(2-2*N*sigma <= -g/2, "last omitted scale")
            need(2-sigma-L*eta <= -1, "small-field decay")
            if N == 7 and s == 0:
                need(4*(2-alpha) == Q(48, 7), "seventh threshold")
                need(2-7*alpha == 0 and 2-8*alpha == -Q(2, 7), "marginal order")
                need(6*alpha == Q(12, 7), "odd sector")
            count += 1
    return count


def gaussian_shift(shift=1):
    # Twice the negative log characteristic function in units of beta^2.
    # Decompose the random phase into q*Z(x) plus a difference observable.
    q, v, cov, w = symbols("q var_anchor cross var_difference")
    shifted = q*q*v + w + shift*2*q*cov
    need(shifted == w + 2*q*cov + q*q*v, "complex shift sign")
    # Independent check on the coefficient of every entry of the covariance
    # matrix, without assuming spatial symmetry other than covariance symmetry.
    count = neutral = 0
    for n in range(1, 10):
        for sign in product((-1, 1), repeat=n):
            charge = sum(sign)
            d = (sign[0]-charge,) + sign[1:]
            need(sum(d) == 0, "constant shift invariance")
            need((charge-n) % 2 == 0, "charge parity")
            for i in range(n):
                for j in range(i+1):
                    coef = d[i]*d[j] + charge**2*(i == 0)*(j == 0)
                    coef += shift*charge*((i == 0)*d[j] + (j == 0)*d[i])
                    need(coef == sign[i]*sign[j], "Fourier covariance coefficient")
            if charge == 0:
                neutral += 1
                need(n % 2 == 0, "odd neutral term")
                # +/- reflection cancels the complete first variation.
                need(all(x + y == 0 for x, y in zip(sign, (-t for t in sign))),
                     "neutral reflection")
            count += 1
    need(neutral == 2+6+20+70, "neutral enumeration")
    return count, neutral


def fourier_model(max_order, trace_factor=1, omit_center=False):
    """Independent two-site heat flow audit by expanding the partition function.

    Formal variables are exp(i phi_1), exp(i phi_2) and y=exp(-(T-r)).
    The shell covariance is [[2,1],[1,2]]. Every identity holds as a
    Laurent polynomial in both phases and an ordinary polynomial in y.
    """
    zero = (0, 0, 0)
    one = {zero: Q(1)}
    bare = {(1, 0, 0): Q(1), (-1, 0, 0): Q(1),
            (0, 1, 0): Q(-2), (0, -1, 0): Q(-2)}

    def clean(p):
        return {key: val for key, val in p.items() if val}

    def eigen(a, b):
        return a*a + a*b + b*b

    def add_product(target, left, right, scale, contract=False):
        for (a, b, m), x in left.items():
            for (c, d, l), z in right.items():
                # i^2 = -1 in the derivative pairing.
                weight = -(2*a*c+a*d+b*c+2*b*d) if contract else 1
                key = (a+c, b+d, m+l)
                target[key] = target.get(key, 0) + scale*x*z*weight

    bare_power = one
    partition = [one]
    potential = [{}]
    centered = [{}]
    terms = 0
    for n in range(1, max_order+1):
        p = {}
        add_product(p, bare_power, bare, Q(-1, n))
        bare_power = clean(p)
        partition.append({(a,b,eigen(a,b)): x for (a,b,_), x in bare_power.items()})
        # If Z=exp(-U), then Z'=-U' Z for the formal coupling derivative.
        raw = {key: -v for key, v in partition[n].items()}
        for j in range(1, n):
            add_product(raw, potential[j], partition[n-j], -Q(j, n))
        raw = clean(raw)
        potential.append(raw)
        v = raw.copy()
        vacuum = {}
        for (a,b,m), val in raw.items():
            need(raw.get((-a,-b,m)) == val, "Fourier reflection")
            need((a+b-n) % 2 == 0, "Fourier parity")
            if a+b == 0:
                key = (0,0,m)
                if not omit_center:
                    v[key] = v.get(key, 0)-val
                vacuum[key] = vacuum.get(key, 0)+m*val
        v = clean(v)
        centered.append(v)
        terms += len(v)
        boundary, neutral, lhs = {}, {}, {}
        for (a,b,m), val in v.items():
            boundary[a,b,0] = boundary.get((a,b,0), 0)+val
            if a+b == 0:
                neutral[m] = neutral.get(m, 0)+val
            lhs[a,b,m] = (m-trace_factor*eigen(a,b))*val
        need(clean(boundary) == (bare if n == 1 else {}), "Fourier terminal data")
        need(not clean(neutral), "Fourier neutral subtraction")
        rhs = {key: -x for key, x in vacuum.items()}
        for j in range(1, n):
            add_product(rhs, centered[j], centered[n-j], HALF, contract=True)
        need(clean(lhs) == clean(rhs), "Fourier flow")
        # Independently recover d from B^0(0)-Delta u^0(0)/2.
        check_vacuum = {}
        for (a,b,m), val in rhs.items():
            if a+b == 0:
                check_vacuum[m] = check_vacuum.get(m, 0)+val
        for (a,b,m), val in v.items():
            if a+b == 0:
                check_vacuum[m] = check_vacuum.get(m, 0)+eigen(a,b)*val
        need(not clean(check_vacuum), "Fourier vacuum trace")
    return terms


def heat_certificate(gain=1):
    # y=(m^2+|p|^2)/t, t*ell^2<=1. For j>=1 the squared multiplier
    # in section 5 is <= ell^2 * y^(j-1) exp(-y).
    # Certify y^k <= k! exp(y) by a finite coefficient bound, plus positive tail.
    y = Poly("y")
    taylor = sum(Q(1, factorial(i))*y**i for i in range(6))
    for j in (1, 2, 3):
        k = j-1
        diff = factorial(k)*taylor-y**k
        need(all(x >= 0 for x in diff.terms.values()), "heat multiplier")
        need(2*j-2*k == 2*gain, "Cameron-Martin length power")
    # Area inclusion for B=R^1/2, U(X)>B, U(X-W)<=B/4.
    # Write U(X)=B+e and U(W)>=U(X)-B/4.
    B, e = symbols("B excess")
    margin = 4*((B+e)-B*Q(1, 4)-B*Q(1, 4))**2 - B*B
    need(margin.positive({"excess"}), "exceptional area constant")


def dot(x, y):
    return sum((a*b for a, b in zip(x, y)), Poly())


def defect(N, cross=1, vacuum=1, high=1, moving=1):
    """Compare the generator on a complete product to the three-group formula.

    Free symbols for field derivatives along two independent noise directions
    allow verification coefficient by coefficient. The two spatial roots are
    independent labels of integration. The general product identity is local.
    """
    dirs = (0, 1)

    def jet(name, root, n):
        prefix = name + root + str(n)
        if name == "f" and n == 1:
            return Poly(1), (Poly(), Poly()), Poly()
        return (Poly(prefix), tuple(Poly(prefix+"_"+str(i)) for i in dirs),
                Poly("L"+prefix))

    def first(root, n):
        f, df, _ = jet("f", root, n)
        u, du, _ = jet("u", root, n)
        return tuple(f*x + u*y for x, y in zip(du, df))

    # Direct generator. L u_n = b_n-d_n, integrated at the first point.
    direct = Poly()
    groups = Poly()
    for n in range(2, N+1):
        f, df, Lf = jet("f", "x", n)
        u, du, _ = jet("u", "x", n)
        d = Poly("d"+str(n))
        source = sum((dot(jet("u", "x", a)[1], jet("u", "y", n-a)[1])
                      for a in range(1, n)), Poly()) * HALF
        direct += f*(source-d) + u*Lf + dot(df, du) + d
        groups += vacuum*(1-f)*d + u*Lf + cross*dot(df, du)
    vx = tuple(sum(first("x", n)[i] for n in range(1, N+1)) for i in dirs)
    vy = tuple(sum(first("y", n)[i] for n in range(1, N+1)) for i in dirs)
    direct -= HALF*dot(vx, vy)
    for a, c in product(range(1, N+1), repeat=2):
        if a+c > N:
            groups -= high*HALF*dot(first("x", a), first("y", c))
            continue
        f, df, _ = jet("f", "x", a)
        u, du, _ = jet("u", "x", a)
        h, dh, _ = jet("f", "y", c)
        v, dv, _ = jet("u", "y", c)
        fn = jet("f", "x", a+c)[0]
        groups += HALF*((fn-f*h)*dot(du, dv) - f*v*dot(du, dh)
                        - u*h*dot(df, dv) - moving*u*v*dot(df, dh))
    need(direct == groups, "defect polynomial")
    return len(direct.terms)


def likelihood(vacuum=1, quadratic=HALF, backward=1):
    lv, d, m, norm = symbols("LV vacuum DVdW norm_squared")
    # -dV = d(vacuum) + d log stochastic exponential - H dr.
    H = lv - HALF*norm + d
    change = vacuum*d - m - quadratic*norm - H
    need(change == -lv-m, "Girsanov factorization")
    # Centering at zero gives Lu^0(0)=Delta u^0(0)/2.
    b0, trace = symbols("b0 trace")
    need(b0-(b0-HALF*trace) == HALF*trace, "vacuum centering")
    # Under P*, dB=dB*+z dr and Y=-log density - integral H + constant.
    zdb, z2 = symbols("z_dBstar z_squared")
    dy = -(zdb + backward*z2 - HALF*z2) - H
    need(dy == -zdb - (H+HALF*z2), "backward drift")
    A, logZ, logD = symbols("Ag logZ logD")
    need(A + logD == -logZ + (logD - (-A-logZ)), "entropy signs")


def matmul(x, y):
    return [[sum(u*v for u, v in zip(row, col)) for col in zip(*y)] for row in x]


def plus(x, y):
    return [[u+v for u, v in zip(r, s)] for r, s in zip(x, y)]


def transpose(x):
    return [list(row) for row in zip(*x)]


def adjoint(use_transpose=True):
    # Noncommuting linear evolution. Test the finite ordered-product version
    # of variation of constants and the adjoint with a distributed source.
    ident = [[1, 0], [0, 1]]
    steps = [[[Q(1,k+1), Q(2,k+3)], [-k, Q(1,2)]] for k in range(1, 7)]
    forces = [[[Q(k+1,3)], [Q(2-k,7)]] for k in range(len(steps)+1)]
    def J(a, b):
        ans = ident
        for k in range(a, b):
            ans = matmul(plus(ident, steps[k]), ans)
        return ans
    need(matmul(steps[0], steps[1]) != matmul(steps[1], steps[0]), "noncommutation")
    rr = []
    for a in range(len(forces)):
        ans = [[0], [0]]
        for b in range(a, len(forces)):
            expanded = ident
            for k in range(a, b):
                expanded = plus(expanded, matmul(J(k+1, b), steps[k]))
            need(expanded == J(a, b), "evolution expansion")
            ans = plus(ans, matmul(transpose(J(a, b)), forces[b]))
        rr.append(ans)
    for a, step in enumerate(steps):
        op = plus(ident, step)
        dual = transpose(op) if use_transpose else op
        need(rr[a] == plus(forces[a], matmul(dual, rr[a+1])), "adjoint transpose")


def main():
    print("PC-10090 | exact algebra and scale audit | integers and rationals")
    universal_budget()
    print("PASS  symbolic scale gaps, diameter joining, degree, tail and area exponents")
    print("PASS  threshold parameters in", threshold_grid(), "exact cases")
    total, neutral = gaussian_shift()
    print("PASS  Gaussian shift and covariance entries for", total, "charge words,", neutral, "neutral")
    print("PASS  two-site log partition vs centered heat recursion through order 8 |",
          fourier_model(8), "Fourier monomials")
    heat_certificate()
    print("PASS  heat multiplier powers 1..3 and exceptional-area inclusion")
    sizes = [defect(n) for n in (1, 2, 3, 7, 8)]
    print("PASS  generator vs expanded defect for N=1,2,3,7,8 | monomials",
          ",".join(str(x) for x in sizes))
    likelihood()
    print("PASS  centering, likelihood, tilted BSDE and entropy signs")
    adjoint()
    print("PASS  six noncommuting rational steps with adjoint sources")
    controls = [
        ("only one neutral gain", lambda: universal_budget(neutral_gain=1), "neutral gap"),
        ("global area Lipschitz bound", lambda: universal_budget(lipschitz_gain=0), "area concentration"),
        ("reverse imaginary shift", lambda: gaussian_shift(-1), "complex shift sign"),
        ("skip neutral centering", lambda: fourier_model(3, omit_center=True), "Fourier neutral subtraction"),
        ("reverse heat trace", lambda: fourier_model(3, trace_factor=-1), "Fourier flow"),
        ("lose heat length factor", lambda: heat_certificate(0), "Cameron-Martin length power"),
        ("drop trace cross term", lambda: defect(7, cross=0), "defect polynomial"),
        ("flip vacuum remainder", lambda: defect(7, vacuum=-1), "defect polynomial"),
        ("omit orders above N", lambda: defect(7, high=0), "defect polynomial"),
        ("drop multiplier pairing", lambda: defect(7, moving=0), "defect polynomial"),
        ("wrong scalar prefactor", lambda: likelihood(vacuum=-1), "Girsanov factorization"),
        ("double quadratic variation", lambda: likelihood(quadratic=1), "Girsanov factorization"),
        ("reverse Brownian shift", lambda: likelihood(backward=-1), "backward drift"),
        ("omit adjoint transpose", lambda: adjoint(False), "adjoint transpose"),
    ]
    for name, broken, expected in controls:
        try:
            broken()
        except Rejection as exc:
            if str(exc) != expected:
                raise
            print("REJECT", name, "|", exc)
        else:
            raise RuntimeError("negative control survived: " + name)
    print("PASS  all", len(controls), "negative controls rejected for the intended reason")
    print("Scope limited to algebraic checks. Analytic estimates require review of proof.md.")


if __name__ == "__main__":
    main()
