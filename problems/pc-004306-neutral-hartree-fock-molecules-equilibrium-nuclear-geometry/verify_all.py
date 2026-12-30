"""Exact, offline checks for PC-4306. Run with python3 -I -B verify_all.py.

The analytic argument is in proof.md. Nothing is read from disk or the network.
A failed certificate raises CheckFailed even when Python assertions are off.
"""
from fractions import Fraction as F
from math import comb, factorial


class CheckFailed(Exception):
    pass


def require(valid, label):
    if not valid:
        raise CheckFailed(label)


# Sparse polynomial over Q. A monomial is a sorted tuple of formal symbols.
class Poly:
    def __init__(self, value):
        if isinstance(value, dict):
            self.d = {m: F(a) for m, a in value.items() if a}
        elif isinstance(value, str):
            self.d = {(value,): F(1)}
        else:
            self.d = {(): F(value)} if value else {}

    @staticmethod
    def of(v):
        return v if isinstance(v, Poly) else Poly(v)

    def __eq__(self, v):
        return self.d == self.of(v).d

    def __add__(self, v):
        out = dict(self.d)
        for m, a in self.of(v).d.items():
            out[m] = out.get(m, 0) + a
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -a for m, a in self.d.items()})

    def __sub__(self, v):
        return self + (-v)

    def __rsub__(self, v):
        return (-self) + v

    def __mul__(self, v):
        out = {}
        for m, a in self.d.items():
            for n, b in self.of(v).d.items():
                k = tuple(sorted(m + n))
                out[k] = out.get(k, 0) + a * b
        return Poly(out)

    __rmul__ = __mul__

    def __pow__(self, k):
        require(isinstance(k, int) and k >= 0, "nonnegative power")
        result = Poly(1)
        for _ in range(k):
            result = result * self
        return result

    def sub(self, **mapping):
        result = Poly(0)
        for m, a in self.d.items():
            term = Poly(a)
            for name in m:
                term *= mapping.get(name, Poly(name))
            result += term
        return result

    def deriv(self, rules):
        result = Poly(0)
        for m, a in self.d.items():
            for j, name in enumerate(m):
                if name in rules:
                    result += Poly({m[:j] + m[j+1:]: a}) * rules[name]
        return result


def variables(names):
    return tuple(Poly(n) for n in names.split())


x, p, p1, p2, p3, c2, ell = variables("x p p1 p2 p3 c2 ell")
k, beta, z, delta, m = variables("k beta z delta m")
# x=1/r, z=T/(T+r). ell represents an arbitrary angular eigenvalue.
radial = dict(x=-x*x, p=p1, p1=p2, p2=p3, z=-x*z*(1-z))


def dr(q, count=1):
    q = Poly.of(q)
    for _ in range(count):
        q = q.deriv(radial)
    return q


# Coefficients in ascending powers of d/dr, all multipliers on the left.
def compose(a, b):
    out = [Poly(0) for _ in range(len(a) + len(b) - 1)]
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            for t in range(i+1):
                out[i-t+j] += ai * comb(i, t) * dr(bj, t)
    return out


def adjoint(a):
    out = [Poly(0) for _ in a]
    for i, ai in enumerate(a):
        for j in range(i+1):
            out[j] += (-1)**i * comb(i, j) * dr(ai, i-j)
    return out


def weighted_identity(mutation=""):
    # Exact square completion in (6), including the radial integration by parts.
    potential = ell*x*x + c2 - 2*x
    conjugate = [-v for v in compose([-p, 1], [-p, 1])]
    conjugate[0] += potential
    t = (1 if mutation == "completion" else 2)*p*x
    square = [potential-p*p+t, 0, -1]
    lhs = [a-b for a, b in zip(compose(adjoint(conjugate), conjugate),
                               compose(adjoint(square), square))]
    stiffness = 4*p*p + 4*p1 - 4*p*x
    third = p3 if mutation == "third derivative" else -p3
    H = (4*p-4*p*p)*x*x + 2*dr(p*x, 2) + third - p1*p1 - 2*p*p2
    mass = 4*p*((p*p-c2)*x+p*p1) + H
    require(lhs == [mass, -dr(stiffness), -stiffness, 0, 0],
            "weighted operator identity (6)")


def tail_weights(mutation=""):
    # Clear k^2 using kp=k^2-x for h=exp(-kr) r^(1/k).
    kp = k*k-x
    monopole = 1 if mutation == "monopole" else 2
    const = k*k*(k*k - monopole*x) - kp**2 + k*dr(kp)
    require(const == (k-1)*x*x, "threshold indicial cancellation (9)")
    require(x*kp+dr(kp) == x*k*k, "subcritical multiplier")
    a = k + m*x + delta*z
    require(x*a + dr(a) == x*(k+delta*z*z), "raising weight derivative")
    d = Poly("gap")
    # Here d=k^2-c^2 is nonnegative. Check the remainder coefficientwise.
    rem = 4*a*x*(a*(k+delta*z*z)-k*k+d)-4*k*k*m*x*x
    require(all(v >= 0 for v in rem.d.values()), "threshold gain")
    # Growth of H: explicit differentiated rational cutoff terms.
    for j in range(1, 4):
        target = (-1)**j*factorial(j)*(m*x**(j+1)+delta*x**j*z*(1-z)**j)
        require(dr(a, j) == target, "uniform derivative control")


def gram_series(mutation=""):
    # Arbitrary off-diagonal block U=G-I. Powers are words U^j.
    # Even powers are block diagonal. Check the cancellation through order 12.
    coeff = [0] + [(-1)**j for j in range(1, 13)]
    if mutation == "diagonal correction":
        coeff[2] = 0
    cg = [coeff[j] + (coeff[j-1] if j else 0) for j in range(13)]
    require(cg == [0, -1] + [0]*11, "Gram cancellation")
    # Independently check exact 2 by 2 inversion with formal off-diagonal s,t.
    s, t, a, b = variables("s t a b")
    den = 1-s*t
    gram = [[1, s], [t, 1]]
    inv = [[1, -s], [-t, 1]]
    product = [[sum(inv[i][h]*gram[h][j] for h in range(2))
                for j in range(2)] for i in range(2)]
    require(product == [[den, 0], [0, den]], "inverse Gram")
    require(sum((product[i][i]-den*gram[i][i])*v
                for i, v in enumerate((a, b))) == 0, "isolated trace")


def exchange_algebra(mutation=""):
    # Formal complex components and their conjugates are independent variables.
    # Ordered cross kernel trace at x,y, compared with q(x) conjugate(q(y)).
    def entry(group, pos, spin, bar=False):
        return Poly(group+pos+str(spin)+("*" if bar else ""))

    def kernel(group, pos1, pos2, i, j):
        return entry(group, pos1, i)*entry(group, pos2, j, True)

    def overlap(pos, left, right):
        return sum(entry(left, pos, i, True)*entry(right, pos, i) for i in (0, 1))

    cross = sum(kernel("a", "y", "x", j, i)*kernel("b", "x", "y", i, j)
                for i in (0, 1) for j in (0, 1))
    qx = overlap("x", "a", "b")
    qy_bar = overlap("y", "b", "a")
    if mutation == "conjugation":
        qy_bar = overlap("y", "a", "b")
    sign = 1 if mutation == "exchange sign" else -1
    require(-cross == sign*qx*qy_bar, "complex exchange in (12)")
    # Scalar occupation transfer: the quadratic coefficient is -J.
    n, v, u, pair, h1, h2 = variables("n v u pair h1 h2")
    energy = h1*(n+u) + h2*(v-u) + pair*(n+u)*(v-u)
    require(energy.deriv({"u": 1}).deriv({"u": 1}) == -2*pair,
            "occupation rounding concavity")


def shell_identity(mutation=""):
    # Assume r>=t>0, since the kernel is symmetric. All equations clear
    # 4Rrt. Integrate the density u/(2rt) on either side of R.
    r, t, R = variables("r t R")
    hi, lo = r+t, r-t
    require(hi**2-lo**2 == 4*r*t, "radial normalization")
    for case in ("outside", "overlap", "nested"):
        mid = {"outside": hi, "overlap": R, "nested": lo}[case]
        integral = mid**2-lo**2 + 2*R*(hi-mid)
        defect = 0 if case == "outside" else (hi-R)**2
        if case == "nested" and mutation != "nested shell":
            defect -= (lo-R)**2
        require(4*r*t-integral == defect, "shell identity (13), "+case)

    # Check the powers of R from the beta integrals, for symbolic b>0.
    s_power = 2*beta
    require((beta-1)+(beta-1)+2 == s_power, "tube mass power")
    require((2*beta-1)*2+1-1 == 2*s_power-2, "shell penetration power")
    require(beta-1+beta+1-1 == s_power-1, "weighted overlap power")
    require(s_power+s_power-1 == 4*beta-1, "exchange power")


def exp_moment(j, rate):
    # Integral of t^j exp(-rate*t) on the positive half-line.
    return F(factorial(j), rate**(j+1))


def helium(mutation=""):
    # Ordered radii at exponent one, integrating the outer radius first.
    prefactor = 16 if mutation == "shell ordering" else 32
    coulomb = prefactor*(exp_moment(3, 4)/2 + exp_moment(2, 4)/4)
    require(4*exp_moment(2, 2) == 1 and coulomb == F(5, 8),
            "helium normalization and repulsion")
    a = (4-coulomb)/2
    Eupper = a*a-4*a+coulomb*a
    require(a == F(27, 16) and Eupper == F(-729, 256), "helium trial")
    one = F(-2)
    extra = -1 if mutation == "excited level" else F(-1, 2)
    # Affine lower bounds A(n) >= alpha*E + offset with E=A(2).
    bounds = [(0, 0), (0, one), (1, 0), (1, extra), (1, 2*extra)]
    margins = []
    for i in range(5):
        for j in range(5-i):
            if i == j == 2:
                continue
            alpha = bounds[i][0]+bounds[j][0]-2
            require(alpha <= 0, "helium upper bound direction")
            margin = alpha*Eupper + bounds[i][1] + bounds[j][1]
            require(margin > 0, "helium competing count")
            margins.append(margin)
    require(len(margins) == 14 and min(margins) == F(89, 256),
            "helium count enumeration")
    return min(margins)


def hydrogen(mutation=""):
    # Check the normalized two-orbital energy numerator against (17).
    s, v, j, d, ex = variables("s v j d ex")
    diag = -F(1, 2)-j
    off = -F(1, 2)*s-v
    direct = 2*diag-2*s*off + d-ex + (1+x)*(1-s*s)
    claimed = x-2*j+d+2*s*v-s*s*x-ex
    require(direct == claimed, "two-orbital wedge formula (17)")

    # Integrate over v in [-R,R]. Removing the factor exp(-u) leaves
    # u^2/2-R^2/6 for S, and u for V from 2/(u+v).
    u, R = variables("u R")
    require((u-v)*(u+v) == u*u-v*v, "inverse distance cancellation")
    def symmetric_average(poly):
        out = Poly(0)
        for word, coef in poly.d.items():
            degree = word.count("v")
            if degree % 2 == 0:
                rest = tuple(t for t in word if t != "v")
                out += Poly({rest: coef/(degree+1)})*R**degree
        return out

    def tail_integral(poly):
        # Substitute u=R+t. Integrate exp(-t) from zero to infinity.
        shifted = poly.sub(u=R+Poly("t"))
        out = Poly(0)
        for word, coef in shifted.d.items():
            rest = tuple(a for a in word if a != "t")
            out += Poly({rest: coef*exp_moment(word.count("t"), 1)})
        return out

    S = tail_integral(symmetric_average((u*u-v*v)*F(1, 2)))
    V = tail_integral(symmetric_average(u-v))
    require(S == 1+R+F(1, 3)*R**2 and V == 1+R, "S and V integrals")
    # R(1/R-J) divided by exp(-2R) = integral of 4(R+t)t exp(-2t).
    require(4*(R*exp_moment(1, 2)+exp_moment(2, 2)) == 1+R,
            "hydrogen shell potential")

    # A certificate uniform for R >= 2^20. No exponentials are evaluated.
    power = 20
    Rmin = 2**power
    frac = F(99, 100)
    require(frac*(Rmin+6) <= Rmin and 3*Rmin+9 <= 4*Rmin, "core inclusion")
    require(frac*(1-frac**2/F(3)) / 2 >= frac/F(3), "core v integral")
    # Tangent 4/3-4t/9 to 1/t on [1,2], after multiplying by t.
    tangent = F(4, 3)-F(4, 9)*u
    require(1-u*tangent == (1-F(2, 3)*u)**2, "log 2 tangent")
    log2_low = F(4, 3)-F(4, 9)*F(3, 2)
    L = (power//2-1)*log2_low
    width = F(1, 4)
    length_integral = 1 + 2*width/3
    slope_integral = 2/width
    radial_moment = exp_moment(2, 2)  # rho/R=exp(-t)
    grad = 2*length_integral/L+2*slope_integral*radial_moment/L**2
    require(L == 6 and grad == F(1, 2), "logarithmic test cost")
    mass = frac*(1-F(1, 2**6))/3
    dual_constant = 3 if mutation == "Poisson normalization" else 4
    gain = dual_constant*mass**2/grad
    inv = F(1, Rmin)
    cost = 2*(1+inv)*inv**3 + 2*(F(1, 3)+inv+inv**2)*(1+inv)
    target = F(1, 5) if mutation == "overclaimed gap" else F(1, 6)
    require(gain-cost > target, "uniform hydrogen gap (16)")
    return gain, cost


def finite_reduction(mutation=""):
    # Dominate the truncation errors with polynomial identities for Q=1+y.
    # The two-electron estimate uses 1/4 for the squared, unnormalized wedges.
    y, grad, charge_root = variables("y grad charge_root")
    Q = 1+y
    def nonnegative(poly):
        return all(a >= 0 for a in Poly.of(poly).d.values())

    # grad = sqrt(S_1), charge_root = Q sqrt(n).
    require(grad**2*F(1, 4)-2*charge_root*grad+4*charge_root**2 ==
            (grad*F(1, 2)-2*charge_root)**2, "Hardy square completion")
    require(nonnegative(6*Q**3-(Q**2+1+4*Q**3)), "initial energy bound")
    A2 = 32*Q**3
    require(nonnegative(A2-24*Q**3-4*Q), "localized gradient budget")
    require(nonnegative(3*Q**2-(Q**2+2*Q)), "IMS truncation budget")
    pair_weight = F(1, 2) if mutation == "pair weight" else F(1, 4)
    one_body = Q*(4*Q*A2)
    pair = Q**2*pair_weight*(4+4)*4*A2
    require(one_body+pair == 384*Q**5, "projection cost (20)")
    # Group cutoff neighborhoods, spectral gap and mesh gradient bounds.
    require(5-2*2 > 0 and F(3, 2)**2 > 1 and 3*F(4, 2)**2 < 4**2,
            "group separation and sine bounds using 3 < pi < 4")


def main():
    print("PC-4306 | exact offline arithmetic | no atomic data")
    weighted_identity()
    print("PASS  (6) formal differential operators, all five coefficients")
    tail_weights()
    print("PASS  (9) indicial equation, weight derivatives and nonnegative gain")
    gram_series()
    print("PASS  Gram series through degree 12 and exact two-column inverse")
    exchange_algebra()
    print("PASS  (12) complex spin exchange, occupation transfer curvature")
    shell_identity()
    print("PASS  (13) three shell regimes and symbolic scaling exponents")
    gain, cost = hydrogen()
    print("PASS  (16)-(17) parallel-spin hydrogen for R >= 2^20")
    print("      exchange coefficient >=", gain)
    print("      positive cost coefficient <=", cost)
    print("      difference > 1/6 in units of R^3 exp(-2R)")
    margin = helium()
    print("PASS  helium trial -729/256, 14 other counts, gap >=", margin)
    finite_reduction()
    print("PASS  (20)-(21) truncation and projection constants for Q >= 1")
    mutations = [
        (weighted_identity, "completion", "weighted operator identity (6)"),
        (weighted_identity, "third derivative", "weighted operator identity (6)"),
        (tail_weights, "monopole", "threshold indicial cancellation (9)"),
        (gram_series, "diagonal correction", "Gram cancellation"),
        (exchange_algebra, "conjugation", "complex exchange in (12)"),
        (exchange_algebra, "exchange sign", "complex exchange in (12)"),
        (shell_identity, "nested shell", "shell identity (13), nested"),
        (helium, "shell ordering", "helium normalization and repulsion"),
        (helium, "excited level", "helium competing count"),
        (hydrogen, "Poisson normalization", "uniform hydrogen gap (16)"),
        (hydrogen, "overclaimed gap", "uniform hydrogen gap (16)"),
        (finite_reduction, "pair weight", "projection cost (20)"),
    ]
    for check, change, expected in mutations:
        try:
            check(change)
        except CheckFailed as error:
            require(str(error) == expected, "unexpected failure: "+change)
            print("REJECT", change, "|", error)
        else:
            raise CheckFailed("mutation survived: "+change)
    print("PASS  all", len(mutations), "mutations rejected for the expected reasons")
    print("Scope: finite identities and bounds only. Analytic proof requires review.")


if __name__ == "__main__":
    main()
