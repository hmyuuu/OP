"""Exact finite certificates for PC-12919. The analytic proof is in proof.md.

Uses only fractions and integer arithmetic. No input files, random numbers,
external programs, network access or worker threads are needed.
"""
from fractions import Fraction as Q


class Rejected(Exception):
    """An arithmetic certificate did not pass its stated test."""


def require(ok, reason):
    if not ok:
        raise Rejected(reason)


class Poly:
    """Sparse polynomial over Q. A monomial is a sorted tuple of names."""

    def __init__(self, value):
        if isinstance(value, dict):
            self.data = {k: Q(v) for k, v in value.items() if v}
        elif isinstance(value, str):
            self.data = {(value,): Q(1)}
        else:
            self.data = {(): Q(value)} if value else {}

    @staticmethod
    def of(a):
        return a if isinstance(a, Poly) else Poly(a)

    def __add__(self, other):
        d = self.data.copy()
        for k, v in self.of(other).data.items():
            d[k] = d.get(k, 0) + v
        return Poly(d)

    __radd__ = __add__

    def __mul__(self, other):
        d = {}
        for i, a in self.data.items():
            for j, b in self.of(other).data.items():
                k = tuple(sorted(i + j))
                d[k] = d.get(k, 0) + a*b
        return Poly(d)

    __rmul__ = __mul__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, other):
        return self + (-self.of(other))

    def __rsub__(self, other):
        return self.of(other) - self

    def __pow__(self, n):
        require(isinstance(n, int) and n >= 0, "polynomial exponent")
        result = Poly(1)
        for _ in range(n):
            result *= self
        return result

    def derivative(self, name):
        d = {}
        for k, v in self.data.items():
            if name in k:
                reduced = list(k)
                reduced.remove(name)
                d[tuple(reduced)] = k.count(name)*v
        return Poly(d)

    def zero(self, code):
        require(not self.data, code)

    def nonnegative_on_orthant(self, code):
        # Sufficient certificate, only called for nonnegative variables.
        require(all(v >= 0 for v in self.data.values()), code)


def variables(names):
    return tuple(Poly(name) for name in names.split())


def scales(alpha=Q(5, 21), potential=Q(4, 3), packet=Q(3, 2)):
    # s = Z^-x, up to a constant. All powers below are affine in x.
    # The two endpoints therefore certify the entire interval.
    beta = Q(1, 3)
    require(0 < alpha < beta, "ordered scales")
    margins = []
    for x in [alpha, beta]:
        phase_count = 3*2*x - 3*x
        exterior = phase_count + 4*x
        require(phase_count <= 1, "insertion rank budget")
        require(2*x < 1, "kinetic nonrelativistic limit")
        require(4*x <= Q(4, 3), "exterior bounded potential")
        # Error exponents from (3), (14), (15) including the cost of W.
        unweighted_leak = (1+x)-2
        weighted_leak = (1+x)-1
        errors = [
            1 + 2*weighted_leak,
            1 + potential + unweighted_leak,
            1 + 2*x,
            phase_count + 2*x,
            phase_count + potential + unweighted_leak,
            phase_count + 4*x + (4*x-2),
        ]
        margins.extend(exterior-y for y in errors)
    require(min(margins) > 0, "strict exterior saving")
    require(1 < packet and 1+2*beta*packet < 7*beta, "TF packet width")
    require(7*alpha == Q(5, 3) and 7*beta == Q(7, 3), "matching energies")
    return "uniform power saving >= " + str(min(margins))


def kinetic(shell=Q(1, 3), weight=2):
    # Shell radius Z^shell in Compton units, with bounded mass per unit ball.
    inner = (3-weight)*shell
    outer = 1-weight*shell
    budget = Q(7, 3)
    require(2+max(inner, outer) <= budget, "coarse leakage")
    powers = (Q(5, 3), Q(4, 3))
    duals = [p/(p-1) for p in powers]
    require(all(q*weight > 3 for q in duals), "source integrability")
    improved = [(budget-2)/p for p in powers]
    require(2+max(improved) < budget, "improved leakage")
    # Nuclear integrals on [const/c,b]. Low term at outer endpoint,
    # high term at inner endpoint with the c^-3 from Young.
    q, r = duals
    require(q- (3-q)/3 == budget and r+(r-3)-3 == 2, "Young powers")
    require(budget/powers[1]+2/r < budget, "high nuclear integral")
    require((3-q)/q > 0, "vanishing inner low integral")
    require((1+budget)/2 == Q(5, 3) > budget-1, "exchange interpolation")
    return "refined leakage exponent " + str(2+max(improved)) + " < 7/3"


def spectral(leak_factor=2):
    # e is the absolute value in the target negative block, m is c^2,
    # k is the free kinetic energy. All three are nonnegative.
    e, m, k = variables("e m k")
    ((e-m) - leak_factor*e - (-e-m)).zero("negative block sign")
    ((e+m+k)**2 - m*(e+m)).nonnegative_on_orthant("insertion residual")
    # For p^2=T^2/c^2+2T, the characteristic radius at T=w
    # has a relative squared correction w/(2c^2).
    w, c = variables("w c")
    ((c**2+w)**2 - c**4 - (2*w*c**2+w**2)).zero("dispersion relation")
    return "free sign, discarded spectral weight, dispersion"


def dual(shift=-1, cross=2):
    # U is the unordered pair sum. B is sum_j Z_j B(R_j).
    U, B, G, one, direct, mu, m, N = variables("U B G h D mu Z N")
    field = U-B+G
    regular = cross*U-B
    (regular-field-(U-G)).zero("renormalized field")
    # On one atom Tr(L g)=one+2*direct+mu*N. After subtracting
    # the atomic field the residual must be mu*(N-m).
    value = one+2*direct+mu*N-direct+shift*mu*m
    (value-(one+direct)-mu*(N-m)).zero("trace multiplier")
    # In (27) the inserted pressure is gained, in (28) it is spent.
    j, extra, lost, exterior_w, extra_w = variables("j extra lost theta2 delta")
    # For an active atom J(u)=J(F)+lost and eta^2=theta^2+delta.
    ((exterior_w+extra_w)*(j+lost)-exterior_w*j).nonnegative_on_orthant(
        "pressure allocation")
    # If the discarded maximum is from the chosen pair the other survives.
    # If outside the pair, both survive. 'j' here is the smaller pair pressure.
    for survivor in [j, j+extra, 2*j+extra]:
        (survivor-j).nonnegative_on_orthant("third field")
    return "field subtraction, neutrality and pressure signs"


def phase(spin=2, pressure=Q(2, 5)):
    # Multiply by pi^2, use p_F = r and w = r^2/2.
    r = Poly("r")
    measure = Q(spin*4, 8)
    n = measure*Q(1, 3)*r**3
    j = measure*(Q(1, 2)*r**2*Q(1, 3)*r**3-Q(1, 10)*r**5)
    (n-Q(1, 3)*r**3).zero("spin multiplicity")
    (j-pressure*Q(1, 2)*r**2*n).zero("pressure coefficient")
    (j.derivative("r")-r*n).zero("pressure derivative")
    (Q(1, 2)*r**2*n-j-Q(1, 10)*r**5).zero("TF kinetic density")
    # a0 = 2^(3/2)/(3 pi^2), so A_*/pi^2 follows by squaring.
    A_over_pi2 = Q(12**2 * 3**2, 4**2 * 2**3)
    require(A_over_pi2 == Q(81, 8), "Sommerfeld normalization")
    return "spin-two pressure and derivative, A_*/pi^2 = " + str(A_over_pi2)


def ode(drift=7, potential=Q(-24, 5)):
    # Laplacian of r^-k y(log r) in dimension three:
    # r^(-k-2) (d/dtau-k+1)(d/dtau-k)y.
    k = Q(2)/(Q(3, 2)-1)
    lap = Poly("z")
    ((lap-k+1)*(lap-k)-(lap**2-drift*lap+12)).zero("radial Laplacian")
    require(12/(3*k/2-3) == k and 2 < k < 8, "enclosed charge")
    require(drift > k-1, "rigidity growth")
    # x=sqrt(y), v=y'. Differentiate the energy after multiplication by 2x.
    x, v = variables("x v")
    energy = Q(1, 2)*v**2 + 6*x**4 + potential*x**5
    acceleration = drift*v+12*(x**3-x**2)
    derivative = energy.derivative("x")*v+2*x*energy.derivative("v")*acceleration
    (derivative-2*x*drift*v**2).zero("ODE energy")
    return "radial equation, charge, Lyapunov identity and growth gap"


def overlap(radius=Q(1, 16), factor=16, derivative=2):
    # All distances here are in units of d=s. The nearest-centre lower
    # bound applies even to nuclei other than the pair.
    inner = Q(1, 4)
    near = Q(1, 2)-radius
    far = Q(1, 2)+radius
    require(near > inner and 0 < radius and far <= 1, "midpoint ball")
    require(inner**(-4) > (1-inner)**(-4), "inner dominance")
    require(far**(-4) > Q(1, 2), "pair field floor")
    # 4*pi*a0*sqrt(A_*)=12. Compute (c_*/A_*^2)^2 without irrational roots.
    gain2 = (Q(12, 3)*radius**3*Q(2, 5))**2 / 2**5
    require(gain2 == Q(1, 2*10240**2), "midpoint gain normalization")
    lower = Q(1, 15360)
    require(gain2 > lower**2, "strict pressure floor")
    # Volume of ball radius 2 times 1/(8*pi) is 4/3.
    cost = Q(4, 3)*(8+2*derivative)**2
    # L=factor*K, K>=1. K/L^7 = factor^-7 * K^-6 <= factor^-7.
    require(factor >= 2 and 2*cost/factor**7 < lower, "gain beats cutoff")
    require(cost == 192, "shell cost normalization")
    return "c_*/A_*^2 > 1/15360, shell loss < half the gain for L=16K"


def main():
    print("PC-12919 | exact finite checks | rational arithmetic")
    tests = [scales, kinetic, spectral, dual, phase, ode, overlap]
    for test in tests:
        print("PASS", test.__name__, "-", test())
    controls = [
        (scales, {"alpha": Q(2, 9)}, "strict exterior saving"),
        (scales, {"packet": 2}, "TF packet width"),
        (kinetic, {"shell": Q(1, 2)}, "coarse leakage"),
        (spectral, {"leak_factor": 1}, "negative block sign"),
        (dual, {"cross": 1}, "renormalized field"),
        (dual, {"shift": 1}, "trace multiplier"),
        (phase, {"spin": 4}, "spin multiplicity"),
        (phase, {"pressure": Q(3, 5)}, "pressure coefficient"),
        (ode, {"drift": -7}, "radial Laplacian"),
        (ode, {"potential": Q(-12, 5)}, "ODE energy"),
        (overlap, {"radius": Q(1, 4)}, "midpoint ball"),
        (overlap, {"factor": 2}, "gain beats cutoff"),
    ]
    for index, (test, change, reason) in enumerate(controls, 1):
        try:
            test(**change)
        except Rejected as exc:
            require(str(exc) == reason, "unexpected rejection " + str(exc))
            name, value = next(iter(change.items()))
            print("REJECT %02d" % index, test.__name__, name+"="+str(value), "-", reason)
        else:
            raise Rejected("negative control accepted: " + reason)
    print("OK | %d groups passed | %d mutations rejected" % (len(tests), len(controls)))
    print("Scope: finite algebra and inequalities only. Analytic arguments require review.")


if __name__ == "__main__":
    main()
