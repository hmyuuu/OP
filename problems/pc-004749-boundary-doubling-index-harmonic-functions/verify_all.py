"""PC-4749. Exact arithmetic certificates for the estimates in proof.md.

Python standard library only. No filesystem inputs, randomness, floats, or network.
Analytic arguments (including weak limits, traces, and mapping theorems) are
proved or invoked in the text. This file audits their algebra, constants and
selected exact examples. A failed control must raise its specified rejection.
"""
from fractions import Fraction as F
from itertools import product
from math import comb


class Rejected(Exception):
    pass


def check(value, code):
    if not value:
        raise Rejected(code)


class Poly:
    """Sparse rational polynomials, evaluated formally on a nonnegative orthant."""
    dim = 6

    def __init__(self, value):
        if isinstance(value, dict):
            self.c = {m: F(v) for m, v in value.items() if v}
        elif isinstance(value, Poly):
            self.c = value.c
        else:
            self.c = {(0,) * self.dim: F(value)} if value else {}

    @classmethod
    def var(cls, j):
        return cls({tuple(int(i == j) for i in range(cls.dim)): 1})

    def __add__(self, other):
        c = self.c.copy()
        for m, v in Poly(other).c.items():
            c[m] = c.get(m, 0) + v
        return Poly(c)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -v for m, v in self.c.items()})

    def __sub__(self, other):
        return self + (-Poly(other))

    def __rsub__(self, other):
        return Poly(other) + (-self)

    def __mul__(self, other):
        c = {}
        for m, v in self.c.items():
            for n, w in Poly(other).c.items():
                mn = tuple(i + j for i, j in zip(m, n))
                c[mn] = c.get(mn, 0) + v * w
        return Poly(c)

    __rmul__ = __mul__

    def __pow__(self, n):
        check(type(n) is int and n >= 0, "polynomial exponent")
        ans = Poly(1)
        for _ in range(n):
            ans = ans * self
        return ans

    def vanishes(self, code):
        check(not self.c, code)

    def nonnegative(self, code):
        check(all(v >= 0 for v in self.c.values()), code)


def spectral_certificate(gap=F(1, 2), bound=7, angular_sign=1):
    # Independent nonnegative variables: d-2, tau-d, k, xi^2, excess gap, tau-1.
    a, h, k, z, g, b = (Poly.var(j) for j in range(6))
    t = 2 + a + h
    lam = k * (k + a)
    m2 = z + t**2 + lam
    p2 = (t*(t+a) - angular_sign*lam - z)**2 + z*(2*t+a)**2
    lo2 = z + (t-k)**2
    hi2 = z + (t+k+a)**2
    (p2 - lo2*hi2).vanishes("spherical factorization")
    (hi2 - m2).nonnegative("large factor")
    (2*t - (t+a)).nonnegative("dual derivative")
    # tau+k+d-2 = k-tau + 2*tau + d-2 <= |k-tau| + 3*tau.
    (3*t - (2*t+a)).nonnegative("angular majorant")
    # Prove the remaining estimate on the larger set tau>=1, |k-tau|>=gap.
    t, u = 1+b, gap+g
    ((bound*t)**2 * (z+u**2) - (z+(u+3*t)**2)).nonnegative("spectral gap")


def weighted_certificate(slope_cost=56, energy_bits=20, safety=24):
    # delta <= 1/16 gives epsilon <= delta+delta^2 <= 2 delta.
    dmax = F(1, 16)
    check(1+dmax <= 2 and 2*dmax <= F(1, 2), "ellipticity")
    # Normalized to the left side of (8), the defect costs at most
    # 7*tau * 2*epsilon <= 28*tau*delta.
    check(F(7*2*2, slope_cost) <= F(1, 2), "coefficient absorption")
    eta_grad = F(2*2, 1) / F(1, 2)
    check(eta_grad**2 == 64, "Caccioppoli constant")
    cutoff = 2
    u_cost = 2 * cutoff * 2
    w_cost = 2 * cutoff
    check((14*(u_cost+w_cost*eta_grad))**2 <= 2**energy_bits,
          "cutoff energy budget")
    # log 2 = 2 atanh(1/3). After the first term, dominate 1/(2j+1)
    # by 1/3 and sum the remaining geometric series, j>=1.
    x = F(1, 3)
    lower, upper = 2*x, 2*x+2*x**3/(3*(1-x*x))
    check(F(1, 2) < lower and upper < 1, "log 2 enclosure")
    # d>=2, Q>=0, tau=d+safety+Q+rounding. Test all rounding>=0.
    a, q, rounding = (Poly.var(j) for j in range(3))
    d = 2+a
    t = d+safety+q+rounding
    beta = t + F(1, 2)*d
    (2*beta - 2*q - energy_bits - 1).nonnegative("outer absorption")
    check(2*(2**energy_bits+1) <= 2**22, "post-absorption budget")
    (16*t - (22+8*beta)).nonnegative("final logarithm")


def radii_certificate(divisor=3, outer=8, target=2):
    # Extremal slopes and largest admissible inner radius, R normalized to 1.
    delta = F(1, 16)
    S, r = F(1, 8), F(1, 64)
    check((1+delta)*4*S <= 1 and (1-delta)*S/2 >= F(1, 32),
          "outer ball inclusion")
    check(r/divisor <= S/16 and outer <= 16, "cutoff separation")
    check((1+delta)*2 <= divisor, "denominator ball inclusion")
    check((1-delta)*outer >= target*divisor, "numerator ball inclusion")
    check(2*outer <= 16, "weight radius ratio")


def comparison_certificate(rate=6, shift=F(1, 8), example_amplitude=F(1, 512)):
    # Monotone rational majorants for the two log derivatives, 0<=t<=shift.
    check(F(1, 2)+1/(1-shift) <= 2, "first derivative")
    check(1/(4-shift)+F(1, 2) <= 1, "second derivative")
    check(F(2, 3)-shift >= F(1, 2), "secant denominator")
    check(F(2+1, 1)/F(1, 2) <= rate, "secant loss")
    check(8*F(1, 64) <= shift and 4*F(1, 32) <= shift, "lift size")
    check(8*rate <= 48 and 4*rate <= 24, "iteration exponents")
    check(48*3*example_amplitude/F(2, 3) < 1, "inverse-log example")
    # Write n=1+h. Check both endpoints of each shifted radius comparison
    # j=n+i-2 and the telescoping sum for Q_n using formal log energies.
    h = Poly.var(0)
    logs = [Poly.var(i) for i in range(6)]
    total = Poly(0)
    for i in range(1, 6):
        j = 1+h+i-2
        j.nonnegative("first iteration index")
        (1+h+3-j).nonnegative("last iteration index")
        (j+2-(1+h+i)).vanishes("dyadic alignment")
        total += logs[i-1]-logs[i]
    (total-logs[0]+logs[5]).vanishes("five-step telescope")
    # In the frequency derivative, substitution D=J*F/r cancels the
    # dimension terms and gives J^2*F' >= 2r(J*int u_r^2-D^2).
    a, D, J, r, W = (Poly.var(j) for j in range(5))
    num = D*J + (a*D+2*r*W)*J - D*((a+1)*J+2*r*D)
    (num - 2*r*(J*W-D**2)).vanishes("frequency cancellation")


def propagation_certificate(steps=8, height_den=4):
    # r_k=1, u=1+L>=1. b_k=1/(32u), b_{k+1}=1/(64u).
    height = F(1, height_den)
    check(height >= F(1, 8) and height+3 <= 4 and 1+height <= F(3, 2),
          "star bridge")
    check(F(4, 64) < height/2, "interior clearance")
    check(F(steps, 64) >= height/2, "segment coverage")
    check(height+F(2, 32) <= 1, "interior containment")
    # Formal induction for a bad run: multiplying the available budget
    # by 2*C0*A covers multiplying the previous cost by A. At the first
    # step the budget pays the full bridge cost 2*C0*A.
    extra, growth, spent, slack = (Poly.var(j) for j in range(4))
    bridge = 2*(1+extra)*growth
    (bridge*(spent+slack)-growth*spent).nonnegative("run induction")
    # Independent recurrence check. A normal good step is charged factor G,
    # a bad step B=2*C0*A. All earlier products are kept for mixed histories.
    cases = 0
    for ell in range(4):
        u = 2**ell
        A = 2**(1+steps*u)
        C0 = 7+ell  # upper bound since 48<=64
        check(48*u <= 2**(C0-1), "bridge secant")
        B = 2*C0*A
        G = 2
        for flags in product((False, True), repeat=9):
            prev, interior, charged = 1, 1, 1
            for j, good in enumerate(flags):
                if good:
                    current = G*prev
                    interior = C0*(prev+current)
                    charged *= G
                else:
                    if j:
                        interior *= A
                    current = interior
                    charged *= B
                check(current <= charged, "mixed scale induction")
                prev = current
            cases += 1
    return cases


def atom_certificate(hinge_limit=4, cone_limit=10):
    # Exact infinite majorants. The first term when summing towards larger
    # s is <=2 for a hinge, <=4 for a cone. The smaller cone tail starts at <=1.
    ratio = F(1, 2)
    check(2/(1-ratio) <= hinge_limit, "hinge series")
    check((4+1)/(1-ratio) <= cone_limit, "cone series")
    # Verify the individual hinge formula in all four sign regions.
    u, v = Poly.var(0), Poly.var(1)
    for sa, sy in product((-1, 1), repeat=2):
        a, y = sa*u, sy*v
        # -|y| + |a| + sign(y)*(y-a)
        defect = -v+u+sy*(y-a)
        (defect-(2*u if sa != sy else 0)).vanishes("hinge identity")
    # The unit-vector estimate follows from the triangle inequality after
    # adding and subtracting (y-z)/b, and |b-|y-z|| <= |a-y|.
    check(F(1, 2)*(1+1)**2 == 2, "cone direction constant")
    for p in range(1, 65):
        b = F(p, 65)
        sizes = [F(1, 2**j) for j in range(22)]
        hinge = sum(2*b/s for s in sizes if b <= s)
        cone = sum(2*b/s if 2*s >= b else 2*s/b for s in sizes)
        check(hinge <= hinge_limit and cone <= cone_limit, "atom partial sums")



def power_integral(a, b, n):
    check(n != -1, "rational antiderivative")
    return (b**(n+1) - a**(n+1)) / (n+1)


def cutoff_integral(a, b, slope, intercept, exponent):
    # Integral of (slope*r+intercept)^2 r^exponent on [a,b].
    return (slope**2 * power_integral(a, b, exponent+2)
            + 2*slope*intercept * power_integral(a, b, exponent+1)
            + intercept**2 * power_integral(a, b, exponent))


def harmonic_models(alter=False):
    # h=Im(x+iy)^m on the upper half-plane. Remove pi from every integral.
    # Check the polynomial PDE and boundary condition independently of the
    # polar formula V(b)=b^(2m+2)/(2m+2) for the full odd extension.
    cases = 0
    for m in range(1, 19):
        c = [0 if j % 2 == 0 else (-1)**((j-1)//2)*comb(m, j)
             for j in range(m+1)]
        if alter and m == 3:
            c[1] += 1
        check(c[0] == 0, "Dirichlet trace")
        for j in range(m-1):
            check((m-j)*(m-j-1)*c[j]+(j+2)*(j+1)*c[j+2] == 0,
                  "harmonic polynomial")
        p = 2*m+2
        tau = F(53, 2)+5*p  # >= d+24+log(32**p) by log(2)<1
        q = int(2*tau)+2    # 2 beta in dimension 2
        n = p-1-q
        S = F(1)
        for depth in (4, 7, 13):
            s = F(1, 2**depth)
            I = (cutoff_integral(s/2, s, 2/s, -1, n)
                 + power_integral(s, S, n)
                 + cutoff_integral(S, 2*S, -1/S, 2, n))
            X = (s/2)**(-q) * (2*s)**p / p
            Y = S**(-q) * (4*S)**p / p
            check(0 < I <= 2**20*(X+Y), "exact weighted integral")
            check(2**21*Y <= I+X, "exact outer absorption")
            for b in (S/2, 8*s):
                check(b**(-q)*b**p/p <= I+X, "exact annular comparison")
            check((8*s)**p <= 2**22 * 16**q * (2*s)**p, "exact inner ratio")
            cases += 1
    # Orthogonality on the half-circle eliminates cross terms of unequal degrees.
    # A mixture also tests log convexity without equality.
    def H(r):
        return sum(F(v*v, 4*k+4)*r**(2*k+2)
                   for k, v in ((1, 1), (3, -9), (8, 7), (11, -2)))

    for j in range(10):
        r = F(1, 2**j)
        check(H(2*r)**2 < H(r)*H(4*r), "strict mixture comparison")
    return cases


def planar_certificate(factor=16):
    # Mean-value radius r/2 and enclosing disk of radius 2r.
    check((F(2)/F(1, 2))**2 <= factor, "planar ball factor")
    # Identity for the lower energy argument, with a free real mean b.
    b = Poly.var(0)
    (b**2+(1-b)**2-F(1, 2)-2*(b-F(1, 2))**2).vanishes("annular means")


def controls():
    # Each mutation is run against the same check as the positive certificate.
    # Do not accept an accidental exception or failure at a different check.
    tests = (
        ("integer resonance", lambda: spectral_certificate(gap=F(0)), "spectral gap"),
        ("wrong Laplacian sign", lambda: spectral_certificate(angular_sign=-1),
         "spherical factorization"),
        ("loose slope threshold", lambda: weighted_certificate(slope_cost=28),
         "coefficient absorption"),
        ("small cutoff budget", lambda: weighted_certificate(energy_bits=17),
         "cutoff energy budget"),
        ("no weight margin", lambda: weighted_certificate(safety=0), "outer absorption"),
        ("short outer radius", lambda: radii_certificate(outer=6), "numerator ball inclusion"),
        ("lost factor in shift", lambda: comparison_certificate(rate=3), "secant loss"),
        ("excess amplitude", lambda: comparison_certificate(example_amplitude=F(1, 128)),
         "inverse-log example"),
        ("short vertical chain", lambda: propagation_certificate(steps=7), "segment coverage"),
        ("undercounted crease", lambda: atom_certificate(hinge_limit=3), "hinge series"),
        ("undercounted vertex", lambda: atom_certificate(cone_limit=8), "cone series"),
        ("corrupted cubic", lambda: harmonic_models(alter=True), "harmonic polynomial"),
        ("missing area factor", lambda: planar_certificate(factor=4), "planar ball factor"),
    )
    for name, run, expected in tests:
        try:
            run()
        except Rejected as exc:
            check(str(exc) == expected, "unexpected rejection for " + name)
            print("REJECT", name, "-", expected)
        else:
            raise RuntimeError("negative control passed: " + name)
    return len(tests)


def main():
    print("PC-4749 | Partial Result | exact arithmetic audit")
    spectral_certificate()
    print("PASS  spherical multiplier, gap and dual norm bounds")
    weighted_certificate()
    radii_certificate()
    print("PASS  coefficient absorption, cutoff errors and physical radii")
    comparison_certificate()
    print("PASS  radial frequency, shifted secants and inverse-log exponent")
    histories = propagation_certificate()
    print("PASS  vertical propagation and", histories, "mixed scale histories")
    atom_certificate()
    print("PASS  crease and vertex estimates, infinite geometric majorants")
    models = harmonic_models()
    print("PASS ", models, "exact weighted model integrals and 10 mixture comparisons")
    planar_certificate()
    print("PASS  planar annular identity and ball conversion")
    rejected = controls()
    print("PASS ", rejected, "negative controls rejected at their intended checks")
    print("Scope | algebra and examples only; the analytic proof requires expert review.")


if __name__ == "__main__":
    main()
