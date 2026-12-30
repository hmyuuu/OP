"""PC-13753. Finite algebra and inequality certificates accompanying proof.md.

Only integer and rational arithmetic. No file, process or network access.
The continuum arguments and applicability to physical helium need human review.
"""

from fractions import Fraction as Q
from math import comb, factorial


class Rejected(Exception):
    pass


def need(condition, name):
    if not condition:
        raise Rejected(name)


# Sparse Weyl polynomials. A monomial is a sorted tuple of letters.
# x and D are the only noncommuting pair. Always interpret a coefficient
# as multiplying x^m D^n, with D x = x D + 1. Other letters are scalars.
class Poly:
    def __init__(self, a):
        if isinstance(a, str):
            self.terms = {(a,): Q(1)}
        elif isinstance(a, dict):
            self.terms = {k: v for k, v in a.items() if v}
        else:
            self.terms = {(): Q(a)} if a else {}

    @staticmethod
    def cast(a):
        return a if isinstance(a, Poly) else Poly(a)

    def __add__(self, other):
        out = self.terms.copy()
        for m, c in self.cast(other).terms.items():
            out[m] = out.get(m, 0) + c
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.terms.items()})

    def __sub__(self, other):
        return self + (-self.cast(other))

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        out = {}
        for left, a in self.terms.items():
            for right, b in self.cast(other).terms.items():
                d, m = left.count("D"), right.count("x")
                letters = list(left + right)
                for i in range(min(d, m) + 1):
                    if i:
                        letters.remove("D")
                        letters.remove("x")
                    key = tuple(sorted(letters))
                    c = comb(d, i) * comb(m, i) * factorial(i)
                    out[key] = out.get(key, 0) + a * b * c
        return Poly(out)

    __rmul__ = __mul__

    def __pow__(self, n):
        v = Poly(1)
        for _ in range(n):
            v = v * self
        return v


def variables(names):
    return tuple(Poly(s) for s in names.split())


def identity(lhs, rhs, label):
    need(not (Poly.cast(lhs) - rhs).terms, label)


def oscillator(p):
    x, d, w, f = variables("x D omega force")
    # One Cartesian component with force f = g F / sqrt(A).
    identity(d*x-x*d, 1, "Weyl relation")
    h = (w**2*x**2-d**2-w)*Q(1, 2) - f*x
    annihilator = w*x+p["annihilation_derivative"]*d
    identity(h*annihilator-annihilator*h, -w*annihilator+f,
             "annihilation commutator")
    identity(2*w**2*h + p["shift"]*f**2,
             (w**2*x-f-w*d)*(w**2*x-f+w*d), "oscillator square")
    # In (6), the conjugated first derivative acting on psi is the
    # unnormalized annihilator divided by omega.
    identity(w*x+d, annihilator, "vacuum cancellation")
    # lambda = g^2/(2 omega^2). Clear A^2 omega^2 (Delta+omega)^2.
    g, gap, q, norm = variables("g gap q norm")
    by_commutator = q**2*g**2*norm
    by_spectrum = p["spectral_factor"]*Q(1, 2)*g**2*q**2*norm
    identity(by_commutator, by_spectrum, "spectral prefactor")
    identity((gap+w)**2-w**2, gap**2+2*w*gap, "spectral contraction")
    # Derivative of (1+w*t)*exp(-w*t) after removing the exponential.
    tau = Poly("tau")
    identity(w-w*(1+w*tau), -w**2*tau, "time cutoff kernel")
    # In the oscillator plane J is antisymmetric, so the divergence
    # term vanishes on a symmetric Hessian of a test function.
    xx, xy, yy = variables("xx xy yy")
    hessian = ((xx, xy), (xy, yy))
    rotation = ((0, -1), (1, 0))
    identity(sum(rotation[i][j]*hessian[i][j]
                 for i in range(2) for j in range(2)), 0, "skew correction")
    # Infimum over the multiple of the joint translation.
    n, inertia, s = variables("mass inertia s")
    identity((n+inertia)*(n*(1-s)**2+inertia*s**2)-n*inertia,
             ((n+inertia)*s-n)**2, "translation optimization")
    # T^(-1) on each force amplitude and the extra T^(-1) from
    # the inverse form. Check both the power and the constant in (17).
    amp, area = variables("amp area")
    identity((2*amp)**2*area*gap**p["pin_power"],
             (2*amp**2)*(2*area*gap)*gap**2, "pin spectral moment")
    # IMS localization for one differentiated coordinate. Let chi=C,
    # sigma=S, theta'=u, value=v and derivative=r. C^2+S^2=1.
    c, t, u, v, r = variables("C S u v r")
    identity((c*r-t*u*v)**2+(t*r+c*u*v)**2,
             (c**2+t**2)*(r**2+u**2*v**2), "localization")
    # Packing Cauchy inequality, with no assumption on the counts.
    a = variables("a0 a1 a2 a3")
    identity(4*sum(z**2 for z in a)-sum(a)**2,
             sum((a[i]-a[j])**2 for i in range(4) for j in range(i)),
             "overlap sum of squares")
    # Positivity and monotonicity of the phase-selecting trial mean.
    b, v, v0 = variables("b v v0")
    identity(2*b*v*(1+b**2*v0)-2*b*v0*(1+b**2*v),
             2*b*(v-v0), "selector monotonicity")


def elementary(p):
    # Integrate the finite geometric expansion of 4/(1+x^2) on [0,1].
    # Even number of terms gives a lower bound, odd an upper bound.
    lo = sum(Q(4*(-1)**j, 2*j+1) for j in range(128))
    hi = lo+Q(4, 257)
    need(3 < lo < hi and hi**2 < 10, "pi enclosure")
    pi2 = Q(10)  # strict upper bound from here on
    # Only one representative per conjugate pair, four-square overlap.
    need(p["parseval"] >= Q(2**2, 2), "Fourier overlap")
    need(2/hi > Q(1, 2), "sinc chord")
    need(p["parseval"] / Q(1, 2)**2 <= 8, "off comparison")
    # Window slope, top triangle area and maximum sine probability.
    width = Q(1, 4)
    need(p["slope"] >= 1/width, "window slope")
    wz = 1-2*width/2
    # x in middle half of the cube gives |q x| <= pi/6.
    alpha_lo, alpha_hi = Q(1, 4), Q(1, 3)
    need(1/alpha_hi - 1 >= 2, "minimum insertion spacing")
    need(2*alpha_hi*Q(1, 4) <= Q(1, 6), "central cosine angle")
    need(2*alpha_hi*Q(1, 2) <= Q(1, 3), "outer cosine angle")
    need(Q(5, 6)**2 <= Q(3, 4), "central cosine")
    cx = (Q(5, 6)+Q(1, 2))/2
    charge = alpha_lo/3*wz*cx
    need(charge >= p["inserted_charge"], "orbital overlap")
    need(alpha_hi/3 <= Q(1, 9), "maximum insertion density")
    # Single-particle trial with or without the surface term.
    kinetic = 3*pi2/2
    need(kinetic+1-16 <= 0 and kinetic-16 <= -1, "grid trial")
    need(kinetic+1+16 <= 32, "LJ insertion cost")
    # At most four slices are cut. Account for slope pi/2, chemical
    # potential, ordinary wall and a possible selector.
    need(4*(pi2/8+16+1)+1 <= p["localization"], "slice cost")
    return pi2


def layer(p, pi2, bragg, cap, speed_ratio, trial_bound, size, fraction):
    need(bragg >= Q(1, 1024), "macroscopic weight")
    var = Q(1, 1024)/p["candidates"]/2
    need(var >= Q(1, 4096), "winning cosine variance")
    b = Q(p["trial_amplitude"])
    mean = 2*b*var/(1+b**2*var)
    need(mean >= Q(1, 64), "selector amplitude")
    q2_hi = 4*pi2/9
    cost = b**2*(p["slope"]**2+q2_hi)*cap/2
    need(cost <= trial_bound, "selector kinetic bound")
    signal = Q(1, 64)-Q(trial_bound, size)
    need(signal >= Q(1, 128), "source size threshold")
    error2 = p["spectral_factor"]*p["parseval"]*speed_ratio*cap**3
    need(error2 <= Q(1, 256)**2, "current error")
    need(signal-Q(1, 256) >= Q(1, 256), "harmonic response")
    need(Q(1, 256)/cap >= fraction, "layer fraction")


def finite_range(p, pi2):
    k, enhancement = p["core"], p["enhancement"]
    background = p["parseval"]  # eta = 1
    both = background + p["candidates"]*enhancement
    offsets = (2*2+1)**3
    need(k-Q(offsets, 2)-both > 0, "finite sector coercivity")
    need(Q(offsets, 2)+18 <= 81, "bulk mass coefficient")
    cut = 4*offsets
    need(cut == 500, "finite range offset cost")
    denom = k-cut-both
    cap = Q(3, 2)
    need(denom > 0 and k+p["localization"] <= cap*denom, "slice occupancy")
    loss = (cut+background)*cap**2+p["localization"]*cap
    bragg = p["inserted_charge"]**2-loss/enhancement
    layer(p, pi2, bragg, cap, Q(1, p["speed"]**2), 2**16,
          p["size"], Q(1, 384))
    # Distinct source-free and phase-selected loss windows in Section 5.
    sliding = 2*both*cap**2/p["fast_speed"]**2
    need(sliding < Q(1, 2**22), "unpinned deficit")
    need(Q(3**2, 4) > 2, "lower q squared")
    pinned = 2*Q(1, 128)**2/((2+p["slope"]**2)*cap)
    need(pinned > Q(1, 2**18), "selected deficit")
    need(Q(1, 2**9)-Q(1, 2**11) == Q(3, 2048), "pin gap")
    return bragg, sliding, pinned


def lennard_jones(p, pi2):
    # Interval endpoints suffice because the potential is affine in a0.
    z, d = variables("z d")  # z = r^(-6)
    for a in (1, 64):
        identity(a*(z**2-z)+16, a*(z-Q(1, 2))**2+(16-Q(a, 4)),
                 "LJ attraction")
        identity(a*(z**2-z)-Q(1, 2)*z**2+32,
                 Q(a, 2)*(z-1)**2+Q(a-1, 2)*z**2+(32-Q(a, 2)),
                 "LJ positive part")
        need(16-Q(a, 4) >= 0 and 32-Q(a, 2) >= 0, "LJ remainders")
    # Check the scale conversion on a rational interval containing 0.426.
    need(1 <= 4/Q(43, 100)**2 < 4/Q(42, 100)**2 <= 64, "scale example")
    # m >= (n/2)^(1/3)/2, close pairs >= n/2, positive part >= r^-12/2.
    power = Q(1, 2*2*3**6*2**4*2**12)
    need(power >= p["fifth_power"], "subcube packing")
    for n in range(16):
        need(-16*comb(n, 2) >= p["fifth_power"]*n**5-16*n**2,
             "small occupancy")
    identity((2*d+1)**3-(2*d-1)**3, 24*d**2+2, "shell count")
    need(24*2**2+2 <= 98, "outer shells")
    tail = 26*16+64*98*(1+Q(1, 3))
    need(tail <= p["tail"], "summable attraction")
    cut = 4*(16+p["tail"])
    need(cut <= 65600, "LJ removal")
    bulk = 16+Q(p["tail"], 2)
    need(p["fifth_power"]*2**(14*3) >= bulk and
         bulk*2**14+18 <= 2**28, "LJ bulk mass coefficient")
    cap = Q(2**58)
    enhancement = p["lj_enhancement"]
    excess = cut+p["parseval"]+p["candidates"]*enhancement+p["localization"]
    need(excess <= p["fifth_power"]*cap**3, "LJ slice occupancy")
    bragg = p["inserted_charge"]**2-(
        (cut+p["parseval"])*cap**2 + p["localization"]*cap + Q(32, 9)
    )/enhancement
    layer(p, pi2, bragg, cap, p["lj_ratio"], 2**74, 2**81, Q(1, 2**66))
    return bragg


BASE = dict(annihilation_derivative=1, shift=1, spectral_factor=2,
            pin_power=3, parseval=2, slope=4, inserted_charge=Q(1, 24),
            localization=77, candidates=2, trial_amplitude=64, core=2**25,
            enhancement=2**22, speed=2**10, size=2**23, fast_speed=2**24,
            fifth_power=Q(1, 2**28), tail=2**14, lj_enhancement=2**144,
            lj_ratio=Q(1, 2**192))

# Each mutation must be caught by its designated check. Any unexpected
# exception, wrong reason for rejection, or survivor fails the whole run.
CONTROLS = (
    ("annihilation_derivative", -1, "annihilation commutator"),
    ("shift", Q(1, 2), "oscillator square"),
    ("spectral_factor", 1, "spectral prefactor"),
    ("pin_power", 2, "pin spectral moment"),
    ("parseval", 1, "Fourier overlap"),
    ("inserted_charge", Q(1, 20), "orbital overlap"),
    ("localization", 70, "slice cost"),
    ("core", 2**22, "finite sector coercivity"),
    ("enhancement", 2**20, "macroscopic weight"),
    ("trial_amplitude", 32, "selector amplitude"),
    ("size", 2**22, "source size threshold"),
    ("speed", 2**9, "current error"),
    ("fast_speed", 2**23, "unpinned deficit"),
    ("fifth_power", Q(1, 2**27), "subcube packing"),
    ("tail", 2**13, "summable attraction"),
    ("lj_enhancement", 2**142, "macroscopic weight"),
    ("lj_ratio", Q(1, 2**191), "current error"),
)


def certify(params):
    oscillator(params)
    pi2 = elementary(params)
    first = finite_range(params, pi2)
    second = lennard_jones(params, pi2)
    return first, second


def main():
    (bragg, sliding, pinned), lj = certify(BASE)
    print("PC-13753 | Partial Result | exact rational certificate")
    print("PASS symbolic oscillator, projection, pin, localization and trial identities")
    print("PASS 9 < pi^2 < 10, cube geometry, insertion and Fourier constants")
    print("PASS finite range: t <= 3/2, sum of Bragg weights >=", bragg)
    print("PASS finite range: h*A^2 >= 2^23, layer response fraction >= 1/384")
    print("PASS fast wall: D_x(0) <=", sliding, "and selected D_x(h) >=", pinned)
    print("PASS Lennard-Jones: t <= 2^58, sum of Bragg weights >=", lj)
    print("PASS Lennard-Jones: h*A^2 >= 2^81, layer response fraction >= 2^-66")
    print("PASS both models: selected density >= 1/128, three y responses >= 1/256")
    for key, value, stage in CONTROLS:
        need(BASE[key] != value, "ineffective control")
        try:
            certify(dict(BASE, **{key: value}))
        except Rejected as failure:
            need(str(failure) == stage, "unexpected control failure: "+key+" / "+str(failure))
            print("REJECT", key, "->", value, "|", stage)
        else:
            raise Rejected("mutation survived: "+key)
    print("PASS", len(CONTROLS), "of", len(CONTROLS), "negative controls rejected")
    print("Scope: finite algebra and constants only. Continuum reasoning is in proof.md.")


if __name__ == "__main__":
    main()
