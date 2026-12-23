#!/usr/bin/env python3
"""PC-5962. Single-threaded standard-library checks. See proof.md for the bounds."""
import math
import sys
from fractions import Fraction as Q
from typing import NamedTuple


class Case(NamedTuple):
    name: str
    phase_over_pi: str
    mfp: int                    # nm, for a 1 nm grating
    passes: int
    expected: tuple             # eta0, eta1, T, inelastic, aperture, exactly rounded
    losses: tuple               # six-place inelastic and aperture losses
    outside: str                # neither aperture nor attenuation
    equal: str                  # exact balance by final passive attenuation
    switch: tuple               # nominal (N, +1 flux) nearest to full rotation


CASES = (
    Case("carbon", "0.020", 160, 50,
         ("0.361299224327", "0.361345906912", "0.722645131239",
          "0.266854075203", "0.010500793557"), ("0.266854", "0.010501"),
         "0.455925305", "0.722598449", (100, "0.522216")),
    Case("gold", "0.058", 84, 17,
         ("0.402694196755", "0.385778593282", "0.788472790036",
          "0.180315971098", "0.031211238865"), ("0.180316", "0.031211"),
         "0.446905784", "0.771557187", (34, "0.621403")),
)
FIELDS = ("eta0", "eta1", "T_bs", "inelastic", "aperture")
TOL = 2e-13                 # only for comparison with floating-point calculations
ZERO, ONE = (Q(0), Q(0)), (Q(1), Q(1))


def require(condition, message):
    if not condition:
        print("FAIL " + message)
        sys.exit(1)


# Exact closed intervals with rational endpoints.
def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def sub(x, y):
    return x[0] - y[1], x[1] - y[0]


def mul(x, y):
    products = [a*b for a in x for b in y]
    return min(products), max(products)


def square(x):
    lo, hi = mul(x, x)
    return max(0, lo), hi


def power(x, n):
    require(0 <= x[0] <= x[1], "nonnegative base for powers")
    return x[0]**n, x[1]**n


def compact(x):
    # Round outwards once before repeated powering, keeping integers small.
    unit = 10**20
    return Q(math.floor(x[0]*unit), unit), Q(math.ceil(x[1]*unit), unit)


def alternating(term):
    """Bound S_15 <= sum <= S_14, enclosing each unsigned term separately."""
    s = ZERO
    for k in range(15):
        s = (sub if k % 2 else add)(s, term(k))
    return sub(s, term(15))[0], s[1]


def atan_inverse(d):
    def term(k):
        t = Q(1, (2*k+1)*d**(2*k+1))
        return t, t
    return alternating(term)


def pi_bounds():
    return sub(mul((16, 16), atan_inverse(5)), mul((4, 4), atan_inverse(239)))


def survival_bounds(mfp):
    def term(k):
        t = Q(1, mfp**k * math.factorial(k))
        return t, t
    return compact(alternating(term))


def bessel_bounds(order, x, derivative=False):
    """Power series for J0, J1 or J1' on [0, 2]."""
    require(0 <= x[0] <= x[1] <= 2 and order in (0, 1)
            and (not derivative or order == 1), "series domain")

    def term(k):
        m = 2*k + order
        c = Q(m if derivative else 1, 2**m * math.factorial(k) * math.factorial(k+order))
        return mul((c, c), power(x, m - int(derivative)))
    return alternating(term)


def certify_rounding(interval, digits, label):
    half = Q(1, 2*10**len(digits.split(".")[1]))
    require(Q(digits)-half < interval[0] <= interval[1] < Q(digits)+half,
            label + " exact rounding to " + digits)


def material_bounds(case):
    """Enclose the analytic solution using (a+ib)^n, u^n and a geometric sum."""
    n = case.passes
    c = Q(case.phase_over_pi)/2
    x = mul((c, c), pi_bounds())
    a, b = (compact(bessel_bounds(i, x)) for i in (0, 1))
    u = survival_bounds(case.mfp)
    d = add(square(a), square(b))
    r = mul(u, d)
    require(0 < r[0] <= r[1] < 1 and d[1] < 1, "contractive pass")
    geometric = tuple((1-z**n)/(1-z) for z in r)  # increasing in z >= 0
    inel = mul(sub(ONE, u), geometric)
    aperture = mul(mul(u, sub(ONE, d)), geometric)
    total = power(r, n)

    # Passive trimming at each candidate N. Bound every later N by r^(n+2).
    re, im = ONE, ZERO
    trimmed = []
    selected = None
    for k in range(n+2):
        e0, e1 = mul(power(u, k), square(re)), mul(power(u, k), square(im))
        if k == n:
            selected = (e0, e1, total, inel, aperture)
        trimmed.append((2*min(e0[0], e1[0]), 2*min(e0[1], e1[1])))
        re, im = sub(mul(a, re), mul(b, im)), add(mul(b, re), mul(a, im))
    runner = max((k for k in range(n+2) if k != n), key=lambda k: trimmed[k][1])
    tail = power(r, n+2)[1]
    require(trimmed[n][0] > max(trimmed[runner][1], tail), "global trim optimum")
    certify_rounding(trimmed[n], case.equal, case.name + " equal throughput")
    for label, bounds, expected in zip(FIELDS, selected, case.expected):
        certify_rounding(bounds, expected, case.name + " " + label)
    for label, bounds, expected in zip(FIELDS[3:], selected[3:], case.losses):
        certify_rounding(bounds, expected, case.name + " " + label)
    print(f"  passive balance best_N={n} T_equal={case.equal} "
          f"other_N<={n+1} upper={math.ceil(trimmed[runner][1]*10**6)/1e6:.6f} "
          f"tail_N>={n+2} upper={math.ceil(tail*10**6)/1e6:.6f}")
    return selected


def j(order, x):
    """Independent floating-point evaluation at small arguments."""
    terms = [(x/2)**order / math.factorial(order)]
    for k in range(1, 24):
        terms.append(-terms[-1] * x*x / (4*k*(k+order)))
    return math.fsum(terms)


def propagate(a, b, u, n):
    """Scatter, attenuate, then project. Include the last pass's aperture."""
    q = math.sqrt(u)
    z, w = 1.0, 0.0
    inel, aperture = [], []
    for k in range(n):
        entering = z*z + w*w
        # The full phase grating is unitary. All orders survive attenuation with u.
        after_material = entering * u
        z, w = q*(a*z - b*w), q*(b*z + a*w)
        retained = z*z + w*w
        inel.append(entering - after_material)
        aperture.append(after_material - retained)
        require(0 <= retained <= after_material <= entering, f"pass {k+1} flux")
        require(abs(retained + math.fsum(inel) + math.fsum(aperture) - 1) < TOL,
                f"pass {k+1} conservation")
    return z*z, w*w, z*z+w*w, math.fsum(inel), math.fsum(aperture)


def material(case, old_budget=False):
    n = case.passes
    x = float(case.phase_over_pi)*math.pi/2
    a, b = j(0, x), j(1, x)
    u = math.exp(-1/case.mfp)
    theta = math.atan2(b, a)
    crossing = math.pi/(4*theta)
    print(f"{case.name} N={n} A/pi={case.phase_over_pi} MFP_nm={case.mfp} "
          f"first_crossing={crossing:.6f}")
    require(abs(n - crossing) < 0.5, "nearest integer to first crossing")
    bounds = material_bounds(case)
    e0, e1, t, li, la = propagate(a, b, u, n)
    if old_budget:
        li, la = 1-u**n, u**n-t
    require(abs(t+li+la-1) < TOL, "final conservation")
    print(f"  eta0={e0:.12f} eta1={e1:.12f} T_bs={t:.12f}")
    print(f"  inelastic_loss={li:.12f} aperture_loss={la:.12f} "
          f"total_loss={1-t:.12f} conserved=yes")
    # The same tests see both the physical candidate and the injected old split.
    bad = []
    for label, observed, (lo, hi) in zip(FIELDS, (e0, e1, t, li, la), bounds):
        if not float(lo)-TOL <= observed <= float(hi)+TOL:
            bad.append(case.name + " " + label)
    if bad:
        return bad

    print(f"  certified_6dp inelastic={case.losses[0]} aperture={case.losses[1]}")
    d = a*a + b*b
    delta = abs(e0-e1)/t
    v = 2*math.sqrt(e0*e1)/t
    equal = 2*min(e0, e1)
    require(abs(e0 - t*math.cos(n*theta)**2) < TOL and
            abs(e1 - t*math.sin(n*theta)**2) < TOL, "rotation solution")
    require(delta < 0.022 and v > 0.9997 and abs(v*v + delta*delta-1) < TOL,
            "balance and ideal visibility")
    require(abs(equal-float(case.equal)) < 5e-10, "trimmed flux")
    outside = 1 - j(0, n*x)**2 - j(1, n*x)**2
    require(abs(outside-float(case.outside)) < 5e-10, "unfiltered outside flux")
    require(abs(t-u**n*d**n) < TOL, "scalar survival times aperture retention")
    require(1-u**n > li and u**n-t < la, "direction of old attribution error")
    high = (math.sqrt(e0)+math.sqrt(e1))**2/2
    low = (math.sqrt(e0)-math.sqrt(e1))**2/2
    require(abs((high-low)/(high+low)-v) < TOL, "fringe extrema")
    sigma90, sigma99 = [math.sqrt(2*math.log(v/target)) for target in (0.9, 0.99)]
    print(f"  delta={delta:.9f} V_ideal={v:.9f} trim_loss={abs(e0-e1):.9f}")
    print(f"  Imax={high:.9f} Imin={low:.9f} sigma90_rad={sigma90:.6f} "
          f"sigma99_rad={sigma99:.6f}")
    print(f"  no_aperture_outside_without_attenuation={outside:.9f} "
          f"no_aperture_useful_with_attenuation={u**n*(1-outside):.9f} "
          f"aperture_only_survival={d**n:.9f}")
    switch_n = round(2*crossing)
    transfer = propagate(a, b, u, switch_n)[1]
    require(switch_n == case.switch[0] and abs(transfer-float(case.switch[1])) < 5e-7,
            "nominal first switch")
    print(f"  nominal_switch_N={switch_n} eta1={transfer:.9f}")
    return []


def optical_bounds():
    left = Q("1.84118378134065930")
    right = Q("1.84118378134065931")
    require(bessel_bounds(1, (left, left), True)[0] > 0 and
            bessel_bounds(1, (right, right), True)[1] < 0, "J1' bracket")
    per_order = square(bessel_bounds(1, (left, right)))
    pair = mul((2, 2), per_order)
    certify_rounding(per_order, "0.338567139228272", "one first order")
    certify_rounding(pair, "0.677134278456545", "both first orders")
    certify_rounding(sub(ONE, pair), "0.322865721543455", "remainder")
    require(2*square(bessel_bounds(1, (Q("1.8412"),)*2))[1] < pair[0],
            "grid value strictly suboptimal")
    print("Raman-Nath J1' signs (+,-) at 1.84118378134065930 and 1.84118378134065931")
    print("  each=0.338567139228272 T_pair=0.677134278456545 other_orders=0.322865721543455")
    return left, right


def kinematics():
    rest, energy = 510.99895, 200.0
    gamma = 1+energy/rest
    speed = math.sqrt(1-1/gamma**2)
    pc = math.sqrt(energy*(energy+2*rest))
    wavelength = 1.239841984e-9/pc
    spacing = 2*wavelength/1030e-9
    require(abs(gamma-1.391390237) < 5e-10 and abs(speed-0.695314471) < 5e-10
            and abs(pc-494.367859) < 5e-7 and abs(spacing-4.8697748434e-6) < 2e-15,
            "200 keV kinematics")
    print(f"gamma={gamma:.9f} v/c={speed:.9f} pc_keV={pc:.9f} "
          f"wavelength_pm={wavelength*1e12:.9f} spacing_urad={spacing*1e6:.9f}")


def main(args):
    if sys.flags.optimize:
        print("Refusing optimized execution (-O or -OO).")
        return 2
    modes = ("--negative-control", "--negative-control-loss", "--negative-control-grid")
    if args and (len(args) != 1 or args[0] not in modes):
        print("usage: verify_all.py [" + " | ".join(modes) + "]")
        return 2
    mode = args[0] if args else ""
    print("PC-5962 | 200 keV | single-threaded Python standard library")
    kinematics()
    failures = []
    for case in CASES:
        failures.extend(material(case, mode == "--negative-control-loss"))
    left, right = optical_bounds()
    if mode == "--negative-control":
        case = CASES[1]
        x = float(case.phase_over_pi)*math.pi/2
        t = propagate(j(0, x), j(1, x), math.exp(-1/case.mfp), case.passes)[2]
        if t < 0.99:
            failures.append("gold T_bs >= 0.99")
    if mode == "--negative-control-grid" and not left < Q("1.8412") < right:
        failures.append("grid point 1.8412 is the exact maximizer")
    if failures:
        print("Rejected: " + ", ".join(failures))
        print("NEGATIVE_CONTROL_EXPECTED_FAIL" if mode else "STATUS: FAIL")
        return 1
    print("NEGATIVE_CONTROL_UNEXPECTED_PASS" if mode else "STATUS: PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
