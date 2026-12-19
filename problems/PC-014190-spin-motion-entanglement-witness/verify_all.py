#!/usr/bin/env python3
"""Reproduce the PC-14190 bounds with rational enclosures. No external data."""
import sys
from fractions import Fraction as Q
from math import isqrt

if sys.flags.optimize:
    raise SystemExit("Refusing optimized execution. Run without -O or -OO.")


def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


# Keep exact rationals in interval operations. Round outwards only when
# evaluating transcendental functions, square roots and printed enclosures.
GRID = 10**42


def lower_grid(x):
    return Q((x * GRID) // 1, GRID)


def upper_grid(x):
    return -lower_grid(-x)


def fixed(integer, places):
    sign = "-" if integer < 0 else ""
    whole, part = divmod(abs(integer), 10**places)
    return f"{sign}{whole}.{part:0{places}d}"


class I:
    def __init__(self, lo, hi=None):
        self.lo = Q(lo)
        self.hi = Q(hi) if hi is not None else self.lo
        check(self.lo <= self.hi, "reversed interval")

    def __add__(self, other):
        y = iv(other)
        return I(self.lo + y.lo, self.hi + y.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-iv(other))

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        y = iv(other)
        products = [x * z for x in (self.lo, self.hi) for z in (y.lo, y.hi)]
        return I(min(products), max(products))

    __rmul__ = __mul__

    def __truediv__(self, other):
        y = iv(other)
        check(y.lo * y.hi > 0, "division by interval containing zero")
        return self * I(1/y.hi, 1/y.lo)

    def __rtruediv__(self, other):
        return iv(other) / self

    def __pow__(self, k):
        check(type(k) is int and k >= 0, "bad power")
        result = I(1)
        for _ in range(k):
            result *= self
        return result

    def show(self, places=8):
        left = (self.lo * 10**places) // 1
        right = -((-self.hi * 10**places) // 1)
        return "[" + fixed(left, places) + ", " + fixed(right, places) + "]"


def iv(x):
    return x if isinstance(x, I) else I(x)


def inside(value, lo, hi, name):
    x = iv(value)
    check(Q(lo) < x.lo <= x.hi < Q(hi), name + " out of bounds")


def sqrt_i(x):
    x = iv(x)
    check(x.lo >= 0, "negative root")
    a = isqrt((x.lo * GRID**2) // 1)
    b = isqrt((x.hi * GRID**2) // 1) + 1
    return I(Q(a, GRID), Q(b, GRID))


def atan_inv(n):
    # Alternating arctangent series, bracket by consecutive partial sums.
    t = sum(Q((-1)**j, (2*j+1) * n**(2*j+1)) for j in range(36))
    return I(t, t + Q(1, 73*n**73))


def exp_minus(value):
    x = iv(value)
    check(0 <= x.lo <= x.hi < 30, "exponent outside implemented range")

    def bracket(r):
        # e^r, geometric upper bound starting at term 91
        term = total = Q(1)
        for j in range(1, 91):
            term = term*r/j
            total += term
        return total, total + term*r/91/(1-r/92)

    return I(lower_grid(1 / bracket(upper_grid(x.hi))[1]),
             upper_grid(1 / bracket(lower_grid(x.lo))[0]))


machin = 16*atan_inv(5) - 4*atan_inv(239)
pi = I(lower_grid(machin.lo), upper_grid(machin.hi))
inside(pi, "3.14159265358979323846", "3.14159265358979323847", "pi")
half = Q(1, 2)
quarter = Q(1, 4)


def ratio(a, w):
    return 2*w*(12*a + (7-4*a*a)*w - 5*a*w**2 - w**3)/(3*(4*(a+w)**2 - 1))


def derivative_poly(a, w):
    c = 4*a*a - 1
    return (12*a*c + 2*(7-4*a*a)*c*w - 23*a*c*w**2
            - (80*a*a+4*c)*w**3 - 44*a*w**4 - 8*w**5)


def maximum(a):
    left, right = Q(0), Q(4)
    check(a > half and derivative_poly(a, right) < 0, "bad root bracket")
    for _ in range(88):
        trial = (left + right)/2
        if derivative_poly(a, trial) > 0:
            left = trial
        else:
            right = trial
    check(derivative_poly(a, left) > 0 >= derivative_poly(a, right),
          "root not enclosed")
    w = I(left, right)
    return w, ratio(a, w)


def algebra():
    # Polynomial identities on a grid, more points than each degree after
    # clearing denominators. Check the optimized straight ramp separately
    # from the derivative used for all numerical maxima.
    for i in range(1, 11):
        a = Q(i, 2)
        for j in range(1, 11):
            w = Q(j, 3)
            v = a+w
            D = 4*v*v-1
            p = w*(12*a+(7-4*a*a)*w-5*a*w*w-w**3)
            dp = 12*a+2*(7-4*a*a)*w-15*a*w*w-4*w**3
            check(dp*D-p*8*v == derivative_poly(a, w), "derivative")
            z = a*w
            check(9*D-4*a*a*p == (4*a*a-1)*(2*z-3)**2 +
                  z*(60-24*z+20*z*z) + w*w*(36+4*z*z), "hot bound")
            r = 2*w*(1-v*w)/D
            check((r+2*w)/v-4*v*r-2*w*w == 0, "ramp derivative")
            score = (r+2*w)**2/(2*v)-2*v*r*r-2*w*w*r-2*w**3/3
            check(score == w*ratio(a, w), "optimized ramp")
            # Independent shifted-overlap and squeezed-kernel calculations.
            d, b = (a, w), (w-1, 2*a-3)
            dot = sum(x*y for x, y in zip(d, b))
            u = tuple((4*v*v*y+x)/D for x, y in zip(d, b))
            log_gain = sum((z+x)**2/(2*v)-2*v*(z-y)**2
                           for x, y, z in zip(d, b, u))
            check(log_gain == 2*v*sum((x+y)**2 for x, y in zip(d, b))/D,
                  "overlap optimizer")
            if dot == 0:
                continue
            # M = dd^T + 4 v^2 (Jb)(Jb)^T. Use its adjugate to form R.
            m = d[0]**2 + 4*v*v*b[1]**2
            n = d[1]**2 + 4*v*v*b[0]**2
            o = d[0]*d[1] - 4*v*v*b[0]*b[1]
            root = 2*v*abs(dot)
            check(m*n-o*o == root**2, "Gram determinant")
            A = v*v-quarter
            scale = 1/(2*A*root)
            r11, r22, r12 = v/A+n*scale, v/A+m*scale, -o*scale
            det = r11*r22-r12*r12
            s11, s22, s12 = v-r22/det, v-r11/det, r12/det
            check(s11 > 0 and s11*s22-s12*s12 == quarter,
                  "squeezed covariance")
            value = (m*r11+n*r22+2*o*r12)/2-2*v*sum(x*x for x in b)
            exact = v*(sum(x*x for x in d+b)+2*abs(dot))/(2*A)
            check(value == exact, "separability exponent")
    print("PASS  Exact ramp, derivative, overlap and Gaussian-mixture checks")


def pulse_score(a, delta, L):
    # Independently integrate the piecewise circular trajectory and maximize
    # the readout shift. Check agreement with the simplified formula.
    w = L*delta
    v = a+w
    D = 4*v*v-1
    unit = delta/pi
    d = 2*L*unit
    mean_x = L*unit
    mean_p = -2*unit/pi
    mean_sq = unit**2 * Q(sum((2*k+1)**2+1 for k in range(L)), L)
    raw = (2*d*d/v - 2*w*mean_sq
           + ((d/v-2*w*mean_x)**2 + (2*w*mean_p)**2)/(2*(v-quarter/v)))/w
    compact = 4/pi**2 * (ratio(a, w)+delta**2*(8*v*w/(pi**2*D)-Q(1, 3)))
    check(max(raw.lo, compact.lo) <= min(raw.hi, compact.hi), "pulse integral")
    return compact


def pulse_max(a, delta, want):
    scores = []
    L = 1
    while L*delta.lo < 4:
        scores.append(pulse_score(a, delta, L))
        L += 1
    winner = scores[want-1]
    runner = max(x.hi for i, x in enumerate(scores, 1) if i != want)
    check(winner.lo > max(0, runner), "pulse optimum not isolated")
    print(f"  L=1..{len(scores)}, unique best L={want}, K={winner.show(10)}")
    return winner


def require_violation(fringe, cost):
    if iv(fringe).lo <= iv(cost).hi:
        raise ValueError("no certified positive gap")


def reject_control(name, fringe, cost):
    check(iv(fringe).hi < iv(cost).lo, "control not strictly below threshold")
    try:
        require_violation(fringe, cost)
    except ValueError:
        print("PASS  Negative control rejected:", name)
        return
    raise ArithmeticError("false positive on " + name)


def main():
    print("PC-14190 | theoretical checks only | outward rational enclosures")
    algebra()
    check(derivative_poly(half, Q(1, 10)) < 0 and
          ratio(half, Q(1, 10**6)) > Q(".99999999999"), "cold limit")
    print("A=1/2  decreasing on w>0, limiting supremum 1")
    hot = Q(201, 2)
    root, hot_limit = maximum(hot)
    print(f"A={hot}  w*={root.show(9)}  Lambda={hot_limit.show(10)}")
    inside(hot_limit, ".00014846", ".00014847", "hot limit")
    check(hot_limit.hi < Q(3, 2)/hot**2 < Q(1, 3200), "hot no-go")
    a = Q(3, 2)
    root, limit = maximum(a)
    print(f"A={a}  w*={root.show(9)}  Lambda={limit.show(10)}")
    inside(limit, ".33547", ".33548", "one phonon")
    # The constants below are nominal input values, without uncertainty bars.
    h = Q("6.62607015e-34")
    gamma = 28*10**9  # Hz/T
    source_f = Q("17.6")
    source_m = Q("128e-6")
    source_x = sqrt_i(h/(8*pi**2*source_m*source_f))
    source_g = 2*pi*gamma*100*source_x
    source_damp = 2*pi*source_f/55
    inside(source_g, ".001073", ".001074", "source coupling")
    inside(source_damp, "2.01", "2.011", "source damping")
    print("Source single-spin ceiling at 100 T/m (1/s)", source_g.show(9),
          "  omega/Q", source_damp.show())
    f = 100000
    m = 4*pi*3500*Q("50e-9")**3/3
    x = sqrt_i(h/(8*pi**2*m*f))
    g = pi*gamma*100000*x
    eff = 2*g/pi
    inside(m*10**18, "1.83259", "1.83260", "mass")
    inside(x*10**12, "6.76705", "6.76706", "zero point motion")
    inside(g, 59526, 59527, "bare coupling")
    inside(eff, 37895, 37896, "average coupling")
    print("Design mass (1e-18 kg)", (m*10**18).show(), " x_zpf (pm)",
          (x*10**12).show())
    print("g (1/s)", g.show(4), "  g_eff (1/s)", eff.show(4))

    def threshold(z, score):
        return 100000*sqrt_i(z/score)

    for high in (True, False):
        if high:
            H, Gamma = 2*pi*20600, I(1)/Q("3.3e-6")
            print("Cross-platform stress test (no joint measurement)")
        else:
            H, Gamma = I(5000), I(10000)
            print("Conditional targets (no joint measurement)")
        delta = H/(2*f)
        z = Gamma*H/(2*g*g)
        print("  H (1/s)", H.show(3), "  Gamma (1/s)", Gamma.show(3),
              "  Gamma H/(2g^2)", z.show())
        best = pulse_max(a, delta, 1 if high else 22)
        ideal_G = threshold(z, limit)
        square_G = threshold(z, best)
        print("  G_ideal (T/m)", ideal_G.show(3), "  G_square (T/m)",
              square_G.show(3))
        if high:
            inside(ideal_G, 406176, 406177, "high ideal G")
            inside(square_G, 794617, 794618, "high square G")
            check(z.lo > limit.hi and g.hi < min(H.lo, Gamma.lo),
                  "high-rate negative control")
            print("PASS  Negative control excluded for every speed-limited path")
        else:
            inside(ideal_G, 14502, 14503, "target ideal G")
            inside(square_G, 22785, 22786, "target square G")
    L = 6
    w = L*delta
    t = Q(L, 2*f)
    v = a+w
    d = sqrt_i(2)*eff*t
    mean_sq = d*d*(Q(1, 3)+Q(1, 6*L*L))
    peak = 2*H*d*d
    check(eff.lo > max(peak.hi, 3*H.hi, Gamma.hi), "rate comparison")
    check(eff.lo > peak.hi + Gamma.hi, "joint peak comparison")
    inside(peak, 25849, 25850, "peak")
    check(pulse_score(a, delta, L).lo > z.hi, "six half periods")
    inside(d, "1.60777", "1.60778", "d")
    print("Six half periods: d", d.show(), " v", v.show(),
          "  peak fringe diffusion (1/s)", peak.show(4))

    # Exact critical variance of a common input-referred random displacement.
    mx = (2*v-w)*d
    mp = 2*w*d/(L*pi)
    R = Gamma*t + 2*a*d*d + 2*w*mean_sq
    T = mx**2 + mp**2 + d**2
    cross = mx*d
    Vcrit = (T+sqrt_i(T*T+4*R*(R+2*cross)))/(4*R)
    variance = Vcrit-v
    inside(variance, ".40694812", ".40694814", "blur threshold")
    inside(sqrt_i(variance), ".6379248", ".6379250", "blur rms")
    for blur, entangled in ((Q(".40694"), True), (Q(".40695"), False)):
        V = v+blur
        u1 = (2*V*mx+d)/(4*V*V-1)
        u2 = 2*V*mp/(4*V*V-1)
        best_log = (-R + 2*mx*u1 + 2*mp*u2 - 2*V*(u1*u1+u2*u2)
                    + ((u1+d)**2+u2*u2)/(2*V))
        check(best_log.lo > 0 if entangled else best_log.hi < 0,
              "wrong direction at blur threshold")
    print("Critical local blur variance", variance.show(9),
          "  rms", sqrt_i(variance).show(9))

    # Model-independent witness, with local Gaussian blur included.
    sigma2 = Q(1, 25)
    fringe = exp_minus(Gamma*t+2*w*mean_sq+2*sigma2*d*d)
    tail_x = 2*d/sqrt_i(v+sigma2)
    mills = exp_minus(tail_x**2/2)/(sqrt_i(2*pi)*tail_x)
    weight = Q(1, 8)
    cost = I(weight, (weight+(1/weight-weight)*mills).hi)
    gap = fringe-cost
    neg = gap/(weight+1/weight)
    require_violation(fringe, cost)
    inside(fringe, ".46353", ".46354", "fringe")
    check(mills.hi < Q(".00757") and cost.hi < Q(".18461"), "sign cost")
    check(gap.lo > Q(".2789") and neg.lo > Q(".0343"), "negativity")
    print("Blurred fringe", fringe.show(9), "  Mills upper estimate", mills.show(9))
    print("Sign cost <=", iv(cost.hi).show(7), "  gap >=", iv(gap.lo).show(7),
          "  negativity >=", iv(neg.lo).show(7))
    radius = (4+1/weight-weight)*Q(1, 100)
    check(2*exp_minus(8).hi < Q(1, 1000) and gap.lo > 2*radius,
          "Hoeffding budget")
    print("One-sided total radius", radius, "  error bound", (2*exp_minus(8)).show())
    # Higher precision bound on the actual spin contrast is unnecessary.
    smax = exp_minus(2*a*d*d+Gamma*t)
    # b = d - w*mean(d)/v, and all intermediate radii are <= d.
    bmax = d*(1+w/v)
    Ymax = 2*v*smax*bmax
    fake_norm2 = (smax**2 + 2*Ymax**2/(v-half)
                  + d*d/(v-half+d*d))
    check(smax.hi < Q(".001") and fake_norm2.hi < Q(".693"),
          "invalid separable comparison")
    print("Four-state mimic: Bloch length squared upper estimate", fake_norm2.show())
    reject_control("completely dephased spin", I(0), cost)
    # In the mimic only the transverse spin components contribute to chi.
    transverse = sqrt_i(smax**2+2*Ymax**2/(v-half))
    check(transverse.hi < Q(".004"), "mimic fringe bound")
    reject_control("separable mimic, fringe <= " + transverse.show(), I(0, transverse.hi),
                   I(weight))
    print("PASS  All analytic examples checked. No experimental claim.")


if __name__ == "__main__":
    main()
