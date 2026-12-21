#!/usr/bin/env python3
"""Independent finite checks for PC-90385, #3464. Standard library only.

Run with no arguments for the mathematical checks and negative controls.
--pinned-dir ROOT also verifies five files and checks printed intervals and
rounding. It never executes the supplied code. --mutate NAME is expected to
exit 1. These tests do not decide a functional inequality by sampling.
"""
import argparse
import hashlib
import re
import sys
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

DIGEST = {
    "submission/proof.md": "f8464046b41f4f7ec81786f49d4458efd2bf787630f9c0ea270a6a8c5df9a923",
    "submission/check.py": "e03409b15b62b988eda77d5a97a89d7793db565a144ad81c84955d438fd836fa",
    "audit.py": "432200f499f21b98d7f1f7143413e6685b981a5be607a4a9830435091f4af554",
    "check_output.txt": "7d50c47a9432c6bab6033c1cceecbda8bd26ab8e2744cf987059a6cb075041f8",
    "audit_output.txt": "017e44e698d8a0a0c9547d9241dd4f213df67a3305b852289f733043e1eb7923",
}
LAWS = (Q(19, 20), Q(99, 100), Q(9999, 10000), Q(1))
MUTATIONS = ("energy", "support", "jacobian", "active-count", "floor",
             "input-shift", "moving-scale", "frequency", "offset-sign")


class Mismatch(Exception):
    pass


def require(ok, reason):
    if not ok:
        raise Mismatch(reason)


class Interval:
    """Closed rational interval. No rounding of endpoints in any operation."""
    def __init__(self, a, b=None):
        self.lo = Q(a)
        self.hi = self.lo if b is None else Q(b)
        require(self.lo <= self.hi, "reversed interval")

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __add__(self, v):
        v = box(v)
        return Interval(self.lo + v.lo, self.hi + v.hi)

    __radd__ = __add__

    def __sub__(self, v):
        return self + (-v)

    def __rsub__(self, v):
        return (-self) + v

    def __mul__(self, v):
        v = box(v)
        products = (self.lo*v.lo, self.lo*v.hi, self.hi*v.lo, self.hi*v.hi)
        return Interval(min(products), max(products))

    __rmul__ = __mul__

    def __truediv__(self, v):
        v = box(v)
        require(v.lo > 0 or v.hi < 0, "division interval includes zero")
        return self * Interval(1/v.hi, 1/v.lo)

    def __rtruediv__(self, v):
        return box(v) / self

    def norm(self):
        return max(abs(self.lo), abs(self.hi))

    def inside(self, center, radius):
        return (self - center).norm() <= radius


def box(v):
    return v if isinstance(v, Interval) else Interval(v)


def display(v, digits=16):
    v = box(v)
    x = (v.lo+v.hi)/2
    with localcontext() as ctx:
        ctx.prec = digits
        return str(Decimal(x.numerator)/Decimal(x.denominator))


def sqrt_bound(a):
    unit = 10**105
    s = isqrt(a*unit*unit)
    return Interval(Q(s, unit), Q(s+1, unit))


def log_unit(x):
    # log x = 2 atanh(t). On [1,2], t <= 1/3. Bound the remaining
    # positive terms by a geometric series. Round out to control size.
    def ends(v):
        require(1 <= v <= 2, "log series outside [1,2]")
        t = (v-1)/(v+1)
        y, total = t, Q(0)
        for j in range(125):
            total += 2*y/(2*j+1)
            y *= t*t
        unit = 10**105
        tail = 2*y/(251*(1-t*t))
        return Q(int(total*unit), unit), Q(int((total+tail)*unit)+1, unit)
    return Interval(ends(box(x).lo)[0], ends(box(x).hi)[1])


LOG2 = log_unit(2)
LOGR = 128*LOG2
LOGLR = 6*LOG2 + log_unit(2*LOG2)
LAM = Q(7, 3)
X = 2**128
ROOT2 = sqrt_bound(2)


def simpson(fn, a, b):
    return (b-a)*(fn(a)+4*fn((a+b)/2)+fn(b))/6


def ramp(c, s):
    # Change variables to EACH output speed. The density 2y/h on its
    # support times (y-s) is quadratic, so one Simpson panel is exact.
    require(1-c < box(s).lo and box(s).hi < c, "cut outside both supports")
    d = c*(2-c)
    return sum(simpson(lambda y: 2*y*(y-s)/h, s, top)
               for h, top in [(d, Q(1)), (c*c, c)])


def split(c):
    a, b = Q(1, 4), Q(1, 2)
    phi = lambda s: ramp(c, s)+s-1
    require(phi(a) > 0 > phi(b), "root bracket")
    for _ in range(306):
        m = (a+b)/2
        if phi(m) > 0:
            a = m
        else:
            b = m
    require(phi(a) > 0 > phi(b), "lost strict root signs")
    theta = Interval(a, b)
    # Exact derivative of a cubic by Richardson extrapolation.
    def slope(h):
        return (ramp(c, theta+h)-ramp(c, theta-h))/(2*h)
    h = Q(1, 32)
    n = (slope(h)-4*slope(h/2))/3
    require(n.lo > 1 and n.hi-n.lo < Q("1e-85"), "nontransverse root")
    return theta, n


def geometry(c, mutation):
    # For a fixed normal, A,B are the two signed incoming projections.
    d = c*(2-c)
    kappa = c/(2-c) if mutation != "support" else c
    for x, t, a, b in [(7, 4, 2, -3), (3, 9, -1, 4), (5, 6, 5, 0)]:
        y2 = x*x-a*a+((1-c)*a+c*b)**2
        w2 = t*t-b*b+((1-c)*b+c*a)**2
        square = x*x+kappa*b*b-d*(a-(1-c)*b/(2-c))**2
        require(y2 == square and y2 <= x*x+kappa*t*t, "projection identity")
        require(y2+w2 == x*x+t*t-2*c*(1-c)*(a-b)**2, "pair energy")
    z2 = simpson(lambda z: 2*z**3, Q(0), Q(1))
    alpha = 2*c-1
    loss = c*(1-c)*z2  # includes 1/2 of the weak formulation
    require(loss/3 == (1-alpha**2)/(12 if mutation == "energy" else 24),
            "thermal coefficient")
    for R in (100, 1000, 10000):
        require((R-3)**2+R < (R-1)**2, "bump overshoots floor")
        # Divide by the bump mass. Use distinct core moments and allow
        # a floor of mass 1/R and second moment per unit mass R^2/3.
        mass = 1+Q(1, R)
        moment = (R-Q(7, 2))**2+Q(1, 16)+Q(R, 3)
        v = (mass-moment)/3
        u = -mass-v
        require(mass+u+v == moment+u+4*v == 0, "two constraints")
        require(abs(u)+abs(v) <= 2*R**2, "core correction size")


def finite(c, theta, power, speed_power, extra=0, cost=2,
           scale=LAM*X, lr=LOGR):
    # The cut follows from log(floor density/reference density) = 0.
    shift = (power-speed_power)*lr+extra
    cut = theta + (cost*lr-shift)/scale
    return scale*ramp(c, cut)-(scale*(1-theta)+shift)


def audit_shift(c, theta, power, speed_power):
    # Bracket the second script's finite-radius power minus its limit.
    def residual(z):
        return finite(c, theta, power+z, speed_power,
                      scale=ROOT2*(2**104), lr=104*LOG2)
    a, b = Q("-2e-29"), Q(0)
    require(residual(a).hi < 0 < residual(b).lo, "finite correction bound")
    for _ in range(40):
        m = (a+b)/2
        value = residual(m)
        if value.hi < 0:
            a = m
        else:
            require(value.lo > 0, "undecided correction sign")
            b = m
    # The derivative w.r.t. power is (active count - 1) log R,
    # positive here since the cut is below theta and the count decreases.
    require(power.lo+a-speed_power > 2, "finite-cut monotonicity")
    return Interval(a, b)


def moving(c, theta, n, beta, power, mutation):
    # Rebuild (5), (8) and J at three speeds. Check the exact cubic
    # remainder including its sign, independently of the shell balance.
    tau = LAM*theta
    freq = 0 if mutation == "frequency" else 1
    sign = -1 if mutation == "offset-sign" else 1
    B = tau*X-(power+freq)*LOGR+sign*LOGLR
    C = B+(beta+(1 if mutation == "moving-scale" else 2))*LOGR
    d = c*(2-c)
    for z in (-1000, 0, 1000):
        scale = LAM*(X+z)
        J = scale-B-beta*LOGR
        value = scale*ramp(c, C/scale)-J
        linear = (n-1)*(tau*z-LOGLR)
        u = tau*(X+z)-C
        remainder = (1/d+1/(c*c))*u*u/scale*(theta-u/(3*scale))
        require((value-linear-remainder).norm() < Q("1e-45"),
                "transition Taylor identity")
        require(value.hi < -1 if z <= 0 else value.lo > 1,
                "transition signs")


def check(c, mutation=None):
    geometry(c, mutation)
    theta, n = split(c)
    d = c*(2-c)
    beta = 2/d
    count = (1-theta*theta)/d+1-theta*theta/(1 if mutation == "active-count" else c*c)
    require((count-n).norm() < Q("1e-84"), "count vs ramp derivative")
    q = 1-c
    volume = -1+2*q*q/(1-q*q)
    speed = volume+(0 if mutation == "jacobian" else 2)
    require(speed+1 == beta, "stationary power vs speed Jacobian")
    power = speed+2*n/(n-1)
    if c == 1:
        rt = sqrt_bound(3)
        for value, exact in [(theta, (rt-1)/2), (n, rt), (power, 4+rt)]:
            require((value-exact).norm() < Q("1e-85"), "elastic limit")
    require((power-beta-1-2/(n-1)).norm() < Q("1e-84"), "two powers disagree")
    moving(c, theta, n, beta, power, mutation)
    trial = power+(1 if mutation == "input-shift" else 0)
    cost = 1 if mutation == "floor" else 2
    gap = finite(c, theta, trial, speed, cost=cost)
    require(gap.norm() < Q("1e-30"), "finite shell balance")
    wrong = [finite(c, theta, power, speed, cost=1),
             finite(c, theta, power-2, speed),
             finite(c, theta, power+1/(n-1), speed)]
    require(wrong[0].lo > 1 and wrong[1].hi < -1 and wrong[2].lo > 1,
            "incorrect balances insufficiently separated")
    errors = []
    for sign in [-1, 1]:
        quarter = finite(c, theta, power+Q(sign, 4), speed)
        extra = sign*LOGLR
        slow = finite(c, theta, power, speed, extra)
        require((sign*quarter).lo > 1 and (sign*slow).lo > 1, "offset sign")
        errors.append((slow/extra-(n-1)).norm())
    require(max(errors) < Q("1e-30"), "slow slope")
    shift = audit_shift(c, theta, power, speed)
    print("c={} theta={} n={} p*={}".format(c, *map(display, (theta, n, power))))
    print("  |gap| <= {:.4e}  slope error <= {:.4e}  finite shift {}  width < 2e-41"
          .format(upper_decimal(gap.norm()), upper_decimal(max(errors)), display(shift, 10)))
    return theta, n, power, slow, shift


def upper_decimal(bound):
    # Return an upper bound already rounded UP to five significant figures.
    from decimal import ROUND_CEILING
    with localcontext() as ctx:
        ctx.prec = 5
        ctx.rounding = ROUND_CEILING
        return Decimal(bound.numerator)/Decimal(bound.denominator)


def compare(root, rows):
    files = {}
    for path, digest in DIGEST.items():
        p = root
        for segment in path.split("/"):
            p = p/segment
            require(not p.is_symlink(), "unexpected symlink in pinned copy")
        data = p.read_bytes()
        require(hashlib.sha256(data).hexdigest() == digest, "digest mismatch "+path)
        files[path] = data.decode("utf-8")
        print("SHA256", digest, path)
    arb = files["check_output.txt"].splitlines()
    audit = files["audit_output.txt"].splitlines()
    require(len(arb) == 9 and len(audit) == 4, "unexpected row count")
    for i, (theta, n, power, slow, shift) in enumerate(rows):
        values = re.findall(r"\[([0-9.]+) \+/- ([0-9.e+-]+)\]", " ".join(arb[2*i:2*i+2]))
        require(len(values) == 4, "unreadable Arb row")
        for v, (mid, rad) in zip([theta, n, power, slow], values):
            require(v.inside(Q(mid), Q(rad)), "outside printed Arb radius")
        c, t, root_value, _, delta = audit[i].split()
        require(Q(c) == LAWS[i], "wrong audit order")
        for v, label, digits in [(theta, t, 20), (power+shift, root_value, 20),
                                 (shift, delta, 5)]:
            place = Decimal(label).adjusted()+1-digits
            require(v.inside(Q(label), Q(10)**place/2), "audit rounding "+label)
    print("PASS all 16 printed Arb balls and 12 rounded quadrature results")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pinned-dir", type=Path)
    parser.add_argument("--mutate", choices=MUTATIONS)
    args = parser.parse_args()
    if args.mutate:
        for c in LAWS:
            check(c, args.mutate)
        return
    rows = [check(c) for c in LAWS]
    print("PASS geometry, normalization, constraints, angular and moving balances")
    print("PASS 12 wrong balances have signed distance > 1 from zero")
    if args.pinned_dir:
        compare(args.pinned_dir, rows)
    for name in MUTATIONS:
        try:
            check(LAWS[0], name)
        except Mismatch as exc:
            print("REJECT", name, "-", exc)
        else:
            raise Mismatch("surviving mutation "+name)
    print("PASS all 9 independent mutations rejected at c=19/20")
    print("Scope: finite identities and numerical bounds only. No profile sampled.")


if __name__ == "__main__":
    try:
        main()
    except (Mismatch, OSError) as exc:
        print("FAIL", exc, file=sys.stderr)
        sys.exit(1)
