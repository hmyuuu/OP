#!/usr/bin/env python3
"""Independent PC-90391 second-term checks. Standard library only, offline.

python3 -B verify_review.py
python3 -B verify_review.py --pinned-dir /path/to/ring-edge-second-term
python3 -B verify_review.py --mutate no-wave   # must exit 1

The optional directory is read only for integrity checks. Nothing there is
executed, imported or copied. See review.md for analysis of the PDE.
"""
import argparse
from fractions import Fraction as Q
from hashlib import sha256
from math import comb, isqrt
from pathlib import Path
import sys

PIN = "cddac4a11b59563d64e727597a0a2a6fe82d8cc2"
FILES = {
    "submission/proof.md": "d9a47e7d5002cd6dfbf33afff661d12174a287b8a256ab501e9c9ea579d9f130",
    "submission/enclose.py": "00adc2baf30f82a05df1a5b4e3b6baf3f869b31a71363e14d14acefc7c55b6a3",
    "check_output.txt": "c48810152b2391453e84c52f1ff4b81e7d488fd6931001d7c787e0120d013763",
    "audit.py": "77487bbe17640a813dbb1f01dcc8496f644216c58b4b45e5540d674d65858809",
    "original_scale.py": "c484dc3f602bb0a08e6042e1416b30078b43f7032d15aed4e5d33696174d4b9c",
    "audit_output.txt": "57b929bb256198b14d32a4205229944a4e8b2056e9cfe989fde9acae10882b37",
    "scale_output.txt": "c61d6505352929b77ded13fec2707453155d61559495b71f6e092a6320aa4370",
}


class Failure(Exception):
    pass


def check(ok, why):
    if not ok:
        raise Failure(why)


def pins(directory):
    for name, expected in FILES.items():
        path = directory / name
        check(not path.is_symlink() and not path.parent.is_symlink(), name)
        actual = sha256(path.read_bytes()).hexdigest()
        check(actual == expected, "pin mismatch " + name)
        print(actual, name)


# All interval endpoints are integers measured in units of 2^-128.
S = 1 << 128


class Box:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        if lo > hi:
            raise ArithmeticError("reversed interval")
        self.lo, self.hi = lo, hi

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, b):
        return Box(self.lo + b.lo, self.hi + b.hi)

    def __sub__(self, b):
        return Box(self.lo - b.hi, self.hi - b.lo)

    def __mul__(self, b):
        if isinstance(b, int):
            a, c = self.lo*b, self.hi*b
            return Box(min(a, c), max(a, c))
        v = (self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi)
        return Box(min(v)//S, -((-max(v))//S))

    def __truediv__(self, b):
        if isinstance(b, int):
            if b <= 0:
                raise ArithmeticError("nonpositive divisor")
            return Box(self.lo//b, -((-self.hi)//b))
        if b.hi < 0:
            return (-self)/(-b)
        if b.lo <= 0:
            raise ArithmeticError("interval division through zero")
        return Box(self.lo*S//(b.hi if self.lo >= 0 else b.lo),
                   -((-self.hi*S)//(b.lo if self.hi >= 0 else b.hi)))

    def sqrt(self):
        return Box(isqrt(self.lo*S), isqrt(self.hi*S)+1)

    def __str__(self):
        def decimal(n):
            a, b = divmod(abs(n), 10**14)
            return ("-" if n < 0 else "") + f"{a}.{b:014d}"
        return "[" + decimal(self.lo*10**14//S) + ", " + decimal(-((-self.hi*10**14)//S)) + "]"


def point(x):
    q = Q(x)*S
    return Box(q.numerator//q.denominator, -((-q.numerator)//q.denominator))


def overlap(a, b, why):
    check(max(a.lo, b.lo) <= min(a.hi, b.hi), why)


def inside(a, lo, hi, why):
    check(point(lo).hi < a.lo and a.hi < point(hi).lo, f"{why} {a} outside ({lo}, {hi})")


def pi_box():
    # Machin's identity. Bound each alternating series by successive sums.
    def arctan(n):
        v = sum(Q((-1)**k, (2*k+1)*n**(2*k+1)) for k in range(32))
        return Box(point(v).lo, point(v + Q(1, 65*n**65)).hi)
    return arctan(5)*16 - arctan(239)*4


def exp_box(x):
    inside(x, 0, 1, "exponential domain")
    total = term = point(1)
    for k in range(1, 33):
        term = term*x/k
        total = total + term
    return total + Box(0, (term*x/33*2).hi)  # later term ratios at most 1/34


ZERO = point(0)


def product(a, b, k):
    return sum((a[j]*b[k-j] for j in range(k+1)), ZERO)


def power(y, n, order):
    # Jet of (y - delta)^n for increments in s = 1 - 1/x.
    p = [point(1)]
    for _ in range(n):
        p.append(p[-1]*y)
    return [p[n-j]*(comb(n, j)*(-1)**j) if j <= n else ZERO for j in range(order)]


def jets(y, state, order):
    """Normalized Taylor coefficients at any point in a starting box.

    R is density. u and v are its first two derivatives w.r.t. edge e
    at fixed x. Write D=R-y^8, g=y^2-8y^7. Differentiate D R'=g R
    in e twice. D H'=y^2, D J'=-u H'/2 follow from D u=-2 exp(H).
    """
    R, u, v, H, J = ([b] for b in state)
    D, f, a, b, c, jprime, gap = [], [], [], [], [], [], []
    y2, y7, y8 = (power(y, n, order) for n in (2, 7, 8))
    g = [aa-bb*8 for aa, bb in zip(y2, y7)]

    for k in range(order):
        D.append(R[k]-y8[k])
        check(D[0].lo > 0, "D not positive on step")

        def divide(series, rhs):
            tail = sum((D[i]*series[k-i] for i in range(1, k+1)), ZERO)
            series.append((rhs-tail)/D[0])

        divide(f, product(g, R, k))
        gap.append(g[k]-f[k])
        divide(a, product(gap, u, k))
        divide(b, product(gap, v, k)-product(a, u, k)*2)
        divide(c, y2[k])
        divide(jprime, -product(u, c, k)/2)
        for values, deriv in zip((R, u, v, H, J), (f, a, b, c, jprime)):
            values.append(deriv[k]/(k+1))
    return R, u, v, H, J


def integrate(n=512, order=11):
    step = point(1)/n
    # e-dependent initial point. Use total derivatives of R_e(e) = 2 e^-8.
    state = list(map(point, (2, -2, 22, 0, 0)))
    slopes = (30, 64, 1200)
    min_D = S
    for i in range(n):
        y = point(1) - step*i
        yrange = Box((y-step).lo, y.hi)
        tube = [x+Box(-m*S, m*S)*step for x, m in zip(state, slopes)] + state[3:]
        # H and J are quadratures and never enter the RHS.
        wide = jets(yrange, tube, order)
        for row, m in zip(wide, slopes):
            check(-m*S < row[1].lo <= row[1].hi < m*S, f"tube failure on step {i}")
        min_D = min(min_D, (tube[0]-power(yrange, 8, 1)[0]).lo)
        base = jets(y, state, order-1)
        state = []
        for coeffs, remainder in zip(base, wide):
            val = remainder[order]
            for coeff in reversed(coeffs):
                val = coeff + step*val
            state.append(val)
    print(f"{n} steps, Taylor remainder order {order}, D >= {min_D*10000//S}/10000 throughout")
    return state


def edge_and_wave(fault):
    # Normalize the quadratic trace discrepancy by k^2 Y(1)^2.
    R, U, Ux, Uxx = 2, 1, -4, 20
    g = U*(1+2*Ux)
    gx = Ux*(1+2*Ux) + 2*U*Uxx
    D = R-U**2
    Rx = Q(g*R, D)
    Dx = Rx-2*U*Ux
    Rxx = (gx*R+g*Rx-Dx*Rx)/D
    ux = (g*D-g*R)*(-2)/D**2
    check((Rx, Rxx, -16-Rx, 144-Rxx-2*ux) == (-14, 150, -2, 22), "edge jets")
    G2, B2 = -Rx/2, 2*(Ux**2+U*Uxx)-Rxx/2
    curvature = (U-Dx)/D
    r = Q(-1, 2)
    offset = Q(1 if fault == "wrong-offset" else -1, 2)
    check((B2-G2)*r*r + (1-curvature)*r + offset == 0, "quadratic trace mismatch")
    check((G2*r*r-r)/2 == Q(9, 8), "height coefficient")
    # Differentiate W=c*g*A/d formally, A'=g and g'=-y*g/(2d).
    # Two coefficients below multiply y*g*A/d and g^2 respectively.
    c = Q(1 if fault == "wave-sign" else -1, 2)
    check((c/2-c/2, -c) == (0, Q(1, 2)), "similarity forcing sign")
    # Exact series check on the differentiated equation at d=1.
    # y=sqrt(d)*r removes d, with W scaled by d^(-1/2).
    size = 26
    gauss = [Q(1), Q(0)]
    for j in range(2, size):
        gauss.append(-gauss[j-2]/(2*j))
    primitive = [Q(0)] + [gauss[k-1]/k for k in range(1, size)]
    w = [c*sum(gauss[i]*primitive[k-i] for i in range(k+1)) for k in range(size)]
    check(w[0] == 0 and w[1] == -Q(1, 2), "outer slope")
    for k in range(size-2):
        lhs = -(k+1)*(k+2)*w[k+2] - (k+1)*w[k]/2
        rhs = sum(gauss[i]*(k+1-i)*gauss[k+1-i] for i in range(k+1))
        check(lhs == rhs, "outer wave coefficient " + str(k))


def work_test(fault):
    # Exact polynomial manufactured check, X=1+t/3, h=1,
    # p=(1+t)(2-x)^2, F=(1+2t)(2-x), L=1-t, x in [X,2].
    q = Q(1, 3)
    def work(t):
        length = 1-q*t
        return (1+t)*(1+2*t)*length**4/4 - (1-t)*(1+t)*length**2

    # Centered sixth-order derivative, exact for polynomials of degree <=6.
    t, h = Q(1, 4), Q(1, 20)
    derivative = sum(a*(work(t+j*h)-work(t-j*h))
                     for j, a in enumerate((0, 45, -9, 1)))/(60*h)
    l = 1-q*t
    pb, px, z, Fb, L = (1+t)*l*l, -2*(1+t)*l, l*l, (1+2*t)*l, 1-t
    rhs = (1+2*t)*l**4/4 - L*z + 2*(1+t)*l**4/4 + pb
    rhs += (1 if fault == "moving-sign" else -1)*q*Fb*pb
    if fault != "fixed-trace":
        rhs -= L*q*px
    check(derivative == rhs, "moving source derivative")


def coefficients(state, fault):
    d, u, v, H, J = state
    pi = pi_box()
    E = exp_box(H)
    Y = d/E
    overlap(d*u, -E*2, "first sensitivity")
    overlap((d*v+u*u)/(d*u), J*2-point(13), "second sensitivity")
    # Compute the inverse steady branch plus the independently derived
    # Dirichlet heat slope. No J or H is used in this route.
    c1 = -point(1)/(u*(pi*d).sqrt())
    static = -v/(u*u*u*pi*d*2)
    outer = -point(1)/(d*d*pi*u*2)
    scale = {"no-wave": 0, "double-wave": 2}.get(fault, 1)
    c2 = static + outer*scale
    if fault == "flip-first":
        c1 = -c1
    if fault == "flip-second":
        c2 = -c2
    if fault == "wrong-integral":
        J = J + point("0.000001")
    inside(d, ".82007411", ".82007414", "d")
    inside(H, ".45764500", ".45764503", "H")
    inside(J, "1.1223761", "1.1223763", "J")
    inside(c1, ".16164746", ".16164748", "c1")
    inside(c2, ".1405167", ".1405169", "C")
    inside(outer, ".0614022", ".0614023", "wave")
    inside(static, ".07911454", ".07911456", "static")
    overlap(c1, Y/((pi*d).sqrt()*2), "leading formula")
    factor = point("1.625") - J/4
    if fault == "wrong-factor":
        factor = factor + point("0.00000001")
    overlap(c2, Y*Y*factor/(pi*d), "direct coefficient vs inverse sensitivities")
    overlap(outer, Y/(pi*d*d*4), "outer scaling")
    return dict(d=d, H=H, J=J, c1=c1, C=c2, wave=outer, static=static,
                Y1=Y, S1=u, S2=v)


def reported_balls(values, directory):
    # Read the submitted output only in pin mode. The certificates above
    # do not depend on any supplied result file.
    import re
    data = (directory / "check_output.txt").read_text(encoding="utf8")
    balls = re.findall(r"\[([\d.]+) \+/- ([\d.e+-]+)\]", data)
    check(len(balls) == 12, "unexpected ball output")
    for (mid, rad), key in zip(balls, ["d", "H", "J", "c1", "C", "wave"]*2):
        inside(values[key], Q(mid)-Q(rad), Q(mid)+Q(rad), "printed ball " + key)
    print("Both submitted rows contain the independent intervals for all six values.")


FAULTS = ("wrong-offset", "wave-sign", "moving-sign", "fixed-trace", "flip-first",
          "flip-second", "no-wave", "double-wave", "wrong-integral", "wrong-factor")


def run(state, fault):
    edge_and_wave(fault)
    work_test(fault)
    return coefficients(state, fault)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pinned-dir", type=Path, help="also validate seven pin files, read only")
    parser.add_argument("--mutate", choices=FAULTS, help="deliberately run one failing check")
    args = parser.parse_args()
    if args.pinned_dir:
        print("Checking SHA-256 at", PIN)
        pins(args.pinned_dir)
    print("Independent density and two fixed-x sensitivities")
    state = integrate()
    values = run(state, args.mutate)
    if args.mutate:
        print("SURVIVED", args.mutate)
        return
    print("PASS edge jets, quadratic matching, outer equation, moving work")
    for name, val in values.items():
        print(name, val)
    if args.pinned_dir:
        reported_balls(values, args.pinned_dir)
    for fault in FAULTS:
        try:
            run(state, fault)
        except Failure as exc:
            print("REJECT", fault, "-", exc)
        else:
            raise Failure("mutation survived " + fault)
    print(f"PASS independent checks, {len(FAULTS)} mutations rejected. PDE reviewed analytically.")


if __name__ == "__main__":
    try:
        main()
    except (Failure, OSError, ArithmeticError) as exc:
        sys.exit("FAIL " + str(exc))

