#!/usr/bin/env python3
"""Verifier for the [Challenge] on PC-1206 (Python 3 standard library only, offline).

The card says: "The power spectrum is the squared modulus of a Macdonald function
K_{-i Omega/a~}".  The Fourier integral that defines the spectrum gives instead

    P(Omega) = |phi~(Omega)|^2 = 2 Amp^2/(pi a~^2) * exp(-pi Omega/a~) * K_{i Omega/a~}(z)^2.

The factor exp(-pi Omega/a~) depends on frequency and, through a~ = a/sqrt(d_c), on c_{mu nu}.

Part 1  exact algebra (Laurent polynomials over Q): trajectory, proper time, phase, argument.
Part 2  certified numerics (integer interval arithmetic, rigorous quadrature bounds): the
        Fourier integral is enclosed from the trajectory phase, without using any Bessel identity.
Part 3  consequence for a Fisher analysis.
Part 4  negative controls: wrong inputs must be rejected, correct inputs must be accepted.
"""
import sys
from fractions import Fraction as Q
from math import isqrt

COUNT = 0


def check(name, ok):
    global COUNT
    if not ok:
        print("FAIL  " + name)
        print("RESULT: NOT CONFIRMED")
        sys.exit(1)
    COUNT += 1
    print(f"[{COUNT:02d}] PASS  {name}")


# ---------------------------------------------------------------- exact Laurent polynomials
VARS = ("s", "D", "g", "w", "p", "C", "a")


class L:
    """Laurent polynomial over Q in VARS."""

    def __init__(self, t=None):
        self.t = {k: v for k, v in (t or {}).items() if v != 0}

    @staticmethod
    def c(x):
        return x if isinstance(x, L) else L({(0,) * len(VARS): Q(x)})

    def __add__(self, o):
        r = dict(self.t)
        for k, v in L.c(o).t.items():
            r[k] = r.get(k, Q(0)) + v
        return L(r)

    __radd__ = __add__

    def __neg__(self):
        return L({k: -v for k, v in self.t.items()})

    def __sub__(self, o):
        return self + (-L.c(o))

    def __rsub__(self, o):
        return L.c(o) - self

    def __mul__(self, o):
        r = {}
        for k, v in self.t.items():
            for m, u in L.c(o).t.items():
                e = tuple(i + j for i, j in zip(k, m))
                r[e] = r.get(e, Q(0)) + v * u
        return L(r)

    __rmul__ = __mul__

    def __eq__(self, o):
        return not (self - L.c(o)).t


def var(name, power=1):
    return L({tuple(power if v == name else 0 for v in VARS): Q(1)})


s, D, g, w, p, C, a = map(var, VARS)
si, Di, ai = var("s", -1), var("D", -1), var("a", -1)
HALF = Q(1, 2)
# s = sqrt(1-c00) and D = sqrt(d_c) are free symbols; g = c01; w = sqrt(p^2+M^2); C = cos(theta).
c00 = 1 - s * s
c11 = (D * D - g * g) * si * si - 1
M2 = w * w - p * p
d_card = g * g + (1 - c00) * (1 + c11)
bracket = M2 * (1 + c11) + p * p * ((1 - C * C) + c11 + c00 * C * C) + 2 * g * w * p * C
G = ((c00 - 1, g), (g, c11 + 1))                       # eta + c with signature (-,+)
at = a * Di                                            # a~ = a/sqrt(d_c)
vp = (HALF * si * (1 + g * Di), HALF * s * Di)         # U = vp e^{+a~ tau} + vm e^{-a~ tau}
vm = (HALF * si * (1 - g * Di), -HALF * s * Di)


def form(u, v):
    return sum((G[i][j] * u[i] * v[j] for i in (0, 1) for j in (0, 1)), L())


def solves_motion(v, rate):
    # (eta+c)_{mu nu} dU^nu/dtau = (q/m) F_{mu nu} U^nu with F_10 = E = -F_01, a = qE/m
    low = [rate * (G[i][0] * v[0] + G[i][1] * v[1]) for i in (0, 1)]
    return low[0] == -a * v[1] and low[1] == a * v[0]


print("Part 1. Exact algebra")
check("d_c = c01^2 + (1-c00)(1+c11) is -det(eta+c) for signature (-,+)",
      d_card == D * D and G[0][0] * G[1][1] - g * g == -d_card)
check("the hyperbolic worldline solves the equation of motion with a~ = a/sqrt(d_c)",
      solves_motion(vp, at) and solves_motion(vm, -1 * at))
norm_ok = form(vp, vp) == 0 and form(vm, vm) == 0 and 2 * form(vp, vm) == -1
check("(eta+c)_{mu nu} U^mu U^nu = -1 on it, so d tau^2 = -(eta+c) dx dx", norm_ok)
check("the card's sign d tau^2 = +(eta+c) dx dx would need +1 and fails", not 2 * form(vp, vm) == 1)
d_other = g * g + (1 + c00) * (1 - c11)
check("the other signature (+,-) does not rescue the sign: its d_c differs by 2(c00-c11)",
      d_other - d_card == 2 * (c00 - c11) and not d_other == d_card)
# phase psi = w t - p C x = A e^{a~ tau} + B e^{-a~ tau} + const
ati = D * ai
A_ = ati * (w * vp[0] - p * C * vp[1])
B_ = -ati * (w * vm[0] - p * C * vm[1])
check("A and B agree with source Eq. (107)",
      A_ == HALF * ai * (w * si * (g + D) - s * p * C) and B_ == HALF * ai * (w * si * (g - D) - s * p * C))
check("-4 a^2 A B equals the card's bracket exactly", -4 * a * a * A_ * B_ == bracket)
check("A - B = w sqrt(d_c)/(a sqrt(1-c00)) > 0, so bracket > 0 forces A > 0 > B",
      A_ - B_ == w * D * si * ai)


# ---------------------------------------------------------------- integer interval arithmetic
P = 200
ONE = 1 << P


class I:
    """Closed interval [lo, hi]/2^P with outward rounding."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo, self.hi = lo, hi

    @staticmethod
    def q(x):
        if isinstance(x, I):
            return x
        x = Q(x)
        n = x.numerator << P
        return I(n // x.denominator, -((-n) // x.denominator))

    def __add__(self, o):
        o = I.q(o)
        return I(self.lo + o.lo, self.hi + o.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, o):
        return self + (-I.q(o))

    def __rsub__(self, o):
        return I.q(o) - self

    def __mul__(self, o):
        o = I.q(o)
        t = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return I(min(t) >> P, -((-max(t)) >> P))

    __rmul__ = __mul__

    def inv(self):
        assert self.lo > 0
        return I((ONE * ONE) // self.hi, -((-ONE * ONE) // self.lo))

    def __truediv__(self, o):
        return self * I.q(o).inv()

    def sqrt(self):
        assert self.lo >= 0
        return I(isqrt(self.lo << P), isqrt(self.hi << P) + 1)

    def widen(self, e):
        e = I.q(e).hi
        return I(self.lo - e, self.hi + e)

    def mag(self):
        return max(abs(self.lo), abs(self.hi))

    def meets(self, o):
        return self.lo <= o.hi and o.lo <= self.hi

    def mid(self):
        return Q(self.lo + self.hi, 2 * ONE)


def cexp(x, y):
    """Enclosure of exp(x+iy) for real intervals x, y: Taylor series plus repeated squaring."""
    k = max(0, max(x.mag(), y.mag()).bit_length() - P + 8)
    f = Q(1, 1 << k)
    x, y = x * f, y * f                                 # |x|, |y| <= 2^-8, |x+iy| < 2^-7
    re, im, tr, ti = I.q(1), I.q(0), I.q(1), I.q(0)
    n = 32
    for j in range(1, n + 1):
        tr, ti = (tr * x - ti * y) * Q(1, j), (tr * y + ti * x) * Q(1, j)
        re, im = re + tr, im + ti
    rem = Q(2, 1 << (7 * (n + 1)))
    re, im = re.widen(rem), im.widen(rem)
    for _ in range(k):
        re, im = re * re - im * im, 2 * re * im
    return re, im


def exp(x):
    return cexp(I.q(x), I.q(0))[0]


def atan_inv(n):
    t, r = Q(0), Q(0)
    for k in range(80):
        t += Q((-1) ** k, (2 * k + 1) * n ** (2 * k + 1))
    r = Q(1, 161 * n ** 161)
    return I.q(t).widen(r)


PI = 16 * atan_inv(5) - 4 * atan_inv(239)
ATAN_HALF = atan_inv(2)
ATAN_THIRD = atan_inv(3)


def contour(A, B, nu, tilt, h=Q(1, 32), V=8):
    """Enclose F(nu) = int exp(i(A e^u + B e^-u) + i nu u) du over the real line, A > 0 > B.

    The integrand is entire. For A > 0 > B the line may be moved to u = v + i beta, 0 < beta < pi:
    F = exp(-nu beta) int exp(-sin(beta)(A e^v - B e^-v) + i[cos(beta)(A e^v + B e^-v) + nu v]) dv.
    Trapezoid error <= (N+ + N-)/(exp(2 pi d/h) - 1), N+- the L1 norms on the lines beta +- d.
    With t = 2 sqrt(-AB) sin(beta +- d), N <= exp(|nu| d) sqrt(2 pi/t), from cosh x >= 1 + x^2/2.
    """
    A, B, nu = I.q(A), I.q(B), Q(nu)
    assert A.lo > 0 and B.hi < 0
    beta, cb, sb = tilt
    d = Q(1, 4)
    total_r, total_i = I.q(0), I.q(0)
    n = int(Q(V) / h)
    for k in range(-n, n + 1):
        v = h * k
        ev, em = exp(v), exp(-v)
        up, um = A * ev, B * em
        re, im = cexp(-(sb * (up - um)), cb * (up + um) + nu * v)
        total_r, total_i = total_r + re, total_i + im
    z = 2 * (A * (-B)).sqrt()
    err = I.q(0)
    grow = exp(abs(nu) * d)
    for sg in (1, -1):
        sin_line = cexp(I.q(0), beta + sg * d)[1]
        err = err + grow * (2 * PI / (z * sin_line)).sqrt()
    err = err / (exp(2 * PI * d / h) - 1)
    m = sb * I(min(A.lo, -B.hi), min(A.lo, -B.hi))      # tails: int_V^oo exp(-m e^v) dv
    tail = 2 * exp(-(m * exp(V))) / (m * exp(V))
    e = Q((err + tail).hi, ONE)
    re, im = (h * total_r).widen(e), (h * total_i).widen(e)
    f = exp(-(beta * nu))
    return f * re, f * im


T1 = (2 * ATAN_HALF, Q(3, 5), Q(4, 5))                 # tan(beta) = 4/3
T2 = (2 * ATAN_THIRD, Q(4, 5), Q(3, 5))                # tan(beta) = 3/4


def power(A, B, nu, tilt=T1, h=Q(1, 32)):
    re, im = contour(A, B, nu, tilt, h)
    return re * re + im * im


def macdonald(z, nu, h=Q(1, 16), V=8):
    """Enclose K_{i nu}(z) = (1/2) int exp(-z cosh v) cos(nu v) dv by the same quadrature bound."""
    z, nu, d = I.q(z), Q(nu), Q(1)
    tot = I.q(0)
    for k in range(-int(V / h), int(V / h) + 1):
        v = h * k
        tot = tot + cexp(-(z * Q(1, 2) * (exp(v) + exp(-v))), I.q(nu * v))[0]
    cosd = cexp(I.q(0), I.q(d))[0]
    err = 2 * exp(abs(nu) * d) * (2 * PI / (z * cosd)).sqrt() / (exp(2 * PI * d / h) - 1)
    m = z * Q(1, 2)
    tail = 2 * exp(-(m * exp(V))) / (m * exp(V))
    return (h * tot * Q(1, 2)).widen(Q((err + tail).hi, ONE))


def evaluate(poly, val):
    out = Q(0)
    for k, c in poly.t.items():
        for name, e in zip(VARS, k):
            c *= Q(val[name]) ** e
        out += c
    return out


def show(x, n=9):
    m = x.mid()
    return f"{float(m):.{n}g}"


TOL = Q(1, 10 ** 12)


def tight(x):
    return Q(x.hi - x.lo, ONE) < TOL * abs(x.mid())


def law_holds(law, cases):
    """True if P(Omega) = const * law(nu) * K_{i nu}(z)^2 is compatible with every enclosure."""
    return all((pw / (4 * k * k)).meets(law(nu)) for nu, pw, k in cases)


print("\nPart 2. Certified Fourier integral (units a = 1; x = Omega/a~)")
# name, s, D, c01, w, p, cos(theta), Omega
CASES = [
    ("c=0, M=1, p=0, Omega=1/2", dict(s=1, D=1, g=0, w=1, p=0, C=0, a=1), Q(1, 2)),
    ("c=0, M=1, p=0, Omega=1", dict(s=1, D=1, g=0, w=1, p=0, C=0, a=1), Q(1)),
    ("c=0, M=1, p=3/4, cos=3/5, Omega=1", dict(s=1, D=1, g=0, w=Q(5, 4), p=Q(3, 4), C=Q(3, 5), a=1), Q(1)),
    ("c00=0, c01=1/10, c11=1/5, M=1, p=3/4, cos=3/5, Omega=1",
     dict(s=1, D=Q(11, 10), g=Q(1, 10), w=Q(5, 4), p=Q(3, 4), C=Q(3, 5), a=1), Q(1)),
]
data, ratios = [], []
for name, val, Om in CASES:
    A, B, D0 = evaluate(A_, val), evaluate(B_, val), Q(val["D"])
    x = Om * D0
    br = evaluate(bracket, val)
    assert A > 0 > B and -4 * A * B == br
    z = I.q(br).sqrt()
    plus, minus = power(A, B, x), power(A, B, -x)
    k = macdonald(z, x)
    fac, rat = plus / (4 * k * k), minus / plus
    data += [(x, plus, k), (-x, minus, k)]
    ratios.append((x, rat))
    print(f"     {name}: x={x}, z={show(z, 7)}")
    print(f"       P(Omega)/card law = {show(fac)}   P(-Omega)/P(Omega) = {show(rat)}   card ratio = 1")
    check("P(Omega) = exp(-pi x) * card law, and the factor 1 is excluded",
          tight(fac) and fac.meets(exp(-(PI * x))) and not fac.meets(I.q(1)))
    check("P(-Omega)/P(Omega) = exp(2 pi x), and the card value 1 is excluded",
          tight(rat) and rat.meets(exp(2 * PI * x)) and not rat.meets(I.q(1)))
check("same x with a different mode (M,p,theta) gives the same ratio", ratios[1][1].meets(ratios[2][1]))
A0, B0 = Q(1, 2), Q(-1, 2)
check("a second contour and a halved step reproduce P(Omega)",
      power(A0, B0, 1, T2).meets(data[2][1]) and power(A0, B0, 1, T1, Q(1, 64)).meets(data[2][1]))

print("\nPart 3. Consequence for a Fisher analysis of the pair (Omega, -Omega)")
# Share of counts at -Omega: q = 1/(1+exp(-2 pi x)); information on ln a~ per count: (2 pi x)^2 q(1-q).
x = Q(1, 2)
rho = ratios[0][1]
q = rho / (1 + rho)
info = (2 * PI * x) * (2 * PI * x) * q * (1 - q)
print(f"     x=1/2: share at -Omega = {show(q)}, information on ln(a~) per count = {show(info)}; card: 1/2 and 0")
check("the true split carries information on a~ (0.39 < I < 0.40); the card's split 1/2 carries none",
      info.lo > I.q(Q(39, 100)).hi and info.hi < I.q(Q(2, 5)).lo and not q.meets(I.q(Q(1, 2))))

print("\nPart 4. Negative controls")
check("the corrected law exp(-pi x) K^2 is accepted in all 8 spectra", law_holds(lambda n: exp(-(PI * n)), data))
check("the card law K^2 is rejected", not law_holds(lambda n: I.q(1), data))
check("wrong factors exp(+pi x), exp(-2 pi x), exp(-pi x/2) are rejected",
      not any(law_holds(lambda n, c=c: exp(PI * n * c), data) for c in (Q(1), Q(-2), Q(-1, 2))))
k0 = macdonald(1, 0)
check("at Omega = 0 the card law is accepted, so the test is not biased against it",
      law_holds(lambda n: I.q(1), [(Q(0), power(A0, B0, 0), k0)]))
bad = M2 * (1 - c11) + p * p * ((1 - C * C) + c11 + c00 * C * C) + 2 * g * w * p * C
check("a bracket with the sign of c11 flipped in the mass term is rejected", not -4 * a * a * A_ * B_ == bad)
check("d_c with -c01^2 is rejected", not (1 - c00) * (1 + c11) - g * g == D * D)
check("a worldline with rate a instead of a~ is rejected", not solves_motion(vp, a))
src = -4 * at * at * A_ * B_ - bracket
check("source Eq. (111) prefactor 1/(4 a~^2) holds only at d_c = 1; the correct one is 1/(4 a^2)",
      not src == 0 and evaluate(src, CASES[0][1]) == 0 and evaluate(src, CASES[3][1]) != 0)

print(f"\nchecks passed: {COUNT}")
print("RESULT: CHALLENGE CONFIRMED")
