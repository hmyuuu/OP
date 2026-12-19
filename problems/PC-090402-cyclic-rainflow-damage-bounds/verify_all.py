#!/usr/bin/env python3
"""PC-90402. Reconstruct the bounds using only Python integers and rationals."""
import os
for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"
from fractions import Fraction as F
from math import isqrt, comb

if not __debug__:
    raise SystemExit("Run without -O or -OO.")


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


U = 10**20


def ceildiv(a, b):
    return -((-a)//b)


class I:
    """Closed interval with endpoints in units 1/U. No floating point."""
    __slots__ = ('a', 'b')

    def __init__(self, a, b):
        require(a <= b, "unordered interval")
        self.a, self.b = a, b

    @staticmethod
    def of(x):
        if isinstance(x, I):
            return x
        if isinstance(x, int):
            return I(x*U, x*U)
        require(isinstance(x, F), "only rationals")
        return I(x.numerator*U//x.denominator, ceildiv(x.numerator*U, x.denominator))

    def __neg__(self):
        return I(-self.b, -self.a)

    def __add__(self, other):
        other = I.of(other)
        return I(self.a+other.a, self.b+other.b)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        other = I.of(other)
        a, b, c, d = self.a, self.b, other.a, other.b
        if min(a, c) >= 0:
            return I(a*c//U, ceildiv(b*d, U))
        v = a*c, a*d, b*c, b*d
        return I(min(v)//U, ceildiv(max(v), U))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = I.of(other)
        require(other.a > 0, "nonpositive divisor")
        return self * I(U*U//other.b, ceildiv(U*U, other.a))

    def __rtruediv__(self, other):
        return I.of(other) / self

    def __pow__(self, n):
        require(isinstance(n, int) and n >= 0, "bad power")
        if n == 0:
            return I.of(1)
        if n == 1:
            return self
        t = self ** (n//2)
        return t*t*self if n%2 else t*t

    def root(self):
        require(self.a >= 0, "negative radicand")
        z = isqrt(self.b*U)
        return I(isqrt(self.a*U), z + int(z*z < self.b*U))

    def __str__(self):
        def fmt(n):
            q, r = divmod(abs(n), 10**9)
            return ("-" if n < 0 else "") + f"{q}.{r:09}"
        return "["+fmt(self.a//10**11)+", "+fmt(ceildiv(self.b, 10**11))+"]"


def atan_inv(q):
    a = sum(F((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(24))
    return I(I.of(a).a, I.of(a+F(1, 49*q**49)).b)


def log_rat(x):
    x = F(x)
    z = (x-1)/(x+1)
    require(0 <= z < 1, "log range")
    a = 2*sum(z**(2*j+1)/(2*j+1) for j in range(32))
    return I(I.of(a).a, I.of(a+2*z**65/(65*(1-z*z))).b)


PI = 16*atan_inv(5)-4*atan_inv(239)
LOG2 = log_rat(2)
ROOT3 = I.of(3).root()
W = 16*ROOT3/27


def at_sinc(t):
    """sin(pi t)/(pi t), 0 <= t <= 1. Taylor with an interval tail."""
    require(0 <= t <= U, "sinc range")
    x = PI*I(t, t)
    z = x*x
    # Nested series starts with the unexpanded factor at order 32 in [0,1].
    a, b = 0, U
    for n in range(16, 0, -1):
        den = (2*n)*(2*n+1)*U
        a, b = U-ceildiv(z.b*b, den), U-z.a*a//den
        if n > 1:
            require(a >= 0, "Taylor factor")
    return max(0, a), min(U, b)


def sinc(x):
    l = 0 if x.a <= 0 <= x.b else min(abs(x.a), abs(x.b))
    r = max(abs(x.a), abs(x.b))
    return I(at_sinc(r)[0], at_sinc(l)[1])


def product(x, ratio, count):
    """Product of sinc(x / ratio**j) for j >= 0."""
    p = I.of(1)
    for _ in range(count):
        p *= sinc(x)
        x = x/ratio
    loss = (PI*x)**2 / (6*(1-F(1, 1)/ratio**2))
    require(loss.b < U, "product tail")
    return p*I(U-loss.b, U)


def upper():
    b = 1240
    a = (1/I.of(b)).root().root()
    mu = (PI/2).root()
    moments = [1, mu, 2, 3*mu, 8]
    e = [I.of(1)]
    for j in range(1, 5):
        e.append(sum(comb(j, i)*a**i*e[i]*moments[j-i]
                     for i in range(j))/(1-a**j))
    result = (10*LOG2+log_rat(F(b, 1024)))*(1-F(1, b))*e[-1]/8
    print("Geometric upper certificate (b = 1240)", result)
    require(result.b < I.of(F("11.467294")).a, "upper certificate")


def correlation(x, y):
    """Exact sum_i x[i]*y[i+d] for d >= 0 via coefficients of polynomials."""
    size = 20
    require(min(x) >= 0 and min(y) >= 0 and
            max(max(x), max(y), min(len(x), len(y))*max(x)*max(y)) < 1 << (8*size), "packing")
    def pack(v):
        return int.from_bytes(b''.join(z.to_bytes(size, 'little') for z in v),
                              'little')
    z = (pack(reversed(x))*pack(y)).to_bytes((len(x)+len(y)-1)*size, 'little')
    return [int.from_bytes(z[i:i+size], 'little')
            for i in range((len(x)-1)*size, len(z), size)]


def band_constants(i):
    """Rational lower slope from a tangent to 4/t, paired with a penalty."""
    values = [60, 99, 177, 150, 119, 78, 45, 34, 31]
    E = F(values[i], 10) if i < 9 else 3*F(7, 10)**(i-9)
    e = E*4**i
    lo, hi = F(0), F(1)
    for _ in range(56):
        a = (lo+hi)/2
        if (1+e)*a**3 + 2*a*a <= 2:
            lo = a
        else:
            hi = a
    c = 6+8/lo-(4-4/lo**2)**2/(4*(1+e))
    require(c > 0, "bad band coefficient")
    return I.of(c/2**i).a, I.of(E).b


def envelope(v):
    """Lower convex hull on equally spaced nodes. Certify at every node."""
    hull = []
    for k, z in enumerate(v):
        while len(hull) >= 2:
            i, j = hull[-2:]
            if (v[j]-v[i])*(k-j) < (z-v[j])*(j-i):
                break
            hull.pop()
        hull.append(k)
    require(v[-1] == 0 and hull[0] == 0 and hull[-1] == len(v)-1,
            "hull endpoints")
    total = 0
    prev = None
    for i, j in zip(hull, hull[1:]):
        slope = F(v[j]-v[i], j-i)
        require(slope <= 0 and (prev is None or prev <= slope), "hull slope")
        prev = slope
        for k in range(i, j+1):
            require(v[k]*(j-i) >= (j-k)*v[i]+(k-i)*v[j], "hull minorant")
        total += (j-i)*(v[i]+v[j])
    return total, len(hull)-1


def high_factor(x, attenuation):
    """Squared frequency ratio in the projection, with x = k/s."""
    x2 = x**2
    return x2/(1+x2) * attenuation**2


def check_projection():
    # At x=60 the half-angle is pi/3, so tilde k / s = 90 sqrt(3) / pi.
    x = I.of(60)
    expected = (90*ROOT3/PI)**2/3601
    actual = high_factor(x, sinc(x/180))
    require(max(actual.a, expected.a) <= min(actual.b, expected.b)
            and actual.b-actual.a < 10**6, "projection normalization")
    require(240*3 == 2*90*4 and 240*7 == 20*84, "phase budget and cutoff")
    print("Projection and phase normalization checks passed.")


def uniform():
    require(correlation([2, 3, 5], [7, 11, 13, 17]) == [112, 146, 77, 34],
            "correlation check")
    def base(z):
        return z*z.root()/(1+z*z)

    n, J, depth = 2048, 28, 10
    step = I.of(4)
    for _ in range(11):
        step = step.root()
    require(n == 2**11, "grid step")
    delta = 2*LOG2/n
    q, p, low, high = [], [], [], []
    # Work from x = 84 / 4**depth to 84*4, reset at each power of four.
    for ell in range(-depth, 1):
        left = I.of(84*F(4)**ell)
        for j in range(n):
            right = left*step
            x = I(left.a, right.b)
            if ell < 0:
                a = min(base(left).a, base(right).a)
                w = sinc(x/180)
                damp = product(x/240, 4, 4)
                h = I(a, a)*(w*damp)**2
                # x^2/(1+x^2) increases. The sinc is bounded over the cell.
                q.append(h.a)
                p.append((h*high_factor(left, w)).a)
            else:
                z = x/240
                f = (sinc(z-1)*product(z/4, 4, 4))**2 / x.root()
                low.append(f.a)
                high.append(f.b)
            left = right
    # R(d) at integer mesh offsets, units delta / (2 U^3).
    a = correlation(q, q)
    b = correlation(p, [0]*len(p)+low)
    c = correlation(high, high)
    nodes = [2*U*t for t in a]+[0]*(J*n+1)
    for i in range(J):
        reward, cost = band_constants(i)
        for k, t in enumerate(b):
            nodes[k+i*n] += reward*t
        for k, t in enumerate(c):
            nodes[k] -= 2*cost*t
    # Remove the autocorrelation of a step function with cells of width log 2.
    # Its sampled autocorrelation is linear between integer multiples of log 2.
    r = [10, 20, 44, 63, 100, 121, 131, 146, 155, 169, 213, 220]
    r = r+r[::-1]
    width = n//2
    auto = correlation(r, r)+[0]
    for i, (left, right) in enumerate(zip(auto, auto[1:])):
        for j in range(width):
            num = (width-j)*left+j*right
            nodes[i*width+j] -= ceildiv(2*U**4*num, 10**6*width*delta.a)
    require(min(nodes) >= 0, "negative residual kernel")
    area2, pieces = envelope(nodes)
    area = I.of(F(area2, 2*U**3))*delta**2
    area += LOG2*F(sum(r)**2, 10**6)
    bound = area*PI**2/(32*W)
    print("Universal mesh bins per factor 4, high bands, hull segments", n, J, pieces)
    print("Integrated even minorant", area)
    print("Support radius in natural logarithms", delta*(len(nodes)-1))
    print("Universal lower certificate", bound)
    require(area.a > I.of(F("7.59453")).b, "minorant area")
    require(bound.a > I.of(F("2.28209")).b, "universal lower")
    return bound


def cosine_pi(t):
    # cos(pi*t) = 1 - (pi*t)^2*sinc(t/2)^2 / 2
    return 1-(PI*t*sinc(t/2))**2/2


def phase_prob(cosine):
    """Bracket arccos(cosine)/pi by decisions certified with interval cosine."""
    def invert(y, lower):
        a, b = 0, U
        for _ in range(42):
            m = (a+b)//2
            p = cosine_pi(I(m, m))
            if (p.a >= y if lower else p.b > y):
                a = m
            else:
                b = m
        return a if lower else b
    require(-U < cosine.a <= cosine.b < U, "cosine range")
    return I(invert(cosine.b, True), invert(cosine.a, False))


def power_law():
    b, c, lam = F(12, 5), F(9, 20), F(2, 3)
    scale = 2*PI*b/(b-1)
    n = 8192
    A, B, C = I.of(0), I.of(0), I.of(0)
    # z = x/scale. Integrate the low band with r = x^2 sinc(z*b/(b-1))^2.
    for i in range(n):
        z = I(I.of(c*i/n).a, I.of(c*(i+1)/n).b)
        f = sinc(z*b/(b-1))**2
        r = (z*scale)**2*f
        w = scale*scale.root()*z.root()*f*product(z, b, 6)**2/(1+lam*r)**2
        A += w
        B += w*r
    A, B = A*(c/n), B*(c/n)
    # C is the variance gain integral for the first high band.
    h = c*(b-1)/n
    for i in range(n):
        z = I(I.of(c+h*i).a, I.of(c+h*(i+1)).b)
        C += (sinc(z-1)*product(z/b, b, 6))**2/(z*z.root())
    C = C*h/scale.root()
    rho = phase_prob(1-B/(2*A))
    G = (PI*C/2).root()/(1-(1/I.of(b)).root().root())
    # The gain increases in A and B here, and Z decreases in rho.
    require(A.a > (B*lam).b, "gain monotonicity")
    a, d = I(A.a, A.a), I(B.a, B.a)
    gain = (2/PI).root()*(a+lam*d)/a.root()
    require((2*rho*G).b < 3*gain.a, "Z monotonicity")
    p = I(rho.b, rho.b)
    Z = PI*(gain+2*p*I(G.a, G.a)) / ((PI*p)**3).root().root()
    result = (3*Z/4)**4/128
    print("Power law integration cells in each band", n)
    print("A, B, C", A, B, C)
    print("Sign change probability, mean high peak", rho, G)
    print("Power law conservative constant", result)
    require(result.a > I.of(F("12.884")).b, "power law lower")


def main():
    print("PC-90402 | outward intervals, integer and rational arithmetic")
    require(3*U < PI.a and PI.b*7 < 22*U and ROOT3.a*3 > 5*U,
            "elementary constants")
    upper()
    check_projection()
    bound = uniform()
    power_law()
    try:
        envelope([3, 1, -1, 0])
    except ArithmeticError as exc:
        require(str(exc) == "hull slope", "wrong rejection")
        print("Negative control rejected a kernel dipping below zero.")
    else:
        raise ArithmeticError("bad kernel accepted")
    try:
        require(bound.a > 3*U, "unsupported lower bound")
    except ArithmeticError:
        print("Negative control rejected a claim of 3 from this certificate.")
    else:
        raise ArithmeticError("unsupported lower bound accepted")
    print("All checks passed.")


if __name__ == "__main__":
    main()
