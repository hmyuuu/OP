"""Standalone OP-0086 threshold proof. Only four evaluation points."""
from fractions import Fraction as F
from math import factorial, prod


def check(ok, name):
    if not ok:
        raise ValueError(name)


class Interval:
    """Exact Fraction endpoints with no rounding in the four-residue calculation."""
    def __init__(self, a, b=None):
        self.a, self.b = F(a), F(a if b is None else b)
        check(self.a <= self.b, 'empty interval')

    def __add__(self, other):
        y = wrap(other)
        return Interval(self.a+y.a, self.b+y.b)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.b, -self.a)

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return y + (-self)

    def __mul__(self, other):
        y = wrap(other)
        p = self.a*y.a, self.a*y.b, self.b*y.a, self.b*y.b
        return Interval(min(p), max(p))

    __rmul__ = __mul__

    def reciprocal(self):
        check(self.a*self.b > 0, 'reciprocal at zero')
        return Interval(1/self.b, 1/self.a)

    def __truediv__(self, y):
        return self*wrap(y).reciprocal()

    def __rtruediv__(self, y):
        return y*self.reciprocal()


def wrap(x):
    return x if isinstance(x, Interval) else Interval(x)


def atan(q):
    term = lambda j: F((-1)**j, (2*j+1)*q**(2*j+1))
    a = sum(term(j) for j in range(16))
    return Interval(a, a+term(16))


def series(y, offset):
    # cos(sqrt y) or sinc(sqrt y). Terms decrease from index 32 on.
    check(0 < y < 130, 'Taylor range')
    term = lambda j: (-y)**j / factorial(2*j+offset)
    a = sum(term(j) for j in range(32))
    return Interval(a, a+term(32))


def residues(T):
    w = (F(T)/2)**2
    pi = 16*atan(5)-4*atan(239)
    check((25*pi*pi-40-7*w).a > 0, 'outer node bound')
    b = F(3, 5)
    p = [Interval(0) for _ in range(4)]
    for k in range(4):
        s = k*w
        y = s+40
        C, H = series(y, 0), series(y, 1)
        factors = [y-j*j*pi*pi for j in range(1, 5)]
        a0 = (1+b*b)*(k-2)/(2*b)
        a2 = (F(1, 5)-(k-2))/(2*b)
        if k == 0:
            scale = prod(factors)/(H*(6*w**3)**2)
            for i, c in enumerate([a0*C, 3, a2*C, -2]):
                p[i] += scale*c
        else:
            diff = [s-i*w for i in range(1, 4) if i != k]
            scale = prod(factors)/(H*s*prod(diff)**2)
            logder = (sum(1/f for f in factors) - (C/H-1)/(2*y)
                      - 1/s - sum(2/d for d in diff))
            D = C*logder-H/2
            p[0] += scale*((2-k)/w + a0*D + (1+b*b)*C/(2*b*w))
            p[2] += scale*((k-2)/w + a2*D - C/(2*b*w))
            p[int(k == 2)] -= scale*logder
    return p


def verify_threshold():
    a, b, c, d = residues('10.8')
    for x, n in zip([a, b, c, d], [505800, -1347803, 997298, -125031]):
        check(n < x.a*10**8 and x.b*10**8 < n+1, 'coefficient bound')
    t = F(4, 5)
    check((a+t*(b+t*(c+d*t))).a > F(18, 10**6), 'value')
    slope = b+2*c*t+3*d*t*t
    check(max(abs(slope.a), abs(slope.b)) < F(80, 10**6), 'slope')
    check((c+d*(2*t+Interval(-1, 1))).a > F(6, 1000), 'curvature')
    check(F(18, 10**6)-F(80, 10**6)**2/(4*F(6, 1000)) > F(17, 10**6),
          'square completion')
    print('PASS  Four local residues alone exclude S <= 10.8 (margin > 17/10^6)')
    # Negative control with the same test polynomial at a feasible duration.
    a, b, c, d = residues('10.81435')
    check((a+t*(b+t*(c+d*t))).b < 0, 'failed negative control')
    print('PASS  Four-residue test fails at 10.81435 (negative at v=4/5)')


if __name__ == '__main__':
    verify_threshold()
