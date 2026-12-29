#!/usr/bin/env python3
"""PC-009134. Exact checks of the scalar certificates in proof.md.

No input, file, network, subprocess, randomization or floating point.
All decimals in the proof are rational. Failed checks also fail under -O.
"""
from fractions import Fraction as F
from math import comb, isqrt


class Rejected(Exception):
    pass


def require(test, where):
    if not test:
        raise Rejected(where)


def display(x, places=12, up=False):
    m = 10 ** places
    a = -((-x * m) // 1) if up else (x * m) // 1
    return ("-" if a < 0 else "") + str(abs(a)//m) + "." + str(abs(a)%m).zfill(places)


# Polynomial rings in u, Du, D^2u and their formal conjugates.
# On charge-zero products the connections cancel by Leibniz.
def jet_check(curvature=2):
    def var(j):
        return {tuple(int(i == j) for i in range(6)): 1}

    def combine(*terms):
        result = {}
        for a, p in terms:
            for e, c in p.items():
                result[e] = result.get(e, 0)+a*c
        return {e: c for e, c in result.items() if c}

    def prod(p, q):
        return combine(*((a*b, {tuple(i+j for i, j in zip(v, w)): 1})
                         for v, a in p.items() for w, b in q.items()))

    def deriv(p, bar):
        terms = []
        for v, a in p.items():
            require(sum(v[:3]) == sum(v[3:]), "jet charge")
            for i, n in enumerate(v):
                if not n:
                    continue
                j = i % 3
                if (i >= 3) == bar:
                    require(j < 2, "jet order")
                    d, m = 1, 1
                elif j == 0:
                    continue
                else:
                    d, m = -1, -curvature*j
                e = list(v)
                e[i] -= 1
                e[i+d] += 1
                terms.append((n*a*m, {tuple(e): 1}))
        return combine(*terms)

    def lap(p):
        return combine((4, deriv(deriv(p, False), True)))

    def dot(p, q):
        return combine((2, prod(deriv(p, False), deriv(q, True))),
                       (2, prod(deriv(p, True), deriv(q, False))))

    f, x = prod(var(0), var(3)), prod(var(1), var(4))
    require(lap(f) == combine((4, x), (-8, f)), "Laplacian of F")
    require(dot(f, f) == combine((4, prod(f, x))), "gradient of F")
    require(dot(x, x) == combine((1, prod(x, lap(x))), (24, prod(x, x)),
                                 (-32, prod(x, f)), (-4, dot(x, f))), "gradient of X")


# Coefficients in increasing powers. All formal polynomials use rationals.
def add(*args):
    c = [F(0)] * max(map(len, args))
    for p in args:
        for j, x in enumerate(p):
            c[j] += x
    return c


def scale(c, p):
    return [c*x for x in p]


def mul(p, q):
    ans = [F(0)] * (len(p)+len(q)-1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            ans[i+j] += x*y
    return ans


def diff(p):
    return [i*p[i] for i in range(1, len(p))]


def prim(p):
    return [F(0)] + [F(x, i+1) for i, x in enumerate(p)]


def shift(p):
    c = [F(0)]
    for x in reversed(p):
        c = add([x], mul(c, [-1, 1]))
        if not c[-1]:
            c.pop()
    return c


def bernstein(p, depth=13):
    # Monomial in r -> Bernstein on [0,2], then exact midpoint bisections.
    n = len(p)-1
    row = [sum(p[i]*2**i*F(comb(k, i), comb(n, i))
               for i in range(k+1)) for k in range(n+1)]

    def sub(v, level):
        if min(v) > 0:
            return 1, level, min(v)
        require(v[0] > 0 and v[-1] > 0 and level < depth, "Bernstein positivity")
        a, b = [v[0]], [v[-1]]
        while len(v) > 1:
            v = [(s+t)/2 for s, t in zip(v, v[1:])]
            a.append(v[0])
            b.append(v[-1])
        i, j, k = sub(a, level+1)
        x, y, z = sub(b[::-1], level+1)
        return i+x, max(j, y), min(k, z)

    return sub(row, 0)


LOW = F("0.060657")
ETA = F("0.00034762608")
A = tuple(map(F, "10.04487409 -3.32084329 1.93842330 -0.21313899 1.93521170".split()))
B = tuple(map(F, """20.23960626 -154.61930427 96.02961712 -55.66553758
-52.49789880 -111.82590642 22.99257934 102.95152907 112.59333146
70.45850058 18.81338840""".split()))


def lower(d=LOW, eta=ETA, a=A, b=B):
    require(eta > 0, "positive multiplier")
    r = [F(0), F(1)]
    f = mul(r, r)
    v = shift(a)
    p = mul(r, v)
    h = add(scale(2, add(diff(p), v)), [-20])
    b = shift(b)
    phi = add(scale(8, mul(r, p)), mul(p, p), scale(-2, b))
    integrated = add(scale(4, prim(mul(r, phi))), scale(-32, mul(f, f)))
    gap = add(mul(h, add([1-d, -2, 1], scale(-eta, integrated))),
              scale(-eta, mul(b, b)))
    return bernstein(h), bernstein(gap)


def disk_limit():
    # Integrate the series for sqrt(s) exp(-s/2) and s exp(-s).
    def integral(power, rate):
        term, total = F(1), F(0)
        for n in range(25):
            total += term/(n+power+1)
            term *= -rate/(n+1)
        return total+term/(25+power+1), total

    al, au = integral(F(1, 2), F(1, 2))
    bl, bu = integral(F(1), F(1))
    require(0 < al < au < 2*bl < 2*bu, "disk amplitude")
    lo, hi = 1-au*au/bl, 1-al*al/bu
    require(F("0.06074137195") < lo < hi < F("0.06074137196"), "disk obstruction")
    return lo, hi


# Explicit intervals for elementary constants. atan by alternating series,
# exp(-x) by inversion of Taylor bounds for exp(x), sqrt by integer root.
def atan_inv(k):
    x = F(1, k)
    t = sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(40))
    return t, t+x**81/81


a0, a1 = atan_inv(5)
c0, c1 = atan_inv(239)
PI0, PI1 = 16*a0-4*c1, 16*a1-4*c0
S = 10**46


def sqrt_lo(x):
    return F(isqrt((x*S*S)//1), S)


def down(x):
    return F((x*S)//1, S)


def up(x):
    return -down(-x)


def eneg(x):
    # For rational 0 <= x <= 10, all ratios past degree 100 are <= 1/10.
    x = F(x)
    require(0 <= x <= 10, "exponential domain")
    t = y = F(1)
    for j in range(1, 101):
        t *= x/j
        y += t
    return down(1/(y+t/9)), up(1/y)


def binom_half(n):
    b = [F(1)]
    for j in range(1, n+1):
        b.append(b[-1]*F(2*j-3, 2*j))
    return b


def coefficients(m):
    # Polynomial in Q, each coefficient a Laurent polynomial in Z.
    b = binom_half(m)
    p = [{0: F(1)}]+[{} for _ in range(m)]
    for n in range(1, m+1):
        for d in (-1, 0, 1):
            for j in range(m, n-1, -1):
                for i in range(1, j//n+1):
                    for k, t in p[j-n*i].items():
                        z = k+d*i
                        p[j][z] = p[j].get(z, 0)+t*b[i]
    return p


def coeff(p, b, j):
    return sum(t*b[j-z] for z, t in p.items() if z <= j)


T, U = F("2.72"), F("4.5")


def shape(t=T, shear=F("0.37"), curvature=F("0.01"), tail=F("0.03")):
    require(F("3.14159") < PI0 < PI1 < F("3.14160"), "pi")
    require(PI0*sqrt_lo(F(3))/2 > t and t >= T, "reduced domain")
    require(2*(1+F(1, 2)/(1-F(1, 4))) < 4, "theta circle bound")
    p = coefficients(2)
    b = binom_half(4)
    require(p[1] == {i: -F(1, 2) for i in (-1, 0, 1)}, "linear product")
    require(p[2] == {i: -F(3-abs(i), 8) for i in range(-2, 3)}, "quadratic product")
    require((coeff(p[1], b, 0), coeff(p[1], b, 1), coeff(p[2], b, 0))
            == (-F(1, 4), -F(3, 16), -F(15, 64)), "low modes")
    norms = list(map(F, ["1.13", "1.70", "1.28"]))
    for v, n in zip(p, norms):
        require(4/PI0*sum(map(abs, v.values()))**2 < n*n, "mode norms")
    require(4/PI0-1 < F("0.53")**2, "positive index norm")
    q = eneg(2*t)[1]
    require(q < F("0.00435") and 6*q < 1, "nome")
    # k>=3, successive (k+1) k^2 (2q)^k terms have ratio <=6q.
    R = 4*4*9*(2*q)**3/(1-6*q)
    shear_gain = F(1, 2)-F(3, 8)/(3*t)-8*norms[0]*norms[2]*q-R/q
    require(shear_gain > shear, "shear derivative")

    def P(x):
        return x*x-3*x/2+F(1, 16)

    x = 2*t
    require(P(x)/2 > 2*x-F(3, 2) and x > 3, "kernel damping")
    lo, hi = F("1.457"), F("1.458")
    require(P(t/4) < 0 and P(lo) < 0 < P(hi), "positive root")
    require((hi**2+hi/2+F(9, 16))*eneg(lo)[1] < F("0.8"), "positive tail")
    base = min(t*eneg(t/4)[0], U*eneg(U/4)[0])/8-(1-t/12+t*t/160)/16
    k0 = 2*F("0.8")*(F(1, 12)+(4/PI0-F(5, 4))/7)/t
    k10 = q*P(2*t)/2
    e = eneg(t/8)[1]
    k12 = 4*F(15, 128)*q*P(2*t)*2*e/(7*t)
    k2 = (norms[1]**2+2*F("0.53")*norms[2])*q*q*P(4*t)*4*e/(3*t)
    k3 = (2*t)**2*R
    loss = base-k0-k10-k12-k2-k3
    require(base > F("0.121") and loss > curvature, "height curvature")
    # First derivative for t >= U, in units of exp(-t/4).
    leading = (1+U/6+U**2/60+U**3/840-2)/4
    w = eneg(2*U)[1]
    other = 2*U*(2*norms[0]*norms[1]*w+4*3*2*(2*w)**2/(1-6*w))
    gain = leading-other/eneg(U/4)[0]
    require(gain > tail, "cusp derivative")
    return shear_gain, loss, gain, (base, k0, k10, k12, k2, k3)


# Tiny fixed-point interval arithmetic for the triangular value only.
class I:
    __slots__ = ("l", "u")

    def __init__(self, l, u):
        require(l <= u and type(l) is int and type(u) is int, "interval")
        self.l, self.u = l, u

    @staticmethod
    def of(a, b=None):
        if isinstance(a, I):
            return a
        if b is None:
            b = a
        return I((a*S)//1, -((-b*S)//1))

    def __neg__(self):
        return I(-self.u, -self.l)

    def __add__(self, y):
        y = I.of(y)
        return I(self.l+y.l, self.u+y.u)

    __radd__ = __add__

    def __sub__(self, y):
        return self + (-y)

    def __mul__(self, y):
        y = I.of(y)
        v = (self.l*y.l, self.l*y.u, self.u*y.l, self.u*y.u)
        return I(min(v)//S, -((-max(v))//S))

    __rmul__ = __mul__

    def __truediv__(self, y):
        if type(y) is int:
            require(y > 0, "integer divisor")
            return I(self.l//y, -((-self.u)//y))
        require(y.l > 0, "interval divisor")
        return self * I(S*S//y.u, -((-S*S)//y.l))

    def root(self):
        require(self.l > 0, "square root")
        return I(isqrt(S*self.l), isqrt(S*self.u)+1)

    def negexp(self):
        return I.of(eneg(F(self.u, S))[0], eneg(F(self.l, S))[1])


def triangular(J=1024, M=6, N=24):
    # m degree in Q, j Laurent index, N degree of inner Taylor polynomial.
    require(J > M > 0 and N >= 2, "truncations")
    pi = I.of(PI0, PI1)
    rt3 = I.of(3).root()
    t = pi*rt3/2
    E, q = (t/4).negexp(), (t*2).negexp()
    require(t.l >= T*S and t.u < 3*S and 2*q.u < S, "triangle domain")
    qmax = F(q.u, S)
    weights = [I.of(1)]
    for n in range(1, N+2):
        weights.append(weights[-1]*(-t)/n)
    rem = max(abs(weights[-1].l), abs(weights[-1].u))
    err = I(-rem, rem)
    prod = coefficients(M)
    W = {z: I.of(0) for z in range(-M, M+1)}
    norm = F(0)
    Qm = I.of(1)
    for m, poly in enumerate(prod):
        norm += qmax**m*sum(map(abs, poly.values()))
        for z, v in poly.items():
            W[z] = W[z] + Qm*I.of(v)
        Qm = Qm*(-q)
    b = list(map(I.of, binom_half(J+M)))

    def cj(j):
        return sum(c*b[j-z] for z, c in W.items() if z <= j)

    # I_0. For j>=1 use moments of exp(-a s), a=t(4j-1).
    i0 = sum(weights[i]/(4**i*(2*i+1)) for i in range(N+1))+err
    require(0 < i0.l <= i0.u <= S, "zeroth integral")
    total = cj(0)*cj(0)*i0
    exp_a = t.negexp()*q
    for j in range(1, J+1):
        a = t*(4*j-1)
        moment = (I.of(1)-exp_a)/a
        v = moment
        for k in range(1, 2*N+1):
            moment = (moment*k-exp_a)/a
            if k%2 == 0:
                v = v+moment*weights[k//2]
        ij = E*(v+err)
        require(ij.l > 0 and ij.u*(4*j-1)*T <= S, "moment bounds")
        c = cj(j)
        total = total+c*c*ij*2
        exp_a = exp_a*q*q
    # In the full norm, truncating in Q costs 2 (2q)^(M+1)/(1-2q).
    # sup d_j I_j <= 1. The remaining j-tail is nonnegative.
    full = 2/(1-2*qmax)
    qm_loss = 2*full**2*(2*qmax)**(M+1)
    j_loss = 2*norm**2/(3*T*(J+1)*8*(J-M)**2)
    total = total + I.of(-qm_loss, qm_loss+j_loss)
    rho = I.of(1)-rt3.root()*total*total
    return F(rho.l, S), F(rho.u, S), qm_loss, j_loss


def enclosure(J, M, N):
    lo, hi, qm, jm = triangular(J, M, N)
    require(F("0.0612034990") < lo < hi < F("0.0612034991"), "triangle precision")
    return lo, hi, qm, jm


def main():
    print("PC-009134 | Partial Result | exact rational and integer checks")
    jet_check()
    print("PASS  three polynomial identities in the covariant jets")
    h, gap = lower()
    require(h[2] > 9 and gap[2] > F("0.000005"), "claimed polynomial margins")
    for key, (count, depth, bound) in zip(("h", "gap numerator"), (h, gap)):
        print("PASS ", key, "| leaves", count, "| max depth", depth,
              "| minimum Bernstein coefficient >=", display(bound, 14))
    print("PASS  universal lower certificate at", display(LOW, 6))
    dl, du = disk_limit()
    print("PASS  radial disk obstruction in ["+display(dl, 12)+", "+display(du, 12, True)+"]")
    shear, curvature, tail, costs = shape()
    require(curvature > F("0.0144") and tail > F("0.0358"), "reported gains")
    print("PASS  shear gain >", display(shear))
    print("PASS  curvature base >", display(costs[0]))
    print("      costs bounded above by", *(display(x, up=True) for x in costs[1:]))
    print("PASS  curvature gain >", display(curvature))
    print("PASS  cusp gain >", display(tail))
    coarse = enclosure(1024, 6, 24)
    fine = enclosure(3072, 8, 27)
    for label, (lo, hi, mq, mj) in (("coarse", coarse), ("fine", fine)):
        print("PASS ", label, "| Q and j tail budgets <=",
              display(mq, 19, True), display(mj, 19, True))
        print("      triangle in ["+display(lo, 14)+", "+display(hi, 14, True)+"]")
    require(coarse[0] <= fine[0] < fine[1] <= coarse[1], "nested enclosures")
    require(F("0.06120349908143") < fine[0] < fine[1] < F("0.06120349908383"),
            "reported triangle enclosure")
    require(fine[1]-LOW < F("0.000547") and LOW > F("0.991")*fine[1], "gap")
    print("PASS  width < 0.000547 | lower bound > 99.1% of trial")
    controls = [
        ("change the connection curvature", lambda: jet_check(1), "Laplacian of F"),
        ("increase lower target to 0.061", lambda: lower(d=F("0.061")), "Bernstein positivity"),
        ("double the multiplier", lambda: lower(eta=2*ETA), "Bernstein positivity"),
        ("alter A constant", lambda: lower(a=(F(5),)+A[1:]), "Bernstein positivity"),
        ("negate B constant", lambda: lower(b=(-B[0],)+B[1:]), "Bernstein positivity"),
        ("claim shear gain 0.39", lambda: shape(shear=F("0.39")), "shear derivative"),
        ("claim curvature gain 0.015", lambda: shape(curvature=F("0.015")), "height curvature"),
        ("claim cusp gain 0.04", lambda: shape(tail=F("0.04")), "cusp derivative"),
        ("truncate Laurent sum at 16", lambda: enclosure(16, 6, 24), "triangle precision"),
    ]
    for name, test, expected in controls:
        try:
            test()
        except Rejected as e:
            require(str(e) == expected, "unexpected rejection in "+name)
            print("REJECTED ", name, "|", e)
        else:
            raise RuntimeError("mutation escaped: "+name)
    print("PASS ", len(controls), "of", len(controls), "negative controls rejected")
    print("Analytic arguments require review. Unrestricted equality remains open.")


if __name__ == "__main__":
    main()
