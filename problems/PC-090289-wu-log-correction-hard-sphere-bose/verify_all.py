#!/usr/bin/env python3
"""Exact algebra and exponent checks for PC-90289. Standard library only.

This checks the scalar parts of the argument, not the functional analysis or
the published finite-potential energy theorem. No data files or network.
"""
import os
from fractions import Fraction as Q

for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[var] = "1"


class Failure(Exception):
    pass


def require(condition, message):
    if not condition:
        raise Failure(message)


# Sparse polynomial ring over Q. A monomial is a sorted tuple of symbols.
class Poly:
    def __init__(self, terms):
        self.t = {m: Q(c) for m, c in terms.items() if c}

    @staticmethod
    def cast(p):
        return p if isinstance(p, Poly) else Poly({(): p})

    def __add__(self, rhs):
        out = self.t.copy()
        for m, a in Poly.cast(rhs).t.items():
            out[m] = out.get(m, 0) + a
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -a for m, a in self.t.items()})

    def __sub__(self, rhs):
        return self + (-rhs)

    def __rsub__(self, lhs):
        return lhs + (-self)

    def __mul__(self, rhs):
        out = {}
        for m, a in self.t.items():
            for n, b in Poly.cast(rhs).t.items():
                key = tuple(sorted(m + n))
                out[key] = out.get(key, 0) + a * b
        return Poly(out)

    __rmul__ = __mul__

    def __pow__(self, n):
        require(isinstance(n, int) and n >= 0, "bad exponent")
        out = Poly.cast(1)
        for _ in range(n):
            out = out * self
        return out

    def deriv(self, rates):
        ans = Poly.cast(0)
        for mon, coef in self.t.items():
            for i, symbol in enumerate(mon):
                if symbol in rates:
                    ans += Poly({mon[:i] + mon[i+1:]: coef}) * rates[symbol]
        return ans


def symbols(names):
    return [Poly({(s,): 1}) for s in names.split()]


def identity(a, b, label):
    err = (Poly.cast(a) - b).t
    if err:
        raise Failure(label + " has nonzero residual " + repr(err))


def radial(shell=1):
    # CM and relative gradient coefficients in each spatial direction.
    Z, Y = symbols("Z Y")
    identity((Z * Q(1, 2) + Y)**2 + (Z * Q(1, 2) - Y)**2,
             Z**2 * Q(1, 2) + 2*Y**2, "kinetic factors")
    S, C, z, x = symbols("S C z x")
    # Antiderivative of sinh^2 z modulo cosh^2 z - sinh^2 z = 1.
    rates = {"S": C, "C": S, "z": 1}
    identity((S*C - z).deriv(rates) - 2*S**2, C**2 - S**2 - 1,
             "sinh-square primitive")
    # z=kR, x=coth(z), B=2kD=(SC-z)/S^2. Denominators are positive.
    B = x - z*(x**2 - 1)
    identity(B.deriv({"z": 1, "x": 1-x**2}),
             2*(x**2-1)*(z*x-1), "derivative of 2kD")
    # z cosh(z)-sinh(z) starts at zero and has derivative z sinh(z)>0.
    identity((z*C-S).deriv(rates), z*S, "strict sign certificate")
    # H=k^2 R'. Differentiate R - tanh(kR)/k = 1 and multiply by k^2 x^2.
    H = -B
    identity(H*x**2 - (x**2-1)*(z+H) + x, 0, "implicit derivative")
    # k times the logarithmic derivative of (r f)(k,r) from inside at R,
    # multiplied by x. Here r f=sinh(k r)/(k cosh(kR)).
    identity(z*x**2-x-(z+H), 0, "dot f has zero trace")
    # Integrated volume weight relative to R^2 f(R)^2 is 4kD=2B.
    # The surface weight is 2 k^2 R' = 2H.
    identity(2*B + 2*shell*H, 0, "moving surface cancellation")
    # Check the differentiated equation in both the bulk and at the jump.
    k, r, a, b, lam = symbols("k r a b lam")
    # a=sinh(kr), b=cosh(kr), lam=R coth(kR); drop common prefactor.
    diff = {"a": k*b, "b": k*a, "r": 1}
    dotg = r*b-lam*a
    identity(-2*dotg.deriv(diff).deriv(diff)+2*k**2*dotg,
             -4*k*a, "differentiated interior equation")
    # (dot g)'(R-)/g(R) = d/dr (r coth(kr))|_R = B.
    identity(2*B, -2*H, "delta in differentiated equation")


def comparison():
    # u=q/k in (0,1], L=mu/(2k^2)=1-u^2. v=kD(k)-qD(q)>=0.
    u, k, Dq, v = symbols("u k Dq v")
    kDk = u*k*Dq + v
    # L*kDq - k(Dq-Dk) is manifestly nonnegative.
    identity((1-u**2)*k*Dq - (k*Dq-kDk), u*(1-u)*k*Dq + v,
             "one-sided energy comparison")
    # q^2=k^2-mu/2, and 2k^2 I is the potential energy per pair.
    mu = 2*k**2*(1-u**2)
    identity(4*k*(1-u**2)*k**3, mu*2*k**2, "Gronwall coefficient")
    # Distributional supersolution in Section 7.
    r, g, gp, V, m = symbols("r g gp V m")
    rates = {"r": 1, "g": gp, "gp": V*g*Q(1, 2)}
    M = g*(30-r**2)
    identity(-2*M.deriv(rates).deriv(rates)+(V-m)*M,
             8*r*gp+4*g-m*(30-r**2)*g, "interior comparison function")
    # Scattering function interpolation. W=V_t*f_t, derivative V_t'= (W'f-Wf')/f^2.
    t, f0, f1, v0, v1 = symbols("t f0 f1 v0 v1")
    f = (1-t)*f0+t*f1
    W = (1-t)*v0*f0+t*v1*f1
    identity(W.deriv({"t": 1})*f - W*f.deriv({"t": 1}),
             f0*f1*(v1-v0), "smooth path derivative")


def estimates(heat_gain=Q(1, 2)):
    # Terms d^alpha t^-beta integrated from 1 to T=d^-1.
    # T^(1-beta) costs 1-beta powers for beta<1. Never absorb a log.
    def integral_power(alpha, beta):
        require(beta != 1, "uncontrolled logarithm")
        return alpha - max(0, 1-beta)

    target = Q(3, 2)
    pairs = [(Q(3, 2), Q(3, 4)), (Q(2), Q(0))]
    powers = [integral_power(a, b+heat_gain) for a, b in pairs]
    require(min(powers + [1+heat_gain]) >= target, "insufficient heat gain")
    require(heat_gain < 1, "small-time divergence")
    # d^2 from one pair, d per extra label or at least d^2 for one wall slab.
    require(min(2+1, 2+2) == 3 and min(2+1+1, 2+2) == 4, "overlap powers")
    require(30 > 4*5 and 7-Q(5, 2) > 3, "support margins")
    # Integral over the interior of (R-r)^j exp(-2k(R-r)) is bounded by
    # j!/(2k)^(j+1). The additional k^-2 comes from g(R)^2.
    bulk_mass = 2+(0+1)
    dotf_norm = Q(2+(2+1), 2)
    speed = min(bulk_mass-1, 2, dotf_norm)
    require(speed == 2 and dotf_norm == Q(5, 2), "barrier powers")
    require(min(2*target, 1+1+1) == 3, "mixed term density")
    require((speed-1, 3-1) == (1, 2), "integrated k powers")
    # a^-5 times (rho a^3)^n has a-power 3n-5.
    require([3*n-5 for n in (2, Q(5, 2), 3)] == [1, Q(5, 2), 4],
            "dilation powers")
    # Fournais and Solovej (1904.06164), (4.27), (5.30), for a fixed barrier.
    X_power = Q(1, 323)
    gain = min(2*X_power, Q(1, 2), X_power/5)
    require(gain == Q(1, 1615) and Q(1, 4640) < gain < Q(1, 2),
            "transferred lower exponent")


def fixed_radius():
    # alpha=b/a=1-tanh(K)/K, k=K*alpha, R=1/alpha.
    # With t=tanh(K), clear K and alpha from the scattering relation
    # R-1=t/k. The first equality recovers the original barrier height.
    K, t, x, A, alpha = symbols("K t x A alpha")
    k = K-t
    identity(K*(1-alpha)-t, k-K*alpha, "fixed radius relation")
    identity(2*k**2-2*(K*alpha)**2, 2*(k+K*alpha)*(k-K*alpha),
             "rescaled height")
    # Fixed k comparison has error b^4 rho^3 / k. After multiplying
    # by K/a^4 the coefficient is alpha^3.
    identity(K*alpha**4-alpha**3*k, alpha**3*(K*alpha-k), "error scaling")
    # E(x) = A*x^2 plus O(x^(5/2)); use convexity at step x^(5/4).
    lead = A*x**2
    identity(3*x*lead.deriv({"x": 1})-5*lead, A*x**2,
             "radius derivative")
    step = Q(5, 4)
    require(min(step, Q(5, 2)-step)-1 == Q(1, 4), "secant errors")


def exp_bounds(x, n=32):
    # Positive series. The ratios after term n+1 are at most x/(n+2).
    require(0 <= x < n+2, "geometric tail outside domain")
    term = total = Q(1)
    for i in range(1, n+1):
        term *= x/i
        total += term
    return total, total + (term*x/(n+1))/(1-x/(n+2))


def bracket():
    # At k=1 the equation R-1=tanh R becomes
    # (R-2) exp(2R) + R = 0. All interval endpoints are rational.
    lo, hi = Q(1961, 1000), Q(1962, 1000)
    require((lo-2)*exp_bounds(2*lo)[0]+lo < 0, "left barrier endpoint")
    require((hi-2)*exp_bounds(2*hi)[1]+hi > 0, "right barrier endpoint")


def negative(fn, reason):
    try:
        fn()
    except Failure as exc:
        require(str(exc).startswith(reason), "unexpected failure: " + str(exc))
        print("REJECTED as expected - " + reason)
        return
    raise Failure("negative control passed: " + reason)


def main():
    if not __debug__:
        raise SystemExit("Run without -O or -OO.")
    radial()
    print("PASS - kinetic normalization, radial identities, moving shell and jump")
    comparison()
    print("PASS - comparison signs, derivative factors, supersolution and interpolation")
    estimates()
    print("PASS - heat, density, support, barrier and dilation powers, lower gain 1/1615")
    fixed_radius()
    bracket()
    print("PASS - fixed-radius scaling and secants, 1.961 < R_1 < 1.962")
    negative(lambda: radial(shell=-1), "moving surface cancellation")
    negative(lambda: estimates(heat_gain=Q(1, 8)), "insufficient heat gain")
    print("PASS - exact scalar checks only. Analytic arguments require review.")


if __name__ == "__main__":
    main()
