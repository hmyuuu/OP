#!/usr/bin/env python3
"""Exact checks for the analytic estimates in proof.md. No trajectories sampled."""
import os
for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[variable] = "1"

from fractions import Fraction as Q
from itertools import permutations
from math import factorial

if not __debug__:
    raise RuntimeError("Run without -O or -OO.")


def check(condition, what):
    if not condition:
        raise ArithmeticError(what)


def negative(name, function):
    try:
        function()
    except ArithmeticError as exc:
        print("NEGATIVE rejected:", name, "-", exc)
    else:
        raise RuntimeError("negative control incorrectly passed: " + name)


def decimal_out(x, places, up=False):
    scale = 10**places
    p = x.numerator * scale
    d = x.denominator
    a = -((-p)//d) if up else p//d
    return "{}.{:0{}d}".format(a//scale, a % scale, places)


def window(periods):
    B, L, a = Q("1.03"), Q("30.55"), Q("0.15")
    check(30*B*(1-a*a/2) > L, "initial w")
    check((5/B-Q("0.6"))**2 > Q("12.36"), "cutoff derivative")
    check(Q("0.6")**2-Q("12.36") == -12, "log coefficient")
    # exp(1.82) > L/5, using only positive Maclaurin terms.
    b = Q("1.82")
    check(sum(b**i/factorial(i) for i in range(10)) > L/5, "log upper bound")
    delta_lower = (L*L-25)/(B*B)-Q("2.4")*(L-5)/B-24*b
    check(delta_lower > 24*periods, "window cost exceeds certified potential drop")
    print("PASS regularity through {} periods; potential drop > {} > {}".format(
        periods, decimal_out(delta_lower, 3), 24*periods))


def time_and_phase_checks():
    window(31)
    negative("claim 32 periods from the same budget", lambda: window(32))
    p = Q(3, 200)
    C = Q(37, 9)*400*p*p
    check(C == Q("0.37") and 9*C < 900, "phase monomial coefficient")
    check(80**2 > 2*Q(37, 9)*400, "constant flight modulus")
    # Integral of z^j (1-z)^k on [0,1].
    def beta(j, k):
        return Q(factorial(j)*factorial(k), factorial(j+k+1))
    check(beta(1, 1) == Q(1, 6) and beta(2, 1) == Q(1, 12), "w quadrature")
    check(beta(0, 2) == Q(1, 3) and beta(1, 2) == Q(1, 12), "D quadrature")
    # Coefficient in the gap consistency equation near minimum radius.
    check(Q(1, 2)-2*beta(2, 1)-(beta(0, 2)-beta(1, 2)) == Q(1, 12),
          "quadratic accumulation coefficient")
    check(240*20*Q(".88") == 4224, "slope of k at minimum radius")
    e = Q(".14")
    check((240*Q(".88")*(e-e**3/6))**2 > 64*12, "phase inequality")
    check(Q("3.42")**2 > Q("11.64"), "terminal speed")
    energy = (Q(".084")**2+Q("11.64"))/2+(Q("3.42")+Q(".042"))**2/4
    check(energy < 9, "terminal energy")
    print("PASS phase independence coefficients, flight moments and accumulation bounds")
    print("PASS terminal energy < " + decimal_out(energy, 5, True))


class Poly:
    """Sparse Q-polynomials in u, q, a, plus one auxiliary variable."""
    def __init__(self, value):
        if isinstance(value, dict):
            self.coeff = {i: Q(c) for i, c in value.items() if c}
        else:
            self.coeff = {(0, 0, 0, 0): Q(value)} if value else {}

    @staticmethod
    def cast(value):
        return value if isinstance(value, Poly) else Poly(value)

    def __add__(self, other):
        out = self.coeff.copy()
        for i, c in self.cast(other).coeff.items():
            out[i] = out.get(i, 0) + c
        return Poly(out)
    __radd__ = __add__

    def __neg__(self):
        return Poly({i: -c for i, c in self.coeff.items()})

    def __sub__(self, other):
        return self + (-self.cast(other))

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        out = {}
        for i, c in self.coeff.items():
            for j, d in self.cast(other).coeff.items():
                k = tuple(m+n for m, n in zip(i, j))
                out[k] = out.get(k, 0) + c*d
        return Poly(out)
    __rmul__ = __mul__

    def __pow__(self, n):
        check(isinstance(n, int) and n >= 0, "polynomial exponent")
        out = Poly(1)
        for _ in range(n):
            out = out*self
        return out

    def diff(self, index):
        out = {}
        for i, c in self.coeff.items():
            if i[index]:
                j = list(i)
                j[index] -= 1
                out[tuple(j)] = c*i[index]
        return Poly(out)

    def __eq__(self, other):
        return self.coeff == self.cast(other).coeff


u, q, a, t = (Poly({tuple(int(i == j) for j in range(4)): 1}) for i in range(4))


def fields():
    D = u*u+q*q+a*a
    Ap, Am = a*a+(u+q)**2, a*a+(u-q)**2
    check(Ap+Am == 2*D, "weights")
    # Components of the active breathing and sliding fields.
    plus = (Q(2, 3)*(u+q), Q(1, 3)*(u+q), a)
    minus = (Q(2, 3)*(u-q), -Q(1, 3)*(u-q), a)
    gp = (Q(1, 3), -Q(1, 3), 0)
    gm = (Q(1, 3), Q(1, 3), 0)
    F = (Q(2, 3)*u*(D-2*q*q), Q(1, 3)*q*(D-2*u*u), a*D)
    G = (Q(1, 3)*D, Q(2, 3)*u*q, Poly(0))
    for p, m, avg in ((plus, minus, F), (gp, gm, G)):
        for i in range(3):
            check(Am*p[i]+Ap*m[i] == 2*avg[i], "averaged field")
            check(2*D*p[i]-2*avg[i] == Ap*(p[i]-m[i]), "plus remainder")
            check(2*D*m[i]-2*avg[i] == -Am*(p[i]-m[i]), "minus remainder")
    # Three-coordinate bracket used in the single-orbit criterion.
    def jac(V):
        return [[f.diff(j)*D-f*D.diff(j) for j in range(3)] for f in V]
    J, K = jac(F), jac(G)
    C, N = D-2*q*q, 2*u*q
    for i, z in enumerate((C, N, 0)):
        H = sum(J[i][j]*G[j]-K[i][j]*F[j] for j in range(3))
        check(H == Q(2, 9)*(D*D-N*N)*z, "three-coordinate bracket")
    check(u*N-q*C == q*(D-2*a*a), "angular sign")
    for sign in (-1, 1):
        b, s = u+sign*q, t-u+sign*2*q
        bp = b-Q(2, 3)*(b+s-t)
        sp = s-Q(4, 3)*(b+s-t)
        check(bp == u-sign*q and sp == t-u-sign*2*q, "exchange")
        check(2*b*b+(s-t)**2 == 3*u*u+6*q*q, "energy split")
    print("PASS exact collision exchange, weighted fields, alternating remainders and full bracket")


def bracket(sign):
    D, M, N = u*u+q*q, u*u-q*q, 2*u*q
    check(M*M+N*N == D*D, "direction norm")
    F = (Q(2, 3)*u*M, -Q(1, 3)*q*M)
    G = (D*Q(1, 3), N*Q(1, 3))
    # F and G are numerator vectors with common denominator D.
    def jac(V):
        return [[f.diff(j)*D-f*D.diff(j) for j in range(2)] for f in V]
    J, K = jac(F), jac(G)
    for i, z in enumerate((M, N)):
        H = sum(J[i][j]*G[j]-K[i][j]*F[j] for j in range(2))
        check(H == sign*Q(2, 9)*M*M*z, "transported bracket sign/coefficient")
    check(J[0][0] == Q(2, 3)*(M*D+N*N), "first diagonal")
    check(J[1][1] == Q(1, 3)*(N*N-M*D), "second diagonal")
    check(J[0][1]+J[1][0] == -Q(1, 3)*(3*D+M)*N, "mixed entries")
    check(sum((M.diff(j)*D-M*D.diff(j))*F[j] for j in range(2)) == M*N*N,
          "direction derivative")
    check(6*(u*F[0]+q*F[1]) == M*(D+3*M), "radial rate")
    check((1-t)*(4+3*t) == 4-t*(1+3*t), "radial deficit")
    check(Q(103, 97) < 1+Q(1, 16), "phase log")
    check(Q(7, 6)*Q(1, 16)*Q(8, 7) < Q(1, 8), "phase metric loss")
    check(Q(22, 9)*Q(1, 16) < 1, "transport norm")
    check(5-4*(1-t*t-t) == (2*t+1)**2, "second diagonal envelope")
    check(Q(16, 9)+Q(2, 3) == Q(22, 9), "quadratic form envelope")
    print("PASS bracket, angular and radial derivatives, phase envelope")


def spectrum():
    # u represents the positive a_0, t the spectral variable.
    # All entries outside the diagonal that are allowed by (30) are
    # strictly below the diagonal after ordering the coordinates S,W,X,psi.
    order = (1, 2, 0, 3)
    allowed = {(0, 1), (0, 2), (3, 0), (3, 1), (3, 2)}
    check(all(order.index(j) < order.index(i) for i, j in allowed), "triangular order")
    diag = (-3*u, u, Poly(0), -u)
    out = Poly(0)
    for perm in permutations(range(4)):
        inversions = sum(perm[i] > perm[j] for i in range(4) for j in range(i+1, 4))
        term = Poly((-1)**inversions)
        for i, j in enumerate(perm):
            term *= t-diag[i] if i == j else (q if (i, j) in allowed else 0)
        out += term
    check(out == t*(t+3*u)*(t-u)*(t+u), "weighted derivative spectrum")
    print("PASS leading weighted spectrum (-3, 1, 0, -1) times a_0")


def coefficient():
    # kappa = (1/25)*R_*^(-2/3) * mean sin^2(z) (1+.03 cos z)^(-1/3).
    # m_j=mean sin^2(z) cos^(2j)(z); m_(j+1)/m_j=(2j+1)/(2j+4).
    eps, r = Q(".03"), Q(".97")
    m, b, total = Q(1, 2), Q(1), Q(0)
    for n in range(24):
        if n % 2 == 0:
            total += b*m*eps**n
            m *= Q(n+1, n+4)
        b *= (Q(1, 3)+n)/(n+1)
    # Absolute binomial coefficients <= 1 and odd moments vanish.
    lower = total/25
    upper = (total+eps**24/(1-eps))/25
    lo, hi = Q(1), Q(2)
    for _ in range(100):
        mid = (lo+hi)/2
        if mid**3*r*r < 1:
            lo = mid
        else:
            hi = mid
    check(lo**3*r*r <= 1 <= hi**3*r*r, "rational cube-root bracket")
    lower, upper = lower*lo, upper*hi
    check(Q(".02041129") < lower < upper < Q(".02041130"), "kappa range")
    low_e, high_e = Q(3, 4)*lower**2, Q(3, 4)*upper**2
    check(high_e < Q(".00031247"), "energy coefficient")
    for label, left, right in (("kappa", lower, upper), ("3*kappa^2/4", low_e, high_e)):
        print("PASS {} in ({}, {})".format(
            label, decimal_out(left, 18), decimal_out(right, 18, True)))


if __name__ == "__main__":
    time_and_phase_checks()
    fields()
    bracket(1)
    negative("reverse the averaging bracket", lambda: bracket(-1))
    spectrum()
    coefficient()
    print("All exact checks passed. No assertion of entrance or global regularity.")
