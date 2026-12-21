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


class CheckFailure(ArithmeticError):
    """Only failed mathematical checks can satisfy a negative control."""


def check(condition, what):
    if not condition:
        raise CheckFailure(what)


def negative(name, function, expected):
    try:
        function()
    except CheckFailure as exc:
        check(str(exc) == expected, "wrong failure for " + name + ": " + str(exc))
        print("NEGATIVE rejected:", name, "-", exc)
    else:
        raise RuntimeError("negative control incorrectly passed: " + name)


EPS, OMEGA, ALPHA = Q(3, 100), 20, Q(3, 20)
R_MIN, R_MAX = 1-EPS, 1+EPS
BETA, GAMMA, L_MAX = Q(5, 2), Q(8, 3), Q(1, 16)


def decimal_out(x, places, up=False):
    scale = 10**places
    p = x.numerator * scale
    d = x.denominator
    a = -((-p)//d) if up else p//d
    return "{}.{:0{}d}".format(a//scale, a % scale, places)


def window(periods):
    B, L, a = R_MAX, Q("30.55"), ALPHA
    check(30*B*(1-a*a/2) > L, "initial w")
    check((5/B-Q("0.6"))**2 > Q("12.36"), "cutoff derivative")
    check(Q("0.6")**2-Q("12.36") == -12, "log coefficient")
    # exp(1.82) > L/5, using only positive Maclaurin terms.
    b = Q("1.82")
    check(sum(b**i/factorial(i) for i in range(10)) > L/5, "log upper bound")
    delta_lower = (L*L-25)/(B*B)-Q("2.4")*(L-5)/B-24*b
    check(delta_lower > Q("752.948") > 744, "31-period margin")
    check(delta_lower > 24*periods, "window cost exceeds certified potential drop")
    print("PASS regularity through {} periods; potential drop > {} > {}".format(
        periods, decimal_out(delta_lower, 3), 24*periods))


def time_and_phase_checks():
    window(31)
    negative("claim 32 periods from the same budget", lambda: window(32),
             "window cost exceeds certified potential drop")
    # R=1+eps*c, c=cos(omega*t). Remove sin^2 using 1-c^2.
    c, speed, accel = t, OMEGA*EPS, OMEGA**2*EPS
    check((R_MIN, R_MAX, 2*R_MAX, speed, accel) ==
          (Q(".97"), Q("1.03"), Q("2.06"), Q("0.6"), 12), "wall data")
    K = speed**2*(1-c*c)-(1+EPS*c)*accel*c
    check(K == -12*c-Q(".36")*(2*c*c-1), "K harmonics")
    check(-OMEGA*K.diff(3) == 240*(1+Q(".12")*c), "k sine factor")
    check(12+speed**2 == Q("12.36") and 2*accel == 24, "K bound and positive variation")
    check(Q(1, 4)-t*(1-t) == (t-Q(1, 2))**2, "flight kernel upper bound")
    # Multiply the cutoff derivative by w. Its derivative is positive above 5.
    check(2*((t*(1/R_MAX)-speed)**2-Q("12.36")) ==
          2*t**2*(1/R_MAX**2)-Q("2.4")*t*(1/R_MAX)-24, "potential derivative")
    p = EPS/2
    factor = 2**2+Q(1, 3)**2
    C = factor*OMEGA**2*p*p
    check(p == Q(3, 200) and factor == Q(37, 9) and C == Q("0.37")
          and 9*C < 30**2, "phase monomial coefficient")
    check(4*OMEGA == 80 and 80**2 > 2*factor*OMEGA**2, "constant flight modulus")
    # Integral of z^j (1-z)^k on [0,1].
    def beta(j, k):
        return Q(factorial(j)*factorial(k), factorial(j+k+1))
    check(beta(1, 1) == Q(1, 6) and beta(2, 1) == Q(1, 12), "w quadrature")
    check(beta(0, 2) == Q(1, 3) and beta(1, 2) == Q(1, 12), "D quadrature")
    # Coefficient in the gap consistency equation near minimum radius.
    check(Q(1, 2)-2*beta(2, 1)-(beta(0, 2)-beta(1, 2)) == Q(1, 12),
          "quadratic accumulation coefficient")
    # Flight deficits at the minimum and the two backward trial signs.
    slope = 240*OMEGA*(1-4*EPS)
    check(slope == 4224 and Q(4, 3)*accel/2 == 8, "terminal slope and H")
    check(Q(1, 6)+Q(1, 3)-Q(1, 12) == Q(5, 12) < Q(1, 2),
          "terminal deficit comparison")
    check(Q(1, 24) < Q(1, 12) < Q(1, 6), "backward trial signs")
    # With t=M/delta in [0,1], (11) beats the longest opposite flight.
    check(Q(3, 4)-t*(1-t*Q(1, 4)) == (1-t)*(3-t)*Q(1, 4), "length maximum")
    check(Q(1, 3)-t*Q(1, 4)-(1-t)*Q(1, 6)-Q(1, 12) ==
          (1-t)*Q(1, 12), "opposite-label contradiction")
    # At r=1/(3(1+j)), j=J/k >= 1 bounds H_A/k from above.
    check(9*(1+t)**2-9*(t-1)*(1+t)-1 == 17+18*t, "positive-k contradiction")
    e = Q(".14")
    check(1-4*EPS == Q(".88") and (240*(1-4*EPS)*(e-e**3/6))**2 > 64*12,
          "phase inequality")
    # For c=-cos in [0,1], R R'' = 12 c (1-eps*c) increases up to c=1.
    check(1-2*EPS > 0 and accel*R_MIN == Q("11.64") < Q("3.42")**2,
          "terminal tangential speed")
    check(speed*e == Q(".084") and speed*e/2 == Q(".042"), "terminal wall speed")
    energy = ((speed*e)**2+accel*R_MIN)/2+(Q("3.42")+speed*e/2)**2/4
    check(energy < Q("8.81989") < 9, "terminal energy")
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


def positive_coefficients(poly, what):
    """Certify nonnegativity on the nonnegative orthant, including its faces."""
    check(all(c >= 0 for c in Poly.cast(poly).coeff.values()), what)


def energy_split(weight):
    # Independent expansion from physical velocity, with a=delta, t=U.
    # The common normal term 2(n_i^+)^2 is subtracted from 4E on both sides.
    for sign in (-1, 1):
        b, s = u+sign*q, t-u+sign*2*q
        bp = b-Q(2, 3)*(b+s-t)
        sp = s-Q(4, 3)*(b+s-t)
        check(bp == u-sign*q and sp == t-u-sign*2*q, "exchange")
        check(b+s-t == 3*sign*q, "slip")
        leading = 3*(u*u+weight*q*q)
        check(2*b*b+(s-t)**2 == leading, "nonzero-q energy split")
        physical = 2*(b+a)**2+s*s
        check(physical-leading == 4*b*a+2*a*a+2*t*(s-t)+t*t, "interior energy")
        check(2*(u*u+q*q)-b*b == (u-sign*q)**2, "active velocity bound")
        check(5*(u*u+q*q)-(s-t)**2 == (2*u+sign*q)**2, "spin bound")
    check(weight >= 1 and Q(3, 4)*weight == Q(3, 2), "speed and energy normalization")
    # Enclose the all-size remainder in 4E. Distances w are nonnegative.
    speed, chord, cut = OMEGA*EPS, 2*R_MAX, Q(1, 3)
    delta, change = Q("1.3"), 7
    check(chord*speed/R_MIN < delta, "active interpolation error")
    k_max = EPS*OMEGA**3*(1+4*EPS)
    check(k_max == 240*Q("1.12") and k_max*cut**2/6 < change, "short-flight w error")
    check(R_MAX*(chord/cut+speed) < change, "long-flight endpoint bound")
    check(speed+change/R_MIN <= 8, "normal speed offset")
    check(4*(8**2+q*q)-2*(8+q)**2 == 2*(8-q)**2, "squared normal bound")
    check(4*8**2+2*delta**2+(speed/2)**2 <= 260 and 4/R_MIN**2 <= 5,
          "constant and w^2 terms in energy error")
    # 4 delta sqrt(2) + speed sqrt(5) <= 10, using upper bounds on the roots.
    check(Q(3, 2)**2 >= 2 and Q(5, 2)**2 >= 5 and
          4*delta*Q(3, 2)+speed*Q(5, 2) <= 10, "linear energy error")
    print("PASS (18) both signs and collision exchange; |4E-3u^2-6q^2| <= 260+10d+5w^2")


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
    check(D*D-N*N == Ap*Am, "nonnegative angular weight")
    check((u*u+q*q)**2-N*N == (u*u-q*q)**2, "planar zero directions")
    # (16): substitute h V^2 = 2w + h Kbar, multiply by 1-rho h.
    # Here u=w, q=rho, a=Kbar-(R')^2, t=h.
    check((2*u+t*a+2*u*q*t)*(1-q*t)-2*u == t*a-t*t*q*(a+2*u*q),
          "integral cancellation")
    # (17) and the continuous correction have exactly opposite endpoint terms.
    correction = (1-t)*u-t*q
    check(correction.diff(3) == -(u+q), "endpoint correction derivative")
    check((u+q)-(q+a)-u+a == 0, "alternating pair boundary cancellation")
    # Trapezoid rule with different endpoint weights, up to the quadrature error.
    check((u+q)*(t+a)*Q(1, 2)-u*t-q*a == (u-q)*(a-t)*Q(1, 2),
          "trapezoid imbalance")
    # (2) over a pair: for inverse weights p,q and durations 2wp,2wq.
    check(Q(1, 3)*a*((2*a*u)**2+(2*a*q)**2) ==
          Q(2, 3)*(2*a)*a*a*(u*u+q*q), "normal drift factor")
    # Derivatives of (p^2+q^2)/(p+q) lie in [-1,1] for p,q>0.
    derivative = 2*u*(u+q)-(u*u+q*q)
    for sign in (-1, 1):
        positive_coefficients((u+q)**2+sign*derivative, "normal drift derivative")
    print("PASS weighted fields, alternating remainders, normal drift and (33) full bracket")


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
    check(J[0][1] == -Q(2, 3)*(D+M)*N, "first mixed entry")
    check(J[1][0] == -Q(1, 3)*(D-M)*N, "second mixed entry")
    def directional(num, den):
        return sum((num.diff(j)*den-num*den.diff(j))*F[j] for j in range(2))
    check(directional(M, D) == M*N*N, "m derivative")
    check(directional(N*N, D*D) == -2*M*M*N*N*D, "n^2 derivative")
    # On the horizontal axis m=1, n=0. At (-1,r) the inverse ratio
    # has linear term -exp(L)*r. Transport multiplies it by exp(-L/3).
    check(1-Q(1, 3) == Q(2, 3), "transverse transport exponent")
    check((2*u*q).diff(1) == 2*u and (M*M*N).diff(1) == 2*u*M*M-4*q*M*N,
          "linear term in transported bracket")
    print("PASS (19)-(21) planar bracket, Jacobian, direction derivatives and ray factors")


def transport(gamma):
    gamma = Q(gamma)
    # Check the quadratic-form envelope on the entire interval -1 <= m <= 1.
    m = t
    check(gamma >= 2 and 2*gamma-(2*(1+m)+gamma*(1-m)) == (gamma-2)*(1+m),
          "weighted mixed entry")
    check(Q(5, 12)-Q(1, 3)*(1-m*m-m) == Q(1, 12)*(2*m+1)**2,
          "second diagonal envelope")
    # Here u=|nX|, q=|Y|. This is the Young inequality as a square.
    check((4*gamma/9)*u*u+(gamma/4)*q*q-(2*gamma/3)*u*q ==
          gamma*(Q(2, 3)*u-Q(1, 2)*q)**2, "weighted Young inequality")
    check(Q(5, 12)+Q(1, 4) == Q(2, 3), "Y coefficient")
    rate = Q(2, 3)+4*gamma/9
    check(rate <= 2 and 2*L_MAX == Q(1, 8), "variational growth")
    # xi=n_0^2 in [0,1]. Use sqrt(1+x) <= 1+x/2 and exp(-x) >= 1-x.
    xi, slope = t, (gamma-1)/2
    check((1+slope*xi)**2-(1+(gamma-1)*xi) == (slope*xi)**2, "sqrt tangent")
    positive_coefficients(1-2*L_MAX*xi-(1-xi)*(1+slope*xi),
                          "transport scalar envelope")
    # Independent test: square the scalar multiplier. Its derivative after
    # division by (1-xi)*exp(xi/4) is nonpositive throughout [0,1].
    linear = 1+(gamma-1)*xi
    derivative = (-2*linear+(gamma-1)*(1-xi)
                  +4*L_MAX*(1-xi)*linear)
    positive_coefficients(-derivative, "monotone squared transport multiplier")
    check(rate == Q(50, 27) and slope == Q(5, 6), "transport constants")
    print("PASS (20) velocity weight 8/3; growth 50/27 < 2; full scalar envelope")


def phase_metric(beta):
    beta = Q(beta)
    # Differentiate the pulled-back squares directly from (12), clearing D.
    # The third coordinate a is free. No small-a approximation is used.
    check(0 < R_MIN <= R_MAX and R_MAX/R_MIN == Q(103, 97) < 1+L_MAX, "phase log")
    D = u*u+q*q+a*a
    Fu, Fq = Q(2, 3)*u*(D-2*q*q), Q(1, 3)*q*(D-2*u*u)
    def scaled_derivative(poly):
        return poly.diff(0)*Fu+poly.diff(1)*Fq-Q(4, 3)*D*poly
    check(scaled_derivative(q*q) == -Q(2, 3)*(D+2*u*u)*q*q, "scaled q monotonicity")
    loss = -scaled_derivative(u*u+beta*q*q)
    check(loss == Q(2, 3)*(4*u*u+beta*(D+2*u*u))*q*q, "three-coordinate phase derivative")
    rate = Q(2, 3)*(4+3*beta)
    check(rate*D*q*q-loss == Q(2, 3)*(4+2*beta)*(q*q+a*a)*q*q, "phase loss maximum")
    # Also test the integrated inequality directly as a quadratic form.
    check(beta-rate*L_MAX >= 2, "insufficient phase margin for q^2")
    positive_coefficients((u*u+beta*q*q)-rate*L_MAX*q*q-(u*u+2*q*q),
                          "phase comparison in all directions")
    check(rate == Q(23, 3) and rate*L_MAX == Q(23, 48)
          and beta-rate*L_MAX == Q(97, 48), "phase constants")
    print("PASS (22) size weight 5/2; phase loss <= 23/48; q^2 coefficient >= 97/48 > 2")


def directional_loss(claim):
    b, g = BETA, GAMMA
    # p=(u,q), velocity=(a,t); clear ||p||_beta^2 in the dual estimate.
    norm2 = u*u+b*q*q
    dual_num = u*u+(b*b/g)*q*q
    check(dual_num*(a*a+g*t*t)-(u*a+b*q*t)**2 ==
          Q(1, 1)/g*(g*u*t-b*q*a)**2, "weighted Cauchy-Schwarz")
    gap = 1-b/g
    check(gap == Q(1, 16) and norm2-dual_num == gap*b*q*q, "dual deficit")
    check(b*q*q*(u*u+q*q)-q*q*norm2 == (b-1)*u*u*q*q and b > 1,
          "direction ratio lower bound")
    check((1-t*Q(1, 2))**2-(1-t) == t**2*Q(1, 4), "square-root upper tangent")
    check(0 < claim <= gap/2, "directional loss exceeds certified margin")
    # Independent direct squared comparison: r^2=q^2/(u^2+q^2).
    size2 = u*u+q*q
    positive_coefficients(norm2*(size2-claim*q*q)**2-dual_num*size2**2,
                          "global projected velocity inequality")
    check(norm2*((u+a)**2+b*(q+t)**2) ==
          (norm2+u*a+b*q*t)**2+b*(u*t-q*a)**2, "norm increment determinant")
    # Cross term C*r*W/t <= A*r^2/2 + C^2 W^2/(2 A t^2), cleared by 2A.
    check(u*u*q*q+a*a*t*t-2*u*q*a*t == (u*q-a*t)**2, "absorption of mixed error")
    print("PASS (23) dual deficit 1/16, radial loss r^2/32 and exact norm remainder")


def growth_powers(normal_power):
    # Uniform estimates use w=O(t^normal_power), h=O(w/t^2) in the cone.
    h = normal_power-2
    coarse = normal_power-1
    check(coarse < 0 and h < 0, "late cone scales")
    check(normal_power+h-1 == 2*normal_power-3, "cut flights and w derivative")
    # With h_max = O(W/t^2), sum h_i^2 <= P h_max on whole flights.
    # The trapezoid imbalance also contains sum h_i^3/t.
    check(2*h-1 <= normal_power+h-1 and normal_power >= 0,
          "short-flight trapezoid remainder")
    check(2*(u*u+q*q)-(u+q)**2 == (u-q)**2, "determinant remainder absorption")
    # After absorption of the cross term, bounded total error needs exponent < -1.
    exponent = 2*coarse
    check(exponent < -1, "period error is not summable")
    check(exponent == -Q(4, 3) and 2*normal_power == Q(2, 3) < 1, "remainder powers")
    # u=kappa, q=bounded speed error, t=time, a=exp(-4L/3).
    remainder = Q(3, 4)*a*((u*t+q)**2-(u*t)**2)
    check(remainder == Q(3, 4)*a*(2*u*t*q+q*q)
          and all(index[3] <= 1 for index in remainder.coeff), "at most linear remainder")
    check(2*ALPHA == Q(".3") and 1/(2*ALPHA) == Q(10, 3), "angle normalization")
    upper = Q(3, 4)*a*(u*t)**2+q*(1+t)
    check((ALPHA-(-ALPHA))*upper*(1/(2*ALPHA)) == upper, "uniform mean including remainder")
    # Strip and single-orbit implications: X_i ~ i^(-1/3), dt_i ~ X_i^2.
    inverse_speed = Q(1, 3)
    check(4*inverse_speed > 1 and 3*inverse_speed == 1, "strip sums")
    time_power = 1-2*inverse_speed
    check(time_power == inverse_speed and 1/time_power == 3, "physical time versus index")
    width, energy = -inverse_speed/time_power, 2*inverse_speed/time_power
    check((width, energy, width+energy) == (-1, 2, 1), "width and mean growth")
    check(2*Q(1, 2) == 1 and 2*normal_power <= 1, "single-orbit linear alternative")
    print("PASS summable t^(-4/3), (1) O(1+T), normalized upper mean and strip powers")


def spectrum():
    # u represents the positive a_0, t the spectral variable.
    # All entries outside the diagonal that are allowed by (30) are
    # strictly below the diagonal after ordering the coordinates S,W,X,psi.
    order = (1, 2, 0, 3)
    allowed = {(0, 1), (0, 2), (3, 0), (3, 1), (3, 2)}
    check(all(order.index(j) < order.index(i) for i, j in allowed), "triangular order")
    # Leading derivatives from (21), (27)-(28), in the weighted variations.
    f0, gs0 = -u, 2*u-u
    check((3*f0, gs0, f0) == (-3*u, u, -u), "leading derivative entries")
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


def product(values):
    result = 1
    for value in values:
        result *= value
    return result


def cosine_moment(n):
    return Q(factorial(n), 2**n*factorial(n//2)**2)


def coefficient():
    # kappa = (1/25)*R_*^(-2/3) * mean sin^2(z) (1+.03 cos z)^(-1/3).
    # m_j=mean sin^2(z) cos^(2j)(z); m_(j+1)/m_j=(2j+1)/(2j+4).
    eps, r = EPS, R_MIN
    check(Q(2, 9)*(OMEGA*eps)**2/2 == Q(1, 25) and Q(2, 3)-1 == -Q(1, 3),
          "mean prefactor")
    m, b, total = Q(1, 2), Q(1), Q(0)
    for n in range(24):
        check(0 < b <= 1 and b == Q(1, 3**n*factorial(n))*product(3*j+1 for j in range(n)),
              "binomial coefficients")
        if n % 2 == 0:
            # Independently integrate cos^n - cos^(n+2) by the constant Fourier mode.
            check(m == cosine_moment(n)-cosine_moment(n+2), "even moments")
            total += b*m*eps**n
            m *= Q(n+1, n+4)
        b *= (Q(1, 3)+n)/(n+1)
    check(0 < eps < 1 and Q(1, 3) < 1, "geometric bound on all later terms")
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
    check(Q(".020411295") < lower < upper < Q(".020411296"), "kappa range")
    low_e, high_e = Q(3, 4)*lower**2, Q(3, 4)*upper**2
    check(high_e < Q(".00031247"), "energy coefficient")
    check(Q(".020411295022811701") < lower < upper < Q(".020411295022811702")
          and Q(".000312465723381193") < low_e < high_e < Q(".000312465723381194"),
          "reported decimal enclosures")
    for label, left, right in (("kappa", lower, upper), ("3*kappa^2/4", low_e, high_e)):
        print("PASS {} in ({}, {})".format(
            label, decimal_out(left, 18), decimal_out(right, 18, True)))


if __name__ == "__main__":
    time_and_phase_checks()
    fields()
    bracket(1)
    negative("reverse the averaging bracket", lambda: bracket(-1),
             "transported bracket sign/coefficient")
    energy_split(2)
    negative("old q^2/2 in (18)", lambda: energy_split(Q(1, 2)), "nonzero-q energy split")
    transport(GAMMA)
    negative("increase transport weight to 3", lambda: transport(3),
             "transport scalar envelope")
    phase_metric(BETA)
    negative("Euclidean size in (22)", lambda: phase_metric(1),
             "insufficient phase margin for q^2")
    directional_loss(Q(1, 32))
    negative("double the directional loss", lambda: directional_loss(Q(1, 16)),
             "directional loss exceeds certified margin")
    growth_powers(Q(1, 3))
    negative("use only the square-root normal bound", lambda: growth_powers(Q(1, 2)),
             "period error is not summable")
    spectrum()
    coefficient()
    print("All exact checks passed. No assertion of entrance or global regularity.")
