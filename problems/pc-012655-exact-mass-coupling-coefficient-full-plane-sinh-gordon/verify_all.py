#!/usr/bin/env python3
"""Offline exact certificates for the calculations in proof.md.

Only the Python standard library is needed. All scalar arithmetic used in
certificates is integral or rational. The analytic arguments are in the paper.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import comb


class Mismatch(Exception):
    pass


def require(test, label):
    if not test:
        raise Mismatch(label)


class Poly:
    """Sparse rational polynomial with a sorted tuple of factors per term."""

    def __init__(self, x=0):
        if isinstance(x, dict):
            self.p = {a: Q(b) for a, b in x.items() if b}
        elif isinstance(x, str):
            self.p = {(x,): Q(1)}
        elif isinstance(x, Poly):
            self.p = x.p
        else:
            self.p = {(): Q(x)} if x else {}

    def __eq__(self, x):
        return self.p == Poly(x).p

    def __neg__(self):
        return Poly({k: -v for k, v in self.p.items()})

    def __add__(self, x):
        p = self.p.copy()
        for k, v in Poly(x).p.items():
            p[k] = p.get(k, 0) + v
        return Poly(p)

    __radd__ = __add__

    def __sub__(self, x):
        return self + (-Poly(x))

    def __rsub__(self, x):
        return Poly(x) + (-self)

    def __mul__(self, x):
        p = {}
        y = Poly(x)
        for i, v in self.p.items():
            for j, w in y.p.items():
                k = tuple(sorted(i + j))
                p[k] = p.get(k, 0) + v*w
        return Poly(p)

    __rmul__ = __mul__

    def __pow__(self, n):
        if type(n) is not int or n < 0:
            raise ValueError("nonnegative integer exponent required")
        y = Poly(1)
        for _ in range(n):
            y = y*self
        return y

    def through(self, var, degree):
        return Poly({k: v for k, v in self.p.items() if k.count(var) <= degree})


def check_curvature(radius=Q(6, 5), loss=Q(3, 2), claimed=Q(9, 10)):
    # Bound min(4,1/r) by 1/(1+r) + 5/(1+r)^2. After clearing
    # denominators the required functions increase up to 1/4, then decrease.
    x = Q(1, 4)
    require(4*(1+x)**2 - (1+x) == 1+1/x == 5, "Fourier comparison")
    # Additive Gaussian smoothing and conditional entropy.
    inv_lsi = 1 + 1/(1-Q(2, 3))
    require(inv_lsi == 4 and 2*inv_lsi/160 <= Q(1, 20), "entropy loss")
    # 2 a b <= a^2 + b^2, with a = ||z||, b = sqrt(||z||^2+E).
    eta, ell = Q(1, 100), Q(1, 10)
    coefficients = (1-3*eta-Q(1, 20), 1-ell**2/4-2*eta, 1-Q(1, 20))
    require(min(coefficients) >= claimed, "real form bound")
    # From degree two onward successive cosh terms have ratio <= x^2/12.
    ratio = (ell*radius)**2/12
    require(ratio < 1 and radius**2/(1-ratio) <= loss, "complex twist")
    margin = claimed*(1+claimed)-loss
    require(min(margin, claimed) >= Q(1, 5), "projected coercivity")
    require(1+Q(1, 10) < radius, "pole circles")
    return margin


def check_blocks(sign=-1, score_shift=1):
    # General symmetric 1+2 Schur elimination, with a full 2x2 Q block.
    r, h, b, x, y, a, c, d = map(Poly, "rhbxyacd")
    det_q = a*d-c*c
    schur = d*x*x-2*c*x*y+a*y*y
    det = (r+h)*det_q-x*(x*d-c*y)+y*(c*x-a*y)
    require(det == (r+h)*det_q+sign*schur, "Schur sign")
    # Exact identity (23)-(24) after clearing the pole denominator.
    den = r+h-b
    lhs = r*r+(-r+score_shift*h)*den
    rhs = b*den+(b-h)**2
    require(lhs == rhs, "score term")
    # Second derivative of Var_s(F) for an even joint law of F,X
    # under exp(s X). Compute Taylor polynomials modulo s^3.
    s, ff, xx, fx, ffxx = map(Poly, ("s", "ff", "xx", "fx", "ffxx"))
    inv_z = 1-Q(1, 2)*s**2*xx
    var = (ff+Q(1, 2)*s**2*ffxx)*inv_z-(s*fx*inv_z)**2
    require(var.through("s", 2) == ff+Q(1, 2)*s**2*(ffxx-ff*xx-2*fx**2),
            "pinning derivative")


def check_wick(subtraction=3):
    # Gaussian pairing recursion with arbitrary two marginal variances.
    a, c, d = map(Poly, "acd")

    @lru_cache(None)
    def moment(i, j):
        if i+j == 0:
            return Poly(1)
        if i == 0:
            return (j-1)*d*moment(0, j-2) if j >= 2 else Poly()
        same = (i-1)*a*moment(i-2, j) if i >= 2 else 0
        cross = j*c*moment(i-1, j-1) if j else 0
        return same + cross

    square = moment(2, 2)-a*moment(0, 2)-d*moment(2, 0)+a*d
    cube = (moment(3, 3)-subtraction*(a*moment(1, 3)+d*moment(3, 1))
            +subtraction**2*a*d*moment(1, 1))
    require(square == 2*c**2 and Q(1, 4)*square == Q(1, 2)*c**2,
            "square pairing")
    require(cube == 6*c**3, "cube subtraction")
    return (Q(1, 6)**2*cube).p[("c", "c", "c")]


def check_integral(shell=1, odd_factor=2):
    # r = scale*(x,y,1). Clear the Schwinger denominator.
    x, y, h = map(Poly, "xyh")
    r, s, z = h*x, h*y, h
    U = r*s+r*z+s*z
    require((r+s+z)*U-shell*r*s*z == h**3*(x+y)*(1+x)*(1+y),
            "on-shell factorization")
    # Partial fractions in y for the two linear factors.
    require((x+y)-(1+y) == x-1 and (x+1)*(x-1) == x**2-1,
            "partial fractions")
    # pi^2 coefficient from the odd part of Basel, then divide by 16*pi^2.
    pi_squared_coeff = odd_factor*(1-Q(1, 4))*Q(1, 6)
    require(pi_squared_coeff == Q(1, 4), "inversion factor")
    return pi_squared_coeff / 16


def tail_bound(N, sign):
    """Rational telescoping comparison valid on the whole half-line n >= N.

    T(n) = sum_j c_j / n^j. Solve for T(n)-T(n+1) matching the
    series for (2n+1)^(-2). Perturb the last coefficient, then prove
    the required sign after clearing denominators and translating n=N+k.
    """
    degree = 12
    c = {}
    for j in range(1, degree+1):
        k = j+1
        target = Q((-1)**(k-2)*(k-1), 2**k)
        prev = sum((-1)**(k-i+1)*comb(k-1, k-i)*v for i, v in c.items())
        c[j] = (target-prev)/j
    c[degree] += sign
    n = N+Poly("k")

    def num(x):
        return sum(v*x**(degree-j) for j, v in c.items())

    delta = num(n)*(n+1)**degree-num(n+1)*n**degree
    cert = sign*((2*n+1)**2*delta-n**degree*(n+1)**degree)
    require(cert.p.get((), 0) > 0 and all(v >= 0 for v in cert.p.values()),
            "telescoping tail sign")
    return sum(v/N**j for j, v in c.items())


def atan_bounds(n):
    # Consecutive partial sums of atan(1/n).
    m = 24
    low = sum(Q((-1)**k, (2*k+1)*n**(2*k+1)) for k in range(m))
    return low, low+Q(1, (2*m+1)*n**(2*m+1))


def independent_interval(expected, machin=239):
    # Machin formula. The angle is positive and below 4/5 < pi/2.
    x = Q(1, 5)
    for _ in range(2):
        x = 2*x/(1-x*x)
    y = Q(1, machin)
    require((x-y)/(1+x*y) == 1 and y < Q(1, 5), "Machin angle")
    a, b = atan_bounds(5)
    c, d = atan_bounds(machin)
    p, q = 16*a-4*d, 16*b-4*c
    require(3 < p < q < 4, "pi bounds")
    N = 64
    head = sum(Q(1, (2*j+1)**2) for j in range(N))
    lo = 2*(head+tail_bound(N, -1))/(16*q*q)
    hi = 2*(head+tail_bound(N, 1))/(16*p*p)
    require(lo <= expected <= hi and 0 < hi-lo < Q(1, 10**22),
            "independent integral interval")
    # Outward decimal display uses only Euclidean division.
    scale = 10**22
    left = (lo.numerator*scale)//lo.denominator
    right = -((-hi.numerator*scale)//hi.denominator)
    require(Q(left, scale) <= lo <= hi <= Q(right, scale), "rounding")
    return f"[0.{left:022d}, 0.{right:022d}]", p, q


def check_gamma(reg_power=2, trigamma_half=Q(1, 2)):
    # Log jets of the original gamma expression and m_* through u^2.
    # L=log(2), P=log(pi), D=log(Creg), E=Euler, Z=pi^2, H=log(mu).
    u, L, P, D, E, Z, H = map(Poly, "uLPDEZH")
    s = Q(1, 2)*(1-u+u**2)
    z = u*s
    require(((1+u)*s).through("u", 2) == Q(1, 2), "scaling exponent")

    def lg_one(x):
        return -E*x+Q(1, 12)*Z*x**2

    def lg_half(x):
        return Q(1, 2)*P-(E+2*L)*x+trigamma_half*Q(1, 2)*Z*x**2

    # Use Gamma(1-u) = -u Gamma(-u) first.
    log_flz = (2*L+Q(1, 2)*P-lg_half(-z)-lg_one(z)
               +s*(P+H-3*L+reg_power*u*D+lg_one(u)-lg_one(-u)))
    log_ref = s*(L+P+H+2*u*(D+L-E))
    jet = (log_flz-log_ref).through("u", 2)
    require(jet.through("u", 1) == 0, "regulator cancellation")
    require(jet == -Q(1, 12)*Z*u**2, "gamma expansion")
    return jet.p[("Z", "u", "u")]


def check_mass(wick, integral, jet, charge_sq=8, root=Q(1, 2)):
    # t^2 = charge_sq*pi*u. Coefficients below are in units of pi^2.
    squared = -wick*integral*charge_sq**2
    mass = squared*root
    require(2*mass == squared, "square root")
    require(mass == jet, "mass normalization")
    return squared, mass


def negative_controls(wick, integral, jet):
    # A negative test passes only on the named certificate failure.
    cases = (
        ("real form bound", lambda: check_curvature(claimed=Q(99, 100))),
        ("complex twist", lambda: check_curvature(radius=Q(5, 4))),
        ("projected coercivity", lambda: check_curvature(loss=Q(8, 5))),
        ("Schur sign", lambda: check_blocks(sign=1)),
        ("score term", lambda: check_blocks(score_shift=0)),
        ("cube subtraction", lambda: check_wick(subtraction=2)),
        ("on-shell factorization", lambda: check_integral(shell=-1)),
        ("inversion factor", lambda: check_integral(odd_factor=1)),
        ("Machin angle", lambda: independent_interval(integral, machin=238)),
        ("independent integral interval", lambda: independent_interval(Q(1, 63))),
        ("regulator cancellation", lambda: check_gamma(reg_power=1)),
        ("gamma expansion", lambda: check_gamma(trigamma_half=Q(1, 6))),
        ("square root", lambda: check_mass(wick, integral, jet, root=1)),
        ("mass normalization", lambda: check_mass(wick, integral, jet, charge_sq=4)),
    )
    for i, (label, fn) in enumerate(cases, 1):
        try:
            fn()
        except Mismatch as exc:
            require(str(exc) == label, "unexpected negative-control failure")
            print(f"REJECT {i:02d}  {label}")
        else:
            raise Mismatch("negative control accepted: "+label)
    return len(cases)


def main():
    print("PC-12655 | Exact algebra and rational interval certificates")
    margin = check_curvature()
    print(f"PASS  Form constants and complex strip | residual margin {margin}")
    check_blocks()
    print("PASS  Schur determinant, score covariance and pinning identities")
    wick = check_wick()
    print(f"PASS  Wick contractions | cubic covariance factor {wick}")
    integral = check_integral()
    print(f"PASS  On-shell parameter reduction | integral {integral}")
    interval, p, q = independent_interval(integral)
    print("PASS  Independent rational enclosure "+interval)
    jet = check_gamma()
    msq, mass = check_mass(wick, integral, jet)
    print(f"PASS  Squared-mass and mass coefficients in units of pi^2 | {msq}, {mass}")
    print(f"PASS  Normalized gamma prediction in units of pi^2 | {jet}")
    require(-Q(823, 1000) < mass*q*q < mass*p*p < -Q(822, 1000),
            "coefficient interval")
    print("PASS  Mass correction lies in (-0.823, -0.822)")
    n = negative_controls(wick, integral, jet)
    print(f"PASS  Rejected {n} of {n} negative controls")
    print("The finite certificates passed. The analytic proof requires expert review.")


if __name__ == "__main__":
    main()
