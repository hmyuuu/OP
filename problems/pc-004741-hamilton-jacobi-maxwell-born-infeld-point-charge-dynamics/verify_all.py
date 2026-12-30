"""Finite exact checks for PC-4741. No file I/O, external inputs, or imports
outside the standard library. This is not a machine proof of convergence.
"""
from fractions import Fraction as Q
from math import comb, factorial


class Failure(Exception):
    pass


def require(condition, name):
    if not condition:
        raise Failure(name)


# Jets in t, r, mu. No truncation of mu. Extra headroom for derivatives.
LIMIT = 13


class Poly(dict):
    def __init__(self, value=0):
        if isinstance(value, dict):
            super().__init__((k, Q(v)) for k, v in value.items()
                             if v and k[0] + k[1] <= LIMIT)
        else:
            super().__init__({(0, 0, 0): Q(value)} if value else {})

    def __add__(self, other):
        out = self.copy()
        for k, v in aspoly(other).items():
            out[k] = out.get(k, 0) + v
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        out = {}
        other = aspoly(other)
        for (a, b, c), v in self.items():
            for (i, j, l), w in other.items():
                if a + b + i + j <= LIMIT:
                    k = a+i, b+j, c+l
                    out[k] = out.get(k, 0) + v*w
        return Poly(out)

    __rmul__ = __mul__

    def __pow__(self, n):
        require(isinstance(n, int) and n >= 0, "integer power")
        p = Poly(1)
        for _ in range(n):
            p = p*self
        return p

    def d(self, axis):
        out = {}
        for k, v in self.items():
            if k[axis]:
                new = list(k)
                new[axis] -= 1
                out[tuple(new)] = v*k[axis]
        return Poly(out)

    def part(self, n, lower=0):
        return Poly({k: v for k, v in self.items() if lower <= k[0]+k[1] <= n})

    def divvar(self, axis):
        require(all(k[axis] > 0 for k in self), "removable division")
        return Poly({tuple(e-(i == axis) for i, e in enumerate(k)): v
                     for k, v in self.items()})

    def radial(self, lam):
        # r = t lambda(t,mu)
        powers = [Poly(1)]
        out = Poly()
        for (a, b, c), v in self.items():
            while len(powers) <= b:
                powers.append(powers[-1]*lam)
            out += Poly({(a+b, 0, c): v})*powers[b]
        return out


def aspoly(x):
    return x if isinstance(x, Poly) else Poly(x)


def binom_series(p, exponent):
    require(not p.part(0), "binomial series center")
    ans = term = Poly(1)
    for j in range(1, LIMIT+1):
        term = term * p * ((Q(exponent) - j + 1)/j)
        if not term:
            break
        ans += term
    return ans


t, r, mu = [Poly({key: 1}) for key in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]
d = 1-mu**2


def check_zero(p, name):
    if p:
        key = min(p, key=lambda k: (sum(k[:2]), k))
        raise Failure(f"{name} at {key} -> {p[key]}")


def flux_residual(k, v, mutation=""):
    L = 1+(d*k).d(2)
    R = r*k.d(1)
    M = v*L-r*k.d(0)+v*mu*R
    if mutation == "drop convective term":
        M -= v*mu*R
    J2 = r**4 + L**2 + d*(R**2-M**2)
    if mutation == "reverse magnetic sign":
        J2 += 2*d*M**2
    if mutation == "omit BI scale":
        J2 -= r**4
    inv = binom_series(J2-1, Q(-1, 2))
    radial = R-v*mu*M
    angular = L-v*d*M
    if mutation == "reverse radial shift":
        radial += 2*v*mu*M
    if mutation == "drop angular shift":
        angular = L
    return (r*M*inv).d(0)+(r*radial*inv).d(1)+(angular*inv).d(2)


def solve_unmapped(y, nmax):
    """Independent recursion in physical radius for
    (d_tt-d_rr)(r*k_n) = source. Set the r=0 value of r*k_n to 0.
    Solve upwards in r from the free r^1 coefficient and
    impose the characteristic value by a homogeneous wave correction.
    """
    global LIMIT
    LIMIT = nmax+2
    v, Y = y.d(0), y.divvar(0)
    lam = binom_series(-d*Y**2, Q(1, 2))-mu*Y
    target = Poly()
    power = Poly(1)
    c = Q(1)
    for i in range(1, LIMIT+1):
        c *= (Q(1, 2)-i+1)/i
        power *= -d*Y**2
        # mu*(sqrt(1-dY^2)-1)/d
        target += mu*c*(-Y**2)*((-d*Y**2)**(i-1))
        if not power:
            break
    target += Y
    check_zero(d*target+mu-(mu*lam+Y), "boundary division")
    k = Poly()
    for n in range(1, nmax+1):
        LIMIT = n+1
        source = flux_residual(k, v).part(n, n).divvar(1)
        F = Poly()
        for j in range(n):
            rhs = F.d(0).d(0)-source
            F += Poly({(a, j+2, c): q/((j+1)*(j+2))
                       for (a, b, c), q in rhs.items() if b == j})
        check_zero(F.d(0).d(0)-F.d(1).d(1)-source, "radial polynomial solve")
        k += F.divvar(1)
        error = (target-k.radial(lam)).part(n, n)
        # ((t+r)^(n+1)-(t-r)^(n+1))/(2^(n+1)*r) on r=t equals t^n
        free = ((t+r)**(n+1)-(t-r)**(n+1)).divvar(1)*Q(1, 2**(n+1))
        k += free*Poly({(0, 0, c): q for (a, b, c), q in error.items()})
    return k, lam


def audit(k, lam, y, n, mutation=""):
    v, Y = y.d(0), y.divvar(0)
    check_zero(flux_residual(k, v, mutation).part(n), "Faraday")
    if mutation == "shift cone":
        lam += mu*Y
    check_zero((lam**2+2*mu*lam*Y+Y**2-1).part(n), "null cone")
    check_zero((mu+d*k.radial(lam)-mu*lam-Y).part(n), "flux matching")
    check_zero((t*k.d(1).radial(lam)+lam*Y).part(n), "radial matching")
    check_zero((t*k.d(0).radial(lam)-v*lam**2).part(n), "temporal matching")
    L = 1+(d*k).d(2)
    R = r*k.d(1)
    M = v*L-r*k.d(0)+v*mu*R
    shifted = M-v*(L+mu*R)
    check_zero((r*L.d(1)-(d*R).d(2)).part(n), "Gauss off pole")
    check_zero((r*L.d(0)+(d*shifted).d(2)).part(n), "radial Ampere")
    check_zero((r*R.d(0)+r*shifted.d(1)-shifted).part(n), "polar Ampere")
    integral = Poly()
    for (i, j, c), q in L.items():
        if c % 2 == 0:
            integral += Poly({(i, j, 0): q*2/(c+1)})
    check_zero(integral-2, "unit charge")
    m = min(a for a, b, c in y)
    coeff = y[m, 0, 0]
    leading = coeff*(t**m-(t-r)**m).divvar(1)
    check_zero(k.part(m-1)-leading, "first moving coefficient")
    # Lab vector wave source times radius, from full spherical curl B
    # and differentiation of E at fixed lab point, including basis terms.
    inv = binom_series(r**4 + L**2-1+d*(R**2-M**2), Q(-1, 2))
    e, f, b = L*inv, R*inv, M*inv

    def lab(p):
        return r*p.d(0)-v*(mu*r*p.d(1)+d*p.d(2))

    radial = -(d*b).d(2)-lab(e)+v*d*f
    polar = -(r*b).d(1)-lab(f)-v*(mu*f+e)
    expected = 2*m*coeff*(t-r)**(m-1)
    check_zero(radial.part(m-1)-mu*expected, "vector source radial")
    check_zero(polar.part(m-1)+expected, "vector source polar")
    # Integrate 2*m*kappa*(t-2s)^(m-1) from 0 to t/2 exactly.
    result = sum(Q((-1)**j*comb(m-1, j), j+1) for j in range(m))
    require(result*coeff*m == coeff, "leading Lorenz trace")


def reject(name, fn, *args):
    try:
        fn(*args, name)
    except Failure as error:
        print(f"REJECT  {name}  [{error}]")
    else:
        raise Failure(f"undetected mutation {name}")


def test_inverse():
    # Exact arbitrary monomials: 4(d_u-d_w)d_w F = u^i w^j.
    count = 0
    for i in range(11):
        for j in range(11-i):
            n = i+j+1
            F = Poly()
            for l in range(j+1):
                a, b = i+l+1, j-l+1
                q = Q(factorial(i)*factorial(j), 4*factorial(a)*factorial(b))
                F += Poly({(a, b, 0): q})
                ratio = 2*q*comb(n-1, i)*2**i/(comb(n, a)*2**a)
                require(ratio == Q(1, 2*n*b*2**(l+1)), "inverse weight")
            check_zero(4*(F.d(0)-F.d(1)).d(1)-t**i*r**j, "null inverse")
            require(all(a*b for a, b, _ in F), "both boundary values")
            count += 1
    print("PASS    null inverse and binomial weights for", count, "monomials")


def test_hj(mutation=""):
    # t is leaf parameter, r is the first longitudinal position.
    gamma = Q(13, 12)
    vel = Q(5, 13)
    g = Q(2, 7)
    Avec = Q(-4, 9)
    P = gamma*vel+g*Avec
    require(gamma**2 == 1+(P-g*Avec)**2 and (P-g*Avec)/gamma == vel,
            "minimal coupling")
    y = 2*t**3-3*t**5
    momentum = y.d(0)+t**3+2*t**7
    rate = 1+momentum.d(0)
    if mutation == "opposite clock":
        rate = 2-rate
    label = r-y
    if mutation == "freeze label":
        label = r
    # Base (label independent) energies cancel in the scalar phase ODE.
    residual = momentum.d(0)*r+(1-rate)*y+(1-rate)*label
    check_zero(residual, "synchronized HJ")
    L = r-y
    check_zero(L.d(0)+y.d(0)*L.d(1), "material label")
    check_zero(((1-rate)*(r-y)).d(1)+momentum.d(0), "cross clock")


def main():
    global LIMIT
    test_inverse()
    for y, n in ((Q(1, 7)*t**2+Q(1, 5)*t**3, 7),
                 (Q(-2, 9)*t**4, 10), (t**8, 11)):
        k, lam = solve_unmapped(y, n)
        audit(k, lam, y, n)
        print(f"PASS    moving flux through degree {n}, {len(k)} nonzero coefficients,"
              " charge and cone C1 matching")
        if n == 7:
            sample = (k, lam, y, n)
    print("PASS    Gauss, both Ampere components and leading Lorenz traces")
    LIMIT = 13
    test_hj()
    print("PASS    mass shell, label transport and clock compensation")
    LIMIT = 8
    for name in ("drop convective term", "reverse magnetic sign", "omit BI scale",
                 "reverse radial shift", "drop angular shift", "shift cone"):
        reject(name, audit, *sample)
    for name in ("opposite clock", "freeze label"):
        reject(name, test_hj)
    print("PASS    8/8 negative controls rejected. Finite checks only.")


if __name__ == "__main__":
    main()
