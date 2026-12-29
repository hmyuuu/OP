"""Exact algebra checks for PC-12659. Standard library, no file or network input.

The analytic estimates in proof.md are mathematical arguments. These checks
cover finite identities and power counting used in those arguments.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial


class Poly:
    """Sparse Q-polynomials. A monomial is a sorted tuple of symbol names."""

    def __init__(self, value=0):
        if isinstance(value, dict):
            self.c = {key: x for key, x in value.items() if x}
        elif isinstance(value, str):
            self.c = {(value,): Q(1)}
        elif isinstance(value, Poly):
            self.c = value.c
        elif isinstance(value, (int, Q)):
            self.c = {(): Q(value)} if value else {}
        else:
            raise TypeError(type(value))

    def __add__(self, other):
        d = self.c.copy()
        for key, x in Poly(other).c.items():
            d[key] = d.get(key, 0) + x
        return Poly(d)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -x for k, x in self.c.items()})

    def __sub__(self, other):
        return self + (-Poly(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        rhs = Poly(other).c
        d = {}
        for k, x in self.c.items():
            for j, y in rhs.items():
                key = tuple(sorted(k + j))
                d[key] = d.get(key, 0) + x*y
        return Poly(d)

    __rmul__ = __mul__

    def __pow__(self, n):
        if type(n) is not int or n < 0:
            raise ValueError("power must be a nonnegative integer")
        out = Poly(1)
        for _ in range(n):
            out *= self
        return out

    def diff(self, var):
        d = {}
        for key, x in self.c.items():
            if var in key:
                i = key.index(var)
                d[key[:i] + key[i+1:]] = x * key.count(var)
        return Poly(d)


class Rejected(Exception):
    """Raised only by a failed identity check."""


def equal(label, lhs, rhs):
    residual = Poly(lhs) - rhs
    if residual.c:
        raise Rejected(label, next(iter(residual.c.items())))


I = range(3)


def vec(name):
    return [Poly(name + str(i)) for i in I]


def dot(a, b):
    return sum(a[i]*b[i] for i in I)


def cross(a, b):
    return [a[(i+1) % 3]*b[(i+2) % 3] - a[(i+2) % 3]*b[(i+1) % 3]
            for i in I]


def det(a):
    return dot(a[0], cross(a[1], a[2]))


def matrix_vec(a, b):
    return [dot(row, b) for row in a]


def cone(mutant=""):
    """(2)-(5), clearing d and d^2. Keep the wave gradient arbitrary."""
    w, v, g = vec("w"), vec("v"), vec("g")
    ft = Poly("ft")
    d = 1 + (-1 if mutant == "denominator" else 1)*dot(w, v)
    T = [g[i] - w[i]*ft for i in I]
    S = ft + dot(v, g)
    equal("time transfer", S - dot(v, T), d*ft)
    for i in I:
        equal("space transfer", d*T[i] + w[i]*(S-dot(v, T)), d*g[i])

    # Rows of d*a, d*h from the electric decomposition and v cross it.
    h = [-w[i]-v[i] for i in I]
    a = [[-int(i == j)*d - h[i]*v[j] for j in I] for i in I]
    ab = list(zip(*(cross(v, [a[i][j] for i in I]) for j in I)))
    hb = cross(v, h)
    ew = [-g[i] - v[i]*ft for i in I]
    bw = cross(g, v)
    electric = [-(1-dot(v, v))*(w[i]+v[i]) for i in I]
    magnetic = cross(v, electric)
    if mutant == "magnetic":
        magnetic = [-x for x in magnetic]
    for rows, hs, source, predicted in [(a, h, ew, electric),
                                        (ab, hb, bw, magnetic)]:
        for i in I:
            row = rows[i]
            equal("wave source", dot(row, T) + hs[i]*S, d*source[i])
            # -w.a-div_S(Pa) = w.a - P:grad a, P = I - ww^T.
            tangential = sum(
                (int(k == j) - w[k]*w[j]) *
                (d*row[j].diff("w"+str(k)) - row[j]*d.diff("w"+str(k)))
                for k in I for j in I)
            radial = 2 if mutant == "boundary" else 1
            equal("sphere transfer", radial*d*dot(w, row)-tangential,
                  predicted[i])

    # On the leading measure z = lambda*v - (1-lambda)*omega.
    lam = Poly("lambda")
    z = [lam*v[i]-(1-lam)*w[i] for i in I]
    for i in I:
        equal("magnetic ray identity", cross(z, electric)[i], magnetic[i])


def geometry(mutant=""):
    z, e = vec("z"), vec("E")
    s = 1-dot(z, z)
    P = [[int(i == j)-z[i]*z[j] for j in I] for i in I]
    # Excluding the scalar m/sqrt(s), the inverse momentum Jacobian is
    # R/s. det(R/s)=1/s and det(P)=s.
    R = [[s*int(i == j)+z[i]*z[j] for j in I] for i in I]
    equal("velocity determinant", det(P), s)
    equal("momentum determinant", det(R), s**2)
    for i, j in product(I, repeat=2):
        equal("inverse differential", dot(P[i], R[j]), int(i == j)*s)
    lorentz = cross(z, cross(z, e))
    sign = -1 if mutant == "lorentz" else 1
    a = [e[i]+sign*lorentz[i] for i in I]
    for i in I:
        equal("radial acceleration", matrix_vec(P, a)[i], s*e[i])
    equal("positive form", dot(e, a), s*dot(e, e)+dot(z, e)**2)
    # Check Faraday's vector identity on an arbitrary first jet.
    b = [Poly("b"+str(i)) + dot(vec("db"+str(i)), z) for i in I]
    zb = cross(z, b)
    divb = sum(b[i].diff("z"+str(i)) for i in I)
    for i in I:
        j, k = (i+1) % 3, (i+2) % 3
        curl_i = zb[k].diff("z"+str(j))-zb[j].diff("z"+str(k))
        radial = sum(z[j]*b[i].diff("z"+str(j)) for j in I)
        equal("curl product", curl_i, z[i]*divb - 2*b[i] - radial)


def powers(mutant=""):
    # Exponents are additive polynomials in arbitrary derivative orders.
    n, j, D = Poly("n"), Poly("j"), Poly("D")
    moment = lambda i: -3-i
    field = lambda i: -2-i
    target = field(n)
    equal("lower Leibniz term", 2+field(j)+moment(n-j), target-1)
    equal("highest field feedback", 2+field(n)+moment(0), target-1)
    equal("tangential shell", moment(n-1), target)
    equal("transport term", 1+field(j)+moment(n-1-j), target-1)
    equal("cutoff power", -(D+n+4)+D, target-2)
    equal("differentiated trajectory", j+field(j), -2)
    # (15) includes t^2 outside, dr=t d lambda, r=t(1-lambda).
    equal("direct field scale", 2+1+moment(0), 0)
    extra = 0 if mutant == "retardation" else 1
    equal("coupled field scale", 2+1+extra+moment(0)+field(0), -1)
    equal("coupled lambda power", moment(0)+field(0), -5)


def integral_bounds(mutant=""):
    # Section 4.4. For u=1+s, an antiderivative of log(1+u)/u^2 is
    # -log(1+u)/u+log(u)-log(1+u). Differentiate and clear u^2(1+u).
    u, L = Poly("u"), Poly("L")
    equal("Gronwall primitive", (1+u)*L-u+u*(1+u)-u**2, L*(1+u))
    # The half-line integral is 2 log 2 = 4 atanh(1/3).
    # Bound the positive series tail by a geometric series of ratio 1/9.
    n = 20
    lower = 4*sum(Q(1, (2*k+1)*3**(2*k+1)) for k in range(n))
    upper = lower + Q(4, (2*n+1)*3**(2*n+1))*Q(9, 8)
    bound = Q(13 if mutant == "integral" else 14, 10)
    if not Q(1386, 1000) < lower < upper < bound:
        raise Rejected("Gronwall enclosure")
    # If L/t <= delta/2 and b_2 < 1, lambda < delta/4 contradicts
    # delta <= L/t + (1+b_2)*lambda. Test the exact limiting endpoint.
    delta, v = Poly("delta"), Poly("speed")
    equal("cone endpoint slack", delta-delta*Q(1, 2)-(1+v)*delta*Q(1, 4),
          delta*(1-v)*Q(1, 4))


def integrate_tail(P, a):
    """(a - d/dl)^(-1) P in the polynomial ring."""
    if a <= 0:
        raise ValueError("nonintegrable power")
    out = Poly()
    while P.c:
        P = P*Q(1, a)
        out += P
        P = P.diff("l")
    return out


def time_recursion(mutant=""):
    # Arbitrary coefficients ensure every monomial log^j is tested.
    l = Poly("l")
    for k in range(13):
        D = sum(Poly("d"+str(j))*l**j for j in range(k+1))
        V = -integrate_tail(D, k+1)
        equal("velocity equation", V.diff("l")-(k+1)*V, D)
        if k:
            Z = -integrate_tail(V, k)
            if mutant == "tail":
                Z = -Z
        else:
            Z = Poly("Y")+(-1 if mutant != "resonance" else 1)*D*l
        # X=t Z_full, so the order k+1 coefficient differentiates as below.
        equal("position equation", Z.diff("l")-k*Z, V)
        if max(m.count("l") for m in Z.c) > (k if k else 1):
            raise Rejected("degree bound")
        shift = Poly("log_lambda")
        shifted = sum(Poly("d"+str(j))*(l+shift)**j for j in range(k+1))
        equal("highest log survives time rescaling",
              Poly({m: x for m, x in shifted.c.items() if m.count("l") == k}),
              Poly("d"+str(k))*l**k)


def coeff(P, name, degree):
    return Poly({tuple(j for j in m if j != name): x for m, x in P.c.items()
                 if m.count(name) == degree})


def first_correction(mutant=""):
    """Compare (20) with the inverse map and determinant on a local chart."""
    z, l, h = vec("z"), Poly("l"), Poly("h")
    Y = [1-z[1], z[2]+z[0], z[1]-z[2]]
    A = [2*z[0]+z[1]-1, z[1]-z[2], 2+z[0]-3*z[2]]
    delta = [Y[i]-l*A[i] for i in I]
    jac = [[int(i == j) + h*delta[i].diff("z"+str(j)) for j in I] for i in I]
    # Inverse to first order, evaluated with the full polynomial weight.
    u = [z[i]-h*delta[i] for i in I]

    def density(x):
        return 1+(x[0]+x[1])**2+x[2]**2+x[0]*x[2]

    def div_mass(vector):
        return sum((density(z)*vector[i]).diff("z"+str(i)) for i in I)

    det1 = coeff(det(jac), "h", 1)
    mass1 = coeff(density(u), "h", 1) - density(z)*det1
    r11, r10 = div_mass(A), -div_mass(Y)
    if mutant == "density":
        r11 = -r11
    equal("first density", mass1, l*r11+r10)
    for i in I:
        # V_i(U)=U_i-h A_i(U) to first order.
        current1 = z[i]*mass1 + density(z)*coeff(u[i]-h*A[i], "h", 1)
        j11 = z[i]*r11 + density(z)*A[i]
        drift = 0 if mutant == "current" else A[i]
        j10 = z[i]*r10 - density(z)*(Y[i]+drift)
        equal("first current", current1, l*j11+j10)


def top_logs(mutant=""):
    """Independent 3D inverse Jacobian check of (21) through degree seven.

    Local product density u_1^2 u_2 u_3^3 and drift A_i=a_i+b_i*u_i.
    The exact map z_i=u_i-H*A_i has inverse (z_i+H*a_i)/(1-H*b_i).
    """
    nmax = 7
    z = vec("z")
    degrees = [2, 1, 3]
    a = [Q(2, 3), Q(-1, 4), Q(5, 7)]
    b = [Q(-1, 2), Q(3, 5), Q(2, 9)]
    direct = [Poly(1)]+[Poly() for _ in range(nmax)]
    derivs = []
    for i, r in enumerate(degrees):
        # Expand (z+H*a)^r / (1-H*b)^(r+1) by the binomial theorem.
        axis = []
        differentiated = []
        for k in range(nmax+1):
            axis.append(sum(comb(r, j)*z[i]**(r-j)*a[i]**j *
                            comb(r+k-j, k-j)*b[i]**(k-j)
                            for j in range(min(k, r)+1)))
            term = z[i]**r*(a[i]+b[i]*z[i])**k
            for _ in range(k):
                term = term.diff("z"+str(i))
            differentiated.append(term)
        derivs.append(differentiated)
        direct = [sum(axis[j]*direct[k-j] for j in range(k+1))
                  for k in range(nmax+1)]
    rhs = [Poly() for _ in range(nmax+1)]
    for i, j, k in product(range(nmax+1), repeat=3):
        if i+j+k <= nmax:
            denom = factorial(i)*factorial(j)*factorial(k)
            if mutant == "factorial":
                denom = factorial(i+j+k)
            rhs[i+j+k] += derivs[0][i]*derivs[1][j]*derivs[2][k]*Q(1, denom)
    for k in range(nmax+1):
        equal("top density logarithm", direct[k], rhs[k])


def main():
    print("PC-12659 | exact rational polynomial verification")
    groups = [
        (cone, "cone transfer, six wave rows, angular kernels and ray geometry"),
        (geometry, "Jacobians, Lorentz acceleration, positive form and curl"),
        (powers, "derivative estimates and retarded scaling exponents"),
        (integral_bounds, "Gronwall integral in (1.386, 1.4) and cone time cutoff"),
        (time_recursion, "velocity and position recursions for orders 0 through 12"),
        (first_correction, "first charge and current coefficients on a mixed affine chart"),
        (top_logs, "top logarithms against a 3D inverse Jacobian through order 7"),
    ]
    for check, title in groups:
        check()
        print("PASS |", title)
    negatives = [
        (cone, "denominator", "time transfer"),
        (cone, "boundary", "sphere transfer"),
        (cone, "magnetic", "sphere transfer"),
        (geometry, "lorentz", "radial acceleration"),
        (powers, "retardation", "coupled field scale"),
        (integral_bounds, "integral", "Gronwall enclosure"),
        (time_recursion, "resonance", "position equation"),
        (time_recursion, "tail", "position equation"),
        (first_correction, "density", "first density"),
        (first_correction, "current", "first current"),
        (top_logs, "factorial", "top density logarithm"),
    ]
    for check, mutation, expected in negatives:
        try:
            check(mutation)
        except Rejected as error:
            if error.args[0] != expected:
                raise
            print("REJECTED |", mutation, "|", expected)
        else:
            raise RuntimeError("undetected mutation: " + mutation)
    print(f"PASS | {len(groups)} check groups | {len(negatives)} negative controls rejected")
    print("Scope | finite algebra checks only. See proof.md for the analytic estimates.")


if __name__ == "__main__":
    main()
