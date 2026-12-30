"""Offline exact algebra checks for PC-9560. Run with python3 -I -B.

A polynomial is a sparse map from sorted tuples of variable names to Q.
A jet holds the value, gradient and Cartesian Hessian at a point.
No filesystem input, symbolic packages, random sampling or numerical tolerances.
"""
from fractions import Fraction as F
from itertools import product


class Poly:
    __slots__ = ("terms",)

    def __init__(self, value=0):
        if isinstance(value, dict):
            self.terms = {k: v for k, v in value.items() if v}
        elif isinstance(value, str):
            self.terms = {(value,): F(1)}
        elif isinstance(value, (int, F)):
            self.terms = {(): F(value)} if value else {}
        else:
            raise TypeError(value)

    def __neg__(self):
        return Poly({k: -v for k, v in self.terms.items()})

    def __add__(self, other):
        out = self.terms.copy()
        for k, v in poly(other).terms.items():
            out[k] = out.get(k, 0) + v
        return Poly(out)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        out = {}
        for a, av in self.terms.items():
            for b, bv in poly(other).terms.items():
                k = tuple(sorted(a+b))
                out[k] = out.get(k, 0) + av*bv
        return Poly(out)

    __rmul__ = __mul__

    def __pow__(self, n):
        if not isinstance(n, int) or n < 0:
            raise ValueError("nonnegative polynomial exponent required")
        out = Poly(1)
        for _ in range(n):
            out = out*self
        return out


def poly(x):
    return x if isinstance(x, Poly) else Poly(x)


class Mismatch(Exception):
    pass


checks = 0


def equal(x, y, label):
    global checks
    diff = poly(x)-poly(y)
    if diff.terms:
        m, coefficient = sorted(diff.terms.items())[0]
        raise Mismatch(f"{label} (residual {coefficient} at {'*'.join(m) or '1'})")
    checks += 1


I = range(3)
IJ = tuple(product(I, repeat=2))
IJK = tuple(product(I, repeat=3))
half = F(1, 2)


def delta(i, j):
    return int(i == j)


def vec(fn):
    return [fn(i) for i in I]


def mat(fn):
    return [vec(lambda j: fn(i, j)) for i in I]


def sym(name, *indices):
    return Poly(name + "".join(map(str, sorted(indices))))


class Jet:
    def __init__(self, v, d, h):
        self.v = poly(v)
        self.d = vec(lambda i: poly(d[i]))
        self.h = mat(lambda i, j: poly(h[i][j]))

    def __add__(self, b):
        return Jet(self.v+b.v, vec(lambda i: self.d[i]+b.d[i]),
                   mat(lambda i, j: self.h[i][j]+b.h[i][j]))

    def __mul__(self, b):
        return Jet(self.v*b.v, vec(lambda i: self.d[i]*b.v+self.v*b.d[i]),
                   mat(lambda i, j: self.h[i][j]*b.v+self.v*b.h[i][j]
                       + self.d[i]*b.d[j]+self.d[j]*b.d[i]))


def generic(name):
    return Jet(Poly(name), vec(lambda i: sym(name, i)),
               mat(lambda i, j: sym(name, i, j)))


def linear_scalar(h, trace=1):
    return sum(h[i][j].h[i][j]-trace*h[j][j].h[i][i] for i, j in IJ)


def graph(mutation):
    # Independently differentiated arbitrary gradient, including third jets.
    p = vec(lambda a: Jet(sym("p", a), vec(lambda i: sym("B", a, i)),
                          mat(lambda i, j: sym("C", a, i, j))))
    tr = sum(p[i].d[i] for i in I)
    for i in I:
        equal(sum(p[i].h[j][j]-p[j].h[j][i] for j in I), 0, "Hessian momentum")
    h = mat(lambda i, j: p[i]*p[j])
    equal(linear_scalar(h, 2 if mutation == "scalar trace" else 1),
          tr**2-sum(p[i].d[j]**2 for i, j in IJ), "graph scalar")
    # Mixed quadratic term of the Hamiltonian from polarization.
    k = mat(lambda i, j: sym("U", i, j))
    quad = lambda b: sum(b[i][i] for i in I)**2 - sum(b[i][j]**2 for i, j in IJ)
    b = mat(lambda i, j: p[i].d[j])
    equal(quad(mat(lambda i, j: b[i][j]+k[i][j]))-quad(b)-quad(k),
          (1 if mutation == "mixed factor" else 2)
          * (tr*sum(k[i][i] for i in I)-sum(b[i][j]*k[i][j] for i, j in IJ)),
          "third-order scalar polarization")


def radial(mutation):
    # Rotate evaluation point to n=e_2. q=1/t. No angular symmetry on data.
    q = Poly("q")
    n = [0, 0, 1]
    tang = lambda i, j: delta(i, j)-n[i]*n[j]
    N = vec(lambda a: Jet(n[a], vec(lambda i: q*tang(a, i)),
                          mat(lambda i, j: q**2*(3*n[a]*n[i]*n[j]
                              -delta(a, i)*n[j]-delta(a, j)*n[i]-delta(i, j)*n[a]))))
    u = generic("u")
    h = mat(lambda i, j: u*N[i]*N[j])
    for i in I:
        flux = sum(h[i][j].d[j]-h[j][j].d[i] for j in I)
        equal(flux, 2*q*n[i]*u.v - (1-n[i])*u.d[i], "radial flux")
    angular = u.h[0][0]+u.h[1][1]-2*q*u.d[2]  # spherical Laplacian / t^2
    equal(linear_scalar(h), 2*q*u.d[2]+2*q**2*u.v
          + (1 if mutation == "angular sign" else -1)*angular, "radial scalar")
    # W is the projection of an unrestricted ambient vector field.
    v = vec(lambda i: generic("v"+str(i)+"_"))
    dot = N[0]*v[0]+N[1]*v[1]+N[2]*v[2]
    minus = Jet(-1, [0]*3, [[0]*3]*3)
    W = vec(lambda i: v[i]+minus*N[i]*dot)
    A = generic("A")
    tensor = mat(lambda i, j: A*N[i]*N[j]+W[i]*N[j]+N[i]*W[j])
    for i in I:
        actual = sum(tensor[i][j].d[j] for j in I)
        if i == 2:
            expect = A.d[2]+2*q*A.v+W[0].d[0]+W[1].d[1]
        else:
            expect = W[i].d[2]+(2 if mutation == "tangent weight" else 3)*q*W[i].v
        equal(actual, expect, "radial divergence")
    # Repair u=q-q^2. d/dt = -q^2 d/dq. The limiting flux is 2*4*pi.
    equal(2*q*(-q**2+2*q**3)+2*q**2*(q-q**2),
          (1 if mutation == "repair source" else 2)*q**4, "positive DEC repair")
    equal(F(2*4, 16), half, "repair ADM coefficient")
    ell = Poly("ell")
    power = 1+half*ell*(ell+1)
    equal(-2*power+2+ell*(ell+1), 0, "scalar radial indicial root")
    # Radial conformal u with arbitrary first and second derivatives.
    du, ddu = Poly("du"), Poly("ddu")
    f = Jet(Poly("f"), vec(lambda i: du*n[i]),
            mat(lambda i, j: ddu*n[i]*n[j]+q*du*tang(i, j)))
    zero = Jet(0, [0]*3, [[0]*3]*3)
    equal(linear_scalar(mat(lambda i, j: f if i == j else zero)),
          -2*(ddu+2*q*du), "inner conformal source")


def interpolation(mutation):
    # Symbolic trace inverse, then a generic skew primitive for the moment solver.
    P = mat(lambda i, j: sym("P", i, j))
    trace = sum(P[i][i] for i in I)
    w = F(1, 3) if mutation == "trace inverse" else half
    k = mat(lambda i, j: P[i][j]-delta(i, j)*w*trace)
    for i, j in IJ:
        equal(k[i][j]-delta(i, j)*sum(k[a][a] for a in I),
              P[i][j], "trace reversal")
    def B(i, j, k):
        return ((i < j)-(i > j))*sym(f"B{k}_", i, j)
    def C(i, j, k):
        sign = 1 if mutation == "cyclic sign" else -1
        return half*(B(i, j, k)+sign*B(j, k, i)+B(k, i, j))
    for i, j, k in IJK:
        equal(C(i, j, k)+C(i, k, j), 0, "antisymmetric divergence correction")
        equal(C(i, j, k)-C(j, i, k), B(i, j, k), "symmetrization")
    # Units of pi, derivative of boost energy at fixed momentum is -1.
    outer = -2*4*(2 if mutation == "outer derivative" else 1)
    equal(outer-(-16), 16*half, "third-order flux budget")


def boost(mutation):
    # Work with polynomial w^2=1-v^2. Strip common D_0^(-3) from derivatives.
    v, e, x, y, z = map(Poly, ["v", "e", "x", "y", "z"])
    w2 = 1-v**2
    a, b, c = 2*e*(1+v**2), 2*e*w2, 4*e*v
    pos = [x, y, z]
    d = [-x, -w2*y, -w2*z]
    dz = v*d[0]
    spatial = [a, b, b]
    shift = [c, 0, 0]
    flux = vec(lambda i: (spatial[i]-sum(spatial))*d[i])
    K = mat(lambda i, j: half*(delta(i, j)*spatial[i]*dz
                                -shift[j]*d[i]-shift[i]*d[j]))
    tr = sum(K[i][i] for i in I)
    p = vec(lambda i: sum((K[i][j]-delta(i, j)*tr)*pos[j] for j in I))
    norm2 = x*x+y*y+z*z
    equal(sum(flux[i]*pos[i] for i in I), 4*e*w2*norm2, "boost energy flux")
    sign = -1 if mutation == "boost momentum" else 1
    equal(p[0], sign*2*e*v*w2*norm2, "boost longitudinal flux")
    for i, name in [(1, "y"), (2, "z")]:
        equal(Poly({m: a for m, a in p[i].terms.items() if m.count(name)%2 == 0}),
              0, "transverse oddness")
    # Differentiate u/(w^2 D) after clearing w^2 D^3, then use D(+/-1)=1.
    equal((w2+v**2*x*x)-x*(v**2*x), w2, "boost primitive")
    equal(w2+v*v, 1, "boost endpoint")
    equal(2*4*e*2, 16*e, "energy ADM normalization")
    equal(2*2*e*v*2, 8*e*v, "momentum ADM normalization")
    # R psi^2 >= 2m after clearing 4R.
    R, m = Poly("R"), Poly("m")
    equal((2*R+m)**2-8*m*R, (2*R-m)**2, "throat projection")


def collar(mutation):
    # At s=0 choose tangential geodesic coordinates, indices 0,1 tangent, 2 normal.
    # Contract the full metric and derivative jets from the coordinate definitions.
    T = range(2)
    def g(i, j, *idx):
        if 2 in (i, j):
            return Poly()
        if len(idx) == 1 and idx[0] != 2:
            return Poly()
        return sym("g"+str(min(i, j))+str(max(i, j))+"_", *idx)
    def lower(a, i, j, *der):
        return half*(g(a, j, i, *der)+g(a, i, j, *der)-g(i, j, a, *der))
    def deriv(a, i, j, l, dims):
        return lower(a, i, j, l)-sum(g(a, k, l)*lower(k, i, j) for k in dims)
    def scalar(dims):
        return sum(deriv(k, i, i, k, dims)-deriv(k, i, k, i, dims)
                   + sum(lower(k, k, a)*lower(a, i, i)-lower(k, i, a)*lower(a, i, k)
                         for a in dims) for i, k in product(dims, repeat=2))
    II = lambda a, b: half*g(a, b, 2)
    H = sum(II(a, a) for a in T)
    norm2 = sum(II(a, b)**2 for a, b in product(T, repeat=2))
    Hp = half*sum(g(a, a, 2, 2) for a in T)-2*norm2
    equal(scalar(I), scalar(T)-(1 if mutation == "jump weight" else 2)*Hp-H*H-norm2,
          "Gaussian scalar curvature")
    K = lambda i, j: sym("K", i, j)
    dK = lambda i, j, l: sym(f"dK{l}_", i, j)
    def cov(i, j, l):
        return dK(i, j, l)-sum(lower(a, l, i)*K(a, j)+lower(a, l, j)*K(i, a)
                               for a in I)
    J = vec(lambda i: sum(cov(i, j, j)-cov(j, j, i) for j in I))
    dot = sum(II(a, b)*K(a, b) for a, b in product(T, repeat=2))
    pp = sum(dK(a, a, 2) for a in T)-2*dot
    equal(J[2], sum(dK(2, a, a) for a in T)+H*K(2, 2)-dot-pp,
          "normal momentum at corner")
    for a in T:
        equal(J[a], dK(2, a, 2)+H*K(2, a)+sum(dK(a, b, b) for b in T)
              -sum(dK(i, i, a) for i in I), "tangential momentum at corner")


def sphere_average(p):
    """Unit-sphere average for polynomials in x0,x1,x2 of degree <= 3."""
    out = {}
    for monomial, coeff in p.terms.items():
        angular = [v for v in monomial if v in ("x0", "x1", "x2")]
        if len(angular) > 3:
            raise ValueError("angular degree outside moment table")
        if len(angular) % 2:
            continue
        if angular:
            if angular[0] != angular[1]:
                continue
            coeff /= 3
        key = tuple(v for v in monomial if v not in angular)
        out[key] = out.get(key, 0) + coeff
    return Poly(out)


def derivative(p, j):
    name = f"x{j}"
    terms = {}
    for m, c in p.terms.items():
        number = m.count(name)
        if number:
            index = m.index(name)
            terms[m[:index]+m[index+1:]] = number*c
    return Poly(terms)


def fluxes(mutation):
    # Generic second metric derivatives, K(p), and first derivatives of K.
    # No normal-coordinate symmetries needed beyond commutation and symmetry.
    x = vec(lambda i: Poly(f"x{i}"))
    field = lambda i, j: str(min(i, j))+str(max(i, j))+"_"
    h = lambda i, j, a, b: sym("g"+field(i, j), a, b)
    k = lambda i, j, a: sym("L"+field(i, j), a)
    B = mat(lambda i, j: sym("B", i, j))
    df = vec(lambda i: sum(B[i][j]*x[j] for j in I))
    seed = mat(lambda i, j: half*sum(h(i, j, a, b)*x[a]*x[b] for a, b in IJ)
               + (-1 if mutation == "graph sign" else 1)*df[i]*df[j])
    vector = vec(lambda i: sum(derivative(seed[i][j], j)-derivative(seed[j][j], i)
                               for j in I))
    # 4*pi times sphere average divided by 16*pi vs V*mu(0).
    energy = F(1, 4)*sphere_average(sum(vector[i]*x[i] for i in I))
    R = sum(h(i, j, i, j)-h(i, i, j, j) for i, j in IJ)
    constraint = R+sum(B[i][i]*B[j][j]-B[i][j]**2 for i, j in IJ)
    equal(energy, F(1, 12)*constraint, "order-two energy flux")
    linear_k = mat(lambda i, j: sum(k(i, j, a)*x[a] for a in I))
    tr = sum(linear_k[j][j] for j in I)
    for i in I:
        flux = sum((linear_k[i][j]-delta(i, j)*tr)*x[j] for j in I)
        rhs = sum(k(i, j, j)-k(j, j, i) for j in I)
        factor = F(1, 4) if mutation == "momentum normalization" else half
        equal(factor*sphere_average(flux), F(1, 6)*rhs, "order-two momentum flux")
        for j in I:
            equal(sphere_average(x[j]*flux), 0, "zero rotational moment")
        equal(sphere_average(x[i]*sum(vector[j]*x[j] for j in I)), 0,
              "zero scalar first moment")


def scales(mutation):
    M, r, D = Poly("M"), Poly("r"), Poly("D")
    q2 = sum(Poly(a)**2 for a in ("Q1", "Q2", "Q3"))
    ph = r**3*M+half*D*r**5
    equal(ph**2-r**6*q2, r**6*(M**2-q2)+M*D*r**8+F(1, 4)*D**2*r**10,
          "mass scale identity")
    equal(ph**2-r**6*M**2, M*D*r**8+F(1, 4)*D**2*r**10, "null scale")
    equal((r**2)**2*((M-D*r)**2-q2)*r**2,
          r**6*(M**2-q2-2*D*M*r+D**2*r**2), "throat physical area")
    # O(t^-k) products in the exterior error (r^j, t^-k).
    orders = {"h": (2, 1), "dh": (2, 2), "ddh": (2, 3), "K": (2, 2), "dK": (2, 3)}
    for left, right in [("h", "ddh"), ("dh", "dh"), ("K", "K"),
                        ("h", "dK"), ("dh", "K")]:
        for i in range(2):
            equal(orders[left][i]+orders[right][i], 4, "tail product exponents")
    # Cap area s^2/r^2 = O(r^2 s) at normalized area s=O(r^4).
    equal(2*(4-1), 4+2, "coarea loss exponent")
    equal(4+(1 if mutation == "area scaling" else 2), 6, "physical area exponent")


SUITES = [
    ("Hessian and Hamiltonian", graph),
    ("General Taylor data and sphere fluxes", fluxes),
    ("Spherical constraints and scalar repair", radial),
    ("Compact interpolation and flux balance", interpolation),
    ("Boosted Schwarzschild and throat", boost),
    ("Gaussian corner formulas", collar),
    ("Mass, area and decay powers", scales),
]
NEGATIVE = [
    (graph, "scalar trace"), (graph, "mixed factor"),
    (fluxes, "graph sign"), (fluxes, "momentum normalization"),
    (radial, "angular sign"), (radial, "tangent weight"), (radial, "repair source"),
    (interpolation, "trace inverse"), (interpolation, "cyclic sign"),
    (interpolation, "outer derivative"), (boost, "boost momentum"),
    (collar, "jump weight"), (scales, "area scaling"),
]


def main():
    print("PC-9560 | exact polynomial and rational checks")
    for name, suite in SUITES:
        before = checks
        suite(None)
        print(f"PASS {name} ({checks-before})")
    positive = checks
    for suite, mutation in NEGATIVE:
        try:
            suite(mutation)
        except Mismatch as error:
            print(f"REJECT {mutation} | {error}")
        else:
            raise RuntimeError(f"mutation survived: {mutation}")
    print(f"PASS {positive} identities | {len(NEGATIVE)} of {len(NEGATIVE)} mutations rejected")
    print("Finite algebra only. Geometric arguments and external theorems require review.")


if __name__ == "__main__":
    main()
