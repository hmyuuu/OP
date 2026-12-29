"""Exact finite checks accompanying PC-1619. No inputs, packages or network.

The polynomials here are formal, including the spatial first jets in the
balance tests. A monomial is a sorted tuple of indeterminate names.
All identities are checked coefficient by coefficient over Q.
"""
from fractions import Fraction as Q


class Rejected(Exception):
    pass


class Poly:
    def __init__(self, value=0):
        if isinstance(value, dict):
            self.a = {m: c for m, c in value.items() if c}
        elif isinstance(value, str):
            self.a = {(value,): Q(1)}
        elif isinstance(value, Poly):
            self.a = value.a
        else:
            self.a = {(): Q(value)} if value else {}

    def __add__(self, other):
        d = self.a.copy()
        for m, c in Poly(other).a.items():
            d[m] = d.get(m, 0) + c
        return Poly(d)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -c for m, c in self.a.items()})

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return b + (-self)

    def __mul__(self, other):
        d = {}
        b = Poly(other)
        for m, c in self.a.items():
            for n, e in b.a.items():
                key = tuple(sorted(m + n))
                d[key] = d.get(key, 0) + c * e
        return Poly(d)

    __rmul__ = __mul__

    def __pow__(self, n):
        if type(n) is not int or n < 0:
            raise ValueError("power")
        p = Poly(1)
        for _ in range(n):
            p = p * self
        return p

    def diff(self, name):
        out = {}
        for m, c in self.a.items():
            if name in m:
                i = m.index(name)
                out[m[:i] + m[i + 1:]] = c * m.count(name)
        return Poly(out)

    def on_sphere(self):
        # Exact division modulo n2^2 = 1 - n0^2 - n1^2.
        result = Poly()
        rhs = 1 - Poly("n0")**2 - Poly("n1")**2
        for m, c in self.a.items():
            k = m.count("n2")
            rest = tuple(s for s in m if s != "n2")
            result += Poly({rest: c}) * Poly("n2")**(k % 2) * rhs**(k // 2)
        return result


def zero(p, sphere=False):
    if isinstance(p, (tuple, list)):
        for x in p:
            zero(x, sphere)
        return
    p = Poly(p)
    if sphere:
        p = p.on_sphere()
    if p.a:
        raise Rejected("nonzero formal residual")


def nonnegative(p):
    # Used only for polynomials in explicitly nonnegative parameters.
    if any(c < 0 for c in Poly(p).a.values()):
        raise Rejected("coefficient certificate failed")


I = range(3)
half = Q(1, 2)


def vec(s):
    return tuple(Poly(s + str(i)) for i in I)


def plus(*vectors):
    return tuple(sum(items) for items in zip(*vectors))


def mul(a, v):
    return tuple(a * x for x in v)


def sub(v, w):
    return plus(v, mul(-1, w))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def cross(x, y):
    return tuple(x[i-2] * y[i-1] - x[i-1] * y[i-2] for i in I)


def matvec(M, x):
    return tuple(dot(row, x) for row in M)


def mm(A, B):
    cols = tuple(zip(*B))
    return tuple(tuple(dot(row, col) for col in cols) for row in A)


def mdiff(A, B):
    return tuple(sub(x, y) for x, y in zip(A, B))


def derivative(f, j):
    # Every field component at the event has independent spatial jets.
    names = {x for m in f.a for x in m}
    return sum((f.diff(x) * Poly(x + "_d" + str(j)) for x in names), Poly())


def curl(v):
    return tuple(derivative(v[i-1], (i-2) % 3)
                 - derivative(v[i-2], (i-1) % 3) for i in I)


def div(v):
    return sum(derivative(v[i], i) for i in I)


def grad(f):
    return tuple(derivative(f, i) for i in I)


def check_balance(bad):
    # Suppress 4 pi, with smooth effective sources. Verify Maxwell first.
    E, B, j = vec("E"), vec("B"), vec("j")
    Et, Bt = sub(curl(B), j), mul(-1, curl(E))
    momentum_t = plus(cross(Et, B), cross(E, Bt))
    stress = tuple(tuple((i == k) * half * (dot(E, E) + dot(B, B))
                         - E[i]*E[k] - B[i]*B[k] for k in I) for i in I)
    # Include the magnetic divergence term so the jets are unrestricted.
    zero(plus(momentum_t, tuple(div(row) for row in stress),
              mul(div(E), E), cross(j, B), mul(div(B), B)))
    # Massive correction in variables sigma and J (kappa factors removed).
    s, J, Jt = Poly("sigma"), vec("J"), vec("Jt")
    EM, BM = mul(-1, plus(grad(s), Jt)), curl(J)
    flux = tuple(tuple(J[i]*J[k] + (i == k)*half*(s*s-dot(J, J))
                       for k in I) for i in I)
    sign = -1 if bad == "massive stress" else 1
    zero(plus(mul(-div(J), J), mul(s, Jt),
              mul(sign, tuple(div(row) for row in flux)), mul(s, EM), cross(J, BM)))
    D, H = vec("D"), vec("H")
    zero(sub(sub(cross(D, H), cross(sub(D, E), sub(H, B))),
             sub(plus(cross(D, B), cross(E, H)), cross(E, B))))


def check_kernel(bad):
    # Generic coefficient m of the potential series a_m * (D^2)^m.
    # a_(m+1)/a_m = -k^2/[4(m+1)(m+2)] from J1.
    # [z^m]J2(k sqrt(z))/z divided by a_m equals 1/[2(m+2)].
    m, k = Poly("m"), Poly("k")
    factor = Q(1, 3) if bad == "tail derivative" else half
    # Apply both rational ratios at once and clear their denominators.
    an, ad = -k**2, 4*(m+1)*(m+2)
    bn, bd = 1, 2*(m+2)
    zero((m+1)*an*bd + factor*k**2*bn*ad)
    # The timelike radial kernel also satisfies 4 z f'' + 8 f' + k^2 f=0.
    zero(4*(m+1)*m*an + 8*(m+1)*an + k**2*ad)
    # Check independent factorial ratios and kernel limit at m=0.
    from math import factorial
    def a(i):
        return Q((-1)**i, 2**(2*i+1) * factorial(i) * factorial(i+1))
    def b(i):
        return Q((-1)**i, 2**(2*i+2) * factorial(i) * factorial(i+2))
    zero(a(0) - half)
    zero(b(0) - Q(1, 8))
    for i in range(32):
        zero((i+1)*a(i+1) + factor*b(i))
        zero(2*(i+2)*b(i)-a(i))


def check_cone(bad):
    n, u = vec("n"), vec("u")
    x, d, g = sub(n, u), 1-dot(n, u), 1-dot(u, u)
    mag = cross(u, n)
    zero(sub(cross(n, x), mag))
    c = 2 if bad == "speed bound" else 1
    zero(d**2 - g*dot(x, x) - c*(dot(n, u)-dot(u, u))**2, sphere=True)
    M = tuple(tuple(g*(i == j) + u[i]*u[j] for j in I) for i in I)
    G = tuple(tuple(Poly(int(i == j))-u[i]*u[j] for j in I) for i in I)
    zero(dot(x, matvec(M, x))-d*d, sphere=True)
    sign = -1 if bad == "magnetic sign" else 1
    zero(sub(plus(x, mul(sign, cross(u, mag))), matvec(M, x)))
    zero(mdiff(mm(G, M), tuple(tuple(g*(i == j) for j in I) for i in I)))
    # Jacobian of x/rho, after multiplying by rho^3.
    z = vec("z")
    r2 = dot(z, matvec(M, z))
    jac = tuple(tuple(r2*z[i].diff("z"+str(j))
                      - half*z[i]*r2.diff("z"+str(j)) for j in I) for i in I)
    zero(matvec(jac, z))
    zero(mdiff(jac, tuple(tuple((i == j)*r2-z[i]*matvec(M,z)[j]
                                  for j in I) for i in I)))


def check_trace(bad):
    n, v, a = vec("n"), vec("v"), vec("a")
    p = cross(n, a)
    d = 1-dot(n, v)
    sign = -1 if bad == "polarization" else 1
    force = plus(mul(d, p), mul(sign*dot(v, p), n))
    zero(sub(force, plus(p, cross(v, cross(n, p)))))
    zero(dot(sub(n, v), force), sphere=True)
    zero(sub(cross(n, force), mul(d, cross(n, p))))


def check_spectrum(bad):
    # Scalar l represents the formal block L. All blocks are polynomials
    # in L, so substitution is valid at every dimension, even for Jordan L.
    l, b, x = Poly("l"), Poly("beta"), Poly("x")
    one = 2 if bad == "indicial diagonal" else 1
    M = ((0, 1), (l, one))
    reflection = ((1, 0), (1, -1))
    eye = ((1, 0), (0, 1))
    zero(mdiff(mm(reflection, reflection), eye))
    zero(mdiff(mm(mm(reflection, M), reflection), mdiff(eye, M)))
    zero((x**2-x-l) - ((1-x)**2-(1-x)-l))
    A = mdiff(((b, 0), (0, b)), M)
    B = (0, 1)
    AB = matvec(A, B)
    control = ((B[0], AB[0]), (B[1], AB[1]))
    inverse = ((b-1, 1), (-1 if bad != "control inverse" else 1, 0))
    zero(mdiff(mm(control, inverse), eye))
    # Logarithmic-time differentiation of Z=(h/H)^(-beta)(R,h R_h).
    R, P, f = Poly("R"), Poly("hRh"), Poly("h2f")
    direct = (b*R-P, (b-1)*P-l*R-f)
    zero(sub(direct, sub(matvec(A, (R, P)), (0, f))))


def check_absorption(bad):
    # Quantify the successive choices after (12). C,D >= 1.
    # X <= C*(B + Z + F + H X)
    # Z <= C*(B + F + eps Z + H X + H^2 B)
    # |Gamma f| <= C*(B + eps Z + H X + H^2 B).
    # Let eps,H <= 1/R, R = 4096*C^3*(D+1).
    C, D = 1 + Poly("c"), 1 + Poly("d")
    R = (1 if bad == "absorption scale" else 4096)*C**3*(D+1)
    nonnegative(R - 2*C)  # X <= 2C*(B+Z+F)
    nonnegative(R - 4*C*(1+2*C))  # Z coefficient <= 1/4
    nonnegative(R - 2*C)  # 2B+F+(2C/R)(B+F) <= 3(B+F)
    # Z <= 4C*(B+F), X <= 10C^2*(B+F).
    nonnegative(10*C**2 - 2*C*(1+4*C))
    nonnegative(R - 128*(D+1)*C*(4*C+10*C**2))
    # Allow a further total perturbation of 1/4 in the coefficient.
    nonnegative(half - Q(1,128) - Q(1,4))
    # Weights h=H*u. After multiplication by h^2*u^-beta, velocity
    # costs H*u, and a first-order gap costs H*u times the Z norm.
    b = Poly("beta")
    zero((2-b)+(b-1)-1)
    zero((2-b)+b-1-1)


def check_shape(bad):
    # h^2 y(-log h) differentiated twice. Formal D=d/ds.
    D = Poly("D")
    damping = 2 if bad == "similarity damping" else 3
    zero((1-D)*(2-D)-(D**2-damping*D+2))
    y, w, g, err = vec("y"), vec("w"), vec("g"), vec("r")
    accel = plus(mul(damping, w), mul(-1, g), err)
    zero(dot(w, accel)+dot(g, w)-3*dot(w, w)-dot(err, w))
    # For J in section 6.1, set delta=1/[16(1+M)], B=1+K^2,
    # with Hessian norm <= M and error <= K exp(-s).
    M, K = Poly("M"), Poly("K")
    R = (1 if bad == "energy correction" else 16)*(1+M)
    x, z = Poly("speed"), Poly("grad")
    zero(9*x*x+Q(1,4)*z*z-3*x*z-(3*x-half*z)**2)
    # J' >= |y'|^2 + delta |g|^2/2 + exp(-2s) by Young bounds.
    nonnegative((3-half-1)*R - M - 9)
    nonnegative(2*(1+K*K)*R - half*K*K*R - K*K - R)
    # Mass weighting and relative subtraction for a single pair.
    a, b, e, f = (Poly(s) for s in ("mi", "mj", "ei", "ej"))
    t = 1 if bad == "pair reaction" else -1
    # Numerators after clearing mi*mj from the i,j accelerations.
    Ai, Aj = b*e*f, t*a*e*f
    zero(a*Ai + b*Aj)
    zero(Ai-Aj-e*f*(a+b))
    # Transverse term in d^2 |y|/ds^2 has a sum-of-squares numerator.
    zero(dot(y,y)*dot(w,w)-dot(y,w)**2-dot(cross(y,w),cross(y,w)))
    # Pair torque-free work cancellation for either sign.
    n, v, F, c = vec("unit"), vec("vel"), vec("ext"), Poly("coeff")
    zero(dot(v, plus(mul(c, n), F))-c*dot(n,v)-dot(F,v))


CHECKS = (
    ("smooth momentum balance and massive subtraction", check_balance,
     ("massive stress",)),
    ("Bessel coefficient recurrence and light-cone limit", check_kernel,
     ("tail derivative",)),
    ("cone, speed bound, boost and normalized Jacobian", check_cone,
     ("speed bound", "magnetic sign")),
    ("Maxwell trace plane and transverse projection", check_trace,
     ("polarization",)),
    ("indicial pairing, input span and log-time system", check_spectrum,
     ("indicial diagonal", "control inverse")),
    ("uniform coefficient bounds for terminal absorption", check_absorption,
     ("absorption scale",)),
    ("similarity energy, pair weights and radial work", check_shape,
     ("similarity damping", "energy correction", "pair reaction")),
)


def main():
    print("PC-1619 | exact finite checks over Q")
    for label, check, _ in CHECKS:
        check(None)
        print("PASS  " + label)
    failed = 0
    for _, check, mutations in CHECKS:
        for mutation in mutations:
            try:
                check(mutation)
            except Rejected:
                print("REJECT  " + mutation)
                failed += 1
            else:
                raise RuntimeError("mutation survived: " + mutation)
    if failed < 5:
        raise RuntimeError("insufficient negative controls")
    print(f"OK  {len(CHECKS)} groups passed, {failed} negative controls rejected")
    print("Scope: algebraic certificates only. Analytic arguments are in proof.md.")


if __name__ == "__main__":
    main()

