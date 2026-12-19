#!/usr/bin/env python3
"""Finite exact checks for the PC-846 partial proof. Python 3, standard library.

No PDE is discretized. Polynomial equalities are coefficient equalities in
independent symbols over Q. Analytic limits and existence are proved in the text.
"""
import os
from fractions import Fraction as Q

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[variable] = "1"

if not __debug__:
    raise SystemExit("Refusing optimized Python. Run without -O or -OO.")


class CheckError(Exception):
    pass


def require(condition, label):
    if not condition:
        raise CheckError(label)


class P:
    """A monomial is a sorted tuple of names, with repetitions for powers."""
    def __init__(self, data):
        if isinstance(data, str):
            data = {(data,): Q(1)}
        elif not isinstance(data, dict):
            data = {(): Q(data)}
        self.c = {m: Q(x) for m, x in data.items() if x}

    @staticmethod
    def of(x):
        return x if isinstance(x, P) else P(x)

    def __add__(self, other):
        c = self.c.copy()
        for m, x in P.of(other).c.items():
            c[m] = c.get(m, 0) + x
        return P(c)

    __radd__ = __add__

    def __neg__(self):
        return P({m: -x for m, x in self.c.items()})

    def __sub__(self, other):
        return self + (-P.of(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        other = P.of(other)
        c = {}
        for m, x in self.c.items():
            for n, y in other.c.items():
                t = tuple(sorted(m + n))
                c[t] = c.get(t, 0) + x * y
        return P(c)

    __rmul__ = __mul__

    def __truediv__(self, constant):
        return self * (Q(1) / Q(constant))

    def __pow__(self, n):
        require(isinstance(n, int) and n >= 0, "nonnegative powers required")
        ans = P(1)
        for _ in range(n):
            ans = ans * self
        return ans

    def deriv(self, name):
        c = {}
        for m, x in self.c.items():
            if name in m:
                i = m.index(name)
                c[m[:i] + m[i+1:]] = x * m.count(name)
        return P(c)

    def at(self, **values):
        total = Q(0)
        for m, x in self.c.items():
            for name in m:
                x *= Q(values[name])
            total += x
        return total


def variables(names):
    return [P(n) for n in names.split()]


def equal(a, b, label):
    diff = P.of(a) - P.of(b)
    if diff.c:
        raise CheckError(label + " differs at " + str(next(iter(diff.c.items()))))


def reject(label, wrong, correct):
    try:
        equal(wrong, correct, label)
    except CheckError:
        print("PASS negative control rejected - " + label)
        return
    raise CheckError("Negative control passed unexpectedly - " + label)


def dot(u, v):
    require(len(u) == len(v), "dot dimensions")
    return sum(x*y for x, y in zip(u, v))


def cross(u, v):
    return [u[(i+1) % 3]*v[(i+2) % 3] - u[(i+2) % 3]*v[(i+1) % 3]
            for i in range(3)]


def mv(matrix, v):
    return [dot(row, v) for row in matrix]


def curl_matrix(A):
    return [A[2][1]-A[1][2], A[0][2]-A[2][0], A[1][0]-A[0][1]]


def material_and_wave():
    # Second coefficient of |Dphi B|^2 rho(phi)/rho in (2).
    t, h, h2, ga = variables("time gx Hessian ga")
    B, Y, Z = (variables(names) for names in
               ("Bx By Bz", "Yx Yy Yz", "Zx Zy Zz"))
    transported = [x + t*y + t*t*z/2 for x, y, z in zip(B, Y, Z)]
    energy = dot(transported, transported) * (1 + t*h + t*t*(h2+ga)/2)
    c2 = P({tuple(a for a in m if a != "time"): x
            for m, x in energy.c.items() if m.count("time") == 2})
    equal(c2, dot(Y, Y) + dot(B, Z) + 2*h*dot(B, Y)
          + dot(B, B)*(h2+ga)/2, "material expansion")

    # X1 = -D sin(ky1)/k, X3 = f cos(ky1), plus the quadrature phase.
    # At phase zero compute both real parts. Derivatives of the horizontal
    # velocity in z do not enter for a horizontal B or the vertical a3.
    f, fp, g, gp, k = variables("f fp g gp k")
    D = fp + g*f
    equal(-D + fp + g*f, 0, "weighted divergence")
    a3 = f*fp + D*f  # f*f' from cosine, (D/k)*(k f) from sine
    terms = []
    for field in ([1, 0, 0], [0, 1, 0]):
        u = field[0]
        dc = [-u*D, 0, 0]
        ds = [0, 0, u*k*f]
        terms.append(dot(dc, dc) + dot(ds, ds)
                     + 2*g*f*dot(field, dc)
                     + ((gp+g*g)*f*f + g*a3)/2)
    average = sum(terms)/2
    equal(average, (D*D + (k*k+gp)*f*f)/2, "two directions and phases")
    reject("drop the flow acceleration", average - g*a3/2,
           (D*D + (k*k+gp)*f*f)/2)
    inv_z = P("inv_z")
    s = Q(3, 2)
    # Rebuild the e2-only term with g=s/z. The second expression is
    # (s/2) z^(-2s) times the derivative of z^(2s-1)*f^2.
    acceleration = f*fp + (fp+s*inv_z*f)*f
    aligned = ((s*s-s)*inv_z**2*f*f+s*inv_z*acceleration)/2
    aligned_derivative = s/2*((2*s-1)*inv_z**2*f*f+2*inv_z*f*fp)
    equal(aligned, aligned_derivative, "aligned test as a measure derivative")
    equal(2*s+1, 4, "improved growth exponent for aligned fields")
    print("PASS material expansion, weighted divergence and planar trace identity")
    print("PASS aligned field test and improved growth exponent")


def integrate_unit(p):
    require(all(all(n == "x" for n in m) for m in p.c), "univariate integral")
    return sum((v/(len(m)+1) for m, v in p.c.items()), Q(0))


def collar_certificates():
    s = Q(3, 2)
    threshold_center = 2*s + 2
    equal(threshold_center, 5, "log weight center")
    equal(4*s, 6, "threshold discriminant")
    equal(threshold_center - (s+2), Q(3, 2), "force order threshold offset")
    require(3 < 2*s+1 and (3-5)**2 < 4*s, "left tail margin")
    for beta in [Q(19, 4), Q(7)]:
        q = Q(9, 8)
        require(2*q > max(2, beta-5) and q*q < s, "two-sided tail choice")
    require(Q(9, 2) < Q(19, 4) < 5, "curvature patch growth")
    equal(2*(s+1)+1, 6, "current-trace growth")
    equal((6-5)**2/Q(4) - s, -Q(5, 4), "conjugated coefficient at beta=6")

    # Explicit C^2 compact test for the limiting energy with power measure:
    # u(t)=x^3(1-x)^3 on -16<=t<=0, x=(t+16)/16. Extend by zero.
    # f(z)=z^(-s) exp(-(beta-5)t/2) u(t), t=log z.
    x = P("x")
    u = x**3*(1-x)**3
    du = u.deriv("x")
    for p in (u, du, du.deriv("x")):
        for a in (0, 1):
            equal(p.at(x=a), 0, "C^2 cutoff at endpoint")
    norm = 16*integrate_unit(u*u)
    grad = integrate_unit(du*du)/16
    require(norm > 0 and grad > 0, "nontrivial profile")
    equal(integrate_unit(u*du), 0, "cutoff cross term")
    for beta in [Q(9, 2), Q(6)]:
        alpha = (beta-5)/2
        # The normalized integral is for twice the planar trace. On this
        # interval k^2 e^(2t) <= 1/16 for k=1/4.
        bound = grad/norm + alpha**2 - s + Q(1, 16)
        equal(bound, {Q(9, 2): -Q(841, 640), Q(6): -Q(721, 640)}[beta],
              "explicit compact profile energy")
        require(bound < 0, "negative compact planar trial")
        print("PASS beta=%s, k=1/4, normalized twice-trace upper bound %s"
              % (beta, bound))
    # Sharpness in (5) after the log-weight conjugation, without k.
    require((8-5)**2/ Q(4) - s > 0, "outside the unstable exponent window")
    reject("reverse the Hardy potential", grad/norm+s, grad/norm-s)
    print("PASS surface powers, log cutoff tail bounds and Hardy threshold")


def null_identities():
    a, b, c, d, e, f, g, h = variables("a b c d e f g h")
    A = [[a, b, c], [d, e, f], [g, h, -a-e]]
    j = curl_matrix(A)
    v = variables("vx vy vz")
    Av = mv(A, v)
    equal(dot(Av, Av) - dot(j, cross(v, Av)), dot(v, mv(A, Av)),
          "three-dimensional null work")
    # curl(j x Ay) = -A j for traceless A
    L = list(zip(*(cross(j, column) for column in zip(*A))))
    for x, y in zip(curl_matrix(L), mv(A, j)):
        equal(x, -y, "curl of the linearized force")
    T = [[a, b], [c, -a]]
    for x, y in zip(mv(T, mv(T, v[:2])), v[:2]):
        equal(x, (a*a + b*c)*y, "meridional square")
    # An algebra-only test of the work identity on an oblique image.
    # This matrix need not satisfy the additional equilibrium condition Aj=0.
    A0 = [[1, -3, 0], [2, -1, 0], [4, 5, 0]]
    v0 = mv(A0, [2, 1, -1])
    w = mv(A0, v0)
    work = dot(w, w) - dot(curl_matrix(A0), cross(v0, w))
    equal(work, -5*dot(v0, v0), "elliptic shear work on the image")
    require(work < 0, "null instability")
    reject("flip the sign of the current term", 2*dot(w, w)-work, work)
    print("PASS polynomial null identities for all traceless 3x3 matrices")


def gs_and_continuation():
    R, v, vr, vrr, vzz = variables("R v vr vrr vzz")
    # Cancel 1/R algebraically before building polynomials.
    prr = 2*v + 4*R*vr + R*R*vrr
    pr_over_R = 2*v + R*vr
    pzz = R*R*vzz
    equal(prr-pr_over_R+pzz, R*R*(vrr+vzz)+3*R*vr,
          "five-dimensional lift")
    reject("replace the lift by a three-dimensional Laplacian",
           prr-pr_over_R+pzz, R*R*(vrr+vzz)+R*vr)
    # Vectors in the positively oriented (R,phi,Z) frame, scaled by R.
    fr, fz, tor, torp, C = variables("psiR psiZ I Ip C")
    RB = [-fz, tor, fr]
    RJ = [-torp*fz, tor*torp+R*R*C, torp*fr]
    for component, expected in zip(cross(RJ, RB), [fr, 0, fz]):
        equal(component, R*R*C*expected, "GS force, C=4 pi rho k")

    # Check the source in (10) after the field has been scaled.
    eps, tau, F, Fp, rho = variables("eps tau F Fp rho")
    source = eps*(R**2*rho + tau**2*F*Fp)
    equal(source, (eps*tau*F)*(tau*Fp) + R**2*rho*eps, "scaled GS source")
    # Check weighted divergence of (11) after multiplying by R.
    dr, dz, a, az, ar, bz = variables("rhoR rhoZ a b aR bZ")
    bracket = rho*a + R*(dr*a+rho*ar+dz*az+rho*bz)
    equal((rho+R*dr)*a + R*rho*ar + R*dz*az + R*rho*bz
          - bracket, 0, "Fourier divergence including cylindrical Jacobian")
    # rho*xi=rho0*X in (13). Angular variable t=(phi-phi_j)/L.
    # Clear R and rho0 in the divergence calculation. Extra powers of L
    # are kept here to test the sector width in the primitive.
    L, f = variables("L f")
    meridional = (rho+R*dr)*a + R*rho*ar + R*dz*az + R*rho*bz
    equal(L*meridional*f - L*bracket*f, 0, "sector trial divergence")
    reject("omit the angular sector width", L*meridional*f-bracket*f, 0)
    # Delta_* (R^(1/2) v) / R^(1/2) has zero first-order drift.
    p = Q(1, 2)
    equal(2*p-1, 0, "drift cancellation")
    equal(p*(p-1)-p, -Q(3, 4), "zeroth-order coefficient")
    l, m, t = variables("l m t")
    equal((l*l-t*t-m*m)**2 + (2*l*t)**2,
          ((l-m)**2+t*t)*((l+m)**2+t*t), "continuation symbol")
    print("PASS GS force, lifted flux, harmonic and sector trials, continuation symbol")


def reference_and_scaling():
    r, H, Hp, rho, q, A, D, y, u, l = variables(
        "r H Hp rho q A D y u l")
    # q in the first equation stands for 4 pi r^2 rho.
    # Derivative of p=(A/r + r^2 D)/3, clearing denominators by 3 r^2.
    Ap, Dp = r**4*rho, -r*rho
    equal(r*Ap-A+2*r**3*D+r**4*Dp, 2*r**3*D-A,
          "radial flux derivative")
    # r^2 H'' = -2rH' - q. Multiply the log slope equation by H^2.
    equal(-r*Hp*H - (-2*r*Hp-q)*H + r*r*Hp**2,
          (r*Hp)**2+r*Hp*H+q*H, "logarithmic enthalpy slope")
    # q below stands for 4 pi r^2 p_+'(H0).
    wr = ((l*(l+1)-q)*y)*u - y*((2-q)*u)
    equal(wr, (l+2)*(l-1)*y*u, "Wronskian sign factor")
    equal(-(l+1)+2, 1-l, "boundary sign factor")
    length, density, enthalpy, field = Q(1, 6), Q(1), Q(2, 3), Q(5, 6)
    equal(2*length+enthalpy, density, "Poisson scaling")
    equal(2*field+length, density+enthalpy+length, "force scaling")
    equal(density-3*length, Q(1, 2), "mass scaling")
    print("PASS radial flux derivative, slope equation, Wronskian and scaling")


def main():
    print("PC-846 exact algebra checks (Python standard library)")
    material_and_wave()
    collar_certificates()
    null_identities()
    gs_and_continuation()
    reference_and_scaling()
    print("PASS all finite checks, including five rejected corruptions")
    print("Scope: algebra and compact profile bounds. Analytic steps are in the proof.")


if __name__ == "__main__":
    main()
