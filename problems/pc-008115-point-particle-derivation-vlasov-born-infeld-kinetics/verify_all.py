"""Exact, offline algebra and constant checks for PC-8115. Python stdlib only."""

from fractions import Fraction as F
from itertools import combinations
from math import isqrt


class FailedCheck(Exception):
    pass


def require(condition, label):
    if not condition:
        raise FailedCheck(label)


def equal(a, b, label):
    require(a == b, label)


def add(x, y):
    return tuple(a + b for a, b in zip(x, y, strict=True))


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y, strict=True))


def scale(c, x):
    return tuple(c * a for a in x)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def cross(x, y):
    return tuple(x[i] * y[j] - x[j] * y[i] for i, j in ((1, 2), (2, 0), (0, 1)))


def norm2(x):
    return dot(x, x)


def unit(n, i):
    return tuple(int(i == j) for j in range(n))


I = tuple(unit(3, i) for i in range(3))
ZERO = (0, 0, 0)


class Poly:
    """Sparse integer polynomial. Each letter is a distinct indeterminate."""

    def __init__(self, val=0):
        if isinstance(val, dict):
            self.c = {m: v for m, v in val.items() if v}
        elif isinstance(val, str):
            require(len(val) == 1, "variable name")
            self.c = {val: 1}
        else:
            require(isinstance(val, int), "coefficient ring")
            self.c = {"": val} if val else {}

    @staticmethod
    def lift(x):
        return x if isinstance(x, Poly) else Poly(x)

    def __eq__(self, other):
        return self.c == self.lift(other).c

    def __neg__(self):
        return Poly({m: -v for m, v in self.c.items()})

    def __add__(self, other):
        out = self.c.copy()
        for m, v in self.lift(other).c.items():
            out[m] = out.get(m, 0) + v
        return Poly(out)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        out = {}
        right = self.lift(other).c
        for m, v in self.c.items():
            for n, w in right.items():
                key = "".join(sorted(m + n))
                out[key] = out.get(key, 0) + v * w
        return Poly(out)

    __rmul__ = __mul__

    def diff(self, name):
        return Poly({m.replace(name, "", 1): v * m.count(name)
                     for m, v in self.c.items() if name in m})


def vars_of(names):
    return tuple(map(Poly, names))


def field_identities(fault=""):
    # E=e/s, H=h/s, T=I+t/s. Differentiate after clearing powers of s.
    D, B, u, xi = map(vars_of, ("abc", "def", "ghi", "jkl"))
    P = cross(D, B)
    s2 = 1 + norm2(D) + norm2(B) + norm2(P)
    e = add(D, cross(B, P))
    h = add(B, cross(P, D))
    if fault == "H cross sign":
        h = add(B, cross(D, P))
    equal(tuple(s2.diff(i) for i in "abcdef"), scale(2, e + h), "h gradient")
    equal(cross(e, h), scale(s2, P), "Poynting identity")
    t = []
    for i in range(3):
        row = []
        for j in range(3):
            gram = (-1 if fault == "stress sign" else 1) * P[i] * P[j]
            tij = gram - D[i] * D[j] - B[i] * B[j] - I[i][j]
            other = ((dot(D, e) + dot(B, h) - s2) * I[i][j]
                     - e[i] * D[j] - h[i] * B[j])
            equal(tij, other, "stress (3)")
            row.append(tij)
        t.append(row)
    # For a free spatial covector xi, test all six field columns of (11).
    # Separate coefficients with/without one remaining factor of s.
    for index, name in enumerate("abcdef"):
        dD, dB = unit(6, index)[:3], unit(6, index)[3:]
        ds_num = (e + h)[index]

        def differentiated(z):
            return tuple(s2 * f.diff(name) - ds_num * f for f in z)

        de, dh = differentiated(e), differentiated(h)  # s^3 times dE,dH
        dp = tuple(c.diff(name) for c in P)
        dt_xi = tuple(dot(differentiated(row), xi) for row in t)
        dflux_d, dflux_b = scale(-1, cross(xi, dh)), cross(xi, de)
        equal(dot(e, dflux_d) + dot(h, dflux_b), s2 * s2 * dot(xi, dp),
              "field energy flux")
        tilt_d, tilt_b = cross(u, B), cross(D, u)
        if fault == "tilt sign":
            tilt_d = scale(-1, tilt_d)
        equal(dot(u, dp) + dot(tilt_d, dD) + dot(tilt_b, dB), 0, "tilted time column")
        gauss = s2 * (dot(u, e) * dot(xi, dD) + dot(u, h) * dot(xi, dB))
        if fault == "Gauss omission":
            gauss = 0
        equal(dot(u, dt_xi) + dot(tilt_d, dflux_d) + dot(tilt_b, dflux_b)
              + gauss, 0, "field flux constraint")
    # Matter rows of (10)-(11) with the common rest-energy denominator cleared.
    k = vars_of("mno")
    e2 = 1 + norm2(k)
    equal((1 + norm2(k)) * dot(k, xi), e2 * dot(k, xi), "mass flux column")
    for i in range(3):
        dv_num = sub(scale(e2, I[i]), scale(k[i], k))  # e^3 times du
        equal(dot(dv_num, xi) + k[i] * dot(k, xi), e2 * xi[i], "momentum flux column")
    equal(dot(k, cross(k, B)), 0, "work of magnetic part")


def support_identities(fault=""):
    D, B, d, b, w = map(vars_of, ("abc", "def", "ghi", "jkl", "mno"))
    P = cross(D, B)
    dp = sub(cross(add(D, d), add(B, b)), P)
    equal(sub(dp, add(cross(d, B), cross(D, b))), cross(d, b), "momentum remainder")
    # G-R after multiplication by the reference s, with w = u - P/s.
    s = Poly("s")
    su = add(scale(s, w), P)
    sA = add(add(D, cross(B, P)), cross(su, B))
    sC = sub(add(B, cross(P, D)), cross(su, D))
    difference = dot(D + B + P, d + b + dp) - dot(su, dp) - dot(sA, d) - dot(sC, b)
    equal(difference, -s * dot(w, cross(d, b)), "tilted comparison")
    # The form omega annihilates each reference tangent and has the stated norm.
    columns = (scale(-1, D), scale(-1, B)) + I

    def L(x):
        return tuple(dot(x, row) for row in zip(*columns))

    def omega(x, y):
        return dot(w, cross(L(x), L(y)))

    a0, b0 = (1, 0) + D, (0, 1) + B
    a1, b1 = (1, 0) + add(D, d), (0, 1) + add(B, b)
    axes = [unit(5, i) for i in range(5)]
    for axis in axes:
        equal(omega(a0, axis), 0, "normal plane D")
        equal(omega(b0, axis), 0, "normal plane B")
    equal(omega(a1, b1), dot(w, cross(d, b)), "normal form")
    k2 = norm2(w) + norm2(cross(w, D)) + norm2(cross(w, B))
    if fault != "normal norm omission":
        k2 += dot(w, P) * dot(w, P)
    equal(norm2(tuple(omega(x, y) for x, y in combinations(axes, 2))), k2, "kappa norm")
    equal(dot(a0, a1) * dot(b0, b1) - dot(a0, b1) * dot(b0, a1),
          1 + dot(D + B + P, add(D, d) + add(B, b) + add(P, dp)), "bivector product")
    y, z = vars_of("ABCDEFGHI"), vars_of("JKLMNOPQR")
    equal((1 + norm2(y)) * (1 + norm2(z)) - (1 + dot(y, z)) * (1 + dot(y, z)),
          norm2(sub(y, z)) + norm2(tuple(y[i] * z[j] - y[j] * z[i]
                                         for i, j in combinations(range(9), 2))),
          "Gram remainder (8)")
    # Algebra of (26) for unconstrained perturbations.
    for r in (d, b):
        sign = -1 if fault == "transport sign" else 1
        equal(add(cross(w, cross(D, r)), scale(sign * dot(D, w), r)),
              scale(dot(w, r), D), "frozen principal matrix")


def static_checks(fault=""):
    # At B=0 and |D|=d, multiply the traction by s and use s^2=1+d^2.
    d, s = vars_of("ds")
    s2 = 1 + d * d
    radial = s - 1 - d * d
    transverse = s - 1
    equal(radial, s - s2, "resting traction")
    # r*s times divergence along the radial unit vector, r*d'=-power*d.
    power = 1 if fault == "wrong radial decay" else 2
    equal(power * d * d + 2 * (radial - transverse), 0, "resting divergence")
    # Polarized product rule for the differentiated vacuum system of section 9.
    x, y, xi = map(vars_of, ("abcdef", "ghijkl", "mno"))

    def J(z):
        return cross(z[3:], xi) + cross(xi, z[:3])

    equal(dot(x, J(y)), dot(J(x), y), "symmetric vacuum flux")


class Jet:
    """Exact rational value and one directional derivative."""

    def __init__(self, x, dx=0):
        self.x, self.dx = F(x), F(dx)

    @staticmethod
    def lift(a):
        return a if isinstance(a, Jet) else Jet(a)

    def __neg__(self):
        return Jet(-self.x, -self.dx)

    def __add__(self, other):
        b = self.lift(other)
        return Jet(self.x + b.x, self.dx + b.dx)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        b = self.lift(other)
        return Jet(self.x * b.x, self.dx * b.x + self.x * b.dx)

    __rmul__ = __mul__

    def inverse(self):
        return Jet(1 / self.x, -self.dx / (self.x * self.x))

    def sqrt(self):
        q = F(isqrt(self.x.numerator), isqrt(self.x.denominator))
        require(q * q == self.x and q > 0, "rational root")
        return Jet(q, self.dx / (2 * q))


def values(xs):
    return tuple(Jet.lift(t).x for t in xs)


def derivatives(xs):
    return tuple(Jet.lift(t).dx for t in xs)


def jets(z, direction):
    return tuple(Jet(x, dx) for x, dx in zip(z, direction, strict=True))


class State:
    """An independent implementation of (9) using the first stress formula."""

    def __init__(self, z):
        r, k, D, B = z[0], z[1:4], z[4:7], z[7:10]
        energy = (1 + norm2(k)).sqrt()
        u = scale(energy.inverse(), k)
        P = cross(D, B)
        s = (1 + norm2(D + B + P)).sqrt()
        E = scale(s.inverse(), sub(scale(1 + norm2(B), D), scale(dot(D, B), B)))
        H = scale(s.inverse(), sub(scale(1 + norm2(D), B), scale(dot(D, B), D)))
        pressure = dot(D, E) + dot(B, H) - (s - 1)
        self.u, self.E, self.H = u, E, H
        self.j = scale(r, u)
        self.U = (r,) + add(scale(r, k), P) + D + B
        self.flux = []
        for l in range(3):
            col = sub(scale(pressure, I[l]), add(scale(D[l], E), scale(B[l], H)))
            self.flux.append((self.j[l],) + add(scale(self.j[l], k), col)
                             + cross(H, I[l]) + cross(I[l], E))
        self.S = (0,) + ZERO + scale(-1, self.j) + ZERO
        self.eta = r * energy + s - 1
        self.Q = add(scale(r, k), P)
        self.mult = ((energy - dot(u, k),) + u + add(E, cross(u, B))
                     + sub(H, cross(u, D)))
        self.alpha, self.beta = dot(u, E), dot(u, H)


def check_reference(z, spatial, fault=""):
    # Enforce both divergence constraints. Other spatial derivatives are free.
    equal(sum(spatial[l][4 + l] for l in range(3)), z[0], "div D reference")
    equal(sum(spatial[l][7 + l] for l in range(3)), 0, "div B reference")
    dns = [State(jets(z, dz)) for dz in spatial]
    base = dns[0]
    u, E, B = values(base.u), values(base.E), z[7:10]

    def curl(name):
        ans = ZERO
        for l in range(3):
            ans = add(ans, cross(I[l], derivatives(getattr(dns[l], name))))
        return ans

    rt = -sum(dns[l].j[l].dx for l in range(3))
    kt = add(E, scale(-1 if fault == "Lorentz sign" else 1, cross(u, B)))
    for l in range(3):
        kt = sub(kt, scale(u[l], spatial[l][1:4]))
    dt = (rt,) + kt + sub(curl("H"), values(base.j)) + scale(-1, curl("E"))
    time = State(jets(z, dt))
    residual = derivatives(time.U)
    for l in range(3):
        residual = add(residual, derivatives(dns[l].flux[l]))
    equal(residual, values(base.S), "reference balances")
    equal(time.eta.dx + sum(dns[l].Q[l].dx for l in range(3)), 0, "reference energy")
    # Verify all columns, using r=1 in the three columns divided by r.
    for i in range(10):
        var_z = (F(1),) + z[1:] if 1 <= i < 4 else z
        trial = State(jets(var_z, unit(10, i)))
        dU, dS = derivatives(trial.U), derivatives(trial.S)
        mult = values(base.mult)
        equal(trial.eta.dx, dot(mult, dU), "entropy differential")
        sign = -1 if fault == "source derivative sign" else 1
        left = dot(derivatives(time.mult), dU) + sign * dot(mult, dS)
        right = -base.alpha.x * int(i == 0)
        for l in range(3):
            dF = derivatives(trial.flux[l])
            left += dot(derivatives(dns[l].mult), dF)
            col_d, col_b = int(i == l + 4), int(i == l + 7)
            equal(trial.Q[l].dx - dot(mult, dF),
                  base.alpha.x * col_d + base.beta.x * col_b, "flux correction (11)")
            right -= dns[l].alpha.dx * col_d
            if fault != "beta derivative omission":
                right -= dns[l].beta.dx * col_b
        equal(left, right, "constraint linearization (12)")


def reference_checks(fault=""):
    # D and B before rotation have s^2=(1+d^2)(1+b^2)+c^2.
    # A rational orthogonal frame excites all three spatial directions.
    frame = [scale(F(1, 3), row) for row in ((1, 2, 2), (2, 1, -2), (2, -2, 1))]
    equal(tuple(tuple(dot(a, b) for b in frame) for a in frame), I, "orthogonal frame")
    configs = [
        (F(2, 7), (F(1, 2), F(-1, 2), F(1, 4)), F(3, 4), F(5, 12), F(3, 4)),
        (F(0), scale(F(1, 4), (1, 2, -2)), F(5, 12), F(-3, 4), F(5, 12)),
        (F(1, 2), ZERO, F(12, 5), F(0), F(0)),
    ]
    count = 0
    for n, k, d, b, factor in configs:
        c = factor * (Jet(1 + d * d).sqrt().x * Jet(1 + b * b).sqrt().x)
        D = scale(d, frame[0])
        B = add(scale(b, frame[1]), scale(c, frame[0]))
        z = (n,) + k + D + B
        # One origin and a basis for the 28-dimensional affine space of
        # admissible spatial derivatives. The tested identities are affine in them.
        for index in [-1] + [i for i in range(30) if i not in (4, 7)]:
            space = [list(unit(30, index)[10*l:10*l+10]) for l in range(3)]
            space[0][4] = n - space[1][5] - space[2][6]
            space[0][7] = -space[1][8] - space[2][9]
            check_reference(z, space, fault)
            count += 1
    return count


def scaling_checks(fault=""):
    # Exponents of N. A single point has source exponent -1 after scaling.
    charge = -F(1, 2)
    field = F(1, 2)
    born = F(0) if fault == "fixed Born scale" else F(1, 2)
    equal(charge - field, -1, "point weight")
    equal(charge + field, 0, "force exponent")
    equal(2 * field - 2 * born, 0, "quadratic invariant")
    equal(4 * field - 4 * born, 0, "cross invariant")
    equal(2 * born, 1, "extensive field energy")
    radius = -F(1, 3) if fault == "wrong kernel radius" else -F(1, 2)
    # Radial Jacobian r^2, kernel modulus proportional to r^-2.
    near = radius * (3 - 2)
    far = -1 + radius * (3 - 4)
    volume = 1 + 3 * radius
    equal((near, far, volume), (-F(1, 2),) * 3, "preparation exponents")
    equal(near / 2, -F(1, 4), "W1 exponent")


def shell_checks(fault=""):
    # Certify 3 < pi < 22/7 using pi=4 int_0^1 dx/(1+x^2).
    # For the lower bound use eight terms, with remainder x^16/(1+x^2).
    lower = 4 * sum(F((-1)**j, 2*j+1) for j in range(8))
    require(lower > 3, "pi lower")
    # x^4(1-x)^4 = (1+x^2)q(x)-4. The integral of q is 22/7.
    q = (4, 0, -4, 0, 5, -4, 1)
    product = list(add(q + (0, 0), (0, 0) + q))
    product[0] -= 4
    equal(product, [0, 0, 0, 0, 1, -4, 6, -4, 1], "pi division")
    upper = sum(F(v, j+1) for j, v in enumerate(q))
    equal(upper, F(22, 7), "pi upper")
    a0, a1 = F(1, 8), F(1, 4)
    factor = 139 if fault == "wrong mass" else 140
    total = factor * sum(F(v, j+4) for j, v in enumerate((1, -3, 3, -1)))
    equal(total, 1, "shell mass")
    slope_bound = factor * F(1, 4)**3 / (a1 - a0)
    require(slope_bound <= 18, "mass slope")
    require(2 / a0 <= 16 and 1 / (4 * 3 * a0**2) <= F(16, 3), "ODE derivatives")
    time = F(1, 4) if fault == "excess time" else F(1, 16)
    loss = (16 * 2 + F(16, 3) * 18) * time**2 / 2
    require(1 - loss >= F(3, 4) and 1 + loss < 2, "no crossing bootstrap")
    max_r = a1 + time**2 / 2
    equal(max_r, F(129, 512), "shell radius")
    outer = F(3, 4) if fault == "excess outer mass" else F(7, 8)
    displacement = outer / (4 * upper * max_r**2)
    require(displacement > 1, "nonlinear shell")
    require(1 / (1 + displacement**2) < F(1, 2), "force gap")
    return displacement


def main():
    print("PC-8115 | exact algebra and constants | offline")
    scaling_checks()
    print("PASS  point scaling, preparation and W1 exponents")
    field_identities()
    print("PASS  polynomial constitutive, stress and constrained entropy identities")
    support_identities()
    print("PASS  polynomial support form, Gram remainder and principal matrix")
    static_checks()
    print("PASS  static traction, radial divergence and symmetric vacuum flux")
    count = reference_checks()
    equal(count, 87, "jet count")
    print(f"PASS  {count} rational reference jets, {10*count} linearized columns including vacuum")
    bound = shell_checks()
    print(f"PASS  shell mass 1, time 1/16, radial derivative >= 3/4, outer |D| >= {bound} > 1")
    controls = (
        (field_identities, "H cross sign", "h gradient"),
        (field_identities, "stress sign", "stress (3)"),
        (field_identities, "tilt sign", "tilted time column"),
        (field_identities, "Gauss omission", "field flux constraint"),
        (support_identities, "normal norm omission", "kappa norm"),
        (support_identities, "transport sign", "frozen principal matrix"),
        (static_checks, "wrong radial decay", "resting divergence"),
        (reference_checks, "Lorentz sign", "reference balances"),
        (reference_checks, "source derivative sign", "constraint linearization (12)"),
        (reference_checks, "beta derivative omission", "constraint linearization (12)"),
        (scaling_checks, "fixed Born scale", "quadratic invariant"),
        (scaling_checks, "wrong kernel radius", "preparation exponents"),
        (shell_checks, "wrong mass", "shell mass"),
        (shell_checks, "excess time", "no crossing bootstrap"),
        (shell_checks, "excess outer mass", "nonlinear shell"),
    )
    for test, fault, target in controls:
        try:
            test(fault)
        except FailedCheck as err:
            equal(str(err), target, "unexpected failure for " + fault)
            print(f"REJECT  {fault}  [{target}]")
        else:
            raise FailedCheck("mutation survived: " + fault)
    print(f"PASS  all {len(controls)} negative controls failed as intended")
    print("Scope: algebra and constants only. Analytic proof and IVP premise are separate.")


if __name__ == "__main__":
    main()
