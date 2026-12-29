"""Exact finite checks for the quartic Jacobi to Dirac limit.

Only Python's standard library is used. No random sampling or floating point.
A negative control must fail the same predicate used in the positive run.
"""
from fractions import Fraction as F
from math import comb


class Reject(Exception):
    pass


def require(condition, reason):
    if not condition:
        raise Reject(reason)


class Poly:
    """Sparse polynomial over Q. A monomial is a sorted tuple of names."""
    def __init__(self, x=0):
        if isinstance(x, dict):
            self.t = {m: F(c) for m, c in x.items() if c}
        elif isinstance(x, Poly):
            self.t = x.t
        else:
            self.t = {(): F(x)} if x else {}

    def __add__(self, other):
        d = self.t.copy()
        for m, c in Poly(other).t.items():
            d[m] = d.get(m, 0) + c
        return Poly(d)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -c for m, c in self.t.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        d = {}
        rhs = Poly(other).t
        for m, c in self.t.items():
            for n, b in rhs.items():
                k = tuple(sorted(m + n))
                d[k] = d.get(k, 0) + c*b
        return Poly(d)

    __rmul__ = __mul__

    def __truediv__(self, k):
        return self * F(1, k)

    def __pow__(self, k):
        require(isinstance(k, int) and k >= 0, "invalid power")
        p = Poly(1)
        for _ in range(k):
            p = p*self
        return p

    def __eq__(self, other):
        return self.t == Poly(other).t

    def derivative(self, name):
        d = {}
        for m, c in self.t.items():
            if name in m:
                i = m.index(name)
                d[m[:i]+m[i+1:]] = c*m.count(name)
        return Poly(d)

    def at_zero(self, name):
        return Poly({m: c for m, c in self.t.items() if name not in m})


def var(name):
    return Poly({(name,): 1})


def variables(names):
    return tuple(var(v) for v in names.split())


def transpose(a):
    return [list(row) for row in zip(*a)]


def mul(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in transpose(b)]
            for row in a]


def scale(c, a):
    return [[c*v for v in row] for row in a]


def det(a):
    return a[0][0]*a[1][1] - a[1][0]*a[0][1]


def trace_bonds(fault=""):
    c = var("c")
    for n in (1, 2, 3, 7):
        a = [var("a"+str(j)) for j in range(n)]
        b = [0]+[var("b"+str(j)) for j in range(1, n)]+[0]
        t = [[a[i] if i == j else b[max(i, j)] if abs(i-j) == 1 else 0
              for j in range(n)] for i in range(n)]
        t2 = mul(t, t)
        t4 = mul(t2, t2)
        lhs = sum(t4[i][i]-4*c*t2[i][i]+4*c*c for i in range(n))
        rhs = 0
        for i in range(n):
            x, y = b[i]**2, b[i+1]**2
            rhs += (a[i]**2+x+y-2*c)**2
            rhs += 2*x*(a[i-1]+a[i])**2
            rhs += (1 if fault == "band" else 2)*x*y
        require(lhs == rhs, "trace bands")
    k, v, d = variables("k v d")  # v=1/n, d=beta/2
    left = 1 - (k - F(1, 2))*v
    right = 1 - (k + (1 if fault == "log" else F(1, 2)))*v
    require(d*(left+right) == 2*d*(1-k*v), "bond log coefficient")


def normal_form(fault=""):
    # r,u are order rho, dr,du are O(|Delta V| + rho^2).
    # l=(i-1/2)/n, s=sh^2, v=1/n.
    r, u, dr, du, l, s, v = variables("r u dr du l s v")
    rm, um = r-dr, u-du
    for e in (-1, 1):
        x, xm = 1+e*r, 1-e*rm
        R = x+xm+u**2-2-s
        gap = x*xm-(1-l)
        gamma = F(1, 5) if fault == "chart" else F(1, 4)
        w = r+e*gamma*(u**2-r**2+l+v/2-s)
        wm = rm-e*gamma*(um**2-rm**2+l-v/2-s)
        dw = w-wm
        D = e*dw
        B = (r*r+u*u-l-s)/2
        dr2, du2 = r**2-rm**2, u**2-um**2
        require(R == D+B+(du2-dr2)/4, "chart R identity")
        require(gap == D-B+(du2+dr2)/4+dr**2/2, "chart product identity")
        jac = x*w.derivative("r")
        require(jac == 1+e*r/2-r**2/2, "Jacobian")
        # The analytic Taylor bound follows from g''=d/p^2, g'''=-2d/p^3.
        # On [1/2,3/2]^2 the latter has magnitude <=24.
        require(2*F(3, 2)/F(1, 2)**3 <= 24, "Taylor interval")
        poly = R**2/4 + xm*du**2/2 + gap**2/4
        q = l + (-s if fault == "s" else s)
        potential = (w**2+u**2-q)**2 / (4 if fault == "quartic" else 8)
        leading = (dw**2+du**2)/2 + potential
        osc = e*((-1 if fault == "mixed" else 1)*u*dw*du-w*du**2)/2
        # Certify the remainder ideal, including the two Taylor error bounds.
        weights = {"r": 1, "u": 1, "s": 2, "l": 2, "v": 3}
        for p in (poly-leading-osc, l*gap**2, gap**3):
            for m in p.t:
                a = sum(weights.get(z, 0) for z in m)
                b = m.count("dr")+m.count("du")
                # Substitute each dr or du by O(delta + rho^2) and expand.
                for fast in range(b+1):
                    slow = a+2*(b-fast)
                    need = (5, 3, 2)[fast] if fast < 3 else 0
                    require(slow >= need, "weighted bond remainder")
        # Kinetic and potential units for N=n*rho^3, step rho.
        n, rho, dz, f = variables("n rho dz f")
        N = n*rho**3
        require(n*(rho*dz)**2*rho == N*dz**2, "kinetic scaling")
        require(n*(rho**2*f)**2 == N*rho*f**2, "potential scaling")


def entrance(fault=""):
    # Exact moments of the shifted semicircle measure from walks on the
    # half-line Jacobi matrix generated by (11). No square roots are needed.
    size = 42
    x = [F(0)]
    for i in range(1, size):
        j = (i+1)//2
        if i % 2:
            x.append(F(j+1, j))
        else:
            x.append(F(j, j+(2 if fault == "prefix" else 1)))
    state = [F(1)]+[F(0)]*(size-1)
    for k in range(41):
        m = k//2+1
        moment = F(comb(2*m, m), m+1) if k % 2 == 0 else 0
        require(state[0] == moment, "first-site spectral moments")
        state = [(state[j-1] if j else 0) +
                 (x[j+1]*state[j+1] if j+1 < size else 0)
                 for j in range(size)]
    z, b = variables("z b")
    xp, xm = 1-z*z/2+b, 1-z*z/2-b
    require(xp+xm+z*z == 2 and xp*xm == (1-z*z/2)**2-b*b, "well")
    # In g=p/d, d=1+(v-1)|p|/2, multiply the ODE by d^3.
    p, r, v = variables("p r v")
    d = 1+(v-1)*r/(3 if fault == "flow" else 2)
    require(2*p*d.derivative("v")**2 == p*r*r/2, "entrance ODE")
    alpha, delta = F(1, 8), F(1, 12)
    gain = 1-alpha-2*delta
    require(gain == F(17, 24), "left bridge gain")
    require(max(alpha-1, alpha-F(2, 3), 2*alpha-1) < gain-1,
            "left bridge error exponents")
    require(max(-alpha, 2*alpha-2) < -delta, "left mesh error exponents")


def radial(fault=""):
    # Under conjugation by r^(-1/2), the dimension-two radial Laplacian
    # has no first derivative and gains 1/(4 r^2).
    a = F(-1, 2)
    require(2*a+1 == 0 and a*(a-1)+a == F(1, 4), "radial conjugacy")
    # The bounds below leave strict room for lower order terms in both tubes.
    low = F(6, 5) if fault == "wall" else F(19, 10)
    require(3*low**2/2 > 4, "left tube curvature")
    require((3*F(9, 10)**2-1)/2 > 0, "right tube curvature")
    require(2*(2-1) < 4 < 3*(3-1), "indicial root")
    # Check the discrete boundary sensitivity in (20) by independent
    # elimination of positive tridiagonal systems with varying masses.
    for m in (2, 3, 7, 16, 48):
        d = F(1, m)
        diag = [2+d*d*F(i*i+2, i+1) for i in range(1, m)]
        z0, z1 = 0, d
        for a in diag:
            z0, z1 = z1, a*z1-z0
        piv = [diag[0]]
        for a in diag[1:]:
            piv.append(a-1/piv[-1])
        response = F(1)
        for a in reversed(piv):
            require(a > 1, "positive pivots")
            response /= a
        require(response == d/z1 and z1 >= 1, "kernel response")


def transfer(fault=""):
    # Multiply the two recurrence matrices after multiplying each by b_i.
    bo, bd, ao, ad, E = variables("bo bd ao ad E")
    def step(a, b):
        return [[E-a, -1], [b*b, 0]]
    swap = [[0, 1], [1, 0]]
    pair = scale(-1, mul(swap, mul(step(ad, bd), mul(step(ao, bo), swap))))
    require(pair == [[bd**2, -bd**2*(E-ao)],
                     [E-ad, bo**2-(E-ad)*(E-ao)]], "pair product")
    require(det(pair) == (bo*bd)**2, "unimodular pair")
    Y, A, h, xi = variables("Y A h xi")
    E = h*xi
    bo, bd = 1-h*Y/2, 1+h*Y/2
    pair = scale(-1, mul(swap, mul(step(h*A, bd), mul(step(-h*A, bo), swap))))
    jac = [[Poly(p).derivative("h").at_zero("h") for p in row] for row in pair]
    require((bo*bd).derivative("h").at_zero("h") == 0, "pair denominator")
    require(jac == [[Y, -A-xi], [(-A if fault != "sign" else A)+xi, -Y]],
            "staggered sign")
    J = [[0, -1], [1, 0]]
    Q = [[Y, -A], [-A, -Y]]
    rotation = mul(swap, mul(J, swap))
    require(rotation == scale(-1, J), "free step in swapped frame")
    require(mul(rotation, mul(Q, transpose(rotation))) == scale(-1, Q),
            "parity flips generator")
    require(mul(J, Q) == [[A, Y], [Y, -A]], "operator mass")
    require(mul(Q, Q) == [[A*A+Y*Y, 0], [0, A*A+Y*Y]], "Dirac gap")
    a, b, c, d = variables("a b c d")
    psi = [[a, b], [c, d]]
    adj = [[d, -b], [-c, a]]
    require(mul(transpose(psi), mul(J, psi)) == scale(det(psi), J),
            "symplectic determinant")
    hamiltonian = scale(F(1, 2 if fault != "clock" else 1), mul(transpose(psi), psi))
    require(scale(F(1, 2), mul(adj, mul(J, psi))) == mul(J, hamiltonian),
            "canonical time factor")
    # Admissible perturbation of diag(-2,2) in units of 1/i.
    err = F(1, 4)
    require(2-2*err >= 1 and -2+2*err < 0, "left cone")


def right_gap(fault=""):
    # For Fourier phase u+iv, |b_even - b_odd*(u+iv)|^2
    # minus (b_even-b_odd)^2 equals b_even*b_odd*|1-phase|^2
    # modulo the unit-circle relation. Use the exact polynomial remainder.
    a, b, u, v = variables("a b u v")
    rem = (a-b*u)**2+(b*v)**2-(a-b)**2-2*a*b*(1-u)
    require(rem == b*b*(u*u+v*v-1), "periodic hopping gap")
    y, z, rho = variables("y z rho")
    fac = 1 if fault == "hopping" else 2
    d = (1+rho*y/fac)-(1-rho*y/fac)
    require(d**2+(rho*z)**2 == rho**2*(y*y+z*z), "unit-circle gap")
    # j/n = 1-u^2 with 0<=u<=1.
    require(2-2*u-(1-u*u) == (1-u)**2, "tail diagonal dominance")
    # Finite partition identity for normalized adjacent tents on [0,1].
    t = var("t")
    den = (1-t)**2+t**2
    require(den == F(1, 2)+2*(t-F(1, 2))**2, "tent normalization")


GROUPS = (
    (trace_bonds, "trace bands and log weights"),
    (normal_form, "two parities, Jacobian and weighted remainder ideal"),
    (entrance, "41 spectral moments, wells, entrance flow and rates"),
    (radial, "radial potential, tube curvature and discrete response"),
    (transfer, "paired recursion, operator, symplectic gauge and cone"),
    (right_gap, "periodic and tail gaps, partition denominator"),
)
CONTROLS = (
    (trace_bonds, "band", "trace bands"),
    (trace_bonds, "log", "bond log coefficient"),
    (normal_form, "chart", "chart R identity"),
    (normal_form, "s", "weighted bond remainder"),
    (normal_form, "quartic", "weighted bond remainder"),
    (normal_form, "mixed", "weighted bond remainder"),
    (entrance, "prefix", "first-site spectral moments"),
    (entrance, "flow", "entrance ODE"),
    (radial, "wall", "left tube curvature"),
    (transfer, "sign", "staggered sign"),
    (transfer, "clock", "canonical time factor"),
    (right_gap, "hopping", "unit-circle gap"),
)


def main():
    print("PC-015244 | exact rational and polynomial checks")
    for check, title in GROUPS:
        check()
        print("PASS |", title)
    for check, fault, target in CONTROLS:
        try:
            check(fault)
        except Reject as exc:
            require(str(exc) == target, "unexpected rejection of "+fault)
            print("EXPECTED FAIL |", fault, "|", target)
        else:
            raise Reject("negative control survived: "+fault)
    print("PASS |", len(GROUPS), "groups |", len(CONTROLS), "mutations rejected")
    print("Scope | finite identities and bounds only. See proof.md for the limits.")


if __name__ == "__main__":
    main()

