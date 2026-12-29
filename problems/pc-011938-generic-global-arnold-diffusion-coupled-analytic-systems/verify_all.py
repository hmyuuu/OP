"""Exact finite checks for PC-011938. No file inputs, floats or network.

The symbolic checks concern identities used in proof.md. The existence,
compactness and limiting arguments require mathematical review.
"""
from fractions import Fraction as Q
from math import factorial, gcd


class Rejected(Exception):
    """A specified mathematical check found a discrepancy."""


def require(ok, reason):
    if not ok:
        raise Rejected(reason)


class Poly:
    """Sparse Q-polynomials. A monomial is a sorted tuple of variable names."""

    def __init__(self, x=0):
        if isinstance(x, dict):
            self.c = {m: Q(a) for m, a in x.items() if a}
        elif isinstance(x, str):
            self.c = {(x,): Q(1)}
        elif isinstance(x, Poly):
            self.c = x.c
        elif isinstance(x, (int, Q)):
            self.c = {(): Q(x)} if x else {}
        else:
            raise TypeError(type(x))

    def __add__(self, y):
        c = self.c.copy()
        for m, a in Poly(y).c.items():
            c[m] = c.get(m, 0) + a
        return Poly(c)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -a for m, a in self.c.items()})

    def __sub__(self, y):
        return self + (-Poly(y))

    def __rsub__(self, y):
        return Poly(y) - self

    def __mul__(self, y):
        c = {}
        other = Poly(y).c
        for m, a in self.c.items():
            for n, b in other.items():
                k = tuple(sorted(m + n))
                c[k] = c.get(k, 0) + a*b
        return Poly(c)

    __rmul__ = __mul__

    def __pow__(self, n):
        if not isinstance(n, int) or n < 0:
            raise ValueError("nonnegative exponent required")
        out = Poly(1)
        for _ in range(n):
            out = out*self
        return out

    def diff(self, var):
        c = {}
        for m, a in self.c.items():
            if var in m:
                i = m.index(var)
                c[m[:i] + m[i+1:]] = a*m.count(var)
        return Poly(c)

    def integral(self, var, lo, hi):
        c = {}
        for m, a in self.c.items():
            n = m.count(var) + 1
            key = tuple(k for k in m if k != var)
            c[key] = c.get(key, 0) + a*(Q(hi)**n - Q(lo)**n)/n
        return Poly(c)

    def sub(self, **values):
        out = Poly()
        for m, a in self.c.items():
            term = Poly(a)
            for k in m:
                term = term*values.get(k, Poly(k))
            out += term
        return out


def symbols(names):
    return [Poly(x) for x in names.split()]


def identity(left, right, reason):
    require(not (Poly(left) - right).c, reason)


def rank(rows):
    a = [[Q(x) for x in row] for row in rows]
    r = 0
    for col in range(len(a[0])):
        k = next((i for i in range(r, len(a)) if a[i][col]), None)
        if k is None:
            continue
        a[r], a[k] = a[k], a[r]
        scale = a[r][col]
        a[r] = [x/scale for x in a[r]]
        for i in range(r+1, len(a)):
            a[i] = [x-a[i][col]*y for x, y in zip(a[i], a[r])]
        r += 1
    return r


def shear(sign=1):
    P, I, lam, dq, dx = symbols("P I lam dq dx")
    for s in (-1, 1):
        a = sign*s*lam
        p = P-a*I
        identity(p*dq+I*(dx+a*dq), P*dq+I*dx, "primitive")
        old = Q(s, 2)*p**2 + I*lam*p
        new = Q(s, 2)*(P**2-lam**2*I**2)
        identity(old, new, "shear")
        identity(old.diff("I"), -s*lam**2*I, "frequency")


def pulse(jump=1, kick=-1):
    # Polynomial pulse with two different asymptotic profiles, constant
    # outside [-1,1]. Compute split and kick by independent integrations.
    u, x, t, w, a = symbols("u x t w a")
    f = x**3 + 2*x*t + t**2
    fp = f.sub(x=x+a)
    ramp = Q(1, 2) + Q(3, 4)*u - Q(1, 4)*u**3
    A = f + ramp*(fp-f) + (1-u**2)**2*(1+x*t+u*x**2+t**3)
    identity(A.sub(u=-1), f, "past end")
    identity(A.sub(u=1), fp, "future end")

    def along(p):
        return p.sub(x=x+w*u, t=t+u)

    def subtracted(profile, past, future):
        return (along(profile-past).integral("u", -1, 0)
                + along(profile-future).integral("u", 0, 1))

    M = subtracted(A, f, fp)
    DM = w*M.diff("x") + M.diff("t")
    gap = -along(A.diff("u")).integral("u", -1, 1)
    action = -subtracted(A.diff("x"), f.diff("x"), fp.diff("x"))
    identity(gap, DM-jump*(fp-f), "endpoint jump")
    identity(action, kick*M.diff("x"), "kick")
    identity(gap.diff("x"), -w*action.diff("x")-action.diff("t")
             - (fp-f).diff("x"), "transport compatibility")
    require(gap.c and action.c, "nontrivial pulse")


def transport(orientation=1):
    # General pointwise graph jets, translated height Y+eps*d.
    e, d, b, v, c, h, y, z, m, k = symbols("eps d b v c h y z m k")
    bp = b + e*(v*d+h)
    yt = e*c-b*y
    zt = e*(c-k)-bp*z
    # k = Delta f_x at leading order, m = D M_x.
    raw = zt-yt+b*(z-y)+e*m
    target = e*(m-orientation*k-(v*d+h)*z)
    identity(raw, target, "transport")
    w, ap, f, b1 = symbols("w ap f b1")
    # b=w+A_*'(Y)+eps*b1, c=-f_x. The remainder is -eps*b1*Y_x.
    residual = (-e*f-(w+ap+e*b1)*y)+w*y+ap*y+e*f
    identity(residual, -e*b1*y, "energy residual")


def primitive(coefficient=-1):
    # For each integer Fourier pair (k,l) != (0,0), reconstruct 2*pi*i*B
    # as numerator/(k^2+l^2). Both residuals are multiples of the closedness
    # defect. There is no divisor k*w+l in this reconstruction.
    k, l, w, U, K = symbols("k l w U K")
    norm = k**2+l**2
    defect = (k*w+l)*U-k*K
    numerator = k*U+l*(K+coefficient*w*U)
    identity(k*numerator-norm*U, -l*defect, "closed form x")
    identity((k*w+l)*numerator-norm*K, (k-l*w)*defect, "closed form D")
    # In a straight box the derivative of B restricted to t=tau(r)
    # differs from U by K*tau'(r).
    slope = Poly("slope")
    identity(U*(1+w*slope)+(K-w*U)*slope, U+K*slope, "trace")


def jets(duplicate=False):
    # Derivatives of M at two points through order 3 in direction (w,1).
    w = Q(-7, 5)
    mon = [(i, n-i) for n in range(1, 4) for i in range(n+1)]
    triple = [[factorial(k)*w**i if point == h and i+j == k else 0
               for h in range(2) for i, j in mon]
              for point in range(2) for k in range(1, 4)]
    require(rank(triple) == 6, "triple jets")
    # Columns are (value, x derivative, t derivative) per point.
    # Coefficients of the time derivative are 1 for every frequency.
    hits = [0, 1, 2, 2 if duplicate else 3]
    rows = []
    for point in hits:
        row = [0]*12
        row[3*point+1:3*point+3] = [w, 1]
        rows.append(row)
    for point in hits[1:]:
        row = [0]*12
        row[3*point], row[0] = 1, -1
        rows.append(row)
    require(rank(rows) == 7, "four hits")
    # Also realize the seven rows by actual harmonics of t alone at
    # t=0,1/4,1/2,3/4. Derivatives are divided by 2*pi.
    vals, derivatives = [], []
    for i in range(4):
        value, deriv = [], []
        for l in range(1, 5):
            c = (1, 0, -1, 0)[i*l % 4]
            s = (0, 1, 0, -1)[i*l % 4]
            value.extend([c, s])
            deriv.extend([-l*s, l*c])
        vals.append(value)
        derivatives.append(deriv)
    rows = derivatives + [[x-y for x, y in zip(v, vals[0])] for v in vals[1:]]
    require(rank(rows) == 7, "harmonic interpolation")
    # Noncommensurate labels, (9). H is a value difference, independently
    # of the contribution that f variations might make in the other rows.
    require(rank([[-1, 1, 0, 0], [3, -2, 1, 0], [5, 7, 0, 1]]) == 3,
            "shifted label jets")


def leaf(short=False, reverse=False):
    # Graph differences telescope coefficientwise. On a closed line, test
    # W0 on an arbitrary polynomial profile with equal endpoints and zero
    # mean. Integration of the time derivative represents D W0.
    u = Poly("u")
    for q in range(2, 14):
        for k in range(1, q):
            row = [0]*q
            for i in range(q-int(short)):
                row[((i+1)*k) % q] += 1
                row[(i*k) % q] -= 1
            require(not any(row), "telescope")
        for n in range(1, 6):
            raw = u**n*(u-q)**2
            profile = raw - Q(1, q)*raw.integral("u", 0, q)
            identity(profile.integral("u", 0, q), 0, "leaf mean")
            identity(profile.sub(u=0), profile.sub(u=q), "period endpoints")
            dw = Q(1 if reverse else -1, q)*(u*profile.diff("u")).integral("u", 0, q)
            identity(dw, -profile.sub(u=0), "leaf primitive")
    # Exact Fourier classification. k*x+l*t survives iff kp+lq=0.
    count = 0
    for q in range(1, 14):
        for p in range(-q, q+1):
            if gcd(p, q) != 1:
                continue
            for k in range(-16, 17):
                for l in range(-16, 17):
                    if k*p+l*q == 0:
                        require(k % q == 0 and l == -(k//q)*p, "leaf character")
                        count += 1
    return count


def phase_energy(sign=-1):
    # The sign of the energy difference must be opposite to Delta F.
    z, zp, twist, C, r = symbols("z zp twist C r")
    F = C-Q(1, 2)*twist*z**2
    Fp = C-Q(1, 2)*twist*zp**2
    identity(Q(1, 2)*twist*(zp+z)*(zp-z), sign*(Fp-F), "shifted energy")
    # Divided difference of a cubic A_* along a finite translated segment.
    A = Q(1, 2)*twist*z**2+r*z**3
    identity(A.sub(z=zp)-A, (zp-z)*(Q(1, 2)*twist*(zp+z)
                                    + r*(zp**2+zp*z+z**2)), "energy slope")
    # Two rational values on opposite sides of H=0 for each twist and side.
    for tau in (-1, 1):
        for side in (-1, 1):
            signs = []
            for height in (Q(3, 4), Q(5, 4)):
                a, b = side, side*height
                H = Q(tau, 2)*(a*a-b*b)
                require(H*tau*side*(b-a) < 0, "one-sided comparison")
                signs.append(H > 0)
            require(signs[0] != signs[1], "sign reversal")


def example(nu=16, cross=1):
    # Integral from zero to one of x^4(1-x)^4/(1+x^2) is 22/7-pi > 0.
    x = Poly("x")
    quotient = x**6-4*x**5+5*x**4-4*x**2+4
    identity((1+x**2)*quotient-4, x**4*(1-x)**4, "pi integrand")
    upper = quotient.integral("x", 0, 1).c[()]
    require(upper == Q(22, 7), "pi upper bound")
    lam = Q(1, 4)
    require(2*Q(17, 32)-lam**2 == 1, "example twist")
    # u^2 moment bound via 16*integral_0^infinity u^2 exp(-2*nu*u) du.
    mass = Q(4, nu)
    moment = Q(16*factorial(2), (2*nu)**3)
    lower = mass*(1-(upper*lam)**2) - (2*upper)**2*moment
    require(lower > Q(1, 20), "amplitude bound")
    A, B, I = symbols("A B I")
    h11, h12, h22 = A, cross*A*I, A*I**2+B
    identity(h11*h22-h12**2, A*B, "crest Hessian")
    # With A,B <= mass, |I|<=1, Schur complement is at least lower^2/(2*mass).
    return lower, lower**2/(2*mass)


def reject(label, expected, test):
    try:
        test()
    except Rejected as error:
        if str(error) != expected:
            raise
        print("REJECT", label, "(" + expected + ")")
        return
    raise RuntimeError("undetected mutation " + label)


def main():
    print("PC-011938 | exact finite verification | rational arithmetic")
    shear()
    print("PASS canonical primitive, signed square completion and twist correction")
    pulse()
    print("PASS split integral, endpoint jump, action kick and compatibility")
    transport()
    print("PASS translated graph transport and projected energy residual")
    primitive()
    print("PASS Fourier primitive and stationary trace for symbolic frequency")
    jets()
    print("PASS ranks 6, 7, 7, 3 for triple jets, four visits, harmonics and shifted leaves")
    count = leaf()
    print("PASS leaf primitive, telescoping and", count, "resonant Fourier indices")
    phase_energy()
    print("PASS projected energy sign, divided difference and both twist orientations")
    lower, curvature = example()
    print("PASS quarter-turn example | amplitude >=", lower,
          "| normalized reduced curvature magnitude >=", curvature)
    tests = [
        ("reverse the momentum shear", "shear", lambda: shear(-1)),
        ("omit the endpoint jump", "endpoint jump", lambda: pulse(jump=0)),
        ("reverse the action kick", "kick", lambda: pulse(kick=1)),
        ("reverse the forcing difference", "transport", lambda: transport(-1)),
        ("omit the shear in the closed form", "closed form x", lambda: primitive(0)),
        ("coalesce the last two visits", "four hits", lambda: jets(True)),
        ("omit the final translation", "telescope", lambda: leaf(short=True)),
        ("reverse the primitive", "leaf primitive", lambda: leaf(reverse=True)),
        ("reverse the averaged energy difference", "shifted energy", lambda: phase_energy(1)),
        ("weaken the hyperbolic rate to 4", "amplitude bound", lambda: example(nu=4)),
        ("drop the mixed derivative", "crest Hessian", lambda: example(cross=0)),
    ]
    for test in tests:
        reject(*test)
    print("PASS all positive groups and", len(tests), "expected rejections")
    print("Scope: finite certificates only. The general proof requires expert review.")


if __name__ == "__main__":
    main()
