"""Offline exact checks for the algebra in proof.md. Python standard library only."""
from fractions import Fraction as F

# Sparse Q[x,u,w,l], modulo monomials of total (w,l)-degree > 4.
# In the geometry and recurrence checks x,u are unrestricted indeterminates.
ZERO = (0, 0, 0, 0)


class Poly:
    def __init__(self, a=0):
        if isinstance(a, dict):
            self.t = {k: v for k, v in a.items() if v}
        else:
            self.t = {ZERO: F(a)} if a else {}

    def __add__(self, b):
        t = self.t.copy()
        for k, v in poly(b).t.items():
            t[k] = t.get(k, 0) + v
        return Poly(t)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.t.items()})

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return (-self) + b

    def __mul__(self, b):
        t = {}
        b = poly(b)
        for (i, j, k, h), a in self.t.items():
            for (p, q, r, s), v in b.t.items():
                if k + h + r + s <= 4:
                    key = i+p, j+q, k+r, h+s
                    t[key] = t.get(key, 0) + a*v
        return Poly(t)

    __rmul__ = __mul__

    def __truediv__(self, b):
        return self * (F(1) / b)

    def __pow__(self, n):
        if not isinstance(n, int) or n < 0:
            raise ValueError("nonnegative exponent required")
        result = Poly(1)
        for _ in range(n):
            result = result * self
        return result

    def coeff(self, axis, n):
        return Poly({k[:axis]+(0,)+k[axis+1:]: v
                     for k, v in self.t.items() if k[axis] == n})


def poly(x):
    return x if isinstance(x, Poly) else Poly(x)


def variable(i):
    return Poly({ZERO[:i]+(1,)+ZERO[i+1:]: F(1)})


x, u, w, lam = map(variable, range(4))


class Mismatch(Exception):
    pass


def equal(tag, a, b):
    delta = poly(a) - b
    if delta.t:
        k = min(delta.t)
        raise Mismatch(f"{tag} at {k} with difference {delta.t[k]}")


def reject(tag, test):
    try:
        test()
    except Mismatch as exc:
        if str(exc).split(" at ")[0] != tag:
            raise
        print("REJECT", tag)
    else:
        raise RuntimeError("negative control passed: " + tag)


def geometry(bad=0):
    # x = E, u = tanh(center)^2. Use v = tanh(half-gap) as
    # a formal variable w. These identities have v-degree at most 4.
    v = w
    den = 1-v*v*u
    c = 1-u
    d = 1-v*v
    equal("ellipse length", u*d*d + (1-x+bad)*d*c, (den-v*v*c)*(den-x*c))
    equal("endpoint product", u-v*v, den-(1+v*v)*c)
    equal("angle difference", u-v*v+c*d, den-2*v*v*c)
    equal("angle sum", -u+v*v+c*d, 2*c-den)
    equal("sine identity", 4*u*c*d+(2*c-den)**2, den**2)
    # Expand -z W/(z-W)^2 through z^{-2}, r=1/z, W=-(z+a)/(1+az).
    # After division by r the rational function is
    # (1+ar)(a+r)/(a+2r+ar^2)^2. Clear a^2.
    for a in [x, -x]:
        num = (1+a*u)*(a+u)
        den = (a+2*u+a*u*u)**2
        err = a*a*num - (a+(a*a-3)*u)*den
        for j in [0, 1]:
            equal("mixed Laurent coefficient", err.coeff(1, j), 0)


def cheb(j, z):
    a, b = Poly(1), z
    for _ in range(j):
        a, b = b, 2*z*b-a
    return a


def top_t(m):
    # Leading four normalized coefficients of T_m(2u-1)
    return [Poly(1), -m/2, m*(2*m-3)/16, -m*(m-2)*(2*m-5)/96]


def top_d(n, e):
    k = 1+e
    return [Poly(1), -n*k/4, n*e/4+n*(n-3)*k*k/32,
            -n*(n-3)*e*k/16-n*(n-4)*(n-5)*k**3/384]


def power(j, e):
    a, b = Poly(2), 2*u
    for _ in range(j):
        a, b = b, 2*u*b+(e-(1+e)*u)*a
    return a


def harmonic_lengths():
    # Independent reconstruction from 2*(1-cos(m*(phi-theta))).
    # Here x=q and u=U, with no degree truncation.
    c = 2*x*x*u-1
    equal("unperturbed square", (1-x*x*u)*(1-u), (1-x*u)**2-u*(x-1)**2)
    equal("double frequency length", (1-cheb(2,c))/2, 4*x*x*u*(1-x*x*u))
    equal("fourth frequency length", (1-cheb(4,c))/2, 16*x*x*u*(1-x*x*u)*c*c)
    equal("double angle numerator", 2*(2*u-x)**2-x*x, 8*u*u-8*x*u+x*x)
    equal("fourth frequency detuning",
          16*u*(2*u-1)**2 - 8*power(3,x) - (16-48*x)*u, 16*(3*x-1)*u**2)
    # Top two coefficients at the small indices preceding symbolic induction.
    for j in (2, 3, 4):
        for k in (0, 1):
            equal("small index T", cheb(j,2*u-1).coeff(1,j-k),
                  top_t(Poly(j))[k]*2**(2*j-1))
            equal("small index D", power(j,x).coeff(1,j-k),
                  top_d(Poly(j),x)[k]*2**j)


def recurrence(bad=0):
    for j in (5, 6):
        t = cheb(j, 2*u-1)
        d = power(j, x)
        for k in range(4):
            equal("Chebyshev base", t.coeff(1, j-k), top_t(Poly(j))[k]*2**(2*j-1))
            equal("power sum base", d.coeff(1, j-k), top_d(Poly(j), x)[k]*2**j)
    def get(row, i):
        return row[i] if i >= 0 else Poly()
    for k in range(4):
        t = top_t(x)
        tm = top_t(x-1)
        equal("Chebyshev induction", top_t(x+1)[k],
              t[k]-get(t,k-1)/2-get(tm,k-2)/16)
        d, dm = top_d(x,u), top_d(x-1,u)
        equal("power sum induction", top_d(x+1,u)[k],
              d[k]-(1+u)*get(dm,k-1)/4+u*get(dm,k-2)/4)
    m = x
    equal("anisotropy", 1-m*(1+u)/2+(2*m-1)*(1+u)/4, (3-u)/4)
    equal("circular resonance", 1-m/2+(m-1)*(1+u)/4,
          (3-m+(m-1)*u)/4)
    # n=x, E=u. Substitute E=(n-2)/n after multiplying by n^3.
    n = x
    t = top_t(n+1)
    d = top_d(n,u)
    residual = sum(t)-d[3]+(n-2)*(1+u)*(sum(t[:3])-d[2])/4
    subst = Poly()
    for (i,j,k,h), v in residual.t.items():
        if j > 3 or k+h:
            raise ValueError("unexpected resonance degree")
        subst += v*n**(i+3-j)*(n-2)**j
    equal("resonance numerator", 48*subst, n*(-n**2+9*n-2+bad))
    if not 8**2 < 73 < 9**2:
        raise Mismatch("discriminant")


def stationary(R, order):
    # Formal implicit solve R_w=0 with R(w,0)=-w^2. At each step
    # all new terms except -2*w_j are known from lower orders.
    equal("unperturbed residual", R.coeff(3, 0), -w*w)
    pieces = [R.coeff(2, j) for j in range(5)]
    def evaluate(v, deriv=False):
        z = Poly()
        for j in range(4, int(deriv)-1, -1):
            z = z*v + (j if deriv else 1)*pieces[j]
        return z
    v = Poly()
    for j in range(1, order):
        v += lam**j*evaluate(v, True).coeff(3,j)/2
    for j in range(order):
        equal("formal stationarity", evaluate(v, True).coeff(3,j), 0)
    return evaluate(v)


def mode_two(mutation=""):
    e, q = x, 1+w
    D = 3-e
    # r=D*lam, avoiding all polynomial denominators.
    r = D*lam
    s2 = -2 + int(mutation == "second-order tuning")
    s3 = 6+56*e-14*e**2 + int(mutation == "third-order tuning")
    s = D*(s2*lam**2 + s3*lam**3)
    C = 8*u**2-8*e*u+e**2
    T = 4*q**2*u**2+3*e-3*(1+e*q**2)*u
    a2 = 2*D+s2*(12*e-2*e**2)
    b2 = -4*s2
    a3 = 36-456*e+928*e**2-312*e**3+28*e**4
    b3 = 144-304*e+64*e**2 + int(mutation == "cubic primitive")
    P = 2*r + D*(lam**2*(a2+b2*T)+lam**3*(a3+b3*T))
    R = (-w**2 + 4*(r-s*C)*q**2*(1-q**2*u)
         -2*q*(1-q*u)*P-q**2*u*P**2)
    val = stationary(R, 4)
    for j in range(1,4):
        tag = "second-order tuning" if j == 2 else "third-order tuning"
        if mutation == "cubic primitive" and j == 3:
            tag = mutation
        equal(tag, val.coeff(3,j), 0)
    h = [90-60*e+58*e**2-248*e**3+64*e**4,
         -2160+3936*e-3056*e**2+1568*e**3-256*e**4,
         7776-9472*e+2912*e**2-192*e**3,
         -5760+2176*e-384*e**2, 512+int(mutation == "fourth-order coefficient")]
    hpoly = sum(a*u**i for i,a in enumerate(h))
    equal("fourth-order coefficient", val.coeff(3,4), 2*(1-u)*D**2*hpoly)
    reduced = u*hpoly - h[4]*power(5,e)/32
    equal("quintic elimination", reduced.coeff(1,5), 0)
    equal("fourth-order obstruction", reduced.coeff(1,4), -128*(4-e)*(10-3*e))
    # Directly check the untuned circular case at order two.
    A = -w*w+4*lam*q*q*(1-q*q*u)-4*lam*q*(1-q*u)-4*q*q*u*lam**2
    equal("round double mode", stationary(A,2).coeff(3,2), (1-u)*(4-16*u))


def mode_four(mutation=""):
    e, q = F(1,3), 1+w
    T = 4*q**2*u**2+3*e-3*(1+e*q**2)*u
    P = (8+int(mutation == "resonant primitive"))*T*lam
    R = (-w**2+16*lam*q**2*(1-q**2*u)*(2*q**2*u-1)**2
         -2*q*(1-q*u)*P-q**2*u*P**2)
    val = stationary(R,2)
    equal("resonant primitive", val.coeff(3,1), 0)
    f = 64*u-1536*u**2+11520*u**3-32000*u**4+37888*u**5-16384*u**6
    equal("resonant stationary value", u*val.coeff(3,2), (1-u)*f)
    a = 16*u*(2*u-1)**2*cheb(4,6*u-1)
    def reduce(p):
        for j in (7,5,3):
            p -= p.coeff(1,j)*power(j,e)/2**j
            equal("odd elimination", p.coeff(1,j), 0)
        return p-p.coeff(1,1)*u
    f, a = reduce(f), reduce(a)
    equal("resonant residual", f, -F(146944,9)*u**2+F(93440,3)*u**4-16384*u**6)
    equal("resonant anisotropy", a, 365568*u**2-718848*u**4+
          (442368+int(mutation == "resonant anisotropy"))*u**6)
    det = f.coeff(1,4)*a.coeff(1,6)-a.coeff(1,4)*f.coeff(1,6)
    equal("resonant determinant", det, F(93440,3)*442368-718848*16384)
    if not det.t:
        raise Mismatch("zero determinant")
    return det.t[ZERO]


def main():
    geometry()
    print("PASS confocal coordinates and adjacent mixed-mode Laurent terms")
    harmonic_lengths()
    print("PASS squared chord identities and m=4 detuning")
    recurrence()
    print("PASS Chebyshev and endpoint recurrences for symbolic index")
    print("PASS anisotropy, circular resonance and nonsquare discriminant 73")
    mode_two()
    print("PASS m=2 tuned series through r^4 and untuned circular term")
    print("PASS reduced numerator -128*(4-E)*(10-3*E)")
    print("PASS m=4 E=1/3 reduced determinant", mode_four())
    reject("ellipse length", lambda: geometry(1))
    reject("resonance numerator", lambda: recurrence(1))
    for name in ("second-order tuning", "third-order tuning",
                 "cubic primitive", "fourth-order coefficient"):
        reject(name, lambda: mode_two(name))
    for name in ("resonant primitive", "resonant anisotropy"):
        reject(name, lambda: mode_four(name))
    print("PASS all exact algebra checks and 8 negative controls")


if __name__ == "__main__":
    main()
