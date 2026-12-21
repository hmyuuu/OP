#!/usr/bin/env python3
"""Exact algebra checks for the periodic phi^4 rigidity argument. No dependencies."""
import os
import sys
from fractions import Fraction as Q

if not __debug__ or sys.flags.optimize:
    raise SystemExit("Run without -O or -OO.")
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[key] = "1"


class Poly:
    """Sparse rational polynomials. Keys are sorted tuples of variable names."""
    def __init__(self, v=0):
        if isinstance(v, dict):
            self.c = {m: Q(a) for m, a in v.items() if a}
        elif isinstance(v, str):
            self.c = {(v,): Q(1)}
        elif isinstance(v, Poly):
            self.c = v.c
        else:
            self.c = {(): Q(v)} if v else {}

    def __add__(self, y):
        z = self.c.copy()
        for m, a in Poly(y).c.items():
            z[m] = z.get(m, 0) + a
        return Poly(z)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -v for m, v in self.c.items()})

    def __sub__(self, y):
        return self + (-Poly(y))

    def __rsub__(self, y):
        return Poly(y) - self

    def __mul__(self, y):
        z = {}
        for m, a in self.c.items():
            for n, b in Poly(y).c.items():
                k = tuple(sorted(m+n))
                z[k] = z.get(k, 0) + a*b
        return Poly(z)

    __rmul__ = __mul__

    def __truediv__(self, a):
        return self * (Q(1)/a)

    def __pow__(self, n):
        if type(n) is not int or n < 0:
            raise ValueError("Polynomial exponent must be a nonnegative integer")
        out = Poly(1)
        for _ in range(n):
            out *= self
        return out

    def diff(self, name):
        z = {}
        for m, a in self.c.items():
            if name in m:
                i = m.index(name)
                z[m[:i]+m[i+1:]] = a*m.count(name)
        return Poly(z)

    def sub(self, **values):
        z = Poly()
        for m, a in self.c.items():
            q = Poly(a)
            for name in m:
                q *= values.get(name, Poly(name))
            z += q
        return z


def equal(a, b, name):
    err = (Poly(a)-b).c
    if err:
        raise ValueError(f"{name} failed with nonzero coefficients {err}")


def negative(a, b, name):
    try:
        equal(a, b, name)
    except ValueError:
        print("EXPECTED FAIL |", name)
    else:
        raise RuntimeError(f"Negative control accepted: {name}")


h, d, r = map(Poly, ("h", "d", "r"))
V = 1-h*h


def dx(p, sech_power=0):
    # Factor sech(x)^sech_power out of the derivative.
    return V*Poly(p).diff("h") - sech_power*h*p


def L(p, m=0):
    return -dx(dx(p, m), m)+(4-6*V)*p


def core():
    equal(dx(dx(h)), 2*h**3-2*h, "static ODE")
    equal(dx(h-h**3/3), V**2, "mass primitive")
    equal(Q(2)*(1-Q(1, 3)), Q(4, 3), "mass")
    equal(L(V), 0, "translation")
    equal(L(h, 1), 3*h, "shape")
    R = 1-Q(3, 2)*V
    equal(L(R), 4*R, "threshold")
    for j in (1, 2):
        equal((j*h)**2-dx(j*h), j*j-j*(j+1)*V, "D*D")
        equal((j*h)**2+dx(j*h), j*j-j*(j-1)*V, "DD*")
    print("PASS | static ODE, mass 4/3, Darboux factors, eigenvalues 0, 3, 4 (resonance)")
    wrong = 1-Q(4, 3)*V
    negative(L(wrong), 4*wrong, "threshold profile with 4/3 replacing 3/2")
    a, b, v, W = map(Poly, ("a", "b", "v", "W"))
    e = (a*a+b*b)/2+W
    p = -a*b
    q = e-2*W
    equal(((a+v*b)**2+(b+v*a)**2)/2+(1-v*v)*W, e-2*v*p+v*v*q,
          "tilted energy")
    for s in (-1, 1):
        equal(e-s*p, (a+s*b)**2/2+W, "null energy")
        equal(q-s*p, (a+s*b)**2/2-W, "null momentum")
    print("PASS | tilted energy flux and both null flux identities")


def spectral():
    # r is the formal variable ik.
    f = 3*h*h-1+r*r-3*r*h
    fp = dx(f)+r*f
    equal(dx(fp)+r*fp, (r*r-6*V)*f, "Jost solution")
    equal(f*fp.sub(r=-r)-fp*f.sub(r=-r), -2*r*(1-r*r)*(4-r*r), "Wronskian")
    a, b = (3*h*h-1+d)/2, -3*h/2
    c, e = (6*h*V-3*h*d)/2, (3*h*h-1+d-3*V)/2
    equal(dx(a)+b*d, c, "transfer 11")
    equal(dx(b)+a, e, "transfer 12")
    equal(dx(c)+e*d, (d-6*V)*a, "transfer 21")
    equal(dx(e)+c, (d-6*V)*b, "transfer 22")
    equal(a*e-b*c, (1-d)*(4-d)/4, "transfer determinant")
    negative(dx(c)+e*d, (d+6*V)*a, "wrong sign of localized potential")
    print("PASS | Jost ODE and Wronskian, four transfer identities, det T=(1-d)(4-d)/4")
    j, l = Poly("nu_j"), Poly("nu_l")
    bj, bl, bn = j**2-4, l**2-4, (j+l)**2-4
    D = bn-bj-bl
    Delta = D**2-4*bj*bl
    equal(D, 4+2*j*l, "frequency difference")
    equal(Delta, 16*(j**2+j*l+l**2-3), "uniform determinant")
    equal(Delta, 8*((j+l)**2+j**2+l**2-6), "determinant lower bound")
    x, y, a, b = map(Poly, ("x", "y", "a", "b"))
    def free_diff(z):
        return a*z.diff("x")+b*z.diff("y")-bj*x*z.diff("a")-bl*y*z.diff("b")
    numerator = D*x*y-2*a*b
    f1 = free_diff(numerator)
    equal(f1, (D+2*bl)*a*y+(D+2*bj)*x*b, "bilinear derivative")
    equal(free_diff(f1)+bn*numerator, Delta*x*y, "bilinear cancellation")
    print("PASS | uniform quadratic determinant, derivative and free equation (11)")


def pairing(q, P):
    # I_j/I_1 represented as a+b*ik, (ik)^2=-q.
    moments = [(Q(0), Q(0)), (Q(1), Q(0))]
    test = P*(3*h*h-1-q-3*r*h)
    for j in range(1, max(m.count("h") for m in test.c)):
        a, b = moments[-2]
        c, d1 = moments[-1]
        moments.append((a-q*d1/j, b+c/j))
    x = y = Q(0)
    for mon, coef in test.c.items():
        if set(mon)-{"h", "r"}:
            raise ValueError("Unexpected variable in moment expansion")
        a, b = moments[mon.count("h")]
        for _ in range(mon.count("r")):
            a, b = -q*b, a
        x += coef*a
        y += coef*b
    return x+y*r


def radiation():
    shape = pairing(8, h**3*V)
    threshold = pairing(12, h*((3*h*h-1)/2)**2)
    equal(shape, 12, "shape pairing")
    equal(threshold, -64, "threshold pairing")
    print("PASS | pairings divided by I_1: shape +12 at k^2=8, threshold -64 at k^2=12")
    negative(threshold, 0, "zero threshold radiation coefficient")
    # Check the constant particular tail in the forced second harmonic.
    equal(12*Q(1, 2), 6, "vacuum forcing")
    negative(0, 6, "setting the second harmonic vacuum tail to zero")


def convolution(a, b):
    # Keys are (time harmonic, amplitude degree). Keep only degrees <= 4.
    out = {}
    for (i, p), c in a.items():
        for (j, q), e in b.items():
            if p+q <= 4:
                key = (i+j, p+q)
                out[key] = out.get(key, 0)+c*e
    return out


def nonlinear():
    z, w = Poly("z"), Poly("w")  # independent complex amplitude and its conjugate
    for sign in (1, -1):
        u = {(1, 1): z, (-1, 1): w}
        square = convolution(u, u)
        for n in (0, 2, -2):
            u[n, 2] = -6*sign*square[n, 2]/(4-4*n*n)
        equal(u[0, 2], -3*sign*z*w, "mean")
        equal(u[2, 2], sign*z*z/2, "second harmonic")
        u2 = convolution(u, u)
        u3 = convolution(u2, u)
        u4 = convolution(u2, u2)
        equal(6*sign*u2[1, 3]+2*u3[1, 3], -24*z*z*w, "envelope cubic")
        linear = sum((4*n*n-4)*u[n, 2]*u[-n, 2]/2 for n in (0, 2, -2))
        equal(linear-2*sign*u3[0, 4]-u4[0, 4]/2, 12*z*z*w*w, "stress quartic")
    # h here denotes tanh(sqrt(12)*s). Factor out sech(sqrt(12)*s).
    equal(12*dx(dx(1, 1), 1), 12-24*V, "sech profile")
    equal(12*h*h*V, 12*V-12*V**2, "envelope first integral")
    equal(Q(8)*2/12, Q(4, 3), "energy per pulse divided by sqrt(d)")
    print("PASS | both vacua, mean -3, second 1/2 (positive vacuum), cubic -24, stress +12")
    print("PASS | sech profile, first integral, rest energy per pulse / sqrt(d) = 4/3")


def velocity():
    # Represent f=P(h)*sech(x)^m by (P,m), reducing even powers via V.
    R = 1-Q(3, 2)*V
    profiles = {"V": (V, 0), "Y": (h, 1), "R": (R, 0)}
    # Each primitive is the sign convolution of the two indicated profiles.
    primitives = {
        ("V", "V"): (2*h-2*h**3/3, 0),
        ("V", "Y"): (Poly(-2)/3, 3),
        ("Y", "V"): (Poly(-2)/3, 3),
        ("Y", "Y"): (2*h**3/3, 0),
        ("V", "R"): (h**3-h, 0),
        ("Y", "R"): (V-2, 1),
    }
    for name, (f, m1) in profiles.items():
        result = Poly()
        for mode in ("V", "Y"):
            g, m2 = profiles[mode]
            H, k = primitives[mode, name]
            if k % 2 != (m1+m2) % 2:
                raise ValueError("Bad primitive parity")
            equal(dx(H, k)*V**(k//2), 2*f*g*V**((m1+m2)//2), "sign derivative")
            if not k:
                equal(H.sub(h=1)+H.sub(h=-1), 0, "sign boundary")
            result += Q(3, 2)*g*H*V**((m2+k)//2)
        equal(result, -dx(f, m1), "B applied to "+name)
    total = h*h*V+V**2
    equal(6*dx(V)-4*Q(3, 2)*dx(total), 0, "commutator")
    equal(-3*dx(V), 6*h*V, "quadratic force")
    q, p = Poly("q"), Poly("p")
    cubic = q*q*p + p**3/6
    equal(p*cubic.diff("q")-4*q*cubic.diff("p"), -4*q**3, "threshold correction")
    equal(-2*(h*R**3).sub(h=1)+2*(h*R**3).sub(h=-1), -4, "cubic boundary")
    print("PASS | sign kernel on V, Y, R, commutator, quadratic force and cubic correction")


if __name__ == "__main__":
    core()
    spectral()
    radiation()
    nonlinear()
    velocity()
    print("All exact algebra checks passed. Four invalid controls failed as required.")
    print("Analytic estimates and the general asymptotic stability question are outside this check.")
