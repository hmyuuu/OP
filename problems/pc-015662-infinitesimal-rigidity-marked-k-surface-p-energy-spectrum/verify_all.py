"""Exact supplementary algebra for PC-15662. Only the Python standard library.

Sparse polynomials over Q, with Laurent inverses for monomials. No sampling,
external data, network access, symbolic algebra package, or floating point.
Geometric and analytic arguments are in proof.md.
"""
from fractions import Fraction as Q


def scalar(value):
    return value if isinstance(value, Poly) else Poly({(): Q(value)})


class Poly:
    def __init__(self, terms):
        self.d = {m: Q(v) for m, v in terms.items() if v}

    def __add__(self, other):
        out = self.d.copy()
        for m, v in scalar(other).d.items():
            out[m] = out.get(m, 0) + v
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -v for m, v in self.d.items()})

    def __sub__(self, other):
        return self + (-scalar(other))

    def __rsub__(self, other):
        return scalar(other) + (-self)

    def __mul__(self, other):
        out = {}
        other = scalar(other)
        for m, a in self.d.items():
            for n, b in other.d.items():
                e = dict(m)
                for name, j in n:
                    e[name] = e.get(name, 0) + j
                key = tuple(sorted((i, j) for i, j in e.items() if j))
                out[key] = out.get(key, 0) + a * b
        return Poly(out)

    __rmul__ = __mul__

    def __pow__(self, n):
        if n < 0:
            if len(self.d) != 1:
                raise ValueError('inverse requires one monomial')
            (m, a), = self.d.items()
            return Poly({tuple((i, j*n) for i, j in m): a**n})
        out = scalar(1)
        for _ in range(n):
            out = out * self
        return out

    def __truediv__(self, other):
        return self * scalar(other)**(-1)

    def __rtruediv__(self, other):
        return scalar(other) * self**(-1)

    def coeff(self, **powers):
        out = {}
        for m, a in self.d.items():
            e = dict(m)
            if all(e.get(i, 0) == j for i, j in powers.items()):
                key = tuple((i, j) for i, j in m if i not in powers)
                out[key] = a
        return Poly(out)

    def deriv(self, name):
        out = {}
        for m, a in self.d.items():
            e = dict(m)
            if name in e:
                j = e[name]
                e[name] -= 1
                out[tuple((i, k) for i, k in e.items() if k)] = j*a
        return Poly(out)


def syms(names):
    return tuple(Poly({((i, 1),): 1}) for i in names.split())


class IdentityFailure(Exception):
    pass


def equal(a, b):
    residual = scalar(a) - scalar(b)
    if residual.d:
        raise IdentityFailure(f'{len(residual.d)} nonzero coefficients')


def nonzero(a):
    if not scalar(a).d:
        raise IdentityFailure('expected a nonzero polynomial')


s, = syms('s')
c = 1 - s*s
k = s*s


def shape(fault):
    # Principal frame, eigenvalues l and k/l.
    l, v, f, n = syms('l v f n')
    m = k/l
    H = (l+m)/2
    equal((l-H)**2+(m-H)**2, 2*(H*H-k))
    metric_det = m*(n-l*f) + l*(n-m*f)
    equal(metric_det, 2*H*n-2*k*f)
    normal_det = m*(1-l*l) + l*(1-m*m)
    equal(normal_det, 2*H*(1+k if fault else c))
    dH = (n-l*f + n-m*f + (2-l*l-m*m)*v)/2
    equal(dH, n-H*f+(1+k-2*H**2)*v)


def cancellation(fault):
    H, v, f, n = syms('H v f n')
    dH = n-H*f+(1+k-2*H**2)*v
    area = 2*f + 2*H*v
    constraint = H*n+c*H*v-k*f
    exact = dH + (H-s)*area - constraint/s
    equal(exact, (H-s)*(f-n/s-(1-k if fault else 1+k)*v/s))
    # Arbitrary p, formal Taylor coefficients at H=s.
    p, x = syms('p x')
    R = sum((p*(p-1)*x**2/2, p*(p-1)*(p-2)*x**3/6))
    equal(R.coeff(x=0), 0)
    equal(R.deriv('x').coeff(x=0), 0)


def jacobi(fault):
    # y=1+z*A, A'=1/(1+z^2), A=arctan(z)+pi/2.
    z, A = syms('z A')
    D = 1+z*z
    y = 1+z*A
    dy_num = D*A+z
    ddy_num = D*(dy_num.deriv('z')+1)-dy_num*D.deriv('z')
    equal(ddy_num, 2)
    equal(ddy_num+2*z*dy_num, (3 if fault else 2)*D*y)
    # Inverse-z expansion on the negative side cancels the constant.
    r, = syms('r')
    tail = 1-sum((-1)**i*r**(2*i)/Q(2*i+1) for i in range(5))
    equal(tail.coeff(r=0), 0)
    equal(tail.coeff(r=2), Q(1, 3))


def barriers(fault):
    b, = syms('b')
    equal(2-b*b+b, (2-b)*(1+b))
    # (cosh r)^a: Delta_P / weight = 2a + a(a-1) tanh^2 r.
    a = Q(1, 2)
    if 2-2*a <= 0 or a*(a-1) >= 0:
        raise IdentityFailure('growing comparison')
    if a*((60 if fault else 95)-30) <= 30:
        raise IdentityFailure('disk boundary error beats area')


def graph_mean(fault):
    # Divergence numerator: vertical derivative of a^2-|grad w|^2/2
    # at FIXED graph jets, and horizontal divergence -Delta w.
    t, w, lap, norm = syms('t w lap norm')
    w0 = t*w
    a = 1+s*w0+w0**2/2
    ap = s+w0+s*w0**2/2
    inv2 = 1-2*s*w0+(3*s*s-1)*w0**2
    numerator = 2*a*ap - t*lap + (s*t*t*norm if fault else 0)
    curvature = numerator*inv2/2
    target = s+c*w0-t*lap/2-s*c*w0**2+s*w0*t*lap
    for power in range(3):
        equal(curvature.coeff(t=power), target.coeff(t=power))


def mixed_height(fault):
    # Polarize the graph expansion and impose the Jacobi equations.
    x, y, j, l, W, DW, shear = syms('x y j l W DW shear')
    w = j*x+l*y+W*x*y
    lap = 2*c*(j*x+l*y)+DW*x*y
    H = s+c*w-lap/2-s*c*w*w+s*w*lap
    equal(2*H.coeff(x=1, y=1)-shear/s,
          2*c*W-DW+4*s*c*j*l-shear/s)
    # Drop fast terms in L W, including Delta(j*l).
    leading = (2 if fault else -2)*s*j*l
    equal(2*c*leading, -4*s*c*j*l)
    equal(2*c*j*l+2*c*l*j+2*(-2*c*j*l), 0)


def density(fault):
    # Exact mixed coefficient after dropping gradient pairings moved
    # by parts to fast terms and substituting the leading W.
    x, y, j, l, f, g, h, u = syms('x y j l f g h u')
    w = j*x+l*y-2*s*j*l*x*y
    a2 = 1+2*s*w+(1+s*s)*w*w
    grad2 = -4*c*j*l*x*y
    for energy in (False, True):
        B = s if energy else scalar(0)
        F, F1, F2 = f-B*g, g-B*h, h-B*u
        exact = a2*(F+F1*w+F2*w*w/2)+grad2*(F if fault else f)/2
        equal(exact.coeff(x=1, y=1), j*l*(F2+2*s*F1+2*c*(F-f)))


def laplace(fault):
    f, g, L, Df, Dg = syms('f g L Df Dg')
    h = -2*s*g-L*f-Df
    u = -2*c*g-2*s*h-L*g-Dg+(-2 if fault else 2)*s*Df
    F = f-s*g
    equal(h+2*s*g, -L*f-Df)
    equal(h-s*u+2*s*(g-s*h)+2*c*(F-f), -L*F-Df+s*Dg-2*s*s*Df)


def filter_roots(fault):
    sigma, x = syms('sigma x')
    d = x*x+x
    poly = (d-sigma*sigma)**2+ (1 if fault else -1)*sigma*sigma
    for sign in (-1, 1):
        m = -1+sign*sigma
        z = m*m+m
        equal((z-sigma*sigma)**2+(1 if fault else -1)*sigma*sigma, 0)
    # At sigma=0 the exponent -1 is a double root.
    at_zero = poly.coeff(sigma=0)
    for expr in (at_zero, at_zero.deriv('x')):
        equal(sum(a*(-1)**dict(m).get('x', 0) for m, a in expr.d.items()), 0)


def mass(fault):
    # C=coth L, A=cosh(sigma L), B=sinh(sigma L)/sigma.
    # All u derivatives in this test are multiplied by sinh L.
    C, A, B, q = syms('C A B q')
    lam = 1-q
    u, du = B, A-C*B
    ddu = -2*C*du-lam*u
    Dprime = -lam*du-(1-C*C)*du-C*ddu
    boundary = Dprime-2*q*du+(q-1)*(A-(0 if fault else 1))
    equal(boundary, lam+3*(C*C-1)*(A-C*B))
    # Limit formula at q=0 with A=1, B=L.
    threshold = boundary.coeff(q=0)
    equal(threshold.coeff(A=1)+threshold.coeff(A=0), 1+3*(C*C-1)*(1-C*B))


def mass_ode(fault):
    # E=lambda*A/cosh w, O=B/cosh w. A'=qB, B'=A.
    q, A, B, t, z = syms('q A B t z')
    lam = 1-q
    # t=tanh w, z=sech w.
    def dw(P):
        return (P.deriv('A')*q*B + P.deriv('B')*A
                + P.deriv('t')*(1-t*t)-P.deriv('z')*t*z)
    E, O = lam*A*z, B*z
    for M in (E, O):
        equal(dw(dw(M))+2*t*dw(M)+lam*M, 0)
    invariant = A*A-q*B*B
    equal(dw(invariant), 0)
    equal(E*dw(O)-O*dw(E), (1 if fault else lam)*z*z*invariant)
    nonzero((E*dw(O)-O*dw(E)).coeff(q=0))


def angular(fault):
    # Hyperbolic angular denominator with u=tanh(rho/2).
    # Constant Laurent coefficient of its reciprocal is
    # (1-u^2) sum_{j>=0} u^(2j)=1 for |u|<1.
    u, z = syms('u z')
    den = (1+u*u)+u*(z+1/z)
    equal(den, (1+u*z)*(1+u/z))
    equal((1+u*u)**2-(2*u)**2, (1-u*u)**2)
    N = 6
    series = sum(((-u*z)**j for j in range(N+1)), scalar(0))
    mirror = sum(((-u/z)**j for j in range(N+1)), scalar(0))
    equal((1+u*z)*series, 1-(-u*z)**(N+1))
    equal((1-u*u)*(series*mirror).coeff(z=0),
          1-u**(2*N+(1 if fault else 2)))


CHECKS = (
    ('determinant and trace variation', shape),
    ('integrated conformal cancellation', cancellation),
    ('one-line Jacobi solution and tail', jacobi),
    ('barrier margins and disk comparison', barriers),
    ('normal graph mean curvature jet', graph_mean),
    ('mixed height equation and slow term', mixed_height),
    ('area and energy density polarization', density),
    ('ambient Laplace substitution', laplace),
    ('radial filter roots and threshold', filter_roots),
    ('exact truncated radial mass', mass),
    ('mass ODE and Wronskian', mass_ode),
    ('angular kernel factorization', angular),
)

MUTATIONS = (
    'replace 1-k by 1+k in normal determinant',
    'replace 1+k by 1-k in the shear correction',
    'change Jacobi eigenvalue to 3',
    'shrink comparison disk to radius 60D',
    'insert spurious gradient square',
    'reverse mixed height sign',
    'use F instead of f in area gradient term',
    'reverse tangential Laplacian scaling derivative',
    'reverse sign of filter constant',
    'drop lower endpoint of radial integral',
    'omit lambda in Wronskian',
    'shift geometric-series remainder by one',
)


def main():
    print('PC-15662 | exact supplementary identities over Q')
    equal(len(CHECKS), len(MUTATIONS))
    for name, test in CHECKS:
        test(False)
        print('PASS  ' + name)
    rejected = 0
    for (_, test), defect in zip(CHECKS, MUTATIONS):
        try:
            test(True)
        except IdentityFailure:
            rejected += 1
            print('REJECT  ' + defect)
        else:
            raise RuntimeError('mutation survived: ' + defect)
    equal(rejected, len(CHECKS))
    print(f'{len(CHECKS)} checks passed | {rejected} defective controls rejected')
    print('Scope: algebra only. Geometric and analytic arguments require proof.md.')


if __name__ == '__main__':
    main()
