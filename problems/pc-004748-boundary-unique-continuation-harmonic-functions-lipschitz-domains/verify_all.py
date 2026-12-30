"""Finite exact audits of proof.md. No files, floating point, network or subprocesses.

Identities over polynomial rings are tested coefficient by coefficient.
Parameterized inequalities use rational bounds and explicit square identities.
Discrete examples are additional regression checks, not PDE discretizations.
"""
from fractions import Fraction as Q


class Failure(Exception):
    pass


def require(ok, why):
    if not ok:
        raise Failure(why)


class Poly:
    """Rational polynomials. Monomials are sorted tuples with repetition."""
    def __init__(self, value=0):
        if isinstance(value, dict):
            self.c = {m: Q(v) for m, v in value.items() if v}
        elif isinstance(value, str):
            self.c = {(value,): Q(1)}
        else:
            self.c = {(): Q(value)} if value else {}

    def __add__(self, other):
        c = self.c.copy()
        for m, v in poly(other).c.items():
            c[m] = c.get(m, 0) + v
        return Poly(c)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -v for m, v in self.c.items()})

    def __sub__(self, other):
        return self + (-poly(other))

    def __rsub__(self, other):
        return poly(other) - self

    def __mul__(self, other):
        c = {}
        for m, v in self.c.items():
            for n, w in poly(other).c.items():
                mn = tuple(sorted(m+n))
                c[mn] = c.get(mn, 0) + v*w
        return Poly(c)

    __rmul__ = __mul__

    def __pow__(self, n):
        if type(n) is not int or n < 0:
            raise ValueError("power")
        r = Poly(1)
        for _ in range(n):
            r = r*self
        return r

    def derivative(self, symbol):
        c = {}
        for m, v in self.c.items():
            if symbol in m:
                i = m.index(symbol)
                c[m[:i]+m[i+1:]] = v*m.count(symbol)
        return Poly(c)


def poly(x):
    return x if isinstance(x, Poly) else Poly(x)


def same(x, y, label):
    require(not (poly(x)-y).c, label)


def symbols(names):
    return tuple(Poly(name) for name in names.split())


def cylinder(drift=2, kelvin=1):
    # t = -log r. Strip off exp(a*t) from r^2 Delta, then conjugate.
    a, L, u, ut, utt, angular, chi, ct, ctt, n = symbols(
        "a L u ut utt angular chi ct ctt n")
    euclidean = utt+2*a*ut+a**2*u-2*a*(ut+a*u)+angular
    base = -utt-angular+a**2*u
    same(euclidean, -base, "radial conjugation")
    w = chi*u
    dw = ct*u+chi*ut
    ddw = ctt*u+2*ct*ut+chi*utt
    conj = -(ddw+2*L*dw+L**2*w)+drift*L*(dw+L*w)
    conj += (a**2-L**2)*w-chi*angular
    same(conj, chi*base-ctt*u-2*ct*ut, "cutoff commutator")
    # Euler symbol of the Laplacian at degree n and its inverted degree.
    inverted = -n-kelvin*2*a
    same(inverted*(inverted+2*a), n*(n+2*a), "Kelvin indicial symmetry")


def resolvent(shift=Q(1, 2)):
    mu, L, t = symbols("mu L tau")
    energy = mu**2+L**2+t**2
    mod2 = (mu**2+t**2-L**2)**2+4*L**2*t**2
    gap2 = (mu-L)**2+t**2
    same(mod2, gap2*((mu+L)**2+t**2), "spectral factorization")
    same(mod2-Q(1, 4)*energy,
         (gap2-Q(1, 4))*energy+2*mu*L*gap2, "gap decomposition")
    require(0 <= shift <= 1 and min(shift, 1-shift) >= Q(1, 2),
            "half-integer gap")
    # Off the 4*lambda^2 region this controls 3/5 of the energy.
    same(5*(mu**2+t**2-L**2)-3*energy,
         2*(mu**2+t**2-4*L**2), "far spectrum")


def latitude(potential=1, step=1):
    # T = tan s, D T = 1+T^2. d/ds on polynomial test jets.
    a, l, T, y, dy, ddy, z = symbols("a l T y dy ddy z")
    beta = l+a
    sec2 = 1+T**2

    def diff(p):
        return (p.derivative("T")*sec2+p.derivative("y")*dy
                +p.derivative("dy")*ddy)

    def H(b):
        return -ddy+potential*b*(b-1)*sec2*y

    # phi = cos^{-a} y, after division by cos^{-a}
    yp = dy+a*T*y
    angular = -(diff(yp)+a*T*yp)+2*a*T*yp+l*(l+2*a-1)*sec2*y+a**2*y
    same(angular, H(beta), "latitude potential")
    A = dy+beta*T*y
    B = -dy+beta*T*y
    same(-diff(A)+beta*T*A, H(beta)-beta**2*y, "lower factorization")
    same(diff(B)+beta*T*B, H(beta+step)-beta**2*y, "raised degree")
    # Equator, y=1, y''=beta(beta-1)-z^2.
    same(beta*(beta-1)-z**2+beta, beta**2-z**2, "normal derivative")


def spectral_product(middle=1):
    b, z = symbols("b z")

    def D(beta):
        return beta**2-z**2

    x = b+middle
    # Cleared denominators in the two-step product. Works also for complex z.
    same(D(b)*D(b+2), ((x-z)**2-1)*((x+z)**2-1), "paired spectral product")
    same(D(x)**2, (x-z)**2*(x+z)**2, "product denominator")
    # For a progression spaced by 2 on either side of zero, the first
    # distance is >= 1/4. Later terms are bounded by (2j)^(-2).
    # Sum_{j>=1} j^-2 <= 1 + integral_1^infty x^-2 dx = 2.
    require(4*(Q(1, 4)**-2+Q(2, 4)) == 66, "sum bound")
    # Independent regression on full rational products with imaginary part.
    samples = 0
    for d in (3, 4, 9, 16):
        a = Q(d-2, 2)
        for k in (1, 6, 17):
            L = a+k+Q(1, 2)
            for h in (Q(-1, 4), Q(0), Q(1, 4)):
                re = L+h
                for im in (Q(0), Q(1, 8), Q(11, 3)):
                    for first in (0, 1):
                        b = first+a
                        total = Q(0)
                        prod = Q(1)
                        telescope = Q(1)

                        def abs_D_sq(v):
                            return ((v-re)**2+im**2)*((v+re)**2+im**2)

                        while b-a < 4*(L+a+1):
                            for sign in (-1, 1):
                                u = b+1+sign*re
                                den = u*u+im*im
                                require(den >= Q(1, 16), "detuned progression")
                                total += 1/den
                                num = (u*u-im*im-1)**2+4*u*u*im*im
                                prod *= num/(den**2)
                            telescope *= abs_D_sq(b)*abs_D_sq(b+2)/abs_D_sq(b+1)**2
                            b += 2
                        require(prod == telescope and total <= 66, "product audit")
                        samples += 1
    require(samples == 216, "progression count")


def four_dimensional_modes(sign=-1):
    # In d=4 start with cos(z*s) + sin(z*s), for z=2n+3/2.
    # Its value is zero at pi/2. Apply the differential operators directly
    # to pairs of polynomials in tan(s) and compare equatorial derivatives
    # with the independent scalar recurrence for the normal derivative.
    def raise_component(p, beta):
        out = [Q(0)]*(len(p)+1)
        for j, v in enumerate(p):
            if j:
                out[j-1] += j*v
            out[j+1] += (j+beta)*v
        return out

    for n in range(1, 11):
        z = 2*n+Q(3, 2)
        c, s = [Q(1)], [Q(1)]
        predicted = sign*z
        for degree in range(21):
            derivative = (c[1] if degree else 0)+z*s[0]
            require(c[0] != 0 and -derivative/c[0] == predicted,
                    "explicit regular profiles")
            beta = degree+1
            c_new = raise_component(c, beta)
            s_new = raise_component(s, beta)
            for j in range(len(c)):
                c_new[j] += z*s[j]
                s_new[j] -= z*c[j]
            c, s = c_new, s_new
            predicted = (beta**2-z**2)/predicted


def absorption(cost=1, qmax=Q(1, 16)):
    # q=M*lambda*delta. The weak bound for D enters with weight 1/lambda.
    L, M, delta, u, v, X, Y, h = symbols("L M delta u v X Y h")
    # L=lam. Set delta=h^2 when checking the first Young square.
    same(X**2*Q(1, 4)+M**2*h**2*u**2-M*h*u*X,
         (Q(1, 2)*X-M*h*u)**2, "Young X")
    same(Y**2*Q(1, 4)+cost*M**2*L**2*delta**2*v**2-L*M*delta*v*Y,
         (Q(1, 2)*Y-M*L*delta*v)**2, "Young Y after multiplying by lambda")
    q = M*L*delta
    # Loss relative to q^2 + 2q, after multiplying by L.
    exact = L*M*L**2*delta**2+(L-1)*M*L*delta+M*L**2*delta
    same(L*(q**2+2*q)-exact, L*M*(M-1)*L**2*delta**2+q, "lower bound loss")
    require(0 < qmax and Q(3, 4)-qmax**2-2*qmax > Q(1, 2)
            and Q(3, 4)-qmax > Q(1, 2), "strip absorption margin")


def moments(elasticity=Q(1, 10), split=3):
    # alpha=RL'/L. A=R/L has elasticity 1-alpha.
    alpha, n, A, c = symbols("alpha n A c")
    same((1-alpha)*A+alpha*A, A, "growth derivative")
    same(n-c*(1-alpha)*A, (n-c*A)+c*alpha*A, "maximizing radius")
    require(0 < elasticity < Q(1, 2), "weighted integrability")
    tail = (1-elasticity)/elasticity
    require(tail > split+1 and split+1 >= 4, "layer versus frequency split")
    # Model log-convex sequence for the Taylor ratio inequality.
    values = [1]
    for j in range(1, 31):
        values.append(values[-1]*j*(1+j.bit_length()))
    for q in range(1, len(values)):
        for j in range(q):
            for i in range(1, q-j+1):
                require(values[j+i]*values[q-1]**i <= values[j]*values[q]**i,
                        "Taylor ratio")


def graph(threshold=4, smooth=2):
    # Section 6.1, p=m/2, p'=m/(m-2), m=3+u, u>=0.
    u = Poly("u")
    m = 3+u
    p = Q(1, 2)*m
    same(2*p, m, "critical power")
    same((2-m)*m, -m*(m-2), "kernel endpoint after clearing m-2")
    same(2+(m-2), m, "log powers after clearing m")
    same(m-p, p, "bump Hessian scaling")
    # Need both the mollification error and the heavy tail O(r^2).
    require(smooth >= 2, "smoothing error")
    exponent = m+threshold*(p-1)*Q(1, 2)-smooth*(m-2)
    require(all(v >= 0 for v in (exponent-2).c.values()), "heavy tail exponent")
    # The extra log log in (23) is compatible with (1).
    # t=log R >= 32 gives (1+1/log t)/t <= 2/32.
    require(Q(2, 32) <= Q(1, 10), "logarithmic elasticity")
    # Verify the support geometry in section 7 using positive barycentric
    # weights. The points span all dimensions by opposite pairs and apex.
    for dim in (2, 3, 4, 7, 13):
        for height in (1, 50, 300):
            apex = Q(height, height+1)
            side = Q(1, 2*dim*(height+1))
            require(min(side, apex) > 0 and apex+2*dim*side == 1
                    and apex-height*2*dim*side == 0, "peak hull")


def kernels(weight=1, jump=2):
    # Exponentials represented by (coefficient, exponent as a polynomial).
    # Combine identical exponents and compare measures after clearing 2k.
    t, s, k = symbols("t s k")
    decay, grown = -k*(s-t), k*(s-t)
    subtracted = -k*t+weight*k*s
    left = -k*(t-s)
    same(left, subtracted, "past source cancellation")
    same(subtracted, grown, "future exponential")
    # For s>t we get exp(decay)-exp(grown), i.e. -2 sinh(k(s-t)).
    same(decay, -grown, "future kernel sign")
    same(left.derivative("t")**2, k**2, "left homogeneous equation")
    same(decay.derivative("t")**2, k**2, "right homogeneous equation")
    same(decay.derivative("t")-left.derivative("t"), jump*k, "Green jump")
    # Independent exact Laurent samples with E=exp(k) as a formal base.
    for E in (Q(3, 2), Q(2), Q(7)):
        for height in range(-2, 6):
            for source in range(-5, 8):
                r = source-height
                lhs = E**(-abs(r))-E**r
                rhs = 0 if r <= 0 else E**(-r)-E**r
                require(lhs == rhs, "kernel samples")


def balls(middle=Q(5, 8), outer=Q(7, 8)):
    inner = Q(1, 4)
    require(0 < inner < middle < outer < 1, "three-ball radii")
    require(Q(1, 2)+inner/2 <= middle, "backward containment")
    require((outer/middle)**4 > outer/inner, "logarithmic interpolation weight")
    require(2**4*Q(1, 4) > 1, "backward amplification")


def main():
    checks = (
        ("cylinder conjugation, cutoff and Kelvin symmetry", cylinder),
        ("resolvent symbol, gap and far spectrum", resolvent),
        ("latitude conjugation and both first-order factors", latitude),
        ("two-step spectral identity and 216 rational progressions", spectral_product),
        ("210 explicit hemisphere profiles in dimension four", four_dimensional_modes),
        ("strip absorption, both squares and coefficient margins", absorption),
        ("growth exponents and Taylor ratios", moments),
        ("transformed Green kernel, jump and two-sided cancellation", kernels),
        ("three-ball containment and iteration gain", balls),
        ("graph potential exponents and peak geometry", graph),
    )
    for name, check in checks:
        check()
        print("PASS  " + name)
    # Change input coefficients of the same checks. Only the expected
    # failed invariant is counted. Unexpected exceptions are fatal.
    mutants = (
        ("reversed cylinder drift", cylinder, {"drift": -2}, "cutoff commutator"),
        ("wrong Kelvin power", cylinder, {"kelvin": -1}, "Kelvin indicial symmetry"),
        ("resonant weight", resolvent, {"shift": 0}, "half-integer gap"),
        ("flipped angular potential", latitude, {"potential": -1}, "latitude potential"),
        ("degree skips one mode", latitude, {"step": 2}, "raised degree"),
        ("shifted pairing", spectral_product, {"middle": 2}, "paired spectral product"),
        ("reversed normal derivative", four_dimensional_modes, {"sign": 1},
         "explicit regular profiles"),
        ("halved forcing cost", absorption, {"cost": Q(1, 2)},
         "Young Y after multiplying by lambda"),
        ("oversized strip", absorption, {"qmax": Q(1, 4)}, "strip absorption margin"),
        ("excessive frequency cutoff", moments, {"split": 9}, "layer versus frequency split"),
        ("wrong moment sign", kernels, {"weight": -1}, "past source cancellation"),
        ("incorrect fundamental solution", kernels, {"jump": 1}, "Green jump"),
        ("undersized middle ball", balls, {"middle": Q(3, 5)}, "backward containment"),
        ("insufficient interpolation", balls, {"outer": Q(3, 4)},
         "logarithmic interpolation weight"),
        ("lower truncation threshold", graph, {"threshold": 3}, "heavy tail exponent"),
        ("excessive smoothing", graph, {"smooth": 1}, "smoothing error"),
    )
    for name, check, change, expected in mutants:
        try:
            check(**change)
        except Failure as err:
            if str(err) != expected:
                raise
            print("REJECT  " + name + " [" + expected + "]")
        else:
            raise Failure("mutant accepted: " + name)
    print("OK  %d audit groups, %d/%d mutations rejected" %
          (len(checks), len(mutants), len(mutants)))
    print("Scope: exact algebra and inequalities only. The PDE proof requires review.")


if __name__ == "__main__":
    main()
