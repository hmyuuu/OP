"""PC-11340. Exact algebraic checks, without files, network, or worker threads."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import prod


# Sparse polynomial ring over Q[i]. An initial '!' in a sorted monomial is i.
class P:
    def __init__(self, x=0):
        if isinstance(x, dict):
            self.c = {k: v for k, v in x.items() if v}
        elif isinstance(x, str):
            self.c = {(x,): F(1)}
        elif isinstance(x, P):
            self.c = x.c
        else:
            self.c = {(): F(x)} if x else {}

    def __add__(self, other):
        d = self.c.copy()
        for m, a in P(other).c.items():
            d[m] = d.get(m, 0) + a
        return P(d)

    __radd__ = __add__

    def __neg__(self):
        return P({m: -a for m, a in self.c.items()})

    def __sub__(self, x):
        return self + (-P(x))

    def __rsub__(self, x):
        return P(x) + (-self)

    def __mul__(self, other):
        d = {}
        right = P(other).c
        for m, a in self.c.items():
            for n, b in right.items():
                k = tuple(sorted(m+n))
                v = a*b
                if k[:2] == ('!', '!'):
                    k, v = k[2:], -v
                d[k] = d.get(k, 0) + v
        return P(d)

    __rmul__ = __mul__

    def __pow__(self, n):
        if type(n) is not int or n < 0:
            raise ValueError("nonnegative integer required")
        return prod([self]*n, start=P(1))

    def bar(self):
        return P({m: -a if m[:1] == ('!',) else a for m, a in self.c.items()})

    def real(self):
        return P({m: a for m, a in self.c.items() if m[:1] != ('!',)})


I = P("!")
axes = range(3)
x, y, z = axes


def complex_symbol(s):
    return P(s+"r") + I*P(s+"i")


def dot(u, v):
    return sum((a*b for a, b in zip(u, v, strict=True)), P())


def cross(u, v):
    return [u[j]*v[k]-u[k]*v[j] for j, k in [(1, 2), (2, 0), (0, 1)]]


def pair(a, b):
    return (P(a)*P(b).bar()).real()


def sq(a):
    return pair(a, a)


def gram(t, l):
    return (sq(t), sq(l), pair(t, l))


def symbols(prefix):
    return tuple(P(prefix+str(j)) for j in axes)


def unit(i):
    return [P(int(j == i)) for j in axes]


def odd_double_factorial(n):
    return prod(range(n, 0, -2))


@lru_cache(maxsize=512)
def moment(powers):
    if any(n % 2 for n in powers):
        return F(0)
    return F(prod(odd_double_factorial(n-1) for n in powers),
             odd_double_factorial(1+sum(powers)))


def avg(f, prefix):
    names = tuple(prefix+str(j) for j in axes)
    d = {}
    for m, a in P(f).c.items():
        w = moment(tuple(m.count(name) for name in names))
        if w:
            rest = tuple(v for v in m if v not in names)
            d[rest] = d.get(rest, 0) + a*w
    return P(d)


class Mismatch(Exception):
    pass


def same(a, b, label):
    if isinstance(b, (list, tuple)):
        if len(a) != len(b):
            raise ValueError("incompatible check dimensions")
        for u, v in zip(a, b, strict=True):
            same(u, v, label)
    else:
        diff = P(a)-P(b)
        if diff.c:
            raise Mismatch(label)


def need(value, label):
    if not value:
        raise Mismatch(label)


def check_duals(fault=""):
    ell, d = symbols("ell"), symbols("ana")
    rho, u = P("rho"), P("time")
    # General real symmetric spatial density, arbitrary dipole and scalar.
    A = [[P("a"+str(min(i, j))+str(max(i, j))) for j in axes] for i in axes]
    tr = sum(A[j][j] for j in axes)
    density = tr - (1-rho)*dot(ell, [dot(row, ell) for row in A])
    density += rho*u + dot(ell, symbols("dip"))
    same(avg(density, "ell"), (2+rho)*tr*F(1, 3)+rho*u, "monopole")
    a = -7 if fault == "lepton" else F(-15, 2)
    for i, j in product(axes, repeat=2):
        delta = int(i == j)
        rec = avg(a*(ell[i]*ell[j]-F(delta, 3))*density, "ell")
        same(rec, (1-rho)*(A[i][j]-tr*F(delta, 3)), "lepton quadrupole")
    # Reconstruct any quadratic analyzer dependence, with a free target vector.
    v = symbols("v")
    w = F(15, 2)*dot(d, v)**2 - (1 if fault == "analyzer" else F(3, 2))*dot(v, v)
    same(avg(w*dot(d, [dot(row, d) for row in A]), "ana"),
         dot(v, [dot(row, v) for row in A]), "analyzer inversion")


def mm(A, B):
    return [[dot(row, col) for col in zip(*B, strict=True)] for row in A]


def check_spin(fault=""):
    # Upper/lower Dirac spinors boosted by the same infinitesimal residual
    # momentum. Extract the part linear in that momentum with the Dirac current.
    one = [[1, 0], [0, 1]]
    sigma = [[[0, 1], [1, 0]], [[0, -I], [I, 0]], [[1, 0], [0, -1]]]
    def blocks(A, B, C, D):
        return [a+b for a, b in zip(A+C, B+D, strict=True)]
    zero = [[0, 0], [0, 0]]
    alpha = [blocks(zero, a, a, zero) for a in sigma]
    gamma5 = blocks(zero, one, one, zero)
    axial = [mm(a, gamma5) for a in alpha]
    b, c, E = P("b"), P("c"), P("E")
    s, d = complex_symbol("s"), complex_symbol("d")
    # n=z by covariance. M is the coefficient of the Pauli matrix on light spin.
    diag = [s-d, s-d, s+2*d]
    singlet = [[0, 1], [-1, 0]]  # omit sqrt(2) in both bra and ket
    triplet = [mm(a, singlet) for a in sigma]
    def project(A, B, bra):
        ket = mm(mm(A, singlet), [list(q) for q in zip(*B, strict=True)])
        return F(1, 2)*sum(P(bra[h][j]).bar()*ket[h][j]
                          for h, j in product(range(2), repeat=2))
    def upper(A):
        return [row[:2] for row in A[:2]]
    def linear(A, j):
        left = upper(mm(alpha[j], A))
        right = upper(mm(A, alpha[j]))
        return [[c*left[k][l]+b*right[k][l] for l in range(2)] for k in range(2)]
    def insertion(A, bra):
        return -E*sum(diag[j]*project(linear(A, j), sigma[j], bra) for j in axes)
    e = symbols("e")
    X = [diag[i]*e[i] for i in axes]
    # The time component of the static vector current is the identity.
    for k, bra in enumerate([singlet]+triplet):
        lead = sum(X[j]*project(one, sigma[j], bra) for j in axes)
        same(lead, 0 if k == 0 else -X[k-1], "time slope spin")
    for i in axes:
        for a in [singlet]+triplet:
            lead = -sum(X[j]*project(upper(axial[i]), sigma[j], a) for j in axes)
            if a is singlet:
                same(lead, X[i], "D slope spin")
            else:
                idx = next(k for k in axes if triplet[k] is a)
                same(lead, I*cross(X, unit(idx))[i], "Dstar slope spin")
        for k in axes:
            Dfactor = 1 if fault == "charm" else 2
            Sfactor = 1 if fault == "bottom" else 3
            expect = E*((Sfactor*b-c)*s + Dfactor*c*(diag[i]-s))
            same(insertion(alpha[i], triplet[k]), int(i == k)*expect, "spin matching")
    same(-insertion(gamma5, singlet), -3*E*(b+c)*s, "time matching")


def convert(triple):
    # (TT, LL, TL) -> (SS, DD, SD) via inverse congruence
    t, l, a = triple
    return tuple(F(1, 9)*v for v in (4*t+l+4*a, t+l-2*a, -2*t+l+a))


def check_shell(fault=""):
    s, d, p, c, vs, vd = [complex_symbol(t) for t in ("s", "d", "p", "C", "Vs", "Vd")]
    r = P("r")
    e = symbols("e")
    ex, ey, ez = e
    t, l = s-d, s+2*d
    X = [r*t*ex, r*t*ey, r*l*ez]
    H = [X[0], X[1], X[2]+p]
    def star(v):
        slope = cross(X, v)
        odd = cross(unit(z), v)
        return [(vs+(-1, -1, 2)[i]*vd)*v[i]+c*odd[i]+I*slope[i] for i in axes]
    hx, hy, hz = [star(unit(i)) for i in axes]
    hmix = star([1, 0, 1])  # factor 2 in R absorbed into norm squared
    def diff(h, i, j):
        return sq(h[i])-sq(h[j])
    def off(h):
        return pair(h[x], h[z])
    def slope_moments(a, b, g):
        return [F(15, 4)*avg((ex**2-ey**2)*a, "e"),
                F(15, 2)*avg((ez**2-ex**2)*b, "e"),
                15*avg(ex*ez*g, "e")]
    # Keep a factor of r^2 in every numerator. P need not support division.
    pi = slope_moments(diff(H, x, y), diff(H, z, y), off(H))
    st = slope_moments(diff(hz, y, x), diff(hx, y, z),
                       off(hy) if fault == "interference" else -off(hy))
    for a in (pi, st):
        same(a, [r**2*v for v in gram(t, l)], "slope moments")
        same(convert(a), [r**2*v for v in gram(s, d)], "slope congruence")
    parts = [diff(hx, x, z), diff(hz, z, x), off(hmix)]
    raw = convert([avg(a, "e") for a in parts])
    same(raw, (sq(vs)-F(1, 3)*r**2*sq(t), sq(vd), pair(vs, vd)), "unweighted bias")
    w = F(9, 4)-F(15, 4)*ey**2
    if fault == "weight":
        w = P(1)
    if fault == "axis":
        w = F(9, 4)-F(15, 4)*ex**2
    same(avg(w, "e"), 1, "weight mean")
    corrected = convert([avg(w*a, "e") for a in parts])
    same(corrected, gram(vs, vd), "shell cancellation")
    # Norm factors in the leading even/odd error bounds.
    same(avg((ex**2-ey**2)**2, "e"), F(4, 15), "fourth moment")
    same(avg(w*w, "e"), F(9, 4), "weight variance")


def check_waves(fault=""):
    # Arbitrary recoil vector u. Integrate over the actual pion sphere n.
    n = symbols("n")
    u = symbols("u")
    u2 = dot(u, u)
    Q = [[3*n[i]*n[j]-int(i == j) for j in axes] for i in axes]
    Qu = [dot(row, u) for row in Q]
    for i, j in product(axes, repeat=2):
        same(avg(Q[i][j], "n"), 0, "S-D orthogonality")
        same(avg(dot(Q[i], Q[j]), "n"), 2*int(i == j), "D basis norm")
    same(avg(dot(Qu, Qu), "n"), 2*u2, "D pi D intensity")
    s, d = complex_symbol("s"), complex_symbol("d")
    ks, kd = P("Ks"), P("Kd")
    def norm(M):
        return avg(sum(sq(M[i][j]) for i, j in product(axes, repeat=2)), "n")
    def matrix(vec, a, norm_term):
        return [[a*(norm_term[i][j]+I*cross(vec, unit(j))[i])
                 for j in axes] for i in axes]
    S = matrix(u, s, [[ks*int(i == j) for j in axes] for i in axes])
    D = matrix(Qu, d, [[kd*Q[i][j] for j in axes] for i in axes])
    same(norm(S), (3*ks**2+2*u2)*sq(s), "star S intensity")
    same(norm(D), (6*kd**2+4*u2)*sq(d), "star D intensity")
    same(norm([[S[i][j]+D[i][j] for j in axes] for i in axes]),
         norm(S)+norm(D), "star wave orthogonality")
    # Project onto Q_{aj} in analyzer index a, leaving current index i.
    factor = F(1, 3) if fault == "J1" else F(1, 2)
    coef = [[factor*avg(dot(D[i], Q[j]), "n") for j in axes] for i in axes]
    D1 = mm(coef, Q)
    D2 = [[D[i][j]-D1[i][j] for j in axes] for i in axes]
    for i, j in product(axes, repeat=2):
        same(avg(dot(D2[i], Q[j]), "n"), 0, "J1 projector")
    same(norm(D1), (6*kd**2+u2)*sq(d), "J1 D intensity")
    same(norm(D2), 3*u2*sq(d), "J2 D intensity")


def check_time(fault=""):
    n, u = symbols("n"), symbols("u")
    Qu = [3*t*dot(n, u)-v for t, v in zip(n, u, strict=True)]
    s, d = complex_symbol("s"), complex_symbol("d")
    time = [-s*u[i]-d*Qu[i] for i in axes]
    same(avg(sum(sq(a) for a in time), "n"),
         dot(u, u)*(sq(s)+2*sq(d)), "time waves")
    # Contract spatial and time powers with independent lepton weights.
    r, ks, kd, charge, fp, fs = (P(nm) for nm in ("r", "ks", "kd", "q", "fp", "fs"))
    pi_s = (r**2 + fp*charge**2)*sq(s)
    pi_d = 2*r**2*sq(d)
    star_s = (3*ks**2+2*r**2+fs*r**2)*sq(s)
    star_d = (6*kd**2+4*r**2+2*fs*r**2)*sq(d)
    num = r**2*(3*ks**2+(2+fs)*r**2)
    extra = 0 if fault == "charge" else fp*charge**2
    den = (r**2+extra)*(3*kd**2+(2+fs)*r**2)
    same(star_s*pi_d*den, star_d*pi_s*num, "massive ratio")
    same(den-num, 3*r**2*(kd**2-ks**2)+fp*charge**2*(3*kd**2+(2+fs)*r**2),
         "massive ordering")


def check_bounds(fault=""):
    # Check the algebra of the componentwise envelope after even averaging.
    p, b, c, L, r = (P(s) for s in ("p", "b", "c", "L", "r"))
    delta = 2*p*c + r**2*c**2 + 2*L*b + b**2
    if fault == "curvature":
        delta -= 2*p*c
    plus = p+r**2*c+r*(L+b)
    minus = p+r**2*c-r*(L+b)
    same(F(1, 2)*(plus**2+minus**2) - p**2-r**2*L**2, r**2*delta,
         "even-odd envelope")
    # Squared norm of recoil weights gives Cauchy-Schwarz bounds.
    a, b, c = symbols("e")
    for weight, mult, sqbound in [
        (F(15, 4)*(a*a-b*b), 2, 15),
        (F(15, 2)*(c*c-a*a), 2, 60),
        (15*a*c, 1, 15),
        (F(9, 4)-F(15, 4)*b*b, 2, 9),
    ]:
        same(avg((mult*weight)**2, "e"), sqbound, "norm of dual")
    # Factor tree kernel difference into nonnegative factors.
    B, C, E = P("B"), P("C"), P("E")
    Ks, Kd = (3*B-C)*E, 2*C*E
    same(3*(Kd**2-Ks**2), 9*E**2*(C-B)*(C+3*B), "kernel ordering")
    # Synthetic example, all inputs exact, energies in GeV.
    b, c, energy, recoil = F(1, 10), F(1, 3), F(1, 2), F(1, 10)
    ks, kd = (3*b-c)*energy, 2*c*energy
    ratio = (3*ks**2+2*recoil**2)/(3*kd**2+2*recoil**2)
    same(ratio, F(25, 424), "matched example")
    # Fixed S/D intensities in a Dpi bin can correspond to different star
    # ratios depending on the E,r support. Compare compensated vs raw ratio.
    points = [(energy, F(1, 1000), 1, 0), (F(2, 5), recoil, 0, 1)]
    S = sum(s*(2+3*((3*b-c)*e/r)**2) for e, r, s, d in points)
    D = sum(d*(2+3*(2*c*e/r)**2) for e, r, s, d in points)
    need(S > D, "raw bin counterexample")
    same(S/D, F(179, 5), "two-cell ratio")


def check_products():
    # HFLAV 2023, Table 37, rescaled entries, in percentage points.
    lo, stat1, sys1 = map(F, ("0.054", "0.022", "0.005"))
    hi, stat2, sys2 = map(F, ("0.308", "0.040", "0.047"))
    right = lo + 2*(stat1 + sys1)
    left = hi - 2*(stat2 + sys2)
    same([right, left, (left-right)/2],
         [F("0.108"), F("0.134"), F("0.013")], "product intervals")


def check_ambiguity(fault=""):
    # Exact finite-recoil intensity identity under conjugating a common zero.
    a, r, z0 = P("a"), P("r"), P("z0")
    p, f, g = (complex_symbol(k) for k in ("p", "f", "g"))
    A = [p+r*f*z0, r*g, complex_symbol("time")]
    U, V = 1+I*a*r*z0, 1-I*a*r*z0
    if fault == "phase":
        V = 1-2*I*a*r*z0
    for i, j in product(axes, repeat=2):
        same(U*A[i]*(U*A[j]).bar(), V*A[i]*(V*A[j]).bar(), "common zero")
    # n=z, seed i*r*e + n. The two first-order even pieces are i*r*
    # ((1 +/- 1/3)e +/- Qe/3), with unequal S-wave powers.
    same([sq(I*(1+F(k, 3))) for k in (1, -1)], [F(16, 9), F(4, 9)], "ambiguity")
    # Fixed eigenvalues under real rotations. Use a rational parametrization.
    a, b, c, h = (P(k) for k in ("a", "b", "c", "h"))
    R = [[1-h*h, -2*h], [2*h, 1-h*h]]
    G = [[a, b], [b, c]]
    T = mm(mm(R, G), [list(row) for row in zip(*R, strict=True)])
    same(T[0][0]+T[1][1], (1+h*h)**2*(a+c), "rotation trace")
    same(T[0][0]*T[1][1]-T[0][1]**2, (1+h*h)**4*(a*c-b*b), "rotation determinant")


def main():
    print("PC-11340 | exact coefficient checks over Q[i] and rational sphere moments")
    for fn, title in [
        (check_duals, "lepton and D* angular inverses, including massive-lepton scalar"),
        (check_spin, "Dirac and spin-singlet contractions for slopes and derivative currents"),
        (check_shell, "both slope matrices, unweighted bias and corrected shell matrix"),
        (check_waves, "four spatial powers and J=1,2 decomposition of the D* pi D wave"),
        (check_time, "time powers and massive-lepton double ratio"),
        (check_bounds, "error envelope, weight norms and tree kernel ordering"),
        (check_ambiguity, "common-zero ambiguity and constant rotation invariants"),
        (check_products, "Table 37 arithmetic: extra allowance 0.013 percentage points each"),
    ]:
        fn()
        print("PASS", title)
    print("SYNTHETIC matched double ratio 25/424, raw two-cell ratio 179/5")
    controls = [
        (check_duals, "lepton", "lepton quadrupole"),
        (check_duals, "analyzer", "analyzer inversion"),
        (check_spin, "bottom", "spin matching"),
        (check_spin, "charm", "spin matching"),
        (check_shell, "interference", "slope moments"),
        (check_shell, "weight", "shell cancellation"),
        (check_shell, "axis", "shell cancellation"),
        (check_waves, "J1", "J1 projector"),
        (check_time, "charge", "massive ratio"),
        (check_bounds, "curvature", "even-odd envelope"),
        (check_ambiguity, "phase", "common zero"),
    ]
    for fn, name, label in controls:
        try:
            fn(name)
        except Mismatch as error:
            if str(error) != label:
                raise
            print("REJECT", name, "-", label)
        else:
            raise RuntimeError("undetected mutation: "+name)
    print("PASS all positive groups and", len(controls), "negative controls")
    print("Scope: algebra only. No fit, QCD data, or physical remainder estimate.")


if __name__ == "__main__":
    main()
