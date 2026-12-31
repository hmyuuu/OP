"""Offline algebra and conditional interval checks for PC-008399. Python >=3.9.
No network, inputs, external modules, file reads, or random choices.
The published numerical inputs are hypotheses, not proved error bounds.
"""
from fractions import Fraction as F
from math import isqrt
import sys


class Mismatch(Exception):
    pass


def check(condition, what):
    if not condition:
        raise Mismatch(what)


class Poly:
    """Sparse polynomials over Q with commuting indeterminates."""
    def __init__(self, a):
        if isinstance(a, str):
            a = {(a,): F(1)}
        elif not isinstance(a, dict):
            a = {(): F(a)}
        self.coeff = {k: v for k, v in a.items() if v}

    def __add__(self, b):
        d = self.coeff.copy()
        for k, v in poly(b).coeff.items():
            d[k] = d.get(k, 0) + v
        return Poly(d)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.coeff.items()})

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return -self + b

    def __mul__(self, b):
        d = {}
        b = poly(b)
        for i, x in self.coeff.items():
            for j, y in b.coeff.items():
                k = tuple(sorted(i + j))
                d[k] = d.get(k, 0) + x*y
        return Poly(d)

    __rmul__ = __mul__

    def __truediv__(self, b):
        return self * (1 / F(b))

    def __pow__(self, n):
        check(type(n) is int and n >= 0, "power")
        out = Poly(1)
        for _ in range(n):
            out = out * self
        return out

    def at(self, name, power):
        return Poly({tuple(t for t in k if t != name): v
                     for k, v in self.coeff.items() if k.count(name) == power})


def poly(a):
    return a if isinstance(a, Poly) else Poly(a)


def variables(names):
    return map(Poly, names.split())


def same(a, b, label):
    check(not (poly(a) - b).coeff, label)


def geometry(bad):
    # Dalitz triangle. The three monomials follow from the four box propagators.
    r, h, l, i, j, t = variables("r h l i j t")
    q = (1+r)/2
    a, b, c, d = q*(1-h), q*h, (1-q)*l, (1-q)*(1-l)
    cross = a*d + (1-j)*a*c + (1-i)*b*d
    g = i*h + j*l - (i+j-(0 if bad == "box" else 1))*h*l
    D = r*r + (1-r*r)*g
    same(1-4*(1-t)*cross, t+(1-t)*D, "box denominator")
    same(2*g-i*h-j*l, i*h*(1-l)+j*l*(1-h)+(2-i-j)*h*l, "lower bound")
    R = r*r + i*h + j*l
    same(R-D, r*r*g+(i+j-1)*h*l, "model error")
    # Model density = integral_{-sqrt(R)}^{sqrt(R)} (R-r^2)dr.
    density = 2*(1-F(1, 3))
    # with R=tan(theta)^2 and tau=1 the beta integral is
    # 2*integral sin^4(theta)dtheta = (3/8)*pi.
    beta = 2*F(3, 4)*F(1, 2)*F(1, 2)
    cusp = -2*density*beta*(1 if bad == "cusp" else 2)
    same(cusp, -2, "half-power primitive")
    # Exponents of R after multiplying by the density for the two derivative bounds.
    for n, small, large in ((2, 0, 0), (3, 1, 0)):
        check(F(3, 2)-n+small > -1, "origin integrable")
        if n == 3:
            check(F(3, 2)-n+large < -1, "model tail integrable")
    check(1-1-F(1, 2) > -1, "Dalitz endpoint")
    # Kronecker symbol version of sigma_j sigma_i sigma_j = (2 delta_ij-1) sigma_i.
    for axis in range(3):
        same(sum(2*int(axis == j)-1 for j in range(3)), -1, "Pauli average")
    w, u = variables("w u")
    # Multiply both spinor expressions by 6*w*(1+w) or 6*(1+w).
    same(3*(1+w)**2 + (w*w-1), 2*(1+w)*(2*w+1), "Dirac spinor")
    same(3*(1+w)**2 - (w*w-1), 2*(1+w)*(2+w), "Pauli spinor")
    f, g, b1, b2 = variables("f g b1 b2")
    # Sachs form: S-wave average of G_M(sigma - p(p.sigma)) + G_E p(p.sigma)/w,
    # with G_M = F1+F2 and G_E = F1+w^2 F2, times 3w, gives 3w(j1 F1 + j2 F2).
    same(2*w*(f+g)+(f+w*w*g), (2*w+1)*f+w*(2+w)*g, "Sachs projection")
    s = (1-u/6)*(1 if bad == "photon" else 1-u)
    z2 = (-1 if bad == "z" else -4)*u
    amp = s*((1-u/6)*(f+z2*b1) +
             (1+(-1 if bad == "Pauli" else 1)*u/6)*(g+z2*b2))
    same(amp.at("u", 0), f+g, "leading cut")
    same(amp.at("u", 1), -4*(b1+b2)-4*f/3-g, "S-wave slope")
    # Check the same slope via the derivative current formula (3.41),(3.45).
    d_sing = f-g+24*(b1+b2)
    same(amp.at("u", 1), -d_sing/6-(f+g)*F(7, 6), "derivative current")


def residue(bad):
    P, Z, b, L, t, U, A, G, x = variables("P Z b L t U A G x")
    # P = pi^2, Z = zeta(3), b = log(2), U = ultrasoft constant.
    # Independent potential and ultrasoft expansions at general factorization scale.
    n = L+t
    f2 = 2*n/3 - F(15, 8)+F(4, 3)+F(22, 9)-F(2, 3)
    f3 = (F(7, 6)*n*n+(-F(3, 2)+F(14, 3)-F(7, 3)+F(2, 15))*n
          + t*n/(4 if bad == "mixed" else 3)+t*t/12
          + (F(1, 12)+F(2, 3)-F(1, 3)+F(1, 15))*t
          - F(44, 9)-109*P/864-F(25, 6)+F(35, 12)
          + F(3, 2)-F(14, 3)+F(7, 6)-F(7, 6)
          + F(1, 15)+F(4, 15)-(0 if bad == "massive" else F(2, 15)))
    H1 = -1
    us = (-8*L**2/3-t**2/3-8*t*L/3
          + (F(52, 9)+F(4, 3)-8*b+F(16, 3)*H1)*L
          + (5+F(2, 3)-6*b+F(8, 3)*H1)*t + U)
    same(f2, 2*n/3+F(89, 72), "potential two")
    same(f3+us, -3*L**2/2+(F(247, 90)-8*b)*L + U
         - F(1639, 180)-109*P/864+5*t**2/4+(F(89, 20)-6*b)*t,
         "potential plus ultrasoft")
    # Multiply back by the non-singlet current. The unknown c3(0) cancels.
    c1 = -2
    c20 = F(23, 8)-Z/2-79*P/36+P*b+F(22, 9)-2*P/9
    c2 = c20-P*t/3
    c3 = P*(-40*t**2+(-72+192*b-F(32, 5))*t)/64
    d1 = -F(4, 3)-(4 if bad == "dv" else 8)*t
    c = 1 + c1*x + c2*x**2 + c3*x**3
    e = -P*x**2/4
    current = c*(c-e*(c+(1+d1*x)/3))
    scattering = 1+P*(f2*x**2+(f3+us)*x**3)
    R = current*scattering
    same(R.at("x", 1), -4, "residue one")
    same(R.at("x", 2), F(527, 36)+P*(2*L/3-F(235, 72)+2*b)-Z, "residue two")
    same(R.at("x", 3), -F(383, 18)+2*Z-109*P**2/864
         +P*(-3*L**2/2+(F(7, 90)-8*b)*L-F(1019, 180)-4*b+U),
         "residue three")
    # Independent HFS combination r2-p1*r1+p1^2-p2, Eq. (13) of 1402.0876.
    p1 = F(8, 9)
    p2 = F(3, 4)+P/2*(L+F(27, 16)-b/2)-21*Z/8
    hfs = R.at("x", 2)-p1*R.at("x", 1)+p1*p1-p2
    same(hfs, F(1477, 81)+P*(L/6-F(1183, 288)+9*b/4)+13*Z/8,
         "HFS polarization")
    # Reduced Green function, lambda=(1+y)^(-1/2), y=(E-E1)/E1.
    y = Poly("y")
    lam = 1-y/2+3*y*y/8
    same((lam*lam*(1+y)).at("y", 2), 0, "Coulomb series")
    reg = F(1) if bad == "pole" else F(3, 2)
    numerator = (1-lam)*(2+reg*y)
    same(numerator.at("y", 1), 1, "Coulomb pole")
    same(numerator.at("y", 2), 0, "Coulomb finite part")
    J = P*(L+t+reg)/2
    same(p2-J, F(3, 4)+P/2*(F(3, 16)-b/2-t)-21*Z/8, "polarization split")
    p = F(8, 9)
    h = 2*c1+(p if bad == "Dyson" else -p)
    W = scattering*(1-2*J*x**2*(1+h*x))
    same(W.at("x", 2), P*(-n/3-F(19, 72)), "bound state two")
    same(W.at("x", 3), P*(-3*L**2/2+(F(229, 30)-8*b)*L+U
                           -F(319, 180)-109*P/864+5*t*t/4+(F(1681, 180)-6*b)*t),
         "bound state three")
    dH2 = P*t/3
    dH3 = P*((A/3+6*b-F(1561, 180))*t-5*t**2/4)
    Gmu = G+(F(4, 3) if bad == "Glog" else F(8, 3))*t
    V = Poly("V")
    rate = W*(1+A*x+dH2*x*x+dH3*x**3+e*(V+x*Gmu))
    same(rate.at("x", 2), P*(-L/3-F(19, 72)-V/4), "B and scale")
    same(rate.at("x", 3), P*(-3*L*L/2+(-A/3+F(229, 30)-8*b)*L
         +U-F(319, 180)-109*P/864-19*A/72-G/4), "C, D and scale")


def dressing(bad):
    # Symbols t0,m,s,q,n are amplitude placeholders. Commutative products
    # represent real scalar products between the two indicated amplitudes.
    x, c, d, p, r, t0, m, s, q, n = variables("x c d p r t0 m s q n")
    # Cross-multiply the propagator identity before taking finite parts.
    C, D, g = variables("C D g")
    same(n*(D+C*C*g)+C*(s-C*g*n), n*D+C*s, "change of pair subtraction")
    k = (1+c*x+d*x**2)*(1-p*x+(p*p-r)*x*x)
    k1, k2 = c-p, d-r+p*p-c*p
    same(k.at("x", 2), k2, "hard prefactor")
    bare = t0+x*m+x**2*n
    dressed = bare+(k-1)*(x*s+x*x*q)
    delta = dressed**2-bare**2
    same(delta.at("x", 2), 2*k1*t0*s, "two-loop dressing")
    target = 2*k2*t0*s+k1*(2*t0*q+(1 if bad == "square" else 2)*m*s)
    same(delta.at("x", 3), target, "three-loop dressing")
    vertex_only = bare+(c*x+d*x*x)*(x*s+x*x*q)
    same((dressed**2-vertex_only**2).at("x", 3),
         2*(p*p-c*p-r)*t0*s-2*p*(t0*q+m*s), "VP only")
    # Pole displacement series with a marker for each reducible photon.
    a, H, X, B, P, L = variables("a H X B P L")
    I = a*x + (H-2*a+X-P*L)*x*x
    real = p*x+r*x*x
    same((-I*real).at("x", 3), -r*a-p*(H-2*a+X-P*L), "pole product")
    same((-(I*(real+P*L*x*x/2))).at("x", 3).at("L", 1),
         P*(p-a/2), "pole product log")
    same((I*real**2-2*real*B*x*x).at("x", 3), p*p*a-2*p*B, "three photons in series")
    # Gram determinant of T,M,S with (M,S)=A*a/4+z.
    A, z, j = variables("A z j")
    g = A*a/4+z
    det = j*B + 2*(A/2)*(a/2)*g-(A/2)**2*B-(a/2)**2*j-g*g
    same(det, (j-A*A/4)*(B-a*a/4)-z*z, "Gram determinant")


# Outward rounding on a decimal grid with integer endpoints. All arithmetic
# before rounding uses integers or Fraction, including square roots by isqrt.
Q = 10**38


def floor(a):
    return a.numerator // a.denominator


def ceil(a):
    return -floor(-a)


class I:
    def __init__(self, lo, hi=None):
        if hi is None:
            hi = lo
        self.lo = F(floor(F(lo)*Q), Q)
        self.hi = F(ceil(F(hi)*Q), Q)
        check(self.lo <= self.hi, "ordered interval")

    def __add__(self, other):
        other = iv(other)
        return I(self.lo+other.lo, self.hi+other.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        other = iv(other)
        p = [x*y for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return I(min(p), max(p))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = iv(other)
        check(other.lo*other.hi > 0, "division through zero")
        return self * I(1/other.hi, 1/other.lo)

    def __rtruediv__(self, other):
        return iv(other)/self

    def root(self):
        check(self.lo >= 0, "negative radicand")
        a = isqrt(floor(self.lo*Q*Q))
        b = isqrt(ceil(self.hi*Q*Q))+1
        check(F(a*a, Q*Q) <= self.lo and self.hi <= F(b*b, Q*Q), "root enclosure")
        return I(F(a, Q), F(b, Q))

    def inside(self, lower, upper, label):
        check(F(lower) <= self.lo <= self.hi <= F(upper), label)

    def show(self, places):
        p = 10**places

        def fmt(n):
            a, b = divmod(abs(n), p)
            return ("-" if n < 0 else "")+str(a)+"."+str(b).zfill(places)

        return "["+fmt(floor(self.lo*p))+", "+fmt(ceil(self.hi*p))+"]"


def iv(a):
    return a if isinstance(a, I) else I(a)


def box(mid, half):
    return I(F(mid)-F(half), F(mid)+F(half))


def constants():
    def atan_inv(k):
        a = sum(F((-1)**n, (2*n+1)*k**(2*n+1)) for n in range(34))
        return I(a, a+F(1, 69*k**69))

    pi = 16*atan_inv(5)-4*atan_inv(239)
    # geometric majorant of the atanh tail
    l = 2*sum(F(1, (2*n+1)*3**(2*n+1)) for n in range(45))
    ln2 = I(l, l+F(9, 4*91*3**91))

    # Euler transform of eta(s), difference k = integral of
    # (1-x)^k (-log x)^(s-1)/(s-1)! from 0 to 1, in [0,1].
    def eta(power, terms):
        row = [F(1, n**power) for n in range(1, terms+1)]
        total = F(0)
        for k in range(terms):
            check(0 <= row[0] <= 1, "Euler difference")
            total += row[0]/2**(k+1)
            row = [a-b for a, b in zip(row, row[1:])]
        return I(total, total+F(1, 2**terms))

    zeta = eta(3, 131)*4/3
    zeta5 = eta(5, 131)*16/15
    # a4 = Li4(1/2); the tail after 120 terms is below 2^-120/121^4.
    s4 = sum(F(1, 2**n*n**4) for n in range(1, 121))
    a4 = I(s4, s4+F(1, 2**120*121**4))
    pi.inside("3.14159265358979323846", "3.14159265358979323847", "pi")
    ln2.inside("0.69314718055994530941", "0.69314718055994530942", "log")
    zeta.inside("1.20205690315959428539", "1.20205690315959428540", "zeta")
    zeta5.inside("1.03692775514336992633", "1.03692775514336992634", "zeta5")
    a4.inside("0.51747906167389938633", "0.51747906167389938634", "Li4")
    # Electron-loop light-by-light term of the electron anomaly in units
    # (alpha/pi)^3, Laporta and Remiddi, Phys. Lett. B 265 (1991) 182.
    P = pi*pi
    lbl = (5*zeta5/6-5*P*zeta/18-41*P*P/540-2*P*ln2*ln2/3+2*ln2*ln2*ln2*ln2/3
           + 16*a4-4*zeta/3-24*P*ln2+931*P/54+F(5, 9))
    return pi, ln2, zeta, lbl


# Pinned transcriptions from gitlab.com/formfactors3l/formfactors3l at commit
# 1138368d886ef337d576586dd97e05d9926a6905, files
# expansions/series-nhsing-ren-<point>-<name>.m.gz, inside d33[pR1,pR2]/nc.
# Point 4: imaginary parts at powers 0, 1, 2 of sqrt4ms.
# Point 0: real constant term (the veF1 file has none).
# FormFactors3l.m: "The symbol veF1 is used to identify the form factor F1".
THRESHOLD = {"veF1": ("1.5875324006618226", "-3.6346892507559607",
                      "5.114055757585343"),
             "veF2": ("-1.0933196899611506", "2.6810613147339377",
                      "-4.077719270394479")}
LOW_ENERGY = {"veF1": "0", "veF2": "0.37100529210723376"}


def labels(lbl, bad=None):
    f1, f2 = ("veF2", "veF1") if bad == "label" else ("veF1", "veF2")
    # Charge conservation gives F1(0) = 0 for the singlet current. F2(0) is
    # the electron-loop light-by-light term of the electron anomaly.
    check(F(LOW_ENERGY[f1]) == 0, "F1 charge at s=0")
    (lbl-F(LOW_ENERGY[f2])).inside("-1e-12", "1e-12", "F2 anomaly at s=0")
    rows = (THRESHOLD[f1], THRESHOLD[f2])
    return rows[::-1] if bad == "rows" else rows


def evaluate(const, bands, bad=None):
    pi, ln2, Z, lbl = const
    P = pi*pi
    # Form-factor table by file label, imaginary parts of 1, z, z^2.
    def ff(value):
        return box(value, "0.00000002" if bands else "0")

    row1, row2 = labels(lbl, bad)
    f10, f11, f12 = map(ff, row1)
    f20, f21, f22 = map(ff, row2)
    if bad == "data":
        f22 = -f22
    norm = (-9 if bad != "cut" else 9)/(2*pi*(P-9))
    a = norm*(f10+f20)
    free = norm*pi*(f11+f21)
    g = norm*(-4*(f12+f22)-4*f10/3-f20)
    slope = -P*g/4
    a.inside("-0.814058", "-0.814056", "legacy one-loop cut")
    tol = "0.000001" if bands else "0.00000000000001"
    (free-P/2).inside(-F(tol), tol, "free Green function")
    g.inside("8.513835", "8.513837", "singlet velocity coefficient")
    slope.inside("-21.007050", "-21.007046", "singlet contribution")
    A = box("-10.286614808628262240150169210991", "1e-30")
    U = box("18.8646", "0.0017" if bands else "0")
    Gqcd = box("68.913", "0.007" if bands else "0")
    G = Gqcd*(1 if bad == "color" else F(3, 4))+g
    v0 = (132-19*P)/(12*(P-9))
    C = -A/3+F(229, 30)-8*ln2
    C.inside("5.51702749172985", "5.51702749172987", "known C")
    (-4*(A-a)/3).inside("12.629", "12.631", "QCD NLO magnitude")
    w2 = -P*19/72
    w3 = P*(U-F(319, 180)-109*P/864)
    mix = A*w2
    deriv = -P*G/4
    shift = w3+mix+deriv
    shift.inside("34.63", "34.70", "hard remainder offset")
    # Class h (prior to subtracting the binding term), square and box norm.
    raw = box("9.00739", "0.00088" if bands else "0")
    j = box("28.860", "0.002" if bands else "0")
    B = box("0.17021", "0.00010" if bands else "0")
    H = raw+(P/2 if bad != "h" else -P)
    p = F(8, 9)
    p2 = F(3, 4)+P/2*(F(27, 16)-ln2/2)-21*Z/8
    p2h = p2-3*P/4
    c = -2
    # The central f9, i6 and h table entries use m alpha^8 / pi^3 units.
    unit = 2*(P-9)/9
    (unit*c*a).inside("0.3146255", "0.3146265", "f9 units")
    (-unit*p*a).inside("0.1398335", "0.1398345", "i6 units")
    (unit*I("9.00739")).inside("1.74063", "1.74065", "h units")
    c2 = F(23, 8)-Z/2-79*P/36+P*ln2+F(22, 9)-2*P/9
    radius = 2*((j-A*A/4)*(B-a*a/4)).root()
    MS = A*a/2+I(-radius.hi, radius.hi)  # twice the real inner product
    X = MS-2*B
    physical = -a*p2-p*(raw-P+c*a+X)
    triple = p*p*a-2*p*B
    Kvp = (p*p-p2h-c*p)*a-p*(H+MS)
    K = (c2+p*p-p2h-c*p)*a+(c-p)*(H+MS)
    no_ann_square = (j+B-MS)*16/9
    no_ann_square.inside("43.7", "44.6", "Gram comparison")
    physical.inside("-0.87", "-0.47", "real regular part")
    triple.inside("-0.947", "-0.945", "triple Dyson term")
    Kvp.inside("-21.01", "-20.59", "VP dressing bound")
    K.inside("-47.68", "-46.43", "combined dressing bound")
    return [
        ("A_ann", a), ("free-Green check", free),
        ("G_ann", g), ("D_ann,derivative", slope), ("G_total", G),
        ("C (L positive)", C), ("W2 constant", w2),
        ("B minus H2 minus B5", w2-P*v0/4),
        ("W3 constant", w3), ("A times W2 constant", mix),
        ("D_derivative", deriv), ("D minus H3 minus D5", shift),
        ("p2 constant", p2), ("p2 hard", p2h), ("H_box", H), ("c2", c2),
        ("2(M,S)", MS), ("X", X), ("Dyson residue product", physical),
        ("triple Dyson (overlap)", triple), ("16/9 ||M-S||^2", no_ann_square),
        ("K_VP (inside K)", Kvp), ("K", K), ("D minus H3_stripped minus D5", shift+K)
    ]


def main():
    if len(sys.argv) != 1:
        raise SystemExit(2)
    const = constants()
    geometry(None)
    residue(None)
    dressing(None)
    labels(const[3])
    print("PC-008399 | Partial Result | rational polynomial and interval checks")
    print("PASS  threshold denominator, subtractions, Pauli, Sachs and derivative projections")
    print("PASS  residue through cubic order, Coulomb finite part, both logs and scale")
    print("PASS  hard dressing, pole products, Gram determinant, elementary constants")
    print("PASS  file labels: veF1(0) = 0 and veF2(0) = light-by-light g-2 term")
    print(f"{'light-by-light g-2 term':31s} {const[3].show(13)}")
    for bands in (False, True):
        rows = evaluate(const, bands)
        print()
        print("Conditional input bands (not certified data)" if bands else
              "Central inputs (Gram uncertainty retained)")
        for name, v in rows:
            print(f"{name:31s} {v.show(9 if bands else 13)}")
    print()
    cases = [(geometry, ["box", "cusp", "photon", "z", "Pauli"]),
             (residue, ["mixed", "massive", "dv", "pole", "Dyson", "Glog"]),
             (dressing, ["square"]),
             (lambda mut: evaluate(const, True, mut), ["cut", "color", "data", "h",
                                                       "label", "rows"])]
    rejected = 0
    for run, names in cases:
        for name in names:
            try:
                run(name)
            except Mismatch as error:
                rejected += 1
                print(f"REJECT {name:9s} {error}")
            else:
                raise Mismatch("undetected mutation "+name)
    check(rejected == 18, "control count")
    print(f"PASS  {rejected} negative controls rejected")
    print("H3 and D5 remain open. No interval here bounds the full D_o.")


if __name__ == "__main__":
    main()
