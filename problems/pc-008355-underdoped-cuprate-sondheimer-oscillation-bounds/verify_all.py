#!/usr/bin/env python3
"""PC-008355. Offline numerical certificates. No float arithmetic or input files."""
from fractions import Fraction as Q
from math import isqrt, factorial
from functools import lru_cache

S = 10**44


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


class I:
    """Closed intervals. Endpoints l and h are integers in units of 1/S."""
    __slots__ = ("l", "h")

    def __init__(self, l, h):
        if l > h:
            raise ArithmeticError("unordered interval")
        self.l, self.h = l, h

    def __neg__(self):
        return I(-self.h, -self.l)

    def __add__(self, other):
        b = iv(other)
        return I(self.l + b.l, self.h + b.h)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-iv(other))

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        b = iv(other)
        if self.l >= 0 and b.l >= 0:
            return I(self.l * b.l // S, -(-self.h * b.h // S))
        p = (self.l*b.l, self.h*b.l, self.l*b.h, self.h*b.h)
        return I(min(p)//S, -(-max(p)//S))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = iv(other)
        if b.l <= 0:
            raise ArithmeticError("division requires positive denominator")
        return self * I(S*S//b.h, -(-S*S//b.l))

    def __rtruediv__(self, other):
        return iv(other) / self

    def __pow__(self, n):
        if not isinstance(n, int) or n < 0:
            raise ArithmeticError("power")
        if n == 0:
            return iv(1)
        if n == 1:
            return self
        return (self*self)**(n//2) * (self if n % 2 else 1)

    def __lt__(self, other):
        return self.h < iv(other).l

    def __gt__(self, other):
        return self.l > iv(other).h

    def __abs__(self):
        return I(max(0, self.l, -self.h), max(-self.l, self.h))

    def sqrt(self):
        return I(isqrt(self.l*S), isqrt(self.h*S)+1)

    def __repr__(self):
        return f"[{Q(self.l,S)}, {Q(self.h,S)}]"


def iv(a, b=None):
    if b is not None:
        return I(iv(a).l, iv(b).h)
    if isinstance(a, I):
        return a
    if isinstance(a, int):
        return I(a*S, a*S)
    if not isinstance(a, (Q, str)):
        raise TypeError("inexact argument")
    v = Q(a)*S
    return I(v.numerator//v.denominator, -(-v.numerator//v.denominator))


def sym(a):
    u = abs(iv(a)).h
    return I(-u, u)


def atan_inv(k):
    # Alternating series for atan(1/k).
    a = sum(Q((-1)**j, (2*j+1)*k**(2*j+1)) for j in range(36))
    return iv(a, a+Q(1, 73*k**73))


PI = 16*atan_inv(5)-4*atan_inv(239)
require(iv("3.14159265358979323846") < PI < "3.14159265358979323847", "pi")
# Work with scaled SI numbers to avoid sub-grid products.
RK = iv("6.62607015")*10000/iv("1.602176634")**2
HB = iv("6.62607015")/(2*PI*iv("1.602176634"))  # meV ps
OMEGA = iv("1.602176634")/iv("9.10938370", "9.10938373")  # ps^-1/T, free electron
KT = iv("1.380649")*85/(10*iv("1.602176634"))  # meV


def expi(x):
    t = iv(x)/64
    require(abs(t).h <= S, "exponential range")
    b = iv(1)
    for n in range(39, 0, -1):
        b = 1+t*b/n
    b += sym(Q(3, factorial(40)))
    return b**64


def cs(x):
    """cos and sin, Taylor through degrees 38 and 39."""
    t = iv(x)/4
    require(abs(t).h <= S, "circular range")
    x2 = t*t
    c = s = iv(1)
    for j in range(38, 0, -2):
        c = 1-x2*c/(j*(j-1))
        s = 1-x2*s/(j*(j+1))
    c += sym(Q(1, factorial(40)))
    s = s*t + sym(Q(1, factorial(40)))
    for _ in range(2):
        c, s = 2*c*c-1, 2*c*s
    return c, s


def multiples(t):
    c, s = cs(t)
    v = [(iv(1), iv(0))]
    for j in range(6):
        x, y = v[-1]
        v.append((c*x-s*y, s*x+c*y))
    return v


# Figure 1e source table, Chan_Fig1e_data.txt, DOI 10.1038/s41567-025-03032-2
# Repeated theta columns omitted. Degrees, ohm cm at 72, 50, 25 T.
TABLE = """-0.5740    0.0098   -0.0037   -0.0050
12.5761    0.0351   0.0134   0.0021
31.0741    0.1343   0.0743   0.0229
32.2851    0.1405   0.0766   0.0227
43.6292    0.2353   0.1332   0.0430
53.7322    0.3407   0.1950   0.0613
58.3003    0.3706   0.2152   0.0691
60.7697    0.4017   0.2316   0.0721
63.5403    0.4235   0.2451   0.0780
69.4857    0.4274   0.2558   0.0841
76.7310    0.4436   0.2679   0.0854
78.6446    0.4678   0.2783   0.0863
83.8131    0.4888   0.2958   0.0954
90.4305    0.4866   0.2909   0.0904"""
ROWS = tuple(tuple(map(Q, line.split())) for line in TABLE.splitlines())
U0, U1 = Q("2.4"), Q("2.8")
K0, K1 = Q("1.0716"), Q("1.2864")  # dimensionless c k_cal


@lru_cache(maxsize=None)
def geom(angle):
    c, s = cs(PI*angle/180)
    return c*c, s*s


def kernel(k, u, angle, n):
    """Exact integral via alternating series. k and u are intervals."""
    c2, s2 = geom(angle)
    a2, b2 = (k*u)**2*s2, u**2*c2
    if angle == ROWS[-1][0]:
        a = a2.sqrt()
        return 1/(1+a2).sqrt()+sym(a*b2/4)
    # R_j decreases for j >= n+1 if b^2 j^2 >= 1.
    require((n+1)**2*b2 > 1, "tail onset")
    require(a2 < 1+(n+1)**2*b2, "tail decrease")
    # Last factor in 1-R1(1-R2(...)) ranges from 1-R_(n+1) to 1.
    tail = iv(0, 1)
    for j in range(n+1, 0, -1):
        r = iv(Q(2*j-1, 2*j))*a2/(1+j*j*b2)
        tail = 1-r*tail
    return tail


def fit_example(rho=Q(".211068")):
    require(len(ROWS) == 14 and all(len(r)==4 for r in ROWS), "table shape")
    checksum = [sum((j+1)*r[i]*10000 for j,r in enumerate(ROWS)) for i in range(4)]
    require(checksum == [70918330, 418189, 247160, 78258], "table transcription")
    for ang, *obs in ROWS:
        for field, y in zip((72, 50, 25), obs):
            f = kernel(iv(K1), iv(U0*field/72), ang, 68)
            err = abs((1/f-1)*rho-y)
            require(err < ".07530", "42-point witness")


# Bounds for a parameter cell. Use U^2/(1+j^2 U^2 cos^2) increasing
# to avoid interval dependency. Endpoints cached across sibling boxes.
@lru_cache(maxsize=4096)
def ratios(angle, u):
    c2, s2 = geom(angle)
    a, b = s2*(u*u), c2*(u*u)
    require(15**2*b > 1 and a*K1**2 < 1+15**2*b, "cell series tail")
    return tuple(iv(Q(2*j-1, 2*j))*a/(1+j*j*b) for j in range(15, 0, -1))


def cell_f(angle, k2, ul, ur):
    # Inline outward integer multiplication to speed the interval cover.
    lo, hi = 0, S
    for l, r in zip(ratios(angle, ul), ratios(angle, ur)):
        a, b = k2.l*l.l//S, -(-k2.h*r.h//S)
        lo, hi = S-(b if hi >= 0 else a)*hi//S-1, S-((a if lo >= 0 else b)*lo//S)
    return I(lo, hi)


def conversion(u, cmin=Q("9.4"), pockets=4, occupancy=Q(".95")):
    # L^2 * rho0 (ohm cm), c in angstrom. hbar/e = HB*10^-15 T m^2.
    return RK*HB*u/(72*cmin*pockets*occupancy*1000)


def cover(lower=Q(".07529")):
    # Prove three inequalities over a continuous rectangle.
    pending = [(K0, K1, U0, U1, 0)]
    count = depth = 0
    a, b, c, d = (ROWS[i] for i in (2, 3, 4, 7))
    err = Q(".080")
    while pending:
        kl, kr, ul, ur, level = pending.pop()
        k2 = iv(kl, kr)**2
        f, g, y, h = (cell_f(row[0], k2, ul, ur) for row in (a, b, c, d))
        ok = min(f.l, g.l, y.l, h.l) > 0 and max(f.h, g.h, y.h, h.h) < S
        if ok:
            # For the mixture theorem we only need a linear gap.
            ok = y-h > ".25"
        if ok:
            # A smaller minimax error would require the opposite ratio.
            ok = (1/f-1)*(d[1]+lower) < (1/h-1)*(a[1]-lower)
        if ok:
            # At error <= .080, a strictly smaller upper rho than lower
            # means no fit. Otherwise bound L^2 using rho's lower bound.
            minrho = (b[1]-err)/(1/g-1)
            maxrho = (d[1]+err)/(1/h-1)
            ok = minrho > maxrho or conversion(ur) < minrho*Q(".09")
        if ok:
            count += 1
            depth = max(depth, level)
            continue
        require(level < 38, "continuous fit exclusion")
        if level % 2 == 0:
            mid = (kl+kr)/2
            pending.extend([(kl, mid, ul, ur, level+1), (mid, kr, ul, ur, level+1)])
        else:
            mid = (ul+ur)/2
            pending.extend([(kl, kr, ul, mid, level+1), (kl, kr, mid, ur, level+1)])
    require((c[1]-Q(".06")) > Q(".36")*(d[1]+Q(".06")), "mixture residual")
    return count, depth


def grazing(tolerance=Q(".080"), pockets=4):
    # Allow thermal spread with RMS caliper <= K1, and up to 1 degree tilt.
    a = iv(K1*U1)
    v = iv(U1)*PI/180
    F = 1/(1+a*a).sqrt()-a*v*v/4
    require(F > ".265", "grazing kernel")
    rmin = (ROWS[-1][1]-tolerance)/(1/F-1)
    require(rmin > ".146", "grazing resistance")
    require(conversion(U1, pockets=pockets) < rmin*Q(".36")**2, "grazing length")


def resistance(length=Q(".36")):
    for n, bound in [(5, "1.9e-7"), (10, "8e-14")]:
        x = iv(n/length)
        a = expi(-x)/x
        beta = iv(Q(2, 3))
        out = a/((beta-1/x)*(beta-1/x-a))
        require(out < bound, "resistance envelope")
    x = iv("10.4")
    a = expi(-x)/x
    require(a/((beta-1/x)*(beta-1/x-a)) < "1e-5", "10 ppm threshold")
    require(10*HB/(2*x) > ".316" and 10*HB/(2*x*iv(".34")) > ".93", "required lifetime")
    require(6*PI/x > "1.81", "three periods")
    require(HB*length/2 < ".119", "hopping lifetime")
    require(2*iv("2.6")/(1+iv("2.6")**2) > Q(2, 3), "Hall factor")

# Seven readings. The coefficients of a nonnegative combination of swings
# are integers. They do not rely on a linear programming library at run time.
WEIGHTS = (0, 35981289661, 16236218342, 43905800617, 18714578460, 38230675897)
HMAX = Q(7, 18)
PHASES = (Q(".917066"), Q("1.846855"), Q("2.969329"))
PROBS = (Q(".001293247"), Q(".029290915"), Q(".969415838"))


def swing_cost(j, h):
    return 2+(j*j+(j+1)**2)*h*h


def primal(probs=PROBS, goal=Q("15.301e-6")):
    require(min(probs) >= 0 and sum(probs) == 1, "probabilities")
    for h in (Q(7, 15), HMAX):
        trace = [iv(0)]*7
        for t, p in zip(PHASES, probs):
            a = p*expi(-t/h)/(t/h)
            for j, (v, _) in enumerate(multiples(t)):
                trace[j] += v*a
        for j in range(6):
            d = (-1)**j*(trace[j]-trace[j+1])
            require(d > goal*swing_cost(j, h), "primal swing")


def dual(w=WEIGHTS, target=Q("15.303e-6")):
    require(min(w) >= 0 and sum(w) > 0, "dual signs")
    h = HMAX
    cost = sum(a*swing_cost(j, h) for j, a in enumerate(w))
    # For 0 < t <= 1/5, use the cubic Taylor polynomial of cos.
    c2 = sum(
        Q((-1)**j*a*(2*j+1), 2) for j, a in enumerate(w))
    c4 = sum(Q(a*(j**4+(j+1)**4), 24) for j, a in enumerate(w))
    require(c2+c4/25 < 0, "dual sign at zero")
    m2 = sum(a*(j*j+(j+1)**2) for j, a in enumerate(w))
    # For t >= 3.14 use the triangle inequality.
    T = Q("3.14")
    require(2*sum(w)*expi(-T/h)/(T/h) < target*cost, "dual tail")
    blocks = [(Q(1, 5), Q(2, 5), 0), (Q(2, 5), T, 0)]
    count = depth = 0
    while blocks:
        lo, hi, level = blocks.pop()
        mid, rad = (lo+hi)/2, (hi-lo)/2
        trig = multiples(mid)
        p, dp = iv(0), iv(0)
        for j, a in enumerate(w):
            v, s = trig[j]
            w1, s1 = trig[j+1]
            p += (-1)**j*a*(v-w1)
            dp += (-1)**j*a*((j+1)*s1-j*s)
        # Bound P(t) - C (t/h) exp(t/h) by a quadratic Taylor majorant.
        # The subtracted term is convex. Below h we prove P<=0.
        if lo >= h:
            factor = target*cost*expi(mid/h)
            p -= factor*(mid/h)
            dp -= factor*(1+mid/h)/h
        if p+abs(dp)*rad+Q(m2, 2)*rad*rad < 0:
            count += 1
            depth = max(level, depth)
            continue
        require(level < 26, "dual global inequality")
        blocks.extend([(lo, mid, level+1), (mid, hi, level+1)])
    return count, depth



def inversion(x, phase, betamin):
    """Full nonlinear inverse. Cover all allowed beta and affine loss."""
    cells = 0
    for j in range(7):
        # j=0 is taken at B=0. Else allow any phase detuning up to 'phase'.
        u = (j*PI+sym(phase))/x if j else iv(0)
        total = u
        bins = 4 if j else 1
        grid = [total.l+(total.h-total.l)*k//bins for k in range(bins+1)]
        for ul, ur in zip(grid, grid[1:]):
            u = I(ul, ur)
            U = 1+u*u
            p, q = (1-u*u)/U, 2*u/U
            slope = u/(1+U.sqrt())
            minimum = iv(".40" if j == 2 else ".50")
            pending = [(0, (iv("2.0008")/(PI*x)).h, iv(betamin).l, S, 0)]
            while pending:
                al, ar, bl, br, level = pending.pop()
                a, beta = I(al, ar), I(bl, br)
                c, d = 1-a*p, beta*(u-a*q)
                e, f = c+sym(".0014"), d+sym(".0014")
                norm = (c*c+d*d)*(e*e+f*f)
                good = False
                if norm > 0:
                    re, im = c*e-d*f, -beta*(c*f+d*e)
                    r, s = U*(p*re-q*im)/norm, U*(q*re+p*im)/norm
                    # Rotate by the phase error. Test both limiting rays.
                    r0 = r*iv(1-phase*phase/2, 1)-s*sym(phase)
                    s0 = s*iv(1-phase*phase/2, 1)+r*sym(phase)
                    good = r0 > minimum and r0-slope*s0 > minimum and r*r+s*s < 9
                if good:
                    cells += 1
                    continue
                require(level < 22, "inversion projection")
                if level % 2:
                    m = (al+ar)//2
                    pending.extend([(al,m,bl,br,level+1),(m,ar,bl,br,level+1)])
                else:
                    m = (bl+br)//2
                    pending.extend([(al,ar,bl,m,level+1),(al,ar,m,br,level+1)])
    return cells

def positive(tau=Q(".55"), pmax=Q(".1"), phase=Q(".05"), temp=Q(85)):
    cells = 0
    mass = Q("1.66")
    kt = KT*temp/85
    thermal = kt/50*expi(-44/kt)
    require(thermal < ".0004", "thermal reweighting")
    X = 2*PI**2*kt*mass/(HB*OMEGA*66)
    require(X > 31 and 2*X*expi(-X)/(1-expi(-2*X)) < "2e-12", "LK check")
    for n, low, high, margin in [(25, "64.86", "64.88", 6), (30, "54.05", "54.07", 2)]:
        x = HB*n/(6*tau)
        u = (6*PI+phase)/x
        B = 6*PI*mass/(x*OMEGA*tau)
        require(iv(low) < B < high and u*mass/(OMEGA*tau) < 66, "field check")
        require(x > "4.98", "flight lower endpoint")
        main = 1/(PI*(x+Q(9,4)+6*PI+phase)).sqrt()
        main -= phase*(2/(PI*x)).sqrt()+thermal
        c1 = (1-pmax)**2
        atten = expi(-x)
        floor = atten/x*(c1*main-(1-c1)*atten)
        require(floor > (1+u*u)*margin/10**6, "conditional swing")
        bound = atten/x
        require(bound < ".0014", "return norm")
        cells += inversion(x, phase, Q(2,3))
        for j, edge in [(2, Q(".40")), (6, Q(".50"))]:
            raw = (c1*edge/(PI*(x+Q(9,4)+j*PI+phase)).sqrt()
                   -3*(thermal+(1-c1)*atten))*bound
            require(raw > "1.5e-5", "raw resistance")
    return cells

def controls():
    tests = [
        ("shift rho0 witness to 0.22", lambda: fit_example(Q(".22")), "42-point witness"),
        ("halve pocket count", lambda: grazing(pockets=2), "grazing length"),
        ("allow 0.15 ohm cm discrepancy", lambda: grazing(Q(".15")), "grazing resistance"),
        ("increase flight length to 0.40 c", lambda: resistance(Q(".40")), "resistance envelope"),
        ("replace flight mixture by heaviest atom", lambda: primal((0, 0, 1)), "primal swing"),
        ("omit second swing in dual", lambda: dual((0, 0)+WEIGHTS[2:]), "dual global inequality"),
        ("raise specular fractions to 0.50", lambda: positive(pmax=Q(".50")), "conditional swing"),
        ("lower temperature to 60 K", lambda: positive(temp=Q(60)), "LK check"),
    ]
    for label, run, expected in tests:
        try:
            run()
        except ArithmeticError as exc:
            require(str(exc) == expected, "unexpected rejection: "+str(exc))
            print("REJECT", label, "|", exc)
        else:
            raise ArithmeticError("surviving mutation: "+label)
    print(len(tests), "negative controls rejected")


def main():
    print("PC-008355 | conditional numerical certificates | integer scale 10^44")
    fit_example()
    n, d = cover()
    print("PASS 42 data values | parameter cells", n, "| max depth", d)
    print("PASS 0.07529 < minimax error < 0.07530 ohm cm | mixture error > 0.060")
    print("PASS error <= 0.080 implies L < 0.30 for single caliper")
    grazing()
    resistance()
    print("PASS grazing-only L < 0.36 | t*tau < 0.119 meV ps")
    print("PASS normalized resistance bounds: 5 layers < 1.9e-7, 10 layers < 8e-14")
    print("PASS 10 layers at 10 ppm require t*tau > 0.316 meV ps")
    primal()
    n, d = dual()
    print("PASS paired seven-point optimum (15.301, 15.303) ppm | cells", n, "| max depth", d)
    n = positive()
    print("PASS 85 K, fields < 66 T | LK < 2e-12 | inversion cells", n)
    print("PASS 25, 30 layers | margins > 6, 2 ppm | longitudinal residual > 15 ppm")
    controls()
    print("PASS | model assumptions and experimental transfer are not verified by arithmetic")


if __name__ == "__main__":
    main()

