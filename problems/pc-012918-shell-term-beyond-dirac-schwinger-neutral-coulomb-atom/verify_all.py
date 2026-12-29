"""Exact finite checks for PC-12918. No file inputs, network, floats or workers.

The estimates for differential operators in proof.md require mathematical review.
The checks below verify finite identities and the implications of stated bounds.
"""
from fractions import Fraction as F
from itertools import combinations
from math import comb


class Failure(Exception):
    pass


def require(ok, label):
    if not ok:
        raise Failure(label)


def floor(x):
    return x.numerator // x.denominator


def powers(bad=""):
    # Each exponent on a single annular regime is affine in a = log_h R.
    # Endpoint evaluation is exact minimization on the whole closed interval.
    budgets = {}
    def record(group, target, *values):
        margin = min(F(v) - target for v in values)
        require(margin > 0, group)
        budgets[group] = min(margin, budgets.get(group, margin))

    trace = F(5, 2)
    charge = F(5, 4)
    small = F(1, 2)
    edge = F(16, 25) if bad != "early switch" else F(3, 5)
    inner = F(11, 10)
    core = F(9, 5)
    w = F(47, 50)
    ang = F(8, 25) if bad != "deep omission" else F(3, 10)
    record("deep outer", 0, 1 - 3*edge/2)
    record("deep smooth", trace, 4, 2 + edge, 1 + 3*inner/2,
           core*(F(6, 5)+small), 2*core)
    for a in (edge, inner):
        radius = a/2                # q for the inner Coulomb region
        width = w - 3*a/2
        scale = 1 + 3*a/2           # h R^(3/2)
        record("deep applicability", 0, -width, width+a, 1-radius-ang, 1-w)
        record("deep layer", trace,
               scale + w-1 + 2*ang,
               scale + w-1 + 1-radius,
               scale + (width+a)*F(3, 2))
    cut = F(4, 5) if bad != "angular omission" else F(3, 4)
    record("shallow trace", trace, 1+2*cut, 2+cut, 3, 3)
    record("shallow applicability", 0, 1-cut)
    # Midpoint weight h^2, number of sites h^-1, second phase error
    # (h/lambda)^2. The remaining angular sum is harmonic.
    record("phase precision", trace, 2-1+(1 if bad == "first order" else 2))
    nu = F(1, 100)
    alpha = F(7, 25)
    rin, rout, far = F(27, 50), F(3, 25), F(19, 50)
    for a in (-rout, F(0), rin):
        k = -a/2 if a >= 0 else -2*a
        q = a+k
        eps = 1-q
        W = 1-nu-a+k
        record("layer conditions", 0, W, eps-nu, 1-alpha-F(2, 3),
               1-nu-alpha, 60*nu-small)
        losses = [
            3*q+2*eps,                # smooth diagonal
            1+q+1-nu,                 # angular midpoint
            1-nu+2*alpha,             # low angular interval
            F(4, 3)+q,                # discrepancy and ties
            1-nu+2*q+eps/3,
            1-nu+2*q+(eps-nu)/2,
            F(3, 2)+2*q,
        ]
        record("middle charge", charge, *(b-a/2 for b in losses))
        record("middle mass", 3*far, *losses)
    record("circular charge", charge, 1-nu+alpha, 1-nu+F(1, 3),
           (1-nu)*F(3, 2))
    record("outer charge", charge, 1+rin/2, 1+5*rout/2,
           core*(F(6, 5)-small), 7*far/2)
    record("outer mass", 3*far, 1+rin, 1+2*rout, core*F(6, 5))
    record("trial cost", trace, 7*far, F(16, 5), 2+5*far)
    tail = F(4, 15) if bad != "tail equality" else F(1, 4)
    probe = F(1, 3)
    record("exchange tails", small, F(3, 5), 2*tail, 1, 5*tail)
    record("probe omissions", small, 1-probe, 1, F(7, 10), 2*tail, 2*probe)
    for a in (-tail, F(0), F(1)):
        k = -a/2 if a >= 0 else -2*a
        q = a+k
        loss = min(1-q, 1-k-3*q/2)
        record("band conditions", 0, loss)
        record("variance cost", small, 3*q+k+loss-probe+min(0, k/2))
        record("kernel cost", small, 3*q+k+1-q)
    require(7-trace == F(9, 2) and (7-trace)/3 == F(3, 2), "units")
    return budgets


def endpoint(bad=""):
    # For an exactly affine radial action variable, integrate the staircase
    # directly. The two endpoint primitives retain all fractional cells.
    half = F(1, 2)
    shift = F(0) if bad == "Maslov" else half
    sign = -1 if bad == "shell sign" else 1

    def mu(x):
        return (x-floor(x+half))**2 - F(1, 12)

    def stair(x):
        m = max(0, floor(x+shift))
        return m*(x+shift) - F(m*(m+1), 2)

    tests = 0
    for i in range(537):
        x = F(i, 26)
        y = x + F(2+(i*17)%83, 14)
        err = -(stair(y)-stair(x)) + (y*y-x*x)/2
        require(err == sign*(mu(y)-mu(x))/2, "endpoint primitive")
        # Integrated shifted-floor lemma on complete cells, including d < 0.
        d = F((i % 23)-11, 47)
        require(stair(4+d)-stair(3+d)-(stair(F(4))-stair(F(3))) == d,
                "shifted index")
        tests += 1
    require(2 * (half**3/3 - half/12) == 0, "zero mean")
    # Derive the coefficient of mu from h^3 multiplicity and h/(2t).
    # pi/T is carried symbolically on both sides and cancels.
    for h in (F(1, 7), F(1, 31), F(1, 128)):
        for ell in range(1, 40):
            lam = h*(ell+half)
            require(lam**2-h*h/4 == h*h*ell*(ell+1), "Langer")
            radial = 2*h*h*lam*h
            physical = h**7*(2*ell+1)/h**3
            require(radial == physical, "shell weight")
    return tests


def solvable(bad=""):
    """Compare two exactly solvable spectra with independent angular sums."""
    half = F(1, 2)
    ties = 0
    checks = 0
    for m in (3, 7, 15, 23):
        h = F(1, m)
        for u in (F(0), half, F(1, 17), F(16, 17), F(3, 4)):
            # Shifted oscillator. Compare Cartesian degeneracies directly
            # with the classical radial integral and both trace endpoints.
            depth = 4*h*(m+u)
            cart = sum(comb(n+2, 2)*min(0, h*(2*n+3)-depth)
                       for n in range(2*m+5))
            radial = F(0)
            for ell in range(2*m+5):
                lam = h*(ell+half)
                s = (depth-2*lam)/(4*h)
                if s <= 0:
                    continue
                ties += int(s-floor(s) == half)
                mu = (s-floor(s+half))**2-F(1, 12)
                bottom = 0 if bad == "lost bottom" else -F(1, 12)
                radial += (2*ell+1)*(-2*h*s*s + 2*h*(mu-bottom))
            require(cart == radial, "oscillator trace")
            # Coulomb binding e+c with 1/(2h sqrt(e+c)) = m+u.
            # Strict count, including equality with the ionization threshold.
            y = m+u
            c = 1/(4*h*h*y*y)
            degenerate = sum(n*n for n in range(1, m+2) if 1/(4*h*h*n*n) > c)
            channels = 0
            for ell in range(m+2):
                s = y-ell-half
                below = max(0, -floor(-(s+half))-1)
                channels += (2*ell+1)*below
            require(channels == degenerate, "Coulomb index")
            checks += 2
    require(ties > 0, "threshold coverage")
    return checks, ties


def add(poly, power, value):
    poly[power] = poly.get(power, F(0)) + value
    if not poly[power]:
        del poly[power]


def normal_forms(bad=""):
    # First order coordinate variations in an arbitrary monomial basis.
    # Airy is g=d+2s*d'. Weber is g=b+2(a-y^2)d'-2yd.
    for n in range(45):
        d = F(1, (1 if bad == "Airy slope" else 2)*n+1)
        require(d+2*n*d == 1, "Airy pullback")
        for a in (F(0), F(3, 17), F(1, 2), F(5, 4)):
            # The coordinate transport in the Morse patch uses the
            # semicircle moments rather than the arcsine moments.
            flow = {}
            coeff = F(1)
            for r in range(n, 0, -2):
                add(flow, r-1, coeff/(r+2))
                coeff *= a*(r-1)/(r+2)
            left = {}
            for j, c in flow.items():
                if j:
                    add(left, j-1, a*j*c)
                add(left, j+1, -(j+(2 if bad == "Morse flow" else 3))*c)
            halfmoment = F(0) if n%2 else (
                a**(n//2)*F(comb(n, n//2), (n//2+1)*2**n))
            add(left, n, F(1))
            add(left, 0, -halfmoment)
            require(not left, "Morse transport")
            pol = {}
            degree = n
            rem = F(1)
            while degree >= 1:
                coef = -rem/(2*degree)
                add(pol, degree-1, coef)
                rem = -2*a*(degree-1)*coef
                degree -= 2
            b = rem if degree == 0 else F(0)
            # Independent arcsine moments, obtained by integrating even powers.
            moment = F(0) if n%2 else a**(n//2)*F(comb(n, n//2), 2**n)
            require(b == moment, "arcsine average")
            out = {}
            add(out, 0, b)
            for j, c in pol.items():
                if j:
                    add(out, j-1, 2*j*a*c)
                add(out, j+1, -2*j*c)
                add(out, j+1, (-1 if bad == "Weber drift" else -2)*c)
            require(out == {n: F(1)}, "Weber pullback")
    # Differentiate B^2 + u A^2 for A=Ai(-u), B=Ai'(-u).
    # Independent monomials u^i A^j B^k obey A'=-B and B'=u A.
    derivative = {}
    for i, j, k in ((0, 0, 2), (1, 2, 0)):
        if i:
            add(derivative, (i-1, j, k), i)
        if j:
            add(derivative, (i, j-1, k+1), -j)
        if k:
            add(derivative, (i+1, j+1, k-1), k)
    require(derivative == {(0, 2, 0): 1}, "Airy primitive")
    return 45


def volume(bad=""):
    # Equal-radius unit balls. Polynomial is overlap volume / pi.
    # Twice the cap of height 1-s/2 equals 2 integral_(s/2)^1 (1-x^2) dx.
    overlap = [F(4, 3), F(-1), F(0), F(1, 12)]
    for i in range(43):
        s = F(i, 21)
        cap = 2*(F(2, 3)-s/2+(s/2)**3/3)
        require(sum(v*s**j for j, v in enumerate(overlap)) == cap, "lens")
    integral = sum(v*2**(j+1)/(j+1) for j, v in enumerate(overlap))
    require(integral == 1, "ball decomposition")
    # h^4 X integral after canceling powers of pi, units p=1.
    pair = F(1) if bad == "double exchange" else F(1, 2)
    require(pair*4*4*integral/2**6 == F(1, 8), "Dirac coefficient")
    return integral


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def mv(a, x):
    return [dot(row, x) for row in a]


def transpose(a):
    return list(zip(*a))


def mul(a, b):
    return [[dot(row, col) for col in transpose(b)] for row in a]


def diff(a, b):
    return [[x-y for x, y in zip(u, v)] for u, v in zip(a, b)]


def tr(a):
    return sum(row[i] for i, row in enumerate(a))


def comm(a, b):
    return diff(mul(a, b), mul(b, a))


def eye(n, keep):
    return [[F(i == j and i in keep) for j in range(n)] for i in range(n)]


def lift(a, basis, bad=""):
    # Exterior-power derivative dGamma by explicit deletion and insertion.
    d = len(basis)
    out = [[F(0)]*d for _ in basis]
    index = {state: i for i, state in enumerate(basis)}
    for col, state in enumerate(basis):
        for j in state:
            rest = tuple(x for x in state if x != j)
            for i in range(len(a)):
                if i in rest or not a[i][j]:
                    continue
                crossings = state.index(j) + sum(x < i for x in rest)
                sign = 1 if bad == "CAR parity" else (-1)**crossings
                out[index[tuple(sorted(rest+(i,)))]][col] += sign*a[i][j]
    return out


def fermions(bad=""):
    # Five one-particle modes. Rational, generally noncommuting probes.
    n = 5
    basis = list(combinations(range(n), 2))
    p = eye(n, range(2))
    unit = eye(n, range(n))
    q = diff(unit, p)
    elementary = []
    for i in range(n):
        for j in range(n):
            a = [[F(0)]*n for _ in range(n)]
            a[i][j] = F(1)
            elementary.append(lift(a, basis))
    count = 0
    nonzero = 0
    for trial in range(9):
        x = [F((j+2)*(trial+2)%11-4) for j in range(n)]
        reflection = diff(unit, [[2*a*b/dot(x, x) for b in x] for a in x])
        probe = mul(mul(reflection, eye(n, range(1+trial%4))), reflection)
        require(mul(probe, probe) == probe, "ball projection")
        B = mul(mul(p, probe), q)
        Bstar = transpose(B)
        v = tr(mul(B, Bstar))
        b = lift(B, basis, bad)
        bs = transpose(b)
        N = lift(probe, basis, bad)
        Y = diff(b, bs)
        require(comm(b, bs) == lift(comm(B, Bstar), basis, bad), "CAR bracket")
        require(comm(Y, N) == lift(comm(diff(B, Bstar), probe), basis, bad),
                "number bracket")
        exchange = tr(mul(mul(probe, p), mul(probe, p)))
        require(v+exchange == tr(mul(probe, p)), "variance at reference")
        for case in range(6):
            if case == 0:
                state = [F(int(j == 0)) for j in range(len(basis))]
            else:
                state = [F((j*j+case*j+trial+1)%13-6) for j in range(len(basis))]
            norm = dot(state, state)

            def ex(a):
                return dot(state, mv(a, state))/norm

            gamma = [[ex(elementary[n*j+i]) for j in range(n)] for i in range(n)]
            require(tr(gamma) == 2, "particle count")
            holes = mul(mul(p, diff(unit, gamma)), p)
            part = mul(mul(q, gamma), q)
            g = ex(N)
            require(g == tr(mul(probe, gamma)), "one-body trace")
            pop = tr(mul(probe, part))
            vac = tr(mul(probe, holes))
            u2 = ex(mul(bs, b))
            nonzero += int(u2 > 0)
            require(u2 <= tr(mul(probe, p))*pop, "particle factor")
            require(u2 <= tr(mul(probe, q))*vac, "hole factor")
            require(ex(mul(b, bs)) <= v+u2, "reverse norm")
            offset = tr(mul(probe, diff(gamma, p)))
            direct = tr(mul(mul(probe, p), mul(probe, diff(gamma, p))))
            deficit = pop+vac
            predicted = 2*v + offset - deficit - 2*direct
            if bad == "missing holes":
                predicted += vac
            require(ex(comm(Y, N)) == predicted, "commutator defect")
            var = ex(mul(N, N))-g*g
            require(var >= ex(comm(Y, N))-ex(mul(transpose(Y), Y)), "square")
            if not case:
                require(var == v and var-g == -exchange, "reference equality")
            # Before bounding the mixed trace by the trace norm, in u<=sqrt(v).
            if u2 <= v:
                miss = -exchange-deficit-2*direct-(var-g)
                require(miss <= 0 or miss**2 <= 64*v*u2, "variance estimate")
            count += 1
    require(nonzero >= 12, "nontrivial sample")
    return count, nonzero


def main():
    margins = powers()
    print("PC-12918 | exact finite checks | rational arithmetic")
    for item in sorted(margins):
        print("PASS  %-24s minimum exponent margin %s" % (item, margins[item]))
    print("PASS  exact staircase integrals:", endpoint())
    print("PASS  solvable spectra: %d comparisons (%d oscillator threshold ties)"
          % solvable())
    print("PASS  Airy and Weber monomial degrees tested:", normal_forms())
    print("PASS  unit-ball overlap integral / pi:", volume())
    count, active = fermions()
    print("PASS  exterior-square states and probes: %d (%d nonzero pair norms)"
          % (count, active))
    tests = [
        (powers, "early switch", "deep applicability"),
        (powers, "deep omission", "deep layer"),
        (powers, "angular omission", "shallow trace"),
        (powers, "first order", "phase precision"),
        (powers, "tail equality", "exchange tails"),
        (endpoint, "Maslov", "endpoint primitive"),
        (endpoint, "shell sign", "endpoint primitive"),
        (solvable, "lost bottom", "oscillator trace"),
        (normal_forms, "Airy slope", "Airy pullback"),
        (normal_forms, "Morse flow", "Morse transport"),
        (normal_forms, "Weber drift", "Weber pullback"),
        (volume, "double exchange", "Dirac coefficient"),
        (fermions, "CAR parity", "CAR bracket"),
        (fermions, "missing holes", "commutator defect"),
    ]
    for check, change, expected in tests:
        try:
            check(change)
        except Failure as failure:
            if str(failure) != expected:
                raise
            print("REJECT %-22s failed %s" % (change, failure))
        else:
            raise Failure("surviving mutation: " + change)
    print("PASS  %d/%d deliberate mutations rejected" % (len(tests), len(tests)))
    print("Scope: finite algebra and error bookkeeping. Analytic proof requires review.")


if __name__ == "__main__":
    main()

