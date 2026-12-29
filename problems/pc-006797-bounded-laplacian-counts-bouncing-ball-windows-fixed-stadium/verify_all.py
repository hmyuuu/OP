"""Exact finite checks accompanying the partial result for PC-6797.

No spectral data, file access, networking, subprocesses or numerical libraries.
All noninteger scalar calculations use fractions. Failed checks are fatal
even when assertions have been disabled.
"""
from fractions import Fraction as F
from math import isqrt


class FailedCheck(Exception):
    pass


def require(condition, name):
    if not condition:
        raise FailedCheck(name)


# Gaussian rationals are pairs of fractions. No built-in complex arithmetic.
def z(x, y=0):
    return F(x), F(y)


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def neg(a):
    return -a[0], -a[1]


def mul(a, b):
    return a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0]


def norm(a):
    return a[0]**2 + a[1]**2


def div(a, b):
    return mul(a, (b[0]/norm(b), -b[1]/norm(b)))


def i_product(a):
    return -a[1], a[0]


def impedance(p, k, e, sigma):
    # e represents exp(2 i q w), sigma = 1 for D and -1 for N.
    se = mul(z(sigma), e)
    return div(mul(z(k, -p), add(z(1), se)), add(z(1), neg(se)))


def modal_signs(mutation):
    # Independent rational parametrizations for cos(2u), sin(2u) and exp(-2v).
    # The algebraic identity in (4) does not require independent variables
    # to correspond to the same physical length.
    count = 0
    for sigma in (1, -1):
        for a in range(-5, 6):
            x = F(a, 3)
            c, s = (1-x*x)/(1+x*x), 2*x/(1+x*x)
            require(c*c+s*s == 1, "circle")
            for p, k in ((F(16), F(1, 32)), (F(1, 32), F(16)),
                         (F(1), F(1)), (F(7, 3), F(3, 14))):
                for r in (F(1, 4096), F(1, 5), F(3, 4)):
                    t = impedance(p, k, z(r*c, r*s), sigma)
                    signed = 1 if mutation == "N-as-D" else sigma
                    numerator = p*(1-r*r) - signed*2*k*r*s
                    denominator = 1+r*r-2*sigma*r*c
                    require(-t[1]*denominator == numerator, "impedance identity")
                    count += 1
    return count


def form_identity(mutation):
    # (5)-(6) with two trace degrees of freedom, a symmetric real interior
    # matrix, and positive diagonal interior mass. Solve by Cramer's rule.
    count = 0
    for sigma in (1, -1):
        for A in (F(1), F(2), F(5)):
            for coupling in (F(-2), F(1, 3), F(3)):
                t = impedance(F(16), A/32, z(F(1, 9), F(2, 9)), sigma)
                u = impedance(A/32, F(16), z(0, F(1, 4096)), sigma)
                require(t[1] < 0 and u[1] < 0, "damping")
                a, d = add(z(-3, -2*A), t), add(z(5, -3*A), u)
                b = z(coupling)
                determinant = add(mul(a, d), neg(mul(b, b)))
                g, v = div(d, determinant), div(neg(b), determinant)
                require(add(mul(a, g), mul(b, v)) == z(1), "form row 1")
                require(add(mul(b, g), mul(d, v)) == z(0), "form row 2")
                dissipation = (2*A-t[1])*norm(g) + (3*A-u[1])*norm(v)
                if mutation == "lost-channel":
                    dissipation += u[1]*norm(v)
                require(g[1] == dissipation, "form dissipation")
                require(norm(g)*t[1]**2 <= 1, "inverse bound")
                count += 1
    return count


def scalar_certificates(mutation):
    # Reduction to endpoints, with monotonicities written in proof.md.
    # p >= 16, k >= 0 and v >= 3k/8 on the propagating side.
    require(16*F(3, 4) >= 2, "sinh linear minorant")
    # Divide the fifth Taylor term by k^2, leaving a positive multiple of k^3.
    coefficient = F(3, 4)**5 / 120
    if mutation == "weak-sinh":
        coefficient /= 4
    require(coefficient*16**3 >= 4, "sinh evanescent minorant")
    require(1+2+F(2**2, 2) > 3, "exp(2) > 3 gives tanh(1) > 1/2")
    require(F(3, 8)**2/2 >= F(1, 4)**2, "threshold v")
    # rho times pi times the Poisson density, u = 4x^2/rho^2 in [0,1].
    # 2/(1+u) decreases to 1, 8/(16+u) decreases from 1/2.
    image = 16 if mutation == "wrong-image" else 8
    require(F(2, 2)-F(image, 16) >= F(1, 2), "diameter minorant")
    for u in (F(j, 64) for j in range(65)):
        require(2/(1+u)-image/(16+u) >= F(1, 2), "diameter values")
    # k^2 = (sqrt(Delta^2+A^2)+Delta)/2, A <= Delta.
    require(1+1 <= (2*2**2-1)**2, "k <= 2 sqrt(Delta)")
    # Delta >= 2n, A <= sqrt(n). For n >= 256 use sqrt(n) <= n/16.
    require(1-F(1, 32) >= F(1, 4), "kappa lower bound")
    # (2 A) (4/p) = 16 k. Integration uses 2*kappa >= sqrt(Delta).
    require(16 * 2 * 4**2 == 512, "closed-channel integrated prefactor")
    return 7


def channel_sums(mutation):
    # Ceiling square roots of rational reciprocals on a 2^-40 grid.
    unit = 1 << 40
    count = 0
    for n in (16, 31, 256, 1025, 4096):
        upper, second = 0, 0
        for m in range(1, n):
            gap = n*n - m*m
            bound = n*(n-m)
            if mutation == "wrong-gap":
                bound = n*(n+m)
            require(gap >= bound, "transverse gap")
            u = isqrt(unit**2 // gap) + 1
            require((u-1)**2*gap <= unit**2 < u*u*gap, "root enclosure")
            upper += u
            second += (unit + gap-1)//gap
            count += 1
        require(upper <= 2*unit, "first channel sum")
        # Conservative dyadic grouping bound for the second sum.
        require(n*second <= (1+n.bit_length())*unit, "second channel sum")
    return count


def shifted_centers(mutation):
    # Endpoints for |sqrt(lambda)-n| <= 1/2, multiplied by four.
    total = 0
    offset = 2 if mutation == "too-wide-centers" else 1
    for n in (16, 32, 256, 1024):
        for j in range(1, n):
            low = (2*n-offset)**2 - 4*(n-j)**2
            high = 4*(n+j)**2 - (2*n+offset)**2
            require(low >= 2*n*j and high >= 4*n*j, "shifted channel gaps")
            total += 1
    # If p<1 and k>=16, p/k <= 1/16, so (p^2+2pk-k^2)/k^2 <= -1/2.
    require(F(1, 16)**2 + F(2, 16) - 1 <= F(-1, 2), "central decay")
    return total


def spectral_checks(mutation):
    count = 0
    for A in (F(1, 5), F(1), F(3), F(8)):
        # Endpoints and repeated eigenvalues included.
        shifts = (-2*A, -A, -A, -A/2, F(0), A/3, A, 2*A)
        pointwise = [A/(s*s+A*A) for s in shifts]
        for s, weight in zip(shifts, pointwise):
            mass = int(abs(s) <= A)
            factor = A if mutation == "half-window-weight" else 2*A
            require(mass <= factor*weight, "closed-window Poisson bound")
            count += 1
        require(sum(abs(s) <= A for s in shifts) == 6, "multiplicity")
        # Clipped flow formula (18), evaluated by two independent sweeps.
        start = [-3*A, -A, F(0), A/2, A, A, 4*A]
        end = [-4*A, -3*A, -A, -A, F(0), A, 2*A]
        def clip(x):
            return min(A, max(-A, x))
        total_drop = sum(clip(s)-clip(t) for s, t in zip(start, end))
        points = sorted(set(start + end + [-A, A]))
        area = F(0)
        for p, q in zip(points, points[1:]):
            mid = (p+q)/2
            if abs(mid) < A:
                area += (q-p)*(sum(t <= mid for t in end) -
                               sum(s <= mid for s in start))
        require(total_drop == area, "clipped spectral flow")
    return count


def rectangle_checks(mutation):
    # In units of pi, the inner and outer rectangles have aspect t and t+1.
    # Each enclosing pair certifies the true count at n=1 by min-max.
    count = 0
    for t, a in ((F(3, 2), F(1, 2)), (F(7, 4), F(2, 5)), (F(2), F(1, 3))):
        outer = t+1 if mutation != "enlarged-outer" else t+2
        e1_lower = 1+1/outer**2
        e1_upper = 1+1/t**2
        e2_lower = min(1+4/outer**2, 4+1/outer**2)
        require(1-a < e1_lower <= e1_upper <= 1+a < e2_lower,
                "one-mode bracket")
        count += 1
    # Union of half-rectangle lists in units of 1/t^2.
    ladder = []
    for j in range(1, 65):
        d = (2*j)**2
        neumann = (2*j-1)**2 if mutation != "duplicate-parity" else d
        ladder.extend((d, neumann))
    require(sorted(ladder) == [j*j for j in range(1, 129)], "parity ladder")
    require(min((2*j+1)*F(1, 4) for j in range(1, 128)) == F(3, 4),
            "ladder gap")
    return count


def cell_checks(mutation):
    # 2r+r^2 <= 3r, n^2+a <= 2n^2 at a fixed width for large n.
    require(3*2 <= 8, "window inflation")
    for beta in range(13):
        q = F(1, 16*9**beta)
        if mutation == "no-parent-decay":
            q = F(1, 4)
        require(4*q*9**beta < 1, "squared gauge ratio")
    # Test the conditioning argument on an adaptive 4-ary tree. The marked
    # child depends on the entire address of its parent.
    histogram = [1]
    nodes = [(0, 0)]
    for level in range(1, 8):
        nodes = [(4*a+b, hits+int(b == (a*a+level) % 4))
                 for a, hits in nodes for b in range(4)]
        histogram = [0]*(level+1)
        for _, hits in nodes:
            histogram[hits] += 1
        high = sum(histogram[(level+1)//2:])
        require(F(high, 4**level) <= 2**level * F(1, 4)**((level+1)//2),
                "parent conditioning")
    return len(nodes)


def angular_checks(mutation):
    count = 0
    for radius in (F(1), F(3, 2), F(2)):
        for j in range(-16, 17):
            X, P = F(1), F(j, 16)/radius
            for sigma in (-1, 1):
                zeros = 0
                for y in (-radius, radius):
                    u = X+sigma*y*P
                    require(u >= 0, "angular support")
                    if u == 0:
                        zeros += 1
                        continue
                    sign = 1 if mutation == "reverse-wall" else -1
                    value = P/u + sign*sigma*y/radius**2
                    require(value == -sigma*y*X/(radius**2*u), "wall sign")
                    require(value*sigma*y < 0, "disjoint angular supports")
                    count += 1
                require(zeros <= 1, "opposite walls")
        # The derivative gain used in the return-state argument.
        b = 1/(8*radius)
        require(1/(2*radius)-2*b == 1/(4*radius), "phase derivative")
    # Rational points Q^2 + hP^2 = 1 chosen with h=1/16 on the band.
    points = []
    h = F(1, 16)
    for j in range(-4, 5):
        t = F(j, 16)
        p, q = 8*t/(1+t*t), (1-t*t)/(1+t*t)
        require(h*p*p <= F(1, 4) and q*q == 1-h*p*p, "band parametrization")
        points.append((p, q))
    for p, q in points:
        for pp, qq in points:
            b = (q-qq)/h
            sign = -1 if mutation == "sylvester-sign" else 1
            require((q+sign*qq)*b == -(p*p-pp*pp), "projected anticommutator")
    return count


def guide_checks(mutation):
    # In C1, the real multiplier combines |q|^2 with Re(q^2).
    # In C2, compare the two off-diagonal Hermitian forms after
    # removing the common matrix element of y^2.
    total = 0
    for m in range(1, 13):
        x = F(m, 3)
        p, k = x*x, 1/(2*x*x)
        q = z(p, k)
        require(norm(q)+mul(q, q)[0] == 2*p*p, "rotation energy")
        for l in range(1, 13):
            y = F(l, 3)
            pp, kk = y*y, 1/(2*y*y)
            diff = z((p+pp)/2-x*y, (kk-k)/2)
            require(diff == z((x-y)**2/2, (kk-k)/2), "Hermitian correction")
            total += 1
    # At the upper endpoint the two waves have opposite signs. After
    # dividing out sqrt(2/pi), the limiting coefficient is 1-1/sqrt(3).
    # Enclose sqrt(3) with rational endpoints.
    lo, hi = F(1732, 1000), F(1733, 1000)
    require(lo*lo < 3 < hi*hi, "sqrt(3) enclosure")
    sign = 1 if mutation == "same-endpoint-sign" else -1
    require(1+sign == 0, "arc endpoint cancellation")
    require(F(2, 5) < 1-1/lo < 1-1/hi < F(1, 2), "threshold coefficient")
    return total


SUITES = (
    ("impedance values", modal_signs),
    ("coupled form solves", form_identity),
    ("scalar estimate groups", scalar_certificates),
    ("outward-rounded channel terms", channel_sums),
    ("shifted pairs of channel gaps", shifted_centers),
    ("spectral weights plus clipped flows", spectral_checks),
    ("exact stadium counts at n=1 plus parity lists", rectangle_checks),
    ("adaptive tree leaves plus gauge tests", cell_checks),
    ("wall directions plus projected commutators", angular_checks),
    ("guide matrix entries plus endpoint cancellation", guide_checks),
)

MUTATIONS = (
    (modal_signs, "N-as-D", "impedance identity"),
    (form_identity, "lost-channel", "form dissipation"),
    (scalar_certificates, "weak-sinh", "sinh evanescent minorant"),
    (scalar_certificates, "wrong-image", "diameter minorant"),
    (channel_sums, "wrong-gap", "transverse gap"),
    (shifted_centers, "too-wide-centers", "shifted channel gaps"),
    (spectral_checks, "half-window-weight", "closed-window Poisson bound"),
    (rectangle_checks, "enlarged-outer", "one-mode bracket"),
    (rectangle_checks, "duplicate-parity", "parity ladder"),
    (cell_checks, "no-parent-decay", "squared gauge ratio"),
    (angular_checks, "reverse-wall", "wall sign"),
    (angular_checks, "sylvester-sign", "projected anticommutator"),
    (guide_checks, "same-endpoint-sign", "arc endpoint cancellation"),
)


def main():
    print("PC-6797 | Partial Result | exact finite checks")
    for label, check in SUITES:
        amount = check(None)
        print("PASS", label, amount)
    for check, mutation, expected in MUTATIONS:
        try:
            check(mutation)
        except FailedCheck as exc:
            if str(exc) != expected:
                raise
            print("REJECT", mutation, "|", expected)
        else:
            raise FailedCheck("surviving mutation " + mutation)
    print("PASS", len(SUITES), "suites and", len(MUTATIONS), "negative controls")
    print("The checks are finite. The analytic proof requires review.")


if __name__ == "__main__":
    main()

