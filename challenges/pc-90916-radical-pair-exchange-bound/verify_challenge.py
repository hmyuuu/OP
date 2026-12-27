"""PC-90916. Offline, single-process, single-thread verification using only integers and fractions."""

from fractions import Fraction as F
from itertools import pairwise
from math import factorial


def check(test, reason):
    if not test:
        raise ArithmeticError(reason)


# Outward-rounded interval arithmetic. Endpoints are integers in units of 1/S.
S = 10**100


class Box:
    __slots__ = ("hi", "lo")

    def __init__(self, lo, hi):
        check(type(lo) is int and type(hi) is int and lo <= hi, "invalid interval")
        self.lo, self.hi = lo, hi

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, other):
        b = box(other)
        return Box(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-box(other))

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        b = box(other)
        p = [x * y for x in (self.lo, self.hi) for y in (b.lo, b.hi)]
        return Box(min(p) // S, -(-max(p) // S))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = box(other)
        check(b.lo > 0 or b.hi < 0, "division by interval containing zero")
        pairs = [(x * S, y) for x in (self.lo, self.hi) for y in (b.lo, b.hi)]
        return Box(min(x // y for x, y in pairs), max(-(-x // y) for x, y in pairs))

    def __rtruediv__(self, other):
        return box(other) / self

    def has_zero(self):
        return self.lo <= 0 <= self.hi

    def inside(self, lo, hi):
        return F(lo) * S < self.lo and self.hi < F(hi) * S

    def show(self, places=9):
        scale = 10**places

        def fmt(n):
            sign = "-" if n < 0 else ""
            return f"{sign}{abs(n) // scale}.{abs(n) % scale:0{places}d}"

        return f"[{fmt(self.lo * scale // S)}, {fmt(-(-self.hi * scale // S))}]"


def box(x):
    if isinstance(x, Box):
        return x
    q = F(x) * S
    return Box(q // 1, -(-q // 1))


def alternating(terms):
    """For the decreasing alternating series used below, bracket by successive sums."""
    terms = list(terms)
    check(all(a.lo >= b.hi > 0 for a, b in pairwise(terms)), "series terms")
    a = sum(t if i % 2 == 0 else -t for i, t in enumerate(terms[:-1]))
    b = a + (-1) ** (len(terms) - 1) * terms[-1]
    return Box(min(a.lo, b.lo), max(a.hi, b.hi))


def atan_recip(n, count):
    return alternating(box(F(1, (2 * j + 1) * n ** (2 * j + 1))) for j in range(count))


PI = 16 * atan_recip(5, 65) - 4 * atan_recip(239, 20)


def trig(theta, start):
    check(theta.inside(0, 1), "Taylor series domain")
    t = box(1) if start == 0 else theta
    terms = []
    for j in range(start, 54, 2):
        terms.append(t / factorial(j))
        t = t * theta * theta
    return alternating(terms)


def matvec(m, v):
    return [sum(a * b for a, b in zip(row, v)) for row in m]


def solve(m, v, *, positive=False):
    """Interval Gaussian elimination. Positive pivots certify SPD for symmetric input."""
    n = len(v)
    a = [row[:] + [b] for row, b in zip(m, v)]
    for i in range(n):
        if positive:
            check(a[i][i].lo > 0, "SLD map not certified positive")
        else:
            j = max(range(i, n), key=lambda k: abs(a[k][i].lo + a[k][i].hi))
            a[i], a[j] = a[j], a[i]
        check(not a[i][i].has_zero(), "uncertified pivot")
        for j in range(i + 1, n):
            t = a[j][i] / a[i][i]
            for k in range(i + 1, n + 1):
                a[j][k] = a[j][k] - t * a[i][k]
    x = [None] * n
    for i in reversed(range(n)):
        x[i] = (a[i][n] - sum(a[i][k] * x[k] for k in range(i + 1, n))) / a[i][i]
    check(all((a - b).has_zero() for a, b in zip(matvec(m, x), v)), "residual")
    return x


# Pauli products. Single-spin indices are I,X,Y,Z = 0,1,2,3.
def phase(a, b):
    if a == b or a == 0 or b == 0:
        return 0
    return 1 if (b - a) % 3 == 1 else -1


def operator(terms, *, comm=False):
    """Columns of i[H,.] or {H,.}/2 on the two-spin Pauli basis."""
    m = [[box(0)] * 16 for _ in range(16)]
    for p, c in terms.items():
        for q in range(16):
            k = (phase(p // 4, q // 4) + phase(p % 4, q % 4)) % 4
            factor = (0, -2, 0, 2)[k] if comm else (1, 0, -1, 0)[k]
            m[p ^ q][q] = m[p ^ q][q] + c * factor
    return m


def add(a, b):
    return [[x + y for x, y in zip(u, v)] for u, v in zip(a, b)]


def sensor(exchange, dipole, zeeman, hyperfine, sn, cs):
    """One spin-1/2 nucleus with only A_xx nonzero. Frequencies in rad/us."""
    # x_p = Tr(P_p rho), so rho = sum x_p P_p / 4. P_S=(II-XX-YY-ZZ)/4.
    ps = {0: 1, 5: -1, 10: -1, 15: -1}
    source = [box(ps.get(i, 0)) for i in range(16)]
    kb, kf, gamma = box("0.1"), box(1), box(1)
    loss = operator({p: kb * c / 4 for p, c in ps.items()})
    for i in range(16):
        weight = int(i // 4 != 0) + int(i % 4 != 0)
        loss[i][i] = loss[i][i] + kf + gamma * weight
    hx, hz = -zeeman * sn / 2, -zeeman * cs / 2
    deriv = operator({4: hz, 1: hz, 12: -hx, 3: -hx}, comm=True)
    x, dx = [box(0)] * 16, [box(0)] * 16
    # I_x commutes with every term. Equal nuclear weights, no coherences.
    for sign in (-1, 1):
        h = {
            5: (exchange + dipole) / 4,
            10: (exchange + dipole) / 4,
            15: (exchange - 2 * dipole) / 4,
            4: hx + sign * hyperfine / 4,
            1: hx,
            12: hz,
            3: hz,
        }
        m = add(loss, operator(h, comm=True))
        y = solve(m, source)
        dy = solve(m, [-a for a in matvec(deriv, y)])
        x = [a + b / 2 for a, b in zip(x, y)]
        dx = [a + b / 2 for a, b in zip(dx, dy)]

    def singlet(v):
        return sum(c * v[p] for p, c in ps.items()) / 4

    check((kf * x[0] + kb * singlet(x) - 1).has_zero(), "trace balance")
    check((kf * dx[0] + kb * singlet(dx)).has_zero(), "differentiated trace balance")
    check(x[0].lo > 0, "nonpositive trace")
    r = [a / x[0] for a in x]
    dr = [(a - b * dx[0]) / x[0] for a, b in zip(dx, r)]
    p, dp = singlet(r), singlet(dr)
    check(p.inside(0, 1), "invalid probability")
    cfi = dp * dp / (p * (1 - p))
    # L=sum l_j P_j. The factors 1/4 in sigma and its derivative cancel.
    jordan = operator(dict(enumerate(r)))
    sld = solve(jordan, dr, positive=True)
    qfi = sum(a * b for a, b in zip(sld, dr))
    # Independent contraction Tr(sigma L^2), with L^2 = {L,L}/2.
    squared = matvec(operator(dict(enumerate(sld))), sld)
    check((sum(a * b for a, b in zip(squared, r)) - qfi).has_zero(), "QFI identity")
    check(0 < cfi.lo <= cfi.hi < qfi.lo, "information bounds")
    return p, cfi, qfi, cfi / qfi


def constants():
    # CODATA 2022 table XXXIII. Treat published central values as nominal inputs.
    mu0, mub, h = (
        box("1.25663706127e-6"),
        box("9.2740100657e-24"),
        box("6.62607015e-34"),
    )
    g, field, r = box("2.0013"), box("50e-6"), box("17.2e-10")
    d = mu0 * (g * mub) * (g * mub) / (2 * h * r * r * r) / 10**6
    w = 2 * PI * g * mub * field / h / 10**6
    theta = PI * box("27.2") / 180
    return d, w, 2 * PI * 60, trig(theta, 1), trig(theta, 0)


def paper_to_card(j0):
    """Smith et al., Eq. (A4), evaluated at the reference separation r0."""
    return -2 * j0


def check_exchange():
    # 4 S_A.S_B in the product basis. Verify the gap without assuming its sign.
    m = [[1, 0, 0, 0], [0, -1, 2, 0], [0, 2, -1, 0], [0, 0, 0, 1]]
    singlet = [0, 1, -1, 0]
    triplets = [[1, 0, 0, 0], [0, 1, 1, 0], [0, 0, 0, 1]]
    check(matvec(m, singlet) == [-3 * x for x in singlet], "singlet energy")
    for t in triplets:
        check(matvec(m, t) == t, "triplet energy")

    def gap(j):
        return j * (F(1, 4) - F(-3, 4))

    # Entries in MHz after division by 2 pi. Multiplication by -2 reverses order.
    bound = F(50)
    image = sorted(paper_to_card(j) for j in (-bound, bound))
    check(image == [-100, 100] and bound / 2 == 25, "scan limits")
    for sign in (-1, 1):
        check(abs(paper_to_card(sign * bound / 2)) == bound, "included edge")
        check(
            abs(paper_to_card(sign * (bound / 2 + F(1, 100)))) > bound, "excluded edge"
        )
    j_fig3 = F(39)
    check(j_fig3 < bound and gap(paper_to_card(j_fig3)) == -78, "Fig. 3(b)")
    check(abs(paper_to_card(j_fig3)) > bound, "wrong admissibility")
    check(gap(j_fig3) != gap(paper_to_card(j_fig3)), "uncorrected gap")
    print("Exchange gap (triplet minus singlet) / (2 pi), MHz")
    print("paper [-50,50] -> card [-100,100]. Card [-50,50] -> paper [-25,25].")
    print("Fig. 3(b) reference J0/(2 pi) = 39 -> -78, outside card bound.")
    print("PASS: both signs at 25 map to the boundary, both at 25.01 are outside.")


def main():
    check_exchange()
    d, w, a, s, c = constants()
    check((s * s + c * c - 1).has_zero(), "trigonometry")
    check((d / (2 * PI)).inside("10.215", "10.225"), "dipolar scale")
    check((w / (2 * PI)).inside("1.4005", "1.4006"), "Zeeman scale")
    print(
        "Nominal frequencies d/(2 pi), omega/(2 pi) in MHz:",
        (d / (2 * PI)).show(),
        (w / (2 * PI)).show(),
    )
    print("Static one-nucleus test at 27.2 degrees. CFI, QFI per radian squared.")

    def run(label, j):
        check((j / (2 * PI)).inside(-50, 50), "exchange outside test class")
        result = sensor(j, d, w, a, s, c)
        print(label)
        for name, x in zip(("p_S", "CFI", "QFI", "CFI/QFI"), result):
            check((x.hi - x.lo) * 10**15 < S, "loose enclosure")
            print(f"  {name:7} {x.show(12)}")
        return result

    direct = run("Card J = -d", -d)
    _, _, fq, ratio = direct
    # Printed values of the one-nucleus control in #8879 and #7906.
    for x, value in zip(direct, ("0.327812", "0.037335", "0.097595", "0.382547")):
        check(
            x.inside(F(value) - F(1, 2000000), F(value) + F(1, 2000000)),
            "six-digit benchmark",
        )
    check(
        fq.inside("0.09755", "0.09765") and ratio.inside("0.3825", "0.3835"),
        "card rounding",
    )
    floor = F(1, 100)
    check(fq.lo > floor * S, "benchmark fails QFI floor")
    converted = run("Correct conversion J0 = d/2 -> J = -d", paper_to_card(d / 2))
    check(
        all((a - b).has_zero() for a, b in zip(direct, converted)),
        "conversion mismatch",
    )
    bad = run("Negative control: copy J0 = -d -> J = 2d", paper_to_card(-d))
    check(bad[2].inside("0.00008667", "0.00008668"), "unconverted QFI")
    check(bad[2].hi < floor * S, "uncorrected benchmark passed")
    check(fq.lo > 1000 * bad[2].hi, "QFI contrast")
    for label, j0 in (("change sign only", d), ("halve only", -d / 2)):
        q = sensor(paper_to_card(j0), d, w, a, s, c)[2]
        check(q.hi < floor * S, "partial correction passed")
        print(f"Negative control: {label}, QFI {q.show(12)}")
    print(
        "PASS: corrected value reproduces the benchmark, all three wrong mappings fail QFI >= 0.01."
    )
    # A deterministic perturbation test, with J tied to the perturbed d.
    radius = S // 10**6
    offset = Box(-radius, radius)
    dw, ww = d + offset, w + offset
    good_q = sensor(-dw, dw, ww, a, s, c)[2]
    bad_q = sensor(paper_to_card(-dw), dw, ww, a, s, c)[2]
    check(bad_q.hi < floor * S < good_q.lo, "floor test under perturbations")
    check(good_q.lo > 1000 * bad_q.hi, "contrast under perturbations")
    print("Independent +/- 1e-6 rad/us offsets on d and omega, J tied to d:")
    print("  QFI with conversion", good_q.show())
    print("  QFI without conversion", bad_q.show())
    print("PASS: QFI differs by more than 1000-fold throughout the box.")


if __name__ == "__main__":
    main()
