"""Exact finite checks for PC-15850. Run with python3 -I -B verify_all.py.

Only in-memory, single-threaded operations. A polynomial is a sparse dictionary
in u1,u2,v1,v2. All coefficients are in Q(sqrt(3)). The linear-frequency
norm check also handles sqrt(2), using integers. See proof.md for the passage
from finite jets to the germ and the all-orders nonintegrability proof.
"""

from itertools import product
from math import comb, gcd
from typing import NamedTuple


class Failed(Exception):
    """A mathematical check failed."""


def check(condition, label):
    if not condition:
        raise Failed(label)


class K:
    """(a + b sqrt(3))/d in canonical form."""

    __slots__ = ("a", "b", "d")

    def __init__(self, a, b=0, d=1):
        if not d:
            raise ZeroDivisionError
        g = gcd(a, b, d)
        if d < 0:
            g = -g
        self.a, self.b, self.d = a // g, b // g, d // g

    def __bool__(self):
        return bool(self.a or self.b)

    def __eq__(self, y):
        if isinstance(y, int):
            return self.b == 0 and self.a == self.d * y
        if not isinstance(y, K):
            return NotImplemented
        return self.a == y.a and self.b == y.b and self.d == y.d

    def __neg__(self):
        return K(-self.a, -self.b, self.d)

    def __add__(self, y):
        if isinstance(y, int):
            return K(self.a + self.d * y, self.b, self.d)
        d, e = self.d, y.d
        return K(self.a * e + y.a * d, self.b * e + y.b * d, d * e)

    __radd__ = __add__

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        if isinstance(y, int):
            return K(self.a * y, self.b * y, self.d)
        return K(self.a * y.a + 3 * self.b * y.b,
                 self.a * y.b + self.b * y.a, self.d * y.d)

    __rmul__ = __mul__

    def reciprocal(self):
        return K(self.a * self.d, -self.b * self.d,
                 self.a * self.a - 3 * self.b * self.b)

    def __truediv__(self, y):
        if isinstance(y, int):
            return K(self.a, self.b, self.d * y)
        return self * y.reciprocal()

    def __rtruediv__(self, y):
        return self.reciprocal() * y

    def __pow__(self, n):
        if n < 0:
            return self.reciprocal() ** (-n)
        base, out = self, K(1)
        while n:
            if n & 1:
                out = out * base
            n //= 2
            if n:
                base = base * base
        return out

    def positive(self):
        if self.a >= 0 and self.b >= 0:
            return bool(self)
        if self.a <= 0 and self.b <= 0:
            return False
        return (self.a > 0) == (self.a**2 > 3 * self.b**2)


ROOT = K(0, 1)
ONE = K(1)
CAP = 15                  # last transverse map degree
ENERGY = CAP + 1          # maps have zero constant term
PULLBACK = CAP - 1        # differentiated maps
ZERO_EXP = (0, 0, 0, 0)
UNIT = {ZERO_EXP: ONE}


class Mode(NamedTuple):
    a: int
    b: int
    t: K
    rho: K

    @property
    def degree(self):
        return self.a + self.b


def modes(count):
    a, b = 1, 0
    out = []
    for n in range(1, count + 1):
        a, b = 2*a + 3*b, a + 2*b
        t = K(a, -b)
        out.append(Mode(a, b, t, t / (2**(n+4) * (a+b)**2)))
    return out


def weights(lam, second_sign=1):
    return 1 - lam*lam, ROOT * (1 + second_sign*lam*lam)


def arithmetic(data):
    count = 0
    for a, b, c in product(range(-8, 9), repeat=3):
        if not (a or b or c):
            continue
        # First pair the two signs of sqrt(2), then those of sqrt(3).
        norm = ((a+b*ROOT)**2 - 2*c*c) * ((a-b*ROOT)**2 - 2*c*c)
        integer = (a*a+3*b*b-2*c*c)**2 - 12*a*a*b*b
        check(norm == integer and integer != 0, "frequency norm")
        count += 1
    previous = ONE
    budget = K(0)
    for n, m in enumerate(data, 1):
        a, b, t, rho = m
        check(a*a - 3*b*b == 1 and (a+b) % 2 == 1, "Pell parity")
        check(t == (2-ROOT)**n and (previous-t).positive() and t.positive(),
              "pole sequence")
        previous = t
        check(t * (a+b*ROOT) == 1, "divisor factor")
        budget += 2*rho*m.degree**2 / t
        check(budget + ONE / 2**(n+3) == ONE/8, "contraction with tail")
        A, B = weights(t)
        check(A.positive() and B.positive() and a*A == b*B, "resonance")
        # Matrix of a*d1-b*d2 on degree r, using Y1^j Y2^(r-j).
        # The minor on columns 1..r is triangular with diagonal a*j.
        for r in range(1, 9):
            coeff = [comb(r, j) * A**j * B**(r-j) for j in range(r+1)]
            for j in range(r):
                check(a*(j+1)*coeff[j+1] == b*(r-j)*coeff[j] and a*(j+1),
                      "one-dimensional kernel")
    return count


def mono(exponent, c=ONE):
    check(len(exponent) == 4, "four transverse exponents")
    return {exponent: c} if c else {}


def add(*polys):
    out = {}
    for p in polys:
        for e, c in p.items():
            if e in out:
                c = c + out[e]
            if c:
                out[e] = c
            else:
                out.pop(e, None)
    return out


def scale(p, c):
    return {e: a*c for e, a in p.items()} if c else {}


def mul(p, q, cap):
    if not p or not q:
        return {}
    out = {}
    terms = [(sum(e), e, c) for e, c in q.items()]
    terms.sort(key=lambda row: row[0])
    for x, a in p.items():
        room = cap - sum(x)
        for degree, y, b in terms:
            if degree > room:
                break
            e = (x[0]+y[0], x[1]+y[1], x[2]+y[2], x[3]+y[3])
            c = a*b
            out[e] = out[e] + c if e in out else c
    return {e: a for e, a in out.items() if a}


def power(p, k, cap):
    out = UNIT
    for _ in range(k):
        out = mul(out, p, cap)
    return out


def part(p, degree):
    return {e: a for e, a in p.items() if sum(e) == degree}


def through(p, degree):
    return {e: a for e, a in p.items() if sum(e) <= degree}


def derivative(p, j):
    out = {}
    for e, a in p.items():
        if e[j]:
            key = list(e)
            key[j] -= 1
            out[tuple(key)] = a * e[j]
    return out


def swap(p):
    return {e[2:]+e[:2]: a for e, a in p.items()}


X = tuple(mono(tuple(int(k == j) for k in range(4))) for j in range(4))
Y = (mul(X[0], X[2], 2), mul(X[1], X[3], 2))
SIGNS = (1, -1)


def linear_form(pair, coeff):
    return add(*(scale(p, a) for p, a in zip(pair, coeff, strict=True)))


def shear(y, mode, cap, sign=-1):
    a, b = mode.a, mode.b
    common = mul(power(y[0], a-1, cap), power(y[1], b-1, cap), cap)
    return (scale(mul(common, y[1], cap), a),
            scale(mul(common, y[0], cap), sign*b))


def regular(base, opposite, data, k, uncoupled=False):
    return tuple(add(base[i], *(
        scale(pair[i], -ONE / (data[k].t + data[j].t))
        for j, pair in enumerate(opposite) if not uncoupled or j == k
    )) for i in range(2))


def solve(data, sign=-1, uncoupled=False):
    """Equation (4) by homogeneous degree. Both sides use only older jets."""
    R = [({}, {}) for _ in data]
    S = [({}, {}) for _ in data]
    for d in range(2, CAP+1):
        for k, mode in enumerate(data):
            if mode.degree > d+1:
                continue
            for base, out, opp in ((X[:2], R, S), (X[2:], S, R)):
                y = regular(base, opp, data, k, uncoupled)
                f = shear(y, mode, d, sign)
                out[k] = tuple(add(out[k][i], scale(part(f[i], d), mode.rho))
                               for i in range(2))
    return R, S


def evaluate(data, residues, lam):
    R, S = residues
    def series(seq, i, sign, order):
        return add(*(scale(pair[i], sign / (lam-sign*m.t)**order)
                     for m, pair in zip(data, seq, strict=True)))
    F = tuple(add(X[j], series(S if j < 2 else R, j % 2,
                              -1 if j < 2 else 1, 1)) for j in range(4))
    dlam = tuple(scale(series(S if j < 2 else R, j % 2,
                              -1 if j < 2 else 1, 2), -1) for j in range(4))
    return F, dlam


def actions(F):
    return tuple(mul(F[i], F[i+2], ENERGY) for i in range(2))


def local_checks(data, residues, second_sign=1):
    R, S = residues
    for k, mode in enumerate(data):
        for base, pole, opp in ((X[:2], R, S), (X[2:], S, R)):
            y = regular(base, opp, data, k)
            target = tuple(scale(p, mode.rho) for p in shear(y, mode, CAP))
            check(pole[k] == target, "coupled shear")
            res = tuple(mul(y[i], pole[k][i], ENERGY) for i in range(2))
            check(not linear_form(res, weights(mode.t, second_sign)),
                  "energy residue")
            M = mono((mode.a, mode.b, 0, 0))
            if base == X[2:]:
                M = swap(M)
            expected = (scale(M, mode.rho * mode.a), scale(M, -mode.rho * mode.b))
            check(tuple(part(p, mode.degree) for p in res) == expected
                  and bool(expected[0]), "surviving action residue")
        check(tuple(swap(p) for p in R[k]) == S[k], "reality")


def symplectic(F):
    jac = [[derivative(p, j) for j in range(4)] for p in F]
    for j in range(4):
        for k in range(j+1, 4):
            terms = []
            for i, eps in enumerate(SIGNS):
                terms.append(scale(mul(jac[i][j], jac[i+2][k], PULLBACK), eps))
                terms.append(scale(mul(jac[i][k], jac[i+2][j], PULLBACK), -eps))
            target = scale(UNIT, SIGNS[j]) if k == j+2 else {}
            check(add(*terms) == target, "transverse two-form")
    return jac


def lift(jac, dlam, sign=1):
    eta = []
    for k in range(4):
        terms = []
        for i, eps in enumerate(SIGNS):
            terms.append(scale(mul(dlam[i], jac[i+2][k], CAP), eps))
            terms.append(scale(mul(dlam[i+2], jac[i][k], CAP), -eps))
        eta.append(add(*terms))
    radial = add(*(mul(X[j], eta[j], CAP+1) for j in range(4)))
    primitive = {e: c / sum(e) for e, c in radial.items()}
    check(bool(primitive) and all(sum(e) >= 3 for e in primitive), "primitive order")
    for k in range(4):
        check(eta[k] == scale(derivative(primitive, k), sign), "lift sign")
    return len(primitive)


def reality(F, reflected):
    check(tuple(swap(p) for p in F[:2]) == reflected[2:] and
          tuple(swap(p) for p in F[2:]) == reflected[:2], "reflection")


def jets(data, residues):
    # The common denominator of each dU wedge dV or U_j V_j is
    # product(lambda^2-t_i^2). Clearing it leaves degree <= 4 for
    # the symplectic identity and <= 6 for the energy identity.
    check(len(data) == 2, "interpolation degree")
    values, energies, counts = {}, {}, []
    for x in range(-3, 4):
        lam = K(x)
        F, dlam = evaluate(data, residues, lam)
        counts.append(lift(symplectic(F), dlam))
        values[x] = F
        energies[x] = linear_form(actions(F), weights(lam))
        check(part(energies[x], 2) == linear_form(Y, weights(lam)), "quadratic part")
    E0 = energies[0]
    E1 = scale(add(energies[1], scale(energies[-1], -1)), ONE/2)
    E2 = linear_form(Y, (-1, ROOT))         # coefficient at infinity
    for x in values:
        reality(values[x], values[-x])
        check(energies[x] == add(E0, scale(E1, x), scale(E2, x*x)),
              "energy interpolation")
    return values, len(E0), len(E1), counts[3]


def first_difference(data, F, old, lam):
    mode = data[-1]
    a, b, t, rho = mode
    lead = tuple(scale(p, -rho/(lam+t)) for p in shear(X[2:], mode, CAP))
    lead += tuple(scale(p, rho/(lam-t)) for p in shear(X[:2], mode, CAP))
    for new, prev, expected in zip(F, old, lead, strict=True):
        check(through(add(new, scale(prev, -1)), mode.degree-1) == expected,
              "first map difference")
    diff = add(linear_form(actions(F), weights(lam)),
               scale(linear_form(actions(old), weights(lam)), -1))
    # D_n(lambda) has been divided by its two linear factors here.
    M = mono((a, b, 0, 0))
    wanted = add(scale(M, -rho*(lam+t)/t), scale(swap(M), rho*(lam-t)/t))
    check(through(diff, mode.degree) == wanted, "first energy difference")
    if len(data) == 2:
        check(bool(part(diff, mode.degree+1)), "nonzero mixed energy jet")


def restrict(F, line):
    """Substitute a curve with zero constant term, using u1 as curve variable."""
    cache = {ZERO_EXP: UNIT}

    def monomial(e):
        if e not in cache:
            j = next(j for j in range(4) if e[j])
            prev = list(e)
            prev[j] -= 1
            cache[e] = mul(monomial(tuple(prev)), line[j], CAP)
        return cache[e]

    return tuple(add(*(scale(monomial(e), c) for e, c in p.items())) for p in F)


def inverse_one(line, mode, lam):
    # Solve (3)-(4) for the input of F_1 given its output on a line.
    t, rho = mode.t, mode.rho
    R, S = ({}, {}), ({}, {})
    for _ in range(CAP-1):
        u = tuple(add(line[i], scale(S[i], ONE/(lam+t)-ONE/(2*t))) for i in range(2))
        v = tuple(add(line[i+2], scale(R[i], -ONE/(lam-t)-ONE/(2*t))) for i in range(2))
        R = tuple(scale(p, rho) for p in shear(u, mode, CAP))
        S = tuple(scale(p, rho) for p in shear(v, mode, CAP))
    return (tuple(add(line[i], scale(S[i], ONE/(lam+t))) for i in range(2))
            + tuple(add(line[i+2], scale(R[i], -ONE/(lam-t))) for i in range(2)))


def odd_test(data, old, F, lam, direction=-1):
    # Independently substitute F_1^{-1}, then test (10) for
    # P_r=(Y1+2Y2)^r with arbitrary nonzero higher even-action terms.
    a, b, t, rho = data[1]
    delta = a+b-2
    for point in ((1, -2, 3, 2), (2, 1, -1, 3)):
        line = tuple(scale(X[0], c) for c in point)
        preimage = inverse_one(line, data[0], lam)
        check(restrict(old, preimage) == line, "finite inverse")
        J = actions(restrict(F, preimage))
        y = linear_form(J, (1, 2))
        z = linear_form(J, (-3, 1))
        u1, u2, v1, v2 = point
        pole = rho * (u1**a*u2**b/(lam-t) - v1**a*v2**b/(lam+t))
        for r in range(1, 4):
            d = 2*r+delta
            check(d <= ENERGY and d % 2 == 1, "odd jet degree")
            expr = add(power(y, r, d), scale(power(z, r+1, d), 7),
                       scale(power(y, r+2, d), -5))
            expected = pole * (a+direction*2*b)*r*(u1*v1+2*u2*v2)**(r-1)
            check(expected and part(expr, d) == mono((d, 0, 0, 0), expected),
                  "odd obstruction")


def reject(name, expected, operation):
    try:
        operation()
    except Failed as err:
        if str(err) != expected:
            raise
        print("REJECT", name, "->", err)
    else:
        raise Failed("mutation escaped detection: " + name)


def main():
    data = modes(48)
    box = arithmetic(data)
    print("PC-15850 | exact integers and Q(sqrt(3))")
    print("PASS frequency norm on", box, "nonzero integer triples")
    print("PASS 48 Pell pairs, exact tail to 1/8, kernel degrees 1..8")
    data = data[:2]
    check([m.degree for m in data] == [3, 11], "mode degrees")
    old_res = solve(data[:1])
    residues = solve(data)
    local_checks(data[:1], old_res)
    local_checks(data, residues)
    print("PASS coupled residues, energy cancellation and nonzero action poles")
    maps, n0, n1, nprim = jets(data, residues)
    print("PASS 7 parameter values | map degree", CAP, "| two-form degree", PULLBACK)
    print("PASS polynomial energy through degree", ENERGY, "| terms E0/E1", n0, n1)
    print("PASS lifted primitive and reflection | primitive terms at zero", nprim)
    old = {}
    for x in (0, 2):
        lam = K(x)
        old[x], _ = evaluate(data[:1], old_res, lam)
        first_difference(data[:1], old[x], X, lam)
        first_difference(data, maps[x], old[x], lam)
        odd_test(data, old[x], maps[x], lam)
    print("PASS first differences, mixed degree 12, inverse and odd degrees 11/13/15")

    bad = [data[0]._replace(t=data[0].t + ONE/100), data[1]]
    reject("shift first pole", "pole sequence", lambda: arithmetic(bad))
    reject("reverse shear component", "transverse two-form",
           lambda: symplectic(evaluate(data, solve(data, sign=1), K(0))[0]))
    reject("drop cross coupling", "coupled shear",
           lambda: local_checks(data, solve(data, uncoupled=True)))
    reject("reverse second frequency curvature", "energy residue",
           lambda: local_checks(data, residues, second_sign=-1))
    reject("omit parameter reflection", "reflection", lambda: reality(maps[2], maps[2]))
    F, dlam = evaluate(data, residues, K(0))
    reject("reverse phase correction", "lift sign",
           lambda: lift(symplectic(F), dlam, sign=-1))
    reject("wrong resonance direction", "odd obstruction",
           lambda: odd_test(data, old[0], maps[0], K(0), direction=1))
    print("PASS all finite checks and 7 negative controls")


if __name__ == "__main__":
    main()
