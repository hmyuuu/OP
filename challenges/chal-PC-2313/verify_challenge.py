"""Check the public PC-2313 counterexample offline with the standard library.

The exact calculation expands -p ln p for each marginal cell. The numerical
cross-check instead evaluates the four entropy expressions in bits directly.
No source data, random seeds or command-line arguments are needed.
"""

from collections import defaultdict
from decimal import Decimal, getcontext
from fractions import Fraction as Q

# Each weight is a + b*e. The words here use the paper's order (A,B,C,D).
# Kaced and Romashchenko, arXiv:1207.5742v4, Claim 4, page 11.
QUARTER = Q(1, 4)
PAPER = (
    ("0000", Q(0), 1),
    ("1100", Q(0), 1),
    ("0110", QUARTER, 0),
    ("1110", QUARTER, -1),
    ("0001", QUARTER, -1),
    ("1001", QUARTER, 0),
)
ROWS = [(w[2:] + w[:2], a, b) for w, a, b in PAPER]

# Positive entropy labels, negative entropy labels, in the card's order.
TERMS = {
    "g": (("AB", "CD"), ("ABC", "D")),
    "x": (("AB", "BC"), ("B", "ABC")),
    "y": (("AB", "AC"), ("A", "ABC")),
    "z": (("AD", "BD"), ("D", "ABD")),
}


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def marginal(labels):
    cells = defaultdict(lambda: (Q(0), Q(0)))
    indices = ["ABCD".index(c) for c in labels]
    for word, a, b in ROWS:
        key = "".join(word[i] for i in indices)
        u, v = cells[key]
        cells[key] = (u + a, v + b)
    return dict(cells)


def check_distribution():
    require(marginal("") == {"": (1, 0)}, "normalization")
    require(all(a >= 0 and a + b * QUARTER >= 0 for _, a, b in ROWS),
            "negative at an endpoint of [0,1/4]")
    require(len({w for w, _, _ in ROWS}) == 6, "support")
    require(marginal("CD") == {w: (QUARTER, 0) for w in ("00", "01", "10", "11")},
            "C and D must be independent fair bits")
    require(all(w[0] == "0" if w[3] == "0" else w[1] == "0" for w, _, _ in ROWS),
            "one of A and B must be deterministic given each value of D")
    print("PC-2313 | Claim 4 relabeled (C,D,A,B) -> (A,B,C,D)")
    print("Six nonnegative weights on [0,1/4], total mass 1.")
    print("C,D independent and fair. A=0 if D=0. B=0 if D=1. Thus z=0 exactly.")


def entropy_series(labels):
    """Coefficients in nats through degree 3 for e tending to zero from above."""
    # All positive intercepts and all slopes at zero intercept are powers of 2.
    log2 = {QUARTER: -2, Q(1, 2): -1, Q(1): 0, Q(2): 1}
    c = [Q(0)] * 6  # ln(2), e ln(2), e ln(e), e, e^2, e^3
    for a, b in marginal(labels).values():
        if a == 0:
            require(b > 0, "invalid zero-intercept cell")
            c[1] -= b * log2[b]
            c[2] -= b
        else:
            c[0] -= a * log2[a]
            c[1] -= b * log2[a]
            c[3] -= b
            c[4] -= b**2 / (2 * a)
            c[5] += b**3 / (6 * a**2)
    return c


def check_series():
    print("\nExact coefficients in nats (divide by ln(2) for bits)")
    print("       ln(2)  e*ln(2)  e*ln(e)        e      e^2      e^3")
    expected = {"g": (2, 4), "x": (0, 4), "y": (0, 4), "z": (0, 0)}
    for name, (pos, neg) in TERMS.items():
        coeffs = [sum(col[:2]) - sum(col[2:])
                  for col in zip(*(entropy_series(s) for s in pos + neg))]
        require(coeffs == [0, 0, 0, 0, *expected[name]], "series for " + name)
        print(name + "".join(f"{str(v):>9}" for v in coeffs))
    print("For fixed finite k1,k2,k3 the gap g-k1*x-k2*y-k3*z has positive")
    print("leading term 2*e^2/ln(2) in bits. All lower-order terms vanish.")


def dec(x):
    return Decimal(x.numerator) / Decimal(x.denominator)


def check_values():
    getcontext().prec = 75
    log2 = Decimal(2).ln()
    tol = Decimal("1e-62")
    print("\nDirect entropy check in bits")
    print("       e              g              x              y       z        g/(x+y)")
    for power in (3, 6, 10, 16, 24):
        e = Q(1, 2**power)

        def entropy(labels):
            cells = [dec(a + b*e) for a, b in marginal(labels).values()]
            return -sum(p * p.ln() for p in cells if p) / log2

        def f(s):
            u = dec(s)
            p = Decimal("0.5") + dec(e)/u
            return u * (1 + (p*p.ln() + (1-p)*(1-p).ln()) / log2)

        values = {}
        for name, (pos, neg) in TERMS.items():
            values[name] = sum(map(entropy, pos)) - sum(map(entropy, neg))
        g, x, y, z = (values[k] for k in "gxyz")
        lo, hi = f(1 - 2*e), f(1 + 2*e)
        require(max(abs(g-lo), abs(x-(lo-hi)/2), abs(x-y), abs(z)) < tol,
                "closed form at " + str(e))
        require(g*log2 >= 2*dec(e)**2 and 0 < x*log2 <= 8*dec(e)**3,
                "bounds at " + str(e))
        print(f"{str(e):>10}  {g:13.6E}  {x:13.6E}  {y:13.6E}       0  {g/(x+y):13.6f}")
    print("PASS: exact series and structural identities agree with direct entropies.")


if __name__ == "__main__":
    check_distribution()
    check_series()
    check_values()
