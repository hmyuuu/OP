#!/usr/bin/env python3
"""Exact verifier for the challenge to PC-15867 (visibilities of Gaussian states).

Card claim under test: for mixed two-particle states a "weaker relation such as
V^2 + D^2 <= 1" holds, and for pure states an "exact relation summing to one"
survives. The card asks for both without the limit a -> infinity.

Method. Symmetric slits, h1 = h2 = 1 (rescaling a covers every h). Four Gaussian
packets sit at m in {+1,-1}^2. A state is a coefficient matrix rho[m][m'].
In wavenumber space the packets differ only by phases, so
    P(k1,k2) = G(k1,k2) * sum_{m,m'} rho[m][m'] exp(-i (m-m').k),
where G is the product Gaussian with variance a on each axis.
A Gaussian average of exp(-i w k) is exp(-a w^2 / 2). Put q = exp(-a).
Every marginal is then G * (finite cosine series) with coefficients polynomial
in q. The fringe contrast is (max - min)/(max + min) of that series.
No floating-point number enters a check. Python standard library only.
"""
import random
import sys
from fractions import Fraction as F

CHECKS = 0


def check(name, ok):
    global CHECKS
    if not ok:
        print("FAIL  " + name)
        print("RESULT: CHALLENGE NOT CONFIRMED")
        sys.exit(1)
    CHECKS += 1
    print("PASS  [%02d] %s" % (CHECKS, name))


# ---------------------------------------------------------------- polynomials
class Poly:
    """Polynomial in q with rational coefficients."""

    def __init__(self, terms):
        self.t = {e: F(c) for e, c in terms.items() if c != 0}

    def __add__(self, other):
        out = dict(self.t)
        for e, c in other.t.items():
            out[e] = out.get(e, F(0)) + c
        return Poly(out)

    def __mul__(self, other):
        out = {}
        for e, c in self.t.items():
            for f, d in other.t.items():
                out[e + f] = out.get(e + f, F(0)) + c * d
        return Poly(out)

    def __eq__(self, other):
        return self.t == other.t

    def at(self, q):
        return sum((c * q ** e for e, c in self.t.items()), F(0))


ZERO, ONE = Poly({}), Poly({0: 1})

# --------------------------------------------------------------------- states
SITES = [(1, 1), (-1, -1), (1, -1), (-1, 1)]


def source_state(c, s):
    """Coefficient matrix of the source's pure state, Eq. (1), c=cos 2xi, s=sin 2xi.

    Weight A on (+,+),(-,-) and C on (+,-),(-,+):
    A^2=(1+s)/2, C^2=(1-s)/2, A*C=c/2. The matrix is scaled by 1/2 so that its
    trace is one. All entries are rational."""
    c, s = F(c), F(s)
    assert c * c + s * s == 1
    val = {("A", "A"): (1 + s) / 4, ("C", "C"): (1 - s) / 4,
           ("A", "C"): c / 4, ("C", "A"): c / 4}
    kind = ["A", "A", "C", "C"]
    return [[val[kind[i], kind[j]] for j in range(4)] for i in range(4)]


def marginals(rho):
    """Cosine series {harmonic: Poly(q)} for k1, k2, k+ and k-."""
    out = {"k1": {}, "k2": {}, "k+": {}, "k-": {}}
    for i, m in enumerate(SITES):
        for j, n in enumerate(SITES):
            d1, d2 = m[0] - n[0], m[1] - n[1]
            # (kept harmonic, exponent of q from the integrated direction)
            parts = {
                "k1": (d1 // 2, F(d2 * d2, 2)),
                "k2": (d2 // 2, F(d1 * d1, 2)),
                "k+": ((d1 + d2) // 2, F((d1 - d2) ** 2, 4)),
                "k-": ((d1 - d2) // 2, F((d1 + d2) ** 2, 4)),
            }
            for key, (harm, expo) in parts.items():
                assert expo.denominator == 1
                h = abs(harm)
                out[key][h] = out[key].get(h, ZERO) + Poly({int(expo): rho[i][j]})
    return out


def norm(rho, q):
    """Integral of P(k1,k2)."""
    tot = F(0)
    for i, m in enumerate(SITES):
        for j, n in enumerate(SITES):
            w2 = (m[0] - n[0]) ** 2 + (m[1] - n[1]) ** 2
            tot += rho[i][j] * q ** (w2 // 2)
    return tot


def series_at(series, q):
    return [series.get(h, ZERO).at(q) for h in range(3)]


def contrast(f):
    """Exact (max-min)/(max+min) of f0 + f1 cos t + f2 cos 2t over all t."""
    f0, f1, f2 = f
    g = lambda x: f0 + f1 * x + f2 * (2 * x * x - 1)
    cand = [g(F(1)), g(F(-1))]
    if f2 != 0 and abs(f1) <= 4 * abs(f2):
        cand.append(g(-f1 / (4 * f2)))
    hi, lo = max(cand), min(cand)
    assert lo >= 0 and hi > 0
    return (hi - lo) / (hi + lo)


def visibilities(rho, q):
    m = marginals(rho)
    v = {key: contrast(series_at(m[key], q)) for key in m}
    return max(v["k1"], v["k2"]), abs(v["k+"] - v["k-"]), v


def total(rho, q):
    V, D, _ = visibilities(rho, q)
    return V * V + D * D


def mix(parts, q):
    """Mixture of coefficient matrices; each part is normalized first."""
    out = [[F(0)] * 4 for _ in range(4)]
    for w, r in parts:
        z = norm(r, q)
        for i in range(4):
            for j in range(4):
                out[i][j] += F(w) * r[i][j] / z
    return out


def paper_formula(c, s, q):
    """Source Eqs. (11), (20), (21) at h1 = h2 = 1."""
    c, s = F(c), F(s)
    V = abs(q ** 2 + c) / (1 + q ** 2 * c)
    vs = lambda t: abs(1 + 2 * q * c + t * s) / (2 + 2 * q * c + q ** 4 * (1 - t * s))
    return V, abs(vs(1) - vs(-1))


# ----------------------------------------------------------------- parameters
Q = F(1, 8)                       # q = exp(-a), so a = ln 8
MAXENT = source_state(0, 1)       # xi = pi/4, maximally correlated
ANTI = source_state(0, -1)        # xi = 3 pi/4
NOISE = [[F(1, 4) if i == j else F(0) for j in range(4)] for i in range(4)]
ANGLES = [(F(1), F(0)), (F(-1), F(0)), (F(0), F(1)), (F(0), F(-1))]
for (x, y, z) in [(3, 4, 5), (5, 12, 13), (8, 15, 17), (7, 24, 25), (20, 21, 29)]:
    for sx in (1, -1):
        for sy in (1, -1):
            ANGLES += [(F(sx * x, z), F(sy * y, z)), (F(sx * y, z), F(sy * x, z))]

print("PC-15867: V^2 + D^2 at finite Gaussian precision a, exact arithmetic")
print("q = exp(-a h^2); main test point q = 1/8, i.e. a = ln 8, h1 = h2 = 1")
print()
print("A. Setting")
E_UP = F(27183, 10000)
s_e = F(0)
fact = 1
for k in range(0, 20):
    fact = fact * k if k else 1
    s_e += F(1, fact)
check("e < 2.7183 (series plus tail bound)", s_e + F(2, fact * 20) < E_UP)
check("a = ln 8 > 2, so the source conditions h1,h2 >= 1 and a >= 2 hold", E_UP ** 2 < 8)
ok = True
for c, s in ANGLES:
    m = marginals(source_state(c, s))
    ok &= m["k1"][0] == Poly({0: 1, 2: c}) and m["k1"][1] == Poly({0: c, 2: 1})
    for key, t in (("k+", s), ("k-", -s)):
        ok &= m[key][0] == Poly({0: 1, 4: (1 - t) / 2})
        ok &= m[key][1] == Poly({1: 2 * c}) and m[key][2] == Poly({0: (1 + t) / 2})
check("marginals rederived from the wavefunction match source Eqs. (8), (10) at %d angles" % len(ANGLES), ok)

print()
print("B. Pure state of the source at xi = pi/4 (maximal entanglement)")
m = marginals(MAXENT)
check("P(k1)/G = 1 + q^2 cos(2 k1), as a polynomial identity in q",
      m["k1"][0] == ONE and m["k1"][1] == Poly({2: 1}) and 2 not in m["k1"])
check("P(k+)/G = 1 + cos(2 sqrt2 k+), so V(k+) = 1 for every q",
      m["k+"][0] == ONE and m["k+"].get(1, ZERO) == ZERO and m["k+"][2] == ONE)
check("P(k-)/G is constant, so V(k-) = 0 and D = 1 for every q",
      m["k-"].get(1, ZERO) == ZERO and m["k-"].get(2, ZERO) == ZERO)
grid = [F(1, n) for n in (2, 3, 7, 8, 20, 1000, 10 ** 6)]
check("V^2 + D^2 = 1 + q^4 > 1 at %d exact values of q" % len(grid),
      all(total(MAXENT, q) == 1 + q ** 4 > 1 for q in grid))
V, D, _ = visibilities(MAXENT, Q)
print("      q=1/8: V = %s, D = %s, V^2 + D^2 = %s" % (V, D, V * V + D * D))
check("at a = ln 8 the exact value is 4097/4096", V * V + D * D == F(4097, 4096))
check("source closed forms (11), (20), (21) give the same V and D here",
      paper_formula(0, 1, Q) == (V, D))
check("source deviation bound (24), |1-V^2-D^2| < 2q, is respected (source not at fault)",
      abs(1 - V * V - D * D) < 2 * Q)
check("route (ii) premise: this pure state does not sum to exactly one", V * V + D * D != 1)

print()
print("C. Genuinely mixed states")
eps = F(1, 100000)
werner = mix([(1 - eps, MAXENT), (eps, NOISE)], Q)
tw = total(werner, Q)
z = 1 + Q ** 4
w = ((1 - eps) / z) / ((1 - eps) / z + eps)
check("Werner-type mixture (weight 1e-5 of four incoherent packets): V^2 + D^2 = w^2 (1 + q^4)",
      tw == w * w * (1 + Q ** 4))
check("that mixed state violates V^2 + D^2 <= 1", tw > 1)
# Position shifts T_t multiply psi(k) by exp(-i t.k). P(k1,k2) is unchanged.
# For t = j(1,-1) the overlap is <psi|T_t psi> = q^{|t|^2/2} = q^{j^2}, because
# t is orthogonal to the only packet difference (2,2) present in psi.
num = sum(MAXENT[i][k] * Q ** (((SITES[i][0] - SITES[k][0] + 1) ** 2
          + (SITES[i][1] - SITES[k][1] - 1) ** 2) // 2) for i in range(4) for k in range(4))
overlap = num / norm(MAXENT, Q)
check("overlap of the state with its copy shifted by (1,-1) is q = 1/8", overlap == Q)
purity2 = (1 + overlap ** 2) / 2
check("50/50 mixture of the two copies has purity 65/128, yet P(k1,k2), V, D are unchanged",
      purity2 == F(65, 128))


def purity(n):
    return sum(Q ** (2 * (i - j) ** 2) for i in range(n) for j in range(n)) / F(n * n)


ps = [purity(n) for n in (1, 2, 10, 50)]
print("      equal mixtures of 1, 2, 10, 50 shifted copies: purity = "
      + ", ".join("%.4f" % float(p) for p in ps))
check("purity falls below 0.021 while V^2 + D^2 stays 4097/4096: purity does not set the deficit",
      ps[0] == 1 and ps[1] == purity2 and ps[0] > ps[1] > ps[2] > ps[3] and ps[3] < F(21, 1000))

print()
print("D. The finite-a value also depends on an unstated envelope convention")
c, s = F(-3, 5), F(4, 5)
Vp, Dp = paper_formula(c, s, Q)
sp = Vp * Vp + Dp * Dp
se = total(source_state(c, s), Q)
print("      cos 2xi = -3/5, sin 2xi = 4/5: source closed form %.6f, exact fringe extrema %.6f"
      % (float(sp), float(se)))
check("source closed form gives V^2 + D^2 > 109/100", sp > F(109, 100))
check("exact extrema of the same marginals give V^2 + D^2 < 1", se < 1)

print()
print("E. Negative controls (the test must not flag these)")
check("sharp limit q = 0: V^2 + D^2 = 1 exactly at all %d pure angles" % len(ANGLES),
      all(total(source_state(c, s), F(0)) == 1 for c, s in ANGLES))
rng = random.Random(15867)
worst = F(0)
for _ in range(400):
    r = [[F(0)] * 4 for _ in range(4)]
    for _ in range(rng.randint(1, 4)):
        v = [rng.randint(-6, 6) for _ in range(4)]
        for i in range(4):
            for j in range(4):
                r[i][j] += v[i] * v[j]
    if norm(r, F(0)) > 0:
        worst = max(worst, total(r, F(0)))
check("sharp limit q = 0: 400 random real mixtures obey V^2 + D^2 <= 1", 0 < worst <= 1)
check("separable state xi = 0 gives exactly 1 at q = 1/8 (no violation)",
      total(source_state(1, 0), Q) == 1)
check("50/50 mixture of xi = pi/4 and 3pi/4 gives a value below 1 at q = 1/8",
      total(mix([(F(1, 2), MAXENT), (F(1, 2), ANTI)], Q), Q) < 1)
check("Werner-type mixture with 1% noise is not flagged",
      total(mix([(F(99, 100), MAXENT), (F(1, 100), NOISE)], Q), Q) < 1)
check("wrong excess formulas 1 + q^2 and 1 + q^8 are rejected",
      total(MAXENT, Q) not in (1 + Q ** 2, 1 + Q ** 8))

print()
print("CHECKS PASSED: %d" % CHECKS)
print("RESULT: CHALLENGE CONFIRMED")
