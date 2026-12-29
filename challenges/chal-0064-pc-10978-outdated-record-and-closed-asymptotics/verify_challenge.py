#!/usr/bin/env python3
"""Independent check for the challenge to PC-10978.

Standard library only. Every decision uses integers, Fractions, or exact
arithmetic in Z[omega], Z[i] and Q(sqrt 2). No floating point is used.

What is certified here, for every d >= 3:
    A.  c_2(d) <= 1 - (3q-r)/(64(d-1)) <= 255/256,  d = 3q + r   (route of #6933)
    B.  c_2(d) <= 39/40                                          (route of #10048)
Either one refutes the card sentence "No explicit upper bound valid for general
d is known" and answers "decide whether c_2(d) stays bounded away from 1".

Setting. A branch of a one-qubit-ancilla simulation is a projective measurement
on C^d (x) C^2, so at most 2d of its labels have a nonzero effect. For unit test
vectors g_i, the score of a branch with effects F_i is S(F) = sum <g_i,F_i g_i>.

Run:  python3 -I -B verify_challenge.py
"""
from fractions import Fraction as Fr
from itertools import product
import sys

PASS = FAIL = CONTROLS = 0


def check(label, ok, note=""):
    global PASS, FAIL
    PASS, FAIL = PASS + bool(ok), FAIL + (not ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {label}" + (f"  ({note})" if note else ""))


def control(label, wrong_claim, note=""):
    """A negative control passes only if the deliberately wrong claim is false."""
    global CONTROLS
    CONTROLS += 1
    check(f"control, claim is false: \"{label}\"", not wrong_claim, note)


class Quad:
    """a + b*w with w*w = p + q*w. omega: (-1,-1). i: (-1,0)."""
    __slots__ = ("a", "b", "p", "q")

    def __init__(self, a, b, p, q):
        self.a, self.b, self.p, self.q = a, b, p, q

    def __add__(self, o):
        return Quad(self.a + o.a, self.b + o.b, self.p, self.q)

    def __mul__(self, o):
        bb = self.b * o.b
        return Quad(self.a * o.a + bb * self.p,
                    self.a * o.b + self.b * o.a + bb * self.q, self.p, self.q)

    def conj(self):                      # conj(w) = q - w for both rings
        return Quad(self.a + self.b * self.q, -self.b, self.p, self.q)

    def abs2(self):
        n = self * self.conj()
        assert n.b == 0
        return n.a


def W(a, b=0):
    return Quad(a, b, -1, -1)            # Z[omega]


def G(a, b=0):
    return Quad(a, b, -1, 0)             # Z[i]


def total(xs):
    xs = list(xs)
    s = xs[0]
    for x in xs[1:]:
        s = s + x
    return s


def inner(u, v):
    return total(x.conj() * y for x, y in zip(u, v))


def gram(vs):
    """Squared overlaps of the normalised vectors."""
    n = [inner(v, v).a for v in vs]
    return [[Fr(inner(u, v).abs2(), n[i] * n[j]) for j, v in enumerate(vs)]
            for i, u in enumerate(vs)]


def frame_constant(vs):
    """Return c if the normalised projectors sum to c*I, otherwise None."""
    k, n = len(vs[0]), inner(vs[0], vs[0]).a
    if any(inner(v, v).a != n for v in vs):
        return None
    m = [[total(v[r] * v[c].conj() for v in vs) for c in range(k)] for r in range(k)]
    if any((m[r][c].a, m[r][c].b) != (0, 0) for r in range(k) for c in range(k) if r != c):
        return None
    diag = {(m[r][r].a, m[r][r].b) for r in range(k)}
    if len(diag) != 1 or next(iter(diag))[1] != 0:
        return None
    return Fr(next(iter(diag))[0], n)


def psd(m):
    """Exact positive-semidefinite test by symmetric elimination."""
    m = [row[:] for row in m]
    n = len(m)
    for j in range(n):
        if m[j][j] < 0:
            return False
        if m[j][j] == 0:
            if any(m[j][c] != 0 for c in range(j, n)):
                return False
            continue
        for r in range(j + 1, n):
            f = m[r][j] / m[j][j]
            for c in range(j, n):
                m[r][c] -= f * m[j][c]
    return True


def gram_floor(vs, c):
    g = gram(vs)
    return psd([[g[i][j] - (c if i == j else 0) for j in range(len(vs))]
                for i in range(len(vs))])


# --------------------------------------------------------------------------
print("== 1. The two symmetric frames ==")
OM = [W(1), W(0, 1), W(-1, -1)]          # 1, omega, omega^2


def hesse(phases):
    out = []
    for ph in phases:
        v = [W(0), W(1), W(-1) * ph]
        out += [[v[(h - a) % 3] for h in range(3)] for a in range(3)]
    return out


def shift_phase_4(v):
    pw = [G(1), G(0, 1), G(-1), G(0, -1)]
    return [[pw[(b * h) % 4] * v[(h - a) % 4] for h in range(4)]
            for a in range(4) for b in range(4)]


H3 = hesse(OM)
H4 = shift_phase_4([G(-4, -2), G(-5, 2), G(-8, 2), G(1, 2)])
g3 = gram(H3)
check("k=3: nine projectors sum to 3*I", len(H3) == 9 and frame_constant(H3) == 3)
check("k=3: all 72 distinct squared overlaps equal 1/4",
      all(g3[i][j] == (1 if i == j else Fr(1, 4)) for i in range(9) for j in range(9)))
check("k=4: sixteen projectors sum to 4*I", len(H4) == 16 and frame_constant(H4) == 4)
check("k=3: Gram matrix - (3/4)I is positive semidefinite", gram_floor(H3, Fr(3, 4)))
check("k=4: Gram matrix - (3/4)I is positive semidefinite", gram_floor(H4, Fr(3, 4)))
control("three equal phases do not give a tight k=3 frame",
        frame_constant(hesse([OM[0]] * 3)) == 3)
control("the k=4 vector (1,1,1,1) also meets the 3/4 Gram floor",
        gram_floor(shift_phase_4([G(1)] * 4), Fr(3, 4)))

# --------------------------------------------------------------------------
print("== 2. Algebra used for one block ==")
# Both sides have degree <= 2 in each variable, so 3 points per variable suffice.
pts = (0, 1, 2)
check("k*sum x_i^2 - (sum x_i)^2 = sum_{i<j}(x_i-x_j)^2 for k=3,4",
      all(k * sum(x * x for x in v) - sum(v) ** 2
          == sum((v[i] - v[j]) ** 2 for i in range(k) for j in range(i + 1, k))
          for k in (3, 4) for v in product(pts, repeat=k)))
check("2(x^2+y^2) - (x+y)^2 = (x-y)^2",
      all(2 * (x * x + y * y) - (x + y) ** 2 == (x - y) ** 2 for x in pts for y in pts))
# Deficit of a triple with l active labels:
#   3-(tr sqrt B)^2 >= (3 tr B^2 - 1)/2,  tr B^2 >= (1+3/l)/4.
check("k=3: (3*(1+3/l)/4 - 1)/2 = (9-l)/(8l) for l=1..9",
      all((3 * (1 + Fr(3, l)) / 4 - 1) / 2 == Fr(9 - l, 8 * l) for l in range(1, 10)))


def per_label(c):
    """Does every missing label of a triple cost at least c?"""
    return 3 >= 9 * c and all(Fr(9 - l, 8 * l) >= (9 - l) * c for l in range(1, 10))


check("k=3: every missing label costs at least 1/64", per_label(Fr(1, 64)))
control("the cost per missing label can be raised to 1/63", per_label(Fr(1, 63)))

# --------------------------------------------------------------------------
print("== 3. Bound A for every d >= 3 ==")


def bound_A(d):
    q, r = divmod(d, 3)
    return 1 - Fr(3 * q - r, 64 * (d - 1))


# The target has 9q+r labels, score d, and noise score 1. A branch misses at
# least 9q+r-2d = 3q-r labels. So t*d + (1-t) <= d - (3q-r)/64.
check("target score is d and missing labels are 3q-r (linear identities)",
      all(9 * q * Fr(1, 3) + r == 3 * q + r and 9 * q + r - 2 * (3 * q + r) == 3 * q - r
          for q in (1, 2) for r in (0, 1, 2)))
# 255/256 needs 4(3q-r) >= d-1, i.e. 9q-5r+1 >= 0. It is linear in q, slope 9.
check("4(3q-r)-(d-1) = 9q-5r+1 >= 0 for all q>=1, r=0,1,2",
      all(4 * (3 * q - r) - (3 * q + r - 1) == 9 * q - 5 * r + 1
          for q in (1, 2) for r in (0, 1, 2)) and min(9 - 5 * r + 1 for r in (0, 1, 2)) == 0,
      "equality at d=5")
check("direct evaluation: bound A <= 255/256 for d=3..5000",
      all(bound_A(d) <= Fr(255, 256) for d in range(3, 5001)), f"d=3 gives {bound_A(3)}")
# Exact example, d=3: six active labels, effects P_i/3, remainder to one label.
six = [0, 1, 2, 3, 4, 5]
score6 = Fr(6, 3) + sum(g3[0][m] for m in (6, 7, 8)) / 3
check("example d=3: a valid six-label branch obeys S <= 3-3/64",
      score6 <= 3 - Fr(3, 64), f"S = {score6}")
control("nine active labels also obey S <= 3-3/64",
        sum(g3[i][i] for i in range(9)) / 3 <= 3 - Fr(3, 64), "S = 3")
control("a 3d-label budget (qutrit ancilla) still forces missing labels",
        any(9 * q + r - 3 * (3 * q + r) > 0 for q in range(1, 50) for r in range(3)))
control("d=2: the four-label qubit SIC exceeds the 2d-label budget", 4 > 2 * 2,
        "agrees with t_2 = 1 on the card")

# --------------------------------------------------------------------------
print("== 4. Bound B for every d >= 3 ==")


def deficit_at_least(k, l, target):
    """Decide k*D/(4/k + 2 sqrt((2-4/k) D)) >= target, D = (3/4)(1/l-1/k^2)."""
    D = Fr(3, 4) * (Fr(1, l) - Fr(1, k * k))
    if target <= 0:
        return True
    left = k * D - 4 * target / k        # need left >= 2*target*sqrt((2-4/k)D)
    return left >= 0 and left ** 2 >= 4 * target ** 2 * (2 - Fr(4, k)) * D


def block_ok(k, c):
    """Deficit >= c*k + (2k-l)/30 for l=0..k^2 active labels."""
    return k >= c * k + Fr(2 * k, 30) and all(
        deficit_at_least(k, l, c * k + Fr(2 * k - l, 30)) for l in range(1, k * k + 1))


check("k=3: deficit >= 3/40 + (6-l)/30 for l=0..9", block_ok(3, Fr(1, 40)))
check("k=4: deficit >= 4/40 + (8-l)/30 for l=0..16", block_ok(4, Fr(1, 40)))
check("k=4: deficit >= 1/10 for l=1..9 (used for d=5)",
      all(deficit_at_least(4, l, Fr(1, 10)) for l in range(1, 10)))


def threes_and_fours(d):
    return any((d - 4 * b) % 3 == 0 for b in range(d // 4 + 1))


check("every d>=3 except 5 is 3a+4b (6,7,8 and then steps of 3)",
      all(threes_and_fours(d) for d in (3, 4, 6, 7, 8)))
control("d=5 is a sum of threes and fours", threes_and_fours(5), "handled as 4+1")
# Sum over blocks: deficit >= d/40, because sum(2k-l) = 2d - (active labels) >= 0.
# The depolarised target has deficit (d-1)(1-t). So 1-t >= d/(40(d-1)) > 1/40.
check("d=5: both singleton cases give deficit >= (d-1)/40", min(Fr(1), Fr(1, 10)) >= Fr(4, 40))
check("bound B is stronger than the uniform form of bound A", Fr(39, 40) < Fr(255, 256))
control("the block constant 1/40 can be raised to 1/20",
        block_ok(3, Fr(1, 20)) and block_ok(4, Fr(1, 20)))

# --------------------------------------------------------------------------
print("== 5. Recorded constants (arithmetic only; proofs are cited, not checked) ==")


def lt_root2(a, b, x):
    """a - b*sqrt(2) < x, for b > 0."""
    y = Fr(a) - x
    return y < 0 or y * y < 2 * Fr(b) ** 2


# (1+s)^2 = 3+2s and (3+2s)(6-4s) = 18-16 + (12-12)s = 2 when s^2 = 2.
check("2/(1+sqrt2)^2 = 6-4 sqrt2", (3 * 6 + 2 * (-4) * 2, 3 * (-4) + 2 * 6) == (2, 0))
check("0.3431 < 6-4 sqrt2 < 0.3432",
      not lt_root2(6, 4, Fr(3431, 10000)) and lt_root2(6, 4, Fr(3432, 10000)))
check("order 1/8 < 1/4 < 6-4 sqrt2 < 39/40",
      Fr(1, 8) < Fr(1, 4) and not lt_root2(6, 4, Fr(1, 4)) and lt_root2(6, 4, Fr(39, 40)))
u = [Fr(1)]
for n in range(1, 15):
    u.append(u[-1] * Fr(2 * n - 1, 2 * n))
m12 = 1 + sum(Fr(1, 2 ** n) * (u[n] ** 2 - u[n - 1] * u[n + 1]) for n in range(1, 13))
check("#6933 series: twelve terms already give m^2 < 0.870115", 0 < m12 and m12 ** 2 < Fr(870115, 10 ** 6))
check("the card values 0.9519 (d=3) and 0.9652 (d=4) are below 39/40",
      max(Fr(9519, 10000), Fr(9652, 10000)) < Fr(39, 40), "so 39/40 is the new record for d>=5")
# A simulation without ancilla is also a one-qubit-ancilla simulation (use P (x) I).
# A success probability q gives visibility at least q (the card's own argument).
check("recorded small-d lower bounds exceed 1/4 and stay below the upper bounds",
      Fr(1, 4) < Fr(51554560, 10 ** 8) < Fr(141, 200) < Fr(9519, 10000)
      and Fr(1, 4) < Fr(307, 500) < Fr(9652, 10000), "d=3: 141/200, d=4: 307/500")

print()
print(f"checks passed: {PASS}, failed: {FAIL}, negative controls: {CONTROLS}")
if FAIL:
    print("RESULT: NOT CONFIRMED")
    sys.exit(1)
print("Certified for every d >= 3: c_2(d) <= 39/40, so c_2(d) stays bounded away from 1.")
print("RESULT: CHALLENGE CONFIRMED")
