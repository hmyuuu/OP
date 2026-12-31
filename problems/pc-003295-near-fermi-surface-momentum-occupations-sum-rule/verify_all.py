#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
verify_all.py -- standalone verifier for the PC-3295 partial result
("energy-weighted RPA sum rule for every exact ground state").

Run:  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py

* Python standard library only; no network; single thread; deterministic.
* Every PASS/FAIL decision below is made with exact rational arithmetic
  (fractions.Fraction) or with rigorous outward-rounded rational interval
  enclosures.  Floating point is used ONLY to produce candidate numbers
  (an approximate eigenvalue / eigenvector) that are then certified exactly.
* Exit code 0 iff every check passes AND every negative-control mutation
  is detected (killed).

Sections
  S1  exact lattice facts for the Fermi ball, lunes, e(q), lambda   (Lemmas 2.1, 2.2, 5.1)
  S2  counting lemmas: N >= (4pi/3)(kF - sqrt3/2)^3,  #{0<|j|<=r} >= r^3/8   (Lemma 5.2, 6.1)
  S3  exact algebraic / calculus identities used in the proofs       (Lemmas 3.1-3.4)
  S4  end-to-end interval-arithmetic check of the identity
        sum_q e(q) n_RPA(q) = E_bos - dE_bos/dmu   (Lemma 3.1)
      plus 0 <= Phi <= 1/(2 lambda)  (Lemma 3.3)
  S5  exact Hellmann-Feynman sandwich on a genuine (truncated) fermionic
      many-body Hamiltonian with certified eigenvalue enclosures      (Prop. 2.3, Lemma 2.1)
  S6  negative controls (>= 8 mutations that must be detected)
"""
import sys
from fractions import Fraction as Fr
from math import isqrt, floor, ceil
from itertools import combinations
import random

RESULTS = []
MUTANTS = []


def check(name, cond):
    ok = bool(cond)
    RESULTS.append((name, ok))
    print(("[PASS] " if ok else "[FAIL] ") + name)
    return ok


def mutant(name, detected):
    MUTANTS.append((name, bool(detected)))
    print(("[MUTANT KILLED]   " if detected else "[MUTANT SURVIVED] ") + name)


# ---------------------------------------------------------------- helpers
def sq(v):
    return v[0] * v[0] + v[1] * v[1] + v[2] * v[2]


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def add(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def sqrt_up(x):
    """rational upper bound for sqrt(x), x >= 0 rational, accuracy ~2^-60."""
    x = Fr(x)
    if x == 0:
        return Fr(0)
    S = 1 << 120
    n = x.numerator * S * S // x.denominator + 1
    r = isqrt(n)
    if r * r < n:
        r += 1
    return Fr(r, S)


def sqrt_dn(x):
    x = Fr(x)
    if x == 0:
        return Fr(0)
    S = 1 << 120
    n = x.numerator * S * S // x.denominator
    return Fr(isqrt(n), S)


BITS = 1 << 110


def rd(x):
    """round down to the dyadic grid 2^-110"""
    return Fr(floor(Fr(x) * BITS), BITS)


def ru(x):
    return Fr(ceil(Fr(x) * BITS), BITS)


def imul(a, b):
    """interval product, a=(lo,hi), b=(lo,hi)"""
    c = [a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]]
    return (min(c), max(c))


# rational bounds for pi (pi = 3.14159265...)
PI_LO = Fr(314159, 100000)
PI_HI = Fr(31416, 10000)
SQRT3_HALF_LO = Fr(8660254, 10000000)  # sqrt(3)/2 = 0.86602540...
check("S0 rational pi bracket: 3.14159 < pi < 3.1416 (since 333/106 < pi < 355/113, classical convergents)",
      Fr(333, 106) < PI_LO < Fr(355, 113) < PI_HI)
check("S0 sqrt(3)/2 > 0.8660254 (exact: 4*(0.8660254)^2 < 3)", 4 * SQRT3_HALF_LO ** 2 < 3)


# ================================================================ S1
class Ball:
    def __init__(self, kF2):
        self.kF2 = Fr(kF2)
        R = isqrt(floor(self.kF2)) + 1
        self.R = R
        pts = []
        for a in range(-R, R + 1):
            for b in range(-R, R + 1):
                for c in range(-R, R + 1):
                    if a * a + b * b + c * c <= self.kF2:
                        pts.append((a, b, c))
        self.B = pts
        self.Bset = set(pts)
        self.N = len(pts)
        # inf over B^c of |p|^2 : smallest integer > kF2 that is a sum of 3 squares
        m = floor(self.kF2) + 1
        while not self.is_sum3(m):
            m += 1
        self.inf_out = m
        self.mu0 = Fr(m) - Fr(1, 2)

    @staticmethod
    def is_sum3(m):
        r = isqrt(m)
        for a in range(r + 1):
            for b in range(a, r + 1):
                c2 = m - a * a - b * b
                if c2 < 0:
                    break
                c = isqrt(c2)
                if c * c == c2:
                    return True
        return False

    def inB(self, q):
        return sq(q) <= self.kF2

    def e(self, q):
        return abs(Fr(sq(q)) - self.mu0)

    def lune(self, l):
        return [add(p, l) for p in self.B if not self.inB(add(p, l))]


def lam(l, p):
    return Fr(sq(p) - sq(sub(p, l)), 2)


print("\n== S1: exact lattice facts ==")
ok_e = ok_lam = ok_split = ok_fsum = ok_hole = ok_max = ok_sup = True
for kF2 in [Fr(2), Fr(3), Fr(5), Fr(6), Fr(15, 2), Fr(10)]:
    Bl = Ball(kF2)
    supB = max(sq(q) for q in Bl.B)
    ok_sup &= (supB <= Bl.inf_out - 1) and (Fr(supB) < Bl.mu0 < Bl.inf_out)
    R = Bl.R
    box = 2 * R + 2
    for a in range(-box, box + 1):
        for b in range(-box, box + 1):
            for c in range(-box, box + 1):
                q = (a, b, c)
                if Bl.e(q) < Fr(1, 2):
                    ok_e = False
    Lmax = 2 * R + 1
    for a in range(-Lmax, Lmax + 1):
        for b in range(-Lmax, Lmax + 1):
            for c in range(0, Lmax + 1):
                l = (a, b, c)
                if l == (0, 0, 0):
                    continue
                L = Bl.lune(l)
                s = Fr(0)
                for p in L:
                    lp = lam(l, p)
                    if lp < Fr(1, 2):
                        ok_lam = False
                    if Bl.e(p) + Bl.e(sub(p, l)) != 2 * lp:
                        ok_split = False
                    # lambda - |l|^2/2 = l.(p-l) <= |l| kF   (checked squared, exactly)
                    t = dot(l, sub(p, l))
                    if t > 0 and t * t > sq(l) * kF2:
                        ok_max = False
                    s += lp
                if s != Fr(sq(l) * Bl.N, 2):
                    ok_fsum = False
                holes = [p for p in Bl.B if not Bl.inB(sub(p, l))]
                if len(holes) != len(L):
                    ok_hole = False
check("S1a e(q) >= 1/2 for all q in a box around B_F (6 Fermi radii)", ok_e)
check("S1b sup_B |q|^2 <= inf_{B^c}|p|^2 - 1, so mu0 = inf_{B^c}|p|^2 - 1/2 separates B and B^c", ok_sup)
check("S1c lambda_{l,p} >= 1/2 on every lune L_l (all l in box incl. |l| > 2 kF)", ok_lam)
check("S1d e(p) + e(p-l) = 2 lambda_{l,p} for all p in L_l (particle+hole split)", ok_split)
check("S1e f-sum rule: sum_{p in L_l} lambda_{l,p} = |l|^2 N / 2 exactly, all l", ok_fsum)
check("S1f |B_F \\ (B_F + l)| = |L_l| (particle-hole symmetry of lunes)", ok_hole)
check("S1g lambda_{l,p} <= |l| kF + |l|^2/2 on L_l (squared exact form)", ok_max)

# kinetic identity on random N-particle occupation profiles (Lemma 2.1)
rng = random.Random(3295)
Bl = Ball(Fr(5))
support = [(a, b, c) for a in range(-4, 5) for b in range(-4, 5) for c in range(-4, 5)]
ok_kin = True
kin_records = []
for trial in range(40):
    n = {}
    # random occupations in [0,1] with sum exactly N: move mass from inside to outside
    for q in support:
        n[q] = Fr(1) if Bl.inB(q) else Fr(0)
    for _ in range(25):
        qi = rng.choice(Bl.B)
        qo = rng.choice([q for q in support if not Bl.inB(q)])
        m = Fr(rng.randint(0, 1000), 1000) * min(n[qi], 1 - n[qo])
        n[qi] -= m
        n[qo] += m
    assert sum(n.values()) == Bl.N
    lhs = sum(Fr(sq(q)) * (n[q] - (1 if Bl.inB(q) else 0)) for q in support)
    rhs = sum(Bl.e(q) * abs(n[q] - (1 if Bl.inB(q) else 0)) for q in support)
    kin_records.append((n, lhs))
    if lhs != rhs or not all(0 <= n[q] <= 1 for q in support):
        ok_kin = False
check("S1h <T> - T_FS = sum_q e(q)|n(q) - 1_B(q)| for 40 random exact N-particle profiles", ok_kin)


# ================================================================ S2
print("\n== S2: counting lemmas ==")
RBOX = 46
norms = []
for a in range(-RBOX, RBOX + 1):
    for b in range(-RBOX, RBOX + 1):
        for c in range(-RBOX, RBOX + 1):
            norms.append(a * a + b * b + c * c)
norms.sort()
from bisect import bisect_right


def Ncount(m):  # number of q with |q|^2 <= m   (valid for m <= RBOX^2)
    return bisect_right(norms, m)


attained = sorted(set(x for x in norms if x <= 620))
ok_N1 = ok_N2 = True
for i in range(len(attained) - 1):
    s, s_next = attained[i], attained[i + 1]
    N = Ncount(s)
    # worst case inside the step: kF^2 -> s_next from below; kF <= sqrt(s_next)
    kup = sqrt_up(s_next)
    if kup > SQRT3_HALF_LO:
        rhs = Fr(4, 3) * PI_HI * (kup - SQRT3_HALF_LO) ** 3
        if not (N >= rhs):
            ok_N1 = False
    if s_next > 3 or (s >= 3):
        if s >= 3:
            if not (N >= PI_HI / 6 * kup ** 3):
                ok_N2 = False
check("S2a N(kF) >= (4pi/3)(kF - sqrt3/2)^3 on every step of N, kF^2 <= 620", ok_N1)
check("S2b N(kF) >= (pi/6) kF^3 for all sqrt3 <= kF <= sqrt(620)", ok_N2)
ok_cnt = True
for m in range(1, 2001):
    cnt = Ncount(m) - 1  # exclude j = 0
    if not (64 * cnt * cnt >= (m + 1) ** 3):
        ok_cnt = False
check("S2c #{j != 0 : |j|^2 <= m} >= (m+1)^{3/2}/8 for 1 <= m <= 2000  (=> >= r^3/8, 1 <= r < sqrt 2001)", ok_cnt)


# ================================================================ S3
print("\n== S3: exact algebraic identities (polynomial identities checked at > degree points) ==")


class P:
    """dense univariate polynomial with Fraction coefficients"""

    def __init__(self, c):
        c = [Fr(x) for x in c]
        while len(c) > 1 and c[-1] == 0:
            c.pop()
        self.c = c

    def __add__(s, o):
        o = o if isinstance(o, P) else P([o])
        n = max(len(s.c), len(o.c))
        return P([(s.c[i] if i < len(s.c) else 0) + (o.c[i] if i < len(o.c) else 0) for i in range(n)])

    def __neg__(s):
        return P([-x for x in s.c])

    def __sub__(s, o):
        return s + (-(o if isinstance(o, P) else P([o])))

    def __mul__(s, o):
        o = o if isinstance(o, P) else P([o])
        r = [Fr(0)] * (len(s.c) + len(o.c) - 1)
        for i, a in enumerate(s.c):
            for j, b in enumerate(o.c):
                r[i + j] += a * b
        return P(r)

    def d(s):
        return P([i * s.c[i] for i in range(1, len(s.c))] or [0])

    def __eq__(s, o):
        return s.c == o.c

    def __call__(s, x):
        r = Fr(0)
        for a in reversed(s.c):
            r = r * x + a
        return r


X = P([0, 1])
ONE = P([1])
pts = [Fr(k, 7) for k in range(0, 40)]

# (a) G'(x) = 1/(1+x) - 1/(1+x)^2 = x/(1+x)^2
check("S3a G'(x) = x/(1+x)^2   [d/dx(log(1+x) - x/(1+x))]",
      all(Fr(1) / (1 + x) - Fr(1) / (1 + x) ** 2 == x / (1 + x) ** 2 for x in pts))
# (b) F - x F' = G   (log parts cancel identically; compare the rational parts)
check("S3b F(x) - x F'(x) = G(x)  with F = log(1+x)-x, G = log(1+x) - x/(1+x)",
      all((-x) - x * (Fr(1) / (1 + x) - 1) == -x / (1 + x) for x in pts))
# (c) F'(x) = -x/(1+x), F''(x) = -1/(1+x)^2
check("S3c F'(x) = -x/(1+x) and F''(x) = -1/(1+x)^2",
      all(Fr(1) / (1 + x) - 1 == -x / (1 + x) for x in pts) and
      (P([0, -1]).d() * (ONE + X) - P([0, -1]) * (ONE + X).d()) == P([-1]))
# (d) d/dt [ t lam/(t^2+lam^2) ] = lam (lam^2 - t^2)/(t^2+lam^2)^2  (quotient rule, symbolic)
ok = True
for lm in [Fr(1, 2), Fr(3, 2), Fr(7, 2), Fr(5), Fr(19, 2)]:
    Nn = P([0, lm])
    D = P([lm * lm, 0, 1])
    num = Nn.d() * D - Nn * D.d()
    ok &= (num == P([lm ** 3, 0, -lm]))
check("S3d d/dt[t*lam/(t^2+lam^2)] = lam(lam^2-t^2)/(t^2+lam^2)^2 (symbolic quotient rule)", ok)
# (e) d/dt[-t/(t^2+lam^2)] = (t^2-lam^2)/(t^2+lam^2)^2  ;  hence int_0^inf phi = 0, int_lam^inf phi = 1/(2 lam)
ok = True
for lm in [Fr(1, 2), Fr(3, 2), Fr(5, 2), Fr(9)]:
    Nn = P([0, -1])
    D = P([lm * lm, 0, 1])
    ok &= ((Nn.d() * D - Nn * D.d()) == P([-lm * lm, 0, 1]))
    ok &= (Fr(0) - (-lm / (lm * lm + lm * lm)) == 1 / (2 * lm))
check("S3e antiderivative of phi_lam(t)=(t^2-lam^2)/(t^2+lam^2)^2 is -t/(t^2+lam^2); int_lam^inf phi = 1/(2lam)", ok)
# (f) partial fractions: int_0^inf dt/((t^2+a^2)(t^2+b^2)) = pi/(2ab(a+b))
ok = True
for a in [Fr(1, 2), Fr(3, 2), Fr(2), Fr(7, 3)]:
    for b in [Fr(5, 2), Fr(4), Fr(11, 3)]:
        for t in pts[:8]:
            ok &= (Fr(1) / ((t * t + a * a) * (t * t + b * b)) ==
                   (Fr(1) / (t * t + a * a) - Fr(1) / (t * t + b * b)) / (b * b - a * a))
        ok &= ((Fr(1) / a - Fr(1) / b) / (2 * (b * b - a * a)) == Fr(1) / (2 * a * b * (a + b)))
check("S3f int_0^inf dt/((t^2+a^2)(t^2+b^2)) = pi/(2ab(a+b)) (partial fractions, pi/2 per atom)", ok)
# (g) pointwise: G(x) = -(t x)'/(1+x) + d/dt[t log(1+x)]  (log terms cancel; rational remainder)
ok = True
for x in pts[:10]:
    for xp in [Fr(-3), Fr(-1, 5), Fr(0), Fr(2, 3)]:
        for t in [Fr(1, 3), Fr(2), Fr(9, 2)]:
            ok &= (-x / (1 + x) == -(x + t * xp) / (1 + x) + t * xp / (1 + x))
check("S3g G(x(t)) = -(t x)'/(1+x) + d/dt[t log(1+x(t))]  (exact pointwise identity)", ok)
# (h) inequalities via derivatives, coefficient positivity:
#   d/dx[x^2/2 - G] = x - x/(1+x)^2 = (x^3 + 2x^2)/(1+x)^2 >= 0
#   d/dx[G - x^2/(2(1+x)^2)] = x/(1+x)^2 - x/(1+x)^3 = x^2/(1+x)^3 >= 0
#   d/dx[x^2/2 + F] = x - x/(1+x) = x^2/(1+x) >= 0
ok = all(x - x / (1 + x) ** 2 == (x ** 3 + 2 * x ** 2) / (1 + x) ** 2 for x in pts)
num = P([0, 0, 1]).d() * P([1, 2, 1]) - P([0, 0, 1]) * P([1, 2, 1]).d()   # d/dx x^2/(1+x)^2 numerator
ok &= all(num(x) / (1 + x) ** 4 / 2 == x / (1 + x) ** 3 for x in pts)
ok &= all(x / (1 + x) ** 2 - x / (1 + x) ** 3 == x ** 2 / (1 + x) ** 3 for x in pts)
ok &= all(x - x / (1 + x) == x ** 2 / (1 + x) for x in pts)
check("S3h x^2/(2(1+x)^2) <= G(x) <= x^2/2 and |F(x)| <= x^2/2 on x >= 0 (derivative identities)", ok)


# ================================================================ S4
print("\n== S4: end-to-end interval check of  sum_q e(q) n_RPA(q) = E_bos - E_bos'  ==")


def log1p_iv(x):
    """rigorous [lo,hi] for log(1+x), x >= 0 rational, via log(1+x) = 2 artanh(z), z = x/(2+x).
    log is increasing, so we evaluate the series at dyadic outward roundings of z."""
    x = Fr(x)
    if x == 0:
        return (Fr(0), Fr(0))
    z = x / (2 + x)
    out = []
    for zz, lower in ((rd(z), True), (ru(z), False)):
        z2 = rd(zz * zz) if lower else ru(zz * zz)
        s = Fr(0)
        term = zz
        k = 0
        while True:
            s += (rd if lower else ru)(term / (2 * k + 1))
            term = (rd if lower else ru)(term * z2)
            k += 1
            tail = term / ((2 * k + 1) * (1 - z2))
            if tail < Fr(1, 1 << 100):
                break
        out.append(rd(2 * s) if lower else ru(2 * s + 2 * tail))
    return (out[0], out[1])


class Lune:
    def __init__(self, lams, g):
        self.lams = lams
        self.g = Fr(g)
        self.A = 2 * self.g * sum(lams)  # x(t) <= A/t^2

    def x(self, t, factor=2):
        return factor * self.g * sum(l / (t * t + l * l) for l in self.lams)


def make_grid(lmax):
    """nodes: step 1/1024 on [0,8] (contains every half-integer lambda), then ratio ~1.01 up to T"""
    T = Fr(4096) * max(1, ceil(lmax))
    g = [Fr(k, 1024) for k in range(0, 8 * 1024)]
    t = Fr(8)
    while t < T:
        g.append(t)
        t = Fr(round(t * Fr(101, 100) * 1024), 1024)
    g.append(T)
    return g


def int_G(lu, grid, factor=2, use_F_only=False):
    """rigorous enclosure of int_0^inf G(x(t)) dt.  x(t) is decreasing in t and G is increasing,
       so t -> G(x(t)) is decreasing (lower/upper Riemann sums).  Mutation use_F_only: integrand
       F(x) = log(1+x) - x, increasing in t and <= 0, with tail bound |F| <= x^2/2."""
    vals = []
    for t in grid:
        xv = lu.x(t, factor)
        xl, xh = rd(xv), ru(xv)
        L = log1p_iv(xv)
        if use_F_only:
            vals.append((L[0] - xh, L[1] - xl))
        else:
            vals.append((L[0] - ru(xh / (1 + xh)), L[1] - rd(xl / (1 + xl))))
    lo = hi = Fr(0)
    for i in range(len(grid) - 1):
        h = grid[i + 1] - grid[i]
        a, b = vals[i], vals[i + 1]
        lo += h * min(a[0], b[0])
        hi += h * max(a[1], b[1])
        lo, hi = rd(lo), ru(hi)
    T = grid[-1]
    A = lu.A * factor / 2
    if use_F_only:
        lo -= A * A / (6 * T ** 3)
    else:
        hi += A * A / (6 * T ** 3)
    return (lo, hi)


WCACHE = {}


def w_list(lu, grid, factor):
    k = (id(lu), factor)
    if k not in WCACHE:
        WCACHE[k] = [(rd(1 / (1 + lu.x(t, factor))), ru(1 / (1 + lu.x(t, factor)))) for t in grid]
    return WCACHE[k]


def Phi(lu, lam0, grid, factor=2):
    """rigorous enclosure of Phi = int_0^inf phi(t) w(t) dt, phi(t) = (t^2-lam0^2)/(t^2+lam0^2)^2,
       w = 1/(1+x(t)) increasing in t.  lam0 is a grid node, so phi has a fixed sign on every cell;
       on a cell [a,b]:  int phi*w  lies between w(a)*I and w(b)*I with I = int_a^b phi exact
       (antiderivative -t/(t^2+lam0^2)).  Tail [T,inf): phi > 0, w in [w(T), 1]."""
    assert lam0 in set(grid[:8 * 1024])
    w = w_list(lu, grid, factor)
    l2 = lam0 * lam0
    prim = [-t / (t * t + l2) for t in grid]
    lo = hi = Fr(0)
    for i in range(len(grid) - 1):
        I = prim[i + 1] - prim[i]
        c = imul((I, I), (w[i][0], w[i + 1][1]))
        lo += c[0]
        hi += c[1]
        lo, hi = rd(lo), ru(hi)
    T = grid[-1]
    tail = T / (T * T + l2)
    return (rd(lo + w[-1][0] * tail), ru(hi + tail))


# instance: kF^2 = 2 (N = 19); g_l = 1/2 on |l|^2 = 1, g_l = 1/4 on |l|^2 = 2 (V radial nonincreasing)
BL = Ball(Fr(2))
check("S4 instance: kF^2 = 2 gives N = |B_F| = 19 and mu0 = 5/2", BL.N == 19 and BL.mu0 == Fr(5, 2))
Gsh = {1: Fr(1, 2), 2: Fr(1, 4)}
Ls = [(a, b, c) for a in range(-2, 3) for b in range(-2, 3) for c in range(-2, 3) if sq((a, b, c)) in Gsh]
lune_data = {}
for l in Ls:
    L = BL.lune(l)
    lune_data[l] = L
keys = {}
for l in Ls:
    key = (sq(l), tuple(sorted(lam(l, p) for p in lune_data[l])))
    keys[l] = key
lmax_all = max(max(k[1]) for k in keys.values())
GRID = make_grid(lmax_all)
cacheL, cacheP, cacheG = {}, {}, {}


def lune_obj(key):
    if key not in cacheL:
        cacheL[key] = Lune(list(key[1]), Gsh[key[0]])
    return cacheL[key]


def get_Phi(key, lam0, factor=2):
    k = (key, lam0, factor)
    if k not in cacheP:
        cacheP[k] = Phi(lune_obj(key), lam0, GRID, factor)
    return cacheP[k]


def get_intG(key, factor=2, use_F_only=False):
    k = (key, factor, use_F_only)
    if k not in cacheG:
        cacheG[k] = int_G(lune_obj(key), GRID, factor, use_F_only)
    return cacheG[k]


def kappa_LHS(e_fun=None, include_holes=True, factor=2):
    """pi * sum_q e(q) n_RPA(q), n_RPA built literally from the BLN defining formulas by looping over l"""
    e_fun = e_fun or BL.e
    nr = {}
    for l in Ls:
        g = Gsh[sq(l)]
        for p in lune_data[l]:
            ph = get_Phi(keys[l], lam(l, p), factor)
            c = (g * ph[0], g * ph[1])
            for q in ([p, sub(p, l)] if include_holes else [p]):
                o = nr.get(q, (Fr(0), Fr(0)))
                nr[q] = (o[0] + c[0], o[1] + c[1])
    lo = sum(e_fun(q) * v[0] for q, v in nr.items())
    hi = sum(e_fun(q) * v[1] for q, v in nr.items())
    return (lo, hi), nr


def kappa_RHS(factor=2, half_lattice=False, use_F_only=False):
    """pi * (E_bos - dE_bos/dmu) = sum_l int_0^inf G(x_l(t)) dt  (sum over Z^3_* or a half lattice)"""
    lo = hi = Fr(0)
    for l in Ls:
        if half_lattice and not (l > (0, 0, 0)):
            continue
        iv = get_intG(keys[l], factor, use_F_only)
        lo += iv[0]
        hi += iv[1]
    return (lo, hi)


(KL, nr) = kappa_LHS()
KR = kappa_RHS()
print("    pi*sum_q e(q) n_RPA(q) in [%.9f, %.9f]" % (float(KL[0]), float(KL[1])))
print("    pi*(E_bos - E_bos')    in [%.9f, %.9f]" % (float(KR[0]), float(KR[1])))
check("S4a enclosures of pi*sum_q e(q)n_RPA(q) and pi*(E_bos - dE_bos/dmu) intersect", KL[0] <= KR[1] and KR[0] <= KL[1])
check("S4b both enclosures are sharp (relative width < 2e-3)",
      (KL[1] - KL[0]) < Fr(2, 1000) * KL[0] and (KR[1] - KR[0]) < Fr(2, 1000) * KR[0])
allPhi = list(cacheP.values())
check("S4c 0 < Phi_l(lam) (strict positivity of each RPA term, Lemma 3.3)", all(v[0] > 0 for v in allPhi))
okb = True
for (key, lam0, fac), v in cacheP.items():
    okb &= v[1] <= 1 / (2 * lam0)
check("S4d Phi_l(lam) <= 1/(2 lam)  (=> n_RPA(q) <= ||V||_1 /(16 pi^4 kF e(q)))", okb)
okq = all(v[0] > 0 for v in nr.values())
check("S4e n_RPA(q) > 0 on its support (both sides of the Fermi surface)", okq)
# Lemma 5.3 ingredients on this instance (f-sum lower bound on x on [T,2T]):
okx = True
for l in Ls:
    lu = lune_obj(keys[l])
    Tl = max(lam(l, p) for p in lune_data[l])
    for t in [Tl, Tl * Fr(3, 2), 2 * Tl]:
        okx &= lu.x(t) >= 2 * lu.g * Fr(sq(l) * BL.N, 2) / (5 * Tl * Tl)
check("S4f x_l(t) >= 2 g_l |l|^2 N /(10 T^2) on [T,2T], T = max lambda (f-sum lower bound)", okx)


# ================================================================ S5
print("\n== S5: exact Hellmann-Feynman sandwich on a truncated fermionic many-body Hamiltonian ==")
MODES = list(range(-5, 6))
NP = 5
BF1 = [-2, -1, 0, 1, 2]
cint = {1: Fr(3, 2), 2: Fr(1), 3: Fr(1, 2), 4: Fr(1, 4)}   # positive-type, even, nonincreasing
basis = [frozenset(s) for s in combinations(MODES, NP) if sum(s) == 0]
index = {s: i for i, s in enumerate(basis)}
dim = len(basis)


def apply_ann(state, m):
    if m not in state:
        return None, 0
    sign = (-1) ** sum(1 for x in state if x < m)
    return state - {m}, sign


def apply_cre(state, m):
    if m in state or m not in MODES:
        return None, 0
    sign = (-1) ** sum(1 for x in state if x < m)
    return state | {m}, sign


Tm = [[Fr(0)] * dim for _ in range(dim)]
Wm = [[Fr(0)] * dim for _ in range(dim)]
for i, s in enumerate(basis):
    Tm[i][i] = Fr(sum(q * q for q in s))
for j, s in enumerate(basis):
    for k, ck in list(cint.items()) + [(-kk, vv) for kk, vv in cint.items()]:
        for p in MODES:
            for q in MODES:
                # (1/2) c_k a*_{p+k} a*_{q-k} a_q a_p
                st, sg = apply_ann(s, p)
                if st is None:
                    continue
                st, s2 = apply_ann(st, q)
                if st is None:
                    continue
                st, s3 = apply_cre(st, q - k)
                if st is None:
                    continue
                st, s4 = apply_cre(st, p + k)
                if st is None:
                    continue
                Wm[index[st]][j] += Fr(1, 2) * ck * sg * s2 * s3 * s4
check("S5a toy model: dim of P=0 sector = %d, T and W exactly symmetric" % dim,
      all(Wm[i][j] == Wm[j][i] for i in range(dim) for j in range(dim)))
iFS = index[frozenset(BF1)]
T_FS, W_FS = Tm[iFS][iFS], Wm[iFS][iFS]


def Hmat(mu):
    return [[Tm[i][j] + mu * Wm[i][j] for j in range(dim)] for i in range(dim)]


def neg_count(M, sigma):
    """number of eigenvalues < sigma of symmetric M (exact LDL^T inertia, Sylvester)"""
    A = [[M[i][j] - (sigma if i == j else 0) for j in range(len(M))] for i in range(len(M))]
    n = len(A)
    neg = 0
    for k in range(n):
        piv = A[k][k]
        if piv == 0:
            return None
        if piv < 0:
            neg += 1
        for i in range(k + 1, n):
            if A[i][k] != 0:
                f = A[i][k] / piv
                for j in range(k + 1, n):
                    A[i][j] -= f * A[k][j]
    return neg


def jacobi_eigs(M):
    n = len(M)
    A = [[float(M[i][j]) for j in range(n)] for i in range(n)]
    V = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for sweep in range(100):
        off = sum(A[i][j] ** 2 for i in range(n) for j in range(n) if i != j)
        if off < 1e-26:
            break
        for p in range(n):
            for q in range(p + 1, n):
                if abs(A[p][q]) < 1e-300:
                    continue
                th = (A[q][q] - A[p][p]) / (2 * A[p][q])
                t = (1.0 if th >= 0 else -1.0) / (abs(th) + (th * th + 1) ** 0.5)
                c = 1 / (t * t + 1) ** 0.5
                s = t * c
                for k in range(n):
                    akp, akq = A[k][p], A[k][q]
                    A[k][p], A[k][q] = c * akp - s * akq, s * akp + c * akq
                for k in range(n):
                    apk, aqk = A[p][k], A[q][k]
                    A[p][k], A[q][k] = c * apk - s * aqk, s * apk + c * aqk
                for k in range(n):
                    vkp, vkq = V[k][p], V[k][q]
                    V[k][p], V[k][q] = c * vkp - s * vkq, s * vkp + c * vkq
    ev = [A[i][i] for i in range(n)]
    order = sorted(range(n), key=lambda i: ev[i])
    return [ev[i] for i in order], [[V[k][i] for k in range(n)] for i in order]


def certified_E0(mu, rad=Fr(1, 10 ** 9)):
    M = Hmat(mu)
    ev, vecs = jacobi_eigs(M)
    e0 = Fr(ev[0]).limit_denominator(10 ** 15)
    lo, hi = e0 - rad, e0 + rad
    ok = neg_count(M, lo) == 0 and neg_count(M, hi) == 1
    return (lo, hi), ok, ev, vecs, M


h = Fr(1, 4)
enc = {}
okc = True
for mu in [1 - h, Fr(1), 1 + h]:
    iv, ok, ev, vecs, M = certified_E0(mu)
    enc[mu] = (iv, ev, vecs, M)
    okc &= ok
check("S5b certified enclosures of E0(mu) (width 2e-9) for mu = 3/4, 1, 5/4 via exact inertia counts", okc)
(E1iv, ev1, vecs1, M1) = enc[Fr(1)]
gap_point = Fr((ev1[0] + ev1[1]) / 2).limit_denominator(10 ** 12)
check("S5c nondegenerate ground state at mu=1: exactly one eigenvalue below E1_lo = %.6f" % float(gap_point),
      neg_count(M1, gap_point) == 1 and gap_point > E1iv[1])
# candidate eigenvector -> exact rational vector v; certified observable enclosures (Davis-Kahan)
v = [Fr(x).limit_denominator(10 ** 15) for x in vecs1[0]]
vv = sum(x * x for x in v)
Hv = [sum(M1[i][j] * v[j] for j in range(dim)) for i in range(dim)]
rho = sum(v[i] * Hv[i] for i in range(dim)) / vv
r2 = sum((Hv[i] - rho * v[i]) ** 2 for i in range(dim)) / vv
sin2 = r2 / (gap_point - rho) ** 2
sinb = sqrt_up(sin2)
check("S5d Davis-Kahan: sin(angle(v, ground state)) <= %.2e (rho < E1_lo)" % float(sinb), rho < gap_point and sinb < Fr(1, 10 ** 6))


def expect_diag(diag):
    return sum(diag[i] * v[i] * v[i] for i in range(dim)) / vv


def enclose(val, normA):
    err = 2 * normA * (sinb + sinb * sinb)
    return (val - err, val + err)


nq_v = {q: expect_diag([Fr(1 if q in s else 0) for s in basis]) for q in MODES}
nq_iv = {q: enclose(nq_v[q], Fr(1)) for q in MODES}
mu0_1 = Fr(min(q * q for q in MODES if q not in BF1)) - Fr(1, 2)


def e1(q):
    return abs(Fr(q * q) - mu0_1)


T_v = expect_diag([Tm[i][i] for i in range(dim)])
check("S5e for the exact rational state v: sum_q n(q) = N exactly", sum(nq_v.values()) == NP)
check("S5f for v: <T> - T_FS == sum_q e(q)|n(q) - 1_B(q)| exactly (Lemma 2.1)",
      T_v - T_FS == sum(e1(q) * abs(nq_v[q] - (1 if q in BF1 else 0)) for q in MODES))
normT = max(Tm[i][i] for i in range(dim))
K_iv = enclose(T_v - T_FS, normT)
Wv = sum(v[i] * sum(Wm[i][j] * v[j] for j in range(dim)) for i in range(dim)) / vv
normW = sqrt_up(sum(Wm[i][j] ** 2 for i in range(dim) for j in range(dim)))
w_iv = enclose(Wv - W_FS, normW)


def Ec(mu):
    iv = enc[mu][0]
    EFS = T_FS + mu * W_FS
    return (iv[0] - EFS, iv[1] - EFS)


Ecm, Ec0, Ecp = Ec(1 - h), Ec(Fr(1)), Ec(1 + h)
# sandwich: Ec(1) - (Ec(1)-Ec(1-h))/h <= K <= Ec(1) - (Ec(1+h)-Ec(1))/h
low_hi = Ec0[1] - (Ec0[0] - Ecm[1]) / h          # upper end of the lower bound enclosure
up_lo = Ec0[0] - (Ecp[1] - Ec0[0]) / h           # lower end of the upper bound enclosure
print("    K in [%.9f, %.9f];  sandwich: [%.6f , %.6f]" % (float(K_iv[0]), float(K_iv[1]), float(low_hi), float(up_lo)))
check("S5g Hellmann-Feynman sandwich  Ec(1)-D_-(h) <= K(psi) <= Ec(1)-D_+(h)  (Prop. 2.3), certified",
      K_iv[0] >= low_hi and K_iv[1] <= up_lo)
check("S5h supergradient: Ec(1+-h) <= Ec(1) +- h w(psi) (certified), w = <W>-W_FS",
      Ecp[1] <= Ec0[0] + h * w_iv[0] and Ecm[1] <= Ec0[0] - h * w_iv[1])
check("S5i energy split E0(1) - E_FS(1) = K + w: certified enclosures intersect",
      K_iv[0] + w_iv[0] <= Ec0[1] and Ec0[0] <= K_iv[1] + w_iv[1])
check("S5j concavity of Ec: Ec(1) >= (Ec(1-h)+Ec(1+h))/2 (certified)", Ec0[0] >= (Ecm[1] + Ecp[1]) / 2)


# ================================================================ S6
print("\n== S6: negative controls (each mutated claim must FAIL) ==")
# M1: wrong RPA normalisation x = g S (instead of 2 g S) on the energy side
KR_m1 = kappa_RHS(factor=1)
mutant("M1 E_bos built with x_l = g_l S_l (missing factor 2) still matches sum e n_RPA",
       not (KL[0] <= KR_m1[1] and KR_m1[0] <= KL[1]))
# M2: sum over half lattice Z^3_+ instead of Z^3_*
KR_m2 = kappa_RHS(half_lattice=True)
mutant("M2 correlation sum over Z^3_+ instead of Z^3_* still matches",
       not (KL[0] <= KR_m2[1] and KR_m2[0] <= KL[1]))
# M3: drop the hole side (inside Fermi ball) of the defect
KL_m3, _ = kappa_LHS(include_holes=False)
mutant("M3 particle side alone (holes dropped) still matches",
       not (KL_m3[0] <= KR[1] and KR[0] <= KL_m3[1]))
# M4: claim sum e n_RPA = E_bos (no Legendre/Hellmann-Feynman correction)
KR_m4 = kappa_RHS(use_F_only=True)
mutant("M4 sum_q e(q) n_RPA(q) = E_bos (instead of E_bos - E_bos') still matches",
       not (KL[0] <= KR_m4[1] and KR_m4[0] <= KL[1]))
# M5: wrong energy weight e(q) = | |q|^2 - kF^2 - 1 |
KL_m5, _ = kappa_LHS(e_fun=lambda q: abs(Fr(sq(q)) - BL.kF2 - 2))
mutant("M5 weight ||q|^2 - (kF^2+2)| (reference outside the gap [sup_B, inf_Bc]) still matches",
       not (KL_m5[0] <= KR[1] and KR[0] <= KL_m5[1]))
# M6: f-sum rule without the factor 1/2
Bm = Ball(Fr(5))
l6 = (1, 2, 0)
mutant("M6 f-sum rule sum lambda = |l|^2 N (no 1/2)",
       sum(lam(l6, p) for p in Bm.lune(l6)) != sq(l6) * Bm.N)
# M7: N >= (4pi/3) kF^3 (no sqrt3/2 shift) -- must fail somewhere
fail7 = False
for i in range(len(attained) - 1):
    s, s_next = attained[i], attained[i + 1]
    if not (Ncount(s) >= Fr(4, 3) * PI_LO * sqrt_dn(s_next) ** 3):
        fail7 = True
        break
mutant("M7 lattice count N >= (4pi/3) kF^3 for all kF", fail7)
# M8: #{0<|j|<=r} >= r^3 (constant 1 instead of 1/8)
mutant("M8 #{0<|j|<=r} >= 5 r^3 for all r >= 1 (constant above 4pi/3)",
       any(not ((Ncount(m) - 1) ** 2 >= 25 * (m + 1) ** 3) for m in range(1, 2001)))
# M9: reversed sandwich (K >= the upper bound)
mutant("M9 reversed Hellmann-Feynman inequality K >= Ec(1) - D_+(h)", not (K_iv[0] >= up_lo))
# M10: reversed lower bound (K <= Ec(1) - D_-(h))
mutant("M10 reversed lower inequality K <= Ec(1) - D_-(h)", not (K_iv[1] <= low_hi))
# M11: kinetic identity without the chemical-potential shift: sum |q|^2 |n-1_B| = K
n0, lhs0 = kin_records[0]
mutant("M11 <T>-T_FS = sum |q|^2 |n - 1_B| (unshifted weight)",
       lhs0 != sum(Fr(sq(q)) * abs(n0[q] - (1 if Bl.inB(q) else 0)) for q in support))
# M12: double-integral formula without the factor 1/2
mutant("M12 int dt/((t^2+a^2)(t^2+b^2)) = pi/(ab(a+b))",
       (Fr(1) / Fr(1, 2) - Fr(1) / Fr(5, 2)) / (2 * (Fr(25, 4) - Fr(1, 4))) != Fr(1) / (Fr(1, 2) * Fr(5, 2) * 3))
# M13: positivity bound Phi <= 1/(4 lambda) (too strong)
mutant("M13 Phi_l(lam) <= 1/(4 lam)", any(v[0] > 1 / (4 * lam0) for (key, lam0, fac), v in cacheP.items()))
# M14: claim the ground-state energy is attained by the Fermi sea in the toy model (no correlation)
mutant("M14 E0(1) = E_FS(1) in the interacting toy model", not (Ec0[0] <= 0 <= Ec0[1]))

# ---------------------------------------------------------------- summary
npass = sum(1 for _, ok in RESULTS if ok)
nkill = sum(1 for _, ok in MUTANTS if ok)
print("\nSUMMARY: %d/%d checks passed; %d/%d negative-control mutants killed" %
      (npass, len(RESULTS), nkill, len(MUTANTS)))
allok = npass == len(RESULTS) and nkill == len(MUTANTS) and len(MUTANTS) >= 8
print("OVERALL: " + ("ALL VERIFIED" if allok else "VERIFICATION FAILED"))
sys.exit(0 if allok else 1)
