#!/usr/bin/env python3
"""Checks for: unbiased-basis (UBB) feedback purification of a nine-level system.

Usage:  python3 -I -B verify_proposal.py                 run all default checks
        python3 -I -B verify_proposal.py --candidate F   check a "yes" certificate (JSON)

Python 3 standard library only.  Units: gamma = 1.
Scope: sample dynamics, exact finite certificates, a rank comparison and controls.
The general proofs are in sources.md. This program does not decide D = 9.
"""
import cmath
import json
import math
import sys
from fractions import Fraction as Fr
from itertools import combinations, permutations

COUNT = 0


class Reject(Exception):
    pass


def check(name, ok, detail=""):
    global COUNT
    COUNT += 1
    print(f"[{'PASS' if ok else 'FAIL'}] {COUNT:2d} {name}" + (f": {detail}" if detail else ""))
    if not ok:
        sys.exit(1)


def rejects(name, fn):
    try:
        fn()
    except Reject as e:
        check("control rejected - " + name, True, str(e))
    else:
        check("control rejected - " + name, False, "it was accepted")


# ---------------------------------------------------------------- cyclotomic field Q(zeta_n)
def polydiv(a, b):
    a = a[:]
    q = [0] * (len(a) - len(b) + 1)
    for i in range(len(q) - 1, -1, -1):
        c = a[i + len(b) - 1] // b[-1]
        q[i] = c
        for j, y in enumerate(b):
            a[i + j] -= c * y
    if any(a):
        raise ArithmeticError("division not exact")
    return q


def cyclotomic(n):
    p = [-1] + [0] * (n - 1) + [1]
    for d in range(1, n):
        if n % d == 0:
            p = polydiv(p, cyclotomic(d))
    return p


class Field:
    """Elements are tuples of rationals: coefficients of 1, z, ..., z^(phi-1)."""

    def __init__(self, n):
        self.n = n
        self.phi = cyclotomic(n)
        self.deg = d = len(self.phi) - 1
        self.pw = []
        v = [0] * d
        v[0] = 1
        for _ in range(n):
            self.pw.append(tuple(v))
            top = v[-1]
            v = [0] + v[:-1]
            v = [a - top * b for a, b in zip(v, self.phi)]
        self.zero = (0,) * d

    def root(self, k):
        return self.pw[k % self.n]

    def add(self, a, b):
        return tuple(x + y for x, y in zip(a, b))

    def scale(self, c, a):
        return tuple(c * x for x in a)

    def mul(self, a, b):
        out = [0] * self.deg
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    if y:
                        c = x * y
                        for k, t in enumerate(self.pw[(i + j) % self.n]):
                            out[k] += c * t
        return tuple(out)

    def conj(self, a):
        out = self.zero
        for i, x in enumerate(a):
            if x:
                out = self.add(out, self.scale(x, self.pw[-i % self.n]))
        return out

    def rational(self, c):
        return (c,) + (0,) * (self.deg - 1)

    def sign(self, a):
        """Exact sign of a real element: exact zero test, then rational interval bounds."""
        if a != self.conj(a):
            raise Reject("comparison of a non-real number")
        if not any(a):
            return 0
        prec = 80
        while prec <= 5120:
            err = Fr(1, 2 ** (prec - 8))
            s = sum(Fr(x) * cos_frac(i, self.n, prec) for i, x in enumerate(a))
            e = err * sum(abs(Fr(x)) for x in a)
            if abs(s) > e:
                return 1 if s > 0 else -1
            prec *= 2
        raise Reject("sign not resolved")


_PI = {}
_COS = {}


def pi_frac(prec):
    """pi with error below 2^-prec (Machin, integer arithmetic, 32 guard bits)."""
    if prec not in _PI:
        one = 1 << (prec + 32)

        def atan_inv(m):
            t = one // m
            s, k, sg = t, 3, -1
            while t:
                t //= m * m
                s += sg * (t // k)
                sg, k = -sg, k + 2
            return s

        _PI[prec] = Fr(4 * (4 * atan_inv(5) - atan_inv(239)), one)
    return _PI[prec]


def cos_frac(i, n, prec):
    """cos(2 pi i/n) with error below 2^-(prec-8)."""
    key = (i % n, n, prec)
    if key not in _COS:
        one = 1 << (prec + 32)
        j = i % n
        j = min(j, n - j)                       # angle in [0, pi]
        x = int(2 * pi_frac(prec) * j / n * one)
        x2 = x * x // one
        term = s = one
        k = 0
        while term:
            term = -term * x2 // one // ((k + 1) * (k + 2))
            if term == -1:
                term = 0
            s += term
            k += 2
        _COS[key] = Fr(s, one)
    return _COS[key]


# ---------------------------------------------------------------- the finite problem
def A_of(D):
    return Fr(D * D - 1, 24)


def weights(F, H, levels):
    """w_ij = |X_ij|^2, X = H^dag diag(levels) H / D.  Rows = levels, columns = states.
    Rejects unless H is a complex Hadamard matrix (exact test)."""
    D = len(H)
    if any(len(r) != D for r in H):
        raise Reject("matrix is not square")
    want = [Fr(2 * k - D + 1, 2) for k in range(D)]
    if sorted(levels) != want:
        raise Reject("levels are not those of J_z")
    C = [[F.conj(z) for z in r] for r in H]
    one = F.rational(1)
    for r in range(D):
        for c in range(D):
            if F.mul(H[r][c], C[r][c]) != one:
                raise Reject("an entry does not have modulus 1")
    w = [[F.zero] * D for _ in range(D)]
    for i in range(D):
        for j in range(i):
            g = x = F.zero
            for r in range(D):
                t = F.mul(C[r][i], H[r][j])
                g = F.add(g, t)
                x = F.add(x, F.scale(levels[r], t))
            if any(g):
                raise Reject("columns are not orthogonal")
            w[i][j] = w[j][i] = F.scale(Fr(1, D * D), F.mul(x, F.conj(x)))
    return w


def check_mixture(F, D, items, target=None):
    """items: (probability, H, levels, order).  Checks W(M) >= (M-1)*target for M = 2..D-1.
    Returns the list of slacks as floats."""
    target = A_of(D) if target is None else target
    if any(p < 0 for p, *_ in items) or sum(p for p, *_ in items) != 1:
        raise Reject("probabilities are not a distribution")
    tot = [F.zero] * (D + 1)
    for p, H, lev, order in items:
        if len(H) != D:
            raise Reject("wrong dimension")
        if sorted(order) != list(range(D)):
            raise Reject("order is not a permutation")
        w = weights(F, H, lev)
        s = F.zero
        for M in range(2, D + 1):
            for a in range(M - 1):
                s = F.add(s, w[order[M - 1]][order[a]])
            tot[M] = F.add(tot[M], F.scale(p, s))
    if tot[D] != F.rational(D * A_of(D)):
        raise Reject("total weight is wrong")
    out = []
    for M in range(2, D):
        d = F.add(tot[M], F.rational(-(M - 1) * target))
        if F.sign(d) < 0:
            raise Reject(f"condition M={M} fails")
        out.append(sum(float(x) * math.cos(2 * math.pi * i / F.n) for i, x in enumerate(d)))
    return out


def fourier(F, D):
    q = F.n // D
    return [[F.root(q * r * c) for c in range(D)] for r in range(D)]


def tensor(F, P, Q):
    return [[F.mul(p, q) for p in rp for q in rq] for rp in P for rq in Q]


def butson(F, E):
    q = F.n
    return [[F.root(e) for e in r] for r in E]


def zigzag(D):
    """Level order that imitates one period of a cosine: 0,2,4,...,5,3,1."""
    idx = list(range(0, D, 2)) + list(range(1, D, 2))[::-1]
    return [Fr(2 * k - D + 1, 2) for k in idx]


# ---------------------------------------------------------------- dynamics (floating point)
def rhs(y, w):
    """d ln(lambda_i)/dt, eigenvalues sorted downwards, y = ln(lambda)."""
    n = len(y)
    out = []
    for i in range(n):
        s = 0.0
        for j in range(n):
            if j != i and w[i][j]:
                s += w[i][j] / math.expm1(y[i] - y[j])
        out.append(8 * s)
    return out


def evolve(y, w, t, steps):
    h = t / steps
    for _ in range(steps):
        a = rhs(y, w)
        b = rhs([p + h / 2 * q for p, q in zip(y, a)], w)
        c = rhs([p + h / 2 * q for p, q in zip(y, b)], w)
        d = rhs([p + h * q for p, q in zip(y, c)], w)
        y = [p + h / 6 * (q + 2 * r + 2 * s + u) for p, q, r, s, u in zip(y, a, b, c, d)]
    return y


def matmul(P, Q):
    return [[sum(a * b for a, b in zip(r, c)) for c in zip(*Q)] for r in P]


def weak_step_check():
    """One weak measurement step with either outcome, D = 3, unbiased X.
    e2 = (1 - tr rho^2)/2 and e3 = det rho must change as the eigenvalue equation says."""
    lam = [0.6, 0.3, 0.1]
    om = cmath.exp(2j * math.pi / 3)
    T = [[om ** (r * c) / math.sqrt(3) for c in range(3)] for r in range(3)]
    X = [[sum(T[k][i].conjugate() * (k - 1) * T[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
    w = [[abs(X[i][j]) ** 2 if i != j else 0.0 for j in range(3)] for i in range(3)]
    dy = rhs([math.log(v) for v in lam], w)
    dl = [a * b for a, b in zip(lam, dy)]
    de2 = -sum(a * b for a, b in zip(lam, dl))
    de3 = lam[0] * lam[1] * lam[2] * sum(dy)
    errs = []
    for dt in (1e-6, 1e-8):
        X2 = matmul(X, X)
        worst = 0.0
        for s in (1, -1):
            K = [[(i == j) + s * math.sqrt(2 * dt) * X[i][j] - dt * X2[i][j] for j in range(3)] for i in range(3)]
            R = [[sum(K[i][k] * lam[k] * K[j][k].conjugate() for k in range(3)) for j in range(3)] for i in range(3)]
            tr = sum(R[i][i].real for i in range(3))
            R = [[z / tr for z in r] for r in R]
            e2 = (1 - sum(abs(z) ** 2 for r in R for z in r)) / 2
            e3 = (R[0][0] * (R[1][1] * R[2][2] - R[1][2] * R[2][1]) - R[0][1] * (R[1][0] * R[2][2] - R[1][2] * R[2][0])
                  + R[0][2] * (R[1][0] * R[2][1] - R[1][1] * R[2][0])).real
            e20 = (1 - sum(v * v for v in lam)) / 2
            worst = max(worst, abs((e2 - e20) / dt - de2), abs((e3 - lam[0] * lam[1] * lam[2]) / dt - de3))
        errs.append(worst)
    return errs


# ---------------------------------------------------------------- explicit examples
def example(D):
    half = Fr(1, 2)
    if D == 3:
        F = Field(3)
        return F, [(Fr(1), fourier(F, 3), [Fr(-1), Fr(0), Fr(1)], [0, 1, 2])]
    if D == 4:
        F = Field(2)
        F2 = fourier(F, 2)
        lev = [Fr(3, 2), Fr(1, 2), Fr(-1, 2), Fr(-3, 2)]
        return F, [(Fr(1), tensor(F, F2, F2), lev, [0, 2, 3, 1])]
    if D == 6:
        F = Field(6)
        H = tensor(F, fourier(F, 2), fourier(F, 3))
        l1 = [a + b for a in (half, -half) for b in (2, 0, -2)]
        l2 = [a + b for a in (3 * half, -3 * half) for b in (1, 0, -1)]
        return F, [(half, H, l1, [0, 1, 2, 3, 4, 5]), (half, H, l2, [0, 3, 1, 4, 2, 5])]
    if D == 7:
        F = Field(6)
        E = [[0, 0, 0, 0, 0, 0, 0], [0, 1, 4, 5, 3, 3, 1], [0, 4, 1, 3, 5, 3, 1], [0, 5, 3, 1, 4, 1, 3],
             [0, 3, 5, 4, 1, 1, 3], [0, 3, 3, 1, 1, 4, 5], [0, 1, 1, 3, 3, 5, 4]]
        H = butson(F, E)
        lev = [Fr(v) for v in (1, 3, 2, -2, -3, 0, -1)]
        w = weights(F, H, lev)
        val = lambda i, j: float(w[i][j][0]) + 0.5 * float(w[i][j][1])

        def heavy_first(t):          # put the heaviest edge of a triple first
            i, j = max(combinations(t, 2), key=lambda e: val(*e))
            return [i, j, next(k for k in t if k not in (i, j))]
        o = heavy_first((0, 5, 6)) + [3] + heavy_first((1, 2, 4))[::-1]
        return F, [(half, H, lev, o), (half, H, lev, o[::-1])]
    raise ValueError(D)


def load_candidate(obj):
    D, n = obj["D"], obj["n"]
    if type(D) is not int or type(n) is not int or not 3 <= D <= 64 or not 1 <= n <= 5000:
        raise Reject("bad D or n")
    F = Field(n)

    def entry(e):
        if type(e) is int:                       # root of unity zeta_n^e
            return F.root(e)
        if type(e) is not list or any(type(t) is not str and type(t) is not int for t in e):
            raise Reject("bad entry; decimals are not accepted")
        z = F.zero                               # sum_k c_k zeta_n^k, c_k rational strings
        for k, c in enumerate(e):
            z = F.add(z, F.scale(Fr(c), F.root(k)))
        return z

    items = []
    for it in obj["protocol"]:
        if type(it["probability"]) is float or any(type(x) is float for x in it["levels"]):
            raise Reject("decimals are not accepted")
        items.append((Fr(it["probability"]), [[entry(e) for e in r] for r in it["matrix"]],
                      [Fr(x) for x in it["levels"]], it["order"]))
    return F, D, items


def run_candidate(path):
    try:
        with open(path) as fh:
            F, D, items = load_candidate(json.load(fh))
        if D != 9:
            raise Reject(f"D = {D}; the question asks for D = 9")
        sl = check_mixture(F, D, items)
    except (Reject, KeyError, TypeError, ValueError, ZeroDivisionError, IndexError, OSError) as e:
        print("REJECTED:", type(e).__name__, e)
        return 1
    print("ACCEPTED: speed-up 80/3 is reached for D = 9; slacks", [round(s, 6) for s in sl])
    return 0


def minor_step(lam, w, m):
    """Return e_m and its drift from the principal minors of the SME (gamma=1).

    Work before cancellations. The diagonal drift changes one factor of a
    minor and an off-diagonal noise pair replaces two factors. No division by
    eigenvalues or gaps is needed, including at zero or repeated eigenvalues.
    """
    indices = range(len(lam))
    diag = [-2 * sum(w[i][j] * (a - b) for j, b in enumerate(lam))
            for i, a in enumerate(lam)]
    value = drift = Fr(0)
    for subset in combinations(indices, m):
        value += math.prod(lam[i] for i in subset)
        for i in subset:
            drift += diag[i] * math.prod(lam[k] for k in subset if k != i)
        for i, j in combinations(subset, 2):
            rest = math.prod(lam[k] for k in subset if k != i and k != j)
            drift -= 2 * w[i][j] * (lam[i] + lam[j]) ** 2 * rest
    return value, drift


def rank_checks():
    """Use exact rational weights from genuine UBB examples in D=4 and D=9."""
    F, items = example(4)
    _, H, levels, order = items[0]
    edges = weights(F, H, levels)
    w4 = [[edges[i][j][0] for j in order] for i in order]
    binary = [Fr(3, 4), Fr(1, 4), Fr(0), Fr(0)]
    e2, de2 = minor_step(binary, w4, 2)
    e3, de3 = minor_step(binary, w4, 3)
    check("D=4: binary rate 8 on an edge of weight 1 (PRX Sec. VI)",
          w4[0][1] == 1 and e2 == Fr(3, 16) and -de2 / e2 == 8 and e3 == de3 == 0)
    e3, de3 = minor_step([Fr(i, 10) for i in (4, 3, 2, 1)], w4, 3)
    check("D=4: same basis, full-rank e3 rate 10 gives ceiling 5",
          e3 > 0 and -de3 / e3 == 10 and -de3 / (2 * e3) == 8 * A_of(4))

    F = Field(3)
    T = fourier(F, 3)
    edges = weights(F, tensor(F, T, T), list(range(-4, 5)))
    w = [[z[0] for z in row] for row in edges]
    inside = [sum(w[i][j] for i, j in combinations(subset, 2))
              for subset in combinations(range(9), 8)]
    check("D=9: all nine eight-column subsets have weight 70/3",
          all(z == F.rational(z[0]) for row in edges for z in row)
          and all(s == Fr(70, 3) for s in inside))
    rate = Fr(560, 3)
    for label, nums in (("distinct", range(9, 0, -1)), ("tied", [1] * 9),
                        ("near rank two", [10**8, 10**6, 7, 6, 5, 4, 3, 2, 1])):
        lam = [Fr(i, sum(nums)) for i in nums]
        e8, de8 = minor_step(lam, w, 8)
        impurity = 1 - sum(x*x for x in lam)
        check("D=9: e8 rate 560/3 and 0 < e8 <= 9 L^7 (" + label + ")",
              0 < e8 <= 9 * impurity**7 and -de8 / e8 == rate)
    check("D=9: e8 and its drift vanish at rank two",
          minor_step(binary + [Fr(0)] * 5, w, 8) == (0, 0))
    # This is the reported odd-D trend, not a claim to have found its matrix.
    proxy = Fr((9 - 1)**2, 2)
    check("D=9: reported binary estimate 32 would require 7*32 > 560/3",
          proxy == 32 and 7 * proxy > rate and rate / 7 == 8 * A_of(9) == Fr(80, 3))


# ---------------------------------------------------------------- default run
def main():
    print("Part A. Reduction from the measurement dynamics")
    e = weak_step_check()
    check("eigenvalue equation agrees with a direct weak-measurement step (D=3)", e[1] < 1e-2 and e[1] < e[0] / 3,
          f"error {e[0]:.1e} at dt=1e-6, {e[1]:.1e} at dt=1e-8")
    D = 5
    wbar = float(2 * A_of(D) / (D - 1))
    u = [[wbar * (i != j) for j in range(D)] for i in range(D)]
    y = [-0.01, -5.0, -5.001, -5.003, -5.0035]
    z = math.log(sum(math.exp(v) for v in y))
    y = [v - z for v in y]
    g0 = min(a - b for a, b in zip(y, y[1:]))
    y1 = evolve(y, u, 1e-4, 4000)
    g1 = min(a - b for a, b in zip(y1, y1[1:]))
    check("equal weights widen the smallest gap at rate >= 8*wbar", g1 - g0 >= 8 * wbar * 1e-4, f"{g0:.2e} -> {g1:.2e}")
    # impurity as the sum over i != j of lambda_i lambda_j (no cancellation; trace is conserved)
    L = lambda v: 2 * sum(math.exp(a + b) for a, b in combinations(v, 2))
    y2 = evolve([v - math.log(sum(math.exp(-6.0 * k) for k in range(D))) for v in (-6.0 * k for k in range(D))], u, 1.0, 4000)
    y3 = evolve(y2, u, 0.5, 2000)
    r = math.log(L(y2) / L(y3)) / 0.5
    check("equal weights give the published lower bound 2(D+1)/3 (D=5)", abs(r - 4) < 1e-6, f"rate {r:.8f}")
    F, items = example(4)
    w = weights(F, items[0][1], items[0][2])
    o = items[0][3]
    W = [[float(w[a][b][0]) for b in o] for a in o]
    # keep the order with probability 5/8, swap labels 1 and 2 with probability 3/8:
    # then w01 = 5/8 and w02 + w12 = 5/8, so both leading errors decay at 8*(5/8) = 5
    t = [0, 2, 1, 3]
    Wm = [[(5 * W[i][j] + 3 * W[t[i]][t[j]]) / 8 for j in range(4)] for i in range(4)]
    eps = 1e-3
    Wm = [[(1 - eps) * Wm[i][j] + eps * float(2 * A_of(4) / 3) * (i != j) for j in range(4)] for i in range(4)]
    z = math.log(sum(math.exp(-14.0 * k) for k in range(4)))
    y = [-14.0 * k - z for k in range(4)]
    y4 = evolve(y, Wm, 1.0, 4000)
    y5 = evolve(y4, Wm, 1.0, 4000)
    r = math.log(L(y4) / L(y5))
    check("explicit D=4 protocol purifies at a rate close to the limit 5", 4.98 < r <= 5.0 + 1e-6, f"rate {r:.5f}")

    print("Part B. Limit (D^2-1)/3 and the dimensions where it is reached")
    for D, S in ((3, Fr(8, 3)), (4, Fr(5)), (6, Fr(35, 3)), (7, Fr(16))):
        F, items = example(D)
        sl = check_mixture(F, D, items)
        check(f"D={D}: exact protocol reaches {S}", 8 * A_of(D) == S, "slacks " + ", ".join(f"{s:.4f}" for s in sl))
    F, items = example(7)
    w = weights(F, items[0][1], items[0][2])
    check("D=7: every column of |X|^2 sums to (D^2-1)/12", all(
        tuple(sum(Fr(w[i][j][k]) for j in range(7)) for k in range(2)) == (Fr(4), 0) for i in range(7)))
    # D = 5: all matrices are equivalent to the Fourier matrix (Haagerup); numbers a + b*sqrt5
    best = (Fr(0), Fr(0))
    key = lambda q: float(q[0]) + float(q[1]) * math.sqrt(5)
    for p in permutations(range(-2, 3)):
        r1 = sum(p[k] * p[(k + 1) % 5] for k in range(5))
        r2 = sum(p[k] * p[(k + 2) % 5] for k in range(5))
        v = (Fr(10) - Fr(r1 + r2, 2), Fr(r1 - r2, 2))
        # For every permutation r1+r2=-5, so the rational part is fixed.
        if v[0] != Fr(25, 2):
            raise ArithmeticError("unexpected D=5 autocorrelation sum")
        if v[1] > best[1]:
            best = v
    c5 = (best[0] / 25, best[1] / 25)
    check("D=5: largest single weight is (25+11 sqrt5)/50", c5 == (Fr(1, 2), Fr(11, 50)), f"{key(c5):.9f}")
    check("D=5: it is below A=1, so S = 4+44 sqrt5/25 < 8", 5 * Fr(11, 50) ** 2 < Fr(1, 4), f"S = {8*key(c5):.9f}")

    print("Part C. The open case D=9")
    D = 9
    A = A_of(D)
    check("D=9: A = 10/3 and limit 8A = 80/3 lies below D^2/2", A == Fr(10, 3) and 8 * A == Fr(80, 3) < Fr(81, 2))
    F9 = Field(9)
    H = fourier(F9, 9)
    w = weights(F9, H, zigzag(9))
    c = {d: w[0][d] for d in range(1, 5)}
    same = all(w[i][j] == c[min((i - j) % 9, (j - i) % 9)] for i in range(9) for j in range(9) if i != j)
    num = lambda a: sum(float(x) * math.cos(2 * math.pi * i / 9) for i, x in enumerate(a))
    lo = Fr(26337, 8000)
    check("Fourier matrix, zigzag levels: circulant weights", same, ", ".join(f"c{d}={num(c[d]):.6f}" for d in c))
    check("D=9: S >= 8 c1 > 26.337", F9.sign(F9.add(c[1], F9.rational(-lo))) > 0, f"8 c1 = {8*num(c[1]):.6f}")
    sl = check_mixture(F9, 9, [(Fr(1), H, zigzag(9), list(range(9)))], target=lo)
    check("D=9: all conditions hold with A replaced by 26337/8000", min(sl) >= 0)
    q = F9.zero
    for Q in ((0, 1, 2, 3), (5, 6, 7, 8)):
        for i, j in combinations(Q, 2):
            q = F9.add(q, w[i][j])
    check("D=9: this matrix gives w(Q)+w(Q') = 19.8287 < 20", F9.sign(F9.add(q, F9.rational(-20))) < 0 and abs(num(q) - 19.8287) < 1e-4, f"{num(q):.6f}")
    ok = True
    ratio = 0
    for D in range(3, 60):
        x = zigzag(D)
        z = sum(float(v) * cmath.exp(2j * math.pi * k / D) for k, v in enumerate(x))
        ratio = abs(z) ** 2 / D ** 2 / float(A_of(D))
        ok = ok and 96 / math.pi ** 4 - 1e-9 < ratio < 1 + 1e-9
    check("c1/A stays between 96/pi^4 and 1 for D=3..59 (floating point)", ok, f"D=59: {ratio:.6f}, 96/pi^4 = {96/math.pi**4:.6f}")

    print("Part D. Binary estimate and full-rank obstruction (exact arithmetic)")
    rank_checks()
    print("Part E. Negative controls")
    F, items = example(7)
    rejects("D=7 matrix used without reversal", lambda: check_mixture(F, 7, [(Fr(1),) + items[0][1:]]))
    F5 = Field(5)
    rejects("D=5 Fourier matrix at the limit", lambda: check_mixture(F5, 5, [(Fr(1), fourier(F5, 5), zigzag(5), list(range(5)))]))
    rejects("D=9 Fourier matrix at the limit", lambda: check_mixture(F9, 9, [(Fr(1), H, zigzag(9), list(range(9)))]))
    P, it6 = example(6)
    rejects("D=6 first matrix alone", lambda: check_mixture(P, 6, [(Fr(1),) + it6[0][1:]]))
    rejects("D=6 probabilities that sum to 3/2", lambda: check_mixture(P, 6, [it6[0], (Fr(1),) + it6[1][1:]]))
    bad = [r[:] for r in H]
    bad[1][1] = F9.root(2)
    rejects("one changed phase", lambda: weights(F9, bad, zigzag(9)))
    bad2 = [r[:] for r in H]
    bad2[2][2] = F9.scale(2, bad2[2][2])
    rejects("one entry of modulus 2", lambda: weights(F9, bad2, zigzag(9)))
    rejects("stretched levels", lambda: weights(F9, H, [2 * v for v in zigzag(9)]))
    rejects("repeated state in the order", lambda: check_mixture(F9, 9, [(Fr(1), H, zigzag(9), [0, 1, 2, 3, 4, 5, 6, 7, 7])]))
    cand = {"D": 9, "n": 9, "protocol": [{"probability": "1", "matrix": [[r * k % 9 for k in range(9)] for r in range(9)],
                                          "levels": [str(v) for v in zigzag(9)], "order": list(range(9))}]}

    def through_loader(o):
        G, D, it = load_candidate(json.loads(json.dumps(o)))
        return check_mixture(G, D, it)
    rejects("candidate file with the Fourier matrix", lambda: through_loader(cand))
    dec = json.loads(json.dumps(cand))
    dec["protocol"][0]["matrix"][0][0] = 1.0
    rejects("candidate file with a decimal entry", lambda: through_loader(dec))
    good = {"D": 6, "n": 6, "protocol": [
        {"probability": "1/2", "matrix": [[3 * a * c + 2 * b * d for c in range(2) for d in range(3)] for a in range(2) for b in range(3)],
         "levels": [str(v) for v in lev], "order": o} for _, _, lev, o in it6]}
    check("candidate loader accepts the D=6 protocol", min(through_loader(good)) >= 0)
    print(f"All {COUNT} checks passed. D = 9 is not decided by this program.")


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--candidate":
        sys.exit(run_candidate(sys.argv[2]))
    if len(sys.argv) != 1:
        print(__doc__)
        sys.exit(2)
    main()
