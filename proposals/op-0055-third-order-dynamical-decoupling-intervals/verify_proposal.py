#!/usr/bin/env python3
"""Exact checks for third-order dynamical decoupling of one qubit.

Python standard library only, single-threaded, no floating point in any test.

  python3 -I verify_proposal.py                    benchmarks, lower bound, controls
  python3 -I verify_proposal.py --candidate FILE   test a sequence (exit 0 if valid)

A sequence is a list of (weight w_j, quaternion q_j). The free-evolution length is
w_j |q_j|^2 and the frame is the unitary U_j = q_j/|q_j| with 1, i, j, k standing
for I, -iX, -iY, -iZ. Numbers lie in Q(theta), theta a real root of a monic
polynomial f. A number is a list of rationals [c0, c1, ...] = c0 + c1 theta + ...

Candidate JSON: {"order": 3, "minpoly": ["-2","0","1"], "root": ["1","2"],
  "intervals": [{"w": ["1/4"], "q": [["1"],["0"],["0"],["0"]]}, ...]}
"minpoly" lists the coefficients of f from constant to leading term 1.
"root" isolates theta: f must change sign there and have one root.

Scope: the script certifies 10 <= N <= 14 at order three and N = 7 at order two,
both for arbitrary unitary pulses. It does not decide the open question.
"""
import argparse
import json
import sys
from fractions import Fraction as F

if sys.flags.optimize:
    sys.exit("Run without -O.")


# ---------- real number field Q[x]/(f) with a chosen real root ----------
class Field:
    def __init__(self, minpoly, lo, hi):
        self.f = [F(c) for c in minpoly]
        self.d = len(self.f) - 1
        if self.d < 1 or self.f[-1] != 1:
            raise ValueError("minpoly must be monic of degree at least 1")
        self.lo, self.hi = F(lo), F(hi)
        ev = lambda x: sum(c * x ** i for i, c in enumerate(self.f))
        if self.lo >= self.hi or ev(self.lo) * ev(self.hi) >= 0:
            raise ValueError("no sign change on the root interval")
        if sturm_count(self.f, self.lo, self.hi) != 1:
            raise ValueError("the root interval must contain one root")
        sign = 1 if ev(self.hi) > 0 else -1
        for _ in range(120):
            m = (self.lo + self.hi) / 2
            if ev(m) * sign > 0:
                self.hi = m
            else:
                self.lo = m

    def num(self, c):
        c = [F(x) for x in (c if isinstance(c, (list, tuple)) else [c])]
        if len(c) > self.d:
            raise ValueError("too many coefficients")
        return tuple(c + [F(0)] * (self.d - len(c)))

    def mul(self, a, b):
        out = [F(0)] * (2 * self.d - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    if y:
                        out[i + j] += x * y
        for i in range(len(out) - 1, self.d - 1, -1):
            c = out[i]
            if c:
                for j in range(self.d):
                    out[i - self.d + j] -= c * self.f[j]
        return tuple(out[:self.d])

    def positive(self, a):
        """True only if interval arithmetic proves a > 0."""
        lo = hi = F(0)
        for c in reversed(a):
            p = [lo * self.lo, lo * self.hi, hi * self.lo, hi * self.hi]
            lo, hi = min(p) + c, max(p) + c
        return lo > 0


def sturm_count(f, a, b):
    seq = [list(f), [i * c for i, c in enumerate(f)][1:]]
    while len(seq[-1]) > 1:
        r, g = list(seq[-2]), seq[-1]
        while len(r) >= len(g):
            q = r[-1] / g[-1]
            for i in range(len(g)):
                r[len(r) - len(g) + i] -= q * g[i]
            r.pop()
        while r and r[-1] == 0:
            r.pop()
        if not r:
            break
        seq.append([-c for c in r])

    def changes(x):
        v = [sum(c * x ** i for i, c in enumerate(p)) for p in seq]
        v = [y for y in v if y]
        return sum(s * t < 0 for s, t in zip(v, v[1:]))
    return changes(a) - changes(b)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def scale(r, a):
    return tuple(r * x for x in a)


# ---------- quaternions over the field ----------
SIGN = [[(0, 1), (1, 1), (2, 1), (3, 1)], [(1, 1), (0, -1), (3, 1), (2, -1)],
        [(2, 1), (3, -1), (0, -1), (1, 1)], [(3, 1), (2, 1), (1, -1), (0, -1)]]


def qmul(K, p, q):
    out = [K.num(0)] * 4
    for a in range(4):
        if any(p[a]):
            for b in range(4):
                if any(q[b]):
                    c, s = SIGN[a][b]
                    out[c] = add(out[c], scale(s, K.mul(p[a], q[b])))
    return out


def qadd(p, q):
    return [add(a, b) for a, b in zip(p, q)]


def letters(K, w, q):
    """Generators during one interval: length * (I; rotated X, Y, Z) as quaternions."""
    bar = [q[0]] + [scale(-1, c) for c in q[1:]]
    out = []
    for b in range(4):
        unit = [K.num(int(b == a)) for a in range(4)]
        out.append([K.mul(w, c) for c in qmul(K, qmul(K, q, unit), bar)])
    return out


def dyson(K, seq, order):
    """Coefficients of all bath words of length <= order. Letter 0 is B_0."""
    one = [K.num(int(a == 0)) for a in range(4)]
    total = {(): one}
    for w, q in seq:
        L = letters(K, w, q)
        step = {(): one}
        layer, fact = {(): one}, 1
        for m in range(1, order + 1):
            layer = {u + (b,): qmul(K, x, L[b]) for u, x in layer.items() for b in range(4)}
            fact *= m
            for u, x in layer.items():
                step[u] = [scale(F(1, fact), c) for c in x]
        new = {}
        for u in step:
            acc = [K.num(0)] * 4
            for i in range(len(u) + 1):
                if u[:i] in total:  # absent words still have coefficient 0
                    acc = qadd(acc, qmul(K, total[u[:i]], step[u[i:]]))
            new[u] = acc
        total = new
    return total


def decouples(K, seq, order):
    """True iff every word of length <= order has a coefficient proportional to I."""
    return all(not any(y) for x in dyson(K, seq, order).values() for y in x[1:])


def length(K, w, q):
    s = K.num(0)
    for c in q:
        s = add(s, K.mul(c, c))
    return K.mul(w, s)


def well_formed(K, seq):
    """Positive lengths, and neighbouring frames differ (as rotations)."""
    if not all(K.positive(length(K, w, q)) for w, q in seq):
        return False
    for (_, p), (_, q) in zip(seq, seq[1:]):
        if not any(any(add(K.mul(p[a], q[b]), scale(-1, K.mul(p[b], q[a]))))
                   for a in range(4) for b in range(a)):
            return False
    return True


def valid(K, seq, order):
    return well_formed(K, seq) and decouples(K, seq, order)


def pauli(K, word, times):
    return [(t, [K.num(int("IXYZ".index(c) == a)) for a in range(4)])
            for c, t in zip(word, times)]


# ---------- lower-bound certificates ----------
def certificate_value(u, v, k, poly):
    """int_[u,v] p + int_outside min(p,0) - (k/4) int_0^1 p, exactly.

    poly = (sign, roots) means p = sign * product (t - r). A positive value shows
    that k consecutive intervals cannot cover [u,v].
    """
    sign, roots = poly
    c = [F(sign)]
    for r in roots:
        c = [(c[i - 1] if i else 0) - r * (c[i] if i < len(c) else 0) for i in range(len(c) + 1)]
    prim = lambda t: sum(x * t ** (i + 1) / (i + 1) for i, x in enumerate(c))
    val = lambda t: sum(x * t ** i for i, x in enumerate(c))
    total = prim(v) - prim(u) - F(k, 4) * prim(F(1))
    cuts = sorted({F(0), u, v, F(1)} | {r for r in roots if 0 < r < 1})
    for a, b in zip(cuts, cuts[1:]):
        if not (u <= a and b <= v) and val((a + b) / 2) < 0:
            total += prim(b) - prim(a)
    return total


def check_chain(chain, degree):
    """chain[j] = (x_j, k, poly). Proves: after j intervals the elapsed time is < x_j."""
    ends = [F(0)]
    for x, k, poly in chain:
        if k > len(ends) or k > 3 or len(poly[1]) > degree:
            return False
        if not ends[-1] < x < 1 or certificate_value(ends[-k], x, k, poly) <= 0:
            return False
        ends.append(x)
    return True


def H(*v):
    return [F(x, 100) for x in v]


T = lambda n: F(n, 1000)
CHAIN2 = [(T(126), 1, (-1, H(88))), (T(251), 2, (-1, H(75))), (T(376), 3, (-1, H(63))),
          (T(626), 1, (1, H(-38))), (T(797), 2, (1, H(8))), (T(922), 3, (1, H(20)))]
CHAIN3 = [(T(69), 1, (1, H(77, 59))), (T(147), 2, (1, H(85, 50))), (T(235), 3, (1, H(93, 42))),
          (T(417), 1, (-1, H(93, 0))), (T(559), 2, (-1, H(87, 5))), (T(687), 3, (-1, H(83, 12))),
          (T(826), 1, (1, H(23, 12))), (T(918), 2, (1, H(37, 11))), (T(978), 3, (1, H(52, 6)))]


def rank(rows):
    rows, r = [list(map(F, x)) for x in rows], 0
    for c in range(len(rows[0])):
        p = next((i for i in range(r, len(rows)) if rows[i][c]), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        for i in range(r + 1, len(rows)):
            m = rows[i][c] / rows[r][c]
            rows[i] = [x - m * y for x, y in zip(rows[i], rows[r])]
        r += 1
    return r


def rotation_forms():
    """The nine entries of the unnormalised rotation matrix as symmetric 4x4 forms."""
    K = Field([-1, 1], 0, 2)
    ent = lambda q: [c[0] for L in letters(K, K.num(1), [K.num(x) for x in q])[1:] for c in L[1:]]
    e = [[int(a == b) for b in range(4)] for a in range(4)]
    diag = [ent(v) for v in e]
    forms = []
    for n in range(9):
        m = [[F(0)] * 4 for _ in range(4)]
        for a in range(4):
            m[a][a] = diag[a][n]
            for b in range(a):
                s = ent([x + y for x, y in zip(e[a], e[b])])[n]
                m[a][b] = m[b][a] = (s - diag[a][n] - diag[b][n]) / 2
        forms.append(m)
    return forms


# ---------- benchmark data ----------
def field14():
    """theta^2 = 214 - 140 sqrt2, theta = 4.0012..., so sqrt2 = (214 - theta^2)/140."""
    return Field([6596, 0, -428, 0, 1], 4, 5)


WORD14 = "IXIYZYZIXIXZYZ"


def times14(K):
    r2, s = K.num([F(214, 140), 0, F(-1, 140)]), K.num([0, 1])
    lin = lambda a, b, c: scale(F(1, 32), add(add(K.num(a), scale(b, r2)), scale(c, s)))
    a, b = lin(4, -2, 0), lin(8, -4, 0)
    c, d = lin(10, -3, -1), lin(10, -7, 1)
    e, f = lin(-10, 7, 1), lin(-10, 11, -1)
    half = [a, b, a, c, d, e, f]
    return half + half[::-1]


def qdd3():
    """QDD_3 with 16 intervals: UDD_3 fractions (2-r, r, r, 2-r)/4, r = sqrt2."""
    K = Field([-2, 0, 1], 1, 2)
    u = [K.num([F(1, 2), F(-1, 4)]), K.num([0, F(1, 4)])]
    u = u + u[::-1]
    word = "".join("IXIX" if i % 2 == 0 else "ZYZY" for i in range(4))
    return K, pauli(K, word, [K.mul(x, y) for x in u for y in u])


def check(name, ok):
    if not ok:
        print("FAIL", name)
        sys.exit(1)
    print("PASS", name)


def default_run():
    Q = Field([-1, 1], 0, 2)
    K = field14()

    print("[1] Upper bounds: explicit sequences")
    seq4 = pauli(Q, "IXYZ", [Q.num(F(1, 4))] * 4)
    check("order 1: four equal intervals I X Y Z", valid(Q, seq4, 1))
    seq7 = pauli(Q, "IXYZYXI", [Q.num(F(n, 8)) for n in (1, 1, 1, 2, 1, 1, 1)])
    check("order 2: seven intervals I X Y Z Y X I", valid(Q, seq7, 2))
    K2, seq16 = qdd3()
    check("order 3: quadratic decoupling, 16 intervals", valid(K2, seq16, 3))
    t = times14(K)
    r2 = K.num([F(214, 140), 0, F(-1, 140)])
    check("field data: theta > 0, sqrt2 > 0, sqrt2^2 = 2",
          K.positive(K.num([0, 1])) and K.positive(r2) and K.mul(r2, r2) == K.num(2))
    seq14 = pauli(K, WORD14, t)
    total = K.num(0)
    for x in t:
        total = add(total, x)
    check("the 14 lengths are positive and sum to 1", all(map(K.positive, t)) and total == K.num(1))
    check("order 3: 14 intervals " + WORD14 + ", all 63 forbidden words vanish", valid(K, seq14, 3))
    check("the 14-interval sequence does not reach order 4", not decouples(K, seq14, 4))

    print("[2] Lower bounds for arbitrary unitary pulses")
    forms = rotation_forms()
    check("rotation entries span the 9 traceless symmetric 4x4 forms",
          all(sum(m[a][a] for a in range(4)) == 0 for m in forms)
          and rank([[m[a][b] for a in range(4) for b in range(a + 1)] for m in forms]) == 9)
    check("order 2: six intervals end before 0.922, so N >= 7",
          check_chain(CHAIN2, 1) and len(CHAIN2) == 6)
    check("order 3: nine intervals end before 0.978, so N >= 10",
          check_chain(CHAIN3, 2) and len(CHAIN3) == 9)
    ends, acc = [], F(0)
    for n in (1, 1, 1, 2, 1, 1):
        acc += F(n, 8)
        ends.append(acc)
    check("the 7-interval sequence respects every order-2 bound",
          all(e < c[0] for e, c in zip(ends, CHAIN2)))
    acc, ok = K.num(0), True
    for x, c in zip(t, CHAIN3):
        acc = add(acc, x)
        ok = ok and K.positive(add(K.num(c[0]), scale(-1, acc)))
    check("the 14-interval sequence respects every order-3 bound", ok)

    print("[3] Negative controls (each defective input must be rejected)")
    check("reject 14 equal intervals", not decouples(K, pauli(K, WORD14, [K.num(F(1, 14))] * 14), 3))
    bad = list(t)
    bad[3], bad[4] = add(bad[3], K.num(F(1, 10 ** 9))), add(bad[4], K.num(F(-1, 10 ** 9)))
    check("reject a timing error of 1e-9", not decouples(K, pauli(K, WORD14, bad), 3))
    check("reject one wrong frame", not decouples(K, pauli(K, "IXIYZYZIXIXZYX", t), 3))
    check("reject 13 intervals after merging the last two",
          not decouples(K, pauli(K, WORD14[:13], t[:12] + [add(t[12], t[13])]), 3))
    other = Field([6596, 0, -428, 0, 1], -5, -4)
    conj = pauli(other, WORD14, times14(other))
    check("reject the algebraic conjugate: equations hold, one length is negative",
          decouples(other, conj, 3) and not well_formed(other, conj))
    check("reject the 7-interval sequence at order 3", not decouples(Q, seq7, 3))
    check("reject the 4-interval sequence at order 2", not decouples(Q, seq4, 2))
    split = seq7[:3] + [(Q.num(F(1, 8)), seq7[3][1])] * 2 + seq7[4:]
    check("reject a repeated frame counted as two intervals", not well_formed(Q, split))
    tight = [(T(60),) + CHAIN3[0][1:]] + CHAIN3[1:]
    check("reject a false bound x_1 = 0.060", not check_chain(tight, 2))
    check("reject order-3 polynomials used at order 2", not check_chain(CHAIN3, 1))
    print("ALL CHECKS PASSED: 10 <= N <= 14 at order 3; N = 7 at order 2.")
    print("Not decided: whether 10, 11, 12 or 13 intervals suffice at order 3.")


def candidate(path):
    with open(path, encoding="utf-8") as fh:
        data = json.load(fh)
    K = Field(data["minpoly"], *data["root"])
    seq = [(K.num(x["w"]), [K.num(c) for c in x["q"]]) for x in data["intervals"]]
    if any(len(q) != 4 for _, q in seq):
        raise ValueError("a quaternion needs four entries")
    order = int(data.get("order", 3))
    ok = bool(seq) and order >= 1 and valid(K, seq, order)
    print("%s: %d intervals, order %d" % ("VALID" if ok else "INVALID", len(seq), order))
    return 0 if ok else 1


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate")
    args = ap.parse_args()
    if args.candidate:
        sys.exit(candidate(args.candidate))
    default_run()
