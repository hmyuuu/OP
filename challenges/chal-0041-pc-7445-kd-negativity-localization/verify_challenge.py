#!/usr/bin/env python3
"""Exact verifier for the challenge to Physics Commons PC-7445, part (b).

Standard library only. All probabilities, Kirkwood-Dirac (KD) entries, Chernoff
coefficients and finite-N errors are exact rationals. No floating point enters a
decision; floats appear only in printed logarithms.

Model (from the card): photon in state psi on d paths, readout basis {m}, one absorber
in path a multiplies that amplitude by r = sqrt(t). Outcomes are the d clicks plus
"absorbed". r is taken rational, so t = r^2 is rational too.

Exponent of localization = min over path pairs of -log F(P_a, P_b), where
F(P,Q) = inf_{0<=s<=1} sum_x P(x)^s Q(x)^(1-s)   (0^0 terms follow the limit s->0+,1-).
"""
import sys
from fractions import Fraction as Fr
from itertools import combinations
from math import comb, isqrt, log

if not __debug__:
    raise SystemExit("run without -O: this verifier relies on assert")

COUNT = 0


def check(ok, label):
    global COUNT
    if not ok:
        print("FAIL  " + label)
        print("RESULT: CHALLENGE NOT CONFIRMED")
        sys.exit(1)
    COUNT += 1
    print("ok    " + label)


class Reject(Exception):
    """Raised when an input does not qualify for the claim being tested."""


# ---------- Gaussian rationals as (re, im) ----------
def g(x, y=0):
    return (Fr(x), Fr(y))


def mul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def conj(a):
    return (a[0], -a[1])


def n2(a):
    return a[0] ** 2 + a[1] ** 2


def inner(u, v):  # <u|v>
    re = im = Fr(0)
    for a, b in zip(u, v):
        z = mul(conj(a), b)
        re += z[0]
        im += z[1]
    return (re, im)


# ---------- physics: vectors may be unnormalized, norms are divided out exactly ----------
class Design:
    def __init__(self, name, psi, basis):
        self.name, self.psi, self.basis, self.d = name, psi, basis, len(psi)
        if len(basis) != self.d:
            raise Reject("readout is not a complete basis")
        for u, v in combinations(basis, 2):
            if inner(u, v) != (0, 0):
                raise Reject("readout is not orthogonal")
        self.np = inner(psi, psi)[0]
        self.nm = [inner(m, m)[0] for m in basis]
        if self.np <= 0 or min(self.nm) <= 0:
            raise Reject("zero vector")

    def probe(self):
        return [n2(z) / self.np for z in self.psi]

    def empty(self):
        return [n2(inner(m, self.psi)) / (k * self.np) for m, k in zip(self.basis, self.nm)]

    def kd(self, a, m):  # K(a,m) = <m|a><a|psi><psi|m>, the card's definition
        z = mul(mul(conj(self.basis[m][a]), self.psi[a]), conj(inner(self.basis[m], self.psi)))
        w = self.nm[m] * self.np
        return (z[0] / w, z[1] / w)

    def ntot(self):
        return sum((max(Fr(0), -self.kd(a, m)[0])
                    for a in range(self.d) for m in range(self.d)), Fr(0))

    def dark(self):
        """Dark outputs with their weights |<m|a>|^2 |<a|psi>|^2, order-free."""
        out = []
        for m, p in enumerate(self.empty()):
            if p == 0:
                out.append(tuple(n2(self.basis[m][a]) * n2(self.psi[a]) / (self.nm[m] * self.np)
                                 for a in range(self.d)))
        return sorted(out)

    def law(self, a, r):
        """Route 1: attenuate the amplitude of path a, then project."""
        v = [mul(z, g(r)) if i == a else z for i, z in enumerate(self.psi)]
        p = [n2(inner(m, v)) / (k * self.np) for m, k in zip(self.basis, self.nm)]
        return p + [(1 - r * r) * n2(self.psi[a]) / self.np]

    def law_kd(self, a, r):
        """Route 2: from the empty device, the KD entries and the dark-type term."""
        e, h, p = self.empty(), 1 - r, []
        for m in range(self.d):
            w = n2(self.basis[m][a]) * n2(self.psi[a]) / (self.nm[m] * self.np)
            p.append(e[m] - 2 * h * self.kd(a, m)[0] + h * h * w)
        return p + [(1 - r * r) * n2(self.psi[a]) / self.np]


# ---------- certified Chernoff coefficient ----------
def root(q):
    a, b = isqrt(q.numerator), isqrt(q.denominator)
    if a * a != q.numerator or b * b != q.denominator:
        raise Reject("no rational square root")
    return Fr(a, b)


def F(P, Q):
    """Exact infimum over s, by one of four elementary certificates."""
    assert sum(P) == 1 and sum(Q) == 1 and min(P + Q) >= 0
    if P == Q:
        return Fr(1)                                   # every s gives 1
    common = [(p, q) for p, q in zip(P, Q) if p > 0 and q > 0]
    if all(p >= q for p, q in common):                 # increasing in s: limit s -> 0+
        return sum((q for _, q in common), Fr(0))
    if all(p <= q for p, q in common):                 # decreasing in s: limit s -> 1-
        return sum((p for p, _ in common), Fr(0))
    diff = [(p, q) for p, q in zip(P, Q) if p != q]
    if len(diff) == 2 and diff[0] == diff[1][::-1]:    # x^s y^(1-s) + y^s x^(1-s) >= 2 sqrt(xy)
        x, y = diff[0]
        return sum((p for p, q in zip(P, Q) if p == q), Fr(0)) + 2 * root(x * y)
    raise Reject("no certificate applies")


def coefficient(D, r):
    """exp(-localization exponent): the worst (largest) pair coefficient."""
    laws = [D.law(a, r) for a in range(D.d)]
    if any(P == Q for P, Q in combinations(laws, 2)):
        return Fr(1)                                   # F <= 1 always, by weighted AM-GM
    return max(F(P, Q) for P, Q in combinations(laws, 2))


def bayes(P, Q, N):
    """Exact equal-prior minimum error after N trials (sum over outcome counts)."""
    k, tot = len(P), Fr(0)

    def rec(i, left, wp, wq):
        nonlocal tot
        if i == k - 1:
            tot += min(wp * P[i] ** left, wq * Q[i] ** left)
            return
        for c in range(left + 1):
            b = comb(left, c)
            rec(i + 1, left - c, wp * b * P[i] ** c, wq * b * Q[i] ** c)
    rec(0, N, Fr(1), Fr(1))
    return tot / 2


# ---------- designs ----------
def unit(d, a):
    return [g(int(i == a)) for i in range(d)]


def block(d, two, name, psi=None):
    """Two readout vectors on paths 0,1; every other path is read out directly."""
    pad = [g(0)] * (d - 2)
    return Design(name, psi or [g(1)] * d, [list(v) + pad for v in two] + [unit(d, a) for a in range(2, d)])


def A(d):
    return Design("A path readout", [g(1)] * d, [unit(d, a) for a in range(d)])


def B(d):
    return block(d, [(g(1), g(0, 1)), (g(1), g(0, -1))], "B circular pair")


def E(d):
    return block(d, [(g(1), g(1)), (g(1), g(-1))], "E balanced pair, dark port")


def G(r):
    return block(2, [(g(1), g(-r)), (g(r), g(1))], "G negative readout")


def S():
    return block(2, [(g(1), g(1)), (g(1), g(-1))], "S one lit path", [g(1), g(0)])


def refutes(D1, D2, r):
    """True iff the pair refutes 'the exponent depends on the dark outputs alone' while
    every other quantity named in the card is also equal. Otherwise raise Reject."""
    if not 0 <= r < 1:
        raise Reject("the card requires 0 <= t < 1")
    if D1.d != D2.d or D1.probe() != D2.probe():
        raise Reject("different probe")
    if D1.dark() != D2.dark():
        raise Reject("different dark-output data")
    if D1.ntot() != D2.ntot():
        raise Reject("different N_tot")
    if coefficient(D1, r) == coefficient(D2, r):
        raise Reject("equal exponents")
    return True


def rejected(fn, why):
    try:
        fn()
    except Reject as e:
        return why in str(e)
    return False


def main():
    grid = [Fr(k, 41) for k in range(41)]              # r = sqrt(t), 41 exact points
    half = Fr(1, 2)

    print("== 1. Model: two routes to the outcome laws agree ==")
    ok = True
    for r in grid:
        for D in [A(2), B(2), E(2), G(r), S(), A(5), B(5), E(5)]:
            for a in range(D.d):
                ok &= D.law(a, r) == D.law_kd(a, r) and sum(D.law(a, r)) == 1
            ok &= sum(D.law(a, r)[-1] for a in range(D.d)) / D.d == (1 - r * r) / D.d
    check(ok, "attenuated amplitudes = KD formula; laws sum to 1; mean dose (1-t)/d for every design")

    print("== 2. Literal clause of (b) fails for every d tested and every t on the grid ==")
    for d in range(2, 9):
        a, b = A(d), B(d)
        assert a.ntot() == b.ntot() == 0 and a.dark() == b.dark() == []
        ok = all(refutes(a, b, r) and coefficient(b, r) == 1
                 and coefficient(a, r) == 1 - (1 - r) ** 2 / d
                 and b.law(0, r) == b.law(1, r) for r in grid)
        check(ok, f"d={d}: same probe, N_tot=0, no dark output; F_A = 1-(1-sqrt t)^2/{d} < 1 = F_B")
    ok = all(E(d).dark() and E(d).ntot() == 0 and coefficient(E(d), r) == 1
             and E(d).law(0, r) == E(d).law(1, r) for d in range(2, 9) for r in grid)
    check(ok, "design E has a dark output that fires, yet its exponent is 0 (d=2..8)")

    print("== 3. Two paths, balanced probe: negativity loses one shot and wins asymptotically ==")
    # Cleared of the factor (1+t), all sides are polynomials in r of degree <= 6, so 41
    # points prove the identities for all r.
    ok = True
    for r in grid:
        t, gd = r * r, G(r)
        fa, fg = coefficient(A(2), r), coefficient(gd, r)
        ok &= gd.probe() == A(2).probe() and gd.dark() == [] and gd.ntot() == r * (1 - r) / (2 * (1 + t))
        ok &= 1 - fa == (1 - r) ** 2 / 2 and 1 - fg == (1 - t) ** 2 / (2 * (1 + t))
        ok &= (1 - fg) * (1 + t) == (1 - fa) * (1 + r) ** 2
        ea, eg = bayes(*[A(2).law(a, r) for a in (0, 1)], 1), bayes(*[gd.law(a, r) for a in (0, 1)], 1)
        ok &= eg - ea == t * (1 - t) / (2 * (1 + t))
        if r > 0:
            ok &= gd.ntot() > 0 and fg < fa and eg > ea
    check(ok, "0<t<1: N_tot(G)>0, one-shot error of G is larger, exponent of G is larger")
    check(all((1 + r) ** 2 / (1 + r * r) == (1 - coefficient(G(r), r)) / (1 - coefficient(A(2), r))
              for r in grid), "(1-F_G)/(1-F_A) = (1+sqrt t)^2/(1+t), which tends to 2 as t->1")
    ok = all(coefficient(S(), r) == r * r and S().ntot() == 0 and S().dark() == [] for r in grid)
    check(ok, "one lit path: N_tot=0, no dark output, F = t (optimal by #9016)")
    check(all(r * r < coefficient(G(r), r) for r in grid), "the one-lit-path design beats G at every t<1")

    print("== 4. Exact finite-N errors at t = 1/4 ==")
    laws = {k: [D.law(a, half) for a in (0, 1)] for k, D in
            [("A", A(2)), ("B", B(2)), ("E", E(2)), ("G", G(half)), ("S", S())]}
    Fs = {k: F(*v) for k, v in laws.items()}
    check(Fs == {"A": Fr(7, 8), "B": 1, "E": 1, "G": Fr(31, 40), "S": Fr(1, 4)},
          "F = 7/8 (A), 1 (B), 1 (E), 31/40 (G), 1/4 (S)")
    errs = {k: {N: bayes(*v, N) for N in (1, 2, 4, 8, 16, 32)} for k, v in laws.items()}
    check(all(errs[k][N] == Fs[k] ** N / 2 for k in "BEGS" for N in errs[k]),
          "B, E: error 1/2 at every N; G: (31/40)^N/2; S: (1/4)^N/2, exactly")
    check(all(errs["A"][N] <= Fs["A"] ** N / 2 for N in errs["A"]), "A: error <= (7/8)^N/2")
    check(errs["G"][1] == Fr(31, 80) > errs["A"][1] == Fr(5, 16) and errs["G"][32] < errs["A"][32],
          "G is worse than A at N=1 (31/80 > 5/16) and better at N=32")
    print("      N    A            B      E      G            S")
    for N in errs["A"]:
        print("      %-4d %.6e %.4f %.4f %.6e %.3e" % (N, *[float(errs[k][N]) for k in "ABEGS"]))
    print("      exponents: " + ", ".join(f"{k} {-log(v) + 0.0:.6f}" for k, v in Fs.items()))

    print("== 5. The source's presence/absence test behaves as the source says ==")
    ok = True
    for r in grid:
        absent = lambda D: D.empty() + [Fr(0)]
        s = 1 - (1 - r * r) / 2                        # survival probability S(t), P(a)=1/2
        for D in (A(2), B(2), E(2)):
            P1 = D.law(0, r)
            null = sum((p for p, e in zip(P1, D.empty()) if e == 0), Fr(0))
            ok &= F(absent(D), P1) == s - null         # Hance, Eq. (32)
        ok &= F(absent(A(2)), A(2).law(0, r)) == F(absent(B(2)), B(2).law(0, r))
        ok &= F(absent(E(2)), E(2).law(0, r)) == ((1 + r) / 2) ** 2
    check(ok, "Eq. (32) reproduced: absent/present exponent is equal for A and B, larger for E")
    check(all(law[-1] == (1 - r * r) / 2 for r in grid for law in (A(2).law(0, r), A(2).law(1, r))),
          "in localization absorption has the same probability under both hypotheses")

    print("== 6. Negative controls (each must be rejected) ==")
    check(rejected(lambda: refutes(A(2), E(2), half), "dark-output"), "control: pair with different dark outputs")
    check(rejected(lambda: refutes(A(2), G(half), half), "N_tot"), "control: pair with different N_tot")
    check(rejected(lambda: refutes(A(2), S(), half), "different probe"), "control: pair with different probes")
    check(rejected(lambda: refutes(A(3), A(3), half), "equal exponents"), "control: a design against itself")
    check(rejected(lambda: refutes(A(2), B(2), Fr(1)), "0 <= t < 1"), "control: transparent object, t=1")
    check(coefficient(A(2), Fr(1)) == coefficient(B(2), Fr(1)) == 1, "control: at t=1 the difference is gone")
    check(rejected(lambda: block(2, [(g(1), g(0, 1)), (g(1), g(0, 1))], "bad"), "not orthogonal"),
          "control: non-orthogonal readout")
    check(coefficient(G(Fr(0)), Fr(0)) == coefficient(A(2), Fr(0)), "control: no gain from G at t=0")
    fake = Fs["G"] - Fr(1, 100)
    check(errs["G"][32] > fake ** 32 / 2, "control: a false coefficient 31/40 - 1/100 contradicts the N=32 error")
    check(rejected(lambda: F([Fr(1, 2), Fr(1, 3), Fr(1, 6)], [Fr(1, 6), Fr(1, 2), Fr(1, 3)]), "no certificate"),
          "control: laws outside the four certificates are refused, not guessed")

    print(f"\n{COUNT}/{COUNT} checks ok")
    print("Scope: finite checks are exact. The all-t identities in section 3 follow by degree;")
    print("the all-d statement in section 2 is proved in challenge.md and tested here for d=2..8.")
    print("RESULT: CHALLENGE CONFIRMED")


if __name__ == "__main__":
    main()
