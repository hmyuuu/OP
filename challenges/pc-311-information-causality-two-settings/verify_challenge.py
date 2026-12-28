#!/usr/bin/env python3
"""Verifier for the PC-311 challenge. Standard library only, single-threaded.

  python3 verify_challenge.py          offline; exit 0 only if every check passes
  python3 verify_challenge.py --live   also confirms the quoted line is still live

Exact parts use fractions.Fraction. The only floating-point parts are labelled [float].
"""
import itertools
import math
import sys
from fractions import Fraction as Fr

RECORD_LINE = ("A 2026 preprint refuted the general sufficiency of information causality via "
               "post-quantum counterexamples with three binary settings per party, even as a separate "
               "2026 preprint claims generalized IC recovers the 2-setting boundary (characterized "
               "mathematically by Barizien and Bancal in 2025).")
LIVE = "https://openrsi.foundation/openrsi-physics/data/commons_founding.json"
B = (0, 1)
FAILED = []


def check(name, ok, detail=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f": {detail}" if detail else ""))
    if not ok:
        FAILED.append(name)


# ---------------------------------------------------------------- behaviours p[a,b,x,y]
def table(rows):
    """Rows xy = 00,01,10,11; columns ab = 00,01,10,11."""
    p = {}
    for (x, y), row in zip(itertools.product(B, B), rows):
        for (a, b), v in zip(itertools.product(B, B), row):
            p[a, b, x, y] = Fr(v)
    return p


# arXiv:2610.06604v2, Eq. (4) = Eq. (S85)
P_STAR = table([("1/16", "3/16", 0, "3/4"), ("1/4", 0, "1/4", "1/2"),
                ("1/16", "3/16", 0, "3/4"), (0, "1/4", "1/2", "1/4")])
PR = table([("1/2", 0, 0, "1/2")] * 3 + [(0, "1/2", "1/2", 0)])


def isotropic(v):
    v = Fr(v)
    return {k: v * PR[k] + (1 - v) / 4 for k in PR}


def pA(p, a, x, y=0):
    return p[a, 0, x, y] + p[a, 1, x, y]


def pB(p, b, y, x=0):
    return p[0, b, x, y] + p[1, b, x, y]


def valid_ns(p):
    return (all(v >= 0 for v in p.values())
            and all(sum(p[a, b, x, y] for a in B for b in B) == 1 for x in B for y in B)
            and all(pA(p, a, x, 0) == pA(p, a, x, 1) for a in B for x in B)
            and all(pB(p, b, y, 0) == pB(p, b, y, 1) for b in B for y in B))


def corr(p, x, y):
    return sum((-1) ** (a + b) * p[a, b, x, y] for a in B for b in B)


def chsh(p):
    return corr(p, 0, 0) + corr(p, 0, 1) + corr(p, 1, 0) - corr(p, 1, 1)


# ---------------------------------------------------------------- exact non-quantum certificate
# E_x = projector of Alice's outcome 0, F_y = Bob's. A word is (Alice word, Bob word); the two
# sides commute, neighbouring equal projectors merge. A word and its adjoint share one real part.
def mul(u, v):
    out = []
    for s in (0, 1):
        w = []
        for g in u[s] + v[s]:
            if not w or w[-1] != g:
                w.append(g)
        out.append(tuple(w))
    return tuple(out)


def adj(u):
    return (u[0][::-1], u[1][::-1])


def expectation_of_square(vec):
    """Real part of <psi| vec^dagger vec |psi> as {word: coefficient}."""
    out = {}
    for u, cu in vec.items():
        for v, cv in vec.items():
            w = mul(adj(u), v)
            w = min(w, adj(w))
            out[w] = out.get(w, 0) + cu * cv
    return {w: c for w, c in out.items() if c}


def E(x): return ((x,), ())
def F(y): return ((), (y,))
def EF(x, y): return ((x,), (y,))


LAM = Fr(10)
# n_i psi = 0 is forced by one zero of P*; (n_i, w_i, sign) are the four terms of Lemma C1.
TERMS = [({E(0): 1, EF(0, 1): -1}, F(0), +1),    # p(0,1|0,1) = 0
         ({F(0): 1, EF(0, 0): -1}, F(1), -1),    # p(1,0|0,0) = 0
         ({F(0): 1, EF(1, 0): -1}, F(1), +1),    # p(1,0|1,0) = 0
         ({EF(1, 1): 1}, F(0), +1)]              # p(0,0|1,1) = 0


def sos_functional(terms=TERMS, lam=LAM):
    """Sum_i || (lam n_i - s_i w_i) psi ||^2, which is >= 0 for every commuting quantum model."""
    tot = {}
    for n, w, s in terms:
        vec = {k: lam * c for k, c in n.items()}
        vec[w] = vec.get(w, 0) - s
        for k, c in expectation_of_square(vec).items():
            tot[k] = tot.get(k, 0) + c
    return {k: c for k, c in tot.items() if c}


def observable(word):
    return len(word[0]) <= 1 and len(word[1]) <= 1


def evaluate(func, p):
    val = Fr(0)
    for (e, f), c in func.items():
        val += c * (p[0, 0, e[0], f[0]] if e and f else pA(p, 0, e[0]) if e else pB(p, 0, f[0]) if f else 1)
    return val


def rational_quantum(rng):
    """Two-qubit pure state with rational amplitudes, rational real projective measurements."""
    amp = [Fr(rng(-6, 6)) for _ in range(4)]
    n2 = sum(z * z for z in amp)
    if n2 == 0:
        return None

    def proj():
        s, t = rng(-6, 6), rng(1, 6)
        c, d = Fr(s, 1), Fr(t, 1)
        n = c * c + d * d
        P0 = [[c * c / n, c * d / n], [c * d / n, d * d / n]]
        return [P0, [[1 - P0[0][0], -P0[0][1]], [-P0[1][0], 1 - P0[1][1]]]]
    A, Bm = [proj(), proj()], [proj(), proj()]
    return {(a, b, x, y): sum(amp[2 * i + j] * A[x][a][i][k] * Bm[y][b][j][l] * amp[2 * k + l]
                              for i in B for j in B for k in B for l in B) / n2
            for a in B for b in B for x in B for y in B}


# ---------------------------------------------------------------- exact contraction bounds
def channel(p, x, y):
    """(W(0|a=0), W(0|a=1)) for Bob's output given Alice's output."""
    return tuple(p[a, 0, x, y] / pA(p, a, x) for a in B)


def certify_contraction(w, c):
    """Prove D(Wq||Wp) <= c D(q||p) for all inputs q, any interior p.

    g(q) = c D(q||p) - D(Wq||Wp) has g(p) = g'(p) = 0, and g''(q) >= 0 on (0,1) iff
    h(q) = c o(1-o) - s^2 q(1-q) >= 0 with o = w1 + s q, s = w0 - w1. h is quadratic: check exactly.
    """
    w0, w1 = w
    s = w0 - w1
    k2 = s * s * (1 - c)
    k1 = c * s * (1 - 2 * w1) - s * s
    k0 = c * w1 * (1 - w1)

    def h(q):
        return k2 * q * q + k1 * q + k0
    pts = [Fr(0), Fr(1)]
    if k2 != 0 and 0 < -k1 / (2 * k2) < 1:
        pts.append(-k1 / (2 * k2))
    return min(h(q) for q in pts) >= 0


# ---------------------------------------------------------------- [float] protocol enumeration
def entropy(ps):
    return -sum(v * math.log2(v) for v in ps if v > 0)


def mutual(j):
    a, b = {}, {}
    for (u, v), q in j.items():
        a[u] = a.get(u, 0) + q
        b[v] = b.get(v, 0) + q
    return entropy(a.values()) + entropy(b.values()) - entropy(j.values())


def worst_excess(p):
    """max over deterministic one-copy, two-bit, one-bit-message protocols of
    I(R0:M'B) + I(R1:M'B|R0) - I(M:M'), noiseless channel, uniform bits, Bob's y may depend on (s, m)."""
    q = {k: float(v) for k, v in p.items()}
    rs = list(itertools.product(B, B))
    best, n = -9.0, 0
    for f in itertools.product(B, repeat=4):
        for g in itertools.product(B, repeat=8):
            pm = [0.0, 0.0]
            for i in range(4):
                for a in B:
                    pm[g[2 * i + a]] += (q[a, 0, f[i], 0] + q[a, 1, f[i], 0]) / 4
            lhs = [-1.0, -1.0]
            for ys in itertools.product(B, repeat=2):
                j0, jj = {}, [{}, {}]
                for i, (r0, r1) in enumerate(rs):
                    for a in B:
                        m = g[2 * i + a]
                        for b in B:
                            v = q[a, b, f[i], ys[m]] / 4
                            j0[r0, (m, b)] = j0.get((r0, (m, b)), 0) + v
                            jj[r0][r1, (m, b)] = jj[r0].get((r1, (m, b)), 0) + 2 * v
                lhs[0] = max(lhs[0], mutual(j0))
                lhs[1] = max(lhs[1], (mutual(jj[0]) + mutual(jj[1])) / 2)
            best = max(best, sum(lhs) - entropy(pm))
            n += 16
    return best, n


def main():
    print("PC-311 record line under test:\n  " + RECORD_LINE + "\n")

    print("A. The two-setting behaviour P* (exact)")
    check("A1 P* is normalised, non-negative, no-signalling", valid_ns(P_STAR))
    check("A2 P* has two settings and two outcomes per party",
          {k[2] for k in P_STAR} == {0, 1} and {k[3] for k in P_STAR} == {0, 1}, "settings per party = 2")
    marg = (pA(P_STAR, 0, 0), pA(P_STAR, 0, 1), pB(P_STAR, 0, 0), pB(P_STAR, 0, 1))
    check("A3 marginals p(a=0|x), p(b=0|y)", marg == (Fr(1, 4), Fr(1, 4), Fr(1, 16), Fr(1, 2)),
          ", ".join(map(str, marg)))
    check("A4 CHSH = 9/4, between local 2 and Tsirelson 2 sqrt 2", chsh(P_STAR) == Fr(9, 4) and Fr(9, 4) ** 2 < 8)

    print("\nB. P* has no quantum realisation (exact sum-of-squares certificate)")
    fun = sos_functional()
    check("B1 all unobservable operator words cancel", all(observable(w) for w in fun), f"{len(fun)} observable terms")
    val = evaluate(fun, P_STAR)
    check("B2 a sum of squares would equal a negative number on P*", val == Fr(-1, 8), f"value = {val}")
    det = [table([[int((a, b) == (f[x], g[y])) for a in B for b in B] for x in B for y in B])
           for f in itertools.product(B, B) for g in itertools.product(B, B)]
    check("B3 control: 16 local deterministic points give >= 0", min(evaluate(fun, d) for d in det) >= 0,
          f"min = {min(evaluate(fun, d) for d in det)}")
    import random
    rnd = random.Random(311)
    qs = [q for q in (rational_quantum(rnd.randint) for _ in range(3000)) if q]
    lo = min(evaluate(fun, q) for q in qs)
    check("B4 control: exact two-qubit quantum points give >= 0", all(map(valid_ns, qs[:200])) and lo >= 0,
          f"{len(qs)} points, min = {float(lo):.4f}, max CHSH = {float(max(map(chsh, qs))):.4f}")
    bad = [TERMS[0], (TERMS[1][0], TERMS[1][1], +1)] + TERMS[2:]
    check("B5 control: certificate with one wrong sign is rejected",
          not all(observable(w) for w in sos_functional(bad)))

    print("\nC. P* satisfies the correlator (TLM) criterion that arXiv:2609.10508 derives (exact)")
    c = [[corr(P_STAR, x, y) for y in B] for x in B]
    ma, mb = [2 * pA(P_STAR, 0, x) - 1 for x in B], [2 * pB(P_STAR, 0, y) - 1 for y in B]
    num = [[c[x][y] - ma[x] * mb[y] for y in B] for x in B]
    sq = [[num[x][y] ** 2 / ((1 - ma[x] ** 2) * (1 - mb[y] ** 2)) for y in B] for x in B]
    pattern = all(num[x][y] > 0 for x, y in ((0, 0), (0, 1), (1, 0))) and num[1][1] < 0
    check("C1 squared renormalised correlators D^2", pattern and sq == [[Fr(1, 5), Fr(1, 3)]] * 2, "1/5, 1/3, 1/5, 1/3")
    # D = (s,t,s,-t): the four TLM sums are 2(asin s + asin t), 0, 0, 2(asin s - asin t).
    # asin s + asin t < pi/2 iff s^2 + t^2 < 1.
    check("C2 renormalised TLM holds strictly", Fr(1, 5) + Fr(1, 3) < 1, "8/15 < 1")
    check("C3 plain correlators also lie inside the quantum correlator body",
          c == [[Fr(5, 8), Fr(1, 2)], [Fr(5, 8), Fr(-1, 2)]] and Fr(5, 8) ** 2 + Fr(1, 2) ** 2 < 1, "41/64 < 1")
    d2 = Fr(4, 5) ** 2
    check("C4 control: isotropic box with CHSH 3.2 is rejected by TLM", not (d2 + d2 < 1), "32/25 >= 1")

    print("\nD. P* meets the hypothesis of Theorems 1-3 of arXiv:2610.06604v2 (exact)")
    bound = {(0, 0): Fr(1, 4), (1, 0): Fr(1, 4), (0, 1): Fr(2, 3), (1, 1): Fr(2, 3)}
    check("D1 p(a|x) > 0", all(pA(P_STAR, a, x) > 0 for a in B for x in B))
    check("D2 contraction coefficients eta_x0 <= 1/4, eta_x1 <= 2/3",
          all(certify_contraction(channel(P_STAR, x, y), bound[x, y]) for x in B for y in B))
    sums = [bound[x, 0] + bound[x, 1] for x in B]
    check("D3 sum over y of eta_xy <= 1 for each x", all(s <= 1 for s in sums), f"certified sums = {sums[0]}, {sums[1]}")
    e0, e1 = math.log(15 / 16) / math.log(3 / 4), math.log(1 / 2) / math.log(1 / 4)
    check("D4 [float] the paper's closed-form values respect the certified bounds",
          e0 <= 0.25 and e1 <= 2 / 3 and abs(e0 + e1 - 0.724) < 5e-4, f"{e0:.6f} + {e1:.6f} = {e0 + e1:.6f}")
    check("D5 control: smaller claimed bounds 1/5 and 1/2 - 1/100 are rejected",
          not certify_contraction(channel(P_STAR, 0, 0), Fr(1, 5))
          and not certify_contraction(channel(P_STAR, 0, 1), Fr(49, 100)))
    check("D6 control: PR box admits no contraction bound below 1",
          not any(certify_contraction(channel(PR, x, y), Fr(999, 1000)) for x in B for y in B))

    print("\nE. Information causality on small protocols [float]")
    ex, n = worst_excess(P_STAR)
    check("E1 P* never exceeds the information bound", ex <= 1e-12, f"{n} deterministic one-copy protocols, max excess = {ex:.2e} bit")
    ex2, _ = worst_excess(PR)
    check("E2 control: PR box violates it by one bit", abs(ex2 - 1) < 1e-9, f"max excess = {ex2:.6f} bit")

    print("\nF. The record line")
    says_three = "counterexamples with three binary settings per party" in RECORD_LINE
    says_two_ok = "recovers the 2-setting boundary" in RECORD_LINE
    counterexample_at_two = val < 0 and all(s <= 1 for s in sums) and valid_ns(P_STAR)
    check("F1 line places the counterexamples at three settings and exempts two", says_three and says_two_ok)
    check("F2 a two-setting counterexample exists, so that boundary is wrong", counterexample_at_two)

    if "--live" in sys.argv:
        import json
        import urllib.request
        print("\nG. Live record")
        with urllib.request.urlopen(LIVE, timeout=90) as r:
            recs = {p["no"]: p for p in json.load(r)["problems"]}
        hit = [s for s in recs[311]["settled"] if s["text"] == RECORD_LINE]
        check("G1 quoted line is live, cites the unversioned abstract",
              len(hit) == 1 and hit[0]["url"].endswith("2610.06604") and hit[0]["locator"] == "Abstract")
        check("G2 sister entry PC-2373 already records the two-setting P*",
              any("explicit post-quantum (2,2,2,2) behavior P*" in s["text"] for s in recs[2373]["settled"]))

    print("\n" + ("ALL CHECKS PASSED" if not FAILED else "FAILED: " + "; ".join(FAILED)))
    return 1 if FAILED else 0


if __name__ == "__main__":
    sys.exit(main())
