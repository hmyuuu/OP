#!/usr/bin/env python3
"""Exact checks for optimal finite measurements of three identical qutrits.

Python standard library only, single-threaded, no floating point.
Scalars lie in Q(w), w = exp(2 pi i/3), and are stored as pairs (a, b) = a + b w.

  python3 -I verify_proposal.py                      benchmark, lemmas, controls
  python3 -I verify_proposal.py --candidate FILE     test a candidate measurement

Candidate JSON: {"outcomes": [{"weight": "2/45", "vector": [["0","0"],["1","0"],["-1","0"]]}, ...]}
Each vector entry is [a, b] = a + b w with rational a, b. Vectors need not be
normalised. The weights must be positive and sum to one. The effect is
E_r = 10 * weight_r * (normalised projector r)^(tensor 3).

Scope: the script proves that the 21-outcome benchmark is exact and optimal, and
checks the finite identities used in the proof that 19 outcomes are impossible.
It does not decide whether 20 outcomes are possible.
"""
import argparse
import json
import sys
from fractions import Fraction as F
from itertools import product
from math import comb, factorial

if sys.flags.optimize:
    sys.exit("Run without -O.")

ZERO, ONE = (F(0), F(0)), (F(1), F(0))
W, W2 = (F(0), F(1)), (F(-1), F(-1))


def add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def mul(x, y):  # w^2 = -1 - w
    bd = x[1] * y[1]
    return (x[0] * y[0] - bd, x[0] * y[1] + x[1] * y[0] - bd)


def conj(x):  # conj(w) = -1 - w
    return (x[0] - x[1], -x[1])


def scale(c, x):
    return (c * x[0], c * x[1])


def abs2(x):
    return x[0] * x[0] - x[0] * x[1] + x[1] * x[1]


def inner(u, v):
    out = ZERO
    for a, b in zip(u, v):
        out = add(out, mul(conj(a), b))
    return out


def norm2(v):
    return sum(abs2(a) for a in v)


def overlap(u, v):
    """Squared overlap of the two normalised rays."""
    return abs2(inner(u, v)) / (norm2(u) * norm2(v))


def monomials(d, t):
    return [a for a in product(range(t + 1), repeat=d) if sum(a) == t]


def haar(alpha, beta):
    """Average of v^alpha conj(v)^beta over unit vectors."""
    if alpha != beta:
        return F(0)
    d, t = len(alpha), sum(alpha)
    top = factorial(d - 1)
    for a in alpha:
        top *= factorial(a)
    return F(top, factorial(d + t - 1))


def is_exact(vectors, weights, t):
    """All moments of bidegree (t, t): equivalent to sum_r E_r = identity on Sym^t."""
    d = len(vectors[0])
    mons = monomials(d, t)
    rows = []
    for v, c in zip(vectors, weights):
        vals = []
        for alpha in mons:
            x = ONE
            for a, e in zip(v, alpha):
                for _ in range(e):
                    x = mul(x, a)
            vals.append(x)
        rows.append((c / norm2(v) ** t, vals))
    for i, alpha in enumerate(mons):
        for j, beta in enumerate(mons):
            s = ZERO
            for c, vals in rows:
                s = add(s, scale(c, mul(vals[i], conj(vals[j]))))
            if s != (haar(alpha, beta), F(0)):
                return False
    return True


def welch_exact(overlaps, weights, d, t):
    """Independent test: equality in the weighted Welch bound of order t."""
    s = sum(a * b * overlaps[i][j] ** t
            for i, a in enumerate(weights) for j, b in enumerate(weights))
    return s == F(1, comb(d + t - 1, t))


def solve(matrix, rhs):
    """Unique rational solution, or None when the square matrix is singular."""
    n = len(matrix)
    m = [list(row) + [b] for row, b in zip(matrix, rhs)]
    for c in range(n):
        p = next((r for r in range(c, n) if m[r][c] != 0), None)
        if p is None:
            return None
        m[c], m[p] = m[p], m[c]
        q = m[c][c]
        m[c] = [x / q for x in m[c]]
        for r in range(n):
            if r != c and m[r][c] != 0:
                f = m[r][c]
                m[r] = [x - f * y for x, y in zip(m[r], m[c])]
    return [row[n] for row in m]


def distinct_rays(vectors):
    return all(overlap(vectors[i], vectors[j]) != 1
               for i in range(len(vectors)) for j in range(i))


def sic():
    out = []
    minus = [scale(F(-1), x) for x in (ONE, W, W2)]
    for m in minus:
        out += [(ZERO, ONE, m), (m, ZERO, ONE), (ONE, m, ZERO)]
    return out


def mub():
    out = [(ONE, ZERO, ZERO), (ZERO, ONE, ZERO), (ZERO, ZERO, ONE)]
    roots = (ONE, W, W2)
    for a in range(3):
        for b in range(3):
            out.append(tuple(roots[(a * k * k + b * k) % 3] for k in range(3)))
    return out


def check(name, ok):
    if not ok:
        print("FAIL", name)
        sys.exit(1)
    print("PASS", name)


def k_factor(t):
    return 30 * (t - F(2, 5))


def moment_abs2_tv2():
    """Average of |v_1|^2 |v^T v|^2 over unit vectors in C^3."""
    total = F(0)
    for j in range(3):
        for k in range(3):
            alpha, beta = [1, 0, 0], [1, 0, 0]
            alpha[j] += 2
            beta[k] += 2
            total += haar(tuple(alpha), tuple(beta))
    return total


def default_run():
    S, M = sic(), mub()
    V = S + M
    w = [F(2, 45)] * 9 + [F(1, 20)] * 12
    n = len(V)
    T = [[overlap(a, b) for b in V] for a in V]

    print("[1] Published 21-outcome benchmark")
    check("21 distinct rays, positive weights, total weight 1",
          n == 21 and distinct_rays(V) and min(w) > 0 and sum(w) == 1)
    check("9 rays are a SIC (squared overlap 1/4)",
          all(T[i][j] == F(1, 4) for i in range(9) for j in range(9) if i != j))
    check("12 rays are four mutually unbiased bases",
          all(T[i][j] == (0 if (i - 9) // 3 == (j - 9) // 3 else F(1, 3))
              for i in range(9, 21) for j in range(9, 21) if i != j))
    check("SIC-MUB squared overlaps are 0 (36 pairs) and 1/2 (72 pairs)",
          sorted(T[i][j] for i in range(9) for j in range(9, 21)) == [0] * 36 + [F(1, 2)] * 72)
    check("sum of effects is the identity on Sym^3(C^3), all 100 entries", is_exact(V, w, 3))
    check("Welch equality of order 3 (independent test)", welch_exact(T, w, 3, 3))
    fidelity = sum(10 * c for c in w) * haar((4, 0, 0), (4, 0, 0))
    check("mean fidelity equals (N+1)/(N+3) = 2/3", fidelity == F(2, 3))
    G = [[x ** 3 for x in row] for row in T]
    check("the 21 tensor-cube projectors are independent, so no outcome can be dropped",
          solve(G, [F(1, 10)] * n) == w)

    print("[2] Lower-bound identities")
    check("dimension of bidegree-(2,1) polynomials is 18",
          len(monomials(3, 2)) * len(monomials(3, 1)) == 18)
    check("kernel 30 z(|z|^2 - 2/5) equals 18 on the diagonal", k_factor(F(1)) == 18)
    m1, m2, m3 = (haar((k, 0, 0), (k, 0, 0)) for k in (1, 2, 3))
    check("moments of |z|^2 are 1/3, 1/6, 1/10", (m1, m2, m3) == (F(1, 3), F(1, 6), F(1, 10)))
    check("kernel reproduces z and z|z|^2",
          30 * (m2 - F(2, 5) * m1) == 1 and 30 * (m3 - F(2, 5) * m2) == 1)
    ok = True
    for r in range(n):
        for s in range(n):
            acc = ZERO
            for q in range(n):
                c = w[q] * k_factor(T[r][q]) * k_factor(T[q][s]) / norm2(V[q])
                acc = add(acc, scale(c, mul(inner(V[r], V[q]), inner(V[q], V[s]))))
            ok = ok and acc == scale(k_factor(T[r][s]), inner(V[r], V[s]))
    check("weighted kernel matrix of the benchmark is a projection", ok)
    check("that projection has trace, hence rank, 18", sum(18 * c for c in w) == 18)
    near = (F(1, 3) - F(1, 18)) / F(2, 5)
    orth = 1 - F(1, 18) - near
    check("a zero-defect ray has orthogonal weight 1/4 = 4.5/18", orth == F(1, 4) and 18 * orth == F(9, 2))
    check("so 18 outcomes would need 4.5 orthogonal rays (impossible)", (18 * orth).denominator != 1)
    second = sum(haar(tuple(2 * (i == j) for i in range(3)), tuple(2 * (i == k) for i in range(3)))
                 for j in range(3) for k in range(3))
    check("average of |v^T v|^2 is 1/2, below the value 1 for real rays", second == F(1, 2))
    check("average of |v_1|^2 |v^T v|^2 is 1/6, below 1/3", moment_abs2_tv2() == F(1, 6))

    print("[3] Smaller cases")
    check("two qutrits: 9 SIC outcomes are exact and meet the bound 9",
          is_exact(S, [F(1, 9)] * 9, 2))
    octa = [[F(1) if i == j else F(0) if i // 2 == j // 2 else F(1, 2) for j in range(6)]
            for i in range(6)]
    check("three qubits: 6 octahedral outcomes are exact and meet the bound 6",
          welch_exact(octa, [F(1, 6)] * 6, 2, 3))

    print("[4] Negative controls (each defective input must be rejected)")
    check("reject equal weights 1/21", not is_exact(V, [F(1, 21)] * 21, 3)
          and not welch_exact(T, [F(1, 21)] * 21, 3, 3))
    check("reject SIC alone at order 3", not is_exact(S, [F(1, 9)] * 9, 3))
    check("reject MUB alone at order 3, though it is exact at order 2",
          is_exact(M, [F(1, 12)] * 12, 2) and not is_exact(M, [F(1, 12)] * 12, 3))
    for k, label in ((0, "SIC"), (20, "MUB")):
        rest = w[:k] + w[k + 1:]
        check("reject 20 outcomes left after deleting a %s ray" % label,
              not is_exact(V[:k] + V[k + 1:], [x / sum(rest) for x in rest], 3))
    bad = [(ZERO, ONE, W)] + V[1:]
    check("reject one changed phase", not is_exact(bad, w, 3))
    check("reject wrong threshold 1/2 in the kernel identity", 30 * (m2 - F(1, 2) * m1) != 1)
    check("reject a repeated ray", not distinct_rays(V + [tuple(mul(W, x) for x in V[0])]))
    good = {"outcomes": [{"weight": str(c), "vector": [[str(x) for x in a] for a in v]}
                         for v, c in zip(V, w)]}
    check("candidate reader accepts the benchmark", judge(good) == (21, True))
    good["outcomes"][0]["weight"] = "-2/45"
    check("candidate reader rejects a negative weight", judge(good)[1] is False)

    print("RESULT: benchmark certified with 21 outcomes; the 20-outcome case is not decided here.")


def judge(data):
    vectors, weights = [], []
    for item in data["outcomes"]:
        v = tuple((F(a), F(b)) for a, b in item["vector"])
        if len(v) != 3 or norm2(v) == 0:
            return len(data["outcomes"]), False
        vectors.append(v)
        weights.append(F(item["weight"]))
    ok = (bool(weights) and min(weights) > 0 and sum(weights) == 1
          and distinct_rays(vectors) and is_exact(vectors, weights, 3))
    return len(vectors), ok


def main():
    p = argparse.ArgumentParser(description="Exact three-qutrit measurement checks")
    p.add_argument("--candidate", metavar="FILE")
    args = p.parse_args()
    if args.candidate is None:
        default_run()
        return 0
    try:
        with open(args.candidate, encoding="utf-8") as fh:
            n, ok = judge(json.load(fh))
    except (OSError, ValueError, KeyError, TypeError, ZeroDivisionError) as err:
        print("INVALID candidate:", type(err).__name__)
        return 2
    print("outcomes:", n, "| exact optimal measurement:", ok)
    print("resolves the question (20 or fewer outcomes):", ok and n <= 20)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
