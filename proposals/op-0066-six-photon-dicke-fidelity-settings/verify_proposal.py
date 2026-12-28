#!/usr/bin/env python3
"""Exact checks for OP-0066: local settings for the fidelity with the six-qubit Dicke state D(6,3).

Default run: benchmarks and negative controls. It does NOT decide whether 10, 11 or 12 settings suffice.
  python3 -I verify_proposal.py                     benchmarks
  python3 -I verify_proposal.py --candidate FILE    check a proposed set of settings (JSON, format below)

Candidate format, numbers as strings ("3/7" or "0.123...") or integers:
  {"weights": [c1, ...], "axes": [[x,y,z], ...]}            same axis on all six qubits
  {"weights": [c1, ...], "axes": [[[x,y,z] * 6], ...]}      a separate axis on each qubit
Axes need not be normalised. Exact rational solutions are checked exactly. For identical axes, a decimal
approximation (12 or more digits) is also accepted: a Newton-Kantorovich test in rational arithmetic then
proves that an exact real solution exists next to it.
Python 3 standard library only.
"""
import json, sys
from fractions import Fraction as Q
from itertools import product, permutations
from math import comb, factorial

if not __debug__:
    raise SystemExit("run without -O")
N, OPEN = 6, (10, 11, 12)
MONO = [(a, b, 6 - a - b) for a in range(7) for b in range(7 - a)]          # 28 sextic monomials
nchecks = nneg = 0


def check(name, ok):
    global nchecks
    nchecks += 1
    print(("PASS  " if ok else "FAIL  ") + name)
    if not ok:
        print("RESULT: FAILED")
        raise SystemExit(1)


def reject(name, accepted):
    global nneg
    nneg += 1
    print(("PASS  rejected: " if not accepted else "FAIL  accepted: ") + name)
    if accepted:
        print("RESULT: FAILED")
        raise SystemExit(1)


# ---------- correlations straight from the state vector ----------
def dicke(n, m):
    return {s: 1 for s in range(2 ** n) if bin(s).count("1") == m}, comb(n, m)


def corr(word, state):
    """<P1 x ... x Pn>, exact. word: string over IXYZ. state: (integer amplitudes, squared norm)."""
    amp, norm = state
    n, total = len(word), 0
    for s, c in amp.items():
        t, ph = s, 0                                    # phase i^ph
        for q, P in enumerate(word):
            bit = s >> q & 1
            if P in "XY":
                t ^= 1 << q
            if P == "Y":
                ph += 3 if bit else 1                   # Y|0>=i|1>, Y|1>=-i|0>
            if P == "Z" and bit:
                ph += 2
        if t in amp:
            assert ph % 2 == 0 or word.count("Y") % 2
            total += c * amp[t] * {0: 1, 1: 0, 2: -1, 3: 0}[ph % 4]
    return Q(total, norm)


def types(state, r, n=N):
    return {(a, b, r - a - b): corr("X" * a + "Y" * b + "Z" * (r - a - b) + "I" * (n - r), state)
            for a in range(r + 1) for b in range(r + 1 - a)}


def mult(e):
    return factorial(sum(e)) // (factorial(e[0]) * factorial(e[1]) * factorial(e[2]))


# ---------- linear algebra over Q ----------
def rank(M):
    M, r = [list(map(Q, row)) for row in M], 0
    for c in range(len(M[0])):
        p = next((i for i in range(r, len(M)) if M[i][c]), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        for i in range(r + 1, len(M)):
            if M[i][c]:
                f = M[i][c] / M[r][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        r += 1
    return r


def in_span(cols, t):
    A = [list(r) for r in zip(*cols)]
    return rank(A) == rank([r + [v] for r, v in zip(A, t)])


def solve(A, b):
    M, n = [list(map(Q, r)) + [Q(v)] for r, v in zip(A, b)], len(A)
    for c in range(n):
        p = next(i for i in range(c, n) if M[i][c])
        M[c], M[p] = M[p], M[c]
        M[c] = [x / M[c][c] for x in M[c]]
        for i in range(n):
            if i != c and M[i][c]:
                M[i] = [x - M[i][c] * y for x, y in zip(M[i], M[c])]
    return [r[-1] for r in M]


# ---------- the condition on settings ----------
def powers(x):
    p = [Q(1)]
    for _ in range(6):
        p.append(p[-1] * x)
    return p


def residual(W, U, T):
    """sum_i W_i a_i^{x6} - T on the 28 monomial types (identical axes)."""
    P = [[powers(c) for c in u] for u in U]
    return [sum(w * p[0][a] * p[1][b] * p[2][c] for w, p in zip(W, P)) - T[a, b, c] for a, b, c in MONO]


def exact_general(W, axes, T):
    """sum_i W_i a_i1 x ... x a_i6 = T on all 729 components."""
    for idx in product(range(3), repeat=6):
        s = Q(0)
        for w, A in zip(W, axes):
            for q, j in enumerate(idx):
                w = w * A[q][j]
                if not w:
                    break
            s += w
        if s != T[idx.count(0), idx.count(1), idx.count(2)]:
            return False
    return True


def kantorovich(W, U, T, digits=45):
    """Prove that an exact real solution lies near (W, U). Returns a radius, or None.
    28 of the 4k numbers are unknowns and the others stay fixed. A is an approximate inverse Jacobian.
    If |A f(x0)| + (|I - A J(x0)| + r max_i sum_q |A_iq| H_q) r <= r, with a factor below 1, then the map
    x -> x - A f(x) is a contraction of the ball of radius r (maximum norm). H_q bounds second derivatives."""
    k = len(W)
    x = [Q(v) for u, w in zip(U, W) for v in (*u, w)]
    if 4 * k < 28 or max(map(abs, x)) > 10 ** 6:
        return None

    def f(x):
        return residual(x[3::4], [x[4 * i:4 * i + 3] for i in range(k)], T)

    def d(p, n, o):                                     # o-th derivative of t^n
        return 0 if n < o else p[n - o] * (factorial(n) // factorial(n - o))

    def jac(x):
        J = []
        P = [[powers(v) for v in x[4 * i:4 * i + 3]] for i in range(k)]
        for e in MONO:
            row = []
            for i in range(k):
                w = x[4 * i + 3]
                for v in range(3):
                    t = w
                    for j in range(3):
                        t *= d(P[i][j], e[j], int(j == v))
                    row.append(t)
                row.append(P[i][0][e[0]] * P[i][1][e[1]] * P[i][2][e[2]])
            J.append(row)
        return J

    # choose 28 unknown columns by floating-point elimination with full pivoting, then invert
    F = [[float(v) for v in r] for r in jac(x)]
    G, cols, used = [r[:] for r in F], [], set()
    for _ in range(28):
        v, i, c = max((abs(G[i][c]), i, c) for i in range(28) if i not in used for c in range(4 * k))
        if v < 1e-9:
            return None
        used.add(i); cols.append(c)
        for l in range(28):
            if l not in used:
                m = G[l][c] / G[i][c]
                G[l] = [a - m * b for a, b in zip(G[l], G[i])]
    M = [[F[i][c] for c in cols] + [float(i == j) for j in range(28)] for i in range(28)]
    for c in range(28):
        p = max(range(c, 28), key=lambda i: abs(M[i][c]))
        M[c], M[p] = M[p], M[c]
        q = M[c][c]; M[c] = [v / q for v in M[c]]
        for i in range(28):
            if i != c and M[i][c]:
                q = M[i][c]; M[i] = [a - q * b for a, b in zip(M[i], M[c])]
    A = [[Q(v) for v in r[28:]] for r in M]
    ten = 10 ** digits
    for _ in range(12):                                 # chord iteration, rounded
        fx = f(x)
        for a, c in zip(A, cols):
            x[c] = Q(round((x[c] - sum(p * q for p, q in zip(a, fx))) * ten), ten)
        if max(map(abs, x)) > 10 ** 6:
            return None
    fx, J = f(x), jac(x)
    Y = max(abs(sum(p * q for p, q in zip(a, fx))) for a in A)
    Z0 = max(sum(abs(int(i == j) - sum(A[i][q] * J[q][c] for q in range(28))) for j, c in enumerate(cols))
             for i in range(28))
    r = Q(1, 10 ** 12)
    P = [[powers(abs(v) + r) for v in x[4 * i:4 * i + 4]] for i in range(k)]
    H = []
    for e in MONO:                                      # sum of |second derivatives| over the ball
        h = Q(0)
        for i in range(k):
            for u in range(4):
                for v in range(4):
                    if u == v == 3:
                        continue
                    t = Q(1) if 3 in (u, v) else P[i][3][1]
                    for j in range(3):
                        t *= d(P[i][j], e[j], (j == u) + (j == v))
                    h += t
        H.append(h)
    Z = Z0 + r * max(sum(abs(a) * h for a, h in zip(row, H)) for row in A)
    return (r, len(cols)) if Z < 1 and Y + Z * r <= r else None


# ---------- the 13-setting solution: axes (+-X, Y, 1) in mirror pairs, (0, Y, 1), and the x axis ----------
PAIRS = [("0.718513532615", "0.6"), ("0.471174701599", "0.3"),
         ("0.993870469453", "0.886631349891"), ("0.616174978867", "0.016845798836")]
SINGLES = ["0", "-0.9", "-0.4", "-1.438488271683"]


def mirror13():
    """Decimal start values. Weights follow from the linear equations and are then refined."""
    U = []
    for X, Y in PAIRS:
        U += [(Q(X), Q(Y), Q(1)), (-Q(X), Q(Y), Q(1))]
    U += [(Q(0), Q(Y), Q(1)) for Y in SINGLES] + [(Q(1), Q(0), Q(0))]
    w = ["-4.596861106392", "13.347107110837", "0.628355024117", "-2.398453768155",
         "-26.636825945982", "-2.814562867246", "14.238678741240", "0.252415551174", "1.024285809765"]
    return [Q(w[i // 2]) if i < 8 else Q(w[i - 4]) for i in range(13)], U


def expand(state_types, idx):
    return state_types[idx.count(0), idx.count(1), idx.count(2)]


def orbit_column(axes2):
    """Sum of the sixth powers over a sign orbit. axes2: list of ((x2,y2,z2)) squared coordinates, one per
    member. Odd monomials cancel, so only even ones are kept."""
    return [sum(s[0] ** (a // 2) * s[1] ** (b // 2) * s[2] ** (c // 2) for s in axes2)
            for a, b, c in MONO if a % 2 == b % 2 == c % 2 == 0]


# published 21 axes (Toth et al. 2009). Orbit: (squared coordinates of one member, number of members)
PUB = {"x": ((1, 0, 0), 1), "y": ((0, 1, 0), 1), "z": ((0, 0, 1), 1), "x+-y": ((1, 1, 0), 2),
       "x+-z": ((1, 0, 1), 2), "y+-z": ((0, 1, 1), 2), "r3x+-z": ((3, 0, 1), 2), "r3z+-x": ((1, 0, 3), 2),
       "r3y+-z": ((0, 3, 1), 2), "r3z+-y": ((0, 1, 3), 2), "x+-y+-z": ((1, 1, 1), 4)}


def operator_error(W, U, state):
    """Floating-point cross-check of |D><D| = (1/2) sum_i W_i (P_i+^{x6} + P_i-^{x6}), unit axes."""
    amp, norm = state
    err = 0.0
    vecs = []
    for w, u in zip(W, U):
        n2 = float(sum(c * c for c in u)); n = n2 ** .5
        x, y, z = (float(c) / n for c in u)
        if z < 0:
            x, y, z = -x, -y, -z
        s = (2 + 2 * z) ** .5
        up = ((1 + z) / s, complex(x, y) / s)
        dn = (complex(-x, y) / s, (1 + z) / s)
        for a in (up, dn):
            vecs.append((float(w) * n2 ** 3 / 2, [a[0] ** (6 - k) * a[1] ** k for k in range(7)]))
    for j in range(7):                                  # entries depend only on the numbers of ones
        for k in range(7):
            e = sum(w * v[j] * v[k].conjugate() if isinstance(v[k], complex) else w * v[j] * v[k] for w, v in vecs)
            err = max(err, abs(e - (1 / norm if j == k == 3 else 0)))
    return err


def benchmarks():
    D = dicke(6, 3)
    T = types(D, 6)
    print("Scope: benchmarks for six qubits. The cases k = 10, 11, 12 are NOT decided here.\n")
    print("-- the target")
    p = {0: -1, 2: 9, 4: -9, 6: 1}
    want = {e: (Q(p[e[0] + e[1]] * comb((e[0] + e[1]) // 2, e[0] // 2), mult(e))
                if not (e[0] % 2 or e[1] % 2 or e[2] % 2) else Q(0)) for e in MONO}
    check("six-body correlations of D(6,3) are those of r^6 - 9 r^4 z^2 + 9 r^2 z^4 - z^6", T == want)
    check("they do not depend on which qubit carries which Pauli matrix",
          all(corr("".join(w), D) == corr(s, D) for s in ("XXYYZZ", "XXXXZZ", "YYZZZZ") for w in set(permutations(s))))
    L = {r: types(D, r) for r in range(7)}
    check("odd-order correlations vanish", all(v == 0 for r in (1, 3, 5) for v in L[r].values()))
    check("contraction of two qubits gives the correlations two orders lower (6->4->2->0)",
          all(L[r - 2][a, b, c] == L[r][a + 2, b, c] + L[r][a, b + 2, c] + L[r][a, b, c + 2]
              for r in (6, 4, 2) for a, b, c in L[r - 2]))

    print("\n-- lower bound: k >= 10 for any axes")
    idx = list(product(range(3), repeat=3))
    flat = [[expand(T, i + j) for j in idx] for i in idx]
    check("the 27 x 27 matrix (qubits 1-3 | qubits 4-6) has rank 10", rank(flat) == 10)
    T2 = types(dicke(2, 1), 2, 2)
    check("smaller case D(2,1): rank 3, so x, y, z are optimal",
          rank([[expand(T2, (i, j)) for j in range(3)] for i in range(3)]) == 3)

    print("\n-- upper bounds")
    even = [T[e] for e in MONO if e[0] % 2 == e[1] % 2 == e[2] % 2 == 0]
    col = {o: [n * v for v in orbit_column([s])] for o, (s, n) in PUB.items()}
    check("the published list has 21 axes", sum(n for _, n in PUB.values()) == 21)
    check("published 21 axes give the fidelity", in_span(list(col.values()), even))
    few = [o for o in PUB if o not in ("x+-z", "y+-z")]
    check("17 of them are enough: x+-z and y+-z can be dropped",
          sum(PUB[o][1] for o in few) == 17 and in_span([col[o] for o in few], even))
    W, U = mirror13()
    cert = kantorovich(W, U, T)
    check("13 axes: an exact real solution exists within 1e-12 of the refined start values", cert is not None)
    err = operator_error(W, U, D)
    check("13 axes: |D><D| = (1/2) sum W_i (P_i+ + P_i-) to 1e-10 (floating-point cross-check)", err < 1e-10)
    unit = [w * sum(c * c for c in u) ** 3 for w, u in zip(W, U)]
    check("13 axes: the unit-axis weights add up to 1 (to 1e-9)", abs(sum(unit) - 1) < Q(1, 10 ** 9))
    print("      unit-axis weights:", " ".join("%.3f" % float(w) for w in unit),
          "| sum of absolute values %.1f" % float(sum(map(abs, unit))))

    print("\n-- the exact candidate test on a known solution (28 rational axes)")
    ax = [(Q(i), Q(j), Q(7)) for i in range(7) for j in range(7 - i)]
    ax = [(x - 2, y - 1, z) for x, y, z in ax]
    M = [[Q(x) ** a * Q(y) ** b * Q(z) ** c for x, y, z in ax] for a, b, c in MONO]
    w = solve(M, [T[e] for e in MONO])
    check("identical axes: residual is exactly 0", not any(residual(w, ax, T)))
    gen = [[u] * 6 for u in ax]
    check("general test accepts the same solution on all 729 components", exact_general(w, gen, T))

    print("\n-- negative controls")
    reject("only x, y, z", in_span([col[o] for o in "xyz"], even))
    reject("the 9 axes x, y, z, x+-y, x+-z, y+-z used for four qubits", in_span([col[o] for o in list(PUB)[:6]], even))
    for o in ("z", "x+-y", "x+-y+-z", "r3x+-z", "r3z+-y"):
        reject("the 17 axes without " + o, in_span([col[q] for q in few if q != o], even))
    for drop in (0, 8, 12):
        reject("12 settings: the 13-axis start values without number %d" % (drop + 1),
               kantorovich(W[:drop] + W[drop + 1:], U[:drop] + U[drop + 1:], T) is not None)
    bad = dict(T); bad[6, 0, 0] += Q(1, 100)
    ghz = types(({0: 1, 63: 1}, 2), 6)
    reject("the 13 axes and weights, for the GHZ state", max(map(abs, residual(W, U, ghz))) < Q(1, 10 ** 6))
    reject("the 13 axes and weights, for a target changed by 0.01", max(map(abs, residual(W, U, bad))) < Q(1, 10 ** 6))
    w2 = w[:]; w2[5] += Q(1, 10 ** 9)
    reject("28 axes, one weight changed by 1e-9", not any(residual(w2, ax, T)))
    g2 = [A[:] for A in gen]; g2[3][4] = (ax[3][0] + 1, ax[3][1], ax[3][2])
    reject("28 axes, one axis changed on one qubit", exact_general(w, g2, T))
    print("\n%d checks passed, %d negative controls rejected" % (nchecks, nneg))
    print("RESULT: ALL CHECKS PASSED")


def candidate(path):
    with open(path) as h:
        c = json.load(h)

    def num(v):
        if isinstance(v, float):
            raise ValueError("write numbers as strings or integers")
        return Q(v)
    W = [num(v) for v in c["weights"]]
    same = not isinstance(c["axes"][0][0], list)
    A = [[num(v) for v in u] if same else [[num(v) for v in q] for q in u] for u in c["axes"]]
    ok = len(W) == len(A) and all(len(u) == 3 if same else (len(u) == 6 and all(len(q) == 3 for q in u)) for u in A)
    if not ok:
        raise ValueError("bad shape")
    T, k = types(dicke(6, 3), 6), len(W)
    how = None
    if same:
        if not any(residual(W, A, T)):
            how = "exact"
        elif kantorovich(W, A, T):
            how = "certified: an exact real solution exists near the given numbers"
    elif exact_general(W, A, T):
        how = "exact"
    print("%d settings: %s" % (k, how or "NOT a solution"))
    if how is None:
        print("RESULT: REJECTED")
        return 1
    if k < 10:
        raise SystemExit("contradiction with the lower bound 10: verifier error")
    print("RESULT: VALID, %s" % ("ANSWERS THE QUESTION WITH YES" if k in OPEN else "but 13 or more settings are already known"))
    return 0


if __name__ == "__main__":
    if len(sys.argv) == 1:
        benchmarks()
    elif len(sys.argv) == 3 and sys.argv[1] == "--candidate":
        sys.exit(candidate(sys.argv[2]))
    else:
        sys.exit(__doc__)
