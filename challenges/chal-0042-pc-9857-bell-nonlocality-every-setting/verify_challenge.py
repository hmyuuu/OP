#!/usr/bin/env python3
"""Exact verifier for a challenge to PC-9857 (Physics Commons).

The card calls Alice's realization "Bell-violating" when a violated linear Bell
inequality exists such that none of her settings can be eliminated from the
functional by normalization and no-signalling. It says this is equivalent to
"the violation is not an input-lifting from a proper subset of settings".

This program shows, with rational arithmetic only, that the clause accepts
  T: (Z, X, {0, I})   third setting trivial (a constant outcome)
  D: (Z, X, Z)        third setting an exact copy of the first
although the third setting adds nothing to the nonlocality of any data.

Run: python3 -IS -B verify_challenge.py      (standard library, one thread)
"""
from fractions import Fraction as Fr
from itertools import product
import sys

COUNT = [0, 0]


def check(name, ok, detail=""):
    COUNT[1] += 1
    COUNT[0] += bool(ok)
    print(("ok   " if ok else "FAIL ") + name + (("  [" + detail + "]") if detail else ""))


# ---------- matrices over Q (all operators used here are real) ----------
def mul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))]
            for i in range(len(A))]


def add(*Ms):
    return [[sum(M[i][j] for M in Ms) for j in range(len(Ms[0][0]))] for i in range(len(Ms[0]))]


def kron(A, B):
    return [[a * b for a in ra for b in rb] for ra in A for rb in B]


def tr(A):
    return sum(A[i][i] for i in range(len(A)))


I2 = [[Fr(1), Fr(0)], [Fr(0), Fr(1)]]
O2 = [[Fr(0)] * 2, [Fr(0)] * 2]


def spin(z, x):
    """Projective measurement of zZ + xX; outcome 0 is the +1 eigenprojector."""
    z, x = Fr(z), Fr(x)
    assert z * z + x * x == 1
    return [[[(1 + z) / 2, x / 2], [x / 2, (1 - z) / 2]],
            [[(1 - z) / 2, -x / 2], [-x / 2, (1 + z) / 2]]]


def is_povm(M):
    psd = all(E[0][1] == E[1][0] and E[0][0] >= 0 and E[1][1] >= 0
              and E[0][0] * E[1][1] - E[0][1] ** 2 >= 0 for E in M)
    return psd and add(*M) == I2


Z, X = spin(1, 0), spin(0, 1)
TRIV = [O2, I2]                 # the paper's trivial POVM {0, 1}
ONE = [I2]                      # the same measurement without the empty label
BOB = [spin(Fr(3, 5), Fr(4, 5)), spin(Fr(-3, 5), Fr(4, 5)), TRIV]
PHI = [[Fr(1, 2) if i in (0, 3) and j in (0, 3) else Fr(0) for j in range(4)] for i in range(4)]
MIXED = [[Fr(int(i == j), 4) for j in range(4)] for i in range(4)]


def noisy(v):
    return [[v * PHI[i][j] + (1 - v) * MIXED[i][j] for j in range(4)] for i in range(4)]


# ---------- behaviours and functionals ----------
# behaviour: dict (a, b, x, y) -> probability.  functional: dict of coefficients + constant.
def behaviour(rho, A, B):
    return {(a, b, x, y): tr(mul(rho, kron(A[x][a], B[y][b])))
            for x in range(len(A)) for y in range(len(B))
            for a in range(len(A[x])) for b in range(len(B[y]))}


def det_points(la, lb):
    """All local deterministic behaviours for label counts la (Alice), lb (Bob)."""
    for sa in product(*map(range, la)):
        for sb in product(*map(range, lb)):
            yield sa, sb, {(a, b, x, y): Fr(int(sa[x] == a and sb[y] == b))
                           for x in range(len(la)) for y in range(len(lb))
                           for a in range(la[x]) for b in range(lb[y])}


def ev(F, P):
    return F.get(None, Fr(0)) + sum(c * P[k] for k, c in F.items() if k is not None)


def local_max(F, la, lb):
    return max(ev(F, P) for _, _, P in det_points(la, lb))


def no_signalling(P, la, lb):
    X_, Y_ = range(len(la)), range(len(lb))
    n = all(sum(P[a, b, x, y] for a in range(la[x]) for b in range(lb[y])) == 1 for x in X_ for y in Y_)
    sa = all(len({sum(P[a, b, x, y] for b in range(lb[y])) for y in Y_}) == 1 for x in X_ for a in range(la[x]))
    sb = all(len({sum(P[a, b, x, y] for a in range(la[x])) for x in X_}) == 1 for y in Y_ for b in range(lb[y]))
    return n and sa and sb


def eliminable(F, x, la, lb):
    """Can setting x be removed from F by normalization and no-signalling?

    Local deterministic points span the no-signalling affine space. F is
    independent of x there iff F does not change when only x's answer changes.
    In that case the substitution p(a,b|x,y) -> [a=0] p_B(b|y) gives an explicit
    functional without x. It is built and compared here as a second test.
    """
    if len(la) < 2:
        raise ValueError("need another Alice setting")
    seen = {}
    flat = True
    for sa, sb, P in det_points(la, lb):
        key = (sa[:x] + sa[x + 1:], sb)
        flat &= seen.setdefault(key, ev(F, P)) == ev(F, P)
    other = 0 if x else 1
    G = {}
    for k, c in F.items():
        if k is None or k[2] != x:
            G[k] = G.get(k, Fr(0)) + c
        elif k[0] == 0:
            for a in range(la[other]):
                kk = (a, k[1], other, k[3])
                G[kk] = G.get(kk, Fr(0)) + c
    same = all(ev(F, P) == ev(G, P) for _, _, P in det_points(la, lb))
    assert flat == same
    return flat


def card_test(F, P, la, lb):
    """The card's formal clause. Returns (accepted, excess over the local bound)."""
    gap = ev(F, P) - local_max(F, la, lb)
    return gap > 0 and not any(eliminable(F, x, la, lb) for x in range(len(la))), gap


def pA(a, x, lb, c=1):
    return {(a, b, x, 0): Fr(c) for b in range(lb[0])}


def pB(b, y, la, c=1):
    return {(a, b, 0, y): Fr(c) for a in range(la[0])}


def plus(*Fs):
    out = {}
    for F in Fs:
        for k, c in F.items():
            out[k] = out.get(k, Fr(0)) + c
    return out


def corr(x, y, c):
    return {(a, b, x, y): Fr(c) * (-1) ** (a + b) for a in range(2) for b in range(2)}


def rank(rows):
    rows, r = [list(map(Fr, q)) for q in rows], 0
    for c in range(len(rows[0])):
        p = next((i for i in range(r, len(rows)) if rows[i][c]), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        rows[r] = [v / rows[r][c] for v in rows[r]]
        for i in range(r + 1, len(rows)):
            if rows[i][c]:
                f = rows[i][c]
                rows[i] = [u - f * v for u, v in zip(rows[i], rows[r])]
        r += 1
        if r == len(rows):
            break
    return r


def facet(F, la, lb):
    """(is a facet, dimension of the local polytope, dimension of the saturated face)"""
    pts = [(ev(F, P), [Fr(1)] + [P[k] for k in sorted(P)]) for _, _, P in det_points(la, lb)]
    m = max(v for v, _ in pts)
    full, face = rank([p for _, p in pts]) - 1, rank([p for v, p in pts if v == m]) - 1
    return face == full - 1, full, face


def compatible_pair(M, N, G):
    """G[a][b] is a parent POVM with marginals M and N."""
    return (is_povm([E for row in G for E in row])
            and all(add(*G[a]) == M[a] for a in range(len(M)))
            and all(add(*[G[a][b] for a in range(len(M))]) == N[b] for b in range(len(N))))


# CHSH with the signs that fit Z, X and BOB: E(0,0)+E(1,0)+E(1,1)-E(0,1) <= 2
CHSH = plus(corr(0, 0, 1), corr(1, 0, 1), corr(1, 1, 1), corr(0, 1, -1))
L3, B2, B3 = (2, 2, 2), (2, 2), (2, 2, 2)
T, D = [Z, X, TRIV], [Z, X, Z]


def I_vv22(v):
    """Eq. (13) of arXiv:2008.10100v3: the inequality I_vv22 <= 0, settings 0..v-1."""
    la = lb = (2,) * v
    F = pB(0, 0, la, -1)
    for x in range(1, v):
        F = plus(F, pA(0, x, lb, -1), {(0, 0, x, x): Fr(1)})
    for x in range(v):
        F = plus(F, {(0, 0, x, 0): Fr(1)})
        for y in range(x + 1, v):
            F = plus(F, {(0, 0, x, y): Fr(-1)})
    return F


def perturb(F, gap, la, lb):
    """Step used in the vacuity proof: make every setting count, keep the violation."""
    v = len(la)
    for x in range(v):
        if eliminable(F, x, la, lb):
            F = plus(F, pA(0, x, lb, gap / (4 * v)))
    return F


def main():
    print("== 1. Measurements, data and joint measurability structure ==")
    check("all Alice and Bob measurements are POVMs", all(map(is_povm, T + D + BOB + [ONE])))
    PT, PD = behaviour(PHI, T, BOB[:2]), behaviour(PHI, D, BOB[:2])
    check("data of T and D are normalized and no-signalling",
          no_signalling(PT, L3, B2) and no_signalling(PD, L3, B2))
    s = ev(CHSH, PT)
    check("settings 1,2 give CHSH = 14/5 > 2, so {Z, X} is incompatible",
          s == ev(CHSH, PD) == Fr(14, 5) and local_max(CHSH, L3, B2) == 2, f"CHSH={s}")
    check("T: setting 3 is compatible with 1 and with 2 (explicit parents)",
          all(compatible_pair(M, TRIV, [[O2, E] for E in M]) for M in (Z, X)))
    check("D: settings 1 and 3 are compatible (explicit parent)",
          compatible_pair(Z, Z, [[Z[0], O2], [O2, Z[1]]]))
    print("     T: only minimal incompatible set {1,2}.  D: minimal incompatible sets {1,2}, {2,3}.")

    print("== 2. The card's clause accepts both realizations ==")
    for c in (Fr(1, 10), Fr(1), Fr(1000)):
        ok, gap = card_test(plus(CHSH, pA(1, 2, B2, c)), PT, L3, B2)
        check(f"T passes with CHSH + {c}*p_A(1|3)", ok and gap == Fr(4, 5), f"excess={gap}")
    half = plus(corr(0, 0, Fr(1, 2)), corr(2, 0, Fr(1, 2)), corr(0, 1, Fr(-1, 2)), corr(2, 1, Fr(-1, 2)),
                corr(1, 0, 1), corr(1, 1, 1))
    ok, gap = card_test(half, PD, L3, B2)
    check("D passes with CHSH averaged over the two copies", ok and gap == Fr(4, 5), f"excess={gap}")

    print("== 3. The source's own inequality: I_3322 with trivial settings ==")
    I3 = I_vv22(3)
    f, full, face = facet(I3, L3, B3)
    check("I_3322 <= 0 is a facet of the 3-setting local polytope",
          local_max(I3, L3, B3) == 0 and f, f"polytope dim {full}, face dim {face}")
    P3 = behaviour(PHI, T, BOB)
    ok, gap = card_test(I3, P3, L3, B3)
    check("T with a trivial third Bob setting passes the card's clause", ok and gap == Fr(1, 5), f"I_3322={gap}")
    small = behaviour(PHI, [Z, X], BOB[:2])
    check("that value is only I_2222 of settings 1,2", ev(I_vv22(2), small) == gap == (s - 2) / 4)

    print("== 4. The third setting adds nothing to the data ==")
    check("T: row 3 follows from Bob's marginal",
          all(PT[a, b, 2, y] == a * sum(PT[c, b, 0, y] for c in range(2))
              for a in range(2) for b in range(2) for y in range(2)))
    check("D: row 3 equals row 1",
          all(PD[a, b, 2, y] == PD[a, b, 0, y] for a in range(2) for b in range(2) for y in range(2)))
    check("deleting setting 3 keeps the full CHSH violation 14/5",
          ev(CHSH, behaviour(PHI, [Z, X], BOB[:2])) == Fr(14, 5))
    ext = True
    for r in ([[Fr(0), Fr(1)], [Fr(0), Fr(1)]], [[Fr(1), Fr(0)], [Fr(0), Fr(1)]], [[Fr(2, 3), Fr(1, 3)], [Fr(1, 4), Fr(3, 4)]]):
        for _, _, P in det_points((2, 2), B2):
            Q = {**P, **{(a, b, 2, y): sum(r[c][a] * P[c, b, 0, y] for c in range(2))
                         for a in range(2) for b in range(2) for y in range(2)}}
            mix = {k: Fr(0) for k in Q}
            for a3 in range(2):
                for sa, sb, R in det_points(L3, B2):
                    if all(R[k] == P[k] for k in P) and sa[2] == a3:
                        for k in R:
                            mix[k] += r[sa[0]][a3] * R[k]
            ext &= mix == Q
    check("a local model for settings 1,2 always extends to a post-processed setting 3", ext)

    print("== 5. The clause only counts labels ==")
    la1 = (2, 2, 1)
    P1 = behaviour(PHI, [Z, X, ONE], BOB[:2])
    basis = [{k: Fr(1)} for k in P1]
    check("written as {I}, setting 3 is eliminable from every functional",
          all(eliminable(F, 2, la1, B2) for F in basis) and no_signalling(P1, la1, B2))
    check("written as {0, I}, the same measurement passes",
          card_test(plus(CHSH, pA(1, 2, B2)), PT, L3, B2)[0])
    for name, A in (("(Z,X,triv,triv)", [Z, X, TRIV, TRIV]), ("(Z,X,Z,X,triv)", [Z, X, Z, X, TRIV])):
        la = (2,) * len(A)
        P = behaviour(PHI, A, BOB[:2])
        F = perturb(CHSH, Fr(4, 5), la, B2)
        ok, gap = card_test(F, P, la, B2)
        check(f"perturbation step makes {name} pass", ok, f"excess={gap}")

    print("== 6. Negative controls (each claim below must be rejected) ==")
    lifted = card_test(CHSH, PT, L3, B2)
    check("plain lifted CHSH rejected: setting 3 is eliminable", not lifted[0] and lifted[1] > 0)
    disguised = plus(CHSH, {(0, 0, 2, 1): Fr(5), (1, 0, 2, 1): Fr(5)})
    check("CHSH + 5*sum_a p(a,0|3,2) rejected: coefficients on 3, but eliminable",
          not card_test(disguised, PT, L3, B2)[0] and eliminable(disguised, 2, L3, B2))
    funcs = [plus(CHSH, pA(1, 2, B2)), half]
    PC = behaviour(PHI, [Z, Z, TRIV], BOB[:2])
    check("compatible tuple (Z,Z,triv) rejected", not any(card_test(F, PC, L3, B2)[0] for F in funcs))
    PM = behaviour(MIXED, T, BOB[:2])
    check("unentangled state rejected", not any(card_test(F, PM, L3, B2)[0] for F in funcs))
    e = Fr(1, 100)
    edge = [card_test(funcs[0], behaviour(noisy(Fr(5, 7) + d), T, BOB[:2]), L3, B2) for d in (0, e)]
    check("visibility 5/7 rejected (excess exactly 0), 5/7+1/100 accepted",
          edge[0] == (False, Fr(0)) and edge[1][0] and edge[1][1] > 0)
    check("local bound 2 for CHSH + p_A(1|3) rejected: the true bound is 3", local_max(funcs[0], L3, B2) == 3)
    check("the perturbed CHSH is not called a facet", not facet(plus(CHSH, pA(1, 2, B2)), L3, B2)[0])
    wrong = plus(I3, {(0, 0, 2, 2): Fr(1)})
    check("I_3322 with one altered coefficient rejected: bound is not 0", local_max(wrong, L3, B3) > 0)
    check("(Z,X,X) is not called a copy of setting 1",
          any(behaviour(PHI, [Z, X, X], BOB[:2])[a, b, 2, y] != PD[a, b, 0, y]
              for a in range(2) for b in range(2) for y in range(2)))

    print(f"\n{COUNT[0]}/{COUNT[1]} checks ok")
    good = COUNT[0] == COUNT[1]
    print("RESULT: CHALLENGE CONFIRMED" if good else "RESULT: NOT CONFIRMED")
    return 0 if good else 1


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    sys.exit(main())
