#!/usr/bin/env python3
"""Exact check of the challenge to PC-14210 (envariance fine-graining test).

Run:  python3 -IS -B verify_challenge.py
Python standard library only. No floating point is used in any check.

Numbers live in Q(w), w = exp(2 pi i/3), stored as a + b*w with rational a, b.
Hilbert space S (2) x C (3) x E (3), index = 9*s + 3*c + e.

Branches:  a_0 = (s0,c0), a_1 = (s0,c1), a_2 = (s1,c2), paired with e_0, e_1, e_2.
PSI   = (|a0 e0> + |a1 e1> + |a2 e2>)/sqrt(3)            the state asked for
SIGMA = (1/3) sum_k |a_k e_k><a_k e_k|                   a shared three-sided die

Scope: SIGMA passes checks (i), (ii), (iii) of the card, with every measurement
setting. This does not say that envariance is false or that PSI fails the checks.
"""
if not __debug__:
    raise SystemExit("run without -O")

import random
import sys
from fractions import Fraction as F


# ---------- the field Q(w), w*w = -1 - w ----------
class Q:
    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a, self.b = F(a), F(b)

    def __add__(self, o):
        return Q(self.a + o.a, self.b + o.b)

    def __sub__(self, o):
        return Q(self.a - o.a, self.b - o.b)

    def __mul__(self, o):
        t = self.b * o.b
        return Q(self.a * o.a - t, self.a * o.b + self.b * o.a - t)

    def conj(self):                      # w -> w^2 = -1 - w
        return Q(self.a - self.b, -self.b)

    def abs2(self):                      # |a + b w|^2 = a^2 - a b + b^2
        return self.a * self.a - self.a * self.b + self.b * self.b

    def inv(self):
        n, c = self.abs2(), self.conj()
        return Q(c.a / n, c.b / n)

    def real(self):                      # Re w = -1/2
        return self.a - self.b / 2

    def __eq__(self, o):
        return self.a == o.a and self.b == o.b

    def __bool__(self):
        return bool(self.a or self.b)


O, I1, W = Q(0), Q(1), Q(0, 1)
W2 = W * W
N = 18


# ---------- small exact linear algebra ----------
def zeros(n, m=None):
    return [[O] * (m or n) for _ in range(n)]


def eye(n):
    return [[I1 if i == j else O for j in range(n)] for i in range(n)]


def mul(A, B):
    m = len(B[0])
    out = zeros(len(A), m)
    for i, row in enumerate(A):
        acc = out[i]
        for k, x in enumerate(row):
            if x:
                for j, y in enumerate(B[k]):
                    if y:
                        acc[j] = acc[j] + x * y
    return out


def dag(A):
    return [[A[i][j].conj() for i in range(len(A))] for j in range(len(A[0]))]


def kron(A, B):
    p, q = len(B), len(B[0])
    return [[A[i // p][j // q] * B[i % p][j % q] for j in range(len(A[0]) * q)]
            for i in range(len(A) * p)]


def act(U, R):
    return mul(mul(U, R), dag(U))


def scale(c, A):
    c = Q(c)
    return [[c * x for x in r] for r in A]


def add(*Ms):
    out = Ms[0]
    for M in Ms[1:]:
        out = [[x + y for x, y in zip(r, s)] for r, s in zip(out, M)]
    return out


def trace(A):
    t = O
    for i in range(len(A)):
        t = t + A[i][i]
    return t


def inverse(A):
    n = len(A)
    M = [list(r) + list(e) for r, e in zip(A, eye(n))]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c])
        M[c], M[p] = M[p], M[c]
        v = M[c][c].inv()
        M[c] = [v * x for x in M[c]]
        for r in range(n):
            if r != c and M[r][c]:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [r[n:] for r in M]


rng = random.Random(14210)


def rnd():
    return Q(F(rng.randint(-3, 3), rng.randint(1, 3)), F(rng.randint(-3, 3), rng.randint(1, 3)))


def random_unitary(n):
    """Exact unitary by the Cayley transform of a random anti-Hermitian matrix."""
    X = [[rnd() for _ in range(n)] for _ in range(n)]
    K = [[X[i][j] - X[j][i].conj() for j in range(n)] for i in range(n)]
    P = [[(I1 if i == j else O) + K[i][j] for j in range(n)] for i in range(n)]
    M = [[(I1 if i == j else O) - K[i][j] for j in range(n)] for i in range(n)]
    U = mul(M, inverse(P))
    assert mul(U, dag(U)) == eye(n)
    return U


def permutation(n, f):
    U = zeros(n)
    for j in range(n):
        U[f(j)][j] = I1
    return U


def dist(R, B):
    """Outcome distribution of the projective setting whose outcomes are rows of B."""
    out = []
    for row in B:
        t = O
        for i, x in enumerate(row):
            if x:
                for j, y in enumerate(row):
                    if y and R[i][j]:
                        t = t + x * R[i][j] * y.conj()
        assert t.b == 0 and t.a >= 0
        out.append(t.a)
    assert sum(out) == 1
    return out


def bhattacharyya_is_one(p, q):
    """sum sqrt(p q) = 1 for two distributions exactly when p = q (Cauchy-Schwarz)."""
    return p == q


# ---------- states and operations named in the card ----------
def idx(s, c, e):
    return 9 * s + 3 * c + e


SC = [(0, 0), (0, 1), (1, 2)]                       # a_0, a_1, a_2
sc = [3 * s + c for s, c in SC]
BR = [idx(s, c, k) for k, (s, c) in enumerate(SC)]  # |a_k e_k>


def branch_state(r):
    """sum_kl r[k][l] |a_k e_k><a_l e_l|"""
    R = zeros(N)
    for k in range(3):
        for l in range(3):
            R[BR[k]][BR[l]] = Q(1) * r[k][l]
    return R


third = Q(F(1, 3))
PSI = branch_state([[third] * 3 for _ in range(3)])
SIGMA = branch_state([[third if k == l else O for l in range(3)] for k in range(3)])
# coherence only inside the s0 outcome: 2/3 of (|a0e0>+|a1e1>)/sqrt2 and 1/3 of |a2e2>
BLOCK = branch_state([[third, third, O], [third, third, O], [O, O, third]])


def diag_state(p):
    return branch_state([[Q(p[k]) if k == l else O for l in range(3)] for k in range(3)])


def swap_perm(n, i, j):
    return permutation(n, lambda x: j if x == i else i if x == j else x)


U_SC = kron(swap_perm(6, sc[1], sc[2]), eye(3))     # |s0,c1> <-> |s1,c2>
V_E = kron(eye(6), swap_perm(3, 1, 2))              # e_1 <-> e_2
V_BAD = kron(eye(6), swap_perm(3, 0, 1))            # wrong counterswap
BOTH = mul(V_E, U_SC)
COPY = permutation(N, lambda x: 9 * (x // 9) + 3 * ((x // 3 % 3 + x % 3) % 3) + x % 3)


def reduce_S(R):
    out = zeros(2)
    for s in range(2):
        for t in range(2):
            for m in range(9):
                out[s][t] = out[s][t] + R[9 * s + m][9 * t + m]
    return out


def partial_transpose_E(R):
    return [[R[3 * (i // 3) + j % 3][3 * (j // 3) + i % 3] for j in range(N)] for i in range(N)]


def branch_frequencies(R):
    d = dist(R, eye(N))
    return [d[b] for b in BR]


def ancilla_plus(R):
    """Ancilla (|0>+|1>)/sqrt2 controls swap and counterswap; frequency of outcome +.

    Computed from the 36-dimensional circuit, not from a formula.
    """
    half = Q(F(1, 2))
    A = [[half, half], [half, half]]
    P0, P1 = [[I1, O], [O, O]], [[O, O], [O, I1]]
    c_swap = add(kron(P0, eye(N)), kron(P1, U_SC))
    c_counter = add(kron(P0, eye(N)), kron(P1, V_E))
    T = act(c_counter, act(c_swap, kron(A, R)))
    t = trace(mul(kron(A, eye(N)), T))              # A is also the projector on |+>
    assert t.b == 0
    return t.a


def phase_SC(z):
    """Phase z on the SC partner a_2 only."""
    D = eye(6)
    D[sc[2]][sc[2]] = z
    return kron(D, eye(3))


def phase_E(z):
    D = eye(3)
    D[2][2] = z
    return kron(eye(6), D)


def fourier_table(R):
    """Joint frequencies when branch labels of SC and of E are read in Fourier bases.

    The common factor 1/9 is taken out of the squared amplitudes, so no root is needed.
    """
    pw = [I1, W, W2]
    out = []
    for j in range(3):
        for l in range(3):
            t = O
            v = {(sc[k] * 3 + m): pw[(j * k) % 3] * pw[(l * m) % 3]
                 for k in range(3) for m in range(3)}
            for x, vx in v.items():
                for y, vy in v.items():
                    if R[x][y]:
                        t = t + vx.conj() * R[x][y] * vy
            assert t.b == 0
            out.append(t.a / 9)
    return out


# ---------- the card's three checks, as pass/fail tests ----------
def settings():
    """Standard basis, product settings on S,C,E and collective settings on SC."""
    out = [eye(N)]
    for _ in range(4):
        out.append(kron(kron(random_unitary(2), random_unitary(3)), random_unitary(3)))
    for _ in range(2):
        out.append(kron(random_unitary(6), random_unitary(3)))
    return out


SETTINGS = settings()


def check_i(R_before_copy):
    """S-only state unchanged by the EC copy, then by local swaps on E."""
    s0 = reduce_S(R_before_copy)
    R = act(COPY, R_before_copy)
    return all(reduce_S(X) == s0 for X in (R, act(V_E, R), act(V_BAD, R)))


def check_ii(R, counter=None):
    """Swap on SC then counterswap on E: Bhattacharyya coefficient 1 in every setting."""
    T = act(counter or V_E, act(U_SC, R))
    return all(bhattacharyya_is_one(dist(R, B), dist(T, B)) for B in SETTINGS)


def check_iii(R):
    d = dist(R, eye(N))
    s0 = sum(d[:9])
    return branch_frequencies(R) == [F(1, 3)] * 3 and s0 == F(2, 3)


# ---------- report ----------
n_ok = n_all = 0


def ok(name, cond):
    global n_ok, n_all
    n_all += 1
    n_ok += bool(cond)
    print(f"[{'ok' if cond else 'FAIL'}] {name}")


def rejected(name, claim):
    ok("control rejected: " + name, not claim)


print("A. Preparation")
v = [[O] for _ in range(N)]
for s, e in ((0, 0), (0, 1), (1, 2)):               # sqrt(2/3)|s0>(e0+e1)/sqrt2 + sqrt(1/3)|s1>|e2>
    v[idx(s, 0, e)][0] = I1
SE_PURE = scale(F(1, 3), mul(v, dag(v)))
SE_MIXED = [[SE_PURE[i][j] if i == j else O for j in range(N)] for i in range(N)]
ok("the card's copy step turns the pure SE state into PSI", act(COPY, SE_PURE) == PSI)
ok("the same step turns the dephased SE state into SIGMA", act(COPY, SE_MIXED) == SIGMA)
products = []
for k in range(3):
    a, b, c = zeros(2), zeros(3), zeros(3)
    a[SC[k][0]][SC[k][0]] = b[SC[k][1]][SC[k][1]] = c[k][k] = I1
    products.append(scale(F(1, 3), kron(kron(a, b), c)))
ok("SIGMA is an equal mixture of three product states (no entanglement)", add(*products) == SIGMA)

print("B. The card's checks (i)-(iii)")
for name, R0, R in (("PSI", SE_PURE, PSI), ("SIGMA", SE_MIXED, SIGMA)):
    ok(f"(i)   {name}: S statistics unchanged by the copy and by swaps on E", check_i(R0))
    ok(f"(ii)  {name}: swap undone by counterswap, coefficient 1 in {len(SETTINGS)} settings", check_ii(R))
    ok(f"(iii) {name}: branch frequencies 1/3, 1/3, 1/3 and S frequencies 2:1", check_iii(R))
ok("(ii)  SIGMA: the state itself is restored, so this holds in all settings", act(BOTH, SIGMA) == SIGMA)
G = [[rnd() for _ in range(3)] for _ in range(N)]
RND = mul(G, dag(G))
RND = scale(1 / trace(RND).a, RND)
EC = kron(eye(2), random_unitary(9))
ok("(i)   holds for an unrelated random state and a random EC unitary", reduce_S(act(EC, RND)) == reduce_S(RND))
ok("PSI and SIGMA do differ in the other settings (the checks compare each state only with itself)",
   all(dist(PSI, B) != dist(SIGMA, B) for B in SETTINGS[1:]))

print("C. Tests that do see the difference")
p_psi, p_sig = map(ancilla_plus, (PSI, SIGMA))
ok(f"controlled swap and counterswap, ancilla outcome +: PSI {p_psi}, SIGMA {p_sig}",
   p_psi == 1 and p_sig == F(2, 3))
f0, f1 = fourier_table(PSI), fourier_table(act(phase_SC(W), PSI))
f2 = fourier_table(act(phase_E(W2), act(phase_SC(W), PSI)))
ok("PSI: a phase on a_2 changes the Fourier-setting frequencies; the opposite phase on e_2 restores them",
   f0 != f1 and f0 == f2 and sorted(f0) == [0] * 6 + [F(1, 3)] * 3)
ok("SIGMA: the same phase leaves the state itself unchanged", act(phase_SC(W), SIGMA) == SIGMA
   and fourier_table(SIGMA) == [F(1, 9)] * 9)

print("D. Threshold for the repaired test: separable across SC|E gives P(+) <= (1+p0)/2 + delta")


def bound(R):
    p = branch_frequencies(R)
    return (1 + p[0]) / 2 + (1 - sum(p))


def random_separable():
    parts, wt = [], [rng.randint(1, 5) for _ in range(4)]
    for m in wt:
        x = [[rnd()] for _ in range(6)]
        y = [[rnd()] for _ in range(3)]
        if rng.random() < .5:                       # stay near the branch-correlated corner
            k = rng.randrange(3)
            x = [[x[i][0] if i == sc[k] else x[i][0] * Q(F(1, 9))] for i in range(6)]
            y = [[y[i][0] if i == k else y[i][0] * Q(F(1, 9))] for i in range(3)]
        x[sc[0]][0] = x[sc[0]][0] + Q(F(1, 7))
        y[0][0] = y[0][0] + Q(F(1, 7))
        A, B = mul(x, dag(x)), mul(y, dag(y))
        if not trace(A) or not trace(B):
            continue
        parts.append((m, kron(scale(1 / trace(A).a, A), scale(1 / trace(B).a, B))))
    tot = sum(m for m, _ in parts)
    return add(*[scale(F(m, tot), M) for m, M in parts])


ok("holds for 30 random separable states", all(ancilla_plus(R) <= bound(R) for R in
                                               (random_separable() for _ in range(30))))
ok("tight at SIGMA", ancilla_plus(SIGMA) == bound(SIGMA) == F(2, 3))
noisy = add(scale(F(9, 10), PSI), scale(F(1, 10 * N), eye(N)))
ok(f"PSI with 10% white noise still exceeds it: {ancilla_plus(noisy)} > {bound(noisy)}",
   ancilla_plus(noisy) > bound(noisy))
r12 = PSI[BR[1]][BR[2]]
PT = partial_transpose_E(PSI)
i, j = 3 * sc[1] + 2, 3 * sc[2] + 1
ok("branch coherence r makes a partial-transpose block [[0,r],[r*,0]] (negative, so entangled)",
   not PT[i][i] and not PT[j][j] and PT[i][j] == r12 and bool(r12))

print("E. Negative controls (false claims that must be rejected)")
rejected("the swap alone leaves SIGMA's frequencies unchanged", dist(act(U_SC, SIGMA), eye(N)) == dist(SIGMA, eye(N)))
rejected("the wrong counterswap e0<->e1 also restores SIGMA", check_ii(SIGMA, V_BAD))
rejected("a die with weights 1/3, 1/2, 1/6 passes (ii)", check_ii(diag_state([F(1, 3), F(1, 2), F(1, 6)])))
rejected("a die with weights 1/2, 1/4, 1/4 passes (iii)", check_iii(diag_state([F(1, 2), F(1, 4), F(1, 4)])))
u = [Q(F(2, 3)), Q(F(1, 3)), Q(F(2, 3))]            # pure state, unequal weights 4/9, 1/9, 4/9
rejected("a pure state with unequal weights passes (ii)",
         check_ii(branch_state([[x * y.conj() for y in u] for x in u])))
rejected("SIGMA passes the ancilla test", ancilla_plus(SIGMA) == 1)
rejected("(ii) has no power at all: a state coherent only inside the s0 outcome also passes", check_ii(BLOCK))
rejected("PSI is separable (it obeys the threshold)", ancilla_plus(PSI) <= bound(PSI))

print(f"{n_ok}/{n_all} checks ok")
if n_ok != n_all:
    print("RESULT: NOT CONFIRMED")
    sys.exit(1)
print("RESULT: CHALLENGE CONFIRMED")
