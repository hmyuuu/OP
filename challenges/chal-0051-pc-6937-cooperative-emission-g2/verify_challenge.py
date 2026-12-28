#!/usr/bin/env python3
"""Independent verifier for the challenge to PC-6937. Standard library only.

Card text under test (call it P):
  "N equally bright, independent emitters give g2(0) = 1 - 1/N, and cooperative
   emission raises it. Criteria that need g2(0) below one half ... therefore
   cannot be met."

All decisions use exact rational arithmetic (Fraction, and Gaussian rationals).
Decimals are printed for reading only. Rates are in units of the single-emitter
decay rate gamma = 1. Single-threaded.
"""
from fractions import Fraction as F
from itertools import product
import sys

CHECKS = []


def check(name, ok, info=""):
    CHECKS.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {len(CHECKS):02d} {name}" + (f"  ({info})" if info else ""))


class Q:
    """Gaussian rational."""
    __slots__ = ("r", "i")

    def __init__(s, r=0, i=0): s.r, s.i = F(r), F(i)
    def __add__(a, b): return Q(a.r + b.r, a.i + b.i)
    def __sub__(a, b): return Q(a.r - b.r, a.i - b.i)
    def __mul__(a, b): return Q(a.r * b.r - a.i * b.i, a.r * b.i + a.i * b.r)
    def conj(a): return Q(a.r, -a.i)
    def zero(a): return a.r == 0 and a.i == 0

    def inv(a):
        d = a.r * a.r + a.i * a.i
        return Q(a.r / d, -a.i / d)


O = Q()


def mul(A, B):
    n = len(A)
    R = [[O] * n for _ in range(n)]
    for i in range(n):
        for k in range(n):
            if not A[i][k].zero():
                for j in range(n):
                    if not B[k][j].zero():
                        R[i][j] = R[i][j] + A[i][k] * B[k][j]
    return R


def add(*Ms): return [[sum((M[i][j] for M in Ms), O) for j in range(len(Ms[0]))] for i in range(len(Ms[0]))]
def scale(c, A): return [[c * x for x in row] for row in A]
def dag(A): return [[A[j][i].conj() for j in range(len(A))] for i in range(len(A))]
def tr(A): return sum((A[i][i] for i in range(len(A))), O)


# Product basis |a b>, index 2a+b, with 1 = excited.
def lower(site):
    M = [[O] * 4 for _ in range(4)]
    for a, b in product((0, 1), repeat=2):
        s = [a, b]
        if s[site]:
            t = s[:]
            t[site] = 0
            M[2 * t[0] + t[1]][2 * a + b] = Q(1)
    return M


SM = [lower(0), lower(1)]
SP = [dag(x) for x in SM]
NUM = [mul(SP[i], SM[i]) for i in (0, 1)]
ID = [[Q(int(i == j)) for j in range(4)] for i in range(4)]
SZ = [add(scale(Q(2), NUM[i]), scale(Q(-1), ID)) for i in (0, 1)]


def liouvillian(f, J, a, deph, pump):
    """Return rho -> L(rho) for two emitters.

    gamma_12 = f, dipole coupling J, coherent drive amplitude a on both emitters,
    drive tuned to the symmetric state (detuning -J per excitation), pure dephasing
    rate deph and incoherent pump rate pump on each emitter.
    """
    g = [[F(1), F(f)], [F(f), F(1)]]
    H = add(scale(Q(-F(J)), add(*NUM)), scale(Q(J), add(mul(SP[0], SM[1]), mul(SP[1], SM[0]))),
            scale(Q(a), add(SP[0], SM[0], SP[1], SM[1])))
    ops = [(g[i][j], SM[i], SP[j]) for i in (0, 1) for j in (0, 1)]
    ops += [(F(pump), SP[i], SM[i]) for i in (0, 1)]
    ops += [(F(deph) / 2, SZ[i], SZ[i]) for i in (0, 1)]
    ops = [(c, A, B, mul(B, A)) for c, A, B in ops if c]

    def L(rho):
        out = scale(Q(0, -1), add(mul(H, rho), scale(Q(-1), mul(rho, H))))
        for c, A, B, BA in ops:
            out = add(out, scale(Q(c), mul(mul(A, rho), B)), scale(Q(-c / 2), mul(BA, rho)),
                      scale(Q(-c / 2), mul(rho, BA)))
        return out
    return L


def steady(L):
    A = [[O] * 16 for _ in range(16)]
    for k in range(16):
        E = [[O] * 4 for _ in range(4)]
        E[k // 4][k % 4] = Q(1)
        X = L(E)
        for m in range(16):
            A[m][k] = X[m // 4][m % 4]
    b = [O] * 16
    A[0] = [Q(int(k % 5 == 0)) for k in range(16)]
    b[0] = Q(1)
    for c in range(16):
        p = next(r for r in range(c, 16) if not A[r][c].zero())   # fails if not unique
        A[c], A[p], b[c], b[p] = A[p], A[c], b[p], b[c]
        iv = A[c][c].inv()
        A[c] = [x * iv for x in A[c]]
        b[c] = b[c] * iv
        for r in range(16):
            if r != c and not A[r][c].zero():
                q = A[r][c]
                A[r] = [x - q * y for x, y in zip(A[r], A[c])]
                b[r] = b[r] - q * b[c]
    return [[b[4 * i + j] for j in range(4)] for i in range(4)]


def positive_definite(M):
    M = [row[:] for row in M]
    for k in range(4):
        if M[k][k].i != 0 or M[k][k].r <= 0:
            return False
        for r in range(k + 1, 4):
            q = M[r][k] * M[k][k].inv()
            M[r] = [x - q * y for x, y in zip(M[r], M[k])]
    return True


def valid_steady(L, rho):
    return (all(x.zero() for row in L(rho) for x in row) and tr(rho).r == 1 and tr(rho).i == 0
            and all((rho[i][j] - rho[j][i].conj()).zero() for i in range(4) for j in range(4))
            and positive_definite(rho))


def g2_all(rho, f):
    """g2(0) of all emitted light: sum g_il g_jk <s+_i s+_j s-_k s-_l> / I^2."""
    g = [[F(1), F(f)], [F(f), F(1)]]
    R = range(2)
    inten = sum((Q(g[i][j]) * tr(mul(mul(SP[i], SM[j]), rho)) for i in R for j in R), O).r
    G2 = sum((Q(g[i][l] * g[j][k]) * tr(mul(mul(mul(SP[i], SP[j]), mul(SM[k], SM[l])), rho))
              for i in R for j in R for k in R for l in R), O).r
    return G2 / inten ** 2


def g2_sym(rho):
    """g2(0) in the symmetric (superradiant) collection mode S = s1 + s2."""
    S = add(*SM)
    Sd = dag(S)
    return tr(mul(mul(mul(Sd, Sd), mul(S, S)), rho)).r / tr(mul(mul(Sd, S), rho)).r ** 2


def g2_counts(p):
    """Pulse-integrated g2 from a photon-number distribution {n: p}."""
    return sum(F(q) * n * (n - 1) for n, q in p.items()) / sum(F(q) * n for n, q in p.items()) ** 2


def hotter_certifies(g2, g3):
    """arXiv:2511.08488 Eq. (18): sqrt(g3) + 3 sqrt(g2) < 2. Exact decision for g3 = 0."""
    assert g3 == 0
    return 9 * g2 < 4


HALF = F(1, 2)
print("PC-6937: does cooperative emission exclude g2(0) < 1/2?\n")

print("A. One shared excitation: exact counterexample to P")
def s_minus(v, N):
    """Collective lowering operator sum_i s_i on {bitstring: amplitude}."""
    out = {}
    for bits, amp in v.items():
        for i in range(N):
            if bits >> i & 1:
                t = bits & ~(1 << i)
                out[t] = out.get(t, F(0)) + amp
    return out


def norm2(v): return sum(x * x for x in v.values())


for N in range(2, 7):
    w = {1 << i: F(1) for i in range(N)}          # |W_N>, unnormalised
    d1 = s_minus(w, N)
    d2 = s_minus(d1, N)
    rate = norm2(d1) / norm2(w)
    g2w = (norm2(d2) / norm2(w)) / rate ** 2
    check(f"N={N}: shared single excitation |W> decays at rate N gamma with g2(0) = 0 < 1/2",
          rate == N and g2w == 0, f"rate = {rate} gamma")
    full = {(1 << N) - 1: F(1)}
    e1 = s_minus(full, N)
    check(f"N={N} control: fully inverted state does not go below 1/2",
          norm2(s_minus(e1, N)) / norm2(e1) ** 2 >= HALF)
W = [[O] * 4 for _ in range(4)]
for i in (1, 2):
    for j in (1, 2):
        W[i][j] = Q(HALF)
f0 = F(49, 50)
R2 = range(2)
rW = sum((Q([[1, f0], [f0, 1]][i][j]) * tr(mul(mul(SP[i], SM[j]), W)) for i in R2 for j in R2), O).r
check("two-emitter operator algebra: decay rate of |S> is 1 + f", rW == 1 + f0, f"{rW} gamma")
check("two-emitter operator algebra: g2(0) of |S> is 0 in both definitions",
      g2_all(W, f0) == 0 and g2_sym(W) == 0)
for eta in (F(1), F(1, 10), F(1, 1000)):
    g = g2_counts({0: 1 - eta, 1: eta})
    check(f"collection efficiency {eta}: witness cited by the card certifies the light", hotter_certifies(g, 0))
imp = g2_counts({0: F(9, 100), 1: F(9, 10), 2: F(1, 100)})
check("imperfect preparation (1% double excitation) still has g2 < 4/9", imp < F(4, 9), f"g2 = {float(imp):.4f}")

print("\nB. Geometry: certified coupling at k r = 3/10 (r = lambda/20.9), dipoles normal to the axis")
x = F(3, 10)


def trig(x):
    """Alternating Taylor bounds for sin and cos."""
    fact, s, c, term = 1, F(0), F(0), F(1)
    for n in range(0, 18):
        if n:
            term = term * x / n
        if n % 2 == 0:
            c += term if n % 4 == 0 else -term
        else:
            s += term if n % 4 == 1 else -term
    err = term          # last included term bounds both remainders
    return (s - err, s + err), (c - err, c + err)


(sl, sh), (cl, ch) = trig(x)
flo = F(3, 2) * (sl / x + cl / x**2 - sh / x**3)
fhi = F(3, 2) * (sh / x + ch / x**2 - sl / x**3)
Jlo = F(3, 4) * (-ch / x + sl / x**2 + cl / x**3)
Jhi = F(3, 4) * (-cl / x + sh / x**2 + ch / x**3)
check("cooperative decay fraction f > 49/50", f0 < flo <= fhi < 1, f"f = {float(flo):.6f}")
check("dipole coupling J > 26 gamma", 26 < Jlo <= Jhi < 27, f"J = {float(Jlo):.4f} gamma")

print("\nC. Driven two-emitter master equation, exact steady states")


def run(label, f, J, a, deph, pump, test, want):
    L = liouvillian(f, J, a, deph, pump)
    rho = steady(L)
    ga, gs = g2_all(rho, f), g2_sym(rho)
    check(f"{label}: valid unique steady state", valid_steady(L, rho))
    check(f"{label}: {want}", test(ga, gs), f"g2_all = {float(ga):.5f}, g2_sym = {float(gs):.5f}")
    return ga, gs


a = F(1, 7)
low = lambda ga, gs: ga < F(4, 9) and gs < F(4, 9)
run("cooperative f=49/50 J=26", f0, 26, a, 0, 0, low, "both g2(0) < 4/9 < 1/2")
run("same, dephasing 1 gamma", f0, 26, a, 1, 0, low, "both g2(0) < 4/9 < 1/2")
run("same, dephasing 5 gamma", f0, 26, a, 5, 0, low, "both g2(0) < 4/9 < 1/2")

print("\nD. The card's own witness is empty under the card's own premise")
check("if g2(0) >= 1/2 then 3 sqrt(g2) > 2, so the cited witness never fires", 9 * HALF > 4)
check("threshold of the cited witness is g2 = 4/9, below 1/2", not hotter_certifies(F(4, 9), 0) and F(4, 9) < HALF)

print("\nE. Negative controls: the same code must NOT find a violation here")
ctl = g2_counts({2: 1})
check("control: fully inverted pair emits 2 photons, integrated g2 = 1/2, not certified",
      ctl == HALF and not hotter_certifies(ctl, 0))
for p in (F(1, 10), F(1, 2), F(9, 10)):
    g = g2_counts({0: (1 - p)**2, 1: 2 * p * (1 - p), 2: p * p})
    check(f"control: independent pair, excitation {p}, integrated g2 = 1/2 exactly", g == HALF and not hotter_certifies(g, 0))
run("control independent, pumped", 0, 0, 0, 0, HALF, lambda ga, gs: ga == HALF, "g2_all = 1/2 exactly")
run("control independent, driven, dephased", 0, 0, a, 5, 0, lambda ga, gs: ga == HALF, "g2_all = 1/2 exactly")
run("control cooperative, incoherent pump", f0, 0, 0, 0, HALF, lambda ga, gs: ga > HALF and gs > HALF,
    "g2(0) is raised above 1/2, as the card says")
run("control cooperative, driven, J removed", f0, 0, a, 0, 0, lambda ga, gs: ga > HALF and gs > HALF,
    "no violation without the coupling")

run("control cooperative, driven, dephasing 100 gamma > J", f0, 26, a, 100, 0, lambda ga, gs: ga > HALF and gs > HALF,
    "strong dephasing removes the violation")

print(f"\n{sum(CHECKS)}/{len(CHECKS)} checks passed")
if all(CHECKS):
    print("RESULT: CHALLENGE CONFIRMED")
    sys.exit(0)
print("RESULT: NOT CONFIRMED")
sys.exit(1)
