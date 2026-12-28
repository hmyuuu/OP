#!/usr/bin/env python3
"""Exact verifier for the challenge to Physics Commons PC-6812.

Run:  python3 -IS -B verify_challenge.py      (standard library only, one thread)

Model (the card's): N pixels, uniform incident amplitude, phase-only mask theta,
weak object phases phi, one DFT detector.  One electron is counted at pixel k with
    p_k = |A_k|^2,   A_k = (1/N) sum_j exp(i(theta_j + phi_j - 2 pi j k / N)).
Figure of merit: mean-square error summed over the mean-removed phases (the N-1
relative phases).  V(F) = tr F^+ on that space is the Cramer-Rao value times the
number of electrons, for Fisher matrix F per electron.

All decisive comparisons use exact arithmetic in Q(sqrt 3).  Floats are used only
to print decimals.
"""
from fractions import Fraction as Fr
from itertools import product
from math import isqrt
import sys

if not __debug__:
    raise SystemExit("do not run with -O")


# ---------------------------------------------------------------- Q(sqrt 3)
class Q3:
    """a + b*sqrt(3) with rational a, b."""
    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a, self.b = Fr(a), Fr(b)

    @staticmethod
    def of(x):
        return x if isinstance(x, Q3) else Q3(x)

    def __add__(s, o):
        o = Q3.of(o); return Q3(s.a + o.a, s.b + o.b)
    __radd__ = __add__

    def __neg__(s): return Q3(-s.a, -s.b)
    def __sub__(s, o): return s + (-Q3.of(o))
    def __rsub__(s, o): return Q3.of(o) - s

    def __mul__(s, o):
        o = Q3.of(o); return Q3(s.a * o.a + 3 * s.b * o.b, s.a * o.b + s.b * o.a)
    __rmul__ = __mul__

    def inv(s):
        n = s.a * s.a - 3 * s.b * s.b
        if n == 0: raise ZeroDivisionError
        return Q3(s.a / n, -s.b / n)

    def __truediv__(s, o): return s * Q3.of(o).inv()

    def sign(s):
        sa, sb = (s.a > 0) - (s.a < 0), (s.b > 0) - (s.b < 0)
        if sa * sb >= 0: return sa or sb
        d = s.a * s.a - 3 * s.b * s.b            # opposite signs: larger one wins
        return sa if d > 0 else sb

    def __eq__(s, o): return (s - o).sign() == 0
    def __lt__(s, o): return (s - o).sign() < 0
    def __gt__(s, o): return (s - o).sign() > 0
    def __le__(s, o): return (s - o).sign() <= 0
    def __ge__(s, o): return (s - o).sign() >= 0
    __hash__ = None
    def __float__(s): return float(s.a) + float(s.b) * 3 ** 0.5

    def __str__(s):
        if s.b == 0: return str(s.a)
        return f"{s.a} + ({s.b})*sqrt3"


H = Fr(1, 2)
COS12 = [Q3(1), Q3(0, H), Q3(H), Q3(0), Q3(-H), Q3(0, -H),
         Q3(-1), Q3(0, -H), Q3(-H), Q3(0), Q3(H), Q3(0, H)]


def root(t):                                      # exp(2 pi i t / 12)
    return (COS12[t % 12], COS12[(t - 3) % 12])


def cmul(z, w): return (z[0] * w[0] - z[1] * w[1], z[0] * w[1] + z[1] * w[0])


ONE = (Q3(1), Q3(0))


def waves(mask, obj, k):
    """u_j = exp(i(theta_j + phi_j - 2 pi j k/N)); mask in units of 2 pi/12."""
    N = len(mask); step = 12 // N
    return [cmul(root(mask[j] - step * j * k), obj[j]) for j in range(N)]


def outcome(mask, obj, k):
    """(p_k, [d p_k / d phi_j])."""
    N = len(mask); u = waves(mask, obj, k)
    S = (sum((x[0] for x in u), Q3()), sum((x[1] for x in u), Q3()))
    p = (S[0] * S[0] + S[1] * S[1]) / (N * N)
    # d|A|^2/dphi_j = 2 Re(conj(A) * i u_j / N) = -2 Im(conj(S) u_j) / N^2
    dp = [(S[1] * x[0] - S[0] * x[1]) * Fr(2, N * N) for x in u]
    return p, dp


def fisher(mask, obj):
    N = len(mask); F = [[Q3() for _ in range(N)] for _ in range(N)]
    for k in range(N):
        p, dp = outcome(mask, obj, k)
        if p == 0: raise ValueError("dark detector pixel")
        for i in range(N):
            for j in range(N):
                F[i][j] = F[i][j] + dp[i] * dp[j] / p
    return F


def madd(A, B, w=1): return [[x + y * w for x, y in zip(r, s)] for r, s in zip(A, B)]
def mscale(A, w): return [[x * w for x in r] for r in A]
def trace(A): return sum((A[i][i] for i in range(len(A))), Q3())
def zero(N): return [[Q3() for _ in range(N)] for _ in range(N)]
def meq(A, B): return all(x == y for r, s in zip(A, B) for x, y in zip(r, s))


def centered(N, c=1):                             # c*(I - J/N)
    return [[Q3(Fr(c) * ((i == j) - Fr(1, N))) for j in range(N)] for i in range(N)]


def V(F):
    """tr F^+ on the mean-zero space = tr (F + J/N)^(-1) - 1.  None if singular."""
    N = len(F)
    A = [[F[i][j] + Fr(1, N) for j in range(N)] + [Q3(int(i == j)) for j in range(N)] for i in range(N)]
    for c in range(N):
        p = next((r for r in range(c, N) if A[r][c].sign() != 0), None)
        if p is None: return None
        A[c], A[p] = A[p], A[c]
        d = A[c][c].inv(); A[c] = [x * d for x in A[c]]
        for r in range(N):
            if r != c and A[r][c].sign() != 0:
                f = A[r][c]; A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return sum((A[i][N + i] for i in range(N)), Q3()) - 1


def psd(A):
    """Exact positive-semidefinite test by symmetric elimination."""
    A = [r[:] for r in A]; n = len(A)
    for c in range(n):
        d = A[c][c].sign()
        if d < 0: return False
        if d == 0:
            if any(A[c][j].sign() != 0 for j in range(c, n)): return False
            continue
        for r in range(c + 1, n):
            f = A[r][c] / A[c][c]
            A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return True


# ---------------------------------------------------------------- reporting
N_OK = N_ALL = 0


def check(name, ok, info=""):
    global N_OK, N_ALL
    N_ALL += 1; N_OK += bool(ok)
    print(f"[{'ok' if ok else 'FAIL'}] {name}" + (f"  ({info})" if info else ""))


def control(name, claim):
    check("negative control rejected: " + name, not claim)


def dec(x): return f"{float(x):.6f}"


# ---------------------------------------------------------------- A. one electron
def part_A():
    print("\nA. One electron, N = 2, relative phase +delta or -delta, sin(delta) = 20/101")
    s, c = Fr(20, 101), Fr(99, 101)
    assert s * s + c * c == 1

    def risk(ct, st):                             # Bayes risk / delta^2, mask phase theta
        r = Fr(0)
        for sg in (1, -1):
            pp = (1 + sg * (ct * c - st * s)) / 2
            pm = (1 + sg * (ct * c + st * s)) / 2
            if pp + pm: r += 2 * pp * pm / (pp + pm)
        return r

    def formula(ct2):                             # 1 - sin^2 t sin^2 d/(1-cos^2 t cos^2 d)
        return 1 - (1 - ct2) * s * s / (1 - ct2 * c * c)

    pts = [(Fr(0), Fr(1)), (Fr(1), Fr(0)), (Fr(3, 5), Fr(4, 5)), (Fr(-5, 13), Fr(12, 13)), (Fr(4, 5), Fr(-3, 5))]
    check("closed form of the one-electron risk agrees with Bayes' rule at 5 masks",
          all(risk(a, b) == formula(a * a) for a, b in pts))
    fixed = risk(Fr(0), Fr(1))
    check("fixed mask theta = pi/2: risk/delta^2 = cos^2(delta)", fixed == c * c, dec(fixed))
    # 12-level random mask: cos^2 theta takes 0,1/4,3/4,1 with weights 2,4,4,2 of 12
    r12 = sum(w * formula(x) for x, w in ((Fr(0), 2), (Fr(1, 4), 4), (Fr(3, 4), 4), (Fr(1), 2))) / 12
    check("12-level random mask: exact mean risk is strictly larger", r12 > fixed, dec(r12))
    # Uniform mask: mean = 1 - s^2/(1+s).  Certified by monotone Riemann sums on [0, pi/2]:
    # the risk decreases in theta.  Use x = tan(theta/2) in [0,1], dtheta = 2dx/(1+x^2).
    unif = 1 - s * s / (1 + s)
    n = 1500; lo = hi = Fr(0)
    D = 10 ** 24                                  # outward-rounded fixed point
    fl = lambda q: Fr(q.numerator * D // q.denominator, D)
    ce = lambda q: Fr(-((-q.numerator * D) // q.denominator), D)
    vals = [formula(((1 - Fr(i, n) ** 2) / (1 + Fr(i, n) ** 2)) ** 2) for i in range(n + 1)]
    for i in range(n):
        x0, x1 = Fr(i, n), Fr(i + 1, n)
        lo += fl(vals[i + 1] * 2 / (1 + x1 * x1) / n)
        hi += ce(vals[i] * 2 / (1 + x0 * x0) / n)
    pi_lo, pi_hi = Fr(314159265358979, 10 ** 14), Fr(314159265358980, 10 ** 14)
    lo, hi = lo * 2 / pi_hi, hi * 2 / pi_lo
    check("uniform random mask: certified enclosure of the mean risk contains 1 - s^2/(1+s)",
          lo < unif < hi, f"[{dec(lo)}, {dec(hi)}] contains {dec(unif)}")
    check("uniform random mask: whole enclosure lies above the fixed-mask risk", lo > fixed)
    check("so 'strictly better than random' holds although no earlier count exists", unif > fixed,
          f"fixed {dec(fixed)} < random {dec(unif)}")
    # m electrons, one mask theta = delta kept fixed.  p(k=0|phase) is 1 or cos^2(delta).
    ok = True
    for m in range(1, 61):
        q = c * c; rk = Fr(0); w = 1                # w = binomial(m, j)
        for j in range(m + 1):                      # j counts at k = 1
            pa = Fr(int(j == 0)); pb = w * (1 - q) ** j * q ** (m - j)
            rk += 2 * pa * pb / (pa + pb)
            w = w * (m - j) // (j + 1)
        ok &= rk == 2 * q ** m / (1 + q ** m) and rk < 2 * q ** m
    check("fixed mask theta = delta: risk/delta^2 = 2q/(1+q) < 2q, q = cos^(2m)(delta), for m = 1..60", ok,
          "q is the feedback optimum reported in #7052")
    control("the uninformative fixed mask theta = 0 beats random masks", risk(Fr(1), Fr(0)) < unif)


# ---------------------------------------------------------------- B. feedback, local bound
def part_B():
    print("\nB. Fisher information of a feedback policy = that of a schedule fixed in advance")
    t = Fr(1, 9)                                  # a non-weak rational object, N = 3
    o = ((Q3((1 - t * t) / (1 + t * t)), Q3(2 * t / (1 + t * t))), ONE, ONE)
    first, reply = (0, 1, 5), [(0, 0, 8), (0, 2, 3), (0, 7, 1)]
    N = 3; joint = zero(N); mix = fisher(first, o); wrong = fisher(first, o)
    for k in range(N):                            # enumerate both counts
        p, dp = outcome(first, o, k)
        mix = madd(mix, fisher(reply[k], o), p)
        wrong = madd(wrong, fisher(reply[k], o), Fr(1, 3))
        for l in range(N):
            q, dq = outcome(reply[k], o, l)
            P = p * q; dP = [a * q + p * b for a, b in zip(dp, dq)]
            for i in range(N):
                for j in range(N):
                    joint[i][j] = joint[i][j] + dP[i] * dP[j] / P
    check("two electrons, mask 2 chosen from count 1: joint Fisher matrix = p-weighted mean of one-mask matrices",
          meq(joint, mix))
    control("the same identity with equal instead of true weights", meq(joint, wrong))
    check("feedback and fixed matrices are not trivially zero", trace(joint) > 0, "trace " + dec(trace(joint)))


# ---------------------------------------------------------------- C. fixed vs random
def random_trace_upper(N):
    """Exact mean of tr F over 12-level random masks.  A dark pixel is counted at the
    largest value any mask could give it, 4 sum_j |dA_k/dphi_j|^2 = 4/N, so this is an
    upper bound.  The object drops out of a uniform mask; pixel k drops out by symmetry."""
    tot, dark, n = Q3(), 0, 0
    for m in product(range(12), repeat=N - 1):
        u = [ONE] + [root(x) for x in m]; n += 1
        S = (sum((x[0] for x in u), Q3()), sum((x[1] for x in u), Q3()))
        a2 = S[0] * S[0] + S[1] * S[1]
        if a2.sign() == 0:
            dark += 1; tot = tot + Fr(4, N); continue
        g = sum(((S[0] * x[1] - S[1] * x[0]) * (S[0] * x[1] - S[1] * x[0]) for x in u), Q3())
        tot = tot + g / a2 * Fr(4, N * N)
    return tot * N / n, dark, n


def half_range_trace_upper(N):
    """Same upper bound for masks with levels 0, 30, ..., 180 deg (the source's preferred
    range [0, pi]).  No symmetry between detector pixels is used."""
    tot, n = Q3(), 0
    for m in product(range(7), repeat=N):
        n += 1
        for k in range(N):
            u = [root(m[j] - (12 // N) * j * k) for j in range(N)]
            S = (sum((x[0] for x in u), Q3()), sum((x[1] for x in u), Q3()))
            a2 = S[0] * S[0] + S[1] * S[1]
            if a2.sign() == 0:
                tot = tot + Fr(4, N); continue
            im = [S[0] * x[1] - S[1] * x[0] for x in u]
            tot = tot + sum((y * y for y in im), Q3()) / a2 * Fr(4, N * N)
    return tot / n, n


def sqrt_bounds(x, d=10 ** 30):
    r = isqrt(x * d * d); return Fr(r, d), Fr(r + 1, d)


def cond_mean(t2):
    """Mean of cos^2(alpha) over the angle b between unit vector u and T, |T|^2 = t2,
    where alpha is the angle between u and u + T:  (3 - t^2 + |1 - t^2|)/4."""
    return (3 - t2 + abs(1 - t2)) / 4


def lemma():
    ok = True
    for t in (Fr(1, 2), Fr(9, 10), Fr(3), Fr(5, 4)):
        tot = sum(((1 + t * c) * (1 + t * c) / (1 + t * t + 2 * t * c) for c in COS12), Q3()) / 12
        # a 12-point mean replaces the Poisson mean 1/|1-t^2| by the exact factor (1+r)/(1-r), r = min(t,1/t)^12
        r = min(t, 1 / t) ** 12; d = 1 - t * t
        ok &= tot == ((1 + t * t) + 2 * d + abs(d) * (1 + r) / (1 - r)) / 4
        ok &= cond_mean(t * t) == ((1 + t * t) + 2 * d + abs(d)) / 4
    check("lemma: angular mean of cos^2(alpha) = (3 - t^2 + |1 - t^2|)/4, exact 12-point test at 4 values", ok)
    check("lemma: this mean is >= 1/2, so uniform random masks have mean tr F <= 2 for every N",
          all(cond_mean(Fr(i, 50) ** 2) >= H for i in range(301)))


def part_C():
    print("\nC. Large dose, weak object: one fixed mask against random masks")
    lemma()
    flat = {3: (ONE,) * 3, 4: (ONE,) * 4}
    best = {3: (0, 0, 8), 4: (0, 2, 0, 4)}        # (1,1,w^2) and (0, pi/3, 0, 2pi/3)
    Vfix = {}
    for N in (3, 4):
        F = fisher(best[N], flat[N]); FQ = centered(N, Fr(4, N))
        ps = [outcome(best[N], flat[N], k)[0] for k in range(N)]
        check(f"N={N}: fixed mask {tuple(30 * x for x in best[N])} deg has no dark pixel and sum p = 1",
              all(p > 0 for p in ps) and sum(ps, Q3()) == 1)
        check(f"N={N}: F <= quantum Fisher matrix (4/N)(I - J/N)", psd(madd(FQ, F, -1)))
        Vfix[N] = V(F)
        VQ = V(FQ)
        check(f"N={N}: quantum limit V = N(N-1)/4", VQ == Fr(N * (N - 1), 4), str(VQ))
        T, dark, n = random_trace_upper(N)
        lower = Q3((N - 1) ** 2) / T              # Jensen + AM-HM: V(random) >= (N-1)^2/E tr F
        check(f"N={N}: 12-level random masks, exact mean tr F <= {dec(T)} < 2", T < 2,
              f"{n} masks, {dark} dark cases counted at their maximum")
        check(f"N={N}: fixed mask beats 12-level random masks", Vfix[N] < lower,
              f"V fixed = {Vfix[N]} = {dec(Vfix[N])}, V random >= {dec(lower)}, quantum {dec(VQ)}")
    check("N=4: fixed mask beats uniform random masks (lemma: V >= (N-1)^2/2 = 9/2)", Vfix[4] < Fr(9, 2),
          f"{dec(Vfix[4])} < 4.5")
    check("N=3: the fixed mask gives exactly F = I - J/3", meq(fisher(best[3], flat[3]), centered(3)))
    # N = 3, uniform masks: F = c (I - J/3), c = 4/3 - sqrt3/pi  (derivation in challenge.md)
    slo, shi = sqrt_bounds(3)
    pi_lo, pi_hi = Fr(314159265358979, 10 ** 14), Fr(314159265358980, 10 ** 14)
    clo, chi = Fr(4, 3) - shi / pi_lo, Fr(4, 3) - slo / pi_hi
    # certified enclosure of E cos^2(alpha) for N = 3: |T| = 2 cos x, x uniform on [0, pi/2],
    # cond_mean is decreasing in |T|, hence increasing in x; x = 2 atan(y)
    n, D = 1500, 10 ** 24
    fl = lambda q: Fr(q.numerator * D // q.denominator, D)
    ce = lambda q: Fr(-((-q.numerator * D) // q.denominator), D)
    v = [cond_mean((2 * (1 - Fr(i, n) ** 2) / (1 + Fr(i, n) ** 2)) ** 2) for i in range(n + 1)]
    lo = sum((fl(v[i] * 2 / (1 + Fr(i + 1, n) ** 2) / n) for i in range(n)), Fr(0)) * 2 / pi_hi
    hi = sum((ce(v[i + 1] * 2 / (1 + Fr(i, n) ** 2) / n) for i in range(n)), Fr(0)) * 2 / pi_lo
    # c = 2 (1 - E cos^2 alpha)
    check("N=3: certified enclosure of c for uniform random masks contains 4/3 - sqrt3/pi and stays below 1",
          2 * (1 - hi) < clo < chi < 2 * (1 - lo) < 1, f"[{dec(2 * (1 - hi))}, {dec(2 * (1 - lo))}] contains {dec(clo)}")
    check("N=3: fixed mask beats uniform random masks (V = 2/c)", Vfix[3] < 2 / chi,
          f"2 < {dec(2 / chi)}; random needs {dec(1 / chi)} times the dose")
    T3, _, _ = random_trace_upper(3)
    check("N=3: closed form is close to the independent 12-level average", abs(float(T3) - 2 * float(clo)) < 0.05,
          f"{dec(T3)} vs {dec(2 * clo)}")

    Th, nh = half_range_trace_upper(4)
    check("N=4: fixed mask also beats random masks with phases limited to [0, pi], flat object", Vfix[4] < Q3(9) / Th,
          f"{nh} masks, V random >= {dec(Q3(9) / Th)}")

    # Finite weak phases: every object with entries in {-a, 0, a}, a = 2 atan(3/19) < pi/10
    t = Fr(3, 19); cs, sn = (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)
    check("object phase a = 2 atan(3/19) is inside the source's range pi/10",
          2 * (t - t ** 3 / 3 + t ** 5 / 5) < pi_lo / 10, dec(2 * (t - t ** 3 / 3 + t ** 5 / 5)) + " bounds a from above")
    lev = [(Q3(cs), Q3(-sn)), ONE, (Q3(cs), Q3(sn))]
    vals = [V(fisher(best[4], (ONE,) + tuple(o))) for o in product(lev, repeat=3)]   # global phase fixed
    mean = sum(vals, Q3()) / len(vals); worst = max(vals, key=float)
    check("N=4: for each of 27 weak objects the same fixed mask still beats uniform random masks",
          all(v is not None for v in vals) and mean < Fr(9, 2) and all(v < Fr(9, 2) for v in vals),
          f"mean {dec(mean)}, worst {dec(worst)}, random >= 4.5")
    gain_mask, gain_fb = Fr(9, 2) - mean, mean - 3
    check("N=4: share of the gain that needs no feedback exceeds the most feedback can add",
          gain_mask > gain_fb, f"mask choice >= {dec(gain_mask)}, any feedback <= {dec(gain_fb)}")

    control("a poor fixed mask (120 deg on one pixel, N=4) beats random masks",
            V(fisher((0, 0, 0, 4), flat[4])) < Fr(9, 2))
    control("the fixed N=4 mask beats the quantum limit", Vfix[4] < 3)
    control("a halved quantum matrix still bounds the fixed N=4 mask",
            psd(madd(centered(4, Fr(1, 2)), fisher(best[4], flat[4]), -1)))
    F2 = [fisher((0, x), (ONE, ONE)) for x in (1, 2, 3, 4, 5)]
    control("N=2 shows a local gain from mask choice (all masks tie there)", not all(meq(F2[0], f) for f in F2))


def main():
    print("PC-6812: does 'better than random masks' show that feedback helps?")
    part_A(); part_B(); part_C()
    print(f"\n{N_OK}/{N_ALL} checks ok")
    if N_OK != N_ALL:
        print("RESULT: NOT CONFIRMED"); return 1
    print("RESULT: CHALLENGE CONFIRMED"); return 0


if __name__ == "__main__":
    sys.exit(main())
