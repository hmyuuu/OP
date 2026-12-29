#!/usr/bin/env python3
"""Exact checks for proof.md: C_3 = (3/2) lambda_1(E_3), three-outcome measurement learning.

Python 3 standard library only.  Run:  python3 -I -B verify_all.py
Every pass/fail decision uses integers and fractions.Fraction.  Floats are only printed.
The program certifies the numbers and the finite identities that proof.md cites.
It does not replace the two limit proofs (N -> infinity) in Sections 3 and 4.
"""
import itertools
import random
import sys
from fractions import Fraction as Fr
from functools import lru_cache
from math import comb, factorial

COUNT = 0


def check(name, ok, info=""):
    global COUNT
    if not ok:
        print("FAIL", name, info)
        sys.exit(1)
    COUNT += 1
    print(f"[{COUNT:02d}] ok  {name}" + (f"  ({info})" if info else ""))


def rejects(name, wrong_claim_holds, info=""):
    check("negative control rejected: " + name, not wrong_claim_holds, info)


# ------------------------------------------------------------------ polynomials as dicts
def padd(p, q, c=1):
    r = dict(p)
    for k, v in q.items():
        r[k] = r.get(k, 0) + c * v
    return {k: v for k, v in r.items() if v}


def pmul(p, q):
    r = {}
    for a, v in p.items():
        for b, w in q.items():
            k = tuple(x + y for x, y in zip(a, b))
            r[k] = r.get(k, 0) + v * w
    return {k: v for k, v in r.items() if v}


# ---------------------------------------------------- the set E_3 in invariant coordinates
# x=|u1|^2, y=|u2|^2, z=|u3|^2, s=Re(u1 u2 u3); a key (i,j,k,l) means x^i y^j z^k s^l.
DET = {(0, 0, 0, 0): 1, (1, 0, 0, 0): -1, (0, 1, 0, 0): -1, (0, 0, 1, 0): -1, (0, 0, 0, 1): 2}


def beta(a, b):
    return Fr(factorial(a) * factorial(b), factorial(a + b + 1))


@lru_cache(None)
def mom(i, j, k, l):
    """pi^-3 times the integral of x^i y^j z^k s^l over E_3 (proof.md, Section 5.1)."""
    tot = Fr(0)
    for k2 in range(k + 1):
        for k3 in range(k - k2 + 1):
            k1 = k - k2 - k3
            m = factorial(k) // (factorial(k1) * factorial(k2) * factorial(k3)) * 2 ** k2
            for l2 in range(l + 1):
                if (k2 + l2) % 2:
                    continue
                h = (k2 + l2) // 2
                c = m * comb(l, l2) * Fr(comb(2 * h, h), 4 ** h) / (k3 + h + 1)
                p, q = k1 + l - l2 + h, k3 + h + 1
                tot += c * beta(i + p, q) * beta(j + p, q)
    return tot


def integral(p):
    return sum((v * mom(*sorted(k[:3]), k[3]) for k, v in p.items()), Fr(0))


def inner(p, q):
    return integral(pmul(p, q))


def lap(p, cross=1):
    """Laplacian: sum_i 4[d_i + x_i d_i^2 + s d_i d_s + (x_j x_k/4) d_s^2]."""
    r = {}
    for (a, b, c, l), v in p.items():
        e = (a, b, c)
        for i in range(3):
            if e[i]:
                f = list(e)
                f[i] -= 1
                k = (*f, l)
                r[k] = r.get(k, 0) + 4 * v * e[i] * (e[i] + cross * l)
            if l > 1:
                f = list(e)
                f[(i + 1) % 3] += 1
                f[(i + 2) % 3] += 1
                k = (*f, l - 2)
                r[k] = r.get(k, 0) + v * l * (l - 1)
    return {k: v for k, v in r.items() if v}


def to_u(p):
    """Expand in u1,u2,u3 and conjugates; s = (u1u2u3 + conj)/2."""
    out = {}
    for (a, b, c, l), v in p.items():
        for h in range(l + 1):
            k = (a + h, b + h, c + h, a + l - h, b + l - h, c + l - h)
            out[k] = out.get(k, 0) + Fr(v * comb(l, h), 2 ** l)
    return {k: v for k, v in out.items() if v}


def lap_u(p):
    """4 sum_i d/du_i d/dconj(u_i), the Laplacian of R^6, on expanded polynomials."""
    r = {}
    for k, v in p.items():
        for i in range(3):
            if k[i] and k[i + 3]:
                f = list(k)
                f[i] -= 1
                f[i + 3] -= 1
                f = tuple(f)
                r[f] = r.get(f, 0) + 4 * v * k[i] * k[i + 3]
    return {k: v for k, v in r.items() if v}


def sym(a, b, c, l):
    return {(*t, l): 1 for t in set(itertools.permutations((a, b, c)))}


# psi = det * sum of coefficient * symmetrised monomial; entries (a,b,c,l,coefficient)
TRIAL = [
    (0,0,0,0,1000000000000), (1,0,0,0,-1211283539588), (0,0,0,1,-260505265576), (1,1,0,0,1226087266423),
    (2,0,0,0,631703728817), (1,0,0,1,238773294256), (1,1,1,0,-1068179338362), (2,1,0,0,-548588554561),
    (3,0,0,0,-191953276632), (0,0,0,2,109300688216), (1,1,0,1,-165797040585), (2,0,0,1,-103858450460),
    (2,1,1,0,419315447602), (2,2,0,0,215981412879), (3,1,0,0,144840602304), (4,0,0,0,38799520311),
    (1,0,0,2,-65252243284), (1,1,1,1,96449610710), (2,1,0,1,58665652942), (3,0,0,1,26922320233),
    (0,0,0,3,-9798930768), (2,2,1,0,-145379812353), (3,1,1,0,-97302157074), (3,2,0,0,-50422834112),
    (4,1,0,0,-25558123139), (5,0,0,0,-5613828227), (1,1,0,2,31989783523), (2,0,0,2,20193434962),
    (2,1,1,1,-30754064140), (2,2,0,1,-17988824693), (3,1,0,1,-12359930201), (4,0,0,1,-4503269544),
    (1,0,0,3,1136964491), (2,2,2,0,42796234179), (3,2,1,0,28736417596), (3,3,0,0,10095215450),
    (4,1,1,0,14575265667), (4,2,0,0,7650992209), (5,1,0,0,3145083260), (6,0,0,0,595389889),
    (1,1,1,2,-12052878972), (2,1,0,2,-7635100402), (3,0,0,2,-3762491203), (0,0,0,4,-325587290),
    (2,2,1,1,9178451132), (3,1,1,1,5570724641), (3,2,0,1,3030936923), (4,1,0,1,1389462869),
    (5,0,0,1,423624099), (1,1,0,3,2629323243), (2,0,0,3,1708163293), (3,2,2,0,-6175335597),
    (3,3,1,0,-4140310117), (4,2,1,0,-3076826955), (4,3,0,0,-1100731367), (5,1,1,0,-1249752267),
    (5,2,0,0,-667261255), (6,1,0,0,-233712124), (7,0,0,0,-39735701), (2,1,1,2,-1247106953),
    (2,2,0,2,-314571528), (3,1,0,2,471818551), (4,0,0,2,236058016), (1,0,0,4,-1742807001),
]


def trial(coeffs, factor=DET):
    q = {}
    for a, b, c, l, v in coeffs:
        q = padd(q, sym(a, b, c, l), v)
    return pmul(factor, q)


def temple(psi, nu, ip=inner, L=lap):
    """Exact Rayleigh quotient (upper bound) and Temple lower bound."""
    lp = L(psi)
    g, k, s = ip(psi, psi), -ip(psi, lp), ip(lp, lp)
    rho = k / g
    var = s / g - rho * rho
    if not (rho < nu and var >= 0):
        return None
    return rho - var / (nu - rho), rho


# ------------------------------------------------------------- Bessel zeros, t = x^2/4
def series(t, m):
    """Enclosure of sum_k (-t)^k/(k!(k+m)!) = J_m(2 sqrt t)/t^(m/2), 0 <= t <= 9."""
    tot, term, k = Fr(0), Fr(1, factorial(m)), 0
    while True:
        tot += term
        k += 1
        term = -term * t / (k * (k + m))
        if k > 6 and abs(term) < Fr(1, 10 ** 30):   # alternating and decreasing from here
            return tot - abs(term), tot + abs(term)


def one_sign(m, lo, hi, sign):
    """Prove that the series keeps one sign on [lo,hi].  Its t-derivative is at most 1."""
    t = Fr(lo)
    hi = Fr(hi)
    while t < hi:
        a, b = series(t, m)
        v = a if sign > 0 else -b
        if v <= 0:
            return False
        step = Fr(int(v * 10 ** 6), 10 ** 6)
        if step == 0:
            return False
        t += step
    a, b = series(hi, m)
    return (a if sign > 0 else -b) > 0


# ------------------------------------------------------- small exact matrices (d=3, N=2)
def mat_mul(A, B):
    n = len(A)
    out = [[0] * n for _ in range(n)]
    for i in range(n):
        for k in range(n):
            a = A[i][k]
            if a:
                Bk, oi = B[k], out[i]
                for j in range(n):
                    if Bk[j]:
                        oi[j] += a * Bk[j]
    return out


def lin(*terms):
    n = len(terms[0][1])
    return [[sum(c * M[i][j] for c, M in terms) for j in range(n)] for i in range(n)]


def comm(A, B):
    return lin((1, mat_mul(A, B)), (-1, mat_mul(B, A)))


def op(dim, f):
    """Matrix of a map given on basis tuples: f(tuple) -> list of (tuple, coefficient)."""
    basis = list(itertools.product(range(3), repeat=dim))
    ix = {b: i for i, b in enumerate(basis)}
    M = [[0] * len(basis) for _ in basis]
    for b in basis:
        for c, v in f(b):
            M[ix[c]][ix[b]] += v
    return M


# ------------------------------------------------------------- Gelfand-Tsetlin, U(3)
def gt_ops(l):
    L = (l[0], l[1] - 1, l[2] - 2)

    def ok(t):
        p, q, r = t
        return l[0] >= p >= l[1] >= q >= l[2] and p >= r >= q

    def e12(t):
        p, q, r = t
        u = (p, q, r + 1)
        return {u: -Fr((r - p) * (r - q + 1))} if ok(u) else {}

    def e21(t):
        u = (t[0], t[1], t[2] - 1)
        return {u: Fr(1)} if ok(u) else {}

    def e23(t):
        p, q, r = t
        a, b, o = p, q - 1, {}
        for u, x, y in (((p + 1, q, r), a, b), ((p, q + 1, r), b, a)):
            if ok(u):
                o[u] = -Fr((x - L[0]) * (x - L[1]) * (x - L[2]), x - y)
        return o

    def e32(t):
        p, q, r = t
        a, b, o = p, q - 1, {}
        for u, x, y in (((p - 1, q, r), a, b), ((p, q - 1, r), b, a)):
            if ok(u):
                o[u] = Fr(x - r, x - y)
        return o

    def lift(f):
        def g(v):
            o = {}
            for t, c in v.items():
                for u, d in f(t).items():
                    o[u] = o.get(u, 0) + c * d
            return {k: x for k, x in o.items() if x}
        return g

    E = {(1, 2): lift(e12), (2, 1): lift(e21), (2, 3): lift(e23), (3, 2): lift(e32)}
    E[1, 3] = lambda v: padd(E[1, 2](E[2, 3](v)), E[2, 3](E[1, 2](v)), -1)
    E[3, 1] = lambda v: padd(E[3, 2](E[2, 1](v)), E[2, 1](E[3, 2](v)), -1)
    E[1, 1] = lambda v: {t: c * t[2] for t, c in v.items() if t[2]}
    E[2, 2] = lambda v: {t: c * (t[0] + t[1] - t[2]) for t, c in v.items() if t[0] + t[1] - t[2]}
    E[3, 3] = lambda v: {t: c * (sum(l) - t[0] - t[1]) for t, c in v.items() if sum(l) - t[0] - t[1]}
    return E


def patterns(l, mu=None):
    return [(p, q, r) for p in range(l[1], l[0] + 1) for q in range(l[2], l[1] + 1)
            for r in range(q, p + 1) if mu is None or (r == mu[0] and p + q == mu[0] + mu[1])]


def shapes(n):
    return [(a, b, n - a - b) for a in range(n + 1) for b in range(min(a, n - a) + 1) if n - a - b <= b]


def dimension(l):
    return (l[0] - l[1] + 1) * (l[1] - l[2] + 1) * (l[0] - l[2] + 2) // 2


def tau(n, mu, word):
    """sum over shapes of d_lambda * trace over weight mu of E-word (operators unscaled)."""
    tot = Fr(0)
    for l in shapes(n):
        E = gt_ops(l)
        for t in patterns(l, mu):
            v = {t: Fr(1)}
            for ab in reversed(word):
                v = E[ab](v)
            tot += dimension(l) * v.get(t, 0)
    return tot


# ------------------------------------------------------------------- candidate screen
def screen(low, high, jj, pp):
    """jj, pp: rational enclosures of j_0^2 and pi^2.  Known bracket [4 j0^2/3, 14 pi^2/3]."""
    if low > high:
        return False, "lower above upper"
    if high < Fr(4, 3) * jj[0]:
        return False, "contradicts the known lower end"
    if low > Fr(14, 3) * pp[1]:
        return False, "contradicts the known upper end"
    if low <= Fr(4, 3) * jj[1] and high >= Fr(14, 3) * pp[0]:
        return False, "no improvement"
    return True, "consistent and improving"


def main():
    rng = random.Random(80)
    print("A. Laplacian and integrals on E_3 (Section 5.1)")
    P = [sym(*k) for k in ((1, 0, 0, 0), (0, 0, 0, 1), (2, 1, 0, 1), (1, 1, 1, 2), (3, 0, 0, 3))]
    check("Laplacian in (x,y,z,s) equals 4 sum d_u d_ubar in R^6", all(to_u(lap(p)) == lap_u(to_u(p)) for p in P))
    rejects("Laplacian without the mixed term s d_i d_s", all(to_u(lap(p, 0)) == lap_u(to_u(p)) for p in P))
    check("volume of E_3 is pi^3/4", mom(0, 0, 0, 0) == Fr(1, 4))
    ok, q = True, {(0, 0, 0, 0): 1}
    for k in range(7):
        ok &= integral(q) == Fr(1, (k + 1) * (k + 2) ** 2)
        q = pmul(q, DET)
    check("integrals of det^k equal pi^3/((k+1)(k+2)^2), k=0..6", ok)
    check("moments are symmetric in x,y,z although the formula treats z differently",
          all(len({mom(*t, l) for t in itertools.permutations((a, b, c))}) == 1
              for a in range(4) for b in range(a + 1) for c in range(b + 1) for l in range(4)))
    ok = True
    for _ in range(12):
        f, g = ({(*[rng.randrange(3) for _ in range(3)], rng.randrange(3)): rng.randrange(1, 9) for _ in range(4)}
                for _ in range(2))
        f, g = pmul(DET, f), pmul(DET, g)
        L = lambda a, b: sum((v * mom(*k) for k, v in pmul(a, b).items()), Fr(0))
        ok &= L(f, lap(g)) == L(lap(f), g)
    check("Green identity for functions that vanish on the boundary, 12 exact cases", ok)
    one, x = {(0, 0, 0, 0): 1}, sym(1, 0, 0, 0)
    rejects("Green identity without the boundary factor det", inner(one, lap(x)) == inner(lap(one), x))

    print("B. Bessel zeros (Section 5.3), t = j^2/4")
    t1, t2 = Fr(1445, 1000), Fr(76, 10)
    check("J_0 > 0 for t in [0,1.445], J_0 < 0 for t in [1.447,7.6]",
          one_sign(0, 0, t1, 1) and one_sign(0, Fr(1447, 1000), t2, -1))
    check("dJ_0/dt < 0 on [1.445,1.447], so exactly one zero there", one_sign(1, t1, Fr(1447, 1000), 1))
    check("J_1 > 0 for t in (0,3.6]", one_sign(1, 0, Fr(36, 10), 1))
    rejects("J_0 has no zero below t = 7.7", one_sign(0, Fr(1447, 1000), Fr(77, 10), -1))
    a, b = t1, Fr(1447, 1000)
    while b - a > Fr(1, 10 ** 16):
        c = Fr(int((a + b) / 2 * 10 ** 20), 10 ** 20)
        lo, hi = series(c, 0)
        if lo > 0:
            a = c
        elif hi < 0:
            b = c
        else:
            break
    jj = (4 * a, 4 * b)
    check("enclosure of j_0^2", Fr("5.78318596294") < jj[0] < jj[1] < Fr("5.78318596295"), f"{float(jj[0]):.12f}")
    nu = 4 * (2 * t1 + t2)
    check("second symmetric level of the polydisc is above 41.96", nu == Fr("41.96") and 3 * 4 * Fr(36, 10) > nu)

    print("C. Certified value (Section 5)")
    psi = trial(TRIAL)
    low, up = temple(psi, nu)
    check("Rayleigh and Temple bounds for lambda_1(E_3)",
          Fr("26.53541726749") < low < up < Fr("26.53541726753"), f"[{float(low):.13f}, {float(up):.13f}]")
    LOW, UP = Fr("39.80312590124"), Fr("39.80312590129")
    check("39.80312590124 < C_3 < 39.80312590129", LOW < Fr(3, 2) * low and Fr(3, 2) * up < UP)
    r0 = temple(DET, nu)
    check("simplest trial function det gives lambda_1 <= 32, C_3 <= 48", r0[1] == 32)
    bad = [list(c) for c in TRIAL]
    bad[1][4] = -bad[1][4]
    rejects("trial function with one flipped sign reaches the same bracket",
            (lambda t: t is not None and t[1] * Fr(3, 2) < UP and t[0] * Fr(3, 2) > LOW)(temple(trial(bad), nu)))
    rejects("claim C_3 <= 39.8031", Fr(3, 2) * low <= Fr("39.8031"))
    rejects("claim C_3 >= 39.8032", Fr(3, 2) * up >= Fr("39.8032"))
    g = trial(TRIAL, {(0, 0, 0, 0): 1})
    rejects("trial function without det is admissible (its boundary form must be symmetric)",
            inner(g, lap(DET)) == inner(lap(g), DET))

    print("D. Same formula for two outcomes: C_2 = lambda_1(unit disc) = j_0^2")
    q, c, s, T = {}, Fr(1), Fr(0), Fr(14457964907, 10 ** 10)
    for k in range(13):
        s += c
        q[(k,)] = Fr(round(s * 10 ** 15), 10 ** 15)
        c = -c * T / (k + 1) ** 2
    f = pmul({(0,): 1, (1,): -1}, q)
    disc_ip = lambda a, b: sum((v * Fr(1, k[0] + 1) for k, v in pmul(a, b).items()), Fr(0))
    disc_lap = lambda p: {(k[0] - 1,): 4 * k[0] ** 2 * v for k, v in p.items() if k[0]}
    d2 = temple(f, 4 * t2, disc_ip, disc_lap)
    check("exact Rayleigh-Temple bracket on the disc contains j_0^2 (width < 1e-9)",
          d2[0] < jj[1] and jj[0] < d2[1] and d2[1] - d2[0] < Fr(1, 10 ** 9), f"[{float(d2[0]):.11f}, {float(d2[1]):.11f}]")

    print("E. Lower-bound algebra (Section 3), exact 27x27 matrices, N=2")
    N = 2
    R3 = range(3)
    delta = lambda a, b: int(a == b)
    one = op(3, lambda t: [(t, 1)])
    swap = op(3, lambda t: [((t[0], t[2], t[1]), 1)])
    K1 = op(3, lambda t: [((a, a, t[2]), 1) for a in R3] if t[0] == t[1] else [])
    K2 = op(3, lambda t: [((a, t[1], a), 1) for a in R3] if t[0] == t[2] else [])
    gens = [one, swap, K1, K2, mat_mul(K1, swap), mat_mul(swap, K1)]
    Q = [lin(*((rng.randrange(-4, 5), G) for G in gens)) for _ in range(2)]
    Q.append(lin((1, one), (-1, Q[0]), (-1, Q[1])))
    Eq = lambda a, b: op(3, lambda t: [((a, t[1], t[2]), 1)] if t[0] == b else [])
    # N*P_ab = sum_k E_ba on the memory
    NP = lambda a, b: op(3, lambda t: [((t[0], b, t[2]), 1)] * delta(t[1], a) + [((t[0], t[1], b), 1)] * delta(t[2], a))
    npm = lambda a, b: op(2, lambda t: [((b, t[1]), 1)] * delta(t[0], a) + [((t[0], b), 1)] * delta(t[1], a))
    zero = [[0] * 27 for _ in range(27)]
    pairs = list(itertools.product(R3, R3))
    check("covariance [E_ab - N P_ab, Q_i] = 0", all(comm(lin((1, Eq(a, b)), (-1, NP(a, b))), Q[i]) == zero
                                                       for a, b in pairs for i in R3))
    rejects("covariance with the wrong sign of the memory generator",
            all(comm(lin((1, Eq(a, b)), (1, NP(a, b))), Q[0]) == zero for a, b in pairs))
    blk = lambda M, k, l: [row[9 * l:9 * l + 9] for row in M[9 * k:9 * k + 9]]
    ok = bad = True
    for i, j in pairs:
        if i == j:
            continue
        B = blk(Q[i], i, j)
        for a, b in pairs:
            left = comm(npm(a, b), B)
            t1_, t2_ = blk(Q[i], b, j), blk(Q[i], i, a)
            ok &= left == lin((delta(i, a), t1_), (-delta(b, j), t2_))
            bad &= left == lin((-delta(i, a), t1_), (delta(b, j), t2_))
    check("N[P_ab, <i|Q_i|j>] = d_ia <b|Q_i|j> - d_bj <i|Q_i|a>", ok)
    rejects("the same commutator with the opposite sign", bad)
    check("<j|Q_j|i> = -<j|Q_i|i> - <j|Q_k|i>", all(
        lin((1, blk(Q[j], j, i)), (1, blk(Q[i], j, i)), (1, blk(Q[3 - i - j], j, i))) == [[0] * 9 for _ in range(9)]
        for i, j in pairs if i != j))
    ok = bad = True
    for _ in range(50):     # one complex coordinate; gp, gq = d_p g, d_pbar g ; gpq = mixed derivative
        g0, gx, gy, L0 = Fr(rng.randrange(1, 9)), Fr(rng.randrange(-9, 9)), Fr(rng.randrange(-9, 9)), Fr(rng.randrange(-9, 9))
        n2 = (gx * gx + gy * gy)
        divV = L0 / (2 * g0) - n2 / (2 * g0 * g0)             # V = grad g / (2g)
        ok &= -divV - 2 * n2 / (4 * g0 * g0) == -L0 / (2 * g0)
        bad &= -divV - n2 / (4 * g0 * g0) == -L0 / (2 * g0)
    check("-div V - 2|V|^2 = -Lap g/(2g) for V = grad g/(2g), 50 exact cases", ok)
    rejects("the same identity with |V|^2 instead of 2|V|^2", bad)

    print("F. Weight-space traces (Section 4.2), exact Gelfand-Tsetlin representation")
    ok = True
    for l in ((3, 1, 0), (4, 2, 1), (2, 2, 0)):
        E = gt_ops(l)
        ok &= len(patterns(l)) == dimension(l)
        for (a, b), (c, d) in itertools.product(pairs, pairs):
            a1, b1, c1, d1 = a + 1, b + 1, c + 1, d + 1
            for t in patterns(l):
                v = {t: Fr(1)}
                r = padd(E[a1, b1](E[c1, d1](v)), E[c1, d1](E[a1, b1](v)), -1)
                want = {}
                if b == c:
                    want = padd(want, E[a1, d1](v))
                if a == d:
                    want = padd(want, E[c1, b1](v), -1)
                ok &= r == want
    check("the matrices satisfy [E_ab,E_cd] = d_bc E_ad - d_ad E_cb", ok)
    q = [(2, 3), (3, 2)]
    ok = all(tau(8, (m1, m2, 8 - m1 - m2), [(1, 2), (2, 1)] + q)
             == tau(8, (m1 - 1, m2 + 1, 8 - m1 - m2), [(2, 1)] + q + [(1, 2)])
             for m1 in range(1, 5) for m2 in range(0, 4))
    check("weight-shift identity tau_mu(T12 T21 q) = tau_mu'(T21 q T12)", ok)
    check("dim V_lambda[mu] <= n+1 for n=9, all weights", all(
        len(patterns(l, (m1, m2))) <= 10 for l in shapes(9) for m1 in range(10) for m2 in range(10 - m1)))
    ratio, word = {}, [(1, 2), (2, 1), (2, 3), (3, 2), (1, 3), (3, 1)]
    for n in (6, 12, 24, 48):
        mu = (n // 3,) * 3
        z = tau(n, mu, [])
        ratio[n] = (tau(n, mu, word[:2]) / z / n ** 2, tau(n, mu, word) / z / n ** 6)
    lim2, lim6 = mom(1, 0, 0, 0) / mom(0, 0, 0, 0) / 9, mom(1, 1, 1, 0) / mom(0, 0, 0, 0) / 9 ** 3
    check("<T12 T21> at n = 6,12,24,48 is the flat average 1/27 plus exactly 1/(3n)",
          lim2 == Fr(1, 27) and all(ratio[n][0] == lim2 + Fr(1, 3 * n) for n in ratio))
    err = [ratio[n][1] / lim6 - 1 for n in (6, 12, 24, 48)]
    check("sixth-order word tends to the flat average: error falls with n",
          all(0 < y < Fr(7, 10) * x for x, y in zip(err, err[1:])), ", ".join(f"{float(e):.3f}" for e in err))
    rejects("limit measure is det * Lebesgue instead of Lebesgue",
            abs(ratio[48][0] - integral(pmul(DET, {(1, 0, 0, 0): 1})) / integral(DET) / 9)
            <= abs(ratio[48][0] - lim2))

    print("G. Constants of the adaptive scheme (Section 4.4)")
    check("Chernoff rate q = (4 p (1-p))^(1/2) at p=1/8: q^6 = (7/16)^3 <= 1/8", (4 * Fr(1, 8) * Fr(7, 8)) ** 3 <= Fr(1, 8))
    tail = lambda r: sum(comb(r, k) * Fr(1, 8) ** k * Fr(7, 8) ** (r - k) for k in range((r + 1) // 2, r + 1))
    check("exact binomial tail obeys q^r for r=1..40", all(tail(r) ** 2 <= Fr(7, 16) ** r for r in range(1, 41)))
    check("uses of all stages <= 2^K n_0 (2r+12)", all(
        sum(2 ** k * (r + 6 * (K - k)) for k in range(K + 1)) <= 2 ** K * (2 * r + 12) for K in range(12) for r in range(1, 30)))
    rejects("constant repetitions r at every stage give a failure cost below q^r (needs growth)",
            sum(4 ** (K - k) for K in (6,) for k in range(K + 1)) <= 2)
    check("prefactors: (2/d)(1/4) d^2 = d/2 for d=2..6; d=3 gives 3/2", all(
        Fr(2, d) * Fr(1, 4) * d * d == Fr(d, 2) for d in range(2, 7)))

    print("H. Consistency with the known bracket and more negative controls")
    pp = (Fr("3.14159265358") ** 2, Fr("3.14159265360") ** 2)
    good = screen(LOW, UP, jj, pp)
    check("the bracket for C_3 passes the screen", good[0], good[1])
    check("both ends of the known bracket are improved", LOW > Fr(4, 3) * jj[1] and UP < Fr(14, 3) * pp[0])
    check("pairwise disc bound: lambda_1(E_3) > 3 j_0^2, so C_3 > 9 j_0^2/2", low > 3 * jj[1])
    for name, lo, hi in (("lower above upper", "40", "39"), ("bracket below 4 j_0^2/3", "5", "7"),
                         ("bracket above 14 pi^2/3", "47", "50"), ("no improvement", "7", "47")):
        rejects(name, screen(Fr(lo), Fr(hi), jj, pp)[0], screen(Fr(lo), Fr(hi), jj, pp)[1])
    rejects("C_3 = 14 pi^2/3 (port-based teleportation is optimal)", Fr(14, 3) * pp[0] <= UP)
    rejects("C_3 = 4 j_0^2/3 (pair reduction is tight)", Fr(4, 3) * jj[1] >= LOW)
    rejects("C_3 = (3/2) * 3 j_0^2 (det constraint ignored)", Fr(9, 2) * jj[1] >= LOW)
    print(f"\nAll {COUNT} checks passed.")
    print("C_3 = (3/2) lambda_1(E_3), certified: 39.80312590124 < C_3 < 39.80312590129")


if __name__ == "__main__":
    main()
