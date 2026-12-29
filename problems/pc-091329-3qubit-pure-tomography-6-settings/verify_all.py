#!/usr/bin/env python3
"""Exact checks for proof.md (OP-0069, partial result: N(3) >= 6 and N(n) >= n+3 for n >= 2).

Standard library only.  Run:  python3 -I -B verify_all.py
Floating point is used only to PROPOSE certificates. Every accepted fact is checked with
fractions.Fraction or int.  Exit code 0 means that all checks passed.

What is NOT checked by computer: the analytic parts of the proof (lift argument in Lemma 2,
openness/perturbation step, the averaging argument for arbitrary real angles).  They are proved
by hand in proof.md.  The program tests each of their ingredients on exact instances and grids.
"""
import itertools
import math
import random
import sys
from fractions import Fraction as Fr

PASSED = FAILED = 0


def check(name, ok):
    global PASSED, FAILED
    ok = bool(ok)
    PASSED += ok
    FAILED += not ok
    print(("PASS  " if ok else "FAIL  ") + name)


# ---------------------------------------------------------------- exact complex numbers (re, im)
def cm(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def cinv(a):
    d = a[0] * a[0] + a[1] * a[1]
    return (a[0] / d, -a[1] / d)


def kron(A, B):
    return [[cm(x, y) for x in r for y in q] for r in A for q in B]


def tr_prod(A, B):
    re = im = 0
    for i, r in enumerate(A):
        for j, x in enumerate(r):
            t = cm(x, B[j][i])
            re += t[0]
            im += t[1]
    return (re, im)


def crank(A):
    M = [[(Fr(x[0]), Fr(x[1])) for x in r] for r in A]
    rk = 0
    for c in range(len(M[0])):
        p = next((i for i in range(rk, len(M)) if M[i][c] != (0, 0)), None)
        if p is None:
            continue
        M[rk], M[p] = M[p], M[rk]
        inv = cinv(M[rk][c])
        for i in range(rk + 1, len(M)):
            if M[i][c] != (0, 0):
                f = cm(M[i][c], inv)
                M[i] = [(x[0] - t[0], x[1] - t[1]) for x, t in ((x, cm(f, y)) for x, y in zip(M[i], M[rk]))]
        rk += 1
    return rk


# ---------------------------------------------------------------- exact real 3-vectors
def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def frame(rng, m=4):
    """Random rational rotation: returns orthonormal rational x, y, n with x cross y = n."""
    while True:
        a, b, c, d = (rng.randint(-m, m) for _ in range(4))
        s = a * a + b * b + c * c + d * d
        if s and sum(v != 0 for v in (a, b, c, d)) >= 2:
            break
    R = [[a * a + b * b - c * c - d * d, 2 * (b * c - a * d), 2 * (b * d + a * c)],
         [2 * (b * c + a * d), a * a - b * b + c * c - d * d, 2 * (c * d - a * b)],
         [2 * (b * d - a * c), 2 * (c * d + a * b), a * a - b * b - c * c + d * d]]
    return tuple(tuple(Fr(R[i][j], s) for i in range(3)) for j in range(3))


def sigma(v):
    """v.sigma for a real vector v."""
    x, y, z = v
    return [[(z, 0), (x, -y)], [(x, y), (-z, 0)]]


ID2 = [[(1, 0), (0, 0)], [(0, 0), (1, 0)]]


def ghz_Q(frames):
    """Q = (M + M^dagger)/2 with M = tensor of w_j.sigma, w_j = x_j + i y_j."""
    M = [[(Fr(1), Fr(0))]]
    for x, y, n in frames:
        X, Y = sigma(x), sigma(y)
        W = [[(p[0] - q[1], p[1] + q[0]) for p, q in zip(r, s)] for r, s in zip(X, Y)]
        M = kron(M, W)
    d = len(M)
    return [[((M[i][j][0] + M[j][i][0]) / 2, (M[i][j][1] - M[j][i][1]) / 2) for j in range(d)] for i in range(d)]


def observable(setting, J):
    M = [[(Fr(1), Fr(0))]]
    for q, a in enumerate(setting):
        M = kron(M, sigma(a) if q in J else ID2)
    return M


def is_ambiguous(settings, Q):
    """The criterion of the problem statement: Q nonzero traceless Hermitian of rank 2 with zero data."""
    d = len(Q)
    n = len(settings[0])
    if any(Q[i][j] != (Q[j][i][0], -Q[j][i][1]) for i in range(d) for j in range(d)):
        return False
    if sum(Q[i][i][0] for i in range(d)) != 0 or crank(Q) != 2:
        return False
    return all(tr_prod(Q, observable(s, J)) == (0, 0)
               for s in settings for r in range(1, n + 1) for J in itertools.combinations(range(n), r))


def amp(a, f, conj=False):
    """a.w with w = x + i y (or its conjugate, which is the frame of the reversed axis)."""
    return (dot(a, f[0]), -dot(a, f[1]) if conj else dot(a, f[1]))


def cprod(zs):
    r = (Fr(1), Fr(0))
    for z in zs:
        r = cm(r, z)
    return r


# ---------------------------------------------------------------- 1. GHZ-type matrices
def section1(rng):
    ok = True
    for n in (2, 3):
        for _ in range(3):
            fr = [frame(rng) for _ in range(n)]
            Q = ghz_Q(fr)
            s = [tuple(rng.randint(-3, 3) for _ in range(3)) for _ in range(n)]
            ok &= crank(Q) == 2 and sum(Q[i][i][0] for i in range(2 ** n)) == 0
            for r in range(1, n + 1):
                for J in itertools.combinations(range(n), r):
                    want = 2 ** n * cprod(amp(a, f) for a, f in zip(s, fr))[0] if r == n else 0
                    ok &= tr_prod(Q, observable(s, J)) == (want, 0)
    check("Lemma 1: Q is rank 2 and traceless; only the full correlation survives, = 2^n Re prod a_j.w_j", ok)

    def planted(K, shared):
        """K settings that fail by construction: the first 1+shared are killed by n_1, the next by n_2."""
        fr = [frame(rng) for _ in range(3)]
        S = []
        while len(S) < K:
            a, b, c = (tuple(Fr(rng.randint(-4, 4)) for _ in range(3)) for _ in range(3))
            k = len(S)
            if k <= shared:
                a = fr[0][2]
            elif k == shared + 1:
                b = fr[1][2]
            else:
                p = cm(amp(a, fr[0]), amp(b, fr[1]))
                v = tuple(p[0] * x - p[1] * y for x, y in zip(fr[2][0], fr[2][1]))
                c = cross(v, c)
            if any(a) and any(b) and any(c):
                S.append((a, b, c))
        return S, ghz_Q(fr)
    ok = ctrl = True
    for K, sh in ((5, 0), (5, 0), (6, 1), (6, 1), (7, 2)):
        S, Q = planted(K, sh)
        ok &= is_ambiguous(S, Q)
        S[-1] = (S[-1][0], S[-1][1], tuple(x + e for x, e in zip(S[-1][2], (1, 2, -1))))
        ctrl &= not is_ambiguous(S, Q)
    check("Mechanism: planted sets of 5, 6 (two shared axes), 7 (three shared axes) have an exact ambiguous Q", ok)
    check("control: the same Q is rejected after one axis is changed", ctrl)


# ---------------------------------------------------------------- 2. pairs of quadratic forms
GRID = [r for r in itertools.product(range(-5, 6), repeat=3)
        if any(r) and next(x for x in r if x) > 0 and math.gcd(*r) == 1]


def posdef(M):
    a = M[0][0]
    if len(M) == 2:
        return a > 0 and a * M[1][1] - M[0][1] ** 2 > 0
    b = a * M[1][1] - M[0][1] ** 2
    det = (M[0][0] * (M[1][1] * M[2][2] - M[1][2] ** 2) - M[0][1] * (M[0][1] * M[2][2] - M[1][2] * M[0][2])
           + M[0][2] * (M[0][1] * M[1][2] - M[1][1] * M[0][2]))
    return a > 0 and b > 0 and det > 0


def comb(D, t):
    return [[t[0] * z[0] - t[1] * z[1] for z in r] for r in D]      # Re((t0 + i t1) D)


def value(D, r):
    n = len(r)
    return tuple(sum(r[i] * r[j] * D[i][j][k] for i in range(n) for j in range(n)) for k in (0, 1))


def zero_cert_ok(D, cert):
    """cert = [(weight, r), ...], weights > 0, r != 0 and sum weight * r^T D r = 0 exactly.
    Then no form Re(e^{it}D) is positive definite."""
    return (len(cert) > 0 and all(l > 0 and any(r) for l, r in cert)
            and all(sum(l * value(D, r)[k] for l, r in cert) == 0 for k in (0, 1)))


def decide(D, grid):
    """('zero', cert) or ('definite', t) with exact certificates, or None."""
    fD = [[(float(z[0]), float(z[1])) for z in r] for r in D]
    n = len(D)
    # equilibrate (congruence by a diagonal matrix changes nothing in the statement)
    sc = [math.hypot(*fD[i][i]) ** -.5 for i in range(n)]
    sc = [Fr(max(1, round(s * 64)), 64) for s in sc]
    E = [[(D[i][j][0] * sc[i] * sc[j], D[i][j][1] * sc[i] * sc[j]) for j in range(n)] for i in range(n)]
    fE = [[(float(z[0]), float(z[1])) for z in r] for r in E]
    vs = sorted((math.atan2(*reversed(value(fE, r))) % (2 * math.pi), r) for r in grid)
    m = len(vs)
    gap, at = max((vs[i + 1][0] - vs[i][0] if i + 1 < m else vs[0][0] + 2 * math.pi - vs[i][0], i) for i in range(m))
    if gap > math.pi:
        mid = vs[at][0] + gap / 2 + math.pi
        for off in (0, .02, -.02, .1, -.1, .3, -.3):
            t = (Fr(round(1000 * math.cos(mid + off))), -Fr(round(1000 * math.sin(mid + off))))
            if posdef(comb(D, t)):
                return "definite", t
        return None
    for i in range(0, m, max(1, m // 40)):
        a = vs[i][0]
        lo = max(((v - a) % (2 * math.pi), r) for v, r in vs if (v - a) % (2 * math.pi) < math.pi)
        hi = min((((v - a) % (2 * math.pi), r) for v, r in vs if (v - a) % (2 * math.pi) > math.pi), default=None)
        if hi is None or hi[0] - lo[0] >= math.pi:
            continue
        rs = [vs[i][1], lo[1], hi[1]]
        p = [value(E, r) for r in rs]
        det = lambda u, v: u[0] * v[1] - u[1] * v[0]
        lam = [det(p[1], p[2]), det(p[2], p[0]), det(p[0], p[1])]
        if all(x < 0 for x in lam):
            lam = [-x for x in lam]
        if any(x <= 0 for x in lam):
            continue
        cert = [(l, tuple(x * s for x, s in zip(r, sc))) for l, r in zip(lam, rs)]
        if zero_cert_ok(D, cert):
            return "zero", cert
    return None


def reduced_form(S, F, free, killers, sign):
    """killers: list of (qubit, setting) for the two fixed qubits. Remaining three settings -> (D, c, axes)."""
    axes, cs, rest = [], [], []
    dead = set()
    for q, i in killers:
        n = F[i][q][2]
        dead |= {k for k in range(len(S)) if S[k][q] == n or S[k][q] == tuple(-x for x in n)}
    rest = [k for k in range(len(S)) if k not in dead]
    if len(rest) != 3:
        return None
    for k in rest:
        cs.append(cprod(amp(S[k][q], F[i][q], conj=(sign and h == 1)) for h, (q, i) in enumerate(killers)))
        axes.append(S[k][free])
    vol = dot(axes[0], cross(axes[1], axes[2]))
    if vol == 0 or any(c == (0, 0) for c in cs):
        return None
    dual = [tuple(x / vol for x in cross(axes[(h + 1) % 3], axes[(h + 2) % 3])) for h in range(3)]
    ci = [cinv(c) for c in cs]
    D = [[tuple(dot(dual[h], dual[g]) * z for z in cm(ci[h], ci[g])) for g in range(3)] for h in range(3)]
    return D, cs, dual


def block_bound(cs, dual):
    """Lemma 3: a definite form forces sin^2(arg c_l - arg c_m) < sin^2(u_k) for all pairs (exact)."""
    for l, m in ((0, 1), (0, 2), (1, 2)):
        a, b = cs[l], cs[m]
        im = a[1] * b[0] - a[0] * b[1]
        s1 = im * im / ((a[0] ** 2 + a[1] ** 2) * (b[0] ** 2 + b[1] ** 2))
        g = dot(dual[l], dual[m])
        s2 = 1 - g * g / (dot(dual[l], dual[l]) * dot(dual[m], dual[m]))
        if not s1 < s2:
            return False
    return True


def random_set(rng, K, shared_qubit=None, copies=1):
    while True:
        F = [[frame(rng) for _ in range(3)] for _ in range(K)]
        if shared_qubit is not None:
            for c in range(1, copies):
                F[c][shared_qubit] = F[0][shared_qubit]
        S = [tuple(f[2] for f in r) for r in F]
        good = True
        for q in range(3):
            for i, j in itertools.combinations(range(K), 2):
                par = not any(cross(S[i][q], S[j][q]))
                if par != (q == shared_qubit and j < copies):
                    good = False
        if good:
            return S, F


def section2(rng):
    # Lemma 2 needs three variables: x^2 - y^2 and 2xy have no common zero and no definite combination.
    D2 = [[(Fr(1), Fr(0)), (Fr(0), Fr(1))], [(Fr(0), Fr(1)), (Fr(-1), Fr(0))]]
    nozero = all(value(D2, r) != (0, 0) for r in itertools.product(range(-9, 10), repeat=2) if any(r))
    check("control: Lemma 2 is false for 2 variables (x^2-y^2, 2xy: no common zero, exact non-definiteness)",
          nozero and zero_cert_ok(D2, [(1, (1, 0)), (1, (0, 1))]))

    tot = {"zero": 0, "definite": 0, None: 0, "skip": 0}
    solved, bound = [], True
    for _ in range(12):
        S, F = random_set(rng, 5)
        z = 0
        for free in range(3):
            p, q = (free + 1) % 3, (free + 2) % 3
            for i, j in itertools.permutations(range(5), 2):
                for sg in (False, True):
                    rf = reduced_form(S, F, free, [(p, i), (q, j)], sg)
                    if rf is None:
                        tot["skip"] += 1
                        continue
                    res = decide(rf[0], GRID)
                    kind = res[0] if res else None
                    tot[kind] += 1
                    z += kind == "zero"
                    if kind == "definite":
                        bound &= posdef(comb(rf[0], res[1])) and block_bound(rf[1], rf[2])
        solved.append(z)
    print(f"      5 settings, 12 random rational sets x 120 choices: zero {tot['zero']}, definite {tot['definite']}, "
          f"undecided {tot[None]}, degenerate {tot['skip']}; zero choices per set: min {min(solved)}")
    check("Theorem 1, n=3: every random set of 5 has an exactly certified failing choice", min(solved) > 0)
    check("Lemma 3: every exactly definite form obeys sin^2(phase difference) < sin^2(u) for all pairs", bound and tot["definite"] > 50)

    for K, copies in ((6, 2), (7, 3)):
        solved, bound, nd = [], True, 0
        for t in range(12):
            sq = t % 3
            S, F = random_set(rng, K, sq, copies)
            z = 0
            for q, free in ((x, y) for x in range(3) for y in range(3) if len({x, y, sq}) == 3):
                for j in range(copies, K):
                    for sg in (False, True):
                        rf = reduced_form(S, F, free, [(sq, 0), (q, j)], sg)
                        res = decide(rf[0], GRID) if rf else None
                        if res and res[0] == "zero":
                            z += 1
                        elif res:
                            nd += 1
                            bound &= block_bound(rf[1], rf[2])
            solved.append(z)
        print(f"      {K} settings with {copies} equal axes on one qubit: failing choices per set (of 16): {solved}; definite {nd}")
        check(f"Theorem 2: every random set of {K} with {copies} shared axes has an exactly certified failing choice",
              min(solved) > 0 and bound)

    # controls for the certificate checkers
    I3 = [[(Fr(int(i == j)), Fr(0)) for j in range(3)] for i in range(3)]
    r = decide(I3, GRID)
    check("control: equal phases (D = identity) give 'definite'; a forged zero certificate is rejected",
          r is not None and r[0] == "definite" and not zero_cert_ok(I3, [(1, (1, 0, 0)), (1, (0, 1, 0))])
          and not zero_cert_ok(I3, [(0, (1, 0, 0))]) and not zero_cert_ok(I3, [(1, (0, 0, 0))]))
    W = [[(Fr(0), Fr(0))] * 3 for _ in range(3)]
    W[0][0], W[1][1], W[2][2] = (Fr(1), Fr(0)), (Fr(-1, 2), Fr(7, 8)), (Fr(-1, 2), Fr(-7, 8))
    r = decide(W, GRID)
    check("control: phases 0, 120, 240 degrees (approx.) give 'zero' and block_bound rejects them",
          r is not None and r[0] == "zero"
          and not block_bound([(Fr(1), Fr(0)), (Fr(1), Fr(1)), (Fr(1), Fr(-1))], [(1, 0, 0), (1, 1, 0), (0, 0, 1)]))


# ---------------------------------------------------------------- 3. angle inequalities on exact grids
def fold(t, M):
    """Angle t*pi/M folded to [0, pi/2], in units pi/M.  |sin| is strictly increasing in the result."""
    t %= M
    return min(t, M - t)


def section3():
    M = 36
    H = range(M // 2 + 1)
    cond = lambda u, v, w: fold(u + v, M) < w and fold(u - v, M) < w
    sat = [(a, b, c) for a in H for b in H for c in H if cond(a, b, c) and cond(a, c, b)]
    check(f"Lemma 4 (n=3): the two sign-pairs of inequalities force u1+u2+u3 > pi (all {len(H)**3} grid points, step 5 deg)",
          sat and all(a + b + c > M for a, b, c in sat))
    check("control: with only one of the two inequality pairs the conclusion fails",
          any(cond(a, b, c) and a + b + c <= M for a in H for b in H for c in H))
    check("control: one pair {l,m} alone is satisfiable (all u = pi/2), so the averaging step is needed",
          (M // 2,) * 3 in sat)

    ok = True
    for m, MM in ((3, 36), (4, 36), (5, 16), (6, 12)):
        best = max(sum(fold(a - b, MM) for a, b in itertools.combinations((0,) + p, 2))
                   for p in itertools.combinations_with_replacement(range(MM), m - 1))
        want = Fr(MM * m * m, 8) if m % 2 == 0 else Fr(MM * (m * m - 1), 8)
        ok &= best <= want and (m % 2 == 1 and MM % m or best == want)
    check("Lemma 5: folded angles of m lines in a plane sum to at most pi*floor(m^2/4)/2 (grid, m=3..6; equality for m=3,4,6)", ok)
    # Theorem 2 count: 12 inequalities, each > pi, against 2*(4 lines) + 2 qubits * 4 vertices * (3 lines)
    R = range(4)
    ineq = [(lm, j, k) for lm in itertools.combinations(R, 2) for j in R for k in R if len({*lm, j, k}) == 4]
    use1 = {lm: sum(x[0] == lm for x in ineq) for lm in itertools.combinations(R, 2)}
    use2 = {(j, lm): sum(x[0] == lm and x[1] == j for x in ineq) for j in R for lm in itertools.combinations(R, 2) if j not in lm}
    check("Theorem 2 count: 12 pi < 2*2 pi + 4*pi + 4*pi = 12 pi is the contradiction (each angle used 2,1,1 times)",
          len(ineq) == 12 and set(use1.values()) == {2} and set(use2.values()) == {1} and len(use2) == 12
          and 2 * 2 + 4 * 1 + 4 * 1 == 12)

    # Lemma 6 for general n, in terms of e = pi/2 - u, units pi/(2h)
    ok_even = ok_odd = True
    some = False
    for n, h in ((2, 12), (3, 12), (4, 8), (5, 6)):
        M2 = 2 * h
        for u in itertools.combinations_with_replacement(range(h + 1), n):
            good = all(fold(sum(s * x for s, x in zip((1,) + sg, u[:r] + u[r + 1:])), M2) < u[r]
                       for r in range(n) for sg in itertools.product((1, -1), repeat=n - 2))
            if good and n % 2 == 0:
                ok_even = False
            if good and n % 2 == 1:
                some = True
                ok_odd &= sum(h - x for x in u) < h
    check("Lemma 6, n = 2 and 4: the inequalities are contradictory (grid)", ok_even)
    check("Lemma 6, n = 3 and 5: the inequalities force sum(pi/2 - u) < pi/2 (grid, not vacuous)", ok_odd and some)
    # Theorem 1 count for odd n (units pi/2): needed < n(n+2)(n+1)/2, available >= n(n+2)(n+1)(n-1)/4
    ok = all(Fr(n * (n + 2) * (n + 1) * (n - 1), 4) >= Fr(n * (n + 2) * (n + 1), 2) for n in range(3, 1001, 2))
    ok &= all(math.comb(n + 1, 2) - Fr((n + 1) ** 2, 4) == Fr((n + 1) * (n - 1), 4) for n in range(3, 1001, 2))
    check("Theorem 1 count: contradiction for every odd n from 3 to 999; equality at n=3; control: n=1 gives none",
          ok and Fr(3 * 5 * 4 * 2, 4) == Fr(3 * 5 * 4, 2) and not Fr(0) >= Fr(1 * 3 * 2, 2))


# ---------------------------------------------------------------- 4. coplanar axes, and consistency with known sets
def turn(s):
    r = lambda a: (a[2], a[0], a[1])
    return (r(s[2]), r(s[0]), r(s[1]))


def section4(rng):
    S = [((rng.randint(1, 4), rng.randint(-4, 4), 0),) + tuple(tuple(rng.randint(1, 5) for _ in range(3)) for _ in range(2))
         for _ in range(9)]
    v = [(Fr(1), Fr(2)), (Fr(0), Fr(1)), (Fr(3), Fr(0)), (Fr(-1), Fr(1))]
    P = [[cm(a, (b[0], -b[1])) for b in v] for a in v]
    Q = kron(sigma((0, 0, 1)), P)
    check("Proposition 3: nine settings with coplanar axes on qubit 1 have the exact ambiguous Q = (nu.sigma) x |v><v|",
          is_ambiguous(S, Q))
    S2 = list(S)
    S2[0] = ((1, 1, 1),) + S[0][1:]
    check("control: the same Q is rejected when one axis leaves the plane", not is_ambiguous(S2, Q))

    A, B, C = ((3, -1, 3), (1, 0, -3), (-2, -1, -2)), ((1, 2, 0), (-3, -2, 3), (-1, -2, -3)), ((-2, 1, 2), (2, -2, 1), (1, 2, -2))
    seven = [A, turn(A), turn(turn(A)), B, turn(B), turn(turn(B)), C]
    mult = max(sum(not any(cross(seven[i][q], seven[k][q])) for k in range(7)) for q in range(3) for i in range(7))
    print(f"      seven identifying settings of the problem statement: largest number of equal axes on a qubit = {mult}")
    check("consistency: the known identifying set of seven does not meet the hypothesis of Theorem 2", mult <= 2)


def main():
    rng = random.Random(69)
    print("1. GHZ-type matrices");  section1(rng)
    print("2. Reduced quadratic forms");  section2(rng)
    print("3. Angle inequalities");  section3()
    print("4. Other checks");  section4(rng)
    print(f"\nRESULT: {PASSED} checks passed, {FAILED} failed.")
    print("Proved in proof.md: N(3) >= 6, and N(n) >= n+3 for all n >= 2. PARTIAL RESULT: "
          "N(3) is 6 or 7; the six-setting question stays open.")
    return 1 if FAILED else 0


if __name__ == "__main__":
    sys.exit(main())
