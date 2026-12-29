#!/usr/bin/env python3
"""Independent verifier for proof.md (OP-0075: two qutrits, local measurements, quantum limit).

Run:  python3 -I -B verify_all.py        (Python 3 standard library only, single thread)

What is checked, all in exact rational arithmetic unless a line says "float":
  A  the algebraic identities used in the proof
  B  the swap path of Alice's basis and the sign flip
  C  the obstruction sign on exact and on perturbed examples
  D  existence of an exact optimal LM for fixed rational inputs, certified by
     a Newton-Kantorovich ball around rational approximations (no float is trusted)
  E  negative controls that must be rejected
The general theorem is proved in proof.md.  This program checks its ingredients and instances.
"""
import json
import math
import random
import sys
from fractions import Fraction as F
from itertools import combinations


class G:
    """Gaussian rational."""
    __slots__ = ("r", "i")

    def __init__(s, r, i=0):
        s.r, s.i = F(r), F(i)

    def __add__(s, o):
        o = g(o)
        return G(s.r + o.r, s.i + o.i)

    __radd__ = __add__

    def __neg__(s):
        return G(-s.r, -s.i)

    def __sub__(s, o):
        return s + (-g(o))

    def __rsub__(s, o):
        return g(o) - s

    def __mul__(s, o):
        o = g(o)
        return G(s.r * o.r - s.i * o.i, s.r * o.i + s.i * o.r)

    __rmul__ = __mul__

    def __eq__(s, o):
        o = g(o)
        return s.r == o.r and s.i == o.i

    def __bool__(s):
        return bool(s.r or s.i)

    def c(s):
        return G(s.r, -s.i)


def g(x):
    if isinstance(x, float):
        raise TypeError("floats are not exact")
    return x if isinstance(x, G) else G(x)


J = G(0, 1)
HALF_OVER_I = G(0, F(-1, 2))                       # 1/(2i)


# ---------------------------------------------------------------- matrices
def M(rows):
    return [[g(x) for x in r] for r in rows]


def mul(X, Y):
    return [[sum((X[i][k] * Y[k][j] for k in range(len(Y))), G(0)) for j in range(len(Y[0]))] for i in range(len(X))]


def dag(X):
    return [[X[i][j].c() for i in range(len(X))] for j in range(len(X[0]))]


def lin(X, Y, a=1, b=1):
    return [[a * x + b * y for x, y in zip(r, s)] for r, s in zip(X, Y)]


def sc(a, X):
    return [[a * x for x in r] for r in X]


def tr(X):
    return sum((X[i][i] for i in range(len(X))), G(0))


def eye(n):
    return [[G(int(i == j)) for j in range(n)] for i in range(n)]


def ketbra(v, w=None):
    w = v if w is None else w
    return [[x * y.c() for y in w] for x in v]


def quad(v, X, w=None):
    """<v|X|w>"""
    w = v if w is None else w
    return sum((v[i].c() * X[i][j] * w[j] for i in range(len(v)) for j in range(len(w))), G(0))


def herm(X):
    return all(X[i][j] == X[j][i].c() for i in range(len(X)) for j in range(len(X)))


def rinv(A):
    """Inverse of a square Fraction matrix, or None."""
    n = len(A)
    A = [list(r) + [F(int(i == j)) for j in range(n)] for i, r in enumerate(A)]
    for c in range(n):
        p = next((i for i in range(c, n) if A[i][c]), None)
        if p is None:
            return None
        A[c], A[p] = A[p], A[c]
        q = A[c][c]
        A[c] = [x / q for x in A[c]]
        for i in range(n):
            if i != c and A[i][c]:
                q = A[i][c]
                A[i] = [x - q * y for x, y in zip(A[i], A[c])]
    return [r[n:] for r in A]


def rdet(A):
    A, d, n = [list(r) for r in A], F(1), len(A)
    for c in range(n):
        p = next((i for i in range(c, n) if A[i][c]), None)
        if p is None:
            return F(0)
        if p != c:
            A[c], A[p], d = A[p], A[c], -d
        d *= A[c][c]
        for i in range(c + 1, n):
            q = A[i][c] / A[c][c]
            A[i] = [x - q * y for x, y in zip(A[i], A[c])]
    return d


def rmul(A, B):
    return [[sum(x * B[k][j] for k, x in enumerate(r)) for j in range(len(B[0]))] for r in A]


def ninf(A):
    return max(sum(abs(x) for x in r) for r in A)


def rnd(x, bits=170):
    return F(round(x * 2 ** bits), 2 ** bits)


# ---------------------------------------------------------------- the model
def Lstate(A, B):
    """e -> L(|e><e|) = (a^+ b - b^+ a)/(2i) with rows a = e^+ A, b = e^+ B."""
    def L(e):
        a, b = mul([[x.c() for x in e]], A), mul([[x.c() for x in e]], B)
        return sc(HALF_OVER_I, lin(mul(dag(a), b), mul(dag(b), a), 1, -1))
    return L


def LW(W, d):
    """e -> (<e| x 1) W (|e> x 1) for a Hermitian W on C^3 x C^d."""
    def L(e):
        return [[sum((e[a].c() * W[a * d + x][b * d + y] * e[b] for a in range(3) for b in range(3)), G(0))
                 for y in range(d)] for x in range(d)]
    return L


def path(t):
    """Swap path with rational parameter t in [0,1]: c = cos, s = sin of an angle in [0, pi/2]."""
    t = F(t)
    c, s = (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)
    return [M([[1, 0, 0]])[0], M([[0, c, s]])[0], M([[0, -s, c]])[0]]


PAULI = [M([[1, 0], [0, 1]]), M([[0, 1], [1, 0]]), M([[0, G(0, -1)], [J, 0]]), M([[1, 0], [0, -1]])]


def restrict(H, X):
    """2x2 matrix <h_a|X|h_b> for H = [h_1, h_2]."""
    return [[quad(H[a], X, H[b]) for b in range(2)] for a in range(2)]


def signmat(H, Ls):
    """Rows: 1, L_1, L_2, L_3 restricted to H, in the Pauli frame.  Its determinant carries the sign."""
    return [[tr(mul(restrict(H, X), P)).r for P in PAULI] for X in [eye(len(H[0]))] + Ls]


def null_state(H, Ls):
    """The unique (rho, sign) on span H with tr rho = 1, tr rho L_i = 0; None if degenerate or not positive."""
    S = signmat(H, Ls)
    d = rdet(S)
    if not d:
        return None
    # rho = sum_ab r_ab |h_a><h_b|; tr(rho X) = tr(r X_H); r = sum_j x_j P_j ; tr(r X_H) = sum_j x_j S[X][j]
    x = [r[0] for r in rinv(S)]
    if not (x[0] > 0 and x[0] ** 2 > x[1] ** 2 + x[2] ** 2 + x[3] ** 2):
        return None
    r = [[sum((x[j] * PAULI[j][a][b] for j in range(4)), G(0)) for b in range(2)] for a in range(2)]
    n = len(H[0])
    rho = [[sum((r[a][b] * H[a][i] * H[b][j].c() for a in range(2) for b in range(2)), G(0)) for j in range(n)] for i in range(n)]
    return rho, (1 if d > 0 else -1)


# ---------------------------------------------------------------- certified existence
def hcoords(d):
    return [(a, a, 0) for a in range(d)] + [(a, b, k) for a in range(d) for b in range(a + 1, d) for k in (0, 1)]


def coordrow(X, d):
    return [X[a][b].i if k else X[a][b].r for a, b, k in hcoords(d)]


def certify_vector(Ls, f):
    """f: Gaussian rational approximation.  Returns (centre, radius) of a ball that contains an exact
    vector f* with <f*|L_i|f*> = 0 (i = 1,2,3), or None.  Three real coordinates move; the rest are fixed."""
    d = len(f)

    def grad(f):
        rows = []
        for X in Ls:
            v = [sum((X[a][b] * f[b] for b in range(d)), G(0)) for a in range(d)]
            rows.append([2 * z.r for z in v] + [2 * z.i for z in v])
        return rows

    def shift(f, cols, dx):
        f = [G(z.r, z.i) for z in f]
        for c, x in zip(cols, dx):
            if c < d:
                f[c].r += x
            else:
                f[c - d].i += x
        return f
    D = grad(f)
    cols = max(combinations(range(2 * d), 3), key=lambda s: abs(rdet([[r[c] for c in s] for r in D])))
    for _ in range(7):
        D = grad(f)
        inv = rinv([[r[c] for c in cols] for r in D])
        if inv is None:
            return None
        v = [quad(f, X).r for X in Ls]
        f = shift(f, cols, [rnd(-sum(a * b for a, b in zip(r, v))) for r in inv])
    # Kantorovich test, exact.  F(x) quadratic, Hessian entries 2*Re/Im of L.
    D = [[r[c] for c in cols] for r in grad(f)]
    Y = rinv(D)
    if Y is None:
        return None
    Y = [[rnd(x, 60) for x in r] for r in Y]
    YD = rmul(Y, D)
    Z0 = ninf([[F(int(i == j)) - YD[i][j] for j in range(3)] for i in range(3)])
    val = [quad(f, X).r for X in Ls]
    eta = max(abs(sum(a * b for a, b in zip(r, val))) for r in Y)

    def hess(X, p, q):
        a, b = p % d, q % d
        z = X[a][b]
        if (p < d) == (q < d):
            return 2 * z.r
        return -2 * z.i if p < d else 2 * z.i
    K = ninf(Y) * max(sum(abs(hess(X, p, q)) for p in cols for q in cols) for X in Ls)
    r = F(1, 2 ** 100)
    if Z0 + K * r < 1 and eta + (Z0 + K * r) * r <= r:
        return f, r
    return None


def certify_lm(Ls, fs):
    """Exact existence of weights w_j > 0 and exact vectors f_j near fs with
    sum_j w_j |f_j><f_j| = 1 and <f_j|L_i|f_j> = 0.  Returns (ok, reason, weights, centres)."""
    d = len(Ls[0])
    n = d * d - 3
    if len(fs) != n:
        return False, "wrong number of outcomes", None, None
    if not all(herm(X) and tr(X) == 0 for X in Ls):
        return False, "L_i not traceless Hermitian", None, None
    balls = [certify_vector(Ls, f) for f in fs]
    if any(b is None for b in balls):
        return False, "no certified zero", None, None
    # the subspace {X : tr(L_i X) = 0}: choose n coordinates that determine X inside it
    idx = hcoords(d)
    fun = [[c * (1 if a == b else 2) for c, (a, b, k) in zip(coordrow(X, d), idx)] for X in Ls]
    drop = max(combinations(range(d * d), 3), key=lambda s: abs(rdet([[r[c] for c in s] for r in fun])))
    if rdet([[r[c] for c in drop] for r in fun]) == 0:
        return False, "L_i dependent", None, None
    keep = [c for c in range(d * d) if c not in drop]
    cols = [[coordrow(ketbra(f), d)[c] for c in keep] for f, _ in balls]
    A = [[cols[j][i] for j in range(n)] for i in range(n)]
    h = [coordrow(eye(d), d)[c] for c in keep]
    Y = rinv([[rnd(x, 80) for x in r] for r in A])
    if Y is None:
        return False, "singular", None, None
    Y = [[rnd(x, 80) for x in r] for r in Y]
    w = [rnd(sum(a * b for a, b in zip(r, h)), 80) for r in Y]
    size = max(max(abs(z.r), abs(z.i)) for f, _ in balls for z in f)
    r = max(b[1] for b in balls)
    delta = 2 * (2 * size * r + r * r)               # error of one real entry of |f><f|
    YA = rmul(Y, A)
    kappa = ninf([[F(int(i == j)) - YA[i][j] for j in range(n)] for i in range(n)]) + ninf(Y) * n * delta
    if kappa >= 1:
        return False, "ill conditioned", None, None
    res = max(abs(h[i] - sum(A[i][j] * w[j] for j in range(n))) for i in range(n)) + n * delta * max(map(abs, w))
    err = ninf(Y) / (1 - kappa) * res
    if min(w) <= err:
        return False, "weight not certified positive", None, None
    return True, "certified (min weight %.4f, error < %.0e)" % (min(w), err), w, [b[0] for b in balls]


# ---------------------------------------------------------------- data
def rdg(z):
    return G(F(z[0]), F(z[1]))


def rdv(v):
    return [G(F(str(z[0])), F(str(z[1]))) for z in v]


def load(c):
    if c["kind"] == "W":
        W = [[rdg(z) for z in r] for r in c["W"]]
        return LW(W, c["d"]), W, None, None
    A, B = ([[rdg(z) for z in r] for r in c[k]] for k in "AB")
    return Lstate(A, B), None, A, B


def triple(L, basis):
    return [L(e) for e in basis]


def marginal_a(A, B):
    return sc(HALF_OVER_I, lin(mul(B, dag(A)), mul(A, dag(B)), 1, -1))


def marginal_w(W, d):
    return [[sum((W[a * d + x][b * d + x] for x in range(d)), G(0)) for b in range(3)] for a in range(3)]


def normal_form(MA):
    return all(not MA[i][i] for i in range(3)) and MA[1][2].r == 0


T, FAIL = [0], []


def check(name, ok):
    T[0] += 1
    print("[%s] %02d %s" % ("PASS" if ok else "FAIL", T[0], name))
    if not ok:
        FAIL.append(name)


def rg(rng, k=3):
    return G(rng.randint(-k, k), rng.randint(-k, k))


def rmat(rng, n=3, m=3, k=3):
    return [[rg(rng, k) for _ in range(m)] for _ in range(n)]


def rherm0(rng, d):
    X = rmat(rng, d, d)
    X = lin(X, dag(X))
    return lin(X, eye(d), d, -tr(X))


def fisher(A, B, Es, Fs, dl):
    """float: classical Fisher information of cos(dl) psi + sin(dl) phi divided by the quantum value 4."""
    fl = lambda z: complex(float(z.r), float(z.i))
    a, b = ([[fl(z) for z in r] for r in X] for X in (A, B))
    na, nb = (math.sqrt(sum(abs(z) ** 2 for r in X for z in r)) for X in (a, b))
    tot, c, s = 0.0, math.cos(dl), math.sin(dl)
    for e in Es:
        for w, f in Fs:
            # Bob's outcome vector is conj(f): amplitude e^+ A f
            C, D = (math.sqrt(w) * sum(e[i].conjugate() * X[i][j] * f[j] for i in range(3) for j in range(3)) / n
                    for X, n in ((a, na), (b, nb)))
            z, dz = c * C + s * D, c * D - s * C
            if abs(z) > 1e-14:
                tot += 4 * (z.conjugate() * dz).real ** 2 / abs(z) ** 2
    return tot / 4


def main():
    rng = random.Random(75)
    certs = json.loads(CERTS)

    print("A. Identities (exact, random Gaussian-rational inputs)")
    ok = ok2 = ok3 = True
    for _ in range(20):
        A, B, e, f = rmat(rng), rmat(rng), rmat(rng, 1)[0], rmat(rng, 1)[0]
        C, D = quad(e, A, f), quad(e, B, f)
        L = Lstate(A, B)
        ok &= (C.c() * D).i == quad(f, L(e)).r and quad(f, L(e)).i == 0
        ok2 &= tr(L(e)) == quad(e, marginal_a(A, B)) and tr(marginal_a(A, B)) == tr(mul(dag(A), B)).i
        W = [[HALF_OVER_I * (A[i // 3][i % 3].c() * B[j // 3][j % 3] - B[i // 3][i % 3].c() * A[j // 3][j % 3])
              for j in range(9)] for i in range(9)]
        # L(|e><e|) uses conj(e) on the row index of A, so W acts with conj(e)
        ok3 &= LW(W, 3)([z.c() for z in e]) == L(e) and herm(W)
    check("Im(conj(C) D) = <f|L(|e><e|)|f>", ok)
    check("tr L(|e><e|) = <e|M_A|e>, tr M_A = Im tr(A^+ B)", ok2)
    check("L is the partial expectation of one Hermitian operator W on C^3 x C^3", ok3)

    ok = True
    for _ in range(20):
        Ls, H, m = [rherm0(rng, 3) for _ in range(3)], rmat(rng, 2), rmat(rng, 2, 2)
        H2 = [[sum((m[k][a] * H[k][i] for k in range(2)), G(0)) for i in range(3)] for a in range(2)]
        dm = m[0][0] * m[1][1] - m[0][1] * m[1][0]
        ok &= rdet(signmat(H2, Ls)) == rdet(signmat(H, Ls)) * (dm * dm.c()).r ** 2
    check("change of basis g of H multiplies the sign determinant by |det g|^4: sign is well defined", ok)
    ok = True
    for _ in range(20):
        Ls, H = [rherm0(rng, 3) for _ in range(3)], rmat(rng, 2)
        s0 = rdet(signmat(H, Ls))
        ok &= rdet(signmat(H, [Ls[0], Ls[2], Ls[1]])) == -s0 and rdet(signmat(H, [Ls[1], Ls[2], Ls[0]])) == s0
    check("swapping two of Alice's outcomes flips the sign; a cyclic permutation does not", ok)
    check("rank bound: r^2 <= 1+3+2 = 6 forces r <= 2;  r^2 <= 1+2 = 3 forces r = 1",
          max(r for r in range(1, 9) if r * r <= 6) == 2 and max(r for r in range(1, 9) if r * r <= 3) == 1)

    print("B. Swap path of Alice's basis")
    # diagonal entries are polynomials of degree <= 4 in t after multiplication by (1+t^2)^2: 5 points prove them zero
    ok = True
    for _ in range(5):
        MA = rherm0(rng, 3)
        for i in range(3):
            MA[i][i] = G(0)
        MA[1][2] = G(0, MA[1][2].i)
        MA[2][1] = MA[1][2].c()
        for k in range(9):
            E = path(F(k, 8))
            ok &= all(not quad(e, MA) for e in E)
            ok &= all(sum((x.c() * y for x, y in zip(E[a], E[b])), G(0)) == int(a == b) for a in range(3) for b in range(3))
    check("path stays orthonormal with zero diagonal of M_A (9 points > degree 4, 5 matrices)", ok)
    ok = True
    for c in certs:
        L = load(c)[0]
        a, b = triple(L, path(0)), triple(L, path(1))
        ok &= b == [a[0], a[2], a[1]]
    check("end point of the path swaps L_2 and L_3 exactly (all %d instances)" % len(certs), ok)

    print("C. The obstruction and its sign")
    z = G(0)
    emb = lambda P: [[z, z, z], [z] + P[0], [z] + P[1]]
    S0 = [sc(F(1, 2), emb(P)) for P in PAULI[1:]]
    Q = M([[-2, 0, 0], [0, 1, 0], [0, 0, 1]])
    ok = True
    for _ in range(50):
        f = rmat(rng, 1)[0]
        v = [2 * quad(f, X).r for X in S0]
        u2 = (f[1] * f[1].c() + f[2] * f[2].c()).r
        ok &= sum(x * x for x in v) == u2 ** 2 and quad(f, Q).r == u2 - 2 * (f[0] * f[0].c()).r
    check("triple 0+sigma_k/2: |(L_1,L_2,L_3)(f)| = |u|^2/2, so the only zero is f = (1,0,0) and Q < 0 there", ok)
    ns = null_state(M([[0, 1, 0], [0, 0, 1]]), S0)
    check("this triple has no Bob POVM; its rank-two state diag(0,1/2,1/2) has sign +1",
          ns is not None and ns[1] == 1 and ns[0] == M([[0, 0, 0], [0, F(1, 2), 0], [0, 0, F(1, 2)]]) and tr(mul(Q, ns[0])).r > 0)
    near = [c for c in certs if c["kind"] == "near"]
    okb = oks = True
    hits = [0, 0]
    for c in near:
        L = load(c)[0]
        T0 = triple(L, path(0))
        T1 = triple(L, path(1))
        R2 = sum(tr(mul(X, X)).r for X in (lin(X, Y, 1, -1) for X, Y in zip(T0, S0)))
        okb &= R2 < F(1, 9)                   # then Q >= 0 implies |L(f)| >= 1/3 - sqrt(R2) > 0
        for _ in range(60):
            H = rmat(rng, 2)
            for k, Tk in enumerate((T0, T1)):
                ns = null_state(H, Tk)
                if ns and tr(mul(Q, ns[0])).r >= 0:
                    hits[k] += 1
                    oks &= ns[1] == (1, -1)[k]
    check("%d perturbed states: both end points of the path provably have no Bob POVM (sum |R_i|^2 < 1/9)" % len(near), okb)
    check("random H with Q(rho_H) >= 0: sign is always +1 at the start (%d hits) and -1 at the end (%d hits)" % tuple(hits),
          oks and min(hits) >= 20)
    # when a POVM exists both signs may appear: the sign argument really needs Q
    c = [c for c in certs if c["kind"] == "rand"][0]
    Tk, seen = triple(load(c)[0], path(F(c["tau"]))), set()
    for _ in range(400):
        ns = null_state(rmat(rng, 2), Tk)
        if ns:
            seen.add(ns[1])
    check("at a solvable basis both signs occur, so constancy is a real property of the obstructed case", seen == {1, -1})

    print("D. Certified exact optimal LMs for fixed rational inputs")
    first, good = None, 0
    for c in certs:
        L, W, A, B = load(c)
        d = c["d"]
        MA = marginal_a(A, B) if W is None else marginal_w(W, d)
        valid = normal_form(MA) and (not tr(mul(dag(A), B)) if W is None else (herm(W) and not tr(W)))
        Ls = triple(L, path(F(c["tau"])))
        ok, why, w, fs = certify_lm(Ls, [rdv(v) for v in c["f"]])
        name = {"near": "state near the obstruction", "rand": "random state", "W": "random operator W"}[c["kind"]]
        check("%s, C^3 x C^%d, t = %s, type (3,%d): %s" % (name, d, c["tau"], d * d - 3, why), valid and ok)
        good += valid and ok
        if ok and c["kind"] == "rand" and first is None:
            first = (A, B, w, fs, path(F(c["tau"])))
    A, B, w, fs, E = first
    cv = lambda v: [complex(float(x.r), float(x.i)) for x in v]
    val = fisher(A, B, [cv(e) for e in E], [(float(a), cv(f)) for a, f in zip(w, fs)], 1e-4)
    std = fisher(A, B, [cv(e) for e in eye(3)], [(1.0, cv(e)) for e in eye(3)], 1e-4)
    print("     float: F_C/F_Q at offset 1e-4 = %.7f with the certified LM, %.4f with standard bases" % (val, std))
    check("float: the certified LM reaches F_Q, the standard bases do not", abs(val - 1) < 1e-5 and std < 0.99)

    print("E. Negative controls (each must be rejected)")
    c = [c for c in certs if c["kind"] == "rand"][0]
    L, _, A, B = load(c)
    Ls, fs = triple(L, path(F(c["tau"]))), [rdv(v) for v in c["f"]]
    check("one Bob outcome removed", not certify_lm(Ls, fs[:-1])[0])
    check("one Bob outcome duplicated", not certify_lm(Ls, fs[:-1] + [fs[0]])[0])
    check("Bob vectors of another state", not certify_lm(Ls, [rdv(v) for v in near[0]["f"]])[0])
    check("certified weights replaced: no positive solution for the obstructed triple 0+sigma_k/2",
          not certify_lm(S0, fs)[0] and not certify_lm(S0, [rdv(v) for v in near[0]["f"]])[0])
    cn = near[0]
    Ln = load(cn)[0]
    check("near-obstruction LM used at the start of its path (provably unsolvable basis)",
          not certify_lm(triple(Ln, path(0)), [rdv(v) for v in cn["f"]])[0])
    # without M_A normal form the L_i have a trace, and no POVM can exist
    B2 = [list(r) for r in B]
    B2[0][0] = B2[0][0] + J * F(1, 1000) * (A[0][0] if A[0][0] else 1) + F(1, 1000)
    check("phi shifted by 1e-3 without the zero-diagonal condition", not certify_lm(triple(Lstate(A, B2), path(F(c["tau"]))), fs)[0])
    MA = rherm0(rng, 3)
    for i in range(3):
        MA[i][i] = G(0)
    MA[1][2], MA[2][1] = G(1, 1), G(1, -1)
    check("path with the wrong phase (Re M_23 != 0) leaves the zero-diagonal set", any(quad(e, MA) for e in path(F(1, 2))))
    check("a sign test with a rank-deficient H is refused", null_state(M([[1, 0, 0], [2, 0, 0]]), S0) is None)
    try:
        G(1) + 0.5
        bad = False
    except TypeError:
        bad = True
    check("floats are refused by the exact arithmetic", bad)

    print("\n%d checks, %d failed (%d certified exact LMs, %d negative controls)" % (T[0], len(FAIL), good, 9))
    print("The theorem for ALL states is proved in proof.md; this program checks its ingredients and instances.")
    return 1 if FAIL else 0


CERTS = """[{"kind":"near","d":3,"A":[[["-1/60","1/60"],["1","0"],["1/60","-1/60"]],[["1/60","0"],["61/60","-1/60"],["0","0"]],[["-1/60","1/60"],["-1/60","59/60"
],["1/60","1"]]],"B":[[["-404711074740307/19866529022698800","426944241700597/19866529022698800"],["6676827337/24499357532","-457/27030"],["4047110747
40307/19866529022698800","19770693598043183/19866529022698800"]],[["10648993523/2756177722350","-1/60"],["-34534247827/45183241350","70574603699/55123
55444700"],["61/60","1/60"]],[["-11195856863/2756177722350","23298932471/1102471088940"],["-561152329637/1102471088940","1929458197/7186904100"],["275
4722760793/5512355444700","146380643377/612483938300"]]],"tau":"485/2048","f":[[[0.13588467134272,-0.26889326149991],[0.25184694979534,-0.844633481213
05],[-0.34393523495893,-0.11877592542466]],[[-0.25260248743513,-0.90499820203663],[0.13146933071258,0.00422218623786],[-0.05275234880615,0.31158532631
183]],[[0.3561377685043,0.0477980464997],[0.17584872424657,-0.30994196624735],[0.73362751337727,0.45352520541979]],[[-0.02168462237635,0.0123154759436
3],[0.83713828239968,-0.39079070724785],[-0.14399213031121,-0.3537322318969]],[[0.08532491886004,0.68623563782443],[0.20306560292412,0.63627896731934]
,[0.26444428846988,-0.07604579247391]],[[-0.10915747845223,0.37171630408159],[-0.30237986703497,-0.18016393159456],[0.48368290451423,-0.70147691039895
]]]},{"kind":"near","d":3,"A":[[["-1/40","1/40"],["39/40","-1/40"],["0","0"]],[["-1/40","0"],["39/40","0"],["0","-1/40"]],[["0","-1/40"],["0","41/40"]
,["0","39/40"]]],"B":[[["1128691833479/61017150000000","316661916521/61017150000000"],["13951314744319/61017150000000","-106888555507/20339050000000"]
,["1/40","1"]],[["10527221934107/243908450000000","-38/1523"],["-172750916680173/243908450000000","-41/1523"],["1561/1523","10527221934107/24390845000
0000"]],[["-21/64060","-4939968941/160150000000"],["-65541/128120","42388726581/160150000000"],["68901/128120","32508788699/160150000000"]]],"tau":"53
7/2048","f":[[[0.00170569636613,-0.09982082323736],[0.88317086099458,0.23612141736747],[0.10375382343948,-0.37884554177168]],[[-0.95207079795604,0.301
91199790378],[0.00172928208002,0.02245322291966],[-0.01583843573633,-0.04064907770813]],[[0.18788762287696,0.57022818266029],[0.73733476232574,-0.0073
7620114017],[-0.02223921893089,-0.30874992782787]],[[-0.10323058847218,0.62976010084717],[-0.22899530810514,0.21203063801375],[-0.44702034746124,-0.54
361992913211]],[[0.82187783010954,0.5388382270367],[0.00791299676078,-0.06579195243632],[0.16183184398779,-0.05991206228101]],[[-0.05906858799071,0.08
569790513816],[0.33884241688848,-0.19487070186745],[0.46240969542736,0.78902171745355]]]},{"kind":"near","d":3,"A":[[["0","1/40"],["1","0"],["1/40","1
/40"]],[["1/40","1/40"],["41/40","-1/40"],["0","0"]],[["-1/40","-1/40"],["1/40","1"],["1/40","39/40"]]],"B":[[["1/64120","13603842859/438420500000"],[
"4738635093/21921025000","-1643/64120"],["-8310344641/438420500000","63008141837/62631500000"]],[["-18609730953/438420500000","-18609730953/4384205000
00"],["-313617956573/438420500000","7649218453/438420500000"],["39/40","1/40"]],[["8240020133/438420500000","8394344149/438420500000"],["-224440951821
/438420500000","3301751636/13700640625"],["235823411171/438420500000","113973234493/438420500000"]]],"tau":"1/4","f":[[[0.9405183488664,0.269510705072
19],[0.14769913351238,-0.13235651587086],[-0.04437485674988,-0.03855912410525]],[[-0.06242451255971,0.07761146472095],[-0.34333436552978,-0.1539348089
4067],[0.40215707634965,-0.82871883939013]],[[0.76125752518672,0.50697959640112],[-0.35405894683816,0.09248096947658],[0.03228422212472,0.168836994257
43]],[[-0.14637017793951,-0.00081437210447],[0.45750144862116,-0.79144011160883],[-0.32132233777208,-0.19910308210286]],[[0.6993713596659,0.0512684124
5261],[-0.0970339157666,-0.26074512193229],[0.61330744308043,-0.23388380021995]],[[-0.92803208917827,0.3720903502703],[-0.01004569026175,-0.0011962760
5546],[0.01401926710344,-0.0025151285818]]]},{"kind":"near","d":3,"A":[[["-1/40","0"],["39/40","-1/40"],["-1/40","-1/40"]],[["0","1/40"],["1","-1/40"]
,["1/40","0"]],[["1/40","1/40"],["1/40","39/40"],["0","41/40"]]],"B":[[["-1558960709/259967370120","-801/30500"],["34376960447027/132150079811000","72
28379244709/396450239433000"],["8034278092081/396450239433000","403483643150119/396450239433000"]],[["3/4580","-295384699303/14883131939370"],["-45812
233800061/59532527757480","1110047770429/59532527757480"],["14587747240067/14883131939370","223/9160"]],[["-1002239495/51993474024","8129118893/259967
370120"],["-124693523407/259967370120","4491308389/17331158008"],["2973/6410","35208286661/129983685060"]]],"tau":"29/128","f":[[[0.82507018296746,0.5
5849624859827],[0.00672518536969,0.02320593946487],[-0.04383677278687,-0.06953939233722]],[[-0.48522113671725,-0.86237546988286],[0.06154278672776,0.1
2468499563666],[0.01133667813433,-0.03750485863029]],[[0.04425428589837,-0.02937624950385],[-0.31968342474551,-0.87142991956048],[-0.33880646120534,0.
1442261391982]],[[0.11777746768148,-0.023333631063],[0.28237330817751,-0.23121054478196],[0.62660416790967,0.67805473623941]],[[0.06236866496013,0.678
40399087536],[-0.19449988278615,-0.18934300969377],[0.47999502778468,-0.48145816887218]],[[-0.57726233344297,-0.47368638232475],[-0.19308055183952,-0.
58417842936986],[-0.24241950945361,0.07125766053314]]]},{"kind":"near","d":3,"A":[[["-1/40","1/40"],["41/40","-1/40"],["1/40","1/40"]],[["-1/40","1/40
"],["41/40","1/40"],["1/40","-1/40"]],[["-1/40","-1/40"],["1/40","39/40"],["1/40","41/40"]]],"B":[[["-600877286417/145958072300040","955816845391/1459
58072300040"],["31734759922577/145958072300040","-440565621737/14595807230004"],["-269313496211/14595807230004","146558949586457/145958072300040"]],[[
"2764844940307/145958072300040","-866786918147/48652690766680"],["-5312776142095/7297903615002","-2018176219209/48652690766680"],["17443034444029/1824
4759037505","866786918147/48652690766680"]],[["-1061168543/34628249656","3459230459/173141248280"],["-87869639399/173141248280","3098728063/1331855756
0"],["85379619641/173141248280","8426015415/34628249656"]]],"tau":"127/512","f":[[[-0.04306339892036,0.01505122216188],[0.16152362834971,-0.3269485322
7138],[0.83130057829797,0.41698096795497]],[[-0.49242316518576,-0.86406925121848],[-0.0036945461547,-0.09045131076249],[-0.0493098826339,-0.0166493745
1842]],[[-0.06287948306164,-0.45479195611673],[0.43721176074959,-0.69829083335636],[-0.27755460839751,-0.1827831363432]],[[0.17226371894665,-0.6680042
2550968],[-0.07539969828862,-0.27266377220826],[0.64719347926235,-0.15876246111514]],[[0.02201236561035,-0.99900545116563],[-0.02530325934372,-0.02834
669041442],[-0.00517842356664,0.00574094418092]],[[0.29549986040876,0.65411341667351],[0.15082777086969,-0.63441663122125],[-0.23889173531247,-0.05012
7148232]]]},{"kind":"near","d":3,"A":[[["1/40","1/40"],["1","-1/40"],["0","-1/40"]],[["0","-1/40"],["41/40","-1/40"],["0","1/40"]],[["1/40","1/40"],["
-1/40","1"],["-1/40","39/40"]]],"B":[[["1615938829853/52750211662500","725913739081/105500423325000"],["5821780045523/21100084665000","-166679435239/2
6375105831250"],["1/1604","261447089569/263093325000"]],[["21/842","2013679502831/110762289825000"],["-79798379703571/110762289825000","4513066090331/
110762289825000"],["821/842","-2013679502831/110762289825000"]],[["-2402406449/131546662500","-505738249/26309332500"],["-16839854902/32886665625","16
493925509/65773331250"],["134825534113/263093325000","4288631107/17539555000"]]],"tau":"249/1024","f":[[[-0.80988011734709,-0.08114687473623],[0.36681
886475595,-0.38874730534664],[-0.16684480253176,-0.15489236636912]],[[0.06829513394064,-0.03931590487272],[-0.33759712366123,-0.21588114845959],[0.476
10189106701,-0.77880712340215]],[[-0.97352080390806,0.2252956234825],[-0.00587851911361,0.01948186201023],[-0.00373487911324,0.03272731491416]],[[0.08
150732730945,-0.99482074716764],[-0.02645378828011,0.03032761187167],[0.0454504184139,-0.00171146413378]],[[0.39443679272119,-0.6470903903761],[0.2648
1746998107,0.05058353737372],[-0.05935829727091,0.59117108278011]],[[0.06667492818857,0.01468628614715],[0.81269811830959,-0.41640531918628],[-0.19234
521110113,-0.35280372073739]]]},{"kind":"rand","d":3,"A":[[["-3","0"],["-5","-3"],["-3","-4"]],[["0","3"],["1","-4"],["3","2"]],[["4","4"],["5","-3"],
["0","3"]]],"B":[[["17711/12740","-101/68"],["2937/21658","-22667/54145"],["441227/216580","1090471/216580"]],[["30/13","25087/12740"],["60367/38220",
"-587/9555"],["197761/38220","23389/6370"]],[["-90466/47775","-54794/47775"],["40111/63700","-43691/38220"],["-7/25","20509/12740"]]],"tau":"7/16","f"
:[[[0.26008906774208,0.34656397737194],[-0.03585613248215,-0.37149155738889],[-0.36097459005096,0.73664970801524]],[[0.82273508175625,-0.2824407961198
4],[-0.25256887781779,0.01087838890165],[-0.40877184241463,-0.11104226851271]],[[0.29411885325437,0.5139997281498],[0.68418161177148,0.03641847610592]
,[0.42409309052037,0.00355624901487]],[[-0.72011428375881,-0.12578405844146],[-0.44640102271907,-0.03681209076446],[-0.51446416707418,-0.0176467179418
6]],[[0.26607464818311,-0.37794011427313],[-0.04158297452642,-0.10967454490919],[-0.26406460995851,0.83837806734993]],[[-0.0355178136679,-0.3611502187
7835],[0.88977110764809,0.18829784232051],[-0.14182375742899,0.14507351512061]]]},{"kind":"rand","d":3,"A":[[["-4","3"],["3","-2"],["5","5"]],[["-2","
3"],["3","4"],["4","-5"]],[["-3","-3"],["3","-2"],["4","4"]]],"B":[[["233852/79695","33307/26565"],["-36728/26565","138661/79695"],["-80198/15939","-4
3973/15939"]],[["-15083851/6295905","5164358/2098635"],["11858738/2098635","28812887/6295905"],["27617462/6295905","-4824326/1259181"]],[["-78962/2656
5","7143/1265"],["-348809/79695","298741/79695"],["-242017/79695","10643/3795"]]],"tau":"2/16","f":[[[0.48078328992341,-0.60119830948577],[0.434886616
21211,0.39716904992489],[0.16955037178755,-0.17830050210226]],[[0.42543297935359,-0.27649495219352],[-0.45787627089625,-0.08927746037028],[0.233659042
87853,0.68581311506189]],[[0.21176964702347,-0.18452091161619],[0.46774923749193,-0.1877669745194],[0.07541922988951,0.81324768898799]],[[0.4473467585
5578,-0.26330422077507],[-0.02890403046329,0.8477400972394],[0.05355313459636,-0.09047160472808]],[[0.07680586216383,-0.55595578674839],[-0.5980619251
8744,-0.27425887773161],[-0.41241672547227,0.28640961732364]],[[0.73605906538914,-0.15391644656976],[-0.03131916118811,-0.39435669435898],[0.195027913
1897,-0.48989060061141]]]},{"kind":"rand","d":3,"A":[[["4","3"],["0","-5"],["2","-2"]],[["2","-2"],["3","-4"],["-2","5"]],[["3","4"],["-4","-1"],["-3"
,"-5"]]],"B":[[["7065927/1079960","3434301/4319840"],["125/29","-205899/29792"],["623407/2159920","-6134927/2159920"]],[["-5274721/2308880","4157521/2
308880"],["-22154963/4617760","10935201/1154440"],["11307601/2308880","-7494225/923552"]],[["-42431/148960","-79967/37240"],["-231673/37240","-359563/
148960"],["-269209/148960","-108291/29792"]]],"tau":"5/16","f":[[[-0.54481162878013,0.55262997647591],[0.43605611489337,-0.03689904916293],[0.26535628
264777,0.36859186960717]],[[0.39285695847881,0.10157189284156],[-0.47196068818849,-0.17696764619504],[0.17135779156876,0.74291226200197]],[[-0.3742595
2349786,-0.6772805652316],[0.23178033917243,-0.40083595865768],[-0.34687538249225,0.25788897353642]],[[-0.30306759611404,0.0047786055146],[-0.58169050
272743,0.23210446433293],[-0.71699577361675,-0.04251981190172]],[[-0.30665245857424,0.42756722761158],[-0.64326259242893,0.35485001198389],[0.08358802
665886,-0.42006937938731]],[[0.70249253214379,0.10083606687247],[-0.45690001424087,-0.3733432765317],[-0.38290426711746,0.03972187027831]]]},{"kind":"
rand","d":3,"A":[[["-3","-2"],["-5","-4"],["-2","5"]],[["2","-5"],["2","3"],["-1","0"]],[["-1","4"],["-1","2"],["-5","-5"]]],"B":[[["-931769/219120","
-1304009/328680"],["-79577/131472","-527849/164340"],["850231/328680","269657/131472"]],[["86483/34056","123569/68112"],["24707/34056","-171709/22704"
],["147949/68112","-42/43"]],[["-26923/7920","-20899/3960"],["-28903/7920","9749/1980"],["-1777/1584","4955/1584"]]],"tau":"13/16","f":[[[0.3754205009
5132,-0.54791469718585],[-0.45725207845226,0.35365823261262],[-0.42588092174218,-0.20813640677606]],[[0.15206552427641,-0.44753034663327],[0.193009010
4738,-0.1651039020021],[-0.26784253440238,-0.80021326242031]],[[0.18332720206189,-0.29485286047371],[0.22079432513517,0.64883611678267],[0.52057137710
243,-0.37245124317526]],[[0.83680659273866,0.08842758270243],[0.18405582653776,-0.28217651090863],[-0.41468025291141,-0.08047015733044]],[[0.186423374
65026,-0.56856013190917],[-0.08621271176356,-0.53974869774312],[0.4653661374844,0.35589151645589]],[[-0.1224330547076,-0.39927942501906],[0.7653824117
4861,-0.3465058913561],[0.34303328602184,-0.04514070883221]]]},{"kind":"rand","d":3,"A":[[["-1","2"],["-2","3"],["0","5"]],[["-4","-4"],["-4","3"],["-
5","4"]],[["2","0"],["-5","-2"],["5","3"]]],"B":[[["-148571/92192","312587/46096"],["-817499/46096","1929361/92192"],["67/43","53973/2144"]],[["715375
/26264","633903/26264"],["644087/26264","-1740373/105056"],["3236515/105056","-620503/26264"]],[["6721/1072","116/67"],["-71701/2144","-16721/1072"],[
"50549/2144","24083/2144"]]],"tau":"14/16","f":[[[-0.05669182974183,-0.76627819803867],[0.29538069694212,-0.03135286311484],[-0.30735115407851,0.47634
679550326]],[[-0.43222490690868,-0.07702667973066],[0.47472899365488,0.56223384165947],[0.11048472148371,-0.50355450216673]],[[0.45757379808475,-0.547
06125563168],[0.28972325518866,-0.5021270156017],[0.32516329826583,-0.22259363638632]],[[-0.64666962339834,0.3918327576319],[0.11530414846631,-0.30564
019095811],[-0.56699130887317,0.00976580259217]],[[-0.25775937392397,-0.07007513864951],[-0.22350251382302,0.56169275572038],[-0.46369177356227,0.5900
7405782181]],[[-0.2760973694754,0.37821798095015],[-0.70048164568273,0.13862812409988],[0.32144156153463,-0.40927305218288]]]},{"kind":"rand","d":3,"A
":[[["1","2"],["-5","1"],["2","-3"]],[["-2","4"],["-1","4"],["2","3"]],[["-4","-4"],["2","4"],["0","-1"]]],"B":[[["-1017848/428505","5608331/1714020"]
,["-127957/342804","3446923/1714020"],["-546559/1714020","186808/142835"]],[["7266913/1947750","-255013/973875"],["-13612967/3895500","-2107181/194775
0"],["8836/973875","-410833/1298500"]],[["91762/38955","92497/38955"],["61429/38955","170633/38955"],["-126/53","-392179/77910"]]],"tau":"12/16","f":[
[[0.24073910077556,0.58295438906624],[-0.53970489771299,-0.50857339293404],[0.09147501522778,-0.20955408514135]],[[-0.60568248372721,0.17735955465263]
,[-0.048266543758,0.36600042785394],[0.6783667082886,-0.07228384279729]],[[-0.76426669123825,0.27019164761766],[-0.26761733265087,0.51087931403482],[0
.02294693398058,0.09874019545468]],[[-0.3261041603357,0.42107283706782],[-0.07807275360799,0.46332834335284],[-0.37759027485016,0.59414713516431]],[[-
0.12495411955171,-0.05533710727738],[0.57485450158584,0.15872402253326],[-0.76582937529037,-0.19793591686438]],[[0.57425383595544,0.19852404130799],[-
0.17132141410204,0.55973720509321],[-0.0953138109615,0.52827951754514]]]},{"kind":"W","d":3,"W":[[["3","0"],["1","-4"],["2","4"],["-1","-2"],["-2","3"
],["1","0"],["2","-3"],["1","2"],["1","3"]],[["1","4"],["2","0"],["4","2"],["3","0"],["3","1"],["2","2"],["3","-4"],["4","-2"],["0","-2"]],[["2","-4"]
,["4","-2"],["-5","0"],["-4","1"],["-3","-2"],["1","-1"],["2","3"],["1","1"],["1","4"]],[["-1","2"],["3","0"],["-4","-1"],["-8/3","0"],["3","2"],["3",
"-1"],["-7/3","-3"],["4","-1"],["3","-4"]],[["-2","-3"],["3","-1"],["-3","2"],["3","-2"],["1/3","0"],["-3","1"],["4","0"],["8/3","-2"],["-4","2"]],[["
1","0"],["2","-2"],["1","1"],["3","1"],["-3","-1"],["7/3","0"],["-2","1"],["0","-3"],["-1/3","2"]],[["2","3"],["3","4"],["2","-3"],["-7/3","3"],["4","
0"],["-2","-1"],["-8/3","0"],["-4","-1"],["-3","-4"]],[["1","-2"],["4","2"],["1","-1"],["4","1"],["8/3","2"],["0","3"],["-4","1"],["7/3","0"],["-1","4
"]],[["1","-3"],["0","2"],["1","-4"],["3","4"],["-4","-2"],["-1/3","-2"],["-3","4"],["-1","-4"],["1/3","0"]]],"tau":"5/16","f":[[[0.54912779998364,0.3
5225783115633],[0.41875010330783,-0.31725376026289],[-0.22358741063007,-0.49837751961805]],[[-0.18641813167304,-0.37307950289881],[0.67812402378773,-0
.11616488590898],[-0.50998222489007,0.30435443588056]],[[-0.13500124511844,0.10035397032078],[0.90325389795921,0.30560609394446],[-0.04938206815606,0.
2449540099028]],[[0.28228308906011,-0.23699903185789],[0.13784350629927,-0.18413383792923],[-0.64791630414384,-0.6256565166721]],[[-0.57007158828204,-
0.66206505890491],[0.05596825813893,0.02520729233109],[0.04392966684551,-0.48061478636836]],[[0.68983058431548,-0.07614567187807],[0.119367319121,0.35
820930883019],[0.02061684702914,0.61265657705524]]]},{"kind":"W","d":3,"W":[[["-1","0"],["-1","-4"],["1","-4"],["2","1"],["3","-3"],["2","0"],["0","-3
"],["-3","-2"],["-2","-3"]],[["-1","4"],["2","0"],["-4","2"],["-1","-1"],["-1","3"],["2","3"],["0","-2"],["-1","-3"],["-4","-1"]],[["1","4"],["-4","-2
"],["-1","0"],["-3","2"],["-2","-4"],["4","1"],["1","3"],["3","2"],["4","4"]],[["2","-1"],["-1","1"],["-3","-2"],["5/3","0"],["0","4"],["1","-2"],["3"
,"-1"],["4","1"],["-2","0"]],[["3","3"],["-1","-3"],["-2","4"],["0","-4"],["-4/3","0"],["1","-3"],["2","-1"],["-3","1"],["-3","2"]],[["2","0"],["2","-
3"],["4","-1"],["1","2"],["1","3"],["-1/3","0"],["-2","-3"],["3","2"],["0","4"]],[["0","3"],["0","2"],["1","-3"],["3","1"],["2","1"],["-2","3"],["2/3"
,"0"],["-4","2"],["2","2"]],[["-3","2"],["-1","3"],["3","-2"],["4","-1"],["-3","-1"],["3","-2"],["-4","-2"],["-4/3","0"],["-2","0"]],[["-2","3"],["-4"
,"1"],["4","-4"],["-2","0"],["-3","-2"],["0","-4"],["2","-2"],["-2","0"],["2/3","0"]]],"tau":"6/16","f":[[[0.19946208731622,-0.50706720509783],[-0.457
63882597951,0.21471207946901],[0.09887368851546,0.66165485477194]],[[0.78717344774926,0.25385762470283],[-0.45235958509505,0.16831240840059],[-0.18913
670470806,-0.21721720793248]],[[0.11546535997409,-0.302427962641],[0.23121491940463,-0.66561467634491],[0.5857653155594,0.23575588396779]],[[0.1968050
3670601,0.63892813422943],[-0.07919802561431,0.29998356398544],[0.11312645141074,0.66631715938122]],[[0.4541622750434,-0.27214540618833],[0.1404349529
4201,0.23361418891756],[0.05204739044769,-0.80166514810995]],[[0.38915368290971,0.00435060169333],[0.59355242576492,-0.69033443746548],[-0.04536258217
16,0.13272754725085]]]},{"kind":"W","d":4,"W":[[["-2","0"],["1","2"],["-4","3"],["4","-3"],["-1","-3"],["-4","-2"],["-4","-3"],["-1","3"],["-4","-2"],
["3","-3"],["0","3"],["-4","4"]],[["1","-2"],["-1","0"],["0","4"],["-1","4"],["-1","4"],["-3","-1"],["-4","-3"],["0","-3"],["-1","-2"],["3","4"],["-2"
,"-4"],["-4","-4"]],[["-4","-3"],["0","-4"],["0","0"],["4","2"],["-1","-2"],["-2","0"],["3","-3"],["-2","4"],["-2","-2"],["1","-4"],["-4","-3"],["-1",
"1"]],[["4","3"],["-1","-4"],["4","-2"],["3","0"],["-1","-3"],["-1","-2"],["-3","4"],["-4","4"],["-2","-4"],["-1","0"],["4","-2"],["0","0"]],[["-1","3
"],["-1","-4"],["-1","2"],["-1","3"],["1/2","0"],["4","0"],["-4","-1"],["-4","1"],["-13/4","-2"],["-4","2"],["-1","-1"],["-1","3"]],[["-4","2"],["-3",
"1"],["-2","0"],["-1","2"],["4","0"],["1/2","0"],["0","2"],["2","-2"],["3","-1"],["-5/4","1"],["-2","-1"],["-3","-1"]],[["-4","3"],["-4","3"],["3","3"
],["-3","-4"],["-4","1"],["0","-2"],["-7/2","0"],["4","-4"],["4","-2"],["-1","4"],["3/4","2"],["-3","-3"]],[["-1","-3"],["0","3"],["-2","-4"],["-4","-
4"],["-4","-1"],["2","2"],["4","4"],["5/2","0"],["-4","2"],["-4","1"],["4","3"],["15/4","-2"]],[["-4","2"],["-1","2"],["-2","2"],["-2","4"],["-13/4","
2"],["3","1"],["4","2"],["-4","-2"],["7/2","0"],["-1","1"],["3","-2"],["4","-4"]],[["3","3"],["3","-4"],["1","4"],["-1","0"],["-4","-2"],["-5/4","-1"]
,["-1","-4"],["-4","-1"],["-1","-1"],["-5/2","0"],["0","-3"],["-2","1"]],[["0","-3"],["-2","4"],["-4","3"],["4","2"],["-1","1"],["-2","1"],["3/4","-2"
],["4","-3"],["3","2"],["0","3"],["7/2","0"],["3","1"]],[["-4","-4"],["-4","4"],["-1","-1"],["0","0"],["-1","-3"],["-3","1"],["-3","3"],["15/4","2"],[
"4","4"],["-2","-1"],["3","-1"],["-9/2","0"]]],"tau":"15/16","f":[[[-0.41298658464985,-0.66230522865338],[0.06555287108429,-0.35798647238396],[-0.5059
1362846106,0.02452389459149],[0.00837321992619,0.04149987951599]],[[-0.4576351239029,0.09830506175055],[-0.32249611222909,0.51375672027175],[-0.165594
45456104,0.15220158085328],[0.34813273897445,-0.4910939315812]],[[-0.22841754722129,-0.23583135085172],[0.47780117374255,0.31944895312867],[-0.1719804
0467268,-0.55336125155223],[0.45232241658061,-0.1465806942948]],[[0.4758740163991,-0.36781748851973],[0.51401759306756,-0.20316832292558],[0.219187278
61395,0.16378503811807],[0.11391011590614,-0.49489255996488]],[[-0.07090922777882,-0.78710098797698],[0.24422130913466,0.06274299386023],[0.0456889470
5382,0.432353662186],[-0.23773556586197,-0.25754187361135]],[[0.47530144004573,0.3040491775842],[-0.65502958139892,-0.2277967714044],[-0.3144849577915
5,0.28440453766754],[-0.12679010313707,0.06946263135211]],[[-0.15335724718292,0.29439023615149],[-0.50847261811104,0.24949261129871],[0.05934872092304
,-0.52022779110871],[-0.54264605114764,0.0200253586889]],[[0.23602900295172,-0.330468567441],[0.3851056081889,0.47112473792836],[-0.41000143538093,-0.
23924216244354],[-0.39263744320896,-0.29208532389995]],[[0.272680216882,-0.27430371662746],[-0.24373836996819,-0.44941398208195],[0.26250026613999,0.0
7704613807722],[0.34261519555094,-0.62991585211158]],[[0.02956229787136,0.3466502751636],[0.12693469512505,-0.21439403944167],[-0.71577889982162,-0.52
885685174726],[0.15764696396689,0.00093165503497]],[[0.09966864351753,0.5006462656587],[0.37002017633174,-0.13638290525249],[0.43172179437252,0.225464
59278075],[0.58804925329162,-0.02973778426237]],[[0.02835375884055,-0.54338120116541],[-0.11588148690555,0.22843467433797],[0.00931969168082,-0.222036
14926433],[0.58870445146868,0.49230293084656]],[[-0.06193456967767,0.02804825187257],[0.321539648035,-0.28019231477349],[0.24312528005401,-0.851651437
34872],[0.15460394871352,0.07182946910448]]]},{"kind":"W","d":4,"W":[[["-9/4","0"],["-2","2"],["-2","-2"],["3","-4"],["-3","-1"],["-2","3"],["-4","-1"
],["-1","-4"],["2","4"],["-1","4"],["4","4"],["3","-4"]],[["-2","-2"],["7/4","0"],["-1","-4"],["-4","2"],["1","3"],["0","1"],["-4","-1"],["4","2"],["-
3","-1"],["-3","-1"],["-2","-3"],["2","-3"]],[["-2","2"],["-1","4"],["-13/4","0"],["-4","-2"],["-2","3"],["-4","-2"],["-1","1"],["4","-3"],["2","-1"],
["-2","-1"],["3","-4"],["-4","2"]],[["3","4"],["-4","-2"],["-4","2"],["15/4","0"],["4","-4"],["4","4"],["1","-4"],["2","0"],["3","4"],["-2","3"],["-2"
,"-1"],["-3","1"]],[["-3","1"],["1","-3"],["-2","-3"],["4","4"],["-7/2","0"],["0","-2"],["-4","0"],["-2","4"],["-3/2","1"],["2","1"],["-3","-3"],["-4"
,"-4"]],[["-2","-3"],["0","-1"],["-4","2"],["4","-4"],["0","2"],["-1/2","0"],["-2","2"],["-4","4"],["0","4"],["-5/2","1"],["-2","2"],["-4","1"]],[["-4
","1"],["-4","1"],["-1","-1"],["1","4"],["-4","0"],["-2","-2"],["1/2","0"],["-3","-1"],["-1","4"],["2","1"],["5/2","-2"],["-4","0"]],[["-1","4"],["4",
"-2"],["4","3"],["2","0"],["-2","-4"],["-4","-4"],["-3","1"],["7/2","0"],["-3","0"],["0","-3"],["-2","-1"],["3/2","-3"]],[["2","-4"],["-3","1"],["2","
1"],["3","-4"],["-3/2","-1"],["0","-4"],["-1","-4"],["-3","0"],["-1/4","0"],["-1","3"],["3","-2"],["0","-4"]],[["-1","-4"],["-3","1"],["-2","1"],["-2"
,"-3"],["2","-1"],["-5/2","-1"],["2","-1"],["0","3"],["-1","-3"],["7/4","0"],["-3","-3"],["4","2"]],[["4","-4"],["-2","3"],["3","4"],["-2","1"],["-3",
"3"],["-2","-2"],["5/2","2"],["-2","1"],["3","2"],["-3","3"],["11/4","0"],["-4","-2"]],[["3","4"],["2","3"],["-4","-2"],["-3","-1"],["-4","4"],["-4","
-1"],["-4","0"],["3/2","3"],["0","4"],["4","-2"],["-4","2"],["-17/4","0"]]],"tau":"11/16","f":[[[0.09196167134767,-0.26801186658131],[0.02128340390149
,-0.0122152594642],[-0.33300915818787,-0.24600413705318],[-0.19336564771932,0.84279717959124]],[[0.00226678654773,-0.2883179154267],[-0.12625907743551
,-0.11932781161082],[0.49136634669752,0.40891426620957],[0.23731200167967,0.64939849872498]],[[0.71544149439709,-0.21813374532393],[-0.18524337142831,
0.57906269954941],[-0.06716891319258,-0.19385913840131],[0.05401905823296,0.16100103566339]],[[-0.35829022544229,0.29401980350416],[0.7407119252905,0.
27964228162077],[0.12013904200509,0.2613870497533],[0.27411455014215,-0.02076395362136]],[[0.13472973678187,-0.15865316347701],[-0.22512983476727,-0.0
4378888995521],[-0.47020604908142,-0.70598484923858],[0.29520897333839,-0.31212095167242]],[[-0.09457666118694,-0.54699907890374],[0.46454540787965,0.
04657180701693],[-0.15410860445087,-0.37927046135508],[0.27747785493217,-0.47883858328903]],[[-0.29405269375822,-0.68881829051026],[-0.46544276126529,
0.16847033833214],[0.20005325002968,0.38749667504174],[0.06217651049244,0.00150418322997]],[[0.55954335313413,-0.35039488089961],[0.11136973379283,-0.
3331613330376],[0.22008119641464,0.26721576657438],[0.14590212957629,-0.54736417642203]],[[0.00364549361063,0.53504154229075],[-0.19953833558327,0.627
9014378052],[-0.09116287583703,-0.43203803186924],[-0.0902551459712,-0.27663689766133]],[[0.29556331506702,-0.13232430719156],[0.33522194505483,0.4282
5828791566],[0.46523500179595,0.18144064600786],[-0.59022754640176,-0.04025940196778]],[[-0.22450310189949,-0.13041175948566],[-0.52945474034226,0.096
64267356909],[-0.09400602503769,0.60079814387319],[-0.1228200291125,-0.50798494054828]],[[0.10468896534716,-0.00508780513032],[-0.1535957078491,0.5627
907637228],[0.09600111940645,0.67886208549934],[0.3476201594733,-0.24037372619337]],[[-0.04640794405661,-0.52343942667064],[-0.12785724958858,0.526763
68490009],[-0.10515154814354,-0.60073774642151],[-0.11845079222347,-0.20989696306123]]]}]""".replace("\n", "")

if __name__ == "__main__":
    sys.exit(main())
