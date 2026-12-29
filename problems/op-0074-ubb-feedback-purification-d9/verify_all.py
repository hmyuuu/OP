#!/usr/bin/env python3
"""Verifier for proof.md (OP-0074, nine-level unbiased-basis purification).

Usage: python3 -I -B verify_all.py        (Python 3.9+ standard library only, single thread)

Every accepted inequality is decided in exact rational / algebraic arithmetic.
Floating point is used only (a) to propose certificates, which are then checked exactly,
and (b) in the one check marked "floating point".
Scope: PARTIAL RESULT.  This program does not decide whether S(9) = 80/3.
"""
import cmath
import math
import sys
from fractions import Fraction as Fr
from itertools import combinations, permutations

COUNT = CONTROLS = 0


class Reject(Exception):
    pass


def check(name, ok, detail=""):
    global COUNT
    COUNT += 1
    print(f"[{'PASS' if ok else 'FAIL'}] {COUNT:2d} {name}" + (f": {detail}" if detail else ""))
    if not ok:
        print("VERIFICATION FAILED")
        sys.exit(1)


def rejects(name, fn):
    global CONTROLS
    CONTROLS += 1
    try:
        fn()
    except Reject as e:
        check("control rejected - " + name, True, str(e))
    else:
        check("control rejected - " + name, False, "it was accepted")


# ------------------------------------------------ field Q(sqrt3, sqrt31, i), basis of dimension 8
# index bits: 1 = sqrt3, 2 = sqrt31, 4 = i
SQ = {1: 3, 2: 31, 4: -1}
MUL = {}
for _p in range(8):
    for _q in range(8):
        _c = 1
        for _b in (1, 2, 4):
            if _p & _q & _b:
                _c *= SQ[_b]
        MUL[_p, _q] = (_p ^ _q, _c)


class E:
    __slots__ = ("v",)

    def __init__(self, v):
        self.v = {k: Fr(c) for k, c in v.items() if c}

    def __add__(self, o):
        r = dict(self.v)
        for k, c in o.v.items():
            r[k] = r.get(k, 0) + c
        return E(r)

    def __mul__(self, o):
        r = {}
        for p, a in self.v.items():
            for q, b in o.v.items():
                k, c = MUL[p, q]
                r[k] = r.get(k, 0) + a * b * c
        return E(r)

    def times(self, c):
        return E({k: a * c for k, a in self.v.items()})

    def __sub__(self, o):
        return self + o.times(-1)

    def conj(self):
        return E({k: (-a if k & 4 else a) for k, a in self.v.items()})

    def zero(self):
        return not self.v

    def __eq__(self, o):
        return (self - o).zero()


def rat(c):
    return E({0: Fr(c)})


ONE = rat(1)
OM = E({0: Fr(-1, 2), 5: Fr(1, 2)})         # omega = (-1 + i sqrt3)/2
OMP = [ONE, OM, OM * OM]
SCALE = 1 << 200


def sqrt_iv(q):
    """rational lower and upper bounds of sqrt(q), q >= 0 rational"""
    q = Fr(q)
    lo = math.isqrt(q.numerator * SCALE * SCALE // q.denominator)
    return Fr(lo, SCALE), Fr(lo + 1, SCALE)


ROOT = {0: (Fr(1), Fr(1)), 1: sqrt_iv(3), 2: sqrt_iv(31), 3: sqrt_iv(93)}


def bounds(a):
    """rational enclosure of a real field element"""
    lo = hi = Fr(0)
    for k, c in a.v.items():
        if k & 4:
            raise Reject("not a real number")
        l, h = ROOT[k]
        lo += c * (l if c > 0 else h)
        hi += c * (h if c > 0 else l)
    return lo, hi


def sign(a):
    if a.zero():
        return 0
    lo, hi = bounds(a)
    if lo > 0:
        return 1
    if hi < 0:
        return -1
    raise Reject("sign not resolved")


# ------------------------------------------------ Hadamard matrices and weights
def family(u):
    """H[3a+b][3g+k] = omega^(b g + a k) u[a][g]:  the Fourier family of order 9 up to equivalence"""
    return [[OMP[(b * g + a * k) % 3] * u[a][g] for g in range(3) for k in range(3)]
            for a in range(3) for b in range(3)]


def weights(H, x):
    """exact |X_ij|^2; rejects unless H is a complex Hadamard matrix and x is a level order"""
    if sorted(x) != list(range(-4, 5)):
        raise Reject("levels are not -4,...,4")
    C = [[z.conj() for z in r] for r in H]
    if any(H[r][c] * C[r][c] != ONE for r in range(9) for c in range(9)):
        raise Reject("an entry does not have modulus 1")
    w = [[rat(0)] * 9 for _ in range(9)]
    for i, j in combinations(range(9), 2):
        g = s = rat(0)
        for r in range(9):
            t = C[r][i] * H[r][j]
            g, s = g + t, s + t.times(x[r])
        if not g.zero():
            raise Reject("columns are not orthogonal")
        w[i][j] = w[j][i] = (s * s.conj()).times(Fr(1, 81))
    return w


def partial_sums(w, order):
    if sorted(order) != list(range(9)):
        raise Reject("column order is not a permutation")
    s, out = rat(0), {}
    for M in range(2, 10):
        for a in range(M - 1):
            s = s + w[order[a]][order[M - 1]]
        out[M] = s
    return out


def single_protocol(H, x, order, target):
    """W(M) >= (M-1) target for M = 2..9, exactly; returns the signs"""
    W = partial_sums(weights(H, x), order)
    sg = {M: sign(W[M] - target.times(M - 1)) for M in W}
    for M in sg:
        if sg[M] < 0:
            raise Reject(f"condition M={M} fails")
    return sg, W


VSTAR = E({0: Fr(151, 81), 3: Fr(12, 81)})          # (151 + 12 sqrt93)/81


# ------------------------------------------------ level partitions
def partitions():
    R = tuple(range(-4, 5))
    for a in combinations(R, 3):
        if a[0] != -4:
            continue
        B = [v for v in R if v not in a]
        for b in combinations(B, 3):
            if b[0] == B[0]:
                yield a, b, tuple(v for v in B if v not in b)


def data(T):
    """81 t and the three |z_a|^2, rational"""
    t81 = Fr(3 * sum(sum(c) ** 2 for c in T), 2)
    z2 = tuple(Fr(3 * sum(v * v for v in c) - sum(c) ** 2, 2) for c in T)
    return t81, z2


# ------------------------------------------------ certified maximum over phases
def psd3(e, P2, ReP3):
    """[[e0,-P,-P*],[-P*,e1,-P],[-P,-P*,e2]] >= 0, tested by all principal minors"""
    return (min(e) >= 0 and min(e[0] * e[1], e[1] * e[2], e[2] * e[0]) >= P2
            and e[0] * e[1] * e[2] - P2 * sum(e) - 2 * ReP3 >= 0)


def zw(n):
    """P = n0 + n1 w + n2 w^2: exact |P|^2 and Re P^3"""
    a, b = n[0] - n[2], n[1] - n[2]                       # a + b w
    c, d = a * a - b * b, 2 * a * b - b * b               # P^2 = c + d w
    e, f = a * c - b * d, a * d + b * c - b * d           # P^3 = e + f w
    return a * a - a * b + b * b, Fr(2 * e - f, 2)


def propose(z2, n, slack=1e-7):
    """floating-point proposal of the diagonal e for the dual certificate"""
    z = [math.sqrt(v) for v in z2]
    P = sum(n[d] * cmath.exp(2j * math.pi * d / 3) for d in range(3))
    G = 24
    val = lambda a, b: (P * (z[0] * z[1] * cmath.exp(1j * a) + z[1] * z[2] * cmath.exp(1j * b)
                             + z[2] * z[0] * cmath.exp(-1j * (a + b)))).real
    grid = lambda i, c: 2 * math.pi * (i + c) / G           # shifted, so that no start is a symmetric saddle
    _, a, b = max((val(grid(i, .137), grid(j, .291)), grid(i, .137), grid(j, .291)) for i in range(G) for j in range(G))
    top = val(a, b)
    for _ in range(200):                                   # safeguarded Newton ascent
        U = P * z[0] * z[1] * cmath.exp(1j * a)
        V = P * z[1] * z[2] * cmath.exp(1j * b)
        W = P * z[2] * z[0] * cmath.exp(-1j * (a + b))
        g1, g2 = W.imag - U.imag, W.imag - V.imag
        h11, h22, h12 = U.real + W.real, V.real + W.real, W.real
        shift = 0.0
        while True:                                       # solve (minus Hessian + shift) step = gradient
            m11, m22 = h11 + shift, h22 + shift
            D = m11 * m22 - h12 * h12
            if m11 > 0 and D > 1e-9:
                da, db = (m22 * g1 - h12 * g2) / D, (m11 * g2 - h12 * g1) / D
                if val(a + da, b + db) >= top - 1e-13 * (1 + abs(top)):
                    break
            shift = 2 * shift + 0.01
            if shift > 1e9:
                da = db = 0.0
                break
        a, b = a + da, b + db
        top = max(top, val(a, b))
        if abs(da) + abs(db) < 1e-13:
            break
    y = [z[0], z[1] * cmath.exp(1j * a), z[2] * cmath.exp(1j * (a + b))]
    e = []
    for r in range(3):
        Ny = P * y[(r + 1) % 3] + P.conjugate() * y[(r + 2) % 3]
        e.append(Fr((y[r].conjugate() * Ny).real / z2[r] + slack))
    return e


CACHE = {}


def phase_max(z2, n, slack=1e-7):
    """exact upper bound of Re(P Z) over all phases; certificate checked exactly"""
    P2, P3 = zw(n)
    if P2 == 0:
        return Fr(0)
    key = (tuple(sorted(z2)), P2, P3, slack)
    if key not in CACHE:
        zz = key[0]
        e = propose([float(v) for v in zz], n, slack)
        if not psd3(e, P2, P3):
            raise Reject("dual certificate is not positive semidefinite")
        CACHE[key] = sum(a * b for a, b in zip(e, zz)) / 2
    return CACHE[key]


def block_signatures():
    """(n_t, counts[e][Delta]) for all unordered pairs of disjoint 4-subsets of the nine columns"""
    sig = set()
    cols = [(g, k) for g in range(3) for k in range(3)]
    for h in range(9):
        rest = [c for i, c in enumerate(cols) if i != h]
        for B in combinations(rest, 4):
            if rest[0] not in B:
                continue
            nt, cnt = 0, [[0] * 3 for _ in range(3)]
            for S in (B, [c for c in rest if c not in B]):
                for (g, k), (g2, k2) in combinations(S, 2):
                    if g == g2:
                        nt += 1
                    elif (g2 - g) % 3 == 1:
                        cnt[g][(k2 - k) % 3] += 1
                    else:
                        cnt[g2][(k - k2) % 3] += 1
            sig.add((nt, tuple(sorted(map(tuple, cnt)))))
    return sig


def block_bound(slack=1e-7):
    best = Fr(0)
    sigs = block_signatures()
    for t81, z2 in {(t, tuple(sorted(z))) for t, z in map(data, partitions())}:
        for nt, cnt in sigs:
            v = nt * t81 + sum(sum(n) * sum(z2) + 2 * phase_max(z2, n, slack) for n in cnt)
            best = max(best, v / 81)
    return best, len(sigs)


# ------------------------------------------------ certified matrix outside the family
B_LEVELS = [-4, -2, 0, 2, 4, 3, 1, -1, -3]
B_TURNS = [[0] * 9] + [[0.0] + r for r in [
    [0.92644503472536410, 0.51721407974716416, 0.52990713105974230, 0.20106800216087306, 0.36548756661030762, 0.21376105347345101, 0.73097513322061525, 0.80453009849525114],
    [0.71268398125191335, 0.15172651313685659, 0.36548756661030757, 0.54826441680247839, 0.45687599170639293, 0.76202547027592948, 0.91375198341278607, 0.20106800216087306],
    [0.49892292777846209, 0.78623894652654902, 0.20106800216087284, 0.89546083144408417, 0.54826441680247862, 0.31028988707840810, 0.09652883360495679, 0.59760590582649487],
    [0.42536796250382625, 0.30345302627371318, 0.73097513322061525, 0.09652883360495679, 0.91375198341278629, 0.52405094055185897, 0.82750396682557170, 0.40213600432174612],
    [0.51161597909104028, 0.31614607758629121, 0.92644503472536432, 0.49892292777846237, 0.71268398125191323, 0.10922188491753504, 0.42536796250382602, 0.91375198341278674],
    [0.31614607758629137, 0.59076904502180017, 0.51721407974716405, 0.78623894652654913, 0.15172651313685614, 0.71268398125191323, 0.30345302627371318, 0.98730694868742308],
    [0.10922188491753504, 0.71268398125191323, 0.21376105347345131, 0.31028988707840810, 0.76202547027592926, 0.81136695929994573, 0.52405094055185941, 0.41482905563432482],
    [0.91375198341278607, 0.98730694868742197, 0.80453009849525103, 0.59760590582649487, 0.20106800216087262, 0.41482905563432304, 0.40213600432174523, 0.48838402090895983]]]
BITS = 60


def certify_near(turns, x):
    """Proves that a complex Hadamard matrix 3U exists near the given phases (proof.md, Section 7).
    Returns (eta, w_approx, w_err): |U-U0| <= eta and | |X_ij|^2 - w_approx | <= w_err."""
    S = 1 << BITS
    R0 = [[0] * 9 for _ in range(9)]
    I0 = [[0] * 9 for _ in range(9)]
    for r in range(9):
        for c in range(9):
            z = cmath.exp(2j * math.pi * turns[r][c]) / 3
            R0[r][c], I0[r][c] = round(Fr(z.real) * S), round(Fr(z.imag) * S)
    # delta >= ||U0* U0 - 1||_F ; polar factor U1 satisfies ||U1 - U0|| <= delta
    d2 = 0
    for a in range(9):
        for b in range(9):
            re = sum(R0[r][a] * R0[r][b] + I0[r][a] * I0[r][b] for r in range(9)) - (S * S if a == b else 0)
            im = sum(R0[r][a] * I0[r][b] - I0[r][a] * R0[r][b] for r in range(9))
            d2 += re * re + im * im
    delta = sqrt_iv(Fr(d2, S ** 4))[1]
    if delta > Fr(1, 10 ** 6):
        raise Reject(f"start is not close to unitary, defect {float(delta):.1e}")
    # residual F_ij = |U0_ij|^2 - 1/9 on the 8x8 corner
    f2 = sum((Fr(R0[i][j] ** 2 + I0[i][j] ** 2, S * S) - Fr(1, 9)) ** 2 for i in range(8) for j in range(8))
    eps = sqrt_iv(f2)[1] + 24 * delta
    # exact Jacobian: generators A = E_ab+E_ba and i(E_ab-E_ba); d|U_ij|^2 = 2 Re(conj(U_ij) (U iA)_ij)
    J = [[0] * 72 for _ in range(64)]
    for n, (a, b) in enumerate(combinations(range(9), 2)):
        for i in range(8):
            ar, ai, br, bi = R0[i][a], I0[i][a], R0[i][b], I0[i][b]
            # (U iA)_ia = i U_ib, (U iA)_ib = i U_ia   for the symmetric generator
            s = 2 * (ai * br - ar * bi)                  # 2 Re(conj(U_ia) i U_ib) = -2 Im(conj(U_ia) U_ib)
            q = 2 * (ar * br + ai * bi)                  # 2 Re(conj(U_ia) U_ib)
            # antisymmetric: iA = -(E_ab - E_ba): (U iA)_ia = U_ib, (U iA)_ib = -U_ia
            if a < 8:
                J[i * 8 + a][2 * n], J[i * 8 + a][2 * n + 1] = s, q
            if b < 8:
                J[i * 8 + b][2 * n], J[i * 8 + b][2 * n + 1] = -s, -q
    # floating-point right inverse L = J^T (J J^T)^{-1}, rounded to 2^-40
    Jf = [[v / S / S for v in r] for r in J]
    A = [[sum(p * q for p, q in zip(u, v)) for v in Jf] + [float(i == j) for j in range(64)] for i, u in enumerate(Jf)]
    for c in range(64):
        p = max(range(c, 64), key=lambda r: abs(A[r][c]))
        if abs(A[p][c]) < 1e-10:
            raise Reject("Jacobian has no right inverse")
        A[c], A[p] = A[p], A[c]
        inv = 1 / A[c][c]
        A[c] = [v * inv for v in A[c]]
        for r in range(64):
            if r != c and A[r][c]:
                m = A[r][c]
                A[r] = [u - m * v for u, v in zip(A[r], A[c])]
    K = 1 << 40
    L = [[round(sum(Jf[m][n] * A[m][64 + j] for m in range(64)) * K) for j in range(64)] for n in range(72)]
    LT = list(zip(*L))
    normL = sqrt_iv(Fr(sum(v * v for r in L for v in r), K * K))[1]
    q2 = 0
    for i in range(64):
        for j in range(64):
            q2 += (sum(p * q for p, q in zip(J[i], LT[j])) - (S * S * K if i == j else 0)) ** 2
    lam = sqrt_iv(2)[1] * normL                          # ||A||_F <= lam |z|
    q = sqrt_iv(Fr(q2, (S * S * K) ** 2))[1] + 40 * delta * lam
    rho = 2 * eps
    # Brouwer: z -> z - G(z) maps the ball of radius rho into itself
    if not eps + q * rho + 16 * (lam * rho) ** 2 <= rho:
        raise Reject(f"fixed-point test fails, eps={float(eps):.1e}, q={float(q):.1e}")
    eta = delta + lam * rho
    if eta > Fr(1, 10 ** 6):
        raise Reject("enclosure too wide")
    w = [[Fr(0)] * 9 for _ in range(9)]
    for i, j in combinations(range(9), 2):
        re = sum(x[r] * (R0[r][i] * R0[r][j] + I0[r][i] * I0[r][j]) for r in range(9))
        im = sum(x[r] * (R0[r][i] * I0[r][j] - I0[r][i] * R0[r][j]) for r in range(9))
        w[i][j] = w[j][i] = Fr(re * re + im * im, S ** 4)
    return eta, w, 100 * eta, float(q), float(normL)


# ------------------------------------------------ the mixture for the lower bound on S(9)
def rational_phase(m):
    t = Fr(m, 10 ** 6)                                   # exp(2 i arctan t)
    return E({0: (1 - t * t) / (1 + t * t), 4: 2 * t / (1 + t * t)})


MEMBER_1 = ([[0, 0, 0], [0, 377587, -357207], [0, 849349, -834018]], [-4, 2, 1, -2, 4, -1, 0, 3, -3], [0, 3, 6, 5, 7, 2, 8, 4, 1])
MEMBER_2 = ([[0, 0, 0], [0, 145905, 298154], [0, 1266178, -4198259]], [-4, 4, 0, -2, 3, -1, 2, 1, -3], [0, 3, 6, 1, 4, 7, 2, 8, 5])


def mixture(items, target):
    """items: (probability, lower-bound weight array, order).  W(M) >= (M-1) target for M=2..9."""
    if any(p < 0 for p, *_ in items) or sum(p for p, *_ in items) != 1:
        raise Reject("probabilities are not a distribution")
    out = []
    for M in range(2, 10):
        s = sum(p * sum(w[o[a]][o[b]] for a, b in combinations(range(M), 2)) for p, w, o in items)
        out.append(s - (M - 1) * target)
        if out[-1] < 0:
            raise Reject(f"condition M={M} fails by {float(-out[-1]):.2e}")
    return out


def with_reversal(items):
    return [(p / 2, w, oo) for p, w, o in items for oo in (o, o[::-1])]


# ------------------------------------------------ floating-point check of Lemma 1
def weak_step(U, x, lam, dt):
    """max error of d Tr(rho^k)/dt, k=2,3, for one weak measurement step with either outcome"""
    n = len(lam)
    X = [[sum(U[r][i].conjugate() * x[r] * U[r][j] for r in range(n)) for j in range(n)] for i in range(n)]
    mm = lambda A, B: [[sum(a * b for a, b in zip(r, c)) for c in zip(*B)] for r in A]
    X2 = mm(X, X)
    dl = [8 * sum(abs(X[i][j]) ** 2 * lam[i] * lam[j] / (lam[i] - lam[j]) for j in range(n) if j != i) for i in range(n)]
    worst = 0
    for s in (1, -1):
        K = [[(i == j) + s * math.sqrt(2 * dt) * X[i][j] - dt * X2[i][j] for j in range(n)] for i in range(n)]
        Kl = [[K[i][j] * lam[j] for j in range(n)] for i in range(n)]
        R = mm(Kl, [[K[j][i].conjugate() for j in range(n)] for i in range(n)])
        tr = sum(R[i][i].real for i in range(n))
        R = [[v / tr for v in r] for r in R]
        P = R
        for k in (2, 3):
            P = mm(P, R)
            got = (sum(P[i][i].real for i in range(n)) - sum(l ** k for l in lam)) / dt
            worst = max(worst, abs(got - sum(k * l ** (k - 1) * d for l, d in zip(lam, dl))))
    return worst


def to_c(a):
    r = [1, math.sqrt(3), math.sqrt(31), math.sqrt(93)]
    return sum(float(c) * r[k & 3] * (1j if k & 4 else 1) for k, c in a.v.items())


# ------------------------------------------------ main
def main():
    print("Part A. The Fourier family F9(4) and its weight arrays (Lemma 3)")
    check("index identity: row 3b+a, column 3k+g of F9 has exponent 3(bg+ak)+ag mod 9",
          all(((3 * b + a) * (3 * k + g) - 3 * (b * g + a * k) - a * g) % 9 == 0
              for a in range(3) for b in range(3) for g in range(3) for k in range(3)))
    u = [[rational_phase(m) for m in r] for r in ((0, 0, 0), (0, 412345, -777777), (0, 1234567, 250001))]
    x = [3, -1, 0, 4, -4, 1, 2, -2, -3]
    w = weights(family(u), x)
    T = [tuple(x[3 * a:3 * a + 3]) for a in range(3)]
    t81, z2 = data(T)
    z = [rat(c[0]) + OMP[1].times(c[1]) + OMP[2].times(c[2]) for c in T]
    ok = all((z[a] * z[a].conj()) == rat(z2[a]) for a in range(3))
    for i, j in combinations(range(9), 2):
        (g, k), (g2, k2) = divmod(i, 3), divmod(j, 3)
        if g == g2:
            ok = ok and w[i][j] == rat(t81 / 81)
        else:
            if (g2 - g) % 3 != 1:
                g, k, g2, k2 = g2, k2, g, k
            f = [z[a] * u[a][g2] * u[a][g].conj() for a in range(3)]
            Z = f[1] * f[0].conj() + f[2] * f[1].conj() + f[0] * f[2].conj()
            PZ = OMP[(k2 - k) % 3] * Z
            ok = ok and w[i][j] == (rat(sum(z2)) + PZ + PZ.conj()).times(Fr(1, 81))
    check("weight formulas of Lemma 3 hold exactly for a generic member", ok)

    print("Part B. Every single weight in the family is at most v* = (151+12 sqrt93)/81 (Theorem 1, upper part)")
    v = bounds(VSTAR)
    P = list(partitions())
    check("number of level partitions into three triples", len(P) == 280 == len(set(P)), "280")
    mt = max(data(T)[0] for T in P)
    check("same-group weights are at most 3", mt == 243 and 3 < v[0], f"max = {mt/81}, v* = {float(v[0]):.10f}")
    eq, second = [], Fr(0)
    for T in P:
        z2 = data(T)[1]
        hi = sum(z2) + 2 * sum(sqrt_iv(z2[a] * z2[b])[1] for a, b in ((0, 1), (1, 2), (0, 2)))
        if hi >= 81 * v[0]:
            eq.append(T)
        else:
            second = max(second, hi / 81)
    check("cross weights: exactly one partition is not strictly below v*", eq == [((-4, 1, 2), (-3, 0, 3), (-2, -1, 4))],
          f"{eq}, next value < {float(second)+1e-9:.9f}")
    z2 = sorted(data(eq[0])[1])
    r27 = E({1: 3})                                       # 3 sqrt3
    r31 = E({2: 1})
    s = r27 + r31 + r31
    check("for that partition the maximum equals v* exactly", z2 == [27, 31, 31] and s * s == VSTAR.times(81), "(sqrt27 + 2 sqrt31)^2 = 151 + 12 sqrt93")
    lo, hi = bounds(VSTAR.times(8))
    check("8 v* < 80/3", hi < Fr(80, 3), f"8 v* = {float(lo):.10f} < 26.6666...")

    print("Part C. One member of the family attains v* (Theorem 1, lower part)")
    x = [-4, 1, 2, -3, 3, 0, -2, -1, 4]
    order = [0, 3, 6, 1, 4, 7, 2, 5, 8]
    z = [rat(x[3 * a]) + OMP[1].times(x[3 * a + 1]) + OMP[2].times(x[3 * a + 2]) for a in range(3)]
    inv = {27: E({1: Fr(1, 9)}), 31: E({2: Fr(1, 31)})}
    n2 = [(c * c.conj()).v[0] for c in z]
    ph = [c.conj() * inv[int(n)] for c, n in zip(z, n2)]
    H = family([[ONE, p, p * p] for p in ph])
    sg, W = single_protocol(H, x, order, VSTAR)
    check("explicit matrix is complex Hadamard and W(M) >= (M-1) v* for M=2..9", True,
          "slacks " + ", ".join(f"{float(bounds(W[M]-VSTAR.times(M-1))[0]):.6f}" for M in W))
    check("condition M=2 is tight and all others are strict", sg[2] == 0 and all(sg[M] == 1 for M in range(3, 10)))
    check("total weight W(9) = 30 and W(8) = 70/3", W[9] == rat(30) and W[8] == rat(Fr(70, 3)))
    lam = [2.0 ** -k for k in range(9)]
    lam = [l / sum(lam) for l in lam]
    U = [[to_c(H[r][c]) / 3 for c in range(9)] for r in range(9)]
    e1, e2 = weak_step(U, x, lam, 1e-5), weak_step(U, x, lam, 1e-7)
    check("Lemma 1 agrees with a direct weak-measurement step for this matrix (floating point)", e2 < 1e-4 and e2 < e1 / 20, f"errors {e1:.1e}, {e2:.1e}")

    print("Part D. Two blocks of four columns inside the family (Theorem 2)")
    beta, ns = block_bound()
    B = Fr(19843, 1000)
    check("w(Q)+w(Q') < 19.843 < 20 for the whole family, all level orders, all disjoint Q, Q'", beta < B < 20,
          f"certified bound {float(beta):.6f}, {ns} block signatures, {len(CACHE)} exact dual certificates")
    frac = 1 - Fr(10, 3) / (Fr(70, 3) - B)
    check("a protocol mixture that reaches 80/3 needs probability > 4.49% outside the family", frac > Fr(449, 10000), f"{float(frac):.6f}")

    print("Part E. The family is not optimal: S(9) >= 26.407 (Theorem 3)")
    eta, wB, err, q, nl = certify_near(B_TURNS, B_LEVELS)
    check("a complex Hadamard matrix B exists within eta of the given phases", True, f"eta = {float(eta):.1e}, contraction defect {q:.1e}, |L| = {nl:.2f}")
    check("B is not equivalent to a member of the family", wB[0][1] - err > Fr(427, 100) > v[1], f"w_01 = {float(wB[0][1]):.6f} > v*")
    lowB = [[wB[i][j] - err if i != j else Fr(0) for j in range(9)] for i in range(9)]
    lows = []
    for tans, lev, order_ in (MEMBER_1, MEMBER_2):
        we = weights(family([[rational_phase(m) for m in r] for r in tans]), lev)
        lows.append(([[bounds(we[i][j])[0] for j in range(9)] for i in range(9)], order_))
    p1, p2 = Fr(97370, 100000), Fr(1637, 100000)
    items = [(p1, *lows[0]), (p2, *lows[1]), (1 - p1 - p2, lowB, list(range(9)))]
    S = Fr(26407, 1000)
    sl = mixture(with_reversal(items), S / 8)
    check("mixture of two family members and B: W(M) >= (M-1) 26.407/8 for M=2..9", True, "slacks " + ", ".join(f"{float(s):.6f}" for s in sl))
    check("26.407 > 8 v*, so S(9) is larger than the family value", S > hi, f"{float(S)} > {float(hi):.6f}")

    print("Part F. Negative controls")
    rejects("attaining protocol with target v* + 10^-12", lambda: single_protocol(H, x, order, VSTAR + rat(Fr(1, 10 ** 12))))
    F9u = [[OMP[0] for _ in range(3)] for _ in range(3)]
    rejects("F3 x F3 with the same levels and order", lambda: single_protocol(family(F9u), x, order, VSTAR))
    rejects("column order 0,1,2,...", lambda: single_protocol(H, x, list(range(9)), VSTAR))
    x_bad = x[:]
    x_bad[4], x_bad[5] = x_bad[5], x_bad[4]
    rejects("two levels exchanged", lambda: single_protocol(H, x_bad, order, VSTAR))
    H2 = [r[:] for r in H]
    H2[4][4] = H2[4][4] * OM
    rejects("one phase changed", lambda: weights(H2, x))
    H3 = [r[:] for r in H]
    H3[4][4] = H3[4][4].times(2)
    rejects("one entry of modulus 2", lambda: weights(H3, x))
    rejects("repeated level", lambda: weights(H, [4] + x[1:]))
    rejects("dual certificate with negative slack", lambda: block_bound(-1e-4))

    def smaller():
        if not beta < Fr(1984, 100):
            raise Reject("certified bound is not below 19.84")
    rejects("block bound claimed as 19.84", smaller)
    bad = [r[:] for r in B_TURNS]
    bad[3][5] += 1e-4
    rejects("matrix B with one phase moved by 10^-4 turns", lambda: certify_near(bad, B_LEVELS))
    f9 = [[r * c / 9 for c in range(9)] for r in range(9)]
    rejects("fixed-point certificate at F9, where the Jacobian is singular", lambda: certify_near(f9, B_LEVELS))
    q1 = p1 / (p1 + p2)
    rejects("mixture without B", lambda: mixture(with_reversal([(q1, *lows[0]), (1 - q1, *lows[1])]), S / 8))
    rejects("mixture at the limit 80/3", lambda: mixture(with_reversal(items), Fr(10, 3)))
    rejects("probabilities that do not sum to 1", lambda: mixture([(p1, *lows[0])], S / 8))

    print(f"ALL {COUNT} CHECKS PASSED ({CONTROLS} of them negative controls).")
    print("Proved: S = 8(151+12 sqrt93)/81 = 26.34309... for the Fourier family; 26.407 <= S(9) <= 80/3 in general.")
    print("PARTIAL RESULT: whether S(9) = 80/3 for all order-9 matrices is not decided.")


if __name__ == "__main__":
    main()
