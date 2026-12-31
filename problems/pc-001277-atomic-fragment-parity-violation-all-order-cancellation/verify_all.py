#!/usr/bin/env python3
"""verify_all.py -- PC-1277 (PC-001277) atomic-fragment model for molecular parity violation.

Standalone, zero-network, single-threaded, Python-stdlib-only verifier.
All checks use exact rational / Gaussian-rational arithmetic, or rigorous
interval arithmetic with outward-rounded dyadic endpoints.

Run:  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
Exit code 0 means every check (and every negative-control mutation) behaved
as stated in proof.md.

Contributor: Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu
"""
import sys
from fractions import Fraction as F
from math import floor, ceil

RESULTS = []


def check(name, cond):
    RESULTS.append((name, bool(cond)))
    print(("PASS  " if cond else "FAIL  ") + name)
    return bool(cond)


def mutation(name, caught):
    """A negative control: a deliberately wrong statement must be REJECTED."""
    RESULTS.append(("NEG " + name, bool(caught)))
    print(("PASS  " if caught else "FAIL  ") + "NEG-CONTROL caught: " + name)
    return bool(caught)


# ---------------------------------------------------------------------------
# 0. Exact arithmetic helpers
# ---------------------------------------------------------------------------
class G:
    """Gaussian rational re + i*im with Fraction parts."""
    __slots__ = ("re", "im")

    def __init__(self, re=0, im=0):
        self.re = re if isinstance(re, F) else F(re)
        self.im = im if isinstance(im, F) else F(im)

    def __add__(s, o):
        return G(s.re + o.re, s.im + o.im)

    def __sub__(s, o):
        return G(s.re - o.re, s.im - o.im)

    def __mul__(s, o):
        return G(s.re * o.re - s.im * o.im, s.re * o.im + s.im * o.re)

    def __neg__(s):
        return G(-s.re, -s.im)

    def conj(s):
        return G(s.re, -s.im)

    def inv(s):
        d = s.re * s.re + s.im * s.im
        return G(s.re / d, -s.im / d)

    def iszero(s):
        return s.re == 0 and s.im == 0

    def __eq__(s, o):
        return s.re == o.re and s.im == o.im


G0, G1, GI = G(0), G(1), G(0, 1)


class D:
    """Truncated ring Q(i)[lam, mu]/(lam^2, mu^2).  c[m], m = bitmask (1=lam, 2=mu)."""
    __slots__ = ("c",)

    def __init__(self, c=None):
        self.c = c if c is not None else [G0, G0, G0, G0]

    @staticmethod
    def const(g):
        return D([g, G0, G0, G0])

    def __add__(s, o):
        return D([s.c[k] + o.c[k] for k in range(4)])

    def __sub__(s, o):
        return D([s.c[k] - o.c[k] for k in range(4)])

    def __neg__(s):
        return D([-x for x in s.c])

    def __mul__(s, o):
        a, b = s.c, o.c
        return D([a[0] * b[0],
                  a[0] * b[1] + a[1] * b[0],
                  a[0] * b[2] + a[2] * b[0],
                  a[0] * b[3] + a[3] * b[0] + a[1] * b[2] + a[2] * b[1]])

    def inv(s):
        c0i = s.c[0].inv()
        x = D([G0, s.c[1] * c0i, s.c[2] * c0i, s.c[3] * c0i])
        one = D.const(G1)
        return D.const(c0i) * (one - x + x * x)

    def iszero(s):
        return all(g.iszero() for g in s.c)


# ---------------------------------------------------------------------------
# 0b. Sparse multivariate polynomials with Gaussian-integer/rational coeffs
# ---------------------------------------------------------------------------
def padd(p, q, sign=1):
    r = dict(p)
    for k, v in q.items():
        w = r.get(k, G0)
        w = w + v if sign == 1 else w - v
        if w.iszero():
            r.pop(k, None)
        else:
            r[k] = w
    return r


def pmul(p, q):
    r = {}
    for k1, v1 in p.items():
        for k2, v2 in q.items():
            k = tuple(a + b for a, b in zip(k1, k2))
            w = r.get(k, G0) + v1 * v2
            if w.iszero():
                r.pop(k, None)
            else:
                r[k] = w
    return r


def pvar(nv, i, c=G1):
    e = [0] * nv
    e[i] = 1
    return {tuple(e): c}


def pconst(nv, c):
    return {} if c.iszero() else {tuple([0] * nv): c}


def psubs_perm(p, perm):
    """rename variables: exponent position i -> perm[i]"""
    r = {}
    for k, v in p.items():
        kk = [0] * len(k)
        for i, e in enumerate(k):
            kk[perm[i]] += e
        r[tuple(kk)] = v
    return r


def psign(p, idx):
    """substitute x_j -> -x_j for j in idx"""
    r = {}
    for k, v in p.items():
        s = sum(k[j] for j in idx) % 2
        r[k] = -v if s else v
    return r


def sym_det(A, nv):
    n = len(A)
    level = {(): pconst(nv, G1)}
    for col in range(n):
        new = {}
        for rows, poly in level.items():
            for r in range(n):
                if r in rows or not A[r][col]:
                    continue
                sgn = -1 if sum(1 for x in rows if x > r) % 2 else 1
                term = pmul(poly, A[r][col])
                key = tuple(sorted(rows + (r,)))
                new[key] = padd(new.get(key, {}), term, sgn)
        level = new
    return level.get(tuple(range(n)), {})


def sym_pf(A, nv):
    memo = {}

    def pf(idx):
        if not idx:
            return pconst(nv, G1)
        if idx in memo:
            return memo[idx]
        i = idx[0]
        res = {}
        for k in range(1, len(idx)):
            j = idx[k]
            if not A[i][j]:
                continue
            rest = idx[1:k] + idx[k + 1:]
            res = padd(res, pmul(A[i][j], pf(rest)), 1 if k % 2 == 1 else -1)
        memo[idx] = res
        return res
    return pf(tuple(range(len(A))))


# Pauli matrices and Levi-Civita
SIG = [{(0, 1): G1, (1, 0): G1},
       {(0, 1): G(0, -1), (1, 0): G(0, 1)},
       {(0, 0): G1, (1, 1): G(-1)}]
EPS = {}
for (a, b, c), v in {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1,
                     (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}.items():
    EPS[(a, b, c)] = v


def levi(a, b, c):
    return EPS.get((a, b, c), 0)


# ---------------------------------------------------------------------------
# 1. Lemma P (Pfaffian identity on the heavy-atom s,p block)
# ---------------------------------------------------------------------------
print("=" * 78)
print("Section 1: Lemma P -- Kramers Pfaffian of M(x)1 + a*Y+ + b*Y- on {s,p}(x)spin")
print("=" * 78)

NV = 12  # m00 m01 m02 m03 m11 m12 m13 m22 m23 m33 a b
MIDX = {}
_c = 0
for i in range(4):
    for j in range(i, 4):
        MIDX[(i, j)] = _c
        MIDX[(j, i)] = _c
        _c += 1


def spatial_E(k):
    d = {}
    for l in range(3):
        for m in range(3):
            v = levi(k, l, m)
            if v:
                d[(1 + l, 1 + m)] = v
    return d


def spatial_B(k):
    return {(0, 1 + k): 1, (1 + k, 0): -1}


def build_block(mvar, nv, ia, ib):
    """8x8 symbolic matrix M(x)1 + a*Y+ + b*Y-,  Y+- = i*sum_k (E_k +- B_k)(x)sigma_k."""
    A = [[{} for _ in range(8)] for _ in range(8)]
    for i in range(4):
        for j in range(4):
            for s in range(2):
                A[2 * i + s][2 * j + s] = padd(A[2 * i + s][2 * j + s], pvar(nv, mvar(i, j)))
    for k in range(3):
        for sgn, vi in ((1, ia), (-1, ib)):
            sp = {}
            for key, v in spatial_E(k).items():
                sp[key] = sp.get(key, 0) + v
            for key, v in spatial_B(k).items():
                sp[key] = sp.get(key, 0) + sgn * v
            for (i, j), v in sp.items():
                if v == 0:
                    continue
                for (s, t), g in SIG[k].items():
                    coef = G(0, v) * g
                    A[2 * i + s][2 * j + t] = padd(A[2 * i + s][2 * j + t], pvar(nv, vi, coef))
    return A


Asym = build_block(lambda i, j: MIDX[(i, j)], NV, 10, 11)
detA = sym_det(Asym, NV)
swap_ab = list(range(NV))
swap_ab[10], swap_ab[11] = 11, 10
check("P1  det(M(x)1 + aY+ + bY-) has %d monomials, all coefficients real" % len(detA),
      all(v.im == 0 for v in detA.values()))
check("P2  det symmetric under a<->b for complex-symmetric M (exact symbolic identity)",
      padd(detA, psubs_perm(detA, swap_ab), -1) == {})

# C = 1 (x) sigma_y ;  C*A antisymmetric
CA = [[{} for _ in range(8)] for _ in range(8)]
for i in range(4):
    for s in range(2):
        for t in range(2):
            g = SIG[1].get((s, t))
            if not g:
                continue
            for j in range(8):
                if Asym[2 * i + t][j]:
                    CA[2 * i + s][j] = padd(CA[2 * i + s][j], pmul(pconst(NV, g), Asym[2 * i + t][j]))
check("P3  C*A is antisymmetric (C = 1 (x) sigma_y)",
      all(padd(CA[i][j], CA[j][i]) == {} for i in range(8) for j in range(8)))
PF = sym_pf(CA, NV)
check("P4  det A = Pf(C A)^2 (exact symbolic identity)", padd(pmul(PF, PF), detA, -1) == {})


def explicit_pf(c6=6, nv=NV):
    """Closed form of Lemma P (see proof.md, eq. (P)):
    Pf = det M - (a^2+b^2) e2(M) + 2ab[e2(T) + |v|^2 - m trT] + 2(a^3+b^3) trM
         + (a^2 b + a b^2)(6m - 2 trT) - 3(a^4+b^4) + c6*a^2 b^2 ,  c6 = 6."""
    m = lambda i, j: pvar(nv, MIDX[(i, j)])
    a, b = pvar(nv, 10), pvar(nv, 11)
    one = pconst(nv, G1)

    def sc(p, x):
        return pmul(pconst(nv, G(x)), p)
    # det M (Leibniz)
    from itertools import permutations
    detM = {}
    for perm in permutations(range(4)):
        inv = sum(1 for x in range(4) for y in range(x + 1, 4) if perm[x] > perm[y])
        t = one
        for r in range(4):
            t = pmul(t, m(r, perm[r]))
        detM = padd(detM, t, -1 if inv % 2 else 1)
    e2M = {}
    for i in range(4):
        for j in range(i + 1, 4):
            e2M = padd(e2M, padd(pmul(m(i, i), m(j, j)), pmul(m(i, j), m(i, j)), -1))
    e2T = {}
    for i in range(1, 4):
        for j in range(i + 1, 4):
            e2T = padd(e2T, padd(pmul(m(i, i), m(j, j)), pmul(m(i, j), m(i, j)), -1))
    trT = padd(padd(m(1, 1), m(2, 2)), m(3, 3))
    trM = padd(trT, m(0, 0))
    v2 = padd(padd(pmul(m(0, 1), m(0, 1)), pmul(m(0, 2), m(0, 2))), pmul(m(0, 3), m(0, 3)))
    a2, b2, ab = pmul(a, a), pmul(b, b), pmul(a, b)
    out = dict(detM)
    out = padd(out, pmul(sc(padd(a2, b2), -1), e2M))
    out = padd(out, pmul(sc(ab, 2), padd(padd(e2T, v2), pmul(m(0, 0), trT), -1)))
    out = padd(out, pmul(sc(padd(pmul(a2, a), pmul(b2, b)), 2), trM))
    out = padd(out, pmul(padd(pmul(a2, b), pmul(a, b2)), padd(sc(m(0, 0), 6), sc(trT, -2))))
    out = padd(out, sc(padd(pmul(a2, a2), pmul(b2, b2)), -3))
    out = padd(out, sc(pmul(a2, b2), c6))
    return out


check("P5  explicit closed form (P) of the Pfaffian matches exactly (%d monomials)" % len(PF),
      padd(PF, explicit_pf(), -1) == {})
check("P6  Pf is even in the s-p vector v=(m01,m02,m03)  [no pseudoscalar of degree<=4]",
      padd(PF, psign(PF, [1, 2, 3]), -1) == {})
check("P7  Pf symmetric under a<->b", padd(PF, psubs_perm(PF, swap_ab), -1) == {})

# Negative controls for Lemma P
NVG = 18  # 16 generic entries + a,b
Agen = build_block(lambda i, j: 4 * i + j, NVG, 16, 17)
detG = sym_det(Agen, NVG)
sw = list(range(NVG))
sw[16], sw[17] = 17, 16
mutation("M1  generic NON-symmetric M breaks a<->b symmetry of det",
         padd(detG, psubs_perm(detG, sw), -1) != {})
mutation("M2  closed form with a^2b^2 coefficient 5 instead of 6 is rejected",
         padd(PF, explicit_pf(c6=5), -1) != {})

# ---------------------------------------------------------------------------
# 2. Theorem K (first-order triple-product kernel)
# ---------------------------------------------------------------------------
print("=" * 78)
print("Section 2: Theorem K -- spin trace of <i|H_PV|a><a|V_SO|i> = triple products")
print("=" * 78)
# variables: si sa Pi(3) Pa(3) Qi(3) Qa(3)  -> 14
NK = 14
si, sa = pvar(NK, 0), pvar(NK, 1)
Pi = [pvar(NK, 2 + k) for k in range(3)]
Pa = [pvar(NK, 5 + k) for k in range(3)]
Qi = [pvar(NK, 8 + k) for k in range(3)]
Qa = [pvar(NK, 11 + k) for k in range(3)]


def spin_trace_term(Pi, Pa, Qi, Qa):
    """sum over spins of <i s|sum_k O_k s_k|a s'><a s'|sum_l L_l s_l|i s> with
    O_k = i(|s><p_k| - |p_k><s|) on channel P, L_l = -i eps_lmn |q_m><q_n| on channel Q.
    (W = 1, zeta/2 = 1)."""
    tot = {}
    for k in range(3):
        Oia = pmul(pconst(NK, GI), padd(pmul(si, Pa[k]), pmul(Pi[k], sa), -1))
        for l in range(3):
            Lai = {}
            for m in range(3):
                for n in range(3):
                    e = levi(l, m, n)
                    if e:
                        Lai = padd(Lai, pmul(pconst(NK, G(0, -e)), pmul(Qa[m], Qi[n])))
            tr = G0
            for s in range(2):
                for t in range(2):
                    x = SIG[k].get((s, t), G0) * SIG[l].get((t, s), G0)
                    tr = tr + x
            if tr.iszero():
                continue
            tot = padd(tot, pmul(pconst(NK, tr), pmul(Oia, Lai)))
    return tot


def triple(x, y, z):
    out = {}
    for k in range(3):
        for l in range(3):
            for m in range(3):
                e = levi(k, l, m)
                if e:
                    out = padd(out, pmul(pconst(NK, G(e)), pmul(x[k], pmul(y[l], z[m]))))
    return out


def kernel(Pi, Pa, Qi, Qa, sgn=-1):
    return pmul(pconst(NK, G(2)), padd(pmul(si, triple(Pa, Qa, Qi)),
                                       pmul(sa, triple(Pi, Qa, Qi)), sgn))


T = spin_trace_term(Pi, Pa, Qi, Qa)
check("K1  spin-summed product is real", all(v.im == 0 for v in T.values()))
check("K2  spin sum = 2*( s_i[P_a,Q_a,Q_i] - s_a[P_i,Q_a,Q_i] )  (exact identity)",
      padd(T, kernel(Pi, Pa, Qi, Qa), -1) == {})
Tsame = spin_trace_term(Pi, Pa, Pi, Pa)
check("K3  same channel (Q = P): every (i,a) term vanishes identically", Tsame == {})
mutation("M3  kernel with '+' instead of '-' between the two triple products is rejected",
         padd(T, kernel(Pi, Pa, Qi, Qa, sgn=+1), -1) != {})
mutation("M4  distinct channel (Q != P) gives a NON-zero (i,a) term", T != {})

# ---------------------------------------------------------------------------
# 3. Finite-model machinery: Kramers-reduced secular polynomial q(z)
# ---------------------------------------------------------------------------


class LCG:
    def __init__(self, seed):
        self.x = seed

    def nxt(self):
        self.x = (6364136223846793005 * self.x + 1442695040888963407) % (1 << 64)
        return self.x >> 33

    def rat(self, lo=-2, hi=2, den=7):
        span = (hi - lo) * den
        return F(lo) + F(self.nxt() % (span + 1), den)


def zeros(N):
    return [[D() for _ in range(N)] for _ in range(N)]


def add_spatial(H, i, j, g, mask=0):
    """H[i s][j s] += g on component `mask` (spin-diagonal)."""
    for s in range(2):
        H[2 * i + s][2 * j + s].c[mask] = H[2 * i + s][2 * j + s].c[mask] + g


def add_spin(H, i, j, g, k, mask=0):
    """H += g |i><j| (x) sigma_k  on component mask."""
    for (s, t), sg in SIG[k].items():
        H[2 * i + s][2 * j + t].c[mask] = H[2 * i + s][2 * j + t].c[mask] + g * sg


def add_SO(H, pidx, zeta, mask=0, pidx2=None):
    """(zeta/2) sum_k L_k (x) sigma_k with (L_k)_{lm} = -i eps_klm, between p-sets pidx,pidx2."""
    pidx2 = pidx if pidx2 is None else pidx2
    for k in range(3):
        for l in range(3):
            for m in range(3):
                e = levi(k, l, m)
                if e:
                    add_spin(H, pidx[l], pidx2[m], G(0, -e) * G(F(zeta) / 2), k, mask)


def add_PV(H, sidx, pidx, w=1, mask=1):
    """W * sum_k i(|s><p_k| - |p_k><s|) (x) sigma_k  (lam-component by default)."""
    for k in range(3):
        add_spin(H, sidx, pidx[k], G(0, F(w)), k, mask)
        add_spin(H, pidx[k], sidx, G(0, -F(w)), k, mask)


def is_hermitian(H):
    N = len(H)
    return all(H[i][j].c[m] == H[j][i].c[m].conj() for i in range(N) for j in range(N) for m in range(4))


def pfaffian_D(A):
    """Pfaffian of an antisymmetric matrix over ring D (destroys A)."""
    N = len(A)
    res = D.const(G1)
    idx = list(range(N))
    A = [row[:] for row in A]
    while N > 0:
        piv = None
        for j in range(1, N):
            if not A[0][j].c[0].iszero():
                piv = j
                break
        if piv is None:
            raise RuntimeError("no invertible pivot")
        if piv != 1:
            for row in A:
                row[1], row[piv] = row[piv], row[1]
            A[1], A[piv] = A[piv], A[1]
            res = -res
        a = A[0][1]
        res = res * a
        ainv = a.inv()
        x = [A[0][k] for k in range(2, N)]
        y = [A[1][k] for k in range(2, N)]
        B = []
        for r in range(2, N):
            row = []
            for c in range(2, N):
                v = A[r][c] + (y[r - 2] * x[c - 2] - x[r - 2] * y[c - 2]) * ainv
                row.append(v)
            B.append(row)
        A = B
        N -= 2
    return res


def secular_poly(H):
    """Return q = (q00, q10, q01, q11): real Fraction coefficient lists (low->high) of
    q(z) = Pf(C(z-H)) / Pf(C) expanded in lam, mu.  q^2 = det(z-H)."""
    N = len(H)
    n = N // 2
    zs = [F(k, 3) + F(1, 11) for k in range(n + 1)]
    vals = []
    for z in zs:
        A = zeros(N)
        for i in range(N):
            for j in range(N):
                # (z - H)
                v = D([-x for x in H[i][j].c])
                if i == j:
                    v.c[0] = v.c[0] + G(z)
                A[i][j] = v
        CA = zeros(N)
        for i in range(n):
            for s in range(2):
                for t in range(2):
                    g = SIG[1].get((s, t))
                    if g:
                        for j in range(N):
                            CA[2 * i + s][j] = CA[2 * i + s][j] + D.const(g) * A[2 * i + t][j]
        for i in range(N):
            for j in range(N):
                if not (CA[i][j] + CA[j][i]).iszero():
                    raise RuntimeError("C(z-H) not antisymmetric")
        vals.append(pfaffian_D(CA))
    # normalisation Pf(C) = (-i)^n
    normal = G1
    for _ in range(n):
        normal = normal * G(0, -1)
    ninv = normal.inv()
    out = []
    for m in range(4):
        ys = [v.c[m] * ninv for v in vals]
        coeffs = lagrange(zs, ys)
        for cf in coeffs:
            if cf.im != 0:
                raise RuntimeError("non-real secular coefficient")
        out.append([cf.re for cf in coeffs])
    return out


def lagrange(xs, ys):
    n = len(xs)
    coeffs = [G0] * n
    for i in range(n):
        num = [F(1)]
        den = F(1)
        for j in range(n):
            if j == i:
                continue
            num = [F(0)] + num
            for k in range(len(num) - 1):
                num[k] -= xs[j] * num[k + 1]
            den *= xs[i] - xs[j]
        for k in range(n):
            coeffs[k] = coeffs[k] + ys[i] * G(num[k] / den)
    return coeffs


def ptrim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def pderiv(p):
    return [k * p[k] for k in range(1, len(p))]


def peval(p, x):
    r = F(0)
    for c in reversed(p):
        r = r * x + c
    return r


def prem(a, b):
    a = ptrim(a)
    b = ptrim(b)
    while len(a) >= len(b) and a:
        f = a[-1] / b[-1]
        sh = len(a) - len(b)
        for k in range(len(b)):
            a[sh + k] -= f * b[k]
        a = ptrim(a[:-1] if a and a[-1] == 0 else a)
    return a


def sturm_seq(p):
    s = [ptrim(p), ptrim(pderiv(p))]
    while True:
        r = prem(s[-2], s[-1])
        if not r:
            break
        s.append([-c for c in r])
    return s


def sign_changes(seq, x):
    vals = [peval(p, x) for p in seq]
    vals = [v for v in vals if v != 0]
    return sum(1 for a, b in zip(vals, vals[1:]) if (a > 0) != (b > 0))


def isolate_roots(p, K=96):
    """Isolate all real roots of square-free p, return sorted list of (lo,hi) with width<=2^-K."""
    seq = sturm_seq(p)
    if len(ptrim(seq[-1])) != 1:
        raise RuntimeError("not square-free")
    lead = abs(p[-1])
    B = 1 + max(abs(c) for c in p[:-1]) / lead
    B = F(ceil(B))
    stack = [(-B, B)]
    out = []
    while stack:
        lo, hi = stack.pop()
        cnt = sign_changes(seq, lo) - sign_changes(seq, hi)
        if cnt == 0:
            continue
        if cnt == 1 and peval(p, lo) != 0 and peval(p, hi) != 0:
            out.append((lo, hi))
            continue
        mid = (lo + hi) / 2
        if peval(p, mid) == 0:
            mid += (hi - lo) / 7
        stack.append((lo, mid))
        stack.append((mid, hi))
    out.sort()
    ref = []
    eps = F(1, 1 << K)
    for lo, hi in out:
        slo = peval(p, lo) > 0
        while hi - lo > eps:
            mid = (lo + hi) / 2
            v = peval(p, mid)
            if v == 0:
                lo = hi = mid
                break
            if (v > 0) == slo:
                lo = mid
            else:
                hi = mid
        ref.append((lo, hi))
    return ref, len(seq)


# --- outward-rounded dyadic interval arithmetic ---
PREC = 1 << 140


def rd(x):
    return F(floor(x * PREC), PREC)


def ru(x):
    return F(ceil(x * PREC), PREC)


def iadd(a, b):
    return (rd(a[0] + b[0]), ru(a[1] + b[1]))


def imul(a, b):
    ps = [a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1]]
    return (rd(min(ps)), ru(max(ps)))


def idiv(a, b):
    if b[0] <= 0 <= b[1]:
        raise RuntimeError("interval division by zero")
    return imul(a, (rd(1 / b[1]), ru(1 / b[0])))


def ineg(a):
    return (-a[1], -a[0])


def ipoly(p, X):
    r = (F(0), F(0))
    for c in reversed(p):
        r = iadd(imul(r, X), (rd(c), ru(c)))
    return r


def epv_enclosure(q, npairs, want_mu=False):
    """Certified enclosure of E_PV = dE_N/dlam (N = 2*npairs) and, optionally, d/dmu of it."""
    q00, q10, q01, q11 = [ptrim(x) for x in q]
    roots, _ = isolate_roots(q00)
    if len(roots) != len(q00) - 1:
        raise RuntimeError("not all roots real")
    d0 = pderiv(q00)
    dd0 = pderiv(d0)
    d10 = pderiv(q10)
    d01 = pderiv(q01)
    E = (F(0), F(0))
    dE = (F(0), F(0))
    for (lo, hi) in roots[:npairs]:
        X = (lo, hi)
        qz = ipoly(d0, X)
        g = ineg(idiv(ipoly(q10, X), qz))
        E = iadd(E, iadd(g, g))
        if want_mu:
            qz2 = imul(qz, qz)
            # d_mu g = -(q11 q00' - q10 q01')/q00'^2
            dmu = ineg(idiv(iadd(imul(ipoly(q11, X), qz), ineg(imul(ipoly(q10, X), ipoly(d01, X)))), qz2))
            # d_z g = -(q10' q00' - q10 q00'')/q00'^2
            dz = ineg(idiv(iadd(imul(ipoly(d10, X), qz), ineg(imul(ipoly(q10, X), ipoly(dd0, X)))), qz2))
            ep = ineg(idiv(ipoly(q01, X), qz))
            term = iadd(dmu, imul(dz, ep))
            dE = iadd(dE, iadd(term, term))
    gap_ok = roots[npairs - 1][1] < roots[npairs][0]
    return E, dE, gap_ok


def fmt(iv):
    mid = (iv[0] + iv[1]) / 2
    w = iv[1] - iv[0]
    return "%+.12e  (enclosure width %.1e)" % (float(mid), float(w))


# ---------------------------------------------------------------------------
# 4. Theorem S (all-order single-channel cancellation) on random finite models
# ---------------------------------------------------------------------------
print("=" * 78)
print("Section 3: Theorem S -- spec H(lam) = spec H(-lam) for single-channel models")
print("=" * 78)


def random_model(seed, nrest=4, nchan=1, Zmat=None, wvec=None, so_other=None,
                 defect=None, spherical=False, todd=False, lam=F(0)):
    """Spatial basis: 0=s_A, then nchan p-shells of A (3 each), then nrest real orbitals.
    lam is put in the constant component (finite-lam model)."""
    r = LCG(seed)
    n = 1 + 3 * nchan + nrest
    h = [[F(0)] * n for _ in range(n)]
    for i in range(n):
        for j in range(i, n):
            h[i][j] = h[j][i] = r.rat()
    if spherical:
        for i in range(1 + 3 * nchan):
            for j in range(1 + 3 * nchan):
                h[i][j] = F(0)
        h[0][0] = F(-1)
        for c in range(nchan):
            for k in range(3):
                h[1 + 3 * c + k][1 + 3 * c + k] = F(1, 3) + c
    H = zeros(2 * n)
    for i in range(n):
        for j in range(n):
            if h[i][j]:
                add_spatial(H, i, j, G(h[i][j]))
    P = [[1 + 3 * c + k for k in range(3)] for c in range(nchan)]
    Zmat = Zmat or [[F(1, 2)]]
    wvec = wvec or [F(1)]
    for c in range(nchan):
        for c2 in range(nchan):
            if Zmat[c][c2]:
                add_SO(H, P[c], Zmat[c][c2], pidx2=P[c2])
    if so_other is not None:  # SO on three 'rest' orbitals forming a p-set of another centre
        add_SO(H, [n - 3, n - 2, n - 1], so_other)
    if defect is not None:  # radial defect: couplings p_A(1/2)-rest scaled by (1+delta)
        N = 2 * n
        Pp = set(2 * x + s for x in P[0] for s in range(2))
        rest = set(range(2 * (1 + 3 * nchan), N))
        # Pi_1/2 = (1 - l.sigma)/3 on the p block (6x6)
        LS = zeros(N)
        add_SO(LS, P[0], 2)  # zeta/2 = 1 -> l.sigma
        S = [[G0] * N for _ in range(N)]
        for i in range(N):
            S[i][i] = G1
        for i in Pp:
            for j in Pp:
                pi12 = (G(1) if i == j else G0) - LS[i][j].c[0]
                S[i][j] = S[i][j] + G(F(defect) / 3) * pi12
        # new H_pR = S H_pR ; H_Rp = H_Rp S
        old = [[H[i][j].c[0] for j in range(N)] for i in range(N)]
        for i in Pp:
            for j in rest:
                v = G0
                for k in Pp:
                    v = v + S[i][k] * old[k][j]
                H[i][j].c[0] = v
                H[j][i].c[0] = v.conj()
    for c in range(nchan):
        if wvec[c]:
            if todd:
                for k in range(3):   # T-odd mutation: real symmetric s-p coupling (x) sigma_k
                    add_spin(H, 0, P[c][k], G(F(wvec[c])), k, 1)
                    add_spin(H, P[c][k], 0, G(F(wvec[c])), k, 1)
            else:
                add_PV(H, 0, P[c], wvec[c], mask=1)
    if lam:
        for i in range(2 * n):
            for j in range(2 * n):
                H[i][j].c[0] = H[i][j].c[0] + G(lam) * H[i][j].c[1]
                H[i][j].c[1] = G0
    return H


def finite_lam_symmetric(seed, lam0=F(3, 5), **kw):
    q_plus = secular_poly(random_model(seed, lam=lam0, **kw))[0]
    q_minus = secular_poly(random_model(seed, lam=-lam0, **kw))[0]
    return ptrim(q_plus) == ptrim(q_minus)


ok_herm = all(is_hermitian(random_model(s)) for s in (11, 12))
check("S0  model Hamiltonians are Hermitian", ok_herm)
for seed in (101, 202, 303):
    check("S1  single channel, generic real h (seed %d): q(z,+3/5) == q(z,-3/5) exactly" % seed,
          finite_lam_symmetric(seed))
for seed in (404, 505):
    q = secular_poly(random_model(seed))
    check("S2  single channel (seed %d): first-order coefficient q_lam(z) == 0 exactly" % seed,
          ptrim(q[1]) == [])
check("S3  two p-channels with rank-1 SO Z = zeta*w w^T and PV vector w (aligned)",
      finite_lam_symmetric(606, nchan=2, Zmat=[[F(1, 2), F(1, 4)], [F(1, 4), F(1, 8)]],
                           wvec=[F(1), F(1, 2)]))
check("S4  radial p1/2-p3/2 defect (delta=1/5) with spherical on-site A block -> symmetric",
      finite_lam_symmetric(707, defect=F(1, 5), spherical=True))
check("S5  pure radial defect (zeta = 0), spherical on-site A block -> symmetric",
      finite_lam_symmetric(808, defect=F(1, 5), spherical=True, Zmat=[[F(0)]]))

mutation("M5  two channels, SO NOT rank-1 (Z = diag(1/2,1/8)) -> spectrum NOT symmetric",
         not finite_lam_symmetric(606, nchan=2, Zmat=[[F(1, 2), F(0)], [F(0), F(1, 8)]],
                                  wvec=[F(1), F(1, 2)]))
mutation("M6  rank-1 SO but PV vector w NOT parallel (w=(1,-2)) -> NOT symmetric",
         not finite_lam_symmetric(606, nchan=2, Zmat=[[F(1, 2), F(1, 4)], [F(1, 4), F(1, 8)]],
                                  wvec=[F(1), F(-2)]))
mutation("M7  SO added on a second centre -> NOT symmetric (two-centre term survives)",
         not finite_lam_symmetric(101, so_other=F(2, 5)))
mutation("M8  radial defect WITH non-spherical (crystal-field) A block -> NOT symmetric",
         not finite_lam_symmetric(707, defect=F(1, 5), spherical=False))
try:
    secular_poly(random_model(909, todd=True))
    caught = False
except RuntimeError:
    caught = True
mutation("M9  T-odd 'PV' operator (real symmetric s-p (x) sigma) violates Kramers antisymmetry", caught)

# ---------------------------------------------------------------------------
# 5. Certified RAF evaluation for an H2X2-type toy fragment model
# ---------------------------------------------------------------------------
print("=" * 78)
print("Section 4: Certified RAF model values for an H2X2-type toy (dimensionless units)")
print("=" * 78)

PAR = dict(es=F(-2), ep=F(0), eH=F(-1), ss=F(-1), sp=F(1), pps=F(3, 2), ppp=F(-1, 2),
           sH=F(-1), spH=F(1), zeta=F(1, 5), cf=F(0), cfq=F(0), delta=F(0), udelta=F(0))
# geometry (dimensionless): X1=(0,0,-a), X2=(0,0,a), H1 = X1+(b,0,-c), H2 = X2+(b cos f, b sin f, c)
A_, B_, C_ = F(3, 4), F(1), F(1, 3)


def sum_d(xs):
    r = D()
    for x in xs:
        r = r + x
    return r


def dualF(x, dx=F(0)):
    return D([G(x), G0, G(dx), G0])


def h2x2(t, par, so_on=(1, 1), pv_on=(1, 1), mu_var=None, trans=False, mirror=False,
         defect_on=(1, 1)):
    """Spatial basis: X1 s,px,py,pz (0-3), X2 s,p (4-7), H1 (8), H2 (9).
    mu_var: None | 't' (torsion parameter t=tan(phi/2)) | 'zeta2' | 'stretch'."""
    one = dualF(F(1))
    tt = dualF(t, F(1) if mu_var == 't' else F(0))
    if trans:
        cf_, sf_ = dualF(F(-1)), dualF(F(0))
    else:
        den = (one + tt * tt).inv()
        cf_ = (one - tt * tt) * den
        sf_ = (dualF(F(2)) * tt) * den
    aa = dualF(A_, F(1) if mu_var == 'stretch' else F(0))
    X1 = [dualF(F(0)), dualF(F(0)), -aa]
    X2 = [dualF(F(0)), dualF(F(0)), aa]
    H1 = [dualF(B_), dualF(F(0)), -aa - dualF(C_)]
    H2 = [dualF(B_) * cf_, dualF(B_) * sf_, aa + dualF(C_)]
    if mirror:  # reflect y -> -y
        for P_ in (X1, X2, H1, H2):
            P_[1] = -P_[1]
    n = 10
    N = 2 * n
    H = zeros(N)

    def put(i, j, val):  # spatial, spin-diagonal, symmetric
        for s in range(2):
            H[2 * i + s][2 * j + s] = H[2 * i + s][2 * j + s] + val
            if i != j:
                H[2 * j + s][2 * i + s] = H[2 * j + s][2 * i + s] + val
    for base in (0, 4):
        put(base, base, dualF(par['es']))
        for k in range(1, 4):
            put(base + k, base + k, dualF(par['ep']))
    put(8, 8, dualF(par['eH']))
    put(9, 9, dualF(par['eH']))

    def vec(P_, Q_):
        return [Q_[k] - P_[k] for k in range(3)]

    def d2(v):
        return v[0] * v[0] + v[1] * v[1] + v[2] * v[2]
    # X-X Slater-Koster: ss = eta/d^2, sp*n_k = eta*x_k/d^2, pp_kl = ppp/d^2 delta + (pps-ppp) x_k x_l / d^4
    v = vec(X1, X2)
    r2 = d2(v)
    ir2 = r2.inv()
    put(0, 4, dualF(par['ss']) * ir2)
    for k in range(3):
        put(0, 4 + 1 + k, dualF(par['sp']) * v[k] * ir2)      # s(X1)-p(X2): +n
        put(1 + k, 4, -(dualF(par['sp']) * v[k] * ir2))        # p(X1)-s(X2): -n
        for l in range(3):
            val = dualF(par['pps'] - par['ppp']) * v[k] * v[l] * ir2 * ir2
            if k == l:
                val = val + dualF(par['ppp']) * ir2
            put(1 + k, 4 + 1 + l, val)
    for (Xb, Hp, hi) in ((0, H1, 8), (4, H2, 9)):
        Xc = X1 if Xb == 0 else X2
        u = vec(Xc, Hp)
        ir = d2(u).inv()
        put(Xb, hi, dualF(par['sH']) * ir)
        for k in range(3):
            put(Xb + 1 + k, hi, dualF(par['spH']) * u[k] * ir)
    # optional on-site crystal field on each X from its two neighbours:
    #   <s|V|p_k> = cf * sum_nbr u_k/d^2 (vector part),
    #   <p_k|V|p_l> = cfq * sum_nbr u_k u_l/d^4 (anisotropic, quadrupolar part)
    if par['cf'] or par['cfq']:
        for (Xb, Xc, nbrs) in ((0, X1, (X2, H1)), (4, X2, (X1, H2))):
            for Pn in nbrs:
                u = vec(Xc, Pn)
                ir = d2(u).inv()
                for k in range(3):
                    if par['cf']:
                        put(Xb, Xb + 1 + k, dualF(par['cf']) * u[k] * ir)
                    if par['cfq']:
                        for l in range(k, 3):
                            put(Xb + 1 + k, Xb + 1 + l, dualF(par['cfq']) * u[k] * u[l] * ir * ir)
    for ci, base in enumerate((0, 4)):
        P = [base + 1, base + 2, base + 3]
        if so_on[ci]:
            mask = 2 if (mu_var == 'zeta2' and ci == 1) else 0
            add_SO(H, P, par['zeta'] if mask == 0 else F(1), mask)
        if pv_on[ci]:
            add_PV(H, base, P, 1, mask=1)
    if par['delta']:
        # radial defect on both X: couplings of p(1/2) to all non-own orbitals scaled by 1+delta
        Hc = [[H[i][j].c[:] for j in range(N)] for i in range(N)]
        for ci, base in enumerate((0, 4)):
            if not defect_on[ci]:
                continue
            P = [base + 1, base + 2, base + 3]
            Pp = [2 * x + s for x in P for s in range(2)]
            own = set(2 * x + s for x in [base] + P for s in range(2))
            LS = zeros(N)
            add_SO(LS, P, 2)
            S = {}
            for i in Pp:
                for j in Pp:
                    S[(i, j)] = ((G1 if i == j else G0) - LS[i][j].c[0]) * G(par['delta'] / 3)
            for i in Pp:
                for j in range(N):
                    if j in own:
                        continue
                    for m in range(4):
                        add = G0
                        for k in Pp:
                            add = add + S[(i, k)] * Hc[k][j][m]
                        H[i][j].c[m] = H[i][j].c[m] + add
                        H[j][i].c[m] = H[j][i].c[m] + add.conj()
            Hc = [[H[i][j].c[:] for j in range(N)] for i in range(N)]
    if par['udelta']:
        # UNIFORM radial defect: H <- S H S with S = 1 + udelta*Pi_1/2(X) on the chosen centres
        for ci, base in enumerate((0, 4)):
            if not defect_on[ci]:
                continue
            P = [base + 1, base + 2, base + 3]
            Pp = [2 * x + s for x in P for s in range(2)]
            LS = zeros(N)
            add_SO(LS, P, 2)
            Sm = [[D.const(G1) if i == j else D() for j in range(N)] for i in range(N)]
            for i in Pp:
                for j in Pp:
                    Sm[i][j] = Sm[i][j] + D.const(((G1 if i == j else G0) - LS[i][j].c[0]) * G(par['udelta'] / 3))

            def mm(X, Y):
                return [[sum_d([X[i][k] * Y[k][j] for k in range(N) if not X[i][k].iszero()])
                         for j in range(N)] for i in range(N)]
            H = mm(mm(Sm, H), Sm)
    return H


NP = 7  # 14 valence electrons: 2 x (s2 p4) + 2 x H(1)
check("R0  H2X2 toy Hamiltonian Hermitian (t=1/2)", is_hermitian(h2x2(F(1, 2), PAR)))

# (a) cis (t=0) and trans geometries are achiral -> E_PV == 0 exactly
qc = secular_poly(h2x2(F(0), PAR))
qt = secular_poly(h2x2(F(0), PAR, trans=True))
check("R1  cis (phi=0, C2v) : q_lam(z) == 0 exactly", ptrim(qc[1]) == [])
check("R2  trans (phi=180, C2h): q_lam(z) == 0 exactly", ptrim(qt[1]) == [])

# (b) one-centre theorem inside the molecule: PV on X1, SO on X1 only -> zero at all orders
q11 = secular_poly(h2x2(F(1, 2), PAR, so_on=(1, 0), pv_on=(1, 0)))
check("R3  PV(X1) with SO(X1) only, phi=53.13 deg: q_lam(z) == 0 exactly (Theorem S)",
      ptrim(q11[1]) == [])
q12 = secular_poly(h2x2(F(1, 2), PAR, so_on=(0, 1), pv_on=(1, 0)))
mutation("M10 PV(X1) with SO(X2) only gives q_lam != 0 (two-centre term)", ptrim(q12[1]) != [])

# (c) mirror: E_PV(mirror image) = -E_PV
qa = secular_poly(h2x2(F(1, 2), PAR))
qm = secular_poly(h2x2(F(1, 2), PAR, mirror=True))
check("R4  mirror image: q00 equal and q_lam opposite (E_PV -> -E_PV) exactly",
      ptrim(qa[0]) == ptrim(qm[0]) and ptrim(qa[1]) == ptrim([-x for x in qm[1]]))
qn = secular_poly(h2x2(F(-1, 2), PAR))
check("R5  t -> -t (phi -> -phi) is the mirror image: q_lam opposite exactly",
      ptrim(qn[1]) == ptrim([-x for x in qa[1]]))
mutation("M11 claiming E_PV(mirror) = +E_PV is rejected",
         ptrim(qa[1]) != ptrim(qm[1]))

# (d) certified torsion curve, full model (SO and PV on both X)
print("   torsion curve E_PV(phi)/W  [zeta = 1/5, full all-order model]:")
curve = []
for (t, lab) in ((F(1, 4), "28.07"), (F(1, 2), "53.13"), (F(3, 4), "73.74"), (F(1), "90.00"),
                 (F(3, 2), "112.62"), (F(2), "126.87"), (F(4), "151.93")):
    q = secular_poly(h2x2(t, PAR))
    E, _, gap = epv_enclosure(q, NP)
    curve.append((t, E))
    print("     t=%-4s phi=%6s deg  E_PV/W = %s" % (str(t), lab, fmt(E)))
    check("R6  gap between Kramers pair 7 and 8 certified at t=%s" % t, gap)
E_half = curve[1][1]
check("R7  E_PV(phi=53.13 deg) certified NON-zero (enclosure excludes 0)",
      E_half[0] > 0 or E_half[1] < 0)
signs = [1 if E[0] > 0 else (-1 if E[1] < 0 else 0) for _, E in curve]
check("R8  every certified curve value has a definite sign", 0 not in signs)
print("     sign pattern:", signs)
fake = (E_half[0] + F(1, 10 ** 6), E_half[1] + F(1, 10 ** 6))
mutation("M12 a shifted value (E+1e-6) lies outside the certified enclosure",
         not (fake[0] <= E_half[0] and E_half[1] <= fake[1]) and fake[0] > E_half[1])

# (e) two-centre kernel K_12 = d E_PV(X1) / d zeta_2 at zeta = 0 (first order, Theorem K)
print("   two-centre kernel K_12(phi) = dE_PV(X1)/dzeta(X2) at zeta=0:")
PAR0 = dict(PAR)
PAR0['zeta'] = F(0)
for t in (F(1, 2), F(1), F(2)):
    q = secular_poly(h2x2(t, PAR0, so_on=(0, 1), pv_on=(1, 0), mu_var='zeta2'))
    _, dE, gap = epv_enclosure(q, NP, want_mu=True)
    print("     t=%-4s K_12 = %s" % (str(t), fmt(dE)))
    check("R9  K_12 certified non-zero at t=%s" % t, (dE[0] > 0 or dE[1] < 0) and gap)

# (f) vibrational derivatives (normal-mode-type coordinates), certified
print("   vibrational derivatives of E_PV at phi = 90 deg (t = 1):")
q = secular_poly(h2x2(F(1), PAR, mu_var='t'))
E1, dEt, gap = epv_enclosure(q, NP, want_mu=True)
print("     dE_PV/dphi (torsion; dphi/dt = 1 at t=1) = %s" % fmt(dEt))
check("R10 torsional derivative certified non-zero", (dEt[0] > 0 or dEt[1] < 0) and gap)
q = secular_poly(h2x2(F(1), PAR, mu_var='stretch'))
E1s, dEs, gap = epv_enclosure(q, NP, want_mu=True)
print("     dE_PV/da    (X-X half-distance stretch)    = %s" % fmt(dEs))
check("R11 stretch derivative certified non-zero", (dEs[0] > 0 or dEs[1] < 0) and gap)
check("R12 the two derivative runs reproduce the same E_PV enclosure at t=1",
      not (E1[1] < E1s[0] or E1s[1] < E1[0]))
# finite-difference consistency of torsional derivative (exact certified values at t=1 +- h)
hh = F(1, 1000)
Ep, _, _ = epv_enclosure(secular_poly(h2x2(F(1) + hh, PAR)), NP)
Em, _, _ = epv_enclosure(secular_poly(h2x2(F(1) - hh, PAR)), NP)
fd = ((Ep[0] - Em[1]) / (2 * hh), (Ep[1] - Em[0]) / (2 * hh))
rel = abs((fd[0] + fd[1]) / 2 - (dEt[0] + dEt[1]) / 2) / abs((dEt[0] + dEt[1]) / 2)
print("     central difference (h=1e-3) / analytic - 1 = %.2e" % float(rel))
check("R13 analytic torsional derivative agrees with central difference to < 1e-4", rel < F(1, 10 ** 4))

# (g) one-centre relativistic channel: radial defect needs a non-spherical on-site field
print("   one-centre relativistic channel (SO switched off, only p1/2 radial defect):")
P1 = dict(PAR)
P1.update(zeta=F(0), udelta=F(1, 10), cf=F(1, 5), cfq=F(2, 5))
q = secular_poly(h2x2(F(1, 2), P1, pv_on=(1, 0), defect_on=(1, 0)))
check("R14 UNIFORM defect (H -> SHS) on X1 with full crystal field, zeta=0: q_lam == 0 (Cor. D)",
      ptrim(q[1]) == [])
P1.update(zeta=F(1, 5))
q = secular_poly(h2x2(F(1, 2), P1, pv_on=(1, 0), so_on=(1, 0), defect_on=(1, 0)))
check("R15 UNIFORM defect on X1 + SO(X1) + full crystal field: q_lam == 0 (Cor. D + Thm S)",
      ptrim(q[1]) == [])
P2 = dict(PAR)
P2.update(zeta=F(0), delta=F(1, 10), cf=F(1, 5), cfq=F(0))
q = secular_poly(h2x2(F(1, 2), P2, pv_on=(1, 0), defect_on=(1, 0)))
check("R16 observation: hopping-only defect + s-p VECTOR on-site field only, zeta=0: q_lam == 0",
      ptrim(q[1]) == [])
P3 = dict(PAR)
P3.update(zeta=F(0), delta=F(1, 10), cf=F(0), cfq=F(2, 5))
q = secular_poly(h2x2(F(1, 2), P3, pv_on=(1, 0), defect_on=(1, 0)))
E, _, gap = epv_enclosure(q, NP)
print("     PV(X1), hopping-only defect 1/10 on X1 + quadrupolar field 2/5, zeta=0: E_PV(X1)/W = %s"
      % fmt(E))
mutation("M13 NON-uniform defect + anisotropic on-site field: certified NON-zero one-centre E_PV",
         (E[0] > 0 or E[1] < 0) and gap)
q = secular_poly(h2x2(F(1, 2), P2, pv_on=(1, 0), defect_on=(0, 1)))
E, _, gap = epv_enclosure(q, NP)
print("     PV(X1), hopping-only defect 1/10 on X2 only, zeta=0: E_PV(X1)/W = %s" % fmt(E))
mutation("M14 a defect on the OTHER centre X2 acts like two-centre SO: certified NON-zero",
         (E[0] > 0 or E[1] < 0) and gap)

print("=" * 78)
npass = sum(1 for _, ok in RESULTS if ok)
nneg = sum(1 for nm, ok in RESULTS if nm.startswith("NEG") and ok)
print("SUMMARY: %d/%d checks passed (%d negative-control mutations caught)"
      % (npass, len(RESULTS), nneg))
if npass != len(RESULTS) or nneg < 8:
    print("VERIFICATION FAILED")
    sys.exit(1)
print("ALL CHECKS PASSED")
sys.exit(0)
