#!/usr/bin/env python3
"""verify_all.py -- exact verifier for the PC-9648 partial result.

Author: Huai-Ming Yu (Independent researcher, https://github.com/hmyuuu).

Run:  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py

Python standard library only. No network. Single thread. Deterministic.
All checks use exact rational arithmetic (fractions.Fraction) or exact
integers. The only irrational constants (pi and e in Check 12) are handled
with rigorous rational enclosures, i.e. interval arithmetic.

Notation (see proof.md):
  m modes, n photons per half, D = C(m+n-1, n).
  S, T occupation tuples; V = U[S|T] has row i of U repeated s_i times and
  column j repeated t_j times.  X(S,T) = |Per V|^2 / (prod s! prod t!).
  P_J = Legendre polynomial; a_J(S) = (2J+1)/2 * int_{-1}^{1} P_J prod_i P_{s_i}.
  d(p,q;m) = dimension of the U(m) irrep with Young diagram (p,q).
  Theorem A:  E_U X = 1/D.
  Theorem B:  E_U X^2 = sum_J a_J(S) a_J(T) / d(n+J, n-J; m).
  Theorem C:  Rbar(n,m) := D^2 E_{S,T} E_U X^2 < n+1 for all m >= 2.
  Check 13 compares with an independent published closed form
  (Mhiri et al., arXiv:2604.14323, Theorem 1, Eq. (40)).
"""
import sys
from fractions import Fraction as F
from math import comb, factorial, prod
from itertools import permutations

# ----------------------------------------------------------------------
# 0. Mutation switch. A mutation is a deliberate bug. Each negative
#    control must make at least one check fail.
# ----------------------------------------------------------------------
MUT = set()


def mut(name):
    return name in MUT


# ----------------------------------------------------------------------
# 1. Exact polynomial helpers (coefficient lists, lowest degree first).
# ----------------------------------------------------------------------
def pmul(a, b):
    r = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    r[i + j] += x * y
    return r


def padd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else F(0)) + (b[i] if i < len(b) else F(0))
            for i in range(n)]


def pscale(a, c):
    return [x * c for x in a]


def ptrim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def peq(a, b):
    return ptrim(a) == ptrim(b)


def ppow(a, k):
    r = [F(1)]
    for _ in range(k):
        r = pmul(r, a)
    return r


def integ11(p):
    """Exact integral over [-1, 1]."""
    return sum(c * F(2, i + 1) for i, c in enumerate(p) if i % 2 == 0)


_LEG = [[F(1)], [F(0), F(1)]]


def leg(k):
    """Legendre P_k by Bonnet recurrence (k+1)P_{k+1} = (2k+1)x P_k - k P_{k-1}."""
    while len(_LEG) <= k:
        j = len(_LEG) - 1
        a = [F(0)] + pscale(_LEG[j], 2 * j + 1)
        b = pscale(_LEG[j - 1], -j)
        _LEG.append(pscale(padd(a, b), F(1, j + 1)))
    return _LEG[k]


def gegen(n, lam):
    """Gegenbauer C_n^(lam) by (k+1)C_{k+1} = 2(k+lam)x C_k - (k+2lam-1)C_{k-1}."""
    C = [[F(1)], [F(0), 2 * lam]]
    for k in range(1, n):
        a = [F(0)] + pscale(C[k], 2 * (k + lam))
        b = pscale(C[k - 1], -(k + 2 * lam - 1))
        C.append(pscale(padd(a, b), F(1, k + 1)))
    return C[n]


def poch(a, k):
    r = F(1)
    for i in range(k):
        r *= (a + i)
    return r


# ----------------------------------------------------------------------
# 2. Combinatorics: occupation patterns, permanents, dimensions.
# ----------------------------------------------------------------------
def patterns(n, m):
    """All occupation tuples of n photons in m modes."""
    if m == 1:
        yield (n,)
        return
    for s in range(n, -1, -1):
        for rest in patterns(n - s, m - 1):
            yield (s,) + rest


def fprod(S):
    return prod(factorial(s) for s in S)


def expand(S):
    return [i for i, s in enumerate(S) for _ in range(s)]


def submat(U, S, T):
    """V = U[S|T]: row i repeated s_i times, column j repeated t_j times."""
    return [[U[r][c] for c in expand(T)] for r in expand(S)]


def per(M):
    """Ryser formula, exact."""
    n = len(M)
    if n == 0:
        return F(1)
    total = 0
    for mask in range(1, 1 << n):
        cols = [j for j in range(n) if mask >> j & 1]
        p = 1
        for i in range(n):
            p *= sum(M[i][j] for j in cols)
        total += (-1) ** len(cols) * p
    return (-1) ** n * total


def hook_content_dim(lam, m):
    """dim of U(m) irrep lam = prod_cells (m + content)/hook."""
    lam = [x for x in lam if x > 0]
    if len(lam) > m:
        return F(0)
    conj = [sum(1 for x in lam if x > j) for j in range(lam[0])] if lam else []
    r = F(1)
    for i, row in enumerate(lam):
        for j in range(row):
            content = j - i
            hook = (row - j) + (conj[j] - i) - 1
            if mut("hook_content"):
                content += 1
            r *= F(m + content, hook)
    return r


def dim_pq(p, q, m):
    """Closed form for two-row irreps (proof.md, Lemma 2)."""
    return F(p - q + 1, p + 1) * comb(p + m - 1, p) * comb(q + m - 2, q)


# ----------------------------------------------------------------------
# 3. The objects of Theorems B and C.
# ----------------------------------------------------------------------
def a_coeffs(S):
    """a_J(S) = (2J+1)/2 int P_J prod P_{s_i}, J = n, n-2, ..."""
    n = sum(S)
    pr = [F(1)]
    for s in S:
        if s:
            pr = pmul(pr, leg(s))
    out = {}
    for J in range(n % 2, n + 1, 2):
        pref = F(2 * J + 1) if mut("legendre_norm") else F(2 * J + 1, 2)
        out[J] = pref * integ11(pmul(leg(J), pr))
    return out


def thmB(S, T, m):
    """Predicted E_U X(S,T)^2."""
    n = sum(S)
    a = a_coeffs(S)
    b = a_coeffs(T) if not mut("swap_T") else a_coeffs(S)
    return sum(a[J] * b[J] / hook_content_dim((n + J, n - J), m) for J in a)


def thmA(S, T, m):
    n = sum(S)
    D = comb(m + n - 1, n)
    if mut("schur_D"):
        D += 1
    return F(1, D)


def Dabar(n, m, k):
    """D * abar_{n-2k}: Gegenbauer -> Legendre connection coefficient."""
    last = F(n - 2 * k + 1) if mut("connection") else (n - 2 * k + F(1, 2))
    return (poch(F(m, 2), n - k) * poch(F(m - 1, 2), k) * last
            / (poch(F(1, 2), n - k + 1) * factorial(k)))


def tk(n, m, k):
    return Dabar(n, m, k) ** 2 / dim_pq(2 * n - 2 * k, 2 * k, m)


def Rbar(n, m):
    return sum(tk(n, m, k) for k in range(n // 2 + 1))


def c_cat(i):
    return F(comb(2 * i, i), 4 ** i)


def tk_inf(n, k):
    return F(2 * n - 4 * k + 1, 2 * n - 2 * k + 1) * c_cat(k) / c_cat(n - k)


# ----------------------------------------------------------------------
# 4. Weingarten calculus (Collins-Sniady) as independent ground truth.
# ----------------------------------------------------------------------
def partitions(k, maxpart=None):
    if maxpart is None:
        maxpart = k
    if k == 0:
        yield ()
        return
    for p in range(min(k, maxpart), 0, -1):
        for rest in partitions(k - p, p):
            yield (p,) + rest


_CHI = {}


def chi(lam, mu):
    """Character chi^lam(mu) by Murnaghan-Nakayama with beta-sets."""
    key = (lam, mu)
    if key in _CHI:
        return _CHI[key]
    if not mu:
        return 1 if sum(lam) == 0 else 0
    r, rest = mu[0], mu[1:]
    L = len(lam)
    beta = [lam[i] + (L - 1 - i) for i in range(L)]
    bset = set(beta)
    total = 0
    for b in beta:
        nb = b - r
        if nb < 0 or nb in bset:
            continue
        height = sum(1 for x in beta if nb < x < b)
        newbeta = sorted([x for x in beta if x != b] + [nb], reverse=True)
        newlam = tuple(newbeta[i] - (L - 1 - i) for i in range(L))
        newlam = tuple(x for x in newlam if x > 0)
        total += (-1) ** height * chi(newlam, rest)
    _CHI[key] = total
    return total


def cycle_type(p):
    seen = [False] * len(p)
    ct = []
    for i in range(len(p)):
        if not seen[i]:
            ln = 0
            j = i
            while not seen[j]:
                seen[j] = True
                j = p[j]
                ln += 1
            ct.append(ln)
    return tuple(sorted(ct, reverse=True))


_WG = {}


def weingarten(mu, k, m):
    key = (mu, k, m, mut("wg_dim"))
    if key in _WG:
        return _WG[key]
    tot = F(0)
    for lam in partitions(k):
        if len(lam) > m:
            continue
        f = chi(lam, (1,) * k)
        mm = m + 1 if mut("wg_dim") else m
        tot += F(f * f * chi(lam, mu)) / hook_content_dim(lam, mm)
    val = tot / (factorial(k) ** 2)
    _WG[key] = val
    return val


_PERMS = {}


def perms(k):
    if k not in _PERMS:
        _PERMS[k] = list(permutations(range(k)))
    return _PERMS[k]


def haar_moment(R, colseqs_w, k, m):
    """E[ (sum_C w(C) prod_x U_{R_x C_x}) * conj(same) ] via Weingarten.

    colseqs_w: dict column-sequence -> integer weight.
    """
    P = perms(k)
    A = [s for s in P if all(R[x] == R[s[x]] for x in range(k))]
    N = {}
    for tau in P:
        tot = 0
        for Cp, wp in colseqs_w.items():
            C = tuple(Cp[tau[x]] for x in range(k))
            w = colseqs_w.get(C)
            if w:
                tot += w * wp
        if tot:
            N[tau] = tot
    res = F(0)
    for sig in A:
        sinv = [0] * k
        for x in range(k):
            sinv[sig[x]] = x
        for tau, cnt in N.items():
            comp = tuple(tau[sinv[x]] for x in range(k))
            res += cnt * weingarten(cycle_type(comp), k, m)
    return res


def per_expansion(S, T, power):
    """Column sequences of Per(V)^power with multiplicities."""
    rows = expand(S)
    cols = expand(T)
    n = len(rows)
    out = {}
    single = {}
    for pi in permutations(range(n)):
        c = tuple(cols[pi[a]] for a in range(n))
        single[c] = single.get(c, 0) + 1
    cur = {(): 1}
    for _ in range(power):
        nxt = {}
        for c0, w0 in cur.items():
            for c1, w1 in single.items():
                nxt[c0 + c1] = nxt.get(c0 + c1, 0) + w0 * w1
        cur = nxt
    out = cur
    return tuple(rows) * power, out


def wg_moment(S, T, m, power):
    """E_U |Per V|^(2*power) by Weingarten (power = 1 or 2)."""
    R, cw = per_expansion(S, T, power)
    return haar_moment(R, cw, len(R), m)


# ----------------------------------------------------------------------
# 5. Two-copy Fock space in the monomial (Bargmann) basis.
# ----------------------------------------------------------------------
def op_apply(terms_fn, vec):
    out = {}
    for basis, coef in vec.items():
        for b2, c2 in terms_fn(basis):
            out[b2] = out.get(b2, F(0)) + coef * c2
    return {b: c for b, c in out.items() if c != 0}


def hop(copy, i, j):
    """c_{copy,i}^dagger c_{copy,j} on monomials (A, B)."""
    def f(basis):
        occ = list(basis[copy])
        if occ[j] == 0:
            return []
        c = occ[j]
        occ[j] -= 1
        occ[i] += 1
        nb = list(basis)
        nb[copy] = tuple(occ)
        return [(tuple(nb), F(c))]
    return f


def compose_apply(fns, vec):
    for f in reversed(fns):
        vec = op_apply(f, vec)
    return vec


def casimir_m(vec, m):
    """C_m = sum_{ij} E_ij E_ji, E_ij = a_i^+ a_j + b_i^+ b_j."""
    out = {}
    for i in range(m):
        for j in range(m):
            for c1 in (0, 1):
                for c2 in (0, 1):
                    w = compose_apply([hop(c1, i, j), hop(c2, j, i)], vec)
                    for b, c in w.items():
                        out[b] = out.get(b, F(0)) + c
    return {b: c for b, c in out.items() if c != 0}


def casimir_2(vec, m):
    """C_2 = sum_{al,be} F_ab F_ba, F_ab = sum_i c_{a,i}^+ c_{b,i}."""
    def F_ab(al, be):
        def f(basis):
            res = []
            for i in range(m):
                occ_b = list(basis[be])
                if occ_b[i] == 0:
                    continue
                c = occ_b[i]
                nb = [list(basis[0]), list(basis[1])]
                nb[be][i] -= 1
                nb[al][i] += 1
                res.append(((tuple(nb[0]), tuple(nb[1])), F(c)))
            return res
        return f
    out = {}
    for al in (0, 1):
        for be in (0, 1):
            w = compose_apply([F_ab(al, be), F_ab(be, al)], vec)
            for b, c in w.items():
                out[b] = out.get(b, F(0)) + c
    return {b: c for b, c in out.items() if c != 0}


def c_eig(n, k, m):
    """Casimir eigenvalue sum_i lam_i(lam_i + m + 1 - 2i) for lam = (2n-k, k)."""
    l1, l2 = 2 * n - k, k
    return l1 * (l1 + m - 1) + l2 * (l2 + m - 3)


def projector_apply(n, k, m, vec):
    for l in range(n + 1):
        if l == k:
            continue
        cv = casimir_m(vec, m)
        vec = {b: (cv.get(b, F(0)) - c_eig(n, l, m) * vec.get(b, F(0)))
               / (c_eig(n, k, m) - c_eig(n, l, m))
               for b in set(cv) | set(vec)}
        vec = {b: c for b, c in vec.items() if c != 0}
    return vec


# ----------------------------------------------------------------------
# 6. Exact rational orthogonal matrices (Cayley transform).
# ----------------------------------------------------------------------
def mat_inv(M):
    n = len(M)
    A = [list(map(F, row)) + [F(int(i == j)) for j in range(n)]
         for i, row in enumerate(M)]
    for col in range(n):
        piv = next(r for r in range(col, n) if A[r][col] != 0)
        A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        A[col] = [x / pv for x in A[col]]
        for r in range(n):
            if r != col and A[r][col] != 0:
                fac = A[r][col]
                A[r] = [x - fac * y for x, y in zip(A[r], A[col])]
    return [row[n:] for row in A]


def mat_mul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B)))
             for j in range(len(B[0]))] for i in range(len(A))]


def cayley(K):
    n = len(K)
    I = [[F(int(i == j)) for j in range(n)] for i in range(n)]
    ImK = [[I[i][j] - K[i][j] for j in range(n)] for i in range(n)]
    IpK = [[I[i][j] + K[i][j] for j in range(n)] for i in range(n)]
    return mat_mul(ImK, mat_inv(IpK))


# ----------------------------------------------------------------------
# 7. Checks. Each returns True on success.
# ----------------------------------------------------------------------
LOG = []


def report(msg):
    if not MUT:
        LOG.append(msg)


def check1_amplitude():
    """Coefficient of x^S in prod_j (sum_i A_ij x_i)^{t_j} equals Per(A[S|T])/prod s!."""
    mats = [
        [[1, 2, -1], [0, 3, 1], [2, -1, 1]],
        [[2, -1, 0, 1], [1, 1, 3, -2], [0, 2, -1, 1], [1, 0, 1, 1]],
    ]
    count = 0
    for A in mats:
        m = len(A)
        for n in (1, 2, 3):
            for T in patterns(n, m):
                # polynomial in m variables: dict exponent-tuple -> coeff
                poly = {tuple([0] * m): F(1)}
                for j, t in enumerate(T):
                    for _ in range(t):
                        new = {}
                        for e, c in poly.items():
                            for i in range(m):
                                if A[i][j]:
                                    e2 = list(e)
                                    e2[i] += 1
                                    e2 = tuple(e2)
                                    new[e2] = new.get(e2, F(0)) + c * A[i][j]
                        poly = new
                for S in patterns(n, m):
                    lhs = poly.get(S, F(0))
                    if not mut("amp_factor"):
                        lhs *= fprod(S)
                    if lhs != per(submat(A, S, T)):
                        return False
                    count += 1
    report(f"[1] amplitude identity Per(A[S|T]) = prod(s!) * coeff: {count} exact cases OK")
    return True


def check2_unitarity_sum():
    """For exact rational orthogonal U: sum_T X = 1 for each S (so sum_{S,T} X = D)."""
    Ks = [
        [[0, F(1, 2), F(-1, 3)], [F(-1, 2), 0, F(2, 5)], [F(1, 3), F(-2, 5), 0]],
        [[0, 1, F(1, 2), F(-1, 4)], [-1, 0, F(1, 3), 2], [F(-1, 2), F(-1, 3), 0, F(3, 7)],
         [F(1, 4), -2, F(-3, 7), 0]],
    ]
    count = 0
    for K in Ks:
        U = cayley(K)
        m = len(U)
        UUt = mat_mul(U, [list(r) for r in zip(*U)])
        if any(UUt[i][j] != int(i == j) for i in range(m) for j in range(m)):
            return False
        for n in (1, 2, 3):
            D = comb(m + n - 1, n)
            tot_all = F(0)
            for S in patterns(n, m):
                row = sum(per(submat(U, S, T)) ** 2 / (fprod(S) * fprod(T))
                          for T in patterns(n, m))
                if row != 1:
                    return False
                tot_all += row
            if tot_all != D:
                return False
            count += 1
    report(f"[2] exact rational orthogonal U: sum_T |Per|^2/(s!t!) = 1 for every S; {count} (U,n) cases OK")
    return True


def check3_weingarten_sanity():
    for m in (2, 3, 4, 7):
        if weingarten((1,), 1, m) != F(1, m):
            return False
        # E|U11|^4 = 2/(m(m+1));  E|U11 U22|^2 = 1/(m^2-1)
        e4 = haar_moment((0, 0), {(0, 0): 1}, 2, m)
        if e4 != F(2, m * (m + 1)):
            return False
        e22 = haar_moment((0, 1), {(0, 1): 1}, 2, m)
        if e22 != F(1, m * m - 1):
            return False
    report("[3] Weingarten sanity: E|U11|^2=1/m, E|U11|^4=2/(m(m+1)), E|U11U22|^2=1/(m^2-1) for m=2,3,4,7 OK")
    return True


def thmB_cases():
    cases = []
    for m in (2, 3):
        for S in patterns(2, m):
            for T in patterns(2, m):
                cases.append((S, T, m))
    for m in (4, 5):
        for S in [(2, 0, 0, 0)[:m] + (0,) * (m - 4), (1, 1, 0, 0) + (0,) * (m - 4)]:
            for T in [(0, 2, 0, 0) + (0,) * (m - 4), (0, 1, 0, 1) + (0,) * (m - 4)]:
                cases.append((S, T, m))
    cases += [
        ((3, 0), (3, 0), 2), ((2, 1), (1, 2), 2), ((3, 0), (1, 2), 2), ((2, 1), (2, 1), 2),
        ((2, 1, 0), (1, 1, 1), 3), ((3, 0, 0), (1, 1, 1), 3), ((1, 1, 1), (1, 1, 1), 3),
        ((2, 1, 0), (0, 1, 2), 3), ((3, 0, 0), (0, 0, 3), 3),
        ((2, 1, 0, 0), (1, 1, 1, 0), 4), ((1, 1, 1, 0), (1, 1, 1, 0), 4),
    ]
    return cases


def check4_thmA_weingarten():
    count = 0
    for S, T, m in thmB_cases():
        if wg_moment(S, T, m, 1) / (fprod(S) * fprod(T)) != thmA(S, T, m):
            return False
        count += 1
    report(f"[4] Theorem A (E_U X = 1/D) equals Weingarten value: {count} (S,T,m) cases OK")
    return True


def check5_thmB_weingarten():
    count = 0
    for S, T, m in thmB_cases():
        wg = wg_moment(S, T, m, 2) / (fprod(S) * fprod(T)) ** 2
        if wg != thmB(S, T, m):
            return False
        count += 1
    report(f"[5] Theorem B (Legendre formula) equals Weingarten value: {count} (S,T,m) cases OK, n=2,3, collisions included")
    return True


def check6_casimir():
    count = 0
    for n, m in [(1, 2), (2, 2), (2, 3), (3, 2), (2, 4), (3, 3)]:
        basis = [(A, B) for A in patterns(n, m) for B in patterns(n, m)]
        D = comb(m + n - 1, n)
        # (i) C_m = C_2 + (m-2) N  with N = 2n, on every basis vector
        shift = (m - 1 if mut("casimir_shift") else m - 2) * 2 * n
        for b in basis:
            v = {b: F(1)}
            lhs = casimir_m(v, m)
            rhs = casimir_2(v, m)
            rhs[b] = rhs.get(b, F(0)) + shift
            rhs = {x: c for x, c in rhs.items() if c != 0}
            if lhs != rhs:
                return False
        # (ii) traces of spectral projectors = two-row dimensions; they sum to D^2
        dsum = 0
        for k in range(n + 1):
            tr = F(0)
            for b in basis:
                tr += projector_apply(n, k, m, {b: F(1)}).get(b, F(0))
            if tr != dim_pq(2 * n - k, k, m) or tr != hook_content_dim((2 * n - k, k), m):
                return False
            dsum += tr
        if dsum != D * D:
            return False
        # (iii) <SS|P_k|SS> = a_{n-k}(S)
        for S in patterns(n, m):
            a = a_coeffs(S)
            for k in range(n + 1):
                val = projector_apply(n, k, m, {(S, S): F(1)}).get((S, S), F(0))
                J = n - k
                if val != a.get(J, F(0)):
                    return False
        count += 1
    report(f"[6] Casimir identity C_m = C_2 + (m-2)N, projector traces = d(2n-k,k), <SS|P_k|SS> = a_(n-k)(S): {count} (n,m) cases OK")
    return True


def check7_two_mode_legendre():
    triples = [(F(3, 5), F(4, 5)), (F(5, 13), F(12, 13)), (F(8, 17), F(15, 17))]
    count = 0
    for s in range(0, 21):
        # DLMF-type explicit sum: P_s(x) = sum_r C(s,r)^2 ((x-1)/2)^r ((x+1)/2)^(s-r)
        tot = [F(0)]
        for r in range(s + 1):
            term = pmul(ppow([F(-1, 2), F(1, 2)], r), ppow([F(1, 2), F(1, 2)], s - r))
            tot = padd(tot, pscale(term, comb(s, r) ** 2))
        if not peq(tot, leg(s)):
            return False
        count += 1
    for s in range(0, 5):
        for c, sg in triples:
            R = [[c, -sg], [sg, c]]
            amp = per(submat(R, (s, s), (s, s))) / (factorial(s) ** 2)
            x = c * c - sg * sg
            if amp != sum(co * x ** i for i, co in enumerate(leg(s))):
                return False
            count += 1
    report(f"[7] two-mode rotation amplitude <s,s|R|s,s> = P_s(cos beta) and explicit Legendre sum: {count} exact cases OK")
    return True


def check8_expansion_and_gegenbauer():
    count = 0
    for n in range(1, 7):
        for m in range(2, 6):
            G = [F(0)]
            for S in patterns(n, m):
                pr = [F(1)]
                for s in S:
                    pr = pmul(pr, leg(s))
                a = a_coeffs(S)
                rec = [F(0)]
                for J, aj in a.items():
                    if aj < 0:
                        return False
                    rec = padd(rec, pscale(leg(J), aj))
                if not peq(rec, pr) or sum(a.values()) != 1:
                    return False
                G = padd(G, pr)
            lam = F(m + 1, 2) if mut("gegen_param") else F(m, 2)
            if not peq(G, gegen(n, lam)):
                return False
            count += 1
    for n in range(1, 13):
        for m in range(2, 15):
            G = gegen(n, F(m, 2))
            for k in range(n // 2 + 1):
                J = n - 2 * k
                if F(2 * J + 1, 2) * integ11(pmul(leg(J), G)) != Dabar(n, m, k):
                    return False
            count += 1
    report(f"[8] prod P_s = sum_J a_J P_J with a_J >= 0, sum a_J = 1; sum_S prod P_s = C_n^(m/2); connection closed form: {count} (n,m) cases OK")
    return True


def check9_dims():
    count = 0
    for m in range(2, 12):
        for p in range(0, 14):
            for q in range(0, p + 1):
                if dim_pq(p, q, m) != hook_content_dim((p, q), m):
                    return False
                count += 1
        for n in range(1, 9):
            if sum(dim_pq(2 * n - k, k, m) for k in range(n + 1)) != comb(m + n - 1, n) ** 2:
                return False
    report(f"[9] two-row dimension closed form = hook-content ({count} cases); Pieri dimension sum = D^2 OK")
    return True


def check10_monotone_and_limit():
    count = 0
    for n in range(1, 25):
        for k in range(n // 2 + 1):
            p, q = 2 * n - 2 * k, 2 * k
            for m in range(2, 60):
                ratio = tk(n, m + 2, k) / tk(n, m, k)
                num = (m + p) * (m + q - 1) * (m + 1)
                if mut("mono_ratio"):
                    num = (m + p) * (m + q - 1) * m
                pred = F(num, (m - 1) * (m + p + 1) * (m + q))
                if ratio != pred:
                    return False
                diff = num - (m - 1) * (m + p + 1) * (m + q)
                if diff != m * (p + q) + 2 * p * q + q - p or diff <= 0:
                    return False
                count += 1
            # t_k(m) < t_k_inf, and close to it for large m
            for m in (2, 3, 10, 101, 1000):
                if not tk(n, m, k) < tk_inf(n, k):
                    return False
            big = 10 ** 9
            if abs(tk(n, big, k) - tk_inf(n, k)) > F(1, 10 ** 6):
                return False
    report(f"[10] t_k(m+2)/t_k(m) = (m+p)(m+q-1)(m+1)/((m-1)(m+p+1)(m+q)) > 1 and t_k < t_k_inf: {count} cases OK")
    return True


def check11_telescoping():
    for n in range(0, 121):
        for K in range(0, n + 1):
            ps = sum(tk_inf(n, k) for k in range(K + 1))
            coef = 2 * K + 2 if mut("telescope") else 2 * K + 1
            if ps != coef * c_cat(K) / c_cat(n - K):
                return False
        if sum(tk_inf(n, k) for k in range(n // 2 + 1)) != n + 1:
            return False
    # Rbar(n,m) < n+1  (exact)  and the bound is not improvable to n
    bound = (lambda n: n) if mut("bound_n") else (lambda n: n + 1)
    cnt = 0
    for n in range(1, 31):
        for m in list(range(2, 40)) + [100, 1000, 10 ** 6]:
            if not Rbar(n, m) < bound(n):
                return False
            cnt += 1
    report(f"[11] partial sums sum_(k<=K) t_k_inf = (2K+1)c_K/c_(n-K) for n<=120; sum = n+1; Rbar(n,m) < n+1 on {cnt} (n,m) cases OK")
    return True


def dec(x, d=6):
    s = "-" if x < 0 else ""
    x = abs(x)
    q = (x.numerator * 10 ** d) // x.denominator
    return f"{s}{q // 10 ** d}.{str(q % 10 ** d).zfill(d)}"


def check12_tables():
    lines = []
    lines.append("    n    m=ceil(2.1n)   Rbar(n,m) (exact, truncated)   n+1   PZ bound (1-theta)^2/Rbar at theta=1/2")
    for n in list(range(1, 21)) + [24, 30, 40, 50, 60]:
        m = -(-21 * n // 10)
        r = Rbar(n, m)
        if not r < n + 1:
            return False
        lines.append(f"  {n:3d}  {m:6d}        {dec(r):>16s}            {n+1:4d}   {dec(F(1, 4) / r)}")
    # Proposition E: S = n e_1, T collision-free, n even.
    # rho^2 = D n! ((m-1)!)^2 (pi/4)^n / ((m+n/2-1)!)^2 ; show rho^2 < exp(-0.14 n).
    pi_hi = F(314159266, 10 ** 8)
    # lower bound of e^{0.14}: Taylor partial sum (all terms positive)
    e014_lo = sum(F(14, 100) ** j / factorial(j) for j in range(12))
    lines.append("  Proposition E (S = n e_1, T collision-free): rigorous upper bound on rho^2 = (E sqrt X)^2 / E X")
    for n in range(10, 201, 2):
        m = -(-21 * n // 10)
        D = comb(m + n - 1, n)
        rho2_hi = F(D * factorial(n) * factorial(m - 1) ** 2, factorial(m + n // 2 - 1) ** 2) * (pi_hi / 4) ** n
        if not rho2_hi * e014_lo ** n < 1:
            return False
        if n in (10, 20, 50, 100, 200):
            lines.append(f"    n={n:3d} m={m:3d}: rho^2 <= {float(rho2_hi):.6e}  (< exp(-0.14 n) verified)")
    for L in lines:
        report(L)
    return True


def check13_mhiri_crosscheck():
    """Collision-free input |S_cf>, output T uniform: D^2 E_T E_U X(S_cf,T)^2 from
    Theorem B + Lemma 9 must equal Theorem 1, Eq. (40), of Mhiri et al.,
    arXiv:2604.14323:  P2(m,n) = sum_k (m+k-1)_k/(m+n)_k 2F1(-k, n-k+1; 2-m-2k; -1)."""
    def hyp(k, n, m):
        z = F(1) if mut("mhiri_arg") else F(-1)
        return sum(poch(F(-k), p) * poch(F(n - k + 1), p)
                   / (poch(F(2 - m - 2 * k), p) * factorial(p)) * z ** p
                   for p in range(k + 1))
    count = 0
    for n in range(1, 9):
        for m in range(max(n, 2), 14):
            D = comb(m + n - 1, n)
            a = a_coeffs((1,) * n + (0,) * (m - n))
            ours = D * sum(a[J] * Dabar(n, m, (n - J) // 2) / dim_pq(n + J, n - J, m) for J in a)
            theirs = sum(poch(F(m + k - 1), k) / poch(F(m + n), k) * hyp(k, n, m)
                         for k in range(n + 1))
            if ours != theirs:
                return False
            count += 1
    report(f"[13] collision-free input: our P2(m,n) equals Mhiri et al. (arXiv:2604.14323) Thm 1 Eq.(40) exactly: {count} (n,m) cases, 1<=n<=8, n<=m<=13 OK")
    return True


CHECKS = [
    ("check1_amplitude", check1_amplitude),
    ("check2_unitarity_sum", check2_unitarity_sum),
    ("check3_weingarten_sanity", check3_weingarten_sanity),
    ("check4_thmA_weingarten", check4_thmA_weingarten),
    ("check5_thmB_weingarten", check5_thmB_weingarten),
    ("check6_casimir", check6_casimir),
    ("check7_two_mode_legendre", check7_two_mode_legendre),
    ("check8_expansion_and_gegenbauer", check8_expansion_and_gegenbauer),
    ("check9_dims", check9_dims),
    ("check10_monotone_and_limit", check10_monotone_and_limit),
    ("check11_telescoping", check11_telescoping),
    ("check12_tables", check12_tables),
    ("check13_mhiri_crosscheck", check13_mhiri_crosscheck),
]

# mutation name -> the check that must detect it
MUTATIONS = [
    ("amp_factor", "check1_amplitude"),
    ("schur_D", "check4_thmA_weingarten"),
    ("wg_dim", "check3_weingarten_sanity"),
    ("legendre_norm", "check5_thmB_weingarten"),
    ("swap_T", "check5_thmB_weingarten"),
    ("hook_content", "check9_dims"),
    ("casimir_shift", "check6_casimir"),
    ("gegen_param", "check8_expansion_and_gegenbauer"),
    ("connection", "check8_expansion_and_gegenbauer"),
    ("mono_ratio", "check10_monotone_and_limit"),
    ("telescope", "check11_telescoping"),
    ("bound_n", "check11_telescoping"),
    ("mhiri_arg", "check13_mhiri_crosscheck"),
]


def clear_caches():
    _WG.clear()


def main():
    print("PC-9648 partial result: exact verifier (stdlib only, exact rational arithmetic)")
    print("=" * 78)
    ok = True
    for name, fn in CHECKS:
        MUT.clear()
        clear_caches()
        res = fn()
        for L in LOG:
            print(L)
        LOG.clear()
        print(f"  -> {name}: {'PASS' if res else 'FAIL'}")
        ok = ok and res
    print("=" * 78)
    print("Negative controls (each deliberate bug must make its check FAIL):")
    detected = 0
    for mname, cname in MUTATIONS:
        MUT.clear()
        MUT.add(mname)
        clear_caches()
        fn = dict(CHECKS)[cname]
        how = "check returned False"
        try:
            res = fn()
        except Exception as exc:  # a crash also counts as detection; say so
            res = False
            how = "check raised " + type(exc).__name__
        LOG.clear()
        status = f"DETECTED ({how})" if not res else "NOT DETECTED"
        print(f"  mutation {mname:15s} -> {cname:32s}: {status}")
        if not res:
            detected += 1
        else:
            ok = False
    MUT.clear()
    clear_caches()
    print(f"  {detected}/{len(MUTATIONS)} negative controls detected")
    print("=" * 78)
    print("ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
