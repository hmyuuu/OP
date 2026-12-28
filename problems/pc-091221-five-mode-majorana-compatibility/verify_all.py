#!/usr/bin/env python3
"""Exact verifier for PC-91221 partial results (see proof.md).

Needs Python >= 3.8 and numpy.  Single-threaded.  Reads seven_mode_classes.txt, which is
UNTRUSTED input: its completeness is proved here (step 5).
Every decisive comparison uses Python integers/Fractions or numpy int64/uint32 arithmetic.
Floating point is used only to guess rational multipliers, which are then checked exactly.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import itertools, math, random, sys, time
from fractions import Fraction as Fr
import numpy as np

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
NCHECK = 0


class Fail(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise Fail(msg)


def ok(cond, msg):
    global NCHECK
    need(cond, "CHECK FAILED: " + msg)
    NCHECK += 1
    print("  [ok] %-88s %6.1fs" % (msg, time.time() - T0), flush=True)


def must_fail(fn, msg):
    global NCHECK
    try:
        fn()
    except Fail as e:
        NCHECK += 1
        print("  [ok] negative control rejected: %s  <%s>" % (msg, str(e)[:60]), flush=True)
        return
    raise Fail("NEGATIVE CONTROL WAS ACCEPTED: " + msg)


# ---------------------------------------------------------------- polynomials (low degree first)
def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return r


def pdivmod(a, b):  # b monic
    a = list(a); q = [0] * max(1, len(a) - len(b) + 1)
    for k in range(len(a) - len(b), -1, -1):
        c = a[k + len(b) - 1]; q[k] = c
        for j, y in enumerate(b):
            a[k + j] -= c * y
    return q, a[:len(b) - 1]


def shift(p, u):  # p(x+u)
    p = [Fr(c) for c in p]
    n = len(p)
    for i in range(n):
        for j in range(n - 2, i - 1, -1):
            p[j] += u * p[j + 1]
    return p


def sign_changes(p):
    s = [1 if c > 0 else -1 for c in p if c != 0]
    return sum(1 for a, b in zip(s, s[1:]) if a != b)


def roots_above(p, u):
    """Descartes: number of roots > u (with multiplicity) is AT MOST this number;
    it is exact when all roots are real."""
    return sign_changes(shift(p, Fr(u)))


def peval(p, x):
    r = 0
    for c in reversed(p):
        r = r * x + c
    return r


# ---------------------------------------------------------------- Pauli strings  i^k X^x Z^z
def pm(a, b):
    k1, x1, z1 = a; k2, x2, z2 = b
    return ((k1 + k2 + 2 * bin(z1 & x2).count("1")) % 4, x1 ^ x2, z1 ^ z2)


def pbasis(a, col):  # image of basis vector: (power of i, row)
    k, x, z = a
    return (k + 2 * bin(z & col).count("1")) % 4, col ^ x


def jw():
    g = []
    for j in range(5):
        zs = sum(1 << i for i in range(j))
        g.append((0, 1 << j, zs))                    # Z..Z X
        g.append((1, 1 << j, zs | 1 << j))           # Z..Z Y ,  Y = i X Z
    return g


G = jw()
IP = [(1, 0), (0, 1), (-1, 0), (0, -1)]              # i^k as Gaussian integer
QUADS = list(itertools.combinations(range(10), 4))
PAIRS = list(itertools.combinations(range(10), 2))
EVEN = [c for c in range(32) if bin(c).count("1") % 2 == 0]
ODD = [c for c in range(32) if bin(c).count("1") % 2 == 1]


def prod(ix, k=0):
    r = (k % 4, 0, 0)
    for i in ix:
        r = pm(r, G[i])
    return r


AOP = [prod(S, 2) for S in QUADS]                    # A_S = - g g g g
BOP = [prod(S, 1) for S in PAIRS]                    # B_ij = i g g


def dense(terms, block):
    """sum of (coefficient, pauli) on a parity block -> (Re, Im) integer lists"""
    pos = {c: i for i, c in enumerate(block)}; n = len(block)
    R = [[0] * n for _ in range(n)]; I = [[0] * n for _ in range(n)]
    for w, a in terms:
        for c in block:
            k, r = pbasis(a, c)
            R[pos[r]][pos[c]] += w * IP[k][0]; I[pos[r]][pos[c]] += w * IP[k][1]
    return R, I


def cmul(A, B):
    Ar, Ai = A; Br, Bi = B; n = len(Ar)
    BrT = list(zip(*Br)); BiT = list(zip(*Bi))
    d = lambda u, v: sum(map(int.__mul__, u, v))
    R = [[d(Ar[i], BrT[j]) - d(Ai[i], BiT[j]) for j in range(n)] for i in range(n)]
    I = [[d(Ar[i], BiT[j]) + d(Ai[i], BrT[j]) for j in range(n)] for i in range(n)]
    return R, I


def charpoly_big(H):
    """Faddeev-LeVerrier in exact integers; returns monic polynomial, low degree first"""
    n = len(H[0]); c = [0] * (n + 1); c[n] = 1
    M = ([[int(i == j) for j in range(n)] for i in range(n)], [[0] * n for _ in range(n)])
    for k in range(1, n + 1):
        HM = cmul(H, M)
        t = sum(HM[0][i][i] for i in range(n)); need(sum(HM[1][i][i] for i in range(n)) == 0, "complex trace")
        need(t % k == 0, "non-integral coefficient"); c[n - k] = -t // k
        for i in range(n):
            HM[0][i][i] += c[n - k]
        M = HM
    need(all(v == 0 for part in M for row in part for v in row), "Cayley-Hamilton")
    return c


def charpoly_np(R, I=None):
    """vectorised exact Faddeev-LeVerrier for a batch of small integer (complex) matrices"""
    N, n, _ = R.shape; c = np.zeros((N, n + 1), np.int64); c[:, n] = 1
    Mr = np.broadcast_to(np.eye(n, dtype=np.int64), R.shape).copy(); Mi = np.zeros_like(Mr)
    peak = 0
    for k in range(1, n + 1):
        if I is None:
            Pr = R @ Mr; Pi = Mi
        else:
            Pr = R @ Mr - I @ Mi; Pi = R @ Mi + I @ Mr
        peak = max(peak, int(np.abs(Pr).max()), int(np.abs(Pi).max()))
        t = np.trace(Pr, axis1=1, axis2=2); need((t % k == 0).all(), "non-integral coefficient")
        if I is not None:
            need((np.trace(Pi, axis1=1, axis2=2) == 0).all(), "complex trace")
        c[:, n - k] = -t // k
        Mr = Pr.copy(); Mr[:, np.arange(n), np.arange(n)] += c[:, n - k][:, None]; Mi = Pi
    need((Mr == 0).all() and (Mi == 0).all(), "Cayley-Hamilton")
    need(peak < 2 ** 50, "int64 safety margin")      # 16 products of |entry|<=35 * 2^50 < 2^63
    return c


# ================================================================ constants of the theorem
MU = Fr(27, 14)
KAPPA = 8 * MU                      # 108/7
JSTAR = Fr(475, 189)                # max_p [p.lambda - KAPPA |p|^2]
UPPER = 6 * (JSTAR + MU) + 14 * MU  # 3380/63
QALPHA = [7056, -1008, -792, -36, 1]
WHEX = "353cdf6d2f5934dea295409865435597a278bcfeb022068c2c064"


def witness():
    n = int(WHEX, 16); need(n < 2 ** 210, "witness length")
    return [1 if n >> (209 - i) & 1 else -1 for i in range(210)]


def check_witness(s, lo=Fr(5165811618, 10 ** 8), hi=Fr(5165811619, 10 ** 8)):
    for name, blk in (("even", EVEN), ("odd", ODD)):
        p = charpoly_big(dense(list(zip(s, AOP)), blk))
        q, r = pdivmod(p, QALPHA)
        need(all(v == 0 for v in r), "quartic factor divides %s block" % name)
        need(roots_above(p, lo) == 1 and roots_above(p, hi) == 0, "largest root isolated")
        m = [c * (-1) ** i for i, c in enumerate(p)]
        need(roots_above(m, 15) == 0, "no eigenvalue below -15")
        need(roots_above(p, 6) == 1, "all other eigenvalues of the block are <= 6")
    return True


def step1():
    print("Step 1. Majorana algebra and the witness signing")
    for a in range(10):
        for b in range(10):
            x, y = pm(G[a], G[b]), pm(G[b], G[a])
            need(x == (0, 0, 0) if a == b else (x[0] - y[0]) % 4 == 2 and x[1:] == y[1:], "Clifford relation")
    ok(True, "Jordan-Wigner Majoranas satisfy the Clifford relations")
    s = witness(); check_witness(s)
    ok(True, "witness: x^4-36x^3-792x^2-1008x+7056 divides both parity blocks; norm = alpha")
    lo, hi = Fr(5165811618, 10 ** 8), Fr(5165811619, 10 ** 8)
    ok(peval(QALPHA, lo) < 0 < peval(QALPHA, hi) and roots_above(QALPHA, lo) == 1, "alpha in (51.65811618, 51.65811619)")
    ok(lo / 210 > Fr(2459910294, 10 ** 10), "alpha/210 > 0.2459910294")
    # irreducibility over Q: no root mod p and no quadratic factor mod p for one prime
    def irreducible_mod(p):
        f = [c % p for c in QALPHA]
        if any(peval(f, x) % p == 0 for x in range(p)):
            return False
        for a in range(p):
            for b in range(p):
                _, r = pdivmod(f, [b, a, 1])
                if all(v % p == 0 for v in r):
                    return False
        return True
    pr = [p for p in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43) if irreducible_mod(p)]
    if pr:
        ok(True, "alpha has degree 4 over Q (quartic irreducible modulo %d)" % pr[0])
    else:                                          # direct test over Z
        def int_factor():
            for b in range(1, 7057):
                if 7056 % b == 0:
                    for sb in (b, -b):
                        d = 7056 // sb
                        for a in range(-120, 121):
                            if pmul([sb, a, 1], [d, -36 - a, 1]) == QALPHA:
                                return True
            return False
        noroot = all(peval(QALPHA, x) != 0 for d in range(1, 7057) if 7056 % d == 0 for x in (d, -d))
        ok(noroot and not int_factor(), "alpha has degree 4 over Q (no monic integer factorisation)")

    def flipped():
        t = list(s); t[0] = -t[0]; check_witness(t)
    must_fail(flipped, "witness with one sign flipped")
    return s


def step2():
    print("Step 2. Second-moment budget: sum_S <A_S>^2 <= 14 on every parity eigenstate")
    # cubic identity  sum_i (psi^T C g_i psi) g_i psi = 0.  C is a product of five Majoranas with C g_i symmetric.
    good = None
    for c in (tuple(range(0, 10, 2)), tuple(range(1, 10, 2))):
        C = prod(c); allok = True
        for i in range(10):
            M = pm(C, G[i])
            # symmetric:  <r|M|c> = <c|M|r>
            for col in range(32):
                k, r = pbasis(M, col); k2, r2 = pbasis(M, r)
                if r2 != col or k2 != k:
                    allok = False
        if allok:
            good = C
    ok(good is not None, "charge matrix C with all C*gamma_i symmetric")
    for blk in (EVEN, ODD):
        poly = {}
        for i in range(10):
            M = pm(good, G[i])
            for c in blk:
                k, r = pbasis(M, c)
                if r not in blk:
                    continue
                for d in blk:
                    k2, r2 = pbasis(G[i], d)
                    key = (r2, tuple(sorted((r, c, d)))); z = IP[(k + k2) % 4]
                    a = poly.get(key, (0, 0)); poly[key] = (a[0] + z[0], a[1] + z[1])
        need(poly and all(v == (0, 0) for v in poly.values()), "cubic identity")
        # the quadratic forms are not all zero on this block
        need(any(pbasis(pm(good, G[i]), c)[1] in blk for i in range(10) for c in blk), "nontrivial forms")
    ok(True, "cubic identity sum_i (psi^T C g_i psi) g_i psi = 0, all coefficients, both parities")
    # completeness 1+45+210 = 256: on a parity block P and P*Gamma agree up to a phase
    keys = set()
    for op in [(0, 0, 0)] + AOP + BOP:
        gam = prod(range(10)); k = (op[1], op[2]); k2 = (op[1] ^ gam[1], op[2] ^ gam[2]); keys.add(min(k, k2))
    ok(len(keys) == 256, "1 + 45 + 210 operators give 256 distinct Paulis on a parity block")
    rnd = random.Random(7); mn = None
    for t in range(12):
        blk = EVEN if t % 2 else ODD
        v = {c: (rnd.randint(-5, 5), rnd.randint(-5, 5)) for c in blk}
        if t < 2:                                   # a basis state (Gaussian state)
            v = {c: ((1, 0) if c == blk[3] else (0, 0)) for c in blk}
        n2 = sum(a * a + b * b for a, b in v.values())
        def ex(op):
            s = 0
            for c in blk:
                k, r = pbasis(op, c); x = v[r]; y = v[c]; w = IP[k]
                re = x[0] * y[0] + x[1] * y[1]; im = x[0] * y[1] - x[1] * y[0]
                s += re * w[0] - im * w[1]
            return Fr(s, n2)
        A2 = sum(ex(o) ** 2 for o in AOP); B2 = sum(ex(o) ** 2 for o in BOP)
        need(A2 + B2 == 15 and B2 >= 1, "purity identity"); mn = B2 if mn is None else min(mn, B2)
    ok(True, "exact samples: A2+B2 = 15 and B2 >= 1 (smallest sampled B2 = %.4f)" % float(mn))


# ================================================================ seven-mode model
TRI = [(0, 1, 3), (1, 2, 4), (2, 3, 5), (3, 4, 6), (4, 5, 0), (5, 6, 1), (6, 0, 2)]
L = np.zeros((7, 8, 8), np.int64)
for _i in range(7):
    L[_i, _i + 1, 0] = 1; L[_i, 0, _i + 1] = -1
for _a, _b, _c in TRI:
    for _x, _y, _z in ((_a, _b, _c), (_b, _c, _a), (_c, _a, _b)):
        L[_x, _z + 1, _y + 1] = 1; L[_x, _y + 1, _z + 1] = -1
Q7 = list(itertools.combinations(range(7), 4))


def lprod(ix):
    M = np.eye(8, dtype=np.int64)
    for i in ix:
        M = M @ L[i]
    return M


A7 = np.array([lprod(S) for S in Q7]); A7F = A7.reshape(35, 64)


def step3():
    print("Step 3. Seven modes: 35 quartics = traceless real symmetric 8x8 matrices")
    I8 = np.eye(8, dtype=np.int64)
    ok(all((L[i] @ L[j] + L[j] @ L[i] == -2 * (i == j) * I8).all() for i in range(7) for j in range(7))
       and all((L[i].T == -L[i]).all() for i in range(7)), "seven real antisymmetric anticommuting L_i on R^8")
    ok(abs(int(lprod(range(7))[0, 0])) == 1 and (lprod(range(7)) == lprod(range(7))[0, 0] * I8).all(), "L_1...L_7 = +-1")
    ok((A7 == A7.transpose(0, 2, 1)).all() and (A7F @ A7F.T == 8 * np.eye(35, dtype=np.int64)).all()
       and (np.trace(A7, axis1=1, axis2=2) == 0).all(), "the 35 products are symmetric, traceless, orthogonal")
    # direct comparison with the Fock-space operators: spectra agree with multiplicity two, both parities
    rnd = random.Random(11)
    for t in range(3):
        M = sorted(rnd.sample(range(10), 7)); s = [rnd.choice((-1, 1)) for _ in range(35)]
        idx = {S: i for i, S in enumerate(QUADS)}
        terms = [(s[i], AOP[idx[tuple(M[x] for x in S)]]) for i, S in enumerate(Q7)]
        h = -np.tensordot(np.array(s), A7, 1)
        p8 = [int(x) for x in charpoly_np(h[None])[0]]
        for blk in (EVEN, ODD):
            need(charpoly_big(dense(terms, blk)) == pmul(p8, p8), "model vs Fock space")
    ok(True, "random 35-signings: Fock-space block polynomial = (8x8 model polynomial)^2")


def signed_perm(U, n2):
    """action A_S -> U A_S U^T / n2 as (perm, sign)"""
    pmv, sg = [], []
    for a in A7:
        B = (U @ a @ U.T); t = A7F @ B.ravel(); j = int(np.argmax(np.abs(t)))
        need(abs(int(t[j])) == 8 * n2 and (B * int(np.sign(t[j])) == n2 * A7[j]).all(), "signed permutation")
        pmv.append(j); sg.append(int(np.sign(t[j])))
    return pmv, sg


class Quotient:
    """F_2^35 modulo the 6-dimensional space V of sign patterns from conjugation by the L_i."""
    def __init__(self):
        I8 = np.eye(8, dtype=np.int64); vs = []
        for i in range(7):
            p, s = signed_perm(L[i], 1); need(p == list(range(35)), "diagonal action")
            vs.append(sum(1 << k for k in range(35) if s[k] < 0))
        B = []
        for v in vs:
            for b in B:
                v = min(v, v ^ b)
            if v:
                B.append(v)
        for i in range(len(B)):
            for j in range(len(B)):
                if i != j and B[j] >> (B[i].bit_length() - 1) & 1:
                    B[j] ^= B[i]
        need(len(B) == 6, "dim V = 6")
        self.B = B; self.piv = [b.bit_length() - 1 for b in B]
        self.free = [k for k in range(35) if k not in self.piv]

    def red(self, x):
        for b, p in zip(self.B, self.piv):
            if x >> p & 1:
                x ^= b
        return sum(1 << i for i, k in enumerate(self.free) if x >> k & 1)

    def affine(self, perm, sg):
        """(images of the 29 basis vectors, constant) of  s -> transformed s, on the quotient"""
        for b in self.B:            # the linear part must map V into V
            need(self.red(sum(1 << perm[k] for k in range(35) if b >> k & 1)) == 0, "action descends to the quotient")
        lin = [self.red(1 << perm[k]) for k in self.free]
        con = self.red(sum(1 << perm[k] for k in range(35) if sg[k] < 0))
        return tuple(lin), con


def group_closure(gens):
    """all affine maps generated; vectorised breadth-first search over (29+1) uint32 columns"""
    idg = tuple([1 << i for i in range(29)] + [0])
    seen = {idg}; frontier = np.array([idg], np.uint32); allg = [frontier]
    tabs = []
    for lin, con in gens:
        tabs.append((byte_tables(np.array(lin, np.uint32)), con))
    while len(frontier):
        new = []
        for tb, con in tabs:
            # compose: h = gen after g ; linear images mapped by lin(gen); constant by gen itself
            y = tb[0][frontier & 255] ^ tb[1][frontier >> 8 & 255] ^ tb[2][frontier >> 16 & 255] ^ tb[3][frontier >> 24]
            y[:, 29] ^= np.uint32(con)
            for row in map(tuple, y.tolist()):
                if row not in seen:
                    seen.add(row); new.append(row)
        frontier = np.array(new, np.uint32).reshape(-1, 30)
        if len(new):
            allg.append(frontier)
    return np.concatenate(allg)


def byte_tables(lin):
    out = []
    for k in range(4):
        t = np.zeros(1, np.uint32)
        for b in range(8):
            i = 8 * k + b
            t = np.concatenate([t, t ^ (lin[i] if i < 29 else np.uint32(0))])
        out.append(t)
    return out


def read_classes():
    with open(os.path.join(HERE, "seven_mode_classes.txt")) as f:
        c = [int(x) for x in f.read().split()]
    need(all(0 <= x < 2 ** 35 for x in c), "class file range")
    return c


def orbit_data(Q, grp, reps):
    x = np.array([Q.red(r) for r in reps], np.uint32)
    x0, x1, x2, x3 = x & 255, x >> 8 & 255, x >> 16 & 255, x >> 24
    best = np.full(len(x), 0xFFFFFFFF, np.uint32); cnt = np.zeros(len(x), np.int64)
    for row in grp:
        t0, t1, t2, t3 = byte_tables(row[:29])
        y = t0[x0] ^ t1[x1] ^ t2[x2] ^ t3[x3] ^ row[29]
        lt = y < best; cnt[lt] = 0
        np.minimum(best, y, out=best); cnt += (y == best)
    return best, cnt


def check_complete(best, cnt, order):
    need(len(set(best.tolist())) == len(best), "two representatives are equivalent")
    need((order % cnt == 0).all(), "orbit-stabiliser")
    tot = int((order // cnt).sum())
    need(tot == 2 ** 29, "orbit sizes sum to %d, not 2^29" % tot)


def step4_5():
    print("Step 4. Symmetry group and complete classification of the 2^35 signings")
    Q = Quotient(); gens = []
    for i in range(6):
        gens.append(Q.affine(*signed_perm(L[i] - L[i + 1], 2)))
    gens.append(Q.affine(*signed_perm(np.eye(8, dtype=np.int64) + L[6], 2)))
    grp = group_closure(gens)
    ok(len(grp) == 40320, "orthogonal conjugations act on F_2^35/V as a group of order 40320 = 8!")
    reps = read_classes(); best, cnt = orbit_data(Q, grp, reps)
    check_complete(best, cnt, len(grp))
    ok(True, "%d representatives, pairwise inequivalent, orbit sizes sum to 2^29: list is complete" % len(reps))
    must_fail(lambda: check_complete(best[1:], cnt[1:], len(grp)), "one class removed from the list")
    must_fail(lambda: check_complete(np.r_[best, best[:1]], np.r_[cnt, cnt[:1]], len(grp)), "one class duplicated")
    return reps


def spectra(reps):
    s = 1 - 2 * ((np.array(reps, np.int64)[:, None] >> np.arange(35)) & 1)
    H = (s @ A7F).reshape(-1, 8, 8)
    c = charpoly_np(H)
    return s, H, c


def certify(polys, w, rank, target):
    """for every polynomial: exact proof that max_{p in simplex, <=rank nonzero}(p.lam - KAPPA|p|^2) <= target"""
    PB = pmul([49, -18, 1], pmul(pmul([9, 6, 1], [9, 6, 1]), [9, 6, 1]))      # (x+3)^6 (x^2-18x+49)
    nB = 0; worst = None
    D = 10 ** 9
    for p, lam in zip(polys, w):
        p = [int(v) for v in p]
        if p == PB and rank == 4:
            nB += 1
            # top four eigenvalues: 9+4sqrt2, 9-4sqrt2, -3, -3 : power sums 12 and 244 (exact)
            th = (12 - 2 * KAPPA) / 4; val = th + (244 - 24 * th + 4 * th * th) / (4 * KAPPA)
            need(val <= target, "extremal class above target")
            continue
        l = lam[:rank]
        k = float(KAPPA); th = None
        for m in range(1, rank + 1):
            t = (sum(l[:m]) - 2 * k) / m
            if l[m - 1] >= t - 1e-9:
                th = t
        th = Fr(round(th * D), D); val = th; us = []
        for i in range(rank):
            u = Fr(math.ceil((l[i] + 2e-8) * D), D); us.append(u)
            if u > th:
                val += (u - th) ** 2 / (4 * KAPPA)
        need(val <= target, "bound %.6f exceeds target %.6f" % (float(val), float(target)))
        for i, u in enumerate(us):
            need(roots_above(p, u) <= i, "eigenvalue upper bound")
        worst = val if worst is None else max(worst, val)
    return nB, worst


def step6(reps):
    print("Step 5. Certified penalised optimum on seven modes")
    s, H, c = spectra(reps)
    uniq, first = np.unique(c, axis=0, return_index=True)
    w = np.linalg.eigvalsh(H[first].astype(float))[:, ::-1]
    print("       %d classes have %d distinct characteristic polynomials" % (len(reps), len(uniq)))
    nB, worst = certify(uniq, w.tolist(), 4, JSTAR)
    ok(nB == 1, "p.lambda - (108/7)|p|^2 <= 475/189 for all classes, all p with <= 4 nonzero weights")
    print("       next-largest certified value %.9f < 475/189 = %.9f" % (float(worst), float(JSTAR)))
    # sharpness of the constant: explicit weights at the extremal polynomial
    th = (12 - 2 * KAPPA) / 4                       # weights (lam-th)/(2 kappa); -3 gives 1/18
    p3 = (Fr(-3) - th) / (2 * KAPPA); s1 = (18 - 2 * th) / (2 * KAPPA)
    s2 = (226 - 36 * th + 2 * th * th) / (4 * KAPPA ** 2)
    pl = (226 - 18 * th) / (2 * KAPPA) - 6 * p3
    ok(p3 == Fr(1, 18) and s1 + 2 * p3 == 1 and pl - KAPPA * (s2 + 2 * p3 ** 2) == JSTAR, "475/189 is attained (weights include 1/18, 1/18)")
    ok(UPPER == Fr(3380, 63) and UPPER / 210 == Fr(338, 1323), "210*eta <= 6(475/189+27/14)+27 = 3380/63, eta <= 338/1323")
    ok((UPPER / 210) ** 2 < Fr(1, 15), "338/1323 = %.10f < 1/sqrt(15) = %.10f" % (float(UPPER / 210), 15 ** -.5))
    must_fail(lambda: certify(uniq, w.tolist(), 4, JSTAR - Fr(1, 10 ** 5)), "target lowered by 1e-5")
    must_fail(lambda: certify(uniq, w.tolist(), 8, JSTAR), "purity (rank <= 4) hypothesis dropped")
    def bad_eig():
        w2 = w.copy(); w2[len(w2) // 2] -= 1e-3; certify(uniq, w2.tolist(), 4, JSTAR)
    must_fail(bad_eig, "understated eigenvalues")


# ================================================================ Z7 theorem
def step7(s):
    print("Step 6. Signings with a symmetry of order seven: exact optimum alpha")
    P = np.zeros((8, 8), np.int64); P[0, 0] = 1
    for i in range(7):
        P[(i + 1) % 7 + 1, i + 1] = 1
    ok(all((P @ L[i] @ P.T == L[(i + 1) % 7]).all() for i in range(7)), "cyclic shift is implemented by a permutation matrix P of R^8")
    F = np.zeros((8, 2), np.int64); F[0, 0] = 1; F[1:, 1] = 1

    def orbit_ops(k):
        seen = set(); out = []
        for S in itertools.combinations(range(7), k):
            if S in seen:
                continue
            M = np.zeros((8, 8), np.int64)
            for t in range(7):
                T = [(x + t) % 7 for x in S]; seen.add(tuple(sorted(T))); M += lprod(T)
            out.append(M)
        return out
    def comp(M):     # matrix of M on span(e0, e1+...+e7) in this (non-normalised) basis
        X = M @ F; Y = np.array([[X[0, 0], X[0, 1]], [X[1, 0], X[1, 1]]]); need((F @ Y == X).all(), "invariant subspace"); return Y
    q4 = [comp(M) for M in orbit_ops(4)]; q3 = [comp(M) for M in orbit_ops(3)]
    q2 = [comp(M) for M in orbit_ops(2)]; q1 = [comp(M) for M in orbit_ops(1)]
    ok([len(q4), len(q3), len(q2), len(q1)] == [5, 5, 3, 1] and 5 + 3 * 5 + 3 * 3 + 1 == 30, "30 orbits: 5 + 3*5 + 3*3 + 1")
    J = np.array([[0, -7], [1, 0]])
    a = np.array([[0, -7], [-1, 2]]); b = np.array([[0, -7], [-1, -6]]); c = np.array([[7, 0], [0, -1]])
    def cls(M):
        for n, X in (("a", a), ("b", b), ("c", c), ("J", J)):
            if (M == X).all() or (M == -X).all():
                return n
        raise Fail("unexpected orbit matrix")
    ok(sorted(map(cls, q4)) == list("aaabc") and sorted(map(cls, q3)) == list("aaabc")
       and sorted(map(cls, q2 + q1)) == list("JJJJ"), "orbit matrices are +-(a,a,a,b,c) and +-J")
    ext = np.array([3 * x * a + y * b + z * c for x in (1, -1) for y in (1, -1) for z in (1, -1)])
    sig = [(np.eye(2, dtype=np.int64), np.zeros((2, 2), np.int64)), (np.array([[0, 1], [1, 0]]), np.zeros((2, 2), np.int64)),
           (np.zeros((2, 2), np.int64), np.array([[0, -1], [1, 0]])), (np.array([[1, 0], [0, -1]]), np.zeros((2, 2), np.int64))]
    kr = lambda A, B: np.einsum("nij,kl->nikjl", A, B).reshape(-1, 4, 4)
    R = np.zeros((1, 4, 4), np.int64); I = np.zeros((1, 4, 4), np.int64)
    for mu in range(4):          # symmetric part  h_mu (x) sigma_mu
        dr, di = kr(ext, sig[mu][0]), kr(ext, sig[mu][1])
        R = (R[:, None] + dr[None]).reshape(-1, 4, 4); I = (I[:, None] + di[None]).reshape(-1, 4, 4)
    JJ = np.array([J, -J])
    for mu in range(4):          # antisymmetric part  i*y_mu*J (x) sigma_mu , y_0=+-1, y_k=+-3
        y = 1 if mu == 0 else 3; dr, di = -y * kr(JJ, sig[mu][1]), y * kr(JJ, sig[mu][0])
        R = (R[:, None] + dr[None]).reshape(-1, 4, 4); I = (I[:, None] + di[None]).reshape(-1, 4, 4)
    ok(len(R) == 65536, "8^4 * 2^4 = 65536 extreme points cover all 2^30 invariant signings")
    polys = np.unique(charpoly_np(R, I), axis=0).tolist()

    def z7bound(level):
        hit = 0
        for p in polys:
            if p == QALPHA:
                hit += 1; need(level >= Fr(5165811618, 10 ** 8), "alpha exceeds level")
            else:
                need(roots_above(p, level) == 0, "invariant-block eigenvalue above %.3f" % float(level))
        return hit
    ok(z7bound(Fr(5165811618, 10 ** 8)) == 1, "invariant block: %d polynomials, largest root is exactly alpha" % len(polys))
    second = Fr(514066, 10 ** 4)
    ok(all(p == QALPHA or roots_above(p, second) == 0 for p in polys), "every other polynomial in the list has all roots < 51.4066")
    must_fail(lambda: z7bound(Fr(514, 10)), "Z7 bound lowered to 51.4")
    # nontrivial characters: H = sum_mu x_mu sigma_mu, |H| <= |x_0| + |(x_1,x_2,x_3)|.
    def cosb(k):                 # rational enclosure midpoint of cos(2 pi k/7), error < 1e-12
        return Fr(round(math.cos(2 * math.pi * (k % 7) / 7) * 10 ** 13), 10 ** 13)
    # check the enclosure through the minimal polynomial 8x^3+4x^2-4x-1 (simple roots)
    for k in (1, 2, 3):
        f = lambda x: 8 * x ** 3 + 4 * x ** 2 - 4 * x - 1
        e = Fr(1, 10 ** 12); need(f(cosb(k) - e) * f(cosb(k) + e) < 0, "cosine enclosure")
    cs = {0: Fr(1)}; cs.update({k: cosb(k) for k in range(1, 7)})
    big = Fr(0)
    for z in (1, 2, 3):          # zeta = exp(2 pi i z/7); zeta^-1 gives the complex-conjugate values
        X = []
        for k in (4, 3):
            tot = Fr(0)
            for M in orbit_ops(k):
                v = sum(int(M[r + 1, q + 1]) * cs[(z * (q - r)) % 7] for r in range(7) for q in range(7)) / 7
                tot += abs(v)
            X.append(tot)
        Y = []
        for k in (2, 1):         # sines: rounded to 1e-9 and padded by 1e-8 per term
            tot = Fr(0)
            for M in orbit_ops(k):
                v = sum(int(M[r + 1, q + 1]) * math.sin(2 * math.pi * ((z * (q - r)) % 7) / 7) for r in range(7) for q in range(7)) / 7
                tot += abs(Fr(round(v * 10 ** 9), 10 ** 9)) + Fr(1, 10 ** 8)
            Y.append(tot)
        x0 = X[0] + Y[1]; xk = X[1] + Y[0]
        big = max(big, x0 + xk * Fr(17321, 10000))
    big += Fr(1, 10 ** 6)
    ok(big < 51, "every nontrivial character block has norm < %.4f < 51" % (float(big) + 1e-4))
    # the witness itself has a symmetry of order seven
    idx = {S: i for i, S in enumerate(QUADS)}
    found = z7_symmetry(s, idx)
    ok(found is not None, "witness is invariant under a signed 7-cycle, modes %s" % (found,))
    # cross-check of the block model with Fock space: an invariant signing has the 4x4 polynomial as a factor
    rnd = random.Random(5)
    for t in range(3):
        sg = [0] * 210
        for i, S in enumerate(QUADS):
            if sg[i]:
                continue
            e = rnd.choice((-1, 1)); T, f = S, e
            for _ in range(7):
                sg[idx[T]] = f; T, u = image(T, [1, 2, 3, 4, 5, 6, 0, 7, 8, 9], [1] * 10); f *= u
            need(T == S and f == e, "orbit sign consistent")
        # read the block signing off directly: Rayleigh data on Fock space via exact polynomial division
        p16 = charpoly_big(dense(list(zip(sg, AOP)), EVEN))
        facs = [q for q in block_candidates(sg, idx, orbit_ops, comp, sig) if all(v == 0 for v in pdivmod(p16, q)[1])]
        need(facs, "Fock-space polynomial has a model factor")
    ok(True, "random invariant signings: 4x4 model polynomial divides the 16x16 Fock polynomial")


def image(S, perm, eps):
    v = [perm[x] for x in S]; e = 1
    for x in S:
        e *= eps[x]
    e *= (-1) ** sum(v[i] > v[j] for i in range(4) for j in range(i + 1, 4))
    return tuple(sorted(v)), e


def z7_symmetry(s, idx):
    """search a signed permutation whose permutation is a 7-cycle and which fixes s"""
    # backtracking: choose images mode by mode and test every quartet whose image is already determined
    s_ = {S: s[i] for S, i in idx.items()}
    for fixed in itertools.combinations(range(10), 3):
        rest = [x for x in range(10) if x not in fixed]; a = rest[0]
        def rec(path, eps):
            # path[i] -> path[i+1]; eps[i] sign attached to path[i]; fixed modes have sign +1 (WLOG, see proof.md)
            n = len(path)
            if n >= 2:
                m = {f: (f, 1) for f in fixed}
                for i in range(n - 1):
                    m[path[i]] = (path[i + 1], eps[i])
                last = path[n - 2]
                for S in itertools.combinations(sorted(m), 4):
                    if last in S or n == 2:
                        T, e = image(S, {x: m[x][0] for x in S}, {x: m[x][1] for x in S})
                        if s_[T] * e != s_[S]:
                            return None
            if n == 7:
                for e in (1, -1):
                    m = {f: (f, 1) for f in fixed}
                    for i in range(7):
                        m[path[i]] = (path[(i + 1) % 7], (eps + [e])[i])
                    if all(s_[T] * u == s_[S] for S in QUADS for T, u in [image(S, {x: m[x][0] for x in S}, {x: m[x][1] for x in S})]):
                        return tuple(path)
                return None
            for y in rest:
                if y not in path:
                    for e in (1, -1):
                        r = rec(path + [y], eps + [e])
                        if r:
                            return r
            return None
        r = rec([a], [])
        if r:
            return r
    return None


def block_candidates(sg, idx, orbit_ops, comp, sig):
    """possible 4x4 model polynomials of an invariant signing (global sign conventions of the
    commuting qubit generators are not fixed, hence a short list)"""
    def orbs(k):
        seen = set(); o = []
        for S in itertools.combinations(range(7), k):
            if S not in seen:
                o.append(S)
                for t in range(7):
                    seen.add(tuple(sorted((x + t) % 7 for x in S)))
        return o
    M4 = [comp(M) for M in orbit_ops(4)]; M3 = [comp(M) for M in orbit_ops(3)]
    M2 = [comp(M) for M in orbit_ops(2)]; M1 = [comp(M) for M in orbit_ops(1)]
    h = [sum(sg[idx[S]] * M for S, M in zip(orbs(4), M4))]
    for k in range(3):
        h.append(sum(sg[idx[S + (7 + k,)]] * M for S, M in zip(orbs(3), M3)))
    y = [sum(sg[idx[S + (7, 8, 9)]] * M for S, M in zip(orbs(1), M1))]
    for k in range(3):
        pr = tuple(7 + j for j in range(3) if j != k)
        y.append((-1) ** k * sum(sg[idx[S + pr]] * M for S, M in zip(orbs(2), M2)))
    out = []
    for e0, e1, e2, e3 in itertools.product((1, -1), repeat=4):
        R = np.zeros((4, 4), np.int64); I = np.zeros((4, 4), np.int64)
        for mu in range(4):
            es = e0 if mu == 0 else e1; ea = e2 if mu == 0 else e3
            R += es * np.kron(h[mu], sig[mu][0]) - ea * np.kron(y[mu], sig[mu][1])
            I += es * np.kron(h[mu], sig[mu][1]) + ea * np.kron(y[mu], sig[mu][0])
        out.append([int(v) for v in charpoly_np(R[None], I[None])[0]])
    return out


def step8(s):
    print("Step 7. The witness is an isolated local optimum (both parity blocks)")
    D = 10 ** 9; low = None
    for blk in (EVEN, ODD):
        Hr, Hi = dense(list(zip(s, AOP)), blk)
        H = np.array(Hr, float) + 1j * np.array(Hi, float); w, V = np.linalg.eigh(H); v = V[:, -1]
        vr = [round(x.real * D) for x in v]; vi = [round(x.imag * D) for x in v]
        n2 = sum(x * x for x in vr) + sum(x * x for x in vi)
        # exact residual ||Hv - a v||^2; the other eigenvalues are <= 6, so sin(angle) <= residual/45
        a = Fr(round(w[-1] * D), D); res = Fr(0); need(a > 51, "Ritz value")
        for i in range(16):
            re = sum(Hr[i][j] * vr[j] - Hi[i][j] * vi[j] for j in range(16))
            im = sum(Hr[i][j] * vi[j] + Hi[i][j] * vr[j] for j in range(16))
            res += (re - a * vr[i]) ** 2 + (im - a * vi[i]) ** 2
        need(res / n2 < Fr(1, 10 ** 12), "residual")
        pos = {c: i for i, c in enumerate(blk)}
        for sg, op in zip(s, AOP):
            t = 0
            for c in blk:
                k, r = pbasis(op, c); x = (vr[pos[r]], vi[pos[r]]); y = (vr[pos[c]], vi[pos[c]]); z = IP[k]
                re = x[0] * y[0] + x[1] * y[1]; im = x[0] * y[1] - x[1] * y[0]; t += re * z[0] - im * z[1]
            val = sg * Fr(t, n2) - Fr(1, 10 ** 6); low = val if low is None else min(low, val)
    ok(low > Fr(106, 1000), "s_S <A_S> > 0.106 for all 210 quartets at both top eigenvectors")
    ok(2 < low * (Fr(5165, 100) - 6) / 2, "d < 0.106*(alpha-6)/2 holds for Hamming distance d = 1, 2")
    # direct spot checks: neighbours have norm < alpha
    rnd = random.Random(3)
    for _ in range(6):
        t = list(s)
        for i in rnd.sample(range(210), 2):
            t[i] = -t[i]
        for blk in (EVEN, ODD):
            p = charpoly_big(dense(list(zip(t, AOP)), blk))
            need(roots_above(p, Fr(5165, 100)) == 0, "neighbour norm")
    ok(True, "six random signings at Hamming distance 2: exact norm < 51.65 < alpha")


def main():
    print("PC-91221 verifier: exact arithmetic, single thread")
    s = step1(); step2(); step3(); reps = step4_5(); step6(reps); step7(s); step8(s)
    print("RESULT  0.2459910294 < alpha/210 <= eta_star <= 338/1323 < 0.2554801 < 1/sqrt(15)")
    print("RESULT  max norm over signings with a symmetry of order seven = alpha (exact)")
    print("ALL %d CHECKS PASSED" % NCHECK)


if __name__ == "__main__":
    try:
        main()
    except Fail as e:
        print("FAILED:", e); sys.exit(1)
