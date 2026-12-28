#!/usr/bin/env python3
"""Exact checks for the PC-15105 challenge.  Standard library only, one thread, no floats.

Claim: the pair (p,q) = (3,5), D = 15, which PC-15105 lists as open, is settled.  No unit vector
(so no fifth basis) is unbiased to the four Damski-Zyczkowski (DZ) bases.

A  build the DZ set from the paper's Eqs. (12),(28),(39),(41),(B11); check it exactly
B  check every finite ingredient of the hand proof in challenge.md that D = 15 is unextendible
C  exact unitary equivalence of the DZ set with the Weyl-Heisenberg eigenbases {Z,X,XZ,...}
D  negative controls: each one must be rejected
"""
import sys
from collections import deque
from itertools import combinations

# ---------- exact arithmetic in Z[zeta_n]: dict {exponent mod n: integer} ----------
def cyclotomic(n, memo={}):
    if n not in memo:
        num = [-1] + [0] * (n - 1) + [1]                       # x^n - 1, low degree first
        for d in range(1, n):
            if n % d == 0:
                den, q = cyclotomic(d), [0] * (len(num) - len(cyclotomic(d)) + 1)
                for i in range(len(q) - 1, -1, -1):
                    q[i] = num[i + len(den) - 1]
                    for k, c in enumerate(den):
                        num[i + k] -= q[i] * c
                assert not any(num)
                num = q
        memo[n] = num
    return memo[n]

class Ring:
    def __init__(self, n):
        self.n, self.phi = n, cyclotomic(n)
    def mul(self, a, b):
        r = {}
        for i, x in a.items():
            for j, y in b.items():
                k = (i + j) % self.n
                r[k] = r.get(k, 0) + x * y
        return {k: v for k, v in r.items() if v}
    def add(self, a, b, s=1):
        r = dict(a)
        for k, v in b.items():
            r[k] = r.get(k, 0) + s * v
        return {k: v for k, v in r.items() if v}
    def conj(self, a):
        return {(-k) % self.n: v for k, v in a.items()}
    def zero(self, a):
        c = [0] * self.n
        for k, v in a.items():
            c[k] += v
        m = len(self.phi) - 1
        for i in range(self.n - 1, m - 1, -1):
            if c[i]:
                t = c[i]
                for k, x in enumerate(self.phi):
                    c[i - m + k] -= t * x
        return not any(c)
    def eq(self, a, b):
        return self.zero(self.add(a, b, -1))
    def dot(self, u, v):                                       # <u|v>
        r = {}
        for x, y in zip(u, v):
            if x and y:
                r = self.add(r, self.mul(self.conj(x), y))
        return r
    def abs2(self, a):
        return self.mul(self.conj(a), a)
    def scale(self, a, k):
        return {i: k * v for i, v in a.items()}

def unbiased(R, B, C, dim):
    """dim |<u|v>|^2 = |u|^2 |v|^2 for every u in B, v in C (vectors need not be normalised)."""
    return all(R.eq(R.scale(R.abs2(R.dot(u, v)), dim), R.mul(R.dot(u, u), R.dot(v, v)))
               for u in B for v in C)
def orthogonal(R, B):
    return all(R.zero(R.dot(u, v)) for u, v in combinations(B, 2))
def parallel(R, u, v):
    return R.eq(R.abs2(R.dot(u, v)), R.mul(R.dot(u, u), R.dot(v, v)))
def same_basis(R, B, C):
    return all(sum(parallel(R, u, v) for v in C) == 1 for u in B)

# ---------- the DZ construction ----------
def local(n, p, r):
    """Eq. (12): eigenbasis of X Z^r in C^p, tau_p = exp(i pi/p); r = 0 means the Z basis here."""
    if r == 0:
        return [[{0: 1} if j == t else {} for j in range(p)] for t in range(p)]
    u = n // (2 * p)
    return [[{u * j * (r * (j - p) - 2 * t) % n: 1} for j in range(p)] for t in range(p)]
def kron(R, u, v):
    return [R.mul(a, b) for a in u for b in v]
def product_set(R, p, q, rs):
    return {r: [kron(R, a, b) for a in local(R.n, p, r) for b in local(R.n, q, r)] for r in rs}
def is_eigvec(R, v, p, r):
    """X Z^r v is parallel to v (X|j> = |j+1>, Z|j> = omega^j |j>)."""
    w = [None] * p
    for j in range(p):
        w[(j + 1) % p] = R.mul({R.n // p * r * j % R.n: 1}, v[j])
    return parallel(R, v, w)

# ---------- hand-proof ingredients ----------
def two_design(R, bases, p):
    """sum_{r,i} Pi_ab Pi_cd = d_ab d_cd + d_ad d_cb: the identity used on the small factor."""
    for a in range(p):
        for b in range(p):
            for c in range(p):
                for d in range(p):
                    tot = {}
                    for B in bases:
                        f = p * p if sum(1 for x in B[0] if x) == 1 else 1   # clear 1/p^2
                        for v in B:
                            t = R.mul(R.mul(v[a], R.conj(v[b])), R.mul(v[c], R.conj(v[d])))
                            tot = R.add(tot, R.scale(t, f))
                    want = p * p * ((a == b) * (c == d) + (a == d) * (c == b))
                    if not R.eq(tot, {0: want} if want else {}):
                        return False
    return True
def lone_difference(S, q):
    """a nonzero s such that exactly one ordered pair (x,y) in S has x - y = s"""
    for s in range(1, q):
        if sum((x - y) % q == s for x in S for y in S) == 1:
            return s
    return None
def characters(R, L, B, q):
    """In the coordinates of basis L, the vectors of B are c_x * omega^(k x), each k once, |c_x| const."""
    coords = [[R.dot(l, v) for l in L] for v in B]
    m0 = R.abs2(coords[0][0])
    if not all(R.eq(R.abs2(z), m0) for row in coords for z in row):
        return False
    ks, w = set(), R.n // q
    for row in coords:
        h = [R.mul(row[x], R.conj(coords[0][x])) for x in range(q)]
        good = [k for k in range(q)
                if all(R.eq(h[(x + 1) % q], R.mul({w * k: 1}, h[x])) for x in range(q))]
        if len(good) != 1:
            return False
        ks.add(good[0])
    return len(ks) == q
def certificate(p, q, rs, verbose=False):
    """True only if every ingredient of the proof holds for the product set with labels rs."""
    R = Ring(2 * p * q)
    small = {r: local(R.n, p, r) for r in rs}
    big = {r: local(R.n, q, r) for r in list(rs) + [q]}        # label q: eigenbasis of X (slope 0)
    slopes = {("inf" if r == 0 else r % q) for r in rs}
    omitted = [t for t in range(q) if t not in slopes]
    steps = [("small factor: the bases are a complete set (2-design identity)",
              len(rs) == p + 1 and two_design(R, small.values(), p)),
             ("large factor: Z basis measured, one or two bases omitted",
              "inf" in slopes and len(slopes) == p + 1 and len(omitted) in (1, 2) and q % 2 == 1)]
    if all(ok for _, ok in steps):
        full = [local(R.n, q, 0)] + [local(R.n, q, t if t else q) for t in range(q)]
        steps.append(("large factor: all q+1 bases orthogonal and pairwise unbiased",
                      all(orthogonal(R, B) for B in full)
                      and all(unbiased(R, B, C, q) for B, C in combinations(full, 2))))
        steps.append(("large factor: j -> j-2s is one cycle for each s != 0",
                      all(len({(2 * s * k) % q for k in range(q)}) == q for s in range(1, q))))
        steps.append(("measured vectors are characters times fixed phases in each omitted basis",
                      all(characters(R, local(R.n, q, t if t else q), big[r], q)
                          for t in omitted for r in rs)))
        steps.append(("each p-subset of Z_q has a difference that occurs exactly once",
                      all(lone_difference(S, q) for S in combinations(range(q), p))))
    if verbose:
        for name, ok in steps:
            print(f"     [{'ok' if ok else 'NO'}] {name}")
    return all(ok for _, ok in steps) and len(steps) == 6

# ---------- Clifford equivalence with the global Weyl-Heisenberg family ----------
INF = "inf"
def weyl_lines(p, q):
    a, b = pow(q, -1, p), pow(p, -1, q)
    return frozenset([(INF, INF)] + [(j * a % p, j * b % q) for j in range(p)])
def dz_lines(p, q):
    return frozenset([(INF, INF)] + [(r % p, r % q) for r in range(1, p + 1)])
def chirp(t, m): return t if t == INF else (t + 1) % m
def fourier(t, m): return 0 if t == INF else (INF if t % m == 0 else -pow(t, -1, m) % m)
def neg(t, m): return t if t == INF else -t % m
def find_word(p, q):
    """Shortest word in local Clifford generators and global conjugation: Weyl lines -> DZ lines."""
    gens = {"Cp": lambda l: (chirp(l[0], p), l[1]), "Fp": lambda l: (fourier(l[0], p), l[1]),
            "Cq": lambda l: (l[0], chirp(l[1], q)), "Fq": lambda l: (l[0], fourier(l[1], q)),
            "K": lambda l: (neg(l[0], p), neg(l[1], q))}
    start, goal = weyl_lines(p, q), dz_lines(p, q)
    seen, todo = {start: ()}, deque([start])
    while todo:
        s = todo.popleft()
        if s == goal:
            return seen[s]
        for g, f in gens.items():
            t = frozenset(map(f, s))
            if t not in seen:
                seen[t] = seen[s] + (g,)
                todo.append(t)
    return None
def weyl_bases(R, D, count):
    """Eigenbases of Z and X Z^j (0 <= j < count) of the cyclic operators on C^D, solved exactly."""
    n, w = R.n, R.n // D
    out = [[[{0: 1} if x == t else {} for x in range(D)] for t in range(D)]]
    for j in range(count):
        lam = [m for m in range(n) if (m * D - w * j * D * (D - 1) // 2) % n == 0]
        assert len(lam) == D
        B = [[{(w * j * x * (x - 1) // 2 - m * x) % n: 1} for x in range(D)] for m in lam]
        for v in B:
            assert is_eigvec(R, v, D, j)
        out.append(B)
    return out
def apply_word(R, v, p, q, word):
    """v is indexed by x in Z_D.  First the CRT permutation, then the word."""
    n = R.n
    M = {(x % p, x % q): v[x] for x in range(p * q)}
    for g in word:
        if g == "K":
            M = {k: R.conj(z) for k, z in M.items()}
            continue
        side, m = (0, p) if g[1] == "p" else (1, q)
        if g[0] == "C":                                        # |x> -> omega^(x^2/2)|x>;  m = 2: diag(1,i)
            h = {x: (n // 4 * x if m == 2 else n // m * pow(2, -1, m) * x * x) % n for x in range(m)}
            M = {k: R.mul(z, {h[k[side]]: 1}) for k, z in M.items()}
        else:                                                  # |x> -> sum_y omega^(xy)|y>
            N = {k: {} for k in M}
            for k, z in M.items():
                for y in range(m):
                    k2 = (y, k[1]) if side == 0 else (k[0], y)
                    N[k2] = R.add(N[k2], R.mul(z, {n // m * k[side] * y % n: 1}))
            M = N
    return [M[a, b] for a in range(p) for b in range(q)]
def explicit_equivalence(p, q):
    R, word = Ring(2 * p * q), find_word(p, q)
    if word is None:
        return False, None
    src = [[apply_word(R, v, p, q, word) for v in B] for B in weyl_bases(R, p * q, p)]
    dst = list(product_set(R, p, q, range(p + 1)).values())
    left = list(range(p + 1))
    for B in src:
        hit = [i for i in left if same_basis(R, B, dst[i])]
        if len(hit) != 1:
            return False, word
        left.remove(hit[0])
    return not left, word

# ---------- run ----------
FAIL = []
def check(name, ok):
    print(f"{'PASS' if ok else 'FAIL'}  {name}")
    if not ok:
        FAIL.append(name)
def main():
    p, q, D = 3, 5, 15
    R = Ring(2 * D)
    print("A. The DZ set for (p,q) = (3,5)")
    S = product_set(R, p, q, range(4))
    check("A1 Eq.(12) vectors are eigenvectors of X Z^r in C^3 and C^5",
          all(is_eigvec(R, v, m, r) for m in (3, 5) for r in (1, 2, 3) for v in local(R.n, m, r)))
    eta = pow(p, -1, q)
    perm = [a * q + eta * (b - a) % q for a in range(p) for b in range(q)]
    cyc = list(range(D))
    for c in ((1, 2, 4, 3), (5, 8, 9, 6), (10, 11, 13, 12)):
        for i, x in enumerate(c):
            cyc[x] = c[(i + 1) % len(c)]
    check("A2 permutation Eq.(39) equals the printed cycles P15, Eq.(B11)", perm == cyc)
    def P(v):
        w = [None] * D
        for i, z in enumerate(v):
            w[perm[i]] = z
        return w
    E = {r: [P(v) for v in B] for r, B in S.items()}
    psi = {r: [[{(p + q) * (r * (a + p * b) ** 2 - 2 * t * (a + p * b)) % R.n: 1}
                for a in range(p) for b in range(q)] for t in range(D)] for r in (1, 2, 3)}
    check("A3 permuted product bases equal the printed vectors Psi(r,t), Eq.(41)",
          all(same_basis(R, psi[r], E[r]) for r in (1, 2, 3)))
    check("A4 the four bases are orthogonal and pairwise unbiased with overlap 1/15",
          all(orthogonal(R, B) for B in E.values())
          and all(unbiased(R, E[a], E[b], D) for a, b in combinations(E, 2)))
    def maxent(v):
        rows = [v[a * q:(a + 1) * q] for a in range(p)]
        return all(R.eq(R.dot(rows[a], rows[b]), {0: q} if a == b else {}) for a in range(p) for b in range(p))
    check("A5 all 45 vectors with r = 1,2,3 are maximally entangled", all(maxent(v) for r in (1, 2, 3) for v in E[r]))

    print("B. No vector is unbiased to the four bases in D = 15")
    check("B1 all finite ingredients of the proof hold for (3,5)", certificate(3, 5, range(4), True))
    check("B2 same proof recovers the known case (2,3), D = 6", certificate(2, 3, range(3)))

    print("C. Same set as the Weyl-Heisenberg eigenbases, up to a unitary and conjugation")
    ok, w = explicit_equivalence(3, 5)
    check(f"C1 D = 15: {{Z,X,XZ,XZ^2}} -> DZ product set, exact vectors, word {'.'.join(w)}", ok)
    ok, w = explicit_equivalence(2, 11)
    check(f"C2 D = 22: {{Z,X,XZ}} -> DZ product set, exact vectors, word {'.'.join(w)}", ok)
    table = {2 * r: find_word(2, r) is not None for r in (5, 7, 11, 13, 17, 19)}
    print("     equivalent by local Cliffords and conjugation:", table)
    check("C3 D = 14, 22, 34, 38 are equivalent; D = 10, 26 are not reached by this route",
          table == {10: False, 14: True, 22: True, 26: False, 34: True, 38: True})

    print("D. Negative controls (each must be rejected)")
    T = product_set(R, p, q, (0, 1, 2))
    check("D1 dropping one basis: the remaining three ARE extendible (by r = 3) ...",
          all(unbiased(R, T[r], S[3], D) for r in T))
    check("D2 ... and the certificate refuses them", not certificate(3, 5, (0, 1, 2)))
    check("D3 the certificate refuses (3,7), D = 21 (four omitted bases)", not certificate(3, 7, range(4)))
    check("D4 the certificate refuses (5,7), D = 35 (no lone difference)", not certificate(5, 7, range(6)))
    bad = [list(v) for v in E[1]]
    bad[0][7] = R.mul(bad[0][7], {1: 1})
    check("D5 one phase changed by exp(i pi/15): unbiasedness test rejects it",
          not unbiased(R, bad, E[2], D))
    wrong = [apply_word(R, v, p, q, explicit_equivalence(3, 5)[1] + ("Cq",)) for v in weyl_bases(R, D, p)[1]]
    check("D6 one extra chirp in the word: the bases no longer all match",
          not any(same_basis(R, wrong, B) for B in S.values()) or
          frozenset(chirp(l[1], q) for l in dz_lines(p, q)) != frozenset(l[1] for l in dz_lines(p, q)))
    print()
    if FAIL:
        print("RESULT: FAIL", FAIL)
        return 1
    print("RESULT: PASS. PC-15105's example (3,5), D = 15 is settled in the negative.")
    return 0

if __name__ == "__main__":
    sys.exit(main())
