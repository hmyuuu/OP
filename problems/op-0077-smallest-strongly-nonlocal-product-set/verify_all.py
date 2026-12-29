#!/usr/bin/env python3
"""Independent verifier for proof.md (OP-0077).

  python3 -I -B verify_all.py        run every check, exit 0 only if all pass

Part 1-2 prove Theorem 1 (N(3)=12, N(4)=21, N(5)=32, N(6)<=48) by exact arithmetic.
Parts 3-7 test the building blocks of Theorems 2, 3 and 4 on small instances.
Those two theorems are proved by hand in proof.md; the tests are not a proof.

Exactness. Orthogonality is tested in Gaussian integers. Ranks are computed
modulo a prime P = 1 (mod 4) with i -> sqrt(-1). This is a ring homomorphism,
so rank mod P <= true rank. A full modular rank is therefore a proof.
A modular rank that is too small is only evidence; where a negative control
must be a proof, the counting bound or an explicit argument is used.
Standard library only, one thread, no network, no files read or written.
"""
import random
import sys
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, isqrt

COUNT = 0


def ok(cond, text):
    global COUNT
    if not cond:
        print("FAIL  " + text)
        sys.exit(1)
    COUNT += 1
    print("[%02d] PASS  %s" % (COUNT, text), flush=True)


def is_prime(n):
    return n > 1 and all(n % q for q in range(2, isqrt(n) + 1))


P = 2147483629
IU = next(pow(g, (P - 1) // 4, P) for g in range(2, 100)
          if pow(g, (P - 1) // 2, P) == P - 1)


# ------------------------------------------------------------ Gaussian vectors
def G(v):
    return [(x, 0) if type(x) is int else (x[0], x[1]) for x in v]


def ip(u, v):
    re = im = 0
    for (a, b), (c, d) in zip(u, v):
        re += a * c + b * d
        im += a * d - b * c
    return re, im


def orth(u, v):
    return ip(u, v) == (0, 0)


def orthogonal_set(S):
    return all(any(orth(s[X], t[X]) for X in range(3)) for i, s in enumerate(S) for t in S[:i])


def rank_mod(rows, cap):
    """rank mod P by row reduction with pivot rows stored from their pivot on"""
    piv, r = {}, 0
    for v in rows:
        n = len(v)
        for c in range(n):
            x = v[c] % P
            if not x:
                continue
            b = piv.get(c)
            if b is None:
                inv = pow(x, P - 2, P)
                piv[c] = [y * inv % P for y in v[c:]]
                r += 1
                break
            v[c:] = [(y - x * z) % P for y, z in zip(v[c:], b)]
        if r >= cap:
            break
    return r


def cut_rank(S, X):
    """(rank, D^2-1, number of useful pairs) for the joint party other than X"""
    Y, Z = [k for k in range(3) if k != X]
    w, wc = [], []
    for s in S:
        p = [((a * c - b * d) % P, (a * d + b * c) % P) for a, b in s[Y] for c, d in s[Z]]
        w.append([(a + b * IU) % P for a, b in p])
        wc.append([(a - b * IU) % P for a, b in p])
    D = len(w[0])
    use = [(i, j) for i in range(len(S)) for j in range(len(S)) if i != j and not orth(S[i][X], S[j][X])]
    rows = ([x * y % P for x in w[i] for y in wc[j]] for i, j in use)
    return rank_mod(rows, D * D - 1), D * D - 1, len(use) // 2


def L(d):
    n = 2
    while n * (n - 1) < 3 * ((d ** 4 - 1 + 1) // 2):
        n += 1
    return n


def orbits(reps):
    out = []
    for a, b, c in reps:
        for t in ((a, b, c), (c, a, b), (b, c, a)):
            if t not in out:
                out.append(t)
    return [[G(v) for v in s] for s in out]


# --------------------------------------------- explicit sets (cyclic orbit representatives)
C3 = [
    [[[10,6],0,[5,4]],[0,0,1],[1,1,0]],
    [[0,1,0],[2,0,1],[1,1,0]],
    [[[10,6],0,[5,4]],[[4,5],[-4,-5],[-6,-10]],[1,-1,-2]],
    [[1,-1,-2],[0,1,0],[[4,5],[16,25],[-6,-10]]],
]
C4 = [
    [[[34,25],0,0,[13,-31]],[[13,31],0,0,[-34,25]],[1,0,0,-1]],
    [[0,0,14,[-3,-12]],[0,1,0,0],[2,[0,1],0,[0,5]]],
    [[2,[0,1],0,[0,-1]],[0,0,0,1],[0,1,0,0]],
    [[2,[0,1],0,[0,-1]],[0,[10,34],[-12,-3],0],[1,[0,-2],0,0]],
    [[0,1,0,0],[[6,24],[-12,3],[-10,34],[-60,15]],[7,0,[12,3],[0,14]]],
    [[0,0,1,0],[0,0,14,[-3,-12]],[[12,3],0,[12,3],[0,14]]],
    [[2,[0,1],0,[0,-1]],[14,[15,32],0,[-3,-12]],[0,0,1,0]],
]
C5 = [
    [[[42,3],0,[24,10],[24,10],[-14,-36]],[[8,6],0,[-15,-18],[14,-6],[9,-1]],[0,0,1,1,[0,-1]]],
    [[19,19,-8,-8,[0,8]],[0,1,0,0,0],[[6,12],0,[10,-7],[0,-2],[-9,1]]],
    [[0,0,1,1,[0,-1]],[[8,16],0,[14,-1],[14,-1],[2,28]],[[2,14],0,[-1,-14],[14,-1],[15,13]]],
    [[[2,6],2,[-1,1],[2,1],[-2,1]],[0,0,[1,1],-1,-1],[[8,6],[-8,-6],[-1,-14],[-1,-14],[28,-2]]],
    [[[6,12],0,[1,-21],[-50,15],[30,-37]],[[11,8],[27,-8],0,[-12,-12],[12,12]],[0,1,0,0,0]],
    [[1,1,0,0,0],[[6,6],0,[3,6],7,[6,-5]],[0,0,1,-1,0]],
    [[0,1,0,0,0],[[7,4],0,[-6,4],[15,-5],[-17,15]],[[15,8],[-23,8],[0,19],0,[19,19]]],
    [[1,0,0,0,0],[1,0,0,0,0],[1,0,0,0,0]],
    [[0,0,[11,7],[17,-5],[1,-14]],[0,0,[11,7],[17,-5],[1,-14]],[0,0,[11,7],[17,-5],[1,-14]]],
    [[[11,17],[-1,3],[-5,17],[2,11],[10,11]],[0,0,[1,1],-1,-1],[[42,3],[-42,-3],[6,8],[6,8],[-16,12]]],
    [[[30,30],0,[-50,-27],[-50,-27],[-9,-4]],[12,12,19,19,[0,-19]],[0,1,0,0,0]],
    [[3,-3,[1,-9],[1,8],[1,2]],[[2,1],[-2,-1],-2,-2,[0,-4]],[0,0,[1,1],-1,-1]],
]
C6 = [
    [[0,0,0,1,0,1],[[5,14],[-6,6],[-17,-14],[11,20],0,[-11,-20]],[0,0,0,[3,6],[10,-9],[3,6]]],
    [[0,0,0,[37,4],[72,6],[-13,14]],[0,0,0,1,0,1],[0,[2,4],[-2,-4],[-1,-2],[15,-3],[1,2]]],
    [[1,[0,-1],0,0,0,0],[0,0,0,1,0,1],[0,[10,2],[-18,45],[8,8],[12,12],[-8,-8]]],
    [[0,0,[6,9],0,[3,-1],0],[0,0,1,0,0,0],[[15,10],[-5,-15],0,[13,6],[63,9],[8,-9]]],
    [[[17,1],[-12,-6],0,[15,-9],[-4,3],[3,-15]],[[8,1],[-5,-5],[8,-4],[3,6],[6,30],[-3,-6]],[0,0,1,0,0,0]],
    [[[30,36],[12,18],0,[-6,-9],[8,-1],[6,9]],[0,4,0,-2,-3,2],[0,0,0,3,-4,-3]],
    [[6,0,0,[-2,-3],0,[2,3]],[0,0,1,0,0,0],[[27,54],[-48,78],0,[-30,-12],[18,14],[30,12]]],
    [[0,0,0,[2,5],[2,-4],[5,-1]],[1,0,0,0,0,0],[[72,54],-54,0,[-54,29],[-24,-12],[18,11]]],
    [[0,[2,4],0,[-1,-2],-18,[1,2]],[0,[46,16],0,[-39,-54],0,[39,54]],[0,[2,11],[-9,-21],[2,11],0,[-2,-11]]],
    [[[6,6],[5,-14],0,0,0,0],[[4,10],[7,3],[11,2],[7,3],0,[-7,-3]],[0,[2,4],0,[-1,-2],-18,[1,2]]],
    [[[12,6],[3,-6],0,[-8,-3],0,[-14,9]],[[18,18],18,[30,-75],18,[-20,-20],-18],[0,0,1,0,0,0]],
    [[0,0,0,0,3,[-1,-2]],[0,0,0,1,0,1],[0,[54,39],[46,16],[8,23],0,[-8,-23]]],
    [[1,0,0,0,0,0],[[3,22],[-20,-8],[24,-2],[-20,-8],0,[20,8]],[0,3,0,[3,-7],[3,-3],[3,4]]],
    [[0,0,[4,4],0,[-15,6],0],[0,0,1,0,0,0],[3,[0,3],0,[-1,1],0,[2,1]]],
    [[0,0,0,1,0,1],[0,4,-4,-2,-3,2],[[12,6],[-6,12],0,[-3,8],0,[9,14]]],
    [[3,[-1,1],0,[-1,1],0,[1,-1]],[0,0,0,[14,10],[-61,22],[35,43]],[1,0,0,0,0,0]],
]
C4B = [
    [[1,0,[0,-1],0],[2,-1,[0,-1],-7],[0,7,[0,7],-2]],
    [[0,1,[0,-1],0],[[4,25],[-2,5],[-5,-2],[4,-10]],[2,0,[0,-2],-7]],
    [[1,-2,[0,1],0],[1,1,[0,1],-2],[1,1,[0,1],0]],
    [[[4,10],[4,-25],[25,4],0],[0,0,0,1],[2,-4,[0,2],-7]],
    [[0,1,[0,-1],0],[6,-1,[0,-1],2],[1,-1,[0,1],0]],
    [[0,1,[0,-1],0],[0,1,[0,1],1],[3,1,[0,-1],0]],
    [[1,0,[0,-1],0],[51,2,[0,2],14],[0,7,[0,7],-2]],
    [[0,0,0,1],[1,1,[0,1],0],[1,1,[0,1],0]],
]


# ------------------------------------------------------------ generic orthogonal bases
rng = random.Random(77)


def prim(v):
    g = 0
    for a, b in v:
        g = gcd(g, gcd(a, b))
    return [(a // g, b // g) for a, b in v]


def comb(coef, vecs):
    out = [(0, 0)] * len(vecs[0])
    for (a, b), v in zip(coef, vecs):
        out = [(x + a * c - b * d, y + a * d + b * c) for (x, y), (c, d) in zip(out, v)]
    return out


def gram_schmidt(vs):
    out = []
    for v in vs:
        v = [(Fraction(a), Fraction(b)) for a, b in v]
        for u in out:
            r, i = ip(u, v)
            n = ip(u, u)[0]
            v = [(x - (r * a - i * b) / n, y - (r * b + i * a) / n) for (x, y), (a, b) in zip(v, u)]
        m = 1
        for z in v:
            for f in z:
                m = m * f.denominator // gcd(m, f.denominator)
        w = [(int(x * m), int(y * m)) for x, y in v]
        if any(z != (0, 0) for z in w):
            out.append(prim(w))
    return out


def rnd(k, n=5):
    while True:
        v = [(rng.randint(-n, n), rng.randint(-n, n)) for _ in range(k)]
        if all(z != (0, 0) for z in v):
            return v


def basis_of(vecs):
    """random orthogonal basis of span(vecs)"""
    while True:
        o = gram_schmidt([comb(rnd(len(vecs), 7), vecs) for _ in vecs])
        if len(o) == len(vecs):
            return o


def unit(k, d):
    return [(int(t == k), 0) for t in range(d)]


def windmill(A1, A2, A3, C1, C2, C3):
    out = []
    for A, C, typ in ((A1, C1 + C2, "c"), (A1 + A2, C3, "a"), (A3, C2 + C3, "c"), (A2 + A3, C1, "a")):
        if typ == "c":
            out += [(prim(comb(rnd(len(A)), A)), c) for c in basis_of(C)]
        else:
            out += [(a, prim(comb(rnd(len(C)), C))) for a in basis_of(A)]
    return out


def one_party_rank(T, X):
    """rank of span{|c><c'| : a not orth a'} for bipartite T; X = 1 for c, 0 for a"""
    red = [[(a + b * IU) % P for a, b in t[X]] for t in T]
    con = [[(a - b * IU) % P for a, b in t[X]] for t in T]
    n = len(red[0])
    return rank_mod([[x * y % P for x in red[i] for y in con[j]] for i in range(len(T)) for j in range(len(T))
                     if i != j and not orth(T[i][1 - X], T[j][1 - X])], n * n)


def pad(S, d):
    """construction of Theorem 3: returns S, windmill states, link states in dimension d+1"""
    S = [[v + [(0, 0)] for v in s] for s in S]
    e = unit(d, d + 1)

    def frame():
        """orthogonal basis of H whose vectors all have the same integer norm (scaled reflection)"""
        v = rnd(d)
        n = ip(v, v)[0]
        return n, [[((n if t == j else 0) - 2 * (c * v[j][0] + f * v[j][1]), -2 * (f * v[j][0] - c * v[j][1]))
                    for t, (c, f) in enumerate(v)] + [(0, 0)] for j in range(d)]
    nA, A = frame()
    nB, B = frame()
    _, C = frame()
    h, h2, h1, f, g, k = A[0], A[1], B[0], d // 2, (d - 2) // 2, (d - 1) // 2
    J = [[e, b, c] for b, c in windmill(B[:f], [e], B[f:], C[:f], [e], C[f:])]
    J += [[a, e, c] for a, c in windmill(A[2:2 + g], [h, h2], A[2 + g:], C[:f], [e], C[f:])]
    Ay = gram_schmidt([h2] + [comb(rnd(d), A) for _ in range(d + 2)])[1:]
    By = gram_schmidt([h1] + [comb(rnd(d), B) for _ in range(d + 2)])[1:]
    J += [[a, b, e] for a, b in windmill(Ay[:k], [h2], Ay[k:], By[:k], [h1], By[k:])]

    def pm(n, u, s):
        return [(n * a + s * x, s * y) for (a, _), (x, y) in zip(e, u)]
    K = [[pm(nA, h, 1), e, e], [pm(nA, h, -1), e, e], [h2, pm(nB, h1, 1), e], [h2, pm(nB, h1, -1), e]]
    return S, J, K


# ------------------------------------------------------------ arithmetic in Q(sqrt 6)
class Q6:
    def __init__(self, a, b=0):
        self.a, self.b = Fraction(a), Fraction(b)

    def __add__(self, o):
        o = o if isinstance(o, Q6) else Q6(o)
        return Q6(self.a + o.a, self.b + o.b)
    __radd__ = __add__

    def __neg__(self):
        return Q6(-self.a, -self.b)

    def __sub__(self, o):
        return self + (-(o if isinstance(o, Q6) else Q6(o)))

    def __rsub__(self, o):
        return Q6(o) - self

    def __mul__(self, o):
        o = o if isinstance(o, Q6) else Q6(o)
        return Q6(self.a * o.a + 6 * self.b * o.b, self.a * o.b + self.b * o.a)
    __rmul__ = __mul__

    def inv(self):
        n = self.a ** 2 - 6 * self.b ** 2
        return Q6(self.a / n, -self.b / n)

    def __eq__(self, o):
        o = o if isinstance(o, Q6) else Q6(o)
        return self.a == o.a and self.b == o.b

    def positive(self):
        a, b = self.a, self.b
        if a >= 0 and b >= 0:
            return a > 0 or b > 0
        if a <= 0 and b <= 0:
            return False
        return (a * a > 6 * b * b) if a > 0 else (6 * b * b > a * a)


# ------------------------------------------------------------ Lemma 3
def zone_rank(p, Dset, use1=True, use2=True):
    """rank of the equations of Lemma 3 for zones Z_p and fine dimension 1; also the number of unknowns"""
    q = next(x for x in range(10 ** 6 * p + 1, 10 ** 9, p) if is_prime(x))
    om = next(z for z in (pow(g, (q - 1) // p, q) for g in range(2, 100)) if z != 1)
    Z = range(p)
    bad = {z for z in product(Z, repeat=4) if z[0] == z[2] or z[1] == z[3] or (z[0] + z[1] - z[2] - z[3]) % p == 0}
    piv = {}
    for kind in (0, 1):
        if not (use1, use2)[kind]:
            continue
        for k, l, u, v in product(Dset, Dset, Z, Z):
            if (k, u) == (l, v):
                continue
            row = {}
            for s, t in product(Z, Z):
                z = (s, u, t, v) if kind == 0 else (u, s, v, t)
                if z in bad:
                    row[z] = pow(om, (l * t - k * s) % p, q)
            while row:
                c = min(row)
                if c not in piv:
                    i = pow(row[c], q - 2, q)
                    piv[c] = {a: x * i % q for a, x in row.items()}
                    break
                f = row[c]
                for a, x in piv[c].items():
                    y = (row.get(a, 0) - f * x) % q
                    if y:
                        row[a] = y
                    else:
                        row.pop(a, None)
    return len(piv), len(bad)


def difference_set(p):
    w = isqrt(p - 1) + 1
    return sorted({x % p for x in range(2 * w)} | {j * w % p for j in range(1, -(-p // w) + 2)})


# ------------------------------------------------------------ main
def main():
    print("== 1. arithmetic and counting bound ==")
    ok(is_prime(P) and P % 4 == 1 and IU * IU % P == P - 1, "P = %d is prime, 1 mod 4, IU^2 = -1" % P)
    ok([L(d) for d in (3, 4, 5, 6)] == [12, 21, 32, 45], "L(3), L(4), L(5), L(6) = 12, 21, 32, 45")
    ok(31 * 30 < 3 * 312 <= 32 * 31, "d = 5: 31*30 = 930 < 936 <= 992 = 32*31, so 31 states are not enough")
    ok(all(0 <= 2 * L(d) ** 2 - 3 * (d ** 4 - 1) and 2 * (L(d) - 2) ** 2 < 3 * d ** 4 for d in range(3, 120)),
       "sqrt(3/2)*sqrt(d^4-1) <= L(d) < sqrt(3/2)*d^2 + 2 for 3 <= d < 120")

    print("== 2. Theorem 1: explicit sets (exact proof) ==")
    for d, reps in ((3, C3), (4, C4), (5, C5)):
        S = orbits(reps)
        ok(len(S) == L(d) and all(len(v) == d and any(z != (0, 0) for z in v) for s in S for v in s),
           "d = %d: the orbits give %d nonzero product states" % (d, len(S)))
        ok(orthogonal_set(S), "d = %d: all %d pairs are orthogonal (Gaussian integers)" % (d, len(S) * (len(S) - 1) // 2))
        r = [cut_rank(S, X) for X in range(3)]
        ok(all(a == b for a, b, _ in r), "d = %d: ranks BC/AC/AB = %s of %d, useful pairs %s, so N(%d) = %d"
           % (d, "/".join(str(a) for a, _, _ in r), d ** 4 - 1, "/".join(str(u) for _, _, u in r), d, len(S)))
    S5 = orbits(C5)
    print("   negative controls")
    ok(all(cut_rank(S5[:k] + S5[k + 1:], 0)[0] < 624 for k in (0, 7, 31)),
       "d = 5: three 31-state subsets are rejected (also excluded by the counting bound)")
    T = [[list(v) for v in s] for s in S5]
    T[0][0][0] = (T[0][0][0][0] + 1, T[0][0][0][1])
    ok(not orthogonal_set(T), "d = 5: adding 1 to one amplitude breaks orthogonality")
    ok(not orthogonal_set(S5 + S5[:1]), "d = 5: a repeated state is rejected")
    B3 = [[unit(k, 3) for k in t] for t in product(range(3), repeat=3)]
    ok(orthogonal_set(B3) and [cut_rank(B3, X)[0] for X in range(3)] == [72] * 3,
       "the 27 computational-basis states of d = 3 have rank 72 < 80 and are rejected")
    S = orbits(C6)
    ok(len(S) == 48 and orthogonal_set(S), "d = 6: 48 states in 16 cyclic orbits, all 1128 pairs orthogonal")
    ok(all([s[2], s[0], s[1]] in S for s in S) and cut_rank(S, 0)[0] == 1295,
       "d = 6: rank BC = 1295 of 1295; the cyclic symmetry gives AC and AB, so 45 <= N(6) <= 48")
    print("== 3. Lemma 1 (windmill) ==")
    good = True
    for a, c in (((1, 1, 1), (1, 1, 1)), ((1, 2, 1), (1, 1, 2)), ((2, 1, 2), (2, 1, 2)), ((2, 2, 1), (1, 2, 2))):
        n, m = sum(a), sum(c)
        A, C = [unit(k, n) for k in range(n)], [unit(k, m) for k in range(m)]
        W = windmill(A[:a[0]], A[a[0]:a[0] + a[1]], A[a[0] + a[1]:], C[:c[0]], C[c[0]:c[0] + c[1]], C[c[0] + c[1]:])
        good &= len(W) == n + m + a[1] + c[1]
        good &= all(orth(s[0], t[0]) or orth(s[1], t[1]) for i, s in enumerate(W) for t in W[:i])
        good &= all(all(s[0][k] == (0, 0) for k in range(a[0], a[0] + a[1]))
                    or all(s[1][k] == (0, 0) for k in range(c[0], c[0] + c[1])) for s in W)
        good &= one_party_rank(W, 1) == m * m - 1 and one_party_rank(W, 0) == n * n - 1
    ok(good, "four shapes: orthogonal, centre empty, size formula (3), both one-party ranks equal dim^2 - 1")
    A = [unit(k, 4) for k in range(4)]
    W = windmill(A[:1], A[1:3], A[3:], A[:1], A[1:3], A[3:])
    ok(one_party_rank(W[:3], 1) < 15, "control: tile T1 alone does not give rank 15")

    print("== 4. Theorem 3 and Theorem 4 with e = 1: 4 -> 5 levels ==")
    S, J, K = pad(orbits(C4), 4)
    ok(len(J) + len(K) == 6 * 4 + 14 and len(S + J + K) == 59, "21 + 34 windmill + 4 link states = 59 = N(4) + 6*4 + 14")
    ok(orthogonal_set(S + J + K), "the 59 states are mutually orthogonal")
    ok([cut_rank(S + J + K, X)[0] for X in range(3)] == [624] * 3, "ranks 624/624/624: strongest nonlocal in 5x5x5")
    ok([cut_rank(S + J, X)[0] for X in range(3)] == [624, 623, 622],
       "control: without link states the ranks are 624/623/622, as Step 5 predicts")
    ok([cut_rank(S + J + K[:2], X)[0] for X in range(3)] == [624, 624, 623],
       "control: with only kappa+- the ranks are 624/624/623, as Step 5 predicts")
    ok(48 + 6 * 6 + 14 == 98 < 6 * 49 - 18 * 7 + 24, "N(7) <= N(6) + 50 <= 98, below the published size 192")

    print("== 5. Connector level (Steps 1-4 of Theorem 4) ==")
    S = orbits(C4B)
    ok(len(S) == 24 and orthogonal_set(S) and all(cut_rank(S, X)[0] == 255 for X in range(3)),
       "base set: 24 states in 4x4x4 with ranks 255/255/255")
    s, t = next((i, j) for i in range(24) for j in range(i) if orth(S[i][0], S[j][0])
                and not orth(S[i][1], S[j][1]) and not orth(S[i][2], S[j][2]))
    A2, C2 = gram_schmidt([S[s][0], S[t][0]]), gram_schmidt([S[s][2], S[t][2]])
    Ar, Cr = gram_schmidt(A2 + [rnd(4), rnd(4)])[2:], gram_schmidt(C2 + [rnd(4), rnd(4)])[2:]
    S = [[a, b + [(int(k in (s, t)), 0)], c] for k, (a, b, c) in enumerate(S)]
    J = [[a, unit(4, 5), c] for a, c in windmill(Ar[:1], A2, Ar[1:], Cr[:1], C2, Cr[1:])]
    ok(orthogonal_set(S + J), "two A-orthogonal states share a new B-level; the windmill around their hull is orthogonal to all")
    r0, r1 = [cut_rank(S, X)[0] for X in (0, 2)], [cut_rank(S + J, X)[0] for X in (0, 2)]
    ok(r1 == [398, 398], "ranks 398/398 = 400 - 2: only the scalars on Q and P_x are left, as Step 4 predicts")
    ok(max(r0) < 398, "control: without the windmill the ranks are %d/%d" % tuple(r0))

    print("== 6. Colouring rule of Lemma 2, exact in Q(sqrt 6) ==")
    p0 = 1 - Q6(0, Fraction(1, 3))          # 1 - sqrt(2/3)
    th, third = 4 * p0, Q6(Fraction(1, 3))
    eta = (6 * p0 - 1) * (3 * (1 - th)).inv()
    p1 = 1 - p0 - eta
    ok(p0 * p0 - 2 * p0 + third == 0 and (1 - p0) * (1 - p0) == Fraction(2, 3), "p0 = 1 - sqrt(2/3) satisfies (4)")
    ok(all(x.positive() and (1 - x).positive() for x in (p0, th, eta, p1)), "p0, theta, eta, p1 lie strictly between 0 and 1")
    tab = {"BAA": (p0, eta, p1), "CAA": (p0, p1, eta), "BAB": (eta, p0, p1), "CAB": (third,) * 3,
           "BCA": (third,) * 3, "CCA": (eta, p1, p0), "BCB": (p1, p0, eta), "CCB": (p1, eta, p0)}
    need = {0: ((1, "A"), (2, "A")), 1: ((0, "B"), (2, "B")), 2: ((0, "C"), (1, "C"))}

    def events(b):
        return [X for X in range(3) if all(b[k] == v for k, v in need[X])]
    ok(all(len(events(b)) <= 1 for b in tab), "at most one of the events A, B, C is possible for each bit pattern")
    ok(all(sum(row, Q6(0)) == 1 for row in tab.values()), "each row of the table sums to 1")

    def conditional(table):
        out = []
        for X in range(3):
            fix = [k for k, _ in need[X]]
            free = 3 - sum(fix)
            for vals in product(*[{0: "BC", 1: "AC", 2: "AB"}[k] for k in fix]):
                tot = Q6(0)
                for v in {0: "BC", 1: "AC", 2: "AB"}[free]:
                    b = [None] * 3
                    b[fix[0]], b[fix[1]], b[free] = vals[0], vals[1], v
                    ev = events(b)
                    # event X itself is excluded (tail is active); another event Y gives colour Y != X
                    w = (1 - th) if ev and ev[0] != X else Q6(1)
                    tot = tot + Fraction(1, 2) * w * table["".join(b)][X]
                out.append(tot)
        return out
    c = conditional(tab)
    ok(len(c) == 12 and all(x == p0 for x in c), "all 12 conditional colour probabilities equal p0 exactly")
    ok(not all(x == p0 for x in conditional({b: (third,) * 3 for b in tab})), "control: a uniform table fails this test")
    ok((1 - p0) * Q6(0, Fraction(1, 2)) == 1, "1/beta = sqrt(6)/2 = sqrt(3/2)")

    print("== 7. Lemma 3 ==")
    primes = [p for p in range(5, 1500) if is_prime(p)]
    good = True
    for p in primes:
        D = difference_set(p)
        c = Counter((a - b) % p for a in D for b in D)
        good &= all(c[m] >= 2 for m in range(p)) and (len(D) - 4) ** 2 <= 9 * p
    ok(good, "all primes 5 <= L < 1500: each difference occurs at least twice in D and |D| <= 3 sqrt(L) + 4")
    r, n = zone_rank(7, (0, 1, 3, 6) if min(Counter((a - b) % 7 for a in (0, 1, 3, 6) for b in (0, 1, 3, 6)).values()) >= 2
                     else (0, 1, 2, 4))
    ok((r, n) == (930, 931), "L = 7, |D| = 4: the equations on the %d bad blocks have rank %d, so only scalars are left" % (n, r))
    ok(zone_rank(7, (0, 1, 3))[0] < 930, "control: |D| = 3 (each difference once) is not enough")
    ok(zone_rank(7, difference_set(7), use2=False)[0] < 930, "control: F1 without F2 is not enough")
    print("ALL %d CHECKS PASSED" % COUNT)
    print("Proved here: N(3) = 12, N(4) = 21, N(5) = 32, 45 <= N(6) <= 48. In proof.md: N(d)/d^2 -> sqrt(3/2).")
    print("Not decided: whether N(d) = L(d) for every d >= 6 (partial result).")


if __name__ == "__main__":
    main()
