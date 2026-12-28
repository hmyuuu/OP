#!/usr/bin/env python3
"""Exact checks for proof.md (OP-0054, partial results). Standard library only.
Contributor: Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
Pauli vectors are listed over the 64 strings (a,b,c), 0=1, 1=X, 2=Y, 3=Z. Exit code 0 iff all checks pass."""
import itertools, random, sys
from fractions import Fraction as F

STR = list(itertools.product(range(4), repeat=3)); IDX = {s: i for i, s in enumerate(STR)}
WT = [sum(x > 0 for x in s) for s in STR]
W = {k: [i for i in range(64) if WT[i] == k] for k in range(4)}
PAIR = {c: [i for i in W[2] if STR[i][c] == 0] for c in range(3)}   # pair complementary to qubit c
rng = random.Random(54); fails = []; count = 0

def check(name, ok):
    global count
    count += 1; print(("PASS  " if ok else "FAIL  ") + name)
    if not ok: fails.append(name)

def rank(rows):
    """Exact rank over Q by fraction-based elimination."""
    piv = {}
    for r in rows:
        r = [F(x) for x in r]
        for j in range(len(r)):
            if r[j] == 0: continue
            if j in piv:
                f = r[j]; p = piv[j]; r = [a - f * b for a, b in zip(r, p)]
            else:
                f = r[j]; piv[j] = [a / f for a in r]; break
    return len(piv)
cols = lambda V, I: [[v[i] for i in I] for v in V]
unit = lambda i: [int(j == i) for j in range(64)]
Sprime = [unit(i) for i in range(64) if WT[i] < 3]
sufficient = lambda V: rank(V + Sprime) == rank(V)

def product(a, b, c):
    A, B, C = (1, *a), (1, *b), (1, *c); return [A[i] * B[j] * C[k] for i, j, k in STR]
def cut12_3(R, c):       # R: 16 Pauli coefficients of a two-qubit pure state
    C = (1, *c); return [R[4 * i + j] * C[k] for i, j, k in STR]
def state(z, n):
    """Pauli expectations <z|P|z> of an unnormalized n-qubit vector with Gaussian-integer entries (re, im)."""
    out = []
    for s in itertools.product(range(4), repeat=n):
        tot = 0
        for x in range(2 ** n):
            y = 0; pr, pi = 1, 0                      # P|x> = phase |y>
            for q, a in enumerate(s):
                b = x >> (n - 1 - q) & 1; y = 2 * y + (b ^ (a in (1, 2)))
                if a == 3 and b: pr, pi = -pr, -pi
                if a == 2: pr, pi = (-pi, pr) if b == 0 else (pi, -pr)
            (u, v), (g, h) = z[y], z[x]               # conj(z_y) * phase * z_x, real part
            cr, ci = u * g + v * h, u * h - v * g; tot += cr * pr - ci * pi
        out.append(tot)
    return out
gauss = lambda d: [(rng.randint(-4, 4), rng.randint(-4, 4)) for _ in range(d - 1)] + [(1, 2)]
norm = lambda v: [F(x, v[0]) for x in v]
def bloch():                                          # rational point on the unit sphere
    p, q = F(rng.randint(-6, 6), rng.randint(1, 5)), F(rng.randint(-6, 6), rng.randint(1, 5)); d = 1 + p * p + q * q
    return (2 * p / d, 2 * q / d, (1 - p * p - q * q) / d)
def is_basis(B):        # pure states with tr(P_a P_b)=delta; purity-one factors are guaranteed by construction
    return len(B) == 8 and all(sum(x * y for x, y in zip(B[i], B[j])) == (8 if i == j else 0) for i in range(8) for j in range(8))
AX = {'X': (1, 0, 0), 'Y': (0, 1, 0), 'Z': (0, 0, 1)}
neg = lambda a: tuple(-x for x in a); sg = lambda a, s: a if s > 0 else neg(a)
def local(w): return [product(*(sg(AX[w[q]], s[q]) for q in range(3))) for s in itertools.product((1, -1), repeat=3)]
def feed(q, first, plus, minus):
    B = []
    for s in (1, -1):
        ax = plus if s > 0 else minus
        for r1, r2 in itertools.product((1, -1), repeat=2):
            v = [None] * 3; v[q] = sg(AX[first], s); v[(q + 1) % 3] = sg(AX[ax[0]], r1); v[(q + 2) % 3] = sg(AX[ax[1]], r2)
            B.append(product(*v))
    return B

print("== Lemma 1: weights of pure states ==")
rnd = [state(gauss(8), 3) for _ in range(60)]
A = lambda v, k: sum(v[i] ** 2 for i in W[k])
check("A2 = 3 and A1 + A3 = 4 on 60 exact random pure states", all(A(v, 2) == 3 * v[0] ** 2 and A(v, 1) + A(v, 3) == 4 * v[0] ** 2 for v in rnd))
check("A3 > 1 on the same entangled states, A3 = 1 on product states", all(A(v, 3) > v[0] ** 2 for v in rnd) and all(A(product(bloch(), bloch(), bloch()), 3) == 1 for _ in range(20)))
mix = [(a + b) for a, b in zip(norm(rnd[0]), norm(rnd[1]))]
check("CONTROL: A2 = 3 fails for a mixed state", A(mix, 2) != 3 * mix[0] ** 2)

print("== Theorem 1: upper bound, seven product settings ==")
seven = [feed(q, 'Z', 'XZ', 'YY') for q in range(3)] + [feed(q, 'X', 'ZX', 'YY') for q in range(3)] + [local('YYY')]
V7 = sum(seven, [])
check("seven orthonormal bases", all(map(is_basis, seven)))
check("seven settings: dim V = 50, u = 13, sufficient", rank(V7) == 50 and rank(cols(V7, W[3])) == 13 and sufficient(V7))
check("CONTROL: every six of the seven settings are insufficient", not any(sufficient(sum(seven[:i] + seven[i + 1:], [])) for i in range(7)))
check("CONTROL: a basis with one repeated vector is rejected", not is_basis(seven[0][:7] + seven[0][:1]))
check("arithmetic: 7M+1 >= 37+9 fails for M=6 and holds for M=7", 7 * 6 + 1 < 46 <= 7 * 7 + 1)
check("CONTROL: the plain count 7M+1 >= 37 does not exclude M=6", 7 * 6 + 1 >= 37)

print("== Lemma 2: contraction ==")
ok = True; full = 0
for trial in range(24):
    cs = [bloch() for _ in range(rng.randint(1, 4))]; Rs = [norm(state(gauss(4), 2)) for _ in range(rng.randint(1, 10))]
    D = [(R, rng.choice(cs)) for R in Rs for _ in range(2)]; V = [cut12_3(*d) for d in D]
    r12, r3 = rank(cols(V, PAIR[2])), rank(cols(V, W[3])); full += r12 == 9
    while True:
        n = [rng.randint(-9, 9) for _ in range(3)]
        if all(sum(a * b for a, b in zip(n, c)) for _, c in D): break
    con = [[sum(n[k] * v[IDX[(i, j, k + 1)]] for k in range(3)) for i in (1, 2, 3) for j in (1, 2, 3)] for v in V]
    ok &= r12 <= r3 and rank(con) == r12
check("24 exact random sets psi_12 x c: contraction has rank P_12 <= rank P_3", ok and full > 0)
V = local('XYZ') + local('YXX'); bad = [[v[IDX[(i, j, 1)]] for i in (1, 2, 3) for j in (1, 2, 3)] for v in V]
check("CONTROL: a contraction vector with n.c = 0 loses rank", rank(bad) < rank(cols(V, PAIR[2])))

print("== Lemma 3 and Theorem 2: stabilizer bases ==")
com = lambda a, b: sum(x > 0 and y > 0 and x != y for x, y in zip(a, b)) % 2 == 0
groups = set(); NI = STR[1:]
mul = lambda a, b: tuple(x ^ y if 0 in (x, y) or x == y else 6 - x - y for x, y in zip(a, b))
for a, b in itertools.combinations(NI, 2):
    if not com(a, b): continue
    ab = mul(a, b)
    for c in NI:
        if c not in (a, b, ab) and com(a, c) and com(b, c): groups.add(frozenset([a, b, ab, c, mul(a, c), mul(b, c), mul(ab, c)]))
types = {}
for g in groups:
    t = tuple(sum(WT[IDX[s]] == k for s in g) for k in (1, 2, 3)); types[t] = types.get(t, 0) + 1
check("135 maximal commuting groups, all closed and commuting", len(groups) == 135 and all(len(g) == 7 and all(com(a, b) for a in g for b in g) for g in groups))
check("types (d1,d2,d3) = (3,3,1):27, (1,3,3):54, (0,3,4):54", types == {(3, 3, 1): 27, (1, 3, 3): 54, (0, 3, 4): 54})
nine = [local(a + b + 'XYZ'[('XYZ'.index(a) + 'XYZ'.index(b)) % 3]) for a in 'XYZ' for b in 'XYZ']; V9 = sum(nine, [])
check("nine Latin-square Pauli settings: u = 9, dim V = 46, sufficient", rank(V9) == 46 and rank(cols(V9, W[3])) == 9 and sufficient(V9))
check("CONTROL: any eight of these nine are insufficient", not any(sufficient(sum(nine[:i] + nine[i + 1:], [])) for i in range(9)))

def ghz_basis():
    B = []
    for x in range(4):
        for s in (1, -1):
            z = [(0, 0)] * 8; z[x] = (1, 0); z[7 - x] = (s, 0); B.append(norm(state(z, 3)))
    return B
def bell_basis():
    B = []
    for x in range(2):
        for s in (1, -1):
            z = [(0, 0)] * 4; z[x] = (1, 0); z[3 - x] = (s, 0); R = norm(state(z, 2)); B += [cut12_3(R, AX['Z']), cut12_3(R, neg(AX['Z']))]
    return B
def rot():                                           # rational rotation from an integer quaternion
    a, b, c, d = [rng.randint(-3, 3) for _ in range(3)] + [1]; n = a * a + b * b + c * c + d * d
    return [[F(x, n) for x in r] for r in ((a*a+b*b-c*c-d*d, 2*(b*c-a*d), 2*(b*d+a*c)), (2*(b*c+a*d), a*a-b*b+c*c-d*d, 2*(c*d-a*b)), (2*(b*d-a*c), 2*(c*d+a*b), a*a-b*b-c*c+d*d))]
def rotate(v, Rs):
    for q in range(3):
        w = [0] * 64
        for i, s in enumerate(STR):
            if s[q] == 0: w[i] = v[i]
            else: w[i] = sum(Rs[q][s[q] - 1][k] * v[IDX[s[:q] + (k + 1,) + s[q + 1:]]] for k in range(3))
        v = w
    return v
prof = lambda B: tuple(rank(cols(B, W[k])) for k in (1, 2, 3))
G, E, L = ghz_basis(), bell_basis(), local('ZZZ')
check("explicit product, Bell x single, GHZ bases have these profiles", all(map(is_basis, (G, E, L))) and [prof(b) for b in (L, E, G)] == [(3, 3, 1), (1, 3, 3), (0, 3, 4)])
okr = True
for B in (L, E, G):
    Rs = [rot() for _ in range(3)]; C = [rotate(v, Rs) for v in B]; okr &= is_basis(C) and prof(C) == prof(B) and rank(C + [v for r in cols(C, range(64)) for v in ([x if WT[i] == k else 0 for i, x in enumerate(r)] for k in range(4))]) == 8
check("profiles and weight grading survive exact local rotations", okr)
check("CONTROL: a feed-forward basis is not of stabilizer type (rank P_2 = 6)", prof(seven[0])[1] == 6)

print("== Theorems 3 and 4: counts ==")
sol = [s for s in range(7) if min(18, 7 * (6 - s)) + 3 * s >= 27]
check("only s = 3 non-product stabilizer bases passes the pair count", sol == [3])
check("the pair count is then tight, and weight 1 gets at most 3 + 3 < 9", min(18, 21) + 9 == 27 and 21 - 18 == 3 and 3 + 3 * max(t[0] for t in types if t[0] < 3) < 9)
check("CONTROL: with u = 9 allowed the same pair count permits s = 0", min(27, 42) >= 27)
check("Theorem 4: entangled vectors >= 3 per cut, >= 9 in total, k <= 3", 9 - 6 == 3 and 27 - 18 == 9 > 8 and max(k for k in range(7) if 3 * k + 7 * (6 - k) >= 27) == 3)

print("== Section 5: Lemma 2 needs the factorization hypothesis ==")
X = G + sum(map(local, ('XXX', 'XYY', 'YXY', 'YYX')), [])
check("GHZ example: rank P_3 = 4 but rank P_12 = 5", rank(cols(X, W[3])) == 4 and rank(cols(X, PAIR[2])) == 5)
check("CONTROL: without the GHZ vectors the lemma holds again (4 <= 4)", rank(cols(X[8:], W[3])) == 4 == rank(cols(X[8:], PAIR[2])))

print(f"\n{count - len(fails)}/{count} checks passed")
print("Certified scope: PARTIAL. Six arbitrary bases are not decided; 6 <= M_min <= 7 is unchanged.")
sys.exit(1 if fails else 0)
