#!/usr/bin/env python3
"""Exact checks for proof.md (PC-91214).  Standard library, one thread, integers only.
Finite checks support the written proofs. They do not replace them."""
import itertools, random
from fractions import Fraction as F
from math import factorial

CHECKS = 0
def ok(cond, msg):
    global CHECKS
    CHECKS += 1
    if not cond:
        raise SystemExit("FAIL: " + msg)

# ---------------------------------------------------------------- Clifford tableau
class Tab:
    """Conjugation action modulo signs.  X[q] is the bitmask of input generators whose
    image has an X part on q; Z[q] likewise.  Generators: X_v = bit v, Z_v = bit n+v."""
    def __init__(s, n, edges=None):
        s.n, s.edges, s.rounds = n, edges, 0
        s.X = [1 << q for q in range(n)]
        s.Z = [1 << (n+q) for q in range(n)]
    def cz(s, pairs):                      # one simultaneous CZ round = time 1/3
        pairs = {frozenset(e) for e in pairs}
        X = s.X
        for e in pairs:
            ok(len(e) == 2, "loop used as an edge")
            if s.edges is not None: ok(e in s.edges, "non-edge used")
            i, j = e
            s.Z[i] ^= X[j]; s.Z[j] ^= X[i]
        s.rounds += 1
    def h(s, qs):
        for q in qs: s.X[q], s.Z[q] = s.Z[q], s.X[q]
    def s_gate(s, qs):
        for q in qs: s.Z[q] ^= s.X[q]
    def is_perm(s, p):
        return all(s.X[p[v]] == 1 << v and s.Z[p[v]] == 1 << (s.n+v) for v in range(s.n))

def cycles(p):
    seen, out = set(), []
    for i in range(len(p)):
        if i not in seen:
            c = []
            while i not in seen: seen.add(i); c.append(i); i = p[i]
            out.append(c)
    return out

def four_round_matrices(p):
    """Supports of the symmetric matrices D, C=R, B, A of Theorem 2(a)."""
    n = len(p); R = [0]*n
    for c in cycles(p):
        for i, v in enumerate(c): R[v] = c[-i % len(c)]
    pinv = [0]*n
    for i, v in enumerate(p): pinv[v] = i
    mat = lambda f: {(f[j], j) for j in range(n)}
    comp = lambda f, g: [f[g[j]] for j in range(n)]
    PR, PiR, Rm = mat(comp(p, R)), mat(comp(pinv, R)), mat(R)
    ms = [PiR ^ Rm, Rm, Rm ^ PR, PR]
    for M in ms: ok(all((j, i) in M for i, j in M), "matrix not symmetric")
    return ms

def clique_rounds(t, groups):
    """groups: list of (sites, local permutation).  Four simultaneous rounds."""
    mats = [four_round_matrices(p) for _, p in groups]
    allq = [v for sites, _ in groups for v in sites]
    for r in range(4):
        if r % 2: t.h(allq)
        t.cz({(g[0][i], g[0][j]) for g, M in zip(groups, mats) for i, j in M[r] if i != j})
        t.s_gate([g[0][i] for g, M in zip(groups, mats) for i, j in M[r] if i == j])
        if r % 2: t.h(allq)

def reversals(t, paths, rounds=None):
    """Reverse disjoint paths in parallel; a k-site path uses k+1 rounds."""
    R = max(len(P) for P in paths) + 1 if rounds is None else rounds
    for r in range(R):
        act = [P for P in paths if rounds is not None or r < len(P)+1]
        t.cz({(a, b) for P in act for a, b in zip(P, P[1:])})
        t.h([v for P in act for v in P])

print("PC-91214 exact verifier (time unit: one isolated SWAP; one CZ round = 1/3)")

# ---------------------------------------------------------------- Theorem 2(a)
cnt = 0
for n in range(1, 7):
    for p in itertools.permutations(range(n)):
        t = Tab(n); clique_rounds(t, [(list(range(n)), list(p))])
        ok(t.is_perm(p) and t.rounds == 4, "clique routing"); cnt += 1
rng = random.Random(91214)
for n in (17, 40):
    p = list(range(n)); rng.shuffle(p)
    t = Tab(n); clique_rounds(t, [(list(range(n)), p)]); ok(t.is_perm(p), "clique large"); cnt += 1
# negative control: one extra CZ
p = [1, 2, 3, 0]; t = Tab(4); clique_rounds(t, [(list(range(4)), p)]); t.cz([(0, 1)])
ok(not t.is_perm(p), "extra CZ must be detected")
print(f"T2a  K_n: 4 rounds (time 4/3) realise all permutations, n<=6, plus n=17,40: {cnt} cases")

# dense amplitude check, Gaussian integers, Hadamards unnormalised
def dense(n, ops):
    cols = []
    for x in range(1 << n):
        v = [(0, 0)]*(1 << n); v[x] = (1, 0)
        for name, arg in ops:
            if name == "cz":
                v = [(-a, -b) if sum((y >> i) & (y >> j) & 1 for i, j in arg) % 2 else (a, b)
                     for y, (a, b) in enumerate(v)]
            elif name == "s":
                for q in arg: v = [(-b, a) if y >> q & 1 else (a, b) for y, (a, b) in enumerate(v)]
            else:
                for q in arg:
                    w = list(v)
                    for y in range(1 << n):
                        if not y >> q & 1:
                            (a, b), (c, d) = v[y], v[y | 1 << q]
                            w[y], w[y | 1 << q] = (a+c, b+d), (a-c, b-d)
                    v = w
        cols.append(v)
    return cols
def perm_times_pauli(cols, n, p):
    """Is the matrix  scalar * Pauli * P_p ?"""
    vals = {}
    for x, v in enumerate(cols):
        nz = [y for y, a in enumerate(v) if a != (0, 0)]
        if len(nz) != 1: return False
        y = sum(1 << p[i] for i in range(n) if x >> i & 1)
        vals[y] = (nz[0] ^ y, v[nz[0]])
    a0, c0 = vals[0]
    neg = lambda c: (-c[0], -c[1])
    if any(a != a0 or c not in (c0, neg(c0)) for a, c in vals.values()): return False
    s = lambda y: int(vals[y][1] != c0)
    return all(s(y) == sum(s(1 << i) for i in range(n) if y >> i & 1) % 2 for y in vals)
cnt = 0
for n in (2, 3):
    for p in itertools.permutations(range(n)):
        ops = []
        for r, M in enumerate(four_round_matrices(list(p))):
            if r % 2: ops.append(("h", range(n)))
            ops += [("cz", [(i, j) for i, j in M if i < j]), ("s", [i for i, j in M if i == j])]
            if r % 2: ops.append(("h", range(n)))
        ok(perm_times_pauli(dense(n, ops), n, p), "dense clique"); cnt += 1
        ok(not perm_times_pauli(dense(n, ops+[("cz", [(0, 1)])]), n, p), "dense negative control")
for k in range(1, 6):
    ops = [("cz", [(i, i+1) for i in range(k-1)]), ("h", range(k))]*(k+1)
    ok(perm_times_pauli(dense(k, ops), k, [k-1-i for i in range(k)]), "dense reversal"); cnt += 1
print(f"T2   full-amplitude checks (all columns, relative phases, up to a one-site Pauli): {cnt} cases")

# ---------------------------------------------------------------- Theorem 2(b),(c)
for k in range(1, 41):
    t = Tab(k); reversals(t, [list(range(k))])
    ok(t.is_perm([k-1-i for i in range(k)]) and t.rounds == k+1, "reversal")
    if k > 1:
        t = Tab(k); reversals(t, [list(range(k))], rounds=k)
        ok(not t.is_perm([k-1-i for i in range(k)]), "k rounds must fail")
print("T2b  path reversal: k+1 rounds succeed and k rounds fail (k=2..40)")
for d in range(1, 41):
    a = (d+2)//2; L, R = list(range(a)), list(range(a, d+1))
    t = Tab(d+1, {frozenset((i, i+1)) for i in range(d)})
    reversals(t, [L, R])
    for r in range(3):
        q = [a-1] if r == 1 else [a]
        t.h(q); t.cz([(a-1, a)]); t.h(q)
    reversals(t, [L, R])
    p = list(range(d+1)); p[0], p[d] = d, 0
    ok(t.is_perm(p) and d <= t.rounds <= d+7, "far swap")
print("T2c  end-to-end SWAP with every interior qubit restored: at most d+7 rounds (d=1..40)")

# ---------------------------------------------------------------- Theorem 2(d)
def matchings(tokens, L):
    """Split tokens (x,y,id), a regular bipartite multigraph, into perfect matchings."""
    pool = [[] for _ in range(L)]
    for x, y, i in tokens: pool[x].append((y, i))
    out = []
    while pool[0]:
        match = {}
        def aug(x, seen):
            for y, i in pool[x]:
                if y not in seen:
                    seen.add(y)
                    if y not in match or aug(match[y][0], seen):
                        match[y] = (x, i); return True
            return False
        for x in range(L): ok(aug(x, set()), "Hall matching")
        for y, (x, i) in match.items(): pool[x].remove((y, i))
        out.append([i for _, i in match.values()])
    return out
def route_thick(L, m, p):
    n = L*m; vid = lambda x, r: x*m+r
    E = {frozenset((vid(x, r), vid(x+1, r))) for x in range(L-1) for r in range(m)}
    E |= {frozenset((vid(x, r), vid(x, s))) for x in range(L) for r in range(m) for s in range(r)}
    t = Tab(n, E); pos = list(range(n))
    mid = {}
    for i, M in enumerate(matchings([(v//m, p[v]//m, v) for v in range(n)], L)):
        for v in M: mid[v] = i//(m//L)
    def column(cls):                      # send each token to a free row of the wanted class
        nonlocal pos
        free = [[[r for r in range(m) if r % L == c] for c in range(L)] for _ in range(L)]
        loc = [[0]*m for _ in range(L)]
        for v in range(n):
            x, r = divmod(pos[v], m); s = free[x][cls(v, x) % L].pop()
            loc[x][r] = s; pos[v] = vid(x, s)
        clique_rounds(t, [([vid(x, r) for r in range(m)], loc[x]) for x in range(L)])
    def rows():
        nonlocal pos
        segs = []
        for r in range(m):
            c = r % L
            segs.append([vid(x, r) for x in range(c+1)])
            if c < L-1: segs.append([vid(x, r) for x in range(c+1, L)])
        reversals(t, segs)
        pos = [vid((q % m % L - q//m) % L, q % m) for q in pos]
    column(lambda v, x: x+mid[v]); rows()
    column(lambda v, x: x+p[v]//m); rows()
    loc = [[0]*m for _ in range(L)]
    for v in range(n):
        x, r = divmod(pos[v], m); ok(x == p[v]//m, "token in wrong clique"); loc[x][r] = p[v] % m
    clique_rounds(t, [([vid(x, r) for r in range(m)], loc[x]) for x in range(L)])
    ok(t.is_perm(p), "thick path unitary"); ok(t.rounds == 2*(L+1)+12, "round count")
cnt = 0
for L, m in [(2, 2), (2, 4), (3, 3), (3, 6), (4, 4), (5, 5), (6, 6), (8, 8)]:
    n = L*m
    perms = [list(range(n))[::-1], list(range(1, n))+[0]]
    if n == 4: perms = [list(q) for q in itertools.permutations(range(4))]
    for _ in range(4):
        q = list(range(n)); rng.shuffle(q); perms.append(q)
    for q in perms: route_thick(L, m, q); cnt += 1
print(f"T2d  P_L x K_m, L|m: all sampled permutations in 2L+14 rounds, D=L ({cnt} cases; ratio -> 2/3)")

# ---------------------------------------------------------------- Theorem 1
for tg in (F(1, 7), F(4, 3), F(5)):
    for dg in (1, 2, 5):
        T, D = tg, dg
        for k in range(2, 40):
            T, D = 2*tg+T, D+dg
            ok(T == (2*k-1)*tg and T/D < 2*tg/dg, "power recursion")
print("T1   recursion T(G^k)<=(2k-1)T(G), D(G^k)=kD(G) gives ratio below 2T(G)/D(G)")

# ---------------------------------------------------------------- Pauli algebra
MUL = {}                                   # (a,b)->(power of i, c), 0=I 1=X 2=Y 3=Z
for a in range(4):
    for b in range(4):
        if a == 0 or b == 0: MUL[a, b] = (0, a or b)
        elif a == b: MUL[a, b] = (0, 0)
        else: MUL[a, b] = (1 if (b-a) % 3 == 1 else 3, 6-a-b)
def pmul(P, Q):
    ph, out = 0, []
    for a, b in zip(P, Q): k, c = MUL[a, b]; ph += k; out.append(c)
    return ph % 4, tuple(out)
def anti(P, Q): return sum(1 for a, b in zip(P, Q) if a and b and a != b) % 2 == 1

# ---------------------------------------------------------------- Theorem 3
for _ in range(200):
    d = rng.randint(1, 5); b = [rng.randint(-5, 5) for _ in range(3)]
    outs, tot, bound = {}, F(0), F(0)
    for u in range(d):
        k = [rng.randint(-5, 5) for _ in range(3)]       # K_e = sum k_a s_a s_a, norm = sum |k_a|
        nrm = max(abs(k[0]*x+k[1]*y-k[2]*x*y) for x in (1, -1) for y in (1, -1))  # exact eigenvalues
        ok(nrm == sum(map(abs, k)), "edge norm"); bound += 4*nrm**2*sum(x*x for x in b)
        for a in range(1, 4):
            for c in range(1, 4):
                if a != c:
                    ph, r = MUL[a, c]; P = (r, u, a)      # output sigma_r on v, sigma_a on u
                    outs[P] = outs.get(P, 0) + 2*(1 if ph == 1 else -1)*k[a-1]*b[c-1]
    tot = sum(x*x for x in outs.values())
    ok(all(P[2] != 0 for P in outs), "output must be traceless on the neighbour")
    ok(tot <= bound, "Frobenius speed bound")
ok(F(1, 2)/(2*F(3, 4)) == F(1, 3), "constant 1/3")     # (pi/2)/(2*3pi/4)
print("T3   orthogonality and speed inequality on 200 exact stars; constant (pi/2)/(3pi/2)=1/3")

# ---------------------------------------------------------------- Theorem 4 (LR constants)
e_lo = sum(F(1, factorial(k)) for k in range(12)); e_hi = e_lo + F(2, factorial(12))
ok(1/(e_lo-1) < F(3, 5), "geometric tail"); ok((1-F(3, 5))/2 == F(1, 5), "robust constant")
for d in range(1, 30):
    x = F(d)/e_lo**2                       # rational upper bound for d/e^2
    s = sum(x**k/factorial(k) for k in range(d, d+60))
    rest = x**(d+60)/factorial(d+60)*2
    ok(s+rest < F(3, 5), "Lieb-Robinson tail")
print("T4   tail sum_{k>=d} (d/e^2)^k/k! < 3/5 for d=1..29 (all d by the written estimate)")

# ---------------------------------------------------------------- Theorem 5
W2 = [(a, b) for a in (1, 2, 3) for b in (1, 2, 3)]
sets = 0
for r in (1, 2, 3, 4):
    for S in itertools.combinations(W2, r):
        if any(anti(P, Q) for P, Q in itertools.combinations(S, 2)): continue
        ok(r <= 3, "commuting set size"); sets += 1
        for q in (1, 2, 3):
            SQ = [P for P in S if anti(P, (q, 0))]
            ok(len(SQ) <= 2, "at most two")
            prods = set()
            for bits in itertools.product((0, 1), repeat=len(SQ)):
                A = (0, 0)
                for t_, P in zip(bits, SQ):
                    if t_: A = pmul(A, P)[1]
                prods.add(A[1])
            ok(len(prods) == 2**len(SQ), "leaf labels must be independent")
for P in W2: ok(any(anti(P, (q, 0)) for q in (1, 2, 3)), "each term is seen by a site operator")
# negative control: a dependent triple shows why the anticommuting restriction matters
ok(pmul(pmul((1, 1), (2, 2))[1], (3, 3))[1] == (0, 0), "XX*YY*ZZ is scalar")
# angle control: conjugating a site operator by exp(-i j pi/8 P) gives Pauli weights
# cos^2(j pi/4), sin^2(j pi/4).  It stays a Pauli exactly when one weight is 1.
c2 = [F(1), F(1, 2), F(0), F(1, 2)]
for j in range(8):
    ok((1 in (c2[j % 4], 1-c2[j % 4])) == (j % 2 == 0), "Clifford angles")
print(f"T5   leaf independence on all {sets} commuting sets; a pi/8 pulse splits a Pauli with weights 1/2,1/2 (rejected)")

# ---------------------------------------------------------------- Theorem 6
def apply_pauli(v, n, terms):
    """terms: list of (coef, {site: pauli}); v: dict basis->Gaussian integer (re,im)."""
    out = {}
    for c, P in terms:
        for y, (a, b) in v.items():
            z, ph = y, 0
            for s, q in P.items():
                bit = y >> s & 1
                if q == 1: z ^= 1 << s
                elif q == 2: z ^= 1 << s; ph += 3 if bit else 1
                elif bit: ph += 2
            for _ in range(ph % 4): a, b = -b, a
            r = out.get(z, (0, 0)); out[z] = (r[0]+c*a, r[1]+c*b)
    return {k: x for k, x in out.items() if x != (0, 0)}
def add(u, v, c=1):
    w = dict(u)
    for k, (a, b) in v.items():
        r = w.get(k, (0, 0)); w[k] = (r[0]+c*a, r[1]+c*b)
    return {k: x for k, x in w.items() if x != (0, 0)}
def quotient_case(sizes, qedges, spoil=None):
    """Random class-uniform H.  Returns True iff H*iota = iota*(Hbar+c) on every basis state."""
    cls, s = [], 0
    for z in sizes: cls.append(list(range(s, s+z))); s += z
    n = s; odd = [c for c in range(len(sizes)) if sizes[c] % 2]
    H, Hb, const2 = [], [], 0
    for A, B in qedges:
        for a in (1, 2, 3):
            for b in (1, 2, 3):
                k = rng.choice([-3, -2, -1, 1, 2, 3])
                for i in cls[A]:
                    for j in cls[B]: H.append((k, {i: a, j: b}))
                if A in odd and B in odd: Hb.append((k, {odd.index(A): a, odd.index(B): b}))
    if spoil == "nonuniform":
        A, B = qedges[0]; H.append((1, {cls[A][-1]: 3, cls[B][-1]: 3}))
    for C in cls:
        if len(C) == 1: continue
        kap = [[0]*3 for _ in range(3)]
        for a in range(3):
            for b in range(a, 3): kap[a][b] = kap[b][a] = rng.randint(1, 3)
        if spoil == "antisymmetric": kap[0][1] += 1; kap[1][0] -= 1
        for x, i in enumerate(C):
            for j in C[x+1:]:
                for a in range(3):
                    for b in range(3): H.append((kap[a][b], {i: a+1, j: b+1}))
        tr = sum(kap[a][a] for a in range(3)); const2 += tr*((len(C) % 2)-len(C))
    def iota(phi):
        out = {}
        for y, amp in phi.items():
            st = [(0, 1)]
            for c, C in enumerate(cls):
                C = list(C)
                if len(C) % 2:
                    q = C.pop(0)
                    if y >> odd.index(c) & 1: st = [(z | 1 << q, g) for z, g in st]
                for i, j in zip(C[::2], C[1::2]):      # unnormalised singlet |01>-|10>
                    st = [w for z, g in st for w in ((z | 1 << i, g), (z | 1 << j, -g))]
            for z, g in st: out[z] = (amp[0]*g, amp[1]*g)
        return out
    two = lambda v: {k: (2*a, 2*b) for k, (a, b) in v.items()}
    for y in range(1 << len(odd)):
        phi = {y: (1, 0)}
        lhs = two(apply_pauli(iota(phi), n, H))
        rhs = add(two(iota(apply_pauli(phi, len(odd), Hb))), iota(phi), const2)
        if add(lhs, rhs, -1): return False
    return True
good = [([1, 3, 1], [(0, 1), (1, 2)]), ([1, 5, 1], [(0, 1), (1, 2)]),
        ([1, 3, 3, 1], [(0, 1), (1, 2), (2, 3)]), ([1, 3, 1, 3, 1], [(0, 1), (0, 2), (1, 3), (2, 3), (3, 4)]),
        ([1, 2, 1], [(0, 1), (1, 2)]), ([1, 4, 1], [(0, 1), (1, 2)]), ([1, 2, 3, 1], [(0, 1), (1, 2), (2, 3), (0, 2)])]
for sizes, qe in good:
    for _ in range(3): ok(quotient_case(sizes, qe), f"quotient identity {sizes}")
ok(not quotient_case([1, 3, 1], [(0, 1), (1, 2)], "nonuniform"), "nonuniform control must leak")
ok(not quotient_case([1, 3, 1], [(0, 1), (1, 2)], "antisymmetric"), "asymmetric control must leak")
print(f"T6   H*iota = iota*(Hbar+c) for {len(good)} class patterns (3 random H each); both spoiled H rejected")

# ---------------------------------------------------------------- Proposition 7
for M in range(1, 13):
    n = M+2
    A = [[int((i < 2) != (j < 2)) for j in range(n)] for i in range(n)]
    mm = lambda X, Y: [[sum(X[i][k]*Y[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    A2 = mm(A, A); A3 = mm(A2, A)
    ok(A3 == [[2*M*x for x in r] for r in A], "A^3=2MA")
    V = [[F(int(i == j))-F(A2[i][j], M) for j in range(n)] for i in range(n)]
    ok(V[1][0] == -1 and all(V[i][0] == 0 for i in range(n) if i != 1), "excitation a -> -b")
for M in (2, 4):                           # XX+YY on K_{2,M} with the middle in singlets
    n = M+2; H = [(1, {a: s, j: s}) for a in (0, 1) for j in range(2, n) for s in (1, 2)]
    st = [(1, 1)]
    for i in range(2, n, 2): st = [w for z, g in st for w in ((z | 1 << i, g), (z | 1 << i+1, -g))]
    ok(apply_pauli({z: (g, 0) for z, g in st}, n, H) == {}, "singlet middle must freeze")
    vac = apply_pauli({1: (1, 0)}, n, H)
    ok(vac == {1 << j: (2, 0) for j in range(2, n)}, "vacuum middle must hop")
print("P7   K_{2,M}: vacuum middle transfers a -> -b exactly; singlet middle is frozen by the same H")

print(f"PASS  {CHECKS} exact checks. The asymptotic question itself is NOT decided.")
