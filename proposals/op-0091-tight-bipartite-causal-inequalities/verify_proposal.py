#!/usr/bin/env python3
"""Exact checks for: is every nontrivial facet of every bipartite causal polytope violated by
some process matrix?  Python 3 standard library only; integers and fractions throughout.

  python3 verify_proposal.py             run all checks (exit code 0 if all pass)
  python3 verify_proposal.py FILE.json   test tightness of a proposed counterexample
     {"A":[2,2], "B":[2,2], "coeff":[[x,y,a,b,"num"],...], "bound":"num"}
     A[x] = number of outcomes of Alice's setting x.  Inequality: sum coeff*p(a,b|x,y) <= bound.
     This tests causal validity, facet and nontriviality only.  A counterexample must ALSO come
     with a proof that no process matrix violates it.
"""
import itertools, json, random, sys, time
from fractions import Fraction as Q
from math import gcd
fails = 0
def check(name, ok, info=""):
    global fails
    fails += not ok
    print(("PASS  " if ok else "FAIL  ") + name + (("   " + info) if info else ""), flush=True)

# ---------------- causal polytopes ----------------
def cells(A, B):
    return [(x, y, a, b) for x in range(len(A)) for y in range(len(B)) for a in range(A[x]) for b in range(B[y])]
def vertices(A, B):
    """Deterministic one-way strategies, as dicts (x,y) -> (a,b), no duplicates."""
    X, Y = range(len(A)), range(len(B)); out = set()
    for f in itertools.product(*[range(k) for k in A]):                       # A before B
        for g in itertools.product(*[range(B[y]) for x in X for y in Y]):
            out.add(tuple((f[x], g[x * len(B) + y]) for x in X for y in Y))
    for g in itertools.product(*[range(k) for k in B]):                       # B before A
        for f in itertools.product(*[range(A[x]) for x in X for y in Y]):
            out.add(tuple((f[x * len(B) + y], g[y]) for x in X for y in Y))
    return sorted(out)
def rank(M):
    M = [list(map(Q, r)) for r in M]; r = 0
    for c in range(len(M[0]) if M else 0):
        k = next((i for i in range(r, len(M)) if M[i][c]), None)
        if k is None: continue
        M[r], M[k] = M[k], M[r]
        for i in range(r + 1, len(M)):
            if M[i][c]:
                z = M[i][c] / M[r][c]; M[i] = [a - z * b for a, b in zip(M[i], M[r])]
        r += 1
    return r
def coords(A, B, V):
    """Independent homogeneous coordinates (1, p(..)) on the affine hull of all behaviours."""
    free = [(x, y, a, b) for (x, y, a, b) in cells(A, B) if (a, b) != (A[x] - 1, B[y] - 1)]
    return free, [[1] + [int(v[x * len(B) + y] == (a, b)) for (x, y, a, b) in free] for v in V]
def prim(v):
    g = 0
    for c in v: g = gcd(g, c)
    return tuple(c // g for c in v) if g else tuple(v)
def double_description(P):
    """All extreme rays y of {y : y.p >= 0 for p in P}; for homogenised points = all facets."""
    n = len(P[0]); base = []
    for i, p in enumerate(P):
        if rank([P[j] for j in base] + [p]) > len(base): base.append(i)
        if len(base) == n: break
    assert len(base) == n, "points do not span"
    M = [[Q(c) for c in P[i]] + [Q(int(j == k)) for k in range(n)] for j, i in enumerate(base)]
    for c in range(n):                                                        # invert
        k = next(i for i in range(c, n) if M[i][c]); M[c], M[k] = M[k], M[c]
        z = M[c][c]; M[c] = [a / z for a in M[c]]
        for i in range(n):
            if i != c and M[i][c]:
                z = M[i][c]; M[i] = [a - z * b for a, b in zip(M[i], M[c])]
    rays = []
    for j in range(n):
        col = [M[i][n + j] for i in range(n)]; d = 1
        for q in col: d = d * q.denominator // gcd(d, q.denominator)
        rays.append((prim([int(q * d) for q in col]), sum(1 << base[k] for k in range(n) if k != j)))
    for i, p in enumerate(P):
        if i in base: continue
        pos, zero, neg = [], [], []
        for y, S in rays:
            s = sum(a * b for a, b in zip(y, p))
            (pos if s > 0 else neg if s < 0 else zero).append((y, S, s))
        if not neg:
            rays = [(y, S | (1 << i if s == 0 else 0)) for y, S, s in pos + zero]; continue
        allS = [S for _, S in rays]; new = []
        for y, S, s in pos:
            for y2, S2, s2 in neg:
                I = S & S2
                if bin(I).count("1") >= n - 2 and sum(1 for T in allS if T & I == I) == 2:
                    new.append((prim([s * b - s2 * a for a, b in zip(y, y2)]), I | 1 << i))
        rays = [(y, S) for y, S, s in pos] + [(y, S | 1 << i) for y, S, s in zero] + new
    return [y for y, _ in rays]
def nontrivial(A, B, free, y):
    """Is y.(1,p) >= 0 violated by some behaviour (two-way signalling allowed)?"""
    t = y[0]
    for x in range(len(A)):
        for z in range(len(B)):
            t += min([0] + [c for c, f in zip(y[1:], free) if f[:2] == (x, z)])
    return t < 0

# ---------------- process matrices, real 16x16, systems (AI,AO,BI,BO), qubits ----------------
I2, Z, X_ = [[1, 0], [0, 1]], [[1, 0], [0, -1]], [[0, 1], [1, 0]]
def kron(*Ms):
    R = [[Q(1)]]
    for M in Ms: R = [[a * b for a in r for b in s] for r in R for s in M]
    return R
def comb(*t):
    n = len(t[0][1]); return [[sum(c * M[i][j] for c, M in t) for j in range(n)] for i in range(n)]
def psd(M):
    M = [list(map(Q, r)) for r in M]; n = len(M)
    for k in range(n):
        if M[k][k] < 0: return False
        if M[k][k] == 0:
            if any(M[k][j] for j in range(k, n)): return False
            continue
        for i in range(k + 1, n):
            if M[i][k]:
                z = M[i][k] / M[k][k]
                for j in range(k, n): M[i][j] -= z * M[k][j]
    return True
def tr_rep(M, s):
    b = 1 << (3 - s)
    return [[Q(0) if (i ^ j) & b else (M[i & ~b][j & ~b] + M[i | b][j | b]) / 2 for j in range(16)] for i in range(16)]
def valid_process(W):
    AO = tr_rep(W, 1); BO = tr_rep(W, 3); AB = tr_rep(AO, 3)
    L = comb((1, AO), (1, BO), (-1, AB), (-1, tr_rep(BO, 2)), (1, tr_rep(AB, 2)), (-1, tr_rep(AO, 0)), (1, tr_rep(AB, 0)))
    return L == [list(r) for r in W] and sum(W[i][i] for i in range(16)) == 4 and psd(W)
r = Q(7, 10)                                   # rational replacement for 1/sqrt(2)
def W_lazy(r): return comb((Q(1, 4), kron(I2, I2, I2, I2)), (r / 4, kron(Z, Z, Z, I2)), (r / 4, kron(Z, I2, X_, X_)))
def W_ocb(r):  return comb((Q(1, 4), kron(I2, I2, I2, I2)), (r / 4, kron(I2, Z, Z, I2)), (r / 4, kron(Z, I2, X_, Z)))
def swap(W):
    p = [((i & 3) << 2) | (i >> 2) for i in range(16)]; return [[W[p[i]][p[j]] for j in range(16)] for i in range(16)]
def menu(k):
    """Simple qubit instruments with k outcomes: list of k Choi matrices (4x4) each."""
    pz = [[[1, 0], [0, 0]], [[0, 0], [0, 1]]]; h = Q(1, 2)
    px = [[[h, h], [h, h]], [[h, -h], [-h, h]]]; zero = [[Q(0)] * 4 for _ in range(4)]
    ident = [[Q(int(i in (0, 3) and j in (0, 3))) for j in range(4)] for i in range(4)]; out = []
    for c in range(k): out.append([ident if a == c else zero for a in range(k)])
    for proj in (pz, px):
        for send in itertools.product((0, 1), repeat=2):
            for lab in itertools.product(range(k), repeat=2):
                E = [zero] * k
                for m in (0, 1): E[lab[m]] = comb((1, E[lab[m]]), (1, kron(proj[m], pz[send[m]])))
                out.append(E)
    return out
def valid_instrument(E):
    S = comb(*[(1, M) for M in E])
    return all(psd(M) for M in E) and [[S[0][0] + S[1][1], S[0][2] + S[1][3]], [S[2][0] + S[3][1], S[2][2] + S[3][3]]] == [[1, 0], [0, 1]]
_menus, _tables = {}, {}
def table(wi, W, ka, kb):
    """T[i][j][a][b] = 400 * p(a,b) for instruments i, j (integers)."""
    if (wi, ka, kb) in _tables: return _tables[wi, ka, kb]
    for k in (ka, kb):
        if k not in _menus: _menus[k] = [[[(p, q, M[p][q]) for p in range(4) for q in range(4) if M[p][q]] for M in E] for E in menu(k)]
    B4 = {}
    for i in range(16):
        for j in range(16):
            if W[i][j]: B4.setdefault((i >> 2, j >> 2), []).append((i & 3, j & 3, W[i][j]))
    T = []
    for E in _menus[ka]:
        red = []                               # Alice's outcome a leaves an operator on Bob's side
        for M in E:
            R = {}
            for p, q, m in M:
                for s, t, w in B4.get((q, p), ()): R[s, t] = R.get((s, t), 0) + m * w
            red.append(R)
        row = []
        for F in _menus[kb]:
            row.append([[int(400 * sum(m * R.get((q, p), 0) for p, q, m in N)) for N in F] for R in red])
        T.append(row)
    _tables[wi, ka, kb] = T
    return T
def violate(A, B, free, y, WS, starts=150):
    """Coordinate ascent over the menu; the returned value is exact.  Value < 0 is a violation."""
    best = None; cf = {}
    for c, f in zip(y[1:], free):
        if c: cf.setdefault(f[:2], []).append((f[2], f[3], c))
    X, Y = range(len(A)), range(len(B))
    rng = random.Random(0)
    for wi, W in enumerate(WS):
        T = {(x, z): table(wi, W, A[x], B[z]) for x in X for z in Y}
        def val(x, z, i, j): t = T[x, z][i][j]; return sum(c * t[a][b] for a, b, c in cf.get((x, z), ()))
        nb = [len(_menus[B[z]]) for z in Y]; na = [len(_menus[A[x]]) for x in X]
        for start in range(starts):
            jb = [rng.randrange(nb[z]) for z in Y]; old = None
            while True:
                ia = [min(range(na[x]), key=lambda i: sum(val(x, z, i, jb[z]) for z in Y)) for x in X]
                jb = [min(range(nb[z]), key=lambda j: sum(val(x, z, ia[x], j) for x in X)) for z in Y]
                v = 400 * y[0] + sum(val(x, z, ia[x], jb[z]) for x in X for z in Y)
                if old is not None and v >= old: break
                old = v
            if best is None or old < best: best = old
            if best < 0: return Q(best, 400)
    return Q(best, 400)

def tightness(A, B, coeff, bound):
    """(valid on causal polytope, facet, nontrivial) for sum coeff*p <= bound."""
    V = vertices(A, B); free, P = coords(A, B, V); cd = {}
    for x, z, a, b, c in coeff: cd[x, z, a, b] = cd.get((x, z, a, b), 0) + Q(c)
    s = [sum(cd.get((x, z) + v[x * len(B) + z], 0) for x in range(len(A)) for z in range(len(B))) for v in V]
    top = sum(max(cd.get((x, z, a, b), Q(0)) for a in range(A[x]) for b in range(B[z])) for x in range(len(A)) for z in range(len(B)))
    ok = max(s) <= bound; sat = [p for p, t in zip(P, s) if t == bound]
    return ok, ok and len(sat) > 0 and rank(sat) == rank(P) - 1, top > bound

def main():
    print("== A. Exact process matrices (r = 7/10 < 1/sqrt 2) ==")
    WS = [W_lazy(r), swap(W_lazy(r)), W_ocb(r), swap(W_ocb(r))]
    check("the four process matrices are valid: psd, trace 4, correct linear constraints", all(map(valid_process, WS)))
    check("all menu instruments are valid (2 and 3 outcomes)", all(valid_instrument(E) for k in (1, 2, 3) for E in menu(k)))
    print("== B. Every nontrivial facet of 14 bipartite causal polytopes is violated ==")
    #        name                                  A          B        dim verts facets nontrivial
    cases = [("two binary settings each",          [2, 2],    [2, 2],    12, 112, 48, 32),
             ("one binary + 1 silent setting each", [2, 1],    [2, 1],     5, 12, 12, 4),
             ("one binary + 2 silent settings each", [2, 1, 1], [2, 1, 1], 7, 28, 48, 36),
             ("one binary + 3 silent settings each", [2, 1, 1, 1], [2, 1, 1, 1], 9, 60, 160, 144),
             ("one ternary + 1 silent setting each", [3, 1],   [3, 1],    12, 45, 51, 36),
             ("outcomes 2,2 | 2,1",       [2, 2], [2, 1],     8, 40, 20, 8),
             ("outcomes 2,2 | 2,1,1",     [2, 2], [2, 1, 1], 10, 136, 40, 24),
             ("outcomes 2,2 | 3,1",       [2, 2], [3, 1],    12, 72, 40, 24),
             ("outcomes 2,2 | 2,2,1",     [2, 2], [2, 2, 1], 14, 304, 180, 160),
             ("outcomes 2,2 | 3,2",       [2, 2], [3, 2],    16, 216, 100, 80),
             ("outcomes 3,1 | 2,2,1",     [3, 1], [2, 2, 1], 14, 144, 115, 96),
             ("outcomes 2,1,1 | 3,1,1",   [2, 1, 1], [3, 1, 1], 11, 72, 160, 144),
             ("outcomes 3,1 | 3,1,1",     [3, 1], [3, 1, 1], 14, 99, 162, 144),
             ("outcomes 2,1,1,1,1 | 2,1,1,1,1", [2, 1, 1, 1, 1], [2, 1, 1, 1, 1], 11, 124, 420, 400)]
    keep = {}; total = [0, 0]
    for nm, A, B, d, nv, nf, nn in cases:
        t = time.time(); V = vertices(A, B); free, P = coords(A, B, V); F = double_description(P)
        N = [y for y in F if nontrivial(A, B, free, y)]; keep[nm] = (A, B, free, F, N, P)
        check(nm + ": dimension %d, %d vertices, %d facets, %d nontrivial" % (d, nv, nf, nn),
              (rank(P) - 1, len(V), len(F), len(N)) == (d, nv, nf, nn) and
              all(min(sum(a * b for a, b in zip(y, p)) for p in P) == 0 for y in F))
        vals = [violate(A, B, free, y, WS) for y in N]; total[0] += 1; total[1] += len(N)
        check("   all %d nontrivial facets are violated exactly" % nn, len(vals) == nn and max(vals) < 0,
              "violations: " + ", ".join("%s (x%d)" % (-v, vals.count(v)) for v in sorted(set(vals))) + "  [%.1fs]" % (time.time() - t))
    print("Total: %d scenarios, %d nontrivial facets.  Violations use the primitive integer form of each facet." % tuple(total))
    print("== C. Named inequalities ==")
    G = [(x, y, y, x, 1) for x in (0, 1) for y in (0, 1)]
    check("GYNI: sum <= 2 is a nontrivial facet", tightness([2, 2], [2, 2], G, 2) == (True, True, True))
    # three-setting facet a1 - a2 - b1 + b2 <= 1, where a_y = p_A(0|0,y), b_x = p_B(0|x,0)
    S3 = [(0, 1, 0, 0, 1), (0, 2, 0, 0, -1), (1, 0, 0, 0, -1), (2, 0, 0, 0, 1)]
    check("a1-a2-b1+b2 <= 1 is a nontrivial facet (3 settings, 2 silent)", tightness([2, 1, 1], [2, 1, 1], S3, 1) == (True, True, True))
    print("== D. Negative controls ==")
    check("r = 3/4 > 1/sqrt 2 is rejected (not psd)", not valid_process(W_ocb(Q(3, 4))) and not valid_process(W_lazy(Q(3, 4))))
    loop = comb((Q(1, 4), kron(I2, I2, I2, I2)), (Q(1, 4), kron(Z, Z, Z, Z)))
    check("psd operator with a two-way loop term is rejected", psd(loop) and not valid_process(loop))
    check("GYNI with bound 3/2 is rejected (not valid causally)", not tightness([2, 2], [2, 2], G, Q(3, 2))[0])
    check("GYNI with bound 5/2 is valid but not a facet", tightness([2, 2], [2, 2], G, Q(5, 2)) == (True, False, True))
    # biased LGYNI at alpha = 1/10 (trigger = setting 0): valid, nontrivial, but not tight
    al = Q(1, 10); BL = [(0, 0, 1, 1, al), (0, 1, 0, 0, (1 - al) / 2), (1, 0, 0, 0, (1 - al) / 2)]
    check("biased LGYNI, alpha=1/10, bound 9/10: valid but not a facet", tightness([2, 1], [2, 1], BL, 1 - al)[:2] == (True, False))
    LG = [(0, 0, 1, 1, 1), (0, 1, 0, 0, 1), (1, 0, 0, 0, 1)]
    check("LGYNI, bound 2: nontrivial facet", tightness([2, 1], [2, 1], LG, 2) == (True, True, True))
    A, B, free, F, N, P = keep["two binary settings each"]
    triv = [y for y in F if y not in N]
    check("the 16 trivial facets are never violated", len(triv) == 16 and min(violate(A, B, free, y, WS, 10) for y in triv) >= 0)
    cl = [comb((Q(1, 4), kron(I2, I2, I2, I2)), (Q(1, 4), kron(I2, Z, Z, I2)))]       # fixed order A before B
    _tables.clear()
    check("a definite-order process matrix violates none of the 32", valid_process(cl[0]) and min(violate(A, B, free, y, cl, 40) for y in N) >= 0)
    print("\nOPEN: whether this holds for every finite bipartite scenario.  This program does not decide that.")
    print("RESULT:", "ALL CHECKS PASSED" if not fails else "%d CHECK(S) FAILED" % fails)
    return 1 if fails else 0

def grade(path):
    d = json.load(open(path))
    v, f, n = tightness(d["A"], d["B"], d["coeff"], Q(d["bound"]))
    print("causally valid:", v, "| facet:", f, "| nontrivial:", n)
    print("eligible as a counterexample; a no-violation proof is still required" if v and f and n else "REJECTED")
    return 0 if v and f and n else 1
if __name__ == "__main__":
    sys.exit(grade(sys.argv[1]) if len(sys.argv) > 1 else main())
