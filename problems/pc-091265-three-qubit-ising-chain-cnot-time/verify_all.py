#!/usr/bin/env python3
"""Exact verifier for proof.md (OP-0052, fastest CNOT between the ends of a 3-qubit Ising chain).

Python standard library only, single-threaded. Every check that a theorem uses is done in
integer or rational arithmetic. Section 6 is a floating-point sanity test and no theorem uses it.

Time unit: tau = pi*J*t. Drift: H = (Z1Z2 + Z2Z3)/2.
"""
import itertools, math, os, random, sys, time
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
D = 10**12                                   # certificate unit is 1/D
CLAIM_A = Fr(114, 100)                       # Theorem A: J*T >= 1.14
CLAIM_B = Fr(121, 100)                       # Theorem B: J*T >= 1.21
SUPP = [(0,), (1,), (2,), (0, 1), (0, 2), (1, 2), (0, 1, 2)]   # column order of the certificate
C1, C13 = 0, 4
fails = []

def check(name, ok):
    print(("PASS  " if ok else "FAIL  ") + name, flush=True)
    if not ok:
        fails.append(name)

def control(name, rejected):
    """A negative control passes when the false claim is rejected."""
    print(("PASS  " if rejected else "FAIL  ") + "[negative control] " + name, flush=True)
    if not rejected:
        fails.append("control: " + name)

# ---------------------------------------------------------------- exact Pauli algebra
# One-qubit Paulis 0..3 = I,X,Y,Z ; product = i^phase * Pauli
_M = {}
for a in range(4):
    for b in range(4):
        if a == 0: _M[a, b] = (0, b)
        elif b == 0: _M[a, b] = (0, a)
        elif a == b: _M[a, b] = (0, 0)
        else:
            c = 6 - a - b
            _M[a, b] = (1 if (a, b) in ((1, 2), (2, 3), (3, 1)) else 3, c)

def pmul(p, q):
    ph, r = 0, []
    for a, b in zip(p, q):
        f, c = _M[a, b]
        ph += f
        r.append(c)
    return ph % 4, tuple(r)

PAULIS = [p for p in itertools.product(range(4), repeat=3) if any(p)]
POS = {p: i for i, p in enumerate(PAULIS)}
NP = len(PAULIS)
SUP = [SUPP.index(tuple(k for k in range(3) if p[k])) for p in PAULIS]

def generator(terms):
    """L with  -i[ (1/2) sum(terms), P_j ] = sum_i L[i][j] P_i ; each entry is an integer."""
    L = {}
    for j, p in enumerate(PAULIS):
        for t in terms:
            f, r = pmul(t, p)
            g, r2 = pmul(p, t)
            assert r == r2
            if f != g:                       # anticommute: -i/2*(tp-pt) = -i*tp = i^(f+3) r
                e = (f + 3) % 4
                assert e in (0, 2)
                L[POS[r], j] = L.get((POS[r], j), 0) + (1 if e == 0 else -1)
    return L

LGEN = generator([(3, 3, 0), (0, 3, 3)])

def square_form(target):
    """Q with  o^T Q o = coefficient of `target` in O^2, O = sum o_i P_i (symmetric integer matrix)."""
    Q = {}
    for i, p in enumerate(PAULIS):
        for j, q in enumerate(PAULIS):
            f, r = pmul(p, q)
            g, _ = pmul(q, p)
            if r == target and f == g:       # commuting pairs only; the others cancel in O^2
                assert f in (0, 2)
                Q[i, j] = 1 if f == 0 else -1
    return Q

QZZ = square_form((3, 0, 3))

# ---------------------------------------------------------------- certificate matrices
def components(index, use_q):
    adj = {i: set() for i in index}
    keys = [k for k in LGEN] + ([k for k in QZZ] if use_q else [])
    for i, j in keys:
        if i in adj and j in adj:
            adj[i].add(j); adj[j].add(i)
    seen, out = set(), []
    for i in index:
        if i in seen: continue
        st, c = [i], []
        seen.add(i)
        while st:
            a = st.pop(); c.append(a)
            for b in adj[a]:
                if b not in seen:
                    seen.add(b); st.append(b)
        out.append(sorted(c))
    return out

def block_forms(index, use_q):
    """For each component: list of (i,j,s_i, s_j, L_ij, L_ji, Q_ij). Identical blocks are kept once."""
    out = {}
    for c in components(index, use_q):
        ent = tuple((a, b, SUP[i], SUP[j], LGEN.get((i, j), 0), LGEN.get((j, i), 0), QZZ.get((i, j), 0) if use_q else 0)
                    for a, i in enumerate(c) for b, j in enumerate(c))
        out.setdefault((len(c), ent), 0)
    return list(out)

def positive_definite(A):
    """Sylvester criterion with fraction-free (Bareiss) elimination on an integer matrix."""
    n, A, prev = len(A), [r[:] for r in A], 1
    for k in range(n):
        if A[k][k] <= 0: return False
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return True

def load(name):
    rows = [list(map(int, l.split())) for l in open(os.path.join(HERE, name)) if l.strip() and l[0] != '#']
    nodes = [r[:7] for r in rows]
    h = [r[7] for r in rows[:-1]]; lam = [r[8] for r in rows[:-1]]
    return nodes, h, lam

def segments_ok(cert, forms, first_only=False):
    """Check M(tau) > 0 at both ends of every segment. Returns number of failing (segment,end,block)."""
    nodes, h, lam = cert
    bad = 0
    for j in range(len(h)):
        if h[j] <= 0: return -1
        du = [nodes[j][s] - nodes[j + 1][s] for s in range(7)]
        for c in (nodes[j], nodes[j + 1]):
            for n, ent in forms:
                A = [[0] * n for _ in range(n)]
                for a, b, sa, sb, lab, lba, q in ent:
                    # D*h*M_ab :  u_s*delta_ab - (c_sa L_ab + c_sb L_ba) + lam Q_ab
                    v = h[j] * (-(c[sa] * lab + c[sb] * lba) + lam[j] * q)
                    if a == b: v += du[sa] * D
                    A[a][b] = v
                if not positive_definite(A):
                    bad += 1
                    if first_only: return bad
    return bad

def conclusion(cert, claim):
    """c13(end) > c1(0) and  sum(h)/pi > claim, using pi < 355/113."""
    nodes, h, _ = cert
    return nodes[-1][C13] > nodes[0][C1] and Fr(sum(h), D) * Fr(113, 355) > claim

def main():
    t0 = time.time()
    print("== 1. Algebra behind the certificates (exact) ==")
    check("L is antisymmetric (the flow preserves sum o_i^2)", all(LGEN.get((j, i), 0) == -v for (i, j), v in LGEN.items()))
    rnd = random.Random(1)
    def op_square_coeff(o, target):
        re = im = 0
        for i, p in enumerate(PAULIS):
            for j, q in enumerate(PAULIS):
                f, r = pmul(p, q)
                if r == target:
                    v = o[i] * o[j]
                    if f == 0: re += v
                    elif f == 2: re -= v
                    elif f == 1: im += v
                    else: im -= v
        return re, im
    ok = True
    for _ in range(5):
        o = [rnd.randint(-9, 9) for _ in range(NP)]
        ok &= op_square_coeff(o, (3, 0, 3)) == (sum(v * o[i] * o[j] for (i, j), v in QZZ.items()), 0)
    check("o^T Q o equals the Z1Z3 coefficient of O^2 (random integer O)", ok)
    # exact rational involution: conjugate X1 by a product of rational rotations exp(-i t P), cos=3/5 etc.
    def rotate(o, P, c, s):                   # O -> R O R^+, R = exp(-i phi P/2): anticommuting part rotates
        out = [Fr(0)] * NP
        for j, v in enumerate(o):
            if not v: continue
            f, r = pmul(P, PAULIS[j]); g, _ = pmul(PAULIS[j], P)
            if f == g: out[j] += v
            else:
                e = (f + 3) % 4
                out[j] += c * v; out[POS[r]] += s * v * (1 if e == 0 else -1)
        return out
    o = [Fr(0)] * NP; o[POS[(1, 0, 0)]] = Fr(1)
    for _ in range(12):
        P = PAULIS[rnd.randrange(NP)]
        c, s = rnd.choice([(Fr(3, 5), Fr(4, 5)), (Fr(5, 13), Fr(12, 13)), (Fr(8, 17), Fr(-15, 17))])
        o = rotate(o, P, c, s)
    check("a rational involution in the orbit of X1 satisfies |o|=1 and o^T Q o=0",
          sum(v * v for v in o) == 1 and sum(v * o[i] * o[j] for (i, j), v in QZZ.items()) == 0 and sum(1 for v in o if v) > 10)

    allidx = list(range(NP))
    diag3 = [i for i, p in enumerate(PAULIS) if p[2] in (0, 3)]
    fA, fB = block_forms(allidx, True), block_forms(diag3, False)
    check("operators commuting with Z3 are invariant under the drift", all((j in diag3) == (i in diag3) for (i, j) in LGEN))
    print("      blocks for A:", sorted(n for n, _ in fA), " blocks for B:", sorted(n for n, _ in fB))

    print("== 2. Theorem A: all local controls, J*T >= 1.14 ==")
    A = load("certificate_A.txt")
    check("certificate A: M(tau) is positive definite at both ends of all %d segments" % len(A[1]), segments_ok(A, fA) == 0)
    check("certificate A: c13(end) > c1(0) and total time/pi > 1.14", conclusion(A, CLAIM_A))
    print("      c13(end)-c1(0) = %.3e, time/pi = %.6f" % ((A[0][-1][C13] - A[0][0][C1]) / D, sum(A[1]) / D / math.pi))

    print("== 3. Theorem B: one end qubit not pulsed, J*T >= 1.21 ==")
    B = load("certificate_B.txt")
    check("certificate B: M(tau) is positive definite at both ends of all %d segments" % len(B[1]), all(l == 0 for l in B[2]) and segments_ok(B, fB) == 0)
    check("certificate B: c13(end) > c1(0) and total time/pi > 1.21", conclusion(B, CLAIM_B))
    print("      c13(end)-c1(0) = %.3e, time/pi = %.6f" % ((B[0][-1][C13] - B[0][0][C1]) / D, sum(B[1]) / D / math.pi))

    print("== 4. Theorem C and the upper bound sqrt(3/2) (exact) ==")
    T2 = Fr(3, 2)
    # sector z1+z3=s: H=(pi J/2)((s-1)Z+sqrt(5/3)X); (angle/pi)^2 = T^2/4*((s-1)^2+5/3); exp(-i pi k n.sigma)=(-1)^k
    ang2 = {s: T2 / 4 * ((s - 1)**2 + Fr(5, 3)) for s in (2, 0, -2)}
    check("sector angles are pi, pi, 2*pi, so the gate is diag(-1,-1,-1,+1) on qubits 1,3", ang2 == {2: 1, 0: 1, -2: 4})
    phase = {s: (-1)**math.isqrt(int(a)) for s, a in ang2.items()}
    gate = [phase[(1 - 2 * z1) + (1 - 2 * z3)] for z1 in (0, 1) for z3 in (0, 1)]
    check("this gate is -CZ(1,3)", gate == [-1, -1, -1, 1])
    best = min((Fr(m * m + n * n, 2) - k * k, m, n, k) for m in range(40) for n in range(40) for k in range(41)
               if (m + n) % 2 and abs(m - n) <= 2 * k <= m + n)
    check("smallest (m^2+n^2)/2-k^2 over admissible integers up to 39 is 3/2", best[0] == T2)
    # CNOT control 1, target 3 maps X1 -> X1X3 and Z3 -> Z1Z3 (exact 4x4 integers, qubits 1,3)
    cn = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]]
    mm = lambda a, b: [[sum(a[i][k] * b[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
    kr = lambda a, b: [[a[i // 2][j // 2] * b[i % 2][j % 2] for j in range(4)] for i in range(4)]
    I2, X, Z = [[1, 0], [0, 1]], [[0, 1], [1, 0]], [[1, 0], [0, -1]]
    check("CNOT maps X1 to X1X3 and Z3 to Z1Z3", mm(mm(cn, kr(X, I2)), cn) == kr(X, X) and mm(mm(cn, kr(I2, Z)), cn) == kr(Z, Z))

    print("== 5. Negative controls (each false claim must be rejected) ==")
    stretch = lambda c, r: (c[0], [x * r.numerator // r.denominator for x in c[1]], c[2])
    A2 = stretch(A, Fr(12248, 11400))
    control("certificate A stretched past sqrt(3/2)", conclusion(A2, Fr(12247, 10000)) and segments_ok(A2, fA, True) != 0)
    B2 = stretch(B, Fr(12248, 12100))
    control("certificate B stretched past sqrt(3/2)", conclusion(B2, Fr(12247, 10000)) and segments_ok(B2, fB, True) != 0)
    control("certificate A without the O^2=1 multiplier", segments_ok((A[0], A[1], [0] * len(A[2])), fA, True) != 0)
    control("certificate B used for all controls", segments_ok(B, block_forms(allidx, True), True) != 0)
    bent = [r[:] for r in A[0]]; bent[len(bent) // 2][C13] += D // 1000
    control("certificate A with one node changed by 1e-3", segments_ok((bent, A[1], A[2]), fA, True) != 0)
    control("claim J*T >= 1.15 from certificate A", not conclusion(A, Fr(115, 100)))
    control("gate time 6/5 instead of sqrt(3/2) in the upper bound", {s: Fr(36, 25) / 4 * ((s - 1)**2 + Fr(5, 3)) for s in (2, 0, -2)} != {2: 1, 0: 1, -2: 4})
    control("an operator with O^2 != 1 obeys the multiplier identity",
            sum(v * w[i] * w[j] for w in [[1 if p in ((3, 0, 0), (0, 0, 3)) else 0 for p in PAULIS]] for (i, j), v in QZZ.items()) != 0)

    print("== 6. Floating-point sanity test (not used by any theorem) ==")
    def fmul(a, b): return [[sum(x * y for x, y in zip(r, c)) for c in zip(*b)] for r in a]
    def kron(a, b): return [[x * y for x in ra for y in rb] for ra in a for rb in b]
    S = [[[1, 0], [0, 1]], [[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]]
    PM = [kron(kron(S[p[0]], S[p[1]]), S[p[2]]) for p in PAULIS]
    def unit():
        v = [rnd.gauss(0, 1) for _ in range(3)]; n = math.sqrt(sum(x * x for x in v)); return [x / n for x in v]
    def two(a, b, first):
        M = [[0] * 8 for _ in range(8)]
        for i in range(3):
            for k in range(3):
                q = PM[POS[(i + 1, k + 1, 0) if first else (0, k + 1, i + 1)]]
                for r in range(8):
                    for c in range(8): M[r][c] += a[i] * b[k] * q[r][c]
        return M
    def phi(O, c):
        w = [0.0] * 7
        for i, P in enumerate(PM): w[SUP[i]] += (sum(O[r][s] * P[s][r] for r in range(8) for s in range(8)).real / 8)**2
        return sum(x * y / D for x, y in zip(w, c))
    worst, n = -1.0, len(A[1])
    for run in range(3):
        O = [r[:] for r in PM[POS[(1, 0, 0)]]]; last = phi(O, A[0][0])
        a, b, c = unit(), unit(), unit()
        for s in range(0, n, 30):
            th = sum(A[1][s:s + 30]) / D / 2
            jit = lambda v, w: (lambda u: [x / math.sqrt(sum(y * y for y in u)) for x in u])([x + w * rnd.gauss(0, 1) for x in v])
            a, b, c = jit(a, .3), jit(b, .3), jit(c, .3)
            for G in (two(a, b, True), two(c, b, False)):
                R = [[(math.cos(th) if i == j else 0) - 1j * math.sin(th) * G[i][j] for j in range(8)] for i in range(8)]
                Rd = [[complex(R[j][i]).conjugate() for j in range(8)] for i in range(8)]
                O = fmul(fmul(R, O), Rd)
            new = phi(O, A[0][min(s + 30, n)]); worst = max(worst, new - last); last = new
    check("phi never increases along 3 random pulse sequences (largest step %.1e)" % worst, worst < 1e-12)

    print("time %.0f s" % (time.time() - t0))
    if fails:
        print("RESULT: FAILED", fails); return 1
    print("RESULT: ALL CHECKS PASSED"); return 0

if __name__ == "__main__":
    sys.exit(main())
