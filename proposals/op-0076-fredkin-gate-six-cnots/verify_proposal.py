#!/usr/bin/env python3
"""Verifier for: Can a Fredkin gate be built from six CNOTs?

Python 3 standard library only.  All default checks use exact arithmetic in
Q(zeta), zeta = exp(i pi/8).  No floating point number decides a default check.

  python3 -I -B verify_proposal.py                   run all checks
  python3 -I -B verify_proposal.py --circuit FILE    test a candidate circuit

Qubits: 0 = control c, 1 = target t1, 2 = target t2 (qubit 0 is the most
significant bit).  See sources.md for the candidate file format.
"""
import cmath, itertools, json, sys
from fractions import Fraction as Fr

# ---------- exact field Q(zeta), zeta^8 = -1; element = 8 rational coefficients
N = 8
ZERO = (0,) * N
ONE = (1,) + (0,) * 7
def zeta(k):
    k %= 16
    v = [0] * N
    v[k % 8] = 1 if k < 8 else -1
    return tuple(v)
def add(a, b): return tuple(x + y for x, y in zip(a, b))
def neg(a): return tuple(-x for x in a)
def sub(a, b): return tuple(x - y for x, y in zip(a, b))
def scal(s, a): return tuple(s * x for x in a)
def mul(a, b):
    r = [0] * N
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    if i + j < N: r[i + j] += x * y
                    else: r[i + j - N] -= x * y
    return tuple(r)
def conj(a): return (a[0],) + tuple(-a[N - i] for i in range(1, N))
def rational(a): return all(x == 0 for x in a[1:])
IM = zeta(4)
SQRT2 = sub(zeta(2), zeta(6))
def num(x): return (x,) + (0,) * 7
def tofloat(a): return sum(float(x) * cmath.exp(1j * cmath.pi * k / 8) for k, x in enumerate(a))

# ---------- matrices
def eye(n): return [[ONE if i == j else ZERO for j in range(n)] for i in range(n)]
def mm(A, B):
    out = []
    for row in A:
        r = []
        for j in range(len(B[0])):
            s = ZERO
            for k, x in enumerate(row):
                if x != ZERO and B[k][j] != ZERO: s = add(s, mul(x, B[k][j]))
            r.append(s)
        out.append(r)
    return out
def dag(A): return [[conj(A[i][j]) for i in range(len(A))] for j in range(len(A[0]))]
def tr(A):
    s = ZERO
    for i in range(len(A)): s = add(s, A[i][i])
    return s
def smul(s, A): return [[mul(s, x) for x in r] for r in A]
def madd(A, B): return [[add(x, y) for x, y in zip(r, q)] for r, q in zip(A, B)]
def msub(A, B): return [[sub(x, y) for x, y in zip(r, q)] for r, q in zip(A, B)]
def kron(A, B): return [[mul(a, b) for a in ra for b in rb] for ra in A for rb in B]
def iszero(A): return all(x == ZERO for r in A for x in r)
def perm(p): return [[ONE if p[j] == i else ZERO for j in range(len(p))] for i in range(len(p))]
def charpoly(A):
    """Faddeev-LeVerrier, exact; coefficients of det(x - A), leading first."""
    n = len(A); M = eye(n); c = [ONE]
    for k in range(1, n + 1):
        AM = mm(A, M); ck = scal(Fr(-1, k), tr(AM)); c.append(ck)
        M = madd(AM, smul(ck, eye(n)))
    return c
def polyroots(roots):
    c = [ONE]
    for r in roots:
        c = [sub(a, mul(r, b)) for a, b in zip(c + [ZERO], [ZERO] + c)]
    return c

FRED = perm([0, 1, 2, 3, 4, 6, 5, 7])
TOFF = perm([0, 1, 2, 3, 4, 5, 7, 6])
SWAP = perm([0, 2, 1, 3])

# ---------- circuits
def g_rz(k): return [[zeta(-k), ZERO], [ZERO, zeta(k)]]            # exp(-i k pi/8 Z)
def g_rx(k):                                                       # 2 exp(-i k pi/8 X)
    c, s = add(zeta(k), zeta(-k)), sub(zeta(-k), zeta(k))
    return [[c, s], [s, c]]
class Bad(Exception): pass
def scalar_unitary(M):
    """M M^dag = lambda 1 with lambda != 0; returns lambda."""
    P = mm(M, dag(M)); lam = P[0][0]
    if lam == ZERO or not iszero(msub(P, smul(lam, eye(len(M))))): raise Bad("gate is not proportional to a unitary")
    return lam
def apply1(U, q, M):
    b = 4 >> q; V = [None] * 8
    for i in range(8):
        if not i & b:
            a, d = U[i], U[i | b]
            V[i] = [add(mul(M[0][0], x), mul(M[0][1], y)) for x, y in zip(a, d)]
            V[i | b] = [add(mul(M[1][0], x), mul(M[1][1], y)) for x, y in zip(a, d)]
    return V
def qubit(q):
    if type(q) is not int or q not in (0, 1, 2): raise Bad("bad qubit")
    return q
def build(ops):
    """Exact product (time order), up to a scalar.  Returns (U, number of CNOT/CZ)."""
    U = eye(8); n = 0
    for op in ops:
        t = op[0]
        if t in ("cx", "cz"):
            a, b = qubit(op[1]), qubit(op[2])
            if a == b: raise Bad("CNOT needs two different qubits")
            n += 1; A, B = 4 >> a, 4 >> b
            if t == "cz": U = [[neg(x) for x in r] if i & A and i & B else r for i, r in enumerate(U)]
            else: U = [U[i ^ B] if i & A else U[i] for i in range(8)]
        elif t in ("rz", "rx"):
            if type(op[2]) is not int: raise Bad("exact mode needs integer k")
            U = apply1(U, qubit(op[1]), (g_rz if t == "rz" else g_rx)(op[2]))
        elif t == "g":
            M = [[tuple(Fr(c) for c in e) for e in r] for r in op[2]]
            if len(M) != 2 or any(len(r) != 2 or any(len(e) != N for e in r) for r in M): raise Bad("bad matrix")
            scalar_unitary(M); U = apply1(U, qubit(op[1]), M)
        else: raise Bad("unknown gate " + str(t))
    return U, n
def proportional(U, T):
    """U = s T for a scalar s != 0."""
    s = next((U[i][j] for i in range(8) for j in range(8) if T[i][j] == ONE), ZERO)
    return s != ZERO and iszero(msub(U, smul(s, T)))
def fidelity(U, T):
    """Returns (x, y) with process fidelity |tr(T^dag U)|^2/64 = x/y, y rational."""
    lam = scalar_unitary(U); t = tr(mm(dag(T), U))
    if not rational(lam): raise Bad("scale is not rational")
    return scal(Fr(1) / (64 * Fr(lam[0])), mul(t, conj(t)))

PAIR = {"A": (0, 1), "B": (0, 2), "D": (1, 2)}
def layout(word, ks):
    """rz rx rz on every qubit, then for each letter: CZ, then rx rz on its two qubits."""
    it = iter(ks); ops = []
    for q in range(3): ops += [("rz", q, next(it)), ("rx", q, next(it)), ("rz", q, next(it))]
    for w in word:
        ops.append(("cz",) + PAIR[w])
        for q in PAIR[w]: ops += [("rx", q, next(it)), ("rz", q, next(it))]
    assert next(it, None) is None
    return ops

C7 = layout("DABBDAD", [6,-8,1,-7,3,2,5,-1,0,-1,4,6,-5,-2,-6,-5,4,7,6,-8,-1,6,2,-4,9,5,-8,2,-9,-4,2,-3,4,-1,-5,2,-3])
C6 = layout("DAADAD", [3,-2,-6,1,-4,9,2,-2,8,-3,-5,-2,1,-6,2,8,3,2,8,5,4,5,4,-6,0,-4,-6,3,-3,4,3,-6,0])
C5 = layout("ADBAD", [4,0,-8,-2,2,2,6,4,0,4,-4,-6,-4,-1,-4,-3,4,-4,-5,-1,0,-8,-4,-1,6,2,-4,8,2])

# ---------- operator-Schmidt Gram matrix across the cut (first qubit | rest)
def gram(U, q):
    """G[(a,b),(a',b')] = tr(U_ab U_a'b'^dag), U_ab = blocks for output a, input b of qubit q."""
    n = len(U); b = n >> (q + 1); idx = [[i for i in range(n) if bool(i & b) == bool(a)] for a in (0, 1)]
    B = [[U[i][j] for i in idx[a] for j in idx[c]] for a in (0, 1) for c in (0, 1)]
    def ip(x, y):
        s = ZERO
        for u, v in zip(x, y):
            if u != ZERO and v != ZERO: s = add(s, mul(u, conj(v)))
        return s
    return [[ip(x, y) for y in B] for x in B]
def cayley(n, H):
    """(1 - iH)(1 + iH)^-1 for rational Hermitian H: an exact unitary."""
    A = madd(eye(n), smul(IM, H)); M = [r + e for r, e in zip(A, eye(n))]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != ZERO); M[c], M[p] = M[p], M[c]
        x = M[c][c]; d = mul(x, conj(x))          # x in Q(i): x*conj(x) is rational
        inv = scal(Fr(1) / Fr(d[0]), conj(x)); M[c] = [mul(inv, y) for y in M[c]]
        for r in range(n):
            if r != c and M[r][c] != ZERO:
                f = M[r][c]; M[r] = [sub(y, mul(f, z)) for y, z in zip(M[r], M[c])]
    return mm(msub(eye(n), smul(IM, H)), [r[n:] for r in M])
def sampleH(n, seed):
    s = seed; H = [[ZERO] * n for _ in range(n)]
    def nxt():
        nonlocal s; s = (s * 1103515245 + 12345) % 2**31; return Fr(s // 65536 % 7 - 3, 2)
    for i in range(n):
        H[i][i] = num(nxt())
        for j in range(i): H[i][j] = add(num(nxt()), scal(nxt(), IM)); H[j][i] = conj(H[i][j])
    return H
def pairing_ok(v):
    """Can v be split as {ab, a(1-b).., ...}, i.e. v1 v2 = v3 v4 for some pairing?"""
    a, b, c, d = v
    return a * b == c * d or a * c == b * d or a * d == b * c

# ---------- layouts
def words(n, extra=lambda s: True):
    out, seen = [], set()
    for t in itertools.product("ABD", repeat=n):
        s = "".join(t)
        if s in seen: continue
        sw = s.translate(str.maketrans("AB", "BA")); seen |= {s, s[::-1], sw, sw[::-1]}
        a, b, d = (s.count(x) for x in "ABD")
        if min(a + b, a + d, b + d) >= 3 and not any(x * 4 in s for x in "ABD") and extra(s): out.append(s)
    return out

# ---------- default run
RES = []
def check(name, ok):
    RES.append(bool(ok)); print(f"[{'PASS' if ok else 'FAIL'}] {len(RES):2d}. {name}")
def rejects(f):
    try: return not f()
    except Bad: return True

def main():
    print("Fredkin gate from six CNOTs: exact checks in Q(exp(i pi/8))\n")
    print("Setup")
    check("sqrt2^2 = 2 and i^2 = -1 in the field", mul(SQRT2, SQRT2) == num(2) and mul(IM, IM) == num(-1))
    P0, P1 = [[ONE, ZERO], [ZERO, ZERO]], [[ZERO, ZERO], [ZERO, ONE]]
    check("Fredkin = |0><0| x 1 + |1><1| x SWAP, and it is its own inverse",
          FRED == madd(kron(P0, eye(4)), kron(P1, SWAP)) and mm(FRED, FRED) == eye(8))
    cx = lambda a, b: build([("cx", a, b)])[0]
    check("Fredkin = CNOT(t2,t1) Toffoli(c,t1;t2) CNOT(t2,t1)", mm(cx(2, 1), mm(TOFF, cx(2, 1))) == FRED)
    s2 = mm(kron(eye(2), SWAP), mm(FRED, kron(eye(2), SWAP)))
    check("Fredkin is unchanged when t1 and t2 are exchanged", s2 == FRED)

    print("\nUpper bound and near misses")
    U7, n7 = build(C7); U6, n6 = build(C6); U5, n5 = build(C5)
    check("explicit 7-CNOT circuit equals Fredkin exactly, up to a scalar", n7 == 7 and proportional(U7, FRED))
    f = add(num(Fr(1, 2)), scal(Fr(1, 4), SQRT2))
    check("explicit 6-CNOT circuit has process fidelity (2+sqrt2)/4 = cos^2(pi/8) = %.6f" % tofloat(f).real,
          n6 == 6 and fidelity(U6, FRED) == f)
    zzz = [[(zeta(1 if bin(i).count("1") % 2 == 0 else -1)) if i == j else ZERO for j in range(8)] for i in range(8)]
    E = mm(FRED, U6); lead = mul(E[0][0], conj(zzz[0][0]))
    E2 = mul(E[0][0], conj(dag(zzz)[0][0]))
    check("that 6-CNOT circuit is exactly Fredkin * exp(+-i pi/8 ZZZ), up to a scalar",
          iszero(msub(E, smul(lead, zzz))) or iszero(msub(E, smul(E2, dag(zzz)))))
    check("explicit 5-CNOT circuit has process fidelity ((2+sqrt2)/4)^2 = %.6f" % tofloat(mul(f, f)).real,
          n5 == 5 and fidelity(U5, FRED) == mul(f, f))

    print("\nLemma 1: each target needs at least three CNOTs")
    G1, G2 = gram(FRED, 1), gram(FRED, 2)
    want = polyroots([num(5), num(1), num(1), num(1)])
    check("Gram spectrum of Fredkin at t1 is (5,1,1,1)", charpoly(G1) == want)
    check("Gram spectrum of Fredkin at t2 is (5,1,1,1)", charpoly(G2) == want)
    check("(5,1,1,1) fails the two-CNOT condition v1 v2 = v3 v4 for every pairing", not pairing_ok((5, 1, 1, 1)))
    ok = True
    for seed in (3, 11, 29):
        V = cayley(4, sampleH(4, seed)); x = cayley(2, sampleH(2, seed + 1))
        for second in (1, 2):                          # partner of the second CZ: same or other qubit
            c1 = build([("cz", 0, 1)])[0]; c2 = build([("cz", 0, second)])[0]
            U = mm(c2, mm(kron(x, V), c1))
            Z = lambda q: [[(ONE if not i & (4 >> q) else num(-1)) if i == j else ZERO for j in range(8)] for i in range(8)]
            R = lambda q: [r[:4] for r in Z(q)[:4]]
            w = scal(Fr(1, 4), tr(mm(R(second), mm(V, mm(R(1), dag(V))))))
            c, s = mul(x[0][0], conj(x[0][0])), mul(x[0][1], conj(x[0][1]))
            pred = [scal(4, mul(p, q)) for p in (c, s) for q in (add(ONE, w), sub(ONE, w))]
            ok &= charpoly(gram(U, 0)) == polyroots(pred)
    check("formula 4{cos^2(1+-w), sin^2(1+-w)} holds on 6 exact random two-CZ circuits", ok)

    print("\nLemma 2: the control needs at least three CNOTs")
    check("control spectrum of Fredkin is {1,1,1,-1} (= that of CCZ)",
          charpoly(SWAP) == polyroots([ONE, ONE, ONE, num(-1)]) ==
          charpoly([[(num(-1) if i == 3 else ONE) if i == j else ZERO for j in range(4)] for i in range(4)]))
    # A conjugation-closed lambda*{1,1,1,-1} keeps its triple eigenvalue fixed, so lambda is real (+-1).
    # Pairs {z, z*} then need even multiplicities of +1 and -1, but these are 3 and 1.
    pairs = []
    for m in (0, 4, 8, 12):                            # lambda * {1,1,1,-1} closed under conjugation => lambda = +-1 or +-i
        vals = sorted((k + m) % 16 for k in (0, 0, 0, 8)); con = sorted((-k) % 16 for k in vals)
        if vals == con: pairs.append((m, vals.count(0) % 2 == 0 and vals.count(8) % 2 == 0))
    check("no scalar multiple of {1,1,1,-1} splits into complex-conjugate pairs", [m for m, _ in pairs] == [0, 8] and not any(p for _, p in pairs))

    print("\nLayouts (A = c-t1, B = c-t2, D = t1-t2)")
    tri = lambda n: sorted((a, b, n - a - b) for a in range(n + 1) for b in range(n + 1 - a)
                           if min(a + b, n - b, n - a) >= 3)
    check("degree >= 3 on each qubit excludes every circuit with at most 4 CNOTs", all(not tri(n) for n in range(5)))
    left5 = [t for t in tri(5) if not (t[0] + t[1] == 3 and t[2] < 3)]
    check("with Lemma 3, a 5-CNOT circuit must have counts (A,B,D) = (2,2,1)",
          tri(5) == [(1, 2, 2), (2, 1, 2), (2, 2, 1)] and left5 == [(2, 2, 1)])
    check("number of layout classes to search: 25 for 5 CNOTs and 134 for 6 CNOTs", (len(words(5)), len(words(6))) == (25, 134))

    print("\nCandidate test: positive and negative controls")
    H = ("g", 2, [[ONE, ONE], [ONE, num(-1)]])
    T = lambda q, k: ("g", q, [[ONE, ZERO], [ZERO, zeta(2 * k)]])
    tof = [H, ("cx", 1, 2), T(2, -1), ("cx", 0, 2), T(2, 1), ("cx", 1, 2), T(2, -1), ("cx", 0, 2), T(1, 1), T(2, 1), H,
           ("cx", 0, 1), T(0, 1), T(1, -1), ("cx", 0, 1)]
    Ut, nt = build(tof)
    check("textbook 6-CNOT Toffoli circuit is accepted as Toffoli", nt == 6 and proportional(Ut, TOFF))
    check("REJECT: that Toffoli circuit as a 6-CNOT Fredkin", not proportional(Ut, FRED))
    check("the textbook 8-CNOT Fredkin circuit is accepted, but its count 8 does not settle the question",
          verdict([("cx", 2, 1)] + tof + [("cx", 2, 1)]) == (True, 8, False))
    check("REJECT: the 6-CNOT near miss as a solution", verdict(C6) == (False, 6, False))
    check("REJECT: the 7-CNOT circuit with one CZ removed", not verdict([o for i, o in enumerate(C7) if i != 9])[0])
    check("REJECT: the 7-CNOT circuit with one angle changed by pi/8", not verdict(C7[:-1] + [("rz", 2, C7[-1][2] + 1)])[0])
    check("REJECT: swap of t1 and t2 without control", not proportional(kron(eye(2), SWAP), FRED))
    check("REJECT: a one-qubit gate that is not unitary", rejects(lambda: verdict([("g", 0, [[ONE, ONE], [ZERO, ONE]])])[0]))
    check("REJECT: a CNOT with equal control and target", rejects(lambda: verdict([("cx", 1, 1)])[0]))
    check("REJECT: a hidden CNOT under an unknown gate name", rejects(lambda: verdict(C6 + [("cnot", 0, 1)])[0]))
    print(f"\n{sum(RES)}/{len(RES)} checks passed.")
    print("The question (at most six CNOTs) is not decided by this program.")
    return 0 if all(RES) else 1

def verdict(ops):
    """(equals Fredkin, CNOT count, settles the question)"""
    U, n = build(ops); ok = proportional(U, FRED)
    return ok, n, ok and n <= 6

def numeric(ops):
    U = [[complex(i == j) for j in range(8)] for i in range(8)]; n = 0
    for op in ops:
        t = op[0]
        if t in ("cx", "cz"):
            A, B = 4 >> qubit(op[1]), 4 >> qubit(op[2]); n += 1
            if A == B: raise Bad("CNOT needs two different qubits")
            U = [U[i ^ B] if t == "cx" and i & A else [-x for x in U[i]] if t == "cz" and i & A and i & B else U[i] for i in range(8)]
        elif t in ("rz", "rx"):
            th = float(op[2]); c, s = cmath.cos(th), -1j * cmath.sin(th)
            M = [[c + s, 0], [0, c - s]] if t == "rz" else [[c, s], [s, c]]
            b = 4 >> qubit(op[1])
            U = [[M[bool(i & b)][0] * x + M[bool(i & b)][1] * y for x, y in zip(U[i & ~b], U[i | b])] for i in range(8)]
        else: raise Bad("numeric mode allows cx, cz, rx, rz")
    F = [0, 1, 2, 3, 4, 6, 5, 7]; o = sum(U[F[i]][i] for i in range(8))
    if abs(o) < 1e-12: return n, 0.0, 4.0
    ph = o / abs(o)
    return n, abs(o) ** 2 / 64, sum(abs(U[i][j] - ph * (F[j] == i)) ** 2 for i in range(8) for j in range(8)) ** .5

def candidate(path):
    with open(path) as fh: d = json.load(fh)
    try:
        if d.get("mode") == "numeric":
            n, fid, dist = numeric(d["circuit"])
            print(f"CNOT count {n}, process fidelity {fid:.15f}, Frobenius distance {dist:.3e}")
            ok = dist < 1e-9
            print("Numerically equal to Fredkin. This is evidence, not a proof." if ok else "NOT a Fredkin gate.")
            return 0 if ok and n <= 6 else 1
        ok, n, settles = verdict(d["circuit"])
        print(f"CNOT count {n}; equals Fredkin exactly: {ok}")
        print("ANSWER YES: a Fredkin gate with at most six CNOTs." if settles else "Does not settle the question.")
        return 0 if settles else 1
    except (Bad, KeyError, IndexError, TypeError, ValueError, ZeroDivisionError) as e:
        print("REJECTED:", e); return 1

if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--circuit": sys.exit(candidate(sys.argv[2]))
    if len(sys.argv) != 1: print(__doc__); sys.exit(2)
    sys.exit(main())
