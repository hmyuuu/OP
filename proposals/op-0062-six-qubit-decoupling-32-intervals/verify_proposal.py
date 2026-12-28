#!/usr/bin/env python3
"""Verifier for: Can six qubits be decoupled in fewer than 32 intervals?

Python 3 standard library only, single thread, exact rational arithmetic (no floating point).
  python3 -I verify_proposal.py                    default checks, exit 0 if all pass
  python3 -I verify_proposal.py --candidate FILE   exact test of a proposed six-qubit scheme

Candidate file (JSON):
  {"weights": ["1/32", ...], "quaternions": [[[q0,q1,q2,q3], ... six ...], ... one row per interval ...]}
Entries are integers or strings such as "3/5". A quaternion q stands for the unitary
U = (q0 I - i(q1 X + q2 Y + q3 Z))/|q|; only |q|^2 is needed, so q need not be normalised.

PROVED here: the printed schemes decouple exactly; the finite steps used in the lower bounds.
NOT decided here: whether a six-qubit scheme with 20 to 31 intervals exists.
"""
import itertools, json, sys
from fractions import Fraction as Q

FAILED = []
def check(name, ok, info=""):
    print(("PASS  " if ok else "FAIL  ") + name + (f"  [{info}]" if info else ""))
    if not ok: FAILED.append(name)

# ------------------------------------------------ rotations, computed from the 2x2 matrices themselves
class G:                                             # Gaussian rational a + ib
    __slots__ = ("a", "b")
    def __init__(s, a, b=0): s.a, s.b = a, b
    def __add__(s, o): return G(s.a + o.a, s.b + o.b)
    def __mul__(s, o): return G(s.a*o.a - s.b*o.b, s.a*o.b + s.b*o.a)
    def conj(s): return G(s.a, -s.b)
def mm(A, B): return [[A[i][0]*B[0][j] + A[i][1]*B[1][j] for j in (0, 1)] for i in (0, 1)]
SIG = [[[G(0), G(1)], [G(1), G(0)]], [[G(0), G(0, -1)], [G(0, 1), G(0)]], [[G(1), G(0)], [G(0), G(-1)]]]
MEMO = {}
def rotation(q):
    """9 numbers R_ab = tr(sigma_a U^+ sigma_b U)/2 for the unitary of quaternion q"""
    q = tuple(q)
    if q not in MEMO:
        w, x, y, z = q; n = Q(sum(c*c for c in q))
        if n == 0: raise ValueError("zero quaternion")
        U = [[G(w, -z), G(-y, -x)], [G(y, -x), G(w, z)]]
        D = [[U[j][i].conj() for j in (0, 1)] for i in (0, 1)]
        out = []
        for a in range(3):
            for b in range(3):
                M = mm(SIG[a], mm(D, mm(SIG[b], U))); t = M[0][0] + M[1][1]
                assert t.b == 0; out.append(t.a / (2*n))
        MEMO[q] = tuple(out)
    return MEMO[q]
def projector(q):
    """16 entries of q q^T/|q|^2: second, independent form of the same condition"""
    n = Q(sum(c*c for c in q)); return tuple(a*b/n for a in q for b in q)

def residuals(p, S):
    """(local terms cancel, pair terms cancel) for all single- and two-qubit Hamiltonians"""
    n = len(S[0]); R = [[rotation(q) for q in row] for row in S]
    loc = all(sum(pj*r[i][m] for pj, r in zip(p, R)) == 0 for i in range(n) for m in range(9))
    pair = True
    for i, k in itertools.combinations(range(n), 2):
        W = {}
        for pj, r in zip(p, R): W[r[i], r[k]] = W.get((r[i], r[k]), 0) + pj
        if any(sum(w*A[m]*B[l] for (A, B), w in W.items()) != 0 for m in range(9) for l in range(9)): pair = False; break
    return loc, pair
def projector_test(p, S):
    """sum_j p_j P_ij (x) P_kj = I_16/16 for every pair i<k"""
    n = len(S[0]); P = [[projector(q) for q in row] for row in S]
    for i, k in itertools.combinations(range(n), 2):
        W = {}
        for pj, r in zip(p, P): W[r[i], r[k]] = W.get((r[i], r[k]), 0) + pj
        for m in range(16):
            for l in range(16):
                if sum(w*A[m]*B[l] for (A, B), w in W.items()) != (Q(1, 16) if m % 5 == 0 and l % 5 == 0 else 0): return False
    return True
def is_scheme(p, S):
    if not p or len(p) != len(S) or any(x <= 0 for x in p) or sum(p) != 1: return False
    if len({len(r) for r in S}) != 1 or any(all(c == 0 for c in q) for r in S for q in r): return False
    a = residuals(p, S) == (True, True); b = projector_test(p, S)
    assert a == b, "the two independent tests disagree"
    return a

# ------------------------------------------------ explicit schemes
E4 = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]          # I, X, Y, Z
def par(x): return bin(x).count("1") % 2
def linear(pairs, m): return [[2*par(k & a) + par(k & b) for a, b in pairs] for k in range(2**m)]
def frames(T): return [[E4[s] for s in row] for row in T]
L16 = [(1, 2), (4, 8), (5, 10), (6, 11), (7, 9)]
L32 = [(1, 2), (4, 8), (5, 10), (6, 16), (7, 18), (9, 17), (11, 20), (13, 19), (14, 23)]
def rank(M):
    M = [list(map(Q, r)) for r in M]; r = 0
    for c in range(len(M[0]) if M else 0):
        piv = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]
        for i in range(r + 1, len(M)):
            if M[i][c] != 0:
                f = M[i][c] / M[r][c]; M[i] = [x - f*y for x, y in zip(M[i], M[r])]
        r += 1
    return r
def features(S): return [[1] + [x for q in row for x in rotation(q)] for row in S]

def qmul(p, q):
    a, b, c, d = p; w, x, y, z = q
    return (a*w-b*x-c*y-d*z, a*x+b*w+c*z-d*y, a*y-b*z+c*w+d*x, a*z+b*y-c*x+d*w)

# ------------------------------------------------ exhaustive small case: 4 spins, ZZ and Z terms only, sign flips
def solve_unique(cols, rhs):
    """solution of an independent-column rational system, or None (dependent or inconsistent)"""
    n = len(cols); M = [[Q(c[i]) for c in cols] + [Q(rhs[i])] for i in range(len(rhs))]; r = 0
    for c in range(n):
        piv = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if piv is None: return None
        M[r], M[piv] = M[piv], M[r]; d = M[r][c]; M[r] = [x/d for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0: f = M[i][c]; M[i] = [x - f*y for x, y in zip(M[i], M[r])]
        r += 1
    return None if any(row[-1] != 0 for row in M[r:]) else [M[i][-1] for i in range(n)]
def binary_minimum(n, kmax):
    """fewest intervals of any length for n spins with Z and ZZ terms. A smallest support has independent
    columns, and a global flip pattern may be moved to the first interval, so the search is complete."""
    pts = list(itertools.product((1, -1), repeat=n))
    col = {s: [1] + list(s) + [s[i]*s[j] for i, j in itertools.combinations(range(n), 2)] for s in pts}
    rhs = [1] + [0]*(len(col[pts[0]]) - 1); tried = 0
    for k in range(1, kmax + 1):
        for rest in itertools.combinations(pts[1:], k - 1):
            tried += 1; x = solve_unique([col[pts[0]]] + [col[s] for s in rest], rhs)
            if x and all(v > 0 for v in x): return k, tried
    return None, tried

def main():
    print("== A. Known schemes, exact (two independent tests each) ==")
    S5, S9 = frames(linear(L16, 4)), frames(linear(L32, 5)); S6 = [r[:6] for r in S9]
    u16, u32 = [Q(1, 16)]*16, [Q(1, 32)]*32
    check("5 qubits, 16 equal intervals", is_scheme(u16, S5))
    check("6 qubits, 32 equal intervals (the benchmark)", is_scheme(u32, S6))
    check("9 qubits, 32 equal intervals", is_scheme(u32, S9))

    print("== B. The tests also handle unequal lengths and non-Pauli unitaries ==")
    sw = [0, 2, 3, 1]; T = linear(L16[:3], 4); T2 = [[r[0], r[1], sw[r[2]]] for r in T]
    mix, ww = {}, None
    for t, w in ((T, Q(1, 48)), (T2, Q(2, 48))):
        for r in t: mix[tuple(r)] = mix.get(tuple(r), 0) + w
    ww = list(mix.values())
    check("3 qubits, unequal interval lengths", len(set(ww)) > 1 and is_scheme(ww, frames(list(mix))), f"{len(ww)} intervals, lengths " + ", ".join(sorted({str(x) for x in ww})))
    tilt = [(1, 0, 0, 0), (3, 4, 0, 0), (1, 2, 2, 0), (2, 1, 3, 5)]
    S2 = [[E4[a], qmul(tilt[a], E4[b])] for a in range(4) for b in range(4)]
    check("2 qubits, 16 intervals with rational non-Pauli rotations", is_scheme(u16, S2))

    print("== C. Finite steps of the lower bounds ==")
    check("n=6 benchmark: function space has dimension 1 + 3*6 = 19", rank(features(S6)) == 19)
    check("n=5 scheme: function space has dimension 1 + 3*5 = 16, equal to N", rank(features(S5)) == 16)
    r2 = [[x*y for x in projector(a) for y in projector(b)] for a, b in S2]
    check("two-qubit scheme: 16 independent product operators, so N >= 16", rank(r2) == 16)
    check("equality N = 19 would need every pair time 1/16 = m/19: impossible", all(16*m != 19 for m in range(20)))
    # Pauli schemes: a = number of qubits with equal label in intervals j and l
    val = Q(6*5, 16) - 2*Q(6, 4) + 2                      # E[(a-1)(a-2)] = E[a(a-1)] - 2E[a] + 2
    check("Pauli schemes: mean of (a-1)(a-2) is 7/8", val == Q(7, 8))
    check("  same mean, measured from every interval of the benchmark", all(sum(w*(k-1)*(k-2) for w, k in
          ((Q(1, 32), sum(x == y for x, y in zip(r, s))) for s in S6)) == Q(7, 8) for r in S6))
    check("  (a-1)(a-2) >= 0 for a = 0..6 and equals 20 at a = 6", all((a-1)*(a-2) >= 0 for a in range(7)) and 5*4 == 20)
    cap = val / 20
    check("  so every interval fraction is at most 7/160 and N >= 23", cap == Q(7, 160) and 22*cap < 1 <= 23*cap)

    print("== D. Small case, exhaustive and exact ==")
    k, tried = binary_minimum(4, 8)
    check("4 spins with Z and ZZ terms, sign flips, any lengths: minimum is 8", k == 8, f"{tried} supports tried; counting bound is 5")
    k3, _ = binary_minimum(3, 4); check("3 spins: minimum is 4, equal to the counting bound", k3 == 4)

    print("== E. Negative controls (each must be rejected) ==")
    check("reject the benchmark with one interval removed", not is_scheme([Q(1, 31)]*31, S6[1:]))
    check("reject 16 intervals with a repeated sixth qubit", not is_scheme(u16, [r + [r[0]] for r in S5]))
    six = [r + [E4[0]] for r in S5]
    check("reject 16 intervals with an untouched sixth qubit", not is_scheme(u16, six))
    check("  ... it cancels every pair term and fails only on the local terms", residuals(u16, six) == (False, True))
    bad = [list(r) for r in S6]; bad[5][2] = E4[(E4.index(bad[5][2]) + 1) % 4]
    check("reject one wrong Pauli label", not is_scheme(u32, bad))
    til = [list(r) for r in S6]; til[7][3] = (1000, 1, 0, 0)
    check("reject one frame tilted by about 0.002 rad", not is_scheme(u32, til))
    w = list(u32); w[0] += Q(1, 10**9); w[1] -= Q(1, 10**9)
    check("reject lengths changed by 1e-9", not is_scheme(w, S6))
    check("reject a zero-length interval", not is_scheme([Q(0)] + [Q(1, 31)]*31, S6))
    check("reject lengths that do not add to 1", not is_scheme([Q(1, 31)]*32, S6))
    check("reject 19 rows of the benchmark", not is_scheme([Q(1, 19)]*19, S6[:19]))
    print("\nOpen question NOT decided here: whether N = 20,...,31 is possible for six qubits.")
    print("RESULT:", "ALL CHECKS PASSED" if not FAILED else f"{len(FAILED)} FAILED"); return 1 if FAILED else 0

def candidate(path):
    d = json.load(open(path))
    if any(isinstance(x, (float, bool)) for x in d["weights"] + [c for r in d["quaternions"] for q in r for c in q]):
        print("use integers or fraction strings, not floats"); return 1
    p = [Q(x) for x in d["weights"]]; S = [[tuple(Q(c) for c in q) for q in r] for r in d["quaternions"]]
    if any(len(r) != 6 or any(len(q) != 4 for q in r) for r in S): print("need six quaternions per interval"); return 1
    ok = is_scheme(p, S); print("exact six-qubit decoupling scheme:", ok, "| intervals:", len(p), "| beats 32:", ok and len(p) < 32)
    return 0 if ok and len(p) < 32 else 1
if __name__ == "__main__":
    sys.exit(candidate(sys.argv[2]) if len(sys.argv) == 3 and sys.argv[1] == "--candidate" else main())
