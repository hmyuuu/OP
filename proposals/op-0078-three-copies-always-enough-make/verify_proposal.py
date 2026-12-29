#!/usr/bin/env python3
"""Verifier for: Are three copies always enough to make a Bell-diagonal state useful for metrology?

Default run : python3 -I -B verify_proposal.py
Candidate   : python3 -I -B verify_proposal.py --candidate FILE
              FILE = {"q": ["7/10","1/10","1/10","1/10"], "string": [0,0,4]}
              accepted iff q is a state, no string of length <= 3 is useful, and the string is useful.
Only the Python 3 standard library is used. All tests are exact or use directed rounding,
except the block marked "numerical".
"""
import json, random, sys
from fractions import Fraction as Fr
from itertools import combinations_with_replacement, product
from math import comb, factorial

SC = 10**60
PASS = 0


def check(name, ok):
    global PASS
    if not ok:
        print("FAIL", name)
        sys.exit(1)
    PASS += 1
    print("PASS %2d  %s" % (PASS, name))


# ---------------------------------------------------------------- Pauli-string gain
def ints(q):
    q = [Fr(x) for x in q]
    d = 1
    for x in q:
        d = d * x.denominator // __import__("math").gcd(d, x.denominator)
    return [int(x * d) for x in q], d


def site(q, k, n):
    """n sites that carry Pauli k: {(parity, mu(s), mu(sk)): multiplicity}"""
    b, c = [j for j in (1, 2, 3) if j != k]
    out = {}
    for i1 in range(n + 1):
        for i2 in range(n - i1 + 1):
            for i3 in range(n - i1 - i2 + 1):
                i4 = n - i1 - i2 - i3
                m = factorial(n) // (factorial(i1) * factorial(i2) * factorial(i3) * factorial(i4))
                key = ((i3 + i4) % 2, q[0]**i1 * q[k]**i2 * q[b]**i3 * q[c]**i4,
                       q[k]**i1 * q[0]**i2 * q[c]**i3 * q[b]**i4)
                out[key] = out.get(key, 0) + m
    return out


def pairs(q, s):
    D = {(0, 1, 1): 1}
    for k, n in zip((1, 2, 3), s):
        if n:
            E, N = site(q, k, n), {}
            for (p, x, y), m in D.items():
                for (p2, x2, y2), m2 in E.items():
                    key = ((p + p2) % 2, x * x2, y * y2)
                    N[key] = N.get(key, 0) + m * m2
            D = N
    return D


def gain(q, s):
    """((lo+,hi+),(lo-,hi-)): rigorous rational bounds on g+ and g- for the string s=(a,b,c)"""
    Q, d = ints(q)
    lo, cnt = [0, 0], [0, 0]
    for (p, x, y), m in pairs(Q, s).items():
        if x + y:
            a, r = divmod(m * (x - y)**2 * SC, x + y)
            lo[p] += a
            cnt[p] += r > 0
    dn = d**sum(s) * SC
    return tuple((Fr(lo[p], dn), Fr(lo[p] + cnt[p], dn)) for p in (0, 1))


def lohi(q, s):
    a, b = gain(q, s)
    return max(a[0], b[0]), max(a[1], b[1])


def strings(n):
    return [(a, b, n - a - b) for a in range(n + 1) for b in range(n - a + 1)]


def useless(q, n):          # certified: no string of length n is useful
    return all(lohi(q, s)[1] <= 1 for s in strings(n))


def werner(p):
    p = Fr(p)
    return [(1 + 3 * p) / 4] + [(1 - p) / 4] * 3


def judge(data):
    q = [Fr(x) for x in data["q"]]
    s = tuple(data["string"])
    if any(isinstance(x, float) for x in data["q"]):
        return False, "decimals are not exact"
    if len(q) != 4 or min(q) < 0 or sum(q) != 1:
        return False, "q is not a probability vector"
    if len(s) != 3 or any(type(x) is not int or x < 0 for x in s) or not 1 <= sum(s) <= 16:
        return False, "bad string"
    if sum(s) <= 3:
        return False, "string has length <= 3"
    for n in (1, 2, 3):
        if not useless(q, n):
            return False, "usefulness with %d cop%s is not excluded" % (n, "y" if n == 1 else "ies")
    if not lohi(q, s)[0] > 1:
        return False, "the string is not useful"
    return True, "COUNTEREXAMPLE: %d copies are useful, 3 copies are not" % sum(s)


# ---------------------------------------------------------------- dense definition of F_Q
def kron(A, B):
    return [[a * b for a in r for b in t] for r in A for t in B]


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def dense(vecs, lams, AR, AI, BR, BI):
    """F_Q and N=<A^2>+<B^2> from the definition. Real orthogonal vecs (index a*D+b)
    with squared norm nrm; A=AR+i AI, B=BR+i BI."""
    D = len(AR)

    def ap(Ma, Mb, v):
        out = [0] * (D * D)
        for a in range(D):
            for b in range(D):
                x = v[a * D + b]
                if x:
                    for c in range(D):
                        out[c * D + b] += Ma[c][a] * x
                        out[a * D + c] += Mb[c][b] * x
        return out
    Z = [[0] * D for _ in range(D)]
    F = N = Fr(0)
    for t, v in enumerate(vecs):
        nt = sum(x * x for x in v)
        R, I = ap(AR, BR, v), ap(AI, BI, v)
        for s, u in enumerate(vecs):
            if lams[s] + lams[t]:
                ns = sum(x * x for x in u)
                h = sum(x * y for x, y in zip(u, R))**2 + sum(x * y for x, y in zip(u, I))**2
                F += 2 * (lams[s] - lams[t])**2 / (lams[s] + lams[t]) * Fr(h) / (ns * nt)
        for M1, M2 in ((AR, Z), (AI, Z), (Z, BR), (Z, BI)):
            N += lams[t] * Fr(sum(x * x for x in ap(M1, M2, v))) / nt
    return F, N


def copies(vecs, lams, n):
    """n copies, reordered to A1..An B1..Bn"""
    V, L = [[1]], [Fr(1)]
    D = 1
    for _ in range(n):
        W, K = [], []
        for v, l in zip(V, L):
            for u, m in zip(vecs, lams):
                w = [0] * (4 * D * D)
                for a, b, c, d in product(range(D), range(D), (0, 1), (0, 1)):
                    w[(2 * a + c) * 2 * D + 2 * b + d] = v[a * D + b] * u[2 * c + d]
                W.append(w)
                K.append(l * m)
        V, L, D = W, K, 2 * D
    return V, L


BELL = [[1, 0, 0, 1], [0, 1, 1, 0], [0, -1, 1, 0], [1, 0, 0, -1]]   # Phi_I, X, Y, Z
PR = {0: [[1, 0], [0, 1]], 1: [[0, 1], [1, 0]], 2: [[0, 0], [0, 0]], 3: [[1, 0], [0, -1]]}
Y0 = [[0, -1], [1, 0]]      # sigma_y = i * Y0


def pauli(k):
    """real and imaginary part of a Pauli string"""
    M, ny = [[1]], 0
    for x in k:
        M = kron(M, Y0 if x == 2 else PR[x])
        ny += x == 2
    z = [[0] * len(M) for _ in M]
    if ny % 2 == 0:
        return [[(-1)**(ny // 2) * x for x in r] for r in M], z
    return z, [[(-1)**(ny // 2) * x for x in r] for r in M]


def tr_(M):
    return [list(r) for r in zip(*M)]


# ---------------------------------------------------------------- noisy pure state family
# rho = (1-2e)|psi><psi| + e(|01><01|+|10><10|), psi = C|00>+S|11>, C=(1-t^2)/(1+t^2), S=2t/(1+t^2)
class Fam:
    def __init__(self, e, t):
        e, t = Fr(e), Fr(t)
        a, b = t.numerator, t.denominator
        self.C, self.S, self.q = b * b - a * a, 2 * a * b, a * a + b * b
        self.lam = [[1 - 2 * e, Fr(0)], [e, e]]
        self.vec = [[[self.C, self.S], [-self.S, self.C]], [[self.q, 0], [0, self.q]]]
        w = 1 - 2 * e
        c, s = Fr(self.C, self.q), Fr(self.S, self.q)
        self.p = [w * c * c + e, w * s * s + e]        # both marginals
        self.c = w * c * s

    def types(self, f):
        T = []
        for a in (0, 1):
            V, L, V2, L2 = self.vec[a], self.lam[a], self.vec[a ^ f], self.lam[a ^ f]
            for i, j in product((0, 1), repeat=2):
                if L2[i] + L[j]:
                    A = [V2[i][z ^ f] * V[j][z] for z in (0, 1)]
                    B = [V2[i][y ^ a] * V[j][y ^ a] for y in (0, 1)]
                    T.append((A, B, L2[i], L[j]))
        return T

    def rows(self, f, r, j):
        """j singlet pairs and r symmetric sites, all with flip f"""
        T, out = self.types(f), {(1, (1,), (1,), Fr(1), Fr(1)): 1}
        pt = {}
        for (a, b, x, y), (a2, b2, x2, y2) in product(T, T):
            k = (a[0] * a2[1] - a[1] * a2[0], b[0] * b2[1] - b[1] * b2[0], x * x2, y * y2)
            if k[0] or k[1]:
                pt[k] = pt.get(k, 0) + 1
        for _ in range(j):
            new = {}
            for (o, A, B, x, y), m in out.items():
                for (a, b, x2, y2), m2 in pt.items():
                    key = (1, (A[0] * a,), (B[0] * b,), x * x2, y * y2)
                    new[key] = new.get(key, 0) + m * m2
            out = new
        res = []
        for cb in combinations_with_replacement(range(len(T)), r):
            mu = factorial(r)
            for t in set(cb):
                mu //= factorial(cb.count(t))
            A, B, x, y = [1], [1], Fr(1), Fr(1)
            for t in cb:
                a, b, x2, y2 = T[t]
                A = [(A[i] * a[0] if i < len(A) else 0) + (A[i - 1] * a[1] if i else 0) for i in range(len(A) + 1)]
                B = [(B[i] * b[0] if i < len(B) else 0) + (B[i - 1] * b[1] if i else 0) for i in range(len(B) + 1)]
                x, y = x * x2, y * y2
            for (o, A0, B0, x0, y0), m in out.items():
                res.append((mu * m, [A0[0] * v for v in A], [B0[0] * v for v in B], x * x0, y * y0))
        return res

    def form(self, n, m, j1, j2, up=True):
        """Integer matrix of N - F_Q/4 on one symmetry block, scaled by a positive constant.
        up=True rounds F_Q up (lower bound on the form); up=False rounds F_Q down."""
        r1, r2 = m - 2 * j1, n - m - 2 * j2
        d = (r1 + 1) * (r2 + 1)
        scale = SC * self.q**(4 * n)
        M = [[0] * (2 * d) for _ in range(2 * d)]
        R2 = self.rows(0, r2, j2)
        for m1, A1, B1, x1, y1 in self.rows(1, r1, j1):
            for m2, A2, B2, x2, y2 in R2:
                x, y = x1 * x2, y1 * y2
                if x == y:
                    continue
                w = m1 * m2 * (x - y)**2 / (2 * (x + y)) * SC
                w = -((-w.numerator) // w.denominator) if up else w.numerator // w.denominator
                v = [a * b for a in A1 for b in A2] + [a * b for a in B1 for b in B2]
                nz = [i for i, z in enumerate(v) if z]
                for i in nz:
                    for k in nz:
                        M[i][k] -= w * v[i] * v[k]
        p0, p1 = self.p
        for side in (0, 1):
            for u in range(r1 + 1):
                for w in range(r2 + 1):
                    t = lambda uu: p1**(uu + w) * p0**(r1 + r2 - uu - w)
                    nv = (2 * p0 * p1)**(j1 + j2) * comb(r1, u) * comb(r2, w) * (t(u) + t(r1 - u)) / 2 * scale
                    nv = nv.numerator // nv.denominator if up else -((-nv.numerator) // nv.denominator)
                    i = side * d + u * (r2 + 1) + w
                    M[i][i] += nv
        return M

    def certified_useless(self, n):
        for m in range(n + 1):
            for j1 in range(m // 2 + 1):
                for j2 in range((n - m) // 2 + 1):
                    if not posdef(self.form(n, m, j1, j2)):
                        return False
        return True

    def swap_useful(self, n):
        """A = B = |0..0><1..1| + h.c."""
        M = self.form(n, n, 0, 0, up=False)
        v = [int(i in (0, n)) for i in range(n + 1)] * 2
        return sum(v[i] * v[k] * M[i][k] for i in range(2 * n + 2) for k in range(2 * n + 2)) < 0


def posdef(M):
    """Exact test: all leading principal minors are positive (Bareiss)."""
    M = [r[:] for r in M]
    prev, n = 1, len(M)
    for k in range(n):
        if M[k][k] <= 0:
            return False
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return True


# ---------------------------------------------------------------- default run
def main():
    rng = random.Random(78)
    print("A. The Pauli-string formula against the definition of F_Q (exact)")
    qs = [werner("3/5"), [Fr(6, 10), Fr(25, 100), Fr(1, 10), Fr(5, 100)]]
    ok = True
    for q in qs:
        for n in (1, 2):
            V, L = copies(BELL, q, n)
            for k in product(range(4), repeat=n):
                if n == 2 and (k[0] > k[1]):
                    continue
                AR, AI = pauli(k)
                s = tuple(k.count(x) for x in (1, 2, 3))
                for sg in (1, -1):
                    BR = [[sg * x for x in r] for r in tr_(AR)]
                    BI = [[sg * x for x in r] for r in tr_(AI)]
                    F, N = dense(V, L, AR, AI, BR, BI)
                    if sum(s) == 0:
                        ok &= F == 0
                    else:
                        lo, hi = gain(q, s)[0 if sg == 1 else 1]
                        ok &= N == 2 and lo <= F / 8 <= hi
    check("F_Q/8 equals g+ or g- for every Pauli string on 1 and 2 copies (two states)", ok)
    ok = True
    for q in qs:
        for n in (1, 2):
            V, L = copies(BELL, q, n)
            top = max(lohi(q, s)[1] for m in range(1, n + 1) for s in strings(m))
            for _ in range(4 if n == 1 else 2):
                D = 2**n
                X = [[[rng.randint(-5, 5) for _ in range(D)] for _ in range(D)] for _ in range(4)]
                sym = lambda M: [[M[i][j] + M[j][i] for j in range(D)] for i in range(D)]
                asy = lambda M: [[M[i][j] - M[j][i] for j in range(D)] for i in range(D)]
                F, N = dense(V, L, sym(X[0]), asy(X[1]), sym(X[2]), asy(X[3]))
                ok &= F <= 4 * N * top
    check("random Hermitian A, B never beat the best Pauli string (12 exact tests)", ok)

    print("B. Two-qubit Werner states (exact brackets)")
    p1 = lambda p: 4 * Fr(p)**2 - 1 - Fr(p)
    check("1 copy: threshold (1+sqrt17)/8 lies in (0.64038, 0.64039)",
          p1("0.64038") < 0 < p1("0.64039") and useless(werner("0.64038"), 1) and lohi(werner("0.64039"), (0, 0, 1))[0] > 1)
    check("2 copies: threshold lies in (0.63255, 0.63256)",
          useless(werner("0.63255"), 2) and lohi(werner("0.63256"), (0, 0, 2))[0] > 1)
    check("3 copies: threshold lies in (0.61021, 0.61022)",
          useless(werner("0.61021"), 3) and lohi(werner("0.61022"), (0, 0, 3))[0] > 1)
    P = Fr("0.61022")
    W = werner(P)
    check("strings of length 4..9 are useless at p = 0.61022", all(lohi(W, (0, 0, m))[1] < 1 for m in range(4, 10)))
    # s_m = (1 + p^m - g+)/2 ; s_m >= p^m for 10 <= m <= 19, then s_{m+k} >= s_m s_k
    check("tail bound s_m >= p^m for m = 10..19, hence all m >= 10 are useless",
          all((1 + P**m - gain(W, (0, 0, m))[0][1]) / 2 >= P**m for m in range(10, 20)))
    h = lambda x, y: Fr(x * y, x + y)
    check("harmonic inequality h(ux,vy)+h(vx,uy) >= 4uv/(u+v) h(x,y) on 500 samples",
          all(h(u * x, v * y) + h(v * x, u * y) >= Fr(4 * u * v, u + v) * h(x, y)
              for u, v, x, y in ([rng.randint(1, 99) for _ in range(4)] for _ in range(500))))

    print("C. Two and three copies are really needed (exact)")
    check("Werner p = 0.635: useless with 1 copy, useful with 2",
          useless(werner("0.635"), 1) and lohi(werner("0.635"), (0, 0, 2))[0] > 1)
    check("Werner p = 0.62: useless with 1 and 2 copies, useful with 3",
          useless(werner("0.62"), 1) and useless(werner("0.62"), 2) and lohi(werner("0.62"), (0, 0, 3))[0] > 1)
    q = [Fr(x, 1000) for x in (680, 150, 100, 70)]
    print("         gains of q = (0.68,0.15,0.10,0.07), length 1..6:",
          ["%.5f" % max(lohi(q, s)[1] for s in strings(n)) for n in range(1, 7)])
    check("that state is useless with 1 to 6 copies but entangled", all(useless(q, n) for n in range(1, 7)) and q[0] > Fr(1, 2))

    print("D. General two-qubit states: no finite number is enough (exact examples)")
    f = Fam("1/100", "3/500")
    ok = True
    for n, m in ((1, 0), (1, 1), (2, 0), (2, 1), (2, 2)):
        V, L = copies([[f.C, 0, 0, f.S], [-f.S, 0, 0, f.C], [0, 1, 0, 0], [0, 0, 1, 0]], [Fr(98, 100), Fr(0), Fr(1, 100), Fr(1, 100)], n)
        d = (m + 1) * (n - m + 1)
        v = [rng.randint(-9, 9) for _ in range(2 * d)]
        D = 2**n
        mats = []
        for side in (0, 1):
            M = [[0] * D for _ in range(D)]
            for z in range(D):
                bits = [(z >> (n - 1 - i)) & 1 for i in range(n)]
                u, w = sum(bits[:m]), sum(bits[m:])
                M[z ^ (((1 << m) - 1) << (n - m))][z] = v[side * d + u * (n - m + 1) + w]
            mats.append(M)
        # split into symmetric and antisymmetric part: F and N add up
        F = N = Fr(0)
        for sg in (1, -1):
            A, B = [[[Fr(M[i][j] + sg * M[j][i], 2) for j in range(D)] for i in range(D)] for M in mats]
            Z = [[0] * D for _ in range(D)]
            x = dense(V, L, A, Z, B, Z) if sg == 1 else dense(V, L, Z, A, Z, B)
            F, N = F + x[0], N + x[1]
        sc = Fr(1, SC * f.q**(4 * n))
        val = [sum(v[i] * v[k] * M[i][k] for i in range(2 * d) for k in range(2 * d)) * sc
               for M in (f.form(n, m, 0, 0, True), f.form(n, m, 0, 0, False))]
        ok &= val[0] <= N - F / 4 <= val[1] and val[1] - val[0] < Fr(1, 10**40)
    check("block formula for N - F_Q/4 agrees with the definition (1 and 2 copies)", ok)
    g = Fam("1/100", "31/5000")
    check("t = 31/5000: no A, B (even with ancillas) is useful with 1, 2 or 3 copies", all(g.certified_useless(n) for n in (1, 2, 3)))
    check("t = 31/5000: 4 copies are useful (with ancilla qubits)", g.swap_useful(4))
    check("t = 3/500: useless with 4 copies, hence with 1 to 4", f.certified_useless(4))
    check("t = 3/500: 5 copies are useful (with ancilla qubits)", f.swap_useful(5))
    ok = True
    for x, n in (("1.1", 30), ("1.02", 80), ("1.005", 300)):    # e -> 0 along S = x e
        e = Fr(1, 10**6)
        w = Fam(e, Fr(x) * e / 2)
        P11 = w.p[1] - e
        ok &= w.c**(2 * n) > 16 * (e + P11)**(2 * n)
    check("sufficient condition c^2 > 16^(1/N)(P01+P11)(P10+P11) met at x = 1.1, 1.02, 1.005", ok)

    print("E. Numerical scan (floating point, not a proof)")
    st, worst, bad, H = 0, [0.0] * 7, 0, 24
    for a in range(H // 2 + 1, H + 1):
        for b in range(H - a + 1):
            for c in range(min(b, H - a - b) + 1):
                d = H - a - b - c
                if d > c:
                    continue
                Q = [a / H, b / H, c / H, d / H]
                st += 1
                gs = []
                for n in range(1, 7):
                    top = 0
                    for s in strings(n):
                        r = [0.0, 0.0]
                        for (p, x, y), m in pairs(Q, s).items():
                            if x + y > 0:
                                r[p] += m * (x - y)**2 / (x + y)
                        top = max(top, *r)
                    gs.append(top)
                    if n == 3 and max(gs) > 1:
                        break
                if len(gs) == 6:
                    bad += max(gs[3:]) > 1 + 1e-9
                    worst = [max(u, v) for u, v in zip(worst, [0.0] + gs)]
    print("         %d entangled grid states; best gain when 3 copies fail, n = 4,5,6:" % st, ["%.5f" % x for x in worst[4:]])
    check("no grid state needs 4, 5 or 6 copies", bad == 0)

    print("F. Negative controls (all must be rejected)")
    neg = [("float data", {"q": [0.7, 0.1, 0.1, 0.1], "string": [0, 0, 4]}),
           ("sum is not 1", {"q": ["7/10", "1/10", "1/10", "1/5"], "string": [0, 0, 4]}),
           ("negative weight", {"q": ["9/10", "1/10", "1/10", "-1/10"], "string": [0, 0, 4]}),
           ("string of length 3", {"q": ["7/10", "1/10", "1/10", "1/10"], "string": [0, 0, 3]}),
           ("negative string entry", {"q": ["7/10", "1/10", "1/10", "1/10"], "string": [5, 0, -1]}),
           ("string too long", {"q": ["7/10", "1/10", "1/10", "1/10"], "string": [0, 0, 17]}),
           ("useful with 1 copy", {"q": ["9/10", "1/30", "1/30", "1/30"], "string": [0, 0, 4]}),
           ("Werner p=0.62, useful with 3", {"q": [str(x) for x in werner("0.62")], "string": [0, 0, 4]}),
           ("Werner p=0.61, 5 copies", {"q": [str(x) for x in werner("0.61")], "string": [0, 0, 5]}),
           ("near-tie rank-3 state", {"q": ["57/100", "36/100", "4/100", "3/100"], "string": [0, 0, 6]}),
           ("separable state", {"q": ["1/2", "3/10", "1/5", "0"], "string": [1, 1, 2]})]
    for name, data in neg:
        ok, why = judge(data)
        check("rejected: %s (%s)" % (name, why), not ok)
    check("rejected: t = 3/500 is not certified useless with 5 copies", not f.certified_useless(5))
    check("rejected: indefinite matrix fails the positivity test", not posdef([[1, 2], [2, 1]]))
    print("ALL %d CHECKS PASSED. The open question is not decided by this run." % PASS)


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--candidate":
        with open(sys.argv[2]) as fh:
            good, msg = judge(json.load(fh))
        print(("ACCEPTED: " if good else "REJECTED: ") + msg)
        sys.exit(0 if good else 1)
    if len(sys.argv) != 1:
        sys.exit(__doc__)
    main()
