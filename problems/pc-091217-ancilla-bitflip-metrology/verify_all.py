#!/usr/bin/env python3
"""Exact checks for OP-0041 / PC-91217 (one noiseless memory qubit, bit-flip noise p=1/10).

Python 3 standard library only, one thread.  All PASS lines are decided in rational
arithmetic.  Floats occur in two places only: they propose certificate slopes, which are
then checked exactly, and they produce lines marked DIAGNOSTIC, which prove nothing.
Contributor: Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
"""
import cmath
import json
import math
import random
import sys
from fractions import Fraction as Q
from itertools import product
from math import factorial

ETA = Q(4, 5)            # eta = 1-2p
C_ALL, C_CODE = Q(1413, 100), Q(1166, 100)
C_LOW = Q(1088395, 100000)

# Lower-bound protocol, one row per block:
# duration/10^4, Re ck, Im ck, Re cs, Im cs (all /10^3), tan(arg b/2)*10^3, tan(omega/2)*10^4
ROWS = json.loads("""
[[3, -18490, -2283, 25, -22, 333, 2],[4, -9730, -1301, 33, -28, 330, 4],[7, -6815, -1050, 38, -33,
302, 11],[12, -4629, -656, 44, -37, 292, 3],[18, -3397, -377, 50, -42, 302, -9],[23, -2648, -280,
55, -46, 292, -9],[30, -2133, -258, 59, -50, 300, -2],[37, -1780, -222, 63, -54, 305, 0],[45, -1501,
-180, 67, -57, 303, -2],[54, -1288, -159, 71, -61, 300, 0],[64, -1119, -135, 75, -64, 297, -1],[75,
-981, -118, 79, -67, 299, -1],[86, -868, -104, 82, -70, 300, -1],[98, -774, -95, 86, -73, 302,
0],[111, -693, -84, 89, -76, 301, 0],[124, -623, -77, 93, -80, 301, 0],[138, -563, -69, 97, -83,
302, 0],[152, -510, -61, 100, -86, 302, -1],[165, -462, -57, 104, -89, 302, 0],[178, -421, -50, 108,
-92, 302, -1],[191, -383, -46, 112, -96, 302, -1],[203, -349, -43, 116, -99, 302, 0],[214, -318,
-39, 120, -103, 302, 0],[223, -288, -35, 124, -106, 303, -1],[231, -261, -31, 129, -110, 303,
-1],[237, -235, -28, 133, -114, 304, -1],[241, -210, -25, 138, -119, 303, 0],[247, -187, -22, 143,
-123, 305, -1],[243, -164, -16, 148, -129, 309, -4],[241, -141, -20, 155, -132, 299, 3],[238, -118,
-18, 162, -137, 296, 4],[233, -84, -118, 190, -111, 94, 121],[213, -35, -481, 208, -5, -510,
543],[220, 5, -566, 212, 26, -708, 650],[196, 45, -598, 218, 50, -849, 698],[195, -261, 614, 36,
-232, 1872, -784],[197, -206, 586, 24, -244, 2000, -738],[196, -160, 567, 6, -257, 2226, -706],[193,
-121, 554, -18, -267, 2583, -686],[193, -83, 532, -45, -275, 3039, -657],[201, 1, -522, 286, 53,
-591, 642],[201, 32, -489, 287, 93, -682, 608],[192, -53, 466, -57, -309, 2572, -584],[192, -22,
439, -109, -306, 3315, -551],[192, 7, 412, -167, -292, 4724, -518],[192, 33, 386, -229, -262, 8660,
-486],[203, 67, -345, 352, 74, -438, 440],[192, 67, 321, -281, -245, 11044, -407],[205, 99, -271,
356, 146, -489, 353],[190, 103, 239, -341, -207, 15920, -307],[190, 123, 193, -407, -68, -10208,
-251],[188, 144, 151, -415, 103, -3561, -200],[183, 166, 106, -328, 300, -1889, -143],[175, 189, 59,
-92, 455, -1052, -85],[163, 227, 42, 87, 484, -738, -63],[167, 258, -23, 162, -492, 665, 38],[136,
291, -15, 541, 83, -103, 25],[128, 332, -7, -13, 581, -1066, 17],[132, 362, -15, -512, -336, 3122,
19],[109, 410, 11, 642, 135, -90, -11],[107, 461, -3, -654, -257, 5326, 0],[89, 514, -22, 736, -173,
85, 25],[73, 606, -4, 602, 580, -449, 25],[77, 610, 21, -763, 392, -4826, 16],[64, 697, -8, -374,
-862, 1526, 3],[53, 857, 9, 1011, -390, 182, 2],[50, 862, -23, -969, 559, -3534, -2],[37, 1123, -5,
-305, 1314, -1201, -10],[35, 1168, -107, 1239, -691, 313, -9],[28, 1397, 186, -1637, 177, -22160,
-20],[22, 1701, 44, -1147, -1552, 1703, 28],[20, 1928, -166, 1451, -1631, 316, 76],[16, 2312, -20,
1872, 1754, -439, 22],[11, 2966, -705, -3294, -241, 42723, 44],[6, 4446, -987, -2570, 4043, -1506,
7],[3, 6606, -1887, 1124, 6992, -574, -26],[3, 6504, -2474, 7004, 2287, 67, -33],[3, 7229, -1551,
6776, -4240, 434, -28],[2, 9326, 370, 909, -9600, 733, 36],[1, 14911, 5177, -12907, -6522, 1359,
89]]
""")


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def passed(msg):
    print("PASS ", msg, flush=True)


def rejected(name, fn):
    try:
        fn()
    except ValueError as e:
        print("PASS  negative control [%s] rejected: %s" % (name, e), flush=True)
    else:
        raise RuntimeError("negative control accepted: " + name)


# ---------------------------------------------------------------- Gaussian rationals
class G:
    __slots__ = ("r", "i")

    def __init__(self, r, i=0):
        self.r, self.i = Q(r), Q(i)

    def __add__(a, b): return G(a.r+b.r, a.i+b.i)
    def __sub__(a, b): return G(a.r-b.r, a.i-b.i)
    def __mul__(a, b): return G(a.r*b.r-a.i*b.i, a.r*b.i+a.i*b.r)
    def __eq__(a, b): return a.r == b.r and a.i == b.i
    def bar(a): return G(a.r, -a.i)

    def inv(a):
        n = a.r*a.r+a.i*a.i
        return G(a.r/n, -a.i/n)


O, I1 = G(0), G(1)


def phase(t):            # e^{i x} with t = tan(x/2)
    return G((1-t*t)/(1+t*t), 2*t/(1+t*t))


def mul(A, *rest):
    for B in rest:
        cols = list(zip(*B))
        A = [[sum((x*y for x, y in zip(r, c)), O) for c in cols] for r in A]
    return A


def add(*M): return [[sum(e, O) for e in zip(*rs)] for rs in zip(*M)]
def sc(c, A):
    c = c if isinstance(c, G) else G(c)
    return [[c*a for a in r] for r in A]
def sub(A, B): return add(A, sc(-1, B))
def dag(A): return [[a.bar() for a in c] for c in zip(*A)]
def had(A, B): return [[a*b for a, b in zip(r, s)] for r, s in zip(A, B)]
def tr(A): return sum((A[i][i] for i in range(len(A))), O)
def ident(n): return [[I1 if i == j else O for j in range(n)] for i in range(n)]
def zero(n): return [[O]*n for _ in range(n)]
def nrm2(A): return sum((a.r*a.r+a.i*a.i for r in A for a in r), Q(0))
def ip(A, B): return sum(((a.bar()*b).r for r, s in zip(A, B) for a, b in zip(r, s)), Q(0))  # Re Tr A^+B


def inverse(A):
    n = len(A)
    M = [list(r)+e for r, e in zip(A, ident(n))]
    for c in range(n):
        p = next((r for r in range(c, n) if not M[r][c] == O), None)
        require(p is not None, "singular matrix")
        M[c], M[p] = M[p], M[c]
        k = M[c][c].inv()
        M[c] = [k*x for x in M[c]]
        for r in range(n):
            if r != c and not M[r][c] == O:
                k = M[r][c]
                M[r] = [x-k*y for x, y in zip(M[r], M[c])]
    return [r[n:] for r in M]


def kron(A, B): return [[a*b for a in r for b in s] for r in A for s in B]


def cayley(rng, n, size=4):
    """Random exact unitary (1-iH)(1+iH)^{-1}."""
    H = zero(n)
    for i in range(n):
        H[i][i] = G(Q(rng.randint(-size, size), 5))
        for j in range(i):
            H[i][j] = G(Q(rng.randint(-size, size), 5), Q(rng.randint(-size, size), 5))
            H[j][i] = H[i][j].bar()
    iH = sc(G(0, 1), H)
    return mul(sub(ident(n), iH), inverse(add(ident(n), iH)))


def check_unitary(U):
    require(mul(U, dag(U)) == ident(len(U)), "control is not unitary")


def randmat(rng, n, size=5, den=3):
    return [[G(Q(rng.randint(-size, size), den), Q(rng.randint(-size, size), den)) for _ in range(n)]
            for _ in range(n)]


PX, PY, PZ = [[O, I1], [I1, O]], [[O, G(0, -1)], [G(0, 1), O]], [[I1, O], [O, G(-1)]]
V4 = kron(sc(G(0, -1), PY), ident(2))        # V = -iY (x) 1, block off-diagonal and unitary
V2 = [[O, G(-1)], [I1, O]]                   # its restriction (s0,s1) -> (k0,k1)
MASK2 = [[I1, G(ETA)], [G(ETA), I1]]
MASK4 = kron(MASK2, [[I1, I1], [I1, I1]])


def noise(A): return had(MASK4 if len(A) == 4 else MASK2, A)
def blockd(A):
    h = len(A)//2
    return [[a if (i < h) == (j < h) else O for j, a in enumerate(r)] for i, r in enumerate(A)]


# ---------------------------------------------------------------- 1. algebra of the reduction
def moments(Us, Ws, V):
    """X=E psi psi^+, Y=E phi psi^+, m=E|phi|^2 by the linear recursion of the proof."""
    n = len(V)
    X, Y, m = zero(n), zero(n), Q(0)
    X[0][0] = I1
    for U, W in zip(Us, Ws):
        check_unitary(U)
        check_unitary(W)
        m += 1+2*ip(V, noise(Y))
        X, Y = mul(U, noise(X), dag(U)), mul(W, add(noise(Y), mul(V, noise(X))), dag(U))
    return X, Y, m


def histories(Us, Ws, V):
    """Same m by enumerating all error strings."""
    n, tot = len(V), Q(0)
    S = kron(PZ, ident(n//2))
    for e in product((0, 1), repeat=len(Us)):
        w, psi, phi = Q(1), [[I1 if i == 0 else O] for i in range(n)], [[O] for _ in range(n)]
        for bit, U, W in zip(e, Us, Ws):
            w *= (1-ETA)/2 if bit else (1+ETA)/2
            if bit:
                psi, phi = mul(S, psi), mul(S, phi)
            psi, phi = mul(U, psi), mul(W, add(phi, mul(V, psi)))
        tot += w*nrm2(phi)
    return tot


def jets(gates):
    """rho_0, d rho, d^2 rho / 2 for the physical 4x4 channel at zero angle."""
    R = [zero(4), zero(4), zero(4)]
    R[0][0][0] = I1
    K = [ident(4), sc(Q(1, 2), V4), sc(Q(-1, 8), ident(4))]
    for U in gates:
        R = [noise(r) for r in R]
        R = [add(*[mul(K[a], R[c], dag(K[b])) for a in range(3) for b in range(3) for c in range(3)
                   if a+b+c == t]) for t in range(3)]
        R = [mul(U, r, dag(U)) for r in R]
    return R


def sld_qfi(R, D):
    """Exact QFI for full-rank R: solve R L + L R = 2 D, F = Tr(D L)."""
    n = 4
    A = [[(R[i][a] if j == b else O)+(R[b][j] if i == a else O) for a in range(n) for b in range(n)]
         for i in range(n) for j in range(n)]
    Ai = inverse(A)
    d = [G(2)*x for r in D for x in r]
    L = [sum((x*y for x, y in zip(r, d)), O) for r in Ai]
    return sum((D[i][j]*L[4*j+i] for i in range(n) for j in range(n)), O).r


def embed(U, W):
    """U on span(|00>,|11>), W on span(|01>,|10>)."""
    M = zero(4)
    for idx, A in (((0, 3), U), ((1, 2), W)):
        for i in range(2):
            for j in range(2):
                M[idx[i]][idx[j]] = A[i][j]
    return M


def section1():
    s = sc(G(0, 1), add(PX, PY, PZ))
    C = next(c for c in (sc(Q(1, 2), add(ident(2), s)), sc(Q(1, 2), sub(ident(2), s)))
             if mul(c, PX, dag(c)) == PZ)
    check_unitary(C)
    require(mul(C, PZ, dag(C)) == PY, "axis relabelling")
    passed("axis change X->Z, Z->Y is an exact single-qubit unitary")
    rng = random.Random(41)
    for V, n in ((V2, 2), (V4, 4)):
        Us = [cayley(rng, n) for _ in range(5)]
        Ws = [cayley(rng, n) for _ in range(5)] if n == 2 else Us
        require(moments(Us, Ws, V)[2] == histories(Us, Ws, V), "moment recursion")
        if n == 2:
            J = jets([embed(a, b) for a, b in zip(Us, Ws)])
            odd = [sum((r[i][i] for i in (1, 2)), O) for r in J]
            m = moments(Us, Ws, V)[2]
            require(odd[0] == O and odd[1] == O and odd[2] == G(m/4), "parity expansion")
    passed("moment recursion = sum over all 2^5 error strings (code class and general U(4))")
    passed("code class: odd-parity probability = (m_N/4) eps^2 + O(eps^3) in the physical channel")
    for _ in range(2):
        Us = [cayley(rng, 4, 2) for _ in range(4)]
        J, m = jets(Us), moments(Us, Us, V4)[2]
        F = sld_qfi(J[0], J[1])
        require(0 < F <= m, "F_Q <= m_N violated")
    passed("exact SLD QFI <= m_N on full-rank random protocols (last: %.6f <= %.6f)" % (F, m))
    bad = [[G(2) if i == j == 0 else x for j, x in enumerate(r)] for i, r in enumerate(ident(4))]
    rejected("nonunitary gate", lambda: moments([bad], [bad], V4))


# ---------------------------------------------------------------- 2. lower bound
def generator(row, eta=ETA):
    """L = Pi [T2 + T1 (1-T0)^{-1} T1] Pi on (x00,x11,Re/Im y00,Re/Im y11,m)."""
    _, a, b, c, d, t, w = row
    ck, cs = G(Q(a, 1000), Q(b, 1000)), G(Q(c, 1000), Q(d, 1000))
    bb, z, e = phase(Q(t, 1000)), phase(Q(w, 10000)), G(eta)
    V, wm, u = [[O, bb], [I1, O]], [[O, G(-1)*ck.bar()], [ck, O]], [[O, G(-1)*cs.bar()], [cs, O]]
    ud, M0, h = dag(u), [[I1, e*z.bar()], [e*z, I1]], Q(1, 2)

    def T1(X, Y):
        X, Y = had(M0, X), had(M0, Y)
        return add(mul(u, X), mul(X, ud)), add(mul(V, X), mul(wm, Y), mul(Y, ud)), 2*ip(V, Y)

    def T2(X, Y):
        X, Y = had(M0, X), had(M0, Y)
        return (add(sc(h, mul(u, u, X)), sc(h, mul(X, ud, ud)), mul(u, X, ud)),
                add(sc(h, mul(wm, wm, Y)), sc(h, mul(Y, ud, ud)), mul(wm, Y, ud), mul(wm, V, X),
                    mul(V, X, ud)), tr(X).r)
    res = [[O, (I1-M0[0][1]).inv()], [(I1-M0[1][0]).inv(), O]]
    cols = []
    for k in range(7):
        v = [Q(int(i == k)) for i in range(7)]
        X, Y = [[G(v[0]), O], [O, G(v[1])]], [[G(v[2], v[3]), O], [O, G(v[4], v[5])]]
        X1, Y1, q = T1(X, Y)
        require(q == 0 and all(M[i][i] == O for M in (X1, Y1) for i in (0, 1)), "Pi T1 Pi != 0")
        A, B = T2(X, Y), T1(had(res, X1), had(res, Y1))
        X2, Y2 = add(A[0], B[0]), add(A[1], B[1])
        cols.append([X2[0][0].r, X2[1][1].r, Y2[0][0].r, Y2[0][0].i, Y2[1][1].r, Y2[1][1].i, A[2]+B[2]])
    return [list(r) for r in zip(*cols)]


def evolve(rows, S=10**100):
    """Product of matrix exponentials on (1,0,...,0), with a rigorous sup-norm error."""
    require(sum(r[0] for r in rows) == 10000 and all(r[0] > 0 for r in rows), "durations must sum to 1")
    v, err = [S]+[0]*6, Q(0)
    for row in rows:
        L = [[x*Q(row[0], 10000) for x in r] for r in generator(row)]
        D = math.lcm(*[x.denominator for r in L for x in r])
        A = [[int(x*D) for x in r] for r in L]
        beta = max(sum(map(abs, r)) for r in L)
        K = int(8*beta)+80
        s, sd = v[:], 1
        for k in range(K, 0, -1):                       # Horner: s <- v + (A/D) s / k
            nd = sd*D*k
            s = [v[i]*nd+sum(a*b for a, b in zip(A[i], s)) for i in range(7)]
            sd = nd
        eb = Q(3)**math.ceil(beta)                      # >= exp(beta)
        rem = eb*max(map(abs, v))*beta**(K+1)/factorial(K+1)
        err = Q(math.ceil(eb*err+rem+1))
        v = [(2*x+sd)//(2*sd) for x in s]
    return [Q(x, S) for x in v], err/S


def lower_claim(rows, claim):
    v, err = evolve(rows)
    require(err < Q(1, 10**20), "error bound too large")
    require(abs(v[0]+v[1]-1) <= 2*err, "trace not conserved")
    require(v[6]-err > claim, "limit value %.6f does not exceed %.5f" % (v[6]-err, claim))
    return v, err


def physical(rows, N):
    """DIAGNOSTIC: float run of the full two-qubit channel at finite N, original-size gates."""
    h = 1/math.sqrt(N)
    import operator
    mm = lambda A, B: [[sum(map(operator.mul, r, c)) for c in zip(*B)] for r in A]
    dg = lambda A: [[complex(a).conjugate() for a in c] for c in zip(*A)]
    ms = [[float(x.r) for x in r] for r in MASK4]
    vv = [[complex(x.r, x.i) for x in r] for r in V4]

    def rot(c):
        r = abs(c)*h
        p = c/abs(c) if c else 1
        return [[math.cos(r), -p.conjugate()*math.sin(r)], [p*math.sin(r), math.cos(r)]]
    blocks, tot = [], 0
    for r in rows:
        n0 = tot*N//10000
        tot += r[0]
        ck, cs = complex(r[1], r[2])/1000, complex(r[3], r[4])/1000
        b, z = cmath.exp(2j*math.atan(r[5]/1000)), cmath.exp(2j*math.atan(r[6]/10000))
        blocks.append((tot*N//10000-n0, ck, cs, (-b*z, z.conjugate()), z))
    P0, P1, P2 = ([[0j]*4 for _ in range(4)] for _ in range(3))
    P0[0][0] = 1
    fr = blocks[0][3]
    W0 = [[fr[0]*0+(i == j) for j in range(4)] for i in range(4)]
    for k, (n, ck, cs, f, z) in enumerate(blocks):
        A, B = rot(cs), rot(ck)
        A = [[A[i][0], A[i][1]*z] for i in range(2)]
        B = [[f[i].conjugate()*B[i][j]*(1, z)[j]*f[j] for j in range(2)] for i in range(2)]
        U = [[0j]*4 for _ in range(4)]
        for ix, M in (((0, 3), A), ((1, 2), B)):
            for i in range(2):
                for j in range(2):
                    U[ix[i]][ix[j]] = M[i][j]
        Ud = dg(U)
        if k:                                            # known diagonal frame gate between blocks
            g = blocks[k-1][3]
            F = [1, f[0].conjugate()*g[0], f[1].conjugate()*g[1], 1]
            P0, P1, P2 = ([[F[i]*R[i][j]*F[j].conjugate() if isinstance(F[j], complex) else F[i]*R[i][j]*F[j]
                            for j in range(4)] for i in range(4)] for R in (P0, P1, P2))
        for _ in range(n):
            P0, P1, P2 = ([[a*b for a, b in zip(r, s)] for r, s in zip(ms, R)] for R in (P0, P1, P2))
            VP0, VP1 = mm(vv, P0), mm(vv, P1)            # K = 1 + eps V/2 - eps^2/8, V^+ = -V
            VPV = mm(VP0, vv)
            c0, c1 = dg(VP0), dg(VP1)
            P2 = [[P2[i][j]+(VP1[i][j]+c1[i][j])/2-VPV[i][j]/4-P0[i][j]/4 for j in range(4)] for i in range(4)]
            P1 = [[P1[i][j]+(VP0[i][j]+c0[i][j])/2 for j in range(4)] for i in range(4)]
            P0, P1, P2 = (mm(mm(U, R), Ud) for R in (P0, P1, P2))
    return 4*(P2[1][1]+P2[2][2]).real/N, abs(P0[1][1]+P0[2][2])


def section2():
    v, err = lower_claim(ROWS, C_LOW)
    passed("limit protocol, %d blocks: certified value %.10f, error < 1e-20, exceeds %.5f"
           % (len(ROWS), v[6], C_LOW))
    for N in (1000, 6000):
        a, leak = physical(ROWS, N)
        print("DIAGNOSTIC finite two-qubit simulation N=%d: m_N/N = %.5f, zero-angle leakage %.1e" % (N, a, leak))
    rejected("phase rotation and frame phases removed",
             lambda: lower_claim([r[:5]+[0, 0] for r in ROWS], C_LOW))
    rejected("sign of memory-side control flipped",
             lambda: lower_claim([[r[0], -r[1], -r[2]]+r[3:] for r in ROWS], C_LOW))
    rejected("claim 10.89", lambda: lower_claim(ROWS, Q(1089, 100)))


# ---------------------------------------------------------------- 3. upper bound
KAP = ETA**2/(1-ETA**2)                      # 16/9
Dn = 10**8


def table(d, mu, c0, K=450, al=0.8):
    """Rational nodes (sigma_i, g_i).  Floats only propose; check_table decides."""
    top, mf = (1-1/d)/2, float(mu)
    need = float(2*KAP*(1+mu)**2)
    s, g = [], [0.0]
    for i in range(K+1):
        t = i/K
        s.append(top*((1-al)*t+al*(3*t*t-2*t**3)))
    for i in range(K):
        x, ds = 1-2*s[i], s[i+1]-s[i]
        A = c0-1-16/9*(mf+2+d*g[-1])-25/9*x/(mf*x+g[-1])
        B = 16/9*d*ds
        g.append(g[-1]+(A-math.sqrt(A*A-4*B*need))/(2*B)*ds)
    return [Q(round(x*Dn), Dn) for x in s[:-1]]+[Q(d-1, 2*d)], [Q(round(x*Dn), Dn) for x in g]


def check_table(S, Gt, d, mu, c):
    """max over 0<=sigma<=sigma'<=(1-1/d)/2 of Phi(sigma,sigma') <= c, box by box."""
    K = len(S)-1
    require(S[0] == 0 and S[K] == Q(d-1, 2*d) and Gt[0] == 0, "end nodes")
    require(all(S[i] < S[i+1] and Gt[i] < Gt[i+1] for i in range(K)), "g must increase")
    need, worst, inv1 = 2*KAP*(1+mu)**2, Q(0), 1/(1-ETA**2)
    sl = [(Gt[i+1]-Gt[i])/(S[i+1]-S[i]) for i in range(K)]
    # integers over the common denominator Dn*lcm make the secant tests fast and exact
    L = math.lcm(*[x.denominator for x in S+Gt])
    si, gi = [int(x*L) for x in S], [int(x*L) for x in Gt]

    def less(a, b): return a[0]*b[1] < b[0]*a[1]
    for j in range(K):
        base = 1+KAP*(mu+2+d*Gt[j+1])
        for i in range(j, -1, -1):
            gap = S[j]-S[i+1] if i < j else Q(0)
            xt = 1-2*S[j]-2*KAP*gap                       # upper bound for Tr Z^2 on the box
            if xt < Q(1, d):
                break                                     # empty box, also for smaller i
            if i == j:
                sec = (sl[j].numerator, sl[j].denominator)
            else:
                sec = None
                for a in (i, i+1):
                    for b in (j, j+1):
                        if a < b:
                            q = (gi[b]-gi[a], si[b]-si[a])
                            if sec is None or less(q, sec):
                                sec = q
            f = base+inv1*xt/(mu*xt+Gt[j])+need*sec[1]/sec[0]
            require(f <= c, "Phi = %.4f > %.4f at box (%d,%d)" % (f, c, i, j))
            worst = max(worst, f)
    return worst


def gval(S, Gt, s):
    k = next(i for i in range(len(S)-1) if s <= S[i+1])
    return Gt[k]+(Gt[k+1]-Gt[k])*(s-S[k])/(S[k+1]-S[k])


def hmat(X, S, Gt, mu):
    sig = (1-nrm2(X))/2
    return add(sc(mu, X), sc(gval(S, Gt, sig), ident(len(X)))), sig


def increment(X, Y, V, S, Gt, mu):
    """Exact payoff plus change of b=Tr Y h(X)^{-1} Y^+ in one call."""
    X1, Y1 = noise(X), add(noise(Y), mul(V, noise(X)))
    b = lambda P, R: tr(mul(R, inverse(hmat(P, S, Gt, mu)[0]), dag(R))).r
    return 1+2*ip(V, noise(Y))+b(X1, Y1)-b(X, Y)


def master_identity(X, Y, Rp, V, S, Gt, mu, sign=1):
    n = len(V)
    H, _ = hmat(X, S, Gt, mu)
    X1, Y1 = noise(X), add(noise(Y), mul(V, noise(X)))
    H1, _ = hmat(X1, S, Gt, mu)
    R = add(noise(Rp), sc(ETA, V))
    J = lambda A, B, C: 2*ip(B, A)-tr(mul(A, C, dag(A))).r
    lhs = 1+2*ip(V, noise(Y))+J(Rp, Y1, H1)-J(R, Y, H)
    D, Of = blockd(Rp), sub(Rp, blockd(Rp))
    Z, XO, HD = blockd(X), sub(X, blockd(X)), blockd(H)
    dg = H1[0][0].r-H[0][0].r-mu*(X1[0][0].r-X[0][0].r)
    rhs = (1+ETA**2*tr(H).r+2*ip(V, mul(Of, add(Z, sc(ETA**2, HD))))
           + sign*2*ETA*(1+mu)*ip(V, mul(D, XO))-(1-ETA**2)*tr(mul(Of, HD, dag(Of))).r
           - dg*(nrm2(D)+nrm2(Of)))
    require(lhs == rhs, "one-call identity fails")


def state(rng, n):
    A = randmat(rng, n)
    for i in range(n):                                     # uneven spectra
        w = Q(1, rng.choice((1, 2, 10, 60)))
        for r in A:
            r[i] = r[i]*G(w)
    X = mul(A, dag(A))
    return sc(1/tr(X).r, X)


ADV = json.loads("""[-97, 4598, -262, -488, 115, 5417, -3979, -391, -470, -16365, -20000, -705, -239, 2236, 7891, -870,
-250, -3625, 3439, -91, -536, 3206, 1182, -1351, -971, -1934, 16357, -752, -97, 3914, 106, -197,
1544, -1494, -325, 54, 1464, 1709, 54, -93, 85, 2, -3451, -1220, 3, 90, 3958, -2228, 786, 14, 0,
-49, 387, -917, 49, 0, 0, -12, 2547, -481, 13, 0, 1064, -462]""")


def adversary():
    g = [G(ADV[k], ADV[k+16]) for k in range(16)]
    A = [g[4*i:4*i+4] for i in range(4)]
    X = mul(A, dag(A))
    y = [G(Q(ADV[k+32], 100), Q(ADV[k+48], 100)) for k in range(16)]
    return sc(1/tr(X).r, X), [y[4*i:4*i+4] for i in range(4)]


def section3():
    rng = random.Random(7)
    mu4, mu2 = Q(7, 20), Q(23, 50)
    S4, G4 = table(4, mu4, 14.07)
    w = check_table(S4, G4, 4, mu4, C_ALL)
    passed("scalar certificate, all U(4) protocols: max Phi = %.6f <= %.2f" % (w, C_ALL))
    S2, G2 = table(2, mu2, 11.6)
    w = check_table(S2, G2, 2, mu2, C_CODE)
    passed("scalar certificate, code class:          max Phi = %.6f <= %.2f" % (w, C_CODE))
    for V, S, Gt, mu, c in ((V4, S4, G4, mu4, C_ALL), (V2, S2, G2, mu2, C_CODE)):
        n, top = len(V), None
        for k in range(12):
            X = state(rng, n)
            master_identity(X, randmat(rng, n), randmat(rng, n), V, S, Gt, mu)
            f = increment(X, sc(Q(10)**rng.randint(-1, 3), mul(randmat(rng, n), X)), V, S, Gt, mu)
            require(f <= c, "increment exceeds bound")
            top = f if top is None else max(top, f)
        passed("dim %d: one-call identity exact on 12 random inputs, increments <= %.2f" % (n, c))
    X, Y = adversary()
    f = increment(X, Y, V4, S4, G4, mu4)
    require(f <= C_ALL, "adversarial increment exceeds bound")
    passed("adversarial state: increment %.4f <= %.2f" % (f, C_ALL))
    low = [Q(7, 10)*x for x in G4]
    rejected("g scaled by 0.7, scalar test", lambda: check_table(S4, low, 4, mu4, C_ALL))

    def bad():
        f = increment(X, Y, V4, S4, low, mu4)
        require(f <= C_ALL, "true increment %.4f > %.2f" % (f, C_ALL))
    rejected("g scaled by 0.7, actual state", bad)
    rejected("claim 14.05 with the same table", lambda: check_table(S4, G4, 4, mu4, Q(1405, 100)))
    rejected("wrong sign of the D-X_O term", lambda: master_identity(
        state(rng, 4), randmat(rng, 4), randmat(rng, 4), V4, S4, G4, mu4, sign=-1))
    # consistency of the two sides on an actual protocol
    Us, Ws = [cayley(rng, 2, 1) for _ in range(6)], [cayley(rng, 2, 1) for _ in range(6)]
    require(moments(Us, Ws, V2)[2] <= 6*C_CODE, "protocol beats upper bound")
    require(C_LOW < C_CODE < C_ALL < 18, "ordering")


if __name__ == "__main__":
    if sys.flags.optimize:
        sys.exit("run without -O")
    section1()
    section2()
    section3()
    print("RESULT  %.5f < c_1 <= %.2f ;  code class value in (%.5f, %.2f]" % (C_LOW, C_ALL, C_LOW, C_CODE))
