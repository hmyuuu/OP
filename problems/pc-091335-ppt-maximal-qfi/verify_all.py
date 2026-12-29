#!/usr/bin/env python3
"""Exact verifier for proof.md (OP-0034, PPT maximal quantum Fisher information).
Python >= 3.8, standard library only, single-threaded, no floating point in any test.
Units: J = H/2 = diag(1,0,0,-1) on qubits AB, and a = F_Q/16.  Exit code 0 iff all pass."""
import random, sys
from fractions import Fraction as Q
from itertools import product
random.seed(34)
FAIL = []
def check(name, ok):
    print(("PASS  " if ok else "FAIL  ") + name)
    if not ok: FAIL.append(name)

# ---------- exact linear algebra ----------
def mm(A, B):
    BT = [[(k, r[j]) for k, r in enumerate(B) if r[j] != 0] for j in range(len(B[0]))]
    return [[sum((r[k]*x for k, x in c), Q(0)) for c in BT] for r in A]
def tr(A): return sum(A[i][i] for i in range(len(A)))
def T(A): return [list(c) for c in zip(*A)]
def psd(M, strict=False):
    """Exact symmetric Gaussian elimination: M >= 0 (or M > 0)."""
    M = [[Q(x) for x in r] for r in M]; n = len(M)
    if any(M[i][j] != M[j][i] for i in range(n) for j in range(i)): return False
    for k in range(n):
        p = M[k][k]
        if p < 0 or (strict and p == 0): return False
        if p == 0:
            if any(M[k][j] != 0 for j in range(k, n)): return False
            continue
        nz = [j for j in range(k+1, n) if M[k][j] != 0]
        for i in nz:
            f = M[i][k]/p
            for j in nz: M[i][j] -= f*M[k][j]
    return True
def pt(M, da, db):
    """T_{BB'} for the order |a b i j>."""
    n = 4*da*db; R = [[Q(0)]*n for _ in range(n)]
    lab = [(a, b, i, j) for a in range(2) for b in range(2) for i in range(da) for j in range(db)]
    ix = {l: k for k, l in enumerate(lab)}
    for r, (a, b, i, j) in enumerate(lab):
        for c, (A, B, I, K) in enumerate(lab):
            if M[r][c] != 0: R[ix[a, B, i, K]][ix[A, b, I, j]] = M[r][c]
    return R
def Jdiag(D): return [1]*D + [0]*(2*D) + [-1]*D
def lin_quad(rho, K, J):
    """For Y = iK (K real antisymmetric): Tr rho i[J,Y] and Tr rho Y^2."""
    n = len(rho); K2 = mm(K, K)
    lin = sum(-rho[r][c]*(J[c]-J[r])*K[c][r] for r in range(n) for c in range(n))
    return lin, -sum(rho[r][c]*K2[c][r] for r in range(n) for c in range(n))

# Gaussian rationals, for complex V
class G:
    __slots__ = ("a", "b")
    def __init__(s, a, b=0): s.a, s.b = Q(a), Q(b)
    def __add__(s, o): return G(s.a+o.a, s.b+o.b)
    def __sub__(s, o): return G(s.a-o.a, s.b-o.b)
    def __mul__(s, o): return G(s.a*o.a-s.b*o.b, s.a*o.b+s.b*o.a)
    def c(s): return G(s.a, -s.b)
    def __eq__(s, o): return s.a == o.a and s.b == o.b
def gm(A, B):
    n = len(B); R = []
    for r in A:
        row = []
        for j in range(len(B[0])):
            x = G(0)
            for k in range(n): x = x + r[k]*B[k][j]
            row.append(x)
        R.append(row)
    return R
def dag(A): return [[x.c() for x in c] for c in zip(*A)]
def ptB(M, da, db):
    n = da*db
    return [[M[(r//db)*db + c % db][(c//db)*db + r % db] for c in range(n)] for r in range(n)]
def embed(M):
    return [[x.a for x in r]+[-x.b for x in r] for r in M] + [[x.b for x in r]+[x.a for x in r] for r in M]
def scaled_id_minus(M, t):
    return [[(G(t) if i == j else G(0)) - M[i][j] for j in range(len(M))] for i in range(len(M))]
def reflection(n, cplx=True):
    """Product of two exact unitary Householder reflections."""
    U = None
    for _ in range(2):
        v = [G(random.randint(-3, 3), random.randint(-3, 3) if cplx else 0) for _ in range(n)]
        v[0] = v[0] if any(x.a or x.b for x in v) else G(1)
        nn = sum(x.a**2+x.b**2 for x in v)
        R = [[G(int(i == j)) - v[i]*v[j].c()*G(Q(2)/nn) for j in range(n)] for i in range(n)]
        U = R if U is None else gm(U, R)
    return U

# ---------- certificates: upper triangle of rho (unnormalised), strict upper triangle of 1000 K ----------
CERT = {
"12": (
[221510, 44011, 13184, 41636, -416, -44663, 224933, -19144, 29971, -46241, 12504, 46476, 417, 50396, 12964,
230653, -14777, -9487, -2071, -137, -46558, 17866, 641, 211, 44581, 137, 221861, 44853, 12505, 46241, 26658,
-41636, 13183, 230136, -14500, 21345],
[-1, -77, -60, 55, 86, -959, -92, 325, -38, -323, -53, -159, 727, -1, -2, -1, 18, 333, 3, -14, -76, -16, -1,
-37, -325, 61, -77, 1]),
"23": (
[72622, -15, -1131, -22, 0, 0, -1, -1, -97, 3, -2, 148, 4, 0, 96, -1, -115, -130, 72627, 181, -254, -200, 0,
0, 72260, 221, 0, 22, 0, 0, -1, -135, 0, 1, 13, -1, 0, -11, -2, 23, -134, 163, -20, -1, 72257, -384, -250,
1907, 0, 0, 0, -23, -1, 1, 157, -192, -2, 146, 39, -4, 65, -7234, -22, -1160, -3, 34, 230, -1, -16, 72242,
-13, -1125, -3, 3, 14, 0, 1, 135, 118, -2, 132, 0, 2, -11, -222, 72246, -396, 18, -445, 2, 72639, 222, 1, 0,
148, 0, 0, 96, -21, 0, 129, 1, -1, 96, 1, -480, 3, -344, -72634, 400, 1907, -192, 157, 0, 1, 23, -2, 7233,
-93, -118, 40, 146, 0, 4, -1156, -8, -1, -221, -29, 102456, -142, -355, -400, 1, 1, 72615, 805, -1161, -578,
4158, 22, -1, -1, -150, -26, -40, -7234, 25, 4, 1, 400, -2, 860, -19, -18, 2, -551, -2, -1, 0, -43, 0, 0, 87,
729, 1, -2, 0, -270, 0, -719, 1, -11, -52, -96, 11, 1, -134, -129, 26, 25, 88, 2, -542, 2, 8, 14, -1022, -1,
0, 0, -71, 0, -1, -44, 102455, -558, 4157, -594, -69, -1087, -72617, -206, 26, 40, 7235, 0, -1, -150, 731,
-22, 3, -52, 17, 400, 724, 129, 133, -41, 11, -96, 1, 102431, -222, -1626, -456, 2, 7, 2, 2, 23, 0, -1, 192,
26, 1, 2, 456, 1, 0, 0, 1, -1, 0, -157, 754, 7, 1, 0, 96, 135, -1, -14, -148, -3, 26, 175, 12, -3, -1, -156,
-2, -2, -1, 102456, 316, 1, 1, 193, 0, 0, -23, 729, -148, -13, 4, -135, -96, 1, 72639, -19, -247, -22, 0, 0,
72258, -386, 0, 22, 0, 1892, 0, 0, 0, 72260, -18, -246, 72638, -388, 1892],
[0, 0, 0, 0, 0, 0, -1, 0, 6, 4, -1, 0, 5, 0, 2, 4, 1, -1000, -3, -11, 3, 0, 1, -4, 0, 0, -2, 0, 1, 1, -1, -2,
0, 1, -1, 1, 0, -2, 0, -3, 0, 7, -1000, 5, 1, -1, 2, 6, -2, 26, 2, -17, 221, 0, -9, -23, 3, 8, 224, 0, 13, -3,
-883, -7, 2, 18, 0, 1, 4, 0, -1, 2, 1, -1, -4, 2, -1, 1, 0, 1, 3, -1000, 4, 0, 6, 16, 4, 0, -2, -1, 2, 0, 0,
0, 2, -1, -1, 0, 0, 0, 6, 2, 5, 1000, -4, 220, -19, -5, -17, 2, -1, -224, 1, -1, -22, -9, 1, 0, 18, 17, 1, 4,
884, -3, -1, -4, -1, 0, 15, -1, -1, -5, 0, 0, 0, 0, 9, 0, 0, 225, 3, 9, -6, -1, -3, 13, 3, 5, -6, 1, -1, 0,
27, 2, 2, 6, 7, 0, 0, -1, 7, 0, 1, 0, 0, 0, -1, 1, 1, 1, 4, 2, -1, -4, -3, -7, -4, 2, 0, 6, 3, -3, -1, -2, 19,
0, 0, -5, 0, 3, -15, 0, -1, -1, -224, -1, 0, 9, 0, 0, 0, 1, 0, 0, -1, -1, 3, 0, 0, 1, 1, 1, 4, 1, 0, 0, 0, 2,
0, 0, -221, -7, -7, 5, -1, 5, 2, -23, -2, -2, 13, 1, 0, 0, 0, -1, 1, 1, 1, 9, -3, 1, 2, 2, 20, 0, 1, 20, 0,
-1, -1, -220, -1, 1, -2, 1, 0, -2, 0, 0, -1, 0, 1, 0, 0, -1, 2, 0, 0, -2, 4, -2, -6, 0, 2, 4]),
}

# ---------- 1. Lemma 1: partial-transpose norm lemma ----------
print("== 1. Lemma 1: (V^G V^G+)^G <= d_B for unitary V, and the coherence bound ==")
ok1 = ok2 = okid = True
for da, db in [(1, 2), (2, 2), (2, 3), (3, 2), (3, 3)]:
    n = da*db
    V = reflection(n)
    ok1 &= gm(V, dag(V)) == [[G(int(i == j)) for j in range(n)] for i in range(n)]
    g = ptB(V, da, db); X = ptB(gm(g, dag(g)), da, db)
    ok2 &= psd(embed(scaled_id_minus(X, db)))
    # sum-of-squares identity, on an arbitrary (non-unitary) complex V and vector x
    W = [[G(random.randint(-4, 4), random.randint(-4, 4)) for _ in range(n)] for _ in range(n)]
    x = [G(random.randint(-4, 4), random.randint(-4, 4)) for _ in range(n)]
    g = ptB(W, da, db); X = ptB(gm(g, dag(g)), da, db)
    WW = gm(W, dag(W))
    KA = [[G(0)]*da for _ in range(da)]
    for u, v in product(range(da), repeat=2):
        for j in range(db): KA[u][v] = KA[u][v] + WW[u*db+j][v*db+j]
    lhs = G(0)
    for r, c in product(range(n), repeat=2):
        e = (KA[r//db][c//db] if r % db == c % db else G(0)) - X[r][c]
        lhs = lhs + x[r].c()*e*x[c]
    sos = Q(0)
    for i in range(db):
        t = {}
        for j, l in product(range(db), repeat=2):
            for u in range(da):
                z = G(0)
                for v in range(da): z = z + W[v*db+i][u*db+j].c()*x[v*db+l]
                t[j, l, u] = z
        for j, l in product(range(db), repeat=2):
            for u in range(da):
                e = t[j, l, u]-t[l, j, u]; sos += (e.a**2+e.b**2)/2
    okid &= lhs == G(sos)
check("test matrices V are exactly unitary (5 sizes, complex)", ok1)
check("d_B*1 - (V^G V^G+)^G is PSD for these V", ok2)
check("sum-of-squares identity behind Lemma 1 on arbitrary complex V, x", okid)
F2 = [[G(int((i//2, i % 2) == (j % 2, j//2))) for j in range(4)] for i in range(4)]
g = ptB(F2, 2, 2); gg = gm(g, dag(g))
check("NEGATIVE CONTROL: without the outer transpose the bound fails for V=swap",
      not psd(embed(scaled_id_minus(gg, 2))) and psd(embed(scaled_id_minus(ptB(gg, 2, 2), 2))))

# ---------- 2. Lemma 2 ----------
print("== 2. Lemma 2: a <= 2c + nu*q/(nu+q) ==")
def phi(x, y, z):      # pure vector with sector norms x,y,z
    p = x*x+y*y; return p - (x*x-y*y)**2/(p+z*z)
def Phi(c, nu, q): return 2*c + (nu*q/(nu+q) if nu+q else Q(0))
ok = True
for x, y, z in product(range(0, 7), repeat=3):
    if x == y == z == 0: continue
    c = Q(x*y); nu = Q((x-y)**2); q = Q(z*z); n = 2*c+nu+q
    gap = Phi(c, nu, q) - phi(Q(x), Q(y), Q(z))
    ok &= gap == (Q(0) if nu == 0 else 2*c*nu*(nu+2*q)/((nu+q)*n)) and gap >= 0
check("pure-vector identity Phi - phi = 2c nu(nu+2q)/((nu+q)n) on a 7^3 grid", ok)
ok = True
for _ in range(300):
    a, b, c, d = [Q(random.randint(1, 30)) for _ in range(4)]
    ok &= (a+c)*(b+d)/(a+b+c+d) - a*b/(a+b) - c*d/(c+d) == (a*d-b*c)**2/((a+b)*(c+d)*(a+b+c+d))
check("superadditivity identity of nu*q/(nu+q) (300 rational samples)", ok)
okC = okF = True; D = 2; J = Jdiag(D)
for _ in range(25):
    V = [[x.a for x in r] for r in reflection(D, False)]
    cols = []; c = Q(0); absC = [[Q(0)]*D for _ in range(D)]
    for k in range(4):
        f = [Q(random.randint(-3, 3)) for _ in range(D)]; lam = Q(random.randint(0, 4), 2)
        z = [Q(random.randint(-2, 2)) for _ in range(2*D)]
        if k >= 2: top, low = f, [Q(0)]*D            # vectors with no 11 part
        else:
            top = [lam*u for u in f]; low = [sum(V[i][j]*f[i] for i in range(D)) for j in range(D)]
            c += lam*sum(u*u for u in f)
            for i, j in product(range(D), repeat=2): absC[i][j] += lam*f[i]*f[j]
        cols.append(top+z+low)
    rho = [[sum(v[i]*v[j] for v in cols) for j in range(4*D)] for i in range(4*D)]
    C = [r[3*D:] for r in rho[:D]]
    okC &= mm(C, T(V)) == absC and psd(absC) and tr(absC) == c
    q = sum(rho[i][i] for i in range(D, 3*D)); p = tr(rho)-q; nu = p-2*c
    for _ in range(4):
        K = [[Q(0)]*(4*D) for _ in range(4*D)]
        for i in range(4*D):
            for j in range(i): K[i][j] = Q(random.randint(-3, 3)); K[j][i] = -K[i][j]
        l, m = lin_quad(rho, K, J)
        okF &= (l == 0 if m == 0 else l*l/(4*m) <= Phi(c, nu, q))
check("canonical decomposition reproduces C = |C| V, ||C||_1 = c (25 exact states)", okC)
check("optimally scaled witness values never exceed Phi (100 exact tests)", okF)

# ---------- 3. scalar optimisation ----------
print("== 3. Theorem 2: scalar optimisation, uniform bound, window ==")
S = [Q(k, 3) for k in range(3, 16)]
ok = all((1+s)*(1-t)*(1+s*t)-(1-t)**2-s*(1+s*t) == t-t*t*(1+s+s*s) for s in S for t in S)
check("window identity t - t^2(1+s+s^2) (degree 2 in s and t, 13x13 grid: proves it)", ok)
# with y*=(T-1)/s, T^2=1+s+s^2, R=y*^2.  Elements u+vT are pairs (u,v).
def mul(A, B, s): t = 1+s+s*s; return (A[0]*B[0]+A[1]*B[1]*t, A[0]*B[1]+A[1]*B[0])
ok = okg = okb = True
for s in S:
    ys = (-1/s, 1/s); R = mul(ys, ys, s)
    ok &= R == ((1+s-2*ys[0])/s, -2*ys[1]/s)
    for y in S:   # R(1+sy) - (1+s)y + y^2 = (y-y*)^2
        d = (y-ys[0], -ys[1])
        okg &= mul(d, d, s) == (R[0]*(1+s*y)-(1+s)*y+y*y, R[1]*(1+s*y))
    X = (2*s*s+3*s+2)/(1+s)
    okb &= (R[0]-s/(1+s))*s*s == X and R[1]*s*s == -2 and X*X-4*(1+s+s*s) == s*s/(1+s)**2 and X > 2*s
check("R(s) = y*^2 = (1+s-2y*)/s", ok)
check("completed square: R(1+sy) - (1+s)y + y^2 = (y-y*)^2", okg)
check("R - s/(1+s) = (X-2T)/s^2, X^2-4T^2 = s^2/(1+s)^2, X > 2s", okb)
def isqrt_bounds(x, N=10**30):
    from math import isqrt
    r = isqrt(int(x*N*N)); return Q(r, N), Q(r+1, N)
print("   d   B_d=16 sqrt(d)/(1+sqrt d)   16 R(sqrt d) (all PPT)   excess < 4/(s(1+s)^2)")
ok = True
for d in (1, 2, 3, 4, 9, 16, 100):
    s0, s1 = isqrt_bounds(Q(d)); t0, t1 = isqrt_bounds(1+s0+d); t1 += Q(1, 10**29)
    Blo, Bhi = 16*s0/(1+s0), 16*s1/(1+s1)
    Rlo, Rhi = 16*(s0*0+((t0-1)/s1)**2), 16*((t1-1)/s0)**2
    cap = 4/(s1*(1+s1)**2)
    ok &= Rlo > Bhi and Rhi-Blo < cap
    print("  %4d %12.6f %26.6f %22.6f" % (d, Blo, Rhi, cap))
check("0 < 16R - B_d < 4/(s(1+s)^2) by rational enclosures", ok)
y = Q(3, 4); w2 = 1/(1+y); w1 = y*w2; q = w2*y; val = w1+w2*y*(1-y)
check("LIMIT OF METHOD: s=1 data with 2c = s q still allow a = 15/28 > 1/2", w1 == q and val == Q(15, 28) and Phi(w1/2, w2*(1-y), q) == val)

# ---------- 4. attainment ----------
print("== 4. Sharpness: rho_* at d=4 (real Hadamard U, s=2) ==")
d = 4; D = 16; U = [[Q((-1)**bin(i & j).count("1"), 2) for j in range(d)] for i in range(d)]
def star(twist):
    ix = lambda a, b, i, j: ((a*2+b)*d+i)*d+j
    vecs = []
    for i in range(d):
        w = {ix(0, 1, i, i): Q(1)}
        for j in range(d):
            w[ix(1, 0, j, j)] = U[i][j]
            vecs.append((Q(2, 3)/(2*d*d), {ix(0, 0, i, j): Q(1), ix(1, 1, j, i) if twist else ix(1, 1, i, j): 2*U[i][j]}))
        vecs.append((Q(1, 3)/(2*d), w))
    R = [[Q(0)]*(4*D) for _ in range(4*D)]
    for w, v in vecs:
        for r, x in v.items():
            for c, z in v.items(): R[r][c] += w*x*z
    return R
rho = star(True); J = Jdiag(D)
check("rho_* has trace 1, is PSD and PPT", tr(rho) == 1 and psd(rho) and psd(pt(rho, d, d)))
K = [[Q(0)]*(4*D) for _ in range(4*D)]
for i, j in product(range(d), repeat=2):
    r, c = i*d+j, 3*D+j*d+i; K[r][c] = 2*U[i][j]; K[c][r] = -K[r][c]
l, m = lin_quad(rho, K, J); l = abs(l)
check("witness value a = 2/3, i.e. F_Q = 32/3 = B_4", l-m == Q(2, 3))
C = [r[3*D:] for r in rho[:D]]; Vd = [[Q(0)]*D for _ in range(D)]
for i, j in product(range(d), repeat=2): Vd[j*d+i][i*d+j] = 2*U[i][j]
absC = mm(C, Vd); q = sum(rho[i][i] for i in range(D, 3*D))
check("Lemma 1 is saturated: 2||C||_1 = sqrt(d) q", psd(absC) and mm(Vd, T(Vd)) == [[Q(int(i == j)) for j in range(D)] for i in range(D)] and 2*tr(absC) == 2*q)
check("NEGATIVE CONTROL: untwisted variant |00ij>,|11ij> is rejected as not PPT", psd(star(False)) and not psd(pt(star(False), d, d)))
bell = [[Q(1, 2) if (i in (0, 3) and j in (0, 3)) else Q(0) for j in range(4)] for i in range(4)]
K = [[Q(0)]*4 for _ in range(4)]; K[0][3] = Q(1); K[3][0] = Q(-1)
l, m = lin_quad(bell, K, Jdiag(1))
check("NEGATIVE CONTROL: Bell state has a = 1 and is rejected as not PPT", abs(l)-m == 1 and psd(bell) and not psd(pt(bell, 1, 1)))

# ---------- 5. unequal ancillas ----------
print("== 5. Theorem 4: B_min(dA,dB) is violated for unequal ancillas ==")
def load(key, n):
    a, b = CERT[key]; R = [[Q(0)]*n for _ in range(n)]; K = [[Q(0)]*n for _ in range(n)]
    ia, ib = iter(a), iter(b)
    for i in range(n):
        for j in range(i, n): R[i][j] = R[j][i] = Q(next(ia))
    for i in range(n):
        for j in range(i+1, n): K[i][j] = Q(next(ib), 1000); K[j][i] = -K[i][j]
    t = tr(R); return [[x/t for x in r] for r in R], K
def value(R, K, D):
    l, m = lin_quad(R, K, Jdiag(D)); return abs(l)-m      # sign of K is a free choice
for key, da, db, lo, name in (("12", 1, 2, Q(5007, 10000), "1/2"), ("23", 2, 3, Q(5863, 10000), "2-sqrt2")):
    D = da*db; R, K = load(key, 4*D); v = value(R, K, D)
    check("(%d,%d): trace 1, rho > 0 and rho^G > 0 exactly" % (da, db), tr(R) == 1 and psd(R, True) and psd(pt(R, da, db), True))
    # x > 2-sqrt2  <=>  2-x < sqrt2  <=>  (2-x)^2 < 2   (for x < 2)
    check("(%d,%d): F_Q/16 >= %.7f > %s > threshold %s" % (da, db, v, lo, name), v > lo and (lo > Q(1, 2) if key == "12" else (2-lo)**2 < 2))
    sm = Q(da) ; s0, s1 = isqrt_bounds(sm); t0, t1 = isqrt_bounds(1+s0+sm)
    q = sum(R[i][i] for i in range(D, 3*D)); p = 1-q
    check("(%d,%d): consistent with Theorems 2, 3: value < R(s) and p inside the open window" % (da, db),
          v < ((t0-1)/s1)**2 and s1/(1+s1) < p < s0/(1+s0)+1/((1+s1)*(1+s1+s1*s1)))
    tw = [[R[i][j] if (D <= i < 3*D) == (D <= j < 3*D) else Q(0) for j in range(4*D)] for i in range(4*D)]
    vt = value(tw, K, D)
    check("(%d,%d): NEGATIVE CONTROL: after deleting the 00/11-01/10 coherence, the same witness gives only %.4f" % (da, db, vt),
          psd(pt(tw, da, db)) and (vt < Q(1, 2) if key == "12" else (2-vt)**2 > 2))
R, K = load("12", 8); R[0][6] += Q(3, 10); R[6][0] += Q(3, 10)
check("NEGATIVE CONTROL: a corrupted certificate is rejected", not (psd(R) and psd(pt(R, 1, 2))))
check("the (2,3) value stays below B_3: no counterexample to the d x d conjecture", 3*(1-value(*load("23", 24), 6))**2 > value(*load("23", 24), 6)**2)

print("RESULT: " + ("ALL CHECKS PASSED" if not FAIL else "%d FAILED" % len(FAIL)))
sys.exit(1 if FAIL else 0)
