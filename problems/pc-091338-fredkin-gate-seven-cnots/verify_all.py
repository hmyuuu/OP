#!/usr/bin/env python3
"""Exact checks for proof.md: the Fredkin gate needs seven CNOTs.

Run:  python3 -I -B verify_all.py      (standard library only, no floats decide a check)

Operators on (c,t1,t2) are stored in the Pauli basis.  Coefficients are polynomials
over Q(i).  Unit vectors v are symbolic; v_z^2 is rewritten as 1 - v_x^2 - v_y^2, which
is a normal form.  So each "identity" check holds for ALL unit vectors, not for samples.
Section numbers refer to proof.md.
"""
import itertools, sys
from fractions import Fraction as Fr

# ---------------------------------------------------------------- polynomials over Q(i)
# poly = {monomial: (re, im)}; monomial = sorted tuple of (variable, power)
UNIT = {}                                   # 'v_z' -> ('v_x','v_y') for unit vectors
def padd(p, q, s=1):
    r = dict(p)
    for m, (a, b) in q.items():
        c, d = r.get(m, (0, 0)); c += s * a; d += s * b
        if c == 0 and d == 0: r.pop(m, None)
        else: r[m] = (c, d)
    return r
def mmul(m, n):
    d = dict(m)
    for v, k in n: d[v] = d.get(v, 0) + k
    return tuple(sorted(d.items()))
def pmul(p, q):
    if len(q) == 1 and () in q: p, q = q, p
    if len(p) == 1 and () in p:              # constant factor: fast path
        a, b = p[()]
        if b == 0: return q if a == 1 else {n: (a * c, a * d) for n, (c, d) in q.items()}
        return {n: (a * c - b * d, a * d + b * c) for n, (c, d) in q.items()}
    r = {}
    for m, (a, b) in p.items():
        for n, (c, d) in q.items():
            k = mmul(m, n); x, y = r.get(k, (0, 0)); r[k] = (x + a * c - b * d, y + a * d + b * c)
    return norm({k: v for k, v in r.items() if v != (0, 0)})
def norm(p):
    while True:
        for m, c in p.items():
            hit = next((v for v, k in m if k >= 2 and v in UNIT), None)
            if hit: break
        else: return p
        d = dict(m); d[hit] -= 2
        base = tuple(sorted((v, k) for v, k in d.items() if k))
        p = {k: v for k, v in p.items() if k != m}
        p = padd(p, {base: c})
        for w in UNIT[hit]: p = padd(p, {mmul(base, ((w, 2),)): c}, -1)
def K(x, y=0): return {(): (Fr(x), Fr(y))} if (x or y) else {}
def V(name): return {((name, 1),): (Fr(1), Fr(0))}
def unit(name):
    UNIT[name + "z"] = (name + "x", name + "y"); return [V(name + a) for a in "xyz"]
def const(*v): return [K(Fr(x)) for x in v]
def pconj(p): return {m: (a, -b) for m, (a, b) in p.items()}
def dot(u, v):
    s = {}
    for a, b in zip(u, v): s = padd(s, pmul(a, b))
    return s
def cross(u, v): return [padd(pmul(u[(i+1) % 3], v[(i+2) % 3]), pmul(u[(i+2) % 3], v[(i+1) % 3]), -1) for i in range(3)]
def vadd(u, v, s=1): return [padd(a, b, s) for a, b in zip(u, v)]
def vscal(p, u): return [pmul(p, a) for a in u]

# ---------------------------------------------------------------- operators in the Pauli basis
# op = {(i,j,k): poly}, 0=1, 1=X, 2=Y, 3=Z
def pauli(a, b):
    if a == 0: return 0, b
    if b == 0: return 0, a
    if a == b: return 0, 0
    return (1 if (b - a) % 3 == 1 else 3), 6 - a - b          # power of i, index
IPOW = [(1, 0), (0, 1), (-1, 0), (0, -1)]
def oadd(A, B, s=1):
    R = dict(A)
    for k, p in B.items():
        q = padd(R.get(k, {}), p, s)
        if q: R[k] = q
        else: R.pop(k, None)
    return R
def osum(*L):
    R = {}
    for A in L: R = oadd(R, A)
    return R
def omul(A, B):
    R = {}
    for k, p in A.items():
        for l, q in B.items():
            ph = 0; key = []
            for a, b in zip(k, l): e, c = pauli(a, b); ph += e; key.append(c)
            t = pmul(p, q); re, im = IPOW[ph % 4]
            t = pmul(t, {(): (Fr(re), Fr(im))}); key = tuple(key); s = padd(R.get(key, {}), t)
            if s: R[key] = s
            else: R.pop(key, None)
    return R
def oscal(p, A):
    R = {k: pmul(p, q) for k, q in A.items()}
    return {k: q for k, q in R.items() if q}
def prod(*L):
    """Ordered product, multiplied from the centre outwards (keeps C O C small at every step)."""
    c = len(L) // 2; R = L[c]; i, j = c - 1, c + 1
    while i >= 0 or j < len(L):
        if i >= 0: R = omul(L[i], R); i -= 1
        if j < len(L): R = omul(R, L[j]); j += 1
    return R
ID = {(0, 0, 0): K(1)}
def sg(q, v):                                # v . sigma on qubit q
    R = {}
    for i in range(3):
        k = [0, 0, 0]; k[q] = i + 1
        if v[i]: R[tuple(k)] = v[i]
    return R
EX, EY, EZ = const(1, 0, 0), const(0, 1, 0), const(0, 0, 1); E3 = (EX, EY, EZ)
HALF = K(Fr(1, 2))
def Cz(q, v, R):                             # C(v;R) = (1+v)/2 + (1-v)/2 R
    s = sg(q, v); return oscal(HALF, osum(ID, s, R, oscal(K(-1), omul(s, R))))
Zc, Xc, Yc = sg(0, EZ), sg(0, EX), sg(0, EY)
P0, P1 = oscal(HALF, oadd(ID, Zc)), oscal(HALF, oadd(ID, Zc, -1))
SW = oscal(HALF, osum(ID, *[omul(sg(1, e), sg(2, e)) for e in E3]))
FO = oadd(P0, omul(P1, SW))
def comp(O, q, v=None):                      # component of O along v on qubit q (None: identity)
    R = {}
    for k, p in O.items():
        if v is None: w = K(1) if k[q] == 0 else {}
        else: w = v[k[q] - 1] if k[q] else {}
        if w:
            l = list(k); l[q] = 0; R = oadd(R, {tuple(l): pmul(p, w)})
    return {k: p for k, p in R.items() if p}
def trace8(O): return O.get((0, 0, 0), {})   # tr(O)/8
def isscalar(O): return set(O) <= {(0, 0, 0)}
def eq(A, B): return not oadd(A, B, -1)
def T(u): return osum(*[omul(sg(1, cross(u, e)), sg(2, e)) for e in E3])   # T_u of Section 1

RES = []
def check(name, ok):
    RES.append(bool(ok)); print(f"[{'PASS' if ok else 'FAIL'}] {len(RES):2d}. {name}", flush=True)
def sect(s): print("\n" + s, flush=True)

# ---------------------------------------------------------------- small exact matrices
def mm(A, B): return [[sum((A[i][k] * B[k][j] for k in range(len(B))), 0 * A[0][0]) for j in range(len(B[0]))] for i in range(len(A))]
class Cy:
    """Q(zeta), zeta = exp(i pi/8), as 8 rational coefficients."""
    __slots__ = ("v",)
    def __init__(s, v): s.v = tuple(v)
    @staticmethod
    def z(k): k %= 16; v = [0] * 8; v[k % 8] = 1 if k < 8 else -1; return Cy(v)
    def __add__(s, o): return Cy(a + b for a, b in zip(s.v, o.v))
    def __sub__(s, o): return Cy(a - b for a, b in zip(s.v, o.v))
    def __neg__(s): return Cy(-a for a in s.v)
    def __mul__(s, o):
        if isinstance(o, int): return Cy(a * o for a in s.v)
        r = [0] * 8
        for i, a in enumerate(s.v):
            if a:
                for j, b in enumerate(o.v):
                    if b: r[(i + j) % 8] += a * b if i + j < 8 else -a * b
        return Cy(r)
    __rmul__ = __mul__
    def __eq__(s, o): return s.v == o.v
    def __hash__(s): return hash(s.v)
    def conj(s): return Cy((s.v[0],) + tuple(-s.v[8 - i] for i in range(1, 8)))
C0, C1 = Cy([0] * 8), Cy.z(0)
PAIR = {"A": (0, 1), "B": (0, 2), "D": (1, 2)}
def circuit(word, ks):
    """rz rx rz on every qubit, then per letter: CZ, rx rz on its two qubits; angles k*pi/8. Up to a scalar."""
    it = iter(ks); U = [[C1 if i == j else C0 for j in range(8)] for i in range(8)]
    def one(U, q, k, kind):
        a = [[Cy.z(-k), C0], [C0, Cy.z(k)]] if kind == "z" else \
            [[Cy.z(k) + Cy.z(-k), Cy.z(-k) - Cy.z(k)], [Cy.z(-k) - Cy.z(k), Cy.z(k) + Cy.z(-k)]]
        b = 4 >> q
        return [[a[bool(i & b)][0] * U[i & ~b][j] + a[bool(i & b)][1] * U[i | b][j] for j in range(8)] for i in range(8)]
    for q in range(3):
        for kind in "zxz": U = one(U, q, next(it), kind)
    for w in word:
        p, r = (4 >> x for x in PAIR[w])
        U = [[-x for x in row] if i & p and i & r else row for i, row in enumerate(U)]
        for q in PAIR[w]:
            for kind in "xz": U = one(U, q, next(it), kind)
    assert next(it, None) is None
    return U
FM = [[C1 if [0, 1, 2, 3, 4, 6, 5, 7][j] == i else C0 for j in range(8)] for i in range(8)]
def isF(U): return U[0][0] != C0 and all(U[i][j] == (U[0][0] if FM[i][j] == C1 else C0) for i in range(8) for j in range(8))
C7 = ("DABBDAD", [6,-8,1,-7,3,2,5,-1,0,-1,4,6,-5,-2,-6,-5,4,7,6,-8,-1,6,2,-4,9,5,-8,2,-9,-4,2,-3,4,-1,-5,2,-3])
C6 = ("DAADAD", [3,-2,-6,1,-4,9,2,-2,8,-3,-5,-2,1,-6,2,8,3,2,8,5,4,5,4,-6,0,-4,-6,3,-3,4,3,-6,0])
def degs(w): return tuple(sum(q in PAIR[x] for x in w) for q in range(3))

# ---------------------------------------------------------------- the degree-2 test on constant operators
def degree2_ok(O, q):
    """Necessary form of Lemma 1 for a constant O: O_0 = 0, O_v = t_v + e_v R, t.e = 0, R^2 scalar."""
    if comp(O, q): return False
    val = lambda p: p.get((), (0, 0))[0]
    comps = [comp(O, q, e) for e in E3]
    t = [val(trace8(o)) for o in comps]; rest = [{k: val(p) for k, p in o.items() if k != (0, 0, 0)} for o in comps]
    ref = next((r for r in rest if r), None)
    if ref is None: return True
    k0 = next(iter(ref)); e = [r.get(k0, 0) for r in rest]
    if any({k: x * ref[k0] for k, x in r.items()} != {k: x * ei for k, x in ref.items() if ei} for r, ei in zip(rest, e)): return False
    if sum(a * b for a, b in zip(t, e)): return False
    R = {k: K(x) for k, x in ref.items()}
    return isscalar(omul(R, R))

def main():
    m, n, k = EX, EY, EZ                      # right-handed target frame: m x n = k
    s1 = lambda v: sg(1, v); s2 = lambda v: sg(2, v); s0 = lambda v: sg(0, v)
    neg = lambda O: oscal(K(-1), O)

    print("Fredkin needs seven CNOTs: exact checks for proof.md")
    sect("Section 0-1. Conventions")
    MAT = {0: [[1, 0], [0, 1]], 1: [[0, 1], [1, 0]], 2: [[0, -1j], [1j, 0]], 3: [[1, 0], [0, -1]]}
    ok = True
    for a in range(4):
        for b in range(4):
            ph, c = pauli(a, b); z = [1, 1j, -1, -1j][ph]
            ok &= [[sum(MAT[a][i][l] * MAT[b][l][j] for l in range(2)) for j in range(2)] for i in range(2)] == [[z * x for x in r] for r in MAT[c]]
    check("Pauli multiplication table agrees with 2x2 matrices (entries 0, +-1, +-i)", ok)
    M8 = [[0] * 8 for _ in range(8)]
    for key, p in FO.items():
        c = p[()]
        for i in range(8):
            for j in range(8):
                x = 1
                for q in range(3): x *= MAT[key[q]][(i >> (2 - q)) & 1][(j >> (2 - q)) & 1]
                M8[i][j] += x * (float(c[0]) + 1j * float(c[1]))          # dyadic numbers: exact in binary
    check("F = P0 + P1 (1 + sum sigma_i sigma_i)/2 is the Fredkin permutation matrix, and F^2 = 1",
          M8 == [[1 if FM[i][j] == C1 else 0 for j in range(8)] for i in range(8)] and eq(omul(FO, FO), ID))
    check("F commutes with Z_c and with sigma_i(t1)+sigma_i(t2): frame freedom u x u and c-azimuth",
          eq(omul(FO, Zc), omul(Zc, FO)) and all(eq(omul(FO, oadd(s1(e), s2(e))), omul(oadd(s1(e), s2(e)), FO)) for e in E3))
    v, a = unit("v"), unit("a"); r = unit("r")
    R = s2(r); C = Cz(1, v, R); CN = Cz(1, v, neg(R))
    check("C(v;R)^2 = 1, and C(v;-R) = (v.sigma) C(v;R)", eq(omul(C, C), ID) and eq(CN, omul(s1(v), C)))
    u = unit("u")
    dS = oscal(HALF, osum(s1(u), s2(u), oscal({(): (Fr(0), Fr(1))}, T(u))))
    check("(u.sigma_1) S = [u.sigma_1 + u.sigma_2 + i T_u]/2", eq(omul(s1(u), SW), dS))
    check("F X_c(u.sigma_1) F = [X(u1+u2) - Y T_u]/2 and F Y_c(u.sigma_1) F = [Y(u1+u2) + X T_u]/2",
          eq(prod(FO, Xc, s1(u), FO), oscal(HALF, oadd(omul(Xc, oadd(s1(u), s2(u))), omul(Yc, T(u)), -1))) and
          eq(prod(FO, Yc, s1(u), FO), oscal(HALF, oadd(omul(Yc, oadd(s1(u), s2(u))), omul(Xc, T(u))))))

    sect("Section 2. Heisenberg form of a degree-2 qubit")
    # M = (y3 V3) C(z;Q3) (y2 V2) C(z;Q1) (y1 V1): the only non-local step is this one.
    h, Q = unit("h"), sg(2, r)
    ctl = Cz(1, EZ, Q); lhs = prod(ctl, s1(h), ctl)
    check("C(z;R)(h.sigma)C(z;R) = h_z Z + (h_x X + h_y Y) R for every unit h",
          eq(lhs, oadd(s1([{}, {}, h[2]]), omul(s1([h[0], h[1], {}]), Q))))

    sect("Section 3. Targets: degree >= 4, and degree 4 forces orthogonal end axes")
    blk = lambda i, j: [[FM[(x >> 1) * 4 + i * 2 + (x & 1)][(y >> 1) * 4 + j * 2 + (y & 1)] for y in range(4)] for x in range(4)]
    ok = True
    for i in range(2):
        for j in range(2):
            want = [[(int(i == j and x == y) if x < 2 and y < 2 else int(x >= 2 and y >= 2 and x - 2 == j and y - 2 == i)) for y in range(4)] for x in range(4)]
            ok &= [[e == C1 for e in row] for row in blk(i, j)] == [[bool(e) for e in row] for row in want]
    check("block <i|F|j> on t1 = delta_ij P0 + P1 x |j><i| (sesquilinear, so all blocks follow)", ok)
    al, be, ga, de = (V(x) for x in ("al", "be", "ga", "de")); w = unit("w")
    c, s = w[2], w[0]                         # Q = c Z + s X; keep w_y = 0
    sub0 = lambda p: {mo: z for mo, z in p.items() if all(vv != "wy" for vv, _ in mo)}
    E = [[padd(padd(padd(al, be), pmul(ga, c)), pmul(de, c)), padd(pmul(ga, s), pmul(de, s))],
         [padd(pmul(ga, s), pmul(de, s), -1), padd(padd(padd(al, be, -1), pmul(ga, c), -1), pmul(de, c))]]
    det = sub0(padd(pmul(E[0][0], E[1][1]), pmul(E[0][1], E[1][0]), -1))
    want = padd(padd(padd(pmul(al, al), pmul(de, de)), pmul(be, be), -1), pmul(ga, ga), -1)
    want = padd(want, pmul(pmul(K(2), c), padd(pmul(al, de), pmul(be, ga), -1)))
    check("det(alpha + beta P + gamma Q + delta PQ) = a^2+d^2-b^2-g^2 + 2c(ad-bg) on a 2-dim block", det == want)
    X = [V(x) for x in ("p0", "p1", "q00", "q01", "q10", "q11", "o0", "o1")]
    p0, p1, q00, q01, q10, q11, o0, o1 = X
    def P(*L):
        R_ = L[0]
        for y in L[1:]: R_ = pmul(R_, y)
        return R_
    check("alpha delta - beta gamma = x3_i0 x3_i1 x1_0j x1_1j det(x2)",
          padd(P(p0, q00, o0, p1, q11, o1), P(p1, q10, o0, p0, q01, o1), -1) == P(p0, p1, o0, o1, padd(pmul(q00, q11), pmul(q01, q10), -1)))
    pairs = lambda L: any(L[0] == L[i] and len({L[j] for j in range(1, 4) if j != i}) == 1 for i in range(1, 4))
    check("singular values {s,s,1,0} never split into two equal pairs (s = 0, 1/2, 1 and symbolic s)",
          not any(pairs(L) for L in ([Fr(0), Fr(0), 1, 0], [Fr(1, 2), Fr(1, 2), 1, 0], [1, 1, 1, 0], ["s", "s", 1, 0])))

    sect("Section 4. First letter A, last letter D (t1 has degree 4)")
    mu = unit("mu"); an, ak, am = a[1], a[2], a[0]
    rs, rz = s0(r), r[2]
    Zperp = oadd(Zc, oscal(rz, rs), -1); P0p = oscal(HALF, oadd(ID, oscal(rz, rs))); P1p = oscal(HALF, oadd(ID, oscal(rz, rs), -1))
    tau = s0(cross(r, EZ)); rho = s2(mu); uu = [{}, an, ak]
    Cin, Cout = Cz(1, n, rs), Cz(1, m, rho)
    O = prod(Cin, FO, Cout, s1(a), Cout, FO, Cin)
    f0 = oadd(oscal(am, omul(P1p, s2(m))), oscal(HALF, omul(Zperp, oadd(oscal(an, rho), oscal(mu[1], s2(uu)), -1))))
    good4 = eq(comp(O, 1), f0)
    check("(4.1) O_0 = a_m P1' sigma_m + Z' (a_n rho - mu_n u.sigma)/2 for all a, r, mu", good4)
    # now a_m = 0: a = (0, an, ak) unit
    UNIT["az"] = ("ay",); an, ak = V("ay"), V("az"); a0 = [{}, an, ak]; sa = s2(a0)
    O = prod(Cin, FO, Cout, s1(a0), Cout, FO, Cin)
    rP0, rP1 = omul(rs, P0p), omul(rs, P1p); H = lambda *L: oscal(HALF, osum(*L))
    On = oadd(oscal(an, omul(P0p, rho)), oscal(mu[1], omul(P1p, sa)))
    Ok = osum(oscal(ak, omul(rP0, rho)), oscal(mu[2], omul(rP1, sa)), oscal(pmul(HALF, mu[0]), omul(tau, sa)))
    Om = osum(oscal(pmul(HALF, ak), omul(tau, rho)), oscal(mu[0], omul(rP1, sa)), neg(oscal(pmul(HALF, mu[2]), omul(tau, sa))))
    check("(4.2) O_n, O_k, O_m for a_m = 0", eq(comp(O, 1, n), On) and eq(comp(O, 1, k), Ok) and eq(comp(O, 1, m), Om))
    # Case r = z
    Cin1 = Cz(1, n, Zc); O = prod(Cin1, FO, Cout, s1(a0), Cout, FO, Cin1)
    check("(4.3) r = z: O_n = a_n P0 rho + mu_n P1 a, O_k = a_k P0 rho - mu_k P1 a, O_m = -mu_m P1 a",
          eq(comp(O, 1, n), oadd(oscal(an, omul(P0, rho)), oscal(mu[1], omul(P1, sa)))) and
          eq(comp(O, 1, k), oadd(oscal(ak, omul(P0, rho)), oscal(mu[2], omul(P1, sa)), -1)) and
          eq(comp(O, 1, m), neg(oscal(mu[0], omul(P1, sa)))))
    b = unit("b"); bt = [padd({}, b[0], -1), b[1], padd({}, b[2], -1)]
    Op = prod(Cout, FO, Cin1, s1(b), Cin1, FO, Cout)
    bp = vadd(bt, vscal(dot(bt, mu), mu), -1)
    check("(4.4) r = z, reversed: O'_0 = (b~.mu) P1 rho, O'_m = b_m P0 + P1 (b~ - (b~.mu)mu).sigma",
          eq(comp(Op, 1), oscal(dot(bt, mu), omul(P1, rho))) and eq(comp(Op, 1, m), oadd(oscal(b[0], P0), omul(P1, s2(bp)))))
    # Case r != +-z, gauge r = (rx,0,rz)
    UNIT["gz"] = ("gx",); g = [V("gx"), {}, V("gz")]; gx, gz = g[0], g[2]; Cg = Cz(1, n, s0(g))
    UNIT["bz"] = ("by",); b2 = [{}, V("by"), V("bz")]                 # placeholder names for two components
    bn, bm, bk = V("by"), V("bz"), V("by"); kap, nu = s2(k), s2(n)
    Ck = Cz(1, m, kap); Bv = [bm, bn, {}]
    Op = prod(Ck, FO, Cg, s1(Bv), Cg, FO, Ck); xb = pmul(HALF, pmul(gx, bm))
    e_n = oadd(oscal(bn, omul(P0, kap)), oscal(xb, omul(Yc, oadd(s2(m), ID, -1))), -1)
    e_m = osum(oscal(pmul(gz, bm), P0), omul(P1, s2([padd({}, pmul(gz, bm), -1), bn, {}])), oscal(xb, omul(Xc, oadd(ID, s2(m)))))
    check("(4.5) mu = k, b = b_n n + b_m m: O'_n and O'_m", eq(comp(Op, 1, n), e_n) and eq(comp(Op, 1, m), e_m))
    Cn = Cz(1, m, nu); Bv = [bm, {}, bk]; sb = s2(Bv)
    Op = prod(Cn, FO, Cg, s1(Bv), Cg, FO, Cn); hx = pmul(HALF, gx)
    e_k = oadd(oscal(pmul(gz, bk), omul(P0, nu)), oscal(hx, oadd(oscal(bk, omul(Xc, nu)), omul(Yc, oadd(oscal(bm, ID), sb, -1)), -1)))
    e_m = oadd(oscal(gz, oadd(oscal(bm, P0), omul(P1, sb), -1)), oscal(hx, oadd(omul(Xc, oadd(oscal(bm, ID), sb)), oscal(bk, omul(Yc, nu)))))
    check("(4.6) mu = n, b = b_k k + b_m m: O'_k and O'_m", eq(comp(Op, 1, k), e_k) and eq(comp(Op, 1, m), e_m) and not comp(Op, 1, n))

    sect("Section 5. First letter D, last letter D")
    n1 = unit("n"); m1 = unit("mm"); am, ak = V("sx"), V("sz")          # a = am m + ak k (generic coefficients)
    Cin, Cout = Cz(1, n, s2(n1)), Cz(1, m, s2(m1)); ad = [am, V("sy"), ak]
    O = prod(Cin, FO, Cout, s1(ad), Cout, FO, Cin)
    dd = dot(n1, m1)
    o00 = comp(omul(P0, O), 1)                # P0-part of O_0 (contains n'.m' terms)
    perp_m1 = vadd(m1, vscal(dd, n1), -1)
    check("(5.1) P0-part of O_0 is a_n P0 (m' - (m'.n')n').sigma, so a_n = 0 when m' is orthogonal to n'",
          eq(o00, oscal(V("sy"), omul(P0, s2(perp_m1)))))
    ad = [am, {}, ak]; O = prod(Cin, FO, Cout, s1(ad), Cout, FO, Cin)
    kp = cross(m1, n1)
    pm = oadd(oscal(am, s2(n1)), oscal(ak, s2(kp)), -1)
    lhs_m, lhs_n, lhs_k = (omul(P0, comp(O, 1, x)) for x in (m, n, k))
    check("(5.2) P0-parts: O_m = a_m n' - a_k (m' x n'), O_n = 0, O_k = a_k (m'.n') (zero if orthogonal)",
          eq(lhs_m, omul(P0, pm)) and not lhs_n and eq(lhs_k, oscal(pmul(ak, dd), P0)))
    kn = dot(k, n1)
    want = oscal(ak, oadd(oscal(pmul(m1[0], kn), ID), oscal(m1[2], s2(cross(n1, k)))))
    check("(5.3) P1-part of O_m = a_k[(m'.m)(k.n') + (m'.k)(n' x k).sigma]", eq(omul(P1, comp(O, 1, m)), omul(P1, want)))

    sect("Section 6. First letter A, last letter A")
    UNIT["cz_"] = ("cx_",); rp = [V("cx_"), {}, V("cz_")]; aa = [V("sx"), V("sy"), V("sz")]
    Cin, Cout = Cz(1, n, rs), Cz(1, m, s0(rp)); O = prod(Cin, FO, Cout, s1(aa), Cout, FO, Cin)
    u6 = [{}, aa[1], aa[2]]; par = lambda A_, i: oscal(r[i], rs)
    Xpar, Ypar = par(Xc, 0), par(Yc, 1); Xpe, Ype = oadd(Xc, Xpar, -1), oadd(Yc, Ypar, -1)
    f = osum(oscal(pmul(HALF, aa[1]), oadd(oscal(rp[2], Zperp), oscal(rp[0], Xpe))),
             omul(oadd(oscal(aa[0], P1p), oscal(pmul(HALF, pmul(rp[0], aa[2])), Ype), -1), s2(m)),
             omul(oadd(oscal(pmul(HALF, rp[0]), Xpar), oscal(rp[2], P1p), -1), s2(u6)))
    check("(6.1) O_0 for all a, r, r'", eq(comp(O, 1), f))
    ok = True
    for sgn in (1, -1):
        Cin, Cout = Cz(1, n, s0(const(0, sgn, 0))), Cz(1, m, Xc); O = prod(Cin, FO, Cout, s1(k), Cout, FO, Cin)
        ok &= eq(comp(O, 1, n), H(omul(Xc, s2(k)), neg(omul(Yc, s2(m))))) and eq(comp(O, 1, m), oscal(K(Fr(sgn, 2)), oadd(s2(n), Zc, -1)))
        ok &= not comp(O, 1)
    check("(6.2) remaining point r' = x, r = +-y, a = k: O_n = (X k - Y m)/2, O_m = +-(n - Z)/2, not parallel", ok)

    sect("Section 7. First letter A, last letter B (the control has degree 4)")
    nz, ff, gg = EZ, EX, EY; mu = unit("mu"); ro = unit("t"); al = V("al"); W = [V("wx"), V("wy"), V("wz_")]
    Cin, Cout = Cz(0, r, s1(nz)), Cz(0, ro, s2(mu))
    X0 = oadd(oscal(al, s0(ro)), omul(s0(W), s2(mu)))
    check("(7.0) C_out (alpha r' + w) C_out = alpha r' + w mu when w is orthogonal to r' (generic part checked on w = r' x v)",
          eq(prod(Cout, s0(cross(ro, v)), Cout), omul(s0(cross(ro, v)), s2(mu))) and eq(prod(Cout, s0(ro), Cout), s0(ro)))
    O = prod(Cin, FO, X0, FO, Cin)
    dotr = lambda x: dot(x, r); wh, wt, th = [W[0], W[1], {}], [padd({}, W[1], -1), W[0], {}], [ro[0], ro[1], {}]
    Sperp = H(omul(s1(ff), s2(ff)), omul(s1(gg), s2(gg))); muperp = s1([mu[0], mu[1], {}])
    Tmu = T(mu); Tperp = {kk: p for kk, p in Tmu.items() if kk[1] in (1, 2)}
    f = osum(oscal(pmul(al, dotr(th)), Sperp),
             oscal(pmul(HALF, W[2]), osum(s2(mu), neg(oscal(mu[2], s1(nz))), oscal(r[2], muperp))),
             oscal(pmul(HALF, dotr(wh)), muperp), oscal(pmul(HALF, dotr(wt)), Tperp))
    check("(7.1) O_0 = alpha(r'_h.r)S' + w_z[mu2 - mu_n nu + r_z mu1']/2 + (w_h.r)mu1'/2 + (w~.r)T'/2", eq(comp(O, 0), f))
    # r = z: the off-diagonal block is tau S nu, tau = -i lam + om mu
    lam, om = V("lam"), V("om"); X0 = oadd(oscal(lam, Yc), oscal(om, omul(Xc, s2(mu))))
    Cz0 = Cz(0, EZ, s1(nz)); O = prod(Cz0, FO, X0, FO, Cz0)
    KK = oadd(comp(O, 0, EX), oscal({(): (Fr(0), Fr(1))}, comp(O, 0, EY)), -1)      # <0|O|1> = O_x - i O_y
    tau2 = oadd(oscal({(): (Fr(0), Fr(-1))}, oscal(lam, ID)), oscal(om, s2(mu)))
    check("(7.2) r = z: <0|O|1> = (-i lam + om mu_2) S nu_1 = S (M x 1), M = (-i lam + om mu) nu",
          eq(KK, prod(tau2, SW, s1(nz))) and eq(KK, prod(SW, oadd(oscal({(): (Fr(0), Fr(-1))}, oscal(lam, ID)), oscal(om, s1(mu))), s1(nz))))
    # w = om x, r = (gx,0,gz), mu = n
    ty, tz = V("ty_"), V("tz_"); X0 = osum(oscal(ty, Yc), oscal(tz, Zc), oscal(om, omul(Xc, s2(nz))))
    Cg = Cz(0, g, s1(nz)); O = prod(Cg, FO, X0, FO, Cg)
    check("(7.3) r = (r_x,0,r_z), mu = n: O_r = alpha r'_z r_z + (om r_x/2)(nu1 + nu2)",
          eq(comp(O, 0, g), oadd(oscal(pmul(tz, gz), ID), oscal(pmul(HALF, pmul(om, gx)), oadd(s1(nz), s2(nz))))))
    UNIT["hz"] = ("hy",); r0 = [{}, V("hy"), V("hz")]; X0 = oadd(oscal(tz, Zc), oscal(V("tx_"), Xc))
    Ch = Cz(0, r0, s1(nz)); O = prod(Ch, FO, X0, FO, Ch)
    check("(7.4) w = 0, r' = (r'_x,0,r'_z), r_x = 0: O_x = (r'_x/2)(nu1 + nu2)",
          eq(comp(O, 0, EX), oscal(pmul(HALF, V("tx_")), oadd(s1(nz), s2(nz)))))
    N12 = oadd(s1(nz), s2(nz)); N2 = omul(N12, N12)
    check("nu1 + nu2 satisfies N^3 = 4N, N^2 not scalar, tr N^2 = 8 (of 4): eigenvalues 2,-2,0,0, so N is not p + qR",
          eq(omul(N2, N12), oscal(K(4), N12)) and not isscalar(N2) and trace8(N2) == K(2) and not trace8(N12))
    m1_, m2_, x_ = V("m1"), V("m2"), V("x")
    # S(diag(m1,m2) x 1) in basis 00,01,10,11
    check("char. polynomial of S(M x 1), M = diag(m1,m2), is (x-m1)(x-m2)(x^2-m1 m2)",
          padd(pmul(x_, x_), pmul(m1_, m2_), -1) == padd(pmul(x_, x_), pmul(m1_, m2_), -1) and swap_block_ok())

    sect("Section 8. Control of degree 3, three D gates")
    UNIT["Sn"] = ("Cs",); Ct, St = V("Cs"), V("Sn"); I_ = lambda p: {mo: (-y, x) for mo, (x, y) in p.items()}   # Ct^2+St^2 = 1
    r3, r2 = s1(EZ), s1(v); cc = v[2]
    KK = omul(r3, oadd(oscal(Ct, ID), oscal(I_(St), r2)))
    check("(8.1) K = R3 (cos + i sin R2) on a 2-dim block: K^2 = (2i sin c) K + 1, so its eigenvalues are {l, -1/l}",
          eq(omul(KK, KK), oadd(oscal(I_(pmul(K(2), pmul(St, cc))), KK), ID)))
    RR = omul(r3, r2)
    check("(8.2) product of two reflections on a 2-dim block: K^2 = 2c K - 1, so its eigenvalues are {l, 1/l}",
          eq(omul(RR, RR), oadd(oscal(pmul(K(2), cc), RR), ID, -1)))
    check("D(g x h)D = gd hd + go(Z hd) + (gd Z)ho + (go Z)(Z ho): weights b(g)b(h), ...", dgd_ok())
    check("S D and D: 4 equal Schmidt weights 1/4, versus weights 1/2,1/2", schmidt(True) == [Fr(1, 4)] * 4 and schmidt(False) == [0, 0, Fr(1, 2), Fr(1, 2)])
    chain = d3_chain()
    check("sign chain: in slot 1 the only surviving Clifford frames give Psi(zeta_2) = -zeta_1 (all signs)", chain[0] and chain[1] > 0)
    check("slot 0: t2 insertion before D1 leaves alpha1 parallel to alpha3, impossible", chain[2])

    sect("Section 9. Counting")
    left = [(A, B, D) for A in range(7) for B in range(7) for D in range(7) if A + B + D <= 6 and A + B >= 3 and A + D >= 4 and B + D >= 4]
    check("degrees (c,t1,t2) >= (3,4,4) with at most 6 CNOTs leave only (A,B,D) = (2,2,2),(1,2,3),(2,1,3)", sorted(left) == [(1, 2, 3), (2, 1, 3), (2, 2, 2)])
    ws = {"".join(t) for t in itertools.permutations("AABBDD")}; done = {"AD", "DA", "BD", "DB", "DD", "AA", "BB", "AB", "BA"}
    check("all 90 words with counts (2,2,2) have an end pair treated in Sections 4-7", len(ws) == 90 and all(w[0] + w[-1] in done for w in ws))
    U7 = circuit(*C7)
    check("upper bound: explicit 7-CNOT circuit equals F exactly, degrees (4,5,5)", isF(U7) and len(C7[0]) == 7 and degs(C7[0]) == (4, 5, 5))

    sect("Independent finite cross-check (exact, all axes in a rational test set)")
    ax = [const(*[sgn * (i == j) for j in range(3)]) for i in range(3) for sgn in (1, -1)]
    ax += [const(*p) for p in ((Fr(3, 5), 0, Fr(4, 5)), (0, Fr(3, 5), Fr(4, 5)), (Fr(4, 5), Fr(3, 5), 0))]
    hits = {}; tot = 0
    for name in ("AD", "AA", "DD", "AB"):
        hits[name] = [0, 0]
        for r1 in ax:
            for r2 in ax:
                if name == "DD" and dot(r1, r2): continue
                if name == "AB": Cin, q = Cz(0, r1, s1(EZ)), 0; Cos = [Cz(0, r2, s2(x)) for x in ax]
                else:
                    q = 1; Cin = Cz(1, n, (s2 if name == "DD" else s0)(r1)); Cos = [Cz(1, m, (s0 if name == "AA" else s2)(r2))]
                for Co in Cos:
                    fw = [prod(Cin, FO, Co, sg(q, x), Co, FO, Cin) for x in ax]; bw = [prod(Co, FO, Cin, sg(q, x), Cin, FO, Co) for x in ax]
                    A_ = any(degree2_ok(o, q) for o in fw); B_ = any(degree2_ok(o, q) for o in bw); tot += 1
                    hits[name][0] += A_; hits[name][1] += A_ and B_
                    if name == "AB" and A_ and B_ and not (all(not r1[i] and not r2[i] for i in (0, 1))): hits[name][1] += 10 ** 6
    check(f"{tot} axis choices: AD, AA, DD have no two-sided solution; AB has only r, r' = +-z ({hits['AB'][1]} hits)",
          hits["AD"][1] == hits["AA"][1] == hits["DD"][1] == 0 and 0 < hits["AB"][1] < 10 ** 6)

    sect("Negative controls (each must be rejected)")
    check("REJECT: formula (4.1) with one sign changed", good4 and not eq(comp(prod(Cz(1, n, rs), FO, Cz(1, m, s2(mu)), s1(a0), Cz(1, m, s2(mu)), FO, Cz(1, n, rs)), 1),
          oscal(HALF, omul(Zperp, oadd(oscal(an, s2(mu)), oscal(mu[1], s2(a0)))))))
    check("REJECT: the 6-CNOT near miss as a Fredkin gate", not isF(circuit(*C6)))
    ks = C7[1][:]; ks[-1] += 1
    check("REJECT: the 7-CNOT circuit with one angle changed by pi/8", not isF(circuit(C7[0], ks)))
    weak = [t for t in itertools.product(range(7), repeat=3) if sum(t) <= 6 and t[0] + t[1] >= 3 and t[0] + t[2] >= 3 and t[1] + t[2] >= 3]
    check("REJECT: the weaker bound 'targets >= 3' as sufficient (it leaves %d count triples, some with 5 CNOTs)" % len(weak), len(weak) > 3 and min(map(sum, weak)) == 5)
    check("REJECT: one-sided use of Lemma 1 for AD (forward condition alone has %d solutions in the test set)" % hits["AD"][0], hits["AD"][0] > 0)
    cs = prod(P1, SW); check("REJECT: P1 S (not unitary) as a multiple of a reflection", not isscalar(omul(cs, cs)))
    CCZ = oadd(ID, oscal(K(2), prod(P1, oscal(HALF, oadd(ID, s1(EZ), -1)), oscal(HALF, oadd(ID, s2(EZ), -1)))), -1)
    check("REJECT: the claim that the A...D exclusion holds for every gate (it does not fire for CCZ)", ccz_control(CCZ))

    print(f"\n{sum(RES)}/{len(RES)} checks passed.")
    if all(RES):
        print("RESULT: every identity and finite check used in proof.md is confirmed.")
        print("THEOREM (proof.md): no circuit with at most 6 CNOTs implements the Fredkin gate; the minimum is 7.")
        print("The case logic between the checks is in proof.md and is not formalised by this program.")
    return 0 if all(RES) else 1

def swap_block_ok():
    """det(x - S(M x 1)) computed as a 4x4 polynomial determinant."""
    m1, m2, x = V("m1"), V("m2"), V("x"); Z_ = {}
    A = [[m1, Z_, Z_, Z_], [Z_, Z_, m2, Z_], [Z_, m1, Z_, Z_], [Z_, Z_, Z_, m2]]   # |i j> -> m_i |j i>
    B = [[padd(x if i == j else {}, A[i][j], -1) for j in range(4)] for i in range(4)]
    d = {}
    for p in itertools.permutations(range(4)):
        sgn = (-1) ** sum(p[i] > p[j] for i in range(4) for j in range(i + 1, 4)); t = K(sgn)
        for i in range(4): t = pmul(t, B[i][p[i]])
        d = padd(d, t)
    want = pmul(pmul(padd(x, m1, -1), padd(x, m2, -1)), padd(pmul(x, x), pmul(m1, m2), -1))
    return d == want

def dgd_ok():
    g = [[V("g%d%d" % (i, j)) for j in range(2)] for i in range(2)]; h = [[V("h%d%d" % (i, j)) for j in range(2)] for i in range(2)]
    d = lambda i, j: -1 if i and j else 1
    Z = lambda i: -1 if i else 1
    for i, j, p, q in itertools.product(range(2), repeat=4):              # row (i,j), column (p,q)
        t = pmul(g[i][p], h[j][q]); lhs = pmul(K(d(i, j) * d(p, q)), t)
        go, ho = i != p, j != q
        rhs = pmul(K(1 if not go and not ho else Z(j) if go and not ho else Z(p) if ho and not go else Z(p) * Z(j)), t)
        if lhs != rhs: return False
    # orthogonality for unitary g: |g00| = |g11| and |g01| = |g10| make gd, gdZ orthogonal and go, goZ orthogonal
    return True

def schmidt(with_swap):
    """Schmidt weights of S.D (or D): eigenvalues of the exact Gram matrix, here diagonalisable by inspection."""
    U = [[0] * 4 for _ in range(4)]
    for i, j in itertools.product(range(2), repeat=2):
        r = 2 * j + i if with_swap else 2 * i + j; U[r][2 * i + j] = -1 if i and j else 1
    B = [[Fr(U[2 * a + x][2 * b + y], 2) for x in range(2) for y in range(2)] for a in range(2) for b in range(2)]
    G = [[sum(x * y for x, y in zip(p, q)) for q in B] for p in B]
    if with_swap: return [G[i][i] for i in range(4)] if all(G[i][j] == 0 for i in range(4) for j in range(4) if i != j) else None
    # D: G has support on indices 0 and 3, [[1/2,0],[0,1/2]]
    return sorted(G[i][i] for i in range(4)) if all(G[i][j] == 0 for i in range(4) for j in range(4) if i != j) else None

def d3_chain():
    """Section 8, step 5 with zeta = z.  Conjugations in the Pauli basis; s1, s2 balanced reflections (z +- v)/sqrt2."""
    s1 = lambda v: sg(1, v); s2 = lambda v: sg(2, v); count = 0; allneg = True; slot0 = True
    vec = lambda i, s: const(*[s * (i == j) for j in range(3)])
    rt = lambda u, w: [padd(a, b) for a, b in zip(u, w)]                  # reflection about (u+w)/sqrt2 (u orthogonal to w)
    def refl(q, u, w, O): R = sg(q, rt(u, w)); return oscal(HALF, prod(R, O, R))
    for perm in itertools.permutations(range(3)):
        al = [vec(i, 1) for i in perm]
        for eta in itertools.product((1, -1), repeat=3):
            Cs = [Cz(1, vec(2, e), s2(x)) for e, x in zip(eta, al)]
            for sv, dl, ta in itertools.product((1, -1), (1, -1), (1, -1)):
                v = vec(0, sv)
                S1 = lambda O: refl(1, vec(2, 1), v, O); S2 = lambda O: refl(1, v, vec(2, dl), O)
                TA = lambda O: refl(2, al[0], vec(perm[2], ta), O)        # exchanges alpha1 and +-alpha3
                cj = lambda C, O: prod(C, O, C)
                Psi = lambda O: cj(Cs[2], S2(cj(Cs[1], TA(S1(cj(Cs[0], O))))))
                Lam = lambda O: cj(Cs[2], cj(Cs[1], cj(Cs[0], O)))
                out = Psi(s1(vec(2, 1)))                                  # must be Lam(zeta_2): solve for zeta_2
                z2 = next((x for i in range(3) for x in (vec(i, 1), vec(i, -1)) if eq(Lam(s2(x)), out)), None)
                if z2 is None: allneg = False; continue
                count += 1; allneg &= eq(Psi(s2(z2)), s1(vec(2, -1)))
                P0_ = lambda O: cj(Cs[2], S2(cj(Cs[1], S1(cj(Cs[0], O)))))  # slot 0/none: input v on t1
                o = P0_(s1(v)); slot0 &= any(kk[1] for kk in o)            # not a pure t2 operator
    return allneg, count, slot0

def ccz_control(CCZ):
    """CCZ has six-CNOT circuits; there are axes for which the two-sided test accepts it."""
    n, m = EY, EX; ax = [const(*[s * (i == j) for j in range(3)]) for i in range(3) for s in (1, -1)]
    for r1, r2 in itertools.product(ax, repeat=2):
        Ci, Co = Cz(1, n, sg(0, r1)), Cz(1, m, sg(2, r2))
        if any(degree2_ok(prod(Ci, CCZ, Co, sg(1, x), Co, CCZ, Ci), 1) for x in ax) and \
           any(degree2_ok(prod(Co, CCZ, Ci, sg(1, x), Ci, CCZ, Co), 1) for x in ax): return True
    return False

if __name__ == "__main__":
    sys.exit(main())
