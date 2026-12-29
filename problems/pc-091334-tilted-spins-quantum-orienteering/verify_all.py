#!/usr/bin/env python3
"""Independent verifier for proof.md (OP-0073 / #12448).

Standard library only, single thread.   Run:  python3 -I -B verify_all.py
[E] exact integer/rational   [I] outward-rounded interval arithmetic (rigorous)
[F] floating-point cross-check, not part of any proof   [N] negative control (must fail)
"""
import cmath, math, random, sys
from fractions import Fraction as Fr
from itertools import product, permutations
from math import factorial as fac, inf, nextafter

COUNT = {"E": 0, "I": 0, "F": 0, "N": 0}
def check(kind, name, ok, info=""):
    COUNT[kind] += 1
    print("%s %02d [%s] %s%s" % ("PASS" if ok else "FAIL", sum(COUNT.values()), kind, name, "  {" + info + "}" if info else ""))
    if not ok:
        print("VERIFICATION FAILED"); sys.exit(1)

# ---------------------------------------------------------------- intervals
def dn(x): return nextafter(x, -inf)
def up(x): return nextafter(x, inf)
def add(a, b): return (dn(a[0]+b[0]), up(a[1]+b[1]))
def neg(a): return (-a[1], -a[0])
def sub(a, b): return (dn(a[0]-b[1]), up(a[1]-b[0]))
def mul(a, b):
    p = (a[0]*b[0], a[0]*b[1], a[1]*b[0], a[1]*b[1]); return (dn(min(p)), up(max(p)))
def inv(a):
    if a[0] <= 0: raise ZeroDivisionError("interval contains 0")
    return (dn(1/a[1]), up(1/a[0]))
def sq(a):
    lo = 0.0 if a[0] <= 0 <= a[1] else min(abs(a[0]), abs(a[1])); hi = max(abs(a[0]), abs(a[1]))
    return (max(0.0, dn(lo*lo)), up(hi*hi))
def rt(a):
    if a[1] < 0: raise ValueError("sqrt of a negative interval")
    return (max(0.0, dn(math.sqrt(max(a[0], 0.0)))), up(math.sqrt(a[1])))
def I(p, q=1):
    f = Fr(p)/Fr(q); v = f.numerator/f.denominator; return (dn(v), up(v))
def total(xs):
    s = (0.0, 0.0)
    for x in xs: s = add(s, x)
    return s
s2, s3, s5, s10, s15, s59 = (rt(I(k)) for k in (2, 3, 5, 10, 15, 59))
XA4 = add(mul(I(2, 3), inv(s5)), mul(I(1, 3), s2))                       # 2/(3 sqrt5)+sqrt2/3
DELTA = mul(I(1, 6), sub(mul(I(2), inv(s5)), inv(s2)))
CC = mul(I(4), inv(s15))
LAM0 = rt(I(3, 5)); LAM1 = mul(I(1, 15), add(I(5), mul(I(2), s10)))

# ---------------------------------------------------------------- intervals with gradient (3 variables)
class J:
    __slots__ = ("v", "g")
    def __init__(s, v, g): s.v = v; s.g = g                               # g None: gradient not available
Z3 = ((0.0, 0.0),)*3
def C(v): return J(v, Z3)
def A(*xs):
    r = xs[0]
    for y in xs[1:]: r = J(add(r.v, y.v), None if r.g is None or y.g is None else tuple(map(add, r.g, y.g)))
    return r
def S(x, y): return J(sub(x.v, y.v), None if x.g is None or y.g is None else tuple(map(sub, x.g, y.g)))
def M(x, y): return J(mul(x.v, y.v), None if x.g is None or y.g is None else tuple(add(mul(x.v, h), mul(y.v, k)) for h, k in zip(y.g, x.g)))
def chain(x, v, d): return J(v, None if x.g is None or d is None else tuple(mul(d, h) for h in x.g))
def Sq(x): return chain(x, sq(x.v), mul((2.0, 2.0), x.v))
def Rt(x):
    v = rt(x.v); return chain(x, v, inv(mul((2.0, 2.0), v)) if v[0] > 0 else None)
def In(x): v = inv(x.v); return chain(x, v, neg(sq(v)))
def K(c, x): return M(C(c), x)
def Ab(x):
    a = x.v
    if a[0] >= 0: return x
    if a[1] <= 0: return J(neg(a), None if x.g is None else tuple(map(neg, x.g)))
    if x.g is None: return J((0.0, max(-a[0], a[1])), None)
    m = [max(abs(h[0]), abs(h[1])) for h in x.g]; return J((0.0, max(-a[0], a[1])), tuple((-t, t) for t in m))
def Pos(x):
    a = x.v
    if a[0] >= 0: return x
    if a[1] <= 0: return J((0.0, 0.0), Z3)
    return J((0.0, a[1]), None if x.g is None else tuple((min(0.0, h[0]), max(0.0, h[1])) for h in x.g))
def clip0(x): return J((max(0.0, x.v[0]), max(0.0, x.v[1])), x.g)          # quantity known to be >= 0
ONE = C((1.0, 1.0)); H, QU, EI = I(1, 2), I(1, 4), I(1, 8)

def margin(box, sg, target):
    """The function M of (3.7) on the shell sigma=sg; variables (A, c1, c2)."""
    x = [J(b, tuple((1.0, 1.0) if i == k else (0.0, 0.0) for k in range(3))) for i, b in enumerate(box)]
    al = K(sg, x[0]); et = K(sg, clip0(S(ONE, x[0]))); two = I(2)
    P2 = clip0(K(two, M(al, x[1]))); Q2 = clip0(K(two, M(al, clip0(S(ONE, x[1])))))
    R2 = clip0(K(two, M(et, x[2]))); D2 = clip0(K(two, M(et, clip0(S(ONE, x[2])))))
    P, Q, R, D = map(Rt, (P2, Q2, R2, D2)); a = K(H, al); b = K(H, et); ab = M(a, b); PR = M(P, R)
    apb = C(mul(H, sg)); om = S(ONE, ab); a2 = Sq(a); b2 = Sq(b)
    a0 = A(K(two, M(PR, A(ONE, ab))), K(H, M(P2, R2)))
    B0 = K(inv(rt(I(12))), Sq(om))
    le = K(mul(s3, EI), Rt(A(Sq(A(P2, R2)), Sq(K(two, M(PR, apb))))))
    k = mul(s3, inv(mul(I(4), s2)))
    lf = K(k, M(Q, A(P, M(apb, R), M(b2, P)))); lg = K(k, M(D, A(R, M(apb, P), M(a2, R))))
    io = K(inv(s2), In(om)); f = M(M(Q, R), io); g = M(M(P, D), io)
    l = A(le, M(f, lf), M(g, lg)); w2 = A(Sq(A(lf, M(f, le))), Sq(A(lg, M(g, le))))
    Phi = S(Rt(A(Sq(A(B0, l)), w2)), B0)
    Y = K(I(1, 3), A(K(QU, Ab(S(R2, P2))), K(H, M(apb, PR)), K(QU, A(M(b2, P2), M(a2, R2))), K(two, A(a2, b2))))
    X = A(S(A(C(sg), M(b2, al), M(a2, et)), K(QU, A(P2, R2))), K(EI, M(PR, A(Q2, D2))))
    u = Pos(S(K(QU, S(M(PR, om), A(M(a, R2), M(b, P2)))), K(H, A(M(b, Q2), M(a, D2)))))
    d1 = K(H, Rt(Pos(S(Sq(X), K(I(4), Sq(u))))))
    loss = A(K(DELTA, a0), K(CC, Phi), M(Sq(Y), In(K(mul(two, CC), B0))), d1)
    return S(C(mul(target, sg)), loss)

def branch_and_bound(sg, target, maxn=200000):
    """True iff margin > 0 is certified on [1/2,1]x[0,1]^2. Returns (status, boxes)."""
    stack = [((0.5, 1.0), (0.0, 1.0), (0.0, 1.0))]; n = 0
    while stack:
        b = stack.pop(); n += 1
        if n > maxn: return "BUDGET", n
        m = margin(b, sg, target)
        if m.v[0] > 0: continue
        mid = tuple(((z[0]+z[1])/2,)*2 for z in b); c = margin(mid, sg, target).v
        if c[1] <= 0: return "REFUTED", n                                  # certified non-positive value at a point
        if m.g is not None:
            s = c
            for h, z, w in zip(m.g, b, mid): s = add(s, mul(h, (dn(z[0]-w[0]), up(z[1]-w[0]))))
            if s[0] > 0: continue
        i = max(range(3), key=lambda t: b[t][1]-b[t][0]); lo, hi = b[i]; md = (lo+hi)/2
        for e in ((lo, md), (md, hi)): stack.append(b[:i]+(e,)+b[i+1:])
    return "CERTIFIED", n

# ---------------------------------------------------------------- kernel K, Clebsch-Gordan, words
def cg2(j1, m1, j2, m2, jj, mm):
    """(sign, square) of the Clebsch-Gordan coefficient, exact (Racah). Fractions as arguments."""
    if m1+m2 != mm or not abs(j1-j2) <= jj <= j1+j2 or abs(m1) > j1 or abs(m2) > j2 or abs(mm) > jj: return 0, Fr(0)
    F = lambda x: fac(int(x))
    pre = Fr(int(2*jj+1)*F(jj+j1-j2)*F(jj-j1+j2)*F(j1+j2-jj), F(j1+j2+jj+1))
    pre *= F(jj+mm)*F(jj-mm)*F(j1-m1)*F(j1+m1)*F(j2-m2)*F(j2+m2)
    s = Fr(0)
    for k in range(int(j1+j2-jj)+1):
        d = [k, j1+j2-jj-k, j1-m1-k, j2+m2-k, jj-j2+m1+k, jj-j1-m2+k]
        if min(d) >= 0: s += Fr((-1)**k, math.prod(F(t) for t in d))
    return (s > 0)-(s < 0), s*s*pre
def Kker2(j, k, m, mp):
    """(sign, square) of the kernel K of Lemma 1."""
    if j == k:
        v = Fr(0) if j == 0 else m*mp/(j*(j+1)); return (v > 0)-(v < 0), v*v
    if j < k: j, k = k, j
    if j-k != 1 or max(abs(m), abs(mp)) > k: return 0, Fr(0)
    v = (j*j-m*m)*(j*j-mp*mp)/(j*j*(4*j*j-1)); return (v > 0)-(v < 0), v
def Kf(j, k, m, mp): s, v = Kker2(j, k, m, mp); return s*math.sqrt(v)
def Ki(j, k, m, mp):
    s, v = Kker2(j, k, m, mp); r = rt(I(v)) if v else (0.0, 0.0); return r if s >= 0 else neg(r)
def word_weights(N, m0):
    Jt = Fr(N, 2); F = lambda x: fac(int(x)); out = {}; j = m0
    while j <= Jt: out[j] = (2*j+1)*F(Jt-m0)*F(Jt+m0)/Fr(F(Jt-j)*F(Jt+j+1)); j += 1
    return out
def quad(N, m0, dm):
    """<J_{dm} w|V_0|J_{dm} w> for dm=+1,-1 and x(w) for dm=0, as an interval (definition used in 4.3)."""
    a2 = word_weights(N, m0); m = m0+dm
    c2 = {j: a2[j]*((j*(j+1)-m0*m) if dm else 1) for j in a2}
    s = [mul(Ki(j, j, m, m0), I(c2[j])) for j in c2 if j >= abs(m)]
    s += [mul(I(2), mul(Ki(j, j-1, m, m0), rt(I(c2[j]*c2[j-1])))) for j in c2 if j-1 in c2 and j-1 >= abs(m)]
    return total(s)
def local_gap(N):
    """S - x_A - d^2/(4 x_A) of (4.2) as an interval."""
    m0 = Fr(N % 2, 2); nU = Fr(N, 2)+m0; nD = N-nU; x = quad(N, m0, 0)
    p = sub(mul(I(nD), x), quad(N, m0, 1)); q = sub(mul(I(nU), x), quad(N, m0, -1))
    return sub(sub(add(p, q), x), mul(sq(sub(p, q)), inv(mul(I(4), x)))), x, p, q

# ---------------------------------------------------------------- exact N-spin vectors
def lower(v, N):
    """J_- on an integer vector; bit i of the index is 1 iff spin i is down."""
    w = {}
    for s, c in v.items():
        for i in range(N):
            if not s >> i & 1: w[s | 1 << i] = w.get(s | 1 << i, 0)+c
    return w
def dot(u, v): return sum(c*v.get(s, 0) for s, c in u.items())

# ---------------------------------------------------------------- floating-point helpers for cross-checks
def gauss_legendre(n):
    out = []
    for i in range(n):
        x = math.cos(math.pi*(i+.75)/(n+.5))
        for _ in range(60):
            p0, p1 = 1.0, x
            for k in range(2, n+1): p0, p1 = p1, ((2*k-1)*x*p1-(k-1)*p0)/k
            d = n*(x*p1-p0)/(x*x-1); x -= p1/d
        out.append((x, 2/((1-x*x)*d*d)))
    return out
def spinor(rng):
    z = [complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(2)]; n = math.sqrt(sum(abs(c)**2 for c in z)); return [c/n for c in z]
def tensor(ks):
    v = [1+0j]
    for k in ks: v = [a*k[0] for a in v]+[a*k[1] for a in v]
    return v                                                               # spin i <-> bit i
def haar_score(seed, kets):
    """Tr[|e><e| B(psi)] by direct integration over the group (seed must be a J_z eigenvector)."""
    N = len(kets); ng = 2*N+2; tot = 0.0
    for c, w in gauss_legendre(N+2):
        th = math.acos(c); ch, sh = math.cos(th/2), math.sin(th/2)
        for g in range(ng):
            ph = cmath.exp(-1j*math.pi*g*2/ng); r = []                     # rotation about z acts as diag(1,ph) up to phase
            for k in kets: a, b = k[0], k[1]*ph; r.append([ch*a-sh*b, sh*a+ch*b])
            amp = sum(complex(e).conjugate()*v for e, v in zip(seed, tensor(r)))
            tot += w/2/ng*c*abs(amp)**2
    return tot

# ================================================================ main
def main():
    rng = random.Random(12448); H12 = Fr(1, 2)
    print("OP-0073 verifier: Theorem 1 (N=3), Theorem 2 (N=4), Theorem 3 (strict local maximum, all N)\n")

    print("== 1. kernel, balanced word (Lemmas 1, 2) ==")
    ok = True; n = 0
    for tj in range(0, 11):
        for tk in (tj-2, tj):
            if tk < 0: continue
            j, k = Fr(tj, 2), Fr(tk, 2)
            for tm in range(-tk, tk+1, 2):
                for tmp in range(-tk, tk+1, 2):
                    m, mp = Fr(tm, 2), Fr(tmp, 2); a, b = cg2(k, m, Fr(1), Fr(0), j, m), cg2(k, mp, Fr(1), Fr(0), j, mp)
                    ok &= Kker2(j, k, m, mp) == (a[0]*b[0], a[1]*b[1]*(2*k+1)/(2*j+1)); n += 1
    check("E", "kernel K equals the Clebsch-Gordan product for all j <= 5", ok, "%d entries" % n)
    ok = True
    for N in range(2, 31):
        for m0 in ([Fr(0)] if N % 2 == 0 else [H12]):
            a2 = word_weights(N, m0); jA, jB = (Fr(N, 2)+m0)/2, (Fr(N, 2)-m0)/2
            ok &= sum(a2.values()) == 1 and all(cg2(jA, jA, jB, -jB, j, m0)[1] == v for j, v in a2.items())
    check("E", "weights a_j^2 of the balanced word: Clebsch-Gordan and sum 1, N=2..30", ok)
    ok = True
    for N in range(3, 60, 2):
        a2 = word_weights(N, H12); ok &= all(a2[j-1]*(2*j+1) >= a2[j]*(2*j-1) for j in a2 if j > H12)
    check("E", "a_{j-1}^2/a_j^2 >= (2j-1)/(2j+1) (odd N < 60)", ok)
    x3, x4 = quad(3, H12, 0), quad(4, Fr(0), 0)
    check("I", "x_A(3) encloses 31/45, i.e. F_A(3)=38/45", x3[0] <= 31/45 <= x3[1] and x3[1]-x3[0] < 1e-13, "%.15f" % x3[0])
    check("I", "x_A(4) agrees with 2/(3 sqrt5)+sqrt2/3", max(x4[0], XA4[0]) <= min(x4[1], XA4[1]) and x4[1]-x4[0] < 1e-13, "F_A(4)=%.12f" % (.5+x4[0]/2))
    tab = {3: .844444, 4: .884773, 5: .906893, 6: .923549, 7: .934157}
    check("F", "F_A table of the problem statement, N=3..7", all(abs(.5+quad(N, Fr(N % 2, 2), 0)[0]/2-v) < 6e-7 for N, v in tab.items()))
    # direct group integral against the kernel formula
    for N in (3, 4):
        m0 = Fr(N % 2, 2); nD = int(Fr(N, 2)-m0); full = (1 << N)-1
        tops = {}                                                          # multiplicity vectors by lowering operators
        if N == 3:
            tops[Fr(3, 2)] = [{0: 1}]; tops[H12] = [{1: -1, 2: -1, 4: 2}, {1: 1, 2: -1}]
        else:
            tops[Fr(2)] = [{0: 1}]
            tops[Fr(1)] = [{1 << i: -v[i] for i in range(4) if v[i]} for v in ((1, 1, -1, -1), (1, -1, 0, 0), (0, 0, 1, -1))]
            tops[Fr(0)] = [{3: 2, 12: 2, 5: -1, 6: -1, 9: -1, 10: -1}, {5: 1, 10: 1, 6: -1, 9: -1}]
        basis = {}
        for j, L0 in tops.items():
            for al, v in enumerate(L0):
                m = j
                while True:
                    nn = math.sqrt(dot(v, v)); basis[j, m, al] = [v.get(s, 0)/nn for s in range(1 << N)]
                    if m == -j: break
                    v = lower(v, N); m -= 1
        dev = 0; worst = -9
        for _ in range(6):
            kets = [spinor(rng) for _ in range(N)]; psi = tensor(kets)
            c = {key: sum(a*b for a, b in zip(v, psi)) for key, v in basis.items()}
            mp = rng.choice([m0, m0-1, m0+1])
            us = {}
            for j, L0 in tops.items():
                z = [complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in L0]; nn = math.sqrt(sum(abs(t)**2 for t in z)); us[j] = [t/nn for t in z]
            js = [j for j in tops if j >= abs(mp)]
            seed = [sum(math.sqrt(2*j+1)*us[j][al]*basis[j, mp, al][s] for j in js for al in range(len(tops[j]))) for s in range(1 << N)]
            f = 0.0
            for m in {key[1] for key in basis}:
                pr = {j: sum(complex(us[j][al]).conjugate()*c[j, m, al] for al in range(len(tops[j]))) for j in js if j >= abs(m)}
                f += sum((pr[j].conjugate()*pr[k]).real*Kf(j, k, m, mp) for j in pr for k in pr)
            dev = max(dev, abs(f-haar_score(seed, kets))); worst = max(worst, f)
        check("F", "N=%d: Lemma 1 equals a direct Haar integral (6 random tilted states and seeds)" % N, dev < 1e-10, "max deviation < 1e-10")

    print("\n== 2. Theorem 1, N=3 ==")
    T = Fr(31, 45)
    k31 = [Kker2(Fr(3, 2), H12, a, b) for a in (H12, -H12) for b in (H12, -H12)]
    check("E", "coupling constant K=sqrt2/3 and diagonal constants 4/15, 1/3", set(k31) == {(1, Fr(2, 9))} and Kker2(Fr(3, 2), Fr(3, 2), Fr(1), Fr(1)) == (1, Fr(4, 15)**2) and Kker2(H12, H12, H12, H12) == (1, Fr(1, 9)))
    # Step 2: 3/5 - eigenvalue>0 for [[1/5,s2/6],[s2/6,1/3]] and [[-1/5,..]]
    pd = lambda a, d, o2, lam: lam > a and lam > d and (lam-a)*(lam-d) > o2
    check("E", "Step 2: both 2x2 forms are below 3/5, and 3/5 < 31/45", pd(Fr(1, 5), Fr(1, 3), Fr(1, 18), Fr(3, 5)) and pd(Fr(-1, 5), Fr(1, 3), Fr(1, 18), Fr(3, 5)) and Fr(3, 5) < T)
    check("E", "Step 3: m=-1/2 form is below 0.6455", pd(Fr(-1, 15), Fr(1, 3), Fr(2, 9), Fr(6455, 10000)))
    check("E", "Step 3: AM-GM coefficients give (2/3)p + A^2/15, and 2/3+1/45 = 31/45", Fr(1, 15)+Fr(2, 3) == Fr(11, 15) and Fr(1, 3)+Fr(1, 3) == Fr(2, 3) and Fr(2, 3)+Fr(1, 45) == T)
    mu3 = mul(I(1, 15), add(I(2), s59)); slack = sub(sub(I(31, 45), mu3), mul(I(1, 45), s3))
    check("I", "Step 4: 31/45 - mu - sqrt3/45 > 0.0049", slack[0] > .0049, "%.6f" % slack[0])
    ok = True; g = 12
    for q in product(range(g+1), repeat=3):                                # e <= (sqrt3/2)(1-p) on an exact grid: check via intervals
        q = [Fr(t, g) for t in q]; b = [1-t for t in q]
        p = sum(b[i]*q[(i+1) % 3]*q[(i+2) % 3] for i in range(3))
        e = total(mul(I(q[i]), rt(I(q[(i+1) % 3]*q[(i+2) % 3]*b[(i+1) % 3]*b[(i+2) % 3]))) for i in range(3))
        ok &= e[0] <= mul(mul(H, s3), I(1-p))[1]
    check("F", "Step 4: e <= (sqrt3/2)(1-p) on a 13^3 grid", ok)

    print("\n== 3. Theorem 2, N=4: constants and structure ==")
    qs = mul(sub(LAM0, XA4), inv(sub(LAM0, LAM1))); kap = mul(qs, inv(sub(I(1), qs)))
    check("I", "q* < 0.2573 and kappa < 0.34645", qs[1] < .2573 and kap[1] < .34645, "q*=%.6f kappa=%.6f" % (qs[1], kap[1]))
    check("I", "x_A - lambda_1 > 0.01457 and 4/6 < lambda_1", sub(XA4, LAM1)[0] > .01457 and LAM1[0] > 2/3+1e-9)
    ok = LAM1[0] > 1/3+1e-9                                                # m'=1 has eigenvalue lambda_1; others strictly smaller
    for mp in (Fr(0), Fr(-1)):
        a, d, o = mp/6, mp/2, Fr(3)*(4-mp*mp)/60; ok &= pd(a, d, o, Fr(3, 4))
    a, d, o = Fr(1, 6), H12, Fr(9, 60); ok &= (a+d == Fr(2, 3)) and ((a-d)**2+4*o == Fr(32, 45)) and LAM1[0] > .75
    r = add(I(1, 3), mul(H, rt(I(32, 45)))); ok &= max(r[0], LAM1[0]) <= min(r[1], LAM1[1])
    check("I", "sector m=+-1: largest eigenvalue is lambda_1=(5+2 sqrt10)/15", ok)
    adj = lambda s, t: bin(s & t).count("1") == 1
    sets = [s for s in range(16) if bin(s).count("1") == 2]
    Am = lambda v: {s: sum(v.get(t, 0) for t in sets if adj(s, t)) for s in sets}
    top2 = lower(lower({0: 1}, 4), 4); one = [lower({1 << i: -v[i] for i in range(4) if v[i]}, 4) for v in ((1, 1, -1, -1), (1, -1, 0, 0), (0, 0, 1, -1))]
    zero = [{3: 2, 12: 2, 5: -1, 6: -1, 9: -1, 10: -1}, {5: 1, 10: 1, 6: -1, 9: -1}]
    eig = lambda v, l: all(Am(v)[s] == l*v.get(s, 0) for s in sets)
    check("E", "graph matrix has eigenvalues 4,0,-2 on spin 2,1,0; spin-0 vectors are killed by J_-", eig(top2, 4) and all(eig(v, 0) for v in one) and all(eig(v, -2) for v in zero) and all(not any(lower(v, 4).values()) for v in zero))
    e1 = sub(add(XA4, mul(I(4), DELTA)), mul(I(2), inv(s5))); e2 = sub(sub(XA4, mul(I(2), DELTA)), inv(s2))
    check("I", "x_A+4 delta = 2/sqrt5 and x_A-2 delta = 1/sqrt2 (enclosures contain 0)", e1[0] <= 0 <= e1[1] and e2[0] <= 0 <= e2[1] and e1[1]-e1[0] < 1e-13)
    check("E", "near-word step: 3e(1-e)^2 < 0.43, 2e(1-e) < 0.43, 3e^2 < 0.2 at e=0.2573, all below 1-e", all(v < 1-Fr(2573, 10000) for v in (3*Fr(2573, 10000)*Fr(7427, 10000)**2, 2*Fr(2573, 10000)*Fr(7427, 10000), 3*Fr(2573, 10000)**2)) and 3*Fr(2573, 10000)*Fr(7427, 10000)**2 < Fr(43, 100) and 3*Fr(2573, 10000)**2 < Fr(1, 5))
    # component formulas: every entry is affine in each t_i, so t in {0,1}^4 is a complete test
    ok = True
    for t in product((0, 1), repeat=4):
        psi = {}
        for s in range(16):                                                # bit set = down; spins 1,2 up (flip=down), 3,4 down (flip=up)
            c = 1
            for i in range(4): c *= (t[i] if (s >> i & 1) else 1) if i < 2 else (1 if (s >> i & 1) else t[i])
            psi[s] = c
        P, Q, R, D, a, b = t[0]+t[1], t[1]-t[0], t[2]+t[3], t[2]-t[3], t[0]*t[1], t[2]*t[3]
        v2 = [{0: 1}]
        for _ in range(4): v2.append(lower(v2[-1], 4))                     # norms^2 1,4,24,144,576
        ok &= [dot(v, psi) for v in v2] == [b, R+b*P, 2*(1+a*b+P*R), 6*(P+a*R), 24*a]
        want = ((R-b*P, 2*(1-a*b), 2*(P-a*R)), (Q*b, Q*R, 2*Q), (D, P*D, 2*D*a))
        for v, wv in zip(((1, 1, -1, -1), (1, -1, 0, 0), (0, 0, 1, -1)), want):
            h0 = {1 << i: -v[i] for i in range(4) if v[i]}; h1 = lower(h0, 4); h2 = lower(h1, 4); ok &= (dot(h0, psi), dot(h1, psi), dot(h2, psi)) == wv
            n0 = sum(z*z for z in v); ok &= (dot(h0, h0), dot(h1, h1), dot(h2, h2)) == (n0, 2*n0, 4*n0)
    ok &= [dot(v, v) for v in v2] == [1, 4, 24, 144, 576]
    check("E", "component table of 3.2 (complete test on {0,1}^4)", ok)
    ok = True
    for _ in range(200):
        t = [(rng.randint(-9, 9), rng.randint(-9, 9)) for _ in range(4)]   # Gaussian integers
        m_ = lambda x, y: (x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0]); p_ = lambda x, y, s=1: (x[0]+s*y[0], x[1]+s*y[1]); n_ = lambda x: x[0]**2+x[1]**2
        re = lambda x, y: x[0]*y[0]+x[1]*y[1]
        ph = {3: (1, 0), 12: m_(m_(t[0], t[1]), m_(t[2], t[3]))}           # keys: up set as bits
        for i in (0, 1):
            for j in (2, 3): ph[(3 & ~(1 << i)) | 1 << j] = m_(t[i], t[j])
        a0 = sum(re(ph[s], ph[u]) for s in sets for u in sets if adj(s, u))
        P, Q, R, D = p_(t[0], t[1]), p_(t[1], t[0], -1), p_(t[2], t[3]), p_(t[2], t[3], -1); ab = ph[12]
        ok &= 2*a0 == 4*re((1+ab[0], ab[1]), m_(P, R))+n_(P)*n_(R)-n_(Q)*n_(D)
        al, et = n_(t[0])+n_(t[1]), n_(t[2])+n_(t[3]); ok &= 2*al == n_(P)+n_(Q) and 2*et == n_(R)+n_(D) and sum(map(n_, ph.values())) == 1+al*et+n_(ab)
    check("E", "formula (3.4) for a_0 and w_0 on 200 random Gaussian-integer points", ok)
    sg0 = I(3576, 10000); s0 = Fr(3576, 10000); k0 = Fr(34645, 100000)
    check("E", "(3.5): kappa(1+s^2/4)-s < 0 at s=0.3576 and at s=1.4 >= 4 kappa", k0*(1+s0*s0/4)-s0 < 0 and k0*(1+Fr(14, 10)**2/4)-Fr(14, 10) < 0 and 4*k0 < Fr(14, 10))
    check("I", "phase step: delta (sigma^2/8+sigma/2) < 0.0063 < 0.01457", mul(DELTA, I(s0*s0/8+s0/2))[1] < .0063)

    # the two analytic bounds against feasible seeds and, for (3.7), against the exact second bound
    def second_bound(t):
        P, Q, R, D, a, b = t[0]+t[1], t[1]-t[0], t[2]+t[3], t[2]-t[3], t[0]*t[1], t[2]*t[3]; r2 = math.sqrt(2); cj = lambda z: z.conjugate()
        c10 = [(1-a*b)/r2, Q*R/2, P*D/2]; c20 = (1+a*b+P*R)/math.sqrt(6); c21 = (R+b*P)/2; cm = (P+a*R)/2
        cp1 = [(R-b*P)/2, Q*b/r2, D/r2]; cm1 = [(P-a*R)/2, Q/r2, D*a/r2]; nn = lambda v: sum(abs(z)**2 for z in v)
        be = [cj(c20)*u+math.sqrt(3)/2*(cj(c21)*v+cj(cm)*w) for u, v, w in zip(c10, cp1, cm1)]
        al, et = abs(t[0])**2+abs(t[1])**2, abs(t[2])**2+abs(t[3])**2; w0 = 1+al*et+abs(a*b)**2; Z = (1+al+abs(a)**2)*(1+et+abs(b)**2)
        b2 = abs(c21)**2-abs(cm)**2+2*(abs(b)**2-abs(a)**2); X = nn(cp1)+nn(cm1); u = abs(sum(cj(v)*w for v, w in zip(cp1, cm1)))
        w00 = max(0.0, w0-abs(c20)**2-nn(c10)); C0 = 4/math.sqrt(15)
        val = math.sqrt(C0*C0*nn(be)+b2*b2/9)+.5*math.sqrt(max(0, X*X-4*u*u))+2/math.sqrt(3)*math.sqrt(nn(c10)*w00)
        a0 = 2*((1+a*b).conjugate()*P*R).real+.5*(abs(P*R)**2-abs(Q*D)**2)
        return val, Z, w0, a0, al, et, P, Q, R, D
    xa = XA4[0]; dl = DELTA[0]; ok = True; used = 0; low = 9
    while used < 400:
        sc = rng.uniform(.02, .45); t = [cmath.rect(sc*rng.random(), rng.gauss(0, .5)) for _ in range(4)]
        val, Z, w0, a0, al, et, P, Q, R, D = second_bound(t); sg = al+et
        if sg > .3576 or sg < 1e-6 or dl*a0 < (xa-LAM1[1])*(Z-w0): continue  # keep only points that satisfy (3.3) and (3.5)
        used += 1; m = margin(((al/sg,)*2, (abs(P)**2/2/al,)*2, (abs(R)**2/2/et,)*2), (sg, sg), XA4).v
        ok &= xa*Z-val >= m[0]-1e-12; low = min(low, (xa*Z-val)/sg)
    check("F", "(3.7) is below the exact second bound on 400 random points of the region", ok, "smallest true relative margin %.4f" % low)
    ok = True
    for _ in range(200):                                                   # monotonicity of M/sigma
        b = tuple((v, v) for v in (rng.uniform(.5, 1), rng.random(), rng.random())); u, v = sorted((rng.uniform(.01, .3576), rng.uniform(.01, .3576)))
        ok &= margin(b, (u, u), XA4).v[1]/u >= margin(b, (v, v), XA4).v[0]/v-1e-12
    check("F", "M/sigma is non-increasing in sigma on 200 random pairs", ok)

    print("\n== 4. Theorem 2: certified inequality M > 0 ==")
    st, n = branch_and_bound(sg0, XA4)
    check("I", "branch and bound proves M > 0 on [1/2,1]x[0,1]^2 at sigma_0=0.3576", st == "CERTIFIED", "%s, %d boxes" % (st, n))

    print("\n== 5. Theorem 3: strict local maximum ==")
    ok = True                                                              # Lemma 3, exact: compare squares through the polynomial identity
    for tn in range(1, 25):
        for tj in range(1 if tn % 2 else 2, tn+1, 2):
            nu, j = Fr(tn, 2), Fr(tj, 2); ok &= -(j-1)*(nu+j+H12)+(j+1)*(nu-j+H12) == 2*(nu+H12-j*j)
            F = lambda x: fac(int(x)); M2 = lambda i: Fr(1, F(nu-i)*F(nu+1-i)*F(nu+i)*F(nu+1+i))
            if j < nu: ok &= M2(j+1)*(nu+j+1)*(nu+j+2) == M2(j)*(nu-j)*(nu+1-j)
    check("E", "Lemma 3: polynomial identity and T_{j+1} relation, nu <= 12", ok)
    eps = lambda y: sub(I(y+H12), rt(I(y*(y+1))))
    ok = True
    for tn in range(1, 81):
        for tj in range(1 if tn % 2 else 2, tn+1, 2):
            nu, j = Fr(tn, 2), Fr(tj, 2); d = sub(mul(I(j+1), eps(nu-j)), mul(I(j-1), eps(nu+j))); ok &= d[0] > 0
    check("I", "Delta_j > 0 for all nu <= 40", ok)
    worst = min((local_gap(N)[0][0]*N, N) for N in range(4, 101, 2))
    check("I", "even N=4..100: inequality (4.2) directly from the definition (cross-check of 4.5)", worst[0] > 0, "min N*gap = %.4f at N=%d" % worst)
    ok = True
    for L in range(2, 41):
        B = [Fr(fac(L)*fac(L-1), fac(L-k)*fac(L+k)) for k in range(L+1)]; a2 = word_weights(2*L-1, H12)
        ok &= all(a2[k-H12] == 2*k*B[k] for k in range(1, L+1)) and [sum(2*k**r*B[k] for k in range(1, L+1)) for r in (1, 3, 5)] == [1, L, 2*L*L-L]
        for k in range(1, L+1):
            ok &= (L+k)*(k*k-k)-(L-k)*(k*k+k) == 2*k**3-2*L*k and (L+k)*(k*(k-1))**2-(L-k)*(k*(k+1))**2 == 2*k**5-4*L*k**3+2*k**3
    check("E", "odd N: a_j^2 = 2k B_k and the moments (4.3), L=2..40", ok)
    ok = True; dev = 0
    for L in (2, 3, 5, 9, 20, 60, 150):
        gap, x, p, q = local_gap(2*L-1); B = [Fr(fac(L)*fac(L-1), fac(L-k)*fac(L+k)) for k in range(L+1)]+[Fr(0)]; s = [I(1, 4*L)]; loss = []
        for k in range(1, L+2):
            j = k-H12; be = rt(I(B[k]*B[k-1])) if k <= L else (0.0, 0.0); r = sub(I(B[k]+B[k-1]), mul(I(2), be))
            if k <= L: s.append(mul(mul(I(2*j), sub(mul(I(j+1), eps(Fr(L-k))), mul(I(j-1), eps(Fr(L+k-1))))), be))
            s.append(mul(r, I((L+Fr(1, 4))/(2*j)-j))); loss.append(mul(I(j), r))
        lhs = sub(add(p, q), x); rhs = total(s); d = sub(sub(p, q), sub(x, I(1)))
        ok &= max(lhs[0], rhs[0]) <= min(lhs[1], rhs[1]) and d[0] <= 0 <= d[1] and x[1] >= sub(I(1), total(loss))[0]; dev = max(dev, rhs[1]-rhs[0], lhs[1]-lhs[0])
    check("I", "odd N: identities d = x_A-1 and (4.5), bound (4.6): enclosures agree, L=2..150", ok and dev < 1e-9, "enclosure widths < 1e-9")
    worst = min((local_gap(2*L-1)[0][0]*L, L) for L in range(2, 200))
    check("I", "odd N=3..397: inequality (4.2) from the definition of p, q, x_A", worst[0] > 0, "min L*gap = %.4f at L=%d" % worst)
    L = 200; ok = True
    ok &= Fr((L-1)**2, 2*(3*L-1)) >= Fr(L, 7) and all(7*(m-1)**2 >= 2*m*(3*m-1) for m in range(12, 400))
    e0 = Fr(2718, 1000)                                                    # e > 2.718, exact powers
    ok &= Fr(1000*L**4)**7 < e0**L and 2000*L*L < e0**(L//2) and Fr(5*L+2, L*L) <= Fr(501, 100*L) and 1-Fr(501, 100*L) > Fr(97, 100)
    ok &= Fr(501, 100)**2/(4*Fr(97, 100)) < Fr(65, 10) and Fr(1, 4*L)-(1+Fr(2, 1000)+Fr(65, 10))/L**2 > 0
    check("E", "odd N >= 399: numerical constants of 4.6 (i)-(iv)", ok, "L_0=200")

    print("\n== 6. negative controls ==")
    st, n = branch_and_bound(sg0, sub(XA4, I(1, 50)))
    check("N", "lowering the N=4 target by 0.02 is refuted", st == "REFUTED", "%s after %d boxes" % (st, n))
    st, n = branch_and_bound(I(45, 100), XA4)
    check("N", "the N=4 inequality fails on the larger shell sigma=0.45", st == "REFUTED", "%s after %d boxes" % (st, n))
    lam0_3 = (1+math.sqrt(6))/5
    check("N", "dropping the product structure at N=3 (e-term) does not give 31/45: the entangled optimum is larger", lam0_3 > 31/45+1e-3, "%.6f > %.6f" % (lam0_3, 31/45))
    # tilted states that violate the first bound alone at N=4: the second bound is needed
    r = [math.tan(z/2) for z in (.08, .52, .52, .08)]; val, Z, w0, a0, *_ = second_bound([complex(z) for z in r])
    b1 = (xa*w0+dl*a0+LAM1[1]*(Z-w0))/Z
    check("N", "first bound alone does not settle N=4 (tilted state above x_A), the second bound does", b1 > xa+1e-4 and val/Z < xa-1e-2, "first %.5f, second %.5f, x_A %.5f" % (b1, val/Z, xa))
    val, Z, *_ = second_bound([0j, 0j, 0j, 1e6+0j])
    check("N", "second bound alone does not settle N=4 (word with three up spins is above x_A)", val/Z > xa+1e-3, "%.5f > %.5f" % (val/Z, xa))
    gap, x, p, q = local_gap(20)
    check("N", "local criterion p+q > x_A is sharp to about 1/N: p+q > 1.1 x_A is false at N=20", sub(add(p, q), mul(I(110, 100), x))[1] < 0)
    try: inv((-1.0, 1.0)); ok = False
    except ZeroDivisionError: ok = True
    check("N", "interval division by an interval containing 0 is rejected", ok)

    print("\nSUMMARY")
    print("  checks: %d total = %d exact, %d interval, %d floating-point cross-checks, %d negative controls" % (sum(COUNT.values()), COUNT["E"], COUNT["I"], COUNT["F"], COUNT["N"]))
    print("  Theorem 1: F_prod(3) = 38/45")
    print("  Theorem 2: F_prod(4) = 1/2 + sqrt2/6 + 1/(3 sqrt5) = %.10f" % (.5+XA4[0]/2))
    print("  Theorem 3: a balanced word is a strict local maximum for every N >= 3")
    print("  Status: PARTIAL RESULT (global optimality for N >= 5 is not proved)")
    print("ALL %d CHECKS PASSED" % sum(COUNT.values()))

if __name__ == "__main__":
    main()
