#!/usr/bin/env python3
"""verify_all.py -- certified checks for proof.md (OP-0060, second-order detuning-robust NOT gate).

Python 3 standard library only, single thread.  Run:  python3 -I verify_all.py
Exit code 0 and the line ALL CHECKS PASSED if and only if every check (and every negative control) behaves.

Parts
  A  constants k, T*                                        interval arithmetic (integers scaled by 2^-200)
  B  Theorem 1: planar extremals, all branches              interval arithmetic + Lipschitz branch and bound
  C  Theorem 2: planar second-order number q(J) < 0         interval arithmetic
  D  Theorem 2: out-of-plane form Q >= c||.||^2 > 0         interval arithmetic, inertia of a banded matrix
  E  Theorem 3: no phase-controlled NOT pulse has T <= 3 pi double precision; acceptance margin 1e-2, a-priori
                                                            rounding error < 1e-7
  F  independent propagation of the pulse in SU(2), and sanity tests of the inequalities used in E on real pulses
  N  negative controls (each must fail)
"""
import base64, cmath, json, math, sys, time, zlib
FAILED = []; COUNT = [0]
def check(name, ok, info=""):
    COUNT[0] += 1
    print(("PASS  " if ok else "FAIL  ") + name + (f"  [{info}]" if info else ""), flush=True)
    if not ok: FAILED.append(name)

# ============================================================ interval arithmetic on integers scaled by 2^P
P = 200; ONE = 1 << P
def cdiv(a, b): return -((-a) // b)
class I:
    """closed interval [a, b] / 2^P with outward rounding"""
    __slots__ = ("a", "b")
    def __init__(s, a, b): s.a, s.b = a, b
    def __add__(s, o): o = iv(o); return I(s.a + o.a, s.b + o.b)
    __radd__ = __add__
    def __neg__(s): return I(-s.b, -s.a)
    def __sub__(s, o): o = iv(o); return I(s.a - o.b, s.b - o.a)
    def __rsub__(s, o): return iv(o) - s
    def __mul__(s, o):
        o = iv(o); p = (s.a*o.a, s.a*o.b, s.b*o.a, s.b*o.b); return I(min(p) >> P, cdiv(max(p), ONE))
    __rmul__ = __mul__
    def __truediv__(s, o):
        o = iv(o)
        if o.a <= 0 <= o.b: raise ZeroDivisionError("interval divisor contains 0")
        p = [(x << P, y) for x in (s.a, s.b) for y in (o.a, o.b)]
        return I(min(x // y for x, y in p), max(cdiv(x, y) for x, y in p))
    def __rtruediv__(s, o): return iv(o) / s
    def lo(s): return s.a / ONE
    def hi(s): return s.b / ONE
    def mid(s): return (s.a + s.b) / (2 * ONE)
    def pos(s): return s.a > 0
    def neg(s): return s.b < 0
    def absup(s): m = max(abs(s.a), abs(s.b)); return I(m, m)
def iv(x):
    if isinstance(x, I): return x
    if isinstance(x, int): return I(x << P, x << P)
    n, d = x.as_integer_ratio(); return I((n << P) // d, cdiv(n << P, d))          # floats are exact dyadics
def hull(*v): v = [iv(x) for x in v]; return I(min(x.a for x in v), max(x.b for x in v))
def frac(n, d): return iv(n) / iv(d)
def sqrti(x):
    assert x.a >= 0; r = math.isqrt(x.b << P); return I(math.isqrt(x.a << P), r + 1)
def atan_small(x):                       # 0 <= x <= 1/2, alternating series
    s = iv(0); p = x; x2 = x * x; n = 0
    while True:
        t = p / (2*n + 1); s = s + t if n % 2 == 0 else s - t; p = p * x2; n += 1
        if p.b < 4: return I(s.a - p.b, s.b + p.b)
PI = 16 * atan_small(frac(1, 5)) - 4 * atan_small(frac(1, 239)); HALFPI = PI / 2
def atan_pos(x):                         # x >= 0
    if x.a > ONE: return HALFPI - atan_pos(1 / x)
    y = x / (1 + sqrti(1 + x * x)); return 2 * atan_small(y)
def acos_pos(x): return 2 * atan_pos(sqrti((1 - x) / (1 + x)))          # 0 <= x < 1
def cs_point(n):
    """enclosures of cos and sin at the exact point n / 2^P"""
    q = round(n / HALFPI.a); r = I(n, n) - q * HALFPI                        # |r| <~ pi/4
    x = r; h = 6; x = I(x.a >> h, cdiv(x.b, 1 << h)); x2 = x * x             # |x| < 1/64
    c = iv(0); s = iv(0); t = iv(1); u = x; k = 0
    while True:
        c = c + t if k % 2 == 0 else c - t; s = s + u if k % 2 == 0 else s - u; k += 1
        t = t * x2 / ((2*k - 1) * (2*k)); u = u * x2 / ((2*k) * (2*k + 1))
        if t.b < 4: break
    c = I(c.a - 8, c.b + 8); s = I(s.a - 8, s.b + 8)                         # truncation (alternating, decreasing)
    for _ in range(h): c, s = c * c - s * s, 2 * s * c
    return [(c, s), (-s, c), (-c, -s), (s, -c)][q % 4]
def cossin(x):
    """enclosures of cos and sin on the interval x (midpoint value and Lipschitz constant 1)"""
    m = (x.a + x.b) // 2; w = max(x.b - m, m - x.a); c, s = cs_point(m); return I(c.a - w, c.b + w), I(s.a - w, s.b + w)

# ============================================================ A. constants
def area_eq(k): return (1 - k) * sqrti(4 - (1 + k)*(1 + k)) - k * sqrti(4 - k*k) - HALFPI
def constants():
    lo, hi = iv(0.03).a, iv(0.04).a
    if not (area_eq(I(lo, lo)).pos() and area_eq(I(hi, hi)).neg()): return None
    while hi - lo > 1 << 24:
        m = (lo + hi) // 2; v = area_eq(I(m, m))
        if v.pos(): lo = m
        elif v.neg(): hi = m
        else: break
    k = I(lo, hi); p1, p2 = acos_pos((1 + k) / 2), acos_pos(k / 2); return k, p1, p2, PI + 4*p1 + 4*p2

# ============================================================ B. planar extremals (Theorem 1)
def branch(k, n):
    """Trigonometric polynomials of the closing condition E1 and twice the signed area E3 for the symmetric word
    P(s) N(a) P(b) N(a) ... N(a) P(s) with k arcs a, k-1 arcs b, final heading n*pi, s = (n pi + k a - (k-1) b)/2.
    Term (p,q): (cc cos + cs sin)((p a + q b)/2).  E3 has the extra linear part lin.(pi, a, b)."""
    th = [(0, 0, 0), (k, 1 - k, n)]
    for i in range(1, 2*k): p, q, r = th[-1]; th.append((p - 2, q, r) if i % 2 else (p, q + 2, r))
    p, q, r = th[-1]; th.append((p + k, q + 1 - k, r + n)); assert th[-1] == (0, 0, 2*n)
    def add(D, ang, typ, c):                         # typ 0: c*cos, 1: c*sin, of angle p a/2 + q b/2 + r pi/2
        p, q, r = ang
        if p < 0 or (p == 0 and q < 0): p, q, r = -p, -q, -r; c = -c if typ else c
        for _ in range(r % 4): typ, c = (1, -c) if typ == 0 else (0, c)
        if not (typ == 1 and p == q == 0): D.setdefault((p, q), [0, 0])[typ] += c
    sub = lambda x, y: tuple(u - v for u, v in zip(x, y)); E1 = {}; E3 = {}; lin = [0, 0, 0]
    for i in range(1, k + 1): add(E1, th[i], 0, (-1)**(i + 1))
    add(E1, (0, 0, 0), 0, -0.5)
    for i in range(2*k + 1):
        d = sub(th[i+1], th[i]); lin = [lin[0] + d[2]/2, lin[1] + d[0]/2, lin[2] + d[1]/2]; add(E3, d, 1, -1)
        for j in range(i + 1, 2*k + 1):
            for x, sx in ((i+1, 1), (i, -1)):
                for y, sy in ((j+1, 1), (j, -1)): add(E3, sub(th[y], th[x]), 1, (-1)**(i+j) * sx * sy)
    cl = lambda D: {a: v for a, v in D.items() if v != [0, 0]}
    return cl(E1), cl(E3), lin
def ev(D, lin, a, b):
    t = lin[0]*PI + lin[1]*a + lin[2]*b if lin else iv(0)
    for (p, q), (c, s) in D.items():
        C, S = cossin((p*a + q*b) / 2)
        if c: t = t + c * C
        if s: t = t + s * S
    return t
def grad(D, lin, a, b):
    ga, gb = iv(lin[1] if lin else 0), iv(lin[2] if lin else 0)
    for (p, q), (c, s) in D.items():
        C, S = cossin((p*a + q*b) / 2); d = s * C - c * S; ga = ga + p * d / 2; gb = gb + q * d / 2
    return ga, gb
def lip(D, lin):
    s = [sum((abs(v[0]) + abs(v[1])) * abs(pq[i]) / 2 for pq, v in D.items()) for i in (0, 1)]
    return (s[0] + abs(lin[1]), s[1] + abs(lin[2])) if lin else s
def planar_search(k, n, Tmax, keep=None, side=2.0**-8):
    """Cover all (a,b) in [0,2pi]^2 with T = n pi + 2 k a <= Tmax, 0 <= s <= b, max(a,b) >= pi.
    Every box is excluded by |E1| > 0 or |E3| > 0, or lies in the box `keep`.  Returns (ok, boxes, first bad box)."""
    E1, E3, lin = branch(k, n); L1, L3 = lip(E1, None), lip(E3, lin); pi = math.pi; tol = 1e-9
    amax = min(2*pi, (Tmax - n*pi) / (2*k)) + tol; cnt = 0
    if amax < 0: return True, 0, None
    st = [(0.0, amax, 0.0, 2*pi + tol)]
    while st:
        a0, a1, b0, b1 = st.pop()
        if max(a1, b1) < pi - tol: continue
        smax = (n*pi + k*a1 - (k-1)*b0) / 2; smin = (n*pi + k*a0 - (k-1)*b1) / 2
        if smax < -tol or smin > b1 + tol: continue
        if keep and keep[0] <= a0 and a1 <= keep[1] and keep[2] <= b0 and b1 <= keep[3]: continue
        cnt += 1; am, bm = (a0 + a1)/2, (b0 + b1)/2; ha, hb = (a1 - a0)/2 + 1e-12, (b1 - b0)/2 + 1e-12
        v = ev(E1, None, iv(am), iv(bm))
        if max(v.lo(), -v.hi()) > L1[0]*ha + L1[1]*hb + 1e-12: continue
        v = ev(E3, lin, iv(am), iv(bm))
        if max(v.lo(), -v.hi()) > L3[0]*ha + L3[1]*hb + 1e-12: continue
        if max(a1 - a0, b1 - b0) < 1e-4: return False, cnt, (a0, a1, b0, b1)
        if a1 - a0 > b1 - b0: st += [(a0, am, b0, b1), (am, a1, b0, b1)]
        else: st += [(a0, a1, b0, bm), (a0, a1, bm, b1)]
    return True, cnt, None
def unique_root(k, n, box):
    """the map (E1,E3) is injective on the box: every matrix with rows taken from the interval Jacobian is regular"""
    E1, E3, lin = branch(k, n); a = hull(iv(box[0]), iv(box[1])); b = hull(iv(box[2]), iv(box[3]))
    (p, q), (r, s) = grad(E1, None, a, b), grad(E3, lin, a, b); d = p*s - q*r; return d.pos() or d.neg()
def one_arc_pairs():
    """k = 1: s in {pi/3, 5pi/3}, a = 2 s - n pi in (0, 2 pi]; returns all (s, n, T, twice area)"""
    E = []
    for m in (1, 5):
        for n in range(-5, 6, 2):
            six = 2*m - 3*n                                # a = six * pi/3
            if 0 < six <= 6:
                E1, E3, lin = branch(1, n); a = PI * six / 3; E.append((m, n, n*PI + 2*a, ev(E3, lin, a, iv(0)), ev(E1, None, a, iv(0))))
    return E

# ============================================================ C, D. second-order data of the known pulse
class Pulse:
    """arcs of the known pulse: base point 0, heading 1; M = (R^2-|r-c|^2)/2, lambda = i (r-c), a = 1"""
    def __init__(s, p1, p2, wrong=0):
        al, be = p1 + p2, 2*p2 + PI; s.len = [p1, al, be, al, p1]; s.eps = [-1, 1, -1, 1, -1]
        s.th = [iv(0)]; s.r = [(iv(0), iv(0))]; s.z = []
        for l, e in zip(s.len, s.eps):
            th = s.th[-1]; x, y = s.r[-1]; C, S = cossin(th); z = (x - e*S, y + e*C); s.z.append(z)       # centre r + e i v
            th = th + e*l; C, S = cossin(th); s.th.append(th); s.r.append((z[0] + e*S, z[1] - e*C))
        (x1, y1), (x2, y2) = s.r[1], s.r[2]
        s.xc = (x1*x1 + y1*y1 - x2*x2 - y2*y2) / (2*(x1 - x2)); s.R2 = (x1 - s.xc)*(x1 - s.xc) + y1*y1
        s.H = (s.xc*s.xc - s.R2) / 2; s.T = 2*p1 + 2*al + be
    def at(s, i, t):
        """(x, y, vx, vy, m, m') on arc i at time t after its start;  m = |M| = H - eps - (z-c)^v"""
        e = s.eps[i]; C, S = cossin(s.th[i] + e*t); zx, zy = s.z[i]; ux = zx - s.xc
        m = s.H - e - (ux*S - zy*C); dm = -e*(ux*C + zy*S); return zx + e*S, zy - e*C, C, S, m, dm
def q_of_J(pu):
    """q(J) = -sum |M'(t_j)| J_j^2/4 - (1/2) int (H-|M|) d^2 + (1/2) int dr ^ (i v d), d = step function with jumps J"""
    w1 = pu.r[1][1] - pu.r[4][1]; w2 = pu.r[2][1] - pu.r[3][1]; J = [iv(1), -w1/w2, w1/w2, iv(-1)]
    q = iv(0); d = iv(0); dx, dy = iv(0), iv(0)
    for i in range(5):
        if i:
            d = d + J[i-1]; q = q - pu.at(i, iv(0))[5].absup() * J[i-1] * J[i-1] / 4
        e = pu.eps[i]; l = pu.len[i]; (x0, y0), (x1, y1) = pu.r[i], pu.r[i+1]; X, Y = x1 - x0, y1 - y0; zx, zy = pu.z[i]
        # int (H-m) dt = int (e + (z-c)^v) dt = e l + (z-c)^(X,Y)
        q = q - d*d/2 * (e*l + (zx - pu.xc)*Y - zy*X)
        # dr(t) = dr0 + i d (r - r0);  dr ^ (i v d) = d (dr . v);  int = d (dr0.(X,Y)) + d^2 int (i(r-r0)).v dt
        # (i(r-r0)).v = (r-r0)^v,  int (r-r0)^v dt = e (l - sin l)
        q = q + (d*(dx*X + dy*Y) + d*d*e*(l - cossin(l)[1])) / 2
        dx, dy = dx - d*Y, dy + d*X
    clos = [sum((j*pu.r[i+1][c] for i, j in enumerate(J)), iv(0)) for c in (0, 1)]
    return q, J, clos, (dx, dy)

def ldl_inertia(rows, border):
    """rows: list of (diag, [(offset, value)...offset 1,2], {border index: value}); border: diagonal of border block.
    Exact block elimination in interval arithmetic; returns (n_plus, n_minus) or None if a pivot is not separated from 0."""
    n = len(rows); m = len(border); D = [r[0] for r in rows]; U = [dict(r[1]) for r in rows]; B = [dict(r[2]) for r in rows]
    S = [[border[i] if i == j else iv(0) for j in range(m)] for i in range(m)]; np_ = nm = 0
    for i in range(n):
        p = D[i]
        if p.pos(): np_ += 1
        elif p.neg(): nm += 1
        else: return None
        u = U[i]; b = B[i]; f = {o: v / p for o, v in u.items()}; g = {j: v / p for j, v in b.items()}
        for o, v in u.items():
            D[i+o] = D[i+o] - f[o]*v
            for o2, v2 in u.items():
                if o2 > o: U[i+o][o2-o] = U[i+o].get(o2-o, iv(0)) - f[o]*v2
            for j, w in b.items(): B[i+o][j] = B[i+o].get(j, iv(0)) - f[o]*w
        for j, v in b.items():
            for j2, w in b.items(): S[j][j2] = S[j][j2] - g[j]*w
    for i in range(m):
        p = S[i][i]
        if p.pos(): np_ += 1
        elif p.neg(): nm += 1
        else: return None
        for r in range(i+1, m):
            f = S[r][i] / p
            for c in range(i+1, m): S[r][c] = S[r][c] - f*S[i][c]
    return np_, nm
def out_of_plane(pu, c, cells=(60, 110, 260), drop=(), vshift=0.0):
    """True if the certified lower bound of K[x] = int m x'^2 + (H-2m) x^2 is >= c||x||^2 on the constrained space."""
    rows = []; nxi = ng = 0; tr = [iv(0)]*5; mcrude = 6
    # pieces: [last arc with x -> -x] + [first arc], then arcs 1,2,3
    groups = [([(4, -1, cells[0]), (0, 1, cells[0])]), [(1, 1, cells[1])], [(2, 1, cells[2])], [(3, 1, cells[1])]]
    for i in range(5):                                                           # a-priori bound 0 <= m <= H + 1 + |z-c| < 6
        ux, zy = pu.z[i][0] - pu.xc, pu.z[i][1]
        if not (mcrude - pu.H - 1 - sqrti(ux*ux + zy*zy)).pos(): return False
    for grp in groups:
        cs = [(i, sg, j, N) for i, sg, N in grp for j in range(N)]; data = []
        for idx, (i, sg, j, N) in enumerate(cs):
            h = pu.len[i] / N; A = pu.at(i, h*j); Bp = pu.at(i, h*(j+1)); K = pu.H - pu.eps[i]
            left0, right0 = idx == 0, idx == len(cs) - 1                        # ends where m = 0 (switches)
            mlo = min(A[4].a, Bp[4].a); mhi = max(A[4].b, Bp[4].b)
            up = max(0, K.b); dn = max(0, (mcrude - K).b); hh = h*h/8            # -dn <= m'' = K - m <= up, 0<=m<=mcrude
            mlo = I(mlo, mlo) - hh*I(up, up); mhi = I(mhi, mhi) + hh*I(dn, dn)
            mlo = I(max(mlo.a, 0), max(mlo.a, 0)); mhi = I(mhi.b, mhi.b)
            if mhi.b > (mcrude << P): return False
            slope = None
            if left0 or right0:
                s0 = A[5] if left0 else -Bp[5]; mm = (K - mhi); slope = s0 + (h/2)*I(min(mm.a, 0), min(mm.a, 0))
                if not slope.pos(): return False
            V = pu.H - 2*mhi + iv(vshift); dl = h*h; lam2 = (PI/h)*(PI/h)
            Rj = V + dl*mlo*lam2 - iv(c)
            if not (V.pos() or Rj.pos()): return False
            if not Rj.pos(): return False
            # constraint functionals: 1, x, y, vx, vy ; exact cell integrals ; |g'| <= 1
            e = pu.eps[i]; zx, zy = pu.z[i]; X, Y = Bp[0] - A[0], Bp[1] - A[1]
            ints = [h, zx*h + (-(Bp[2] - A[2])), zy*h - (Bp[3] - A[3]), X, Y]   # int sin = -e d(cos), int cos = e d(sin)
            C = {q: sg*ints[q]/h for q in range(5) if q not in drop}
            for q in range(1, 5): tr[q] = tr[q] + h*h*h/12 / Rj
            data.append((h, V - iv(c), (1 - dl)*mlo, (1 - dl)*slope if slope is not None else None, C))
        for idx, (h, Vc, ml, sl, C) in enumerate(data):
            nxi += 1; off = [(1, iv(1))] if idx < len(data) - 1 else []         # variable x_idx, coupling +1 to g_idx
            rows.append((h*Vc, off, {q: h*v for q, v in C.items()}))
            if idx < len(data) - 1:                                              # variable g_idx between cells idx, idx+1
                ng += 1; W = iv(0)
                for k2, end0 in ((idx, idx == 0), (idx + 1, idx + 1 == len(data) - 1)):
                    hh, _, mm, ss, _ = data[k2]; W = W + (1/(2*ss) if end0 else hh/(3*mm))
                o = [(1, iv(-1))]
                if idx + 1 < len(data) - 1: o.append((2, -(data[idx+1][0]/(6*data[idx+1][2]))))
                rows.append((-W, o, {}))
    keep = [q for q in range(5) if q not in drop]; lam = sum((tr[q] for q in keep), iv(0)); lam = I(lam.b, lam.b) + iv(1e-6)
    rows = [(d, o, {keep.index(q): v for q, v in b.items()}) for d, o, b in rows]
    r = ldl_inertia(rows, [-lam for _ in keep]); return r == (nxi, ng + len(keep))

# ============================================================ E. the lower bound T > 3 pi (Theorem 3), double precision
def G(a): return math.sin(a) if a <= math.pi else math.pi - a                 # int_0^a cos(min(pi,t)) dt
def cells(La, Lb, ya, yb, T, h=0.1, hp=0.1):
    """Data valid for every half curve of length L in [La,Lb], |c(L)| = y in [ya,yb], total time T (Lemma 5-7 of proof.md).
    Cell i is [ih,(i+1)h] (last one ends at L).  Returns n, per cell a list of rectangles (xl,xh,fl,fh) whose union
    contains (x(s), f(s)), and bounds of F at the inner cell borders."""
    sin, cos, pi = math.sin, math.cos, math.pi; n = int(La/h)
    if La - n*h < h/2: n -= 1
    out = []; Fb = []; La, Lb, ya, yb = La - 1e-9, Lb + 1e-9, ya - 1e-9, yb + 1e-9
    f1 = lambda s, p: 2*sin((s+p)/2) - sin(p) if s + p <= 2*pi else 2*pi - s - p - sin(p)
    for i in range(n + 1):
        sa = i*h; last = i == n; sb = Lb if last else sa + h
        if last: nl = min(G(sa)+G(La-sa), G(sa)+G(Lb-sa), G(La), G(Lb))
        else: nl = min(G(s)+G(L-s) for s in (sa, sb) for L in (La, Lb))
        u, v = max(La - sa, 0), Lb - sa; mg = 1. if u <= pi/2 <= v else max(G(u), G(v))
        nl = max(nl, G(T - sa) - mg); nu = G(sb) + sb + (T - La) - pi
        fl0 = nl/yb if nl >= 0 else nl/ya; fu0 = nu/ya if nu >= 0 else nu/yb
        R = []; qs = (max(La - sb, 0.), Lb - sa); top = min(sb, pi)
        for j in range(int(math.ceil(top/hp - 1e-12))):
            pa = j*hp; pb = min(pa + hp, top); c = [f1(max(sa, pb), pb), f1(max(sb, pb), pb)]
            if sa < pb: c.append(sin(max(sa, pa)))
            g1 = max(sin(pa) + (q - pa if q >= pa else -sin(pa - q)) for q in qs); xl = max(min(c), -g1, -yb)
            g2 = max(sin(pb) - sin(pb+q) if pb + q <= pi else sin(pb) + pb + q - pi for q in qs)
            xh = min(sb - pa + sin(pa), g2, yb); sp = 1. if pa <= pi/2 <= pb else max(sin(pa), sin(pb))
            a, b = max(fl0, -sp), min(fu0, sp)
            if xl <= xh and a <= b: R.append((xl, xh, a, b, pa, pb))
        out.append(R)
        if not last:
            s = sb; ch = 2*sin(s/2)**2 if s <= 2*pi else 0.
            Fb.append((max(ch/yb, ya - (Lb - s)), min(2*yb, yb + Lb - s, 1 - cos(s) if s <= pi/2 else 1 + s - pi/2)))
    return n, out, Fb
def lower(La, Lb, ya, yb, T, k, h=0.1, hp=0.1):
    """certified lower bound of Z = int x dF for the box, from the multiplier k (piecewise constant, any values)"""
    n, R, Fb = cells(La, Lb, ya, yb, T, h, hp); tot = 0.; kk = [k[min(i*len(k)//(n+1), len(k)-1)] for i in range(n+1)]
    for i in range(n + 1):
        if not R[i]: return math.inf
        q = kk[i]; z = min(min((xl-q)*a, (xl-q)*b, (xh-q)*a, (xh-q)*b) for xl, xh, a, b, _, _ in R[i])
        tot += z*h if i < n else min(z*(La - 1e-9 - n*h), z*(Lb + 1e-9 - n*h))
        if i < n:
            lo, hi = Fb[i]
            if lo > hi: return math.inf
            d = kk[i+1] - q; tot -= d*hi if d > 0 else d*lo
    return tot + min(kk[n]*(ya - 1e-9), kk[n]*(yb + 1e-9))
def ymax(L): return min((math.sin(c) + L - c)/math.sin(c) for c in [math.pi/2 + .02*i for i in range(78)])
def roots(M=24):
    """start boxes: L in [pi, 3pi/2] (shorter half), y in [2 sin(L/2), ymax(L)]"""
    out = []; pi = math.pi
    for i in range(M):
        a, b = pi + i*(pi/2)/M, pi + (i+1)*(pi/2)/M; y0, y1 = 2*math.sin(b/2), ymax(b); n = max(1, int((y1 - y0)/.1) + 1)
        out += [(a, b, y0 + j*(y1-y0)/n, y0 + (j+1)*(y1-y0)/n) for j in range(n)]
    return out
def split(a, b, ya, yb): c, d = (a+b)/2, (ya+yb)/2; return [(a, c, ya, d), (a, c, d, yb), (c, b, ya, d), (c, b, d, yb)]
MARGIN = 1e-2
def replay(cert, T=3*math.pi):
    """replays the subdivision; the cover is generated here, the certificate only says 'split' or gives multipliers"""
    st = roots(); worst = math.inf; it = iter(cert); used = 0
    while st:
        B = st.pop(); rec = next(it, None)
        if rec is None: return False, used, worst
        if rec == 0: st += split(*B); continue
        a, b, ya, yb = B; k1, k2 = ([v/1000 for v in q] for q in rec); used += 1
        m = lower(a, b, ya, yb, T, k1) + lower(T - b, T - a, ya, yb, T, k2); worst = min(worst, m)
        if not m > MARGIN: return False, used, worst
    return next(it, None) is None, used, worst

# ============================================================ F. independent propagation, sanity of the inequalities
def su2(l, a, ph, d):
    w = math.hypot(a, d); c = math.cos(w*l/2); s = l/2 if w == 0 else math.sin(w*l/2)/w
    return (c - 1j*d*s, -1j*a*s*cmath.exp(-1j*ph), -1j*a*s*cmath.exp(1j*ph), c + 1j*d*s)
def mul(A, B): return (A[0]*B[0]+A[1]*B[2], A[0]*B[1]+A[1]*B[3], A[2]*B[0]+A[3]*B[2], A[2]*B[1]+A[3]*B[3])
def propagate(seg, d):
    U = (1, 0, 0, 1)
    for l, ph in seg: U = mul(su2(l, 1., ph, d), U)
    return U
def orders(seg):
    """||U_d(T) - U_0(T)|| / d^3 for three values of d"""
    U0 = propagate(seg, 0.); return [math.sqrt(sum(abs(a-b)**2 for a, b in zip(propagate(seg, d), U0)))/d**3 for d in (.04, .02, .01)]
def sample(seg, N=6000):
    """v, r on a uniform time grid (r by Simpson's rule in each step)"""
    T = sum(l for l, _ in seg); h = T/N; out = []; U = (1, 0, 0, 1); i = 0; t0 = 0.; r = (0., 0., 0.)
    def tang(V): a, b, c, d = map(complex, V); q = a.conjugate()*b - c.conjugate()*d; return (q.real, -q.imag, abs(a)**2 - abs(c)**2)
    def at(t):
        nonlocal U, i, t0
        while i < len(seg) - 1 and t > t0 + seg[i][0]: U = mul(su2(seg[i][0], 1., seg[i][1], 0.), U); t0 += seg[i][0]; i += 1
        return tang(mul(su2(t - t0, 1., seg[i][1], 0.), U))
    v = at(0.); out.append((v, r))
    for n in range(N):
        m, w = at((n+.5)*h), at((n+1)*h); r = tuple(r[c] + h/6*(v[c] + 4*m[c] + w[c]) for c in range(3)); v = w; out.append((v, r))
    return T, h, out
def dot(a, b): return sum(x*y for x, y in zip(a, b))
def inequalities_hold(seg, scale=1.0, tol=3e-3, hh=0.1):
    """For a real pulse: split at the farthest point and test that all data of `cells` contain the real curve
    and that `lower` stays below the real value (tolerance: the farthest point is taken from the time grid).  scale != 1 falsifies the assumed total time (negative control)."""
    T, h, S = sample(seg); N = len(S) - 1; m = max(range(N+1), key=lambda j: dot(S[j][1], S[j][1])); e, p = S[m]
    y = math.sqrt(dot(p, p)); viol = 0.; tot = 0.; lows = []
    for sg in (1, -1):
        L = (N - m)*h if sg == 1 else m*h; Nn = tuple(-sg*c/y for c in p); n, R, Fb = cells(L, L, y, y, T*scale, hh, hh); Z = 0.; Fp = 0.; xp = 0.
        for j in range(0, (N - m if sg == 1 else m) + 1):
            v, r = S[m + sg*j]; c = tuple(sg*(r[q] - p[q]) for q in range(3)); s = j*h; x, F, f = dot(c, e), dot(c, Nn), dot(v, Nn)
            i = min(int(s/hh), n); psi = math.acos(max(-1., min(1., dot(v, e))))
            d = min((max(xl - x, x - xh, a - f, f - b, pa - psi, psi - pb, 0.) for xl, xh, a, b, pa, pb in R[i]), default=9.)
            if i < n and abs(s - (i+1)*hh) < h: d = max(d, Fb[i][0] - F, F - Fb[i][1])
            viol = max(viol, d); Z += (x + xp)/2*(F - Fp); Fp, xp = F, x
        tot += Z; k = [.4, .8, .9, .7, .3, 0., 0., 0.]; lows.append(lower(L, L, y, y, T*scale, k) <= Z + tol)
    return viol < tol and abs(tot) < tol and all(lows), viol, tot
NONPLANAR = [
 [(0.949782138529237, 3.835968480941172), (2.884385971587642, 0.377695428974709), (3.376576823091347, -1.039858308138661), (1.538487663111098, -0.247451481229839), (2.325218809927401, 0.331216738901867), (4.414551849805961, -1.322333857569111), (1.333738402403835, -2.441562437776875)],
 [(1.993616208599245, -1.255821917926443), (2.46842795851478, -0.510941002163144), (1.338717376786277, -0.193708501001663), (1.883744388601838, -0.901282601217536), (1.579185185885064, 2.330291725860682), (3.966380768100909, 2.823504413016303), (1.018900841193971, -1.089513173600905)],
 [(1.157395145338719, -2.194963555424353), (3.366989751376189, 0.892735070201107), (2.291684026109006, -0.128012913567462), (1.860743212659978, 0.206704765075447), (3.196202040875922, 2.395042761969195), (2.34837500289206, 1.848441436041711), (2.02288331464206, 0.088874287238536)]]

CERT = (
    "c-ozv3zFp~3`IB8uHtK8Evf8(8<7MEFbH_5_MwuQ*VleFNSB}IpMU;w#{7k7|I+LJQZf?%{=p|*{$%t!{)LZ@s+-Sts=@6js<x@hkgC7>WL7O#"
    ";NBgi`sPnsvtv{}e6~|nX-84b-zz4)gH*%SC$nn4g7|JB)tEo&^o~*W@YzmP#T`X8f3E|in*IVjy8}fPuE6LMsA?7b*L$L<roZ=nPmrpH|FS2t"
    "DqMk2@dT?n!rLHGR5kpTBAk6CSk)62{#2k-&1ml=NY${av-81n?`sIv|B!&?oBFu<C<2BBmLEbLykUWO%zPA`_FNu4AEblV5{YMV6dlh`=+RMv"
    "<nWRb@o15v`trSe;7SFGYQP!|JP=z1ifU-8{*{<ilSHRl9$R!0qzY{mDgg38{t#f*fDzc>eZ?=aD@YuI1yl~?(e6-`bHwf(QSXcIIgC0K<s9%U"
    "81v~lU?tfV^&BM(KE}m;F`vUKw=cfuu<B5>bJSmnN~xRjd#dZ-%duBq`x?ws{?dWyYhP1T53XWzO9x*Qvg(xsG1tB(X4NYPVz1mv$-kf)<GW)}"
    "z40|g^~!-{4;H=JQL{R#UO5nd<yLa043I_+G`Do&R*LGGrmDjU&g$U=d$1Rx{Q=JEISG1*@B-|?d<>b*XKSj@sun&iz#gos?%YaE{5ivF$Z-PA"
    "gT+Y9Mg($XP{jCm?1*9_L<a)5FKA-pK;Q#D5|5paY8iqdHV(uzoz;hGI`_n*Ux{Xnd?L<<hE*}8uPLhdXcY0l?+LI;c!|dciOzf#RZO94ICBT$"
    "!3VddGc=lbv^o?l9*K)zV0%-V@1won7krM)qp@D?iuoLdEX$_gT>TR8M{Zv<3&rOM@4lGM5#zpS)}x-|XX_Ctp*%JoihL@aPj%xtFyp2>chIYD"
    "{7KD?>Czpjrh4!kS@mutL1)$Ts0U?SPz`>^sCxDsnERjyd*==esYd8wZ0J?5+(A)2k9wdggvkTVAL(#2>Omb0f1>##RK4&VmUG$$_D63xQZsHz"
    "bclyu`GTgZkFcs?_U-^Y1>8GAYYEQkO;v;USit_sL+wF~^AeouEi<_V@<g7PeMaECLAhhH0L}kog=cZFP@f>aqZ!Teyu?n(DF(XAD?0yT3DI}J"
    "7lY<ffgG@+lXC?0o+WBrhkktJ!M^ZJXO4<0-Qp#zY8l8PE1H|Bs+il>RMq5|8)pF3)Mp-z<2<{9PvMz6V^Cc_{9)P`t5aO~g5G;Lw=eh<FGtuL"
    "TM+)gEl4fCKNc@sC`$egoh#51H7BOa`2`(sT>)h;cbC6=)x9gIs)sp)!NFX(f}(npzl-X{m;vTQRK3dI*%w{Rg`n#7{DQuA1$Kz)0)y&}D{w=e"
    "5f~iI&6ok^M8|l{Rx|8iUKdVqPHbMmLPu%=t9pnu2RJviWU}qu8_eB`*o`k#)s{@={Owr@n$~o%M3*_%6BlGuG_lRTozQyRfV@c&lEw`%?>a`h"
    "BD5xk5U&W6qGurGtmu47c4CmtBv`ezF$n1^I@3~A@e0-y)d-oivbP0bHsJqX`m?jDVIItiGtF#NRjt&%Scz++#iEVQ@G0=#?Fv3co5O{S{)$C2"
    "Abg7S?h8JJ>r(gG9lY%nKc?=eeliKrso-?DAMU5b6)%(Qd!4#XR=rBHMfE(~Usc_^V>B-psT;yhN_R=NsNSS*cb{a7dAUj5ehAwFqs_P&?#G1n"
    "cC0(Tz3ORdAg9AVtb1tC3)sB8@MI5gvS=~hzV8aQ880qn*u$zV;N#@y0=5~OMG3q(p{lm$JttXEg8Pl&%%%V<HRhz%Ohwk4JKdNY8<K)!1#yrc"
    "vsgn)vfv*=AeK`BHL7{$NuQ(n2NrrI`Y2hDdeUqrLL_byVPGC|Iup%V{Gi&};S<z~W-y8+{2{$2o+*Ss4r0;y0!Q4ZSFO5J?1u5@Q;=8M6nqLW"
    "2woG9!G$71(fN>aieJ;Kw(U$7YmZQrAZS~1Iiy#cZO&C9>{Jiw)n#{6u2`U`x~6(auSIpwXfQ5Dw*3!@&|i;izdxwH*L~PAU`s31dexgg>=?Wq"
    "Jo5#E!MN$eh9RI^y@U-$Z5bO_wMBOgwPpcZfz5pPFz*f52w|c!Cqnh-;NBt@lA=J(K3+3Y(m=gL%!#l>$AXjy!JLGQILcdMVBvW`N0;L>(<ksl"
    "U8E~WQ_n5M7rA3^lcHMTp`pErF6|f9bK-)C5`82dnu4C_Jb)!`RKW)LL_AOr7Idk*s9vW-a@UH06lTSu%j1stAsxo<6e)-W_wQReOle=#Q$V$@"
    "y$tX?K`cu1RF_H0o8uH=*8}P%O1A^8=<j>yBrvOPdutvC`CL3vRLx~?EvvS$C-p!2G=1)^d7S+0!rnfe*vsCU$H~u56@%-7A^D#tN<A(P>jJAu"
    "W(B9|yXD~?mvMQ+X!y+qta_JDJcNKgU{2`-QnO1g6Gd353z9-Ot*O~1PsBJMEaw<u<&usp^vzB<@=TGi@PyC7nb)P4m=#L6D+t#>88Ryf>%hHL"
    "Ij9x3ORO<nmS^-BCs9?qmh#|u)=bNtRdu@@d{V`=>oYBdR@L>eCJk*?)yP0iuwu~?Y1P*HQ1B@d1N|i>7A>ptDRPHRF6t>l1Ny*8Eb=K-yv`iv"
    "K6CV{hs<GzSR_zX({<)>LoC{ka;bEkIWTToMw-a!GxE73lH+DmMboojP(61<FgykC7!%EkAtRqVB01>2jK)c-8P3Re9g(csm}C6yC|p+R;uu-%"
    "3C_X}HxdCBqKg0r>cl{MUcp(oszSn@jvBSmh82W<jmE5@31JS5T01(gf|Niyp-uSjL+bVmVkR+!&|8}1aEr}Mmub&(V9zTL_629Ud~1mZ$E4P<"
    "YFo$m;9TPjXHfro;=v1D!>WO~nC_x<TC{bpU2?&vh&=Riu^2}A%fY4`H#>GiExqa?#`{5aAC2GZ7>{w&GuwrEMfE1ej}c@Wja9gg@nMJ{CaM*K"
    ">RpWQ0}1Z@TEH3kZoy+#ZBb>4#wuQWcesb>8VZm0D>w@~@EQj=d|GC^(jQd|T83k(WA>Rt@ik4Bd<vzzUIs+v_!7GRS?LIKAvHf%oox(F%=V^X"
    "Vytp$k)DcNY&>qsEQjuP4XYaFL6bbw@@x#mMWBaXV2hVHye||j#Z~QdxQFl6v~i`VP?Q>Ju4C~#cx!1!b5h+7{8Q`hR6Tsx1*7V5;Qy;iUCx=J"
    "dOxNzsv3Bv3r5w8F_kdHkFAGQWlROP7szm|Yw=@_n(o>SV|??>c5YKSHV+#(z6IvdOE|M%z^akiM|fye>Rr0xVvJF(W4koFsOfX$+%4#WT<d6d"
    "^x7KJPOyolMr)|IVYqH9rLl|6kUF-bxZUzjV=`4WW@wycvn-7AtlGuQK5nMQ)*w?xRJ&-|M@-ye#1WIaY3qWttq#;W(4(Cq<~O#jH%esH*i?Ut"
    "n7geSz3Rzl#@5O)wh7xWvTDkz7d|t!Rt~DkeU3rz!eM^e_cy9plczQ=Mh-|RF^|zJimK-AARCquLw?}|PAodGJ_lIUFuO@QQdQu+;kP#|<C1K_"
    "EaWAp^q*S$%f78|Vx)yUv{9*Tn^fd%U=2olbBdABrU{BavKzGK&1!Z#s*!AlVx(VD)G&UdJ2pF57232dkrxNUXNoFBUVN2=`~s2k5|OM5?aY>^"
    "fsS#ev^v)!&Y`~?hgP>+Tt28C`pao(fw(heK~eR$aqQCqHN@Bjqv|=1k(y?vxTD`3cg}NNq-2@hLhPDpE<75kI_9J*Y&sY=Agua)>)Kp1jZOXp"
    "*U|FKNOco=AztEd2D3a?t#cO}i`qN>u!_$d<BtLr=#`8=tP(P(`vu<;RpR)=D!9$L+#hdNaJ0AIi8zj^Nuif;B@!&*=x%9+Ks>yEAgkurqvZRP"
    "hbERqx##LO%6zgMuCH4#tL~%Br@d*2^$Ut>UMG0b6a2KdIUeX=91Z4x!ftHZmKlsocQdqH`DIe5dO3bZHPdBCRo+`_wUri|4GYg&CL~C8J%3xX"
    "3!)*%ZRj##EIR=nv!tm;hz)*ubZwG2#w<^2Vf^Xaq|(RvXUr(5;>I6VLGxU{*)G;+6)8S||M2SUYIGo#)ne+ro;s_6@9_C0N4rH-xSI8{r_;9$"
    ">_2^vS#LioM0z2k7QKh6bm<3D2G>w;-os*5&f+1wJHGjYR5!6e{p1a5OE{{=AG|?Q8B*Ov80@9OQ$4_{hRCX$x{a#X2iD7@Zz;G_%B$@v5(~A&"
    "(&+p0=v$1cacZLmzl4z4oR6yJ9g$-}Skcs={jJBAk`Dx_2)p8IPTIr*pNOm??+CC;|I&J00iTuiQ+w0Dxcb@xi`Hs6=b(BXdF|sdtC}x^>Rs;b"
    ">oBR}8zM%Es^RxTZ1~n?R(-#)s`L89w@!OiROeMrRTa6*y-5WE>r+;hB2HG_=iVB}o0{~^;qR3_wc<C^)TGFLr)CLO!==e1gPPF(Am1XavKXyI"
    "6_ef{oG*EGm0!DOu-*x6hE=beZ(k3y>UvL7RlRe;Tn|}wJz`T;FJ_MWdRSG3mWZl9WIi8>raHe@t*TzYbwCqGRp|908fyNAZ~bJ|^+NordT5EY"
    "p7K+2Uy7RjLslF3|5{)24K!Ykv4_-ztYe@LfIyI49aSx;tOnoKU_BJ(YPq(%8^>5{5RT!{H7@3gzp7{VSkJ?%ZenahS0hUaay)`NVNa?*<egH3"
    "(5YtC^;{0B;*P-szt$w^Pa&6i2W!+D&QYYO9^7Ndu$nLqW1yc!q~*bC`IY_c+JvVAl^Ve>y*OCyC0I>(tusCAx4iuI=(3VF1V8J=ICHOh8Qc43"
    "jV%-3;xsa-UdHzRS(EB|5gw`PBdcdl*-Us!5K%5*RYNpYp$$Q#K`vu^@I+G;+7SLd&flix!D^7z(%aO8o<vnMVR=-wh_7f0yi!7p?S1_`dk?s)"
    "2&&TBbbKlO$XGuQ>$vBqlU3Jq;9NhCFVxGbj@vt_3eFH!Y5Zvqs|JEpU-?a~hj{sooA|OFrDG?%zF6FaDFn?fZsI!&RN2}^YC?6_w5VA+Sk0lD"
    "ZEB}bch~jn0w`^eJ5<o~3nH>=B3KpoN{n<tNuTH&Q`DWRQ0;#UN|6S?J0I&O@?%2pb%tdjO)1+MSsGv*U|DGO!og}0)jFe~m0J~KyFb1o<a=AQ"
    "|6IRjsH&d-`H)s$ZD$*BZ|lhaY52G-Q`yeR<D%-3d|UT(|DQDg2}hQc?JN^6t{KU)8f~?7RJDXv%BE)NHzxe9RlS-jz?%!)#g3D>4=pYoXeKne"
    "6HPbd0yl5sQaiB<Kn=Wrb#c|6qF1_9UH64_aTn#T2^2M~QMBnYF9>|_m5?JP=%-v!kMDLXx+WL+5~8d-!MYX_;en=$Pm9vD%DTeS3Yej#gVj9d"
    "rr^p|(tZ%PDnL?|i*@)<;_PV`i&X$aHukAeUYNPaH$k6hy4bK{UbS8>+pLQ2vhTJP6?rW1-&BB%O#j9TEhL-@zVy4rM!mLc+A6M!vCbVkldn#E"
    "Tkus{_K&s-3R_E9`^vg!ZK^5whHTb8R+ROIieYob_&_}^0dZ#cJb$k&`N~7n#tzI}w5NGBz+1F27SS8NO};C6+4;9<*L{_fdhI;CLE7SV*E?>Y"
    "8-8F^$2v~iNoaYQS{3=yG1#2>h~w&4o&CAS;jp>ru6^@{knT+(y?mr)NcoArtAg+P=B?M=+pl}=ym0EKw&0NRfzJ~)-4m5xtwh(oUIsrbi66Bs"
    "O$uf0xGJ(XHi<J$8*>>h;HlcuYc~G<55M<;cK")

def main():
    t0 = time.time()
    print("== A. Constants (interval arithmetic) ==")
    cc = [cossin(iv(x)) for x in (.3, 2., -5.7, 11.)]
    check("interval cos/sin agree with the C library and satisfy cos^2+sin^2 = 1", all(abs(c.mid() - math.cos(x)) < 1e-14 and abs(s.mid() - math.sin(x)) < 1e-14
          and (c*c + s*s - 1).a <= 0 <= (c*c + s*s - 1).b for (c, s), x in zip(cc, (.3, 2., -5.7, 11.))) and abs(PI.mid() - math.pi) < 1e-15)
    k, p1, p2, Ts = constants(); al, be = p1 + p2, 2*p2 + PI
    check("k in (0.03, 0.04) and T* enclosed", Ts.lo() > 13.4514573048 and Ts.hi() < 13.4514573049, f"k = {k.mid():.12f}, T* = {Ts.mid():.12f}")
    check("T* < 13.4515 < 5 pi", Ts.hi() < 13.4515 and (5*PI).lo() > 13.4515)

    print("== B. Theorem 1: single-axis pulses, no symmetry assumption ==")
    o = one_arc_pairs()
    check("three arcs: exactly two closed candidates, both have nonzero area", len(o) == 2 and all((e[3].pos() or e[3].neg()) and e[4].a <= 0 <= e[4].b for e in o),
          ", ".join(f"T = {e[2].mid():.4f}, 2*area = {e[3].mid():.4f}" for e in o))
    a0, b0 = al.mid(), be.mid(); box = (a0 - .05, a0 + .05, b0 - .05, b0 + .05); E1, E3, lin = branch(2, 1)
    v1, v3 = ev(E1, None, al, be), ev(E3, lin, al, be)
    check("the known pulse solves the k=2, n=1 equations", v1.a <= 0 <= v1.b and v3.a <= 0 <= v3.b and v1.hi() - v1.lo() < 1e-40 and v3.hi() - v3.lo() < 1e-40)
    check("its solution is unique in a box of half-width 0.05 (interval Jacobian)", unique_root(2, 1, box))
    boxes = 0; bad = []
    for kk in range(2, 6):
        for n in range(-2*kk - 9, 5, 2):
            ok, c, w = planar_search(kk, n, 13.4515, box if (kk, n) == (2, 1) else None); boxes += c
            if not ok: bad.append((kk, n, w))
    check("5, 7, 9, 11 arcs, all windings: no other solution with T <= 13.4515", not bad, f"{boxes} boxes" + (f", bad {bad[:2]}" if bad else ""))

    print("== C. Theorem 2: second-order form of the planar problem ==")
    pu = Pulse(p1, p2); q, J, clos, dr = q_of_J(pu)
    check("the four switches lie on the circle |r-c| = R; endpoint and heading close", all((v.a <= 0 <= v.b) for v in (pu.r[5][0], pu.r[5][1], pu.th[5] + PI,
          (pu.r[3][0]-pu.xc)*(pu.r[3][0]-pu.xc) + pu.r[3][1]*pu.r[3][1] - pu.R2)))
    check("H > 0 and every switching slope |M'(t_j)| > 0.037", pu.H.pos() and all(pu.at(i, iv(0))[5].lo() > .037 for i in range(1, 5)), f"H = {pu.H.mid():.6f}, slope = {pu.at(1, iv(0))[5].mid():.6f}")
    check("the kernel vector J satisfies all linear constraints", all(v.a <= 0 <= v.b and v.hi() - v.lo() < 1e-40 for v in clos + list(dr)))
    check("q(J) < 0", q.neg(), f"q(J) = {q.mid():.9f}, J = (1, {J[1].mid():.4f}, {J[2].mid():.4f}, -1)")
    print("== D. Theorem 2: out-of-plane second variation ==")
    M = [(iv(2), [(1, iv(1))], {0: iv(1)}), (iv(-3), [(1, iv(1))], {}), (iv(1), [], {0: iv(1)})]
    check("inertia routine on a 4x4 matrix with known inertia (2,2)", ldl_inertia(M, [iv(-1)]) == (2, 2))
    check("int m x'^2 + (H-2m) x^2 >= 0.1 ||x||^2 on the constrained space", out_of_plane(pu, 0.1))

    print("== E. Theorem 3: T > 3 pi with phase control ==")
    cert = json.loads(zlib.decompress(base64.b85decode(CERT)))
    ok, used, worst = replay(cert); check("every box (L, y) at T = 3 pi is excluded", ok, f"{used} boxes, smallest certified sum {worst:.4f} > {MARGIN}")

    print("== F. Independent checks on real pulses (floating point) ==")
    A, B = al.mid(), be.mid(); p = p1.mid(); pi = math.pi; known = [(p, pi), (A, 0.), (B, pi), (A, 0.), (p, pi)]
    r = orders(known); U = propagate(known, 0.)
    check("known pulse: flip exact, error cubic in the detuning", abs(U[0]) < 1e-12 and max(r)/min(r) < 1.05, "err/d^3 = " + ", ".join(f"{x:.4f}" for x in r))
    r = [orders(s) for s in NONPLANAR]
    check("three nonplanar test pulses are second-order NOT gates", all(max(x)/min(x) < 1.2 and abs(propagate(s, 0.)[0]) < 1e-6 for x, s in zip(r, NONPLANAR)), "T = " + ", ".join(f"{sum(l for l, _ in s):.3f}" for s in NONPLANAR))
    r = [inequalities_hold(s) for s in [known] + NONPLANAR]
    check("all inequalities of part E hold along these four pulses, and Z+ + Z- = 0", all(x[0] for x in r), "largest violation " + f"{max(x[1] for x in r):.1e}, |Z+ + Z-| <= {max(abs(x[2]) for x in r):.1e}")

    print("== N. Negative controls (each must be rejected) ==")
    check("planar search without the exception box finds the known pulse and fails", not planar_search(2, 1, 13.4515)[0])
    check("planar search with a wrong exception box fails", not planar_search(2, 1, 13.4515, (box[0]+.2, box[1]+.2, box[2]-.3, box[3]-.3))[0])
    w = Pulse(acos_pos((1 + iv(.04))/2), acos_pos(iv(.04)/2)); v3w = ev(E3, lin, w.len[1], w.len[2])
    check("the pulse with k = 0.04 closes but has nonzero area", w.r[5][0].a <= 0 <= w.r[5][0].b and (v3w.pos() or v3w.neg()))
    check("form D is not positive if the closure or rotation constraints are dropped", not any(out_of_plane(pu, 0.02, drop=(d,)) for d in (1, 2, 3, 4)))
    check("form D does not have the false bound 0.2", not out_of_plane(pu, 0.2))
    check("certificate E fails with zero multipliers", not replay([[[0], [0]]]*len(cert))[0])
    check("certificate E fails when one record is removed", not replay(cert[:-1])[0])
    check("certificate E fails at T = 13.4515, where a pulse exists", not replay(cert, 13.4515)[0])
    L = Ts.mid()/2; S = sample(known, 4000)[2]; yk = max(math.sqrt(dot(r_, r_)) for _, r_ in S)
    check("no multiplier in the certificate excludes the known pulse at its own (L, y)", all(lower(L, L, yk, yk, Ts.mid(), [v/1000 for v in q_]) <= 0 for rec in cert if rec for q_ in rec))
    check("the inequality test rejects a falsified total time", not inequalities_hold(known, 0.8)[0])
    e = orders([(pi/3, pi), (5*pi/3, 0.), (pi/3, pi)]); check("the first-order 7 pi/3 pulse is not second order", max(e)/min(e) > 1.5)
    print(f"\n{COUNT[0]} checks, {len(FAILED)} failed")
    print("Proved: Theorems 1-3 of proof.md.  Not decided: whether a phase-controlled pulse with 3 pi < T < T* exists.")
    print("ALL CHECKS PASSED" if not FAILED else "FAILED: " + "; ".join(FAILED))
    print(f"(run time {time.time()-t0:.0f} s)", file=sys.stderr); return 1 if FAILED else 0
if __name__ == "__main__": sys.exit(main())
