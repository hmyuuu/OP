#!/usr/bin/env python3
"""Checks for the PC-280 challenge (stale record for v_POVM of the two-qubit Werner state).

Part A  (always; standard library only; exact rational arithmetic)
  A1 the quoted card text contains the number under challenge, and no newer one
  A2 the card's own number: U(U(0.6888)) recomputed with rational bounds on sqrt(3)
  A3 the omitted records: 5/8 and 157991/250000 are strictly larger
  A4 the last step of the 0.631964 proof (Theorem 2, eqs. (21)-(22)) recomputed
  A5 the omitted record is still below the projective interval, so PC-280 stays open
Part B  (--cert DIR; needs numpy; own code, reads the author's data files as data only)
  B1 group, polytope and inradius in exact Q(sqrt 5)
  B2 own enumeration of all extreme points of the 122-vertex measurement polytope
  B3 Alice's residuals, Bob's positivity and norm caps on ALL orbits (float64),
     then exact Q(sqrt 5) recheck of the tightest cases
Negative controls must be rejected.  Single-threaded.  Exit 0 only if all pass.
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import argparse, hashlib, json, struct, sys, time
from fractions import Fraction as F
from math import isqrt

NCHECK = 0


class Reject(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise Reject(msg)


def ok(name, detail=""):
    global NCHECK
    NCHECK += 1
    print(f"PASS {name}" + (f": {detail}" if detail else ""), flush=True)


def dec(q, n=12):
    """Decimal of a positive rational, truncated toward zero."""
    s = str(q.numerator * 10**n // q.denominator).rjust(n + 1, "0")
    return s[:-n] + "." + s[-n:]


# ------------------------------------------------------------------ Part A
COMMIT = "d2075b3a7ff32ed5cfded620a5fcac0de90cac11"   # openrsi-physics, 28 Dec 2026 10:18:33 UTC; quotes below are from here
STATEMENT_TAIL = (
    "From the same unrefereed input, an accepted written solution (#2323, AI-checked, "
    "confirmed in review #2336) gives a two-sided all-POVM Bell-local model through "
    "v > 0.5751923676.")
STILL_OPEN_TAIL = (
    "The best listed two-sided all-POVM local model reaches v > 0.5751923676 (#2323), "
    "conditional on the unrefereed projective input 0.6888 of Goel\u2019s preprint.")
CARD = F("0.5751923676")
V4156 = F(5, 8)
V5117 = F(157991, 250000)
KG3 = (F("1.44434386422"), F("1.445215237167"))     # Pokutta, Lemmata, 14 Dec 2026


def sqrt_bounds(n, digits=40):
    s = isqrt(n * 10**(2 * digits))
    return F(s, 10**digits), F(s + 1, 10**digits)


def U_iter(R, times):
    """U(R)=(b+1/2)R/(R+b), b=(1+2 sqrt3)/4.  dU/db=R(R-1/2)/(R+b)^2>0 for R>1/2, dU/dR>0."""
    out = []
    for s3 in sqrt_bounds(3):
        b, r = (1 + 2 * s3) / 4, R
        for _ in range(times):
            need(r > F(1, 2), "U monotonicity needs R > 1/2")
            r = (b + F(1, 2)) * r / (r + b)
        out.append(r)
    return out


def check_best_listed(claimed_best, accepted):
    for name, v in accepted:
        need(v <= claimed_best, f"{name} gives {dec(v, 6)} > listed best {dec(claimed_best, 10)}")


E_UNIF = F(1209, 10**9)
VTOT, VA, REFF, S_IN = F(79, 125), F(6672, 10000), F(47095, 100000), F(31251, 31250)


def v_cert(e=E_UNIF, vtot=VTOT, s=S_IN):
    sig = e * (1 + 2 * 4 * F(16, 10) + 3 * 2 * F(27, 10) + 61 * 1 + 3 * F(7, 4) * F(17, 10))
    return sig, vtot * s * s / (1 + sig)


def check_target(target, vc):
    need(target <= vc, f"target {dec(target, 9)} exceeds certified {dec(vc, 9)}")


def rejects(name, fn, *a):
    try:
        fn(*a)
    except Reject as ex:
        ok(f"control [{name}] rejected", str(ex))
        return
    raise SystemExit(f"FAIL control [{name}] was accepted")


def part_a(card_json):
    st, so = STATEMENT_TAIL, STILL_OPEN_TAIL
    if card_json:
        raw = open(card_json, "rb").read()
        d = json.loads(raw)
        P = {p["id"]: p for p in d["problems"]} if "problems" in d else d
        c = P["PC-000280"]
        need(c["statement"].endswith(st), "statement tail differs from the quote")
        need(c["still_open"].endswith(so), "still_open tail differs from the quote")
        blob = json.dumps({k: c.get(k) for k in ("statement", "settled", "still_open", "sources")})
        for t in ("4156", "5117", "0.625", "0.63196", "2612.05955"):
            need(t not in blob, f"card already mentions {t}")
        ok("A1 card file", f"both quotes match; no mention of #4156/#5117 (sha256 {hashlib.sha256(raw).hexdigest()[:16]}...)")
        dw = P.get("PC-000104")
        if dw:
            need("dwarf" in dw["title"].lower(), "PC-104 is not the dwarf-satellite problem")
            ok("A1 PC-104", f"the ID cited for #780 is \"{dw['title']}\"")
    need("0.5751923676" in st and "0.5751923676" in so, "quoted number missing")
    ok("A1 quotes", f"statement and still_open both stop at 0.5751923676 (commit {COMMIT[:10]})")

    lo, hi = U_iter(F("0.6888"), 2)
    need(CARD < lo and hi - CARD < F(1, 10**10), "U(U(0.6888)) does not match the card")
    ok("A2 card number", f"U(U(0.6888)) = {dec(lo, 14)}...")
    lo1 = U_iter(F("0.6888"), 1)[0]
    need(lo1 > F("0.61674569"), "Corollary 1 value")
    ok("A2 one lift", f"U(0.6888) = {dec(lo1, 10)}... (Corollary 1 of #4156)")

    need(CARD < V4156 < V5117, "ordering")
    ok("A3 ordering", f"0.5751923676 < 5/8 < 157991/250000; gains {dec(V4156-CARD, 6)} and {dec(V5117-CARD, 6)}")
    rejects("card sentence as written: 0.5751923676 is the best listed", check_best_listed, CARD,
            [("#2323", CARD), ("#4156", V4156), ("#5117", V5117)])
    check_best_listed(V5117, [("#2323", CARD), ("#4156", V4156), ("#5117", V5117)])
    ok("A3 repaired sentence", "0.631964 is not exceeded by any of the three accepted results")

    sig, vc = v_cert()
    need(sig == F(4832373, 40000000000), "Sigma_safe")
    need(vc == F(7182277825536, 11365009196875), "v_cert")
    check_target(V5117, vc)
    ok("A4 absorption step", f"Sigma = {sig}, v_cert = {vc} = {dec(vc, 12)}... > 157991/250000")
    rejects("target 0.632", check_target, F("0.632"), vc)
    rejects("no inradius gain (s = 1)", check_target, V5117, v_cert(s=F(1))[1])

    lo, hi = 1 / KG3[1], 1 / KG3[0]
    need(V5117 < lo, "record would settle the question")
    ok("A5 still open", f"0.631964 < {dec(lo, 8)} < v_proj < {dec(hi + F(1, 10**8), 8)}; gap at least {dec(lo - V5117, 6)} "
       f"(card's number leaves {dec(lo - CARD, 6)})")


# ------------------------------------------------------------------ Part B
def zsgn(a, b):
    """Sign of a + b sqrt5 for rationals or integers a, b."""
    sa, sb = (a > 0) - (a < 0), (b > 0) - (b < 0)
    if sa * sb >= 0:
        return sa or sb
    t = a * a - 5 * b * b
    return sa if t > 0 else (sb if t < 0 else 0)


class Q:
    __slots__ = ("a", "b")
    def __init__(s, a, b=0): s.a, s.b = F(a), F(b)
    def __add__(s, o): return Q(s.a + o.a, s.b + o.b)
    def __sub__(s, o): return Q(s.a - o.a, s.b - o.b)
    def __mul__(s, o):
        if isinstance(o, (int, F)): return Q(s.a * o, s.b * o)
        return Q(s.a * o.a + 5 * s.b * o.b, s.a * o.b + s.b * o.a)
    def inv(s):
        n = s.a * s.a - 5 * s.b * s.b
        return Q(s.a / n, -s.b / n)
    def sgn(s): return zsgn(s.a, s.b)
    def __eq__(s, o): return s.a == o.a and s.b == o.b
    def __hash__(s): return hash((s.a, s.b))
    def fl(s): return float(s.a) + float(s.b) * 5 ** .5


Z0, Z1 = Q(0), Q(1)


def qdot(u, v): return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]
def qcross(u, v): return [u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0]]


def qweights(vs):
    """Exact positive weights with sum 1 and barycentre 0 for an affinely minimal set."""
    k = len(vs)
    if k == 2:
        c = next(d for d in range(3) if vs[0][d].sgn())
        w = [vs[1][c], Z0 - vs[0][c]]
    elif k == 3:
        cr = [qcross(vs[1], vs[2]), qcross(vs[2], vs[0]), qcross(vs[0], vs[1])]
        c = next(d for d in range(3) if cr[0][d].sgn())
        w = [x[c] for x in cr]
    else:
        det = lambda a, b, c: qdot(a, qcross(b, c))
        w = [det(vs[1], vs[2], vs[3]), Z0 - det(vs[0], vs[2], vs[3]),
             det(vs[0], vs[1], vs[3]), Z0 - det(vs[0], vs[1], vs[2])]
    tot = Z0
    for x in w: tot = tot + x
    iv = tot.inv()
    w = [x * iv for x in w]
    need(all(x.sgn() > 0 for x in w), "non-positive weight")
    for d in range(3):
        s = Z0
        for x, v in zip(w, vs): s = s + x * v[d]
        need(s == Z0, "barycentre not zero")
    return w


def read_cert(path):
    raw = open(path, "rb").read()
    n, cols, scale = struct.unpack_from("<3q", raw, 0)
    pos, rows = 24, []
    for _ in range(n):
        k = struct.unpack_from("<q", raw, pos)[0]; pos += 8
        need(k in (2, 3, 4), "bad outcome count")
        m = (k - 1) * cols
        rows.append(struct.unpack_from(f"<{m}q", raw, pos)); pos += 8 * m
    need(pos == len(raw), "trailing bytes")
    return cols, scale, rows


def part_b(cert, limit):
    import itertools
    import numpy as np
    t0 = time.time()
    mpath = os.path.join(cert, "qsqrt5_122vert_model.json")
    for f in ("qsqrt5_122vert_model.json", "alice_122_632.bin", "bob_122_632_final.bin"):
        print(f"     sha256 {hashlib.sha256(open(os.path.join(cert, f), 'rb').read()).hexdigest()}  {f}")
    M = json.load(open(mpath))
    pq = lambda p: Q(F(p[0]), F(p[1]))
    G = [[[pq(c) for c in r] for r in g] for g in M["I60_q5"]]
    V = [[pq(c) for c in v] for v in M["Q_verts_q5"]]
    faces = M["faces"]

    # ---- B1
    key = lambda g: tuple((c.a, c.b) for r in g for c in r)
    def check_group(G):
        S = {key(g) for g in G}
        need(len(S) == 60, "not 60 distinct matrices")
        for g in G:
            for i in range(3):
                for j in range(3):
                    need(qdot(g[i], g[j]) == (Z1 if i == j else Z0), "not orthogonal")
            need(qdot(g[0], qcross(g[1], g[2])) == Z1, "determinant not 1")
        for g in G:                       # closure: all 3600 products
            for h in G:
                p = [[g[i][0]*h[0][j] + g[i][1]*h[1][j] + g[i][2]*h[2][j] for j in range(3)] for i in range(3)]
                need(key(p) in S, "not closed")
        # second moments: sum_g (g^T u)_i (g^T u)_j = 20 |u|^2 delta_ij  <=>  sum_g g_ai g_bj = 20 d_ab d_ij (sym. in a,b)
        for i in range(3):
            for j in range(i, 3):
                for a in range(3):
                    for b in range(a, 3):
                        s = Z0
                        for g in G: s = s + g[a][i]*g[b][j] + g[b][i]*g[a][j]
                        need(s == Q(40 if (a == b and i == j) else 0), "second-moment identity fails")
    check_group(G)
    vk = {tuple((c.a, c.b) for c in v): i for i, v in enumerate(V)}
    need(len(vk) == 122, "vertices not distinct")
    img = np.zeros((120, 122), dtype=int)
    for gi, g in enumerate(G):
        for i, v in enumerate(V):
            w = [qdot(r, v) for r in g]
            a = vk.get(tuple((c.a, c.b) for c in w)); b = vk.get(tuple((-c.a, -c.b) for c in w))
            need(a is not None and b is not None, "vertex set not invariant")
            img[gi, i], img[60 + gi, i] = a, b
    need(all(V[i][d] + V[i + 61][d] == Z0 for i in range(61) for d in range(3)), "antipodal order")

    def check_polytope(s):
        edges = set()
        for f in faces:
            p = [V[i] for i in f]
            n = qcross([p[1][d]-p[0][d] for d in range(3)], [p[2][d]-p[0][d] for d in range(3)])
            d0 = qdot(n, p[0])
            need(d0.sgn() > 0, "facet offset not positive")
            sl = [(d0 - qdot(n, v)).sgn() for v in V]
            need(min(sl) == 0 and sl.count(0) == 3, "facet not supporting with 3 vertices")
            need((d0*d0 - qdot(n, n)*(s*s)).sgn() > 0, f"ball of radius {s} not inside facet")
            for e in ((f[0], f[1]), (f[1], f[2]), (f[2], f[0])):
                need(e not in edges, "directed edge repeated"); edges.add(e)
        need(len(faces) == 240 and len(edges) == 720 and all((b, a) in edges for a, b in edges), "surface not closed")
    check_polytope(S_IN)
    ok("B1 exact geometry", f"60-element group closed; 122 invariant vertices; 240 facets; ball radius {S_IN} inside [{time.time()-t0:.0f}s]")
    rejects("ball radius 1.0001", check_polytope, F(10001, 10000))

    # ---- B2
    X = np.array([[c.fl() for c in v] for v in V])
    seen, reps = set(), []
    for i in range(122):
        c = int(img[:, i].min())
        if c not in seen: seen.add(c); reps.append(i)
    EPS, tight = 1e-9, [1.0]
    def zero(x):
        """float zero test with a verified empty band between 1e-13 and 1e-7"""
        a = np.abs(x); band = a[(a > 1e-13)]
        if band.size: tight[0] = min(tight[0], float(band.min()))
        return a < EPS
    orbits, tot, seenorb = [], [0, 0, 0], set()
    def add(sets, kidx):
        if not len(sets): return
        S = np.sort(img[:, np.asarray(sets)], axis=2)          # 120 x n x k
        code = np.zeros(S.shape[:2], dtype=np.int64)
        for c in range(S.shape[2]): code = code * 122 + S[:, :, c]
        can = code.min(axis=0)
        k = S.shape[2]
        for n, cc in enumerate(can.tolist()):
            if cc not in seenorb:
                seenorb.add(cc)
                orbits.append(tuple((cc // 122**(k-1-p)) % 122 for p in range(k)))
                tot[kidx] += len(np.unique(code[:, n]))
    for i in reps:
        cr = np.cross(X[i], X); par = zero(np.abs(cr).max(axis=1)); par[i] = False
        add([(i, j) for j in np.where(par)[0] if X[i] @ X[j] < 0], 0)
    seenorb = set()                       # one code space per outcome count
    for i in reps:
        idx = np.array([(j, k) for j, k in itertools.combinations(range(122), 2) if i not in (j, k)])
        cjk = np.cross(X[idx[:, 0]], X[idx[:, 1]]); d = cjk @ X[i]
        cop = zero(d); idx, n0 = idx[cop], cjk[cop]
        n1 = np.cross(X[idx[:, 1]], X[i]); n2 = np.cross(X[i], X[idx[:, 0]])
        good = ~zero(np.abs(n0).max(axis=1)) & ~zero(np.abs(n1).max(axis=1)) & ~zero(np.abs(n2).max(axis=1))
        good &= ((n0*n1).sum(1) > 0) & ((n0*n2).sum(1) > 0)
        add([(i, int(j), int(k)) for j, k in idx[good]], 1)
    seenorb = set()
    for i in reps:
        others = np.array([j for j in range(122) if j != i])
        for a, j in enumerate(others[:-2]):
            r = others[a+1:]; K, L = np.triu_indices(len(r), 1); k, l = r[K], r[L]
            cij = np.cross(X[i], X[j]) @ X.T
            Ckl = np.cross(X[k], X[l])
            d3, d2 = -cij[k], cij[l]
            d0, d1 = Ckl @ X[j], -(Ckl @ X[i])
            z = zero(d0) | zero(d1) | zero(d2) | zero(d3)
            s = np.sign(d0)
            g = ~z & (np.sign(d1) == s) & (np.sign(d2) == s) & (np.sign(d3) == s)
            add(np.column_stack([np.full(g.sum(), i), np.full(g.sum(), j), k[g], l[g]]), 2)
    need(tight[0] > 1e-7, f"determinant too close to zero: {tight[0]}")
    ks = [sum(len(o) == k for o in orbits) for k in (2, 3, 4)]
    need(tot == [61, 2240, 920270] and ks == [4, 41, 7926], f"counts differ: {tot} {ks}")
    ok("B2 enumeration", f"{sum(tot)} extreme points {tot} in {len(orbits)} orbits {ks}; smallest nonzero determinant {tight[0]:.1e} [{time.time()-t0:.0f}s]")

    # ---- B3 states
    Gf = np.array([[[c.fl() for c in r] for r in g] for g in G])
    perm, sg = img[:60, :61] % 61, np.where(img[:60, :61] < 61, 1, -1)
    W, WD, UD = [], M["W_DEN"], M["U_DEN"]
    need(sum(a["w_int"] for a in M["atoms"]) == WD and all(a["w_int"] > 0 for a in M["atoms"]), "weights")
    Us, Bs, st = [], [], []
    for ai, a in enumerate(M["atoms"]):
        u = np.array(a["u_int"]) / UD
        for sw in ("b", "a"):
            xi = np.array(a[sw]); need(set(xi.tolist()) <= {-1, 1} and len(xi) == 61, "signs")
            Us.append(np.einsum("gai,a->gi", Gf, u)); Bs.append(sg * xi[perm])
            W += [a["w_int"] / (120 * WD)] * 60; st += [(ai, sw, g) for g in range(60)]
    U, B, W = np.vstack(Us), np.vstack(Bs).astype(float), np.array(W)
    B5 = np.column_stack([U[:, 0]**2-U[:, 2]**2, U[:, 1]**2-U[:, 2]**2, U[:, 0]*U[:, 1], U[:, 0]*U[:, 2], U[:, 1]*U[:, 2]])
    need(abs(W.sum() - 1) < 1e-12 and np.abs(W @ B5).max() < 1e-12, "state weights")
    even, odd = np.column_stack([np.ones(len(W)), B5]), np.column_stack([B, U])
    Wev, Wod = (even * W[:, None]).T, (odd * W[:, None]).T
    ca, da, A = read_cert(os.path.join(cert, "alice_122_632.bin"))
    cb, db, Bo = read_cert(os.path.join(cert, "bob_122_632_final.bin"))
    need(ca == 70 and cb == 66 and len(A) == len(Bo) == len(orbits), "certificate shape")
    vA, rE, vT, e = float(VA), float(REFF), float(VTOT), float(E_UNIF)

    def simplex(Z):
        S = -np.sort(-Z, axis=1); c = np.cumsum(S, axis=1) - 1; r = np.arange(1, Z.shape[1] + 1)
        rho = (S * r > c).sum(axis=1); th = c[np.arange(len(Z)), rho - 1] / rho
        return np.maximum(Z - th[:, None], 0)

    def alice_res(o, row):
        k = len(orbits[o]); al = AL[o]; n = X[list(orbits[o])]
        Y = np.zeros((70, k)); Y[:, :k-1] = np.array(row, dtype=float).reshape(k-1, 70).T / da
        ze, zo = even @ Y[:6], odd @ Y[6:]
        pp, pm = simplex(ze + zo), simplex(ze - zo)
        E, O = Wev @ (pp + pm) / 2, Wod @ (pp - pm) / 2
        E[0] -= al; O[:61] -= vA * (X[:61] @ n.T) * al; O[61:] -= rE * n.T * al
        return max(np.abs(E / al).max(), np.abs(O / al).max())

    def bob_eval(o, row):
        k = len(orbits[o]); al = AL[o]; m = X[list(orbits[o])]
        C = np.zeros((66, k)); C[:, :k-1] = np.array(row, dtype=float).reshape(k-1, 66).T / db
        C[:, k-1] = -C[:, :k-1].sum(axis=1)
        Qd, g = C[:5], C[5:]
        c = (vT * al * m.T - vA * (X[:61].T @ g)) / rE
        ev, od = al + B5 @ Qd, B @ g + U @ c
        P = np.concatenate([ev - od, ev + od]) / al
        h = Qd[0]**2 + Qd[1]**2 + (Qd[0]+Qd[1])**2 + (Qd[2:]**2).sum(0) / 2
        return P, np.abs(g / al).max(), (np.sqrt((c**2).sum(0)) / al).max(), (np.sqrt(h) / al).max()

    def bob_ok(o, row):
        P, g, c, h = bob_eval(o, row)
        need(P.min() > -1e-11, f"negative response {P.min():.2e}")
        need(g < 1 and c < 1.7 and h < 1.9, f"norm cap exceeded ({g:.4f},{c:.4f},{h:.4f})")
        return P.min(), g, c, h

    AL = []
    for t in orbits:
        v = X[list(t)]; k = len(t)
        al = np.linalg.lstsq(np.vstack([np.ones(k), v.T]), np.array([1., 0, 0, 0]), rcond=None)[0]
        need(al.min() > 1e-6 and np.abs(al @ v).max() < 1e-12, "weights"); AL.append(al)
    N = len(orbits) if not limit else limit
    ra, rb = np.zeros(N), np.zeros((N, 4))
    for o in range(N):
        ra[o] = alice_res(o, A[o]); rb[o] = bob_ok(o, Bo[o])
    need(ra.max() < e, f"Alice residual {ra.max():.6e} above {e:.3e}")
    ok("B3 Alice, all orbits", f"{N} orbits; max |residual|/alpha = {ra.max():.9e} < {e:.3e} (margin {e-ra.max():.1e})")
    ok("B3 Bob, all orbits", f"{N} orbits x 12000 states; min response/beta = {rb[:,0].min():.3e}; caps "
       f"{rb[:,1].max():.6f}<1, {rb[:,2].max():.6f}<1.7, {rb[:,3].max():.6f}<1.9 [{time.time()-t0:.0f}s]")

    # ---- exact recheck of Alice's worst orbits (all 12000 states, integers a + b sqrt5)
    S4 = 4 * UD
    G4 = [[[(int(c.a * 4), int(c.b * 4)) for c in r] for r in g] for g in G]
    need(all(F(p[0], 4) == c.a and F(p[1], 4) == c.b for g, h in zip(G4, G) for rr, r in zip(g, h) for p, c in zip(rr, r)), "4g not integral")
    obj = lambda sh: np.zeros(sh, dtype=object) + 0
    ua, ub = obj((len(W), 3)), obj((len(W), 3))
    wi = obj((len(W),))
    for s, (ai, sw, g) in enumerate(st):
        u = M["atoms"][ai]["u_int"]; wi[s] = M["atoms"][ai]["w_int"]
        for i in range(3):
            ua[s, i] = sum(G4[g][r][i][0] * u[r] for r in range(3)); ub[s, i] = sum(G4[g][r][i][1] * u[r] for r in range(3))
    mul = lambda x, y: (x[0]*y[0] + 5*x[1]*y[1], x[0]*y[1] + x[1]*y[0])
    cx = [(ua[:, i], ub[:, i]) for i in range(3)]
    sq = [mul(c, c) for c in cx]; sub = lambda x, y: (x[0]-y[0], x[1]-y[1])
    b5 = [sub(sq[0], sq[2]), sub(sq[1], sq[2]), mul(cx[0], cx[1]), mul(cx[0], cx[2]), mul(cx[1], cx[2])]
    Bi = B.astype(int).astype(object)

    def alice_exact(o, row):
        """Exact max |residual|/alpha as Q; also proves p >= 0 and sum p = 1 at every state."""
        k = len(orbits[o]); al = qweights([V[i] for i in orbits[o]]); D = da * S4 * S4
        P = []
        for sgn in (1, -1):
            za, zb = obj((len(W), k)), obj((len(W), k))
            for i in range(k - 1):
                y = [int(v) for v in row[i*70:i*70+70]]
                za[:, i] = y[0]*S4*S4 + sum(y[1+r]*b5[r][0] for r in range(5)) + sgn*S4*S4*(Bi @ np.array(y[6:67], dtype=object)) + sgn*S4*sum(y[67+d]*ua[:, d] for d in range(3))
                zb[:, i] = sum(y[1+r]*b5[r][1] for r in range(5)) + sgn*S4*sum(y[67+d]*ub[:, d] for d in range(3))
            act = simplex((za.astype(float) + zb.astype(float) * 5**.5) / D) > 0     # active set only; checked exactly below
            r = act.sum(axis=1).astype(int).astype(object); m = act.astype(int).astype(object)
            f = np.array([12 // int(v) for v in r], dtype=object)
            ta, tb = f * ((za*m).sum(1) - D), f * (zb*m).sum(1)
            pa, pb = (12*za - ta[:, None]) * m, (12*zb - tb[:, None]) * m
            need((pa.sum(1) == 12*D).all() and (pb.sum(1) == 0).all(), "response does not sum to 1")
            near = np.abs(pa.astype(float) + pb.astype(float)*5**.5) < 1e-3 * 12 * D
            need((pa.astype(float) + pb.astype(float)*5**.5)[~near].min() > 0, "negative response")
            need(all(zsgn(x, y) >= 0 for x, y in zip(pa[near], pb[near])), "negative response")
            P.append((pa, pb))
        ev = (P[0][0] + P[1][0], P[0][1] + P[1][1]); od = (P[0][0] - P[1][0], P[0][1] - P[1][1])
        den = 2 * 12 * D * 120 * WD; worst = Z0
        def res(fa, fb, p, i, scale, target):
            ya, yb = fa*wi, fb*wi
            q = Q(F(int(ya @ p[0][:, i] + 5*(yb @ p[1][:, i])), den*scale), F(int(ya @ p[1][:, i] + yb @ p[0][:, i]), den*scale)) - target
            return q if q.sgn() >= 0 else Z0 - q
        one, zer = obj((len(W),)) + 1, obj((len(W),))
        for i in range(k):
            iv = al[i].inv(); n = V[orbits[o][i]]; R = [res(one, zer, ev, i, 1, al[i])]
            R += [res(b5[r][0], b5[r][1], ev, i, S4*S4, Z0) for r in range(5)]
            R += [res(Bi[:, a], zer, od, i, 1, al[i]*qdot(n, V[a])*VA) for a in range(61)]
            R += [res(ua[:, d], ub[:, d], od, i, S4, al[i]*n[d]*REFF) for d in range(3)]
            for x in R:
                x = x * iv
                if (x - worst).sgn() > 0: worst = x
        return worst
    near_e = int((ra > e - 1e-7).sum()); need(near_e <= 50, "too many near-bound orbits")
    top = [int(o) for o in np.argsort(-ra)[:max(3, near_e)]]; dif = 0.0   # every orbit within 1e-7 of the bound, at least 3
    for o in top:
        x = alice_exact(o, A[o]); need((Q(E_UNIF) - x).sgn() > 0, "exact Alice residual above bound")
        dif = max(dif, abs(x.fl() - ra[o]))
    need(e - ra.max() > 1000 * dif, "float error not small against the margin")
    ok("B3 Alice, exact recheck", f"{len(top)} worst orbits pass in exact Q(sqrt 5), including all {near_e} within 1e-7 of the bound; "
       f"measured float error {dif:.1e}, smallest margin {e-ra.max():.1e}")

    # ---- exact recheck of Bob's tightest entries
    def exact_u(s):
        ai, sw, g = st[s]; u = [F(x, UD) for x in M["atoms"][ai]["u_int"]]
        return [G[g][0][i]*u[0] + G[g][1][i]*u[1] + G[g][2][i]*u[2] for i in range(3)]
    def bob_exact(o, row, s, sign, j):
        t = orbits[o]; k = len(t); al = qweights([V[i] for i in t])[j]
        co = [F(row[j*66+c], db) if j < k-1 else F(-sum(row[q*66+c] for q in range(k-1)), db) for c in range(66)]
        u = exact_u(s); b5 = [u[0]*u[0]-u[2]*u[2], u[1]*u[1]-u[2]*u[2], u[0]*u[1], u[0]*u[2], u[1]*u[2]]
        ev = al
        for c in range(5): ev = ev + b5[c]*co[c]
        od = Q(int(sum(int(B[s, m]) * co[5+m].numerator * (db // co[5+m].denominator) for m in range(61))), 0) * F(1, db)
        for d in range(3):
            x = Z0
            for m in range(61): x = x + V[m][d]*co[5+m]
            cd = (V[t[j]][d]*al*VTOT - x*VA) * (1 / REFF)
            od = od + cd*u[d]
        return ev - od if sign > 0 else ev + od
    order = np.argsort(rb[:, 0])[:40]; nex = 0; lowest = 1.0
    for o in order:
        P = bob_eval(o, Bo[o])[0]
        for f in np.argsort(P, axis=None)[:3]:
            s, j = divmod(int(f), P.shape[1]); sign = 1 if s < len(W) else -1
            v = bob_exact(int(o), Bo[o], s % len(W), sign, j)
            need(abs(v.fl()/AL[o][j] - P[s, j]) < 1e-10, "float and exact values differ")
            need(v.sgn() >= 0, f"exact negative response at orbit {o}"); nex += 1; lowest = min(lowest, v.fl())
    ok("B3 Bob, exact recheck", f"{nex} tightest responses are >= 0 in exact Q(sqrt 5); smallest {lowest:.3e}")

    o = int(np.argmax(ra)); bad = list(A[o]); bad[0] += da // 1000
    rejects("Alice multiplier shifted by 1e-3", lambda: need(alice_res(o, bad) < e, "Alice residual above bound"))
    o = int(order[0]); P = bob_eval(o, Bo[o])[0]; s, j = divmod(int(np.argmin(P)), P.shape[1])
    j = min(j, len(orbits[o]) - 2); bad = list(Bo[o]); m0 = int(np.argmax(np.abs(bad[j*66+5:j*66+66])))
    bad[j*66+5+m0] = -bad[j*66+5+m0]
    rejects("Bob sign coefficient flipped", bob_ok, o, bad)
    print(f"     Part B time {time.time()-t0:.0f}s, one thread")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--card", help="commons_founding.json or commons/p/14.json at the pinned commit (optional)")
    ap.add_argument("--cert", help="verification/data directory of werner-povm-locality (optional)")
    ap.add_argument("--limit", type=int, default=0, help="debug only: first N orbits")
    a = ap.parse_args()
    print("== Part A: exact rational checks")
    try:
        part_a(a.card)
        if a.cert:
            print("== Part B: independent check of the 0.631964 certificate (own code)")
            part_b(a.cert, a.limit)
        else:
            print("== Part B skipped: no --cert directory given")
    except Reject as ex:
        print("FAIL", ex); return 1
    print(f"ALL {NCHECK} CHECKS PASSED" + (" (PARTIAL: --limit)" if a.limit else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
