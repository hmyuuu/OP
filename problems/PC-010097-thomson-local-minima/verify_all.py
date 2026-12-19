#!/usr/bin/env python3
"""Rigorous Arb/Krawczyk verifier for PC-10097 (Thomson energy local minima).

Requires: Python 3.10+, numpy, python-flint (Arb).
Run single-threaded with deterministic output (no timing prints):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \\
      python3 -B -I -W error verify_all.py candidates.json
  python3 -B -I -W error verify_all.py candidates.json --fail-control
"""

from itertools import product
import json
import math
import sys

import numpy as np
from flint import arb, arb_mat, ctx

if not __debug__:
    sys.exit("Verification requires assertions. Run without -O.")

# ----------------------------------------------------------------- CLI parsing
FAIL_CONTROL = False
CAND_PATH = None
for arg in sys.argv[1:]:
    if arg == "--fail-control":
        if FAIL_CONTROL:
            sys.exit(f"Usage: {sys.argv[0]} [candidates.json] [--fail-control]")
        FAIL_CONTROL = True
    elif arg.startswith("-"):
        sys.exit(f"Usage: {sys.argv[0]} [candidates.json] [--fail-control]")
    elif CAND_PATH is None:
        CAND_PATH = arg
    else:
        sys.exit(f"Usage: {sys.argv[0]} [candidates.json] [--fail-control]")
if CAND_PATH is None:
    CAND_PATH = "candidates.json"

PREC = 96
HIGH_PREC = 160
EXPECTED_SIZES = set(range(3, 65)) | {80, 100}
EXPECTED_TOTAL = 153


# ----------------------------------------------------------- Input validation
def validate_candidates(data, strict_default=True):
    """Validate canonical integer keys, exact shape (N, 3), and finite coords."""
    if not isinstance(data, dict) or not data:
        raise ValueError("Candidate JSON must be a non-empty object mapping N -> configs")
    parsed = {}
    total = 0
    for key, cfgs in data.items():
        if not isinstance(key, str) or not key.isdigit() or key != str(int(key)):
            raise ValueError(f"Non-canonical integer key: {key!r}")
        N = int(key)
        if N < 3:
            raise ValueError(f"Invalid size N={N} (expected N >= 3)")
        if not isinstance(cfgs, list) or not cfgs:
            raise ValueError(f"Size N={N} must map to a non-empty list of configurations")
        arrs = []
        for idx, cfg in enumerate(cfgs):
            if not isinstance(cfg, list) or len(cfg) != N:
                raise ValueError(f"N={N} candidate {idx}: expected {N} points")
            rows = []
            for p_idx, pt in enumerate(cfg):
                if not isinstance(pt, list) or len(pt) != 3:
                    raise ValueError(f"N={N} candidate {idx} point {p_idx}: expected 3 coordinates")
                vals = []
                for c in pt:
                    if isinstance(c, bool) or not isinstance(c, (int, float)) or not math.isfinite(float(c)):
                        raise ValueError(f"N={N} candidate {idx} point {p_idx}: non-finite or non-numeric coord {c!r}")
                    vals.append(float(c))
                rows.append(vals)
            arrs.append(np.asarray(rows, dtype=np.float64))
        parsed[N] = arrs
        total += len(arrs)
    if strict_default:
        if set(parsed) != EXPECTED_SIZES:
            raise ValueError(f"Unexpected size set: got {sorted(parsed)}, expected {sorted(EXPECTED_SIZES)}")
        if total != EXPECTED_TOTAL:
            raise ValueError(f"Unexpected total candidate count: got {total}, expected {EXPECTED_TOTAL}")
    return parsed


# -------------------------------------------- Directed downward decimal format
def floor_sig4_arb(lo_ball):
    """Return a 4-significant-digit scientific string provably <= lo_ball in Arb."""
    x_lo = lo_ball.lower()
    assert x_lo > 0, f"Expected positive lower bound, got {lo_ball}"
    e = int(math.floor(math.log10(float(x_lo))))
    while arb(10) ** (e + 1) <= x_lo:
        e += 1
    while arb(10) ** e > x_lo:
        e -= 1
    scale = arb(10) ** (e - 3)
    q_est = int(math.floor(float(x_lo / scale)))
    m = min(9999, max(1000, q_est))
    while arb(m + 1) * scale <= x_lo and m < 9999:
        m += 1
    while arb(m) * scale > x_lo:
        m -= 1
    s = f"{m / 1000:.3f}e{e:+03d}"
    assert arb(s) <= lo_ball, f"Directed rounding check failed: {s} > {lo_ball}"
    return s


# --------------------------------------------- Chart & derivative computations
def dot3(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross3(a, b):
    return [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]


def sub3(a, b):
    return [x - y for x, y in zip(a, b)]


def scale3(s, a):
    return [s * x for x in a]


def unit3(a):
    n = dot3(a, a).sqrt()
    return [x / n for x in a]


def fgh(P, T, U, free, sqrt, zero, want_H=True):
    N = len(P)
    d = len(free)
    idx = [[None, None] for _ in range(N)]
    for k, (i, a) in enumerate(free):
        idx[i][a] = k
    X, J, Y, YT, TT, N3, N5 = [], [], [], [], [], [], []
    for i in range(N):
        p, t, u = P[i], T[i], U[i]
        y = [p[m] + t[0][m] * u[0] + t[1][m] * u[1] for m in range(3)]
        n2 = dot3(y, y)
        n = sqrt(n2)
        n3 = n * n2
        n5 = n3 * n2
        x = [y[m] / n for m in range(3)]
        yt = [dot3(y, t[0]), dot3(y, t[1])]
        tt = [[dot3(t[a], t[b]) for b in range(2)] for a in range(2)]
        Jm = [[t[a][m] / n - y[m] * yt[a] / n3 for m in range(3)] for a in range(2)]
        X.append(x)
        J.append(Jm)
        Y.append(y)
        YT.append(yt)
        TT.append(tt)
        N3.append(n3)
        N5.append(n5)
    E = zero
    g = [zero] * d
    H = [[zero] * d for _ in range(d)] if want_H else None
    fa = [[a for a in range(2) if idx[i][a] is not None] for i in range(N)]
    for i in range(N):
        for j in range(i + 1, N):
            c = dot3(X[i], X[j])
            s = 2 - 2 * c
            gi = 1 / sqrt(s)
            E = E + gi
            if not fa[i] and not fa[j]:
                continue
            g1 = gi * gi * gi
            g2 = 3 * g1 * gi * gi
            di = {a: dot3(X[j], J[i][a]) for a in fa[i]}
            dj = {b: dot3(X[i], J[j][b]) for b in fa[j]}
            for a in fa[i]:
                g[idx[i][a]] = g[idx[i][a]] + g1 * di[a]
            for b in fa[j]:
                g[idx[j][b]] = g[idx[j][b]] + g1 * dj[b]
            if not want_H:
                continue
            for pp, qq, dd in ((i, j, di), (j, i, dj)):
                if not fa[pp]:
                    continue
                w = X[qq]
                wy = dot3(w, Y[pp])
                wt = [dot3(w, T[pp][0]), dot3(w, T[pp][1])]
                yt, tt, n3, n5 = YT[pp], TT[pp], N3[pp], N5[pp]
                for a in fa[pp]:
                    for b in fa[pp]:
                        if b < a:
                            continue
                        cab = -(wt[a] * yt[b] + wt[b] * yt[a] + wy * tt[a][b]) / n3 + 3 * wy * yt[a] * yt[b] / n5
                        ka, kb = idx[pp][a], idx[pp][b]
                        H[ka][kb] = H[ka][kb] + g2 * dd[a] * dd[b] + g1 * cab
            for a in fa[i]:
                for b in fa[j]:
                    ka, kb = idx[i][a], idx[j][b]
                    H[ka][kb] = H[ka][kb] + g2 * di[a] * dj[b] + g1 * dot3(J[i][a], J[j][b])
    if want_H:
        for a in range(d):
            for b in range(a + 1, d):
                H[b][a] = H[a][b]
    return E, g, H


def tangent_basis(p):
    p = np.asarray(p, dtype=np.float64)
    p = p / np.linalg.norm(p)
    e = np.eye(3)[int(np.argmin(np.abs(p)))]
    t0 = np.cross(p, e)
    t0 /= np.linalg.norm(t0)
    t1 = np.cross(p, t0)
    t1 /= np.linalg.norm(t1)
    return [t0.tolist(), t1.tolist()]


def build_chart(P):
    P = [list(map(float, p)) for p in P]
    N = len(P)
    p0 = np.array(P[0]) / np.linalg.norm(P[0])
    crosses = [np.linalg.norm(np.cross(p0, np.array(P[j]) / np.linalg.norm(P[j]))) for j in range(N)]
    j = int(np.argmax(crosses))
    P[1], P[j] = P[j], P[1]
    T = [tangent_basis(p) for p in P]
    x1 = np.array(P[1]) / np.linalg.norm(P[1])
    w = np.cross(p0, x1)
    best = None
    for b in range(2):
        tb = np.array(T[1][b])
        sval = abs(float(np.dot(x1, np.cross(w, tb))))
        if best is None or sval > best[0]:
            best = (sval, b)
    b = best[1]
    free = [(1, b)] + [(i, a) for i in range(2, N) for a in range(2)]
    return P, T, free, b


def to_arb_vec(v):
    return [arb(float(z)) for z in v]


def certify(Pin, r0=1e-11):
    ctx.prec = PREC
    N = len(Pin)
    assert Pin.shape == (N, 3) and np.isfinite(Pin).all()
    P, T, free, b = build_chart(Pin)
    d = len(free)
    Pa = [to_arb_vec(p) for p in P]
    Ta = [[to_arb_vec(t[0]), to_arb_vec(t[1])] for t in T]
    sq = lambda z: z.sqrt()
    zero = arb(0)
    U0 = [[zero, zero] for _ in range(N)]
    E0, g0, _ = fgh(Pa, Ta, U0, free, sq, zero, want_H=False)
    Hf = np.array(fgh(P, T, [[0.0, 0.0]] * N, free, math.sqrt, 0.0, True)[2])
    try:
        Yf = np.linalg.inv(Hf)
    except np.linalg.LinAlgError:
        return dict(ok=False, reason="singular float Hessian")
    newton = Yf @ np.array([float(z.mid()) for z in g0])
    RMAX = 1e-6
    r = min(max(r0, 100.0 * float(np.max(np.abs(newton)))), RMAX)
    for _ in range(3):
        out = _certify_box(N, Pa, Ta, free, b, d, Yf, g0, E0, r)
        if out["ok"] or out["reason"] not in ("krawczyk",) or r >= RMAX:
            out["r"] = r
            return out
        r = min(r * 30.0, RMAX)
    out["r"] = r
    return out


def _certify_box(N, Pa, Ta, free, b, d, Yf, g0, E0, r):
    sq = lambda z: z.sqrt()
    zero = arb(0)
    box = arb(0, r)
    UB = [[zero, zero] for _ in range(N)]
    for i, a in free:
        UB[i][a] = box
    # (C1) chart non-degeneracy
    for i in range(N):
        y = [Pa[i][m] + Ta[i][0][m] * UB[i][0] + Ta[i][1][m] * UB[i][1] for m in range(3)]
        t0, t1 = Ta[i]
        det = (
            y[0] * (t0[1] * t1[2] - t0[2] * t1[1])
            - y[1] * (t0[0] * t1[2] - t0[2] * t1[0])
            + y[2] * (t0[0] * t1[1] - t0[1] * t1[0])
        )
        if det.contains(0):
            return dict(ok=False, reason="chart degenerate")
    # (C2) transversality
    n0 = dot3(Pa[0], Pa[0]).sqrt()
    x0 = [Pa[0][m] / n0 for m in range(3)]
    y1 = [Pa[1][m] + Ta[1][0][m] * UB[1][0] + Ta[1][1][m] * UB[1][1] for m in range(3)]
    n2 = dot3(y1, y1)
    n1 = n2.sqrt()
    n13 = n1 * n2
    x1 = [y1[m] / n1 for m in range(3)]
    ytb = dot3(y1, Ta[1][b])
    Jb = [Ta[1][b][m] / n1 - y1[m] * ytb / n13 for m in range(3)]
    strans = dot3(x1, cross3(cross3(x0, x1), Jb))
    if strans.contains(0):
        return dict(ok=False, reason="transversality")
    # (C3) Krawczyk contraction
    _, gB, HB = fgh(Pa, Ta, UB, free, sq, zero, want_H=True)
    Hm = arb_mat(d, d, [HB[a][c] for a in range(d) for c in range(d)])
    Ym = arb_mat(d, d, [float(z) for z in Yf.flatten()])
    g0m = arb_mat(d, 1, g0)
    Bm = arb_mat(d, 1, [box] * d)
    I = arb_mat(d, d, [1 if a == c else 0 for a in range(d) for c in range(d)])
    K = -(Ym * g0m) + (I - Ym * Hm) * Bm
    for k in range(d):
        if not box.contains_interior(K[k, 0]):
            return dict(ok=False, reason="krawczyk")
    # (C4) positive definiteness via interval Gershgorin after congruence
    Hmid = np.array([[float(HB[a][c].mid()) for c in range(d)] for a in range(d)])
    lam, Q = np.linalg.eigh(0.5 * (Hmid + Hmid.T))
    Qm = arb_mat(d, d, [float(z) for z in Q.flatten()])
    QtQ = Qm.transpose() * Qm
    A = Qm.transpose() * Hm * Qm
    lam_arb = None
    for k in range(d):
        off = arb(0)
        offq = arb(0)
        for c in range(d):
            if c != k:
                off += abs(A[k, c])
                offq += abs(QtQ[k, c])
        lo = A[k, k] - off
        if not (QtQ[k, k] - offq > 0):
            return dict(ok=False, reason="Q singular")
        if not (lo > 0):
            return dict(
                ok=False,
                reason="not positive definite",
                lam_min_float=float(lam[0]),
                Hm=Hm,
                Q=Q,
            )
        lo_low = lo.lower()
        lam_arb = lo_low if lam_arb is None or lo_low < lam_arb else lam_arb
    # Mean-value energy enclosure on B
    Estar = E0
    for k in range(d):
        Estar = Estar + gB[k] * box
    return dict(ok=True, reason="certified", E=Estar, lam_arb=lam_arb)


def count_disjoint(results):
    iv = sorted((res["E"].lower(), res["E"].upper()) for res in results)
    groups = 0
    cur_hi = None
    for lo, hi in iv:
        if cur_hi is None or lo > cur_hi:
            groups += 1
            cur_hi = hi
        elif hi > cur_hi:
            cur_hi = hi
    return groups


# ----------------------------------------- Exact solids & rigid box alignment
def frame3(z, w):
    y = unit3(sub3(w, scale3(dot3(z, w), z)))
    return [z, y, cross3(z, y)]


def rigid_align(raw, vertices, r):
    """Rigorously align exact solid vertices to the gauge chart box in 160-bit Arb."""
    ctx.prec = HIGH_PREC
    P, T, _, b = build_chart(raw)
    n = len(P)
    p = [list(map(arb, z)) for z in P]
    t = [[list(map(arb, u)) for u in z] for z in T]
    ideal = [unit3(list(map(arb, v))) for v in vertices]
    x0 = unit3(p[0])
    delta = arb(0, 5e-9 if n == 5 else 1e-14).rad()

    def x1(u):
        return unit3(sub3(p[1], scale3(-u, t[1][b])))

    for k in range(1, n):
        c = dot3(ideal[0], ideal[k])
        if not abs(c) < 1:
            continue
        if not (dot3(x0, x1(delta)) - c) * (dot3(x0, x1(-delta)) - c) < 0:
            continue
        e = frame3(ideal[0], ideal[k])
        f = frame3(x0, x1(arb(0, delta)))
        for sign in (1, -1):
            R = [f[0], f[1], scale3(sign, f[2])]
            mapped = [[sum(dot3(ei, z) * fi[m] for ei, fi in zip(e, R)) for m in range(3)] for z in ideal]
            used = [0, k]
            mx = delta
            for i in range(2, n):
                j = max(range(n), key=lambda m: float(dot3(p[i], mapped[m]).mid()))
                if j in used:
                    break
                v = mapped[j]
                t0, t1 = t[i]
                den = dot3(v, cross3(t0, t1))
                if den.contains(0) or not dot3(p[i], cross3(t0, t1)) / den > 0:
                    break
                u0 = -dot3(p[i], cross3(t1, v)) / den
                u1 = -dot3(p[i], cross3(v, t0)) / den
                mx = max(mx, u0.abs_upper(), u1.abs_upper())
                if not mx < arb(r):
                    break
                used.append(j)
            if len(set(used)) == n:
                return float(mx.upper())
    raise AssertionError(f"Rigid alignment failed for N={n}")


def icosahedron():
    phi = (1 + 5**0.5) / 2
    V = []
    for s1 in (1, -1):
        for s2 in (1, -1):
            V += [(0, s1, s2 * phi), (s1, s2 * phi, 0), (s2 * phi, 0, s1)]
    V = np.array(V, dtype=np.float64)
    return V / np.linalg.norm(V, axis=1)[:, None]


def square_pyramid_saddle():
    def e(z):
        s = math.sqrt(1 - z * z)
        pts = [(0, 0, 1)] + [(s * math.cos(k * math.pi / 2), s * math.sin(k * math.pi / 2), z) for k in range(4)]
        tot = 0.0
        for i in range(5):
            for j in range(i + 1, 5):
                tot += 1 / math.dist(pts[i], pts[j])
        return tot, pts

    lo, hi = -0.9, 0.5
    for _ in range(200):
        m1, m2 = lo + (hi - lo) / 3, hi - (hi - lo) / 3
        if e(m1)[0] < e(m2)[0]:
            hi = m2
        else:
            lo = m1
    return np.array(e((lo + hi) / 2)[1], dtype=np.float64)


def reflection_O3(rng):
    Q, R = np.linalg.qr(rng.normal(size=(3, 3)))
    Q = Q @ np.diag(np.sign(np.diag(R)))
    if np.linalg.det(Q) > 0:
        Q = Q @ np.diag([1.0, 1.0, -1.0])
    assert np.linalg.det(Q) < 0
    return Q


def main():
    with open(CAND_PATH, encoding="utf-8") as fh:
        raw_data = json.load(fh)
    strict_default = (CAND_PATH == "candidates.json" or CAND_PATH.endswith("/candidates.json"))
    data = validate_candidates(raw_data, strict_default=strict_default)

    print(f"verify_all.py  (Arb ball arithmetic, prec = {PREC} bits, high = {HIGH_PREC} bits)")
    print(f"candidate file: {CAND_PATH}")
    print()
    print("Exact results (proved in proof.md, no computation needed): M(2) = 1, M(3) = 1, M(4) = 1.")
    print()
    table = []
    all_cert = {}
    print(f"{'N':>4} {'cand':>6} {'cert':>6} {'fail':>6} {'M(N)>=':>8}  {'lowest E (mid)':<20} {'lam_lb (floor)'}")
    for N in sorted(data):
        certs, fails = [], []
        for cfg in data[N]:
            res = certify(cfg)
            (certs if res["ok"] else fails).append(res)
        assert not fails, f"N={N}: {len(fails)} candidate(s) failed: {sorted(set(f['reason'] for f in fails))}"
        m = count_disjoint(certs)
        assert m == len(certs), f"N={N}: overlapping enclosures ({m} < {len(certs)})"
        all_cert[N] = certs
        lowest = min(certs, key=lambda r: r["E"].mid())["E"]
        min_lam_arb = min(certs, key=lambda r: r["lam_arb"])["lam_arb"]
        lam_str = floor_sig4_arb(min_lam_arb)
        print(f"{N:4d} {len(data[N]):6d} {len(certs):6d} {len(fails):6d} {m:8d}  {lowest.str(15, radius=False):<20} {lam_str}")
        table.append((N, m))
    print()
    print("Certified lower bounds  M(N) >= m(N):")
    print(" ".join(f"{N}:{m}" for N, m in table))
    print()

    # -------------------- Exact closed-form containment & rigid alignment
    print("Exact regular-solid containment & rigid alignment (160-bit Arb):")
    ctx.prec = HIGH_PREC
    phi = (1 + arb(5).sqrt()) / 2
    tet_verts = [(s, t, s * t) for s, t in product((-1, 1), repeat=2)]
    oct_verts = [[s * int(i == k) for i in range(3)] for k in range(3) for s in (1, -1)]
    ico_verts = [z for s, t in product((-1, 1), repeat=2) for z in [(0, s, t * phi), (s, t * phi, 0), (t * phi, 0, s)]]
    exact_solids = [
        (4, tet_verts, 3 * arb(6).sqrt() / 2),
        (6, oct_verts, 6 * arb(2).sqrt() + arb(3) / 2),
        (12, ico_verts, 30 / (2 - 2 / arb(5).sqrt()).sqrt() + 30 / (2 + 2 / arb(5).sqrt()).sqrt() + 3),
    ]
    for N, verts, val in exact_solids:
        assert N in all_cert, f"Missing exact solid size N={N}"
        best_idx = min(range(len(all_cert[N])), key=lambda i: all_cert[N][i]["E"].mid())
        lowest = all_cert[N][best_idx]
        assert lowest["E"].contains(val), f"N={N}: enclosure does not contain exact energy {val}"
        r_box = lowest["r"]
        mx = rigid_align(data[N][best_idx], verts, r_box)
        print(f"  N={N:2d}: strict containment=PASS, rigid alignment max|u|={mx:.2e} < r={r_box:.2e}")
    print()

    # ------------------------------------------------------- Strict controls
    print("Control cases (all required to PASS):")
    rng = np.random.default_rng(12345)
    ico = icosahedron()
    r_ico = certify(ico)
    assert r_ico["ok"], "ctrl-0 failed"
    mx_ico = rigid_align(ico, ico_verts, r_ico["r"])
    print(f"  [ctrl-0] icosahedron N=12 certified & aligned (max|u|={mx_ico:.2e} < {r_ico['r']:.2e}) -> PASS")

    sp = square_pyramid_saddle()
    r_sp = certify(sp)
    if FAIL_CONTROL:
        assert r_sp["ok"], "N=5 square pyramid saddle rejected as expected"
    assert (not r_sp["ok"]) and r_sp["reason"] == "not positive definite"
    # Rigorously certify opposite-sign Rayleigh quotients on the box (96-bit Arb)
    Hm_sp = r_sp["Hm"]
    Q_sp = r_sp["Q"]
    d_sp = Q_sp.shape[0]
    v_neg = arb_mat(d_sp, 1, [float(Q_sp[i, 0]) for i in range(d_sp)])
    v_pos = arb_mat(d_sp, 1, [float(Q_sp[i, -1]) for i in range(d_sp)])
    rq_neg = (v_neg.transpose() * Hm_sp * v_neg)[0, 0]
    rq_pos = (v_pos.transpose() * Hm_sp * v_pos)[0, 0]
    assert rq_neg < 0 and rq_pos > 0, f"ctrl-1 Rayleigh signs failed: {rq_neg}, {rq_pos}"
    # Verify exact symmetric critical height z in (-0.24320104, -0.24320102) aligns inside box
    ctx.prec = HIGH_PREC
    def sp_deriv(z):
        return 4 / (2 - 2 * z).sqrt() ** 3 + (1 + 2 * arb(2).sqrt()) * z / (1 - z * z).sqrt() ** 3
    zlo, zhi = arb("-0.24320104"), arb("-0.24320102")
    assert sp_deriv(zlo) < 0 < sp_deriv(zhi)
    for _ in range(85):
        mid = (zlo + zhi) / 2
        if sp_deriv(mid) < 0:
            zlo = mid
        elif sp_deriv(mid) > 0:
            zhi = mid
        else:
            break
    z_crit = zlo.union(zhi)
    base = (1 - z_crit * z_crit).sqrt()
    sp_exact = [(0, 0, 1), (base, 0, z_crit), (0, base, z_crit), (-base, 0, z_crit), (0, -base, z_crit)]
    mx_sp = rigid_align(sp, sp_exact, r_sp["r"])
    print(f"  [ctrl-1] N=5 square pyramid saddle: Krawczyk ok, PD fails, rq_neg<0 & rq_pos>0, aligned (max|u|={mx_sp:.2e}) -> PASS")

    pert = ico.copy()
    pert[3] += np.array([1e-3, -2e-3, 5e-4])
    pert[3] /= np.linalg.norm(pert[3])
    r_pt = certify(pert)
    assert (not r_pt["ok"]) and r_pt["reason"] == "krawczyk"
    ctx.prec = HIGH_PREC
    x_pt = [unit3(list(map(arb, q))) for q in pert]
    diffs = [sub3(x_pt[3], x_pt[j]) for j in range(12) if j != 3]
    grad3 = [-sum(y[m] / dot3(y, y).sqrt() ** 3 for y in diffs) for m in range(3)]
    tang3 = sub3(grad3, scale3(dot3(grad3, x_pt[3]), x_pt[3]))
    gnorm = dot3(tang3, tang3).sqrt()
    assert gnorm > arb("0.00657")
    print(f"  [ctrl-2] perturbed icosahedron: Krawczyk fails & |grad_3| > 0.00657 -> PASS")

    Qo = reflection_O3(rng)
    perm = rng.permutation(12)
    assert not np.array_equal(perm, np.arange(12))
    ico2 = (ico @ Qo.T)[perm]
    r_i2 = certify(ico2)
    assert r_i2["ok"] and count_disjoint([r_ico, r_i2]) == 1
    mx_i2 = rigid_align(ico2, ico_verts, r_i2["r"])
    print(f"  [ctrl-3] reflection O(3)xS_12 image certified, merged & aligned (max|u|={mx_i2:.2e}) -> PASS")

    assert 16 in all_cert and len(all_cert[16]) >= 2
    c16 = sorted(all_cert[16], key=lambda r: r["E"].mid())
    gap16 = c16[1]["E"].lower() - c16[0]["E"].upper()
    assert count_disjoint(c16[:2]) == 2 and gap16 > arb("0.008698")
    print(f"  [ctrl-4] two N=16 minima disjoint (gap > 0.008698) -> PASS")

    # P0 regression guard: mislabeled N=4 tetrahedron under key "3" must raise ValueError
    rejected = False
    try:
        validate_candidates({"3": [data[4][0].tolist()]}, strict_default=False)
    except ValueError:
        rejected = True
    assert rejected
    print("  [ctrl-5] mislabeled N=4 config under key '3' rejected by validator -> PASS")
    print()
    print("SUMMARY: ALL PASS")


if __name__ == "__main__":
    main()
