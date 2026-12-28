#!/usr/bin/env python3
"""Exact benchmark checks for: how many pulses does each order of amplitude-error correction cost?

Python standard library only, single thread, rational arithmetic (fractions.Fraction).

Notation.  x = pi*eps, y = sin(x)^2, gamma = 1/4 (pi/2 target, 2*pi correcting pulses), L = 2m pulses.
A sequence satisfies  prod_j exp(i x sigma_{phi_j}) = exp(i gamma x sigma_X) + O(x^(n+1)).
Its I and X components are P(y) and sin(x)cos(x) q(y), deg P <= m, deg q <= m-1 (real).
Lemma (sources.md): phases exist for (L, n) = (2m, n) if and only if real P, q exist with
  (a) P = cos(gamma x) + O(x^(n+1)),  sin(x)cos(x) q = sin(gamma x) + O(x^(n+1)),
  (b) R(y) = 1 - P^2 - y(1-y) q^2 = O(y^(n+1)),
  (c) R >= 0 on [0, 1].
(a) and (b) together are LINEAR in the coefficients of P, q.  (c) is a convex condition.

Usage:  python3 -I verify_proposal.py                    all checks
        python3 -I verify_proposal.py --candidate FILE   check one (P, q) given as JSON
           {"gamma": "1/4", "n": 7, "P": ["1", ...], "q": ["1/4", ...]}   (coefficients in y)
"""
import json
import sys
import time
from fractions import Fraction as Fr

GAMMA = Fr(1, 4)

# free coefficients of explicit solutions, key (m, n): L = 2m pulses reach order n
FEASIBLE = {
    (6, 7): ["-114376827705807/500000000000000"],
    (7, 8): ["154080316095447/250000000000000", "-183366096656883/500000000000000"],
    (8, 9): ["84665596549817/50000000000000", "-373817580151761/500000000000000"],
    (9, 10): ["-87445518355999/50000000000000", "478010312395567/100000000000000", "-169353134869189/100000000000000"],
    (10, 11): ["-196884641693033/25000000000000", "33840884075909/2500000000000", "-403201826003997/100000000000000"],
    (11, 12): ["319278495595673/50000000000000", "-306254367058137/10000000000000", "385348784328627/10000000000000", "-123809162063171/12500000000000"],
    (12, 14): ["136050572669587/50000000000000", "-31760707737869/12500000000000", "420681082868063/1000000000000000"],
    (36, 42): ["1910825216199291510299058409647/20000000000000000000000000", "-1779823236872155013073972055529/10000000000000000000000000", "540431827007364473110756746431/2500000000000000000000000", "-853003300677162461185672235353/5000000000000000000000000", "2134632826212825806710768927329/25000000000000000000000000", "-1286058537425110568904798413991/50000000000000000000000000", "4222228851328155962037231728593/1000000000000000000000000000", "-773647048051332576751500687531/2500000000000000000000000000", "3063197897291512135073395068729/500000000000000000000000000000"],
}

# dual certificates, key (m, n): points y_i and weights w_i > 0 that exclude L = 2m, order n
INFEASIBLE = {
    (3, 4): [["0", "1"]],
    (4, 5): [["1", "1"]],
    (5, 6): [["0", "34147277/100000000"], ["1", "65852723/100000000"]],
    (6, 8): [["0", "1"]],
    (7, 9): [["13/20", "1"]],
    (8, 10): [["0", "2974873/50000000"], ["1", "47025127/50000000"]],
    (9, 11): [["17197/100000", "1224401/6250000"], ["1", "5025599/6250000"]],
    (10, 12): [["0", "618951/5000000"], ["380733/1000000", "15681483/50000000"], ["1", "11251603/20000000"]],
    (11, 13): [["31153/500000", "10028459/25000000"], ["488101/1000000", "36562213/100000000"], ["1", "23323951/100000000"]],
}

# explicit 12-pulse sequence, order 7: tan(phi_j / 2).  Phases (rad):
# -0.160773, -1.042153, 0.405734, -1.046180, 0.290066, -2.146968, 0.926863, -2.797408, 1.868978, -2.618044, 2.267036, 2.771770
TAN_HALF_12 = [
    "-0.0805603401442997253317040309423433336190064",
    "-0.573991811090811019712035447854263084578224",
    "0.205696691358603596335933372008494053901237",
    "-0.57667228724236034772707068363363962064839",
    "0.146058525699235795683332053911103009945238",
    "-1.84223920041692894207344831246739068623166",
    "0.499729967017901338367222654800595757125951",
    "-5.75335183402690537674391972776578511739767",
    "1.35351032892543131634555170122092187006429",
    "-3.73242328009890695375778019657584784566292",
    "2.13922185146023781386260055518633018327372",
    "5.34622241168901601961736182427118562607695"
]


# ---------- polynomials in y (lists of Fractions, lowest degree first) ----------
def trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def add(p, q, c=1):
    r = [Fr(0)] * max(len(p), len(q))
    for i, v in enumerate(p):
        r[i] += v
    for i, v in enumerate(q):
        r[i] += c * v
    return trim(r)


def mul(p, q):
    if not p or not q:
        return []
    r = [Fr(0)] * (len(p) + len(q) - 1)
    for i, u in enumerate(p):
        if u:
            for j, v in enumerate(q):
                r[i + j] += u * v
    return trim(r)


def ev(p, y):
    r = Fr(0)
    for c in reversed(p):
        r = r * y + c
    return r


def diff(p):
    return trim([i * c for i, c in enumerate(p)][1:])


W = [Fr(0), Fr(1), Fr(-1)]          # y(1-y)


def taylor(g, N):
    """cos(g x) = sum C_j y^j,  sin(g x) = sin(x)cos(x) sum S_j y^j."""
    C, S = [Fr(1)], [g]
    for j in range(N):
        C.append(-g * S[j] / (2 * (j + 1)))
        S.append((g * C[j + 1] + (2 + 2 * j) * S[j]) / (2 * j + 3))
    return C, S


def defect(P, q):
    return add(add([Fr(1)], mul(P, P), -1), mul(W, mul(q, q)), -1)


def positive_on_unit(p, depth=40):
    """Exact proof that p > 0 on [0,1]: positive Bernstein coefficients after bisection."""
    p = trim(p)
    if not p:
        return False
    d = len(p) - 1
    binom = [[1]]
    for i in range(d):
        r = binom[-1]
        binom.append([1] + [r[k] + r[k + 1] for k in range(i)] + [1])
    b = [sum(Fr(binom[i][k], binom[d][k]) * p[k] for k in range(i + 1)) for i in range(d + 1)]
    stack = [(b, 0)]
    while stack:
        b, lev = stack.pop()
        if min(b) > 0:
            continue
        if b[0] <= 0 or b[-1] <= 0 or lev >= depth:
            return False
        left, right, t = [b[0]], [b[-1]], b
        while len(t) > 1:
            t = [(t[i] + t[i + 1]) / 2 for i in range(len(t) - 1)]
            left.append(t[0])
            right.append(t[-1])
        stack.append((left, lev + 1))
        stack.append((right[::-1], lev + 1))
    return True


def is_solution(P, q, n, g):
    """Independent direct test of (a), (b), (c).  Returns (ok, reason)."""
    m = max(len(trim(P)) - 1, len(trim(q)))
    C, S = taylor(g, n + 2)
    P0 = list(P) + [Fr(0)] * (n + 2)
    q0 = list(q) + [Fr(0)] * (n + 2)
    if any(P0[j] != C[j] for j in range(n // 2 + 1)):
        return False, "P has the wrong Taylor coefficients", m
    if any(q0[j] != S[j] for j in range((n + 1) // 2)):
        return False, "q has the wrong Taylor coefficients", m
    R = defect(P, q)
    if any(c != 0 for c in R[:n + 1]):
        return False, "R is not O(y^(n+1))", m
    if not positive_on_unit(R[n + 1:]):
        return False, "R/y^(n+1) is not proved positive on [0,1]", m
    return True, "ok", m


# ---------- the affine family of all (P, q) with (a) and (b) ----------
def family(m, n, g):
    """None if (a), (b) are inconsistent; else (P, q, [(dP, dq), ...])."""
    C, S = taylor(g, 2 * m + n + 4)
    np0, nq0 = n // 2 + 1, (n + 1) // 2
    if np0 - 1 > m or nq0 - 1 > m - 1:
        if any(C[j] != 0 for j in range(m + 1, np0)) or any(S[j] != 0 for j in range(m, nq0)):
            return None
    WS = mul(W, S[:n + 1])
    # (b) given (a) is the same as  C P + y(1-y) S q = 1 + O(y^(n+1))
    base = add(mul(C[:n + 1], C[:np0]), mul(WS, S[:nq0]))
    base += [Fr(0)] * (n + 1)
    var = [("P", j) for j in range(np0, m + 1)] + [("q", j) for j in range(nq0, m)]
    WS += [Fr(0)] * (n + 1)
    rows = []
    for i in range(1, n + 1):
        row = [((C if t == "P" else WS)[i - j] if i >= j else Fr(0)) for t, j in var]
        rows.append(row + [-base[i]])
    K, piv, r = len(var), [], 0
    for c in range(K + 1):
        k = next((i for i in range(r, n) if rows[i][c] != 0), None)
        if k is None:
            continue
        rows[r], rows[k] = rows[k], rows[r]
        iv = 1 / rows[r][c]
        rows[r] = [v * iv for v in rows[r]]
        for i in range(n):
            if i != r and rows[i][c] != 0:
                f = rows[i][c]
                rows[i] = [u - f * v for u, v in zip(rows[i], rows[r])]
        piv.append(c)
        r += 1
    if K in piv:
        return None
    free = [c for c in range(K) if c not in piv]

    def build(vec, withbase):
        P = (C[:np0] if withbase else [Fr(0)] * np0) + [Fr(0)] * (m + 1 - np0)
        q = (S[:nq0] if withbase else [Fr(0)] * nq0) + [Fr(0)] * (m - nq0)
        for (t, j), v in zip(var, vec):
            (P if t == "P" else q)[j] = v
        return P, q

    part = [Fr(0)] * K
    for i, c in enumerate(piv):
        part[c] = rows[i][K]
    dirs = []
    for fc in free:
        v = [Fr(0)] * K
        v[fc] = Fr(1)
        for i, c in enumerate(piv):
            v[c] = -rows[i][fc]
        dirs.append(build(v, False))
    P, q = build(part, True)
    return P, q, dirs


def member(fam, t):
    P, q, dirs = fam
    if len(t) != len(dirs):
        raise ValueError("wrong number of free coefficients")
    for s, (u, v) in zip(t, dirs):
        P, q = add(P, u, s), add(q, v, s)
    return P, q


def excluded(m, n, g, cert):
    """Exact dual test.  sum_i w_i R(y_i) < 0 for every member of the family => (c) fails."""
    fam = family(m, n, g)
    if fam is None:
        return True, "linear system inconsistent"
    P, q, dirs = fam
    pts = [(Fr(y), Fr(w)) for y, w in cert]
    if not pts or any(w <= 0 or not 0 <= y <= 1 for y, w in pts):
        return False, "weights must be positive and points in [0,1]"
    k, d = n + 1, len(dirs)

    def at(p, y):                       # value of p / y^k at y (p starts at y^k)
        assert all(c == 0 for c in p[:k])
        return ev(p[k:], y)

    R = defect(P, q)
    lin = [add(mul(P, u), mul(W, mul(q, v))) for u, v in dirs]
    c0 = sum(w * at(R, y) for y, w in pts)
    b = [-2 * sum(w * at(f, y) for y, w in pts) for f in lin]
    A = [[sum(w * at(add(mul(dirs[i][0], dirs[j][0]), mul(W, mul(dirs[i][1], dirs[j][1]))), y)
              for y, w in pts) for j in range(d)] for i in range(d)]
    # sup_t c0 + b.t - t.A.t : eliminate one variable at a time (needs A positive definite)
    for i in range(d):
        if A[i][i] <= 0:
            return False, "quadratic form is not positive definite"
        c0 += b[i] * b[i] / (4 * A[i][i])
        for r in range(i + 1, d):
            f = A[r][i] / A[i][i]
            b[r] -= f * b[i]
            A[r] = [u - f * v for u, v in zip(A[r], A[i])]
    return c0 < 0, "sup of weighted R = %.3g" % float(c0)


# ---------- explicit pulse phases ----------
def phase_residuals(tans, g, upto):
    """Coefficients of prod(1 + tau s_j) against (1+tau s_X)^((L+g)/2) (1-tau s_X)^((L-g)/2)."""
    L = len(tans)
    # matrices [[u, v], [w, z]] with complex rational entries as (re, im)
    cm = lambda a, b: (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])
    ca = lambda a, b: (a[0] + b[0], a[1] + b[1])
    zero, one = (Fr(0), Fr(0)), (Fr(1), Fr(0))
    ser = [[one, zero, zero, one]] + [[zero] * 4 for _ in range(upto)]
    for t in tans:
        c, s = (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)       # exact unit vector
        e, ec = (c, -s), (c, s)                                     # s_phi = [[0,e],[ec,0]]
        new = [list(ser[0])]
        for j in range(1, upto + 1):
            u, v, w, z = ser[j - 1]
            sh = [cm(v, ec), cm(u, e), cm(z, ec), cm(w, e)]
            new.append([ca(a, b) for a, b in zip(ser[j], sh)])
        ser = new

    def bs(e, sign):
        r = [Fr(1)]
        for k in range(upto):
            r.append(r[-1] * (e - k) / (k + 1) * sign)
        return r
    f1, f2 = bs((L + g) / 2, 1), bs((L - g) / 2, -1)
    out = []
    for j in range(upto + 1):
        f = (sum(f1[i] * f2[j - i] for i in range(j + 1)), Fr(0))
        tgt = [f, zero, zero, f] if j % 2 == 0 else [zero, f, f, zero]
        out.append(max(max(abs(a[0] - b[0]), abs(a[1] - b[1])) for a, b in zip(ser[j], tgt)))
    return out


# ---------- driver ----------
FAILED = []


def check(name, ok, info=""):
    print("[%s] %s%s" % ("PASS" if ok else "FAIL", name, "  (%s)" % info if info else ""))
    if not ok:
        FAILED.append(name)


def main():
    g = GAMMA
    # 1. upper bound L <= 2n : truncated Taylor solution
    ok = True
    for gg in (Fr(1, 4), Fr(1, 2), Fr(9, 10)):
        for n in range(1, 15):
            C, S = taylor(gg, n + 1)
            P, q = C[:n + 1], S[:n]
            R = defect(P, q)
            kappa = S[n - 1] * (2 * n - gg * gg / (2 * n))
            ok &= all(s > 0 for s in q) and kappa > 0
            ok &= diff(R) == trim([Fr(0)] * n + [kappa * c for c in q])   # R' = kappa y^n q >= 0
            ok &= is_solution(P, q, n, gg)[0]
    check("2n pulses reach order n, n = 1..14, gamma = 1/4, 1/2, 9/10 (exact identity R' = k y^n q)", ok)

    # 2. lower bound L >= 3n/2 : linear system inconsistent below it, consistent at it
    ok = True
    for n in range(1, 21):
        for m in range(1, n + 1):
            ok &= (family(m, n, g) is None) == (2 * m < Fr(3 * n, 2))
    check("(a),(b) solvable exactly when 2m >= 3n/2, for n = 1..20 and m <= n", ok)

    # 3. shorter sequences
    got = {}
    for (m, n), t in FEASIBLE.items():
        P, q = member(family(m, n, g), [Fr(s) for s in t])
        good, why, deg = is_solution(P, q, n, g)
        good &= deg <= m
        got[(m, n)] = (P, q)
        check("L = %d pulses reach order %d (2n = %d, L/n = %.4f)" % (2 * m, n, 2 * n, 2 * m / n), good, why)

    # 4. exclusions
    for (m, n), cert in INFEASIBLE.items():
        good, why = excluded(m, n, g, cert)
        check("L = %d pulses cannot reach order %d" % (2 * m, n), good, why)

    # 5. exact table L(1..14).  Reaching order n implies reaching every lower order.
    feas = {(n, n) for n in range(1, 15)} | set(FEASIBLE)
    inf = set(INFEASIBLE)
    table, ok = [], True
    for n in range(1, 15):
        up = min(m for m, k in feas if k >= n)
        lo = max([m for m, k in inf if k <= n] + [-(-3 * n // 4) - 1]) + 1
        ok &= lo == up
        table.append(2 * up)
    check("table L(1..14) = %s is closed by the checks above" % table, ok)

    # 6. explicit phases
    tans = [Fr(s) for s in TAN_HALF_12]
    r = phase_residuals(tans, g, 8)
    check("explicit 12 phases: orders 1..7 cancel to 1e-30, order 8 does not",
          len(tans) == 12 and max(r[:8]) < Fr(1, 10 ** 30) and r[8] > Fr(1, 1000),
          "max residual %.1e, order 8: %.3g" % (float(max(r[:8])), float(r[8])))

    # 7. NOT-type special case gamma = 1: 2n is optimal (matches PRX 6, 041067)
    ok = all(family(n - 1, n, Fr(1)) is None and family(n, n, Fr(1)) is not None for n in range(2, 13))
    check("gamma = 1: L = 2n - 2 is impossible for n = 2..12", ok)

    # 8. negative controls: every item must be REJECTED
    P, q = got[(6, 7)]
    bad = []
    bad.append(("claim order 8 for the 12-pulse solution", is_solution(P, q, 8, g)[0]))
    P2 = list(P); P2[-1] += Fr(1, 10 ** 12)
    bad.append(("top coefficient of P changed by 1e-12", is_solution(P2, q, 7, g)[0]))
    bad.append(("12-pulse solution used for another angle, gamma = 1/2", is_solution(P, q, 7, Fr(1, 2))[0]))
    F = family(6, 7, g)
    P3, q3 = member(F, [Fr(0)])
    bad.append(("right orders but R < 0 somewhere (free coefficient 0)", is_solution(P3, q3, 7, g)[0]))
    P4, q4 = member(family(5, 6, g), [Fr(-1)])
    bad.append(("a 10-pulse member at order 6", is_solution(P4, q4, 6, g)[0]))
    bad.append(("exclusion of the true case (12, 7) by the (10, 6) weights",
                excluded(6, 7, g, INFEASIBLE[(5, 6)])[0]))
    bad.append(("exclusion with a negative weight",
                excluded(5, 6, g, [["1/2", "-1"], ["0", "1"]])[0]))
    t2 = list(tans); t2[4] += Fr(1, 10 ** 6)
    bad.append(("one of the 12 phases shifted by about 1e-6", max(phase_residuals(t2, g, 7)) < Fr(1, 10 ** 30)))
    bad.append(("12 equal phases", max(phase_residuals([Fr(0)] * 12, g, 7)) < Fr(1, 10 ** 30)))
    for name, accepted in bad:
        check("negative control rejected: " + name, not accepted)


def candidate(path):
    with open(path) as fh:
        d = json.load(fh)
    g, n = Fr(d.get("gamma", "1/4")), int(d["n"])
    if not 0 < g < 2 or n < 1:
        raise SystemExit("need 0 < gamma < 2 and n >= 1")
    P, q = [Fr(s) for s in d["P"]], [Fr(s) for s in d["q"]]
    ok, why, m = is_solution(P, q, n, g)
    print("gamma = %s, order n = %d, pulses L = %d, L/n = %.4f: %s (%s)"
          % (g, n, 2 * m, 2 * m / n, "ACCEPTED" if ok else "REJECTED", why))
    return 0 if ok else 1


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--candidate":
        sys.exit(candidate(sys.argv[2]))
    if len(sys.argv) != 1:
        sys.exit(__doc__)
    t0 = time.time()
    main()
    print("time: %.1f s" % (time.time() - t0))
    if FAILED:
        print("RESULT: %d CHECK(S) FAILED" % len(FAILED))
        sys.exit(1)
    print("RESULT: ALL CHECKS PASSED.  These are benchmarks; they do not decide the asymptotic question.")
