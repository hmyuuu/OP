#!/usr/bin/env python3
"""Checks for the proposal on learning an unknown three-outcome quantum measurement.

Python 3 standard library only, single thread.
  python3 -I -B verify_proposal.py                    run every check
  python3 -I -B verify_proposal.py --candidate FILE   screen a claimed bracket for C_3

The program supports the stated background. It does not determine C_3.
Section numbers refer to sources.md. Spins are stored doubled: key k means j = k/2.
"""
import itertools
import json
import math
import random
import sys
from decimal import Decimal as D, getcontext
from fractions import Fraction as Fr

getcontext().prec = 40
PI = D("3.1415926535897932384626433832795028841972")
J0 = D("2.4048255576957727686216318793264546431242")   # first zero of Bessel J_0
EPS = D("1e-25")
MARGIN = 1e-11        # covers double-precision rounding in the explicit-profile bounds
COUNT = 0


def check(name, ok, info=""):
    global COUNT
    if not ok:
        print("FAIL", name, info)
        sys.exit(1)
    COUNT += 1
    print(f"[{COUNT:02d}] ok  {name}" + (f"  ({info})" if info else ""))


def rejects(name, wrong_claim_holds, info=""):
    check("negative control rejected: " + name, not wrong_claim_holds, info)


# ---------------------------------------------------------------- exact qubit formula
def spins(N, m2=None):
    return [k for k in range(N % 2, N + 1, 2) if m2 is None or k >= abs(m2)]


def pair(a, m, q, qq, sqrt):
    """T(q,qq) = 2 sqrt(4 a^2 q qq + m^2 (q-qq)^2) and its gradient."""
    dq = q - qq
    s = sqrt(4 * a * a * q * qq + m * m * dq * dq)
    return 2 * s, (4 * a * a * qq + 2 * m * m * dq) / s, (4 * a * a * q - 2 * m * m * dq) / s


def value(r, N, ms, num, sqrt):
    """Sum of trace norms for weights r (primal value)."""
    tot = num(0)
    for m2 in ms:
        m, js = num(m2) / 2, spins(N, m2)
        tot += 2 * abs(m) * r[js[0]] + 2 * abs(m) * r[js[-1]]
        for k in js[:-1]:
            tot += pair(num(k) / 2 + 1, m, r[k], r[k + 2], sqrt)[0]
    return tot


def slopes(s, N, ms, num, sqrt):
    """Tangent slopes W_j at a positive reference s (dual certificate).
    If s has an entry above N the top term uses the tangent there too."""
    W = {k: num(0) for k in spins(N)}
    for m2 in ms:
        m, js = num(m2) / 2, spins(N, m2)
        W[js[0]] += 2 * abs(m)
        for k in js:
            if k + 2 in s:
                _, g, gg = pair(num(k) / 2 + 1, m, s[k], s[k + 2], sqrt)
                W[k] += g
                if k + 2 in W:
                    W[k + 2] += gg
            else:
                W[k] += 2 * abs(m)
    return W


def weight(k, single):
    return k + 1 if single else (k + 1) ** 2


def bracket(N, m2=None, steps=1500):
    """Certified [lower, upper] for the optimal fidelity.
    m2=None: parallel measurement uses. m2 given: unitary box at fixed weight m."""
    single = m2 is not None
    ms, js = ([m2] if single else list(range(-N, N + 1, 2))), spins(N, m2)
    w = {k: weight(k, single) for k in js}
    p = {k: 1 / len(js) for k in js}
    for _ in range(steps):
        r = {k: p[k] / w[k] for k in js}
        W = slopes(r, N, ms, float, math.sqrt)
        rat = {k: W[k] / w[k] for k in js}
        v = sum(p[k] * rat[k] for k in js)
        if max(rat.values()) - v < 1e-11:
            break
        z = {k: p[k] * min(4, max(0.25, rat[k] / v)) ** 1.5 for k in js}
        t = sum(z.values())
        p = {k: x / t for k, x in z.items()}
    q = {k: D(repr(p[k])) for k in js}
    t = sum(q.values())
    r = {k: q[k] / t / w[k] for k in js}
    lo = value(r, N, ms, D, D.sqrt)
    hi = max(x / w[k] for k, x in slopes(r, N, ms, D, D.sqrt).items() if k in w)
    return D("0.5") + lo / 4 - EPS, D("0.5") + hi / 4 + EPS


def bessel0(x):
    t = s = 1.0
    for n in range(1, 60):
        t *= -(x * x / 4) / (n * n)
        s += t
    return s


def reference(N, R, m2=None):
    """Explicit reference profiles of Sections 3 and 4, with one entry above N."""
    out = {}
    for k in spins(N, m2) + [N + 2]:
        x = (k + 1) / 2
        g = math.sin(math.pi * x / R) / x if m2 is None else bessel0(
            float(J0) / R * math.sqrt(max(0.0, x * x - (m2 / 2) ** 2)))
        out[k] = g * g
    return out


def dual_upper(N, R, m2=None):
    ms = [m2] if m2 is not None else list(range(-N, N + 1, 2))
    s = reference(N, R, m2)
    W = slopes(s, N, ms, float, math.sqrt)
    return 0.5 + max(W[k] / weight(k, m2 is not None) for k in spins(N, m2)) / 4 + MARGIN


def primal_lower(N, R, m2=None):
    ms = [m2] if m2 is not None else list(range(-N, N + 1, 2))
    s = reference(N, R, m2)
    js = spins(N, m2)
    t = sum(weight(k, m2 is not None) * s[k] for k in js)
    return 0.5 + value({k: s[k] / t for k in js}, N, ms, float, math.sqrt) / 4 - MARGIN


# ------------------------------------------------- independent brute force, N = 1, 2
def kron(A, B):
    return [[a * b for a in ra for b in rb] for ra in A for rb in B]


def mul(A, B):
    return [[sum(x * y for x, y in zip(r, c)) for c in zip(*B)] for r in A]


def dag(A):
    return [[complex(x).conjugate() for x in c] for c in zip(*A)]


def trace_norm(H):
    """Hermitian trace norm by Jacobi sweeps on the real symmetric doubling."""
    n = len(H)
    A = [[0.0] * (2 * n) for _ in range(2 * n)]
    for i in range(n):
        for j in range(n):
            z = complex(H[i][j])
            A[i][j] = A[i + n][j + n] = z.real
            A[i + n][j], A[i][j + n] = z.imag, -z.imag
    n *= 2
    for _ in range(40):
        if sum(A[i][j] ** 2 for i in range(n) for j in range(i)) < 1e-26:
            break
        for p in range(n):
            for q in range(p + 1, n):
                if abs(A[p][q]) < 1e-17:
                    continue
                th = 0.5 * math.atan2(2 * A[p][q], A[q][q] - A[p][p])
                c, s = math.cos(th), math.sin(th)
                for i in range(n):
                    A[i][p], A[i][q] = c * A[i][p] - s * A[i][q], s * A[i][p] + c * A[i][q]
                for i in range(n):
                    A[p][i], A[q][i] = c * A[p][i] - s * A[q][i], s * A[p][i] + c * A[q][i]
    return sum(abs(A[i][i]) for i in range(n)) / 2


GAUSS4 = [(0.3399810435848563, 0.6521451548625461), (0.8611363115940526, 0.3478548451374538)]


def brute(N, p):
    """Fidelity of the parallel scheme from states and an explicit Haar average."""
    n = 2 ** N
    if N == 1:
        proj = {1: [[1, 0], [0, 1]]}
    else:
        sw = [[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]]
        one = [[float(i == j) for j in range(4)] for i in range(4)]
        proj = {2: [[(one[i][j] + sw[i][j]) / 2 for j in range(4)] for i in range(4)],
                0: [[(one[i][j] - sw[i][j]) / 2 for j in range(4)] for i in range(4)]}
    psi = [[sum(math.sqrt(p[k] / sum(P[a][a] for a in range(n))) * P[i][j]
                for k, P in proj.items()) for j in range(n)] for i in range(n)]
    sz, tot = [[1, 0], [0, -1]], 0.0
    nodes = [(s * x, w / 2 / 8) for x, w in GAUSS4 for s in (1, -1)]
    for z in range(n):
        acc = [[0j] * (2 * n) for _ in range(2 * n)]
        for a8 in range(8):
            al = 2 * math.pi * a8 / 8
            e = complex(math.cos(al / 2), -math.sin(al / 2))
            for x, w in nodes:
                b = math.acos(x) / 2
                U = [[e * math.cos(b), -e * math.sin(b)],
                     [e.conjugate() * math.sin(b), e.conjugate() * math.cos(b)]]
                UN = U if N == 1 else kron(U, U)
                col = [[UN[i][z].conjugate()] for i in range(n)]
                ref = mul([list(c) for c in zip(*psi)], col)
                K = kron(mul(mul(U, sz), dag(U)), mul(ref, dag(ref)))
                for i in range(2 * n):
                    for j in range(2 * n):
                        acc[i][j] += w * K[i][j]
        tot += trace_norm(acc)
    return 0.5 + tot / 4


# ------------------------------------------------------------------ bracket for C_3
def c3_bracket():
    return 4 * J0 * J0 / 3, 14 * PI * PI / 3


def screen(obj):
    """A claimed bracket must be ordered, improve one end and not contradict the known one."""
    try:
        lo, hi = Fr(obj["lower"]), Fr(obj["upper"])
    except (KeyError, TypeError, ValueError, ZeroDivisionError):
        return False, "need string fields 'lower' and 'upper' holding rationals"
    a, b = (Fr(x) for x in c3_bracket())
    if lo > hi:
        return False, "lower exceeds upper"
    if hi < a or lo > b:
        return False, "contradicts the known bracket"
    if lo <= a and hi >= b:
        return False, "no improvement on the known bracket"
    if not str(obj.get("proof", "")).strip():
        return False, "no proof reference"
    return True, "consistent and improving; the proof itself still needs review"


def main():
    rng = random.Random(80)
    print("A. Closed form for each total-spin block (Section 2)")
    ok = True
    for _ in range(300):
        j2 = rng.randrange(0, 12)
        m2 = rng.randrange(-j2, j2 + 1, 2) if j2 else 0
        j, m, a = Fr(j2, 2), Fr(m2, 2), Fr(j2, 2) + 1
        r, rr = Fr(rng.randrange(1, 50), 7), Fr(rng.randrange(1, 50), 11)
        # squared Clebsch-Gordan coefficients, J = j + 1/2 reached from j and from j + 1
        up = {s: (j + 1 + s * m) / (2 * j + 1) for s in (1, -1)}
        dn = {s: (j + 1 - s * m) / (2 * j + 3) for s in (1, -1)}
        # weights enter as r_j (2j+1), so r is the reduced weight
        S = sum(r * (2 * j + 1) * up[s] + rr * (2 * j + 3) * dn[s] for s in (1, -1))
        O2 = (a * a - m * m) * (r - rr) ** 2
        cross = (r * (2 * j + 1)) ** 2 * up[1] * up[-1], (rr * (2 * j + 3)) ** 2 * dn[1] * dn[-1]
        ok &= cross == ((a * a - m * m) * r * r, (a * a - m * m) * rr * rr)
        ok &= S * S - 4 * O2 == 4 * (4 * a * a * r * rr + m * m * (r - rr) ** 2)
    check("block trace norm identity, 300 exact rational cases", ok)

    print("B. Brute-force Haar average against the closed form")
    for N, p in ((1, {1: 1.0}), (2, {0: 0.3, 2: 0.7}), (2, {0: 0.05, 2: 0.95})):
        r = {k: p[k] / (k + 1) ** 2 for k in p}
        f = 0.5 + value(r, N, range(-N, N + 1, 2), float, math.sqrt) / 4
        b = brute(N, p)
        check(f"N={N}, weights {p}", abs(f - b) < 1e-9, f"{b:.10f}")

    print("C. Exact parallel optimum against the published qubit table")
    # rows: N, parallel, adaptive, indefinite order; PRA 110, 042422, solver tolerance 1e-5
    table = [(1, "0.7499", "0.7499", "0.7500"), (2, "0.8114", "0.8114", "0.8114"),
             (3, "0.8676", "0.8684", "0.8698"), (4, "0.8955", "0.8968", "0.8981"),
             (5, "0.9187", "0.9189", "0.9204")]
    par, box = {}, {}
    for N, pp, aa, cc in table:
        par[N] = bracket(N)
        bs = [bracket(N, m2) for m2 in range(N % 2, N + 1, 2)]
        box[N] = max(b[0] for b in bs), max(b[1] for b in bs)
        lo, hi = par[N]
        check(f"N={N} parallel optimum certified and equal to {pp} within 2e-4",
              hi - lo < D("1e-9") and abs(lo - D(pp)) < D("2e-4"), f"{lo:.9f}")
        check(f"N={N} published adaptive {aa} and indefinite-order {cc} lie below the unitary-box bound",
              D(aa) <= box[N][1] and D(cc) <= box[N][1] and lo - D("1e-9") <= box[N][1],
              f"box {box[N][1]:.9f}")
    check("adaptive beats parallel at N=3 in the table", D("0.8684") > par[3][1])

    print("D. Qubit constants (Sections 3 and 4)")
    cpar, cad = 2 * PI * PI / 3, J0 * J0
    check("2 pi^2/3 exceeds j_0^2", cad < cpar, f"{cpar:.6f} > {cad:.6f}")
    gaps = []
    for N in (40, 1600):
        sh = [c * N ** (1 / 3) for c in (1.0, 1.6, 2.4)]
        hi_err = (1 - primal_lower(N, N / 2 + 1.5)) * (N + 2) ** 2
        lo_err = (1 - min(dual_upper(N, N / 2 + c) for c in sh)) * (N + 2) ** 2
        gaps.append(max(abs(hi_err - float(cpar)), abs(lo_err - float(cpar))))
        check(f"N={N}: two-sided (N+2)^2(1-F_par)", 0 < lo_err <= hi_err,
              f"[{lo_err:.4f}, {hi_err:.4f}]")
    check("parallel bracket closes in on 2 pi^2/3", gaps[1] < gaps[0] / 2 and gaps[1] < 0.6,
          f"distance {gaps[0]:.3f} -> {gaps[1]:.3f}")
    gaps = []
    for N in (40, 1600):
        sh = [c * N ** (1 / 3) for c in (1.0, 1.6, 2.4)]
        hi_err = (1 - primal_lower(N, N / 2 + 1.5, 0)) * (N + 3) ** 2
        ub = max(min(dual_upper(N, N / 2 + c, m2) for c in sh) for m2 in range(0, N + 1, 2))
        lo_err = (1 - ub) * (N + 3) ** 2
        gaps.append(max(abs(hi_err - float(cad)), abs(lo_err - float(cad))))
        check(f"N={N}: two-sided unitary-box value, all weights m", 0 < lo_err <= hi_err,
              f"[{lo_err:.4f}, {hi_err:.4f}]")
    check("unitary-box bracket closes in on j_0^2", gaps[1] < gaps[0] / 2 and gaps[1] < 0.6,
          f"distance {gaps[0]:.3f} -> {gaps[1]:.3f}")
    ok = all(D(repr(1 / 3 + 2 / 3 * math.cos(math.pi / (N + 2)) ** 2)) <= par[N][1] for N in par)
    check("published port-based scheme never beats the parallel optimum, N=1..5", ok)

    print("E. Pair reduction (Section 5)")
    ok = True
    for d in (3, 4, 5):
        for _ in range(50):
            E = [[Fr(rng.randrange(0, 9), 13) if i != k else Fr(0) for k in range(d)] for i in range(d)]
            tot = sum(map(sum, E))
            s = Fr(0)
            for i, k in itertools.combinations(range(d), 2):
                rest = sum(E[i][l] + E[k][l] for l in range(d) if l not in (i, k))
                s += (E[i][k] + E[k][i] + rest / 2) / 2
            ok &= s == Fr(d, 4) * tot
    check("sum of pair errors = (d/4) x total error, 150 exact cases", ok)
    # (d/4) d (1-F_d) >= d(d-1)/2 (1-F_2)
    check("factor (d(d-1)/2) / (d^2/4) is 4/3 at d=3", Fr(3 * 2, 2) / Fr(9, 4) == Fr(4, 3))

    print("F. Upper bound from port-based teleportation (Section 6)")
    kv = (0, 1, 3)

    def norm2(k):
        return Fr(sum(x * x for x in k)) - Fr(sum(k) ** 2, 3)

    def canon(k):   # cos(2 pi k.x) on sum x = 1: integer shifts and overall sign are free
        a = tuple(x - k[2] for x in k)
        b = tuple(-x for x in a)
        return max(a, b)

    def wave(k):
        out = {}
        for s in itertools.permutations(range(3)):
            sg = 1
            for i, j in itertools.combinations(range(3), 2):
                sg = -sg if s[i] > s[j] else sg
            c = canon(tuple(k[i] for i in s))
            out[c] = out.get(c, 0) + sg
        return {c: v for c, v in out.items() if v}

    def image(f, wall):
        out = {}
        for k, v in f.items():
            a, b, c = k
            kk = {"x1=x2": (b, a, c), "x2=x3": (a, c, b), "x3=0": (a, b, a + b - c)}[wall]
            out[canon(kk)] = out.get(canon(kk), 0) + v
        return out

    f = wave(kv)
    check("explicit wave is nonzero and odd under all three wall reflections",
          bool(f) and all(image(f, w) == {k: -v for k, v in f.items()} for w in ("x1=x2", "x2=x3", "x3=0")))
    check("its Laplace eigenvalue is 56 pi^2/3", 4 * norm2(kv) == Fr(56, 3)
          and all(norm2(k) == norm2(kv) for k in f))
    check("same recipe at d=2 gives the known pi^2/N^2", 4 * (Fr(0 + 1) - Fr(1, 2)) / 2 == 1)
    lo, hi = c3_bracket()
    check("C_3 bracket [4 j_0^2/3, 14 pi^2/3]", D("7.710") < lo < D("7.712") and D("46.05") < hi < D("46.07"),
          f"[{lo:.6f}, {hi:.6f}]")
    check("3/4 of 56/9 is 14/3", Fr(3, 4) * Fr(56, 9) == Fr(14, 3))

    print("G. Candidate screening and negative controls")
    good = {"lower": "8", "upper": "46", "proof": "example.pdf"}
    check("a consistent improving bracket passes the screen", screen(good)[0])
    for name, bad in (("lower above upper", {"lower": "30", "upper": "20", "proof": "x"}),
                      ("bracket below 4 j_0^2/3", {"lower": "5", "upper": "7", "proof": "x"}),
                      ("bracket above 14 pi^2/3", {"lower": "47", "upper": "50", "proof": "x"}),
                      ("no improvement", {"lower": "7", "upper": "47", "proof": "x"}),
                      ("missing proof", {"lower": "8", "upper": "46"}),
                      ("malformed number", {"lower": "eight", "upper": "46", "proof": "x"})):
        rejects(name, screen(bad)[0], screen(bad)[1])
    rejects("parallel optimum at N=3 reaches the adaptive value 0.8684", par[3][1] >= D("0.8684"))
    rejects("parallel optimum at N=2 equals the unitary-box value 5/6", abs(par[2][1] - D(5) / 6) < D("1e-3"))
    p = {0: 0.3, 2: 0.7}
    r = {k: p[k] / (k + 1) ** 2 for k in p}
    right = 0.5 + math.sqrt(r[0] * r[2]) + 2 * r[2]
    wrong = 0.5 + math.sqrt(r[0] * r[2])
    check("the N=2 closed form written out by hand agrees", abs(right - brute(2, p)) < 1e-9)
    rejects("closed form without its m-dependent part matches brute force at N=2",
            abs(wrong - brute(2, p)) < 1e-3)
    bad = wave((0, 1, 2))
    rejects("lower wave (0,1,2) gives a valid eigenfunction", bool(bad))
    k = (0, 1, 3)
    rejects("an unsymmetrised plane wave vanishes on the walls",
            image({canon(k): 1}, "x1=x2") == {canon(k): -1})
    print(f"\nAll {COUNT} checks passed. C_3 itself is not determined.")


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--candidate":
        with open(sys.argv[2], encoding="utf-8") as fh:
            good, why = screen(json.load(fh))
        print(("SCREEN PASS: " if good else "SCREEN FAIL: ") + why)
        sys.exit(0 if good else 1)
    if len(sys.argv) != 1:
        print(__doc__)
        sys.exit(2)
    main()
