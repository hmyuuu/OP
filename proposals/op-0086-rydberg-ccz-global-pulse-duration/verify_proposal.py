#!/usr/bin/env python3
"""Verifier for: "Can one global laser pulse make a Rydberg CCZ gate in time below 10.8/Omega?"

Python 3 standard library only.  Exit code 0 means that every check passed.
It checks the model, the gate identity, the published pulses, a rigorous
upper bound S_min <= 10.81435, the reduction to the CZ gate, the elementary
lower bound, and negative controls.  It does NOT decide the open question.

Units: Omega_max = 1, so S = T * Omega_max.  Sector k = 1, 2, 3 is the
two-level system with Hamiltonian (sqrt(k)/2) (e^{i phi}|g><r| + h.c.).
"""
import cmath
import math
import sys
from decimal import Decimal as D, getcontext

getcontext().prec = 60
FAILED = []


def check(name, ok, info=""):
    print(("PASS  " if ok else "FAIL  ") + name + (("  | " + info) if info else ""))
    if not ok:
        FAILED.append(name)


# 240 equal segments; phases in units of 1e-6 rad.
PHASES = [int(w) for w in """
    0 961 3009 6287 10937 17100 24922 34543 46099 59728 75560 93716
    114317 137471 163273 191813 223164 257381 294511 334576 377575 423495 472293 523896
    578214 635124 694471 756077 819731 885192 952195 1020446 1089625 1159395 1229399 1299264
    1368607 1437040 1504172 1569613 1632976 1693890 1751987 1806918 1858355 1905977 1949487 1988613
    2023092 2052682 2077170 2096345 2110020 2118034 2120226 2116462 2106633 2090630 2068378 2039830
    2004950 1963740 1916247 1862538 1802733 1737012 1665590 1588752 1506848 1420281 1329523 1235115
    1137640 1037743 936109 833446 730486 627959 526587 427066 330052 236159 145944 59892
    -21562 -98055 -169302 -235060 -295156 -349478 -397949 -440540 -477274 -508186 -533352 -552880
    -566883 -575502 -578903 -577249 -570726 -559539 -543890 -523998 -500100 -472429 -441233 -406776
    -369317 -329129 -286494 -241689 -195002 -146722 -97133 -46521 4833 56654 108677 160645
    212314 263453 313848 363300 411625 458663 504268 548314 590697 631327 670136 707074
    742107 775216 806402 835677 863068 888616 912370 934392 954755 973536 990822 1006709
    1021292 1034674 1046964 1058268 1068696 1078360 1087369 1095834 1103861 1111555 1119019 1126681
    1133980 1141322 1148837 1156573 1164595 1172964 1181732 1190941 1200627 1210813 1221518 1232744
    1244491 1256743 1269476 1282657 1296240 1310173 1324391 1338820 1353377 1367972 1382502 1396861
    1410931 1424589 1437707 1450149 1461774 1472438 1481994 1490288 1497172 1502488 1506083 1507805
    1507502 1505023 1500226 1492968 1483112 1470535 1455114 1436736 1415308 1390739 1362954 1331903
    1297542 1259850 1218836 1174520 1126953 1076220 1022422 965699 906224 844194 779843 713440
    645278 575680 505000 433610 361903 290288 219184 149017 80212 13194 -51621 -113830
    -173041 -228880 -280996 -329054 -372739 -411767 -445865 -474782 -498298 -516197 -528289 -534411""".split()]
DURATION = "10.814344858"          # starting value; the certificate encloses the exact one
CLAIMED_UPPER = D("10.81435")


# ---------------------------------------------------------------- float model
def sector(k, phases, S):
    """Final (g, r) of sector k from (1, 0), equal segments, unit drive."""
    a = math.sqrt(k) * S / len(phases) / 2
    c, s = math.cos(a), math.sin(a)
    g, r = 1 + 0j, 0j
    for p in phases:
        e = cmath.exp(1j * p)
        g, r = c * g - 1j * s * e * r, c * r - 1j * s * e.conjugate() * g
    return g, r


def defect(phases, S, target="flipped"):
    """Largest violation of the gate conditions, with the free angle removed."""
    (g1, r1), (g2, r2), (g3, r3) = (sector(k, phases, S) for k in (1, 2, 3))
    if target == "flipped":
        e = [g2 + g1 ** 2, g3 - g1 ** 3]
    elif target == "ordinary":
        e = [g2 - g1 ** 2, g3 + g1 ** 3]
    else:  # two-atom CZ
        return max(map(abs, [r1, r2, g2 + g1 ** 2]))
    return max(map(abs, [r1, r2, r3] + e))


def star_block(n, phases, S):
    """Same evolution on |g..g> and the n singly excited states (n+1 levels).
    Matrix exponentials by Taylor series; no sqrt(n) reduction is used."""
    dt = S / len(phases)
    v = [1 + 0j] + [0j] * n
    for p in phases:
        e = cmath.exp(1j * p) / 2
        term, out = v[:], v[:]
        for m in range(1, 13):
            h = [e * sum(term[1:])] + [e.conjugate() * term[0]] * n
            term = [-1j * dt / m * x for x in h]
            out = [x + y for x, y in zip(out, term)]
        v = out
    return v


# --------------------------------------------------- published smooth pulses
def published(S, d0, sines, cosines, M=6000):
    """Locher et al., PRX Quantum 7, 020354, Eqs. (4) and (6).  The constant
    detuning Delta_0 enters as -Delta_0 t in the phase."""
    out = []
    for j in range(M):
        t = (j + 0.5) * S / M
        x = -d0 * t
        for n, (A, al) in enumerate(sines, 1):
            x += al * math.sin(2 * math.pi / S * n * (1 + math.tanh(A) / 2) * (t - S / 2))
        for n, (B, be) in enumerate(cosines, 1):
            x += be * math.cos(2 * math.pi / S * n * (1 + math.tanh(B) / 2) * (t - S / 2))
        out.append(x)
    return out


# ------------------------------------------------------- certified existence
def dcossin(x):
    """cos and sin of a Decimal by argument halving and Taylor series."""
    h = 6
    y = x / 2 ** h
    c = t = D(1)
    s = u = y
    n = 0
    while abs(t) > D(10) ** -70 or abs(u) > D(10) ** -70:
        n += 2
        t = -t * y * y / (n * (n - 1))
        u = -u * y * y / (n * (n + 1))
        c += t
        s += u
    for _ in range(h):
        c, s = c * c - s * s, 2 * s * c
    return c, s


class C:
    """Small Decimal complex type."""
    __slots__ = ("a", "b")

    def __init__(self, a, b=D(0)):
        self.a, self.b = a, b

    def __add__(self, o): return C(self.a + o.a, self.b + o.b)
    def __sub__(self, o): return C(self.a - o.a, self.b - o.b)
    def __neg__(self): return C(-self.a, -self.b)
    def __mul__(self, o): return C(self.a * o.a - self.b * o.b, self.a * o.b + self.b * o.a)
    def scale(self, x): return C(self.a * x, self.b * x)
    def conj(self): return C(self.a, -self.b)
    def mi(self): return C(self.b, -self.a)      # times -i
    def pi(self): return C(-self.b, self.a)      # times +i


def system(phases, S):
    """F (8 real equations) and its Jacobian in (phases, S).
    F = Re r_k, Im r_k (k=1,2,3), Im u, Im v with
    u = -g2 conj(g1)^2 and v = g3 conj(g1)^3."""
    N = len(phases)
    es = [C(*dcossin(p)) for p in phases]
    G, R, dG, dR = [], [], [], []
    for k in (1, 2, 3):
        w = D(k).sqrt() / 2
        c, s = dcossin(w * S / N)
        up = [e.mi().scale(s) for e in es]
        dn = [e.conj().mi().scale(s) for e in es]
        g, r = [C(D(1))], [C(D(0))]
        for j in range(N):
            g.append(g[j].scale(c) + up[j] * r[j])
            r.append(dn[j] * g[j] + r[j].scale(c))
        # W_j = evolution after segment j = [[p, q], [-q*, p*]]
        p, q = C(D(1)), C(D(0))
        dg, dr = [None] * N, [None] * N
        tg, tr = C(D(0)), C(D(0))
        for j in range(N - 1, -1, -1):
            x, y = up[j].pi() * r[j], -(dn[j].pi() * g[j])
            dg[j], dr[j] = p * x + q * y, p.conj() * y - q.conj() * x
            x, y = es[j].mi() * r[j + 1], es[j].conj().mi() * g[j + 1]
            tg = tg + p * x + q * y
            tr = tr + p.conj() * y - q.conj() * x
            p, q = p.scale(c) + q * dn[j], p * up[j] + q.scale(c)
        dg.append(tg.scale(w / N))
        dr.append(tr.scale(w / N))
        G.append(g[N]); R.append(r[N]); dG.append(dg); dR.append(dr)
    h = G[0].conj()
    h2 = h * h
    h3 = h2 * h
    u, v = -(G[1] * h2), G[2] * h3
    F = [z.a for z in R] + [z.b for z in R] + [u.b, v.b]
    J = [[z.a for z in row] for row in dR] + [[z.b for z in row] for row in dR]
    two, three = D(2), D(3)
    J.append([(-(dG[1][j] * h2) - (G[1] * h * dG[0][j].conj()).scale(two)).b for j in range(N + 1)])
    J.append([(dG[2][j] * h3 + (G[2] * h2 * dG[0][j].conj()).scale(three)).b for j in range(N + 1)])
    return F, J, u, v


def inverse(M):
    n = len(M)
    A = [row[:] + [D(int(i == j)) for j in range(n)] for i, row in enumerate(M)]
    for i in range(n):
        p = max(range(i, n), key=lambda r: abs(A[r][i]))
        A[i], A[p] = A[p], A[i]
        d = A[i][i]
        A[i] = [x / d for x in A[i]]
        for r in range(n):
            if r != i:
                f = A[r][i]
                A[r] = [x - f * y for x, y in zip(A[r], A[i])]
    return [row[n:] for row in A]


def norm(xs):
    return sum(x * x for x in xs).sqrt()


def right_inverse(J):
    m = len(J)
    Q = inverse([[sum(x * y for x, y in zip(J[i], J[j])) for j in range(m)] for i in range(m)])
    n = len(J[0])
    return [[sum(J[i][c] * Q[i][j] for i in range(m)) for j in range(m)] for c in range(n)]


def certify(phases, S, newton):
    """Contraction test for G(y) = F(x0 + A y).  If
        |F(x0)| + (|I - J A| + H |A|^2 rho) rho <= rho
    then F has an exact zero within |A| rho of x0.  H bounds |F''| on all of
    the domain S <= 11 (derivation: sources.md, Section 3).
    Returns (ok, S, error radius, residual, H, |A|)."""
    N = len(phases)
    x = [D(p) for p in phases] + [D(S)]
    for _ in range(newton):
        F, J, _, _ = system(x[:-1], x[-1])
        A = right_inverse(J)
        x = [xi - sum(a * f for a, f in zip(row, F)) for xi, row in zip(x, A)]
    F, J, u, v = system(x[:-1], x[-1])
    A = right_inverse(J)
    m = len(F)
    JA = [[sum(J[i][c] * A[c][j] for c in range(N + 1)) - int(i == j) for j in range(m)] for i in range(m)]
    slack = D(10) ** -45                       # far above the 60-digit rounding error
    eta = norm(F) + slack
    eps = norm([e for row in JA for e in row]) + slack
    a = norm([e for row in A for e in row]) + slack
    M, E = [], []
    for k in (1, 2, 3):
        q = D(k).sqrt()
        seg = q * 11 / (2 * N)                 # bounds sin(sqrt(k) S / 2N)
        M.append(seg * D(N).sqrt() + q / 2)
        E.append(M[-1] ** 2 + seg + q / N)
    Hu = E[1] + 2 * E[0] + 4 * M[1] * M[0] + 2 * M[0] ** 2
    Hv = E[2] + 3 * E[0] + 6 * M[2] * M[0] + 6 * M[0] ** 2
    H = norm(E + [Hu, Hv]) + D("0.001")
    rho = 4 * eta
    ok = (eta + (eps + H * a * a * rho) * rho <= rho and x[-1] + a * rho < 11 and x[-1] > 0
          and u.a > D("0.9") and v.a > D("0.9") and a * rho < D("0.001"))
    return ok, x[-1], a * rho, eta, H, a


def main():
    ph = [p * 1e-6 for p in PHASES]
    S0 = float(DURATION)

    print("== 1. Model and gate identity ==")
    for n in (2, 3):
        v = star_block(n, ph, S0)
        g, r = sector(n, ph, S0)
        err = max([abs(v[0] - g)] + [abs(x - r / math.sqrt(n)) for x in v[1:]])
        check(f"{n} blockaded atoms reduce to one two-level system with coupling sqrt({n})", err < 1e-10, f"error {err:.1e}")
    z = cmath.exp(0.7j)
    d = [1, z, -z ** 2, z ** 3]
    fixed = [d[w] * (-1 / z) ** w for w in range(4)]
    check("diag(1, z, -z^2, z^3) becomes +1 on 000 and -1 elsewhere after equal Z rotations",
          max(abs(fixed[w] - (1 if w == 0 else -1)) for w in range(4)) < 1e-14)
    check("flipping all three qubits turns that gate into minus CCZ",
          all((1 if 3 - w == 0 else -1) == -(-1 if w == 3 else 1) for w in range(4)))

    print("== 2. Published pulses (floating point) ==")
    cz = published(7.61140652, 0.07842706, [(1.80300902, -0.61792703)], [])
    e = defect(cz, 7.61140652, "cz")
    check("Locher et al. Table I CZ pulse, S = 7.6114", e < 2e-5, f"defect {e:.1e}")
    p14 = published(10.83264840, -0.00808517,
                    [(1.29967575, -0.15117887), (-0.18593552, -0.37946965), (0.07813142, -0.48186569)],
                    [(0.26117336, 0.32173635), (-0.33014685, -1.01300629), (0.36779145, 0.24847061)])
    e = defect(p14, 10.83264840)
    check("Locher et al. Table II CCZ pulse, S = 10.8326", e < 2e-5, f"defect {e:.1e}")
    p8 = published(10.97094681, -0.19566367,
                   [(0.43131090, -1.16460209), (1.05669771, -0.70545851), (0.88054914, -0.22756692)], [])
    e = defect(p8, 10.97094681)
    check("Locher et al. Table II CCZ pulse, S = 10.9709", e < 1e-3, f"defect {e:.1e}")

    print("== 3. Certified upper bound ==")
    xs = [D(p) / 10 ** 6 for p in PHASES]
    x0 = xs + [D(DURATION)]
    J = system(x0[:-1], x0[-1])[1]
    h, worst = D(10) ** -15, D(0)
    for c in (0, 57, 120, 239, 240):
        up, dn = x0[:], x0[:]
        up[c] += h
        dn[c] -= h
        Fu, Fd = system(up[:-1], up[-1])[0], system(dn[:-1], dn[-1])[0]
        worst = max([worst] + [abs((a - b) / (2 * h) - row[c]) for a, b, row in zip(Fu, Fd, J)])
    check("the Jacobian agrees with central differences", worst < D(10) ** -28, f"error {worst:.0E}")
    ok, S, rad, eta, H, a = certify(xs, DURATION, 5)
    check("an exact gate exists near the stored 240-segment pulse", ok,
          f"residual {eta:.1E}, |A| {a:.1f}, H {H:.1f}")
    check("its duration is below 10.81435", ok and S + rad < CLAIMED_UPPER, f"S = {S:.12f} +- {rad:.0E}")
    check("it is shorter than the 10.8326 pulse of Locher et al.", ok and S + rad < D("10.8326"))
    check("it is NOT below the threshold 10.8 of the open question", S - rad > D("10.8"))

    print("== 4. Lower bounds ==")
    g1, g2 = sector(1, ph, S0)[0], sector(2, ph, S0)[0]
    check("sectors 1 and 2 of a CCZ pulse satisfy the CZ condition g2 = -g1^2", abs(g2 + g1 ** 2) < 1e-5)
    f = lambda x: (x % (2 * math.pi)) * (2 * math.pi - x % (2 * math.pi))
    bound = lambda t: 2 * math.sqrt(max(f(t), f(2 * t + math.pi) / 2, f(3 * t) / 3))
    grid = min(bound(2 * math.pi * j / 200000) for j in range(200000))
    closed = 2 * math.pi * math.sqrt(4 * math.sqrt(1.5) - 4.5)
    check("elementary sector bound: S >= 2 pi sqrt(4 sqrt(3/2) - 9/2)", abs(grid - closed) < 1e-4, f"{closed:.4f}")
    worst = 0
    for k in (1, 2, 3):
        for al in (0.4, 1.3, 2.9):
            T = 2 * math.sqrt(al * (2 * math.pi - al) / k)
            rate = 2 * (math.pi - al) / T       # helical phase phi(t) = -rate t closes the loop
            M = 4000
            g, r = sector(k, [-rate * (j + 0.5) * T / M for j in range(M)], T)
            worst = max(worst, abs(r), min(abs(g - cmath.exp(1j * al)), abs(g - cmath.exp(-1j * al))))
    check("the one-sector bound S >= 2 sqrt(a(2 pi - a)/k) is attained by constant detuning", worst < 1e-5, f"{worst:.1e}")
    check("bracket is consistent: 3.968 < 7.6 < 10.8 < 10.81435", closed < 7.6 < 10.8 < float(CLAIMED_UPPER))

    print("== 5. Negative controls (each must be rejected) ==")
    bad = ph[:]
    bad[100] += 0.05
    e = defect(bad, S0)
    check("one phase changed by 0.05 rad", e > 1e-3, f"defect {e:.1e}")
    ok, *_ = certify([D(b).quantize(D("1e-12")) for b in bad], DURATION, 0)
    check("the certificate refuses that changed pulse (no refinement)", not ok)
    e = defect(ph, 10.79)
    check("the same phases squeezed into S = 10.79", e > 1e-3, f"defect {e:.1e}")
    ok, *_ = certify(xs, "10.79", 0)
    check("the certificate refuses the squeezed pulse (no refinement)", not ok)
    e = defect(ph, S0, "ordinary")
    check("the pulse is not the unflipped CCZ target", e > 1, f"defect {e:.2f}")
    e = defect(cz, 7.61140652)
    check("the fastest known CZ pulse is not a CCZ pulse", e > 0.1, f"defect {e:.2f}")
    e = defect([0.0] * 240, 2 * math.pi)
    check("a resonant 2 pi pulse is not a CCZ pulse", e > 0.1, f"defect {e:.2f}")

    print()
    if FAILED:
        print(f"{len(FAILED)} CHECK(S) FAILED")
        return 1
    print("ALL CHECKS PASSED.  Known bracket: 7.6 < S_min <= 10.81435.  Whether S_min < 10.8 is not decided here.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
