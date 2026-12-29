#!/usr/bin/env python3
"""Exact check of the mathematics behind the challenge to PC-90633.

Standard library only. All arithmetic is in fractions.Fraction.

Channel: |m><n| -> q^((m-n)^2) |m><n|,  q = exp(-gamma/2),  dot = d/dgamma.
Isometry: |n> -> |n>|e_n>, with real unit vectors and <e_m|e_n> = G_mn.
Tangent: T_mn = <e_m|de_n>, any real T with T + T^t = dG (so T_nn = 0).

Claim checked (region R: 0 < q <= 1/32, 0 < E <= 1/8):
    J_E(gamma) = E(1-E)/(e^gamma - 1) = q^2 E(1-E)/(1-q^2)
for every number of uses, adaptive or not. The best one-use probe attains it.

The script does not read GitHub or the website. The text of the card and the
state of the issues are quoted in challenge.md with links.
"""
from fractions import Fraction as F
import sys

passed = 0


def check(name, ok):
    global passed
    if not ok:
        print("FAIL  " + name)
        print("RESULT: CHALLENGE NOT CONFIRMED")
        sys.exit(1)
    passed += 1
    print("ok    " + name)


# ---------- exact linear algebra ----------
def mul(A, B):
    Bt = list(zip(*B))
    return [[sum(a * b for a, b in zip(r, c)) for c in Bt] for r in A]


def tr(A):
    return [list(c) for c in zip(*A)]


def solve(A, B):
    """Return X with A X = B (exact Gauss-Jordan)."""
    n = len(A)
    M = [list(A[i]) + list(B[i]) for i in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        pv = M[c][c]
        M[c] = [x / pv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [row[n:] for row in M]


# ---------- the model ----------
def gram(q, d):
    return [[q ** ((m - n) ** 2) for n in range(d)] for m in range(d)]


def dgram(q, d):
    return [[-F((m - n) ** 2, 2) * q ** ((m - n) ** 2) for n in range(d)]
            for m in range(d)]


def value(q, E):
    return q * q * E * (1 - E) / (1 - q * q)


def line(q, E):
    """mu, nu of the affine majorant mu + nu*n of the level costs."""
    c = q * q / (1 - q * q)
    return c * E * E, c * (1 - 2 * E)


def qfi(q, amp):
    """Exact SLD QFI of the one-use probe sum_n amp[n]|n> (rational amplitudes)."""
    lev = [n for n, a in enumerate(amp) if a != 0]
    k = len(lev)
    R = [[amp[a] * amp[b] * q ** ((a - b) ** 2) for b in lev] for a in lev]
    D = [[-F((a - b) ** 2, 2) * amp[a] * amp[b] * q ** ((a - b) ** 2)
          for b in lev] for a in lev]
    A = [[F(0)] * (k * k) for _ in range(k * k)]
    b = [[F(0)] for _ in range(k * k)]
    for i in range(k):
        for j in range(k):
            row = i * k + j
            b[row][0] = 2 * D[i][j]
            for s in range(k):
                A[row][s * k + j] += R[i][s]      # (R L)_ij
                A[row][i * k + s] += R[s][j]      # (L R)_ij
    x = solve(A, b)
    L = [[x[i * k + j][0] for j in range(k)] for i in range(k)]
    LL, RL = mul(L, R), mul(R, L)
    assert all(LL[i][j] + RL[i][j] == 2 * D[i][j]
               for i in range(k) for j in range(k))
    return sum(D[i][j] * L[j][i] for i in range(k) for j in range(k))


def tangent(q, E, d):
    """The certificate. Levels 0,1 get the optimal tangent of the 0/1 probe.
    Their overlaps with every other e_n are then fixed. The rest is dG/2."""
    s2 = 1 - q * q
    G, D = gram(q, d), dgram(q, d)
    T = [[D[m][n] / 2 for n in range(d)] for m in range(d)]
    # de_0 = c0 (e_1 - q e_0),  de_1 = c1 (e_0 - q e_1)
    c0, c1 = -q * E / (2 * s2), -q * (1 - E) / (2 * s2)
    for m in range(d):
        T[m][0] = c0 * (G[m][1] - q * G[m][0])
        T[m][1] = c1 * (G[m][0] - q * G[m][1])
    for h in (0, 1):
        for n in range(2, d):
            T[h][n] = D[h][n] - T[n][h]
    return G, D, T


def costs(G, T):
    """4 |de_n|^2 = 4 (T^t G^-1 T)_nn."""
    X = solve(G, T)
    d = len(G)
    return [4 * sum(T[m][n] * X[m][n] for m in range(d)) for n in range(d)], X


# ---------- 1. attainment by one-use probes ----------
qs = [F(1, 32), F(1, 40), F(1, 100), F(1, 1000)]
trip = [(1, 3, 10), (1, 4, 17), (1, 10, 101), (2, 7, 53)]     # a^2 + b^2 = N
ok = True
for q in qs:
    for a, b, N in trip:
        E = F(a * a, N)
        # amplitudes b/sqrt(N), a/sqrt(N): scale out N (QFI is linear in R, D)
        ok &= E <= F(1, 8) and qfi(q, [F(b), F(a)]) / N == value(q, E)
check("one-use probe on levels 0,1 has QFI E(1-E)/(e^gamma-1): "
      "16 exact points", ok)

# ---------- 2. dual certificate on finite heads ----------
d = 9
ok_sum = ok_diag = ok_eq = ok_dom = True
pts = [(q, E) for q in qs for E in (F(1, 8), F(1, 10), F(1, 17), F(1, 1000))]
for q, E in pts:
    G, D, T = tangent(q, E, d)
    c, _ = costs(G, T)
    mu, nu = line(q, E)
    ok_sum &= all(T[m][n] + T[n][m] == D[m][n]
                  for m in range(d) for n in range(d))
    ok_diag &= all(T[n][n] == 0 for n in range(d))
    ok_eq &= c[0] == mu and c[1] == mu + nu and mu + nu * E == value(q, E)
    ok_dom &= nu > 0 and all(c[n] < mu + nu * n for n in range(2, d))
check("certificate satisfies T + T^t = dG (16 points, 9 levels)", ok_sum)
check("certificate has <e_n|de_n> = 0 for every level", ok_diag)
check("level costs touch the line at n=0,1 and line(E) = claimed rate", ok_eq)
check("level costs stay strictly below the line for n=2..8", ok_dom)

# ---------- 3. the same bound for ALL levels and the WHOLE region ----------
# Everything is divided by q^2. Each quantity below increases with q and E,
# so its value at the corner q=1/32, E=1/8 bounds it on the whole region.
q, E = F(1, 32), F(1, 8)
s2 = 1 - q * q
lam = 1 - 2 * q / (1 - q)                    # Gershgorin: G >= lam on l^2
tail = 1 + 16 * q ** 6 / (1 - q)             # >= sum_k k^4 q^(2k^2-2)
T12 = 1 + q * q / s2                         # >= 2|T_12|/q
T02 = 4 * q ** 3 + E * q / s2                # >= 2|T_02|/q
B2 = (tail / 4 + T12 ** 2 + T02 ** 2) / lam  # level 2: tail on one side only
T13 = 4 * q ** 3 + q ** 5 / s2               # n>=3 is largest at n=3
T03 = 9 * q ** 8 + E * q ** 4 / s2
B3 = (tail / 2 + T13 ** 2 + T03 ** 2) / lam
low2 = 2 * (1 - 2 * E)                       # line(n)/q^2 >= n(1-2E)
low3 = 3 * (1 - 2 * E)
check("all of region R, level 2: cost/q^2 <= %.6f < %.2f" % (B2, low2),
      lam > 0 and B2 < low2)
check("all of region R, every level n>=3: cost/q^2 <= %.6f < %.2f"
      % (B3, low3), B3 < low3)
ok = True
for q, E in pts:                             # the analytic bounds really bound
    G, D, T = tangent(q, E, d)
    c, _ = costs(G, T)
    ok &= c[2] / q ** 2 <= B2 and all(x / q ** 2 <= B3 for x in c[3:])
check("exact costs at the 16 points respect both analytic bounds", ok)

# ---------- 4. other one-use probes obey the bound ----------
ok, cnt = True, 0
for q in (F(1, 32), F(1, 100)):
    for amp in ([5, 1, 1], [9, 2, 1], [7, 0, 1], [6, 1, 0, 1], [10, 3, 1],
                [4, 1, 1, 1], [12, 1, 2, 1], [3, 1, 0]):
        N = sum(a * a for a in amp)
        mean = F(sum(n * a * a for n, a in enumerate(amp)), N)
        J = qfi(q, [F(a) for a in amp]) / N
        for E0 in (F(1, 8), F(1, 17)):
            mu, nu = line(q, E0)
            ok &= J <= mu + nu * mean
            cnt += 1
check("exact QFI of other probes on up to 4 levels stays under the line: "
      "%d cases" % cnt, ok)


# ---------- 5. adaptive use: the cross term vanishes ----------
def householder(v):
    n, s = len(v), sum(x * x for x in v)
    return [[F(int(i == j)) - F(2 * v[i] * v[j], s) for j in range(n)]
            for i in range(n)]


def two_calls(G, dE, U, phi, dim, anc):
    """State and derivative parts after call, control U, call.
    Keys (n, a, i, j): level, memory, coefficients on e_i (x) e_j.
    dE[m][n] are the coefficients of de_n on e_m."""
    def after(first):
        out = {}
        for n in range(dim):
            for a in range(anc):
                x = phi[n * anc + a]
                for i in range(dim):
                    w = x * (dE[i][n] if first else F(int(i == n)))
                    if w:
                        for k in range(dim * anc):
                            u = U[k][n * anc + a]
                            if u:
                                key = (k // anc, k % anc, i)
                                out[key] = out.get(key, F(0)) + u * w
        return out

    def second(st, der):
        out = {}
        for (n, a, i), x in st.items():
            for j in range(dim):
                w = x * (dE[j][n] if der else F(int(j == n)))
                if w:
                    out[(n, a, i, j)] = out.get((n, a, i, j), F(0)) + w
        return out
    mid = after(False)
    return mid, second(after(True), False), second(mid, True)


def ip(G, x, y):
    t = F(0)
    for (n, a, i, j), u in x.items():
        for (n2, a2, i2, j2), w in y.items():
            if n == n2 and a == a2:
                t += u * w * G[i][i2] * G[j][j2]
    return t


q, E, dim, anc = F(1, 32), F(1, 10), 3, 2
G, D, T = tangent(q, E, dim)
c, dE = costs(G, T)
mu, nu = line(q, E)
ok_cross = ok_add = ok_bound = True
for v, phi in (([1, 2, 0, 1, -1, 1], [5, 1, 1, 2, 0, 1]),
               ([3, 1, 1, 0, 2, -1], [4, 0, 1, 1, 1, 0]),
               ([1, 1, 1, 1, 1, 1], [6, -1, 2, 1, 1, 1])):
    U = householder(v)
    phi = [F(x) for x in phi]
    N = sum(x * x for x in phi)
    mid, x1, x2 = two_calls(G, dE, U, phi, dim, anc)
    p1 = [sum(phi[n * anc + a] ** 2 for a in range(anc)) / N
          for n in range(dim)]
    p2 = [sum(mid.get((n, a, i), F(0)) * mid.get((n, a, i2), F(0)) * G[i][i2]
              for a in range(anc) for i in range(dim) for i2 in range(dim)) / N
          for n in range(dim)]
    assert sum(p1) == 1 and sum(p2) == 1
    total = 4 * (ip(G, x1, x1) + 2 * ip(G, x1, x2) + ip(G, x2, x2)) / N
    ok_cross &= ip(G, x1, x2) == 0
    ok_add &= total == sum((p1[n] + p2[n]) * c[n] for n in range(dim))
    energy = sum(n * (p1[n] + p2[n]) for n in range(dim))
    ok_bound &= total <= 2 * mu + nu * energy
check("two adaptive calls with memory: cross term is exactly 0 (3 controls)",
      ok_cross)
check("two adaptive calls: purified cost = sum of the one-call costs", ok_add)
check("two adaptive calls: cost <= 2 mu + nu * (total photon number)",
      ok_bound)

# ---------- 6. negative controls: each one must fail ----------
G, D, T = tangent(F(1, 2), F(1, 2), 9)
c, _ = costs(G, T)
mu, nu = line(F(1, 2), F(1, 2))
check("control: certificate is rejected outside R (q=1/2, E=1/2)",
      any(c[n] > mu + nu * n for n in range(2, 9)))

q, E = F(1, 32), F(1, 10)
G, D, T = tangent(q, E, 9)
c, _ = costs(G, T)
mu, nu = line(q, E)
check("control: a line lowered by 1 percent is rejected",
      any(c[n] > F(99, 100) * (mu + nu * n) for n in range(9)))
check("control: a rate raised by 1 percent is not attained",
      qfi(q, [F(3), F(1)]) / 10 < F(101, 100) * value(q, E))
check("control: probe on levels 0,2 with the same energy is strictly worse",
      0 < qfi(q, [F(4), F(0), F(1)]) / 17 < value(q, F(2, 17)))
bad = [row[:] for row in T]
bad[1][2] = D[1][2] / 2                      # breaks T + T^t = dG
check("control: a tampered tangent breaks T + T^t = dG",
      bad[1][2] + bad[2][1] != D[1][2])
# Gauge de_n -> de_n + i*g*e_n is a legal tangent but has <e_n|de_n> != 0.
# Its imaginary part alone gives the cross term g^2 <Psi|Psi> != 0.
G, D, T = tangent(q, E, dim)
g = F(1, 7)
gauge = [[g * F(int(i == j)) for j in range(dim)] for i in range(dim)]
phi = [F(x) for x in (5, 1, 1, 2, 0, 1)]
_, y1, y2 = two_calls(G, gauge, householder([1, 2, 0, 1, -1, 1]), phi, dim, anc)
check("control: without <e_n|de_n> = 0 the cross term is not 0",
      ip(G, y1, y2) == g * g * sum(x * x for x in phi))

print("checks passed: %d" % passed)
print("Region: 0 < exp(-gamma/2) <= 1/32 and 0 < E <= 1/8, any number of uses.")
print("There the PC-90633 rate equals the best one-use value E(1-E)/(e^gamma-1).")
print("RESULT: CHALLENGE CONFIRMED")
