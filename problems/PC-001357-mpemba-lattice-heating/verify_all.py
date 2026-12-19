#!/usr/bin/env python3
"""PC-1357. Run with python3 -B -S verify_all.py. No network or data files."""
import sys
from fractions import Fraction as F
from math import comb
from random import Random

if sys.flags.optimize:
    raise SystemExit("Run without -O or -OO")


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def negative(label, test, expected):
    try:
        test()
    except ValueError as exc:
        if str(exc) != expected:
            raise
        print("Negative control rejected:", label)
        return
    raise ValueError("Negative control passed incorrectly: " + label)


G, B, D, U = 294912, 64, 5, 64
Z1, Z2, ZB = F(4096), F(32), F(3, 2)
MIN_N = 1024
HALF = F(1, 2)
ETA = F(7, 10**9)
SCALE = 10**19
STATES = [(0, 0), (0, 1), (1, 0), (1, 1)]


def probability(odds):
    return odds / (1 + odds)


def activity(z):
    return G * z**(-D) * (1 + B * z**(-1-U)) / (1 + B/z)


def px(z, k, y):
    return probability(G * z**(-D-4+2*k-U*y))


def py(z, x):
    return probability(B * z**(-1-U*x))


def weights(z, k):
    return [G**x * B**y * z**(-D*x-y-U*x*y-(4-k if x else k))
            for x, y in STATES]


def kernel(z, k, ever=False):
    # One uniformly chosen coordinate is refreshed. The upper process
    # keeps a permanent hit flag by making all x=1 states absorbing.
    rows = []
    for i, (x, y) in enumerate(STATES):
        row = [F(0)] * 4
        if ever and x:
            row[i] = F(1)
        else:
            p, q = px(z, k, y), py(z, x)
            row[y] += (1-p)/2
            row[2+y] += p/2
            row[2*x] += (1-q)/2
            row[2*x+1] += q/2
        check(sum(row) == 1 and min(row) >= 0, "invalid kernel")
        rows.append(row)
    return rows


def balance(w, mat):
    for i in range(4):
        for j in range(4):
            check(w[i]*mat[i][j] == w[j]*mat[j][i], "detailed balance")


def static_checks():
    check(activity(F(8)) > 1 > activity(F(9)), "coexistence bracket")
    check(probability(activity(ZB)*ZB**(-4)) > F(99,100), "hot equilibrium")
    check(py(Z1, 0) == F(1,65) and py(Z2, 0) == F(2,3)
          and 1-py(ZB, 0) == F(3,131), "gate odds")
    check(px(ZB, 0, 0) > F(9998,10000) and px(ZB, 4, 1) < F(2,10**6),
          "conversion probabilities")
    r = F(3, 8)
    contour = r**4 * (4-3*r)/(6*(1-r)**2)
    check(contour < F(1, 40), "Peierls sum")
    check((D-1)*(1-2*contour) > F(38, 10), "latent heat")
    print("Coexistence 8 < exp(beta*) < 9. Contour sum =", contour,
          "and latent heat > 3.8")
    for z in (Z1, Z2, ZB):
        for k in range(5):
            w = weights(z, k)
            check(sum(w[2:])/sum(w[:2]) == activity(z)*z**(2*k-4),
                  "marginalization")
            balance(w, kernel(z, k))
            check(px(z, k, 1) < px(z, k, 0) and py(z, 1) < py(z, 0),
                  "local order")
            if k:
                for y in (0, 1):
                    check(px(z, k-1, y) < px(z, k, y), "neighbor order")
    for k in range(5):
        check(activity(Z1)*Z1**(2*k-4) < activity(Z2)*Z2**(2*k-4),
              "joint-refresh control")
    print("15 reversible kernels checked. Joint-refresh control orders cold below warm.")
    negative("using 3 neighbors in the 2-neighbor environment",
             lambda: balance(weights(ZB, 2), kernel(ZB, 3)), "detailed balance")
    # exp(1/2) < 2. Use the worst tilted initial activity and N >= 9.
    a = 2*activity(Z2)
    check(activity(Z1) < activity(Z2) and a < F(6, 1000), "initial activity")
    check(a/(Z2**4*(1-16*a)) + a**9 < ETA, "cluster estimate")
    print("Tilted initial high-site probability < 7e-9")


def matmul(A, C):
    return [[sum(a*b for a, b in zip(row, col)) for col in zip(*C)]
            for row in A]


def lower_step(k, ever):
    # exp(-1/50) sum_{j>=0} (1/50)^j K^j/j! for time 0.01.
    K = kernel(ZB, k, ever)
    P = [[F(i == j) for j in range(4)] for i in range(4)]
    A = [row[:] for row in P]
    coef = e = F(1)
    for j in range(1, 12):
        coef /= 50*j
        e += (-1)**j * coef
        P = matmul(P, K)
        for i in range(4):
            for l in range(4):
                A[i][l] += coef*P[i][l]
    check(e > 0, "Taylor sign")
    M = [[int(x*e*SCALE) for x in row] for row in A]
    for row in M:
        check(min(row) >= 0 and SCALE-5 <= sum(row) <= SCALE, "step mass")
    return list(zip(*M))


def trajectory(M, gate, steps):
    v = [int(SCALE*(1-gate)), int(SCALE*gate), 0, 0]
    out = []
    for j in range(steps+1):
        check(min(v) >= 0 and 0 <= SCALE-sum(v) <= 2+9*j, "rounding budget")
        # Lower bound for Pr(X=1), upper bounds for Pr(X=1), Pr(Y=1).
        out.append((F(v[2]+v[3], SCALE), 1-F(v[0]+v[1], SCALE),
                    1-F(v[0]+v[2], SCALE)))
        v = [(v[0]*a+v[1]*b+v[2]*c+v[3]*d)//SCALE for a,b,c,d in M]
    return out


def exp_minus_upper(x):
    # All terms are nonnegative. Round down the argument and every
    # term of exp(x) before reciprocation, saturating x at 40.
    check(x >= 0, "negative exponent input")
    r = min(40*SCALE, int(x*SCALE))
    term = total = SCALE
    for j in range(1, 81):
        term = (term*r)//(SCALE*j)
        total += term
    return F((SCALE*SCALE+total-1)//total, SCALE)


def late(p, threshold=HALF):
    return exp_minus_upper(2*MIN_N*max(F(0), p-threshold)**2)


def early(p, threshold=HALF):
    d = min(F(1, 8), max(F(0), threshold-p-ETA))
    return exp_minus_upper(2*MIN_N*d*d)


def bracket(name, lo, hi, a, b, upper_ppm, lower_ppm):
    # Exponential localization and positive slope in the whole window.
    check(hi[a][1]+ETA < HALF < lo[b][0], "passage bracket")
    check(hi[a][1]+ETA < F(upper_ppm, 10**6)
          and lo[b][0] > F(lower_ppm, 10**6), "printed enclosures")
    p, d = px(ZB, 0, 0), px(ZB, 0, 0)-px(ZB, 0, 1)
    q, f = py(ZB, 0), py(ZB, 0)-py(ZB, 1)
    top = hi[b][1]+ETA
    check(p-d*q-(1-d*f)*top > 0, "lower-chain derivative")
    gate = max(lo[a][2], q-f*lo[a][0])
    slope = p-d*gate-top
    check(slope > F(38, 10000), "slope bound")
    print(f"{name} limit in ({a/100:.2f}, {b/100:.2f}): "
          f"ever upper(a)+eta ~ {float(hi[a][1]+ETA):.9f}, "
          f"endpoint lower(b) ~ {float(lo[b][0]):.9f}, slope > 0.0038")


def bounds():
    low, high = lower_step(0, False), lower_step(4, True)
    c = trajectory(low, py(Z1, 0), 8600)
    w = trajectory(high, py(Z2, 0), 8600)
    cplus = trajectory(high, py(Z1, 0), 229)
    wminus = trajectory(low, py(Z2, 0), 4492)
    reset = trajectory(low, F(1), 10000)
    bracket("Cold", c, cplus, 227, 229, 499928, 500145)
    bracket("Warm", wminus, w, 4474, 4492, 499914, 500067)
    check(F(4474, 229) > F(1953, 100), "limiting ratio")
    print("Limiting warm/cold time ratio > 19.53")
    def separation(l, u):
        check(l > F(562,1000) and u < F(435,1000), "separation")
    separation(c[1300][0], w[3400][1])
    negative("assigning warm gate occupancy to both preparations",
             lambda: separation(wminus[1300][0], w[3400][1]), "separation")
    pair = late(c[1300][0]) + early(w[3400][1])
    check(pair < F(483, 10**6), "pair error")
    print("N >= 1024, failure of cold <= 13 and warm > 34: upper bound ~",
          f"{float(pair):.9f}")
    times = [2, 18, 35, 49, 60, 68, 74, 79, 83, 86]
    cuts = [250, 407, 514, 592, 645, 681, 704, 722, 736, 746, 750]
    check(len(cuts) == len(times)+1 and cuts[0] == 250 and cuts[-1] == 750,
          "coverage")
    error = F(0)
    for t,a,b in zip(times, cuts, cuts[1:]):
        check(a < b, "ordered intervals")
        error += late(c[t*100][0], F(b,1000)) + early(w[t*100][1], F(a,1000))
    check(error < F(9572,10**6), "simultaneous error")
    print("N >= 1024, simultaneous failure on [0.25, 0.75]: upper bound ~",
          f"{float(error):.9f}")
    q = late(reset[10000][0])
    check(reset[10000][0] > F(68,100) and q < F(1,10**15), "restart")
    uc = sum(late(c[j][0]) for j in range(0,3000,10))/10
    uc += 100*late(c[3000][0])/(1-q)
    lw = sum(1-early(w[j][1]) for j in range(10,4501,10))/10
    check(uc < 5 and lw > F(413,10), "mean times")
    print("N >= 1024, upper bound on cold mean ~", f"{float(uc):.8f}",
          "and lower bound on warm mean ~", f"{float(lw):.8f}")


def family_check():
    # A finite example from the shrinking-temperature-interval family.
    m = 20
    kappa = F(1, 4**m)
    q = 1/(1+kappa)
    leak = F(2**(3*m), 8**(m*m))
    err = F(8**4, 2**(3*m)) + (8**4*(1+2**m)+1)*leak
    r = F(1+2**m, 2**m)*(1+leak)/(1+2**(m//2))
    a = 2*r
    check(16*a < 1 and a/(8**4*(1-16*a)) + a**9 < F(1,10**6),
          "family initial sites")
    ca = (1-F(1,2**(3*m)))*(1-exp_minus_upper(m*(1+q)))/(1+q) - m*err
    wb = F(1,3) + F(1,2**(m//2)) + err/(2*kappa) + F(1,10**6)
    check(ca-HALF > F(15,100)*kappa and wb < F(35,100), "family margin")
    error = 2*exp_minus_upper(2*10**27*(F(15,100)*kappa)**2)
    check(error < F(1,10**14), "family error")
    print("m = 20, N >= 10^27: cold <= 20 and warm > 2^39 except with probability < 1e-14")


def design_check():
    p = F(sum(comb(64, i) for i in range(40,65)), 2**64)
    check(p < F(3,100), "prospective sign test")
    print(f"Proposed lab test only, null tail for >= 40/64: {float(p):.9f}")


def neighbors(L):
    return [((i//L)*L+(i+1)%L, (i//L)*L+(i-1)%L,
             (i+L)%(L*L), (i-L)%(L*L)) for i in range(L*L)]


def odds_pair(p):
    return p.numerator, p.denominator


def initialize(rng, adj, z):
    # Rejection sampling of X from its noninteracting marginal proposal.
    n = len(adj)
    r = probability(activity(z))
    num, den = odds_pair(r)
    tries = 0
    while True:
        tries += 1
        x = [int(rng.randrange(den) < num) for _ in range(n)]
        perimeter = sum(1-x[j] for i in range(n) if x[i] for j in adj[i])
        if rng.randrange(int(z)**perimeter) == 0:
            break
    y = []
    for bit in x:
        a,b = odds_pair(py(z, bit))
        y.append(int(rng.randrange(b) < a))
    return x, y, tries


def trial(rng, adj, z, px_tab, py_tab):
    x, y, tries = initialize(rng, adj, z)
    n = len(adj)
    count = start = sum(x)
    blocked = sum(y)
    steps = 0
    draw = rng.randrange
    while 2*count < n:
        steps += 1
        i = draw(2*n)
        if i < n:
            a,b,c,d = adj[i]
            u,v = px_tab[y[i]][x[a]+x[b]+x[c]+x[d]]
            new = int(draw(v) < u)
            count += new-x[i]
            x[i] = new
        else:
            i -= n
            u,v = py_tab[x[i]]
            y[i] = int(draw(v) < u)
    check(sum(x) == count and (steps == 0 or count == n//2), "hit accounting")
    time = rng.gammavariate(steps, 1.0/(2*n)) if steps else 0.0
    return time, steps, start, blocked, tries


def experiment():
    L, trials, seed = 32, 128, 1357
    adj = neighbors(L)
    check(all(len(set(row)) == 4 and all(i in adj[j] for j in row)
              for i,row in enumerate(adj)), "periodic lattice")
    rng = Random(seed)
    xtab = [[odds_pair(px(ZB, k, y)) for k in range(5)] for y in (0,1)]
    ytab = [odds_pair(py(ZB, x)) for x in (0,1)]
    print(f"Numerical experiment only: L={L}, pairs={trials}, seed={seed}.")
    samples = []
    for name,z in (("Cold", Z1), ("Warm", Z2)):
        data = [trial(rng, adj, z, xtab, ytab) for _ in range(trials)]
        times, steps, initial, gate, tries = zip(*data)
        samples.append(times)
        s = sorted(times)
        quantiles = [s[(trials*p+99)//100-1] for p in (5,50,95)]
        print(f"{name}: total initial high sites {sum(initial)}, "
              f"mean initial gate occupancy {sum(gate)/(trials*L*L):.6f}, "
              f"proposals {sum(tries)}, attempted updates {sum(steps)}")
        print("  mean %.6f, nearest-rank p05/p50/p95 %.6f %.6f %.6f"
              % (sum(times)/trials, *quantiles))
        print("  empirical counts by t=2,5,13,34,45,50:",
              *(sum(v <= t for v in times) for t in (2,5,13,34,45,50)))
    pairs = list(zip(*samples))
    print("Cold first:", sum(a < b for a,b in pairs), "of", trials,
          "| cold <= 13 and warm > 34:", sum(a <= 13 and b > 34 for a,b in pairs))


if __name__ == "__main__":
    static_checks()
    bounds()
    family_check()
    design_check()
    print("All certificate inequalities passed (rational arithmetic).")
    experiment()
