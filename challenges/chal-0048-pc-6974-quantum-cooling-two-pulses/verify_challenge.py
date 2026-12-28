#!/usr/bin/env python3
"""Independent verifier for the challenge to PC-6974 (Physics Commons).

Claim. For every N >= 2 and every positive-temperature nearest-neighbour bath,
the interaction written on the card, applied for pi/(2g), does NOT attain the
smallest target excited-state probability to leading order in (bath rate)/g.
A two-pulse protocol inside the card's own rules is strictly better.
(Energies are assumed to increase: E_0 < E_1 < ... < E_{N-1}.)

Python standard library only, one thread. No float enters a check.
  Part A  exact first-order coefficients (Gaussian rationals times pi),
          computed from the Lindblad generator, not from the hand formula.
  Part B  the inequality min f < thermal mean of f, on exact rational baths.
  Part C  full master equation at finite g, exact rational Taylor sums with a
          rigorous tail bound (the parameters of the source's numerics).
  Part D  negative controls: false claims that must be rejected.
Units: hbar = 1; times in 1/g; rates in units of g.
Run: python3 -I -B verify_challenge.py
"""
from fractions import Fraction as F
import random
import sys

CHECKS = [0, 0]


def check(name, ok):
    CHECKS[0] += 1
    CHECKS[1] += bool(ok)
    print(("PASS  " if ok else "FAIL  ") + name)


def control(name, false_claim):
    """A negative control passes when the false claim is rejected."""
    check("control: rejected: " + name, not false_claim)


# --------------------------------------------------------------- pi, certified
def _arctan_inv(n, terms=40):
    s, sign = F(0), 1
    for k in range(terms):
        s += F(sign, (2 * k + 1) * n ** (2 * k + 1))
        sign = -sign
    return s, F(1, (2 * terms + 1) * n ** (2 * terms + 1))


_a, _ea = _arctan_inv(5)
_b, _eb = _arctan_inv(239)
PI_LO = 16 * (_a - _ea) - 4 * (_b + _eb)
PI_HI = 16 * (_a + _ea) - 4 * (_b - _eb)
assert PI_LO < PI_HI and PI_HI - PI_LO < F(1, 10 ** 50)

# ------------------------------------------ sparse matrices, complex rationals
# scalar = (re, im); matrix = {(row, col): scalar}


def smul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def madd(A, B, c=(F(1), F(0))):
    R = dict(A)
    for k, v in B.items():
        w = smul(c, v)
        o = R.get(k, (F(0), F(0)))
        n = (o[0] + w[0], o[1] + w[1])
        if n == (0, 0):
            R.pop(k, None)
        else:
            R[k] = n
    return R


def mmul(A, B):
    rows = {}
    for (i, j), v in B.items():
        rows.setdefault(i, []).append((j, v))
    R = {}
    for (i, k), a in A.items():
        for j, b in rows.get(k, ()):
            w = smul(a, b)
            o = R.get((i, j), (F(0), F(0)))
            R[(i, j)] = (o[0] + w[0], o[1] + w[1])
    return {k: v for k, v in R.items() if v != (0, 0)}


def dag(A):
    return {(j, i): (v[0], -v[1]) for (i, j), v in A.items()}


def trprod(A, B):
    re = im = F(0)
    for (i, j), a in A.items():
        b = B.get((j, i))
        if b is not None:
            w = smul(a, b)
            re += w[0]
            im += w[1]
    return re, im


ONE = (F(1), F(0))
# basis label |target t, auxiliary x>  ->  t*M + x


def card_pulse(N, M):
    """|j,0><->|0,j> and |1,j><->|0,N-1+j>, j=1..N-1, unit coupling."""
    V = {}
    for j in range(1, N):
        for (a, b) in (((j, 0), (0, j)), ((1, j), (0, N - 1 + j))):
            p, q = a[0] * M + a[1], b[0] * M + b[1]
            V[(p, q)] = ONE
            V[(q, p)] = ONE
    return V


def gather_pulse(N, M, k):
    """|j,0><->|k,j+1> for j != k: moves the whole target into level k."""
    V = {}
    for j in range(N):
        if j != k:
            p, q = j * M, k * M + j + 1
            V[(p, q)] = ONE
            V[(q, p)] = ONE
    return V


def admissible(V, N, M):
    """Hermitian, spectrum inside {0,+-1} (V^3=V), no one-subsystem part."""
    if V != dag(V) or mmul(V, mmul(V, V)) != V:
        return False
    ta, tt = {}, {}
    for (p, q), v in V.items():
        (t, x), (s, y) = divmod(p, M), divmod(q, M)
        if x == y:
            ta[(t, s)] = ta.get((t, s), 0) + v[0]
        if t == s:
            tt[(x, y)] = tt.get((x, y), 0) + v[0]
    return not any(ta.values()) and not any(tt.values())


def jumps(N, M, up, dn):
    """List of (rate, operator) for one jump operator per transition."""
    out = []
    for j in range(N - 1):
        for rate, a, b in ((up[j], j + 1, j), (dn[j + 1], j, j + 1)):
            if rate:
                out.append((rate, {(a * M + x, b * M + x): ONE for x in range(M)}))
    return out


def dissipate(rho, J):
    R = {}
    for rate, L in J:
        Ld = dag(L)
        K = mmul(Ld, L)
        R = madd(R, mmul(L, mmul(rho, Ld)), (rate, F(0)))
        R = madd(R, mmul(K, rho), (-rate / 2, F(0)))
        R = madd(R, mmul(rho, K), (-rate / 2, F(0)))
    return R


# ------------------------------------ Part A engine: exact first Dyson term
def spectral(V, D):
    """exp(-i V s) = P0 + Pp e^{-is} + Pm e^{is} when V^3 = V."""
    V2 = mmul(V, V)
    I = {(i, i): ONE for i in range(D)}
    h = (F(1, 2), F(0))
    Pp = madd({k: smul(h, v) for k, v in V2.items()}, V, h)
    Pm = madd({k: smul(h, v) for k, v in V2.items()}, V, (F(-1, 2), F(0)))
    return madd(I, V2, (F(-1), F(0))), Pp, Pm


def conj_series(X, left):
    """left = {power of z: matrix}; returns the series of left X left^dag."""
    out = {}
    for p, A in left.items():
        AX = mmul(A, X)
        for q, B in left.items():
            T = mmul(AX, dag(B))
            if T:
                out[p - q] = madd(out.get(p - q, {}), T)
    return out


IPOW = [(F(1), F(0)), (F(0), F(1)), (F(-1), F(0)), (F(0), F(-1))]


def first_order(V, N, M, J, rho0):
    """(zeroth-order residual, a, b): residual = zeroth + a*pi + b + O(rate^2).

    a*pi+b = int_0^{pi/2} Tr[ E(s) D(rho(s)) ] ds, with rho(s) the noiseless
    state and E(s) the excitation projector pulled back from the final time.
    The full dissipator D (gain and loss) is used."""
    D = N * M
    P0, Pp, Pm = spectral(V, D)
    rho = conj_series(rho0, {0: P0, -1: Pp, 1: Pm})  # z = e^{is}
    Pi = {(p, p): ONE for p in range(M, D)}
    # U(pi/2 - s)^dag = P0 + Pp e^{i(pi/2-s)} + Pm e^{-i(pi/2-s)}
    Ud = {0: P0,
          -1: {k: smul((F(0), F(1)), v) for k, v in Pp.items()},
          1: {k: smul((F(0), F(-1)), v) for k, v in Pm.items()}}
    E = conj_series(Pi, Ud)
    z0 = [F(0), F(0)]
    for p, A in E.items():  # s = 0
        w = trprod(A, rho0)
        z0[0] += w[0]
        z0[1] += w[1]
    a, b = F(0), [F(0), F(0)]
    for q, R in rho.items():
        DR = dissipate(R, J)
        for p, A in E.items():
            c = trprod(A, DR)
            m = p + q
            if m == 0:
                a += c[0] / 2
                assert c[1] == 0
            else:  # int z^m ds = (i^m - 1)/(i m)
                num = (IPOW[m % 4][0] - 1, IPOW[m % 4][1])
                w = smul(smul(c, num), (F(0), F(-1, m)))
                b[0] += w[0]
                b[1] += w[1]
    assert z0[1] == 0 and b[1] == 0
    return z0[0], a, b[0]


def thermal(up, dn):
    w = [F(1)]
    for j in range(len(up) - 1):
        w.append(w[-1] * up[j] / dn[j + 1])
    s = sum(w)
    return [x / s for x in w]


def oscillator(N, nbar, gamma=F(1)):
    """N lowest oscillator levels: up[j]: j->j+1, dn[j]: j->j-1."""
    up = [gamma * nbar * (j + 1) for j in range(N - 1)] + [F(0)]
    dn = [gamma * (nbar + 1) * j for j in range(N)]
    return up, dn


def random_bath(N, rng):
    """Arbitrary positive rates with dn[j+1] > up[j] (finite temperature)."""
    up = [F(rng.randint(1, 40), rng.randint(1, 9)) for _ in range(N - 1)] + [F(0)]
    dn = [F(0)] + [up[j] * (1 + F(rng.randint(1, 30), rng.randint(1, 20)))
                   for j in range(N - 1)]
    return up, dn


def f_formula(up, dn):
    """Hand formula: a pulse started in level j leaves pi*f[j]/16 (times 1/g)."""
    u0 = up[0]
    return [4 * u0] + [3 * u0 + up[j] + (dn[j] if j >= 2 else 0)
                       for j in range(1, len(up))]


def diag_state(p, M):
    return {(t * M, t * M): (x, F(0)) for t, x in enumerate(p) if x}


def pure(k, N):
    return [F(int(t == k)) for t in range(N)]


print("== Part A: exact first-order coefficients from the Lindblad generator ==")
rng = random.Random(6974)
for N in (2, 3, 4, 5):
    M = 2 * N - 1
    V = card_pulse(N, M)
    ok = admissible(V, N, M)
    for k in range(N):
        G = gather_pulse(N, M, k)
        ok = ok and admissible(G, N, M)
        # noiseless gather pulse sends every |j,0> to a state with target k
        P0, Pp, Pm = spectral(G, N * M)
        U = madd(madd(P0, Pp, (F(0), F(-1))), Pm, (F(0), F(1)))  # s = pi/2
        for j in range(N):
            ok = ok and all(r // M == k for (r, c) in U if c == j * M)
    # noiseless card pulse sends EVERY target operator |i><j| (x) |0><0| to a
    # state with no excitation: all errors of the first pulse are cleaned up
    P0, Pp, Pm = spectral(V, N * M)
    U = madd(madd(P0, Pp, (F(0), F(-1))), Pm, (F(0), F(1)))
    ok = ok and all(r // M == 0 for (r, c) in U if c % M == 0)
    check(f"N={N}: both pulses obey the cap g, have no local part, act as stated", ok)

    baths = [oscillator(N, F(1, 2))] + [random_bath(N, rng) for _ in range(2)]
    ok1 = ok2 = True
    for up, dn in baths:
        J, f = jumps(N, M, up, dn), f_formula(up, dn)
        for k in range(N):
            z, a, b = first_order(V, N, M, J, diag_state(pure(k, N), M))
            ok1 = ok1 and (z, a, b) == (0, f[k] / 16, 0)
        p = thermal(up, dn)
        z, a, b = first_order(V, N, M, J, diag_state(p, M))
        ok2 = ok2 and (z, a, b) == (0, sum(x * y for x, y in zip(p, f)) / 16, 0)
    check(f"N={N}: pulse started in level j leaves exactly pi*f_j/(16 g), 3 baths", ok1)
    check(f"N={N}: the card's protocol leaves exactly pi*<f>_thermal/(16 g), 3 baths", ok2)

# published qubit value, source Eq. (2): (pi*gamma/4g) P_T (1-P_T/4)/(1-2P_T)
ok = True
for nbar in (F(1, 10), F(1, 2), F(3)):
    up, dn = oscillator(2, nbar)
    p = thermal(up, dn)
    ok = ok and sum(x * y for x, y in zip(p, f_formula(up, dn))) / 16 == \
        p[1] * (1 - p[1] / 4) / (1 - 2 * p[1]) / 4
check("N=2: the card's protocol reproduces the source's Eq. (2)", ok)

# oscillator with its single collective jump operators a, a^dagger
ok = True
for N in (3, 4):
    M = 2 * N - 1
    # a and a^dagger add only cross terms between the shifted members of one
    # two-state orbit; the pulled-back projector E has no such matrix element.
    V = card_pulse(N, M)
    P0, Pp, Pm = spectral(V, N * M)
    Pi = {(p, p): ONE for p in range(M, N * M)}
    Ud = {0: P0, -1: {k: smul((F(0), F(1)), v) for k, v in Pp.items()},
          1: {k: smul((F(0), F(-1)), v) for k, v in Pm.items()}}
    E = conj_series(Pi, Ud)
    for j in range(N):
        orbit = {j * M} | {q for (p, q) in V if p == j * M}
        for s in (1, -1):
            img = [q + s * M for q in orbit if 0 <= q + s * M < N * M]
            for x in img:
                for y in img:
                    if x != y:
                        ok = ok and all((x, y) not in A for A in E.values())
check("N=3,4: collective oscillator jumps give the same coefficients", ok)

print("\n== Part B: min_j f_j < thermal mean of f, for every bath tried ==")
bad = 0
for N in range(2, 9):
    for _ in range(3000):
        up, dn = random_bath(N, rng)
        f, p = f_formula(up, dn), thermal(up, dn)
        bad += not min(f) < sum(x * y for x, y in zip(p, f))
check("21000 random finite-temperature baths, N=2..8: strict gain every time", bad == 0)
# near-degenerate stress: rates chosen as close as possible to f = constant
ok = True
for N in range(3, 9):
    for e in (F(1, 10), F(1, 10 ** 6), F(1, 10 ** 12)):
        up = [F(1)] * (N - 1) + [F(0)]
        dn = [F(0)] + [1 + e] * (N - 1)
        f, p = f_formula(up, dn), thermal(up, dn)
        ok = ok and min(f) < sum(x * y for x, y in zip(p, f))
check("equal upward rates, temperature up to 10^12 level spacings: still strict", ok)
ok = True
for N in range(3, 13):
    for nbar in (F(1, 1000), F(1, 10), F(1, 2), F(1), F(10), F(1000)):
        up, dn = oscillator(N, nbar)
        f, p = f_formula(up, dn), thermal(up, dn)
        ok = ok and f[0] == min(f) and f[0] < sum(x * y for x, y in zip(p, f))
check("oscillator, N=3..12: running the card's own pulse twice already wins", ok)


print("\n== Part C: full master equation at finite g, certified ==")


def evolve(V, N, M, J, rho, t, terms):
    """Sum_{n<terms} t^n L^n rho/n!, L = -i[V,.]+D, exact. Returns state, tail.

    Trace-norm tail bound with ||L|| <= 2||V|| + 2 max(exit rate)."""
    lam = 2 + 2 * max(sum(r for r, L in J if (p, p) in mmul(dag(L), L))
                      for p in range(N * M))
    acc, cur, c = dict(rho), dict(rho), F(1)
    for n in range(1, terms):
        nxt = madd(mmul(V, cur), mmul(cur, V), (F(-1), F(0)))
        nxt = {k: smul((F(0), F(-1)), v) for k, v in nxt.items()}
        cur = madd(nxt, dissipate(cur, J))
        c = c * t / n
        acc = madd(acc, cur, (c, F(0)))
    x = lam * t
    tail = F(1)
    for n in range(1, terms + 1):
        tail = tail * x / n
    assert x < terms
    return acc, tail / (1 - x / (terms + 1)), lam


def excited(rho, M):
    return sum(v[0] for (p, q), v in rho.items() if p == q and p >= M)


def refresh(rho, M):
    """Discard the auxiliary and take a fresh pure one."""
    R = {}
    for (p, q), v in rho.items():
        if p % M == q % M:
            k = (p // M * M, q // M * M)
            o = R.get(k, (F(0), F(0)))
            R[k] = (o[0] + v[0], o[1] + v[1])
    return R


T = F(157079632679489661923132169163975144, 10 ** 35)  # pi/2 to 35 digits
assert abs(T - PI_LO / 2) < F(1, 10 ** 34)
TERMS = 26


def show(x):
    return f"{float(x):.9f}"


def run(N, eps, nbar, k, card_twice):
    """Certified intervals for the one-pulse and two-pulse residuals."""
    M = 2 * N - 1
    up, dn = oscillator(N, nbar, eps)
    J = jumps(N, M, up, dn)
    rho0 = diag_state(thermal(up, dn), M)
    V = card_pulse(N, M)
    one, e1, lam = evolve(V, N, M, J, rho0, T, TERMS)
    dt = lam * F(1, 10 ** 34) + e1
    r1 = excited(one, M)
    if card_twice:
        mid = one
    else:
        mid, e, _ = evolve(gather_pulse(N, M, k), N, M, J, rho0, T, TERMS)
        dt = max(dt, lam * F(1, 10 ** 34) + e)
    fresh = refresh(mid, M)
    two, e2, _ = evolve(V, N, M, J, fresh, T, TERMS)
    # error of the first stage passes through a map of norm <= 1 + e2
    err2 = dt * (1 + e2) + (lam * F(1, 10 ** 34) + e2) * (1 + dt)
    return (r1 - dt, r1 + dt), (excited(two, M) - err2, excited(two, M) + err2)


rows = []
for N, k, twice in ((2, 1, False), (3, 0, True), (4, 0, True)):
    for eps in (F(1, 100), F(1, 1000)):
        a, b = run(N, eps, F(1, 2), k, twice)
        rows.append((N, k, eps, a, b))
        what = "card pulse twice" if twice else "fill level 1, then card pulse"
        print(f"      N={N} gamma/g={float(eps):g} nbar=0.5: one pulse {show(a[0])}, "
              f"two pulses {show(b[1])}  [{what}]")
        check(f"N={N}, gamma/g={float(eps):g}: certified strict gain "
              f"(error < 1e-9)", b[1] < a[0] and a[1] - a[0] < F(1, 10 ** 9)
              and b[1] - b[0] < F(1, 10 ** 9))

# finite-g values agree with the first-order law within the proved remainder
ok = True
for N, k, eps, a, b in rows:
    up, dn = oscillator(N, F(1, 2), eps)
    f, p = f_formula(up, dn), thermal(up, dn)
    R = max(u + d for u, d in zip(up, dn))
    c1, c2 = sum(x * y for x, y in zip(p, f)) / 16, f[k] / 16
    rem1 = (PI_HI * R) ** 2 / 2      # (2R * pi/2)^2/2
    rem2 = (2 * PI_HI * R) ** 2 / 2  # (2R * pi)^2/2
    ok = ok and abs(a[0] - c1 * PI_LO) < rem1 and abs(b[0] - c2 * PI_LO) < rem2
check("finite-g values obey |residual - first order| <= (2R t)^2/2", ok)
ok = True
for N in range(2, 7):
    for _ in range(300):
        up, dn = random_bath(N, rng)
        f, p = f_formula(up, dn), thermal(up, dn)
        R = max(u + d for u, d in zip(up, dn))
        delta = sum(x * y for x, y in zip(p, f)) - min(f)
        g = 40 * PI_HI * R ** 2 / delta
        low1 = PI_LO * (min(f) + delta) / (16 * g) - (PI_HI * R / g) ** 2 / 2
        high2 = PI_LO * min(f) / (16 * g) + 2 * (PI_HI * R / g) ** 2
        # equality at the threshold, up to the width of the pi bracket
        ok = ok and abs(low1 - high2) < F(1, 10 ** 40) * (1 + R)
check("the proof's threshold g = 40*pi*R^2/Delta is where the two bounds meet", ok)


def no_reset(N, eps, nbar):
    """Card pulse on (target,A1), then on (target,A2); one big pure auxiliary,
    no operation on it at any time. Auxiliary index = x1*m + x2."""
    m = 2 * N - 1
    M = m * m
    up, dn = oscillator(N, nbar, eps)
    J = jumps(N, M, up, dn)
    v = card_pulse(N, m)
    V1, V2 = {}, {}
    for (p, q), w in v.items():
        (t, x), (s, y) = divmod(p, m), divmod(q, m)
        for o in range(m):
            V1[(t * M + x * m + o, s * M + y * m + o)] = w
            V2[(t * M + o * m + x, s * M + o * m + y)] = w
    good = admissible(V1, N, M) and admissible(V2, N, M)
    rho = diag_state(thermal(up, dn), M)
    rho, _, _ = evolve(V1, N, M, J, rho, T, TERMS)
    rho, _, _ = evolve(V2, N, M, J, rho, T, TERMS)
    return good, excited(rho, M)


good, val = no_reset(3, F(1, 100), F(1, 2))
row = next(r for r in rows if r[0] == 3 and r[2] == F(1, 100))
check("N=3: the same gain with a 25-level auxiliary and no reset",
      good and row[4][0] <= val <= row[4][1])

print("\n== Part D: negative controls (false claims must be rejected) ==")


def gain(up, dn, k):
    f, p = f_formula(up, dn), thermal(up, dn)
    return f[k] < sum(x * y for x, y in zip(p, f))


control("for a qubit, repeating the card's own pulse is enough",
        gain(*oscillator(2, F(1, 2)), 0))
control("for the 3-level oscillator, filling level 1 first is enough",
        gain(*oscillator(3, F(1, 2)), 1))
control("the gain survives for N=3 with degenerate excited levels, u0=u1=d2",
        any(gain([F(1), F(1), F(0)], [F(0), F(2), F(1)], k) for k in range(3)))
control("the gain survives at zero temperature",
        any(gain([F(0)] * 3, [F(0), F(1), F(2)], k) for k in range(3)))
N, M = 3, 5
V = card_pulse(N, M)
control("a pulse of twice the strength obeys the cap",
        admissible({k: (2 * v[0], F(0)) for k, v in V.items()}, N, M))
first_set = {}
for j in range(1, N):
    first_set[(j * M, j)] = first_set[(j, j * M)] = ONE
jump3 = jumps(N, M, *oscillator(3, F(1, 2)))
start1 = diag_state(pure(1, 3), M)
control("the card's second set of couplings makes no difference",
        first_order(first_set, N, M, jump3, start1) ==
        first_order(V, N, M, jump3, start1))
up, dn = oscillator(3, F(1, 2), F(1, 100))
J = jumps(N, M, up, dn)
rho0 = diag_state(thermal(up, dn), M)
one, _, _ = evolve(V, N, M, J, rho0, T, TERMS)
reused, _, _ = evolve(V, N, M, J, one, T, TERMS)
control("the second pulse works on the used auxiliary", excited(reused, M) < excited(one, M))
half, _, _ = evolve(V, N, M, J, refresh(one, M), T / 2, TERMS)
full, _, _ = evolve(V, N, M, J, refresh(one, M), T, TERMS)
control("a second pulse of half the length is as good", excited(half, M) <= excited(full, M))
control("the two-pulse residual at N=3, gamma/g=0.01 is below 0.0035",
        row[4][0] < F(35, 10000))

print(f"\n{CHECKS[1]}/{CHECKS[0]} checks passed")
if CHECKS[0] != CHECKS[1]:
    print("RESULT: NOT CONFIRMED")
    sys.exit(1)
print("RESULT: CHALLENGE CONFIRMED")
