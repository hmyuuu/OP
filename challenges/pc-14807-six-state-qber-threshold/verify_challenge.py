#!/usr/bin/env python3
"""PC-14807: which QBER does the cited measurement attack on six-state QKD reach?

Standard library only, single thread. Every PASS marked [exact] uses Fractions.
Lines marked [float] are independent cross-checks from explicit state vectors.

Notation. Q = QBER. A = +-1 is Alice's bit, B Bob's bit.
  b2 = (1-2Q)^2                 squared bias of Bob's channel BSC(Q)
  s  = Q(2-3Q)/(1-Q)^2          squared bias of Eve's best guess if A = B
  F  = Q + (1-Q)s               SLD quantum Fisher information of Eve's copy
  f  = 4Q^3 - 12Q^2 + 8Q - 1    and F - b2 = f/(1-Q)
"""
if not __debug__:
    raise SystemExit("run without -O: the checks are assertions")

import math
import random
from fractions import Fraction as Fr

CARD = Fr(1623, 10000)      # upper bound printed on the card
LOWER = Fr(14593, 100000)   # lower bound printed on the card


def f(Q):
    return 4 * Q**3 - 12 * Q**2 + 8 * Q - 1


def params(Q):
    b2 = (1 - 2 * Q) ** 2
    c2 = ((1 - 2 * Q) / (1 - Q)) ** 2      # squared overlap of Eve's A=B states
    s = 1 - c2
    assert s == Q * (2 - 3 * Q) / (1 - Q) ** 2
    return b2, s, Q + (1 - Q) * s


def less_noisy(Q):
    """Exact test: Eve's measured channel is less noisy than BSC(Q)."""
    b2, _, F = params(Q)
    return F >= b2


def phi_low(y, K):
    """Lower bound on ln2 * [1 - h((1+sqrt y)/2)] = sum_k y^k/(2k(2k-1))."""
    return sum(y**k / (2 * k * (2 * k - 1)) for k in range(1, K + 1))


def phi_high(y, K):
    """Upper bound: the partial sum plus a geometric bound on the tail."""
    return phi_low(y, K) + y ** (K + 1) / ((2 * K + 2) * (2 * K + 1) * (1 - y))


def rate_best_guess(Q, x, K=12):
    """Certified lower bound (nats) on I(U;B)-I(U;Z), Z = best measurement.
    U uniform, A = U flipped with probability q, x = (1-2q)^2."""
    b2, s, _ = params(Q)
    return phi_low(x * b2, K) - Q * phi_high(x, K) - (1 - Q) * phi_high(x * s, K)


def rate_any_povm(Q, x, K=12):
    """Same, but valid for EVERY per-copy POVM: I(U;Z) <= F * phi(x)."""
    b2, _, F = params(Q)
    return phi_low(x * b2, K) - F * phi_high(x, K)


def ok(label):
    print("PASS " + label)


def dec(x, n):
    """Truncated decimal string of a non-negative Fraction."""
    k = x.numerator * 10**n // x.denominator
    return "%d.%0*d" % (k // 10**n, n, k % 10**n)


# ---------------------------------------------------------------- 1. threshold
print("1. Threshold of the attack")
for k in range(1, 50):
    Q = Fr(k, 100)
    b2, s, F = params(Q)
    assert (F - b2) * (1 - Q) == f(Q)
ok("[exact] (F-b2)(1-Q) = 4Q^3-12Q^2+8Q-1 at 49 points (degree 3 identity)")
# The three real roots lie in separate intervals, so f>0 on (Q_M, 1/2].
assert f(Fr(0)) < 0 < f(Fr(1, 4)) and f(Fr(1, 2)) > 0
assert f(Fr(1)) < 0 < f(Fr(3))
lo, hi = Fr(0), Fr(1, 4)
for _ in range(60):
    mid = (lo + hi) / 2
    lo, hi = (mid, hi) if f(mid) < 0 else (lo, mid)
assert f(lo) < 0 <= f(hi)
assert dec(lo, 15) == dec(hi, 15)
ok("[exact] one root Q_M in (0,1/2]; Q_M = %s..." % dec(lo, 15))
closed = 1 - 2 / math.sqrt(3) * math.cos(math.acos(-3 * math.sqrt(3) / 8) / 3)
assert abs(closed - float(lo)) < 1e-14
ok("[float] closed form 1-(2/sqrt3)cos(arccos(-3sqrt3/8)/3) agrees")

# --------------------------------------------------- 2. the card's number fails
print("2. At the card's bound the attack leaves key")
assert LOWER < CARD < lo
assert f(CARD) == Fr(-148678633, 250000000000)
assert not less_noisy(CARD)
ok("[exact] f(0.1623) = -148678633/250000000000 < 0")
r = rate_best_guess(CARD, Fr(1, 25)) / Fr(6931471806, 10**10)   # > ln 2
assert r > Fr(9, 10**6)
ok("[exact] best guess, q=2/5: I(U;B)-I(U;Z) > %s bits at Q=0.1623" % dec(r, 9))
for Q, rr in ((CARD, Fr(1, 10)), (Fr(1624, 10**4), Fr(1, 20)),
              (Fr(16243, 10**5), Fr(1, 50))):
    v = rate_any_povm(Q, rr * rr)
    assert v > 0
    ok("[exact] every per-copy POVM, q=%s: positive at Q=%s (> %.1e nats)"
       % ((1 - rr) / 2, dec(Q, 5), float(v)))

# ------------------------------------------------- 3. repaired bound does hold
print("3. The repaired bound")
for Q in (Fr(162435, 10**6), Fr(1625, 10**4), Fr(163, 1000), Fr(1, 6)):
    assert less_noisy(Q)
    b2, s, F = params(Q)
    # concavity of I(A;Z)-I(A;B) in the prior bias t, checked on a grid
    for k in range(100):
        t2 = Fr(k, 100) ** 2
        eve = Q / (1 - t2) + (1 - Q) * s / (1 - s * t2)
        assert eve >= F / (1 - F * t2) >= b2 / (1 - b2 * t2)
ok("[exact] attack removes all one-way key at 0.162435, 0.1625, 0.163, 1/6")

# ------------------------------------------- 4. cross-check from state vectors
print("4. Cross-check from Eve's explicit states")


def eve_states(lam):
    """Unnormalised Eve vectors v[a][b] from Bell weights (Phi+,Phi-,Psi+,Psi-)."""
    r1, r2, r3, r4 = (math.sqrt(x / 2) for x in lam)
    return {(0, 0): (r1, r2, 0, 0), (1, 1): (r1, -r2, 0, 0),
            (0, 1): (0, 0, r3, r4), (1, 0): (0, 0, r3, -r4)}


def table(lam, basis):
    """P(a,b,z) by the Born rule for rank-one effects given as real vectors."""
    v = eve_states(lam)
    return {(a, b, z): sum(x * y for x, y in zip(v[a, b], e)) ** 2
            for a, b in v for z, e in enumerate(basis)}


def mi_noisy(P, q, which):
    """I(U;B) or I(U;Z) in bits, U = A flipped with probability q."""
    J = {}
    for (a, b, z), p in P.items():
        o = b if which == "B" else z
        for u in (0, 1):
            J[u, o] = J.get((u, o), 0) + p * ((1 - q) if u == a else q)
    pu, po = {}, {}
    for (u, o), p in J.items():
        pu[u] = pu.get(u, 0) + p
        po[o] = po.get(o, 0) + p
    return sum(p * math.log2(p / pu[u] / po[o]) for (u, o), p in J.items() if p > 0)


def six(Q):
    return (1 - 1.5 * Q, Q / 2, Q / 2, Q / 2)


h = math.sqrt(0.5)
GUESS = [(h, h, 0, 0), (h, -h, 0, 0), (0, 0, h, h), (0, 0, h, -h)]
P = table(six(0.1623), GUESS)
assert abs(sum(P.values()) - 1) < 1e-12
assert abs(sum(p for (a, b, _), p in P.items() if a != b) - 0.1623) < 1e-12
gap = mi_noisy(P, 0.4, "B") - mi_noisy(P, 0.4, "Z")
assert float(r) <= gap + 1e-12 and abs(gap - float(r)) < 1e-9
ok("[float] Born-rule table at Q=0.1623, q=2/5: gap = %.4e bits" % gap)


def chi2(P):
    out = 0.0
    for z in {k[2] for k in P}:
        p = [sum(P[a, b, z] for b in (0, 1)) for a in (0, 1)]
        if sum(p) > 0:
            out += (p[0] - p[1]) ** 2 / sum(p)
    return out


def random_basis(rng, n):
    """n >= 4 real rank-one effects summing to I (columns of an isometry)."""
    rows = []
    while len(rows) < 4:
        w = [rng.gauss(0, 1) for _ in range(n)]
        for u in rows:
            d = sum(x * y for x, y in zip(u, w))
            w = [x - d * y for x, y in zip(w, u)]
        nn = math.sqrt(sum(x * x for x in w))
        rows.append([x / nn for x in w])
    return [tuple(rows[i][j] for i in range(4)) for j in range(n)]


rng = random.Random(14807)
F = float(params(CARD)[2])
assert abs(chi2(P) - F) < 1e-12
best = max(chi2(table(six(0.1623), random_basis(rng, rng.randint(4, 9))))
           for _ in range(3000))
assert best <= F + 1e-12
ok("[float] best guess attains F=%.6f; 3000 random POVMs stay below (max %.6f)"
   % (F, best))

# ---------------------------------------------------------------- 5. controls
print("5. Controls")


def must_fail(label, claim):
    try:
        assert claim()
    except AssertionError:
        print("REJECTED " + label)
        return
    raise SystemExit("negative control passed: " + label)


must_fail("card claim: attack removes all key at Q=0.1623", lambda: less_noisy(CARD))
must_fail("card digit moved up only to 0.1624", lambda: less_noisy(Fr(1624, 10**4)))
must_fail("positive certificate above Q_M (Q=0.163)",
          lambda: any(rate_best_guess(Fr(163, 1000), Fr(1, n * n)) > 0
                      for n in range(2, 60)))
must_fail("Eve without the A!=B branch still reaches 0.163",
          lambda: (lambda b2, s, F: (1 - Fr(163, 1000)) * s >= b2)(*params(Fr(163, 1000))))
# Same method on BB84 (independent bit and phase errors) gives the known 0.1464...
bb = (1 - math.sqrt(0.5)) / 2
for Q, want in ((bb - 1e-6, False), (bb + 1e-6, True)):
    lam = ((1 - Q) ** 2, Q * (1 - Q), Q * (1 - Q), Q * Q)
    assert (chi2(table(lam, GUESS)) >= (1 - 2 * Q) ** 2) is want
ok("[float] the same test on BB84 switches at (1-1/sqrt2)/2 = %.6f" % bb)
print("ALL CHECKS PASSED")
