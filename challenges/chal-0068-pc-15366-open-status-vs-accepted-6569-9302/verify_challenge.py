#!/usr/bin/env python3
"""Checks for the [Challenge] on Physics Commons PC-15366.

Python 3 standard library only.  No network, no files, no floating point in
any decision.  Run:  python3 -I -B verify_challenge.py

The challenge says:
  (1) the card says "Open: no solution is known", but two accepted results on
      the same page prove the inequality that the card asks about;
  (2) the card says "every state", but the entropy sum is undefined for some
      states, so the statement needs a domain condition.

What this script proves by exact arithmetic
  A  the accepted m=4 constant always implies the bound asked for in the card;
  B  explicit two-mode Gaussian states reach the accepted constant, once equal
     to the card's bound and once ln 2 above it;
  C  exact stress tests on random Gaussian states;
  D  a normalised pure state whose outcome entropy is (+inf) + (-inf).
What it does NOT prove
  The lower bound for all non-Gaussian states.  That is the theorem of
  accepted results #6569 and #9302.  Section 0 only records public text that
  was read on 2026-12-29; the script cannot confirm web pages offline.
"""
import random
from fractions import Fraction as F
from itertools import combinations

FAILS = []


def check(name, ok):
    print(("PASS  " if ok else "FAIL  ") + name)
    if not ok:
        FAILS.append(name)


def control(name, wrong_claim_holds):
    """A negative control passes only when the wrong claim is rejected."""
    print(("PASS  " if not wrong_claim_holds else "FAIL  ")
          + "[control] rejected: " + name)
    if wrong_claim_holds:
        FAILS.append("control: " + name)


# ---------------------------------------------------------------- 0. record
CARD = {  # fields of PC-15366 as served on 2026-12-29
    "status": "open",
    "page_status_line": "Open: no solution is known.",
    "fields_present": {"statement", "status", "community_solutions",
                       "entry_point", "checked"},
    "asks": "prove or disprove the inequality for all states and all sets of "
            "m >= 4 quadratures with nonsingular C",
}
ACCEPTED = {
    6569: "proves it for finite unit-bin entropy (all finite-energy states)",
    9302: "proves it for every state with defined entropy sum",
}

# ------------------------------------------------- exact numbers a+b*sqrt(2)


class Q2:
    """a + b*sqrt(2) with rational a, b, and an exact sign test."""

    def __init__(self, a, b=0):
        self.a, self.b = F(a), F(b)

    def __add__(self, o):
        o = q2(o)
        return Q2(self.a + o.a, self.b + o.b)
    __radd__ = __add__

    def __neg__(self):
        return Q2(-self.a, -self.b)

    def __sub__(self, o):
        return self + (-q2(o))

    def __mul__(self, o):
        o = q2(o)
        return Q2(self.a * o.a + 2 * self.b * o.b, self.a * o.b + self.b * o.a)
    __rmul__ = __mul__

    def __truediv__(self, o):
        o = q2(o)
        n = o.a * o.a - 2 * o.b * o.b
        return self * Q2(o.a / n, -o.b / n)

    def __eq__(self, o):
        o = q2(o)
        return self.a == o.a and self.b == o.b

    def sign(self):
        a, b = self.a, self.b
        if a >= 0 and b >= 0:
            return int(a > 0 or b > 0)
        if a <= 0 and b <= 0:
            return -1
        d = a * a - 2 * b * b          # opposite signs: compare squares
        return (1 if d > 0 else -1) * (1 if a > 0 else -1)


def q2(x):
    return x if isinstance(x, Q2) else Q2(x)


# -------------------------------------------------------------- matrix tools
def mul(A, B):
    return [[sum((A[i][k] * B[k][j] for k in range(len(B))), 0 * A[0][0])
             for j in range(len(B[0]))] for i in range(len(A))]


def tr(A):
    return [list(r) for r in zip(*A)]


def det(A):
    """Laplace expansion; exact in any commutative ring."""
    if len(A) == 1:
        return A[0][0]
    out = 0 * A[0][0]
    for j, x in enumerate(A[0]):
        t = x * det([r[:j] + r[j + 1:] for r in A[1:]])
        out = out + t if j % 2 == 0 else out - t
    return out


def psd(A):
    """Exact test: a symmetric matrix is PSD iff all principal minors >= 0."""
    n = len(A)
    for r in range(1, n + 1):
        for S in combinations(range(n), r):
            if q2(det([[A[i][j] for j in S] for i in S])).sign() < 0:
                return False
    return True


def skew(b12, b13, b14, b23, b24, b34):
    return [[0, b12, b13, b14], [-b12, 0, b23, b24],
            [-b13, -b23, 0, b34], [-b14, -b24, -b34, 0]]


def terms(B):
    """Signed Pfaffian terms (c1, c2, c3); Pf(B) = c1 + c2 + c3."""
    return (B[0][1] * B[2][3], -B[0][2] * B[1][3], B[0][3] * B[1][2])


def G_card(B):      # exp(bound - 2 ln(pi e)) for the card's bound
    return abs(sum(terms(B)))


def G_accepted(B):  # the same quantity for the accepted exact infimum (#9302)
    c = terms(B)
    return F(sum(map(abs, c)) + abs(sum(c)), 2)


# Convention: B = 2C, B_jk = -i[R_j,R_k].  A Gaussian state with covariance
# Gamma has sum h(R_j) = 2 ln(pi e) + (1/2) ln prod_j (2 Gamma_jj).
print("== 0. Public record used as input (read 2026-12-29, not checked here)")
print("   card status      :", CARD["status"])
print("   page status line :", CARD["page_status_line"])
print("   card asks to     :", CARD["asks"])
for n, t in ACCEPTED.items():
    print("   accepted #%d   : %s" % (n, t))

# ----------------------------------------- A. accepted constant implies card
print("\n== A. The accepted constant implies the bound in the card (m = 4)")
rng = random.Random(15366)
# Degree of det(B)-Pf(B)^2 in each entry is at most 2, so agreement on the
# grid {0,1,2}^6 proves the polynomial identity.
grid_ok = True
for k in range(3 ** 6):
    e = [(k // 3 ** i) % 3 for i in range(6)]
    B = skew(*e)
    if det(B) != sum(terms(B)) ** 2:
        grid_ok = False
check("det B = (c1+c2+c3)^2 as a polynomial identity (729-point grid)",
      grid_ok)
C_unit = [[F(x, 2) for x in r] for r in skew(1, 0, 0, 0, 0, 1)]
check("normalisation: (2 pi e)^4 det C = (pi e)^4 det B, since det(B/2) = "
      "det(B)/16", 16 * det(C_unit) == det(skew(1, 0, 0, 0, 0, 1)) == 1)
# (|c1|+|c2|+|c3|+|s|)/2 >= |s| with s=c1+c2+c3 is the triangle inequality.
# Excess = min(sum of positive parts, sum of negative parts).
ok = True
for _ in range(20000):
    B = skew(*[rng.randint(-9, 9) for _ in range(6)])
    c = terms(B)
    pos, neg = sum(x for x in c if x > 0), sum(-x for x in c if x < 0)
    ok &= G_accepted(B) == max(pos, neg)
    ok &= G_accepted(B) - G_card(B) == min(pos, neg)
check("accepted - card = min(positive part, negative part) >= 0 "
      "(20000 integer matrices)", ok)

# --------------------------------------------- B. explicit Gaussian states
print("\n== B. Explicit two-mode Gaussian states (hard case of the card)")
# Here every pair (j,k) fails to commute, so every grouping leaves nonzero
# commutators inside the groups.  2*Gamma = |B| is a valid covariance iff
# |B| + iB >= 0, i.e. the real matrix [[|B|,-B],[B,|B|]] is PSD.


def valid_state(TwoGamma, B):
    n = len(B)
    M = [[q2(TwoGamma[i][j]) for j in range(n)] + [q2(-B[i][j])
         for j in range(n)] for i in range(n)]
    M += [[q2(B[i][j]) for j in range(n)] + [q2(TwoGamma[i][j])
          for j in range(n)] for i in range(n)]
    return psd(M)


# B1: equal signs.  Terms (1,1,1), Pf = 3.  B B^T = 3 I, so |B| = sqrt(3) I.
B1 = skew(1, 1, 1, 1, -1, 1)
check("B1 has Pfaffian terms (1,1,1) and all six commutators nonzero",
      terms(B1) == (1, 1, 1) and all(B1[i][j] for i, j in
                                     combinations(range(4), 2)))
check("B1 B1^T = 3 I, so |B1| = sqrt(3) I and prod(2 Gamma_jj) = 9",
      mul(B1, tr(B1)) == [[3 * (i == j) for j in range(4)] for i in range(4)])
# |B|+iB >= 0 because (iB)^2 = B B^T = |B|^2 with iB Hermitian.
check("B1: Gaussian value = accepted infimum = card bound (factor 3)",
      G_card(B1) ** 2 == G_accepted(B1) ** 2 == 9)

# B2: mixed signs.  Terms (1,-1,1), Pf = 1.
B2 = skew(1, 1, 1, 1, 1, 1)
S = mul(B2, tr(B2))
# eigenvalues l1,l2 of |B2| satisfy l1 l2 = 1 and l1^2+l2^2 = tr(S)/2 = 6,
# so l1+l2 = 2 sqrt 2 and |B2| = (S + I)/(2 sqrt 2).
r8 = Q2(0, 2)
A2 = [[q2(S[i][j] + (i == j)) / r8 for j in range(4)] for i in range(4)]
check("B2 has Pfaffian terms (1,-1,1) and all six commutators equal to i",
      terms(B2) == (1, -1, 1))
check("|B2| found exactly in Q(sqrt 2): |B2|^2 = B2 B2^T",
      mul(A2, A2) == [[q2(x) for x in r] for r in S])
check("2 Gamma = |B2| satisfies the uncertainty relation (all 255 principal "
      "minors >= 0)", valid_state(A2, B2))
prod2 = Q2(1)
for i in range(4):
    prod2 = prod2 * A2[i][i]
check("B2: prod(2 Gamma_jj) = 4, so the state sits at 2 ln(pi e) + ln 2",
      prod2 == 4)
check("B2: this equals the accepted infimum (factor 2); the card's bound has "
      "factor 1", G_accepted(B2) == 2 and G_card(B2) == 1)
smaller = [[A2[i][j] * F(99, 100) for j in range(4)] for i in range(4)]
control("the same covariance shrunk by 1% is still a quantum state",
        valid_state(smaller, B2))

# ------------------------------------------------ C. random Gaussian states
print("\n== C. Exact stress test on random pure two-mode Gaussian states")
J = [[0, 1, 0, 0], [-1, 0, 0, 0], [0, 0, 0, 1], [0, 0, -1, 0]]


def random_symplectic():
    """Product of transvections v -> v + t (v^T J a) a, exact and rational."""
    M = [[F(i == j) for j in range(4)] for i in range(4)]
    for _ in range(4):
        a = [rng.randint(-2, 2) for _ in range(4)]
        t = F(rng.randint(-3, 3), rng.randint(1, 4))
        Ja = [sum(J[i][k] * a[k] for k in range(4)) for i in range(4)]
        T = [[F(i == j) + t * Ja[i] * a[j] for j in range(4)]
             for i in range(4)]
        M = mul(M, T)
    return M


tested = bad = card_only = wrong_formula = pair_short = 0
symp = True
while tested < 3000:
    U = [[rng.randint(-2, 2) for _ in range(4)] for _ in range(4)]
    B = mul(mul(U, J), tr(U))
    if det(B) == 0:
        continue
    Y = [[F(x) for x in r] for r in U]
    if tested % 3:                      # one third use the plain vacuum
        M = random_symplectic()
        symp &= mul(mul(M, J), tr(M)) == J
        Y = mul(Y, M)
    p = F(1)
    for r in Y:
        p *= sum(x * x for x in r)      # 2 Gamma_jj for the pure state
    tested += 1
    bad += p < G_accepted(B) ** 2
    card_only += p < G_card(B) ** 2
    c = terms(B)
    wrong = (c[0], -c[1], c[2])         # sign of the middle term dropped
    gw = F(sum(map(abs, wrong)) + abs(sum(wrong)), 2)
    wrong_formula += p < gw ** 2
    pair_short += max(map(abs, c)) < G_card(B)
check("all generated matrices are exactly symplectic", symp)
check("no violation of the accepted infimum in %d states" % tested, bad == 0)
check("no violation of the card's bound in %d states" % tested,
      card_only == 0)
print("      (%d of these frames are beyond the pairing argument in the card)"
      % pair_short)
control("the m=4 formula with the sign of B13*B24 dropped (%d violations)"
        % wrong_formula, wrong_formula == 0)
control("a constant 1% above the accepted infimum (state B2 beats it)",
        prod2.a >= (G_accepted(B2) * F(101, 100)) ** 2)

# --------------------------------------------- D. entropy sum not defined
print("\n== D. 'Every state' includes states with an undefined entropy sum")
# Outcome density p of R_1: for k = 1,2,... mass w_k = 1/(Z k^2) spread evenly
#   on the inner shell [2^-k, 2^(1-k)), width 2^-k, height 2^k/(Z k^2), and
#   on the outer shell [2^k, 2^(k+1)), width 2^k,  height 2^-k/(Z k^2).
# psi = sqrt(p) in the R_1 representation is a unit vector, so this is a pure
# state.  Z = 2 sum 1/k^2 lies in (2, 4).
#   inner term of  int p ln p  : w_k (k ln2 - ln(Z k^2)) >= ln2/(8k), k >= 32
#   outer term of -int p ln p  : w_k (k ln2 + ln(Z k^2)) >= ln2/(4k), k >= 1
# Inner step: ln(Z k^2) <= ln(4 k^2) <= (k/2) ln2  iff  16 k^4 <= 2^k.
telescoped = sum(F(1, k * k) for k in range(1, 200)) + F(1, 199)
check("Z is finite: sum 1/k^2 <= partial sum + 1/199 < 2, so 2 < Z < 4",
      telescoped < 2)
check("16 k^4 <= 2^k at k = 32", 16 * 32 ** 4 <= 2 ** 32)
check("induction step: (1+1/k)^4 <= 2 at k = 32, hence for all k >= 32",
      F(33, 32) ** 4 <= 2)
control("the inner estimate already holds at k = 8", 16 * 8 ** 4 <= 2 ** 8)
blocks = all(sum(F(1, k) for k in range(2 ** j + 1, 2 ** (j + 1) + 1))
             >= F(1, 2) for j in range(5, 11))
check("dyadic blocks of sum 1/k are >= 1/2 (each of 2^j terms is >= "
      "2^-(j+1))", blocks)
print("      => int (p ln p)_+ = +inf and int (-p ln p)_+ = +inf, so h(R_1)")
print("         is inf - inf.  This works for any choice of R_1.")
# Control: geometric masses w_k ~ 2^-k give a convergent series sum k 2^-k = 2.
geo = sum(F(k, 2 ** k) for k in range(1, 200))
control("shell masses 2^-k also give a divergent sum",
        geo + F(201, 2 ** 199) > 2)

# ------------------------------------------------------------------ verdict
print("\n== Verdict")
stale = (CARD["status"] == "open" and 9302 in ACCEPTED
         and not ({"settled", "still_open", "status_note", "best_known"}
                  & CARD["fields_present"]))
check("recorded card is 'open' and has no settled / still_open / status_note "
      "/ best_known field", stale)
if FAILS:
    print("RESULT: CHALLENGE NOT CONFIRMED (%d failed)" % len(FAILS))
    raise SystemExit(1)
print("RESULT: CHALLENGE CONFIRMED")
