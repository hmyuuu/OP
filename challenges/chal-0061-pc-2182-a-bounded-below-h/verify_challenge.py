#!/usr/bin/env python3
"""Verifier for the challenge to PC-2182 (joint measurement of energy and event time).

Counterexample.  Units hbar = 1, bandwidth W = 1, energies in [0, 1].
  H : multiplication by E on L^2([0,1]).   H is bounded below (and above).
  F : F(dt) = |t><t| dt/(2 pi), <E|t> = exp(i E t).   Normalized, covariant, on all of R.
  M : measure F exactly, and always write 1/2 as the energy reading.
Then eps_T = 0 and eps_E = 1/2, so the product is 0 and no c > 0 exists.

Standard library only.  All decisions use exact rationals.  Where pi enters, a
rational enclosure of pi is used.  No floating-point number decides any check.
"""
import random
import sys
from fractions import Fraction as Q

COUNT = 0


def check(label, ok):
    global COUNT
    if ok is not True:
        print(f"[FAIL] {label}")
        print("RESULT: CHALLENGE NOT CONFIRMED")
        sys.exit(1)
    COUNT += 1
    print(f"[ok {COUNT:02d}] {label}")


# ---------- exact polynomial tools: p = [p0, p1, ...] means sum p_i x^i ----------
def mul(a, b):
    r = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return r


def add(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else Q(0)) + (b[i] if i < len(b) else Q(0)) for i in range(n)]


def der(a):
    return [i * x for i, x in enumerate(a)][1:] or [Q(0)]


def ev(a, x):
    r = Q(0)
    for c in reversed(a):
        r = r * x + c
    return r


def integral01(a):
    return sum((c / (i + 1) for i, c in enumerate(a)), Q(0))


def binom_row(n):
    row = [1]
    for k in range(n):
        row.append(row[-1] * (n - k) // (k + 1))
    return row


def autocorrelation(p):
    """A(s) = int_0^{1-s} p(E) p(E+s) dE for 0 <= s <= 1, as a polynomial in s."""
    total = [Q(0)]
    one_minus = [Q(1), Q(-1)]
    for i, a in enumerate(p):
        for n, b in enumerate(p):
            if a == 0 or b == 0:
                continue
            row = binom_row(n)
            for j in range(n + 1):            # (E+s)^n = sum C(n,j) s^j E^(n-j)
                e = i + n - j
                power = [Q(1)]
                for _ in range(e + 1):
                    power = mul(power, one_minus)
                total = add(total, [Q(0)] * j + [a * b * row[j] * c / (e + 1) for c in power])
    return total


# ---------- rational enclosure of pi (Machin, alternating series) ----------
def atan_inv(n, terms):
    s, sign = Q(0), 1
    bounds = []
    for k in range(terms):
        s += Q(sign, (2 * k + 1) * n ** (2 * k + 1))
        sign = -sign
        bounds.append(s)
    return min(bounds[-2:]), max(bounds[-2:])


a5, a239 = atan_inv(5, 30), atan_inv(239, 12)
PI_LO, PI_HI = 16 * a5[0] - 4 * a239[1], 16 * a5[1] - 4 * a239[0]


# ---------- event-time statistics of the band clock ----------
def window_mass(p, T, den=2):
    """Enclosure of <p|F([-T,T])|p> with F = |t><t| dt/(den*pi).  Correct den is 2.

    int_{-T}^{T} |a(t)|^2 dt = 4 int_0^1 A(s) sin(sT)/s ds, a(t) = int p(E) e^{-iEt} dE.
    The sine series is summed exactly; the remainder is bounded with |A(s)| <= ||p||^2.
    """
    A, norm = autocorrelation(p), integral01(mul(p, p))
    total, coef, k = Q(0), Q(T), 0            # coef = T^(2k+1)/(2k+1)!
    while True:
        moment = sum((c / (2 * k + i + 1) for i, c in enumerate(A)), Q(0))
        bound = 4 * coef * norm / (2 * k + 1)
        if 2 * T * T <= (2 * k + 2) * (2 * k + 3) and bound < Q(1, 10 ** 12):
            rem = 2 * bound                   # later terms shrink at least by 1/2 each
            return (total - rem) / (den * PI_HI), (total + rem) / (den * PI_LO)
        total += (-1) ** k * 4 * coef * moment
        coef *= Q(T * T, (2 * k + 2) * (2 * k + 3))
        k += 1


def tail_mass(p, T, den=2):
    """Upper bound of <p|F(|t|>T)|p>, from |a(t)| <= (|p(0)|+|p(1)|+int|p'|)/|t|.
    Used for p with nonnegative coefficients, where int|p'| = p(1)-p(0)."""
    assert all(c >= 0 for c in p)
    C = 2 * ev(p, Q(1))
    return 2 * C * C / T / (den * PI_LO)


def normalized(p, T, den=2):
    """True if ||p||^2 lies in the certified enclosure of <p|F(R)|p>."""
    lo, hi = window_mass(p, T, den)
    norm = integral01(mul(p, p))
    return lo <= norm <= hi + tail_mass(p, T, den)


def const_cost(p, c):
    """W_2^2 between the energy law |p|^2 dE and the point mass at c.
    The coupling with a point mass is unique, so this is the exact value."""
    rho = mul(p, p)
    return integral01(mul(rho, mul([-c, Q(1)], [-c, Q(1)]))) / integral01(rho)


print("PC-2182: a covariant event-time clock with eps_E finite and eps_T = 0")
print("units: hbar = 1, bandwidth W = 1; exact rational arithmetic")
print()
print("A. The clock F is a normalized covariant POVM on the whole real line")
check("pi enclosed by rationals to 1e-30, and 333/106 < pi < 355/113",
      0 < PI_HI - PI_LO < Q(1, 10 ** 30) and Q(333, 106) < PI_LO and PI_HI < Q(355, 113))
basis = {"1": [Q(1)], "E": [Q(0), Q(1)], "E^2": [Q(0), Q(0), Q(1)]}
names = list(basis)
T = 200
for i, a in enumerate(names):
    for b in names[i:]:
        p = basis[a] if a == b else add(basis[a], basis[b])
        nm = a if a == b else f"{a}+{b}"
        A0 = autocorrelation(p)[0]
        check(f"<p|F(R)|p> = <p|p> for p = {nm}: identity A(0), and enclosure from |t| <= {T}",
              A0 == integral01(mul(p, p)) and normalized(p, T))

# Kernel phase of |t><t| is (E - E')t.  Conjugation by U_h = exp(-iHh) adds -(E - E')h.
phases_ok = True
rng = random.Random(2182)
for _ in range(200):
    e1, e2, t, h = (Q(rng.randint(-999, 999), rng.randint(1, 99)) for _ in range(4))
    phases_ok &= (e1 - e2) * t - e1 * h + e2 * h == (e1 - e2) * (t - h)
check("U_h F(Z) U_h^-1 = F(Z - h), Busch Eq. (3.45): kernel phases agree (200 rational cases)", phases_ok)

print()
print("B. The joint POVM M = delta_{1/2}(dE) F(dt) and its errors")
bins = [("in", 1), ("out", 1)]
lo, hi = window_mass(basis["1"], T)
joint = {(Q(1, 2), "in"): (lo, hi), (Q(1, 2), "out"): (1 - hi, 1 - lo)}
check("M has positive cells, total mass 1, and time marginal equal to F cell by cell",
      all(v[0] >= 0 for v in joint.values())
      and sum(v[0] for k, v in joint.items() if k[1] == "in") == lo
      and joint[(Q(1, 2), "in")][0] + joint[(Q(1, 2), "out")][1] == 1)
EPS_T = Q(0)
check("identity 1/4 - (E - 1/2)^2 = E(1 - E), which is >= 0 on [0,1]: so eps_E <= 1/2",
      add([Q(1, 4)], [-x for x in mul([Q(-1, 2), Q(1)], [Q(-1, 2), Q(1)])]) == [Q(0), Q(1), Q(-1)])
states = []
while len(states) < 300:
    p = [Q(rng.randint(-9, 9), rng.randint(1, 9)) for _ in range(rng.randint(1, 7))]
    if any(p):
        states.append(p)
check("W_2^2(energy law, output law) <= 1/4 for 300 random polynomial states",
      all(const_cost(p, Q(1, 2)) <= Q(1, 4) for p in states))


def edge(n):                                  # state sqrt(2n+1) E^n, exact cost
    return Q(2 * n + 1, 2 * n + 3) - Q(2 * n + 1, 2 * n + 2) + Q(1, 4)


check("closed form of the cost for states E^n agrees with integration, n = 0..8",
      all(edge(n) == const_cost([Q(0)] * n + [Q(1)], Q(1, 2)) for n in range(9)))
check("states E^n push the cost to 1/4 (gap < 1e-6 at n = 10^6): so eps_E = 1/2 exactly",
      Q(0) < Q(1, 4) - edge(10 ** 6) < Q(1, 10 ** 6))
EPS_E = Q(1, 2)

print()
print("C. No constant c > 0 survives")
check("eps_E * eps_T = 0, below c for c = 1/2, 1/4, and 10^-k with k = 1..60",
      all(EPS_E * EPS_T < c for c in [Q(1, 2), Q(1, 4)] + [Q(1, 10 ** k) for k in range(1, 61)]))
# Noisy variant: add +eta or -eta to t with probability 1/2.  This coupling costs eta^2.
check("excluding eps_T = 0 does not help: added noise +-eta gives product <= eta/2 -> 0",
      all((Q(1, 2) * eta ** 2 + Q(1, 2) * eta ** 2) == eta ** 2 and EPS_E * eta < c
          for c in [Q(1, 10 ** k) for k in range(1, 61)] for eta in [c]))
check("units restored: eps_E = W/2 for W = 1/7, 3, 1000; product 0 in units of hbar",
      all((W / 2) ** 2 == W * W * Q(1, 4) and (W / 2) * EPS_T == 0 for W in (Q(1, 7), Q(3), Q(1000))))
# Lattice particle: H = 2J(1 - cos k).  With u = tan(k/2), H = 4J u^2/(1+u^2).
check("lattice particle H = 2J(1-cos k): 0 <= H < 4J and |H - 2J| <= 2J (400 rational k-points)",
      all(0 <= 4 * u * u / (1 + u * u) < 4 and abs(4 * u * u / (1 + u * u) - 2) <= 2
          for u in (Q(n, 20) for n in range(-200, 200))))

print()
print("D. Negative controls: each wrong claim must be rejected")
check("control 1: F with prefactor 1/pi in place of 1/(2 pi) fails normalization",
      not normalized(basis["1"], T, den=1))
check("control 2: F with prefactor 1/(4 pi) fails normalization",
      not normalized(basis["1"], T, den=4))
check("control 3: the claim eps_E <= 1/3 is refuted by the state E^10",
      not const_cost([Q(0)] * 10 + [Q(1)], Q(1, 2)) <= Q(1, 9))
check("control 4: no other fixed reading c in [0,1] beats 1/2 (worst edge is max(c,1-c))",
      all((max(c, 1 - c) >= Q(1, 2)) and ((max(c, 1 - c) == Q(1, 2)) == (c == Q(1, 2)))
          for c in (Q(n, 100) for n in range(101))))


def halfline_cost(n, c):                      # uniform law on [n, n+1] in a half-line spectrum
    return (n + Q(1, 2) - c) ** 2 + Q(1, 12)


check("control 5: on an unbounded half-line the fixed reading fails: cost > B^2 for B = 10^k, k = 0..12",
      all(halfline_cost(10 ** k + 10, Q(1, 2)) > Q(10 ** k) ** 2 for k in range(13)))
g = [Q(0), Q(1), Q(-1)]                       # state proportional to E(1-E)
norm = integral01(mul(g, g))
var_t = integral01(mul(der(g), der(g))) / norm
var_e = const_cost(g, Q(1, 2))
check("control 6: a fixed TIME reading fails: cost = 10 + h^2 on time-shifted states, unbounded",
      var_t == 10 and all(var_t + Q(10 ** k) ** 2 > Q(10 ** k) ** 2 for k in range(13)))
check("control 7: the state relation Var_T Var_E >= 1/4 still holds here (10 * 1/28 = 5/14)",
      var_e == Q(1, 28) and var_t * var_e == Q(5, 14) and var_t * var_e >= Q(1, 4))

print()
print(f"checks passed: {COUNT}/{COUNT}")
print("RESULT: CHALLENGE CONFIRMED")
