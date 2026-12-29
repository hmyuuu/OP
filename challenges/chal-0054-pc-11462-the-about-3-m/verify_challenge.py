#!/usr/bin/env python3
"""Independent verifier for the challenge to Physics Commons card PC-11462.

The card gives a formula for the quantum-friction deceleration of an atom,
    a = -(18/pi^3) (hbar/m) alpha0^2 rho^2 v^3 / (2 z)^10 ,
and says that for Rb above gold it is "about 3 micrometres per second squared"
at v = 340 m/s and z = 1 nm.

Part A derives the prefactor 18/pi^3 with exact fractions.
Part B evaluates the formula for gold with exact rational intervals.
Part C runs negative controls.

Standard library only, single thread, no floating point in any decision.
Run:  python3 -I -B verify_challenge.py
"""
from fractions import Fraction as Q
from math import comb, factorial
import sys

COUNT = {"check": 0, "control": 0}


def check(ok, text, kind="check"):
    """Not an assert: this also works under python -O."""
    COUNT[kind] += 1
    print(f"[{'PASS' if ok else 'FAIL'}] {kind} {COUNT[kind]:2d}: {text}")
    if not ok:
        print("RESULT: CHALLENGE NOT CONFIRMED")
        sys.exit(1)


def show(iv, digits=4):
    lo, hi = iv
    return f"[{float(lo):.{digits}g}, {float(hi):.{digits}g}]"


# ---------------------------------------------------------------- Part A
# Laurent polynomials in x = exp(i phi1), y = exp(i phi2).
# A coefficient is a pair (real, imaginary) of fractions.
def padd(*ps):
    out = {}
    for p in ps:
        for k, (r, i) in p.items():
            a, b = out.get(k, (Q(0), Q(0)))
            out[k] = (a + r, b + i)
    return out


def pmul(p, q):
    out = {}
    for (a, b), (r, i) in p.items():
        for (c, d), (s, j) in q.items():
            k = (a + c, b + d)
            u, w = out.get(k, (Q(0), Q(0)))
            out[k] = (u + r * s - i * j, w + r * j + i * s)
    return out


def pscale(p, c):
    return {k: (r * c, i * c) for k, (r, i) in p.items()}


def ppow(p, n):
    out = {(0, 0): (Q(1), Q(0))}
    for _ in range(n):
        out = pmul(out, p)
    return out


def average(p):
    """Mean over both angles = constant term."""
    r, i = p.get((0, 0), (Q(0), Q(0)))
    if i != 0:
        raise ValueError("angular mean is not real")
    return r


H = Q(1, 2)
C1 = {(1, 0): (H, Q(0)), (-1, 0): (H, Q(0))}
S1 = {(1, 0): (Q(0), -H), (-1, 0): (Q(0), H)}
C2 = {(0, 1): (H, Q(0)), (0, -1): (H, Q(0))}
S2 = {(0, 1): (Q(0), -H), (0, -1): (Q(0), H)}
ONE = {(0, 0): (Q(1), Q(0))}
COSD = padd(pmul(C1, C2), pmul(S1, S2))           # cos(phi1 - phi2)


def prefactor(weight):
    """Return c in F = -(c/pi^3) hbar alpha0^2 rho^2 v^3/(2z)^10.

    F = -(hbar alpha0^2 rho^2 v^3 / 6 pi) * INT (Kx)^4 theta(Kx) k1 k2
        exp(-2(k1+k2)z) weight d^2k1 d^2k2/(2 pi)^4 ,   Kx = k1x + k2x.
    The symmetry k -> -k replaces theta by 1/2.  Radial integral:
    INT k^(2+j) exp(-2kz) dk = (j+2)!/(2z)^(j+3).
    """
    total = Q(0)
    for j in range(5):
        ang = average(pmul(pmul(ppow(C1, j), ppow(C2, 4 - j)), weight))
        total += comb(4, j) * factorial(j + 2) * factorial(6 - j) * ang
    # (1/6pi)(1/2)(2pi)^2/(2pi)^4 = 1/(48 pi^3)
    return total, total / 48


print("PC-11462: value of the planar-conductor benchmark for Rb above gold")
print("\nPart A. The prefactor, derived from the near-field Green tensor")

# INT_0^W w (W-w) dw = W^3 (1/2 - 1/3)
check(Q(1, 2) - Q(1, 3) == Q(1, 6), "frequency integral of w(W-w) over [0,W] is W^3/6")

# Near-field polarization u = (cos, sin, i).  For two quanta the squared
# overlap is (1 - cos(phi1-phi2))^2.
W_FULL = ppow(padd(ONE, pscale(COSD, Q(-1))), 2)
tot, c_full = prefactor(W_FULL)
check(tot == 864, f"angular and radial sum is exactly {tot}")
check(c_full == 18, f"prefactor is {c_full}/pi^3, as printed on the card")


def mom(n):
    """Mean of cos^n over a circle."""
    return Q(comb(n, n // 2), 2 ** n) if n % 2 == 0 else Q(0)


def mixed(a, b):
    """Mean of cos^a sin^b."""
    if b == 0:
        return mom(a)
    return mixed(a, b - 2) - mixed(a + 2, b - 2) if b % 2 == 0 else Q(0)


tot2 = Q(0)
for j in range(5):
    k = 4 - j
    ang = (mom(j) * mom(k)
           - 2 * (mixed(j + 1, 0) * mixed(k + 1, 0) + mixed(j, 1) * mixed(k, 1))
           + mixed(j + 2, 0) * mixed(k + 2, 0) + mixed(j, 2) * mixed(k, 2)
           + 2 * mixed(j + 1, 1) * mixed(k + 1, 1))
    tot2 += comb(4, j) * factorial(j + 2) * factorial(6 - j) * ang
check(tot2 == tot, "second route (moment recursion) gives the same sum")

# Same machine, other dipole model: alpha = 3 alpha0 n n^T, random fixed n,
# diagonal Green tensor.  <(3 nAn)(3 nBn)> = (9/15)(TrA TrB + 2 Tr AB).
TR_AB = padd(pmul(ppow(C1, 2), ppow(C2, 2)), pmul(ppow(S1, 2), ppow(S2, 2)), ONE)
W_OLD = pscale(padd(pscale(ONE, Q(4)), pscale(TR_AB, Q(2))), Q(9, 15))
c_old = prefactor(W_OLD)[1]
check(c_old == Q(864, 5),
      f"same code gives ({c_old})/pi^3 for the 2016 dipole model (arXiv:1604.06405)")

# ---------------------------------------------------------------- Part B
print("\nPart B. The formula evaluated for Rb above gold")


def arctan_inv(n, terms):
    """Enclosure of arctan(1/n) from the alternating series."""
    s = Q(0)
    for k in range(terms):
        s += Q((-1) ** k, (2 * k + 1) * n ** (2 * k + 1))
    t = s + Q((-1) ** terms, (2 * terms + 1) * n ** (2 * terms + 1))
    return min(s, t), max(s, t)


a5, a239 = arctan_inv(5, 14), arctan_inv(239, 5)
PI = (16 * a5[0] - 4 * a239[1], 16 * a5[1] - 4 * a239[0])
check(PI[1] - PI[0] < Q(1, 10 ** 12) and PI[0] > Q(314159265, 10 ** 8)
      and PI[1] < Q(314159266, 10 ** 8), "pi enclosed to 1e-12 (Machin)")


def D(text):
    return Q(text)


PLANCK = D("6.62607015e-34")                       # J s, exact
ECHARGE = D("1.602176634e-19")                     # C, exact
EPS0 = (D("8.85418781e-12"), D("8.85418783e-12"))  # F/m
U = (D("1.6605390e-27"), D("1.6605391e-27"))       # kg
M_RB = tuple(D("86.90918") * x for x in U)         # 87Rb
HBAR = (PLANCK / (2 * PI[1]), PLANCK / (2 * PI[0]))
# Steck, Rubidium 87 D Line Data: alpha0 = h * 0.0794(16) Hz/(V/cm)^2
ALPHA = tuple(PLANCK * x / 10 ** 4 for x in (D("0.0778"), D("0.0810")))
V, Z = Q(340), D("1e-9")
UM = Q(1, 10 ** 6)                                  # 1 micrometre / s^2


def accel(rho, c=Q(18), alpha=ALPHA, v=V, z=Z):
    """|a| in micrometres per second squared; rho in Ohm metre."""
    lo = c / PI[1] ** 3 * HBAR[0] / M_RB[1] * alpha[0] ** 2 * rho[0] ** 2
    hi = c / PI[0] ** 3 * HBAR[1] / M_RB[0] * alpha[1] ** 2 * rho[1] ** 2
    g = v ** 3 / (2 * z) ** 10 / UM
    return lo * g, hi * g


def claim_ok(iv):
    """Generous reading of 'about 3': anything that rounds to 3."""
    return not (iv[1] < Q(5, 2) or iv[0] > Q(7, 2))


vol = (ALPHA[0] / (4 * PI[1] * EPS0[1]) * 10 ** 30,
       ALPHA[1] / (4 * PI[0] * EPS0[0]) * 10 ** 30)
check(vol[0] < D("47.28") < vol[1],
      f"Rb polarizability volume {show(vol)} cubic angstrom contains 47.28")

# SI units of alpha0^2 rho^2 hbar v^3 / z^10, exponents of (kg, m, s, A)
unit = lambda *t: [sum(n * e[i] for n, e in t) for i in range(4)]
dim = unit((2, (-1, 0, 4, 2)), (2, (1, 3, -3, -2)), (1, (1, 2, -1, 0)),
           (3, (0, 1, -1, 0)), (-10, (0, 1, 0, 0)))
check(dim == [1, 1, -2, 0], "SI units of the formula are newton; no factor is missing")

# Gaussian units: alpha_V = alpha/(4 pi eps0), rho_G = 4 pi eps0 rho
f = 4 * PI[0] * EPS0[0]
check((ALPHA[0] / f) * (D("2.214e-8") * f) == ALPHA[0] * D("2.214e-8"),
      "alpha0*rho is the same number in SI and Gaussian units")

# Matula 1979, Table 5: total resistivity of gold, Ohm metre
GOLD = {1: "0.0220e-8", 4: "0.0220e-8", 10: "0.0226e-8", 293: "2.214e-8",
        300: "2.271e-8", 800: "6.808e-8", 900: "7.862e-8", 1000: "8.986e-8"}
rho = {t: (D(s), D(s)) for t, s in GOLD.items()}

room = accel(rho[293])
check(D("0.20") < room[0] and room[1] < D("0.24"),
      f"gold at 293 K: |a| in {show(room)} um/s^2")
check(not claim_ok(room), "this does not round to 3")
ratio = (3 / room[1], 3 / room[0])
check(ratio[0] > 13, f"card value / formula value in {show(ratio)}, more than 13")

e_over = lambda g_meV: tuple(PLANCK / (2 * p * ECHARGE) * Q(g_meV, 1000) / 81 / e
                             for p, e in ((PI[1], EPS0[1]), (PI[0], EPS0[0])))
drude = {g: e_over(g) for g in (30, 35)}
for g in (30, 35):
    v35 = accel(drude[g])
    check(v35[1] < Q(1, 2),
          f"authors' 'gold' Drude set 9 eV, {g} meV: rho in {show(drude[g])}, "
          f"|a| in {show(v35)} um/s^2")

box = accel((Q(0), D("4e-8")))
check(box[1] < D("0.76"), "for every rho up to 4e-8 Ohm m (gold up to 500 K), "
      f"|a| < 0.76; bound {float(box[1]):.3f}")

need_lo = D("7.2e-8")
check(accel((need_lo, need_lo))[1] < Q(5, 2),
      "even rho = 7.2e-8 Ohm m stays below 2.5 um/s^2")
check(need_lo > rho[800][1], "7.2e-8 Ohm m is above gold at 800 K (6.808e-8)")
CENTRAL = (PLANCK * D("0.0794") / 10 ** 4,) * 2
below, above = (accel((D(x), D(x)), alpha=CENTRAL) for x in ("8.1e-8", "8.2e-8"))
check(below[1] < 3 < above[0],
      "central alpha0: exactly 3 um/s^2 needs rho between 8.1e-8 and 8.2e-8 Ohm m")
check(rho[900][0] < D("8.1e-8") and D("8.2e-8") < rho[1000][0],
      "that is the resistivity of gold between 900 K and 1000 K")

cold = accel((rho[1][0], rho[10][1]))
check(cold[1] < D("3e-5"),
      f"gold at 1-10 K (residual 2.2e-10 Ohm m): |a| in {show(cold)} um/s^2")
check(3 / cold[1] > 10 ** 5, "for that cold sample the card value is over 1e5 times too large")

# ---------------------------------------------------------------- Part C
print("\nPart C. Negative controls (each wrong input must be rejected)")
W_BAD = ppow(padd(ONE, COSD), 2)
check(prefactor(W_BAD)[1] != 18, f"wrong polarization sign gives "
      f"{prefactor(W_BAD)[1]}/pi^3, not 18/pi^3", "control")
c_diag = prefactor(TR_AB)[1]
check(c_diag != 18, f"dropping the off-diagonal tensor part gives {c_diag}/pi^3", "control")
check(claim_ok(accel((D("8.2e-8"), D("8.2e-8")))),
      "the test accepts 'about 3' when rho = 8.2e-8, so it can pass", "control")
check(not claim_ok(accel(rho[293], z=2 * Z)), "wrong height 2 nm does not rescue the card",
      "control")
bad = accel(rho[293], z=Z / 2)
check(bad[0] > 200, "using z^10 instead of (2z)^10 overshoots: "
      f"|a| > {float(bad[0]):.0f} um/s^2", "control")
old = accel(rho[293], c=c_old)
check(not claim_ok(old), f"2016 prefactor with 293 K gold gives {show(old)}: still below 2.5",
      "control")
old30 = accel(drude[30], c=c_old)
check(claim_ok(old30) and not claim_ok(accel(drude[30])),
      f"2016 prefactor with 9 eV, 30 meV gives {show(old30)}, but 18/pi^3 does not reach 3",
      "control")

print(f"\n{COUNT['check']} checks passed, {COUNT['control']} negative controls passed")
print("RESULT: CHALLENGE CONFIRMED")
