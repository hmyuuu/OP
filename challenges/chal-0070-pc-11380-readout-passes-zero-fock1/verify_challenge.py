#!/usr/bin/env python3
"""PC-11380: the readout clause does not certify the target state |1>.

Python 3 standard library only. All decisions use exact rational arithmetic.
Decimals are printed for reading only.

Conventions: [x,p] = i, vacuum variance 1/2, Wigner function normalised to one,
so the vacuum has W(0,0) = 1/pi. A pure state is stored as a real polynomial P
with wave function P(x) exp(-x^2/2), up to normalisation.

Run:            python3 -I -B verify_challenge.py
Tampered runs:  python3 -I -B verify_challenge.py --tamper force
                python3 -I -B verify_challenge.py --tamper state
                python3 -I -B verify_challenge.py --tamper point
Each tampered run must print RESULT: CHALLENGE NOT CONFIRMED and exit 1.
"""
import math
import random
import sys
from fractions import Fraction as Q

FAILED = []
COUNT = 0


def check(name, ok):
    global COUNT
    COUNT += 1
    print(("PASS  " if ok else "FAIL  ") + name)
    if not ok:
        FAILED.append(name)


# ---------- exact complex numbers and polynomials ----------
class C:
    """Complex number with rational parts."""

    def __init__(self, re, im=0):
        self.re, self.im = Q(re), Q(im)

    def __add__(self, o):
        return C(self.re + o.re, self.im + o.im)

    def __mul__(self, o):
        return C(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)


def padd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else Q(0)) + (b[i] if i < len(b) else Q(0)) for i in range(n)]


def pscale(c, a):
    return [Q(c) * t for t in a]


def pmul(a, b):
    out = [Q(0)] * (len(a) + len(b) - 1)
    for i, s in enumerate(a):
        for j, t in enumerate(b):
            out[i + j] += s * t
    return out


def trim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def hermite(n):
    """Physicists' Hermite polynomial H_n, lowest power first."""
    h0, h1 = [Q(1)], [Q(0), Q(2)]
    if n == 0:
        return h0
    for k in range(1, n):
        h0, h1 = h1, padd(pmul([Q(0), Q(2)], h1), pscale(-2 * k, h0))
    return h1


def moment(k):
    """Mean of u^k for a Gaussian of variance 1/2."""
    if k % 2:
        return Q(0)
    m = Q(1)
    for j in range(1, k, 2):
        m *= Q(j, 2)
    return m


def mean(poly):
    return sum((c * moment(k) for k, c in enumerate(poly)), Q(0))


def population(P, n):
    """<n|rho|n> for the normalised pure state P(x) exp(-x^2/2)."""
    return mean(pmul(P, hermite(n))) ** 2 / (2 ** n * math.factorial(n) * mean(pmul(P, P)))


def wigner_scaled(P, x, p):
    """pi * exp(x^2+p^2) * W(x,p), exact, from the Weyl integral.

    W = (1/pi) int psi(x+y) psi(x-y) exp(2ipy) dy.  Shift y = u + ip.
    The sign of the result is the sign of W.
    """
    def shifted(sign):
        # coefficients in u of P(x + sign*(u + i p))
        out = [C(0) for _ in P]
        base = [C(x, sign * p), C(sign)]
        power = [C(1)]
        for c in P:
            for i, t in enumerate(power):
                out[i] = out[i] + C(c) * t
            nxt = [C(0) for _ in range(len(power) + 1)]
            for i, t in enumerate(power):
                nxt[i] = nxt[i] + t * base[0]
                nxt[i + 1] = nxt[i + 1] + t * base[1]
            power = nxt
        return out

    a, b = shifted(1), shifted(-1)
    total = C(0)
    for i, s in enumerate(a):
        for j, t in enumerate(b):
            total = total + s * t * C(moment(i + j))
    if total.im != 0:
        raise ValueError("Wigner function must be real")
    return total.re / mean(pmul(P, P))


def fixed_rule(p1_lower_bound):
    """Proposed repair: lower confidence bound on <1|rho|1> above 1/2."""
    return p1_lower_bound > Q(1, 2)


# ---------- the claim that is tested ----------
def false_pass(P, x, p):
    """True if the state is Wigner negative at (x,p) and has no |1> component."""
    return wigner_scaled(P, x, p) < 0 and population(P, 1) == 0


def main(argv):
    tamper = None
    if argv:
        if len(argv) != 2 or argv[0] != "--tamper" or argv[1] not in ("force", "state", "point"):
            print("usage: verify_challenge.py [--tamper force|state|point]")
            return 2
        tamper = argv[1]

    print("PC-11380: does certified non-Gaussianity certify the state |1>?")
    print()
    print("A. Formula checks")
    check("vacuum: pi*exp(r^2)*W = 1 at 49 points",
          all(wigner_scaled([Q(1)], Q(i, 2), Q(j, 2)) == 1 for i in range(-3, 4) for j in range(-3, 4)))
    check("|1>: pi*exp(r^2)*W = 2r^2 - 1 at 49 points",
          all(wigner_scaled(hermite(1), Q(i, 2), Q(j, 2)) == 2 * (Q(i, 2) ** 2 + Q(j, 2) ** 2) - 1
              for i in range(-3, 4) for j in range(-3, 4)))
    check("|n>: pi*W(0,0) = (-1)^n and population of level n is 1, n = 0..5",
          all(wigner_scaled(hermite(n), 0, 0) == (-1) ** n and population(hermite(n), n) == 1 for n in range(6)))

    print()
    print("B. Other Fock states pass the readout clause with zero |1> population")
    for n, x in ((2, Q(1)), (3, Q(0))):
        w = wigner_scaled(hermite(n), x, 0)
        check(f"|{n}>: pi*exp(r^2)*W({x},0) = {w} < 0 and <1|rho|1> = 0", false_pass(hermite(n), x, 0))

    print()
    print("C. Mostly-vacuum states psi_m ~ 1 + H_3(x)/m^3 at the point (-m/2, 0)")
    for m in (2, 3, 4, 8, 20):
        P = padd([Q(1)], pscale(Q(1, m ** 3), hermite(3)))
        x = Q(-m, 2)
        if tamper == "state" and m == 2:
            P = padd(P, pscale(Q(1, 10), hermite(1)))
        if tamper == "point" and m == 2:
            x = -x
        w, p0, p1, p3 = wigner_scaled(P, x, 0), population(P, 0), population(P, 1), population(P, 3)
        formula = -Q(48, m ** 6) * (Q(3 * m ** 4, 8) - Q(3 * m ** 2, 2) + 1) / (1 + Q(48, m ** 6))
        print(f"      m={m}: p0={float(p0):.7f} p1={float(p1):.7f} p3={float(p3):.7f} "
              f"pi*W={float(w) * math.exp(-float(x * x)):.3e}")
        check(f"m={m}: W < 0, p1 = 0, p0 + p3 = 1, closed form exact",
              false_pass(P, x, 0) and p0 + p3 == 1 and w == formula)

    print()
    print("D. The card's own control terms: eta*x^3 plus a linear force f*x acting on |0>")
    ratio = Q(-3, 2) if tamper != "force" else Q(-1)
    V = [Q(0), ratio, Q(0), Q(1)]                      # x^3 + ratio*x
    check("force f = -(3/2)*eta: (x^3 - 3x/2)|0> is H_3/8, so it only reaches |3>",
          trim(V) == trim(pscale(Q(1, 8), hermite(3))))
    check("matrix element <1|(x^3 - 3x/2)|0> = 0 and norm^2 of the |3> part = 3/4",
          mean(pmul(V, hermite(1))) == 0 and mean(pmul(V, V)) == Q(3, 4))
    check("control: without the force, x^3 does reach |1>",
          mean(pmul([Q(0), Q(0), Q(0), Q(1)], hermite(1))) != 0)

    print()
    print("E. Non-Gaussianity witness without Wigner negativity: (1-e)|0><0| + e|1><1|")
    # Pure Gaussian: F(z) = exp(a z^2 + b z). Coefficients of z^2 and z^3 must vanish.
    # z^2: a + b^2/2 = 0 gives a = -b^2/2. Then z^3: a b + b^3/6 as a polynomial in b.
    a = [Q(0), Q(0), Q(-1, 2)]
    z3 = padd(pmul(a, [Q(0), Q(1)]), [Q(0), Q(0), Q(0), Q(1, 6)])
    check("a pure Gaussian state with no population above level 1 has b^3 = 0, so it is |0>",
          trim(z3) == [Q(0), Q(0), Q(0), Q(-1, 3)])
    for e in (Q(1, 2), Q(1, 100), Q(1, 10 ** 6)):
        # pi*exp(r^2)*W = (1-e) + e(2r^2-1) = (1-2e) + 2e r^2
        check(f"e={e}: target population e > 0, W >= 0 everywhere", e > 0 and 1 - 2 * e >= 0 and 2 * e >= 0)

    print()
    print("F. Proposed rule: 95% lower confidence bound on <1|rho|1> above 1/2")
    rng = random.Random(11380)
    ok_parity = ok_bound = True
    for _ in range(40):
        P = [Q(0)]
        for n in range(6):
            P = padd(P, pscale(Q(rng.randint(-9, 9), 2 ** n), hermite(n)))
        if mean(pmul(P, P)) == 0:
            continue
        pops = [population(P, n) for n in range(6)]
        w0 = wigner_scaled(P, 0, 0)
        ok_parity &= sum(pops) == 1 and w0 == sum((-1) ** n * t for n, t in enumerate(pops))
        ok_bound &= w0 <= 1 - 2 * pops[1]
    check("pi*W(0,0) = sum (-1)^n p_n on 40 random states", ok_parity)
    check("pi*W(0,0) <= 1 - 2 p1, so p1 > 1/2 already gives W(0,0) < 0", ok_bound)
    check("rule accepts p1 = 0.995 (source example) and p1 = 0.60", fixed_rule(Q(995, 1000)) and fixed_rule(Q(3, 5)))
    check("rule rejects every state of parts B, C and E",
          not any(fixed_rule(t) for t in
                  [population(hermite(2), 1), population(hermite(3), 1)]
                  + [population(padd([Q(1)], pscale(Q(1, m ** 3), hermite(3))), 1) for m in (2, 3, 4, 8, 20)]
                  + [Q(1, 2), Q(1, 100), Q(1, 10 ** 6)]))

    print()
    print("G. Negative controls: each false claim must be rejected")
    P2 = padd([Q(1)], pscale(Q(1, 8), hermite(3)))
    check("vacuum is not a false pass", not any(false_pass([Q(1)], Q(i, 2), Q(j, 2))
                                                for i in range(-3, 4) for j in range(-3, 4)))
    check("the true target |1> is not a false pass", not false_pass(hermite(1), 0, 0))
    check("adding a |1> component removes the false pass",
          not false_pass(padd(P2, pscale(Q(1, 10), hermite(1))), Q(-1), 0))
    check("psi_2 at the mirrored point (+1,0) has W > 0", wigner_scaled(P2, 1, 0) > 0)

    print()
    print(f"{COUNT - len(FAILED)}/{COUNT} checks passed")
    if FAILED:
        print("RESULT: CHALLENGE NOT CONFIRMED")
        return 1
    print("RESULT: CHALLENGE CONFIRMED")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
