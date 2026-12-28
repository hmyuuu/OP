#!/usr/bin/env python3
"""Exact checks for the PC-1822 challenge. Standard library, one thread, offline.

  python3 -IBS verify_challenge.py                  all checks, exit 0
  python3 -IBS verify_challenge.py --mutate NAME    one broken claim, exit 1
  python3 -IBS verify_challenge.py --card FILE      also check a saved card JSON

Signal model of the card: I(t) = I0 + (D/2) Q(t) + xi(t), Q = +1 or -1, D = Delta I.
Scaled quantities: u = 2 I0 / D, and every correlator is divided by (D/2)^2.
All arithmetic uses fractions.Fraction. Rounding affects printed decimals only.
"""
import argparse
import itertools
import json
import sys
from fractions import Fraction as F


class CheckFailed(Exception):
    pass


def need(ok, text):
    # Explicit exception, so that python -O cannot remove a check.
    if not ok:
        raise CheckFailed(text)


# ---------------------------------------------------------------- noisy model
def ring_model(pattern, i0, d, s, invasive):
    """Average over start time and over all white-noise records on a ring.

    xi(t) is independent, +s or -s with probability 1/2. If invasive, xi(t) = -s
    flips the next value Q(t+1). Lags 1 and 2 are nonzero on the ring.
    Returns a function lag -> dict of exact averages.
    """
    n = len(pattern)
    need(n >= 4, "ring too short")
    records = []
    for signs in itertools.product((1, -1), repeat=n):
        q = [pattern[t] * (signs[t - 1] if invasive else 1) for t in range(n)]
        xi = [s * e for e in signs]
        cur = [i0 + d / 2 * q[t] + xi[t] for t in range(n)]
        records.append((q, xi, cur))
    norm = F(1, n * len(records))

    def mean(f):
        return norm * sum(f(rec, t) for rec in records for t in range(n))

    def at(lag):
        k = lambda t: (t + lag) % n
        return {
            "raw": mean(lambda r, t: r[2][t] * r[2][k(t)]),
            "sub": mean(lambda r, t: (r[2][t] - i0) * (r[2][k(t)] - i0)),
            "QQ": mean(lambda r, t: F(r[0][t] * r[0][k(t)])),
            "Qxi": mean(lambda r, t: r[0][t] * r[1][k(t)]),
            "xiQ": mean(lambda r, t: r[1][t] * r[0][k(t)]),
            "xixi": mean(lambda r, t: r[1][t] * r[1][k(t)]),
            "q": mean(lambda r, t: F(r[0][t])),
            "Ibar": mean(lambda r, t: r[2][t]),
        }

    return at


def check_expansion(m):
    i0, d, s = F(7, 3), F(2, 5), F(3, 4)
    print("A. Term-by-term expansion with white noise (exact enumeration)")
    for name, invasive in (("noninvasive", False), ("invasive", True)):
        at = ring_model((1, 1, 1, -1, 1), i0, d, s, invasive)
        for lag in (1, 2):
            c = at(lag)
            printed = (d / 2) ** 2 * c["QQ"] + d / 2 * (c["Qxi"] + c["xiQ"])
            missing = i0 ** 2 + i0 * d * c["q"]
            if m == "omit-baseline":        # the expansion printed on the card
                missing = F(0)
            need(c["xixi"] == 0 and c["Qxi"] == 0, "noise model is wrong")
            need(c["raw"] == printed + missing, "raw autocorrelation expansion")
            need(c["sub"] == printed, "source definition, review Eq. (52)")
            print(f"   {name:11s} lag {lag}: raw = {c['raw']}, printed terms = {printed}, "
                  f"I0^2 + I0*D*<Q> = {missing}")
        if invasive:
            need(at(1)["xiQ"] != 0, "invasive control has no back-action")
        else:
            need(at(1)["xiQ"] == 0 and at(2)["xiQ"] == 0, "back-action not zero")
    print("   Subtracting I0 first reproduces the printed terms in all four cases.\n")


# -------------------------------------------------------- Leggett-Garg combos
def combo(q, u, a, b, kind):
    """C(a) + C(b) - C(a+b), in units of (D/2)^2, for a noninvasive periodic Q."""
    n = len(q)
    qbar = F(sum(q), n)
    shift = {"raw": u, "source": F(0), "mean": -qbar}[kind]

    def c(lag):
        return sum((shift + q[t]) * (shift + q[(t + lag) % n]) for t in range(n)) / n

    return c(a) + c(b) - c(a + b)


def check_witness(m):
    print("B. Constant Q = +1, no back-action. Bound = 1 in units of (D/2)^2")
    q = (1,) * 4
    kind = "source" if m == "subtract-baseline" else "raw"
    for i0, d in ((F(1), F(2)), (F(10), F(1))):
        u = 2 * i0 / d
        raw, src = combo(q, u, 1, 1, kind), combo(q, u, 1, 1, "source")
        need(raw == (1 + u) ** 2, "raw witness value")
        need(raw > 1, "raw witness does not break the printed bound")
        need(src == 1, "source definition should saturate the bound")
        print(f"   I0/D = {str(i0 / d):>4s}: raw = {raw}, baseline subtracted = {src}")
    print()


def check_identity_and_bound():
    print("C. All periodic histories with period 4 to 8, all lags a, b with a+b < period")
    u, cases, top = F(20), 0, F(-9)
    for n in range(4, 9):
        for q in itertools.product((1, -1), repeat=n):
            qbar = F(sum(q), n)
            for a in range(1, n - 1):
                for b in range(1, n - a):
                    g = combo(q, u, a, b, "source")
                    need(g <= 1, "source inequality broken by a macrorealist history")
                    need(combo(q, u, a, b, "raw") == g + u * u + 2 * u * qbar, "raw identity")
                    need(combo(q, u, a, b, "mean") == g - qbar ** 2, "covariance identity")
                    need(combo(q, u, a, b, "raw") > 1, "raw bound held at I0/D = 10")
                    top, cases = max(top, g), cases + 1
    need(top == 1, "bound is not attained")
    print(f"   {cases} cases. Source combination G <= 1 always, maximum {top}.")
    print("   Raw = G + u^2 + 2u<Q>. Mean-subtracted = G - <Q>^2.")
    print("   At I0/D = 10 every one of these histories breaks the printed bound.\n")


def check_threshold(m):
    """If |I0/D| > (1+sqrt 37)/6, the raw bound fails for every macrorealist Q.

    Time averages do not depend on the start, so <Q> is the average of the three
    values in a triple. Hence raw - 1 >= min over the 8 triples of h(u).
    """
    print("D. Sufficient baseline for failure by every macrorealist history")

    def h(u):
        return min(a * b + b * c - a * c + u * u + 2 * u * F(a + b + c, 3) - 1
                   for a, b, c in itertools.product((1, -1), repeat=3))

    values = {(a * b + b * c - a * c, F(a + b + c, 3))
              for a, b, c in itertools.product((1, -1), repeat=3)}
    need(values == {(1, F(1)), (1, F(-1)), (1, F(1, 3)), (1, F(-1, 3)),
                    (-3, F(1, 3)), (-3, F(-1, 3))}, "triple table")
    # For u > 0 the two binding lines are u^2 - 2u and u^2 - 2u/3 - 4.
    # The second has positive root (1 + sqrt 37)/3, the first has root 2.
    poly = lambda u: 3 * u * u - 2 * u - 12
    lo, hi = F(23609, 10000), F(23610, 10000)
    if m == "threshold":
        hi = F(23600, 10000)
    need(poly(lo) < 0 < poly(hi), "root bracket")
    need(lo > 2 and h(hi) > 0, "sufficient condition at the upper bracket")
    # Both parabolas increase for u > 1, so h > 0 for all u >= hi.
    for u in (hi, F(3), F(20), F(1000)):
        need(h(u) == min(u * u - 2 * u, u * u - 2 * u / 3 - 4) and h(u) > 0, "h(u)")
    print(f"   |I0/D| > (1+sqrt(37))/6, which lies between {float(lo) / 2:.5f} and {float(hi) / 2:.5f}\n")


def check_quantum(m):
    print("E. Quantum control, review Eq. (56) with Gamma -> 0, cos(Omega tau) = 1/2")
    c1 = F(1, 2)
    c2 = 2 * c1 ** 2 - 1
    g = 2 * c1 - c2
    need(g == F(3, 2) and g > 1, "quantum violation of the source inequality")
    u = F(20)
    quantum_raw, constant_raw = g + u * u, combo((1,) * 4, u, 1, 1, "raw")
    if m == "discriminates":
        quantum_raw, constant_raw = constant_raw, quantum_raw
    need(constant_raw > quantum_raw > 1, "ordering of raw values")
    print(f"   baseline subtracted: quantum {g}, macrorealist maximum 1")
    print(f"   raw at I0/D = 10:    quantum {quantum_raw}, constant macrorealist {constant_raw}\n")


def check_fixed_start():
    print("F. Why the average must run over the start time")
    q = {0: 1, 1: 1, 2: -1}                       # one deterministic history
    fixed = q[0] * q[1] + q[0] * q[1] - q[0] * q[2]
    shifted = q[0] * q[1] + q[1] * q[2] - q[0] * q[2]
    need(fixed == 3 and shifted == 1, "fixed-start example")
    print(f"   Q = +1, +1, -1: every lag taken from t = 0 gives {fixed}; the Leggett-Garg triple gives {shifted}\n")


def check_card(path):
    with open(path, encoding="utf-8") as fh:
        text = json.load(fh)["statement"]
    for part in ("I(t) = I₀ + (ΔI/2)Q(t) + ξ(t), with baseline I₀",
                 "At a lag τ > 0 the current autocorrelation equals (ΔI/2)²⟨Q(t)Q(t+τ)⟩ plus the cross terms",
                 "C_I(τ1) + C_I(τ2) − C_I(τ1+τ2) ≤ (ΔI/2)²"):
        need(part in text, "card text changed: " + part)
    for word in ("− I₀", "- I₀", "subtract", "offset", "time-average", "time average"):
        need(word not in text, "card now contains: " + word)
    print("Card JSON: the three quoted passages are present and no subtraction is stated.")


MUTATIONS = ("omit-baseline", "subtract-baseline", "threshold", "discriminates")


def run(m=None):
    check_expansion(m)
    check_witness(m)
    check_identity_and_bound()
    check_threshold(m)
    check_quantum(m)
    check_fixed_start()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mutate", choices=MUTATIONS)
    ap.add_argument("--card")
    args = ap.parse_args()
    try:
        run(args.mutate)
        if args.card:
            check_card(args.card)
    except CheckFailed as exc:
        print("FAILED:", exc)
        return 1
    if args.mutate:
        return 0        # a mutation that survives is visible as exit 0
    # Negative controls. Each false claim must be rejected.
    print("G. Negative controls")
    for m, f in (("omit-baseline", check_expansion), ("subtract-baseline", check_witness),
                 ("threshold", check_threshold), ("discriminates", check_quantum)):
        out, sys.stdout = sys.stdout, open("/dev/null", "w")
        try:
            f(m)
            caught = None
        except CheckFailed as exc:
            caught = str(exc)
        finally:
            sys.stdout.close()
            sys.stdout = out
        if caught is None:
            print("FAILED: control survived:", m)
            return 1
        print(f"   {m:18s} rejected ({caught})")
    print("\nALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
