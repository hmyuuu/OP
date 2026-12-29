#!/usr/bin/env python3
"""Verifier for the challenge to PC-10371. Standard library only, exact fractions, offline.

Run: python3 -I -B verify_challenge.py
Exit code 0 and "RESULT: CHALLENGE CONFIRMED" only if every check passes.
"""
import re
import sys
from fractions import Fraction as F

# Verbatim excerpts of the PC-10371 statement (commons_founding.json, generated 2026-12-24T09:56:37Z).
CARD = (
    "drove it at room temperature with tunable ~120 fs pulses at 80 MHz. [...] "
    "It measured about 500 kcounts/s from the single molecule when a pulse inverts it "
    "(which the authors equate to about 4% efficiency relative to one photon per pulse) and, "
    "after correcting for a 30% detection efficiency, a luminescence efficiency of about 13%; "
    "comparing this with a simulated 45% radiative efficiency for a dipole in the cavity, "
    "it inferred only indirectly R/PL \u2248 45%/13% \u2248 3"
)

FAILED = []


def check(name, ok):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}")
    if not ok:
        FAILED.append(name)


def pct(x, n=3):
    return f"{float(100 * x):.{n}f}%"


def grab(pattern, text):
    m = re.search(pattern, text)
    if not m:
        raise SystemExit(f"cannot parse {pattern!r}")
    return F(m.group(1))


def parse(text):
    return {
        "rep": grab(r"(\d+(?:\.\d+)?) MHz", text) * 10**6,
        "counts": grab(r"(\d+(?:\.\d+)?) kcounts/s", text) * 10**3,
        "raw": grab(r"about (\d+(?:\.\d+)?)% efficiency relative to one photon per pulse", text) / 100,
        "det": grab(r"a (\d+(?:\.\d+)?)% detection efficiency", text) / 100,
        "pl": grab(r"luminescence efficiency of about (\d+(?:\.\d+)?)%", text) / 100,
        "dip": grab(r"simulated (\d+(?:\.\d+)?)% radiative", text) / 100,
        "ratio": grab(r"\u2248 45%/13% \u2248 (\d+(?:\.\d+)?)", text),
    }


def raw_interval(c):
    """Counts per pulse, with 10% allowed on the count rate and 2% on the repetition rate."""
    return (c["counts"] * F(9, 10) / (c["rep"] * F(102, 100)),
            c["counts"] * F(11, 10) / (c["rep"] * F(98, 100)))


def first_step_is_wrong(c):
    """True if no value in the allowance is compatible with the printed percentage.

    The printed percentage is read as widely as its rounding allows (+- half a unit).
    """
    lo, hi = raw_interval(c)
    return hi < c["raw"] - F(1, 200) or lo > c["raw"] + F(1, 200)


c = parse(CARD)

print("== 1. The first conversion")
raw = c["counts"] / c["rep"]
print(f"   500 kcounts/s at 80 MHz = {raw} counts per pulse = {pct(raw)}; card: {pct(c['raw'], 0)}")
check("counts per pulse is exactly 1/160 = 0.625%", raw == F(1, 160))
check("the card's 4% is too large by exactly 32/5 = 6.4", c["raw"] / raw == F(32, 5))
lo, hi = raw_interval(c)
print(f"   with +-10% on the counts and +-2% on 80 MHz: {pct(lo)} to {pct(hi)}")
check("rounding cannot reconcile the numbers (a printed 4% means 3.5% to 4.5%)", first_step_is_wrong(c))

print("== 2. The later steps are consistent with 4%, so the error enters only at step 1")
check("0.04/0.30 rounds to the card's 13%", round(100 * c["raw"] / c["det"]) == 13 == 100 * c["pl"])
check("0.45/(0.04/0.30) = 27/8 rounds to the card's 3",
      c["dip"] / (c["raw"] / c["det"]) == F(27, 8) and round(F(27, 8)) == c["ratio"])
check("(45-13)/13 rounds to the card's alternative 2.5", round(10 * (c["dip"] - c["pl"]) / c["pl"]) == 25)

print("== 3. Corrected chain, with the source's own method")
pl = raw / c["det"]
r1 = c["dip"] / pl
r2 = (c["dip"] - pl) / pl
print(f"   luminescence efficiency {pl} = {pct(pl, 2)}; R/PL = {float(r1):.1f}; remainder ratio = {float(r2):.1f}")
print(f"   luminescence share of the 45% dipole emission: {pct(1 / r1, 1)} (card's numbers: {pct(c['pl'] / c['dip'], 1)})")
check("luminescence efficiency is exactly 1/48 = 2.08%", pl == F(1, 48))
check("45%/PL is exactly 108/5 = 21.6", r1 == F(108, 5))
check("(45%-PL)/PL is exactly 103/5 = 20.6", r2 == F(103, 5))
r_min = c["dip"] / (hi / c["det"])
print(f"   smallest R/PL inside the allowance of step 1: {float(r_min):.1f}")
check("R/PL stays above 19 inside the allowance", r_min > 19)

print("== 4. Could the count rate be the misprint? Compare with Fig. 2d of the source")
need = c["raw"] * c["rep"]
FIG_AXIS_CAP = F(1_600_000)  # generous: labels stop at 1000 kcounts/s, highest datum is near 1300
print(f"   4% needs {float(need) / 1000:.0f} kcounts/s; plotted range, background included, is below 1600 kcounts/s")
check("4% needs 3200 kcounts/s", need == 3_200_000)
check("4% needs at least twice the largest rate in the plot", need >= 2 * FIG_AXIS_CAP)
check("even the top of the plot gives at most 2% per pulse", FIG_AXIS_CAP / c["rep"] <= F(2, 100))
check("4% needs 12.5 MHz instead of the stated 80 MHz", c["counts"] / c["raw"] == F(12_500_000))

print("== 5. Negative controls: each line must be rejected")


def reject(name, claim):
    check(f"rejected: {name}", not claim)


def variant(old, new):
    assert CARD.count(old) == 1
    return parse(CARD.replace(old, new))


reject("a card with 3200 kcounts/s is flagged", first_step_is_wrong(variant("500 kcounts/s", "3200 kcounts/s")))
reject("a card with 12.5 MHz is flagged", first_step_is_wrong(variant("80 MHz", "12.5 MHz")))
reject("a card with 0.6% is flagged", first_step_is_wrong(variant("4% efficiency", "0.6% efficiency")))
reject("0.625% is the 4% before rounding", F(35, 1000) <= raw <= F(45, 1000))
reject("applying the 30% correction once turns 0.625% into 4%", F(35, 1000) <= raw / c["det"] <= F(45, 1000))
reject("applying the 45% correction once turns 0.625% into 4%", F(35, 1000) <= raw / c["dip"] <= F(45, 1000))
both = raw / (c["det"] * c["dip"])
print(f"   both corrections together give {pct(both, 2)}; the card then applies the same 30% and 45% again")
reject("4% with both corrections already inside leaves 13% valid", round(100 * both) == 13)
reject("the corrected R/PL still rounds to 3", round(r1) == 3)

print()
if FAILED:
    print(f"{len(FAILED)} check(s) failed")
    print("RESULT: CHALLENGE NOT CONFIRMED")
    sys.exit(1)
print("RESULT: CHALLENGE CONFIRMED")
