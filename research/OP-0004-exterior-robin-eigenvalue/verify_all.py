#!/usr/bin/env python3
"""Certify exterior-disk second Robin levels with rational arithmetic.

No arguments replays the examples and failing controls. An individual check is
    verify_all.py --check R alpha x_lo x_hi E_lo E_hi
See README.md for the moment inequalities and the precise scope.
"""

import re
import sys
from fractions import Fraction

if not __debug__:
    raise RuntimeError("Replay without -O or -OO")

DEPTH = 96
SCOPE = ("Scope: exterior disk baseline and certificate format only. "
         "The general shape inequality requires a proof or counterexample.")


class Rejected(ValueError):
    """A failed check need not imply that the proposed interval is false."""


def rational(token):
    if len(token) > 48 or not re.fullmatch(r"-?[0-9]+(?:\.[0-9]+|/[1-9][0-9]*)?", token):
        raise Rejected("invalid rational")
    return Fraction(token)


def bessel_bounds(x):
    """Bound F(x) = x K_0(x)/K_1(x) by bracketing a ratio of moments."""
    if x <= 0:
        raise Rejected("x must be positive")
    lo, hi = Fraction(0), Fraction(1)  # 0 < M_(N+1) / M_N < 1
    for n in reversed(range(DEPTH)):
        a = 2 * n + 1
        b = 4 * n + 4 + 4 * x
        c = 2 * n + 3
        # r -> a/(b-c*r) is increasing on [0,1], with b-c > a.
        lo, hi = a / (b - c * lo), a / (b - c * hi)
        if not 0 < lo < hi < 1:
            raise ArithmeticError("moment interval invariant failed")
    return 2*x*x / (2*x + 1 - lo), 2*x*x / (2*x + 1 - hi)


def check(fields):
    if len(fields) != 6:
        raise Rejected("expected R alpha x_lo x_hi E_lo E_hi")
    radius, alpha, left, right, low, high = map(rational, fields)
    if radius <= 0:
        raise Rejected("radius must be positive")
    target = -alpha * radius - 1
    if target <= 0:
        if (left, right, low, high) != (0, 0, 0, 0):
            raise Rejected("zero level requires four zeros")
        return "zero"
    if not 0 < left < right:
        raise Rejected("invalid positive root bracket")
    if not low < high < 0:
        raise Rejected("invalid negative energy bracket")
    if bessel_bounds(left)[1] >= target:
        raise Rejected("left endpoint not certified below target")
    if bessel_bounds(right)[0] <= target:
        raise Rejected("right endpoint not certified above target")
    if low > -(right / radius)**2 or high < -(left / radius)**2:
        raise Rejected("energy does not enclose transformed bracket")
    return "negative"


UNIT = "1 -2 1.331579218358 1.331579218359 -1.773103214766 -1.773103214762"
SCALED = "2 -1 1.331579218358 1.331579218359 -0.443275803692 -0.443275803690"
EXAMPLES = (
    ("zero", "2 -1/2 0 0 0 0"),
    ("zero", "1 -3/4 0 0 0 0"),
    ("negative", "1 -5/4 0.461986557916 0.461986557917 -0.213431579696 -0.213431579695"),
    ("negative", UNIT),
    ("negative", SCALED),
    ("negative", "1 -5 4.430300748328 4.430300748329 -19.627564720645 -19.627564720635"),
)

# Each mutation must trigger its intended test, not just any exception.
CONTROLS = (
    ("wrong sign of coupling", UNIT.replace("-2 ", "2 "), "zero level requires four zeros"),
    ("spurious threshold mode", UNIT.replace("-2 ", "-1 "), "zero level requires four zeros"),
    ("missed negative mode", "1 -2 0 0 0 0", "invalid positive root bracket"),
    ("bracket too far right", "1 -2 1.34 1.35 -2 -1", "left endpoint not certified below target"),
    ("bracket too far left", "1 -2 1.31 1.32 -2 -1", "right endpoint not certified above target"),
    ("omitted radius scaling", UNIT.replace("1 -2 ", "2 -1 "), "energy does not enclose transformed bracket"),
    ("wrong energy sign", "1 -2 1.33 1.34 1 2", "invalid negative energy bracket"),
    ("nonpositive radius", "0 -2 0 0 0 0", "radius must be positive"),
    ("extra field", UNIT + " 0", "expected R alpha x_lo x_hi E_lo E_hi"),
    ("nonfinite input", "1 NaN 0 0 0 0", "invalid rational"),
    ("zero denominator", "1 -1/0 0 0 0 0", "invalid rational"),
)


def replay():
    print("Exact disk checks, moment depth", DEPTH)
    print("Fields: R alpha x_lo x_hi E_lo E_hi")
    for expected, row in EXAMPLES:
        result = check(row.split())
        if result != expected:
            raise AssertionError(row)
        print("PASS", result, row)
    for label, row, reason in CONTROLS:
        try:
            check(row.split())
        except Rejected as exc:
            if str(exc) != reason:
                raise AssertionError(label) from exc
            print("REJECT", label, "-", reason)
        else:
            raise AssertionError("accepted bad control: " + label)
    print(f"PASS {len(EXAMPLES)} baselines and {len(CONTROLS)} negative controls")


def main(args):
    print(SCOPE)
    if not args:
        replay()
    elif args[0] == "--check":
        try:
            result = check(args[1:])
        except Rejected as exc:
            print("REJECT", exc)
            return 1
        print("PASS", result, *args[1:])
    else:
        print("usage: verify_all.py [--check R alpha x_lo x_hi E_lo E_hi]", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
