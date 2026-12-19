#!/usr/bin/env python3
"""Exact arithmetic for a finite-band scattering control. No PDE decision oracle."""
import argparse
from fractions import Fraction as F
import json
from math import factorial
import re
import sys

# Values describe the fixed normalized shell profile in README.md.
EXAMPLE = {
    "model": "real-3d-unit-L2-shell-3-4",
    "claim": "born-zero-exact-forward-positive",
    "k_min": "1/2", "K": "1", "t": "1/10000000000000000",
    "transfer_radius": "2",
    "second_lower": "1/24", "second_upper": "1/3",
    "forward_lower": "1/48",
}
RATIONAL = re.compile(r"-?(?:0|[1-9][0-9]{0,79})(?:/[1-9][0-9]{0,79})?")


class Reject(ValueError):
    """A malformed or mathematically unsupported control certificate."""


def require(condition, reason):
    if not condition:
        raise Reject(reason)


def unique_pairs(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, "duplicate key")
        result[key] = value
    return result


def decode(raw):
    require(len(raw) <= 4096, "input too long")
    try:
        data = json.loads(raw, object_pairs_hook=unique_pairs)
    except (json.JSONDecodeError, RecursionError):
        raise Reject("invalid JSON") from None
    require(type(data) is dict and data.keys() == EXAMPLE.keys(), "wrong schema")
    require(data["model"] == EXAMPLE["model"], "wrong model")
    require(data["claim"] == EXAMPLE["claim"], "wrong claim")
    out = {}
    for name, value in data.items():
        if name in ("model", "claim"):
            continue
        require(type(value) is str and RATIONAL.fullmatch(value), "bad rational")
        out[name] = F(value)
        require(str(out[name]) == value, "noncanonical rational")
    return out


def profile_bounds():
    # g(r)=exp(-1/s), s=(r-3)(4-r). u^m exp(-u) <= m!.
    a, b = F(3), F(4)
    lo, hi = F(10, 3), F(11, 3)
    s_min = min((r-a)*(b-r) for r in (lo, hi))
    require(a < lo < hi < b and 1/s_min < 5, "inner shell exponent")
    volume_ratio = (b**3-a**3)/(hi**3-lo**3)
    require(volume_ratio < 4, "volume ratio")
    first = factorial(2)
    second = factorial(4) + 2*factorial(3) + 2*factorial(2)
    require(second + 2*first/a < 42, "radial Laplacian")
    # e < 3 and 3 < pi < 4. Normalizing cancels Fourier scale factors.
    weighted_l2 = 42 * 2 * 3**5
    l1 = 100000
    require(4*(1+weighted_l2) < l1, "L1 budget")
    op = 10000
    require(1 + F(l1, 12) < op, "resolvent budget")
    return l1, op


def check(raw):
    p = decode(raw)
    low, K, t = p["k_min"], p["K"], p["t"]
    require(0 < low < K, "invalid band")
    require(t != 0, "zero perturbation")
    radius = 2*K
    require(p["transfer_radius"] == radius, "wrong transfer radius")
    require(radius < 3, "no strict shell gap")
    # For 3 <= r <= 4, r^2-2Kr increases. Extremizers are collinear.
    d_min, d_max = 3*(3-radius), 4*(4+radius)
    require(p["second_lower"] == 1/d_max, "wrong quadratic lower bound")
    require(p["second_upper"] == 1/d_min, "wrong quadratic upper bound")
    l1, op = profile_bounds()
    rho = abs(t)*op
    require(rho < 1, "no contraction")
    error = abs(t)*l1*op**2/(1-rho)
    floor = 1/d_max - error
    require(floor > 0, "remainder too large")
    require(0 < p["forward_lower"] <= floor, "unsupported forward bound")
    return radius, 1/d_max, 1/d_min, error, floor, p["forward_lower"]


def bad_cases():
    def changed(**kwargs):
        return json.dumps(dict(EXAMPLE, **kwargs))

    return {
        "single-frequency": (changed(k_min="1"), "invalid band"),
        "zero-frequency": (changed(k_min="0"), "invalid band"),
        "zero-scale": (changed(t="0"), "zero perturbation"),
        "radius-K": (changed(transfer_radius="1"), "wrong transfer radius"),
        "shell-overlap": (changed(K="2", transfer_radius="4"), "no strict shell gap"),
        "gap-endpoint": (changed(K="3/2", transfer_radius="3"), "no strict shell gap"),
        "wrong-lower": (changed(second_lower="1/23"), "wrong quadratic lower bound"),
        "wrong-upper": (changed(second_upper="1/4"), "wrong quadratic upper bound"),
        "large-scale": (changed(t="1/10000"), "no contraction"),
        "loose-tail": (changed(t="1/100000000000000"), "remainder too large"),
        "no-tail": (changed(forward_lower="1/24"), "unsupported forward bound"),
        "false-counterexample": (changed(claim="exact-equality"), "wrong claim"),
        "wrong-model": (changed(model="complex-2d"), "wrong model"),
        "extra-key": (changed(extra="1"), "wrong schema"),
        "missing-key": (json.dumps({k: v for k, v in EXAMPLE.items() if k != "K"}),
                        "wrong schema"),
        "duplicate-key": ('{"K":"1",' + changed()[1:], "duplicate key"),
        "floating": (changed(t=1e-16), "bad rational"),
        "boolean": (changed(K=True), "bad rational"),
        "zero-denominator": (changed(t="1/0"), "bad rational"),
        "unreduced": (changed(k_min="2/4"), "noncanonical rational"),
        "malformed": ("{", "invalid JSON"),
    }


def report(raw):
    radius, lo, hi, error, floor, bound = check(raw)
    print("PASS  transfer radius =", radius, "< 3, first Born term zero")
    print("PASS  normalized forward quadratic coefficient in [{}, {}]".format(lo, hi))
    print("PASS  normalized higher-order error <=", error)
    print("PASS  4*pi*Re(A_tq(k,d,d))/t^2 >=", floor, ">=", bound, "> 0")


def self_test():
    print("Finite-band inverse scattering | exact rational controls")
    l1, op = profile_bounds()
    print("PASS  shell bounds L =", l1, "M =", op)
    report(json.dumps(EXAMPLE))
    # Independent instance, a different band and a negative perturbation.
    alt = dict(EXAMPLE, k_min="1/4", K="1/2", transfer_radius="1",
               t="-1/10000000000000000", second_lower="1/20",
               second_upper="1/6", forward_lower="1/25")
    check(json.dumps(alt))
    print("PASS  second band [1/4, 1/2], negative t")
    tests = bad_cases()
    for name, (raw, expected) in tests.items():
        try:
            check(raw)
        except Reject as error:
            require(str(error) == expected, "unexpected rejection for " + name)
            print("REJECT  {} | {}".format(name, error))
        else:
            raise Reject("false acceptance for " + name)
    print("PASS  2 positive cases and {} expected rejections".format(len(tests)))
    print("Scope: arithmetic for the shell control only. General injectivity remains open.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--example", action="store_true", help="emit the reference JSON")
    mode.add_argument("--check", action="store_true", help="check one JSON object on stdin")
    mode.add_argument("--negative", choices=sorted(bad_cases()),
                      help="run one false input directly, expecting exit 1")
    args = parser.parse_args()
    try:
        if args.example:
            print(json.dumps(EXAMPLE, indent=2))
        elif args.check:
            report(sys.stdin.read(4097))
        elif args.negative:
            report(bad_cases()[args.negative][0])
        else:
            self_test()
    except (ValueError, RecursionError) as error:
        print("FAIL  {}".format(error), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
