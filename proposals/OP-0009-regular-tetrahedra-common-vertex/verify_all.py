#!/usr/bin/env python3
"""Exact local packing checks. No file, network, or third-party dependencies."""
import json
import sys
from fractions import Fraction as F
from itertools import combinations, product
from math import comb


class Rejected(ValueError):
    """An invalid certificate or an incorrect claimed bound."""


def require(ok, message):
    if not ok:
        raise Rejected(message)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    x, y, z = a
    u, v, w = b
    return (y*w - z*v, z*u - x*w, x*v - y*u)


def baseline():
    # Eight sign choices, then three cyclic shifts of four sign choices.
    a = [(1, 16, 25), (16, 25, 1), (25, 1, 16)]
    b = [(20, 263, 447), (21, -256, 451), (437, 3, 280)]
    cones = []
    for s, t, u in product((-1, 1), repeat=3):
        cones.append([[s*x, t*y, u*z] for x, y, z in a])
    for k in range(3):
        for s, u in product((-1, 1), repeat=2):
            vectors = [[s*x, y, u*z] for x, y, z in b]
            cones.append([v[k:] + v[:k] for v in vectors])
    return {"n": 20, "cones": cones}


def validate_cone(c):
    require(type(c) is list and len(c) == 3, "expected three rays")
    for v in c:
        require(type(v) is list and len(v) == 3, "expected a 3-vector")
        require(all(type(x) is int for x in v), "expected integer coordinates")
    q = dot(c[0], c[0])
    require(q > 0 and all(dot(v, v) == q for v in c), "bad squared length")
    require(all(2*dot(v, w) == q for v, w in combinations(c, 2)), "bad angle")
    require(dot(cross(c[0], c[1]), c[2]) != 0, "singular cone")
    return q


def separator(a, b):
    """Return a separating plane normal and whether it separates strictly.

    A nonzero feasible normal can be chosen on an extreme ray of the
    pointed cone of normals. Two independent constraints are tight there.
    Summing feasible candidates preserves weak signs and detects strictness.
    """
    rays = list(a) + [tuple(-x for x in v) for v in b]
    total = [0, 0, 0]
    for u, v in combinations(rays, 2):
        h = cross(u, v)
        if not any(h):
            continue
        d = [dot(h, r) for r in rays]
        if min(d) >= 0:
            sign = 1
        elif max(d) <= 0:
            sign = -1
        else:
            continue
        total = [x + sign*y for x, y in zip(total, h)]
    require(any(total), "overlapping interiors")
    # Recheck the returned witness directly on the original input.
    gap = min(min(dot(total, r) for r in a), -max(dot(total, r) for r in b))
    require(gap >= 0, "bad separating plane")
    return total, gap > 0


def unique_object(pairs):
    out = {}
    for key, value in pairs:
        require(key not in out, "duplicate key")
        out[key] = value
    return out


def invalid_constant(_):
    raise Rejected("nonfinite number")


def check(raw):
    try:
        obj = json.loads(raw, object_pairs_hook=unique_object, parse_constant=invalid_constant)
    except json.JSONDecodeError as exc:
        raise Rejected("invalid JSON") from exc
    require(type(obj) is dict and set(obj) == {"n", "cones"}, "bad fields")
    n, cones = obj["n"], obj["cones"]
    require(type(n) is int and 20 <= n <= 22, "bad count")
    require(type(cones) is list and len(cones) == n, "count mismatch")
    norms = [validate_cone(c) for c in cones]
    pairs = strict = 0
    for a, b in combinations(cones, 2):
        _, is_strict = separator(a, b)
        pairs += 1
        strict += int(is_strict)
    require(pairs == n*(n-1)//2, "incomplete pair check")
    return n, norms, pairs, strict


def atan_bounds(x, m=32):
    # Alternating series, even m terms give a lower bound.
    require(0 < x < 1 and m > 0 and m % 2 == 0, "atan series domain")
    lower = sum((-1)**k * x**(2*k+1) / (2*k+1) for k in range(m))
    return lower, lower + x**(2*m+1) / (2*m+1)


def asin_bounds(x, m=20):
    # Consecutive positive terms have ratio < x^2.
    require(0 < x < 1 and m > 0, "asin series domain")
    def term(k):
        return F(comb(2*k, k), 4**k * (2*k+1)) * x**(2*k+1)
    lower = sum(term(k) for k in range(m))
    return lower, lower + term(m) / (1-x*x)


def area_test(claim):
    # pi/4 = atan(1/2) + atan(1/3), by the tangent addition law.
    p, P = [4*(x+y) for x, y in zip(atan_bounds(F(1, 2)), atan_bounds(F(1, 3)))]
    b, B = asin_bounds(F(1, 3))
    # Spherical excess A = 3 acos(1/3) - pi = pi/2 - 3 asin(1/3).
    a, A = p/2 - 3*B, P/2 - 3*b
    require(0 < a < A, "invalid area interval")
    lo, hi = 4*p/A, 4*P/a
    require(type(claim) is int and claim < lo < hi < claim+1, "wrong area floor")
    return a, A, lo, hi


def bracket(lo, hi, places):
    scale = 10**places
    left = (lo * scale) // 1
    right = -((-hi * scale) // 1)
    def dec(z):
        u, v = divmod(z, scale)
        return f"{u}.{v:0{places}d}"
    return f"[{dec(left)}, {dec(right)}]"


def negative(label, reason, fn, arg):
    try:
        fn(arg)
    except Rejected as exc:
        if str(exc) != reason:
            raise RuntimeError(f"{label} failed for the wrong reason: {exc}") from exc
        print(f"REJECT {label} ({reason})")
        return
    raise RuntimeError(f"invalid control accepted: {label}")


def replay():
    n, norms, pairs, strict = check(json.dumps(baseline()))
    require(n == 20 and norms == [882]*8 + [269378]*12, "changed baseline")
    require(pairs == strict == 190, "expected 190 strict separations")
    print("PASS 20 cones, 8 with q=882 and 12 with q=269378")
    print("PASS 190/190 pairs strictly separated away from the origin")

    # Two regular tetrahedra sharing an entire face through the origin.
    a = [[3, 3, 0], [3, 0, 3], [0, 3, 3]]
    b = [a[0], a[1], [4, -1, -1]]
    validate_cone(a)
    validate_cone(b)
    h, strict = separator(a, b)
    require(not strict and all(dot(h, r) == 0 for r in a[:2]), "lost face contact")
    print("PASS shared face accepted by weak separation")

    a, A, lo, hi = area_test(22)
    require(F("22.79466514") < lo < hi < F("22.79466515"), "table mismatch")
    print("PASS solid angle in", bracket(a, A, 12), "steradians")
    print("PASS 4*pi/solid_angle in", bracket(lo, hi, 12), "with floor 22")
    negative("stronger area claim", "wrong area floor", area_test, 21)
    negative("rounded-up area claim", "wrong area floor", area_test, 23)

    def reject_obj(label, why, obj):
        negative(label, why, check, json.dumps(obj))

    obj = baseline()
    obj["n"] = 21
    reject_obj("20 presented as 21", "count mismatch", obj)
    obj["cones"].append(obj["cones"][0])
    reject_obj("duplicate as 21st", "overlapping interiors", obj)
    # (99,20,101) gives an exact small rotation after normalization.
    obj["cones"][-1] = [[99*x-20*y, 20*x+99*y, 101*z] for x, y, z in obj["cones"][0]]
    reject_obj("distinct rotated overlap", "overlapping interiors", obj)
    obj = baseline()
    obj["cones"][0][0][0] *= -1
    reject_obj("same length, wrong angle", "bad angle", obj)
    obj["cones"][0][0][0] = 0
    reject_obj("changed length", "bad squared length", obj)
    obj["cones"][0][0][0] = -1.0
    reject_obj("float coordinate", "expected integer coordinates", obj)
    obj["cones"][0][0][0] = True
    reject_obj("boolean coordinate", "expected integer coordinates", obj)
    obj["cones"][0][0].pop()
    reject_obj("short vector", "expected a 3-vector", obj)
    reject_obj("unrecognized claim", "bad fields", dict(baseline(), optimal=True))
    reject_obj("out of range", "bad count", dict(baseline(), n=23))
    negative("duplicate field", "duplicate key", check, '{"n":20,"n":21,"cones":[]}')
    negative("trailing data", "invalid JSON", check, json.dumps(baseline()) + "0")
    negative("nonfinite value", "nonfinite number", check, '{"n":NaN,"cones":[]}')
    print("PASS all controls. Certified 20 <= M <= 22. Cases 21 and 22 unresolved.")


def main(args):
    if args == []:
        replay()
    elif args == ["--emit"]:
        print(json.dumps(baseline(), separators=(",", ":")))
    elif args == ["--check"]:
        n, _, pairs, strict = check(sys.stdin.read())
        print(f"PASS M >= {n}, {pairs} pairs checked, {strict} strict. Feasibility only.")
    else:
        raise SystemExit("usage: python3 verify_all.py [--emit | --check]")


if __name__ == "__main__":
    try:
        main(sys.argv[1:])
    except (ValueError, RecursionError) as exc:
        raise SystemExit(f"FAIL {exc}") from exc
