#!/usr/bin/env python3
"""Check exact exclusions for the shifted Fourier circle. See README.md."""
import json
import re
import sys
from fractions import Fraction as Q

if not __debug__:
    raise SystemExit("Refusing optimized Python. Run with assertions enabled.")


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def rational(x):
    if type(x) is int:
        require(abs(x) < 10**100, "integer exceeds 100 digits")
        return Q(x)
    require(type(x) is str and re.fullmatch(r"-?(?:0|[1-9][0-9]{0,99})(?:/[1-9][0-9]{0,99})?", x),
            "expected an integer or a rational string with positive denominator")
    return Q(x)


def vector(x):
    require(type(x) is list and len(x) == 2, "expected a pair")
    return tuple(map(rational, x))


def unique_keys(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, "duplicate key")
        result[key] = value
    return result


def dot(u, v):
    return u[0]*v[0] + u[1]*v[1]


def sub(u, v):
    return u[0]-v[0], u[1]-v[1]


def det(u, v):
    return u[0]*v[1] - u[1]*v[0]


def width(hull, normal):
    require(dot(normal, normal) == 1, "normal must have length one")
    require(type(hull) is list and len(hull) >= 3, "need at least three hull points")
    points = list(map(vector, hull))
    base = points[0]
    direction = next((sub(p, base) for p in points if p != base), (0, 0))
    require(any(det(direction, sub(p, base)) for p in points), "degenerate hull")
    values = [dot(p, normal) for p in points]
    return max(values) - min(values)


def margins(c, k, e, w):
    # All frequencies here are in units of pi. No square roots are evaluated.
    b = k*k - dot(c, c)
    a = abs(dot(c, e))
    return b*w*w - 2*a*w - 1, (b + a*a)*w*w - 4


def square_order(p):
    # On (-1,1)^2 each nonzero integer coordinate contributes a simple zero.
    return sum(t != 0 and t.denominator == 1 for t in p)


def check(raw):
    """Return whether an exclusion is certified, together with the evidence."""
    require(len(raw) <= 65536, "input exceeds 65536 characters")
    obj = json.loads(raw, object_pairs_hook=unique_keys)
    common = {"center", "radius"}
    require(type(obj) is dict and set(obj) in (common | {"normal", "hull"},
                                               common | {"square_probe"}),
            "unexpected fields")
    c, k = vector(obj["center"]), rational(obj["radius"])
    require(k > 0 and 0 < dot(c, c) < k*k, "require 0 < |center| < radius")
    if "square_probe" in obj:
        p = vector(obj["square_probe"])
        r = sub(p, c)
        require(dot(r, r) == k*k, "probe is off the circle")
        order = square_order(p)
        return order == 0, f"square zero order={order}"
    e = vector(obj["normal"])
    w = width(obj["hull"], e)
    single, pair = margins(c, k, e, w)
    return min(single, pair) <= 0, f"width={w} S={single} P={pair}"


def trial(obj):
    return check(json.dumps(obj))


def cross_check():
    # Prescribe the two signed circle roots a +/- m before computing margins.
    count = 0
    for m in range(2, 10):
        for a in range(m):
            # k^2 - (m^2 + y^2) = 0 via a scaled 3-4-5 triple.
            c, k, e = (Q(a), Q(3*m, 4)), Q(5*m, 4), (1, 0)
            for n in range(1, 21):
                w = Q(n, 12)
                s, p = margins(c, k, e, w)
                assert s == (w*(m-a)-1)*(w*(m+a)+1)
                assert p == (w*m-2)*(w*m+2)
                count += 1
    return count


def self_test():
    print("Scope: exact necessary conditions and exclusion certificates only.")
    print("No finite pass certifies vanishing on an entire circle.")
    # A purely imaginary point on the complex circle for |c| >= k.
    for c, k, y in [((5, 0), 3, (0, 4)), ((3, 4), 5, (0, 0))]:
        assert dot(c, c) - dot(y, y) == k*k and dot(c, y) == 0
    print("PASS imaginary-frequency geometry: exterior and equality")
    # Both crossings lie on both circles and have independent radius vectors.
    c, k = (3, 0), 5
    for p in [(0, 4), (0, -4)]:
        r, s = sub(p, c), sub(p, (-3, 0))
        assert dot(r, r) == dot(s, s) == k*k and abs(det(r, s)) == 24
    print("PASS real crossings: (0,+/-4), absolute determinant 24")
    print("PASS exact margin factorizations:", cross_check(), "cases")

    box = {"center": [3, 0], "radius": 5, "normal": [1, 0],
           "hull": [[0, 0], ["1/2", 0], ["1/2", "1/2"], [0, "1/2"]]}
    oblique = dict(box, normal=["3/5", "4/5"],
                   hull=[[0, 0], ["4/15", "16/45"], [-4, 3]])
    for name, obj, expected in [
        ("axial", box, "width=1/2 S=0 P=9/4"),
        ("transverse", dict(box, normal=[0, 1]), "width=1/2 S=3 P=0"),
        ("oblique", oblique, "width=4/9 S=227/405 P=-404/2025"),
    ]:
        assert trial(obj) == (True, expected)
        print("PASS excluded", name, expected)

    square = {"center": [1, -1], "radius": 2, "square_probe": ["11/5", "3/5"]}
    assert trial(square) == (True, "square zero order=0")
    assert square_order(vector([0, 0])) == 0
    for sign in [-1, 1]:
        p = vector([sign, sign])
        plus, minus = sub(p, (1, -1)), sub(p, (-1, 1))
        assert dot(plus, plus) == dot(minus, minus) == 4 and abs(det(plus, minus)) == 4
        assert trial(dict(square, square_probe=[sign, sign])) == (False, "square zero order=2")
    print("PASS square: two double zeros, nonzero probe (11/5,3/5)")
    print("EXPECTED FAIL claim: double zeros alone imply circle vanishing")

    wider = dict(box, hull=[[0, 0], ["501/1000", 0], [0, 1]])
    assert trial(wider)[0] is False
    print("EXPECTED FAIL claim: width 501/1000 still excludes by the axial test")
    for name, raw, reason in [
        ("wrong radius", json.dumps(dict(square, radius=3)), "off the circle"),
        ("zero shift", json.dumps(dict(box, center=[0, 0])), "center"),
        ("boundary shift", json.dumps(dict(box, radius=3)), "center"),
        ("nonunit normal", json.dumps(dict(box, normal=[1, 1])), "length one"),
        ("collinear", json.dumps(dict(box, hull=[[0, 0], [1, 2], [2, 4]])), "degenerate"),
        ("bad denominator", json.dumps(dict(box, radius="5/0")), "positive denominator"),
        ("float", json.dumps(dict(box, radius=5.0)), "integer"),
        ("boolean", json.dumps(dict(box, radius=True)), "integer"),
        ("oversize integer", json.dumps(dict(box, radius=10**100)), "100 digits"),
        ("extra field", json.dumps(dict(box, answer="yes")), "fields"),
        ("duplicate key", '{"radius":5,"radius":4}', "duplicate"),
    ]:
        try:
            check(raw)
        except ValueError as exc:
            assert reason in str(exc), (name, exc)
            print("EXPECTED FAIL", name, "-", exc)
        else:
            raise AssertionError(f"accepted mutation {name}")
    print("PASS all baseline and negative controls")


def main():
    if len(sys.argv) == 1:
        self_test()
        return 0
    if sys.argv[1:] != ["--check"]:
        print("Usage: python3 -IS verify_all.py [--check < input.json]", file=sys.stderr)
        return 2
    try:
        excluded, detail = check(sys.stdin.read(65537))
    except (ValueError, RecursionError) as exc:
        print("INVALID", exc)
        return 2
    print("EXCLUDED" if excluded else "INCONCLUSIVE", detail)
    return 0 if excluded else 1


if __name__ == "__main__":
    sys.exit(main())
