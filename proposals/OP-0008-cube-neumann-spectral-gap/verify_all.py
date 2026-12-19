#!/usr/bin/env python3
"""Offline exact checks for the Neumann cube proposal. Python 3.8+, stdlib."""
import itertools
import json
import math
import re
import sys
from fractions import Fraction as F
from pathlib import Path


class Rejected(ValueError):
    pass


def require(ok, message):
    if not ok:
        raise Rejected(message)


def rational(s):
    # One representation per rational. No float conversions or huge exponents.
    require(type(s) is str and len(s) <= 65 and
            re.fullmatch(r"-?(?:0|[1-9][0-9]*)(?:/[1-9][0-9]*)?", s),
            "expected a rational string")
    q = F(s)
    require(str(q) == s, "use a reduced rational")
    return q


def box(record):
    require(set(record) == {"kind", "sides", "multiplicity", "ratio_power"},
            "wrong box fields")
    raw = record["sides"]
    require(type(raw) is list and 3 <= len(raw) <= 32, "expected 3 to 32 sides")
    sides = [rational(x) for x in raw]
    require(min(sides) > 0, "nonpositive length")
    # Products of one-dimensional Neumann modes have nonnegative
    # multi-indices. The zero mode is excluded. Only unit vectors can win.
    levels = [1 / (x * x) for x in sides]  # in units of pi^2
    first = min(levels)
    m = levels.count(first)
    require(type(record["multiplicity"]) is int and record["multiplicity"] == m,
            "wrong multiplicity")
    d = len(sides)
    ratio = math.prod(sides)**2 * first**d
    require(rational(record["ratio_power"]) == ratio, "wrong normalized power")
    require(ratio <= 1 and (ratio == 1) == (m == d), "box inequality failed")
    return "box d={} multiplicity={} ratio_power={} {}".format(
        d, m, ratio, "equality" if ratio == 1 else "strict")


def vec(raw):
    require(type(raw) is list and len(raw) == 3, "expected a 3-vector")
    return tuple(map(rational, raw))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def cross(a, b):
    x, y, z = a
    u, v, w = b
    return y*w - z*v, z*u - x*w, x*v - y*u


def faces(points):
    """Compare the full supporting-plane incidence table to the binary cube."""
    require(len(set(points)) == 8, "repeated vertex")
    found = set()
    for a, b, c in itertools.combinations(points, 3):
        normal = cross(sub(b, a), sub(c, a))
        if not any(normal):
            continue
        h = [dot(normal, sub(p, a)) for p in points]
        require(any(h), "coplanar vertices")
        if min(h) == 0 or max(h) == 0:
            found.add(frozenset(i for i in range(8) if h[i] == 0))
    cycles = []
    for bit in (1, 2, 4):
        u, v = [i for i in (1, 2, 4) if i != bit]
        for start in (0, bit):
            cycles.append((start, start ^ u, start ^ u ^ v, start ^ v))
    require(found == set(map(frozenset, cycles)), "wrong cube incidences")
    return cycles


def hexahedron(record):
    require(set(record) == {"kind", "vertices", "direction", "volume", "upper_cubed"},
            "wrong hexahedron fields")
    raw = record["vertices"]
    require(type(raw) is list and len(raw) == 8, "expected eight vertices")
    points = list(map(vec, raw))
    a = vec(record["direction"])
    require(any(a), "zero direction")
    cycles = faces(points)
    center = tuple(sum(row) / 8 for row in zip(*points))
    volume = m1 = m2 = F(0)
    for i, j, k, ell in cycles:
        for indices in ((i, j, k), (i, k, ell)):
            p, q, r = [sub(points[t], center) for t in indices]
            weight = abs(dot(p, cross(q, r))) / 6
            require(weight > 0, "degenerate tetrahedron")
            # Exact first and second moments of a.x on a tetrahedron.
            vals = [dot(a, center)] + [dot(a, points[t]) for t in indices]
            volume += weight
            m1 += weight * sum(vals) / 4
            m2 += weight * (sum(vals)**2 + dot(vals, vals)) / 20
    require(rational(record["volume"]) == volume, "wrong volume")
    variance = m2 / volume - (m1 / volume)**2
    require(variance > 0, "nonpositive variance")
    upper = volume**2 * (dot(a, a) / variance)**3
    require(rational(record["upper_cubed"]) == upper, "wrong upper bound")
    # A sufficient test only. A large trial quotient cannot refute the claim.
    require(upper < 9**3, "inconclusive trial bound")
    return "hexahedron V={} upper_cubed={} < 729 strict".format(volume, upper)


def unique_keys(pairs):
    data = dict(pairs)
    require(len(data) == len(pairs), "duplicate key")
    return data


def no_float(_):
    raise Rejected("floating-point or nonfinite number")


def check(raw):
    require(len(raw) <= 8192, "record too large")
    try:
        data = json.loads(raw, object_pairs_hook=unique_keys,
                          parse_float=no_float, parse_constant=no_float)
    except Rejected:
        raise
    except (ValueError, RecursionError) as error:
        raise Rejected("invalid JSON") from error
    require(type(data) is dict, "expected an object")
    if data.get("kind") == "box":
        return box(data)
    if data.get("kind") == "hexahedron":
        return hexahedron(data)
    raise Rejected("unknown kind")


def draft_check(md):
    """Lint this local draft. Does not evaluate content or human consent."""
    require(md.startswith("# [New problem] "), "wrong issue type")
    headers = ["Field", "Statement", "Best known result", "Why it matters",
               "How an answer can be checked", "Sources", "Materials", "Tools used",
               "AI trajectory", "Contributors", "Confirmation", "Credit consent"]
    parts = re.split(r"^### (.+)$", md, flags=re.M)
    require(parts[1::2] == headers, "wrong heading sequence")
    sections = dict(zip(headers, parts[2::2]))
    require(all(s.strip() for s in sections.values()), "empty section")
    for paper in ("2610.30463v1", "2609.02784v1"):
        require("https://arxiv.org/pdf/" + paper + "#page=" in sections["Sources"],
                "missing pinned PDF")
    require(r"V^{2/d}\mu_1(\Omega)\le \pi^2" in sections["Statement"],
            "missing normalized inequality")


def draft_tests():
    path = Path(__file__).with_name("proposal.md")
    if not path.is_file():
        print("SKIP optional draft lint | no adjacent proposal.md")
        return
    md = path.read_text(encoding="utf-8")
    draft_check(md)
    print("PASS local draft | title, 12 headings, pinned PDFs, normalized inequality")
    for before, after, reason in [
        ("### Field", "### Topic", "wrong heading sequence"),
        ("2610.30463v1", "2610.30462v1", "missing pinned PDF"),
        (r"V^{2/d}", r"V^{1/d}", "missing normalized inequality"),
    ]:
        try:
            draft_check(md.replace(before, after))
        except Rejected as error:
            require(str(error) == reason, "unexpected draft error")
            print("EXPECTED REJECT mutated draft |", reason)
        else:
            raise Rejected("accepted mutated draft")
    print("PASS 3 draft negative controls")


def suite():
    unit = dict(kind="box", sides=["1"] * 3, multiplicity=3, ratio_power="1")
    short = dict(unit, sides=["1", "1", "2"], multiplicity=1, ratio_power="1/16")
    # Horizontal cross section of side 2 - z/3 for 0 <= z <= 3.
    frustum = dict(kind="hexahedron", direction=["0", "0", "1"],
                   volume="7", upper_cubed="2951578112000/17964142659",
                   vertices=[["-1", "-1", "0"], ["1", "-1", "0"],
                             ["-1", "1", "0"], ["1", "1", "0"],
                             ["-1/2", "-1/2", "3"], ["1/2", "-1/2", "3"],
                             ["-1/2", "1/2", "3"], ["1/2", "1/2", "3"]])
    print("Neumann cube | exact baseline and certificate tests")
    good = [unit, dict(unit, sides=["7/3"] * 4, multiplicity=4), short,
            dict(short, sides=["2", "1", "2"], multiplicity=2, ratio_power="1/4"),
            dict(short, sides=["4/5", "8/5", "4/5"]), frustum]
    # Rotate (swap x,z), dilate by 2, translate, and rescale the trial vector.
    transformed = [[str(2*F(z)+3), str(2*F(y)-1), str(2*F(x))]
                   for x, y, z in frustum["vertices"]]
    good.append(dict(frustum, vertices=transformed, direction=["-5", "0", "0"],
                     volume="56"))
    for record in good:
        print("PASS", check(json.dumps(record)))
    # Independently enumerate low cosine modes, including mixed modes.
    # A mode with any index >= 3 costs >= 9 / max(side)^2.
    count = 0
    for d in (3, 4):
        for sides in itertools.product((1, 2, 3), repeat=d):
            terms = [[F(k*k, length*length) for k in range(3)] for length in sides]
            values = [sum(m) for m in itertools.product(*terms) if any(m)]
            level = min(values)
            require(level == F(1, max(sides)**2) and
                    values.count(level) == sides.count(max(sides)), "mode mismatch")
            ratio = F(math.prod(sides), max(sides)**d)**2
            check(json.dumps(dict(unit, sides=list(map(str, sides)),
                                  multiplicity=values.count(level), ratio_power=str(ratio))))
            count += 1
    print("PASS independent mode enumeration on {} boxes".format(count))

    pts = frustum["vertices"]
    corners = [[str((i >> j) & 1) for j in range(3)] for i in range(8)]
    bad = [
        ("false cube value", dict(unit, ratio_power="1/2"), "wrong normalized power"),
        ("false equality", dict(short, ratio_power="1"), "wrong normalized power"),
        ("lost degeneracy", dict(unit, multiplicity=1), "wrong multiplicity"),
        ("wrong dimension", dict(unit, sides=["1", "1"]), "expected 3 to 32 sides"),
        ("flat box", dict(unit, sides=["0", "1", "1"]), "nonpositive length"),
        ("boolean count", dict(short, multiplicity=True), "wrong multiplicity"),
        ("noncanonical value", dict(unit, ratio_power="2/2"), "use a reduced rational"),
        ("invalid denominator", dict(unit, ratio_power="1/0"), "expected a rational string"),
        ("float", dict(unit, ratio_power=1.0), "floating-point or nonfinite number"),
        ("extra field", dict(unit, solved=True), "wrong box fields"),
        ("duplicate key", '{"kind":"box","kind":"box"}', "duplicate key"),
        ("malformed JSON", "{", "invalid JSON"),
        ("missing corner", dict(frustum, vertices=pts[:-1]), "expected eight vertices"),
        ("repeated point", dict(frustum, vertices=pts[:-1]+[pts[0]]), "repeated vertex"),
        ("warped top", dict(frustum, vertices=pts[:-1]+[["1/2", "1/2", "4"]]),
         "wrong cube incidences"),
        ("wrong labeling", dict(frustum, vertices=[pts[1], pts[0]]+pts[2:]),
         "wrong cube incidences"),
        ("constant test", dict(frustum, direction=["0"] * 3), "zero direction"),
        ("forged volume", dict(frustum, volume="8"), "wrong volume"),
        ("forged quotient", dict(frustum, upper_cubed="164"), "wrong upper bound"),
        ("upper bound used backwards", dict(frustum, vertices=corners, volume="1",
                                             upper_cubed="1728"), "inconclusive trial bound"),
    ]
    for label, example, expected in bad:
        raw = example if isinstance(example, str) else json.dumps(example)
        try:
            check(raw)
        except Rejected as error:
            require(str(error) == expected, "{} failed for a different reason: {}".format(label, error))
            print("EXPECTED REJECT {} | {}".format(label, error))
        else:
            raise Rejected("incorrectly accepted " + label)
    print("PASS {} fixtures, {} enumerated boxes, {} negative controls".format(
        len(good), count, len(bad)))
    draft_tests()
    print("Scope: exact examples and format checks only. No global proof or disproof.")


def main():
    try:
        if len(sys.argv) == 1:
            suite()
        elif sys.argv[1:] == ["--check"]:
            print("PASS", check(sys.stdin.buffer.read(8193)))
        else:
            print("usage: python3 verify_all.py [--check]", file=sys.stderr)
            return 2
    except Rejected as error:
        print("REJECT", error, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
