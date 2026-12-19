#!/usr/bin/env python3
"""Offline regression checks for the Chern-extremum question, Python 3.9+.

All topology tests use integer arithmetic. This is not an all-range solver.
The supplementary amplitude conventions and proof are described in README.md.
"""
import argparse
import os
import re
from pathlib import Path

for _key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[_key] = "1"

from bisect import bisect_left, bisect_right
from collections import defaultdict
from math import comb, isqrt, lcm


class Rejected(ValueError):
    pass


def require(condition, message):
    if not condition:
        raise Rejected(message)


# arXiv:2609.31437v1, main text p. 5 and Supplemental Material Table S3.
# Each row is (N, squared radius, number of representatives, max |C|).
BASELINE = (
    (1, 1, 1, 1), (2, 2, 2, 3), (3, 4, 3, 6), (4, 5, 4, 8),
    (5, 8, 5, 12), (6, 9, 6, 17), (7, 10, 7, 19), (8, 13, 8, 23),
    (9, 16, 9, 28), (10, 17, 10, 30), (11, 18, 11, 36),
    (12, 20, 12, 40), (13, 25, 14, 51),
)
# area(P1) = area(P2), area(P1+P2), Dfin, r, N0, eta.
RESIDUES = (
    (16, 64, 32, 4, 32, 4), (24, 96, 48, 7, 44, 5),
    (23, 94, 48, 5, 48, 5), (26, 112, 60, 7, 60, 7),
    (37, 154, 80, 12, 72, 8), (39, 158, 76, 8, 76, 8),
    (42, 180, 96, 12, 88, 8), (44, 184, 96, 8, 88, 4),
    (62, 264, 140, 19, 116, 7),
)

# (t, (Delta epsilon, Delta t...)) from the supplement in orbit order S206.
# Clear denominators separately for hybridization and mass by positive factors.
WITNESSES = (
    ((1,), (-1, 1)),                                       # SIII
    ((0, 1), (-2, 2, -1)),                                # SIV.C
    ((10, 8, 15), (2, 1, 2, -1)),                         # SV.C
    ((10, 8, 15, 13), (-1, 2, -1, 4, -1)),               # SVI.C
    ((10, 8, 15, 13, 20), (1, 1, -1, 5, 1, -1)),         # SVII.D
    ((10, 8, 15, 13, 15, 31), (97, 100, 41, 44, 23, -30, 37)),
    ((4, 4, 2, -3, 3, -9, -9), (-100, 13, -78, -42, -65, -40, -100, -15)),
    ((4, 3, 6, -3, -4, -6, -3, -8), (70, -39, -89, -58, -47, 19, -100, -67, -8)),
    ((4, 11, 11, 1, -9, 9, -4, -12, 20), (-100, 100, -18, -37, 8, -100, -67, -61, 35, -100)),
    ((2, 3, -7, -2, 6, -2, 9, 6, 12, 12), (12, 62, 50, 80, -16, -90, 100, 30, 7, -100, -72)),
    ((1, -1, 2, -2, 1, 1, -1, 2, 1000, -1, 700),
     (-439, 593, 488, 13, -430, 759, 1000, -258, 485, -654, -852, 30)),
    ((1, -1, 2, -2, 1, 1, -1, 2, 1000, -1, 550, 100),
     (-1000, -7, -966, -965, -8, -1000, -8, -781, -6, -630, -6, -172, -452)),
    ((-45403, -19553, 28490, 59832, -15738, -105543, -26678, 28297,
      -21597, -122262, 7106, -5110, -344782, 207704),
     (187330653, -172420439, 155703475, 174566102, -136595258, 121264600,
      -93636965, 85687853, -63191937, 56120392, -51951942, 20125796,
      34080315, -15910328, -17239480)),
)


def shells(limit):
    groups = defaultdict(list)
    for a in range(1, isqrt(limit) + 1):
        for b in range(a + 1):
            r = a*a + b*b
            if r <= limit:
                groups[r].append((a, b))
    reps = []
    for r in sorted(groups):
        reps.extend(sorted(groups[r], reverse=True))
        yield r, tuple(reps)


SHELLS = tuple(shells(25))


def validate_table(rows):
    require(len(rows) == len(SHELLS) == len(BASELINE), "need exactly 13 rows")
    for n, (row, (radius, reps)) in enumerate(zip(rows, SHELLS), 1):
        require(type(row) is tuple and len(row) == 4 and all(type(v) is int for v in row),
                "expected four integers per row")
        require(row[:3] == (n, radius, len(reps)), "wrong shell index, radius or orbit count")
        require(row[3] == BASELINE[n-1][3], "disagrees with reported maximum")


HEADINGS = (
    "Field", "Statement", "Best known result", "Why it matters",
    "How an answer can be checked", "Sources", "Materials", "Tools used",
    "AI trajectory", "Contributors", "Confirmation", "Credit consent",
)


def validate_markdown(doc):
    require(doc.startswith("# [New problem] "), "missing issue title prefix")
    sections = re.split(r"^### (.+)$", doc, flags=re.MULTILINE)
    require(tuple(sections[1::2]) == HEADINGS, "issue headings missing or out of order")
    fields = dict(zip(sections[1::2], sections[2::2]))
    require(all(value.strip() for value in fields.values()), "empty field")
    sources = fields["Sources"]
    for url in ("https://arxiv.org/abs/2609.31437v1",
                "https://arxiv.org/pdf/2609.31437v1",
                "https://arxiv.org/src/2609.31437v1/anc/SM-arxiv.pdf"):
        require("(" + url + ")" in sources, "missing primary source link")
    lines = [line for line in fields["Best known result"].splitlines() if line.startswith("|")]
    require(len(lines) == 5, "incomplete results table")
    keys = ("Shell $N$", r"Squared radius $\rho_N$", "Orbits in $D_N$", "Maximum $M_N$")
    require(lines[1] == "|" + "---|"*14, "table separator mismatch")
    columns = []
    for label, line in zip(keys, [lines[0]] + lines[2:]):
        parts = [s.strip() for s in line.split("|")]
        require(len(parts) == 16 and parts[0] == parts[-1] == "" and parts[1] == label,
                "table label or length mismatch")
        require(all(re.fullmatch("[0-9]+", x) for x in parts[2:-1]), "non-integer table cell")
        columns.append(tuple(map(int, parts[2:-1])))
    validate_table(tuple(zip(*columns)))


def area2(points):
    """Twice the area of the convex hull via two monotone chains."""
    def chain(seq):
        result = []
        for x, y in seq:
            while len(result) > 1:
                a, b = result[-2]
                c, d = result[-1]
                if (c-a)*(y-b) > (d-b)*(x-a):
                    break
                result.pop()
            result.append((x, y))
        return result[:-1]
    ordered = sorted(points)
    hull = chain(ordered) + chain(reversed(ordered))
    return sum(x*v - y*u for (x, y), (u, v) in zip(hull, hull[1:]+hull[:1]))


def verify_residues(n, reps, target):
    # The supplement uses support envelopes for N=5,6 and X+Y, X-Y thereafter.
    # In a mixed orbit, sine gives the sign of its nonzero frequency.
    p, q = set(), set()
    for a, b in reps:
        for u, v in ((a, b), (b, a)):
            for i in (-1, 1):
                for j in (-1, 1):
                    if n <= 6 or (i if u else 0) + (j if v else 0):
                        p.add((i*u, j*v))
                    if n <= 6 or (i if u else 0) - (j if v else 0):
                        q.add((i*u, j*v))
    pq = {(x+u, y+v) for x, y in p for u, v in q}
    area, total, finite, rank, physical, mismatches = RESIDUES[n-5]
    require((area2(p), area2(q), area2(pq)) == (2*area, 2*area, 2*total),
            "incorrect polygon areas")
    # The four boundary roots at N=10 and the ranks/counts are source inputs.
    require(total - 2*area - (4 if n == 10 else 0) == finite, "finite count mismatch")
    require(finite - 2*rank == physical - 2*mismatches == 2*target, "inconsistent bounds")


def check_area_bounds():
    for n, rho, _, target in BASELINE:
        displacements = {(i*x, j*y) for a, b in SHELLS[n-1][1]
                         for x, y in ((a, b), (b, a)) for i in (-1, 1) for j in (-1, 1)}
        twice_area = area2(displacements)
        require(twice_area >= 2*target, "inconsistent with S22")
        require((target > 2*rho) == (n == 13), "wrong shell for 2*rho violation")
        if n == 13:
            require(twice_area == 148, "wrong shell-13 area")


def harmonics(r, shift):
    """Integer-scaled Bernstein coefficients of cos(j k), sin(j k), j=0..r,
    with the same positive denominator cleared. No floating point."""
    d = 2*r
    scale = lcm(*(comb(d, i) for i in range(d+1)))
    cosines, sines = [], []
    for j in range(r+1):
        # u=1-s, v=s; e^(ik)=(-1)^shift * (-i)*(u+i v)^2/(u^2+v^2).
        real, imag = [0]*(d+1), [0]*(d+1)
        for b in range(2*j+1):
            phase = (b - j + 2*shift*j) % 4
            for t in range(r-j+1):
                i = b + 2*t
                mag = comb(2*j, b)*comb(r-j, t)*(scale//comb(d, i))
                (imag if phase % 2 else real)[i] += mag if phase < 2 else -mag
        cosines.append(real)
        sines.append(imag)
    return cosines, sines


def patch(reps, hopping, mass, sx, sy):
    r = max(a for a, b in reps)
    cx, tx = harmonics(r, sx)
    cy, ty = harmonics(r, sy)
    X, Y, M = [], [], []
    for i in range(2*r+1):
        xs, ys, ms = [], [], []
        for j in range(2*r+1):
            x = y = 0
            z = mass[0]*cx[0][i]*cy[0][j]
            for k, (a, b) in enumerate(reps):
                mult = 2 if b == 0 or a == b else 4           # S8
                h, m = mult*hopping[k], mult*mass[k+1]
                x += h*(tx[a][i]*cy[b][j] + tx[b][i]*cy[a][j])
                y += h*(cx[b][i]*ty[a][j] + cx[a][i]*ty[b][j])
                z += m*(cx[a][i]*cy[b][j] + cx[b][i]*cy[a][j])
            xs.append(x)
            ys.append(y)
            ms.append(z)
        X.append(xs)
        Y.append(ys)
        M.append(ms)
    return X, Y, M


def split_rows(matrix):
    # De Casteljau at 1/2. Multiply both halves by 2^degree.
    left, right = [], []
    for row in matrix:
        a, b = [], []
        while row:
            shift = len(row)-1
            a.append(row[0] << shift)
            b.append(row[-1] << shift)
            row = [x+y for x, y in zip(row, row[1:])]
        left.append(a)
        right.append(b[::-1])
    return left, right


def children(matrix):
    for half in split_rows(matrix):
        for quarter in split_rows(zip(*half)):
            yield list(zip(*quarter))


def tiles(polys, x, y, size):
    for i, mat in enumerate(polys, 1):
        if all(min(row) > 0 for row in mat):
            yield x, y, size, i
            return
        if all(max(row) < 0 for row in mat):
            yield x, y, size, -i
            return
    require(size > 1, "strict gap not certified within depth limit")
    h = size//2
    for k, sub in enumerate(zip(*(children(mat) for mat in polys))):
        yield from tiles(sub, x+(k%2)*h, y+(k//2)*h, h)


def signed_degree(cells, period):
    """Dual faces around all tiling vertices, including seams and T-junctions."""
    horizontal, vertical = defaultdict(set), defaultdict(set)
    for x, y, h, label in cells:
        for u in (x, x+h):
            for v in (y, y+h):
                horizontal[v % period].update((u, u % period))
                vertical[u % period].update((v, v % period))
    for lines in (horizontal, vertical):
        for k in lines:
            lines[k] = sorted(lines[k] | {period} if 0 in lines[k] else lines[k])
    stars = defaultdict(lambda: [0]*4)    # quadrants NE, NW, SW, SE

    def set_label(u, v, quadrant):
        star = stars[u % period, v % period]
        require(star[quadrant] == 0, "overlapping tiles")
        star[quadrant] = label

    for x, y, h, label in cells:
        set_label(x, y, 0)
        set_label(x+h, y, 1)
        set_label(x+h, y+h, 2)
        set_label(x, y+h, 3)
        for v, i in ((y, 0), (y+h, 2)):
            line = horizontal[v % period]
            for u in line[bisect_right(line, x):bisect_left(line, x+h)]:
                set_label(u, v, i)
                set_label(u, v, i+1)
        for u, i in ((x, 3), (x+h, 1)):
            line = vertical[u % period]
            for v in line[bisect_right(line, y):bisect_left(line, y+h)]:
                set_label(u, v, i)
                set_label(u, v, (i+1) % 4)

    counts = defaultdict(int)
    for a, b, c, d in stars.values():
        labels = {a, b, c, d}
        require(0 not in labels and all(-i not in labels for i in labels),
                "incomplete star or opposite signs on a common point")
        for tri in ((a, b, c), (a, c, d)):
            if len(set(tri)) < 3:
                continue
            i, j, k = tri
            parity = 1 if (abs(j)-abs(i)) % 3 == 1 else -1
            counts[tuple(sorted(tri, key=abs))] += parity*(i*j*k//6)
    # All eight oriented facets of the octahedron must have the same coefficient.
    values = {counts[i, j, k] for i in (-1, 1) for j in (-2, 2) for k in (-3, 3)}
    require(len(values) == 1, "octahedron facet degrees disagree")
    return values.pop()


def certify(n, hopping, mass, depth=24):
    require(type(n) is int and 1 <= n <= len(SHELLS), "unknown shell")
    reps = SHELLS[n-1][1]
    require(len(hopping) == len(reps) and len(mass) == 1+len(reps), "wrong amplitude count")
    require(all(type(z) is int for z in (*hopping, *mass)), "integer amplitudes required")
    unit = 1 << depth
    cells = []
    for i in (0, 1):
        for j in (0, 1):
            polys = patch(reps, hopping, mass, i, j)
            cells.extend(tiles(polys, i*unit, j*unit, unit))
    return signed_degree(cells, 2*unit), len(cells)


def reject(name, reason, action):
    try:
        action()
    except Rejected as exc:
        require(str(exc) == reason, "unexpected failure in " + name)
        print("REJECT", name, "-", exc)
        return
    raise RuntimeError("negative control was accepted: " + name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--proposal", type=Path, help="also check the local issue draft")
    args = parser.parse_args()
    validate_table(BASELINE)
    require(len(WITNESSES) == len(SHELLS) and len(RESIDUES) == 9, "incomplete source data")
    require(SHELLS[-1][1][-2:] == ((5, 0), (4, 3)), "wrong final orbits")
    print("PASS 13 shells through squared radius 25, including (5,0) and (4,3)")
    check_area_bounds()
    print("PASS S22 consistency: shell 13 gives 2*rho=50 < 51 < area=74")
    for n, _, _, target in BASELINE[4:]:
        verify_residues(n, SHELLS[n-1][1], target)
    print("PASS N=5..13 support areas and Table S3 arithmetic (ranks and root counts supplied)")
    print(" N  rho  orbits  reported  certified |degree|  tiles")
    for n, rho, count, target in BASELINE:
        deg, size = certify(n, *WITNESSES[n-1])
        print(f"{n:2d}  {rho:3d}  {count:6d}  {target:8d}  {abs(deg):18d}  {size:5d}")
        require(deg == target, "witness degree mismatch for N=" + str(n))
    require(certify(1, (1,), (-1, 1))[0] == 1, "orientation convention")
    require(certify(2, (0, 1), (2, -2, 1))[0] == -3, "mass reversal")
    require(certify(1, (0,), (1, 0))[0] == 0, "constant gapped band")
    print("PASS signed N=1, reversed N=2 and constant-mass controls")
    reject("missing row", "need exactly 13 rows", lambda: validate_table(BASELINE[:-1]))
    for row, why, msg in (
        ((13, 25, 14, 50), "2*rho ceiling", "disagrees with reported maximum"),
        ((13, 25, 13, 51), "merged orbits", "wrong shell index, radius or orbit count"),
        ((13, 25, 14, 51.0), "float entry", "expected four integers per row"),
        ((13, 25, 51), "short row", "expected four integers per row"),
    ):
        reject(why, msg, lambda: validate_table(BASELINE[:-1]+(row,)))
    reject("truncated hopping", "wrong amplitude count",
           lambda: certify(13, WITNESSES[-1][0][:-1], WITNESSES[-1][1]))
    reject("gap closing at Gamma", "strict gap not certified within depth limit",
           lambda: certify(1, (1,), (-4, 1), depth=6))
    reject("trivial replacement for N=2", "false witness",
           lambda: require(abs(certify(2, (0, 1), (1, 0, 0))[0]) == 3, "false witness"))
    print("PASS 13 gapped witnesses and 8 expected rejections")
    if args.proposal:
        doc = args.proposal.read_text(encoding="utf-8")
        validate_markdown(doc)
        print("PASS issue title, 12 headings, primary links and 52 table entries")
        reject("missing Sources heading", "issue headings missing or out of order",
               lambda: validate_markdown(doc.replace("### Sources", "### Further reading")))
        reject("changed paper ID", "missing primary source link",
               lambda: validate_markdown(doc.replace("2609.31437v1", "wrong-id")))
        reject("edited maximum", "disagrees with reported maximum",
               lambda: validate_markdown(doc.replace("| 40 | 51 |", "| 40 | 50 |")))
        print("PASS 3 expected draft rejections")
    print("Scope: lower bounds and baseline checks only. No universal upper bound verified.")


if __name__ == "__main__":
    main()
