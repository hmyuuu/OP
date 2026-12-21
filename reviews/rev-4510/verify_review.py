#!/usr/bin/env python3
"""Independent, offline checks for PC-90518. Python >=3.9, standard library.

python3 -ISB verify_review.py
python3 -ISB verify_review.py --pinned-dir PATH

The second form checks the five core files and replays the hash-pinned
submission from a disposable directory. Never fetches anything. The finite
checks supplement the proof in review.md. They do not prove a limit.
"""
import argparse
from collections import Counter, defaultdict
import hashlib
from itertools import product
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile


REVISION = "99e1253ff3815fef9b1d4d16142e82b6167eb107"
AUDIT = "independent/interface_audit.py"
HASHES = {
    "PC90518.pdf": "d524f98fe085acf2bc518ea1cf459c1939df5be2b187b6121ca868b83ab7a1b9",
    "PC90518.tex": "64d8220d6eb8663f5b421e1413ae8dba1087073a12f623e099b5720e49dac352",
    "README.md": "ed5685dc34985fa6d3de28887decf4f16ad09a16006b046a3b6b22ee2eb48f9e",
    "independent/INTERFACE-REVIEW.md": "f2f4c3a0adc979e43f9b104c2ee606740f167f555607d9eeb449a6721b69cd50",
    "independent/interface_audit.py": "97d25516281feaf7993fdd82749bda6ede36619add9aa2e6198c383d3cb2fc02",
}
MANIFEST = "82adc5fbd260ce5a97647e78e9d5f256bd08bb6c3aa762fb71a3609c6100e8d3"
TRACE = "23acd59cd31e15091092d32073672f1f2bf8bc2d4e4dd70e17c6aaaab33f5176"
COMMON = {"rectangles": 74954, "arc": 219412, "dry loop": 1328,
          "singletons": 8720, "wet loop": 628, "double marks": 70992,
          "first dry tests": 5390, "ambiguous continuations": 160708}
SUBMITTED = dict(COMMON, **{"j=0": 11488, "j=1": 21920, "j=2": 6352,
                            "j>=3": 2808, "long two-turn witnesses": 2})


class Violation(Exception):
    """One of the mathematical or provenance checks failed."""


def require(test, why):
    if not test:
        raise Violation(why)


def replay(root):
    def read(name, digest):
        data = (root / name).read_bytes()
        require(hashlib.sha256(data).hexdigest() == digest, "digest mismatch " + name)
        return data

    print("Pinned revision", REVISION)
    manifest = read("SHA256SUMS", MANIFEST)
    require(manifest.decode().splitlines() == [h + "  " + f for f, h in HASHES.items()],
            "manifest entries changed")
    print("Manifest SHA-256 OK", MANIFEST)
    for name, h in HASHES.items():
        data = read(name, h)
        if name == AUDIT:
            program = data
        print("SHA-256 OK", h, name)
    trace = "trace/ai_trajectory.jsonl"
    if (root / trace).is_file():
        events = [json.loads(line) for line in read(trace, TRACE).splitlines()]
        stamps = [event["timestamp"] for event in events]
        counts = Counter(event["event_type"] for event in events)
        sessions = {event["session_id"] for event in events}
        require(stamps == sorted(stamps) and len(sessions) == 4 and
                counts == dict(tool_call=33, tool_output=26, assistant_message=5),
                "trace statistics changed")
        print("Trace SHA-256 OK", TRACE)
        print("64 events, 4 sessions, chronological", stamps[0], stamps[-1])
        print("Event 63 occurrences of same pdftotext command",
              events[62]["input"].count("pdftotext -layout PC90518.pdf -"))
    with tempfile.TemporaryDirectory(dir="/tmp", prefix="pc4510-audit-") as d:
        file = Path(d) / AUDIT
        file.parent.mkdir()
        file.write_bytes(program)
        print("Replay with Python", sys.version.split()[0], "-ISB", AUDIT)
        proc = subprocess.run([sys.executable, "-ISB", AUDIT], cwd=d, timeout=120,
                              stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    print("--- begin submitted stdout ---")
    print(proc.stdout.decode(), end="")
    print("--- end submitted stdout ---")
    print("Replay exit", proc.returncode, "stderr bytes", len(proc.stderr))
    if proc.stderr:
        print(proc.stderr.decode())
    require(proc.returncode == 0 and not proc.stderr, "submitted run failed")
    rows = [s.rsplit(" ", 1) for s in proc.stdout.decode().splitlines()]
    require(len(rows) == len(SUBMITTED) and
            {k: int(v) for k, v in rows} == SUBMITTED, "submitted totals changed")
    require(not Path(d).exists(), "temporary replay still present")
    print("All submitted counters match. Replay directory deleted.")


# Integer complex coordinates. For interfaces the lattice of cell corners
# has spacing 2. Cell centres are odd in both coordinates. We scan unlike
# neighbours, build an undirected graph on edge midpoints and orient last.
AXES = (1, 1j)
STEPS = (1, 1j, -1, -1j)


def sites(w, h):
    return tuple(complex(2*x+1, 2*y+1) for y in range(h) for x in range(w))


def forced(dry, wet):
    return {z for z in dry if (z-2 in wet or z+2 in wet)
            and (z-2j in wet or z+2j in wet)}


def graph(cells, dry, counts, fault):
    side, ends, at = {}, {}, defaultdict(list)
    board = set(cells)
    for z in cells:
        for a in AXES:
            other = z + 2*a
            if other in board and (z in dry) != (other in dry):
                m = z + a
                side[m] = z if z in dry else other
                ends[m] = (m-1j*a, m+1j*a)
                for v in ends[m]:
                    at[v].append(m)
    adj = {m: [] for m in ends}
    for incident in at.values():
        if len(incident) == 1:
            continue
        if len(incident) == 2:
            pairs = [incident]
        else:
            require(len(incident) == 4, "junction degree")
            counts["ambiguous continuations"] += 2
            groups = defaultdict(list)
            for m in incident:
                key = 2*m-side[m] if fault == "wet pairing" else side[m]
                groups[key].append(m)
            pairs = groups.values()
        for a, b in pairs:
            adj[a].append(b)
            adj[b].append(a)
    return adj, ends, side


def paths(adj, ends, side):
    unseen = set(adj)
    for root in sorted(adj, key=lambda m: len(adj[m])):
        if root not in unseen:
            continue
        ring = len(adj[root]) == 2
        seq = []
        here = root
        while here is not None:
            unseen.remove(here)
            seq.append(here)
            here = next((m for m in adj[here] if m in unseen), None)
        # The dry normal fixes the tangent. Reverse the whole component
        # if its provisional traversal order disagrees with that tangent.
        if len(seq) > 1:
            m = seq[0]
            if m-1j*(side[m]-m) not in ends[seq[1]]:
                seq.reverse()
        directions = [-1j*(side[m]-m) for m in seq]
        vertices = [m-d for m, d in zip(seq, directions)]
        vertices.append(seq[-1]+directions[-1])
        require(all(m+d == v for m, d, v in zip(seq, directions, vertices[1:])),
                "dry-left orientation inconsistent")
        require(ring == (vertices[0] == vertices[-1]), "arc/loop endpoints")
        yield seq, directions, vertices, ring
    require(not unseen, "unused separators")


def projected(z, axis):
    return int((z * axis.conjugate()).real)


def piece(a, b, seq, vertices, directions, side, W, counts, fault):
    """Regenerate the selected midpoints from the encoded data alone."""
    mids = seq[a:b]
    ds = directions[a:b]
    cuts = [0] + [i for i in range(1, len(ds)) if ds[i] != ds[i-1]] + [len(ds)]
    j = len(cuts) - 2
    require(all(ds[i] == -1j*ds[i-1] for i in cuts[1:-1]), "inner left turn")
    require(all(t-s < W for s, t in zip(cuts, cuts[1:])), "dry run too long")
    counts["pieces j=" + (str(j) if j < 3 else "3+")] += 1
    start, finish = vertices[a], vertices[b]
    d = ds[0]
    displacement = (side[mids[-1]]-side[mids[0]])/2
    x, y = [abs(projected(displacement, u)) for u in AXES]
    require(max(x, y) <= (j+1)*W+1, "displacement")
    selected = []
    if j == 0:
        require(min(x, y) <= 1, "zero-turn transverse offset")
    elif j == 1:
        step = (finish-start)/2
        n, k = projected(step, d), projected(step, -1j*d)
        corner = start + 2*n*d
        selected = [start+(2*t+1)*d for t in range(n)]
        selected.extend(corner-(2*t+1)*1j*d for t in range(k))
        require(n*k > 0 and selected == mids and n+k >= x+y-2, "one-turn reconstruction")
    elif j == 2:
        span = abs(projected(displacement, d))
        take = max(0, (span-1)//2)
        if take:
            counts["nonzero arms"] += 1
            counts["arm edges"] += take
        if fault == "oversized arm":
            take = span+2
        front = cuts[1] >= len(ds)-cuts[-2]
        # Last tangent is -d. Traverse it backwards from finish, retaining
        # the actual dry normal (on the right of the backwards path).
        anchor = start if front else finish
        selected = [anchor+(2*t+1)*d for t in range(take)]
        expected = mids[:cuts[1]] if front else mids[cuts[-2]:][::-1]
        require(selected == expected[:take], "two-turn arm unavailable")
        normal = 1j*d if front else -1j*d
        require(all(side[m] == m+normal for m in selected), "anchored dry side")
        require(2*take >= span-2, "two-turn floor slack")
    return j, selected


def check_selection(sel, marks, side, j_sum, limit, counts, fault):
    require(j_sum <= limit, "turn budget")
    require(len(sel) == len(set(sel)), "reused edge")
    per_cell = Counter(side[m] for m in sel)
    require(max(per_cell.values(), default=0) <= 4, "cell multiplicity")
    outside = len(per_cell.keys()-marks)
    rebate = 0 if fault == "drop mark rebate" else len(marks)
    require(4*(outside+rebate) >= len(sel), "outside charge")
    counts["descriptions with reused cells"] += len(sel) > len(per_cell)
    counts["descriptions selecting a mark"] += outside < len(per_cell)


def rectangle(w, h, dry, counts, fault=None):
    cells = sites(w, h)
    wet = set(cells)-dry
    critical = forced(dry, wet)
    # Smallest W for which no length-W interval is wholly dry.
    W = 1
    for c in dry:
        for a in AXES:
            if c-2*a in dry:
                continue
            r = 1
            while c+2*r*a in dry:
                r += 1
            W = max(W, r+1)
    adj, ends, side = graph(cells, dry, counts, fault)
    comp = {}
    all_marks = set()
    for seq, directions, v, ring in paths(adj, ends, side):
        size = len(seq)
        turns = {i: directions[i]/directions[i-1]
                 for i in range(0 if ring else 1, size)
                 if directions[i] != directions[i-1]}
        require(set(turns.values()) <= {1j, -1j}, "reversal")
        left = [i for i, t in turns.items() if t == 1j]
        winding = 2*len(left)-len(turns)
        if ring:
            area2 = sum((a.conjugate()*b).imag for a, b in zip(v, v[1:]))
            require(area2 and winding == (4 if area2 > 0 else -4), "signed loop turns")
            kind = "dry loop" if area2 > 0 else "wet loop"
        else:
            require(abs(winding) <= 10, "arc turns")
            require(all(z.real in (0, 2*w) or z.imag in (0, 2*h)
                        for z in (v[0], v[-1])), "open endpoint inside")
            require(size <= (len(turns)+1)*W, "arc length")
            kind = "arc"
        for m in seq:
            comp[m] = kind, size
        marks = defaultdict(list)
        for i in left:
            c = side[seq[i]]
            require(c == side[seq[i-1]] and c in critical, "unforced convex turn")
            marks[c].append(i)
        require(all_marks.isdisjoint(marks), "mark on multiple paths")
        all_marks.update(marks)
        if ring and kind == "dry loop" and size == 4:
            require(len(marks) == 1 and len(left) == 4, "singleton")
            counts["singletons"] += 1
            continue
        counts[kind] += 1
        n = len(marks)
        require(n <= len(left) <= 2*n, "convex multiplicity")
        if kind == "arc":
            require(size <= (4*n+11)*W, "marked length bound")
        if kind == "dry loop":
            require(n >= 2, "too few anchors")
        groups = []
        for c, ids in marks.items():
            neighbours = sum(c+2*u in wet for u in STEPS)
            require(len(ids) == neighbours-1 and neighbours in (2, 3), "mark degree")
            if len(ids) == 2:
                counts["double marks"] += 1
                if ids[0]+1 != ids[1]:
                    require(ring and ids == [0, size-1], "nonconsecutive turns")
                    ids.reverse()
            groups.append((ids[0], ids[-1]))
        if n < 2:
            continue
        groups.sort()
        s, d, verts = seq, directions, v
        if ring:
            s, d, verts = seq*2, directions*2, v[:-1]+v
        pieces = []
        for i in range(n if ring else n-1):
            a = groups[i][1]
            b = groups[(i+1) % n][0]
            if b < a:
                b += size
            require(0 < b-a < size, "bad seam")
            pieces.append(piece(a, b, s, verts, d, side, W, counts, fault))
        k = len(turns)-len(left)
        interior = sum(j for j, _ in pieces)
        require(interior == k if ring else interior <= k, "piece partition")
        if ring:
            counts["loops with at least two marks"] += 1
        for omit in (range(n) if ring else [-1]):
            chosen = [el for i, el in enumerate(pieces) if i != omit]
            limit = 2*n + {"arc": 10, "dry loop": -4, "wet loop": 4}[kind]
            check_selection([m for _, ms in chosen for m in ms], set(marks), side,
                            sum(j for j, _ in chosen), limit, counts, fault)
            counts["loop seams"] += int(ring)
    require(critical == all_marks, "forced cells and convex marks differ")

    # From a wet side, even a line containing a forced site must meet a dry
    # loop or an arc that reaches a non-starting side. Clean lines also
    # exclude singleton loops. Check all four directions separately.
    for first, step, across, width, depth in [
        (1+1j, 1j, 1, w, h), (1+(2*h-1)*1j, -1j, 1, w, h),
        (1+1j, 1, 1j, h, w), (2*w-1+1j, -1, 1j, h, w)]:
        row = [first+2*i*across for i in range(width)]
        if dry.isdisjoint(row):
            for i, start in enumerate(row):
                line = [start+2*t*step for t in range(depth)]
                t = next((u for u, z in enumerate(line) if z in dry), None)
                if t is None:
                    continue
                kind, size = comp[line[t]-step]
                margin2 = min(2*i+1, 2*(width-i)-1, 2*(depth-t))
                require(kind == "dry loop" or (kind == "arc" and 2*size >= margin2),
                        "first-hit orientation or distance")
                counts["first hits"] += 1
                if critical.isdisjoint(line):
                    require(kind != "dry loop" or size > 4, "singleton on clean line")
                    counts["clean hits"] += 1
                    if step == 1j:
                        counts["first dry tests"] += 1
    counts["rectangles"] += 1


def bay(w, h, a, b, c):
    # The two arms extend a and b sites beyond a common spine.
    return {z for z in sites(w, h)
            if z.real < 4 or (z.imag < 4 and z.real < 4+2*a)
            or (z.imag > 2*h-4 and z.real < 4+2*b and z.imag > 4+2*c)}


def small_boards():
    stats = Counter()
    for w, h in product(range(1, 5), repeat=2):
        grid = sites(w, h)
        for mask in range(1 << (w*h)):
            rectangle(w, h, {z for i, z in enumerate(grid) if mask & (1 << i)}, stats)
    for key, value in COMMON.items():
        require(stats[key] == value, key+" total")
    require(stats["clean hits"] == 4*stats["first dry tests"], "four-side symmetry")
    require(stats["nonzero arms"] == 0, "unexpected positive arm")
    before = sum(v for k, v in stats.items() if k.startswith("pieces j="))
    retained = sum(v for k, v in SUBMITTED.items() if k.startswith("j"))
    require(before-retained == stats["loops with at least two marks"], "omitted piece count")
    print("All 1..4 by 1..4 masks (all cyclic pieces counted before omissions)")
    for key in sorted(stats):
        print(" ", key, stats[key])
    print("All arc and cyclic pieces", before, "minus one per eligible loop gives", retained)
    longer = Counter()
    for a, b, c in product((1, 2, 6, 13), (1, 4, 10, 18), (1, 3, 7)):
        w, h = 4+max(a, b), c+4
        pattern = bay(w, h, a, b, c)
        for mirror_x, mirror_y in product((False, True), repeat=2):
            dry = {complex(2*w-z.real if mirror_x else z.real,
                           2*h-z.imag if mirror_y else z.imag) for z in pattern}
            rectangle(w, h, dry, longer)
            rectangle(h, w, {1j*z.conjugate() for z in dry}, longer)
    require(longer["nonzero arms"] > 100, "long-arm coverage")
    print("Asymmetric notch tests", longer["rectangles"], "positive arms",
          longer["nonzero arms"], "selected arm edges", longer["arm edges"])


def dynamics(w, h, wrong_rule=False):
    cells = sites(w, h)
    board = set(cells)
    masks = [{c for i, c in enumerate(cells) if m >> i & 1}
             for m in range(1 << len(cells))]
    precalc = [(d, forced(d, board-d)) for d in masks]
    tested = comparisons = 0
    for states in product(range(3), repeat=len(cells)):
        occupied = {z for z, s in zip(cells, states) if s == 1}
        closed = {z for z, s in zip(cells, states) if s == 2}
        wet = occupied.copy()
        while True:
            # Run the synchronous rule by counting neighbours in each axis.
            add = set()
            for z in board - wet - closed:
                nx = int(z+2 in wet)+int(z-2 in wet)
                ny = int(z+2j in wet)+int(z-2j in wet)
                if (nx+ny >= 2 if wrong_rule else nx*ny > 0):
                    add.add(z)
            if not add:
                break
            wet.update(add)
        admissible = [d for d, f in precalc if not d & occupied and f <= closed]
        require(board-wet in admissible and all(d.isdisjoint(wet) for d in admissible),
                "terminal dry set is not greatest admissible set")
        for z in board-occupied:
            new = [d for d, f in precalc if d.isdisjoint(occupied | {z})
                   and f <= closed-{z}]
            require(new == [d for d in admissible if z not in d], "forcing inclusion")
            comparisons += 1
        tested += 1
    return tested, comparisons


def flood(start, allowed, steps):
    reached = {start}
    stack = [start]
    while stack:
        z = stack.pop()
        for d in steps:
            if z+d in allowed and z+d not in reached:
                reached.add(z+d)
                stack.append(z+d)
    return reached


def ring_check(S, radius=3):
    # Quarter units. Pixels are encoded by their lower left corners.
    # Remove holes by flooding the complement from an external frame.
    U = {4*z + x+1j*y for z in S
         for x in range(-radius, radius) for y in range(-radius, radius)}
    frame = {x+1j*y for x in range(-6, 14) for y in range(-6, 14)}
    outer = flood(-6-6j, frame-U, STEPS)
    edges = defaultdict(set)
    for z in U:
        for d in STEPS:
            if z+d in outer:
                centre = z+(1+1j+d)/2
                a, b = centre+1j*d/2, centre-1j*d/2
                edges[a].add(b)
                edges[b].add(a)
    require(all(len(ns) == 2 for ns in edges.values()), "pinched perimeter")
    root = next(iter(edges))
    poly = [root]
    prev, cur = root, next(iter(edges[root]))
    while cur != root:
        poly.append(cur)
        prev, cur = cur, next(iter(edges[cur]-{prev}))
    require(len(poly) == len(edges), "disconnected perimeter")
    def nearest(t):
        return range((int(t)+1)//4, (int(t)+2)//4+1)
    walk = set()
    crossings = 0
    for p in poly:
        choices = {a+1j*b for a in nearest(p.real) for b in nearest(p.imag)}
        require(1 <= len(choices) <= 2, "simultaneous rounding ties")
        walk.update(choices)
        for d in AXES:
            if projected(p, d) % 4 == 0:
                other = 1j*d
                lower = (projected(p, d)//4)*d + (projected(p, other)//4)*other
                require(choices <= {lower, lower+other}, "crossing misses walk")
                crossings += 1
    require(walk.isdisjoint(S) and walk <= {z+x+1j*y for z in S
            for x, y in product(range(-1, 2), repeat=2)}, "walk outside good layer")
    require(walk == flood(next(iter(walk)), walk, STEPS), "walk not NN-connected")
    return crossings, len(frame-U-outer) > 0


def rings():
    stars = tuple(a+1j*b for a, b in product(range(-1, 2), repeat=2) if a or b)
    board = tuple(x+1j*y for x, y in product(range(3), repeat=2))
    total = holes = crossings = 0
    for mask in range(1, 1 << len(board)):
        S = {z for i, z in enumerate(board) if mask >> i & 1}
        if flood(next(iter(S)), S, stars) == S:
            count, hole = ring_check(S)
            total += 1
            holes += hole
            crossings += count
    require(holes > 0 and total > 300, "perimeter coverage")
    print("Star-connected sets in 3x3", total, "with holes", holes,
          "lattice edge crossings", crossings)


def spacing(modulus):
    for H in range(1, 257):
        require(modulus*H > 12*H, "same-class boxes share a site")
        r = H//4
        require(10*(2*r+1) > H, "insufficient candidate lines")
        # Twice the shortest side and far-end margins in Lemma 4.
        require(6*H+1-4*H >= 2*H and 12*H+1-(10*H-1) >= 2*H, "margin")
        for s in (-H, 0, H):
            require(abs(s)+r <= 2*H and abs(s)+3*H < 5*H, "neighbor range")


def powers(offset=-4):
    for n in range(1, 257):
        for slack, bound in [(10, 13), (offset, -1)]:
            if slack < 0 and n < 2:
                continue
            budget = 2*n+slack
            require(math.comb(budget+n-1, n-1) <= 2**(3*n+10), "composition count")
            require(budget+n-1 <= 3*n+9, "A power")
            require(1+budget-2*(n-1) <= bound, "net log exponent")


def constants():
    A, C = 10**4, 10**50
    M = 4*4*4*2
    K = 3*169*11011**2
    coeff = (3*M*11, 5*M*9**2, 4*M*17*9*11, 3*M*25*11**2)
    require(all(coeff[j] <= A**(j+1) for j in range(3)), "small j constant")
    require(coeff[3] * 4**4 <= A**4 and A >= 4, "large j constant")
    require(2**10*K*A**9 <= C and 8*A**3 <= C, "geometric prefactor")
    print("Root coefficient", K, "transition coefficients", *coeff)
    print("Sufficient A=10^4 C=10^50 c=10^-51, Cc=1/10")
    powers()
    spacing(13)
    print("Composition, powers and integer geometry for n,H=1..256 passed")
    # Spot checks in logarithmic units. Use c=1 for the elementary
    # box bounds. The convergent geometric tails below use Cc=1/10.
    print("Elementary bounds use c=1. Geometric tails use Cc=1/10.")
    print("L   log10 union(i)   log10 Markov(ii)  log10 column  log10 arc-tail  log10 loop-tail")
    for L in (3, 10, 30, 100, 300):
        p = math.exp(-L)
        W = math.ceil(10*L/p)
        H = W*math.ceil(1000*math.log(L))
        logq = -2*L-math.log(L)
        logside = math.log(12*H+1)
        require(W <= 11*L/p and H <= 11011*L*math.log(L)/p, "scale ceiling")
        require(p*L**2 <= 1, "small p")
        first = math.ceil(100*math.log(L))
        require((4*(first-1)+11)*W < H, "arc threshold")
        values = [(math.log(2)+2*logside-p*W)/math.log(10),
                  (math.log(10)+2*logside+logq-math.log(H))/math.log(10),
                  (logside+logq)/math.log(10)]
        for exponent, lower in ((13, first), (-1, 2)):
            values.append(50+2*math.log10(math.log(L))+exponent*math.log10(L)
                          -lower-math.log10(.9))
        print("%3d" % L, *(f"{v:14.5f}" for v in values))
    print("Positive entries mean a vacuous bound at that L. No clipping or asymptotic inference.")


def mutation_controls():
    # Run each genuine case first. Only the expected failed invariant counts.
    tests = [
        ("join wet quadrants on 2x2", "forced cells and convex marks differ",
         lambda bad: rectangle(2, 2, {1+1j, 3+3j}, Counter(),
                               "wet pairing" if bad else None)),
        ("select span+2 on a 17x7 notch", "two-turn arm unavailable",
         lambda bad: rectangle(17, 7, bay(17, 7, 13, 1, 3), Counter(),
                               "oversized arm" if bad else None)),
        ("omit mark rebate on interior L triomino", "outside charge",
         lambda bad: rectangle(4, 4, {3+3j, 5+3j, 3+5j}, Counter(),
                               "drop mark rebate" if bad else None)),
        ("use two neighbors on one axis", "terminal dry set is not greatest admissible set",
         lambda bad: dynamics(3, 1, wrong_rule=bad)),
        ("allow 2n-3 loop turns", "net log exponent", lambda bad: powers(-3 if bad else -4)),
        ("use modulus 12", "same-class boxes share a site", lambda bad: spacing(12 if bad else 13)),
        ("radius 1/2 on a diagonal pair", "pinched perimeter",
         lambda bad: ring_check({0, 1+1j}, 2 if bad else 3)),
    ]
    for name, message, run in tests:
        run(False)
        try:
            run(True)
        except Violation as exc:
            if str(exc) != message:
                raise
            print("EXPECTED FAIL |", name, "|", exc)
        else:
            raise Violation("mutant survived: " + name)
    print("Rejected", len(tests), "of", len(tests), "mutants with matching baseline passes")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pinned-dir", type=Path, help="optional pinned checkout, read only")
    args = parser.parse_args()
    if args.pinned_dir:
        replay(args.pinned_dir)
    else:
        print("Independent checks only. Supply --pinned-dir to include the submitted replay.")
    print("--- independent checks ---")
    small_boards()
    count, pairs = dynamics(3, 2)
    print("3x2 ternary dynamics", count, "single-site forcing comparisons", pairs)
    rings()
    constants()
    print("--- mutation controls ---")
    mutation_controls()
    print("PASS. Finite tests only. See review.md for the infinite-volume argument.")


if __name__ == "__main__":
    main()
