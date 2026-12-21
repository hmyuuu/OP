"""Small exact checks for PC-13165. Standard library only, no input files."""

import sys

if not __debug__ or sys.flags.optimize:
    raise SystemExit("REFUSED: run without -O or -OO")

import os
from fractions import Fraction as Q
from itertools import product

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"


class CheckFailure(Exception):
    pass


def check(condition, detail):
    if not condition:
        raise CheckFailure(detail)


def negative(label, test):
    try:
        test()
    except CheckFailure as exc:
        print("EXPECTED REJECTION |", label, "|", exc)
        return
    raise CheckFailure("mutant survived: " + label)


def tail(k, z):
    check(0 < z < 1, "invalid tail ratio")
    return z**k * (k - (k - 1) * z) / (1 - z)**2


# e^{2 beta} = RATIO. Use integer weights RATIO^{number of agreements}.
RATIO = 2**18
DEN = 1 + RATIO**6
ETA = Q(1, 100000)


def constants():
    # 1+1+1/2+1/6 < e < 8/3 + (1/24)/(1-1/5).
    check(Q(8, 3) + Q(1, 24) / (1 - Q(1, 5)) < Q(11, 4), "e bound")
    check(Q(11, 4)**12 < RATIO, "test beta below six")
    z1 = 144 * Q(3, 8)**6
    z2 = 288 * Q(3, 8)**12
    check(z1 < Q(1, 2), "first ratio")
    check(27 * tail(6, z2) < ETA / 4, "mass exponent")
    for z in (z1, z2):
        for k in range(1, 33):
            check(tail(k, z) == k*z**k + tail(k+1, z), "tail recurrence")
    check(Q(15, 14)**3 - 1 < Q(1, 4), "growth step")
    check(Q(1, 42**3) > ETA, "density threshold")
    print("PASS | exact constants, tail recurrences, growth and density bounds")
    negative("larger growth step", lambda: check(
        Q(13, 12)**3 - 1 < Q(1, 4), "cube-root increment too large"))
    negative("larger density threshold", lambda: check(
        Q(1, 42**3) > Q(1, 50000), "density threshold exceeds certificate"))


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def step(v, axis, direction):
    return tuple(x + (direction if i == axis else 0) for i, x in enumerate(v))


def neighbors(v):
    for i in range(3):
        for d in (-1, 1):
            yield step(v, i, d)


def flood(allowed, seeds, adj):
    found = seeds & allowed
    fringe = found
    while fringe:
        bit = fringe & -fringe
        fringe ^= bit
        add = adj[bit.bit_length()-1] & allowed & ~found
        fringe |= add
        found |= add
    return found


def components(mask, adj):
    while mask:
        comp = flood(mask, mask & -mask, adj)
        yield comp
        mask ^= comp


def dual_edges(a, b):
    """Four sides of the dual plaquette, with doubled coordinates."""
    i, j = [k for k in range(3) if a[k] == b[k]]
    mid = tuple(x+y for x, y in zip(a, b))
    for axis, other in ((i, j), (j, i)):
        for d in (-1, 1):
            z = step(mid, axis, d)
            yield step(z, other, -1), step(z, other, 1)


def dual_connected(cut):
    by_side = {}
    adj = [0] * len(cut)
    for i, edge in enumerate(cut):
        for side in dual_edges(*edge):
            by_side[side] = by_side.get(side, 0) | (1 << i)
    for incidences in by_side.values():
        check(incidences.bit_count() in (2, 4), "odd square incidence")
        for i in bits(incidences):
            adj[i] |= incidences ^ (1 << i)
    check(all(row.bit_count() <= 12 for row in adj), "dual degree")
    mask = (1 << len(cut)) - 1
    check(flood(mask, 1, adj) == mask, "dual cut disconnected")


class Box:
    """Interior [0,nx) x [0,ny) x [0,nz). The surrounding layer is pinned."""

    def __init__(self, shape):
        self.sites = list(product(*(range(n) for n in shape)))
        self.index = {v: i for i, v in enumerate(self.sites)}
        self.full = (1 << len(self.sites)) - 1
        self.adj = []
        self.pins = [0, 0]
        self.bonds = []
        for i, v in enumerate(self.sites):
            row = 0
            for u in neighbors(v):
                if u in self.index:
                    j = self.index[u]
                    row |= 1 << j
                    if i < j:
                        self.bonds.append((i, j, None))
                else:
                    plus = int(2*u[2] < shape[2]-1)
                    self.pins[plus] |= 1 << i
                    self.bonds.append((i, None, plus))
            self.adj.append(row)
        self.outer = self.pins[0] | self.pins[1]

    def bit(self, xyz):
        return 1 << self.index[xyz]

    def cut(self, s):
        return [(self.sites[i], u) for i in bits(s)
                for u in neighbors(self.sites[i])
                if u not in self.index or not (s & self.bit(u))]

    def neighbors_of(self, s):
        ans = 0
        for i in bits(s):
            ans |= self.adj[i]
        return ans & ~s

    def labels(self, raw):
        cp = flood(raw, self.pins[1], self.adj)
        minus = flood(self.full ^ cp, self.pins[0], self.adj)
        return cp, self.full ^ minus

    def hull(self, component):
        return self.full ^ flood(self.full ^ component, self.outer, self.adj)

    def max_hulls(self, sign_sites, sign):
        hulls = [self.hull(c) for c in components(sign_sites, self.adj)
                 if not (c & self.pins[sign])]
        for s in hulls:
            for t in hulls:
                check((s & t) in (0, s, t), "hulls overlap without nesting")
        return [s for s in hulls if not any(s != t and (s & t) == s for t in hulls)]

    def disagreements(self, raw):
        return sum(((raw >> i) & 1) != (p if j is None else ((raw >> j) & 1))
                   for i, j, p in self.bonds)


def surface_checks(box):
    count = 0
    rooted = {}
    for s in range(1, box.full+1):
        if flood(s, s & -s, box.adj) != s:
            continue
        if box.hull(s) != s:
            continue
        cut = box.cut(s)
        b = len(cut)
        check(b**3 >= 216 * s.bit_count()**2, "isoperimetric inequality")
        dual_connected(cut)
        coords = {box.sites[i] for i in bits(s)}
        span = max(max(row) - min(row) for row in zip(*coords))
        check(b >= 4*(1+span), "layer bound")
        for v in coords:
            u, length = v, 0
            while u in coords:
                length += 1
                u = step(u, 0, 1)
            check(length <= b, "anchor")
            key = (v, b)
            rooted[key] = rooted.get(key, 0) + 1
        count += 1
    check(all(n <= b*144**b for (_, b), n in rooted.items()), "surface count")
    print("PASS | connected sets with connected exterior, dual cuts, anchors and area |", count)


def cut_flip_checks():
    box = Box((2, 2, 2))
    unsat = [box.disagreements(raw) for raw in range(box.full + 1)]
    wt = [RATIO**(len(box.bonds)-d) for d in unsat]
    total = sum(wt)
    hits = 0
    for s in range(1, box.full + 1):
        cross = [(i, j, p) for i, j, p in box.bonds
                 if ((s >> i) & 1) != (0 if j is None else ((s >> j) & 1))]
        b = len(cross)
        check(b == len(box.cut(s)), "cut size")
        weight = 0
        for raw, d in enumerate(unsat):
            k = sum(((raw >> i) & 1) != (p if j is None else ((raw >> j) & 1))
                    for i, j, p in cross)
            check(d - unsat[raw ^ s] == 2*k - b, "flip energy")
            if 4*k >= 3*b:
                check(2*(d - unsat[raw ^ s]) >= b, "three-quarter gain")
                weight += wt[raw]
                hits += 1
        check(weight * (512**b) <= total, "flip probability bound")
    check(hits > 0, "no observed cuts at threshold")
    print("PASS | all 255 cuts x 256 spin states, favorable pairs |", hits)
    check(unsat[2] - unsat[0] == 6, "isolated spin at minus pins")
    negative("wrong energy sign", lambda: check(
        unsat[2] - unsat[0] == -6, "flip sign reversed"))


def check_labels(box, raw, cp, plus):
    minus = box.full ^ plus
    check(flood(plus, box.pins[1], box.adj) == plus, "plus label detached")
    check(flood(minus, box.pins[0], box.adj) == minus, "minus label detached")
    plus_end = (box.neighbors_of(minus) | box.pins[0]) & plus
    minus_end = (box.neighbors_of(plus) | box.pins[1]) & minus
    check(not (plus_end & ~cp), "plus endpoint outside C+")
    check(not (minus_end & raw), "minus endpoint raw plus")
    check(not (minus & cp), "lost reachable plus")
    cm = flood(box.full ^ raw, box.pins[0], box.adj)
    check(not (plus & cm), "lost reachable minus")


def spin_checks(box):
    size = box.full + 1
    labels = [box.labels(r) for r in range(size)]
    dis = [box.disagreements(r) for r in range(size)]
    weights = [RATIO**(len(box.bonds) - d) for d in dis]
    total = sum(weights)
    multiple = changed = 0
    joint = {}
    areas = {}
    mgf = [0, 0]
    for raw, (cp, plus) in enumerate(labels):
        check_labels(box, raw, cp, plus)
        changed += int(plus != raw)
        for i in bits(box.full ^ raw):
            new = raw | (1 << i)
            check(plus & ~labels[new][1] == 0, "filling not increasing")
            check(DEN * min(weights[raw], weights[new]) >= weights[raw]+weights[new],
                  "conditional spin cost")
        for sign in (0, 1):
            sites = raw if sign else box.full ^ raw
            hs = box.max_hulls(sites, sign)
            multiple += int(len(hs) >= 2)
            union, perimeter = 0, 0
            for h in hs:
                check(not ((union | box.neighbors_of(union)) & h), "adjacent hulls")
                union |= h
                if h not in areas:
                    areas[h] = len(box.cut(h))
                perimeter += areas[h]
            wrong = sites & (raw ^ plus)
            check(wrong & ~union == 0, "uncovered mismatch")
            check(dis[raw]-dis[raw ^ union] == perimeter, "union flip cost")
            mgf[sign] += weights[raw] * (1 << union.bit_count())
            # Sum the Gibbs mass of each specified nonempty subfamily.
            for mask in range(1, 1 << len(hs)):
                family = tuple(hs[i] for i in bits(mask))
                key = (sign, family)
                joint[key] = joint.get(key, 0) + weights[raw]
    for (_, family), mass in joint.items():
        check(mass * RATIO**sum(areas[h] for h in family) <= total,
              "joint maximal hull probability")
    for sign in (0, 1):
        # Test the same product expansion at fugacity 2 per site.
        seen = {f[0] for s, f in joint if s == sign and len(f) == 1}
        bound = Q(1)
        for h in sorted(seen):
            bound *= 1 + Q((1 << h.bit_count()) - 1, RATIO**areas[h])
        check(Q(mgf[sign], total) <= bound, "maximal hull moment bound")
    check(multiple > 0 and changed > 0, "vacuous hull cases")
    print("PASS | configurations, changed fillings, multiple hulls, joint events |",
          size, changed, multiple, len(joint))
    return labels, weights


def normal_checks(box, labels, weights):
    # Paths with distinct jumps and with coincident coordinate jumps.
    paths = [
        ([(0, 0, 0), (1, 0, 0), (2, 0, 0)], [1, 2, 3]),
        ([(0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1)], [1, 1, 1, 2]),
        ([(0, 1, 1), (1, 1, 1), (1, 1, 0), (2, 1, 0)], [1, 1, 2, 3]),
    ]
    pushes = 0
    for path, times in paths:
        seq = [box.bit(v) for v in path]
        check(all(box.neighbors_of(a) & b for a, b in zip(seq, seq[1:])), "path")
        height = [max([0] + [t for bit, t in zip(seq, times) if bit & lab])
                  for _, lab in labels]
        for u in sorted(set(times)):
            for v in sorted(set(times)):
                if u >= v:
                    continue
                force = sum(bit for bit, t in zip(seq, times) if u <= t < v)
                force |= next(bit for bit, t in zip(seq, times) if t >= v)
                before = after = restricted = 0
                for r, h in enumerate(height):
                    if h >= u:
                        check(height[r | force] >= v, "normal push failed")
                        before += weights[r]
                        restricted += weights[r] * ((r & force) == force)
                        pushes += int(h < v)
                    if h >= v:
                        after += weights[r]
                check(after >= restricted and DEN**force.bit_count()*restricted >= before > 0,
                      "prescription inequality")
    check(pushes > 0, "vacuous push")
    print("PASS | segment push, exact weighted inequalities, nontrivial pushes |", pushes)
    # Disjoint normal segments. Condition on failure of previous prescriptions.
    segments = [sum(box.bit((x, y, z)) for z in (0, 1))
                for x in (0, 1, 2) for y in (0, 1)]
    survivors = [r for r, (_, p) in enumerate(labels) if all(s & p for s in segments)]
    for force in segments:
        old = sum(weights[r] for r in survivors)
        survivors = [r for r in survivors if r & force != force]
        new = sum(weights[r] for r in survivors)
        check((old-new)*DEN**force.bit_count() >= old > 0, "conditional iteration")
    print("PASS | disjoint prescriptions conditioned on previous failures |", len(segments))


def growth_examples():
    box = Box((7, 7, 7))
    center = (3, 3, 3)
    y = box.bit(center)

    def cube(t):
        return sum(1 << i for i, v in enumerate(box.sites)
                   if max(abs(x-3) for x in v) <= t)

    # A plus region attached to the bottom by just one site, in a minus sea.
    raw = cube(2) | box.bit((3, 3, 0))
    cp, plus = box.labels(raw)
    check_labels(box, raw, cp, plus)
    check(plus == raw, "incorrect neck geometry")
    stats = []
    for t in (1, 2):
        s = flood(plus & cube(t), y, box.adj)
        nxt = flood(plus & cube(t+1), y, box.adj)
        check(s == cube(t) and box.hull(s) == s, "truncated component")
        cut = box.cut(s)
        dual_connected(cut)
        b = len(cut)
        m = sum(bool(plus & box.bit(u)) for _, u in cut)
        d = (nxt ^ s).bit_count()
        check(6*d >= m, "false growth")
        if 4*m > b:
            check(64*d**3 > s.bit_count()**2, "growth too small")
        else:
            check(2*(box.disagreements(raw)-box.disagreements(raw ^ s)) >= b,
                  "truncated component flip gain")
        stats.append((b, m, d))
    check(stats == [(54, 54, 98), (150, 1, 1)], "wrong cut branch")
    print("PASS | growth and removal cases (area, same-label exits, gain in sites) |", stats)
    negative("all outward edges count as growth", lambda: check(
        6*stats[1][2] >= stats[1][0], "one new site versus 150 outward edges"))
    # An isolated plus spin cannot represent a boundary-connected plus label.
    cp, plus = box.labels(y)
    check(plus == cp == 0, "isolated plus survived filling")
    negative("use an isolated plus as a separator", lambda: check_labels(box, y, cp, y))
    # Nested plus shell, minus hole, plus center, all detached from pins.
    nested = (cube(2) ^ cube(1)) | y
    outer = box.hull(cube(2) ^ cube(1))
    check(outer == cube(2) and box.hull(y) == y, "nested hull geometry")
    check(box.max_hulls(nested, 1) == [outer], "nested maximal selection")
    check(box.disagreements(nested)-box.disagreements(nested ^ outer) == 150,
          "outer shell flip")
    negative("count inner hull twice", lambda: check(
        outer.bit_count()+y.bit_count() == (outer | y).bit_count(), "overlapping volumes"))
    # Start with every interior spin plus except one isolated minus.
    raw = box.full ^ y
    cp, plus = box.labels(raw)
    check_labels(box, raw, cp, plus)
    check(cp == raw and plus == box.full, "unfilled minus hole")
    print("PASS | hidden minus island, isolated plus and nested hulls")


def main():
    constants()
    box = Box((3, 2, 2))
    surface_checks(box)
    cut_flip_checks()
    labels, weights = spin_checks(box)
    normal_checks(box, labels, weights)
    growth_examples()
    print("PASS | all finite checks and 6 expected rejections")
    print("Scope: exact finite tests only. Typical one-point scale remains open.")


if __name__ == "__main__":
    main()

