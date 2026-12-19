#!/usr/bin/env python3
"""Deterministic finite audits for PC-90132. Standard library only."""
import os
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[key] = "1"

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import isqrt
import sys

if not __debug__:
    raise SystemExit("Refusing optimized Python. Use python3 verify_all.py")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def negative(label, test):
    try:
        test()
    except ValueError as err:
        print("Negative control rejected:", label, "-", err)
    else:
        raise RuntimeError("Spurious pass: " + label)


O = (0, 0, 0)
STEPS = tuple(tuple(s if i == j else 0 for i in range(3))
              for s in (1, -1) for j in range(3))


def add(p, q):
    return tuple(a + b for a, b in zip(p, q))


def sub(p, q):
    return tuple(a - b for a, b in zip(p, q))


def shift(path, vec):
    return tuple(add(p, vec) for p in path)


def check_path(path):
    require(len(path) == len(set(path)), "repeated vertex")
    require(all(sub(u, v) in STEPS for u, v in zip(path, path[1:])),
            "invalid step")


def convolution(a, b):
    out = Counter()
    for i, u in a.items():
        for j, v in b.items():
            out[i+j] += u*v
    return out


def small_ball():
    ball = {v for v in product(range(-2, 3), repeat=3)
            if 4*sum(a*a for a in v) < 9}
    require(len(ball) == 19, "ball cardinality")
    north = (0, 0, 2)
    results = []
    for outside in [(2, 0, 0), (0, 0, -2)]:
        sites = ball | {north, outside}
        nbr = {v: [add(v, s) for s in STEPS if add(v, s) in sites]
               for v in sites}
        require(len(nbr[north]) == len(nbr[outside]) == 1, "inward degree")
        by_min = Counter()
        seen = {north}

        def visit(v, min_sq):
            if v == outside:
                by_min[len(seen)-1, min_sq] += 1
                return
            for w in nbr[v]:
                if w not in seen:
                    seen.add(w)
                    visit(w, min(min_sq, sum(c*c for c in w)))
                    seen.remove(w)

        visit(north, 4)

        # Independent reverse dynamic program. Two exterior steps are implicit.
        def deleted(cut_sq):
            nodes = sorted(v for v in ball if sum(c*c for c in v) >= cut_sq)
            src = tuple(c//2 for c in outside)
            dst = (0, 0, 1)
            counts = Counter()
            if src not in nodes or dst not in nodes:
                return counts
            a, b = nodes.index(src), nodes.index(dst)
            adj = [[j for j, v in enumerate(nodes)
                    if sum(abs(l-r) for l, r in zip(u, v)) == 1] for u in nodes]
            states = {(a, 1 << a): 1}
            edges = 2
            while states:
                nxt = defaultdict(int)
                for (i, mask), count in states.items():
                    if i == b:
                        counts[edges] += count
                    else:
                        for j in adj[i]:
                            if not mask & (1 << j):
                                nxt[j, mask | (1 << j)] += count
                states = nxt
                edges += 1
            return counts

        all_walks = deleted(0)
        miss = deleted(1)
        for threshold, transfer in [(0, all_walks), (1, miss), (2, deleted(2))]:
            direct = Counter()
            for (k, m), count in by_min.items():
                if m >= threshold:
                    direct[k] += count
            require(direct == transfer, "deletion and direct counts disagree")
        hit = all_walks - miss
        require(hit[4] == 1 and all_walks[4] == (2 if not results else 1),
                "proposal's shortest counts")
        print("L=1", outside, "length -> (hit origin, all)",
              {k: (hit[k], all_walks[k]) for k in sorted(all_walks)})
        results.append((hit, all_walks))
    (u, U), (v, V) = results
    p, q = convolution(u, V), convolution(v, U)
    return p, q


def finite_ratio():
    p, q = small_ball()
    require(all(2*p[i] >= q[i] for i in q.keys() | p.keys()) and 2*p[10] > q[10],
            "lower bound 1/2")
    der = Counter()
    for i, x in p.items():
        for j, y in q.items():
            der[i+j-1] += (i-j)*x*y
    require(min(i for i, c in der.items() if c) == 17, "first derivative power")
    lower = der[17] + sum(c * Fraction(1, 3)**(i-17)
                          for i, c in der.items() if c < 0)
    require(lower > 0, "derivative lower bound")

    def ratio(z):
        def val(poly):
            return sum(c*z**i for i, c in poly.items())
        return val(p)/val(q)

    lo, hi = ratio(Fraction(1, 5)), ratio(Fraction(1, 3))
    require((lo, hi) == (Fraction(1128901875, 1856259124),
                         Fraction(3520309, 4680732)), "finite enclosure")
    print("L=1 singleton ratio is increasing on (0,1/3]; critical enclosure",
          lo, "to", hi)


def walks(path, remaining):
    yield path
    if remaining:
        for delta in STEPS:
            new = add(path[-1], delta)
            if new not in path:
                yield from walks(path + (new,), remaining-1)


def check_weak(path):
    require(all(path[0][0] <= p[0] <= path[-1][0] for p in path),
            "not a weak bridge")


def split_levels(levels):
    H = levels[-1]
    mid = H // 2
    _, i, j = max((levels[i]-levels[j], i, j)
                  for i in range(len(levels)) if levels[i] >= mid
                  for j in range(i, len(levels)) if levels[j] <= mid)
    return i, j


def drop_test():
    # Every possible axial profile up to 10 steps, including plateaus.
    count = 0
    extreme = 0
    for length in range(2, 11):
        for moves in product((-1, 0, 1), repeat=length):
            heights = [0]
            for step in moves:
                heights.append(heights[-1] + step)
            H = heights[-1]
            if H < 2 or min(heights) < 0 or max(heights) > H:
                continue
            i, j = split_levels(heights)
            require(0 < i <= j < length, "nondecreasing induction length")
            for part in (heights[:i+1], heights[i:j+1][::-1], heights[j:]):
                require(min(part) == part[0] and max(part) == part[-1],
                        "drop piece lacks support")
            require(min(heights[i], H-heights[j]) >= H//2, "outer height")
            extreme += int(heights[i] == H or heights[j] == 0)
            count += 1
    require(extreme > 0, "no test of equal-height recursion")
    print("Largest-drop profiles checked", count, "with same-height child", extreme)
    # 5(H+1)^2 (H/3)^(-2k) <= H^(-k) follows for H>=10^6.
    for k in (20, 13, 6):
        require(20*3**(2*k) <= (10**6)**(k-2), "induction threshold")
    # 2 * 125 * (s+1)^5 <= 8000 s^5. Sum the decreasing power by integration.
    for k in (20, 13):
        factor = 1 + Fraction(8000, k-6)
        require(factor * 2**(k-7) <= 10**12, "release threshold")
    print("Height and release inequalities verified for n >= 10^12")


def corner_test():
    groups = defaultdict(list)
    h = 2
    for path in walks((O,), 4):
        b, a, _ = path[-1]
        if all(0 <= x <= h and y <= a for x, y, _ in path):
            groups[a, b].append(path)
    total = 0
    for (a, b), group in groups.items():
        images = set()
        for first, second in product(group, repeat=2):
            dz = first[-1][2] - second[-1][2]
            joined = first + tuple((x, 2*a+1-y, z+dz) for x, y, z in second[::-1])
            check_path(joined)
            require(joined not in images, "corner collision")
            images.add(joined)
            require(sum((p[1] <= a) != (q[1] <= a)
                        for p, q in zip(joined, joined[1:])) == 1, "seam")
            peak = max(range(len(joined)), key=lambda i: joined[i][0])
            check_weak(joined[:peak+1])
            check_weak(joined[peak:][::-1])
            total += 1
    print("Ordered corner pairs checked", total)


def chain(blocks):
    out = (O,)
    for block in blocks:
        out += shift(block[1:], out[-1])
    return out


def slide_test():
    # Blocks of span 3, common first Z at level 1, two variable directions.
    direct = (O, (1,0,0), (2,0,0), (3,0,0))
    blocks = [direct]
    for y, z in ((1,0), (-1,0), (0,1)):
        blocks.append(direct[:2] + ((1,y,z), (2,y,z)) + direct[2:])
    for block in blocks:
        check_path(block)
    M, D = 3, 3
    chains = [chain(bs) for bs in product(blocks, repeat=M)]
    for b in (1, 2):
        # At level 2 the +Z block has a different mark. Apply the pigeonhole.
        group = [path for path in chains if all(
            next(p[2] for p in path if p[0] == i*D+b) == 0 for i in range(M))]
        successes = 0
        labeled_images = set()
        for P, Q0 in product(group, repeat=2):
            Q = shift(Q0, (b, 0, 0))
            pairs = [(p[1]-q[1], i, j) for i, p in enumerate(P)
                     for j, q in enumerate(Q) if (p[0], p[2]) == (q[0], q[2])]
            best = max(t[0] for t in pairs)
            good = [(i, j) for score, i, j in pairs if score == best
                    and D <= P[i][0] <= b+(M-1)*D]
            if not good:
                continue
            successes += 1
            i, j = good[0]
            Q1 = shift(Q, (0, best+1, 0))
            X = P[:i+1] + Q1[j:]
            Y = Q1[:j+1] + P[i:]
            require(set(P).isdisjoint(Q1), "chains still meet")
            for path in (X, Y):
                check_path(path)
                check_weak(path)
            require(all(0 < v[0] < M*D+b for v in X[1:-1]), "strictness")
            require(len(X)+len(Y) == len(P)+len(Q)+2, "edge weight mismatch")
            require(X[:i+1]+Y[j+2:] == P and Y[:j+1]+X[i+2:] == Q1,
                    "exchange failed to invert")
            image = (X, Y, i, j, best+1)
            require(image not in labeled_images, "slide collision")
            labeled_images.add(image)
        require(3*successes >= len(group)**2, "one-third contact fraction")
        print("Slide offset", b, "interior maxima checked", successes, "of",
              len(group)**2, "ordered chain pairs")


A = (0, 0, 2)
B = (0, 0, -2)
C = (2, 0, 0)
ROUTES = {
    "antipodal hit": (A, B),
    "right hit": (A, (0,0,-1), (0,1,-1), (1,1,-1), (1,0,-1), (1,0,0), C),
    "antipodal avoid": (A, (0,0,1), (0,1,1), (1,1,1), (1,1,-1),
                         (0,1,-1), (0,0,-1), B),
    "right avoid": (A, (0,0,1), (0,1,1), (1,1,1), (1,1,0), (1,0,0), C),
}


def box(p, q):
    return tuple((min(u, v), max(u, v)) for u, v in zip(p, q))


def gap(b1, b2):
    return max(max(0, a-d, c-b) for (a, b), (c, d) in zip(b1, b2))


def check_route(name, route):
    avoid = name.endswith("avoid")
    exit_pt = B if name.startswith("antipodal") else C
    require(route[0] == A and route[-1] == exit_pt, "wrong terminals")
    require(len(route)-2 <= 6, "bend count")
    require(all(sum(k*k for k in pt) <= 4 for pt in route), "central radius")
    dirs = []
    central = []
    for p, q in zip(route, route[1:]):
        v = sub(q, p)
        require(sum(c != 0 for c in v) == 1, "not an axial segment")
        dirs.append(next(i for i in range(3) if v[i]))
        central.append(box(p, q))
        if avoid:
            require(gap(central[-1], box(O, O)) >= 1, "probe clearance")
    if not avoid:
        require(gap(central[0], box(O, O)) == 0, "origin not on first segment")
    if len(central) > 1:
        require(set(dirs if avoid else dirs[1:]) == {0, 1, 2}, "correction axes")
        require(all(i != j for i, j in zip(dirs, dirs[1:])), "not a turn")
        require(max(max(abs(x) for x in sub(p, q))
                    for p, q in zip(route, route[1:])) <= 3, "correction margin")
    require(sub(route[1], route[0])[2] < 0, "entry direction")
    require(sum(u*v for u, v in zip(sub(route[-1], route[-2]), exit_pt)) > 0,
            "exit direction")
    # Extensions to 4 contain the poles in units of a for all large L.
    boxes = [box((0,0,4), A)] + central + [box(exit_pt, add(exit_pt, exit_pt))]
    for j, part in enumerate(boxes):
        for i in range(j-1):
            require(gap(part, boxes[i]) >= 1, "nonincident pieces touch")
    for i, v in enumerate(route):
        for j, part in enumerate(boxes):
            if j not in (i, i+1):
                require(gap(box(v, v), part) >= 1, "vertex touches nonincident piece")
    require(len(set(route)) == len(route), "repeated turn")


def geometry():
    for name, route in ROUTES.items():
        check_route(name, route)
    eta = Fraction(1, 10**6)
    require(12*Fraction(1, 1000)+4*eta < Fraction(1, 50), "route error")
    require(4*eta < Fraction(1, 4000), "turn separation")
    require(2*eta**2 < Fraction(1, 2), "pole width")
    require(2 + Fraction(2, 50) < 3, "central norm margin")
    samples = list(range(30, 3001)) + [10**e+r for e in (6, 12, 30, 100, 500)
                                      for r in (0, 1, 2)]
    for L in samples:
        a = L//3
        require(8*49*a > 50*(2*L+1), "avoidance radius")
        t = 0
        count = 0
        while t < L-2*a:
            d = min(L-2*a-t, isqrt(L*(t+1)))
            require(0 < d <= L-2*a-t, "pole update")
            require(4*(L-t)**2 + 8*eta**2*d*d < (2*L+1)**2, "outside ball")
            t += d
            count += 1
            if t < L-2*a:
                require((t+1)**2 >= L*(t-d+1), "square-root recurrence")
        require(t == L-2*a, "missed joint")
        require(count <= L.bit_length().bit_length()+2, "taper count")
    print("Interior routes checked", len(ROUTES), "and pole schedules", len(samples))
    negative("route passes through forbidden probe",
             lambda: check_route("antipodal avoid", (A, B)))
    negative("bridge recrosses start plane",
             lambda: check_weak((O, (-1,0,0), (-1,1,0), (0,1,0), (1,1,0))))


if __name__ == "__main__":
    finite_ratio()
    drop_test()
    corner_test()
    slide_test()
    geometry()
    print("PASS. Finite checks only. Neither limiting assertion is certified.")
