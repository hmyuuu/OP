#!/usr/bin/env python3
"""Exact finite checks for arXiv:2609.03492v2. No network or third-party packages."""
import argparse
from fractions import Fraction as Q
from itertools import combinations, product
import json
from math import comb
import re
import sys


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def number(value):
    if type(value) is int:
        return Q(value)
    require(type(value) is str and re.fullmatch(r"[0-9]+(?:/[1-9][0-9]*)?", value),
            "expected integer or unsigned rational string")
    return Q(value)


def unique_object(items):
    require(len(dict(items)) == len(items), "duplicate JSON key")
    return dict(items)


def cluster(origin, edges, mask):
    """Flood fill with separate bits for parallel edges."""
    adj = {}
    for i, (u, v) in enumerate(edges):
        if mask & (1 << i):
            adj.setdefault(u, []).append(v)
            adj.setdefault(v, []).append(u)
    seen = {origin}
    stack = [origin]
    while stack:
        for v in adj.get(stack.pop(), ()):
            if v not in seen:
                seen.add(v)
                stack.append(v)
    return seen


def evaluate(case):
    """Return hit mass, unconditional success mass, worst conditional failure."""
    fields = {"n", "edges", "o", "B", "p", "eps", "f", "failure"}
    require(type(case) is dict and set(case) == fields, "wrong fields")
    n, edges, o, boundary = (case[k] for k in ("n", "edges", "o", "B"))
    require(type(n) is int and n > 0, "invalid order")

    def vertex(v):
        return type(v) is int and 0 <= v < n

    require(vertex(o), "invalid origin")
    require(type(boundary) is list and all(map(vertex, boundary))
            and len(set(boundary)) == len(boundary), "invalid boundary")
    require(type(edges) is list, "invalid edge list")
    for edge in edges:
        require(type(edge) is list and len(edge) == 2 and all(map(vertex, edge))
                and edge[0] != edge[1], "invalid edge")
    p, eps, claimed = (number(case[k]) for k in ("p", "eps", "failure"))
    require(0 < p < 1 and 0 < eps < 1, "p and eps must be in (0,1)")
    require(0 <= claimed <= 1, "failure outside [0,1]")
    m = len(edges)
    size = 1 << m
    rows = case["f"]
    require(type(rows) is list and len(rows) == len(boundary), "wrong row count")
    tables = []
    for row in rows:
        require(type(row) is list and len(row) == size, "wrong table size")
        f = list(map(number, row))
        require(all(0 <= a <= 1 for a in f), "event probability outside [0,1]")
        for mask, value in enumerate(f):
            for i in range(m):
                require(value <= f[mask | (1 << i)], "decreasing event")
        tables.append(f)

    mass = hit = success = Q(0)
    marginals = [Q(0)] * len(boundary)
    for mask in range(size):
        k = bin(mask).count("1")
        w = p**k * (1-p)**(m-k)
        mass += w
        reached = cluster(o, edges, mask)
        eligible = []
        for j, b in enumerate(boundary):
            marginals[j] += w * tables[j][mask]
            if b in reached:
                eligible.append(tables[j][mask])
        if eligible:
            hit += w
            # The common uniform coupling attains this lower bound on the union.
            success += w * max(eligible)
    require(mass == 1 and 0 <= success <= hit <= 1, "inconsistent masses")
    require(hit > 0, "zero conditioning probability")
    require(all(a >= 1-eps for a in marginals), "marginal below threshold")
    failure = (hit-success) / hit
    require(failure == claimed, "incorrect failure")
    return hit, success, failure


def parse_case(raw):
    return evaluate(json.loads(raw, object_pairs_hook=unique_object))


def planar_check(failure, eps):
    # The outer-face hypothesis is known by construction for the fixtures only.
    require(failure >= 0 and failure**2 <= 4*eps, "planar bound exceeded")


def star(m):
    """A leaf succeeds if a different spoke is open."""
    return dict(n=m+1, edges=[[0, i+1] for i in range(m)], o=0,
                B=list(range(1, m+1)), p="1/2", eps=str(Q(1, 2**(m-1))),
                f=[[int(bool(x & ~(1 << i))) for x in range(2**m)]
                   for i in range(m)], failure=str(Q(m, 2**m-1)))


def finite_checks():
    for m in range(2, 11):
        case = star(m)
        h, s, d = parse_case(json.dumps(case))
        require((h, s) == (1-Q(1, 2**m), 1-Q(m+1, 2**m)), "star masses")
        planar_check(d, number(case["eps"]))
        if m == 5:
            print(f"PASS star(5) eps=1/16 hit={h} success={s} failure={d} planar_cap=1/2")
    print("PASS stars with 2 through 10 leaves, exact counts and planar bound")

    parallel = dict(n=2, edges=[[0, 1], [0, 1]], o=0, B=[1], p="1/3",
                    eps="1/6", f=[["3/4", "7/8", "7/8", 1]], failure="1/10")
    shared = dict(n=3, edges=[[0, 1], [0, 2]], o=0, B=[1, 2], p="1/2",
                  eps="1/8", f=[["15/16"]*4, ["7/8"]*4], failure="1/12")
    origin = dict(n=1, edges=[], o=0, B=[0], p="1/2", eps="1/16",
                  f=[["15/16"]], failure="1/16")
    for label, case, expected in [
            ("parallel", parallel, (Q(5, 9), Q(1, 2), Q(1, 10))),
            ("shared uniform", shared, (Q(3, 4), Q(11, 16), Q(1, 12))),
            ("zero-length path", origin, (1, Q(15, 16), Q(1, 16)))]:
        h, s, d = evaluate(case)
        require((h, s, d) == expected, label)
        planar_check(d, number(case["eps"]))
        print(f"PASS {label} hit={h} success={s} failure={d}")
    return shared


def common_target_check():
    """K3,3 is outside the planar theorem. Check Eq. (1) for every t and nonempty B."""
    edges = [[u, v] for u in range(3) for v in range(3, 6)]
    # Tabulate connection probabilities using transitive closure, independently of DFS.
    counts = [[0]*6 for _ in range(6)]
    origin_masks = []
    for mask in range(1 << len(edges)):
        rows = [1 << i for i in range(6)]
        for i, (u, v) in enumerate(edges):
            if mask & (1 << i):
                rows[u] |= 1 << v
                rows[v] |= 1 << u
        for k in range(6):
            for v in range(6):
                if rows[v] & (1 << k):
                    rows[v] |= rows[k]
        require(rows[0] == sum(1 << v for v in cluster(0, edges, mask)), "closure")
        origin_masks.append(rows[0])
        for u, v in product(range(6), repeat=2):
            counts[u][v] += (rows[u] >> v) & 1
    for B in range(1, 64):
        hits = [c for c in origin_masks if c & B]
        for t in range(6):
            joint = sum(bool(c & (1 << t)) for c in hits)
            least = min(counts[b][t] for b in range(6) if B & (1 << b))
            require(512*joint >= len(hits)*least, "common-target inequality")
    print("PASS K3,3 p=1/2 o=0, 512 configurations, 378 common-target comparisons")


def relaxed_check():
    """Reproduce Proposition 2.5 where the first events need not be connections."""
    def tail(n, k):
        return Q(sum(comb(n, j) for j in range(k, n+1)), 2**n)

    for n in (1, 2):
        masks = [sum(1 << i for i in subset)
                 for subset in combinations(range(5*n), 2*n)]
        c = s = 0
        e = [0]*len(masks)
        for x in range(2**(5*n)):
            eligible = [x & a == a for a in masks]
            events = [bin(x & ~a).count("1") >= n for a in masks]
            c += any(eligible)
            s += any(u and v for u, v in zip(eligible, events))
            e = [u+v for u, v in zip(e, events)]
        denom = 2**(5*n)
        require(Q(c, denom) == tail(5*n, 2*n) and Q(s, denom) == tail(5*n, 3*n)
                and all(Q(k, denom) == tail(3*n, n) for k in e), "relaxed counts")
    eps = 1-tail(15, 5)
    ratio = tail(25, 15)/tail(25, 10)
    require((eps, ratio) == (Q(1941, 32768), Q(1779879, 7425919)), "relaxed values")
    print("PASS Prop. 2.5 relaxation n=1,2 direct enumeration agrees with binomial tails")
    print(f"PASS relaxation n=5 eps={eps} conditional_success={ratio}")
    return eps, ratio


def negative_checks(shared, eps, ratio):
    """Every bad input must actually raise the specified error, including under -O."""
    def reject(label, reason, fn):
        try:
            fn()
        except ValueError as exc:
            require(str(exc) == reason, f"{label} failed for the wrong reason: {exc}")
            print(f"EXPECTED FAIL {label} | {reason}")
        else:
            raise RuntimeError(f"accepted negative control {label}")

    def bad(label, reason, **changes):
        raw = json.dumps(dict(shared, **changes))
        reject(label, reason, lambda: parse_case(raw))

    bad("assume independent auxiliaries", "incorrect failure", failure="25/384")
    bad("float", "expected integer or unsigned rational string", p=0.5)
    bad("degenerate p", "p and eps must be in (0,1)", p=1)
    bad("loop", "invalid edge", edges=[[0, 0], [0, 2]])
    bad("repeated boundary", "invalid boundary", B=[1, 1])
    bad("unreachable boundary", "zero conditioning probability",
        n=5, B=[3, 4])
    bad("short row", "wrong table size", f=[[1, 1], [1]*4])
    bad("out of range", "event probability outside [0,1]", f=[[1]*4, [2]*4])
    bad("single downward step", "decreasing event", f=[[1, "7/8", 1, 1], [1]*4])
    bad("rare event", "marginal below threshold", eps="1/16")
    bad("arbitrary connection table", "wrong fields", C=[1, 1])
    reject("duplicate key", "duplicate JSON key",
           lambda: parse_case('{"n":1,"n":2}'))
    reject("apply planar cap to relaxed events", "planar bound exceeded",
           lambda: planar_check(1-ratio, eps))
    reject("linear cap for general events", "failure exceeds epsilon",
           lambda: require(evaluate(star(5))[2] <= Q(1, 16), "failure exceeds epsilon"))
    # Pin the inclusive cutoff 2 sqrt(1/16) = 1/2 from both sides.
    reject("above planar cap", "planar bound exceeded",
           lambda: planar_check(Q(501, 1000), Q(1, 16)))
    planar_check(Q(1, 2), Q(1, 16))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", action="store_true", help="check one JSON object on stdin")
    args = parser.parse_args()
    if args.case:
        h, s, d = parse_case(sys.stdin.read())
        print(f"PASS finite case hit={h} success={s} worst_conditional_failure={d}")
        return
    print("Exact rational finite checks | Flammant 2609.03492v2, Conjecture 2.2")
    shared = finite_checks()
    common_target_check()
    eps, ratio = relaxed_check()
    negative_checks(shared, eps, ratio)
    print("PASS all finite checks and expected rejections")
    print("The uniform limit requires a proof or a counterexample sequence.")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, RuntimeError) as error:
        print(f"FAIL {error}", file=sys.stderr)
        sys.exit(1)
