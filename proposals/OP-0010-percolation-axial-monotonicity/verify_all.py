#!/usr/bin/env python3
"""Exact baseline for the square-lattice axial bond-connectivity problem.

Run with no arguments for self-tests. --proposal also checks the adjacent draft.
--point reads one limited finite-box certificate from stdin. No network access.
"""
import hashlib
import json
from functools import lru_cache
from math import comb, gcd
from pathlib import Path
import sys


class Rejected(ValueError):
    """Invalid input, failed invariant, or inconclusive certificate."""


def require(condition, message):
    if not condition:
        raise Rejected(message)


# A vertex is its row-major index. Rows grow along the tested axis.
def rectangle(w, h, wired):
    def vertex(x, y):
        if wired and (x in (0, w - 1) or y in (0, h - 1)):
            return -1
        return y * w + x

    # Keep every bond, including parallel bonds and loops after wiring.
    for y in range(h):
        for x in range(w):
            v = vertex(x, y)
            if y:
                yield vertex(x, y - 1), v
            if x:
                yield vertex(x - 1, y), v


@lru_cache(maxsize=8)
def counts(w, h, distance, wired):
    """Count successful configurations by open bond count in a centered box."""
    edges = list(rectangle(w, h, wired))
    m = len(edges)
    require(m == 2*w*h - w - h, "wrong edge count")
    start = ((h - 1 - distance) // 2) * w + w // 2
    end = start + distance * w
    require(0 < start // w < end // w < h - 1, "terminal on boundary")

    # A state is the canonical partition of the active vertices. The terminals
    # stay active. Each payload is a polynomial evaluated at B = 2**(m+1).
    # At most 2**m histories exist, so no coefficient carries into the next.
    shift = m + 1
    last = {v: i for i, edge in enumerate(edges) for v in edge}
    last[start] = last[end] = m
    live = []
    states = {(): 1}
    for i, (a, b) in enumerate(edges):
        old = len(live)
        for v in (a, b):
            if v not in live:
                live.append(v)
        new = tuple(range(old, len(live)))
        left, right = live.index(a), live.index(b)
        keep = [j for j, v in enumerate(live) if last[v] > i]
        nxt = {}
        for state, weight in states.items():
            labels = state + new
            u, v = labels[left], labels[right]
            for opened in (False, True):
                rename = {}
                projected = []
                for j in keep:
                    lab = labels[j]
                    if opened and lab == v:
                        lab = u
                    projected.append(rename.setdefault(lab, len(rename)))
                key = tuple(projected)
                nxt[key] = nxt.get(key, 0) + (weight << shift if opened else weight)
        live = [live[j] for j in keep]
        states = nxt
    require(set(live) == {start, end}, "terminal lost")
    require(set(states) == {(0, 0), (0, 1)}, "bad final partitions")
    require(sum(states.values()) == (1 + (1 << shift))**m, "missing histories")
    mask = (1 << shift) - 1
    result = tuple((states[(0, 0)] >> (k*shift)) & mask for k in range(m+1))
    require(all(c <= comb(m, k) for k, c in enumerate(result)), "count overflow")
    return result


def independent_small_box():
    """Enumerate the 3 x 4 grid independently. Flood fill with boundary jumps."""
    vertices = [(x, y) for x in range(3) for y in range(4)]
    pairs = [(a, b) for a in vertices for b in vertices if a < b
             and abs(a[0]-b[0]) + abs(a[1]-b[1]) == 1]
    boundary = set(vertices) - {(1, 1), (1, 2)}
    require(len(pairs) == 17, "small rectangle")
    totals = [[0]*18, [0]*18]
    for mask in range(1 << 17):
        neighbors = {pt: [] for pt in vertices}
        k = 0
        for i, (a, b) in enumerate(pairs):
            if mask & (1 << i):
                neighbors[a].append(b)
                neighbors[b].append(a)
                k += 1

        def flood(initial):
            seen = set(initial)
            stack = list(seen)
            while stack:
                for pt in neighbors[stack.pop()]:
                    if pt not in seen:
                        stack.append(pt)
                        seen.add(pt)
            return seen

        reached = flood({(1, 1)})
        if (1, 2) in reached:
            totals[0][k] += 1
            totals[1][k] += 1
        elif reached & boundary and (1, 2) in flood(boundary):
            totals[1][k] += 1
    for wired in (False, True):
        require(tuple(totals[wired]) == counts(3, 4, 1, wired), "flood mismatch")
    print("PASS  3 x 4 independent flood fill, 131072 configurations, both boundaries")


def fingerprint(seq):
    return hashlib.sha256(",".join(map(str, seq)).encode("ascii")).hexdigest()


def interval(gap, a, b, c):
    """Clear denominators after p=(a+b*t)/(c*(1+t)), t >= 0.

    The two intervals meet either 0 or 1. Thus one factor is a monomial
    or constant and one binomial expansion suffices.
    """
    require(0 <= a < b <= c and (a == 0 or b == c), "interval format")
    m = len(gap)-1
    poly = [0]*(m+1)
    for k, value in enumerate(gap):
        if a == 0:
            for j in range(k, m+1):
                poly[j] += value*b**k*comb(m-k, j-k)*c**(m-j)*(c-b)**(j-k)
        else:
            for j in range(k+1):
                poly[j] += value*comb(k, j)*a**(k-j)*b**j*(c-a)**(m-k)
    # Direct substitutions check the expansion independently at integer t.
    for t in (0, 1, 2, 7):
        pnum, qnum = a+b*t, (c-a)+(c-b)*t
        exact = sum(d*pnum**k*qnum**(m-k) for k, d in enumerate(gap))
        require(exact == sum(x*t**j for j, x in enumerate(poly)), "expansion")
    require(min(poly) >= 0 and max(poly) > 0, "interval not certified")
    require(a == 0 or poly[0] > 0, "left endpoint")
    require(b == c or poly[m] > 0, "right endpoint")
    return [i for i, x in enumerate(poly) if x > 0]


def unique_keys(items):
    require(len(dict(items)) == len(items), "duplicate JSON key")
    return dict(items)


def point(raw):
    """A certificate contains only parameters. No supplied counts are trusted."""
    require(len(raw) <= 1024, "input length")
    obj = json.loads(raw, object_pairs_hook=unique_keys)
    require(type(obj) is dict and set(obj) == {"n", "p", "box", "claim"}, "keys")
    n, pair, box, claim = (obj[k] for k in ("n", "p", "box", "claim"))
    require(all(type(v) is list and len(v) == 2 for v in (pair, box)), "pair format")
    require(all(type(x) is int for x in [n] + pair + box), "integer fields")
    a, b = pair
    w, h = box
    require(0 < a < b <= 10**6 and gcd(a, b) == 1, "reduced interior probability")
    require(w in (3, 5, 7) and 1 <= n <= h-4 and h <= 11, "box limits")
    require(claim in ("decrease", "increase"), "claim")
    j_lower, j_upper = (n, n+1) if claim == "decrease" else (n+1, n)
    lower = counts(w, h, j_lower, False)
    upper = counts(w, h, j_upper, True)
    m = len(lower)-1
    diff = sum((x-y)*a**k*(b-a)**(m-k) for k, (x, y) in enumerate(zip(lower, upper)))
    require(diff > 0, "no strict separation")
    # Round down using integers only. A positive numerator is always at least 1.
    units = (diff * 10**6) // b**m
    bound = f"{units}/1000000" if units else f"1/{b}^{m}"
    return f"PASS  {claim} at n={n}, p={a}/{b}, box={w}x{h}, gap >= {bound}"


def reject(label, test, expected):
    try:
        test()
    except Rejected as exc:
        require(str(exc) == expected, "wrong reason for " + label)
        print(f"PASS  rejected {label} ({exc})")
    else:
        raise Rejected("false acceptance of " + label)


HEADINGS = ("Field", "Statement", "Best known result", "Why it matters",
            "How an answer can be checked", "Sources", "Materials", "Tools used",
            "AI trajectory", "Contributors", "Confirmation", "Credit consent")


def draft_check(text):
    lines = text.splitlines()
    require(lines and lines[0].startswith("# [New problem] "), "title")
    require(tuple(s[4:] for s in lines if s.startswith("### ")) == HEADINGS, "headings")
    for part in text.split("\n### ")[1:]:
        require(part.partition("\n")[2].strip(), "empty field")
    for paper in ("2601.00291", "1504.06549", "2207.13173"):
        require("https://arxiv.org/pdf/" + paper in text, "missing source")
    require(r"\tau_p(n+1)\le \tau_p(n)" in text, "target direction")
    require(text.count("- [ ] ") == 4 and "- [x]" not in text.lower(), "consents")


def run(with_draft):
    independent_small_box()
    lower = counts(7, 11, 1, False)
    upper = counts(7, 11, 2, True)
    require(len(lower) == len(upper) == 137, "degree")
    for label, seq, reference in (
        ("free n=1", lower, "c0a4fa22bee4ddae84e72c93dbf613a72c7850eef1cfa07e5b415db5eaa06963"),
        ("wired n=2", upper, "9603e454557e3c128b1c9c5270dbce823d8290a5f41bd60d9b35e2b74cb6f3aa"),
    ):
        require(fingerprint(seq) == reference, "histogram mismatch")
        print(f"PASS  7 x 11, 136 bonds, {label}, total={sum(seq)}, sha256={reference}")
    gap = [x-y for x, y in zip(lower, upper)]
    require(gap[0] == gap[-1] == 0 and gap[1] == 1, "endpoint counts")
    require(interval(gap, 0, 9, 20) == list(range(1, 137)), "low interval")
    require(interval(gap, 4, 5, 5) == list(range(131)), "high interval")
    print("PASS  p=9t/(20+20t), positive degrees 1..136, all others zero")
    print("PASS  p=(4+5t)/(5+5t), positive degrees 0..130, all others zero")
    print("PASS  tau_p(1) > tau_p(2) on (0,9/20] and [4/5,1)")
    good = '{"n":1,"p":[9,20],"box":[7,11],"claim":"decrease"}'
    print(point(good))
    print(point(good.replace("9,20", "4,5")))
    require(sum(gap) == -1389298896555862738415906317858583395265, "half gap")
    print(f"INFO  p=1/2 lower bound {sum(gap)}/2^136 is inconclusive")
    reject("interval extended to 1/2", lambda: interval(gap, 0, 1, 2),
           "interval not certified")
    for label, before, after, reason in (
        ("unsupported decrease", "9,20", "1,2", "no strict separation"),
        ("reversed claim", "decrease", "increase", "no strict separation"),
        ("zero endpoint", "9,20", "0,1", "reduced interior probability"),
        ("unreduced fraction", "9,20", "18,40", "reduced interior probability"),
        ("boolean distance", '"n":1', '"n":true', "integer fields"),
        ("duplicate key", '"n":1', '"n":2,"n":1', "duplicate JSON key"),
        ("extra field", '"n":1', '"n":1,"answer":1', "keys"),
        ("terminal on boundary", "7,11", "7,4", "box limits"),
    ):
        reject(label, lambda: point(good.replace(before, after)), reason)
    if with_draft:
        text = Path(__file__).with_name("proposal.md").read_text(encoding="utf-8")
        draft_check(text)
        print("PASS  draft title, 12 ordered headings, target, PDF links, unchecked boxes")
        reject("missing heading", lambda: draft_check(text.replace("### Field", "Field")),
               "headings")
        reject("reversed inequality", lambda: draft_check(text.replace(r"\le ", r"\ge ")),
               "target direction")
    print("PASS  baseline and controls only. The universal problem remains unverified.")


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--point"]:
            print(point(sys.stdin.read(1025)))
        elif sys.argv[1:] in ([], ["--proposal"]):
            run(bool(sys.argv[1:]))
        else:
            raise Rejected("usage: verify_all.py [--proposal | --point]")
    except (ValueError, OSError, RecursionError) as error:
        sys.exit(f"REJECT  {error}")
