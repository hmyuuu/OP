#!/usr/bin/env python3
"""Offline exact checks for the regular hypergraph pressure proposal. Python 3.10+."""
import os
for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[var] = "1"

import argparse
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
import re
import sys


class Invalid(ValueError):
    """Malformed input or a proposed counterexample that fails the strict test."""


class Limit(Exception):
    """A resource limit gives no verdict on a mathematical claim."""


def require(test, reason):
    if not test:
        raise Invalid(reason)


def distinct_object(pairs):
    obj = {}
    for key, val in pairs:
        require(key not in obj, "duplicate key")
        obj[key] = val
    return obj


def parse(case_text):
    try:
        data = json.loads(case_text, object_pairs_hook=distinct_object)
    except Invalid:
        raise
    except (ValueError, RecursionError) as exc:
        raise Invalid("bad JSON") from exc
    fields = ("n", "r", "d", "a", "b")
    require(type(data) is dict and set(data) == {*fields, "edges"}, "wrong fields")
    require(all(type(data[k]) is int for k in fields), "expected integers")
    n, r, d, a, b = (data[k] for k in fields)
    require(n >= r >= 2 and d >= 1, "bad parameters")
    require(a > 0 and b > 0, "fugacity must be positive")
    edges = data["edges"]
    require(type(edges) is list and len(edges) * r == n * d, "edge count")
    if n > 36 or len(edges) > 1024 or max(a, b) > 10**9:
        raise Limit("outside the small-instance verifier limits")
    deg = [0] * n
    masks = set()
    for edge in edges:
        require(type(edge) is list and len(edge) == r, "edge size")
        require(all(type(v) is int and 0 <= v < n for v in edge), "bad vertex")
        require(len(set(edge)) == r, "repeated vertex")
        mask = sum(1 << v for v in edge)
        require(mask not in masks, "duplicate edge")
        masks.add(mask)
        for v in edge:
            deg[v] += 1
    require(deg == [d] * n, "degree mismatch")
    return n, r, d, a, b, tuple(sorted(masks))


def reference(r, d, a, b):
    """b^(rd) Z_H(a/b). The empty marked sites contribute b^d."""
    block = (a + b)**(r - 1) - a**(r - 1)
    return b**d * (a + b)**((r - 1)*d) + ((a + b)**d - b**d) * block**d


def measure(n, masks, a, b):
    """Return integer pairs (sum of weights, sum of weights times particle count).

    Process a site of a shortest residual edge. Leaving it empty satisfies
    every incident constraint. Occupying it shrinks these forbidden sets.
    """
    nodes = 0

    def visit(left, edges):
        nonlocal nodes
        nodes += 1
        if nodes > 2_000_000:
            raise Limit("node budget exceeded")
        if not edges:
            return ((a + b)**left,
                    left * a * (a + b)**(left - 1) if left else 0)
        edge = min(edges, key=int.bit_count)
        bit = edge & -edge
        z0, k0 = visit(left - 1, tuple(e for e in edges if not e & bit))
        if edge == bit:  # A forbidden singleton forces the site to be empty.
            return b*z0, b*k0
        z1, k1 = visit(left - 1, tuple(e & ~bit for e in edges))
        return b*z0 + a*z1, b*k0 + a*(k1 + z1)

    return visit(n, masks)


def compare(case_text):
    n, r, d, a, b, masks = parse(case_text)
    w, _ = measure(n, masks, a, b)
    h = reference(r, d, a, b)
    return w, h, w**(r*d) - h**n


def witness(case_text):
    w, h, delta = compare(case_text)
    require(delta > 0, "no strict pressure violation")
    return w, h


def case(n, r, d, edges, a=1, b=1):
    return json.dumps(dict(n=n, r=r, d=d, edges=list(edges), a=a, b=b))


def model(r, m, deleted=False):
    """m marked sites, m blocks. Optionally omit the diagonal matching."""
    return [[i, *range(m + j*(r - 1), m + (j + 1)*(r - 1))]
            for i in range(m) for j in range(m) if not deleted or i != j]


def histogram(n, edges):
    # Independent brute force on vertex sets, with no bit masks or recurrence.
    forbidden = [set(e) for e in edges]
    counts = []
    for k in range(n + 1):
        counts.append(sum(not any(e.issubset(s) for e in forbidden)
                          for s in combinations(range(n), k)))
    return counts


def from_hist(counts, a, b):
    n = len(counts) - 1
    weights = [c * a**k * b**(n - k) for k, c in enumerate(counts)]
    return sum(weights), sum(k*w for k, w in enumerate(weights))


def check_baseline(r, d, a, b, actual):
    require(actual == reference(r, d, a, b), "baseline mismatch")


def rejects(label, routine, expected):
    try:
        routine()
    except Invalid as exc:
        if str(exc) != expected:
            raise RuntimeError(f"{label} failed for an unintended reason") from exc
        print(f"CONTROL {label} -> rejected ({exc})")
        return
    raise RuntimeError(f"negative control passed unexpectedly: {label}")


def self_test():
    print("Exact integer checks | single process | no network")
    cases = [(r, d) for r in range(2, 6) for d in range(1, 5) if r*d <= 12]
    grid = [(0, 1), (1, 3), (2, 3), (1, 1), (3, 2), (5, 1)]
    for r, d in cases:
        n = r*d
        edges = model(r, d)
        masks = parse(case(n, r, d, edges))[-1]
        counts = histogram(n, edges)
        for a, b in grid:
            exhaustive = from_hist(counts, a, b)
            require(measure(n, masks, a, b) == exhaustive, "recurrence mismatch")
            check_baseline(r, d, a, b, exhaustive[0])
    print(f"PASS {len(cases)} reference graphs x {len(grid)} activities "
          "(subset enumeration, branching, closed form)")

    h = model(3, 2)
    template = case(6, 3, 2, h)
    coeff = histogram(6, h)
    require(coeff == [1, 6, 15, 16, 5, 0, 0], "H32 coefficients")
    require(compare(template) == (43, 43, 0), "H32 equality")
    print(f"PASS H(3,2) coefficients {coeff}, Z(1)=43")
    twins = h + [[v+6 for v in e] for e in h]
    require(compare(case(12, 3, 2, twins, 2, 3)) == (12681**2, 12681, 0),
            "disjoint union normalization")
    print("PASS two copies at 2/3, W_G=12681^2, W_H=12681, exact equality")

    tally = {}
    for es in combinations(combinations(range(6), 3), 4):
        if any(sum(v in e for e in es) != 2 for v in range(6)):
            continue
        counts = tuple(histogram(6, es))
        tally[counts] = tally.get(counts, 0) + 1
        require(all(x <= y for x, y in zip(counts, coeff)), "six-site comparison")
        require(compare(case(6, 3, 2, es, 2, 3))[0] == from_hist(counts, 2, 3)[0],
                "six-site recurrence")
    require(tally == {tuple(coeff): 45, (1, 6, 15, 16, 3, 0, 0): 30}, "six-site census")
    print("PASS all 75 labelled (n,r,d)=(6,3,2) systems, 45 ties and 30 strict "
          "for all positive fugacities by coefficients")

    complete = list(combinations(range(4), 3))
    small = case(4, 3, 3, complete, 2, 3)
    w, ref, gap = compare(small)
    require((w, ref, gap) == (513, 1329453, -663176318378392421921808),
            "nondivisible comparison")
    require(Fraction(w, 3**4)**9 < Fraction(ref, 3**9)**4, "rational comparison")
    print(f"PASS complete triples on 4 sites at 2/3, W_G={w}, W_H={ref}, "
          f"W_G^9-W_H^4={gap}")

    # Sarantis et al., Appendix A, (16), m=10. Compare at actual degree 9.
    removed = case(30, 3, 9, model(3, 10, deleted=True))
    target = case(27, 3, 9, model(3, 9))
    z, moment = measure(30, parse(removed)[-1], 1, 1)
    h9, moment9 = measure(27, parse(target)[-1], 1, 1)
    require(z == reference(3, 10, 1, 1) + 10*3**9 == 61652533, "matching deletion")
    require(h9 == reference(3, 9, 1, 1) == 10320157, "degree nine reference")
    alpha = Fraction(moment, 30*z)
    alpha9 = Fraction(moment9, 27*h9)
    require(alpha > alpha9 and z**27 < h9**30, "density vs pressure")
    print(f"PASS matching deleted at 1, occupancy {alpha} > {alpha9}, "
          f"pressure ordered since {z}^27 < {h9}^30")

    rejects("wrong unit count", lambda: check_baseline(3, 2, 1, 1, 42),
            "baseline mismatch")
    # Omitting b^d from the empty-mark term happens to pass at b=1.
    bad_scale = 5**4 + (5**2-3**2)*(5**2-2**2)**2
    rejects("missing denominator factor", lambda: check_baseline(3, 2, 2, 3, bad_scale),
            "baseline mismatch")
    rejects("equality as violation", lambda: witness(template), "no strict pressure violation")
    rejects("wrong inequality direction", lambda: witness(small), "no strict pressure violation")
    rejects("occupancy as pressure", lambda: witness(removed), "no strict pressure violation")

    bad_cases = [
        ({"d": True}, "expected integers"),
        ({"b": 0}, "fugacity must be positive"),
        ({"a": -1}, "fugacity must be positive"),
        ({"edges": h[:-1]}, "edge count"),
        ({"edges": [[0, 2]] + h[1:]}, "edge size"),
        ({"edges": [[False, 2, 3]] + h[1:]}, "bad vertex"),
        ({"edges": [[0, 2, 6]] + h[1:]}, "bad vertex"),
        ({"edges": [[0, 2, 2]] + h[1:]}, "repeated vertex"),
        ({"edges": [h[1][::-1]] + h[1:]}, "duplicate edge"),
        ({"edges": [[0, 2, 4]] + h[1:]}, "degree mismatch"),
        ({"claimed_z": 999}, "wrong fields"),
    ]
    for index, (change, why) in enumerate(bad_cases, 1):
        data = json.dumps({**json.loads(template), **change})
        rejects(f"format {index}", lambda: witness(data), why)
    rejects("repeated JSON key", lambda: witness('{"n":6,' + template[1:]), "duplicate key")
    rejects("truncated JSON", lambda: witness(template[:-1]), "bad JSON")


def validate_proposal(body):
    labels = ["Field", "Statement", "Best known result", "Why it matters",
              "How an answer can be checked", "Sources", "Materials", "Tools used",
              "AI trajectory", "Contributors", "Confirmation", "Credit consent"]
    lines = body.splitlines()
    require(lines and lines[0].startswith("[New problem] "), "issue title")
    require(re.findall(r"^### (.+)$", body, re.M) == labels, "issue headings")
    require(all(part.strip() for part in re.split(r"^### .+\n", body, flags=re.M)[1:]),
            "empty section")
    require(body.count("- [ ] ") == 4 and "[x]" not in body.lower(), "consent state")
    for paper in ("2609.17468", "2611.15486", "1508.04675"):
        require("https://arxiv.org/pdf/" + paper + "#" in body, "PDF link")
    require(r"Z_{H_{r,d}}(\lambda)=(1+\lambda)^{(r-1)d}" in body and
            r"+\big((1+\lambda)^d-1\big)\big((1+\lambda)^{r-1}-\lambda^{r-1}\big)^d." in body,
            "pressure baseline text")
    require(r"W_G^{rd}>W_{H_{r,d}}^{n}." in body, "strict witness text")


def package_test():
    body = Path(__file__).with_name("proposal.md").read_text(encoding="utf-8")
    validate_proposal(body)
    print("PASS issue headings, unchecked consent, PDF links and baseline text")
    rejects("missing section", lambda: validate_proposal(body.replace("### Sources", "")),
            "issue headings")
    rejects("non-strict witness", lambda: validate_proposal(body.replace("^{rd}>", "^{rd}>=")),
            "strict witness text")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--witness", action="store_true", help="check one JSON witness on stdin")
    modes.add_argument("--package", action="store_true", help="require the adjacent proposal.md")
    args = parser.parse_args()
    if args.witness:
        try:
            payload = sys.stdin.buffer.read(1_000_001)
            if len(payload) > 1_000_000:
                raise Limit("input larger than 1 MB")
            w, h = witness(payload)
        except Invalid as exc:
            print(f"REJECT: {exc}")
            return 1
        except Limit as exc:
            print(f"UNDECIDED: {exc}")
            return 2
        print(f"STRICT VIOLATION: W_G={w}, W_H={h}")
        return 0
    self_test()
    if args.package or Path(__file__).with_name("proposal.md").is_file():
        package_test()
    print("PASS all checks. These finite checks do not settle the conjecture.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
