#!/usr/bin/env python3
"""Exact finite checks for periodic colored Fredkin components. Python 3 stdlib."""
import argparse
import itertools
import json
import os
from pathlib import Path
import sys

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[variable] = "1"


class Invalid(ValueError):
    """A failed finite or format check."""


def require(condition, message):
    if not condition:
        raise Invalid(message)


def enumerate_ring(s, n, wrap=True, recolor=True):
    """Integer basis indices. Insert each local projector in all spectator words."""
    q = 2 * s
    size = q ** n
    parent = list(range(size))
    weight = [1] * size
    marked = bytearray(size)

    def root(i):
        while i != parent[i]:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def join(i, j):
        a, b = root(i), root(j)
        if a != b:
            if weight[a] < weight[b]:
                a, b = b, a
            parent[b] = a
            weight[a] += weight[b]

    positions = [q ** j for j in reversed(range(n))]
    for start in range(n):
        for width in (2, 3):
            if not wrap and start + width > n:
                continue
            local = [positions[(start + j) % n] for j in range(width)]
            spectators = [w for w in positions if w not in local]
            offsets = [0]
            for w in spectators:
                offsets = [k + w * d for k in offsets for d in range(q)]
            if width == 2:
                i, j = local
                for a in range(s):
                    for b in range(s):
                        if a != b:
                            index = a * i + (s + b) * j
                            for k in offsets:
                                marked[k + index] = 1
                        if recolor and a < b:
                            left = a * i + (s + a) * j
                            right = b * i + (s + b) * j
                            for k in offsets:
                                join(k + left, k + right)
            else:
                i, j, h = local
                for a in range(s):
                    for x in range(q):
                        left = a * i + (s + a) * j + x * h
                        right = x * i + a * j + (s + a) * h
                        for k in offsets:
                            join(k + left, k + right)

    # A constraint at even one vertex kills the entire component.
    killed = {root(i) for i, flag in enumerate(marked) if flag}
    minimum = {}
    rows = []
    for i in range(size):
        r = root(i)
        rows.append((minimum.setdefault(r, i), r not in killed))
    return rows


def walk_ring(s, n):
    """Independent search with signed letters, cyclic cuts and a DFS stack."""
    letters = tuple(range(1, s + 1)) + tuple(range(-1, -s - 1, -1))
    seen = {}
    rows = []
    for index, word in enumerate(itertools.product(letters, repeat=n)):
        if word not in seen:
            stack = [word]
            component = {word}
            clean = True
            while stack:
                current = stack.pop()
                for k in range(n):
                    rotated = current[k:] + current[:k]
                    a, b = rotated[:2]
                    if a <= 0 or b >= 0:
                        continue
                    if a != -b:
                        clean = False
                        continue
                    # Start from a peak and exchange its right or left neighbor.
                    choices = [rotated[2:3] + rotated[:2] + rotated[3:],
                               (b, rotated[-1]) + rotated[2:-1] + (a,)]
                    for c in range(1, s + 1):
                        if c != a:
                            choices.append((c, -c) + rotated[2:])
                    for changed in choices:
                        neighbor = changed[-k:] + changed[:-k] if k else changed
                        if neighbor not in component:
                            component.add(neighbor)
                            stack.append(neighbor)
            label = (index, clean)
            for member in component:
                require(member not in seen, "overlapping DFS components")
                seen[member] = label
        rows.append(seen[word])
    return rows


def counts(rows):
    components = set(rows)
    return len(components), sum(allowed for _, allowed in components)


# Each pair is (number of connected components, number supporting a zero mode).
BENCH = {
    (2, 3): (44, 20), (2, 4): (150, 42), (2, 5): (484, 76),
    (2, 6): (1672, 158), (2, 7): (5524, 284), (2, 8): (19088, 590),
    (3, 3): (168, 60), (3, 4): (914, 182), (3, 5): (4870, 514),
    (3, 6): (26678, 1568),
}
FIELDS = ("Field", "Statement", "Best known result", "Why it matters",
          "How an answer can be checked", "Sources", "Materials", "Tools used",
          "AI trajectory", "Contributors", "Confirmation", "Credit consent")


def instance(data):
    require(type(data) is dict and set(data) == {"s", "N", "rows"}, "wrong keys")
    s, n = data["s"], data["N"]
    require(type(s) is int and type(n) is int and
            ((s == 1 and 3 <= n <= 10) or (s, n) in BENCH), "unsupported case")
    rows = data["rows"]
    require(type(rows) is list and len(rows) == (2 * s) ** n, "wrong length")
    return s, n


def check_labels(data, expected):
    """Require exactly the graph partition, independent of label names."""
    instance(data)
    require(len(expected) == len(data["rows"]), "reference length")
    to_label, to_component = {}, {}
    for row, (component, clean) in zip(data["rows"], expected):
        require(type(row) is list and len(row) == 2, "row shape")
        label, flag = row
        require(type(label) is int and label >= 0 and type(flag) is bool,
                "row type")
        require(to_label.setdefault(component, label) == label, "split class")
        require(to_component.setdefault(label, component) == component,
                "merged classes")
        require(flag == clean, "wrong survival flag")


def distinct_keys(pairs):
    mapping = dict(pairs)
    require(len(mapping) == len(pairs), "duplicate key")
    return mapping


def reject_constant(value):
    raise Invalid("non-finite number")


def decode(raw):
    return json.loads(raw, object_pairs_hook=distinct_keys, parse_constant=reject_constant)


def baseline(s, n, rows):
    reference = (n + 1 + (n % 2 == 0),) * 2 if s == 1 else BENCH[s, n]
    require(counts(rows) == reference, "wrong baseline")


def check_markdown(body):
    lines = body.splitlines()
    require(lines and lines[0].startswith("# [New problem] ") and
            len(lines[0]) > len("# [New problem] "), "title")
    heads = [line for line in lines if line.startswith("##")]
    require(heads == ["### " + name for name in FIELDS], "heading order")
    for here, after in zip(heads, heads[1:] + [None]):
        end = lines.index(after) if after else len(lines)
        require(any(x.strip() for x in lines[lines.index(here) + 1:end]), "empty field")
    require(body.count("- [ ] ") == 4 and "- [x]" not in body.lower(), "consent")
    for snippet in (r"P_a=u_a d_a", r"P_a x \longleftrightarrow x P_a",
                    r"P_a \longleftrightarrow P_b \quad (a\ne b)",
                    r"u_a d_b$ with $a\ne b", "including across the last bond"):
        require(snippet in body, "move or penalty text")
    expected = ["| Colors | Sites | Components | Zero modes |", "|---:|---:|---:|---:|"]
    expected.extend("| %d | %d | %d | %d |" % (s, n, a, b)
                    for (s, n), (a, b) in sorted(BENCH.items()))
    require([line for line in lines if line.startswith("|")] == expected, "table")


def must_fail(name, reason, test, *args):
    try:
        test(*args)
    except Invalid as exc:
        require(str(exc) == reason, "unexpected failure for " + name)
        print("REJECT as expected | %s | %s" % (name, reason))
        return
    raise Invalid("negative control accepted: " + name)


def controls(reference):
    s, n = 2, 4
    require(reference[int("0202", 4)] != reference[int("2020", 4)],
            "incorrect rotation quotient")
    require(reference[int("0023", 4)] == reference[int("0203", 4)]
            and not reference[int("0023", 4)][1], "missed indirect mismatch")
    good = {"s": s, "N": n, "rows": [[2 * i + 7, ok] for i, ok in reference]}
    check_labels(decode(json.dumps(good)), reference)
    print("PASS | relabeled partition, distinct translates, indirect mismatch")
    must_fail("cut ring", "wrong baseline", baseline, s, n, enumerate_ring(s, n, wrap=False))
    must_fail("no recoloring", "wrong baseline", baseline, s, n,
              enumerate_ring(s, n, recolor=False))
    must_fail("duplicate JSON key", "duplicate key", decode, '{"s":2,"s":3}')
    must_fail("truncated certificate", "wrong length", check_labels,
              dict(good, rows=good["rows"][:-1]), reference)
    for title, reason, at, replacement in (
        ("integer flag", "row type", 0, [7, 1]),
        ("join frozen words", "merged classes", 1, [7, True]),
        ("split connected words", "split class", int("0203", 4), [999, False]),
        ("ignore indirect penalty", "wrong survival flag", int("0023", 4),
         [good["rows"][int("0023", 4)][0], True]),
    ):
        changed = good["rows"][:]
        changed[at] = replacement
        must_fail(title, reason, check_labels, dict(good, rows=changed), reference)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--proposal", type=Path, help="also validate local Markdown and table")
    parser.add_argument("--check", type=Path, help="check a finite JSON component labeling")
    args = parser.parse_args()
    print("Periodic colored Fredkin ring | exact integer checks | one thread")
    print("s N words components zero_modes")
    total = 0
    for s, n in [(1, j) for j in range(3, 11)] + sorted(BENCH):
        rows = enumerate_ring(s, n)
        require(walk_ring(s, n) == rows, "independent partitions disagree")
        baseline(s, n, rows)
        if (s, n) == (2, 4):
            sample = rows
        total += len(rows)
        print(s, n, len(rows), *counts(rows))
    print("PASS | two exact partitions agree on %d words across 18 rings" % total)
    print("PASS | uncolored theorem and colored baselines")
    controls(sample)
    proposal = args.proposal or Path(__file__).with_name("proposal.md")
    if args.proposal or proposal.is_file():
        body = proposal.read_text(encoding="utf-8")
        check_markdown(body)
        print("PASS | title, 12 headings, unmarked consent, all 10 table rows")
        must_fail("wrong heading", "heading order", check_markdown,
                  body.replace("### Statement", "### Claim"))
        must_fail("altered count", "table", check_markdown,
                  body.replace("| 150 | 42 |", "| 150 | 43 |"))
        must_fail("reversed peak", "move or penalty text", check_markdown,
                  body.replace("P_a=u_a d_a", "P_a=d_a u_a"))
    if args.check:
        require(args.check.stat().st_size <= 4_000_000, "certificate too large")
        data = decode(args.check.read_text(encoding="utf-8"))
        s, n = instance(data)
        check_labels(data, enumerate_ring(s, n))
        print("PASS | supplied labeling s=%d N=%d" % (s, n))
    print("PASS | finite verification only. The all-length classification needs proof.")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, RecursionError) as error:
        print("FAIL |", error, file=sys.stderr)
        sys.exit(1)
