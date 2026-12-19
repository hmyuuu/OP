#!/usr/bin/env python3
"""Deterministic small-ring checks for arXiv:2612.18751v1. No external data."""
import os
for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[variable] = "1"

from collections import Counter
from fractions import Fraction
from itertools import product


def require(condition, message):
    if not condition:
        raise ValueError(message)


def moves(word, s):
    """Off-diagonal neighbors and extra diagonal of A=2H. Signs encode u,d."""
    n = len(word)
    edges = []
    penalty = 0
    for i, x in enumerate(word):
        j = (i + 1) % n
        y = word[j]
        if x == y == 0:
            pairs = [(c, -c) for c in range(1, s + 1)]
        elif x == 0 or y == 0:
            pairs = [(y, x)]
        elif x > 0 > y:
            pairs = [(0, 0)] if x == -y else []
            if x != -y:
                penalty += 2
        else:
            continue
        for a, b in pairs:
            w = list(word)
            w[i], w[j] = a, b
            edges.append(tuple(w))
    return edges, penalty


def component(seed, s):
    words, indexes = [seed], {seed: 0}
    adjacency, diagonal = [], []
    for w in words:
        targets, penalty = moves(w, s)
        row = []
        for t in targets:
            if t not in indexes:
                indexes[t] = len(words)
                words.append(t)
            row.append(indexes[t])
        adjacency.append(sorted(row))
        diagonal.append(len(row) + penalty)
    for i, row in enumerate(adjacency):
        require(i not in row and len(row) == len(set(row)), "non-simple move graph")
        require(all(i in adjacency[j] for j in row), "non-reversible move")
    return words, adjacency, diagonal


def components(n, s):
    seen = set()
    for w in product(range(-s, s + 1), repeat=n):
        if w not in seen:
            block = component(w, s)
            require(seen.isdisjoint(block[0]), "overlap")
            seen.update(block[0])
            yield block
    require(len(seen) == (2*s+1)**n, "incomplete Hilbert space")


def nonpositive_bound(adj, diag):
    """Upper bound for # eigenvalues of 5000 A - 219 I that are <= 0.

    Work in integer units 2**-64. Each symmetric pivot gives an exact
    congruence to [pivot] + Schur complement. Round the update down entry
    by entry, then subtract k grid units on each affected diagonal. The
    difference (true minus stored) is symmetric diagonally dominant with
    nonnegative diagonal, hence PSD. Lowering the remaining matrix can
    only increase its count of nonpositive eigenvalues. See README.
    """
    scale = 1 << 64
    rows = [{j: -5000*scale for j in row} for row in adj]
    for i, d in enumerate(diag):
        rows[i][i] = (5000*d-219)*scale
    live = set(range(len(adj)))
    count = 0
    while live:
        i = min(live, key=lambda v: (len(rows[v]), v))
        live.remove(i)
        pivot = rows[i].pop(i)
        require(pivot != 0, "zero pivot, no certificate")
        count += int(pivot < 0)
        neighbors = list(rows[i].items())
        for a, (j, u) in enumerate(neighbors):
            del rows[j][i]
            rows[j][j] += (-u*u)//pivot - len(neighbors)
            for b in range(a):
                k, v = neighbors[b]
                value = rows[j].get(k, 0) + (-u*v)//pivot
                rows[k][j] = rows[j][k] = value
        rows[i].clear()
    return count


def check_cycle(record):
    """Check a proposed full-period up-type cycle using only its color word."""
    require(type(record) is dict and set(record) == {"s", "N", "colors", "M"},
            "invalid cycle fields")
    s, n, colors, length = (record[k] for k in ("s", "N", "colors", "M"))
    require(all(type(v) is int for v in (s, n, length)) and s >= 2 and n >= 3,
            "invalid integer parameters")
    require(type(colors) is list and len(colors) == n-1 and
            all(type(c) is int and 1 <= c <= s for c in colors), "invalid colors")
    require(length == n*(n-1), "wrong gap denominator")
    word = (0, *colors)
    walk, visited = [], set()
    for i in range(length):
        require(word not in visited, "not full period")
        visited.add(word)
        walk.append(word)
        j, k = i % n, (i+1) % n
        w = list(word)
        require(w[j] == 0, "lost flat step")
        w[j], w[k] = w[k], w[j]
        word = tuple(w)
    require(word == walk[0], "cycle does not close")
    for i, w in enumerate(walk):
        edges, penalty = moves(w, s)
        require(penalty == 0 and len(edges) == 2 and
                set(edges) == {walk[i-1], walk[(i+1) % length]}, "wrong cycle action")
    return length


def local_check(s, action=moves):
    """Generate 2H directly as outer products, independently of the move code."""
    pairs = []
    for c in range(1, s+1):
        pairs.extend([((0, c), (c, 0)), ((0, -c), (-c, 0)), ((0, 0), (c, -c))])
    for w in product(range(-s, s+1), repeat=3):
        expected = Counter()
        for i, j in ((0, 1), (1, 2), (2, 0)):
            pair = (w[i], w[j])
            for a, b in pairs:
                amp = int(pair == a) - int(pair == b)
                if amp:
                    for ket, sign in ((a, 1), (b, -1)):
                        other = list(w)
                        other[i], other[j] = ket
                        expected[tuple(other)] += amp*sign
            for c in range(1, s+1):
                for d in range(1, s+1):
                    if c != d and pair == (c, -d):
                        expected[w] += 2
        edges, extra = action(w, s)
        actual = Counter({w: len(edges) + extra}) if edges or extra else Counter()
        actual.subtract(edges)
        require(actual == expected, "projector mismatch")


def five_site_trial():
    words, adj, diag = component((0,)*5, 2)
    require(len(words) == 161 and diag == list(map(len, adj)), "wrong balanced block")
    # Start with a local basis vector projected off the constant zero mode.
    v = [len(words)*int(w == (1, -1, 0, 0, 0))-1 for w in words]
    for step in range(400):
        v = [(20-d)*x + sum(v[k] for k in row) for x, d, row in zip(v, diag, adj)]
    norm = sum(x*x for x in v)
    require(sum(v) == 0 and norm > 0, "trial is zero or not orthogonal")
    energy = sum((v[i]-v[j])**2 for i, row in enumerate(adj) for j in row if j < i)
    # 2g_5 > 2(1-cos(3/10)) >= (3/10)^2 - (3/10)^4/12.
    y = Fraction(3, 10)
    require(0 < Fraction(energy, norm) < Fraction(2, 25) < y*y-y**4/12,
            "no strict five-site witness")
    return 10**6*energy//(2*norm)


def check_competitor(adj, diag):
    zero_modes = int(diag == list(map(len, adj)))
    bound = nonpositive_bound(adj, diag)
    require(bound == zero_modes, "failed six-site spectral certificate")
    return bound


def small_rings():
    # 2g_6 < 2(1-cos(22/105)) <= x^2 - x^4/12 + x^6/360.
    x = Fraction(22, 105)
    require(x*x-x**4/12+x**6/360 < Fraction(219, 5000), "threshold too low")
    cycles = 0
    counts = Counter()
    for n, s, expected in [(4, 2, 51), (5, 2, 95), (5, 3, 575), (6, 2, 175)]:
        dim = blocks = kernel = 0
        for words, adj, diag in components(n, s):
            dim += len(words)
            blocks += 1
            free = diag == list(map(len, adj))
            kernel += int(free)
            if (n, s) == (6, 2):
                if free and len(adj) == 30 and all(d == 2 for d in diag):
                    # Simple connected 2-regular graph is a cycle.
                    require(all(w.count(0) == 1 and (min(w) == 0 or max(w) == 0)
                                for w in words), "unexpected 30-cycle")
                    cycles += 1
                else:
                    counts[check_competitor(adj, diag)] += 1
        require(kernel == expected, "wrong kernel dimension")
        print(f"s={s} N={n} dimension={dim} components={blocks} kernel={kernel}")
    require(cycles == 12 and counts == {0: 1573, 1: 163}, "six-site block counts")
    print("s=2 N=6: 12 cycles of length 30, 1573 penalized and 163 other free blocks")
    print("s=2 N=6: all positive energies outside these cycles > 219/10000 > g_6")
    print("s=2 N=6: global gap = g_6 = 1 - cos(2*pi/30)")


def check_proposal(doc):
    headings = ["Field", "Statement", "Best known result", "Why it matters",
                "How an answer can be checked", "Sources", "Materials", "Tools used",
                "AI trajectory", "Contributors", "Confirmation", "Credit consent"]
    parts = doc.strip().split("\n### ")
    require(parts[0].startswith("# [New problem] "), "wrong issue type")
    require([p.split("\n", 1)[0] for p in parts[1:]] == headings, "wrong headings")
    require(all(p.partition("\n")[2].strip() for p in parts[1:]), "empty form field")
    statement = parts[2]
    require(r"\forall s\ge 2\quad\exists N_0(s)\ge 3\quad\forall N\ge N_0(s)" in statement,
            "missing eventual quantifiers")
    require(r"1-\cos\!\left(\frac{2\pi}{N(N-1)}\right)" in statement,
            "incorrect target")
    require(r"P(a,b)=\frac{1}{2}" in statement and
            r"P(ff,u_c d_c)" in statement and
            r"|u_c d_r\rangle\langle u_c d_r|" in statement and
            r"N+1\equiv 1" in statement, "wrong local terms")
    require("https://arxiv.org/pdf/2612.18751v1" in parts[6], "wrong primary source")
    require(doc.count("- [ ] ") == 4 and "- [x]" not in doc.lower(),
            "confirmation must be left to contributor")


def must_fail(label, reason, test, *args):
    try:
        test(*args)
    except ValueError as exc:
        require(str(exc) == reason, "unexpected failure for " + label)
        print("REJECTED as expected: " + label + " (" + reason + ")")
        return
    raise RuntimeError("bad control accepted: " + label)


def main():
    from pathlib import Path
    print("Periodic colored Motzkin chain | arXiv:2612.18751v1 | A=2H")
    print("OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1")
    local_check(2)
    local_check(3)
    print("Local projector action: all 125 + 343 three-site columns agree")
    for s in (2, 3, 5):
        for n in range(3, 13):
            check_cycle(dict(N=n, s=s, colors=[1]*(n-2)+[s], M=n*(n-1)))
    print("Full-period cycles: s=2,3,5 and N=3..12 checked, M=N(N-1)")
    small_rings()
    lo = five_site_trial()
    print(f"s=2 N=5: {lo}/10^6 <= trial energy < {lo+1}/10^6 < 1/25 < g_5")
    require(lo+1 < 40000, "displayed bound is not strict")
    sample = dict(N=6, s=2, colors=[1, 1, 1, 1, 2], M=30)
    check_cycle(sample)
    for label, changes, reason in [
        ("extra key", {"extra": 1}, "invalid cycle fields"),
        ("float N", {"N": 6.0}, "invalid integer parameters"),
        ("Boolean color", {"colors": [True, 1, 1, 1, 2]}, "invalid colors"),
        ("absent color", {"colors": [1, 1, 1, 1, 3]}, "invalid colors"),
        ("short necklace", {"colors": [1]*5}, "not full period"),
        ("single-lap formula", {"M": 6}, "wrong gap denominator"),
    ]:
        must_fail(label, reason, check_cycle, dict(sample, **changes))

    def missing_cross(w, s):
        return moves(w, s)[0], 0

    must_fail("omit mismatch penalties", "projector mismatch", local_check, 2, missing_cross)
    _, cycle, diagonal = component((0, *sample["colors"]), 2)
    # At 219/5000 the shifted cycle has three negative directions (q=0,+1,-1).
    require(nonpositive_bound(cycle, diagonal) == 3, "missed low-lying cycle modes")
    must_fail("strict competitor bound on a 30-cycle", "failed six-site spectral certificate",
              check_competitor, cycle, diagonal)
    path = Path(__file__).with_name("proposal.md")
    if path.is_file():
        doc = path.read_text(encoding="utf-8")
        check_proposal(doc)
        print("Proposal: 12 headings, quantifiers, target, PDF and unchecked consent verified")
        must_fail("missing field", "wrong headings", check_proposal,
                  doc.replace("### Field", "### Topic"))
        must_fail("replace N(N-1) by N squared", "incorrect target", check_proposal,
                  doc.replace("N(N-1)", "N^2"))
        must_fail("drop threshold", "missing eventual quantifiers", check_proposal,
                  doc.replace("N_0(s)", "3"))
        must_fail("reverse pair orientation", "wrong local terms", check_proposal,
                  doc.replace("P(ff,u_c d_c)", "P(ff,d_c u_c)"))
    else:
        print("Standalone mode: no adjacent proposal.md, skipping document checks")
    print("PASS: finite checks only. Eventual equality remains an open question.")


if __name__ == "__main__":
    main()
