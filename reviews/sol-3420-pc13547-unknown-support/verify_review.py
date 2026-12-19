#!/usr/bin/env python3
"""Independent finite checks for PC-13547. Standalone uses Python 3.10+ stdlib.
--pinned-dir also needs NumPy for the author's process. No network or writes.
"""

import os

if not __debug__:
    raise RuntimeError("Run without -O")
for key in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "RAYON_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "MKL_NUM_THREADS",
):
    os.environ[key] = "1"

import argparse
import cmath
import collections
import datetime
import hashlib
import json
import math
import re
import subprocess
import sys
import time
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path


def close(x, y, tol=1e-11):
    assert abs(x - y) <= tol * (1 + abs(y)), (x, y, tol)


def subsets(items):
    items = tuple(items)
    for n in range(len(items) + 1):
        yield from combinations(items, n)


def gibbs(energy, beta=1):
    raw = [math.exp(-beta * x) for x in energy]
    return [x / sum(raw) for x in raw]


def peak(probs, trial, sites, centers=(-1, 0, 1), beta=1):
    """All Pauli-pair residual moduli for a diagonal trial and state.

    A flips a mask. B must flip the same mask or the trace is zero.
    Their phase masks combine into one Walsh character up to a unit scalar.
    S vanishes. The difference below uses the state at truth throughout.
    """
    masks = [sum(1 << j for j in t) for t in subsets(sites)]
    best = 0.0
    for flip in masks[1:]:
        for c in centers:
            entries = []
            for i, p in enumerate(probs):
                j = i ^ flip
                w = trial[i] - trial[j]
                entries.append(
                    cmath.exp(1j * c * w - w * w / 4) * (p - probs[j] * math.exp(-beta * w))
                )
            for mask in masks:
                best = max(
                    best,
                    abs(sum(z * (-1) ** ((i & mask).bit_count()) for i, z in enumerate(entries))),
                )
    return best


def thermal():
    # One-site scalar hZ with trial (h+a*v)Z. Choose X,X or X,Y probes.
    # Use expm1 on the detailed-balance factor, independent of any eigen-solver.
    count = 0
    min_ratio = math.inf
    for beta, h, v, c in product(
        (0.25, 1.0, 2.0), (-0.5, 0.0, 0.5), (-0.5, 0.25, 0.5), (-1.0, 0.0, 0.5)
    ):
        prob = gibbs([h, -h], beta)
        close(peak(prob, [h, -h], (0,), (c,), beta), 0.0)
        for j in (0, 3, 10, 20, 35, 48):
            a = 2.0**-j
            k = h + a * v
            # Kernels for both off-diagonal transitions. At zero step
            # the derivative of the Gaussian prefactor multiplies zero.
            terms, deriv = [], []
            for z, p in zip((1, -1), prob):
                terms.append(
                    -p * math.expm1(-2 * beta * z * a * v) * cmath.exp(2j * c * k * z - k * k) / a
                )
                deriv.append(2 * beta * z * v * p * cmath.exp(2j * c * h * z - h * h))
            ratio = max(abs(terms[0] + u * terms[1]) for u in (1, -1))
            # One term has probability >= 1/2, |2 beta a v| <= 2.
            assert ratio >= beta * abs(v) * math.exp(-3) - 1e-13
            if j <= 10:
                close(ratio, peak(prob, [k, -k], (0,), (c,), beta) / a, 2e-12)
            if j == 48:
                for actual, limit in zip(terms, deriv):
                    close(actual, limit, 5e-14)
            min_ratio = min(min_ratio, ratio)
            count += 1
    # Integrate the real-time differentiated identity (2) directly.
    # A=X, B=Y, H=hZ, V=vZ. B_10=i and B_01=-i.
    h, beta, v, c = 0.37, 1.25, -0.42, 0.5
    p = gibbs([h, -h], beta)
    lhs = rhs = truth = wrong = 0j
    for j in range(-400, 401):
        t = c + j / 40

        def g(shift, t=t):
            return cmath.exp(-((t - c - 1j * shift) ** 2)) / (40 * math.sqrt(math.pi))

        for i, z in enumerate((1, -1)):
            phase = 1j * z * cmath.exp(2j * z * h * t)
            first = g(0) * p[i] * phase
            second = g(beta) * p[1 - i] * phase
            truth += first - second
            wrong += first - g(-beta) * p[1 - i] * phase
            lhs += t * 2j * z * v * (first - second)
            rhs += -1j * beta * 2j * z * v * second
    close(truth, 0.0)
    close(lhs, rhs)
    assert abs(lhs) > 0.1 and abs(wrong) > 0.1
    # At beta=0 the maximally mixed state passes every trial. For H=hZ,
    # S'[Z] vanishes identically but S'[X](Y)=-2 <Z> is nonzero at beta>0.
    close(peak([0.5, 0.5], [0.7, -0.7], (0,), beta=0), 0.0)
    close(-2 * (p[0] - p[1]), 2 * math.tanh(beta * h))
    assert abs(p[0] - p[1]) > 0.1
    print(
        f"Thermal: {count} normalized residuals through 2^-48, min {min_ratio:.6f}. "
        "Signed quadrature (2), wrong shift and beta=0 controls passed."
    )


def local_game():
    # Three possible Z words on two sites. A slot with 0 differs from None.
    # H has field 1/2 on site 0 but rho_0=I/2, since cosh(2t)=exp(1).
    t = math.acosh(math.e) / 2

    def spectrum(x, y, coupling):
        return [
            (x or 0) * z + (y or 0) * w + (coupling or 0) * z * w
            for w in (1, -1)
            for z in (1, -1)
        ]

    probs = gibbs(spectrum(0.5, t, t))
    close(probs[0] + probs[2], 0.5)
    grid = (None, -1.0, -t, -0.5, 0.0, 0.5, t, 1.0)

    # q=b=1, Delta=k=2. At the root disclose field 0 and link 01.
    # All later site-1 replies enumerate its field with the link fixed.
    # The old list is empty. If site 1 is never queried its field stays zero.
    def winners(discretion):
        accepted = set()
        for x, link in product(grid, repeat=2):

            def challenge(add, x=x, link=link):
                frozen = (0, 1) if add or link is not None else (0,)
                later = grid if 1 in frozen else (None,)
                return any(peak(probs, spectrum(x, y, link), frozen) <= 1e-8 for y in later)

            if all(challenge(add) for add in range(1 + int(discretion))):
                accepted.add((x, link))
        return accepted

    good, broken = winners(True), winners(False)
    assert good == {(0.5, t)}, good
    assert (None, None) in broken and (None, None) not in good
    full = peak(probs, [0] * 4, (0, 1))
    assert full > 0.5
    print(
        f"Game: 64 initial stars, {len(good)} winning. Without extra queries "
        f"the zero trial passes, full two-site residual {full:.6f}."
    )


def recursive_game():
    # A second, multi-round, restricted Z model. Legal partial replies are
    # projections of slot assignments on these five words. The old 23 slot
    # is mandatory. Its endpoints have at most two possible slots each,
    # so extending by just that old slot cannot violate the degree cap.
    t = math.acosh(math.e) / 2
    support = (1, 2, 3, 6, 12)  # 0,1,01,12,23 using bit masks
    old = (0.0, 0.0, 0.0, 0.0, 0.5)
    truth = (0.5, t, t, 0.0, 0.5)

    def energy(values):
        return [
            sum((c or 0) * (-1) ** ((i & e).bit_count()) for e, c in zip(support, values))
            for i in range(16)
        ]

    probs = gibbs(energy(truth))
    models = [
        v
        for v in product(
            (None, 0.0, 0.5), (None, 0.0, t), (None, 0.0, t), (None, 0.0, -0.5), (0.0, 0.5)
        )
        if sum(v[j] is not None for j in (1, 2, 3)) <= 2
    ]
    # Use a distinct sentinel for a star not yet queried. Each challenge
    # allows a new choice of model, subject to the fixed prefix only.
    unseen = object()

    def project(q, v):
        return tuple(x if q & e else unseen for x, e in zip(v, support))

    @lru_cache(None)
    def replies(q):
        return frozenset(project(q, v) for v in models)

    @lru_cache(None)
    def accepts(frozen, trial):
        labels = [i for i in range(4) if frozen >> i & 1]
        return peak(probs, energy(trial), labels, (-2, -1, -0.5, 0, 0.5, 1, 2)) < 1e-8

    @lru_cache(None)
    def wins(round_no, q, prefix, frozen, extra):
        if round_no == 3:
            trial = tuple(y if x is unseen else x for x, y in zip(prefix, old))
            return accepts(frozen, trial)
        if round_no == 2:
            frozen = q
        forced = q
        for x, mask in zip(prefix, support):
            if x is not unseen and x is not None:
                forced |= mask
        moves = [forced]
        if extra and round_no < 2:
            moves = [
                b
                for b in range(16)
                if b & forced == forced and (b & ~forced).bit_count() <= 4 * q.bit_count()
            ]
        # Evaluate every challenge, even after encountering a losing one.
        results = []
        for b in moves:
            results.append(
                any(
                    wins(round_no + 1, b, v, frozen, extra)
                    for v in replies(b)
                    if project(q, v) == prefix
                )
            )
        return all(results)

    accepted = [
        {(v[0], v[2]) for v in replies(1) if wins(0, 1, v, 0, flag)} for flag in (False, True)
    ]
    assert accepted[1] == {(0.5, t)}
    assert (None, None) in accepted[0]
    print(
        "Recursion: q=2, b=1, four sites, mandatory old slot. "
        "Only the true root star wins. Removing challenges admits omission."
    )


def incidence():
    # Enumerate consistent path transcripts by their eventual disclosed graph.
    # Different branches need not agree beyond their shared prefix.
    sites = frozenset(range(5))
    edges = tuple(map(frozenset, combinations(sites, 2)))

    def degree(g):
        return max(collections.Counter(i for e in g for i in e).values(), default=0)

    graphs = [frozenset(g) for g in subsets(edges) if degree(g) <= 2]

    def stars(g, q):
        return frozenset(e for e in g if e & q)

    def grow(q, g):
        return q.union(*stars(g, q))

    mark = frozenset((0,))
    count = naive = alternating = 0
    for h, proposed in product(graphs, repeat=2):
        q = mark
        for _ in range(2):
            extra = grow(q, h) - q
            assert len(extra) <= 4 * len(q)
            q = grow(q, proposed) | extra
        # The mandatory buffer does not enlarge the frozen test set.
        asked = grow(q, proposed)
        disclosed = stars(proposed, asked)
        # Pick maximal old support compatible with the queried stars.
        old = h - (stars(h, asked) - disclosed)
        trial = disclosed | old
        assert degree(trial) <= 4 and stars(trial, asked) == disclosed
        # Compute the term graph from scratch, including the isolated marker.
        frontier = {mark}
        for _ in range(2):
            frontier |= {e for e in h | trial if any(e & f for f in frontier)}
        need = frozenset().union(*frontier)
        assert need <= q
        naive += int(not need <= grow(grow(mark, proposed), proposed))
        separate = grow(grow(mark, h), h) | grow(grow(mark, trial), trial)
        alternating += int(not need <= separate)
        count += 1
    assert naive and alternating
    # A zero slot can transmit the need for another accurate coefficient.
    tiny = 2.0**-32
    assert round(tiny * 16) == 0
    chain = {edges[0], frozenset((1, 2))}
    assert 2 in grow(grow(mark, chain), chain)
    assert 2 not in grow(grow(mark, chain - {edges[0]}), chain)
    # At the unqueried boundary the completion may exceed Delta=2.
    disclosed = {frozenset(e) for e in ((0, 1), (1, 2), (2, 3))}
    old = {frozenset((3, 4))}
    # q=1, b=1 gives queried sites 0,1,2. Add a second old edge
    # on a sixth site, with neither old edge touching the queried sites.
    old.add(frozenset((3, 5)))
    assert degree(disclosed) == degree(old) == 2
    assert degree(disclosed | old) == 3 and not stars(old, {0, 1, 2})
    # Maintain sparsity at ties and when weak coefficients are dropped.
    for h, x in product(range(-32, 33), repeat=2):
        if abs(h - x) < 8:
            new = x if abs(x) > 8 else 0
            assert abs(h - new) <= 16 and (h or not new)
    print(
        f"Incidence: {count} graph pairs, {naive} trial-only and {alternating} "
        "separate-ball misses. Zero slots, completion and threshold ties passed."
    )


def shells():
    # P=Z0 X1, Q=Z1, A=X0. On A, B=iPA, C=iQB, the Heisenberg
    # generator is the cross product with (2h,0,2g), where H=gP+hQ.
    # This gives an independent closed-form check on the stopped integral.
    def evolve(t, g, h, x, y, z):
        w = math.hypot(g, h)
        if w == 0:
            return x, y, z
        a, b = h / w, g / w
        c, s = math.cos(2 * w * t), math.sin(2 * w * t)
        d = (1 - c) * (a * x + b * z)
        return (c * x - b * s * y + a * d, c * y + s * (b * x - a * z), c * z + a * s * y + b * d)

    g = -0.43

    def difference(t, h):
        return tuple(x - y for x, y in zip(evolve(t, g, h, 1, 0, 0), evolve(t, g, 0, 1, 0, 0)))

    for h, t in product((-0.51, 0.29), (-1.12, 0.0, 0.8)):
        num = [0.0] * 3
        # Nested Simpson integration, including signs of both Jacobians.
        N = 64
        weights = [(1 if j in (0, N) else 4 if j % 2 else 2) / (3 * N) for j in range(N + 1)]
        for i, weight in enumerate(weights):
            u = t * i / N
            inner = sum(w * math.cos(2 * g * u * j / N) for j, w in enumerate(weights))
            vector = evolve(t - u, g, h, 0, 0, 4 * g * h * u * inner)
            for j in range(3):
                num[j] += t * weight * vector[j]
        for value, expected in zip(num, difference(t, h)):
            close(value, expected, 1e-8)
        assert math.hypot(*num) <= 2 * abs(g * h) * t * t + 1e-8
    # A zero coefficient in shell 2 still has a first-order effect.
    # Truncating to the old list alone would make this derivative zero.
    for power in (10, 20, 40):
        h = 2.0**-power
        value = difference(1.0, h)[2] / h
        close(value, (1 - math.cos(2 * g)) / g, 2 * h * h + 1e-13)
        assert abs(value) > 0.7
    # A pair of separated spins and a fresh XX link acting on ZI.
    # The real-center filter is checked via the two frequencies.
    for c in (0.5, 1.0):
        for power in (3, 12, 30):
            e = 2.0**-power
            induced = math.exp(-e * e) * math.sin(2 * c * e) / e
            assert 0.9 < induced <= 2 * c
    # Envelope (7) in log space at and away from the extremizer.
    beta, L, h = 1.3, 96, 2.0
    for m, c in product(range(1, 81), (-2.0, 0.0, 1.0)):
        for t in (-math.sqrt(2 * m), math.sqrt(2 * m), c + 0.125, -12.0):
            log_weight = (
                math.log(8 / math.sqrt(math.pi))
                + beta**2
                - (t - c) ** 2
                + abs(t - c)
                + m * math.log(L * h * abs(t))
                - math.lgamma(m + 1)
            )
            cap = (
                math.log(8)
                + beta**2
                + 0.5
                + c * c / 2
                + m * math.log(4 * L * h)
                - 0.5 * m * math.log(m)
            )
            assert log_weight <= cap
    print(
        "Locality: 6 signed two-shell integrals, zero-slot derivative, "
        "disconnected link and 960 envelope checks passed."
    )


def catalog():
    # Site paths with an independent far partner. Each term is an edge i--i+1.
    # Compare full projected instructions at site 0 as the partner varies.
    # Both components have an A. Allow walks to backtrack or stay in place.
    comparisons = 0
    n = 40
    for m in (1, 2, 3):

        def ball(i, r):
            return set(range(max(0, i - r), min(n, i + r + 1)))

        def terms(labels, depth):
            return frozenset(
                i
                for i in range(n - 1)
                if any(min(abs(i - j), abs(i + 1 - j)) < depth for j in labels)
            )

        def walks(prefix, left, inner):
            if not left:
                yield prefix
            else:
                for nxt in inner:
                    if abs(nxt - prefix[-1]) <= 1:
                        yield from walks(prefix + (nxt,), left - 1, inner)

        local = ball(0, m)
        known = {}
        for far in range(2 * m + 3, n):
            assert local.isdisjoint(ball(far, m))
            outer, inner = (terms((0, far), j) for j in (m, m - 1))
            here = frozenset(i for i in outer if i in local and i + 1 in local)
            assert here == terms((0,), m)
            assert here & inner == terms((0,), m - 1)
            for start in outer - inner:
                for walk in walks((start,), m - 1, inner):
                    inside = start in here
                    assert all((i in here) == inside for i in walk)
                    projected = tuple(
                        tuple(sorted(i for i in inner & here if abs(i - mark) > 1))
                        for mark in walk[:-1]
                    )
                    # All remote walks map to the same external marker.
                    # Ordering and side bits can just be copied verbatim.
                    key = walk if inside else None
                    value = (here, here & inner, projected)
                    assert known.setdefault(key, value) == value
                    comparisons += 1
        assert None in known
    print(
        f"Catalog: {comparisons} path-walk projections at m=1,2,3, "
        "shared instructions independent of distant labels."
    )


def conflicts():
    # Exact law for all simple graphs on five recipe vertices. Each mask
    # contributes an integer numerator in units of (2D)^(-5).
    verts = tuple(range(5))
    checks = graphs = overlap = 0
    for edges in subsets(combinations(verts, 2)):
        adj = [set() for j in verts]
        for i, j in edges:
            adj[i].add(j)
            adj[j].add(i)
        D = max(1, max(map(len, adj)))
        den = 2 * D
        counts = collections.Counter()
        for chosen in subsets(verts):
            retained = [j for j in chosen if not adj[j].intersection(chosen)]
            for word in subsets(retained):
                counts[word] += (den - 1) ** (len(verts) - len(chosen))
        for word in subsets(verts):
            forbidden = set().union(*(adj[j] for j in word))
            if forbidden.intersection(word):
                assert counts[word] == 0
                continue
            a = Fraction(1, den)
            prob = Fraction(counts[word], den ** len(verts))
            assert prob == a ** len(word) * (1 - a) ** len(forbidden)
            assert prob >= Fraction(1, (4 * D) ** len(word))
            marginals = a ** len(word) * (1 - a) ** sum(len(adj[j]) for j in word)
            if len(forbidden) < sum(len(adj[j]) for j in word):
                assert marginals < prob
                overlap += 1
            checks += 1
        graphs += 1
    assert overlap > 0
    print(
        f"Schedules: {graphs} conflict graphs, {checks} independent sets, "
        f"{overlap} failures of marginal multiplication (exact rationals)."
    )


def controls():
    # Direct Born probabilities on a phased GHZ state. Sum over input
    # amplitudes before squaring. The last control is sometimes ignored.
    spins = range(3)
    unitary = []
    for j, theta in enumerate((0.35, 0.8, 0.67)):
        a, b = math.cos(theta), math.sin(theta)
        phase = cmath.exp(1j * (j + 1) * 0.14)
        unitary.append(((phase * a, 1j * phase * b), (1j * phase * b, phase * a)))
    state = {(0, 0, 0): 1 / math.sqrt(2), (1, 1, 1): cmath.exp(0.37j) / math.sqrt(2)}

    def exact(word):
        return sum(
            u.conjugate()
            * v
            * math.prod(
                unitary[j][row[j]][col[j]] if j in word else int(row[j] == col[j]) for j in spins
            )
            for row, u in state.items()
            for col, v in state.items()
        )

    moment = {word: 0j for word in subsets(spins)}
    for bases in product((1, 1j), repeat=3):
        total = 0.0
        for signs in product((-1, 1), repeat=3):
            prob = 0.0
            for row in product((0, 1), repeat=3):
                amp = sum(
                    v
                    * math.prod(
                        (
                            (row[j] == col[j])
                            + signs[j] * bases[j].conjugate() * unitary[j][row[j]][col[j]]
                        )
                        / 2
                        for j in spins
                    )
                    for col, v in state.items()
                )
                prob += abs(amp) ** 2
            total += prob
            for word in moment:
                moment[word] += prob * math.prod(2 * bases[j] * signs[j] for j in word) / 8
        close(total, 1.0)
    for word, actual in moment.items():
        close(actual, exact(word))
    miss = abs(exact(tuple(spins)) - math.prod(exact((j,)) for j in spins))
    assert miss > 0.1
    print(
        f"Controls: 8 complex GHZ moments including ignored outcomes, "
        f"product-of-means error {miss:.6f}."
    )


def resources():
    for J in range(1, 53):
        p = [Fraction(1, 8 * 2 ** (J - j)) for j in range(J)]
        assert sum(p) < Fraction(1, 8)
        exact = sum(4**j * (8 + J - j) for j in range(J))
        assert exact * 9 <= (3 * 8 + 4) * 4**J
    # Explicit one-spin Bayes error from the two binomial laws.
    tests = 0
    for beta, eps, N in product((0.1, 1.0, 2.0), (0.01, 0.125, 0.5), range(31)):
        x = 2 * beta * eps
        p, q = gibbs([x, -x])
        err = (
            sum(
                math.comb(N, i) * min(p**i * q ** (N - i), q**i * p ** (N - i))
                for i in range(N + 1)
            )
            / 2
        )
        affinity = 2 * math.sqrt(p * q)
        close(affinity, 1 / math.cosh(x))
        assert err + 1e-13 >= affinity ** (2 * N) / 4
        assert affinity ** (2 * N) + 1e-13 >= math.exp(-N * x * x)
        for n in (1, 7, 31):
            assert (1 - err) ** n <= math.exp(-n * math.exp(-N * x * x) / 4) + 1e-13
        tests += 1
    print(f"Resources: 52 stage sums and {tests} binomial Bayes errors passed.")


COMMIT = "1fcd91335344c8e7983a90efe5d00e17245acda4"
FOLDER = "pc-13547-unknown-support"
SUBTREE = "62b97844863fd253fdf6591188e76eedf8719b10"
MANIFEST = "2b648286895b305661f25c04292704296449cd85e0b6ee874631d525aef4e21e"


def git_hash(kind, data):
    return hashlib.sha1(f"{kind} {len(data)}\0".encode() + data).hexdigest()


def git_tree(entries):
    def sort_key(item):
        name, mode, _ = item
        return (name + ("/" if mode == "40000" else "")).encode()

    data = b"".join(
        f"{mode} {name}\0".encode() + bytes.fromhex(oid)
        for name, mode, oid in sorted(entries, key=sort_key)
    )
    return git_hash("tree", data)


def metadata(parent):
    # Optional GitHub Git Data API replies. Do not print identities.
    tree_file, commit_file = parent / "tree.json", parent / "commit.json"
    if not (tree_file.exists() and commit_file.exists()):
        return
    t = json.loads(tree_file.read_bytes())
    c = json.loads(commit_file.read_bytes())
    assert not t["truncated"] and c["sha"] == COMMIT
    dirs = collections.defaultdict(list)
    for obj in t["tree"]:
        base, _, name = obj["path"].rpartition("/")
        dirs[base].append((name, obj["mode"].lstrip("0"), obj["sha"]))
    assert (FOLDER, "40000", SUBTREE) in dirs[""]
    for base, entries in list(dirs.items()):
        for name, mode, oid in entries:
            if mode == "40000":
                path = f"{base}/{name}" if base else name
                assert git_tree(dirs[path]) == oid
    assert git_tree(dirs[""]) == t["sha"] == c["tree"]["sha"]
    raw = "tree " + t["sha"] + "\n"
    for item in c["parents"]:
        raw += "parent " + item["sha"] + "\n"
    for role in ("author", "committer"):
        item = c[role]
        date = datetime.datetime.fromisoformat(item["date"].replace("Z", "+00:00"))
        raw += f"{role} {item['name']} <{item['email']}> {int(date.timestamp())} +0000\n"
    raw += "\n" + c["message"] + "\n"
    assert git_hash("commit", raw.encode()) == COMMIT
    print(f"Metadata: {len(dirs)} Git trees and unsigned commit reconstructed.")


def pinned(path):
    if (path / FOLDER).is_dir():
        path = path / FOLDER
    path = path.resolve()
    manifest = (path / "SHA256SUMS").read_bytes()
    assert hashlib.sha256(manifest).hexdigest() == MANIFEST, "wrong manifest"
    payload = {"SHA256SUMS": manifest}
    for line in manifest.decode().splitlines():
        digest, name = line.split()
        assert Path(name).name == name and name not in payload
        data = (path / name).read_bytes()
        assert hashlib.sha256(data).hexdigest() == digest, name
        payload[name] = data
    assert len(payload) == 11
    assert git_tree([(k, "100644", git_hash("blob", v)) for k, v in payload.items()]) == SUBTREE
    print("Pin: manifest, all 10 listed SHA-256 values and 11-blob subtree passed.")
    metadata(path.parent)

    # -I excludes the working directory, user packages and PYTHON* settings.
    # Feed verified bytes to stdin even for the unmodified run.
    def execute(code):
        return subprocess.run(
            [sys.executable, "-I", "-B", "-"],
            input=code,
            capture_output=True,
            timeout=60,
            check=False,
            cwd=path,
        )

    info = execute(b"import numpy; print(numpy.__version__)")
    if info.returncode:
        raise RuntimeError("Optional replay needs NumPy installed in this interpreter")
    start = time.perf_counter()
    result = execute(payload["check.py"])
    duration = time.perf_counter() - start
    assert result.returncode == 0 and not result.stderr, result.stderr
    assert result.stdout == payload["checks.txt"], "stdout mismatch"
    print(
        f"Replay: Python {sys.version.split()[0]}, NumPy {info.stdout.decode().strip()}, "
        f"{duration:.3f} s, all {len(result.stdout)} bytes equal."
    )
    # Patches refer only to locations in the pinned file. Expect the intended
    # assertion to fail, not an import failure, syntax error or other exception.
    changes = (
        (34, "sign=1", "sign=-1", 43, "reverse imaginary shift"),
        (54, "-1j", "1j", 55, "reverse tangent sign"),
        (77, "1j*", "-1j*", 95, "reverse nested commutator"),
        (138, "star(true,Q)", "star(proposal,Q)", 140, "remove truth additions"),
        (180, "2*v*y", "2*v.conjugate()*y", 182, "reverse second quadrature"),
        (194, "a**sum", "(1-a)*a**sum", 195, "double-count shared exclusion"),
        (203, "eta*edge", "0*edge", 209, "omit disconnected new link"),
    )
    for lineno, before, after, target, name in changes:
        lines = payload["check.py"].decode().splitlines(keepends=True)
        assert lines[lineno - 1].count(before) == 1
        lines[lineno - 1] = lines[lineno - 1].replace(before, after)
        run = execute("".join(lines).encode())
        trace = run.stderr.decode()
        assert run.returncode == 1 and trace.rstrip().endswith("AssertionError"), name
        assert re.search(rf'File "<stdin>", line {target}, in <module>', trace), trace
        print(f"Mutation rejected: {name} (edit L{lineno}, caught L{target}).")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--pinned-dir", type=Path, help="pinned folder or its solution subdirectory"
    )
    args = parser.parse_args()
    thermal()
    local_game()
    recursive_game()
    incidence()
    shells()
    catalog()
    conflicts()
    controls()
    resources()
    if args.pinned_dir:
        pinned(args.pinned_dir)
    print("PASS: all checks completed")


if __name__ == "__main__":
    main()
