#!/usr/bin/env python3
"""Exact finite checks for arXiv:2612.07571v1, Conjecture 5.4. No cutoff verdict."""
import os
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[key] = "1"

import argparse
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
import re


class Rejected(ValueError):
    pass


def require(ok, reason):
    if not ok:
        raise Rejected(reason)


def negative(name, expected, test):
    try:
        test()
    except Rejected as exc:
        if str(exc) != expected:
            raise
        print(f"REJECT as expected | {name} | {exc}")
    else:
        raise RuntimeError(f"negative control accepted: {name}")


def solve(a, b):
    """Solve AX=B for all columns in one exact Gauss-Jordan elimination."""
    n = len(a)
    z = [list(map(F, row + rhs)) for row, rhs in zip(a, b)]
    for k in range(n):
        pivot = next((j for j in range(k, n) if z[j][k]), None)
        require(pivot is not None, "singular system")
        z[k], z[pivot] = z[pivot], z[k]
        scale = z[k][k]
        z[k] = [x / scale for x in z[k]]
        for i in range(n):
            c = z[i][k]
            if i != k and c:
                z[i] = [x - c*y for x, y in zip(z[i], z[k])]
    return [row[n:] for row in z]


def identity(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]


def step(row, kernel):
    return [sum(x*y for x, y in zip(row, col)) for col in zip(*kernel)]


def probability(row):
    require(min(row) >= 0 and sum(row) == 1, "invalid probability vector")


def add(state, site):
    y = list(state)
    y[site] += 1
    return tuple(y)


def outcomes(state, site):
    """Four equally probable ordered pairs of jumps, including repeated results."""
    for jumps in product((-1, 1), repeat=2):
        y = list(state)
        y[site] -= 2
        for direction in jumps:
            target = site + direction
            if 0 <= target < len(y):
                y[target] += 1
        yield tuple(y)


def chain(m):
    n = m - 1
    stable = list(product((0, 1), repeat=n))
    size = len(stable)
    unit = identity(size)
    law = dict(zip(stable, unit))
    # Close the set of unstable states under all possible legal topplings.
    todo = [add(s, i) for s in stable for i in range(n)]
    transient = {}
    while todo:
        s = todo.pop()
        if s in law or s in transient:
            continue
        transient[s] = len(transient)
        for i, height in enumerate(s):
            if height >= 2:
                todo.extend(outcomes(s, i))

    # First-step equations for leftmost toppling, with stable boundary data.
    a, b = identity(len(transient)), []
    for s, j in transient.items():
        rhs = [F(0)] * size
        i = next(k for k, h in enumerate(s) if h >= 2)
        for y in outcomes(s, i):
            if y in transient:
                a[j][transient[y]] -= F(1, 4)
            else:
                rhs = [x + p/4 for x, p in zip(rhs, law[y])]
        b.append(rhs)
    law.update(zip(transient, solve(a, b)))
    for s in transient:
        probability(law[s])
        for i, height in enumerate(s):
            if height >= 2:
                rows = [law[y] for y in outcomes(s, i)]
                require([sum(col)/4 for col in zip(*rows)] == law[s],
                        "toppling residual")
    # Two boundary choices each act as the identity.
    actions = [unit] + [[law[add(s, i)] for s in stable] for i in range(n)] + [unit]
    kernel = [[sum(col)/(m+1) for col in zip(*rows)] for rows in zip(*actions)]
    for row in kernel:
        probability(row)
    return stable, actions, kernel, len(transient)


def stationary(kernel):
    n = len(kernel)
    a = [[p - int(i == j) for j, p in enumerate(col)]
         for i, col in enumerate(zip(*kernel))]
    a[-1] = [1]*n
    pi = [r[0] for r in solve(a, [[0]]*(n-1) + [[1]])]
    probability(pi)
    require(step(pi, kernel) == pi, "stationarity")
    return pi


def upper(m, a):
    """Proposition 4.3, both ceilings computed without logarithmic rounding."""
    s = 4*m/a
    t = 0
    while a*a*F(5, 3)**(2*t) < 2**(m-1):
        t += 1
    return -(-s.numerator // s.denominator) + t


def first(values, level):
    return next(i for i, x in enumerate(values) if x <= level)


def check_times(ds, m, lo, hi):
    for level, t in [(F(1, 4), lo), (F(3, 4), hi)]:
        require(type(t) is int and 0 <= t < len(ds), "time outside profile")
        require(ds[t] <= level and (t == 0 or ds[t-1] > level), "wrong first crossing")
        require(t <= upper(m, level), "Proposition 4.3 violated")


def verify(m):
    states, actions, p, nt = chain(m)
    pi = stationary(p)
    require(all(step(pi, op) == pi for op in actions), "single-addition stationarity")
    if m == 2:
        one_site(p)
    if m == 3:
        two_sites(actions[1][states.index((1, 0))])
        require(pi == [F(7, 48), F(13, 48), F(13, 48), F(5, 16)],
                "two-site stationary law")
    # Compute every start separately. Check the empty-start identity and the
    # mass-tail obstruction at every integer time through the last crossing.
    rows = identity(len(states))
    ds = []
    for t in range(upper(m, F(1, 4)) + 1):
        distances = [sum(abs(x-y) for x, y in zip(row, pi))/2 for row in rows]
        d = max(distances)
        require(d == distances[0], "empty start is not worst")
        require(not ds or d <= ds[-1], "distance increased")
        tail = sum(v for s, v in zip(states, pi) if sum(s) > t)
        fair = F(sum(comb(m-1, k) for k in range(t+1, m)), 2**(m-1))
        require(d >= tail >= fair, "mass-tail bound")
        ds.append(d)
        if d <= F(1, 4):
            break
        rows = [step(row, p) for row in rows]
    require(ds[-1] <= F(1, 4), "failed to mix by finite upper bound")
    if m == 2:
        require(ds == [F(1, 2), F(1, 6)], "one-site TV profile")
    if m == 3:
        require(ds == [F(41, 48), F(17, 48), F(3, 16)], "two-site TV profile")
    lo, hi = first(ds, F(1, 4)), first(ds, F(3, 4))
    check_times(ds, m, lo, hi)
    expected = {2: (1, 0), 3: (2, 1), 4: (4, 1), 5: (5, 2)}
    require((lo, hi) == expected[m], "threshold regression")
    ratio = str(F(lo, hi)) if hi else "undefined (zero denominator)"
    print(f"m={m} | stable={len(states)} unstable={nt} | d(0)={ds[0]} "
          f"| T(1/4)={lo} T(3/4)={hi} | ratio={ratio}")
    return ds, lo, hi


def one_site(p):
    require(p == [[F(2, 3), F(1, 3)], [F(1, 3), F(2, 3)]], "wrong one-site kernel")


def two_sites(row):
    # Absorption from (2,0) for m=3. A return through (0,2) has probability 1/16.
    require(row == [F(1, 3), F(8, 15), F(2, 15), F(0)], "wrong two-site toppling")


HEADINGS = (
    "Field", "Statement", "Best known result", "Why it matters",
    "How an answer can be checked", "Sources", "Materials", "Tools used",
    "AI trajectory", "Contributors", "Confirmation", "Credit consent",
)
RATIO = r"\lim_{m\to\infty}\frac{T_m(\varepsilon)}{T_m(1-\varepsilon)}=1."
BOUND = (r"\frac12\le\liminf_{m\to\infty}\frac{T_m(a)}{m-1}"
         r"\le\limsup_{m\to\infty}\frac{T_m(a)}{m-1}"
         r"\le\frac4a+\frac{\log 2}{2\log(5/3)}.")


def display(body, target, reason):
    blocks = re.findall(r"\$\$(.*?)\$\$", body, re.S)
    require(any("".join(b.split()) == "".join(target.split()) for b in blocks), reason)


def check_text(text):
    require(text.startswith("[New problem] "), "title prefix")
    parts = re.split(r"^### (.+)$", text, flags=re.M)
    require(tuple(parts[1::2]) == HEADINGS, "issue headings")
    fields = dict(zip(HEADINGS, parts[2::2]))
    require(all(x.strip() for x in fields.values()), "empty field")
    statement = fields["Statement"]
    require(all(token in statement for token in (
        "all $m+1$ sites", "independently", "counts as a step",
        r"\max_{\eta\in\Sigma_m}\frac12", r"d_m(t)\le a", r"0<\varepsilon<1/2",
        "Conjecture 5.4", "https://arxiv.org/pdf/2612.07571v1#page=23")),
        "model or quantifier")
    display(statement, RATIO, "cutoff formula")
    display(fields["Best known result"], BOUND, "Theorem 1.2 formula")
    require("Theorem 1.2" in fields["Best known result"] and
            "Lemma 4.4" in fields["Best known result"], "baseline attribution")
    require("https://arxiv.org/abs/2612.07571v1" in fields["Sources"], "source ID")
    require(all(fields[k].count("- [ ]") == 2 for k in ("Confirmation", "Credit consent"))
            and "[x]" not in text.lower(), "consent not reserved")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--proposal", type=Path, help="require and audit the given Markdown draft")
    args = parser.parse_args()
    draft = args.proposal if args.proposal is not None else Path(__file__).with_name("proposal.md")
    print("Exact stochastic sandpile checks | arXiv:2612.07571v1")
    print("Time starts at 0. Each sink addition consumes one step.")
    for m in range(2, 6):
        ds, lo, hi = verify(m)
    print("PASS | all legal topplings, stationarity, empty start, mass tails, finite upper bound")
    negative("omit both sinks", "wrong one-site kernel", lambda: one_site([[0, 1], [1, 0]]))
    negative("force one jump each way", "wrong two-site toppling",
             lambda: two_sites([0, 1, 0, 0]))
    negative("supply a noninteger time", "time outside profile",
             lambda: check_times(ds, 5, F(1, 2), hi))
    negative("swap crossing times", "wrong first crossing",
             lambda: check_times(ds, 5, hi, lo))
    negative("use asymptotic claim as a finite identity", "wrong first crossing",
             lambda: check_times(ds, 5, hi, hi))
    if args.proposal is not None or draft.is_file():
        text = draft.read_text(encoding="utf-8")
        check_text(text)
        print("PASS | 12 issue headings, model tokens, cutoff ratio, published bound, source, consent")
        for name, old, new, err in (
            ("drop field", "### Sources", "### References", "issue headings"),
            ("change drive", "all $m+1$ sites", "interior sites", "model or quantifier"),
            ("repeat same threshold", r"T_m(1-\varepsilon)", r"T_m(\varepsilon)", "cutoff formula"),
            ("alter upper bound", r"\frac4a", r"\frac2a", "Theorem 1.2 formula"),
            ("wrong normalization", r"\frac{T_m(a)}{m-1}", r"\frac{T_m(a)}m", "Theorem 1.2 formula"),
            ("wrong identifier", "abs/2612.07571v1", "abs/invalid", "source ID"),
            ("precheck consent", "- [ ]", "- [x]", "consent not reserved"),
        ):
            negative(name, err, lambda: check_text(text.replace(old, new, 1)))
    else:
        print("SKIP | standalone run without adjacent proposal.md")
    print("PASS | all requested checks and rejection controls")
    print("Scope: finite baselines only. Conjecture 5.4 requires an asymptotic proof or disproof.")


if __name__ == "__main__":
    try:
        main()
    except (Rejected, OSError) as exc:
        raise SystemExit(f"FAIL | {exc}")
