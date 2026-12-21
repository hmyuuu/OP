#!/usr/bin/env python3
"""Offline exact checks for the multi-floor TASEP proposal. No theorem prover."""
import argparse
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import re
import sys


WEIGHTS = (9, 9, 0, 6, 15, 9, 4, 6, 9)


class Invalid(ValueError):
    """The candidate violates a specific verification condition."""


def require(condition, reason):
    if not condition:
        raise Invalid(reason)


def reject(label, expected, test):
    try:
        test()
    except Invalid as exc:
        if str(exc) != expected:
            raise RuntimeError(f"{label} failed for an unexpected reason: {exc}") from exc
        print(f"EXPECTED FAIL | {label} | {exc}")
        return
    raise RuntimeError(f"bad control accepted: {label}")


def change(q, i, step):
    return q[:i] + (q[i] + step,) + q[i+1:]


def moves(q, c, a, b):
    """List only jumps changing the state. Each interior jump has rate one."""
    if q[0] < c:
        yield change(q, 0, 1), a
    for i in range(len(q)-1):
        if q[i] > q[i+1]:
            yield change(change(q, i, -1), i+1, 1), F(1)
    if q[-1] > 0:
        yield change(q, len(q)-1, -1), b


def solve(n, c, a, b):
    """Solve the transposed generator equations on the full finite state space."""
    states = list(product(range(c+1), repeat=n))
    index = {q: i for i, q in enumerate(states)}
    d = len(states)
    matrix = [[F(0)]*(d+1) for _ in states]
    for j, q in enumerate(states):
        for target, rate in moves(q, c, a, b):
            matrix[index[target]][j] += rate
            matrix[j][j] -= rate
    # One redundant balance row is replaced by total mass 1.
    matrix[-1] = [F(1)]*(d+1)
    for k in range(d):
        pivot = next((i for i in range(k, d) if matrix[i][k]), None)
        require(pivot is not None, "singular system")
        matrix[k], matrix[pivot] = matrix[pivot], matrix[k]
        row = matrix[k]
        scale = row[k]
        for j in range(k, d+1):
            row[j] /= scale
        for i in range(k+1, d):
            mult = matrix[i][k]
            if mult:
                for j in range(k, d+1):
                    if row[j]:
                        matrix[i][j] -= mult*row[j]
    p = [F(0)]*d
    for i in reversed(range(d)):
        p[i] = matrix[i][-1] - sum(matrix[i][j]*p[j] for j in range(i+1, d))
    return dict(zip(states, p))


def certify(n, c, a, b, p, claimed=None):
    """Reconstruct inflow from predecessor states independently of moves()."""
    require(set(p) == set(product(range(c+1), repeat=n)), "state coverage")
    require(all(type(x) is F and x >= 0 for x in p.values()), "probability format/sign")
    require(sum(p.values()) == 1, "normalization")
    for q, mass in p.items():
        incoming = F(0)
        if q[0] > 0:
            incoming += a*p[(q[0]-1,) + q[1:]]
        if q[-1] < c:
            incoming += b*p[q[:-1] + (q[-1]+1,)]
        out_rate = a*(q[0] < c) + b*(q[-1] > 0)
        for i, (x, y) in enumerate(zip(q, q[1:])):
            out_rate += int(x > y)
            # Predecessor (x+1, y-1) must have a strictly positive gradient.
            if x < c and y > 0 and x+1 > y-1:
                incoming += p[q[:i] + (x+1, y-1) + q[i+2:]]
        require(incoming == mass*out_rate, "stationary balance")
    current = a*sum(w for q, w in p.items() if q[0] < c)
    for i in range(n-1):
        across = sum(w for q, w in p.items() if q[i] > q[i+1])
        require(across == current, "bond current")
    require(b*sum(w for q, w in p.items() if q[-1] > 0) == current, "exit current")
    if claimed is not None:
        require(type(claimed) is F, "current must be an exact fraction")
        require(current == claimed, "wrong finite current")
    return current


def flip(q, c):
    return tuple(c-x for x in reversed(q))


def max_min(left, right):
    """Tables are ordered by capacity 1,...,c. No zero-capacity entry."""
    require(len(left) == len(right) > 0, "reference table shape")
    return max(min(x, y) for x, y in zip(reversed(left), right))


def one_floor(r):
    u = min(r, F(1, 2))
    return u*(1-u)


def run_math():
    r = F(1, 3)
    quarter = F(1, 4)
    # Exact c=1 product law for complementary boundary rates.
    for n in range(1, 6):
        p = solve(n, 1, r, 1-r)
        for q, mass in p.items():
            require(mass == r**sum(q)*(1-r)**(n-sum(q)), "product baseline")
        certify(n, 1, r, 1-r, p, F(2, 9))
    print("PASS | c=1, rates 1/3 and 2/3, N=1..5 | product law, J_N=2/9")

    # A finite exact certificate independent of elimination. The state 02 is transient.
    ref = dict(zip(product(range(3), repeat=2), (F(w, 67) for w in WEIGHTS)))
    certify(2, 2, r, r, ref, F(16, 67))
    require(solve(2, 2, r, r) == ref, "two-site certificate")
    flows = [w*sum(3*rate for _, rate in moves(q, 2, r, r)) for q, w in zip(ref, WEIGHTS)]
    require(flows == [9, 18, 0, 24, 30, 18, 12, 24, 9], "scaled flow matrix")
    print("PASS | N=c=2, rates 1/3 and 1/3 | weights 9 9 0 / 6 15 9 / 4 6 9 over 67")
    print("PASS | all 9 balance equations, entry, bond and exit | J_2=16/67")

    # Unit-exit chains have a monotone length coupling (see README).
    for c in (1, 2):
        seq = [certify(m, c, r, F(1), solve(m, c, r, F(1))) for m in range(1, 5)]
        require(all(x >= y for x, y in zip(seq, seq[1:])), "unit-exit monotonicity")
        print(f"PASS | unit exit, c={c}, entry 1/3, M=1..4 | " + ", ".join(map(str, seq)))

    # Exact finite currents. Neither convergence nor monotonicity in N is assumed.
    a, b = F(3, 10), F(2, 5)
    for n, c in ((2, 2), (3, 2), (4, 2), (3, 3)):
        p, dual = solve(n, c, a, b), solve(n, c, b, a)
        j = certify(n, c, a, b, p)
        certify(n, c, b, a, dual, j)
        require(all(w == dual[flip(q, c)] for q, w in p.items()), "particle-hole law")
        print(f"PASS | N={n}, c={c}, rates 3/10 and 2/5 | J_N={j} | reflected law checked")

    # Check indexing and the analytic consequences of the known one-floor law.
    grid = (F(1, 5), r, F(1, 2), F(2, 3), F(1))
    for a, b in product(grid, repeat=2):
        v = min(a, b, F(1, 2))
        require(max_min([one_floor(a)], [one_floor(b)]) == v*(1-v), "c=1 reduction")
    require(one_floor(r) == F(2, 9) and one_floor(F(1)) == quarter, "c=1 reference")
    # If phi(r,2) >= phi(r,1), both floor choices give the same answer.
    for upper in (F(2, 9), F(7, 30), quarter):
        table = [one_floor(r), upper]
        require(max_min(table, table) == F(2, 9), "two-floor tie")
    # Synthetic monotone tables test an interior optimizer and both endpoints.
    left = [F(1, 10), F(1, 5), quarter]
    right = [F(1, 8), F(3, 16), F(2, 9)]
    require(max_min(left, right) == max_min(right, left) == F(3, 16), "floor indexing")
    require(max_min(left, [quarter]*3) == max_min([quarter]*3, left) == quarter,
            "endpoint optimizer")
    print("PASS | c=1 reduction on 25 rate pairs, tied, endpoint and interior optima")
    require(F(16, 67)-F(2, 9) == F(10, 603), "finite versus limiting distinction")
    print("PASS | c=2, rates 1/3 and 1/3 | predicted limit 2/9, J_2 minus prediction 10/603")

    def check(p, current=F(16, 67)):
        return certify(2, 2, r, r, p, current)

    reject("limit substituted for J_2", "wrong finite current", lambda: check(ref, F(2, 9)))
    reject("rounded current", "current must be an exact fraction", lambda: check(ref, 0.2388))
    bad = ref.copy()
    del bad[(0, 2)]
    reject("missing zero-mass state", "state coverage", lambda: check(bad))
    bad = ref.copy()
    bad[(0, 0)] += F(1, 67)
    reject("extra mass", "normalization", lambda: check(bad))
    bad[(0, 1)] -= F(1, 67)
    reject("mass moved between two states", "stationary balance", lambda: check(bad))
    bad = ref.copy()
    bad[(0, 2)], bad[(0, 0)] = F(-1, 67), F(10, 67)
    reject("negative probability", "probability format/sign", lambda: check(bad))
    reject("missing floor", "reference table shape", lambda: max_min(left, right[:-1]))


HEADINGS = ("Field", "Statement", "Best known result", "Why it matters",
            "How an answer can be checked", "Sources", "Materials", "Tools used",
            "AI trajectory", "Contributors", "Confirmation", "Credit consent")
TARGET = (r"\lim_{N\to\infty}J_N(\alpha,\beta;c)"
          r"=\max_{\ell\in\{1,\ldots,c\}}"
          r"\min\{\phi(\alpha,c-\ell+1),\phi(\beta,\ell)\}.")


def check_text(doc):
    require(re.match(r"^# \[New problem\] \S[^\n]*\n", doc), "issue title")
    parts = re.split(r"^### (.+)$", doc, flags=re.MULTILINE)
    require(tuple(parts[1::2]) == HEADINGS, "issue headings")
    sections = dict(zip(HEADINGS, (s.strip() for s in parts[2::2])))
    require(all(sections.values()), "empty field")
    s = re.sub(r"[\s`]+", "", sections["Statement"])
    require(r"$q_i>q_{i+1}$" in s and r"$0<\alpha,\beta\le1$" in s, "model domain/rule")
    require(r"\phi(r,k)=\lim_{M\to\infty}J_M(r,1;k)." in s, "reference limit")
    require(TARGET in s, "limiting formula")
    example = sections["How an answer can be checked"]
    require("$J_2=16/67$" in example and "$2/9$" in example
            and str(WEIGHTS).replace(" ", "") in example, "baseline transcription")
    for url in ("https://arxiv.org/abs/2603.13610", "https://arxiv.org/pdf/2603.13610",
                "https://link.springer.com/content/pdf/10.1007/s10955-026-03671-6.pdf"):
        require(url in sections["Sources"], "primary link")
    for key in ("Confirmation", "Credit consent"):
        require(sections[key].count("- [ ]") == 2 and "[x]" not in sections[key].lower(),
                "unconfirmed consent")


def run_text(path):
    doc = path.read_text(encoding="utf-8")
    check_text(doc)
    print("PASS | draft title, 12 fields, model, formula, baseline, source links, unchecked boxes")
    for old, new, why in [
        ("### Field", "### Topic", "issue headings"),
        (r"q_i>q_{i+1}", r"q_i\ge q_{i+1}", "model domain/rule"),
        ("J_M(r,1;k)", "J_M(1,1;k)", "reference limit"),
        (r"c-\ell+1", r"c-\ell", "limiting formula"),
        ("16/67", "16/68", "baseline transcription"),
        ("2603.13610", "missing-id", "primary link"),
        ("- [ ]", "- [x]", "unconfirmed consent"),
    ]:
        reject(f"draft mutation {old} -> {new}", why,
               lambda: check_text(doc.replace(old, new)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--proposal", type=Path, help="require and check this local Markdown draft")
    args = parser.parse_args()
    run_math()
    local = Path("proposal.md")
    if args.proposal is not None or local.is_file():
        run_text(args.proposal or local)
    else:
        print("SKIP | no local proposal.md, running standalone mathematics checks only")
    print("PASS | all enabled checks passed and all negative controls were rejected")
    print("Scope: finite baselines and transcription only. The limiting conjecture remains unverified.")


if __name__ == "__main__":
    try:
        main()
    except (Invalid, RuntimeError, OSError) as error:
        print(f"FAIL | {error}", file=sys.stderr)
        sys.exit(1)
