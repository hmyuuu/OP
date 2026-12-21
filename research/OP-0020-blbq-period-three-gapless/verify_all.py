#!/usr/bin/env python3
"""Exact small-ring checks for the spin-1 period-three gap proposal (stdlib)."""
import argparse
import re
from fractions import Fraction as Q
from itertools import product
from pathlib import Path


class Invalid(ValueError):
    """A proposed baseline, convention or document failed validation."""


def require(ok, reason):
    if not ok:
        raise Invalid(reason)


def zeros(n):
    return [[0] * n for _ in range(n)]


def check_bond(g):
    """Check X+gX^2 against g I + swap + (g-1)|s><s| in magnetic basis."""
    pairs = list(product((-1, 0, 1), repeat=2))
    x = zeros(9)
    for j, (a, b) in enumerate(pairs):
        x[j][j] = a * b
        for t in (-1, 1):
            # Nonzero spin-one ladder coefficients are sqrt(2) on both sites.
            if (a+t, b-t) in pairs:
                x[pairs.index((a+t, b-t))][j] = 1
    def s(a, b):
        return (1 if a else -1) if a+b == 0 else 0
    for i, p in enumerate(pairs):
        for j, q in enumerate(pairs):
            x2 = sum(x[i][k] * x[k][j] for k in range(9))
            alt = g * (i == j) + (p == q[::-1]) + (g-1)*s(*p)*s(*q)
            require(x[i][j] + g*x2 == alt, "bond identity")


def ring(length, g, wrap=True):
    # Every integer-spin multiplet contains M=0, also at fixed momentum.
    words = [w for w in product((-1, 0, 1), repeat=length) if sum(w) == 0]
    index = {w: j for j, w in enumerate(words)}
    shift = [index[w[-1:]+w[:-1]] for w in words]
    h = zeros(len(words))
    for j, w in enumerate(words):
        for a in range(length if wrap else length-1):
            b = (a+1) % length
            swapped = list(w)
            swapped[a], swapped[b] = w[b], w[a]
            h[j][j] += g
            h[index[tuple(swapped)]][j] += 1
            if w[a] + w[b] == 0:
                for m in (-1, 0, 1):
                    swapped[a], swapped[b] = m, -m
                    sign = 1 if (m == 0) == (w[a] == 0) else -1
                    h[index[tuple(swapped)]][j] += (g-1)*sign
    for i, ti in enumerate(shift):
        for j, tj in enumerate(shift):
            require(h[i][j] == h[j][i], "Hermiticity")
            require(h[i][j] == h[ti][tj], "periodic translation")
    return h, shift


def period_three(shift):
    """Integer basis of ker(I+T+T^2). Two differences per eligible orbit."""
    cols = []
    seen = set()
    for i in range(len(shift)):
        if i in seen:
            continue
        orbit = []
        j = i
        while j not in seen:
            orbit.append(j)
            seen.add(j)
            j = shift[j]
        require(j == i, "invalid translation")
        if len(orbit) % 3 == 0:
            for r in range(2):
                col = {k: 1 for k in orbit[r::3]}
                col.update({k: -1 for k in orbit[2::3]})
                cols.append(col)
    for col in cols:
        for i, j in enumerate(shift):
            require(sum(col.get(k, 0) for k in (i, j, shift[j])) == 0,
                    "wrong momentum")
    return cols


def compress(h, cols):
    # Columns need not be orthonormal. Keep the metric B^T B.
    a = zeros(len(cols))
    b = zeros(len(cols))
    for i, u in enumerate(cols):
        for j, v in enumerate(cols):
            a[i][j] = sum(h[r][s]*x*y for r, x in u.items() for s, y in v.items())
            b[i][j] = sum(x*v.get(r, 0) for r, x in u.items())
    return a, b


def forms(length, g, wrap=True):
    check_bond(g)
    h, shift = ring(length, g, wrap)
    cols = period_three(shift)
    require((len(h), len(cols)) == {3: (7, 4), 6: (141, 48)}[length],
            "wrong Hilbert space or momentum sector")
    return (h, None), compress(h, cols)


def sign_at(form, energy):
    """Sign of lowest eigenvalue minus energy. Symmetric Bareiss elimination."""
    a, b = form
    p, q = energy.numerator, energy.denominator
    n = len(a)
    # Only lower triangle is used. B is the identity for the full M=0 block.
    m = [[q*a[i][j] - p*((i == j) if b is None else b[i][j])
          for j in range(i+1)] for i in range(n)]
    prev = 1
    singular = False
    for k, row in enumerate(m):
        pivot = row[k]
        if pivot < 0:
            return -1
        if pivot == 0:
            if any(m[i][k] for i in range(k+1, n)):
                return -1  # a 2x2 principal submatrix has negative determinant
            singular = True
            continue
        for i in range(k+1, n):
            u = m[i]
            x = u[k]
            for j in range(k+1, i+1):
                u[j], rem = divmod(pivot*u[j] - x*m[j][k], prev)
                require(rem == 0, "nonexact division")
        prev = pivot
    return 0 if singular else 1


TABLE = r"""| $L$ | $\gamma$ | $E_0$ | $E_q$ | $\Delta_L$ |
|---:|---:|---:|---:|---:|
| 3 | 2 | 3 | 6 | 3 |
| 6 | 2 | (7.536787, 7.536788) | (8.914761, 8.914762) | (1.377973, 1.377975) |
| 6 | 4 | (19.592856, 19.592857) | (20.983047, 20.983048) | (1.390190, 1.390192) |"""
HEADINGS = ("Field", "Statement", "Best known result", "Why it matters",
            "How an answer can be checked", "Sources", "Materials", "Tools used",
            "AI trajectory", "Contributors", "Confirmation", "Credit consent")
PAPERS = ("2609.38074", "cond-mat/9605105", "cond-mat/0607173",
          "2005.03643", "2604.12975")


def parse_interval(s):
    if re.fullmatch(r"[0-9]{1,2}", s):
        return Q(s), Q(s)
    m = re.fullmatch(r"\(([0-9]{1,2}\.[0-9]{6}), ([0-9]{1,2}\.[0-9]{6})\)", s)
    require(m is not None, "interval syntax")
    lo, hi = map(Q, m.groups())
    require(lo < hi, "interval order")
    return lo, hi


def parse_rows(table):
    lines = table.splitlines()
    require(len(lines) == 5 and lines[:2] == TABLE.splitlines()[:2], "table header or length")
    rows = []
    for line, (length, g) in zip(lines[2:], ((3, 2), (6, 2), (6, 4))):
        m = re.fullmatch(r"\| ([36]) \| ([24]) \| ([^|]+) \| ([^|]+) \| ([^|]+) \|", line)
        require(m and m.groups()[:2] == (str(length), str(g)), "case list")
        ground, target, gap = map(parse_interval, m.groups()[2:])
        width = Q(1, 10**6) if length == 6 else Q(0)
        require(ground[1]-ground[0] == target[1]-target[0] == width, "energy precision")
        require(target[0] > ground[1], "ground not excluded")
        require(gap == (target[0]-ground[1], target[1]-ground[0]), "gap subtraction")
        rows.append((length, g, ground, target))
    return rows


def document(src):
    lines = src.splitlines()
    require(lines and re.fullmatch(r"# \[New problem\] \S.*", lines[0]), "title")
    parts = re.split(r"^### (.+)$", src, flags=re.M)
    require(tuple(parts[1::2]) == HEADINGS, "issue headings")
    sections = dict(zip(parts[1::2], parts[2::2]))
    require(all(v.strip() for v in sections.values()), "empty section")
    for marker in (r"L=3n", r"\gamma>1", r"q=\pm 2\pi/3", r"E>E_0",
                   r"\sum_{j=1}^L (X_j+\gamma X_j^2)", r"\mathbf S_{L+1}=\mathbf S_1",
                   r"Tv=e^{iq}v", r"\Delta_L(\gamma)=E_q-E_0",
                   r"\lim_{n\to\infty}\Delta_{3n}(\gamma)=0"):
        require(marker in sections["Statement"], "missing problem convention")
    urls = re.findall(r"https://arxiv\.org/pdf/([^)\s]+)", sections["Sources"])
    require(sorted(urls) == sorted(PAPERS), "primary PDF list")
    require(len(re.findall(r"^- \[ \] ", src, re.M)) == 4 and
            not re.search(r"^- \[[xX]\]", src, re.M), "unconfirmed consent")
    return "\n".join(line for line in sections["How an answer can be checked"].splitlines()
                     if line.startswith("|"))


def check_enclosure(form, interval):
    lo, hi = interval
    if lo == hi:
        require(sign_at(form, lo) == 0, "wrong exact minimum")
    else:
        require(sign_at(form, lo) == 1, "invalid lower endpoint")
        require(sign_at(form, hi) == -1, "invalid upper endpoint")


def reject(name, expected, test):
    try:
        test()
    except Invalid as e:
        if str(e) != expected:
            raise
        print("REJECT", name, "-", str(e))
        return
    raise AssertionError("negative control accepted: " + name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--proposal", type=Path, help="also check the draft and its printed table")
    args = parser.parse_args()
    table = TABLE
    if args.proposal:
        src = args.proposal.read_text(encoding="utf-8")
        table = document(src)
        print("PASS issue title, 12 headings, convention markers, five PDF links, unchecked boxes")
    rows = parse_rows(table)
    print("PASS baseline format, interval widths and gap arithmetic")
    samples = {}
    for (length, g, ground, target), line in zip(rows, table.splitlines()[2:]):
        whole, pair = forms(length, g)
        require(sign_at((pair[1], None), Q(0)) == 1, "singular momentum basis")
        check_enclosure(whole, ground)
        check_enclosure(pair, target)
        print("PASS M=0 dim=%d, paired q dim=%d" % (len(whole[0]), len(pair[0])), line)
        samples[length, g] = (whole, pair)
    require(table == TABLE, "baseline transcription")
    print("Negative controls (each must be rejected)")
    reject("open chain", "periodic translation", lambda: forms(6, 2, wrap=False))
    reject("wrong three-site ground", "wrong exact minimum",
           lambda: check_enclosure(samples[3, 2][0], (Q(4), Q(4))))
    reject("global minimum used in q sector", "invalid upper endpoint",
           lambda: check_enclosure(samples[6, 2][1], rows[1][2]))
    reject("shifted sector interval", "invalid lower endpoint",
           lambda: check_enclosure(samples[6, 2][1], tuple(x+1 for x in rows[1][3])))
    reject("wrong gap", "gap subtraction", lambda: parse_rows(table.replace("1.377973", "1.377972")))
    reject("NaN", "interval syntax", lambda: parse_rows(table.replace("8.914761", "NaN")))
    reject("duplicate case", "case list", lambda: parse_rows(table.replace("| 6 | 4 |", "| 6 | 2 |")))
    if args.proposal:
        reject("renamed heading", "issue headings",
               lambda: document(src.replace("### Statement", "### Question")))
        reject("altered arXiv ID", "primary PDF list",
               lambda: document(src.replace("2609.38074", "2609.38075")))
        reject("reversed coupling", "missing problem convention",
               lambda: document(src.replace(r"X_j+\gamma", r"X_j-\gamma")))
        reject("wrong momentum", "missing problem convention",
               lambda: document(src.replace(r"2\pi/3", r"2\pi/5")))
        reject("ground counted as excitation", "missing problem convention",
               lambda: document(src.replace("E>E_0", "E>=E_0")))
    print("PASS finite benchmarks and controls only. Infinite-length conjecture requires proof.")


if __name__ == "__main__":
    main()
