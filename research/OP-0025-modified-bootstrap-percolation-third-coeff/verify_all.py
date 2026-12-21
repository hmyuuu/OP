#!/usr/bin/env python3
"""Offline checks for the OP-0025 draft. No proof of the conjecture is attempted."""
import argparse
import os
from fractions import Fraction as F
from itertools import combinations, permutations, product
from pathlib import Path
import re
import sys

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[variable] = "1"


class Invalid(ValueError):
    pass


def require(condition, message):
    if not condition:
        raise Invalid(message)


HEADINGS = (
    "Field", "Statement", "Best known result", "Why it matters",
    "How an answer can be checked", "Sources", "Materials", "Tools used",
    "AI trajectory", "Contributors", "Confirmation", "Credit consent",
)
PDF = "https://arxiv.org/pdf/2612.27602v1#page="
ABS = "https://arxiv.org/abs/2612.27602v1"
# Literal mathematical transcription, checked against pp. 3, 4 and 62.
MATH = (
    r"a=\sqrt{2+\sqrt2},\qquad \lambda_1=\frac{\pi^2}{6},\qquad"
    r"\lambda_2=\frac{a}{2},\qquad \lambda_3=a(2\log 2+1-\log a).",
    r"B(p)=\frac{\lambda_1}{p}-\frac{\lambda_2\log(1/p)}{\sqrt p},"
    r"\qquad D_p=\sqrt p\,\bigl[B(p)-\log(\max\{1,\tau\})\bigr].",
    r"\lim_{p\downarrow0}\mathbb P_p\bigl(|D_p-c|>\varepsilon\bigr)=0.",
    r"\exp\!\left(B(p)-\frac{C}{\sqrt p}\right)\le \tau \le"
    r"\exp\!\left(B(p)-\frac{\lambda_3}{\sqrt p}+p^{-9/20}\right).",
)


def check_draft(text):
    require(re.fullmatch(r"\[New problem\] .+\?", text.split("\n")[0]), "title")
    require(tuple(re.findall(r"^#+ (.+)$", text, re.M)) == HEADINGS, "headings")
    sections = re.split(r"^### .+\n", text, flags=re.M)[1:]
    require(all(s.strip() for s in sections), "empty section")
    require("at least one infected horizontal neighbour and at least one infected vertical neighbour"
            in sections[1] and "update simultaneously" in sections[1], "growth rule")
    require(r"\tau=\inf\{t\ge0:0\in A_t\}" in sections[1], "hitting time")
    require(r"finite constant $c>\lambda_3$" in sections[1] and
            r"for every $\varepsilon>0$" in sections[1], "strict target")
    require("Conjecture 8.2, p. 62" in sections[1] and "Theorem 1.1, Eq. (6)" in sections[2],
            "source locators")
    require(r"\lambda_3-p^{1/20}\le D_p\le C" in sections[2], "rescaled bound")
    blocks = re.findall(r"^\$\$\n(.*?)\n\$\$$", text, re.M | re.S)
    strip = lambda expr: "".join(expr.split())
    require(text.count("$$") == 8 and list(map(strip, blocks)) == list(map(strip, MATH)),
            "displayed mathematics")
    links = re.findall(r"\]\(([^)]+)\)", text)
    require(set(links) == {ABS} | {PDF + str(p) for p in (3, 4, 6, 62, 63)}, "source URLs")
    require(not re.search(r"/(?:home|Users)/|file://", text), "private path")
    require([s.count("- [ ]") for s in sections[-2:]] == [2, 2]
            and "- [x]" not in text.lower(), "unsigned draft")


def log_bounds(x):
    """Use log x = 2 atanh z, bounding the remaining series geometrically."""
    require(1 <= x <= 2, "log domain")
    z = (x - 1) / (x + 1)
    lower = 2 * sum(z**k / k for k in range(1, 33, 2))
    return lower, lower + 2 * z**33 / (33 * (1 - z*z))


def atan_bounds(x):
    """Alternating Taylor sum through the negative term of degree 19."""
    s = sum((-1)**j * x**(2*j+1) / (2*j+1) for j in range(10))
    return s, s + x**21 / 21


def constants():
    # Machin's identity for pi. All interval endpoints are exact fractions.
    u, v = atan_bounds(F(1, 5))
    s, t = atan_bounds(F(1, 239))
    pi_lo, pi_hi = 16*u - 4*t, 16*v - 4*s
    r, R = F("1.41421356237309"), F("1.41421356237310")
    a, A = F("1.84775906502257"), F("1.84775906502258")
    require(0 < r < R and r*r < 2 < R*R, "inner radical")
    require(0 < a < A and a*a < 2+r < 2+R < A*A, "outer radical")
    l2, h2 = log_bounds(F(2))
    low = 2*l2 + 1 - log_bounds(A)[1]
    high = 2*h2 + 1 - log_bounds(a)[0]
    require(0 < low < high, "log factor")
    bounds = [(pi_lo*pi_lo/6, pi_hi*pi_hi/6), (a/2, A/2), (a*low, A*high)]
    for i, ((lo, hi), digits) in enumerate(zip(bounds, (164493406, 92387953, 327482177)), 1):
        left, right = F(digits, 10**8), F(digits+1, 10**8)
        require(left < lo < hi < right, "constant %d" % i)
        print("PASS lambda_%d in (%.8f, %.8f)" % (i, left, right))


def rescale(error_power):
    # Represent log-time endpoints as sparse sums of coefficients times p^exponent.
    # B is a formal symbol. Subtracting it out before multiplication is exact.
    def transform(terms):
        result = {}
        for key, power, coeff in [("B", 0, 1)] + [(k, e, -v) for k, e, v in terms]:
            index = (key, F(power) + F(1, 2))
            result[index] = result.get(index, 0) + coeff
        return {k: v for k, v in result.items() if v}

    bottom = transform([("B", 0, 1), ("lambda3", F(-1, 2), -1), ("one", error_power, 1)])
    top = transform([("B", 0, 1), ("C", F(-1, 2), -1)])
    require(bottom == {("lambda3", 0): 1, ("one", F(1, 20)): -1} and
            top == {("C", 0): 1}, "endpoint algebra")


def axis_step(A, domain):
    return A | {(x, y) for x, y in domain
                if ((x-1, y) in A or (x+1, y) in A)
                and ((x, y-1) in A or (x, y+1) in A)}


def corner_step(A, marked):
    """Complete both other corners for each eligible diagonal, using old sets."""
    out = A.copy()
    for x, y in marked:
        for dx, dy in product((-1, 1), repeat=2):
            if (x+dx, y+dy) in A:
                out.add((x+dx, y))
                out.add((x, y+dy))
    return out


def short_times():
    # Two synchronous updates at 0 depend only on this 13-site diamond.
    D = {(x, y) for x, y in product(range(-2, 3), repeat=2) if abs(x)+abs(y) <= 2}
    counts = [[0]*14 for _ in range(3)]
    for k in range(14):
        for sites in combinations(sorted(D), k):
            A = set(sites)
            counts[0][k] += int((0, 0) in A)
            for t in (1, 2):
                nxt = axis_step(A, D)
                require(nxt == corner_step(A, A) & D, "diagonal update")
                A = nxt
                counts[t][k] += int((0, 0) in A)
    require(counts[2] == [0,1,16,122,485,1107,1634,1696,1285,715,286,78,13,1],
            "two-step histogram")
    for p in (F(1, 7), F(1, 2), F(3, 4)):
        cdf = [sum(num * p**k * (1-p)**(13-k) for k, num in enumerate(row))
               for row in counts]
        require(cdf[0] == p and cdf[1] == p+(1-p)*(1-(1-p)**2)**2
                and cdf[1] < cdf[2] <= 1, "origin probabilities")
    print("PASS all 8192 initial diamonds, synchronous axis and diagonal rules agree")
    print("PASS counts for tau <= 2 by initial size 0..13", counts[2])


def fills(initial, square, seed=None):
    A = initial
    marked = {seed} if seed is not None else A
    while True:
        if seed is None:
            B = axis_step(A, square)
            following = B
        else:
            adjacent = {(x+dx, y+dy) for x, y in marked
                        for dx, dy in ((1,0),(-1,0),(0,1),(0,-1))}
            following = marked | (A & adjacent)
            B = corner_step(A, marked)
        require(marked <= following <= B <= square and A <= B, "monotonicity")
        if A == B and marked == following:
            return marked == square
        A, marked = B, following


def merger_check():
    full_counts, local_counts = [], []
    extra = []
    for n in range(1, 7):
        square = set(product(range(n), repeat=2))
        full = local = 0
        for perm in permutations(range(n)):
            A = set(enumerate(perm))
            f = fills(A, square)
            g = any(fills(A, square, x) for x in sorted(A))
            require(not g or f, "local implies full")
            full += f
            local += g
            if n == 4 and f and not g:
                extra.append("".join(str(y+1) for y in perm))
        full_counts.append(full)
        local_counts.append(local)
    require(full_counts == [1,2,6,22,90,394] and local_counts == [1,2,6,20,68,232],
            "permutation closures")
    require(extra == ["2143", "3412"], "four-by-four witnesses")
    print("PASS permutation fills for n=1..6, full", full_counts, "single seed", local_counts)
    print("PASS extra full-process fills for n=4", ", ".join(extra))


def must_fail(label, test, reason):
    try:
        test()
    except Invalid as exc:
        require(str(exc) == reason, label + " failed for the wrong reason")
        print("REJECT", label, "("+reason+")")
        return
    raise Invalid("accepted false control " + label)


def controls(text):
    changes = [
        ("missing form field", "### Field", "Field", "headings"),
        ("relaxed inequality", r"finite constant $c>\lambda_3$", r"finite constant $c\ge\lambda_3$", "strict target"),
        ("wrong update", "update simultaneously", "update sequentially", "growth rule"),
        ("wrong coefficient", r"\frac{a}{2}", r"\frac{a}{4}", "displayed mathematics"),
        ("wrong correction sign", "+p^{-9/20}", "-p^{-9/20}", "displayed mathematics"),
        ("wrong rescaling", "p^{1/20}", "p^{1/10}", "rescaled bound"),
        ("wrong conjecture", "Conjecture 8.2", "Conjecture 8.1", "source locators"),
        ("wrong arXiv ID", "2612.27602", "2612.27620", "source URLs"),
        ("premature consent", "- [ ]", "- [x]", "unsigned draft"),
    ]
    for label, old, new, reason in changes:
        require(old in text, "inactive mutation")
        bad = text.replace(old, new, 1)
        must_fail(label, lambda: check_draft(bad), reason)
    must_fail("nonvanishing scaled remainder", lambda: rescale(F(-1, 2)), "endpoint algebra")
    print("PASS %d negative controls" % (1+len(changes)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("draft", nargs="?", type=Path, default=Path(__file__).with_name("proposal.md"))
    args = parser.parse_args()
    text = args.draft.read_text(encoding="utf-8")
    check_draft(text)
    print("PASS draft structure, 12 headings, source locators, target and theorem transcription")
    constants()
    rescale(F(-9, 20))
    print("PASS scaled theorem endpoints [lambda_3 - p^(1/20), C]")
    short_times()
    merger_check()
    controls(text)
    print("PASS offline checks only. The limiting assertion requires a proof.")


if __name__ == "__main__":
    try:
        main()
    except (Invalid, OSError, UnicodeError) as exc:
        sys.exit("FAIL " + str(exc))
