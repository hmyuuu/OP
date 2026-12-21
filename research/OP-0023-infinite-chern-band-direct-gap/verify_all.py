#!/usr/bin/env python3
"""Offline checks for a proposal, not a verifier of the universal conjecture."""
import os

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[variable] = "1"

from fractions import Fraction as F
from itertools import permutations
from pathlib import Path
import re
import sys


def require(test, message):
    if not test:
        raise ValueError(message)


def exact_div(x, y):
    q, r = divmod(x, y)
    require(r == 0, "nonexact Bareiss division")
    return q


SCALE = 10**8
R = 7
# Shift endpoints in units of 10^-8, at h=3/10, B=pi/2, k=(1/2,1/2).
BRACKETS = ((-125894569, -125894568), (-116129315, -116129313))
I_POWERS = ((1, 0), (0, 1), (-1, 0), (0, -1))


def inertia(shift, lower, r=R, flux=1):
    """Count eigenvalues below shift/SCALE using exact leading minors.

    Matrix acts on [1-r,r]^2, m fast. Store its upper triangle, as pairs of
    integers. The Bareiss pivot is the next leading principal minor. The
    quotient of consecutive minors is a real LDL* pivot. No zero allowed.
    """
    w, prev, neg = 2*r, 1, 0
    size = w*w
    a = {}

    def add_column(j):
        # Rows before j-w never couple to this column. When it enters the
        # active band the original entries just need the previous minor.
        m, n = j % w + 1-r, j // w + 1-r
        missing = int(m in (1-r, r)) + int(n in (1-r, r))
        kinetic = 9*(SCALE//400)*((2*m-1)**2 + (2*n-1)**2)
        diag = kinetic - shift - (SCALE//2)*missing*lower
        a[j, j] = prev*diag, 0
        half = prev*(SCALE//2)
        if j >= w:
            a[j-w, j] = half, 0
        if j % w:
            # <m-1,n|H|m,n> = exp(-i B n)/2
            u, v = I_POWERS[(-flux*n) % 4]
            a[j-1, j] = half*u, half*v

    for j in range(w):
        add_column(j)
    for j in range(size):
        if j+w < size:
            add_column(j+w)
        pivot, imag = a.pop((j, j))
        require(imag == 0 and pivot != 0, "singular or nonreal pivot")
        neg += (pivot < 0) != (prev < 0)
        end = min(size, j+w+1)
        row = [a.pop((j, b), (0, 0)) for b in range(j+1, end)]
        for i, (x, y) in enumerate(row):
            b = j+1+i
            for t in range(i, len(row)):
                c = j+1+t
                u, v = row[t]
                s, z = a.get((b, c), (0, 0))
                # (pivot*a[b,c] - conj(a[j,b])*a[j,c]) / prev
                a[b, c] = (exact_div(pivot*s - x*u - y*v, prev),
                           exact_div(pivot*z - x*v + y*u, prev))
        prev = pivot
    require(not a, "unprocessed matrix entries")
    return neg


def certify(brackets, flux=1, r=R):
    require(len(brackets) == 2, "need two eigenvalue brackets")
    outside = F(9, 400)*((2*r+1)**2 + 1) - 2
    counts = []
    for j, (lo, hi) in enumerate(brackets):
        require(lo < hi and outside > F(hi, SCALE), "invalid interval or tail")
        # Lower comparison includes a penalty of 1/2 per crossing edge.
        require(inertia(lo, True, r, flux) == j, "failed lower count")
        require(inertia(hi, False, r, flux) == j+1, "failed upper count")
        counts.extend([j, j+1])
    (a, b), (c, d) = brackets
    require(b < c, "brackets overlap")
    return c-b, d-a, counts

def plaquette(wrong_hop=False):
    """Expand det(L I - 2 A) for the centered four-mode compression.

    Monomials are tuples of powers of (L, X, Y, z), where z=exp(iB).
    The site order is 00,10,01,11. Entries are lists of (coefficient, powers).
    """
    one = (0, 0, 0, 0)
    a = [[[] for _ in range(4)] for _ in range(4)]
    for j in range(4):
        a[j][j] = [(1, (1, 0, 0, 0)),
                   (1 if j & 1 else -1, (0, 1, 0, 0)),
                   (1 if j & 2 else -1, (0, 0, 1, 0))]
    for j, k in ((0, 1), (0, 2), (1, 3)):
        a[j][k] = a[k][j] = [(-1, one)]
    power = 0 if wrong_hop else 1
    a[3][2] = [(-1, (0, 0, 0, power))]
    a[2][3] = [(-1, (0, 0, 0, -power))]
    out = {}
    for p in permutations(range(4)):
        inversions = sum(p[i] > p[j] for i in range(4) for j in range(i+1, 4))
        terms = [((-1)**inversions, one)]
        for i, j in enumerate(p):
            terms = [(s*t, tuple(x+y for x, y in zip(u, v)))
                     for s, u in terms for t, v in a[i][j]]
        for s, u in terms:
            out[u] = out.get(u, 0) + s
    expected = {(4, 0, 0, 0): 1, (2, 2, 0, 0): -2, (2, 0, 2, 0): -2,
                (2, 0, 0, 0): -4, (0, 4, 0, 0): 1, (0, 0, 4, 0): 1,
                (0, 2, 2, 0): -2, one: 2,
                (0, 0, 0, 1): -1, (0, 0, 0, -1): -1}
    require({k: v for k, v in out.items() if v} == expected, "wrong polynomial")


def endpoint(use_sign=True):
    """Test T^2 and TH=HT at B=pi on all parity classes at the corner."""
    def reflect(m, n):
        return 1-m, 1-n

    def sign(m):
        return (-1 if m % 2 else 1) if use_sign else 1

    def hopping(m, n):
        s = -1 if n % 2 else 1
        return {(m+1, n): s, (m-1, n): s, (m, n+1): 1, (m, n-1): 1}

    for m in (0, 1):
        for n in (0, 1):
            a, b = reflect(m, n)
            require(sign(m)*sign(a) == -1, "T squared is not -I")
            left = {reflect(i, j): sign(i)*v for (i, j), v in hopping(m, n).items()}
            right = {site: sign(m)*v for site, v in hopping(a, b).items()}
            require(left == right, "endpoint hopping mismatch")


HEADINGS = ("Field", "Statement", "Best known result", "Why it matters",
            "How an answer can be checked", "Sources", "Materials", "Tools used",
            "AI trajectory", "Contributors", "Confirmation", "Credit consent")
PAPERS = ("2610.21462v2", "2605.08481v2")
DOMAIN = r"h>0,\qquad 0\le B<\pi,\qquad k\in[0,1)^2"
TARGET = r"E_2(k;B,h)-E_1(k;B,h)>0"
POINT = "0.09765253<E_2-E_1<0.09765256"
PARAMETERS = r"$h=3/10$, $B=\pi/2$, $k=(1/2,1/2)$"


def check_proposal(doc):
    require(doc.startswith("# [New problem] "), "issue title")
    found = re.findall(r"^### (.+)$", doc, re.M)
    require(tuple(found) == HEADINGS, "issue headings")
    sections = dict(zip(found, re.split(r"^### .+$", doc, flags=re.M)[1:]))
    require(all(s.strip() for s in sections.values()), "empty issue section")
    statement = sections["Statement"]
    for token in (DOMAIN, TARGET, r"\ell^2(\mathbb Z^2)", r"e^{iBn}", r"e^{-iBn}",
                  r"h^2\big[(m-k_1)^2+(n-k_2)^2\big]", r"\tfrac12",
                  "with multiplicity"):
        require(statement.count(token) == 1, "model or quantifiers")
    for paper in PAPERS:
        require("https://arxiv.org/pdf/"+paper+"#page=" in sections["Sources"],
                "missing pinned primary PDF")
    require(set(re.findall(r"\b\d{4}\.\d{5}v\d+\b", doc)) == set(PAPERS),
            "unrecognized paper ID")
    require("Conjecture 1" in sections["Sources"], "missing source locator")
    require(PARAMETERS+" gives $"+POINT+"$" in sections["How an answer can be checked"].replace("`", ""),
            "baseline parameters or interval")
    require(doc.count("- [ ] ") == 4 and not re.search(r"\[[xX]\]", doc),
            "human confirmations must stay blank")


def reject(name, fn, *args):
    try:
        fn(*args)
    except ValueError as error:
        print("REJECT", name, "-", error)
    else:
        raise RuntimeError("false input accepted: " + name)


def run():
    require(SCALE % 400 == 0, "scale")
    plaquette()
    print("PASS exact four-mode characteristic polynomial in L, X, Y, z")
    endpoint()
    print("PASS B=pi corner symmetry on all four parity classes")
    low, high, counts = certify(BRACKETS)
    require((low, high) == (9765253, 9765256), "unexpected interval")
    print("PASS h=3/10, B=pi/2, k=(1/2,1/2), box [-6,7]^2")
    print("PASS exterior lower bound =", F(9, 400)*((2*R+1)**2+1)-2)
    print("PASS exact inertia counts (lower 1, upper 1, lower 2, upper 2) =", counts)
    for j, (a, b) in enumerate(BRACKETS, 1):
        print(f"PASS {a}/{SCALE} < E{j} < {b}/{SCALE}")
    print(f"PASS 0.{low:08d} < E2-E1 < 0.{high:08d}")
    reject("erase plaquette flux", plaquette, True)
    reject("drop reflection sign", endpoint, False)
    reject("assert E1 > -1.25", certify, ((-125000000, -124000000), BRACKETS[1]))
    reject("use B=0 for the pi/2 brackets", certify, BRACKETS, 0)
    reject("discard tail on a two-site-wide box", certify, BRACKETS, 1, 1)
    path = Path(__file__).with_name("proposal.md")
    if path.is_file() or sys.argv[1:] == ["--proposal"]:
        doc = path.read_text(encoding="utf-8")
        check_proposal(doc)
        print("PASS proposal headings, model, quantifiers, IDs, baseline, blank consents")
        for name, old, new in (
                ("missing section", "### Field", "## Field"),
                ("include endpoint", DOMAIN, DOMAIN.replace("<", r"\le ")),
                ("allow equality", TARGET, TARGET.replace(">", r"\ge ")),
                ("wrong phase", r"e^{-iBn}", r"e^{iBn}"),
                ("wrong paper", PAPERS[0], PAPERS[1]),
                ("wrong sample", PARAMETERS, PARAMETERS.replace("3/10", "1/10")),
                ("wrong gap", POINT, POINT.replace("253", "257")),
                ("prechecked consent", "- [ ] ", "- [x] ")):
            bad = doc.replace(old, new)
            require(bad != doc, "inactive mutation")
            reject(name, check_proposal, bad)
    else:
        print("Standalone math checks only. Use --proposal to require proposal.md.")
    print("PASS all invoked checks and negative controls")
    print("Scope: one certified interior point and baseline identities. Conjecture 1 remains open.")


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--proposal"]):
        raise SystemExit("usage: python3 verify_all.py [--proposal]")
    run()
