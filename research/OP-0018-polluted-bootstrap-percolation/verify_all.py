#!/usr/bin/env python3
"""Offline consistency checks for the proposal, not a solver for the limit."""
import os

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[variable] = "1"

import argparse
import re
from fractions import Fraction as F
from itertools import product
from math import factorial
from pathlib import Path


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def reject(label, test, reason):
    """Only the intended failure counts as a successful negative test."""
    try:
        test()
    except ValueError as error:
        if str(error) != reason:
            raise
        print("REJECT", label, "-", reason)
        return
    raise RuntimeError("false input accepted: " + label)


HEADINGS = (
    "Field", "Statement", "Best known result", "Why it matters",
    "How an answer can be checked", "Sources", "Materials", "Tools used",
    "AI trajectory", "Contributors", "Confirmation", "Credit consent",
)
TARGET = r"\lim_{p\downarrow0}\theta\!\left(p,c\,p^2/L\right)=1."
LOW = r"if $q\ge C p^2/L$, then $\theta(p,q)\to0$ as $q\downarrow0$"
HIGH = r"If $q\le p^2/(L\ell^4)$, then $\theta(p,q)\to1$ as $p\downarrow0$"


def check_draft(doc):
    """Catch changes to this draft's form and key formulas, not arbitrary prose."""
    require(re.match(r"^# \[New problem\] \S[^\n]+\n", doc), "wrong title")
    fields = re.split(r"^### (.+)$", doc, flags=re.M)
    require(tuple(fields[1::2]) == HEADINGS, "wrong form headings")
    sections = dict(zip(HEADINGS, fields[2::2]))
    require(all(value.strip() for value in sections.values()), "empty section")
    statement = sections["Statement"]
    require("there exists a constant $c>0$" in statement and
            "```math\n" + TARGET + "\n```" in statement, "wrong endpoint")
    best = sections["Best known result"]
    require(LOW in best and HIGH in best, "incorrect published bounds")
    sources = sections["Sources"]
    require("https://arxiv.org/pdf/2503.15746v1" in sources and
            "https://doi.org/10.1214/25-ECP713" in sources, "source mismatch")
    require(sections["Contributors"].strip().count("|") == 4, "credit format")
    for name in ("Confirmation", "Credit consent"):
        require(len(re.findall(r"^- \[ \] ", sections[name], re.M)) == 2
                and not re.search(r"\[[xX]\]", sections[name]), "consent must be pending")


# Coordinates are (x,y). The reference implementation updates one site at
# a time until a complete sweep adds nothing. For the monotone rule this
# yields the least fixed point above the seeds, just like parallel updates.
BOX = tuple(product(range(-1, 2), repeat=2))
INDEX = {v: i for i, v in enumerate(BOX)}
ALL = (1 << 9) - 1
CENTER = 1 << INDEX[0, 0]
EDGE_X = sum(1 << i for i, (x, y) in enumerate(BOX) if abs(x) == 1)
EDGE_Y = sum(1 << i for i, (x, y) in enumerate(BOX) if abs(y) == 1)
YMIN = sum(1 << i for i, (x, y) in enumerate(BOX) if y == -1)
YMAX = YMIN << 2


def serial(state, exterior):
    occ = {v for v, t in zip(BOX, state) if t == 1}

    def active(x, y):
        return (x, y) in occ or (exterior and (x, y) not in INDEX)

    while True:
        before = len(occ)
        for (x, y), t in zip(BOX, state):
            if (t == 0 and (active(x-1, y) or active(x+1, y))
                    and (active(x, y-1) or active(x, y+1))):
                occ.add((x, y))
        if len(occ) == before:
            return sum(1 << INDEX[v] for v in occ)


def parallel(occ, closed, exterior):
    require(0 <= occ <= ALL and 0 <= closed <= ALL and not (occ & closed),
            "invalid site assignment")
    while True:
        horiz = (occ << 3) | (occ >> 3)
        vert = ((occ << 1) & ~YMIN) | ((occ >> 1) & ~YMAX)
        if exterior:
            horiz |= EDGE_X
            vert |= EDGE_Y
        updated = occ | (horiz & vert & ALL & ~closed)
        if updated == occ:
            return occ
        occ = updated


def check_rule(rule):
    # Only east and west occupied. A two-of-four threshold would accept.
    require(not rule((True, False, True, False)), "collinear pair admitted")
    for b in product((False, True), repeat=4):
        expected = any(b[i] and b[(i+1) % 4] for i in range(4))
        require(rule(b) == expected, "local rule mismatch")


def enumerate_box():
    hits = [0, 0]
    weights = [0, 0]
    mass = 0
    for state in product(range(3), repeat=9):  # 0 open, 1 occupied, 2 closed
        occ = sum(1 << i for i, t in enumerate(state) if t == 1)
        closed = sum(1 << i for i, t in enumerate(state) if t == 2)
        weight = 5**state.count(0) * 2**state.count(1)
        mass += weight
        inside = []
        for exterior in (False, True):
            result = parallel(occ, closed, exterior)
            require(result == serial(state, exterior), "different box closures")
            require((occ & ~result) == (closed & result) == 0, "persistence")
            inside.append(result)
            if result & CENTER:
                hits[exterior] += 1
                weights[exterior] += weight
        require(inside[0] & ~inside[1] == 0, "boundary order")
        # At fixed seed set, making one additional open site closed never helps.
        for i, t in enumerate(state):
            if t == 0:
                more = parallel(occ, closed | (1 << i), False)
                require(more & ~inside[0] == 0, "pollution monotonicity")
    require(mass == 8**9, "incorrect total mass")
    return tuple(hits), tuple(F(x, mass) for x in weights)


def check_box(hits, probs):
    require(hits == (8586, 11458), "incorrect closure counts")
    require(probs == (F(757, 2048), F(114430227, 134217728)),
            "incorrect boundary probabilities")


def time_two():
    """Exact infinite-lattice time-2 calculation, conditioning on an open center."""
    p, r = F(1, 4), F(5, 8)
    arms = ((1, 0), (0, 1), (-1, 0), (0, -1))
    ring = tuple((x, y) for x, y in product(range(-2, 3), repeat=2)
                 if abs(x) + abs(y) == 2)
    total = mass = 0
    # At distance two only initial occupancy matters, so the two non-seed
    # states can be merged, with integer weights 3 (non-seed), 1 (seed).
    for bits in product((0, 1), repeat=8):
        outer = {v for v, s in zip(ring, bits) if s}
        for state in product(range(3), repeat=4):
            weight = 3**bits.count(0) * 5**state.count(0) * 2**state.count(1)
            mass += weight
            active = []
            for (x, y), s in zip(arms, state):
                horizontal = (x+1, y) in outer or (x-1, y) in outer
                vertical = (x, y+1) in outer or (x, y-1) in outer
                active.append(s == 1 or (s == 0 and horizontal and vertical))
            if (active[0] or active[2]) and (active[1] or active[3]):
                total += weight
    require(mass == 4**8 * 8**4, "incorrect ring mass")
    direct = p + r * F(total, mass)

    # Given the four diagonal seed bits, the remaining randomness for
    # different arms is independent (one inner site and one outward site).
    conditional = p
    for d in product((0, 1), repeat=4):
        a = [p + r*p*(d[i-1] or d[i]) for i in range(4)]
        h = 1 - (1-a[0])*(1-a[2])
        v = 1 - (1-a[1])*(1-a[3])
        conditional += r*p**sum(d)*(1-p)**(4-sum(d))*h*v
    require(direct == conditional == F(928291307, 2147483648),
            "incorrect time-two probability")
    return direct


def strip_test():
    """Rational bounds at p=2^-128 for a single strip in condition (G4)."""
    # log(2) = 2 atanh(1/3). Bound the omitted positive series geometrically.
    a = F(1, 3)
    lo = 2*(a + a**3/3)
    hi = lo + 2*a**5/(5*(1-a*a))
    # 2.7 < e < 2.8 from the exponential series and its geometric tail.
    e_lo = sum(F(1, factorial(i)) for i in range(5))
    e_hi = e_lo + F(1, factorial(5)) / (1-F(1, 6))
    require(e_hi**4 < 128*lo < 128*hi < e_lo**5, "incorrect log-log floor")
    # Hence 4 < ell < 5, n=4. H=n^2/p is integral and
    # n*L/p-1 < W <= n*L/p, so n^3-n^2*p/L < W*H*p^2/L <= n^3.
    n, p = 4, F(1, 2**128)
    require(n**2*p/(128*lo) < 1, "strip floor error")
    require(n**2/p < n*(128*lo)/p - 1, "strip does not fit")
    require(n**3 - 1 == 63 and F(n**3, 4**4) == F(1, 4),
            "incorrect strip mean bounds")
    # X is binomial. For mu>63 and allowed count 1,
    # P(X<=1) <= mu/(mu-1)^2 < 63/62^2 by Chebyshev.
    return F(63, 62**2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--proposal", type=Path, help="also check the Markdown draft")
    args = parser.parse_args()
    print("Offline exact checks | p=1/4, q=1/8 for lattice examples")
    check_rule(lambda b: (b[0] or b[2]) and (b[1] or b[3]))
    print("PASS directional rule: 16 neighbor patterns")
    hits, probs = enumerate_box()
    check_box(hits, probs)
    print("PASS 3x3: 19683 configurations, two update algorithms, two exteriors")
    print("PASS persistence, boundary order, and all single open-to-closed changes with closed exterior")
    print("Center counts (closed, occupied exterior):", *hits)
    print("Center probabilities (closed, occupied exterior):", *probs)
    p, r = F(1, 4), F(5, 8)
    one = p + r*(1-(1-p)**2)**2
    two = time_two()
    require(probs[0] == one < two < probs[1], "inconsistent probability bounds")
    print("PASS infinite lattice: time 1 =", one, "and time 2 =", two)
    print("PASS eventual probability in [%s, %s] at these fixed parameters" % (two, probs[1]))
    limit = strip_test()
    print("PASS G4 at p=2^-128: n=4, allowed count=1, baseline mean < 1/4")
    print("PASS q=p^2/L: 63 < mean <= 64, strip pass probability <", limit)
    reject("ordinary two-neighbor rule", lambda: check_rule(lambda b: sum(b) >= 2),
           "collinear pair admitted")
    reject("occupied and closed at once", lambda: parallel(CENTER, CENTER, False),
           "invalid site assignment")
    reject("one extra success", lambda: check_box((hits[0]+1, hits[1]), probs),
           "incorrect closure counts")
    reject("swapped exteriors", lambda: check_box(hits, probs[::-1]),
           "incorrect boundary probabilities")
    if args.proposal is not None:
        doc = args.proposal.read_text(encoding="utf-8")
        check_draft(doc)
        print("PASS issue title, 12 form sections, endpoint, bounds, sources, pending consent")
        for label, old, new, reason in (
            ("missing section", "### Statement", "### Model", "wrong form headings"),
            ("weaker target", TARGET, TARGET.replace("/L", "/L^2"), "wrong endpoint"),
            ("power 3", r"L\ell^4", r"L\ell^3", "incorrect published bounds"),
            ("reversed inequality", r"q\ge C", r"q\le C", "incorrect published bounds"),
            ("wrong arXiv ID", "2503.15746", "0000.00000", "source mismatch"),
            ("premature consent", "- [ ]", "- [x]", "consent must be pending"),
        ):
            reject(label, lambda: check_draft(doc.replace(old, new)), reason)
    print("PASS all requested checks. No asymptotic claim certified.")


if __name__ == "__main__":
    main()
