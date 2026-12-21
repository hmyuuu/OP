#!/usr/bin/env python3
"""Offline audit of the proposal and small exact CDP baselines. No solver."""
import argparse
from fractions import Fraction as F
from itertools import combinations, product
from math import prod
from pathlib import Path
import re


class Rejected(ValueError):
    pass


def require(ok, why):
    if not ok:
        raise Rejected(why)


def must_fail(label, test, *args):
    try:
        test(*args)
    except Rejected as exc:
        print("REJECT (expected) {} -> {}".format(label, exc))
    else:
        raise RuntimeError("negative control passed: " + label)


# Encode 0 as None and sqrt(2) i^p as the exponent p. All arithmetic
# below is integral or rational. A measurement contains two sqrt(2) factors.
R = range(4)
PHASES = ((1, 0), (0, 1), (-1, 0), (0, -1))
LAW = {None: 4, 0: 1, 1: 1, 2: 1, 3: 1}  # multiplicities out of 8
PAIRS = tuple(combinations(R, 2))
D = range(16)  # four diagonal elements and six (Re H_ij, Im H_ij) pairs


def check_law(weights):
    require(set(weights) == set(LAW) and sum(weights.values()) == 8
            and min(weights.values()) >= 0, "invalid support or mass")
    require(all(weights[t] == weights[(t+2) % 4] for t in R), "sign asymmetry")
    for power in (1, 2):
        moment = tuple(sum(weights[t] * PHASES[(power*t) % 4][j] for t in R)
                       for j in (0, 1))
        require(moment == (0, 0), "nonzero moment E[d^{}]".format(power))
    require([F((2**k)*sum(weights[t] for t in R), 8) for k in (1, 2)] == [1, 2],
            "wrong absolute moments")


def row(mask, k):
    """Real linear functional a* H a, a_j = sqrt(2) i^(jk-p_j) if live."""
    out = [2*int(p is not None) for p in mask]
    for i, j in PAIRS:
        if mask[i] is None or mask[j] is None:
            out.extend((0, 0))
        else:
            u, v = PHASES[((j-i)*k + mask[i] - mask[j]) % 4]
            out.extend((4*u, -4*v))
    return out


def direct(mask, k, x):
    """Independent evaluation of |f_k^* D x|^2 for Gaussian integer x."""
    real = imag = 0
    for j, p in enumerate(mask):
        if p is not None:
            a, b = x[j]
            u, v = PHASES[(p-j*k) % 4]
            real += a*u - b*v
            imag += b*u + a*v
    return 2*(real*real + imag*imag)


def outer(x):
    h = [a*a + b*b for a, b in x]
    for i, j in PAIRS:
        a, b = x[i]
        c, d = x[j]
        h.extend((a*c + b*d, b*c - a*d))
    return h


def dot(u, v):
    require(len(u) == len(v), "dimension mismatch")
    return sum(a*b for a, b in zip(u, v))


def gram(weighted_masks, sample):
    g = [[0]*16 for _ in D]
    mass = 0
    h = outer(sample)
    for mask, weight in weighted_masks:
        for k in R:
            r = row(mask, k)
            require(dot(r, h) == direct(mask, k, sample), "lift disagrees with direct optics")
            mass += weight
            for i, a in enumerate(r):
                if a:
                    for j, b in enumerate(r):
                        g[i][j] += weight*a*b
    return g, mass


def identity(g, mass, diag, trace, pair):
    # Q(H) = diag * sum H_ii^2 + trace * (tr H)^2 + pair * sum_{i<j} |H_ij|^2
    for i, j in product(D, repeat=2):
        target = trace if max(i, j) < 4 else 0
        if i == j:
            target += diag if i < 4 else pair
        require(F(g[i][j], mass) == target, "wrong Gram entry ({},{})".format(i, j))


def design():
    for j in R:
        yield tuple(0 if i == j else None for i in R)
    for i, j in PAIRS:
        for phase in (0, 1):
            yield tuple(0 if s == i else phase if s == j else None for s in R)


def score(masks, h):
    frob = sum(t*t for t in h[:4]) + 2*sum(t*t for t in h[4:])
    require(frob > 0, "zero difference")
    return F(sum(dot(row(mask, k), h)**2 for mask in masks for k in R),
             4*len(masks)*frob)


def lower_bound(value, c):
    require(value >= c, "ratio {} below {}".format(value, c))


def exact_checks():
    check_law(LAW)
    print("PASS mask (8): sign symmetry, E[d]=E[d^2]=0, absolute moments 1 and 2")
    sample = ((1, 2), (-1, 1), (2, 0), (0, -1))
    ensemble = ((m, prod(LAW[t] for t in m)) for m in product(LAW, repeat=4))
    g, mass = gram(ensemble, sample)
    require(mass == 4*8**4, "bad probability denominator")
    identity(g, mass, 1, 1, 2)
    print("PASS n=4: 625 masks x 4 frequencies, direct intensity equals lifted measurement")
    print("PASS 256 Gram entries: E[Q(H)] = ||H||_F^2 + (tr H)^2")
    masks = tuple(design())
    require(len(masks) == len(set(masks)) == 16, "wrong mask count")
    fixed, m = gram(((t, 1) for t in masks), sample)
    require(m == 64, "wrong sample count")
    identity(fixed, m, F(5, 4), F(1, 2), 1)
    # H from the two normalized vectors (e_0 +/- e_1)/sqrt(2).
    pp = outer(((1, 0), (1, 0), (0, 0), (0, 0)))
    mm = outer(((1, 0), (-1, 0), (0, 0), (0, 0)))
    h = [F(a-b, 2) for a, b in zip(pp, mm)]
    ratio = score(masks, h)
    require(ratio == F(1, 2), "sharp witness mismatch")
    print("PASS n=4, L=16: Gram decomposition and PSD equality witness give sharp c=1/2")
    # If a fixed pixel is always erased, adding its projector changes no intensity.
    erased = [t for t in product(LAW, repeat=4) if t[0] is None]
    p = F(sum(prod(LAW[t] for t in mask) for mask in erased), 8**4)
    invisible = score(erased, [1]+[0]*15)
    require(p == F(1, 2) and invisible == 0, "erasure witness failed")
    print("PASS given pixel erased in every mask: probability (1/2)^L, Q(projector)=0")
    # Counts on binary live/erased patterns suffice because each has mass 1/2.
    for L in (1, 2, 3):
        nbad = sum(any(not any(bits[j::4]) for j in R)
                   for bits in product((0, 1), repeat=4*L))
        event = F(nbad, 2**(4*L))
        require(event == 1-(1-p**L)**4, "wrong union probability")
        require(event >= 4*p**L/(1+4*p**L), "failed erasure lower bound")
    print("PASS n=4, L=1,2,3: exact unseen-pixel union probabilities on 4,368 binary patterns")
    must_fail("real-only nonzero entries", check_law, {None: 4, 0: 2, 1: 0, 2: 2, 3: 0})
    must_fail("unitary DFT in place of unnormalized", identity, g, mass*16, 1, 1, 2)
    must_fail("overclaim for 16 masks", lower_bound, ratio, F(501, 1000))
    must_fail("positive bound on erased pixel", lower_bound, invisible, F(1, 1000))


HEADINGS = ("Field", "Statement", "Best known result", "Why it matters",
            "How an answer can be checked", "Sources", "Materials", "Tools used",
            "AI trajectory", "Contributors", "Confirmation", "Credit consent")
PAPER = "2609.30825v1"


def check_form(s):
    require(s.startswith("# [New problem] ") and s.count("\n# ") == 0, "wrong title")
    parts = re.split(r"^### (.+)$", s, flags=re.M)
    require(tuple(parts[1::2]) == HEADINGS and all(p.strip() for p in parts[2::2]),
            "missing, reordered or empty form section")
    fields = dict(zip(HEADINGS, parts[2::2]))
    require(s.count("~~~") == 0 and s.count("```") == 8
            and s.count("```math\n") == 4, "bad display fences")
    require(s.count("- [ ]") == 4 and "- [x]" not in s.lower(), "review permissions changed")
    for term in (r"\mathbb E|d|^4=2", r"D_\ell^* f_k", r"\frac{1}{nL}",
                 r"b\log n\le L\le B\log n", r"Q(X-X_\star)\ge c\,\|X-X_\star\|_F^2",
                 r"\text{for every Hermitian }X\succeq0", r"1-Kn^{-\omega}",
                 "**before** drawing the masks"):
        require(term in fields["Statement"], "missing model or target term " + term)
    best = fields["Best known result"]
    require(r"\frac{c_0}{\log^4(2n)}" in best and r"$\log^2(2n)$" in best
            and "Theorem 2" in best and "Corollary 3" in best, "incorrect baseline")
    src = fields["Sources"]
    require(set(re.findall(r"\b\d{4}\.\d{5}(?:v\d+)?\b", src)) == {PAPER},
            "inconsistent arXiv ID")
    require("https://arxiv.org/abs/" + PAPER in src and all(
        "https://arxiv.org/pdf/" + PAPER + "#page=" + p in src for p in ("5", "7", "36")),
        "missing canonical paper links")


def form_checks():
    s = Path(__file__).with_name("proposal.md").read_text(encoding="utf-8")
    check_form(s)
    print("PASS draft: 12 form sections, unchecked permissions, model, target, baseline, ID and links")
    must_fail("missing heading", check_form, s.replace("### Field", "Field", 1))
    must_fail("wrong squared exponent", check_form, s.replace(r"\log^4", r"\log^2", 1))
    must_fail("wrong denominator", check_form, s.replace(r"\frac{1}{nL}", r"\frac{1}{L}", 1))
    must_fail("mistyped citation", check_form, s.replace(PAPER, "2609.30825v2", 1))


def check_sources(s):
    require(s.startswith("# Evidence for the coded diffraction stability question"),
            "wrong sources title")
    for heading in ("## Primary source", "## Literature screened for overlap or resolution",
                    "## Commons records", "## Uniqueness search record",
                    "## Direct PDF audit"):
        require(heading in s, "missing sources section " + heading)
    for term in (
        "https://arxiv.org/abs/" + PAPER,
        "https://arxiv.org/pdf/" + PAPER,
        "https://arxiv.org/pdf/2509.10300",
        "https://arxiv.org/pdf/2608.02450",
        "https://arxiv.org/pdf/2610.18021",
        "commons_founding.json", "commons_contributions.json", "commons.json",
        "coded diffraction", "2609.30825", "Cai", "Jin", "Wu", "Xia",
        "state=all", "Issue #3386", "solution #3577", "No issue, comment",
    ):
        require(term in s, "missing sources audit term " + term)
    require("HTTP 200" in s and "5,562" in s and "zero matches" in s,
            "missing snapshot audit result")


def source_checks():
    s = Path(__file__).with_name("sources.md").read_text(encoding="utf-8")
    check_sources(s)
    print("PASS sources: primary, adjacent PDFs, snapshots, keyword audit and state=all record")
    must_fail("missing adjacent PDF", check_sources,
              s.replace("https://arxiv.org/pdf/2509.10300",
                        "https://example.invalid/2509.10300", 1))
    must_fail("missing state filter", check_sources,
              s.replace("state=all", "state=open", 1))


def package_checks():
    readme = Path(__file__).with_name("README.md").read_text(encoding="utf-8")
    log = Path(__file__).with_name("log.md").read_text(encoding="utf-8")
    for term in ("verify_all.py", "cmp verification_output.txt", "py_compile",
                 "No issue, comment, pull request", "Finite checks", "ready for a human"):
        require(term in readme, "missing README reproducibility term " + term)
    for term in ("# OP-0019 audit log", "state=all", "byte-for-byte identical",
                 "Final local disposition", "STATUS: READY_TO_PROPOSE"):
        require(term in log, "missing log audit term " + term)
    print("PASS package: README and log document local reproduction, limits and disposition")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--math-only", action="store_true", help="skip adjacent proposal.md")
    args = parser.parse_args()
    exact_checks()
    if not args.math_only:
        form_checks()
    source_checks()
    package_checks()
    print("PASS all requested checks. Finite checks do not settle the open probability bound.")


if __name__ == "__main__":
    main()
