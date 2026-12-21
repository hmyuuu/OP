#!/usr/bin/env python3
"""Offline exact certificate for the two readings of PC-7697, dimer endpoint.

Schuch et al., arXiv:1203.4816v3, Eqs. (1), (3), (12), Figs. 8-9,
Secs. V.B-C. Only the nonzero support of the orthogonal dimer tensor
is used. Every coefficient contributing to one output word is unique.
"""
import sys

if sys.flags.optimize or not __debug__:
    sys.exit("Refusing optimized Python (-O or -OO). Run with python3.")

from collections import Counter
from fractions import Fraction
from itertools import permutations, product

SPOKES = 6
SITES = 2 * SPOKES
LOCAL = ((0, 2), (1, 2), (2, 0), (2, 1))
TRIANGLES = tuple(permutations((0, 1, 2))) + ((2, 2, 2),)
CONTROLS = ("complement", "omit-penalty", "supported-word")


class Rejected(ValueError):
    """A proposed witness fails one of the certificate conditions."""


def require(condition, reason):
    if not condition:
        raise Rejected(reason)


def contract_star():
    """Return a sparse row -> column table for the dimer star.

    The triangles form a ring. Triangle j has legs (left, right, tip).
    A core site receives the previous right and current left. The tip
    site receives the tip and one free boundary qutrit. At theta=1 the
    physical basis records BOTH input symbols (Eq. 3), up to an onsite
    isometry and a common nonzero scale. Thus signs and site order do
    not affect the rank. Checking uniqueness rules out cancellations.
    """
    rows = {}
    for ring in product(TRIANGLES, repeat=SPOKES):
        core = tuple((ring[j - 1][1], ring[j][0]) for j in range(SPOKES))
        if any(pair not in LOCAL for pair in core):
            continue
        tips = [t[2] for t in ring]
        choices = [(0, 1) if t == 2 else (2,) for t in tips]
        for boundary in product(*choices):
            word = core + tuple(zip(tips, boundary))
            require(all(pair in LOCAL for pair in word), "illegal physical word")
            require(word not in rows, "two terms could interfere in one row")
            rows[word] = boundary
    return rows


def verify(rows, mutation=None):
    multiplicity = Counter(rows.values())
    # Independent consistency check: occupied boundary legs occur in pairs.
    even = {b for b in product(range(3), repeat=SPOKES)
            if sum(q != 2 for q in b) % 2 == 0}
    require(set(multiplicity) == even, "boundary parity or coverage mismatch")
    rank = len(multiplicity)  # each nonempty column has disjoint row support
    dimension = len(LOCAL) ** SITES
    rank_cap = 3 ** SPOKES
    require(0 < rank <= rank_cap, "rank bound failed")
    require(dimension - rank_cap > 4, "rank bound cannot exclude fourfold kernel")
    require(len(rows) == 12672 and rank == 365, "unexpected contraction counts")

    # All pairs of an all-0 spin word are 02 or 20. No triangle containing
    # an occupied leg can then contain the required 1. Check the full set.
    require(all(any(1 in pair for pair in word) for word in rows),
            "an all-0 spin word occurs in the support")
    word = ((0, 2),) * SITES
    if mutation == "supported-word":
        word = next(iter(rows))

    # Eq. (1) gives amplitudes +/-1. With disjoint column supports, Q is
    # the sum of their normalized outer products. Evaluate its diagonal
    # exactly, without ever constructing a 4^12 by 4^12 matrix.
    def q_diagonal(w):
        return Fraction(1, multiplicity[rows[w]]) if w in rows else Fraction(0)

    q_out = q_diagonal(word)
    require(q_out == 0, "witness has squared projection " + str(q_out))
    # Any nonempty compressed support thus kills the product witness.
    # The normalized projector trace on its range must be one.
    q_in = sum(map(q_diagonal, rows), Fraction(0)) / rank
    require(q_in == 1, "range projector trace check failed")
    # A dimer lies in the range on every star and h itself kills it
    # (Sec. V.B). Compare penalties a I + b Q on these two sectors.
    a, b = {"complement": (1, -1), "omit-penalty": (0, 0)}.get(mutation, (0, 1))
    require(a + b * q_out == 0, "off-range product incurs a positive penalty")
    require(a + b * q_in > 0, "dimer no longer lies above the witness")
    corrected = (1 - q_out, 1 - q_in)
    require(corrected == (1, 0), "repair fails to exclude the witness")
    return dimension, rank_cap, rank, len(rows)


def main(args):
    if args and (len(args) != 2 or args[0] != "--negative" or args[1] not in CONTROLS):
        sys.exit("Usage: python3 verify_challenge.py [--negative NAME]")
    rows = contract_star()
    if args:
        try:
            verify(rows, args[1])
        except Rejected as error:
            sys.exit("REJECT {}: {}".format(args[1], error))
        sys.exit("ERROR: negative control passed unexpectedly")
    dim, cap, rank, nnz = verify(rows)
    print("PC-7697 | theta=1 | exact integer support enumeration")
    print("Physical dimension = {}. Boundary dimension = {}.".format(dim, cap))
    print("Nonzero rows = {}. Disjoint nonzero columns = {}.".format(nnz, rank))
    print("Off-range dimension >= {} by rank-nullity alone.".format(dim - cap))
    print("Off-range dimension = {} by enumeration.".format(dim - rank))
    print("For any compatible tiling with K >= 1 disjoint stars:")
    print("  +Q: dimer energy K, off-range products 0, ground multiplicity >= {}^K > 4.".format(dim - rank))
    print("  +(I-Q): dimer energy 0, off-range products K.")
    for name in CONTROLS:
        try:
            verify(rows, name)
        except Rejected as error:
            print("Expected rejection [{}]: {}".format(name, error))
        else:
            raise Rejected("negative control passed: " + name)
    print("PASS: incompatible endpoint penalties. No uniform-gap claim.")


if __name__ == "__main__":
    main(sys.argv[1:])
