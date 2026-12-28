#!/usr/bin/env python3
"""Offline exact check for PC-14962. Standard library only, one thread.

The table is affine in p. Every entry is stored as (c0, c1), meaning c0 + c1*p,
so each identity below holds for all p, not only at sampled points.
"""
import re
import sys
from fractions import Fraction as Fr
from itertools import product
from math import lcm

BITS = (0, 1)
SETTINGS = list(product(BITS, BITS))

# Formula exactly as printed on the card.
CARD = ("P_p(a, b | x, y) = (3 + p)/4 when a oplus b = x y (modulo 2) "
        "and (1 - p)/4 otherwise")


def parse_card(text):
    """Return the two affine entries (win, lose) read from the card text."""
    out = []
    for c, sign, d in re.findall(r"\((\d+) ([+-]) p\)/(\d+)", text):
        slope = 1 if sign == "+" else -1
        out.append((Fr(int(c), int(d)), Fr(slope, int(d))))
    assert len(out) == 2, "card formula not recognised"
    return out


def add(u, v):
    return (u[0] + v[0], u[1] + v[1])


def scale(k, u):
    return (k * u[0], k * u[1])


def table(win, lose):
    return {(a, b, x, y): win if a ^ b == x & y else lose
            for a, b, x, y in product(BITS, repeat=4)}


def row_sums(t):
    sums = set()
    for x, y in SETTINGS:
        s = (Fr(0), Fr(0))
        for a, b in product(BITS, BITS):
            s = add(s, t[a, b, x, y])
        sums.add(s)
    return sums


def chsh(t):
    """E00 + E01 + E10 - E11 with E = P(a=b) - P(a!=b)."""
    s = (Fr(0), Fr(0))
    for (a, b, x, y), v in t.items():
        s = add(s, scale((-1) ** (a ^ b ^ (x & y)), v))
    return s


def source_eq24():
    """Eq. (24): (1+pNL)/4 * delta(a+b=xy) + pL/8, with pL = 1-pNL."""
    const = (Fr(1, 8), Fr(-1, 8))
    return table(add((Fr(1, 4), Fr(1, 4)), const), const)


def source_mixture(skip=None):
    """pNL * PR box + (pL/8) * the eight strategies of Eqs. (7)-(8)."""
    t = {k: (Fr(0), Fr(1, 2) if k[0] ^ k[1] == k[2] & k[3] else Fr(0))
         for k in product(BITS, repeat=4)}
    rules = {1: lambda x, y, r: (r, r),
             2: lambda x, y, r: (x ^ r, r),
             3: lambda x, y, r: (r, y ^ r),
             4: lambda x, y, r: (x ^ r, y ^ r ^ 1)}
    for (j, f), r in product(rules.items(), BITS):
        if (j, r) == skip:
            continue
        for x, y in SETTINGS:
            a, b = f(x, y, r)
            t[a, b, x, y] = add(t[a, b, x, y], (Fr(1, 8), Fr(-1, 8)))
    return t


def one_way_rate_positive(p, factor=Fr(1)):
    """Sign of 1 - h(e) - pL/2, Eq. (25) at q=0, by integer powers.

    e = P(a!=b) after sifting = 2*lose. factor=1 uses the source table and
    factor=2 uses the card table, whose entries are twice as large.
    """
    pl = 1 - p
    e = factor * pl / 4
    u, v = e.numerator, e.denominator
    w = 1 - pl / 2                      # rate > 0  <=>  w > h(e)
    m = lcm(v, w.denominator)           # smallest common exponent
    k = m // v
    # w > h(e) <=> 2^(m w) * u^(k u) * (v-u)^(k (v-u)) > v^m
    lhs = 2 ** int(m * w) * u ** (k * u) * (v - u) ** (k * (v - u))
    return lhs > v ** m


def show(u):
    c0, c1 = u
    return str(c0) if c1 == 0 else f"{c0} {'+' if c1 > 0 else '-'} {abs(c1)} p"


def main():
    checks = []

    def check(name, ok):
        checks.append(bool(ok))
        print(f"[{'ok' if ok else 'FAIL'}] {name}")

    one, two = (Fr(1), Fr(0)), (Fr(2), Fr(0))
    win, lose = parse_card(CARD)
    card = table(win, lose)
    fixed = table(scale(Fr(1, 2), win), scale(Fr(1, 2), lose))
    src = source_eq24()

    print("PC-14962, all identities hold for every p")
    print("Card entries       ", show(win), "|", show(lose))
    print("Source Eq. (24)    ", show(src[0, 0, 0, 0]), "|", show(src[0, 1, 0, 0]))
    print("Card row sum       ", show(next(iter(row_sums(card)))))
    print("Card literal CHSH  ", show(chsh(card)))
    print("Source CHSH        ", show(chsh(src)))

    print("Defect")
    check("card entries sum to 2 for each of the four settings", row_sums(card) == {two})
    check("card entries give S = 4 + 4p, not the stated 2 + 2p", chsh(card) == (4, 4))
    check("card entries are exactly twice the source entries",
          all(card[k] == scale(2, src[k]) for k in card))

    print("Correction")
    check("(3+p)/8 and (1-p)/8 equal source Eq. (24)", fixed == src)
    check("corrected entries sum to 1 for each setting", row_sums(fixed) == {one})
    check("corrected entries give S = 2 + 2p", chsh(fixed) == (2, 2))
    check("corrected table = p PR + (1-p)/8 sum of eight local strategies",
          fixed == source_mixture())

    print("Published benchmark, one-way threshold about 0.318")
    lo, hi = Fr(3178, 10000), Fr(3179, 10000)
    check("corrected table: rate changes sign inside (0.3178, 0.3179)",
          not one_way_rate_positive(lo) and one_way_rate_positive(hi))

    print("Negative controls, each must be rejected")
    check("card table is not normalized", row_sums(card) != {one})
    check("dividing the card by 4 is not normalized",
          row_sums(table(scale(Fr(1, 4), win), scale(Fr(1, 4), lose))) != {one})
    check("swapping the two corrected entries breaks S = 2 + 2p",
          chsh(table(scale(Fr(1, 2), lose), scale(Fr(1, 2), win))) != (2, 2))
    check("dropping one local strategy breaks the decomposition",
          source_mixture(skip=(3, 1)) != fixed)
    check("card table misses the 0.318 benchmark",
          not one_way_rate_positive(hi, factor=Fr(2)))

    good = all(checks)
    print(("PASS" if good else "FAIL"), f"  {sum(checks)}/{len(checks)} checks")
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())
