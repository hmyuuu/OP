#!/usr/bin/env python3
"""Offline exact verification for PC-10279. Python 3.10+ and standard library."""

from fractions import Fraction
from math import factorial

# S. Designolle et al., arXiv:2310.20677v3, DVP24_sup.txt, GHZ3_16 and
# GHZ3_22. The first half row determines f[0:m] by signed reflection.
# Each entry is (first half row, claimed local maximum). All are integers.
DATA = {
    16: (
        (3907808139, 4915849344, -3422897640, 6337527936,
         2605205426, -2241495360, -1597352232, -4709652288),
        2000797767168,
    ),
    22: (
        (74696392352839944, 75151324822175932, 263869936079716164,
         -138626494459382380, 253951739150969904, 45089415736323871,
         -47539168891482840, 106158486885477367, -21630719615086956,
         -136599664141293683, -354430381861105836),
        197360113906424909088,
    ),
}
S = 10**18


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def arctan_interval(q, count=24):
    """Bounds for atan(1/q) from two consecutive alternating partial sums."""
    lo = sum(Fraction((-1)**j, (2*j + 1) * q**(2*j + 1))
             for j in range(count))
    return lo, lo + Fraction(1, (2*count + 1) * q**(2*count + 1))


def cosine_grid(m):
    """Return c[j] with |c[j] - S cos(j pi/m)| <= 1, for j modulo 2m."""
    a, b = arctan_interval(5)
    u, v = arctan_interval(239)
    # Machin's formula. The rational endpoints avoid platform libm.
    pi_lo, pi_hi = 16*a - 4*v, 16*b - 4*u

    def series(x, n):
        return sum((-1)**j * x**(2*j) / factorial(2*j)
                   for j in range(n+1))

    c = [S]
    for j in range(1, m//2):
        # Cosine decreases here. The two Taylor tails have opposite signs.
        lo = S * series(j*pi_hi/m, 17)
        hi = S * series(j*pi_lo/m, 18)
        center = (lo + hi + 1) // 2
        check(center - 1 <= lo <= hi <= center + 1, "cosine enclosure")
        c.append(center)
    c += [0] + [-x for x in c[:0:-1]]
    return c + [-x for x in c]


def representatives(m):
    """One word per signed circular-shift orbit, using one byte per word."""
    seen = bytearray(1 << m)
    for word in range(1 << m):
        if seen[word]:
            continue
        y = word
        while not seen[y]:
            seen[y] = 1
            y = (y >> 1) | (((y ^ 1) & 1) << (m-1))
        check(y == word, "shift orbit")
        yield word
    check(all(seen), "incomplete orbit enumeration")


def signs(word, m):
    return [1 - 2*((word >> j) & 1) for j in range(m)]


def exact_score(a, b, f):
    """Maximize over Charlie, with f extended by f[j+m] = -f[j]."""
    m = len(f)
    f3 = f + [-v for v in f] + f
    g = [sum(ax * f3[x+t] for x, ax in enumerate(a)) for t in range(2*m-1)]
    return sum(abs(sum(by*g[y+z] for y, by in enumerate(b))) for z in range(m))


def certify_local(f, target, c):
    """Rule out all values above target and exhibit equality, with exact pruning.

    Hats denote sums against exp(i*pi*k*x/m) for odd k modulo 2m.
    In this orthogonal basis T = sum_k conj(F_k) A_k B_k C_k / m.
    Parseval gives sum_k |A_k|^2 = m^2 for each sign word. Thus
      |T| <= m max_k |F_k A_k|   (and similarly for B),
      |T|^2 <= sum_k |F_k A_k B_k|^2.
    Signed shifts of A and B can be absorbed by the inverse shift of C.
    Shift orbits and the interchange of A and B preserve max_C T.
    """
    m = len(f)
    modes = range(1, m, 2)  # conjugate partners give identical moduli
    cos = [[c[(k*j) % (2*m)] for j in range(m)] for k in modes]
    # F is real by signed reflection. Upper bounds have scale S^2.
    f_err = sum(map(abs, f))
    f2 = [(abs(sum(x*y for x, y in zip(f, row))) + f_err)**2 for row in cos]
    half = [row[1:m//2] for row in cos]
    mask = (1 << m)-1
    single_limit = target**2 * S**3
    pair_limit = target**2 * S**4
    kept = []
    orbits = 0
    for word in representatives(m):
        orbits += 1
        doubled = word | ((word ^ mask) << m)
        # r[j] = sum_x a[x] a[x+j] with a[x+m] = -a[x].
        # r[m-j] = -r[j], hence |A_k|^2 = m + 2 sum_{0<j<m/2} r[j] cos(...).
        coeff = [2*(m - 2*((word ^ (doubled >> j)) & mask).bit_count())
                 for j in range(1, m//2)]
        offset = m*S + sum(map(abs, coeff))
        a2 = [offset + sum(x*y for x, y in zip(coeff, row)) for row in half]
        products = [x*y for x, y in zip(f2, a2)]
        if m*m*max(products) >= single_limit:
            kept.append((signs(word, m), a2, products))

    best = tested = 0
    for i, (a, _, products) in enumerate(kept):
        for j in range(i+1):
            b, b2, _ = kept[j]
            if 2*sum(x*y for x, y in zip(products, b2)) < pair_limit:
                continue
            tested += 1
            best = max(best, exact_score(a, b, f))
    check(best == target, "local maximum disagrees with supplement")
    print(f"m={m}  sign words={1<<m}  shift orbits={orbits}  retained={len(kept)}")
    print(f"  unordered pairs after first bound={len(kept)*(len(kept)+1)//2}"
          f"  exact optimizations={tested}")
    print(f"  verified L={best}")
    return best


def decimal_bound(q, upper=False, digits=15):
    """Round a positive rational down, or up when upper is true."""
    scale = 10**digits
    z, rem = divmod(q.numerator * scale, q.denominator)
    if upper and rem:
        z += 1
    return f"{z//scale}.{z%scale:0{digits}d}"


def verify(m):
    prefix, target = DATA[m]
    f = list(prefix) + [0] + [-x for x in prefix[:0:-1]]
    check(len(f) == m, "bad row length")
    c = cosine_grid(m)
    local = certify_local(f, target, c)
    # Group triples by x+y+z modulo m. Both factors change sign on
    # adding m, and each residue occurs exactly m^2 times.
    q = m*m * sum(x*y for x, y in zip(f, c))
    error = m*m * sum(map(abs, f))
    q_lo, q_hi = Fraction(q-error, S), Fraction(q+error, S)
    check(q_lo > 0, "quantum score must be positive")
    lower, upper = local/q_hi, local/q_lo
    print(f"  Q in [{decimal_bound(q_lo)}, {decimal_bound(q_hi, True)}]")
    print(f"  L/Q in [{decimal_bound(lower)}, {decimal_bound(upper, True)}]")
    return lower, upper


def main():
    print("PC-10279 | three-qubit GHZ plus white noise | exact integer/rational checks")
    lo16, hi16 = verify(16)
    lo22, hi22 = verify(22)
    v = Fraction(983, 2000)
    check(Fraction("0.49142745") < lo22 <= hi22 < Fraction("0.49142746")
          < v < Fraction("0.491599") < lo16 <= hi16 < Fraction("0.491600"),
          "expected strict comparison failed")
    print("At v=983/2000=0.4915, v Q_22 > L_22 and v Q_16 < L_16.")
    print("PASS | the 22-setting witness gives a strictly tighter upper bound.")


if __name__ == "__main__":
    main()
