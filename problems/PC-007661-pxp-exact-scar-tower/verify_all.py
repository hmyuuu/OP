#!/usr/bin/env python3
"""Finite exact checks for the Hermitian PXP construction. No input files."""

import sys
from collections import Counter
from fractions import Fraction
from math import comb
from random import Random

if sys.flags.optimize:
    raise SystemExit("Please run without -O or -OO.")


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit
        mask ^= bit


def states(n):
    """Bit zero is the initially occupied central site."""
    def extend(s, i):
        if i >= n:
            yield s
        else:
            yield from extend(s, i + 1)
            if i != n - 1 or not s & 1:
                yield from extend(s | (1 << i), i + 2)
    return list(extend(0, 0))


def forward(s, n, initial):
    occupied_neighbors = (s << 1) | (s >> 1) | (s >> (n-1)) | ((s & 1) << (n-1))
    return ((1 << n) - 1) & ~(occupied_neighbors | (s ^ initial))


def tangents(limit):
    # Count alternating orders by the rank of the last letter.
    row, factorial = [1], 1
    result = [None]
    for length in range(1, 2*limit):
        if length > 1:
            row = [sum(row[:i] if length % 2 == 0 else row[i:])
                   for i in range(length)]
            factorial *= length
        if length % 2:
            a = (length + 1) // 2
            value = Fraction(sum(row), factorial)
            recurrence = sum(result[i] * result[a-i] for i in range(1, a))
            check(length*value == recurrence + (a == 1), ("tangent", a))
            result.append(value)
    return result


def offset_mask(n, indices):
    out = 0
    for i in indices:
        out |= 1 << (i % n)
    return out


def run_mask(n, left, right):
    # A repeated center always sees the occupied endpoint.
    return offset_mask(n, range(-2*left, 2*right+1, 2)) & ~1


def add_terms(out, terms, multiplier=1):
    for label, value in terms.items():
        out[label] += multiplier*value
        if not out[label]:
            del out[label]


def local_table(n, t):
    """Keep formal sqrt labels. Fold all degrees >= M-1 onto the full mask."""
    m = n // 2
    full = run_mask(n, 0, m-1)
    terms = {full: Counter({Fraction(2): 1})}
    for l in range(m-1):
        for r in range(m-1-l):
            d = Counter()
            for i, j, sign in ((l,r,1), (l-1,r,-1), (l,r-1,-1), (l-1,r-1,1)):
                if i >= 0 and j >= 0:
                    d[t[i+1]*t[j+1]/t[i+j+2]] += sign
            mask = run_mask(n, l, r)
            check(mask not in terms, ("unexpected alias", n, l, r))
            terms[mask] = d
            add_terms(terms[full], d, -1)
    table = {}
    x = full
    while True:
        value = Counter()
        for mask, d in terms.items():
            if x & mask == mask:
                add_terms(value, d)
        check(len(value) == 1 and list(value.values()) == [1], ("telescoping", n, x))
        table[x] = next(iter(value))
        if x == full:
            check(table[x] == 2, "incorrect cyclic weight")
        if not x:
            return full, table
        x = (x-1) & full


def rotated(s, n, i):
    return (s >> i) | ((s & ((1 << i)-1)) << (n-i))


def check_edge(f2, k, n, pi, pj, qi, qj):
    # W_i^2 = binom(n,k) p_i q_i / (total path count).
    # After clearing denominators these are the two directed matrix elements
    # in the diagonal basis of weights W. All square roots are positive.
    m, d = f2.numerator, f2.denominator
    wi = (k+1)*pi*qi
    wj = (n-k)*pj*qj
    check(m*wi*pj**2 == d*wj*((k+1)*pi)**2, "upward matrix element")
    check(m*wj*qi**2 == d*wi*((n-k)*qj)**2, "downward matrix element")
    check(pi > 0 and qj > 0 and m > 0, "nonpositive edge")


def tower(n, t, broken=False):
    initial = ((1 << n)-1)//3
    levels = [[] for _ in range(n+1)]
    for s in states(n):
        levels[(s ^ initial).bit_count()].append(s)
    check(levels[0] == [initial] and levels[n] == [initial << 1], "endpoints")
    p, q = Counter({initial: 1}), Counter({initial << 1: 1})
    for level in levels:
        for s in level:
            for b in bits(forward(s, n, initial)):
                p[s ^ b] += p[s]
    for level in reversed(levels[:-1]):
        for s in level:
            q[s] = sum(q[s ^ b] for b in bits(forward(s, n, initial)))
    total = q[initial]
    check(total > 0 and total == p[initial << 1], "full paths")
    full, weights = local_table(n, t)
    edges = 0
    for k, level in enumerate(levels):
        check(sum(p[s]*q[s] for s in level) == total, ("grade norm", n, k))
        incoming = Counter()
        for s in level:
            outgoing = 0
            for b in bits(forward(s, n, initial)):
                j = s ^ b
                x = rotated(s, n, b.bit_length()-1) & full
                f2 = Fraction(1) if broken and x == full else weights[x]
                check_edge(f2, k, n, p[s], p[j], q[s], q[j])
                # The verified entries are (k+1)*p[s]/p[j] and (n-k)*q[j]/q[s].
                incoming[j] += (k+1)*p[s]
                outgoing += (n-k)*q[j]
                edges += 1
            check(outgoing == (n-k)*q[s], ("lowering", s))
        if k < n:
            for j in levels[k+1]:
                check(incoming[j] == (k+1)*p[j], ("raising", j))
        # Test the commutator on the normalized grade vectors.
        up2 = (k+1)*(n-k)
        down2 = k*(n+1-k)
        check(down2-up2 == 2*k-n, ("commutator", k))
        check((k+1)**2 * comb(n, k+1) == up2 * comb(n, k), ("spin", k))
    return sum(map(len, levels)), edges, total


def pairs(k):
    return [(l, d-l) for d in range(k+1) for l in range(d//2+1)]


def pair_masks(n, pair):
    l, r = pair
    # Keep multiplicity when the two translates coincide after wrapping.
    yield run_mask(n, l, r)
    if l != r:
        yield run_mask(n, r, l)


def reflected(mask, n):
    return offset_mask(n, (1-b.bit_length() for b in bits(mask)))


def local_residual(n, env, weight, scale):
    """Twice (9), with all matrix entries scaled by 'scale'."""
    def x(j):
        return (env >> (j % n)) & 1

    f = weight(env, 0)
    value = 2*f**3 - 2*scale**2*f
    for step in (-1, 1):
        value -= f*(1-x(2*step))*weight(env, step % n)**2
    for j in range(2, n, 2):
        if x(j-1) or x(j+1):
            continue
        u = weight(env & ~(1 << j), 0)
        v = weight(env | (1 << j), 0) - u
        w = weight(env, j)
        g = weight(env | 1, j) - w
        twice_s0 = -v*w*w - (3*u+v)*w*g - u*g*g
        twice_delta = 2*v*w*w + (6*u+5*v)*w*g + (3*u+2*v)*g*g
        value += twice_s0 + x(j)*twice_delta
    return value


def residual(n, params, scale=1):
    """Build the entire sparse raising matrix. Return 2*scale^3 times
    the residual's single-flip coefficients at site zero. Inputs are the
    parameters multiplied by scale.
    """
    initial = ((1 << n)-1)//3
    full = initial & ~1
    masks = [(m, c) for pair, c in params.items() for m in pair_masks(n, pair)]
    amp = {}
    x = full
    while True:
        amp[x] = sum(v for m, v in masks if m & x == m)
        if x == 0:
            break
        x = (x-1) & full

    def weight(state, index):
        return amp[rotated(state, n, index) & full]

    configs = states(n)
    up = {s: {} for s in configs}
    down = {s: {} for s in configs}
    for s in configs:
        for b in bits(forward(s, n, initial)):
            up[s][s ^ b] = down[s ^ b][s] = weight(s, b.bit_length()-1)

    def product(first, middle, last_reversed):
        return sum(a * middle[i].get(j, 0) * b
                   for i, a in first.items() for j, b in last_reversed.items())

    vals = {}
    for s in configs:
        if not s & 1:
            continue
        d = s ^ 1
        vals[d] = (2*product(up[s], down, down[d])
                   - product(up[s], up, up[d])
                   - product(down[s], up, down[d])
                   - 2*scale**2*up[s][d])
        if n >= 4:
            check(vals[d] == local_residual(n, d, weight, scale),
                  ("local residual formula", n, d))
    for i in range(2, n-1):
        b = 1 << i
        for env in vals:
            if env & b:
                vals[env] -= vals[env ^ b]
    return vals


def separation(n, order, values):
    wanted = {m for pair in pairs(order+1) for m in pair_masks(n, pair)}
    occurrences = Counter(values.values())
    for m in wanted:
        b = reflected(m, n)
        v = values[m]
        check(v != 0, ("missing residual term", n, order, m))
        check(values[b] == v and occurrences[v] == 1 + (b != m),
              ("unintended equality", n, order, m))
    return len(wanted)


def initial_steps():
    first = {(0, 0): 12, (0, 1): -1}
    expected = {
        2: [-1000],
        4: [-1344, 464],
        6: [-1296, 130, 196, 196],
        8: [-1296, 185, 116, -18],
        10: [-1296, 185, 113, -18],
    }
    for n in range(2, 15, 2):
        zero = residual(n, {(0, 0): 1})
        check(zero[0] == (-1 if n == 2 else -2), ("bare", n))
        if n >= 4:
            for m in zero:
                if m:
                    check(zero[m] == sum(m == i for i in pair_masks(n, (0,1))),
                          ("bare coefficient", n, m))
        r = residual(n, first, 10)
        separation(n, 1, r)
        row = expected[min(10, n)]
        actual = [r[run_mask(n, *pair)] for pair in pairs(2)][:len(row)]
        check(row == actual, ("first residual", n, actual))
        if n <= 10:
            extra = sorted(set(r.values()) - set(row) - {0})
            print(f"  N={n:2d}  required={actual}  other nonzero={extra}")


def generic_steps():
    # A nonzero integer specialization certifies a nonzero polynomial.
    # The proof uses an algebraic choice near the desired coefficients.
    gen = Random(7661)
    for k in range(2, 7):
        params = {pair: gen.randrange(1, 10**9) for pair in pairs(k)}
        count = 0
        for n in range(2, 19, 2):
            count += separation(n, k, residual(n, params))
        print(f"  k={k}  required masks over N=2,4,...,18: {count}")


def signatures():
    # Polarize the full single-flip residual to extract the coefficient
    # of c*d_(0,a)*d_(0,b), with c=1. The linear term drops out.
    n = 16
    bare = residual(n, {(0, 0): 1})
    count = 0
    for size in range(3, n//2-1):
        for a in range(1, size//2+1):
            b = size-a
            if a == b:
                samples = [(1, residual(n, {(0,0): 1, (0,a): u})) for u in (-1, 1)]
                samples.append((-2, bare))
                divisor = 4
            else:
                samples = [(u*v, residual(n, {(0,0): 1, (0,a): u, (0,b): v}))
                           for u in (-1, 1) for v in (-1, 1)]
                divisor = 8
            for l in range(size+1):
                r = size-l
                m = run_mask(n, l, r)
                actual = sum(sign * vals[m] for sign, vals in samples)
                row = (5, 12, 3) if a == b else (10, 15, 6)
                col = 0 if min(l, r) == 0 else (1 if min(l, r) == a else 2)
                check(actual == divisor*row[col], ("signature", a, b, l, r, actual))
                count += 1
    print(f"  {count} exact cubic coefficients from sparse matrix products")


def main():
    print("Exact ladder checks (path counts versus periodic projector expansion)")
    print("   N    states    edges    complete legal flip sequences")
    t = tangents(12)
    for n in range(2, 25, 2):
        size, edges, paths = tower(n, t)
        print(f"  {n:2d}  {size:8d} {edges:8d}    {paths}")
    print("First corrected residual times 2000 (order 00,01,02,11 where applicable)")
    initial_steps()
    print("Nonvanishing and separation witnesses for later residuals")
    generic_steps()
    signatures()
    print("  Local formula (9) agrees with every tested residual entry for N >= 4")
    try:
        tower(8, t, broken=True)
    except ArithmeticError as err:
        check(str(err) == "upward matrix element", ("unexpected failure", err))
        print("Negative control: cyclic squared weight 2 -> 1 rejected at", err)
    else:
        raise ArithmeticError("bad cycle weight passed")
    try:
        separation(12, 1, residual(12, {(0, 0): 1}))
    except ArithmeticError as err:
        check(err.args[0][0] == "missing residual term", ("unexpected failure", err))
        print("Negative control: omitting order one fails to generate order two")
    else:
        raise ArithmeticError("zero first correction passed")
    print("PASS: all finite exact checks and both negative controls")


if __name__ == "__main__":
    main()
