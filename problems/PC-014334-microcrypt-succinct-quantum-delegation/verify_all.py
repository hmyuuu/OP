#!/usr/bin/env python3
"""Finite checks for the argument in proof.md. Python 3, standard library only.

No asymptotic security claim is inferred from testing toy circuits.
All vector and probability comparisons are exact.
"""

import sys
from fractions import Fraction as F
from itertools import product
from math import comb

if not __debug__:
    raise SystemExit("Run without -O or -OO.")


class CheckError(Exception):
    pass


def require(value, message):
    if not value:
        raise CheckError(message)


def negative(name, test):
    try:
        test()
    except CheckError as exc:
        print("EXPECTED FAILURE  {}  ({})".format(name, exc))
    else:
        raise CheckError("negative control unexpectedly passed: " + name)


H = F(1, 128)


def positive(terms, message):
    """Prove sum(a_i h^i) > 0 on (0,H] by factoring the lowest monomial."""
    m = min(terms)
    lower = terms[m] + sum(c * H**(i-m) for i, c in terms.items()
                           if i > m and c < 0)
    require(lower > 0, message)


def budget(power):
    # Delta=xi=h^power, w=h^8, four components at most.
    # Clear the denominator 1-w, divide by h^8 and use power=16 or 12.
    require(power in (12, 16), "unexpected exponent")
    positive({0: 1, 8: -2}, "positive denominator")
    require(2 * H**8 + 2 * H**(power-8) < 1, "test failure bound")
    require(4 * H**(power-8) < 1, "coverage bound")
    require(2 * H**(power-8) < 1, "unread bound")
    # 9h^8 divided by h^2/2 or by h gives respectively 18h^6, 9h^7.
    positive({0: 20-18, 1: -3*9}, "three exceptional counts")
    # Initial error, r times step error, and terminal error.
    costs = [(6, 20), (power-8, 2),
             (6-4, 20), (power-8-4, 4),
             (8, 18), (7, 18), (power-8, 2)]
    poly = {0: F(1, 4)}
    for i, c in costs:
        poly[i] = poly.get(i, 0) - c
    positive(poly, "total loss reaches the 1/4 gap")
    return sum(c * H**i for i, c in costs)


def check_repair():
    # The inequality L*2u*(1-2u)^(L-1) <= 1 holds for u=x(1-x).
    # Its left side is the one-success term of a binomial expansion.
    # Verify (4) independently by propagating unnormalized density matrices.
    def mul(a, b):
        return tuple(tuple(sum(a[i][k]*b[k][j] for k in range(2))
                           for j in range(2)) for i in range(2))

    def project(p, rho):
        return mul(mul(p, rho), p)

    def add(a, b):
        return tuple(tuple(a[i][j]+b[i][j] for j in range(2))
                     for i in range(2))

    miss = ((0, 0), (0, 1))
    start = ((1, 0), (0, 0))
    cases = 0
    for t in [F(j, 20) for j in range(21)]:
        c, s = (1-t*t)/(1+t*t), 2*t/(1+t*t)
        x, off = c*c, c*s
        b = ((x, off), (off, 1-x))
        nb = ((1-x, -off), (-off, x))
        require(mul(b, b) == b and c*c + s*s == 1, "projector")
        rho = project(miss, project(b, start))
        u = x*(1-x)
        for length in range(1, 14):
            tail = u * (1-2*u)**(length-1)
            require(rho == ((0, 0), (0, tail)), "repair tail")
            require(2*length*tail <= 1, "binomial bound")
            rho = project(miss, add(project(b, rho), project(nb, rho)))
            cases += 1

    # The two alternating measurements have the shrinkage/return law of §3.
    # Enumerate all histories from the squared amplitudes of the eigenlines.
    n = 8
    hist = 0
    for c, s in [(F(3, 5), F(4, 5)), (F(4, 5), F(3, 5)),
                 (F(20, 29), F(21, 29))]:
        q = c*c
        require(F(1, 4) <= q <= F(3, 4), "dilution range")
        lines = (((0, 1), (1, 0)), ((-s, c), (c, s)))
        counts = [F(0)]*(n+1)
        for record in product((0, 1), repeat=n):
            v, mass, old, count = (1, 0), F(1), 1, 0
            for step, bit in enumerate(record):
                z = lines[(step+1) % 2][bit]
                mass *= (v[0]*z[0] + v[1]*z[1])**2
                count += int(old == bit)
                v, old = z, bit
            if old == 1:
                require(v == (1, 0), "clean return")
            counts[count] += mass
            hist += 1
        require(counts == [comb(n, i)*q**i*(1-q)**(n-i)
                           for i in range(n+1)], "binomial estimator law")
    # Dividing the §3 loss by epsilon, with b<=3 and L>=24/epsilon.
    require(F(4, 16)+F(1, 8)+F(6, 24) < 1, "repair constants")
    print("PASS  repair: {} tails and {} estimator histories".format(cases, hist))


def parity(x):
    return bin(x).count("1") % 2


def css_channels():
    # Seven-qubit CSS code. Parity-check columns are 001 through 111.
    rows = [sum(1 << (j-1) for j in range(1, 8) if j & (1 << i))
            for i in range(3)]
    stab = {0}
    for row in rows:
        stab |= {x ^ row for x in stab}
    require(len(stab) == 8 and all(not parity(x & y) for x in stab
                                   for y in stab), "dual containment")
    errors = [0] + [1 << j for j in range(7)]
    labels = {}
    for bit in (0, 1):
        for word in stab:
            for err in errors:
                y = word ^ (127*bit) ^ err
                require(y not in labels, "decoding balls intersect")
                labels[y] = bit
    require(len(labels) == 128, "incomplete decoding table")

    # Inverse images of the logical basis vectors under syndrome recovery.
    # Each Z-basis vector has squared norm 8 before normalization.
    # X logical vectors use sums and differences with squared norm 16.
    # Multiply all operators by 128 so Walsh projectors are integral.
    size = range(128)
    recovered = [[[0]*128 for _ in size] for _ in range(4)]
    for a, b in product(errors, repeat=2):
        vectors = [{y ^ a ^ (127*t): (-1)**parity((y ^ (127*t)) & b) for y in stab}
                   for t in (0, 1)]
        for sign in (1, -1):
            v = vectors[0].copy()
            v.update({i: sign*z for i, z in vectors[1].items()})
            vectors.append(v)
        for k, v in enumerate(vectors):
            factor = 128 // len(v)
            for i, vi in v.items():
                for j, vj in v.items():
                    recovered[k][i][j] += factor * vi * vj
    walsh = [[sum((-1)**parity(y & mask) for y in size if labels[y] == bit)
              for mask in size] for bit in (0, 1)]
    for i, j in product(size, repeat=2):
        for bit in (0, 1):
            z = 128 * int(i == j and labels[i] == bit)
            require(recovered[bit][i][j] == z, "Z recovery")
            require(recovered[2+bit][i][j] == walsh[bit][i ^ j], "X recovery")
    print("PASS  CSS: all 65536 entries of the four logical measurement effects")

    def check_label(flip):
        for mask in size:
            require(recovered[2][0][mask] == walsh[flip][mask],
                    "wrong logical X effect")
    negative("reverse the logical X labels", lambda: check_label(1))


def check_routing():
    # A toy two-level path with a 2-qubit message per node. The toy K has
    # no security role. Registers are C,D0,D1,childD0,childD1,L0,L1,flag.
    # Compare the augmented gate to the oracle implementation as operators,
    # including invalid components. Keep a common scale of 5 per rotation.
    def perm(v, fn):
        return {fn(i): z for i, z in v.items()}

    def bit(x, k):
        return (x >> k) & 1

    def cx(v, i, j):
        return perm(v, lambda x: x ^ (bit(x, i) << j))

    def rot(v, k, inverse):
        out = {}
        for x, z in v.items():
            y = x ^ (1 << k)
            off = 4 * (-1 if inverse ^ bool(bit(x, k)) else 1)
            out[x] = out.get(x, 0) + 3*z
            out[y] = out.get(y, 0) + off*z
        return {i: z for i, z in out.items() if z}

    def decode(v, c, a, b):
        return cx(rot(cx(v, c, a), b, False), b, c)

    def encode(v, c, a, b):
        return cx(rot(cx(v, b, c), b, True), c, a)

    def swap(v):
        def exchange(i):
            delta = (i ^ (i >> 5)) & 3
            return i ^ delta ^ (delta << 5)
        return perm(v, exchange)

    def path(v, child, check_parent):
        v = decode(v, child, 3, 4)
        v = perm(v, lambda i: i ^ (128 if (not check_parent or not bit(i, 2))
                                     and not bit(i, 4) and bit(i, child) else 0))
        return encode(v, child, 3, 4)

    def direct(v, world, branch):
        v = decode(v, 0, 1, 2)
        v = path(v, 5*world+branch, True)
        return encode(v, 0, 1, 2)

    def oracle(v, world, branch, broken):
        v = decode(v, 0, 1, 2)
        if world:
            v = swap(v)
        ok = {i: z for i, z in v.items() if broken or not bit(i, 2)}
        out = path(ok, branch, False)
        out.update({i: 25*z for i, z in v.items() if i not in ok})
        if world:
            out = swap(out)
        return encode(out, 0, 1, 2)

    def run(broken):
        for world, branch, x in product(range(2), range(2), range(256)):
            v = {x: 1}
            y = direct(v, world, branch)
            require(sum(z*z for z in y.values()) == 5**8, "path norm")
            require(y == oracle(v, world, branch, broken), "path gate mismatch")
    run(False)
    print("PASS  guarded gate: 1024 exact columns over two worlds and two paths")
    negative("allow access on an invalid parent", lambda: run(True))


def main():
    check_repair()
    css_channels()
    check_routing()
    losses = budget(16)
    print("PASS  inequalities for all 0 < h <= 1/128")
    print("      total loss at h=1/128 is {} < 1/4".format(losses))
    negative("weaken the accuracy exponent to 12", lambda: budget(12))
    print("PASS  all finite checks and 3 negative controls")
    print("Scope: exact finite identities and bounds. Security requires mathematical review.")


if __name__ == "__main__":
    main()
