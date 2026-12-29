#!/usr/bin/env python3
"""Exact, deterministic finite checks for PC-15478. Python standard library only."""
from fractions import Fraction as Q
from itertools import product
from math import comb


class Mismatch(Exception):
    """A mathematical check failed, distinct from runtime errors."""


def require(value, tag):
    if not value:
        raise Mismatch(tag)


def reject(label, tag, test):
    try:
        test()
    except Mismatch as exc:
        if str(exc) != tag:
            raise
        print("REJECT " + label + " [" + tag + "]")
        return
    raise Mismatch("accepted negative control " + label)


def weight(x):
    return bin(x).count("1")


def parity(x):
    return weight(x) % 2


def sign(x):
    return (-1) ** parity(x)


def walsh(values):
    w = list(values)
    n = len(w)
    require(n > 0 and n & (n - 1) == 0, "Walsh shape")
    h = 1
    while h < n:
        for start in range(0, n, 2 * h):
            for j in range(start, start + h):
                u, v = w[j], w[j + h]
                w[j], w[j + h] = u + v, u - v
        h *= 2
    return w


def mat(n, m, f):
    return tuple(tuple(f(i, j) for j in range(m)) for i in range(n))


def ident(n):
    return mat(n, n, lambda i, j: int(i == j))


def add(*args):
    return tuple(tuple(map(sum, zip(*rows))) for rows in zip(*args))


def times(a, x):
    return tuple(tuple(a * y for y in row) for row in x)


def trp(x):
    return tuple(zip(*x))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def mul(x, y):
    cols = trp(y)
    return tuple(tuple(dot(row, col) for col in cols) for row in x)


def outer(x):
    return mat(len(x), len(x), lambda i, j: x[i] * x[j])


def hs(x, y):
    return sum(dot(a, b) for a, b in zip(x, y))


def gram(x):
    return mul(trp(x), x)


I = ident(2)
X = ((0, 1), (1, 0))
Z = ((1, 0), (0, -1))
# Real orthonormal Pauli representatives. XZ differs from Y by a unit phase.
P = (I, X, Z, mul(X, Z))


def auxiliary_slice(b, p):
    return mat(2, 2, lambda i, j: Q(1, 2) * sum(
        p[s][t] * b[2*s+i][2*t+j] for s, t in product(range(2), repeat=2)))


def entangled_check(wrong_character=False):
    """Alice's auxiliary qubit and Bob's last qubit form an EPR pair."""
    axes = (X, Z, add(times(Q(3, 5), X), times(Q(4, 5), Z)),
            add(times(Q(4, 5), X), times(Q(-3, 5), Z)))
    aa = [[times(Q(1, 2), add(I, times((-1)**a, axis))) for a in range(2)]
          for axis in axes]
    # An orthogonal entangled measurement on input and auxiliary.
    vectors = ((3, 0, 0, 4), (4, 0, 0, -3), (0, 3, 4, 0), (0, 4, -3, 0))
    bb = [times(Q(1, 25), outer(v)) for v in vectors]
    require(add(*bb) == ident(4) and all(gram(b) == b for b in bb), "Bob POVM")
    require(all(add(*basis) == I and all(gram(a) == a for a in basis)
                for basis in aa), "Alice POVM")
    bs = [[auxiliary_slice(b, p) for p in P] for b in bb]
    for b, slices in zip(bb, bs):
        require(add(*map(gram, slices)) == auxiliary_slice(gram(b), I),
                "operator Parseval")
    chi = [[Q(hs(p, mul(mul(trp(k), p), k)), 2) for k in P] for p in P]
    require(gram(chi) == times(4, ident(4)), "Pauli characters")
    if wrong_character:
        chi[1] = chi[2]
    ah = [[times(Q(1, 4), add(*(times(chi[i][k], aa[k][a]) for k in range(4))))
           for i in range(4)] for a in range(2)]
    for a in range(2):
        require(add(*map(gram, ah[a])) ==
                times(Q(1, 4), add(*(gram(basis[a]) for basis in aa))),
                "key Parseval")
    # For each pair of answers compute the direct score operator by contraction
    # and independently compute its Fourier coefficients by equation (2).
    direct, fourier = [], []
    for a, c in product(range(2), range(4)):
        terms = []
        for k, unitary in enumerate(P):
            contracted = mat(2, 2, lambda s, t: Q(1, 2) * sum(
                aa[k][a][i][j] * bb[c][2*s+i][2*t+j]
                for i, j in product(range(2), repeat=2)))
            terms.append(mul(mul(trp(unitary), contracted), unitary))
        effect = times(Q(1, 4), add(*terms))
        direct.append([Q(hs(p, effect), 2) for p in P])
        fourier.append([Q(hs(ah[a][i], bs[c][i]), 2) for i in range(4)])
    require(direct == fourier, "conjugation identity")
    require(list(map(sum, zip(*direct))) == [1, 0, 0, 0], "score normalization")
    best = 0
    for g in product((-1, 1), repeat=8):
        mass = sum(abs(dot(g, column)) for column in zip(*direct))
        require(mass**2 <= 2, "smaller alphabet bound")
        best = max(best, mass)
    require(best >= 1, "constant score")
    return best


def bent_check(corrupt=False):
    for h in range(1, 6):
        samples = [sign((x & (x >> 1)) & 0x5555) for x in range(4**h)]
        if corrupt:
            samples[0] = -samples[0]
        coeff = walsh(samples)
        require(all(abs(c) == 2**h for c in coeff), "flat Walsh spectrum")
        require(Q(sum(map(abs, coeff)), len(samples))**2 == len(samples), "sharpness")


SIX = tuple(i for i in range(32) if weight(i) <= 1)
U = tuple(int(i in SIX) for i in range(32))


def defect(plus=False):
    # Unnormalized singlet x singlet x minus.
    return tuple(((-1)**((x & 1) + ((x >> 2) & 1) + (0 if plus else x >> 4)))
                 if (x & 3) in (1, 2) and ((x >> 2) & 3) in (1, 2) else 0
                 for x in range(32))


V = defect()


def block_check(forbidden=3, v=V, expected_gap=Q(5, 8)):
    bad = [i for i in range(32) if weight(i) == forbidden]
    rows = [tuple(sign(x & y) for x in range(32)) for y in bad]
    fail = times(Q(1, 32), gram(rows))
    require(mul(fail, fail) == fail, "Fourier projector")
    require(all(dot(row, U) == 0 for row in rows), "good X support")
    require(dot(U, U) == 6 and dot(v, v) == 8 and all(v[i] == 0 for i in SIX),
            "block support")
    require(tuple(dot(row, v) for row in fail) == v, "defect X support")
    small = mat(6, 6, lambda i, j: fail[SIX[i]][SIX[j]])
    require(small == mat(6, 6, lambda i, j: Q(12*int(i == j)-2, 32)), "Gram counts")
    good = times(Q(1, 6), outer([1]*6))
    sts = add(ident(6), times(-1, small))
    require(sts == add(good, times(expected_gap, add(ident(6), times(-1, good)))),
            "residual singular square")
    require(expected_gap < Q(4, 5)**2, "energy constant")


def moments(state):
    # i^|x&z| times the autocorrelation. Odd exponents have zero correlation.
    norm = dot(state, state)
    result = {}
    for x in range(32):
        coeff = walsh([state[j] * state[j ^ x] for j in range(32)])
        for z in range(32):
            exponent = weight(x & z)
            require(exponent % 2 == 0 or coeff[z] == 0, "Hermitian phase")
            result[x, z] = Q((-1)**(exponent//2) * coeff[z], norm)
    require(sum(a*a for a in result.values()) == 32, "pure Pauli Parseval")
    return result


def moments_check(limit=Q(2, 3)):
    s, t = moments(U), moments(V)
    require(s[0, 0] == t[0, 0] == 1, "identity moment")
    require(max(abs(s[p]) for p in s if p != (0, 0)) <= limit, "Pauli attenuation")
    require(sum(s[p]*t[p] for p in s) == 0, "orthogonal projectors")
    pairs = set(zip(s.values(), t.values()))
    joint = {(Q(1), Q(1))}
    for _ in range(8):
        joint = {(a*c, b*d) for a, b in joint for c, d in pairs}
        require(all(a == b or abs(a) <= limit for a, b in joint), "replica attenuation")
    return Q(sum(map(abs, s.values())), 32)


def polynomial_check(multiplier=2):
    r = Q(5, 6)
    for bits in range(513):
        d = multiplier * bits + 6
        require(r * (d + 2) <= d + 1, "decreasing tail")
        require(r**(2*d) * 2**bits <= 1, "tail budget")
        require(8*d*d + 2*(d+1) <= 10*d*d, "derivative constant")
    # Derivative of the binomial mixture at zero by full coefficient expansion.
    for m in range(1, 21):
        values = [Q((j*j + 5*j + 2) % 13, 13) for j in range(m+1)]
        co = [Q(0)] * (m+1)
        for j, val in enumerate(values):
            for k in range(m-j+1):
                co[j+k] += comb(m, j)*comb(m-j, k)*(-1)**k*val
        require(co[0] == values[0] and co[1] == m*(values[1]-values[0]),
                "one-defect derivative")
        require(sum(co) == values[-1], "binomial endpoint")
    # Direct differentiation of Pauli words on the actual block states.
    s, t = moments(U), moments(V)
    changed = sorted(set((s[p], t[p]) for p in s if s[p] != t[p]))
    for k in range(1, 51):
        factors = [changed[(7*j + k) % len(changed)] for j in range(k)]
        val, slope = Q(1), Q(0)
        for a, b in factors:
            val, slope = val*a, slope*a + val*(b-a)
        one = Q(0)
        for j in range(k):
            term = Q(1)
            for i, (a, b) in enumerate(factors):
                term *= b if i == j else a
            one += term
        require(slope == one - k*val and abs(slope) <= 2*k*r**(k-1),
                "Pauli product derivative")


def cheb(x, d):
    a, b = 1, x
    for _ in range(d):
        a, b = b, 2*x*b-a
    return a


def chebyshev_check():
    for m in range(2, 65):
        d = 1
        while 2*d*d < 3*(m-1):
            d += 1
        # epsilon=1/16, so the square of the denominator must be at least 16.
        tt = [cheb(1+Q(2*(1-j), m-1), d) for j in range(m+1)]
        require(tt[0] >= 1+Q(2*d*d, m-1) >= 4, "Chebyshev growth")
        require(all(abs(a) <= 1 and 16*a*a <= tt[0]**2 for a in tt[1:]),
                "operator approximation")
    # Compute the exact Pauli mass of a nontrivial polynomial filter on
    # commuting blocks, using the basis I, P and P^2=P to separate supports.
    local_mass = moments_check()
    m, d = 5, 3
    vals = [cheb(1+Q(2*(1-j), m-1), d) for j in range(m+1)]
    table = [Q(vals[m-weight(x)]**2, vals[0]**2) for x in range(1 << m)]
    for i in range(m):
        for x in range(1 << m):
            if x & (1 << i):
                table[x] -= table[x ^ (1 << i)]
    mass = 0
    for supp in range(1 << m):
        matching = sum(table[x] * Q(1, 32)**(weight(x)-weight(supp))
                       for x in range(1 << m) if supp & x == supp)
        mass += abs(matching) * (local_mass-Q(1, 32))**weight(supp)
    require(mass <= (2*(3+4*(1+local_mass))+1)**(2*d), "Chebyshev mass")
    return mass


def spectral_check(coupling=1):
    # Noncommuting data projections. Check equation (10) on the defect.
    pz = ((1, 0), (0, 0))
    px = times(Q(1, 2), outer((1, 1)))
    require(mul(px, pz) != mul(pz, px), "noncommuting source")
    for m in range(2, 25):
        for numerator in range(21):
            lam = Q(numerator, 20)
            sector = [(lam + w*(1-coupling*lam))/m for w in range(m+1)]
            require(sector[1] == Q(1, m), "scalar sector")
            require(min(sector) == lam/m and max(sector) <= 1, "spectral range")
        for w in range(m+1):
            lifted = [times(Q(1, m), add(h, times(w, add(I, times(-1, h)))))
                      for h in (pz, px)]
            if w == 1:
                for letters in product(lifted, repeat=5):
                    value = I
                    for p in letters:
                        value = mul(value, p)
                    require(value == times(Q(1, m**5), I), "ordered word")
    for t in range(1, 101):
        require(Q(t-1, t)**t < Q(1, 2), "amplified overlap")
        require((1+Q(t-1, t)**t)/2 < Q(3, 4), "NO threshold")


def score_check():
    # Use a single data qubit passing both layers. Compute the X-basis
    # diagonal via a dense change of basis, and evaluate on u and v.
    data = (1, 0)
    true = tuple(a*b for a in data for b in U)
    false = tuple(a*b for a in data for b in V)

    def score(state):
        den = dot(state, state)
        zpass = sum(y*y for j, y in enumerate(state) if (j & 31) in SIX)
        xpass = sum(y*y for j, y in enumerate(walsh(state)) if weight(j & 31) != 3)
        return (Q(zpass, den) + Q(xpass, 64*den))/2

    require(score(true) == 1 and score(false) == 0, "layer score")
    for a in range(4):
        basis = tuple(int(i == a) for i in range(64))
        require(score(basis) == (int(a != 3)+Q(22, 32))/2, "plane average")
    # A nonconstant data-only score has the same value with clean and
    # defective blocks but violates the separate variation assumption.
    require(sum(x*x for x in false[:32]) == dot(false, false) and
            sum(x*x for x in false[32:]) == 0, "spectator example")
    # An explicit finite witness to separation at b = 16 and c-s = 1/2.
    b, m = 16, 1 << 16
    bound = Q(10*(2*b+6)**2, m)
    require(bound < Q(1, 2), "finite bound")
    return bound


def affine_check():
    affine, nonlinear = 0, 0
    for bits in range(256):
        f = [i for i in range(8) if bits >> i & 1]
        translated = {x ^ f[0] for x in f}
        linear = all(x ^ y in translated for x in translated for y in translated)
        bad = [(a, b, c) for a, b, c in product(f, repeat=3) if (a ^ b ^ c) not in f]
        require(linear == (not bad), "affine criterion")
        if linear:
            affine += 1
        else:
            nonlinear += 1
            for a, b, c in bad:
                labels = [a ^ (h*(b ^ a)) ^ (k*(c ^ a))
                          for h, k in product((0, 1), repeat=2)]
                require(len(set(labels)) == 4 and
                        [z in f for z in labels] == [True, True, True, False],
                        "nonaffine plane")
        # Full Hadamard conjugation of the diagonal projector for every set.
        h8 = mat(8, 8, lambda i, j: sign(i & j))
        diagonal = mat(8, 8, lambda i, j: int(i == j and i in f))
        qx = times(Q(1, 8), mul(mul(h8, diagonal), h8))
        require(all(qx[i][i] == Q(len(f), 8) for i in range(8)), "unbiased layer")
    require((affine, nonlinear) == (52, 204), "subset counts")
    return affine, nonlinear


def index_check(shift_index=False):
    for t in range(1, 8):
        count = 1 << (2*t)
        samples = [int((z & (z >> t)) == 0) for z in range(count)]
        coeff = walsh(samples)
        require(Q(coeff[0], count) == Q(3, 4)**t, "clause mean")
        require(Q(sum(map(abs, coeff[1:])), count) == Q(3, 2)**t - Q(3, 4)**t,
                "clause Fourier mass")
        for x, j in product(range(1 << t), range(t)):
            other = (j + int(shift_index)) % t
            right = 1 << (t+other)
            require(samples[x ^ right] == 1-((x >> j) & 1), "INDEX bit")
            if t <= 2:
                # Two identical copies, independent masks for their labels.
                left = x + count*x
                right = right + count*right
                for a, b in ((left, right), (right, left)):
                    pairs = {(s ^ a, s ^ b) for s in range(count**2)}
                    expected = {(s, s ^ (left ^ right)) for s in range(count**2)}
                    require(pairs == expected, "two-copy masks")
        # For uniform x, the opposite basis term cancels in decoding.
        for opposite in (Q(0), Q(1, 8), Q(3, 8), Q(1)):
            p0, p1 = (1+opposite**t)/2, opposite**t/2
            require((p0 + 1-p1)/2 == Q(3, 4), "INDEX success")


def gf8mul(a, b):
    out = 0
    while b:
        if b & 1:
            out ^= a
        b >>= 1
        a <<= 1
        if a & 8:
            a ^= 0b1011  # x^3 + x + 1
    return out


def fingerprint_check(drop_seed=False):
    for x in range(1, 8):
        require({gf8mul(x, y) for y in range(8)} == set(range(8)), "finite field")
    for length in range(1, 5):
        counts = [0] * (1 << length)
        for u, v in product(range(8), repeat=2):
            power = 1
            mask = 0
            for j in range(length):
                mask |= parity(power & (0 if drop_seed else v)) << j
                power = gf8mul(power, u)
            for s in range(1 << length):
                counts[s] += parity(mask & s)
        require(counts[0] == 0 and min(counts[1:]) >= 4*(9-length),
                "syndrome detection")


def main():
    print("PC-15478 | exact finite checks | integers and rationals")
    best = entangled_check()
    print("PASS 01  EPR contraction, operator Parseval, 256 sign tables, max mass =", best)
    bent_check()
    print("PASS 02  square-root alphabet bound attained for 1 through 5 pairs")
    block_check()
    print("PASS 03  five-qubit Gram spectrum 1 and 5/8, common pass and double failure")
    mass = moments_check()
    print("PASS 04  1024 Pauli words per vector, 8 replica counts, good projector mass =", mass)
    polynomial_check()
    print("PASS 05  one-defect derivatives and tail estimates for b = 0 through 512")
    mass = chebyshev_check()
    print("PASS 06  filters m = 2 through 64, m=5 d=3 exact mass =", mass)
    spectral_check()
    print("PASS 07  spectral sectors, noncommuting word restrictions, amplified overlap")
    print("         two-layer scores, bound at b=16 and m=65536 =", score_check())
    counts = affine_check()
    print("PASS 08  all 256 three-bit subsets, affine and nonaffine counts =", counts)
    index_check()
    print("PASS 09  INDEX and repeated Fourier masses t = 1 through 7, two-copy masks")
    fingerprint_check()
    print("PASS 10  all 64 seed pairs and all syndromes of length 1 through 4")
    print("Negative controls (each altered claim must fail its specified check)")
    reject("swap two key characters", "conjugation identity", lambda: entangled_check(True))
    reject("flip one bent sign", "flat Walsh spectrum", lambda: bent_check(True))
    reject("forbid X weight 2", "good X support", lambda: block_check(forbidden=2))
    reject("replace minus by plus", "defect X support", lambda: block_check(v=defect(True)))
    reject("change 5/8 to 3/8", "residual singular square",
           lambda: block_check(expected_gap=Q(3, 8)))
    reject("claim q = 1/2", "Pauli attenuation", lambda: moments_check(Q(1, 2)))
    reject("use d = b + 6", "tail budget", lambda: polynomial_check(1))
    reject("omit the data coupling", "scalar sector", lambda: spectral_check(0))
    reject("read adjacent INDEX bit", "INDEX bit", lambda: index_check(True))
    reject("zero the second seed", "syndrome detection", lambda: fingerprint_check(True))
    print("PASS | 10 positive groups | 10 negative controls rejected")


if __name__ == "__main__":
    main()
