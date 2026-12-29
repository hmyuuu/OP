#!/usr/bin/env python3
"""Exact finite and inequality checks accompanying PC-13357.

Standard library only. No input, network, randomness, subprocesses or threads.
The examples check proof components, not asymptotic security by enumeration.
"""
from fractions import Fraction as F
from itertools import combinations, product
from collections import Counter


class CheckFailure(Exception):
    pass


def require(condition, name):
    if not condition:
        raise CheckFailure(name)


def sign(a):
    return 1 - 2 * (bin(a).count("1") % 2)


def span(mask, loc=(1, 1, 2, 3)):
    values = {0}
    for i, x in enumerate(loc):
        if mask & (1 << i):
            values |= {v ^ x for v in values}
    return values


def trine(bad_rank=False, bad_readout=False):
    # Bits 1,...,4 are little endian. Integer columns have norms sqrt(6), sqrt(2).
    R = (0, 5, 10)
    loc = (1, 1, 2, 2 if bad_rank else 3)
    w = [len(span(u, loc)).bit_length() - 1 for u in range(16)]
    v = (1, -1, -1)
    cols = ((2, 1, 1), (0, 1, -1))
    for i, j in product(range(3), repeat=2):
        entry = sum(w[u] * sign(u & (R[i] ^ R[j])) for u in range(16))
        require(entry == 24 * (i == j) + v[i] * v[j], "compressed rank")
        uu = sum(F(c[i] * c[j], norm) for c, norm in zip(cols, (6, 2)))
        require(uu == (i == j) - F(v[i] * v[j], 3), "encoded projector")
    for i, j in product(range(2), repeat=2):
        def form(d):
            return sum(x*y*z for x, y, z in zip(cols[i], cols[j], d))
        norm = (6, 2)[i]
        require(form((1, 1, 1)) == norm*(i == j), "isometry")
        require(form((2, -1, -1)) == norm*(i == j)*(-1)**i, "Z readout")
        # X diagonal divided by sqrt(3), sqrt(6*2)/sqrt(3)=2.
        require(form((0, 1, 1 if bad_readout else -1)) == 2*(i != j), "X readout")
    for u, i in product(range(16), range(4)):
        require(abs(w[u] - w[u ^ (1 << i)]) <= 1, "unit rank change")
    require(3*64 > 121, "small-gap example")


def transpose(a):
    return list(zip(*a))


def mm(a, b):
    bt = transpose(b)
    return [[sum(x*y for x, y in zip(row, col)) for col in bt] for row in a]


def kron(a, b):
    return [[x*y for x in ar for y in br] for ar in a for br in b]


def singleton():
    # Rescale X and its estimator by 1/sqrt(3), use unnormalized columns.
    u = [[2, 0], [1, 1], [1, -1]]
    V = kron(u, u)
    I, X, Z = [[1, 0], [0, 1]], [[0, F(1, 3)], [1, 0]], [[1, 0], [0, -1]]
    ops = (I, X, Z)
    diag = ((1, 1, 1), (0, 1, -1), (2, -1, -1))
    names = ((1, 0), (2, 0), (0, 1), (0, 2), (1, 2))

    def step(b, name):
        i, j = name
        d = [x*y for x in diag[i] for y in diag[j]]
        rhs = mm(b, kron(ops[i], ops[j]))
        return [[z*x-y for x, y in zip(row, other)]
                for z, row, other in zip(d, b, rhs)]

    val = {pair: step(step(V, pair[0]), pair[1]) for pair in product(names, repeat=2)}
    count = 0
    for word in product(names, repeat=4):
        if any(sum(bool(op[site]) for op in word) == 1 and
               all(not (op[site] and op[1-site]) for op in word) for site in range(2)):
            check = mm(transpose(val[word[:2]]), val[word[2:]])
            require(not any(any(row) for row in check), "isolated support")
            count += 1
    require(count == 128, "moment coverage")
    return count


def covariance(shared=False):
    # All 256 choices of four independent Boolean functions on a one-bit symbol.
    grams = [[0]*64 for _ in range(64)]
    for table in range(256):
        z = []
        for y in range(4):
            a, b = y & 1, y >> 1
            out = 0
            for j, address in enumerate((a, a, b, a ^ b)):
                domain = 0 if shared and j == 1 else j
                out |= ((table >> (2*domain+address)) & 1) << j
            z.append(out)
        # Values scaled by four. Every Fourier coefficient is 0 or +/- 1 here.
        vals = [sum(sign(u & z[y])*sign(E & y) for y in range(4))
                for u in range(16) for E in range(4)]
        nz = [(i, v) for i, v in enumerate(vals) if v]
        for i, x in nz:
            for j, y in nz:
                grams[i][j] += x*y
    for i, j in product(range(64), repeat=2):
        u, E = divmod(i, 4)
        allowed = span(u)
        expected = 256*16//len(allowed) if i == j and E in allowed else 0
        require(grams[i][j] == expected, "Fourier covariance")


def phase_law(wrong=False):
    # Three linear evaluations of a two-bit message. Activity 1/2,
    # uniform binary scalar on activity. The chosen dual sees all three.
    forms = (1, 2, 3)
    direct = [F(0)]*4
    for raw in product(range(4), repeat=3):
        prob = F(1)
        for f in raw:
            for y in range(2):
                prob *= F(1 if (f >> y) & 1 else 3, 4)
        phases = []
        for m in range(4):
            bits = [(f >> int(sign(m & a) == -1)) & 1 for a, f in zip(forms, raw)]
            phases.append((-1)**sum(bits))
        for x in range(4):
            direct[x] += prob*F(sum(phases[m]*sign(x & m) for m in range(4)), 4)**2
    mix = [F(0)]*4
    r = F(1, 2) if wrong else F(3, 4)
    for mask in range(8):
        weight = bin(mask).count("1")
        support = span(mask, forms)
        for x in support:
            mix[x] += r**weight*(1-r)**(3-weight)/len(support)
    require(sum(direct) == 1 and direct == mix, "sparse phase law")


# GF(512) in the polynomial basis, modulo X^9 + X^4 + 1.
def mul(x, y):
    out = 0
    while y:
        if y & 1:
            out ^= x
        x <<= 1
        if x & 512:
            x ^= 529
        y >>= 1
    return out


def power(x, t):
    out = 1
    while t:
        if t & 1:
            out = mul(out, x)
        t >>= 1
        x = mul(x, x)
    return out


def rank(cols):
    basis = {}
    for col in cols:
        row = list(col)
        for i in range(len(row)):
            if not row[i]:
                continue
            if i not in basis:
                inv = power(row[i], 510)
                basis[i] = [mul(inv, x) for x in row]
                break
            row = [a ^ mul(row[i], b) for a, b in zip(row, basis[i])]
    return len(basis)


def column(a, z, size):
    return [mul(power(a, i), power(z, 8**(i % 3))) for i in range(size)]


def field():
    require(all(power(a, 511) == 1 for a in range(1, 512)), "field inverses")
    base = [a for a in range(512) if power(a, 8) == a]
    require(len(base) == 8 and 2 not in base, "base field")
    require(len({power(a, 3) for a in base}) == 8, "distinct cubes")
    return base


def rank_cases(base, duplicate=False):
    reps = base[1:5]
    if duplicate:
        reps[1] = reps[0]
    locs = ((), (1,), (2,), (3,), (1, 2))
    tested = 0
    for pattern in product(locs, repeat=4):
        size = sum(map(len, pattern))
        if not size:
            continue
        cols = [column(a, z, size) for a, block in zip(reps, pattern) for z in block]
        require(rank(cols) == size, "linearized column rank")
        tested += 1
    return tested


def decode(base, shift=3):
    # Two error representatives with independent coefficient rows and
    # one possible perturbation. Recover support solely by shifted-span tests.
    a, b, x, other = base[1:5]
    height, width, view = 15, 2, 6
    count = 0
    for i, j, scalar in product((1, 2, 3), (1, 2, 3), (0, 1, 5)):
        rows = [(a, 1, [1, i]), (a, 2, [0, 1]), (b, j, [i, 1])]
        if scalar:
            rows.append((x, 1, [scalar, mul(scalar, power(x, height))]))
        syndrome = [[0]*height for _ in range(width)]
        for rep, z, weights in rows:
            for c, val in enumerate(weights):
                for r, elt in enumerate(column(rep, z, height)):
                    syndrome[c][r] ^= mul(elt, val)
        windows = [col[start:start+view] for start in range(0, 10, shift)
                   for col in syndrome]
        r = rank(windows)
        require(r == len(rows), "shifted support dimension")
        for rep, z in product((a, b, x, other), (1, 2, 3)):
            found = rank(windows + [column(rep, z, view)]) == r
            expect = rep == a or (rep == b and z == j) or (rep == x and scalar != 0 and z == 1)
            require(found == expect, "shifted locator")
        count += 1
    return count


def tags(base, dense=False):
    # Four columns in dimension 3. Count one-record errors and enumerate
    # the conditional law for all triples of fresh active answers.
    cols = [(1, a, mul(a, a)) for a in base[1:5]]
    changes = {tuple(mul(z, x) for x in col) for col in cols for z in base}
    if dense:
        changes.update(product(base, repeat=3))
    require(len(changes) <= 1+len(cols)*len(base), "one-record volume")
    require(len(changes) == 29, "distinct error lines")
    for c1, c2, c3 in combinations(cols, 3):
        dist = Counter(tuple(mul(a, u) ^ mul(b, v) ^ mul(c, w) for u, v, w
                             in zip(c1, c2, c3)) for a, b, c in product(base, repeat=3))
        require(len(dist) == 512 and max(dist.values()) == 1, "fresh answer uniformity")
        for center in product(base, repeat=3):
            hits = sum(dist[tuple(x ^ y for x, y in zip(center, diff))] for diff in changes)
            require(hits == 29, "translated error volume")

def swap_test(bad=False):
    # N is a square so every swap entry is rational.
    for root in (2, 4):
        n = root**2
        S = [[F(i == j) - F(1, n) for j in range(n)] + [F(1, root)]
             for i in range(n)]
        S.append([F(1, root)]*n + [F(0)])
        if bad:
            S[0][0] = F(1)
        square = mm(S, S)
        require(all(x == (i == j) for i, row in enumerate(square)
                    for j, x in enumerate(row)), "swap involution")
        for i in range(n):
            require(S[i][i]**2 >= 1-F(2, n), "record readback")
        for b in range(1, n+1):
            # The restricted rows of S-I are identical, so rank is one.
            rows = [[x-(i == j) for j, x in enumerate(S[i])] for i in range(b)]
            require(all(row == rows[0] for row in rows), "rank-one transition")
            require(sum(x*x for row in rows for x in row) == F(2*b, n), "transition norm")


def paths():
    # Height-one tree over 4 possible hash labels. Enumerate every
    # collision-free partial table with at most 3 entries. A challenge
    # selects a single bit and requires that bit to be one.
    labels = tuple(range(4))
    leaves = [('leaf', i, b) for i, b in product(range(2), repeat=2)]
    nodes = [('node', a, b) for a, b in product(labels, repeat=2)]
    challenges = [('coin', root) for root in labels]
    keys = leaves + nodes + challenges

    def success(inv):
        for y, key in inv.items():
            if key[0] != 'coin':
                continue
            node = inv.get(key[1])
            if node and node[0] == 'node':
                i = y % 2
                if inv.get(node[i+1]) == ('leaf', i, 1):
                    return True
        return False

    transitions = 0
    from itertools import permutations
    for size in range(4):
        for chosen in combinations(keys, size):
            for outputs in permutations(labels, size):
                inv = dict(zip(outputs, chosen))
                if success(inv):
                    continue
                required = {z for key in chosen if key[0] != 'leaf' for z in key[1:]}
                for key in keys:
                    if key in chosen:
                        continue
                    for y in labels:
                        if y in inv:
                            continue  # a collision, counted separately in the proof
                        inv[y] = key
                        ok = success(inv)
                        del inv[y]
                        if key[0] == 'coin':
                            root = inv.get(key[1])
                            i = y % 2
                            match = bool(root and root[0] == 'node' and
                                         inv.get(root[i+1]) == ('leaf', i, 1))
                            require(ok == match, "punctured root")
                        elif ok:
                            require(y in required, "parent prescription")
                        transitions += ok
    require(transitions > 0, "nonempty path coverage")
    return transitions


def energy_bounds(s, wrong=False):
    # All tests below are rational. For the exponential remainder use
    # exp(x) <= 1/(1-x) at 0 <= x < 1.
    g, eta = F(3, 16), F(1, s**6)
    rho, t = F(1, s**9), F(1, s**10)
    require(F(9, 8)/(1-F(3, 8)) <= 2, "upper moment")
    require(F(9, 2)/(1-3*t) <= 10, "lower moment")
    gap = 3*eta/(4*s)-4*s**3*eta**2/g
    require(gap >= F(1, 2*s**7), "leakage slack")
    require(2*g*s*eta*s/(1-t*g*s) <= 1, "conjugation")
    if wrong:
        rho = F(1, s**7)
    require(7*t*rho+7*t*t-t/(2*s**7) <= -F(1, s**18), "overlap slack")
    # Square twice to remove all roots, B0/m <= sqrt(s^3/m).
    require((16*s**2*(2*s+1))**4 * s**3 * s**4 <= s**100, "forest moment")


def ceildiv(a, b):
    return (a+b-1)//b


def parameters(s, m, short_fold=False):
    require(s >= 1024 and s**100 <= m < 2**s, "scale premises")
    h, d, ell = s**17, s**11, s**3
    if short_fold:
        ell = s
    K = ceildiv((3*s**9+8)*m, 2*s**9)
    k0, ks = K*h, m*s**8//2
    A = 1 << (4*ell*k0*d-1).bit_length()
    tmax, errors = 4*m*ell*ell, m//s**24
    e0 = (m**12-1).bit_length() | 1
    q0 = 1 << e0
    require(m**12 <= q0 < 4*m**12, "field rounding")
    require(4*ell*k0*d <= A <= 16*m*s**31, "segment budget")
    require(A*ell+m*h < q0-1, "representatives")
    require(16*tmax <= m*s**8 and ks*d >= m*ell, "sparse dimensions")
    require(2*errors*s**24 >= m, "audit radius")
    require(A.bit_length()+3*e0+1 <= 50*s, "error entropy")
    require((A*m**4).bit_length()+s**2 < ell, "folded interpolation")
    require(400*(s**2+1) <= ell, "candidate count")
    require(400*(1+3*e0*h*d) <= m**4*ell, "global lists")
    require(50*s*errors + m*ell//8 <= (m*ell//4)*(3*e0), "fresh entropy")
    require(m*ell >= 80, "step probability")
    w = m*s**8//3
    top = k0-3*(w-1)
    require(k0-2*m*s**8+tmax+1 <= top, "extra column")
    require(d*(w-tmax) >= 4*m*h and tmax <= m*h, "rank union bound")
    require(ceildiv(m, s**9)+1 <= F(2*m, s**9), "cutoff crossing")
    require(K+F(2*m, s**9) <= F(3*m, 2)+F(7*m, s**9), "ceiling")
    require(K+F(m, s**9) <= 2*m, "rank capacity")
    # Natural logs bounded by log2. Never construct the exponential lists.
    list_bits = 50*s*errors+3*(ell.bit_length()+ell*e0)
    cost = 2+2*s*s+list_bits+errors*(4*m+1).bit_length()
    require(cost*s**18 < m, "final entropy slack")
    # W bit length including both sets of claimed addresses and answers.
    bits = (k0+ks)*d*3*e0 + A*(ell+1)*3*e0 + 4*m*(h*d*3*e0+1)
    require(m <= bits <= m*s**37, "wire count")


def parameters_suite():
    # Rational monotone envelopes at the largest possible inverse scale.
    u = F(1, 1024)
    require(400*(u+u**3) <= 1, "all scales list margin")
    require(4*u**2 <= F(1, 16) and F(1, 3)-5*u**2 >= 4*u**2, "all scales rank")
    require(52*u**5 + 50*u**78 < 1, "all scales overlap loss")
    for s in (1024, 1051, 2048, 4096):
        energy_bounds(s)
        for m in (s**100, s**100+1, 2**s-3):
            parameters(s, m)


def negative(label, name, call):
    try:
        call()
    except CheckFailure as exc:
        if str(exc) != name:
            raise
        print("EXPECTED FAIL | " + label + " | " + name)
        return
    raise CheckFailure("negative control passed: " + label)


def main():
    print("PC-13357 | exact finite checks")
    trine()
    print("PASS | 16 masks, trine compression, estimators, single-bit rank changes")
    print("PASS | isolated support contractions =", singleton())
    covariance()
    print("PASS | Fourier covariance, 256 tables, 4096 matrix entries")
    phase_law()
    print("PASS | scalar phase mixture, 64 weighted tables")
    base = field()
    print("PASS | GF(512) column patterns =", rank_cases(base))
    print("PASS | perturbed syndrome recoveries =", decode(base))
    tags(base)
    print("PASS | GF(8) scalar redundancy, 4 fresh triples, 512 centers each")
    swap_test()
    print("PASS | recording swap and restricted norms, 4 and 16 labels")
    print("PASS | newly successful collision-free path transitions =", paths())
    parameters_suite()
    print("PASS | analytic margins, 4 scales, 12 parameter cases")
    controls = [
        ("replace the sum address", "compressed rank", lambda: trine(bad_rank=True)),
        ("reverse one X sign", "X readout", lambda: trine(bad_readout=True)),
        ("reuse the repeated address domain", "Fourier covariance", lambda: covariance(True)),
        ("use p instead of 2p-p^2", "sparse phase law", lambda: phase_law(True)),
        ("repeat a representative", "linearized column rank", lambda: rank_cases(base, True)),
        ("shift by two", "shifted support dimension", lambda: decode(base, 2)),
        ("allow a full-vector change", "one-record volume", lambda: tags(base, True)),
        ("omit swap diagonal correction", "swap involution", lambda: swap_test(True)),
        ("increase cutoff slack", "overlap slack", lambda: energy_bounds(1024, True)),
        ("underfold segments", "folded interpolation", lambda: parameters(1024, 1024**100, True)),
    ]
    for test in controls:
        negative(*test)
    print("PASS |", len(controls), "negative controls rejected for intended reasons")
    print("Scope | finite identities and bounds only. The general argument is in proof.md.")


if __name__ == "__main__":
    main()
