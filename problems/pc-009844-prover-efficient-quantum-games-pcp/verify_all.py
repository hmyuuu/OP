#!/usr/bin/env python3
"""Finite exact checks accompanying PC-9844. Standard library, no I/O except stdout."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, prod


def require(condition, name):
    if not condition:
        raise AssertionError(name)


def passes(name):
    print("PASS", name)


rejected = []


def negative(label, target, check):
    try:
        check()
    except AssertionError as err:
        if str(err) != target:
            raise
        rejected.append(label)
        print("REJECT", label)
    else:
        raise AssertionError("negative control survived: " + label)


def dot(a, b):
    return (a & b).bit_count() & 1


def sign(b):
    return 1 - 2 * (b & 1)


def span(rows):
    result = {0}
    for g in rows:
        result |= {x ^ g for x in result}
    return result


def basis(rows):
    piv = {}
    for x in rows:
        while x:
            i = x.bit_length() - 1
            if i not in piv:
                piv[i] = x
                break
            x ^= piv[i]
    return tuple(piv.values())


def dim(V):
    n = len(V)
    require(n > 0 and not n & (n - 1), "linear size")
    return n.bit_length() - 1


def symp(v, w, n):
    return dot(v >> n, w) ^ dot(v, w >> n)


def cleaning(corrupt=False):
    # Three [[4,2,2]] blocks. Qubit i of each block goes to player i.
    # Coordinate order per block is X1=1100, X2=1010, Z1=0101, Z2=0011
    # with the first position stored as least significant bit.
    stabs = []
    lx, lz = [], []
    for offset in (0, 4, 8):
        stabs += [15 << offset, 15 << (12 + offset)]
        lx.extend(p << offset for p in (3, 5))
        lz.extend(p << (offset + 12) for p in (10, 12))
    if corrupt:
        lz[0] = lz[1]
    # Change the logical frame using CNOTs across blocks, H, and S.
    for i, j in [(0, 2), (3, 5), (2, 4), (1, 5), (4, 3)]:
        lx[i] ^= lx[j]
        lz[j] ^= lz[i]
    lx[2], lz[2] = lz[2], lx[2]
    lx[1] ^= lz[1]
    logical = lx + lz
    require(all(symp(a, b, 12) == symp(1 << i, 1 << j, 6)
                for i, a in enumerate(logical) for j, b in enumerate(logical)),
            "canonical logical pairs")
    require(all(not symp(a, b, 12) for a in stabs for b in stabs + logical),
            "stabilizer commutation")
    L = [set() for _ in range(16)]
    K = span(stabs)
    for v in range(4096):
        p = 0
        for i, op in enumerate(logical):
            if v >> i & 1:
                p ^= op
        for k in K:
            phys = p ^ k
            used = (phys | (phys >> 12)) & 4095
            L[(used | (used >> 4) | (used >> 8)) & 15].add(v)
    for mask in range(16):
        for sub in range(mask):
            if sub & mask == sub:
                L[mask] |= L[sub]
        require(span(basis(L[mask])) == L[mask], "logical image")
    for i in range(4):
        require(L[1 << i] == {0}, "erasure")
    for i in range(16):
        generators = basis(L[i])
        orth = {x for x in range(4096)
                if all(not symp(y, x, 6) for y in generators)}
        require(orth == L[15 ^ i], "complementarity")
    chosen = 0
    for S in range(1, 16):
        if dim(L[S]) == 0 or any(dim(L[t]) for t in range(S) if t & S == t):
            continue
        A = S & -S
        masks = (15 ^ A, 15 ^ (S ^ A), S)
        U = [[{(v >> j) & 63 for v in L[tab]} for tab in masks] for j in (0, 6)]
        best = max(U, key=lambda row: len(row[2]))
        require(len(best[0]) == len(best[1]) == 64 and
                2 * dim(best[2]) >= dim(L[S]), "three shift spaces")
        chosen += 1
    require(chosen == 6, "minimal sets")


def determinant(a, b, c):
    return sum(((a >> i) & (b >> j) & (c >> k) & 1)
               for i, j, k in product(range(3), repeat=3)
               if len({i, j, k}) == 3) & 1


def cubes(omit=False):
    counts = [0] * 8
    for a, b, c in product(range(8), repeat=3):
        d = determinant(a, b, c)
        for start in range(8):
            got = 0
            for corner in range(7 if omit else 8):
                x = start ^ (a if corner & 1 else 0) ^ (b if corner & 2 else 0)
                x ^= c if corner & 4 else 0
                got ^= int(x == 7)
            require(got == d, "third derivative")
        counts[c] += sign(d)
        if d:
            for i, j, k in product(range(2), repeat=3):
                word = 7 ^ (a if not i else 0) ^ (b if not j else 0) ^ (c if not k else 0)
                require((word == 7) == (i * j * k == 1), "intersection map")
    require(counts == [64] + [16] * 7 and F(sum(counts), 512) == F(11, 32),
            "bilinear character sum")
    require(F(5, 8)**2 < F(1, 2) and F(1, 12)-F(1, 32) >= F(1, 20),
            "rank exponent")
    require(F(1, 12) - 2*F(1, 64) >= F(1, 20) and
            F(1, 128)+F(2, 128**2) <= F(1, 64), "rank slack")


def rref_spaces(n):
    # Each pivot row may have any entries to its right in the non-pivot columns.
    for d in range(n + 1):
        for piv in combinations(range(n), d):
            places = [(i, j) for i, p in enumerate(piv)
                      for j in range(p+1, n) if j not in piv]
            for v in range(1 << len(places)):
                rows = [1 << j for j in piv]
                for h, (i, j) in enumerate(places):
                    if v >> h & 1:
                        rows[i] |= 1 << j
                yield span(rows)


def selection(U, blocks, skip_kernel=False):
    start_dim = dim(U)
    sizes = []
    for r in (3, 2, 1):
        start = U
        mask = 0
        count = 0
        for j in range(blocks):
            block = 7 << (3*j)
            if dim({x & block for x in U}) == r:
                mask |= block
                count += 1
                if not skip_kernel:
                    U = {x for x in U if x & block == 0}
        require(dim({x & mask for x in start}) == count*r, "block product")
        sizes.append(count)
    require(U == {0} and 6 * max(sizes) >= start_dim, "stage yield")


def blocks():
    count = 0
    for U in rref_spaces(6):
        selection(U, 2)
        count += 1
    require(count == 2825, "RREF enumeration")
    selection(span([1, 2, 4, 9, 18, 36, 64, 128, 512]), 4)


def code(bad_partition=False):
    D = {sum(dot(a, v) << (a-1) for a in range(1, 8)) for v in range(8)}
    C = (D, {127 ^ d for d in D})
    require({x for x in range(128) if all(dot(x, d) == 0 for d in D)}
            == C[0] | C[1], "CSS duality")
    groups = (7, 24, 96) if bad_partition else (11, 20, 96)
    require(all(not (x & g == x) for x in C[1] for g in groups), "erasable grouping")
    for s in range(2):
        for w in range(128):
            walsh = sum(sign(dot(x, w)) for x in C[s])
            wanted = sum(8*sign(s*t) for t in range(2) if w in C[t])
            require(walsh == wanted, "transversal H")
        for x in C[s]:
            require(dot(x, 127) == s, "decode parity")
            for t in range(2):
                for y in C[t]:
                    require(dot(x, y) == s*t, "decode product")
            for i in range(7):
                choices = [c for c in D if c >> i & 1]
                require(len(choices) == 4 and
                        all(c.bit_count() == 4 and dot(x, c) == 0 for c in choices),
                        "three mirrors")


def multiply(a, b):
    # GF(16), x^4 + x + 1.
    y = 0
    while b:
        if b & 1:
            y ^= a
        a <<= 1
        if a & 16:
            a ^= 19
        b >>= 1
    return y


def bias(no_multiplier=False):
    require(all({multiply(a, b) for b in range(16)} == set(range(16))
                for a in range(1, 16)), "field")
    output = []
    for a, b in product(range(16), repeat=2):
        row = 0
        cur = 1 if no_multiplier else b
        for j in range(4):
            row |= (cur & 1) << j
            cur = multiply(a, cur)
        output.append(row)
    for e in range(1, 16):
        mean = F(sum(sign(dot(e, y)) for y in output), len(output))
        require(abs(mean) <= F(3, 16), "character bias")
        require(((1+mean)/2)**3 <= F(125, 512) < F(1, 3), "hash test")


def times(a, b):
    # Real signed Pauli, in the order (-1)^s X^x Z^z.
    x, z, s = a
    u, v, t = b
    return x ^ u, z ^ v, s ^ t ^ dot(z, u)


def square(minus=True):
    for a, b in product(range(8), repeat=2):
        if not dot(a, b):
            continue
        p, q, r, s = (0, 8, 0), (0, a, 0), (b, 0, 0), (8, 0, 0)
        g, h = times(p, r), times(q, s)
        grid = [(p, q, times(p, q)), (r, s, times(r, s)), (g, h, times(g, h))]
        for number, line in enumerate(grid + list(zip(*grid))):
            require(all(times(x, y) == times(y, x) for x in line for y in line),
                    "commuting line")
            require(times(times(*line[:2]), line[2]) == (0, 0, int(minus and number == 5)),
                    "square sign")
        def lift(mask):
            low = mask & 7
            return (low | (low << 3) | (low << 6) | ((mask & 8) << 6))
        def mirror(op):
            x, z, t = op
            return lift(x), lift(z), t ^ dot(x, z)
        for line in grid:
            for op in line:
                require(times(mirror(op), mirror(op)) == (0, 0, 0), "Hermitian mirror")
                for line2 in grid:
                    for other in line2:
                        require(mirror(times(op, other)) == times(mirror(other), mirror(op)),
                                "reverse mirror order")


def parseval(wrong=False):
    # Two-qubit full Z and a nonideal full X measurement in the H tensor I basis.
    # Compare the norm errors before and after the two Fourier transforms.
    # Use an unnormalized vector with integer coordinates.
    w = [F(x) for x in (2, -3, 5, 7)]
    def proj(y, v):
        out = [F(0)]*4
        i = y & 1
        s = sign(y >> 1)
        out[i] = (v[i]+s*v[i+2])/2
        out[i+2] = s*out[i]
        return out
    def obs(b, v):
        return [sum(sign(dot(b, y))*proj(y, v)[i] for y in range(4)) for i in range(4)]
    def z(a, v):
        return [sign(dot(a, i))*v[i] for i in range(4)]
    def V(v):
        return [item for i in range(4)
                for item in obs(i, [v[j] if j == i else F(0) for j in range(4)])]
    def error(v, w, s=1):
        return sum((i-s*j)**2 for i, j in zip(v, w))
    def ideal(b, v):
        return [v[i ^ (b << 2)] for i in range(16)]
    def proj_ideal(y, v):
        return [sum(sign(dot(b, y))*ideal(b, v)[i] for b in range(4))/4
                for i in range(16)]
    braiding = sum(error(z(a, obs(b, w)), obs(b, z(a, w)),
                         1 if wrong and a == b == 1 else sign(dot(a, b)))
                   for a, b in product(range(4), repeat=2))/16
    mask = sum(error(V(obs(b, w)), ideal(b, V(w))) for b in range(4))/4
    outcomes = sum(error(V(proj(y, w)), proj_ideal(y, V(w))) for y in range(4))
    require(0 < braiding == mask == outcomes, "two Parseval identities")


def constants(gap=F(1, 10**12)):
    require(4*42 <= 13**2 and 56**2*378 <= (1200-52)**2, "relation constant")
    for a, b in ((1200, 1800), (1800, 3000)):
        require(2*(a+13)**2 <= (b-13)**2, "bias extension")
    require(1-3*gap > F(9, 16) and
            (1-3*gap-F(9, 16))**2 > 21000**2*gap, "soundness gap")
    # Include the fair-coin implementation of the finite verifier distribution.
    alpha = F(3*7*2*18, 1024)
    exponent = 2*10**12*gap*alpha
    require(1+exponent+exponent**2/2 > 3 and 1+3+F(9, 2) > 8 and F(9, 16)**2 < F(1, 3),
            "two amplifications")
    require(alpha == F(756, 1024) and (1-alpha/6)**10 < F(1, 3) and 10 <= 2*10**12,
            "threshold preservation")

def couplings(size, ones_a, ones_b):
    for both in range(max(0, ones_a+ones_b-size), min(ones_a, ones_b)+1):
        # Entries 00,01,10,11 and hypergeometric probability.
        yield ((size-ones_a-ones_b+both, ones_b-both, ones_a-both, both),
               F(comb(ones_a, both)*comb(size-ones_a, ones_b-both), comb(size, ones_b)))


def projections(m):
    qlaw = defaultdict(F)
    for h, g in product(range(2), repeat=2):
        factors = []
        for x, y in product(range(2), repeat=2):
            base = 0 if x*y else m
            size = m+1 if x*y else 2*m+1
            factors.append(tuple(couplings(size, base+int(x^y^1 == h),
                                           base+int(x^y^1 == g))))
        for choices in product(*factors):
            hist = tuple(z for pair, _ in choices for z in pair)
            qlaw[hist] += prod(p for _, p in choices)/4
    require(sum(qlaw.values()) == 1, "first law")
    # Independently count each four-row orbit using the two triple probabilities.
    L = 7*m + 4
    for hist, probability in qlaw.items():
        n0 = tuple(hist[i]+hist[i+1] for i in range(0, 16, 2))
        n1 = tuple(hist[4*i+j]+hist[4*i+j+2] for i in range(4) for j in range(2))
        d = tuple(sum(hist[i:i+4]) for i in range(0, 16, 4))
        def inverse_orbit(counts):
            return F(prod(factorial(c) for c in counts), factorial(L))
        direct = inverse_orbit(n0)*inverse_orbit(n1)/(4*inverse_orbit(d)*inverse_orbit(hist))
        require(probability == direct, "four-row orbit mass")
    return qlaw


def marginal(h):
    return tuple(h[8*x+i]+h[8*x+4+i] for x in range(2) for i in range(4))


def resample(qlaw):
    fibers = defaultdict(list)
    for hist, prob in qlaw.items():
        fibers[marginal(hist)].append((hist, prob))
    for sizes, rows in fibers.items():
        weight = sum(p for _, p in rows)
        for (first, p), (second, q) in product(rows, repeat=2):
            terms = [tuple(couplings(size, first[8*(i//4)+4+i%4],
                                     second[8*(i//4)+4+i%4]))
                     for i, size in enumerate(sizes)]
            for draws in product(*terms):
                # Bit ordering for H is x,y0,y1,z0,z1.
                hist = tuple(draws[4*x+cd][0][be] for x in range(2)
                             for be in range(4) for cd in range(4))
                yield hist, p*q*prod(prob for _, prob in draws)/weight


def triples(H):
    return tuple(tuple(sum(H[w] for w in range(32)
                           if ((w >> 4)*4 + ((w >> (3-i)) & 1)*2
                               + ((w >> (1-j)) & 1)) == cell)
                       for cell in range(8))
                 for i, j in product(range(2), repeat=2))


# Sources 00000,10010,11000,01010. Destinations flip x.
SOURCES = (0, 18, 24, 10)


def moved(H, sources=SOURCES):
    K = list(H)
    for a in sources:
        K[a] -= 1
        K[a ^ 16] += 1
    return tuple(K)


def switch_test(H, sources=SOURCES):
    K = moved(H, sources)
    A, B = triples(H), triples(K)
    require(B[1:] == A[1:] and B[0][7] == A[0][7]+1 and
            all(B[0][j]-A[0][j] == -sign(j.bit_count()) for j in range(8)),
            "switch marginals")


def mass_ratio(H, m, wrong=False):
    return F(prod(H[i] for i in SOURCES),
             (m if wrong else m+1)*prod(H[i ^ 16]+1 for i in SOURCES))


def check_pair(H, m, law, wrong=False):
    require(law[moved(H)] == law[H]*mass_ratio(H, m, wrong), "switch mass")


def enumerate_switches(m):
    law = dict(resample(projections(m)))
    require(sum(law.values()) == 1, "resampling law")
    visible = defaultdict(F)
    pairs = 0
    witness = None
    for H, prob in law.items():
        require(sum(H) == 7*m+4, "histogram size")
        require(all(n >= 0 for n in H) and prob > 0, "valid resampling")
        tabs = triples(H)
        for tab in tabs:
            require(tab[7] in (0, 1) and
                    all(tab[j] == m*int(j != 7) + int(j.bit_count() % 2 == tab[7])
                        for j in range(8)), "permutation table")
        v = tuple(x+y for x, y in zip(H[:16], H[16:]))
        visible[v] += prob*sign(sum(tab[7] for tab in tabs))
        if all(H[a] for a in SOURCES) and tabs[0][7] == 0:
            switch_test(H)
            check_pair(H, m, law)
            pairs += 1
            witness = H
    # Exchangeability makes signs of the residuals identical within each visible type.
    eta = sum(map(abs, visible.values()))
    require(0 <= eta < 1, "finite cancellation")
    if m == 1:
        require((len(law), pairs, eta) == (724, 0, F(2911, 4860)), "small table")
    if m == 2:
        require(witness is not None and pairs == 396, "nonempty switches")
    print("PASS m=%d histograms=%d switches=%d eta=%s" % (m, len(law), pairs, eta))
    return witness, law


def nominal():
    def j(x, b, c, d):
        return F(1, 2) if x*b == 0 else F(c == d == 0)
    def ell(i):
        x, b, e, c, d = [(i >> t) & 1 for t in (4, 3, 2, 1, 0)]
        return j(x, b, c, d)*j(x, e, c, d)/(j(x, 0, c, d)+j(x, 1, c, d))
    source = [ell(i) for i in SOURCES]
    dest = [ell(i ^ 16) for i in SOURCES]
    require(source == [F(1, 4), F(1, 2), F(1, 3), F(1, 4)] and
            dest == [F(1, 6), F(1, 4), F(1, 4), 0] and
            prod(source) == prod(dest[:-1]), "nominal cancellation")


def large_table(exponent=512):
    require(exponent % 4 == 0, "integer fourth root")
    m = 1 << exponent
    fourth = 1 << (exponent // 4)
    u = fourth**3
    bad = F((96+256)*m, u*u)+F(1, m+1)+F(4, m)
    require(m >= 2**40 and F(m, 2)-4*u >= F(m, 4) and
            bad <= F(512, fourth**2), "concentration")
    theta = F(72, fourth)
    require((10*u+2)*6 <= theta*m and theta < 1, "relative variation")
    lo = F(m, m+1)*(1-theta)**4/(1+theta)**3
    hi = F(m, m+1)*(1+theta)**4/(1-theta)**3
    eta = max(1-lo, hi-1)+F(512, fourth**2)
    require(eta <= F(1, 2**80), "signed residual")
    require((2**14*2)**4*eta <= F(1, 2**20), "directional decay")
    require(F(32, 31*8) < F(1, 4), "geometric sum")


def directional():
    # Finite check of the signed two-group expansion including both orientations.
    for a, b, c, d in product(range(3), repeat=4):
        lhs = F(a*d-b*c, 2)
        rhs = F(a-b, 2)*c + a*F(d-c, 2)
        require(lhs == rhs, "signed tensor expansion")
    n = 5
    for mask in range(1 << n):
        # Fourier characters of degree < 3 have zero normalized third derivative.
        if mask.bit_count() < 3:
            for parts in ((3, 12, 16), (1, 2, 4), (9, 6, 16)):
                total = 0
                for i in range(8):
                    w = 0
                    for j, part in enumerate(parts):
                        if i >> j & 1:
                            w ^= part
                    total += sign(i.bit_count()+dot(w, mask))
                require(total == 0, "disjoint directions")


def main():
    print("PC-9844 | exact finite verification")
    cleaning()
    passes("joint Clifford frame, 16 erasure sets, 6 minimal coalitions")
    cubes()
    passes("4096 third differences and all ordered invertible triple maps")
    blocks()
    passes("2825 binary subspaces on two triples and a four-block example")
    code()
    passes("seven-qubit CSS, dual bases, erasures, mirrors, quadratic decoding")
    bias()
    passes("GF(16) exhaustive masks and 125/512 one-sided bound")
    square()
    passes("Pauli square and tensor mirror reversal")
    parseval()
    passes("nonideal four-outcome measurement, two Parseval identities")
    constants()
    passes("relation, extraction, soundness and amplification constants")
    nominal()
    passes("five-row nominal cell counts and switching cancellation")
    enumerate_switches(1)
    H, law = enumerate_switches(2)
    large_table()
    passes("m=2^512 concentration and signed residual <= 2^-80")
    directional()
    passes("directional normalization and signed measure decomposition")
    negative("broken logical frame", "canonical logical pairs", lambda: cleaning(True))
    negative("omit cube corner", "third derivative", lambda: cubes(True))
    negative("skip kernel restriction", "block product",
             lambda: selection({0, 9}, 2, True))
    negative("give a player a logical line", "erasable grouping", lambda: code(True))
    negative("drop field multiplier", "character bias", lambda: bias(True))
    negative("positive final column", "square sign", lambda: square(False))
    negative("flip one braiding sign", "two Parseval identities", lambda: parseval(True))
    negative("inflated rejection gap", "soundness gap", lambda: constants(F(1, 10**6)))
    negative("wrong switching cell", "switch marginals",
             lambda: switch_test(H, (0, 18, 24, 11)))
    negative("replace m+1 by m", "switch mass", lambda: check_pair(H, 2, law, True))
    negative("insufficient table size", "signed residual", lambda: large_table(80))
    require(len(rejected) == 11, "control count")
    print("OK | 11/11 negative controls rejected")


if __name__ == "__main__":
    main()
