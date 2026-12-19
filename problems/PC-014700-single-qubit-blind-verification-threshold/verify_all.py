#!/usr/bin/env python3
"""Exact finite checks for PC-14700. No external packages or inputs."""
from fractions import Fraction as Fr
from itertools import combinations, product
from math import comb

if not __debug__:
    raise RuntimeError("Please run without -O or -OO")


def check(test, explanation):
    if not test:
        raise ValueError(explanation)


def negative(label, fn):
    try:
        fn()
    except ValueError as exc:
        print("EXPECTED FAIL |", label, "|", exc)
    else:
        raise RuntimeError("negative control passed: " + label)


def pc(x):
    return x.bit_count() if hasattr(int, "bit_count") else bin(x).count("1")


def monomial(m, subset):
    return sum(1 << x for x in range(1 << m) if x & subset == subset)


def rank(vectors):
    pivots = {}
    for v in vectors:
        while v:
            p = v.bit_length()
            if p not in pivots:
                pivots[p] = v
                break
            v ^= pivots[p]
    return len(pivots)


def check_code():
    full = [monomial(10, i) for i in range(1024)]
    q = [full[i] for i in range(1, 1024) if pc(i) <= 2]
    ones = full[0] ^ 1
    dual = [full[i] for i in range(1024) if pc(i) <= 7]
    check(rank(q) == 55 and rank(q + [ones]) == 56 and rank(dual) == 968,
          "RM dimensions")
    check(all(pc(a & b) % 2 == 0 for a in q + [full[0]] for b in dual),
          "full duality")
    check(all(pc(a & b) % 2 == 0 for a in q for b in q + [ones])
          and pc(ones) % 2, "transversal CZ")
    columns = [sum(((row >> i) & 1) << j for j, row in enumerate(q))
               for i in range(1, 1024)]
    syndromes = set(columns + [0])
    syndromes.update(a ^ b for a, b in combinations(columns, 2))
    check(len(syndromes) == 1024 + comb(1023, 2), "low-weight collisions")
    seven = sum(1 << x for x in range(1, 8))
    check(pc(seven) == 7 and all(pc(seven & a) % 2 == 0 for a in q),
          "weight-seven witness")
    print("PASS | code dimensions 55, 56, 968 | weight 0-2 X-readout syndromes",
          len(syndromes), "| logical Z weight 7")


def masks(m):
    # All Boolean quadratics are in the integer span of these rows.
    # Use unreduced powers of 2. Terms with factor 8 vanish for both tests.
    return [(i, max(0, (pc(i) + 1) // 2 - 1)) for i in range(1 << m)
            if pc(i) <= 6]


def divisibility(m):
    generators = masks(m)
    for i, s in generators:
        check(2 * s + m - pc(i) >= 4, "diagonal square modulo 16")
        for j, t in generators:
            check(s + t + m - pc(i | j) >= 3, "cross product modulo 8")
    return len(generators)


def check_masks():
    count = divisibility(9)
    check([a for a in range(8) if a*a % 16 == 1] == [1, 7], "two signs")
    # A coordinate hyperplane suffices for every possible exposed site.
    for j in range(1, 1024):
        axis = j & -j
        H = [x for x in range(1, 1024) if not (x & axis)]
        check(j not in H and -len(H) % 8 == 1, "hyperplane translate")
    # XOR coefficients cut out exactly the claimed moment constraints.
    for s in range(1, 11):
        d = (s + 1) // 2
        allowed = [x for x in range(8) if (x << (d - 1)) % 8 == 0]
        step = 1 << max(0, 4 - d)
        check(allowed == list(range(0, 8, step)), "moment lattice")
    print("PASS | H dimension 9 | square and mixed certificate:",
          count, "generators,", count**2, "ordered pairs | 1023 erasures")
    negative("dimension 8", lambda: divisibility(8))
    bent = 0
    for i in range(0, 8, 2):
        bent ^= monomial(8, 3 << i)
    check(pc(bent) == 120 and pc(bent) % 16 != 0, "dimension 8 witness")
    print("PASS | explicit 8-variable quadratic witness weight", pc(bent))


def transform(data, inverse=False, upward=True):
    v = list(data)
    for i in range(len(v).bit_length() - 1):
        bit = 1 << i
        for x in range(len(v)):
            if bool(x & bit) != upward:
                v[x] = (v[x] + (-1 if inverse else 1) * v[x ^ bit]) % 8
    return v


def moment_step(x):
    return 1 << max(0, 3 - (pc(x) - 1) // 2)


def sample(a, seed):
    # Deterministic test vectors, not cryptographic randomness.
    u = [0] + [((x * seed + (x ^ seed).bit_length()) * moment_step(x)) % 8
               for x in range(1, 1023)]
    u.append((sum(v if pc(x) % 2 else -v for x, v in enumerate(u)) - a) % 8)
    u[0] = a
    t = transform(u, inverse=True)
    check(t[0] == 0 and transform(t) == u, "moment inversion")
    return t


def phase(t, bits):
    return sum(v for i, v in enumerate(t) if bits >> i & 1) % 8


def check_phases():
    words = [monomial(10, x) for x in range(1, 1024) if pc(x) <= 2]
    for seed in range(8):
        words.append(0)
        for i in range(55):
            if (seed * i + i*i + seed**3) % 7 < 4:
                words[-1] ^= words[i]
    allbits = (1 << 1024) - 1
    rows = [0, allbits] + words[-4:] + [allbits ^ x for x in words[-4:]]
    tests = 0
    for a in range(8):
        t = sample(a, 11 * a + 19)
        check(sum(t) % 8 == a and all(phase(t, q) == 0 for q in words),
              "code rotation")
    for j in [0, 1, 42, 1023]:  # j=0 for no removal
        axis = j & -j if j else 1
        H = allbits ^ monomial(10, axis) ^ 1
        t0 = sample(0, j + 5)
        for u in rows:
            signs = set()
            for q in [0] + words[-4:]:
                w = allbits ^ q
                # f=(2u-1)w. Check span directly by integer ANF inversion.
                f = [(2 * (u >> x & 1) - 1) * (w >> x & 1)
                     for x in range(1024)]
                co = transform(f, inverse=True, upward=False)
                check(all(co[x] % (8 // moment_step(x)) == 0
                          for x in range(1, 1024)), "row-span member")
                s = -sum(f[x] for x in range(1, 1024) if H >> x & 1) % 8
                check(s == f[0] % 8 and s in (1, 7), "row orientation")
                signs.add(s)
                # Remove f_j, preserving the leaked coordinate under translation.
                f[j] = 0
                f[0] = 0
                base = sum(b*v for b, v in zip(t0, f))
                for a in range(8):
                    t = [(v - a * (H >> x & 1)) % 8 for x, v in enumerate(t0)]
                    check(t[j] == t0[j] and sum(t) % 8 == a, "exposure")
                    check((sum(b*v for b, v in zip(t, f)) - base - s*a) % 8 == 0,
                          "conditional phase law")
                    tests += 1
            check(len(signs) == 1, "inconsistent signs within row")
    print("PASS | full-size angle sampler | conditional phase examples", tests)

    def bad_sampler():
        # t=-a on all sites acts correctly in code space, but fully leaks.
        vals = []
        for a in range(8):
            t = [0] + [-a % 8] * 1023
            if sum(t) % 8 != a or any(phase(t, q) != 0 for q in words):
                raise RuntimeError("invalid transversal control")
            vals.append(t[42])
        check(len(set(vals)) == 1, "one exposed coordinate reveals the angle")

    negative("constant transversal setting", bad_sampler)


# Z[omega], using omega**4 = -1. Overall scalar factors are omitted.
def z(a):
    return tuple((-1 if a % 8 > 3 else 1) if i == a % 4 else 0 for i in range(4))


def plus(*args):
    return tuple(map(sum, zip(*args)))


def mul(x, y):
    v = [0]*4
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            v[(i+j) % 4] += a*b*(1 if i+j < 4 else -1)
    return tuple(v)


def proportional(x, y):
    k = next(i for i, v in enumerate(y) if any(v))
    return any(x[k]) and all(mul(a, y[k]) == mul(b, x[k]) for a, b in zip(x, y))


def check_gates():
    H = [z(4*i*j) for i in (0, 1) for j in (0, 1)]
    identity = [z(0), (0,)*4, (0,)*4, z(0)]
    for u, expected in [(2, H), (0, identity)]:
        # Four unnormalized H R steps.
        mat = [plus(*(z(u*(j+k+l) + 4*(j*k+k*l+l*m+m*i))
                      for k, l, m in product(range(2), repeat=3)))
               for i, j in product(range(2), repeat=2)]
        check(proportional(mat, expected), "padded wire slot")
    for a, b in product(range(8), range(2)):
        out = [z(4*i*j + (4*b-a)*j) for i, j in product(range(2), repeat=2)]
        target = [z(4*(i ^ b)*j-a*j) for i, j in product(range(2), repeat=2)]
        check(out == target, "one-bit teleportation")
    for l, b in product(range(2), repeat=2):
        for use in range(2):
            # Sum over bridge bit p and leaf bit q.
            leaf_a = 2*use
            shift = 2-4*l
            bridge_a = (2+shift)*use
            mat = [plus(*(z(4*(p*(i+j+q)+q*l+p*b)-leaf_a*q-bridge_a*p)
                          for p, q in product(range(2), repeat=2)))
                   for i, j in product(range(2), repeat=2)]
            expected = [z(4*i*j+(2-4*b)*(i+j) if use else 4*l*(i+j))
                        for i, j in product(range(2), repeat=2)]
            check(proportional(mat, expected), "bridge on/off")
    print("PASS | exact cyclotomic padded H/I, teleportation and CZ bridge branches")


def check_one_graph(n, edges):
    adj = [0]*n
    for i, j in edges:
        adj[i] |= 1 << j
        adj[j] |= 1 << i
    if any(pc(x) > 3 for x in adj):
        return None
    seen = 1
    for _ in range(n):
        for i, a in enumerate(adj):
            if seen >> i & 1:
                seen |= a
    if pc(seen) != n:
        return None
    objs = [(1 << i) | (1 << j) for i, j in edges]
    for i in range(n):
        if pc(adj[i]) % 2 == 0:
            j = len(adj)
            adj[i] |= 1 << j
            adj.extend([(1 << i) | (1 << (j+1)), 1 << j])
            objs.extend([(1 << i) | (3 << j), 1 << j])
    m = len(adj)
    full = (1 << m)-1
    odd = sum((pc(a) % 2) << i for i, a in enumerate(adj))
    groups = [[] for _ in range(32)]
    for obj in objs:
        closed = obj
        for i, a in enumerate(adj):
            if obj >> i & 1:
                closed |= a
        check(pc(closed) <= 8, "neighborhood size")
        g = next(g for g in groups if all(closed & b == 0 for b in g))
        g.append(obj)
    check(all(sum(b >> i & 1 for b in objs) <= 3 for i in range(m)),
          "object multiplicity")
    check(rank(objs) == m-1 and all(pc(odd & b) % 2 == 0 for b in objs),
          "exceptional space")
    frequencies = {}
    for g in groups:
        for choice in product(range(2), repeat=len(g)):
            w = full ^ sum(a*c for a, c in zip(g, choice))
            check(all(w >> i & 1 or pc(w & a) % 2 == 0
                      for i, a in enumerate(adj)), "a Z required")
            frequencies[w] = frequencies.get(w, 0) + Fr(1, 32 << len(g))
    check(sum(frequencies.values()) == 1, "test distribution")
    if m > 10:
        return 0
    units = [(w, int(f*64)) for w, f in frequencies.items() if (64*f).denominator == 1]
    for s in range(1 << m):
        if len(units) == len(frequencies):
            reject64 = sum(u for w, u in units if pc(w & s) % 2)
        else:
            reject64 = 64*sum(f for w, f in frequencies.items() if pc(w & s) % 2)
        check(reject64 == 0 if s in (0, odd) else reject64 >= 1, "detection bound")
        # Explicitly compare graph-state phases under complement.
        def parity(x):
            return sum(pc(a & x) for i, a in enumerate(adj) if x >> i & 1)//2 % 2
        check(parity(s ^ full) == (parity(s) ^ parity(full) ^ (pc(odd & s) % 2)),
              "antiunitary action")
    return 1 << m


def check_graphs():
    count = labels = 0
    for n in range(2, 6):
        pairs = list(combinations(range(n), 2))
        for mask in range(1 << len(pairs)):
            result = check_one_graph(n, [e for i, e in enumerate(pairs) if mask >> i & 1])
            if result is not None:
                count += 1
                labels += result
    print("PASS | all connected subcubic labeled graphs of orders 2-5:", count,
          "| explicit labels checked after decoration:", labels)


def check_recovery():
    cases = 0
    for before, after, wrong in product(range(3), repeat=3):
        for t in range(5):
            reports = [before]*t + [wrong] + [after]*(4-t)
            possible = [a for a in set(reports) if reports.count(a) >= 2]
            check(possible and all(any(i != t and a == b for i, b in enumerate(reports))
                                   for a in possible), "no reliable occurrence")
            cases += 1
    # X-component propagation. Any X on the target of the two parity
    # CNOTs stays on the target, which is then discarded. Phase bits cannot
    # generate new X bits in this verification circuit.
    paths = 0
    for w in range(2, 13):
        gates = [(c, w+i-1) for i in range(1, w) for c in (0, i)]
        for t, (c, d) in enumerate(gates):
            for a, b in product(range(2), repeat=2):
                err = (a << c) | (b << d)
                for src, dst in gates[t+1:]:
                    err ^= ((err >> src) & 1) << dst
                check(pc(err & ((1 << w)-1)) <= 1, "cat bit spread")
                paths += 1
        # The no-flag fanout projection has exactly the two claimed strings.
        check([x for x in range(1 << w)
               if all(((x >> i) ^ x) & 1 == 0 for i in range(1, w))]
              == [0, (1 << w)-1], "cat projection")
    print("PASS | five-round report patterns up to relabeling:", cases,
          "| cat verification X-fault paths:", paths)


def check_bounds():
    r = Fr(257, 256)
    def mean(coeff, rejection):
        return (1 - rejection + 1/r + (r-1/r)*coeff)/2
    p, q = mean(Fr(4, 9), 0), mean(2, Fr(1, 64))
    check(max(p, q) <= 1 - Fr(1, 8192), "operator upper bound")
    check(2 * 8191**8192 <= 8192**8192, "round amplification")
    check(Fr(1, 4*81) * 36 == Fr(1, 9), "Chebyshev")
    n = 1023
    T = 1000*n**3
    A = 100*n*T
    K = comb(A, 2)
    check(5*n*(100*n) + 10 < T and n*T < A, "padding")
    p0 = Fr(1, 2*K)  # c*p at stated threshold
    prob = p0
    for h in range(9):
        check(prob == Fr(1, K * (1 << (1 << h))), "witness recursion")
        prob = K * prob**2
    print("PASS | mean-effect upper coefficients", p, q, "| N/lambda = 8192")
    print("PASS | T =", T, "| A =", A, "| c*p_* =", p0)
    print("PASS | sufficient p_* for the two-tick convention (c=3):", p0/3)


if __name__ == "__main__":
    check_code()
    check_masks()
    check_phases()
    check_gates()
    check_graphs()
    check_recovery()
    check_bounds()
    print("All finite checks passed. General proofs are in the accompanying text.")

