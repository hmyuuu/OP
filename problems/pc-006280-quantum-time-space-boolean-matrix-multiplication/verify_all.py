#!/usr/bin/env python3
"""Deterministic finite checks for PC-006280. No network, files, floats or workers.

All examples are regenerated. The operator, slicing and counting arguments for
unbounded dimensions are in proof.md. A failed test always raises, even with -O.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, isqrt
from collections import Counter


class Failure(Exception):
    pass


def check(condition, label):
    if not condition:
        raise Failure(label)


def ceil_sqrt(u):
    return isqrt(u - 1) + 1 if u else 0


def subindices(mask, length):
    return [j for j in range(length) if (mask >> j) & 1]


def union_size(masks, indices):
    bits = 0
    for i in indices:
        bits |= masks[i]
    return bits.bit_count()


def mask_test(masks, m, r, D):
    check(all(0 <= a < 1 << m and a.bit_count() == r for a in masks),
          "mask size")
    minima = []
    for t in range(1, D + 1):
        small = min(union_size(masks, I)
                    for I in combinations(range(len(masks)), t))
        check(8 * small >= r * t, "mask expansion")
        minima.append(small)
    return minima


def forced(masks, m, edges, layer="both"):
    """Variables as an integer bit set in disjoint blocks X_i, Y_j."""
    n = len(masks)
    out = 0
    for i, j in edges:
        if layer != "Y":
            out |= masks[j] << (m * i)
        if layer != "X":
            out |= masks[i] << (m * (n + j))
    return out


def cover_check(masks, m, r, k, edges, layer="both"):
    l = len(edges)
    check(l >= k and len(set(edges)) == l, "distinct reports")
    f = forced(masks, m, edges, layer).bit_count()
    check((32 * f)**2 >= r*r*k*l, "forced union")
    return f


def check_expansion():
    masks = [sum(1 << ((i + j*step) % 12) for j in range(4))
             for step in (1, 2) for i in range(12)]
    minima = mask_test(masks, 12, 4, 3)
    # Verify the pre-simplification union bound by exact binomial counts.
    estimates = 0
    for m in (16, 25, 40, 72, 103, 128):
        for D in range(1, m//4 + 1):
            r = m // D
            n = 2*m + 1
            total = F(0)
            for t in range(1, D+1):
                u = r*t//8
                term = (comb(n, t)*comb(m, u) *
                        F(comb(u, r), comb(m, r))**t)
                check(term <= F(9*r, 4**r)**t, "mask union bound")
                total += term
                estimates += 1
            check(total < 1, "existence")
    # Exhaust all nonempty bipartite subgraphs of a 4 by 4 grid.
    masks = [1, 2, 1, 2]
    mask_test(masks, 2, 1, 2)
    coords = list(product(range(4), repeat=2))
    shapes = 0
    for bits in range(1, 1 << 16):
        E = [ij for pos, ij in enumerate(coords) if bits >> pos & 1]
        l = len(E)
        row, col = Counter(i for i, j in E), Counter(j for i, j in E)
        k = min(l, 4)
        D = ceil_sqrt(k)
        truncated = sum(min(D, x) for x in (*row.values(), *col.values()))
        check((8*truncated)**2 >= 9*k*l, "truncated degrees")
        f = cover_check(masks, 2, 1, k, E)
        check(8*f >= truncated, "degree to forced bits")
        shapes += 1
    print("PASS masks   minima=%s, union terms=%d, output graphs=%d"
          % (minima, estimates, shapes))


def check_distribution():
    # Directly compute AB for all assignments, independent of forced().
    n, m, p = 3, 1, F(1, 32)
    masks = [1]*n
    coords = list(product(range(n), repeat=2))
    moments = F(0)
    distribution = []
    for z in range(1 << (2*n)):
        wt = z.bit_count()
        mass = p**wt * (1-p)**(2*n-wt)
        A = [[(z >> i) & 1, 1, 0] for i in range(n)]
        B = [[1]*n, [(z >> (n+j)) & 1 for j in range(n)], [0]*n]
        counts = [sum(A[i][a]*B[a][j] for a in range(n))
                  for i, j in coords]
        moments += mass * sum(counts)
        ones = sum(1 << t for t, c in enumerate(counts) if c)
        distribution.append((z, mass, ones))
    check(moments == F(n*n, 16), "witness expectation")
    check(sum(prob for z, prob, ones in distribution) == 1, "mass")
    # Best declaration after inspecting one bit, for each forced size.
    best = {}
    for bits in range(1 << len(coords)):
        E = [coords[i] for i in subindices(bits, len(coords))]
        fset = forced(masks, m, E)
        f = fset.bit_count()
        sums = [[F(0), F(0)] for _ in range(2*n)]
        mass = F(0)
        for z, prob, ones in distribution:
            check(bool(bits & ones) == bool(z & fset), "zero equivalence")
            if bits & ones:
                continue
            mass += prob
            for i in range(2*n):
                sums[i][(z >> i) & 1] += prob
        check(mass == (1-p)**f, "exclusion probability")
        for i, pair in enumerate(sums):
            for v in (0, 1):
                key = (i, v, f)
                best[key] = max(best.get(key, 0), pair[v])
    for i in range(2*n):
        for f in range(2*n+1):
            adaptive = sum(max(best.get((i, v, g), 0) for g in range(f, 2*n+1))
                           for v in (0, 1))
            check(adaptive <= (1-p)**max(0, f-1), "adaptive classical leaves")
    print("PASS input   64 assignments x 512 report sets, E[W]=%s, adaptive leaves"
          % moments)


def transpose(a):
    return list(zip(*a))


def mul(a, b):
    return [[sum(u*v for u, v in zip(row, col)) for col in transpose(b)]
            for row in a]


def kron(a, b):
    return [[u*v for u in row for v in line] for row in a for line in b]


def tensor(seq):
    result = [[1]]
    for matrix in seq:
        result = kron(result, matrix)
    return result


def op_checks(wrong=False):
    cases = 0
    for a, b, c in ((3,4,5), (5,12,13), (7,24,25), (9,40,41), (20,21,29)):
        s, t = F(a,c), F(b,c)
        p = s*s
        check(p+t*t == 1, "unit vectors")
        change = [[t, s], [s, -t]]
        z = mul(mul(change, [[1,0],[0,-1]]), change)
        weighted = mul(mul([[1,0],[0,2]], z), [[1,0],[0,F(1,2)]])
        diff = [[weighted[i][j] - z[i][j] for j in range(2)] for i in range(2)]
        check(mul(transpose(diff), diff) == [[4*p*(1-p),0],[0,p*(1-p)]],
              "query norm difference")
        gram = mul(transpose(weighted), weighted)
        x, y = ((1+2*s)**2 - gram[i][i] for i in range(2))
        check(min(x, y) >= 0 and x*y >= gram[0][1]**2, "query contraction bound")
        inverse = mul(mul(change, [[1,0],[0,F(1,2)]]), change)
        K = tensor([inverse]*3)
        K2 = mul(K, transpose(K))
        # Restricted Gram factors as a scalar times the free tensor power.
        for fset in range(8):
            allowed = [i for i in range(8) if not (i & fset)]
            size = fset.bit_count()
            factor = (1 - p*(1 if wrong else F(3,4)))**size
            free = tensor([mul(inverse, inverse)]*(3-size))
            check([[K2[i][j] for j in allowed] for i in allowed] ==
                  [[factor*v for v in row] for row in free], "inverse projector")
            cases += 1
    return cases


def adaptive_probe(fixed_bound=False):
    """One exact Grover iteration on X0,X1,Y0,Y1 in (5) for n=2.

    Address a is measured and a cell avoiding that variable is declared zero.
    Each transcript uses its own projector. Compare the actual success mass
    with the weighted norm, and with the success of any fixed cell.
    """
    reports = [(1, 0), (0, 1), (0, 1), (1, 0)]
    forced_sets = [forced([1, 1], 1, [ij]) for ij in reports]
    check(all(not (mask >> a & 1) for a, mask in enumerate(forced_sets)),
          "address avoidance")
    for a, b, c in ((3, 4, 5), (5, 12, 13), (9, 40, 41)):
        s, t = F(a, c), F(b, c)
        p = s*s
        L = [[1+p, -s*t], [-s*t, 2-p]]
        amplitudes = []
        for z in range(16):
            prior = s**z.bit_count() * t**(4-z.bit_count())
            signs = [1-2*((z >> j) & 1) for j in range(4)]
            amplitudes.append([prior*(F(sum(signs), 2)-v)/2 for v in signs])
        check(sum(v*v for row in amplitudes for v in row) == 1, "joint norm")
        success = sum(v*v for z, row in enumerate(amplitudes)
                      for j, v in enumerate(row) if z & forced_sets[j] == 0)
        weighted = mul(tensor([L]*4), amplitudes)
        norm2 = sum(v*v for row in weighted for v in row)
        check(norm2 <= (1+2*s)**2, "weighted query step")
        check(success <= norm2*(1-3*p/4)**2, "adaptive projection")
        check(success == (1-p)**2*(1+2*p*(1-p)), "adaptive exact mass")
        if fixed_bound:
            check(success <= (1-p)**2, "fixed-report fallacy")
    print("PASS adapt   3 joint quantum states, transcript-dependent zero reports")


def adversary_check():
    d, w = 4, 3
    labels = list(product(range(d+1), repeat=w))
    vector = {x: 2**x.count(0) for x in labels}
    edges = 0
    for x in labels:
        row = []
        perbit = Counter()
        for y in labels:
            if x == y:
                continue
            diff = [j for j in range(w) if x[j] != y[j]]
            if len(diff) == 1:
                j = diff[0]
                if x[j]*y[j] == 0:
                    row.append(y)
                    perbit[j, x[j]+y[j]] += 1
        check(sum(vector[y] for y in row) == w*isqrt(d)*vector[x],
              "star eigenvector")
        check(max(perbit.values()) == 1, "address matching norm")
        edges += len(row)
    print("PASS norms   %d tensor projectors, %d adversary vertices, %d directed edges"
          % (op_checks(), len(labels), edges))


def trial_mean(u, marked, short=False):
    # Per-index amplitudes in units of 1/sqrt(u). No trigonometric rounding.
    J = 1 if short else 1 << ((u.bit_length())//2)
    good, bad, total = F(1), F(1), F(0)
    for _ in range(J):
        check(marked*good**2 + (u-marked)*bad**2 == u, "reflection norm")
        total += marked*good**2/u
        mean = ((u-marked)*bad - marked*good)/u
        good, bad = 2*mean+good, 2*mean-bad
    avg = total/J
    check(avg == 0 if marked == 0 else avg >= F(1,4), "detector success")
    return avg


def detector_checks():
    cases = 0
    for level in range(9):
        u = 1 << level
        for z in range(u+1):
            trial_mean(u, z)
            cases += 1
    check(F(3,4)**4 < F(1,2), "amplification")
    # With x=2n>=4, 2sqrt(2 eta) <= 3*x^-128.
    check(F(1,4**216)+F(3,4**88) < F(1,3), "hybrid budget")
    bounds = 0
    for level in range(15):
        u = 1 << level
        for marks in range(u+1):
            N = max(marks, u//2+1)
            weight = 1 << ((level+1)//2)
            weight += sum(min(1 << j, 2*marks)*(1 << ((level-j+1)//2))
                          for j in range(1, level+1))
            check(weight**2 <= 64**2*N*(1+marks), "tree weight bound")
            bounds += 1
    print("PASS search  %d exact Grover averages, %d tree envelopes" % (cases, bounds))


def check_profile(s, H, h, bad_cut=False):
    # Multiply (1+s/h+2u/H)^2 by h^2 H^2 to avoid division.
    end = R = len(s)
    total = 0
    while end:
        u = end if bad_cut else min(end, H)
        while u < end and s[end-u]*H > h*u:
            u += 1
        start = end - u
        check(s[start]*H <= h*u, "initial width")
        cost = (h*H + s[start]*H + 2*h*u)**2
        total += cost
        if u > 2*H:
            mem = sum(max(1, a) for a in s[start:end])
            check(8*H*mem >= h*u*u, "long segment charge")
            check(cost <= 128*h*H*mem, "quadratic charge")
        else:
            check(cost <= 49*(h*H)**2, "short segment charge")
        end = start
    M = sum(max(1, x) for x in s)
    check(total <= 128*h*H*(h*H + R*h + M), "total width charge")


def accounting():
    check(16384//2048 >= 8 and 2**28+2*4096**2 <= 2**29, "tail constants")
    check(4*128*2*2**29 == 2**39 and 2**60 >= 2*2**39, "absorb one")
    check((50**2)*2**60 <= 2**80, "floor scale range")
    # d >= n^2/(2w), so (1-2sqrt(2)/3)/(2sqrt(2)) >= 1/100.
    check(2*(F(2,3)+F(2,100))**2 <= 1, "baseline coefficient")
    check(320**2*2*4*5 < 4096**2 and 64**2*8 < (320-128)**2,
          "weight cap coefficients")
    scales = 0
    for n in (2**32+1, 10**12+13, 2**60+119):
        for w in (2**60, n*n//3, n*n-1, n*n):
            for h in (1, 3, 7, w//2**60):
                if h*2**60 > w:
                    continue
                k = (h*n*n+w-1)//w
                D = ceil_sqrt(k)
                r = (n//2)//D
                check(k*w <= 2*h*n*n and D*D*w <= 9*h*n*n, "rounding")
                check(18**2*r*r*h >= w and r >= 4, "mask size lower bound")
                p = F(w, 32*r*n*n)
                check((w*w/p)**2*h >= n**4*w**3, "quantum scaling")
                check((w/p)**2*h >= n**4*w, "classical scaling")
                scales += 1
    profiles = 0
    for seq in product((0, 1, 5, 32), repeat=6):
        for H, h in ((1,1), (2,1), (2,3), (3,2), (5,4)):
            check_profile((0,)+seq, H, h)
            profiles += 1
    print("PASS slicing %d large-integer scales, %d width profiles" % (scales, profiles))


def probe_weight(length, marked):
    """Simulate the exact binary interval traversal on a marked-position mask."""
    size = 1 << ((length-1).bit_length())
    todo = [(0, size)]
    weight = 0
    found = []
    while todo:
        lo, u = todo.pop()
        weight += 1 << (u.bit_length()//2)
        if (marked >> lo) & ((1 << u) - 1):
            if u == 1:
                found.append(lo)
            else:
                todo.append((lo+u//2, u//2))
                todo.append((lo, u//2))
    check(found == subindices(marked, length), "interval traversal")
    check(weight**2 <= 64**2 * length * (1+len(found)), "realized test weight")
    return weight


def direct(A, B):
    """A and B are ordinary sequences of row bit masks."""
    n = len(A)
    C = [0]*n
    W = 0
    for i, row in enumerate(A):
        for k in range(n):
            if row >> k & 1:
                C[i] |= B[k]
                W += B[k].bit_count()
    return C, W


def pieces(U):
    if len(U) == 1:
        return [U]
    half = len(U)//2
    return [U[:half], U[half:]]


def simulate(A, B, w, b, mutation="", detailed=True):
    """Run the ideal-test algorithm. Count the full search cost even on early exits."""
    n = len(A)
    C, W = direct(A, B)
    check(0 < b <= w <= n*n and W <= w, "algorithm promise")
    d0 = ceil_sqrt((n*n*b + w-1)//w)
    check((d0-1)**2*w < n*n*b <= d0**2*w, "tile rounding")
    blocks = [range(t, min(n, t+d0)) for t in range(0, n, d0)]
    pending = [(I, J, 0) for I in blocks for J in blocks]
    output = {}
    weights, visits, collected, flow = Counter(), Counter(), Counter(), Counter()
    splits = single_heavy = duplicates = 0
    while pending:
        I, J, depth = pending.pop()
        visits[depth] += 1
        endpoints = []
        local = 0
        prod_mask = 0
        weight = 0
        for a in range(n):
            P = [i for i in I if A[i] >> a & 1]
            R = [j for j in J if B[a] >> j & 1]
            if not P or not R:
                continue
            endpoints.append((P, R))
            prod_mask |= 1 << a
            local += len(P)*len(R)
            if detailed:
                weight += probe_weight(len(I), sum(1 << (i-I.start) for i in P))
                weight += probe_weight(len(J), sum(1 << (j-J.start) for j in R))
        flow[depth] += local
        if len(I)*len(J) == 1:
            if local > b:
                single_heavy += 1
            if detailed:
                weights[depth] += probe_weight(n, prod_mask)
            buf = [(I[0], J[0])] if prod_mask else []
        else:
            if detailed:
                weight += probe_weight(n, prod_mask)*ceil_sqrt(d0)
                weights[depth] += weight
                check(weight**2 <= 320**2*n*d0*(1+local), "visit cap")
            buf = []
            overflow = False
            for P, R in endpoints:
                collected[depth] += len(P)+len(R)
                if max(len(P), len(R), len(buf)+len(P)*len(R)) > b:
                    overflow = True
                    break
                buf.extend(product(P, R))
                collected[depth] += len(P)*len(R)
            check(overflow == (local > b), "split criterion")
            if overflow and mutation != "drop-overflow":
                splits += 1
                for rows in pieces(I):
                    for cols in pieces(J):
                        pending.append((rows, cols, depth+1))
                continue
        check(len(buf) <= b, "buffer cap")
        keys = set(buf)
        duplicates += len(buf)-len(keys)
        for i in I:
            for j in J:
                if mutation == "omit-zeros" and (i,j) not in keys:
                    continue
                check((i,j) not in output, "repeated coordinate")
                output[i,j] = int((i,j) in keys)
    check(len(output) == n*n, "output coverage")
    check(all(output[i,j] == ((C[i] >> j) & 1) for i,j in output), "wrong product")
    for dep, count in visits.items():
        check(count*b <= 4*w and flow[dep] <= w, "per-level packing")
        check(collected[dep] <= 3*w, "endpoint and pair budget")
        check(weights[dep]**4*b <= 4096**4*n**4*w**3, "per-level query budget")
    return splits, single_heavy, duplicates, max(visits)


def algorithm_checks():
    runs = 0
    stats = [0]*4
    pairs = 0

    def run(A, B, w, b, details=True):
        nonlocal runs
        runs += 1
        v = simulate(A, B, w, b, detailed=details)
        for j in range(3):
            stats[j] += v[j]
        stats[3] = max(stats[3], v[3])

    for n in (1, 2, 3):
        arrays = list(product(range(1 << n), repeat=n))
        for ia, A in enumerate(arrays):
            for ib, B in enumerate(arrays):
                _, W = direct(A, B)
                if W > n*n:
                    continue
                pairs += 1
                if n <= 2:
                    for w in range(max(1, W), n*n+1):
                        for b in range(1, w+1):
                            run(A, B, w, b)
                else:
                    w = max(1, W)
                    run(A, B, w, 1+(ia*7+ib*5) % w, False)
    # Skew, dense single-witness output, empty product and duplicated witnesses.
    for n in (4, 5, 8, 13, 21, 32):
        full = (1 << n)-1
        cases = [
            ([full]+[0]*(n-1), [1]*n),
            ([1]*n, [full]+[0]*(n-1)),
            ([full]*n, [0]*n),
            ([full]+[0]*(n-1), [full]*n),
            ([3]*(n//2)+[0]*(n-n//2), [full, full]+[0]*(n-2)),
            ([1 << i for i in range(n)], [((1 << i)-1) for i in range(n)]),
        ]
        for A, B in cases:
            _, W = direct(A, B)
            for w in sorted({max(1, W), n*n}):
                for b in sorted({1, min(2, w), max(1, w//3), w}):
                    run(A, B, w, b)
    check(min(stats) > 0, "nonvacuous split and duplicate tests")
    print("PASS product %d promised pairs through n=3, %d total runs incl. stress"
          % (pairs, runs))
    print("PASS paths   splits=%d, heavy singletons=%d, duplicates=%d, max depth=%d"
          % tuple(stats))


def reject(name, reason, fn):
    try:
        fn()
    except Failure as exc:
        if str(exc) != reason:
            raise
        print("REJECT %-25s %s" % (name, reason))
        return
    raise Failure("negative control survived: "+name)


def controls():
    # For D=8 the repeated size-four mask still obeys (4) for every set.
    masks = [15]*64
    row = [(0, j) for j in range(64)]
    col = [(i, 0) for i in range(64)]
    for E in (row, col):
        cover_check(masks, 32, 4, 64, E)
    reject("delete Y on row star", "forced union",
           lambda: cover_check(masks, 32, 4, 64, row, "X"))
    reject("delete X on column star", "forced union",
           lambda: cover_check(masks, 32, 4, 64, col, "Y"))
    reject("collapse expanding masks", "mask expansion",
           lambda: mask_test([15]*10, 40, 4, 10))
    reject("overstate norm decay", "inverse projector", lambda: op_checks(True))
    reject("freeze adaptive report", "fixed-report fallacy", lambda: adaptive_probe(True))
    reject("skip Grover iterations", "detector success", lambda: trial_mean(64, 1, True))
    reject("take longest segment", "long segment charge",
           lambda: check_profile([0]*24, 2, 4, True))
    reject("skip overflow recursion", "wrong product",
           lambda: simulate([1]*4, [15,0,0,0], 16, 5, "drop-overflow"))
    reject("omit explicit zero bits", "output coverage",
           lambda: simulate([0]*4, [0]*4, 1, 1, "omit-zeros"))


def main():
    print("PC-006280 | exact finite checks | adaptive Boolean matrix multiplication")
    check_expansion()
    check_distribution()
    adversary_check()
    adaptive_probe()
    detector_checks()
    accounting()
    algorithm_checks()
    controls()
    print("PASS all checks | 9/9 mutations rejected | analytic proof in proof.md")


if __name__ == "__main__":
    main()
