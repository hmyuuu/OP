#!/usr/bin/env python3
"""Exact small checks and a non-enumerating MPS experiment for PC-13256.

No files, network, third-party packages, assertions, or worker processes.
The model-specific finder handles real qubit MPS with simple matching axes.
The general proofs and bounds are in proof.md.
"""
import sys
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt
from random import Random

if sys.flags.optimize:
    raise SystemExit("Refusing optimized Python. Run python3 verify_all.py")


def require(test, message):
    if not test:
        raise ValueError(message)


def negative(label, actual, wrong):
    try:
        require(actual == wrong, "invalid claim rejected")
    except ValueError as exc:
        print(f"REJECT {label} | actual {actual}, false target {wrong} | {exc}")
        return
    raise ValueError(f"negative control passed unexpectedly: {label}")


# Row-major 2x2 integer matrices. A real bond-two MPS has a pair of
# matrices per site. Local scalar denominators are immaterial for rays.
I = (1, 0, 0, 1)
X = (0, 1, 1, 0)
J = (0, -1, 1, 0)  # Y = i J
Z = (1, 0, 0, -1)
E = (1, 0, 0, 0)   # both open boundary bond indices are zero
AXES = (X, J, Z)


def transpose(a):
    return a[0], a[2], a[1], a[3]


def mat(a, b):
    x, y, z, w = a
    p, q, r, s = b
    return x*p+y*r, x*q+y*s, z*p+w*r, z*q+w*s


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def combine(c, a, d, b):
    return tuple(c*x + d*y for x, y in zip(a, b))


def push(l, site, op=I):
    # sum_st op[s,t] A[s]^T l A[t]
    a, b = site
    x, y = mat(transpose(a), l), mat(transpose(b), l)
    if op == I:
        return combine(1, mat(x, a), 1, mat(y, b))
    return combine(1, mat(x, combine(op[0], a, op[1], b)),
                   1, mat(y, combine(op[2], a, op[3], b)))


def suffixes(sites):
    out = [E] * (len(sites)+1)
    for j in reversed(range(len(sites))):
        out[j] = push(out[j+1], tuple(map(transpose, sites[j])))
    return out


def expectation(sites, ops):
    num = den = E
    for j, a in enumerate(sites):
        num, den = push(num, a, ops.get(j, I)), push(den, a)
    return F(num[0], den[0])


def rotate(site, op):
    return (combine(op[0], site[0], op[1], site[1]),
            combine(op[2], site[0], op[3], site[1]))


def rotation(j, twisted=True):
    c, s = ((12, 5), (15, -8), (4, 3), (24, -7), (4, 3))[j % 5]
    if not twisted:
        c, s = 1, 0
    return c, -s, s, c


def model(m, after=True, twisted=True):
    # Incoming bond a, seed b with amplitude T[a,b]/5. Blanks pass b.
    # The endpoint quench flips both blanks iff b=1 in local frames.
    # Final blank absorbs the right all-ones boundary.
    sites = []
    den = 1
    for j in range(3*m):
        block = []
        for s in (0, 1):
            entries = []
            for a, b in product((0, 1), repeat=2):
                if j % 3 == 0:
                    value = (3 if a == b else 4) * int(s == b)
                else:
                    right = 0 if j == 3*m-1 else a
                    value = int(b == right and s == (a if after else 0))
                entries.append(value)
            block.append(tuple(entries))
        u = rotation(j, twisted)
        den *= (u[0]**2 + u[2]**2) * (25 if j % 3 == 0 else 1)
        sites.append(rotate(block, u))
    require(suffixes(sites)[0][0] == den, "normalization of the MPS")
    return sites


def check_quench():
    # Independent dense reference for two cells, before and after.
    for after in (False, True):
        sites = model(2, after)
        for string in product((0, 1), repeat=6):
            a = I
            for site, bit in zip(sites, string):
                a = mat(a, site[bit])
            ref = 0
            for x, y in product((0, 1), repeat=2):
                v = (3 if x == 0 else 4) * (3 if x == y else 4)
                raw = (x, x*after, x*after, y, y*after, y*after)
                for j, s in enumerate(string):
                    v *= rotation(j)[2*s + raw[j]]
                ref += v
            require(a[0] == ref, "MPS versus rotated controlled flip")
    print("PASS local quench | 128 pre/post amplitudes agree with dense reference")


def cross(u, v):
    a, b, c = u
    x, y, z = v
    return b*z-c*y, c*x-a*z, a*y-b*x


def unit_axis(v):
    g = 0
    for x in v:
        g = gcd(g, x)
    require(g > 0, "zero axis")
    a = tuple(x//g for x in v)
    e = isqrt(dot(a, a))
    require(dot(a, a) == e*e and a[1] == 0, "requires real rational axes")
    return (*a, e)


def matched_axes(t, norm):
    # t/norm is the Pauli cross-correlation matrix. The squared
    # disagreement of a.sigma and b.sigma has Gram [I,-T;-T^T,I].
    # Eliminate b=T^T a. Find a null vector by integer cross products.
    rows = [tuple(norm**2 * int(i == j) - dot(t[i], t[j])
                  for j in range(3)) for i in range(3)]
    if dot(rows[0], cross(rows[1], rows[2])):
        return None
    for i, j in ((0, 1), (1, 2), (2, 0)):
        v = cross(rows[i], rows[j])
        if any(v):
            break
    else:
        raise ValueError("multiple matching axes, outside simple-axis benchmark")
    if v[2] < 0 or (v[2] == 0 and v[0] < 0):
        v = tuple(-x for x in v)
    w = tuple(dot(v, col) for col in zip(*t))
    require(dot(w, w) == norm**2 * dot(v, v), "bad kernel witness")
    a, b = unit_axis(v), unit_axis(w)
    require(all(dot(row, b[:3])*a[3] == norm*x*b[3]
                for row, x in zip(t, a[:3])), "axis mismatch")
    return a, b


def discover(sites):
    # Uses only MPS tensors. No access to block positions, T or rotations.
    n = len(sites)
    right = suffixes(sites)
    norm = right[0][0]
    left = E
    neighbors = [set() for _ in sites]
    axes = {}
    for i, site in enumerate(sites):
        fronts = [push(left, site, p) for p in AXES]
        for j in range(i+1, n):
            t = []
            for u, front in enumerate(fronts):
                # For real states correlations containing just one Y vanish.
                t.append(tuple(0 if (u == 1) != (v == 1) else
                               (-1 if u == 1 else 1) *
                               dot(push(front, sites[j], p), right[j+1])
                               for v, p in enumerate(AXES)))
            pair = matched_axes(t, norm)
            if pair:
                for index, axis in zip((i, j), pair):
                    require(axes.setdefault(index, axis) == axis,
                            "axis orientations inconsistent")
                neighbors[i].add(j)
                neighbors[j].add(i)
            fronts = [push(l, sites[j]) for l in fronts]
        left = push(left, site)
    groups = []
    for i, ns in enumerate(neighbors):
        if ns and min(ns) > i:
            group = tuple(sorted(ns | {i}))
            require(all(neighbors[j] | {j} == set(group) for j in group),
                    "non-clique match graph")
            if len(group) >= 3:
                groups.append(group)
    return groups, axes


def axis_for_test(j):
    c, _, s, _ = rotation(j)
    return unit_axis((2*c*s, 0, c*c-s*s))


def projection(axis, bit):
    # Scaled by 2*den for both possible outcomes.
    x, y, z, den = axis
    sign = 1-2*bit
    require(y == 0, "real test required")
    return combine(den, I, sign, (z, x, x, -z))


def sampler(sites, groups, axes, avoid):
    chosen = sorted(next(j for j in g if j not in avoid) for g in groups)
    right = suffixes(sites)
    projections = {j: [rotate(sites[j], projection(axes[j], b))
                       for b in (0, 1)] for j in chosen}

    def run(rng=None, path=None):
        out = list(sites)
        bits = []
        left, probability = E, F(1)
        for j, a in enumerate(sites):
            if j not in projections:
                left = push(left, a)
                continue
            cases = [push(left, z) for z in projections[j]]
            w = [dot(c, right[j+1]) for c in cases]
            total = sum(w)
            require(min(w) >= 0 and total > 0, "invalid Born weights")
            require(total == (2*axes[j][3])**2 * dot(left, right[j]),
                    "projector completeness")
            b = path[len(bits)] if path is not None else int(rng.randrange(total) >= w[0])
            require(w[b] > 0, "zero-probability selection")
            bits.append(b)
            probability *= F(w[b], total)
            out[j], left = projections[j][b], cases[b]
        return tuple(bits), probability, out

    return run


def markov(bits):
    p, prev = F(1), 0
    for bit in bits:
        p *= F(9 if prev == bit else 16, 25)
        prev = bit
    return p


def check_mps(m, small):
    sites = model(m)
    groups, axes = discover(sites)
    require(groups == [(j, j+1, j+2) for j in range(0, 3*m, 3)], "record support")
    require(axes == {j: axis_for_test(j) for j in range(3*m)}, "basis recovery")
    ops = {0: Z, 4: X}
    factor = F(axes[0][2], axes[0][3]) * F(axes[4][0], axes[4][3])
    exact = expectation(sites, ops)
    require(exact == F(-7, 25) * factor, "unpruned two-point function")
    run = sampler(sites, groups, axes, set(ops))
    if small:
        total, avg = F(0), F(0)
        jobs = ((None, path) for path in product((0, 1), repeat=m))
    else:
        count, avg = 4096, F(0)
        rng = Random(13256)
        jobs = ((rng, None) for _ in range(count))
    for rng, path in jobs:
        bits, p, out = run(rng, path)
        require(p == markov(bits), "entire path law")
        sample = expectation(out, ops)
        require(sample == factor * (-1)**(bits[0]+bits[1]), "conditional correlator")
        if small:
            total += p
            avg += p * sample
            for j, axis in axes.items():
                wrong = projection(axis, 1-bits[j//3])
                require(expectation(out, {j: wrong}) == 0, "wrong-copy outcome")
        else:
            avg += sample / count
    print(f"PASS MPS | n={3*m}, D=2, pairs={3*m*(3*m-1)//2}, triples={len(groups)}, "
          f"branches={1<<m}, <Z[0] X[4]>={exact}")
    if small:
        require(total == 1 and avg == exact, "weighted branch mean")
        print(f"  exhaustive small control | total={total}, mean={avg}, all copies confirmed")
    else:
        print(f"  {count} sampled paths | each probability exact, sample mean={avg}, "
              f"absolute error={abs(exact-avg)}")


def project_first(z, axis, bit):
    block = len(z)//2
    scaled = projection(axis, bit)
    return tuple(F(1, 2*axis[-1]) * sum(scaled[2*i+j]*z[block*j+k]
                                         for j in range(2))
                 for i in range(2) for k in range(block))


def difference(x, y):
    return tuple(a-b for a, b in zip(x, y))


def sq(v):
    return dot(v, v)


def check_pinching():
    # On the two qubits of a Bell state let H=X+Z, H^2=2I. The eigenvalues
    # are irrational but pinching is (rho + H rho H/2)/2. We implement
    # the rational map on 2x2 operator blocks for the first qubit.
    h = combine(1, X, 1, Z)
    require(mat(h, h) == (2, 0, 0, 2), "scaled involution")
    bell = (1, 0, 0, 1)
    minus = (1, 0, 0, -1)
    rho = [[F(a*b, 2) for b in bell] for a in bell]
    u = [[h[2*(i//2) + j//2] * int(i%2 == j%2) for j in range(4)]
         for i in range(4)]
    v = [[h[2*(i%2) + j%2] * int(i//2 == j//2) for j in range(4)]
         for i in range(4)]

    def multiply(a, b):
        return [[dot(r, c) for c in zip(*b)] for r in a]

    def pinch(a):
        b = multiply(multiply(u, a), u)
        return [[(a[i][j] + b[i][j]/2)/2 for j in range(4)] for i in range(4)]

    def trace(a):
        return sum(a[j][j] for j in range(4))

    pinched = pinch(rho)
    require(trace(pinched) == 1 and pinch(pinched) == pinched, "rational pinching")
    diff = [difference(r, s) for r, s in zip(u, v)]
    agree = trace(multiply(multiply(diff, diff), pinched))
    require(agree == 0, "irrational spectral records disagree")
    # Append a third fixed qubit. A dropped test with zero representative
    # there and Bell-minus projector on the first pair agrees initially.
    # This copy no longer kills both branches after measuring H.
    q = [[F(a*b, 2) for b in minus] for a in minus]
    require(trace(multiply(q, rho)) == 0, "copy failed before refinement")
    bad = trace(multiply(q, pinched))
    require(bad == F(1, 4), "dropped witness check")
    print("PASS rational pinching | H=X+Z, matched-copy residual=0, idempotent")
    negative("ignoring a dropped representative's witness", bad, 0)


def check_incompatible():
    # Normalization squared 2. Bell state has exact X copies and Z copies.
    z = (1, 0, 0, 1)
    first = (0, 0, 1, 1)
    second = (1, 0, 0, 1)
    for axis in (first, second):
        for bit in (0, 1):
            require(mat(projection(axis, bit), z) == mat(z, projection(axis, bit)),
                    "Bell copies")
    residual, mass = F(0), F(0)
    for a, b in product((0, 1), repeat=2):
        v = project_first(project_first(z, first, a), second, b)
        residual += sq(project_first(v, first, 1-a))/2
        mass += sq(v)/2
    require(mass == 1 and residual == F(1, 2), "Bell compatibility moment")
    negative("Bell Z then X common eigenstate test", residual, 0)


def check_missing_witness():
    sites = model(1, twisted=False)
    ops = {0: X, 1: X, 2: X}
    coherent = expectation(sites, ops)
    run = sampler(sites, [(0, 1, 2)], {0: (0, 0, 1, 1)}, set())
    pruned = F(0)
    for b in (0, 1):
        _, p, out = run(path=(b,))
        pruned += p * expectation(out, ops)
    require(coherent == F(24, 25) and pruned == 0, "three-site coherence")
    negative("pruning with all three copies probed", pruned, coherent)


def check_imperfect():
    # The Z and tilted Z tests on qubit zero share Z witnesses on 1,2.
    # Compute sequential outputs and compare to w_aa=P_a psi, w_ab=0 (a!=b).
    psi = (F(3, 5), 0, 0, 0, 0, 0, 0, F(4, 5))
    z = (0, 0, 1, 1)
    for j in (20, 200, 2000):
        tilted = (2*j, 0, j*j-1, j*j+1)
        eta2 = F(1, j*j+1)
        residual = sq(difference(project_first(psi, tilted, 0),
                                 project_first(psi, z, 0)))
        require(residual == eta2, "initial disagreement")
        old_error = tv2 = distance = total = failure = reverse = F(0)
        summed = (0,)*8
        for a, b in product((0, 1), repeat=2):
            w = project_first(psi, z, a)
            v = project_first(w, tilted, b)
            y = w if a == b else (0,)*8
            summed = tuple(x+t for x, t in zip(summed, v))
            total += sq(v)
            distance += sq(difference(y, v))
            tv2 += abs(sq(y)-sq(v))
            old_error += sq(project_first(v, z, 1-a))
            reread = project_first(project_first(v, z, a), tilted, b)
            failure += sq(v)-sq(reread)
            reversed_v = project_first(project_first(v, tilted, b), z, a)
            reverse += sq(difference(v, reversed_v))
        require(total == 1 and summed == psi, "sequential identities")
        require(old_error == 2*eta2*(1-eta2), "old bit error")
        require(failure <= 4*old_error and reverse <= old_error, "union bound")
        require(tv2 == 2*eta2 and distance == 2*eta2, "orthogonal comparison")
        print(f"PASS imperfect | mismatch^2={eta2}, TV={tv2/2}, squared vector error={distance}")


def check_grid():
    # Transfer an assignment row down a 3-column clause grid. The horizontal
    # bit starts at zero, accumulates OR, and must finish in state one.
    n = 3
    cases = [((1,), (-2,), (3,)), ((1,), (-1,)), ((1, -2), (2, 3))]
    assignments = list(product((0, 1), repeat=n))
    sizes = []
    for clauses in cases:
        top = {x: 1 for x in assignments}
        for clause in clauses:
            bottom = {}
            for x, count in top.items():
                row = [1, 0]
                for i, bit in enumerate(x, 1):
                    lit = (i if bit else -i) in clause
                    row = [sum(row[a] for a in (0, 1) if (a or lit) == b)
                           for b in (0, 1)]
                if row[1]:
                    bottom[x] = count * row[1]
            top = bottom
        valid = [x for x in assignments
                 if all(any(x[abs(t)-1] == (t > 0) for t in c) for c in clauses)]
        require(top == {x: 1 for x in valid}, "grid multiplicity")
        sizes.append(len(valid))
        if len(valid) == 1:
            amps = {}
            for bits in assignments:
                amp = 0
                for x, multiplicity in top.items():
                    v = multiplicity
                    for b, a in zip(bits, x):
                        v *= 24 if a == b else 7
                    amp += v
                amps[bits] = F(amp, 25**n)
            require(sum(v*v for v in amps.values()) == 1, "unique grid normalization")
            for i, a in enumerate(valid[0]):
                err = sum(v*v for b, v in amps.items() if b[i] != a)
                require(err == F(49, 625), "grid output bias")
    require(sizes == [1, 0, 4], "toy grid sizes")
    print("PASS grid | accepting multiplicities 1,0,4, unique norm=1, bit error=49/625")


def main():
    check_quench()
    check_mps(4, True)
    check_mps(36, False)
    check_pinching()
    check_incompatible()
    check_missing_witness()
    check_imperfect()
    check_grid()
    print("PASS all exact checks and negative controls")


if __name__ == "__main__":
    main()
