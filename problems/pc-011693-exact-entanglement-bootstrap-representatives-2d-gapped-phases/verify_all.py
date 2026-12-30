"""Offline finite checks for PC-11693. Python standard library, no file input."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import permutations, product


def check(value, label):
    if not value:
        raise AssertionError(label)


def reject(label, procedure, reason):
    try:
        procedure()
    except AssertionError as exc:
        if exc.args != (reason,):
            raise
        print("REJECT", label, "-", reason)
        return 1
    raise AssertionError("mutation survived: " + label)


def exp_upper(x):
    # exp(x) <= 1/(1-x), by the series with nonnegative terms
    check(0 <= x < 1, "exponential domain")
    return 1 / (1 - x)


def size_certificate(n=512, w=128):
    # A nonabelian order-6 certificate. b=1/1000, j=1/100, mu=1.
    q, b, j, mu = 6, Q(1, 1000), Q(1, 100), Q(1)
    # For example two length-two terms per cell each of norm <= 1/2000.
    # e < 3 by the factorial series, so b*e^2 < j.
    check(b * 9 <= j and mu > 2*b, "interaction budget")
    B = j * exp_upper(4*j)
    # delta^2 <= 1-1/exp_upper(4 log a), alpha^2 >= 1-16B
    check(1 - 1/exp_upper(4*(2*b+4*j)) <= Q(1, 4), "overlap ceiling")
    check(1 - 16*B >= Q(3, 4), "break probability")
    k16 = exp_upper(16*B)
    d = 2*Q(1, 4)**(n-3) + (q-1)*Q(5, 8)**((n-3)//2)
    check(k16**2 * q * d <= Q(1, 10**18), "edge error")
    # exp(-x) <= 2^(-floor(x)) for x >= 0
    x = (mu-2*b)*w - 8*n*B
    check(x >= 0 and 4*n*B / 2**int(x) <= Q(1, 10**10), "cut error")
    check((1+Q(1, 10**10))**2 - 1 <= Q(1, 10**9), "polar error")
    return n*(2*w+1)


def gap_budget(z=Q(1, 10**9), overlap=4000):
    check(4*11**2 + 13**2 <= 700 and 6*25**2 <= overlap, "term counts")
    eta = Q(2, 10**6)
    check(((1+z)/(1-z))**700 < 1+eta, "conjugation error")
    lower = 1-overlap*(4*eta+2*eta**2)
    check(lower >= Q(1, 2), "gap budget")
    return lower


# S3 in permutation coordinates, with group elements named 0,...,5.
perms = list(permutations(range(3)))
S3 = [[perms.index(tuple(a[i] for i in b)) for b in perms] for a in perms]
Z2 = [[0, 1], [1, 0]]


def group_checks(reverse=False):
    mul = S3
    g = range(6)
    inv = [row.index(0) for row in mul]
    for a, b, r in product(g, repeat=3):
        transformed = {(mul[a][mul[r][t]], mul[b][t]) for t in g}
        u = mul[mul[a][r]][b if reverse else inv[b]]
        check(transformed == {(mul[u][t], t) for t in g}, "twisted pair covariance")
    orbit = Counter()
    for h in product(g, repeat=4):
        labels = tuple(mul[h[i]][inv[h[(i+1) % 4]]] for i in range(4))
        hol = 0
        for u in labels:
            hol = mul[hol][u]
        check(hol == 0, "ordered flatness")
        orbit[labels] += 1
    check(len(orbit) == 6**3 and set(orbit.values()) == {6}, "orbit multiplicity")
    return len(orbit)


def patch_checks(omit=False):
    # Two 2x2 squares on a 3x2 grid. Order bottom row first, then top.
    # Compare simultaneous allowed label tuples to images of vertex frames.
    m = S3
    g = range(6)
    inv = [row.index(0) for row in m]
    edges = ((0, 1), (1, 2), (3, 4), (4, 5), (0, 3), (1, 4), (2, 5))
    from_frames = set()
    pinned = set()
    for h in product(g, repeat=6):
        word = bytes(m[h[a]][inv[h[b]]] for a, b in edges)
        from_frames.add(word)
        # Physical bottom and left sides, with two pins at the corner.
        pinned.add(word+bytes((h[0], h[1], h[2], h[0], h[3])))
    flat = set()
    for a, b, c, d, e, f, k in product(g, repeat=7):
        if m[a][f] == m[e][c] and (omit or m[b][k] == m[f][d]):
            flat.add(bytes((a, b, c, d, e, f, k)))
    check(flat == from_frames, "patch flat labels")
    check(len(flat) == 6**5 and len(pinned) == 6**6, "patch rank counts")
    for word in flat:
        a, b, _, _, e, _, _ = word
        for h0 in g:
            h1 = m[inv[a]][h0]
            h2 = m[inv[b]][h1]
            h3 = m[inv[e]][h0]
            check(word+bytes((h0, h1, h2, h0, h3)) in pinned, "patch pin rule")
    return len(flat), len(pinned)


def rect(width, height):
    return set(product(range(width), range(height)))


def neighbors(a):
    x, y = a
    return ((x+1, y), (x, y+1), (x-1, y), (x, y-1))


def reduced(Y, W, group, bad_pin=False):
    # Sparse exact partial trace of the word sum. Coefficients are integers
    # over the common denominator |G|^|Y|. No frontier formula used here.
    order = sorted(W) + sorted(Y-W)
    q = len(group)
    inv = [row.index(0) for row in group]
    edges = [(i, order.index(v) if v in Y else -1)
             for i, u in enumerate(order) for v in neighbors(u)]
    split = 4*len(W)
    blocks = defaultdict(list)
    for h in product(range(q), repeat=len(Y)):
        word = bytes(group[h[i]][inv[h[j]]] if j != -1 else
                     (0 if bad_pin else h[i]) for i, j in edges)
        blocks[word[split:]].append(word[:split])
    out = Counter()
    for rows in blocks.values():
        out.update(product(rows, repeat=2))
    return out, q**len(Y)


def same_marginal(X, Y, W, group, bad_pin=False):
    check(W <= X & Y and all((v in X) == (v in Y)
          for u in W for v in neighbors(u)), "common geometry")
    a, d = reduced(X, W, group)
    b, e = reduced(Y, W, group, bad_pin)
    check(sum(x for (i, j), x in a.items() if i == j) == d, "normalization")
    check(a.keys() == b.keys() and all(a[t]*e == b[t]*d for t in a),
          "joint fragment marginal")
    return len(a)


def fragments():
    X = rect(2, 2)
    Y = X | {(2, 1)}
    n = same_marginal(X, Y, X-{(1, 1)}, S3)
    # Adjacent two-site S3 cut. Check a flat maximally mixed marginal.
    a, d = reduced(X, {(0, 0), (0, 1)}, S3)
    check(len(a) == 6**4 and all(i == j and 6**4*v == d
          for (i, j), v in a.items()), "two pinned sides")
    X = rect(5, 2)
    Y = X-{(2, 1)}
    W = {a for a in Y if (2, 1) not in neighbors(a)}
    n2 = same_marginal(X, Y, W, Z2)
    # A traced central component without pins, plus an exterior change.
    X = rect(3, 3)
    Y = X | {(3, 2)}
    n3 = same_marginal(X, Y, X-{(1, 1), (2, 2)}, Z2)
    return n, n2, n3


def rank2(rows):
    pivots = {}
    for row in rows:
        while row:
            p = row.bit_length()
            if p not in pivots:
                pivots[p] = row
                break
            row ^= pivots[p]
    return len(pivots)


def entropy_checks(damage=False):
    # Uniform superposition on an injective binary linear image. For a cut,
    # the Schmidt labels are input cosets modulo the sum of both kernels.
    # They are orthogonal on both sides and have equal weights.
    X = rect(17, 17)
    coords = {x: 1 << i for i, x in enumerate(sorted(X))}
    rows = {x: tuple(coords[x] ^ coords.get(y, 0) for y in neighbors(x))
            for x in X}
    def rank(V):
        return rank2(r for v in V for r in rows[v])
    check(rank(X) == len(X), "binary injection")
    def S(V):
        return rank(V) + rank(X-V) - len(X)
    count = 0
    for boundary, radius, thickness in product((False, True), (1, 2, 3), (3, 4)):
        middle = 0 if boundary else 8
        def ball(n):
            return {(x, y) for x, y in X if max(abs(x-8), abs(y-middle)) <= n}
        C = ball(radius)
        if damage:
            thickness = 1
        R = ball(radius+thickness)-C
        check(S(R | C)+S(C)-S(R) == 0, "A0 identity")
        count += 1
        for shift in (0, 1):
            B = {u for u in R if u[0] < 8+shift}
            D = R-B
            for V in (B, D, B | C, D | C):
                n = sum(any((v in V) != (u in V) for v in neighbors(u) if v in X)
                        for u in X)
                check(S(V) == n - int(not boundary), "frontier entropy")
            check(S(B | C)+S(D | C)-S(B)-S(D) == 0, "A1 identity")
            count += 1
    return count


def transfer(n=64, erase=False):
    # Exact transfer contractions on two nonorthogonal chunk states.
    # v0=(3,1), v1=(1,3), cut gate diag(5,4,4,5) up to an overall scale.
    # Evaluate *all* entries on the two ends after tracing n-2 chunks.
    V = ((3, 1), (3, 1) if erase else (1, 3))
    gate = ((5, 4), (4, 5))
    bits = range(2)
    def rho(r, s):
        v, u = V[r], V[s]
        result = {}
        for a, c in product(bits, repeat=2):
            h = [v[a]*u[c]*gate[a][i]*gate[c][i]*v[i]*u[i] for i in bits]
            for _ in range(n-3):
                h = [sum(h[i]*gate[i][j]**2 for i in bits)*v[j]*u[j]
                     for j in bits]
            for b, d in product(bits, repeat=2):
                result[a, b, c, d] = v[b]*u[d]*sum(
                    h[i]*gate[i][b]*gate[i][d] for i in bits)
        return result
    R, T, O = rho(0, 0), rho(1, 1), rho(0, 1)
    def tr(A):
        return sum(A[a, b, a, b] for a, b in product(bits, repeat=2))
    den = tr(R)
    check(den == tr(T), "branch normalization")
    alpha, delta = Q(16, 25), Q(3, 5)
    # Entrywise absolute sum bounds the trace norm via rank-one units.
    cross = Q(sum(abs(x) for x in O.values()), den)
    check(0 < cross <= (1-alpha**2*(1-delta))**((n-3)//2), "coherence decay")
    for A in (R, T):
        err = 0
        for (a, b, c, d), t in A.items():
            l = sum(A[a, i, c, i] for i in bits)
            r = sum(A[i, b, i, d] for i in bits)
            err += abs(t*den - l*r)
        check(0 < Q(err, den**2) <= 2*(1-alpha**2)**(n-3), "end separation")
    return n


# Small dense rational calculation of the similarity path.
def matrices(t=Q(1), damage=False):
    n = 8

    def mat(f):
        return [[Q(f(i, j)) for j in range(n)] for i in range(n)]

    def trans(A):
        return list(zip(*A))

    def mul(A, B):
        cols = trans(B)
        return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in A]

    def add(A, B, scale=1):
        return mat(lambda i, j: A[i][j]+scale*B[i][j])

    def normsq(A):
        return mul(trans(A), A)

    def comm(A, B):
        return add(mul(A, B), mul(B, A), -1)

    def certify_psd(A):
        # Exact Schur complements, with special handling of zero pivots.
        rank = 0
        while A:
            check(A == [list(r) for r in trans(A)], "symmetry")
            p, row = A[0][0], A[0][1:]
            check(p > 0 or (p == 0 and not any(row)), "positive semidefinite")
            rank += int(p != 0)
            A = [[val - (u*v/p if p else 0) for val, v in zip(rr[1:], row)]
                 for rr, u in zip(A[1:], row)]
        return rank

    I, Z = mat(lambda i, j: i == j), mat(lambda i, j: 0)
    # Disjoint bit flips with diagonal controls. The two edge shears
    # commute and are nilpotent before adding identity. Last shear on-site.
    E = mat(lambda i, j: int(i == j+1 and not j & 1)*(1+(j & 2)//2))
    F = mat(lambda i, j: int(i == j+4 and not j & 4)*(2-(j & 2)//2))
    R = mat(lambda i, j: int(i == j+2 and not j & 2))
    check(comm(E, F) == Z and comm(E, R) != Z, "gate ordering")
    D, inv = I, I
    for A in (E, F, R):
        D = mul(add(I, A, t/100), D)
        inv = mul(inv, add(I, A, -t/100))
    check(mul(D, inv) == I, "inverse")
    qs = []
    H = Z
    for k in (1, 2, 4):
        p = mat(lambda i, j: int(i == j and i & k != 0))
        A = mul(mul(D, p), inv)
        if damage and k == 1:
            A = add(A, A)
        check(mul(A, A) == A, "idempotence")
        qs.append(A)
        H = add(H, normsq(A))
    first, second = Z, Z
    for A, B in product(qs, repeat=2):
        check(comm(A, B) == Z, "commuting similarities")
        first = add(first, normsq(mul(A, B)))
        second = add(second, mul(mul(trans(A), comm(A, trans(B))), B))
    check(mul(H, H) == add(first, second), "square expansion")
    check(not t or second != Z, "nontrivial commutator correction")
    check(certify_psd(H) == n-1, "ground dimension")
    check(certify_psd(add(mul(H, H), H, -Q(1, 2))) == n-1, "finite gap")
    return n


def covariance(disconnect=False):
    # 2 by 2 periodic coarse lattice, two cells per side, 16 matched spins.
    # exp(4 beta) = 2. Equal spins contribute weight 2, unequal 1.
    def bond(x, y, direction, cell):
        return 8*(y % 2)+4*(x % 2)+2*direction+cell
    masks = []
    for x, y in product(range(2), repeat=2):
        ring = ([bond(x, y-1, 1, c) for c in (0, 1)] +
                [bond(x, y, 0, c) for c in (0, 1)] +
                [bond(x, y, 1, c) for c in (1, 0)] +
                [bond(x-1, y, 0, c) for c in (1, 0)])
        for a, b in zip(ring, ring[1:]+ring[:1]):
            if not disconnect or a//2 == b//2:
                masks.append((1 << a) | (1 << b))
    den = ef = eg = efg = 0
    for spin in range(1 << 16):
        weight = 1 << sum((spin & mask) in (0, mask) for mask in masks)
        f = 1 if (spin & 12) in (0, 12) else -1
        g = 1 if (spin & 3072) in (0, 3072) else -1
        den += weight
        ef += weight*f
        eg += weight*g
        efg += weight*f*g
    cov = Q(efg*den - ef*eg, den**2)
    check(cov > 0, "strict covariance")
    return cov


def main():
    print("PC-11693 | Partial Result | exact finite checks")
    print("PASS sufficient size for q=6, N=512, w=128: m =", size_certificate())
    print("PASS uniform lower bound from commutator budget =", gap_budget())
    print("PASS S3 covariance and flat plaquette orbit size =", group_checks())
    print("PASS S3 two-square label counts (bulk, corner) =", patch_checks())
    print("PASS joint marginal nonzero entries (S3, split, enclosed) =", fragments())
    print("PASS binary rank entropy identities (bulk and boundary) =", entropy_checks())
    print("PASS end separation and off-diagonal transfer, chunks =", transfer())
    for t in (Q(0), Q(1, 2), Q(1)):
        check(matrices(t) == 8, "matrix dimension")
    print("PASS rational 8x8 path at 0, 1/2, 1: square identity, PSD, kernel")
    print("PASS periodic 16-spin example, covariance =", covariance())
    X = rect(2, 2)
    tests = [
        ("short side", lambda: size_certificate(n=16), "edge error"),
        ("narrow cut", lambda: size_certificate(w=10), "cut error"),
        ("large local error", lambda: gap_budget(z=Q(1, 10**6)), "conjugation error"),
        ("excess overlap", lambda: gap_budget(overlap=100000), "gap budget"),
        ("wrong frame inverse", lambda: group_checks(True), "twisted pair covariance"),
        ("ignored plaquette", lambda: patch_checks(True), "patch flat labels"),
        ("fixed pin slots", lambda: same_marginal(
            X, X | {(2, 1)}, X-{(1, 1)}, S3, True), "joint fragment marginal"),
        ("one-cell buffer", lambda: entropy_checks(True), "A0 identity"),
        ("erased branch", lambda: transfer(erase=True), "coherence decay"),
        ("scaled constraint", lambda: matrices(damage=True), "idempotence"),
        ("removed corner interactions", lambda: covariance(True), "strict covariance"),
    ]
    caught = sum(reject(*test) for test in tests)
    check(caught == len(tests) >= 5, "control count")
    print("PASS", caught, "of", len(tests), "negative controls rejected")
    print("PASS finite checks only. General phase question remains open here.")


if __name__ == "__main__":
    main()
