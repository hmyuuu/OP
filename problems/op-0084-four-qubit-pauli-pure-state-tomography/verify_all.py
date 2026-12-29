#!/usr/bin/env python3
"""Exact verifier for OP-0084:  76 <= m(4) <= 88.

m(4) = least number of four-qubit Pauli strings (identity counted) whose exact
averages identify every pure state.  Python 3 standard library only; every
decision is made in integer or rational arithmetic (no floating point).

  python3 -I -B verify_all.py          (reads certificate.json in this folder)

Part A  upper bound: exact sum-of-squares certificate modulo the 3x3 minors.
Part B  lower bound: three exhaustive three-qubit searches and a counting proof.
Part C  negative controls.  Runs in 1-2 minutes.  Exit code 0 only if every check passes.
"""
import itertools, json, os, random, sys, time
from fractions import Fraction
from math import comb

T0, FAILS = time.time(), 0


def check(name, ok, info=""):
    global FAILS
    FAILS += not ok
    print(("PASS  " if ok else "FAIL  ") + name + (": " + info if info else ""), flush=True)
    return bool(ok)


# ------------------------------------------------------------- Pauli strings
# A string on n qubits is the integer (x << n) | z, first qubit = high bit.
def parse(s):
    x = z = 0
    for c in s:
        x, z = 2 * x + (c in "XY"), 2 * z + (c in "ZY")
        assert c in "IXYZ"
    return (x << len(s)) | z


def label(p, n):
    return "".join("IZXY"[2 * (p >> (n + b) & 1) + (p >> b & 1)] for b in reversed(range(n)))


def anti(p, q, n):
    m = (1 << n) - 1
    return (((p >> n) & q & m).bit_count() + ((q >> n) & p & m).bit_count()) & 1


def lagrangians(n):
    """Maximal commuting groups; entry c of each list has linear coordinate c."""
    out, size = [], 1 << (2 * n)
    A = [[anti(a, b, n) for b in range(size)] for a in range(size)]

    def rec(el, start):
        if len(el) == 1 << n:
            out.append(el)
            return
        inside = set(el)
        for p in range(start, size):
            if p in inside or any(A[p][e] for e in el) or any(p ^ e < p for e in el):
                continue
            rec(el + [e ^ p for e in el], p + 1)

    rec([0], 1)
    return out


# P_p = i^(x.z) X^x Z^z ;  P_p P_q = i^PH[p][q] P_(p^q)      (four qubits)
def phase(p, q, n=4):
    m = (1 << n) - 1
    x, z, u, v = p >> n, p & m, q >> n, q & m
    return ((x & z).bit_count() + (u & v).bit_count() + 2 * (z & u).bit_count()
            - ((x ^ u) & (z ^ v)).bit_count()) % 4


PH = [[phase(p, q) for q in range(256)] for p in range(256)]
AN = [[anti(p, q, 4) for q in range(256)] for p in range(256)]


# =============================================================== Part A
def cubic(g, q1, q2, T, inT, acc, cid):
    """Add to acc(coefficient list) the polynomial
        C(a) = (1/16) sum_{perm s of 3} sgn(s) tr_s(H Q1, H Q2, H Q3),  Q3 = g Q1 Q2,
    for H = sum_{p in T} a_p P_p.  C vanishes whenever rank H <= 2.
    cid[p][q] is the index of the monomial a_p a_q a_(g+p+q)."""
    q3 = g ^ q1 ^ q2
    if inT[q1] and inT[q2] and inT[q3]:
        acc[cid[q1][q2]] += 256
    for a, b, c in ((q1, q2, q3), (q2, q3, q1), (q3, q1, q2)):
        if inT[a]:
            row, bc = cid[a], b ^ c
            for p in T:
                r = p ^ bc
                if inT[r]:                                  # -a_a tr(P_p B P_r C)
                    e = (PH[p][b] + PH[p ^ b][r] + PH[c][c]) % 4    # P_p P_b P_r = +-P_c
                    if e & 1 == 0:
                        acc[row[p]] -= 16 if e == 0 else -16
    # 2 Re tr(P_p Q1 P_q Q2 P_r Q3)/16 over ordered p, q, r in T with p+q+r = g
    q12, h = q1 ^ q2, [0] * 256
    for u in range(256):
        h[u] = PH[u ^ q1][q2] + PH[u ^ q12][u ^ g]
    for p in T:
        e0, ph, row = PH[p][q1], PH[p ^ q1], cid[p]
        for q in T:
            j = row[q]
            if j >= 0:
                e = e0 + ph[q] + h[p ^ q]
                if not e & 1:
                    acc[j] += -2 if e & 2 else 2


def monomial_index(g, T, inT):
    """Monomials a_p a_q a_r, p+q+r = g, all in T; and the table cid."""
    ids, cid = {}, [[-1] * 256 for _ in range(256)]
    for p in T:
        for q in T:
            r = p ^ q ^ g
            if inT[r]:
                k = tuple(sorted((p, q, r)))
                cid[p][q] = ids.setdefault(k, len(ids))
    return ids, cid


def clifford_signs(h):
    """Signs e with  P_p -> e[p] P_h[p]  multiplicative (basis strings get +1)."""
    e = [1] * 256
    for b in range(8):
        g = 1 << b
        for p in range(1, g):
            d = (PH[h[p]][h[g]] - PH[p][g]) % 4
            assert d in (0, 2)
            e[p ^ g] = e[p] * e[g] * (1 if d == 0 else -1)
    return e


def group_closure(gens):
    one = tuple(range(256))
    grp, todo = {one}, [one]
    while todo:
        x = todo.pop()
        for h in gens:
            y = tuple(h[v] for v in x)
            if y not in grp:
                grp.add(y)
                todo.append(y)
    return sorted(grp)


class Classes:
    """Quartic monomials a_p a_q a_r a_s (p+q+r+s = 0) up to the symmetry group.

    key(m) = (representative, sign) with  y(m) = sign * y(representative)  for
    every functional y invariant under the group and under transposition;
    sign 0 means that every such functional vanishes on m."""

    def __init__(self, grp):
        self.g = [(h, clifford_signs(h)) for h in grp]
        self.memo = {}

    def key(self, m):
        m = tuple(sorted(m))
        v = self.memo.get(m)
        if v is None:
            p, q, r, s = m
            best, sg = None, 0
            for h, e in self.g:
                k = tuple(sorted((h[p], h[q], h[r], h[s])))
                c = e[p] * e[q] * e[r] * e[s]
                if best is None or k < best:
                    best, sg = k, c
                elif k == best and c != sg:
                    sg = 0
            if (AN[p][q] + AN[p][r] + AN[q][r]) & 1:      # odd under transposition
                sg = 0
            v = self.memo[m] = (best, sg)
        return v


def bareiss_positive_definite(M):
    """All leading principal minors > 0, by fraction-free elimination."""
    M = [row[:] for row in M]
    n, prev = len(M), 1
    for k in range(n):
        piv = M[k][k]
        if piv <= 0:
            return False
        rk = M[k]
        for i in range(k + 1, n):
            f, ri = rk[i], M[i]                          # symmetric: M[i][k] = M[k][i]
            for j in range(i, n):
                ri[j] = (ri[j] * piv - f * rk[j]) // prev
        prev = piv
    return True


def verify_upper(cert, full=True):
    """Returns (ok, message).  Proof of soundness: proof.md, Section 2."""
    S = [parse(s) for s in cert["strings"]]
    if len(set(S)) != len(S) or 0 not in S or any(len(s) != 4 for s in cert["strings"]):
        return False, "bad string list"
    inS = set(S)
    T = [p for p in range(256) if p not in inS]
    inT = [p not in inS for p in range(256)]
    gens = []
    for images in cert["symmetry_generators"]:
        im, h = [parse(s) for s in images], [0] * 256
        for v in range(256):
            for b in range(8):
                if v >> b & 1:
                    h[v] ^= im[b]
        if sorted(h) != list(range(256)) or any(AN[im[i]][im[j]] != AN[1 << i][1 << j] for i in range(8) for j in range(8)):
            return False, "generator is not symplectic"
        if {h[p] for p in S} != inS:
            return False, "generator does not preserve the set"
        gens.append(tuple(h))
    cl = Classes(group_closure(gens))
    orbit = lambda g: {h[g] for h, _ in cl.g}
    # 1. N(a) = sum c * a_g * C_(g,Q1,Q2)(a), reduced to classes
    N, byg = {}, {}
    for g, q1, q2, c in cert["multipliers"]:
        if type(c) is not int:
            return False, "multiplier not an integer"
        byg.setdefault(parse(g), []).append((parse(q1), parse(q2), c))
    for g, lst in sorted(byg.items()):
        if not inT[g]:
            return False, "multiplier uses a measured string"
        ids, cid = monomial_index(g, T, inT)
        tot = [0] * len(ids)
        for q1, q2, c in lst:
            acc = [0] * len(ids)
            cubic(g, q1, q2, T, inT, acc, cid)
            for i, v in enumerate(acc):
                if v:
                    tot[i] += c * v
        for m, v in zip(ids, tot):
            if v:
                k, s = cl.key(m + (g,))
                if s:
                    N[k] = N.get(k, 0) + s * v
    # 2. Gram blocks
    blocks, seen = [], set()
    for b in cert["gram"]:
        g, par = parse(b["g"]), b["anticommuting"]
        if g == 0:
            pairs = [(p, p) for p in T]
        else:
            pairs = [(p, p ^ g) for p in T if p < p ^ g and inT[p ^ g] and AN[p][g] == par]
        if (g, par) in seen or not pairs:
            return False, "repeated or empty block"
        seen.add((g, par))
        n = len(pairs)
        up = b["upper"]
        if len(up) != n * (n + 1) // 2 or any(type(v) is not int for v in up):
            return False, "bad block size"
        it, M = iter(up), [[0] * n for _ in range(n)]
        for i in range(n):
            for j in range(i, n):
                M[i][j] = M[j][i] = next(it)
        K = [[cl.key(pairs[i] + pairs[j]) for j in range(n)] for i in range(n)]
        blocks.append((len(orbit(g)), M, K))
    if (0, 0) not in seen:
        return False, "block of squares is missing"
    # 3. class sums of the Gram form and number of entries per class
    G, D = {}, {}
    for w, M, K in blocks:
        for row, kr in zip(M, K):
            for v, (k, s) in zip(row, kr):
                if s:
                    G[k] = G.get(k, 0) + w * s * v
                    D[k] = D.get(k, 0) + w
    if any(k not in D for k in N):
        return False, "monomial without Gram entry"
    E = {k: Fraction(N.get(k, 0) - G[k], D[k]) for k in D}    # exact correction
    # 4. M + E is positive definite in every block:  M - delta > 0, |E|_inf <= delta
    worst = 0
    for w, M, K in blocks:
        n = len(M)
        delta = max(sum(abs(E[k]) for k, s in kr if s) for kr in K)
        delta = -((-delta.numerator) // delta.denominator)
        worst = max(worst, delta)
        if not bareiss_positive_definite([[M[i][j] - (delta if i == j else 0) for j in range(n)] for i in range(n)]):
            return False, "a Gram block is not positive definite"
    return True, "%d strings, group of order %d, %d relations, %d classes, %d blocks (largest %d), correction %d" % (
        len(S), len(cl.g), len(cert["multipliers"]), len(D), len(blocks), max(len(b[1]) for b in blocks), worst)


def test_relation(rng, rank, wrong=False):
    """Direct evaluation of C at H = sum of `rank` integer rank-one matrices."""
    n, R = 16, range(16)
    H = [[0] * n for _ in R]
    for s in range(rank):
        u = [complex(rng.randint(-2, 2), rng.randint(-2, 2)) for _ in R]
        for i in R:
            for j in R:
                H[i][j] += (-1) ** s * u[i] * u[j].conjugate()
    a = []                                              # 16 a_p = tr(H P_p), small exact integers
    for p in range(256):
        x, z = p >> 4, p & 15
        t = sum(H[b][b ^ x] * (-1) ** (b & z).bit_count() for b in R) * (1, 1j, -1, -1j)[(x & z).bit_count() % 4]
        assert t.imag == 0
        a.append(int(t.real))
    T, inT = list(range(256)), [True] * 256
    g, q1, q2 = (rng.randrange(1, 256) for _ in range(3))
    ids, cid = monomial_index(g, T, inT)
    acc = [0] * len(ids)
    cubic(g, q1, q2, T, inT, acc, cid)
    if wrong:
        acc[0] += 1
        a = [v or 1 for v in a]
    return sum(c * a[p] * a[q] * a[r] for (p, q, r), c in zip(ids, acc))


def part_a(cert):
    print("== A. Upper bound: 88 strings identify every pure state")
    rng = random.Random(84)
    check("cubic relations vanish exactly on random rank-two integer matrices",
          all(test_relation(rng, 2) == 0 for _ in range(6)))
    check("they do not vanish on random rank-three matrices", any(test_relation(rng, 3) for _ in range(6)))
    ok, info = verify_upper(cert)
    check("exact certificate, so m(4) <= 88", ok and len(cert["strings"]) == 88, info)


# =============================================================== Part B
L3 = lagrangians(3)
PLANES = [[v - 1 for v in L[1:]] for L in L3]           # coordinate c = position + 1
ANTI3 = [[anti(a, b, 3) for b in range(1, 64)] for a in range(1, 64)]
ON = [[i for i, L in enumerate(PLANES) if x in L] for x in range(63)]


def transvection(a, v, n):
    return v ^ a if anti(a, v, n) else v


def three_qubit_symmetry():
    """The transvections act transitively on (plane, ordered basis) pairs."""
    A = [[transvection(a, v, 3) for v in range(64)] for a in range(1, 64)]
    start = (L3[0][1], L3[0][2], L3[0][4])
    seen, todo = {start}, [start]
    while todo:
        t = todo.pop()
        for h in A:
            u = (h[t[0]], h[t[1]], h[t[2]])
            if u not in seen:
                seen.add(u)
                todo.append(u)
    return len(seen) == 135 * 168


def spreads():
    """Partitions of the 63 strings into 9 planes: the orbit of one of them."""
    index = {frozenset(L): i for i, L in enumerate(L3)}

    def first(chosen, cov):
        if len(cov) == 63:
            return chosen
        p = min(set(range(63)) - cov)
        for i in ON[p]:
            if not cov & set(PLANES[i]):
                r = first(chosen + [i], cov | set(PLANES[i]))
                if r:
                    return r

    act = [[index[frozenset(transvection(a, v, 3) for v in L)] for L in L3] for a in range(1, 64)]
    s = tuple(sorted(first([], set())))
    seen, todo = {s}, [s]
    while todo:
        t = todo.pop()
        for h in act:
            u = tuple(sorted(h[i] for i in t))
            if u not in seen:
                seen.add(u)
                todo.append(u)
    return sorted(seen)


def low_degree(R):
    """Number of strings in R that commute with at most 10 other strings of R."""
    return sum(sum(not ANTI3[a][b] for b in R) - 1 <= 10 for a in R)


def search_generating(cap, SP, wanted):
    """Goes through all sets of at most `cap` three-qubit strings that generate
    every commuting group and that meet plane 0 exactly in a fixed basis; stops at
    the first one with wanted(set).  Returns (found, nodes, number of sets by size).
    Domains: 1 = out, 2 = in, 3 = open."""
    pats = [m for m in range(128)
            if all(any(m >> j & 1 and ((j + 1) & h).bit_count() & 1 for j in range(7)) for h in range(1, 8))]
    memo = {}

    def local(key, ub):
        """(least size, number of patterns, new domains) for one plane."""
        r = memo.get((key, ub))
        if r is None:
            size, cnt, un = 9, 0, [0] * 7
            for m in pats:
                if m.bit_count() <= ub and all(key[j] >> (m >> j & 1) & 1 for j in range(7)):
                    size, cnt = min(size, m.bit_count()), cnt + 1
                    for j in range(7):
                        un[j] |= 1 << (m >> j & 1)
            r = memo[key, ub] = (size, cnt, tuple(un))
        return r

    SON = [[i for i, s in enumerate(SP) if p in s] for p in range(135)]

    def propagate(dom, low, up, num, tot, dirty):
        while dirty:
            changed = False
            while dirty:
                p = dirty.pop()
                L = PLANES[p]
                key = tuple([dom[x] for x in L])
                size, cnt, un = local(key, up[p])
                if not cnt:
                    return False
                num[p] = cnt
                if size > low[p]:
                    d = size - low[p]
                    low[p] = size
                    changed = True
                    for s in SON[p]:
                        tot[s] += d
                        if tot[s] > cap:
                            return False
                if un != key:
                    for x, a, b in zip(L, key, un):
                        if a != b:
                            dom[x] = b
                            dirty.update(ON[x])
            if changed:
                for p in range(135):
                    u = cap - max([tot[s] for s in SON[p]]) + low[p]
                    if u < up[p]:
                        up[p] = u
                        dirty.add(p)
        return True

    nodes, sizes = 0, {}

    def rec(dom, low, up, num, tot):
        nonlocal nodes
        nodes += 1
        best, bx = -1.0, None
        inv = [1.0 / c for c in num]                    # only guides the branching order
        for x in range(63):
            if dom[x] == 3:
                w = sum([inv[p] for p in ON[x]])
                if w > best:
                    best, bx = w, x
        if bx is None:
            R = [x for x in range(63) if dom[x] == 2]
            sizes[len(R)] = sizes.get(len(R), 0) + 1
            return wanted(R)
        for v in (1, 2):
            st = (dom[:], low[:], up[:], num[:], tot[:])
            st[0][bx] = v
            if propagate(*st, set(ON[bx])) and rec(*st):
                return True
        return False

    dom = [3] * 63                                      # root: plane 0 holds exactly a basis
    for j in range(7):
        dom[PLANES[0][j]] = 2 if j + 1 in (1, 2, 4) else 1
    st = (dom, [0] * 135, [7] * 135, [1] * 135, [0] * len(SP))
    found = propagate(*st, set(range(135))) and rec(*st)
    return found, nodes, sizes


def search_hitting(size):
    """Is there a set of `size` three-qubit strings anticommuting with a = IIZ that
    meets every block L \\ a^perp (L a maximal commuting group without a)?"""
    a = 1
    bl = [sum(1 << v for v in L if anti(a, v, 3)) for L in L3 if a not in L]
    pts = [v for v in range(64) if anti(a, v, 3)]
    assert len(bl) == 120 and all(b.bit_count() == 4 for b in bl)
    thru = {v: sum(1 << i for i, b in enumerate(bl) if b >> v & 1) for v in pts}
    assert all(m.bit_count() == 15 for m in thru.values())
    nodes = 0

    def rec(unhit, banned, left):
        nonlocal nodes
        nodes += 1
        if not unhit:
            return True
        if unhit.bit_count() > 15 * left:
            return False
        best = None
        t = unhit
        while t:                                        # block with fewest allowed strings
            i = (t & -t).bit_length() - 1
            t &= t - 1
            f = bl[i] & ~banned
            if best is None or f.bit_count() < best.bit_count():
                best = f
        while best:
            v = (best & -best).bit_length() - 1
            best &= best - 1
            if rec(unhit & ~thru[v], banned, left - 1):
                return True
            banned |= 1 << v
        return False

    return rec((1 << 120) - 1, 0, size), nodes


def search_equality(lifts=True):
    """x: 63 strings -> {0,1,2} with sum 4 on each plane, local patterns allowed by
    proof.md Lemma 5, and (if lifts) the linear system for the lifts mod 2.
    Returns (found, nodes)."""
    pats = []
    for m in itertools.product(range(3), repeat=7):
        if sum(m) != 4 or m.count(2) > 1:
            continue
        supp = [j + 1 for j in range(7) if m[j]]
        if len(supp) == 3 and supp[0] ^ supp[1] ^ supp[2] == 0:
            continue
        eq = None                                       # positions whose lift sum must be 1
        if len(supp) == 4:
            t = supp[0] ^ supp[1] ^ supp[2] ^ supp[3]
            eq = tuple(c - 1 for c in supp if t == 0 or c != t)
        pats.append((m, eq))
    assert len(pats) == 35 + 84
    memo = {}

    def local(key):
        r = memo.get(key)
        if r is None:
            cnt, un, eq = 0, [0] * 7, None
            for m, e in pats:
                if all(key[j] >> m[j] & 1 for j in range(7)):
                    cnt, eq = cnt + 1, e
                    for j in range(7):
                        un[j] |= 1 << m[j]
            r = memo[key] = (cnt, tuple(un), eq if cnt == 1 else None)
        return r

    def propagate(dom, num, piv, used, dirty):
        while dirty:
            p = dirty.pop()
            L = PLANES[p]
            key = tuple([dom[x] for x in L])
            cnt, un, eq = local(key)
            if not cnt:
                return False
            num[p] = cnt
            if un != key:
                for x, a, b in zip(L, key, un):
                    if a != b:
                        dom[x] = b
                        dirty.update(ON[x])
            if lifts and eq is not None and p not in used:
                used.add(p)
                v = 1 << 63                             # bit 63 = right-hand side
                for j in eq:
                    v ^= 1 << L[j]
                while v & ((1 << 63) - 1):
                    low = v & -v
                    if low not in piv:
                        piv[low] = v
                        break
                    v ^= piv[low]
                else:
                    if v:
                        return False
        return True

    nodes = 0

    def rec(dom, num, piv, used):
        nonlocal nodes
        nodes += 1
        best, bx = -1.0, None
        inv = [1.0 / c for c in num]
        for x in range(63):
            if dom[x] & (dom[x] - 1):
                w = sum([inv[p] for p in ON[x]])
                if w > best:
                    best, bx = w, x
        if bx is None:
            return True
        for v in (1, 2, 4):
            if dom[bx] & v:
                st = (dom[:], num[:], dict(piv), set(used))
                st[0][bx] = v
                if propagate(*st, set(ON[bx])) and rec(*st):
                    return True
        return False

    # Root cases for plane 0.  Once "one string counted twice" is excluded, no
    # value 2 occurs anywhere, so the other cases use the values 0 and 1 only.
    for fixed, free in (({1: 2, 2: 1, 4: 1}, 7), ({1: 1, 2: 1, 4: 1, 7: 1}, 3), ({1: 1, 2: 1, 3: 1, 4: 1}, 3)):
        dom = [free] * 63
        for j in range(7):
            dom[PLANES[0][j]] = 1 << fixed.get(j + 1, 0)
        st = (dom, [1] * 135, {}, set())
        if propagate(*st, set(range(135))) and rec(*st):
            return True, nodes
    return False, nodes


def part_b():
    print("== B. Lower bound: 75 strings (identity included) never suffice")
    n4 = lagrangians(4)
    check("maximal commuting groups: 135 for three qubits, 2295 for four", (len(L3), len(n4)) == (135, 2295))
    cov = [0] * 256
    pairs = [[0] * 256 for _ in range(256)]
    for L in n4:
        for p in L:
            cov[p] += 1
            for q in L:
                pairs[p][q] += 1
    check("each string lies in 135 groups, each commuting pair in 15",
          set(cov[1:]) == {135} and {pairs[a][b] for a in range(1, 256) for b in range(1, 256) if a != b and not AN[a][b]} == {15})
    row = [sum(1 << b for b in range(1, 256) if b != a and not AN[a][b]) for a in range(256)]
    check("commutation graph: A^2 = 63 I - 2 A + 63 J",
          all((row[a] & row[b]).bit_count() == (126 if a == b else 63 - 2 * (row[a] >> b & 1))
              for a in range(1, 256) for b in range(1, 256)))
    check("three qubits: symmetry is transitive on (group, ordered basis)", three_qubit_symmetry())
    SP = spreads()
    check("three qubits: partitions into 9 groups", all(sorted(x for p in s for x in PLANES[p]) == list(range(63)) for s in SP),
          "%d used" % len(SP))
    # A set of at most 31 strings meets some group in 3 strings, since 15*31 < 4*135.
    found, nodes, sizes = search_generating(31, SP, lambda R: len(R) < 30 or low_degree(R) < (2 if len(R) == 30 else 1))
    check("Lemma 4: a three-qubit set that generates every commuting group has at least 30 strings; "
          "if it has 30 (31), then at least two (one) of them commute with at most 10 others",
          not found and min(sizes) == 30, "exhaustive, %d nodes, sets by size %s" % (nodes, dict(sorted(sizes.items()))))
    found, nodes = search_equality()
    check("Lemma 5: N(a) = 36 is impossible for an omitted string a", not found, "exhaustive, %d nodes" % nodes)
    # N(a) >= 32 for measured a when s <= 74 (N(a) = 30 first, then N(a) = 31)
    check("Lemma 6: arithmetic for s <= 74", all(
        31 + 31 + 37 > s + 2 * (2 + 10) and 32 + 32 + 37 > s + 2 * (2 + 11) for s in range(75)))
    found, nodes = search_hitting(10)
    check("Lemma 7: no 10 strings anticommuting with a meet all 120 blocks", not found, "exhaustive, %d nodes" % nodes)
    check("Lemma 7: 22 anticommuting strings are impossible", 2 * 22 ** 2 < 128 * 22)
    kin, kout, mu = 32, 37, 23
    s0 = next(s for s in range(256) if 126 * s >= kin * s + kout * (255 - s))
    check("degree sum: at least 73 non-identity strings", s0 == 73)
    for s in (73, 74):
        ex = 126 * s - kin * s - kout * (255 - s)           # sum of all e(a)
        # required value of  sum_out e^2 + sum_in (e^2 - 8 e)
        need = 63 * s - 2 * kin * s + 63 * s * s - kin ** 2 * s - kout ** 2 * (255 - s) - 2 * kout * ex
        top_out, top_in = s - mu - kout, s - 1 - mu - kin
        if s % 2:                                           # e^2 <= top_out e
            assert top_in - 8 <= top_out
            most = top_out * ex
        else:                                               # e odd on 127 or on all 255 strings
            c = top_out + 1                                 # chord: e^2 <= 1 + c (e - 1), 1 <= e <= top_out
            assert all(e * e - 8 * e <= min(1 + c * (e - 1), c * e) for e in range(1, top_in + 1))
            assert all(e * e <= min(1 + c * (e - 1), c * e) for e in range(1, top_out + 1))
            most = max(k + c * (ex - k) for k in (127, 255) if k <= ex)
        check("%d non-identity strings are impossible" % s, most < need,
              "total excess %d, second moment needs %d, at most %d" % (ex, need, most))
    print("      so m(4) >= 76")
    return SP


# =============================================================== Part C
def ambiguous_pair(S, L):
    """If S misses a coset of L, two exact joint eigenstates with equal data."""
    signs = {0: (0, 1)}
    for i in range(4):
        g = L[1 << i]
        for p, (c, s) in list(signs.items()):
            signs[p ^ g] = (c | 1 << i, s * (1 if PH[p][g] == 0 else -1))
    for h in range(1, 16):
        if not any((c & h).bit_count() & 1 for p, (c, _) in signs.items() if p in S):
            break
    else:
        return None
    mats = []
    for flip in (0, 1):
        M = [[0] * 16 for _ in range(16)]
        for p, (c, s) in signs.items():
            x, z = p >> 4, p & 15
            t = -s if flip and (c & h).bit_count() & 1 else s
            for b in range(16):
                M[b ^ x][b] += t * (1, 1j, -1, -1j)[(x & z).bit_count() % 4] * (-1) ** (b & z).bit_count()
        mats.append(M)
    R = range(16)
    ok = mats[0] != mats[1]
    for M in mats:                                      # M = 16 rho,  rho^2 = rho, tr rho = 1
        ok &= sum(M[i][i] for i in R) == 16
        ok &= all(sum(M[i][k] * M[k][j] for k in R) == 16 * M[i][j] for i in R for j in R)

    def data(M, p):
        x, z = p >> 4, p & 15
        return sum(M[b][b ^ x] * (-1) ** (b & z).bit_count() for b in R) * (1, 1j, -1, -1j)[(x & z).bit_count() % 4]

    return ok and all(data(mats[0], p) == data(mats[1], p) for p in S)


def part_c(cert, SP):
    print("== C. Negative controls")
    S = {parse(s) for s in cert["strings"]}
    n4 = lagrangians(4)
    miss = lambda U: next((L for L in n4 if any(all(L[c] not in U for c in range(16) if (c & h).bit_count() & 1)
                                                for h in range(1, 16))), None)
    check("the 88 strings generate every commuting group", miss(S) is None)
    drop = [miss(S - {p}) for p in sorted(S - {0})]
    check("no string can be dropped: each of the 87 smaller sets has an exact ambiguous pair",
          all(L is not None and ambiguous_pair(S - {p}, L) for p, L in zip(sorted(S - {0}), drop)))
    check("a deliberately wrong relation does not vanish on rank two", test_relation(random.Random(5), 2, wrong=True) != 0)
    bad = json.loads(json.dumps(cert))
    bad["multipliers"][0][3] += 5000
    ok, info = verify_upper(bad)
    check("certificate with one altered multiplier is rejected", not ok, info)
    bad = json.loads(json.dumps(cert))
    bad["gram"][3]["upper"][0] *= -1
    ok, info = verify_upper(bad)
    check("certificate with one altered Gram entry is rejected", not ok, info)
    bad = json.loads(json.dumps(cert))
    bad["strings"].remove(label(sorted(S)[1], 4))
    ok, info = verify_upper(bad)
    check("certificate for a set with one string removed is rejected", not ok, info)
    bad = json.loads(json.dumps(cert))
    bad["symmetry_generators"][0][0] = "XXXX"
    ok, info = verify_upper(bad)
    check("certificate with a false symmetry is rejected", not ok, info)
    found, nodes, _ = search_generating(30, SP, lambda R: True)
    check("search of Lemma 4 does find a set when 30 strings are allowed", found, "%d nodes" % nodes)
    found, nodes, _ = search_generating(31, SP, lambda R: low_degree(R) < 2)
    check("Lemma 4 is sharp: some 31-string set has fewer than two such strings", found, "%d nodes" % nodes)
    found, nodes = search_hitting(11)
    check("search of Lemma 7 does find a set when 11 strings are allowed", found, "%d nodes" % nodes)
    found, nodes = search_equality(lifts=False)
    check("search of Lemma 5 does find solutions when the lift equations are dropped", found, "%d nodes" % nodes)
    check("the arithmetic of Lemma 6 fails at s = 75 (honest limit)", not 31 + 31 + 37 > 75 + 2 * (2 + 10))


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "certificate.json")) as fh:
        CERT = json.load(fh)
    part_a(CERT)
    print("      [%.0f s]" % (time.time() - T0), file=sys.stderr)
    spread_list = part_b()
    print("      [%.0f s]" % (time.time() - T0), file=sys.stderr)
    part_c(CERT, spread_list)
    print("      [%.0f s]" % (time.time() - T0), file=sys.stderr)
    print("PROVED: 76 <= m(4) <= 88.  Not decided here: whether 87 or fewer strings can suffice.")
    print("RESULT:", "ALL CHECKS PASSED" if not FAILS else "%d CHECK(S) FAILED" % FAILS)
    sys.exit(1 if FAILS else 0)
