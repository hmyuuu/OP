#!/usr/bin/env python3
"""Exact verifier for the solution of OP-0081 (see proof.md).

    python3 -I -B verify_all.py        exit code 0 if and only if every check passes

Python 3 standard library only. All accepted statements use integer or rational arithmetic; floats only appear in printed text.
Result: E_k = B_k for k = 2,4,...,14 and E_16 > B_16, so k_* = 16.
Sites of a support are the bits of an integer mask. Contents:
  T1 explicit states   T2 brute-force tests of the proof steps   T3 certificates
  T4 negative controls   T5 all tilings by GHZ blocks
"""
import base64
import itertools
import json
import random
import sys
import zlib
from fractions import Fraction as F
from math import comb, gcd, isqrt


def pc(x):
    return bin(x).count("1")


def bits(x):
    return [i for i in range(x.bit_length()) if x >> i & 1]


def mirror(x, length):
    return int(format(x, "0%db" % length)[::-1], 2)


def lcm(a, b):
    return a // gcd(a, b) * b


# ------------------------------------------------------------------ pair types

def key(a, b, c, d):
    """Type of an unordered pair of strings {P, Q}, up to translation and reflection.
    a = sites where only Q acts, b = sites where only P acts,
    c = sites where both act with the same letter, d = sites with two different letters."""
    al = a | b | c | d
    lo = (al & -al).bit_length() - 1
    a, b, c, d = a >> lo, b >> lo, c >> lo, d >> lo
    n = al.bit_length() - lo
    k1 = (min(a, b), max(a, b), c, d)
    a, b, c, d = (mirror(v, n) for v in (a, b, c, d))
    return min(k1, (min(a, b), max(a, b), c, d))


def spread(mask):
    """All subsets of mask; bit t of the list index is the t-th site of mask."""
    out = [0]
    for s in bits(mask):
        out += [v | 1 << s for v in out]
    return out


class Certificate:
    """The matrix Z of the proof. Rows: identity, all windows, all translates of the extra supports."""

    def __init__(self, data):
        self.k = k = data["k"]
        self.sup = [(1 << k) - 1] + list(data["family"])
        if any(U & 1 == 0 or mirror(U, U.bit_length()) not in self.sup or pc(U) % 2 or U.bit_length() > k + 2 for U in self.sup) \
                or len(set(self.sup)) != len(self.sup):
            raise ValueError("the list of supports must be mirror symmetric, with distinct even sets that start at site 0 and span <= k+2 sites")
        self.len = [U.bit_length() for U in self.sup]
        listed = {tuple(q) for q, _ in data["even"]}
        self.pairs = {}
        allkeys = set()
        for i, U0 in enumerate(self.sup):
            for j, V0 in enumerate(self.sup):
                for s in range(-self.len[j] - k, self.len[i] + k + 1):
                    U, V = U0 << 3 * k, V0 << (3 * k + s)
                    if not U & V and key(V, U, 0, 0) not in listed:
                        continue            # disjoint pairs enter only if the certificate lists them
                    ks = [key(V & ~U, U & ~V, U & V & ~D, D) for D in spread(U & V)]
                    self.pairs[i, j, s] = ([x - 3 * k for x in bits(U & V)], 3 ** (pc(U ^ V) // 2), ks)
                    allkeys.update(ks)
        odd = sorted(q for q in allkeys if pc(q[3]) % 2)
        if len(odd) != len(data["odd"]):
            raise ValueError("wrong number of parameters")
        self.odd_keys = odd
        val = [F(v, 2 ** data["m"]) for v in data["odd"]]
        for i, v in data["odd_exact"]:
            val[i] = F(v)
        self.z = {q: v / (3 ** (pc(q[0] | q[1]) // 2) * 2 ** pc(q[3])) for q, v in zip(odd, val)}
        for q, v in data["even"]:
            q = tuple(q)
            if q not in allkeys or pc(q[3]) % 2 or q in self.z:
                raise ValueError("bad even entry")
            self.z[q] = F(v)
        self.allkeys = allkeys
        self.diag = [self.z.get(key(0, 0, U, 0), F(0)) for U in self.sup]
        # u_U = - Z[I, P] for P with support U.  Z[P,P] - 2 u_U = -1 (window) or 0 (extra row)
        self.u = [(d + (1 if i == 0 else 0)) / 2 for i, d in enumerate(self.diag)]
        self.den = 1
        for v in self.z.values():
            self.den = lcm(self.den, v.denominator)
        self.tables = {t: self.transform(t) for t in self.pairs}

    def transform(self, t):
        """K_S[U,V] * den for all S inside the overlap (list index = S)."""
        _, f, ks = self.pairs[t]
        a = [0] * len(ks)
        for i, q in enumerate(ks):
            v = self.z.get(q)
            if v:
                a[i] = v.numerator * (self.den // v.denominator) * f
        step = 1
        while step < len(a):
            for i in range(0, len(a), 2 * step):
                for r in range(i, i + step):
                    x, y = a[r], a[r + step]
                    a[r], a[r + step] = x + 2 * y, x - y
            step *= 2
        return a

    def entry(self, S, row1, row2):
        """row = (support index, position). S = site mask with minimum 0."""
        (i, a), (j, b) = row1, row2
        t = (i, j, b - a)
        idx = 0
        for n, x in enumerate(self.pairs[t][0]):
            if x + a >= 0 and S >> (x + a) & 1:
                idx |= 1 << n
        return self.tables[t][idx]

    # -------------------------------------------------- condition 1: linear identities

    def is_row(self, U):
        return U != 0 and U >> ((U & -U).bit_length() - 1) in self.sup

    def zval(self, a, b, c, d):
        """Z for a pair (P,Q). Zero if one of the two is not a row or if the type is not listed."""
        if not self.is_row(a | c | d) or not self.is_row(b | c | d):
            return F(0)
        return self.z.get(key(a, b, c, d), F(0))

    def check_identities(self):
        for q in self.allkeys:
            a, b, c, d = q
            if pc(d) % 2 or (a == 0 and b == 0 and d == 0):
                continue
            if self.zval(a, b, c, d) + self.zval(a, c, b, d) + self.zval(c, b, a, d) != 0:
                return False
        return True

    # -------------------------------------------------- condition 2: blocks for nonempty S

    def sectors(self):
        seen = set()
        for U in self.sup:
            for S in spread(U):
                if S:
                    S >>= (S & -S).bit_length() - 1
                    S = min(S, mirror(S, S.bit_length()))
                    if S not in seen:
                        seen.add(S)
                        yield S

    def rows_containing(self, S):
        return [(i, a) for i, U in enumerate(self.sup) for a in range(1 - self.len[i], 1)
                if all(U >> (x - a) & 1 for x in bits(S))]

    def check_blocks(self):
        n = 0
        for S in self.sectors():
            rows = self.rows_containing(S)
            m = [[0] * len(rows) for _ in rows]
            for i in range(len(rows)):
                for j in range(i, len(rows)):
                    m[i][j] = m[j][i] = self.entry(S, rows[i], rows[j])
            if not psd_int(m):
                return False, S
            n += 1
        return True, n

    # -------------------------------------------------- condition 3: empty S, all momenta

    def real_basis(self):
        """Symmetric supports U; for a mirror pair the vectors U+U' and i(U-U'). Entries are (support, power of i, sign)."""
        out = []
        for i, U in enumerate(self.sup):
            j = self.sup.index(mirror(U, U.bit_length()))
            if i == j:
                out.append([(i, 0, 1)])
            elif i < j:
                out += [[(i, 0, 1), (j, 0, 1)], [(i, 1, 1), (j, 1, -1)]]
        return out

    def momentum_polys(self):
        """The real symmetric form of den * Zhat(w) * (1+t^2)^m as polynomials in x = 1 - t, with t = tan(w/4)."""
        basis = self.real_basis()
        r = len(self.sup)
        twist = {q: 2 * q[2] + self.len[q[1]] - self.len[q[0]] for q in self.pairs}
        m = max(abs(t) for t in twist.values())
        # exp(i n w/2) (1+t^2)^m = (1+it)^(2n) (1+t^2)^(m-n) for n >= 0
        plus, wave = [(1, 0)], {}
        for n in range(m + 1):
            p = plus
            for _ in range(m - n):
                p = gauss_mul(p, [(1, 0), (0, 0), (1, 0)])
            re, im = shift_poly([x for x, _ in p]), shift_poly([y for _, y in p])
            wave[n], wave[-n] = (re, im), (re, [-y for y in im])
            plus = gauss_mul(plus, [(1, 0), (0, 2), (-1, 0)])
        by = {}
        for (i, j, s), t in twist.items():
            by.setdefault((i, j), []).append((t, self.tables[i, j, s][0]))
        P = [[None] * r for _ in range(r)]
        for a in range(r):
            for b in range(r):
                acc = {}
                for i, pi, si in basis[a]:
                    for j, pj, sj in basis[b]:
                        ph = (pj - pi) % 4              # conj(i^pi) i^pj
                        for t, v in by.get((i, j), []):
                            acc[t, ph] = acc.get((t, ph), 0) + si * sj * v
                re, im = [0] * (2 * m + 1), [0] * (2 * m + 1)
                for (t, ph), v in acc.items():
                    if v:
                        x, y = wave[t]
                        # i^ph (x + iy)
                        x, y, sg = ((x, y, (1, 1)), (y, x, (-1, 1)), (x, y, (-1, -1)), (y, x, (1, -1)))[ph]
                        for n in range(2 * m + 1):
                            re[n] += sg[0] * v * x[n]
                            im[n] += sg[1] * v * y[n]
                if any(im):
                    return None, basis
                P[a][b] = re
        return P, basis

    def check_zero_momentum(self):
        """The block w = 0 together with the identity row."""
        r = len(self.sup)
        z0 = [[0] * r for _ in range(r)]
        for (i, j, s), tab in self.tables.items():
            z0[i][j] += tab[0]
        z0 = [[F(x, self.den) for x in row] for row in z0]
        uh = [3 ** (pc(U) // 2) * u for U, u in zip(self.sup, self.u)]
        m = [[self.bound] + [-x for x in uh]] + [[-uh[i]] + z0[i] for i in range(r)]
        return psd(m)

    def check_momentum(self):
        P, basis = self.momentum_polys()
        r = len(self.sup)
        if P is None or any(P[i][j] != P[j][i] for i in range(r) for j in range(i)):
            return False, "not real symmetric"
        # new basis: first vector is the Bell-pair vector at w = pi
        wp = []
        for vec in basis:
            U = self.sup[vec[0][0]]
            wp.append((-1) ** ((U.bit_length() - 2) // 2) if bell_aligned(U) and vec[0][1] == 0 else 0)
        n1 = len(P[0][0])
        top = [[sum(wp[a] * P[a][b][n] for a in range(r) if wp[a]) for n in range(n1)] for b in range(r)]
        corner = [sum(wp[b] * top[b][n] for b in range(r)) for n in range(n1)]
        Q = [[corner] + top[1:]] + [[top[i]] + [P[i][j] for j in range(1, r)] for i in range(1, r)]
        if corner[0] or corner[1] or any(top[j][0] for j in range(1, r)):
            return False, "no Bell zero at momentum pi"
        for j in range(r):
            for i in range(r):
                cut = (i == 0) + (j == 0)
                Q[i][j] = Q[i][j][cut:] + [0] * cut
        return psd_on_unit_interval(Q)

    def check(self, bound):
        self.bound = F(bound)
        if not self.check_identities():
            return False, "linear identities fail"
        if not self.check_zero_momentum():
            return False, "zero-momentum matrix is not positive"
        ok, info = self.check_blocks()
        if not ok:
            return False, "block S=%s is not positive" % bin(info)
        ok, info2 = self.check_momentum()
        if not ok:
            return False, "momentum condition fails (%s)" % info2
        return True, "%d parameters, %d blocks, %d momentum intervals" % (len(self.z), info, info2)


def bell_aligned(U):
    return all(U >> i & 3 in (0, 3) for i in range(0, U.bit_length(), 2))


def psd(m):
    """Exact test: symmetric rational matrix >= 0, by elimination."""
    m = [list(r) for r in m]
    while m:
        p = m[0][0]
        if p < 0:
            return False
        if p == 0:
            if any(m[0]):
                return False
            m = [r[1:] for r in m[1:]]
            continue
        if all(type(x) is int for r in m for x in r):
            new = [[p * m[i][j] - m[i][0] * m[0][j] for j in range(1, len(m))] for i in range(1, len(m))]
            g = 0
            for r in new:
                for x in r:
                    g = gcd(g, x)
            m = [[x // g for x in r] for r in new] if g > 1 else new
        else:
            m = [[m[i][j] - F(m[i][0] * m[0][j]) / p for j in range(1, len(m))] for i in range(1, len(m))]
    return True


def psd_fast(m, s=72):
    """Sufficient exact test for an integer matrix, without growth of the numbers.
    1. Congruence with powers of 2 and rounding: |M' - E M E| <= 1 in every entry, E diagonal.
    2. Integer L from Cholesky steps on M' - delta I. L is only a guess; its quality is not trusted.
    3. If M' - L L^T has every diagonal entry >= sum of |off-diagonal entries| + n, then E M E >= 0, so M >= 0."""
    n = len(m)
    e = []
    for i in range(n):
        if m[i][i] <= 0:
            return False
        e.append(s - (m[i][i].bit_length() + 1) // 2)
    w = [[m[i][j] << e[i] + e[j] if e[i] + e[j] >= 0 else m[i][j] >> -e[i] - e[j] for j in range(i + 1)] for i in range(n)]
    delta = n << s + 3
    L = []
    for i in range(n):
        row = []
        for j in range(i + 1):
            Lj = L[j] if j < i else row
            v = w[i][j] - sum(x * y for x, y in zip(row, Lj))
            if i == j:
                v -= delta
                if v <= 0:
                    return False
                row.append(isqrt(v))
            else:
                row.append(v // Lj[j])
        L.append(row)
    off = [n] * n
    diag = [0] * n
    for i in range(n):
        for j in range(i + 1):
            r = w[i][j] - sum(x * y for x, y in zip(L[i], L[j]))
            if i == j:
                diag[i] = r
            else:
                off[i] += abs(r)
                off[j] += abs(r)
    return all(d >= o for d, o in zip(diag, off))


def psd_int(m):
    return psd_fast(m) or psd(m)


def gauss_mul(p, q):
    """Product of polynomials with Gaussian integer coefficients (re, im)."""
    out = [(0, 0)] * (len(p) + len(q) - 1)
    for i, (a, b) in enumerate(p):
        for j, (c, d) in enumerate(q):
            x, y = out[i + j]
            out[i + j] = (x + a * c - b * d, y + a * d + b * c)
    return out


def shift_poly(p):
    """Coefficients of p(1 - x)."""
    out = [0] * len(p)
    for n, a in enumerate(p):
        for j in range(n + 1):
            out[j] += a * comb(n, j) * (-1) ** j
    return out


def psd_on_unit_interval(Q, depth=30):
    """Q[i][j] = integer coefficients in x. Bernstein control matrices >= 0 imply Q(x) >= 0 on [0,1].
    Only the lower triangle is stored. Large matrices use the sufficient test psd_fast only."""
    r = len(Q)
    n = len(Q[0][0]) - 1
    while n > 0 and all(Q[a][b][n] == 0 for a in range(r) for b in range(r)):
        n -= 1
    L = 1
    for i in range(n + 1):
        L = lcm(L, comb(n, i))
    low = [(a, b) for a in range(r) for b in range(a + 1)]
    wt = [[comb(i, j) * (L // comb(n, j)) for j in range(i + 1)] for i in range(n + 1)]
    ctrl = [[sum(c * Q[a][b][j] for j, c in enumerate(wt[i])) for a, b in low] for i in range(n + 1)]

    def full(v):
        m = [[0] * r for _ in range(r)]
        for (a, b), x in zip(low, v):
            m[a][b] = m[b][a] = x
        return m

    def good(v):
        m = full(v)
        return psd_fast(m) or (r <= 8 and psd(m))

    stack, count = [(ctrl, 0)], 0
    while stack:
        w, d = stack.pop()
        if d > depth or any(m[i][i] < 0 for m in (full(w[0]), full(w[-1])) for i in range(r)) \
                or r <= 8 and not (psd(full(w[0])) and psd(full(w[-1]))):
            return False, "interval"
        if all(good(v) for v in w):
            count += 1
            continue
        left, right, cur, h = [], [], w, 0
        while cur:      # de Casteljau at 1/2, every matrix scaled by a positive power of 2
            left.append([x << (n - h) for x in cur[0]])
            right.append([x << (n - h) for x in cur[-1]])
            cur = [[x + y for x, y in zip(A, B)] for A, B in zip(cur, cur[1:])]
            h += 1
        stack += [(left, d + 1), (right[::-1], d + 1)]
    return True, count


# ------------------------------------------------------------------ explicit states (lower bounds)

def interval_counts(gens):
    """Stabilizer block: seg[a][b] = number of group elements with support exactly the sites a..b-1."""
    p = len(gens)
    g = [(sum((c in "XY") << i for i, c in enumerate(w)), sum((c in "ZY") << i for i, c in enumerate(w))) for w in gens]
    for (a, b), (c, d) in itertools.combinations(g, 2):
        if (pc(a & d) + pc(b & c)) % 2:
            raise ValueError("generators do not commute")
    basis = []
    for x, z in g:
        v = x | z << p
        for b in basis:
            v = min(v, v ^ b)
        if not v:
            raise ValueError("generators are dependent")
        basis.append(v)
    seg = [[0] * (p + 1) for _ in range(p + 1)]
    x = z = 0
    for i in range(1, 1 << p):
        t = (i & -i).bit_length() - 1
        x ^= g[t][0]
        z ^= g[t][1]
        m = x | z
        a = (m & -m).bit_length() - 1
        q = m >> a
        if q & (q + 1) == 0:
            seg[a][a + q.bit_length()] += 1
    return seg


def average(gens, k):
    """Exact average of A_W for the infinite product of copies of the block."""
    p, seg, tot = len(gens), interval_counts(gens), 0
    for start in range(p):
        v, pos, left = 1, start, k
        while left and v:
            c = min(left, p - pos)
            v *= seg[pos][pos + c]
            left -= c
            pos = 0
        tot += v
    return F(tot, p)


def ghz_blocks(blocks):
    p, gens, a = sum(blocks), [], 0
    for m in blocks:
        gens.append("".join("X" if a <= i < a + m else "I" for i in range(p)))
        gens += ["".join("Z" if i in (a + t, a + t + 1) else "I" for i in range(p)) for t in range(m - 1)]
        a += m
    return gens


# ------------------------------------------------------------------ brute-force tests of the proof steps

PROD = {}
for _p in "IXYZ":
    for _q in "IXYZ":
        if _p == "I" or _q == "I" or _p == _q:
            PROD[_p, _q] = (0, _q if _p == "I" else _p if _q == "I" else "I")
        else:
            _r = ({"X", "Y", "Z"} - {_p, _q}).pop()
            PROD[_p, _q] = (1 if _p + _q in ("XY", "YZ", "ZX") else 3, _r)      # power of i


class BlockState:
    """Pure state on a ring: product of two-qubit states with random small integer amplitudes. Exact rational."""

    def __init__(self, n, rng):
        self.n, self.tab = n, []
        for _ in range(n // 2):
            v = [(rng.randint(-3, 3), rng.randint(-3, 3)) for _ in range(4)]
            v[rng.randrange(4)] = (2, 1)
            nrm = sum(a * a + b * b for a, b in v)
            t = {}
            for P in "IXYZ":
                for Q in "IXYZ":
                    s = 0
                    for b in range(4):
                        b2, ph = b, 0
                        for bit, L in ((1, P), (0, Q)):
                            o = b >> bit & 1
                            if L in "XY":
                                b2 ^= 1 << bit
                            if L == "Y":
                                ph += 3 if o else 1
                            if L == "Z":
                                ph += 2 * o
                        c, d = v[b2], v[b]          # <b2| conj * i^ph * |b>
                        re, im = c[0] * d[0] + c[1] * d[1], c[0] * d[1] - c[1] * d[0]
                        s += (re, -im, -re, im)[ph % 4]
                    t[P, Q] = F(s, nrm)
            self.tab.append(t)

    def ev(self, word):
        v = F(1)
        for i in range(0, self.n, 2):
            v *= self.tab[i // 2][word[i], word[i + 1]]
            if not v:
                return v
        return v


def multiply(P, Q):
    ph, out = 0, []
    for a, b in zip(P, Q):
        s, c = PROD[a, b]
        ph += s
        out.append(c)
    return ph % 4, "".join(out)


def ring_rows(C, n):
    for i, U in enumerate(C.sup):
        for a in range(n):
            sites = [(x + a) % n for x in bits(U)]
            for w in itertools.product("XYZ", repeat=len(sites)):
                r = ["I"] * n
                for s, c in zip(sites, w):
                    r[s] = c
                yield i, a, "".join(r)


def ring_identity(C, bound, n, rng, tilt=0):
    """<Z, G> = n*bound - sum_W A_W, summed string by string for one random entangled state on a ring."""
    st = BlockState(n, rng)
    rows = [(i, a, w, st.ev(w)) for i, a, w in ring_rows(C, n)]
    AW = sum(v * v for i, a, w, v in rows if i == 0)
    tot = n * bound + sum(-2 * C.u[i] * v * v for i, a, w, v in rows)
    sup = [sum((c != "I") << s for s, c in enumerate(w)) for _, _, w, _ in rows]
    rows = [(r, s) for r, s in zip(rows, sup) if r[3]]
    for x, ((i, a, P, vp), U) in enumerate(rows):
        for (j, b, Q, vq), V in rows[x:]:
            sh = (b - a) % n
            same = diff = 0
            for s in range(n):
                p, q = P[s], Q[s]
                if p != "I" and q != "I":
                    if p == q:
                        same |= 1 << s
                    else:
                        diff |= 1 << s
            # unroll the ring so that the support of P starts at site n
            un = lambda m: sum(1 << (n + (s - a + n // 2) % n - n // 2) for s in bits(m))
            z = C.z.get(key(un(V & ~U), un(U & ~V), un(same), un(diff)), 0)
            if not z:
                continue
            ph, R = multiply(P, Q)
            if ph % 2:                      # anticommuting pair: Re tr(rho P Q) = 0
                continue
            g = vp * vq * st.ev(R) * (1 if ph == 0 else -1)
            tot += z * g * (1 if P == Q else 2)
    return tot + tilt == n * bound - AW, AW


def block_formula(C, rng, trials=40):
    """Compare K_S[U,V] with a direct sum over letters: <f_U| Z |f_V> with f = (1,-1,0) on S and (1,1,1) outside."""
    todo = [(S, C.rows_containing(S)) for S in C.sectors()]
    for _ in range(trials):
        S, rows = rng.choice(todo)
        (i, a), (j, b) = rng.choice(rows), rng.choice(rows)
        U, V = [x + a for x in bits(C.sup[i])], [x + b for x in bits(C.sup[j])]
        inS = set(bits(S))
        tot = F(0)
        for p in itertools.product(range(3), repeat=len(U)):
            fp = 1
            for x, l in zip(U, p):
                fp *= (1, -1, 0)[l] if x in inS else 1
            if not fp:
                continue
            P = dict(zip(U, p))
            for q in itertools.product(range(3), repeat=len(V)):
                fq = fp
                for x, l in zip(V, q):
                    fq *= (1, -1, 0)[l] if x in inS else 1
                if not fq:
                    continue
                m = [0, 0, 0, 0]
                for x in set(U) | set(V):
                    t = 0 if x not in P else 1 if x not in V else None
                    if t is None:
                        t = 2 if P[x] == q[V.index(x)] else 3
                    m[t] |= 1 << (x + 2 * C.k)
                tot += fq * C.z.get(key(*m), 0)
        n2 = 2 ** len(inS)                      # |f_U||f_V| = 2^|S| 3^{(|U|+|V|)/2 - |S|}
        if tot != F(C.entry(S, (i, a), (j, b)), C.den) * n2 * 3 ** ((len(U) + len(V)) // 2 - len(inS)):
            return False
    return True


def momentum_formula(C, points):
    """Compare the polynomials with a direct sum over translations at momenta where cos and sin are rational."""
    P, basis = C.momentum_polys()
    r, tw = len(C.sup), {q: 2 * q[2] + C.len[q[1]] - C.len[q[0]] for q in C.pairs}
    m = max(abs(t) for t in tw.values())
    for t in points:                                # t = tan(w/4)
        half = ((1 - t * t) / (1 + t * t), 2 * t / (1 + t * t))         # exp(i w/2)
        pw = {0: (F(1), F(0))}
        for n in range(1, m + 1):
            a, b = pw[n - 1]
            pw[n] = (a * half[0] - b * half[1], a * half[1] + b * half[0])
            pw[-n] = (pw[n][0], -pw[n][1])
        Z = [[[F(0), F(0)] for _ in range(r)] for _ in range(r)]
        for (i, j, s), n in tw.items():
            for q in (0, 1):
                Z[i][j][q] += C.tables[i, j, s][0] * pw[n][q]
        for a in range(r):
            for b in range(r):
                re = im = F(0)
                for i, pi, si in basis[a]:
                    for j, pj, sj in basis[b]:
                        x, y = Z[i][j]
                        for _ in range((pj - pi) % 4):
                            x, y = -y, x
                        re, im = re + si * sj * x, im + si * sj * y
                val = sum(c * (1 - t) ** n for n, c in enumerate(P[a][b]))
                if im != 0 or val != re * (1 + t * t) ** m:
                    return False
    return True


# ------------------------------------------------------------------ certificates (base85 of zlib of JSON)

CERTS = {
    2: r"""
c-pI0%2u*6(osrF%+1WHRI-YW)lte-va--o%1=oFa*a&Qbc`)bV!{0Q)QZI95{RPIveY~vD>~Xh$3Vwe#{ei~s1zGp3jnIx7QF
""",
    4: r"""
c-l>mOKJo$3`FmuwHmu*%b&hV(}W?@fiS;K2niu~kK`UEgBQY8rC0V3ooLQXZ->kK`J3h?txOl18`JH0^t&=rXTYWiN6yNv*hFFE$bJy38!fJ5>t*{oy
nfj3V&Gmh<PsaLyi_LXH6Tj%D<TslA*5Jk2(UoZP|JuTncrKz`v%`Wx2tm(Z%yodXeo#m&)-#u$%6W*9eU?tvWAi$l6`3qx;_z-8%~%U(FOkoWY0sN^=
=D}o-{!AzCAj^lc)EGtiONyRZ<!
""",
    "4m": r"""
c-mEy-HIDA429pt*BZw9v1R2|LRgk=3Z>olrj(Y_ci$sBnWT_`_((eXEY18aU(3m;e13iZ^6gJKos|T?xKMd7C$3a}yuCqY8>E9tn~-%p!zeXtPR2?WP
L-?%ZNg6CLF}E>n7B4P0$+oU^hSX^HT<oedQ|F0&H@8*<VB}&!-*LV>eRX6v@uLOd>e|#AnCNha!ahvM$Ia<Mq6iC7*dpU7Ak;DsP}XW@|HpPS;9K*1t
M-XFC-M96b(0(^cu7cbj8`jFLN3%*Wa(7eqtu)pc2lpYaiXph0Z`KrlGr5mzs)Vg33IFJfmmf(BZpabiG{QdHr?$o_6P&uv8(9*jYvv+(Z_rR&@{Ie&~
(FpsVgu?U4>(sG>W@Zikw)NIBZB<4N|JZN6iB4{KQ<T*u9)-a?u+NwXym4^ufJxx*|{e&);_OwJ9UPfY@Pw%+7Fe)hW#ropl7u~fp&r#<I%WQ-$#_hcc
l39nc^f-)vlyLGt-Musxr{D4XsX0!X?>T9+45=3M*Vo`srJ=>&Roe2A#EP;9T*oGdjz<DC^%ElMqYly4Kn&Hg}W3*mjcKP=K|Cq=R
""",
    6: r"""
c-lpgOHKqa3`Fmeb+r<I;v{pGRtt@oK|=gC2!RlH$4)oQF19Q6D$aL$N+&~lIKMnTf2GqZ8`4WU4Wzfr#p{Je16Kic19w4zDHiS!aBE)n0%G$6mxiT*)
Xy|Jv<|Qi)K(EL3k%ehWM!%cjL<{P%yFj~#2Q2uYBf4s-QH0W6NZ`R&|bHh?(X_|zJK?Ot0HmHmeop68&*$GB$5Y{MNNz(!v)0Lr-J;=Lfo=gH;s;?5^
1GugLpRF#f<(<gpevV$=pn*iKj|cDLdP14|V;xzDAxk9_Xv`7SnL*l+P|zXy3xA-qP&)*w&ofm~&9c7ZFx+kdD6X1aZA|J=zp|n}j70thN0)IiT!_B^c
CI_!v2&>=6H?tY!F}?dKPHgmq8
""",
    8: r"""
c-m!D$!-)e5d9aQtJSX6uKY?gLJ<iPV!I#&Li{_g?1apO!}Rpj_7<1tcl*@tCbbU_Up{{R)$Z<<{6g(ZyW>vn+v6ibM@}c<*+~b}97@ba(UT^Vb|Dren
TQ05;-?9TPZGg9iqpsv6KoLrMe&O2SxKdX87~vx7<7m@-qu5dOpVl09#tpgiuQrQ`0jwiLr`)Q6c-uxPHqSmMW!LBFat@j;hA97fidV%0HQx8CF7S955
Ryq8vCf>5CxGO1*tknv-BsR`b4s5sY6w#2@0GYur(wrn<1n{A_7tb*)j#(Mqj?kz$f7rygV?RVGW}Z^Ax&KEk(UNV3b5c4yH}mYyh)K4zoaEHLhA2WjZ
93@lb1(EQfr}17Ji)Ov?rZR>0KsfjmAq7sr8fz^gjUKGCFjvX>jGXp&k2tzkKgCX5>(QtQxZV2DT}0tF~67VOvq9<YC4F#-l@Kp;<)_HtyhQ`nrBwP^3
2em=baj&-|-A&qfd!KayM%yyxBFlZXACytt@Rmdvj>L*0WiiA-E4IfvHqhf>ow4PA`tYdRa9;X0YWyOM8c0mywT@i-(cBC_3Au<>@PLCKTXZG;e;bN?#
JD-`ZvVd7}gHk=fIf1vwVk;VBkx#7F^U%^e0}QXqU|nNl$x{YAY8ROF^yBGk`Ey^#3fB=bOEBqM{fhgFV?XsxBI+he<+!k34O-bcn5a&f{C}1`DFfLwz
xHD%vGsF-X8tpIWdv8r>UcwkzMU!X(yDFR%|Y*ET{~MdPw94*@GWo*oL>sRfW=<S(syiubK20C^tz~9;IS3nq)T7l3Xdi6hE56WTjEg~Cvcuqvi>ZV#$
$=R8Cw$j7I`d{x7qbCwp3#5t8-9JMw=>j`x%Q7lNCj<DldQj0*xy%YX
""",
    10: r"""
c-n23+pc7{4MhKCKWn2Uks>Ak%E2Ho;t3EWPF{k*L6CpXDye(U#eSHcKDtn3Rk5W0@AbFqr&i1Lm!E(A>)-!#{q$yKl=ZD#zcSv-_0L~^Ves~44EI&Nw
6GY(R`M}tFRe!{ZRIRJtn{^J$v#VKt8`1}qp~PRV`#9wE<XCu7<+QH;%te|sP|PykCLsGV1H{C<u+H?EX}+aTkc_ebZ4HKduZoeR@R)QhnGo&HmnxcL6
z8KF?ugEqj)M}ZDp)raF)@sWMmmc9%P!%?g}Jki$shhILR3GKA2I(RoRay!TFTmik-q*S&gGwlsOm2k^=K!5#&0Q{V07>iBcXczk75}ZXh<O7_fHL%!I
RzI)ge=|JG7k#aMJ3#i;xS4sEubT~2oQ%0RUu$nG}yYXQ)-l38v+*NiWHJ~6nX4#vppHZ2aoVp)``GlYrCB3`RqkVl9}@=wyf(?NlmGFLBMxuKB&4d?X
5iOK(y8VoRoS@8;@I=fRu@MW?fya`oy0NY^2Vu!><%^aoV2Sip?58{JRXu(3@Ig(5z+W`T_kWG_P7G(`8O(_pmkR(f~V^Ls(!Jg+FsiLFih8U7fUCBVl
?E|Hd0sjVBh~sFI>{KSGqwb3C7Gq1Q3w`MXjkYyZB1?L!@d6NuWtW<w?EpG92p!V8mPzYP6w@Xka}wAk@wb5Ko@FXDQgC8AjU-C891gP%VK+llil-(gE
myZ>anhIG;p!Hbsq6uEvD605i=^O>hEXc;nTiRwl9>`95o2;sbdKM!BRO$%t03DH^qnW6b2CUCX33~!7r<i;+wCuAY%1sAyTKrMc&J%?DF=rK)(wT7Q@
G+eAe}l~5rC_2A_HMGt0Fq8_Rcwm8WebE70pX(M{#NzSXjcWu@zfGhSUd?Kr)~0fFJpGknAdK(VTrv86bak6xnunfLh8B8<3E-BuW70O!Xjt0;uz=cwY
b&xKxvxCsQ7xxshR<B_=-MYkQ7Df{sZ`lJJ5_)5)?=DPz`(!^k-h7DW%)5aU5s19J79j5w@I2%zAG>&aHuM&wvZ6TDi%CtNk`tO(D6@FsA@?ikwCwxFp
&u~DO<sL|cUDoW$O5N;tg<ZdnBEnRg_Y$?hMLlnzRq<bVk>z2)WHY&CuH(|nr;5K{{{EKA{8xvuHGll9(n6hM8kywO4;LHn;=;|3FNIq&_DS>2!;!#w{
1*YyE1WF0Rk42LUN0}IhT3No=<6s6)5z4lozbHOua(#67{iy_UA}rm6OIEF&RqlWuyDk*-CK$SqPuVBVjiRbtN6nNH33_m9XdQBN@6IhPcwS(Zq%UJMR
xGJQhe$TMkBOmM#8KVY&5OhtTfo(N%4l)KzFjA`g6c-efJP<Iqv)wWHMF)J3Q16>v^mf9vjAa`jn~*L2XUMX2CWob(6}0lT8{#&Jf`YSa$OOWnfvV^V1
_y>3EXSVEg-7~E-pbV*0$W<h@Em_5-mdBg!b?UJqgyniIJMFC0#~1vie5`Xm$Hz+lo;mZacOq95C;h>P_}G8|QM0U0JAY5#zLwMvz%oC{qzl*FH?{r~+
PxId><IlY?6~_3zS(s+*;YY!lD1kUeVR9GNwePBEtTLyWdxPhHn(Q!RDK0y@to@9HfKtLd7?C`KZuDUFWG_3>@L(*E@Qx1ay~FWzcz>gnsobuH{c=9o-
e-^!c3;8FqhNSK~yY?jLqevSty%;mm^IpCs0foMIr?U!di<Ee4ZUXL+J`>e(vF0|Y2(U-4wmXh=(u<hYaKcC|;uM4`u^5bz`S@6!|n$C|It9p*3M;|b{
coUsb-^szTJpj1{`J4%b@!_?7nLzp%!dUs37_o*#A(;Ttde|b%leJz_*T}ThJ`WQaDkoj>n2XPG#)U^j&zhf>L+ZtQ#tlR;KWyTRFVz#Cq=#1KE=Q(z4
PAExLDV$&K}8*TK^o0q?ZKlhxH{rY;nJ7%8FM_=7;JwAQ>AFdB0oarX#Sdk#-Nj{jS4rwj@MiZ{jz!>2}MUv-~avnA5zlW_U2L<qCH>%Pu%hL#Ml$u#=
Q9+%*T(Jb!K{imfl`JCOW#Jx0uw8rz9~BZj}BWRhJxhsrLK$9M)Y=(oi-lc^QEs2upYU$C{AIPG=3Q#2>Foy^#B^3i$XvGv6~zT{iP%*v3rw8~pBhPhx
Trq9GkX&(ll2sgigP0nU1eumX3R?V-m)s~_g&JFXNP7SM(L?^4vecI`?X^YcHdV(E3QQ*5*^MXaHBfu<_j$WOg+7Nl-$El4vJ`L%}qAW?8SI0?W@{k2;
h)+dYii$<ObfH7V$iNyM(@fMG-wtG7))+dkmi^xyvemgYQCz1Dy$*+rYzd{d_x2Oc6cqvIl)+d$slS{gTr`{`(xt}zL%lk>@7deW``Xuu{Z1Qe*zPuLX
I<KsK%9GBod7d9B>lFOt^LJ}}zjOCNBJ^V^qO%@C?<b>Q2s^)*Hlz2G(odCezw%Rb2j>k-Q(|TBGxN;w6t>S(JeKy<-owMfe~h0k-2Sb7+A*IyuxC8$^
!~U1{T~DjRG0
""",
    12: r"""
c-n27+pZ+Za$NtVo-464?h)r#8UunLj{rd;`637;2>rX(vaIf&?l~`wJ(afzcXM-d_n7~F{jb;GN`1fn$3Oqu|NP(o_4?bl_8#x^$NTkf{662W|M=H`<
;VNIYag|&cbRREb>3~?YrjX??Y!$*{eIVV?*4AGmhx`*;hwthd%gRdjoa%Q@7l(=-{oH1SbEv_`x^J*q1t)%9QSyawaa<;dJn#}&gNZv^S;&k`>J=_?=
pJvg_AeUGx(v^-QHK}n^nx#E8nS&`}RKX>x_EdrH<k)d}qIVIj!*28r)guncR9~gR=T|b+z-((i*?t<E(e(Mdi)@dwciAEw$V{bV}py&f4D>w%PtY-D4
a5y|hjlwes4tW<EFBG@GgKK8j1c`E~Bm-n+2-dOEf`{Aby7O@3_kJ<F=^)=KBUC!gmj4Oq@y-v{fyd8oWuJuj>qOP1Mv!<bljZWguI&9fWhuY-9mH;*~
y@Z;lXy*abfr8Nd-?wbvi+fAS2^{xRcmK&Yd){e`|-6~JbiCNhiMwzFIjypH!4ZX&w+GI}Ld5zi2d*1hcU%TGt9S8v@yfoY5!=1Zo%s;fwHL*NiTYS)M
l-RdV4Sr(*?gC}k#y(&TZ(cydeN8@pu_eH9_TfcKGl5cW#uk9|)ZypB(Kx(sELK+bV9Toj`*o(98Db3k4DG`*LBr5Uyr|9%Zrk17tMYDqUv6O9dAN;Pb
p+-v`v8)J#5E2+n9KK;GTyxJJJ|LJH0snp11zuJV_aR;iw>=L0W{$8z1S^yz6B;X9C5-MSlH4<8<VV#=dacpj{xJwX80ZWOrAQxl#6_W^@2=xW9;b#cE
QKp-c<^}Zk^1Z!w>}}Y!ZtdZmq+pK9yiA<#xY!7te$&W^l1=4VU%0<OE>T4~9R-u+W1?IM2<paith)(9RGx6DJs8g+S%St_JpCkBb%5DW<>;OJ*qs#$3
jsAFFrGPKfl1kqIFk+?tDNq7Dw?Q)Tniiof81ckAx|=E`Y&=IZNCToVsNlr1;iWhI<|Z4*#N?EM}RPpe0KOkueQm<h=N`votQ!y+qOz?$2^K3%|E8`A)
dYIIc@>>|2kC%$oX325~_d;^;GHJk608)Cq2Be99KjK~d0cyhYOb!)?$_wjN3Si~^4C&rHO7KLSrAv~(f@Dpz^((07$&Z$xZ*g1nMMBgoI5VI2#tp=U)
J>ytfHo7~6^gMi3kv_Cg8?5e<@wK>M;*KK8f^Q<vr(78v%I+o}mL)qtf3FQH#sQk+xLR<4#f$%FJ`BW)h*SJ=1bj_Wz>$N$W=|T}<OqUz8xI4B-7|}kl
cn){|5*0)TR@~Ie@F}qf3yFXl;5g+hogr108WOsw%H}AhmDn>43kWdEQ4<yYCPf$qGz1=9b0MiThiV4kq~eaiNpAmM(~OYFOuDyCJ1b|7vzVlrKg1KxG
@{Kg9p0ylQUSaZh>)63#)QlG1c|kO~}!$hX7@b#(f5&S4d)V<PEo8O}e|Pgh7VNdf^4$I7T(*Ag!zQC)N6tJ|)ZHWpYfATm2-Y01qF{$n_bsRdb&a2GM
Ov@HV;P`ZaLO5^N7=RO6=_kSwZ5J2ydz!ho_$!W-z$WO5nQ_4>wI%q$R$4BHKcD)5j559P`hK^M-xFjtdcOdy1<|6(g}VW90S+ATC0gvUfri?Ue4v?uA
az>CNs02Vh~Wc49-WM(oRzVr#Q>@ez%UIQ{b(L<#Ra}`z1MdGg#utvEbBMyxVy$nOlmjnOgtXpSJlfpHm7|2Y;fCggSE2!dAXB)&l$_aKAh1>0uo|R}v
ZAEBo8FVC1-{cKoy3B=aqb=hSCg<O}d|6Q-RR0YFRdKkRK{4PQ(oU7rhFPk9R0rungM_B#wm!k<G^CMj%e!Z;;Cu5O@xgnx*`Doe`6i+To3&!vtfIM{h
z0_LxHFYQp#+{<2;dO2dl@C>zf;vp1~k4$otjKgBJb^0jNvw9Ml;-y?)WJAm!Ry>&^b|A$>=jWRNWGOx_uQ~&f9~&-BrO!#=UD{(!mlvQ~3E@TwaCHW(
{Ozeq7=gyb|QoBrj1Q-Fk4#N`}_F%Sc!#N2k&l*ZXq_%`J89QAe~R&Z(vn5+C$0ErAi(`<R<#`w7ZmX23a&@P4x$0vs|Y8fMJWTU5w2O8HHW;wN(7VOv
$UGFc9D-lZBq0+DIV>O!+GxiR?#aiSJek1j)7aaD{SJ++K|0BZ;y#V*{_4Fi5OXLh5L)PqvPdj3<QwTNq?i=ALqRZr8(QHF;L-OXR7xhwB70LxIg7x_?
PEQ+FFsGZ1tb~lX&uCp;P2RO+pHA+WpU5|oRR)td8Mm}%Et15<xyrpVD=T*rZds+aQYp~6U|3`FB(e=iI7FA8FO$7;?CUdpWw={#r&^IFqJv=BlZn$Q9
1G=IL^2qF+jOiA)l7$2*<i-wYhq=)=VC#Wkv7}H+8jfsXL=qtqyCQ>c68L;rh*3D1sb^%3>V0dj1d+h)dJk{#*B0SqE50Bw__HK!Dnt*9;ziKP_W7FP=
r*0mn*tLQA7hzaSrnL2hdPQxqKqc0E=t9!xQ;Ufn3YwkI{f5o@5o^kCN@?t-PSSSNyKWTNJ8^Fw7$z@2vTqo8VfSNqr^$Z#$h##EJY4mc!#uSh%jNVMD
0p3p+f8gHiFMGjyG6h9>NNU2QWcPikB38%j8oMh64_)cd}(jh~;g)*|X=PC`AZ7rO;5Lm*i`sw<!%;-%5kz62-S#x@*zp=WdgQh8-3W$|Rg{)s$h<1oR
<z>O1jmCK;cC_I_AEv-$6ooJ|6X96`V>67$9+M_A7j9ELO1pwrTP$=ls>U<8c{$m3U=pSMm2EL%aF3@c)qDSB9lZavqMLs#*iWH9Sdg9n$NPyLw`91h3
t)p}Itf(0sc76N-=``f$q`t3$Wi|#K;Z+sOI6{&VC9~2{1sUgp8BWN1KJfj^5Pk_k6t#wEg{-r{eXz}Z9f>S9Pptotn0Ee$5sLXJXibaOFvy^Kqm5N?!
3Z`+7nr;fA+2k}4Vx06;;i@!?CelOHU^ic<9;94ReVXWzeAvO=BZ`XEi#v@;)Mqt$NzgRaBdOp#CC8&i)Y<H)C5JC#xur60W;OZ1qSTVGTVmTandy9x_
soTC!A8rn9TF;Sz{a@2@2gu1xI~!M5U&<=)*|zKv>i2<`kl{qvkE&S2FX9eI@~OKn+f$;$~a-%T1ps;Sc1tyHKnt0%zC#O0sc!bL0cmrW=&H_S~UGeyb
p!?6`)=z)cCg>YT6v=^KR6t_1pRc4RuTvjz(Xzw{WN6Fz^v)mX5}uu1QUOS<&FZ=GttOXr=@KtYA~*1ewBLl}B|i$Xrc23MnaCszb$Os>RzjnWc<NFV@
J4Q@^Y!gs!PotS6umqhzHak%vY?9z%7#U24f2tlDh#Ou#UtN66BiL3EmoNWd+TV?8`SCF!($nEA4s^bYoDaoBCOxZ~E7CbwnzP!kyTR$(pVxm)hS&1wU
aTy3Ai>%m%b3QiYC>L4u<%|;2>+>-04$F(j=z9{rDgq}QsU0zYG!=oEcR+TbCxHOsQsh5^zqC&JN>U&D#a%`U<ds$SqmvJn+N~%f8uw~cdPFX<!si}?;
yiZCq#8rxfCj=;#wI>F(i*$@**uW|QzZ(H4IwM!Y7Gr!}`L;q#O?9hc>&a1?v#VxEEMzA<M6p27fv6g-e;2rdM4V<J?AX(FfuN1ftDh6l;XUK5D0%Idv
AdSuT(wK8ZsRqUB*3Jl5o1+IVoC-z2!K>J6^_Ae>J)>y8(tOF;3nNMHJSlemsY!#IpxvV=weVg60lW90yHh1x^T&zK%8=(sdxx=+|-g4M??uu8U<Z|@q
N4|RZLAjmC}TcWhkJNAZMu4&T&nr0ZLF8ReR77N?H@QN)(S;8{8HcJ+hSjVeU`*Zwe<f;prxK_DR}^-js)van?KmfuX0Qv*a;d3%#`;VUO{eic`&W(&;
Vj(OX9or)f~#7UIb#hE2amFv8)s%A~4ciaHipMJ=k5h|CsSnA7@1+MTKn7}mnVe&e|{;IVfj9Ad4Vm3I5p!<6tyEXrX!LS|@t9@S!r=ftA+Bwwk{P3zr
UN{MQBI_Z0>;j=({Ku@0{%#~%>U@&x>t?!ebeHKsjYXGGHJiC04x~QkCYcYX^lx&ZHjlwK>>~5d_v^@qf1YOvnl|^}G*mh(?%Uo2Va{GuxS2Z6b`>-9u
E{0WxO?!zNz!_=ChGh=jR+tc{aXHUpsHs>+q_Rp|UF~Vk%+L28p<yAOu8LI?z#2A8x9PN;^fcL6JCU?lYPzAS79rxFI*Pq3S9cXQ=4vHDs+BY^nu0spy
ry~GlwCy?Y5&sE%ALMj(dFCjezAQ%jNYUD=17;7WprbCYLIHRxvhnkiN5rVZ=%+%o(&2#;4mr5u!>Rh-*Wn6mnWj6iQaxkTq;jzu9(#^L6cHWOpS<iRW
<{b_cd!l>e#NvvV?rZG+(umYSY#pcKRs$sIAMVb(*fd_X}03^Apv$qh-&D`V!ndef*K8NjOO%TjhN_%s5%u=PY5VBX%COkcSZ6yzQN>0A3;REvKurc+A
Y*Ri)`Uq}>~rkq7oO0BE*|pMr?jEg4<ql3sMA?vqi{TY>T=GVW2+JBZW8x6)DE>OVVUcaM13+4@wZb_wHZ(mcs9HF_XAtw`0%c4V5(<YCIdu;DvvQ^d2
?KVLh7HjQ-^h<Up@Ng@`KxibP${fs-vIp%enVbdOfA!ha7&8}C}WHm`f50?nO%t3}-?+7@9t^06<FsbMy2S{%6s^Y)P=`Bqii>8`FQ_fZGS<?@@n%$XG
?MWOXWmWnXGs8q*Yzu1G)=)4wLc>M2be;;7^;pDD4FL%mN2y@tZ|6joy5;G-T(y7t*;mb&D&=*=pY6oc(yQyARzc=x)%IDPsgzu%T|~nd!Dr)3$Qv(y9
GBU7wm8y}m-@tR)qG0M^l7^4&iV=JEJA+RYTt>3l?g$yz)5Qn3yz4#v`{l~VE?|^Fjo)^CppKIi6~rAKajsYDKcVDLk)yK1FkCNJH3g^2^9$q9+1%@9u
WUUps{49f;Dv6k_(rmgYzljv#l|#e~(nMjaKRu%jlEREDd|}e7a^M^`uH@MW?mQ-G*xS{={P6xqxBg!z)CwYJXC%@F1(1Q-;0qHPW%IrZ$zAwLgS19G*
41_LjKT<n~&6dD?#5EZvaXQvy1v8c&bU=8`3-vd2j7x<$jcm0?L$*oLr=O<W;RRG1;J@u<U=D!uv39GU8!kTkKa+<rRs_H)t=$&^aTaJ4iRQn=Y2^({+
I%RIpmS5}&7Plz%VQAsH7@$8^E_(I2pRg~Il1%+5mHmWw)YX6QaD97nb)6f}`mS>(<%|S%9J)g9dmR}t5=5)ON6nvg2uz_pe(Xm5Mv1(<kbie&uq6vW^
$%+F~%n2oh!@Gka8|7;J<~UzKBFwC0ki05gHwSn!nzSiEx+@v0nc>Q6Nje!7WWWK~+S6K#N2Zdp7|Ch&w=|X<Y&;qzBXYxJq)^=Q2{CWxIT^r|SyM#m1
1jgEUF<KMqhPhlo;8hwdY*n<yQdZNeE2MJM_uCI$L3efz;R|4-JT-o*eKi??WOI6z3mj7%v0^AkZ_W{j#K{S)S+e;c_fV;MLujrABqE6^{9G|0-fD2+y
0KD?~I2`?~d21UAg15Q%A=P>Ajh&A?x%AqBlwU_F!$<qH>)gsy!dw8vU6G+v*{O7TsuqvH0VAHehVzQhKE^B><y!cBXSFjE@IRc4D!abJkP0Sc9jFY0M
S>98wCz?(Di`44(XKm6_qEwO8tYgD4Z$sh-(3f2y59J{sxPKAbJYcS|)IndTlwNV28(`6Rk!&V!mAJlixVB2cww%vy+)aX<Qzf~X|TnC7q&ViN*$0*Ct
c)PM&URNT>MBN;oPsP!|8eVPW{q3JYrP)6Ce7xL|$0}`XR=a&`ZJ45$K&9;kL738NU6IijB3sV6{YowQFWwAuucsf8VFe6*#x7k(2XG?R*!c9PRI||WD
Xizg%HfoM`p4x0bBjLNWyVZ6z2T~$gZTQ^wFp`<1hWy?V8t${@Gy<X145F5Xy@Zq!AT#8WA}lrDtz_;NUelVFRDVB>>S0DgmoBkqMdn;EgRa|1YED$T(
tUISVn1o)w!YWkTYfRVtDT#c5uKy9^lfbJ?i`l!V3S4WaFuOY{-u>}*2!=zFeuU8IX7a%p5-(%p~nx7Lf#S+c7G@5PBGb?0iCpnt+S{4CcW40oUJ><L7
ePIFPr`>vC~!QP9D3n3awmwptE9n2Mq$lTE3%N%_23;P?Zg|cs~sXW6GRJLC`dmIb^5sp!ig{P8%9ndwHP4YOQyRWk`9ZQ42$mFsG+!dI~SAe2-{_h(F
RjD#T7T^ftfKajEHF=)-NfjqI6G94GxhdAOxhRCc=Vo<J!XJMy;yncf*M&iR!Tyg7AsOj!`0?q4HkZld}#>6|K1?n=L{XBrYsw^NlLXO6=;Sn`4=I-Kh
*=i+AdWyJ)`*s1F|_H(CEFf&RzidQGxX_|?dmGfa4?B1D?-NJJxaki1HoD(7~C%oh)7NLkr-6h*Qo1Y07vuw=?2t&{!rP(YCwlJvW_pN{!QtnQFr8$|L
;`rE2KJMpA-Q#YSQ>EhpkxOm9)C+{Mp||Z$VKMh}%F{M5k6KdnoRgTT2WR)buK3y~vw!(vDmrYg*)YlRCy%|Xg-uVN&qUXOeD_?KB&qegrX4#c9JJK-G
~Ze2MJpdqd5$Ti*p3Eo&k#V;N&{RnJ>~I1uTKNjoHL$5`Ytvx`&P!Sj1(zlQf-9OP7Vna?bb8R0pE(8B15&}*qV5>-?dB5vGttfuoT1%7GlTA4|ym9e5
YRsh!lz^43=hej#>a#WkN=aZP{LT)S%#y#*_mB&JMOMEUBkv?72^ZTy&4PhG#ve5+R><(=MsY+S46=@UFD)cbKR~ajYCCC>eys<Iy7#2}2sAmW<X(AEJ
v7h%KXr@kB-Lzn=z+*t%VXdK7h}6QGR9>JW|x-k!YpaJpIE4yMK)7HrxIzn!?EX#N})A|K?4o~XejcFM{#Mz>d}kE{i^om?!qO2+<Hj0$%^TyqlBC>Wl
Z9HC%C*E(@Mn$SkJ9cW~+BdeC4{TvxQI?_0{!b%Q;U|!{|iB#{iL(k&579|FBwsy|X<d?CMlps^}bXTsens(|=zDYBt=1>KSEvNHr4<J)=AW3<Gp>_n+
GYlHfnM~D^qoqu@!>i~>6W1D#e$mIxzQa=~D)h;K&SUQWoMb`qhDTHBL00XFV7cy(oEQG5zyIey|I7b*{q5Vg`~BL;I_k17I2LAj{qg>06YAxWN7(ZVw
zu;>w^y7Dy@*Pb{%BtVEZkIg^SRWxWcFlbzg;5Xy!bep<^JuG68+`$o^)Qmh$ZYpT;~$*eO=oKrr!K=DhNm^7oLl}@<JG}m|lK;r^gyz)QvazJ-<EYxb
$@$WAv*LoV?)qnPu=@DC6s(y`ZN23}?Q`g=p7Pet#4B_QgkU7QwrklLe{-FG=bz@M8<R{Axf78om!%d5-w2Zh(ql%oXDQ<v~p%?u#13^FQ;sz;>1gIoF
pB80?W(p^9&x;AiI=<#~-q5?C|w%HCBWZO;B&AiglQhhfk8b-_7F^>QWySN-OOQ0mJw8$|bNU*dGjF`ugd?=>v1^x>B!fjrpn&s8kZt?tR5f4M5F@zp`
@UhVwlDuME%I>8KhA6%hQ_V-Jo2IG0u=2ru!EO-qMgaar`&b>cRd4%RQ-AKLvgzL{mgaT_JQIvgt*!gp9c+FnejZXe5l{Ai^drarx`sG9c<J9vLiTCH~
3`$_|^P64m*}tsL?`-h<OFz%SYOiHa?#r?E_btd+U||}~V|{r{+4%`{@Lb*^VmP}+vH!kBtLqo0gR?iD{_E2^3oS6LXt7Yc33EpcpS^ej`?YKe8LIQ3=
sw|NWr&}VBIKB_;YgkY{#+TpR5eK2{S9>szI&MwNBP}2o_WBk#b)vN{jpsWDO9_&{l1VRSdXV%-N7%<AvZ(@RKI`!oDGbZ|9b*T{A*iA%rQS#j0_LuQf
_1MW%COlzW#tp|Nejf{_nErx12V4-~2>s!n)<lL(X|au8mx?#NV##*NZ0?k$*sZ{C3TWfbG!whn8|-zpn4ODRVS3#vksl`@c5`(;tC)|GYDzfU3#W909
-wsa0=M`;VKdT{@BbEE#LE_4Yd)o?CaOa64Z{8vH4VJl9XAu*2mO1tyyD<^Lnnkz0SduQ?n=d2?GImLTI-zdkqdIOWcrn~+P#5B{T7HAM$MyM79nFZOV
+KfTAIlO?z&_eKb|e`qagwUmc$j*a}jxkqPh7ma@ClbZ1#?oCxl=Fo$K9FExhHD7)1ij?zPWP)WA>?eHxw4{js?%F+x@RubWTP<$9qPYk}nB`YS%5AAS
{S-3L(~v*t^>as1cYnv-^&NP>yCk@~za#JZ3BA8MCBVDCL+|>Iy<e#G+Xs60cko?*Lf>y>_3eYb`#bus!0+M8?>7j(`#b!uANW&NBGUSg8-u?4gTL!L0
DmEmZy)&G9{^rI5%|}Y1%LMkfma~-i=P6(`vbx2CkFp&wjl8SVDJhEf7xOncz-~6{XpSgcX)E9<3Zu|1BSmUnr|Nz-X9!ZKY;jy^?t1Dq~rSl@d^@uU6
(k#A0%Esq4@KA&x_!qcYi<MLany1T|PYImHk}tL`kr6=6vXys|f8}eI5hP^T&nfvBjE2&By3y?#~k*#OXgd_>ceh{{aCB5~l
""",
    14: r"""
c-lO@+lnpQvSjx!`#A$5`n{iD5%nM_1VyRPv(V4WTJtfB!`W-CIWxzI=oi13o16cC|M{Q)`LA#M{pbJsKmXVN_`m<(|NPhg(f{V({rmP`?|*CleeM3Wx
&P+Z|Gu})zxIy%H{QGd&Uf=?tDpQ-{=EOS{g<Ea`Rjbh_c!L>%)jiv{r&CvclzJGe>=aIpMSr<lW%$RuleAWzv8RrfBXB-|N75=wfFBo|IdH_?|GPStk
y<<Padef@8oInWApZJjlXBi*;}6E<|$VD@}zC7z3%w?&Nt2+Z=QXewMP3}<L>;+_t(F7>@QE&)|ubULyvjC{Nen2zHhGH*7|$Sm@luq+y377{yn|#ee&
z0@k#lUd{u8}vQX`9-#&jmUzxAZDzuwtec$}my1nOl@|o|Mv;95!g7@B)g&TRHyv3JK8|&SF-x%+DKmKaH?ezTc+4+Jz^6s<sY{)m~9&h%moju>Z7t7b
j%_sgHKKMQPyDZK*-^pL*huZgj?eFYtR-R|H`3?S{fBVj?Yj1m;lkNCszP#nVzC3B0tNrbfr_ZNkW%G(z!87{#V;RpFe`mBivddq~@|`TzbG~^!DI<T<
{=R<h&BM2m56bRkm)xg3-_1(pDD8PyyZMOqoxD2Fltt%cjIXmqZ~r=v^tAcrm(Jf@Yt3wU{@}d%zrX#q;luYYub919V-9|$t(kL@E!eHUIiBC>W8Xa1^
X+VG&qkip7E5~GyvUn>*<-fs-qW*-Umo<#JbRAb<TT|~^QGs`oRhZR{4<C5$r82p{oOITpZVoK|N8vCo%59yx_RuZ@ya>koaO^^0lqJvpNGq{oPD##d7
r%Uomql+?mqrz9xc!Qj2yK5X^sb5boR<8=LY5sytz(|Q<DAQ5^hfJU;9p$Y-h{%*YbSl<_+>d*@CyRCYL4W-rYB+CF@yN@ST0-isnHNFT7@MTAn|v$y%
?ILo)Jm@8nZ1FP5|Qaoz`eaYz0rCn5j#v4G!~-^izbGv9vloa?N-&CWk_gWB?^*zL}~^!#0GIXyWeS+|>?`r`s&HnM;*7wua)S$VR?o6an8ZqHcLqmk3
RbL_I~AIGleWaU-9`}!v_RsLumxbK|1Y~z!A!(HIDUJO^ujmaXOmRpwJkHHu@HhHU!A$VVQy5;(^<omW5uA7I<v$uY@l{sO3@vt#1dFU({XET;CFPzg7
J26<!ob{Hy+_6YGmS4}q<=2iI5DPVZf;|@h9IR8$WzKx=Z$3b)unw2tu9^F$^~6xH-g&xD1HDh~V%{wu*ja?be&=8MidEd4_Lh&$zdTv+`(kz8%lh&7U
p^&|*=JUIeCK47zRo4$UvgWr0Bm<o$IF&+-6xkKFT@(e`sAeLtTv5f?p3z+Yq3b|8RqD$$^G}9UABJ4Q{>rlXgT>eH#V;s(}jJ?*~#bT)z)V7Rt|VR;r
;lQc%nS&mwk+_{&+K%W3bGzW3d}ppUJh)W94Y(VDlmQo_uu9TFz8Ve#08XI=Be02Q@bg50~GK?dJUFrx(UK$22xKubFe2eal1TYQ&~4Uv~E#m7JKIWzJ
O$;vW_xs~QiMONNyx+v*9)*Tt}Daq{JjBbI+`_L&v$S-IT7h7sL4X#?}kO1(F`5Id|9nQ>?Nn!Fl^IUjhq13cVWIcNFHEK1HRW*|p8X6WtMgq)?pFOEB
T^El9fDY;qqznJ#i9gF~<oJY++&WLsU%dwAz#%0B&A8bv|NiIZIDI5Hp74O@>kN3!7)X44g@>UB+AIF*>TRT4M510PNUBxZN7&mTnpSkXT+;YD7&DO_U
<OMIA)^?sOrZ6W6qsvD(%u0-ERyt3Rs34D)2h;()T!4nJ$}h)S6Bgv@@@?@HABSNRCgl9;<#NDs*Rwc#^CY<9tbU9!Uz9(~KE)*U#ljIu<bmRBIK5efE
ZlL;cdk-AT#RV`H*PDZEN=Q>v354^FV~JueRELq!&wX?syyKn=a|zU3q(*5CzZb=yz(o!-h5%)N<JyR?y&ETI3h3d5=e2NFx9ypY-W7ioBjFtwK#)42(
{SLT=I_qCo9NyB$CS_-E0x>9Iuc=ays`0V-VNZIhm|YUhc`t^gQ+Joy*_k&c(*%j;x%Tjb+O#WW!^7{y6qIE;*|H{^cg+3}B%X3t>0%KX0B3%Y+xmLD$
YCiplHbGjIwwKm4b`*}CqWB+m2J?d0Y5-Q1%VpOFt9MxxpC?0n*;mssN^Xv`0As%JJek2Emg>&<b`X&!7x?skuxpPdW7a=>!~W3lryi_=QD82`&NWKTc
d@n)eD8RY^0CUH{YA<kR2B)gFyQSX|wl>ODS$Cl>%b{RfA(jP8&8YAQ*@<Gc#$rp8^%eb%D%Sl+;F&%Nyd6*pQ9ittKl<Sv;$V)#MvwVA&@6X3cG{qlh
D~PD|R!^1|m$r{V`NTiA#FBZr9OjN&i!aV*v@AYxYt9M*B-bmUVNTK2)@hz%kMfT=<lMO|U)D7LaSX^~WQ|QP0XM;89yLaSBbLLES4rf;ekNefFW)%DY
-bJ<TR=Fk_u#B%Ur0MTwkF|R9x%U0YLMm6^?!0LNj11sd{Y9nJZ7FkOBqXM^x6p&^5LAx-=p<cPug(~f8-C-!|{=#B$DDeF7_oJk<Un&kq5|)Is{#V4U
A{bmcAard~v@1?!<+En8HC6p8LA9`!83cU2>gH*0B~5TcW>-UBK*&`*GQFx%0~}dvK3FDt5oZWo%WRVG?r2pRzCsoe!7(^_mk;@(rI^n5H5jZGIs3wHr
=o#9G(CcjElGO3uj8+`bcMG>9Jg4=ls)UL@>JzIHg$x$cSIlfvaf<$p=I_PE*aIk~vI5!)nGA|mPRXu_R1is^e3s7+D<cCEcc^Eo|vsF8ooN;Tq^6F-E
xk7dbmz(8i<FoqwuzvsO2cxPZb7IrPR;`pTbnnbjuI(VN1d|X5#w(K!^PL`60;1~%Si|*lx!3#ZY<KIr@cVi^Vh!>l$kwj9SEGb!7;=DXK-Zs`eW)Pc|
+&4>__a~aU2`Ka2WSNVEHc3H_WA2?+Fi)8v>VAg9v5h%M$s)M-+3LjJ9RtB#&&9*=A0GZA`ico7@_7>3#|R}|>!jKkM@)TQ(?AGw^ki#tipDieza&@p<
xwUXXj0xqe4fY5^5++@BZ;_(o^wn8o)~FTmM@=?A3B`P+?0Irz!hc*U4L#wj@V0JOFEX{h-cxuyQbn2Op;*arTO1n(#G-0w_|~pAzg0uAcTl7$)3dIz1
@!>cF8w?B=d>b@>2stw6fD&Ej}TRs1sEr)5*%Pi=6-b`QgbDkqqL9_!}ahEEFG`=fQ|(xt_cRsrlS5UpN!j<~ow)#20d=2fmL)p4>dqWlmP2r-wv7e@s
-B4aT;Ut>*dTkw^>TqOwy@JO?{`Fg<y|sR3?W2@(zBL-xNDV&zvx;~#M$o#)Ew$sS`(`J;S6Cp*et3;>9D_B=-{RGupllj#!=c1YA%EG=0#)y<XQ75MA
XF$y_^BqH%Qd=xj8rvW43mgb|gAj{xs=0{1e;yM8X#=*HK5}lZEBiQT_ubTJfld}!|<C>8V5J8lUi9;YH$`R#s#rAdXGNwCb>GBKH9PkrrAq7bMKp@1|
C6^*#d}G{R!GNq^GTnI37`F{R)4T%*fGK$^5&B138>9SjcN)&9u^I#j151{Ne0Qa`#0Dgygb3d@+F$sOm@eamtZU*4?bskQU~h9Va%RaIzcN)DB!rmuv
bXx{T=%>Jc|G|hF@8lzvA)@f_-nG6UIsV&NRZ7w<jrycVm3aO_-);DW~|%|m$LYmv?eh#-Zg<QX$>3Od7s>)*e<T_SHQ(_(~_7Ht>0YlO9+me(m|12Vn
&l9{E>Dfq{y?eCRu5MXyTeUO_K4%kpx7s*Mb2tPb=9z0jUwhS%zM-oZ$FfRC1}fxqK`>Ey;ojD0yE@J9%yVXr3p#mjjT1lU(-BYzK%9frVkz-XK8ciTo
h3Wzw)13JhaxG4`wzA|;CI00e|(31SF>Ij?Na!tq@0FsR8VB$#Wpve~gioRQd!&7F_g_%QcZJSE2Cx?TkX;r0O<NIzpQ;t^uHmR=r&fb=Wx8J~k)F;dJ
cu!tKVVjDunV{gKsm{+!Pf|_C(h@(%=E)WTyzdRXvazH)ea?W|yI_pD@bvOwNjKk!@pwzF*@$vS4B<^dwAYK^kaqcvKo=1zLoSK;7p^M?fQgC<@EwPMQ
UJN&ALGQ%uBY&Q~93%~$B!{e+96tHSW_hzgxcl6hEY8oi=jkzuah{l)Jb5CYL|%EBT!jQ58rD4tF7b>n*(o6yU<=j*{}}I$4@s;!%!4}SoIsI76gT-E@
=sEl1XDP|Tu(j-tCXmMfaW7j`^4Oc(MZBB#)eD#{eX~GIX1z==ZfXl#p_^aV}RefvIBT%unjqLtV3=Au4$8k9#ExNB!cLM2M2Q|?KP~QA`)b-3%I9~#S
#shVsJIa<gGvzvOKz2@a#XVE9?I8>6;^ai5C_-ol7OM^^zM-;?ejO5WPw41~{`xKXag#8Dfqs=t7=1$2v#6izmcB<$REc03&A;PE6*~G`uV@v3ZX6HkI
N+=O7IK19&&bh`cIqoGrdUESukFEe|&ufF?hcb(v(?$Czp2J@Z}ps)6a);x(%P@O<#Ks4xJ}Y7u%DM;H^(f`gkc>0G%iL*ACdN|0g&fisn8GS>ks+F3Q
eZ;{vJFO$l|@&Nggk&1n@`dcJ7kB*PwWx#`}R3to)vG{}l$)Xc@Ok$-xE>7(f$W$<MoWh3<Xxi&n;3k3nHJ{PocP=zh32r*CMV5Lw)2~i(u_%f3`5~Mx
-!s9$xp+C}IU)eaCJYOc^#QWwNHz{Nh5$qv2SS-4`2~^3@?}XO$)Gv1;EH+az5VS8Ady&vuW=dT*~x0=7P)(I%z~;}fP<aTb%OKe;_)a%ZM;Y_7ECYU{
8+kkF55?q!O8@92&O$pH5Q1l#-M_y+b^qld5`$6*OY_=FE44(n5c(x(ls2%A9mBW#qAaW#K#gB8SdoNaVPQ#i(CtAZBX*ymgICSAUtBID}<PnmOmSKh1
`6Aiw00aMT5BEB`Nq^5i)fGAI^O~ns9<_`{Be+&~;GqI0am1wsi~>#GKZJ9U_9sCAP+q*b583IODNrR|LW@6+^w?F!@;iBu6kOHjWOHLb^N4wr$UX0d4
~f%nM}yH#seN!z*rSklxA8I?zU*25UqeBk!7<mIF-KLYfQ|ngs=q>xAd?yqYB(a2|`C_yV}(8M1n@*ZEW`5Fn?cPAZr~Cn!xuyg(<&Njjb_JG``*?kag
Z`7N(;_%3$zbs-GcFpVDoNtWmPOzL9NCzg7H;ODmn<qWaw@m>L(+z<i<Lj-ayiWmeZx4=2FPwHm;Jg4kq`H}*=Nn}6cBXx|EAh@O0!?!Oh1w2E;_U7;I
^vV)hy&kBl1}yF^NMk-;K<O(aAAdn@D-HvEWRXyOz<8i@;<gETMH;g=MD3Il6IsOUb}|0Av`eH!ATu=FYZ2GSROn$7neF(5<oPj*tX8bg;hjE>{k#qHi
*-t5Bw|gx6>~sb6$=11k}!&VA?r49a3Do-TlE1R-E7!-E9e}$hQ_iTa+Tza7uY6y_Xp&!%feY*9xT_6+nK}*dn1H@Vq)Skrp1*6m_+pr<R$wq{69EfT<
B%ZFL!EPGnqjiEx?#8Yv>TVSYhXlKk_k9-~mh=BRz2Ai*Pi5_7Sb;%I1tG{<(P3O@hw$C7!;(+xXc092h(ha{k&HM|LDWU<!T4GQ^BzQ*u=D5fdW{xLX
-X{{ORrM1;DpP|hddct4%VA?mq4bQL*XmXEj{=db`Lr(sEMOCBu#n%li8>-4u%@{6^i+_VAb8%Ow~I3cnM$aIH(zX{4uabBu9o))t5Ek@cCHF8Ef#^YH
!_j!o;^O3K%`K_=hch?I1eaUY&*<5~!%0;ry0Tp0bm&C;$iqWi1elvCiyv3`N55{V}9G!%oyw@UBUV{G@2b&wH`;1>;Aq3(9hp`643>|#vkA(JGav@;=
bkE0QyI(ELph^%+0d6dIa1veT=AK~|UZ%6sQ*xpvT*J>3U=Xx}2uus4F_16I4C?+J!tX)pEDw8+*+?@>Aan+Zu3T9ZssYw@>TYBQIV;BugK`INjMb0j#
ta=2`8*tHX0}$~5~H@s!zqwaCnMEM&`zbJbI!&US2`4Kl0Y}%$PcOmZgOflhj)}Pmee9!n;pl(TXO4!@s!xiNO(PxI3I@tJitt2W{8_U;*ai~P1M3JOo
E3Pc(VmVqJeXICcs(zPqXZTVaZZb==8v>->${fJcr1bt7*s;!_f&Hsdy8-H6Rd5^j4Yg6nW-Rh+ej?+S|O#9yVcS%FTd=VAIKV8`p`~%Ms*W<RW2`$jW
kl^YV97BqtA9;PYAXI64gX>H-O*6@aZg&s*@DCqA3jeJ-lCaR7-dK8<<<dWkVOL=h8guo2KNih*PY5I**6f#+qVFHk2Z9Rpm{lU>f8f2Y1E4DZq;-i4S
!WZKQWr;kXSaqtksLfM3yk~KGn5i)qeAASjQHs%xDSir(L_0-Ran>T4jvXPJCA+SUO3yymHQ2u0s8T3y8Xks!UHSnP<#(HtdAK_g4J=P^LYMm(j5D(-B
2<IDSuv<)vEy86jYzj3CD!^8s-}>u#SnhG3)-<R_=A?LDc(X*}#AXM#5~GRzA8-SR!Hhvo(hRgHHuIfvEit+LWMWw$E8wAAIAAx5e?T6&RB$!ei?_n9i
l-=^0^j67e@pCDM-1X*?v<#Ta<K*%-wlv|Fflk#!dEUp12@OivtqIvMBs8w0d6rFAH{xgT1*oB9Ih5s$=(bjIyJudVgnk;FfXwgrmJ57UJ!+2UHO2{S_
z>#KgoMNAs*P=<4xIsBYe&Lu!#I5b(VMn7ZN{5-JgOs`1i#NB^&4zwON6NmBp-ZX0mI74X@Y?pE<ynd;bxlFcaJ8GUxeJ?YEP^e{5S4f{*M=OGeU0T4M
l&DLWlEG$9SdbBH^2OHoiDC=2t=i_p<fEzgM61WjZOFgu&KA@=wE1oao$aDwfn2OUOdxDUcGN*vo-LQE6<8(1?0rMZ^y9w4_Q76Drpu=uFE!aTr355w(
#tg3<Ya3iTy0wj^ISiQic#2y_2NHIiU&OF)}?lULll@#y}E8AG-#012naRD#sJ)sd$v)79|`SE@v))*p!Zd@XJk9BB+{6A4IDIwbugC~o?73GGR)v`kQ
ObRpW8k7;aP+zT-izrY!3X$IPH7shQa!igSQbshM6(ZX28ioZLL2S%D#JPP0u^b;>6EELj7-&sSVWSj;@E7qe&A^srnZq-W-^t71q*uXYWZj#6cyMOcE
5KI3diW#hSckISeZl#yv;ouUeT)LRZ^OGp+yD$Oro|TCa>1Cy2WXfAEa>9HhAl%BiVO|JNn*pGGC<JBg?<LW8-W+av_XL(_P7Z(<U<ZV7)YTIU<ivFP<
zOV>$ooHCm{52{W$gsWiZ&(i2>}b^ta9uAF(se)bj}l93qe0+C|xUP%mzk#Vo@4r%|<l07RX-yCHIQtkz^luW1k*$hT~Yo|5QyHUk=oa<WFIF*%h#v)I
JY!0Z;29~d8BA^y_Zh5;d8F9|^E4L7DT>?Y-D_Nu#ag+Le*#z0NDcxYf_Pz~9C#K(ZMo<&T_gAI8=7b$vDcf9hWaJ&PsX;W1H;81NUGF&$N5Vb>74FVS
m_VC8)ma+>un;nh~<TfoqUsb)4-#8$~aAp!cCkwz(J{qA1c-tzLF*>2e!#d<b=JzJi;M4Ik!>6jE9&xP9Jt!iQ+d8x)?;=<bDE&toMS*|Ii?gIA!Quk_
TB&&i4nFQItUHosN`1v<TKrEQRoKNanUb`p8Y|TZR2pT%u9xUk=$|djvG{DFm&1K}D_8jg41+X~<Nbct)VNeR0sIH`*i#iaf`3gK7K(pdvFH3dkvePhe
8q%lgjM%-i573(UDvk7nl2v)jUyjq<k#hQ9nr{&qe*0QDw=gzV(ph}8RyCwe1>;mN!+D^L1_<rk&}-hSgz@UULk#XkT~R=0zdO($5Ptoaer_K@?wbhg>
)N8Coe@IZV6?Q2p$l}XZuU}!J|1iMD(%g-n*BA%d|3gMHA#seN{vKEa~~;;5s6co4Z7r=YwAB55I63^TXRpmG$DdFEbKC=iNm@a~KY3fD3VV;lDf<b)n
uUXA;If*w^{n-F!5Eq)W_OzrF{s*Mxq=-jEiPF5%pH&{^J#$|)!DF&&N1c5Al(SRC|DeD&b4{&Z>i*RFxPS=>+B^?~t~pp^P^;s%&3!|DtLSL&tlyp#G
S&NqMfj<TDOfp8?8Lvq&#$kFrqN<A2yb9gyddQO)`Lbc<8ddc(ay1C2yXN1AyhX0Tfl$(LMeDa9=#61?0+w>pOj3}@g*|mE0TZg}WRhd3@r(R3IjYs|9
w3CoEzs%|{>GrFk<6wY$K5G=#uBTh&q+YC1Odti5iLuB7jo(f}ZhN47^JD{)^-QZ&Pa+L#;awv&fhKu)^6O`OWl-+$!0MJL*}h(y*XsT#@{P`hiXl(P3
aukQt$8wK5K5ufNewUD<*J=kwvUoL9uamt-?cpU9M6aPET#JeBj%ali4Q@W7xhj(+NNTj=mOjLQn0Zq2)|)UKj)E?Jstf80ThhmPqsKm@4+@uM;}BGyo
aakfW|%W$(u|vGpq?6A|8T!+eza&#0Ln3HJsL(KrO61fc{*`V-o|NQ!GOn<~?PVU0xXnOa?<u4iKJ@Pah4V1I}AMRy>dr332Z<*TvX<77jk6<CT>nFos
%ARbpL#m$Mn8Fn?Fw?0I5Dw#DoV3n+$<dfpjir=XU^rc>I?(Mob6r37s(RUQQz#ad!+=hbaDZr7oB2Ww%1cTgCQlLl4Dp8#;>XQW%XZUA(6uSFmzaX^k
F@X3WF1zJb20MjX1ytFOgV0{<2{G;4RHA<EMf#eeL;k{Qg0}u%$C6Zb|RiSf{FXapw!L5k3{$ooWBq*PHQ=Bs$3m^?0m{??zl=$t!KZJ!1|C+U??s*`V
P>3f+pU1p_lrq^K^t|_7)SRHdBuD{^$r)h1JWQ5Zj`4p&E1ozv04RmxJBh|71jVM4-*1Se)R!mKCT{kCCh|wzcP$+Ww8BRtt93~~j|`Y-jy6!19Gq+d@
oa8Bzz<y`mTll-0rTW@K=9y;bEr4Jjn_@=30-X$e2xoB3iqoTT3aQ%-)j}Qs)%3YERbl3!FbE=_D`A8Q_|42D4rvTMH3=_$!(u0+n?HFm%(*tHi2E0D|
&&)a>qE7`NB<Rj<Mvy^OhTKDW(FyNnNdpqd|ft55oXZ*5c5xCkwm`XpaDrQ2M#kvcK-^lXRJL;O9^uqy%Aa%l0!nU^0A^`Ti=egTEzU#ZTnc&<$eIAy<
`>HPI2F+O+Wj8iRSyOO*G(X9PJQrjF4!`dlRJv5R7Sxa_t8#rpEJB=RAZ{$OcwTHZcH(WD8I&~VRf=CD9PS>}kix*4<f<f96Ov2jN`AWXJe{%nK&pHoN
3m7@ka7Kcf#q+_jMmJwnA0zszrOCb~A?`lD+>WhEmuD<dJB}yLHJ@6MSjuHAM8=>$oSem8HC0P`-lVef(g@$L*jKG7pu)0IG0sMhy$a31H1Bv6<4@O1+
^go8U35%ci!cgBPbKweN(4EnRSPa^E$ah&CCY6kHSzI^DY%nP)Tw9NY*92n0|F+$J=_lp?V=D%P7g1VDJh*ABS1cNYNT6I!1OcSEFouA<-hQWU+3^6I4
I9#ixClvsR1)|t+ZLeg6%3^{y&QwWk5*Ag{Fp+L=U2&$qQtfhhvG=~Q7&VS+>~5x6@D34;+?1qZ|iCwiA5Fx_&V{XBqT0<?vB?KgbVa=LHdN*(rv^!a0
{}MSP#?7ocd<Fifv(QlP?S#RHzyqNe^8s2?1imUu%?-J3T1y21n8D0r?0%R=0QQ{YDjLDQ8m82Z6k%?0J?~aPbl$fTO}(r!Auu1bE3J@*Ui(wX1E7@Hs
A=RA6wM@}Wdo!+Pdn*}0Pa_cg=YmBpzHmWt@h{h79Q5JB3;wV}G;TCC`Ud~VAzpYT1skzirOa}X=3qGSswJAWKn8Umpx+eHOco@~tqfevm=ecOViWp@*
CinVYLFwJ<H7_aIbs4_Wcc~f+;YmnAO3;lFC(!T|T1v-w*wVYed$24EZPQfq6%AU{6$#@K(D)Pl0004t5-N!D{6C|$-n<lS8iA1-PL#F4Xc+WE0V#r;~
Pm*^IE_G6ouT@VEmJE9ast+xE2y9s^Y30k~gU^rn(7hReen3CuBRN}uO)=p7E$LxS?)ZhlRB$vt<UfP{ig*DCUxx-G$VHI9V(+nay9hg*R;j_kyj5%S^
t=>7Axp$L;SvU27}&5Tz9_mX)BZE+t)8-Ju-#-tP$|g;ZdP6KT;jYjP9Nci-64yHobgug8MtPHgP^y^_FvmGK*736zg4jYhWkhV69-<pDA48yXX(M@68
_`m{5y++`4jjA<g->4tY0?z1UOQ5BU#uquN*{mquG6HkKQSx2#E)CC|8h@eL`#L%Tn&ZNPzpm0;p{NRWUbV#<s>~yA26ntLpcp1`nz?IUnC27m7Mo+=W
%^#Pok0WFqw2#kK7XSeTqk1?w}jh|$T7r~NMHO^W=IJU{pq*$0rdF%#P>Gz$ZyRDe<Bj#$~i_vW;W{*Ru~@P}>b!!BneR{;-*{TVcY5qH?416o0uT+$0
UN8)U8aGR_7_qHV>ic@_OZ0R;={^ONIYo1|&d{Pm;lD0ll-6qB1wdH~4Cb9(BdA=>Ck-lE(?^axRS!>%B2$-&YlH5NXIj0IpnW{?iU`ilwvv|4uJRp+>
V3Xr6)tDBn@ySwR17I}5iH9dO&yb_NElQjz?OK-n@~Q()EUP2KV0=PF`Z&whOKgUaO(AJ6p`jKHdrA>!+MWJPC<(Nrf>zpkNMN<iZfGVI1Qa9(r=1Y}y
J<t^V%r#<=*51#_eTrL%M2^4*BSt!)?oQ^TKxcu#i!bes^ySZgTHxoxWoiSd5xXNT-yENr%hNZ7rc#zLh@hWSE^i73rY=-xb)nLErFQ;|5-TL4$}@*_z
yIl<;UdDLXqkcFewcVT^1}bDkN`pQ5jZlw+K&s$x`Wbo+cu8qf>e@q*%lfwq_)US?0DhaSUJ}Vy{ijdmB0}>8TqR_Id{d56=?yFfxQSeY&0370r?NL-6
G%=dvx@F5*MvWz(FgDJJK&A8wP9#Df#}cGp2llYM8<0VolOhWiy=c7JRuNR$2L&jH?tZ!dZvTm;0F*9VogJeV!x^Iz#F;BQ+Xc8gQle0uQ~hgE;(Ctrd
LXI1iI57rX&Fz};$k}Jr6dKFLADUR9x`gSGkOHNzy$`X{=>r;0&dB6N~^88zT<^9?4^wJ{)`(T+$j$)V$`QgAt6m@8^n?hkw!Zw_pRm3{#<aXunMM;lv
kZekV!LiN+ubQ-Efi~sDfahH(Dpbdas|Vrct&;JSJ2mZDhxwbQ!H8e8FHdL_xM?!-=q@CU!;s~m$!>WoHEhzfrHOR`(U)rFq*oRIgPg7}^(nfwN#ei6I
^B9BolZi-pJb*4CpN)NQy$g{5eJ{>l~mG<IB9L6ObMNq5N^8Un@|2^c)({8E0FI6!Qq<#6tZDK5JcKQOpgsj&6O$kBTyE>^e4|?0@dxUx<F3aHm$<iA9
8{wktOSG<$aQbj_SpwGmqA23<p#VOQ5#ijp@2$JZavE9g}rsST<#pHww6rg#fr{egDNJAAMxxA=2IDDGHNz``|x8`aHs}!p1Ag)D^w3;J~FbwSUhlMkR
+9%>c-rvj}Ee>Hs12tfUo7L@^MoL3G^{nzRU;PFxJjmtvn)SGrCAV3wUKyxl<?A$}ysq>G7IS~aKq89XXW&0iS?Ku1U4lryma_qs3L&feFeHRvr^oTW*
qkGneAs`50dU0?P}b8$ag8Qu=w18OdneadgNU~#}0+CN&*F$Z1nUO#IF&<9ZAXh>1O>s*vw?J2jQJX~<l9}X*pL6Ad2^rju`@(8I3vdFB){i;q6CFJnJ
6k2T+|8#$VWDDb%Q(7Pe4Pd4GFeDzb@2{xPBKaFuVH&x+?Wk~Ai<v9lcqoyQP{~z3#v4u4i>+CfcVX>l0O0RYNdxCyZ2c$utG``A1(-{dr7jDVV<edfl
Djs$6TS%n(e_Qsi9O#QPPTSZeIfrL*&qe57vH+%6>|8@EXO5IK_tVT0#4u>b;c0rkYr0ZDCw%PM3^fb$_pc_%zl?ML(M>ThrRp-Z_qo^t!~J}{p9L4k=
V7QuYl)~mn2Am5eY}{xJjxY;OngPXxv-3Qq>d{xdu|pk^&!kOyi4pxWT=M^JvRhw$>ndV>>DdCRz6qZ88b9qnSb+JZR$pWpQX2UY<IjbJzlBiSCk|kZ^
$jpC(*Df;?*fFg=4V4=nU7R-OUmuptc_LnAWI?^q*+P9e1cM^%l(X84McBrC)H&FbdLJBq2&)tSA^W)LDQ6F}T!tQj~-14RLCpx{ifnM7vNow=;+;g*s
^lGNysAWcAzI)DLVm`2lj4@VyNSTHbfFZ^M+YPJb-9cUtg4qJ$Dxu31f$*0$Uiur#n@SbwYW;I*Dc_=bM<AIR=hVG<Y_FN^RdTsxQGDRmn(X|`^B9pnV
yz@#{j0$mDvG@?RhWatfL*9UWs%>bzK!TUTZXSj_mb7Urm9prw_|z&vB0~RiON~Ud2$BgeV3=OG0bTx3;7^n0XjgQr_VOmxq*$d;L%RoH7NT-=)|0#5O
<;3fDg|3tx~<Ie7pSD$2T09^hdV}+i9xceulfwj_=%%(VDiLr(cI8gHzD-Cqr@)o3ua3MP%s4O9?OL`LKbwM%JdvOUo$zWj(7Y&TP`q`aMi`2BSjcg+N
RA!(~gfp9T-1CE@<ees1$))wRBC(Bb*f>HuO|@18of)i}q`H#*o+}MuJLq{l}s0HlHBM@&})=*+m4}frrf_5|klI0xr4ru&;bB^JQSjS#9T^t=p!r61@
5{TO^WfgCiSbVG(87jYmLS8PHHj<P-0tbV}Sv63|A;h$ynd8COMsol?<*|GlIMP#)k_fqo$NLp|i!M%+CZO|v)c3Z$&r%+-*ovauV~0wTx}tC+$VAZ=h
d-!J2`tOX5pDtToI!Hz&k{AAFUyQHX4*ntU)k<vWc-c8dV^cbi<rjamOfCOp3DTRen2a!;6Y+Rx*gcb_Gz%2u>%b|!#D*oIn%wQjzRSB(JD?zW<IIu0b
AY_sR?pEF!L_BMD05yYXZv)KOtsrBT5)wBDY6!OpFrXJ9&z$rldnO1OoS-~kuL9jtKZ~=zF?h&=oF6l;{SZSiR)T&oN}5K{yqN}2+Y&bRWD{#X?JB+mo
_KM`!vapen^XDvF6uB%s}GbO0fm-Xzf9~;c{UWMz+|_dzki!{sOENFLSTu+;>r<U#fZu}&yt%d-49$qA`H_d6D0`U))Wa6=sDuYj2fZh(af;u{(r96&8
3HeJ7Y>YRk2Be1kAYaC>9Ks2Js=<7{4D%s=&+z+oI}0L!9`1<5khcBg&hUN+0_)b=$b&+gi2UY7*~j$>!5IA8Zv}8t~<pk39*%6B!Syrc{91F;n|wUs{
cp3b;i;;>;<c0p3ID(%Q#*p+#}=88Mf9t;$s0uIBz#S13_OPCpUXqHs7Cz)nR&Pg&6|jpVa49OB>-HMVQwn-%`sRLYv<E4Y4pE9Yd@dVH0v8C2l1uhkd
bF73TgFSne7X?-~NfSr{!F#OxN%|pg&vNvq>m6ptTt0tj2B%Fw>u3{wk=-q%Z@k~tJt}ZWr3hfGdD98xKXe=KdJ?UFrph>Q!UmaT;Ma3ViKF8-f|FB%C
geZaunivAuKfbk_a=3e`!l^N}>{3Hn>iOyBh!W*tVf;P=m@=-$5NPd^7*Wll+v|70*y-~nsd|?<y9z3h!+Et+MWJm4ONls9oh+1`OV~;D!5q&a(MhKxd
Rcodu5+%QmsL%ttDIQLCf))_yZG0)OJdE67_s;!S}UHJq8&#p4(NIkdjO!_Rn7bIF!=zeS6!&@s8WTR6HFiyQOrMg6V&up%QP*ybom*ie^iNWkiV)>@_
sZl$~VLtH>?d|6dT@UOCH6?Fw#^5F~GJN?qV^T3sK~=Vr+6m8MA8UpK>rzp1ZcK(NCl5mkKj`)O`bEMB8wBi}-hLF*pwyI*UZloO#;|iUer|hKKC*p<v
dvr2iRfmGlTOGk!e=n85V3C41k5f<A&+1P=N=Mn$FXM^Kx;vqOtcutdM#zvcniC={aU>$)J~v_2gTt2jzmZIiO8WMUe6ZGPiv$f=Rs!X0r|FU8tRPEBR
I_$=0#?NZB1SaG#x09Zsn8QBW`2sRIZHZJKpOX!+n0?XQkg4vnbC<q+GP|8lrCLE{>SC~lMz*fx+1Rhyo{-lzz;stBeAG6QrLZ?aiMe=USL#M_;_>Yum
OUFE|dMU91t(vJ>+j}kesu^M%B)$<$rkg0giWq$MwWzn%Ed(NB^QVXiU3MTiSRU;7tHu`wWl4v75!QPYfr3dt1ytnULf)V*t}ts^b2H+%|DYnC*0Z!Ev
I@Dv6~Ls>v{kUEr4=Y;wgFauFYAnIhNu~V0V&FSZ3&P9pBGj6%g!5Xsn^yA6aS;jU$({VqU#G$SGzS;TW~oTlwuKr*iCxCXQ$X_O|&|ls1X$vNGfiLxZ
*ZAPRGRac>akq+bjm!lpRdCDNuXJ;4XzM3h+bCE)v43`?eA{kh@3O3~DA(;AaZOA%=?x%k8R@M6N|Qg^k^QpAwVe3Nnoz8@kKZK<KMxJ_=^^j@oZRm6r
QuuQ2|$*=4wGBl5Wwt+CH-+Q=;m(#Jo9PU))`G_ar;v|d!Pl{q8b@+a~n&0R3b(k;?AAB~&DQQ!w%VT@*afUb_ED8*eA4&bQ85!q$_5pee|0rY*}A~X)
guiz7Uzpgx8DfCwkHwr&pebl9uEma8Ekh<B6;d<2gYnc3OmUxJX0tbHmiW(4}tn5&2B+P=zgfx#_Q?gnLl;&SjWPv6nuJcVWHiqpcl$S=kMPVceC|hKK
66KXw-o8l7q`~RgHvV_*%|<a-4vf0R3W=R{Ex0Y4nkYJ=bippi%n$$r$Jxg~p++k>Z6cKFO)kDg2)r?~gdxUXu@nKa=(=WsM`;RR>7fOHvDl0VR}ln^3
vs$7w^>R8SoLO+?3Ge+)II{QZq=T4l?4@R_{ardRFv=(F#-@Hg%TCnxVWvjvCDpdf}}pd&pc-93LwanBGetQTH<#2yi=j*XVbx|OJonD?be?#>Y4fwvZ
XS;O>9#5K2a~w$XWJp(mDF6l5mv&(XJo0J({;-(jNvqR82{xeP&N%Dc332B?<49n~xMmvsHIUoat7aP%9*#8aAN9zQlCBI*DJi&S^hQ7@~RW402askiE
9p!-!bgGpJ>%zd#YR%)Ps$I+_W(Xs3#xGC7(szI0Dw1d&b-z)L(~FXg8nYi2h~?XwrBVjn=01N6z*r&&skU;}lyi|VSBa#ouX0LUAg>2ePKHIGB@*{Gs
u)9N|2PsJA!*{(Dz(45^*Mk2~ZPyt3|<txc;94A?{)`Z60hh*u1z+YuMX5B+cx<)#-ouZ=*WNZ2-6&;~a8>@kXfl(B<f!esVT@VzIRU2wX5bkuvve+Us
Q(J$m%YcbWNl-S7P7-4<n+)CpC_bsz>UUA8!JJ6nZ0hpP;u6t|K`-S;YP8Lu*A)?`qS-(*ke22KeG=t93xov039(hC0k@cl;S!T=EcK`E1AGHa*<l}s=
o#9|YVr`_e|C1>u?j_+HbbbgOQ9&?E?q_HBH-kN($&8>CNiq5nC7FgV{PH890A;97+?B7(+m8LuTUzxahlv8+N%(f?SishN%K!tmC+T}y~RHCiFJhPGF
{Ga?m1$a17MhQ);uZHph^Qm@d4BvY#e~DX}Rpsi`gWGSY1LFWY*SEYJ4nPpvSO&%^hEH>k!ehvH8g6+tMblirPZDOL`0y2coO**iuGyudiQQZHXqSkjr
gfz{$qoBr6gdw){NyUS|CHM6^ljyCPh+aG>R!Wh;f%j_jrMy;U$8yYVX0CI<fOCGQ<M^hJzJ!oxG6y!xpd)w+Iqs<+1PQ+`<rtJxALpR)RGR1Ec44TXt
cqe^=XRSm#GCeM0J*j;oW)F~73;JRoZ*pg3Qy}GCTXv#c4hK<C&)_l3j1{P><D=uUYx4I}F?6hX{s=3=dmS~M*Q7i>oRdRD#(|(nDP2NhpU-EoLY`;@M
KSq8PPx2x^gy)=Qy+oqxsNo2dh?3oF`Qo!qEtycz4yv-GV_0Wf_3WYm@QC)Al+u?fPkUCM`uD%_Xd8p`lg<ygMabj6p%n2G@@v|)DIL3^@Is7aehW;Q<
nzel6*L$oUGpf;VN#(BFiQYf7W4LY(7^Zp=rCQ@HBB%=hMkm0$PhU((w`rlp-Y|?wC42Fp5P>fX?%2L)Ep&~PH8^5Yf4zFXV<kT;0+fqMbxgM$QH1DZ7
!3-0)Ak0E;O(;t`~%YsR#NbK~Ht#X_3d(88AZ1L%&cRohF{ve!QZ3)rwoG{wa)J_K4Vgex>#a;QuN^ueA2~%zig+(N>~g8`H6GZBZnQDK<Xemih~H=WH
N=uFe?PvWo3@ix5*IyKk{y$ONq^bw$?@!X@r95s*WrX|v9Z<^YKS&3VuwOml3^mdDqt3FLzz#+U+Ye$)R*G!MvxNrz$bSH15h8FV<w<JiWlknKp@`ueL
j!PEU0Ym2QHZ<OZF(nbB$M&Fk6UQ#WnEUH~r{Hge1aS*rr1GM|he#==xZnWVEqoc4XN!xROlt#<iW7?={prD?RiLMVdNOoR@C<%tE0rp?3E3m?In=Nn`
+D4*qgL(5jbLM6)rM^AN9z^$Ok3jCH*d&|Tu!ms*n8a!nwMXzX95glTN2wt?&E_biVK^Y-s>jDBF4`1EY3+&`H8oFHSNz%jCRL8v09!z<QqnzjWD^)~+
6vR<cq|-3SEP$h9c95emlq8!fp57KHS>cXLlwj7v6$dzj)kHn-BZJEL9soS(kO263fabMdByN{lAOd&xOz@Hc&Zxp0P?|qJyx37WH%G-?LXj@ZI%as{%
pka_@SdPxE_TctTnQrg#;sdDl`|9*KKk!Gf3$2-d@C}6d8Ii+HdT^nlh#G(=@zbE<PddN0kzyC~?tY`x;{VA~ay{L=AD(6@w>Y0-HU{eg#%))_f4E!v=
TkqJpdYg;<5rg=egHYpWRPtezYX6lqk6ovO;(Z-9w<jP{kZdRaWX$Z+N2Hz*(x=2SWNK(w&F{@NCUcmYAm`Yg8FAs}SPbv5Mx^d0KBC&q*#B==DQLzd-
Q;eW7<U6s{DHQfyxC8`9g#g@#Dm=KzQr&vx5GD)bzO-Z<nb0l063|c4@>JNvC4UPYLrNc3O#a0~n3XVpY-l0xXcW0e)2LOGvgV}ZrPNC)kwL;$r0wYle
T=&<s4Ba7AT-DT~a??~sT(Kn94Dw{Ee8k2gI>nR%DXcgu5>-Z|Xy+NgQ|;H&`tSbDpCQ9l@q>EcXH@c{UI3Y8Ir0TpAIG&NU4yrHxgb(FPytmMTeLBCp
KTNEE8*T#-3s)vD~TZHf+k=0W<rRE#6`d1FnM#pMeYPN0LHxZvZrs8kqE|Iv|n`eNq{>OB9Pj`RiM`nE51|8*7Q;f!kajF!oKK<5-(StBFD1DRo*kA-m
165bZN!%TgNkeDoJ67V2M97=NHxoDbi~_k8&2fs*F6hV^!S&0uoNt?jgXEZWp)IQDcc?Ga&>ISuSXfG{dP5S9~Z50LW|YsZqePE%YKqj*Ugbnl|iR1(k
zx_#d1BT0YSq0qu!#8+NQFivhx+FSIGE*X7+0XEb?q-yh=?nJd<vMvvKlvtHnSDn5c?fHxDnZbvHp@o$BpQ?a6WAVu|&ahVcOMWt!~l{>*w)KNnwP%?L
(a_jfhn6}zx7bc@8RCBA0iR!;CfZ{g|eS6@t*BlIKFqY-~DwlL^Aq7es9twfmsN+pmVS`TbRyo|ZZw_ii_S6nepwLkT_3!$PxtcUHba5obVe`F8Pzbd1
TF9Y;$z><x%6^+GkIO{x!&E0>oU+!v<|I75RGkjp4_q2*45M29j@`G1n3ujP=6I=)iwc6{B`7Nn;O}@!Rx>y9+N613dOSIMqeNgB3?zg*S_z8mRX*~da
_;p_@CT`n^3^99Jm-VbJ50Gc4Mx^m4ekLxk9dOJ^$3G=<6;opE;>~{$&RBwD!%)}pk!+dU~{3Co~I#8tRm(@^iMD}ei2^Bpuf$gLc-$<-&TDUXb`jbU5
vU}>bmHdIl!a1)vx6enlN|~um)A``Y3oBu^FeR9N}W>`;Pf~uW$kbiVPA?agiZg(mc056`d3=r>~i%i1)TvwWED#j}q}If~>#zja98e{TTA}A2Q}mZvU
YXj(vpI`|vAZTL3OLuV2}SiVz+3xo8LCg24bhc41Q(sz{~+mt>#`s$PdEDY{4sQ-p2mUatZF0j41;xQ?_iU_hDqTQvz|Dy{QC8oHvNXkdy-IZ(_z>imS
-<w!n)<;_Y_YyW@<T5nJrl&3Q70bqWEGG}njw_)lYRe6BTJ(M7(_e$aR#dNKu6vbRV5yJ4QXP_Rl;N#G7iYjW(K8-^34d$2_4mY43m^_G0$&Yswn>VN0
x3e|K#FC8a88_Ifq~ezyV^W4XFPwM90ye#{#{cg!hk&-Gva0gUrO9*)O~;DR<CBe2y=TH+(HW`rI!mH~GX8`58QJ+k_=6Zl9J{U>%>cRxXHaB?zMpSAC
DXY$X3t14h9i7rd<l>&HB9Uc?N&LEcxblwgKa58^P;WpY_CIRN+vv{{e$<xWUe%23-^Jf0EaPtiE1vwDh}H~oQ@`xqkb_OIv!tEUxFV(;j$rOf$0wCqN
yc8F=3TsAxkpXx2?(iM$!{RU#B0v42xrA65X}L$==yx=p|p389t{v36&|Irvy0JbyV9B@eyfn)f3Sz&O)=E6}=2I1EhVtqz+G!hGk#XcDmKGm?7pZd0*
6<9%i`!MbGui$IUvZWPB>k7(!gdBOerIMrl5*w`56B3qCc6WSlCVnE5b(MOe5AuD%`zQUf-L*liX|w&JrbU$!sVFleZaQe)b$>UTyZ?0a`I#HrewJ!K9
9@zCdltNX@rK1v{)P9owYwm@WV^f;{{|L;jr?lIJKnS)IsvyJR|x2p;kWv7Pv&`Q`VN^?5XtZw4nExb{SajxQ5#MLTJOND#O=-ZP_;49eQ(K*4mqnU<T
>ownt?tK+U#)}yIYvXzePJJpHqG0oa)8&un7D{CPg1FN96cTz7nVkO0do-p{9;y!WNiG@~TV}j98$>BB2=rHfcOvZLK67dfn_qCEze|_+mX!t+Gq@HuD
Sg_5kFH93!1^5}O!29J`=AXeU`vAuQ<J6)(oI=QZW*KqME|Gi0v)&*guDGJMgy!!E<cb%4p;?sX9Hbwh-fbm_JswG2(JPu^p0QVX&^nr_%W=QNg(drPS
0MaVmZuH(Xi5flh84mqrCD~cEvD-%$Y>@JH=yvEd=J|3x2@IB((sxRY(YK_o}jrLL$2W6Z99HCDMoD?+-LkM+9{<5_ETntP;=2#a5mkI@9njZmzh+6!d
hvg6W6XcT?KG;Uh;m`)^3c$49F2b1nZ}x!;$;l&XI+Cr_=FOY{f!x}AKY4!}c^PWl}}?Bvg%(kTnQs!^;w^z@6y&Ey07hZ9QevawtEhgyyZ?jnPB?$s=
jQ)e=~uat$iSU>2*Q5IcQwszE9jRK9a!iGPNkAfhe)HD8;a1_zF;rzbr+;R9HUhF5<L?H3j+<{@&8=NEK0&k}?1MP#Mlx}EiAK2H`o#58eyIqmj6c75G
p0<8XKf8F95Pg9`K`64|WOnqsQ(0nV3Fa~B&{^o5bwp}&PR)mNtPUJ%$P7J^Z~RJe;N+?%3_^|;9RgYGcvFDzLA^-D?Ry>I_kLgT%yP_Ll@e@C%}0aQe
x~H)uG=nsFgWUpS8=gJBM#RF)d^eGuKkc`gc8vJhV-BI6gqUkXA{)t$fCE7xRgg~{Lr#Zo_;0biQ)-zKE?1!TuW{OnD;>nK;d|_Ouwr86k<TPoWcWkL-
Q6?vye(ix@EuC&Q2EEuxfHbLn4J6JQYQPjC>fXCQvUzVYAIpoJxY_!z7|*f>ZsqvpZpl6Sqpo0|qqwgkN6Fnu&xBN2lPeRaS9=T=uXP3+DWEzhC<!0Bz
>KIh<YU(OF974F$quE4MIGD<i}+Nu@lFcR_v5o=hS^p>9O|OHZtS6-m?OD)S30B-hiH{e1xts2g^5(izmqb)>d&>?&wq6~ts$gMo<t%wHYqrRarh$ttx
n5HK2tc;4e&86~%xBSgk3g~(F`r_O8_B22Wo$x}XA@IzELpFB^A%&h|d8vM;f(L>A@auD@SCS$?+o)XA_SQM~A?4uV+(3<3?>F9QG?gPCV=Wa~%EQfkA
Yt=8xr`AXp3<UG4OitTB6~-cfjh}EM?S91eC~G^cV#9W`dIS&dEJ2hhgOL<?OE0+8?H=rpa+x(0$YGOO29tJx6Gv4QI|@lmUQ=~1K%HOl9sNBnKt7o+J
G@CLJ;>HQs{~9@>8(c4K@v_a)p?vCG5j=#&Lm?`nYDeEQ0$Hya0ac`3xM^t;a~$>kU}j+9d@O5ZnfYemeUl3t_nTOv308-k>dX7O5ZI8nl{-54B~|D!R
$@;86qnnfYPN|b^Gh7HFOF-n|Yr#V|m$V^EsAy8UZiWHaI%yCaPJ)jNXZ2-)P0V>*mUIiy1^BZ`vgGF|Nf1F6&56Y{h8o&jFhGb;UeLP}Ng_q2my}Nt5
bA5lb0HTToD(gI&X9O-QkC&58gT_)2ZA;tXRqq(BGDjXd(K4&bF0>Ts~+C2QxjnvuV#pX0GfXQ^(3ztoU$$_q(KZYhn>IO>U5tK`@2th!1EOi@Hn387?
;&`#nfEqp@nVMfbV+U?c=GEmiyzVpMR!)tTus3}+T7;JSX!t~)ioLd+3fH!b^Al2I(&ERA-1YSpOAVsYT=l9h(Q96oMPuyq)D7L38A8J<YDU--a{h(P_
3n$<{I%>Z%B)BZSD0J=;umE#i%XM@DSiJ<brkOnl3y~6F4M#VD!Yyt*5V-Q@YS3jDmubXyX!$e*AQ_*gt#}%o8b`$ll->^Jnq#6FC4~vx740tNvmS1aL
SHDb`S!>D9T<=lt%uN=^+fa?(am=(=44tocbsr}q0B{;rl`0$5i(m&lXJ8?>@lEPN7pE}fUIIK)PanVv1e9e)chdhxYm5=7_gC^@e<o{&E58TR=0%2NV
6cMzOJY7hWAjdYl<hb5?dh~3<wrbAo-v-I``x%5$;sG&q<gJ47m<6enBm|b#Ad_RA`VAtC2%cX8EyrSVu4>Hc(_SM_2j2S1l3FJf-CtaeI;7;O}jj{Sh
8IxxS!~<4WX0iut0LlpnaSt+5Q^u9T`O!i^3PyJHEj>3KfN$2)q-G#>^Ms(l4B&tWGe1LRG2&#A`Ejm_Y;NC*ap;>SuIEqSd3O2#WqOMSvCpTeBur-EB
nyOSRe**gM*SK$q$%H@;V>{BXO>iyFDZHoe+)pfEt=Ta^&t;Nv9uk;h-ejz6<!31=77~z9@{wbh^;v6S_DY%ROW9)+*lU}nmHIJZk43|~prZ6aiXWCXF
YO}(Wft>>jNtfYcjwB#;rTK-ny91nrj@Kf;vy7;LzP1QaFjRRL*&N&TOyjTe$2_KbNQ{(aitK(1_dCjdbeYWWHX0#Cw<bnl?5&(7A}@Oc&~iaFRrQpuD
akm{(Ig`jUKzvyB4e`S1k_)M;P@dYw30g~w5KGyL4at-(OV^n*%pD1eXrz*Oc8vj`q8m9oo;fS{Ejd!>J0r?N<M1VJ~pna;&y*B8)7NU#;_E#mN_-q2n
e#x)b}+hJQU2bGZdhwnwCFXTTD5-XecBNSDz5B=0O4csCak`u#ufRw&*gtxhg0IbD-l*W#8C1uuIwirI1Y(bFzTVDQxtnD$b6gt>k*&hE%{=$dK5@iQl
G@>2P`_qF_r2hrSg-hLo>x<ZHw16zHtAP>-1jMvCGyZ){cN4mJSHOM4P&bTP@!XI2}ZBnq+(@nPQ7ZKANFkTDHJh*69R!(y{%&46Bx5@Rl(vQIcyL`S8
(FxpxMJ#*J(!Xp)I20Jx|OvR8#p#<r39Z>O@nE*JRTZ9{Wcc5G|7t*0NFhVpi!=a#SNj=D(Hd*bIarozWt0$`2&cWZ>@=82~mJZ#75*c`Y@f@o_G|*6A
roMCqM_NfTm%^-Sp=v=MhGJU-8DL`%F)FE$gO?Gx>AR4ORTQ{c?jNl&6<;|`xRO^W^H9032weRhT5B~2EG->26B`^?g%hT)P(A|#$`rX-c1=FHz%B(Nu
`TY^6yygK*iLRq_4s~(ej5DgAE)S$=O##nz(Ht7J(4z;C4Y~}pxP9&TObn)SFgbXoo*UM^r=1@_kKg~C49iBP#Z+m%4C0ENoQ=ulcsW9QlFdiGWL|ln*
402IzlXEU5S93nIzD@um{Iknu(RIr{@x=pX=mhimKU)-W3h4NwzW1G=FSx9mVdEXpqCbo45<C4Kp#iIf_8BcO~Q^GDtsBGf8})i;g)|ayw4%*p&||HwY
rs&7st(=C(Ba<qTlib+o8YJFVl-UrUw<Rn}<n`#UJ_6urfFIql~qgh7cM9_uStaW*w2XjdC00)L!=RdcSer8MI!s|4roI;y4Gc#wN+g~5uML#6vFcPov
&7k;FRvxoy3is)oyCQ0CD4u@5&>Zk1;UtBr`>ciYuhMrq)8a3Y<nS9HIEtw1;!p^rSfgk$*-<m-2*-BYNt)Fa}q?coU;HVjSSYESle!q;pDcQW<Wf;*B
uCO{y2dA{v^E&j3>Swk3e&rzOc~oKp_!MXKdXyM`Z12<EkX#wws@QenY<ne9LAi#@RHtQJf>0N6DZW_1J3F8{?)lwEJf9giQYW$?3;w6Q@7EaOaIHgi+
O9njbSSs>dddO4wo{QzyGB#h6ar(_&<WR_u27)R+e=!kL^VcDC2KXiWbI<4T^04Ai>w;OW5HGnpj<63_b{qLYA++398I!T36BqRGFo!26Yb^TjX_nj5H
Z4Um9JwGRMudwsk5j#=)gTw%|!VJ47@;llXCGk?YOO?$yLKnX}C-@$IzdGa4n0orn3~qutAP#DM|0dwx_xPXspOBP<f4H=g+Y!31Wt&hwey#UDGu1-r7
MG5D^rWT<N&z4bb%`IsgNQ2yJ1hZN5ziLEj|aMq9UR{}g@&$wcFR7K5(o4(^f-g>(n>J2bCt6#fh$6AaYAT*Mu9ny32UUU5e%UUb{S22~a-*7kJ_T;8)
Arf>2bIHJx+qx;uT43Qn{<y;2<8)l?9-`L5AvZ{WA&K<%Dt$Y-Lo+_xOm9o{Vcoe*VPj)s#i)#j!<gO2^=cuEuNO<n`D!x&o6}5A!ucyD&-tVv#P8u#y
c^BTQtMOiY{43>`I0za@3RuP3EM}-Qi?&xr7%WI=YVcSk*>uK_9wTQJg@<E48VVz-AfRz_)it${H*FL_@Ks5DDilph(WgM%XCw08MT-`g<0}>~7Y07Mf
PX%ttB755(W!=FYF_mOVfI(`h8Xo%D4!*uW2@x>vBGlM(n(a=>0f^JTs1vNYW-14xRr42v9q)lFaV9H$kki8bjYryxUD*UQ(Z)j0es0)S+7^CbN+`8{T
R{1u@*?hVmblCiB+p+m@xOn{vPsI&>+;SvE)s8EW2RHIIXiTrR%0BrUMpZJ)|%md+Ekh<%c7O9;uz&um*39>8JtE6Hov$!9_`shSC~-*LM|-4kTU%#T1
&jt1R~_7)?q?m)M>qsClZ<3i77Sod`H~Cl@m<@xe}_);Vn!K+ehrAW#(Y4Ms;edlzinPSk5xUdhNoRb(BHbJ_1knA1sbfS8cTjIg+o4uQ1AW;fYTiuNM
o#F08<+sp|fG7t#?DvPls^~uZA6%DzD>fl?tL8}0qS!wB_la-p$BF1zwu`n(J1gN|@bfO~zVf2qMDmrfPpAk)bE6b!wMctSwx1P=)>ouqH&fG@{1<YMn
?18X27Ir!m62Pt(AsXl!ey?Eq62#g|02Z<ZHw-<-&vVbcu>ngrL!)F(A%Mb6XDhR|{6(yS7oJ#$8Z0({Iwb8DDx~f(<x}b|P=rv_k~jc`pGqF#!>)FKL
F3=UG<SK>7f^@6d)q&UZhK0qvdSB9R+qG9Ww;;8N<8HO^&JXwE9TNZGB^tPDB6CN!#XyBfa8$<RJWmNtKESe1p~PAP$)^TmkRV~5IO$_q<%3+dy~rB#%
Jyd9!G$zL9anCUExzO3EjdbGA1aadCV!fs9e%HQ5|u!hJ+2d>BnoC@ajjP|CkSK|GbjY&}Wv0?e+f5VdEjTTlQD>TZ)?)&!|jU$)R0>!Gv+DaXX3r-~y
F@8l^0@tR*u;6U#@Jv27$^9GC}qKu5)61*w~=bD&X8%y<0)x+9H-I`>zDH`lK<{5WO&{i-j$bz>Dqr2Dn>8bY~ZZXFOKdRj^yB|b7Dhl=E6EUJ4--N&J
t(2q~8TngQ)h`r(~*MQNcqpmxkY%Ir?u_MEd-2~dYQQW^ji}Hks3lZczwFlSXD2yei=u0^WPzOS}`34LQ%ssN6vrv;}F`k%!0}Yd>IoSx7({|F)9z3N~
`2#_mIkS$=`cOz!+c00U3Xj^3@I*a_-W6D##4UEP!Cu@}Q~Ioq>j|Sl+fMbTijS%cvc#PrBj*1DgZe9a{Iq$X20&3y*B0!b*xQBhbnHz!$^^tLw(E4W?
$8OUdX8i2Ubvy)1}y5WMFss-0hJatgq50P*F`^!ZFO1}umi)Z!w@{+NY#RncPBiwoYOw_Yn^8W=?6s&#Oh>Gl3O4{M?WqQ6jwufKS&d_kpU#PIrOJy;n
2VM+8>434Z}dsd-ZpGtCQu1Q$VN#g3BCaBw-~G5&(c1I|>V6NWYRMR{0WY_f-YD;5sILt9DJT+b9(2+U9)fTVsEqcRKw8UZay4h({-!p>LL&nOcm=kDL
_=oFO9NRJo0G7EB2Sof&vCiJ6iVZvk1A-z1E;p|SN63<2nrt_}rNK|<>PM1?@ss3TA{z#SY4j!L8gUNgtITTx7KD>cOM83PagGb+S-k7+4QD3Je~z1>?
SHHUSBxCx^Z6WiB`VJSd8=iE-id|0)wTN0{{qHQY_^M|^y&{SMx%~L`Gqf5laM>rMoU2h@g2!T1QT0-N4PDq!k9BV7kwrO^-)fr5aXHSgkutI8W=sUKW
e>hPcp>9SaK}7;nRwSh)jHF{^7!|i>X#-@T0K%Qaz8q&hdTCEGtC6AAM32yv&Qxy2(|4+WIo4UReJX#wdL(ebzX)4m9erch$rClrwuY3`R3)3YYYo($o
s|AbUP|PIFpr~3?}-&ba{ldzIa2^=_`PJC$R#X|ZFKxg^U~-IX@pN@!KQfuBqo%^zJAW|yUe2y4WUa#HL&3j1FDDAAs)gSSY=2d+7C(zTbu^wzO|tSQ-
C#ok-c)o?A}eFgccC~eVJz>6R6xOI)*l;9vUJKeLTf(XQ(VT6II2nvVO^Rabum>syf%bzj0IymRAA36(o$%111El2&>6xh|=SO(4{It4M8GXQ|S`9M-H
O^mbw<|L&3{E3gL9zqGez)AJR_rJE@nxFpL_x%jb*{z%IPtAf&VkLS7FqN|8Hd8xR|6WhE4`KXR~+Q+iBhH<&xv5rsoX;UKA;<F8IcY@vOJjB7apgr9W
0kDpR|BS9Coo;HIi=W`;BAhrCxaw2HTBkk&z2GzIjYTa+01Jp{R(EU1H9()U)Ej2?-8gn}!po`Nt^$nM!W?(^;#4O@R79D@lS@z<sagW5-GP=MbtN;?G
oZq}4`*}L%h8}}nia-bpEQMQk$+$4<5-beLjn!N9fT+c?-A&>|)rRRpb#l|*5;zziXH!7JTs1GLo&MwGX%q7W6a}g8vIcJfxp`<6>rs^bs`@{RTt<XTt
EWLKQ8!IkU}t2AHERt)HY4xPf)0Ff5_@Lqi8>|*fvCJxesq8%!{mkb?kePoqCFB37g~aFD!pVhO4RJ$4?^_OHlfb5%jZ*G<52)8YQo@xISPEX(Rg-R&2
p|W)N)5$W4o|Kz)_PjhJ{Ve4R-=auyj~ptucIZZ?Q~@*${O9uxXSGQSTl#$}fM+IX+H5c^HZSOaSdy1{1i4(mOEE9Zs_??xBQXxphIXLBfqTf}@H=SHp
n+c7mV>#22&@9d9i52oi3nQUWJ>_R@!5y+{x9*T?oz-7La}lI6WR5@Bjgm071Fp|OzwbMWJ=crbYaSs2o;io{>0qgls>I!i^yVs6ewcW~b-&Jg--gkcM
Nv6zrJ)qaL9f@H(ihjWIicQlsPAy#-72T6B2Vr(}y^dq#VRNa9YkT9Z0L;9f7T<Y7CEi~h;0#`tc0Hn#_hY}lvM8C>~AgoQ~ByJSEONX$j#I(^S`KrDy
a|00wMkC;xWVl>Mws0>Mo}xQUm0Sj?2}W8)y`#F|6-RLFd~?(mnFGX%TJqPvG3n!DRH^k+`ylP8ChK)a6<=>njlywng^|9R(uY6?i4!j*sn6n<vwGWI>
UA^`8nhWOb##RS>BY_xiK}KK2cRh&IPGhDRekMJxR@fsEDg%}!`Kr_F1dyj`&SAfl%?-itX&qLXP43eIH1|*`L>G6;Eq>NNvgkWPteh$5YfcpJFmfiQQ
zJfJ^D{je8%)_b<Bs6BTcxM(@S@x{NGq}!v-)Ov-Mm&RXL4}U@E-lH<GqHWr)7hS>^Y2el1NDa-b;Oax{cSGHtAV;eDCC!eVLLL8K7Ap&|{SL#ZqalY~
x!FVkDDVPDOaq{C&~zC7T}Zh0eSK}1PT)IQWbR=FCnO{IpN+63H${dn6bY3N~=$S}$dga#sY9O7jUp6rzz#$BrJxi#9#Jd$t$4ZdV*aDTrFgiHH^7E0I
>O6eKD)~F?i=P0e*IU3G~Xp-9~B!O<gLR@zH+C<fq!70W%t-hj7<nFw%L<O$ki{n>a<2xn4)QS{iHtx(;3@5SVMH#ev>-LtmytwOArDKJznAt@_@ANIY
+_p!Wo+RZ3Vf=6BDm!NP&_M&cmy(h~luI>kMsV`gTZTQ18O#wMgr1H=rl(a9_^&F)5rtxM4};_3aWB|OZ!rpwlN|BM)gex(hN_$6bQ=buNU;v9tIki<`
nxD<&NP%p17I;@y3of@n1D4uTOpJO_wE`@xw?ShASy~zX*{SY<8Uq)ir>KP+WEFeh3Yh?mFnIS2HmarGC-3WF<|>4ak<q91gf^L0qz;9+CbzO!<I6d(h
NopGUdIRc`i*b6jdSrQ-8J(2y?+epJ7h%KzTzg{$Gj-&^b#v^L4H+e9b;fH?Oy!J^<sqG&K`^1GysfqzDMmomRCevD<MV=v$M5QAXaDHcxTl=>F8=($I
ZWi#bZ?fYVL<?s8_{TRl0(;>_!?Q4Q0Eq}$nY#Pg(%TP3ZKK*cmFtAAvc8z}WFa<(-W2gwdUag^ZVUC7N{#Hn8du~dDIQ-|sFuV@eXe%a6fR9D`AtAe)
+4;K}4Jjrn8$|8_aNogtL0&M7SVax?Qs0LT>{^{k&m~;JE`DyE4k=-6MGKBodqJ_?moAXvb*Gt!`tp4q2#qT=wNE-TQmop_7x_IvA%mT!#KYRMH&c-`%
j_l!&S^KqcekCGKrRZ#d4w%8tk!DJObE2nO)KI&Y<AQAvM0CFDj?fRTV;S#u?%ZW}Je|u9K{EgAz`ToiT1>wJ@XiU7B!=6TT|H~$3Y88UzY;W4G4ok;U
0>I&zx~%c%b4TW4|u<t7*x>)ow0kBXwP!g!yq(s%9C>sn>}k1J10C$`D7gnake3XwWC#Z#eR(u1f12}au}4t2!=Mwj$sT2k2k@wXvp?3$6{V5E+IT@Np
w1*61-ap5esciN|oAZBrDi>XD>L@VyL1ZX{uF6`=pI)+4izP^#PuiDnAK%$xW^?U5TgIA$pvMZll-icCbkWp2d!Qnlp}v4SS9wiw8p25=Nh?3p$3vsZ5
9<4O1|;W~yY{94MVD*%b4mDu@O9O2;%;_;t1xZTLUwi(Ule<uRmxQfdib?lh_ORue5aEur~F4fZPXM!MW!P<F|wum_H4o2`V9z)4Y{lj70nM)01HD>HB
a!LY9|B}(+#Ash(W>(%3kK)W}1GUP&CLHLK&_jbBt$6%|eWXO!LZh=%P74y%if-yAN9-NYQgxmksoRUxa+A8CFr>YmsjkHepL6s#2NAmF~q6=PCZ991;
Oa;x&Q%&EC^_*xA$s%Te8T?$5Z;ER0pp~AnC87N!Yz{PF1=fl^&#XOfF(l$swDE4r++hN_!n^EAe7ItE^mqbw*l#%1#xeOnpG}{ON#qQ4=8Kh0FbXUdE
ddo;L>qeFS&oKgn^(QdJeHbJTwuIU1)Yqk047!LpTyl!#7W^C;#f({B;NqnqCl+#rW3Sd4VF|n+`yD`0h&D2OF&H*9V^S;!1Hz!Tq?MvwAHYK45pR@aS
BoYLw}_sh-;oWI&!bp3nTp&(YsY|fi1c~wPV-Br|BHkNA#Z3Ck?|6g~-1+JKOH&F8tvTa%#79qdkaJe}ZY-0;IwnwEGY=FZ6jH3`jA{f&57Ui2Za>)=Z
CX@l!}}+iynLPD50d+-d0K$y=W%i((o+=2R-=&jq4yY^r4W0I|2Cd~_IcAmTKS5S3eAf^g-8&m}O8trE??r^>W|?=N9sBZfZCSm%cfoW^G(4@{SC<rAm
x-TLM~?01Oy!7p~qG8KK7|1-8GGscM!IygvYDn$i(hf(aEfD+C5W-Xe2FB?zbV1m(|8kYGG**0^Si->>Btkg_I=~r2|_xnwzXK2P!L1;q<q{IWx^J|rs
bCN{X9#(1r92yYZYrFDrn%+YmE%uGlfemK_DNeAk{gCmPs2&L~Q!XDxnzx7XVNCDmx*?`vT12ck6lWi;IBm-ulgWe*frh?$6-l<afMJ(KMtfUX=@(@x;
<Wgmr3}+s=zVGT66pQD8>T*ths}OCk6d+vdrLX2f42&DXBFjemEtW}H;lEem_qE(S7lhkKxs;KpynMFNWCPO(*R$s9{_4Kk(m7C$kVM-4}82Ll?|vnNn
B}e;dT+0x_vk|DG6IyFYrj%At+*q=p88U@B<u7kE0|s`;%?{*)@^1X|jWuFZ>%C;xMhD%@>++x;N>Hl^8`1Kp76rbZSs-qY{#02U-F*$v(4zE9RuerXy
%n&|P=-6T{0u%Naaze{O^dca?jwtLHe$rqw#+(mU=GH)C=CvkYzVU{|i+m=oiO1@s86B01=ws?pmd7w3HT(u~+8kUJU33A0x1eME4{*{N4EM*a?2#gCK
W6_`EFaOuDHlAIT*(nw6zoCcygYqdpWVBq{z(!8q)0hf@D;fd^0W!m!-hGuTv&=6i!WMvjDr9lb+;J+M!iGK1c>hATlz@n^Ka{yp$`t3?|veMQIF4|4T
F0Tb?(K4!(2$qanghe#6{!9XO*|{RE2EMP#jtKRH1IMa?x^%fMM<K|!9EGz!bontKZFWx|L`=>O@~Jd3*Z9mA3LIdlV>^En<Pl&Xipj#*q4xm;IMo<ci
&DJ$Y69b(4gyiL%1OeEWf4ps(9WGbpPUU5+88DE)F_fDz4ZNLgJa?S128hn^J<a3&OKdqU+%Fbq@&G-RY;CS#fK6Js`_`RUqKEnJ`AQ*mz>@?X&JB{6$
XEQbn=TH?oU;$`0iY|?FEk|R0ti3Aed0}HI^U+;SH41PpS+&6^RHCM_b9S4Tb&*mAd+ykmLSop%^TI1`Au!SY<re#l7<vmX{iu{9Gn9jr3I*15S5*(d&
@=1y54Oj@FI>{jAQ*@yfshzL-Tnf&i>|<ozm4f%M~u<rh4TIn+$eC4o~oh-8SHh(wl3qwpw8-B(qrT$5`@_G{ZGj0rvkz}<NXfcb=ul$xB&c}jH&0g`D
8?onN(qXA@m3y|hyX-?awft%@@$9WR0FvVj~FAptjImzC`!nQJ}IeHLP;2X<yXL8VXa#&NC^tRFiqM&09w$yP3YCyDnFa_>YCWDbU<GsJ}R8y`dwFhN-
9hOCdFT@LY(ltv(Zvf$S?w^h$2${$c+GDTp%qyan*5qh!`S(t)AIdR<s|XqrvGlhxaYD!9!ANK$4ju{`-18IsLG!P@rPp;8bbdkM?PgIMmA+Yv7H|P9;
^GrPpy~T}n`3?@t2mOuF8I%3BM5i_AHY5?$NDO=bAS3kRM6;iC?=wg0e67!MvY<>ULs>yviK)4za&4immK|Nt+|>)vWWY~gK+RWO4tG^(AiZvxnC8CUz
C<u)Q>_j#i7av=QP7uOKL(>(oBMKg5y&HWC&H6e4mnxiaCMGonW*V##-@Wp2Z<tqo$e?Ds*R&zUQ_I=k6$CcXx2{LYeJ2kfM5rfZ`co=Ro*F2s3Mr1T|
C4=qwG{y9%_Lj2cq|R`Ye(J=n>Z6A7anHGtOYBPXb|=!9ZSZWYZOgw;of_!l!jWmyep5m}^~_H&SyfyG+McAybRG|3OG&I)4^-%EHUR=<*Hw=($H+$B&
McXVs;hLY5RL<;?nV?s?=fMdF0=s~*6DmJGRLn@=ZoMjYW=ScZomRyw##GVskDO%R-D}fp1#EjjGsfetVLkO?U+9-rIlwGVEnnt1AQ<__yKx8w+@%!nc
zEUS(-u=o2bg?Sdi3$s)Nd_xU)rjr)!C%p?1bi_CRH>aRP>gmfpu(f*S5apicEl`KO9u3}7-vF#>~gKvS2I7l^Nb{g$!Y?(0K=iO&hcqd`%lL+sa3p6h
Q+D?_iE6G!XOmr9-prCDm>KgDK%Kemc4pLdk2lkG1W8zJ5zDd#Y#Fyu~k1o<n9EB!{7``9kv!vEu+!s0vNi|+1ju)Zb`v0&fl${0NY2@;roTi6exfF69
X+uPCezfA&){{HhpI*#?$d|Mbl{uv%eH{)y|}0szdU#l<|dmY##bJCV}}(FOrmBu>p?bS6-W6QKIP;9l*MF?CxP`FwF4#56Z}|C|z}@B_(1D9+5LJRO6
(}nwiJ4R^CD{rqk44#S@W|TXnsE&{Q_XsbtD>36P`BJ>^D__Td>opSk%!dz!@LQi$q4LsADiNw0mIN~Q|W6aPuBtFlfmTQ}QZjIeP<##C>grjiAZDdy+
mA_r-#&^G+7^H25+B~cWe;XOYvN!U^1?XP?ze@@&)Lpc*g)qDZZDHpR*=Vw3yi&=e|pRN+B5gv@*w9m=9Lre!k-TO=Oy#DYf_=@8^*;p5H%bXvcked0a
F)P|EG3l&+`=v`qg>9DSGrq(vzn04pshK5VhvT_67#|0p5*aA;PmO<lz3wvgDVjCd69B<yAq{_(l-un`Ks=89%UyzbEuWanN#cAoT~K$m<v^b(S6=|mu
edYhIuw>l-jbHlt8m`23yKXh%lNaX>mVgqGIrim%vTa>5j7Tn4id3VjjyUV@xDy#qtB+)9A3NXo1`6kxqtN<020Cm?5p}<z^hGM1W5>`j_h}}7hyT5*q
$bn-OBO=TAL^|!<z8o%>Frc8)o60Uk)o;O*_b%#n7QZ{My|y>~x_Lwo%%rrbGFmI>vs~TR3vI^pduMyQ#_z6-;1vLGnP6!XZ_%M7D4R>}dpr>xj-*w2e
)7fc3EwN}HmFXrg~>B`A-pq1eCD8x&((tP?3f%c4nys9n_LqL4aNic+%;J~fI<D9GZYXa5Rjr{d6%x1TT~5Z1iaTeJxr)H?vFl4hy4BJHTcN;2-8SmiL
gK^LBUa0E3DK@f^O=nvHlXWkcmx14)0Qr1o89*Eqn`2=dtqn}tv&vHz8tiQ;8BP6onyjKGda!VDUkw8g`qs7At4c#Mn9eAalXDZWQ%~`rMBT>qnLs9zW
&?6c+OF7|;>WM)EQ+ZE>>g24T2)3$GqJucl0XyXKG!;J`QPrF(i*S&Mjqq)Q>*X9Rdv+M5MkZ{)Pu^q{TneQiYQ<6@?vRIg&68dR#L!lP;vXar$hkt=u
%x6{BTg$T3Mn%(B0`1Zw5oB{Iy1kyGP6l6_P92~57;?ZMTD=wFtE=eb|FY)3q0)tH5C$c<_}M7+yNuZ4tj=}*-C*#c+n(28TY7H((nt#Y0g>2UpgwVf6
D<~NnjZc@Bn_;X}`hY1i+c4u<eQfZ(v@!0=>+}RCJw|REy-FEvhOS+J4z;2o4s>hvB;q<H)hCgh_MBX;Rx1zgH4%L`x#mO86q52jRDtkMDjfDWZYj?iM
5=MuFl^Fn+}5r{mD3*c)<#R;w2^MMv3@UB1P^75oKlZ1(ZMKPT)i$zICfMUSTv@LCxgwji3y0Ei&gN)iI1N5CDkc!ZM`n1Ye&fDd>l8n6;IrCwC+&txg
iVqeu;1;L5oT5sLg$AO2{$%(8_D@sA`sSc9HthcCI2zn`V$Uu25)B78DOOHb-eS<sRKSk4Dr7y>E!pgFFUcrd1(%ifSNJB9oQ-fbiw!YxVqiX~i7kwf&
*wQFPdq$mZJeJk(D^yJLf&rgBfHvt)e8MatDb&6lPs+>2UNleFX(jKy9Y*<p<){G9P(WnV$%?`Gh5uD(Lr7M-tTjzqW0B)_4)jlGV^olT2nOk(c)MdqR
cA1prnCi?)Zw--I(mAq0I+Fp;9-7r{!)rZ>pUkLC4+p`Z>2`*s31z{l&%HT!pK$_C9jf{wgSCP_1os$8dU=z(?L{(y9vO@B}73$MZN`iqtMoH@{Dr9HL
GM3rXcZiAdS(QAx4NBT$G~_Ka;u&&8sX7@ebnWiaax=9CaHeo=_N8Uql}+76%8XDN}0Cq%#UY;;GA{kz*3mB(|e;g2zFbUs+CSV@GK_8Zw-*i1^gD-0J
vZB(_v3p=Ho<JG*en4rWj0-ryq$L~)`QJU|x!Qv?Lf5C|a=X4@;A11n0H4~X$Ij7B;Zp%ttPl4-9w4pc3Or3^9!bv+gI(Me-V6q1%yQ-`;2btmY|ZXY+
D2+pN+%oQqNa#Mzr>}|jRh$ixY?vIKhG5p}yC6B=?QHuAfl;p_T#t9i9cX*D~oTW|2pi|+g6)I?N-^vh$v$+u={Aw=4`%m?-79AQ;w&~-uwS?pmbdS$+
K6+E=S|QC%^#9#@u2WaS)jqaW_a78WE8q`PrvXu_<gFo`PVUTpG{s#B$BwgR&Txvgc|PN>oh|j&;A+d<x0O<+*ax?Z0_y(P0sJzf?OJ3aX_&)u1$-Dh6
Nw~5pwG!gRCOu&?E7mdciyMXzS0Ywz(Ab{?B&=!qe}cneu>!RwZq$%{o&Y~RjtTfE*9aL3cYMYDM!7OsmNQ<q;LxQR|TpKZZqi<EFLbHo6;JJ<k+@ZY~
$%z;g8N?FIF>(M}P!}dg+KBiuus%=Rk}zku*|Fft1M}b0<g8u)Q6*wxFZzS2l33xvmg=|EfW50T3dOE%mLqw&)5_Fy6GHK$<1LP_dEb5X|m6rLG3#9Iv
&VB8T8BvyNV;5DV6l;ZqugK4oj60!qj0u(Y}$3$Hq+aw4`P6=K9V6Z8={6|X$9{NlY{8xBXQypr%bz^SHQzRrp?se(Y(eZ9&t9N4F%`xW>QoE8~?EeQ0
=IiMW}<w6<`ceMk8z0%UqoW@mR(^h7o0XzFz(oT1xEzLekNeqjx$X_)o@<a7Z2ECy4C*`xoPktf}z}l+9e6{aT|0NT5$Fq$>Tva-?yWA0RQahk?Go^^J
p6H}-t2H6AM;XR672zy2AJJ8Y|IyF~7Eg8p;L)8Kr5dL&(o_P6c!Td=G@3$@p|zV@I&;t&&yG(8O>+k4QYYkdmI6nAS@V5ujZ!z~mAd;@;X;L3WN(LrV
sr7M*a3EGIr9x6w?87+hCt-1INH?bb?~ivT-S0B8jiFII@Y-)oSeo^h(hbV>dHsyq(hMu23WPOVHI$>lx~5%l=r;s*_3GmST>y+YCuW9a`*BOOAwAYd5
^asy4c2Q001<J<Gvu9FkBmOs>V<_QR*te0yaCG%ZsD@#{N|*O;u_9qu<?rB1(Kdr2Z1B7U;)ujOyB|be&y_8|=)Y`J?)BKtNHTsoAd6k@L!qlVNkSesc
>OEZ<x_dME|DP-&|c1M@;sZwgQ~^c5C^g&*ak1XNe0gOqBl^G+2&oJsmQjcnPYLksExco<q4rTtv5uPcy>#kRP@8p)tXddt9J*3@PNe35fODP;>L3@Hw
38Cio(0AriVR*_L)7RKwUv3TPvm0-IeJ+8p0g7Rlnk5^?_-hJ9>?Z$F?{i@O0fKQEjObz*<{Dx5*LddF9dCHqt+fGWZ2}uq8E=})^s4kKz4);Ui*IK_L
>A?mpYBvPduOptJbuMWNz>WBIqFG|>X^UoD(&xZGSVa4Eq@T<>3dMiDYTJ}cp?_nfRn+|cjgTW5ksRY30xo(LQ)PHN?#Z#2AXR(}YbX}euPTp>wBT|%b
MLzMcx-$jt${>v_bbF$<eP7eIbQlVzx;EmJfSqo@xwMRTnqhX{I4vVS(`CzJcjtCG^#G-I=`daAVsGy-~yQdO@L1Bg>-<?2Q*h57(LYmlg5sPW99TX7$
g_lv55`=zb3#m$Jl#_)m0<%bDUyx;v3L_6M2`761cK0(Vn#G){!K5{>?qye(<X#ioCnrjIZ>bRGFx0tG2cgxDkqj*}t>KYnHGIViWYj(t$@DQKokO^ri
k(mx9RF#T-lCZXz;viuB@q((O3kTYO?W`iFIh8c)o-6DV;lhEp2tjq;-6ib?ydEoz=Woso(a``6V+zj(>1JHh1JHPw98%r}i*QH~($(j!}H{mup;%z?a
OIA`sp5jcZ_Q3cZJ@+J@}%rI#ALUPlX!0ELlGYnt_(B7zVZz+Vp%6K-i1eH;+TodJ8hA?c+(Cun?gEf4PgLcZ^A+rN-R!HbF)<xJ)_OaS{$ju!PJc3aK
hwOB!5w@SBxIguI=oDwHgEw#6c}v~HCS#dmR}D;h`HwS|z*H0<a-KFITa65`$-OJ(PyDe>H9VBf(MhM8{<{M!)ogVXgI%BwV@YTNkH$_VTCPPqfQ8`bI
eUqo6Cz2=5NawpE|~co+WjmIomg06iDNKaxhwou0<FoEzg=YyTS#8R{E4KTF`sn5x*z88f1o%{;}moHLD0i7%7{q`x*^^TI~RIWK~|JW$Ue&1S4x6K?-
i7unu`hgg#IH9eKL`#<NOs?i>#zNLleUR#aXF+8da`0sBEcXBTzZf#%j`n9piB<&e=)?&PjepL8d#Co;-r6Vp{P7lPyWH#1qOH08!bm#z0h>vefd*ex9
OAEUDix|LJrDmTIUnd-P;RWkIFEPZ_xI=cP5N8%R`4?7Q`}jW#;H)j~bIDI^3-Z!&^_LC%gVvQf4RV$dp?Kf~*=;MYpt=Xf`U06@v7?-;f`x`m1YgT|C
vp(D-nLB?<(3|xD7$7G7wR+J`a(-_XDh9m7v>#h3#R>z-t<5)8cVIt3^yb=LCIC=Bz>`!HSVQV+1RqR3+k=ZF9;OG!QLRcW&a5ST7Ic@H;^L_7`zk7<y
!Eq0TI%!Poj_c(()#zrLhQ8`_L+`@xRKb9*ah{NtBsSS0QpTIxA<gu{B56nJDDf9`y9?GUW~>0$`I&TR{X=@7^YfhDIO$q4q}h%s(UL-6^^J#V2yC6MJ
`EJ!&t{Ti+&L|tzyUl?jXFlfr$+zU_+fB~JGCj@d5h|aOqYsDirkmGYiRXXMI}yLFR-g^r*9t$O%5ia&s-H`dNF@<Pn#3$ftwiBjyx~2-kP0WlYuDAO-
~Ol5EOh_C5QRM1`v-A6i!%zqK#AHWvB;oluh~OUAmUv|IgQ(?KqNTX`1h1*G{<XOTS7Y&}dB8?aa+!FpuBzeMf2TM%Ab)ATuIKBbBNmN6zvuc6?$04s#
G9MX_RFfoP)zbDZBb6mimDo1BT=(B<TKN=jA9VVpp0(UFyi)`Xv!btMl?Xm=`C0oFr$rs$jnVg=wT$p_cIXv5e9XIof+U<ghKDWT6pLkvS4FeKrbYxWS
ru5szAE3Pd1fMyetr1<SH0;Wx*RzO$iD<o&g{)MT?F@(^kGQEau&Ro>h&`uUCjVjvG2Z?GE4*r%>zF=*Eqtu=Y!7P?Pu0U4$GW|4iPPRKckY*YUU7d7K
O~;e8z{9k?8+?oELxoMBRjX@uWEm1$c^U(qU(s`=MU^F35<^b<l+hs4*&KOp))0Fxg|mg{Rbf<z&K&|zHm8^_k@zYT%2z^c77Nh;bI;J36{gO4!6T9bN
6&@Q0LO747o^`^)Uhs;YM27j2Fgj%LKj6!X)S)C;(DABEZ1gBaE4w3PAn{LsPdV9wxohnnc6s*VNc)L<5lB1d?kx!g3Vb+3Z2{&{Gn|Q2Ewgg#**^OVx
9=8v4!GCmbq<}W5)<W$}g#Mm_b@)vXN*lT5sx@0PBD-hQhDV-sZy9tBHz2yPmG*jgn(Y4|#`<vq%<HI6xnJ5&;_+WWI>El6xy%EY*xW9s@w=K~>m-<bs
89U`rP7yQ(Tl+l?6Lh#Bn@xg3d<8wRSgas1zdS8KOvI`)Y+%1L?8HBC<@qJdIk8U<==LffN+sBUB6y{cH)sl^1Bnl!$F!y+1NFDvq5Yl57YYIX@eZ@RL
bKR^nLmi%yrEuCUSAT5g6EvgjR;lEJakZi?T%`$zN@X_5uLkb$`66&Rz3JeIAE4?v<E30Vh2`AUC7jjsvhqK)T_t83X_X;~>cBDHwt9;7<rVt0^4PTZ9
M<+#99UMhBPaGaQ;M8huM9O2|^t_jGhLg;>?P2m=qxxq!m8kikTmj7si5T$Kiqu{hm_l%{g9~cK5HQBb0CZbb36q&_vtx>zY1OYsy#}Yo;gW*xq=yCQ&
9sI!m6a6@#wLIZ|ABCk#N#AO5Kq<4k4Y6C5o*Y6)31x?P^lLSiuq((_5g-rdSUsvRq&v%L6~h667=|s0(dOBs%RzSx?w+^hJ_DjUTTNLXj)cN917TdJZ
cHy3`Y|JhHG8fSXe^9lOYAta~`cmS>;=vCfzX3avbuQJazR6v)y+3Al2uO)6z7zBcDrRVGUVb729I}0O}a3is(S#jsicJJgi|_ctQZ8gtLTmG407=d#*
?LO^(!2#^7>2kHB9v$*!;pIZ9xPM)OU<8ofn0g$(lBR9VIcj<x4@&<+EgOv}$hyGe(ul6?^d+7`&_LRZbS(g^+$wNaPt@8LPj(;NeAJj&2knjv?`F;1R
WWLL@H<Q&M#>YklWTv%F`qp4+@1V0#oY-Lk5XhDVn`4eUYOO_E`Q*|z2_&1$qFla?d%#s^(2GY{$X3&A28gr<2ShY9o=FC}^;V-GdY<E>^k`jx$aA+Qo
f?fJ6rfpaUhgKqfK_oH|v6>FEP2H5P>>$TFEbRu_Pm{{62Ph@dh{nI-*P4M2dHEf&LMDk|t_WSsN0yznA?0=Je!TtA;mzguDBg#j>J9=s4*<G2zeG<;x
-Y6r`nN^03pt?YESf66LdBM3JKOUhrdfrFMr~DcD%rQLDAb<BgajrC7+17|zy~p}QvG*^a5Vy;De$>PnKTby!PsDket|zCb+rjC8nwacAY(8}QBx?y4v
K{tP!8HhHPxa(YG9#-G+EfrkoE}e6;)J{sW|90p?mqQ@k$qESJ(H}fhU_uxKaftR=eJ{TBA#}$C`i+cr;NcnV>pFHxvb&u9SLAE|a5jJ;$o<nz7q1?LN
9iB*#r7P&^n_Wf#<^vz~(=GcY{T38#>XGz#N6MKS0Mvf~Cb9F}mP2p3A~q%UH;&=Zd@kwDwtQwm|fVt*jW!A9&A@|7H@Vc}re6_}(McDkIco}eWK)K3q
Dbz!<#5a_GZ;fV2|3g$yD5z^S^Fu_X~euDb!^}lIAi{-kaB&uc7Efd7Yyqe9`mEDw5x}+jI&vL9Y3?Lwqs{=W6F`+V*o+g76pN96`GnTs<2M-c7__*rH
q7W|_+b;Bn8Ui#HxO(TbZE8}%WrKC4RY<&Z)adXTloonx^ni=LkS7Lj6A*A#!<0pi3Z4~#6n2Jg>NCVVWCsN_5VoX%Oh~7>%f_oxgJYOV=Z&1R7{0n4P
w4DgW(zY^^rzW{jdqGp`)oHJ6Su#HNmH>r!T&<8y3t<GU-|E7*m@RJ+khg>Xd(0+nzThj89KX7PhEz(R7e3I=@(BM3cDm>CJs~=-bPC_;W#-I<)&gP)D
=1K=*?-qrZ7yv?U#{2(a4su8t^O_sFqGZk+2`*m{4}UO1fdF7F>S2eqrQoiRnZ}cnw`siwxER5;Vc+mtWK*8mmBKBa2^x^(R$bQhgZTN!oVQ5lZ6VPXS
Rxhb&Q5Y)aezkX{i=Hc@3TKWwC<o>UwkCL0W?TV!I6-E?#Yj|lLlD<w$wXS1AfZIS?wMCrDpt)6~G{%o}H3DE%&`V2~OEqVyF|8-+7b}?`>v(L{Gh?z;
)%~S4i1XNj#av+5T+jPbHm$fLYBcY|%9cn3HShEnErRmv{Os-9m?htNxdefjj84^3tTTPbIMGn|vUKMH`dix3{uwTUJmYV8XV>aFC6<6#x=q>(o0<-l<
l21`Aq+i%l*o)zq<Pyq?MoLgo&n4t=j*<eeRWJ+9;cE_E!mO3APB$RyNx0M1Jna|B6M%sEahF4L;vDA~t$jrkN#wwH@z{h`_7J#|%&DS?XL;5RUJLl9q
2vroJBck>1Mwy6=nTJBJ<l1+1>sPcL%)}Y9&ody^l&(qG4Kq?755hUh<0-Jb1dj5Lc1%N28t0V95A%0slf^PW%XQix9GAEL~p)EIF7Gq7pp@6R4{hprc
;}Kg}gl2V5D~_cLVA`^MY(4X!_dfXwDiY&RNo&qW<}pN~CM48|9G%rkkvF*aN`A%;UM+hAv!tanwPX3Ic&0$I?M*H%ls%sI6NS;4KHePzZoe5qjWMR^9
X%$~efOPif~lbZ=%fpmXRJ>A{Undy#mFWhX}iW91S0dQD|1>;{)@zp0l4=XA$u9EVFH0ZpHzH3#<!i+cg0^t{$oAp`bKoPyIiKQ(`G{w9{_JWsl+Vx!M
@VKY>VFlZ8IGLWK^ai@7L$cxRctvVtPD%-IY(KDviL_OAGt~h&m7?~+^VdpB9u~z;=czJisL<M7At%TkAH)j4!W60M|Y&enQ9HQj+2tMJT_dU%8k*I@2
@?kq(^HA<~yPP1)vLL}jn#w_dTCkEb34a7Q<0RM`KnrrbZHp;30qLbjwX7~jj_icWh_YhRm17`dUk6~()EW9*APaI)6ID~+rr-e-psX7$S@23BtVf!sG
bQqPT|Wv0&FMHnFs{mQL(vF}U;zZG)y7<v1{iVJroG<ZY@65<FAbPjdrljtVq{Yh98>`r`i*A#Op1Zn5QP?-vgwvSfeC{tPLZS(t62u67K|II8D(F7g?
SLAA4-DRVU&>rRe7pk(x@gjrRl7VtIDqsw5MahL_1n@n1Vs40$kX1{Zt1N&jmWN^wpsK{0iOd3K*CUl{uvW)O@69X;%^D0)fcP#sPQHkOb`wsXxRj2*I
2PONYv7qGwYzTc;%9K1;C}QuC8j0ZWg~o#a<_Fs3vTGVZEi3;{CIU`<gcC+Q>2wz<}YEOYwboHHuMR(+hRif?GT!whm5rb$tCoNJXtrX6ZqG}zOOL)dN
&t8<MK_A2b}7N)w65FLz!xc=T&ZzDW!gL>szr<EA(QWPtvS-Fvx+BYo0wUH%2;u0o%flvsdusYym5xV3iOaYF8?tCoSIkl+`*>?Y0;<6}dBekXELEF2l
LUZn<zSN?tC1KHG$M}V*11tnWqE8R(pXLi}&ElTtfJ6$IHU?{rZeBHs(;(Sd-cq<2G!z0YkWbYgvN-`lk<yAR3ipHT&`8-O!7|PIxj0H#?$C8@ukrrjD
3OV`l%~0jP$mjceTSHSoXd%Vic4s>Y}W>a3FYNhqK|P2gkeoulB9lHXNp_&<VeMCm>GN$#;6<=TJ2M`S(ZC2nLg=WRiT-9W`}2^ZHS_3wI3DOg93VC`-
3$Ct6Ek!r%R!usu(Xl&326;0BU%eH*@!C>p5+k0b5M~Y!`%b@YTR&I3G~XhqrEAwsBGP=_5u{C1L(n9WYICgm$B*7+fJF#bz6cqiT_+sE#N!4TsdEBNN
AC7nHEXv`ea6VQa3alht>P`)gB`K`h~cJyuif8H2$Vz-MmW#VhCl1Ikl*1H;~MoD!{;rIM?o5zGm+C$SUJ74+n4x{4+)+6f9p_z2a>t~6+<e7TKX1_AY
OrH{15=deqQrFRoPDus@=t!eFW=p*NI`g{QL+GFc>7}g53tg8nl?(-A6-lff{kw#tWmv%b5!7w2TGFyba=DAzlFATZ_L7t__uB5+8N#SIaAr4FzQfpc~
5PC@R=q)i~_~kH+VnsDfXAJrVCW~HY3W#}7?se-B&2DTFq1mJmxmriTU*v%)ZO-1SHXhUp@r>XsusC{EZLYLwQ}4BrZlEXiF6Th3vjD(M?8v(5&CD)*R
%UgcV!oI|V)F(3*IBvJEDHNo3n;xK$za)XVX%OL4HV^&Lb0=8eMyR)FNUHz0ov<kdH%TeikZPsU4DVn;w8zb2I$T{(6l7e%CYLOf)~b8SY1S`h8fPrBX
OR>Fq@iNawXIPm>i!tlKs*Ga|Qx{57muK0EOLEO@}}ME~Ow5b0k`zTT-La@6*IPi)yXH&UDg4sE)RYzN9ED6m`s?<qu0LMTkp`&v-l$9H<zR=oeecwr|
|~yLdyX1s%UAf|0%A?WmtAfPbzlCmsq;y$TzICL?XyK4>svNy|@4K%i`fCgAY6%)Gh3<OM7A3(qm4y&M1#;bP}K%*X+yrI36lDWKv<Po{-hG1x~{3^(T
w8cCv*D5(|fT%n$UlvHrf<grO_hVr<S72<}SHJrt~776u?=oi{JWJe%mDhi(HPZi^fu^%;l#|!6&(YZZq-ti_<s^IGJY3!G8(ZCa^VVB8p0?L^plR)d8
Z#E!CL{&zy*py7BKn<y9sir48;=8z~K>Lek(auL3xjv@^AeJUJY)nPgD95Wk2Yd?~j_%Qrc~P!FYDP0;2{aq3Q^Xbx&3KfOcC?u6=PVb~i@J?iG8uLYF
7ZB~m9?#A&yoy9j1_i>oOkDmdhWtj6SrY}C<up5o!e6Aw7u{Q3vtW@zWx_{{~CWHniYXlac;1L%#X2(V}Arf>(r%e9zKX%0k0Tp&4jx}20@2voSZ1FO;
EC^7c;>Q3H(sKz2d+lbgES~B^{u>U#CcGbz-~BMNY91aBrX}Btz9k`e30eq^?*s(z?}<(d7N9R?KM!<eIt_IW?yH4RV+?7y4xVI>5WQmk~C8=lXP2bxW
xL5-|Q23KHk`kc;E@G)V%%GSPiS!J=4;g%EgG*i+7YB0o@Ksf&oie=OzzQhb@#qhkZ=0j-qqt|dnV(M<iOsVL4f93rEIWhQp?tN_6+nOb(J3xGxfFpu7
2rYb{O3%I};jgYeBp)^r!&Z`pq5hV0%xlP@$>`Cj`fpfAn1rT^W`tg9LaQxZ2VV~&a)B%X4bz{N?l2T4aIbHq~j(qxiB5P1IJXl#PNE|q&OVS4<Xao91
6p2#)I(PusXz0l9IyqcG6we1SAyb-Oh*aqFY}(^<Mdz5toHI+TQyC!$^JFo>?kSQ1&yQ4J75*7JeCs^H<gV!Ba#AjAUOF1%!T@a?`ucRx*ouWbgIcnYL
YjmP)Rb?8Ni);9Lh~pI-8)CFj1hJ*`nN-h52h4Tj14=XJA?0+$>BN95d0Sx1APx<F?g#KR^c|)IX09rz%UF&L)uNYb{IZ}&>Rxhf-B3gH=GO`qWnszu+
6OHC)ym0KN6>T6Fv>XpWq=Dm&4QHZbq>&={%=EK1=}{f6z>;<0Ne_gHtcWlooA>94sx{LG}$vPQ-A{56^2=EmoE3>Lquo);qD&JYQ+1Wu#L?2XVIEFD)
&|%%}y2Q8n-(@i)YVc{vCzeT>oZP&*q(y=hj0La5C|97BbcGBC3{OV7lx1Hh7#w4<-M!`*0It+3QXf4Q22!FZ7me-2?hyX2|P6smHn6PN*FajdEo?xK2
Bs+q)5Rc3&STF6Rtof4MNGzg(5Q<U%4RPX^_70&U*vw$j|J>uX|L+@xF+o%V4kkmltSeA({l#fdKod0pRjap>(G+|=R$mPJ1iB^+%3s$lFn-m)OELygr
+dBvuFbZb@D2LydWdn9vtZ7<U8go~=*9uM2Ze}uqzyvur3awSm6<QMJT0oH4lF->`Vu@h@gB9~WwgMzmY|e`|4w}lK{zk^id2fOOkY+oTJKJNoOSOZt3
K}j2b61%Yya3|f<f$!%WBouQOhd4WLyv&r(B*;~wVXnS<^8Grn5*XSnromg6i`Ssd&x12KQqH4WAL)F4ZxS~F2lS;Zw!8$;LjSa)EH@#FJja+f;*{$S!
&wQCIoQ+5;#@GOloNP4qDu78VNaMLJ3SXUFEa0dQH`E^x7icM^c+|cDq|^I2u+u7T`n6J^V*c>e6I-b5x^eL7NSOYsHE<{S`VxSTGxP#XFIFAk#+IQz5
KZ(|S`CuqF$E5U&Oftfwly+}%v`P!+XJ7s!CQls!ae-FELNqMjjNcP*m>utKBAE+Tfv44SqbukMD`pBT{$KJeVZsninLBi+$~kRZ!;fdOQPG;&!YBWP_
cTiL-5zs{oTVAz#*lfB6l7ETamE|IOGi>0`H58(*3=tFvgc9eVy%>Srk(SV6DC2sU+5%sJ!He+?FPyi<mc<8N3zlUbcPkc?pv?zc;nX5#wLI)wE0dE7a
XGNJ$!M&R;%4y~e+DdU?P;O-4xRfdtfzye(7)6EE1cOH~+H2D|W-O#_&dE3FB`~$sANZyEN!Fke9uSztE^Zuny8k=&13UI%)AR?O00lQ2Me~Tz6bi)nB
J0EjBUVwO5Rwb+8st4Yexh{$JE<|Y0p#-ZxIJ!QfkPVs1b+$ko_kV+gEoz60I(G;3EIWytReD*iWEKdtOK1BlEu^nw~;L74EL2CauVVO*3fb7g$6W%4*
_At#PxM+N;sg(OlLMr&^XV*VWh$#%n;4-Xx{{jRj&iL(lF)oPB}~|JYfunJoL|M2i=BBOVHjd8M1ySwpfv$(iS*C|FFKCW1S!9Aa&}ONgKUo<qXe$)T$
7=IIKivAvoW3`%(vn7F`SB9AX0{wo9fkJeUY)0)`~>(l2W+>09`ZLIgwRWF%oxxYHV55sb4E!*m86qUl@&Fx?bgmc-<-dZ(Cxr9YLjVm+z{waEZby-1~
+GMjLankrrFR^f+@%}$2U^r;526JD;-Gl$(Y?Ytv<8dWoQfJXO3*jswj313ZH<mODAE#FMt2PrF+{s~Qag!C1<=;4#Py-hk}D<OtKarl80J8ftXFx@(-
ozEgGRMYj3p$i<01-b=0rraakzncz@Mdis{gRBT+Q><PQ$7!+1up%iQfwzYo;83`s#NTdffVRp_f?^Y?Ngcbwy@pITB#}YUCXr8Q=oFun5DD4}L*jA^w
E7SVLk6h~I07Jyd<M4=g4Bub4eY|nv>fo9jkKhUg31>EoK>Qrg|{tu01$e!lB%SX6fooL=ro&h3AKzG!)8U<Nb)5DLz5Nqbe0?S7u_lyHYQFNk;;tdtB
|=+!;l*VD0~++35cZH%<zD9WqhH$Sk-MuTTLk(Bq8^uzT|*p64;WeH8}H@b(z7_mQ1L7qAs`O{k*{6t{Q?%L;{gg6z3d+DnNlqR-y^JBP}n_Q5&k)XPK
ajyg;1jatjD~Qbj7(B^=vyv}e_*UUV9D&I0k%Wy<a-b0%`=w(JvpRuz0{S&`zFU@a)BwOL^)5Fk)VK%<$yPa2;h8WK~Xs(g2XXiu|rIH5cl7gPl___{E
d33SL5nu*=iOl2np+d1$U&^3VP_N_uo3P7eVJ>>E>%1EOiO2Q7&0qv~1p({=ajlc7|;6pKr5(r-joh<!R2rf0TaWKd|gkl|wFtV<W)HGKt+UfML_uC>Z
3Yb-LjTR_{P|>E4R!6;}@{08f^aDY@Nv+l*j9F}Rcvtf8Ofadn$;yDY<DRyI=b|#?ptIV7zd6)b16Kz18UR%Hmn5YPRIt*X18<tFBvdycWD5bH1^-KiM
k}UxTIy9GN=ca*`sbv2H0snSLz_&!JN$wMr~MGR!RD~b(72)JpvLwU?tq@>OT<Hrfk5Vn;z?x7tQx*k-W&}ddlR(3hrTsT&R6)&ObP=?VN5+|+(~Q^hK
vu~vxP#E!z+HxDIFutwWD@MZqZQ>f=>!ofVyq&o}`eR-W*erhh?j~T%H1&7KnH(dJ7RmXeyvYguzO9L3Gh)IGjY@cb)^_#ZY~c=>s343zKBg=Kv3PRwg
P39X`cILn=i6utGCyq!FriW~18<l#i`P$VW;dDE3*EgpA1KLL3SlGcc@_L~SHoSIu{*cdJ7;=G&^-6mjCpTQR{q!LiExE+{$D?aG48x**Fi*R<5GS=rP
}h+0WOv@-PvMcoxVGS#KvQW;ZfltB_=k1WL&woQFx|7;!ss?kxUYCVN=OAW*;<V0-;xL`u@LIMDhn`-k7Y#aP|+PvFine048TOO|^wC7}(B*5+GR<npP
t*s%3gBsxICU<aiA)!;sO>;D29$iATZ&XIYT}Yzh2|3n5VAq;{x{NtBUE`@JnLA<LQ<YvV9?;Bbg~(kZC(tve0(73FT7r;Fi=%Rn0L$+Y?W4dtGK|_$H
z~+4VHjy6RtR(S#HA6Ga#Dq5wp7vn(+doFSN-FqzaYb)0@}GIc>HXpq`Fnp5{1Kc>H>|=EhRm|-YG0grN5oJq;?zI!03mjSW7hai+++iPB5+rGswFttW
UYf1QeSmyT25Kb`@zVE{)t#`JFYCcJq=u$P!aRFV%3pLoBH~Y~PB_K^q8kkSq-P{m7G%=>Qqwt)$MBCv<LxD7(>3m0=f&&!5aQhIme$I420+EtYhWyde
51b=t0OSmHJR0+sG2c0xr0<gUWJwq&*cPKXzNh;HB2gA%G+xrNHRqo8jO^gZ51HP`VWaAQ0r08}D@O%hMP$|wWMmvK0K>Jpac(D8x$>xf4Oj?vnSk}y<
jINfAEB9QR@4iT?>srvm(@eF{8dVAn!CY2jOHIgQxap(cl*f6*72iWy<Fav+Oh9>dWdkZ$dXmgx*dWe08k%)8Jm#&$b_nsRIXA0+wB3d<z^8?{OL<1>Z
LbJ!hz=-7dpgH44EpRhDI!|khS=j1&Tcpto2y+QCXkp`ECc<wxI1l<7g&L&Fa<oRQMUZQxD@3fOi$eHQR+~j4-5A%U6m@6P89VD7NXJ^gPX<BuTY=TB5
KW|WOO)3!hpQ2Mz$&hxklRCw`>ZHwk)Wiq#`0a&N0I@lYaH!5B~Hy}0CZb)%hg`7HneP`PSCg#6HLuHuwqk1V1>fHj@v*x5fEh=sLF*rxMo>+Jz*LTIA
Q6w2Y|bWa<JwXV+O;ITtXpgu-a<9H+qXRo)W^648=u(X1k-IhNw`cw2#)K+#WdFXn2E-YRI0*a>V44KAV*lWek1O@Q5&Cpp<0Wh%`a1?20pe*Ab!G)0;
ea0CVdyz;?(6_Ns=~^~;qP8jy3FeGgP)JwL|O^bt{Hrs%XORoE=wYLP5wg$Tr=EmUsY2jJJ-eUjL;3{Lv9lB1#Ftt8nw`@oPo42x#<iEN-p06%DFz1Ef
pz%6G~^+KbHCgT#Foiy>=VG3PCeH|vGoxKM7igwFJEbme^VW(3a(dZ-f3{`Jaoe+`)o@%EmSnQ4DP5YqD@uiZ+>NEV7!kqz^bT}`Fj@KG^C!6}@<gKXQ
m33N2W5XUeL3)MkC?>g0<MI~kf;KA40@|iB5UWKmZDai-NulW4g*jqXKO>>~%J5z662o&$YB)M(j@_}A+M0?&gP);lfts(W4_Tn*rYVd?N349-^QN?J=
)+*;1~fIrWD!&|LPN|oUi)&%&8}Sy`^FSGrAJc_ZFVyyhFVdwkfd{1E|s#W4x4u39_nBvrv|&UU(2;Yrz)(#BgmR7mXi>?PK?(&9DLPQ{l;sk>O~nvoN
5n{rD`AUp>WY!P3?3a3iv1bhdOh?)N5gKC5RJqj$nCAr~T+DPYDArbT5oFr%IRVQ5-mj`y(d@!Sx*A<m^bTT*UdNYX#0&J1j*PR+BWnVPGJ%n}XUN=JP
~PPX1g)K;yoHmd)0ph(mxG28;>`5va3zNbDp>Up$8y3a`leAF7hP(5ePPNf6Rvl*Y8BLl>RPiZzh|7rGRs22CJiWl6xCC5%tA4w(!S;rX|PegdLLG63N
8C#s3rWt>qblo+yZ#Nf$Y#dhwlP%BE%(J;nkyT`CTDbRxv4P1H8v28y^tP_~pQ^*P+z+J59U9ZT6=4@I+mdlXGNvp>h48kD~L;(*Rk7Wulb|cDBo{X^f
S+MtI+5jD+#p69?F3<e5GPSbXysXE#!mxcq$d=jl3i($`E!jOJsOn14)8`tRh6dy{TNX0&u{FYKev2RkqH1{RI>c<eOXwIcD834gg2;cN$a3khpL0}XJ
<MK6y+LxrQFCav_X3~HK0?A*4<SbE!fA_{23jUc7n7LD3&vbh>Ux`60znaR#K=U!n!SdN7mDBh!m3)Tn9*?dmdaHDQMzMR4vQJwEEsse5G!8(?rKq25G
y)xHo5+Gb{(ye-3BjjgvR^XeOp5k<s7ZvU@29F`-di+YiI=fq9UE){FrS3ypW4kH4A+|{Ud~q;bLzeZ40|fA)g88vC+m?@$yBbw=_YUTCp$#ocbTYC~1
sJRqmMTg+hjC0V=msTV+0VvR(8&>m~fua98veLBVG1hbRI8hJ%C*8$}rmyS9zSb7)!e;Rj!ns6Rzj)$<UGJwTJcdI>pE+-KEEXu<H=P~|;b^h{(!@+no
LT3wOBq8gKu&aJ5Oa;qvOhh;ZogC&Dj${&3jNXb1b(~Xf$cI%P8C*fJxDayG48UTQ0H+|4ZtFB5u8PE{#bpux=$yEu0?}8f+jb2)IPOmTxVdo6I936+l
=g?rb0sF=)s?q0|G30=MRYX=(?AT8n;UI$CF8(nm`AQad8V&%X!aGqYU6T1hl<s^PJx%di3H{j_(|JxovVk6^$#@`uVxDbWF53dI28vE<GdUe=D783tY
WkxQw@Wb0G4mMF;?l4Jc^pj;M+@A9#T`u>t-#MC@?oLhB6MXck%MBHRtY0SMtG)S%*4cpWr+n{$UQg3E;=a=j+`54pKuzMQ`3c!O(0eqnT!!Vx+VIe(0
Q<PyVZeVil{Up@?K7>=~esC#~Y^*Vi=m`$>Tyz1?B}<6Hp#Z$S`kX9%|bucmjg*&hetd)=1$o4~!%n$<IL$wBs7H+l<p5Gl530RC%vz6lV%aRazAwnJ_
`Ot!S82E2syOR#`|W-B)gg#<c)oJ7spbA5l@0f>R$c(8@Hj=TzyiOQr<rWgm?}7s#G2>1>D&;t=EzZV20{pc}3qC(tdejfxhTVXcduuzS&F2HJ^if)-7
5kyw;jX6xjd3QU4kQx)_)shFs%?S}6I;G}VBW-$!nloQ5F+fA-0=c7{qIF4`yfjE)}YGfmdL+zXlKG2yQs~$$Y3}xyP<dOtpmo0~=+Qk5>Q9=w?c;va8
Q<>C&1e*wLr9r4uDCwJkA0~6^eh$?!X+wb$vKtbHj5LD;wa^}7nkai^>EcU9i-PRgsmi&PEcOnkF95YGN5{2M+-aFi`nO#0{MTaW;Md8@llxPO59OR?S
+z<5VGiNBVHb0hbZ}*qLr$_y_TYNvv|fNw6*tcc)6dY^E0Bf&1!?+A(;l@dS|%X=f}ER_unOlC#v$<dvq1Y8vO(f<;40|^yMruU3+!-GXP(A-a^&8Cyf
ZGLA*C+yP&W%aOV=x>sz?#@;4K2n*_pBdQ;}#cCj)_QA@eHLoD7X=tL{&Wx$RVknHFqra(9C^iW+-Wm|7w|`PopGCZPAugVC`Z9CVDc86XjePw-bofXP
*FbbGoA)_|^w-*odBn9=+!P9;=S3eD#cYlH}o4_sE4O!88axSMqX$6QX61sv;?O9IZlz4I{d=`J@)*kIZsZkT9l?KA{M+Rz1V<r!@w6fkVp!H0WW)Gxu
>m)jt6?L1gmhQX#gdlq1kU1=V?Y%{7}rUJ+&0Dvx{FSxq!H3jq8b?XMZCUZs^2{7Rd3GoNzNli(6N&=tgmL=P$M9*TA!DfMRo)zd&NRGeAeNYM~EgwW-
nUPR9ON{FnOu*$qD-{)2qJ34Sg%XfV0Umm}q<9!61G@G`P6DEw$)Y+(Q)xa++IAF2-lTtQqGne58;wjg5l~-3hmm7zV|h=fCsMp~>y}y`aLYkZPY;HGd
sjK!dQ^AeABIT9K%npnh(EE98K2&8bff5wlgo*ckT%H{hZjOwz39^ZT3b|o0#b>XlB5r!`BH?39nB@G3@8G*YP>{cl`ak`D9w-)F7hcwMUrmYmt`Q>9A
yBeLhPYwK0&3aKOz?B<gQSw!?<gTaOk9Odd{hONuLLzyZV+xh1XDEqeaPn1+$^9fk1kiQV86`Ww=<t(E5smdOd?tZKO9p6ie<hU6T$#D0%|O)EsozPz+
~ka&{r{a18mQ+nM_m6h;S@84n$ey2Ll(6fW;16fSg0g?$Wh1CMT!B8q5aYEYqP$2#yWqE@CegJq+1Q3oK-jZKe!HdA*HJu$h5Q%Mg}j-?xS^XQ_;H>H5
QrKfo4urkzBIiyYn6&B|*s8P?FSyPlgX9>|lWdMw({7D7rHLG;84TnXjJxCOkxzyj>AWt{_NAT|A=CDjgltj?0P21F!<jfkUcmEJOiD6U%S<YMou#)x*
Y_D~7r&{pA)P%?yXJKbZ&dVa7LROsgP0{2=MAm6A_2jY*Te`s)>2~&MWy9A3&)9JBL4RDFPn+7GaVpYsC$?Zlpoq-MsxSi!A%2B;F8VTn&E5Uk0*JiRN
{-qBsdhSFw8KDTvqI5b$Ha;T7h_mREF8K_J(obIWjRil*H0=UHFPJ(%_oO)ogB`thCc+$S!<{vq0WGun--GiqhPEdHHQkH5`YZB!DVglieidrDb;XOfU
~YXQVH>N)TrP-HvWoLYx>UTG_)^T=;L(pX6k#C6g|8K1!8&jVCD|!kl~9(*=!1BtE~bc01z$>c3?0GA_j$I5t^7nI;D$Rms_1oN}0GpC(a7!QCcuo7Qa
xySr9vx94r-$q;FBM4;{oAiqfg$B!~li*(#vv7oMDyq~eQ}CvU2zCU#$;Pw^{M@Eomc))snx$}mWUGLx-XdgaLFoM3_ggncG3m=zw)9#Sm@L<ACVB+As
yOX?kQ!YlYjS%U$fK~nj3GzG}5(DmIO6jYTGKqaOU3Cz!m>$535lFY`p;ssDOq(K6A9&#U+5^F%eiPls4n8v#_N^|&I$zRzKH$n~v&{@%L7JV<xQvhF(
2_%$g*3|EihWLgLfKLHPL#3<2EodoThu5$2I_i!S!I|zG@T;d}M|Ba*8`>SANzg-t7AcQF;St`dFfE7}%79nJs}u8!V3lkPpf2h$)P!h;s{>Mp7uZ#P-
&-z2aYPBaMHE9!kd;wmK@Wu*5e`t0J2^xuo;2<HL22pSD>8I46w$Ax1i)lmE3$$>r;6yt0uN;E=Cm<rx)h?mi*AaX=B1*j_Q3QgkT227E%8i+I@Z|8<|
X<%3d)*6dy-y?NeJTdq;O=S=aeM{8IH&GTgzePIfL4syj#n1bnhLq2O-EsOOM7_k)uyJ8y+Pt4qSX_Uy&5z)r7<p#GobtVI_@Bs^%J1rGD@q(y-9n)92
kNQEkNmC$Eb8o>;d4+9Z)bY<d!@ibIErXOnHawC<XEB%G85Wwqw~t!l48HKrbspsHboh19xQn`d9J{_)Rq`#Vu0-?4x(G>kACnELBA5F0#(A<wDU(V^l
Lbkdc3V}dOhKXPRF!dd5Y8lIum*n|+l5Yd^XA)f=+SUz`GKot~Uk>sTJM00RWJrpg6@E+)jRP}L9f~Vq0YI05;8%Vk_H}1L~=}CnI<F+D8VxFp{T{wpn
;}b_|U}$B~b55VV;WJg0Qj*F9ZLheDlr*L&D~DGIZP$QBI&V4)n7CQP^`n5(p(&w`XA}19JcFpmJVlu%Ek$^q7?~!=MM7joK#-<-Wa2*f<C??Vgbl1lJ
yK00dcLywsyx;nqCGPFC~=wsp(8OHy2SL^$frV9FQ1qX-J%0A1!Jtl68bd2j+Aa_%AByedid@+&#);p!ri%v`qz{OlrPf}Oqo1rI9mu%-L5Ih(>1BUk-
5yG@;XEUcvBLP@kaw;+%@;svuoQO3Dvi$Dm*iowc?#ExXM!4T}D%lf^G?*sem(cs%OlLIpCLi0r+lVlBC{t32k6(F$t}g?nqalKkEwM(Z<<3WF4oeERO
`}t>W_nlMvbwqN<Q-B3zS|ZI%5rz^Y2<jlg_twLW>EAPpBe6%K5nTm}>nF2+eb6d5lm2y>ie!IdRCHgPf498KSwE|>)SPLBCxe{z_#4##54*&Ll~{c+T
zu97)c(H*lfJD}}8<YZjNZwXyqac33q$dccVGpJ&5<k~xt$}#>Va)NXMXKBJkBWMZ_9vUJH+ltHP6uuQrk!pIq@EE~`b-kdsltXn6!E4lCVSs(s6ckM(
H7z7^RKx5dQwK)OQ-s-t8nziJ4}06ArG`ftStcI+Bz*P&tGh-kSdgmOJoqtMkVEewC-Kvs#FjOl5Hj5&X||45Kr4s!vz;}-9uUGAJu;Tzn5FDr3hOj@i
Ks<NB;opyXJ=AV<n*(FM)jv=xn^Sou2Cua&>*Kru3gVU0>fUP3qa2`2bqi#x?`km+S4bg2&H5b2`$Tx5Ud?v071hFG6MrZh8>9{dePZ(?tByxh-FHkQ>
C5&U7C8ueY!$;h`=#SM$Kkc3YET4#jaUF$Rz3lYE@DJAJPVmdWP?Q4-y37=nG0vKg*T_EbFAc>yFZfiVj_fp}jN2lnJ<9s;UHQ)c~rZ6lXz2YCe>s#@%
SC5k;?@N00(cS>7^A_?Fw2n`(%paEnR-#Q3EW46#9Nc_o;6l4S%#ev1NQ&6z!e^BzE5%&i!YwE$cxey|)r+D9ee0`_R3;-mUVq5vkuu$Guu(7EUOgq0?
GMU{j@3~wO#CH2ZH+p39~o}h<R^~9(S)Zsz$F}4V&27rT3WH_{>P}7ymY`Yh$3?K>Wx~a!eG`N~6#8#=|5i_Qw8p@c8zCtUCG%SXkO-OBbD$KLMz-DOr
U?WlAFlpmNILcm?OSxGzegNN&$ZnEiLRiXL1TN*rSr$|cT_`~lqXe`zMOzxtn{F|QN>E}h!1O>}t0ESgt2Zr!VhTUbHhHC4M`NW%kZx+KtE$qQaN6MZ@
hD}VgSa;hLceh5h|q>OP{ZW1k~Y-ektfeSeA)hSVB3w@d}wt5^s4bssvLF`M9`#Cu!@!!;K-?3QSowOG!>F)Z%mlWLBt?1T_>>x?MPKdWQ`Ubl_4IB8w
GR+=m0fq=5Q}9f5YZ(iN{+oL6Rakx|%boqtk*)qg)C63lR=JC;v1DQhOdj8-?4I0H-N0JPXNWh^AAqPq5(n{BYtX^(we`A#eiwl=4ey2r`!J=;j;@IL4
xqvm{d{3Xl<`&aV5;N!pw1NbdECRUVtnRm}JiSqOLYXt>)piSvG|VLEj`hOe$uE-p{9zo;64f;cRPLWF;}wvNmik=zJJVLDx#j=h+O6&WS$HIe{MCBd^
Gli0jN(+;;BBh6pnzJ>!jT1+b(n!1Ae10qm%7zQ4n-m&=90EnhgC&?iaZpV8pHO}#eqPO)cK=iO~C$NYX1~=N!E&S0!zsT;!xi&pRK``_k{KsG@ylgXw
2nMFgWUpskuL)2sv;=^M+R;Y4b1_j7_lW>Qa{9iNtdZ!2&QukWZ*Zj^M*;<`NK>q#D)P;gMT!`1YecgGI8|gAy<c>Fm@iC-V9w^)hObjrKn`LiE!2fUD
Q(UUoMWi##v-pJl;Wl$IXpaFDyjyFTHB5u=5CzF?93iy52&`oX)QuWT`-5jc-`h=wx$qf*25BbIG3mx3IbC(+e5SgA}Ito<Ti^S6QU9sI@(oR?N+j+B6
x#jo}Gi?byiAZ4drww89+u`_7+zWzy-n7!{15kFllgu1&X;^VH~Q!Js_KKbk?UGtEug@p@b3Pj^1b*))=#j!39heV!RX`Q<Uck&@7^a&o*DMF9WUs3<8
rNlY|POUOvy9P8YCE9U&&H4Ejh=JM;+w%sW^}=RO68_v9tRY;Vcz!c$iSFPO(>Ck>}5%PAljpc*G)z+z)|R_Gqp0+;Sf-mA3%tmq(n!J{t<lw}?7cSoW
eq?d1C&rR3A>CcOCZV9E21ex+hDALECwhRI`aJv&{1dO~8S?i1wvV-~+t;%y{glJ$qVz<x?193x5ki=&IV>(-rL+7=^|M3M7PTO+^p!WWNbL1Y#ZXjz$
Pohr|nv!Y4)@jd0Z&V>2r2g^;%=d~;?_$~e*6ypF8b@30G_ywy;X`8n#=;B<?i5jqxmF8Z5d~#Lp*5x@ARyxxHTyZ4aytc$A#1`@cI+1fy%4W_H9Tv9G
zwbQQMlNA26|~7cOK7)$-PJU=UK6qtCfZ^C?8FQvCQHFd%XmJVXku@K~cCwXcAPbV>%8P`S^Um`KgDG8m!6$tE|BDouADgK$atwolfZ)vZw-y)Ca4DY>
!R`2+Jk+N&q52Lv9g061ZTZWvYfd@Ydndz#Ys2+9%OfYn5t-kHSSvc5+NcAg2Yn4TvjEI<0!6fKizEh1zDg1|lFPA8$LIK^H>+G=q{7I!l6rf;Qtc95o
*YH$W}AUM1m&*h8lq?yqSd^JY^NVl`55Ex0d~tzg0ge{Zo-GO55GT<$(4#R?tzChgsV9vcQ!bR^MYYpA>>5e1sl<1(qgIcTyOP>>uT*gh1Onq<jtYkES
;h}Rw>o@1$GLf+kl@PGzNY9ed14cDE?)eA;UQ($I^V52(_dVX@!@HQs3d(mk!lV1t}N(Bx1V-S)}ZUquUfT@O35kf?q2dlM09MZ^zcB65MlbxqWooU(=
<RT6S!QQCx&yZo(_mh5rY0J4?P4_Dp6Jfb1*o^jD3h}Xp;)Q|}8kfUA*1(>P$pq)*OoX$E<fO<tD6gtwZG=DQP6ZeZU>kGWmj>91NiY-b;hRpkM49Mmc
fPG?kQIenn3%(8IB6%{@$*=h#h3V5j%~OBJXb(bE6lF}z)mb1zy;viLbzNMxg1hUouPWEPcQDI0l#=mE1Tqor+W`(2AVMpm250(Rl!gosg#t=sdZv>2>
&86P+m?_pZ`7q<<JPM8m=p0%YA4DL$XX1{il>|nkwOn4G$XLbx}z51re@<E~hPUpP86%T5DTENDjRG7}~s1xvrql$IhbWZk`)eDBTMidyb43G(<50Cso
M8Qqim}a-PphF1ZDVLt#KtME6UT91Oq-qZ9%?^1u$&!LP_QiysLI%cPfbKV&egWW|?MIMV9YOK9rD595Sa{i&Nm)2Q2`;GOOf?RGOcV%AP$8K9kty(I_
!ka>fJ0~vBiytSB+aexqB+QoB&$*$<ic|)h4gv6&-cYxFBICMG@1Pr8cyO`V69A&%^op$OA+K{9V`Is&J*wJvuDmXiPtt8Ku98Dt#wZ%z2NzVq%tLphy
R-o4}TZVJ}avQkU9GdvEaC(qJ49*{1Iu*njn8(sz-dMu8pcC?KDO4tsoKW;4MBt&WCE14@zIuE&SLQ&{h7ldsM^$mPj3Nh^>?x})6Z5o><}RcCJ<&n7e
~5ZVfXBhaN^)H`de0&1>3@E1(L$&oFV+<0<8VIZ1OZ!SE2@_U`T&PjxMURWHTbMsmnyzQRSUtdx=^F&R73xDE7gdSFmswLKxYKr*#*MMIh2CQAy(B^_?
({mtl;lC8)3=4I8TBO2DBR-gBIsI`bo@r0_vMW3YcZB3JUGT92u<8p2CJDsvsc56cQ78ZFj(4D2$21lj2nw1^|sz^bfUnQy2n|Dn-VYW>Q<-N{=w=uO*
G5C{)4lzbT2t1Y6JACB^R*<sN5>K0Vcr#0m@~V^OE%y0hp~*h837cAsR7^Pfov;38qe!$KDWN;L44XQ7d9bh~chwdpXEdNkD9M+m2aunhND$HXsPtJw-
jQgv_C9+zgU2waCW8jpqEB<nEiWB@}|(Gs)<6caiNLuno))wkNQO9LO8QYow(x3x4z=rl^K+~x7A*-TQWaW*tS+o7Iqp4>A$!3Ktt=6~mShWh@pv24<h
T9g7bB`%Dn9(9m-YNfff-qV<Y#sIq)m0TH7H0-wsZRiw{IuXTq``OVU5zF#x(k0Kz9ig91K1Bt)^nT~2RRw&Qce7|NI53?~R(6Ax(QOi(l&Sh=w3MV9o
NXXVm`R(PQIG`}GlF+7=2%hu6Vp68c&_ErE#f4cI75x#@}u&DuZV@LJj_r5%1*@S5it1dND=a6AvIp(E~T<x3`9eT4Luv0skB5C%%MAhayoe|`w!HznB
uB6q<+v!?X408`Wgx~LRi;cR>b$Zq=UMgyHmUZ5qVWFe2c3tnwTSesO}(GY*nB*N#bV~FrY$8dZ@*m(2ut7i=831ymzOvNHfk*0I=HznHG3bcx|FEf_W
VUuM>4<{u_@;CcGRRbV6*aW4eR4g48mYYP3nG0SdN6a;O&8YXXdE{(w+~zS$JfRvZ}zXD~C)-NEc6Bd6MsmhI;c$i+*fgPgHC%*xPZIK`O==Y$S#v6;=
Wc#?5S3XyxG>ulGBwV~N4M6HIx5Z8+_mVF>c?Mr1cC#l3v{6>_NumJ@~cRHbs=BZo}T42l{W(lZ_f(OXi>0w%&uMVMCO+7}MwxK6E6#%yufSZ#;BO8wk
I2cPu2uX;V%8=Ef>H&<cu}YbDB`K(#%4lrIvfRIA-&rQRR1x*nrs7WysGCRv$So2^&3fGds#+vl>`F<aD`w}d3uS_bt;ic9ARdiOYlN#UO;PANi~Ug&1
!<n()-XE2%>kzLj;hXO<DJ7RBdp0NehE`c_oy+#@Un@qaLSPF(^UaF)HC|=`tT9D`9+Ec61Y1ORI;QBdZ&*m6inhl7a$3>uIq13gVx!NZwlBO$x#y`#v
!gLJ22<02%ff;(8Rz5>0?8?D%(|NfO+cvEFicruY|2#S^z|qLYxvJS8L(?Yu9X}8%Tr|b4Z2aGhpP6`hoI3MGa_mfLKyB#Nr#$C?KdnXR=}tKv3A4qId
~lI}2Trbj^{6Sho`N7FLFqHr1tFv)Gi4NFXOGZ&~5BlH|=QSq3P8uB;B<MFSRYJLd`%xUN47D`gRq7&#Cib^DmGhUD!zf&@4)MVUZpqw}rZMDH5QmCF)
q>d7FP5*vqbXh;HYY2`0P$xj00OhiP7`w=(;KDo*$0$&_xFAwxXncy<kWIju*D!RJM_XxZ7A@@uwHN9&f(sRTVf$W-uSJ)l|Y|tK*rA95Vln~{`fsz^l
17f_&SvARBm~R8|jkvDURnrd!|KLDt7bc6`g95KQoD`>NATCtEU%}o4o}g>Y*omT8&Jj=(_iqRJKCz03xYp55HRvig1<c7Dr!H$c5*1Td!f_S2(lzoyc
#|~7F0^LX+8^vtIG@fv2$_fmv)Z%JBtW?!m$+#3arAJIrLy=XoH9abn4<uO;jCc&Hfae?Dx0QU@B@-wftiydvg@H4VDqt6Vb6#yEkJY5ww)U)g>3N1zo
O|gh3oYI;7q(TuyV(P7M?&?y8F~1h#wcBVKlB%pe+Dv#R-R4CEJ5J6LH%9{17tKOtn#0ZP2e^Ortx-iV&4IbYum50$fnd5i#wX6256?)RbaINOV!wuxE
zW4P7HwVeQs)kRFou)mt}$q?Zjk0K{B4^`nYku|7nY5kTpJABIXi+zId##PV}yAYMjBg(PV=yzS6P5Ch#~&WMCNqRx6iVo<;&)Q(li1z~g(ESahCY+~i
9q@96W(;n5tmG&8J8JaM32wIq^Nh5{9$6jzQAg}<LOSwbLK`|$WX~enEMTT_^q`P|LwW;m7kYTLTFamdz7U<B#hnpk57gQG|t2Tpsi$17+P7gbWWsDRE
Iq2q7Pt%hD5Fo1<OE2#`cr%nIr4<9hD0;p5^NT`RXv4AYrVzat%v11GmYHN4`Vibf+FXli2lGL#TolC3!59t)$RbNSLk6)k&p)?xxz^IXld3^Vpts%(o
O7=lw}b^Ch3?X2MSR4tkV@L5fcH?Dy=zb+UZ1B8APsD6H#<lzAekg*Lv+=~Fo4N~l3|ny!W~xFfNNZ_=pvqbr=^HzdTWek`40f0r18Q2>8fRQ2S=Otf`
n&(A-oQ-TadSM<d|LyozhjCPBnx05|+jEDOe?%h@}AULib|^Ib~bo><*J+iOCxxVNAaeat2DqP)N5sn#@X8$!Y3NPB|taOAwfK+hkq@&@hR@EY8YwsX5
o9%)M$s@+nSA8An3aESIY=Z5mSEx?uQ_+M)x;LF4fS#OD{BL)JzO83)~yo1ogHsUS1Hs$F!|jpvke_LYY4umDg7*$fqqdg0T@2$#s|XQa@@1j>M2!Y^k
d)Oiq4ioQq;3}|?31(!r7QX*AhI9;b(<j3sfcMmbCuAzLPUN;A)_5wtH^6?~hAmlg{ZrILFFHI+LhK%DUA_7YXn*jZh|AWRI4oXxyrL;K-!cbRy*ePJ;
$+>ExZ&wxgi#emm7%2;bUV1am-GEtc#SN&fY0?1DVSZt0D9(VSNsvWDsgxUZ!H-ZXzYKk}DS@*oxRhc#C^-_3tzWnL>cM!|yh=hBN`loaQIOgTU2x`k7
@9dE;;kW03IrF#@CkQzvx<tQCWkt;o%KJ8-UXe5(FlTT2hAH~^|jf|K?H;3R8nZ50JB>mv7kK?;j2p6hbpc2(?TDVhHZ+T2gN*1A-YP+f1^M*L>3@e5G
r-Zl{Wk`q{ShJ(p9=aahjIJ0;gu|1e~HZaueP<k&kcAf~z49DR7&AMC<To#FdRUOec3$#gc}Vf<Og#jI0rD_!481Q9=?5CbnI~wZ#6afl>6{gX0d|n+_
GwCfR<==6_3~0U?GJ2dd|+**FEzxv?r4O$A(Nm6Gm-0EH%jgCKNRm+_d9s#mK{XVF$TAP=&}=q|t*4*fXE(#Y^@w9(CmUQ9k{k1#g0JCs#^fkVo(b^3~
=!gO@G(DRE%PggFjEqe-T4}?~~4%-ufdp;EmF|`WU7;Mxc&s#-ul4)>tl%51RLNO=2MIp;x0?3X<fF`=CRCraVOTSsU`cC&S{AWQ=F}sJ20s+Tv$t>Cn
0O#d~VtiI)WOpXOj<i*DRf|}fdX;ZP%OH7gGCk{|3?DQdq6L6WGBI?^NNufk&xXsPTo0y;=}FIe&Cu~M77%?stNYx#v#qYeHx|W9WM5Azv>|{^`y7!Lf
v-bf<yYWUtum!xy~u4+D7(Uxx3*+Lj=Tt+Ot7v@Q5v*-T0#?f82XlIGA!q4D}gR&#u>8iV1h)*g?}5ynGV_tog%FgIG@C*6^C3e0#8#$3Tu-h(iV^o4Q
TT)I<tZ}Qb=inW*H9kO8niR>fFk9Fe`x@y`3*IR}!NE?yV>(R^?VP2(z7jVpmduyn&Jk)d;O$gr{ua!7uV9DuT0WwgJlNScwkYcKFFXCrO2{BMFQV$Vw
r2sT?}~FU<ZRXX~GdyrLL-_(B?F4B@fNLR2-wzsv3gDnB-X8>lRK2l8xRm`XOa_NukJj$NQxQAyA2V$Ni=Oc&B!#2bB!NL=YZ>J`ru<7|OgUql&p63uE
X)hg$Oeh#^6Cbct_K*J84nUflo-NV0%cG+-(dFmfZPbOPUezd6Jf?mK<rPK-cW*adY;UrNA4bcF{LXFm41%|rZd(7V$4|aej5nm}knO$M>qE$5>95ivL
Ie7*MEoE@fIg+Jy8BTTPucUisUfr`9q4ZF-hJZjX4rm7*G0GYyOWXuob(p)T4RHcA$=ogiOeTtuV0<YcQ8U{729WZ~Nu7T)Y<6a@#bF<+*%F5VK%sPik
PmoHS>evz#nv$Y7W6#@oO0HMs%TZhOp^m!?U)`}KDH7DX=%~%TwE!Oj*L$MoE8CF!!B}0*`eU_<bNT564q|Y*XXjP1XW|GLDo+>Ph3}UNKGlFUl9_*qE
rHY2|^n9mH@zX<;okARXot88Wn|`vlKxUU9hsyhIuR9$Am$tOdJ4}_bo*mO)v$4G4$w0ZU9`{@a#~qmnuX7AsXCQ^IK?AMu|l^<QZPxoN;1BQItX0m`;
<n7#pT=sQL_`mw>ktS#+1<h!RT?5K^_>$_Q>6_O?aYEDC2~9ig;d3sfZ=d#a8K0gjm!xwF&?P>If+sk+a}nw+9y1wzqHl3pBRDA+$7A$6rx+E$*GKBlU
?3=W&470gn!`cSou)v>4Xk<udMSQ4(~<Q%lULV_s-B{`iO@?%;O+HP5Z^oG@JqaWtXP_5V|6k~7Jq8JR49jN(Ll}S2wl%g|ax+W#APK=w_q(X92C6_Zp
(eAFeAsqY=#|?~U*4CE6854Ecg~+ssb%JxHNI#$^z?8J%iUb{!19S@@`s*mbjmRn%BI3HDQEeBC-bc8puc#tl;FqZ5QPJCK)hA6zOPq#OGeAqaxR>z%K
+0O~51MBt@)czj4ep?}FJhYHNF=3sdw7)tWI;J{*+-_(p{}5*uO1{9Tb=HUVy9okmoWS>qg01WdATezb0R>L&CW<Yia4ez9y>GGv80(v)eNZQtAsMc0;
40y*Z%=(EfM`ZGzkgJ7n^d5S9&@WLjZ#^MCkzJ_t-u+zNwZ+%Ld#U(=~YaOSlXWGig^l#V8gVx=1cY5TVaWO8$pLbfh21tR#DSS)=z8Tu!VBkNFy9J-v
m1<||^UjChIjc&du6Z5%jec7BfWtx*D3rW`Vv<fve`#XR?bP?i|}(^_O)ylAnBX~ut82Z+?w&{al2xEHe!QP;_0`lX?Z=;juZunZbYxb;kdAS5Bguh*<
X<v2CY1xJKJCnQ9>^c`~JO;@OCQxA#(@;NXQqjU^)OS*bkLX5ykFoLc$TJX(MTAm_+y1CJC6p#W9P<R279HMmE=rJ&q)*1Jf!L00@tw(M~a!_&?m6fva
I0tYKXhp1;x=INgTQLfRxw0sZCiz0QTBIqQZZURD%8~VHzX64P5GPCe1x>8bR94Mq+NDQ()R{Uehk83pd_y%xt9TtIyY`9nca^Y2p+`-OBHwCjI>wFnO
NF~MvVkxW#;c|KY0Z*YGcj>KYK4NNv)3xifc^$u$Z6;WUzwc-Ddk*HlLEG=K}z>TrBR|ctuptMq^xKb3n-075G0UEP1SKl=yZHEIs^`)G630=4&_0@Ya
usHiyHTB85WdcOw=^2E=`FTj(TJtkX<=Hw#dT`*VUqS4Q!y|$qo_<1tOcKpiE(J!0c0=QAa5v2oBK*!PAve)QA3x2nw640|W!2cZ0An8EGh9Rc+F#VL(
_;_He7In!HC;pZJ>HZBv4QrR7Yz?uW?^%1kqJxb_0+J3pUjB(qy!cb+<A1I~x0#|qMIb$42NOeK&aNlemd!zuW(>}z8(F7RFuAGeWZ2*#hGy+0n_ODDw
?h*T8s!|FtFHmVryptBP*RwtwB4wX?Pc|u=+Hm1`iao6;h8bz`$gS2C}zIn}&iBb+tS`G=;b{XiDeX_HLE3xjWJj`)PaHuO)tq8K@EzSbX*Odoy#s_u_
Tx-5azC*(djX{?DHue{Cm)!7#pZ0LF1I$qorsn7iMFibF6x7?Kwpi1cV$&-TGDrVvsd-B;RCx~mO1CqXjY<i?$#cL$1|1ocLevW-rR?%krZ@TI8T4OEb
xw(RTbM~I3J@%UmSaLqr;MCQylqIIO}oV>g5lPOQW6ic2y@mU8%IO#H*^3nzM?yZ@G_cg)!AaW;9;kQ#dAQLSi{X(maDeCrNuCk1QH;t74RN1l3R0xjc
{+VjR~5LnJ_np!wo8m`Uql$^YDmmT1yNDJ=~H>nCp@O%xR#TBOvE(p-2LGK;)h#q*<}dxMdQvfrVaXQ#vh5Ow`eV(o!37J+z4%`knf8H#2C4c%n${&9k
?h;!6dUnb!l(Emqxn09>mcc8w#JelDGUT4oFel20n3HU^8-d_vKS5p3~l3<h@S08oo}u;(NXnqKHGt<)K1mE7Fypmj=RR;3Q!t(2Nj#Y80&mMU$4MYgc
jN1q_kac~aoF5la1!I<}TtqZmcN-ziTuTVhh&O03lq!yeOL_jGzpePLmY$04S@$X_)kyCg64*f!uHcc~4*K`KdwgtD_8M4W`pD`Mv6D^i4wWv>+*DxPE
XCyZQ>CmPMD!4)=Z!2!cJ+P0<@vAN&_EEqnk*fjQ!j%ZWT9aa?^awCA9O0-$u$2th3D1k(Ce38x0b%i!%KAsY)C5=M?Ua|KBXo?-*GT@9`Yt2<(DkX+(
Ddv$6>1pQu&Pm~Asv8YxZ$L4;fp|Zg#&68`hvg4sZOt&TXX^>W^)=BWP=>oc=M>H_1}wGu|h~2h;o=3Ei-94#Umt3skKy<cj~D0Ayvs@di7$OtJ`(Ko_
+N|(!q3x`p5v0WGY0rNi-G2qD-+8?m5IuPaPMd!?ogujF9hFOW7L(KSS?bvl$?aRTa~2f2@*W(YQzqqLr?rN?jqY=}C>NM2Hu|vsCZ^Dxf;RxKt{>I-A
@R8bxdvwASeKF?wTod$N^aTb#mKO}LkX3GUwrqlAh`raaV*?x?iS^D9}nz!<T*pyah9=H?4(0>!;Nz0wqhh8F=B7C1k6XnD)4DAY=G&S%ttn#qMYITj^
0y6AO=)@QYtwSD7mI-jQOF0d_Cfl$;!Bn}fZnZoogm{M02F0tSq!X{8H*P;gn))uhamK2c(niXPNXqyYZ*Rb#`y71*ebHgk2OvYM!1*a#)D%(I{WLO|Y
fzqh%9&o?HadTT}A*Wx4>=wilG_!6>U%>*#L>e$bad#!jv?uKA=xeK1N$M?FamqB6dCW%Q>~w))24OE73G>(pLrJC=hu@6iZ<@O@?P8eA0EIYllBj^f8
e}IWs*^erJ))kjWQy6q-Z}SGR4l|EKJ`SACJKAd$=lJe`i1eRb7@Ls_f+-d!nO&AVT^~9wD%ZKkXO@acp)%Ddj;oEN>kVp$Q;nH3zOO!iZ~$V5Nl0@OU
+-=x#UEGHU!NYwI$AXOnQcBRg_F!D@Y4ww`X?M)43@{Q3{4f9KakNU4f}3;*@GO+**Nwm^z)}2Gu;}kh6g9a}>!vn$0X00W0-d@zE$cH={dXJebwFSp{
yZU@|R#?ecn!7AQhLJ!+ILwHWDp&hae@pP@^#IZErBs5wJ>jCP_s@I>D&r%4TY8$&gwMH?npSf8uFiVz@qG2X^zzg1%)>}HzS5j8Vk5|V;FJL}bTSHwt
^sI-Hj%eGu@B-6uOwCMEOqOY2R{E?zU7J?kaElLZ=bx`1%7ORXrdGxrlh8GH}52C3;u;^-ah@q!O930bhh1D|5YJ8GZkd9J2MrB;cC(zmIR}TW@@(7@O
=^9-yCG`FqJ{*TIa$Mn!fMccD>ZbJ#O7dMVHuNqm-G{0cI7y@J486}Z2p?GU(snI9{D#2j@Sz?=G(wxu$0}ZM&akARHOTU1*l+s`b6Aa97zGPU>U5-_o
GA@T#!jA>ats=UApoXM$}8+R=1#<tty{HJjbB$}{-fVEZI_b)5BUec@U*ygxbQj$2^v-S`YQE>@ufoUYDo%VR^I3=tXdsZDEXvun=|S{tc=Oz2#aQ9t?
VZ_2IM?U!BV8V2zw}`{ReY2t<+Syhttaz-$8pC?l(R;h^0xr+ZT#u&O$<cAcsX63?Jm=q}NYr^^6^f@aR6oR7F1|gqDZ1*>Dlu?Hbv-hViVdqExDa%ez
MHO&_icM@8$BY>7s*q%~?2`b*SG>a^>*YW;uW8i#Dg_y)-h=!)WnQCTK`q3cYkU5tj)G>blptZhnn1l%;USxSy`kSj^Tltf4{2MSt}!m{R7X#2Q?05Cs
57cYlf3-k~)?z!f(Lsir4kVw0jPUVRZFUNcX$zYZ|pxBDx#8lCn*#P_n^~!Zas`fnS&3BbUXUJ3(g=x0U6$q?YE5~}7HVMxcRc+rC>!UeRV(84YwRj}u
pwK{JV?Nqq=yz&Qt~=51%s!LuMZsp_gkUshMmVVIX7rRaF=6Pfiyxa0Efmmf#ZF46{70piz*VXHm(Uj**mYg<hsw=JI)xJ`3qIOLV4XDyvyy^LFA@!{B
{cVjiZhCChgR+C);}P)Kqk^3I@y=V_UcbwfoZ`=c451XtQJn7G!9&X+v6NboJJd|s-Ro_K?69tBHDhCIST6IKy9>#st8%Cuu(!ji^2@PJ@?2{oG}nJDB
ulrW`Gx-tOXPg00JaZ^<+)c<+zsA)gcs9iM7%%$sLd?U0f2JpKX~x9eSsLDbum3LooRcfrvyK{1+4z6e$IO_YtE(@|mfn-3gcEjEu?|HCD%B$o-%WMQT
OPmzni(weV?VM&TD^ZUW+Fs$eOOh>E}zeHJyTXJ8`{+n}Bt@bE)bfz^UhmQ;T2LWd<{6g~}l#1O7C!cmQ|76u$TX@kH<kO#pGjKbCCpr13$OCiS%E%CN
OY4qGA<F2KS!8vYE5k%R6VUS};6tA~((i?3CYHL(S3T_(U$Kdk{PfAjm7=aI{YS8OFoh^=BdpJwkY(Pah@)Cghw0r3s^Cc)Ch3zq;;UP#B+$GZO4pW41
qI}5#uCwpnFpKb^8_L-9z?INwTXqZSSt3V9B`kUw&;=4e=x@Y8nYtDw2d!BsBqYu3gaqnzOEVq=ZI?t|0wnJC&NPl0kOCbYVy99AZ@4t`aob_YsfrF$a
LL_duSsdi<*0XND>MYvlFY!Z{mS{2Z81<NHHj*u>S!F%gSAc1ri-!367>#ByJZ1kl$e1WCPt`N#AMdVP<UuG>`IxmLZ6jwh3obzZ%fA*4fLX@2Ig8;5X
5*_CGrF%d<LaHlYrCNW`_Z0MTV;Bu}#CAI*#qx1k`}j12<v2A1Q7mCX>n#qlbE)o~hwEflh#qy7Z^X()9C^HG$W;<7Q^kPQnq?le~<{O${~Cv!MaM^r-
^Piwdx76t&>qk`n{b&^%ih<_k{?3GNF@zGl9~j^5cCT~DSL!<>FGm1SGJ(A!872-wiNct96dc5(D@gC5~^iycQ55ik+F2*W>UVNx5}ACxAFTL|>5+G4_
d)@lX9y2Y|G4>%u8{gqMZSQ@nLOHKnW(+q<$g+E8Y3wp>toCv6ECRXO4OBrf;Qyl`K_bfPZGjw22Q)7TR3=b`ustyEf7T}jkj?8@_od_lyP*I@H)d?n6
ZR(_f5uwwnq2Odhsp?b?Z2@MzJ8QiSI7Ka4r92T*q8W%>aRw4PLkXI;06m2nVqg+OFKu2z?hLX@ww4i82*n9DNwhP37J(kjHIy&6Ii|ptB0U@<X2#R(>
L6`o<xT=?doG#2JAT8S1fJpr5Dw5Fc?_CGprL_CCOIx0YD)U9feO!K>jY536E4S?W(Lm*EYP{2m7*$cF~Mn?H^2!h(#%eHfubUpkH|&PRWdT`V4XrynO
ar1H>_>Lf=?PZ@<0~j)lwOiK(|YgK1JmK);C~UJ^8Fa&D*F)ts=k-3d9$hHnfM(R{_yBur3+Og|PmiB6Lx9xYe@s5YXk!URt2&bY~|o3GV>xZ?*+emWA
FBGvj6eVF<8SQQ!$VMWE%7gO<r=wVR8@H;3IMZDjSb^?Rr-Q!c-@W}UooZ99OAlmJQKrDPzw41y8JH%kgbu}i{E5ofraYP8_iFax3!a2H1OocmoA=?nD
Vb%!yYGW4U2ob2mBu(s?X4P&dTa{MB%br?)vnn5;(qQ;Hti0Q={R0DS<NCGTT5G*k2jWP}H>e3(vk=-2UBlB70o(WL2m&7&Ckn<x+RJd=3o74zTQci4I
BrllkDI{B^=D_FVb2tB|dr;^@ROW&3W0OduNas1rbb7!oEQJxL)J$hC*;YUe)V5x1+(I)3a2gtB(6*GCi@+%E)j4p9DTG%uvl{eos9n%kXByhg1ArNd+
(bB2mkxYTw-Tyd{q`QR@U%IjWrp0WhV;0ixzI*wmx6H>p{r-J`k3&=H>#d1T$_3dKi^f<P~6f|xX@(lKhWsl+52TV4s0DXHrXxWG?Ev%GoheXR3(9GHl
jN}l!0pRrUYsvu)k5IA?TN&*ptY#*e&p;$e2~aoBHZ1l!}OOlP?ZWltqCC%0Iup{-6K-zyIfd{r~^#|N4Kw{>Oj*L(}Zn7m*Sp60F94LzM1Fu^<cGzW(
`j-gFl1mkk3<$2Lr!-{&7Iz;j3vWAQfTIKRFq4PYAV^A<1%1*^(*z2R)Puk&`2T=c)5KjlQIFS?m*+jG?aX8&qh4k0t%a_+^K%;T!3Q~wS8R}TUxGx45
tT78{uILZI=Z)c*&B9C@`&58bBoU+NUn)UHo&Pw~*@OtT5%-@9Z;7*(@CEjtK!WZpjdMM1Ee$!<DIyMDb`X*A?udFaAvS8<Gz>;8xhpz7Rmj3IDlaJv@
>-Xyg@bE=#fiT9Lzp<u*ch8LY{SKcJI(dxD&h6;G0im-Hu-vF|^9bW#v>g|-i1Tf~yZuYKn5kXwIZraX5~xMbssO0Z6lX%3<UJ0BzCh7bWgE-W%AwN!^
@S9pT;21#Zg)^D@)!0}SWBFjf8+Fho*qT(xZZJo*Z_7x-Z1ZX525F?@_?6MU)fuIcnX!0@~eW-R~IDzZpdK*0APf0z2&SuJT(VIf%C(je)l<izX)ckuA
hDV^j*M(zdHOlKybC}hbN)n>lY|Nfc*?jeg}g|Krr%U@h-k^pecBQ2hE&^g$lUxyoq!El$|FP?2jMC1oMm8C_Sf>+};-vBaidzFpz|Taa)GcpuRZ9X-l
h}^6=QzaQ;GV6nMkj5070Hr7t`21Gq@PKUJX?U-;7Uv*|26Jyt1BUl;@<w}u*D+D|`T>7FlYC6MB@6n^9D3`?2geZ+gtG4l1AsGD<cp7ZD7xgk8sbs=a
wI6d+`{G4E1y-yN*wqu;ftD*z;^+J22!>IaA;{zB+djC9*Z+;#vle1u`l%GGS`h{TF@v0+Tf4cT!D923(lNA&i&iZAj<go9gT=AH375JiOc-H;7aNPoP
d=Wjyuja^W5LdB;y8?V8P5sj8nf*naTFY0ocl&xN$cbI|Z{)rvlEUwo&mXc4U{m$q=!{GV0@sV|6AY=(`Tm<Sm|hDn4aBFuw8ljn@;ChDb7O|Lj-!eww
p%1>zoEOJOx~|B$5`m>8g!-R$r;X{Cx*hPCdNUd?mO`y_$#A6y@Lzq7+|0LMh9`xX?efQr85+7_<^3U_zZ4~a_<WiF0lPm72WsbqMLNiRh&-OIWy03gk
Zxt*xL2-@Di{a1MQN3ljWn?3sfM!1-8bQ0K>%x=Z9~hl>cJTSjho@Pk!Y&kIMDx$<Mw-Ns>vPtDI^q5gC0F0Qk?JL;HYf+i!=zzII=XpV`6Z^+td3RG!
xtERPfVMaU}5dXEPp%)V#=oG^FF{ol4QVBTDd%!%<=N!kpbRrXuW9ONs@bsK2*e`OkTiMH|mBIyvu_8|2<_nILT*E9Wq?c-kH5kOAo+vAjt{Y4&!c>h^
f_je$jO@7mn!pUb<ZqS9z+Z}H>Rm^!-xS=qIt+$x4jpJ?NH3G@x{7^9J=&B$H7;hPzstki*cbt&;d9yYa4PPvMoO@1)Uixb8am7Myy;!;^HFOu|=K}#7
b*_WvIM8oS_xp96y!T79M<B<&J*9joCZD?sgJvlWe2=G_Jo*b)ZGaW?_eMg4pp~zexg&JN&nW~{;NfCvH+?~aOVCzMO7d_e4Ch!OM9>D<<u{OS29ovr4
cptYh`d;<p1pKGl!%JwA%Y}>dj_)YH}xs_2mHR`s<SxmFBL-dcQ|j_(7Dk@`~E`a#$Qaq7rcW;=$u`-*0JB8<MzhwP5Zo4(?4Dlt>v@&QLVwH<fMm>?>
Ys@7ycrN9>8WNK3sWYeevtHA1_?GdMz!C#II{-1oQ<q<^<TY{_A~#;2lp~0M-Tw^qi>ogkOVsFC9EJ;%Lv8PDB4oHI~Hq>|B(#(&J>h;6ks9npO{qHa>
1dl|9G?@9NZ#D`aZfdY10MJev;Hi6y_;|6t#7spI-jIrU%v-+%qzR8s%J{iFU$|FBFM7maiNQq1_R*Q>ew!``PU(tn#aM-0DSF8no`MA<_g&%E*X%k3X
xO9m5r|Li*cA^3>^-wz+&lCLB6bAIu|>+7F5p+W9HygvMUTAL4-Hu&S=KFJS%JNezHEpO7-1X#2D_44AQaYi{Q<-^OHzsAA-WZNeiVltWj{^i?Wj&#ZS
@BudP`^D}9QLPdI?$5i%gyA3KB%AL3NEmr~X#j`%{nC3p6IKtu?EdGKmr1iAcs{)DLxIHCQomojj|6|cv+5qcyZdruAM@+~dSwh35?G=6@P|GQIE&}h-
Vaw5&jZ}zeEe0L*M+K?G<|-&&qE*K{cyuw<S+DN&NBavLON<3-|rZ|Hm^^|;`en5s)#K{n`7O-91S{_+JKq)^w*ugel>?aPhUQ0k<dAM{`1AfK~X!G_P
G%EuWN@b2qM2Bh0OBTtK5|iPTNx8=MLJ}LQCpe-+$MR*pTV+q=%KXW2M2KT=X&?UUx~LOmOnPhu2+eG#?Tx@%HuIg*?s?`*d-xx3S4;_QPiz9XLwr<7d
0v<SLEFm)+jf<NM*ByV%eLWD520-8uUPbezY-a?|}J0vkFlx332$z=|RfA@qHI0hE#Iou{hIk6+-L%IM#%`t${>8+p&^Ss(ts#04-QSWnxLE@k!}RPZY
Idz4FD!6vO;^XUUt^$L(moVT^9Gl{=31I)cI{2Wo1xfdYt&pn^tfs7_oeYgWxz<JS!x}SS_Mhpj+e-=o7dV^~l@6>Yy-GASVD9_xNBjVxj-8{^xP7ZLt
z8RYb>QlY{x_O<fWUD6~dHVY162vy8Kdq1%`-lGi9M8Wm?jIu7y+3_}5goPvUhC5b%s5GG$UI&_oS_4xQ+~PwXXUtvk@9`|4J%eDgo6ICi;xiD9t;N%_
g}DLi6UBX{{QLqIpfSx{O+~{%eBksWTac-rK6aS-~{E>?|&V68>In^``e#i$y1f-bNg}S%5ShWeaL=FtY7p9fP~zhPPvvBXt#$0uUt?6MgRWc<ty^P=-
f>(8YfHLVe9hqZLTrwbVq&q6c<3oapNJv*DDI5|4a^c%kZw-KZM%dUyl1*ogB<tQgB}O%Q5>n_0Rp=>y@Ta{`H59re2vfxb#!=^~X1G6R9-!!|&H9KDH
R}gL{ryuPus;V|%;+AJRs2WIo;im&iaKe)Ol;4S^VZJspDeN`mJEEPUU7&<aglCKRIE{f*3o=)HS=dO0c!u+`bx0TOrGe?Gs(1Eij#q4N0&?J8ZGYNxk
f*W!G@uBWDPKVaIGW`iUe51)RW4{b0Nzx{R3e)@^7+xFl`5}jjd05jVUOS6AJnNx2*<jU9X6Bv6BjN>Z!5H+O>PG@!{q@(`4<tjnoSM_`=P%v8d&YsjP
)rW6*mngInPQ`oAN&EE!5pX<Z?&Bv|odJk?C_53yip2F?Vrh?Wh|Q5D+&{kV`3c4PA^6XDK>XD@^&Q@H?e7;|e8u>9KfLF4`@ln;z%xz}H~xMxF1^!O`
dBtI;%-qSz1`Q1K#W)!*v{TBdq&#AL@wQb^}4piP;~r$YOi-pqMdo)(d){YiU^8_KYu@WMLF*E!h2Qe1aRX0Z?%Z`)t`y?#J1<qs%id4rJ(+GB$umR(b
1yZN@Jy5M=mRp@5+!B<jER;9UDFFG5QfWZrmFKp?#KO1)t;f9=afi$MORq@cD$Zvh6VK*@V#Q2a}*UXAxbYA$Mw~zY{V@2yvV<mAr?99CXU%(+!!&lQA
T;GxpzKE&Ux)9%D}$4;K$1NT~pqFigMuduX}DgIF7a>O%$~FBxB=C;|IJjv<7co|xBs_Ub)}*-amVtIxCgd^pAgk*6MK{eo1B%riOTy#scgEUW_zB3vt
EN4HO%VWMOlh5vW|;-+;lQweL})d6#M1~wH7*vfc){djvUEL_iG`}}-_4IyD{Fyd5VqI2GJPG{^d|JniypF{GoBQc+f7fqPqYo}=Bz@9u$5t&Pdq<^h;
rAF0JHss&V(XL`M62zV-q>A^|4%Ue~9}ARR<^CS!CTRBi<Jwc%3Nka~V52ZWQ(1c3!_4nGsn8VMi_dJRcs+cklHSY3fsAys;Z+e`nSY;HfN{=d@tZmJh
_LA-wul994K^57{1s?(I1pMxVKz@CUVIk+_7_Deu&V{RfcvQc)O(#vbg7SrekB7{B*$I03^MNl9A`jkGW#MJHPnS4!oOb@l1!Lwj_AZZl!~%+IYljnfV
ei=2KisN*Mc3oN)%U|p486|H+=#3LKPwoYOXW?J}Z<-{m6fR9{i9T)f{Rs?cY9b^EN97777i<dk6%1%zv2rZ|Ky${-(^OSMv9#?TFzV@F#V=B{@QrsNB
p`aMZb<C5y9S#ZiHw)%khI6#ac<Ek*@%tT@#cw*v~>0{|i34v~hb+CL5jo(f;Ut*o{Y)yX{x(9LU>YG?zmnL#Q%1c!|w4|~vL5npIJ89@K~`nwCL?(uX
R0;y~EBkpfgDtty#oz_F&3ytTqVOQj3aGD*!-6p?RCV-0NbxJXce`-^Kp#etgCz3GSTV3jFp9gE~+JGJ#J->f@04EtnrXfW;8S9y+?`_(%x!18@d}>c9
YYcGM9)+X)hxZ`$Jfe&xzC67L)jEJ8hOWn-xE0lnaz8yat3bk{8sLKl8SwBu__@Hwj_a)t=^w{PR^QnzvG+q)Ex4F*@+$iB^i4p^;HvtbT_4{QB00vGs
Rb+Yy1*s=Ezn`M0?ghg4VwC)r-(xeq6+@R+@IQt1j81=klJL{{SZ8Im;zi!`F?7<gFA#L7C8tUHb%e?(T{;RCeD#~V>t2jS<ptZYXCMI9no`eVuwBc{(
VZ}<_Ngwc<oQ0gt_{O=w`rJ7U$=Sf{NCXF@)fsMhts?LJ!{W<!d7fYHN3{4*oh02xI^Kp)g}l*tW1PCn4S%#XaJ_uD^gM&cHm1#iveXLCX`*srb=PorW
wSluk2C1M2lYu^b_$Yrgs}E_7M)s65a8aqS{ErS(;G$H#rN$Lt*W5ZA^~Y3f`xymo}*|9&5w07z}oqijedV)R@8y-Gml08ULrc4i0nZ-)a3z1C%Sg01s
`+hGdc7gAy5zl_XJcH7{`Ka8K>f6=r8wCxSu?0z1if(O;wJqU*59z#^YDUnN}H~SP8)s87q>mZ39?cImpfUj1WJ$^%bibpl1J|e1}!)DiixgF@#0FZJ{
clO0kkl6JmIJC%!#9%m`KnhfH|6Bf=mGb9QyE;|*;Q~44N*r@AiXZRCR`EPtBPW1aP%ZwOSjapM0<MGJ^3(uPaaw-aRT$jgfRhfT7N3FX8|4q(Aj(Viz
%X(yfB%6d-ELM~YUq9a2EbiNu>O9dE+}!tqKBFAe9xXI|N4V!4igz0j_?EfQx2l94%qdWu0w4@WP={fzg;veEd*z+r1k>}AtP?Bj)=|DiZ0Vx9dJ*05I
;VP=X7-rPGy}Rc1Y9Dcb6+Vpu7wI^Iy}E)<Y>QI=SsJ9Z?J?M=6fi*yCH2zmJ?9Bl)NI44rU1u`oV+eh-Y-$XFz$JiTXzl!|+fTKw@n3PMFBJI}w<V5|
FIa>3kWXG8$!jrs8-VaoIsow@lCdqU~5N4jW50`O`-Ao1VtS4kqOt(6}i=hliU!srQRADy6Pe<M;e)PYb&{Jqf0k$3v{8zs<3TM<(8!w>Ark<=O4?wb8
!sA=n|UM&U&mk)2@Dc8u*%2`<*D3LA}KW;hFV9;aYR0qL(+Za6u_00u?MBu-Cko{~QH4KNRUnViATpMRUp5fGJ_B_})a05ruGPD1C&|q^ZiN~J+(S7>V
t=+Xh;hg_ZztRR&gcNn|pWYJgB2np%r?uCE+wWa~`FtOEMk^*dF|5ORFDAiX+Q%?uKxUx=AoAJ#OUlqm$Ri)ez3yQ>Py|K|2$PDoBAADDVO*~_A=SC!k
iypN;bXeJixu7DC0h33oQ3dyYHw34`vDJ+1TyuE2}VVJxgp(cs|;y#GR*e#{SC=sL&GWR*Ll*vE7Ctxe%s$~#H+3Z+HF772OVPjh^JV`Lk|`iy6*l1{0
bCF0jK|F1yYklNrI~WK!6sTu>a<HQ6yhAGRX6XbrMRPQSIf&=!zRTiFRa`_ynU-)c^I6fr$L8epl`fn*bG+Uso%1tvjFq6?%>}?k!r29P8s0tN)f6DN=
Tonvhe$k&2P5=Qgz;@4Kc31zo07*Zr<1Fa7?p)ucRtAc0W)`BbaTY+t`1ia&RzuU{Rdz$pH_-@G1^?r)Uh{R<)`{)Q<&ydg5#Kq=l|9`X0W6z`XJP0}x
%;{C5ZdtPs#;?E~n?HR_PK9Gv{*LMKx0;u@0mVEufA_-Oe@!W~ozb;taxvq2dKjt;Q90<(}U#;JM94H<WA$-<;Qa1h**wXm;f)T-4=^r0ou3OJ(zbIt!
5tw!S{f4+Z)M4X(b4t4|A0bw;#Ux5){rv`?K7v2&#oGn8>+$INR(~^4y=WBw34CjOfu6}AoIgHa!oJNP%HoGR(9-u<NIdq(;%wLIhVfMIi>IyY_aU=G_
`BaC$-{Avk>Kg~OBitp6^m(tT}N_Yv_C&$T;GC}d#1O<PaN&<*CVev<x{>T*o5Txdo&4Bx!)wbDgv!kq1oPU^14<@B`?IRq5S>Q6&)0LdAPy*`tlQ~83
t->-u_(Mz8)Zl3D5t};_tTJeC>_I{kb=N!?pS^DDKZ+-oInd8;g7YfWXOogK_U~XxIJ=H13b>+24`p^@ii#zrV-p;Bo&>U3p3H$m<Qrz5nUF5Y87O_kL
+t;CVxG?{C-vBo>i-|NMwM7bN%R!tc?|^PCPy?nkObB6U4D`jq8!XZyPMhKb7Oq2Q|*ybp$Pzg=C9B~QU{w%v~t$rpVp2p7!y^tacoTdfIw`?)6jcUbD
MTyEGCU%&8EXJ6-$A3wpzr!d$3;g$BjyPKf?as9QuK?tah-tHV0b}hzYHQ(2Cd*66cw|c+v?b;Q(7uKhjBej9EcfWb>h=%MQmD`UK!I$$Diw15A_dC<x
cR%YVF+ZXSZT*<ymc^|1^VW}Xfr>hOjvoo4FJ8F>GqY50pM6ETifRvK*N;Hy%Mmb8)++ZOKi|hGqKdio`>(q~;ZR=n^SQ1oV4)+}?iaVdgNd3<5BF|gk
G93a__+7)PzjOqZ0L_K-`BmNC7B;KRQcYo4Tac`buowsV#xww|1*}1Ul$<y^@iC0{P^+f8wz+~?C*as#{PoXe*}~9>p}{?-WdD)pRXVQ1jzm)i5eHmo*
R4Ce7^s<3(5Y%0I7a1$?-;;zmSHTpHPhP7uZ;%u8(CkzR|v%LnjIQ{PZ^x_oceQsenJ<poUO<KNea~ugC3Sv6TDYUr5Rfj_w@)KbDQJzNek()~6hX3$g
A}-fzDhG3$U~kJ<(DpIwV6=btaQ@IDRSG;q3TE7$zjS6pZ};6nL!^TwMllh#`O_T)4vw<D46cXq|1MP_C_Jk}M<g3Msi@_;K^zvnrdRp(E;=odfFsQo9
qc=IoQ-n#u=`Fs;FelFYnonCx1Fdp6zNx++eaeqTB+&2f~ehEDim>^-?UydZ>&BC~Ud}P;e8pi$aV`IE|7!R*U@e)LgkA1n{NyeLqasT=tVq83okFc<R
MZoK7nSK_I+r?=)j0@Ap!r88lhzYnKek{BFPB3ypfc-~m=4<bglqE4g1GVqC$`YvfJ>TE)9d6Z{{YYVa`C1yMh-akyd1uS}(V@6_w(ZZg?dw<Fcvf|Nx
PU9kz`>^Ue!F=j8NS|;V!W;WcU^UMdZ%Ued3TWudS||PNj!Z2^#JVM&D-~XS5C;|Q1yI%19py)n&Ufg)?Ot;-)sGRiwzT!`+2)Xy<LwORg3!yxH64G4m
p2j8on6a8eFn|M%4XXk5yE!%DgYV6*osAka>Hw_~%A*7<Hz8yYBV9bfE42fX4cwdFOWBe*UI)1r&Tx#>30;li^d}pU8K5k@XV3{qeqT32JlVuRgCEt^M
nXi#ho5_c?v%5N}r1&-;?ocM|cYRs9SXIpB10XM$Jt5ioN4P9)yMs)z58SQWgg```C>K?jJoKKy-u6Vt#<++V&@g%?xy^ttQuAKK74GtgqX?VJ3E*@Kc
~|7ZwhX)E3(C1Ce__<%R<Me5Y*_lvyp1yZTjZ(mR^+<u1ToIke}Z@B1|2>77%^7)*xJ-JxJ1t}Pm8_zZVeG}^i<V2PD=kCgX!0|xO^3$tVVLG3GKD%!U
Q7K^ie{N3ePA?Br+*}|2{_2MknbA4>{DAVkOuxx@AM3OTU^XEO?%l_+=o{h*z1epUpCJ40BH#Ut&b}PvyVsk2cmIkvcN-DZ{ds=)`g(&~KTz^e`!4ny`
V*a<@|pF;dxAZLwc&jsmu~{ui&^BYP~{D8e%MaqmKnzDL10->eC~gLt>cN{Ld%b@=iq4o4&M)#_@>x&FlPDT4eh!F@)P=x_jg=O6Wk$iQ9f0hl7aKDx4
akhjQR5II^SdrGKFyq8oqvIf!iB-zld>dNpzEL^D~>kzhppXF;ai0BG-%cV#Cbd?@Q&HB)o7a1cm*X;UnRBUBJl#IT7!V@(t+kfCy1+__NyoYNK6b(2w
i??sWwh^kX;t=~+OV*yq6Acz3M7{`@*o8R^z>dwsqOfp4<t$9A0Goya#^^y3odcc%ZQi+=oq`JL%se9@0*JpT+i-i*<QYiI$MmN5Exbj|Nv|IHYExW?;
Tc~eFoz9I_MH)r(WBj%O$1!?r@Dz3EjVvRoBh+vJr-n7yCXN-4uj_deInfKMJ*hX3Z^L(6^jDgGD>EStCZA*lYZ*gzN>2?jH#%&xBZ-|>%kxbwBy*Ldk
F~>zrHlO9Rv2xsFv>$I8L2tyD`*X|9*izARFa6f0Gdy3vV?*D&U#JENahp*&-VYc0&hZf*rosHNX??@B?8n{@H>1AqHF_^M3bI|1cVDKWo^}g;z9a58H
C&qySJ}SrI9TTS_?D|qM0NHvyv^^9BEZA?^lH9-1FWt4Z+IvBsE*Sh`I(RSdcLMBjUn2@^^L1v-H?~R_e|{%U5{d+<9Pdy^YXPS5x?Kh9}oljjSA1xO`
2E1J2NxV+q1l~|9T!o+K(^4m($r+`DtUs=Yu9Jx3#pslctLc{&Aa^j85}vso)=xX?-V5Z!Y-58{~q&so<aa(0a?Nyt4B7AGdhD^-oNf+WnkgZ?TLQRxc
lMW4+ZZ9RBZzKYr^q;O@OketyT*0!{S}k~33^q<xZ&{h{H;E8kmvwfn_gOj{-$xAnW;$qB|BpL=J0^GK1C&X3nUuKple<^A^6*xbhaD<PBr@b?!X^L3s
I>*{BKD1QpNi^KnO-Id^baw-Og|KqWjZ<!$^r9Yor`6E)&=!pMZv*lYy1V_GdTN33j6%W+FN55bEo8f(;_(>Z+A8Pq7b+Bh*;Bx<jH`5oJ?tarrDc@9B
nv~}eepX}U4|?L#DfqaAKlp}AsNm<uD&GV0^V#bs`mTHrmMijMCocsh@CUD1zLTENF!=c7?|dXA3~sN!Pbb9B=k3n?iOWz7Pa5zurz_vR*S{1Hq(b1f{
O4=_bVx4^gpbSk?qI&&A_yP%@4L@N1Gs$FFy*_;boOR#w;pEs?z-UlO~Une7pi`DL@t4a4`|At&2cF#++M$81{P=tBw#!C9XRTr)z_t%eZF4bY4NuN!w
0UQ{u$7}H5i`WQLX`dh%h|8BStfq3d6^b5FhmJq$<PkiJ+-}GT%#x;o&<Xg?KA5JbcF+#u8Et4{wNW@>`4H;VVLr>=I-6NNSOSxQ@q-Qr{;8qyD<4cde
yzKS9*Gcz5S!`A87r)oT=yMpgRyCxqiKAQ8OG_E~_$8{$FW;d~<})jwDw#vQ1VK77YDv_}QFKK#b~hQhE{Kafs;utY_t+WYsvp+MB0w^UNCjtj>|fAKR
As?~7?vITGA^V{Fy1TgBYfUSQpHm3w^U~F$c{++_95WR0t=#8-fB)M->@%jg31A)0P2>XG;`wMAPaHqIk{{^$jSYv&Dd;2qA4JnY1hu{8BUDuT*%L*em
)O7}L*7D9QW%fRV3<(mqKU-8LiIG=GIRT(JEz(V%Uk0CIfm}$u{|Q)#vTOL&%<hygOHj~2?h96SCR)Y+i)H6!r}_vO$o&E3ONJ3Rko)kIollZ$Xw4{pW
%~yx#mw?S_;*yl61WhPXcP5vtyM#gv6*~5*$d%`nArSxcF@buNYVP)?E*Jqe!V4OOToegwz_$^LW!90?~!DsSRy9&Ucb**Fp<|Ym~{x6$m0<bI#4)~#|
Yu_f+zAC!1qr8McgFhdXGjG?<S61mBB9SBV@;5+s<d=E<*n2%3&wcRQrQ2su00W-<OxEv_feqc}`1UI(fk0WbFAhJ59?0Hb{RwKv`=;dcR+so#+{m;^2
Ruf`VQm0mG#r)XiN{W!@j(ul@*>b{RbzP%pwk6wu|~U4nZN2GqJ+-F}=O!gRTBf8SqM2tVBZx*vgj26eethX%0!QBYmX?D`HCBMCKF=0uP%B3jT}*evc
ilpscZxnDoFY(~GVl&yPm99NWKUvB0$_R)<6z|B_0td-Np(~v+tggY>DV?V?v&r(2HevHcEqGMz&DDKMd23~n*=o6|+*tjY`1y*sDWrV8|HnPf(p;hb*
P|6oJw91dMRm>p5O$i%0<;Tz|Mr|MDQ&#AdA7iIj<8hMMQt*@?qo+9SlMES!Px;;WDNECXzZ-p^(^vRJ=qX|2r~DW|#XcDLDPbe1{1`&T3?c-TurXAAC
x}W}+H{4-Y1v+TeBvz>jFg{(q?9^<7*uwQjv!LP21)rbN{W3us<*<1N%?J@6ocaapP;0Kjg#`54pEYdbHYYS`7u<A%{oPGYuHdJKgLS2gE}7o!AkitSc
*+Ki@do4mh!vMQr^|l1eOvMF6GB~DfY3Ij)UN({1h<7RVNc%N>IR*--Vb$;8Dn2jRRdW(q@v49?g&`zZ)~<U%yF{(}4MSP}JTqH(;g&MNRoJY>F8&=?)
8Q%8zkV?jeMl5)?P(cLS&VV{U|-5)?V*$IvN;HAdP=flm2d*eUO;MaU^Zu~U8<JjHDQL8k--Px)>16jx14*eOBLQ+^7c@_OLpaYaxU2Aw3s=LkGy!>1^
E%6ca{!;No2bL8YJW^@9NV!8HUwk`N5KL$uKC6ok@5)>ficOs;Cr2GE_A0;S4%8wyZY+_az94nF##dJt$gpd*xBjvY2QaooMh?JlpDL+L?aiwj9krEUo
<)<(yeq5uYC@?8M!b!1dX@mH$0Hyp+q?A{k>SU?YROk>?ij$21N(l;;@?)$No4=CCmJ+O#-vyTP+zW<E2@00-W3&|a>N2^|fG;`2rMN+jIKRN9{1`9A5
2Ae)yp$gUrno_aIEDbG{0K3{eke;$K}`8&pWnuSDM2AqevFx7Uqy&1K`~Q)44Pselu5D(XbM*&IPZUCi7T)vKgLaQZ>xh#$wUVt;1oBg6N3@pl;4e<@(
)hOz$rnYQ+|Y<;u1Choe~s0<;UnLHZ6qtp`fSy6h6gq4@OT3il6dh02TW%)(nd(hKiu#I3VMv1VvE!F@%bH8l4J(Q28l_ibaoN1eKr|DnABManBlDcr!
WfCnze9iDlw4f}-;KU{q{-mH!k(B`A!_PjOUyAuFS(1jSMLT|g>m$y}&e$WlGam*CK7i3CXH$4DynvpUI9K~niKl!`rH1f&uaO64b5Dz56Ap;Ur`sr(p
C#XXF*E<scIF`SA$c$w9D!BhDupo*)ZXE>FhfGWQmQRN@%e`Yz5w;Vtgu$w_5ZCo%_ehRAML@Yz91O-+3-KZ*WFf|5M2@0!1s47;BGN?*WSd|~)su(tt
S@RTJl^+AE*!9kA?Fg{SPmxs~AJXWu3$n_Op;g?nup|>~m7jvEJf7C+EC{&DkI_}ovleXbd)%OX7Ic;01+Vf}co|(KD89;%0an~JSv(5D%8wyd+{(<sg
}_16$v=#he{oHMSP2TU@?(@0bEgPnB`C@YnH6?KB1=YKR(==Gif!DYzhH-ju)7Vk;sM?mXC)}o%I}6+`R8}BZYNkPKLuNHnhZm&1O;39U1%%+n0n@O#b
_%(hFh@<k{dsjIgH}1pxY?8@sSr*m}4e&3J~CmyF7%q5)^UecS5ebm72mfQdAp>bK=Z_DPqNo5l^5iehiz8LzI0&U2%gN8{3S!@?+Q)KZp*xz^?olcf}
22O<HhQehj?g2eH4n3Bx;(S6;d$<E{inUimTfihn5Sz5>1SBkUE!p9py+DE7+l0$+K85=6D$)p!T|ir?JHUWg(b7v8Na9jl0wq-bTEK(ItKQ7Sc`=bkM
K!C?6@2#ftxf?x>>!t!Gj7Rz#~c%rg;F_1Ip2l2*d(fI_4g>Dfb7`|6V-q$1rsRYGhE)4;(1chSxF&4|~Q4%f45~->F7}Y2qLA_P;p#~5ZOHeeH-wns|
FUCS>EJ5*Degw$kAIu&j@dz*?i~U&fX$jvc(tOd35&wz$#yr41BeDd=Wcdx>MkA`%N1Q&4%3>^7#$*YC%JREmS^njAWQAY!{qcbNVOW+Rz$`yOW<m1Q+
S~D^;t?=Q5NMVkW3#wNRq>Dv@$wQnix<>{%@PEi<;U<WZi5;rLtR2XCqBy)VT;jOg5b0KHb6_yYmwH<^&=0K6$;TO2%*J&NvCaXva7&oxl?)wp(O}L%k
Kth`RBQ0^GB?o8>Z!7`^P4_TIht+Vvo)YVy+3a!GjwUOiK`;mfwZc@|I1F9a;Hv9=O}l*ypMqS75c6WH^Fq2?EygyU<!*idOtfe;Xzvz%g|_kjWgoS{i
t|Enue7cJ+ZfVRE#D&e;!Xb_0>YWUWqJe09v%?<M!4BLVY8C$YIsZn;vsLEFib5s>y*V4BH{(}uk7Gjz$cEQsVNm8t%{T1K^2i|Sq<0~n<dK2uXY%H$y
-FL09wnQIr9z^~CSn-n{tt}-4qT0&A&IivOI>$hB{Mb(97O`;??uUpeXd93#upqA2X$+Vx60o=X<KGpl;2w4>R#l`1%ydi0BRjA|6niHz_g(<dz2K1aH
)g>cXY<|3m(gA_<Q0(Ng<Vj?x+opI<>6|DNDZ%^oc3mBg!T1+&(lSifGM^6+O(0Qs-`4<!^dVpjcN>dz|A0&A4)qFIG8K9=P%a?Xoe7X)bJwNH+!2Isk
8iJ<(Os#(wtKi79P~qdU8q*HE6LJ0O%kurY3~NAsH@{rO-f1!c~j!^`Mh`3Tlw{Px)qZ;bC`3}igwgm(tP;K+=_xg0mG`hE4S#3>IPHvwh}?^UwT$CEh
~g9!hPi6<~C&A(8afVPBCQaNO1FCJ$Cj+ozd|?WrE8>NtH3<FIN!V=b))W1=Ys>%wYg4-2)cngO>&Uf=CXUPsLYi(uxd9A95T?BiP8iD&4LR$PA6W%ps
E)M)ahwuLN&o7C)wqvea?qJU>l(@Rx2=EVu=od`*8_0&vXMA4{ZjSd+yp-3YXBR2Zi9^+xQ|)ebv}K0yI>n;9iZE2AiTc7H($rAkoSmJQL(Bi1%(WhAK
y*D`}B#xmNOmu{{|p&3flH&Rm-Pam3vRHD^0KquzY)7k~g96;s5*zBMznaYT!z_s#RyNI5!SaKm1<5VI*r2LJ#q+N~AA7^g3I^o!H?;e`n5j*voe*B*M
cx5z0&X3=-p0JKcez4u5n!>UN(bU+jYt-_Tl<dhQqLz;=9hwZ4r6JEUk6nklzz`YBE*^e@sxd6fdW2|?1=I!7&rmRHZ&%sM0`4x^?c;i|RB$dOy}b4<@
wY8ShSFBenaG-y2%zWgKOV{eS0aaoV_{b=Z@eCqW7X>4uj;^W5Kxr;xGZH>aOtP_3;5%gP3FaM*}6dHXvV#;g})Baig3)@kE@EBHft_^-GyZ#VK*hWX(
EaTjHT@71xd{Bu635jx?lj^8JJR*i>Mr4f_~W(VLpFOC$1v=5Z?p19ReIQCB6p?felA~kX@ZFd~TLdr=8$PA`_>RwnYVIM7dS&{>hW+FiWRD?IP(iU_p
)QUA7#nC|D@jU)H3FU`tQ|Z_W--K?DUS$LOD+f@n$bWrpU*{B|PkIvF!&&u6zBip%D&?i;ogYGbgPW*)G`5Q6B1@>A@PPY(Uo<_@rQ^Cd$>(b_g(Hr<m
Le@WBPm#kTHa0dt@vh+^$D)vxO)PP@L4H!@bwWg11O52$%;P;D7T1hli68%!2vCqfMiWXz%kXn7w1v9YM6rH9ywz(aV4OO2HXi`_POkyuj#x}T7_>#RM
J=EfE$l2}g3!^GS9Xz|b2|^$c&mPTPpRt9_l0o@RW!tZoR359R(xy;b&)3}8CJ%GiR7|1s_Vi^Q#@D$?3Je&Bz20LBoYL0TPCxz3g_NifnBFBYw!j%^p
%))pllRF^aOu?e9K!qCQEJd%@8CLyP^Kv*7xGZJ+d*zM_X35VsR${X%R5x=#5(H;*)3639W*Uf%^waCJbk?tLe2gfW)xX)b<X6sSH({1Y~nrWN$_ZoS~
8(z?j|1N%x=-tHvHxOK6ff_eyK#Zv+Rg2mEW<C(WYBAkvRa}$<y*P<%Y}nO6_s3MCRmm<D7XiJ_9WgEX?Cpsr}RuZS-5Jat9c+v2;gQv6BFNn7W<43LW
6mR{!N&=B)FIRIW?=9-qKLKsH~w?Zk^z-lULW*tn(J;wCS%rKiX8Y-xi~K6S{uW*D~$jZV>n%HfY12^t_5e@TP_jOU|*L&>7Y6=Dk~NG}bLW1o@Rksi<
A>dXu#L!0NP_T`e=1zvMMLXFsrDiJ@TZGnoAy!Aj3nfrbOWc1yOOjHKpuPp?7dx*>~;z9u1_pKx{3)C^uc=7e~t_3iuJIjy;um!Z3dL9pY*~L}Ko?fCx
23r>k=t5AD5o+P(ZVwQVC5tyB1AqDt5RnUI1t7!^x*)~^)*(Fyu*-9qP%TIQfntLGa5;K?(gk9K!lRc;OJo59ZrriQZob0JA%<zo`((hEpE}y(1Vr8fy
+G!MG`&E-G1l5nzegfDDHdgUE0e{H?aM^1?gQ2B`$J#P{@NlHo5;q=PA<v-Dgg^24A0<s1Y2|P$vede1BPnnnX=2>InrC41D$g}K-fg60Jgd~Av7C>+#
4;W#~O<8{8i+K=lb{pwd;P3)oQm&>Vo~X{Jsh*M}JGbqY&Tg5t1ZOmWt!!COkyJ66WlWX^1REHB1QApI5Q&)@d5SMmRuLc3uH^G5uG}v9aiSo{x?Ae4a
~-Z#DbH-agI6NXmnsDnl+k(`I^xtF~MkDHeZcRjMvSqJt${`WCB86VA3rIln<AYeG=6KjyH7D?naKdwk|$&7pkYbtFFdif+&s5IGuDX^d`Ziv%@u3#PQ
=Ik3ik#NrF60D~XZk4Ctr9alh$gc~$jsgfrQ*K2?Les5)c$kuc?h@rD47d}<-1K)Fso+{rrmSi24Gp3L4EJGElft}vI_9-%Qh<*Hb-$LL_#S@2?h8!Mz
YA1L3jlZM1-oPQPdx~Sbg%SMkZU;Y`x3&tC*3oqZkOX8ScAr5L+i1X4v@5WU2J~|SiovZtrBAtEk5AP`<hJ%)Dsr>j$L))XEC_piKHawgblZI#>@{Ik$
*8VG5_FTE5ft)dvGp>hY{UuEiy#xVX>BE<Yb0`Hr!){<(iSrrqlORD0LgBsnW_^mHcWI5MD{S(CBGX-&;a!%Rg`9#gGFR1ENle5;3rVDa<Z<~AJNaCXl
Z!tfJE=F5$q4BNKKi~cSwVk8p`Z`6^r84$9Q(1Ae!n;se;Gb&r_|bFRj=aZFwgER0fLlGZUQ&pyzWqtAGb+4~9U<bB|{<^#%l#GyQ9bRHD>6d-exKee}
OdnKG}3q|eCW9)fnRNlzQ_E1b;50G&oh&fH_K)A(9e)bY3v%IEVsZ?RuuhN(?%(=1`U7JREe$OC-1fASZDUgy2l5TBEXQq(!|8SXpP2Z8FakY>s6x9GW
URAXv50~i`Bf?=9iGQ?p}gBb34KZ7pe*u1py$Bhx?X-UfoWa3-kGCgg~pYb{jqF>cQj_St*HhS}7Y?*^%Hm;2OvHiqI-Mf@HrqWIz>J?tI7~7K#zs4<A
m>i`C^ypUK&pR-V&{BOc*TMME8Msk?4X3=jp)SHOjV(~nkm|)3w&n-$>sZ~)Rr8BTubo%&Pd-A)Y1tsfr~l+5mK-zE$-8^Q*8AczxF(_6Ip(#a$?FWa>
X_fB_2rB#M7M-vD}F$Zh*t9E?MPm$v>0G?qIJuCp!Y2S_ISc~k7{dnA%|`;D$Po-=7fEcA61C8qa@^FYUPt}u-2?@P<D<M!bk{=-qS0aVfB)dDeG6V7P
Lm{DQ91=C%j}}YEJ)z&+9WO9oml2h<>Fy`X^a6fJ$i#x9V87XDqb=U+^6Z+HS3i@`qXd<CR&qo(Lh!J$|!*^@Loaf5QI4hMbW+AD^JNX`-IUY(fot4`C
)bX0_;J_Zb@06XxE98ul)N*;;nVWUVd5A-iuu4azLn9iko&_UZcr3%p0`p3U-cxw_TMlGe&!te~dDZ&ueGA5%fFiMTr)QCZ`?Z1oeS1t<kp_o$z&MEW{
XM(?ewTa1uH+;HD|o=gHHT)%AR#5JJ?4%23$({=kQ6N)+9ntlF6%9kk4VyJ47p(~urwyN8rTKud7P{Tc6R0*I8W@}H>&pR<g4Aq|5`q@(vXU!Sa^)vk!
qesn#e}YPY2DREwu<gx5omZ`%yeCjmIcSc2Q>O4M0i|v>JWF)RTCV_goUaE+L$_r%M61fRFI8wANa*EOc+&`RST^J;z1|=>;sae@;`0fGlMQXTicmS7p
W#RyxoqIrP7Q6ptP~<fjgOMM+rN9;Edf32;&TMAz+9Ivc#WDyu+O=ycg*J$r9O1sk^ZK0#GqzpJT}dE`e~r;x?x0Si+z1Sb*5k2IZ;2tMlbO-Knk)T7t
vhuBuNCDV{LA4<K`SKQ)$}8vUx!HaG;@D+}sEIo7CStySo8IE|QQpNk_gpMBAA~OY(8+KK}>_MW;SoGAYQLzp+!oeMHh_V6Vi@grMMy)1@rUCO$qP3nE
;fBRqbtzGP7@+|P?9I<s!!rq|S<V;<u7Kt6Dt&z9?B0-J}U^{8!RKqEF6Tc&k0+EY7nQPu@X!}-hGk&6OcI8<ucQ~c?%OM7{}V{5Tg2jW7X?aW0%P`{e
cSO4^boU`}B^sr-xWwcnFB<*2`J~9e7lGRXnfU-;K%Vu~*4?FRCX)sG$w|ZPZw1{<20V4{Sv(Ho0KZdvNz;I5=zV*CiEF`B0_Z|O4XaVqf*FG?r(FZ9$
=C0csp^4`iaf4z*oc&PrmKudlnP!0M1V0!H#RSla%IVnzZ+S~>SfirFE;cgz%>Lo|gRevqsNJKsGdFr<fGe{_ZKva*JT<x%Jd}b!r)b=>mkk~@H+Nabw
nG3%l*}y{s_BhPrr!N&W4qUv0*&yeIT<4zp|c1D)#f$qiUWd(0w-{9*jopD^z1aEu@#QiT5)#LIE8%$q>w#6L!}wC;Bh;C#+L<}BblM@<vVr=AfN2=xj
t69%tSN^Hu(eR(OmkZm8Ik0gt3+6Z0Vu?bErZtd0^~RHFB0jA1@nYU*0)8Ros|Q+zxi=;v+gsdhEocoY&oZy&-QSB!?Wkf50IQs8HSw&_!5W4kE=5P-%
b$9-*6Mn0p&*&Oj5n@6XgV=mVCjr|tkv20EI3_&AvKm;_*GAF#zayu|Jl&0_)9J*!UIQ3-^^Zoy>i6q(Lmxn(wx(qxiEf{L1gHjl++aD**tmQqdW%#T+
H8yWCsTm~WiTv<>9kDaeKY-4)O43!)vjvw?YuUlG@W28(^Dh>w$+TE%fhN$lhuz1x46vGxqsBMSt^LWXQNs?dYj{k=5#x}%Ojqi$nuQwL!IQ!!>^|a<3
f^AS2DIX`P^B%k9CK<oz&kU5A<TgBhe0^!*7T}!+46T@|l=$LbqPjE$dULFoD`S*-Rv;h0zC_czfKS(N4@8WgKXQcivDvDs^p0KLQUM$1GECBUZouW%j
-ZsZe(4wK;Ie?$fslTT`C{hHIrQQesB9e&#&`Ne8iyx{ni1Rq^>i?i(aEE1Rtm8~b((Yv$C!mkJAD+W@<{b@>oB(6Q37BS;^QTo6~W^*Ts~9!xOGEvfz
y@fQ?+2KhB}?hrV*m_F2y_e^PP5{=VI1q&wW^UAd2<CnCs|1jvC~HE-sQEl33e#y<Zdb%Ut%AxuHkc6_xYN)j87qHY#$?J{u;DyXFeZbR{0rOVqwV*xM
FK&?2dQfiBz>`gd>H7Dimcy_MI7ekR5M5}aG@^m)9{1>Ohww?m7tJZrQiv$g5jUHidS%AG|~w+j5zbdx&?05ec$cv^a1%a1u0#o)#7uaacAtmF#{T=7<
cpaHw>5<9(26u%y6JLpnl<QILT2ChiUdVFHqZXIF|cPRgGt09Am+){3tzcUj6HyZNeHD84Ux_l2~G15Y9vvgE=z#cF9j?Lm#Bl_()4h`zE+!d%>1SPOL
SN&8!@e)y)Hp*+nu6!&l+R`r2_o<0tQa^V;iO)6-RQq`@I=x~W(2J*{Z@KYyp5g=QSEdrt+hrS%nASQy0WLp3lkc_yY|s1ZV><l-OBTB775?PC@S(cM7
fm(odeNorxuQE7QuarW{Cvi4F9KMVo4<m*7arY9a&kG#7?Z!GU=9R6#_Y^tmCQGfqp#UsmO9pSJqx4n*=0YiGaAAz+31sWap(G)*q_t+qK1(QyY6$3nW
(1$e+KRW<Q<Y*rd)Mg03&u#Zz6hqUrx|<X_u)zx~~VuknIl013sC@Ecbf+DqK_6Bf%5-L_=L1wa3@1j+)#UA0=CO&$jN!x<13rMAo}Qcy+!E5<}Fy%jl
YCD-AJVpSNCGNu$0VlD|wq<gv%sRCg|(IOOh9TbjzwC>(V$9jm^}Y;;j7l)+)ZJLnPLIYD^V808qCGg%ghFG{BoQuR>Li`SN-fWECp>Z{dXkJxvx0{r?
eZKnacAPs)n`kcm54hP&tp!&Eh%RKIodqFDxI+zI=iR%caW8`K~>x~Jp$Npg-g93t~?Kq%gRH;Df+arw@L-u7ta%C_#g@<ehR2={WaapJsvr~JPITq%$
$*%eI!l)8ub5(gdSwqTujST1#Wu37pzU+9weBAyJrWbV=pbG0bU~mx|`~@$%<gCV}yxJ5X9w1d%>l4gvW3oV~EQJn;qi1+0amjk;f}R*nh?2?N4sLja7
bZ&=>kwe4xThmSnmHsQG`Gi0=-h2@3;?EHJ1TU3L0RV;!4)@yR5v0~Mg-A50Vy^V+#9jv$NIvj*U2A5Xx%S5&7dKK_gMZCCFhfn3=W-zi1Tj)wA}0|ap
mzOiy#_bp%A4BIdEL3TRFsaGJ_qBJRTp`v+~a}Z}CVQ7ez6-JIWJAQdg0+xVJ%%0H=!rp3*{dRijK7Sho=nZoEEv=y^v1@j8(yzkaWcOR0sAf4wA{G&q
)?zvmO*Qn%m`iK}Ki%O^hZ_W8Q55oo=!nuVvL*eVbQ;np3Kl$~bo{Z!npj(wh&I#7p+#S+L=RE?qoQrrDLbDP4Y<PGEj+qvms=7hUZqF)_7&nVD|ege6
xUn1q1{RHGhFOCS9e@8~Fj?AJ~jP@r~o*oL8V|3HkGYx#&)*tk#;3?ph)jeMh^_=6j*$5)5i`yvWVK+VIEqxFc7`Gdb=)3A@NtI%5GLr`<XbmL)UJg1M
u(cVq_|B(iOvxIjF2iJC^Ze9v2H28l=hyb714<*Hw(q5*0Yxg?VzZ@lGJvk#vUWyl?po0RDLn()mpwT|=X*ENm(1P_E{)4%bp`aLyS9f5-?*)6U|b{jd
KEQr<&F9npeGyFVfCyYBf18#a?192ay1c4vxv&Z>_0&`He5-u=lOhsaAm|_>uVYH5TgbIk1*??Y<vBCTv{N*q4nLQaWVwUIl~l1(NgwtZ*q$J7_Varf8
J$5>j2qhl&0Ul6&ldCw+)!S{sFs4rWIR%Omr=g>Cs-JCCRtfrJ%yaJ-r@=19E_qn_t~UFq8^xi+pIrzKRi9$7%YvXdz625sN||lXFaib}0;6PNUkyJO+
YD-vgc!Ujw*SbJmPdx}ECBtk+`9>VL1NEtBT$>HD;diOiG34aUJ*0a=R_xw!8$k);=0P0em3kq5_^)&|7aucvT}Igz`3m3$<rx2RG&hh}W%uyR#I)ml>
1O^RQUrQjmK9`I90n`6Z=y>6Fzuen*@((l(4u6o|2r3Bp8m$u+OZrGlw7AUG6E=`K5j9(Lg#yuZ1*jgIU0$$79vt-DX02A%;h?zB#kxzWb1a_y^`m(b_
3-*kz0SXSewA(h^>-$b{q!5agi%gdu4<kjZtYHFzaZ@OidB48I!?Iq#cSpFy)7cDAEW_~1=11$Zr_nV_{PLogHbYPfX9$r-XvPlU%4@gpFM5ZU#A_Mw-
;V)9992{gZC>!{@fnD9E!#_8wknP;P1ES&^YhlP-=K4@dH?*|(PjWH_!XSr0<}5ve9{@`vZA2bT5xj%4x)LQHLsAKtKy1q;;s#-9}h_lC7JH)IXie#<`
&?kUIX?GiGg5D?kfoYwz6TE#}|*QTdPUym*w$Wk@!pCm*nJ4{e<;0&ZEgMTvOkt4-Fqoq@FJSc8a6R#+ffe)VLwZO0X*FB8#lci*=XzBx_<Qf{gy<8jE
eHbv?Xiw4~w_o0KtnKf8b0FuJmtdH1agE6ck1Hq)gOgz&6&v|9bPWeurX>$v`%EnDi}o&tQeS~G*_q%IG-6SrWH6syjC4q9Fp%JOx9WQrY=C?H}CiMZ=
<m(}0R%8t0VwT2d*5;hJkt5|>xB{Rq*YUHLn^CNzVQlX*}!Ax&+rN#4la7<}zuTw<QL+kDZ+bfcgQXKMQfVef#*QHHo=Z$X$k#IWiGcrCWKx`=^N5rd8
V_UP!sH$;V<~u%P6xim$?$XRht{p_*b;OtIQ?|2kI?*##G(s-h9iCe(!sj&0<Hwo_fdzJS%8-#Btu84<$#i$&+JW|D?M2F;Q4CMy)Rx0o4SWBQhZjon?
=R}4iIAIhR{w^weGQ9YXUktG6+_P;fZBr<Jv@TXF`CZ!V@4yg29^p16z+wlWDR}Gx(q0MUaGJnN^-wZUFZyqsKZ(kD#NcevWCtBB4lj@KAHnC%iPRXa1
Hw6bl);d6LB?`)>Do0L<2N%Q&_t=x0(AyOWwo!Bygd7dPFaRW(4i#=29|%VM0Ql&3KE5UKA+`KqPj8)TUg_L2BG`E<TZW%JW2*GfOYJ_9%Xt22erhY$g
GIpS0r&Tpfk{mmyMFzE(cm?q#CqFH0;}laMH#)J2N5iJNBDxa@BLobQ!!l<C<THDkc}k3$GGX^%cQ=NF@0>})9z;~1leQ+2G1X6KiiE-|9Srs|BydWM#
P0T{CT2oyac%bX4HXTIo3@(h5XW)E-)+EF;67lv^R5na}=qnALn^Dp6>V5j2D`wZZAY^3d031s}#aAkzxq))oRr#e9NjW|Vjj9S2cM4jG5Z2ROvM3u#D
mAWGyp`85JbnSkqtRXnu8;>^AvxUi{Ba&TRB1?;xkdR|&E?66XJMRaLJf?quT)-dv1TXT?%%>JiDk}F<=Z{|xp9XDO$jrpiDK~oZZYB*ls#EnQs@^Q5s
F_3{qL-aFuq?A~na9}NYu0fGHiXC})mS(C;UnxO<M2#$|7e-pZ@?2*JzbVHW~g8H%%`pz(4hk=zLt#b-<6&F()Yd$(iZn|Ks0!}zmUFcE(^lr8>@#o;y
IvjXoGPy(0k5^lkx>OkgRjJiD06jX`(;QmEKa0um*Y-&ReG~M^K|fBer0mg<(oFL;Z7=rKgi0qfS)8KW46hwg}j;`>K>9Y=D-O8D(haHKzfhuRvi6{`Y
WIaajkF6|aj{&d9);7vE(&LG^V_q)|-&0F7H9&%y*=$`=|~dPZ-fd%C#FGCCLCNpHw}`3xeIj2J%&4cO89j#g6tv(%k$abo;xWYJP{+?=3@_nq;p8#;7
Gv%H7*9g^4rM3>Y3o;&46Il6A(lF+6Is~qli*?zMCZLjar!ct6je-FPkGP7c}3mnxJjsT(n=7w2;ZSKa1N<5R?MFV6F3tEO<Ieq2u3@`Bl1e9o=f4O}t
n$cY*OTqEoXw8Kpd-wYnT??Di`odv(L*6fla1`}!A5fy^6tDLdW9^i~)di^3W()Dk;p!@FENPf6T^07l0KznIsuYP9mW)*SIPCg<o}@Sc_L0r^eU7A#R
3`g%RV|*h>?v{@TnFg$(xkQIb=uiAHOK1Gq`NWri7bn=zS$Y<M9*3hvP^bk5mP8!)*dYtqIvn}@6fY*-<{9nfxN1_u%6(-#nx+~4tudi+}ZtW(~8}+&z
At*rc^6%;^%8g$Zxi6Ywvld6t^!}R1O<`X`Xd7d*fil@_Ei-Sl?Lr3}k@!);8>pel{{NE%FVWN6_ZF;iVQEX)1>ii>7JaGo)>QX6jXP>V62lsEkJwW#b
hVGH2BwDdd(mLRPyFDJ9>s5pkoI=LWasH8UC@Dl?kLQ|_;Qx#l-6IcOkQ7kO*cf!uPtUR+4*w@GMkc*{VcOIIDF%U_3q$f}J-B-onMLIXsfE&$1R%xpu
sgnq+7RI&C58g1D@Hjzo_0=firv=E;o1p70epvpwbiu>1FG}S;vZyV-;N`cNT`;5R@(%smr(sR{7BAo8ym<m-YW`P=b-Fzae0no_3Z-3ks&km?ExBr*u
+k-F(p6A|=&-z2_ylhV~k)?FLXA7_|bm@0i;C{I#R|1_EPI9Ni;C`)3I?$lrobuB!TuQ7hqpfWBu}0GS-THut@^EA|TXm}*mfg~)y3w=iUmaV;Uo-Be$
hgw8)p5~L@qT@I+jjjDgac_J_olXO)5G~@5lx7$=0{J2*m-X&=$k`OQ$h1}+phbeReFwg>50x8ThQdsYU?sWvH8*Uus=pbwckoX6D>c9teKEYS+IrD^|
SypHyFPcd3^RY@bcn)t=IzOMam8mkmzwUBQ$r-_D;hJ6n%y-$Gu2%+n;NR!mX`U^dwc&9ysQ=Y-@jWpP#(UOVc8W$=dk3QA+S(Y%!VP_C{#N=m&K#+Za
w)23;-=SbH@dBaqc;IKy1`-qK^&xz|vaGSkiDi7x%cmL6wN*@WI1YjL14-Muq3K*huW2(}4&(txfR(H#{M*{tpwpx@Bod9U^xSXN}|L}dK3LYAz~S%Dd
H%4eeIyxZ~2k{-`*Y;EFPH3L@F=+_#(Ko(9k6Uh1V{3XJ*IT#3$(}x4g6S%xyG(=fH?ysq0Cc3iEv{cS=`L2k+$Oo)lj@h`~h`%U30m;<(X4_xgrv&;c
eL`J^<C2Ox1N>fP58A6&vj#-h{>A_;oA#izx|d<Z5RJt{bUjFm1Fg@q2dUNV|B{cm>C6YabfWEUo516`)M}^NvnS`g%k5`z2YGBZFp-Kh%`W!80~QXx$
z;mi`vLIO$C|>ep7*0%erapPAg_$WWKB!{+A7a+BvXM8HCrk%4x4h>bFrBE<#D8Epc5LZSj>RWXoLURmK2iHWFsG@cDG{~ht;*t*oeiGx6@-Rjn%L^%G
TVS0v5rT)Z>VN!*|^bR=_wz;BCO<Jnqo^6zN}F=6pU2ONGdoJ1J6f&~><F0A~hNE>%860Fl*2i7YZW^Uk@^fVL}PD&0RbIc1SZRV@akU~+7SyVoqm)Am
jgI;qpMb`#<js-*Qd6eypfo5&(s*H%x{M}x?17vnW5fV4l~lOK7hDEGmhpH9836mu<wn6xP?U_<Y@L#LKsqaUvE{t{hQ7S9dFZk>l#z1}^Gd%fz01CW@
ewnNC;HHog&DL#cRZBKKi9*_6N<fe+39t<<RwimZ7l_i;&&^%&7izz}oJvE#8SIa)uOEbx)<Ys=l?=O=d_{;YaT2iq27)<j58n8XwW2t<GWzzsX_e-fn
j|o3uH<t|Qinq-#-U3_>I2p~<$7j$a6bHEJjZf_bfcl-2Nc6bz#VgMJeW}{mI`0zvDH_FO9ub)t8!1;eeeA{UDU9YWecbd3Jil8jjp0+?ki*?f&AyO1V
j3b>XJ7CsGJ-MOmsZ;x-W`q59qMo<TMQQ(p{%Jjawk7V=mkfIT7;&r66zrADGTB@#X2sm8yTSq*{uzS3Qj{rK<B&^gkZ5=XoToFV4`>aWDJKMw*>dP4y
IC91_*dubL~iouIGJE;YJamF>PZ4MF+SPE?ur61I?{?Zu%JsZ9l6$7WMm%gzC-W7UI*^)H{4t$jJZ&gAUDgZlMwTTO**KdcJ?3&jRdhm+Dj2&=59OcWC
(bc5WI=9W2du<97CqZZ!RF;d*A#hY|sqn~xlI#~fQS&7n@D(IxPUO=gW3fK!OkqHZL)enrwzN{p28x439qmTkF4NuVx=86Et$43RcMX++nWk47jbY7Gv
U>syH4+Na<L3v-apJGxlKT5tQkNt7I}Hb9@<^q9xkw{*R}xLu<Wszpygh8YAK8n6#{AECOL9@Z9anEg~DGuNLr`3{RRVz7^{4d1+#MkwP)Dz^n%r2(>@
i)mVekm=hMx0DixDn-r``Aneu-F3~tt@-Zf;&!MIx?4Y`)8InNq468&09lApx-F)a0V@6wk-xy_h`xP3qm*IsY-z-H`eX}_mX14)iU9KZ*(tPblC3-30
jO*DqBXtd134{z4(&6`@NiSxo&HANTEgPR$XvKgR~)&xj}&f?UCMkwDdTbli!zoku)2V{<%=Vq(X5zjX%<raio9g%O?uJ$rvjss3tHY>2S(@&|3BBq+c
r`(Krt<uL7Zq8{nUc%K-#!}zvjji%Ko@kh;;<*#IV-KROa%4w!3dqr>=`z_an9G2Q}LQPA|)GD?=0zEz>^XQ&nqC^+^?Q;H85E*P54x>~`%lH``FBpXz
F(tbha0uOE)wb>WskFb)XOleFhb0C&7MfkmEr7}^ynVzT%+my{^g<lpgt{Iz2wWPtM+_P;(pH_j{;t!J6v;WKiPglEi9;oTnqadJ%@WP~>43s;bksqsT
VLtN(Crg5l8VE<{p2B<GTSJD)(b21L?r~?n8+X<G<I2(HYT@`U6d<4N78u@w6gh(IPNarzg1IH8(0)S&Ja{f5gBAMKEO~>iv8UY>Q>=Sz5I*V^tHxFd{
A3PBj9(Nvyp<{+*rM#%nU(dg3nyT}Frm0?ePV)*Lpw7wy#mkfmgj4p_Q4Ka#I<(Vu2V1jMze10aXz7anh#td-m^RHa@rb<JT?3}Zu0q!-)YdG-Mmjqrq
yoe3w#w55JPQ!8VFsL)L}jtFVbh(jx`#wK*4Gs3(PV;r&UZ$9J<)ri&)uoasU5z&QmC-=DEw@PE9{3>ECw_(ovuQ_k0m1!)9I}PCoHyH@pLToVx6t|w8
aS6)1;r|%Y;EXv?*1RL#nmq<jy;cJtix&UzVH+Ixv0vF65k_ODt!2Ly?Shu{tIztE&m(;(kLpEhr#R<?|E%_y7JME4@8l
""",
}


# ------------------------------------------------------------------ all tilings by contiguous GHZ blocks

def ghz_window(cuts, k):
    """A_W for a window; bit i of cuts = a block boundary before site i (i = 0..k)."""
    v, start, whole = 1, 0, cuts & 1
    for i in range(1, k + 1):
        cut = cuts >> i & 1
        if cut or i == k:
            m = i - start
            if whole and cut:
                v *= 1 if m == 1 else 2 ** (m - 1) + (m % 2 == 0)
            elif m % 2:
                return 0
            start, whole = i, 1
    return v


def ghz_tilings_bounded(k, twice_bound, rounds=400):
    """True if a potential h exists with 2 w(c) - twice_bound + h(head) <= h(tail) on every edge.
    Then no tiling by GHZ blocks, of any sizes and any period, has average above twice_bound/2."""
    n = 1 << k
    w = [2 * ghz_window(c, k) - twice_bound for c in range(2 * n)]
    h = [0] * n
    for _ in range(rounds):
        new = [max(h[s], w[s] + h[s >> 1], w[s | n] + h[(s | n) >> 1]) for s in range(n)]
        if new == h:
            return True
        h = new
    return False


# ------------------------------------------------------------------ driver

RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append(bool(ok))
    print("[%s] %s%s" % ("PASS" if ok else "FAIL", name, " : " + detail if detail else ""), flush=True)


def reject(name, f):
    """Negative control: f() must return False or raise ValueError."""
    try:
        bad = f()
    except ValueError as e:
        check("rejected: " + name, True, str(e))
        return
    check("rejected: " + name, not (bad[0] if isinstance(bad, tuple) else bad), str(bad[1]) if isinstance(bad, tuple) else "")


def bell(k):
    return F(3 ** (k // 2), 2)


def load(k):
    return json.loads(zlib.decompress(base64.b85decode("".join(CERTS[k].split()))))


def main():
    KS = sorted(k for k in CERTS if k != "4m")
    rng = random.Random(81)
    print("== T1. Explicit states (lower bounds)")
    for k in range(2, 17, 2):
        v = average(["XX", "ZZ"], k)
        check("T1 Bell pairs, k=%d" % k, v == bell(k), "average %s" % v)
    v = average(ghz_blocks([2, 2, 10, 2]), 16)
    check("T1 k=16, blocks Bell Bell GHZ10 Bell", v == F(6939, 2) > bell(16), "%s > %s" % (v, bell(16)))
    reject("claim that GHZ16 blocks beat Bell pairs at k=16", lambda: average(ghz_blocks([16]), 16) > bell(16))
    reject("block with anticommuting generators", lambda: average(["XX", "ZI"], 2) > 0)

    print("\n== T2. Steps of the proof, by brute force in exact arithmetic")
    anti = sym = True
    st = BlockState(4, rng)
    words = ["".join(w) for w in itertools.product("IXYZ", repeat=4)]
    for _ in range(3000):
        P, Q = rng.choice(words), rng.choice(words)
        ph, R = multiply(P, Q)
        ph2, R2 = multiply(Q, P)
        if ph % 2:
            anti &= (ph + ph2) % 4 == 0 and R == R2 and (ph - ph2) % 4 == 2
        else:
            a, b = multiply(P, R), multiply(Q, R)
            sym &= a == (ph, Q) and b == (ph, P)
    check("T2 PQ + QP = 0 or PQ = sR, PR = sQ, QR = sP", anti and sym, "3000 random pairs")
    for k, n in ((2, 8), (4, 10)):
        C = Certificate(load(k))
        ok, a = ring_identity(C, bell(k), n, rng)
        check("T2 k=%d: <Z,G> = N B_k - sum_W A_W on an entangled state, ring N=%d" % (k, n), ok, "sum_W A_W = %.6f" % a)
    C = Certificate(load("4m"))
    ok, a = ring_identity(C, bell(4), 10, rng)
    check("T2 k=4 with a mirror pair: the same identity, ring N=10", ok, "sum_W A_W = %.6f" % a)
    C = Certificate(load(2))
    reject("the same identity shifted by 1/1000", lambda: ring_identity(C, bell(2), 8, rng, F(1, 1000))[0])
    for k in (2, 4):
        check("T2 k=%d: block formula K_S against direct sums over letters" % k, block_formula(Certificate(load(k)), rng))
    for name, C in (("k=4 with the mirror pair {0,1,2,4}, {0,2,3,4}", Certificate(load("4m"))), ("k=8", Certificate(load(8)))):
        check("T2 %s: momentum polynomials against direct sums" % name,
              momentum_formula(C, [F(0), F(1, 3), F(2, 5), F(7, 9), F(1)]))
    C = Certificate(load("4m"))
    check("T2 the mirror-pair example: block formula and certificate", block_formula(C, rng, 15) and C.check(bell(4))[0])
    check("T2 positivity test on small matrices",
          psd([[2, 2], [2, 2]]) and psd([[0, 0], [0, 1]]) and not psd([[0, 1], [1, 5]]) and not psd([[1, 2], [2, 3]]))
    agree = hits = 0
    for _ in range(400):
        n, r = rng.randint(1, 6), rng.randint(1, 7)
        g = [[rng.randint(-9, 9) for _ in range(r)] for _ in range(n)]
        m = [[sum(x * y for x, y in zip(u, v)) * 1000 - (i == j) * rng.choice((0, 0, 1, 30000)) for j, v in enumerate(g)]
             for i, u in enumerate(g)]
        fast = psd_fast(m)
        hits += fast
        agree += not fast or psd(m)
    check("T2 the fast positivity test never accepts a matrix that exact elimination rejects", agree == 400 and hits > 50,
          "400 random matrices, %d accepted" % hits)
    near = 10 ** 12
    check("T2 fast test accepts a matrix with smallest eigenvalue 10^-12 of the largest", psd_fast([[near, near - 1], [near - 1, near]]))
    reject("fast test on the same matrix made slightly indefinite", lambda: psd_fast([[near, near + 1], [near + 1, near]]))
    check("T2 interval test accepts (c-1/3)^2 + 10^-6", psd_on_unit_interval([[[1000009, -6000000, 9000000]]])[0])
    reject("(c-1/3)^2 - 10^-6 on [0,1]", lambda: psd_on_unit_interval([[[999991, -6000000, 9000000]]])[0])

    print("\n== T3. Certificates: E_k <= B_k")
    proved = []
    for k in KS:
        C = Certificate(load(k))
        ok, info = C.check(bell(k))
        check("T3 k=%d: E_k <= %s" % (k, bell(k)), ok and C.k == k, info + ", " + (
            "%d extra supports" % (len(C.sup) - 1) if len(C.sup) > 9 else
            "extra supports " + (" ".join("{" + ",".join(map(str, bits(U))) + "}" for U in C.sup[1:]) or "none")))
        if ok:
            proved.append(k)
    print("\n== T4. Negative controls for the certificates")
    for k in KS:
        C = Certificate(load(k))
        reject("k=%d with bound B_k - 10^-9" % k, lambda: C.check(bell(k) - F(1, 10 ** 9)))
        d = load(k)
        # A same-window parameter enters the (window, window) entry of the momentum-0 matrix with a positive
        # weight, and that matrix is tight. So lowering the parameter must break the certificate.
        fixed = {i for i, _ in d["odd_exact"]}
        i = next(i for i, q in enumerate(C.odd_keys) if q[0] == q[1] == 0 and q[2] | q[3] == C.sup[0] and i not in fixed)
        d["odd"][i] -= 1
        reject("k=%d with one same-window parameter lowered by one unit" % k, lambda: Certificate(d).check(bell(k)))
        d2 = load(k)
        if len(d2["even"]) > 1 + len(d2["family"]):
            i = next(i for i, (q, v) in enumerate(d2["even"]) if q[0] or q[1] or q[3])
            d2["even"][i][1] = str(F(d2["even"][i][1]) + F(1, 1000))
            reject("k=%d with one coupled entry changed" % k, lambda: Certificate(d2).check(bell(k)))
    # Raising a parameter keeps the zero-momentum matrix positive, so the other tests must find the error.
    C = Certificate(load(6))
    for shift, word in ((0, "block"), (1, "momentum")):
        i = next(i for i, q in enumerate(C.odd_keys)
                 if pc(q[0]) == pc(q[1]) == shift and (q[0] | q[2] | q[3]).bit_length() in (6, 7) and pc(q[2] | q[3]) == 6 - shift)
        d = load(6)
        d["odd"][i] += 4 * 2 ** d["m"]
        bad = Certificate(d)
        bad.bound = bell(6)
        check("k=6 with a raised parameter still passes the zero-momentum test", bad.check_zero_momentum())
        reject("the same certificate, by the %s test alone" % word, bad.check_blocks if shift == 0 else bad.check_momentum)
    d = load("4m")
    d["family"] = d["family"][:-1]
    reject("k=4 certificate with one half of a mirror pair", lambda: Certificate(d).check(bell(4)))
    d = load(12)
    d["family"] = d["family"][:-1]
    reject("k=12 certificate with an extra row removed", lambda: Certificate(d).check(bell(12)))
    d = load(12)
    d["odd"] = [0] * len(d["odd"])
    reject("k=12 certificate with all free parameters zero", lambda: Certificate(d).check(bell(12)))

    print("\n== T5. All tilings by contiguous GHZ blocks, any sizes and any period")
    for k in (10, 12, 14):
        check("T5 k=%d: no tiling is above Bell pairs" % k, ghz_tilings_bounded(k, 3 ** (k // 2)))
    reject("the same statement for k=10 with a smaller bound", lambda: ghz_tilings_bounded(10, 3 ** 5 - 1, 60))

    print("\n== Summary")
    check("E_k = B_k for every even k <= %d" % max(proved), proved == list(range(2, max(proved) + 1, 2)))
    first = max(proved) + 2
    check("k_* = 16: no smaller even k, and E_16 >= 6939/2 > B_16", first == 16 and average(ghz_blocks([2, 2, 10, 2]), 16) > bell(16))
    print("%d checks, %d failed" % (len(RESULTS), RESULTS.count(False)))
    return 0 if all(RESULTS) else 1


if __name__ == "__main__":
    sys.exit(main())
