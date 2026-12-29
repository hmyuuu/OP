#!/usr/bin/env python3
"""Verifier for OP-0084: fewest Pauli expectation values that identify every
pure state of four qubits.  Python 3 standard library only.

  python3 -I -B verify_proposal.py
      checks every stated bound and example, and the negative controls
  python3 -I -B verify_proposal.py --candidate FILE [--certificate CERT]
      FILE holds four-letter Pauli strings separated by white space.
      Exact test of the necessary condition; if it fails, prints two stabilizer
      states with identical data.  With CERT (format: sources.md, Section 5)
      the set is also proved to identify every pure state.
      Exit code: 0 proved, 1 rejected, 2 undecided (no certificate given).

An n-qubit Pauli string is stored as the integer (x << n) | z, qubit 1 first.
"""
import argparse, base64, itertools, math, os, random, sys, zlib
from fractions import Fraction

S88 = """
IIII IIXZ IIYY IIZI IXXI IXXZ IXYI IXYX IXZY IYII IYIX IYXX IYXZ IZIX IZIZ IZXI
IZXX IZXZ IZYI IZYY IZYZ IZZI XIII XIIY XIIZ XIXY XIYZ XIZY XXII XXIX XXIZ XXXX
XXYY XXZX XXZZ XYYI XYZI XYZZ XZXY XZYX YIIY YIXY YIYX YIYZ YIZI YIZZ YXII YXIX
YXXI YXXX YXYI YXYY YXYZ YXZI YXZX YXZZ YYII YYIY YYIZ YZIY YZXI YZXY YZXZ YZYX
YZYZ ZIXY ZIYI ZIZI ZIZZ ZXII ZXXI ZXXX ZXYI ZXYZ ZXZI ZXZX ZYII ZYIY ZYIZ ZYYZ
ZYZY ZZXI ZZXY ZZXZ ZZYI ZZYX ZZYZ ZZZY
""".split()
EXTRA11 = "IIYX IZYX XIIX XYXI XYXZ XZYY YYXI YZXX ZIXX ZYXZ ZZZX".split()
# Ma et al., Phys. Rev. A 93, 032140 (2016), Eq. (6)
MA31 = """IIX IIY IIZ IXI IXX IXY IYI IYX IYY IZI XIZ XXX XXY XYX XYY XZX XZY YXX
YXY YXZ YYX YYY YYZ YZI ZII ZXZ ZYZ ZZX ZZY ZZZ III""".split()


FAILS = 0


def check(name, ok, info=""):
    global FAILS
    FAILS += not ok
    print(("PASS  " if ok else "FAIL  ") + name + (": " + info if info else ""), flush=True)
    return ok


# ---------------------------------------------------------------- Pauli algebra
def parse(s):
    x = z = 0
    for c in s:
        x = 2 * x + (c in "XY")
        z = 2 * z + (c in "ZY")
    return (x << len(s)) | z


def label(p, n):
    x, z = p >> n, p & ((1 << n) - 1)
    return "".join("IZXY"[2 * (x >> b & 1) + (z >> b & 1)] for b in reversed(range(n)))


def anti(p, q, n):
    m = (1 << n) - 1
    return (bin((p >> n) & q & m).count("1") + bin((q >> n) & p & m).count("1")) & 1


def column(p, n):
    """Row index and value of the single nonzero entry in each column."""
    x, z = p >> n, p & ((1 << n) - 1)
    ph = 1j ** bin(x & z).count("1")
    ph = complex(round(ph.real), round(ph.imag))
    return [(b ^ x, ph * (-1) ** bin(b & z).count("1")) for b in range(1 << n)]


def product_sign(p, q, n, cols):
    """s with P_p P_q = s P_{p+q} for commuting strings (checked on column 0)."""
    r1, v1 = cols[q][0]
    r2, v2 = cols[p][r1]
    r3, v3 = cols[p ^ q][0]
    assert r2 == r3
    s = v1 * v2 / v3
    assert s in (1, -1)
    return int(s.real)


def lagrangians(n):
    """All maximal commuting groups, as lists of 2^n strings (0 = identity)."""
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


def rank2(vs):
    basis = []
    for v in vs:
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
    return len(basis)


def missed_group(S, lags, n):
    """A commuting group L whose measured part does not generate L, or None."""
    for L in lags:
        if rank2([p for p in L if p in S]) < n:
            return L
    return None


# ------------------------------------------------ explicit ambiguous state pair
def ambiguous_pair(S, L, n):
    """Two orthogonal stabilizer states with equal data on S (exact arithmetic).

    Returns (hyperplane complement, rho_plus, rho_minus, ok)."""
    d = 1 << n
    cols = {p: column(p, n) for p in range(d * d)}
    gens = []
    for p in L:                                   # basis of L
        if rank2(gens + [p]) > len(gens):
            gens.append(p)
    group = {0: (0, 1)}                           # string -> (coordinates, sign)
    for i, g in enumerate(gens):
        for p, (c, s) in list(group.items()):
            group[p ^ g] = (c | 1 << i, s * (product_sign(p, g, n, cols) if p else 1))
    for h in range(1, d):                         # linear functional zero on S and L
        f = {p: bin(c & h).count("1") & 1 for p, (c, _) in group.items()}
        if not any(f[p] for p in L if p in S):
            break
    else:
        return None
    states = []
    for flip in (0, 1):
        M = [[0] * d for _ in range(d)]
        for p, (c, s) in group.items():
            sg = -s if flip and f[p] else s
            for b, (r, v) in enumerate(cols[p]):
                M[r][b] += sg * v
        states.append(M)                          # d * rho
    ok = all(sum(M[i][i] for i in range(d)) == d for M in states)
    for M in states:                              # rho^2 = rho, i.e. M^2 = d M
        for i in range(d):
            for j in range(d):
                ok &= sum(M[i][k] * M[k][j] for k in range(d)) == d * M[i][j]
    data = [[sum(M[b][r] * v for b, (r, v) in enumerate(cols[p])) for p in sorted(S)] for M in states]
    ok &= data[0] == data[1] and states[0] != states[1]
    return [p for p in L if f[p]], states[0], states[1], ok


# ------------------------------------------- exact sum-of-squares certificate
def read_certificate(path):
    with open(path, "rb") as fh:
        raw = zlib.decompress(base64.b85decode(fh.read().strip()))
    vals, u, sh = [], 0, 0
    for byte in raw:
        u |= (byte & 127) << sh
        if byte & 128:
            sh += 7
        else:
            vals.append(u >> 1 if not u & 1 else -(u >> 1) - 1)
            u = sh = 0
    return vals


def positive_definite(M, delta=2, bits=14):
    """Proof that the symmetric integer matrix M is positive definite.

    Finds integer G with |2^(2 bits) (M - delta I) - G G^T| below delta 2^(2 bits)
    in the maximum row sum.  Floats only guess G; the test is in integers."""
    k = len(M)
    F = []
    for i in range(k):
        row = []
        for j in range(i):
            row.append((M[i][j] - sum(map(float.__mul__, row, F[j]))) / F[j][j])
        t = M[i][i] - delta - sum(v * v for v in row)
        if t <= 0:
            return False
        F.append(row + [math.sqrt(t)])
    G = [[round(v * (1 << bits)) for v in row] for row in F]
    err = [0] * k
    for i in range(k):
        for j in range(i + 1):
            e = abs(((M[i][j] - (delta if i == j else 0)) << (2 * bits)) - sum(map(int.__mul__, G[i], G[j])))
            err[i] += e
            if j < i:
                err[j] += e
    return max(err) < delta << (2 * bits)


def verify_certificate(S, vals, n=4, trials=2):
    """Exact proof that no nonzero rank-two operator lies in span(T), T = omitted.

    Shows N(a) = 8|a|^2 sum w_p a_p^2 - sum w_p a_p tr(H^3 P_p)/16 is a positive
    definite Gram form in the products a_p a_q.  See sources.md, Section 4."""
    size = 1 << (2 * n)
    T = [p for p in range(1, size) if p not in S]
    pos = {p: i for i, p in enumerate(T)}
    cols = [column(p, n) for p in range(size)]
    it = iter(vals)
    try:
        w = [next(it) for _ in T]
        idx, cnt, sgn, blocks = {}, {}, {}, {}
        for i, p in enumerate(T):
            for q in T[i + 1:]:
                g = p ^ q
                idx[p, q] = cnt.get(g, 0)
                cnt[g] = idx[p, q] + 1
                sgn[p, q] = 0 if anti(p, q, n) else product_sign(p, q, n, cols)
        for g, k in cnt.items():
            blocks[g] = [[0] * k for _ in range(k)]
        B0 = [[0] * len(T) for _ in T]
        for i, p in enumerate(T):
            B0[i][i] = 7 * w[i]
            for j in range(i + 1, len(T)):
                q = T[j]
                v = next(it)
                B0[i][j] = B0[j][i] = v
                k = idx[p, q]
                blocks[p ^ q][k][k] = (5 if sgn[p, q] else 7) * (w[i] + w[j]) - 2 * v
        for i, a in enumerate(T):
            for j in range(i + 1, len(T)):
                b = T[j]
                for c in T[j + 1:]:
                    e = a ^ b ^ c
                    if e <= c or e not in pos:
                        continue
                    pairs = (((a, b), (c, e)), ((a, c), (b, e)), ((a, e), (b, c)))
                    tot = -sum(sgn[x] * sgn[y] for x, y in pairs) * (w[i] + w[j] + w[pos[c]] + w[pos[e]])
                    v1, v2 = next(it), next(it)
                    for (x, y), v in zip(pairs, (v1, v2, tot - v1 - v2)):
                        M = blocks[x[0] ^ x[1]]
                        M[idx[x]][idx[y]] = M[idx[y]][idx[x]] = v
    except StopIteration:
        return False, "too short"
    if next(it, None) is not None:
        return False, "too long"
    # independent test of the identity at random integer points
    rng, d = random.Random(84), 1 << n
    for _ in range(trials):
        a = [rng.randint(-3, 3) for _ in T]
        H = [[0] * d for _ in range(d)]
        for v, p in zip(a, T):
            for b, (r, e) in enumerate(cols[p]):
                H[r][b] += v * e
        mul = lambda X, Y: [[sum(X[i][k] * Y[k][j] for k in range(d)) for j in range(d)] for i in range(d)]
        H3 = mul(mul(H, H), H)
        c = [sum(H3[b][r] * e for b, (r, e) in enumerate(cols[p])) for p in T]
        direct = 8 * sum(v * v for v in a) * sum(x * v * v for x, v in zip(w, a)) \
            - Fraction(int(sum(x * v * y.real for x, v, y in zip(w, a, c))), d)
        gram = sum(B0[i][j] * a[i] ** 2 * a[j] ** 2 for i in range(len(T)) for j in range(len(T)))
        zs = {g: [0] * k for g, k in cnt.items()}
        for (p, q), k in idx.items():
            zs[p ^ q][k] = a[pos[p]] * a[pos[q]]
        for g, M in blocks.items():
            z = zs[g]
            gram += sum(z[i] * sum(map(int.__mul__, M[i], z)) for i in range(len(z)))
        if gram != direct:
            return False, "Gram identity fails"
    if not positive_definite(B0):
        return False, "main block not positive definite"
    for M in blocks.values():
        if not positive_definite(M):
            return False, "a block is not positive definite"
    return True, "%d blocks, largest %d, %d integers" % (len(blocks) + 1, len(T), len(vals))


# ------------------------------------------------------- numerical test (no proof)
def quartic_ascent(S, starts, steps, n=4):
    """Largest tr H^4/(tr H^2)^2 found over span(T).  Rank two needs 1/2."""
    d, rng, best = 1 << n, random.Random(84), 0.0
    T = [p for p in range(1, d * d) if p not in S]
    cols = [column(p, n) for p in T]
    R = range(d)
    for _ in range(starts):
        a = [rng.gauss(0, 1) for _ in T]
        for step in range(steps + 1):
            nrm = math.sqrt(sum(v * v for v in a))
            H = [[0j] * d for _ in R]
            for v, c in zip(a, cols):
                v /= nrm
                for b, (r, e) in enumerate(c):
                    H[r][b] += v * e
            Ht = list(zip(*H))
            H2 = [[sum(map(complex.__mul__, row, col)) for col in Ht] for row in H]
            if step == steps:
                best = max(best, sum(abs(v) ** 2 for row in H2 for v in row) / d ** 2)
                break
            H3 = [[sum(map(complex.__mul__, row, col)) for col in Ht] for row in H2]
            a = [sum((H3[b][r] * e).real for b, (r, e) in enumerate(c)) for c in cols]
    return best


# ------------------------------------------------------------------------- spread
def spread(n):
    """2^n+1 maximal commuting groups that share only the identity."""
    poly, q = {2: 7, 3: 11, 4: 19}[n], 1 << n

    def mul(a, b):
        r = 0
        while b:
            if b & 1:
                r ^= a
            a <<= 1
            if a & q:
                a ^= poly
            b >>= 1
        return r

    def tr(a):
        t = 0
        for _ in range(n):
            t ^= a
            a = mul(a, a)
        return t

    basis = next(b for b in itertools.combinations(range(1, q), n)
                 if all(tr(mul(b[i], b[j])) == (i == j) for i in range(n) for j in range(n)))
    vec = lambda a: sum(tr(mul(a, b)) << i for i, b in enumerate(basis))
    return [[(vec(x) << n) | vec(mul(m, x)) for x in range(q)] for m in range(q)] + [list(range(q))]


def quartet(T, n):
    """Four distinct commuting strings of T whose product is +-identity, or None."""
    T = sorted(T)
    inT = set(T)
    for i, a in enumerate(T):
        for j in range(i + 1, len(T)):
            b = T[j]
            if not anti(a, b, n):
                for c in T[j + 1:]:
                    e = a ^ b ^ c
                    if e > c and e in inT and not anti(a, c, n) and not anti(b, c, n):
                        return a, b, c, e
    return None


# ------------------------------------------------------------------------ driver
def default_run():
    here = os.path.dirname(os.path.abspath(__file__))
    print("== 1. Two and three qubits (known values)")
    L2, L3, L4 = lagrangians(2), lagrangians(3), lagrangians(4)
    masks = [[sum(1 << p for p in L if bin(L.index(p) & h).count("1") & 1) for h in range(1, 4)] for L in L2]
    masks = [m for ms in masks for m in ms]
    least = min(bin(s).count("1") for s in range(0, 1 << 16, 2) if all(s & m for m in masks))
    check("two qubits: necessary condition needs 10 strings plus identity (all 2^15 subsets)", least == 10)
    ma = {parse(s) for s in MA31}
    check("three qubits: published 31-string set omits no commuting quartet",
          len(ma) == 31 and 0 in ma and quartet(set(range(64)) - ma, 3) is None)
    check("three qubits: that set meets the necessary condition", missed_group(ma, L3, 3) is None)

    print("== 2. Counting facts for the lower bounds")
    check("maximal commuting groups for n = 2, 3, 4",
          (len(L2), len(L3), len(L4)) == (15, 135, 2295), "15, 135, 2295")
    for n, lags in ((2, L2), (3, L3), (4, L4)):
        sp = spread(n)
        good = all(rank2(L) == n and not any(anti(p, q, n) for p in L for q in L) for L in sp)
        good &= sorted(p for L in sp for p in L if p) == list(range(1, 4 ** n))
        check("n = %d: %d groups partition the %d non-identity strings" % (n, len(sp), 4 ** n - 1), good,
              "m(%d) >= %d" % (n, n * (2 ** n + 1) + 1))
    have = [set(L) for L in L4]
    cov = [sum(a in L for L in have) for a in range(1, 256)]
    pair = {sum(a in L and b in L for L in have) for a in (1, 16, 17, 90) for b in range(1, 256)
            if b != a and not anti(a, b, 4)}
    comm = {sum(not anti(a, b, 4) for b in range(1, 256)) - 1 for a in range(1, 256)}
    check("each string is in 135 groups, each commuting pair in 15, and commutes with 126 others",
          set(cov) == {135} and pair == {15} and comm == {126})
    s = next(s for s in range(256) if 126 * s >= 30 * s + 36 * (255 - s))
    check("averaging with the published three-qubit minimum", s == 70, "m(4) >= %d" % (s + 1))

    print("== 3. The 88-string set")
    S = {parse(x) for x in S88}
    check("88 distinct strings with the identity", len(S) == 88 and 0 in S)
    check("necessary condition holds in all 2295 groups", missed_group(S, L4, 4) is None)
    bad = [p for p in sorted(S - {0}) if missed_group(S - {p}, L4, 4) is None]
    check("no string can be dropped: all 87 deletions fail", not bad)
    r = quartic_ascent(S, 6, 150)
    check("numerical only: largest quartic ratio found is below 1/2", r < 0.4965, "%.3f" % r)

    print("== 4. The 99-string set (proof)")
    U = S | {parse(x) for x in EXTRA11}
    check("99 distinct strings, containing the 88", len(U) == 99)
    vals = read_certificate(os.path.join(here, "certificate_99.txt"))
    ok, info = verify_certificate(U, vals)
    check("exact certificate: every pure state is identified, so m(4) <= 99", ok, info)

    print("== 5. Negative controls (each must be rejected)")
    p = min(S - {0})
    V = S - {p}
    f, _, _, ok = ambiguous_pair(V, missed_group(V, L4, 4), 4)
    check("88-set without %s: two exact states with equal data" % label(p, 4), ok)
    low = {q for q in range(256) if sum(c != "I" for c in label(q, 4)) <= 3}
    G = missed_group(low, L4, 4)
    f, _, _, ok = ambiguous_pair(low, G, 4)
    check("all %d strings on at most three qubits: rejected" % len(low), len(low) == 175 and ok,
          "hidden: " + " ".join(sorted(label(q, 4) for q in f)))
    W = set(range(1, 256)) - U
    check("99-set: the published quartet criterion does not apply", quartet(W, 4) is not None)
    x = list(vals)
    x[len(W) + 5] += 40000
    check("tampered certificate is rejected", not verify_certificate(U, x, trials=0)[0])
    check("truncated certificate is rejected", not verify_certificate(U, vals[:-1], trials=0)[0])
    check("99-set certificate is rejected for the 88-set", not verify_certificate(S, vals, trials=0)[0])
    print("Not proved here: that 88 strings suffice, that 87 do not, or the three-qubit minimum 31.")


def candidate_run(path, cert):
    names = open(path).read().upper().split()
    if any(len(s) != 4 or set(s) - set("IXYZ") for s in names):
        sys.exit("need four-letter strings over I, X, Y, Z")
    S = {parse(s) for s in names} | {0}
    print("strings, identity included:", len(S))
    L = missed_group(S, lagrangians(4), 4)
    if L:
        f, _, _, ok = ambiguous_pair(S, L, 4)
        gens = []
        for p in L:
            if rank2(gens + [p]) > len(gens):
                gens.append(p)
        print("commuting group:", " ".join(label(p, 4) for p in gens))
        print("signs differ on:", " ".join(label(p, 4) for p in f))
        check("the set identifies every pure state", False, "two stabilizer states agree (exact: %s)" % ok)
        return
    check("necessary condition in all 2295 groups", True)
    if cert:
        ok, info = verify_certificate(S, read_certificate(cert))
        check("exact certificate", ok, info)
        if ok:
            print("PROVED: m(4) <= %d" % len(S))
    else:
        print("UNDECIDED: the necessary condition alone is not a proof.")
        r = quartic_ascent(S, 6, 150)
        print("largest quartic ratio found: %.4f (an ambiguous pair needs 1/2)" % r)
        print("RESULT: UNDECIDED")
        sys.exit(2)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate")
    ap.add_argument("--certificate")
    o = ap.parse_args()
    if o.candidate:
        candidate_run(o.candidate, o.certificate)
    else:
        default_run()
    print("RESULT:", "ALL CHECKS PASSED" if not FAILS else "%d CHECK(S) FAILED" % FAILS)
    sys.exit(1 if FAILS else 0)
