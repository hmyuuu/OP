#!/usr/bin/env python3
"""Exact checks for the rank-one pure-state tomography question in dimension eight.

Python standard library only, one thread.  Run:
    python3 -BIS -W error verify_proposal.py

Certified here: the published 11, 19 and 27 vector families in C^4, C^6 and C^8
determine every vector up to a global phase.  The reduction to the polynomial system
is proved in sources.md.  The system is then handled as follows, over the rationals:
  1. The solutions are real 2-planes of polynomials, in Pluecker coordinates.
  2. Rewriting with the Pluecker relations gives a finite spanning set B, containing 1,
     and an exact matrix M with y*b = sum M[b,c] c on every solution.
  3. A polynomial E with e_1 E(M) = 0 is found by modular arithmetic and then checked
     over the integers.  So E(y) = 0 on every solution.
  4. Descartes' rule with bisection counts the real roots of E.  None means no real
     solution, hence no pair of states with equal statistics.
This does NOT decide whether 26 outcomes suffice.
"""
from fractions import Fraction as F
from itertools import accumulate, combinations
from math import gcd, lcm
import sys

if not __debug__:
    raise SystemExit("run without -O")
sys.setrecursionlimit(10000)
MODULI = [2**e - 1 for e in (521, 607, 1279, 2203, 2281, 3217)]   # Mersenne primes


def check(ok, text):
    if not ok:
        raise SystemExit("FAIL " + text)
    print("PASS", text, flush=True)


# ---------- Gaussian rationals as pairs ----------
def cmul(a, b):
    return (a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0])


def cpow(z, k):
    out = (F(1), F(0))
    for _ in range(k):
        out = cmul(out, z)
    return out


def key(m):
    return (len(m), m)


def rref(rows):
    """Reduced echelon form of sparse rational rows; pivot = largest monomial."""
    piv = {}

    def subtract(r, q, f):
        for k, v in q.items():
            x = r.get(k, 0) - f*v
            if x:
                r[k] = x
            else:
                r.pop(k, None)
    for r in rows:
        r = {k: v for k, v in r.items() if v}
        while r:
            c = max(r, key=key)
            if c not in piv:
                f = r[c]
                piv[c] = {k: v/f for k, v in r.items()}
                break
            subtract(r, piv[c], r[c])
    for c in sorted(piv, key=key):
        r = piv[c]
        for k in sorted((k for k in r if k != c and k in piv), key=key, reverse=True):
            if k in r:
                subtract(r, piv[k], r[k])
    return piv


# ---------- the polynomial system ----------
def system(d, z, S):
    """Pluecker relations on {W(U,V)(t) = t*prod(t-s)}, in free affine coordinates."""
    pairs = list(combinations(range(d), 2))
    sine = [cpow(z, k)[1] for k in range(d)]
    g = [F(1)]
    for s in S:
        g = [(g[i-1] if i else 0) - s*(g[i] if i < len(g) else 0) for i in range(len(g)+1)]
    assert len(g) == 2*d - 3
    rows = []
    for m in range(1, 2*d - 2):
        r = {(i, m-i): sine[m-2*i] for i in range(d) if i < m-i < d}
        r[()] = -g[m-1]
        rows.append(r)
    # eliminate with pairs as degree-two labels, constant as ()
    lin = rref(rows)
    assert () not in lin
    free = [p for p in pairs if p not in lin]
    pos = {p: i for i, p in enumerate(free)}

    def form(p):
        if p in pos:
            return {(pos[p],): F(1)}
        return {(() if k == () else (pos[k],)): -x for k, x in lin[p].items() if k != p}
    quads = []
    for a, b, c, e in combinations(range(d), 4):
        t = {}
        for sign, p, q in ((1, (a, b), (c, e)), (-1, (a, c), (b, e)), (1, (a, e), (b, c))):
            for m1, x in form(p).items():
                for m2, y in form(q).items():
                    m = tuple(sorted(m1 + m2))
                    t[m] = t.get(m, 0) + sign*x*y
        quads.append(t)
    return len(free), rref(quads)


def multiplication(d, z, S):
    """Spanning set B and sparse exact matrix of multiplication by the last coordinate."""
    v, rel = system(d, z, S)
    assert all(len(m) == 2 for m in rel)
    layers = [[()], [(i,) for i in range(v)]]
    while layers[-1]:
        last, k = set(layers[-1]), len(layers)
        layers.append(sorted({m for m in (tuple(sorted(a + (i,))) for a in last for i in range(v))
                              if m not in rel and all(m[:j] + m[j+1:] in last for j in range(k))}))
        assert k < 12
    layers.pop()
    B = [m for layer in layers for m in layer]
    index, memo = {m: i for i, m in enumerate(B)}, {}

    def normal(m):
        if m in index:
            return {index[m]: F(1)}
        if m in memo:
            return memo[m]
        i, j = next((i, j) for i, j in combinations(range(len(m)), 2) if (m[i], m[j]) in rel)
        head, rest, out = (m[i], m[j]), m[:i] + m[i+1:j] + m[j+1:], {}
        for k, c in rel[head].items():
            if k != head:
                for b, x in normal(tuple(sorted(k + rest))).items():
                    out[b] = out.get(b, 0) - c*x
        memo[m] = {b: x for b, x in out.items() if x}
        return memo[m]
    return [len(x) for x in layers], [normal(tuple(sorted(b + (v-1,)))) for b in B]


# ---------- annihilating polynomial ----------
def annihilator_mod(M, p):
    """Monic coefficients c with sum c_k e_1 M^k = 0 mod p, degree n = size of M."""
    n = len(M)
    rows = [[(j, x.numerator * pow(x.denominator, -1, p) % p) for j, x in r.items()] for r in M]
    w = [1] + [0]*(n-1)
    krylov = [w]
    for _ in range(n):
        new = [0]*n
        for i, x in enumerate(w):
            if x:
                for j, y in rows[i]:
                    new[j] += x*y
        w = [x % p for x in new]
        krylov.append(w)
    A = [[krylov[k][i] for k in range(n)] + [-krylov[n][i] % p] for i in range(n)]
    for c in range(n):
        r = next(i for i in range(c, n) if A[i][c])       # StopIteration if not cyclic
        A[c], A[r] = A[r], A[c]
        inv = pow(A[c][c], -1, p)
        top = A[c][c:] = [x*inv % p for x in A[c][c:]]
        for i in range(c+1, n):
            f = A[i][c]
            if f:
                A[i][c:] = [(x - f*y) % p for x, y in zip(A[i][c:], top)]
    sol = [0]*n
    for c in reversed(range(n)):
        sol[c] = (A[c][n] - sum(A[c][k]*sol[k] for k in range(c+1, n))) % p
    return sol + [1]


def rational(a, m):
    """Rational reconstruction of a mod m with balanced size bounds."""
    bound = 1 << ((m.bit_length() - 2)//2)
    r0, r1, s0, s1 = m, a % m, 0, 1
    while r1 > bound:
        q = r0//r1
        r0, r1, s0, s1 = r1, r0 - q*r1, s1, s0 - q*s1
    return F(r1, s1) if s1 and gcd(r1, s1) == 1 and abs(s1) <= bound else None


def annihilates(M, E):
    """Exact integer Horner check of e_1 E(M) = 0."""
    D = lcm(*(x.denominator for r in M for x in r.values()))
    N = [[(j, x.numerator*(D//x.denominator)) for j, x in r.items()] for r in M]
    n, w, scale = len(M), [0]*len(M), 1
    for c in reversed(E):
        new = [0]*n
        for i, x in enumerate(w):
            if x:
                for j, y in N[i]:
                    new[j] += x*y
        new[0] += c*scale
        w, scale = new, scale*D
    return not any(w)


def eliminant(M):
    m, res = 1, [0]*(len(M)+1)
    for p in MODULI:
        new = annihilator_mod(M, p)
        t = pow(m, -1, p)
        res = [a + m*((b-a)*t % p) for a, b in zip(res, new)]
        m *= p
        got = []
        for a in res:
            got.append(rational(a, m))
            if got[-1] is None:
                break
        if None not in got:
            L = lcm(*(x.denominator for x in got))
            E = [int(x*L) for x in got]
            c = gcd(*E)
            E = [x//c for x in E]
            if annihilates(M, E):
                return E
    raise SystemExit("FAIL no annihilating polynomial found")


# ---------- real roots ----------
def variations(p):
    s = [x > 0 for x in p if x]
    return sum(a != b for a, b in zip(s, s[1:]))


def shift(p):
    """Coefficients of p(x+1), by repeated synthetic division."""
    high, out = p[::-1], []
    while high:
        high = list(accumulate(high))
        out.append(high.pop())
    return out


def positive_roots(p):
    """Number of positive roots of a squarefree integer polynomial with p(0) != 0."""
    if variations(p) == 0:
        return 0
    # Fujiwara: every root is below 2 max_k |p[n-k]/p[n]|^(1/k) <= 2^e.
    top = p[-1].bit_length()
    e = max(0, 1 + max(-((top - 1 - p[-1-k].bit_length())//k) for k in range(1, len(p))))
    stack, count = [([c << (e*i) for i, c in enumerate(p)], 0)], 0
    while stack:                              # roots in (0,1)
        q, depth = stack.pop()
        assert depth < 400
        n = len(q)-1
        v = variations(shift(q[::-1]))
        if v == 1:
            count += 1
        elif v > 1:
            left = [c << (n-i) for i, c in enumerate(q)]
            right = shift(left)
            if right[0] == 0:                 # root at the midpoint
                count += 1
                right = right[1:]
            stack += [(left, depth+1), (right, depth+1)]
    return count


def real_roots(E):
    assert E[0] and E[-1]
    return positive_roots(E) + positive_roots([-c if i % 2 else c for i, c in enumerate(E)])


def squarefree(E):
    p = 2**61 - 1                             # a sufficient modular test
    a, b = [x % p for x in E], [i*x % p for i, x in enumerate(E)][1:]
    if not a[-1]:
        return False
    while b:
        while b and not b[-1]:
            b.pop()
        if not b:
            break
        inv = pow(b[-1], -1, p)
        while len(a) >= len(b):
            f, k = a[-1]*inv % p, len(a)-len(b)
            for i, x in enumerate(b):
                a[i+k] = (a[i+k] - f*x) % p
            a.pop()
        a, b = b, a
    return len(a) == 1


# ---------- the measurement vectors ----------
def family(d, z, S):
    """Coefficient rows (1, w, ..., w^(d-1)): 2d-1 real points and the points z*s."""
    pts = [(F(r), F(0)) for r in range(1-d, d)] + [(z[0]*s, z[1]*s) for s in S]
    return [[cpow(w, k) for k in range(d)] for w in pts]


def rank_mod(rows, p=2**61 - 1):
    """Rank mod p of the Hermitian forms |a><a|; a lower bound for the true rank."""
    mat = []
    for a in rows:
        r = []
        for i in range(len(a)):
            for j in range(i, len(a)):
                x = cmul(a[i], (a[j][0], -a[j][1]))
                r += [x[0], x[1]]
        mat.append([x.numerator*pow(x.denominator, -1, p) % p for x in r])
    rank = 0
    for c in range(len(mat[0])):
        r = next((i for i in range(rank, len(mat)) if mat[i][c]), None)
        if r is None:
            continue
        mat[rank], mat[r] = mat[r], mat[rank]
        inv = pow(mat[rank][c], -1, p)
        for i in range(rank+1, len(mat)):
            f = mat[i][c]*inv % p
            if f:
                mat[i] = [(x-f*y) % p for x, y in zip(mat[i], mat[rank])]
        rank += 1
    return rank


def intensities(rows, x):
    out = []
    for a in rows:
        s = (F(0), F(0))
        for u, v in zip(a, x):
            t = cmul(u, v)
            s = (s[0]+t[0], s[1]+t[1])
        out.append(s[0]**2 + s[1]**2)
    return out


def rotation(N):
    q = 2*N*N + 2*N + 1
    return (F(-2*N-1, q), F(2*N*(N+1), q))


def lower_bound(d):
    """Wang-Xu Theorem 5.2 (d > 4)."""
    a = bin(d-1).count("1")
    return 4*d - 2 - 2*a + (0 if d % 2 == 0 else {3: 2, 2: 1}.get(a % 4, 0))


def solutions(d, z, S):
    h, M = multiplication(d, z, S)
    E = eliminant(M)
    if not squarefree(E):
        raise SystemExit("FAIL eliminant not squarefree")
    return h, len(E)-1, real_roots(E)


def main():
    check([lower_bound(d) for d in (5, 6, 7, 8, 9)] == [16, 18, 23, 24, 32],
          "Wang-Xu lower bounds for d=5..9: 16, 18, 23, 24, 32")
    check(lower_bound(7) + 1 == 24, "restriction to a hyperplane also gives 24 from d=7")

    # Real-root counter on known polynomials.
    check(real_roots([-6, 11, -6, 1]) == 3 and real_roots([1, 0, 1]) == 0
          and real_roots([-2, 0, 1]) == 2 and real_roots([10001, -200, 1]) == 0,
          "real-root counter: cubic 3, x^2+1 0, x^2-2 2, near-double pair 0")

    S = {4: (-3, -2, -1, 1), 6: (-5, -4, -3, -2, -1, 1, 3, 4),
         8: (-7, -6, -5, -4, -3, -2, -1, 1, 3, 4, 6, 7)}
    # Control: without rotated points a state and its mirror image agree.
    x = [(F(1), F(0)), (F(0), F(1))] + [(F(0), F(0))]*6
    y = [(a, -b) for a, b in x]
    rows = family(8, rotation(6), S[8])
    check(intensities(rows[:15], x) == intensities(rows[:15], y)
          and intensities(rows, x) != intensities(rows, y),
          "control: 15 real points miss a mirror pair, the 27 vectors separate it")

    # Bad rotations must be rejected by the same code.
    for N, want in ((1, 8), (2, 2)):
        h, deg, real = solutions(6, rotation(N), S[6])
        check((deg, real) == (14, want),
              f"control: d=6, rotation N={N} fails with {real} real solutions of {deg}")

    # Deleting rotated points s, s' leaves ten conditions one degree lower.  A real solution
    # (U, V) there gives (z - s'*zeta)(U + iV) and (z - s'*zeta)(U - iV): the 26 vectors
    # without s cannot separate this pair.  The six pairs cover all twelve deletions.
    counts = []
    for pair in ((-7, -6), (-5, -4), (-3, -1), (-2, 1), (3, 4), (6, 7)):
        h, deg, real = solutions(7, rotation(6), tuple(s for s in S[8] if s not in pair))
        counts.append(real)
        assert deg == 42
    check(counts == [4, 4, 4, 2, 2, 2],
          f"control: removing any one rotated vector from the 27 fails, real solutions {counts}")

    for d, N in ((4, 3), (6, 3), (8, 6)):
        z = rotation(N)
        rows = family(d, z, S[d])
        check(z[0]**2 + z[1]**2 == 1 and (2*z[0]).denominator > 1 and len(rows) == 4*d-5
              and rank_mod(rows) == 4*d-5, f"d={d}: {4*d-5} independent forms, rotation not a root of unity")
        h, deg, real = solutions(d, z, S[d])
        check(real == 0, f"d={d}: layers {h}, eliminant degree {deg}, real solutions 0: "
                         f"{4*d-5} outcomes suffice")
    print("Scope: 24 <= n_min(8) <= 27. The upper bound is certified here; the lower bound is cited.")
    print("Scope: whether 26 rank-one outcomes suffice for three qubits is NOT decided.")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
