#!/usr/bin/env python3
"""Exact verifier for proof.md (PC-91336, OP-0053).

Theorem 1 independently certifies the public 26-outcome upper bound.
For Theorem A the script checks the d=8 calculation and finite examples.
The proof for every even d >= 4 is in Section 3 of proof.md.

Python standard library only.  Integers and Fractions only.  No floating point is used in any decision.
Exit code 0 means: every certificate passed AND every negative control failed as it must.

What a certificate is (proof.md, Section 2).
  a_1..a_n : Gaussian-integer vectors in C^d.
  Y        : Gaussian-integer D x r matrix, D = d(d-1)/2, rows indexed by pairs k<l.   X = Y Y^*  (so X >= 0).
  kappa    : positive integer.
  F(Q) = kappa * sum_j (a_j^* Q a_j)^2 + 2 tr(X C2(Q)),   Q Hermitian d x d,  C2 = second compound matrix.
  Claim checked here: F is positive definite on the d^2-dimensional real space of Hermitian matrices.
  Then no nonzero Hermitian Q of rank <= 2 satisfies a_j^* Q a_j = 0 for all j (proof.md, Lemma 1).
"""
import json, os, random, sys, time
from fractions import Fraction
from itertools import combinations
from math import comb

HERE = os.path.dirname(os.path.abspath(__file__))
FAILED = []


def report(name, ok, extra=""):
    print(("PASS  " if ok else "FAIL  ") + name + ("   " + extra if extra else ""), flush=True)
    if not ok:
        FAILED.append(name)


# ---------- Hermitian matrices as integer coordinate vectors ----------
# basis: for k: E_kk ; for k<l: E_kl+E_lk and i(E_kl-E_lk)

def basis(d):
    out = []
    for k in range(d):
        out.append({(k, k): (1, 0)})
        for l in range(k + 1, d):
            out.append({(k, l): (1, 0), (l, k): (1, 0)})
            out.append({(k, l): (0, 1), (l, k): (0, -1)})
    return out


def intensity_row(a):
    """coefficients of Q -> a^* Q a in the basis above"""
    d, r = len(a), []
    for k in range(d):
        x, y = a[k]
        r.append(x * x + y * y)
        for l in range(k + 1, d):
            u, v = a[l]
            r.append(2 * (x * u + y * v))
            r.append(-2 * (x * v - y * u))
    return r


def gram_X(Y):
    D = len(Y)
    X = [[(0, 0)] * D for _ in range(D)]
    for i in range(D):
        for j in range(D):
            re = im = 0
            for (a, b), (c, e) in zip(Y[i], Y[j]):
                re += a * c + b * e
                im += b * c - a * e
            X[i][j] = (re, im)
    return X


def compound_form(X, d):
    """integer symmetric G with v^T G v = 2 tr(X C2(Q_v)), by polarisation"""
    P = list(combinations(range(d), 2))
    ix = {p: i for i, p in enumerate(P)}
    B = basis(d)
    N = len(B)

    def x4(k, l, m, n):
        if k == l or m == n:
            return 0, 0
        s = 1
        if k > l:
            k, l, s = l, k, -s
        if m > n:
            m, n, s = n, m, -s
        a, b = X[ix[k, l]][ix[m, n]]
        return s * a, s * b

    G = [[0] * N for _ in range(N)]
    for a in range(N):
        for b in range(a, N):
            re = im = 0
            for (p, q), (x, y) in B[a].items():
                for (r, s), (u, v) in B[b].items():
                    e, f = x4(q, s, p, r)
                    g, h = x * u - y * v, x * v + y * u
                    re += e * g - f * h
                    im += e * h + f * g
            assert im == 0
            G[a][b] = G[b][a] = re
    return G


def full_form(A, Y, kappa, sign=1):
    d = len(A[0])
    N = d * d
    G = compound_form(gram_X(Y), d)
    H = [intensity_row(a) for a in A]
    return [[kappa * sum(h[i] * h[j] for h in H) + sign * G[i][j] for j in range(N)] for i in range(N)]


# ---------- an independent evaluation of F, straight from the definition ----------

def direct_F(A, Y, kappa, v):
    d = len(A[0])
    Q = [[(0, 0)] * d for _ in range(d)]
    for c, B in zip(v, basis(d)):
        if c:
            for (p, q), (x, y) in B.items():
                Q[p][q] = (Q[p][q][0] + c * x, Q[p][q][1] + c * y)
    mul = lambda s, t: (s[0] * t[0] - s[1] * t[1], s[0] * t[1] + s[1] * t[0])
    tot = 0
    for a in A:
        re = im = 0
        for k in range(d):
            for l in range(d):
                if Q[k][l] != (0, 0):
                    z = mul(mul((a[k][0], -a[k][1]), Q[k][l]), a[l])
                    re += z[0]
                    im += z[1]
        assert im == 0
        tot += kappa * re * re
    P = list(combinations(range(d), 2))
    # 2 tr(Y Y^* C) = 2 sum_t y_t^* C y_t
    C = {}
    for i, (k, l) in enumerate(P):
        for j, (m, n) in enumerate(P):
            s, t = mul(Q[k][m], Q[l][n]), mul(Q[k][n], Q[l][m])
            z = (s[0] - t[0], s[1] - t[1])
            if z != (0, 0):
                C[i, j] = z
    for t in range(len(Y[0])):
        re = im = 0
        for (i, j), z in C.items():
            w = mul(mul((Y[i][t][0], -Y[i][t][1]), z), Y[j][t])
            re += w[0]
            im += w[1]
        assert im == 0
        tot += 2 * re
    return tot


def forms_agree_everywhere(M, A, Y, kappa):
    """a quadratic form is determined by its values at e_a and e_a+e_b: check all of them"""
    N = len(M)
    for a in range(N):
        for b in range(a, N):
            v = [0] * N
            v[a] += 1
            if b != a:
                v[b] += 1
            want = M[a][a] if a == b else M[a][a] + M[b][b] + 2 * M[a][b]
            if direct_F(A, Y, kappa, v) != want:
                return False
    return True


# ---------- positive definiteness, two methods ----------

def pd_bareiss(M):
    """Sylvester: all leading principal minors > 0 (fraction-free elimination)"""
    M = [r[:] for r in M]
    n, prev = len(M), 1
    for k in range(n):
        p = M[k][k]
        if p <= 0:
            return False
        Rk = M[k]
        for i in range(k + 1, n):
            c, Ri = Rk[i], M[i]
            for j in range(i, n):
                Ri[j] = (Ri[j] * p - c * Rk[j]) // prev   # exact division
        prev = p
    return True


def pd_ldl(M):
    """LDL^T over Fraction with an exact check of the product"""
    n = len(M)
    S = [[Fraction(x) for x in r] for r in M]
    L = [[Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    D = []
    for k in range(n):
        p = S[k][k]
        if p <= 0:
            return False
        D.append(p)
        for i in range(k + 1, n):
            L[i][k] = S[k][i] / p
        for i in range(k + 1, n):
            for j in range(i, n):
                S[i][j] -= L[i][k] * S[k][j]
    for i in range(n):
        for j in range(i, n):
            if sum(L[i][k] * D[k] * L[j][k] for k in range(i + 1)) != M[i][j]:
                return False
    return True


def rank_mod(rows, p=(1 << 61) - 1):
    """rank over F_p : a lower bound for the rank over Q"""
    R = [[x % p for x in r] for r in rows]
    rk = 0
    for c in range(len(R[0])):
        piv = next((i for i in range(rk, len(R)) if R[i][c]), None)
        if piv is None:
            continue
        R[rk], R[piv] = R[piv], R[rk]
        inv = pow(R[rk][c], -1, p)
        for i in range(rk + 1, len(R)):
            if R[i][c]:
                f = R[i][c] * inv % p
                R[i] = [(x - f * y) % p for x, y in zip(R[i], R[rk])]
        rk += 1
    return rk


# ---------- Theorem A arithmetic (proof.md, Section 3) ----------

def alpha(k):
    return bin(k).count("1")


def half_spin_coeffs(d, r):
    """coefficients of 2^(r-1) (1+m)^(d/2) (1+m/2)^(-d) mod m^(d-1), by plain series multiplication"""
    n = d - 1
    p = [Fraction(comb(d // 2, i)) if i <= d // 2 else Fraction(0) for i in range(n)]
    q = [Fraction((-1) ** i * comb(d + i - 1, i), 2 ** i) for i in range(n)]
    s = [sum(p[i] * q[k - i] for i in range(k + 1)) for k in range(n)]
    return [Fraction(2) ** (r - 1) * c for c in s]


def integral(c):
    return all(x.denominator == 1 for x in c)


# ---------- helpers for negative controls ----------

def flat(A):
    return [[t for z in a for t in z] for a in A]


def J_conj(a):
    """a -> J conj(a), J = [[0,-I],[I,0]]"""
    h = len(a) // 2
    return [(-x, y) for x, y in a[h:]] + [(x, -y) for x, y in a[:h]]


def main():
    t0 = time.time()
    with open(os.path.join(HERE, "certificates.json")) as fh:
        certs = json.load(fh)
    get = lambda key: ([[tuple(z) for z in a] for a in certs[key]["A"]],
                       [[tuple(z) for z in y] for y in certs[key]["Y"]], certs[key]["kappa"])

    print("== 1. Main theorem: 26 rank-one outcomes on C^8 ==")
    A, Y, kappa = get("d8_n26")
    report("format: 26 nonzero vectors in Z[i]^8, Y is 28 x r over Z[i], kappa is a positive integer",
           len(A) == 26 and all(len(a) == 8 and any(z != (0, 0) for z in a) for a in A)
           and len(Y) == 28 and len({len(y) for y in Y}) == 1
           and all(type(t) is int for M in (A, Y) for r in M for z in r for t in z)
           and type(kappa) is int and kappa > 0,
           "r=%d, kappa=%d" % (len(Y[0]), kappa))
    report("no two vectors are proportional (26 different outcomes)",
           all(any((x[k][0] * y[l][0] - x[k][1] * y[l][1]) != (x[l][0] * y[k][0] - x[l][1] * y[k][1]) or
                   (x[k][0] * y[l][1] + x[k][1] * y[l][0]) != (x[l][0] * y[k][1] + x[l][1] * y[k][0])
                   for k in range(8) for l in range(k)) for x, y in combinations(A, 2)))
    report("the 26 vectors span C^8", rank_mod(flat(A)) == 16)
    report("structure: the frame is 13 pairs {a, J conj(a)}", all(A[i + 13] == J_conj(A[i]) for i in range(13)))
    M = full_form(A, Y, kappa)
    report("F, expanded, equals F evaluated from its definition at all e_a and e_a+e_b (2080 values)",
           forms_agree_everywhere(M, A, Y, kappa))
    report("F is positive definite on Herm(8): all 64 leading principal minors > 0", pd_bareiss(M))
    report("F is positive definite on Herm(8): LDL^T over Q, product rechecked", pd_ldl(M))

    print("== 2. Known cases, certified by the same method ==")
    for key, d, n in (("d4_n11", 4, 11), ("d6_n19", 6, 19)):
        A2, Y2, k2 = get(key)
        M2 = full_form(A2, Y2, k2)
        report("d=%d, n=%d: span, expansion, positive definite (two methods)" % (d, n),
               len(A2) == n and len(A2[0]) == d and rank_mod(flat(A2)) == 2 * d
               and forms_agree_everywhere(M2, A2, Y2, k2) and pd_bareiss(M2) and pd_ldl(M2))

    print("== 3. Theorem A: lower bound for even d ==")
    c = half_spin_coeffs(8, 4)
    report("d=8, r=4 (n=24): 2[S+] = 16 - 16m^2 + 16m^3 - 6m^4 - 4m^5 + 9m^6, so [S+] is not integral",
           [2 * x for x in c] == [16, 0, -16, 16, -6, -4, 9] and not integral(c))
    ok = True
    for d in range(4, 65, 2):
        r = d - 2 - alpha(d - 2)
        ok &= r >= 1 and r + 1 <= d - 2 and not integral(half_spin_coeffs(d, r)) and integral(half_spin_coeffs(d, r + 1))
        ok &= 2 * d + 2 * r + 1 == 4 * d - 3 - 2 * alpha(d - 2) == 4 * d - 1 - 2 * alpha(d - 1)
        w = [Fraction(0)] * (d - 1)            # closed form (4) in omega = m^2/(1+m)
        for i in range(d // 2):
            co = Fraction((-1) ** i * comb(d // 2 + i - 1, i), 4 ** i) * Fraction(2) ** (r - 1)
            for k in range(2 * i, d - 1):
                w[k] += co * ((-1) ** (k - 2 * i) * comb(i + k - 2 * i - 1, k - 2 * i) if i else int(k == 0))
        ok &= w == half_spin_coeffs(d, r)
    report("even d = 4..64: r is excluded, r+1 is the first integral rank, closed form (4) matches", ok)
    report("values of the bound: d=4:11, d=6:19, d=8:25, d=10:35, d=12:41",
           [4 * d - 3 - 2 * alpha(d - 2) for d in (4, 6, 8, 10, 12)] == [11, 19, 25, 35, 41])

    print("== 4. Negative controls (each test below must REJECT its input) ==")
    report("control: deleting any one of the 26 vectors is rejected (26 cases)",
           not any(pd_bareiss(full_form(A[:i] + A[i + 1:], Y, kappa)) for i in range(26)))
    report("control: deleting any one of the 13 pairs is rejected (n=24, impossible by Theorem A)",
           not any(pd_bareiss(full_form([a for k, a in enumerate(A) if k % 13 != i], Y, kappa)) for i in range(13)))
    report("control: replacing a vector by a copy of another one is rejected",
           not pd_bareiss(full_form(A[:-1] + [A[0]], Y, kappa)))
    report("control: wrong sign of the compound term is rejected", not pd_bareiss(full_form(A, Y, kappa, sign=-1)))
    report("control: dropping the compound term (X=0) is rejected",
           not pd_bareiss(full_form(A, [[(0, 0)] for _ in Y], kappa)))
    s = max(abs(t) for a in A for z in a for t in z).bit_length() - 8
    Ar = [[(((x >> s) << s), ((y >> s) << s)) for x, y in a] for a in A]
    report("control: the same vectors rounded to 8 bits are rejected", not pd_bareiss(full_form(Ar, Y, kappa)))
    real = [[(x, 0) for x, y in a] for a in A]
    Q = [0] * 64
    Q[2] = 1                                   # i(E_01 - E_10): rank 2, invisible to every real vector
    assert basis(8)[2] == {(0, 1): (0, 1), (1, 0): (0, -1)}
    report("control: real vectors miss the planted rank-2 matrix i(E_01-E_10), F(Q) <= 0, form is rejected",
           all(sum(h * q for h, q in zip(intensity_row(a), Q)) == 0 for a in real)
           and direct_F(real, Y, kappa, Q) <= 0 and not pd_bareiss(full_form(real, Y, kappa)))
    rng = random.Random(1)
    bad = [[(rng.randint(-2 ** 20, 2 ** 20), rng.randint(-2 ** 20, 2 ** 20)) for _ in range(8)] for _ in range(26)]
    report("control: a random 26-vector frame with the same X is rejected", not pd_bareiss(full_form(bad, Y, kappa)))
    A6, Y6, k6 = get("d6_n19")
    report("control: d=6 with 18 of the 19 vectors is rejected (19 cases, impossible by Theorem A)",
           not any(pd_bareiss(full_form(A6[:i] + A6[i + 1:], Y6, k6)) for i in range(19)))
    B = [r[:] for r in M]
    B[63][63] = -1
    report("control: both positive-definiteness routines reject a tampered matrix", not pd_bareiss(B) and not pd_ldl(B))

    # sanity of Lemma 1 on random indefinite rank-2 matrices: the compound term is never positive
    ok = True
    pos = {(k, l): i for i, (k, l) in enumerate(combinations(range(8), 2))}
    for _ in range(20):
        u, v = [[(rng.randint(-9, 9), rng.randint(-9, 9)) for _ in range(8)] for _ in range(2)]
        co = []
        for k in range(8):
            for l in range(k, 8):
                f = lambda a: (a[k][0] * a[l][0] + a[k][1] * a[l][1], a[k][1] * a[l][0] - a[k][0] * a[l][1])
                re, im = f(u)[0] - f(v)[0], f(u)[1] - f(v)[1]
                co += [re] if k == l else [re, im]
        ok &= direct_F(A, Y, 0, co) <= 0
    report("Lemma 1 spot check: tr(X C2(uu*-vv*)) <= 0 for 20 random pairs u, v", ok)

    print("-- %d failed, %.1f s" % (len(FAILED), time.time() - t0) if FAILED else "-- all checks passed")
    return 1 if FAILED else 0


if __name__ == "__main__":
    status = main()
    print(f"exit code: {status}")
    sys.exit(status)
