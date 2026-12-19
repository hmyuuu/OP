"""Exact pure-stdlib verifier for PC-10474 (BDK positive-definite MUB bound).

Uses Python 3.10+ standard library only, zero external packages, zero floating
point, and deterministic output (no timing prints).

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -B -IS -W error verify_all.py
  python3 -B -IS -W error verify_all.py --fail-control
"""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import combinations_with_replacement, permutations
from math import comb, factorial, gcd, lcm, perm, prod
import struct
import sys

if not __debug__:
    sys.exit("Verification requires assertions. Run without -O.")

# ----------------------------------------------------------------- CLI parsing
if len(sys.argv) == 1:
    FAIL_CONTROL = False
elif len(sys.argv) == 2 and sys.argv[1] == "--fail-control":
    FAIL_CONTROL = True
else:
    sys.exit(f"Usage: {sys.argv[0]} [--fail-control]")


# ----------------------------------------- Part 1: exact polynomials in Q[d]
def poly_trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return tuple(p)


def poly_add(a, b):
    n = max(len(a), len(b))
    out = [
        (a[i] if i < len(a) else F(0)) + (b[i] if i < len(b) else F(0))
        for i in range(n)
    ]
    return poly_trim(out)


def poly_mul(a, b):
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            out[i + j] += ai * bj
    return poly_trim(out)


def poly_scale(a, c):
    return poly_trim([x * c for x in a])


def poly_pow(a, e):
    out = (F(1),)
    for _ in range(e):
        out = poly_mul(out, a)
    return out


def poly_eval(p, x):
    acc = F(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def poly_binom_d(offset, i):
    """Exact polynomial in Q[d] for C(d + offset, i)."""
    p = (F(1),)
    for j in range(i):
        p = poly_mul(p, (F(offset - j), F(1)))
    return poly_scale(p, F(1, factorial(i)))


def poly_fmt(p):
    terms = []
    for deg in range(len(p) - 1, -1, -1):
        c = p[deg]
        if c == 0:
            continue
        if deg == 0:
            terms.append(f"{c}")
        elif deg == 1:
            terms.append(f"({c})*d" if c != 1 else "d")
        else:
            terms.append(f"({c})*d^{deg}" if c != 1 else f"d^{deg}")
    return " + ".join(terms) if terms else "0"


def shifted_jacobi(d, k, t):
    """P_k^{(d-2, 0)}(2t - 1) via DLMF 18.5.E8."""
    return sum(comb(d - 2 + k, i) * comb(k, i) * t**i * (t - 1) ** (k - i) for i in range(k + 1))


def part1_symbolic_jacobi():
    print("== Part 1: Lemma A1 exact polynomial identities in Q[d] ==")
    d_minus_1 = (F(-1), F(1))
    one_minus_d = (F(1), F(-1))

    # k = 2
    p2_1 = poly_binom_d(0, 2)  # P_2(1) = C(d, 2)
    p2_0 = (F(1),)  # P_2(0) = (-1)^2 = 1
    den2 = poly_add(p2_1, poly_mul(d_minus_1, p2_0))
    den2_fact = poly_scale(poly_mul((F(-1), F(1)), (F(2), F(1))), F(1, 2))
    assert den2 == den2_fact
    d2_p2_inv = (F(0),)
    for i in range(3):
        term = poly_mul(poly_binom_d(0, i), poly_pow(one_minus_d, 2 - i))
        d2_p2_inv = poly_add(d2_p2_inv, poly_scale(term, F(comb(2, i))))
    lhs2 = d2_p2_inv
    rhs2 = poly_scale(den2, F(-1))
    assert lhs2 == rhs2
    print(f"  k=2: den_2(d) = {poly_fmt(den2)} = (d-1)(d+2)/2")
    print(f"  k=2: d^2 P_2(1/d) = {poly_fmt(lhs2)} = -den_2(d)  =>  c_2(d) = d*P_2(1/d)/den_2(d) = -1/d")

    # k = 3
    p3_1 = poly_binom_d(1, 3)  # P_3(1) = C(d+1, 3)
    p3_0 = (F(-1),)  # P_3(0) = (-1)^3 = -1
    den3 = poly_add(p3_1, poly_mul(d_minus_1, p3_0))
    den3_fact = poly_scale(
        poly_mul(poly_mul((F(-2), F(1)), (F(-1), F(1))), (F(3), F(1))), F(1, 6)
    )
    assert den3 == den3_fact
    d3_p3_inv = (F(0),)
    for i in range(4):
        term = poly_mul(poly_binom_d(1, i), poly_pow(one_minus_d, 3 - i))
        d3_p3_inv = poly_add(d3_p3_inv, poly_scale(term, F(comb(3, i))))
    lhs3 = d3_p3_inv
    rhs3 = poly_scale(den3, F(4))
    assert lhs3 == rhs3
    print(f"  k=3: den_3(d) = {poly_fmt(den3)} = (d-2)(d-1)(d+3)/6")
    print(f"  k=3: d^3 P_3(1/d) = {poly_fmt(lhs3)} = 4*den_3(d)  =>  c_3(d) = d*P_3(1/d)/den_3(d) = 4/d^2")

    # Concrete Fraction checks
    for d in (3, 4, 5, 6, 7, 8, 10, 12):
        assert poly_eval(den2, d) == F((d - 1) * (d + 2), 2) > 0
        assert poly_eval(den3, d) == F((d - 2) * (d - 1) * (d + 3), 6) > 0
        for k, target in ((2, F(-1, d)), (3, F(4, d * d))):
            den = shifted_jacobi(d, k, 1) + (d - 1) * shifted_jacobi(d, k, 0)
            assert d * shifted_jacobi(d, k, F(1, d)) / den == target
    print("  Fraction evaluations verified for d in {3, 4, 5, 6, 7, 8, 10, 12}")
    print("PASS  Part 1 symbolic Jacobi identities")


# ------------------------------------ Part 2: orbits and Pieri branching
def partitions(n):
    if not n:
        yield ()
        return
    for p in partitions(n - 1):
        yield p + ((n - 1,),)
        for i, b in enumerate(p):
            yield p[:i] + (b + (n - 1,),) + p[i + 1 :]


def n_orbits_formula(r):
    return sum(factorial(r) // prod(factorial(len(b)) for b in p) for p in partitions(r))


def orbits(d, r):
    for p in partitions(r):
        if len(p) > d:
            continue
        left = tuple(next(j for j, b in enumerate(p) if i in b) for i in range(r))
        for right in sorted(set(permutations(left))):
            yield left, right


def pieri_tensor_end(d, r):
    """Exact multiplicities of U(d) irreps in V^{tensor r} tensor (V^*)^{tensor r}."""
    weights = {(0,) * d: 1}
    # Add r boxes (tensor with V)
    for _ in range(r):
        nxt = Counter()
        for w, mult in weights.items():
            for i in range(d):
                if i == 0 or w[i] < w[i - 1]:
                    nw = list(w)
                    nw[i] += 1
                    nxt[tuple(nw)] += mult
        weights = dict(nxt)
    # Remove r boxes (tensor with V^*)
    for _ in range(r):
        nxt = Counter()
        for w, mult in weights.items():
            for i in range(d):
                if i == d - 1 or w[i] > w[i + 1]:
                    nw = list(w)
                    nw[i] -= 1
                    nxt[tuple(nw)] += mult
        weights = dict(nxt)
    return weights


def part2_orbits_and_pieri():
    print("== Part 2: Lemma A2 orbit counts and Pieri branching ==")
    for r, expected in ((2, 3), (3, 16), (4, 131)):
        got = n_orbits_formula(r)
        assert got == expected
        print(f"  r={r}: orbit formula = {got}")

    for d in (6, 7, 8):
        o3 = sorted(orbits(d, 3))
        assert len(o3) == 16
        mults = pieri_tensor_end(d, 3)
        w0 = (0,) * d
        w2 = (2,) + (0,) * (d - 2) + (-2,)
        w3 = (3,) + (0,) * (d - 2) + (-3,)
        assert mults[w0] == 6 and mults[w2] == 9 and mults[w3] == 1
        assert mults[w0] + mults[w2] + mults[w3] == len(o3) == 16
        print(f"  d={d}, r=3: orbits={len(o3)}, Pieri(0, pi_2, pi_3)=(6, 9, 1), sum=16")

    o4 = sorted(orbits(6, 4))
    assert len(o4) == 131
    by_type = Counter()
    sizes_by_type = {}
    for left, _ in o4:
        sig = tuple(sorted(Counter(left).values(), reverse=True))
        sz = perm(6, 1 + max(left))
        by_type[sig] += 1
        assert sizes_by_type.setdefault(sig, sz) == sz
    expected_table = {
        (4,): (1, 6),
        (3, 1): (16, 30),
        (2, 2): (18, 30),
        (2, 1, 1): (72, 120),
        (1, 1, 1, 1): (24, 360),
    }
    total_pairs = 0
    for sig in ((4,), (3, 1), (2, 2), (2, 1, 1), (1, 1, 1, 1)):
        exp_cnt, exp_sz = expected_table[sig]
        assert by_type[sig] == exp_cnt and sizes_by_type[sig] == exp_sz
        total_pairs += exp_cnt * exp_sz
        print(f"  d=6, r=4 type {sig}: {exp_cnt} orbits x {exp_sz} = {exp_cnt * exp_sz}")
    assert total_pairs == 18306

    mults4 = pieri_tensor_end(6, 4)
    assert mults4[(0, 0, 0, 0, 0, 0)] == 24
    assert mults4[(2, 0, 0, 0, 0, -2)] == 72
    assert mults4[(3, 0, 0, 0, 0, -3)] == 16
    print("  d=6, r=4: Pieri(0, pi_2, pi_3)=(24, 72, 16)")
    print("PASS  Part 2 orbit counts and Pieri branching")


# ------------------------------ Shared exact cyclotomic & Bareiss routines
TAO = tuple(
    tuple(map(int, s))
    for s in ("000000", "001122", "010221", "012012", "022101", "021210")
)
CYCLO = {3: (1, 1, 1), 6: (1, -1, 1), 7: (1,) * 7, 8: (1, 0, 0, 0, 1)}


def rational_cyclo(hist):
    """Exact reduction of sum_e hist[e] * zeta_m^e modulo Phi_m(x); asserts rational."""
    f = CYCLO[len(hist)]
    hist = list(hist)
    while len(hist) >= len(f):
        z = hist[-1]
        for i, a in enumerate(reversed(f), 1):
            hist[-i] -= a * z
        assert hist.pop() == 0
    assert not any(hist[1:]), hist
    return hist[0]


def interaction(O, P):
    x, y = O
    a, b = P
    tab = [[0] * (1 + max(a)) for _ in range(1 + max(x))]
    for i, j in zip(x, a):
        tab[i][j] += 1
    for i, j in zip(y, b):
        tab[i][j] -= 1
    assert all(sum(row) == 0 for row in tab) and all(sum(col) == 0 for col in zip(*tab))
    return min(tuple(sorted(zip(*rows))) for rows in permutations(tab))


def gram_exact(d, r, tao=False):
    mod = 3 if tao else d
    exps = TAO if tao else [[i * j for j in range(d)] for i in range(d)]
    # Exact unitarity check: rows of (1/sqrt(d)) * zeta^{exps} are orthonormal
    for i in range(d):
        for j in range(d):
            hist = [0] * mod
            for k in range(d):
                hist[(exps[i][k] - exps[j][k]) % mod] += 1
            assert rational_cyclo(hist) == d * int(i == j)

    @lru_cache(None)
    def entry(C):
        hist = [0] * mod

        def labels(s):
            if tao:
                return list(permutations(range(d), s))
            return [(0,) + x for x in permutations(range(1, d), s - 1)]

        rows = labels(len(C[0]))
        cols = labels(len(C))
        terms = [(i, j, m) for j, col in enumerate(C) for i, m in enumerate(col) if m]
        for u in rows:
            for v in cols:
                e = sum(m * exps[u[i]][v[j]] for i, j, m in terms)
                hist[e % mod] += 1
        return rational_cyclo(hist) * (1 if tao else d * d)

    O = sorted(orbits(d, r))
    D = [perm(d, 1 + max(i)) for i, _ in O]
    # Compute both triangles independently and verify exact reality and symmetry
    A = [[entry(interaction(o, p)) for p in O] for o in O]
    assert all(A[i][j] == A[j][i] for i in range(len(O)) for j in range(len(O)))
    return O, D, A


def shift_mat(A, D, scalar, diag):
    return [
        [scalar * a + (i == j) * diag * D[i] for j, a in enumerate(row)]
        for i, row in enumerate(A)
    ]


def psd_bareiss(A):
    """Return rank if symmetric integer matrix A is PSD, else None.

    Uses Bareiss fraction-free Schur elimination with exact divisibility checks.
    A zero pivot is accepted only when the entire remaining row is identically zero.
    """
    B = [row[:] for row in A]
    previous = 1
    n = len(B)
    assert all(B[i][j] == B[j][i] for i in range(n) for j in range(i))
    rank = 0
    for k in range(n):
        pivot = B[k][k]
        if pivot < 0:
            return None
        if pivot == 0:
            if any(B[k][k + 1 :]):
                return None
            continue
        rank += 1
        for i in range(k + 1, n):
            for j in range(i, n):
                q, rem = divmod(pivot * B[i][j] - B[k][i] * B[k][j], previous)
                assert rem == 0
                B[i][j] = q
        previous = pivot
    return rank


def mat_mul(A, B):
    cols = list(zip(*B))
    return [[sum(x * y for x, y in zip(row, col)) for col in cols] for row in A]


def mat_trace(A):
    return sum(row[i] for i, row in enumerate(A))


def rank_exact(C):
    """Exact rank over Q via integer elimination with row-gcd rescaling."""
    B = [row[:] for row in C]
    k = 0
    for j in range(len(B[0])):
        p = next((i for i in range(k, len(B)) if B[i][j]), None)
        if p is None:
            continue
        B[p], B[k] = B[k], B[p]
        r = B[k]
        for i in range(k + 1, len(B)):
            row = B[i]
            if row[j]:
                tail = [r[j] * a - row[j] * b for a, b in zip(row[j + 1 :], r[j + 1 :])]
                g = gcd(*tail) or 1
                row[j:] = [0] + [a // g for a in tail]
        k += 1
    return k


def degree3_spectrum(d, A, D):
    h = lcm(*D)
    s = h * d**3
    U = [[a * (h // D[i]) for a in row] for i, row in enumerate(A)]
    ones = [1] * 16
    roots = [s, -s // d, 4 * s // (d * d)]
    factors = [shift_mat(U, ones, 1, -t) for t in roots]
    P = mat_mul(mat_mul(factors[0], factors[1]), factors[2])
    assert not any(map(any, P))
    for j, m in enumerate((6, 9, 1)):
        v, w = (j + 1) % 3, (j + 2) % 3
        assert mat_trace(mat_mul(factors[v], factors[w])) == m * (roots[j] - roots[v]) * (
            roots[j] - roots[w]
        )
    return [(F(t, s), m) for t, m in zip(roots, (6, 9, 1))]


def part3_theorem_a_concrete():
    print("== Part 3: Theorem A concrete exact spectra (r = 3) ==")
    # Verify M x M inequivalence of F_6 and Tao's S_6 via 2x2 cross-ratios (mod 6)
    f6_cr = {((i * k - i * l - j * k + j * l) % 6) for i in range(6) for j in range(6) for k in range(6) for l in range(6)}
    s6_cr = {((2 * (TAO[i][k] - TAO[i][l] - TAO[j][k] + TAO[j][l])) % 6) for i in range(6) for j in range(6) for k in range(6) for l in range(6)}
    assert 1 in f6_cr and 5 in f6_cr
    assert s6_cr == {0, 2, 4}
    print(f"  Cross-ratios mod 6: F6 has {sorted(f6_cr)} (order 6), Tao S6 has {sorted(s6_cr)} (order 3) => M x M inequivalent")

    f6_ref = None
    for d, tao in ((6, False), (6, True), (7, False), (8, False)):
        name = "Tao S6" if tao else f"F{d}"
        O, D, A = gram_exact(d, 3, tao=tao)
        assert len(O) == 16
        if d == 6:
            if tao:
                assert A == f6_ref
                print("  F6 and Tao S6 have identical 16x16 Gram matrix A = 6^3 G at r=3")
            else:
                f6_ref = A
        spec = degree3_spectrum(d, A, D)
        assert psd_bareiss(shift_mat(A, D, d, d**3)) == 7
        assert psd_bareiss(shift_mat(A, D, d + 1, d**3)) is None
        print(f"  {name}: orbits={len(O)}, pairs={sum(D)}, spectrum={spec}, PSD(T+I/{d}) rank=7, PSD(T+I/{d+1})=rejected")
    print("PASS  Part 3 concrete r=3 exact spectra")


def part4_theorem_b():
    print("== Part 4: Theorem B exact certification (d = 6, H = F6, r = 4) ==")
    O, D, A = gram_exact(6, 4)
    assert len(O) == 131 and sum(D) == 18306
    X = shift_mat(A, D, 6, 6**4)
    h = sha256()
    for row in X:
        h.update(struct.pack(f"<{len(row)}q", *row))
    digest = h.hexdigest()
    assert digest == "07b9be8de9b912b459fbd185c86f7d4137530e8849eac2bfb3608193bbd5c5c5"
    max_abs_x = max(abs(val) for row in X for val in row)
    rank = psd_bareiss(X)
    assert rank == 59
    nullity = len(O) - rank
    assert nullity == 72
    print(f"  dim E_4^M = {len(O)}, pairs = {sum(D)}, max|X| = {max_abs_x}")
    print(f"  X = 6A + 6^4 D (int64 LE) SHA-256 = {digest}")
    print(f"  Bareiss PSD check: rank = {rank}, nullity = {nullity} (all remainders 0)")

    # Complete exact spectrum of D^{-1/2} G D^{-1/2}
    rational_roots = [F(1), F(-1, 6), F(1, 9), F(1, 90), F(2, 135), F(1, 18)]
    mult = {
        x: len(O) - rank_exact(shift_mat(A, D, x.denominator, -1296 * x.numerator))
        for x in rational_roots
    }
    expected_mult = {F(1): 24, F(-1, 6): 72, F(1, 9): 16, F(1, 90): 4, F(2, 135): 9, F(1, 18): 4}
    assert mult == expected_mult and sum(mult.values()) == 129
    print(f"  Rational eigenvalues (sum of mult = 129): { {str(k): v for k, v in mult.items()} }")

    # Isolate remaining 2-dim factor on pi_4 inside End(Sym^4 C^6)^M
    types = [tuple(sorted(Counter(l).values(), reverse=True)) for l, _ in O]
    parts = sorted(set(types))
    L = {p: 24 // prod(factorial(i) for i in p) for p in parts}
    T = [
        [
            F(L[types[i]] * sum(x for j, x in enumerate(A[i]) if types[j] == b), 1296 * D[i] * L[b])
            for b in parts
        ]
        for i in range(len(O))
    ]
    C = [T[types.index(a)] for a in parts]
    assert len(C) == 5 and all(T[i] == C[parts.index(a)] for i, a in enumerate(types))
    lower_roots = rational_roots[:3]
    assert all((1080 * y).denominator == 1 for row in C for y in row)
    for x in lower_roots:
        assert (
            rank_exact(shift_mat([[int(1080 * y) for y in row] for row in C], [1] * 5, 1, -int(1080 * x)))
            == 4
        )
    tr = mat_trace(C) - sum(lower_roots)
    tr2 = mat_trace(mat_mul(C, C)) - sum(x * x for x in lower_roots)
    det = (tr * tr - tr2) / 2
    assert tr == F(-19, 360) and det == F(-1, 270)
    disc_num = 19 * 19 + 4 * 4 * 360 // 3
    assert disc_num == 2281
    assert tr * tr - 4 * det == F(2281, 360 * 360)
    # Integer proof that (-19 - sqrt(2281)) / 720 > -1/6 = -120 / 720
    assert 2281 < 101 * 101
    print("  Quadratic factor on V~_{pi_4}: x^2 + (19/360)x - 1/270")
    print("  Roots: (-19 +/- sqrt(2281))/720; 2281 < 101^2 = 10201 => min root > -120/720 = -1/6")
    print("PASS  Part 4 Theorem B exact certification")
    return O, D, A


# --------------------------- Part 5: Eisenstein weight-10 separation witness
def eis_times(x, y, j):
    """Multiply (x + y*z) by z^j where z = exp(i*pi/3), z^2 = z - 1."""
    for _ in range(j % 6):
        x, y = -y, x + y
    return x, y


def trace_sym_eisenstein(E, k):
    @lru_cache(None)
    def coeff(a):
        if not a:
            return {(): (1, 0)}
        out = {}
        for b, (x, y) in coeff(a[:-1]).items():
            for i in range(6):
                c = tuple(sorted(b + (i,)))
                u, v = out.get(c, (0, 0))
                w, z = eis_times(x, y, E[a[-1]][i])
                out[c] = (u + w, v + z)
        return out

    def signature(a):
        return tuple(sorted(Counter(a).values()))

    sigs = {a: signature(a) for a in combinations_with_replacement(range(6), k)}
    counts = Counter(sigs.values())
    same = Counter()
    for a, t in sigs.items():
        for b, (x, y) in coeff(a).items():
            if sigs[b] == t:
                same[t] += x * x + x * y + y * y
    return sum(F(same[t], counts[t] * 6**k) for t in counts)


def part5_weight10_witness():
    print("== Part 5: Weight-10 H-dependence witness at d = 6 (Eisenstein arithmetic) ==")
    f6_exp = [[i * j for j in range(6)] for i in range(6)]
    s6_exp = [[2 * x for x in row] for row in TAO]
    results = {}
    for name, E in (("F6", f6_exp), ("Tao S6", s6_exp)):
        prev = F(1)
        row = {}
        for k in range(1, 6):
            t = trace_sym_eisenstein(E, k)
            pi_tr = t - prev
            row[k] = (t, pi_tr)
            print(f"  {name}, k={k}: Sym trace = {t}, pi_{k} trace = {pi_tr}")
            prev = t
        results[name] = row

    for k, expected in ((1, F(0)), (2, F(-1, 6)), (3, F(1, 9))):
        assert results["F6"][k][1] == expected
        assert results["Tao S6"][k][1] == expected
    assert results["F6"][4][1] == F(-19, 360)
    assert results["Tao S6"][4][1] == F(-5, 72)
    assert results["F6"][4][1] != results["Tao S6"][4][1]
    assert results["F6"][5][1] == F(-1, 30)
    assert results["Tao S6"][5][1] == F(1, 36)
    assert results["F6"][5][1] != results["Tao S6"][5][1]
    print("  Agreement for k=1,2,3; F6 k=4 matches Part 4 trace (-19/360); strict separation at k=5 (-1/30 vs 1/36)")
    print("PASS  Part 5 weight-10 H-dependence witness")


# ---------------------------------------------- Part 6: negative controls
def part6_controls(D, A):
    print("== Part 6: Exact negative controls ==")
    # Control 1: non-flat unitary I_3 tensor F_2 in U(6)
    p3 = lambda t: shifted_jacobi(6, 3, t)
    val = F(2 * p3(F(1, 2)) + 4 * p3(0), p3(1) + 5 * p3(0))
    assert val == F(-1, 5) < F(-1, 6)
    print(f"  CONTROL-REJECTED  I_3 tensor F_2 on pi_3: {val} < -1/6")

    # Control 2: stricter threshold T_{F6} >= -I/7 at r = 3 and r = 4
    _, D3, A3 = gram_exact(6, 3)
    assert psd_bareiss(shift_mat(A3, D3, 7, 6**3)) is None
    print("  CONTROL-REJECTED  F6, r=3: T >= -I/7 rejected")
    strict4 = psd_bareiss(shift_mat(A, D, 7, 6**4))
    assert strict4 is None
    print("  CONTROL-REJECTED  F6, r=4: T >= -I/7 rejected")

    # Control 3: indefinite 2x2 matrices
    assert psd_bareiss([[1, 2], [2, 1]]) is None
    assert psd_bareiss([[0, 1], [1, 0]]) is None
    print("  CONTROL-REJECTED  indefinite matrices [[1,2],[2,1]] and [[0,1],[1,0]] rejected")
    print("PASS  Part 6 exact negative controls")

    if FAIL_CONTROL:
        assert strict4 is not None, "stricter bound T_F6 >= -I/7 failed at r=4 as expected"


def main():
    part1_symbolic_jacobi()
    part2_orbits_and_pieri()
    part3_theorem_a_concrete()
    _, D4, A4 = part4_theorem_b()
    part5_weight10_witness()
    part6_controls(D4, A4)
    print("SUMMARY: ALL PASS")


if __name__ == "__main__":
    main()
