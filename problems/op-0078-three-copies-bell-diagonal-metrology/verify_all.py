#!/usr/bin/env python3
"""Exact verifier for proof.md (OP-0078: three copies are enough for Bell-diagonal states).

Run:  python3 -I -B verify_all.py          exit code 0 iff every check passes.
Python 3 standard library only. All arithmetic uses integers or Fractions; no float enters a check.

Notation (proof.md): q=(q0,q1,q2,q3) are the weights of I,X,Y,Z, sorted q0>=q1>=q2>=q3.
A string is t=(a,b,c), the numbers of X,Y,Z.  h(x,y)=xy/(x+y).
s+_t (s-_t) = 2*sum h(mu(s),mu(sk)) over s commuting (anticommuting) with k.
C_t = c1^a c2^b c3^c,  c_k = 2(q0+q_k)-1.   g+_t = 1+C_t-2s+_t.   t is useful iff 2 s+_t < C_t.
"""
import random
import sys
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import product
from math import factorial, lcm
from multiprocessing import cpu_count, get_context

D = 2**24            # box corners are integers over D
Y0 = D // 64         # smallest weight in the computer-assisted region
LEX = 7              # strings up to this length are evaluated exactly
BLK = 7              # one factor in the composition bound has length 1 or BLK..LEX
NMAX = 30            # a box that is still open at this length is split
NPASS = 0


def check(name, ok):
    global NPASS
    if not ok:
        print("FAIL", name)
        sys.exit(1)
    NPASS += 1
    print("PASS %2d  %s" % (NPASS, name), flush=True)


# ------------------------------------------------------------------ s+ and s- for integer weights
@lru_cache(None)
def multinomials(m):
    out = []
    for i in range(m + 1):
        for j in range(m - i + 1):
            for l in range(m - i - j + 1):
                o = m - i - j - l
                out.append((i, j, l, o, (l + o) % 2,
                            factorial(m) // (factorial(i) * factorial(j) * factorial(l) * factorial(o))))
    return out


def block(q, k, m):
    """m sites that carry Pauli k: for each parity, {(mu(s), mu(sk)): multiplicity}"""
    b, c = [t for t in (1, 2, 3) if t != k]
    P0, Pk, Pb, Pc = [[v**e for e in range(m + 1)] for v in (q[0], q[k], q[b], q[c])]
    out = ({}, {})
    for i, j, l, o, p, mult in multinomials(m):
        key = (P0[i] * Pk[j] * Pb[l] * Pc[o], Pk[i] * P0[j] * Pc[l] * Pb[o])
        out[p][key] = out[p].get(key, 0) + mult
    return out


def table(q, t):
    A = ({(1, 1): 1}, {})
    for k, m in zip((1, 2, 3), t):
        if m:
            B, N = block(q, k, m), ({}, {})
            for p, w in product((0, 1), repeat=2):
                T = N[p ^ w]
                for (x, y), a in A[p].items():
                    for (u, v), b in B[w].items():
                        key = (x * u, y * v)
                        T[key] = T.get(key, 0) + a * b
            A = N
    return A


def s_down(q, t):
    """integers <= s+_t(q), s-_t(q), for nonnegative integer weights q (not normalized)"""
    return tuple(2 * sum(m * x * y // (x + y) for (x, y), m in T.items() if x + y) for T in table(q, t))


def s_up(q, t):
    """integer >= s+_t(q)"""
    return 2 * sum(-(-m * x * y // (x + y)) for (x, y), m in table(q, t)[0].items() if x + y)


def s_exact(q, t):
    return tuple(2 * sum((Fr(m * x * y, x + y) for (x, y), m in T.items() if x + y), Fr(0)) for T in table(q, t))


# ------------------------------------------------------------------ certificate for one box
def test_box(box, free=3):
    """box = (x-,x+,y-,y+,z-,z+), integers over D, for x=q0, y=q3, z=q2; q1=1-x-y-z.
    'out'    : no point of the box has y<=z<=q1<=x
    'useful' : Z, ZZ or ZZZ (length <= free) is useful on the whole box
    n        : at every point of the box: if all strings of length <= free are useless, all strings
               are useless; the search over strings without deletable block closed at length n
    None     : no conclusion, the box must be split"""
    xl, xu, yl, yu, zl, zu = box
    a_min, a_max = D - xu - yu - zu, D - xl - yl - zl
    if yl > zu or a_max < zl or a_min > xu:
        return "out"
    lo, up = (xl, max(a_min, zl), zl, yl), (xu, min(a_max, xu), zu, yu)
    cu = (D - 2 * (yl + zl), 2 * (xu + zu) - D, 2 * (xu + yu) - D)      # upper bounds of c1,c2,c3
    if min(cu) <= 0:
        return None
    c3 = 2 * (xl + yl) - D
    if c3 > 0 and any(c3**m > 2 * s_up(up, (0, 0, m)) for m in range(1, free + 1)):
        return "useful"
    P, M, deletable, layer = {}, {}, [], [(0, 0, 0)]
    for n in range(1, NMAX + 1):
        new = {tuple(t[i] + (i == k) for i in range(3)) for t in layer for k in range(3)}
        new = sorted(t for t in new if not any(d[0] <= t[0] and d[1] <= t[1] and d[2] <= t[2] for d in deletable))
        layer = []
        parts = [(u, P[u], M[u]) for u in P if BLK <= sum(u) <= LEX or sum(u) == 1]
        for t in new:
            C = cu[0]**t[0] * cu[1]**t[1] * cu[2]**t[2]
            sp = sm = 0
            t0, t1, t2 = t
            for (u0, u1, u2), pu, mu in parts:                           # Lemma 2, both signs
                if u0 <= t0 and u1 <= t1 and u2 <= t2:
                    v = (t0 - u0, t1 - u1, t2 - u2)
                    if v in P:
                        pv, mv = P[v], M[v]
                        sp = max(sp, pu * pv + mu * mv)
                        if sp >= C:
                            break
                        sm = max(sm, pu * mv + mu * pv)
            if sp < C and (n <= LEX or 2 * sp < C):
                sp, sm = s_down(lo, t)
            if sp >= C:
                deletable.append(t)
            elif n <= free or 2 * sp >= C:
                layer.append(t)
                P[t], M[t] = sp, sm
            else:
                return None
        if not layer:
            return n
    return None


def split(box):
    xl, xu, yl, yu, zl, zu = box
    w = (10 * (xu - xl) * yl * zl, (yu - yl) * zl * D, (zu - zl) * yl * D)
    i = w.index(max(w))
    a, b = box[2 * i], box[2 * i + 1]
    if (b - a) % 2 or a == b:
        raise ArithmeticError("grid exhausted")
    lower, upper = list(box), list(box)
    lower[2 * i + 1] = upper[2 * i] = (a + b) // 2
    return tuple(lower), tuple(upper)


def volume(b):
    return (b[1] - b[0]) * (b[3] - b[2]) * (b[5] - b[4])


def leaves(box):
    out, stack = [], [box]
    while stack:
        b = stack.pop()
        r = test_box(b)
        if r is None:
            stack.extend(split(b))
        else:
            out.append((b, r))
    return out


ROOT = (D // 2, 3 * D // 4, Y0, Y0 + D // 4, Y0, Y0 + D // 4)


def covers(root, found):
    """leaves lie in the root, are pairwise disjoint (up to faces) and fill its volume"""
    bs = [b for b, _ in found]
    if any(b[i] < root[i] or b[i + 1] > root[i + 1] or b[i] >= b[i + 1] for b in bs for i in (0, 2, 4)):
        return False
    if sum(map(volume, bs)) != volume(root):
        return False
    bs.sort()
    for i, b in enumerate(bs):
        for e in bs[i + 1:]:
            if e[0] >= b[1]:
                break
            if e[2] < b[3] and b[2] < e[3] and e[4] < b[5] and b[4] < e[5]:
                return False
    return True


# ------------------------------------------------------------------ helpers for the exact tests
def ints(q):
    q = [Fr(x) for x in q]
    d = lcm(*[x.denominator for x in q])
    return [int(x * d) for x in q], d


def gains(q, t):
    """exact (g+, g-) by the fast formula, for any order of the weights"""
    Q, d = ints(q)
    n = sum(t)
    sp, sm = [x / d**n for x in s_exact(Q, t)]
    C = Fr(1)
    for k in (1, 2, 3):
        C *= (2 * (Fr(q[0]) + Fr(q[k])) - 1)**t[k - 1]
    return 1 + C - 2 * sp, 1 - C - 2 * sm


def gains_brute(q, t):
    """exact (g+, g-) directly from the definition in PROBLEM.md, by listing all 4^n strings"""
    k = [1] * t[0] + [2] * t[1] + [3] * t[2]
    g = [Fr(0), Fr(0)]
    for s in product(range(4), repeat=len(k)):
        x = y = Fr(1)
        p = 0
        for a, b in zip(s, k):
            x *= q[a]
            y *= q[a ^ b if a and b and a != b else (b if a == 0 else 0 if a == b else a)]
            p ^= int(a != 0 and a != b)
        if x + y:
            g[p] += (x - y)**2 / (x + y)
    return tuple(g)


def strings(n):
    return [(a, b, n - a - b) for a in range(n + 1) for b in range(n - a + 1)]


def werner(p):
    return [(1 + 3 * Fr(p)) / 4] + [(1 - Fr(p)) / 4] * 3


def useful(q, n):
    return any(max(gains(q, t)) > 1 for t in strings(n))


def dense_FQ(q, n, A, B):
    """F_Q of rho^(x)n from the spectral definition; A, B integer matrices (real), index a*2^n+b"""
    bell = [[1, 0, 0, 1], [0, 1, 1, 0], [0, -1, 1, 0], [1, 0, 0, -1]]
    N, vec, lam = 2**n, [], []
    for s in product(range(4), repeat=n):
        l, v = Fr(1), []
        for i in s:
            l *= q[i]
        for a, b in product(range(N), repeat=2):
            e = 1
            for r in range(n):
                e *= bell[s[r]][2 * (a >> (n - 1 - r) & 1) + (b >> (n - 1 - r) & 1)]
            v.append(e)
        vec.append(v)
        lam.append(l)
    F = Fr(0)
    for v, l in zip(vec, lam):
        w = [sum(A[a][c] * v[c * N + b] + B[b][c] * v[a * N + c] for c in range(N)) for a in range(N) for b in range(N)]
        for u, m in zip(vec, lam):
            if l + m:
                F += 2 * (l - m)**2 / (l + m) * Fr(sum(x * y for x, y in zip(u, w))**2, 4**n)
    return F


def kron(A, B):
    return [[a * b for a in r for b in t] for r in A for t in B]


def poly_zero(f, degree, nvar):
    """a polynomial of degree <= degree in each variable that vanishes on this grid is zero"""
    return all(f(*[Fr(v) for v in p]) == 0 for p in product(range(degree + 1), repeat=nvar))


def candidate(q, t):
    """is (q,t) a counterexample to the theorem?"""
    return sum(t) > 3 and min(q) >= 0 and sum(q) == 1 and not any(useful(q, n) for n in (1, 2, 3)) \
        and max(gains(q, t)) > 1


def main():
    rng = random.Random(78)

    def rnd():
        w = sorted((rng.randint(1, 60) for _ in range(4)), reverse=True)
        return [Fr(x, sum(w)) for x in w]

    print("A. Formulas (exact)")
    I2, X, Z = [[1, 0], [0, 1]], [[0, 1], [1, 0]], [[1, 0], [0, -1]]
    ok = True
    for q in ([Fr(6, 10), Fr(25, 100), Fr(1, 10), Fr(5, 100)], werner("3/5")):
        for sg in (1, -1):
            for n, M, t in ((1, X, (1, 0, 0)), (1, Z, (0, 0, 1)), (2, kron(X, Z), (1, 0, 1)),
                            (2, kron(Z, Z), (0, 0, 2)), (2, kron(I2, Z), (0, 0, 1))):
                ok &= dense_FQ(q, n, M, [[sg * v for v in r] for r in M]) == 8 * gains(q, t)[sg < 0]
    check("Theorem 0: F_Q from the spectral definition equals 8 g+ or 8 g- (1 and 2 copies)", ok)
    check("Lemma 1: 1+C-2s+ and 1-C-2s- equal g+ and g- of PROBLEM.md, all strings of length <= 4, 3 states",
          all(gains(q, t) == gains_brute(q, t) for q in (rnd(), rnd(), rnd()) for n in (1, 2, 3, 4) for t in strings(n)))
    ok = True
    for _ in range(40):
        Q = [rng.randint(1, 50) for _ in range(4)]
        t, u = rng.choice(strings(rng.randint(1, 3))), rng.choice(strings(rng.randint(1, 3)))
        (a, b), (c, d) = s_exact(Q, t), s_exact(Q, u)
        e = s_exact(Q, tuple(map(sum, zip(t, u))))
        ok &= e[0] >= a * c + b * d and e[1] >= a * d + b * c
        R = [x + rng.randint(0, 5) for x in Q]
        f = s_exact(R, t)
        ok &= f[0] >= a and f[1] >= b
    check("Lemmas 2 and 3: composition bound and monotonicity on 40 random exact samples", ok)
    # Lemma 2, cleared of denominators: (x+y)(u+v)[(vx+uy)+(ux+vy)] - 4(ux+vy)(vx+uy) = [(ux+vy)-(vx+uy)]^2
    check("Lemma 2: polynomial identity behind the harmonic inequality",
          poly_zero(lambda x, y, u, v: ((x + y) * (u + v))**2 - 4 * (u * x + v * y) * (v * x + u * y)
                    - ((u - v) * (x - y))**2, 4, 4))

    print("B. Small weight q3 <= 1/64 (Lemma 4)")
    H = Fr(1, 2)
    check("identity (i):   2x q1-(x+q1)(d+q1) = S/2-S^2-2d^2-2dS,  x=1/2+d, q1=1/2-d-S",
          poly_zero(lambda d, S: 2 * (H + d) * (H - d - S) - (1 - S) * (H - S) - (S / 2 - S * S - 2 * d * d - 2 * d * S), 3, 2))
    check("identity (ii):  z-4(z+3/64)^2 = 4(z-1/64)(9/64-z)",
          poly_zero(lambda z: z - 4 * (z + Fr(3, 64))**2 - 4 * (z - Fr(1, 64)) * (Fr(9, 64) - z), 3, 1))
    check("identity (iii): 2xz-(x+z)(d+z) = z/2-z^2-d/2-d^2",
          poly_zero(lambda d, z: 2 * (H + d) * z - (H + d + z) * (d + z) - (z / 2 - z * z - d / 2 - d * d), 3, 2))
    y0, d0, z0 = Fr(1, 64), Fr(3, 64), Fr(9, 64)
    check("end values: 1/4-(31/2)/64 > 0 and z/2-z^2-d/2-d^2 > 0 at z=9/64, d=3/64",
          Fr(1, 4) - Fr(31, 2) * y0 > 0 and z0 / 2 - z0**2 - d0 / 2 - d0**2 > 0)
    ok, cnt, one = True, 0, 0
    for i, j, l in product(range(1, 9), range(1, 13), range(0, 40)):
        y, d, z = Fr(i, 512), Fr(3 * i * j, 512 * 12), Fr(i, 512) + Fr(l, 160)
        q = (H + d, H - d - y - z, z, y)
        if q[1] < z:
            continue
        cnt += 1
        Q, m = ints(q)
        cost = lambda t: s_exact(Q, t)[0] / m**sum(t) / ((1 - 2 * (y + z))**t[0] * (2 * (d + z))**t[1] * (2 * (d + y))**t[2])
        ok &= cost((1, 0, 0)) >= 1 and cost((0, 0, 2)) >= 1 and max(cost((0, 1, 0)), cost((0, 2, 0))) >= 1
        if 2 * cost((0, 0, 1)) >= 1:
            one += 1
            ok &= 2 * cost((0, 1, 0)) >= 1 and 2 * cost((0, 1, 1)) >= 1
    check("Lemma 4 (a)-(c) on %d exact sample states, (d)-(e) on the %d of them that are useless with 1 copy" % (cnt, one),
          ok and one > 1000)

    print("C. Computer-assisted region q3 >= 1/64 (Lemma 5)")
    first = [ROOT]
    while len(first) < 256:
        first = [c for b in first for c in split(b)]
    with get_context("spawn").Pool(min(6, cpu_count())) as pool:   # small jobs, < 50 MB each
        found = [x for part in pool.imap(leaves, first, chunksize=1) for x in part]
    kinds = [r for _, r in found]
    closed = [r for r in kinds if isinstance(r, int)]
    print("         %d boxes: %d outside, %d useful with <= 3 copies, %d closed (longest search: length %d)"
          % (len(found), kinds.count("out"), kinds.count("useful"), len(closed), max(closed)))
    check("every box of the partition is certified", all(r in ("out", "useful") or isinstance(r, int) for r in kinds))
    check("the boxes are disjoint and fill [1/2,3/4] x [1/64,17/64]^2 exactly", covers(ROOT, found))

    print("D. Three is optimal (exact)")
    w = werner("0.62")
    check("Werner p=0.62: useless with 1 and 2 copies, useful with 3",
          not useful(w, 1) and not useful(w, 2) and useful(w, 3))

    print("E. Negative controls (each false claim must be rejected)")
    pt = lambda q: tuple(v for x in (q[0], q[3], q[2]) for v in (int(x * D), int(x * D)))
    check("rejected: 'two copies are enough' at the Werner point p=0.62", test_box(pt(w), free=2) is None)
    check("rejected: 'one copy is enough' at the Werner point p=0.635", test_box(pt(werner("0.635")), free=1) is None)
    check("accepted: both points with three copies",
          test_box(pt(w)) == "useful" and test_box(pt(werner("0.635"))) == "useful")
    check("rejected: the undivided root box", test_box(ROOT) is None)
    check("rejected: partition with one box removed", not covers(ROOT, found[1:]))
    check("rejected: partition with one box doubled", not covers(ROOT, found + found[:1]))
    b, r = max(found, key=lambda x: volume(x[0]))
    check("rejected: partition with one shrunken box",
          not covers(ROOT, [(b[:1] + (b[1] - 1,) + b[2:], r)] + [x for x in found if x[0] != b]))
    bad = [H + Fr(3, 16), H - Fr(5, 16), Fr(1, 16), Fr(1, 16)]
    Q, m = ints(bad)
    check("rejected: Lemma 4 with 1/64 replaced by 1/16 (ZZ is not deletable at q3=1/16, d=3/16)",
          s_exact(Q, (0, 0, 2))[0] / m**2 < (2 * (bad[0] + bad[3]) - 1)**2)
    check("rejected: reversed harmonic inequality",
          s_exact([5, 3, 2, 1], (0, 0, 2))[0] > sum(v * v for v in s_exact([5, 3, 2, 1], (0, 0, 1))))
    for name, q, t in (("Werner p=0.62, ZZZZ", w, (0, 0, 4)), ("Werner p=0.61, ZZZZZ", werner("0.61"), (0, 0, 5)),
                       ("(0.7,0.1,0.1,0.1), ZZZZ", [Fr(7, 10)] + [Fr(1, 10)] * 3, (0, 0, 4)),
                       ("(0.68,0.15,0.10,0.07), XZZZ", [Fr(x, 100) for x in (68, 15, 10, 7)], (1, 0, 3))):
        check("rejected as counterexample: " + name, not candidate(q, t))
    print("ALL %d CHECKS PASSED." % NPASS)


if __name__ == "__main__":
    main()
