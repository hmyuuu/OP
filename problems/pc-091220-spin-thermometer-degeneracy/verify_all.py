#!/usr/bin/env python3
"""Exact verifier for proof.md (PC-91220). Standard library, integers and Fractions only, one thread.

Part A  finite arithmetic that the proof uses (table for 6<=n<=10, tail for n>=11).
Part B  every lemma tested exactly on explicit Hamiltonians.
Part C  sharpness, uniqueness of the maximizer, independent complete search for N<=5.
Part D  negative controls: each one must be REJECTED by the same checking functions.
"""
import random
import sys
from fractions import Fraction as Fr
from itertools import combinations
from math import comb

NCHECK = 0


def ok(cond, msg):
    global NCHECK
    if not cond:
        print("FAIL:", msg)
        sys.exit(1)
    NCHECK += 1


def rejected(cond, msg):
    """A negative control: the tested claim must be false."""
    ok(not cond, "negative control was accepted: " + msg)
    print("  rejected as required:", msg)


# ---------------------------------------------------------------- Part A
def e_weight(n, s):
    """Lemma 3 bound for E_X, X = {S,S^c}, |S| = s."""
    return sum(2 ** (m - 2) for m in (s, n - s) if m >= 2)


def sum_e_bound(n, size, half=True, mantel=False):
    """Largest possible sum of e_weight over a family of `size` cuts, given the level capacities."""
    total, left, prev = 0, size, None
    for s in range(1, n // 2 + 1):
        cap = comb(n, s) if 2 * s != n else comb(n, s) // 2
        if s == 2 and mantel:
            cap = n * n // 4
        w = e_weight(n, s) if half else sum(2 ** (m - 1) - 1 for m in (s, n - s))
        ok(prev is None or w <= prev, "weights decrease with s")
        prev = w
        take = min(cap, left)
        total += take * w
        left -= take
    return total, left


def need_even(n):
    """Step 3: forced size of the even class once it contains a cut that is not a single point."""
    if n == 6:
        return 2 ** (n - 4) + n - 2
    return 3 * 2 ** (n - 5) + n - 3


def small_even_max(n, mantel=True, tmin=2, tmax=None):
    """Bound for an even class made of 1- and 2-point cuts only, over even |T|=t in [tmin,tmax]."""
    p = (lambda m: m * m // 4) if mantel else (lambda m: m * (m - 1) // 2)
    return max(n - t + p(t) + p(n - t) for t in range(tmin, (tmax or n) + 1, 2))


def table_row(n, drop=0, **kw):
    """Return (closed?, data). closed? is the strict inequality |F0|max < need_even(n).
    drop=0: |F|=2^(n-2)+n-1 (upper bound).  drop=1: |F|=2^(n-2)+n-2 (equality case)."""
    size = 2 ** (n - 2) + n - 1 - drop
    G = 2 ** (n - 1)
    sigma, left = sum_e_bound(n, size, **kw)
    if left:
        return True, (size, sigma, None, None, None)
    al, tau = Fr(size, G), Fr(2 * sigma, G * G)
    q = (al ** 3 - tau) / (al * (1 - al))
    f0 = (al - q) / 2 * G
    need = need_even(n) - drop
    return (al ** 3 > tau and f0 < need), (size, sigma, q, f0, need)


def part_a():
    print("Part A: exact arithmetic of the proof")
    print("   n   |F|   Sigma      q >=      |F0| <=   needed >=")
    for n in range(6, 11):
        good, (size, sigma, q, f0, need) = table_row(n)
        ok(good, f"table row n={n}")
        print(f"  {n:2d} {size:5d} {sigma:7d}  {float(q):.5f}  {float(f0):9.4f}   {need:5d}")
    # Tail n>=11: tau <= 2(3/4)^n, eps=(n-1)/2^(n-1); both decrease, so n=11 is the worst case.
    n = 11
    tau, eps = 2 * Fr(3, 4) ** n, Fr(n - 1, 2 ** (n - 1))
    ok(tau / (Fr(1, 4) - eps ** 2) < Fr(3, 8), "tail inequality at n=11")
    ok(tau < Fr(1, 8), "alpha^3 > tau at n=11")
    print("  tail n=11: tau/(1/4-eps^2) =", float(tau / (Fr(1, 4) - eps ** 2)), "< 3/8")
    for n in range(7, 40):
        ok(small_even_max(n) < 2 ** (n - 4) + n - 2, "even class of 1- and 2-point cuts is too small")
        ok(min(4 * 2 ** (n - 3) - 2 ** s - 2 ** (n - s) for s in range(3, n - 2)) == 4 * (3 * 2 ** (n - 5) - 2),
           "smallest loss for 3<=s<=n-3 is at s=3")
    for n in range(4, 40):
        ok(4 * sum(comb(n, s) * 2 ** (s - 2) for s in range(2, n)) == 3 ** n - 2 ** n - 2 * n - 1,
           "closed form of the full E sum")
        ok(min(2 ** (n - 3) * 4 - 2 ** s - 2 ** (n - s) for s in range(2, n - 1)) == 4 * (2 ** (n - 4) - 1),
           "smallest loss is at s=2")
    print("  equality case, |F|=2^(n-2)+n-2 (Mantel cap used in Sigma):")
    for n in range(7, 11):
        good, (size, sigma, q, f0, need) = table_row(n, drop=1, mantel=True)
        ok(good, f"equality row n={n}")
        print(f"  {n:2d} {size:5d} {sigma:7d}  {float(q):.5f}  {float(f0):9.4f}   {need:5d}")
    for n in range(7, 40):
        ok(small_even_max(n, tmax=2) < 2 ** (n - 4) + n - 2, "equality, |T|=2")
        ok(small_even_max(n, tmin=4) < 2 ** (n - 4) + n - 3, "equality, |T|>=4")
    print("  closed form of Sigma and minimum loss: checked for 4<=n<40")


# ---------------------------------------------------------------- Hamiltonians
def spectrum(h, J):
    """Energies. Bit i of x set means Z_i=-1."""
    N = len(h)
    out = []
    for x in range(1 << N):
        s = [-1 if x >> i & 1 else 1 for i in range(N)]
        out.append(sum(h[i] * s[i] for i in range(N)) +
                   sum(v * s[i] * s[j] for (i, j), v in J.items()))
    return out


def first_level(E):
    """(ground configuration, Delta, F as flip sets); None if the ground state is degenerate."""
    lo = min(E)
    if E.count(lo) != 1:
        return None
    g = E.index(lo)
    e1 = min(v for v in E if v > lo)
    return g, e1 - lo, {x ^ g for x, v in enumerate(E) if v == e1}


def bound(N):
    return 2 ** (N - 1) + N - 1


def crossing(x, y, full):
    """All four cells of the cuts x,y are nonempty (ghost point 0 is never flipped)."""
    return bool(x & y and x & ~y and y & ~x)   # the cell outside x|y holds the ghost


def triple_free(F, full):
    return not any(crossing(x, y, full) and (x ^ y) in F for x, y in combinations(sorted(F), 2))


def star(N):
    J = {(0, i): 1 for i in range(1, N)}
    return [N - 3] + [1] * (N - 1), J


def check_lemmas(h, J):
    """Exact check of Lemmas 1-4 for one Hamiltonian. False if its ground state is degenerate."""
    N, n = len(h), len(h) + 1
    E = spectrum(h, J)
    lev = first_level(E)
    if lev is None:
        return False
    g, gap, F = lev
    full = (1 << N) - 1
    D = [E[x ^ g] - E[g] for x in range(1 << N)]
    # Lemma 1: signed cut weights on {0..N-1, ghost=N}
    sg = [-1 if g >> i & 1 else 1 for i in range(N)] + [1]
    c = {(i, N): -2 * h[i] * sg[i] for i in range(N)}
    for (i, j), v in J.items():
        c[i, j] = -2 * v * sg[i] * sg[j]
    for x in range(1 << N):
        ok(D[x] == sum(v for (i, j), v in c.items() if (x >> i & 1) != (x >> j & 1)), "Lemma 1")
    # Lemma 2
    for x in range(1, 1 << N):
        for y in range(x + 1, 1 << N):
            if crossing(x, y, full):
                a, b, d = x & y, x & ~y, y & ~x
                ok(D[x] + D[y] + D[x ^ y] == D[a] + D[b] + D[d] + D[x | y], "four-cell identity")
    ok(triple_free(F, full), "Lemma 2")
    ok(n < 5 or sum(1 for x in F if bin(x).count("1") in (2, n - 2)) <= n * n // 4, "Mantel cap")
    # Lemma 3 and the identity T = 2 Sigma
    T = Sig = 0
    for x in F:
        s = bin(x).count("1")
        partners = [y for y in F if y != x and (x ^ y) in F]
        T += len(partners)
        ok(len(partners) % 2 == 0, "partners come in pairs")
        ok(len(partners) // 2 <= e_weight(n, s), "Lemma 3")
        Sig += len(partners) // 2
    ok(T == 2 * Sig, "T = 2 Sigma")
    # Lemma 4: Fourier identities, unnormalised integer Walsh transform
    f = [1 if x in F else 0 for x in range(1 << N)]
    k = 1
    while k < len(f):
        for i in range(0, len(f), 2 * k):
            for j in range(i, i + k):
                f[j], f[j + k] = f[j] + f[j + k], f[j] - f[j + k]
        k *= 2
    G = 1 << N
    ok(f[0] == len(F) and sum(v * v for v in f) == G * len(F), "Parseval")
    ok(sum(v ** 3 for v in f) == G * T, "cubic identity")
    q = max(-v for v in f[1:])
    if len(F) ** 3 > G * T:
        ok(q * len(F) * (G - len(F)) >= len(F) ** 3 - G * T, "Lemma 4")
    # Lemma 5 for every nonzero character
    for a in range(1, G):
        odd = {x for x in F if bin(x & a).count("1") & 1}
        for z in F - odd:
            s = bin(z).count("1")
            if 2 <= s <= n - 2:
                loss = Fr(2) ** (n - 3) - Fr(2) ** (s - 2) - Fr(2) ** (n - s - 2)
                ok(len(odd) <= 2 ** (n - 2) - loss, "Lemma 5")
    ok(len(F) <= bound(N), "theorem")
    return True


def part_b():
    print("Part B: lemmas on explicit Hamiltonians (exact)")
    rng = random.Random(91220)
    done, best = 0, {}
    for N, count in ((2, 150), (3, 300), (4, 300), (5, 120), (6, 25)):
        got = 0
        while got < count:
            r = rng.choice((1, 2, 3))
            h = [rng.randint(-r, r) for _ in range(N)]
            J = {p: rng.randint(-r, r) for p in combinations(range(N), 2)}
            if check_lemmas(h, J):
                got += 1
                best[N] = max(best.get(N, 0), len(first_level(spectrum(h, J))[2]))
        done += got
    for N in range(2, 8):
        ok(check_lemmas(*star(N)), "star has unique ground state")
    print(f"  {done} random Hamiltonians and stars N=2..7: Lemmas 1-5 hold")
    print("  largest g1 seen at random:", best)


# ---------------------------------------------------------------- Part C
def max_triple_free(N):
    """(maximum size of a crossing-triple-free family, all families of that size), by complete branching."""
    full = (1 << N) - 1
    triples = set()
    for x, y in combinations(range(1, 1 << N), 2):
        if crossing(x, y, full):
            triples.add(frozenset((x, y, x ^ y)))
    masks = sorted(sum(1 << v for v in t) for t in triples)
    best = [2 ** N - 1 - bound(N)]      # the star shows that a hitting set of this size exists
    found = []

    def rec(alive, kept, hit):
        used = bin(hit).count("1")
        # alive: triples not hit. kept: elements declared to lie in F.
        while True:
            forced = 0
            for t in alive:
                r = t & ~kept
                if r == 0:
                    return
                if r & (r - 1) == 0:
                    forced = r
                    break
            if not forced:
                break
            used += 1
            hit |= forced
            alive = [t for t in alive if not t & forced]
        if not alive:
            if used < best[0]:
                best[0] = used
                found.clear()
            if used == best[0]:
                found.append(frozenset(v for v in range(1, 1 << N) if not hit >> v & 1))
            return
        # disjoint packing (free parts) gives a lower bound
        seen, pack = 0, 0
        for t in sorted(alive, key=lambda t: bin(t & ~kept).count("1")):
            if not (t & ~kept) & seen:
                seen |= t & ~kept
                pack += 1
        if used + pack > best[0]:
            return
        deg = {}
        for t in alive:
            r = t & ~kept
            while r:
                b = r & -r
                deg[b] = deg.get(b, 0) + 1
                r ^= b
        b = max(deg, key=lambda v: (deg[v], -v))
        rec([t for t in alive if not t & b], kept, hit | b)
        rec(alive, kept | b, hit)

    rec(masks, 0, 0)
    ok(len(found) == len(set(found)), "branches are disjoint")
    return 2 ** N - 1 - best[0], set(found)


def star_family(N, a, b):
    """Cuts that separate a from b, and the other single points. Point N is the ghost."""
    full = (1 << N) - 1
    F = {x for x in range(1, 1 << N) if (x >> a & 1) != (x >> b & 1)}
    return frozenset(F | {full if v == N else 1 << v for v in range(N + 1) if v not in (a, b)})


def cut_rank(N, F):
    """Rank of the linear system D(x)=1, x in F, in the N(N+1)/2 cut weights."""
    rows = [[Fr(int((x >> i & 1) != (x >> j & 1))) for i, j in combinations(range(N + 1), 2)] for x in F]
    rank = 0
    for col in range(N * (N + 1) // 2):
        p = next((k for k in range(rank, len(rows)) if rows[k][col]), None)
        if p is None:
            continue
        rows[rank], rows[p] = rows[p], rows[rank]
        for k in range(rank + 1, len(rows)):
            if rows[k][col]:
                m = rows[k][col] / rows[rank][col]
                rows[k] = [u - m * v for u, v in zip(rows[k], rows[rank])]
        rank += 1
    return rank


def two_center(N):
    """The star with the ghost as a leaf: (Z1+Z2)(1+sum_{i>=3} Z_i) + (N-3) Z1 Z2."""
    J = {(0, 1): N - 3}
    for i in range(2, N):
        J[0, i] = J[1, i] = 1
    return [1, 1] + [0] * (N - 2), J


def certify(h, J, claimed):
    """Counterexample checker: unique ground state and g1 >= claimed."""
    lev = first_level(spectrum(h, J))
    return lev is not None and len(lev[2]) >= claimed


def part_c():
    print("Part C: sharpness and independent small-N check")
    for N in range(2, 13):
        lev = first_level(spectrum(*star(N)))
        ok(lev is not None and lev[1] == 4 and len(lev[2]) == bound(N), f"star N={N}")
    print("  star attains 2^(N-1)+N-1 for N=2..12")
    for N in range(2, 11):
        lev = first_level(spectrum(*two_center(N)))
        ok(lev is not None and lev[1] == 4 and len(lev[2]) == bound(N), f"two-centre form N={N}")
    print("  two-centre form (ghost is a leaf) attains it for N=2..10")
    for N in range(2, 6):
        m, fams = max_triple_free(N)
        stars = {star_family(N, a, b) for a, b in combinations(range(N + 1), 2)}
        ok(m == bound(N), f"combinatorial maximum N={N}")
        ok(fams == stars, f"maximum families are the star families, N={N}")
        print(f"  N={N}: complete search: maximum {m}, attained by {len(fams)} families = the star families")
    for N in range(2, 8):
        ok(all(cut_rank(N, star_family(N, a, b)) == N * (N + 1) // 2 for a, b in ((0, 1), (0, N))),
           "star family fixes all weights")
    print("  N=2..7: D=1 on a star family determines all couplings (full rank)")


# ---------------------------------------------------------------- Part D
def part_d():
    print("Part D: negative controls")
    rejected(certify(*star(6), bound(6) + 1), "star N=6 offered as a counterexample")
    rejected(certify(*two_center(5), bound(5) + 1), "two-centre form N=5 offered as a counterexample")
    # Drop uniqueness: H = -(1+Z1)(1+Z2)+1 on N=4 has a 4-fold ground level and a 12-fold excited level.
    h, J = [-1, -1, 0, 0], {(0, 1): -1}
    E = spectrum(h, J)
    lo = min(E)
    e1 = min(v for v in E if v > lo)
    ok(E.count(lo) == 4 and E.count(e1) == 12 > bound(4), "degenerate ground state breaks the bound")
    rejected(certify(h, J, 12), "g1=12 at N=4 with a 4-fold ground state")
    # Three-body term: projector on N=3, D(x)=1 for all x != 0.
    F = set(range(1, 8))
    ok(len(F) == 7 > bound(3), "projector exceeds the bound")
    rejected(triple_free(F, 7), "three-body projector N=3 passing Lemma 2")
    rejected(triple_free(first_level(spectrum(*star(5)))[2] | {0b00110}, 31), "star family N=5 plus a leaf pair")
    # The arithmetic is not vacuous: weaker inputs do not close the table.
    rejected(table_row(8, half=False)[0], "table row n=8 without the factor 1/2 of Lemma 3")
    rejected(small_even_max(7, mantel=False) < 2 ** 3 + 5, "step 3 at n=7 without Mantel's theorem")
    rejected(table_row(6, drop=1, mantel=True)[0], "equality table at n=6 (needs the separate argument)")
    n = 10
    tau, eps = 2 * Fr(3, 4) ** n, Fr(n - 1, 2 ** (n - 1))
    rejected(tau / (Fr(1, 4) - eps ** 2) < Fr(3, 8), "tail inequality used already at n=10")
    rejected(max_triple_free(4)[0] <= bound(4) - 1, "bound lowered by one at N=4")


if __name__ == "__main__":
    part_a()
    part_b()
    part_c()
    part_d()
    print(f"ALL CHECKS PASSED ({NCHECK} exact assertions)")
