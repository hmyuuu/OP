"""Finite exact checks for PC-14302. No files, randomness, workers or network."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial as fac, prod


class Mismatch(Exception):
    pass


def check(condition, what):
    if not condition:
        raise Mismatch(what)


def vand(x):
    return prod(b-a for a, b in combinations(x, 2))


def ideal_sectors(n):
    """Construct sorted coordinate orbits. A branch includes a downset
    and excludes the reflected upset. Extract surface heights on rays."""
    A = 2*n
    pts = list(combinations_with_replacement(range(1, A+1), 3))
    index = {p: j for j, p in enumerate(pts)}
    opposite = [index[tuple(A+1-i for i in p[::-1])] for p in pts]
    down = [sum(1 << j for j, q in enumerate(pts)
                if all(a <= b for a, b in zip(q, p))) for p in pts]
    up_complement = [sum(1 << opposite[j] for j in range(len(pts))
                         if bits >> j & 1) for bits in down]
    full = (1 << len(pts))-1

    def visit(yes, no):
        unknown = full ^ (yes | no)
        if not unknown:
            yield yes
            return
        j = (unknown & -unknown).bit_length()-1
        for i in (j, opposite[j]):
            a, b = yes | down[i], no | up_complement[i]
            if not a & b:
                yield from visit(a, b)

    def height(bits, x, t):
        lo = max(0, x-t, x)
        hi = min(A, A+x-t, A+x)
        for a in range(hi, lo, -1):
            p = tuple(sorted((a, a-x+t, a-x)))
            if bits >> index[p] & 1:
                return a
        return lo

    for bits in visit(0, 0):
        rows = []
        for k in reversed(range(n)):
            values = [height(bits, x, -k) for x in range(k, A-k+1)]
            check(values[:2] == [n+k, n+k+1] and values[-1] == A, "mirror pins")
            rows.append(tuple(x+k for x in reversed(range(len(values)-1))
                              if values[x+1] > values[x]))
        yield tuple(rows)


def sector_paths(n, start_shift=0, weak=False):
    def step(rows, k):
        if k < 0:
            yield rows
            return
        old = rows[-1] if rows else ()
        for jumps in product(range(2), repeat=len(old)):
            new = tuple(a+b for a, b in zip(old, jumps)) + (k+start_shift,)
            if all(a-b >= (0 if weak else 1) for a, b in zip(new, new[1:])):
                yield from step(rows+(new,), k-1)
    return step((), n-1)


def sectors(n, **kw):
    got = Counter(sector_paths(n, **kw))
    check(got == Counter(ideal_sectors(n)), "cube/path equivalence")
    number = prod(Q(fac(3*j+1), fac(n+j)) for j in range(n))
    check(sum(got.values()) == number == len(got), "sector cardinality")
    return len(got)


def packed(h, L):
    # Dynamic programming using only unit-time transitions.
    states = Counter({tuple(range(h)): 1})
    for _ in range(L):
        nxt = Counter()
        for x, count in states.items():
            for steps in product(range(2), repeat=h):
                y = tuple(a+b for a, b in zip(x, steps))
                if len(set(y)) == h:
                    nxt[y] += count
        states = nxt
    return states


def packed_formula(L, z, shift=0):
    return Q(vand(z)*prod(fac(L+i) for i in range(len(z))),
             prod(fac(u)*fac(L+len(z)-1-u+shift) for u in z))


def bridge_checks(shift=0, tilt=0):
    total = 0
    for h in range(1, 6):
        m = h*(h-1)//2
        for L in range(1, 7):
            dp = packed(h, L)
            N = L+h-1
            check(len(dp) == comb(N+1, h), "reachable packed endpoints")
            for z, count in dp.items():
                check(packed_formula(L, z, shift) == count, "packed count")
                tail = tuple(x for x in range(N+1) if x not in z)
                check(vand(z)*vand(range(N+1)) ==
                      vand(tail)*prod(fac(x)*fac(N-x) for x in z), "holes")
                p = Q(2, 5)
                s = sum(z)-m
                lhs = count*p**s*(1-p)**(h*L-s)
                rhs = (vand(z)*(p*(1-p))**(-m+tilt)
                       * Q(prod(fac(L+i) for i in range(h)), fac(N)**h)
                       * prod(comb(N, x)*p**x*(1-p)**(N-x) for x in z))
                check(lhs == rhs, "tilted probability")
                total += 1
            for d in range(L+1):
                chance = Q(dp[tuple(range(d, d+h))], comb(L, d)**h)
                check(chance >= Q(1, (L+h)**(h*(h-1))), "bridge bound")
    return total


def superpose(parity=0, tie_factor=1, power=2):
    total = 0
    for m in range(2, 6):
        for size in range(m, 2*m+2):
            big = {x: vand(x) for x in combinations(range(size), m)}
            small = {x: vand(x) for x in combinations(range(size), m-1)}
            out = Counter()
            for x, w in big.items():
                for y, u in small.items():
                    sites = sorted(x+y)
                    out[tuple(sites[parity::2])] += w*u*tie_factor**len(set(x) & set(y))
                    total += 1
            check(set(out) == set(big), "decimation support")
            for x, w in big.items():
                check(out[x]*fac(m-1) == (1 << (m-1))*w**power,
                      "decimation weights")
            for cut in range(size):
                def expectation(table):
                    return Q(sum(w*sum(t <= cut for t in x) for x, w in table.items()),
                             sum(table.values()))
                check(0 <= expectation(big)-expectation(small) <= 1,
                      "initial interval mean comparison")
    return total


def operator_checks(rate_shift=0, eigen_shift=0):
    # Compute all diagonal entries of the low spectral projector from
    # polynomials in the nonsymmetric matrix. Similarity preserves them.
    total = 0
    for A in range(2, 6):
        for k in range(A):
            N = 2*A-k-1
            sites = range(N+1)
            B = [(N-u)*(N+k-u+rate_shift) for u in sites]
            D = [u*(u+k) for u in sites]
            w = [Q(1, fac(u)*fac(N-u)*fac(u+k)*fac(N+k-u)) for u in sites]
            ev = [j*(2*N+2*k+1+eigen_shift-j) for j in sites]
            check(ev[A] == 3*A*A-A, "Fermi threshold")
            for u in range(N):
                check(B[u]*w[u] == D[u+1]*w[u+1], "detailed balance")
            start, end = packed(A, A-k), packed(A, A+k)
            occ = Counter()
            norm = 0
            scale = prod(fac(A-k+i)*fac(A+k+i) for i in range(A))
            for z, count in start.items():
                rev = tuple(2*A-1-x for x in reversed(z))
                mult = count*end[rev]
                check(mult == scale*vand(z)**2*prod(w[x] for x in z),
                      "two-sided row weight")
                norm += mult
                for x in z:
                    occ[x] += mult

            def apply(v):
                return [(B[u]+D[u])*v[u]-B[u]*v[(u+1) % (N+1)]-D[u]*v[u-1]
                        for u in sites]

            for u in sites:
                diag = Q(0)
                for j in range(A):
                    vec = [int(r == u) for r in sites]
                    denom = 1
                    for a in sites:
                        if a == j:
                            continue
                        vec = [b-ev[a]*c for b, c in zip(apply(vec), vec)]
                        denom *= ev[j]-ev[a]
                    diag += Q(vec[u], denom)
                check(diag == Q(occ[u], norm), "spectral projection")
                total += 1
    return total


def inequality_checks():
    n = 5
    sample = list(sector_paths(n))
    observations = [(a, b) for a in range(n) for b in range(a+1)]
    cases = 0
    for obs in combinations(observations, 3):
        masses = Counter(tuple(rows[a][b] for a, b in obs) for rows in sample)
        for x, y in product(masses, repeat=2):
            for b in range(n):
                lo = tuple(min(i, j+b) for i, j in zip(x, y))
                hi = tuple(max(i-b, j) for i, j in zip(x, y))
                check(masses[x]*masses[y] <= masses[lo]*masses[hi], "shifted sorting")
                cases += 1
    for a in range(n):
        for site in range(2*n):
            tail = [sum(sum(x >= site for x in rows[a]) >= j for rows in sample)
                    for j in range(a+3)]
            check(all(v*v >= u*w for u, v, w in zip(tail, tail[1:], tail[2:])),
                  "count tails")
    return cases


def resampling_checks(pin_exit=False):
    """Condition on the exact exterior, compare each possible top segment
    with a fresh walk calculation, including the free-exit windows."""
    n = 5
    sample = list(sector_paths(n))
    counts = [0, 0]
    for a in range(n-1):
        for i in range(1, a+2):
            for b in range(a+1, n):
                for free in ([False, True] if b == n-1 else [False]):
                    groups = {}
                    last = b if free else b-1
                    for rows in sample:
                        outside = tuple(row[i:] if a < t <= last else row
                                        for t, row in enumerate(rows))
                        inside = tuple(rows[t][:i] for t in range(a+1, last+1))
                        groups.setdefault(outside, Counter())[inside] += 1
                    for outside, seen in groups.items():
                        states = [(outside[a][:i],)]
                        for t in range(a+1, b+1):
                            nxt = []
                            for hist in states:
                                for jumps in product(range(2), repeat=i):
                                    row = tuple(x+y for x, y in zip(hist[-1], jumps))
                                    if any(x <= y for x, y in zip(row, row[1:])):
                                        continue
                                    if t == b and not free:
                                        if row != outside[b][:i]:
                                            continue
                                    elif row[-1] <= outside[t][0]:
                                        continue
                                    if free and t == b and pin_exit and row != hist[-1]:
                                        continue
                                    nxt.append(hist+(row,))
                            states = nxt
                        fresh = Counter(hist[1:] if free else hist[1:-1] for hist in states)
                        check(fresh == seen, "conditional segment law")
                        counts[int(free)] += 1
    return tuple(counts)


def geometry(cross=1, factor=4):
    # Rational points on Z^2 + 3U^2/4 = 3 from lines through (U,Z)=(-1,3/2).
    points = 0
    for i in range(1, 100):
        slope = Q(i, 200)
        u = (Q(3, 2)-3*slope)/(slope*slope+Q(3, 4))-1
        if not -1 < u < 0:
            continue
        z = Q(3, 2)+slope*(u+1)
        x = z+u/2
        check((x-cross*u)**2+(x+u)**2/3 == 4, "arc coordinates")
        check(-u < x < 2+u, "sector interior")
        l = Q(1, 2)-3*u/(4*z)
        q = -Q(9, 8)/z**3
        v = l*(1-l)
        check(Q(1, 2) < l < 1 and q < 0, "slope and curvature")
        s3, r3 = v*v/(factor*abs(q)), v/(2*q*q)
        check(abs(q)**3*r3**2 == s3 and v**3*r3 == 8*s3**2, "Airy units")
        check(8*z*s3 == (1-u*u)**2, "integrated edge density")
        for dz in (Q(-1, 1000000), Q(0), Q(1, 1000000)):
            w = z+dz
            b, d = (2-w)**2-u*u/4, (2+w)**2-u*u/4
            disc = (b+d-12)**2-4*b*d
            check(disc == 16*w*w+12*u*u-48 and b+d > 12, "symbol edge")
            check((disc > 0)-(disc < 0) == (dz > 0)-(dz < 0), "crossing")
        points += 1
    check(points > 25, "arc grid")
    delta, third = Q(1, 1000), Q(1, 3)
    m, T, shift = 10*delta, 2*third+20*delta, third-delta
    errors = (0, T-1, 3*T-2, third-m/3+delta, third+2*m/3+T-1,
              third+2*m/3+2*(m-1)/3, third+2*m/3-20*delta)
    check(max(errors) < shift, "floor comparison powers")
    check(2*T-1-20*delta > max(third+2*m/3, third+2*delta), "end comparison powers")
    return points


def main():
    print("PC-14302 | finite exact verification")
    print("Independent cube/path counts n=1..5:", *(sectors(n) for n in range(1, 6)))
    print("Packed endpoints, complements, tilted weights:", bridge_checks())
    print("Independent superposition pairs:", superpose())
    print("Spectral diagonal entries vs path counts:", operator_checks())
    print("Conditional data sets (bridge, free exit):", resampling_checks())
    print("Shifted sorting inequalities:", inequality_checks())
    print("Rational smooth arc points:", geometry())
    mutations = (
        ("shift starts", lambda: sectors(3, start_shift=1), "cube/path equivalence"),
        ("allow contacts", lambda: sectors(3, weak=True), "cube/path equivalence"),
        ("shift factorial", lambda: bridge_checks(shift=1), "packed count"),
        ("change tilt", lambda: bridge_checks(tilt=1), "tilted probability"),
        ("keep even slots", lambda: superpose(parity=1), "decimation support"),
        ("double ties", lambda: superpose(tie_factor=2), "decimation weights"),
        ("linear output", lambda: superpose(power=1), "decimation weights"),
        ("perturb one rate", lambda: operator_checks(rate_shift=1), "detailed balance"),
        ("shift spectrum", lambda: operator_checks(eigen_shift=1), "Fermi threshold"),
        ("forbid last free jump", lambda: resampling_checks(pin_exit=True),
         "conditional segment law"),
        ("reverse shear", lambda: geometry(cross=-1), "arc coordinates"),
        ("halve cubic denominator", lambda: geometry(factor=2), "Airy units"),
    )
    for name, run, expected in mutations:
        try:
            run()
        except Mismatch as exc:
            check(str(exc) == expected, "unexpected mutation failure")
            print("REJECTED", name, "|", exc)
        else:
            raise Mismatch("escaped mutation: "+name)
    print("PASS | all finite checks |", len(mutations), "mutations rejected")
    print("Analytic convergence arguments require proof review.")


if __name__ == "__main__":
    main()
