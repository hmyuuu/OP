#!/usr/bin/env python3
"""Finite audits for proof.md. Standard library only, all tests are exact."""
import os
for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"

from fractions import Fraction as F
from itertools import combinations, product
from functools import lru_cache
from math import factorial, prod
from collections import defaultdict
import sys

if not __debug__:
    sys.exit("Run without -O so that all checks execute")

Z, ONE, HALF = F(0), F(1), F(1, 2)


def control(name, false_claim):
    """A deliberately corrupted formula must actually fail its check."""
    try:
        assert false_claim()
    except AssertionError:
        print("CONTROL REJECTED |", name)
    else:
        raise AssertionError("control unexpectedly passed: " + name)


def dot(u, v):
    return sum((x*y for x, y in zip(u, v, strict=True)), Z)


def kernel(d, r):
    return (1/d**2 - 3/r**2 + 2*d/r**3) if d < r else Z


def arc(p, i, j, x, endpoint=HALF):
    if x in (p[i], p[j]):
        return endpoint
    return F((x-p[i]) % 1 < (p[j]-p[i]) % 1)


def pressure(p, u, v, r, x, endpoint=HALF):
    return sum(((u[i]*v[j]+v[i]*u[j])*HALF*arc(p, i, j, x, endpoint)
                * kernel((p[j]-p[i]) % 1, r) for i in range(len(p))
                for j in range(len(p)) if i != j), Z)


def gap_data(p):
    for i, x in enumerate(p):
        length = (p[(i+1) % len(p)]-x) % 1
        yield (x+length/2) % 1, length


def tuple_moments(p, m, r, degree):
    # Independent ordered k-tuples, including repetitions. Enumerate the
    # complement gap through which the window starts, not a pressure sum.
    value = Z
    for idx in product(range(len(p)), repeat=degree):
        sites = sorted(set(p[i] for i in idx))
        if len(sites) == 1:
            continue
        weight = prod(m[i] for i in idx)
        for _, gap in gap_data(sites):
            d = 1-gap
            if d < r:
                # Primitive of (w-d)/w^(degree+1).
                def primitive(w):
                    return w**(1-degree)/(1-degree)+d*w**(-degree)/degree
                value += weight*(primitive(r)-primitive(d))
    return value


def derivative_audit(p, m, r, x):
    # Differentiate the expanded pair kernel, then integrate left/right
    # step functions using every breakpoint in the two side lengths.
    left = [(x-y) % 1 for y in p]
    right = [(y-x) % 1 for y in p]
    grid = sorted({Z, ONE} | {d/r for d in left if d < r}
                  | {1-d/r for d in right if d < r})
    area = Z
    for a, b in zip(grid, grid[1:]):
        t = r*(a+b)/2
        lmass = sum(v for d, v in zip(left, m) if d < t)
        rmass = sum(v for d, v in zip(right, m) if d < r-t)
        area += (b-a)*lmass*rmass
    deriv = sum(m[i]*m[j]*arc(p, i, j, x)*6*max(Z, r-(y-z) % 1)/r**3
                for i, z in enumerate(p) for j, y in enumerate(p) if i != j)
    assert deriv == 6*area/r**2


def signed_integral(p, m, v, lo=Z, hi=ONE):
    # Direct integral on intervals between changes in the two prefixes.
    grid = sorted({lo, hi} | {(x-y) % 1 for x in p for y in p
                              if lo < (x-y) % 1 < hi})
    s = Z
    for a, b in zip(grid, grid[1:]):
        t = (a+b)/2
        total = Z
        for i, x in enumerate(p):
            for e in (1, -1):
                prefix = v[i]/2+sum(u for y, u in zip(p, v)
                                    if 0 < (e*(y-x)) % 1 < t)
                total += m[i]*(prefix**2-v[i]**2/4)
        if not a:
            assert not total
        else:
            s += total*((1/a**2+2*a)-(1/b**2+2*b))
    return s


def check_moments():
    cases = [
        ([0, 1, 6, 7, 19], 23, [3, 9, 1, 0, 4], [-3, 2, 1, 0, 0]),
        ([0, 1, 2, 3, 4, 5, 6], 7, [1]*7, [0, 1, -1, 1, -1, 1, -1]),
        ([1, 2, 12, 14, 21, 27, 30, 38], 41,
         [6, 2, 5, 9, 7, 3, 4, 4], [5, -2, 1, 0, 0, -2, 0, -2]),
    ]
    checks = derivatives = 0
    for numerators, den, mass, signs in cases:
        p = [F(i, den) for i in numerators]
        m = [F(x, sum(mass)) for x in mass]
        v = [F(x, sum(mass)) for x in signs]
        assert sum(v) == 0 and all(abs(x) <= y for x, y in zip(v, m))
        gaps = list(gap_data(p))
        for r in [F(1, den), F(3, 17), HALF, F(7, 9), ONE]:
            b2, b3 = [tuple_moments(p, m, r, j) for j in (2, 3)]
            corr = sum(2*m[i]*m[j]*max(Z, r-(y-x) % 1)**2/r**3
                       for i, x in enumerate(p) for j, y in enumerate(p) if i != j)
            raw2 = sum(width*pressure(p, m, m, r, x) for x, width in gaps)
            assert b2 == raw2-corr
            assert b3 == dot(m, [pressure(p, m, m, r, x) for x in p])
            # H <= 1+log N <= N
            assert b2**3 <= len(p)*b3**2
            checks += 1
            for x, _ in gaps:
                derivative_audit(p, m, r, x)
                derivatives += 1
        q = dot(v, [pressure(p, m, v, ONE, x) for x in p])
        rhs = signed_integral(p, m, v)
        assert 4*q == rhs
        a = max(m)
        active = [i for i, x in enumerate(v) if x]
        cuts = [gaps[i][0] for i, j in zip(active, active[1:]+active[:1])
                if v[i]*v[j] < 0]
        near = signed_integral(p, m, v, hi=a)
        if 2*a <= 1:
            assert near >= -4*a*sum(pressure(p, m, m, 2*a, x) for x in cuts)
        # Direct check of each jump for the mixed pressure.
        for i, x in enumerate(p):
            jump = pressure(p, m, v, ONE, gaps[i][0])-pressure(
                p, m, v, ONE, gaps[i-1][0])
            assert jump == sum((m[i]*v[j]+v[i]*m[j])/2*(
                kernel((y-x) % 1, ONE)-kernel((x-y) % 1, ONE))
                for j, y in enumerate(p) if i != j)
    assert near < 0  # the local negative term really occurs in the last fixture
    print("PASS | (2)-(5), derivative formula, (12) |", checks, "tuple/pressure comparisons,",
          derivatives, "gap derivatives,", len(cases), "signed integrals")
    print("PASS | negative small-scale contribution in the last fixture =", near)
    control("omit the square correction in (3)", lambda: raw2 == b2)
    control("replace arc half weights by full endpoints in (12)",
            lambda: 4*dot(v, [pressure(p, m, v, ONE, x, ONE) for x in p]) == rhs)


def check_barrier():
    # The following checks use log L >= 12 and log L/L <= 14/10^6
    # throughout L>=10^6. Certify both endpoint log bounds using exp.
    L, B = 10**6, 40000
    assert 3**12 < L  # e < 3
    assert sum(F(14**k, factorial(k)) for k in range(36)) > L
    u = F(14, L)
    assert B*u <= 1 and 4*u <= F(1, 4)
    assert F(16**2, 8)-F(16, L) > 8
    assert 100+2*16**2*(3+2) == 2660
    assert F(2660, 12)+2*6*16**2 < 6000
    assert 6000+F(8+32*16, 12) <= 7000
    assert 16 < sum(F(3**k, factorial(k)) for k in range(8))
    assert 7000*u/2 < 1 and 6000*u < 1
    assert F(3, 2)*3500+F(5, 2*12) < 6000
    assert 2*6000+F(6, L*12) < 13000
    assert (B-26000)*12 > B and 2*L-306 > L+1
    assert 1+9 <= 10 and 9**2 >= 8*10
    assert 14**4 < L and 64*10**3 == 64000
    # (1+x)(1-x/6)^2 - 1 = x(24-11x+x^2)/36.
    assert 24-11*F(5, 2)+F(5, 2)**2 > 0 and 11 > 2*F(5, 2)
    assert F(22, 7)**2 < 10 and 5*10+6 < 100
    assert 3*102+1 == 307 and HALF*307+HALF+1 == 155
    assert (1-HALF)**2*(1+2*HALF) == HALF
    assert F(1, 2)*F(1, 2)**3*F(1, 2)**2 == F(1, 64)
    print("PASS | (6)-(14) | rational slack checks for the barrier at L >= 10^6")
    control("reduce barrier B to 20000 in the last strict comparison",
            lambda: (20000-26000)*12 > 20000)


def polynomial_audit(n):
    # Enumerate all contiguous oriented lists of lengths 2 through n.
    # Expand by Pfaffian recursion, independently of the twin argument.
    variables = {(i, j): [] for i in range(n) for j in range(n) if i != j}
    for start in range(n):
        for length in range(2, n+1):
            label = start*n+length
            for i, j in combinations([(start+k) % n for k in range(length)], 2):
                variables[i, j].append((label, 1))
                variables[j, i].append((label, -1))

    @lru_cache(None)
    def expand(ids):
        if not ids:
            return {(): 1}
        z = defaultdict(int)
        i = ids[0]
        for a, j in enumerate(ids[1:], 1):
            sign = (-1)**(a+1)
            tail = expand(ids[1:a]+ids[a+1:])
            if j == n:
                for mon, c in tail.items():
                    z[mon] += sign*c
            else:
                for label, v in variables[i, j]:
                    for mon, c in tail.items():
                        z[tuple(sorted(mon+(label,)))] += sign*c*v
        return {mon: c for mon, c in z.items() if c}
    values = expand(tuple(range(n+1)))
    assert values and min(values.values()) > 0
    print("PASS | circular arc Pfaffian | N =", n, "|", len(values),
          "nonzero coefficients, all positive")
    expand.cache_clear()


def mv(A, v):
    return [dot(row, v) for row in A]


def eliminate(A):
    n = len(A)
    a = [[F(t) for t in row]+[F(i == j) for j in range(n)]
         for i, row in enumerate(A)]
    r = 0
    for col in range(n):
        pivot = next((i for i in range(r, n) if a[i][col]), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        divisor = a[r][col]
        a[r] = [x/divisor for x in a[r]]
        for i in range(n):
            if i != r and a[i][col]:
                a[i] = [x-a[i][col]*y for x, y in zip(a[i], a[r])]
        r += 1
    return r, [row[n:] for row in a] if r == n else None


def border(G):
    return [row+[ONE] for row in G]+[[-ONE]*len(G)+[Z]]


def circle(parameters):
    # theta_i = 4 atan(t_i). Half-angle cosines and sines are rational.
    u = [(1-t*t)/(1+t*t) for t in parameters]
    v = [2*t/(1+t*t) for t in parameters]
    c = [x*x-y*y for x, y in zip(u, v)]
    s = [2*x*y for x, y in zip(u, v)]
    n = len(c)
    G = [[Z]*n for _ in range(n)]
    for i, j in combinations(range(n), 2):
        sn, cs = u[i]*v[j]-u[j]*v[i], u[i]*u[j]+v[i]*v[j]
        assert sn > 0 and sn*sn+cs*cs == 1
        G[i][j] = cs/(4*sn**2)
        G[j][i] = -G[i][j]
        assert G[i][j] == (c[i]*s[j]-s[i]*c[j])/(2*sn)**3
    return G, c, s


def block_data(G):
    n = len(G)
    rank, inv = eliminate(border(G))
    assert rank == n+1
    H = [row[:-1] for row in inv[:-1]]
    k = inv[-1][:-1]
    assert sum(k) == 1 and not any(mv(G, k))
    assert all(sum(row) == 0 for row in H)
    assert all((-1)**(i+j)*H[i][j] > 0 for i, j in combinations(range(n), 2))
    return H, k


def test_rank(G, c, s):
    n = len(G)
    H, k = block_data(G)
    A = [[g-c[i]*s[j]+s[i]*c[j] for j, g in enumerate(row)]
         for i, row in enumerate(G)]
    condition = not dot(c, k) and not dot(s, k) and dot(s, mv(H, c)) == 1
    nullity = n-eliminate(A)[0]
    assert nullity == (3 if condition else 1)
    if condition:
        for v in [k, mv(H, c), mv(H, s)]:
            assert not any(mv(A, v))
    return nullity


def exact_rank_audit():
    t = [Z, F(1, 7), F(1, 4), F(1, 3), F(1, 2), F(4, 5),
         F(5, 4), F(2), F(3), F(4), F(7)]
    G, c, s = circle(t)
    B = border(G)
    n = len(t)

    @lru_cache(None)
    def pf(ids):
        if not ids:
            return ONE
        return sum((-1)**(a+1)*B[ids[0]][j]*pf(ids[1:a]+ids[a+1:])
                   for a, j in enumerate(ids[1:], 1))
    count = 0
    for size in range(1, n+1, 2):
        for ids in combinations(range(n), size):
            assert pf(ids+(n,)) > 0
            count += 1
    assert test_rank(G, c, s) == 1
    assert test_rank(*circle(t[:7])) == 1
    # An algebraic rank-drop test on the same G. These two test vectors
    # are synthetic and are not asserted to be circle coordinates.
    H, k = block_data(G)
    center = [x-dot(c, k) for x in c]
    magnitude = dot(s, mv(H, center))
    scaled = [x/magnitude for x in s]
    assert test_rank(G, center, scaled) == 3
    v = mv(H, center)
    assert dot(scaled, v) == 1 and all(v[i] == -v[-i] for i in range(n))
    print("PASS | (15)-(16) |", count, "odd subsets of an exact 11-site circle,",
          "two Newtonian nullity-one tests, one synthetic nullity-three test")
    displaced = test_rank(G, [x+1 for x in center], scaled)
    perturbed = test_rank(G, center, [x*F(1001, 1000) for x in scaled])
    control("drop the k-moment condition in (15)", lambda: displaced == 3)
    control("perturb scalar condition in (15) by 1/1000", lambda: perturbed == 3)


def norm_inf(A):
    return max(sum(abs(x) for x in row) for row in A)


def nine_site(center, beta, gamma, target_ratio, target_D, label):
    # The free variables are t_1,t_4. The reflected sites have parameters
    # 1/t_4,...,1/t_1 since 4 atan(1/t) = 2 pi - 4 atan(t).
    x = list(map(F, center))
    ts = [Z]+x+[1/t for t in x[::-1]]
    assert ts == sorted(ts) and len(set(ts)) == 9
    G, c, s = circle(ts)
    rank, M = eliminate(border(G))
    assert rank == 10 and norm_inf(M) < F(21, 10)
    k = M[-1][:-1]
    hc = mv(M, c+[Z])
    hs = mv(M, s+[Z])
    phi = [dot(c, k), dot(s, hc[:-1])-1]
    assert max(map(abs, phi)) < F('6e-15')
    # Compare half chords to certify separation and the unique opposite gap.
    def half_chord(i, j):
        return 2*(ts[j]-ts[i])*(1+ts[i]*ts[j])/((1+ts[i]**2)*(1+ts[j]**2))
    assert min(half_chord(i, j) for i, j in combinations(range(9), 2)) > F('.181')
    assert half_chord(4, 5) > F('.85')
    assert max(half_chord(i, i+1) for i in range(4)) < F('.4')
    # Exact Jacobian at center. Differentiate M B = I and use M^t=-M.
    J = [[], []]
    for j in (1, 4):
        theta = [Z]*9
        theta[j] = 4/(1+ts[j]**2)
        theta[-j] = -theta[j]
        dc = [-v*y for v, y in zip(theta, s)]
        ds = [v*y for v, y in zip(theta, c)]
        dB = [[Z]*10 for _ in range(10)]
        for i, l in combinations(range(9), 2):
            h = half_chord(i, l)
            dB[i][l] = (theta[l]-theta[i])*(h*h-2)/(8*h**3)
            dB[l][i] = -dB[i][l]
        J[0].append(dot(dc, k)-dot(M[-1], mv(dB, hc)))
        J[1].append(dot(ds, hc[:-1])-dot(hs[:-1], dc)+dot(hs, mv(dB, hc)))
    rank, A = eliminate(J)
    assert rank == 2 and norm_inf(A) < 2
    # Uniform derivative and inverse bounds on the entire real parameter box.
    rad, h = F('1e-13'), F('.18')
    assert F('.181')-8*rad > h
    assert 8*8/(4*h**3) < 3000
    assert 8*(8**2*6/(16*h**4)+16/(4*h**3)) < 10**6
    assert F(21, 10)/(1-F(21, 10)*2*rad*3000) < 3
    assert 2*3**3*3000**2+9*10**6 <= 495*10**6
    assert 9*(495*10**6+16*27000+80*3) < 5*10**9
    assert 2*4*rad*5*10**9 < F('.01')
    assert 2*F('6e-15')+F('.01')*rad < rad
    # Strict margins cover the root, using the derivative estimate in proof.md.
    beta, gamma = F(beta), F(gamma)
    assert abs(beta)+abs(gamma) < HALF
    assert 27000+HALF*(27000+4*3) < 41000
    err = 2*rad*41000
    m = [k[i]+beta*hs[i]+gamma*hc[i] for i in range(9)]
    assert sum(m) == 1 and min(m) > err
    assert (max(m)+err) < F(target_ratio)*(min(m)-err)
    assert sum(abs(m[i]-m[-i]) for i in range(1, 5))-8*err > F(target_D)
    assert all(m[i]-m[-i] > 2*err for i in range(1, 5))
    # Directly recompute the Cartesian force and first moments at the
    # rational center, independently of the derivative calculation.
    nu = [(m[i]-m[-i])/2 for i in range(9)]
    assert nu == [gamma*y for y in hc[:-1]]
    assert abs(dot(nu, s)-gamma) < F('1e-14')
    assert max(abs(sum(m[j]*(c[i]*s[j]-s[i]*c[j])*
                       (1/abs(2*half_chord(i, j))**3-1)
                       for j in range(9) if i != j)) for i in range(9)) < F('1e-13')
    print("PASS |", label, "| contraction on radius 1e-13, unique gap,",
          "R <", target_ratio, "D >", target_D, "s = 2")
    displaced = ts[:]
    displaced[1] += F('1e-4')
    displaced[-1] = 1/displaced[1]
    G2, c2, _ = circle(displaced)
    _, k2 = block_data(G2)
    control(label+" shifted first parameter (+1e-4) fails center tolerance",
            lambda: abs(dot(c2, k2)) < F('6e-15'))


def spectral_audit():
    # Check discrete gap algebra and skew Fourier pairing as polynomials
    # modulo z^n-1. This avoids any evaluation of transcendental functions.
    pairs = 0
    for n in (9, 11, 17, 31):
        a = [F(3+(i*i+11*i) % 17) for i in range(n)]
        a = [n*u/sum(a) for u in a]
        energy = n*sum((u-v)**2 for u, v in zip(a, a[1:]+a[:1]))
        D = [(a[i]+a[i-1])/2 for i in range(n)]
        E = [[Z]*n for i in range(n)]
        for k in range(1, n//2+1):
            coeff = defaultdict(F)
            for j in (-1, 0, k-1, k):
                coeff[j] += HALF
            for j in range(k):
                coeff[j] -= F(2, k)
            assert sum(coeff.values()) == sum(j*v for j, v in coeff.items()) == 0
            assert sum(abs(v) for v in coeff.values()) <= 4
            assert sum(j*j*abs(v) for j, v in coeff.items()) <= 4*k*k
            diffs = [(a[(i+k) % n]-a[i])**2 for i in range(n)]
            assert sum(diffs)/n <= energy*F(k, n)**2
            assert max(diffs) <= energy*F(k, n)
            for i in range(n):
                j = (i+k) % n
                u, v = D[i], D[j]
                z = sum(a[(i+l) % n] for l in range(k))/k
                linear = sum(w*a[(i+l) % n] for l, w in coeff.items())
                assert linear == u+v-2*z
                residual = u*v/z**2-1
                assert residual == (linear/u+(u-z)*(v-z)/z**2
                                    +linear*(u-z)/(z*u))
                E[i][j] = residual*n/k**2
                E[j][i] = -E[i][j]
                pairs += 1
        # Compare direct transform and grouped positive shifts for actual
        # nonuniform gap data. Equality holds coefficient by coefficient.
        for m, l in ((n//2, n//2), (n//2, n//2+1), (1, n-2)):
            direct = [Z]*n
            grouped = [Z]*n
            for i, row in enumerate(E):
                for j, w in enumerate(row):
                    direct[(l*j-m*i) % n] += w
                for k in range(1, n//2+1):
                    w = row[(i+k) % n]
                    grouped[((l-m)*i+l*k) % n] += w
                    grouped[((l-m)*i-m*k) % n] -= w
            assert direct == grouped
        # Symmetric truncation of the periodized kernel, omitting N/(4*pi^2).
        # Grouping by residue and summing by signed harmonic must agree.
        limit = 4*n+2
        period = [sum((F(1 if j > 0 else -1, j*j)
                      for j in range(-limit, limit+1) if j and j % n == k), Z)
                  for k in range(n)]
        assert not period[0] and all(period[k] == -period[-k] for k in range(n))
        for m in range(n):
            symbol, series = [Z]*n, [Z]*n
            for k, w in enumerate(period):
                symbol[(m*k) % n] += w
            for j in range(1, limit+1):
                series[(m*j) % n] += F(1, j*j)
                series[(-m*j) % n] -= F(1, j*j)
            assert symbol == series
    assert F(1, 20)-F(1, 8) == -F(3, 40)
    assert -HALF+F(3, 8) <= -F(3, 40)
    assert F(1, 40)-F(3, 40) == -F(1, 20)
    # Removing the odd-order hypothesis creates an exact alternating zero.
    even = 10
    row = [Z]*even
    for j in range(-60, 61):
        if j:
            row[j % even] += F(1 if j > 0 else -1, j*j)
    even_matrix = [[row[(j-i) % even] for j in range(even)] for i in range(even)]
    alternating = mv(even_matrix, [(-1)**j for j in range(even)])
    assert any(row) and not any(alternating) and eliminate(even_matrix)[0] == 8
    print("PASS | (18)-(22) |", pairs, "gap expansions, Fourier pairing and",
          "truncated symbols at N = 9, 11, 17, 31")
    control("assert a nonzero alternating symbol at even N=10",
            lambda: any(alternating))


if __name__ == "__main__":
    check_moments()
    check_barrier()
    for size in [3, 5, 7]:
        polynomial_audit(size)
    exact_rank_audit()
    nine_site(['.09401559223950545', '.21314244438264537',
               '.33694775612637445', '.52784635057905382'],
              '-.238', '.108', '10', '.12', "near proposal N=9 seed")
    nine_site(['.1076605755001134', '.22985847303193258',
               '.34935632434411606', '.5342885159722451'],
              '-.41099364', '.08645322', '1.951', '.10009', "new N=9 witness")
    spectral_audit()
    print("PASS | all finite checks completed using exact arithmetic")
