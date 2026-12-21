#!/usr/bin/env python3
"""PC-3600. Single-process stdlib checks. Run with python3 -B -IS -W error verify_all.py."""
import os
for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"

from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, factorial, prod

if not __debug__:
    raise SystemExit("Do not use -O: verification requires normal mode.")


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def negative(name, check):
    try:
        check()
    except ValueError as exc:
        print("Negative control rejected:", name, "-", str(exc))
    else:
        raise RuntimeError("Negative control passed: " + name)


def sign(a):
    return (-1)**sum(x > y for i, x in enumerate(a) for y in a[i+1:])


@lru_cache(None)
def fourth(a):
    # Coefficient of an ordered monomial in Vandermonde^4, a decreasing.
    if len(a) < 2:
        return 1
    top = 4*(len(a)-1)
    gap = top-a[0]
    if gap < 0:
        return 0
    if gap == 0:
        return fourth(a[1:])
    total = 0
    for j, b in enumerate(a[1:], 1):
        other = a[1:j]+a[j+1:]
        for h in range(1, min(gap, b)+1):
            total += fourth((a[0]+h,)+tuple(sorted(other+(b-h,), reverse=True)))
    result, rem = divmod(-4*total, gap)
    require(rem == 0, "nonintegral Vandermonde coefficient")
    return result


def partitions(count, total, cap):
    if count == 0:
        if total == 0:
            yield ()
        return
    for first in range((total+count-1)//count, min(cap, total)+1):
        for rest in partitions(count-1, total-first, first):
            yield (first,)+rest


def modified(n):
    # G = det[d_i^(j-1)] det[z_i^(j-1)]^4. Encode a multiset by
    # counts in base 2^bits, and split the determinant by rows.
    bits = n.bit_length()
    top = 4*(n-1)
    keys = [1 << (bits*j) for j in range(top+n)]
    fac = [factorial(j) for j in range(top+1)]
    tab = {}
    for a in partitions(n, 2*n*(n-1), top):
        c = fourth(a)
        if c:
            tab[sum(keys[i] for i in a)] = c*prod(fac[i] for i in a)
    fourth.cache_clear()
    left = n//2
    perms = {}
    for size in {left, n-left}:
        for b in combinations(range(n), size):
            perms[b] = [(p, sign(p)) for p in permutations(b)]
    splits = []
    for b in combinations(range(n), left):
        rest = tuple(i for i in range(n) if i not in b)
        splits.append((sign(b+rest), b, rest))

    @lru_cache(maxsize=12000)
    def minor(a, b):
        entries = {}
        for p, sg in perms[b]:
            key = sum(keys[x+y] for x, y in zip(a, p))
            entries[key] = entries.get(key, 0)+sg
        return tuple((k, v) for k, v in entries.items() if v)

    ans = {}
    lookup = tab.get
    for down in partitions(n, n*(n-1), top-(n-1)):
        a = tuple(i+j for i, j in enumerate(reversed(down)))
        lo, hi = a[:left], a[left:]
        value = 0
        for sg, b, rest in splits:
            right = minor(hi, rest)
            for key, mul in minor(lo, b):
                t = 0
                for add, coeff in right:
                    t += coeff*lookup(key+add, 0)
                value += sg*mul*t
        if value:
            c, rem = divmod(value, prod(fac[i] for i in a))
            require(rem == 0, "bad derivative")
            ans[a] = c
    minor.cache_clear()
    return ans


def brute(n, m=3):
    # Directly multiply all factors (z_j-z_i)^(m+1), then differentiate.
    poly = {(0,)*n: 1}
    for i, j in combinations(range(n), 2):
        tmp = {}
        for a, c in poly.items():
            for d in range(m+2):
                b = list(a)
                b[i] += d
                b[j] += m+1-d
                b = tuple(b)
                tmp[b] = tmp.get(b, 0)+(-1)**d*comb(m+1, d)*c
        poly = tmp
    out = {}
    for p in permutations(range(n)):
        sg = sign(p)
        for a, c in poly.items():
            b = tuple(x-y for x, y in zip(a, p))
            if b[0] < 0 or any(x >= y for x, y in zip(b, b[1:])):
                continue
            v = prod(factorial(x)//factorial(y) for x, y in zip(a, b))
            out[b] = out.get(b, 0)+sg*c*v
    return {a: c for a, c in out.items() if c}


def norm_coeff(state, central):
    # If central, apply product_i d_i first, then product_i (d_i - bar t).
    n = len(next(iter(state)))
    out = [dict() for _ in range(n+1)]
    for a, c in state.items():
        if central:
            if a[0] == 0:
                continue
            c *= prod(a)
            a = tuple(x-1 for x in a)
        for ds in product(range(2), repeat=n):
            b = tuple(x-d for x, d in zip(a, ds))
            if b[0] < 0 or any(x == y for x, y in zip(b, b[1:])):
                continue
            j = n-sum(ds)
            sector = out[j]
            sector[b] = sector.get(b, 0)+c*prod(x for x, d in zip(a, ds) if d)
    return [sum(c*c*prod(factorial(x) for x in b) for b, c in s.items()) for s in out]


def mean(w, x):
    values = [c*x**j for j, c in enumerate(w)]
    return Q(sum(i*t for i, t in enumerate(values)), sum(values))


def disk():
    print("Projected disk, m=3. Phases in turns. x=|eta|^2/(2 ell^2).")
    print("N terms   x  one(single)   two(single)   two(full)    two(single)-x/3   two(single)-one")
    for n in range(3, 8):
        state = modified(n)
        if n <= 4:
            require(state == brute(n), "independent projection disagrees")
        require(all(sum(a) == 3*n*(n-1)//2 for a in state), "degree")
        w1, w2 = (norm_coeff(state, b) for b in (False, True))
        for x in (2, 4, 6, 8, 10, 12):
            a, b = mean(w1, x), mean(w2, x)
            full = mean([0]+w2, x)
            require(full-b == 1, "anti-fermion phase")
            print(f"{n} {len(state):5d}  {x:2d}   "+"   ".join(f"{float(y):12.8f}" for y in
                  (a, b, full, b-Q(x, 3), b-a)))
        if n == 7:
            certify_disk(w1, w2)
            print("N=7 exact two(single)-one at x=8:", mean(w2, 8)-mean(w1, 8))


def certify_disk(w1, w2):
    # Bound D = (x W2' W1 - x W1' W2)/(W1 W2) over all of [7,9].
    d = len(w1)+len(w2)-2
    top, bot = [0]*(d+1), [0]*(d+1)
    for j, a in enumerate(w1):
        for k, b in enumerate(w2):
            top[j+k] += (k-j)*a*b
            bot[j+k] += a*b
    for t in range(140, 180):
        # x=(t+(t+1)u)/(20(1+u)), multiply by (20(1+u))^d.
        num, den = [0]*(d+1), [0]*(d+1)
        for i in range(d+1):
            for j in range(i+1):
                f = 20**(d-i)*comb(i, j)*t**(i-j)*(t+1)**j
                for k in range(d-i+1):
                    g = f*comb(d-i, k)
                    num[k+j] += g*top[i]
                    den[k+j] += g*bot[i]
        for a, b in zip(num, den):
            require(840*b < 1000*a < 972*b, "interval certificate")
    print("Certified N=7: 0.840 < two(single)-one < 0.972 throughout 7 <= x <= 9.")


def transpose(A):
    return list(zip(*A))


def mm(A, B):
    cols = transpose(B)
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in A]


def determinant(A):
    return sum(sign(p)*prod(A[i][j] for i, j in enumerate(p)) for p in permutations(range(len(A))))


def inverse(A):
    n = len(A)
    B = [list(map(Q, row))+[Q(i == j) for j in range(n)] for i, row in enumerate(A)]
    for i in range(n):
        pivot = B[i][i]
        require(pivot > 0, "positive Gram pivot")
        B[i] = [x/pivot for x in B[i]]
        for j in range(n):
            if i != j:
                x = B[j][i]
                B[j] = [u-x*v for u, v in zip(B[j], B[i])]
    return [row[n:] for row in B]


def adj(A, F):
    return transpose([[Q(x, comb(F, i)) for x in row] for i, row in enumerate(A)])


def projector(A, F):
    H = adj(A, F)
    return mm(mm(A, inverse(mm(H, A))), H)


def jets(s, F, t):
    return [[comb(F, i)*prod(range(i-j+1, i+1))*u**(i-j) if i >= j else 0
             for u in (0, t) for j in range(s)] for i in range(F+1)]


def mult_matrix(D, r, t):
    return [[comb(r, i-j-r)*(-t)**(2*r-i+j) if r <= i-j <= 2*r else 0
             for j in range(D+1)] for i in range(D+2*r+1)]


def jet_turns(s, F, x):
    # Independent Cauchy-Binet calculation of the norm's log derivative.
    num, den = 0, 0
    for I in combinations(range(s, F+1), s):
        power = sum(I)-s*(s-1)//2
        v = prod(comb(F, i) for i in I)*prod((x2-x1)**2 for x1, x2 in combinations(I, 2))
        weight = v*x**power
        num += weight*power
        den += weight
    return Q(num, den)


def exact_sphere(m, n, t, wrong=False):
    D, r = m*(n-1), m-1
    F = D+2*r
    nu = Q(n, D+1)
    M, J, E = mult_matrix(D, r, t), jets(r, F, t), jets(1, F, t)
    S, H, B = (projector(a, F) for a in (M, J, E))
    require(all(S[i][j]+H[i][j] == (i == j) for i in range(F+1) for j in range(F+1)),
            "complement identity")
    occ = [nu*S[i][i]+B[i][i] for i in range(F+1)]
    require(sum(occ) == n+2 and occ[0] == 1 and all(0 <= x <= 1 for x in occ),
            "occupations")
    L = sum(i*x for i, x in enumerate(occ))
    beta = Q(r*r, m)
    # Full rigid rotation of the occupied exterior state, including CFT phase.
    direct = L - Q(n*D, 2) - 2*r*n - beta
    predicted = jet_turns(1, F, t*t) - nu*jet_turns(r, F, t*t) + (nu*r*r-beta)
    if wrong:
        predicted += beta
    require(predicted == direct, "direct angular momentum differs from jet formula")
    return direct, occ


def general_tangent(m, n, points, speeds):
    """Check (9) along eta_a(t)=points[a]+i*t*speeds[a] at t=0."""
    r, D = m-1, m*(n-1)
    k = len(points)
    b, F = k*r, D+k*r
    # p and dp/i, in descending powers of z.
    p, dp = [Q(1)], [Q(0)]
    for a, v in zip(points, speeds):
        for _ in range(r):
            p, dp = ([x-a*y for x, y in zip(p+[0], [0]+p)],
                     [x-a*y-v*z for x, y, z in zip(dp+[0], [0]+dp, [0]+p)])
    # Independent current-mode exponential recurrence for the factors of p.
    h = [sum(a**j for a in points) for j in range(b+1)]
    coeff = [Q(1)]
    for j in range(1, b+1):
        coeff.append(-Q(r, j)*sum(h[l]*coeff[j-l] for l in range(1, j+1)))
    require(coeff == p, "current-mode polynomial")

    def mult(poly):
        return [[poly[b-i+j] if 0 <= i-j <= b else 0
                 for j in range(D+1)] for i in range(F+1)]

    def jet_derivative(order):
        return [[comb(F, i)*prod(range(i-j-order+1, i+1))*a**(i-j-order)*v**order
                 if i >= j+order else 0 for a, v in zip(points, speeds) for j in range(r)]
                for i in range(F+1)]

    def gram_deriv(A, V):
        H = adj(A, F)
        T = mm(inverse(mm(H, A)), mm(H, V))
        return sum(row[i] for i, row in enumerate(T))

    sea = -gram_deriv(mult(p), mult(dp))
    holes = gram_deriv(jet_derivative(0), jet_derivative(1))
    winding = sum(Q(speeds[i]-speeds[j], points[i]-points[j])
                  for i, j in combinations(range(k), 2))
    require(sea+holes == r*r*winding and winding, "determinant phase tangent")
    print(f"m={m}, k={k}: current modes and non-rigid tangent verified, A_U+A_r = {sea+holes}.")


def polar_decimal():
    # Independent lift to four electrons. D=3, N=4, k=2, centres 0,1.
    from decimal import Decimal as Z, localcontext
    A, data = exact_sphere(3, 2, 1)
    with localcontext() as ctx:
        ctx.prec = 70
        M = mult_matrix(3, 2, 1)
        U = [[Z(x)*(Z(comb(3, j))/comb(7, i)).sqrt()/4 for j, x in enumerate(row)]
             for i, row in enumerate(M)]
        for _ in range(32):
            g = mm(transpose(U), U)
            U = mm(U, [[(3*(i == j)-x)/2 for j, x in enumerate(row)] for i, row in enumerate(g)])
        G = mm(transpose(U), U)
        require(max(abs(x-(i == j)) for i, row in enumerate(G) for j, x in enumerate(row))
                < Z('1e-56'), "polar iteration")
        E = [[Z(i == 0), Z(comb(7, i)).sqrt()] for i in range(8)]
        occ = [Z(0)]*8
        norm = Z(0)
        for I in combinations(range(8), 4):
            def amp(j, k):
                return determinant([[U[i][j], U[i][k]]+E[i] for i in I])
            # (z2-z1)^3 has orthonormal Slater amplitudes 1, -1.
            w = (amp(0, 3)-amp(1, 2))**2
            norm += w
            for i in I:
                occ[i] += w
        occ = [v/norm for v in occ]
        def dec(x):
            return Z(x.numerator)/x.denominator
        require(abs(norm-2*(2**7-1)) < Z('1e-55'), "exterior norm")
        require(max(abs(v-dec(q)) for v, q in zip(occ, data)) < Z('1e-55'), "exterior lift")
        expect = sum(i*v for i, v in enumerate(occ))-11-Z(4)/3
        require(abs(expect-dec(A)) < Z('1e-55'), "Berry from exterior amplitudes")
        print("4-electron polar iteration and direct Slater lift agree with rational checks to 1e-55.")


def trial_moments(m, count):
    """Integrate the excess number and (x-1) moment of one or two stacked trial defects."""
    # After angle integration the excess is exp(-x) times a polynomial in x.
    coeff = [(int(j < count) - Q(1, m))/factorial(j) for j in range(count*(m-1))]
    number = sum(c*factorial(j) for j, c in enumerate(coeff))
    radial = sum(c*factorial(j+1) for j, c in enumerate(coeff))
    return number, radial-number


def spin_comparison():
    print("Flat local number and density moments. Mixed comparison assumes screening and vacuum fusion.")
    for m in (3, 5, 7):
        number, jt = trial_moments(m, 1)
        pair_number, jtt = trial_moments(m, 2)
        require((number, pair_number) == (Q(1, m), Q(2, m)), "trial excess numbers")
        require(jt == -Q((m-1)*(m-2), 2*m), "single trial moment")
        require(jtt == 1-Q((m-1)*(2*m-3), m), "stacked trial moment")
        identical = (2*jt-jtt) % 1
        require(identical == Q(1, m), "identical moment combination")

        # arXiv:2306.13972 (15), then the mutual relation after arXiv:2211.07788 (9).
        # Set J_ab = 0 mod 1 as an extra hypothesis. No mixed path is computed.
        jh, je = (Q(p, 2)-Q(p*p, 2*m) for p in (1, -1))
        mixed, expected = jt+jh, je+jh
        require(expected == -Q(1, m), "conventional mutual sign")
        require((mixed-expected) % 1 == Q(m-1, 2*m), "mutual discrepancy modulo one")
        if m == 3:
            require((jt, jtt, jh, je, mixed, expected) ==
                    (-Q(1, 3), -1, Q(1, 3), -Q(2, 3), 0, -Q(1, 3)), "m=3 comparison")
        print(f"m={m} excess={number} J_T={jt} J_TT={jtt} (2J_T-J_TT) mod 1={identical}")
        print(f"  J_H={jh} J_E={je} (J_T+J_H) mod 1={mixed % 1} "
              f"J_E+J_H={expected} mismatch mod 1={(mixed-expected) % 1}")


def flat():
    print("Flat limit, m=3. Identical-defect trial Berry remainder in turns after AB subtraction.")
    for x in (4, 8, 12, 16, 20, 24, 32, 40):
        # Taylor bounds on exp(x) and reciprocal interval for exp(-x).
        k = 180
        s = sum(Q(x**j, factorial(j)) for j in range(k+1))
        tail = Q(x**(k+1), factorial(k+1))/(1-Q(x, k+2))
        a, b = 1/(s+tail), 1/s
        def D(y):
            return 1-(2+x*x)*y+y*y
        require(0 < a < b < 1 and D(b) > 0, "jet denominator")
        h = 2+x*x-2*x
        lo = x*a/(1-a)-x*b*(h-2*a)/(3*D(b))
        hi = x*b/(1-b)-x*a*(h-2*b)/(3*D(a))
        require(lo <= hi < 0 and hi-lo < Q(1, 10**40), "exponential enclosure")
        print(f"x={x:2d}   {float(lo): .12e}    (rational interval width < 1e-40 before display)")
    y = Q(1, 26000000000)
    require(sum(Q(24**j, factorial(j)) for j in range(80)) > 1/y, "exp(24) bound")
    require(24*y/(1-y)+24*(24**2+2)*y/(3*(1-(24**2+2)*y)) < Q(2, 10**7), "tail")
    print("Certified |remainder| < 2e-7 turns for x >= 24 by the decreasing majorant.")


def main():
    disk()
    negative("omitted fractional monodromy correction", lambda: exact_sphere(3, 2, 1, True))
    print("Sphere. One centre at 0 and one at t. Normalized Berry turns, including AB.")
    for m, n, t in ((3, 2, 1), (3, 4, Q(1, 2)), (5, 3, Q(2, 3)), (7, 2, Q(1, 3))):
        turn, _ = exact_sphere(m, n, t)
        print(f"m={m} n={n} t={t}   {turn}  ({float(turn):.10f})")
    general_tangent(3, 4, [Q(-2, 5), Q(0), Q(3, 7)], [1, -2, 4])
    general_tangent(5, 3, [Q(-1, 2), Q(0), Q(1, 5), Q(2, 3)], [2, 1, 0, -1])
    polar_decimal()
    spin_comparison()
    flat()
    print("All checks passed.")


if __name__ == "__main__":
    main()
