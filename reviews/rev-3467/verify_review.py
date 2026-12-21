#!/usr/bin/env python3
"""Independent checks for PC-90395, issue 3467. Python 3.10+, standard library.

Run with no files to certify a fresh lower sum. Optionally pass --pinned-dir
pointing at the unpacked repository for a second sum using its integer trials.
No author code is imported or executed. See review.md for quadrature bounds.
"""
import argparse
import cmath
import hashlib
import math
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path


class Failure(Exception):
    pass


def require(ok, reason):
    if not ok:
        raise Failure(reason)


def reject(name, fn, *args):
    try:
        fn(*args)
    except Failure as err:
        print("REJECTED", name, "-", err)
    else:
        raise Failure("accepted mutation " + name)


# Nonnegative fixed-point enclosures, both endpoints scaled by R.
R = 10**24
Q = 10**7
R4 = R**4
ERR = R // 10**12
THRESHOLD = 72402 * R // 100000


def ceildiv(x, y):
    return -(-x // y)


def mul(x, y):
    return x[0]*y[0] // R, ceildiv(x[1]*y[1], R)


def sqrt_pair(x):
    return math.isqrt(x[0]*R), math.isqrt(x[1]*R)+1


def atan_inv(n):
    # First 24 terms end negative. The next term bounds the remainder.
    lo = hi = 0
    for j in range(24):
        d = (2*j+1)*n**(2*j+1)
        v = (-1)**j * R
        lo += v // d
        hi += ceildiv(v, d)
    return lo, hi + ceildiv(R, 49*n**49)


def pi_pair():
    x, y = atan_inv(5), atan_inv(239)
    return 16*x[0]-4*y[1], 16*x[1]-4*y[0]


PI = pi_pair()


def grid_b(i, n):
    # sin series through the negative term of degree 31, then one more.
    x = PI[0]*i // (2*n), ceildiv(PI[1]*i, 2*n)
    require(0 < x[0] <= x[1] < 2*R, "angular domain")
    term, xx = x, mul(x, x)
    lo = hi = 0
    for j in range(16):
        if j % 2:
            lo -= term[1]
            hi -= term[0]
        else:
            lo += term[0]
            hi += term[1]
        d = (2*j+2)*(2*j+3)
        a, b = mul(term, xx)
        term = a // d, ceildiv(b, d)
    s = lo, hi+term[1]
    require(0 < s[0] <= s[1] < R, "sine enclosure")
    return mul(s, s)


def small_exp(d):
    # exp(d/Q) for d/Q <= 2/5. Tail from term 25 is below twice it.
    require(0 <= d <= 2*Q//5, "small exponential domain")
    lo = hi = tl = th = R
    for j in range(1, 26):
        tl, th = tl*d // (Q*j), ceildiv(th*d, Q*j)
        if j < 25:
            lo += tl
            hi += th
    return lo, hi+2*th


def reciprocal(t):
    return R*R // t[1], ceildiv(R*R, t[0])


def exp_grid():
    up = small_exp(2*Q//5)
    down = reciprocal(up)
    x = {0: (R, R)}
    for j in range(1, 821):
        x[-j] = mul(x[1-j], down)
        if j <= 170:
            x[j] = mul(x[j-1], up)
    return x


X = exp_grid()


def enclosure(b, d):
    """Enclose M=2 I_1 and s=2 sqrt(ab) I_0 without elliptic functions."""
    require(0 < d <= 260*Q, "trial outside strip estimate")
    offset, rem = divmod(d, 2*Q//5)
    r = reciprocal(small_exp(rem))
    t = mul(r, X[-offset])
    a = mul(b, (R-t[1], R-t[0]))
    require(0 < a[0] <= a[1] < R and 9*(R-a[1]) > R, "range of a")
    # v=k/5, x=exp(2v), u=exp(-q-2v). Avoid subtracting to recover t.
    l0 = h0 = l1 = h1 = 0
    for k in range(-170-offset, 171):
        xl, xh = X[k]
        ul, uh = mul(r, X[-offset-k])
        dl = (R-a[1]+xl)*(R+ul)
        dh = (R-a[0]+xh)*(R+uh)
        fl = math.isqrt(R4 // dh)
        fh = math.isqrt(R4 // dl)+1
        l0 += fl
        h0 += fh
        l1 += fl*R // (R+xh)
        h1 += ceildiv(fh*R, R+xl)
    j0 = l0//5-ERR, ceildiv(h0, 5)+ERR
    j1 = l1//5-ERR, ceildiv(h1, 5)+ERR
    require(min(j0[0], j1[0]) > 0, "nonpositive quadrature")
    sb = sqrt_pair(b)
    p = mul(PI, sb)
    m = 2*a[0]*j1[0]//p[1], ceildiv(2*a[1]*j1[1], p[0])
    sa = sqrt_pair(a)
    s = 2*sa[0]*j0[0]//PI[1], ceildiv(2*sa[1]*j0[1], PI[0])
    return m, s


def check_cell(m, s):
    require(m[1] < R, "cannot certify M < 1")
    require(s[0] > R, "trial fails to beat baseline")


def check_sum(lo, threshold):
    require(lo > threshold, "lower sum fails threshold")


def fmt(v):
    return f"{v//R}.{v%R:024d}"


# Float-only proposals. No numerical sign here is trusted in a bound.
FLOAT_X = [math.exp(0.6*j) for j in range(-650, 71)]


def propose(b):
    left, right = 0, int(4*Q/math.sqrt(b))
    while right-left > 1:
        d = (left+right)//2
        t = math.exp(-d/Q)
        a = b*(1-t)
        start = 650-70-d//6000000
        require(start >= 0, "proposal range")
        val = sum(1/((1+x)*math.sqrt((1-a+x)*(1+t/x)))
                  for x in FLOAT_X[start:])
        if 0.6*a*val < math.pi*math.sqrt(b):
            left = d
        else:
            right = d
    return left-6


def certify(trials=None):
    pinned = trials is not None
    n, skip = (4096, 32) if pinned else (6144, 48)
    total_lo = total_hi = skip*R
    min_gap = min_excess = R
    prev = R
    for i in range(skip, n):
        b = grid_b(i, n)
        d = trials[i-skip] if pinned else propose(b[0]/R)
        m, s = enclosure(b, d)
        check_cell(m, s)
        require(s[0] > prev, f"unordered trials at cell {i}")
        prev = s[1]
        min_gap = min(min_gap, R-m[1])
        total_lo += s[0]
        total_hi += s[1]
        if pinned or i in (skip, n//2, n-1):
            delta = 5 if pinned else 15
            high, larger = enclosure(b, d+delta)
            require(high[0] > R and larger[0] > s[1], f"control at {i}")
            min_excess = min(min_excess, high[0]-R)
            if i == skip:
                reject(f"d+{delta} at {i}", check_cell, high, larger)
    lo, hi = total_lo//(2*n), ceildiv(total_hi, 2*n)
    check_sum(lo, THRESHOLD)
    print("n", n, "baseline", skip, "verified", n-skip,
          "min certified slack", fmt(min_gap))
    print("overshoots", n-skip if pinned else 3, "min excess", fmt(min_excess))
    print("lower rectangle sum in", fmt(lo), "..", fmt(hi))
    require(hi < 7241*R//10000, "unexpectedly high sum")
    reject("claim 0.7241 from this sum", check_sum, lo, 7241*R//10000)
    if pinned:
        require(lo < 7240214178978719103*R//10**19 < hi,
                "replay value outside independent enclosure")


def pinned_data(directory):
    folder = directory / "submission"
    data = (folder / "trials.txt").read_bytes()
    nums = list(map(int, data.split()))
    require(len(nums) == 4064, "trial count")
    require(hashlib.sha256(data).hexdigest() ==
            "f8481673054f99180a5e3718abb193caf2b8c918fae06eb1eb36122f83a09885",
            "trial file differs from pin")
    return nums


def solve(matrix, rhs):
    """Exact Gauss-Jordan elimination for a small nonsingular square system."""
    a = [row+[value] for row, value in zip(matrix, rhs)]
    for j in range(len(a)):
        p = next(i for i in range(j, len(a)) if a[i][j])
        a[j], a[p] = a[p], a[j]
        a[j] = [v/a[j][j] for v in a[j]]
        for i, row in enumerate(a):
            if i != j:
                a[i] = [x-row[j]*y for x, y in zip(row, a[j])]
    return [row[-1] for row in a]


def physical_max(rows, n):
    # Extremize over the untransformed planar equations and the real box.
    h = len(rows)
    best = [F(0)]*n
    for free in combinations(range(n), h):
        fixed = [i for i in range(n) if i not in free]
        mat = [[r[j] for j in free] for r in rows]
        # Simultaneous sign reversal lets one fixed coordinate be +1.
        for tail in product((-1, 1), repeat=len(fixed)-1):
            c = dict(zip(fixed, (1,)+tail))
            rhs = [-sum(r[i]*c[i] for i in fixed) for r in rows]
            c.update(zip(free, solve(mat, rhs)))
            if max(map(abs, c.values())) <= 1:
                require(all(sum(v*c[i] for i, v in enumerate(r)) == 0
                            for r in rows), "physical equation")
                best = [max(old, abs(c[i])) for i, old in enumerate(best)]
    return best


def interpolated(y, w, i, k):
    # Inverse Vandermonde transpose instead of computing cardinal products.
    costs = []
    for js in combinations([j for j in range(len(y)) if j != i], k):
        coef = solve([[y[j]**r for j in js] for r in range(k)],
                     [y[i]**r for r in range(k)])
        costs.append(sum(abs(v)*w[j] for j, v in zip(js, coef))/w[i])
    return min(costs)


def equal_vectors(actual, expected):
    require(actual == expected, "exact rational maxima differ")


def finite_tests():
    # Synthetic rational points on the unit semicircle permit exact arithmetic.
    # The fixed-ring linear algebra uses only distinctness and positive weights.
    cases = clipped = odd_errors = clip_errors = 0
    odd_example = clip_example = None
    for L in range(3, 11):
        n = (L+1)//2
        D = 2*L+1
        u = [F(j+1, n+2) for j in range(n)]
        z = [(1-v*v)/(1+v*v) for v in u]
        sine = [2*v/(1+v*v) for v in u]
        y = [s*s for s in sine]
        rad = [s/t for s, t in zip(sine, z)]
        b = [F(j+2, n*(n+3)//2) for j in range(n)]
        W = [D*b[j]*z[j]**(2*L) for j in range(n)]
        der = [abs(math.prod(x-v for v in y if v != x)) for x in y]
        for m in range(1, D+1):
            powers = range(m, D+1, 2)
            k = n-len(powers)
            require((k > 0) == (m >= D-2*n+3), "first frequency")
            if k <= 0:
                continue
            require(2*m > D, "polygon alias")
            exact = physical_max([[w*r**p for w, r in zip(W, rad)]
                                  for p in powers], n)
            base = [der[j]*b[j]*sine[j]**m for j in range(n)]
            weights = [v/z[j]**(m%2) for j, v in enumerate(base)]
            raw = [interpolated(y, weights, i, k) for i in range(n)]
            dual = [min(1, v) for v in raw]
            equal_vectors(exact, dual)
            cases += n
            clipped += dual.count(1)
            if raw != exact:
                clip_example = raw, exact
                clip_errors += sum(x != v for x, v in zip(raw, exact))
            if m % 2:
                bad = [min(1, interpolated(y, base, i, k)) for i in range(n)]
                if bad != exact:
                    odd_example = bad, exact
                    odd_errors += sum(x != v for x, v in zip(bad, exact))
    require(odd_errors > 0 and clip_errors > 0, "insensitive exact tests")
    print("exact rational targets", cases, "unit", clipped,
          "odd-factor discrepancies", odd_errors, "unclipped discrepancies", clip_errors)
    reject("omit odd factor", equal_vectors, *odd_example)
    reject("omit clipping", equal_vectors, *clip_example)


def polygon_test(phase_step):
    # Direct complex Fourier sums, including zero, unit and interior moduli.
    for m in (6, 9, 14):
        for c in (0j, 1j, 0.36-0.48j):
            atoms = [(cmath.exp(1j*(cmath.phase(c)+step+2*math.pi*j)/m), w/m)
                     for step, w in [(0, (1+abs(c))/2), (phase_step, (1-abs(c))/2)]
                     if w > 0 for j in range(m)]
            for l in range(2*m):
                v = sum(w*z**l for z, w in atoms)
                target = c if l == m else int(l == 0)
                require(abs(v-target) < 1e-12, "polygon spectrum")


def transform_test(sign=1):
    # Numerical quadrature of both sides of (7) off the support.
    # Integrate the band density itself, without using the asserted transform.
    n = 512
    u = [math.sin(math.pi*(j+0.5)/(2*n))**2 for j in range(n)]
    worst = 0.
    for b in (0.72, 0.9, 1.):
        def nu_weights(a):
            return [a*r/(2*n*math.sqrt((1-a*r)*(b-a*r))) for r in u]
        lo, hi = 0., b
        for _ in range(54):
            mid = (lo+hi)/2
            if sum(nu_weights(mid)) < .5:
                lo = mid
            else:
                hi = mid
        a = (lo+hi)/2
        nu = list(zip([a*r for r in u], nu_weights(a)))
        s = 2*math.sqrt(a*b)*sum(w/t for t, w in nu)
        if b == 1.:
            require(abs(a-.75) < 1e-12 and abs(s-math.sqrt(3)) < 1e-12,
                    "endpoint solution")
        angle = math.asin(math.sqrt(a))
        sig = [(math.sin(angle*(j+.5)/n)**2, angle/(n*math.pi)) for j in range(n)]
        for r in u:
            x = a+(b-a)*r
            root = math.sqrt((x-a)*(b-x))
            rho = root/(math.pi*x)*sum(w/(x-t) for t, w in nu)
            require(0 < rho < .5/(math.pi*math.sqrt(x*(1-x))), "band cap")
            sig.append((x, math.pi*root*rho/n))
        worst = max(worst, abs(sum(w for _, w in sig)-(s-1)/2))
        for z in (-.3+.2j, .5+.4j, 1.2+.3j):
            branch = cmath.sqrt(z-a)*cmath.sqrt(z-b)
            lhs = s/(2*z)-sum(w/(z-x) for x, w in sig)
            rhs = sign*branch/z*sum(w/(z-t) for t, w in nu)
            worst = max(worst, abs(lhs-rhs))
    require(worst < 2e-5, "mass or off-axis transform discrepancy")
    print("band cap, mass, nine transform samples passed, max error %.3g" % worst)


def historical():
    # Evaluate the integrated expression in #3453 before its weakening.
    pi, rt = math.pi, math.sqrt(3)
    x0 = (1+2/pi)/rt
    pref = .5 + 2/pi**2*(pi/2-.5-1484/50000)
    original = (math.asin(1/rt)+math.sqrt(2))/pi
    titov = pref+rt/pi*(math.sqrt(1-x0*x0)-x0*math.acos(x0))
    weakened = pref+rt/pi*2*math.sqrt(2)*(1-x0)**1.5/3
    require(.71771541916 < titov < .71771541917 and weakened > .7176,
            "prior lower bounds")
    print("prior expressions (float) proposal %.12f weakened %.12f full %.12f"
          % (original, weakened, titov))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pinned-dir", type=Path, help="extracted repository root")
    args = parser.parse_args()
    historical()
    finite_tests()
    polygon_test(math.pi)
    print("nine polygon mixtures passed")
    reject("coincident polygon phases", polygon_test, 0.)
    transform_test()
    reject("reverse radical branch", transform_test, -1)
    print("Independent integer enclosures on fresh grid")
    certify()
    if args.pinned_dir is not None:
        print("Independent integer enclosures on pinned grid")
        certify(pinned_data(args.pinned_dir))
    print("PASS")


if __name__ == "__main__":
    main()
