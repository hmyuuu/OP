#!/usr/bin/env python3
"""PC-13161. Check the finite arithmetic in proof.md using only integers."""
import os
import sys

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS",
             "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"
if sys.flags.optimize:
    raise SystemExit("Refusing optimized Python. Run with python3 -I -S -B verify_all.py")

from fractions import Fraction as F
from itertools import product


class Invalid(Exception):
    pass


def require(ok, msg):
    if not ok:
        raise Invalid(msg)


def two(power):
    return F(1 << power) if power >= 0 else F(1, 1 << (-power))


def tail(rate, start):
    """Exact sum of 2**(-rate*m) for m >= start."""
    require(rate > 0 and start >= 1, "geometric tail does not converge")
    return two(-rate * start) / (1 - two(-rate))


def logbits(n):
    require(n >= 1, "positive integer required")
    return (n - 1).bit_length()


def lattice_incidence():
    # Unit faces incident on the origin. Use their actual vertex sets.
    faces = []
    for normal in range(3):
        a, b = [j for j in range(3) if j != normal]
        for u, v in product((-1, 1), repeat=2):
            faces.append(frozenset(tuple(u*i if k == a else v*j if k == b else 0
                                         for k in range(3))
                                   for i, j in product(range(2), repeat=2)))
    require(len(set(faces)) == 12, "face incidence")
    f = faces[0]
    adjacent = {frozenset(tuple(x+y for x, y in zip(p, v)) for v in g)
                for p in f for g in faces}
    require(len(adjacent) <= 4*len(faces), "degree estimate")
    return len(faces), len(adjacent)


def dyadic_sum(poly, degree):
    # Newton forward differences and sum_{j>=0} binom(j,k)/2^j = 2.
    values = [poly(r) for r in range(degree+2)]
    ans = 0
    for _ in range(degree+1):
        ans += 2*values[0]
        values = [b-a for a, b in zip(values, values[1:])]
    require(values == [0], "degree mismatch")
    return ans


def derive_losses():
    j, degree = lattice_incidence()
    dfs = 2*logbits(4*j)
    colored = dfs + logbits(3)
    b0 = 160
    # The geometric tail with m >= max(1,r-2) is largest relative
    # to 2^-r at r=3. Every further step multiplies the ratio by
    # 2^(1-(b0-colored)).
    rate = b0-colored
    require(rate > 1 and tail(rate, 1) <= F(1, 2), "logarithm Lipschitz")
    require(2*tail(rate, 1) <= two(-83), "bubble locality loss")
    shell_sum = dyadic_sum(lambda r: (4*r+9)**2*(r+1), 3)
    charge = two(-80)*(3 + 4*shell_sum)
    require(charge < F(1, 2), "local log cost must be below M/2")
    # Plane forest, root sizes, marked anchors, face counts, wall shapes.
    plane_sites = 4*2 + 2
    deletion = plane_sites*(2*logbits(4)+1+1) + 2 + 2*dfs
    wall_loss = deletion + 1 + 1   # natural logs, then geometric sum
    require(tail(b0-deletion-1, 1) <= two(-(b0-wall_loss)), "wall sum")
    # Ordered stack masses and sizes, corner placement, and face walk.
    stack = 1 + 1 + 2*logbits(4) + 2*dfs
    bubble = 3*logbits(4) + dfs
    # Each function here has nonincreasing consecutive ratios.
    for what, first, fn, bits in (
        ("stack vertex", 4, lambda m: m*m, 1),
        ("face count", 4, lambda m: 2*m, 1),
        ("bubble vertex", 1, lambda m: (2*m+2)**3, 6),
        ("chain displacement", 1, lambda m: (2*m+1)**3, 5),
    ):
        require(fn(first) <= two(bits*first) and
                F(fn(first+1), fn(first)) <= two(bits), what + " induction")
    # Coefficientwise check on the polynomial in r >= 0 for layer charges.
    def multiply(xs, ys):
        coeff = [0]*(len(xs)+len(ys)-1)
        for i, x in enumerate(xs):
            for k, y in enumerate(ys):
                coeff[i+k] += x*y
        return coeff
    lhs = multiply(multiply([1, 2], [1, 2]), [32, 16])
    rhs = multiply(multiply([9, 4], [9, 4]), [4, 4])
    require(all(x <= y for x, y in zip(lhs, rhs)), "locality polynomial")
    path = 1 + 2*logbits(3**3) + 2 + max(stack, bubble)
    total = wall_loss + path
    require((dfs, colored, deletion, wall_loss, stack, bubble, path, total)
            == (12, 14, 86, 88, 30, 18, 43, 131), "coding budget")
    loss = total + 1
    require(b0-loss >= 2, "insufficient geometric slack")
    print(f"geometry: {j} faces at a vertex, {degree} faces meeting a face (self included)")
    print(f"locality: shell sum {shell_sum}, log cost per mass <= {charge} < 1/2")
    print(f"bits per mass: deletion {deletion}, prescribed walls {wall_loss}, chains {path}")
    print(f"total {total}, rounded loss {loss}, minimum b {b0}")
    return b0, loss


def finite_geometry():
    # Exhaust the actual 2 by 2 by 2 spin box. Only disagreements with
    # the flat reference spins are stored. First coordinate is horizontal.
    sites = list(product(range(2), repeat=3))
    index = {p:i for i, p in enumerate(sites)}
    bonds = []
    for i, u in enumerate(sites):
        for axis, step in product(range(3), (-1, 1)):
            v = list(u)
            v[axis] += step
            j = index.get(tuple(v))
            if j is None or j > i:
                flat_crossing = (u[2] == 0) != (v[2] <= 0)
                bonds.append((i, j, -1 if flat_crossing else 1))
    require(len(bonds) == 36, "wrong number of undirected bonds")
    def excess(bits):
        return sum(sign for i, j, sign in bonds
                   if ((bits >> i) & 1) != (0 if j is None else (bits >> j) & 1))
    def spanning(bits):
        return any((bits >> i) & (bits >> j) & 1
                   for i, j, _ in bonds if j is not None and sites[i][0] != sites[j][0])
    minima = [min(excess(mask) for mask in range(1, 256) if pred(mask))
              for pred in (lambda mask: mask & 1, spanning)]
    require(minima == [4, 6], "small-box area check")
    print("exhaustive spin check: 256 configurations, minimum excess at site 4, across x 6")
    # Independent direct boundary-bond sum for the smallest transfer problem.
    for cap in (-1, 1):
        sums = [0, 0]
        for mask in range(256):
            signs = [1 if mask >> i & 1 else -1 for i in range(8)]
            cost = 0
            for i, u in enumerate(sites):
                for axis, step in product(range(3), (-1, 1)):
                    v = list(u)
                    v[axis] += step
                    j = index.get(tuple(v))
                    if j is not None and j < i:
                        continue
                    outside = cap if axis == 2 else 1-2*u[2]
                    cost += signs[i] != (outside if j is None else signs[j])
            sums[mask >> index[0, 0, 1] & 1] += 1 << (512*(36-cost))
        require(F(sums[1], sum(sums)) == center_defect(512, 1, cap),
                "direct end-cap sum disagrees with transfer")
    print("direct Boltzmann sum agrees with transfer for both 2x2x2 end caps")
    def check_claim(k):
        require(minima[1] >= k, f"actual minimum {minima[1]} is smaller than {k}")
    try:
        check_claim(7)
    except Invalid as error:
        print(f"negative control: REJECTED fictitious crossing cost 7 ({error})")
    else:
        raise Invalid("false area bound passed")


def check_profile(b, loss):
    rate = b-loss
    z = two(-2*rate)
    # Infinite geometric sum in depth. Top and bottom vanish after /R.
    lower = F(rate, b)-64*z/(1-z)
    require(lower > F(1, 6), "profile threshold")
    volume = F(rate, 8*b)-4*z/(1-z)
    require(volume > F(1, 48), "integrated profile threshold")
    deficit = 4*z/(1-z)
    require(deficit < F(1, 48) < volume, "template gap")
    print(f"shell slope at b={b}: {lower} > 1/6, integrated slope > 1/48")
    print("aligned deficit: template < 1/48 < lower bound for all other pure states")
    # Take S_R literally as the exterior shell of the 2R cube.
    R, a, k = 128, 1, 20
    exponent = 2*b*k - 2*rate*(R-a+1)
    bound = 2*(2*a)**3*two(exponent)
    require(bound == two(-764), "finite shell test")
    print(f"b={b}, R={R}, a={a}, k={k}: TV <= Pr[K>k] + 2^-764")


def center_defect(b, height, cap):
    """Probability of + at the first upper site. +/-1 on BOTH end caps."""
    require(cap in (-1, 1) and height >= 1, "bad end cap")
    # One bit per spin (1 = +). Each horizontal site has two side neighbors.
    states = range(16)
    edges = [(i, i ^ mask) for i in range(4) for mask in (1, 2) if not (i & mask)]
    plane = [sum(((s >> i) ^ (s >> j)) & 1 for i, j in edges) for s in states]
    dist = [[(s ^ t).bit_count() for t in states] for s in states]
    end = 15 if cap > 0 else 0
    def sweep(plus_side):
        # Multiply by 2^(4b) for each four-bond vertical cut and
        # 2^(12b) for each slice. All weights are integers.
        old = [int(s == end) for s in states]
        for _ in range(height):
            new = []
            for s in states:
                cost = plane[s]+2*dist[s][15 if plus_side else 0]
                value = sum(old[t] << (b*(4-dist[s][t])) for t in states)
                new.append(value << (b*(12-cost)))
            old = new
        return old
    low, high = sweep(True), sweep(False)
    weights = [high[t]*sum(low[s] << (b*(4-dist[s][t])) for s in states)
               for t in states]
    return F(sum(weights[1::2]), sum(weights))


def cap_width_exponent(b, h):
    """Bound log2 of the cap bracket width divided by q^4 before any spin sum."""
    require(h >= 2, "split and end layers must be distinct")
    square = set(product(range(2), repeat=2))
    sites = sorted(square)
    bounds = []
    for mask in range(1, 1 << len(sites)):
        bad = {x for i, x in enumerate(sites) if mask >> i & 1}
        perimeter = sum((x+dx, y+dy) not in bad for x, y in bad
                        for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)))
        bounds.append((perimeter, perimeter-len(bad)))
    middle = min(p for p, _ in bounds)
    end = min(p for _, p in bounds)
    require((middle, end) == (4, 3), "slice boundary minimum")
    crossing = 2*end + (h-2)*middle
    pair_bits = 2*(2*h)*len(square)
    return pair_bits - b*(crossing-4)


def approximation(loss):
    b = 512
    # Choose all tolerances before the finite Ising calculation.
    q4 = two(-4*b)
    allowance = two(-220)
    horizontal = 2*two(-6*(b-loss))
    require(tail(b-(loss-1), 6) <= horizontal, "horizontal tail")
    print(f"b={b}, q=2^-512: horizontal absolute remainder <= 2^-2279")
    cap_powers = {h: cap_width_exponent(b, h) for h in (2, 3)}
    for h, exponent in cap_powers.items():
        print(f"a priori 2x2x{2*h} cap width / q^4 <= 2^{exponent}")
    prior_radius = horizontal + q4*two(cap_powers[3]-1)
    require(prior_radius < two(-2278), "a priori combined error")
    print("a priori 2x2x6 midpoint absolute error < 2^-2278")
    print("target end-cap bracket width / q^4 <= 2^-220")
    prev = (F(0), F(1))
    for h in range(1, 4):
        lo, hi = (center_defect(b, h, c) for c in (-1, 1))
        require(prev[0] <= lo <= hi <= prev[1], "cap monotonicity")
        width = (hi-lo)/q4
        require(width > 0, "unexpected exact equality of distinct caps")
        if h in cap_powers:
            require(width <= two(cap_powers[h]), "cap path estimate failed")
        power = width.numerator.bit_length()-width.denominator.bit_length()
        power += int(width > two(power))
        require(two(power-1) < width <= two(power), "dyadic rounding")
        print(f"  2x2x{2*h} cap bracket width / q^4 <= 2^{power}")
        prev = lo, hi
    require((hi-lo)/q4 <= allowance, "cap error target")
    rad = (hi-lo)/2 + horizontal
    require(rad <= prior_radius and rad/q4 < two(-220), "midpoint error")
    require(lo-horizontal > (1-two(-220))*q4 and
            hi+horizontal < (1+two(-220))*q4, "simplified defect interval")
    print("exact cap widths respect both a priori bounds")
    print("infinite flat state: |2^2048 Pr[first upper spin is +] - 1| < 2^-220")


def main():
    b0, loss = derive_losses()
    check_profile(b0, loss)
    approximation(loss)
    finite_geometry()
    print("PASS: exact finite checks and error budgets. The infinite-volume argument is in proof.md.")


if __name__ == "__main__":
    main()
