#!/usr/bin/env python3
"""Exact finite checks for PC-6886. No data files, numerical libraries or network."""

import sys
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import factorial

if not __debug__:
    raise SystemExit("Refusing optimized Python. Run without -O.")


class CheckFailed(Exception):
    pass


def check(value, message):
    if not value:
        raise CheckFailed(message)


def negative_control(name, test):
    try:
        test()
    except CheckFailed as rejected:
        print("REJECTED", name, "-", rejected)
        return
    raise CheckFailed("Undetected mutation " + name)


# Complex arithmetic over Q, using pairs (real, imaginary).
ZERO = (F(0), F(0))
ONE = (F(1), F(0))
IPOW = (ONE, (F(0), F(1)), (F(-1), F(0)), (F(0), F(-1)))


def conj(x):
    return x[0], -x[1]


def neg(x):
    return -x[0], -x[1]


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def mul(x, y):
    return x[0]*y[0] - x[1]*y[1], x[0]*y[1] + x[1]*y[0]


def norm2(x):
    return x[0]**2 + x[1]**2


def inv(x):
    return x[0]/norm2(x), -x[1]/norm2(x)


def delta(x, y):
    return add(x, neg(y))


def subsets(t):
    for size in range(len(t)+1):
        yield from combinations(t, size)


def complement(t, s):
    return tuple(j for j in t if j not in s)


def pfaffian_function(entries):
    """Signed first-row expansion, reusing ordered principal minors."""
    @lru_cache(None)
    def pf(t):
        if not t:
            return ONE
        if len(t) % 2:
            return ZERO
        ans = ZERO
        for j in range(1, len(t)):
            e = entries[t[0], t[j]]
            if e != ZERO:
                term = mul(e, pf(t[1:j]+t[j+1:]))
                ans = add(ans, term if j % 2 else neg(term))
        return ans
    return pf


def wick_function(pair):
    @lru_cache(None)
    def wick(t):
        if not t:
            return F(1)
        if len(t) % 2:
            return F(0)
        return sum(pair[t[0], t[j]]*wick(t[1:j]+t[j+1:])
                   for j in range(1, len(t)))
    return wick


def match_sum(data, pair, sign):
    """All partial matchings via the union of covered vertices."""
    wick = wick_function(pair)
    return {t: sum(sign**(len(s)//2)*wick(s)*data[complement(t, s)]
                   for s in subsets(t) if len(s) % 2 == 0) for t in data}


class Example:
    def __init__(self, pts, plane=False, boundary=()):
        self.pts = tuple((F(x), F(y)) for x, y in pts)
        self.sites = tuple(range(len(pts)))
        self.aux = tuple(range(-len(boundary), 0))
        self.slots = tuple(range(2*len(pts)))
        self.plane = plane
        zz = dict(zip(self.aux, [(F(x), F(0)) for x in boundary]))
        for j, z in enumerate(self.pts):
            zz[2*j] = z
            zz[2*j+1] = conj(z)
        self.mat = {(a, b): inv(delta(zz[a], zz[b]))
                    if a != b and (not plane or a % 2 == b % 2) else ZERO
                    for a in zz for b in zz}
        self.pair = {(a, b): 1/norm2(delta(self.pts[a], self.pts[b]))
                     for a in self.sites for b in self.sites if a != b}
        pf = pfaffian_function(self.mat)
        self.prefactor = inv(pf(self.aux))
        self.M = {t: self.normalize(t, pf(self.indices(t))) for t in subsets(self.sites)}
        self.R = match_sum(self.M, self.pair, -1)
        if plane:
            # Independent Pfaffian on n slots, instead of the 2n-slot construction.
            small = pfaffian_function({(a, b): inv(delta(z, u))
                                       for a, z in enumerate(self.pts)
                                       for b, u in enumerate(self.pts) if a != b})
            for t in self.M:
                check(self.M[t] == norm2(small(t)), "plane Pfaffian " + str(t))
        check(match_sum(self.R, self.pair, 1) == self.M, "matching inversion")

    def indices(self, t):
        return self.aux + tuple(k for j in t for k in (2*j, 2*j+1))

    def normalize(self, t, val):
        re, im = mul(self.prefactor, mul(IPOW[len(t) % 4], val))
        check(im == 0, "nonreal normalized Pfaffian " + str(t))
        return re

    def near_expansion(self, cutoff2, allow_double=False):
        """Enumerate partial matchings of near slots, leaving one bounded minor."""
        near = {key for key, p in self.pair.items() if p*cutoff2 > 1}
        far_pairs = {key: (F(0) if key in near else p)
                     for key, p in self.pair.items()}
        edges = {(a, b) for a in self.slots for b in self.slots
                 if a % 2 == b % 2 and (a//2, b//2) in near}
        bounded = pfaffian_function({key: ZERO if key in edges else entry
                                     for key, entry in self.mat.items()})

        def expand(t, start, used):
            if start == len(t):
                return bounded(t)
            # Skip the current slot, or move a near pair to the front.
            result = expand(t, start+1, used)
            a = t[start]
            for j in range(start+1, len(t)):
                b = t[j]
                pair = (a//2, b//2)
                if (a, b) not in edges or (not allow_double and pair in used):
                    continue
                minor = t[:start]+t[start+1:j]+t[j+1:]
                term = mul(self.mat[a, b], expand(minor, start, used | {pair}))
                result = add(result, term if (j-start) % 2 else neg(term))
            return result

        out = {t: self.normalize(t, expand(self.indices(t), len(self.aux), set()))
               for t in self.M}
        return match_sum(out, far_pairs, -1)


def check_spherical_rotation(ex):
    # SU(2) action z -> (z+1)/(1-z), at points away from its pole.
    transformed = [mul(add(z, ONE), inv(delta(ONE, z))) for z in ex.pts]
    rotated = Example(transformed, plane=True)
    weights = [2/(1+norm2(z)) for z in ex.pts]
    new_weights = [2/(1+norm2(z)) for z in transformed]
    for t in ex.R:
        old, new = ex.R[t], rotated.R[t]
        for j in t:
            old /= weights[j]
            new /= new_weights[j]
        check(old == new, "rotation covariance of remainder")
    print("PASS spherical weight identity on", len(ex.R), "subsets")


def check_counting(limit):
    count = 0
    for n in range(1, limit+1):
        for ell in range(n//2+1):
            far = factorial(n)//(2**ell*factorial(ell)*factorial(n-2*ell))
            check(far <= 2**n*n**ell, "far count")
            nslots = 2*(n-2*ell)
            for k in range(n-2*ell+1):
                near = factorial(nslots)//(2**k*factorial(k)*factorial(nslots-2*k))
                check(near <= 2**(2*n)*(2*n)**k, "near count")
                m = n-2*ell-k
                exponent = ell+k+F(m, 2)-F(1, 3)*(F(k, 2)-2*ell-m)
                check(exponent == F(5*n, 6), "cutoff exponent")
                count += 1
        if n >= 4 and n % 2 == 0:
            check(F(n, n-1) <= F(4, 3) and n-2 >= F(n, 2), "cycle exponents")
    print("PASS matching counts and cutoff exponents on", count, "triples")


def parity_vectors(n, target):
    for first in product((-1, 1), repeat=n-1):
        last = target
        for v in first:
            last *= v
        yield first + (last,)


def check_discrete_sampling(ex, reverse=False):
    """Use (6) on a finite space with zero density on tuples with repeats.

    Work on unordered sets after summing n! permutations. For any proper
    subset the algebraic factor b_n**k is common to the signs, and the
    integer sign sum must be exactly zero. Only b_n**n needs evaluation.
    """
    w = [F(j+1, 2*j+3) for j in ex.sites]
    raw = {}
    totals = {}
    for t, value in ex.R.items():
        if not t or value == 0:
            continue
        mass = abs(value)
        for j in t:
            mass *= w[j]
        raw[t] = mass
        totals[len(t)] = totals.get(len(t), F(0)) + mass
    moments = dict.fromkeys(ex.R, F(0))
    # Zero layers and N larger than the site count give the zero sample.
    zero_prob = 1-sum(F(1, 2**n) for n in totals)
    moments[()] = zero_prob
    terms = 0
    for t, mass in raw.items():
        n = len(t)
        I_n = totals[n]*factorial(n)
        prob = F(1, 2**n)*factorial(n)*mass/I_n
        b_power = 2**n*I_n/factorial(n)
        target = 1 if ex.R[t] > 0 else -1
        signs = list(parity_vectors(n, -target if reverse else target))
        terms += len(signs)
        check(len(signs) == len(set(signs)) == 2**(n-1), "sign count")
        for local in subsets(tuple(range(n))):
            total = 0
            for row in signs:
                value = 1
                for j in local:
                    value *= row[j]
                total += value
            if 0 < len(local) < n:
                check(total == 0, "proper subset of signs")
                continue
            moment = prob*total/len(signs)
            if local:
                moment *= b_power
                for j in t:
                    moment /= w[j]
            moments[tuple(t[j] for j in local)] += moment
    check(moments[()] == 1 and zero_prob >= 0, "total probability")
    check(moments == ex.R, "sampled residual differs from target")
    # Use a sum over all choices of Gaussian labels, independently of (4).
    wick = wick_function(ex.pair)
    for t in ex.M:
        full = sum(wick(complement(t, s))*moments[s] for s in subsets(t))
        check(full == ex.M[t], "sampled full moment " + str(t))
    return terms


def positive_pivots(matrix):
    """Exact symmetric elimination without row exchanges."""
    a = [row[:] for row in matrix]
    n = len(a)
    for k in range(n):
        pivot = a[k][k]
        check(pivot > 0, "nonpositive pivot " + str(k))
        for i in range(k+1, n):
            factor = a[i][k]/pivot
            for j in range(k+1, n):
                a[i][j] -= factor*a[k][j]
    return n


def check_repeated_labels(ex):
    """Finite analogue with rational amplitudes and adjusted probabilities.

    It tests overlap and positivity without a numerical approximation to
    any continuum integral. Use b=16 and p(t)=|R_t| prod(w)/b**len(t).
    A finite positive Gaussian matrix is obtained by diagonal dominance.
    """
    sites = ex.sites
    cov = ex.pair.copy()
    for j in sites:
        cov[j, j] = 1+sum(cov[j, k] for k in sites if k != j)
    positive_pivots([[cov[j, k] for k in sites] for j in sites])
    wick = wick_function(cov)
    jumps = []
    for t, value in ex.R.items():
        if not t or value == 0:
            continue
        amplitude = [F(16*(j+2)) for j in t]
        p = abs(value)/2**(len(t)-1)
        for x in amplitude:
            p /= x
        for signs in parity_vectors(len(t), 1 if value > 0 else -1):
            vals = [F(0)]*len(sites)
            for j, x, sign in zip(t, amplitude, signs):
                vals[j] = sign*x
            jumps.append((p, vals))
    rest = 1-sum(p for p, _ in jumps)
    check(rest > 0, "finite law exceeds mass one")
    jumps.append((rest, [F(0)]*len(sites)))

    @lru_cache(None)
    def sample_moment(t):
        result = F(0)
        for p, vals in jumps:
            term = p
            for j in t:
                term *= vals[j]
                if not term:
                    break
            result += term
        return result

    @lru_cache(None)
    def full(t):
        # Split positions, not labels. This retains binomial multiplicities.
        ans = F(0)
        inds = tuple(range(len(t)))
        for subset in subsets(inds):
            g = tuple(t[r] for r in subset)
            js = tuple(t[r] for r in inds if r not in subset)
            ans += wick(g)*sample_moment(js)
        return ans

    for t in ex.M:
        check(full(t) == ex.M[t], "rational finite model " + str(t))
    basis = [()] + [(i,) for i in sites] + [(i, j) for i in sites for j in sites if i <= j]
    gram = [[full(tuple(sorted(x+y))) for y in basis] for x in basis]
    return positive_pivots(gram)


def log_on_unit_to_two(x):
    """Rational enclosure via log(x) = 2 atanh((x-1)/(x+1))."""
    check(1 <= x <= 2, "log argument outside reduced interval")
    z = (x-1)/(x+1)
    k = 18
    lower = 2*sum(z**(2*j+1)/(2*j+1) for j in range(k))
    tail = 2*z**(2*k+1)/((2*k+1)*(1-z*z))
    return lower, lower+tail


def log_bounds(x):
    check(isinstance(x, F) and 0 < x <= 2, "bad logarithm input")
    shifts = 0
    while x < 1:
        x *= 2
        shifts += 1
    lo, hi = log_on_unit_to_two(x)
    lo2, hi2 = log_on_unit_to_two(F(2))
    return lo-shifts*hi2, hi-shifts*lo2


def check_gaussian_tests():
    """Certify Q_1/pi^2 on f_b(x)=exp(-b|x|^2), using a rational margin."""
    scales = [F(2**j) for j in range(8)]
    grid = 10**16
    err = F(2, grid)
    matrix = []
    for b in scales:
        row = []
        for c in scales:
            x = 1/b+1/c
            lo, hi = log_bounds(x)
            approx = F((lo*grid)//1, grid)
            check(approx <= lo <= hi <= approx+err, "log enclosure too wide")
            row.append((approx+1/x)/(b+c))
        matrix.append(row)
    # For entry errors at most err the operator norm error is at most n*err.
    for i in range(len(matrix)):
        matrix[i][i] -= len(matrix)*err
    pivots = positive_pivots(matrix)
    print("PASS continuum Gaussian-test covariance -", pivots,
          "positive pivots after rational error margin")
    # With b=c=8 and no gradient correction the normalized diagonal is log(1/4)/16.
    lo, hi = log_bounds(F(1, 4))
    check(hi/16 < 0, "negative control interval must be strictly negative")
    negative_control("omitted derivative contact",
                     lambda: positive_pivots([[hi/16]]))


def main():
    plane = Example([(0, 0), (1, 0), (0, 1), (2, 1), (-1, 2), (3, -1),
                     (4, 2), (2, 4)], plane=True)
    four = (0, 1, 2, 3)
    gaussian = wick_function(plane.pair)(four)
    check((plane.M[four], gaussian, plane.R[four]) == (F(13, 20), F(17, 20), F(-1, 5)),
          "four-point witness")
    print("PASS four-point witness: Ising 13/20, Gaussian 17/20, residual -1/5")
    hpts = [(0, 1), (2, 1), (1, 2), (3, 3), (0, 4), (-1, 2)]
    half = Example(hpts)
    aux = Example(hpts, boundary=(-2, 3))
    for j, (_, height) in enumerate(half.pts):
        check(half.M[j,] == 1/(2*height), "half-plane one-point value")
    for a, b in combinations(half.sites, 2):
        check(half.R[a, b] == half.M[a,]*half.M[b,]-1/norm2(delta(half.pts[a], conj(half.pts[b]))),
              "half-plane image pair")
    for name, example, cutoffs in [
            ("plane", plane, (2, 6, 11)),
            ("half-plane", half, (3, 6, 100)),
            ("boundary auxiliary slots", aux, (3, 6, 100))]:
        for cutoff in cutoffs:
            check(example.near_expansion(F(cutoff)) == example.R, "near/far expansion " + name)
        terms = check_discrete_sampling(example)
        print("PASS", name, "-", len(example.M), "subsets,", len(cutoffs),
              "cutoffs,", terms, "signed configurations")
    check_spherical_rotation(Example([(0, 0), (1, 1), (0, 1), (2, 1), (-1, 2), (3, -1)],
                                     plane=True))
    check_counting(60)
    check_gaussian_tests()
    nd = check_repeated_labels(Example(hpts[:5], boundary=(-2, 3)))
    print("PASS overlap model -", nd, "positive exact moment-matrix pivots")
    negative_control("Gaussian alone", lambda: check(gaussian == plane.M[four],
                                                      "four-point mismatch"))
    negative_control("reversed parity", lambda: check_discrete_sampling(half, reverse=True))
    negative_control("retained near doubles",
                     lambda: check(half.near_expansion(F(6), allow_double=True) == half.R,
                                   "double pole counted twice"))
    print("All exact finite checks passed. Continuum estimates require the proof.")


if __name__ == "__main__":
    main()
