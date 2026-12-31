#!/usr/bin/env python3
"""verify_all.py -- PC-350 (PC-000350) partial result verifier.

Standalone, stdlib-only, zero-network, single-threaded.
All real-number statements are checked with outward-rounded dyadic interval
arithmetic (integers scaled by 2**-PREC).  Golden-ratio orbit statements are
checked in exact arithmetic in Q(sqrt5).  Combinatorial statements are
checked by exhaustive enumeration.

Run:  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
Exit status 0 iff every positive check passes AND every negative-control
mutation fails.
"""

import sys
from fractions import Fraction as F
from functools import cmp_to_key
from math import isqrt

PREC = 220                      # working precision in bits
ONE = 1 << PREC


# ---------------------------------------------------------------------------
# 0. Outward-rounded dyadic interval arithmetic
# ---------------------------------------------------------------------------
def _fl(n, d):                  # floor(n/d), d>0
    return n // d


def _ce(n, d):                  # ceil(n/d), d>0
    return -((-n) // d)


class I:
    """Closed interval [lo, hi] * 2**-PREC with integer endpoints."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        if hi is None:
            hi = lo
        assert lo <= hi
        self.lo, self.hi = lo, hi

    @staticmethod
    def q(x):                   # enclose a rational
        x = F(x)
        return I(_fl(x.numerator * ONE, x.denominator),
                 _ce(x.numerator * ONE, x.denominator))

    def __add__(s, o):
        o = o if isinstance(o, I) else I.q(o)
        return I(s.lo + o.lo, s.hi + o.hi)
    __radd__ = __add__

    def __neg__(s):
        return I(-s.hi, -s.lo)

    def __sub__(s, o):
        o = o if isinstance(o, I) else I.q(o)
        return I(s.lo - o.hi, s.hi - o.lo)

    def __rsub__(s, o):
        return I.q(o) - s

    def __mul__(s, o):
        o = o if isinstance(o, I) else I.q(o)
        p = (s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi)
        return I(min(p) >> PREC, -((-max(p)) >> PREC))
    __rmul__ = __mul__

    def recip(s):               # only for intervals not containing 0
        assert s.lo > 0 or s.hi < 0
        a, b = sorted((_fl(ONE * ONE, s.hi), _ce(ONE * ONE, s.lo)))
        if s.hi < 0:
            a, b = sorted((_fl(ONE * ONE, s.lo), _ce(ONE * ONE, s.hi)))
        return I(a, b)

    def __truediv__(s, o):
        o = o if isinstance(o, I) else I.q(o)
        return s * o.recip()

    def abs(s):
        if s.lo >= 0:
            return I(s.lo, s.hi)
        if s.hi <= 0:
            return -s
        return I(0, max(-s.lo, s.hi))

    def mid(s):
        return I((s.lo + s.hi) >> 1)

    def rad(s):                 # integer upper bound of half-width
        return _ce(s.hi - s.lo, 2)

    def widen(s, r):
        return I(s.lo - r, s.hi + r)

    def contains_q(s, x):
        x = F(x)
        return s.lo * x.denominator <= x.numerator * ONE <= s.hi * x.denominator

    def flo(s):
        return F(s.lo, ONE)

    def fhi(s):
        return F(s.hi, ONE)


def imax(a, b):
    return I(max(a.lo, b.lo), max(a.hi, b.hi))


def imin(a, b):
    return I(min(a.lo, b.lo), min(a.hi, b.hi))


def dec_up(x, nd=6):
    """Deterministic decimal string of a Fraction, rounded toward +inf."""
    x = F(x)
    return dec(-x, nd)[1:] if x < 0 else _dec_up_pos(x, nd)


def _dec_up_pos(x, nd):
    n = _ce(x.numerator * 10 ** nd, x.denominator)
    return "%d.%0*d" % (n // 10 ** nd, nd, n % 10 ** nd)


def dec(x, nd=6):
    """Deterministic decimal string of a Fraction, rounded toward -inf."""
    x = F(x)
    s = "-" if x < 0 else ""
    x = abs(x)
    n = _fl(x.numerator * 10 ** nd, x.denominator)
    return "%s%d.%0*d" % (s, n // 10 ** nd, nd, n % 10 ** nd)


# ---------------------------------------------------------------------------
# 0a. pi (Machin), sin, cos, sqrt5
# ---------------------------------------------------------------------------
def _atan_inv_bounds(m, terms):
    """Exact rational bounds for arctan(1/m) from the alternating series."""
    s = F(0)
    prev = None
    for k in range(terms):
        prev = s
        s += F((-1) ** k, (2 * k + 1) * m ** (2 * k + 1))
    return (min(prev, s), max(prev, s))


def make_pi(c5=16, c239=4):
    a = _atan_inv_bounds(5, 110)
    b = _atan_inv_bounds(239, 50)
    lo = c5 * a[0] - c239 * b[1]
    hi = c5 * a[1] - c239 * b[0]
    return I(_fl(lo.numerator * ONE, lo.denominator),
             _ce(hi.numerator * ONE, hi.denominator))


PI = make_pi()
TWO_PI = PI * 2
HALF_PI = PI * F(1, 2)
SQRT5 = I(isqrt(5 << (2 * PREC)), isqrt(5 << (2 * PREC)) + 1)
GOLD = (SQRT5 - 1) * F(1, 2)     # b = (sqrt5 - 1)/2 = 1/golden mean

_INV_TWO_PI_APPROX = F(ONE, 1) / F(PI.lo, 1)   # only used to pick k; not rigorous


def isin(x, pi=None):
    """Rigorous enclosure of sin over the interval x."""
    pi = PI if pi is None else pi
    tp = pi * 2
    # choose integer k so that y = x - k*2pi is near 0 (any k is valid)
    k = round(F(x.lo + x.hi, 2) / F(tp.lo, 1))
    y = x - tp * k
    m = y.mid()
    r = y.rad()
    # Taylor series at the dyadic midpoint m
    m2 = m * m
    term = m
    acc = m
    K = 48
    for j in range(1, K):
        term = -(term * m2) * F(1, (2 * j) * (2 * j + 1))
        acc = acc + term
    # remainder |m|^(2K+1)/(2K+1)!, |m| <= 4 guaranteed below
    am = m.abs()
    assert am.hi <= 4 * ONE, "argument reduction failed"
    rem = F(4) ** (2 * K + 1)
    fact = 1
    for t in range(1, 2 * K + 2):
        fact *= t
    rem = rem / fact
    acc = acc.widen(_ce(rem.numerator * ONE, rem.denominator) + 1)
    acc = acc.widen(r + 1)       # 1-Lipschitz bound for the width of y
    lo, hi = max(acc.lo, -ONE), min(acc.hi, ONE)
    return I(lo, hi)


def icos(x, pi=None):
    pi = PI if pi is None else pi
    return isin(x + pi * F(1, 2), pi)


# ---------------------------------------------------------------------------
# bookkeeping
# ---------------------------------------------------------------------------
RESULTS = []


def report(tag, ok, msg):
    RESULTS.append((tag, ok))
    print("[%s] %-6s %s" % ("PASS" if ok else "FAIL", tag, msg))


NEG = []


def negative(tag, fn, msg):
    """A negative control: fn() must return False (the mutated claim fails)."""
    try:
        r = fn()
    except AssertionError:
        r = False
    ok = (r is False)
    NEG.append((tag, ok))
    print("[%s] %-6s mutation rejected: %s" % ("PASS" if ok else "FAIL", tag, msg))


# ---------------------------------------------------------------------------
# C1. pi enclosure self-test
# ---------------------------------------------------------------------------
def check_pi(pi):
    lit = F(314159265358979323846, 10 ** 20) + F(26433832795, 10 ** 31)   # 31-digit truncation of pi
    ok = pi.flo() > lit and pi.fhi() < lit + F(1, 10 ** 31)
    ok = ok and (pi.hi - pi.lo) < (1 << 40)
    ok = ok and isin(pi, pi).contains_q(0) and icos(pi, pi).contains_q(-1)
    ok = ok and isin(pi * F(1, 6), pi).contains_q(F(1, 2))
    return ok


# ---------------------------------------------------------------------------
# C2. sum-to-product identities used in proof.md (Lemma 1, Lemma 4)
#   cos(2pi(t+b)) - cos(2pi t) = -2 sin(pi b) sin(pi(2t+b))
#   cos A + cos B             =  2 cos((A+B)/2) cos((A-B)/2)
# ---------------------------------------------------------------------------
TEST_PTS = [(F(i * 37 % 101, 101), F(j * 53 % 97, 97))
            for i in range(1, 9) for j in range(1, 5)]


def overlap_small(a, b):
    d = a - b
    return d.lo <= 0 <= d.hi and (d.hi - d.lo) < (1 << 40)


def check_diff_identity(sign=-1):
    for t, b in TEST_PTS:
        lhs = icos(TWO_PI * (t + b)) - icos(TWO_PI * t)
        rhs = isin(PI * b) * isin(PI * (2 * t + b)) * (2 * sign)
        if not overlap_small(lhs, rhs):
            return False
    return True


def check_prod_identity(factor=2):
    for t, b in TEST_PTS:
        A, B = TWO_PI * t, TWO_PI * (b + 3 * t)
        lhs = icos(A) + icos(B)
        rhs = icos((A + B) * F(1, 2)) * icos((A - B) * F(1, 2)) * factor
        if not overlap_small(lhs, rhs):
            return False
    return True


# ---------------------------------------------------------------------------
# C3. Lemma 2 (two-step lemma): for all u,
#     max(|sin u|, |sin(u+2 pi beta)|) >= m(beta) := min(|sin pi beta|, |cos pi beta|)
#   and the bound is attained.  Certified by adaptive Lipschitz bisection.
#   kappa(beta) = 2|sin pi beta| m(beta) = min(2 sin^2 pi beta, |sin 2 pi beta|).
# ---------------------------------------------------------------------------
TAU = F(1, 1 << 30)


def f_two(u, alpha):
    return imax(isin(u).abs(), isin(u + alpha).abs())


def certify_lower(alpha, target, a, b, depth=0):
    """True iff max(|sin u|,|sin(u+alpha)|) >= target on [a,b] is certified.
    Returns False on a certified violation or if depth is exhausted."""
    c = (a + b) / 2
    fc = f_two(I.q(c), alpha)
    h = (b - a) / 2
    if fc.fhi() < target:
        return False                      # certified violation
    if fc.flo() - h >= target:
        return True
    if depth > 60:
        return False
    return (certify_lower(alpha, target, a, c, depth + 1) and
            certify_lower(alpha, target, c, b, depth + 1))


def kappa_data(beta, m_formula=None):
    """Return (ok, kappa_lo, kappa_hi) with certified enclosure of kappa(beta)."""
    beta = beta if isinstance(beta, I) else I.q(beta)
    alpha = TWO_PI * beta
    sb, cb = isin(PI * beta).abs(), icos(PI * beta).abs()
    m = imin(sb, cb) if m_formula is None else m_formula(sb, cb)
    target = m.flo() - TAU
    if target <= 0:
        return (False, F(0), F(0))
    # f has period pi; certify on [0, 3.2] which covers a full period
    ok = all(certify_lower(alpha, target, F(k, 10), F(k + 1, 10)) for k in range(32))
    # sharpness: the bound is attained at u = -alpha/2 or u = pi/2 - alpha/2
    att = imin(f_two(-alpha * F(1, 2), alpha), f_two(HALF_PI - alpha * F(1, 2), alpha))
    ok = ok and att.fhi() <= m.fhi() + F(1, 1 << 150)
    klo = 2 * sb.flo() * target
    khi = 2 * sb.fhi() * m.fhi()
    # closed form check: kappa = min(2 sin^2 pi b, |sin 2 pi b|)
    closed = imin(sb * sb * 2, isin(alpha).abs())
    ok = ok and closed.flo() <= khi and closed.fhi() >= klo - 3 * TAU
    return (ok, klo, khi)


# ---------------------------------------------------------------------------
# C4. Exhaustive interaction-count check (hard-core / spinless fermions,
#     nearest-neighbour density-density U on Z^2).  A hop i->j across a
#     bond changes the interaction energy by U*(N_j - N_i) with N_j, N_i in
#     {0,..,z-1}; the set of values is U*{-(z-1),...,z-1} = U*{-3..3}.
# ---------------------------------------------------------------------------
def interaction_values(coord=4):
    # sites: i=(0,0), j=(1,0); other neighbours of i and of j
    def nbrs(p):
        x, y = p
        out = [(x + 1, y), (x - 1, y), (x, y + 1), (x, y - 1)]
        return out[:coord]
    i, j = (0, 0), (1, 0)
    others = sorted(set(nbrs(i) + nbrs(j)) - {i, j})
    vals = set()
    for mask in range(1 << len(others)):
        occ = {p: (mask >> k) & 1 for k, p in enumerate(others)}

        def energy(oi, oj):
            o = dict(occ)
            o[i], o[j] = oi, oj
            sites = list(o)
            e = 0
            for a in range(len(sites)):
                for b in range(a + 1, len(sites)):
                    p, q = sites[a], sites[b]
                    if abs(p[0] - q[0]) + abs(p[1] - q[1]) == 1:
                        e += o[p] * o[q]
            return e
        vals.add(energy(0, 1) - energy(1, 0))
    return vals


def check_interaction(coord=4):
    return interaction_values(coord) == set(range(-3, 4))


# ---------------------------------------------------------------------------
# C5. Lemma 3 (combinatorial confinement).  X*, Y* subsets of bond positions
#     with no two consecutive elements.  Graph on Z^2: horizontal bonds
#     (x,y)-(x+1,y) for x in X* (all y), vertical bonds (x,y)-(x,y+1) for
#     y in Y* (all x).  Every component lies in a 2x2 box.  Exhaustive on n x n.
# ---------------------------------------------------------------------------
def subsets(nb, allow_consecutive=False):
    out = []
    for mask in range(1 << nb):
        if not allow_consecutive and (mask & (mask >> 1)):
            continue
        out.append({k for k in range(nb) if (mask >> k) & 1})
    return out


def components_span(n, X, Y):
    par = list(range(n * n))

    def find(a):
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a

    def uni(a, b):
        a, b = find(a), find(b)
        if a != b:
            par[a] = b
    for y in range(n):
        for x in X:
            uni(y * n + x, y * n + x + 1)
    for x in range(n):
        for y in Y:
            uni(y * n + x, (y + 1) * n + x)
    box = {}
    for s in range(n * n):
        r = find(s)
        x, y = s % n, s // n
        b = box.setdefault(r, [x, x, y, y])
        b[0], b[1] = min(b[0], x), max(b[1], x)
        b[2], b[3] = min(b[2], y), max(b[3], y)
    return max(max(b[1] - b[0], b[3] - b[2]) for b in box.values()) + 1


def check_confinement(n=9, allow_consecutive=False):
    S = subsets(n - 1, allow_consecutive)
    worst = 0
    for X in S:
        for Y in S:
            worst = max(worst, components_span(n, X, Y))
            if worst > 2:
                return False
    return True


# ---------------------------------------------------------------------------
# C6. Theorem A on explicit windows (certified): separable potential
#     V(x,y) = Wx cos(2pi(bx x + px)) + Wy cos(2pi(by y + py)).
#     Potentially resonant bond: |Delta V| < eta, eta = eps + 3|U|.
#     Above threshold (W kappa >= eta): no two consecutive potentially
#     resonant bond positions, hence all clusters in 2x2 boxes.
#     Below threshold: two consecutive resonant positions exist (sharpness).
# ---------------------------------------------------------------------------
def dV_1d(beta, phase, W, x):
    t0 = beta * x + phase
    return (icos(TWO_PI * (t0 + beta)) - icos(TWO_PI * t0)) * W


def classify_1d(beta, phase, W, eta, nb):
    """For bond positions 0..nb-1 return list of 'R' (certified |dV|<eta),
    'N' (certified |dV|>=eta), '?' (undecided)."""
    beta = beta if isinstance(beta, I) else I.q(beta)
    out = []
    for x in range(nb):
        a = dV_1d(beta, I.q(phase), I.q(W), x).abs()
        if a.fhi() < eta:
            out.append("R")
        elif a.flo() >= eta:
            out.append("N")
        else:
            out.append("?")
    return out


def no_two_consecutive(cls):
    return all(not (cls[k] != "N" and cls[k + 1] != "N") for k in range(len(cls) - 1))


def window_cluster_span(clsx, clsy):
    X = {k for k, c in enumerate(clsx) if c != "N"}
    Y = {k for k, c in enumerate(clsy) if c != "N"}
    n = min(len(clsx), len(clsy)) + 1
    X = {k for k in X if k < n - 1}
    Y = {k for k in Y if k < n - 1}
    return components_span(n, X, Y)


def check_window_above(beta_x, beta_y, phx, phy, Wx, Wy, eta, nb=400):
    cx = classify_1d(beta_x, phx, Wx, eta, nb)
    cy = classify_1d(beta_y, phy, Wy, eta, nb)
    if not (no_two_consecutive(cx) and no_two_consecutive(cy)):
        return False
    return window_cluster_span(cx[:60], cy[:60]) <= 2


def find_consecutive_resonant(beta, phase, W, eta, nb=600):
    c = classify_1d(beta, phase, W, eta, nb)
    for k in range(nb - 1):
        if c[k] == "R" and c[k + 1] == "R":
            return k
    return None


# ---------------------------------------------------------------------------
# C7. Exact arithmetic in Q(sqrt5) for the golden orbit {k b}, b=(sqrt5-1)/2
# ---------------------------------------------------------------------------
class Q5:
    """a + c*sqrt5 with rational a, c (exact)."""
    __slots__ = ("a", "c")

    def __init__(self, a, c=0):
        self.a, self.c = F(a), F(c)

    def __sub__(s, o):
        return Q5(s.a - o.a, s.c - o.c)

    def __add__(s, o):
        return Q5(s.a + o.a, s.c + o.c)

    def sign(s):
        a, c = s.a, s.c
        if c == 0:
            return (a > 0) - (a < 0)
        if a == 0:
            return (c > 0) - (c < 0)
        if a > 0 and c > 0:
            return 1
        if a < 0 and c < 0:
            return -1
        # opposite signs: compare a^2 with 5 c^2
        d = a * a - 5 * c * c
        if a > 0:          # c<0
            return (d > 0) - (d < 0)
        return (d < 0) - (d > 0)


def frac_kb(k):
    """{k b} exactly, b = (sqrt5-1)/2; floor computed with isqrt."""
    s = isqrt(5 * k * k)                 # floor(k sqrt5), exact (k sqrt5 irrational for k>0)
    fl = (s - k) // 2                    # floor((k sqrt5 - k)/2)
    return Q5(F(-k, 2) - fl, F(k, 2))


def gaps_golden(N):
    pts = [frac_kb(k) for k in range(N)]
    pts.sort(key=cmp_to_key(lambda p, q: (p - q).sign()))
    g = [pts[i + 1] - pts[i] for i in range(N - 1)]
    g.append(Q5(1) + pts[0] - pts[-1])
    return g


def max_gap(g):
    m = g[0]
    for x in g[1:]:
        if (x - m).sign() > 0:
            m = x
    return m


def distinct_count(g):
    reps = []
    for x in g:
        if not any((x - r).sign() == 0 for r in reps):
            reps.append(x)
    return len(reps)


def gap_less_than(N, ell):
    """True iff max gap of {k b}_{k<N} is < ell (exact)."""
    return (Q5(ell) - max_gap(gaps_golden(N))).sign() > 0


def min_N_for_arc(ell, nmax=40000):
    lo, hi = 1, 2
    while not gap_less_than(hi, ell):
        hi *= 2
        assert hi <= nmax
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if gap_less_than(mid, ell):
            hi = mid
        else:
            lo = mid
    return hi


def arcsin_lower(s):
    """Rational r with r <= arcsin(s) (certified), 0 < s < 1."""
    lo, hi = F(0), F(16, 10)
    for _ in range(60):
        mid = (lo + hi) / 2
        if isin(I.q(mid)).fhi() <= s:
            lo = mid
        else:
            hi = mid
    return lo


def arc_lower(s, factor=1):
    """Lower bound for factor*arcsin(s)/pi = measure of one arc {|cos 2pi t|<=s}."""
    r = arcsin_lower(s)
    return (I.q(r * factor) / PI).flo()


# ---------------------------------------------------------------------------
# C8. Product (NS) potential: V(x,y) = 2W cos(2pi(b x + a)) cos(2pi(b y + psi)).
#     Row y is a first-order resonant line if 4W|sin(pi b)||c_y| < eps.
# ---------------------------------------------------------------------------
def ns_row_fully_resonant(Wv, a, psi_row_val, eps, nb=300, product=True, beta=None):
    """psi_row_val = value of t with c_y = cos(2pi t); check all bonds along
    the row are certified |Delta V| < eps."""
    beta = GOLD if beta is None else beta
    cy = icos(TWO_PI * I.q(psi_row_val))
    for x in range(nb):
        t0 = beta * x + a
        if product:
            d = (icos(TWO_PI * (t0 + beta)) - icos(TWO_PI * t0)) * cy * (2 * Wv)
        else:   # separable sum: the row term cancels in Delta V
            d = (icos(TWO_PI * (t0 + beta)) - icos(TWO_PI * t0)) * Wv
        if not d.abs().fhi() < eps:
            return False
    return True


def diag_flat(bx, by, phx, phy, A, tol, nsteps=300):
    """Certify |V(k+1,k+1)-V(k,k)| < tol for k=0..nsteps-1 on the main diagonal of
    V(x,y) = A cos(2pi(bx x+phx)) + A cos(2pi(by y+phy))."""
    bx = bx if isinstance(bx, I) else I.q(bx)
    by = by if isinstance(by, I) else I.q(by)

    def V(k):
        return (icos(TWO_PI * (bx * k + phx)) + icos(TWO_PI * (by * k + phy))) * A
    prev = V(0)
    for k in range(1, nsteps + 1):
        cur = V(k)
        if not (cur - prev).abs().fhi() < tol:
            return False
        prev = cur
    return True


# ---------------------------------------------------------------------------
# C9. Self-avoiding walks on Z^2: c_n <= 4*3^(n-1); Peierls bound for iid.
# ---------------------------------------------------------------------------
def saw_counts(nmax):
    counts = [0] * (nmax + 1)
    visited = {(0, 0)}

    def dfs(p, n):
        counts[n] += 1
        if n == nmax:
            return
        for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            q = (p[0] + dx, p[1] + dy)
            if q not in visited:
                visited.add(q)
                dfs(q, n + 1)
                visited.remove(q)
    dfs((0, 0), 0)
    return counts


OEIS_A001411 = [1, 4, 12, 36, 100, 284, 780, 2172, 5916, 16268, 44100, 120292]


def check_saw(bound=lambda n: 4 * 3 ** (n - 1), nmax=11):
    c = saw_counts(nmax)
    if c != OEIS_A001411[:nmax + 1]:
        return False
    return all(c[n] <= bound(n) for n in range(1, nmax + 1))


# ===========================================================================
def main():
    print("PC-350 verifier: first-order resonance geometry of 2D potentials")
    print("precision = %d bits; pi in [%s, %s]" % (PREC, dec(PI.flo(), 30), dec(PI.fhi(), 30)))
    print()

    # C1
    report("C1", check_pi(PI), "Machin pi enclosure; sin(pi)~0, cos(pi)~-1, sin(pi/6)~1/2")

    # C2
    report("C2a", check_diff_identity(), "cos2pi(t+b)-cos2pi t = -2 sin(pi b) sin(pi(2t+b)) at 32 points")
    report("C2b", check_prod_identity(), "cos A + cos B = 2 cos((A+B)/2) cos((A-B)/2) at 32 points")

    # C3
    betas = [("golden b=(sqrt5-1)/2", GOLD), ("beta=721/1000", F(721, 1000)),
             ("beta=693/1000", F(693, 1000))]
    KAP = {}
    for name, bt in betas:
        ok, klo, khi = kappa_data(bt)
        KAP[name] = (klo, khi)
        report("C3", ok, "Lemma 2 certified for %s: kappa in [%s, %s]" % (name, dec(klo, 8), dec_up(khi, 8)))
    kg_lo, kg_hi = KAP["golden b=(sqrt5-1)/2"]

    # C4
    report("C4", check_interaction(), "hop i->j on Z^2: interaction change in U*{-3..3}, all attained (64 configs)")

    # C5
    report("C5", check_confinement(9), "Lemma 3: all 55x55 (X*,Y*) on 9x9 grid -> every cluster in a 2x2 box")

    # C6: thresholds and certified windows
    print()
    print("Thresholds W_0 = eta/kappa (eta = eps + 3|U|):")
    # Strkalj-Doggen-Castelnovo S model: hopping J/2, NN interaction V=J, amplitude W per direction
    eta_S = F(1, 2) + 3 * F(1)      # eps = hopping amplitude J/2, |U| = J
    W0S = eta_S / kg_lo
    print("  S-model (b golden, hop J/2, V=J, eps=J/2): eta=%sJ, W_0 <= %s J" % (dec(eta_S, 3), dec(W0S + F(1, 10 ** 6), 6)))
    k1 = KAP["beta=721/1000"][0]
    k2 = KAP["beta=693/1000"][0]
    eta_H = F(1) + 3 * F(1)        # eps=J, |U|=J (card model) with Hur et al. frequencies
    A0 = eta_H / min(k1, k2)
    print("  card model, frequencies (0.721,0.693), eps=J, U=J: eta=%sJ, amplitude A_0 <= %s J (W_q=4A_0 <= %s J)"
          % (dec(eta_H, 3), dec(A0 + F(1, 10 ** 6), 6), dec(4 * A0 + F(1, 10 ** 6), 6)))

    Wabove = W0S * (1 + F(1, 1 << 20))
    ok = check_window_above(GOLD, GOLD, F(13, 97), F(71, 113), Wabove, Wabove, eta_S)
    report("C6a", ok, "S-model at W=W_0(1+2^-20), phases (13/97,71/113): no consecutive resonant bonds (400+400), clusters in 2x2")
    ok = check_window_above(GOLD, GOLD, F(0), F(1, 2), Wabove, Wabove, eta_S)
    report("C6b", ok, "S-model at W=W_0(1+2^-20), phases (0,1/2): same")
    Aab = A0 * (1 + F(1, 1 << 20))
    ok = check_window_above(F(721, 1000), F(693, 1000), F(1, 7), F(2, 9), Aab, Aab, eta_H)
    report("C6c", ok, "frequencies (0.721,0.693) at A=A_0(1+2^-20): no consecutive resonant bonds, clusters in 2x2")
    Wbelow = eta_S / kg_hi * F(9, 10)
    k = find_consecutive_resonant(GOLD, F(13, 97), Wbelow, eta_S)
    report("C6d", k is not None, "sharpness (eta-graph): S-model at W=0.9 eta/kappa has consecutive bonds |dV|<eta at x=%s,%s"
           % (k, None if k is None else k + 1))
    eps_S = F(1, 2)
    Wb2 = eps_S / kg_hi * F(9, 10)
    k2 = find_consecutive_resonant(GOLD, F(13, 97), Wb2, eps_S)
    report("C6e", k2 is not None, "sharpness (actual, m=0 hops): S-model at W=0.9 eps/kappa has consecutive bonds |dV|<eps at x=%s,%s"
           % (k2, None if k2 is None else k2 + 1))

    # C7 / C8: product (NS) model
    print()
    Ns = [1, 2, 3, 5, 8, 13, 21, 34, 55, 89]
    three = all(distinct_count(gaps_golden(n)) <= 3 for n in range(2, 90))
    report("C7a", three, "exact Q(sqrt5): orbit {k b}, k<N, has <=3 distinct gap lengths for 2<=N<90")
    gF = [max_gap(gaps_golden(n)) for n in Ns]
    mono = all((gF[i + 1] - gF[i]).sign() <= 0 for i in range(len(gF) - 1))
    report("C7b", mono, "max gap non-increasing along N=1,2,3,5,...,89")

    print("Product (NS) model rows: c_y = cos(2pi(b y+psi)); row is a resonant line if 4W|sin pi b||c_y| < eps")
    sinb_hi = isin(PI * GOLD).abs().fhi()
    table_ok = True
    rows = []
    for Wv in [F(10), F(30), F(100)]:
        eps = F(1, 2)
        s = eps / (4 * Wv * sinb_hi) * (1 - F(1, 1 << 20))
        ell = arc_lower(s)
        N = min_N_for_arc(ell)
        okN = gap_less_than(N, ell) and not gap_less_than(N - 1, ell)
        table_ok = table_ok and okN
        rows.append((Wv, s, ell, N))
        print("  W=%sJ eps=J/2: s=%s, arc>=%s, every %d consecutive rows contain a resonant infinite row"
              % (dec(Wv, 0), dec(s, 8), dec(ell, 8), N))
    report("C8a", table_ok, "bounded-gap theorem for resonant rows (exact gap computation, minimal N)")

    # Explicit NS row: tuned so c_y is tiny; certify all 300 bonds resonant
    Wv = F(30)
    okrow = ns_row_fully_resonant(Wv, F(3, 11), F(1, 4) + F(1, 10 ** 5), F(1, 2))
    report("C8b", okrow, "NS row with |c_y|~6.3e-5 at W=30J: all 300 bonds certified |dV|<J/2")

    # C9
    print()
    c = saw_counts(11)
    report("C9a", check_saw(), "SAW counts c_1..c_11 = %s match OEIS A001411 and c_n <= 4*3^(n-1)" % c[1:])
    # Peierls: P(cluster of 0 has >= n+1 sites) <= c_n (2 eta/W)^n
    W = F(30)
    p = 2 * eta_S / W
    bnds = [c[n] * p ** n for n in (5, 10)]
    report("C9b", 6 * eta_S / W < 1 and bnds[1] < F(1, 10),
           "iid uniform width W=30J, eta=3.5J: P(cluster>=6)<=%s, P(cluster>=11)<=%s"
           % (dec(bnds[0], 6), dec(bnds[1], 6)))
    lowR = (F(1, 2) / W) ** 9
    report("C9c", 0 < lowR and F(1, 2) <= W, "iid: P(straight 10-site path, all bonds |dV|<eps=J/2) >= (eps/W)^9 = %se-16 > 0 (Borel-Cantelli II)"
           % dec(lowR * 10 ** 16, 3))

    # C10: Proposition D (second order): separable sum with equal frequencies has
    # infinite flat diagonals; unequal frequencies destroy them.
    print()
    okd = diag_flat(GOLD, GOLD, F(0), F(1, 2) + F(1, 10 ** 5), F(30), F(1, 100))
    report("C10", okd, "S-model beta_x=beta_y=b, phi_x-phi_y=-(1/2+1e-5), A=30J: 300 diagonal steps certified |dV|<J/100")

    # -----------------------------------------------------------------------
    print()
    print("Negative controls (each mutated claim must FAIL):")
    negative("N1", lambda: kappa_data(GOLD, m_formula=lambda sb, cb: sb)[0],
             "kappa := 2 sin^2(pi b) only (drop |sin 2 pi b| branch), golden b")
    negative("N2", lambda: kappa_data(F(1, 2))[0], "beta = 1/2 (kappa must vanish)")
    negative("N3", lambda: check_interaction(coord=3), "coordination 3 instead of 4 in interaction count")
    negative("N4", lambda: check_confinement(6, allow_consecutive=True), "allow consecutive bond positions in Lemma 3")
    negative("N5", lambda: check_saw(bound=lambda n: 4 * 2 ** (n - 1)), "SAW bound 4*2^(n-1)")
    negative("N6", lambda: check_window_above(GOLD, GOLD, F(13, 97), F(71, 113), Wbelow, Wbelow, eta_S),
             "S-model window claim at W = 0.9 eta/kappa (below threshold)")
    negative("N7", lambda: check_pi(make_pi(c5=16, c239=5)), "Machin coefficient 4 -> 5")
    negative("N8", lambda: check_diff_identity(sign=+1), "wrong sign in difference identity")
    negative("N9", lambda: check_prod_identity(factor=1), "drop factor 2 in product identity")
    # N10: arc length with factor 2 (both arcs counted as one) -> claimed N too small
    s30 = rows[1][1]
    ell_wrong = arc_lower(s30, factor=2)
    Nw = min_N_for_arc(ell_wrong)
    negative("N10", lambda: gap_less_than(Nw, rows[1][2]),
             "arc length 2*arcsin(s)/pi at W=30J gives N=%d; true arc not covered" % Nw)
    negative("N11", lambda: ns_row_fully_resonant(Wv, F(3, 11), F(1, 4) + F(1, 10 ** 5), F(1, 2), product=False),
             "replace product potential by separable sum: row is not a resonant line")
    negative("N12", lambda: check_window_above(F(1, 2), F(1, 2), F(1, 4), F(1, 4), F(100), F(100), eta_S, nb=50),
             "beta = 1/2, phase 1/4 (period 2, V=0 on every site): kappa=0, adjacent resonant ladders")

    negative("N13", lambda: diag_flat(GOLD, GOLD + F(1, 50), F(0), F(1, 2) + F(1, 10 ** 5), F(30), F(1, 100)),
             "unequal frequencies beta_y = b + 1/50: diagonal is not flat")

    print()
    npos = sum(1 for _, ok in RESULTS if ok)
    nneg = sum(1 for _, ok in NEG if ok)
    allok = npos == len(RESULTS) and nneg == len(NEG)
    print("positive checks passed: %d/%d" % (npos, len(RESULTS)))
    print("negative controls rejected: %d/%d" % (nneg, len(NEG)))
    print("OVERALL: %s" % ("PASS" if allok else "FAIL"))
    return 0 if allok else 1


if __name__ == "__main__":
    sys.exit(main())
