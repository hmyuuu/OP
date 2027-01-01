"""Exact partial certificates for the one-copy exclusion problem. Python 3.9+.

No inputs, network, third-party packages, randomness, or floating point.
Mathematical reductions and the limits of this check are in README.md.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import factorial


class Invalid(ValueError):
    pass


def require(ok, reason):
    if not ok:
        raise Invalid(reason)


class Poly:
    """Sparse integer polynomial. Keys are sorted tuples of variable indices."""
    def __init__(self, value):
        if type(value) is int:
            value = {(): value}
        self.c = {m: v for m, v in value.items() if v}

    @staticmethod
    def lift(v):
        return v if isinstance(v, Poly) else Poly(v)

    def __add__(self, other):
        out = self.c.copy()
        for m, v in self.lift(other).c.items():
            out[m] = out.get(m, 0) + v
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        out = {}
        for a, p in self.c.items():
            for b, q in self.lift(other).c.items():
                m = tuple(sorted(a + b))
                out[m] = out.get(m, 0) + p*q
        return Poly(out)

    __rmul__ = __mul__

    def __pow__(self, n):
        require(type(n) is int and n >= 0, "power")
        result = Poly(1)
        for _ in range(n):
            result *= self
        return result

    def at(self, x):
        # Used for the single-variable root brackets.
        require(all(set(m) <= {0} for m in self.c), "univariate")
        return sum(v * x**len(m) for m, v in self.c.items())

    def zero(self):
        return not self.c

    def nonnegative_coeffs(self):
        return all(v >= 0 for v in self.c.values())


def var(k):
    return Poly({(k,): 1})


def bound(n):
    return Q(n-2, 2*(n-1))


def frobenius(n, q):
    # A failure of the spectral sufficient criterion gives d > 0.
    d, *x = [var(i) for i in range(n)]
    lam = [(sum(x) + d)**2] + [t**2 for t in x]
    excess = 2*sum(t**2 for t in lam) - sum(lam)**2
    require(excess.nonnegative_coeffs() and excess.c.get((0,)*4) == 1,
            "spectral excess")
    require(2*(n + n*(n-1)*q) == n*n, "Frobenius budget")


def constant_overlap(n):
    # G=(1-g)I+gJ. Squaring the polygon test is reversible for 0 <= g <= 1.
    g = var(0)
    diff = 1 + (n-1)*g - (n-1)**2*(1-g)
    require((diff - n*((n-1)*g-(n-2))).zero(), "constant overlap")
    return Q(n-2, n-1)


def correlations(w):
    n = len(w)
    return [sum(w[i]*w[(i+k) % n] for i in range(n)) for k in range(n)]


def small_orbit(n, multiplier=None, interval=(Q(0), Q(1)), direction=1):
    # w are unnormalized Fourier eigenvalues.  Take t in (0,1).
    one = Poly(1)
    if n == 2:
        roots = [one, one]
    elif n == 3:
        roots = [2*one, one, one]
    else:
        require(n in (4, 5), "small orbit size")
        t = var(0)
        b, c = t**2, (1-t)**2
        roots = [one, t, 1-t] + [Poly(0)]*(n-3)
        f = b*(1+c) - multiplier*c
        l, r = interval
        require(0 <= l < r <= 1 and f.at(l) < 0 < f.at(r), "root bracket")
    require((roots[0]-sum(roots[1:])).zero(), "polygon equality")
    w = [u**2 for u in roots]
    a = correlations(w)
    total = sum(w)**2
    require((2*a[0] - total).zero(), "boundary purity")
    require((sum(a)-total).zero(), "cyclic sum")
    for k in range(1, n):
        delta = a[1]-a[k]
        if k in (1, n-1):
            require(delta.zero(), "reversal symmetry")
        else:
            require((delta-f).zero(), "cyclic balance")
    # At the root all nonzero shifts coincide. The squared overlap for
    # each distinct pair is (a[0] - a[1])/total. No root rounding occurs.
    q = Q(1, 2) - Q(1, 2*(n-1))
    require(q == bound(n), "equal-angle value")
    # Increase the dominant amplitude by h>0, then square. Compare
    # the resulting weight with the squared sum of the other roots.
    h = var(1)
    perturbed = (roots[0] + direction*h)**2
    gap = perturbed - sum(roots[1:])**2
    require(gap.nonnegative_coeffs() and gap.c.get((1,), 0) > 0
            and (gap - 2*roots[0]*h - h**2).zero(), "positive deformation")
    return q


# Twice the real parts of the sixth roots of unity, from z^2 - z + 1 = 0.
def sixth_cosines():
    c = [2, 1]
    for _ in range(6):
        c.append(c[-1]-c[-2])
    require(c[6:] == c[:2] and sum(c[:6]) == 0, "sixth roots")
    return c[:6]


COS = sixth_cosines()


def twice_norms(w):
    """2 times each unnormalized squared Fourier amplitude for shifts 1,2,3."""
    a = correlations(w)
    return [sum(v*COS[(j*k) % 6] for k, v in enumerate(a)) for j in (1, 2, 3)]


def six_path(support=(1, 4), start=4, sign=1, q=Q(4, 9)):
    h = var(0)
    a = start + sign*h
    w = [a] + [Poly(int(k in support)) for k in range(1, 6)]
    require(len(set(support)) == 2 and set(support) <= set(range(1, 6)),
            "support")
    require(not (a-4).zero() and (a-4).nonnegative_coeffs()
            and a.at(0) == 4, "strict spectral failure")
    norms = twice_norms(w)
    expected = [a**2, a**2 - 2*a + 4, a**2]
    require(all((v-2*e).zero() for v, e in zip(norms, expected)),
            "six Fourier amplitudes")
    require(all((norms[0]-v).nonnegative_coeffs() for v in norms),
            "maximum shift")
    total = sum(w)**2
    require(Q(norms[0].at(0), 2*total.at(0)) == q, "limiting overlap")
    gap = q.denominator*norms[0] - 2*q.numerator*total
    require(gap.nonnegative_coeffs() and gap.c.get((0,), 0) > 0,
            "strict approach from above")


def cone_proof(orders, q=Q(4, 9), force=None):
    # Shift the largest Fourier weight to index 0. In each order of the
    # other square roots, z1,...,z5 are the gaps to the next smaller one
    # (ending at zero). z0 is the strictly positive polygon violation.
    require(len(orders) == factorial(5) and
            set(orders) == set(permutations(range(1, 6))), "order cover")
    z = [var(i) for i in range(6)]
    histogram = Counter()
    for perm in orders:
        x = [Poly(0) for _ in z]
        for j, k in enumerate(perm, 1):
            x[k] = sum(z[j:])
        x[0] = z[0] + sum(x[1:])
        w = [v**2 for v in x]
        den = 2*q.numerator*sum(w)**2
        tests = [q.denominator*v-den for v in twice_norms(w)]
        tests.append(tests[0]+tests[1])
        options = [force] if force is not None else range(4)
        for index in options:
            p = tests[index]
            if p.nonnegative_coeffs() and p.c.get((0,)*4, 0) > 0:
                histogram[index] += 1
                break
        else:
            raise Invalid("cone coefficients")
    return tuple(histogram[i] for i in range(4))


def matrix(n, entry):
    return [[Q(entry(i, j)) for j in range(n)] for i in range(n)]


def check_psd(m, why):
    # Exact Schur complements. A zero diagonal in a PSD matrix forces
    # the entire corresponding row and column to vanish.
    n = len(m)
    require(all(len(row) == n for row in m), why)
    require(all(m[i][j] == m[j][i] for i, j in combinations(range(n), 2)), why)
    while m:
        a = m[0][0]
        require(a >= 0, why)
        if not a:
            require(not any(m[0]), why)
        m = [[m[i][j] - (m[i][0]*m[0][j]/a if a else 0)
              for j in range(1, len(m))] for i in range(1, len(m))]


def gram(g):
    require(len(g) == 6 and all(g[i][i] == 1 for i in range(6)), "Gram diagonal")
    check_psd(g, "Gram PSD")


def primal(g, blocks):
    gram(g)
    require(len(blocks) == 6, "block count")
    for k, f in enumerate(blocks):
        check_psd(f, "block PSD")
        require(len(f) == 6 and not any(f[k]), "excluded row")
    require(matrix(6, lambda i, j: sum(f[i][j] for f in blocks)) == g,
            "block sum")


def dual(g, y):
    gram(g)
    require(len(y) == 6, "dual size")
    for k in range(6):
        keep = [i for i in range(6) if i != k]
        check_psd([[y[i][j] for j in keep] for i in keep], "dual local PSD")
    trace = sum(y[i][j]*g[j][i] for i in range(6) for j in range(6))
    require(trace < 0, "strict separation")
    return trace


def equi(gamma):
    return matrix(6, lambda i, j: 1 if i == j else gamma)


def blocks():
    return [matrix(6, lambda i, j: Q(int(k not in (i, j)), 5)) for k in range(6)]


def separator(c=5):
    return matrix(6, lambda i, j: c*int(i == j)-1)


def fourier_matrix(weights, scale):
    """Entries (u,v) represent u + i sqrt(3) v. Powers listed independently."""
    roots = [(2,0), (1,1), (-1,1), (-2,0), (-1,-1), (1,-1)]
    def entry(i, j):
        return tuple(sum(Q(w * roots[r*(j-i) % 6][b], 2*scale)
                         for r, w in enumerate(weights)) for b in (0, 1))
    return [[entry(i, j) for j in range(6)] for i in range(6)]


def real_form(m, keep):
    # Congruence in the coordinates z = u + i sqrt(3) v, for real u,v.
    n = len(keep)
    def entry(i, j):
        x, y = m[keep[i % n]][keep[j % n]]
        return ((x, -3*y), (3*y, 3*x))[i//n][j//n]
    return matrix(2*n, entry)


def inner(a, b):
    pairs = list(zip(a, b))
    return (sum(x*u + 3*y*v for (x,y), (u,v) in pairs),
            sum(x*v - y*u for (x,y), (u,v) in pairs))


def complex_examples(seed=-2, unused=27, reverse=False):
    indices = range(6)
    g = fourier_matrix([4,1,0,0,1,0], 6)
    h = fourier_matrix([seed,1,0,0,1,0], 6)
    require(all(h[i][i] == (0,0) for i in indices), "Fourier excluded row")
    cols = list(zip(*h))
    require([[inner(a,b) for b in cols] for a in cols] == g, "Fourier factor")
    bad = fourier_matrix([5,1,0,0,1,0], 7)
    for m, q in [(g, Q(4,9)), (bad, Q(25,49))]:
        check_psd(real_form(m, indices), "complex Gram PSD")
        require(all(m[i][i] == (1,0) for i in indices), "complex diagonal")
        require(max(inner([m[i][j]], [m[i][j]])[0]
                    for i,j in combinations(indices, 2)) == q, "complex overlap")
    d = [Q(-1), Q(9,4), unused, unused, Q(9,4), unused]
    y = fourier_matrix(d, 6)
    if reverse:
        y = list(zip(*y))
    for k in indices:
        check_psd(real_form(y, [i for i in indices if i != k]), "complex local PSD")
    pairing = inner(sum(bad, []), [a for row in y for a in row])
    require(pairing == (Q(-3,7), 0), "complex separation")
    return pairing[0]


def mutations(orders):
    cases = []

    def reject(label, reason, fn, *args):
        try:
            fn(*args)
        except Invalid as exc:
            require(str(exc) == reason, "unexpected rejection for " + label)
        else:
            raise Invalid("accepted mutation " + label)
        cases.append(label)
        print("REJECT", label, "-", reason)

    reject("oversized lower bound", "Frobenius budget", frobenius, 6, Q(401, 1000))
    reject("wrong four-cycle multiplicity", "cyclic balance", small_orbit, 4, 1)
    reject("wrong five-cycle multiplicity", "cyclic balance", small_orbit, 5, 2)
    reject("root outside bracket", "root bracket", small_orbit, 5, 1, (Q(0), Q(1,4)))
    reject("wrong five-state deformation", "positive deformation", small_orbit,
           5, 1, (Q(0), Q(1)), -1)
    reject("adjacent minority frequencies", "six Fourier amplitudes", six_path, (1,2))
    reject("decrease dominant weight", "strict spectral failure", six_path, (1,4), 4, -1)
    reject("claimed limit 2/5", "limiting overlap", six_path, (1,4), 4, 1, Q(2,5))
    reject("missing ordering", "order cover", cone_proof, orders[:-1])
    reject("single Fourier shift", "cone coefficients", cone_proof, orders, Q(4,9), 0)
    reject("excess cyclic threshold", "cone coefficients", cone_proof, orders, Q(9,20))
    g = equi(Q(4,5))
    f = blocks()
    f[0][1][1] = Q(-1,5)
    reject("negative effect", "block PSD", primal, g, f)
    f = blocks()
    f[2], f[4] = f[4], f[2]
    reject("swapped labels", "excluded row", primal, g, f)
    f = blocks()
    f[1][0][0] += Q(1,10)
    reject("excess mass", "block sum", primal, g, f)
    reject("indefinite Gram", "Gram PSD", dual, equi(Q(11,10)), separator())
    reject("weak diagonal", "dual local PSD", dual, equi(Q(9,10)), separator(4))
    reject("zero dual trace", "strict separation", dual, g, separator())
    reject("unsigned Fourier root", "Fourier excluded row", complex_examples, 2)
    reject("undersized unused eigenvalues", "complex local PSD", complex_examples, -2, 26)
    reject("conjugate only the separator", "complex separation", complex_examples, -2, 27, True)
    return len(cases)


def main():
    print("Exact certificates | squared pairwise overlaps | one copy")
    for n in range(2, 7):
        frobenius(n, bound(n))
        print("n=%d universal >= %s, constant real overlap cutoff (unsquared) %s"
              % (n, bound(n), constant_overlap(n)))
    for n in range(2, 6):
        print("n=%d exact threshold %s" % (n, small_orbit(n, {4:2, 5:1}.get(n))))
    six_path()
    orders = list(permutations(range(1, 6)))
    counts = cone_proof(orders)
    print("Six-state cyclic cones by shift 1, 2, 3, or sum 1+2:", counts)
    print("n=6 circulant exact threshold 4/9; general interval [2/5, 4/9]")
    primal(equi(Q(4,5)), blocks())
    tr = dual(equi(Q(9,10)), separator())
    require(tr == -3, "dual trace")
    print("n=6 constant Gram: primal at 4/5; dual at 9/10, trace", tr)
    print("n=6 complex orbit: primal at a=4; dual at a=5, trace", complex_examples())
    count = mutations(orders)
    require(count >= 8, "mutation coverage")
    print("PASS | %d mutations rejected | unrestricted n=6 optimum unresolved" % count)


if __name__ == "__main__":
    main()
