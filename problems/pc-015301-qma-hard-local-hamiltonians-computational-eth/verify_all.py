#!/usr/bin/env python3
"""Deterministic finite checks for PC-15301. No file, network or random inputs."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial


def require(test, name):
    if not test:
        raise AssertionError(name)


negatives = []


def reject(name, validator, *args):
    try:
        validator(*args)
    except AssertionError as error:
        if str(error) != name:
            raise
        negatives.append(name)
    else:
        raise AssertionError("negative control unexpectedly passed: " + name)


def equal(a, b, name):
    require(a == b, name)


def exp_interval(x, terms=20):
    # Positive power series, with a geometric upper bound on the omitted tail.
    require(0 <= x < terms + 2, "exponential range")
    partial = sum(x**j / factorial(j) for j in range(terms + 1))
    tail = x**(terms + 1) / factorial(terms + 1)
    return partial, partial + tail / (1 - x / (terms + 2))


def taylor_budget(c):
    require(c >= 2*2*2 + 4*F(16, 24), "Taylor budget too small")
    require((F(1, 2) + c/64)**2 < F(1, 2), "long vector slack")


def constants():
    q = F(2, 5)
    require(4 / F(22, 7)**2 > q, "nearest point")
    require(1 - F(1, 2)**25 - F(1, 2) >= F(1, 3), "core fraction")
    require(F(1, 100**2) <= q**4 / (3*64), "angle range")
    require(exp_interval(F(3, 4))[1]/4 < F(9, 16), "exponential tail")
    require(F(7, 16)**2 > F(1, 8), "pair probability")
    require(F(99, 100)**2 > F(15, 16), "finite exclusion")
    taylor_budget(F(11))
    reject("Taylor budget too small", taylor_budget, F(10))
    require(F(1, 2) - F(2, 3)/64 >= F(1, 3), "projected leading term")
    require(F(1, 9) - F(1, 64) >= F(1, 12), "realignment margin")
    require(exp_interval(F(2, 3))[1] < 2, "chi-square exponent")
    require(9**2 < 2**128, "net size versus tail")
    require(F(1, 9) < F(1, 8), "signed comparison constant")
    # Signed amplitude proof, zero-trace interval bound at rational endpoints.
    for k in range(1, 20):
        r, u = F(k, 20), F(20-k, 20)
        spectrum = [-r]*(20-k) + [u]*k
        require(sum(spectrum) == 0 and sum(x*x for x in spectrum) == 20*r*u,
                "signed trace extremizer")
    print("PASS  scalar margins, exponential intervals, signed trace extremizers")


def cosine_box(x):
    # Alternating series. All omitted terms decrease for |x| <= 3/2.
    require(abs(x) <= F(3, 2), "cosine interval range")
    upper = sum((-1)**j*x**(2*j)/factorial(2*j) for j in range(9))
    return upper - x**18/factorial(18), upper


def interpolation_slack(coefficient):
    tested = 0
    grid = [F(i, 4) for i in range(-4, 5)]
    for t in (F(1, 512), F(1, 8), F(3, 4)):
        c2hi = cosine_box(t)[1]**2
        for x, y in product(grid, repeat=2):
            if x*x+y*y == 2:
                continue  # The four corners give exact trigonometric identities.
            lhs = cosine_box(t*(x-y))[0]
            rhs = x*y + (1-x*y)*c2hi + coefficient*t*t*(2-x*x-y*y)
            require(lhs >= rhs, "excessive interpolation slack")
            tested += 1
    return tested


def angle_checks():
    require(F(2, 1)/F(22, 7)**2 * F(5, 8) > F(1, 8), "midpoint slack")
    require(F(5, 8)**2 < F(1, 2) and 4*8 <= 6**2, "diagonal defect")
    n = interpolation_slack(F(1, 16))
    reject("excessive interpolation slack", interpolation_slack, F(3, 4))
    print("PASS ", n, "rational cosine enclosures for diagonal matching")


def sign_checks():
    # Exact antichain counts on short intervals.
    for n in range(1, 257):
        require(comb(n, n//2)**2*(n+1) <= 2*4**n, "central binomial")
    tested = 0
    for n in range(1, 9):
        coeffs = [1 + j % 3 for j in range(n)]
        values = [sum(a*b for a, b in zip(s, coeffs))
                  for s in product((-1, 1), repeat=n)]
        for start in range(-sum(coeffs), sum(coeffs)+1):
            count = sum(start <= y <= start+1 for y in values)
            require(count <= comb(n, n//2), "short interval antichain")
            tested += 1
        require(2*values.count(0) <= 2**n, "one-sign bound")
    print("PASS  sign lemma: 256 binomial bounds and", tested, "short intervals")


class G:
    """Gaussian rational. Integer and Fraction operands are embedded as real."""
    __slots__ = ("re", "im")

    def __init__(self, real=0, imag=0):
        self.re, self.im = F(real), F(imag)

    def __eq__(self, other):
        if isinstance(other, G):
            return self.re == other.re and self.im == other.im
        return not self.im and self.re == other

    def __neg__(self):
        return G(-self.re, -self.im)

    def __add__(self, b):
        if isinstance(b, G):
            return G(self.re+b.re, self.im+b.im)
        return G(self.re+b, self.im)

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return (-self) + b

    def __mul__(self, b):
        if isinstance(b, G):
            return G(self.re*b.re-self.im*b.im, self.re*b.im+self.im*b.re)
        return G(self.re*b, self.im*b)

    __rmul__ = __mul__

    def conjugate(self):
        return G(self.re, -self.im)


imag = G(0, 1)


def mat(n, f):
    return [[f(i, j) for j in range(n)] for i in range(n)]


def diag(entries):
    return mat(len(entries), lambda i, j: entries[i] if i == j else 0)


def add(*args):
    return mat(len(args[0]), lambda i, j: sum(a[i][j] for a in args))


def scale(c, a):
    return mat(len(a), lambda i, j: c*a[i][j])


def sub(a, b):
    return add(a, scale(-1, b))


def mul(a, b, *rest):
    n = len(a)
    c = mat(n, lambda i, j: sum(a[i][k]*b[k][j] for k in range(n)
                               if a[i][k] != 0 and b[k][j] != 0))
    return mul(c, *rest) if rest else c


def bar(a):
    return [[x.conjugate() for x in row] for row in a]


def kron(a, b):
    n = len(b)
    return mat(len(a)*n, lambda i, j: a[i//n][j//n]*b[i % n][j % n])


def hs2(a):
    return sum((x.re**2 + x.im**2 if isinstance(x, G) else x*x)
               for row in a for x in row)


def crop(a, indices):
    return [[a[i][j] for j in indices] for i in indices]


def off(a):
    return mat(len(a), lambda i, j: a[i][j] if i != j else 0)


def average(items):
    return scale(F(1, len(items)), add(*items))


def swap(a, b, phase):
    v = mat(3, lambda i, j: 0)
    v[a][b], v[b][a] = phase, phase.conjugate()
    return v


def align(a, d):
    indices = [(i, j) for i in range(d) for j in range(d) if i != j]
    return [[a[d*i+k][d*j+l] for k, l in indices] for i, j in indices]


def outer(a):
    z = [x for i, row in enumerate(a) for j, x in enumerate(row) if i != j]
    return mat(len(z), lambda i, j: z[i]*z[j].conjugate())


def matrix_checks():
    # Partial swaps have eigenvalues 0, -1, 1. t = 2 atan(w) gives exact s,c.
    w = F(1, 4096)
    c, s = (1-w*w)/(1+w*w), 2*w/(1+w*w)
    lo, hi = 2*(w-w**3/3), 2*w
    require(0 < lo < hi and hi**2 < F(3, 5)**4*F(1, 8)**2 / (3*64),
            "angle interval")
    one = diag([1]*3)
    Q = diag([1, F(3, 5), F(1, 4)])
    W = kron(Q, Q)
    Z, R = mul(W, W), mul(Q, Q)
    ix = [0, 1, 3, 4]
    core = [0, 1]
    blocks = [swap(0, 1, 1), swap(0, 2, imag),
              swap(0, 1, imag), swap(1, 2, G(F(3, 5), F(4, 5)))]
    trigs, cs = [], []
    for b in blocks:
        equal(mul(b, b, b), b, "partial swap spectrum")
        u, v = add(one, scale(c-1, mul(b, b))), scale(s, b)
        trigs.append((u, v))
        equal(add(mul(u, u), mul(v, v)), one, "functional calculus")
        plus, minus = add(u, scale(imag, v)), sub(u, scale(imag, v))
        test = average([kron(z, bar(z)) for z in [plus, minus]])
        equal(test, add(kron(u, bar(u)), kron(v, bar(v))), "phase average")
        cs.append(test)
    u, v = trigs[2]
    reject("missing conjugation", equal, cs[2], add(kron(u, u), kron(v, v)),
           "missing conjugation")
    # Check the parallelogram identity in (7), clearing sqrt(2).
    for x, y in product(blocks, repeat=2):
        z, h = add(x, y), sub(x, y)
        diff = sub(kron(x, bar(x)), kron(y, bar(y)))
        ip = (hs2(add(z, h))-hs2(z)-hs2(h))/F(2)
        equal(4*hs2(diff), 2*hs2(z)*hs2(h)+2*ip**2, "tensor norm identity")

    center = average(cs)
    ls = []
    for i in range(2):
        y = sub(cs[i], cs[i+2])
        l = mul(W, add(mul(center, Z, y), mul(y, Z, center)), W)
        ls.append(crop(l, ix))

    def effect(indices):
        m = average([cs[i] for i in indices])
        t = mul(W, m, W)
        return crop(mul(t, t), ix)

    def signed_sum(signs):
        return average([scale(signs[i], ls[i]) for i in range(2)])

    for signs in product((-1, 1), repeat=2):
        first = [j if signs[j] == 1 else j+2 for j in range(2)]
        second = [(j+2) % 4 for j in first]
        equal(sub(effect(first), effect(second)), signed_sum(signs),
              "paired effect identity")
        # Equation (9), independently built from products of trigonometric blocks.
        m = average([cs[i] for i in first])
        actual = align(crop(mul(m, Z, m), ix), 2)
        terms = [outer(crop(mul(x, R, y), core)) for i in first for j in first
                 for x in trigs[i] for y in trigs[j]]
        equal(actual, scale(F(1, 4), add(*terms)), "erased realignment")
    target = sub(effect([0, 1]), effect([2, 3]))
    reject("wrong swap sign", equal, target, signed_sum((1, -1)), "wrong swap sign")
    small = crop(mul(W, average(cs[:2]), W), ix)
    reject("discarded leakage", equal, effect([0, 1]), mul(small, small),
           "discarded leakage")
    reject("amplitude used as probability", equal, effect([0, 1]), small,
           "amplitude used as probability")
    # First pair has only in-core off-diagonal entries. The rational upper angle
    # check strengthens (7) here by omitting the subtracted error entirely.
    x, y = [off(crop(blocks[j], core)) for j in (0, 2)]
    diff2 = hs2(sub(kron(x, bar(x)), kron(y, bar(y))))
    q4 = F(3, 5)**4
    require(F(hs2(ls[0]))/4 >= (q4*q4*hi**2)**2*diff2,
            "masked lower bound without needing residual")
    print("PASS  16 tensor norms, 4 paired swaps, exact leakage and realignment")


def large_window():
    # d=D=8, Q=I. X masks 1,2 are actual Paulis. 4,5 are feasible
    # comparison blocks with disjoint shifts, on data satisfying (11).
    d, m = 8, 2
    beta = F(1, 8)**2 * F(d-1, d)
    w = F(1, 512)
    c, s = (1-w*w)/(1+w*w), 2*w/(1+w*w)
    tupper = 2*w
    require(tupper**2 <= beta/64 and d*(d-1) >= 8*m, "rank regime")

    def coefficients(pair):
        # In the shift basis, multiplication is xor convolution.
        amps = [0]*d
        amps[0] = c*c
        for x in pair:
            amps[x] += s*s/m
        return [sum(amps[x]*amps[x ^ y] for x in range(d)) for y in range(d)]

    def parity(z):
        return (-1)**bin(z).count("1")

    def transform(coefs, j):
        return sum(parity(j & i)*a for i, a in enumerate(coefs))

    actual, comp = coefficients((1, 2)), coefficients((4, 5))
    difference = [x-y for x, y in zip(comp, actual)]
    vals = [transform(difference, j) for j in range(d)]
    projection = d*(difference[4]+difference[5])
    equal(projection, 2*d*s*s*c*c, "projected trace")
    require(projection >= d*tupper**2*beta/12, "projected trace margin")
    equal(d*sum(x*x for x in vals), d*d*sum(x*x for x in difference),
          "realignment Frobenius isometry")
    require(m*max(abs(x) for x in vals)**2 >= (beta*tupper**2/12)**2,
            "large-window operator bound")
    print("PASS  rank test on 8 states and 2 observables, all shift characters")


def clock_edges(T, boundary=1):
    edges, bad = [], []
    for bits in product((0, 1), repeat=T):
        if any(p == (0, 1) for p in zip(bits, bits[1:])):
            continue
        word = (boundary,) + bits + (0,)
        j = sum(bits)
        for p in range(1, T+1):
            if word[p-1:p+2] == (1, 0, 0):
                changed = bits[:p-1] + (1,) + bits[p:]
                if changed != (1,)*(j+1) + (0,)*(T-j-1):
                    bad.append((j, p))
                edges.append((j, p))
    require(not bad and sorted(edges) == [(i, i+1) for i in range(T)],
            "clock sentinel")


def positive_definite(a):
    # Rational elimination for the shifted path forms.
    while a:
        require(a[0][0] > 0, "path form not positive")
        a = [[a[i][j] - F(a[i][0])*a[0][j]/a[0][0]
              for j in range(1, len(a))] for i in range(1, len(a))]


def path_checks():
    for T in range(2, 11):
        clock_edges(T)
    reject("clock sentinel", clock_edges, 4, 0)
    for m in range(2, 17):
        path = mat(m, lambda i, j: (1 if i in (0, m-1) else 2)
                   if i == j else -int(abs(i-j) == 1))
        equal([sum(row) for row in path], [0]*m, "constant history")
        lower = sub(path, diag([F(1, m*m)]*m))
        # Lift the constant mode with a rank-one orthogonal projector.
        positive_definite(add(lower, mat(m, lambda i, j: F(1, m))))
        positive_definite(add(lower, diag([1]+[0]*(m-1))))
    reject("path form not positive", positive_definite, lower)
    print("PASS  unary transitions through 10 bits and 30 exact shifted path forms")


def grid(v, L, omega, delta):
    c = F(3, 8)
    center, no = c+v/8, c+3*v/8
    inner = [center-omega/2, center+omega/2]
    outer = [center-delta/2, center+delta/2]
    require((delta-omega)**2*L == 1 and delta > omega and
            all((e*L).denominator == 1 for e in inner), "filter grid")
    equal(inner, [c, c+v/4], "inner endpoints")
    equal(outer, [c-v/16, c+5*v/16], "outer endpoints")
    require(no-outer[1] == v/16 and F(1, 4) <= outer[0] < outer[1] <= F(3, 4),
            "NO margin")


def reduction_check(loss):
    require(F(1, 9)+loss < F(1, 8) and F(4, 9)-F(1, 32)-loss > F(3, 8),
            "rounding margin")


def history_checks():
    reduction_check(F(1, 1024))
    reject("rounding margin", reduction_check, F(1, 64))
    count = 0
    for p, j in product(range(2, 22), range(1, 9)):
        M = 2**p
        gamma, lam = F(1, M**2), F(1, 64*M**3)
        u = lam/M
        equal(2*lam**2/gamma, u/32, "perturbation cost")
        require(gamma/2 >= F(4, 9)*u, "history gap")
        v = u/2**j
        L = (8/v)**2
        omega, delta = v/4, 3*v/8
        grid(v, L, omega, delta)
        require(L.denominator == 1 and 4**((L.numerator.bit_length()-1)//2) == L,
                "grid power of four")
        count += 1
    reject("filter grid", grid, v, L/4, omega, delta)
    for n in (1024, 2048, 4096):
        require(comb(n//2, 6) >= 2*n**4, "Pauli supply")
    print("PASS ", count, "history scales, dyadic windows and rounding margins")


def main():
    constants()
    angle_checks()
    sign_checks()
    matrix_checks()
    large_window()
    path_checks()
    history_checks()
    require(len(negatives) >= 5 and len(set(negatives)) == len(negatives),
            "insufficient distinct negative controls")
    for name in negatives:
        print("REJECTED  " + name)
    print("PASS  all finite checks and", len(negatives), "failing negative controls")


if __name__ == "__main__":
    main()
