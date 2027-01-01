"""Offline exact certificate checks for PC-5429. Python 3 standard library."""
from fractions import Fraction as Q
from itertools import combinations, product


class Rejected(Exception):
    pass


def check(condition, reason):
    if not condition:
        raise Rejected(reason)


def negative(name, expected, fn, *args):
    try:
        fn(*args)
    except Rejected as exc:
        if str(exc) != expected:
            raise
        print("REJECT", name, "-", expected)
    else:
        raise RuntimeError("undetected mutation: " + name)


# a + b*w for w^2 + w + 1 = 0. i is reserved for the separate Pauli test.
class E:
    def __init__(self, a=0, b=0):
        self.a, self.b = Q(a), Q(b)

    def __add__(self, other):
        v = lift(other)
        return E(self.a + v.a, self.b + v.b)

    __radd__ = __add__

    def __mul__(self, other):
        v = lift(other)
        return E(self.a*v.a-self.b*v.b, self.a*v.b+self.b*v.a-self.b*v.b)

    __rmul__ = __mul__

    def star(self):
        return E(self.a-self.b, -self.b)

    def real(self):
        return self.a-self.b/2

    def norm2(self):
        return self.a**2-self.a*self.b+self.b**2

    def __eq__(self, other):
        v = lift(other)
        return (self.a, self.b) == (v.a, v.b)


def lift(x):
    return x if isinstance(x, E) else E(x)


I = range(3)
edges = tuple(combinations(I, 2))
w = E(0, 1)
ph = (E(1), w, w*w)
one = (E(1),)*3
conj = lambda v: tuple(z.star() for z in v)


def gram(v, weight=1):
    return [[weight*v[i]*v[j].star() for j in I] for i in I]


def add(*matrices):
    return [[sum(M[i][j] for M in matrices) for j in I] for i in I]


def quadratic(R, v):
    return sum(v[i].star()*R[i][j]*v[j] for i in I for j in I)


def trace(R):
    return sum(R[i][i].real() for i in I)


def coherence(R):
    return sum(R[i][j].real() for i, j in edges)


def psd(R):
    check(all(R[i][j] == R[j][i].star() for i in I for j in I), "Hermiticity")
    a, b, c = (R[i][i].real() for i in I)
    check(min(a, b, c) >= 0, "diagonal")
    for i, j in edges:
        check(R[i][i].real()*R[j][j].real() >= R[i][j].norm2(), "principal pair")
    det = (a*b*c + 2*(R[0][1]*R[1][2]*R[2][0]).real()
           - a*R[1][2].norm2()-b*R[2][0].norm2()-c*R[0][1].norm2())
    check(det >= 0, "full determinant")


def cavity(v=ph, reverse=True):
    columns = (v, conj(v) if reverse else v)
    # Divide the interaction by g/sqrt(2). Check its 2x2 Gram matrix.
    for i, j in product(range(2), repeat=2):
        check(sum(a.star()*b for a, b in zip(columns[i], columns[j])) ==
              3*int(i == j), "mode Gram")
    corrected = [tuple(a*b for a, b in zip(col, conj(ph))) for col in columns]
    check(corrected == [one, ph], "phase correction")


def complete(Xs, xs, zs, R, x, doubles, triple=0):
    """Check (1), reconstruct the singleton and double moments of (2)."""
    check(add(*Xs) == R, "singleton sum")
    check(min(xs) >= 0 and sum(xs) <= x, "vacuum budget")
    check(min(zs.values()) >= 0, "directed positivity")
    check(all(zs[i, j]+zs[j, i] <= d for (i, j), d in zip(edges, doubles)),
          "pair budget")
    rebuilt = []
    used = dict.fromkeys(edges, Q(0))
    for i, X in enumerate(Xs):
        psd(X)
        t = X[i][i].real()
        row = [X[j][i] for j in I]
        for j in I:
            if j != i:
                check(row[j].norm2() <= xs[i]*zs[i, j], "PPT minor")
        if all(row[j] == 0 for j in I if i != j):
            rebuilt.append(X)  # direct sum of singleton i and a pair block
            continue
        # r = row/sqrt(t), so no floating square roots are needed.
        pure = gram(row, 1/t)
        residual = add(X, gram(row, -1/t))
        psd(residual)
        check(all(z == 0 for z in residual[i]), "residual support")
        rebuilt.extend((pure, residual))
        for j in I:
            if j != i:
                used[tuple(sorted((i, j)))] += t*pure[j][j].real()/xs[i]
    check(add(*rebuilt) == R, "reconstruction")
    check(all(used[e] <= d for e, d in zip(edges, doubles)), "constructed doubles")
    check(x + trace(R) + sum(doubles) + triple == 1 and triple >= 0, "trace")
    return used


def capacity(c, claimed):
    # Construct primal weights and match the elementary dual upper bound.
    a, b, d = sorted(c)
    weights = (0, a, b) if d > a+b else ((a+b-d)/2, (a+d-b)/2, (b+d-a)/2)
    check(min(weights) >= 0 and
          all(weights[i]+weights[j] <= val
              for (i, j), val in zip(edges, (a, b, d))), "capacity feasible")
    check(sum(weights) == claimed == min(sum(c)/2, a+b), "capacity optimum")


def pauli(spectator=True, imag_sign=1, yy=1):
    # Multiply Pauli strings on every computational ket. Store coefficients
    # as real and imaginary integers in units of 1/4.
    for i, j in edges:
        k = 3-i-j
        for mask, imag in product(range(8), (False, True)):
            out = mask ^ (1 << i) ^ (1 << j)
            got = [0, 0]
            if not spectator or not (mask >> k & 1):
                terms = (("YX", imag_sign), ("XY", -imag_sign)) if imag else (
                    ("XX", 1), ("YY", yy))
                for word, sign in terms:
                    power = 0
                    for site, op in zip((i, j), word):
                        if op == "Y":
                            power += 1 + 2*((mask >> site) & 1)
                    got[power % 2] += sign*(-1)**(power//2)
            want = [0, 0]
            if mask in (1 << i, 1 << j):
                check(out in (1 << i, 1 << j), "swap")
                want[int(imag)] = -2 if imag and mask == 1 << i else 2
            check(got == want, "Pauli operator")


def aggregate(a, coefficient=4):
    # Product singleton amplitudes (a,1,1), vacuum amplitude 1.
    # sqrt(ty)=sqrt(2)*a. The active branch has 0<=a<=1.
    p, d = a*a+2, 2*a*a
    v = min(a/p, Q(1, 3))  # h/sqrt(2)
    if a <= 1:
        g = a*a/p
    else:
        g = Q(1, 3)
    check(g <= Q(1, 2) and g*(1-g) == 2*v*v, "small root")
    F3 = (a+2)**2
    bound = p*(2-g+coefficient*v)
    check(F3 <= bound and (a > 1 or F3 == bound), "aggregate endpoint")
    check(p*p*g*(1-g) <= d, "attainment budget")


def sign_identity(R, multiplier=2):
    for i, j in edges:
        s = tuple(E(1 if k in (i, j) else -1) for k in I)
        check(quadratic(R, s) == trace(R)-2*coherence(R)+
              2*multiplier*R[i][j].real(), "sign identity")


def sharp(a, b, lam, coefficient=2):
    x = a*b/lam
    singles = (E(a), E(a+b), E(b))
    R = gram(singles)
    q = a*a*b*b/x
    sign_identity(R)
    check(coherence(R)-trace(R)/2 == coefficient*a*b == lam*x+q/lam,
          "sharp product")


def score(R, x, ds, lam=Q(1, 16), claimed=Q(167, 4000)):
    psd(R)
    check(x+trace(R)+sum(ds) == 1, "trace")
    check(quadratic(R, one) == 3*Q(27, 100), "W fidelity")
    check(coherence(R) == Q(51, 200), "coherence")
    val = coherence(R)-trace(R)/2-lam*x-sum(ds[1:])/lam
    check(val == claimed and val > 0, "linear witness")
    check((coherence(R)-trace(R)/2)**2 > 4*x*sum(ds[1:]), "nonlinear witness")
    critical = (2+2*(lam*x+sum(ds[1:])/lam)/trace(R))/3
    check(critical == Q(1453, 1800), "mode threshold")
    return val


def distribution(R, x, ds):
    """Independently sum the Born weights of actual seven-setting readout.
    Block diagonal benchmark. Each spectator-zero pair has four sign outcomes.
    Ground and double populations contribute only to normalization.
    """
    total = -x/16
    for i in I:
        total -= R[i][i].real()/2
    for (i, j), d in zip(edges, ds):
        if 2 in (i, j):
            total -= 16*d
        proj = x + R[i][i].real() + R[j][j].real() + d
        for _axis in ("X", "Y"):
            mass = Q(0)
            for a, b in product((-1, 1), repeat=2):
                v = [E(0)]*3
                v[i], v[j] = E(a), E(b)
                prob = (x+d+quadratic(R, v).real())/4
                check(prob >= 0, "outcome positivity")
                mass += prob
                total += a*b*prob/4
            check(mass == proj <= 1, "spectator probability")
            # The complementary spectator outcome scores zero.
    check(total == Q(167, 4000), "direct readout")
    print("PASS direct seven-setting expectation =", total)


def statistics(n=4000000, span=19, eps=Q(1, 2000)):
    intervals = [(-16, 0)]+[(-Q(1, 4), Q(1, 4))]*6
    probs = [Q(hi-lo, span) for lo, hi in intervals]
    check(sum(probs) == 1, "setting probabilities")
    for endpoint in product((0, 1), repeat=7):
        f = [intervals[i][v] for i, v in enumerate(endpoint)]
        lo = sum(v[0] for v in intervals)
        check(sum(r*(lo+(y-ab[0])/r) for r, ab, y in zip(probs, intervals, f))
              == sum(f), "score mean")
    t = Q(3, 100)
    check(span*eps+t == Q(79, 2000) < Q(167, 4000), "decision threshold")
    check(2*n*t*t/span**2 == Q(7200, 361) > 19, "tail exponent")


def main():
    cavity()
    pauli()
    print("PASS cavity Gram and phase map, 48 computational-basis Pauli actions")
    components = [gram(v, Q(1, 10)) for v in (one, ph)]
    R = add(gram(one, Q(9, 100)), gram(ph, Q(1, 100)))
    x, ds = Q(1, 2), (Q(198, 1000), Q(1, 1000), Q(1, 1000))
    sign_identity(R)
    distribution(R, x, ds)
    print("PASS mixed singleton block, F=27/100 C=51/200 S=",
          score(R, x, ds), " mode threshold=1453/1800", sep="")
    xs = [Q(1, 6)]*3
    zs = {(i, j): Q(1, 150) for i, j in product(I, repeat=2) if i != j}
    pooled = [Q(1, 15)]*3
    cuts = []
    for v, base in zip((one, ph), components):
        Xs = [gram(v, Q(1, 30))]*3
        consumed = complete(Xs, xs, zs, base, x, pooled)
        check(set(consumed.values()) == {Q(1, 75)}, "countermodel residual")
        cuts.append(Xs)
    blend = lambda A, B: [[Q(9, 10)*A[i][j]+Q(1, 10)*B[i][j]
                           for j in I] for i in I]
    check(blend(*components) == R and sum(ds) == sum(pooled), "same pooled data")
    mixed = [blend(A, B) for A, B in zip(*cuts)]
    complete(mixed, xs, zs, R, x, pooled)
    zero = gram(one, 0)
    pair = gram((E(0), E(1), w), Q(1, 2))
    zeros = dict.fromkeys(zs, Q(0))
    complete([pair, zero, zero], [0]*3, zeros, pair, 0, [0]*3)
    print("PASS constructive completions, pure cuts consume 1/75 per pair, mixed residual and zero branches")
    for c in product(map(Q, range(7)), repeat=3):
        capacity(c, min(sum(c)/2, sum(c)-max(c)))
    for i in range(201):
        aggregate(Q(i, 100))
    for a, b, lam in product((Q(1, 3), Q(1), Q(2), Q(1, 16)), repeat=3):
        sharp(a, b, lam)
    print("PASS 343 capacity triples, 201 aggregate endpoints/checks, 64 sharp products")
    statistics()
    print("PASS 128 score vertices, cutoff=79/2000 exponent=7200/361")
    Xs, base = cuts[0], components[0]
    tests = [
        ("duplicate cavity column", "mode Gram", cavity, ph, False),
        ("bad emitter phase", "mode Gram", cavity, (E(1), w, w)),
        ("no spectator", "Pauli operator", pauli, False),
        ("inverted imaginary part", "Pauli operator", pauli, True, -1),
        ("negative YY", "Pauli operator", pauli, True, 1, -1),
        ("missing cut", "singleton sum", complete, Xs[:2], xs, zs, base, x, pooled),
        ("excess vacuum", "vacuum budget", complete, Xs, [Q(1, 5)]*3, zs, base, x, pooled),
        ("overspent edge", "pair budget", complete, Xs, xs, zs, base, x, ds),
        ("lost directed weight", "PPT minor", complete, Xs, xs, zeros, base, x, pooled),
        ("extra triple", "trace", complete, Xs, xs, zs, base, x, pooled, Q(1, 100)),
        ("indefinite block", "full determinant", psd,
         [[E(1 if i == j else -1) for j in I] for i in I]),
        ("triangle-only rule", "capacity optimum", capacity, (Q(1), Q(1), Q(4)), Q(3)),
        ("wrong aggregate slope", "aggregate endpoint", aggregate, Q(1, 2), 3),
        ("sign factor", "sign identity", sign_identity, R, 1),
        ("stronger false coefficient", "sharp product", sharp, Q(1), Q(1), Q(1), Q(19, 10)),
        ("wrong mode", "W fidelity", score, components[1], x, ds),
        ("pool pairs", "linear witness", score, R, x, pooled),
        ("change lambda", "linear witness", score, R, x, ds, Q(1, 8)),
        ("shorter sample", "tail exponent", statistics, 3000000),
        ("misweighted settings", "setting probabilities", statistics, 4000000, 18),
        ("larger readout error", "decision threshold", statistics, 4000000, 19, Q(1, 1000)),
    ]
    for case in tests:
        negative(*case)
    print("PASS all positive checks and", len(tests), "negative controls")


if __name__ == "__main__":
    main()
