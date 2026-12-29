"""PC-3715. Exact certificates for the finite instances in proof.md.

Only standard-library integer and rational arithmetic. No input files, network,
randomness, floating point, subprocesses or worker threads. No reliance on assert.
"""
from dataclasses import dataclass, replace
from fractions import Fraction as Q
from itertools import product
from functools import lru_cache


class Invalid(Exception):
    pass


def check(condition, message):
    if not condition:
        raise Invalid(message)


def check_identity(reverse=False):
    """Formal per-question check of (9), before summing the trit projectors.

    Move Bob's C to the right. Collapse adjacent equal projectors on Alice
    without commuting A with D. Words denote products from left to right.
    """
    def reduced(terms):
        result = {}
        for word, coefficient in terms:
            left = ""
            for letter in word:
                if letter != "C" and not left.endswith(letter):
                    left += letter
            key = left + ("C" if "C" in word else "")
            result[key] = result.get(key, 0) + coefficient
        return {k: v for k, v in result.items() if v}

    # (D-I/3) AA (I-C) + D C D A. Reversing the second reduced
    # outer product changes its contribution to A D C D.
    third = Q(1, 3)
    lhs = [(d+"AA"+c, x*y) for d, x in (("D", 1), ("", -third))
           for c, y in (("", 1), ("C", -1))]
    lhs.append(("ADCD" if reverse else "DCDA", 1))
    # Sum of (D-I/3)A vanishes by completeness.
    rhs = [("DA", 1), ("A", -third), ("AC", third)]
    check(reduced(lhs) == reduced(rhs), "projector order")
    # Sum (D-I/3)^2 over the three trit projectors.
    square = reduced([("DD", 1), ("D", -2*third), ("", third**2)])
    check(square["D"] + 3*square[""] == 2*third, "centering")


# Products of square roots of 2, 3, 5. Masks index a rational basis.
radicands = (1, 2, 3, 6, 5, 10, 15, 30)


class Surd:
    def __init__(self, x=0, mask=0):
        self.c = {mask: Q(x)} if x else {}

    def __add__(self, other):
        r = Surd()
        r.c = self.c.copy()
        for i, v in surd(other).c.items():
            r.c[i] = r.c.get(i, 0) + v
            if not r.c[i]:
                del r.c[i]
        return r

    __radd__ = __add__

    def __mul__(self, other):
        r = Surd()
        for i, x in self.c.items():
            for j, y in surd(other).c.items():
                k = i ^ j
                r.c[k] = r.c.get(k, 0) + x*y*radicands[i & j]
                if not r.c[k]:
                    del r.c[k]
        return r

    __rmul__ = __mul__

    def __neg__(self):
        return self * (-1)

    def __eq__(self, other):
        return self.c == surd(other).c

    def rational(self):
        check(set(self.c) <= {0}, "irrational residue")
        return self.c.get(0, Q(0))


def surd(x):
    return x if isinstance(x, Surd) else Surd(x)


s2, s3, s5 = (Surd(1, i) for i in (1, 2, 4))


def dot(x, y):
    return sum((u*v for u, v in zip(x, y)), Surd())


def tensor(x, y):
    return [surd(u)*v for u in x for v in y]


def matrix_data(k, v, mutate=""):
    """Build the filtered Gram sum in row-major tensor order."""
    root = {Q(1, 200000): Q(1, 1000)*s5, Q(1, 30000): Q(1, 300)*s3}[v]
    check(root*root == v, "square root")
    m = (k+1)*root
    w = [[0, 0, 0, 0, 0, 1, 0, 1, 0],
         [s2*root, 0, 0, 0, 1, 0, 0, 0, -1],
         [0, s2, 0, m, k, 0, 0, 0, k],
         [0, 0, s2, 0, 0, -k, -m, k, 0]]
    if mutate == "filter sign":
        w[3][6] = m
    weights = [2*k*k-k-1, k+1, 1, 1]
    if mutate == "negative weight":
        weights[0] = -weights[0]
    check(min(weights) > 0, "Gram weights")
    # Independent rows via coordinates 12,00,01,02 in triangular order.
    for i, j in enumerate([5, 0, 1, 2]):
        check(w[i][j] != 0 and all(w[h][j] == 0 for h in range(i)), "rank")
    rho = [[sum((surd(r[i])*r[j]*a for r, a in zip(w, weights)), Surd())
            for j in range(9)] for i in range(9)]
    F = 2*v*(k+1)
    N = 8*k*k+4+F*(k+2)
    check(sum(rho[j][j] for j in range(9)) == N, "trace")
    for i, j, a, b in product(range(3), repeat=4):
        check(rho[3*i+j][3*a+b] == rho[3*i+b][3*a+j], "partial transpose")

    # Use unnormalized measurement vectors to avoid extra field extensions.
    trine = [(1, 0), (Q(-1, 2), s3*Q(1, 2)), (Q(-1, 2), s3*Q(-1, 2))]
    f = [[1, s2*u, s2*w] for u, w in trine]
    r = [[1, -root*u, root*w] for u, w in trine]
    if mutate == "trit basis":
        f[1] = f[0]
    if mutate == "wrong click":
        r[1], r[2] = r[2], r[1]
    for i, j in product(range(3), repeat=2):
        check(dot(f[i], f[j]) == 3*(i == j), "trit basis")
    check(all(dot(c, c) == 1+v for c in r), "click normalization")
    basis = [[int(i == j) for i in range(3)] for j in range(3)]

    def prob(a, b):
        u = tensor(a, b)
        return dot(u, [dot(row, u) for row in rho]).rational() / (
            dot(a, a).rational()*dot(b, b).rational()*N)

    p = sum(prob(basis[0], b) for b in basis)
    clicks = [prob(basis[0], c) for c in r]
    totals = [sum(prob(a, c) for a in basis) for c in r]
    joint = [[prob(a, c) for c in r] for a in f]
    z = sum(joint[i][i] for i in range(3))
    check(z == 0 and all(joint[i][i] == 0 for i in range(3)), "forbidden events")
    y, q = sum(clicks)/3, sum(totals)/3
    check(p == (4+F)/N and y == (F+2*v)/((1+v)*N), "binary contractions")
    check(q == y+(4*v*k*k+F*(k+1))/((1+v)*N), "click marginal")
    check(clicks == [y]*3 and totals == [q]*3, "isotropy")
    check(all(sum(row[j] for row in joint) == q for j in range(3)), "trit sums")
    return p-y, y, q, z


# Closed rational intervals, with no truncation until displaying the result.
class I:
    def __init__(self, lo, hi=None):
        self.lo = Q(lo)
        self.hi = self.lo if hi is None else Q(hi)
        check(self.lo <= self.hi, "interval order")

    def __add__(self, other):
        b = interval(other)
        return I(self.lo+b.lo, self.hi+b.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-interval(other))

    def __rsub__(self, other):
        return interval(other) + (-self)

    def __mul__(self, other):
        b = interval(other)
        p = [u*w for u in (self.lo, self.hi) for w in (b.lo, b.hi)]
        return I(min(p), max(p))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = interval(other)
        check(b.lo > 0, "division domain")
        return self * I(1/b.hi, 1/b.lo)


def interval(x):
    return x if isinstance(x, I) else I(x)


def log_core(x):
    check(1 <= x <= 2, "log reduction")
    a = (x-1)/(x+1)
    n = 64
    low = 2*sum(a**(2*j+1)/(2*j+1) for j in range(n))
    return I(low, low + 2*a**(2*n+1)/((2*n+1)*(1-a*a)))


LN2 = log_core(Q(2))


@lru_cache(None)
def ln(x):
    x = Q(x)
    check(x > 0, "log domain")
    d = 0
    while x < 1:
        x *= 2
        d -= 1
    while x >= 2:
        x /= 2
        d += 1
    return d*LN2 + log_core(x)


def down(x, scale):
    return (x*scale).__floor__()


def show(x, power):
    a = interval(x)
    scale = 10**(power+6)
    lo, hi = down(a.lo, scale), -down(-a.hi, scale)

    def fixed(u):
        return ("-" if u < 0 else "") + f"{abs(u)//10**6}.{abs(u)%10**6:06d}"
    return f"[{fixed(lo)}, {fixed(hi)}] x 10^-{power}"


@dataclass(frozen=True)
class Case:
    name: str
    k: int
    v: Q
    a: Q
    b: Q
    g: Q
    e: Q
    predictor: Q
    sampling: Q
    rate: Q
    noise: Q = Q(0)
    radius: Q = Q(0)


A = Case("A", 79999999999, Q(1, 200000), Q("1e-5"), Q("1e-8"),
         Q(1, 10), Q(1, 5), Q(1, 4), Q("2.2e-26"), Q("1e-49"))
B = Case("B", 2000000000, Q(1, 30000), Q("1.5e-5"), Q("1.5e-7"),
         Q(1, 40), Q(1, 16), Q(2, 5), Q("5e-25"), Q("1e-46"))
C = replace(B, name="C", noise=Q("1e-21"), radius=Q("1e-23"),
            sampling=Q("4e-25"), rate=Q("4e-47"))


@lru_cache(None)
def source(k, v):
    return matrix_data(k, v)


def certify(c, report=False):
    a, b, g, e, r, pi = c.a, c.b, c.g, c.e, c.predictor, c.sampling
    check(0 < a <= Q(1, 16) and 0 < b <= 1 and 0 < g <= 1 and
          e > 0 and 0 < r < 1 and 0 < pi <= 1 and c.rate > 0, "parameters")
    d, noise = c.radius, c.noise
    check(0 <= noise <= 1 and d >= 0, "mixing")
    if d:
        check(noise/9 > 2*d, "PPT ball")
    nominal = source(c.k, c.v)
    white = [Q(2, 9), Q(1, 9), Q(1, 3), Q(1, 3)]
    x, y, q, z = [I((1-noise)*p+noise*o-u*d, (1-noise)*p+noise*o+u*d)
                  for p, o, u in zip(nominal, white, [1, 1, 1, 3])]
    bell = y-2*x-z
    check(bell.lo > 0, "Bell separation")
    t = Q(3, 2)*a*a/b
    check(a <= t/100 and b <= min(1, t)/1000, "projection constants")
    h = 2*(1+1/g)*t
    test_max = 12*h
    check(max(8*(1+g)*t, 4*(1+g)*t*(2*b+b*b),
              4*(1+g)*t*b*b) <= test_max, "test norm")
    K = (1+1/e)*(4+test_max)
    loss = (1+e)*((1+g)*t*(2*x+2*b*y+b*b*q)+h*z)
    W = b+(1-b)*x+a*(1-b)*y-b*(1-a)*q
    gain = x*Q(1, 2)*ln(2*r)+(x*Q(1, 2)+a*y)*ln(2*(1-r))
    score = W*LN2/2-loss
    cost = (W*LN2-gain)/2
    # The only irrational score is ln(2). Round down for implementation.
    scale = 10**32
    pass_score = down(LN2.lo, scale)
    check(LN2.hi-Q(pass_score, scale) < Q(2, scale), "score rounding")
    threshold = down(score.lo, scale)-3
    coding = -down(-(cost/LN2).hi, scale)+1
    check(0 < Q(threshold, scale) < score.lo-Q(2, scale), "score slack")
    check(0 < cost.lo and cost.hi < Q(coding, scale)*LN2.lo, "coding slack")
    tax = pi*K*ln(26)
    bound = pi*((I(Q(threshold, scale))-tax)/LN2-Q(coding, scale))
    check(bound.lo > c.rate, "rate margin")
    if report:
        published = {
            "A": (346572290650137761353846, 499998125030481224006064, Q(1194, 25)),
            "B": (5198473896478631814994612, 7499812510640401085554736, Q(52819, 500)),
            "C": (5198473896478631933830246, 7499812510640413170160354, Q(52819, 500)),
        }
        check(pass_score == 69314718055994530941723212145817 and
              (threshold, coding, K) == published[c.name], "protocol constants")
        power = 24 if c.name == "A" else 22
        print(f"\n{c.name}: k={c.k} v={c.v} noise={noise} radius={d}")
        print("  Base rank 4, trace, partial transpose, projectors, Born sums: PASS")
        if noise:
            print("  minimum eigenvalue lower bound for state and PT:", noise/9-2*d)
        print("  Bell score:", show(bell, 17 if c.name == "A" else 15))
        print("  G/2 (nats):", show(gain/2, power))
        print("  loss (nats):", show(loss, power))
        print("  stability K:", K)
        print("  disclosure (nats):", show(tax, power))
        print("  integer scores at scale 10^32 (pass, threshold, coding):",
              pass_score, threshold, coding)
        print("  achievable supremum lower bound (bits/pair):",
              show(bound, 49 if c.name == "A" else 47))
        print("  certified target (bits/pair):", c.rate, "PASS")
    return bound


def reject(label, expected, operation):
    try:
        operation()
    except Invalid as exc:
        check(str(exc) == expected, "unexpected failure for " + label)
        print("  REJECT", label, "->", str(exc))
        return
    raise Invalid("negative control accepted: " + label)


def main():
    print("PC-3715 | rational, multiquadratic and interval checks")
    check_identity()
    print("Noncommuting projector identity (9) and centering: PASS")
    values = [a*sum(clicks)-2*a-clicks[i]
              for a, i, clicks in product(range(2), range(3), product(range(2), repeat=3))]
    check(max(values) == 0 and len(values) == 48, "local bound")
    print("48 deterministic assignments: maximum 0")
    for case in (A, B, C):
        certify(case, True)
    check(A.rate > 10**35 * Q("6e-85"), "comparison")
    print("\nNegative controls (each must fail at the indicated check)")
    reject("transposed outer product", "projector order", lambda: check_identity(True))
    for mutation, reason in (("negative weight", "Gram weights"),
                             ("filter sign", "partial transpose"),
                             ("trit basis", "trit basis"),
                             ("wrong click", "forbidden events")):
        reject(mutation, reason, lambda: matrix_data(A.k, A.v, mutation))
    for label, case, reason in (
            ("oversize neighborhood", replace(C, radius=Q("1e-22")), "PPT ball"),
            ("white source", replace(B, noise=Q(1)), "Bell separation"),
            ("unbiased predictor", replace(B, predictor=Q(1, 2)), "rate margin"),
            ("excess sampling", replace(A, sampling=Q("1e-24")), "rate margin"),
            ("inflated target", replace(B, rate=Q("2e-46")), "rate margin")):
        reject(label, reason, lambda: certify(case))
    print("\nPASS: 3 positive certificates, 10 required rejections.")


if __name__ == "__main__":
    main()
