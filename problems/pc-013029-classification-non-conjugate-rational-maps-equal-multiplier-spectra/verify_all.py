"""Exact certificates for the degree-11 pair in proof.md. No input files."""
from dataclasses import dataclass, replace
from math import gcd, isqrt


class Failure(Exception):
    pass


def require(condition, label):
    if not condition:
        raise Failure(label)


@dataclass(frozen=True)
class K:
    """a + b sqrt(5) + i(c + d sqrt(5)), with integer coefficients."""
    a: int
    b: int = 0
    c: int = 0
    d: int = 0

    def __add__(self, other):
        y = scalar(other)
        return K(self.a + y.a, self.b + y.b, self.c + y.c, self.d + y.d)

    __radd__ = __add__

    def __neg__(self):
        return K(-self.a, -self.b, -self.c, -self.d)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        y = scalar(other)
        a, b, c, d = self.a, self.b, self.c, self.d
        return K(a*y.a + 5*b*y.b - c*y.c - 5*d*y.d,
                 a*y.b + b*y.a - c*y.d - d*y.c,
                 a*y.c + 5*b*y.d + c*y.a + 5*d*y.b,
                 a*y.d + b*y.c + c*y.b + d*y.a)

    __rmul__ = __mul__


def scalar(n):
    return n if isinstance(n, K) else K(n)


zero, one, r, i = K(0), K(1), K(0, 1), K(0, 0, 1)


# Dense low-degree-first polynomials. The zero polynomial is ().
def poly(*xs):
    co = list(map(scalar, xs))
    while co and co[-1] == zero:
        co.pop()
    return tuple(co)


unit, x = poly(1), poly(0, 1)


def scale(p, k):
    return poly(*(a*k for a in p))


def add(p, q):
    a = list(p) + [zero]*max(0, len(q)-len(p))
    for j, b in enumerate(q):
        a[j] = a[j] + b
    return poly(*a)


def sub(p, q):
    return add(p, scale(q, -1))


def mul(*ps):
    acc = unit
    for p in ps:
        if not p:
            return ()
        res = [zero]*(len(acc)+len(p)-1)
        for j, a in enumerate(acc):
            if a != zero:
                for k, b in enumerate(p):
                    if b != zero:
                        res[j+k] = res[j+k] + a*b
        acc = poly(*res)
    return acc


def deriv(p):
    return poly(*(j*a for j, a in enumerate(p) if j))


def value(p, z):
    out = zero
    for a in reversed(p):
        out = out*z + a
    return out


def primitive(p):
    """Rescale a real polynomial by a field unit to limit coefficient growth."""
    if not p:
        return ()
    require(all(a.c == a.d == 0 for a in p), 'real coefficients')
    if p[-1].b:
        p = scale(p, K(p[-1].a, -p[-1].b))
    content = 0
    for a in p:
        content = gcd(gcd(content, a.a), a.b)
    return poly(*(K(a.a//content, a.b//content) for a in p))


def rem(p, q):
    # Pseudo-remainder up to a nonzero scalar in Q(sqrt(5)).
    require(q, 'nonzero polynomial divisor')
    while p and len(p) >= len(q):
        shifted = (zero,)*(len(p)-len(q)) + q
        p = primitive(sub(scale(p, q[-1]), scale(shifted, p[-1])))
    return p


def coprime(p, q):
    while q:
        p, q = q, rem(p, q)
    return len(p) == 1


# Maps are pairs of polynomials, implicitly homogenized to their common degree.
def degree(f):
    return max(map(len, f))-1


def pull(p, a, b, n):
    """p(a/b) b^n, including terms of degree < n."""
    require(n >= len(p)-1, 'homogeneous degree')
    y, bp = (), unit
    for j in range(n, -1, -1):
        y = mul(y, a)
        if j < len(p):
            y = add(y, scale(bp, p[j]))
        if j:
            bp = mul(bp, b)
    return y


def compose(f, g):
    return tuple(pull(p, *g, degree(f)) for p in f)


def same(f, g):
    return any(f) and any(g) and mul(f[0], g[1]) == mul(f[1], g[0])


def mobius(a, b, c, d):
    require(scalar(a)*d != scalar(b)*c, 'invertible matrix')
    return poly(b, a), poly(d, c)


def commute(f, g):
    return same(compose(f, g), compose(g, f))


def image_at(f, t):  # None denotes infinity, projective output
    if t is None:
        n = degree(f)
        return tuple(p[n] if len(p) > n else zero for p in f)
    return tuple(value(p, t) for p in f)


def sends(f, t, y):
    a, b = image_at(f, t)
    return a != zero and b == zero if y is None else b != zero and a == b*y


identity = x, unit
H = (identity, mobius(-1, 0, 0, 1), mobius(0, 1, 1, 0), mobius(0, -1, 1, 0))
S = mobius(1, i, 1, -i)
T = mobius(2, r-1-i*(1+r), r-1+i*(1+r), -2)
sigma = mobius(1, -3, 1, 1)
flip = H[1]
q = poly(1, 0, 0, 0, 1), poly(0, 0, 2)
B = (None, 1, -1)
P = poly(5, 0, 22*r, 0, -165, 0, -44*r, 0, -165, 0, 22*r, 0, 5)
D = poly(747, 693*r, 638, -726*r, 55, 33*r)
E = poly(-342+297*r, 489-792*r, -340-990*r, 186+264*r, -38+165*r, 45)
J = poly(342+297*r, 489+792*r, 340-990*r, 186-264*r, 38+165*r, 45)


def polar(p):
    dp = deriv(p)
    return sub(mul(x, dp), scale(p, 12)), dp


def downstairs(d, e):
    den = mul(d, d)
    return add(den, mul(poly(-1, 1), e, e)), den


@dataclass(frozen=True)
class Data:
    form: tuple = P
    quotient: tuple = q
    cycle: tuple = S
    reverser: tuple = T
    pole: tuple = D
    plus: tuple = E
    minus: tuple = J
    second: tuple = compose(sigma, sigma)


def branch_check(v):
    a, b = v.quotient
    require(degree(v.quotient) == 4 and coprime(a, b), 'quotient degree')
    for h in H:
        require(same(compose(v.quotient, h), v.quotient), 'deck invariance')
    require(sub(a, b) == mul(poly(-1, 0, 1), poly(-1, 0, 1)) and
            add(a, b) == mul(poly(1, 0, 1), poly(1, 0, 1)) and
            b == poly(0, 0, 2), 'quotient branch fibers')
    require(sub(mul(deriv(a), b), mul(a, deriv(b))) == poly(0, -4, 0, 0, 0, 4),
            'quotient ramification')


def symmetry_check(v, F):
    s, t = v.cycle, v.reverser
    require(len(v.form) == 13 and coprime(v.form, deriv(v.form)), 'squarefree form')
    require(degree(F) == 11 and coprime(*F), 'polar degree')
    require(sub(F[0], mul(x, F[1])) == scale(v.form, -12), 'polar fixed points')
    require(same(compose(compose(s, s), s), identity) and not same(s, identity),
            'cycle order')
    require(same(compose(t, t), identity) and
            same(compose(t, s), compose(compose(s, s), t)), 'upstairs reversal')
    for m in H + (s, t):
        require(commute(F, m), 'polar equivariance')
    for a, b in ((0, None), (None, 0), (1, -1), (-1, 1), (i, -i), (-i, i)):
        require(sends(F, a, b), 'antipodes')
    require(v.form == mul(poly(1, 0, 8+2*r, 0, 1),
                          poly(1, 0, -8+2*r, 0, 1),
                          poly(5, 0, 2*r, 0, 5)), 'vertex factorization')


def lift_check(s):
    # Deck labels 0..3 have group operation XOR. Enumerate both twists
    # and every possible translation on the fiber of a fixed point.
    for j, h in enumerate(H):
        for k, h2 in enumerate(H):
            require(same(compose(h, h2), H[j ^ k]), 'deck multiplication')
    cases = 0
    for twist in (s, compose(s, s)):
        action = []
        for h in H:
            matches = [j for j, h2 in enumerate(H)
                       if same(compose(twist, h), compose(h2, twist))]
            require(len(matches) == 1, 'deck normalization')
            action.append(matches[0])
        for b in range(4):
            require(sum((action[j] ^ b) == j for j in range(4)) == 1,
                    'unique fixed lift')
            cases += 1
    return cases


def descent_check(v, F, R):
    require(same(compose(v.quotient, v.cycle), compose(sigma, v.quotient)),
            'rotation descent')
    require(degree(R) == 11 and coprime(*R), 'downstairs degree')
    require(same(compose(v.quotient, F), compose(R, v.quotient)), 'polar descent')
    require(commute(R, sigma), 'downstairs commutation')
    require(all(sends(R, b, b) for b in B), 'branch values fixed')
    require(all(sends(sigma, b, B[(j+1) % 3]) for j, b in enumerate(B)),
            'branch cycle')
    require(same(compose(sigma, v.second), identity), 'opposite twists')
    f, g = compose(sigma, R), compose(v.second, R)
    require(all(degree(h) == 11 and coprime(*h) for h in (f, g)), 'pair degrees')
    require(all(sends(f, b, B[(j+1) % 3]) and sends(g, b, B[(j-1) % 3])
                for j, b in enumerate(B)), 'opposite branch cycles')
    return f, g


def critical_check(v, R):
    # Independent of the rotation-orbit count in the proof.
    a, b = R
    d, e, j = v.pole, v.plus, v.minus
    require(sub(a, b) == mul(poly(-1, 1), e, e) and
            add(a, b) == mul(poly(1, 1), j, j) and b == mul(d, d),
            'three critical fibers')
    require([len(p)-1 for p in (a, b, d, e, j)] == [11, 10, 5, 5, 5],
            'finite and infinite fiber degrees')
    wr = sub(mul(deriv(a), b), mul(a, deriv(b)))
    w2, w3 = poly(3, 0, 1), poly(-19*r, 27, 19*r, -3)
    w = mul(w2, w3)
    require(wr == scale(mul(d, e, j, w), -11*r), 'critical factorization')
    require(len(wr) == 21 and len(w) == 6, 'residual ramification degree')
    all_roots = mul(wr, poly(-1, 0, 1))
    require(coprime(all_roots, deriv(all_roots)), 'distinct simple critical points')
    # R interchanges the two quadratic roots and fixes the three cubic roots.
    require(not rem(add(a, mul(x, b)), w2) and not rem(sub(a, mul(x, b)), w3),
            'residual image separation')
    require(3+len(w)-1 > 4, 'too many critical values for Lattes')
    return w


def formula_check(v, F):
    """Recover the three Section 7 Laurent expansions after clearing powers."""
    c = poly(15, 55*r, -330, -66*r, -165, 11*r)
    star = c[::-1]
    z2 = mul(x, x)
    require(same(F, (scale(pull(c, z2, unit, 5), -1),
                     mul(x, pull(star, z2, unit, 5)))), 'polar expansion')
    # 160 u^5 p((u^2+1)/(2u)) = 5 times the degree-five homogeneous pullback.
    def expand(p):
        return scale(pull(p, poly(1, 0, 1), poly(0, 2), 5), 5)
    require(mul(c, star) == expand(v.pole), 'denominator expansion')
    a, b = mul(c, c), mul(x, star, star)
    require(sub(a, b) == mul(poly(1, -1), expand(v.plus)) and
            add(a, b) == mul(poly(1, 1), expand(v.minus)), 'fiber expansions')


def conjugacy_check(f, g):
    for h in (identity, sigma, compose(sigma, sigma)):
        for u in (h, compose(h, flip)):
            require(not same(compose(u, f), compose(g, u)), 'conjugacy exclusion')


def verify(v):
    require(r*r == K(5) and i*i == K(-1) and (r*i)*(r*i) == K(-5),
            'coefficient ring')
    branch_check(v)
    F, R = polar(v.form), downstairs(v.pole, v.plus)
    symmetry_check(v, F)
    cases = lift_check(v.cycle)
    f, g = descent_check(v, F, R)
    w = critical_check(v, R)
    formula_check(v, F)
    a, b = image_at(R, 0)
    require(b != zero and 6889*a == 2508*r*b, 'value at zero')
    conjugacy_check(f, g)
    require(all(degree(f) % k for k in range(2, isqrt(degree(f))+1)), 'prime degree')
    return cases, len(w)-1, f


def expect_failure(name, expected, check):
    try:
        check()
    except Failure as exc:
        if str(exc) != expected:
            raise
        print('REJECT', name, '->', expected)
        return
    raise RuntimeError('negative control accepted: ' + name)


def main():
    v = Data()
    cases, residual, f = verify(v)
    print('PASS  exact ring Z[sqrt(5),i], degree-4 quotient, three branch fibers')
    print('PASS  degree-11 polar, deck symmetries, order-three cycle and reversal')
    print('PASS  unique fixed lift in all', cases, 'nontrivial twist/translation cases')
    print('PASS  descent identities, commuting maps and opposite branch cycles')
    print('PASS  critical fibers: 3 with 5 simple critical points each,',
          residual, 'with 1 each')
    print('PASS  R(0) = 2508 sqrt(5)/6889, all 6 branch permutations excluded')
    print('PASS  8 critical values > 4, prime degree 11')
    changes = [
        ('asymmetric quotient', 'deck invariance',
         replace(v, quotient=(add(q[0], x), q[1]))),
        ('altered polar form', 'polar equivariance', replace(v, form=add(P, unit))),
        ('identity reverser', 'upstairs reversal', replace(v, reverser=identity)),
        ('perturbed denominator', 'polar descent', replace(v, pole=add(D, unit))),
        ('equal twists', 'opposite twists', replace(v, second=sigma)),
        ('wrong fiber square', 'three critical fibers', replace(v, minus=add(J, x))),
    ]
    for name, expected, bad in changes:
        expect_failure(name, expected, lambda: verify(bad))
    expect_failure('untwisted deck action', 'unique fixed lift',
                   lambda: lift_check(identity))
    conjugate = compose(flip, compose(f, flip))
    expect_failure('actual conjugate', 'conjugacy exclusion',
                   lambda: conjugacy_check(f, conjugate))
    print('PASS  all', len(changes)+2, 'negative controls rejected at intended checks')


if __name__ == '__main__':
    main()
