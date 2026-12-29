"""PC-7653. Exact auxiliary checks, without external inputs.

Run with OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
The geometric and integrability arguments are in proof.md.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import prod, isqrt


def check(condition, label):
    if not condition:
        raise AssertionError(label)


I = range(5)
S = (1, 2, 3, 4, 5)
L = [t*t for t in S]
H = [Q(1, prod(v-u for u in L if u != v)) for v in L]
W = [a*b for a, b in zip(S, H)]


def mul(x, y):
    return [a*b for a, b in zip(x, y)]


def div(x, y):
    return [Q(a, b) for a, b in zip(x, y)]


def inv(x):
    return [1/Q(a) for a in x]


def same(x, y):
    return any(x) and any(y) and all(a*y[0] == b*x[0] for a, b in zip(x, y)) and bool(x[0])


def moment(x, j):
    return sum(a*b**j*c for a, b, c in zip(W, L, x))


def center(x, k):
    v = moment(x, k)
    if v == 0:
        check(moment(x, k+1) != 0, 'pencil undefined')
        return None  # infinity
    return moment(x, k+1)/v


def factor(a):
    return [v-a for v in L] if a is not None else [1]*5


def swap(x, a, b):
    return div(factor(b), mul(x, factor(a)))


def step(x, k):
    return swap(x, center(x, k), center(inv(x), k))


def det(m):
    if not m:
        return 1
    return sum((-1)**j * v * det([r[:j]+r[j+1:] for r in m[1:]])
               for j, v in enumerate(m[0]))


def polar(rows):
    v = [(-1)**i * det([r[:i]+r[i+1:] for r in rows]) for i in I]
    check(all(v), 'nonzero cofactor coordinates')
    return v


def geometry(offsets=(0, 1, 2, 4), second=1, flip=False):
    # The independent construction takes two sets of four actual 5D cofactors.
    x = [1, 2, 4, 5, 7]
    v = [[t**j * (x[i] if j % 2 else 1) for i, t in enumerate(S)] for j in range(10)]
    for j in range(5):
        check(det(v[j:j+5]) != 0, 'consecutive vertices')
    for a in combinations(v[:6], 5):
        check(det(list(a)) != 0, 'projective frame')
    for k in range(2):
        v = [polar([v[j+r] for r in offsets]) for j in range(len(v)-4)]
        scale = inv(S) if k else S
        actual = mul(div(v[1], v[0]), scale)
        old = x
        x = step(old, second if k else 0)
        if flip:
            x = inv(x)
        check(same(x, actual), 'cofactor mismatch')
        check(same(step(x, k), old), 'involution')
        check(center(x, k) == center(old, k), 'first pencil')
        check(center(inv(x), k) == center(inv(old), k), 'second pencil')


def base_point(k):
    # W_i L_i^k x_i = (2,3,5,-191/9,101/9).
    u = [2, 3, 5]
    p = -sum(u)
    q = -sum(mul(u, L))
    t = Q(q-p*L[4], L[3]-L[4])
    return div(u+[t, p-t], mul(W, [i**k for i in L]))


def centers(power=1):
    x0, x1 = base_point(0), base_point(1)
    check(same(div(x0, [v**power for v in L]), x1), 'wrong center transport')
    images = []
    for k, x in enumerate([x0, x1]):
        y = inv(x)
        check(all(x) and moment(x, k) == moment(x, k+1) == 0, 'center equations')
        check(moment(x, 2-2*k) and all(moment(y, j) for j in range(3)), 'other moments')
        # A point above the base plane of the active pencil.
        b = center(y, k)
        check(b not in L, 'active factor')
        u = swap(x, Q(7), b)
        check(center(u, k) == 7 and center(inv(u), k) == b, 'exceptional image')
        check(same(step(u, k), x), 'exceptional inverse')
        # The other involution is regular at the plane and maps it to Z_X.
        b = center(y, 1-k)
        check(b and b not in L, 'inactive factor')
        z = step(x, 1-k)
        check(moment(z, 1) == 0 and moment(z, 0)*moment(z, 2) != 0, 'Z moments')
        check(all(moment(inv(z), j) for j in range(3)), 'Z reciprocal moments')
        for j in (0, 1):
            check(center(inv(z), j) == b, 'Z pencil equality')
            check(center(z, j) == (None if j == 1 else 0), 'Z special values')
        check(same(step(z, 1-k), x), 'Z return')
        images.append(z)
    check(same(*images), 'common intermediate center')


def quadratic(x, sign=-1):
    return moment(x, 0)*moment(x, 2) + sign*moment(x, 1)**2


def invariant_test(sign=-1):
    def value(x):
        y = inv(x)
        return quadratic(x, sign)*quadratic(y, sign)/(moment(x, 1)*moment(y, 1))

    x = [1, 2, 4, 5, 7]
    check(value(x) == value(step(x, 0)) == value(step(x, 1)), 'integral mismatch')
    check(value(x) == Q(-1751, 110115891900) and value([1]*5) == Q(1, 15920100),
          'integral witnesses')
    z = step(base_point(0), 1)
    v = inv(z)
    check(not moment(z, 1) and not quadratic(v) and moment(v, 1)*quadratic(z),
          'common zero')
    # Gradients of M_1(X) and Q(1/X) on the affine cone.
    a = mul(W, L)
    b = [-W[i]*v[i]**2*(moment(v, 2)+L[i]**2*moment(v, 0)-2*L[i]*moment(v, 1))
         for i in I]
    check(any(a[i]*b[j] != a[j]*b[i] for i, j in combinations(I, 2)), 'transversality')
    # Equality patterns of five coefficients of a possible linear factor.
    # Permuting its coefficient labels does not affect a pattern.
    def patterns(seq):
        if len(seq) == 5:
            yield seq
        else:
            for label in range(max(seq)+2):
                yield from patterns(seq+[label])
    partitions = list(patterns([0]))
    check(len(partitions) == 52, 'partition count')
    for labels in partitions:
        check(any(len(set(triple)) != 2 for triple in combinations(labels, 3)),
              'possible cubic factor')


def boundary():
    for k in (0, 1):
        for size in (2, 3):
            for subset in combinations(I, size):
                x = [(i+3)**3 if i in subset else 0 for i in I]
                y = [(i+7)**2 if i not in subset else 0 for i in I]
                a, b = center(x, k), center(y, k)
                check(a not in L and b not in L and a != b, 'boundary factors')
                u = div(mul(y, factor(b)), factor(a))
                v = div(mul(x, factor(a)), factor(b))
                check(center(u, k) == a and center(v, k) == b, 'boundary pencils')
                check(div(mul(v, factor(b)), factor(a)) == x, 'boundary inverse X')
                check(div(mul(u, factor(a)), factor(b)) == y, 'boundary inverse Y')
        for i in I:
            # Parameterize a point of a = L_i and invert its singleton image.
            x = [Q(3*j+2) for j in I]
            j = (i+1) % 5
            c = [W[h]*L[h]**k*(L[h]-L[i]) for h in I]
            x[j] = -sum(c[h]*x[h] for h in I if h != j)/c[j]
            check(all(x) and center(x, k) == L[i], 'singleton source')
            b = center(inv(x), k)
            check(b not in L, 'singleton factor')
            v = div(mul(x, factor(L[i])), factor(b))
            check(center(v, k) == b, 'recover singleton pencil')
            recovered = [v[h]*(L[h]-b)/(L[h]-L[i]) if h != i else 0 for h in I]
            d = [W[h]*L[h]**k*(L[h]-b) for h in I]
            recovered[i] = -d[i]/sum(d[h]/recovered[h] for h in I if h != i)
            check(x == recovered, 'recover singleton point')

# A separate implementation on the 30 boundary primes and six exceptional
# primes. Use indices 1..30 for nonempty proper masks and 31..36 for
# E_0X, E_0Y, E_1X, E_1Y, Z_X, Z_Y. Index 0 is unused.
def add(*vectors):
    return [sum(t) for t in zip(*vectors)]


def scale(a, v):
    return [a*t for t in v]


def divisor_test(singleton=-1, delayed=True):
    inds = range(37)
    unit = [[int(i == j) for j in inds] for i in inds]
    singles = [1 << i for i in I]
    small = singles+[31-i for i in singles]
    C = add(*(unit[i] for i in small))
    Hx = [add(*(unit[j] for j in range(1, 31) if not j & b)) for b in singles]
    Hy = [add(*(unit[j] for j in range(1, 31) if j & b)) for b in singles]
    total = add(Hx[0], Hy[0])
    E = [add(unit[i], unit[i+1]) for i in (31, 33, 35)]

    def zero_mod_characters(v):
        # The singleton coefficients determine the character, whose
        # coefficients on all masks are subset sums.
        return (not any(v[31:]) and sum(v[b] for b in singles) == 0 and
                all(v[i] == sum(v[b] for b in singles if b & i) for i in range(31)))

    def pull(v, k):
        return add(*(scale(a, table[k][i]) for i, a in enumerate(v)))

    table = []
    for k in (0, 1):
        t = unit[:]
        table.append(t)
        for j in range(1, 31):
            if j in small:
                side = int(j not in singles)
                t[j] = add((Hx, Hy)[side][0], scale(singleton, unit[j]),
                           scale(-1, unit[31+2*k+side]))
            else:
                t[j] = unit[31-j]
        for side in (0, 1):
            h = (Hx, Hy)[side][0]
            i = 31+2*k+side
            t[i] = add(pull(h, k), scale(-1, h), unit[i])
            i = 31+2*(1-k)+side
            if delayed:
                t[i], t[35+side] = unit[35+side], unit[i]
        for h in Hx+Hy:
            relation = add(h, scale(-1, (Hx if h in Hx else Hy)[0]))
            check(zero_mod_characters(pull(relation, k)), 'character relation')
        for v in unit[1:]:
            check(zero_mod_characters(add(pull(pull(v, k), k), scale(-1, v))),
                  'divisor involution')
        delta = add(scale(5, total), scale(-2, C), scale(-5, E[k]))
        for v in (total, C, E[k]):
            check(zero_mod_characters(add(pull(v, k), scale(-1, v), scale(-1, delta))),
                  'divisor reflection')

    def degree(v):
        return sum(v[31-b] for b in singles)

    def iterated(v, n):
        for j in reversed(range(n)):
            v = pull(v, j % 2)
        return degree(v)
    pairs = [(iterated(Hx[0], n), iterated(Hy[0], n)) for n in range(15)]
    sums = [a+b for a, b in pairs]
    check(sums[:5] == [5, 20, 80, 320, 1205], 'first cancellation')
    check(all(sums[j+4]-4*sums[j+3]+4*sums[j+1]-sums[j] == 0 for j in range(11)),
          'scalar recurrence')
    return pairs


def recurrence(coefficient=4):
    def advance(v):
        a, b, c, d = v
        return (coefficient*a-5*b, d, b+3*a-5*b, c)
    # State (degree L, active E, other E, Z). Verify the annihilator on a basis.
    for i in range(4):
        seq = [tuple(int(i == j) for j in range(4))]
        for _ in range(4):
            seq.append(advance(seq[-1]))
        check(not any(add(seq[4], scale(-4, seq[3]), scale(4, seq[1]), scale(-1, seq[0]))),
              'matrix polynomial')
    # Multiplication in Z[sqrt(3)].
    def times(x, y):
        a, b = x
        c, d = y
        return a*c+3*b*d, a*d+b*c
    check(times((2, 1), (2, -1)) == (1, 0), 'inverse root')
    check(times((2, 1), (2, 1)) == (7, 4), 'squared root')

# An independent line test, with low coefficient first in F_p[t].
P = 1000003


def trim(f):
    while f and not f[-1]:
        f.pop()
    return f


def product(fs):
    r = [1]
    for f in fs:
        h = [0]*(len(r)+len(f)-1)
        for i, a in enumerate(r):
            for j, b in enumerate(f):
                h[i+j] += a*b
        r = [v % P for v in h]
    return r


def lin(pairs):
    g = [0]*max(len(f) for c, f in pairs)
    for c, f in pairs:
        for i, v in enumerate(f):
            g[i] += c*v
    return trim([v % P for v in g])


def divide(f, g):
    h = f[:]
    q = [0]*(len(f)+1-len(g))
    a = pow(g[-1], -1, P)
    while len(h) >= len(g):
        i = len(h)-len(g)
        q[i] = b = h[-1]*a % P
        for j, v in enumerate(g):
            h[i+j] = (h[i+j]-b*v) % P
        trim(h)
    return q, h


def reduce_tuple(fs):
    check(all(fs), 'zero polynomial coordinate')
    g = fs[0]
    for f in fs[1:]:
        while f:
            g, f = f, divide(g, f)[1]
        if len(g) == 1:
            break
    parts = [divide(f, g) for f in fs]
    check(not any(r for q, r in parts), 'inexact polynomial quotient')
    return [q for q, r in parts]


def polynomial_step(x, y, k):
    c = [v.numerator*pow(v.denominator, -1, P)*L[i]**k % P for i, v in enumerate(W)]

    def pencil(z):
        return [lin([(c[j]*(L[i]-L[j]), z[j]) for j in I if j != i]) for i in I]

    def side(z, a, b):
        raw = [product([z[i], b[i]]+a[:i]+a[i+1:]) for i in I]
        return reduce_tuple(raw)

    a, b = pencil(x), pencil(y)
    return side(y, a, b), side(x, b, a)


def line_test(pairs):
    check(all(P % i for i in range(2, isqrt(P)+1)), 'field modulus')
    x = [[1, 11], [3, 19], [7, 5], [13, 29], [31, 2]]
    y = [product(x[:i]+x[i+1:]) for i in I]
    for n in range(6):
        dx, dy = max(map(len, x))-1, max(map(len, y))-1
        check((dx, dy) == pairs[n], 'line degrees')
        print('  step %d   X=%d   Y=%d   sum=%d' % (n, dx, dy, dx+dy))
        if n < 5:
            x, y = polynomial_step(x, y, n % 2)


def reject(label, test, reason):
    try:
        test()
    except AssertionError as e:
        if str(e) != reason:
            raise
        print('  REJECTED  '+label+' ('+reason+')')
        return
    raise AssertionError('mutation survived: '+label)


def main():
    print('PC-7653 | d=4 | I=J=(1,1,2)')
    check([sum(mul(H, [v**j for v in L])) for j in range(5)] == [0, 0, 0, 0, 1],
          'interpolation weights')
    geometry()
    print('PASS  interpolation, frame, two cofactor steps, both involutions')
    centers()
    print('PASS  base planes, exceptional directions, common center and returns')
    invariant_test()
    print('PASS  first integral, transverse common zero, 52 cubic factor patterns')
    boundary()
    print('PASS  40 complementary boundary cases and 10 singleton recoveries')
    pairs = divisor_test()
    recurrence()
    print('PASS  36 prime symbols, character relations, reflections, matrix identity')
    print('PASS  (2+sqrt(3))^2 = 7+4*sqrt(3)')
    print('Independent polynomial line over F_1000003')
    line_test(pairs)
    print('PASS  reduced line degrees agree with divisor calculation')
    print('Deliberate negative controls')
    reject('last offset 4 to 3', lambda: geometry((0, 1, 2, 3)), 'cofactor mismatch')
    reject('second weight unchanged', lambda: geometry(second=0), 'cofactor mismatch')
    reject('reverse output ratio', lambda: geometry(flip=True), 'cofactor mismatch')
    reject('center scaling squared', lambda: centers(2), 'wrong center transport')
    reject('omit singleton subtraction', lambda: divisor_test(0), 'character relation')
    reject('omit intermediate exchange', lambda: divisor_test(delayed=False),
           'first cancellation')
    reject('replace 4 by 3', lambda: recurrence(3), 'matrix polynomial')
    reject('reverse quadratic sign', lambda: invariant_test(1), 'integral mismatch')
    print('PASS  all exact checks and 8 negative controls')


if __name__ == '__main__':
    main()
