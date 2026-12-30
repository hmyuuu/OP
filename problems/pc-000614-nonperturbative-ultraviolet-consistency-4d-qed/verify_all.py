"""Exact finite checks for PC-614. No external inputs, network or subprocesses."""
from fractions import Fraction as F
from itertools import product, combinations
from collections import Counter
from math import prod


class Mismatch(Exception):
    pass


def check(ok, detail):
    if not ok:
        raise Mismatch(detail)


def zeros(n, m=None):
    return [[0] * (n if m is None else m) for _ in range(n)]


def eye(n):
    a = zeros(n)
    for j in range(n):
        a[j][j] = 1
    return a


def transpose(a):
    return list(map(list, zip(*a)))


def add(a, b, sign=1):
    return [[x + sign*y for x, y in zip(s, t)] for s, t in zip(a, b)]


def mul(a, b):
    c = zeros(len(a), len(b[0]))
    nz = [[(j, x) for j, x in enumerate(row) if x] for row in b]
    for i, row in enumerate(a):
        for k, x in enumerate(row):
            if x:
                for j, y in nz[k]:
                    c[i][j] += x*y
    return c


def det(a):
    """Bareiss elimination on integers, checking every nontrivial division."""
    b = [row[:] for row in a]
    n, prev, sign = len(b), 1, 1
    for i in range(n-1):
        if not b[i][i]:
            pivot = next((j for j in range(i+1, n) if b[j][i]), None)
            if pivot is None:
                return 0
            b[pivot], b[i] = b[i], b[pivot]
            sign = -sign
        p = b[i][i]
        for j in range(i+1, n):
            x = b[j][i]
            for k in range(i+1, n):
                y = b[j][k]*p - x*b[i][k]
                if y:
                    y, r = divmod(y, prev)
                    if r:
                        raise ArithmeticError("nonintegral Bareiss step")
                b[j][k] = y
        prev = p
    return sign*b[-1][-1]


def inverse(a):
    n = len(a)
    rows = [list(map(F, r+s)) for r, s in zip(a, eye(n))]
    for i in range(n):
        if not rows[i][i]:
            j = next((j for j in range(i+1, n) if rows[j][i]), None)
            if j is None:
                raise ArithmeticError("singular matrix")
            rows[i], rows[j] = rows[j], rows[i]
        p = rows[i][i]
        rows[i] = [x/p for x in rows[i]]
        for j in range(n):
            if i != j and rows[j][i]:
                c = rows[j][i]
                rows[j] = [x-c*y for x, y in zip(rows[j], rows[i])]
    return [r[n:] for r in rows]


def detq(a):
    from math import lcm
    factors = [lcm(*(x.denominator for x in row)) for row in a]
    return F(det([[int(x*d) for x in row] for row, d in zip(a, factors)]),
             prod(factors))


def points(shape):
    return list(product(*(range(n) for n in shape)))


def step(x, j, shape):
    return x[:j] + ((x[j]+1) % shape[j],) + x[j+1:]


def parity(i):
    return 1-2*(i % 2)


def real_block(a, i, j, re, im):
    # Add a complex entry and its negative adjoint in the opposite block.
    for r, s, w in ((0, 0, re), (0, 1, -im), (1, 0, im), (1, 1, re)):
        a[2*i+r][2*j+s] += w
        a[2*j+s][2*i+r] -= w


def cheb(n, x):
    a, b = F(1), x
    for _ in range(n):
        a, b = b, 2*x*b-a
    return a


def lines(bad_seam=False):
    count = 0
    for n, t, uv in product((4, 6, 8, 10, 12), (0, 1, 3), ((5, 0), (-5, 0), (3, 4), (0, -5))):
        a = zeros(2*n)
        for j in range(2*n):
            a[j][j] = 5*t
        for j in range(n):
            u, v = (5, 0) if j != n-1 else uv
            sign = -1 if j == n-1 and not bad_seam else 1
            real_block(a, j, (j+1) % n, sign*u, sign*v)
        predicted = 2*5**n*(cheb(n//2, 1+F(t*t, 2))+F(uv[0], 5))
        check(det(a) == predicted**2, "line twist polynomial")
        count += 1
    return count


def graph(wrong_sign=False, wrong_reflection=False):
    # An 8 by 4 torus with complex tangential links and nontrivial
    # interior normal links. All matrix elements use twice the Dirac matrix.
    shape = (8, 4)
    xs = points(shape)
    ids = {x: i for i, x in enumerate(xs)}
    a = zeros(2*len(xs))
    for i in range(len(a)):
        a[i][i] = 3
    roots = [(1, 0), (0, 1), (-1, 0), (0, -1)]

    def link(t, y, j):
        if not j and t in (3, 7):
            return 0
        return (t*t+3*t*y+2*y+1+j*t) % 4

    for t, y in xs:
        for j in range(2):
            x = t, y
            sign = parity(sum(x[:j]) + int(x[j] == shape[j]-1))
            u, v = roots[link(t, y, j)]
            real_block(a, ids[x], ids[step(x, j, shape)], sign*u, sign*v)
    order = [2*ids[t, y]+r for t in (0, 1, 2, 3, 7, 6, 5, 4)
             for y in range(4) for r in range(2)]
    ordered = [[a[i][j] for j in order] for i in order]
    n = len(a)//2
    p = [row[:n] for row in ordered[:n]]
    q = transpose([row[n:] for row in ordered[n:]])
    rebuilt = zeros(n)
    for i in range(n):
        rebuilt[i][i] = 3
    for t, y in points((4, 4)):
        for j in range(2):
            if j == 0 and t == 3:
                continue
            x = t, y
            phase = link(7-t, y, 1) if j else link(6-t, y, 0) * (1 if wrong_reflection else -1)
            u, v = roots[phase % 4]
            s = parity(sum(x[:j]) + int(j == 1 and y == 3))
            real_block(rebuilt, ids[x], ids[step(x, j, shape)], s*u, s*v)
    check(q == rebuilt, "reflection reverses normal links")
    bd = list(range(8)) + list(range(n-8, n))
    cross = zeros(n)
    for i in bd:
        cross[i][i] = 1
    check([r[n:] for r in ordered[:n]] == cross, "antiperiodic crossing signs")

    def compressed(mat):
        g = inverse(mat)
        return [[g[i][j] for j in bd] for i in bd]

    def blocks(u, v):
        return [s+t for s, t in zip(u, cross)] + [
            [-x for x in s]+t for s, t in zip(cross, transpose(v))]

    x, y = compressed(p), compressed(q)
    check(ordered == blocks(p, q), "half assembly")
    z = det(a)
    product_det = detq(add(eye(len(bd)), mul(transpose(y), x), -1 if wrong_sign else 1))
    check(z == det(p)*det(q)*product_det, "Schur graph determinant")
    aa, bb = det(blocks(p, p)), det(blocks(q, q))
    check(0 < z*z < aa*bb, "strict reflection gain")
    # For the realified graph, 1 - det(I-B^t B) <= tr(B^t B).
    # Exact normalization and graph-complement identity.
    i = eye(len(bd))
    xx = add(i, mul(transpose(x), x))
    yy = add(i, mul(y, transpose(y)))
    d = add(x, y, -1)
    complement = add(xx, mul(mul(transpose(d), inverse(yy)), d), -1)
    check(detq(complement)/detq(xx) == F(z*z, aa*bb), "principal-angle identity")
    return len(a)


def constants(b=F(1, 200000), skip_depth=False):
    r = F(1, 6)
    tail = (1+r)/(1-r)**2-1
    if skip_depth:
        tail -= 3*r
    check(1-tail == F(8, 25), "geometric mismatch loss")
    check(3 < F(7, 4)**2 and F(7, 4)+1+F(1, 4) <= 4, "Schur upper norm")
    inv = (1-tail)/16
    gain = F(1, 4)*inv**2/(2*(1+r)**2)
    check(gain > 4*b, "strict reflection margin")
    # Count mesh points by the exact inequalities on p/pi modulo one.
    for n in range(8, 514, 2):
        count = sum(n <= 3*((2*j+1) % n) <= 2*n for j in range(n))
        check(count >= 2*(n//6) and 6*count >= n, "spectator fraction")
    return gain, gain-4*b, b/216


def hopping(shape, sign_fn, broken=False):
    xs = points(shape)
    ids = {x: i for i, x in enumerate(xs)}
    a = zeros(len(xs))
    for i, x in enumerate(xs):
        for j in range(len(shape)):
            y = ids[step(x, j, shape)]
            bit = sum(x[:j])
            if broken and j == 2:
                bit -= x[1]
            w = parity(bit + int(x[j] == shape[j]-1))*sign_fn(x, j)
            a[i][y], a[y][i] = w, -w
    return a


def lift(broken=False):
    # A direct four-dimensional test of the lower-dimensional product.
    # The 4-site spectator squares are scalar on the antiperiodic mesh.
    def links(x, j):
        return parity((x[0]*x[1]+x[j]//2) if j < 2 else 0)
    small, large = (4, 4), (4, 4, 4, 4)
    d = hopping(small, links)
    e = hopping(large, links, broken)
    dsq, esq = mul(d, transpose(d)), mul(e, transpose(e))
    for i, row in enumerate(esq):
        for j, val in enumerate(row):
            want = 4*int(i == j)
            if i % 16 == j % 16:
                want += dsq[i//16][j//16]
            check(val == want, "spectator square separation")
    # Direct unsquared determinant from its checkerboard parity blocks.
    for t in (0, 1, 3):
        even = [i for i, x in enumerate(points(large)) if sum(x) % 2 == 0]
        lhs = det([[esq[i][j] + t*t*int(i == j) for j in even] for i in even])
        rhs = det([[dsq[i][j]+(t*t+4)*int(i == j) for j in range(16)]
                   for i in range(16)])**8
        check(lhs == rhs and lhs > 0, "spectator product")
    return len(esq)**2


def gauge_rank():
    # Rank witness for a 4^4 torus by elimination over a small prime field.
    # Independent rows modulo a prime are also independent over Q.
    shape = (4,)*4
    xs = points(shape)
    ix = {x: i for i, x in enumerate(xs)}
    pivots = {}

    def col(x, i):
        return 4*ix[x]+i

    def insert(row):
        while row:
            k = min(row)
            if k not in pivots:
                w = pow(row[k], -1, 101)
                pivots[k] = {j: (w*x) % 101 for j, x in row.items()}
                return
            w = row[k]
            for j, val in pivots[k].items():
                y = (row.get(j, 0)-w*val) % 101
                if y:
                    row[j] = y
                else:
                    row.pop(j, None)
    for x in xs:
        for i, j in combinations(range(4), 2):
            insert({col(x, i): 1, col(step(x, i, shape), j): 1,
                    col(step(x, j, shape), i): -1, col(x, j): -1})
    r = len(pivots)
    check(r == 3*len(xs)-3, "curl rank")
    for j in range(4):
        insert({col(tuple(t*int(a == j) for a in range(4)), j): 1 for t in range(4)})
    check(len(pivots) == r+4, "additional cycle rank")
    return r, len(pivots)


def hessian(drop_contact=False, flip_bubble=False):
    shape = (4,)*4
    xs = points(shape)
    ids = {x: i for i, x in enumerate(xs)}
    n = len(xs)
    d = hopping(shape, lambda x, j: 1)
    check(mul(d, transpose(d)) == [[8*int(i == j) for j in range(n)]
                                   for i in range(n)], "free inverse")
    t = 1
    g = add(eye(n), d, -1)  # (t+D)^-1 times 9
    den = t*t+8

    def curvature(u):
        r, s = zeros(n), zeros(n)
        norm = 0
        for i, x in enumerate(xs):
            for j in range(4):
                y = ids[step(x, j, shape)]
                a = u(x, j)
                norm += a*a
                r[i][y] = r[y][i] = d[i][y]*a
                s[i][y], s[y][i] = d[i][y]*a*a, -d[i][y]*a*a
        gr = mul(g, r)
        contact = sum(g[i][j]*s[j][i] for i in range(n) for j in range(n))
        bubble = sum(gr[i][j]*gr[j][i] for i in range(n) for j in range(n))
        return F((0 if drop_contact else den*contact)+(1 if flip_bubble else -1)*bubble,
                 den**2*norm)

    def phi(x):
        return (3*x[1]*x[3]+2*x[0]*x[2]+x[0]+4*x[3]) % 7
    check(curvature(lambda x, j: phi(step(x, j, shape))-phi(x)) == 0,
          "Ward cancellation on arbitrary gradient")
    # For k=(pi/2,0,0,0), sin p_j and cos p_j are signs times 1/sqrt(2).
    # Average the independent momentum formula (19) using scaled mass t.
    def predicted(shift):
        total = F(0)
        for p in xs:
            sn = (1, 1, -1, -1)
            dots2 = sum(sn[p[j]]*sn[(p[j]+shift*int(j == 0)) % 4] for j in range(4))
            total += F(2*(t*t+2*dots2-4), den**2)
        return F(2, den)-total/n

    for shift, pattern in enumerate(((1, 1, 1, 1), (1, 0, -1, 0), (1, -1, 1, -1))):
        ans = curvature(lambda x, j: int(j == 1)*pattern[x[0]])
        check(ans == predicted(shift), "position and momentum Hessians")
    check(predicted(1) == F(4, 27), "transverse scale")
    return predicted(1)


def sphere(indices):
    # Exact moments of normalized uniform measure on the three-sphere.
    multiplicities = Counter(indices).values()
    if any(x % 2 for x in multiplicities):
        return F(0)
    return F(prod(prod(range(1, x, 2)) for x in multiplicities),
             prod(range(4, 4+len(indices), 2)))


def angular(corners=16, bad_trace=False):
    # Signed Clifford monomials (ordered bit masks), normalized spin trace.
    def trace(word):
        mask, sign = 0, 1
        for i in word:
            sign *= parity((mask >> (i+1)).bit_count())
            mask ^= 1 << i
        return 0 if mask else sign

    directions = [tuple(int(i == a) for i in range(4)) for a in range(4)]
    directions += [tuple(int(i in pair) for i in range(4))
                   for pair in combinations(range(4), 2)]
    directions.append((1, -3, 2, 4))
    done = 0
    for k in directions:
        k2 = sum(x*x for x in k)
        for i, j in product(range(4), repeat=2):
            value = F(0)
            for a, b in product(range(4), repeat=2):
                spin = trace((a, i, b, j))
                if not spin:
                    continue
                # Coefficient of z^2 in
                # n_a (n_b+z k_b)/(1+2z n.k+z^2 k.k).
                term = -k2*sphere((a, b))
                for c in range(4):
                    term -= (1 if bad_trace else 2)*k[b]*k[c]*sphere((a, c))
                    for d in range(4):
                        term += 4*k[c]*k[d]*sphere((a, b, c, d))
                value += spin*term
            target = k2*int(i == j)-k[i]*k[j]
            check(corners*value/8 == F(2, 3)*target, "angular transverse tensor")
            done += 1
    return done


def spin_diagonalization(wrong_order=False):
    # Canonical Clifford words are increasing subsets. Left multiplication
    # by gamma_j gives a sign for the occupied smaller indices.
    shape = (4,)*4
    total = 0
    for x in points(shape):
        mask = sum((u % 2) << j for j, u in enumerate(x))
        for j in range(4):
            y = step(x, j, shape)
            next_mask = sum((u % 2) << i for i, u in enumerate(y))
            bit = ((next_mask >> (j+1)) if wrong_order
                   else (next_mask & ((1 << j)-1))).bit_count()
            check(next_mask ^ (1 << j) == mask and parity(bit) == parity(sum(x[:j])),
                  "spin to staggered hopping")
            total += 1
    return total


def mass_comparison(lost_factor=False):
    # In doubled hopping units, increasing squared mass by d^2 gives
    # det(I+d^2 G^t G) = (D_new/D_old)^2.  Test non-flat examples
    # directly, including m=0. The trace term bounds the operator term.
    dim = 16
    count = 0
    for t, jump in product((0, 3), (1, 2)):
        d = hopping((4, 4), lambda x, j: -1 if (x, j) == ((0, 1), 0) else 1)
        b = add([[t*int(i == j) for j in range(dim)] for i in range(dim)], d)
        g = inverse(b)
        c = mul(transpose(g), g)
        gram = mul(transpose(b), b)
        for i in range(dim):
            gram[i][i] += jump**2
        ratio_sq = F(det(gram), det(b)**2)
        factor = jump if lost_factor else jump**2
        predicted = detq(add(eye(dim), [[factor*u for u in row] for row in c]))
        check(ratio_sq == predicted, "squared-mass identity")
        check(ratio_sq >= 1+jump**2*sum(c[j][j] for j in range(dim)), "inverse trace bound")
        count += 1
    return count


def run():
    print("PC-614 | exact finite checks | no continuum inference by enumeration")
    print("PASS line determinants (complex twists, including mass zero):", lines())
    print("PASS reflected real matrix size, graph and complementary minors:", graph())
    gain, margin, bound = constants()
    print("PASS cut gain =", gain, "margin =", margin, "4D W coefficient =", bound)
    print("PASS high-mass slice counts: all even L from 8 to 512")
    print("PASS spectator-square entries:", lift(), "| determinant lifts: 3")
    print("PASS curl and curl-plus-cycles ranks on 4^4:", *gauge_rank())
    print("PASS exact Ward identity and 3 transverse modes; k=pi/2 Hessian:", hessian())
    print("PASS angular tensor entries:", angular(), "| pi^2 times log coefficient = 2/3")
    print("PASS spin diagonalization bonds:", spin_diagonalization(), "| inverse comparisons:", mass_comparison())
    cases = (
        ("periodic seam", lambda: lines(bad_seam=True), "line twist polynomial"),
        ("unreversed normal link", lambda: graph(wrong_reflection=True),
         "reflection reverses normal links"),
        ("wrong Schur sign", lambda: graph(wrong_sign=True), "Schur graph determinant"),
        ("missing first depth", lambda: constants(skip_depth=True), "geometric mismatch loss"),
        ("excess defect reward", lambda: constants(F(1, 100000)), "strict reflection margin"),
        ("broken staggered sign", lambda: lift(broken=True), "spectator square separation"),
        ("deleted contact term", lambda: hessian(drop_contact=True),
         "Ward cancellation on arbitrary gradient"),
        ("reversed bubble sign", lambda: hessian(flip_bubble=True),
         "Ward cancellation on arbitrary gradient"),
        ("missing corner", lambda: angular(corners=15), "angular transverse tensor"),
        ("wrong reciprocal expansion", lambda: angular(bad_trace=True), "angular transverse tensor"),
        ("reordered Clifford word", lambda: spin_diagonalization(wrong_order=True),
         "spin to staggered hopping"),
        ("unsquared mass increment", lambda: mass_comparison(lost_factor=True),
         "squared-mass identity"),
    )
    for name, mutate, reason in cases:
        try:
            mutate()
        except Mismatch as error:
            if str(error) != reason:
                raise
            print("REJECT", name, "|", reason)
        else:
            raise RuntimeError("negative control survived: " + name)
    print("PASS all checks,", len(cases), "of", len(cases), "negative controls rejected")


if __name__ == "__main__":
    run()
