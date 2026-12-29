#!/usr/bin/env python3
"""Offline I3322 checks. Run without arguments for the evidence, or with a
candidate JSON path to test a strict violation in dimension at most eleven.
The finite tests complement the written arguments in sources.md.
"""
import base64
import json
import sys
import zlib
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt


def need(ok, message):
    if not ok:
        raise ValueError(message)


def reject(label, test, reason):
    try:
        test()
    except ValueError as exc:
        need(str(exc) == reason, "unexpected failure: " + str(exc))
        print("  rejected", label, "-", reason)
    else:
        raise ValueError("accepted negative control " + label)


# Row and column 0 stand for identities. The four-by-four bilinear form
# encodes the entire Bell functional, including its marginal terms.
BELL = ((0, -1, -2, 0), (0, 1, 1, -1), (-1, 1, 1, 1), (0, -1, 1, 0))


def classical():
    scores = []
    for a, b, c, d, e, f in product(range(2), repeat=6):
        l, r = (1, a, b, c), (1, d, e, f)
        score = sum(BELL[i][j]*l[i]*r[j] for i, j in product(range(4), repeat=2))
        za, zb = a+b-1, d+e-1
        need(2*(1+score) == 2*za*zb+za-zb+(b-a)*(2*f-1)+(2*c-1)*(e-d),
             "operator expansion")
        scores.append(score)
    need(max(scores) == 0, "local bound")
    print("Local maximum = 0. All 64 assignments and the bilinear identity checked.")


# Numerators in Z[sqrt(3),i], in basis 1, sqrt(3), i, i*sqrt(3).
ZERO = (0, 0, 0, 0)
ONE = (1, 0, 0, 0)


def times(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e+3*b*f-c*g-3*d*h, a*f+b*e-c*h-d*g,
            a*g+3*b*h+c*e+3*d*f, a*h+b*g+c*f+d*e)


def bar(x):
    a, b, c, d = x
    return a, b, -c, -d


def scale(x, n):
    return tuple(n*v for v in x)


def total(terms):
    a = b = c = d = 0
    for e, f, g, h in terms:
        a += e
        b += f
        c += g
        d += h
    return a, b, c, d


def parse(m, n):
    need(type(m) is list and len(m) == n, "matrix size")
    for row in m:
        need(type(row) is list and len(row) == n, "matrix size")
        for x in row:
            need(type(x) is list and len(x) == 4 and all(type(v) is int for v in x),
                 "entry format")
    return [[tuple(x) for x in row] for row in m]


def matmul(m, n):
    return [[total(times(a, b) for a, b in zip(row, col) if a != ZERO and b != ZERO)
             for col in zip(*n)] for row in m]


def party(mats, n, den):
    need(type(mats) is list and len(mats) == 3, "settings")
    ops = [[[scale(ONE, den*int(i == j)) for j in range(n)] for i in range(n)]]
    for raw in mats:
        m = parse(raw, n)
        need(m == [[bar(x) for x in col] for col in zip(*m)], "Hermiticity")
        need(matmul(m, m) == [[scale(x, den) for x in row] for row in m], "idempotence")
        ops.append(m)
    return ops


def score_data(doc, cap):
    need(type(doc) is dict and set(doc) == {"n", "den", "psi", "A", "B"}, "fields")
    n, den = doc["n"], doc["den"]
    need(type(n) is int and 1 <= n <= cap, "dimension cap")
    need(type(den) is int and den > 0, "denominator")
    c = parse(doc["psi"], n)
    norm = total(times(bar(x), x) for row in c for x in row)
    need(norm != ZERO, "zero state")
    a, b = (party(doc[key], n, den) for key in ("A", "B"))
    terms = []
    for i, left in enumerate(a):
        ac = matmul(left, c)
        for j, right in enumerate(b):
            if BELL[i][j]:
                # (A tensor B) vec(C) = vec(A C B^T) in row-major convention.
                out = matmul(ac, list(zip(*right)))
                value = total(times(bar(x), y) for row, line in zip(c, out)
                              for x, y in zip(row, line))
                terms.append(scale(value, BELL[i][j]))
    num = total(terms)
    denom = scale(norm, den**2)
    need(num[2:] == denom[2:] == (0, 0), "non-real expectation")
    return num, denom


def positive(x):
    a, b, c, d = x
    need(c == d == 0, "non-real comparison")
    return a > 0 if a*a > 3*b*b else b > 0


def candidate(doc):
    u, v = score_data(doc, 11)
    need(positive(total([scale(u, 4), scale(v, -1)])), "score does not exceed 1/4")
    return u[:2], v[:2]


def qubit():
    ops = [[[[2, s, 0, 0], [t, 0, 0, 0]],
            [[t, 0, 0, 0], [2, -s, 0, 0]]] for s, t in [(1, -1), (1, 1), (0, 2)]]
    return dict(n=2, den=4, psi=[[list(ONE), list(ZERO)], [list(ZERO), list(ONE)]],
                A=ops, B=ops)


def twelve():
    # Falconi v2, section 7.4. Each block is a rank-one real projector.
    a = [(9, 41), (5, 21), (15, 61), (1, 4), (16, 53)]
    b = [(31, 6), (13, 3), (33, 8), (4, 1), (23, 6), (19, 9)]
    amps = (196, 300, 396, 488, 579, 668, 757, 846, 931, 1000, 998, 891)
    den = 2
    for p, q in a+b:
        den *= (p*p+q*q)//gcd(den, p*p+q*q)

    def dense(matrix):
        return [[[matrix.get((i, j), 0), 0, 0, 0] for j in range(12)] for i in range(12)]

    def blocks(pairs, sign, last=1):
        m = {}
        start = 6-len(pairs)
        if start:
            m[0, 0], m[11, 11] = den, den*last
        for k, (p, q) in enumerate(pairs):
            i = 2*k+start
            f = den//(p*p+q*q)
            m[i, i], m[i+1, i+1] = f*p*p, f*q*q
            m[i+1, i] = m[i, i+1] = sign*f*p*q
        return dense(m)

    return dict(n=12, den=den, psi=dense({(i, i): v for i, v in enumerate(amps)}),
                A=[blocks(a, -1, 0), blocks(a, 1), blocks([(1, 1)]*6, 1)],
                B=[blocks(b, -1), blocks(b, 1), blocks([(1, 1)]*5, 1)])


# A tangent polygon enclosing sqrt(1-u^2). Work in units of 1/D.
D = 10**14
LIMIT = 1250876*D//10**6
CHAIN = 12499*D//10000


def vertices(n):
    return [((2*i+1)*n, n*n-i*(i+1), n*n+i*(i+1)) for i in range(-n, n)]


def rounded(points):
    return [(x*D//z, (y*D+z-1)//z) for x, y, z in points]


def transfer(xs, ys, costs, bound):
    """Find new trial weights by maximizing a set of lines in sorted order.
    The certificate test below uses every pair independently of this search.
    """
    need(min(costs) > 0, "nonpositive pivot")
    g = [-(-y*y//(4*f)) for y, f in zip(ys, costs)]
    lines = []
    for v, h in zip(xs, g):
        while len(lines) >= 2:
            a, b = lines[-2]
            c, d = lines[-1]
            if (b-d)*(v-c) < (d-h)*(c-a):
                break
            lines.pop()
        lines.append((v, h))
    new, k = [], 0
    for u in xs:
        t = u-D//2
        while k+1 < len(lines):
            v, h = lines[k]
            w, r = lines[k+1]
            if t*(w-v) < D*(h-r):
                break
            k += 1
        v, h = lines[k]
        new.append(bound-4-h+(-u*(D//2)-t*v)//D)
    return new, g


def product_test(points, f, g):
    need(len(points) == len(f) == len(g) and min(f) > 0 and min(g) >= 0, "weights")
    for (_, y, z), a, b in zip(points, f, g):
        need(4*a*b*z*z >= (D*y)**2, "weight product")


def cells(left, right, f, g, bound):
    """Check w(x/z,v/r)+f_i/D+g_j/D <= bound/D by cross multiplication."""
    need(len(left) == len(f) and len(right) == len(g), "table shape")
    for (x, _, z), a in zip(left, f):
        k = 2*(bound-a)*z-D*x
        h = D*(2*x-z)
        if any(k*r < h*v+2*z*b*r for (v, _, r), b in zip(right, g)):
            raise ValueError("cell bound")


def universal():
    need(F(LIMIT-D, D) == F(62719, 250000) == F("0.250876"), "upper endpoint")
    pts = vertices(1024)
    xs, ys = zip(*rounded(pts))
    f = [2*D]*len(pts)
    for i in range(1, 401):
        trial, g = transfer(xs, ys, f, LIMIT)
        if trial == f:
            break
        f = trial
    product_test(pts, f, g)
    cells(pts, pts, f, g, LIMIT)
    print("Universal upper bound =", F(LIMIT-D, D), "= 0.250876.", len(pts), "products and",
          len(pts)**2, "exact cells checked.")
    reject("erased vertex weight", lambda: product_test(pts, f, [0]+g[1:]), "weight product")
    reject("same table at 1/4", lambda: cells(pts, pts, f, g, 5*D//4), "cell bound")


def chains():
    need(F(CHAIN-D, D) == F("0.2499"), "open chain endpoint")
    # Start at the right end. Each transfer adds a vertex to its left.
    pts = vertices(128)
    xs, ys = zip(*rounded(pts))
    ends = [(-1, 0, 1), (0, 1, 1), (1, 0, 1)]
    e = [0, D//2, 0]
    cells(ends, ends, e, e, CHAIN)
    f = [min(CHAIN-4-a-((2*u-D)*v+u)//2 for (v, _, _), a in zip(ends, e)) for u in xs]
    cells(pts, ends, f, e, CHAIN)
    for size in range(2, 12):
        nxt, g = transfer(xs, ys, f, CHAIN)
        product_test(pts, f, g)
        cells(ends, pts, e, g, CHAIN)
        if size < 11:
            cells(pts, pts, nxt, g, CHAIN)
            f = nxt
    print("Open chains, lengths 1 through 11, upper bound = 0.2499.")


# Independent arithmetic replay of the finite conditions in Falconi v2
# (arXiv:2612.40716), Theorem 15 and Lemma 25. The tail of this file
# contains numerical data only. See sources.md for provenance and scope.
U = 1 << 64
RT = isqrt(3*U*U)
LO, HI, EPS = 217*U//256, 233*U//256, 73*U//512


def nonnegative(q, left, right):
    """Certify a quadratic from its endpoint and midpoint values."""
    c, mid, end = q(left), q((left+right)/2), q(right)
    a = 2*(c+end-2*mid)
    b = end-c-a
    need(min(c, end) >= 0 and (not 0 < -b < 2*a or 4*a*c >= b*b),
         "quadratic minimum")


def spectral_checks(data):
    # Bound sqrt(3) between consecutive dyadics. The intermediate
    # comparisons of section 9.1 all have slack.
    root, top = F(RT, U), F(RT+1, U)
    a, x, y, mu = map(F, ("0.518", "0.7925", "0.8582", "0.0489"))
    need(F(1, 2) < a < F(17, 32) < x < y < root/2, "order")
    need(2*x-y >= a and (2*x-y-a)**2 <= 2*mu <= (y-a)**2, "mu")
    for r in (root, top):
        def hp(t):
            return F(5, 8)+r/4-t*(t+1)/2

        def hm(t):
            return F(5, 8)-r/4-t*(t-1)/2

        t0, t1 = hm(a)+mu, hm(x)+(y-x)**2/2
        l0 = lambda t: F(5, 8)-a*a/2+(a-F(1, 2))*t
        l1 = lambda t: F(5, 4)-t0-t*a-(t-a)/2
        l2 = lambda t: F(5, 4)-t1-t*x-(t-x)/2
        need(t1 < t0 <= F(5, 8) and hp(y) <= l0(y) and l1(x) <= min(l0(x), l2(x)),
             "label constants")
        need(min(l(t) for l in (l0, l1, l2) for t in (a, y)) > 0 and
             min(hp(F(1)), hm(F(1))) > 0, "positive affine functions")
        # Each product is concave in r (opposite slopes or a constant).
        for lo, hi, first, second, functions in (
                (a, x, t0, t1, (l0, l1)), (x, y, t1, hm(y), (l1, l2))):
            for func in functions:
                nonnegative(lambda t: func(t)*(first+(t-lo)*(second-first)/(hi-lo))
                            -(1-t*t)/4, lo, hi)

    # Section 9.2. Check both piecewise linear weights by common refinement.
    labels = [(F(1), F(0)), (F(-1), F(0)), (F(0), F(1, 2))]
    need(len(data) == 2, "missing label band")
    for row, (left, right) in zip(data, [(F(0), F(".849")), (F(".909"), F(1))]):
        lines = []
        for sign, key in [(-1, "minus"), (1, "plus")]:
            pts = [(F(z), F(w)) for z, w in row[key]]
            need((pts[0][0], pts[-1][0]) == (left, right), "label coverage")
            need(all(w > 0 for z, w in pts), "label sign")
            labels.extend((sign*z, w) for z, w in pts)
            lines.append([])
            for (p, v), (q, w) in zip(pts, pts[1:]):
                need(p < q, "label order")
                lines[-1].append((p, q, v, (w-v)/(q-p)))
        for (p, q, v, m), (h, k, w, n) in product(*lines):
            if max(p, h) < min(q, k):
                nonnegative(lambda t: (v+(t-p)*m)*(w+(t-h)*n)-(1-t*t)/4,
                            max(p, h), min(q, k))
    slack = [(F(5, 4)-w-z/2, F(1, 2)-z) for z, w in labels]
    need(all(a > abs(b) for a, b in slack), "positive slack")
    for (a, b), (c, d) in product(slack, repeat=2):
        nonnegative(lambda t: (a+b*t)*(c-d*t)-(1-t*t)/4, F(0), F(1))

    # Lemma 22 and the special pair product in section 10.5.
    need(F(5, 8) < F(LO, U) < F(".849") < root/2 < top/2 < F(".909") < F(HI, U),
         "central interval")
    z = F(HI, U)
    need(min(F(5, 8)+root/4-z*(z+1)/2, F(5, 8)-top/4-z*(z-1)/2) > F(EPS, U),
         "central weights")
    # Direct interval test of the two factors in the epsilon inequality.
    for j in range(128):
        p, q = LO+j*((HI-LO)//128), LO+(j+1)*((HI-LO)//128)
        s = isqrt(U*U-q*q)
        need((F(s, U)+F(1, 2))**2*(1-1/(F(p, U)+root/2)**2) >= F(4*EPS, U),
             "central epsilon")
    t = 1-root/2
    need((F(LO, U)-t)**2/2*(F(5, 4)-t*t) > F(3, 64), "central product")


def segment(interval, vec, eps):
    """Two endpoints (parameter, positive weight, negative weight).
    Check all three Bernstein coefficients against the chord bound."""
    p, q = interval
    seg = [(p, vec[0], vec[2]), (q, vec[1], vec[3])]
    for z, f, g in seg:
        need(min(f, g) > eps, "affine weights")
        for w, h, k in seg:
            s = isqrt(U*U-z*z)+isqrt(U*U-w*w)
            need(2*((f-eps)*(k-eps)+(h-eps)*(g-eps)) >= U*U-z*w-2*eps*s+4*eps**2,
                 "affine product")
    return seg


def clipped(seg, b):
    (l, f, g), (r, h, k) = seg
    if b >= r:
        return seg
    need(l <= b, "empty clip")
    # Round the interpolated weights up, which lowers the available slack.
    return [seg[0], (b, f-((f-h)*(b-l)//(r-l)), g-((g-k)*(b-l)//(r-l)))]


def block_bounds(b, active, passive, singles, cs, cp):
    """Section 10.5. All lower bounds are rounded towards minus infinity."""
    need(b % 2 == 0, "inexact half label")
    dist = max(LO-b, b-HI, 0)
    base = 5*U*U//8
    # Keep the two central bounds separate for Lemma 24(b).
    p = [(base-(RT+1)*U//4+(dist**2+b*(U-b))//2)//U]
    q = [(base+RT*U//4+(dist**2-b*(U+b))//2)//U]
    m = (base+RT*U//4+LO**2//2+b*(LO+U//2))//U
    n = (base-(RT+1)*U//4+LO**2//2+b*(LO-U//2))//U
    bound = 5*U*U//4

    def values(z, f, g):
        need(z % 2 == 0, "inexact half parameter")
        left = bound-U*(f+z//2)
        right = bound-U*(g-z//2)
        return ((left-b*(z-U//2))//U, (right-b*(z+U//2))//U,
                (right+b*(z+U//2))//U, (left+b*(z-U//2))//U)

    for row in active:
        u, v, s, t = values(*row)
        p.append(u)
        q.append(v)
        m, n = min(m, s), min(n, t)
    ml = nl = 3*U//4-b//2 if singles else 10*U
    for row in passive:
        u, v, s, t = values(*row)
        ml, nl = min(ml, u, s), min(nl, v, t)
    return p, q, min(m-cp[-1], ml), [min(n+c, nl) for c in cs]


def matrix_test(rows, k, cs, cp, eta, special):
    # Lemmas 23-24. k has scale U^2. Ratio bounds have scale U.
    m = min(row[2] for row in rows)
    if m <= 0:
        return False
    p, q, r = [], [], []
    for i, c in enumerate(cs):
        x = min(min(row[0]) for row in rows)+c
        y = min(min(row[1]) for row in rows)-cp[i]
        z = min(row[3][i] for row in rows)
        if x <= 0 or m*min(y, z) <= k:
            return False
        # Any positive p with p*(m-x) <= x suffices.
        p.append(U*x//max(m-x, U//512))
        q.append(-(-U*k//(m*y-k)))
        r.append(-(-U*k//(m*z-k)))
    if p[0] <= 0 or r[0] < r[-1]:
        return False

    def second(t):
        return U*(p[1]-q[1])+t*(q[1]-r[1])-eta[0][1]*(r[0]-r[1])

    if special:
        if not r[0] < p[0] <= q[0]:
            return False
        # The central-central product is covered analytically.
        for a in rows:
            for b in rows:
                for i, v in enumerate(a[0]):
                    for j, w in enumerate(b[1]):
                        if (i or j) and v*w < k:
                            return False
        return cs[-1] == 0 or all((v-r[0])*second(t) >= t*(v-r[1])**2
                                   for v in (p[0], q[0]) for t in eta[1])
    for s in eta[0]:
        first = U*(p[0]-q[0])+s*(q[0]-r[0])
        if first <= 0:
            return False
        if len(cs) == 2:
            y = max([0]+[(q[0]-r[1])*(U*(p[0]-r[1])-a*(r[0]-r[1])) for a in eta[0]])
            if any(U*first*second(t) < s*t*y for t in eta[1]):
                return False
    return True


def certify_box(a, y, paired, eta, numbers):
    need(all(type(v) is int for v in numbers), "leaf entries")
    vals = [v*(U >> 18) for v in numbers]
    optional = int(paired and y is not None)
    na, ny = 4*int(a is not None), 4*int(y is not None)
    need(len(vals) == na+ny+optional+len(eta), "leaf size")
    eps = vals[na+ny] if optional else EPS
    cs = vals[na+ny+optional:]
    need(0 <= eps <= EPS and 0 <= cs[0] <= cs[-1] and (cs[-1] == 0 or cs[-1] < eps),
         "matrix corrections")
    cp = [-(-eps*c//(eps-c)) if c else 0 for c in cs]
    seg_a = segment(a, vals[:na], 0) if a else None
    seg_y = segment(y, vals[na:na+ny], eps if paired else 0) if y else []
    start = a[0] if a else 0
    step = (U-start)//16
    need(start+16*step == U, "mesh")
    stack = [(start+j*step, start+(j+1)*step, 0) for j in range(16)]
    accepted = 0
    while stack:
        left, right, depth = stack.pop()
        need((left+right)%2 == 0, "non-dyadic subdivision")
        center = (left+right)//2
        passive = clipped(seg_a, right) if a else []
        if not paired:
            passive = passive + seg_y
        rows = [block_bounds(b, seg_y if paired else [], passive, not a, cs, cp)
                for b in (left, right)]
        normal = isqrt(U*U-center*center)
        tangents = [-(-(U*U-center*b)//normal) for b in (left, right)]
        if all(matrix_test([row], (s*s+3)//4, cs, cp, eta, False)
               for row, s in zip(rows, tangents)):
            accepted += 1
        elif cs[0] == 0 and matrix_test(rows, (U*U-left*left+3)//4, cs, cp, eta, True):
            accepted += 1
        else:
            need(depth < 14, "uncertified interval")
            stack.extend([(left, center, depth+1), (center, right, depth+1)])
    return accepted


def dimension_six(cert):
    spectral_checks(cert["weights"])
    count, pieces = 0, 0
    breaks = [0, U//2, LO, HI, 15*U//16, U]
    for three, part in product((False, True), range(5)):
        name = ("three_" if three else "two_")+("low", "left", "mid", "right", "high")[part]
        paired = 1 <= part <= 3
        box = []
        if three:
            box.append((0, 17*U//32 if part else U//2))
        if part != 2:
            box.append((breaks[part], breaks[part+1]))
        box += [(0, U)]*(1+int(paired))
        todo = [(cert[name], box)]
        while todo:
            node, box = todo.pop()
            if node == [0]:
                need((paired and box[-2][0] >= box[-1][1]) or
                     (not paired and three and box[0][0] >= box[1][1]), "coverage hole")
            elif node[0] < 0:
                axis = -1-node[0]
                need(0 <= axis < len(box) and len(node) == 3, "split")
                l, h = box[axis]
                need(l < h and (l+h)%2 == 0, "split midpoint")
                mid = (l+h)//2
                for side, child in zip(((l, mid), (mid, h)), node[1:]):
                    todo.append((child, box[:axis]+[side]+box[axis+1:]))
            else:
                a = box[0] if three else None
                y = box[int(three)] if part != 2 else None
                pieces += certify_box(a, y, paired, box[-1-int(paired):], node)
                count += 1
    need(count == 1003, "leaf count")
    print("Falconi v2, Theorem 15 and Lemma 25:", count, "leaves,", pieces,
          "certified subintervals. Arithmetic for beta_6 <= 1/4 passed.")


def unique(pairs):
    result = dict(pairs)
    need(len(pairs) == len(result), "duplicate JSON key")
    return result


def tests():
    classical()
    lo = qubit()
    u, v = score_data(lo, 11)
    need(scale(u, 4) == v, "qubit score")
    for dim in (6, 11):
        def pad(m):
            return [[m[i][j] if i < 2 and j < 2 else list(ZERO)
                     for j in range(dim)] for i in range(dim)]
        doc = dict(n=dim, den=4, psi=pad(lo["psi"]),
                   A=[pad(m) for m in lo["A"]], B=[pad(m) for m in lo["B"]])
        need(score_data(doc, 11) == (u, v), "padded score")
    print("Two-qubit construction = 1/4. Same score verified at dimensions 6 and 11.")
    hi = twelve()
    u, v = score_data(hi, 12)
    exact = F(168537926881665035081795643221209, 673986236299034595853419863330360)
    need(scale(u, exact.denominator) == scale(v, exact.numerator)
         and exact > F(1, 4)+F(6, 100000), "dimension twelve score")
    print("Twelve-dimensional construction =", exact, "> 0.25006.")
    # Rephase the second basis vector of Alice by i. Detect transpose errors.
    phase = twelve()
    phase["psi"][1][1] = [0, 0, 300, 0]
    for m in phase["A"]:
        for j in range(12):
            if j != 1:
                m[1][j] = [0, 0, m[1][j][0], 0]
                m[j][1] = [0, 0, -m[j][1][0], 0]
    need(score_data(phase, 12) == (u, v), "complex rephasing")
    need(positive((2, -1, 0, 0)) and not positive((-2, 1, 0, 0)), "radical sign")
    print("Complex local rephasing preserved the score.")
    reject("tie as strict improvement", lambda: candidate(lo), "score does not exceed 1/4")
    reject("twelve as eleven", lambda: candidate(hi), "dimension cap")
    bad = qubit()
    bad["psi"] = [[list(ZERO)]*2 for _ in range(2)]
    reject("null amplitudes", lambda: candidate(bad), "zero state")
    bad = qubit()
    bad["A"][0][1][0][2] = 1
    reject("complex typo", lambda: candidate(bad), "Hermiticity")
    bad = qubit()
    bad["B"][2][0][0][0] += 1
    reject("perturbed projector", lambda: candidate(bad), "idempotence")
    universal()
    chains()
    cert = json.loads(zlib.decompress(base64.b64decode(DATA)), object_pairs_hook=unique)
    dimension_six(cert)
    reject("missing subtree", lambda: dimension_six(dict(cert, two_low=[0])), "coverage hole")
    print("PASS. 1/4 <= beta_11 <= 0.250876. First crossing dimension in [7, 12].")
    print("The strict crossing question at dimension 11 remains undecided by these checks.")


# Factual numbers from M. Falconi, arXiv:2612.40716v2, ancillary files
# upper_bound_d6.json and the weights array in label_weights.json.
# zlib-compressed JSON, then Base64. Decoded only as data, never executed.
DATA = b"""
eNqVvdmOLU1ynfkudZ0SfB70KkRCN2KLBKRWQ82GLgS9e9u3lsew8+RfJEtCsXae2LEj3M1tXLbsf//tX/7X//jP/+1//K+/
/ad/+A/l6x/+Q/76h1zL7Psrt5JH/bo+5TF6+UrfX7ou9/hn/jGtOb9ySbv2r71az7oktz73ir+vUgb/PHf7yim1Nb/KGuX7
+/v5rV3iPqs0/xafSuppffVZO/eqa3cuSS2l+Lcc/z/uVWZqXyNV3ctv8Y//17/wGtm31uvUz/+dW/xEvEydpbavnfNMX2v1
+FPi//nXyuJJWuKNWlz4tUv856u2nVtcVVprevy4Xzr/V0tS14zX55tjxjd7j/8uLZ6yzjrH146vzly/+ZZ+aJbBoxSWaPeW
4udqiz/58lzjLi2t/u3Fut6gjjT4lRzP9rV27u1r9R63eN6gxANr7Xfm2eNm8Y49fj6ercZVeff5+xvUwRvEJszGN2O9d0p1
nEdqOd4gzecN8oiHzmUMXq+2uPlOM177eoPYtpbL/v6+9/v1GrM0vUb84u5Vj8p9SisrhOir7bn0I30hfrH7sUt7xBfjp0bu
X2Vk7cfYe1xvw+ogjyGWo3F1iqsbG3oeacWixmI137kk3nbzyHumuNuOd4id7iP+d8nxcjO38WP9c9qI4YjjEU+SQ15jjXY8
T2HzePC2ri9oUeMVK1/oOdanVgQvpRE/o+OQvuLJppezZc5S1+rHAsX9Q+ZzXNjjS7PtuLR1L31ai6foIYzx1CmWKJZ+rq+a
kbu8clwcwvd9rcz17Is3HnF64ltanfjLtb95hJD0tL06aaSlX8jxHK1yGtKKV0dI4hdmW18jfudZ+lSrHt8HJzY+DlhqPR6J
BQ4Vkb9CeuqlQeKtJmIay8IP6BQkliqeMiFpsTihAawCtGA5VphFbyP+fYecx9KU1FApe7A26/v7krVLtN+KoH7IX42zHz+d
JX87tp0FuU5fHMr81VbzUoS4SQHtukKoOH/xvPW+tsa+99CP39fJ8Pv1uSy4CcGN95FSuL/V41V7CO/HAYzv6Jfq6nxn8VSh
B6/vxH9/xS3KcwTj5HCMUkqxoyFiLP1K1xHk1ISSLNmrEud/ZdYxpCtkcebFM+2Q83N5yPzX6Kv+rh3aknYIYeDhdokvh56+
Ho7j9DXKWM/DteYDVnisVZGIWNN1qZMU+x/PkD413HubbCJC4Tf0WUYD1FHQTSM24SxKDqGM20r3xUU6bLG46O3OScppPtfO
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
GnVyFUSaSROVy1I3SxVRSgGpD/LoL9PxtesEiL38+hSWxCqiqr6t5pSl6TUcyi0kKr0CTJ09NnJbm8r0+xMt4bYU1qbLPMpq
R1d2YmT19qk38TNRppw/b22DYU9KTBK4riYLV2pKP3hoLU5akfu3djzY5vSkeJaYNKN3Uz2bkV16LHIMO61DdEGLigJI4d4P
d10+E2IImevX9YneeVkw6Hx5B9GMLlP0zKdBRImVsvJPmVfGhbSK78WkTiFRcGK3bZvYBcQp2JbmLQDOowpivRxbLu95mzV5
kjkOD1O5k+T5uBRrRLiDjJkqBe4TpSfHj6Tw2k5Pmo9JBBikJ5VwwjTLJGrKQPcAuLu7hvDfY92cnnQ6frpfKCltm5szay6M
yFgs2sFWf6UnNX2iX+l4Na5WZ5HiiyS3prAvRWzGsvNiRwZxHjb7zjlU13/T+jUdr/xII530dX3Khxe/KHEYllsTsqAWIS2s
SWIgUgR8PvK+TuXbIbppAHyuLyWo5i23gRfyzTXBaa+Vbz8Sw/CtfMknUZG4ehSQ18q/cTqEXbUwregphAiP7b6x8E+UG9u7
9Gu6Le9m9nWR7NMAvSSgqPiufLV0N1S/oTiOX1+V8IaQTa0QTn+LqpKm4MMMlESIVdXWWR/Yu7vA/0jHi0GTUkEyzcbWyEvd
sR+2GXkiCulXEXyMyZAafDbqk17ZDhWyGVSUxKN/VbqwVjPq4b930ZzBFikN6Jx8OpZVWDriAM5uEohqi2YCZgFzhWpACD4s
rloSt54gFRGY1O8fhawmv3seBgUZ09jlUT2F1HPRqmQKF05N2jcGhf7rekW2Jy7jPKeh6cTGN+Et2+ioQUhES5WKEjhBMapu
SCyfYRWUrJRWm6ZMEvd0Mgyi1HVuRs+kiFDjZk+sqARW2m6WOytNm6Ja+tSZV5fu0+VLMDxTnRPqU1SeU9Ovs2riyZPZ/r11
gkQKB0jRiYCqTYmyDr2JPT9lDWU67JH3khb1/g3PNoRIVCnHpahWpO00SzalDqq0icJk5uhqaNeTKpRSg7H/TksZvOQc71h2
7PUprpVz1+mM48myAFFLg7Nusv0yTfSzvp8IS/VUapBf1yfcRRko8xbuoXSZZ8btu9tHvt46Yx8O+qOOrjT8wYLU7gyE3MZM
aUf3Mb1NexDjUs/r2aBndPBYtp9D2Q9JnTyNEzvrR0iThnXQRJnyNCM1sbD2YxG2UQmektmdRm5VPnqdLkBoEOaaJkWpjy5X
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
PAzYiCMaP/D9f/5/CYT4Ww==
"""


if __name__ == "__main__":
    if len(sys.argv) == 1:
        tests()
    elif len(sys.argv) == 2:
        try:
            with open(sys.argv[1], encoding="utf-8") as stream:
                num, den = candidate(json.load(stream, object_pairs_hook=unique))
        except (OSError, ValueError, RecursionError) as exc:
            sys.exit("REJECTED: " + str(exc))
        print("ACCEPTED: strict improvement, dimension <= 11")
        print("Score (a+b*sqrt(3))/(c+d*sqrt(3)) with (a,b), (c,d) =", num, den)
    else:
        sys.exit("usage: python3 verify_proposal.py [candidate.json]")
