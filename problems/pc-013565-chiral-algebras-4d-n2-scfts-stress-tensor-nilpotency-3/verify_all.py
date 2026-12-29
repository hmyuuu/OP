"""Exact verification for PC-13565. Python standard library, no external data.

A polynomial is a dict from a sorted tuple of cyclic words to coefficients.
A letter (i,j) denotes X_ij. Empty words evaluate to N, empty products to 1.
All oscillator indices start at zero. See proof.md for the BRST argument.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, permutations
from math import comb, factorial

N, F = 3, 6
UNIT = {(): 1}


def require(ok, message):
    if not ok:
        raise AssertionError(message)


def add(out, poly, factor=1):
    for p, k in poly.items():
        out[p] = out.get(p, 0) + factor * k
        if not out[p]:
            del out[p]
    return out


def tr(*words):
    coeff, rotations = 1, []
    for w in words:
        if w:
            rotations.append(min(w[i:] + w[:i] for i in range(len(w))))
        else:
            coeff *= N
    return {tuple(sorted(rotations)): coeff}


def conjugate(poly):
    result = {}
    for p, k in poly.items():
        words = [tuple((j, i) for i, j in reversed(w)) for w in p]
        add(result, tr(*words), k * (-1)**sum(map(len, p)))
    return result


def dx(x, m):
    return (x[0] + m, x[1])


def dy(x, m):
    return (x[0], x[1] + m)


def shift(p, m, xcoef, ycoef):
    out = {}
    for t, w in enumerate(p):
        rest = p[:t] + p[t+1:]
        for i, x in enumerate(w):
            for op, k in ((dx, xcoef(x[0])), (dy, ycoef(x[1]))):
                add(out, tr(*rest, w[:i] + (op(x, m),) + w[i+1:]), k)
    return out


def singlet(m, poly, vir):
    """Matter action of 2 L_{-m} (vir=True) or H_{-m}."""
    out = {}
    cx = (lambda r: 2*r + m + 1) if vir else (lambda r: 1)
    cy = cx if vir else (lambda r: -1)
    for p, k in poly.items():
        for i in range(m):
            add(out, tr(*p, ((i, m-1-i),)), k * (2*i-m+1 if vir else 1))
        add(out, shift(p, m, cx, cy), k)
    return out


def apply_modes(digits, poly, vir):
    for m in reversed(digits):
        poly = singlet(int(m), poly, vir)
    return poly


# Wick contractions. The color permutation c connects y to x, the flavor
# permutation f connects x to y. Erased entries have index -1.
def splice(g, source, target, dim):
    h = list(g)
    if g[source] != target:
        h[g.index(target)] = g[source]
        dim = 1
    h[source] = -1
    return tuple(h), dim


def put(a, i, r):
    return a[:i] + (r,) + a[i+1:]


def contract(diag, i, j):
    """Remove x_i and y_j, keeping track of closed index loops."""
    x, y, c, f = diag
    c, a = splice(c, j, i, N)
    f, b = splice(f, i, j, F)
    return (put(x, i, -1), put(y, j, -1), c, f), a*b


def finish(diag):
    x, y, c, f = diag
    seen, words = set(), []
    for i, r in enumerate(x):
        if r < 0 or i in seen:
            continue
        start, w = i, []
        while i not in seen:
            seen.add(i)
            j = f[i]
            require(j >= 0 and y[j] >= 0 and c[j] >= 0, "open Wick graph")
            w.append((x[i], y[j]))
            i = c[j]
        require(i == start, "bad index cycle")
        words.append(tuple(w))
    return tr(*words)


def bilinears(modes, c, f, jets=()):
    """Act right to left, with optional pre-existing x,y slots."""
    blank = (-1,) * len(modes)
    xx = blank + tuple(i for i, j in jets)
    yy = blank + tuple(j for i, j in jets)
    terms = {(xx, yy, c, f): 1}
    for i in reversed(range(len(modes))):
        m = modes[i]
        out = defaultdict(int)
        for (x, y, c, f), k in terms.items():
            for s in range(m):
                out[put(x, i, s), put(y, i, m-1-s), c, f] += k
            for j in range(i+1, len(x)):
                if x[j] >= 0:
                    g, d = contract((put(x, i, x[j]+m), y, c, f), j, i)
                    out[g] += k*d
                if y[j] >= 0:
                    g, d = contract((x, put(y, i, y[j]+m), c, f), i, j)
                    out[g] -= k*d
        terms = out
    poly = {}
    for diag, k in terms.items():
        add(poly, finish(diag), k)
    return poly


def currents(modes, perm):
    s, f = tuple(map(int, modes)), tuple(map(int, perm))
    identity = tuple(range(len(s)))
    require(tuple(sorted(f)) == identity, "bad permutation")
    return bilinears(s, identity, f)


def compositions(n, k):
    if k == 0:
        if n == 0:
            yield ()
        return
    for i in range(n+1):
        for t in compositions(n-i, k-1):
            yield (i,) + t


def baryon(d):
    """[z^d] sum B(z) barB(0), with all ordered flavor triples."""
    ix = (0, 1, 2)
    out = {}
    for c in permutations(ix):
        parity = sum(i > j for t, i in enumerate(c) for j in c[t+1:])
        for r in range(4):
            for a in combinations(ix, r):
                for b in permutations(ix, r):
                    g = ((-1,)*3, (0,)*3, c, ix)
                    k = (-1)**(parity+r)
                    for i, j in zip(a, b):
                        g, e = contract(g, i, j)
                        k *= e
                    _, y, h, f = g
                    for q in compositions(d+r, 3-r):
                        t = iter(q)
                        x = tuple(-1 if i in a else next(t) for i in ix)
                        add(out, finish((x, y, h, f)), k)
    return out


def determinant_check():
    # For X = sum X_i0 z^i, use 6 e3(X) - 24 e2(X)/z + 120 e1(X)/z^2.
    out = {}
    for a, b, c in compositions(3, 3):
        x, y, z = (a, 0), (b, 0), (c, 0)
        add(out, tr((x,), (y,), (z,)))
        add(out, tr((x,), (y, z)), -3)
        add(out, tr((x, y, z)), 2)
    for a, b in compositions(4, 2):
        x, y = (a, 0), (b, 0)
        add(out, tr((x,), (y,)), -12)
        add(out, tr((x, y)), 12)
    return add(out, tr(((5, 0),)), 120)


def gauge_direct(m, a, h):
    """Insert a negative color mode before chain a, with spectators h."""
    jets = a + sum(h, ())
    c, start = [], 0
    for length in [1+len(a)] + list(map(len, h)):
        c.extend(range(start+1, start+length))
        c.append(start)
        start += length
    idn = tuple(range(start))
    out = bilinears((m,), tuple(c), idn, jets)
    return add(out, singlet(m, tr(a, *h), False), Q(-1, N))


@lru_cache(None)
def gauge(m, a, h):
    """Same row, evaluated instead by the cut and join formulas."""
    out = {}
    for i in range(m):
        x = (i, m-1-i)
        add(out, tr((x,)+a, *h))
        add(out, tr((x,), a, *h), Q(-1, N))
    for i, x in enumerate(a):
        b, c = a[:i], a[i+1:]
        add(out, tr(*h, b, (dx(x, m),)+c))
        add(out, tr(*h, b+(dy(x, m),), c), -1)
    for j, w in enumerate(h):
        rest = h[:j] + h[j+1:]
        for i, x in enumerate(w):
            b = w[i+1:] + w[:i]
            add(out, tr(*rest, a+(dx(x, m),)+b))
            add(out, tr(*rest, a+b+(dy(x, m),)), -1)
    add(out, shift(h+(a,), m, lambda _: 1, lambda _: -1), Q(-1, N))
    require(out == gauge_direct(m, a, h), "color action mismatch")
    return out


def priority(p):
    return (sum(map(len, p)),
            sum(i == 0 for w in p if len(w) > 1 for i, j in w), p)


def reduce_color(poly):
    """A sufficient membership test. No basis or rank assertion is needed."""
    v, residual, rows = dict(poly), {}, {}
    while v:
        p = max(v, key=priority)
        for t, w in enumerate(p):
            if len(w) > 1 and w[0][0] == 0:
                key = w[0][1]+1, w[1:], p[:t]+p[t+1:]
                row = gauge(*key)
                require(row.get(p) == 1 and max(row, key=priority) == p,
                        "non-triangular reduction")
                rows[key] = v[p]
                add(v, row, -v[p])
                break
        else:
            residual[p] = v.pop(p)
    rebuilt = dict(residual)
    for key, k in rows.items():
        add(rebuilt, gauge_direct(*key), k)
    require(rebuilt == poly, "failed reconstruction")
    return residual, rows


# Rows are coefficient, D indices, current indices, permutation x -> y.
# Empty permutation means a product of H modes. D_m = 2 L_{-m}.
TABLE = (
    (1, '222', '', ''), (-64, '6', '', ''),
    (-2, '42', '', ''), (-4, '33', '', ''),
    (Q(17, 9), '2', '22', ''), (Q(10, 9), '3', '21', ''),
    (Q(28, 9), '2', '31', ''), (Q(8, 9), '4', '11', ''),
    (Q(-184, 3), '', '42', ''), (Q(-200, 3), '', '51', ''),
    (Q(-200, 9), '', '33', ''),
    (-6, '2', '22', '10'), (24, '', '33', '10'), (144, '', '42', '10'),
    (-8, '', '321', '120'), (8, '', '321', '201'),
)


def null_terms():
    terms = []
    for k, d, j, f in TABLE:
        require(sum(map(int, d+j)) == 6, "weight")
        if terms:
            require(any(int(i) >= 3 for i in d) or any(int(i) >= 2 for i in j),
                    "missing derivative")
        if f:
            v = currents(j, f)
        else:
            v = apply_modes(j, UNIT, False)
            require(v == currents(j, '012'[:len(j)]), "Heisenberg mismatch")
        terms.append(add({}, apply_modes(d, v, True), k))
    b = baryon(3)
    require(b == determinant_check() and baryon(-3) == {(): -720},
            "baryon normalization")
    terms.extend([add({}, b, -4), add({}, conjugate(b), -4)])
    return terms


def assemble(terms):
    v = {}
    for t in terms:
        add(v, t)
    return v


def check_conventions():
    """Compare the matter realization of (3) with a single color row."""
    twice_n_sug = currents("11", "10")
    add(twice_n_sug, currents("11", "01"), Q(-1, N))
    add(twice_n_sug, singlet(2, UNIT, True), -N)
    require(twice_n_sug == gauge(1, ((0, 0),), ()), "Sugawara comparison")
    require(conjugate(currents("321", "120")) ==
            add({}, currents("321", "201"), -1), "cubic orientation")


def ward(n, m, second=True):
    """Vacuum responses to L_-2^m and the single baryon pair.

    The common baryon vacuum coefficient is suppressed. Return the ratios
    normalized so that the first response ratio is one.
    """
    p, k, c, t = 2*m, -2*n*n, 1-4*n*n, Q(2*n+1, 4)
    # On S_-2^j |0>, S_2 gives j(c/2+4(j-1)) S_-2^(j-1) |0>.
    # On the baryon pair each S_2 contributes t+2(j-1).
    a, b, va, vb = [], [], Q(1), Q(1)
    for j in range(3 if second else 2):
        if j:
            va *= j*(Q(c, 2)+4*(j-1))
            vb *= t+2*(j-1)
        sl = vb if j < 2 else vb - Q(3, 4*n)*2*n*t
        a.append(comb(m, j)*factorial(p-2*j)*Q(k, 2)**(m-j)*va)
        b.append(n**(p-2*j)*sl)
    return a, b, [x*b[0]/(a[0]*y) for x, y in zip(a, b)]


def identities(n, m):
    # Cleared polynomial identities, tested by tensor-grid interpolation.
    k, c, t = -2*n*n, 1-4*n*n, Q(2*n+1, 4)
    u, w, v, z = 2*n-1, 2*n-3, 2*m-1, 2*m-3
    level, dual, beta = -n, 2*n, Q(-3, 4*n)
    return (
        4*level + 2*dual,
        n*(3 + 4*(level+dual)*beta),
        t*(t+2) + beta*2*n*t - t*(t+Q(1, 2)),
        c*n*n - 2*k*t*u,
        c*(c+8)*n**4 - 4*k*k*t*(t+Q(1, 2))*u*w,
        v*z - 2*u*z + u*w - 4*(n-m)*(n-m+1),
    )


def check_lower():
    for n in range(3, 13):
        for m in range(2, 5):
            require(all(x == 0 for x in identities(n, m)), "polynomial identity")
    print("Ward identities: exact polynomial grid 10 x 3 passed")
    for n in range(3, 13):
        m = n//2 + 1
        _, _, q = ward(n, m, n % 2 == 0)
        require(q[0] == 1 and q[1] == Q(2*n-1, 2*m-1), "first ratio")
        if n % 2:
            sep = q[1]-1
            require(sep == Q(2*(n-m), 2*m-1) > 0, "odd obstruction")
        else:
            sep = q[0]-2*q[1]+q[2]
            require(sep == Q(4*(n-m)*(n-m+1), (2*m-1)*(2*m-3)) > 0,
                    "even obstruction")
        if n <= 6:
            print(f"N={n} m={m}: normalized stress ratios {', '.join(map(str, q))}"
                  f"   separation {sep}")
    a, b, _ = ward(3, 3)
    require(a == [-720*x for x in b], "upper Ward normalization")
    print("N=3 m=3: three Ward responses agree with baryon coefficient -720")


def controls(terms, v):
    cases = [
        ("omit both baryon terms", terms[-2:]),
        ("reverse the cubic-current sign", [add({}, assemble(terms[14:16]), 2)]),
        ("drop D_6", [terms[1]]),
        ("double H_5 H_1", [add({}, terms[9], -1)]),
        ("drop the P_33 contraction", [terms[12]]),
        ("reverse one baryon sign", [add({}, terms[-1], 2)]),
        ("drop D_2 H_2 H_2", [terms[4]]),
    ]
    for name, delta in cases:
        bad = add(dict(v), assemble(delta), -1)
        residual, _ = reduce_color(bad)
        require(residual, "accepted corrupted relation: " + name)
        print(f"REJECT {name} ({len(residual)} residual monomials)")
    # False lower-bound certificates would assert equal first ratios for
    # N=3 or a zero second difference at N=4.
    q = ward(3, 2, False)[2]
    require(q[0] != q[1], "accepted square in C2")
    print("REJECT N=3 square in C2")
    q = ward(4, 3)[2]
    require(q[0]+q[2] != 2*q[1], "accepted cube in C2")
    print("REJECT N=4 cube in C2")


def main():
    print("PC-13565 | conformal SU(N) SQCD | exact arithmetic")
    check_conventions()
    print("Sugawara relation and charge-conjugation conventions passed")
    terms = null_terms()
    v = assemble(terms)
    require(conjugate(v) == v, "charge conjugation")
    residual, rows = reduce_color(v)
    require(not residual, "nonzero cubic residual")
    print(f"N=3 weight 6: {len(v)} trace monomials, {len(rows)} color rows,"
          f" {len(residual)} residual")
    print("Reconstruction, independent color actions and determinant checks passed")
    check_lower()
    controls(terms, v)
    print("PASS | 9 negative controls rejected")


if __name__ == '__main__':
    main()
