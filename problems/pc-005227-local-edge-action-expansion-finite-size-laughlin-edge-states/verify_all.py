#!/usr/bin/env python3
"""Finite exact audits for PC-5227. No data files, network or numeric libraries."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, factorial, prod
from collections import Counter


class CheckFailure(Exception):
    pass


def check(condition, name):
    if not condition:
        raise CheckFailure(name)


def falling(n, r):
    return comb(n, r) * factorial(r) if n >= r else 0


def add(out, key, value):
    if value:
        out[key] = out.get(key, 0) + value
        if not out[key]:
            del out[key]


def linear(*terms):
    out = {}
    for coef, poly in terms:
        for key, value in poly.items():
            add(out, key, coef * value)
    return out


def delta(n, p):
    out = {(0,) * n: 1}
    for i in range(n):
        for j in range(i):
            temp = {}
            for a, v in out.items():
                for k in range(p + 1):
                    t = list(a)
                    t[i] += k
                    t[j] += p - k
                    add(temp, tuple(t), v * comb(p, k) * (-1)**k)
            out = temp
    return out


def X(a, b, f):
    # Unscaled sum z^a partial^b on an ordinary polynomial.
    out = {}
    for e, v in f.items():
        for i, d in enumerate(e):
            if d >= b:
                add(out, e[:i] + (d+a-b,) + e[i+1:], v*falling(d, b))
    return out


def powers(f, parts):
    for m in parts:
        f = X(m, 0, f)
    return f


@lru_cache(None)
def weight(e):
    return prod(factorial(i) for i in e)


def ip(f, g):
    return sum(v * g.get(e, 0) * weight(e) for e, v in f.items())


def group_pair(f):
    # z[-2]=U+V, z[-1]=U-V. Store ordinary coefficients indexed by V degree.
    out = {}
    for e, v in f.items():
        a, b = e[-2:]
        for i in range(a+1):
            for j in range(b+1):
                key = e[:-2] + (a+b-i-j,)
                add(out.setdefault(i+j, {}), key,
                    v * comb(a, i)*comb(b, j)*(-1)**j)
    return {j: row for j, row in out.items() if row}


def pair_formula(rows, p, a, b, shift=0):
    q = p-2
    out = {}
    for h in range(min(a, q)+1):
        for r in range(h+2, b+1, 2):
            l = q+r-h
            coef = F(2*comb(a, h)*comb(b, r)*falling(l, r), 2**b)
            if h == 0 and r == 2:
                coef += shift
            for e, val in rows.get(l, {}).items():
                if e[-1] >= b-r:
                    key = e[:-1] + (e[-1]-b+r+a-h,)
                    add(out, key, coef*falling(e[-1], b-r)*val)
    return out


def check_pair(n, p, shift=0):
    f = powers(delta(n, p), (2, 1))
    rows = group_pair(f)
    check(min(rows) == p, "relative zero")
    # Orthogonal change of variables with both new coordinates divided by sqrt(2).
    norm = sum(F(v*v*weight(e)*factorial(l), 2**(e[-1]+l))
               for l, row in rows.items() for e, v in row.items())
    check(norm == ip(f, f), "pair normalization")
    for a, b in product(range(3), range(7)):
        actual = group_pair(X(a, b, f)).get(p-2, {})
        check(actual == pair_formula(rows, p, a, b, shift), "pair extraction")
    return 21


def check_vector(n, p, shift=0):
    ground = delta(n, p)
    count = 0
    for parts in [(), (1,), (2, 1), (2, 2)]:
        f = powers(ground, parts)
        for m in range(1, 6):
            terms = [(p*(2*n-m-1)+shift, X(m, 0, f))]
            for i in range(1, m):
                terms.append((p, powers(f, (i, m-i))))
            for i, j in enumerate(parts):
                terms.append((2*j, powers(ground, parts[:i]+parts[i+1:]+(m+j,))))
            check(linear((2, X(m+1, 1, f)), *[(-a, g) for a, g in terms]) == {},
                  "vector field")
            count += 1
    return count


def check_ward(n, p, sign=1, second=1):
    f = delta(n, p)
    norm = ip(f, f)
    t = F(1, n*p)
    # R_j in Bargmann units with the card's radius.
    R = [t**j*ip(f, X(j, j, f))/norm for j in range(11)]
    check(R[1] == F(n-1, 2), "radial degree")
    D = X(0, 2, f)
    h = t*ip(D, D)/(4*norm)-F(p-1, 2*p)
    var = t**2 * ip(X(2, 0, f), X(2, 0, f))/norm
    check(var == F(2, p)+4*t*h, "exact quadrupole")
    count = 0
    for m, s in product(range(1, 6), range(5)):
        k = m+s
        # Common factor t^(m/2) omitted in both D vectors.
        up = linear((t, X(m+1, 1, f)), (-1, X(m, 0, f)))
        down = linear((t, X(1, m+1, f)), (-1, X(0, m, f)))
        edge = t**k*ip(up, X(k, s, f))/norm
        # The two lowerings below the minimum degree are entirely in Q.
        leak = t**k*ip(X(s, k, f), down)/norm
        full = F(0)
        for a, b, scale in [(1, m+1, 1), (0, m, -1)]:
            for r in range(1, max(b, a)+1):
                coef = falling(b, r)*falling(k, r)-falling(a, r)*falling(s, r)
                if coef:
                    full += (scale*t**r*coef*R[a+k-r]/factorial(r)
                             * (second if r == 2 else 1))
        check(edge == full+sign*leak, "vacuum Ward")
        count += 1
    return count, h


# Dual numbers, with 2 by 2 matrix coefficients. Terms of order two are
# discarded, corresponding to the O(t) remainder when epsilon=sqrt(t).
I = (1, 0, 0, 1)
O = (0, 0, 0, 0)


def mm(a, b):
    return tuple(sum(a[2*i+j]*b[2*j+k] for j in (0, 1))
                 for i in (0, 1) for k in (0, 1))


def plus(*args):
    return tuple(tuple(sum(t*x[j][k] for t, x in args) for k in range(4))
                 for j in (0, 1))


def mul(*args):
    a, b = I, O
    for c, d in args:
        a, b = mm(a, c), tuple(x+y for x, y in zip(mm(a, d), mm(b, c)))
    return a, b


def comm(a, b):
    return plus((1, mul(a, b)), (-1, mul(b, a)))


def check_transfer(sign=1):
    w = (tuple(2*i for i in I), (1, 2, 3, -1))
    d = (tuple(2*i for i in I), (1, 3, 2, -1))
    g = ((3, 1, 1, 2), (-1, 1, 1, 2))
    W = [mul(*([w]*j)) for j in range(16)]
    D = [mul(*([d]*j)) for j in range(16)]
    count = 0
    for m, n, s in product(range(1, 7), range(1, 7), range(6)):
        i, j = n+s-1, m+s-1
        if i == 0:
            continue
        for right in (0, 1):
            if not right and m == 1:
                continue
            left = mul(W[i-1], D[s], g, W[right], D[m-2+right])
            a, b = i-1+right, j-1+right
            terms = [(1, mul(W[a], g, D[b]))]
            if right:
                terms.append((sign, mul(W[a-1], comm(g, w), D[b])))
            if s:
                terms.append((s, mul(W[a], comm(d, g), D[b-1])))
            check(left == plus(*terms), "tag transfer")
            count += 1
    return count


def check_recurrence(cshift=0, hscale=1):
    count = 0
    for p, h in product((2, 3), (F(0), F(1), F(-4, 7))):
        c = F(p-1, 2*p)+cshift

        def R(k):
            return -F(k, 2)-F(2, 3)*k*(k-1)*h*hscale

        def L(j):
            return c/(j+1)+h if j >= 0 else F(0)

        for m in range(1, 30):
            for k in range(max(2, m), 32):
                val = ((k+1)*R(k)-k*R(k-1)+F(2*k-m-1, 2*p)
                       + k*(k-1)*((m+1)*L(k-1)-(m-1)*L(k-2)))
                check(val == -F(m+1, 2), "radial recurrence")
                count += 1
            if m >= 2:
                val = R(m-1)+F(m-1, 2*p)+(m-1)**2*L(m-2)
                check(val == (m*m-1)*h/3, "mode variance")
    # Probe each unknown separately, including independent left/right corrections.
    for j in range(2, 31):
        for col in range(5):
            x, z, v, y, u = [int(i == col) for i in range(5)]

            def row(m):
                s = j+1-m
                return (m+1)*(x+z+s*v)-(m-1)*(y+s*u)

            check(row(3)-2*row(2)+row(1) == 2*(u-v), "quadratic elimination")
            if not v and not u and not z:
                check(row(j+1)-row(j) == x-y, "moment difference")
    return count

# Fock calculations in the rational coordinates B_j=a_{-j}/sqrt(p).
def partitions(n, bound):
    if n == 0:
        yield ()
    for i in range(1, min(n, bound)+1):
        for tail in partitions(n-i, i):
            yield (i,)+tail


def mode(poly, j, p):
    out = {}
    for state, value in poly.items():
        if j < 0:
            add(out, tuple(sorted(state+(-j,), reverse=True)), value)
        elif j in state:
            a = list(state)
            a.remove(j)
            add(out, tuple(a), value*F(j*state.count(j), p))
    return out


@lru_cache(None)
def field_column(state, p, h, cubic, quad):
    # Direct residue: ordered signed triples of sum zero, and signed pairs.
    out = {}
    level = sum(state)
    indices = [i for i in range(-level, level+1) if i]
    for i in indices:
        for j in indices:
            k = -i-j
            if k == 0 or abs(k) > level:
                continue
            term = {state: 1}
            for a in sorted((i, j, k), reverse=True):
                term = mode(term, a, p)
                if not term:
                    break
            for y, v in term.items():
                add(out, y, F(cubic*p, 6)*v)
        term = mode(mode({state: 1}, abs(i), p), -abs(i), p)
        for y, v in term.items():
            add(out, y, -quad*h*F(p*(1-i*i), 6)*v)
    return out


def fock_norm(a, p):
    return prod(factorial(r)*F(j, p)**r for j, r in Counter(a).items())


def check_fock(cubic=1, quad=1):
    total = 0
    for p, h in product((2, 3), (F(0), F(-3, 5))):
        def U(f):
            return linear(*[(v, field_column(a, p, h, cubic, quad))
                            for a, v in f.items()])

        for e in range(6):
            for a in partitions(e, e):
                ket = {a: 1}
                for b, value in U(ket).items():
                    check(fock_norm(b, p)*value ==
                          fock_norm(a, p)*U({b: 1}).get(a, 0), "Fock adjoint")
                for m, n in product(range(1, 6), repeat=2):
                    def first(f):
                        return linear((1, mode(U(f), m, p)), (-1, U(mode(f, m, p))))
                    result = linear((1, first(mode(ket, -n, p))),
                                    (-1, mode(first(ket), -n, p)))
                    expected = (linear((F(m*n, p), mode(ket, m-n, p))) if n != m
                                else linear((F(m*m*(m*m-1), 3*p)*h, ket)))
                    check(result == expected, "field residue")
                    total += 1
    return total


# Audit (9) on four-particle blocks. A basis vector is the sum over
# distinct permutations, with alternating signs for p=3. The tag U
# is (z1+z2)/2, so its monomial of degree a has weight a!/2^a.
@lru_cache(None)
def orbits(n, deg, odd):
    if n == 0:
        return ((),) if deg == 0 else ()
    return tuple((i,)+tail for i in range(deg+1)
                 for tail in orbits(n-1, deg-i, odd)
                 if not tail or i >= tail[0]+odd)


def orbit_weight(state):
    return F(factorial(len(state))*weight(state),
             prod(factorial(r) for r in Counter(state).values()))


def extract_column(state, q):
    # Common squared prefactor binom(n,2)*q!/2^q is applied separately.
    col = {}
    for i in set(state):
        rest = list(state)
        rest.remove(i)
        for j in set(rest):
            spectators = rest.copy()
            spectators.remove(j)
            order = spectators+[i, j]
            inversions = sum(int(x < y) for a, x in enumerate(order)
                             for y in order[a+1:])
            coef = 1 if q == 0 else i-j
            add(col, (i+j-q, tuple(spectators)), (-1)**(q*inversions)*coef)
    return col


def tag_weight(a):
    return F(factorial(a), 2**a)


def orthogonal_insert(rows, x, dot):
    y = x.copy()
    for row, sq in rows:
        y = linear((1, y), (-dot(row, y)/sq, row))
    if y:
        sq = dot(y, y)
        check(sq > 0, "positive inner product")
        rows.append((y, sq))


def check_spectator(p, exchange=1):
    q = p-2
    checked = 0
    for delta_degree in (-2, 0, 2):
        deg = 6*p+delta_degree
        basis = orbits(4, deg, q)
        cols = {e: extract_column(e, q) for e in basis}
        scale = F(6*factorial(q), 2**q)
        physical = {e: orbit_weight(e) for e in basis}
        aux = {(a, e): tag_weight(a)*orbit_weight(e) for a in range(deg-q+1)
               for e in orbits(2, deg-q-a, q)}

        def inner(x, y, weights):
            return sum(v*y.get(e, 0)*weights[e] for e, v in x.items())

        def dot(x, y):
            return inner(x, y, aux)

        def A(x):
            return linear(*[(v, cols[e]) for e, v in x.items()])

        def back(y):
            out = {}
            for e, col in cols.items():
                add(out, e, scale*dot(col, y)/physical[e])
            return out

        def two_tags(y):
            tags = {}
            for (a, e), coeff in y.items():
                for (b, _), val in extract_column(e, q).items():
                    add(tags, (a, b), coeff*val)
            return tags

        def K(y):
            tags = two_tags(y)
            # Disjoint term is spectator extraction followed by tag exchange.
            correction = {}
            for (a, e), sq in aux.items():
                for (b, _), val in extract_column(e, q).items():
                    diff = tags.get((a, b), 0)-exchange*tags.get((b, a), 0)
                    add(correction, (a, e), F(factorial(q), 2**q)
                        * val*diff*tag_weight(a)*tag_weight(b)/sq)
            return linear((1, A(back(y))), (1, correction))

        rows = []
        for col in cols.values():
            check(K(col) == A(back(col)), "disjoint pair exchange")
            orthogonal_insert(rows, col, dot)
        # Zero modes at these levels have dimensions 0, 1 and 2.
        check(len(basis)-len(rows) == {-2: 0, 0: 1, 2: 2}[delta_degree],
              "kernel dimension")
        # Build the inverse on ran(A) by orthogonalization in the K form.
        krows = []
        for row, _ in rows:
            y = row.copy()
            for u, ku, sq in krows:
                y = linear((1, y), (-dot(ku, y)/sq, u))
            ky = K(y)
            sq = dot(y, ky)
            check(sq > 0, "positive restricted K")
            krows.append((y, ky, sq))
        for e, col in cols.items():
            inv = linear(*[(dot(u, col)/sq, u) for u, ku, sq in krows])
            check(K(inv) == col, "restricted inverse")
            projection = back(inv)
            check(A(projection) == col, "projector range")
            residual = linear((1, {e: 1}), (-1, projection))
            check(inner(residual, projection, physical) == 0, "orthogonal split")
            checked += 1
    return checked



def main():
    print("PC-5227 | exact finite checks | stdlib | one thread")
    vector_count = pair_count = ward_count = 0
    for p in (2, 3):
        for n in (2, 3, 4):
            count, h = check_ward(n, p)
            ward_count += count
            print("p=%d N=%d h_N=%s" % (p, n, h))
            if n <= 3:
                vector_count += check_vector(n, p)
                pair_count += check_pair(n, p)
    print("PASS vector field identities =", vector_count)
    print("PASS pair extraction identities =", pair_count)
    print("PASS vacuum commutator identities =", ward_count)
    print("PASS spectator inverse columns =", sum(check_spectator(p) for p in (2, 3)))
    print("PASS first-order tag moves =", check_transfer())
    print("PASS radial substitutions =", check_recurrence())
    print("PASS Fock double commutators =", check_fock())
    controls = [
        ("invert disjoint exchange", "disjoint pair exchange", lambda: check_spectator(3, -1)),
        ("wrong divided difference", "vector field", lambda: check_vector(2, 2, 1)),
        ("wrong relative Hessian", "pair extraction", lambda: check_pair(3, 3, 1)),
        ("negative leakage", "vacuum Ward", lambda: check_ward(3, 2, sign=-1)),
        ("delete second contraction", "vacuum Ward", lambda: check_ward(3, 3, second=0)),
        ("reverse tag commutator", "tag transfer", lambda: check_transfer(-1)),
        ("shift bulk constant", "radial recurrence", lambda: check_recurrence(cshift=1)),
        ("erase radial response", "radial recurrence", lambda: check_recurrence(hscale=0)),
        ("reverse cubic sign", "field residue", lambda: check_fock(cubic=-1)),
        ("double quadratic field", "field residue", lambda: check_fock(quad=2)),
    ]
    for title, target, run in controls:
        try:
            run()
        except CheckFailure as err:
            if str(err) != target:
                raise
            print("REJECT", title, "|", target)
        else:
            raise CheckFailure("undetected mutation: "+title)
    print("PASS all finite checks and %d negative controls" % len(controls))
    print("Analytic limits and external planar gaps are outside this finite audit.")


if __name__ == "__main__":
    main()
