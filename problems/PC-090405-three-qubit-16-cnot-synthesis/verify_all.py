#!/usr/bin/env python3
"""Exact checks for the 16-CNOT proof. No numerical libraries or tolerances.

This checks identities, explicit constructed witnesses, winding arithmetic,
and the full mod-two certificate. The geometric arguments are in proof.md.
"""

import os
import sys
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import permutations, product
from math import prod
from typing import NamedTuple

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"


def check(condition, message):
    if not condition:
        raise ValueError(message)


class QI(NamedTuple):
    """Gaussian rational. The two coordinates always use exact arithmetic."""
    re: Fr
    im: Fr = Fr(0)

    def __add__(self, other):
        return QI(self.re + other.re, self.im + other.im)

    def __neg__(self):
        return QI(-self.re, -self.im)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        a, b = self
        c, d = other
        return QI(a*c - b*d, a*d + b*c)

    def conj(self):
        return QI(self.re, -self.im)

    def square(self):
        return self * self


O, I, j = QI(Fr(0)), QI(Fr(1)), QI(Fr(0), Fr(1))


def z(k):
    # exp(2i arctan(1/k))
    return QI(Fr(k*k-1, k*k+1), Fr(2*k, k*k+1))


def phase(u, bit):
    return u.conj() if bit % 2 else u


def matrix(n, f):
    return tuple(tuple(f(r, c) for c in range(n)) for r in range(n))


def diag(values):
    v = tuple(values)
    return matrix(len(v), lambda r, c: v[r] if r == c else O)


def scalar(u, a):
    return tuple(tuple(u*x for x in row) for row in a)


def transpose(a):
    return tuple(zip(*a))


def adj(a):
    return tuple(tuple(v.conj() for v in row) for row in transpose(a))


def mul(*args):
    a = args[0]
    for b in args[1:]:
        check(len(a) == len(b), "size mismatch")
        bt = transpose(b)
        a = tuple(tuple(sum((u*v for u, v in zip(row, col)
                             if u != O and v != O), O)
                        for col in bt) for row in a)
    return a


def kron(a, b):
    m = len(b)
    return matrix(len(a)*m,
                  lambda r, c: a[r//m][c//m] * b[r % m][c % m])


def block(a, b):
    n = len(a)
    check(len(b) == n, "block mismatch")
    return matrix(2*n, lambda r, c: O if r//n != c//n
                  else (a if r < n else b)[r % n][c % n])


def trace(a):
    return sum((row[k] for k, row in enumerate(a)), O)


def det(a):
    n = len(a)
    check(n <= 4, "determinant size")
    total = O
    for p in permutations(range(n)):
        odd = sum(x > y for k, x in enumerate(p) for y in p[k+1:]) % 2
        total += prod((a[k][l] for k, l in enumerate(p)), start=-I if odd else I)
    return total


def cx(n, control, target):
    check(0 <= control < n and 0 <= target < n and control != target,
          "bad CNOT")
    def entry(r, c):
        bit = (c >> (n-1-control)) & 1
        return I if r == (c ^ (bit << (n-1-target))) else O
    return matrix(2**n, entry)


E = diag([I, I])
E4 = kron(E, E)
E8 = kron(E, E4)
X = ((O, I), (I, O))
Y = ((O, -j), (j, O))
Z = diag([I, -I])
# H times exp(i*pi/4) stays in Q(i). It cancels with its adjoint.
H = scalar(QI(Fr(1, 2), Fr(1, 2)), ((I, I), (I, -I)))
HP = kron(H, E4)
P = block(E4, kron(Z, Z))
YY = kron(Y, Y)
N = cx(2, 0, 1)
bc = tuple(product((0, 1), repeat=2))


def rot(u, pauli=Z):
    return matrix(2, lambda r, c: QI(u.re)*E[r][c] +
                  QI(Fr(0), u.im)*pauli[r][c])


def zz(u):
    return diag(phase(u, b+c) for b, c in bc)


def tau(a):
    return trace(mul(a, YY, transpose(a), YY))


def spectral(t):
    # The test is equivalent to (tr T)^4/det(T) real nonnegative.
    d = det(t)
    check(d*d.conj() == I, "determinant is not on the circle")
    v = trace(t).square().square() * d.conj()
    return v.im == 0 and v.re >= 0


def delta(u, v, w, t=I):
    return diag(u * phase(v, b) * phase(w, b+c) * phase(t, c)
                for b, c in bc)


def mux(a):
    return block(a, adj(a))


def check_symbolic():
    # Track all rotation exponents symbolically in product order.
    signs = []
    for b, c in bc:
        flip = 0
        row = []
        for index, bit in enumerate((b, c, b, c)):
            row.append((-1)**flip)
            flip ^= bit
            if index == 1:
                check(flip == (b ^ c), "outer parity")
        check(flip == 0, "central parity")
        check(row == [1, (-1)**b, (-1)**(b+c), (-1)**c], "Walsh row")
        signs.append(row)
    for i, r in enumerate(signs):
        for k, s in enumerate(signs):
            check(sum(a*b for a, b in zip(r, s)) == 4*(i == k), "Walsh")
    check(mul(X, H) == mul(H, Z) and mul(H, adj(H)) == E, "Hadamard")
    check(mul(N, kron(X, E), N) == kron(X, X), "XX conjugation")
    check(mul(N, kron(E, Z), N) == kron(Z, Z), "ZZ conjugation")
    check(mul(kron(E, H), N, kron(E, adj(H))) == diag([I, I, I, -I]),
          "CZ from CNOT")
    print("PASS  Walsh signs, residual flips, Hadamard and Pauli conjugations")


def check_winding():
    # Integer exponent vectors on the two frame phases (xi, eta).
    a, b0, v, w = (4, 4), (-4, 4), (0, 2), (-2, 0)
    for x, y, h, k in zip(a, b0, v, w):
        check(x+y == 4*h and y-x == 4*k, "relative determinant weights")
        check((y-x) % 2 == 0, "transition square root")
        s = (y-x)//2
        check(x+s == 2*h and s == 2*k, "linked sign weights")
    for m, n in ((1, 0), (0, 1)):
        check((n-m) % 2 == 1, "square-root sign around a meridian")
    # Degree 4 on each fiber, with conjugation only in B's input variable.
    (p, q), (r, s) = (4, 4), (4, -4)
    check(p*s-q*r == -32, "slice system singular or wrong sign")
    # Explicit negative control. Dropping the orientation reversal loses rank.
    check(p*(-s)-q*r == 0, "orientation control")
    print("PASS  frame weights, odd meridian parity, slice determinant -32")
    print("PASS  negative control: omitting the reversal gives determinant 0")


# A gate record contains the ordered CNOT pair, or None for a local layer.
# Lists follow matrix multiplication order throughout.
def local(a):
    check(len(a) == 2 and mul(a, adj(a)) == E, "not a one-qubit gate")
    return a


def pivot(a):
    return (None, kron(local(a), E4))


def pair(a, b):
    return (None, kron(E, kron(local(a), local(b))))


def ent(c, t):
    return ((c, t), cx(3, c, t))


def assemble(gates, expected):
    order = [key for key, _ in gates if key is not None]
    check(order == expected, "wrong CNOT order")
    return mul(*(mat for _, mat in gates))


def outer(p, q, r):
    gates = [pivot(rot(p)), ent(1, 0), pivot(rot(q)), ent(2, 0),
             pivot(rot(r)), pivot(H)]
    mat = assemble(gates, [(1, 0), (2, 0)])
    d = delta(p, q, r)
    check(mul(mat, P) == mul(mux(d), HP), "outer correction")
    return gates, d


def reverse(gates):
    return [(key, adj(mat)) for key, mat in reversed(gates)]


def two_cn(k):
    left = (rot(z(k+1)), rot(z(k+2)))
    right = (rot(z(k+5)), rot(z(k+6)))
    if k == 3:
        left = (rot(z(4), Y), rot(z(5), X))
    if k == 9:
        left = (mul(X, left[0]), left[1])
    if k == 19:
        right = (rot(z(24), Y), rot(z(25), X))
    mid = (rot(z(k+3), X), rot(z(k+4)))
    gates = [pair(*left), ent(1, 2), pair(*mid), ent(1, 2), pair(*right)]
    mat = mul(kron(*left), N, kron(*mid), N, kron(*right))
    check(det(mat) == I and tau(mat).im == 0, "real trace for pair")
    return gates, mat


def witness17():
    pair_gates, g = map(list, zip(*(two_cn(k) for k in (3, 9, 14, 19))))
    # diag(1,-i,-i,1) from local phases and one CZ.
    h = rot(z(3), Y)
    cz_part = [pair(h, E), pair(diag([I, -j]), diag([I, -j])),
               pair(E, H), ent(1, 2), pair(E, adj(H)), pair(adj(h), E)]
    correction = mul(kron(h, E), diag([I, -j, -j, I]), kron(adj(h), E))
    check(assemble(cz_part, [(1, 2)]) == kron(E, correction), "final CNOT")
    g[0] = mul(correction, g[0])
    pair_gates[0] = cz_part + pair_gates[0]
    d1, d2, d3 = (zz(z(k)) for k in (5, 6, 7))
    el = mul(g[0], adj(d1))
    em = mul(d1, g[1], adj(d2))
    fm = mul(d2, g[2], adj(d3))
    er_star = mul(d3, g[3])
    for a in (el, em, fm, er_star):
        check(mul(a, adj(a)) == E4, "unitarity of pair factor")
        check(tau(mul(zz(j), a)) == -tau(a), "diagonal sign reversal")
        # correction = exp(-i*pi/4) E(N). Keep this same scalar at -N.
        opposite = scalar(-j, adj(correction))
        check(tau(mul(correction, a)) == -tau(mul(opposite, a)),
              "opposite Pauli directions")
    check(mul(el, d1) == g[0] and mul(em, d2) == mul(d1, g[1]) and
          mul(fm, d3) == mul(d2, g[2]) and er_star == mul(d3, g[3]),
          "diagonal migration")
    print("PASS  two-qubit trace identities and three exact diagonal migrations")

    jl, dl = outer(z(3), z(5), z(8))
    jr, dr = outer(z(-4), z(6), z(-9))
    middle = [z(k) for k in (2, 8, 15, 23)]
    d = delta(*middle)
    check(all(d[k][k].re > 0 and d[k][k].im > 0 for k in range(4)),
          "strict cosine and sine")
    q = diag(QI(d[k][k].re) for k in range(4))
    s = diag(QI(d[k][k].im) for k in range(4))
    fl = scalar(j, em)
    fr = adj(fm)
    l0, l1 = (mul(el, t, fl) for t in (dl, adj(dl)))
    r0, r1 = (adj(mul(adj(er_star), t, fr)) for t in (dr, adj(dr)))
    # Direct input matrix from (1), independent of the three-qubit network.
    a = mul(l0, q, r0)
    b = scalar(j, mul(l0, s, r1))
    c = scalar(j, mul(l1, s, r0))
    d22 = mul(l1, q, r1)
    target = matrix(8, lambda r, t: ((a, b), (c, d22))[r//4][t//4][r % 4][t % 4])
    check(mul(target, adj(target)) == E8, "target not unitary")
    check(all(v != O for row in target for v in row), "target not dense")
    # Exhibit the polar decompositions using the positive q and s above.
    pa, pb, pc = mul(l0, r0), scalar(j, mul(l0, r1)), scalar(j, mul(l1, r0))
    for m, p, t, r in ((a, pa, q, r0), (b, pb, s, r1), (c, pc, s, r0)):
        check(mul(p, adj(p)) == E4 and m == mul(p, adj(r), t, r), "polar")
    v, w = scalar(j, mul(pa, adj(pc))), scalar(-j, mul(adj(pa), pb))
    check(v == mul(l0, adj(l1)) and w == mul(adj(r0), r1), "relative operators")
    check(spectral(v) and spectral(w) and trace(v) != O and trace(w) != O,
          "simultaneous tests")
    u0 = prod(map(det, (l0, l1, r0, r1)), start=I)
    check(det(v)*u0 == det(pa)*det(pb) and det(w)*det(pa) == det(pb),
          "relative determinants")
    check(spectral(diag([j, -j, z(2), -z(2)])), "trace-zero case")
    check(not spectral(diag([I, I, I, j])), "spectral negative control")
    print("PASS  CSD polar factors, linked determinants, both spectral tests")
    print("PASS  negative control: spectrum (1, 1, 1, i) rejected")
    # em anticommutes with ZZ and fm commutes. This changes the middle phase.
    raw = mul(kron(E, fl), mux(d), kron(E, adj(fr)))
    k = mul(P, raw, P)
    check(k != raw, "trivial correction")
    middle[0] = j * middle[0]
    middle_gates = []
    for value, bit in zip(middle, (1, 2, 1, 2)):
        middle_gates += [pivot(rot(value)), ent(bit, 0)]
    center = assemble(middle_gates, [(1, 0), (2, 0)]*2)
    check(center == mux(delta(*middle)), "central rotations")
    check(k == mul(kron(E, em), center, kron(E, fm)), "central demultiplexing")
    gates = (pair_gates[0] + jl + pair_gates[1] + middle_gates +
             pair_gates[2] + reverse(jr) + pair_gates[3])
    t, b1, b2 = (1, 2), (1, 0), (2, 0)
    order = [t]*3 + [b1, b2] + [t]*2 + [b1, b2]*2 + [t]*2 + [b2, b1] + [t]*2
    check(len(order) == 17 and assemble(gates, order) == target, "17-CNOT witness")
    print("PASS  intermediate 17-CNOT construction, exact dense 8x8 example")
    drop = next(i for i, (key, _) in enumerate(gates) if key == b1)
    bad = assemble(gates[:drop] + gates[drop+1:], order[:3] + order[4:])
    overlap = trace(mul(adj(target), bad))
    check(overlap * overlap.conj() == QI(Fr(16)), "truncation control")
    print("PASS  negative control: intermediate circuit with one CNOT deleted rejected")


def certificate():
    """Compute (18) in the tower ring by monic division, over F2.

    Each polynomial is the set of exponent tuples of its odd coefficients.
    All characteristic class operations take place in the quotient ring.
    """
    names = "xyzwabpqr"
    one = frozenset({(0,)*9})
    zero = frozenset()
    variables = tuple(frozenset({tuple(int(k == i) for k in range(9))})
                      for i in range(9))
    x, y, z0, w, a, b, p, q, r = variables
    rules = []

    @lru_cache(maxsize=120000)
    def normal(term):
        for k in reversed(range(9)):
            if term[k] >= 3:
                result = zero
                for i, coeff in enumerate(rules[k], 1):
                    for v in coeff:
                        new = tuple(u+t-i*(idx == k)
                                    for idx, (u, t) in enumerate(zip(term, v)))
                        result ^= normal(new)
                return result
        return frozenset({term})

    def times(*args):
        ans = one
        for arg in args:
            out = set()
            for u in ans:
                for v in arg:
                    out.symmetric_difference_update(
                        normal(tuple(m+n for m, n in zip(u, v))))
            ans = frozenset(out)
        return ans

    def remove(h, s):
        u = h[0] ^ s
        v = h[1] ^ times(u, s)
        check(times(v, s) == h[2], "projective bundle relation")
        return u, v

    def replace(h, s, t):
        u, v = remove(h, s)
        return u ^ t, v ^ times(u, t), times(t, v)

    def exchange(h, k, s, t):
        rules.extend((h, k))
        return replace(h, s, t), replace(k, t, s)

    trivial = (zero, zero, zero)
    h1, k1 = exchange(trivial, trivial, x, y)
    h2, _ = exchange(h1, k1, z0, w)
    h4, _ = exchange(trivial, trivial, a, b)
    rules.extend([h1, h2, h4])
    planes = [remove(h, s) for h, s in zip((h1, h2, h4), (p, q, r))]

    def tensor(m, n):
        u, v = m
        f, g = n
        return times(v ^ g, v ^ g) ^ times(u ^ f, times(u, g) ^ times(f, v))

    factors = [h2[0] ^ h4[0]] + [u for u, v in planes]
    factors += [tensor(planes[i], planes[k]) for i, k in ((0, 1), (0, 2), (1, 2))]
    e = one
    sizes = []
    for factor in factors:
        e = times(e, factor)
        sizes.append(len(e))
    check(sizes == [6, 16, 46, 112, 403, 562, 18], "reduction counts")
    deletions = "xz xp xq yz yp yq zw za zq zr wp wq ap aq pq pr qq qr".split()
    expected = frozenset(tuple(2-d.count(k) for k in names) for d in deletions)
    check(e == expected, "degree-16 class differs from certificate")
    check(times(e, x, z0) == frozenset({(2,)*9}), "top pairing xz is not 1")
    check(times(e, x, y) == zero, "negative control xy is not 0")
    normal.cache_clear()
    print("PASS  F2 reduction sizes", *sizes)
    print("PASS  degree-16 class matches all 18 terms, top pairings xz = 1, xy = 0")


def add(a, b):
    return matrix(len(a), lambda k, l: a[k][l]+b[k][l])


def sub(a, b):
    return add(a, scalar(-I, b))


eye6 = diag([I]*6)
pauli = (X, Y, Z)


def wedge(x, y):
    return matrix(6, lambda k, l: x[k]*y[l]-x[l]*y[k])


def projector(v):
    return matrix(6, lambda k, l: v[k]*v[l])


def lie_bases():
    half = QI(Fr(0), Fr(-1, 2))
    spin = [kron(u, E) for u in pauli] + [kron(E, u) for u in pauli]
    spin += [kron(u, v) for u in pauli for v in pauli]
    spin = [scalar(half, u) for u in spin]
    real = [wedge(eye6[k+(i+2) % 3], eye6[k+(i+1) % 3])
            for k in (0, 3) for i in range(3)]
    real += [wedge(u, v) for u in eye6[:3] for v in eye6[3:]]
    table = {scalar(sign, s): scalar(sign, t)
             for s, t in zip(spin, real) for sign in (O, I, -I)}
    check(len(table) == 31, "incorrect basis")
    for i in range(15):
        for k in range(i):
            s, t, u, v = spin[i], spin[k], real[i], real[k]
            check(table[sub(mul(s, t), mul(t, s))] == sub(mul(u, v), mul(v, u)),
                  "Lie bracket mismatch")
    print("PASS  all 105 distinct Lie bracket pairs in (12)")
    return spin, real


def axis(unitary, direction, offset):
    m = mul(unitary, direction, adj(unitary))
    coeff = [trace(mul(m, t))*QI(Fr(1, 2)) for t in pauli]
    check(all(x.im == 0 for x in coeff) and
          sum((x.square() for x in coeff), O) == I, "axis norm")
    return tuple([O]*offset + coeff + [O]*(3-offset))


def middle8():
    """Independent branch calculation, real rotation model, and actual gates."""
    spin, real = lie_bases()
    prefix, relative = eye6, eye6
    k0, k1 = E4, E4
    gates, planes = [], []
    s = diag([I, j])
    for k in range(1, 6):
        a = mul(rot(z(3+k), X), rot(z(4+2*k), Y))
        b = mul(rot(z(5+k), Y), rot(z(6+3*k), X))
        x, y = axis(a, Z, 0), axis(b, Z, 3)
        turn = add(sub(sub(eye6, projector(x)), projector(y)), wedge(x, y))
        prefix = mul(prefix, turn)
        # This diagonal is exp(-i*pi*ZZ/4) times the scalar exp(i*pi/4).
        g = mul(kron(a, b), diag([I, j, j, I]), adj(kron(a, b)))
        k0, k1 = mul(k0, g), mul(k1, g)
        gates += [pair(a, b), pair(s, s), pair(E, H), ent(1, 2),
                  pair(E, adj(H)), pair(adj(a), adj(b))]
        if k in (1, 2, 4):
            h = mul(rot(z(9+k), Z), rot(z(7+k), Y))
            ph = kron(mul(h, X, adj(h)), E)
            k1 = mul(k1, ph)
            gates += [pair(h, E), ent(0, 1), pair(adj(h), E)]
            # Transport the two-plane normal to rotated X within D.
            basis = [axis(h, d, 0) for d in (Y, Z)]
            vectors = [tuple(sum((u*v for u, v in zip(row, vec)), O)
                             for row in prefix) for vec in basis]
            planes.extend(vectors)
            proj = add(*(projector(v) for v in vectors))
            relative = mul(relative, sub(eye6, scalar(I+I, proj)))
    check(mul(prefix, adj(prefix)) == eye6 and mul(relative, adj(relative)) == eye6,
          "orthogonality")
    # Check I-R = B T^{-1} B^t from Section 6 without floating-point inversion.
    big_b = transpose(planes)
    gram = mul(transpose(big_b), big_b)
    def entry(i, k):
        if i == k:
            return QI(Fr(1, 2))
        return gram[i][k] if i//2 < k//2 else O
    big_t = matrix(6, entry)
    n = sub(big_t, scalar(QI(Fr(1, 2)), eye6))
    inverse = add(sub(scalar(I+I, eye6), scalar(QI(Fr(4)), n)),
                  scalar(QI(Fr(8)), mul(n, n)))
    check(mul(big_t, inverse) == eye6 and
          mul(big_b, inverse, transpose(big_b)) == sub(eye6, relative),
          "half-turn expansion")
    # Verify the paired adjoint representations, independently on both blocks.
    for unitary, real_rotation in ((k0, prefix), (k1, mul(relative, prefix))):
        for generator, matched in zip(spin, real):
            transformed = mul(unitary, generator, adj(unitary))
            # -tr(s_i s_j) = delta(i,j)
            coords = [-trace(mul(transformed, sj)) for sj in spin]
            combined = matrix(6, lambda row, col: sum(
                (c*m[row][col] for c, m in zip(coords, real) if m[row][col] != O), O))
            check(combined == mul(real_rotation, matched, transpose(real_rotation)),
                  "adjoint mismatch")
    t, u = (1, 2), (0, 1)
    order = [t, u, t, u, t, t, u, t]
    check(assemble(gates, order) == block(k0, k1), "middle circuit")
    print("PASS  half-turn formula and both adjoint actions on 15 generators each")
    print("PASS  8-CNOT middle circuit equals its two independent branches")
    return gates, order, block(k0, k1)


def witness16():
    gates, order, middle = middle8()
    gl, left = two_cn(3)
    gr, right = two_cn(19)
    jl, dl = outer(z(3), z(5), z(8))
    jr, dr = outer(z(-4), z(6), z(-9))
    dleft, dright = zz(z(11)), zz(z(13))
    el = mul(left, adj(dleft))
    er_star = mul(adj(dright), right)
    # Form the target independently as two multiplexors around H M H*.
    # M is an arbitrary block diagonal here, as allowed by (5)-(6).
    m = mul(P, kron(E, dleft), middle, kron(E, dright), P)
    target = mul(kron(E, el), mux(dl), HP, m, adj(HP),
                 adj(mux(dr)), kron(E, er_star))
    check(mul(target, adj(target)) == E8, "16-CNOT target unitarity")
    check(all(v != O for row in target for v in row), "target not dense")
    gates = gl + jl + gates + reverse(jr) + gr
    t, nb, nc = (1, 2), (1, 0), (2, 0)
    order = [t, t, nb, nc] + order + [nc, nb, t, t]
    check(len(order) == 16 and assemble(gates, order) == target, "template (8a)")
    print("PASS  exact dense 8x8 reconstruction using the 16 CNOTs of (8a)")
    removed = next(i for i, (key, _) in enumerate(gates) if key == (0, 1))
    truncated = assemble(gates[:removed] + gates[removed+1:], order[:5] + order[6:])
    overlap = trace(mul(adj(target), truncated))
    check(overlap * overlap.conj() == QI(Fr(16)), "truncation control")
    print("PASS  negative control: 15-CNOT truncation rejected, squared overlap 16 < 64")


def check_normal_directions():
    # Sample both tangent-space cases of Section 8 on an unpaired spectrum.
    d = diag([I, z(2), z(4), z(7)])
    check(len(set(d[i][i] for i in range(4))) == 4 and not spectral(d),
          "normal-rank test spectrum")
    q, q1, q2 = (kron(t, E) for t in (Z, X, Y))
    qp = kron(E, X)
    m = add(add(q, scalar(j, q1)), scalar(z(2), q2))
    check(trace(m) == O and mul(m, m) == scalar(z(2).square(), E4),
          "Pauli span square")

    def gram(vectors):
        return matrix(len(vectors), lambda k, l:
                      trace(mul(adj(vectors[k]), vectors[l])))
    # d is diagonal. Its span with I and q is orthogonal to q1,q2.
    check(det(gram([E4, d, q])) != O and det(gram([q1, q2])) != O and
          all(trace(mul(adj(u), v)) == O for u in [E4, d, q] for v in [q1, q2]),
          "tilted case direct sum")
    check(det(gram([E4, d, q, mul(d, qp)])) != O, "aligned case")
    print("PASS  middle-block lower bound, sample tilted and aligned normal spaces")


def rank_check():
    """Lower certificates for differential ranks over Q(i), reduced mod 1009."""
    prime = 1009
    check(all(prime % k for k in range(2, 32)), "not prime")
    root = next(k for k in range(prime) if (k*k+1) % prime == 0)

    def residue(f):
        return f.numerator * pow(f.denominator, -1, prime) % prime

    def reduce_mat(a):
        return tuple(tuple((residue(v.re)+root*residue(v.im)) % prime
                           for v in row) for row in a)

    def mm(a, b):
        return tuple(tuple(sum(u*v for u, v in zip(row, col)) % prime
                           for col in zip(*b)) for row in a)

    def rank(seq, controlled):
        generators = []
        for k in range(3):
            for sigma in ((Z,) if controlled and k == 0 else pauli):
                axes = [E, E, E]
                axes[k] = sigma
                generators.append(reduce_mat(kron(axes[0], kron(*axes[1:]))))
        pivots = {}
        left = inverse = reduce_mat(E8)
        for step in range(len(seq)+1):
            for gen in generators:
                row = [c for rr in mm(mm(left, gen), inverse) for c in rr]
                for i in range(64):
                    if row[i] == 0:
                        continue
                    if i not in pivots:
                        scale = pow(row[i], -1, prime)
                        pivots[i] = [(v*scale) % prime for v in row]
                        break
                    row = [(v-row[i]*w) % prime for v, w in zip(row, pivots[i])]
            if step == len(seq):
                break
            # A fixed rational layer. Reduce conjugate transposes separately.
            m = 9*step+2
            layer = [mul(rot(z(k), Y), rot(z(k+1), X), rot(z(k+2)))
                     for k in (m, m+3, m+6)]
            if controlled:
                layer[0] = E
            gate = mul(kron(layer[0], kron(*layer[1:])), cx(3, *seq[step]))
            left = mm(left, reduce_mat(gate))
            inverse = mm(reduce_mat(adj(gate)), inverse)
        check(mm(left, inverse) == reduce_mat(E8), "modular inverse mismatch")
        return len(pivots)

    t, u, b, c = (1, 2), (0, 1), (1, 0), (2, 0)
    middle = [t, u, t, u, t, t, u, t]
    full = [t, t, b, c] + middle + [c, b, t, t]
    ranks = rank(middle, True), rank(full, False)
    check(ranks == (31, 63), "unexpected modular ranks " + str(ranks))
    print("PASS  projective differential ranks modulo 1009, middle 31, full 63")


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Run without -O or -OO.")
    print("Exact checks over the integers and Q(i)")
    check_symbolic()
    check_winding()
    witness17()
    certificate()
    witness16()
    check_normal_directions()
    rank_check()
    print("All checks passed. Global coverage uses the proof in proof.md.")
