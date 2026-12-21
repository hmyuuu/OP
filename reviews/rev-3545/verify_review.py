#!/usr/bin/env python3
"""Independent audit of PC-90398 #3545. Python >=3.10, standard library only.

No network, downloaded code, precomputed moment table, or stored polynomials.
--pinned-dir is the optional extracted #3545 repository root. Check digests
and compare coefficients if the #3528 check.py is alongside the README.
Use --mutate NAME to run one negative control (expected process exit 1).
"""
import argparse
import ast
import hashlib
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement as multisets, permutations, product
from math import comb, prod
from pathlib import Path


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


# Only digests, verified against the 8ded2e23 Git tree.
PINS = {
    "README.md": "1d421c3673d67978bbd98a9c71ef6bf04c15c7b5bc37f2c7304f97fead24dbbd",
    "check_output.txt": "adf228bdc7a19c31ee56b4f4efce1391631bd6db91d667e63cc94db40d206deb",
    "log.md": "b0c7776ad20a1a2a332ad1f2c14e8c43d3006d03d38cc3959cdf4b39138c4b5a",
    "proof.pdf": "501bee7b31f058f1fea1e35a76f4c4f186cddf4f04ac07ae8cb2e9884a49fcd1",
    "style.tex": "8dc41c482b27d448b513efb58da525f24e8d75fef76569dcda16f6da84a6c498",
    "submission/crosscheck.py": "3b2ab61bc5a8addef03d89afab2393b292a09d838add21b47aac8ea8009b6b76",
    "submission/profiles.py": "0ada5cdd49cbe630b76e0cd615e66a2ac442bde3c5396f6618782f2f06daf698",
    "submission/proof.md": "468b445f6bd97b798a292485d4c30626006dab1fca6d226e3f27cd71f4ef3375",
    "submission/witness.py": "4e8b77796ebe3cca0f765055b6035c23f72b689650ccc0247ede1fce2376fc65",
    "trace/actions.jsonl": "7af95d4855ffbafed1399a65ee22214fa4ff2139f5bd09616f82433821c95f51",
}
QY = "a07fbab71ad964475949f6acb8fe11bcad2ef31ea8e217a01866958390d54455"


def pins(root):
    expected = PINS.copy()
    if (root / 'check.py').exists():
        expected['check.py'] = QY
    for name, digest in expected.items():
        path = root / name
        check(path.resolve().is_relative_to(root.resolve()), 'path outside pin')
        check(hashlib.sha256(path.read_bytes()).hexdigest() == digest, 'digest ' + name)
    print('All', len(expected), 'pinned file digests match (read only).')


def compare_table(root, computed):
    """Read the digest-checked arithmetic literal, never import the certificate."""
    src = (root / 'check.py').read_bytes()
    check(hashlib.sha256(src).hexdigest() == QY, 'certificate changed')
    assignments = [a.value for a in ast.parse(src).body if isinstance(a, ast.Assign)
                   and getattr(a.targets[0], 'id', None) == 'M']
    check(len(assignments) == 1 and isinstance(assignments[0], ast.Dict), 'M table')
    data = assignments[0]

    def decode(node):
        if isinstance(node, ast.Name) and node.id in set(NAMES):
            return Poly(node.id)
        if isinstance(node, ast.Constant) and type(node.value) is int:
            return node.value
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
            return -decode(node.operand)
        if isinstance(node, ast.BinOp):
            l, r = decode(node.left), decode(node.right)
            return {ast.Add: lambda: l+r, ast.Sub: lambda: l-r,
                    ast.Mult: lambda: l*r, ast.Pow: lambda: l**r}[type(node.op)]()
        raise ArithmeticError('unexpected expression')

    given = {decode(k): decode(v) for k, v in zip(data.keys, data.values)}
    check(len(data.keys) == 8 and given == computed, 'pinned coefficient comparison')
    print('All', sum(map(len, given.values())), 'regenerated coefficients match #3528')


# Sparse polynomials. A sorted string lists factors, e.g. 'AVV' denotes A V^2.
class Poly(dict):
    def __init__(self, v=0):
        if isinstance(v, str):
            v = {''.join(sorted(v)): 1}
        if not isinstance(v, dict):
            v = {'': v}
        super().__init__((m, a) for m, a in v.items() if a)

    def __add__(self, other):
        d = dict(self)
        for m, a in Poly(other).items():
            d[m] = d.get(m, 0) + a
        return Poly(d)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -a for m, a in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        d = {}
        other = Poly(other)
        for m, a in self.items():
            for n, b in other.items():
                k = ''.join(sorted(m+n))
                d[k] = d.get(k, 0) + a*b
        return Poly(d)

    __rmul__ = __mul__

    def __pow__(self, n):
        out = Poly(1)
        for _ in range(n):
            out = out*self
        return out

    def __truediv__(self, n):
        return self * (F(1)/n)

    def sub(self, **values):
        return sum((prod((values.get(v, Poly(v)) for v in m), start=Poly(a))
                    for m, a in self.items()), Poly())

    def part(self, v, n=1):
        return Poly({m.replace(v, ''): a for m, a in self.items() if m.count(v) == n})

    def scalar(self):
        check(set(self) <= {''}, 'expected scalar')
        return F(self.get('', 0))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def cross(a, b):
    return tuple(a[i-2]*b[i-1]-b[i-2]*a[i-1] for i in range(3))


# Right-handed frames constructed from two perpendicular signed unit vectors.
UNIT = list(set(permutations((1, 0, 0))) | set(permutations((-1, 0, 0))))
ROT = [(u, v, cross(u, v)) for u in UNIT for v in UNIT if dot(u, v) == 0]
SCANS = ((1, 1, 1), (1, 3, 6))


def twice_matrix(X):
    x, y, z, a, b, c = X
    return ((2*x, c, b), (c, 2*y, a), (b, a, 2*z))


def transform(X, g):
    mat = twice_matrix(X)
    rows = [[dot(u, col) for col in zip(*mat)] for u in g]
    B = [[dot(row, v) for v in g] for row in rows]
    return tuple(B[i][i]//2 for i in range(3)) + (B[1][2], B[2][0], B[0][1])


def centers(X, axis):
    mat = twice_matrix(X)
    for frame in ROT:
        a = tuple(dot(axis, col) for col in zip(*frame))
        yield dot(a, [dot(row, a) for row in mat])*F(1, 2)


def norm2(X):
    return F(sum(dot(row, row) for row in twice_matrix(X)), 4)


def rotations():
    check(len(set(ROT)) == 24, 'rotation count')
    X = (2, 5, -7, 1, 3, 4)
    actual = {transform(X, g) for g in ROT}
    expected = {tuple(X[i] for i in pi) + tuple(s*X[3+i] for s, i in zip(sign, pi))
                for pi in permutations(range(3)) for sign in product([-1, 1], repeat=3)
                if prod(sign) == 1}
    check(actual == expected and len(actual) == 24, 'action')
    check(all(norm2(Y) == norm2(X) for Y in actual), 'metric')
    print('24 proper frames, all induced permutations and even signs, metric OK')


def coefficient(u, v, x, n):
    # Im((x-u-i)^(-n-1)) v^n via the binomial theorem.
    y = x-u
    k = n+1
    return (sum((-1)**(j//2)*comb(k, j)*y**(k-j) for j in range(1, k+1, 2))
            * v**n / (1+y*y)**k)


def profile_test(mut):
    x = F(2, 7)
    P = (1, 1, -2, 0, 0, 0)
    H = (0, 0, 0, 5, 0, 0)
    J = (0, 0, 0, 3, 3 if mut == 'length' else 4, 0)
    for scan in SCANS:
        l = dot(scan, scan)
        data = [(p/(8*l), a/l, b/l) for p, a, b in
                zip(*(centers(X, scan) for X in (P, H, J)))]
        jet = [sum(coefficient(u, a, x, n)-coefficient(u, b, x, n)
                   for u, a, b in data)/24 for n in range(6)]
        check([i for i, v in enumerate(jet) if v] == [4], 'quartic jet')
        print('scan', scan, 'fourth coefficient', float(jet[4]))
        old = 1
        for p in (3, 5, 7):
            h = F(1, 10**p)
            # Combine denominators before summing the differences.
            ratio = sum((a-b)*(2*(x-u)-h*(a+b)) /
                        ((1+(x-u-h*a)**2)*(1+(x-u-h*b)**2))
                        for u, a, b in data)/(24*h**3)
            error = abs(ratio/jet[4]-1)
            check(0 < error < min(old, 100*h*h), 'finite profile error')
            old = error
            print(' h', h, 'quotient', float(ratio), 'relative error', float(error))


def local_tests(mut):
    z = (0, 0, 0)
    zero = z + z
    split = (1, -1, 0) + z
    single = z + (1, 0, 0)
    eq, distinct = (2, 2, -4), (3, -1, -2)
    examples = [
        (distinct+(2, -3, 4), 1), (eq+(-3, 3, 5), 2),
        (z+(-2, 2, 2), 3), (distinct+(2, -3, 0), 1),
        (eq+(-3, 3, 0), 2), (distinct+(0, 0, -4), 2),
        (eq+(0, 0, -4), 3), (distinct+z, 3), (eq+z, 4)]
    seen = set()
    for P, k in examples + [(zero, 2)]:
        r = P[3:].count(0)
        m = max(Counter(zip(P[:3], map(abs, P[3:]))).values())
        check((r, m) not in seen and norm2(P) < 32**2, 'case coverage')
        seen.add((r, m))
        G = [g for g in ROT if transform(P, g) == P]
        check(len(G) == [0, 1, 2, 6][m]*2**max(0, r-1), 'stabilizer order')
        T = P if k == 1 else (split if m >= 2 and P != zero else single)
        if k > 1:
            check(any(transform(T, g) == tuple(-x for x in T) for g in G),
                  'reversing symmetry')
            check(norm2(tuple(a+b for a,b in zip(P,T))) == norm2(P)+norm2(T),
                  'boundary orthogonality')
        H, J = T, zero
        if k == 3 and r == 0:
            H, J = eq+z, tuple(-x for x in eq)+z
        if k == 3 and r == 2:
            H, J = (2, -2, 0, 3, 1, 0), (2, -2, 0, 1, 3, 0)
        if k == 3 and r == 3:
            H, J = z+(1, 2, 3), z+(1, 2, -3)
        if k == 4:
            H, J = z+(13, 0, 0), z+(5, 12, 0)
            if mut == 'swap':
                J = z+(0, 13, 0)
            if mut == 'power':
                k = 3

        def order(A, B, expected):
            # Check *every* homogeneous stabilizer invariant through that degree
            # by Reynolds averaging all ambient monomials on the two directions.
            a = [transform(A, g) for g in G]
            b = [transform(B, g) for g in G]
            check(A not in b, 'equivalent tangent directions')
            for n in range(1, expected+1):
                def moment(orbit, cols):
                    return sum(prod(v[i] for i in cols) for v in orbit)
                mismatch = any(moment(a, cols) != moment(b, cols)
                               for cols in multisets(range(6), n))
                check(mismatch == (n == expected), 'stabilizer degree')
            # At a fixed real detuning verify the first actual nonzero coefficient
            # for at least one scan. All smaller orders vanish for every detuning.
            for scan in SCANS:
                scale = 32*dot(scan, scan)
                jet = sum(coefficient(u/scale, v/scale, F(2, 7), expected) -
                          coefficient(u/scale, w/scale, F(2, 7), expected)
                          for u, v, w in zip(*(centers(Y, scan) for Y in (P, A, B))))
                if jet:
                    return expected
            raise ArithmeticError('missing profile coefficient')

        fixed = order(T, zero, min(k, 2))
        pair = order(H, J, k) if P != zero else 'box below'
        print('r,m', (r, m), 'stabilizer', len(G), 'pair', pair, 'fixed', fixed)
    check(len(seen) == 10, 'missing stratum')


NAMES = 'AcCUVLDW'
WEIGHT = dict(zip(NAMES, (2, 2, 4, 3, 3, 4, 5, 3)))
A, c, C, U, V, L, D, W, t = map(Poly, NAMES+'t')
K = W**2-c**3+3*c*C
rels = [V*L-C*U-A*D, V*D-C*L-A*K,
        L**2-U*D-A*(4*A*C-V**2), D**2-L*K-C*(4*A*C-V**2)]


def representation(n, raw, coords, omit=()):
    # Solve over Q, retaining the monomial combination that produces each
    # pivot. Relations may give different representatives of the SAME sum.
    basis = {}

    def reduce_col(col, formal):
        while col:
            pivot = min(col)
            if pivot not in basis:
                break
            raw_pivot, label = basis[pivot]
            multiplier = col[pivot]
            col = col - multiplier*raw_pivot
            formal = formal - multiplier*label
        return col, formal

    for degree in range(1, n//2+1):
        for factors in multisets(NAMES, degree):
            if sum(WEIGHT[j] for j in factors) != n or ''.join(sorted(factors)) in omit:
                continue
            monomial = Poly(''.join(factors))
            col, tag = reduce_col(monomial.sub(**coords), monomial)
            if col:
                i = min(col)
                basis[i] = (col/col[i], tag/col[i])
    remainder, negative = reduce_col(raw, Poly())
    check(not remainder and (-negative).sub(**coords) == raw, 'moment span')
    return -negative, len(basis)


def polynomial_tests(mut):
    x, y, a, b, f = map(Poly, 'xyabf')
    p, q = (x, y, -x-y), (a, b, f)
    mean = dot(q, q)/3
    z = [j*j-mean for j in q]
    coords = dict(zip(NAMES, (dot(p, p)/6, mean, dot(z, z)/6, prod(p), dot(p, z)/3,
                              dot([j*j for j in p], z)/3, dot(p, [j*j for j in z])/3,
                              prod(q))))
    check(all(not r.sub(**coords) for r in rels), 'invariant relations')
    check(K.sub(**coords) == prod(z), 'K')
    # Real and imaginary coefficients of the product by direct multiplication.
    re, im = Poly(1), Poly()
    for u, v in zip(p, z):
        re, im = u*re-v*im, v*re+u*im
    check(not sum(p) and not sum(z), 'centering')
    check(dot(p, p)-dot(z, z) == (6*(A-C)).sub(**coords) and
          2*dot(p, z) == (6*V).sub(**coords), 'sum of squares')
    check(re == (U+(-3 if mut != 'cubic' else 3)*D).sub(**coords) and
          im == (3*L-K).sub(**coords), 'complex product')
    check((x-y)**2 == (12*A).sub(**coords)-3*p[2]**2 and
          (x-y)*(a+b)*(a-b) == (6*V).sub(**coords)-3*p[2]*z[2], 'double cluster')
    for s in (1, -1):
        check(f*(a+s*b)**2 == f*(3*mean-f*f)+2*s*prod(q), 'small squares')
    print('Exact coefficient identities: complex cubic, double cluster, four relations OK')
    axis = (1, 3, 5) if mut == 'axis' else SCANS[1]
    raw, table, ranks = {}, {}, []
    for scan, top in [(SCANS[0], 4), (axis, 9)]:
        lines = list(centers(p+q, scan))
        powers = [Poly(1)]*24
        for n in range(1, top+1):
            powers = [l*v for l, v in zip(lines, powers)]
            h = sum(powers)
            if n == 1:
                check(not h, 'trace')
            elif scan == SCANS[0]:
                check(h == 24*{2: 3*c, 3: 6*W, 4: 21*c*c-12*C}[n].sub(**coords),
                      '111 coefficients')
            else:
                if n == 2:
                    check(h == 24*(2018*A+369*c).sub(**coords), '136 second moment')
                raw[n] = h
                table[n], rank = representation(n, h, coords)
                ranks.append(rank)
    print('Generated both center lists and solved for M2..M9. Invariant ranks', ranks)
    # Choose the same basis of monomials as the cited table by omitting
    # dependent columns. All coefficients are still computed from scratch.
    matched = table.copy()
    for n, omit in [(7, {'AD'}), (8, {'AAC', 'Accc'}), (9, {'AAD', 'ADc', 'ACV'})]:
        matched[n], rank = representation(n, raw[n], coords, omit)
        check(rank == ranks[n-2], 'changed span')
    return table, matched, raw


def determinant(rows):
    # Subset expansion, row by row. Supports polynomial and rational matrices.
    vals = {0: 1}
    for row in rows:
        updates = {}
        for mask, val in vals.items():
            for j, a in enumerate(row):
                if a and not (mask >> j) & 1:
                    new = mask | (1 << j)
                    s = (-1)**((mask >> (j+1)).bit_count())
                    updates[new] = updates.get(new, 0) + s*val*a
        vals = updates
    return vals.get((1 << len(rows))-1, 0)


def sylvester(forms, degrees):
    size = sum(degrees)
    rows = []
    for h, n in zip(forms, degrees):
        check(h and all(len(m) == n and set(m) <= {'A', 'c'} for m in h),
              'homogeneous degrees')
        coeffs = [h.get('A'*(n-j)+'c'*j, 0) for j in range(n+1)]
        for i in range(size-n):
            rows.append([0]*i+coeffs+[0]*(size-n-1-i))
    return F(determinant(rows))


def exclusion(table, mut, matched=True):
    pivots = [table[n].part(v).scalar() for n, v in zip(range(2, 6), 'AULD')]
    check(all(pivots), 'constant pivots')
    print('Pivots', *pivots)
    k = -table[3].part('V').scalar()/pivots[1]
    d = -(k*table[5].part('U')+table[5].part('V'))/pivots[3]
    check(k == F(21087,25327) and d == (-788029*A+335820*c)/11307, 'secant slopes')

    def endpoint(poly):
        return poly.sub(U=U+k*t, V=V+t, D=D+d*t)

    def diff(poly):
        return Poly({m.replace('t', '', 1): v for m, v in endpoint(poly).items()
                     if m.count('t') % 2})

    check(all(not diff(table[n]) for n in range(2, 6)), 'early divided differences')
    check(list(map(diff, rels)) == [L-k*C-A*d, D+d*V, 2*A*V-k*D-d*U, 2*d*D+2*C*V],
          'relation derivatives')
    P, Q, R, H = (diff(table[n]) for n in range(6, 10))
    check(P.part('W').scalar() != 0, 'W pivot')
    Q = Q.sub(L=A*d+k*C)
    divisor = Q.part('C').scalar()
    check(divisor != 0, 'C pivot')
    C0 = -Q.sub(C=0)/divisor
    L0 = A*d+k*C0
    check(not Q.sub(C=C0), 'seventh moment')
    print('W pivot', P.part('W').scalar(), 'C pivot', divisor)

    def clean(poly):
        return poly.sub(L=L0, C=C0, D=-d*V)

    equations = [clean(P), clean(R), d*U-(2*A+k*d)*V]
    rows = [[p.part(v) for v in 'UVW'] for p in equations]
    check([dot(row, (U, V, W)) for row in rows] == equations, 'linear system')
    minor = determinant([[row[0], row[2]] for row in rows[:2]])
    forms = [(C0-d*d, determinant(rows)), (d, minor)]

    def last(poly):
        return clean(poly).sub(U=0, V=0, W=0)

    def avg(poly):
        return last(Poly({m: a for m, a in endpoint(poly).items() if m.count('t')%2 == 0}))

    b1, b2, b3 = avg(rels[1]), avg(rels[2]), last(H)
    check(b1 == d*t*t-C0*L0-A*(3*c*C0-c**3), 'average 1')
    sign = 1 if mut == 'average' else -1
    check(b2 == L0**2+sign*k*d*t*t-A*(4*A*C0-t*t), 'average 2')
    for b in (b1, b2, b3):
        check(b.part('t', 2) and all(m.count('t') in (0, 2) for m in b), 'T degree')

    def minor_T(b):
        return 3*(b1.part('t', 0)*b.part('t', 2)-b1.part('t', 2)*b.part('t', 0))

    forms.append((minor_T(b2), minor_T(b3)))
    expected = [(313, 106, 9411), (0, 777, 9125), (295, 113, 1291)]
    if not matched:
        expected[2] = (128, 862, 9353)
    for j, degrees in enumerate(((2, 2), (1, 1), (5, 4))):
        polynomials = forms[j]
        if j == 0 and mut == 'common':
            polynomials = (polynomials[0], 2*polynomials[0])
        value = sylvester(polynomials, degrees)
        check(value, 'projective common root')
        residues = tuple(value.numerator * pow(value.denominator, -1, p) % p
                         for p in (1009, 1013, 10007))
        print('Sylvester', degrees, 'nonzero, residues', residues)
        check(residues == expected[j], 'determinant mismatch')
        if j == 1:
            print('Exact middle determinant', value)
            check(value == F(-337581488887029856458341860147200, 3079273),
                  'second determinant')


def enclosure(raw, mut):
    # Recover odd moments by extracting even q powers of full matrix polynomials.
    moments = {}
    for n in (3, 5, 7, 9):
        terms = Poly()
        for m, a in raw[n].items():
            if 'f' in m:
                continue
            check(not (m.count('a')%2 or m.count('b')%2), 'odd sign powers')
            powers = 't'*m.count('y')+'u'*(m.count('a')//2)+'v'*(m.count('b')//2)
            terms += a*Poly(powers)
        moments[n] = terms/(24*46**n)
    u, v = Poly('u'), Poly('v')
    check(not moments[3].sub(u=-F(25327, 7029)*t*(t+1)-t*v), 'cubic root formula')
    center = [F(-371915526486889559, 10**18), F(1101752986949363895, 10**18),
              F(699250717861267828, 10**18)]
    radius = F(1, 10**11)
    if mut == 'box':
        center[0] += 2*radius
    check(-F(38, 100) < center[0]-radius < center[0]+radius < -F(37, 100)
          and min(center[1:]) > radius, 'diagonal signs and radicands')
    variables = [t, u, v]
    shift = dict(zip('tuv', [x+y for x, y in zip(variables, center)]))
    h = [p.sub(**shift) for p in moments.values()]
    J = [[p.get(j, 0) for j in 'tuv'] for p in h[:3]]
    det = determinant(J)
    check(det, 'Jacobian')
    transforms = []
    for i in range(3):
        M = [row.copy() for row in J]
        for j in range(3):
            M[j][i] = h[j]
        transforms.append(variables[i]-determinant(M)/det)
    check(all(len(m) != 1 for p in transforms for m in p), 'Newton linear part')
    # The derivative row sum multiplies each term of degree n by n/r.
    size = max(sum(abs(a)*radius**len(m) for m, a in p.items()) for p in transforms)
    lip = max(sum(len(m)*abs(a)*radius**(len(m)-1) for m, a in p.items())
              for p in transforms)
    residual = sum(abs(a)*radius**len(m) for m, a in (h[3]+F(122, 100000)).items())
    print('det J', float(det), 'size/r', float(size/radius), 'lip', float(lip),
          'B(m9+0.00122)', float(residual))
    check(size/radius < F(244, 10**10) and lip < F(137, 10**12), 'box contraction')
    check(residual < F(1, 10**6), 'ninth moment')
    print('Exact box inequalities and -0.001221 < m9 < -0.001219 OK')


def high_precision(raw):
    # Additional non-certifying diagnostics from #3438 §11. Refine the point
    # before dividing a small profile difference by 10^-54.
    from decimal import Decimal as Dec, localcontext
    def dec(a):
        return Dec(a.numerator)/Dec(a.denominator)

    with localcontext() as ctx:
        ctx.prec = 110
        w = [Dec(s) for s in ('-0.371915526486889559', '1.101752986949363895',
                              '0.699250717861267828')]
        for _ in range(4):
            vals = {'x': Dec(1), 'y': w[0], 'a': w[1].sqrt(), 'b': w[2].sqrt(),
                    'f': Dec(0)}
            def evaluate(h):
                return sum(dec(a)*prod(vals[j] for j in m) for m, a in h.items())
            column = [evaluate(raw[n]) for n in (3, 5, 7)]
            deriv = [[sum(dec(a)*m.count(s)*prod(vals[j] for j in m)/vals[s]
                          for m, a in raw[n].items()) for s in 'yab'] for n in (3, 5, 7)]
            for row in deriv:
                for i, s in enumerate('ab', 1):
                    row[i] /= 2*vals[s]
            den = determinant(deriv)
            for i in range(3):
                tmp = [row.copy() for row in deriv]
                for row, y in zip(tmp, column):
                    row[i] = y
                w[i] -= determinant(tmp)/den
        h, x = Dec('1e-6'), Dec(1)/8
        def experiment(sign):
            X = (sign, sign*w[0], -sign*(1+w[0]), w[1].sqrt(), w[2].sqrt(), 0)
            B = twice_matrix(X)
            lines = []
            for g in ROT:
                v = tuple(dot(SCANS[1], col) for col in zip(*g))
                lines.append(dot(v, [dot(v, row) for row in B])/92)
            return sum(1/(1+(x-h*m)**2) for m in lines)/24, sum(m**9 for m in lines)/24

        first, m9 = experiment(1)
        quotient = abs(first-experiment(-1)[0])/h**9
        check(abs(m9+Dec('0.00122049070871335')) < Dec('5e-18') and
              abs(quotient-Dec('0.00213902527')) < Dec('5e-12'), 'proposal decimals')
        print('Diagnostic m9', format(m9, '.17g'), 'h=1e-6 profile quotient at 1/8',
              format(quotient, '.17g'))



def historical_multiplicities():
    # #3438's auxiliary [136] count. Translate the first form to zero
    # and row reduce differences in Z^5, avoiding nullspace software.
    x, y, a, b, f = map(Poly, 'xyabf')
    forms = [tuple(int(l.get(v, 0)) for v in 'xyabf')
             for l in centers((x, y, -x-y, a, b, f), SCANS[1])]
    diffs = [tuple(x-y for x, y in zip(row, forms[0])) for row in forms[1:]]
    counts = Counter()
    for choice in combinations(diffs, 4):
        rows = list(choice)
        cols = []
        for j in range(5):
            i = len(cols)
            k = next((k for k in range(i, 4) if rows[k][j]), None)
            if k is None:
                continue
            rows[i], rows[k] = rows[k], rows[i]
            for r in range(i+1, 4):
                rows[r] = [x*rows[i][j]-y*rows[r][j] for x, y in zip(rows[r], rows[i])]
            cols.append(j)
        if len(cols) != 4:
            continue
        normal = [int(j not in cols) for j in range(5)]
        for j, row in reversed(list(zip(cols, rows))):
            v = -dot(row, normal)
            normal = [x*row[j] for x in normal]
            normal[j] = v
        check(any(normal) and all(dot(w, normal) == 0 for w in choice), 'flat basis')
        counts[1+sum(dot(v, normal) == 0 for v in diffs)] += 1
    check(counts == {5: 6590, 6: 1670, 8: 595}, 'flat counts')
    print('Historical [136] flat sizes', sorted(counts.items()), 'of', comb(23, 4))


def sign_tests():
    # On a small grid, compare the sign-placement rule to exhaustive distance.
    for n in (2, 3):
        signs = [s for s in product([-1, 1], repeat=n) if prod(s) == 1]
        count = 0
        for pair in product(range(-2, 3), repeat=2*n):
            a, b = pair[:n], pair[n:]
            cost = min(max(abs(x-s*y) for x, y, s in zip(a, b, sig)) for sig in signs)
            magnitudes = max(abs(abs(x)-abs(y)) for x, y in zip(a, b))
            if prod(a)*prod(b) >= 0:
                check(cost == magnitudes, 'free parity')
            else:
                i = min(range(n), key=lambda j: abs(a[j]))
                check(abs(a[i])**n <= abs(prod(a)-prod(b)), 'small component')
                check(cost <= 2*abs(a[i])+magnitudes, 'parity placement')
            count += 1
        print('Even signs on', n, 'coordinates,', count, 'ordered pairs OK')


def constants():
    # Integer numerators at common scale 8*N^2 on the curve u=1/N, h=u^2.
    for n in (4, 16, 64, 256):
        P = (n*n+n, n*n-n, -2*n*n, n*n, n*n, 2*n*n)
        Q = (P[0]+1, P[1]-1, *P[2:])
        minimum = min(norm2(tuple(x-y for x, y in zip(P, transform(Q, g)))) for g in ROT)
        check(minimum == 2, 'simple stratum path')
        u, h = F(1, n), F(1, n*n)
        check(minimum/(8*n*n)**2 == h*h/32, 'orbit metric on path')
        # Uniform second derivative bound 2||P'(u)||_F^2 = 1/16.
        print('r=0,m=1  u=1/%s  h=u^2  lower bound for (d/E)^2' % n,
              (h*h/32)/(h*(u+h/2)/16)**2)


MUTATIONS = ('swap', 'power', 'length', 'cubic', 'axis', 'average', 'common', 'box')


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--pinned-dir', type=Path)
    ap.add_argument('--mutate', choices=MUTATIONS)
    args = ap.parse_args()
    if args.pinned_dir:
        pins(args.pinned_dir)
    m = args.mutate
    if m:
        print('Negative control', m)
    rotations()
    local_tests(m)
    profile_test(m)
    free, matched, raw = polynomial_tests(m)
    if args.pinned_dir and (args.pinned_dir / 'check.py').exists():
        compare_table(args.pinned_dir, matched)
    print('Elimination using the published monomial basis')
    exclusion(matched, m)
    print('Elimination using a second basis chosen by pivot order')
    exclusion(free, m, matched=False)
    enclosure(raw, m)
    high_precision(raw)
    sign_tests()
    constants()
    historical_multiplicities()
    print('PASS independent checks')


if __name__ == '__main__':
    try:
        main()
    except ArithmeticError as error:
        raise SystemExit('FAIL ' + str(error)) from None
