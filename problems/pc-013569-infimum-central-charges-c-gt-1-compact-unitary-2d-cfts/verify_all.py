#!/usr/bin/env python3
"""Finite certificates for PC-13569. No external input, floating point or network.
The analytic arguments and external theorems are specified in proof.md.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations, product, combinations_with_replacement
from math import factorial, isqrt


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def determinant(matrix):
    n = len(matrix)
    ans = Q(0)
    for perm in permutations(range(n)):
        inversions = sum(perm[i] > perm[j] for j in range(n) for i in range(j))
        term = (-1)**inversions
        for i, j in enumerate(perm):
            term *= matrix[i][j]
        ans += term
    return ans


def solve_norm(gram, v):
    # v^T G^{-1} v by the Schur complement
    return -determinant([row+[x] for row, x in zip(gram, v)] + [v+[0]]) / determinant(gram)


def vir(c, h):
    """Inner products of ordered words L_-a L_-b ... |h>. No PBW sorting needed."""
    @lru_cache(None)
    def act(n, word):
        if not word:
            return ()
        m, tail = word[0], word[1:]
        out = [((m,)+w, x) for w, x in act(n, tail)]
        if n < m:
            out.append(((m-n,)+tail, Q(n+m)))
        elif n == m:
            out.append((tail, 2*n*(h+sum(tail))+Q(n**3-n, 12)*c))
        else:
            out.extend((w, (n+m)*x) for w, x in act(n-m, tail))
        return tuple(out)

    @lru_cache(None)
    def inner(left, right):
        if not left:
            return Q(int(not right))
        return sum((x*inner(left[1:], w) for w, x in act(left[0], right)), Q(0))
    return act, inner


def gram(words, c, h):
    _, inner = vir(c, h)
    return [[inner(i, j) for j in words] for i in words]


def vacuum_det(mutation):
    words = [(6,), (4, 2), (3, 3), (2, 2, 2)]
    # Degree at most sum of the word lengths, by central contractions.
    ratio = None
    for c in range(1, 10):
        value = determinant(gram(words, c, 0))
        base = c**4 * (2*c-(2 if mutation == 'coset' else 1)) * (5*c+22)**2 * (7*c+68)
        if ratio is None:
            check(base > 0, 'vacuum determinant')
            ratio = value / base
        check(value == ratio*base and ratio > 0, 'vacuum determinant')
    return ratio


def ward(word, h, j, k):
    # Excitation of the ket h, inserted primary j at 1 and bra k at infinity
    value = Q(1)
    level = 0
    for n in reversed(word):
        value *= h+level+n*j-k
        level += n
    return value


def vector(h, mutation=''):
    return {(1, 1, 1): 1, (2, 1): -2*(h+1),
            (3,): h*(h+1)+(mutation == 'quasiprimary')}


def quasi_ward(h, j, k):
    return sum(a*ward(w, h, j, k) for w, a in vector(h).items())


def derivative(samples, degree):
    # Exact derivative at 0 by Lagrange interpolation on 0,..,degree
    ans = Q(0)
    for i in range(degree+1):
        for a in range(degree+1):
            if a == i:
                continue
            term = samples[i] / Q(i-a)
            for b in range(degree+1):
                if b != i and b != a:
                    term *= Q(-b, i-b)
            ans += term
    return ans


def descendants(mutation):
    # Separate degree bounds h<=7, c<=3 for the squared norm.
    for h, c in product(range(8), range(4)):
        act, inner = vir(c, h)
        v = vector(h, mutation)
        l1 = {}
        for w, a in v.items():
            for u, b in act(1, w):
                l1[u] = l1.get(u, 0)+a*b
        check(not any(l1.values()), 'L1 condition')
        norm = sum(a*b*inner(w, u) for w, a in v.items() for u, b in v.items())
        expected = h*(h+1)*(h+2)*(6*(h-1)**2+2*(h+1)*(c-1))
        check(norm == expected + (mutation == 'norm')*h, 'level-three norm')
    # F has degree <=3 separately. Check the exchange zero as an identity.
    for h, j in product(range(4), repeat=2):
        check(quasi_ward(h, j, j) == 0, 'odd level')
    for k, goal in [(1, (0, -3, 3)), (4, (12, 24, -12))]:
        check(quasi_ward(1, 1, k) == 0, 'fusion zero')
        grad = []
        for index in range(3):
            seq = []
            for shift in range(4):
                args = [1, 1, k]
                args[index] += shift
                seq.append(quasi_ward(*args))
            grad.append(derivative(seq, 3))
        check(tuple(grad) == goal, 'Ward gradients')
    return True


def thermal(mutation):
    # Only the elementary rational bounds 3 < pi < 22/7 are used.
    lower_exp = lambda x: sum(Q(x)**i/factorial(i) for i in range(15))
    check(lower_exp(5) > 140 and lower_exp(6) > 400, 'exponential series')
    a = Q(1, 100)
    mean = a+Q(1, 12)+Q(2, 399)
    check(mean < Q(1, 10), 'thermal moment')
    check(Q(6, 7)**2 < Q(3, 4), 'fundamental domain')
    x = Q(44, 7)*a/6
    check(Q(7, 6)/(1-x)*Q(400, 399)**2 < Q(6, 5), 'S upper estimate')
    check(Q(9, 10)*(1-x)*Q(139, 140)**2 > Q(87, 100), 'low strip scalars')
    check(Q(141, 139)**2 < Q(26, 25), 'phase cost')
    check(Q(87, 100)-Q(26, 25)*Q(33, 100) > Q(1, 2), 'low strip sign')
    check(1/(1-Q(44, 7)*a) < Q(11, 10), 'vacuum upper bound')
    b = Q(93, 100)
    check(1-Q(44, 7)*a > b, 'S scalar factor')
    check(b*(Q(9, 10)-Q(11, 320)) > Q(4, 5), 'vacuum split')
    check(6*(1-a)-Q(12, 399) > 1, 'tail decay')
    check(Q(4, 5)-(1+Q(26, 25))/10 > Q(1, 2), 'high strip sign')
    check(Q(1, 4)*(1-Q(2, 4))-Q(22, 320) > Q(1, 20), 'horocycle')
    check(lower_exp(Q(9, 2)) > 89, 'tail series')
    tail = 8/(1-Q(44, 7)*a/2)*Q(401, 400)**2/89
    check(tail < Q(1, 10), 'high energy tail')
    d = 24 if mutation == 'count' else 32
    check(Q(9, 10)**2*d**2 > 2*20**2, 'scalar count')
    return True


def circle(mutation):
    # Radius squared R^2=n/m; enumerate mn=s and R>=1.
    def radii(s):
        return {Q(s, m*m) for m in range(1, isqrt(s)+1) if s % m == 0}
    for p in (2, 3, 5, 7):
        check(radii(p*p) == {1, p*p}, 'prime square')
    check(radii(1) == {1} and radii(4) == {1, 4}, 'axis shells')
    check(1 not in radii(2) | radii(3), 'self-dual shells')
    # A is R=1, B is R=2, C denotes any other R>1.
    left = []
    for pair in combinations_with_replacement('ABC', 2):
        rank = 1+pair.count('A')
        slots = pair.count('A')+pair.count('B')
        if rank == 2 or slots < (0 if mutation == 'shell' else 1):
            continue
        left.append((''.join(pair), rank, slots))
    check(left == [('AA', 3, 2), ('BB', 1, 2), ('BC', 1, 1)], 'circle selection')
    return True


def shells(mutation):
    two = solve_norm(gram([(2,)], 1, 0), [ward((2,), 0, 1, 1)])
    check(two == 2, 'stress projection')
    vac4 = [(4,), (2, 2)]
    v = [ward(w, 0, 1, 1) for w in vac4]
    g = gram(vac4, 1, 0)
    check(g == [[5, 3], [3, Q(9, 2)]] and v == [3, 3], 'vacuum Gram')
    norm = solve_norm(g, v)
    check(norm == Q(7, 3), 'vacuum level four')
    same = 3-norm
    other = two-norm
    matrix = [[same if i == j else other for j in range(3)] for i in range(3)]
    check(determinant(matrix) == 0 and same**2-other**2 == Q(1, 3), 'rank two')
    # The nondegenerate L_-1 descendants in the three current modules
    ordinary = [(1, 1, 1), (1, 2)]
    proj = solve_norm(gram(ordinary, 1, 1), [ward(w, 1, 1, 1) for w in ordinary])
    check(proj == Q(5, 4), 'regular descendants')
    mixed = 3-(1 if mutation == 'mixed' else two)*proj
    check(mixed == Q(1, 2), 'mixed level four')
    check(two*3**2/mixed == 36 and Q(24, 36) == Q(2, 3), 'splitting law')
    return True


def regular(mutation):
    # R=2, P=m+n/4, Pbar=m-n/4. The cut implies |m|<=2, |n|<=8.
    pts = {(Q(m)+Q(n, 4), Q(m)-Q(n, 4))
           for m in range(-2, 3) for n in range(-8, 9)}
    check({(p, q) for p, q in pts if p*p == q*q == 1}
          == set(product([-1, 1], repeat=2)), 'scalar charges')
    check({p for p, q in pts if q == 0 and 0 < p*p <= 4} == {-2, 2}, 'chiral charges')
    # u,v are squared moduli of conjugate pairs, 2u+2v<=1.
    # Squared charge projection = 8uv. Check the polynomial remainder.
    for u, v in product(range(3), repeat=2):
        check(2*(u+v)**2-8*u*v == 2*(u-v)**2, 'charge extremum')
    ratio = 23 if mutation == 'charge' else 24
    check(Q(ratio**2, 36)*Q(1, 2) == 8, 'charged current saturation')
    check(Q(2)*2 == 2**2, 'marginal splitting')
    return True


def verify(mutation=''):
    ratio = vacuum_det(mutation)
    check(ratio == Q(3, 4), 'determinant constant')
    descendants(mutation)
    thermal(mutation)
    circle(mutation)
    shells(mutation)
    regular(mutation)


def main():
    verify()
    print('PC-13569 | Partial Result | exact finite checks')
    print('PASS Virasoro vacuum level 6 determinant and coset sign')
    print('PASS level 3 quasiprimary, norm, exchange zero, Ward gradients')
    print('PASS thermal inequalities and scalar-count constant 1/32')
    print('PASS circle shells and multiplicities: AA, BB, BC')
    print('PASS stress 2, vacuum 7/3, ordinary 5/4, residual 1/2')
    print('PASS three-current splitting coefficient 2/3')
    print('PASS conditional radius-two charge bound and saturation')
    controls = [('coset', 'vacuum determinant'), ('quasiprimary', 'L1 condition'),
                ('norm', 'level-three norm'), ('count', 'scalar count'),
                ('shell', 'circle selection'), ('mixed', 'mixed level four'),
                ('charge', 'charged current saturation')]
    for name, reason in controls:
        try:
            verify(name)
        except ArithmeticError as err:
            check(str(err) == reason, 'unexpected rejection '+name)
            print('REJECT '+name+' | '+reason)
        else:
            raise ArithmeticError('mutation survived: '+name)
    print('PASS all 7 mutations rejected for the specified reasons')
    print('Analytic arguments and dependencies are in proof.md. c_* remains open.')


if __name__ == '__main__':
    main()
