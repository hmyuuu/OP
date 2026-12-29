#!/usr/bin/env python3
"""Exact finite certificates for PC-3716. Python standard library, no I/O except stdout."""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, permutations, product
from math import factorial, prod, comb


def check(ok, message):
    if not ok:
        raise AssertionError(message)


def rank(rows):
    basis = {}
    for row in rows:
        v = list(map(F, row))
        for i in range(len(v)):
            if not v[i]:
                continue
            if i not in basis:
                basis[i] = [x/v[i] for x in v]
                break
            v = [x-v[i]*y for x, y in zip(v, basis[i])]
    return len(basis)


def mat(n, f):
    return tuple(tuple(f(i, j) for j in range(n)) for i in range(n))


def flat(A):
    return tuple(t for r in A for t in r)


def diag(v):
    return mat(len(v), lambda i, j: v[i] if i == j else 0)


def unit(n, i):
    return tuple(int(a == i) for a in range(n))


def sym(n, i, j):
    return mat(n, lambda a, b: int((a, b) in ((i, j), (j, i))))


def add(A, B, c=1):
    return mat(len(A), lambda i, j: A[i][j]+c*B[i][j])


def scale(c, A):
    return tuple(tuple(c*x for x in r) for r in A)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def ip(A, B):
    return dot(flat(A), flat(B))


def mv(A, v):
    return tuple(dot(r, v) for r in A)


def mul(A, B):
    return tuple(tuple(dot(r, c) for c in zip(*B)) for r in A)


def congr(g, A):
    return mul(mul(g, A), tuple(zip(*g)))


V = tuple(range(4))
edges = list(combinations(V, 2))
pairs = [(0, 5), (1, 4), (2, 3)]
I = diag([1]*6)
star = add(add(sym(6, 0, 5), sym(6, 1, 4), -1), sym(6, 2, 3))


def wedge(x, y):
    return tuple(x[i]*y[j]-x[j]*y[i] for i, j in edges)


def exterior(g):
    cols = list(zip(*g))
    return tuple(zip(*(wedge(cols[i], cols[j]) for i, j in edges)))


def induced(S):
    cols = list(zip(*S))
    def entry(a, b):
        i, j = edges[b]
        return wedge(cols[i], unit(4, j))[a]+wedge(unit(4, i), cols[j])[a]
    return mat(6, entry)


def matching(i):
    return diag([int(j in pairs[i]) for j in range(6)])


def overlap(i, j, k):
    a, b = [edges.index(tuple(sorted((x,k)))) for x in (i,j)]
    return scale(1 if (i-k)*(j-k)>0 else -1, sym(6, a, b))


def mixed(i, j):
    k, l = sorted(set(V)-{i,j})
    return add(overlap(i, j, k), overlap(i, j, l), -1)


R = dict(D=[add(sym(4, i, i), sym(4, 3, 3), -1) for i in range(3)],
         P=[sym(4, i, j) for i, j in edges])
W = dict(A=[add(matching(i), matching(2), -1) for i in range(2)],
         B=[mixed(i, j) for i, j in edges],
         C=[add(scale((-1)**i, sym(6, *pairs[i])), sym(6, *pairs[2]), -1)
            for i in range(2)])
blocks = {'S':[I], 'Q':[star], **{b:list(map(induced,r)) for b,r in R.items()}, **W}
generic = (1,2,3,4)


def electric(M, x):
    a = [wedge(x, unit(4, i)) for i in V]
    return mat(4, lambda i, j: dot(a[i], mv(M, a[j])))


def templates(b, c, i, j, x):
    # Homogeneous column rescalings remove all square roots at u=x/|x|.
    d = dot(x,x)
    if b == 'S' and c in R:
        return [dot(x, mv(R[c][j], x))]
    if b in R and c in R:
        U, T = R[b][i], R[c][j]
        return [ip(U,T), dot(mv(U,x),mv(T,x)), dot(x,mv(U,x))*dot(x,mv(T,x))]
    if b in R and c in W:
        return [ip(R[b][i],electric(W[c][j], x))]
    if b in W and c in W:
        g = mat(4,lambda a,k: d*int(a==k)-2*x[a]*x[k])
        return [ip(W[b][i],W[c][j]),ip(W[b][i],congr(exterior(g),W[c][j]))]
    return [int(b == c)]


def slots(b,c):
    return [(i,j) for i in range(len(blocks[b])) for j in range(len(blocks[c]))
            if b != c or i <= j]


def select(b, c, x):
    rows, idx = [], []
    for i,j in slots(b,c):
        row = templates(b,c,i,j,x)
        if rank(rows+[row]) > len(rows):
            rows.append(row)
            idx.append((i+1,j+1))
    return idx


# The printed table in the proof, using one-based component indices.
table = {
    'SS':'11', 'SD':'11', 'SP':'11', 'QQ':'11',
    'DD':'11 12 13', 'DP':'11 13', 'DA':'11', 'DB':'11',
    'PP':'11 12 14', 'PA':'11', 'PB':'11', 'PC':'11',
    'AA':'11 12', 'AB':'11', 'AC':'12', 'BB':'11 12',
    'BC':'11', 'CC':'11 12'
}


def group_check(star_input=star):
    mats = [M for b in blocks.values() for M in b]
    check(rank([flat(M) for M in mats]) == 21, 'basis')
    check(mul(star_input,star_input)==I and all(ip(star_input,M)==0 for M in mats
                                                if M != star), 'Hodge star')
    for b,c in combinations(blocks,2):
        check(all(ip(M,N)==0 for M in blocks[b] for N in blocks[c]),'orthogonality')
    # Adjacent swaps and one sign-change generate the group.
    gens = [diag([-1,1,1,1])]
    for i in range(3):
        P = list(V)
        P[i], P[i+1] = P[i+1], P[i]
        gens.append(tuple(unit(4, a) for a in P))
    for g in gens:
        U = exterior(g)
        for mats_b in blocks.values():
            both = mats_b + [congr(U, M) for M in mats_b]
            check(rank(list(map(flat,both))) == len(mats_b), 'H-invariance')
    n = norm = 0
    for P in permutations(V):
        for signs in product((-1,1), repeat=4):
            g = mat(4, lambda a,b: signs[a]*int(P[a]==b))
            U = exterior(g)
            tr = sum(U[i][i] for i in range(6))
            tr2 = sum(U[i][j]*U[j][i] for i in range(6) for j in range(6))
            chi = F(tr**2 + tr2, 2)
            norm += chi**2
            n += 1
    check(n==384 and norm==7*n, 'commutant dimension')
    # Restrict to e4 stabilizer: electric and odd parts have dimension 5 each.
    g = exterior(diag([1,1,1,-1]))
    weyl = sum(W.values(), [])
    for sign in (-1,1):
        eig = [add(M,congr(g,M),sign) for M in weyl]
        check(rank(list(map(flat,eig)))==5, 'reflection splitting')
        E = [electric(M,unit(4,3)) for M in eig]
        check(rank(list(map(flat,E)))==(5 if sign==1 else 0), 'electric map')


def geometry_check(x=generic, chosen=table):
    total = 0
    for b,c in combinations_with_replacement(blocks,2):
        a = [(int(i),int(j)) for i,j in chosen.get(b+c,'').split()]
        check(select(b,c,x)==a,'pivot list '+b+c)
        rows = [templates(b,c,i-1,j-1,x) for i,j in a]
        check(rank(rows)==len(a),'pivot rank '+b+c)
        total += len(a)
    check(total==26, 'total rank')
    # The DC entry is quadratic. Basis vectors and their sums suffice by polarization.
    for i,j in combinations_with_replacement(V,2):
        y = tuple(a+b for a,b in zip(unit(4,i),unit(4,j)))
        for a,b in slots('D','C'):
            check(templates('D','C',a,b,y)==[0], 'DC vanishing')


def angular_check(K=(3,-48,80)):
    def moment(k):
        return F(comb(2*k,k), (k+1)*4**k)
    for r in range(3):
        check(sum(c*moment(r+k) for k,c in enumerate(K))==1,'angular reproduction')


def determinant(A):
    if not A:
        return 1
    return sum((-1)**i*v*determinant([r[:i]+r[i+1:] for r in A[1:]])
               for i,v in enumerate(A[0]))


def calibration_check(coeff=5):
    def normalized(bc, i, j, powers):
        raw = templates(*bc, i-1, j-1, generic)
        check(len(raw)==len(powers), 'column count')
        return [F(v,30**k) for v,k in zip(raw,powers)]
    D = [normalized('DD',1,j,[0,1,2]) for j in (1,2,3)]
    A = [normalized('AA',1,j,[0,4]) for j in (1,2)]
    check(determinant(D)==F(-1,24) and determinant(A)==F(-128,25),'calibration pivots')
    check(mul([[-2,F(2,5),F(18,5)]], D)==((0,1,0),), 'b extractor')
    check(mul([[F(25,64),F(-25,32)]], A)==((0,1),), 'e extractor')
    check(normalized('SD',1,1,[1])==[F(-1,2)] and
          normalized('DA',1,1,[1])==[F(-2,3)],'mixed entries')
    DP = [normalized('DP',i,1,[0,1,2]) for i in (1,2)]
    check(mul([[4,-coeff]],DP)==((0,F(-1,15),0),),'DP calibration')
    check(normalized('AB',1,1,[0,4])==[0,F(8,25)] and
          normalized('AC',1,2,[0,4])==[0,F(32,25)],'Weyl calibration')


def moment_check(weights=(F(1,3),F(2,3))):
    # A finite positive shift kernel on a nonnegative energy spectrum.
    atoms = [F(1,k) for k in (1,2,3,5,7)]
    lap = [weights[0]+weights[1]*a for a in atoms]
    check(all(v>0 for v in lap), 'invisible spectral atom')
    M = [[a**k*w for a,w in zip(atoms,lap)] for k in range(5)]
    check(determinant(M)==prod(lap)*prod(b-a for a,b in combinations(atoms,2)),
          'shifted Vandermonde')


def contour_check(m_factor=6, precision=50, radius=F(63,64), lam=4):
    h, rho, x, y = F(1,32), F(23,32), F(1,2), F(1,2)
    check((1-x)**2 + y*y < rho*rho and rho < radius < 1,'disk fit')
    q = (rho+h)/(radius-h)
    check(radius/(radius-rho)<=4 and q**m_factor < F(1,4),'contour remainder')
    # A choice of m+1 grid sites among 2m+1 has minimum spacing h/m.
    check(2*3*(rho+h)/h < 2**8, 'Lagrange amplification')
    check(precision-8*m_factor>=2,'noise exponent')
    check(lam*x**3==F(1,2) and lam*(x**3-3*x*y*y)<=-1,'cubic tail')
    # 5/2 < e < 3 by its factorial series. Bound the series from n=3
    # using successive ratios <=1/4, and also retain the n=3 term below.
    s2 = sum(F(1,factorial(n)) for n in range(3))
    check(s2+F(1,6)>F(5,2) and s2+F(1,6)/(1-F(1,4))<3,'exp bounds')
    check(3*F(1,4)**2 < F(1,2)**2 and F(2,5)<F(1,2),'summable factors')


def interpolation_check():
    # Exhaust all half-plus-one subsets in the first normalized window.
    m = 6
    grid = [1+F(i-m,32*m) for i in range(2*m+1)]
    count = 0
    for X in combinations(grid,m+1):
        den = [prod(t-s for s in X if s!=t) for t in X]
        for j,d in enumerate(den):
            check(abs(d)>=F(factorial(j)*factorial(m-j),(32*m)**m),'spacing')
        # Leading coefficients of Lagrange interpolation on monomials.
        for k in range(m+1):
            check(sum(t**k/d for t,d in zip(X,den))==int(k==m),'Lagrange reproduction')
        count += 1
    check(count==1716,'subset count')


def reject(label, test, reason):
    try:
        test()
    except AssertionError as err:
        check(str(err)==reason,'wrong rejection '+label)
        print('REJECT',label,'|',reason)
        return
    raise AssertionError('accepted negative control '+label)


def main():
    group_check()
    print('PASS 384 signed permutations | rank 21 | commutant 7 | Weyl 5+5')
    geometry_check()
    print('PASS single direction (1,2,3,4) | rank 26 | DC zero by polarization')
    for b,entries in table.items():
        print(' ',b,entries)
    calibration_check()
    print('PASS 9 radial entries + 3 calibrations | DD det -1/24 | AA det -128/25')
    angular_check()
    moment_check()
    print('PASS angular moments 0,2,4 | positive shift and 5-atom determinant')
    contour_check()
    interpolation_check()
    print('PASS rational contour bounds | all 1716 first-window subsets')
    reject('Hodge sign',lambda:group_check(add(star,sym(6,1,4),2)), 'Hodge star')
    reject('axis',lambda:geometry_check((0,0,0,1)), 'pivot list SP')
    reject('missing pair',lambda:geometry_check(chosen=dict(table,DD='11 12')), 'pivot list DD')
    reject('wrong angular coefficient',lambda:angular_check((3,-48,79)), 'angular reproduction')
    reject('signed shift',lambda:moment_check((1,-1)), 'invisible spectral atom')
    reject('short grid',lambda:contour_check(m_factor=5), 'contour remainder')
    reject('loose tolerance',lambda:contour_check(precision=49), 'noise exponent')
    reject('small disk',lambda:contour_check(radius=F(2,3)), 'disk fit')
    reject('wrong cubic sign',lambda:contour_check(lam=-4), 'cubic tail')
    reject('uncancelled quadratic',lambda:calibration_check(4), 'DP calibration')
    print('PASS 10 negative controls | finite certificates only')


if __name__ == '__main__':
    main()
