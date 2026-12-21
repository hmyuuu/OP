#!/usr/bin/env python3
"""PC-141 / YM-D5. Standalone integer and rational structural checks."""
import sys
if not __debug__ or sys.flags.optimize:
    raise SystemExit("REFUSED: run without -O or -OO")

import os
for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS",
                 "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[variable] = "1"

from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product, permutations
from math import prod
from collections import Counter


class Failure(Exception):
    pass


def check(value, label):
    if not value:
        raise Failure(label)


negative = []


def reject(name, label, operation):
    try:
        operation()
    except Failure as exc:
        if str(exc) != label:
            raise
        negative.append(name)
        print("  REJECTED", name, "->", label)
        return
    raise Failure("mutation survived: " + name)


def transpose(a):
    return list(map(list, zip(*a)))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def matmul(a, b):
    cols = transpose(b)
    return [[dot(x, y) for y in cols] for x in a]


def add(a, b, sign=1):
    return [[x+sign*y for x, y in zip(u, v)] for u, v in zip(a, b)]


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def eliminate(matrix, invert=False):
    a = [list(map(Q, row)) for row in matrix]
    n = len(a)
    width = len(a[0])
    if invert:
        check(n == width, "square inverse")
        for row, e in zip(a, identity(n)):
            row += e
    k = 0
    for j in range(width):
        pick = next((i for i in range(k, n) if a[i][j]), None)
        if pick is None:
            continue
        a[k], a[pick] = a[pick], a[k]
        pivot = a[k][j]
        a[k] = [v/pivot for v in a[k]]
        for i, row in enumerate(a):
            if i != k and row[j]:
                a[i] = [v-row[j]*w for v, w in zip(row, a[k])]
        k += 1
        if k == n:
            break
    if invert:
        check(k == n, "invertible")
        return [row[n:] for row in a]
    return k


rays = range(6)
edges = [(i,j) for i,j in combinations(rays, 2) if i//2 != j//2]
all_edges = tuple(range(12))
incidence = [[int(i == a)-int(i == b) for i in rays] for a,b in edges]


def connected_rank(indices):
    vertices = set(rays)
    components = 0
    while vertices:
        components += 1
        seen = {vertices.pop()}
        for _ in rays:
            for e in indices:
                i, j = edges[e]
                if i in seen or j in seen:
                    seen.update([i, j])
        vertices -= seen
    return 6-components


def graph_checks():
    check(len(edges) == 12, "octahedral edge count")
    ranks = {}
    profile = []
    for length in range(1, 13):
        current = []
        for subset in combinations(all_edges, length):
            rank = connected_rank(subset)
            if length == 5:
                check(rank == eliminate([incidence[i][:5] for i in subset]),
                      "reduced incidence")
            ranks[subset] = rank
            current.append(rank)
        profile.append(min(current))
    check(profile == [1,2,2,3,3,4,4,4,5,5,5,5], "prefix ranks")
    data = Counter()
    for omit in combinations(all_edges, 2):
        left = [i for i in all_edges if i not in omit]
        count = 0
        for first in combinations(left, 5):
            second = tuple(i for i in left if i not in first)
            if ranks[first] == ranks[second] == 5:
                count += 1
        check(count > 0 and count % 2 == 0, "two trees")
        data[count//2] += 1
    check(sum(data.values()) == 66, "omitted pairs")
    print("  all", len(ranks), "nonempty subgraphs, rank minima", profile)
    print("  unordered tree splits -> number of omitted pairs", sorted(data.items()))
    # Coordinates of exterior links, indexed independently of graph ranks.
    def ray(i):
        return tuple((1-2*(i%2))*int(i//2 == j) for j in range(3))
    outer = set()
    for i, j in edges:
        a, b = ray(i), ray(j)
        c = tuple(x+y for x,y in zip(a,b))
        outer.update((tuple(sorted([a,c])), tuple(sorted([b,c]))))
    check(len(outer) == 24, "distinct exterior links")
    p = Q(27,14)
    check(2/p-1 == Q(1,27) and 3*(1-1/p) == Q(13,9), "Young exponents")
    check(15*(1-Q(1,27)) == 10*Q(13,9), "ball exponent")

    def savings(weight, fixed=1, second=10):
        return [weight*Q(5,2)*r+(1-weight)*Q(13,9)*min(k,second)-k+fixed
                for k,r in enumerate(profile, 1)]
    exps = savings(Q(2,3))
    check(min(exps) == exps[0] == exps[-1] == Q(58,27), "tail exponent")
    check(Q(21,20) < Q(17,16) and 2*Q(17,16) < min(exps), "inverse moments")
    check(Q(17,8)*(1-Q(1,17)) == 2, "cutoff decay")
    print("  net savings", " ".join(map(str, exps)))
    reject("single tree only", "inverse moments",
           lambda: check(min(savings(1)) > Q(17,8), "inverse moments"))
    reject("do not fix a largest coordinate", "tail exponent",
           lambda: check(min(savings(Q(2,3), 0)) >= Q(58,27), "tail exponent"))
    reject("use just nine independent edges", "inverse moments",
           lambda: check(min(savings(Q(2,3), second=9)) > Q(17,8), "inverse moments"))
    reject("assume a square-integrable inverse-square pole", "inverse moments",
           lambda: check(min(exps) > 4, "inverse moments"))


def mul(q, p):
    a,b,c,d = q
    e,f,g,h = p
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def adj(q):
    return (q[0], -q[1], -q[2], -q[3])


def unit(v):
    r = dot(v,v)
    return ((1-r)/(1+r),) + tuple(2*x/(1+r) for x in v)


def rational_point(i):
    return unit([Q(((i+3)**(j+2)+11*i+7*j) % 23-11, 13) for j in range(3)])


def row_matrix(vectors):
    return [[s*v for s in row for v in vec] for row,vec in zip(incidence,vectors)]


def derivative_of_inverse(d, e):
    dt = transpose(d)
    gram = eliminate(matmul(d, dt), True)
    plus = matmul(dt, gram)
    proj = add(identity(18), matmul(plus, d), -1)
    term1 = matmul(matmul(plus, e), plus)
    term2 = matmul(matmul(proj, transpose(e)), gram)
    derivative = add(term2, term1, -1)
    # Independently differentiate the two factors in D^t (DD^t)^(-1).
    change = add(matmul(e,dt), matmul(d,transpose(e)))
    dgram = matmul(matmul(gram, change), gram)
    direct = add(matmul(transpose(e), gram), matmul(dt,dgram), -1)
    check(derivative == direct, "pseudoinverse derivative")
    check(add(matmul(d,derivative),matmul(e,plus)) == [[0]*12 for _ in range(12)],
          "differentiated right inverse")
    reject("omit the moving row space", "pseudoinverse derivative",
           lambda: check(add([[0]*12 for _ in range(18)],term1,-1) == direct,
                         "pseudoinverse derivative"))
    return plus


def su2_check():
    links = [rational_point(i+1) for i in rays]
    corners = [mul(rational_point(i+9), rational_point(i+25)) for i in all_edges]
    loops = [mul(mul(links[i], c), adj(links[j])) for (i,j),c in zip(edges,corners)]
    scale = 3
    d = row_matrix([[scale*x for x in q[1:]] for q in loops])
    check(eliminate(d) == 12, "full rank")
    e = row_matrix([[Q((3*i+7*j)%11,7) for j in range(3)] for i in all_edges])
    plus = derivative_of_inverse(d,e)
    check(matmul(d, plus) == identity(12), "right inverse")
    for u in range(3):
        check(all(sum(row[u::3]) == 0 for row in d), "site gauge directions")
    # Differentiate the actual product of the four links, including the
    # inverse of the second ray. All 12 target directions are checked.
    def actual_column(k, flip=False):
        col = [row[k]/scale for row in plus]
        x = [(Q(0),)+tuple(col[3*i:3*i+3]) for i in rays]
        du = [mul(v,u) for v,u in zip(x, links)]
        values = []
        for (i,j), c in zip(edges,corners):
            da = mul(mul(du[i], c), adj(links[j]))[0]
            db = mul(mul(links[i], c), adj(du[j]))[0]
            values.append(-scale**2*(da+(-db if flip else db)))
        return values
    for k in all_edges:
        check(actual_column(k) == identity(12)[k], "one-face change")
    g = rational_point(64)
    rotated = [mul(mul(g,u),adj(g)) for u in loops]
    other = row_matrix([[scale*x for x in q[1:]] for q in rotated])
    check(matmul(other,transpose(other)) == matmul(d,transpose(d)), "gauge rotation")
    reject("reverse sign on the inverse ray", "one-face change",
           lambda: check(actual_column(0, True) == identity(12)[0], "one-face change"))
    flat = row_matrix([(Q(1),Q(0),Q(0))]*12)
    reject("invert a collinear star", "full rank",
           lambda: check(eliminate(flat) == 12, "full rank"))
    print("  rational SU(2) star rank 12, 144 face variations, derivative and gauge covariance")


xyz = range(3)
pairs = list(combinations_with_replacement(xyz, 2))


def eps(i,j,k):
    if len({i,j,k}) != 3:
        return 0
    return 1 if (i,j,k) in ((0,1,2),(1,2,0),(2,0,1)) else -1


def shifted(x,i,s=1):
    return tuple(v+s*int(j==i) for j,v in enumerate(x))


def scalar_ward():
    n = 13
    a = Q(2,7)
    beta = Q(11,3)
    phi = [Q((7*i*i+3*i+2)%19,5) for i in range(n)]
    f = [((i+2)**3 % 23)-10 for i in range(n)]
    g = [((3*i+1)**2 % 11)-3 for i in range(n)]
    v = [((i+5)**2 % 17)-6 for i in range(n)]
    def diff(w):
        return [(w[(i+1)%n]-w[i-1])/(2*a) for i in range(n)]
    def energy(test):
        return dot(test,[x-Q(5,4) for x in phi])/(a*beta)
    def deriv(test):
        return diff([x*y for x,y in zip(test,v)])
    response = sum(v[i]*diff(phi)[i]*(2*energy(f)*energy(g)*f[i]+energy(f)**2*g[i])
                   for i in range(n))/(a*beta)
    rhs = -2*energy(deriv(f))*energy(f)*energy(g)-energy(f)**2*energy(deriv(g))
    check(response == rhs != 0, "translated product")
    wrong = lambda test: [x*y for x,y in zip(diff(test),v)]
    bad = -2*energy(wrong(f))*energy(f)*energy(g)-energy(f)**2*energy(wrong(g))
    reject("differentiate only the scalar smearing", "translated product",
           lambda: check(bad == response, "translated product"))
    reject("omit a repeated scalar", "translated product",
           lambda: check(rhs+energy(deriv(f))*energy(f)*energy(g) == response,
                         "translated product"))
    print("  centered scalar identity for a repeated word and varying vector test")


def jets():
    ranks = []
    for order in range(3):
        src = [(i,j,t) for i,j in pairs
               for t in combinations_with_replacement(xyz,order)]
        target = [(j,t) for j in xyz
                  for t in combinations_with_replacement(xyz,order+1)]
        # Differential monomials acting on a point mass.
        d = [[0]*len(src) for _ in target]
        for k,(i,j,t) in enumerate(src):
            d[target.index((j,tuple(sorted(t+(i,)))))][k] += 1
            if i != j:
                d[target.index((i,tuple(sorted(t+(j,)))))][k] += 1
        r = eliminate(d)
        ranks.append((len(src),len(target),r))
    check(ranks == [(6,9,6),(18,18,18),(36,30,30)], "symmetric jets")
    h = [[0]*6 for _ in src]
    for row,(i,j,t) in enumerate(src):
        for col,(b0,d0) in enumerate(pairs):
            for a,b,c,d0i in product(xyz,repeat=4):
                if tuple(sorted((a,c))) == t and tuple(sorted((b,d0i))) == (b0,d0):
                    h[row][col] += eps(i,a,b)*eps(j,c,d0i)
    check(eliminate(h) == 6 and matmul(d,h) == [[0]*6 for _ in target],
          "double curl kernel")
    reject("allow a conserved first-derivative ambiguity", "symmetric jets",
           lambda: check(ranks[1][2] < ranks[1][0], "symmetric jets"))
    h[0][0] += 1
    reject("add an unconserved second-derivative term", "double curl kernel",
           lambda: check(matmul(d,h) == [[0]*6 for _ in target], "double curl kernel"))
    print("  jet dimensions (domain, target, rank)", ranks, "double curls 6")


def shell():
    # Work with centered differences of mesh one and a compact shell.
    points = list(product(range(-3,4),repeat=3))
    def chi(x):
        if max(map(abs,x)) > 2:
            return Q(0)
        if max(map(abs,x)) <= 1:
            return Q(1)
        return Q((4*x[1]-3*x[0]+x[2]) % 11,13)
    def base(x,i,j):
        i,j = sorted((i,j))
        return ((1+i+3*j)*(2+x[0]**2+5*x[1]+7*x[2]**3)
                +3*(i+1)*x[j]+2*x[0]*x[1]*x[2]) % 19
    def diff(func,x,i):
        return Q(func(shifted(x,i))-func(shifted(x,i,-1)),2)
    def adj_tensor(x,i,j):
        return base(x,i,j)-int(i==j)*Q(sum(base(x,k,k) for k in xyz),2)
    def curl(x,c,k):
        return sum(eps(c,b,i)*diff(lambda y: adj_tensor(y,i,k),x,b)
                   for b,i in permutations(xyz,2) if eps(c,b,i))
    left = [Q(0)]*3
    main = [Q(0)]*3
    correction = [Q(0)]*3
    for x in points:
        grad = [diff(chi,x,i) for i in xyz]
        avg = [Q(chi(shifted(x,i))+chi(shifted(x,i,-1)),2)-chi(x) for i in xyz]
        if not any(grad+avg):
            continue
        cv = [[curl(x,c,k) for k in xyz] for c in xyz]
        for j in xyz:
            left[j] += sum(base(x,i,j)*grad[i] for i in xyz)
            for c,k in product(xyz, repeat=2):
                main[j] -= cv[c][k]*grad[c]*sum(eps(j,k,d)*x[d] for d in xyz)
                correction[j] -= cv[c][k]*eps(j,k,c)*avg[c]
    rhs = [x+y for x,y in zip(main,correction)]
    check(left == rhs and any(left), "shell flux")
    reject("omit central-difference correction", "shell flux",
           lambda: check(left == main, "shell flux"))
    print("  compact shell readings", " ".join(map(str,left)))

    def hess(x,i,j):
        return diff(lambda y: diff(chi,y,j),x,i)
    for x in points:
        for c,k in product(xyz, repeat=2):
            val = sum(eps(c,b,i)*diff(lambda y: hess(y,i,k), x,b)
                      for b,i in permutations(xyz,2) if eps(c,b,i))
            check(val == 0, "scalar improvement")


def spin():
    signs = (1,-1,-1)
    eta = [[s*int(i==j) for j in xyz] for i,s in enumerate(signs)]
    def symbol(p,t,coefficient=Q(1,2)):
        # p and both indices of t are contravariant.
        trace = sum(signs[i]*t[i][i] for i in xyz)
        return [sum(eps(a,b,c)*p[b]*(t[c][j]*signs[j]-coefficient*trace*int(c==j))
                    for b,c in permutations(xyz,2)) for a,j in product(xyz,repeat=2)]
    for p in ((1,0,0),(5,3,0),(5,3,4),(7,-3,5)):
        u = sum(s*x*x for s,x in zip(signs,p))
        scalar = [[p[i]*p[j]-u*eta[i][j] for j in xyz] for i in xyz]
        check(symbol(p,scalar) == [0]*9, "scalar filter")
    reject("use four-dimensional trace fraction", "scalar filter",
           lambda: check(symbol(p,scalar,Q(1,3)) == [0]*9, "scalar filter"))
    rest = (3,0,0)
    tensors = [[[int((i,j)==(1,1))-int((i,j)==(2,2)) for j in xyz] for i in xyz],
               [[int({i,j} == {1,2}) for j in xyz] for i in xyz]]
    check(eliminate([symbol(rest,t) for t in tensors]) == 2, "spin-two rank")
    # Null basis pp, pe+ep, ee under e -> e+t p.
    for t in (-2,1,3):
        u = [[1,2*t,t*t],[0,1,t],[0,0,1]]
        delta = add(u,identity(3),-1)
        check(eliminate(delta) == 2 and not any(row[0] for row in delta),
              "null invariant range")
    reflection = (1,1,-1)
    for i,j,k in permutations(xyz):
        check(reflection[i]*reflection[j]*reflection[k] == -1,
              "pseudotensor reflection")
    reject("treat dual curl as a true tensor", "pseudotensor reflection",
           lambda: check(prod(reflection) == 1, "pseudotensor reflection"))
    print("  scalar and null annihilation, timelike spin rank 2, axial sign checked")



def breaking_test():
    delta = Q(1,8)
    c = Q(9,146)
    def H(x):
        return x/(1+x*x)
    def dH(x):
        return (1-x*x)/(1+x*x)**2
    cases = 0
    for u,v,w in product((Q(0),delta/4,delta/2),
                         (Q(1,2),Q(5,8),Q(3,4)),
                         (Q(0),Q(1,16),Q(1,8))):
        d = v-w
        factor = 1-u/delta
        h = factor**2
        hp = -2*factor/delta
        check(abs(h*H(d)) <= Q(1,2) and abs(dH(d)) <= 1, "bounded probe")
        leading = hp*d*H(d)/2
        check(leading <= -c/delta, "negative contact")
        for a,b in product((Q(0),Q(3,7),Q(5,3)), repeat=2):
            direct = hp*H(d)*d/2+h*dH(d)*(a-u)/2-h*dH(d)*(u-b)/2
            rhs = leading+h*dH(d)*(a+b-2*u)/2
            check(direct == rhs, "three-face chain rule")
            cases += 1
    check(Q(3,8)*H(Q(3,8))/2 == c, "contact constant")
    reject("round 9/146 up to 1/16", "contact constant",
           lambda: check(Q(3,8)*H(Q(3,8))/2 >= Q(1,16), "contact constant"))
    reject("omit the central face in the second difference", "three-face chain rule",
           lambda: check(direct == leading+h*dH(d)*(a+b)/2, "three-face chain rule"))
    check(Q(3,2)-1 == Q(1,2) < Q(3,2)/2 == Q(3,4), "dominant power")
    # The extension requires a global zero sum for every periodic divergence.
    for n in (8,9,11):
        t = [Q(i*i+3*i+2, i+1) for i in range(n)]
        check(sum(t[(i+1)%n]-t[(i-1)%n] for i in range(n)) == 0, "periodic sum")
    print("  three-face contact tests", cases, "sharp event coefficient", c)


def main():
    print("PC-141 YM-D5 | exact structural tests | single-threaded")
    graph_checks()
    su2_check()
    scalar_ward()
    jets()
    shell()
    spin()
    breaking_test()
    check(len(negative) == len(set(negative)) == 16, "negative control count")
    print("PASS all finite checks and", len(negative), "failing negative controls")
    print("The analytic bounds and the physical stress identification are outside these tests.")


if __name__ == "__main__":
    main()
