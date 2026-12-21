"""Exact finite audits for the YM-C5 inequalities. No files, network, or dependencies."""
import sys
if sys.flags.optimize or not __debug__:
    raise SystemExit("REFUSED: optimization (-O/-OO) is incompatible with this verifier")

import os
for _key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS",
             "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_key] = "1"

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial

class Failed(Exception):
    pass

def check(test, label):
    if not test:
        raise Failed(label)

def control(label, call, expected):
    try:
        call()
    except Failed as exc:
        check(str(exc) == expected, "negative control failed for unexpected reason")
        print("  REJECTED", label, "-", exc)
        return
    raise Failed("negative control survived: " + label)

def scalar_audit(cost=2**10, occ=64, net_den=32, cutoff_power=104):
    # exp(1)>5/2 by its positive series. log(67)<5, log(65)<5.
    check(Q(5, 2)**5 > 67 and 32*65**18 + 1 < Q(5, 2)**100, "packing")
    check(18*5 < 32**2//8 and Q(36, 67) < Q(32, 4), "packing monotone tail")
    check(2*(48 + 300) <= 3*256, "mean plaquette")
    check(9*8*256 <= 2**16, "strip")
    check(3 + 12*2 + 2 <= occ, "overlap bound")
    B = 2**60  # b/R^3 is at least B
    # exp(x) <= 1/(1-x) for 0<=x<1, so each exponential used in (9)-(10) <= 2.
    check(2*(16*18 + 4*5*36) <= B, "square exponential")
    check(2*4*36*5 <= B, "path exponential")
    path = Q(16*16*256*288*occ, B)
    check(path <= 1 and 2*288+path <= cost, "derivative budget")
    J = Q(1125, 9)*(2+Q(4*10*2**16, B))
    check(J <= 2**10, "action curvature")
    delta = Q(1, 2**22)
    dbar = Q(26*256, 2**30)
    bad = Q(2**10, 2**20)+Q(8*2**10, 2**24)+64*dbar
    check(bad < Q(1, 2), "probability of good event")
    check(3*delta*2**12+Q(9, 2)*delta**2*2**20 <= Q(1, 2), "density")
    check(3*(Q(1, 64)+delta*3/2**30) <= Q(1, 16), "matrix response")
    check(Q(18, net_den**2) < Q(1, 16), "rank-one net radius")
    M = 3*(2*net_den+1)**4
    check(M < 2**26 and 1-Q(1, 16)-Q(1, 4) > Q(1, 2), "net count or motion")
    variance = delta**2/(8*(2+4*M))
    check(variance >= Q(1, 2**87), "variance")
    check(375 == 3*(105+20) and 60 == 3*20, "floor scale")
    check(cutoff_power + 1 <= 105 and cutoff_power+21 <= 125, "spectral ceiling")
    tail = Q(cost, 2**cutoff_power)
    check(tail <= Q(1, 2**94), "high-energy tail")
    check(4*tail < Q(1, 2**87) and Q(1, 2**87)-tail > Q(1, 2**88), "separation")
    check(tail/(Q(1, 2**87)-Q(1, 2**88)) <= Q(1, 64), "Haar exceptional mass")
    check(1-2*Q(1, 64) == Q(31, 32), "common momentum set")
    return path, J, bad, M, variance, tail

def step(p, axis, n=1):
    return p[:axis]+(p[axis]+n,)+p[axis+1:]

def tree_audit():
    total = 0
    for L in range(2, 8):
        # Construct paths first, without using the later-coordinate characterization.
        tree = set()
        for end in product(range(L), repeat=4):
            p = (0,)*4
            for d, n in enumerate(end):
                for _ in range(n):
                    tree.add((p, d))
                    p = step(p, d)
        check(len(tree) == L**4-1, "tree size")
        faces = set()
        for p in product(range(L), repeat=4):
            for i in range(4):
                if (p, i) in tree or p[i] == L-1:
                    continue
                j = max(j for j in range(i+1, 4) if p[j])
                q = step(p, j, -1)
                check((q, j) in tree and (step(q, i), j) in tree, "strip edges")
                check(sum(q[i+1:]) < sum(p[i+1:]), "triangular ordering")
                check((q, i, j) not in faces, "duplicate tree face")
                faces.add((q, i, j))
        check(len(faces) == 3*L**4+1-4*L**3, "tree complement count")
        total += len(faces)
    return total

def walk(p, moves):
    for axis, n in moves:
        sign = 1 if n > 0 else -1
        for _ in range(abs(n)):
            q = step(p, axis, sign)
            yield (min(p, q), axis), sign
            p = q

def geometry(R, stagger=True, shift=0):
    lanes, paths = set(), Counter()
    for i, j in product(range(R), repeat=2):
        x = 2*R + (i if stagger else 0)
        start = (x, i, j)
        moves = []
        for k in range(R):
            moves += [(1, (k+1)*i//R-k*i//R), (2, (k+1)*j//R-k*j//R), (0, 1)]
        moves += [(0, x-R)]
        conn = list(walk((0, 0, 0), moves))
        check(len(conn) <= 5*R and len(set(conn)) == len(conn), "connector simplicity")
        check(step(conn[-1][0][0], conn[-1][0][1]) == start, "connector endpoint")
        paths.update(edge for edge, _ in conn)
        sq = list(walk(start, [(0, 4*R), (1, 4*R), (0, -4*R), (1, -4*R)]))
        check(len(sq) == 16*R and sq[-1][0][0] == start, "square closure")
        hits = 0
        for e, sign in sq:
            check(e not in lanes, "square overlap")
            lanes.add(e)
            (a, y, z), d = e
            if d == 0 and 3*R+shift <= a < 6*R+shift and y < 2*R-1 and z < 2*R-1:
                check(sign == 1 and y < R and z < R, "wrong deformation weight")
                hits += 1
        check(hits == 3*R, "bottom insertions")
    check(not lanes.intersection(paths), "connector-square collision")
    sqsum = sum(v*v for v in paths.values())
    check(sqsum <= 64*R**4, "connector occupancy")
    for ((x, y, z), axis), n in paths.items():
        if x >= R:
            check(axis == 0 and n == 1 and x < 3*R, "straight portion")
        elif x:
            check(n <= ((R+x-1)//x)**2, "floor multiplicity")
    return len(lanes), sqsum

def support_audit(R):
    # The affected faces are in bijection with x layers and transverse edges
    # having at least one endpoint with w>0. Compute w as an integer over R^3.
    def u(q):
        return max(0, R-max(0, -q, q-R+1))
    def w(p):
        return u(p[0])*u(p[1])*u(p[2])
    count = 0
    for p in product(range(-R, 2*R), repeat=3):
        if w(p):
            check(p != (-R,)*3, "tree link moved")
        for j in range(3):
            q = step(p, j)
            if w(p) or w(q):
                count += 1
                check(abs(w(p)-w(q)) <= R**2 and max(q) <= 5*R, "collar weight")
    check(3*R*count <= 1125*R**4, "affected-face budget")
    return 3*R*count

def falling(m, n):
    return factorial(m)//factorial(m-n) if 0 <= n <= m else 0

def oscillator(deformed=False):
    # Polynomial representation a=d/dx, a*=x. Compare application to x^s
    # directly against the derivative coefficients, including zero cases.
    count = 0
    for m, n, s in product(range(11), repeat=3):
        comm = falling(s+n, m) - falling(s, m)
        expansion = sum(falling(m, k)*falling(n, k)*falling(s, m-k)//
                        (1 if deformed else factorial(k)) for k in range(1, min(m, n)+1))
        check(comm == expansion, "normal ordering")
        count += 1
    # Tensor check, nonconstant multi-indices include contractions on one axis.
    for m, n, s, p, q, t in product(range(5), repeat=6):
        lhs = falling(s+n, m)*falling(t+q, p)-falling(s, m)*falling(t, p)
        rhs = sum(comb(m, j)*falling(n, j)*falling(s, m-j)*
                  comb(p, k)*falling(q, k)*falling(t, p-k)
                  for j in range(min(m, n)+1) for k in range(min(p, q)+1) if j+k)
        check(lhs == rhs, "tensor normal ordering")
        count += 1
    return count


# Complex rationals by realification. X+iY becomes [[X,-Y],[Y,X]].
def mat(fn):
    return tuple(tuple(fn(i, j) for j in range(6)) for i in range(6))

def realify(re, im):
    return mat(lambda i, j: Q(re(i%3, j%3) if i//3 == j//3
                             else (1 if i >= 3 else -1)*im(i%3, j%3)))

def scale(c, a):
    return mat(lambda i, j: c*a[i][j])

def add(a, *rest):
    return mat(lambda i, j: a[i][j]+sum(b[i][j] for b in rest))

def sub(a, b):
    return add(a, scale(-1, b))

def mul(a, *rest):
    for b in rest:
        a = mat(lambda i, j: sum(a[i][k]*b[k][j] for k in range(6)))
    return a

def adj(a):
    return mat(lambda i, j: a[j][i])

def conj(a):
    return mat(lambda i, j: a[i][j]*(1 if i//3 == j//3 else -1))

def tr(a):
    return sum(a[i][i] for i in range(3))

def dot(a, b):
    return sum(a[i][j]*b[i][j] for i in range(6) for j in range(6))*Q(1, 2)

def zero(i, j):
    return 0

def unit(i, j):
    return int(i == j)

I = realify(unit, zero)
II = realify(zero, unit)
O = realify(zero, zero)

def proj(a):
    d = scale(Q(-1, 2), mul(II, sub(a, adj(a))))
    return sub(d, scale(tr(d)/3, I))

def diag(q):
    return realify(lambda i, j: q[i]*unit(i, j), zero)

def mix(i, j, complex_phase):
    # Embedded determinant-one SU(2) rotations with rational entries.
    c, s = Q(3, 5), Q(4, 5)
    def re(k, l):
        if k == l:
            return c if k in (i, j) else 1
        if not complex_phase:
            return {(i, j): s, (j, i): -s}.get((k, l), 0)
        return 0
    def im(k, l):
        return s if complex_phase and {k, l} == {i, j} else 0
    return realify(re, im)

def matrix_audit(broken=False):
    u, v, w, h = mix(0, 1, True), mix(1, 2, False), mix(0, 2, True), mix(0, 1, False)
    for g in (u, v, w, h):
        check(mul(g, adj(g)) == I, "unitary matrices")
    D = diag((-2, 1, 1))
    B = mul(u, D, adj(u))
    check(tr(B) == 0 and adj(B) == B and dot(B, B) == 6, "color direction")
    A = mul(II, B)
    check(proj(A) == B, "Hermitian response")
    word = mul(u, v, adj(w), adj(h))
    check(proj(word) != O and proj(conj(word)) == scale(-1, conj(proj(word))), "charge")
    check(proj(mul(w, word, adj(w))) == mul(w, proj(word), adj(w)), "root covariance")
    p = add(u, scale(Q(2, 3), w))
    check(proj(mul(p, adj(p))) == O, "ambient connector cancellation")
    x, y = adj(mul(u, v, adj(w))), adj(h)
    check(tr(word) == dot(x, y), "word orientation")
    X = adj(x)
    A2 = mul(A, A)
    for a, c in product((Q(0), Q(1, 3), Q(1)), repeat=2):
        # Differentiate ReTr(exp(saA) X exp(-scA) y) directly, then by skew adjointness.
        direct = (a*a*tr(mul(A2, X, y)) + c*c*tr(mul(X, A2, y))
                  - 2*a*c*tr(mul(A, X, A, y)))
        def L(z):
            return add(scale(a, mul(z, A)), scale(c if broken else -c, mul(A, z)))
        check(dot(x, L(y)) == -dot(L(x), y), "skew adjoint")
        check(direct == -dot(L(x), L(y)), "Hessian orientation")
        bound = dot(B, B)*(2*(a-c)**2+4*(dot(sub(x, I), sub(x, I))+dot(sub(y, I), sub(y, I))))
        check(abs(direct) <= bound, "Hessian bound")
    return 9

def eigen_audit(broken=False):
    count = 0
    for l, m in product(range(-25, 1), range(-25, 26)):
        h = -l-m
        if not l <= m <= h:
            continue
        for d in (Q(1, 2**22), Q(1), Q(5, 2)):
            old = (l, m, h)
            new = tuple(sorted(x+d*k for x, k in zip(old, (1, -2, 1) if broken else (-2, 1, 1))))
            check(new[1] == m+d, "median response")
            n2 = sum(x*x for x in old)
            inc = sum(x*x for x in new)-n2-d*d
            check(inc >= 0 and inc**2 >= 4*d*d*n2, "norm response")
            check(sorted(-x for x in old)[1] == -m, "odd median")
            count += 1
    return count

def spectrum_audit(include_stationary=False):
    # A positive reversible transfer with two stationary lines. Uniform weights.
    T = ((Q(3, 4), Q(1, 4), 0, 0), (Q(1, 4), Q(3, 4), 0, 0),
         (0, 0, Q(7, 8), Q(1, 8)), (0, 0, Q(1, 8), Q(7, 8)))
    f = (2, 0, -1, -5)
    plateau = Q(sum(f), 4)**2 if include_stationary else Q(1+9, 2)
    v = f
    for n in range(33):
        pairing = Q(1, 4)*sum(x*y for x, y in zip(f, v))
        check(pairing-plateau == Q(1, 2)**(n+1)+2*Q(3, 4)**n, "stationary projection")
        v = tuple(sum(x*y for x, y in zip(row, v)) for row in T)
    return 33

def residual_audit(neighbor=False):
    # Independent audit of (18) in a correlated 8-cycle conditional on a phase.
    # The hidden phase is exterior at each site. Use singleton change sets.
    sites = (0, 1, 4, 6) if neighbor else (0, 2, 4, 6)
    def weight(phase, x):
        result = 1
        for i, s in enumerate(x):
            result *= (3 if x[i-1] == s else 1)*(2 if phase == s else 1)
        return result
    gram = Counter()
    against = Counter()
    for phase in (-1, 1):
        for x in product((-1, 1), repeat=8):
            w = weight(phase, x)
            residual = {}
            for i in sites:
                other = weight(phase, x[:i]+(-x[i],)+x[i+1:])
                residual[i] = Q(2*x[i]*other, w+other)
            for i, j in product(sites, repeat=2):
                gram[i, j] += w*residual[i]*residual[j]
                against[i, j] += w*residual[i]*(x[j]-phase)
    d = gram[0, 0]
    check(d > 0, "residual norm")
    for i, j in product(sites, repeat=2):
        check(gram[i, j] == d*(i == j), "residual separation")
        check(against[i, j] == gram[i, j], "residual pairing")
    return 2*2**8

def main():
    print("PC-141 / YM-C5 | exact finite checks | single process, single thread")
    print("No external inputs. This does not check the full mathematical proof.")
    path, J, bad, M, variance, tail = scalar_audit()
    print("PASS scalar inequalities")
    print("  connector cost times R <=", path)
    print("  E J <=", J, "  bad probability <=", bad)
    print("  net size <=", M, "  conditional variance >=", variance)
    print("  squared high-energy tail <=", tail)
    print("PASS ordered tree, L=2..7, distinct selected faces summed over boxes =", tree_audit())
    print("PASS oscillator identities =", oscillator())
    print("PASS rational SU(3) words, charge, covariance and Hessian cases =", matrix_audit())
    print("PASS ordered eigenvalue trials including degeneracies =", eigen_audit())
    print("PASS mixed stationary example, lag pairings =", spectrum_audit())
    print("PASS correlated-cycle residuals, weighted configurations =", residual_audit())
    print("PASS grid exceptional measure <= 1/64 per sign, simultaneous coverage >= 31/32")
    print("R | square edges | sum of squared connector occupancies | affected plaquettes")
    for r in (*range(1, 13), 16, 21):
        lanes, overlaps = geometry(r)
        print(r, lanes, overlaps, support_audit(r), sep=" | ")
    print("PASS rectangle geometry, tree exclusion, weight collar and insertions")
    print("Negative controls (expected failures)")
    control("unstaggered lanes", lambda: geometry(4, False), "square overlap")
    control("shifted strip", lambda: geometry(4, shift=1), "bottom insertions")
    control("missing factorial", lambda: oscillator(True), "normal ordering")
    control("wrong far-link sign", lambda: matrix_audit(True), "Hessian orientation")
    control("wrong color axis", lambda: eigen_audit(True), "median response")
    control("subtract only global mean", lambda: spectrum_audit(True), "stationary projection")
    control("coarse net", lambda: scalar_audit(net_den=8), "rank-one net radius")
    control("too small energy cut", lambda: scalar_audit(cutoff_power=90), "high-energy tail")
    control("adjacent residuals", lambda: residual_audit(True), "residual separation")
    print("PASS all finite checks and 9 negative controls")

if __name__ == "__main__":
    main()
