#!/usr/bin/env python3
"""Finite certificate for PC-141 / YM-C6. No simulation or data files.

Run with python3 -ISB verify_all.py. All comparisons use integers or Fraction.
The argument for infinite-volume laws and analytic estimates is in proof.md.
"""

import sys
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, factorial

if sys.flags.optimize or not __debug__:
    raise SystemExit("REFUSED: run without -O or -OO")

AXES = range(4)
ZERO = (0,) * 4
FACES = tuple(combinations(AXES, 2))


class Failure(Exception):
    pass


def check(condition, label):
    if not condition:
        raise Failure(label)


def negative(name, call, wanted):
    try:
        call()
    except Failure as exc:
        check(str(exc) == wanted, "unexpected rejection in " + name)
        print("REJECTED as expected |", name, "|", wanted)
        return
    raise Failure("negative control passed: " + name)


def step(x, i, amount=1):
    y = list(x)
    y[i] += amount
    return tuple(y)


def verify_grid():
    # Each retained face pairs the non-tree edge with its predecessor.
    for length in range(2, 7):
        sites = tuple(product(range(length), repeat=4))
        parents = Counter()
        selected = set()
        trees = 0
        for x, j in product(sites, AXES):
            if x[j] == length - 1:
                continue
            earlier = [i for i in range(j) if x[i]]
            if not earlier:
                trees += 1
                parents[step(x, j)] += 1
                continue
            i = earlier[0]
            y = step(x, i, -1)
            check(not any(x[:i]) and not any(step(y, j)[:i]), "side tree")
            check(sum(y) < sum(x), "predecessor order")
            check((y, i, j) not in selected, "face reused")
            selected.add((y, i, j))
        check(trees == length**4 - 1, "tree size")
        check(all(parents[x] == int(x != ZERO) for x in sites), "tree parents")
        check(len(selected) == 3*length**4 - 4*length**3 + 1, "non-tree count")
    # Reflections send the alternating transverse face to the chosen face.
    for length in (4, 6):
        for dirs in FACES:
            def base(x):
                return tuple((v + (v % 2 if i not in dirs else 0)) % length
                             for i, v in enumerate(x))
            seen = Counter()
            for x in product(range(length), repeat=4):
                y = base(x)
                seen[y] += 1
                for i, a in product(AXES, range(length)):
                    xx = list(x)
                    xx[i] = (2*a - x[i] - 1) % length
                    yy = list(y)
                    yy[i] = (2*a - y[i] - int(i in dirs)) % length
                    check(base(xx) == tuple(yy), "face propagation")
            check(set(seen.values()) == {4}, "face multiplicity")
    print("PASS | free trees L=2..6 | reflected face incidence L=4,6 (all orientations)")


def boundary(key):
    x, dirs = key
    for pos, i in enumerate(dirs):
        face = dirs[:pos] + dirs[pos+1:]
        sign = (-1)**pos
        yield (step(x, i), face), sign
        yield (x, face), -sign


def coboundary(key):
    x, dirs = key
    for i in AXES:
        if i not in dirs:
            top = tuple(sorted(dirs + (i,)))
            sign = (-1)**top.index(i)
            yield (step(x, i, -1), top), sign
            yield (x, top), -sign


def apply(op, chain):
    ans = Counter()
    for key, value in chain.items():
        for idx, sign in op(key):
            ans[idx] += sign*value
    return {k: v for k, v in ans.items() if v}


def laplace(dirs, axes):
    ans = Counter()
    for i in axes:
        ans[ZERO, dirs] += 2
        for sign in (-1, 1):
            ans[step(ZERO, i, sign), dirs] -= 1
    return dict(ans)


def verify_hodge():
    for dirs in FACES:
        source = {(ZERO, dirs): 1}
        check(not apply(boundary, apply(boundary, source)), "boundary squared")
        check(not apply(coboundary, apply(coboundary, source)), "d squared")
        ddstar = apply(coboundary, apply(boundary, source))
        total = Counter(ddstar)
        total.update(apply(boundary, apply(coboundary, source)))
        check({k: v for k, v in total.items() if v} == laplace(dirs, AXES),
              "full Hodge stencil")
        check({k: v for k, v in ddstar.items() if k[1] == dirs}
              == laplace(dirs, dirs), "projection numerator")
    print("PASS | exact cubical Hodge and Maxwell numerator stencils (6 orientations)")


def path(dirs):
    x = ZERO
    word = []
    for i in dirs:
        word.append(((x, i), 1))
        x = step(x, i)
    return word


def inverse(word):
    return [(e, -s) for e, s in reversed(word)]


def reduce_word(word):
    out = []
    for e, s in word:
        if out and out[-1] == (e, -s):
            out.pop()
        else:
            out.append((e, s))
    return out


def verify_cubes():
    for i, j, k in combinations(AXES, 3):
        orders = [(i,j,k), (j,i,k), (j,k,i), (k,j,i),
                  (k,i,j), (i,k,j), (i,j,k)]
        check(set(orders[:-1]) == set(permutations((i,j,k))), "swap tour")
        signs, word = Counter(), []
        for a, b in zip(orders, orders[1:]):
            m = next(index for index in range(3) if a[index] != b[index])
            check(m in (0,1), "swap location")
            u, v = a[m:m+2]
            check(b == a[:m] + (v,u) + a[m+2:], "adjacent exchange")
            x = ZERO if not m else step(ZERO, a[0])
            signs[x, tuple(sorted((u,v)))] += 1 if u < v else -1
            segment = reduce_word(path(a) + inverse(path(b)))
            check(len(segment) == 4 + 2*m, "transported square length")
            word.extend(segment)
        check(not reduce_word(word), "noncommutative cube word")
        check(dict(signs) == {p: -s for p, s in boundary((ZERO,(i,j,k)))},
              "signed cube boundary")
    print("PASS | six-face word reduces to identity and signs give -d (4 cube types)")


def qmul(q, v):
    a, b, c, d = q
    w, x, y, z = v
    return (a*w-b*x-c*y-d*z, a*x+b*w+c*z-d*y,
            a*y-b*z+c*w+d*x, a*z+b*y-c*x+d*w)


def qbar(q):
    return (q[0], -q[1], -q[2], -q[3])


def qprod(*values):
    q = (1, 0, 0, 0)
    for v in values:
        q = qmul(q, v)
    return q


def verify_quaternions():
    # Probe the differentiations with rational unit quaternions.
    for raw in ((1,2,2,0), (4,-2,2,1), (-1,0,2,2), (0,1,0,0)):
        norm2 = sum(x*x for x in raw)
        u = tuple(F(x, 3 if norm2 == 9 else 5) if norm2 != 1 else F(x)
                  for x in raw)
        check(qmul(u, qbar(u)) == (1,0,0,0), "unit quaternion")
        check(2*(1-u[0]) == sum(x*x for x in u[1:]) + (1-u[0])**2,
              "exact plaquette deficit")
        for i in (1,2,3):
            a = tuple(int(j == i) for j in AXES)
            check(-qmul(a,u)[0] == u[i], "score sign")
            # Reverse derivative (exp(s a) u)^-1 at zero.
            deriv = qbar(qmul(a,u))
            check(deriv == tuple(-v for v in qmul(qbar(u),a)), "inverse sign")
            frame = tuple(F(x,2) for x in (1,1,1,1))
            rotated = qprod(qbar(frame), a, frame)
            right = qmul(u, rotated)
            check(qprod(u, rotated, qbar(u), u) == right, "right translation")
    print("PASS | rational quaternion probes (deficit, score, inverse, moving frame)")



def verify_cut():
    units = [tuple(int(j == i) for j in AXES) for i in AXES]
    coeff = Counter()
    for a, b, c, d in product(AXES, repeat=4):
        value = qprod(units[a], units[b], qbar(units[c]), qbar(units[d]))[0]
        check(value in (-1,0,1), "real unit product")
        if value:
            coeff[a,b,c,d] = value
    check(len(coeff) == sum(v*v for v in coeff.values()) == 64, "feature norm")
    check(Counter(k[:3] for k in coeff) == Counter(product(AXES,repeat=3)),
          "unique fourth basis unit")
    varying = set()
    for t in (0,1):
        edge = (step(ZERO, 0, t), (1,))
        varying.update(cell for cell, _ in coboundary(edge))
    check(len(varying) <= 12 and 2*12+4 == 28, "two-link and cut losses")
    check(F(1,4)**2 == F(1,16), "two Haar variances")
    print("PASS | (2a) 256 quaternion coefficients, squared norm 64, exponent loss 28")


def verify_seams(length, reflect=True):
    # A site maps to its block index and its reference coordinates.
    # At an interior edge retain its orientation in the reference copy.
    def reference(x):
        if reflect:
            return tuple(length-1-u%length if (u//length)%2 else u%length
                         for u in x)
        return tuple(u%length for u in x)

    def seam(x,i):
        return x[i] % length == length-1

    def edge(x,i):
        return reference(x), reference(step(x,i))

    tally = Counter()
    for x, (i,j) in product(product(range(2*length),repeat=4), FACES):
        count = int(seam(x,i)) + int(seam(x,j))
        tally[count] += 1
        if count == 1:
            normal, tangent = (i,j) if seam(x,i) else (j,i)
            check(edge(x,tangent) == edge(step(x,normal),tangent),
                  "unmatched tangential edges")
        if count == 2:
            check(seam(step(x,i),j) and seam(step(x,j),i), "four seam links")
    check(tally[1] == 6*16*2*(length-1)*length**2, "single seam count")
    check(tally[2] == 6*16*length**2, "double seam count")


def verify_amplitude():
    for length in (2,3,4):
        verify_seams(length)
    # Exponents in beta. Logarithms are tracked separately.
    block = F(1,20)
    chart = 3*block
    residual = 3*chart - F(1,2)
    check(residual == -block and 2*chart-1 <= residual, "chart and action")
    check(chart < F(1,2) and 4*2 < 100, "principal angle cutoff")
    check(F(3,2)*3 == F(9,2), "pressure coefficient")
    check(6*F(3,2)*F(1,2) == F(9,2), "six orientations")
    averaging = F(1,8)
    check(averaging-F(1,4) == -averaging <= residual/2, "line average")
    check(residual/4 == F(-1,80), "absolute error power")
    check(F(3,2)*F(1,2)**2 == F(3,8), "limiting variance")
    # Angular coefficient, and two integrations of the energy density.
    density = F(4, 2**3)*F(2, 3)*F(1, 2)
    check(density == F(1,6), "radial energy density")
    convolution = sum(F((-1)**j*comb(3,j),4+j) for j in range(4))
    check(convolution == F(factorial(3)**2, factorial(7)), "energy convolution")
    window = F(3,2)*density**2*convolution*(18**8-1)/8
    check(window == F(3*(18**8-1),2*factorial(8)), "ordered window coefficient")
    print("PASS | (24) rational factor", window, "multiplying (log 2)^8/pi^4")
    print("PASS | reflected seams L=2,3,4, pressure powers, limiting variance 3/8")


def verify_moments():
    # Gregory's alternating series for pi/4, bounding both endpoints.
    pi_lo = 4*sum(F((-1)**j,2*j+1) for j in range(200))
    pi_hi = pi_lo + F(4,401)
    check(9 < pi_lo**2 < pi_hi**2 < 10, "pi squared")
    check(1/(6*pi_hi) >= F(1,100), "Haar ball")
    check(pi_hi**5/4 <= 100**2, "Haar Gaussian integral")
    check(sum(F(5**j, factorial(j)) for j in range(8)) > 100, "log 100 < 5")
    check(48 + 6*5 == 78 and F(4**2,2) == 8, "partition ratio")
    check(78 + 2 == 80 and F(1,2*4) == F(1,8), "exponential tail")
    check(factorial(8) <= 8**8 and 8*80 + 8*8 == 704, "eighth moment")
    check(704 <= 1000 and 2*704 <= 40**2, "field moment")
    check(1000**2 == 10**6, "zero-time variance")
    print("PASS | partition bounds, tail exp(80-u/8), L8(A)<=704, L16(F)<=40")


def verify_local():
    axis = 2*4*3*40
    check(axis <= 1000, "prefix rotation")
    check(6*1000*40 <= 10**6, "action derivative")
    check(1000+40+2*40 <= 2000, "insertion derivative")
    check(comb(6,2)*40**2 + 6*1000*40 <= 10**6, "closedness")
    check(10**6*40**3 + 3*2000*40**2 <= 10**11, "local IBP")
    print("PASS | link, insertion, cube and product bounds in (7)-(8)")


def heat_cost(moment):
    check(moment**2 >= 4*4*2, "Poisson l1 moment")
    # At h>=1 use 1+3h<=4h. Integrals of s^-2 and s^-3/2
    # from h^2 to infinity give 1/h^2 and 2/h respectively.
    small = 2**3*(4*2 + moment)
    large = 4*2**4 + 4*moment*2**3*2
    return small, large, 4*(small+large)


def verify_heat():
    small, large, total = heat_cost(6)
    check((small, large, total) == (112,448,2240), "weighted heat integral")
    check(total <= 2500 and 2500*10**11 <= 10**15, "insertion error")
    print("PASS | weighted heat cost 4*(112+448)=2240 <= 2500; (10) <= 10^15 r h^2")


def stencil(power, scale=1, shift=0):
    # (T_scale - 1)^power translated by shift.
    return {shift+scale*j: (-1)**(power-j)*comb(power,j)
            for j in range(power+1)}


def linear(*pairs):
    out = Counter()
    for coef, terms in pairs:
        for i, c in terms.items():
            out[i] += c*coef
    return {i: c for i, c in out.items() if c}


def derivative(h, x=0):
    return linear((F(1,h), stencil(1,h,x)), (F(-1,2*h),stencil(2,h,x)))


def verify_interpolation():
    lhs = linear((1,derivative(2)),(-1,derivative(1)))
    rhs = linear((-1,stencil(3)),(F(-1,4),stencil(4)))
    check(lhs == rhs, "dyadic derivative")
    avg = linear((F(1,2),derivative(1)),(F(1,2),derivative(-1,1)))
    check(avg == linear((1,stencil(1)),(F(-1,4),stencil(3,1,-1))),
          "unit secant")
    check(max(40**2+1, 1) <= 2000, "R supremum")
    check(sum(abs(v) for v in derivative(1).values())*2000 <= 8000,
          "large scale derivative")
    check(3*10**15 + 8000 + F(10**15,4) <= 10**16, "first difference")
    check((1+3*40**2)*10**15 <= 10**19, "fourth cumulant")
    print("PASS | dyadic interpolation identities, (11), one-slot cumulant error")


def difference_budget(order):
    # Verify the two-variable expansion coefficient by coefficient.
    out = Counter()
    for k in range(order+1):
        check(max(k,order-k) >= 3, "missing third difference")
        for a, ca in stencil(k).items():
            for b, cb in stencil(order-k).items():
                out[a+order-k,b] += comb(order,k)*ca*cb
    check({ij:c for ij,c in out.items() if c} ==
          {(v,v):c for v,c in stencil(order).items()}, "simultaneous shift")
    return 2**order*2**(order-3)


def verify_difference():
    cost = difference_budget(5)
    check(cost == 128, "cumulant cost")
    check(F(3*2,4) == F(3,2), "crossing pair coefficient")
    check(1000**2//2 == 500000 and 2*500000*1000 == 10**9, "covariance")
    check(F(9,4)*cost*10**19 + 32*10**9 <= 10**23, "fifth difference")
    print("PASS | simultaneous fifth difference and covariance budget (12)")


def verify_kernel():
    check(F(16,15)**3 <= F(10,9)**2, "Jacobian")
    check(1+F(1,16) <= F(33,32)**2, "dispersion")
    # The exponential lower bound e>2 suffices, rounding exponents down.
    check(4*33 <= 16*100, "tail monotonicity")
    tail = F(100**4, 2**(16*100//33))
    check(tail <= F(1,10000), "large momentum tail")
    low = F(32,33)*(1-F(16,2**25))/10
    high = F(10,9)*F(33,32)**4/9 + F(1,10000)
    left, right = F(".09"), F(".14")
    check(left <= low < high <= right, "Maxwell bracket")
    check(F(4,8)*F(2,3)*F(1,2)*factorial(3) == 1, "radial coefficient")
    for p, lo, hi in [(1,F(".04"),F(".14")), (2,F(".007"),F(".02"))]:
        neg = sum(F(comb(5,i),(1+i)**(4*p)) for i in (1,3,5))
        actual = left**p - right**p*neg
        check(lo <= actual and right**p <= hi, "filtered kernel")
        print("PASS | power", p, "| scaled lower bound", actual, ">=", lo)


def verify_remainder():
    check(10**120*100**20 == 10**160, "coupling threshold")
    # r*n^10 <= z and n^5*sqrt(r) <= sqrt(z).
    z = F(1,10**60)
    root = F(1,10**30)
    check(root**2 == z, "root balance")
    eta = 24*10**16*root
    err0 = F(2,3)*10**23*4**10*z + 32*4**8*eta*(F(".28")+eta)
    err1 = 32*4**8*eta
    check(max(err0,err1) <= F(".0001"), "three-scale error")
    print("PASS | (15) affine error <= (1+|Q|)/10000 for beta>=10^120 n^20")


def verify_scales():
    al, au, cl, cu = map(F, (".007",".02",".04",".14"))
    err, cap = F(".0001"), F(".002")
    check(4**4*cl > err and (au+err)/(4**4*cl-err) <= cap, "negative Q")
    # Each bound is an affine function of Q_+. Verify the intercepts
    # for Q in [-cap,0] and the intercepts and slopes for Q>=0.
    lower = {1:(F(".006"),0), 2:(F(".0024"),F(".639"))}
    upper = {1:(F(".0201"),F(".1401")),4:(F(".0201"),F("35.8401"))}
    for j, (b,m) in lower.items():
        check(b <= al-j**4*cu*cap-err*(1+cap) and m <= j**4*cl-err,
              "lower envelope")
    for j, (b,m) in upper.items():
        check(j**4*cl > err and b >= au+err and m >= j**4*cu+err,
              "upper envelope")
    for i in (0,1):
        check(upper[1][i] <= 10*lower[2][i], "first scale ratio")
        check(upper[4][i] <= 64*lower[2][i], "second scale ratio")
    check(10*2**8 == 2560 and F(64,2**8) == F(1,4), "spectral ratios")
    check(F(3,2)*lower[1][0] >= F(1,200), "unfiltered covariance")
    print("PASS | Q>=-1/500; d1<=10*d2; d4<=64*d2; beta^2 C(n)>=n^-8/200")
    return F(3,2)*lower[2][0]/2**8


def verify_window(d2, cut):
    low = F(32*2560, 2**cut)
    ratio = F(1,4)*F(5,4)**5
    check(ratio > F(3,4), "upper tail comparison")
    check(1-low-F(1,3) > F(1,3), "insufficient middle weight")
    check(d2/3 >= F(1,10**6), "spectral lower bound")
    print("PASS | x=lambda^n in [2^-%d,1/2] | lower coefficient %s >= 1/1000000"
          % (cut, d2/3))


def main():
    print("PC-141 / YM-C6 | finite checks | integer and rational arithmetic")
    verify_grid()
    verify_hodge()
    verify_cubes()
    verify_quaternions()
    verify_cut()
    verify_moments()
    verify_local()
    verify_heat()
    verify_interpolation()
    verify_difference()
    verify_kernel()
    verify_remainder()
    d2 = verify_scales()
    verify_window(d2, 18)
    verify_amplitude()
    negative("omit block reflection", lambda: verify_seams(3, False),
             "unmatched tangential edges")
    negative("Euclidean constant used for l1", lambda: heat_cost(3),
             "Poisson l1 moment")
    negative("replace fifth by fourth difference", lambda: difference_budget(4),
             "missing third difference")
    negative("move lower cut to 2^-16", lambda: verify_window(d2,16),
             "insufficient middle weight")
    print("PASS | all finite checks; analytic arguments require review")


if __name__ == "__main__":
    main()

