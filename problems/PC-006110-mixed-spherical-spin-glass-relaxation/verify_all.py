"""Exact finite checks for PC-6110. Python 3.8+, standard library only."""
import os
import sys
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial

if not __debug__:
    raise SystemExit("Refusing optimized Python (-O/-OO).")
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[key] = "1"


def require(ok, name):
    if not ok:
        raise ValueError(name)


def negative(name, test):
    try:
        test()
    except ValueError as exc:
        require(str(exc) == name, "wrong negative-control failure")
        print("EXPECTED REJECTION:", name)
        return
    raise RuntimeError("negative control failed: " + name)


def catalan(n):
    return comb(2*n, n) // (n+1)


@lru_cache(None)
def matchings(n):
    """All noncrossing matchings of 2n *labelled, ordered* vertices."""
    if not n:
        return ((),)
    result = []
    for j in range(n):
        last = 2*j + 1
        for inside in matchings(j):
            for outside in matchings(n-1-j):
                result.append(((0, last),)
                              + tuple((a+1, b+1) for a, b in inside)
                              + tuple((a+last+1, b+last+1) for a, b in outside))
    return tuple(result)


def check_marked(split=False):
    # At fixed marked endpoints the outside matching can straddle them.
    total = 0
    for n in range(1, 10):
        ms = matchings(n)
        require(len(set(ms)) == catalan(n), "Catalan enumeration")
        counts = Counter(pair for matching in ms for pair in matching)
        for i in range(2*n):
            for j in range(i+1, 2*n):
                interior = j-i-1
                exterior = 2*n-2-interior
                expect = 0 if interior % 2 else catalan(interior//2)*catalan(exterior//2)
                if split:
                    expect = (0 if i % 2 or interior % 2 else
                              catalan(i//2)*catalan(interior//2)*catalan((2*n-j-1)//2))
                require(counts[i, j] == expect, "splitting the exterior at the marked arc")
        total += n*len(ms)
    print("PASS marked-arc formula through 9 pairs,", total, "marked matchings")


# Ordinary Taylor coefficients. A monomial (i,j) means t^i u^j.
ORDER = 8
ONE = {(0, 0): F(1)}


def add(*terms):
    out = {}
    for scalar, series in terms:
        for key, val in series.items():
            out[key] = out.get(key, 0) + scalar*val
    return {k: v for k, v in out.items() if v}


def mul(*args):
    out = ONE
    for poly in args:
        tmp = {}
        for (i, j), v in out.items():
            for (k, l), w in poly.items():
                if i+j+k+l <= ORDER:
                    key = (i+k, j+l)
                    tmp[key] = tmp.get(key, 0) + v*w
        out = {key: v for key, v in tmp.items() if v}
    return out


def swap(x):
    return {(j, i): v for (i, j), v in x.items()}


def integrate_row(poly):
    # int_0^t poly(t,u) du
    return add(*[(v/(j+1), {(i+j+1, 0): F(1)}) for (i, j), v in poly.items()
                 if i+j < ORDER])


def primitive(poly):
    # int_u^t poly(v,u) dv
    terms = []
    for (i, j), v in poly.items():
        if i+j < ORDER:
            terms.append((v/(i+1), {(i+1, j): 1, (0, i+j+1): -1}))
    return add(*terms)


def memory(left, right):
    # int_u^t left(t,v) right(v,u) dv
    terms = []
    for (i, j), a in left.items():
        for (k, l), b in right.items():
            if i+j+k+l < ORDER:
                m = j+k+1
                terms.append((a*b/m, {(i+m, l): 1, (i, l+m): -1}))
    return add(*terms)


def short(poly, degree):
    return {k: v for k, v in poly.items() if sum(k) <= degree}


def tree_data(weights):
    """Symmetric trees with <=4 internal vertices. Index zero is the leaf.

    A coefficient of x on basis T is sqrt(mass[T])*X[T]. In this scaling
    all equations are rational, and F_T is just a product of child X's.
    """
    size = [0]
    children = [()]
    mass = [F(1)]

    def multisets(start, slots, cost, stop):
        if slots == 0:
            if cost == 0:
                yield ()
            return
        for i in range(start, stop):
            if slots*size[i] > cost:
                break
            for tail in multisets(i, slots-1, cost-size[i], stop):
                yield (i,) + tail

    for n in range(1, ORDER//2+1):
        old = len(size)
        for k, w in weights.items():
            for child in multisets(0, k-1, n-1, old):
                mult = factorial(k-1)
                for count in Counter(child).values():
                    mult //= factorial(count)
                rho = k*w*mult
                for i in child:
                    rho *= mass[i]
                children.append(child)
                size.append(n)
                mass.append(rho)
    return size, children, mass


def check_series(weights, corrupt=False):
    size, child, rho = tree_data(weights)
    ids = range(len(size))
    X = [dict(ONE) if i == 0 else {} for i in ids]

    def fields():
        H, mu = {}, {}
        grad = [{} for _ in ids]
        for i in range(1, len(size)):
            factors = [X[j] for j in child[i]]
            birth = mul(*factors)
            h = mul(X[i], birth)
            H = add((1, H), (rho[i], h))
            mu = add((1, mu), ((1+len(factors))*rho[i], h))
            grad[i] = add((1, grad[i]), (1, birth))
            for j, count in Counter(child[i]).items():
                pos = child[i].index(j)
                contraction = mul(X[i], *factors[:pos], *factors[pos+1:])
                grad[j] = add((1, grad[j]), (count*rho[i]/rho[j], contraction))
        vel = [add((1, grad[i]), (-1, mul(mu, X[i]))) for i in ids]
        return H, mu, vel

    for n in range(ORDER):
        _, _, velocity = fields()
        for i in ids:
            coeff = velocity[i].get((n, 0), F(0))/(n+1)
            if coeff:
                X[i][n+1, 0] = coeff
    H, mu, vel = fields()
    for i in ids:
        require(all(j >= size[i] for j, _ in X[i]), "tree valuation")
    C = add(*[(rho[i], mul(X[i], swap(X[i]))) for i in ids])
    norm = add(*[(rho[i], mul(X[i], X[i])) for i in ids])
    require(norm == ONE, "unit norm")
    dH = {(i-1, j): i*v for (i, j), v in H.items() if i}
    diss = add(*[(rho[i], mul(vel[i], vel[i])) for i in ids])
    require(dH == short(diss, ORDER-1), "energy dissipation")
    fp = add(*[(k*w, mul(*([C]*(k-1)))) for k, w in weights.items()])
    fpp = add(*[(k*(k-1)*w, mul(*([C]*(k-2)))) for k, w in weights.items()])
    # Separate bivariate Volterra recurrence for R, not a tree traversal.
    R = ONE
    for _ in range(ORDER):
        rhs = add((-1, mul(mu, R)), (2 if corrupt else 1, memory(mul(fpp, R), R)))
        R = add((1, ONE), (1, primitive(rhs)))
    require({k: v for k, v in R.items() if k[1] == 0} == X[0],
            "doubling the response memory coefficient")
    require(integrate_row(mul(fp, R)) == H, "response energy identity")
    require(integrate_row(mul(add((1, fp), (1, mul(C, fpp))), R)) == mu,
            "response reaction identity")
    for i in range(1, len(size)):
        born = mul(*(swap(X[j]) for j in child[i]))
        # A missing size-5 vertex can first affect X_i at order 10-size[i].
        degree = min(ORDER, ORDER+1-size[i])
        require(short(integrate_row(mul(R, born)), degree) == short(X[i], degree),
                "tree component of response representation")
    print("PASS", "+".join(map(str, weights)), "trees =", len(size),
          "norm, C, R, dissipation and energy/reaction through order 8")
    print("  E coefficients at t^1,3,5,7:", ", ".join(str(-H[i, 0]) for i in (1, 3, 5, 7)))


def check_exponents():
    w = {3: F(1, 2), 9: F(1, 2)}
    a = sum(k*v for k, v in w.items())
    b = sum(k*(k-1)*v for k, v in w.items())
    c = sum(k*(k-1)*(k-2)*v for k, v in w.items())
    require((a, b, c) == (6, 39, 255), "mixture derivatives")
    require(a+b/a-1 == F(23, 2), "one-step reference normalization")
    # Taylor bound for Phi^2 in terms of z=y^2:
    # z-c/(2b)*z^2 <= Phi^2 <= z. Verify by Bernstein coefficients.
    phi = [F(0)]*9
    for k, v in w.items():
        for j in range(1, k):
            phi[j] += (-1)**(j+1)*k*v*comb(k-1, j)/b
    for sign in (1, -1):
        poly = [sign*v for v in phi]
        poly[1] -= sign
        if sign == 1:
            poly[2] += c/(2*b)
        bern = [sum(poly[j]*F(comb(i, j), comb(8, j)) for j in range(i+1))
                for i in range(9)]
        require(min(bern) >= 0, "height polynomial Bernstein certificate")
    require(F(3, 2)+F(5, 2)*F(3, 5) == 3, "pointwise time power")
    require(F(2, 5)*(1+F(1, 2)) == F(3, 5), "radial implication")
    require(F(2, 5)*(1+F(2, 3)) == F(2, 3), "equal-exponent boundary")
    for p, s in ((3, 9), (2, 5)):
        low = F(s, s-p)
        high = -F(p, s-p)
        require(low+high == 1 and p*low+s*high == 0, "component ratios")
        if (p, s) == (3, 9):
            require((low, high) == (F(3, 2), F(-1, 2)), "3+9 component test")
            print("PASS 3+9 component difference ratios for slow powers:", low, high)
    print("PASS 3+9 half mixture: a=6 b=39 f'''(1)=255, height bounds, power arithmetic")


if __name__ == "__main__":
    check_exponents()
    check_marked()
    negative("splitting the exterior at the marked arc", lambda: check_marked(True))
    half = {3: F(1, 2), 9: F(1, 2)}
    check_series(half)
    check_series({2: F(2, 3), 5: F(1, 3)})
    negative("doubling the response memory coefficient", lambda: check_series(half, True))
    print("PASS all finite exact checks. Infinite-time estimates require the proof.")
