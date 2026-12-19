#!/usr/bin/env python3
"""Exact finite certificates for the PC-90218 partial result. Python 3.8+."""
import os
from collections import Counter
from fractions import Fraction as Q
from math import comb, isqrt, factorial, prod

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[key] = "1"


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def mul(a, b):
    p = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            p[i+j] += x*y
    return p


def add(*polys):
    return [sum(p[i] for p in polys if i < len(p))
            for i in range(max(map(len, polys)))]


def root_floor(x):
    scale = 10**12
    a = Q(isqrt(x.numerator * scale**2 // x.denominator), scale)
    require(a*a <= x < (a+Q(1, scale))**2, "sqrt enclosure")
    return a


def trial(energy):
    p = [Q(i, 2000) for i in (523, 1014, 406, 54, 3)]
    r = [Q(i, 10000) for i in (6540, 5071, -2600, -470, -500)]
    require(sum(p) == sum(i*v for i, v in enumerate(p)) == 1, "trial moments")
    b = [root_floor(i*p[i-1]*p[i]) for i in range(1, len(p))]
    q = add(mul(p, [(4-energy+2*i*(i-1))*v for i, v in enumerate(p)]),
            [0]+[-4*x for x in mul(b, b)])
    h = [(i-1)*v for i, v in enumerate(p)]
    s = [(i-1)*v for i, v in enumerate(r)]
    require(max(s) <= 0, "derivative remainder")
    poly = add(q, mul(h, r))
    for _ in range(10):
        poly = mul(poly, p)
    require(max(poly) < 0, "projected energy polynomial")
    return len(poly)


def parts(total, k=4, lo=0):
    if k == 1:
        if total >= lo:
            yield (total,)
        return
    for i in range(lo, total//k + 1):
        for p in parts(total-i, k-1, i):
            yield (i,) + p


def star(m):
    # Write a physical amplitude as g(n)/sqrt(prod n!). In the resulting
    # equation for g a hop has the source occupation times the hopping.
    states = [(i,) + p for i in range(m+1) for p in parts(m-i)]
    index = {p: a for a, p in enumerate(states)}
    edges, diag, means = [], [], []
    for p in states:
        i = p[0]
        leaves = p[1:]
        row = {}
        for j in range(4):
            for change, count in [(1, i), (-1, leaves[j])]:
                if count:
                    q = list(leaves)
                    q[j] += change
                    b = index[(i-change,) + tuple(sorted(q))]
                    row[b] = row.get(b, 0) + 50*count
        edges.append(tuple(row.items()))
        means.append(5*i + m)
        diag.append(45*i + 19*m + 164*i*i + 44*sum(a*a for a in leaves)
                    - 40*i*m - 4*m*m)
    return states, edges, diag, means


def check_orbits(m, states, edges):
    # Count both bosonic occupation tuples and ordered label assignments.
    counts, weights = [], []
    for p in states:
        require(sum(p) == m and min(p) >= 0 and tuple(sorted(p[1:])) == p[1:],
                "bad orbit representative")
        copies = 24 // prod(factorial(c) for c in Counter(p[1:]).values())
        counts.append(copies)
        weights.append(copies * factorial(m) // prod(factorial(x) for x in p))
    require(len(set(states)) == len(states) and sum(counts) == comb(m+4, 4),
            "incomplete occupation basis")
    require(sum(weights) == 5**m, "incomplete ordered basis")
    adjacency = list(map(dict, edges))
    for i, row in enumerate(edges):
        for j, a in row:
            require(i != j and a > 0 and weights[i]*a == weights[j]*adjacency[j][i],
                    "inconsistent hop multiplicities")


def witness(edges, diag):
    # Search in integers. Only a fresh check of all rows can certify a vector.
    if min(diag) <= 0:
        return False
    values = [10**120]*len(edges)
    for step in range(300):
        good = True
        for i, row in enumerate(edges):
            rhs = sum(a*values[j] for j, a in row)
            if rhs >= diag[i]*values[i]:
                good = False
            values[i] = (rhs + diag[i] - 1)//diag[i]
        if good or step % 5 == 4:
            if min(values) > 0 and all(
                    diag[i]*values[i] > sum(a*values[j] for j, a in row)
                    for i, row in enumerate(edges)):
                return step+1
    return False


def check_stars():
    sectors = rows = matrices = upper = 0
    for m in range(1, 34):
        states, edges, diag, means = star(m)
        check_orbits(m, states, edges)
        sectors += len(states)
        for p, row, d, h in zip(states, edges, diag, means):
            i, leaves = p[0], p[1:]
            require(sum(a for _, a in row) == 50*(4*i+sum(leaves)), "hop sum")
            require(h == 6*i+sum(leaves), "mean")
            require(d == 50*(4*i+sum(leaves))+44*(6*i*i+sum(x*x for x in leaves))
                    -26*h+5*(4*i-sum(leaves))-4*h*h, "diagonal expansion")
        if 3 <= m <= 16:
            for t in range(-12, 13):
                # 10*r = 2*m+t, replacing the two end nodes by ray bounds.
                diff = [abs(2*m+t-b) for b in means]
                if abs(t) == 12:
                    diff = [max(0, (2*m+t-b)*(1 if t > 0 else -1)) for b in means]
                target = [d+4*z*z-1 for d, z in zip(diag, diff)]
                require(witness(edges, target), f"main star m={m} t={t}")
                matrices += 1
                rows += len(states)
        else:
            require(witness(edges, diag), f"main star m={m}")
            matrices += 1
            rows += len(states)
        if m <= 25:
            # Second star, multiplied by 1000.
            d2 = [500*(4*p[0]+sum(p[1:]))+25*(6*p[0]**2+sum(x*x for x in p[1:]))
                  -65*h+208 for p, h in zip(states, means)]
            e2 = [[(j, 10*a) for j, a in row] for row in edges]
            require(witness(e2, d2), f"second star m={m}")
            upper += 1
            rows += len(states)
    # Coefficients of 7 times the completed-square minimum at a=34/5+x.
    a = Q(34, 5)
    t = Q(2, 5)*a-Q(21, 20)
    tail = [7*(Q(2, 5)*a*a-Q(13, 5)*a)-t*t,
            7*(Q(4, 5)*a-Q(13, 5))-Q(4, 5)*t, Q(14, 5)-Q(4, 25)]
    require(min(tail) > 0 and Q(26, 10)/4 == Q(65, 100), "star tails")
    require((Q(192, 1000)-Q(3, 16))*Q(8, 7) == Q(9, 1750), "kinetic bound")
    print(f"PASS  {sectors} star orbits, basis counts and hop balance for m=1..33")
    print(f"PASS  {matrices} main and {upper} secondary star witnesses, {rows} strict rows")
    print("PASS  unbounded tails from m=34 and m=26, respectively")


def exp_bounds(x, n=32):
    partial = sum(x**i/factorial(i) for i in range(n))
    ratio = x/(n+1)
    require(0 < ratio < 1, "invalid tail")
    return partial, partial+x**n/factorial(n)/(1-ratio)


def constants():
    b = [Q(comb(18, i), 4**9) for i in range(19)]
    m1 = sum(abs(i-9)*x for i, x in enumerate(b))
    m2 = sum((i-9)**2*x for i, x in enumerate(b))
    loss = 2-2*sum(root_floor(x*y) for x, y in zip(b, b[1:]))
    require(sum(b) == 1 and b[9] > Q("0.18"), "central weight")
    require(m1 < Q("1.67") and m2 == Q(9, 2), "access moments")
    require(1+2*m1/4 < 2 and 2*m1/4+4*m2/16 < 2, "path counts")
    require(loss < Q("0.055"), "vertical kinetic correction")
    require(Q(1, 5)*Q(9, 10)**9 < Q("0.08"), "frequency error")
    require(4*Q("0.08")*(1+Q("0.08")/4) < Q("0.327"), "smoothing error")
    require(1+Q(3, 4)+Q(1, 800)/16 < Q("1.76"), "second moment")
    corr = 4*Q("0.327")*Q("1.76")-4*Q("0.18")+Q(1, 100)*(1+Q(1, 80))
    require(corr < Q("1.61"), "finite-size remainder")
    require(Q(39, 10)+Q(10, 39)-2 > Q("2.155"), "rate")
    require(Q("0.28")**2*Q("2.1")*Q("6.1") > 1, "slope of acosh")
    require(exp_bounds(Q("2.1"))[0] > 8+Q(1, 400), "access logarithm")
    require(2*Q("1.67")*Q("2.1")+Q("0.28")*Q("1.61") < Q("7.5"), "exponent")
    require(exp_bounds(Q("7.5"))[1] < 1900, "exponential tail")
    require(Q(4, 10)/(2*1900) > Q(1, 10000), "final prefactor")
    require(Q(39, 10)**4 > 4 and Q(39, 10) > Q(5, 4), "large-cost case")
    print("PASS  M=9 moments, shift errors, path counts and exponential constants")
    print("PASS  coefficient 1/10000 with base 39/10, upper factor 6991/7000")


def main():
    if not __debug__:
        raise SystemExit("Run without -O or -OO.")
    count = trial(Q(3, 2))
    print(f"PASS  projected energy <= 3/2, {count} strict coefficient checks")
    try:
        trial(Q(7, 5))
    except ArithmeticError as err:
        require(str(err) == "projected energy polynomial", "unexpected negative control")
        print("PASS  negative control rejected 7/5 for the same trial certificate")
    else:
        raise ArithmeticError("negative control accepted")
    check_stars()
    constants()
    print("All finite checks passed. The analytic bounds and scope are in proof.md.")


if __name__ == "__main__":
    main()
