#!/usr/bin/env python3
"""Exact finite checks for proof.md. Python 3.10+, standard library only."""
import os
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"

import argparse
import sys
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product, permutations
from math import comb, factorial as fac, prod


class Invalid(Exception):
    pass


def require(ok, message):
    if not ok:
        raise Invalid(message)


# Every Laurent variable is in its own radix-256 place. Signed exponents are
# added as integers. Each unsimplified monomial has <=16 signed unit factors
# in P or Q, far below 128 per place. Pad before decoding signed digits.
def unit(k):
    return 1 << (8*k)


def unpack(e, n):
    pad = int.from_bytes(b'\x80'*n, "little")
    return tuple(b-128 for b in (e+pad).to_bytes(n, "little"))


ONE = {0: 1}


def plus(a, b):
    c = a.copy()
    for e, v in b.items():
        c[e] = c.get(e, 0) + v
        if not c[e]:
            del c[e]
    return c


def times(a, b):
    c = {}
    for e, v in a.items():
        for f, w in b.items():
            c[e+f] = c.get(e+f, 0) + v*w
    return {e: v for e, v in c.items() if v}


def star(a):
    return {-e: v for e, v in a.items()}


def sq(a):
    return times(a, star(a))


def norm(a):
    return sum(map(abs, a.values()))


def rows(a, b):
    return [times(star(x), y) for x, y in zip(a, b)]


def total(seq):
    c = {}
    for a in seq:
        c = plus(c, a)
    return c


def add_into(acc, a):
    for e, v in a.items():
        acc[e] = acc.get(e, 0) + v
        if not acc[e]:
            del acc[e]


def build(g):
    # g=2 means (5,5,1), g=3 means (5,5,5). First column = group phases.
    # Rows 0,...,4 independent, row 5 reconstructed in every non-anchor.
    groups = []
    for j in range(3):
        ref = [ONE] + [({unit(16*g+5*(j-1)+r): 1} if j else ONE) for r in range(5)]
        group = [ref]
        if j < g:
            for i in range(4):
                col = [ONE] + [{unit(16*j+4*i+r): 1} for r in range(4)]
                col.append(times({0: -1}, total(col)))
                col = [times(x, y) for x, y in zip(ref, col)]
                require(not total(rows(ref, col)), "anchor orthogonality")
                group.append(col)
        groups.append(group)

    p = {}
    counts = [0]*3
    for group in groups:
        for a in group[1:]:
            loss = plus(sq(a[-1]), {0: -1})
            require(norm(loss) == 24, "modulus term norm")
            add_into(p, sq(loss))
            counts[0] += 1
        for a, b in combinations(group[1:], 2):
            inner = total(rows(a, b))
            require(norm(inner) <= 30, "within term norm")
            add_into(p, sq(inner))
            counts[1] += 1
    for left, right in combinations(groups, 2):
        for a, b in product(left, right):
            h = rows(a, b)
            # Explicit off-diagonal expression, checked against subtraction.
            f = total(times(x, star(y)) for i, x in enumerate(h)
                      for j, y in enumerate(h) if i != j)
            diag = total(sq(x) for x in h)
            require(plus(f, diag) == sq(total(h)) and f == star(f), "cross identity")
            require(norm(f) <= 20+10*norm(a[-1])*norm(b[-1]), "cross term norm")
            add_into(p, times(f, f))
            counts[2] += 1
    return p, counts


def roots(start, dim):
    v = [0] + [unit(start+i) for i in range(dim)]
    return {x-y for x in v for y in v}


def selector_support(g):
    # All products |linear(w)|^2 times a quadratic in w,u, or a squared
    # linear form on t tensor t for a single truncated column t.
    w, u = roots(16*g, 5), roots(16*g+5, 5)
    other = w | u
    for k in range(4*g):
        r = roots(4*k, 4)
        other.update(x+y for x in r for y in r)
    return {x+y for x in w for y in other}


def rho(v):
    return (sum(map(abs, v))+abs(sum(v)))//2


def check_point(e, g):
    core = [sum(rho(e[i:i+4]) for i in range(j, j+16, 4))
            for j in range(0, 16*g, 16)]
    w, u = e[-10:-5], e[-5:]
    require(max(map(abs, e)) <= 2, "coordinate cap")
    require(max(core) <= 2 and rho(u) <= 2, "individual radii")
    if g == 2:
        require(sum(core)+rho(u) <= 4, "three-block cutoff")
        require(rho([2*a+b for a, b in zip(w, u)])+rho(u) <= 4,
                "sheared phase bound")
    else:
        require(sum(core) <= 4 and rho(w) <= 2, "quartet cutoff")


def sample_check(g, angles, expanded):
    """Independent evaluation on fourth roots, using integer pairs throughout."""
    def mul(a, b):
        x, y = a
        z, w = b
        return (x*z-y*w, x*w+y*z)

    def summed(seq):
        x, y = zip(*seq)
        return sum(x), sum(y)

    def length2(z):
        return z[0]**2 + z[1]**2

    def inner2(a, b):
        return length2(summed(mul((x, -y), c) for (x, y), c in zip(a, b)))

    def phases(v, perm):
        return [((1, 0), (0, 1), (-1, 0), (0, -1))[(v[i]-v[perm[0]]) % 4]
                for i in perm]

    for perm in permutations(range(5)):
        groups = []
        value = 0
        for j, raw in enumerate(([0]*5, angles[-10:-5], angles[-5:])):
            ref = phases([0]+raw, perm+(5,))
            group = [ref]
            if j < g:
                for k in (range(4) if perm[0] % 2 == 0 else reversed(range(4))):
                    i = j*16+4*k
                    t = phases([0]+angles[i:i+4], perm)
                    x, y = summed(t)
                    col = [mul(a, b) for a, b in zip(ref, t+[(-x, -y)])]
                    value += (length2(col[-1])-1)**2
                    require(inner2(col, ref) == 0, "sample orthogonality")
                    group.append(col)
            value += sum(inner2(a, b) for a, b in combinations(group, 2))
            groups.append(group)
        for first, second in combinations(groups, 2):
            for a, b in product(first, second):
                value += (inner2(a, b)-5-length2(a[-1])*length2(b[-1]))**2
        require(value == expanded, "direct evaluation or permutation invariance")
    print(f"  Gaussian integer evaluation={expanded}  all 120 retained-row permutations passed")


def check_expansion(g, control):
    n = 16*g+10
    p, counts = build(g)
    sel = selector_support(g)
    h = norm(p)
    h0 = 4*g*24**2 + 6*g*30**2 + comb(g, 2)*(16*270**2+8*70**2+30**2)
    if g == 2:
        h0 += 2*(4*70**2+30**2)
    j0 = 31*(62+4*g*21**2)
    require(h <= h0 and len(sel) <= j0, "coefficient or selector estimate")
    print(f"g={g}  n={n}  residual counts={counts}  ||P||_1={h} <= {h0}")
    print(f"  |supp(P)|={len(p)}  |selector support|={len(sel)} <= {j0}")
    np = len(p)
    for k in sel:
        p.setdefault(k, 0)
    require(0 in p and all(unit(i) in p and -unit(i) in p for i in range(n)),
            "constant and full lattice")
    print(f"  |A|={len(p)}  supplemental exponents={len(p)-np}")
    require((np, len(sel), len(p), h) == ((302971, 33441, 331521, 1256188) if g == 2
            else (863251, 49561, 907401, 3623412)), "published expansion counts")
    if control == "support" and g == 2:
        # Both individual radii are 2. The simultaneous direction is forbidden.
        k = 2*(unit(16*g)+unit(16*g+5))
        p[k] = p[-k] = 0
    row = [h+len(p)+1]+[0]*n
    max_l1 = 0
    angles = [(i**5//19 + i*i//7 + 3*i) % 4 for i in range(1, n+1)]
    expanded = p[0]
    for k, c in p.items():
        require(p.get(-k) == c, "Laurent reflection")
        if k < 0:
            continue  # all gauge tests and absolute values are centrally symmetric
        e = unpack(k, n)
        check_point(e, g)
        max_l1 = max(max_l1, sum(map(abs, e)))
        angle = 0
        for i, val in enumerate(e, 1):
            if val:
                row[i] += 2*(abs(c)+1)*abs(val)
                angle += angles[i-1]*val
        if k:
            expanded += c*(2, 0, -2, 0)[angle % 4]
    sample_check(g, angles, expanded)
    cap = 12 if g == 2 else 16
    require(max_l1 <= cap, "total exponent norm")
    print(f"  support tests passed  max l1={max_l1}  all {n} signed axes present")
    print(f"  resultant row bounds (value: count)={dict(Counter(row))}")
    published = ([1587710]+[214120]*32+[606462]*4+[1466430]+[24926]*4+[48350] if g == 2
                 else [4530814]+[416392]*32+[416672]*16+[1184142]*4+[2879630]+[1169886]*4+[2864350])
    require(row == published, "published row bounds")
    bits = 20 if g == 2 else 22
    rb = (1+cap)*(2*h0+j0)+1
    require(sum(row) <= rb <= (n+1)*2**bits, "AM-GM budget")
    tight = (prod(row)-1).bit_length()
    require(tight == (759 if g == 2 else 1123) <= bits*(n+1), "direct product budget")
    print(f"  sum(rows)={sum(row)} <= {rb} <= {n+1}*2^{bits}")
    print(f"  direct product bits={tight}  analytic budget={(n+1)*bits}")
    return counts, tight


# Normalized volume of a root ball by its orthant simplexes.
def ball(d):
    v = sum(F(comb(d, k)*fac(d), fac(k)*fac(d-k)) for k in range(d+1))
    require(v == comb(2*d, d), "root volume")
    return int(v)


def simplex(a, b, c, s):
    return F(s**(a+b+c)*fac(a)*fac(b)*fac(c), fac(a+b+c))


def cut(a, b, c):
    result = simplex(a, b, c, 2)
    for j, k, l in ((a, b, c), (b, c, a), (c, a, b)):
        result -= sum(comb(j, i)*simplex(i, k, l, 1) for i in range(1, j+1))
    return result


def direct_ratio():
    # Independent slices at u=r. Two x,y corners outside the unit square
    # are subtracted from the triangle x+y<=2-r. Integrate exact powers.
    def moment(i, base, j):
        return sum(F(comb(j, k)*base**(j-k)*(-1)**k, 5+i+k) for k in range(j+1))
    v = F(0)
    for i in range(6):
        t = moment(i, 2, 32)/comb(32, 16)
        for j in range(1, 17):
            t -= 2*F(comb(16, j), comb(16+j, j))*moment(i, 1, 16+j)
        v += 5*F(comb(5, i)*(-1)**i, 2**i)*t
    return v


def volume(g):
    a, b = ball(4), ball(5)
    if g == 2:
        ratio = sum(F(5*comb(5, i)*(-1)**i, (5+i)*2**i)*cut(16, 16, 5+i)
                    for i in range(6))
        require(ratio == direct_ratio() == F(1685799464281, 9999143795921280),
                "independent volume integrals disagree")
        v = F(fac(42), fac(16)**2*fac(5)**2)*2**42*a**8*b**2*ratio
        print(f"  volume ratio={ratio}  double integral check passed")
    else:
        v = comb(58, 10)*4**48*a**12*comb(10, 5)*2**10*b**2
    published = (6050132037205764679325272642403519220940800000000 if g == 2 else
                 937685951202574353913774479393610271693527714059849050357760000000000000)
    require(int(v) == v == published, "enclosing volume")
    print(f"  normalized volume upper bound={v}")
    return int(v)


def symmetry_check(g):
    # The span argument needs a difference in each pair of the five slots.
    perms = list(permutations(range(5)))
    require(all({(s[i], s[j]) for s in perms} == set(permutations(range(5), 2))
                for i, j in permutations(range(5), 2)), "row pair transitivity")
    # A model basis of the span consists of four independent differences
    # together with a vector whose last entry is nonzero.
    v = [[int(i == j)-int(j == 4) for j in range(6)] for i in range(4)]
    v.append([1, 1, 1, 1, -1, 1])
    require(abs(det([r[:4]+r[5:] for r in v])) == 1, "span minor")
    # Verify finite zeros for tensor squares on the model independent frame.
    # In its coordinates the off-diagonal products vanish only on one axis.
    require(all((sum(s) <= 1) == all(not (s[i] and s[j])
                for i, j in combinations(range(4), 2)) for s in product([0, 1], repeat=4)),
            "rank-one tensor test")
    choices = list(permutations(range(4)))
    return 5*sum(1 for _ in product(choices, repeat=g))


def certify(g, control):
    counts, tight = check_expansion(g, control)
    require(counts == [4*g, 6*g, 35 if g == 2 else 75], "pair counts")
    flat = 2*6*5
    err = 6*flat
    last = (5+1)*err
    across = 36*(2*flat+5)+10*last
    cost = sum(a*b*b for a, b in zip(counts, [last, err+last, across]))
    require(cost == (23955879600 if g == 2 else 51261044400) < 2**36, "transfer")
    require((5-1)**2-6 > 1 and 5 > 3, "reference separation and Gram margin")
    v = volume(g)
    mult = symmetry_check(g)
    if control == "multiplicity" and g == 2:
        mult += 1
    require(mult == 5*fac(4)**g, "multiplicity")
    budget = (16*g+11)*(20 if g == 2 else 22)
    exp = 48 if g == 2 else 70
    if control == "overclaim" and g == 2:
        exp -= 1
    target = 10**exp
    ceil_bound = (budget*v + 38*mult + 2*mult-1)//(2*mult)
    print(f"  transfer C={cost}  multiplicity={mult}")
    print(f"  sufficient exponent (analytic)={ceil_bound}")
    direct_bound = (tight*v+40*mult-1)//(2*mult)
    print(f"  sufficient exponent (direct)={direct_bound}")
    if g == 2:
        coarse = 4**37 * 70**8 * comb(42, 5) * 252**2 * 2**5
        require(coarse >= v and budget*coarse+38 < 2*10**52, "coarse bound")
        print(f"  coarse volume={coarse}  gap > 2^(-10^52) using one root only")
    require(budget*v+38*mult < 2*mult*target, f"insufficient budget for 10^{exp}")
    require(tight*v+38*mult < 2*mult*8*10**(exp-1), "sharpened bound")
    old = (67 if g == 2 else 92)
    print(f"  PASS  gap > 2^(-10^{exp})  old exponent / new exponent = 10^{old-exp}")
    print(f"  PASS  gap > 2^(-8*10^{exp-1})  exponent ratio = 1.25 * 10^{old-exp}")
    print()


# Exact Sylvester determinants for one-variable regression tests.
def det(matrix):
    a = [r[:] for r in matrix]
    n = len(a)
    sign, prev = 1, 1
    for k in range(n-1):
        if not a[k][k]:
            i = next((i for i in range(k+1, n) if a[i][k]), None)
            if i is None:
                return 0
            a[k], a[i] = a[i], a[k]
            sign = -sign
        pivot = a[k][k]
        for i in range(k+1, n):
            for j in range(k+1, n):
                x, rem = divmod(a[i][j]*pivot-a[i][k]*a[k][j], prev)
                require(rem == 0, "Bareiss division")
                a[i][j] = x
        prev = pivot
    return sign*a[-1][-1]


def principal(f):
    r = len(f)//2
    d = [(j-r)*c for j, c in enumerate(f)]
    return det([[0]*k+row+[0]*(2*r-1-k) for row in (f, d) for k in range(2*r)])


def toys(control):
    # The degree bounds in t,y are 4r,2r. Finite differences extract
    # the first nonzero t-coefficient on an exact interpolation grid.
    for m in [1, 0]:
        vals = [[principal([-t, 1, 0, 2+m-y, 0, 1, t]) for y in range(7)]
                for t in range(13)]
        power = [[F(0)]*7 for _ in range(13)]
        falling = [1]
        for j in range(13):
            for i, a in enumerate(falling):
                for y in range(7):
                    power[i][y] += F(a*vals[0][y], fac(j))
            vals = [[b-a for a, b in zip(u, v)] for u, v in zip(vals, vals[1:])]
            falling = [b-j*a for a, b in zip(falling+[0], [0]+falling)]
        k = next(j for j, v in enumerate(power) if any(v))
        leading = power[k]
        pol = [(y-m)**2*(y-m-4)**2 for y in range(7)]
        coeff = leading[-1]/pol[-1]
        require(k == 2 and coeff == 16 and leading == [coeff*x for x in pol], "toy initial form")
        print(f"toy m={m}  first t-order={k}  coefficient={coeff}*(y-{m})^2*(y-{m+4})^2")
        if m == 0:
            pass
    for t, y in product(range(5), range(3)):
        require(principal([t, 1-y, t]) == t*t*(4*t*t-(1-y)**2),
                "constant-minimum toy")
    print("toy continuous minimum  first t-coefficient=-(1-y)^2")
    print()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--control", choices=("support", "overclaim", "multiplicity"))
    args = parser.parse_args()
    print("PC-90252 | exact integer/rational audit | OMP_NUM_THREADS=1")
    print("Inputs accepted as theorems: Cárdenes Wuttig–Tindall and sparse resultant facts.")
    print("The proof supplies the universal arguments. External certificates are not rerun.")
    toys(args.control)
    for g in (2, 3):
        certify(g, args.control)
    if args.control:
        print("ERROR: injected control was accepted")
        sys.exit(2)
    print("All finite checks passed.\nPASS")


if __name__ == "__main__":
    try:
        main()
    except Invalid as err:
        print(f"FAIL: {err}", flush=True)
        sys.exit(1)
