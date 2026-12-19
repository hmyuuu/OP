#!/usr/bin/env python3
"""Exact auxiliary checks for proof.md. No simulation or non-stdlib imports."""
import os
import sys

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"
if sys.flags.optimize:
    raise SystemExit("Refusing optimized Python. Run without -O or -OO.")

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import isqrt


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def negative(label, test):
    try:
        test()
    except ValueError as exc:
        print("REJECT", label, "-", exc)
        return
    raise RuntimeError("negative control passed: " + label)


def scalar():
    # Tensor interpolation in (r,u,L^2). Degree <= 2 in each.
    for r, u, l2 in product(map(F, range(3)), repeat=3):
        j = (1 + r*r + l2)/2
        b, v = j - r*u, j - u*u
        require(2*b - v == (r-u)**2 + (1+l2-r*r)/2, "variance identity")
        require(F(4, 3)*b*b - 2*b + F(3, 4) == (4*b-3)**2/12,
                "completed square")
        require(b*b - 2*b + F(3, 4) == (b-F(1, 2))*(b-F(3, 2)),
                "B interval")
    for s, a, vratio in product((1, 2, 3), (F(0), F(3, 7), F(2), F(1000)),
                                (F(1), F(7, 6), F(4, 3))):
        c2 = (a*a + 1 + F(1, s))/(a*a + vratio) - 1
        require(0 <= c2 <= 1 and c2*a*a <= 1, "noise scale")
        require((1+c2)*(a*a+vratio)-a*a-1 == F(1, s), "correction budget")
    normal = 2*F(1, 4)*(F(1, 2)+F(1, 2))
    minimum = (4/(2-normal)-2)/2
    require(minimum == F(1, 3), "large-radius lower bound")
    print("PASS scalar identities and limiting per-channel budget =", minimum)
    negative("five-setting scalar budget", lambda: require(
        F(1, 4) >= minimum, "1/4 < 1/3"))


def taper():
    # The sums are polynomials in R of degree at most five by finite
    # summation of monomials. Six distinct integer tests certify identity.
    for r in range(1, 7):
        w = [i*(r-i) for i in range(r+1)]
        energy = sum(x*x for x in w)
        defect = sum((a-b)**2 for a, b in zip(w, w[1:]))
        require(30*energy == r**5-r and 3*defect == r**3-r, "taper identity")
        if r >= 2:
            for m in (2, 3, 4):
                ratio = F(4*(m-1)*defect, m*energy)
                require(ratio == F(40*(m-1), m*(r*r+1)) <= F(30, r*r),
                        "normalized defect ratio")
    print("PASS polynomial taper identities, degrees <= 5")


def discrete_block(break_index=False):
    """Exact non-Gaussian model of the column indexing and tapered sum.

    One active slot chosen uniformly among the local correction and three
    incoming coordinates, with independent sign. Multiply complex numbers
    by five to store them as integer (real, imaginary) pairs. For two
    channels take the product of two copies of this one-channel law.
    """
    weights = [0, 3, 4, 3, 0]
    direction_denominator = [None, 1, 3, 5, 1]
    # At q=1,4 use a fixed unit direction. At q=2,3 take i times the
    # phase of the equalized value. The first two partial radii are 6,10.
    dim = 16
    gr = [[0]*dim for _ in range(dim)]
    gi = [[0]*dim for _ in range(dim)]
    means = [[0, 0] for _ in range(dim)]
    hist = Counter()
    rows = err_sum = 0
    for codes in product(range(8), repeat=4):
        ar = ai = er = ei = xr = xi = 0
        values = []
        for q, code in enumerate(codes, 1):
            slot, bit = divmod(code, 2)
            sign = 1 - 2*bit
            if q in (1, 4):
                dr, di = 10*sign, 0
            else:
                den = direction_denominator[q]
                require(ar % den == ai % den == 0, "exact tangent division")
                dr, di = -sign*ai//den, sign*ar//den
            require(dr*dr+di*di == 100, "unit slot rescaling")
            col = 4*(q-1)+slot
            values.append((col, dr, di))
            # Local C_q and incoming G_(q-1) carry different input weights.
            weight = weights[q if slot == 0 else q-1]
            if break_index and q == 2 and slot != 0:
                weight = weights[q]
            xr += weight*dr
            xi += weight*di
            ar += weights[q]*dr
            ai += weights[q]*di
            if slot != 0:
                er += (weights[q-1]-weights[q])*dr
                ei += (weights[q-1]-weights[q])*di
        require((xr, xi) == (ar+er, ai+ei), "wrong incoming round weight")
        require(ar*ar+ai*ai == 25*4*34, "equalized moduli")
        for j, u, v in values:
            means[j][0] += u
            means[j][1] += v
            for l, h, k in values:
                gr[j][l] += u*h + v*k
                gi[j][l] += u*k - v*h
        err_sum += er*er + ei*ei
        hist[xr*xr+xi*xi] += 1
        rows += 1
    require(all(u == v == 0 for u, v in means), "column means")
    for j, l in product(range(dim), repeat=2):
        require(gr[j][l] == 25*rows*(j == l) and gi[j][l] == 0, "column Gram")
    denom = 25*rows*136
    require(sum(a*c for a, c in hist.items()) == denom, "input normalization")
    require(F(err_sum, denom) == F(60, 136), "mean squared residual")
    # Independent copies give E(|X|-|Y|)^2 = 2 - 2(E|X|)^2.
    # Integer square roots bracket the latter quantity rigorously.
    scale = 10**12
    lower = sum(c*isqrt(a*scale**2) for a, c in hist.items())
    upper = lower + rows
    divisor = 25*136*(scale*rows)**2
    lo = 2-F(2*upper**2, divisor)
    hi = 2-F(2*lower**2, divisor)
    require(0 < lo <= hi < F(30, 17) and hi-lo < F(1, 10**11),
            "amplitude interval")
    require(hi <= F(4*err_sum, denom), "taper bound")
    print("PASS discrete four-round model,", rows, "rows per channel, Gram I_16")
    print("     squared amplitude distance in [%d, %d] / 10^9" %
          (lo*10**9 // 1, -((-hi*10**9) // 1)))


def transpose(a):
    return list(map(list, zip(*a)))


def multiply(a, b):
    return [[sum(x*y for x, y in zip(r, c)) for c in transpose(b)] for r in a]


def combine(a, b, sign=1):
    return [[x+sign*y for x, y in zip(r, s)] for r, s in zip(a, b)]


def norm2(a):
    return sum(x*x for r in a for x in r)


def tri(a, diagonal=F(1, 2)):
    return [[x*(diagonal if i == j else int(i < j)) for j, x in enumerate(r)]
            for i, r in enumerate(a)]


def cholesky(diagonal=F(1, 2)):
    # Prescribe rational A=(I+T) with real diagonal and positive factor.
    # This also checks the rowwise truncated-vector calculation.
    for n in (2, 5, 9):
        t = [[F(((3*i+7*j) % 11)-5, 2048) if i <= j else F(0)
              for j in range(n)] for i in range(n)]
        identity = [[F(i == j) for j in range(n)] for i in range(n)]
        a = combine(identity, t)
        delta = combine(multiply(transpose(a), a), identity, -1)
        quadratic = multiply(transpose(t), t)
        linear = tri(delta, diagonal)
        require(combine(linear, tri(quadratic, diagonal), -1) == t,
                "triangular factor reconstruction")
        require(norm2(delta) <= F(1, 64) and norm2(t) <= 4*norm2(delta),
                "small Gram regime")
        v = [[F(i+1, 2*n)] for i in range(n)]
        for i, r in enumerate(multiply(linear, v)):
            tail = [[x[0]*(int(j > i)+F(int(j == i), 2))]
                    for j, x in enumerate(v)]
            require(multiply(delta, tail)[i] == r, "truncated row")
        require(norm2(multiply(combine(t, linear, -1), v))
                <= 16*norm2(delta)**2*norm2(v), "quadratic remainder")
    print("PASS ordered triangular factor and truncated rows, dimensions 2, 5, 9")


def constants():
    require(16**4*27*(16+2+2) < 2**26, "entry moment")
    require(7*64*2**26 <= 2**35, "directional moment")
    require(4*(2**35+2) <= 2**38, "projected Gram variance")
    # For x>=1/8, 1+sqrt(1+x) <= 2+x <= (128+8)x^2.
    require(2*64+8 <= 200 and 200*2**38 <= 2**46, "exceptional event")
    require(12 <= 4**2 and F(12, 2**54*4) < F(1, 2), "block size")
    err = F(4*2**19, 2**27)+F(144*2**46, 2**54)+F(2*4, 2**27)
    require(err <= F(5, 8), "column constant")
    require(30*(1+F(2, 2**27))**2 <= 36, "maximum ideal distance")
    require(6+8*F(5, 8) == 11 and 4*2*2*2**54 == 2**58, "tail constants")
    # Exponents in the five-setting union bound.
    require(3*(4+5)+4*2*5 == 67 and 5-4 == 1, "net exponents")
    require(67*60-100*(60-15) < -1 and 67-100 < 0, "uniform net bound")
    for n in (2, 3, 5, 13):
        vals = [F(i*i-3*i, 7) for i in range(n-1)]
        vals.append(-sum(vals))
        bracket = 2*sum((x-y)**2 for i, x in enumerate(vals) for y in vals[:i])
        require(bracket == 2*n*sum(x*x for x in vals), "bracket identity")
    print("PASS moment, norm, tail and five-basis constants")
    print("     coefficient in (9) <=", err, "< 5/8")
    print("PASS traceless diagonal commutator sums, dimensions 2, 3, 5, 13")


def main():
    scalar()
    taper()
    discrete_block()
    negative("one shifted taper index", lambda: discrete_block(True))
    cholesky()
    negative("full diagonal in triangular extraction", lambda: cholesky(F(1)))
    constants()
    print("All exact auxiliary checks passed. Analytic arguments are in proof.md.")


if __name__ == "__main__":
    main()
