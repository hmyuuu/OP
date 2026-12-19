#!/usr/bin/env python3
"""PC-90403. Finite consistency checks, not a verification of PDE existence."""
import sys
from fractions import Fraction as F
from math import comb, prod

if not __debug__:
    raise SystemExit("Refusing optimized execution. Run without -O or -OO.")


def check(test, message):
    if not test:
        raise ValueError(message)


def negative(name, operation, expected):
    try:
        operation()
    except ValueError as error:
        check(str(error) == expected, "unexpected failure: " + str(error))
        print("REJECTED", name)
        return
    raise RuntimeError("negative control accepted: " + name)


# Gaussian rationals. Laurent polynomials in u=exp(i theta) are dictionaries
# mapping integer exponents to pairs (real part, imaginary part).
ZERO = (F(0), F(0))
ONE = (F(1), F(0))
I = (F(0), F(1))


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def mul(a, b):
    return a[0]*b[0] - a[1]*b[1], a[1]*b[0] + a[0]*b[1]


def conj(a):
    return a[0], -a[1]


def scale(a, s):
    return a[0]*s, a[1]*s


def inv(a):
    return scale(conj(a), F(1)/(a[0]**2 + a[1]**2))


def power(a, k):
    out = ONE
    for _ in range(k):
        out = mul(out, a)
    return out


def psum(*parts):
    out = {}
    for p in parts:
        for k, a in p.items():
            out[k] = add(out.get(k, ZERO), a)
    return {k: a for k, a in out.items() if a != ZERO}


def times(p, a):
    return {k: mul(x, a) for k, x in p.items() if x != ZERO and a != ZERO}


def bar(p):
    return {-k: conj(a) for k, a in p.items()}


def product(p, q):
    return psum(*({k+l: mul(x, y) for l, y in q.items()}
                  for k, x in p.items()))


def coeff(a, b, k):
    return psum(*(product(a[j], b[k-j]) for j in range(k+1)))


def test_frame(beta, z, order=14, wrong_wall=False):
    """Formal frames with nonconstant strain, and lower-frequency couplings.

    L=(M e)^+ solves L'=B(t) bar(L), R=1/L.  W here is the minus
    component scaled by 2 pi. V is the minus output scaled by (2 pi)^2.
    Extra lower-order terms test the frequency induction only.
    """
    B = [beta, (F(-2, 3), F(5, 7)), (F(1), F(-2))]
    L, R = [{1: ONE}], [{-1: ONE}]
    W, S, V = [{}], [{}], [{}]
    iz3 = power(inv(z), 3)
    for k in range(order):
        # M starts at the identity and has trace-free symmetric generator.
        dl = psum(*(times(bar(L[k-j]), B[j])
                    for j in range(min(k+1, len(B)))))
        dw = psum(times(R[k], conj(I)),
                  *(times(bar(W[k-j]), conj(B[j]))
                    for j in range(min(k+1, len(B)))))
        # S has linear-in-direction times W, plus regular forcing.
        ds = psum(S[k], coeff(L, W, k), {0: (F(k+1), F(1))})
        # Hessian term -2i(z^-3 L bar(W) + z bar(L) W).
        direct = coeff(L, [bar(p) for p in W], k)
        image = coeff([bar(p) for p in L], W, k)
        hess = times(psum(times(direct, iz3),
                          times(image, scale(z, -1 if wrong_wall else 1))),
                     scale(I, -2))
        dv = psum(hess, S[k], bar(V[k]), {0: (F(1), F(k))})
        for target, rhs in ((L, dl), (W, dw), (S, ds), (V, dv)):
            target.append(times(rhs, (F(1, k+1), F(0))))
        n = k+1
        remainder = psum(*(product(L[j], R[n-j]) for j in range(1, n+1)))
        R.append({j-1: scale(a, -1) for j, a in remainder.items()})
        check(not coeff(L, R, n), "inverse series")
        squared_length = coeff(L, [bar(p) for p in L], n)
        # The constant mode of |L|^2 is not the determinant. Recover it
        # separately as |coefficient of u|^2 - |coefficient of u^-1|^2.
        check(set(squared_length) <= {-2, 0, 2}, "frame bandwidth")
        det = ZERO
        for j in range(n+1):
            for h in (1, -1):
                a = L[j].get(h, ZERO)
                b = L[n-j].get(h, ZERO)
                det = add(det, scale(mul(a, conj(b)), h))
        check(det == ZERO, "frame determinant")
        check(all(abs(j) <= 2*n-1 for j in W[n]), "W bandwidth")
        check(all(abs(j) <= 2*n-2 for j in S[n]), "S bandwidth")
        check(all(abs(j) <= 2*n-2 for j in V[n]), "V bandwidth")
        negbeta = scale(beta, -1)
        extreme = scale(mul(conj(I), power(negbeta, n-1)), F(1, n))
        check(W[n].get(1-2*n, ZERO) == extreme and 2*n-1 not in W[n],
              "mutual coefficient")
        if n == 1:
            continue
        h = 2*n-2
        H = power(negbeta, n-2)
        for xi in (ONE, I, (F(-5, 4), F(2, 7))):
            measured = scale(add(mul(V[n].get(h, ZERO), xi),
                                 mul(V[n].get(-h, ZERO), conj(xi))), F(1, 2))
            expected = scale(add(mul(iz3, mul(conj(H), xi)),
                                 scale(mul(z, mul(H, conj(xi))), -1)),
                             F(1, n*(n-1)))
            check(measured == expected, "collision projection")


def weights_test(P, flip=False):
    nodes = [F(P+j, P) for j in range(P+1)]
    weights = [prod(-v/(u-v) for v in nodes if v != u) for u in nodes]
    if flip:
        weights[0] *= -1
    for k in range(P+1):
        check(sum(w*u**k for w, u in zip(weights, nodes)) == int(k == 0),
              "interpolation moments")
    check(sum(map(abs, weights)) <= 12**P, "weight sum")
    check(all(w == (-1)**j * comb(P+j-1, j) * comb(2*P, P-j)
              for j, w in enumerate(weights)), "closed form weights")


def moment_test(wrong_power=False):
    """Compare (7) to (24) using mean-zero formal signed sources.

    Each path starts at the origin, so powers above n vanish modulo t^(n+1).
    These arbitrary paths check the kernel identity, not Euler dynamics.
    """
    n = 12
    z = (F(2, 5), F(1, 2))
    paths = [
        (1, [ZERO, (F(2), F(-1)), (F(1, 2), F(2, 3))]),
        (-3, [ZERO, (F(1), F(3)), ZERO, (F(2, 7), F(-1))]),
        (2, [ZERO, (F(2, 5), F(0)), (F(-1), F(1))]),
    ]
    check(sum(m for m, _ in paths) == 0, "monopole")

    def convolution(a, b):
        result = [ZERO]*(n+1)
        for k, x in enumerate(a):
            for j, y in enumerate(b[:n+1-k]):
                result[k+j] = add(result[k+j], mul(x, y))
        return result

    def reciprocal(a):
        r = [inv(a[0])]
        for k in range(1, n+1):
            total = ZERO
            for j in range(1, min(k+1, len(a))):
                total = add(total, mul(a[j], r[k-j]))
            r.append(scale(mul(total, r[0]), -1))
        return r

    exact = [ZERO]*(n+1)
    moments = [[ZERO]*(n+1) for _ in range(n+1)]
    for mass, path in paths:
        pbar = list(map(conj, path))
        direct = reciprocal([z] + [scale(v, -1) for v in path[1:]])
        wall = convolution(pbar, reciprocal(
            [ONE] + [scale(mul(z, v), -1) for v in pbar[1:]]))
        for j in range(n+1):
            exact[j] = add(exact[j], scale(add(direct[j], wall[j]), mass))
        term = [ONE]
        for h in range(1, n+1):
            term = convolution(term, path)
            for j in range(n+1):
                moments[h][j] = add(moments[h][j], scale(term[j], mass))
    for j in range(n+1):
        reconstructed = ZERO
        for h in range(1, n+1):
            moment = moments[h][j]
            direct = mul(power(inv(z), h+1), moment)
            wall = mul(power(z, h if wrong_power else h-1), conj(moment))
            reconstructed = add(reconstructed, add(direct, wall))
        check(exact[j] == reconstructed, "moment powers")


def exponent_test(upper_error=9990):
    # Positive margins are measured in J or b n. All comparisons are exact.
    lam = 2**24
    check(F(lam, 8) - 1 > upper_error, "future tail")
    check(12000-1 > upper_error and 2*5000-1 > upper_error,
          "derivative expansion")
    check(400-3*120-3 > 10 and 200-3*60-3 > 10, "packet norms")
    check(40-10 > 10, "interpolation leading slope")
    check(3*lam//8 > 120+1, "inner rotation gap")
    check(5000+600+1 < 5602 < upper_error, "fixed diagonal")
    diag = 12000+5602
    same = 2*diag - (12000+4990)
    cross = diag+1+F(diag-12000, lam)
    check((diag, same) == (17602, 18214), "block arithmetic")
    check(max(diag, same, cross) < 18500, "triangular inverse")
    check(12000+upper_error > 18500, "upper block too large")
    check(18500 < 19000, "inverse margin")
    # The normalized probability estimates of (18).
    check(14 > 12+1, "pair mesh")
    pair = 2*14+4-4*12
    boundary = 14+2-2*12
    check((pair, boundary) == (-16, -8), "net exponents")
    check(12+10 >= 22 and 2*12-1 > 22 and 24-1 > 22,
          "rectangle control")
    rectangle = 2-2*22+12+24
    check(rectangle == -6, "rectangle probability")
    check(12 > 10+1 and 30-10 > 14 and 30-2*10-1 > 0,
          "inverse estimates")
    check(20 > 14 and 20 > 12 and 40-10 > 20 and 19 > 10,
          "polynomial perturbation")
    check(30-11 > 18 > 14 and 18-10-1 == 7 and 30-10 > 18,
          "sublevel disks")
    for d in range(1, 33):
        degree = 0
        for u in range(-d, d+1):
            for v in range(-d, d+1):
                check(min(d+u, d+v) >= 0, "negative power after clearing")
                degree = max(degree, (d+u)+(d+v))
        check(2*degree**2 == 32*d*d, "resultant degree")
    return same, cross, pair, boundary, rectangle


def main():
    print("PC-90403 | exact finite checks")
    for P in (2, 3, 5, 8, 13, 21, 32, 48):
        weights_test(P)
    print("PASS radial extrapolation at degrees 2,3,5,8,13,21,32,48")
    frames = [
        ((F(1), F(0)), (F(1, 2), F(0))),
        ((F(0), F(-2)), (F(0), F(3, 4))),
        ((F(2, 3), F(-3, 5)), (F(2, 5), F(-1, 2))),
    ]
    for beta, z in frames:
        check(F(1, 4) <= mul(z, conj(z))[0] <= F(9, 16), "observer radius")
        test_frame(beta, z)
    print("PASS reciprocal, determinant, bandwidth and mixed projection")
    print("     3 formal frames, orders 2..14, 3 real control vectors per order")
    for r in (F(3, 4), F(17, 20)):
        check(r**(-3)-r > 0, "wall gap")
    print("PASS direct minus image at 3/4 and 17/20")
    moment_test()
    print("PASS direct and image moment expansions through degree 12")
    same, cross, pair, boundary, rectangle = exponent_test()
    print("PASS triangular inverse exponents", same, "and", cross, "< 18500")
    print("PASS probability exponents", pair, boundary, rectangle)
    print("PASS isolation, sublevel disks, perturbation, rotation gap and degree estimates")
    negative("wrong wall power", lambda: moment_test(True), "moment powers")
    negative("wrong image sign", lambda: test_frame(*frames[2], wrong_wall=True),
             "collision projection")
    negative("sign-flipped radial weight", lambda: weights_test(8, True),
             "interpolation moments")
    negative("weak upper-right estimate", lambda: exponent_test(6000),
             "upper block too large")
    print("PASS finite checks only. Eventual absence of zeros remains open.")


if __name__ == "__main__":
    main()
