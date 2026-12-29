#!/usr/bin/env python3
"""Exact check that mixed-state bosonic stellar rank is not additive (PC-90539).

Python 3 standard library only. No floating point is used in any decision.

Notation: x = |alpha|^2 = s*u with s = 3/2 and 0 <= u <= 1.
  C(u)  phase-averaged coherent state at intensity s*u       (stellar rank 0 mixture)
  D(u)  phase-averaged displaced single photon, same place   (stellar rank 1 mixture)
  M     = int_0^1 F(u) D(u) du,   F(u) = 3(1-u)^2 >= 0
        = int_0^1 m(u) C(u) du,   m(u) = 3u^2 + 2u - 1 = (3u-1)(u+1)
  P, Q  = coherent mixtures with densities max(m,0), max(-m,0), so M = P - Q
  R     = 2P - Q = M + P >= 0,  rho = R / Tr R
Claim: R(x)R = M(x)2P + 2P(x)M + Q(x)Q, so rank(rho(x)rho) <= 1, while rank(rho) = 1.
"""
from fractions import Fraction as Fr
from math import factorial
import sys

S = Fr(3, 2)
F = [Fr(3), Fr(-6), Fr(3)]          # coefficients of u^0, u^1, u^2
m = [Fr(-1), Fr(2), Fr(3)]
ROOT = Fr(1, 3)
failed = []


def check(name, ok):
    print(("PASS  " if ok else "FAIL  ") + name)
    if not ok:
        failed.append(name)


def mul(a, b):
    out = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def ev(p, u):
    return sum(c * u**k for k, c in enumerate(p))


def integral(p, a, b):
    return sum(c * (Fr(b)**(k + 1) - Fr(a)**(k + 1)) / (k + 1) for k, c in enumerate(p))


def L(f, s):
    """f + d/dx(x df/dx) in the variable u = x/s."""
    out = [Fr(0)] * len(f)
    for k, c in enumerate(f):
        out[k] += c
        if k:
            out[k - 1] += c * k * k / s
    return out


# --- exact integrals int_0^1 poly(u) exp(-s u) du = a + b*exp(-s), stored as (a, b) ---
def exp_moments(s, nmax):
    mom = [(1 / s, -1 / s)]
    for j in range(1, nmax + 1):
        a, b = mom[-1]
        mom.append((j * a / s, (j * b - 1) / s))
    return mom


def exp_integral(p, mom):
    return (sum(c * mom[k][0] for k, c in enumerate(p)), sum(c * mom[k][1] for k, c in enumerate(p)))


def fock_coherent(n, s):
    """Coefficients in u of e^{x} |<n|alpha>|^2 = x^n/n!."""
    return [Fr(0)] * n + [s**n / factorial(n)]


def fock_photon(n, s):
    """Coefficients in u of e^{x} |<n|D(beta)|1>|^2 = x^{n-1}(n-x)^2/n!."""
    if n == 0:
        return [Fr(0), s]
    f = factorial(n)
    return [Fr(0)] * (n - 1) + [s**(n - 1) * n * n / f, -2 * n * s**n / f, s**(n + 1) / f]


def photon_from_amplitude(n):
    """x-coefficients of n!*|c_n|^2, c_n = coefficient of z^n in (z - b)exp(bz), x = b^2.

    The Bargmann function of D(b)|1> is exp(-b^2/2)(z - b)exp(bz), b real."""
    amp = {}
    if n >= 1:
        amp[n - 1] = Fr(1, factorial(n - 1))
    amp[n + 1] = -Fr(1, factorial(n))
    sq = {}
    for i, a in amp.items():
        for j, b in amp.items():
            sq[i + j] = sq.get(i + j, 0) + a * b * factorial(n)
    return {k // 2: v for k, v in sq.items() if v and k % 2 == 0}


def representations_agree(f, dens, s, nmax):
    mom = exp_moments(s, nmax + 8)
    return all(
        exp_integral(mul(f, fock_photon(n, s)), mom) == exp_integral(mul(dens, fock_coherent(n, s)), mom)
        for n in range(nmax + 1))


NMAX = 60
print("A. M is both a displaced-photon mixture and a signed coherent mixture")
check("F >= 0 on [0,1]: F = 3(1-u)^2", F == [3 * c for c in mul([Fr(1), Fr(-1)], [Fr(1), Fr(-1)])])
check("F(1) = F'(1) = 0, so integration by parts leaves no boundary term",
      ev(F, 1) == 0 and F[1] + 2 * F[2] == 0)
check("F + d/dx(x dF/dx) = 3u^2 + 2u - 1 at s = 3/2", L(F, S) == m)
check("Fock law of D(b)|1> follows from its degree-1 Bargmann function, n = 0..%d" % NMAX,
      all(photon_from_amplitude(n) == {k: c for k, c in enumerate(fock_photon(n, Fr(1))) if c}
          for n in range(NMAX + 1)))
check("both forms of M have equal Fock weights in Q + Q*exp(-3/2), n = 0..%d" % NMAX,
      representations_agree(F, m, S, NMAX))

print("B. Signs, traces and positivity")
check("m = (3u-1)(u+1): negative on [0,1/3), positive on (1/3,1]", mul([Fr(-1), Fr(3)], [Fr(1), Fr(1)]) == m)
trP, trQ = integral(m, ROOT, 1), -integral(m, 0, ROOT)
trR = 2 * trP - trQ
print("      Tr P = %s, Tr Q = %s, Tr M = %s, Tr R = %s" % (trP, trQ, trP - trQ, trR))
check("Tr M = int F = 1 and Tr R = 59/27", trP - trQ == 1 == integral(F, 0, 1) and trR == Fr(59, 27))

print("C. Two-copy identity, coefficients in the basis PP, PQ, QP, QQ")


def tensor(a, b):
    return tuple(x * y for x in a for y in b)


def remainder(c):
    """(cP-Q)(x)(cP-Q) - M(x)cP - cP(x)M, with M = P - Q."""
    M, R, cP = (Fr(1), Fr(-1)), (Fr(c), Fr(-1)), (Fr(c), Fr(0))
    return tuple(r - a - b for r, a, b in zip(tensor(R, R), tensor(M, cP), tensor(cP, M)))


rem = remainder(2)
print("      R(x)R - M(x)2P - 2P(x)M =", dict(zip(("PP", "PQ", "QP", "QQ"), map(str, rem))))
check("the remainder is exactly Q(x)Q, a coherent mixture", rem == (0, 0, 0, 1))


def r_density(u):
    v = ev(m, u)
    return 2 * v if v > 0 else v


def pointwise(u, v):
    pu, pv = max(ev(m, u), Fr(0)), max(ev(m, v), Fr(0))
    qu, qv = max(-ev(m, u), Fr(0)), max(-ev(m, v), Fr(0))
    return r_density(u) * r_density(v) == ev(m, u) * 2 * pv + 2 * pu * ev(m, v) + qu * qv


grid = [Fr(k, 60) for k in range(61)]
check("the same identity holds for the densities on a 61 x 61 rational grid",
      all(pointwise(u, v) for u in grid for v in grid))
total = 2 * (1 * 2 * trP) + trQ**2
check("traces of the three positive terms add to (Tr R)^2 = %s" % trR**2, total == trR**2)

print("D. rho is not a mixture of pure Gaussian states")
# Exponential moments leave only coherent components; a positive measure on them
# must give a nonnegative mean to the square (1-u)^(2k).
K = 5
square = [Fr(1)]
for _ in range(2 * K):
    square = mul(square, [Fr(1), Fr(-1)])


def witness(w_neg, w_pos):
    p = mul(square, m)
    return w_neg * integral(p, 0, ROOT) + w_pos * integral(p, ROOT, 1)


w = witness(1, 2) / trR
print("      mean of (1-u)^%d in rho = %s (about %.6f)" % (2 * K, w, float(w)))
check("the mean of a square is strictly negative", w < 0)

print("E. Negative controls (each faulty input must be rejected)")
check("weight 1 instead of 2: remainder has a negative PP coefficient", remainder(1)[0] == -1)
check("weight 19/10: remainder still has a negative PP coefficient", remainder(Fr(19, 10))[0] < 0)
check("scale s = 1: the two forms of M disagree", not representations_agree(F, m, Fr(1), 10))
check("density 3u^2 + 2u - 9/10: the two forms of M disagree",
      not representations_agree(F, [Fr(-9, 10), Fr(2), Fr(3)], S, 10))
check("true coherent mixture P: the witness is not negative", witness(0, 1) > 0)
check("true coherent mixture Q: the witness is not negative", witness(-1, 0) > 0)
one = {(1,): 1}
two = {a + b: x * y for a, x in one.items() for b, y in one.items()}
check("pure state |1>|1>: Bargmann degree is 2, so pure-state additivity is untouched",
      max(map(sum, two)) == 2)

print()
if failed:
    print("RESULT: CHALLENGE NOT CONFIRMED (%d failed)" % len(failed))
    sys.exit(1)
print("Conclusion: rank(rho) = rank(rho (x) rho) = 1 < 1 + 1. The answer to PC-90539 is no.")
print("RESULT: CHALLENGE CONFIRMED")
