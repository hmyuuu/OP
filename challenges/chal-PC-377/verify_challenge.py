#!/usr/bin/env python3
"""PC-377. Offline, single-threaded certificate using exact rational arithmetic."""

import os
for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[variable] = "1"

from fractions import Fraction as F
from math import factorial

T = F(1, 2)
ORDER = 28
P = ((F(1, 10), -F(3, 10)), (-F(3, 10), F(9, 10)))
Q = ((F(1, 2), -F(1, 2)), (-F(1, 2), F(1, 2)))


def check(truth, description):
    if not truth:
        raise ArithmeticError(description)


def product(left, right):
    return tuple(tuple(sum(x*y for x, y in zip(row, col))
                       for col in zip(*right)) for row in left)


def kernel_coefficients(V):
    """Coefficients of exp(t) K_0(t)/t, in increasing powers of t."""
    (a, off), (other, d) = V
    check(off == other and off < 0 and product(V, V) == V and a+d == 1,
          "Expected a real rank-one orthogonal projector with negative off-diagonal")
    # In the nominal drift the lower link is -1. The derivative of its
    # characteristic discriminant at the EP is 4i V_12, which is nonzero.
    b = -off
    return (b, (a+d)/2, b/6)


def certify_kernel():
    C = ((1, 0), (0, 1), (1, 1))
    check(product(tuple(zip(*C)), C) == ((2, 1), (1, 2)), "Port damping")
    p, q = kernel_coefficients(P), kernel_coefficients(Q)
    check(P != Q, "Projectors must differ")
    # For detunings (+1,-1), every integrand has phase magnitude <= t.
    # Hence cos(phase) >= 1 - t^2/2 >= 7/8 on the entire interval.
    c, ratio = 1 - T*T/2, F(7, 6)
    diff = tuple(c*y - ratio*x for x, y in zip(p, q))
    check(diff == (F(7, 80), -F(7, 48), F(7, 480)), "Polynomial identity")
    d0, d1, d2 = diff
    check(d1 < 0 and d2 >= 0 and d0 + d1*T == F(7, 480), "Uniform lower bound")
    print("PASS  C^T C = [[2, 1], [1, 2]]. All nominal amplitude decay rates are 1.")
    print("PASS  P and Q are distinct rank-one projectors. Both unfold the EP.")
    print("PASS  (7/8 K_Q,0 - 7/6 K_P,0) / (t exp(-t)) = 7(6-10t+t^2)/480")
    print("      Lower bound on 0 < t <= 1/2 is 7/480.")
    print(f"      Strict QFI factor from the kernel comparison > {ratio**2}.")


def real_generator(V, detunings):
    """For a unit flat pulse solve x'=A x+e1, z'=A z+V x from rest.

    A = [[-1-i*d1, 0], [-1, -1-i*d2]]. Up to a global phase, z_2 is
    the derivative of the second output. Use real blocks (Re x, Im x,
    Re z, Im z). This calculation does not use the convolution formula.
    """
    B = [[F(0) for _ in range(8)] for _ in range(8)]
    for base in (0, 4):
        for j, delta in enumerate(detunings):
            r, i = base+j, base+2+j
            B[r][r] = B[i][i] = -1
            B[r][i], B[i][r] = delta, -delta
        B[base+1][base] = B[base+3][base+2] = -1
    for base in (0, 2):
        for i in range(2):
            for j in range(2):
                B[base+4+i][base+j] = V[i][j]
    return B


def flat_pulse_qfi(V, detunings):
    """Rigorous rational interval for 4 integral |z_2(t)|^2 dt on [0,T]."""
    B = real_generator(V, detunings)
    # Term j is B^(j-1) e1 * T^j / j!, multiplying (t/T)^j.
    term = [T] + [F(0)]*7
    terms = []
    for j in range(1, ORDER+1):
        terms.append((term[5], term[7]))
        term = [T*sum(a*b for a, b in zip(row, term))/(j+1) for row in B]
    estimate = 4*T*sum((a*c+b*d)/(i+j+1)
                       for i, (a, b) in enumerate(terms, 1)
                       for j, (c, d) in enumerate(terms, 1))
    # Uniform tail bound in each real component by a geometric majorant.
    m = T*max(sum(map(abs, row)) for row in B)
    check(m < ORDER+2, "Tail ratio must be below one")
    tail = T*m**ORDER / factorial(ORDER+1) / (1 - m/(ORDER+2))
    peak = sum(max(abs(a), abs(b)) for a, b in terms)
    error = 8*T*tail*(2*peak+tail)  # Two real squares, factor 4 in QFI.
    check(estimate > error and error < F(1, 10**16), "Insufficient precision")
    return estimate-error, estimate+error


def outward(interval, digits=13):
    lo, hi = interval
    scale = 10**digits
    a, b = (lo*scale)//1, -((-hi*scale)//1)
    return f"[{a//scale}.{a%scale:0{digits}d}, {b//scale}.{b%scale:0{digits}d}]"


def main():
    certify_kernel()
    ep = flat_pulse_qfi(P, (0, 0))
    same = flat_pulse_qfi(P, (1, -1))
    rotated = flat_pulse_qfi(Q, (1, -1))
    check(same[1] < ep[0], "Fixed projector ordering")
    check(rotated[0] > F(49, 36)*ep[1], "Rotated projector ordering")
    print(f"Independent flat-pulse check, T = N = 1/2, Taylor order {ORDER}")
    for name, interval in (("EP       P", ep), ("regular  P", same), ("regular  Q", rotated)):
        print(f"  {name}    QFI in {outward(interval)}")
    print("PASS  regular P < EP P < (36/49) regular Q")
    print("The all-detunings proof is in challenge.md. The three intervals test one pulse.")


if __name__ == "__main__":
    main()
