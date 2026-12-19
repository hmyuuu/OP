#!/usr/bin/env python3
"""Finite exact checks for PC-90151. No stochastic simulation or dependencies."""
import os
for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[variable] = "1"

from fractions import Fraction as F
from itertools import product
import sys

if not __debug__:
    raise SystemExit("Refusing -O or -OO. Run python3 verify_all.py.")


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def negative(ok, label):
    """The proposed incorrect identity must fail the positive check."""
    try:
        check(ok, label)
    except ArithmeticError:
        print("REJECTED negative control - " + label)
    else:
        raise ArithmeticError("unexpectedly accepted: " + label)


def two(k):
    return F(2) ** k


# ln(2) = 2 atanh(1/3). Bound the omitted series by a geometric tail.
N = 22
L = 2 * sum(F(1, (2*k+1)*3**(2*k+1)) for k in range(N))
U = L + F(2, (2*N+1)*3**(2*N+1)) * F(9, 8)


def nonnegative(a, b):
    """Certify a+b*ln(2) >= 0. Refuse unresolved comparisons."""
    if min(a+b*L, a+b*U) >= 0:
        return True
    if max(a+b*L, a+b*U) < 0:
        return False
    raise ArithmeticError("unresolved logarithmic interval")


def cutoff():
    # Divide the two endpoint densities by K. Let the results be powers of
    # two, as are q and q^r, and take g in integer multiples of ln(2).
    # Work on an unordered pair, keeping *both* orientations.
    cases = 0
    witness = None
    for i, j, t, g, h in product(range(-2, 4), range(-2, 4),
                                 range(-3, 4), range(-2, 3), range(-2, 3)):
        f, fp, q, qr = two(i), two(j), two(t), F(1)
        lhs_log = (f*q - fp*qr)*(max(j, 0)-max(i, 0))
        constant = logcoef = leak = leaklog = F(0)
        for a, b, z, v, vr, G, H in ((i, j, f, q, qr, g, h),
                                      (j, i, fp, qr, q, h, g)):
            if a > 0:
                constant += z*(two(G)*vr-v)
                logcoef -= z*v*H
                if b <= 0:
                    # outgoing crossing, then incoming crossing
                    leak += two(H)*v
                    leaklog += a*vr
        good = nonnegative(constant+leak, logcoef+leaklog-lhs_log)
        check(good, ("cutoff edge", i, j, t, g, h))
        if not nonnegative(constant, logcoef-lhs_log):
            witness = (i, j, t, g, h)
        cases += 1
    print("PASS cutoff inequality with explicit crossing errors -", cases, "pairs")
    negative(witness is None, "drop both cutoff crossing errors")


def duality():
    # q/q^r=2^t, f/f'=2^(i-j). P=fq, Q=f'q^r.
    # In (9) the maximizing g=log(Q/P)+r is log(f'/f).
    count = wrong = 0
    for i, j, t in product(range(-3, 4), repeat=3):
        p, q = two(i+t), two(j)
        g = j-i
        check(p*two(g-t) == q and q*two(-g+t) == p, "dual exponential")
        D = (p-q)*(i+t-j)
        rhs = (p-q)*t
        value = (q-p)*g
        check(value == D-rhs and D >= 0, "entropy reversal")
        if rhs and value != D+rhs:
            wrong += 1
        count += 1
    print("PASS optimized reversed-edge identity -", count, "pairs")
    negative(wrong == 0, "reverse the inverse-temperature difference")


def defects():
    count = 0
    caught = False
    # beta_L=2, beta_R=3, raw incoming and outgoing in a grid.
    for left, right, dl, dr in product(range(-3, 13), range(-3, 13),
                                        range(6), range(6)):
        if 3*right-2*left < 0:
            continue
        j, k = left-dl, right+dr
        if j >= k:
            check(0 <= right <= k <= j <= left, "missing moments")
            check(dl+dr+(j-k) == left-right, "storage identity")
            count += 1
        if left+dl >= right+dr and left+dl > left:
            caught = True
    print("PASS simultaneous defects and storage -", count, "feasible cases")
    negative(not caught, "add the lost left moment to the current")


def determinant(mat):
    a = [list(map(F, row)) for row in mat]
    det = F(1)
    for i in range(len(a)):
        pivot = next((k for k in range(i, len(a)) if a[k][i]), None)
        if pivot is None:
            return F(0)
        if pivot != i:
            det = -det
            a[i], a[pivot] = a[pivot], a[i]
        det *= a[i][i]
        for k in range(i+1, len(a)):
            c = a[k][i]/a[i][i]
            a[k] = [u-c*v for u, v in zip(a[k], a[i])]
    return det


def sweep(x, marks):
    z = list(x)
    z[0] = marks[0]
    for i, y in enumerate(marks[1:]):
        b, p = (i, i+1) if i % 2 == 0 else (i+1, i)
        z[b], z[p] = z[b]+z[p]-y, y
    return z


def invert(x, target):
    n = len(x)
    a = [F(0)]*n
    a[-1] = target[-1]
    for i in range(n-2, -1, -1):
        a[i] = target[i]+a[i+1]-x[i+1]
    marks = [a[0]]
    for i in range(n-1):
        if i % 2 == 0:
            check(0 < a[i+1] < a[i], "odd turn")
            marks.append(a[i+1])
        else:
            check(0 < target[i] < x[i+1], "even turn")
            marks.append(target[i])
    return marks


def sweeps():
    boxes = columns = 0
    single_fails = False
    for n in range(4, 19, 2):
        zero = [0]*n
        jac = [sweep(zero, [int(j == k) for j in range(n)]) for k in range(n)]
        check(abs(determinant(jac)) == 1, "absolute sweep Jacobian")
        for bits in product((0, 1), repeat=4):
            # a=1, M=4. Ball and piston indices are zero and one mod 2.
            x = [[1, 4][bits[0]] if i%2 == 0 else [0, 4][bits[1]]
                 for i in range(n)]
            t = [[10, 11][bits[2]] if i%2 == 0 else [F(1, 4), F(1, 2)][bits[3]]
                 for i in range(n)]
            check(sweep(x, invert(x, t)) == t, "common target")
            boxes += 1
        # Backward induction gives the exact minimum mass reaching
        # site one, separately for each starting column. The componentwise
        # minimum is simultaneous: u affects only the source ball column
        # in the adjoint map. Minimize its affine payoff at an endpoint.
        pay = [F(1)] + [F(0)]*(n-1)
        for num in (1, 2):
            for i in range(n-1):
                b, p = (i, i+1) if i%2 == 0 else (i+1, i)
                pay[b], pay[p] = min((1-u)*pay[b]+u*pay[p]
                                      for u in (F(1, 4), F(3, 4))), pay[b]
            if num == 1 and pay[1] == 0:
                single_fails = True
        check(min(pay) >= F(1, 4**(2*(n-1))), "two reverse sweeps")
        columns += n
    print("PASS sweep Jacobians for even n=4..18,", boxes, "boxes,", columns, "columns")
    negative(not single_fails, "one reverse sweep drains every column")
    negative(abs(determinant(jac[:-1]+[jac[0]])) == 1, "duplicate a sweep coordinate")


def expansion():
    # Gamma recurrence with T=1 and m a free parameter. E[X^(k+1/2)]
    # is linear in m; both moment identities below are affine in m.
    # Recover the first two Taylor coefficients by differentiating an
    # exponentially tilted expectation, independently of (17).
    cases = 0
    slopes = []
    for alpha, m in product((F(1), F(1, 2)), (F(0), F(1), F(3, 5))):
        moments = {0: F(1), 1: m}  # key = twice the power
        for i in range(2, 9):
            moments[i] = (alpha + F(i-2, 2))*moments[i-2]

        def drift_times(k):
            # E[X^k * (-b(X))], b as in section 1
            a = 2*k
            return (moments[a+3]+(1+m)*moments[a+2]
                    -alpha*moments[a+1]-(alpha+moments[3])*moments[a])

        check(drift_times(0) == 0, "equilibrium bath drift")
        C = drift_times(1)
        B = drift_times(2)/2-alpha*C
        # Cross-check against the two-copy conductance integral.
        edge = (moments[4]-moments[2]**2 + moments[5]
                -2*moments[3]*moments[2]+m*moments[4])
        check(C == edge == alpha+(2*alpha+F(3, 4))*m, "linear coefficient")
        check(B == alpha+m*(alpha+(alpha+F(1, 2))*F(15, 8)
                              -alpha*F(3, 8)), "quadratic coefficient")
        slopes.append((C, B))
        cases += 1
    # Formal polynomial arithmetic truncated just past the relevant order.
    for (c, b), (d, e) in product(slopes, repeat=2):
        R, V = 1/c+1/d, b/c**3-e/d**3
        first, second = 1/R, -V/R**3
        check(R*first == 1 and R*second+V*first**2 == 0, "ceiling inversion")
        for sign, slope, quad in ((-1, c, b), (1, d, e)):
            s1, s2 = sign/slope, -quad/slope**3
            check(slope*s1 == sign and slope*s2+quad*s1**2 == 0, "signed tilt")
    print("PASS gamma recurrence and tilted flux -", cases,
          "coefficient sets,", len(slopes)**2, "ceiling inversions")
    negative(all(b/c**3 == 0 for c, b in slopes), "omit the cubic entropy correction")


def centering():
    cases = 0
    # Exact finite analogues of the centered bath Poisson equation.
    for weights in product(range(1, 4), repeat=3):
        gamma = [F(w, sum(weights)) for w in weights]
        mean = lambda xs: sum(z*p for z, p in zip(xs, gamma))
        speed = [F(0), F(1, 2), F(3)]
        lam = [1+v+mean(speed) for v in speed]
        for values in product(range(3), repeat=3):
            centered = [v-mean(values) for v in values]
            c = -mean([x/y for x, y in zip(centered, lam)])/mean([1/y for y in lam])
            h = [(x+c)/y for x, y in zip(centered, lam)]
            mh = [mean([(1+v+u)*(hi-hj) for u, hj in zip(speed, h)])
                  for v, hi in zip(speed, h)]
            check(mean(h) == 0 and mh == centered, "centered Poisson equation")
            cases += 1
    print("PASS centered one-bath Poisson equation -", cases, "instances")



def bulk_and_storage():
    # Squared nonnegative rate densities after multiplication by the
    # conditional equilibrium density. Check the common triangle both ways.
    count = 0
    for total in range(3, 27):
        for old in range(1, total-1):
            for new in range(1, total-old):
                forward = F(max(old, new), new*(total-old-new))*F(1, old)
                backward = F(max(new, old), old*(total-new-old))*F(1, new)
                check(forward == backward, "bulk conditional reversal")
                count += 1
    print("PASS bulk detailed-balance identity -", count, "triangle points")
    count = 0
    for d, r, beta in product(range(1, 6), range(1, 5), range(1, 6)):
        # Leading-order entropy optimization with w=v-u and R=r.
        v0 = F(d, 2*r)
        w0 = F(d*d, 4*beta*r)
        for i in range(21):
            v = F(i, 10)*v0
            check(beta*w0-(d*v-r*v*v) == r*(v-v0)**2, "storage maximum")
            count += 1
    print("PASS quadratic storage optimum -", count, "rational points")


def main():
    print("PC-90151 | finite checks with exact rationals and a series enclosure for ln(2)")
    cutoff()
    duality()
    defects()
    sweeps()
    expansion()
    bulk_and_storage()
    centering()
    print("PASS all finite checks. The mechanical limit interchange remains open.")


if __name__ == "__main__":
    main()
