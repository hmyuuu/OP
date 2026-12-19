#!/usr/bin/env python3
"""Finite and numerical certificates for proof.md. Python 3, standard library.
No finite computation here decides the infinite-volume conjecture.
"""
import os
for env_name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[env_name] = "1"

from fractions import Fraction as Q
from math import gcd, isqrt

if not __debug__:
    raise SystemExit("Run without -O or -OO")


class CheckFailure(Exception):
    pass


def check(truth, msg):
    if not truth:
        raise CheckFailure(msg)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def solve(matrix, rhs):
    a = [row[:] + [s] for row, s in zip(matrix, rhs)]
    n = len(a)
    for i in range(n):
        k = next((k for k in range(i, n) if a[k][i]), None)
        check(k is not None, "singular test matrix")
        a[i], a[k] = a[k], a[i]
        a[i] = [v/a[i][i] for v in a[i]]
        for j in range(n):
            if j != i and a[j][i]:
                c = a[j][i]
                a[j] = [y-c*x for x, y in zip(a[i], a[j])]
    return [row[-1] for row in a]


def jacobi_test(cosine, sine, energy, bad=False):
    n = 22
    b = [Q(0), 2*sine]
    for _ in range(1, n):
        b.append(2*cosine*b[-1]-b[-2])
    check(cosine**2+sine**2 == 1 and all(b[1:]), "test rotation")
    u = [Q(1), energy/b[1]]
    v = [Q(0), 1/b[1]]
    for j in range(1, n-1):
        for f in (u, v):
            f.append((energy*f[-1]-b[j]*f[-2])/b[j+1])
    H = [[Q(0)]*n for _ in range(n)]
    for i in range(n):
        for j in range(i-1, -1, -2):
            H[i][j] = (-1)**((i-j-1)//2)/b[(i+j+1)//2]
    if bad:
        H[3][0] *= -1
    check([dot(row, u) for row in H] == v, "second solution")
    for j in range(1, n):
        check(b[j]*(u[j-1]*v[j]-v[j-1]*u[j]) == 1, "Wronskian")
    count = 0
    for q in range(1, n):
        for h in range(1, min(q, n-q, 5)+1):
            I = range(q-h, q+h)
            K = [[H[i][j]-H[j][i] for j in I] for i in I]
            for i in range(h):
                for j in range(h):
                    check((-1)**(h+i+j)*K[2*i][2*h-1-2*j] == 1/b[q+i-j],
                          "reversed block")
            value = dot(u[q-h:q+h], solve(K, v[q-h:q+h]))
            check(value == dot(u[:h], u[:h]), "window identity")
            count += 1
    return count


def finite_checks():
    count = 0
    for a, b, c in ((3,4,5), (-5,12,13), (8,15,17)):
        for e in (Q(-7,4), Q(0), Q(2,3)):
            count += jacobi_test(Q(a,c), Q(b,c), e)
    print("PASS exact recurrence, Wronskians, reversed blocks and", count, "window identities")
    try:
        jacobi_test(Q(3,5), Q(4,5), Q(2,3), bad=True)
    except CheckFailure as err:
        check(str(err) == "second solution", "wrong control failure")
        print("PASS negative control rejected a flipped H[3,0] sign")
    else:
        raise CheckFailure("mutated recurrence was accepted")
    # Check combinatorics of the dyadic squares, independently of the phases.
    for h in range(1, 121):
        parts = [(0, 2*h)]
        depth = {}
        j = 0
        while parts:
            nxt = []
            for lo, hi in parts:
                if hi-lo < 2:
                    continue
                mid = (lo+hi)//2
                for row in range(mid, hi):
                    for col in range(lo, mid):
                        if (row-col) % 2:
                            check((row,col) not in depth, "duplicate dyadic pair")
                            depth[row,col] = j
                            t = (row+col+1)//2
                            check(max(row-t, t-col-1)*2**j < h, "one-sided strip")
                nxt.extend([(lo, mid), (mid, hi)])
            parts = nxt
            j += 1
        check(len(depth) == h*h, "dyadic partition incomplete")
    print("PASS dyadic partition and one-sided strips for 1 <= h <= 120")


def return_checks():
    # Check the centered primitive of the rational Fourier differences in
    # Section 5. Store 2Q*d_l/i so every difference has integer entries.
    examples = 0
    for q in range(2, 65):
        for p in range(1, q):
            if gcd(p, q) != 1:
                continue
            d = [None]*(2*q)
            for parity in (0, 1):
                u, value = parity, 0
                for _ in range(q):
                    check(d[u] is None, "premature cycle")
                    d[u] = value
                    l = (u+p) % (2*q)
                    value -= 2*q*(l == 0)-1-(-1)**l
                    u = (u+2*p) % (2*q)
                check(value == 0 and u == parity, "Fourier cycle")
                shift = Q(sum(d[parity::2]), q)
                for u in range(parity, 2*q, 2):
                    d[u] -= shift
            check(max(map(abs,d)) <= 4*q, "rational Fourier bound")
            for l in range(2*q):
                check(d[l-p]-d[(l+p) % (2*q)] == 2*q*(l == 0)-1-(-1)**l,
                      "rational difference equation")
            examples += 1
    print("PASS parity cycles and centered Fourier differences for", examples, "coprime pairs")

    # Exact rational tails with 11 stored digits. Do not use the last
    # convergent as a window. Test the separation constants via residues.
    tests = 0
    for mask in range(64):
        digits = [1+((mask >> j) & 1) for j in range(6)]
        for a in (1, 3, 4, 8, 13, 32, 101):
            p, q = [1,0], [0,1]
            for digit in digits + [1, a, 2, 1, 2]:
                p.append(digit*p[-1]+p[-2])
                q.append(digit*q[-1]+q[-2])
            p, q = p[1:], q[1:]
            D = [abs(t*p[-1]-s*q[-1]) for s, t in zip(p,q)]
            k = 7
            h, n = q[k-5], q[k]
            check(n >= 8*h and D[k-6] >= max(13*D[k], 8*D[k-1]), "return ratios")
            check(q[k-1]+q[k-6] <= n-h, "distinct windows")
            for m in range(1,max(1,a//4)+1):
                for t in range((m*n-h+1)//2,m*n):
                    residue = (t*p[-1]) % q[-1]
                    check(3*min(residue,q[-1]-residue) >= m*D[k], "multiple return")
                tests += 1
    print("PASS exact continued-fraction separation tests on", tests, "return windows")


PI_UP = Q(22,7)
UNIT = 10**14


def floor_grid(x):
    return (x.numerator*UNIT)//x.denominator


def ceil_grid(x):
    return -floor_grid(-x)


def atanh_lower(t, n=18):
    check(0 <= t < 1, "atanh range")
    a, s = t, Q(0)
    for j in range(n):
        s += a/(2*j+1)
        a *= t*t
    return s


def kernel_check():
    z = Q(3,5)
    b = z*z+Q(1,4)
    gram = PI_UP/(2*z)+4*PI_UP*z*(PI_UP**2/6)/64
    check(gram < Q(168,100)**2, "smoothed kernel Gram")
    err = [Q(1,d)-atanh_lower(Q(d)/(d*d+b)) for d in (1,2,3)]
    check(2*dot(err,err) < Q(391,1000)**2, "near kernel norm")
    r = 2*b*(Q(1,64)+Q(1,32))
    c = 2*b*(Q(1,64)+Q(1,256))
    check(r*c < Q(37,1000)**2, "far kernel norm")
    check(1680+391+37 < 2110, "cross constant")
    print("PASS cross-kernel norm < 2.110 for separations 8, 1, 1")


def weight(x):
    return (1+Q(3,20)*x)/(1+x)


def transfer_check():
    # On each interval take numerator factors at the right endpoint,
    # decreasing summands at the left. The tail uses sum_{a>N} a^-3.
    steps, N = 512, 64
    max1, max2 = Q(0), Q(0)
    for j in range(steps):
        l, r = Q(j,steps), Q(j+1,steps)
        pref = (1+r)/weight(r)
        u = v = ceil_grid(Q(1,2*N*N))
        for a in range(1,N+1):
            t = a+l
            base = 1/(t*t*(t+1))
            u += ceil_grid(base)
            v += ceil_grid(base*weight(1/t))
        max1 = max(max1, pref*u/UNIT)
        max2 = max(max2, pref*v/UNIT)
    check(max1 < Q(66,100), "P(id)/w")
    check(max2 < Q(405,1000), "P(id*w)/w")
    g = 1+sum(Q(2,2**j+1) for j in range(1,11))+Q(2,2**10)
    check(g < Q(255,100), "P(g)")
    check(g*max1 < Q(17,10), "first weighted step")
    t = Q(405,1000)
    check(4*PI_UP*Q(17,10)*t**4/(1-t) < 1, "sum of iterates")
    print("PASS Gauss transfer bounds P(id)/w < 0.66, P(id*w)/w < 0.405, P(g) < 2.55")


def integral_check():
    # All quantities rounded outward on an integer grid or kept rational.
    y = Q(1,3)
    ln2_low = 2*atanh_lower(y)
    ln2_high = ln2_low + 2*y**37/(37*(1-y*y))
    check(Q(693,1000) < ln2_low < ln2_high < Q(694,1000), "log 2")
    levy_hi = PI_UP**2/(12*ln2_low)
    check(levy_hi < Q(119,100), "Levy constant")
    c = Q(165,169)
    A = Q(5**5,6**6)
    B = Q(11,12)**6 * Q(UNIT,isqrt(11*UNIT*UNIT))
    total, n = 0, 512
    for j in range(1,n+1):
        x = Q(j,n)
        u = A*(1+x*weight(x))+B*Q(211,100)*x
        check(0 < u < c, "integrand positivity")
        # Reduce c/u by powers of two before applying the positive series.
        y, k = c/u, 0
        while y >= 2:
            y /= 2
            k += 1
        lower = k*ln2_low + 2*atanh_lower((y-1)/(y+1), 9)
        total += floor_grid(lower/(1+x))
    bound = Q(total, n*UNIT)/ln2_high
    check(bound > Q(1471,1000), "Gauss log gain")
    check(bound - Q(4,1000) > Q(1463,1000), "finite-test slack")
    rate = Q(133,1000)
    check(rate*11 == Q(1463,1000), "gain conversion")
    check(rate/(rate+Q(119,100)) > Q(1,10), "dimension bound")
    print("PASS normalized log integral >", str((bound*10**6)//1)+" / 1000000")
    print("PASS exponent conversion (133/1000) / (133/1000 + 119/100) = 133/1323 > 1/10")
    try:
        check(bound > Q(2), "inflated bound")
    except CheckFailure:
        print("PASS negative control rejected a claimed integral certificate > 2")
    else:
        raise CheckFailure("overstated certificate survived")


if __name__ == "__main__":
    finite_checks()
    return_checks()
    kernel_check()
    transfer_check()
    integral_check()
    print("PASS all finite checks. The infinite arguments and cited results require mathematical review.")
