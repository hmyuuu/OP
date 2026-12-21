"""Standalone finite audits of the YM-E4 argument. All arithmetic is rational."""
import sys

if sys.flags.optimize or not __debug__:
    raise SystemExit("REFUSED: verification requires Python without -O or -OO")

import os

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS",
            "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"

from fractions import Fraction as Q
from itertools import product
from math import factorial


class Failure(Exception):
    pass


def require(condition, message):
    if not condition:
        raise Failure(message)


def reject(name, procedure, expected):
    try:
        procedure()
    except Failure as error:
        require(str(error) == expected, name + " failed at the wrong test")
        print("  REJECTED", name, "-", error)
        return
    raise Failure(name + " unexpectedly passed")


def diff(f, x, y, h):
    return (f(x+h, y+h)-f(x+h, y)-f(x, y+h)+f(x, y))/(h*h)


def normalized(f, i, j, s, wrong=False):
    # Logarithm of (2) with an optional spurious bilinear correction.
    return (f(i, j)-f(s, s) +
            Q(i+j-2*s+(i*j if wrong else 0), 2*s)*(f(s, s)-f(2*s, 2*s)))


def anchors(wrong=False):
    def logloop(i, j):
        return -Q(7, 11)*i*j - 10**12*(i+j)+Q(2, i+j)
    checked = 0
    for s in (1, 3, 8, 17):
        f = lambda i, j: normalized(logloop, i, j, s, wrong)
        for i, j in product((1, 2, 7, 11), repeat=2):
            require(diff(f, i, j, Q(1)) == diff(logloop, i, j, Q(1)), "affine cancellation")
            checked += 1
        require(f(s, s) == f(2*s, 2*s) == 0, "anchor calibration")
    return checked


def transfer(project=False):
    # 3-dimensional toy transfer space. The third state is removed by Q.
    # F is orthogonal. Use a nontrivial rotation between neutral and other states.
    b = (Q(3, 4), Q(2, 3), Q(1, 4))
    f = ((Q(3, 5), 0, Q(4, 5)), (0, 1, 0), (-Q(4, 5), 0, Q(3, 5)))
    require(all(sum(f[i][k]*f[j][k] for k in range(3)) == int(i == j)
                for i, j in product(range(3), repeat=2)), "orthogonal insertion")
    count = 0
    for n in (5, 6, 9, 12):
        z = b[0]**n+b[1]**n
        w = []
        for j in range(n):
            direct = sum(b[i]**(n-j)*f[i][k]**2*b[k]**j
                         for i in range(2) for k in range(2 if project and j else 3))/z
            spectral = sum(b[i]**n*f[i][k]**2*(b[k]/b[i])**j
                           for i in range(2) for k in range(3))/z
            require(direct == spectral and direct > 0, "charged segment")
            w.append(direct)
            count += 1
        require(w[0] == 1 and all(w[i]**2 <= w[i-1]*w[i+1] for i in range(1, n-1)),
                "moment convexity")
        for offset in (0, 1):
            if offset+4 >= n:
                continue
            a, c, d, e, g = w[offset:offset+5]
            det = a*d*g+2*c*d*e-d**3-a*e*e-c*c*g
            require(det >= 0, "Hankel minor")
    return count


def poly_mul(a, b):
    result = [Q(0)]*(len(a)+len(b)-1)
    for i, c in enumerate(a):
        for j, d in enumerate(b):
            result[i+j] += c*d
    return tuple(result)


def value(p, x):
    return sum(c*x**i for i, c in enumerate(p))


def cardinals():
    rows = []
    for i in range(4):
        p = (Q(1),)
        for j in range(4):
            if j != i:
                p = poly_mul(p, (Q(-j, i-j), Q(1, i-j)))
        rows.append(p)
    return rows


def lagrange(wrong=False):
    rows = cardinals()
    require(all(value(p, Q(j)) == int(i == j) for i, p in enumerate(rows)
                for j in range(4)), "cardinality")
    require([sum(p[j] for p in rows) for j in range(4)] == [1, 0, 0, 0], "partition")
    # Exact extrema of derivative quadratics, endpoints included.
    maxima = []
    for p in rows:
        a, b, c = p[1], 2*p[2], 3*p[3]
        xs = (Q(0), Q(3), -b/(2*c))
        maxima.append(max(abs(a+b*x+c*x*x) for x in xs if 0 <= x <= 3))
    require(maxima == [Q(11, 6), 3, 3, Q(11, 6)] and sum(maxima) <= 10, "derivative budget")
    require(tuple(a+b for a, b in zip(rows[0], rows[3])) == (1, -Q(3, 2), Q(1, 2), 0),
            "negative cardinal pair")
    require(poly_mul((0, -3, 1), (2, -3, 1)) == (0, -6, 11, -6, 1), "nodal polynomial")
    require(1+2*Q(3, 8) <= 2 and 1+2*Q(1, 8) <= 2, "Lebesgue budget")
    for m in range(1, 33):
        u = Q(1, m)
        weights = [value(p[1:], u) for p in rows]
        if wrong:
            weights[2] = -weights[2]
        for d in range(4):
            require(sum(c*i**d for i, c in enumerate(weights)) ==
                    (u**(d-1) if d else 0), "stencil reproduction")
    require([p[1] for p in rows] == [-Q(11, 6), 3, -Q(3, 2), Q(1, 3)], "limit weights")
    return maxima


def tensor():
    rows = cardinals()
    count = 0
    for h in (Q(1, 7), Q(1, 4), Q(1), Q(11, 3)):
        for m in (1, 2, 3, 5, 13):
            a = h/m
            weights = [value(p[1:], a/h) for p in rows]
            x, y = Q(2, 3), Q(5, 7)
            for r, s in product(range(4), repeat=2):
                f = lambda v, w: v**r*w**s
                stencil = sum(weights[i]*weights[j]*f(x+i*h, y+j*h)
                              for i, j in product(range(4), repeat=2))/h**2
                require(stencil == diff(f, x, y, a), "tensor cubic")
                count += 1
    return count


def budget(ceiling=300, kappa=768):
    require(kappa >= 16*2*factorial(4), "cumulant bound")
    pure = Q(1+2, factorial(4))
    step = pure*2**4*10**2
    require(step == 200 and Q(4, 3)*step <= ceiling, "interpolation budget")
    for m in range(1, 4097):
        k, total = 1, 0
        while k < m:
            total += k*k
            k = min(2*k, m)
        require(3*total <= 4*m*m, "chain")
    return step


def cumulants():
    # Fourth coefficient of log M(t) against fourth centered moment minus 3 var^2.
    for a, b, c in product(range(1, 6), repeat=3):
        pts = ((-3, a), (1, b), (7, c))
        raw = [Q(sum(x**k*w for x, w in pts), a+b+c) for k in range(5)]
        v = (0,) + tuple(raw[k]/factorial(k) for k in range(1, 5))
        power = (Q(1),)
        log4 = 0
        for i in range(1, 5):
            power = poly_mul(power, v)[:5]
            log4 += Q((-1)**(i-1), i)*power[4]
        mu4 = sum((x-raw[1])**4*w for x, w in pts)/(a+b+c)
        require(24*log4 == mu4-3*(raw[2]-raw[1]**2)**2, "log fourth cumulant")
    return 125


def doubling(wrong=False):
    # Evaluate log t symbolically in units log 2 on dyadic times.
    for p, j in product((0, 1, 3, 9), range(1, 20)):
        def g(k):
            return -17*2**k-p*k+5
        corr = p*(j+1 if wrong else j-1)
        require(2*g(j)-g(j+1)+corr == 5, "power correction")
        h = [Q(2*i+7, i+1) for i in range(j)]
        u = [Q(11)]
        for a in h:
            u.append(2*u[-1]-a)
        require(u[0]-u[-1]/2**j == sum(v/2**(k+1) for k, v in enumerate(h)),
                "doubling sum")
    return 76


def scaled_force(wrong=False):
    for t in (1, 2, 8, 25, 500):
        f = lambda x, y: -7*(Q(2)+x/(t*t if wrong else t))*(t*y)+4*x-3*y+9
        require(diff(f, Q(0), Q(1), Q(1, 11)) == -7, "reciprocal scaling")


def covariance_budget(ratio=8, area=300):
    p = 3
    require(ratio >= 2**p, "dyadic shift")
    require(1+2*Q(1, 2**p-1) == Q(9, 7), "two-sided normalization")
    # e>2 implies 64/e^2 <16. e<3 gives 1+e<4.
    cost = max(1+ratio*16, 4*4)
    require(area-2*cost >= 42, "uniform force sign")
    for k in range(-20, 21):
        w = lambda i: Q(2)**(-p*abs(i))
        require(w(k)/w(k-1) <= ratio, "dyadic weights")
    return cost


def gaps(cut=Q(1, 10)):
    # A_0 >= 9/10. Check endpoint and derivative sign for the two excluded rays.
    for b in (1, 2):
        c, d = Q(9, 10)-cut, b-cut
        for u, sign in ((Q(1, 2), -1), (Q(2*b), 1)):
            require(c*u+d/u >= 1+b and sign*(c-d/u**2) >= 0, "discarded dyadic energies")
    return cut


def limiting_spike(reversed_sign=False):
    # Direct calculation of the covariance at u = 1,2 with weights 1 and 1/8.
    w = (Q(8, 9), Q(1, 9))
    v = [u+1/u for u in (Q(1), Q(2))]
    t = [1/(2*u) for u in (Q(1), Q(2))]
    cov = sum(a*b*c for a, b, c in zip(w, v, t)) - (
        sum(a*b for a, b in zip(w, v))*sum(a*b for a, b in zip(w, t)))
    require((cov if reversed_sign else -cov) == Q(1, 81), "force spike")
    return -cov


# Positive rational enclosures of the finite-D mixed force.
def exponential(z):
    require(0 <= z <= 1, "exponential domain")
    lower = sum(z**i/factorial(i) for i in range(15))
    return lower, lower+2*z**15/factorial(15)


def force_interval(n, b, wrong=False):
    # Relative to u=1, retained weights are 1 and (for b=2) exp(D/(1+T))/8.
    # At each omitted point let m=max(u,1/u). Its weight is at most
    # m^3 * 2^(-floor(D/10)*m). Each of 1, scaled derivatives, product and
    # U_RT is in [0,4m^2]. At most two points per m=2^j, j>=1.
    # Bound the sum by twice the first term since the ratio <=1/2.
    D = 2**n
    T = 2*b*D**2
    a = Q(T, 1+T)
    power = D//10
    require(a >= Q(9, 10) and power >= 3 and Q(32, 2**(2*power)) <= Q(1, 2),
            "tail ratio")
    # A smaller exponent here keeps the certificate easy to print.
    tail = Q(512, 2**min(2*power, 100))
    lo, hi = [Q(0)]*5, [Q(0)]*5
    for u in ([Q(1)] if b == 1 else [Q(1), Q(2)]):
        A = a*u+b/(2*u)
        B = Q(D**2, (1+T)**2)*u+1/(2*u)
        C = Q(D, (1+T)**2)*u+1/(4*D*u)
        if u == 1:
            l = h = Q(1)
        else:
            l, h = exponential(Q(D, 1+T))
            div = 4 if wrong else 8
            l, h = l/div, h/div
        for k, val in enumerate([1, A, B, A*B, C]):
            lo[k] += l*val
            hi[k] += h*val
    hi = [x+tail for x in hi]
    low = [x/hi[0] for x in lo]
    high = [x/lo[0] for x in hi]
    lower = 300+low[4]-high[3]+low[1]*low[2]
    upper = 300+high[4]-low[3]+high[1]*high[2]
    require(lower <= upper, "interval order")
    if n >= 12:
        center = Q(300)+(Q(1, 81) if b == 2 else 0)
        require(center-Q(1, 5000) < lower <= upper < center+Q(1, 5000),
                "finite force enclosure")
    return lower, upper


def fmt(q, up=False):
    n = 10**10
    integer = -((-q*n)//1) if up else q*n//1
    return "%d.%010d" % divmod(integer, n)


def main():
    print("PC-141 / YM-E4 | rational finite audits | one process, one thread")
    print("No continuum scaling assumptions are tested by this script.")
    print("PASS calibration differences =", anchors(), "spectral trace samples =", transfer())
    print("PASS cardinal derivative maxima =", [str(x) for x in lagrange()])
    print("PASS tensor cubics =", tensor(), "single comparison factor =", budget())
    print("PASS fourth cumulants =", cumulants(), "doubling checks =", doubling())
    scaled_force()
    print("PASS rescaled mixed derivative, dyadic covariance budget per term =", covariance_budget())
    print("PASS dyadic tail coefficient =", gaps(), "limit separation =", limiting_spike())
    for n in (8, 12, 16, 20):
        first, second = [force_interval(n, b) for b in (1, 2)]
        require(first[1] < second[0], "finite separation")
        for b, (lo, hi) in enumerate((first, second), 1):
            print("  n=%2d b=%d  [%s, %s]" % (n, b, fmt(lo), fmt(hi, True)))
    print("Negative controls (intended failures)")
    tests = [
        ("bilinear counterterm", lambda: anchors(True), "affine cancellation"),
        ("project inside rectangle", lambda: transfer(True), "charged segment"),
        ("wrong cardinal sign", lambda: lagrange(True), "stencil reproduction"),
        ("smaller interpolation budget", lambda: budget(250), "interpolation budget"),
        ("drop a moment direction", lambda: budget(kappa=384), "cumulant bound"),
        ("multiply by wrong power of two", lambda: doubling(True), "power correction"),
        ("scale space twice", lambda: scaled_force(True), "reciprocal scaling"),
        ("wrong shift ratio", lambda: covariance_budget(4), "dyadic shift"),
        ("insufficient area coefficient", lambda: covariance_budget(area=254), "uniform force sign"),
        ("larger discarded gap", lambda: gaps(Q(1, 5)), "discarded dyadic energies"),
        ("reverse covariance sign", lambda: limiting_spike(True), "force spike"),
        ("alter relative mass", lambda: force_interval(16, 2, True), "finite force enclosure"),
    ]
    for name, procedure, expected in tests:
        reject(name, procedure, expected)
    print("PASS all finite checks and", len(tests), "negative controls")
    print("Counterexample concerns rectangle data only. YM-E4 remains open.")


if __name__ == "__main__":
    main()

