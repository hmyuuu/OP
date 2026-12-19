#!/usr/bin/env python3
"""PC-7672. Deterministic exact checks, standard library only, no data files."""

import os
from fractions import Fraction as Q
from math import comb, factorial


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def negative(label, test):
    try:
        test()
    except ArithmeticError as exc:
        print(f"Negative control rejected ({label}) -- {exc}")
        return
    raise RuntimeError("negative control passed: " + label)


# All spin matrices are real in a scaled basis. Matrix transpose alone is
# not the adjoint in that basis. All scalar inputs are integers or Fractions.
def mat(d, f):
    return [[f(i, j) for j in range(d)] for i in range(d)]


def add(x, y, c=1):
    return mat(len(x), lambda i, j: x[i][j] + c*y[i][j])


def scale(c, x):
    return [[c*t for t in row] for row in x]


def mul(x, y):
    out = [[0]*len(y[0]) for _ in x]
    for i, row in enumerate(x):
        for k, t in enumerate(row):
            if t:
                for j, u in enumerate(y[k]):
                    if u:
                        out[i][j] += t*u
    return out


def tr(x):
    return sum(row[i] for i, row in enumerate(x))


def comm(x, y):
    return add(mul(x, y), mul(y, x), -1)


def anti(x, y):
    return add(mul(x, y), mul(y, x))


def flatten(x):
    return [t for row in x for t in row]


def linear_solve(rows):
    """Gaussian elimination on a rational augmented matrix."""
    m = len(rows)
    for k in range(m):
        h = next((i for i in range(k, m) if rows[i][k]), None)
        check(h is not None, "singular solve")
        rows[k], rows[h] = rows[h], rows[k]
        pivot = rows[k][k]
        rows[k] = [Q(t, pivot) for t in rows[k]]
        for i in range(k+1, m):
            t = rows[i][k]
            if t:
                rows[i] = [v-t*w for v, w in zip(rows[i], rows[k])]
    ans = [0]*m
    for i in reversed(range(m)):
        ans[i] = rows[i][-1] - sum(rows[i][j]*ans[j] for j in range(i+1, m))
    return ans


def solve_map(d, op, rhs, constraint, target):
    """Replace one dependent diagonal equation, check the full residual."""
    columns = []
    for k in range(d*d):
        e = mat(d, lambda i, j: int(i*d+j == k))
        columns.append([constraint(e)] + flatten(op(e))[1:])
    rows = [list(r) for r in zip(*columns, [target] + flatten(rhs)[1:])]
    ans = linear_solve(rows)
    x = mat(d, lambda i, j: ans[i*d+j])
    check(op(x) == rhs and constraint(x) == target, "linear residual")
    return x


def weights(n, a):
    return [Q(factorial(k)**2 * comb(n+k+1, 2*k+1), a**(2*k))
            for k in range(n+1)]


def spin(n, a):
    """Two evaluations of F, at fixed rotor speed, with Gamma scaled to 1."""
    a = Q(a)
    check(n >= 1 and a > 0, "positive spin and drive required")
    d = n+1
    eye = mat(d, lambda i, j: int(i == j))
    zero = scale(0, eye)
    sm = mat(d, lambda i, j: j if j == i+1 else 0)
    sp = mat(d, lambda i, j: n-j if i == j+1 else 0)
    sz = mat(d, lambda i, j: i-Q(n, 2) if i == j else 0)
    k_op = mul(sp, sm)
    drive = scale(a/2, add(sp, sm, -1))

    def star(x):
        return mat(d, lambda i, j: x[j][i]*Q(comb(n, i), comb(n, j)))

    def jumps(x):
        return mul(sm, mul(x, sp))

    def generator(x):
        return add(add(jumps(x), anti(k_op, x), Q(-1, 2)), comm(drive, x))

    check(star(sm) == sp and comm(sp, sm) == scale(2, sz), "spin algebra")
    # Direct count cumulants: stationary state and first derivative of the
    # trace-normalized right eigenvector of L + (exp(t)-1) J at t=0.
    rho = solve_map(d, generator, zero, tr, 1)
    rate = tr(jumps(rho))
    excess = add(jumps(rho), rho, -rate)
    w = solve_map(d, generator, scale(-1, excess), tr, 0)
    f_direct = 1 + 2*tr(jumps(w))/rate

    # Independent shifted-generator construction and observable Poisson solve.
    A = add(sm, eye, -a)
    C = scale(-1/a, eye)
    for _ in range(n):
        C = scale(1/a, add(mul(sm, C), eye, -1))
    P = mul(star(A), A)
    inv = mul(C, star(C))
    Z = tr(inv)
    p = d/Z
    check(mul(P, inv) == eye and scale(1/Z, inv) == rho, "stationarity")
    check(rate == a*a-p and rate > 0, "mean rate")
    check(scale(Z, excess) == add(add(eye, add(C, star(C)), a), rho, d),
          "centered jump state")
    wk = weights(n, a)
    norm = sum(wk)
    kbar = sum(k*t for k, t in enumerate(wk))/norm
    check(norm == a*a*Z and kbar == -2*tr(mul(rho, sz)), "finite sums")

    def minus_dual(y):
        return add(scale(Q(1, 2), anti(P, y)), mul(star(A), mul(y, A)), -1)

    y = solve_map(d, minus_dual, add(P, eye, -p), lambda t: tr(mul(rho, t)), 0)
    B = mul(comm(A, y), C)
    b2 = tr(mul(star(B), B))
    check(star(y) == y and b2 == 2*tr(y), "dissipation identity")
    check(add(B, star(B)) == scale(2, add(eye, mul(star(C), C), -p)),
          "Hermitian part of B")
    X = add(scale(2, sz), y, -1)
    check(minus_dual(X) == add(k_op, eye, -rate), "count Poisson equation")
    check(tr(mul(X, excess)) == tr(jumps(w)), "primal-dual consistency")
    check(d*d*tr(mul(rho, rho))-d <= b2 <= 4*d*d*(a+Q(d, 2))**2, "B bounds")
    # Algebra behind the bound for a finite measurement window.
    M = a + Q(d, 2)
    y0 = add(y, eye, -tr(y)/d)
    check(tr(mul(y0, y0)) <= tr(mul(star(comm(sm, y)), comm(sm, y))) <= M*M*b2,
          "spin commutator inequality")
    # Compare the exact squared entries of a rank-one completion with
    # a*C in the orthonormal spin basis. Signs of a*C are all nonpositive.
    ratios = [Q(j*(d-j), a*a) for j in range(1, d)]
    big = [j for j, x in enumerate(ratios, 1) if x >= 1]
    prod = [Q(1)]
    for t in ratios:
        prod.append(prod[-1]*t)
    for i in range(d):
        for j in range(d):
            active = big and i <= big[-1] and j >= big[0]-1
            actual = a*a*C[i][j]**2*Q(comb(n, j), comb(n, i))
            check(actual == (prod[j]/prod[i] if i <= j else 0), "ladder product")
            if bool(active) != (i <= j):
                check(prod[j]/prod[i] <= 1, "rank-one remainder")
    f_formula = 1 + (b2-4*d*kbar)/(norm-d)
    check(f_formula == f_direct >= 0, "exact Fano identity")
    if n == 1:
        check(f_direct == 1-6*a*a/(1+2*a*a)**2, "two-level result")
    if 2*a <= n:
        check(abs(f_direct-1) <= 4*d**4/(norm-d), "subthreshold bound")
    return f_direct


def weak_drive_checks():
    a = Q(1, 1000)
    for n in range(1, 6):
        d = n+1
        # Solve the zero-drive Poisson equation with ground-state centering.
        diag = [j*(d-j) for j in range(d)]
        sm = mat(d, lambda i, j: j if j == i+1 else 0)
        sp = mat(d, lambda i, j: n-j if i == j+1 else 0)
        k_op = mul(sp, sm)

        def minus_dual(y):
            return add(scale(Q(1, 2), anti(k_op, y)), mul(sp, mul(y, sm)), -1)

        y = solve_map(d, minus_dual, k_op, lambda v: v[0][0], 0)
        check(y == mat(d, lambda i, j: j if i == j else 0), "limiting dual equation")
        check(sum(x+y == 0 for x in diag for y in diag) == 1, "simple zero eigenvalue")
        coeff = 2*tr(y)-4*d*n
        check(coeff == -3*d*n, "weak-drive numerator")
        scaled = (spin(n, a)-1)*factorial(n)**2/(a**(2*n)*d*n)
        check(abs(scaled+3) < Q(1, 50000), "weak-drive point check")
    print("Weak drive | n=1..5, a=1/1000 | scaled correction within 1/50000 of -3")


def fold_checks():
    # Uniform bounds on [0.49,0.51], n >= 32. Each decimal is rational.
    n = 32
    d = n+1
    c = Q(10, 2600000)/Q(67, 10**6)
    lo, hi = Q(49, 100), Q(51, 100)
    check(c == Q(50, 871), "drive")
    check(Q(1, 9) < c/(1-lo) < c/(1-hi) < Q(1, 8), "resonance interval")
    H = factorial(n)**2 * Q(16, n)**(2*n)
    root = Q(1, 10**25)
    check(d/H < root**2, "delta bound at n=32")
    # H(n+1)/H(n) > 256/9, by (1+1/n)^n < e < 3.
    step = Q(34, 33)
    check(Q(256, 9) > 28 and step/28 < Q(1, 25), "tail ratio")
    check(step**6 < 5 and Q(33, 32)**2 < 25, "polynomial growth")
    check(4*d**4/(H-d) < Q(2, 10**45), "DC bound")
    check(8*(n+2*d**3)*root/(1-root) < Q(1, 10**19), "window bound")
    # L <= 50*d^(3/2), with 1+sqrt(d) <= 6*sqrt(d)/5, 1<=d^(3/2)/10.
    check(18*Q(d, n) < 19 and 19*(Q(1, 10)+Q(12, 5)) < 50, "mixing bound")
    check((Q(8, 3)**3 > 10) and Q(8, 3)**d > 11*d, "log bound")
    band = 8*50**2*d**3 * Q(d*d, 4) * (1+4*d)*root/(1-root)
    check(band < Q(3, 10**12), "uniform spectral bound")
    check(Q(1, 1)/(1-root**2) < 2, "h bound")
    check(2*((1-root**2)**-2 + (1-root**2)**-1)/(1-hi) < 12,
          "derivative bound")
    check(2 - (4*n+24*hi*n*n)*root**2 > 1, "simple fold")
    check(4*hi*n*root**2 < Q(1, 10**46) < 2*hi-1, "fold bracket")
    check(4*lo*n*root**2/(1-lo) < Q(1, 10**46), "stability margin")
    # Direct check with the exact finite-spin weights, no tail estimates.
    for u in (lo, Q(1, 2), hi):
        a = c*n/(2*(1-u))
        wk = weights(n, a)
        norm = sum(wk)
        kbar = sum(k*t for k, t in enumerate(wk))/norm
        g = 2*u-1 - 2*u*d*kbar/(norm-d)
        check(norm >= H and ((g < 0) if u <= Q(1, 2) else (g > 0)),
              "exact slope signs")
        if u == lo:
            check(0 < -g/(1-u)-Q(2, 51) < Q(1, 10**46), "stable example")
    # Sato et al. preprint (54), (57) on the resonant lower-spin solution.
    s2 = 1 - (2*c)**2
    check((1-Q(2646, 10**5)/4)**2 < s2 < (1-Q(2645, 10**5)/4)**2,
          "published approximation comparison")
    print("Resonant example | 0.49 <= u <= 0.51, n >= 32 | fold and stable side checked")
    print("Bounds on |F-1| | DC < 2e-45 | rectangular counts < 1e-19 | spectrum < 3e-12")
    print("Preprint (57)/(54) at u=1/2 lies between -0.02646 and -0.02645.")


def calibration_checks():
    beta, inertia, velocity = Q(7), Q(5), Q(3)
    mean, eps = beta*velocity, beta*Q(2, 51)
    gas, readout, q = Q(11), Q(7, 19), Q(3, 2)
    F = Q(17, 19)

    def gain(nu):
        return 1/(eps**2 + (nu*inertia)**2)

    def infer(psd, nu):
        return ((psd-readout)/gain(nu)-gas)/mean

    for nu in (0, Q(1, 70), Q(1, 7)):
        measured = readout + gain(nu)*(gas+q*mean*F)
        check(infer(measured, nu) == q*F, "deconvolution")
        check(infer(measured, nu)/F == q, "count correction")
    dc = readout + gain(0)*(gas+q*mean*F)
    print("Synthetic calibration | q=3/2, F=17/19 | residual/mean=51/38 | corrected=3/2")
    negative("using bare gas drag for the response",
             lambda: check(((dc-readout)*beta**2-gas)/mean == q*F, "wrong gain"))
    negative("using a doubled spectrum without conversion",
             lambda: check(infer(2*dc, 0) == q*F, "wrong spectral convention"))


def main():
    if not __debug__:
        raise RuntimeError("Run without -O or -OO.")
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
        os.environ[key] = "1"
    print("PC-7672 | exact rational checks | single process, single thread")
    values = {}
    for n in range(1, 8):
        for a in sorted({Q(n, 16), Q(n, 3), Q(n, 2), Q(3*n, 2), Q(1)}):
            values[n, a] = spin(n, a)
    print(f"Primal counting and dual formula agree for {len(values)} exact spin/drive pairs.")
    for n, a in [(1, Q(1)), (2, Q(1, 8)), (3, Q(1)), (4, Q(6))]:
        print(f"n={n}, a={a}, F={values[n, a]}")
    negative("single lowering implies Poisson",
             lambda: check(values[2, Q(1, 8)] == 1, "finite spin F differs from 1"))
    check(values[4, Q(6)] > 1, "super-Poisson example")
    weak_drive_checks()
    fold_checks()
    calibration_checks()
    print("All checks passed.")


if __name__ == "__main__":
    main()
