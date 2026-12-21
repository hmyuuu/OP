#!/usr/bin/env python3
"""Exact finite checks for the proof of PC-90436. Python 3, standard library."""
import os
import sys
from fractions import Fraction as F
from itertools import product, combinations_with_replacement

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[variable] = "1"


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def negative(name, operation):
    try:
        operation()
    except ArithmeticError as exc:
        print("PASS negative control rejected", name, "-", str(exc))
    else:
        raise RuntimeError("negative control passed unexpectedly: " + name)


def add(u, v):
    require(len(u) == len(v), "vector shape")
    return tuple(x + y for x, y in zip(u, v))


def scale(a, u):
    return tuple(a * x for x in u)


def sub(u, v):
    return add(u, scale(-1, v))


def dot(u, v):
    require(len(u) == len(v), "dot shape")
    return sum((x * y for x, y in zip(u, v)), F(0))


def sq(v):
    return dot(v, v)


def trans(A):
    return tuple(zip(*A))


def mv(A, x):
    return tuple(dot(row, x) for row in A)


def mul(A, *rest):
    for B in rest:
        A = tuple(tuple(dot(row, col) for col in trans(B)) for row in A)
    return A


def eye(n):
    return tuple(tuple(F(i == j) for j in range(n)) for i in range(n))


def matadd(A, B, sign=1):
    require(len(A) == len(B), "matrix shape")
    return tuple(add(x, scale(sign, y)) for x, y in zip(A, B))


def times(t, A):
    return tuple(scale(t, row) for row in A)


def rotation(a, b, d):
    require(a*a + b*b == d*d, "rotation norm")
    return ((F(a, d), F(-b, d)), (F(b, d), F(a, d)))


def inv2(A):
    (a, b), (c, d) = A
    det = a*d - b*c
    require(det != 0, "singular inverse")
    return times(1/det, ((d, -b), (-c, a)))


def check_sector(u, v, truth, claim, A):
    loss = sq(u) + sq(v) - sq(mv(A, add(u, scale((-1)**claim, v))))/2
    diff = sq(sub(u, scale((-1)**truth, v)))
    require(4*loss >= diff, "false or inconsistent phase passed")


def check_erasure(u, v, K, L):
    # Two basis addresses. The correct sign on the second address is minus.
    def phase(w):
        return w[:2] + scale(-1, w[2:])

    def apply(T, w):
        return mv(T[0], w[:2]) + mv(T[1], w[2:])
    require(sq(sub(apply(K, u), phase(apply(L, v)))) == sq(sub(u, phase(v))),
            "endpoint-dependent erasure changed edge energy")


def test_checks():
    R = rotation(3, 4, 5)
    A = ((F(1, 2), F(1, 2)), (F(-1, 2), F(1, 2)))
    require(mul(trans(A), A) == times(F(1, 2), eye(2)), "false acceptance bound")
    count = 0
    for u1, u2, v1, v2 in product(range(-2, 3), repeat=4):
        u, v = (u1, u2), (v1, v2)
        for truth, claim in product(range(2), repeat=2):
            check_sector(u, v, truth, claim, R if truth == claim else A)
            count += 1
        K = (R, rotation(5, 12, 13))
        check_erasure(u + v, v + u, K, K)
    print("PASS decision sectors", count, "and 625 controlled erasure identities")
    negative("unsound decision proof", lambda: check_sector((1, 0), (1, 0), 1, 0, eye(2)))
    negative("leaked endpoint", lambda: check_erasure(
        (1, 0, 0, 0), (1, 0, 0, 0), K, (times(-1, R), K[1])))


def pow2(x):
    result = 1
    while result < x:
        result *= 2
    return result


def test_parameters():
    count = 0
    for q, j in product((1, 2, 3, 5, 10, 101, 4096, 10**9), (3, 4, 9, 20, 50)):
        d = F(1, 2**j)
        m = 2*q + 2
        for turns in (3, 4):
            need = 4*m/d if turns == 3 else 2*m
            N = pow2(need)
            require(need <= N < 2*need, "power of two")
            h = 1 - F(m, N)
            gap = d*d / (128*(m-1)*N)
            require(8*(m-1)*N*gap == (d/4)**2, "history error")
            require(gap < F(1, 2) <= h, "mass or threshold")
            if turns == 3:
                require(d/2 + (1-h)/(1-gap) <= d, "three-turn total error")
                require(gap >= d**3/(4096*(q+1)**2), "three-turn order")
            else:
                require(gap/(h*(1-gap)) <= (d/2)**2, "four-turn total error")
                require(gap >= d*d/(2048*(q+1)**2), "four-turn order")
            count += 1
        N = pow2(2*(q + 1))
        g = d*d/(1024*q*N)
        h = 1 - F(q+1, N)
        require(4*q*N*g == (d/16)**2, "direct compression path")
        require(g/h + d/16 < F(1, 2), "original threshold")
        require(g/h <= (d/8)**2 and g/(h*(1-g)) <= (d/8)**2,
                "direct compression square root bounds")
        require(d/4 + g/h + 2*d/16 + 2*d/8 < d, "direct total error")
    print("PASS", count, "query gap budgets and 40 original-protocol budgets")


def test_drift():
    # Rational rotations with half-step cos=(1-x^2)/(1+x^2),
    # x=delta/(q+1). Total angle is 4(q+1) atan(x), at most 4 delta.
    count = 0
    for q, j in product((1, 2, 3, 7, 16, 31), (3, 4, 7)):
        d = F(1, 2**j)
        x = d/(q+1)
        c = (1-x*x)/(1+x*x)
        s = 2*x/(1+x*x)
        half = ((c, -s), (s, c))
        step = mul(half, half)
        states = [(F(1), F(0))]
        for i in range(q+1):
            states.append(mv(step, states[-1]))
        dist = abs(states[-1][1])
        require(dist > 2*d and sq(states[-1]) == 1, "drift distance")
        minus = F(0)
        for u, v in zip(states, states[1:]):
            mid = scale(F(1, 2), add(u, v))
            require(mid == scale(c, mv(half, u)), "plus midpoint")
            minus += sq(sub(u, v))/2
            for weight in (F(0), F(1, 19), F(1, 3), F(1, 2), F(11, 13), F(1)):
                w = add(scale(weight, u), scale(1-weight, v))
                require(sq(w) == 1-2*weight*(1-weight)*(1-dot(u, v)) >= c*c,
                        "weighted projection")
        m = 2*(q+1)
        N3, N4 = pow2(4*m/d), pow2(2*m)
        a3, a4 = F(m, N3), F(m, N4)
        loss3 = minus/(2*N3)
        loss4 = (1 - (1-a4+a4*c)**2)/2
        require(loss3 == a3*(1-c*c)/2, "three-turn loss")
        require(loss4 == minus/(2*N4) + a4*(1-a4)*(1-c)**2/2,
                "last projection variance")
        require((1-a3)*dist/(1-loss3) > d, "conditional three-turn violation")
        require(d*d/(128*(m-1)*N3) < loss3 <= d**3/(2*(q+1)**2),
                "three-turn attack order")
        require(d*d/(128*(m-1)*N4) < loss4 <= 2*d*d/(q+1)**2,
                "four-turn attack order")
        count += 1
    print("PASS", count, "rational drift attacks including conditional outputs and final projections")
    negative("ignoring last projection loss", lambda: require(
        loss4 == minus/(2*N4), "missing positive variance"))


def test_preconditioner():
    for r in range(16, 129):
        M = 2**r
        s = M//2**14
        # ln 9 < 3, ln 2 < 1.
        require(12*s - F(M-1, 64) <= -F(M, 128), "net bound")
        require(F(M, 128) >= 4*r, "tail moment")
        require(M*F(1, 16**r) == F(1, M**3), "Haar scale")
        require(F(2, M**3) + F(1, M**(r+12)) + F(2*r, M**5) <= F(4, M**3),
                "design and gate rounding")
        tol = F(1, 8*M*M)
        require(F(4, M**3)+tol <= F(1, 2*M*M) and
                F(1, 2*M*M)+tol < F(1, 4**r), "moment search margins")
    print("PASS 113 Haar net, design accuracy and short-word selection budgets")


def test_feedback():
    # Exact rational 4x4 unitary with two coupled eliminated coordinates.
    I = eye(2)
    U, V = rotation(3, 4, 5), rotation(5, 12, 13)
    a, b = F(5, 13), F(12, 13)
    A, B, C, D = times(a, U), times(b, mul(U, V)), times(-b, I), times(a, V)
    whole = tuple(x+y for x, y in zip(A+C, B+D))
    require(mul(trans(whole), whole) == eye(4) and 4*a*a < 1, "preconditioned unitary")
    for p, q in product((-1, 1), repeat=2):
        Z = ((p, 0), (0, q))
        T = mul(inv2(matadd(I, mul(D, Z), -1)), C)
        child = matadd(A, mul(B, Z, T))
        require(mul(trans(child), child) == I, "child unitarity")
        require(mul(whole, I + mul(Z, T)) == child + T, "feedback transfer")
        require(mul(Z, inv2(matadd(I, mul(trans(D), Z), -1)), trans(B), child) == T,
                "adjoint transfer")
    print("PASS four exact feedback and adjoint identities for rational 4x4 blocks")
    for out, corner in ((B, D), (trans(C), trans(D))):
        test_modes(out, corner, 5, a)
    print("PASS both encoders through length 5, repeated frequencies, erasure, Gram and amplification")


def test_modes(B, D, L, a):
    # Coefficients in the Fourier basis. Paths with the same frequency interfere.
    phase_modulus = pow2(L * 2**L + 1)
    table = {}
    def frequency(path):
        return tuple(sum(i**r for i in path) % phase_modulus for r in range(L+1))
    rows = list(tuple(x)+(F(0), F(0)) for x in eye(2))
    weighted = [F(0), F(0)]
    for ell in range(1, L+1):
        for labels in combinations_with_replacement((1, 2), ell):
            w = frequency(labels)
            require(w not in table and w[0] == ell, "frequency collision")
            table[w] = labels
        coeff = {}
        for path in product((1, 2), repeat=ell):
            w = frequency(path)
            require(table[w] == tuple(sorted(path)), "wrong power-sum decoding")
            saved = path[0]-1
            value = F(1)
            for i, j in zip(path, path[1:]):
                value *= D[j-1][i-1]
            for y in range(2):
                row = coeff.setdefault((w, y), [F(0)]*2)
                row[saved] += value*B[y][path[-1]-1]
        for (w, y), row in sorted(coeff.items()):
            distinct = sorted(set(table[w]))
            padded = distinct + list(range(3, 3+ell-len(distinct)))
            require(len(set(padded)) == ell, "candidate padding")
            for i, value in enumerate(row):
                if value:
                    require(i+1 in padded, "saved index omitted")
                weighted[i] += ell*value*value/4
                require(ell*value*value/(4*len(padded)) == value*value/4, "erasure factor")
            rows.append((F(0), F(0)) + tuple(row))
    require(max(weighted) <= F(4, 9), "weighted preparation overflow")
    S = tuple(rows)
    gram = mul(trans(S), S)
    target = tuple(scale(1 if i < 2 else (1-a**(2*L)), row) for i, row in enumerate(eye(4)))
    require(gram == target, "truncated Gram identity")
    block = times(F(1, 2), S)
    amplified = matadd(times(3, block), times(4, mul(block, trans(block), block)), -1)
    require(amplified == matadd(S, times(F(1, 2), mul(S, matadd(eye(4), gram, -1)))),
            "amplification polynomial")
    aa = mul(trans(amplified), amplified)
    for i in range(4):
        require(0 <= 1-aa[i][i] <= F(3, 4**L), "amplified leakage")


def test_intervals():
    weights = [i*i for i in (0, -2, 1, 0, 4, 5, 0, -7)]
    total = sum(weights)
    for exponent in range(1, 17):
        Q = 2**exponent
        start = cum = 0
        error = F(0)
        for w in weights:
            cum += w
            end = Q*cum//total
            width = end-start
            require(width >= 0 and (w or not width), "empty interval")
            error += abs(F(width, Q)-F(w, total))
            start = end
        require(start == Q and error <= F(2*len(weights), Q), "interval rounding")
    print("PASS 16 interval partitions with zero coordinates")


def test_views():
    # Real two-dimensional probe subspace with rational sin and cos.
    # Complex scalars below are represented by ordered pairs of rationals.
    count = 0
    for i in range(3, 30):
        lam = 1-F(2, 2**i)
        a2 = 1-lam*lam
        honest = (1-lam)/2
        require(3*honest <= a2 <= 4*honest, "dephasing scaling")
        g = a2**2
        require(g < F(1, 2) and 4*g*g <= 4*a2*g, "small-gap scaling")
    # Hermitian involution that exchanges the two probe coordinates.
    # Inserting c I +/- i t H and projecting the probe back gives
    # amplitudes c and c +/- i t (2 lambda a) on first-bit basis states.
    for m in (3, 5, 11, 19):
        lam = F(m*m-1, m*m+1)
        a = F(2*m, m*m+1)
        probes = ((F(1), F(0)), (lam, a))
        require(lam*lam+a*a == 1 and lam >= F(1, 2), "probe angle")
        for z in (4, 13, 89, 211):
            c = F(z*z-1, z*z+1)
            t = F(2*z, z*z+1)
            require(c*c+t*t == 1, "insertion isometry")
            H = ((0, 1), (1, 0))
            effects = tuple(dot(w, mv(H, w)) for w in probes)
            require(effects[1]-effects[0] == 2*lam*a, "probe signal")
            for p0 in (F(0), F(1, 26), F(1, 2), F(25, 26), F(1)):
                p1 = 1-p0
                e0, e1 = ((c, t*x) for x in effects)
                acc = p0*sq(e0) + p1*sq(e1)
                ell = 1-acc
                require(0 <= ell <= t*t, "perturbed acceptance")
                diag = p0*(sq(e0)-acc)
                cross = (dot(e0, e1)-acc, e0[1]*e1[0]-e0[0]*e1[1])
                td2 = (diag**2+p0*p1*sq(cross))/acc**2
                require(td2 <= (32*ell**2 + 8*a*a*ell)/acc**2,
                        "checked probe error (squared relaxation)")
                if p0 == p1:
                    require(td2 >= (c*t*lam*a)**2, "view lower bound from perturbation")
                count += 1
    print("PASS 27 dephasing scalings and", count, "postselected probe perturbations")


def main():
    if not __debug__ or sys.flags.optimize:
        raise SystemExit("Run this verifier without -O or -OO.")
    test_checks()
    test_parameters()
    test_drift()
    test_preconditioner()
    test_feedback()
    test_intervals()
    test_views()
    print("All finite checks passed. No claim of a constant soundness gap.")


if __name__ == "__main__":
    main()
