#!/usr/bin/env python3
"""Finite, exact regression tests for the proof. No external packages or data."""

import sys
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial


def check(condition, what):
    if not condition:
        raise ArithmeticError(what)


def negative(what, test):
    try:
        test()
    except ArithmeticError as exc:
        if str(exc) != what:
            raise
        print("EXPECTED FAILURE  " + what)
    else:
        raise RuntimeError("negative control unexpectedly passed: " + what)


def constants():
    # Taylor sum through 10, subsequent ratios at most 1/12.
    e0, e1 = Q(27, 10), Q(11, 4)
    partial = sum(Q(1, factorial(i)) for i in range(11))
    check(e0 < partial < partial + Q(12, 11 * factorial(11)) < e1, "e bracket")
    check(e0**4 > 25 and e0**3 > 17 and e0**2 > 5, "net sizes")
    check(3*16 < e0**8, "3v exp(-v) comparison at v=16")
    check(2/(1-e0**-8) < 4 and 4 < e0**7, "band entropy sum")
    check(160 <= 16**2 and 17*35 < e0**9, "upper band means and logs")
    check(Q(10, 2**16) + e0**-12 < Q(1, 1024), "entropy budget")
    check(34 * 2**16 < 2**22, "low bands")
    check(2**16 + 3*2**8 < 2**17 and 18 + 2*17 == 52, "overlap constant")
    check(Q(16, 27)**2*e1 < 1, "column length exponent")
    # 2^(ell/2) exp(-N/16) <= exp(-N/20), N >= 512.
    check(Q(1, 16)-Q(1, 512) >= Q(1, 20), "projection exponent")
    check((Q(1, 20)-Q(1, 32))*512 > 1, "column failure")
    check(Q(1, 128)-Q(1, 512) >= Q(1, 256) > Q(1, 1024), "rank tail")
    check(e1**2 / 64 < Q(1, 4), "Gram determinant")
    check(Q(1, 2)-Q(2, 7) > Q(1, 5), "stack net extension")
    check(2*4096*e0**-12 < Q(1, 4), "public norm tail at boundary")
    check(3 + 1 - 256*Q(3, 32) == -20 and 2*e0**-4 < Q(1, 4), "stack tail")
    check(Q(1, 2*127) < Q(1, 16), "phase tail integral")
    check(Q(8, 3) / 256 / (1-Q(9, 256)) == Q(8, 741) < Q(1, 3), "soundness")
    check(Q(15, 16)*(1-Q(16, 127)) > Q(2, 3), "completeness")
    print("PASS  rational bounds for entropy, rank, subspace, phase and decision constants")


def efficiency(n, k, m, q):
    # min(D, 2^(k+m) D^2 / N), without building a huge 2^m
    return Q(2**q, 2**max(n-k-m-q, 0))


def floor_power(x):
    check(x >= 1, "positive binary block size")
    return 1 << (x.bit_length()-1)


def encoding(n, k, m, q, r):
    N, D, K = 1 << n, 1 << q, 1 << min(k, n)
    x = efficiency(n, k, m, q)
    y = min(m, max(0, k+m-n))
    check(x == efficiency(n, min(k, n), m, q), "challenge cap")
    check(y == max(0, min(k, n)+m-n), "classical cap")
    F = min(N, r+x+y)
    L0 = min(N, 4096*N//K)
    Lq = max(L0, D)
    j = Lq.bit_length()-1
    Mp = 1 << min(m, j-q)
    B = Lq//(Mp*D)
    check(B*D*Mp == Lq, "quantum block factorization")
    gain = Q(Lq, Mp*B*B)
    check(gain == efficiency(j, 0, m, q), "quantum gain formula")
    check(gain >= x/4096, "quantum block gain")
    # Gains are multiplied by N and include the guaranteed projection factor.
    best = max(Q(r), gain / (1600 if k else 1))
    if y >= (32 if k else 16):
        Lc = max(L0, 1 << ((min(N, m)-1).bit_length())) if k else N
        u = m-(Lc.bit_length()-1)
        check(u >= 16 and 2*min(Lc, u) >= min(y, N), "classical address")
        B = floor_power(min(Lc, u//16))
        check(11*B <= u and 32*B >= min(Lc, u), "classical unary code")
        best = max(best, Q(B, 3200 if k else 2))
    check(best >= Q(F, 3*1600*4096 if k else 192), "combined encoding gain")
    if k == 0 and q == 0 and r == 1:
        s = min(N, 1+max(0, m-n))
        check(s <= F <= 2*s, "small classical message")
    if k == 0 and m == n-q:
        check(x == D, "addressing the quantum block")


def parameter_grid():
    count = 0
    for n in range(23):
        N = 1 << n
        for k in sorted({0, n//2, max(0, n-13), max(0, n-12), n, n+3}):
            for m in sorted({0, 1, 15, 16, 31, 32, 33, n, n+1, n+16, n+32,
                             2*n, N, N+1, max(0, n-k), max(0, n-k+32)}):
                for q in range(n+1):
                    for r in sorted({1, max(1, N//512), N}):
                        encoding(n, k, m, q, r)
                        count += 1
    # L is chosen by an exact rational stopping rule. Normalize one filter
    # unit at stage j to j+8 calls, bounding the sum of forward/inverse uses.
    for d in range(201):
        p = Q(1, 2**d)
        L, cost, total = 0, 8, 0
        while p*9**L < 8:
            total += 2*cost
            L += 1
            cost = 3*cost + L+8
        check(8 <= p*9**L < 72 and total < 14*3**L, "geometric call bound")
    print("PASS  {} encoding cases and 201 amplification schedules".format(count))


def signed_states():
    # Eight channels from a qubit to dimension eight. Channel i mixes the
    # isometry to basis pair i,i+1 and the one to the same Walsh pair.
    # For v in {0,1,-1}^8, compressed overlap matrices have denominator 16*mass.
    N = 8
    walsh = [[1-2*(bin(i & j).count("1") % 2) for j in range(N)] for i in range(N)]
    for i in range(N):
        for j in range(N):
            check(sum(a*b for a,b in zip(walsh[i], walsh[j])) == N*(i == j),
                  "Walsh orthogonality")
    count, good, best_classical = 0, [0]*(N+1), Q(1)
    for v in product((-1, 0, 1), repeat=N):
        if next((x for x in v if x), 0) != 1:
            continue  # mod out the global sign
        count += 1
        mass = sum(x*x for x in v)
        h = [sum(a*b for a,b in zip(row, v)) for row in walsh]
        diag = [N*a*a+b*b for a,b in zip(v, h)]
        check(sum(diag) == 2*N*mass, "resolution of identity")
        best_classical = min(best_classical, Q(max(diag), 2*N*mass))
        entries = []
        for i in range(N):
            j = (i+1) % N
            off = N*v[i]*v[j] + h[i]*h[j]
            entries.append((diag[i], diag[j], off))
        for t in range(1, N+1):
            z = 2*t*mass
            if all(z >= max(a,b) and (z-a)*(z-b) >= c*c for a,b,c in entries):
                good[t] += 1
    check(count == (3**N-1)//2 and good[-1] == count, "ternary exhaustion")
    check(best_classical == Q(1, 6), "fixed-input minimax value")
    check(good[1:] == [0,132,1728,2932,3272,3280,3280,3280], "qubit cap counts")
    print("PASS  {} signed directions, 8 mixed channels, fixed input optimum {}".format(
        count, best_classical))
    print("      counts with all qubit overlaps at most t/8 for t=1..8:", good[1:])
    negative("a qubit reply always permits the simultaneous cap 1/8 in this example",
             lambda: check(good[1] > 0,
                           "a qubit reply always permits the simultaneous cap 1/8 in this example"))


def rank_test():
    # Finite test of the conditional binomial estimates and Gram argument.
    for n in (512, 1024):
        count = sum(comb(n, i) for i in range(n//4 + 1))
        check(Q(count, 2**n) <= Q(16, 27)**(n//4), "exact binomial bound")
    # Exhaustive 4 x 3 columns with entries 0,+1,-1 up to column signs.
    vectors = [v for v in product((-1,0,1), repeat=4)
               if next((x for x in v if x), 0) == 1]
    dot = {(u,v): sum(a*b for a,b in zip(u,v)) for u in vectors for v in vectors}
    kept = 0
    for u,v,w in product(vectors, repeat=3):
        a,b,c = dot[u,u],dot[v,v],dot[w,w]
        d,e,f = dot[u,v],dot[u,w],dot[v,w]
        det2 = a*b-d*d
        det3 = a*b*c+2*d*e*f-a*f*f-b*e*e-c*d*d
        # X has columns sqrt(2) times these vectors. Residual threshold N/4=1.
        if 2*a >= 1 and 2*det2 >= a and 2*det3 >= det2:
            kept += 1
            check(8*det3 >= 1 and 2*(a+b+c) <= 24, "Gram trace and determinant")
    check(0 < kept < len(vectors)**3, "nonempty rank test")
    print("PASS  binomial tails at 512 and 1024, {} good triples out of {}".format(
        kept, len(vectors)**3))


# Small rational matrices. Each routine is represented by all its clean-input
# columns, including reject and pass rows. No approximate spectral computations.
def tr(A):
    return list(zip(*A))


def mul(A, B):
    check(len(A[0]) == len(B), "matrix dimensions")
    cols = tr(B)
    return [tuple(sum(a*b for a,b in zip(row,col)) for col in cols) for row in A]


def mix(A, a, B, b):
    check(len(A) == len(B) and len(A[0]) == len(B[0]), "addition dimensions")
    return [tuple(a*x+b*y for x,y in zip(u,v)) for u,v in zip(A,B)]


def gram(A):
    return mul(tr(A), A)


def diagmul(d, A):
    check(len(d) == len(A), "diagonal dimensions")
    return [tuple(a*x for x in row) for a,row in zip(d,A)]


def psd(A):
    a,b = A[0]
    c,d = A[1]
    return b == c and a >= 0 and d >= 0 and a*d >= b*c


def pair(t):
    return Q(2*t,t*t+1), Q(t*t-1,t*t+1)


def filter_step(A, j, yes):
    t = 2**(j+5)
    pairs = ([pair(1), pair(3+j), pair(t)] if yes else
             [pair(t), pair(2*t), pair(3*t)])
    for a,b in pairs:
        check(a*a+b*b == 1, "filter isometry")
    check(all(a*a <= Q(1,2**(8+j)) for a,b in pairs[(2 if yes else 0):]),
          "low phase leakage")
    h, g = tr(pairs)
    return diagmul(h,A[:3])+diagmul(g,A[:3])+A[3:], h


def recursion(yes):
    I = [(1,0), (0,1)]
    E = [tuple(Q(a,3) for a in row) for row in [(1,2),(2,1),(2,-2)]]
    check(gram(E) == I, "embedding")
    T, h = filter_step(E, 0, yes)
    flat = diagmul(h,E)
    C = rev = I
    pstar, L = Q(1,32), 3
    check(9**(L-1)*pstar < 8 <= 9**L*pstar, "level choice")
    for j in range(L):
        check(gram(T) == I, "clean-input columns remain orthonormal")
        K = T[:3]
        S = gram(K)
        B = mix(I,1,S,Q(-4,3))
        flipped = diagmul([-1]*3+[1]*(len(T)-3),T)
        clean = mul(tr(T),flipped)
        check(B == mix(I,Q(1,3),clean,Q(2,3)), "continuation coin block")
        # Apply 2 T T^t - I without constructing the ambient square matrix.
        Y = mix(mul(T,clean),2,flipped,-1)
        check(Y[:3] == mul(K,mix(I,3,S,-4)), "success reflection polynomial")
        T,h = filter_step(Y,j+1,yes)
        flat = diagmul(h,flat)
        C,rev = mul(C,B),mul(B,rev)
        check(T[:3] == diagmul([3**(j+1)]*3,mul(flat,C)), "ordered identity")
    check(gram(T) == I, "final contraction")
    accept = mix(I,1,gram(C),-1)
    check(psd(accept) and psd(gram(C)), "acceptance effect")
    if yes:
        check(sum(a*a for a in E[0]) >= pstar, "high component")
        check(not psd(mix(gram(C),1,I,Q(-16,127))), "least singular value test")
        check(C != rev and gram(C) != gram(rev), "noncommuting example")
        negative("forward order gives the same amplified success map",
                 lambda: check(T[:3] == diagmul([3**L]*3,mul(flat,rev)),
                               "forward order gives the same amplified success map"))
    else:
        check(psd(mix(I,Q(8,741),accept,-1)), "operator soundness")
    print("PASS  {} case, {} recursive levels, exact clean blocks and operator bounds".format(
        "YES" if yes else "NO", L))


def length_threshold():
    # With B=2^d appended coordinates and D>=B use a maximally entangled
    # target on the B x B corner. Its reply overlap matrix has exactly B
    # nonzero diagonal entries 1/B^2. Gram calculation in integer units.
    for d in range(7):
        B = 1 << d
        D = 2*B
        # Target row a is the a-th unit vector for a < B, zero otherwise.
        # The two factors of B come from target and maximally mixed ancilla.
        rows = [tuple(int(a == j) for j in range(B)) for a in range(D)]
        S = mul(rows, tr(rows))
        check(S == [tuple(int(a == b < B) for b in range(D)) for a in range(D)],
              "partial trace on the entangled target")
        z = B*B
        check(3*(z-1)**(2*z) < z**(2*z), "one-copy repetition error")
    # For an n^c budget with m <= n^c and deficit at least
    # (2c+2) ceil(log2(n+1)) + 64, test the squared explicit lower bound.
    cases = 0
    for n in (512, 1024, 4096, 8192):
        for c in range(1, 13):
            d = (2*c+2) * n.bit_length() + 64
            if d <= n:
                budget = n**c
                check((12*2**26*budget)**2 * (1+2**(n-d)+budget) < 2**n,
                      "diagonalization budget")
                cases += 1
    print("PASS  7 exact one-copy repetition bounds and {} oracle budgets".format(cases))


def main():
    if not __debug__ or sys.flags.optimize:
        raise SystemExit("Optimized mode disabled. Run with ordinary Python 3.")
    constants()
    parameter_grid()
    signed_states()
    rank_test()
    recursion(True)
    recursion(False)
    length_threshold()
    print("PASS  all finite checks completed with exact arithmetic")


if __name__ == "__main__":
    main()
