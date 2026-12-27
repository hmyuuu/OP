#!/usr/bin/env python3
"""Exact finite checks accompanying the PC-286 proof. Python 3 standard library.
No file or network access, no worker processes, and no floating point.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
import sys


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def reject(label, bad_test):
    try:
        bad_test()
    except ArithmeticError as exc:
        check(str(exc) == label, "unexpected rejection: " + str(exc))
        print("NEGATIVE CONTROL rejected | " + label)
        return
    raise ArithmeticError("negative control was accepted: " + label)


def bell_and_clone():
    for r in range(2, 9):
        # Unnormalized Bell insertions, ordered as reference, Alice, Bob.
        left = [{(i, i, j) for i in range(r)} for j in range(r)]
        right = [{(i, j, i) for i in range(r)} for j in range(r)]
        for a, b in product(range(r), repeat=2):
            check(len(left[a] & right[b]) == (a == b), "cross Gram")
            for side in (left, right):
                check(len(side[a] & side[b]) == r * (a == b), "diagonal Gram")
        for i, j in product(range(r), repeat=2):
            # Sum (I+Swap)(E_ij tensor I)(I+Swap), tracing each side.
            marginals = [Counter(), Counter()]
            for l in range(r):
                for v in ((i, l), (l, i)):
                    for w in ((j, l), (l, j)):
                        for kept in (0, 1):
                            if v[1-kept] == w[1-kept]:
                                marginals[kept][v[kept], w[kept]] += 1
            expected = Counter({(i, j): r + 2})
            if i == j:
                expected.update((a, a) for a in range(r))
            check(all(m == expected for m in marginals), "clone marginal matrix unit")
        error = Q(r, 2*(r+1)) * 2 * (1-Q(1, r*r))
        check(error == 1-Q(1, r), "clone diamond error")
        check(1-error/2 == Q(r+1, 2*r), "Bell threshold")
    print("PASS | r=2..8 Bell insertion Gram matrices, both clone marginals on all matrix units, cutoff")


def penalty():
    # For Bell-diagonal X and W, partial trace of W is sum(w) I/2.
    # G is a concave quadratic. On the box the optimum here has one
    # saturated coordinate, one interior coordinate, and the others zero.
    x = [Q(7, 10), Q(1, 5), Q(7, 100), Q(3, 100)]
    kappa = 8
    lip = 4*kappa
    wstar = [Q(1), x[1]/kappa, Q(0), Q(0)]

    def gradient(w):
        return [a-kappa*(sum(w)-1) for a in x]

    def value(w):
        return sum(a*b for a, b in zip(x, w))-kappa*(sum(w)-1)**2/2

    def dist(w):
        return sum((a-b)**2 for a, b in zip(w, wstar))

    for g, z in zip(gradient(wstar), wstar):
        check(max(g*(-z), g*(1-z)) == 0, "box optimality")
    check(value(wstar) - max(x) == x[1]**2/(2*kappa), "penalty excess")
    w = [Q(0)]*4
    total = Q(0)
    for step in range(1, 129):
        v = [min(Q(1), max(Q(0), a+g/lip)) for a, g in zip(w, gradient(w))]
        gap = value(wstar)-value(v)
        check(0 <= gap <= Q(lip, 2)*(dist(w)-dist(v)), "projected ascent")
        total += gap
        w = v
    check(total <= Q(lip, 2)*dist([Q(0)]*4), "telescoping")
    # Bernstein approximation of scalar clipping on [-1,2].
    # Test squared errors against (interval length)^2 * p(1-p)/degree.
    for degree in (4, 12, 32):
        for j in range(33):
            p = Q(j, 32)
            values = [max(Q(0), min(Q(1), 3*Q(i, degree)-1))
                      for i in range(degree+1)]
            for _ in range(degree):
                values = [(1-p)*a+p*b for a, b in zip(values, values[1:])]
            target = max(Q(0), min(Q(1), 3*p-1))
            check((values[0]-target)**2 <= 9*p*(1-p)/degree, "clip polynomial")
    print("PASS | penalized Bell-diagonal recovery, 128 projection steps, 99 Bernstein clip bounds")


def degree_certificates():
    # Integer certificates of error budgets in (7). No large polynomial
    # needs to be allocated, even at the largest certified degree.
    def ceil_q(x):
        return -(-x.numerator // x.denominator)

    for r, bound, eps in product(range(2, 9), (Q(1), Q(7, 3), Q(64)),
                                 (Q(1, 16), Q(1, 100))):
        zeta = eps/2
        kappa = ceil_q(3*bound**2*r**4/zeta)
        lip = 2*kappa*r
        steps = ceil_q(3*lip*r/(2*zeta))
        h = bound + 2*kappa*(2*r+Q(1, r))
        radius = 2 + h/lip
        delta = min(Q(1), zeta/(3*steps*r*h))
        degree = ceil_q((radius/delta)**2)
        check(radius**2 <= degree*delta**2, "Bernstein degree")
        budget = bound**2*r**4/kappa + Q(lip*r, 2*steps) + steps*r*h*delta
        check(2*budget <= eps, "constant-word subtraction budget")
    print("PASS | 42 exact degree and error certificates for dimension-independent clipping")


def blocks(mix):
    # rho = mix Phi + (1-mix) I/2 tensor |0><0|, with a qubit reference.
    return {(i, j): {(a, b): (mix*(i == a)*(j == b) +
                               (1-mix)*(i == j)*(a == b == 0))/2
                     for a, b in product(range(2), repeat=2)}
            for i, j in product(range(2), repeat=2)}


def multiply(x, y):
    return {(i, j): sum(x[i, a]*y[a, j] for a in range(2))
            for i, j in product(range(2), repeat=2)}


def spectral_windows():
    # Direct integration of the word in X_t, compared with (11) by
    # eigenvalue paths. With these eigenvalues sqrt(lambda_i lambda_j)
    # is rational, including for off-diagonal terms.
    b = blocks(Q(2, 5))
    eigen = (Q(4, 5), Q(1, 5))
    for i, j in product(range(2), repeat=2):
        check(sum(b[a, a][i, j] for a in range(2)) == eigen[i]*(i == j), "B marginal")
        check(sum(b[i, j][a, a] for a in range(2)) == Q(i == j, 2), "A marginal")
    scale = {(0, 0): Q(4, 5), (1, 1): Q(1, 5), (0, 1): Q(2, 5), (1, 0): Q(2, 5)}
    count = 0
    for ratio in (2, 4, 8, 16):
        cuts = sorted(set(eigen) | {v/ratio for v in eigen})
        windows = []
        for lo, hi in zip(cuts, cuts[1:]):
            t = (lo+hi)/2
            indices = [a for a in range(2) if t <= eigen[a] < ratio*t]
            windows.append((lo, hi, indices))
        check(sum((hi-lo)*len(s) for lo, hi, s in windows) == 1-Q(1, ratio), "window measure")
        for k in range(2, 6):
            def integral(lo, hi):
                return (lo**(1-k) - hi**(1-k))/(k-1) if hi > lo else Q(0)
            for labels in product(range(2), repeat=k):
                word = [b[labels[j], labels[(j+1) % k]] for j in range(k)]
                direct = Q(0)
                for lo, hi, s in windows:
                    mat = {(a, c): Q(a == c and a in s) for a, c in scale}
                    for factor in word:
                        mat = multiply(mat, {(a, c): factor[a, c]*(a in s)*(c in s)
                                             for a, c in scale})
                    direct += (mat[0, 0]+mat[1, 1])*integral(lo, hi)
                via_kernel = Q(0)
                for path in product(range(2), repeat=k):
                    vals = [eigen[a] for a in path]
                    term = integral(max(vals)/ratio, min(vals))
                    for j, factor in enumerate(word):
                        a, c = path[j], path[(j+1) % k]
                        term *= factor[a, c]*eigen[c]/scale[a, c]
                    via_kernel += term
                check(direct == via_kernel, "window cyclic trace")
                count += 1
    print("PASS | %d integrated spectral-window words, ratios 2,4,8,16, unequal eigenvalues" % count)


def phase_walks(k, mix, weights, t, modulus=4):
    # Exact group algebra of phases. Vertices are (cycle position, B index).
    # An exponent vector records a character of the finite phase group.
    # Transitions are entries of (D+tI)^(-1) K. We evaluate the Fourier
    # coefficient in traces of all powers from 1 through k.
    b = blocks(mix)
    lam = (1-mix/2, mix/2)
    labels = [j % 2 for j in range(k)]
    edges = defaultdict(list)
    forward = []
    for j in range(k):
        l = (j+1) % k
        base = b[labels[j], labels[l]]
        factor = {}
        for a, c in product(range(2), repeat=2):
            factor[a, c] = base[a, c]/(lam[a]/weights[j]+t)
            if not base[a, c]:
                continue
            edges[j, a].append(((l, c), j, 1, factor[a, c]))
            edges[l, c].append(((j, a), j, -1, base[a, c]/(lam[c]/weights[l]+t)))
        forward.append(factor)
    ideal = forward[0]
    for mat in forward[1:]:
        ideal = multiply(ideal, mat)
    trace = ideal[0, 0]+ideal[1, 1]
    picked = [Q(0)]*(k+1)
    for start in list(edges):
        paths = {(start, (0,)*k): Q(1)}
        for power in range(1, k+1):
            nxt = defaultdict(int)
            for (node, exp), coeff in paths.items():
                for dest, j, orientation, factor in edges[node]:
                    e = list(exp)
                    e[j] = (e[j]+orientation) % modulus
                    nxt[dest, tuple(e)] += coeff*factor
            paths = nxt
            picked[power] += paths.get((start, (1,)*k), 0)
    check(not any(picked[:k]), "lower Fourier coefficients vanish")
    check(picked[k] == k*trace and trace > 0, "directed phase isolation")
    return picked[k], trace


def choi_checks():
    # Gaussian rationals as ordered pairs. Fill the unnormalized Choi
    # matrix from (14), check its partial trace and certify positivity
    # by strict diagonal dominance for every phase. The l1 norm of a
    # Gaussian rational bounds its complex modulus.
    roots = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    zero = (Q(0), Q(0))
    count = 0
    for k in (2, 3, 4):
        weights = [Q(j+2, 3) for j in range(k)]
        tr = sum(1/v for v in weights)
        step = 1/(4*k*max(weights))
        vertices = list(product(range(2), range(k)))
        for phase in product(roots, repeat=k):
            choi = {(v, w): zero for v in vertices for w in vertices}
            for v in vertices:
                choi[v, v] = (1/weights[v[1]], Q(0))
            for j in range(k):
                l = (j+1) % k
                v, w = (j % 2, j), (l % 2, l)
                x, y = phase[j]
                a, b = choi[v, w]
                choi[v, w] = (a+step*x, b+step*y)
                choi[w, v] = (a+step*x, -b-step*y)
            for v in vertices:
                row = sum(abs(a)+abs(b) for w in vertices if w != v
                          for a, b in [choi[v, w]])
                check(choi[v, v][0] > row, "Choi positivity")
                for w in vertices:
                    x, y = choi[v, w]
                    check((x, -y) == choi[w, v], "Choi Hermiticity")
            for i, l in product(range(2), repeat=2):
                diag = [choi[(i, j), (l, j)] for j in range(k)]
                check((sum(x for x, _ in diag), sum(y for _, y in diag)) ==
                      (tr*(i == l), 0), "probe trace preservation")
            count += 1
    print("PASS | %d exact Gaussian-rational Choi positivity and normalization certificates" % count)


def probes():
    samples = 0
    for k in range(2, 9):
        # With a nonuniform marginal and distinct a_j this also tests
        # the ordering of resolvents and matrix units, including k=2.
        weights = [Q(i+2, 3) for i in range(k)]
        for t in (Q(0), Q(2, 7), Q(1), Q(17, 3)):
            phase_walks(k, Q(2, 5), weights, t)
            samples += 1
        # Flat case D=I/2. At t=1/2 every resolvent is I. Compare the
        # expansion of (1/2+sK) ln(1/2+sK) directly with (15)-(16).
        picked, tr = phase_walks(k, Q(1), [Q(1)]*k, Q(1, 2))
        check(tr == Q(1, 2**k), "ordered trace of Bell blocks")
        f = Q(1, 2) - Q(1, 2**k)
        integral = tr*Q(2**(k-1), k-1)
        from_cycle = (-1)**k*f*integral/k  # log units multiplied by ln 2
        from_log = (-1)**k*f*picked*Q(2**(k-1), k*(k-1))/k
        check(from_cycle == from_log == (-1)**k*f/(2*k*(k-1)), "entropy normalization")
        # The bound on the scaled Taylor tail with ln(2)>1/2.
        c = 2*k
        s = Q(1, 2**12*c**(k+1))
        check(s*c < 1 and 2*c**(k+1)*s/(1-s*c) < Q(1, 1000), "tail bound")
    print("PASS | %d nonuniform resolvent tests, k=2..8 flat logarithm coefficients and Taylor tails" % samples)
    reject("directed phase isolation",
           lambda: phase_walks(3, Q(1), [Q(1)]*3, Q(1, 2), modulus=2))



def walsh(x, y):
    return (-1)**(bin(x & y).count("1"))


def verify_layers(n, reflect):
    size = 1 << n
    # Walsh conjugation is evaluated by a sum, without taking sqrt(size).
    gate = {}
    for x, y in product(range(size), repeat=2):
        amplitudes = [sum(walsh(y, z)*walsh(x, z)*walsh(z, out)
                          for z in range(size)) for out in range(size)]
        check(amplitudes == [size*(out == x ^ y) for out in range(size)], "Walsh conjugation")
        gate[x, y] = (x, amplitudes.index(size))
    for x, y in product(range(size), repeat=2):
        a, b = gate[x, y]
        if reflect:
            b, a = gate[b, a]
        else:
            a, b = gate[a, b]
        check(gate[a, b] == (y, x), "three-layer swap")


def walsh_checks():
    for n in range(1, 6):
        verify_layers(n, True)
        size = 1 << n
        check(sum(walsh(x, y) for x, y in product(range(size), repeat=2)) == size, "Walsh mean")
        if n <= 4:
            for x, y, a, b in product(range(size), repeat=4):
                check(walsh(x, y)*walsh(x ^ a, y ^ b) ==
                      walsh(x, b)*walsh(a, y)*walsh(a, b), "shift identity")
    print("PASS | all Walsh shifts n=1..4 and all conjugated gates and swaps n=1..5")
    reject("three-layer swap", lambda: verify_layers(2, False))


def constants():
    # The capped singular-value integral has coefficients 1/2 and 1/2.
    # Test the entropy estimator's scalar rounding and second-moment
    # budget exactly on every nonzero dyadic scale in these examples.
    for m in range(1, 65):
        for i in range(-m, m+1):
            v = Q(2)**i
            js = list(range(m))
            high = [j for j in js if Q(2)**j < v]
            check(len(high) == max(i, 0), "entropy rounding at dyadic endpoints")
            check(sum(Q(1, 2**j)*v*v for j in js if j not in high) <= 2*v, "variance")
    check(Q(3, 2)**2 >= 2 and Q(6, 5)**4 >= 2 and Q(7, 5)**2 < 2, "root bounds")
    check(Q(3, 2)+Q(6, 5)+Q(7, 2) < 7, "estimator constant")
    # 1/ln(2) < 2 follows by integrating 1/x on [1,2].
    alpha = Q(1, 2**13)
    check(Q(1, 100)+(3+2*15)*alpha <= Q(1, 50), "retained cost")
    check(2-131072*alpha <= -12, "discarded loss")
    check(-12+Q(1, 2) <= -10, "rank truncation exponent")
    check(Q(1, 50)+Q(1, 200) <= Q(1, 40), "vertical displacement")
    check(2-Q(10, 2) == -3, "rank-factorization cost")
    check((7-3)**2 > 10 and Q(2, 7) > Q(3, 40), "strict crossing gap")
    print("PASS | dyadic estimator through m=64 and rational bounds for all rectangle constants")


def main():
    if sys.flags.optimize:
        raise SystemExit("Run without optimization (-O or -OO).")
    bell_and_clone()
    penalty()
    degree_certificates()
    spectral_windows()
    choi_checks()
    probes()
    walsh_checks()
    constants()
    print("PASS | all finite exact checks. The asymptotic conclusions rely on the written proof.")


if __name__ == "__main__":
    main()

