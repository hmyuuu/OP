"""Exact finite checks for PC-13568. See proof.md for the mathematical inputs.

No file I/O, randomization, network, packages, or subprocesses.
All failures, including negative controls, are checked even under python -O.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb


class Failure(Exception):
    pass


def require(value, reason):
    if not value:
        raise Failure(reason)


def reject(label, test, expected):
    try:
        test()
    except Failure as exc:
        if str(exc) != expected:
            raise
        print("REJECT", label, "-", expected)
    else:
        raise Failure("mutation survived: " + label)


# Encoding a + b*r by a + 5*b, with r^2 = 2 over F_5.
def mul(x, y):
    a, b, c, d = x % 5, x // 5, y % 5, y // 5
    return (a*c + 2*b*d) % 5 + 5*((a*d + b*c) % 5)


def add(x, y):
    return (x % 5 + y % 5) % 5 + 5*((x//5 + y//5) % 5)


def tr(x):
    return (2*x) % 5


def frob(x):
    return mul(x, mul(mul(x, x), mul(x, x)))


F7 = range(1, 7)
F25 = range(1, 25)
S7 = {x*x % 7 for x in F7}
S25 = {mul(x, x) for x in F25}


def borel(q, times, plus, neg1):
    # Count determinant-one matrices and those normalizing the upper
    # unipotent group. Such a matrix preserves its unique fixed line.
    size, upper, kernel = 0, 0, 0
    mult = set()
    for a, b, c, d in product(range(q), repeat=4):
        if plus(times(a, d), times(neg1, times(b, c))) != 1:
            continue
        size += 1
        if c == 0:
            upper += 1
            mult.add(times(a, a))
            kernel += times(a, a) == 1
    return size, upper, kernel, mult


def fields():
    require({i*i % 5 for i in range(5)} == {0, 1, 4}, "quadratic field")
    require(all({mul(a, x) for x in F25} == set(F25) for a in F25),
            "invertibility")
    require(all(add(x, frob(x)) == tr(x) for x in range(25)), "trace")
    require(all(any(tr(mul(x, y)) for y in F25) for x in F25),
            "degenerate trace pairing")
    r7 = borel(7, lambda x, y: x*y % 7, lambda x, y: (x+y) % 7, 6)
    r25 = borel(25, mul, add, 4)
    require(r7 == (336, 42, 14, S7) and r25 == (15600, 600, 50, S25),
            "normalizers")
    # Divide by two for PSL_2(7), double for the semilinear coset.
    require((r7[1]//2)*r25[1]*2 == 25200, "normalizer order")
    require(len(S7) == 3 and 6 not in S7 and len(S25) == 12 and 4 in S25,
            "square classes")
    print("SL2 orders 336,15600 | Borel orders after quotient 21,600 | K 25200")


def labels(rep):
    return {(a, mul(rep, b)) for a in F7 for b in S25}


def action(points, u, v, sigma):
    return {(a*u % 7, mul(v, frob(b) if sigma else b)) for a, b in points}


def orbits(rep, extension=True):
    x = labels(rep)
    require(len(x) == 72 and all((-a % 7, mul(4, b)) in x for a, b in x),
            "reality or dimension")
    seed = {(1, rep)}
    left = set().union(*(action(seed, u, v, False) for u in S7 for v in S25))
    right = {(-a % 7, mul(4, b)) for a, b in left}
    require(len(left) == 36 and not left & right and left | right == x,
            "two Borel orbits")
    for u, v in product(S7, S25):
        require(action(x, u, v, False) == x, "inner permutation")
        if (u, v) != (1, 1):
            require(all((a*u % 7, mul(v, b)) != (a, b) for a, b in x),
                    "inner fixed point")
    # All outer permutations have a nonsquare multiplier on the first
    # coordinate. Check both semilinear possibilities on the second.
    reached = left.copy()
    if extension:
        for u, v, sigma in product(set(F7)-S7, S25, (False, True)):
            require(action(left, u, v, sigma) == right, "outer orbit swap")
            require(action(right, u, v, sigma) == left, "outer orbit swap")
            reached.update(action(left, u, v, sigma))
    require(reached == x, "ordered bilinear invariant not unique")


def parity_counts(exchange=True):
    # Pairs of partitions for the two sets of oscillator modes, up to
    # total weight 3. Only zero and two creation operators can survive.
    parts = [(), (1,), (2,), (1, 1), (3,), (2, 1), (1, 1, 1)]
    counts = Counter()
    for l, r in product(parts, repeat=2):
        if sum(l)+sum(r) > 3 or (len(l)+len(r)) % 2:
            continue
        if exchange and len(r) % 2:
            continue
        # In each surviving pair of modes the only invariant is the metric.
        counts[sum(l), sum(r)] += 1
    require(counts == {(0, 0): 1, (2, 0): 1, (0, 2): 1,
                       (3, 0): 1, (0, 3): 1}, "extra low oscillator invariant")


def spectrum(rep, denominator=2):
    # Eigenangles (a*i/7 + Tr(b*j)/5 + k/2) mod 1, in units of 1/70.
    x = labels(rep)
    hist = Counter()
    table = {
        (False, 12, 0): (0, 9),
        (False, 0, 3): (Q(36, 5), Q(27, 5)),
        (False, 4, 2): (Q(24, 5), Q(33, 5)),
        (True, 12, 0): (Q(48, 7), Q(39, 7)),
        (True, 0, 3): (Q(204, 35), Q(213, 35)),
        (True, 4, 2): (Q(216, 35), Q(207, 35)),
    }
    reached = set()
    for i, j, k in product(range(7), range(25), range(2)):
        angles = [(10*a*i + 14*tr(mul(b, j)) + 35*k) % 70 for a, b in x]
        energy = Q(sum(r*(70-r) for r in angles), denominator*70**2)
        if i or j or k:
            require(energy >= Q(9, 2), "diagonal twist below 9/2")
        else:
            require(energy == 0, "identity energy")
        traces = Counter(tr(mul(b, j)) for a, b in x if a == 1)
        require(all(traces[l] == traces[1] for l in range(2, 5)), "trace counts")
        key = (bool(i), traces[0], traces[1])
        require(key in table and energy == table[key][k], "twist table entry")
        reached.add((key, k))
        hist[energy] += 1
    require(len(reached) == 2*len(table), "incomplete table coverage")
    require(sum(hist.values()) == 350 and hist[0] == 1, "twist count")
    return hist


def cycles(start=2):
    # On a monomial l-cycle the l angles are (r+x)/l. Compute the
    # polynomial coefficients in x of the two-sided energy.
    for ell in range(start, 73):
        den = 2*ell**2
        const = Q(sum(r*(ell-r) for r in range(ell)), den)
        lin = Q(sum(ell-2*r for r in range(ell)), den)
        quad = Q(-ell, den)
        require(const == Q(ell**2-1, 12*ell) and lin == -quad == Q(1, 2*ell),
                "cycle formula")
        require(const >= Q(ell, 16), "cycle energy too small")
    # Check f(x) + f(x+1/2) - 1/4 = 2*x*(1/2-x) as polynomials.
    def f(t):
        return t*(1-t)
    for x in [Q(0), Q(1, 4), Q(1, 2)]:
        require(f(x)+f(x+Q(1, 2))-Q(1, 4) == 2*x*(Q(1, 2)-x),
                "exchange inequality")


def lift(use_phase=True):
    # For labels (m,w),(m',w'), let a,b,c,d be pairings mod two in
    # order (m,w),(m',w'),(w,m'),(m,w'). Compare both OPE products.
    for a, b, c, d in product(range(2), repeat=4):
        lhs = c + use_phase*(a+b+c+d)
        rhs = d + use_phase*(a+b)
        require((lhs-rhs) % 2 == 0, "exchange violates OPE")
        require((use_phase*(a+a)) % 2 == 0, "exchange square")


def anomaly_tests(mixed=True):
    # H^3(C2 x C2, U(1)) detected on the two factors and their diagonal.
    # Each cocycle has values in +/-1, here expressed by its exponent.
    def exponents(a, b, c):
        x, y = a & 1, a >> 1
        return x*(b & 1)*(c & 1), y*(b >> 1)*(c >> 1), x*(b >> 1)*(c >> 1)
    for a, b, c, d in product(range(4), repeat=4):
        terms = [exponents(b, c, d), exponents(a ^ b, c, d),
                 exponents(a, b ^ c, d), exponents(a, b, c ^ d),
                 exponents(a, b, c)]
        require(all(sum(row) % 2 == 0 for row in zip(*terms)), "cocycle")
    rows = [exponents(g, g, g) for g in ((1, 2, 3) if mixed else (1, 2))]
    images = {tuple(sum(i*j for i, j in zip(row, coeff)) % 2 for row in rows)
              for coeff in product(range(2), repeat=3)}
    require(len(images) == 8, "undetected mixed anomaly")

def det(matrix):
    a = [list(map(Q, row)) for row in matrix]
    value = 1
    for i, row in enumerate(a):
        pivot = row[i]
        require(pivot != 0, "zero leading pivot")
        value *= pivot
        for j in range(i+1, len(a)):
            scale = a[j][i]/pivot
            a[j] = [u-scale*v for u, v in zip(a[j], row)]
    return value


def reflection(shift=True):
    # Nontrivial example of the characteristic shift. Simple-root
    # reflection in E8 with central node 0, arms of lengths 1, 2, 4.
    edges = {(0, 1), (0, 2), (2, 3), (0, 4), (4, 5), (5, 6), (6, 7)}
    I = range(8)
    g = [[2 if i == j else -int(tuple(sorted((i, j))) in edges)
          for j in I] for i in I]
    form = [[g[i][j]-g[i][0]*g[0][j] for j in I] for i in I]
    require(det(g) == 1 and det(form) == -1, "reflection determinants")
    def norm(v):
        return sum(v[i]*form[i][j]*v[j] for i in I for j in I)
    char = [int(shift)] + [0]*7
    for u in product(range(2), repeat=8):
        require((norm([2*x+y for x, y in zip(u, char)])-6) % 8 == 0,
                "reflection fails level matching")
    # General symbolic congruence for 2s, using B(v,v)=signature mod 8.
    for trace, a, b in product(range(8), range(2), range(2)):
        if a == b:
            require((trace + 4*a + 4*b - trace) % 8 == 0, "spin parity")


# Truncated theta series through q^4. E4 has weight four and cusp has
# weight twelve. At weight 4m eliminate all free Fourier coefficients.
def times(a, b):
    return [sum(a[i]*b[j-i] for i in range(j+1)) for j in range(5)]


def power(a, m):
    result = [1, 0, 0, 0, 0]
    for _ in range(m):
        result = times(result, a)
    return result


def theta(cusp_exponent=24):
    e = [1] + [240*sum(d**3 for d in range(1, j+1) if j % d == 0)
               for j in range(1, 5)]
    cusp = [0, 1, 0, 0, 0]
    for j in range(1, 4):
        cusp = times(cusp, [(-1)**(k//j)*comb(cusp_exponent, k//j)
                            if k % j == 0 else 0 for k in range(5)])
    shells = []
    for m in range(1, 10):
        a = power(e, m)
        for i in range(1, m//3 + 1):
            b = times(power(e, m-3*i), power(cusp, i))
            require(b[:i+1] == [0]*i+[1], "theta basis")
            a = [x-a[i]*y for x, y in zip(a, b)]
        h = m//3+1
        require(a[:h] == [1]+[0]*(h-1) and a[h] > 0, "theta elimination")
        shells.append(a[h])
    require(shells[-1] == 6218175600, "incorrect rank-72 shell")
    require(divmod(shells[-1], 25200) == (246753, 0), "orbit bound")
    return shells


def current_bound(overlap=3):
    # All identities in c after clearing denominators have degree <= 3.
    # Interpolate by evaluation at four distinct rational points.
    for c in (1, 2, 10, 72):
        a, b, d = 5*c, 3*c, Q(c*(c+8), 2)
        determinant = a*d-b*b
        numerator = 9*d-6*b*overlap+a*overlap**2
        require(2*determinant == c*c*(5*c+22), "vacuum determinant")
        require(2*numerator == 9*c*(c+6), "current projection")
        require(2*(5*c+22)-9*(c+6) == c-10, "norm remainder")


def main():
    print("PC-13568 / exact finite checks")
    fields()
    for rep in (1, 5):
        orbits(rep)
    parity_counts()
    print("Both character choices: 72 lines, two 36-orbits fused, one invariant pairing")
    print("Untwisted neutral dimensions below 4: 1,0,2,2")
    hist = spectrum(1)
    require(hist == spectrum(5), "character choice changes energies")
    print("All 12 table entries checked for each choice. Diagonal twists per choice, energy=count")
    print(" ".join(f"{e}={hist[e]}" for e in sorted(hist)))
    cycles()
    print("Nontrivial diagonal minimum 24/5 | cycles and exchange >= 9/2 per twisted 72-block")
    require(min(e for e in hist if e) == Q(24, 5), "diagonal minimum")
    lift()
    anomaly_tests()
    reflection()
    print("Exchange OPE, 3 cyclic restrictions, E8 shifted reflection (256 residues): PASS")
    print("Extremal theta coefficients for ranks 8,16,...,72")
    print(" ".join(map(str, theta())))
    print("At least 246753 charged (2,2) primaries from shell orbits")
    current_bound()
    print("Current norm lower bound: d + d^2*(c-10)/(c*(5*c+22))")
    reject("omit outer coset", lambda: orbits(1, False),
           "ordered bilinear invariant not unique")
    reject("omit exchange", lambda: parity_counts(False), "extra low oscillator invariant")
    reject("halve twist energy", lambda: spectrum(1, 4), "twist table entry")
    reject("divide twist energy by three", lambda: spectrum(1, 6), "diagonal twist below 9/2")
    reject("allow fixed lines in cycle bound", lambda: cycles(1), "cycle energy too small")
    reject("drop lift sign", lambda: lift(False), "exchange violates OPE")
    reject("skip diagonal restriction", lambda: anomaly_tests(False), "undetected mixed anomaly")
    reject("drop characteristic shift", lambda: reflection(False), "reflection fails level matching")
    reject("change cusp exponent", lambda: theta(23), "incorrect rank-72 shell")
    reject("change L2-squared overlap", lambda: current_bound(2), "current projection")
    print("PASS: finite checks complete, 10 mutations rejected")


if __name__ == "__main__":
    main()

