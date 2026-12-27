#!/usr/bin/env python3
"""Small exact checks for the PC-244 partial results. No external input."""
import sys
from fractions import Fraction as Q
from itertools import permutations, product
from math import comb, factorial, prod

if not __debug__:
    raise SystemExit("Optimized Python is disabled for this verifier.")


class CheckFailed(Exception):
    pass


def require(ok, what):
    if not ok:
        raise CheckFailed(what)


def negative_control(test, name):
    try:
        test()
    except CheckFailed:
        print("PASS  Negative control rejected  " + name)
        return
    raise CheckFailed("Negative control passed unexpectedly  " + name)


def swapped_test(x, y):
    """Raw four-amplitude contractions on real integer vectors, then normalize."""
    k = len(next(iter(x)))
    norm = (sum(a*a for a in x.values()) * sum(b*b for b in y.values()))
    total = 0
    for mask in product((0, 1), repeat=k):
        for i, a in x.items():
            for j, b in y.items():
                u = tuple((j[h] if mask[h] else i[h]) for h in range(k))
                v = tuple((i[h] if mask[h] else j[h]) for h in range(k))
                total += a*b*x.get(u, 0)*y.get(v, 0)
    return Q(total, (2**k)*norm)


def product_examples():
    checked = 0
    for k in (2, 3, 5):
        for vec in [(1, 1), (1, 1, 1), (5, 1, 1), (3, 3, 1), (2, 2, 2, 1)]:
            x = {(i, i)+(0,)*(k-2): a for i, a in enumerate(vec)}
            norm = sum(a*a for a in vec)
            purity = Q(sum(a**4 for a in vec), norm**2)
            require(swapped_test(x, x) == (1+purity)/2, "Schmidt equality")
            cap = Q(max(vec)**2, norm)
            full = 1//cap
            require(purity <= full*cap**2+(1-full*cap)**2, "collision cap")
            if len(set(vec[:-1])) == 1:
                require(purity == full*cap**2+(1-full*cap)**2, "capped optimum")
            checked += 1
    ghz = {(0, 0, 0): 1, (1, 1, 1): 1}
    other = {(0, 0, 1): 2, (0, 1, 0): -1, (1, 0, 0): 3}
    require(swapped_test(ghz, ghz) == Q(5, 8) < Q(3, 4), "strict tree loss")
    require(2*swapped_test(ghz, other) < swapped_test(ghz, ghz)
            + swapped_test(other, other), "different messages")
    anti = {p: parity(p) for p in permutations(range(4))}
    split = {(p[:2], p[2:]): s for p, s in anti.items()}
    require(swapped_test(split, split) == Q(7, 12), "four-label alternating state")
    print("PASS  Explicit SWAP contractions  %d Schmidt examples, GHZ, unequal inputs, wedge^4" % checked)


def algebra():
    # Rational identities have nonzero denominators at the evaluation points.
    # After clearing them the polynomial degrees are < 16 separately in each
    # variable (and at most one in R). Grid equality is coefficient equality.
    for n, t in product(range(1, 17), range(2, 18)):
        D = t*t+n
        f = Q((t+n)**2, (n+1)*D)
        loss = Q(n*(2*t*t+n-1), 2*D**2)
        odds = Q((t+n)*D, (n+1)*t*(t+1))
        critical = Q(2*n, n+1)
        require(2*loss == 1-Q(t**4+n, D**2), "purity formula")
        require(1-f == Q(n*(t-1)**2, (n+1)*D), "overlap loss")
        for R in (1, 3):
            require(1-f+R*(loss-Q(n, 2*(n+1))) ==
                    (1-f)*(1-Q(R*(t+1)**2, 2*D)), "uniform comparison")
        df = Q(2*(t+n)*D-2*t*(t+n)**2, (n+1)*D**2)
        dl = Q(n*(4*t*D-4*t*(2*t*t+n-1)), 2*D**3)
        require(df == Q(-2*n*(t+n)*(t-1), (n+1)*D**2), "F derivative")
        require(dl == Q(-2*n*t*(t*t-1), D**3), "L derivative")
        require(df == odds*dl, "stationary odds")
        require(odds-critical == Q((t-n)*(t*t-n), (n+1)*t*(t+1)), "critical roots")
        require(odds*Q((t+1)**2, 2*D)-1 ==
                Q((t-1)*(t-n), 2*(n+1)*t), "stationary comparison")
        require((n+1)*D-n*(t+1)**2 == (t-n)**2, "uniform threshold")
        require((t+n)*(t*t+n) == t**3+n*t*t+n*t+n*n, "odds expansion")

        u, z = Q(n, 40), Q(t, 80)
        H, W = 1+u-2*z, 1-z
        b = H*(1-2*u)/(H-2*u)
        s = (1-b)/2
        require(s*H == u*(H-b), "unequal stationary substitution")
        require((H-2*u)*(H-b)-u*(W+2*u) == -u*(u+z)-2*z*H,
                "unequal stationary sign")
        # Identity before imposing z H(H-b) = bu(W+2u).
        require(H*(H-b)*(W-2*u) + b*(u*(u+z)+2*z*H) ==
                b*u*(W+2*u)-z*H*(H-b), "stationary contradiction")
        x, y = Q(n, 17), Q(t, 18)
        require(4*(x-y)**2-x*x+2*y*y-y**4 ==
                3*(x-Q(4, 3)*y)**2+y*y*(Q(2, 3)-y*y), "quadratic completion")
        require(4*(1-y)**2-1+2*y*y-y**4 == (1-y)**2*(4-(1+y)**2),
                "boundary completion")
        require((2-x*x)**2-(5-4*x) == (1-x)**2*(x*x+2*x-1),
                "binary comparison")
        require(n*((1-z)**2/n+z*z-(1-b)/n) == b-2*z+(n+1)*z*z,
                "flat residual collision")
    print("PASS  Exact polynomial identities  16 by 16 grid, reciprocal and residual branches")


def bracket(fn):
    lo, hi = Q(5), Q(6)
    require(fn(lo) < 0 < fn(hi), "root not bracketed")
    for _ in range(64):
        mid = (lo+hi)/2
        if fn(mid) > 0:
            hi = mid
        else:
            lo = mid
    require(fn(lo) < 0 < fn(hi), "root signs after isolation")
    return lo, hi


def f3(t):
    return Q((t+2)**2, 3*(t*t+2))


def l3(t):
    return Q(2*t*t+1, (t*t+2)**2)


def w3(t):
    p = (t+2)*(t*t+2)
    return Q(p, p+3*t*(t+1))


def gap(w, t):
    return w*l3(t)+(1-w)*(Q(2, 3)-f3(t))


def optimality():
    def quartic(t):
        return t**4-4*t**3-4*t*t-8*t-3
    for t in range(1, 9):
        require(3*(t*t+2)**2*(Q(2, 3)-f3(t)-l3(t)) == quartic(t),
                "crossing quartic")
    require(gap(Q(1, 2), 1) == 0, "fair gap")
    require(1-Q(1, 2)*l3(1) == Q(5, 6), "fair soundness")
    require(w3(2) == Q(4, 7) and gap(w3(2), 1) == gap(w3(2), 2) == Q(1, 21),
            "critical bias")
    require(w3(5) == Q(21, 31) and gap(w3(5), 5) == Q(169, 2511),
            "rational bias")
    lo, hi = bracket(quartic)
    require(Q("0.68095146") < w3(lo) < w3(hi) < Q("0.68095147"), "optimal weight")
    require(Q("0.06731833") < l3(hi) < l3(lo) < Q("0.06731834"), "optimal gap")
    print("PASS  Fair soundness 5/6, critical gap 1/21, rational gap 169/2511")
    print("PASS  0.68095146 < optimal weight < 0.68095147")
    print("PASS  0.06731833 < optimal gap < 0.06731834")
    w = Q(87, 128)
    lo, hi = bracket(lambda t: 41*(t+2)*(t*t+2)-261*t*(t+1))
    require(w3(lo) < w < w3(hi), "dyadic odds")
    # Each F and L decreases on this bracket. Use the adverse endpoints.
    lower = w*l3(hi)+(1-w)*(Q(2, 3)-f3(lo))
    upper = w*l3(lo)+(1-w)*(Q(2, 3)-f3(hi))
    require(Q("0.06731649") < lower < upper < Q("0.06731650"), "dyadic gap")
    require(Q(31, 32)**8 > Q(2, 3) and Q(9, 16)**2 < Q(1, 3), "filter margins")
    require(Q(2, 3)**3 == Q(8, 27) < Q(1, 3), "three repetitions")
    print("PASS  0.06731649 < gap at 87/128 < 0.06731650, filter and repetition margins")
    negative_control(lambda: require(l3(hi) > Q(1, 10), "false bound"),
                     "a false lower bound on the active product-test loss")


def parity(p):
    return (-1)**sum(x > y for i, x in enumerate(p) for y in p[i+1:])


def exchange(p, i, j):
    a = list(p)
    a[i], a[j] = a[j], a[i]
    return tuple(a)


def compose(p, q):
    return tuple(p[j] for j in q)


def cycles(p):
    count = 0
    seen = set()
    for i in range(len(p)):
        if i not in seen:
            count += 1
            while i not in seen:
                seen.add(i)
                i = p[i]
    return count


def cosets():
    e = tuple(range(4))
    within = [e, exchange(e, 0, 1), exchange(e, 2, 3), (1, 0, 3, 2)]
    reps = [e]+[exchange(e, i, j) for i in (0, 1) for j in (2, 3)]+[(2, 3, 0, 1)]
    expanded = {compose(g, h): parity(g)*parity(h) for g in reps for h in within}
    require(expanded == {p: parity(p) for p in permutations(e)}, "six cosets")
    require([parity(p) for p in reps] == [1, -1, -1, -1, -1, 1], "coset signs")
    print("PASS  Four-factor antisymmetrizer  24 signed terms in six cosets")


def constraint_orbit(seed, a_sign=1):
    # Exact signed basis-orbit traversal for the two-message constraints.
    # A conflict forces all coefficients in this orbit to be zero.
    e = tuple(range(8))
    generators = [(exchange(e, i, i+1), -1) for i in (0, 1, 2, 4, 5, 6)]
    generators += [((4, 5, 2, 3, 0, 1, 6, 7), a_sign), ((0, 1, 6, 7, 4, 5, 2, 3), 1)]
    signs = {seed: 1}
    todo = [seed]
    consistent = True
    while todo:
        x = todo.pop()
        for g, sign in generators:
            y = compose(x, g)
            expected = sign*signs[x]
            if y not in signs:
                signs[y] = expected
                todo.append(y)
            elif signs[y] != expected:
                consistent = False
    return len(signs), consistent


def extension():
    seed = tuple(range(8))
    require(constraint_orbit(seed) == (factorial(8), True), "eight distinct labels")
    require(constraint_orbit((0, 1, 2, 3, 0, 4, 5, 6)) == (factorial(8)//2, False),
            "a repeated label")
    cases = 0
    for u, v in product(range(1, 7), repeat=2):
        size = 4*(u+v)
        edges = set()
        for start in range(0, size, 4):
            edges.update((start+i, start+i+1) for i in range(3))
        for i, j in product(range(u), range(u, u+v)):
            perm = tuple(range(size))
            for a in (0, 1):
                perm = exchange(perm, 4*i+a, 4*j+a)
            require(parity(perm) == 1, "block swap is even")
            edges.add((perm[4*i], perm[4*i+2]))
        seen = {0}
        for _ in range(size):
            for x, y in edges:
                if x in seen or y in seen:
                    seen.update((x, y))
        require(len(seen) == size, "minus-transposition connectivity")
        cases += 1
    print("PASS  Extension constraints  40320 distinct-label and 20160 repeated-label words")
    print("PASS  Minus-transposition connectivity  %d rectangular levels" % cases)
    negative_control(lambda: require(constraint_orbit(seed, -1)[1], "wrong sign"),
                     "an antisymmetric sign substituted for one even block swap")


def johnson():
    from itertools import combinations
    first = frozenset(range(4))
    for subset in combinations(range(8), 4):
        j = len(first.difference(subset))
        counts = [0]*5
        for a, b in product(range(4), range(4, 8)):
            perm = exchange(tuple(range(8)), a, b)
            counts[len(first.difference(perm[x] for x in subset))] += 1
        expected = [0]*5
        if j:
            expected[j-1] = j*j
        if j < 4:
            expected[j+1] = (4-j)**2
        expected[j] = 2*j*(4-j)
        require(counts == expected, "Johnson intersection counts")
    for t in range(-2, 3):
        require((2*t-1)*(16*t*t-6*t-1)-9*t ==
                (t-1)*(8*t-1)*(4*t+1), "Johnson cubic")
    for eigen, value in [(Q(1), Q(1)), (Q(1, 8), Q(5, 12)), (Q(-1, 4), Q(7, 12))]:
        double = (16*eigen**2-6*eigen-1)/9
        require(2*eigen*double == eigen+double, "second recurrence")
        require((1+double)/2 == value <= (2+eigen)/3, "pair operator inequality")
    print("PASS  Pair inequality  70 subsets, 1120 exchanges and three spectral values")


def nullity_psd(matrix):
    """Exact symmetric elimination. Return kernel dimension or reject."""
    n = len(matrix)
    zeros = 0
    for i in range(n):
        row = matrix[i]
        pivot = row[i]
        require(pivot >= 0, "negative pivot")
        nz = [j for j in range(i+1, n) if row[j]]
        if pivot == 0:
            require(not nz, "zero diagonal with off-diagonal")
            zeros += 1
            continue
        for k, j in enumerate(nz):
            z = Q(row[j], pivot)
            for h in nz[k:]:
                matrix[j][h] -= z*row[h]
    return zeros


def replace_label(state, old, new):
    other = tuple(i for i in state if i != old)
    sign = (-1)**(state.index(old)+sum(i < new for i in other))
    return tuple(sorted(other+(new,))), sign


def star_spectra():
    # Direct sum of matrix-unit exchanges on alternating messages. Decompose
    # by total occupation, with no use of the raising-equation proof.
    from itertools import combinations
    total = 0
    for d, m in [(4, 1), (5, 2), (6, 2), (7, 1), (8, 1)]:
        blocks = {}
        for state in product(combinations(range(d), 4), repeat=m+1):
            blocks.setdefault(tuple(sorted(sum(state, ()))), []).append(state)
        zeros = 0
        for states in blocks.values():
            n = len(states)
            index = {v: i for i, v in enumerate(states)}
            mat = [[0]*n for _ in states]
            for col, state in enumerate(states):
                mat[col][col] = 4*(d-4)
                center = state[0]
                for h, leaf in enumerate(state[1:], 1):
                    mat[col][col] += len(set(center).intersection(leaf))
                    for i in set(center).difference(leaf):
                        for j in set(leaf).difference(center):
                            changed = list(state)
                            changed[0], s1 = replace_label(center, i, j)
                            changed[h], s2 = replace_label(leaf, j, i)
                            mat[index[tuple(changed)]][col] += s1*s2
            require(mat == [list(row) for row in zip(*mat)], "swap sum symmetry")
            zeros += nullity_psd(mat)
            total += 1
        if d == 8 and m == 1:
            require(zeros == 1, "unique alternating ground state on eight labels")
    print("PASS  Cross-swap lower bound  %d exact positive-semidefinite blocks" % total)


def negative_dimension():
    s4 = [(p, parity(p)) for p in permutations(range(4))]
    terms = 0
    for t in (1, 2, 3):
        orders = list(permutations(range(t)))
        # All pairs at degrees one and two. Also two nontrivial degree-three pairs.
        pairs = list(product(orders, repeat=2)) if t < 3 else [(orders[1], orders[3]),
                                                               (orders[4], orders[5])]
        for a, b in pairs:
            merged = tuple(4*order[i]+h for i in range(t)
                           for order, start in ((a, 0), (b, 2))
                           for h in (start, start+1))
            coeffs = [0]*(4*t+1)
            for factors in product(s4, repeat=t):
                internal = tuple(4*i+j for i, (p, _) in enumerate(factors) for j in p)
                sign = prod(s for _, s in factors)
                c = cycles(compose(internal, merged))
                require(sign == (-1)**c, "cycle parity term")
                coeffs[c] += sign
                terms += 1
            require(sum(n*(-1)**j for j, n in enumerate(coeffs)) == 24**t,
                    "evaluation at minus one")
            for d in range(1, 4):
                require(sum(n*d**j for j, n in enumerate(coeffs)) == 0, "empty wedge")
            if a == b == orders[0]:
                for d in range(4, 11):
                    require(sum(n*d**j for j, n in enumerate(coeffs))
                            == (24*comb(d, 4))**t, "identity trace")
    print("PASS  Invariant trace expansion  %d signed cycle terms through degree three" % terms)


def discrete_grid():
    grids = 0
    for n in range(2, 26):
        basis = []
        for k in range(n):
            # k forward differences of the product of falling factorials.
            def poly(x):
                return prod((x-i)*(x-n-i) for i in range(k))

            def diff(x):
                return sum((-1)**(k-i)*comb(k, i)*poly(x+i) for i in range(k+1))

            row = [diff(x) for x in range(n)]
            norm = sum(a*a for a in row)
            require(all(sum(a*b for a, b in zip(row, old)) == 0 for old in basis),
                    "orthogonality")
            require(norm == factorial(2*k)*factorial(k)**2*comb(n+k, 2*k+1),
                    "discrete norm")
            value = diff(-1)
            require(value == (-1)**k*factorial(k)*factorial(n+k)//factorial(n),
                    "extrapolation value")
            ratio = Q(2*k+1, n)*prod(Q(n+i, n-i) for i in range(1, k+1))
            require(Q(value**2, norm) == ratio, "extrapolation ratio")
            basis.append(row)
            grids += 1
    print("PASS  Discrete orthogonality, norms and extrapolation  %d basis polynomials" % grids)


def main():
    algebra()
    optimality()
    product_examples()
    cosets()
    extension()
    johnson()
    star_spectra()
    negative_dimension()
    discrete_grid()
    print("PASS  All exact checks completed. General proofs are in the accompanying text.")


if __name__ == "__main__":
    main()
