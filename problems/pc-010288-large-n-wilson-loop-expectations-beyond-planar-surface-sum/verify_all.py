"""PC-010288. Finite exact checks of the formulas in proof.md. Standard library only."""

from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations, product
from math import comb, factorial, prod

cache = lru_cache(maxsize=None)
ONE = F(1)
ZERO = F(0)


def check(label, actual, expected):
    if actual != expected:
        raise AssertionError(f"{label}: got {actual}, expected {expected}")


def reject(label, bad, expected):
    # Only an actual failure of the same numerical equality checker counts.
    try:
        check(label, bad, expected)
    except AssertionError:
        print(f"REJECT {label} ({bad} != {expected})")
        return
    raise AssertionError(f"mutant escaped: {label}")


def cat(j):
    return comb(2*j, j) // (j+1)


def coeff(n, j):
    if j == 0:
        return ONE
    if j > n:
        return ZERO
    return (-1)**j * F(n, n+j) * comb(n+j, 2*j) * cat(j)


def weak(n, t):
    return sum(coeff(abs(n), j) * t**j for j in range(abs(n)+1))


@cache
def moment(law, p, k):
    if k == 0:
        return ONE
    if law == "formal":
        # Non-symmetric indeterminates specialized to rationals.
        return F((p+1)*(k+2)+1, 7+abs(k))
    beta = law[p]
    if abs(beta) <= F(1, 2):
        return beta if abs(k) == 1 else ZERO
    return (-1 if beta < 0 and k % 2 else 1) * weak(k, ONE/(2*abs(beta)))


def marginal_tests():
    # Chebyshev recurrence for cos(n theta) in x=4 sin^2(theta/2).
    earlier, row = [ONE], [ONE, -F(1, 2)]
    for n in range(1, 33):
        check("cosine polynomial", [a*cat(j) for j, a in enumerate(row)],
              [coeff(n, j) for j in range(n+1)])
        check("critical match", weak(n, ONE), F(n == 1, 2))
        nxt = [ZERO]*(n+2)
        for j, a in enumerate(row):
            nxt[j] += 2*a
            nxt[j+1] -= a
        for j, a in enumerate(earlier):
            nxt[j] -= a
        earlier, row = row, nxt
    print("PASS one-square cosine coefficients and critical match, n=1..32")


def inverse(word):
    return tuple(-e for e in reversed(word))


# The 2 by 1 grid. Horizontal edges 1,2 below 3,4, vertical 5,6,7.
# Both positive square circuits start at the bottom of the middle edge.
P = (6, -3, -5, 1)
Q = (2, 7, -4, -6)
SQUARE = (P, Q)
SPLIT = (1, 2)
CHAIN = (1, -6)
TREES = (tuple(product((1, -3, -5), (2, 7, -4))) +
         tuple((a, -6) for a in (1, -3, -5)) +
         tuple((6, b) for b in (2, 7, -4)))
LAW = (F(1), F(1))
ASYM = (F(3, 4), F(-2))


@cache
def nc(n):
    # Choose the block containing 0, then partition each intervening interval.
    if n == 0:
        return ((),)
    out = []
    for mask in range(1 << (n-1)):
        block = (0,) + tuple(i for i in range(1, n) if mask & (1 << (i-1)))
        gaps = []
        for a, b in zip(block, block[1:] + (n,)):
            gaps.append(tuple(tuple(tuple(i+a+1 for i in B) for B in pi)
                              for pi in nc(b-a-1)))
        for pieces in product(*gaps):
            out.append((block,) + sum(pieces, ()))
    check("NC count", len(out), cat(n))
    return tuple(out)


@cache
def cumulant(law, p, signs):
    value = moment(law, p, sum(signs))
    for pi in nc(len(signs)):
        if len(pi) > 1:
            value -= prod(cumulant(law, p, tuple(signs[i] for i in B)) for B in pi)
    return value


def cycles(perm):
    seen = set()
    out = []
    for i in perm if isinstance(perm, dict) else range(len(perm)):
        if i in seen:
            continue
        part = []
        while i not in seen:
            part.append(i)
            seen.add(i)
            i = perm[i]
        out.append(tuple(part))
    return out


def blue_options(edge, positions, sides, owners, pivots, law, mutant):
    plus = tuple(i for i in positions if sides[i] > 0)
    minus = tuple(i for i in positions if sides[i] < 0)
    if len(plus) != len(minus):
        return
    p = next((j for j, e in enumerate(pivots) if abs(e) == edge), None)
    # Every alternating rotation system on this bond, of every genus.
    for neg, pos in product(permutations(minus), permutations(plus)):
        b = dict(zip(plus+minus, neg+pos))
        blocks = cycles(b)
        weight = ONE
        for B in blocks:
            if p is None:
                j = len(B)//2 - 1
                weight *= cat(j) * (1 if mutant == "unsigned" else (-1)**j)
                continue
            old = tuple(i for i in B if owners[i] != p)
            if not old or (mutant != "adjacent" and
                           any(owners[i] == owners[b[i]] == p for i in B)):
                break
            used = B if mutant == "all" else old
            weight *= cumulant(law, p, tuple(1 if sides[i] == pivots[p] else -1
                                              for i in used))
        else:
            yield tuple(b.items()), len(blocks), weight


def rotations(rows):
    a, sides, owners = [], [], []
    for owner, word in rows:
        i = len(a)
        a.extend(range(i+1, i+len(word)))
        a.append(i)
        sides.extend(word)
        owners.extend([owner]*len(word))
    return a, sides, owners


def connected(a, b):
    stack, seen = [0], {0}
    while stack:
        i = stack.pop()
        for j in (a[i], b[i]):
            if j not in seen:
                stack.append(j)
                seen.add(j)
    return len(seen) == len(a)


@cache
def maps(loop, pivots, law, mutant=""):
    # No sweep, trace expansion or NC choice in the map generator.
    # Directional balance on bottom bonds fixes signed square multiplicities.
    net = [loop.count(-i) - loop.count(i) for i in (1, 2)]
    sizes = [sum(abs(e) == abs(t) for e in loop) for t in pivots]
    for i in (0, 1):
        if abs(pivots[i]) == 6:
            sizes[i] += sizes[1-i]
    choices = [range(abs(k), cap+1, 2) for k, cap in zip(net, sizes)]
    total, number = ZERO, 0
    for ns in product(*choices):
        rows = [(-1, loop)]
        divisor = 1
        for p, (n, k) in enumerate(zip(ns, net)):
            for mult, word in (((n+k)//2, SQUARE[p]), ((n-k)//2, inverse(SQUARE[p]))):
                rows.extend([(p, word)]*mult)
                divisor *= factorial(mult)
        a, sides, owners = rotations(rows)
        groups = {}
        for i, e in enumerate(sides):
            groups.setdefault(abs(e), []).append(i)
        keys = sorted(groups, key=lambda e: e not in {abs(x) for x in pivots})
        options = [tuple(blue_options(e, groups[e], sides, owners, pivots, law, mutant))
                   for e in keys]
        b = list(range(len(a)))
        count = 0
        subtotal = ZERO

        def extend(level, blue_count, weight):
            nonlocal count, subtotal
            if level == len(keys):
                if not connected(a, b):
                    return
                count += 1
                subtotal += weight
                return
            for pairs, k, val in options[level]:
                for i, j in pairs:
                    b[i] = j
                new_count = blue_count - len(pairs) + k
                # Treat unused stubs as leaves. Once all pivots are present
                # the partial graph is connected, and genus cannot decrease.
                after_pivots = (level+1 == len(keys) or
                                keys[level+1] not in (abs(pivots[0]), abs(pivots[1])))
                if after_pivots and mutant != "genus":
                    faces = len(cycles([a[i] for i in b]))
                    if len(rows) + new_count + faces != len(a) + 2:
                        continue
                extend(level+1, new_count, weight*val)
            for i in groups[keys[level]]:
                b[i] = i

        extend(0, len(a), ONE)
        check("free labeling action", count % divisor, 0)
        number += count//divisor
        total += subtotal / (1 if mutant == "labeled" else divisor)
    return total, number


# Independent reference. Gauge the primal tree to I, substitute both
# plaquettes and use centered alternating products, with no map enumeration.
def letters(loop, pivots):
    word = loop
    order = sorted((0, 1), key=lambda p: abs(pivots[p]) == 6)
    for p in order:
        pivot = pivots[p]
        face = SQUARE[p]
        i = face.index(pivot)
        replacement = (10+p,) + inverse(face[i+1:]+face[:i])
        word = sum((replacement if e == pivot else inverse(replacement)
                    if e == -pivot else (e,) for e in word), ())
    return tuple((abs(e)-10, 1 if e > 0 else -1) for e in word if abs(e) >= 10)


@cache
def free(law, word):
    merged = []
    for p, k in word:
        if merged and merged[-1][0] == p:
            k += merged.pop()[1]
        if k:
            merged.append((p, k))
    if not merged:
        return ONE
    if len(merged) == 1:
        return moment(law, *merged[0])
    if merged[0][0] == merged[-1][0]:
        return free(law, tuple(merged[1:]+merged[:1]))
    result = ZERO
    for mask in range(1, 1 << len(merged)):
        factor = -ONE
        kept = []
        for i, x in enumerate(merged):
            if mask >> i & 1:
                factor *= -moment(law, *x)
            else:
                kept.append(x)
        result += factor * free(law, tuple(kept))
    return result


COMM = P+Q+inverse(P)+inverse(Q)
SPUR = P+inverse(P)
TWICE = P*2


def map_tests():
    tests = 0
    counted = 0
    check("two runs", cumulant(LAW, 0, (1, 1, -1, -1)), F(11, 256))
    check("alternation", cumulant(LAW, 0, (1, -1, 1, -1)), -F(13, 256))
    laws = (LAW, ASYM, (F(1, 3), F(-1, 4)), "formal")
    for loop in (P, P+Q, P+inverse(Q), TWICE, SPUR, (6, -6), (2, 7, -7, -2)):
        for law in laws:
            baseline = free(law, letters(loop, SPLIT))
            for tree in TREES:
                actual, n = maps(loop, tree, law)
                check("tree/gauge", free(law, letters(loop, tree)), baseline)
                check("static spherical sum", actual, baseline)
                tests += 1
                counted += n
    for loop, trees in ((COMM, (SPLIT,)), (P+Q+inverse(P)+Q, (SPLIT,)),
                        ((P+Q)*2, (SPLIT,)), (P*3, (SPLIT,)),
                        ((1, 2, 7, -4, -3, -5)*2, (CHAIN, (6, 2), SPLIT)),
                        ((1, 2, 7, -4, -3, -5)+inverse((1, 2, 7, -4, -3, -5)),
                         (CHAIN, (6, 2), SPLIT))):
        for law in laws:
            for tree in trees:
                actual, n = maps(loop, tree, law)
                check("repeated and mixed words", actual, free(law, letters(loop, SPLIT)))
                tests += 1
                counted += n
    print(f"PASS static maps vs centered words, {tests} cases, {counted} maps counting repetitions")
    for label, loop, expected, count in (("p^2", TWICE, F(1, 4), 8),
                                          ("p p^-1", SPUR, ONE, 8),
                                          ("[p,q]", COMM, F(207, 256), 133)):
        value, n = maps(loop, SPLIT, LAW)
        check(label, (value, n), (expected, count))
        print(f"  beta=1, split tree, {label}: {n} maps, sum={value}")
    value, n = maps(COMM, (1, 7), LAW)
    check("second commutator tree", (value, n), (F(207, 256), 151))
    print(f"  beta=1, second tree, [p,q]: {n} maps, sum={value}")



def multiply(a, b, n):
    out = [ZERO]*n
    for i, x in enumerate(a[:n]):
        for j, y in enumerate(b[:n-i]):
            out[i+j] += x*y
    return out


def power(a, k, n):
    value = [ONE]+[ZERO]*(n-1)
    for _ in range(k):
        value = multiply(value, a, n)
    return value


def product_moments(law, size):
    # Recover (1+w)/S from Lagrange inversion, multiply transforms.
    total = [ONE, ONE]
    for p in range(len(law)):
        lead = moment(law, p, 1)
        poly = [lead]
        for j in range(1, size):
            known = power(poly, j+1, size)[j]/(j+1)
            poly.append((moment(law, p, j+1)-known)/(lead**j))
        reciprocal = [F((-1)**k) for k in range(size)]
        total = multiply(total, multiply(poly, reciprocal, size), size)
    return [power(total, n, size)[n-1]/n for n in range(1, size+1)]


def single_jet(n):
    # Coefficients in s after t = 2(1-exp(-s/2)).
    t = [ZERO, ONE, -F(1, 4), F(1, 24)]
    result = [ZERO]*4
    for j in range(4):
        for k, v in enumerate(power(t, j, 4)):
            result[k] += coeff(n, j)*v
    return result


def predicted_jet(n, correction=True):
    # Through s^3 for A=s. The cubic correction only uses e^0.
    base = [F(comb(n, j)) for j in range(n)]
    out = []
    for k in range(4):
        f = multiply(base, power([ONE, F(2)], k, n), n)
        out.append(f[-1] * F(-n, 2)**k/(factorial(k)*n))
    if correction:
        out[3] += multiply(base, [ZERO, ONE, F(3), F(2)], n)[-1]/12
    return out


def series_tests():
    for law in (LAW, ASYM, (F(1, 3), F(2, 5)), (F(1), F(2), F(3, 4))):
        word = tuple((p, 1) for p in range(len(law)))
        for n, v in enumerate(product_moments(law, 4 if len(law) == 2 else 3), 1):
            check("Lagrange vs alternating freeness", v, free(law, word*n))
    for n in range(1, 25):
        check("matched expansion", predicted_jet(n), single_jet(n))
    print("PASS 15 free-product moments by series reversion and centered words")
    print("PASS predicted cubic jet vs exact microscopic moments, n=1..24")


# Integration by parts (14)-(15) for products of traces of powers of one U.
# A trace is encoded by a string of letters D and E. We retain powers t^0..3.
ORDER = 3


def rotate(tr):
    return min(tr[i:]+tr[:i] for i in range(len(tr)))


def canonical(traces):
    return tuple(sorted(rotate(s) for s in traces if s))


def ibp(q):
    @cache
    def compute(traces, budget):
        if not traces:
            return (ONE,)+(ZERO,)*budget
        degree = sum(len(x)+x.count("E") for x in traces)
        if degree >= 2*budget+2:
            return (ZERO,)*(budget+1)
        for i, tr in enumerate(traces):
            if "E" in tr:
                others = traces[:i]+traces[i+1:]
                a = compute(canonical(others+(tr.replace("E", "DD", 1),)), budget)
                b = compute(canonical(others+(tr.replace("E", "EE", 1),)), budget)
                return tuple((x-y)/2 for x, y in zip(a, b))
        out = [ZERO]*(budget+1)
        if budget == 0:
            return tuple(out)
        # Mark the first D as X in tr(X R). Differentiate each other D.
        R = traces[0][1:]
        tail = traces[1:]
        for j, tr in enumerate((R,)+tail):
            for i in range(len(tr)):
                A, B = tr[:i], tr[i+1:]
                # derivative = X + (XE + XD + EX - DX)/2
                for left, right, num in (("", "", 2), ("", "E", 1), ("", "D", 1),
                                         ("E", "", 1), ("D", "", -1)):
                    if j == 0:
                        new = (A+left, right+B) + tail
                        factor = -F(num, 2)
                    else:
                        new = (R+right+B+A+left,) + traces[1:j] + traces[j+1:]
                        factor = -F(num, 2)*q
                    sub = compute(canonical(new), budget-1)
                    for k, v in enumerate(sub, 1):
                        out[k] += factor*v
        return tuple(out)

    def expand(windings):
        terms = {(): ONE}
        for n in windings:
            words = {}
            for factors in product(("", "D", "E"), repeat=abs(n)):
                s = "".join(factors)
                sign = (-1)**s.count("D") if n < 0 else 1
                key = canonical((s,))
                words[key] = words.get(key, ZERO)+sign
            new_terms = {}
            for a, c in terms.items():
                for b, d in words.items():
                    key = tuple(sorted(a+b))
                    new_terms[key] = new_terms.get(key, ZERO)+c*d
            terms = new_terms
        result = [ZERO]*(ORDER+1)
        for key, value in terms.items():
            for k, v in enumerate(compute(key, ORDER)):
                result[k] += v*value
        return result
    return expand


def circle_jet(n):
    # Independent N=1 check. I_n(1/t)/I_0(1/t) from the Bessel equation.
    def raw(m):
        a = [ONE]
        for j in range(1, ORDER+1):
            a.append(a[-1]*F((2*j-1)**2-4*m*m, 8*j))
        return a
    top, bottom = raw(n), raw(0)
    for j in range(1, ORDER+1):
        top[j] -= sum(bottom[k]*top[j-k] for k in range(1, j+1))
    return top


def ibp_tests():
    planar, circle = ibp(ZERO), ibp(ONE)
    tests = [(k,) for k in range(1, 8)] + [(1, -1), (2, -1), (1, 2), (2, -3),
                                                   (1, -1, 1), (1, 2, -3)]
    for word in tests:
        expected = [ONE]
        for k in word:
            expected = multiply(expected, [coeff(abs(k), j) for j in range(4)], 4)
        check("planar integration by parts", planar(word), expected)
        check("circle integration by parts", circle(word), circle_jet(sum(word)))
    for N in (1, 2, 3, 5, 11):
        q = F(1, N*N)
        step = ibp(q)
        check("first moment", step((1,))[:3], [ONE, -F(1, 2), -q/8])
        check("trace pair", step((1, -1))[1], q-1)
    print("PASS integration by parts through t^3, 13 planar and 13 circle tests")
    print("PASS rank corrections for N=1,2,3,5,11")


def controls():
    reject("omit opposite plaquette orientation", weak(1, ONE), F(3, 4))
    for label, mutant, loop, target in (
        ("weight all incidences", "all", TWICE, F(1, 4)),
        ("count labeled square copies", "labeled", TWICE, F(1, 4)),
        ("allow adjacent new sides", "adjacent", SPUR, ONE),
        ("drop Haar signs", "unsigned", TWICE, F(1, 4)),
        ("allow handles", "genus", TWICE, F(1, 4)),
    ):
        reject(label, maps(loop, SPLIT, LAW, mutant)[0], target)
    reject("omit cubic correction", predicted_jet(2, False)[3], single_jet(2)[3])
    reject("omit joining traces at N=2", ibp(ZERO)((1, -1))[1], -F(3, 4))
    print("PASS all 8 negative controls failed their target equalities")


def main():
    marginal_tests()
    map_tests()
    series_tests()
    ibp_tests()
    controls()
    print("PASS PC-010288 finite exact checks")


if __name__ == "__main__":
    main()
