"""Exact, deterministic finite checks for PC-5147. Standard library only."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, factorial


class FailedCheck(Exception):
    pass


def same(actual, required):
    if actual != required:
        raise FailedCheck((actual, required))


def reject(name, check):
    # Only a failed mathematical comparison counts as a rejected mutation.
    try:
        check()
    except FailedCheck:
        print("REJECTED  " + name)
        return 1
    raise RuntimeError("negative control escaped: " + name)


# Group multiplication, in the convention of the proof.
def compose(a, b):
    return tuple(a[i] for i in b)


def inverse(a):
    return tuple(a.index(i) for i in range(len(a)))


def swap(a):
    return a, inverse(a), 1


def wreath(x, y):
    a, b, e = x
    h, k, f = y
    if e:
        h, k = k, h
    return compose(a, h), compose(b, k), e ^ f


def chi(a):
    return sum(i == v for i, v in enumerate(a)) - 1


def character(w):
    a, b, e = w
    return chi(compose(a, b)) if e else chi(a) * chi(b)


def eye(n):
    return tuple(tuple(int(i == j) for j in range(n)) for i in range(n))


def mm(a, b):
    cols = list(zip(*b))
    return tuple(tuple(sum(x * y for x, y in zip(row, col))
                       for col in cols) for row in a)


def plus(a, b):
    return tuple(tuple(x + y for x, y in zip(r, s)) for r, s in zip(a, b))


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def representation(w):
    # Integral basis e_i - e_last on both zero-sum factors.
    a, b, flip = w
    d = len(a) - 1
    pairs = list(product(range(d), repeat=2))
    def entry(i, j, k, l):
        if flip:
            k, l = l, k
        return ((int(i == a[k]) - int(i == a[d])) *
                (int(j == b[l]) - int(j == b[d])))
    return tuple(tuple(entry(i, j, k, l) for k, l in pairs) for i, j in pairs)


def update_counts(dist, letter, multiply):
    result = dist.copy()
    for x, v in dist.items():
        result[multiply(x, letter)] += v
    return result


def check_full_support():
    # n=2, m=4. Work in the faithful regular group algebra of G^4.
    # The two range projectors commute. Scale their join by 256.
    e = (0, 1)
    a, b = swap(e), swap((1, 0))
    one = (e, e, 0)
    ab = wreath(a,b)
    same(wreath(b,a), ab)
    alphabet = (one, a, b, ab)
    same(len(set(alphabet)), 4)
    for i,j in product(range(4), repeat=2):
        same(wreath(alphabet[i], alphabet[j]), alphabet[i ^ j])
    def support(pair):
        return {sum(letter << (2*i) for i,letter in enumerate(word))
                for word in product(pair, repeat=4)}
    left, right = support((0,1)), support((0,2))
    def convolution(x,y):
        out = [0]*256
        for i,v in enumerate(x):
            for j,w in enumerate(y):
                out[i ^ j] += v*w
        return out
    x = [int(i in left) for i in range(256)]
    y = [int(i in right) for i in range(256)]
    xy = convolution(x,y)
    same(xy, [1]*256)
    z = [16*(u+v)-w for u,v,w in zip(x,y,xy)]
    same(convolution(z,z), [256*i for i in z])
    for col in (x,y):
        same(convolution(z,col), [256*i for i in col])
    dimension = 8**4
    rank = F(z[0],256)*dimension
    same(rank,496)
    print(f"PASS  full n=2 m=4 support, rank {rank} of {dimension}, idempotence and range")


def check_group():
    total = 0
    for n in (3, 4):
        perms = list(permutations(range(n)))
        identity = perms[0], perms[0], 0
        d = n - 1
        unit = eye(d*d)
        for w in product(perms, perms, range(2)):
            same(trace(representation(w)), character(w))
            total += 1
        for g in perms:
            k = swap(g)
            same(wreath(k, k), identity)
            doubled = plus(unit, representation(k))
            same(mm(doubled, doubled), plus(doubled, doubled))
            same(trace(doubled), d*(d+1))
    print(f"PASS  integral special characters on {total} wreath elements and all swaps")
    # Independent group-algebra and matrix trace calculations for n=3.
    perms = list(permutations(range(3)))
    ident = perms[0], perms[0], 0
    ks = list(map(swap, perms))
    mats = {w: plus(eye(4), representation(w)) for w in ks}
    totals = []
    tuples = 0
    for ell in range(1, 5):
        moment = F(0)
        for labels in product(ks, repeat=ell):
            dist = Counter({ident: 1})
            mat = eye(4)
            for w in labels:
                dist = update_counts(dist, w, wreath)
                mat = mm(mat, mats[w])
            same(sum(dist.values()), 2**ell)
            same(trace(mat), sum(v*character(w) for w, v in dist.items()))
            moment += F(dist[ident], 2**ell)**6
            tuples += 1
        totals.append(moment)
    c = F(6, 64)
    same(totals[:3], [c, c*(1+F(5,64)), c*(1+F(15,64)+F(20,64**2))])
    print(f"PASS  {tuples} ordered products, n=3 m=6 regular moments " +
          " ".join(map(str, totals)))


# Free products of involutions and noncrossing partitions.
def reduce_product(a, b):
    stack = list(a)
    for v in b:
        if stack and v == stack[-1]:
            stack.pop()
        else:
            stack.append(v)
    return tuple(stack)


def patterns(length, prefix=(), blocks=0):
    if len(prefix) == length:
        yield prefix
    else:
        for i in range(blocks + 1):
            yield from patterns(length, prefix+(i,), max(blocks, i+1))


def noncrossing(word):
    return not any(a == c and b == d and a != b
                   for a, b, c, d in combinations(word, 4))


def returns(word):
    dist = Counter({(): 1})
    for i in word:
        dist = update_counts(dist, (i,), reduce_product)
    return dist


def check_partitions():
    count = 0
    nc = 0
    for size in range(1, 9):
        by_blocks = Counter()
        for word in patterns(size):
            count += 1
            b = len(set(word))
            dist = returns(word)
            equality = dist[()] == 2**(size-b)
            same(dist[()] <= 2**(size-b), True)
            same(equality, noncrossing(word))
            if equality:
                by_blocks[b] += 1
                nc += 1
                one = 0
                for reduced, multiplicity in dist.items():
                    parity = sum(v % 2 for v in Counter(reduced).values())
                    same(not reduced, parity == 0)
                    conj = bool(reduced) and reduced == reduced[::-1]
                    same(conj, parity == 1)
                    if conj:
                        one += multiplicity
                same(one, b * dist[()])
        same(dict(by_blocks), {j: comb(size,j)*comb(size,j-1)//size
                               for j in range(1, size+1)})
    print(f"PASS  {count} partitions through length 8, {nc} noncrossing, parity tests")

    # Generate forced choices from the support, including composite involutions.
    def visit(dist, free, labels):
        steps = len(labels)
        same(dist[()] <= 2**(steps-free), True)
        maximal = dist[()] == 2**(steps-free)
        single = all(len(v) == 1 for v in labels)
        same(maximal, single and noncrossing(labels))
        visited, composite = 1, int(not single)
        if steps < 6:
            candidates = {reduce_product(x[::-1], y) for x in dist for y in dist}
            new = (free,)
            same(new in candidates, False)
            for w in candidates | {new}:
                if w and w == w[::-1]:
                    more = update_counts(dist, w, reduce_product)
                    v, q = visit(more, free+int(w == new), labels+(w,))
                    visited += v
                    composite += q
        return visited, composite
    v, q = visit(Counter({(): 1}), 0, ())
    same(q > 0, True)
    print(f"PASS  {v} support histories through depth 6, {q} with composite letters")


def dictionary(order):
    return frozenset(word for size in range(len(order)+1)
                     for word in combinations(order, size))


def reconstruct(words):
    letters = [v[0] for v in words if v and v == v[::-1]]
    same(len(words), 2**len(letters))
    for a, b in combinations(letters, 2):
        same(int((a,b) in words) + int((b,a) in words), 1)
    return tuple(sorted(letters, key=lambda b: sum((a,b) in words for a in letters)))


def check_two_sides():
    pairs = 0
    for j in range(1, 6):
        table = {o: dictionary(o) for o in permutations(range(j))}
        for order, words in table.items():
            same(reconstruct(words), order)
            rev = frozenset(w[::-1] for w in words)
            same(reconstruct(rev), order[::-1])
            for other, candidate in table.items():
                same(words == candidate, order == other)
                same(words == candidate and rev == candidate, j == 1)
                pairs += 1
    # Evaluate a covering sum and its overlap with the untrimmed sum explicitly.
    # Use two true swaps of S_3 with noncommuting product.
    e = (0, 1, 2)
    g = (1, 2, 0)
    identity = (e, e, 0)
    a, b = swap(e), swap(g)
    def covering(x, y):
        masks = (identity, x, y, wreath(x,y))
        return {v for v in product(masks, repeat=5) if len(set(v)) == 4}
    ab, ba = covering(a,b), covering(b,a)
    same(len(ab), sum((-1)**i*comb(4,i)*(4-i)**5 for i in range(5)))
    same(ab.isdisjoint(ba), True)
    rev = {tuple((inverse(y),inverse(x),1) if f else
                 (inverse(x),inverse(y),0) for x,y,f in v) for v in ab}
    same(rev, ba)
    for x, y in product(map(swap, permutations(e)), repeat=2):
        all_words = {identity, x, y, wreath(x,y)}
        overlap = sum(set(v) <= all_words for v in ab)
        same(overlap, len(ab) if (x,y) == (a,b) else 0)
    print(f"PASS  {pairs} ordered dictionary pairs, {len(ab)} covering translation strings")


# Exact polynomial arithmetic, constant term first.
def add(a, b):
    z = [F(0)]*max(len(a), len(b))
    for t in (a,b):
        for i, x in enumerate(t):
            z[i] += x
    return z


def scale(a, k):
    return [v*k for v in a]


def mul(a, b):
    z = [F(0)]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            z[i+j] += x*y
    return z


def moments(c, length):
    # Narayana numbers, cross-checked against the generating function.
    m = [F(1)]
    for k in range(1,length+1):
        m.append(sum(comb(k,j)*comb(k,j-1)*c**j for j in range(1,k+1))/k)
        same(m[k], (c-1)*m[k-1]+sum(m[i]*m[k-1-i] for i in range(k)))
    return m


def functional(m, a):
    same(len(a) <= len(m), True)
    return sum(x*y for x,y in zip(m,a))


def orthogonal(c, degree):
    h = [[F(1)], [-c,F(1)]]
    for _ in range(1,degree):
        h.append(add(mul([-1-c,1], h[-1]), scale(h[-2], -c)))
    return h


def band(h, lo, hi):
    total = [F(0)]
    for j in range(lo, hi):
        total = add(total, scale(h[j], (-1)**j))
    return total


def check_polynomials():
    count = 0
    for c in (F(1,16), F(1,8), F(4,9), F(7,8), F(15,16), F(1)):
        h = orthogonal(c,20)
        m = moments(c,40)
        for j in range(21):
            same(h[j][0], (-c)**j)
            for i in range(j+1):
                same(functional(m,mul(h[i],h[j])), c**j if i == j else 0)
                count += 1
        for k in range(1,7):
            a, b = band(h,0,k), band(h,2*k,3*k)
            same(functional(m,mul(a,a)), a[0])
            same(functional(m,mul(b,b)), b[0])
            same(b[0], c**(2*k)*a[0])
            same((1-c)**2*a[0]*b[0], (c**k*(1-c**k))**2)
            for j in range(k+1):
                same(functional(m,mul(mul(a,b),h[j])), 0)
    print(f"PASS  {count} Jacobi inner products, 36 separated-band tests")

    u = F(4,9)
    m = moments(u,8)
    q = mul([0,-F(3,5),1], [0,-F(3,5),1])
    delta = (1-u)*functional(m,mul([-1-u,1],q))
    norm2 = functional(m,mul(q,q))
    # Independent calculation with the two surviving Jacobi coefficients.
    q0 = functional(m,q)
    q1 = functional(m,mul([-u,1],q))/u
    same(u*q0 + (1-u)*u*q1 - q0, delta)
    same(delta, F(43648,98415))
    same(norm2, F(432227992384,26904200625))
    ratio = delta*delta/norm2
    same(ratio, F(24006400,1960711659))
    same(delta > 0 and ratio > F(11,100)**2, True)
    print(f"PASS  PPT excess {delta}, squared norm {norm2}, squared bound {ratio} > 121/10000")


def check_restrictions():
    cases = 0
    for n in range(4,101):
        N = factorial(n)
        m = (N-1).bit_length()+3
        lam = F(N, 2**m)
        same(F(1,16) < lam <= F(1,8), True)
        factor = F(n,n-1)
        # Compare powers to avoid taking roots, even for irrational targets.
        for exponent, target in [(1,F(4,9))]+[(j,F(1,2)) for j in (1,2,4,8,16)]:
            s = 0
            while (2**(s+1)*lam)**exponent <= target:
                s += 1
            c = 2**s * lam
            r = 0
            while (c*factor)**exponent <= target:
                r += 1
                c *= factor
            same(0 <= s <= 4 and 0 <= r < n-1 and s+r < m, True)
            same(c**exponent <= target < (c*factor)**exponent, True)
            same(c, N*F(1,2)**(m-s-r)*(factor/2)**r)
            cases += 1
    prefixes = 0
    for length in range(2,129):
        bits = (length-1).bit_length()
        for cut in range(1,bits):
            width = 2**cut
            rows, tail = divmod(length,width)
            for x in range(2**bits):
                i,j = divmod(x,width)
                same(int(x < length), int(i < rows)+int(i == rows)*int(j < tail))
            prefixes += 1
    print(f"PASS  {cases} rational tuning cases, {prefixes} split-register expansions")


def negative_controls():
    count = 0
    a = (1, 2, 0)
    e = (0, 1, 2)
    bad = (a, a, 1)
    count += reject("swap with inverse omitted",
                    lambda: same(wreath(bad,bad), (e,e,0)))
    count += reject("odd character evaluated without flip",
                    lambda: same(chi(e)**2, trace(representation(swap(e)))))
    count += reject("crossing assigned maximal return mass",
                    lambda: same(returns((0,1,0,1))[()], 4))
    dist = returns((0,1,2))
    odd = sum(v for word,v in dist.items() if len(word) % 2)
    conjugates = sum(v for word,v in dist.items() if word and word == word[::-1])
    count += reject("every odd subword counted as a conjugate",
                    lambda: same(odd, conjugates))
    count += reject("right transpose leaves the ordered dictionary unchanged",
                    lambda: same(dictionary((0,1,2)), dictionary((2,1,0))))
    c = F(4,9)
    h = orthogonal(c,9)
    m = moments(c,20)
    wrong_h2 = mul([-1-c,1],h[1])
    count += reject("Jacobi recurrence without the back step",
                    lambda: same(functional(m,wrong_h2), 0))
    overlap = mul(band(h,0,3),band(h,5,9))
    count += reject("second band starts one degree too early",
                    lambda: same(functional(m,mul(overlap,h[3])), 0))
    count += reject("PPT bound rounded up to 0.111",
                    lambda: same(F(24006400,1960711659) >= F(111,1000)**2, True))
    count += reject("floor used for register count at n=3",
                    lambda: same(F(6,2**(2+3)) <= F(1,8), True))
    same(count, 9)
    print(f"PASS  all {count} negative controls failed as required")


def main():
    print("PC-5147 | exact finite verification")
    check_full_support()
    check_group()
    check_partitions()
    check_two_sides()
    check_polynomials()
    check_restrictions()
    negative_controls()
    print("PASS  all finite checks completed")


if __name__ == "__main__":
    main()
