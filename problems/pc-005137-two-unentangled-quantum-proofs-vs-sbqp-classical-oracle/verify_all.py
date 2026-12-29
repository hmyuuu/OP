"""Exact finite checks for PC-5137. No files, network, random sampling or workers."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, factorial, prod


class FailedCheck(Exception):
    pass


def check(condition, reason):
    if not condition:
        raise FailedCheck(reason)


def negative(name, validator, *args):
    """Only an actual invariant violation counts as a rejected mutation."""
    try:
        validator(*args)
    except FailedCheck as failure:
        print(f"REJECT  {name} ({failure})")
        return
    raise FailedCheck("undetected negative control: " + name)


# Section 2. Independent small-rank dimension count by interlacing patterns.
@lru_cache(maxsize=None)
def patterns(lam):
    if len(lam) == 1:
        return 1
    ranges = [range(lo, hi + 1) for hi, lo in zip(lam, lam[1:])]
    return sum(patterns(row) for row in product(*ranges))


def gap(dim, level, n):
    check(dim * dim >= 2 ** min(level, n), "dimension below claimed bound")


def weyl():
    count = independent = 0
    for n in range(2, 8):
        for a in product(range(4), repeat=n-1):
            lam = tuple(sum(a[i:]) for i in range(n))
            level = sum(min(i, n-i) * v for i, v in enumerate(a, 1))
            check(level == min(sum(abs(z-t) for z in lam) for t in lam), "level")
            pairs = list(combinations(range(n), 2))
            delta = sum(lam[i]-lam[j] for i, j in pairs)
            check(delta == sum(i*(n-i)*v for i, v in enumerate(a, 1)), "weight sum")
            c = Q(n, max(n, lam[0]))
            check(2*c*delta >= n * min(level, n), "rescaled exponent")
            num = prod(j-i+lam[i]-lam[j] for i, j in pairs)
            den = prod(j-i for i, j in pairs)
            dim, rem = divmod(num, den)
            check(rem == 0, "nonintegral dimension")
            gap(dim, level, n)
            if n <= 5:
                check(dim == patterns(lam), "interlacing count")
                independent += 1
            count += 1
    print(f"PASS    {count} highest weights, {independent} interlacing counts")


def compose(p, q):
    return tuple(p[j] for j in q)


def parity(p):
    return (-1) ** sum(x > y for i, x in enumerate(p) for y in p[i+1:])


def inverse(p):
    return tuple(p.index(i) for i in range(len(p)))


# A finite noncommutative check of the triple-convolution calculation.
# S3 acts on the sum-zero plane via permutation matrices minus the mean.
G = tuple(permutations(range(3)))
I = range(3)


def rho(p):
    return tuple(tuple(Q(int(i == p[j])) - Q(1, 3) for j in I) for i in I)


def mm(a, b):
    return tuple(tuple(sum(a[i][k]*b[k][j] for k in I) for j in I) for i in I)


def tr(a):
    return sum(a[i][i] for i in I)


def spectrum(f):
    const = sum(f.values(), Q(0)) / 6
    sign = sum(parity(g)*f[g] for g in G) * Q(1, 6)
    mat = tuple(tuple(sum(f[g]*rho(inverse(g))[i][j] for g in G)/6
                      for j in I) for i in I)
    norm2 = 2 * sum(t*t for row in mat for t in row)
    check(const**2 + sign**2 + norm2 == Q(sum(t*t for t in f.values()), 6),
          "Plancherel normalization")
    return const, sign, mat, norm2


def triple(fs, wrong_order=False):
    a, b, c = fs
    specs = [spectrum(f) for f in fs]
    mats = [s[2] for s in specs]
    if not wrong_order:
        mats.reverse()
    mat = mm(mm(*mats[:2]), mats[2])
    means = []
    for g in G:
        mean = Q(sum(a[u]*b[v]*c[compose(inverse(compose(u, v)), g)]
                     for u in G for v in G), 36)
        small = prod(s[0] for s in specs) + parity(g)*prod(s[1] for s in specs)
        tail = 2 * tr(mm(mat, rho(g)))
        check(mean == small + tail, "convolution inversion")
        check(2 * tail**2 <= prod(s[3] for s in specs) <= 1, "Fourier tail")
        means.append(mean)
    return means


def test_triple(wrong_order=False):
    fs = [{g: 1-2*int(g == G[k]) for g in G} for k in (0, 1, 2)]
    triple(fs, wrong_order)


# Section 3. Exact two-query experiment. Walsh-Hadamard amplitudes
# are unnormalized integers. The final denominator is 8^3.
def sign_dot(x, y):
    return (-1) ** bin(x & y).count("1")


def hadamard(v):
    return [sum(t * sign_dot(i, j) for j, t in enumerate(v)) for i in range(len(v))]


def experiment(z):
    v = [1]*8
    for _ in range(2):
        v = hadamard([t * (1-2*((z >> j) & 1)) for j, t in enumerate(v)])
    check(sum(t*t for t in v) == 8**3, "circuit normalization")
    return Q(sum(v[j]**2 for j in (1, 3, 6)), 8**3)


def degree_check(coeff, degree):
    check(all(not x or bin(s).count("1") <= degree for s, x in enumerate(coeff)),
          "Walsh degree")


def walsh():
    probs = [experiment(z) for z in range(64)]
    coeff = [t / 64 for t in hadamard(probs)]
    check(hadamard(coeff) == probs, "Walsh inversion")
    degree_check(coeff, 4)
    check(sum(t*t for t in coeff) == sum(p*p for p in probs)/64 <= 1, "Parseval")
    check(sum(map(abs, coeff)) <= 7**2 <= 2**6, "Walsh l1")
    code = {g: v for g, v in zip(G, (0, 2, 1, 0, 3, 2))}
    # Two address values per factor, the same arbitrary encoding on each.
    predicted = [Q(0)]*6
    for s, t in enumerate(coeff):
        if not t:
            continue
        fs = [{g: sign_dot(s >> (2*i), code[g]) for g in G} for i in I]
        avgs = triple(fs)
        predicted = [x + t*y for x, y in zip(predicted, avgs)]
    direct = []
    for g in G:
        total = Q(0)
        for u in G:
            for v in G:
                w = compose(inverse(compose(u, v)), g)
                total += probs[code[u] + 4*code[v] + 16*code[w]]
        direct.append(total/36)
    check(direct == predicted and len(set(direct)) > 1, "Boolean block transfer")
    print("PASS    S3 triple convolution, Fourier tails and 64 oracle assignments")
    return coeff


# Section 4. A basis state is a bit set. Return a signed transition.
def op(state, i, create, unsigned=False):
    bit = 1 << i
    if bool(state & bit) == create:
        return 0, state
    sign = 1 if unsigned else (-1)**bin(state & (bit-1)).count("1")
    return sign, state ^ bit


def car(modes, unsigned=False):
    for state in range(1 << modes):
        occupied = 0
        for i in range(modes):
            si, mid_i = op(state, i, False, unsigned)
            occupied += si*si
            for j in range(modes):
                for create in (False, True):
                    sj, mid_j = op(state, j, create, unsigned)
                    b, end_b = op(mid_j, i, False, unsigned)
                    a, end_a = op(mid_i, j, create, unsigned)
                    expected = int(create and i == j)
                    check(si*a + sj*b == expected, "fermionic anticommutator")
                    if si*a and sj*b:
                        check(end_a == end_b, "CAR endpoints")
                    if expected:
                        check((end_a if si*a else end_b) == state, "CAR diagonal")
        check(occupied == bin(state).count("1"), "number operator")


def wedge():
    car(8)
    alpha = {(i, j): 2*i-j+1 for i, j in combinations(range(8), 2)}
    out = {}
    norm2 = 0
    for k, slots in enumerate(combinations(range(8), 6)):
        amp = (7*k+2) % 11 - 5
        norm2 += amp**2
        state = sum(1 << i for i in slots)
        for i, j in combinations(slots, 2):
            si, mid = op(state, i, False)
            sj, end = op(mid, j, False)
            rest = tuple(x for x in slots if x not in (i, j))
            check(end == sum(1 << x for x in rest), "pair complement")
            check(si*sj == parity((i, j)+rest), "shuffle sign")
            out[rest] = out.get(rest, 0) + amp * alpha[i, j] * si * sj
    sq = sum(x*x for x in out.values())
    check(0 < sq <= 3*norm2*sum(x*x for x in alpha.values()), "wedge contraction")
    check(Q(factorial(2)*factorial(4), factorial(6)) == Q(1, 15), "shuffle weight")
    check(Q(2*6, 4*comb(6, 2)) == Q(1, 5), "product overlap")
    print("PASS    256 exterior basis states, 420 pair shuffles and contraction")


def cycles(p):
    remaining = (1 << len(p)) - 1
    c = 0
    while remaining:
        c += 1
        i = (remaining & -remaining).bit_length()-1
        while remaining & (1 << i):
            remaining ^= 1 << i
            i = p[i]
    return c


def swap_slots(left, right, split=2):
    return tuple((i+6) % 12 if (left if i % 6 < split else right) else i
                 for i in range(12))


def sign_test(eta, perm, sign):
    check((-1)**cycles(compose(eta, perm)) == sign, "cycle parity at -1")


def trace_test(hist, left, right):
    # Compare coefficient enumeration to the alternative marginal trace.
    # The reductions of the alternating projector are scalar on the
    # occupied wedge basis: each subset has equally many completions.
    scale = factorial(6)**2
    check(sum(v * (-1)**i for i, v in enumerate(hist)) == scale, "YES trace")
    for d in range(6, 19):  # 13 nodes determine degree <= 12
        rank = comb(d, 6)
        value = Q(sum(v * d**i for i, v in enumerate(hist)), scale)
        if left and right:
            expected = rank
        elif left or right:
            expected = Q(rank**2, comb(d, 2 if left else 4))
        else:
            expected = rank**2
        check(value == expected, "independent partial trace")


def continuation():
    single = [(p, parity(p)) for p in permutations(range(6))]
    for d in (-1, 0, 1, 2, 3, 4, 5, 6, 7, 8):
        check(sum(s * d**cycles(p) for p, s in single) ==
              prod(d-i for i in range(6)), "one-copy trace")
    cases = list(product((False, True), repeat=2))
    etas = [swap_slots(*c) for c in cases]
    hists = [[0]*13 for _ in cases]
    # Cache the two halves of eta composed with each pair of permutations.
    for eta, hist in zip(etas, hists):
        lefts = [(tuple(eta[i] for i in p), s) for p, s in single]
        rights = [(tuple(eta[i+6] for i in p), s) for p, s in single]
        for a, sa in lefts:
            for b, sb in rights:
                c = cycles(a+b)
                check((-1)**c == sa*sb, "termwise parity")
                hist[c] += sa*sb
    for hist, case in zip(hists, cases):
        trace_test(hist, *case)
    print(f"PASS    {4*len(single)**2} two-copy terms, 4 traces at 13 positive nodes")
    return hists


# Sections 5 and 6. Work with exact probability losses throughout.
def target(copies, rank):
    check((-1)**(copies*rank) == 1, "target determinant")


def verifier_error(err):
    check(1-3*err >= Q(2, 3), "completeness")
    check(Q(1, 5)+3*err <= Q(1, 3), "soundness")


def tail(m, t, r, b):
    # Compare fourth powers of two by their exponents.
    check(4*(m+2)*t-b <= -4*(r+5), "insufficient Fourier accuracy")


def growth(d, j, eps_ratio):
    retention = 1-Q(2*d*d, j)
    fraction = retention*(1-eps_ratio)-eps_ratio
    check(fraction >= Q(3, 4), "one-block retention")
    return fraction


def scales():
    for rank in [1] + [comb(d, 6) for d in range(6, 20)]:
        target(2, rank)
    verifier_error(Q(1, 64))
    check(Q(1, 5)+Q(3, 64) == Q(79, 320), "explicit NO margin")
    check(growth(1, 16, Q(1, 32)) == Q(209, 256), "endpoint constant")
    for r in range(1, 129):
        check(Q(3, 2)**(2*r) * Q(1, 2**r) == Q(9, 8)**r > 1, "growth")
    # Illustrative parameters, independent of any synthesis implementation.
    count = 0
    for n in (128, 256, 512):
        h = 2**n
        for m, t, r in product((n, n*n), (0, n, n*n), (1, n, n**3)):
            b = 4*((m+2)*t+r+5)
            j, d = (h+1)//7, 6*b
            check(b <= 4*h**6 and h >= 2*r+1 and j >= 16*d*d, "size conditions")
            check(7*j-1 <= h < 7*(j+1)-1, "last node")
            tail(m, t, r, b)
            growth(d, j, Q(1, 32))
            count += 1
    print(f"PASS    flag margins, {count} size tuples, 128 threshold exponents")


def main():
    print("PC-5137 | exact finite verification")
    weyl()
    test_triple()
    coeff = walsh()
    wedge()
    hists = continuation()
    scales()
    print("Negative controls (each must fail its indicated check)")
    negative("charge a dual as seven ordinary slots", gap, 8, 7, 8)
    negative("reverse Fourier matrix order", test_triple, True)
    negative("truncate two-query degree to three", degree_check, coeff, 3)
    negative("omit exterior signs", car, 3, True)
    negative("use an odd 1|5 split", sign_test, swap_slots(True, False, 1),
             tuple(range(12)), 1)
    negative("lose alternating signs", trace_test, list(map(abs, hists[0])),
             False, False)
    negative("omit spare qubit at rank one", target, 1, 1)
    negative("allow excess synthesis error", verifier_error, Q(1, 16))
    negative("shorten Fourier cutoff by one", tail, 2, 3, 7, 4*(4*3+7+5)-1)
    negative("undersample the Markov interval", growth, 1, 8, Q(1, 32))
    print("PASS    all finite checks and 10 negative controls")


if __name__ == "__main__":
    main()
