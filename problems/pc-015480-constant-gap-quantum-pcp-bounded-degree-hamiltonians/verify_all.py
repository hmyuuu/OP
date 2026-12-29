#!/usr/bin/env python3
"""Exact, deterministic checks for PC-15480. Standard library only, no files or network."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, prod


class Violation(Exception):
    pass


def require(condition, message):
    if not condition:
        raise Violation(message)


def negative(label, test, target):
    try:
        test()
    except Violation as exc:
        if str(exc) != target:
            raise
        print(f"REJECT {label} | {target}")
        return
    raise Violation("negative control unexpectedly passed: " + label)


def ceil(x):
    return -(-x.numerator // x.denominator)


def constants(k, eta):
    w = ceil(k * (3*k+5) / eta)
    xi = eta / 2**(k+1)
    c = ceil(8*(3*k+6) / xi**2)
    cap = ceil(64*k*c*4**w / eta)
    return w, xi, c, cap


# Gaussian integers represent complex entries. All IC matrices are stored with
# denominators cleared, in row-major order. No machine complex/float arithmetic.
def mul(a, b):
    x, y = a
    u, v = b
    return x*u-y*v, x*v+y*u


def add(*args):
    return tuple(map(sum, zip(*args)))


def scale(s, a):
    return tuple(mul(s, v) for v in a)


def matrix_sum(*args):
    return tuple(add(*entries) for entries in zip(*args))


def tr_product(a, b):
    return add(*(mul(a[i], b[j]) for i, j in enumerate((0, 2, 1, 3))))


def check_dual(gain=3):
    z, o, n = (0, 0), (1, 0), (-1, 0)
    unit = (o, z, z, o)
    paulis = ((z, o, o, z), (z, (0, -1), (0, 1), z), (o, z, z, n))
    fs, gs = [], []
    for p, s in product(paulis, (-1, 1)):
        fs.append(matrix_sum(unit, scale((s, 0), p)))
        gs.append(matrix_sum(unit, scale((gain*s, 0), p)))
    require(matrix_sum(*fs) == scale((6, 0), unit), "POVM normalization")
    for i in range(4):
        a = tuple(o if j == i else z for j in range(4))
        reconstructed = matrix_sum(*(scale(tr_product(f, a), g) for f, g in zip(fs, gs)))
        require(reconstructed == scale((12, 0), a), "IC reconstruction")
    for g in gs:
        det = add(mul(g[0], g[3]), mul(n, mul(g[1], g[2])))
        require(add(g[0], g[3]) == (2, 0) and det == (-8, 0), "dual spectrum")
    for i, p in enumerate((unit,) + paulis):
        for j, q in enumerate((unit,) + paulis):
            require(tr_product(p, q) == (2*int(i == j), 0), "Pauli orthogonality")


def log_two_interval(terms=16):
    # 2 atanh(1/3), remainder bounded by a geometric progression.
    x = Q(1, 3)
    lo = 2*sum(x**(2*j+1)/(2*j+1) for j in range(terms))
    return lo, lo + 2*x**(2*terms+1)/((2*terms+1)*(1-x*x))


def condition_star(steps=None):
    # Classical mixture of all zeros and all ones on a star. Each random Pauli
    # observation either reveals the bit (Z) or has an independent fair outcome.
    # Grouping the four uninformative symbols gives an erasure with prob. 2/3.
    lo, hi = log_two_interval()
    require(0 < lo < hi < 1 and sum(Q(2**i, factorial(i)) for i in range(5)) > 6,
            "entropy constants")
    L = 4**8
    threshold = Q(4, L)  # k=2, each leaf has degree 1
    erased = Q(2, 3)
    if steps is None:
        steps = 0
        while erased**steps * lo / 9 > threshold:
            steps += 1
    require(erased**steps * hi / 9 <= threshold, "conditional stopping rule")
    require(steps == 0 or erased**(steps-1) * lo / 9 > threshold, "greedy choice")
    info_units = sum(erased**i/9 for i in range(steps))
    require(info_units == (1-erased**steps)/3, "information chain rule")
    require(steps*threshold < info_units*lo <= info_units*hi < 2, "measurement budget")
    # Conditional product on any untouched pair. Given no Z, the two fair
    # bits become independent. A revealed Z preserves the original correlation.
    joint = [Q(1, 2), Q(0), Q(0), Q(1, 2)]
    after = [(1-erased**steps)*p + erased**steps/4 for p in joint]
    dist = sum(abs(x-y) for x, y in zip(after, joint))/2
    require(dist == erased**steps/2 and dist**2 <= Q(4*3**4*2, L), "untouched distance")
    return steps, dist


# A list of (ordered support, multiplicity) permits exact tests with very
# large degrees. shift_cost also works when all multiplicities equal one.
def degrees(weighted):
    out = Counter()
    for edge, weight in weighted:
        require(weight > 0 and len(set(edge)) == len(edge), "invalid support")
        for v in edge:
            out[v] += weight
    return out


def grid(d, width, shift):
    bins = {v: (dv.bit_length()-1)//2 for v, dv in d.items()}
    band = {v: shift + width*((b-shift)//width) for v, b in bins.items()}
    reps = {q: 4**max(0, q) for q in set(band.values())}
    return bins, band, reps


def shift_cost(weighted, d, k, width, shift, use_occupied=False):
    bins, band, reps = grid(d, width, shift)
    high = Q(0)
    low = Q(0)
    for v in d:
        q = band[v]
        require(4**bins[v] <= d[v] < 4**(bins[v]+1), "degree bin")
        require(reps[q] <= d[v] < reps[q]*4**width, "replica load")
    for q in sorted(reps):
        members = [v for v in d if band[v] == q]
        cut = min(bins[v] for v in members) if use_occupied else q
        if cut < 1:
            continue
        high += 4**cut * len(members)
        for edge, weight in weighted:
            if not any(band[v] == q for v in edge):
                continue
            lower = [v for v in edge if band[v] < q]
            if not lower:
                continue
            v = max(lower, key=d.get)
            penalty = min(Q(1), Q(2**(3*k+2), 2**(cut-bins[v])))
            require(penalty == 1 or penalty**2 >= Q(4*9**k*k*d[v], 4**cut),
                    "dyadic charge")
            low += weight*penalty
    return high, low


def audit_grid(weighted, k, width, use_occupied=False):
    d = degrees(weighted)
    m = sum(w for _, w in weighted)
    inc = sum(d.values())
    require(inc <= k*m, "incidence budget")
    costs = [shift_cost(weighted, d, k, width, s, use_occupied) for s in range(width)]
    require(3*sum(a for a, _ in costs) <= 4*inc, "first-charge summation")
    require(sum(b for _, b in costs) <= (3*k+3)*inc, "crossing summation")
    s = min(range(width), key=lambda i: sum(costs[i]))
    require(width*sum(costs[s]) <= k*(3*k+5)*m, "shift averaging")
    return s, sum(costs[s])/m


def grid_tests():
    count = 0
    for width in (1, 2, 3, 5, 9, 14):
        for powers in product((0, 1, 3, 7, 15), repeat=3):
            w = [((0, 1, 2), 1), ((0, 1), 2), ((2, 0), 1), ((), 1)]
            w.extend(((v,), 4**b) for v, b in enumerate(powers))
            audit_grid(w, 3, width)
            count += 1
    # A compressed instance with a term spanning three occupied bands even
    # at the theorem's full width. No expansion of multiplicities is needed.
    eta = Q(1, 4)
    width = constants(3, eta)[0]
    weighted = [((0, 1, 2), 1), ((2, 1), 2), ((1,), 4**width), ((2,), 4**(2*width))]
    s, score = audit_grid(weighted, 3, width)
    _, band, _ = grid(degrees(weighted), width, s)
    require(len(set(band.values())) == 3 and score <= eta, "full-width grid")
    return count, width, s


def realized(edge, band, selection):
    return tuple((v, selection[band[v]]) for v in edge)


def local_options(edge, band, reps):
    groups = sorted({band[v] for v in edge})
    for labels in product(*(range(reps[q]) for q in groups)):
        yield realized(edge, band, dict(zip(groups, labels)))


def repair(raw, cap, enabled=True):
    load = Counter(v for support in raw for v in support)
    bad = {i for i, support in enumerate(raw) if any(load[v] > cap for v in support)}
    out = [tuple((v, -1-i) for v, r in support) if i in bad and enabled else support
           for i, support in enumerate(raw)]
    counts = Counter(v for support in out for v in support)
    require(max(counts.values(), default=0) <= cap, "final maximum degree")
    return out, bad


def check_branch(out, original, bad):
    for i, (edge, support) in enumerate(zip(original, out)):
        require(tuple(v for v, _ in support) == edge, "ordered support")
        if i in bad:
            require(all(r == -1-i for v, r in support), "private occurrence")
        else:
            # A Bell state on vertices 0,1 of each high replica and independent
            # lower qubits. If two high sites are taken from distinct replicas
            # their Bell fidelity is 1/4 instead of 1.
            high = {r for v, r in support if v in (0, 1)}
            require(len(high) <= 1, "within-band Bell fidelity")


def tape_tests():
    edges = [(0, 1, 2), (1, 0, 3), (0, 1), (0,), (1,)]
    d = degrees([(e, 1) for e in edges])
    _, band, reps = grid(d, 1, 0)
    options = [list(local_options(e, band, reps)) for e in edges]
    tally = [Counter() for _ in edges]
    total, touched, partial = 0, 0, 0
    for tape in product(*options):
        total += 1
        out, bad = repair(tape, 2)
        check_branch(out, edges, bad)
        touched += len(bad)
        load = Counter(v for support in tape for v in support)
        partial += any(i in bad and any(load[v] <= 2 for v in tape[i]) for i in range(len(edges)))
        for j, support in enumerate(tape):
            tally[j][support] += 1
    require(total == 4**5 and partial > 0, "tape coverage")
    for j, hist in enumerate(tally):
        require(set(hist) == set(options[j]) and set(hist.values()) == {total//len(options[j])},
                "stratified uniform law")
    # Condition on a high endpoint. The expected other load is 3/4.
    # For one high endpoint the mark probability is Pr[Bin(3,1/4)>=2].
    # For two, if exactly one shared other hit occurs, at least one of
    # two independent singleton occurrences must also hit.
    singleton = Q(3*3+1, 4**3)
    pair = Q(1, 16) + Q(6, 16)*(1-Q(3, 4)**2)
    frac = Q(touched, total*len(edges))
    require(frac == (2*singleton + 3*pair)/5, "exact repair probability")
    require(frac <= 2*Q(3, 4)/2, "conditional repair bound")
    return total, frac


def marginal(state, sites, keep):
    # Sparse matrix in the computational basis. The order of 'keep' matters.
    positions = [sites.index(v) for v in keep]
    discarded = [i for i in range(len(sites)) if i not in positions]
    out = defaultdict(Q)
    for (x, y), value in state.items():
        if all(x[i] == y[i] for i in discarded):
            key = tuple(x[i] for i in positions), tuple(y[i] for i in positions)
            out[key] += value
    return {key: v for key, v in out.items() if v}


def mean_matrices(mats):
    out = defaultdict(Q)
    for matrix in mats:
        for key, value in matrix.items():
            out[key] += value / len(mats)
    return {key: v for key, v in out.items() if v}


def decoder_test(correlate=False):
    # Three different scales. Two sites share an index in the middle scale.
    # The sparse input is coherent and entangled across replica registers.
    logical = (0, 1, 2, 3)
    band = {0: 1, 1: 1, 2: 2, 3: 0}
    reps = {0: 1, 1: 4, 2: 16}
    sites = tuple((v, r) for v in logical for r in range(reps[band[v]]))
    ones = [(), ((0, 0),), ((1, 2), (2, 5)), ((0, 0), (2, 0)), ((3, 0),),
            ((0, 2), (1, 2), (3, 0)), sites]
    vec = {tuple(int(u in mask) for u in sites): a
           for mask, a in zip(ones, [1, -2, 3, 4, 2, -3, 1])}
    norm = sum(a*a for a in vec.values())
    omega = {(x, y): Q(a*b, norm) for x, a in vec.items() for y, b in vec.items()}
    joint = list(local_options(logical, band, reps))
    require(len(joint) == 64, "decoder selections")
    decoded = mean_matrices([marginal(omega, sites, group) for group in joint])
    require(sum(v for (x, y), v in decoded.items() if x == y) == 1 and
            any(x != y and v for (x, y), v in decoded.items()), "decoded coherences")
    for edge in [(0, 2), (2, 0, 1), (3, 1, 0), (3,), (), logical]:
        choices = list(local_options(edge, band, reps))
        if correlate and 0 in edge and 2 in edge:
            choices = [s for s in choices if dict(s)[0] == dict(s)[2] % 4]
        local = mean_matrices([marginal(omega, sites, group) for group in choices])
        require(marginal(decoded, logical, edge) == local, "common decoder marginal")
    return len(sites), len(joint)


def word_tests():
    # Count words without a singleton independently by placing each symbol's
    # positions. Compare against the first-occurrence estimate of (6).
    cases = 0
    for m in range(1, 15):
        dp = [1] + [0]*(2*m)
        for _ in range(m):
            dp = [sum(comb(n, i)*dp[n-i] for i in range(n+1) if i != 1)
                  for n in range(2*m+1)]
        for p in range(1, m+1):
            first = sum(comb(2*p, ell) * m**ell * ell**(2*p-ell) for ell in range(1, p+1))
            require(dp[2*p] <= first <= 4**p*(m*p)**p, "moment word count")
            cases += 1
    # Two independently signed Hermitian unitaries X,Z anticommute.
    # Expected normalized trace of the 2p-th power is 2^p. Cancellation
    # is checked in the word expansion with the sign of each inversion.
    for p in range(1, 7):
        trace = 0
        for word in product((0, 1), repeat=2*p):
            if sum(word) % 2 == 0:
                inversions = sum(sum(word[:i]) for i, x in enumerate(word) if x == 0)
                trace += (-1)**inversions
        require(trace == 2**p, "noncommuting moments")
    return cases


def singleton_test(shared=False):
    # The two-letter singleton word of signed copies of the same Pauli.
    draws = [(s, s) for s in (-1, 1)] if shared else list(product((-1, 1), repeat=2))
    require(sum(x*y for x, y in draws) == 0, "singleton cancellation")


def psd_rank(a):
    # Exact symmetric elimination. A zero diagonal in a PSD matrix forces
    # all other entries in its row to vanish.
    b = [list(map(Q, row)) for row in a]
    n = len(b)
    require(all(b[i][j] == b[j][i] for i in range(n) for j in range(i)), "symmetry")
    rank = 0
    for i in range(n):
        pivot = b[i][i]
        if pivot == 0:
            if any(b[i][j] for j in range(i+1, n)):
                return None
            continue
        if pivot < 0:
            return None
        rank += 1
        for j in range(i+1, n):
            if b[j][i]:
                ratio = b[j][i] / pivot
                for l in range(i+1, n):
                    b[j][l] -= ratio*b[i][l]
    return rank


def bell_star(r, slack=1):
    # (r+slack)I - 2 sum_a Phi_(0,a). Basis indexed by bit strings.
    n = 2**(r+1)
    matrix = [[0]*n for _ in range(n)]
    for x in range(n):
        matrix[x][x] = r+slack
        for j in range(1, r+1):
            if (x & 1) == ((x >> j) & 1):
                matrix[x][x] -= 1
                matrix[x][x ^ 1 ^ (1 << j)] -= 1
    rank = psd_rank(matrix)
    require(rank is not None, "Bell star PSD")
    require(rank < n, "Bell star tightness")
    return rank


def obstruction():
    shifts = 0
    for width in range(1, 15):
        m = sum(4**(width-1-i)*4**(i+1) for i in range(width))
        require(m == width*4**width, "pair count")
        for s in range(width):
            gain, split = Q(0), 0
            for i in range(width):
                d = {0: 4**i, 1: 4**(i+1)}
                _, band, reps = grid(d, width, s)
                if band[0] == band[1]:
                    continue
                split += 1
                r = reps[band[1]]
                require(r == 4**(i+1), "split replica count")
                cost = 4**i * (1-Q(r+1, 2*r))
                trial = 3*4**i * Q(1, 2)*Q(1, 12)
                gain += 4**(width-1-i) * (cost-trial)
            require(split == 1 and gain/m >= Q(1, 16*width), "grid obstruction")
            shifts += 1
    return shifts


def parameter_check(k, eta, shrink=1):
    w, xi, c, cap = constants(k, eta)
    c //= shrink
    require(w*eta >= k*(3*k+5) and 16*9**k*k <= 4**(3*k+2), "grid constants")
    require(2**k*xi == eta/2, "Pauli conversion")
    require(Q(k*c*4**w, cap) <= eta/64, "repair constants")
    for m in (1, 3, 17, 113):
        p = (3*k+6)*m
        require(p <= c*m and 8*p <= c*m*xi**2, "matrix tail base")
        require((2*k+1)*m+k*m-p == -5*m, "union exponent")
        short = ceil(32*(k+5)/eta**2)
        require(8*(k+5)*m <= short*m*(eta/2)**2, "fixed-effect variant")
    require(eta + eta <= (4*eta)/2, "threshold slack")


def composition_test():
    prob = Q(1, 4)
    t = 401
    tail = sum(comb(t, i)*prob**i*(1-prob)**(t-i) for i in range((t+1)//2, t+1))
    require(tail <= Q(4, t) <= Q(1, 100), "majority bound")
    frac = Q(3, 5)
    require(1-frac+frac/100 <= Q(41, 100) < Q(59, 100) <= frac*Q(99, 100),
            "composition thresholds")
    fail = 1/(4*300*(Q(2, 3)-frac)**2)
    require(fail == Q(3, 16) and fail + Q(1, 16) == Q(1, 4), "composition risk")


def parity_data(k, r):
    t = Q(1, 2*k)
    signs = list(product((-1, 1), repeat=r))
    values = [1/(1+t*sum(s)) for s in signs]
    b = sum(values)/2
    ell = sum(prod(s)*v for s, v in zip(signs, values))/2
    require(ell*(-1)**r > 0, "nonzero parity coefficient")
    return t, signs, b, ell


def parity_tests(flip=False):
    count = 0
    for k in range(1, 7):
        for r in range(1, k+1):
            t, signs, b, ell = parity_data(k, r)
            u = Q(1, 7)
            for z in signs:
                sums = {-1: Q(0), 1: Q(0)}
                for s in signs:
                    a = 1+t*sum(x*y for x, y in zip(s, z))
                    require(Q(1, 2) <= a <= Q(3, 2), "controlled denominator")
                    sums[prod(s)] += 1/a
                for parity in (-1, 1):
                    sigma = -parity if flip else parity
                    require(sums[parity] == b + sigma*ell*prod(z), "parity sum")
                    count += 1
            for n in range(-r, r+1, 2):
                a = 1+t*n
                require((u*u/a)*(a+u*u/a) >= u*u, "positive Schur block")
                trial = (a*(u/a)**2 - 2*u*u/a)/(1+(u/a)**2)
                require(-u*u/a <= trial <= -u*u/a+8*u**4, "insertion energy")
    return count


def mediator_test():
    # h1=I/2+3 XXX/8, h2=I/2+ZII/2. The two Pauli strings anticommute.
    # Restrict X on sites 1 and 2 to +1. Other sectors merely permute the
    # four sign triples and, for odd flips, conjugate by Z on site 0.
    k, degree, delta = 3, 2, Q(1, 8)
    e = Q(3, 16)
    require((1-2*e)**2 == Q(3, 8)**2 + Q(1, 2)**2, "source eigenvalue")
    B = (4**k-1)*2**(k-1)
    V = max([Q(1)] + [1/abs(parity_data(k, r)[3]) for r in range(1, k+1)])
    J = k*degree*B
    u = min(Q(1, 2), delta/(B*V*(8+32*J)))
    blocks = []
    beta = Q(1)
    for r, c in [(3, Q(3, 8)), (1, Q(1, 2))]:
        t, signs, b, ell = parity_data(k, r)
        weight = abs(c/ell)
        beta += weight*b
        for s in signs:
            if prod(s)*c*ell < 0:
                blocks.append((weight, s))
    require(len(blocks) == 5, "mediator count")
    n = 2**(len(blocks)+1)
    h = [[Q(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for g, (weight, s) in enumerate(blocks, start=1):
            h[i][i ^ (1 << g)] += weight*u
            if not (i >> g) & 1:
                continue
            if len(s) == 3:
                h[i][i] += weight*(1+t*sum(s[1:]))
                h[i][i ^ 1] += weight*t*s[0]
            else:
                h[i][i] += weight*(1+t*s[0]*(-1)**(i & 1))
    lo, hi = (u**2*(2*x-beta) for x in (e, e+delta))
    def shifted_rank(bound):
        return psd_rank([[a - bound*int(i == j) for j, a in enumerate(row)]
                        for i, row in enumerate(h)])
    require(shifted_rank(lo) is not None and shifted_rank(hi) is None,
            "noncommuting mediator bracket")
    lam = u**2/(4*V*B*(k+1))
    gamma = Q(1, 2)-lam*beta/2
    require(lam > 0 and all(Q(1, 2)+bound/(4*V*2*B*(k+1)) == gamma+lam*x
                           for bound, x in ((lo, e), (hi, e+delta))), "affine normalization")
    return n


def main():
    print("PC-15480 | exact finite checks | partial result")
    check_dual()
    steps, distance = condition_star()
    print("PASS Pauli POVM and dual on four matrix units including imaginary entries")
    print(f"PASS conditional star | observations {steps} | untouched distance {distance}")
    trials, width, shift = grid_tests()
    print(f"PASS {trials} degree grids | compressed three-band width {width} shift {shift}")
    tapes, frac = tape_tests()
    print(f"PASS {tapes} toy tapes | exact mean fraction rerouted {frac}")
    qubits, choices = decoder_test()
    print(f"PASS coherent decoder | {qubits} qubits | {choices} joint selections")
    cases = word_tests()
    singleton_test()
    print(f"PASS {cases} word counts | anticommuting moments through order 12")
    ranks = [bell_star(r) for r in range(1, 6)]
    print(f"PASS Bell star PSD and tightness | ranks {ranks} | {obstruction()} shifts")
    params = list(product(range(1, 13), (Q(1), Q(1, 2), Q(2, 7), Q(1, 4), Q(1, 20))))
    for k, eta in params:
        parameter_check(k, eta)
    composition_test()
    print(f"PASS {len(params)} parameter sets | both sample counts | composition risk 1/4")
    print(f"PASS {parity_tests()} parity identities | noncommuting mediator sector dimension {mediator_test()}")
    controls = (
        ("wrong dual coefficient", lambda: check_dual(2), "IC reconstruction"),
        ("stop one observation early", lambda: condition_star(steps-1), "conditional stopping rule"),
        ("use occupied minimum as cut", lambda: audit_grid([((0,), 4**10)], 1, 10, True),
         "first-charge summation"),
        ("separate Bell endpoints", lambda: check_branch([((0, 0), (1, 1))], [(0, 1)], set()),
         "within-band Bell fidelity"),
        ("correlate different bands", lambda: decoder_test(True), "common decoder marginal"),
        ("skip rerouting", lambda: repair([((0, 0),)]*3, 2, False), "final maximum degree"),
        ("reuse one random sign", lambda: singleton_test(True), "singleton cancellation"),
        ("halve sample count", lambda: parameter_check(2, Q(1, 4), 2), "matrix tail base"),
        ("remove Bell overlap correction", lambda: bell_star(4, 0), "Bell star PSD"),
        ("reverse parity sign", lambda: parity_tests(True), "parity sum"),
    )
    for name, test, expected in controls:
        negative(name, test, expected)
    print(f"PASS all checks | {len(controls)} negative controls rejected as expected")


if __name__ == "__main__":
    main()
