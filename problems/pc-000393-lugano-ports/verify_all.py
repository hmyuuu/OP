#!/usr/bin/env python3
"""Exact finite checks for the PC-393 note. No third-party packages or input files."""
import sys
import os
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[key] = "1"
if not __debug__:
    raise SystemExit("Use ordinary Python 3 without -O or -OO.")

from fractions import Fraction as F
from itertools import product, permutations, combinations
from collections import Counter
from functools import lru_cache


def check(ok, message):
    if not ok:
        raise ValueError(message)


def negative(name, test):
    try:
        test()
    except ValueError as e:
        print("NEGATIVE CONTROL rejected", name, "-", e)
    else:
        raise RuntimeError("negative control unexpectedly passed: " + name)


B = (0, 1)
X = tuple(product(B, repeat=3))
ABC = range(3)
Z = (0, 0, 0)
E = tuple(tuple(int(j == k) for j in ABC) for k in ABC)
EA, EB, EC = E
FUN = tuple(product(B, repeat=2))
X0 = (B, B, B)
ORDERS = tuple(permutations(ABC))


def w(o):
    a, b, c = o
    return ((1-b)*c, (1-c)*a, (1-a)*b)


def xor(x, y):
    return tuple(a ^ b for a, b in zip(x, y))


def exclusivity(f):
    for o, t in combinations(X, 2):
        check(any(o[k] != t[k] and f(o)[k] == f(t)[k] for k in ABC),
              "no separating slot for %s and %s" % (o, t))


def static(t):
    return lambda o: t


def table(f, g):
    return tuple(g[j][f[j]] for j in ABC)


def check_process():
    for fn in (w,) + tuple(static(t) for t in X):
        exclusivity(fn)
        image = {(xor(p, fn(o)), o) for p, o in product(X, repeat=2)}
        check(len(image) == 64, "dilation is not bijective")
    for g in product(FUN, repeat=3):
        fix = [i for i in X if w(table(i, g)) == i]
        check(fix == [w(table(Z, g))], "fixed point reduction")
    print("PASS 9 permutation dilations, 28 separating pairs each, 64 local function triples")
    negative("cyclic wire map", lambda: exclusivity(lambda o: (o[2], o[0], o[1])))


def route(k, o):
    """Zero first guess. Return order and all three delivered bits."""
    j = (k + 1 + o[k]) % 3
    last = 3-k-j
    i = [0, 0, 0]
    i[last] = w(o)[last]
    return (k, j, last), tuple(i)


def twins(o):
    a, b, c = o
    bfirst = ((1, 0, 2), (a, 0, 1-a)) if b else ((1, 2, 0), (a | c, 0, 0))
    cfirst = ((2, 1, 0), (1-a*b, 0, 0)) if c else ((2, 0, 1), (1-a, a, 0))
    return bfirst, cfirst


def tree(rows, wire):
    seen = {}
    for o, (order, out) in rows.items():
        check(order in ORDERS and out in X, "bad tree row")
        prefix = ()
        for k in order:
            check(seen.setdefault(("who", prefix), k) == k, "anticipatory order")
            key = ("bit", prefix, k, None if wire else o[k])
            check(seen.setdefault(key, out[k]) == out[k], "anticipatory bit")
            prefix += ((k, o[k]),)


def wire_tables():
    """Enumerate deterministic schedules, with no access to the current outgoing bit."""
    actions = tuple(product(B, B, FUN))
    for first, first_bit, low, high in product(ABC, B, actions, actions):
        d = {}
        for o in X:
            side, bit, last_fn = (low, high)[o[first]]
            j = (first+1+side) % 3
            l = 3-first-j
            row = [0, 0, 0]
            row[first], row[j], row[l] = first_bit, bit, last_fn[o[j]]
            d[o] = tuple(row)
        yield d


def schedules():
    for k in ABC:
        tree({o: route(k, o) for o in X}, True)
    for j in B:
        tree({o: twins(o)[j] for o in X}, False)
    for o in X:
        check(Counter(route(k, o)[1] for k in ABC) == Counter([w(o), w(o), Z]),
              "wire decomposition")
        check(Counter(t[1] for t in twins(o)) == Counter([w(o), EA]), "twin decomposition")
    negative("using a behavior tree as a port circuit",
             lambda: tree({o: twins(o)[0] for o in X}, True))
    n = 0
    for d in wire_tables():
        n += 1
        check(int(d[Z] == Z) <= sum(d[e] == Z for e in E), "zero event bound")
    check(n == 1536, "schedule count")
    print("PASS 1536 wire schedules, three zero-guess routes and two adaptive behavior trees")


def retention():
    gamma = F(2, 3)
    for p in (F(1, 3), gamma, F(4, 5), F(1)):
        keep_correct = min(F(1), p/gamma)
        keep_failed = max(F(0), (p-gamma)/(1-gamma))
        errors = []
        for o in X:
            rows = [route(k, o)[1] for k in ABC]
            kept = {i: F(rows.count(i), 3)*keep_failed for i in X}
            kept[w(o)] += gamma*(keep_correct-keep_failed)
            check(sum(kept.values()) == p and min(kept.values()) >= 0, "retention")
            errors.append(1-kept[w(o)]/p)
        check(max(errors) == max(0, 1-gamma/p), "conditional error")
    print("PASS read-and-prepare error curve at 1/3, 2/3, 4/5 and 1 retention")


def causal_max(settings, outcomes, score):
    """Exact backward induction on deterministic adaptive orders for a sum of scores."""
    @lru_cache(None)
    def best(s, r):
        rem = [k for k in ABC if s[k] is None]
        if not rem:
            return score(s, r)
        def extend(v, k, a):
            return v[:k] + (a,) + v[k+1:]
        return max(sum(max(best(extend(s, k, a), extend(r, k, b))
                           for b in outcomes[k]) for a in settings[k]) for k in rem)
    return best((None,)*3, (None,)*3)


def minus_i1(s, i):
    return int(s == Z and i == Z) - int(s in E and i in (Z, s))


def six(s, i):
    return int(0 < sum(s) < 3 and i == w(s))


def noise_checks():
    check(causal_max(X0, X0, minus_i1) == 0, "causal maximum for -I1")
    check(causal_max(X0, X0, six) == 4, "six-setting game")
    for k, fn in enumerate((w,) + tuple(static(t) for t in X)):
        val = sum(minus_i1(s, fn(s)) for s in X)
        gap = int(fn(Z) == Z) - sum(fn(e) == Z for e in E)
        t = None if k == 0 else X[k-1]
        check(gap == (1 if k == 0 else -2*int(t == Z)), "wire functional")
        check(val == gap-int(t in E), "behavior functional")
    vwire, vbeh = F(2, 8+2), F(2+3, 8+2+3)
    check(vwire == F(1, 5) and vbeh == F(5, 13), "white thresholds")
    print("PASS adaptive maxima -I1 = 0, six-setting wins = 4/6, 9 noise generators")
    print("PASS uniform-noise thresholds: ports", vwire, "unassisted behaviors", vbeh)


def own_input_invariance(r):
    for k in ABC:
        for o in X:
            other = xor(o, E[k])
            check(sum(r[o, i] - r[other, i] for i in X if i[k] == 0) == 0,
                  "input marginal depends on own emitted bit")


def heralding():
    # Verify the lower bound D(R) >= -2 by a linear identity on 64 basis cells.
    # The slack is nonnegative after the three marginal differences vanish.
    for x, t in product(X, repeat=2):
        def cell(o, i):
            return int((o, i) == (x, t))
        lhs = 2*sum(cell(Z, i) for i in X)+cell(Z, Z)-sum(cell(e, Z) for e in E)
        slack = sum(max(0, sum(i)-1)*cell(Z, i) for i in X)
        for k, e in enumerate(E):
            slack += sum(cell(e, i) for i in X if i != Z and i[k] == 0)
            slack += sum(cell(Z, i)-cell(e, i) for i in X if i[k] == 0)
        check(lhs == slack, "failure dual identity")
    # These rays generate the two cones cut out by v >= 2 n_0 and v <= 2 n_0.
    gen = [(1, {}), (2, {Z: 1})] + [(0, {t: 1}) for t in X]
    for v, n in gen + [(8, dict.fromkeys(X, 1)), (1, {EA: 1}), (1, {Z: 2})]:
        mass = v + sum(n.values())
        extra = F(max(v-2*n.get(Z, 0), 0), 2)
        rate = mass/(mass+extra)
        d = F(max(v-2*n.get(Z, 0), 0), mass)
        check(rate == 2/(2+d) and rate*d == 2*(1-rate), "rate formula")
        parent, success = {}, {}
        for o, i in product(X, repeat=2):
            target = v*int(i == w(o)) + n.get(i, 0)
            # v/2 copies of each zero-guess tree plus the remaining sources.
            routed = F(v, 2)*sum(route(k, o)[1] == i for k in ABC)
            leftover = n.get(i, 0) + (extra - F(v, 2))*int(i == Z)
            total = routed+leftover
            check(leftover >= 0 and total == target+extra*int(i == Z), "parent weights")
            accept = target/total if total else F(0)
            check(0 <= accept <= 1, "filter outside [0,1]")
            parent[o, i] = total/(mass+extra)
            success[o, i] = parent[o, i]*accept
            check(success[o, i] == rate*F(target, mass), "accepted table")
        own_input_invariance(parent)
        for g in product(FUN, repeat=3):
            check(sum(parent[table(i, g), i] for i in X) == 1, "parent normalization")
            check(sum(success[table(i, g), i] for i in X) == rate, "setting-dependent rate")
    print("PASS failure dual on 64 cells, heralding on 10 rays and 3 mixtures, 64 channels each")
    invalid = {(o, i): int(i == (EA if o == Z else Z)) for o, i in product(X, repeat=2)}
    negative("column-normalized invalid failure", lambda: own_input_invariance(invalid))


# Activation experiment. q=2 and star=2 are different parties' setting labels.
Q, STAR = 2, 2
SET = ((0, 1, Q), B, (0, 1, STAR))
PAIR = tuple(product(B, repeat=2))
OUT = (PAIR, B, PAIR)


def witness(s, out):
    (i, t), j, (k, r) = out
    triple = (i, j, k)
    d = i == 1 and t == 0
    if s == (0, 1, 0):
        return int(triple == EC)
    if s == (0, 0, STAR):
        return -int(i == 0)
    if s == (1, 1, 0):
        return -int(k == 1)
    if s == (1, 0, STAR):
        return -2*int(triple != EA)
    if s[:2] == (1, 0) and s[2] in B:
        return int(triple == EB and r == 1)
    if s == (Q, 1, 0):
        return -int(r == 1 or (not d and j == 0))
    if s == (Q, 1, 1):
        return -int(d or (k == 0 and r == 1))
    return 0


def projector(z, x, r):
    check(z*z + x*x == 1, "Bloch unit vector")
    z, x = (-1)**r * z, (-1)**r * x
    return ((F(1+z, 2), F(x, 2)), (F(x, 2), F(1-z, 2)))


def bell(i, z, t, r):
    # Born rule in (|00>+|11>)/sqrt(2), using real projectors.
    a = projector(1-i, i, t)
    c = projector(-F(3, 5), (-1)**z*F(4, 5), r)
    return sum(a[m][n]*c[m][n] for m, n in PAIR)/2


def prob(s, out, source, white):
    x, y, z = s
    (i, t), j, (k, r) = out
    o = (t if x == Q else x, y, int(z == STAR))
    proc = (1-white)*F(int((i, j, k) == w(o)) + int((i, j, k) == EA), 2) + white/8
    if x == Q and z in B:
        return proc*source(i, z, t, r)
    if x != Q and t != 0 or z == STAR and r != 0:
        return F(0)
    if x == Q:
        return proc*sum(source(i, 0, t, v) for v in B)
    if z in B:
        return proc*sum(source(0, z, v, r) for v in B)
    return proc


def game(source, white=F(0)):
    values = {}
    for s in product(*SET):
        p = {u: prob(s, u, source, white) for u in product(*OUT)}
        check(min(p.values()) >= 0 and sum(p.values()) == 1, "Born probabilities")
        values[s] = sum(p[u]*witness(s, u) for u in p)
    return sum(values.values()), values


def activation():
    maximum = causal_max(SET, OUT, witness)
    check(maximum == 0, "adaptive activation bound")
    result, terms = game(bell)
    check(result == F(1, 10), "activation value")
    check(game(lambda *args: F(1, 4))[0] == F(-1, 4), "uncorrelated control")
    check(game(bell, F(1))[0] == F(-141, 40), "uniform static process score")
    check(game(bell, F(4, 145))[0] == 0, "process white-noise threshold")
    check(game(bell, F(1, 50))[0] == F(11, 400), "full rank activation score")
    print("PASS activation with 1/50 process noise = 11/400, zero at 4/145")
    check(game(lambda i, z, t, r: sum(bell(i, z, b, r) for b in B)/2)[0] <= 0,
          "outcome randomization control")
    # Verify the affine CHSH relation on all local vertices and eight PR boxes.
    for m in range(24):
        if m < 16:
            a, b = FUN[m//4], FUN[m%4]
            def box(i, z, t, r):
                return F((a[i], b[z]) == (t, r))
        else:
            u, v, h = X[m-16]
            def box(i, z, t, r):
                return F((t ^ r) == ((i*z) ^ (u*i) ^ (v*z) ^ h), 2)
        corr = [sum((-1)**(t+r)*box(i, z, t, r) for t, r in PAIR) for i, z in PAIR]
        chsh = -corr[0]-corr[1]+corr[2]-corr[3]
        check(8*game(box)[0] == chsh-2, "CHSH identity")
    print("PASS CHSH identity on 16 deterministic local boxes and 8 PR boxes")
    print("PASS activation: causal maximum", maximum, "Bell value", result,
          "on 18 normalized settings")
    print("  nonzero terms", ", ".join(str(k)+"="+str(v) for k, v in terms.items() if v))


def prefixes(first, a, r, choices):
    """Pairs (next slot, mask) occurring with this first bit and mask."""
    return {(j, w(o)[j]) for o in X if o[first] == a and w(o)[first] == r
            for j in choices}


def cc_costs():
    for k, j, l in ORDERS:
        for a, r in PAIR:
            pool = prefixes(k, a, r, (j, l))
            easy = (k+1+a) % 3
            check(pool == {(j, 0), (l, 0)} | ({(3-k-easy, 1)} if r == 0 else set()),
                  "classical order demands")
        for choices, cost in (((j,), 3), ((j, l), 5)):
            counts = [max(len(prefixes(k, a, r, choices)) for a in B) for r in B]
            check(sum(counts) == cost, "first-mask budget")
    check(len(set(map(w, X))) == 4, "parallel masks")


def accepted(mode, p, o):
    """Successful Kraus entries for input column (p,o).
    Each record is (classical label, delivered bits, future bits,
    positive amplitude squared). All coherent erasures are performed first.
    """
    if mode == "parallel":
        for mask in set(map(w, X)):
            if mask == w(o):
                yield 0, xor(p, mask), o, F(1, 4)
    elif mode == "quantum":
        good = [k for k in ABC if route(k, o)[1] == w(o)]
        check(len(good) >= 2, "not enough good paths")
        pair = good[:2]
        # Initial amplitude 1/sqrt(3), final projection 1/sqrt(2).
        terms = [xor(p, route(k, o)[1]) for k in pair]
        check(terms[0] == terms[1], "coherent path mismatch")
        yield 0, terms[0], o, F(len(terms)**2, 3*2)
    else:
        choices = (1, 2) if mode == "classical" else (1,)
        costs = [max(len(prefixes(0, a, r, choices)) for a in B) for r in B]
        for r in B:
            pool = prefixes(0, o[0], r, choices)
            check(1 <= len(pool) <= costs[r], "invalid second-mask amplitude")
            # If a fixed-order prefix has unused mass, it goes to a failure flag.
            for j, s in pool:
                mask = list(w(o))
                mask[0], mask[j] = r, s
                if tuple(mask) == w(o):
                    yield j, xor(p, mask), o, F(costs[r], sum(costs))/costs[r]


def gram(mode, target, damage=False):
    cols = []
    for p, o in product(X, repeat=2):
        col = {}
        for j, bits, f, weight in accepted(mode, p, o):
            check((bits, f) == (xor(p, w(o)), o), "bad successful output")
            check(j not in col, "duplicated accepted label")
            col[j] = (weight, -1 if damage and not cols else 1)
        check(sum(v[0] for v in col.values()) == target, "bad herald probability")
        cols.append(col)
    for x, y in product(cols, repeat=2):
        coeff = F(0)
        for j in x.keys() & y.keys():
            s, phase = x[j]
            t, sign = y[j]
            check(s == t, "unequal weights across columns")
            coeff += phase*sign*s
        check(coeff == target, "off-diagonal Choi coefficient")
    print("PASS", mode, "success", target, "on all 4096 matrix units")


def main():
    check_process()
    schedules()
    retention()
    noise_checks()
    heralding()
    activation()
    cc_costs()
    for name, p in (("parallel", F(1, 4)), ("fixed", F(1, 3)),
                    ("classical", F(2, 5)), ("quantum", F(2, 3))):
        gram(name, p)
    negative("single-column phase flip", lambda: gram("quantum", F(2, 3), True))
    print("PASS all checks")


if __name__ == "__main__":
    main()
