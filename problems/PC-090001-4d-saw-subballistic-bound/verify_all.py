"""Exact finite tests of the maps and inequalities in proof.md. Python 3 stdlib."""
if not __debug__:
    raise RuntimeError("Run without -O or -OO.")

from collections import Counter
from fractions import Fraction
from itertools import accumulate, combinations, product
from math import comb


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def reject(label, case):
    try:
        case()
    except ValueError as err:
        print(f"Negative control rejected ({label}): {err}")
        return
    raise RuntimeError("negative control passed: " + label)


def lines(z):
    crosses = {}
    for i, (a, b) in enumerate(zip(z, z[1:])):
        if a != b:
            check(abs(b-a) == 1, "nonunit height increment")
            crosses.setdefault(min(a, b), []).append(i)
    return {a: ts[0] for a, ts in crosses.items() if len(ts) == 1}


def records(z, u, v):
    # Search over all times, with no restriction to a subbridge.
    found = set()
    for a in range(u, v):
        d, p = max((p-b, p) for j, b in enumerate(z) if b <= a
                   for p in z[:j] if p > a)
        b = p-d
        j = max(t for t, h in enumerate(z) if h == b)
        i = max(t for t, h in enumerate(z[:j]) if h == p)
        check(max(z[:i+1]) == p and min(z[j+1:]) > b, "exterior")
        check(min(z[i:j+1]) == b and max(z[i+1:j+1]) < p, "middle")
        found.add((p, b, i, j))
    rec = sorted(found)
    for (p, b, i, j), (q, c, r, s) in zip(rec, rec[1:]):
        check(p < q and b < c and j < r, "record order")
    check(sum(p-b for p, b, i, j in rec) >= v-u, "drop coverage")
    return rec


def subsets(seq):
    for n in range(1, len(seq)+1):
        yield from combinations(seq, n)


def test_unfold(z, u, v, picks, omit_shift=False):
    w = list(z)
    marks = []
    times = []
    for p, b, i, j in picks:
        a = w[i]
        d = p-b
        w[i:j+1] = [2*a-x for x in w[i:j+1]]
        if not omit_shift:
            w[j+1:] = [x+2*d for x in w[j+1:]]
        marks.extend((a, a+d))
        times.extend((i, j))
    one = lines(w)
    out_v = v + w[-1]-z[-1]
    available = sorted(x for x in one if u <= x < out_v)
    total = sum(p-b for p, b, i, j in picks)
    check(len(available) <= 3*total, "too many single crossings")
    check(marks == sorted(set(marks)) and set(marks) <= set(available),
          "missing label")
    # Only u, the mark count p, and the drop bound are needed to find
    # the candidate lines. Their upper cutoff is unknown to the inverse.
    D = max(p-b for p, b, i, j in picks)
    candidates = sorted(a for a in one if a >= u)[:3*D*len(picks)]
    check(set(marks) <= set(candidates), "decoder truncated a marked line")
    ranks = [candidates.index(a) for a in marks]
    decoded = [one[candidates[r]] for r in ranks]
    check(decoded == times, "inverse times")
    increments = [b-a for a, b in zip(w, w[1:])]
    for i, j in zip(decoded[::2], decoded[1::2]):
        increments[i:j] = [-x for x in increments[i:j]]
    check((z[0], *accumulate(increments)) == tuple(z), "inverse profile")


def check_profiles():
    counts = Counter()
    for n in range(1, 12):
        for steps in product((-1, 0, 1), repeat=n):
            if sum(steps) <= 0:
                continue
            z = (0, *accumulate(steps))
            one = lines(z)
            counts["profiles"] += 1
            for u in range(z[-1]):
                for v in range(u+1, z[-1]+1):
                    if v-1 in one:
                        break
                    rec = records(z, u, v)
                    counts["windows"] += 1
                    inside = [r for r in rec if u <= r[1] and r[0] <= v]
                    for picked in subsets(inside):
                        test_unfold(z, u, v, picked)
                        counts["marked"] += 1
                        if len(picked) >= 2:
                            counts["multi"] += 1
                    for d in range(1, n+1):
                        small = [r for r in inside if r[0]-r[1] <= d]
                        big = sum(p-b for p, b, i, j in rec if p-b > d)
                        check(big + d*len(small) + 2*d >= v-u, "boundary losses")
                        check(sum(p-b > d for p, b, i, j in rec) * d <= n,
                              "large record budget")
    check(counts["multi"] > 0, "multi-record test missing")
    print("Height words (lengths 1..11):", dict(counts))


def height(w, sign):
    return tuple(y+sign*x for y, x, a, b in w)


def bridge(w):
    return all(0 < p[0] <= w[-1][0] for p in w[1:])


def transform(w, sign, pairs, swap=False, wrong=False):
    out = [w[0]]
    for t in range(len(w)-1):
        y, x, a, b = (q-p for p, q in zip(w[t], w[t+1]))
        if any(i <= t < j for i, j in pairs):
            if not sign:
                y = -y
            else:
                factor = sign if swap else -sign
                if wrong:
                    factor *= -1
                y, x = factor*x, factor*y
        out.append(tuple(p+q for p, q in zip(out[-1], (y, x, a, b))))
    check(len(set(out)) == len(out), "collision")
    return tuple(out)


def check_walk(w, counts):
    check(bridge(w), "input bridge")
    for sign in (0, 1, -1):
        z = height(w, sign)
        one = lines(z)
        for u in range(z[-1]):
            for v in range(u+1, z[-1]+1):
                if v-1 in one:
                    break
                rec = records(z, u, v)
                for picked in subsets([r for r in rec if u <= r[1] and r[0] <= v]):
                    pairs = [(i, j) for p, b, i, j in picked]
                    out = transform(w, sign, pairs)
                    check(bridge(out), "vertical bridge lost in unfolding")
                    check(transform(out, sign, pairs) == w, "unfold inverse")
                    test_unfold(z, u, v, picked)
                    check(height(out, sign)[-1]-z[-1] ==
                          2*sum(p-b for p, b, i, j in picked), "wrong gain")
                    counts["diagonal" if sign else "axial"] += 1
                    if len(pairs) > 1:
                        counts["multi"] += 1
        if not sign:
            continue
        for a, b in combinations(sorted(h for h in one if 0 <= h < z[-1]), 2):
            pair = [(one[a], one[b])]
            out = transform(w, sign, pair, swap=True)
            check(height(out, sign) == z, "diagonal changed")
            check(transform(out, sign, pair, swap=True) == w, "swap inverse")
            counts["swaps"] += 1
            width = max(abs(p[1]) for p in w)
            if a > 6*width and z[-1]-b > 8*width and b-a > 6*width:
                check(bridge(out), "vertical bridge lost after swap")
                check(sign*out[-1][1] >= b-a-5*width, "transverse gain")
                counts["interior"] += 1


def check_lattice():
    origin = (0,)*4
    steps = [tuple(s*int(i == j) for i in range(4))
             for j in range(4) for s in (-1, 1)]
    walks = Counter()
    moments = Counter()
    counts = Counter()

    def visit(w):
        n = len(w)-1
        walks[n] += 1
        moments[n] += sum(a*a for a in w[-1])
        if n and bridge(w):
            counts["bridges"] += 1
            check_walk(w, counts)
        if n < 6:
            for move in steps:
                p = tuple(x+y for x, y in zip(w[-1], move))
                if p not in w:
                    visit(w+(p,))
    visit((origin,))
    check(walks[2] == 56 and Fraction(moments[2], walks[2]) == Fraction(16, 7),
          "two-step normalization")
    print("Strict Z^4 (n, count, squared-distance sum):",
          [(n, walks[n], moments[n]) for n in range(7)])
    print("Bridge tests through n=6:", dict(counts))
    # Nonintersecting staircase with separated returns and plateau steps.
    path = [origin, steps[1]]
    for _ in range(3):
        for d in (steps[1], steps[5], steps[0], steps[5], steps[1]):
            path.append(tuple(x+y for x, y in zip(path[-1], d)))
    path.append(tuple(x+y for x, y in zip(path[-1], steps[1])))
    special = Counter()
    check_walk(tuple(path), special)
    check(special["multi"] > 0, "staircase too short")
    print("Constructed staircase:", dict(special))
    # Width one, both transverse signs, steps in an unused coordinate.
    bent = [origin]
    for i in range(45):
        deltas = [steps[1]]
        if i == 5:
            deltas.append(steps[3])
        if i == 19:
            deltas.extend((steps[2], steps[5]))
        for d in deltas:
            bent.append(tuple(x+y for x, y in zip(bent[-1], d)))
    raised = Counter()
    check_walk(tuple(bent), raised)
    check(raised["interior"] > 0, "nonzero-width exchanges absent")
    print("Interior swaps on a width-one bridge:", raised["interior"])


def check_scalars():
    pairs = 0
    for y in range(-40, 41):
        for x in range(-40, 41):
            check(abs(y+x)+abs(y-x) == 2*max(abs(y), abs(x)), "variation identity")
            pairs += 1
    for d in range(1, 31):
        for p in range(1, 26):
            check(comb(3*d*p, 2*p) <= (25*d*d)**p, "mark count")
    # Rational brackets by integer powers, no floating point logs.
    check(9**730 <= 3**1000 * 2**730 and 9**731 > 3**1000 * 2**731,
          "logarithmic exponent")
    check(Fraction(203, 200)**100 < Fraction(9, 2), "endpoint slack")
    check(Fraction(2, 3) - Fraction(2, 9)*Fraction(2, 3) == Fraction(14, 27),
          "block exponent")
    check(Fraction(2, 3) == 3*Fraction(2, 9) and 3*5-4 == 11, "scale balance")
    check(3*3 + Fraction(24*10, 9) < 300, "two-diagonal margin")
    print("Variation identities:", pairs, "| mark bounds: 750 | 0.730 <= alpha < 0.731")
    print("Scale balance and strict numerical margins: OK")


def main():
    print("Scope: finite map, normalization and arithmetic tests only. No asymptotic certification.")
    check_profiles()
    check_lattice()
    check_scalars()
    z = (0, 1, 2, 1, 2, 3)
    reject("drop the suffix shift", lambda: test_unfold(z, 1, 2, records(z, 1, 2), True))
    line = tuple((j, 0, 0, 0) for j in range(7))

    def bad_swap():
        out = transform(line, 1, [(1, 4)], swap=True, wrong=True)
        check(height(out, 1) == height(line, 1), "diagonal changed")
    reject("reverse the swap sign", bad_swap)
    print("PASS")


if __name__ == "__main__":
    main()
