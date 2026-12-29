#!/usr/bin/env python3
"""PC-5977. Exact certificates and independent finite structural checks.

Run with python3 -I -B. Python 3.10+ standard library only. No external
files, subprocesses, random sampling, floating point or network operations.
The asymptotic arguments are in proof.md.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from math import comb, factorial, prod


class Rejected(Exception):
    pass


def need(condition, reason):
    if not condition:
        raise Rejected(reason)


def masks(n, k):
    return tuple(sum(1 << i for i in a) for a in combinations(range(n), k))


def subsets(mask, k):
    return (sum(1 << i for i in a) for a in combinations(
        [i for i in range(mask.bit_length()) if mask >> i & 1], k))


def cubic_certificate(w=F(89, 100), cap=F(17, 50)):
    """Two exact cubic majorants. Concavity and tangents cover all real x."""
    need(0 < w <= 1, "weight range")
    a = 1 - w
    c = F(3, 2) * (w**-2 - 1)
    for j in range(3):
        need(w**-j <= 1 + F(j, 2) * (w**-2 - 1), "chord")
    for case, t in enumerate((F(9, 16), F(13, 16))):
        # case 0: y=0, z=1-x.  case 1: y=1-x, z=0.
        b = c * (1-case)
        v = F(1, 2) - b
        coeff = (F(1, 10) + F(case, 5) + F(3, 5)*b,
                 -F(case, 5) + F(3, 5)*(v-2*a*b),
                 F(3, 5)*(a*a*b-2*a*v), F(3, 5)*a*a*v)
        for x in (F(0), F(1, 3), F(2, 3), F(1)):
            y, z = case*(1-x), (1-case)*(1-x)
            p = F(2, 5)*(F(1, 4)+y/2)+F(3, 5)*(1-a*x)**2*(x/2+c*z)
            need(sum(d*x**i for i, d in enumerate(coeff)) == p, "cubic identity")
        p = sum(d*t**i for i, d in enumerate(coeff))
        slope = sum(i*coeff[i]*t**(i-1) for i in range(1, 4))
        for x in (0, 1):
            need(2*coeff[2]+6*x*coeff[3] <= 0, "concavity")
            need(p + slope*(x-t) < cap, "tangent bound")


def scalar_certificate(tip=F(1, 6), fraction=F(73, 100)):
    need(0 < tip < F(1, 2) and 3*(1-2*tip)**2 == 8*tip, "matching ratio")
    occupied = 2*tip*F(4, 3)
    need(occupied == F(4, 9), "tip density")
    trial_sq = 2*(1-occupied/2)**4
    need(trial_sq > F("0.855")**2, "trial value")
    scale = 100000
    need(3*(1+2*scale) < 2**20, "prefix count base using e < 3")
    need(F("0.855")*(1-F(3*20, 2*scale)) > F("0.8545"), "moment loss")
    need(F("0.8545") > F("0.854") > F("0.8535") > F("0.853") > F("0.85"),
         "quantile gaps")
    need(2*F("0.8545")**2 > F("1.17")**2, "second moment ratio")
    need(2*scale+4 <= 200010, "mass exponent")
    need(4*F(17, 50) < F("1.167")**2 < F("1.17")**2, "norm gap")
    need(2*fraction**2 > 1 and fraction*F("1.167") < F("0.853"), "cutoff")
    # log 2 = 2 atanh(1/3), bound the omitted geometric tail.
    x = F(1, 3)
    upper = 2*sum(x**(2*i+1)/(2*i+1) for i in range(6))
    upper += 2*x**13/(13*(1-x*x))
    need(F("0.85")**2 > 2*F("0.52")*upper, "logarithm conversion")
    need(F("1.18")**2 < 2*F("0.853")**2, "lower level signal")
    need(F("1.18")*F(999, 1000) > F("1.173") > F("1.167"), "power gap")


def compression(multiplicity=6):
    n, level = 8, 4
    pairs = masks(n, 2)
    counts = Counter(i | j for i in pairs for j in pairs if not i & j)
    need(len(counts) == comb(n, 4) and set(counts.values()) == {multiplicity},
         "pair matrix multiplicity")
    for i in pairs:
        for j in pairs:
            need(int(not i & j) == 1-(i & j).bit_count()+int(i == j),
                 "incidence decomposition")
    states = masks(n, level)
    disjoint_pairs = {u: tuple(subsets(u, 2)) for u in states}
    for u in states:
        for v in states:
            matched = [a | b for a in disjoint_pairs[u] for b in disjoint_pairs[v]
                       if not a & b and (u ^ a) == (v ^ b)]
            want = [u ^ v] if (u ^ v).bit_count() == 4 else []
            need(matched == want, "compression entry")


def state(root, edges):
    live, used, single = root, root, 0
    for e in edges:
        live ^= e
        single = (single & ~e) | (e & ~used)
        used |= e
    return live, used, single


def stats(root, edges):
    u, used, leaves = state(root, edges)
    need(not leaves & ~u, "leaf parity")
    removable = []
    y = z = 0
    marked = []
    for i, e in enumerate(edges):
        live = e & u
        tips = e & leaves
        if tips.bit_count() == 2:
            marked.append(tips)
        if live.bit_count() == 2 and live == tips:
            removable.append(i)
        if live.bit_count() == 3:
            y += sum(not (live ^ v) & ~tips for v in subsets(live, 1))
        z += int(tips.bit_count() == 1)
    need(2*len(removable)+y+z <= u.bit_count(), "leaf budget")
    return u, used, removable, y, z, marked


def reverse_charges(root, edges, data):
    u, _, removable, _, z, marked = data
    seen = set()
    for i, e in enumerate(edges):
        parent = edges[:i]+edges[i+1:]
        v, used, leaves = state(root, parent)
        ok = (e & v).bit_count() == 2 and not (e & ~v) & used
        need(ok == (i in removable), "fresh inverse")
        if not ok:
            continue
        old = [a & leaves for a in parent if (a & leaves).bit_count() == 2]
        need(2*abs(len(marked)-len(old)) <= 6, "marked variation")
        j = 0
        for a in parent:
            lost = a & leaves & e
            if (a & leaves).bit_count() == 2 and lost.bit_count() == 1:
                j += 1
                key = (a, lost)
                need(key not in seen, "reverse charge uniqueness")
                seen.add(key)
                need(sum(bool(b & lost) for b in edges) == 2, "lost leaf degree")
        need(j <= 2 and (v ^ e) == u, "edge charge")
    need(len(seen) <= 3*z, "charge capacity")
    return len(seen)


def fresh_paths():
    # Enumerate every multiset up to grade two. For every fresh extension,
    # check both orders of the two steps and the intersection accounting.
    n, level = 10, 4
    root = (1 << level)-1
    full = (1 << n)-1
    edges = masks(n, 4)
    totals = Counter()
    for m in range(3):
        for p in combinations_with_replacement(edges, m):
            u, used, leaves = state(root, p)
            if u.bit_count() != level:
                continue
            totals["parents"] += 1
            values = stats(root, p)
            reverse_charges(root, p, values)
            _, _, removable, y, _, marked = values
            w = F(89, 100)
            mean = (1-(1-w)*F(2*len(marked), level))**2
            num = Counter()
            chi = Counter()
            heads = tuple(subsets(full ^ used, 2))
            for t in subsets(u, 2):
                j = sum((e & t).bit_count() == 1 for e in marked)
                num[j] += 1
                for a_head in heads:
                    a = t | a_head
                    child = p+(a,)
                    v, _, rem, _, _, _ = info = stats(root, child)
                    need(v == (u ^ a) and m in rem, "fresh child")
                    totals["charges"] += reverse_charges(root, child, info)
                    for i in rem:
                        if i == m:
                            continue
                        e = p[i]
                        s = (t & e).bit_count()
                        need(s == (e & a).bit_count() <= 2, "path symmetry")
                        chi[s] += 1
                        if s == 0:
                            need(i in removable, "commuting deletion")
                            q = p[:i]+p[i+1:]
                            live_q, used_q, _ = state(root, q)
                            need((live_q & a) == t and not a_head & used_q and
                                 not (live_q & e) & t, "commuting creation")
                        else:
                            need((u & e).bit_count() == 2+s and
                                 (e & leaves).bit_count() >= 2, "intersecting path")
            avg = sum(w**j * k for j, k in num.items())/comb(level, 2)
            need(abs(avg-mean) <= F(1, level)+F(level, 2*comb(level, 2)),
                 "tail weight correction")
            need(chi[1] <= y*level*len(heads) and chi[2] <= 3*level*len(heads),
                 "exceptional row bound")
            totals.update(chi)
    need(all(totals[i] > 0 for i in (0, 1, 2)) and totals["charges"] > 0,
         "path coverage")
    return totals


# A heap is represented by one ordered subsequence per slot.
ALPHABET = masks(4, 2)
EMPTY = ((),)*4


def push(a, h):
    return tuple((a,)+line if a >> i & 1 else line for i, line in enumerate(h))


def pop(a, h):
    if any(not line or line[0] != a for i, line in enumerate(h) if a >> i & 1):
        return None
    return tuple(line[1:] if a >> i & 1 else line for i, line in enumerate(h))


def tips(h):
    return [a for a in ALPHABET if pop(a, h) is not None]


def length(h):
    return sum(map(len, h))//2


@lru_cache(None)
def cuts(h):
    out = {(EMPTY, h)}
    for a in tips(h):
        for u, v in cuts(pop(a, h)):
            out.add((push(a, u), v))
    return frozenset(out)


def wick(h, base, reverse=True):
    out = Counter()
    for u, v in cuts(h):
        r = tuple(line[::-1] for line in v) if reverse else v
        if all(line[:len(pre)] == pre for pre, line in zip(r, base)):
            out[tuple(p+line[len(pre):] for p, pre, line in zip(u, r, base))] += 1
    return out


def wick_relations(reverse=True):
    small = [EMPTY]
    for _ in range(2):
        small = sorted(set(small) | {push(a, h) for h in small for a in ALPHABET})
    total = 0
    for h in small:
        for a in ALPHABET:
            for base in small:
                lhs = Counter()
                for v, count in wick(h, base, reverse).items():
                    lhs[push(a, v)] += count
                    lower = pop(a, v)
                    if lower is not None:
                        lhs[lower] += count
                rhs = wick(push(a, h), base, reverse)
                reduced = pop(a, h)
                if reduced is not None:
                    rhs.update(wick(reduced, base, reverse))
                need(lhs == rhs, "heap recurrence")
                total += 1
    return total


def heap_checks():
    layer = {EMPTY}
    counts = []
    for k in range(6):
        counts.append(len(layer))
        for h in layer:
            ts = tips(h)
            need(all(not a & b for a, b in combinations(ts, 2)), "tip disjointness")
            if k <= 4:
                labels = {tuple(map(len, a)) for a, b in cuts(h)}
                need(len(labels) == len(cuts(h)) <= comb(4+2*k, 4), "prefix count")
            for a in ALPHABET:
                need(len(tips(push(a, h))) == len(ts)+1-sum(bool(t & a) for t in ts),
                     "tilted creation ratio")
        # P_4(u)=1+6u+3u^2, both bare and marked generating identities.
        for t in (-1, 3):
            rhs = sum(d * t**j * counts[k-j] for j, d in enumerate((1, 6, 3)) if j <= k)
            lhs = sum((1+t)**len(tips(h)) for h in layer)
            need(lhs == rhs, "marked matching identity")
            if t == -1:
                need(lhs == int(k == 0), "inverse series")
        if k != 5:
            layer = {push(a, h) for h in layer for a in ALPHABET}
    return counts


def vacuum_returns(k):
    # Self-adjointness reduces the length-2k return count to a square norm.
    counts = Counter({EMPTY: 1})
    for _ in range(k):
        nxt = Counter()
        for h, count in counts.items():
            for a in ALPHABET:
                nxt[push(a, h)] += count
            for a in tips(h):
                nxt[pop(a, h)] += count
        counts = nxt
    return sum(v*v for v in counts.values())


def paired_walks(n, level, k):
    """Direct pairing expansion. Also count walks with never-used heads."""
    root = (1 << level)-1
    full = (1 << n)-1

    @lru_cache(None)
    def options(u):
        return tuple((t | h, h) for t in subsets(u, 2) for h in subsets(full ^ u, 2))

    @lru_cache(None)
    def visit(u, stack, left, seen):
        if not stack and not left:
            need(u == root, "paired walk parity")
            return 1, int(seen != -1)
        total = fresh = 0
        if left:
            for a, h in options(u):
                nxt = -1 if seen & h else seen | h
                t, f = visit(u ^ a, stack+(a,), left-1, nxt)
                total += t
                fresh += f
        for i, a in enumerate(stack):
            if (u & a).bit_count() == 2:
                t, f = visit(u ^ a, stack[:i]+stack[i+1:], left, seen)
                total += t
                fresh += f
        return total, fresh

    ans = visit(root, (), k, root)
    visit.cache_clear()
    return ans


def polynomial_moment(n, level, k, multiplicity=True):
    """Expand Y^k on the vacuum in unnormalized Hermite polynomials.

    The squared norm is the sum of coefficient squares times the multi-index
    factorials. Supports are represented by masks; no pairings are stored.
    """
    root = (1 << level)-1
    all_edges = masks(n, 4)
    layer = Counter({(): 1})
    for _ in range(k):
        new = Counter()
        for edges, coef in layer.items():
            live, _, _ = state(root, edges)
            for a in all_edges:
                if (live & a).bit_count() == 2:
                    new[tuple(sorted(edges+(a,)))] += coef
                    times = edges.count(a)
                    if times:
                        i = edges.index(a)
                        new[edges[:i]+edges[i+1:]] += (times if multiplicity else 1)*coef
        layer = new
    return sum(v*v*prod(factorial(t) for t in Counter(h).values())
               for h, v in layer.items())


def moment_check(n, level, k, multiplicity=True):
    total, fresh = paired_walks(n, level, k)
    need(total == polynomial_moment(n, level, k, multiplicity), "Gaussian moment")
    d = comb(level, 2)*comb(n-level, 2)
    need(total <= prod(range(1, 2*k, 2))*d**k, "Gaussian envelope")
    if level == 4 and n-level >= 2*k:
        target = vacuum_returns(k)*prod(comb(n-level-2*i, 2) for i in range(k))
        need(total >= fresh >= target > 0, "fresh injection")
    return F(total, d**k), fresh


def partition_check(ordered_factor=2):
    # Every unordered degree-two monomial is centered off its own diagonal.
    groups = {}
    for u in masks(9, 8):
        ordered = [(a, u ^ a) for a in subsets(u, 4)]
        terms = Counter(tuple(sorted(t)) for t in ordered)
        need(len(terms) == factorial(8)//(factorial(4)**2*factorial(2)),
             "partition count")
        need(set(terms.values()) == {ordered_factor}, "ordered multiplicity")
        need(all(a != b and a | b == u and not a & b for a, b in terms), "blocks")
        groups[u] = set(terms)
    for a, b in combinations(groups, 2):
        need(groups[a].isdisjoint(groups[b]), "guide covariance")
        need(sum((-1)**((signs & (a ^ b)).bit_count()) for signs in range(512)) == 0,
             "sign characters")
    return sum(map(len, groups.values()))


def amplification_check(denominator=4):
    # Rational cos(2 theta)=1-2p. Use two independent polynomial recurrences.
    total = 0
    for p in (F(1, 17), F(2, 5), F(1, 2), F(11, 13)):
        c = 1-2*p
        # Coordinates divided by the respective initial amplitudes.
        good = bad = F(1)
        accum = F(0)
        # U_{r-1}(c) = sin(2r theta) / sin(2 theta).
        prev, curr = F(0), F(1)
        for j in range(1, 17):
            accum += p*good*good
            need(p*good**2+(1-p)*bad**2 == 1, "rotation norm")
            good, bad = c*good+2*(1-p)*bad, c*bad-2*p*good
            prev, curr = curr, 2*c*curr-prev
            need(accum/j == F(1, 2)-curr/(denominator*j), "amplification average")
            prev, curr = curr, 2*c*curr-prev
            total += 1
    return total


def main():
    print("PC-5977 | exact finite verification")
    cubic_certificate()
    print("PASS  two concave cubics, rational tangents at 9/16 and 13/16, cap 17/50")
    scalar_certificate()
    print("PASS  trial, moments, norm, quantile, log conversion, half-level cutoff")
    compression()
    print("PASS  pair compression and incidence identities on n=8, level=4")
    census = fresh_paths()
    print("PASS  fresh steps on n=10, level=4, grades 0..2, parents=%d" % census["parents"])
    print("      paths with tail intersections 0/1/2 = %d/%d/%d, charges=%d" %
          (census[0], census[1], census[2], census["charges"]))
    print("PASS  bare and marked heap counts by length =", heap_checks())
    print("PASS  heap operator recurrence instances =", wick_relations())
    for n, level, k in ((6, 3, 3), (7, 3, 3), (8, 4, 2), (10, 4, 2), (10, 4, 3)):
        value, fresh = moment_check(n, level, k)
        print("PASS  n=%d level=%d E tr Y^%d = %s, fresh paired walks=%d" %
              (n, level, 2*k, value, fresh))
    print("PASS  independent guide monomials =", partition_check())
    print("PASS  amplified probability identities =", amplification_check())

    # Only a failure of the intended invariant counts as rejection.
    controls = [
        ("remove weight tilt", lambda: cubic_certificate(w=F(1)), "tangent bound"),
        ("shrink cap to 0.339", lambda: cubic_certificate(cap=F("0.339")), "tangent bound"),
        ("move marked ratio root", lambda: scalar_certificate(tip=F(1, 5)), "matching ratio"),
        ("overclaim cutoff 0.74", lambda: scalar_certificate(fraction=F("0.74")), "cutoff"),
        ("halve pair multiplicity", lambda: compression(3), "pair matrix multiplicity"),
        ("omit heap reversal", lambda: wick_relations(False), "heap recurrence"),
        ("omit lowering multiplicity", lambda: moment_check(6, 3, 3, False), "Gaussian moment"),
        ("omit partition ordering", lambda: partition_check(1), "ordered multiplicity"),
        ("change rotation denominator", lambda: amplification_check(2), "amplification average"),
    ]
    for name, action, reason in controls:
        try:
            action()
        except Rejected as exc:
            need(str(exc) == reason, "unexpected failure in " + name)
            print("EXPECTED FAIL  %s [%s]" % (name, reason))
        else:
            raise Rejected("negative control accepted: " + name)
    print("PASS  all positive checks and %d/%d expected failures" %
          (len(controls), len(controls)))


if __name__ == "__main__":
    main()
