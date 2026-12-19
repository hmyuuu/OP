#!/usr/bin/env python3
"""Finite checks for the hierarchical model. Python 3, no dependencies.

This checks universal small parts of the construction and exact identities.
It does not run the unbounded outer search for a type map or prove the
infinite-volume arguments. All state enumerations in main() are small.
"""

import os
import sys
from collections import Counter
from fractions import Fraction
from itertools import product

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[key] = "1"
if sys.flags.optimize:
    raise SystemExit("Refusing optimized Python. Use python3 verify_all.py")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def negative(label, test, expected):
    try:
        test()
    except ValueError as err:
        require(str(err) == expected, "wrong failure in " + label)
        print("PASS negative control rejected: " + label)
        return
    raise RuntimeError("negative control passed: " + label)


def panel_histogram(domain, output, start, complement=True):
    """One output port. Gate input counts suffice for any internal truth table."""
    def bit(mask, d):
        return (mask >> d) & 1

    require(bit(domain, start), "invalid digit")
    hist = Counter()
    d = start
    for j in range(16):
        hist[("panel input", d)] += 1
        hist[("carry template", j // 4, (d + 1) % 4)] += 1
        hist[("check" if j == 0 else "sink", bit(domain, d))] += 1
        value = bit(output, d)
        # Per wire position. A route of arbitrary length repeats this count.
        key = "through" if j == 0 else "termination"
        hist[(key, value)] += 1
        if complement:
            hist[(key, 1 - value)] += 1
        d = (d + 1) % 4
    require(d == start, "loop did not close")
    return hist


def balance(complement):
    count = 0
    for mask in range(1, 16):
        for port in range(16):
            words = [panel_histogram(mask, port, d, complement)
                     for d in range(4) if mask >> d & 1]
            require(all(w == words[0] for w in words), "data-biased histogram")
            count += 1
    return count


def check_gates():
    # Enumerate binary truth tables, with dummy ports. The number of
    # distinct input/output tuples is the local digit requirement.
    for fn in range(16):
        rows = {(i, j, (fn >> (2*i+j)) & 1, 0, 0, 0)
                for i, j in product(range(2), repeat=2)}
        require(len(rows) == 4, "gate capacity")
    # An explicit two-bit successor circuit.
    for a in range(4):
        top, low = divmod(a, 2)
        require(2*(top ^ low) + 1-low == (a+1) % 4, "successor")
    print("PASS 16 Boolean gates, four successor inputs")


def boxes():
    """All nonempty rectangular holes erasing up to 2 adjacent copies per axis."""
    side = 8
    intervals = [range(i, i+w) for w in (1, 2) for i in range(side-w+1)]
    def label(x, y, z):
        return (x*side+y)*side+z

    all_sites = set(range(side**3))
    graph = {}
    boundary = [set() for _ in range(6)]
    for xyz in product(range(side), repeat=3):
        k = label(*xyz)
        neighbors = []
        for j in range(3):
            for sign in (-1, 1):
                target = list(xyz)
                target[j] += sign
                if 0 <= target[j] < side:
                    neighbors.append(label(*target))
                else:
                    boundary[2*j+(sign == 1)].add(k)
        graph[k] = neighbors
    worst = count = 0
    for intervals_xyz in product(intervals, repeat=3):
        gone = {label(*p) for p in product(*intervals_xyz)}
        left = all_sites-gone
        queue = [left.pop()]
        while queue:
            for neighbor in graph[queue.pop()]:
                if neighbor in left:
                    left.remove(neighbor)
                    queue.append(neighbor)
        require(not left, "disconnected copy graph")
        worst = max(worst, max(len(face & gone) for face in boundary))
        count += 1
    require(2*worst < side**2, "no guaranteed common face position")
    print("PASS %d copy holes, at least %d common positions per face" %
          (count, side**2-2*worst))


def substitution_check():
    """Exact incidence cancellation on a finite nontrivial test of condition 3.

    The small data below are an algebra test, not a self-simulating tile set.
    Columns count every single-letter cylinder at once.
    """
    types = (0, 0, 1, 1, 0, 0)
    alphabet = list(product(range(len(types)), range(2)))

    def expand(letter):
        q, d = letter
        first = types[q] ^ d
        return list(enumerate((first, 1-first, d, 1-d, q % 2, int(q < 2))))

    for q in range(len(types)):
        hist = [Counter((types[u], e) for u, e in expand((q, d)))
                for d in range(2)]
        require(hist[0] == hist[1], "type histogram")
    for u in range(len(types)):
        digits = {x: expand(x)[u][1] for x in alphabet}
        by_q = all(digits[q, 0] == digits[q, 1] for q in range(len(types)))
        by_type = all(types[p] != types[q] or digits[p, d] == digits[q, d]
                      for p, q, d in product(range(6), range(6), range(2)))
        require(by_q or by_type, "dependence split")
    rows = {p: Counter([p]) for p in alphabet}
    distinct = []
    for j in range(1, 4):
        rows = {p: sum((rows[z] for z in expand(p)), Counter()) for p in alphabet}
        if j == 2:
            for q, d in alphabet:
                require(rows[q, d] == rows[q, 0], "two-step cancellation")
        distinct.append(len({tuple(c[x] for x in alphabet) for c in rows.values()}))
    require(distinct[-1] == 1 and distinct[1] > 1, "three-step cancellation")
    print("PASS incidence test, distinct rows after each substitution:", distinct)


def gas(omit_normalization=False):
    """Two-step version of (2), (6), (7) on a finite mark system.

    The bottom level has hard exclusions depending on the top mark. The
    middle partition sum must appear in the weight at the next level.
    """
    z = Fraction(2, 17)
    upper = [(0, 0), (1, 0), (0, 1)]
    lower = list(product(range(2), repeat=4))
    def allowed(x, y):
        return not (x[0]*y[0] or x[1]*y[2] or y[0]*y[1] or y[2]*y[3])

    def high(x):
        return z**(2*x[0]+3*x[1])

    def low(y):
        return z**sum(y)

    def partition(x, k):
        return sum(low(y) for y in lower if allowed(x, y) and not any(y[k:]))

    norm = {x: partition(x, 4) for x in upper}
    for x in upper:
        result = Fraction(1)
        for k in range(1, 5):
            empty_probability = partition(x, k-1)/partition(x, k)
            result /= empty_probability
        require(result == norm[x], "lexicographic partition sum")
    weights = {x: high(x)*(1 if omit_normalization else norm[x]) for x in upper}
    prob = {(x, y): weights[x]/sum(weights.values())*low(y)/norm[x]
            for x in upper for y in lower if allowed(x, y)}
    require(sum(prob.values()) == 1, "probability normalization")
    for (x, y), (v, w) in product(prob, repeat=2):
        require(prob[x, y]/prob[v, w] == high(x)*low(y)/(high(v)*low(w)),
                "incorrect Boltzmann ratio")
    print("PASS finite mark gas: %d exact ordered probability ratios" % len(prob)**2)


def margins():
    # K >= 4096. Check worst endpoint for power comparisons. The remaining
    # multiplicative ratios are monotone in K. No floating point exponentials.
    k = 2**12
    c, h, d = k**20, k**50, k**60
    require(20*k**3 < c and 100*k**2*c < 5*c**2, "repair margins")
    require(20*c**2 < h and 12*h < d and 50*h < d-1, "isolation margins")
    require(12*k**15+2 < k**40 and 101*k**5 < k**40, "flow margins")
    require(6*h <= k**52, "cover threshold")
    # Sum (j+1) over the first 52 indices and groups of 60 with weights
    # 2^-m. Use sum 2^-m = 1, sum m*2^-m = 2 for m>=1.
    total = sum(range(1, 53)) + sum(range(53, 113)) + 60**2*(2-1)
    require(total < 10**6, "cover sum")
    # log2 K <= K and ln 2 < 1 give a loose entropy bound.
    bits = 1000*(1+110*k) + 21**3*(3*k+2) + (30*k)**3*100*k*10**6
    require(bits < k**200, "entropy bound")
    # ln(10^20 K^500 (1+rH_j)^20) <= 3000 K r 2^j, using
    # ln K <= K, ln r <= r, j+1 <= 2^j. Compare with b_j*r/100.
    require(3000*100000*k < k**500, "polynomial slack")
    require(k**200 + 1 < k**500//10, "one-center cost")
    require(d//16 > 50 and 300+10*11 < 500, "comparison margins")
    require((50-10)*11 > 300+50, "remote influence margin")
    print("PASS integer margins at K >= 4096, weighted cover bound:", total)


def main():
    check_gates()
    print("PASS %d domain/port histogram tests" % balance(True))
    negative("unpaired data output", lambda: balance(False), "data-biased histogram")
    boxes()
    substitution_check()
    gas()
    negative("missing partition correction", lambda: gas(True), "incorrect Boltzmann ratio")
    margins()
    print("All finite checks passed. Full type-map search and infinite-volume proof are outside this run.")


if __name__ == "__main__":
    main()
