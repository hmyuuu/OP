#!/usr/bin/env python3
"""Exact finite checks for the q=4 monitored chain. Python 3 standard library."""
import os
import sys
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import comb

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[key] = "1"
if not __debug__:
    raise SystemExit("Run without -O or -OO.")


def require(test, message):
    if not test:
        raise ValueError(message)


def negative(name, operation):
    try:
        operation()
    except ValueError as error:
        print("NEGATIVE CONTROL rejected", name, "-", error)
        return
    raise RuntimeError("negative control accepted: " + name)


# Site index 2*flag+data. Matrices have output rows and input columns.
PAIRS = list(product(range(4), repeat=2))
N = len(PAIRS)


def zero():
    return [[0] * N for _ in range(N)]


def identity(scale=1):
    return [[scale * (i == j) for j in range(N)] for i in range(N)]


def transpose(a):
    return [list(row) for row in zip(*a)]


def multiply(a, b):
    bt = transpose(b)
    return [[sum(x*y for x, y in zip(row, col)) for col in bt] for row in a]


def reshuffle(a):
    return [[a[4*c+d][4*i+j] for j, d in PAIRS] for i, c in PAIRS]


def check_dual(a, scale):
    for direction, matrix in (("time", a), ("space", reshuffle(a))):
        require(multiply(transpose(matrix), matrix) == identity(scale),
                "bad " + direction + " unitarity")


def gate(prep=False, signed=True):
    result = zero()
    for col, (i, j) in enumerate(PAIRS):
        x, y = i % 2, j % 2
        sign = (-1)**(signed*x*y)
        if prep:  # sqrt(2) times the first gate
            for d in (0, 1):
                result[4*j + i-x+d][col] = sign * (-1)**(d*x)
        else:
            result[4*j+i][col] = sign
    return result


W = gate()
FIRST = gate(prep=True)


def pvm(which):
    # All entries are multiplied by two. k=0 prep, k=1 R, k=2 L.
    matrices = [zero() for _ in range(8)]
    for col, (i, j) in enumerate(PAIRS):
        l, x = divmod(i, 2)
        r, y = divmod(j, 2)
        f = r if which == 1 else l
        if which and l == r:
            matrices[4*f][col][col] = 2
            continue
        first_bit = x if which else r
        parity = first_bit ^ y
        for s, v in product(range(2), repeat=2):
            out = (2*l+v, 2*r+(v ^ parity)) if which else (i, 2*v+(v ^ parity))
            matrices[4*f+2*parity+s][4*out[0]+out[1]][col] = (-1)**(s*(v ^ first_bit))
    return matrices


PVMS = [pvm(k) for k in range(3)]


def check_pvm(matrices):
    total = zero()
    for k, a in enumerate(matrices):
        require(a == transpose(a), "non-Hermitian measurement")
        for j, b in enumerate(matrices):
            want = [[2*x for x in row] for row in a] if j == k else zero()
            require(multiply(a, b) == want, "projector product")
        for i, j in PAIRS16:
            total[i][j] += a[i][j]
    require(total == identity(2), "incomplete measurement")


PAIRS16 = list(product(range(N), repeat=2))


def check_emission(w):
    x_left, x_right, zx, xz = zero(), zero(), zero(), zero()
    for col, (i, j) in enumerate(PAIRS):
        x_left[4*(i ^ 1)+j][col] = x_right[4*i+(j ^ 1)][col] = 1
        zx[4*i+(j ^ 1)][col] = (-1)**(i % 2)
        xz[4*(i ^ 1)+j][col] = (-1)**(j % 2)
    for op, want in ((x_left, zx), (x_right, xz)):
        require(multiply(multiply(w, op), transpose(w)) == want,
                "data X fails to deposit Z")


def check_local():
    check_dual(W, 1)
    check_dual(FIRST, 2)
    check_emission(W)
    for k, matrices in enumerate(PVMS):
        check_pvm(matrices)
        flip = 3 if k == 0 else 5  # X_F X_D on right or X_D X_D
        for a in matrices:
            require(sum(a[i ^ flip][i] for i in range(N)) != 0,
                    "absent spreading component")
    print("Local checks passed: 2 dual gates, 3 PVMs, 24 spreading outcomes.")
    negative("ordinary identity gate", lambda: check_dual(identity(), 1))
    negative("unsigned SWAP", lambda: check_emission(gate(signed=False)))
    broken = PVMS[1][:-1]
    negative("truncated bulk PVM", lambda: check_pvm(broken))


# Generic sparse real integer state simulator. No stabilizer or walk rules.
def apply(state, matrix, pos):
    out = defaultdict(int)
    for word, amp in state.items():
        col = 4*word[pos] + word[pos+1]
        for row in range(N):
            value = matrix[row][col]
            if value:
                out[word[:pos]+PAIRS[row]+word[pos+2:]] += value*amp
    return {key: x for key, x in out.items() if x}


def norm(state):
    return sum(x*x for x in state.values())


def refined(state):
    groups = defaultdict(dict)
    for word, amp in state.items():
        groups[tuple(x//2 for x in word)][tuple(x % 2 for x in word)] = amp
    return groups


def pair_rule(flags, mask, schedule):
    # Geometric matching from a separate forward algorithm on the four sites.
    f = list(flags)
    for k, pos in reversed(schedule):
        if k:
            f[pos], f[pos+1] = f[pos+1], f[pos]
    initial = tuple(f)
    links = set()
    for measured, (k, pos) in zip(mask, schedule):
        if k == 0:
            if not measured and f[pos] == 0:
                links.add((pos, pos+1))
            continue
        x, y = pos, pos+1
        f[x], f[y] = f[y], f[x]
        swap = {x: y, y: x}
        links = {tuple(sorted((swap.get(i, i), swap.get(j, j)))) for i, j in links}
        if measured and f[x] != f[y]:
            partners = [z for edge in links if x in edge or y in edge
                        for z in edge if z not in (x, y)]
            links = {edge for edge in links if x not in edge and y not in edge}
            if len(partners) == 2:
                links.add(tuple(sorted(partners)))
            links.add((x, y))
    require(tuple(f) == flags, "label transport")
    return initial, links


def distribution(links, n):
    return [(l, r, sum((l <= i < r) != (l <= j < r) for i, j in links))
            for l in range(n) for r in range(l+1, n+1) if r-l < n]


def gram_matrix(state, l, r):
    rows = defaultdict(list)
    for word, amp in state.items():
        rows[word[:l]+word[r:]].append((word[l:r], amp))
    gram = defaultdict(int)
    for row in rows.values():
        for i, a in row:
            for j, b in row:
                gram[i, j] += a*b
    return gram


def resolved_paths(flags, mask, schedule, revealed):
    # Work backwards from the final ray labels. Build the coarse record's
    # known pieces of the data paths. An unknown measured vertex is a gap.
    n = len(flags)
    depth = len(schedule)-n//2
    adjacency = defaultdict(list)
    rays = list(range(n))
    fixed = set()

    def edge(x, y):
        adjacency[x].append(y)
        adjacency[y].append(x)

    level = depth
    for measured, (k, pos) in reversed(list(zip(mask, schedule))):
        i, j = pos, pos+1
        known = {rays[i], rays[j]} <= revealed
        if not k:
            if known:
                if not measured and flags[rays[i]] == 0:
                    edge((0, i), (0, j))
                else:
                    fixed.update(((0, i), (0, j)))
            continue
        for site in range(n):
            if site not in (i, j):
                edge((level, site), (level-1, site))
        if not measured or known:
            if measured and flags[rays[i]] != flags[rays[j]]:
                edge((level, i), (level, j))
                edge((level-1, i), (level-1, j))
            else:
                edge((level, i), (level-1, j))
                edge((level, j), (level-1, i))
        rays[i], rays[j] = rays[j], rays[i]
        level -= 1
    resolved = set()
    for start in revealed:
        previous, current = None, (depth, start)
        while True:
            nxt = [v for v in adjacency[current] if v != previous]
            if not nxt:
                if current in fixed or (previous is not None and current[0] == depth):
                    resolved.add(start)
                break
            require(len(nxt) == 1, "path branching")
            previous, current = current, nxt[0]
    return resolved


def compare_coarse(state, groups, mask, schedule, revealed):
    known = resolved_paths(next(iter(groups)), mask, schedule, revealed)
    checks = 0
    for l in range(4):
        for r in range(l+1, 5):
            if not set(range(l, r)) <= known:
                continue
            coarse = gram_matrix(state, l, r)
            for flags, data in groups.items():
                embedded = {tuple(2*f+d for f, d in zip(flags, word)): amp
                            for word, amp in data.items()}
                refined_gram = gram_matrix(embedded, l, r)
                wc, wf = norm(state), norm(data)
                require(all(coarse[key]*wf == refined_gram[key]*wc
                            for key in set(coarse) | set(refined_gram)),
                        "coherence changed a resolved interval")
                checks += 1
    return checks


def check_spectrum(state, intervals):
    # Unnormalized reduced Gram matrix satisfies rho^2 = (norm / rank)*rho.
    weight = norm(state)
    for l, r, bits in intervals:
        gram = gram_matrix(state, l, r)
        nz = [(i, j, x) for (i, j), x in gram.items() if x]
        square = defaultdict(int)
        for i, j, x in nz:
            for k, m, y in nz:
                if j == k:
                    square[i, m] += x*y
        require(sum(x for i, j, x in nz if i == j) == weight, "Gram trace")
        require(all(square[key]*(1 << bits) == weight * gram[key]
                    for key in set(gram) | set(square)), "incorrect interval spectrum")


def check_quantum():
    # c=1/3. Unnormalized |0,+> and |0,+> + sqrt(2)|1,0>.
    # Each first gate carries sqrt(2), all projectors carry 2.
    cell = {(x, y): (2 if y == 2 else 1) for x in (0, 1) for y in (0, 1, 2)}
    prepared = apply(cell, FIRST, 0)
    require(prepared == {(0, 0): 2, (1, 1): 2, (2, 0): 4}, "first cell")
    initial = {u+v: a*b for u, a in prepared.items() for v, b in prepared.items()}
    schedule = [(0, 0), (0, 2), (1, 1), (2, 0), (2, 2), (1, 1)]
    weights = defaultdict(int)
    counts = [0, 0, 0, 0, 0]
    geometry = {}

    def visit(state, mask, revealed):
        posn = len(mask)
        if posn == len(schedule):
            counts[0] += 1
            groups = refined(state)
            if len(revealed) == 4:
                require(len(groups) == 1, "flag record not sufficient")
                counts[2] += 1
            if len(groups) > 1:
                counts[3] += 1
                counts[4] += compare_coarse(state, groups, mask, schedule, revealed)
            for flags, data in groups.items():
                counts[1] += 1
                key = (flags, mask)
                if key not in geometry:
                    original, links = pair_rule(flags, mask, schedule)
                    geometry[key] = (original, distribution(links, 4))
                original, intervals = geometry[key]
                weights[mask, original] += norm(data)
                check_spectrum(data, intervals)
            return
        k, pos = schedule[posn]
        if k:
            state = apply(state, W, pos)
            swap = {pos: pos+1, pos+1: pos}
            revealed = {swap.get(i, i) for i in revealed}
        visit({u: 2*x for u, x in state.items()}, mask+(0,), revealed)
        new_revealed = revealed | {pos+(k == 1)}
        mass = 0
        for mat in PVMS[k]:
            projected = apply(state, mat, pos)
            if projected:
                mass += norm(projected)
                visit(projected, mask+(1,), new_revealed)
        require(mass == 4*norm(state), "sum of outcome weights")

    visit(initial, (), set())
    full = norm(initial) * 4**len(schedule)
    for mask in product(range(2), repeat=len(schedule)):
        for f in product(range(2), repeat=4):
            expected = Q(1)
            for i in (0, 1):
                expected *= Q(1+f[2*i], 3)
                expected *= Q(1, 2) if mask[i] else int(f[2*i+1] == 0)
            require(weights[mask, f] == full * expected, "flag marginal mismatch")
    require(min(counts[2:]) > 0, "missing coherent or resolved cases")
    print("Four sites, 64 masks, %d nonzero records, %d refinements." % tuple(counts[:2]))
    print("All 9 proper interval spectra and Born weights passed per applicable case.")
    print("Records with all flags explicitly read: %d. Coherent records: %d." %
          tuple(counts[2:4]))
    print("Exact reduced-state comparisons with coherent exterior flags: %d." % counts[4])


# Independent computation on the actual infinite brickwork truncated by distance.
# Choose bottom cells lazily, including the joint link/label law in each cell.
def brick_returns(p, c, t, cap, direction):
    cells = {}
    mass = defaultdict(Q)
    options = defaultdict(Q)
    for measured, lminus, rminus in product(range(2), repeat=3):
        prob = (p if measured else 1-p)*(1-c if lminus else c)
        prob *= Q(1, 2) if measured else int(not rminus)
        if prob:
            options[lminus, rminus, not (measured or lminus)] += prob
    require(sum(options.values()) == 1, "cell probabilities")

    def trace(x, k, down, distance, bottom, prob):
        if not prob:
            return
        if k == t+1:
            mass[bottom, distance] += prob
            return
        if distance >= cap:
            return
        if k == 0:
            if cells[x//2][2]:
                require(not bottom, "two bottom links")
                trace(x+direction, 1, False, distance+1, True, prob)
            return
        left = min(x, x+direction)
        require((left-k) % 2 == 0, "unaligned vertex")
        i = (left-k)//2
        j = i+k
        for label in (i, j):
            if label not in cells:
                for val, weight in options.items():
                    cells[label] = val
                    trace(x, k, down, distance, bottom, prob*weight)
                del cells[label]
                return
        diff = cells[i][1] != cells[j][0]
        for coin, weight in ((False, 1-p), (True, p)) if diff else ((False, 1),):
            next_down = down != coin
            trace(x+direction, k+(-1 if next_down else 1), next_down,
                  distance+1, bottom, prob*weight)
    trace(1+t if direction == -1 else -t, t, True, 0, False, Q(1))
    return mass


def walk_exits(alpha, beta, t, cap):
    top, base = defaultdict(Q), defaultdict(Q)
    current = {(0, 1): Q(1)}
    for step in range(1, cap+1):
        new = defaultdict(Q)
        for (h, sign), prob in current.items():
            turn = alpha if sign == 1 else beta
            for s, weight in ((sign, 1-turn), (-sign, turn)):
                height = h+s
                if height == -1:
                    top[step] += prob*weight
                elif height == t:
                    base[step] += prob*weight
                else:
                    new[height, s] += prob*weight
        current = new
    require(sum(top.values())+sum(base.values())+sum(current.values()) == 1,
            "lost walk probability")
    return top, base


def check_geometry():
    tested = 0
    c, cap = Q(1, 3), 7
    for p in (Q(1, 3), Q(2, 3), Q(5, 6), Q(1)):
        a, b = 1-p/2, 1-c
        for t in (1, 2, 3):
            rtop, rbase = walk_exits(p*b, p*a, t, cap)
            ltop, lbase = walk_exits(p*(1-a), p*c, t, cap)
            rneg, _ = walk_exits(p*c, p*(1-a), t, cap)
            lneg, _ = walk_exits(p*a, p*b, t, cap)
            for direction in (-1, 1):
                obs = brick_returns(p, c, t, cap, direction)
                for d in range(1, cap+1):
                    upper = (a*rtop[d]+(1-a)*rneg[d] if direction == -1
                             else c*ltop[d]+b*lneg[d])
                    via = c*(1-p)*sum(rbase[i]*lbase[d-1-i] for i in range(1, d-1))
                    require(obs[False, d] == upper, "direct path weight")
                    require(obs[True, d] == via, "bottom path weight")
                    tested += 2
    print("Direct brickwork enumeration passed: %d top and bottom weights." % tested)


def strip_hit(alpha, beta, t):
    # Independent rational linear solve for the absorbing Markov chain.
    size = 2*t
    rows = [[Q(int(i == j)) for j in range(size+1)] for i in range(size)]
    for idx, row in enumerate(rows):
        h, up = divmod(idx, 2)
        p_down = beta if up else 1-alpha
        if h == t-1:
            row[-1] = p_down
        else:
            row[2*(h+1)] -= p_down
        if h:
            row[2*(h-1)+1] -= 1-p_down
    for i in range(size):
        pivot = rows[i][i]
        require(pivot != 0, "singular pivot")
        rows[i] = [x/pivot for x in rows[i]]
        for j in range(size):
            if i != j and rows[j][i]:
                multiple = rows[j][i]
                rows[j] = [x-multiple*y for x, y in zip(rows[j], rows[i])]
    return rows[0][-1]


def check_strip():
    tests = 0
    for c in (Q(1, 4), Q(1, 3), Q(2, 5)):
        for p in (c, 2*c, Q(1, 2)+c, Q(1)):
            for u, v in ((1-p/2, 1-c), (c, p/2)):
                alpha, beta = p*v, p*u
                ratio = (1-beta)/(1-alpha)
                previous = Q(1)
                for t in (1, 2, 3, 5, 8):
                    calc = 1/(1+alpha/(1-alpha)*sum(ratio**j for j in range(t)))
                    require(strip_hit(alpha, beta, t) == calc, "strip hitting law")
                    require(previous > calc > max(0, 1-v/u), "strip hitting bounds")
                    if p == 2*c:
                        require(calc == (1-alpha)/(1-alpha+t*alpha), "critical strip law")
                    tests += 1
                    previous = calc
    print("Absorbing-chain rational solves passed: %d strip probabilities." % tests)


def half_line_series(alpha, beta, nmax):
    coefficients = [alpha]
    K = 1-alpha-beta
    for n in range(1, nmax+1):
        coefficients.append(K*coefficients[-1] +
                            beta*sum(coefficients[i]*coefficients[n-1-i]
                                     for i in range(n)))
    return coefficients


def integral_moment(alpha, beta, n):
    # Center M=A+B, radius 2*sqrt(A*B). The normalized semicircle has
    # centered even moments Catalan(j)*(A*B)**j, odd moments zero.
    if not n:
        return alpha
    A, B = (1-alpha)*(1-beta), alpha*beta
    return alpha*A*sum(comb(n-1, 2*j)*(comb(2*j, j)//(j+1))*(A*B)**j *
                       (A+B)**(n-1-2*j) for j in range((n-1)//2+1))


def check_series():
    tested = 0
    nmax = 24
    for c in (Q(1, 4), Q(1, 3), Q(2, 5)):
        for p in (c, 2*c, Q(1, 2)+c, Q(1)):
            a, b = 1-p/2, 1-c
            g = [Q(0)]*(nmax+1)
            escapes = []
            for u, v in ((a, b), (c, 1-a)):
                alpha, beta = p*v, p*u
                top, _ = walk_exits(alpha, beta, nmax+2, 2*nmax+1)
                f = half_line_series(alpha, beta, nmax)
                rev = half_line_series(beta, alpha, nmax)
                for n, value in enumerate(f):
                    require(value == top[2*n+1] == integral_moment(alpha, beta, n),
                            "series, step enumeration and integral disagree")
                    require(u*value == v*rev[n], "reversal identity")
                    g[n] += u*value
                    tested += 1
                escape = max(Q(0), 1-v/u)
                escapes.append(escape)
                F = 1-escape
                require(sum(f) <= F and
                        F == alpha+(1-alpha-beta)*F+beta*F*F, "bad return mass")
                if p == 2*c:
                    require(alpha == beta and 0 < alpha < 1, "wrong critical rate")
                if p > 2*c:
                    mean_n = (1-alpha)/(alpha-beta)
                    require(sum(i*x for i, x in enumerate(f)) <= mean_n,
                            "area saturation inconsistent")
            density = c*(1-p)*escapes[0]*escapes[1]
            require(density == (1-p)*max(0, c-p/2)**2/a, "entropy density")
            require((density > 0) == (p < 2*c), "phase sign")
            # Lump the entire remaining direct-return tail beyond the cutoff.
            tail = min(a, b)+min(c, 1-a)-sum(g)
            S = [r*(density+tail)+sum(min(r, 2*i+1)*x for i, x in enumerate(g))
                 for r in range(2*nmax+3)]
            for r in range(1, len(S)-1):
                require(2*S[r]-S[r-1]-S[r+1] == (g[r//2] if r % 2 else 0),
                        "entropy curvature")
    print("Series, moments, reversal and step enumeration passed: %d coefficients." % tested)
    print("Density and curvature checks passed for c=1/4, 1/3, 2/5 on both sides and at pc.")


if __name__ == "__main__":
    check_local()
    check_quantum()
    check_geometry()
    check_strip()
    check_series()
    print("All exact finite checks passed.")
