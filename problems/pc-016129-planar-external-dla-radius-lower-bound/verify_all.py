"""Exact finite checks for PC-016129. No input files, randomness or network."""
from fractions import Fraction as F
from itertools import product
from collections import deque


class Failure(Exception):
    pass


def require(ok, reason):
    if not ok:
        raise Failure(reason)


def score(t):
    return 0 if t == 0 else t - 2


def drift_row(ts, price=10, lose_bonus=False):
    """Minimize the ledger change using the other t-1 fresh sites at cost 3."""
    b = len(ts)
    result = []
    for i, t in enumerate(ts):
        others = ts[:i] + ts[i+1:]
        d = 8*t - price - score(t) + score(4-b) - 3*(t-1)
        d += sum(score(j-1)-score(j) for j in others)
        if lose_bonus:
            d -= 2*others.count(1)
        result.append(d)
    return result


def check_row(ts, price=10, biased=False, lose_bonus=False):
    ds = drift_row(ts, price, lose_bonus)
    if biased:
        require(min(ds) >= 0, 'biased last step')
    require(sum(ds) >= 0, 'mean drift')
    b = len(ts)
    q = ts.count(1)
    require(sum(ds) == 2*(3-b)*(b-q) + 4*ts.count(3), 'drift identity')


def drift_checks():
    # A surviving old site may lose several fresh neighbors simultaneously.
    for t in range(1, 4):
        for r in range(1, t+1):
            diff = score(t-r)-score(t)
            require(diff >= -r + 2*(t == 1), 'joint loss')
            require(abs(diff) <= r, 'absolute loss')
    for b in range(1, 5):
        require(score(4-b)-(b-1) >= -3, 'cost of other fresh site')
    rows = 0
    for b in range(1, 4):
        for ts in product((1, 2, 3), repeat=b):
            check_row(ts)
            rows += 1
    # Check the same computation without relaxing any simultaneous loss.
    # Index the <= 9 old competitors by their nonempty incidence masks.
    # Multiple sites of one type can be treated together by dynamic programming.
    cases = 0
    for t in (1, 2, 3):
        zero = (0,)*t
        # key = counts at each fresh site and number of sole-choice competitors
        # at the distinguished predecessor. Value = smallest sum of old changes.
        layer = {(zero, 0): 0}
        for _ in range(3*t+1):
            nxt = {}
            for (counts, sole), cost in layer.items():
                if counts[0] < 3:
                    exact = 8*t-10-score(t)+cost+sum(score(3-n) for n in counts)
                    bound = 4*t-2-2*(counts[0]+1)+2*sole
                    require(bound <= exact <= 48, 'incidence minimum')
                    cases += 1
                for mask in product((0, 1), repeat=t):
                    r = sum(mask)
                    if r == 0:
                        continue
                    sums = tuple(c+m for c, m in zip(counts, mask))
                    if max(sums) > 3:
                        continue
                    for old in range(r, 4):
                        state = sums, sole + (mask[0] and old == 1)
                        val = cost + score(old-r)-score(old)
                        nxt[state] = min(nxt.get(state, 100), val)
            layer = nxt
    require(10+3*8+1+3+9 <= 48, 'bounded changes')
    require(48+F(4, 3) <= 50, 'localization')
    require((8-F(4, 3))/10 == F(2, 3), 'fresh deduction')
    print('PASS drift:', rows, 'last-step lists,', cases, 'incidence minima')


def spectral_checks(rate=648):
    # All estimates use pi^2 < 10, e < 4 and e > 2.
    require(F(5, 2*4**2) <= F(1, 2), 'first eigenvalue')
    require(F(rate, 2*9**2) >= 4, 'gap exponent')
    require(2*5*rate <= 6480, 'ground-state exponential')
    require(F(8, 9**3) >= F(1, 128), 'normalized eigenfunction')
    # p^2 <= 4^(p-1), p^2-1 >= 3(p-1) for p >= 2.
    r = F(4, 2**12)
    require((1/(1-r))**2 - 1 < F(1, 2), 'tail of excited states')
    require(6480 + 14 + 1 <= 6500, 'rectangle bound')
    require(4*6500 + 2*32 + 7 <= 26100 and 4*6+2 == 26,
            'redirection bound')
    require(F(60*26, 4000) < F(1, 2), 'growing core exponent')
    print('PASS spectral and asymptotic constants (rational inequalities)')


def nearby(z):
    x, y = z
    return ((x+1,y), (x-1,y), (x,y+1), (x,y-1))


def rect(x0, x1, y0, y1):
    return set(product(range(x0, x1+1), range(y0, y1+1)))


def expand(s):
    return s | {z for u in s for z in nearby(u)}


def reach(start, allow, steps=None):
    reached = set(start)
    queue = deque((z, 0) for z in start)
    while queue:
        z, dist = queue.popleft()
        if steps is not None and dist >= steps:
            continue
        for w in nearby(z):
            if w in allow and w not in reached:
                reached.add(w)
                queue.append((w, dist+1))
    return reached


def arch(k, stop=3):
    a, b, h = 2*k, 6*k, 6*k
    return ([(a,j) for j in range(1,h+1)] +
            [(i,h) for i in range(a+1,b+1)] +
            [(b,j) for j in range(h-1,stop-1,-1)])


def rooms(k):
    n, a, b, h = 8*k, 2*k, 6*k, 6*k
    boxes = ((2,a-2,2,n-2), (2,n-2,h+2,n-2),
             (b+2,n-2,2,n-2), (a+2,b-2,2,h-2))
    for x, X, y, Y in boxes:
        require(k <= X-x+1 <= n and k <= Y-y+1 <= n, 'room size')
    return [rect(*z) for z in boxes]


def basics(k):
    n = 8*k
    Q = rect(0,n,0,n)
    corners = set(product((0,n), repeat=2))
    P = Q - corners
    I = rect(1,n-1,1,n-1)
    D = rect(2,n-2,2,n-2)
    G = rect(-1,n+1,-1,n+1)
    C = rect(3*k,5*k,3*k,5*k)
    return Q, P, I, D, G, C


def final_check(k, stop=3):
    n = 8*k
    Q, P, I, D, G, C = basics(k)
    A = rect(1,n-1,0,0) | set(arch(k, stop))
    B = expand(A)
    require(not C & B, 'core clearance')
    require(not (reach(C, G-B) & (G-Q)), 'unsealed arch')


def access_route(k, z, skip_adjustment=False):
    """Follow the explicit paths of Section 4.2 from outside the four rooms."""
    i, j = z
    a, b, h = 2*k, 6*k, 6*k
    if j >= h:
        return [(i, y) for y in range(j+1,h+3)]
    if j <= h-2:
        col = a if abs(i-a) <= 1 else b
        sign = 1 if i >= col else -1
        return [(x,j) for x in range(i+sign,col+3*sign,sign)]
    if i < a or i > b:
        return [(i+(-1 if i < a else 1),j)]
    col = i if skip_adjustment else max(i,a+2)
    steps = [(x,j) for x in range(i+1,col+1)]
    steps.append((col,j-1))
    if col == b-1:
        steps.append((b-2,j-1))
    elif col == b:
        steps.extend((x,j-1) for x in range(b+1,b+3))
    return steps


def room_tests(k, bridge_y=2, skip_adjustment=False):
    n = 8*k
    Q, P, I, D, G, C = basics(k)
    L, T, R, M = rooms(k)
    union = L | T | R | M
    routes = {z: access_route(k,z,skip_adjustment) for z in D-union}
    require(L & T and R & T, 'overlaps')
    bridge = rect(6*k-2,6*k+2,bridge_y,bridge_y)
    require(bridge & R and bridge & M, 'bridge endpoints')
    anchor = rect(1,n-1,0,0)
    for x in arch(k):
        B = expand(anchor)
        free = D - B
        require(bridge <= free, 'blocked bridge')
        require(union <= free, 'blocked room')
        for z in free-union:
            steps = routes[z]
            require(len(steps) <= 3 and steps[-1] in union and set(steps) <= free,
                    'invalid approach to room')
            require(all(w in nearby(u) for u,w in zip([z]+steps,steps)),
                    'approach discontinuity')
        require(x in B-anchor and set(nearby(x)) & free, 'target access')
        require(not (C & B), 'early core contact')
        anchor.add(x)
    final_check(k)
    return len(arch(k))


def outer_tests(k):
    n = 8*k
    Q, P, I, D, G, C = basics(k)
    count = 0
    # An exterior site can remove a side vertex from the free set, but
    # cannot change I's clearance. Test maximal side availability.
    rim = I-D
    perimeter = P-I
    for lo in range(1, n):
        for hi in range(lo, n):
            A = rect(lo,hi,0,0)
            B = expand(A)
            free_rim = rim-B
            near = {z for z in free_rim if any(u in D for u in nearby(z))}
            access = reach(near, free_rim, 1)
            require(access == free_rim, 'inner margin')
            if len(A) != n-1:
                x = (lo-1, 0) if lo > 1 else (hi+1, 0)
                require((x[0],1) in access, 'base target')
            for v in perimeter-B:
                if not set(nearby(v)) & access:
                    require(set(nearby(v)) & (Q-P) & (expand(A)-A),
                            'no free entry or corner diversion')
            count += 1
    # During the arch, check again for side obstructions and inward parents.
    A = rect(1,n-1,0,0)
    for step in arch(k):
        free = Q-expand(A)
        access = reach(D & free, I & free, 2)
        require(access == I & free, 'margin during arch')
        for v in (P-I) & free:
            if not set(nearby(v)) & access:
                require(set(nearby(v)) & (Q-P) & (expand(A)-A),
                        'arch corner diversion')
        for x in P-I-A:
            require(not (set(nearby(x)) & I & A), 'inward parent')
        A.add(step)
    # Explicit detours up to dihedral symmetry. The endpoint borders
    # the parent. Earlier absorption on these routes is harmless too.
    detours = [((2,0), [(1,-1),(2,-1)]),
               ((1,-1), [(0,0),(0,-1)]),
               ((2,0), [(0,0),(0,-1),(1,-1),(2,-1)])]
    for parent, route in detours:
        require(set(route) <= G-P and len(route) <= 4, 'unsafe diversion')
        require(all(w in nearby(z) for z,w in zip(route,route[1:])),
                'detour discontinuity')
        require(route[-1] in nearby(parent), 'detour endpoint')
    return count


def tape(k, budget=60):
    n = 8*k
    full = (n+3)**2 - (n+1)**2 + 4 + (n-1) + (16*k-3)
    require(full == 56*k+8 and full <= budget*k, 'insufficient tape')
    require(n+3 <= 9*k, 'predecessor union bound')


def reject(label, func, expected):
    try:
        func()
    except Failure as exc:
        require(str(exc) == expected, 'unexpected negative-control failure')
        print('REJECT', label, '-', str(exc))
        return
    raise Failure('mutation survived: '+label)


def main():
    drift_checks()
    spectral_checks()
    for k in (4, 5, 8):
        tape(k)
        stages = room_tests(k)
        bases = outer_tests(k)
        print('PASS geometry k=%d: %d base intervals, %d arch prefixes, sealed core'
              % (k, bases, stages))
    reject('increased attachment price', lambda: check_row((1,),11), 'mean drift')
    reject('drop sole-choice bonus', lambda: check_row((1,1,1),lose_bonus=True),
           'mean drift')
    reject('bias among last edges', lambda: check_row((1,2,2),biased=True),
           'biased last step')
    reject('undersized spectral time', lambda: spectral_checks(324), 'gap exponent')
    reject('moved connecting row', lambda: room_tests(4,3), 'blocked bridge')
    reject('omit lateral adjustment', lambda: room_tests(4,skip_adjustment=True),
           'invalid approach to room')
    reject('arch stops a site early', lambda: final_check(4,4), 'unsealed arch')
    reject('short guard tape', lambda: tape(4,56), 'insufficient tape')
    print('PASS all finite checks and 8 negative controls. See proof.md for theorems.')


if __name__ == '__main__':
    main()
