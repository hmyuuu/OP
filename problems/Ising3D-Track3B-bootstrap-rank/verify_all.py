"""Offline finite-graph checks for the block 7 manuscript. Python 3.9+."""
import os
import sys

if sys.flags.optimize or not __debug__:
    raise SystemExit("REFUSED: optimized Python (-O or -OO) is unsupported")
for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[variable] = "1"

from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product

if sys.version_info < (3, 9):
    raise SystemExit("Python 3.9 or later is required")
if len(sys.argv) != 1:
    raise SystemExit("This verifier takes no arguments")


class Failed(Exception):
    pass


def check(ok, label):
    if not ok:
        raise Failed(label)


failures_seen = []


def reject(name, actual, wrong):
    # Run the same rejecting predicate on a falsified claim. No catch-all.
    try:
        check(actual == wrong, name)
    except Failed as exc:
        if str(exc) != name:
            raise
        failures_seen.append(name)
        print("REJECTED", name)
        return
    raise Failed("negative control escaped: " + name)


def size(x):
    return bin(x).count("1")


def bits(x):
    while x:
        b = x & -x
        yield b
        x ^= b


def submasks(x):
    y = x
    while True:
        yield y
        if not y:
            break
        y = (y - 1) & x


def parity_sum(masks):
    ans = 0
    for m in masks:
        ans ^= m
    return ans


def spin(n, edges, fixed=0):
    # exp(beta) = 2. Spin weights in units of 1/2. A set bit is minus.
    vals = [0] * (1 << n)
    for cfg in submasks(((1 << n) - 1) ^ fixed):
        vals[cfg] = 4 ** sum(size(e & cfg) != 1 for e in edges)
    # Walsh transformation computes every unnormalized spin moment.
    for i in range(n):
        b = 1 << i
        for j in range(1 << n):
            if not (b & j):
                lo, hi = vals[j], vals[j + b]
                vals[j], vals[j + b] = lo + hi, lo - hi
    return vals


class Graph:
    def __init__(self, n, pairs):
        self.n = n
        self.edges = tuple((1 << i) | (1 << j) for i, j in pairs)
        check(all(size(e) == 2 and e < (1 << n) for e in self.edges), "edge")
        self.m = len(self.edges)
        self.all = (1 << self.m) - 1
        self.edge = {1 << i: e for i, e in enumerate(self.edges)}
        self.sources = [parity_sum(self.edge[b] for b in bits(p))
                        for p in range(1 << self.m)]
        self.blocks = [self.components(p) for p in range(1 << self.m)]
        self.spins = spin(n, self.edges)
        # Three support states on an edge have weights 4,3,1
        # for zero, odd, positive even, in units of 1/4.
        self.curr = defaultdict(lambda: defaultdict(int))
        for p, sources in enumerate(self.sources):
            for positive_even in submasks(self.all ^ p):
                occupied = p | positive_even
                self.curr[sources][occupied] += 3**size(p) * 4**(self.m-size(occupied))
        self.z = sum(self.curr[0].values())
        for a, value in enumerate(self.spins):
            check(sum(self.curr[a].values()) * self.spins[0] == value * self.z,
                  "independent spin and current moments")

    def components(self, p):
        parts = [1 << j for j in range(self.n)]
        for b in bits(p):
            e = self.edge[b]
            joined = sum(u for u in parts if u & e)
            parts = [u for u in parts if not (u & e)] + [joined]
        return tuple(sorted(parts))

    def union(self, a, b):
        out = defaultdict(int)
        for x, v in self.curr[a].items():
            for y, w in self.curr[b].items():
                out[x | y] += v*w
        return out

    def ht(self, D, a):
        return sum(3**size(p) * 5**size(D ^ p) for p in submasks(D)
                   if self.sources[p] == a)


def verify_switch_and_toggle():
    g = Graph(4, [(0,1), (1,3), (2,3), (0,2)])
    all_even = [s for s in range(16) if size(s) % 2 == 0]
    union = {(s,t):g.union(s,t) for s in all_even for t in all_even}
    count = 0
    for (s,t), table in union.items():
        for z in all_even:
            other = union[s ^ z, t ^ z]
            for p in range(g.all+1):
                if all(size(c & z) % 2 == 0 for c in g.blocks[p]):
                    check(table.get(p,0) == other.get(p,0), "switch at fixed support")
                    count += 1
    reject("switching disconnected endpoints", union[0,0][0], union[3,3].get(0,0))

    # Enumerate the independent bits including those on initially odd edges.
    # The product weights in units 1/20 have denominator 5^m relative to curr.
    toggles = 0
    witness = None
    for old in all_even:
        for T in range(g.all+1):
            target = g.curr[old ^ g.sources[T]]
            changed, stale = defaultdict(Q), defaultdict(Q)
            for p in range(g.all+1):
                if g.sources[p] != old:
                    continue
                w = Q(3,5)**(size(T)-2*size(p & T))
                base = 3**size(p) * 5**(g.m-size(p))
                for aux in range(g.all+1):
                    mass = base * w * 4**(g.m-size(aux)) / 5**g.m
                    changed[(p ^ T) | aux] += mass
                    stale[p | aux] += mass
            check(changed == target, "toggle with independent support bits")
            if stale != target:
                witness = (target, stale)
            toggles += 1
    check(witness is not None, "stale-support witness")
    reject("reading support before the parity change", *witness)
    print("PASS support switching equalities", count, "full toggle laws", toggles)


def verify_covariances():
    # Two P4 faces and all four joining edges of a cubic cell.
    # Each face follows a path around its plaquette.
    g = Graph(8, [(i,i+1) for i in (0,1,2,4,5,6)] + [(i,i+4) for i in range(4)])
    wrong_k = wrong_multiplicity = None
    cases = 0
    largest_k = 0
    for A in range(1,16):
        if size(A) % 2:
            continue
        for b in range(1,16):
            if size(b) % 2:
                continue
            B = b << 4
            target = Q(g.spins[A|B]*g.spins[0] - g.spins[A]*g.spins[B],
                       g.spins[0]**2)
            total = 0
            half = 0
            no_sizes = 0
            for i in bits(A):
                for j in bits(B):
                    for support, wt in g.union((A|B) ^ i ^ j, i | j).items():
                        cs = g.blocks[support]
                        c = next(c for c in cs if c & i)
                        check(c & j, "marked sources connected")
                        if size(c & A) % 2 == 0:
                            continue
                        k = sum(size(z & A) % 2 for z in cs)
                        largest_k = max(largest_k,k)
                        check(k >= 2 and not k % 2, "number of odd components")
                        mult = size(c & A)*size(c & B)
                        total += Q(wt, k*mult)
                        half += Q(wt, 2*mult)
                        no_sizes += Q(wt,k)
            check(total / g.z**2 == target, "marked expansion against spin covariance")
            if total != half:
                wrong_k = (total,half)
            if total != no_sizes:
                wrong_multiplicity = (total,no_sizes)
            cases += 1
    check(largest_k == 4 and wrong_k and wrong_multiplicity, "counterexample coverage")
    reject("premature replacement of k by two", *wrong_k)
    reject("dropping within-component multiplicities", *wrong_multiplicity)
    print("PASS exact marked covariances", cases, "maximum k", largest_k,
          "spin states", 2**g.n, "current states", 3**g.m)


def verify_wiring():
    # A two-row ladder, marked boundary is the right column.
    edges = [(0,1),(1,2),(3,4),(4,5),(0,3),(1,4),(2,5)]
    fixed = (1 << 2) | (1 << 5)
    masks = 0
    wrong = None
    for keep in range(1 << len(edges)):
        g = Graph(6, [e for j,e in enumerate(edges) if keep & (1<<j)])
        u = g.union(0,0)
        hit = Q(sum(w for s,w in u.items() if any(c & 1 and c & fixed
                                                  for c in g.blocks[s])), g.z**2)
        bound = spin(6,g.edges,fixed)
        m = Q(bound[1],bound[0])
        check(hit <= m*m, "wiring comparison")
        for v in (1 << 2,1 << 5):
            single = Q(sum(w for s,w in u.items() if any(c & 1 and c & v
                                                         for c in g.blocks[s])),g.z**2)
            check(single == Q(g.spins[1|v],g.spins[0])**2, "squared spin connectivity")
            if hit > single:
                wrong = (hit <= single,True)
        masks += 1
    check(wrong, "unwired witness")
    reject("one unwired boundary site bounds the union", *wrong)
    print("PASS wired comparison on every ladder deletion", masks)



def verify_trails():
    g = Graph(6, [(0,1),(1,2),(3,4),(4,5),(0,3),(1,4),(2,5)])
    # Restricting the order of unpaired sources to U realizes the prefix rule.
    def explore(p, U):
        rem = g.sources[p]
        tested = 0
        pair_list = []
        while rem & U:
            start = (rem & U) & -(rem & U)
            v = start
            steps = []
            while True:
                b = next((b for b in bits(g.all ^ tested) if g.edge[b] & v), 0)
                check(b, "trail stuck")
                tested |= b
                if b & p:
                    v ^= g.edge[b]
                    steps.append(b)
                    if v != start and v & rem:
                        break
            if not (v & U):
                return None
            pair_list.append((start,v,tuple(steps)))
            rem ^= start | v
        return tested, p & tested, tuple(pair_list)

    ht = lru_cache(None)(g.ht)
    histories = defaultdict(int)
    pair_weights = defaultdict(int)
    for p, S in enumerate(g.sources):
        weight = 3**size(p)*5**size(g.all ^ p)
        for U in submasks(S):
            if not U or size(U) % 2:
                continue
            h = explore(p,U)
            if h is None:
                continue
            histories[S,U,h] += weight
            if U == S:
                pairs = tuple((a,b) for a,b,_ in h[2])
                pair_weights[S,pairs] += weight
    for (S,U,h),weight in histories.items():
        J,O,_ = h
        prefix = 3**size(O)*5**size(J ^ O)
        check(weight == prefix*ht(g.all ^ J,S ^ U), "tested edge factorization")
        check(histories.get((U,U,h),0) == prefix*ht(g.all ^ J,0),
              "prefix reused under U-only sources")
    for (S,pairs),w in pair_weights.items():
        bound = Q(1)
        for a,b in pairs:
            bound *= Q(g.spins[a | b],g.spins[0])
        check(Q(w,ht(g.all,0)) <= bound, "pairing upper bound")
    reject("dropping inspected zero edges from prefix",
           all(weight == 3**size(h[1])*ht(g.all ^ h[0],S ^ U)
               for (S,U,h),weight in histories.items()), True)
    print("PASS trail prefix identities", len(histories), "pairing bounds", len(pair_weights))


def partitions(items):
    if not items:
        yield ()
        return
    head = items[0]
    for p in partitions(items[1:]):
        yield ((head,),)+p
        for j in range(len(p)):
            yield p[:j]+((head,)+p[j],)+p[j+1:]


def groupings(n, types):
    # Marks are 0..n-1, with mark 0 in color two. Channels have negative IDs.
    marks = tuple(range(n))
    flux = {i:1 if i else 2 for i in marks}
    flux.update({-1-i:z for i,z in enumerate(types)})
    for groups in partitions(tuple(flux)):
        if all(parity_sum(flux[a] for a in c) == 0 for c in groups):
            yield groups


def compare_groups(left,right):
    # Glue only shared channels. Relabel the right marks so they stay distinct.
    parts = list(map(set,left))
    for c in right:
        add = {a+100 if a >= 0 else a for a in c}
        merged = set(add)
        for b in parts:
            if add & b:
                merged.update(b)
        parts = [b for b in parts if not b & add]+[merged]
    marks = next(p for p in parts if 0 in p)
    check(100 in marks, "shared marked channel")
    nl = lambda p: sum(0 <= a < 100 for a in p)
    nr = lambda p: sum(a >= 100 for a in p)
    k = sum(nl(p) % 2 for p in parts)
    exact = Q(1,k*nl(marks)*nr(marks)) if nl(marks) % 2 else Q(0)
    def side(groups):
        count = sum(a >= 0 for a in next(p for p in groups if 0 in p))
        return Q(count % 2,count)
    return exact,side(left)*side(right)/2


def verify_gluing():
    tested = 0
    witness = None
    for types in ((3,), (1,2), (1,2,0)):
        sides = [g for n in (2,4,6) for g in groupings(n,types)]
        check(sides, "nonempty group cases")
        for a in sides:
            for b in sides:
                actual, local = compare_groups(a,b)
                if len(types) == 3:
                    if actual != local:
                        witness = actual,local
                        break
                else:
                    check(actual == local, "gluing formula")
                    if types == (3,):
                        check(not actual, "11 component")
                    tested += 1
            if witness:
                break
    check(witness, "zero-type bridge witness")
    reject("allowing a shared zero-type bridge", *witness)
    # Every distinct local class of two globally linked ports changes parity.
    count = 0
    for labels in product(range(4),repeat=4):
        for group in (1,5,9,13):  # contains port 0, excludes port 1
            for color in (1,2):
                if parity_sum(labels) & color:
                    continue
                after = (labels[0]^3,labels[1]^3,*labels[2:])
                check(parity_sum(labels) == parity_sum(after), "global flux")
                before_cls, after_cls = (parity_sum(v[i] for i in range(4)
                                                    if (1<<i) & group) for v in (labels,after))
                check((before_cls ^ after_cls) & color, "patch parity changes")
                count += 1
    print("PASS contracted endpoint gluings", tested, "local parity switches", count)


def verify_cluster_removal():
    # Ports 0,1,2 on the left and 3,4,5 on the right. The target component
    # contains port 0. Count both pairs of source patterns and all supports.
    g = Graph(6,[(0,1),(1,2),(3,4),(4,5),(0,3),(1,4),(2,5)])
    L,R = 7,56
    sets = [a for a in range(64) if size(a&L)%2 and size(a&R)%2]
    cross = max(Q(g.spins[i|j],g.spins[0]) for i in bits(L) for j in bits(R))
    # Here use the maximum over all odd-on-each-side moments instead of K_R*g.
    cap = max(Q(g.spins[a],g.spins[0]) for a in sets)
    check(cross <= cap <= 1, "finite source cap")
    @lru_cache(None)
    def removed(C,S):
        mask = sum(b for b,e in g.edge.items() if not C & e)
        return Q(g.ht(mask,S),g.ht(mask,0))

    @lru_cache(None)
    def cluster(a,b):
        vals = defaultdict(int)
        for occ,mass in g.union(a,b).items():
            comp = next(p for p in g.blocks[occ] if p & 1)
            vals[comp] += mass
        return vals

    count = 0
    for a,b in product(sets,repeat=2):
        for C,mass in cluster(a,b).items():
            if not C & R or any(size(c & C & side)%2 for c in (a,b) for side in (L,R)):
                continue
            source_only = cluster(a&C,b&C).get(C,0)
            check(mass == source_only*removed(C,a & ~C)*removed(C,b & ~C),
                  "cluster factorization")
            check(mass <= cap*cap*source_only, "zero-type crossing estimate")
            count += 1
    check(count, "nonempty cluster-removal tests")
    print("PASS zero-type cluster removal identities", count)



def verify_bond_reduction():
    g = Graph(8, [(i,i+1) for i in (0,1,2,4,5,6)] + [(i,i+4) for i in range(4)])
    def states(src):
        for p, s in enumerate(g.sources):
            if s == src:
                for e in submasks(g.all ^ p):
                    yield p,p | e

    def route(a,b):
        i,j = sorted((size(a-1), size(b-1)))
        check(i//4 == j//4, "local path endpoints")
        return sum(1 << (k-k//4) for k in range(i,j))

    tested = reductions = added = 0
    for A,B in ((15,240),(15,48),(9,144),(9,240)):
        for (p,m),(q,n) in product(states((A|B)^17),states(17)):
            support = m | n
            cs = g.blocks[support]
            second = next(c for c in cs if c & 1)
            odd = [c for c in cs if size(A & c)%2]
            if len(odd) != 2 or second not in odd:
                continue
            first = next(c for c in odd if c != second)
            local = g.blocks[support & 63]
            if any(c & side and (c & side) not in local for c in cs for side in (15,240)):
                continue
            t1 = t2 = s1 = s2 = new_edges = 0
            for side,marks,i in ((15,A,1),(240,B,16)):
                for c in cs:
                    points = list(bits((marks ^ i) & c))
                    if c == first:
                        check(size((marks ^ i) & c)%2 == 1, "first color parity")
                        a = points.pop()
                    check(len(points)%2 == 0, "remaining local pairs")
                    while points:
                        path = route(points.pop(),points.pop())
                        check(not (path & ~support), "internal path")
                        t1 ^= path
                        reductions += 1
                step = 1 if a < i else -1
                v = a
                while not (v & second):
                    u,v = v, (v<<1 if step == 1 else v>>1)
                prefix = route(a,u)
                new_edges |= prefix
                t1 ^= prefix
                path = route(i,v)
                check(not (path & ~support), "second group path")
                t2 ^= path
                s1 |= u
                s2 |= v
                check((u|v) in g.edges and (u|v) & side == (u|v), "adjacent marks")
            # A toggle retains occupied edges and sets a newly toggled zero to odd.
            # Paths are applied in the specified order, even if toggled twice.
            m1 = m | (t1 & support) | new_edges
            n1 = n | t2
            p1,q1 = p ^ t1,q ^ t2
            check((p1 & ~m1) == (q1 & ~n1) == 0, "occupancy retained")
            check(g.sources[p1] == s1 and g.sources[q1] == s2, "bond sources")
            out = g.blocks[m1|n1]
            check(any(c & s1 == s1 and not c & s2 for c in out), "first output")
            check(any(c & s2 == s2 and not c & s1 for c in out), "second output")
            tested += 1
            added += bool(new_edges & ~support)
            # Deliberately force the final step of the first path across the cut.
            wrong = g.blocks[m1 | n1 | route(s1 & 15,s2 & 15)]
            damaged = any(c & s1 and c & s2 for c in wrong)
            check(damaged, "destructive last step")
    check(tested and reductions and added, "bond reduction coverage")
    reject("extending the first path into the second component", damaged, False)
    print("PASS local reduction to adjacent bonds", tested, "with added edges", added)


if __name__ == "__main__":
    print("Block 7 | exact finite checks | exp(beta) = 2 | one thread")
    verify_switch_and_toggle()
    verify_covariances()
    verify_wiring()
    verify_trails()
    verify_gluing()
    verify_cluster_removal()
    verify_bond_reduction()
    check(len(failures_seen) == 8, "negative control count")
    print("PASS all finite checks;", len(failures_seen), "negative controls rejected")
    print("Scope: finite identities only. No extrapolation or critical data.")

