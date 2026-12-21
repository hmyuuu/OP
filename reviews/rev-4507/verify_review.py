#!/usr/bin/env python3
"""Independent integer checks for physics-commons #4507. Python 3.10+.
No network or third-party packages. Python 3.12+ provides a faster math.sumprod.
--pinned-dir checks bytes and trace consistency, never imports submitted code.
--mutate NAME runs a deliberately faulty calculation and should exit nonzero.
"""
import argparse
import hashlib
import json
import math
import operator
import sys
from collections import Counter
from itertools import combinations, combinations_with_replacement as multisets
from itertools import permutations, product
from pathlib import Path


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def check_pin(path):
    require(not (path / 'SHA256SUMS').is_symlink(), 'symlink in pin')
    manifest = (path / 'SHA256SUMS').read_bytes()
    require(digest(manifest) == '66b595d37e7055838b7b2341c10e0258adbdc7f9286898caab5832f07e44a5b5',
            'unexpected manifest for 12ef77969f63ace277d4323d47e055dba0e76ab7')
    data = {}
    for line in manifest.decode().splitlines():
        h, name = line.split('  ')
        require(not (path/name).is_symlink(), 'symlink in pin')
        data[name] = (path/name).read_bytes()
        require(digest(data[name]) == h, name + ' hash mismatch')
    scripts, snapshots, runs = set(), {}, 0
    for line in data['trace.jsonl'].splitlines():
        event = json.loads(line)
        if event['event'] == 'technical snapshot':
            body = event['text'].encode()
            require(digest(body) == event['sha256'], 'snapshot hash mismatch')
            snapshots[event['name']] = body
            if event['name'] == 'check.py':
                scripts.add(event['sha256'])
        if event['event'] == 'reproduction':
            require(event['script_sha256'] in scripts and event['exit'] == 0, 'unmatched trace run')
            if event['script_sha256'] == digest(data['check.py']):
                require(event['output'].encode() == data['checks.txt'], 'recorded output mismatch')
                runs += 1
    require(all(data[k] == v for k, v in snapshots.items()) and runs == 2, 'trace mismatch')
    print('pinned manifest and files OK', len(data), 'final snapshots', len(snapshots),
          'final recorded runs', runs)


# A partition is a sorted tuple of disjoint, nonempty bit masks.
def partitions(n):
    if not n:
        yield ()
        return
    bit = 1 << (n-1)
    for p in partitions(n-1):
        yield p + (bit,)
        for i, a in enumerate(p):
            yield p[:i] + p[i+1:] + (bit | a,)


def refines(p, q):
    return all(any((a & b) == a for b in q) for a in p)


def flags(p):
    return (int(any(a & 3 == 3 for a in p)), int(any(a & 12 == 12 for a in p)))


class Algebra:
    """Encode terminal partitions by indices. Join by the common upper sets."""
    def __init__(self, b, allow_cycles=False):
        self.b = b
        self.P = tuple(partitions(b))
        self.N = len(self.P)
        self.id = {p:i for i,p in enumerate(self.P)}
        self.empty = self.id[tuple(1 << i for i in range(b))]
        self.unit = (self.empty, self.empty)
        self.rank = [b-len(p) for p in self.P]
        self.flags = [flags(p) for p in self.P]
        upper = [{j for j,q in enumerate(self.P) if refines(p,q)} for p in self.P]
        self.join = []
        for i,a in enumerate(upper):
            row = []
            for j,c in enumerate(upper):
                x = min(a & c, key=self.rank.__getitem__)
                row.append(x if allow_cycles or self.rank[x] == self.rank[i]+self.rank[j] else -1)
            self.join.append(row)

    def degree(self, state):
        i,j = state
        return self.rank[i] + self.rank[j]

    def value(self, i, j):
        # Ordered expansion of ZW - UV, with W evaluated on the first forest.
        if i < 0 or j < 0:
            return 0
        u,v = self.flags[i]
        return u * (v - self.flags[j][1])

    def dot(self, left, right):
        J = self.join
        return sum(x*y*self.value(J[i][a], J[j][b])
                   for (i,j),x in left.items() for (a,b),y in right.items())

    def multiply(self, left, right):
        J = self.join
        out = Counter()
        for (i,j),x in left.items():
            for (a,b),y in right.items():
                u,v = J[i][a], J[j][b]
                if min(u,v) >= 0:
                    out[u,v] += x*y
        return out

    def permutations(self):
        for t in permutations(range(self.b)):
            mapping = [sum(1 << t[i] for i in range(self.b) if x >> i & 1)
                       for x in range(1 << self.b)]
            yield [self.id[tuple(sorted(mapping[x] for x in p))] for p in self.P]


def signature(A, s, edges):
    """Subset DP for *one* forest. Complementary indices give the second forest.
    Every selected edge has exponent one and copies are labelled individually.
    """
    n = A.b+s
    mask = (1 << A.b)-1
    table = [tuple(1 << i for i in range(n))]
    for i,j in edges:
        x,y = 1 << i, 1 << j
        half = []
        for part in table:
            if part is None:
                half.append(None)
                continue
            a = next(t for t in part if x & t)
            if a & y:
                half.append(None)
                continue
            b = next(t for t in part if y & t)
            half.append(tuple(t for t in part if t != a and t != b) + (a | b,))
        table.extend(half)
    core = []
    for k,part in enumerate(table):
        if part is None:
            core.append(-1)
            continue
        q = tuple(sorted(t & mask for t in part if t & mask))
        require(A.b-len(q) == k.bit_count()-s+len(part)-len(q), 'forest rank')
        core.append(A.id[q])
    return Counter((i,j) for i,j in zip(core, reversed(core)) if i >= 0 and j >= 0)


def skeletons(s):
    """For s<=4 use the full labelled graph list and the degree sequence.
    Explicitly test that each degree class consists of a single isomorphism class.
    """
    V = range(s)
    possible = tuple(combinations(V,2))
    seen = {}
    count = 0
    for k in range(1 << len(possible)):
        E = tuple(e for i,e in enumerate(possible) if k >> i & 1)
        if any(all(((cut >> i) ^ (cut >> j)) & 1 == 0 for i,j in E)
               for cut in range(1, (1 << s)-1, 2)):
            continue
        count += 1
        degree = tuple(sorted(sum(i in e for e in E) for i in V))
        images = {p:tuple(sorted(tuple(sorted((p[i],p[j]))) for i,j in E))
                  for p in permutations(V)}
        if degree in seen:
            require(seen[degree] in images.values(), 'skeleton collision')
        else:
            seen[degree] = E
            yield E, [p for p,v in images.items() if v == E]
    require(count == (1,1,4,38)[s-1], 'labelled graph count')


def pieces(s, E, aut):
    # Four *columns*, each a bit mask of interior neighbors. Choosing a multiset
    # of columns quotients the terminal action before any degree tests.
    V = range(s)
    base = tuple((4+i,4+j) for i,j in E)
    deg = [sum(i in e for e in E) for i in V]
    maps = [[sum(1 << t[i] for i in V if x >> i & 1) for x in range(1 << s)] for t in aut]
    for cols in multisets(range(1 << s), 4):
        inc = sum(x.bit_count() for x in cols)
        excess = len(E)+inc-2*s
        if inc < 2 or excess > 4:
            continue
        if any(deg[i]+sum(x >> i & 1 for x in cols) < 3 for i in V):
            continue
        # Additional internal symmetry reduction, absent in submitted library.
        if any(tuple(sorted(m[x] for x in cols)) < cols for m in maps):
            yield excess, None
        else:
            yield excess, base + tuple((j,4+i) for j,x in enumerate(cols) for i in V if x >> i & 1)


def project(A, v, degrees):
    return {k:x for k,x in v.items() if A.degree(k) in degrees}


def build_vectors(A, edges):
    all_maps = list(A.permutations())
    library = {tuple(sorted(v.items())) for v in edges}
    bins = Counter(A.degree(t) for t in product(range(A.N),repeat=2))
    require(A.N == 15 and sum(bins[k] for k in (1,2,3)) == 148, 'state counts')
    print('four-core partitions', A.N, 'ordered states by total rank', sorted(bins.items()))
    tested = Counter()
    for s in range(1,5):
        graphs = list(skeletons(s))
        reps = low = dense = 0
        for E,aut in graphs:
            for excess,F in pieces(s,E,aut):
                reps += int(excess <= 2)
                if F is None:
                    continue
                v = signature(A,s,F)
                require(all(A.degree(z) >= excess and x == v[z[::-1]] for z,x in v.items()),
                        'budget or color symmetry')
                # Check the cases evaluated by appeal to the small-graph
                # theorem. Test all 24 relabelings, including repeats.
                for t in all_maps:
                    u = {(t[i],t[j]):x for (i,j),x in v.items()}
                    require(sum(x*A.value(*k) for k,x in u.items()) >= 0, 'single piece')
                    tested['single'] += 1
                    if excess == 3:
                        for edge in edges:
                            require(A.dot(u,edge) >= 0, 'dense piece with edge')
                            tested['dense + edge'] += 1
                    if excess <= 2:
                        library.add(tuple(sorted(project(A,u,(1,2,3)).items())))
                low += int(excess <= 2)
                dense += int(excess > 2)
        counts = len(graphs),reps,len(library)
        require(counts == [(1,2,11),(1,7,56),(2,94,527),(6,1166,5628)][s-1], 'library counts')
        print('s',s,'skeletons / terminal orbits / cumulative vectors',counts,
              'after interior symmetry',low,'additional dense shapes',dense)
    print('single piece and dense checks (including relabelings)',dict(tested))
    # Cross-check all entries with an auxiliary measurement of the pin.
    # Sort block masks within partitions, triples within each sparse vector
    # and Python repr strings of vectors within the list. Include a final LF.
    lines = sorted(repr(sorted((A.P[i],A.P[j],x) for (i,j),x in v)) for v in library)
    h = digest(('\n'.join(lines)+'\n').encode())
    print('canonical vectors SHA256',h)
    require(h == '1b3de1154896088add0820e0f9879a154ed08960b3b19bac5573ce6f825f8afe',
            'vector library mismatch')
    return [dict(v) for v in sorted(library)]


def check_pairs(A, library):
    # Vectors are color-symmetric. Index columns by an unordered color pair,
    # evaluating both orientations on the right when they differ.
    states = [(i,j) for i in range(A.N) for j in range(i,A.N)
              if 1 <= A.degree((i,j)) <= 3]
    require(all(v.get((j,i)) == x for v in library for (i,j),x in v.items()), 'asymmetry')
    mass = max(sum(v.values()) for v in library)
    require(mass == 560 and library.count({}) == 1, 'library mass or zero vector')
    basis = [{(i,j):1, (j,i):1} for i,j in states]
    kernel = [[A.dot(v,w) for w in basis] for v in basis]
    require(kernel == list(map(list,zip(*kernel))), 'asymmetric kernel')
    vecs = [tuple(v.get(k,0) for k in states) for v in library]
    dot = getattr(math,'sumprod',lambda x,y:sum(map(operator.mul,x,y)))
    strictly = peak = ordered = 0
    for idx,v in enumerate(vecs):
        row = tuple(dot(r,v) for r in kernel)
        values = [dot(row,w) for w in vecs[idx:]]
        require(min(values) >= 0, 'negative pair in row '+str(idx))
        ordered += 2*len(values)-1
        strictly += 2*(len(values)-values.count(0))-int(values[0]>0)
        peak = max(peak, max(values))
    print('pair basis',len(states),'max mass',mass,'zero vectors',library.count({}))
    print('ordered pairs',ordered,'positive',strictly,'zero',ordered-strictly,
          'max',peak,'max doubled',peak*2)
    require((ordered, strictly, peak) == (31674384, 28879379, 10584), 'pair statistics')


def check_direct(A, library):
    edges = list(combinations(range(4),2))
    rank2 = [project(A,v,[2]) for v in library]
    vals = Counter()
    for E in multisets(edges,2):
        w = signature(A,0,E)
        vals.update(A.dot(v,w) for v in rank2)
    print('rank two + two edges',sum(vals.values()),'range',min(vals),max(vals),
          'zero',vals[0])
    require((sum(vals.values()),min(vals),max(vals),vals[0]) == (118188,0,136,42689), 'rank two test')
    for k,top in [(3,1),(4,4)]:
        vals = [A.dot(signature(A,0,E),{A.unit:1}) for E in multisets(edges,k)]
        print('direct',k,'tests',len(vals),'range',min(vals),max(vals))
        require(len(vals)==math.comb(5+k,k) and min(vals)==0 and max(vals)==top, 'direct')


def check_cover():
    # Independent finite substitute for the small-graph input in case 2.
    # All reduced monomials are multisets of core edges and d-spoke stars.
    # Double core edges are expanded, repetitions remain labelled.
    B = Algebra(5)
    types = [(1,signature(B,0,[e])) for e in combinations(range(5),2)]
    for d in (3,4,5):
        for ends in combinations(range(5),d):
            v = signature(B,1,[(i,5) for i in ends])
            require(min(map(B.degree,v)) == d-2, 'star cost')
            if d == 3:
                low = sum((signature(B,0,[e]) for e in combinations(ends,2)),Counter())
                require(project(B,v,[1]) == low, 'trivalent rank one')
            types.append((d-2,v))
    results = [Counter() for i in range(7)]
    def walk(start, cost, v):
        z = sum(x*B.value(i,j) for (i,j),x in v.items())
        require(z >= 0, 'negative cover case')
        results[cost][z] += 1
        for k in range(start,len(types)):
            add,u = types[k]
            if cost+add>6:
                break
            walk(k,cost+add,B.multiply(v,u))
    walk(0,0,{B.unit:1})
    counts = [sum(r.values()) for r in results]
    expected = [sum(math.comb(19+n-2*j-3*k,19)*math.comb(4+j,4)
                    for k in range(n//3+1) for j in range((n-3*k)//2+1))
                for n in range(7)]
    require(counts == expected, 'cover multiset counts')
    require(sum(counts) == 288737 and max(max(r) for r in results) == 3276, 'cover statistics')
    print('five-core partitions',B.N,'cover multisets by cost',counts,'total',sum(counts),
          'min',min(min(r) for r in results),'max',max(max(r) for r in results))


# A second, direct graph check. Flood the whole graph, with no partition products.
# Each edge in 'both' is forced and present once per forest.
def flood(n, E):
    adj = [0]*n
    for i,j in E:
        adj[i] |= 1 << j
        adj[j] |= 1 << i
    rest = (1 << n)-1
    components = []
    while rest:
        queue = rest & -rest
        group = 0
        while queue:
            bit = queue & -queue
            group |= bit
            queue = (queue | adj[bit.bit_length()-1]) & ~group
        components.append(group)
        rest &= ~group
    if n-len(components) != len(E):
        return None
    return flags(components)


def raw(n, singles, both=()):
    result = 0
    for colors in product((0,1),repeat=len(singles)):
        r = flood(n, list(both)+[e for i,e in enumerate(singles) if colors[i]])
        b = flood(n, list(both)+[e for i,e in enumerate(singles) if not colors[i]])
        if r and b and r[0] and not b[0]:
            result += r[1]-b[1]
    return result


FAULTS = ('rank2-only','allow-cycles','drop-constant','omit-parallel-factor','drop-forced-edge')


def controls(mutation=None):
    A = Algebra(4,allow_cycles=mutation=='allow-cycles')
    def compare(label, got, expected):
        require(got == expected, f'{label} got {got}, direct enumeration gives {expected}')
        print(label,got)
    S = [(4,j) for j in (0,1,2)]
    T = [(5,j) for j in (0,2,3)]
    U = [(4,5),(5,6),(4,6),(4,0),(5,1),(6,2),(6,3)]
    V = [(7,j) for j in (0,1,3)]
    u,v = signature(A,4,U),signature(A,4,V)
    compare('triangle with star',A.dot(u,v),raw(8,U+V))
    x,y = signature(A,2,S),signature(A,2,T)
    signed = {(i,j):a for i,j in product(range(1,4), repeat=2)
              if (a:=A.dot(project(A,x,[i]),project(A,y,[j])))}
    require(signed == {(1,2):1,(2,1):1,(2,2):-1}, 'star breakdown')
    print('star rank contributions',signed)
    keep = (2,) if mutation=='rank2-only' else (1,2,3)
    compare('two stars',A.dot(project(A,x,keep),project(A,y,keep)),raw(6,S+T))
    K = list(combinations(range(4,8),2))+[(4,0),(5,1)]
    E = [(0,2),(2,1),(0,3)]
    k,e = signature(A,4,K),signature(A,0,E)
    active = A.dot(project(A,k,range(1,7)),e)
    inactive = k[A.unit]*raw(4,E)
    print('K4 interior with direct path, inactive and active terms',inactive,active)
    compare('constant expansion',active+(0 if mutation=='drop-constant' else inactive),raw(8,K+E))
    extra = [(4,2),(0,2),(1,3),(1,4)]
    fixed = [(4,0)]
    contracted = [(0,2),(0,2),(1,3),(1,0)]
    truth = raw(5,extra,fixed)
    compare('exterior contraction',raw(5,extra) if mutation=='drop-forced-edge'
            else raw(4,contracted),truth)
    scale = 1 if mutation=='omit-parallel-factor' else 2
    compare('parallel multiplicity',scale*raw(4,contracted[2:],[(0,2)]),truth)
    require(raw(5,[(0,4)],fixed) == 0, 'used loop after contraction')
    for i in range(1<<6):
        H = [f for j,f in enumerate(combinations(range(4),2)) if (i>>j)&1]
        base = raw(4,H)
        compare_leaf = raw(5,H+[(0,4)]) == 2*base
        require(compare_leaf and raw(5,H+[(0,4),(2,4)]) == 2*base+raw(4,H+[(0,2)]),
                'suppression')
    print('leaf and degree-two suppression passed on 64 core supports')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pinned-dir',type=Path)
    parser.add_argument('--mutate',choices=FAULTS)
    args = parser.parse_args()
    if args.pinned_dir:
        check_pin(args.pinned_dir)
    controls(args.mutate)
    if args.mutate:
        print('mutation escaped detection')
        return 0
    A = Algebra(4)
    library = build_vectors(A,[signature(A,0,[e]) for e in combinations(range(4),2)])
    check_pairs(A,library)
    check_direct(A,library)
    check_cover()
    print('PASS')
    return 0


if __name__ == '__main__':
    try:
        sys.exit(main())
    except ValueError as exc:
        print('FAIL',exc)
        sys.exit(1)
