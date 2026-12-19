#!/usr/bin/env python3
"""Exact checks for proof.md. Python 3.10+, no packages, network, or data files.

Uses an embedded C++17 census accelerator if available. --pure-python selects
an exhaustive, much slower reference path. The default also compares the first
case of every orbit against the independent Python implementation."""
import os

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def complement(n, S):
    return tuple(i for i in range(n) if i not in S)


def cuts(n):
    return list(combinations(range(n), n // 2))


def label(S):
    return "".join(map(str, S))


def graph(n, edges):
    a = [[0] * n for _ in range(n)]
    for i, j in edges:
        a[i][j] = a[j][i] = 1
    return a


G = graph(8, list(combinations(range(4), 2)) + list(combinations(range(4, 8), 2))
          + [(i, i + 4) for i in range(4)])
C = [list(map(int, row)) for row in (
    "01021001", "10010010", "00012110", "21101022",
    "10210100", "00101001", "01120001", "10020110")]
CONTROLS = ((2, 1), (3, 4))  # directed bit -> trit


def rank(rows, p):
    r = 0
    a = [row[:] for row in rows]
    for j in range(len(a[0])):
        s = next((i for i in range(r, len(a)) if a[i][j] % p), None)
        if s is None:
            continue
        a[r], a[s] = a[s], a[r]
        inv = pow(a[r][j], -1, p)
        for i in range(r + 1, len(a)):
            f = a[i][j] * inv
            a[i] = [(x - f*y) % p for x, y in zip(a[i], a[r])]
        r += 1
    return r


def sector(H, p):
    n = len(H)
    require(all(H[i][i] == 0 and H[i][j] == H[j][i] and 0 <= H[i][j] < p
                for i in range(n) for j in range(n)), "invalid adjacency")
    result = {}
    for S in cuts(n):
        m = len(S)
        M = [[H[i][j] for j in complement(n, S)] for i in S]
        r = rank(M, p)
        # Separate cross-check by actual enumeration of all kernel elements.
        kernel = sum(all(sum(u*v for u, v in zip(y, row)) % p == 0 for row in M)
                     for y in product(range(p), repeat=m))
        require(kernel == p**(m-r), "rank/nullity disagreement")
        result[S] = kernel - 1
    return result


def good(d):
    return sum(x == 0 for x in d.values())


def product_defects(a, b):
    return {S: (1+a[S])*(1+b[S])-1 for S in a}


def character_profile(H, J, gates):
    """Return all defects by exact character sums, without assuming cut rank."""
    n = len(H)
    m = n // 2
    L = 2**m
    # Generate the difference multiplicities from actual ordered bit row pairs.
    bits = list(product(range(2), repeat=m))
    pairs = Counter(tuple(x-y for x, y in zip(a, b)) for a in bits for b in bits)
    trits = list(product(range(3), repeat=m))
    result = {}
    for S in cuts(n):
        T = complement(n, S)
        out = [(S.index(i), T.index(j)) for i, j in gates if i in S and j in T]
        inc = [(S.index(j), T.index(i)) for i, j in gates if i in T and j in S]
        # Group ternary differences by the frequency at the traced trits.
        freq = {}
        for d in trits:
            key = tuple(sum(J[i][j] * di for i, di in zip(S, d)) % 3 for j in T)
            t = [0]*m
            for i, j in inc:
                t[j] += d[i]
            freq.setdefault(key, []).append(t)
        total = 0
        for h, mult in pairs.items():
            key = [0]*m
            for i, j in out:
                key[j] -= h[i]
            s = [sum(H[i][j] * hi for i, hi in zip(S, h)) % 2 for j in T]
            for t in freq.get(tuple(v % 3 for v in key), ()):
                acc = mult
                for sign, exponent in zip(s, t):
                    # |1 + (-1)^sign omega^exponent|^2
                    acc *= 2 + (-1)**sign * (2 if exponent % 3 == 0 else -1)
                total += acc
        result[S] = Q(total, L**3) - 1
    require(all(v >= 0 and v == result[complement(n, S)] for S, v in result.items()),
            "cut positivity/complement mismatch")
    return result


def direct_overlap_check(S, target):
    """Independent sum over individual column labels in Z[omega].

    For each row pair, a column gives a sign and an exponent mod 3. Histogram
    columns using their linear coefficients. No field ranks or products of
    single-bit squared factors are used here.
    """
    T = complement(8, S)
    bits = list(product(range(2), repeat=4))
    trits = list(product(range(3), repeat=4))
    # For every column compute coefficients of row bit signs, row trit phases
    # and row bit phases. These columns include both directions of control.
    B = [[int((i, j) in CONTROLS) for j in range(8)] for i in range(8)]
    hist = Counter()
    for z, w in product(bits, trits):
        f = tuple(sum(G[i][j]*k for j, k in zip(T, z)) % 2 for i in S)
        g = tuple(sum(C[i][j]*l+B[j][i]*k for j, k, l in zip(T, z, w)) % 3 for i in S)
        h = tuple(sum(B[i][j]*l for j, l in zip(T, w)) % 3 for i in S)
        hist[f, g, h] += 1
    # Evaluate the row-pair sum via short tables of column frequencies.
    sig = Counter()
    for x, y in product(bits, bits):
        v = tuple(a-b for a, b in zip(x, y))
        sig[v] += 1
    vals = set(g for _, g, _ in hist)
    dots = {g: [sum(u*v for u, v in zip(g, d)) % 3 for d in trits] for g in vals}
    total = 0
    for v, mult in sig.items():
        counts = {g: [0, 0, 0] for g in vals}
        for (f, g, h), k in hist.items():
            idx = sum(a*b for a, b in zip(h, v)) % 3
            counts[g][idx] += k*(-1)**(sum(a*b for a, b in zip(f, v)) % 2)
        for j in range(81):
            c = [0, 0, 0]
            for g, row in counts.items():
                t = dots[g][j]
                c[t] += row[0]
                c[(t+1) % 3] += row[1]
                c[(t+2) % 3] += row[2]
            a, b = c[0]-c[2], c[1]-c[2]
            total += mult * 81 * (a*a - a*b + b*b)
    require(Q(total, 1296**3)-1 == target, "direct column sum failed on "+label(S))


def check_algebra():
    # Gram matrix of the one-bit errors and the spin flip in characteristic 3.
    I, X, Z, J = (1,0,0,1), (0,1,1,0), (1,0,0,-1), (0,-1,1,0)
    def tr(A):
        a,b,c,d = A
        return (a,c,b,d)
    def mul(A, B):
        a,b,c,d = A
        e,f,g,h = B
        return (a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h)
    for E in (I,X,Z,J):
        for F in (I,X,Z,J):
            require(sum(a*b for a,b in zip(E,F)) == 2*int(E==F), "error Gram")
        require(mul(mul(J,tr(E)),tr(J)) == tuple((1 if E==I else -1)*x for x in E),
                "spin flip")
    for m in range(3, 36):
        demand, room = (1+3*(m+2))*2**(m-2), 2**(m+2)
        require((demand <= room) == (m == 3), "Hamming count")
    print("Binary error pairing and spin flip: PASS")
    print("Required/available dimensions at n=6,8,10: 32/32, 76/64, 176/128")


def check_shadow():
    for d, want in ((2, (26,44,16,4)), (3, (32,54,18,6))):
        const = -sum((-1)**k*comb(8,k)*d**(4-min(k,8-k)) for k in range(9))
        coeff = tuple(-2*sum((-1)**k*comb(8-j,k-j)*d**(4-k)
                             for k in range(j,4)) for j in range(1,4))
        require((const,*coeff) == want, "shadow coefficients")
        print("d =", d, "shadow lower bound (constant,A1,A2,A3):", (const,*coeff))
    require(all(4*c >= 9*comb(8-j,3-j) for j,c in enumerate(coeff,1)), "triple penalty")
    rem = const-2*(3**2-1)
    cutoff = Q(rem, comb(8,4)-2)
    require(rem == 16 and cutoff == Q(4,17), "qutrit threshold")
    def norm2(a,b,c):
        return (a-c)**2-(a-c)*(b-c)+(b-c)**2
    min_sq = 16**2
    for k in product(range(3),repeat=4):
        freq = Counter(sum(i*j for i,j in zip(k,z)) % 3 for z in product(range(2),repeat=4))
        min_sq = min(min_sq, norm2(freq[0],freq[1],freq[2]))
    require(min_sq == 1, "minimum character norm")
    threshold = cutoff / (256+255*cutoff)
    require(threshold == Q(1,1343), "coupling threshold")
    require(cutoff/256 == Q(1,1088), "flat nonlinear threshold")
    for L in (16,32):
        sq = min(norm2(a,b,L-a-b) for a in range(L+1) for b in range(L-a+1))
        require(sq == 1, "cube-root sum minimum")
    print("Fourth-largest defect guarantees: qutrit", cutoff, "additive six-level", threshold,
          "flat nonlinear six-level", cutoff/256)


def check_witness():
    a, b = sector(G,2), sector(C,3)
    require((good(a),sum(a.values())) == (56,26), "binary seed")
    require(Counter(b.values()) == {0:66,8:4}, "qutrit seed")
    print("Qutrit seed: 66/70 good; four defects of 8; total 32")
    perm = [5,1,2,3,4,0,6,7]
    shifted = sector([[C[i][j] for j in perm] for i in perm],3)
    require(sum(product_defects(a,shifted).values()) == 58, "product bound witness")
    plain = character_profile(G,C,())
    require(plain == product_defects(a,b) and sum(plain.values())==122, "decoupled check")
    print("Uncoupled total defects: 58 after ternary swap (0,5); 122 before swap")
    mixed = character_profile(G,C,CONTROLS)
    bad = {S for S,v in mixed.items() if v}
    require(all(sum(set(S) <= set(T) for S in bad)==1 for T in combinations(range(8),5)),
            "one failure per five-set")
    require(all(sum(set(T) <= set(S) for S in bad)==1 for T in combinations(range(8),3)),
            "one failure per triple")
    expected = {"0127":1, "0136":Q(7,2), "0145":3, "0235":1,
                "0246":8, "0347":3, "0567":1}
    require({label(S):v for S,v in mixed.items() if 0 in S and v}==expected, "bad cuts")
    require((good(mixed),sum(mixed.values()))==(56,41), "mixed profile")
    print("Coupled witness: 56/70 good; total 41; all 56 five-sets and 56 triples checked")
    print("Nonzero defects, one per complementary pair:")
    for S,v in mixed.items():
        if v and 0 in S:
            print(" ",label(S),label(complement(8,S)),v)
    require(sum(v < Q(2,16**3) for v in mixed.values()) == 56, "relaxed 8-site count")
    # Check each nonzero value plus a good cut, directly in the cyclotomic ring.
    tests = [(0,1,2,3)] + [S for S in sorted(bad) if 0 in S]
    for S in tests:
        direct_overlap_check(S, mixed[S])
    print("Independent Z[omega] column sums: PASS on",len(tests),"representative cuts")
    altered = character_profile(G,C,((2,1),(3,5)))
    require(good(altered)==50 and sum(altered.values())==Q(127,2), "altered gate control")
    print("Negative control, move control target 4 to 5: 50/70 good, total 127/2; rejected")


def controls():
    wheel = graph(6,[(i,(i+1)%5) for i in range(5)]+[(i,5) for i in range(5)])
    d = character_profile(wheel,wheel,())
    require(d==product_defects(sector(wheel,2),sector(wheel,3)) and good(d)==20, "AME(6,6)")
    print("Positive control, six-site wheel product: 20/20 good; accepted as AME")
    broken = [row[:] for row in wheel]
    broken[0][1] = broken[1][0] = 0
    d = character_profile(broken,wheel,())
    require(d==product_defects(sector(broken,2),sector(wheel,3)) and good(d)==12, "broken wheel")
    print("Negative control, delete binary wheel edge (0,1): 12/20 good; rejected as AME")


def check_ten_counts():
    """Finite incidence checks for the appendix. Sets are labelled 0..9."""
    U = frozenset(range(10))

    def choose(items, k):
        return [frozenset(q) for q in combinations(sorted(items), k)]

    partitions = [(a, U-a) for a in choose(U, 5) if 0 in a]
    require(len(partitions) == 126, "ten-site partitions")
    def covers(subset, pair):
        return any(subset <= side for side in pair)

    # All possible exceptional graphs with at most three edges, up to no
    # relabelling. Only the triangle and empty graph have no leaves.
    edges = list(combinations(range(7),2))
    types = Counter()
    for k in range(4):
        for sample in combinations(edges, k):
            deg = Counter(v for edge in sample for v in edge)
            if 1 not in deg.values():
                types[tuple(sorted(deg.values()))] += 1
    require(types == {():1, (2,2,2):35}, "exceptional graph check")
    require(8*(1+4*3)+24 == 128 and 32//8 == 4 < 16, "triangle ranks")
    require((8*4+2)//3 == 11 and 9*11 == 99 and 4*25 == 100
            and (12+11+11-25)%2 == 1, "triple coverage parity")
    C0 = frozenset(range(4))
    seven = [T for T in choose(U,7) if len(T & C0)==3]
    loads = [sum(side <= T for side in p for T in seven) for p in partitions]
    require(len(seven)==60 and max(loads)==12 and
            all(not v for v,p in zip(loads,partitions) if any(C0<=B for B in p)),
            "one-core incidence bound")
    require(19*12 < 4*60, "two distinct cores needed")
    table = (
        ({"0130":1}, (10,32,2)),
        ({"1120":1,"1021":2}, (12,54,4)),
        ({"1120":1,"1021":1,"2011":2}, (12,56,4)),
        ({"2011":1}, (11,30,2)),
    )
    for s, (weights, want) in enumerate(table):
        D0 = frozenset(range(4-s,8-s))
        X,Y,Z,H = C0&D0,C0-D0,D0-C0,U-(C0|D0)
        forced = [p for p in partitions if any(C0<=a or D0<=a for a in p)]
        free = [p for p in partitions if p not in forced]
        selected = {}
        for Q in choose(U,4):
            if sum(covers(Q,p) for p in forced) == 1:
                y,z = sorted((len(Q&Y), len(Q&Z)))
                key = f"{len(Q&X)}{y}{z}{len(Q&H)}"
                selected[Q] = weights.get(key,0)
        demand = sum(selected.values())
        capacity = max(sum(v for Q,v in selected.items() if covers(Q,p)) for p in free)
        require((len(forced),demand,capacity)==want, "four-set counting certificate")
        bound = len(forced)+(demand+capacity-1)//capacity
        require(bound == 26, "minimum exceptional pairs")
        print(f"Ten-site core intersection {s}: forced={len(forced)}, demand={demand}, "
              f"capacity={capacity}, pairs>={bound}")


def check_ten_example():
    two = [[int(i//5 != j//5 or (i-j)%5 in (1,4)) for j in range(10)]
           for i in range(10)]
    three = [[(0,1,1,0,1,2)[min(abs(i-j),10-abs(i-j))] for j in range(10)]
             for i in range(10)]
    d2, d3 = sector(two,2), sector(three,3)
    joint = character_profile(two,three,((0,1),))
    require(good(d2)==200 and good(d3)==252, "ten-site seed counts")
    require(joint == d2 and Counter(joint.values()) == {0:200,3:50,15:2},
            "ten-site coupled defects")
    require(sum(v < Q(2,32**3) for v in joint.values()) == 200, "relaxed 10-site count")
    print("Ten-site witness: 200/252 good; 50 defects of 3 and 2 defects of 15")


def baseline():
    # Necessary conditions only. Scaled shadows use the number j of local
    # antisymmetric factors, and support weights are per fixed set, not totals.
    for n in range(6,86):
        m = n//2
        a = [6**(m-min(i,n-i)) for i in range(n+1)]
        weights = [sum((-1)**(s-i)*comb(s,i)*6**(i-min(i,n-i)) for i in range(s+1))
                   for s in range(n+1)]
        endpoint = 83 if n%2 else 70
        if n>endpoint:
            require(weights[m+2] == (5*(41-m) if n%2 else 35*(35-m)),
                    "first exclusion")
            require(weights[m+2]<0, "excluded endpoint")
            continue
        require(min(weights)>=0, "unexpected weight obstruction")
        for j in range(n+1):
            shadow = sum((-1)**r*comb(j,r)*comb(n-j,s)*a[r+s]
                         for r in range(j+1) for s in range(n-j+1))
            require(shadow==0 if j%2 else shadow>=0, "unexpected shadow obstruction")
    print("d=6 two-copy baseline: no negative weights or shadows at even 6..70 or odd 7..83")
    print("First excluded per-set weights: n=72 -> -35, n=85 -> -5")


# Fifteen-site seed obstruction.  All arithmetic in the census is integral.
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

V3 = tuple(product(range(3), repeat=3))
ZERO = (0,0,0)
BASES = """0 0 1 0 1 0 0 1 1 1 0 0 1 0 1 1 2 1 2 1 1 2 2 0 2 2 1
0 0 1 0 1 0 0 2 2 1 0 0 1 1 2 1 2 1 2 0 2 2 1 1 2 2 0
0 0 1 0 1 0 0 1 1 0 1 2 1 0 0 1 0 1 1 0 2 1 1 0 2 2 2
0 0 1 0 1 0 0 1 1 0 1 2 1 1 0 2 0 0 2 0 1 2 0 2 2 2 2
0 0 1 0 1 0 0 1 1 0 2 1 1 0 0 1 0 1 1 1 0 1 1 1 2 0 1
0 0 1 0 1 0 0 1 1 0 1 2 1 0 0 1 0 1 1 1 0 1 2 0 2 0 1
""".strip().splitlines()
EXPECTED = ((17406,39),(10224,32),(15147,39),(15558,48),(17634,39),(14370,48))


def cross(x,y):
    return tuple((x[i-2]*y[i-1]-x[i-1]*y[i-2]) % 3 for i in range(3))


def dot3(x,y):
    return sum(i*j for i,j in zip(x,y)) % 3


def plus(x,y,k=1):
    return tuple((a+k*b)%3 for a,b in zip(x,y))


def orbit_check():
    points = [v for v in V3 if v!=ZERO and v<plus(v,v)]
    require(len(points)==13, "PG(2,3)")
    all_sets = set()
    for choice in combinations(points,9):
        for signs in product((1,2),repeat=9):
            ns = [tuple(s*v%3 for v in w) for s,w in zip(signs,choice)]
            if all(sum(t)%3==0 for t in zip(*ns)):
                all_sets.add(frozenset(ns))
    samples = []
    for line in BASES:
        digits = list(map(int,line.split()))
        ns = tuple(tuple(digits[i:i+3]) for i in range(0,len(digits),3))
        require(frozenset(ns) in all_sets and len(ns)==9, "bad orbit representative")
        samples.append(ns)
    reached = set()
    orbit_sizes = [set() for ns in samples]
    for x,y,z in product(V3,repeat=3):
        if dot3(cross(x,y),z)==0:
            continue
        f = {n:tuple(dot3(n,v) for v in (x,y,z)) for n in V3}
        for ns,orb in zip(samples,orbit_sizes):
            obj = frozenset(f[v] for v in ns)
            reached.add(obj)
            orb.add(obj)
    require(len(reached)==sum(map(len,orbit_sizes)),"orbit overlap")
    require(all_sets==reached,"missing signed configuration")
    print("Signed configurations covered by six GL(3,3) orbits:",len(reached))
    return samples


def plane_lifts(ns):
    """Pure Python version of the normalized plane generator."""
    opts = []
    for i,n in enumerate(ns):
        reps = [a for a in V3 if a < plus(a,n) and a < plus(a,n,-1)]
        opts.append([])
        if i==1:
            a1 = next(a for a in reps if dot3(a,cross(ns[0],ns[1]))==1)
        u,v = next((u,v) for u,v in product(V3,repeat=2) if cross(u,v)==n)
        for a,b in product(reps,repeat=2):
            if i==0 and (a!=ZERO or b!=ZERO):
                continue
            if i==1 and (a!=a1 or b!=ZERO):
                continue
            if i==2:
                if b==ZERO:
                    continue
                h = next(cross(n,j) for j in V3 if dot3(b,cross(n,j)))
                if dot3(b,h)!=1 or dot3(a,h)!=0:
                    continue
            cols = tuple(w+(dot3(w,a),dot3(w,b)) for w in (u,v))
            mask = 0
            for j,offset in enumerate((a,plus(a,b),plus(a,b,-1),b)):
                for h in range(3):
                    mask |= 1 << (27*j + V3.index(plus(offset,n,h)))
            opts[-1].append((mask,cross(a,n),cross(b,n),dot3(n,cross(a,b)),cols))
    choices = {}
    for opt in opts[-1]:
        _,x,y,_,_ = opt
        choices.setdefault((plus(x,x),plus(y,y)),[]).append(opt)
    def walk(i,seen,twice,x,y,z,cols):
        for m,u,v,w,cc in (opts[i] if i<8 else choices.get((x,y),())):
            if m&twice or (m&seen).bit_count()!=i:
                continue
            if i==8:
                if (w+z)%3:
                    out = cols+cc+((0,0,0,1,0),(0,0,0,0,(-w-z)%3))
                    yield list(map(list,zip(*out)))
            else:
                yield from walk(i+1,seen|m,twice|(seen&m),plus(x,u),plus(y,v),z+w,cols+cc)
    yield from walk(0,0,0,ZERO,ZERO,0,())


def row_basis(rows):
    a = [list(row) for row in rows]
    piv = []
    for j in range(20):
        r = len(piv)
        i = next((k for k in range(r,len(a)) if a[k][j]),None)
        if i is None:
            continue
        a[i],a[r] = a[r],a[i]
        a[r] = [x*a[r][j]%3 for x in a[r]]
        for k in range(len(a)):
            if k!=r:
                a[k] = list(plus(a[k],a[r],-a[k][j]))
        piv.append(j)
    return a,piv


def quotient(C):
    C,piv = row_basis(C)
    constraints = [[int(j==p) for j in range(20)] for p in piv]
    constraints += [[r[j^1]*(1 if j%2 else 2)%3 for j in range(20)] for r in C]
    equations,piv = row_basis(constraints)
    require(len(piv)==10,"quotient dimension")
    B = []
    for j in range(20):
        if j in piv:
            continue
        w = [0]*20
        w[j] = 1
        for c,t in zip(piv,equations):
            w[c] = -t[j]%3
        B.append(w)
    return C,B


def coset_check(C,B,control=False):
    """Independent brute force over actual words, using one-hot blocks for equality."""
    require(rank(C+B,3)==15, "independence of coset basis")
    require(all(sum(x[j]*y[j^1]*(-1)**j for j in range(20))%3==0
                for x in C for y in C+B), "symplectic check")
    def span(rows):
        states = [(0,)*20]
        for row in rows:
            states += [plus(a,row,t) for a in states for t in (1,2)]
        return states
    def onehot(w):
        return sum(1 << (9*j+3*w[2*j]+w[2*j+1]) for j in range(10))
    words = [onehot(w) for w in span(C)]
    require(max((words[0]&w).bit_count() for w in words[1:])<=2,"shortened minimum weight")
    # Standard representatives use the first nonzero coordinate equal to one.
    deep = set()
    for x in span(B):
        if next((c for c in x if c),0)!=1:
            continue
        t = onehot(x)
        if all((t&w).bit_count()<4 for w in words):
            deep.add(x)
    full = deep | {plus(x,x) for x in deep}
    require(not any(plus(x,y) in full and plus(x,y,-1) in full
                    for x,y in combinations(deep,2)), "deep line found")
    if control:
        def minimum(x):
            t = onehot(x)
            return 10-max((t&w).bit_count() for w in words)
        # Relaxing the deep threshold to six should permit a whole line.
        ok = any(minimum(plus(x,y))>=6 and minimum(plus(x,y,-1))>=6
                 for x,y in combinations(sorted(deep),2))
        require(ok,"relaxed extension control failed")
    # For a fixed nonzero label x count unordered independent representations
    # x=y+z using two deep labels (even commuting pairs may be counted).
    possible = 0
    for x in deep:
        count = sum(plus(x,y,-1) in full and y!=plus(x,x) for y in full)
        require(count%2==0, "decomposition multiplicity")
        possible += (count>=4)
    return len(deep),possible


def odd_census():
    templates = orbit_check()
    compiler = shutil.which("clang++") or shutil.which("g++")
    if compiler and "--pure-python" not in sys.argv:
        # Fast path. Compile only the literal source below in a fresh local directory.
        with tempfile.TemporaryDirectory(dir=".") as tmp:
            folder = Path(tmp).resolve()
            src = folder/"enumerate.cpp"
            exe = folder/"enumerate"
            src.write_text(NATIVE)
            subprocess.run([compiler,"-std=c++17","-O3",str(src),"-o",str(exe)],check=True)
            def scan(inputs):
                stream = "".join(" ".join(map(str,sum(t,())))+"\n" for t in inputs)
                return subprocess.run([str(exe)],input=stream,text=True,check=True,
                                      stdout=subprocess.PIPE).stdout.splitlines()
            rows = scan(templates)
            reordered = scan([tuple(reversed(ns)) for ns in templates])
            require(len(reordered)==len(rows),"reordered census length")
            for k in range(15,len(rows),16):
                v,w = rows[k].split(),reordered[k].split()
                require(v[:4]+v[5:6]==w[:4]+w[5:6],"change of gauge altered counts")
            print("Reversed site ordering: counts and maxima agree in all six orbits")
        require(len(rows)==16*len(templates),"native census length")
    else:
        rows = None
    total = 0
    for i,ns in enumerate(templates):
        lifts = plane_lifts(ns)
        C,B = quotient(next(lifts))
        first,first_possible = coset_check(C,B,control=(i==0))
        if rows is not None:
            check = [list(map(int,x)) for x in rows[16*i:16*i+15]]
            require(check == C+B, "independent lift or coset basis differs")
            count,peak,lines,passed,native_first,possible,native_possible = map(int,rows[16*i+15].split())
            require((first,first_possible)==(native_first,native_possible),"independent quotient enumeration differs")
            require(lines==passed==0,"candidate extension found")
        else:
            count,peak,possible = 1,first,first_possible
            for A in lifts:
                count += 1
                size,useful = coset_check(*quotient(A))
                peak,possible = max(peak,size),max(possible,useful)
        require((count,peak)==EXPECTED[i],"census disagreement")
        require(possible==(0,6,6,6,6,4)[i] and possible<20, "bracket support test")
        print(f"15-qutrit template {i+1}: lifts={count}, max deep points={peak}, "
              f"deep lines=0, max bracket candidates={possible}, direct Python first-case points={first}")
        total += count
    print("Relaxed minimum weight 6: a line exists in the first quotient (control)")
    print("Minimum weight 7: no deep line across",total,"normalized lifts")


NATIVE = r"""#include <algorithm>
#include <cstdio>
#ifdef NDEBUG
#undef NDEBUG
#endif
#include <cassert>
#include <cstdint>
#include <vector>
using U = __uint128_t;
int add[27][27], mul[3][27], cr[27][27], dot[27][27], n[9];
int id(int x, int y, int z) {
  return ((x + 9) % 3) * 9 + ((y + 9) % 3) * 3 + (z + 9) % 3;
}
using namespace std;
struct Opt {
  U m;
  int a, b, x, y, z;
};
vector<Opt> options[9], key[9][729];
long long calls[12];
struct Pair {
  int a, b;
};
Opt chosen[9];
int triples[243][5], fadd[243][243], fsub[243][243];
vector<int> quads[210];
void initdeep() {
  for (int i = 0; i < 243; i++) {
    int t = i;
    for (int j = 0; j < 5; j++) {
      triples[i][j] = t % 3;
      t /= 3;
    }
  }
  for (int i = 0; i < 243; i++)
    for (int j = 0; j < 243; j++) {
      int a = 0, b = 0;
      for (int k = 4; k >= 0; k--) {
        a = a * 3 + (triples[i][k] + triples[j][k]) % 3;
        b = b * 3 + (triples[i][k] + 3 - triples[j][k]) % 3;
      }
      fadd[i][j] = a;
      fsub[i][j] = b;
    }
  int q = 0;
  for (int i = 0; i < 1024; i++)
    if (__builtin_popcount(i) == 4) {
      for (int j = 0; j < 10; j++)
        if (i >> j & 1) {
          quads[q].push_back(j * 2);
          quads[q].push_back(j * 2 + 1);
        }
      q++;
    }
}
int rref(int a[][20], int r, int c, int piv[]) {
  int s = 0;
  for (int j = 0; j < c && s < r; j++) {
    int i = s;
    while (i < r && !a[i][j])
      i++;
    if (i == r)
      continue;
    int f = a[i][j];
    for (int k = j; k < 20; k++) {
      int t = a[i][k];
      a[i][k] = a[s][k];
      a[s][k] = t * f % 3;
    }
    for (i = 0; i < r; i++)
      if (i != s && a[i][j]) {
        f = 3 - a[i][j];
        for (int k = j; k < 20; k++)
          a[i][k] = (a[i][k] + f * a[s][k]) % 3;
      }
    piv[s++] = j;
  }
  return s;
}
int first_count = 0, maxsupport=0, first_support=0;
int totalcodes = 0, maxdeep = 0, maxln = 0, viable = 0;
void test() {
  totalcodes++;
  int C[5][20] = {}, z = 0;
  for (int i = 0; i < 9; i++) {
    Opt &p = chosen[i];
    z = (z + p.z) % 3;
    int a = 1, b = 0;
    for (; a < 27; a++) {
      for (b = 1; b < 27 && cr[a][b] != n[i]; b++) {
      }
      if (b < 27)
        break;
    }
    assert(a < 27);
    int k = 0;
    for (int v : {a, b}) {
      int j = 2 * i + k++;
      C[0][j] = v / 9;
      C[1][j] = v / 3 % 3;
      C[2][j] = v % 3;
      C[3][j] = dot[v][p.a];
      C[4][j] = dot[v][p.b];
    }
  }
  C[3][18] = 1;
  C[4][19] = 3 - z;
  for (int i = 0; i < 5; i++)
    for (int j = 0; j < i; j++) {
      int h = 0;
      for (int u = 0; u < 20; u++)
        h += C[i][u] * C[j][u ^ 1] * (u & 1 ? 2 : 1);
      assert(h % 3 == 0);
    }
  // Gauge: choose the unique coset representative vanishing on the five pivots
  // of C.
  int piv[20], D[10][20] = {};
  assert(rref(C, 5, 20, piv) == 5);
  for (int i = 0; i < 5; i++) {
    D[i][piv[i]] = 1;
    for (int j = 0; j < 20; j++)
      D[5 + i][j] = C[i][j ^ 1] * (j & 1 ? 1 : 2) % 3;
  }
  assert(rref(D, 10, 20, piv) == 10);
  int B[10][20] = {}, f = 0;
  for (int j = 0; j < 20; j++) {
    bool free = true;
    for (int i = 0; i < 10; i++)
      if (piv[i] == j)
        free = false;
    if (free) {
      B[f][j] = 1;
      for (int i = 0; i < 10; i++)
        B[f][piv[i]] = (3 - D[i][j]) % 3;
      f++;
    }
  }
  // B spans the 10-dimensional complement in the symplectic dual.
  assert(f == 10);
  if (totalcodes == 1) {
    for (auto &row : C) {
      for (auto v : row)
        printf("%d", v);
      puts("");
    }
    for (auto &row : B) {
      for (auto v : row)
        printf("%d", v);
      puts("");
    }
  }
  using ull = unsigned long long;
  ull bad[243][4] = {};
  // A coset is forbidden if a translate vanishes on some four sites.
  for (auto &Q : quads) {
    int R[8][20] = {};
    for (int i = 0; i < 8; i++) {
      int j = Q[i];
      for (int k = 0; k < 5; k++)
        R[i][k] = C[k][j];
      for (int k = 0; k < 10; k++)
        R[i][k + 5] = B[k][j];
    }
    assert(rref(R, 8, 5, piv) == 5);
    // Bottom 3 equations after elimination of the five translation variables.
    // Split 10 quotient coordinates into two groups. Store negative syndromes
    // for the first group. Matching syndromes give all forbidden pairs.
    int synd[2][243];
    for (int k = 0; k < 2; k++) {
      int *row = synd[k];
      row[0] = 0;
      for (int i = 1, j = 5 + 5 * k; i < 243; i *= 3, j++) {
        int t = id(R[5][j], R[6][j], R[7][j]);
        if (!k)
          t = mul[2][t];
        for (int l = 0; l < i; l++) {
          row[i + l] = add[row[l]][t];
          row[2 * i + l] = add[row[i + l]][t];
        }
      }
    }
    ull match[27][4] = {};
    for (int i = 0; i < 243; i++)
      match[synd[1][i]][i / 64] |= 1ull << (i % 64);
    for (int i = 0; i < 243; i++)
      if (i <= fsub[0][i]) {
        auto t = match[synd[0][i]];
        for (int r = 0; r < 4; r++)
          bad[i][r] |= t[r];
      }
  }
  // Canonical projective sign for the first half of each coefficient vector.
  auto deep = [&](int i, int j) {
    if (i > fsub[0][i]) {
      i = fsub[0][i];
      j = fsub[0][j];
    }
    return !(bad[i][j / 64] >> (j % 64) & 1);
  };
  vector<Pair> v;
  for (int i = 0; i < 243; i++)
    if (i <= fsub[0][i])
      for (int j = 0; j < 243; j++)
        if ((i || j < fsub[0][j]) && deep(i, j))
          v.push_back({i, j});
  // Any active direction needs two different unordered decompositions.
  int supported = 0;
  for (auto x:v) {
    int products=0;
    for (auto y:v) {
      if(x.a==y.a && x.b==y.b) continue;
      products += deep(fadd[x.a][y.a], fadd[x.b][y.b]);
      products += deep(fsub[x.a][y.a], fsub[x.b][y.b]);
    }
    assert(products%2 == 0);
    supported += products>=4;
  }
  maxsupport=max(maxsupport,supported);
  if (totalcodes == 1) first_support = supported;
  long long ln = 0;
  if (!v.empty()) {
    for (auto x : v)
      for (auto y : v)
        if (deep(fadd[x.a][y.a], fadd[x.b][y.b]) &&
            deep(fsub[x.a][y.a], fsub[x.b][y.b]))
          ln++;
    assert(ln % 12 == 0);
    ln /= 12;
  }

  if (totalcodes == 1) first_count = int(v.size());
  maxdeep = max(maxdeep, int(v.size()));
  maxln = max(maxln, int(ln));

  if (ln >= 1)
    viable++;
}

// Mask of 108 normalized functionals (q is one of 4 directions, y one of 27).
// The new mask must meet each old one once and avoid all old pair
// intersections.
void dfs(int k, U seen, U twice, int a, int b, int c) {
  calls[k]++;
  // Final entry must zero both mixed sums.
  const auto &v = k == 8 ? key[k][a * 27 + b] : options[k];
  for (auto &p : v) {
    if ((p.m & twice) || __builtin_popcountll(p.m & seen) +
                                 __builtin_popcountll((p.m & seen) >> 64) !=
                             k)
      continue;
    chosen[k] = p;
    if (k == 8) {
      if ((p.z + c) % 3) {
        calls[9]++;
        test();
      }
      continue;
    }
    dfs(k + 1, seen | p.m, twice | (p.m & seen), add[a][p.x], add[b][p.y],
        (c + p.z) % 3);
  }
}
int main() {
  // Encode 3-vectors in radix three.
  for (int i = 0; i < 27; i++)
    for (int j = 0; j < 27; j++) {
      int x = i / 9, y = i / 3 % 3, z = i % 3, X = j / 9, Y = j / 3 % 3,
          Z = j % 3;
      add[i][j] = id(x + X, y + Y, z + Z);
      dot[i][j] = (x * X + y * Y + z * Z) % 3;
      cr[i][j] = id(y * Z - z * Y, z * X - x * Z, x * Y - y * X);
      if (i < 3)
        mul[i][j] = id(i * X, i * Y, i * Z);
    }
  initdeep();
  for (int k = 0; k < 6; k++) {
    for (auto &v : n) {
      int x, y, z;
      if (scanf("%d%d%d", &x, &y, &z) != 3)
        return 1;
      v = id(x, y, z);
    }
    for (int i = 0; i < 9; i++) {
      options[i].clear();
      for (auto &w : key[i])
        w.clear();
      vector<int> reps;
      for (int a = 0; a < 27; a++)
        if (a < add[a][n[i]] && a < add[a][mul[2][n[i]]])
          reps.push_back(a);
      // Gauge for planes 0, 1, 2 described in proof.md.
      int first = 0;
      for (int a : reps)
        if (dot[a][cr[n[0]][n[1]]] == 1) {
          first = a;
          break;
        }
      for (int a : reps)
        for (int b : reps) {
          if (i == 0 && (a || b))
            continue;
          if (i == 1 && (b || a != first))
            continue;
          if (i == 2) {
            if (!b)
              continue;
            int j = 0;
            while (!dot[b][cr[n[i]][j]])
              j++;
            if (dot[b][cr[n[i]][j]] != 1 || dot[a][cr[n[i]][j]])
              continue;
          }
          U m = 0;
          for (int t = 0; t < 4; t++)
            for (int h = 0; h < 3; h++) {
              int u = t < 3 ? add[a][mul[t][b]] : b;
              m |= U(1) << (27 * t + add[u][mul[h][n[i]]]);
            }
          Opt p = {m, a, b, cr[a][n[i]], cr[b][n[i]], dot[n[i]][cr[a][b]]};
          options[i].push_back(p);
          key[i][27 * mul[2][p.x] + mul[2][p.y]].push_back(p);
        }
    }
    maxsupport = maxdeep = maxln = viable = totalcodes = 0;
    for (auto &x : calls)
      x = 0;
    dfs(0, 0, 0, 0, 0, 0);
    assert(calls[9] == totalcodes);
    printf("%d %d %d %d %d %d %d\n", totalcodes, maxdeep, maxln, viable, first_count, maxsupport, first_support);
    fflush(stdout);
  }
}
"""

def parity_check():
    # E[chi] is (U+h*P)/2^r for a real parity bias h.
    # Compute U=sum chi and P=sum parity*chi in Z[omega].
    def sums(r, ones, twos):
        zeros = r-ones-twos
        U, P = [0]*3, [0]*3
        for i in range(ones+1):
            for j in range(twos+1):
                c = comb(ones,i)*comb(twos,j)
                t = (i+2*j)%3
                U[t] += c*2**zeros
                if zeros == 0:
                    P[t] += (-1)**(i+j)*c
        return [(v[0]-v[2], v[1]-v[2]) for v in (U,P)]
    for r in range(1,42,2):
        for ones in range(r+1):
            for twos in range(r+1-ones):
                (a,b),(c,d) = sums(r,ones,twos)
                require(a*a-a*b+b*b == 4**(r-ones-twos), "uniform character norm")
                require(2*a*c-a*d-b*c+2*b*d == 0, "parity orthogonality")
    (a,b),(c,d) = sums(2,2,0)
    require((3*a+c,3*b+d)==(0,0),"even complement cancellation control")
    print("Additive controls: parity orthogonality for odd complement sizes 1..41; "
          "size 2 cancels at bias 1/3 (control)")


def almost_uniform():
    # Scaled mean purities of an (m-1)-uniform seed are affine in t.
    for m in range(13,24,2):
        n = 2*m+1
        lo,hi = Q(0),Q(2,m-2)
        for j in range(0,n+1,2):
            a = b = 0
            for i in range(j+1):
                for k in range(n-j+1):
                    v = (-1)**i*comb(j,i)*comb(n-j,k)
                    h = min(i+k,n-i-k)
                    a += v*3**(m-h)
                    b += v*int(h==m)
            if b>0:
                lo = max(lo,Q(-a,b))
            elif b<0:
                hi = min(hi,Q(-a,b))
            else:
                require(a>=0,"unexpected constant shadow")
        require(lo>hi,"near-uniform qutrit feasibility")
        print(f"n={n} qutrit ({m-1})-uniformity impossible: t >= {lo}, t <= {hi}")
    for m in range(25,42):
        require(2*(m-11)>(comb(m+2,2)-3*(m+2))*Q(2,m-2),"large near-uniform bound")


def odd_shadow():
    for n,j,expected in ((13,12,-24),(17,16,-380),(19,16,-120),(21,20,-4616),(23,20,-2224)):
        shadow = sum((-1)**r*comb(j,r)*comb(n-j,s)*3**(n//2-min(r+s,n-r-s))
                     for r in range(j+1) for s in range(n-j+1))
        require(shadow == expected < 0, "odd qutrit shadow")
        print(f"Qutrit scaled shadow (n={n}, j={j}): {shadow}")
    for m in range(12,42):
        a = sum((-1)**(m+2-i)*comb(m+2,i)*3**(i-min(i,2*m+1-i)) for i in range(m+3))
        require(a == 2*(11-m) < 0, "odd qutrit per-set weight")
    print("Odd qutrit per-set weights negative at n=25,27,...,83")
    print("n=11 stabilizer exclusion uses Danielsen, Sec. VI (external classification).")

if __name__ == "__main__":
    controls()
    check_algebra()
    check_shadow()
    check_witness()
    check_ten_counts()
    check_ten_example()
    baseline()
    parity_check()
    almost_uniform()
    odd_shadow()
    odd_census()
    print("All exact checks passed.")
