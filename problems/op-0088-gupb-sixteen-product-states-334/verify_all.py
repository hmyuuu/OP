#!/usr/bin/env python3
"""OP-0088: no 16-state genuinely unextendible product basis exists in C^3 x C^3 x C^4.

Pure Python 3.8+ standard library. Exact integer and bitmask arithmetic only. No network.
    python3 -B verify_all.py [--jobs N]        (default: min(4, CPU count) processes)
Lemma numbers refer to proof.md. Exit status 0 only if every check behaves as stated.
Contributor: Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
"""
import argparse
import os
import random
import sys
from itertools import combinations, product
from multiprocessing import get_context

FULL16 = 0xffff
BITS = [tuple(i for i in range(16) if m >> i & 1) for m in range(1 << 16)]
POP = [len(b) for b in BITS]


def require(test, why):
    if not test:
        raise ValueError(why)


def canon(w, adj):
    """Canonical form of a weighted class graph (refinement plus individualization)."""
    n = len(w)
    best = [None]
    nb=[[j for j in range(n) if adj[i]>>j&1] for i in range(n)]
    def refine(col):
        while True:
            key=[(col[i],sorted(col[j] for j in nb[i])) for i in range(n)]
            rank={}
            for t in sorted(map(repr,key)): rank.setdefault(t,len(rank))
            new=[rank[repr(t)] for t in key]
            if len(rank)==len(set(col)): return new
            col=new
    def go(col):
        col=refine(col); cells={}
        for i,c in enumerate(col): cells.setdefault(c,[]).append(i)
        big=[c for c in sorted(cells) if len(cells[c])>1]
        if not big:
            inv=sorted(range(n),key=lambda i:col[i]); pos={v:i for i,v in enumerate(inv)}
            code=(tuple(w[v] for v in inv),tuple(sorted(tuple(sorted((pos[i],pos[j]))) for i in range(n) for j in nb[i] if i<j)))
            if best[0] is None or code<best[0]: best[0]=code
            return
        for v in cells[big[0]]:
            go([2*c+(i!=v) for i,c in enumerate(col)])
    go([-x for x in w]); return best[0]


def classes(largest_root=True):
    """Lemma 8: all 4-connected weighted class graphs of G_A, up to isomorphism.
    Fill the lowest unfinished class. Its new neighbours are taken in increasing index order."""
    out={}
    w=[];d=[];adj=[];two=[]   # two[x] = classes sharing a neighbour with x
    leaves=0
    def connected():
        n=len(w); allm=(1<<n)-1
        def sets(i,m,left):
            yield m
            for j in range(i,n):
                if w[j]<=left: yield from sets(j+1,m|1<<j,left-w[j])
        for T in sets(0,0,3):
            R=allm&~T; c=R&-R; f=c
            while f:
                g=0
                for i in range(n):
                    if f>>i&1: g|=adj[i]
                f=g&R&~c; c|=f
            if c!=R: return False
        return True
    def rec(v,last,tot):
        nonlocal leaves
        n=len(w)
        while v<n and d[v]==0: v+=1; last=-1
        if v==n:
            if tot==16:
                leaves+=1
                if all(a&(a-1) for a in adj) and connected(): out.setdefault(canon(w,adj),0)
            return
        for u in range(max(v,last)+1,n):
            if d[u]>=w[v] and d[v]>=w[u] and not adj[v]>>u&1:
                # C4-free: adding uv creates common neighbours v for (u, N(v)) and u for (v, N(u))
                if two[u]&adj[v] or two[v]&adj[u]: continue
                sv=[(x,two[x]) for x in range(n)]
                nv,nu=adj[v],adj[u]
                for x in range(n):
                    if nv>>x&1: two[x]|=1<<u; two[u]|=1<<x
                    if nu>>x&1: two[x]|=1<<v; two[v]|=1<<x
                adj[v]|=1<<u; adj[u]|=1<<v; d[v]-=w[u]; d[u]-=w[v]
                rec(v,u,tot)
                adj[v]&=~(1<<u); adj[u]&=~(1<<v); d[v]+=w[u]; d[u]+=w[v]
                for x,t in sv: two[x]=t
        for x in (range(1,min(w[0],16-tot,d[v])+1) if largest_root else range(w[0],min(16-tot,d[v])+1)):
            sv=two[:]
            for y in range(n):
                if adj[v]>>y&1: two[y]|=1<<n
            two.append(adj[v]); w.append(x); d.append(4-w[v]); adj.append(1<<v); adj[v]|=1<<n; d[v]-=x
            rec(v,n,tot+x)
            d[v]+=x; adj[v]&=~(1<<n); w.pop(); d.pop(); adj.pop(); two.pop(); two[:]=sv
    for x in range(1,5):
        w[:]=[x]; d[:]=[4]; adj[:]=[0]; two[:]=[0]
        rec(0,-1,x)
    return sorted(out), leaves


def closure(H, NT, common_sets):
    """Lemma 7. Each c is the common C-neighbourhood of a non-parallel pair. For every
    non-parallel a,b in c, all of c must be C-adjacent to all common neighbours of a,b.
    Returns the sets that lie on one 2-dimensional subspace, or None on a contradiction."""
    done, lines = set(), set()
    for c in common_sets:
        if not c & (c-1) or c in done:
            continue
        done.add(c)
        for a in BITS[c]:
            for b in BITS[NT[a] & c & ~((2 << a)-1)]:
                d = H[a] & H[b]
                if c & d or any(d & ~H[x] for x in BITS[c]):
                    return None
                lines.add(c)
                lines.add(d)
    return lines


class Tables:
    """Bitsets over all h in range(2^k), one bit per possible C-neighbourhood."""
    def __init__(self):
        self.sup, self.cache = {}, {}

    def superset(self, k, m):                 # { h : m is a subset of h }
        key = (k, m)
        if key not in self.sup:
            x = (1 << (1 << k)) - 1
            for b in BITS[m]:                 # h with bit b set: periodic pattern
                block = ((1 << (1 << b)) - 1) << (1 << b)
                width = 2 << b
                while width < (1 << k):
                    block |= block << width
                    width *= 2
                x &= block
            self.sup[key] = x
        return self.sup[key]

    def subset(self, k, m):                   # { h : h is a subset of m }
        key = (k, -1-m)
        if key not in self.sup:
            x = (1 << (1 << k)) - 1
            for b in range(k):
                if not m >> b & 1:
                    x &= ~self.superset(k, 1 << b)
            self.sup[key] = x
        return self.sup[key]

    def degree(self, k, base, low):           # low <= |base - h| <= 4, h subset of base
        key = ("deg", k, base, low)
        if key not in self.cache:
            x = 0
            h = base
            while True:
                if low <= POP[base ^ h] <= 4:
                    x |= 1 << h
                if not h:
                    break
                h = (h-1) & base
            self.cache[key] = x
        return self.cache[key]

    def line(self, k, L, NT):                 # h meets L in two non-parallel rows, misses some of L
        und = tuple(NT[i] & L for i in BITS[L])
        key = (k, L, und)
        if key not in self.cache:
            x = 0
            for i, n in zip(BITS[L], und):
                for j in BITS[n]:
                    if j > i:
                        x |= self.superset(k, 1 << i | 1 << j)
            self.cache[key] = x & ~self.superset(k, L)
        return self.cache[key]

    def pair(self, k, base, m):               # s = base - h meets the pair m in exactly one row
        key = ("pair", k, base, m)
        if key not in self.cache:
            if m & ~base:
                good = self.superset(k, m & base)
            else:
                good = self.superset(k, m) | (self.subset(k, FULL16 & ~m & ((1 << k)-1)))
            self.cache[key] = good
        return self.cache[key]


def bitlist(x):
    out = []
    while x:
        t = x & -x
        out.append(t.bit_length()-1)
        x ^= t
    return out


class Search:
    def __init__(self, A, use_c_rule=True, k0=7):
        self.A = A
        self.par = [sum(1 << j for j in range(16) if j != i and A[i] == A[j]) for i in range(16)]
        self.cod = [[POP[A[i] & A[j]] for j in range(16)] for i in range(16)]
        self.tau = sum(POP[p] for p in self.par)//2
        self.need = [[POP[(FULL16 >> k << k) & ~A[i] & ~(1 << i)] for i in range(16)] for k in range(17)]
        self.k0, self.c_rule = k0, use_c_rule
        self.stab = self.stabilizer()
        self.T = Tables()
        self.levels = [0]*17
        self.watch, self.seen = None, []
        self.found = None

    def stabilizer(self):
        """Permutations of the first k0 rows that extend to automorphisms of G_A."""
        A, k0, out = self.A, self.k0, []

        def extend(g, used):
            k = len(g)
            if k == 16:
                return True
            for v in (range(k0) if k < k0 else range(k0, 16)):
                if used >> v & 1 or any((A[k] >> j & 1) != (A[v] >> g[j] & 1) for j in range(k)):
                    continue
                ok = extend(g+[v], used | 1 << v)
                if ok and k+1 == k0:
                    out.append(tuple(g)+(v,))
                elif ok and k >= k0:
                    return True
            return k < k0-1
        extend([], 0)
        return out

    def minimal(self, B):
        k0 = self.k0
        for g in self.stab:
            r = [0]*k0
            for i in range(k0):
                t = 0
                for j in BITS[B[i]]:
                    t |= 1 << g[j]
                r[g[i]] = t
            if r < B:
                return False
        return True

    def run(self):
        self.rec(0, [], [], [], [], (), (), ())
        return self.levels

    def rec(self, k, B, H, NT, NB, FB, L, und):
        if self.found:
            return
        if k == self.k0 and not self.minimal(B):
            return
        self.levels[k] += 1
        if k == self.watch:
            self.seen.append(tuple(B))
            return
        if k == 16:
            self.found = B
            return
        T, Ak, bit = self.T, self.A[k], 1 << k
        base = (bit-1) & ~Ak
        # B-degree bookkeeping: 4 neighbours each, all still to be found later.
        need = self.need[k+1]
        ok = T.degree(k, base, max(0, 4-need[k]))
        for j in range(k):
            d = 4-POP[B[j]]
            if d == 0:                                # row j is full: k is not B-adjacent to j
                if base >> j & 1:
                    ok &= T.superset(k, 1 << j)
            elif d > need[j]:                         # row j needs k
                if not base >> j & 1:
                    return
                ok &= ~T.superset(k, 1 << j)
        for m in FB:
            ok &= T.pair(k, base, m)
        for l in L:
            ok &= ~T.line(k, l, NT)
        for h in bitlist(ok):
            c = self.child(k, base ^ h, h, B, H, NT, NB, FB, L, und)
            if c:
                self.rec(k+1, *c)

    def undecided(self, i, j, B, H, rem):
        """Could rows i,j still be parallel at C?"""
        if H[i] != H[j] or self.par[i] >> j & 1:
            return False
        ca, cb = self.cod[i][j], POP[B[i] & B[j]]
        if self.A[i] >> j & 1:
            return ca <= 1 and cb <= ca+1 <= cb+rem
        if B[i] >> j & 1:
            return 1 <= ca <= 2 and cb <= ca-1 <= cb+rem
        return False

    def child(self, k, s, h, B, H, NT, NB, FB, L, und):
        bit, rem = 1 << k, 15-k
        B, H, NT, NB = B[:], H[:], NT[:], NB[:]
        for j in BITS[s]:
            B[j] |= bit
        for j in BITS[h]:
            H[j] |= bit
        B.append(s)
        H.append(h)
        par = self.par[k]
        # --- site B: pairs known to be non-parallel, and their common neighbours
        chk = []
        nk = 0
        for j in range(k):
            for i in BITS[(bit-1) & ~NB[j] & ~((2 << j)-1)]:
                if B[i] != B[j]:
                    NB[i] |= 1 << j
                    NB[j] |= 1 << i
                    chk.append(B[i] & B[j])
            if B[j] != s or par >> j & 1:
                nk |= 1 << j
                NB[j] |= bit
                chk.append(B[j] & s)
        NB.append(nk)
        for j in BITS[s]:
            for i in BITS[s & NB[j] & ~((2 << j)-1)]:
                chk.append(B[i] & B[j])
        for c in chk:
            if c & (c-1) and c not in FB:
                if POP[c] > 2 or NB[BITS[c][0]] & c:
                    return None
                FB += (c,)
                if len(FB) > self.tau:
                    return None
        for c in FB:                                   # a forced parallel pair became non-parallel
            if NB[BITS[c][0]] & c:
                return None
        # --- site C
        if not self.c_rule:
            NT.append(0)
            return B, H, NT, NB, FB, L, und
        chk = []
        keep = []
        for i, j in und:
            if self.undecided(i, j, B, H, rem):
                keep.append((i, j))
            else:
                NT[i] |= 1 << j
                NT[j] |= 1 << i
                chk.append(H[i] & H[j])
        nk = 0
        for j in range(k):
            if self.undecided(j, k, B, H, rem):
                keep.append((j, k))
            else:
                nk |= 1 << j
                NT[j] |= bit
                chk.append(H[j] & h)
        NT.append(nk)
        for j in BITS[h]:
            for i in BITS[h & NT[j] & ~((2 << j)-1)]:
                chk.append(H[i] & H[j])
        new = closure(H, NT, chk)
        if new is None:
            return None
        if new:
            lines = set(L) | new
            L = tuple(l for l in lines if not any(l != m and l & ~m == 0 for m in lines))
        return B, H, NT, NB, FB, L, keep


# ---------------------------------------------------------------- certificate
# One entry per class graph: sixteen 4-digit hex rows of G_A in search order, then the
# number of B-patterns that survive at levels 0..16.
CERTIFICATE = [
    ("ca0060a091800d403240a40244185006280c1811806803090294013200c30425",
     [1, 1, 2, 8, 57, 571, 4205, 23198, 112719, 295664, 281750, 130097, 43313, 4071, 20, 0, 0]),
    ("234046801c408980f000f0000a05480a24098043110600cc0434013100b20238",
     [1, 1, 2, 8, 63, 752, 7086, 16036, 62856, 116254, 92360, 27744, 2740, 323, 9, 0, 0]),
    ("25401b0082c05480e800e8000605900c3003084640490232018a0131043800b4",
     [1, 1, 2, 8, 63, 752, 7086, 8173, 30494, 59313, 51801, 11781, 5524, 148, 0, 0, 0]),
    ("88a049402580d200d2000e013802a0054406203811240063045802c4011a0099",
     [1, 1, 2, 8, 63, 730, 6010, 10077, 37962, 58851, 103606, 30922, 6088, 932, 16, 0, 0]),
    ("a0c07400740099000e804340822148112828107080160198020e010700a60449",
     [1, 1, 2, 8, 62, 732, 7086, 8173, 29707, 59369, 52138, 31459, 6759, 1045, 15, 0, 0]),
    ("0f000f0044c0f000f000328038048424880340230087014300780078021c0198",
     [1, 1, 2, 8, 62, 714, 7148, 8694, 23731, 40441, 36143, 16414, 2339, 565, 6, 0, 0]),
    ("4d00d0802380b800b8004d0096004206202504c402610039005a011c00a3005a",
     [1, 1, 2, 8, 63, 744, 7340, 5469, 10559, 18949, 13393, 5873, 2539, 573, 3, 0, 0]),
    ("84062209980138021e00e1001e00e10044a040520151005c005c00aa03a000a5",
     [1, 1, 1, 2, 8, 123, 2564, 9657, 24448, 41472, 38691, 21234, 9697, 202, 0, 0, 0]),
    ("f000c4100e80f00025020e80c900282412501124003600e403090099004b004b",
     [1, 1, 2, 8, 62, 416, 5894, 8981, 28143, 40684, 33951, 17269, 2494, 123, 1, 0, 0]),
    ("384085808580e200e2001e00580144061806203800a601610161021900d8001e",
     [1, 1, 2, 8, 62, 716, 7108, 7685, 22964, 31100, 38391, 19340, 4231, 44, 0, 0, 0]),
    ("94806a0094806a00c1400d40303082053030408a0825042a0145014a021a0095",
     [1, 1, 2, 8, 60, 714, 7016, 4295, 16091, 28951, 37972, 13807, 2293, 104, 4, 0, 0]),
    ("1b00e4005060e4001b0006848884506028118031202a01510095050a008e024a",
     [1, 1, 2, 8, 62, 714, 5894, 4288, 13330, 27655, 24708, 11018, 1500, 31, 0, 0, 0]),
    ("52409500950068808a40688024111828c0062411024600b80087026801290116",
     [1, 1, 2, 8, 62, 742, 7016, 4295, 17320, 44573, 23519, 12877, 3128, 176, 0, 0, 0]),
    ("3300c280c900f0003c00c2803c0005220485082301d0025400590059002e002e",
     [1, 1, 2, 8, 63, 766, 8352, 5558, 10884, 15417, 14401, 8988, 3281, 429, 0, 0, 0]),
    ("0780ca00ca003c003c0030c0c1203021c04104070219001e00b800b801460146",
     [1, 1, 2, 8, 62, 720, 7240, 4145, 11734, 15513, 13474, 5351, 2187, 156, 0, 0, 0]),
    ("32100f000f00f0003101f0004c808c404016800700c600c600390039016802a8",
     [1, 1, 2, 8, 62, 412, 5690, 8196, 17005, 29532, 25006, 10612, 1126, 358, 0, 0, 0]),
    ("28062c01c08139003900c600c600d004121805600262001b0198001b00e400e4",
     [1, 1, 1, 2, 16, 228, 3980, 8071, 21646, 35066, 30811, 16094, 4922, 223, 0, 0, 0]),
    ("47000c0cc082c082b40078008b000c0c30413041009300e203300330002d005c",
     [1, 1, 2, 4, 16, 228, 4056, 4686, 15411, 33730, 21942, 10874, 2110, 302, 0, 0, 0]),
    ("58801d00e0080074e0088608860838011a024160206201830183049402150074",
     [1, 1, 2, 8, 32, 228, 2418, 2791, 14419, 28909, 41570, 13907, 4688, 272, 8, 0, 0]),
    ("f000f0000f003820c28031080f00c4100464085401c4024c002b002b00930093",
     [1, 1, 2, 8, 62, 738, 5966, 8196, 16929, 31608, 27609, 13856, 2603, 744, 24, 0, 0]),
    ("0d022c01c300c300f000f0000e801c40100d204c00c300c301b00232003c003c",
     [1, 1, 1, 4, 32, 414, 5852, 8584, 18346, 31716, 23625, 13812, 1532, 130, 0, 0, 0]),
    ("07805c005c00e200e2000780b800a0211821003900270146014600d8001e00d8",
     [1, 1, 2, 8, 62, 720, 6744, 2324, 4644, 5764, 5390, 3137, 1723, 24, 0, 0, 0]),
    ("1d00e1001d009a0066009a006600e100008700780055002d002d00d200d200aa",
     [1, 1, 2, 8, 62, 744, 7712, 2559, 5519, 4632, 3787, 2774, 1257, 26, 0, 0, 0]),
    ("0f0084180f0018821882f000f0008418600560050087001d00780360036000e2",
     [1, 1, 2, 8, 32, 222, 3904, 2009, 6068, 11797, 4848, 1148, 100, 10, 0, 0, 0]),
    ("0e800e80cc00cc0032803280f0000033f0000033000f000f01700170014c014c",
     [1, 1, 2, 8, 60, 716, 7604, 2824, 6264, 7060, 5132, 3154, 482, 76, 0, 0, 0]),
]


def decode(text):
    require(len(text) == 64, "certificate row length")
    return [int(text[4*i:4*i+4], 16) for i in range(16)]


def class_form(A):
    """Check that A is a 4-regular graph and return the canonical form of its class graph."""
    for i in range(16):
        require(POP[A[i]] == 4 and not A[i] >> i & 1, "G_A is not 4-regular")
        require(all(A[j] >> i & 1 for j in BITS[A[i]]), "G_A is not symmetric")
    reps = [i for i in range(16) if A.index(A[i]) == i]
    w = [A.count(A[i]) for i in reps]
    adj = [sum(1 << t for t, j in enumerate(reps) if A[i] >> j & 1) for i in reps]
    return canon(w, adj)


def check_cover(cert, forms):
    got = sorted(class_form(decode(text)) for text, _ in cert)
    require(got == forms, "certificate does not list every class graph exactly once")


def task(arg):
    if arg == "enumerate":
        return arg, classes()
    if arg == "minimal-root":
        return arg, classes(largest_root=False)
    S = Search(decode(CERTIFICATE[arg][0]))
    levels = S.run()
    return arg, (levels, len(S.stab), S.tau, S.found)


# ---------------------------------------------------------------- controls
def reject(name, expected, function, *args):
    try:
        function(*args)
    except ValueError as exc:
        require(expected in str(exc), "wrong rejection reason for %s: %s" % (name, exc))
        print("REJECT  %s (%s)" % (name, exc))
        return
    raise ValueError("false acceptance: " + name)


def counting():
    dims = (3, 3, 4)
    caps = [16 - 36//d for d in dims]
    require(caps == [4, 4, 7] and sum(caps) == 15, "degree caps")
    require([t for t in product(*(range(c+1) for c in caps)) if sum(t) >= 15] == [(4, 4, 7)], "saturation")
    require(min(m for m in range(1, 36) if m-1 <= sum(m - 36//d for d in dims)) == 16, "counting bound")
    print("PASS  at 16 rows every row has degrees exactly (4,4,7), and the three graphs partition K_16")
    # Lemma 9: C-parallel rows i,j that are adjacent at A. alpha, beta = common neighbours at A, B.
    sols = [(a, b) for a in range(4) for b in range(5) if a + 2*(3-a) + b == 7 and b == 4-(3-a) and b <= 2]
    require(sols == [(0, 1), (1, 2)], "parallel pair profile")
    print("PASS  C-parallel, A-adjacent rows have (alpha,beta) in", sols)


def sample(dim, rng, count):
    """Distinct projective points with coordinates in {0,1,-1,i,-i}, first nonzero coordinate 1."""
    units = [(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)]
    pool = []
    for v in product(units, repeat=dim):
        lead = next((z for z in v if z != (0, 0)), None)
        if lead == (1, 0):
            pool.append(v)
    return rng.sample(pool, count)


def orthogonal(a, b):
    re = sum(x*u + y*v for (x, y), (u, v) in zip(a, b))
    im = sum(x*v - y*u for (x, y), (u, v) in zip(a, b))
    return re == im == 0


def closure_on_points(points):
    n = len(points)
    H = [sum(1 << j for j in range(n) if orthogonal(points[i], points[j])) for i in range(n)]
    NT = [((1 << n)-1) & ~(1 << i) for i in range(n)]
    return closure(H, NT, [H[i] & H[j] for i, j in combinations(range(n), 2)])


def geometry():
    rng = random.Random(88)
    squares = 0
    for _ in range(4000):
        lines = closure_on_points(sample(4, rng, 16))
        require(lines is not None, "closure rule rejected genuine vectors of C^4")
        squares += bool(lines)
    require(squares > 1000, "closure rule was hardly exercised")
    print("PASS  closure rule accepts 4000 random 16-point sets in C^4 (%d contain a 4-cycle)" % squares)
    # e_i and e_i +- e_j in C^5: 25 points with many orthogonal pairs.
    pool = [tuple((int(t == i), 0) for t in range(5)) for i in range(5)]
    pool += [tuple((int(t == i) + e*int(t == j), 0) for t in range(5))
             for i, j in combinations(range(5), 2) for e in (1, -1)]
    bad = sum(closure_on_points(rng.sample(pool, 12)) is None for _ in range(1000))
    require(bad > 100, "closure rule should fail in C^5")
    print("REJECT  %d of 1000 random 12-point sets in C^5 (the rule is specific to dimension 4)" % bad)
    flat = [p[:4] for p in pool if p[4] == (0, 0)]
    require(len(flat) == 16 and closure_on_points(flat) is not None, "C^4 part of the pool")
    print("PASS  the 16 points of that pool inside C^4 satisfy the rule")
    # Lemma 6 on all points of the C^3 pool: two distinct points share at most one orthogonal point.
    pts = sample(3, rng, 31)
    N = [{j for j, q in enumerate(pts) if orthogonal(p, q)} for p in pts]
    require(max(len(N[i] & N[j]) for i, j in combinations(range(31), 2)) == 1, "C^3 rule")
    print("PASS  in C^3 two distinct points share at most one orthogonal point (all 31 points of the pool)")


def reference_patterns(A, n):
    """Direct implementation of all rules on complete patterns. No increments and no bitsets."""
    par = lambda i, j: A[i] == A[j]
    free = [(i, j) for i, j in combinations(range(n), 2) if not A[i] >> j & 1]
    tau = sum(par(i, j) for i, j in combinations(range(16), 2))
    left = [sum(1 for v in range(n, 16) if not A[i] >> v & 1) for i in range(n)]
    out = set()
    for choice in product((0, 1), repeat=len(free)):
        B = [0]*n
        H = [0]*n
        for (i, j), c in zip(free, choice):
            t = B if c else H
            t[i] |= 1 << j
            t[j] |= 1 << i
        if any(not 0 <= 4 - bin(B[i]).count("1") <= left[i] for i in range(n)):
            continue
        apart = lambda i, j: B[i] != B[j] or par(i, j)
        forced = {B[i] & B[j] for i, j in combinations(range(n), 2) if apart(i, j)}
        forced = {c for c in forced if c & (c-1)}
        if len(forced) > tau or any(len(BITS[c]) > 2 or apart(*BITS[c]) for c in forced):
            continue

        def distinct(i, j):
            if H[i] != H[j] or par(i, j):
                return True
            a, b, r = bin(A[i] & A[j]).count("1"), bin(B[i] & B[j]).count("1"), 16-n
            if A[i] >> j & 1:
                return not (a in (0, 1) and b <= a+1 <= b+r)
            return not (a in (1, 2) and b <= a-1 <= b+r)
        good = True
        for i, j in combinations(range(n), 2):
            c = H[i] & H[j]
            if c & (c-1) and distinct(i, j):
                for a, b in combinations(BITS[c], 2):
                    if distinct(a, b):
                        d = H[a] & H[b]
                        good = good and not c & d and all(H[x] & d == d for x in BITS[c])
        if good:
            out.add(tuple(B))
    return out


def engine():
    for g, n in ((0, 6), (12, 6), (21, 6), (24, 6)):
        A = decode(CERTIFICATE[g][0])
        S = Search(A)
        S.watch = n
        S.run()
        ref = reference_patterns(A, n)
        require(ref <= set(S.seen), "incremental search lost a valid pattern")
        require(len(S.seen) == len(set(S.seen)), "repeated pattern")
        print("PASS  graph %d level %d: search keeps all %d patterns allowed by the direct reference (%d kept)"
              % (g, n, len(ref), len(S.seen)))


def without_c_rule(g):
    """Negative control: drop the C^4 rule. The same engine must now reach level 16."""
    A = decode(CERTIFICATE[g][0])
    S = Search(A, use_c_rule=False)
    S.run()
    B = S.found
    require(B is not None, "search without the C rule found nothing, so the engine is vacuous")
    H = [FULL16 & ~A[i] & ~B[i] & ~(1 << i) for i in range(16)]
    for i in range(16):
        require(not A[i] & B[i] and (POP[A[i]], POP[B[i]], POP[H[i]]) == (4, 4, 7), "degrees")
        require(all(X[j] >> i & 1 for X in (A, B, H) for j in BITS[X[i]]), "symmetry")
    # Lemma 3: at 16 rows, parallel means equal neighbourhoods. So every pair is decided.
    for X in (A, B):
        for i, j in combinations(range(16), 2):
            if X[i] != X[j]:
                require(len({X[t] for t in BITS[X[i] & X[j]]}) <= 1, "C^3 rule")
    NT = [sum(1 << j for j in range(16) if H[i] != H[j]) for i in range(16)]
    c4 = closure(H, NT, [H[i] & H[j] for i, j in combinations(range(16), 2) if H[i] != H[j]])
    print("PASS  graph %d without the C^4 rule: search reaches 16 rows, degrees (4,4,7), both C^3 graphs valid" % g)
    require(c4 is None, "unexpected: complete partition satisfies the C^4 rule")
    return True


def controls(forms):
    geometry()
    engine()
    for g in (21, 24):
        without_c_rule(g)
        print("REJECT  that partition violates the C^4 rule (Lemma 7)")
    reject("certificate with one class graph removed", "every class graph", check_cover, CERTIFICATE[:-1], forms)
    reject("certificate with one class graph repeated", "every class graph", check_cover,
           CERTIFICATE[:-1] + CERTIFICATE[:1], forms)
    text = CERTIFICATE[5][0]
    flipped = "%04x" % (int(text[:4], 16) ^ 0x8000) + text[4:]
    reject("certificate with one edge bit flipped", "G_A is not", check_cover, [(flipped, None)], forms)
    # Circulant C_16(1,2) is 4-regular but breaks the C^3 rule.
    circ = "".join("%04x" % sum(1 << (i+s) % 16 for s in (1, 2, 14, 15)) for i in range(16))
    reject("4-regular graph outside the list", "every class graph", check_cover,
           CERTIFICATE[:-1] + [(circ, None)], forms)
    def compare(levels, g):
        require(levels == CERTIFICATE[g][1], "level counts differ from the certificate")
    wrong = CERTIFICATE[24][1][:]
    wrong[9] += 1
    reject("altered level count", "level counts differ", compare, wrong, 24)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--jobs", type=int, default=min(4, os.cpu_count() or 1))
    jobs = max(1, ap.parse_args().jobs)
    counting()
    # Long searches first. Results are printed in a fixed order.
    order = sorted(range(len(CERTIFICATE)), key=lambda g: -sum(CERTIFICATE[g][1]))
    work = order[:1] + ["enumerate", "minimal-root"] + order[1:]
    if jobs == 1:
        res = dict(map(task, work))
    else:
        with get_context("spawn").Pool(jobs) as pool:
            res = dict(pool.imap_unordered(task, work, chunksize=1))
    forms, leaves = res["enumerate"]
    require(len(forms) == 25, "expected 25 class graphs")
    require(max(max(w) for w, _ in forms) == 2, "parallel classes have at most two rows")
    print("PASS  Lemma 8: %d class graphs for G_A (from %d closed labelled graphs), largest class 2" % (len(forms), leaves))
    require(res["minimal-root"][0] == forms, "second enumeration differs")
    print("PASS  second enumeration, rooted at a smallest class, gives the same 25 (from %d)" % res["minimal-root"][1])
    check_cover(CERTIFICATE, forms)
    print("PASS  certificate lists each of the 25 class graphs exactly once")
    total = 0
    for g, (_, expected) in enumerate(CERTIFICATE):
        levels, stab, tau, found = res[g]
        require(found is None and levels[16] == 0, "graph %d has a surviving pattern" % g)
        require(levels == expected, "graph %d: level counts differ from the certificate" % g)
        total += sum(levels)
        last = max(k for k in range(17) if levels[k])
        print("PASS  graph %2d: %2d parallel pairs, symmetry %2d, %6d patterns, none beyond %d rows"
              % (g, tau, stab, sum(levels), last))
    print("PASS  Theorem search: %d patterns over 25 graphs, 0 reach 16 rows" % total)
    controls(forms)
    print("RESULT  no 16-state GUPB exists in C^3 x C^3 x C^4. Hence 17 <= m_min(3,3,4) <= 23.")


if __name__ == "__main__":
    try:
        main()
    except ValueError as error:
        print("FAIL  "+str(error), file=sys.stderr)
        sys.exit(1)
