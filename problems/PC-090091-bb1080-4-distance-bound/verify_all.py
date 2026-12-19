#!/usr/bin/env python3
"""PC-90091. Standalone verifier, Python >=3.10, c++ with C++17 support.

Run python3 verify_all.py inside this directory. When tree34.bin is absent,
the untrusted producer is compiled from the string below to regenerate it in
a temporary directory. The consumer is a separate program. It accepts no
prune counts, target number of nodes, or precomputed algebra results.
"""
import os
for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"

import argparse
import hashlib
from pathlib import Path
import subprocess
import sys
import tempfile

BASE = Path(__file__).resolve().parent
A = ((15, 0), (0, 13), (0, 14))
B = ((0, 23), (9, 0), (17, 0))
DIGESTS = (
    "07a8c382a2274214d734458812d4820aaa989eee43479bca47d9b22b493e21b2",
    "d71244b60ae08179b5dfe6ad05baec8bf64aa232aaa87212abee8b3fdc62f88e",
)
W = (14,28,37,51,80,140,182,186,200,242,258,268,314,320,328,343,380,403,422,426,
     440,463,475,479,482,498,508,521,531,535,568,585,586,641,642,744,746,817,818,
     819,820,924,966,997,998,1022,1069,1070)


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def word(points):
    v = 0
    for q in points:
        require(q >= 0 and not ((v >> q) & 1), "negative or repeated index")
        v |= 1 << q
    return v


def extend(pivots, v):
    while v:
        i = v.bit_length() - 1
        if i not in pivots:
            pivots[i] = v
            return True
        v ^= pivots[i]
    return False


def span(rows):
    b = {}
    for v in rows:
        extend(b, v)
    return b


def orthogonal(rows, size):
    b = span(rows)
    order = sorted(b)
    for k in range(size):
        if k in b:
            continue
        v = 1 << k
        for i in order:
            v |= (((b[i] & v).bit_count() & 1) << i)
        yield v


def dot(a, b):
    return (a & b).bit_count() & 1


def verify_logical(stabs, checks, q, wt):
    require(len(q) == wt and all(0 <= j < 2*len(stabs) for j in q), "size/range")
    v = word(q)
    require(all(dot(v, r) == 0 for r in checks), "nonzero syndrome")
    b = span(stabs)
    require(extend(b, v), "stabilizer")
    return len(b)


def audit(n, m, verbose):
    h = n*m

    def move(q, di, dj, reflect=False):
        half, t = divmod(q, h)
        i, j = divmod(t, m)
        if reflect:
            half, i, j = 1-half, -i, -j
        return half*h + (i+di) % n * m + (j+dj) % m

    def rows(c, d, sign):
        return [tuple(move(q + t*h, sign*i, sign*j)
                      for t, shifts in enumerate((c, d)) for i, j in shifts)
                for q in range(h)]

    x = rows(A, B, 1)
    z = rows(B, A, -1)
    hx, hz = list(map(word, x)), list(map(word, z))
    for rows0, masks in ((x, hx), (z, hz)):
        for i in range(6):
            require(sorted(r[i] for r in rows0) == list(range(i//3*h, (i//3+1)*h)),
                    "each slot must be a permutation")
        for a, b in [(1, 0), (0, 1)]:
            require(all(tuple(move(q, a, b) for q in r) == rows0[move(j, a, b)]
                        for j, r in enumerate(rows0)), "translation")
        require(all((a & b).bit_count() <= 1
                    for i, a in enumerate(masks) for b in masks[:i]), "repeated pair")
    require(all(not dot(a, b) for a in hx for b in hz), "CSS")
    inv = [move(q, 0, 0, True) for q in range(2*h)]
    require(all(inv[inv[q]] == q for q in range(2*h)), "inversion")
    require({word(inv[q] for q in r) for r in x} == set(hz), "dual map")
    require(len(span(hx)) == len(span(hz)) == h-2, "ranks")

    if h == 540:
        for mask, digest in zip((hx, hz), DIGESTS):
            dense = "".join(" ".join(str((r >> i) & 1) for i in range(2*h))+"\n"
                            for r in mask).encode("ascii")
            require(hashlib.sha256(dense).hexdigest() == digest, "source digest")
        sparse = BASE / "input_rows.txt"
        if sparse.exists():
            require([word(map(int, r.split())) for r in sparse.read_text().splitlines()]
                    == hx + hz, "downloaded source rows")
        if verbose:
            print("Frozen Hx SHA256", DIGESTS[0])
            print("Frozen Hz SHA256", DIGESTS[1])
            print("CSS, degree 3, pair uniqueness, translation and dual map verified")
            print("ranks Hx Hz", len(span(hx)), len(span(hz)), "k", 2*h-2*(h-2))
        wfile = BASE / "GH146.txt"
        if wfile.exists():
            require(tuple(map(int, wfile.read_text().split())) == W, "source witness")
        sx = verify_logical(hx, hz, W, 48)
        sz = verify_logical(hz, hx, [inv[q] for q in W], 48)
        if verbose:
            print("X and Z witnesses, weights 48 48, zero syndromes, extended ranks",sx,sz)
        for bad, reason in ((W[:-1],"nonzero syndrome"), (x[0],"stabilizer")):
            try:
                verify_logical(hx, hz, bad, len(bad))
            except ValueError as e:
                require(str(e) == reason, "wrong rejection")
                if verbose:
                    print("Negative logical control rejected,", e)
            else:
                raise ValueError("accepted false logical")

    # Separate the three independent blocks on the second half.
    block_stats = []
    for a in range(3):
        sub = [word((q % h)//(3*m)*m+q % m for q in r[3:]) for r in z if r[3]//m % 3 == a]
        require(len(sub) == h//3 and all(q//m % 3 == r[3]//m % 3 for r in z for q in r[3:]),
                "bad block decomposition")
        ker = list(orthogonal(sub, h//3))
        values = [0]
        for v in ker:
            values += [v ^ w for w in values]
        block_stats.append((len(ker), min(w.bit_count() for w in values[1:])))
    require(block_stats == ([(12,66)] if h==540 else [(6,22)])*3, "one-half distance")
    if verbose:
        print("Grid", n, "x", m, "second-half blocks (nullity, minimum)", block_stats)

    # Detect an X logical by pairing with ker(H_X) modulo row(H_Z).
    full = span(hz)
    labels = [v for v in orthogonal(hx, 2*h) if extend(full, v)]
    require(len(labels)==4 and len(full)==2*h-len(span(hx)), "completeness")
    require(all(not dot(v, r) for v in labels for r in hx), "label check")
    tags = [sum(((v >> q) & 1) << j for j, v in enumerate(labels)) for q in range(2*h)]

    # In the checker the order is computed here by breadth-first traversal.
    through = [[] for _ in range(2*h)]
    for j, r in enumerate(z):
        for q in r:
            through[q].append(j)
    dist = {j: 0 for j in through[0]}
    queue = list(dist)
    for j in queue:
        for q in z[j]:
            for k in through[q]:
                if k not in dist:
                    dist[k] = dist[j]+1
                    queue.append(k)
    require(len(dist) == h, "row graph")
    perm = sorted(range(h), key=lambda j: (-dist[j], j))

    def payload(w, reader):
        lines = [f"{h} {w}" if reader else f"{n} {m} {w}"]
        lines.extend(" ".join(map(str,z[perm[j] if reader else j]+x[j])) for j in range(h))
        lines.append(" ".join(map(str,tags)))
        return ("\n".join(lines)+"\n").encode("ascii")
    return payload, hx, hz


def compile_cpp(directory, name, text):
    src = directory / (name + ".cc")
    exe = directory / name
    src.write_text(text)
    cmd = [os.environ.get("CXX","c++"),"-O3","-std=c++17",str(src),"-o",str(exe)]
    subprocess.run(cmd, check=True)
    return exe


def run(exe, tree, data, code=0):
    r = subprocess.run([str(exe), str(tree)], input=data, capture_output=True)
    require(r.returncode == code, f"{exe.name} exited {r.returncode}, expected {code}\n"
            + r.stdout.decode() + r.stderr.decode()[-800:])
    return r


def reference(data, proof=None):
    """Slow pure Python cross-check. Rebuild each node from sets.

    The native checker tests validity. This stronger diagnostic also requires
    byte-for-byte agreement with the deterministic producer. A file object
    streams the main proof. For the small controls we return the encoded tree.
    """
    from collections import Counter
    lines = [list(map(int, row.split())) for row in data.splitlines()]
    h, cap = lines[0]
    Z = [r[:6] for r in lines[1:-1]]
    X = [frozenset(r[6:]) for r in lines[1:-1]]
    rowsets = list(map(frozenset, Z))
    adjacent = [[] for _ in range(2*h)]
    touching = [[] for _ in range(2*h)]
    for i in range(h):
        for q in Z[i]:
            adjacent[q].append(i)
        for q in X[i]:
            touching[q].append(X[i])
    stars = [[next(Z[r] for r in adjacent[q] if Z[r][j] == q)
              for j in (1,2,0)] for q in range(h)]
    pivots = span(map(word,X))
    count = closed = buf = 0
    records = bytearray()
    logicals = []

    def write(v):
        if proof is None:
            records.append(v)
        else:
            require(proof.read(1) == bytes([v]), "reference tree mismatch")

    def emit(split):
        nonlocal count, buf
        buf |= split << (count % 8)
        count += 1
        if count % 8 == 0:
            write(buf)
            buf = 0

    def visit(path, excluded, root=None):
        nonlocal closed
        S = set(path)
        odd = set()
        forbidden = excluded | S
        for q in S:
            odd.symmetric_difference_update(adjacent[q])
            for g in touching[q]:
                chosen = g & S
                if len(chosen) < 2:
                    continue
                for x in g - S:
                    v = chosen | {x}
                    if len(v) > 3 or sum(y < h for y in v) >= 2:
                        forbidden.add(x)

        def key(q):
            return tuple(max((j for j,x in enumerate(r) if x != q and x in S),
                             default=0) for r in stars[q])

        if len(S) < 4:
            split = stars[0][len(S)-1]
        else:
            if root is None:
                root = key(0)
            if any(key(q) > root for q in S if q < h):
                emit(0)
                return
            for q in S:
                if q<h:
                    forbidden.update(x for i,x in enumerate(stars[q][0])
                                     if i > root[0] and x!=q)
                for r in adjacent[q]:
                    if Z[r][1]!=q and Z[r].index(q)>root[0]:
                        forbidden.add(Z[r][1])
            if not odd:
                emit(0)
                closed += 1
                if extend(pivots.copy(),word(S)):
                    logicals.append(path)
                return
            candidates = {r: rowsets[r] - forbidden for r in sorted(odd)}
            if not all(candidates.values()):
                emit(0)
                return
            groups, union = [], set()
            for opts in candidates.values():
                if union.isdisjoint(opts):
                    groups.append(opts)
                    union.update(opts)
            extra = cap - len(S) - len(groups)
            if extra < 0:
                emit(0)
                return
            if extra < 10:
                mult = Counter(r for q in union for r in adjacent[q] if r not in odd)
                cost = [min(sum(mult[r]==1 for r in adjacent[q]) for q in opts)
                        for opts in groups]
                if max(cost) > extra or sum(cost) > 3*extra:
                    emit(0)
                    return
            split = Z[min(candidates,key=lambda r: len(candidates[r]))]
        emit(1)
        for q in reversed(split):
            if q not in forbidden:
                visit(path+(q,),forbidden,root)
                forbidden.add(q)

    visit((0,),set())
    if count%8:
        write(buf)
    if proof is not None:
        require(not proof.read(1),"reference trailing bytes")
    return records, count, closed, logicals


def controls(tmp, consumer, producer):
    small, hx, hz = audit(9,15,True)
    tree = tmp / "small.bin"
    for w in (14,16):
        expected, count, closed, hits = reference(small(w,True))
        require(bool(hits) == (w==16), "reference control")
        for q in hits:
            verify_logical(hx,hz,q,16)
        print("Pure Python control",w,"nodes",count,"zero syndromes",closed,"logicals",len(hits))
        if consumer is None:
            continue
        run(producer, tree, small(w,False))
        require(tree.read_bytes()==expected,"reference bit mismatch")
        result = run(consumer, tree, small(w,True), 1 if w==16 else 0)
        print("Control cap",w)
        print(result.stdout.decode(),end="")
        if w==16:
            supports = [list(map(int, line.split()[1:])) for line in
                        result.stdout.splitlines() if line.startswith(b"LOGICAL ")]
            require(supports, "false exclusion at 16")
            for q in supports:
                verify_logical(hx,hz,q,16)
            print("False exclusion at 16 rejected, support independently validated")
    if consumer is None:
        return
    good = tree.read_bytes()
    for label, corrupt in (("early cut",bytes([good[0] ^ 8])+good[1:]),
                           ("truncated",good[:-1]),("trailing byte",good+b"\0")):
        tree.write_bytes(corrupt)
        error = run(consumer,tree,small(16,True),2).stderr.decode().strip()
        require(error.startswith("INVALID"), "rejection message")
        print("Mutation", label, error)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--controls-only", action="store_true", help="skip the full tree")
    p.add_argument("--tree", type=Path, help="read a specified existing proof file")
    p.add_argument("--generate", type=Path, help="write a fresh proof file and verify it")
    p.add_argument("--pure",action="store_true",help="slow Python reference, no compiler")
    args = p.parse_args()
    require(not (args.tree and args.generate),"choose at most one path")
    data, _, _ = audit(18,30,True)
    with tempfile.TemporaryDirectory(dir=BASE) as work:
        tmp = Path(work)
        if args.pure:
            require(not args.generate,"--pure reads an existing proof")
            controls(tmp,None,None)
            if not args.controls_only:
                with (args.tree or BASE / "tree34.bin").open("rb") as proof:
                    _,count,closed,hits = reference(data(34,True),proof)
                require(not hits,"logical encountered")
                print("Python verified",count,"nodes",closed,"zero syndromes, no logical")
            return
        consumer = compile_cpp(tmp,"checker",CHECKER)
        producer = compile_cpp(tmp,"generator",GENERATOR)
        controls(tmp,consumer,producer)
        if args.controls_only:
            return
        tree = args.tree or args.generate or (BASE / "tree34.bin")
        if args.generate or (not args.tree and not tree.exists()):
            if not args.generate:
                tree = tmp / "generated.bin"
            require(not tree.exists(),"will not overwrite a proof")
            run(producer,tree,data(34,False))
        # The next line of output comes verbatim from the full proof reader.
        sys.stdout.flush()
        result = run(consumer,tree,data(34,True))
        print(result.stdout.decode(),end="")


# Independent proof reader. It uses the tree as instructions and validates
# the logical justification of every leaf, with no generator output totals.
CHECKER = r'''
// A proof consumer. The input tree decides whether to split or prove a leaf.
// All row orders and slots are supplied by the Python input builder.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <algorithm>
using namespace std;
using U = uint64_t;
constexpr int H = 540;
struct Point { int row, bit; };
struct Pair { int x, y; };
int h, limit, detector[2*H], X[H][6], Z[H][6];
Point xAt[2*H][3], zAt[2*H][3];
Pair nbr[H][6];
int rootKey, current[40], taken[H], freeZ[H], picked[H];
int blocked[2*H], undoQ[2*H], top, invalid[64], highest[64];
U odd[9], seen[H], tick, n, zeros, hits, splits, symmetry, packed, emptyRow;
FILE *fp;
int byteValue, remaining;
[[noreturn]] void fail(const char *why) {
    fprintf(stderr,"INVALID at node %llu (%s)\n",(unsigned long long)n,why);
    exit(2);
}
int readBit() {
    if(!remaining) {
        byteValue=getc_unlocked(fp);
        if(byteValue==EOF) fail("unexpected end of tree");
        remaining=8;
    }
    ++n;
    int value=byteValue&1;
    byteValue>>=1;
    --remaining;
    return value;
}
void removeQ(int q) {
    if(blocked[q])return;
    blocked[q]=1;
    undoQ[top++]=q;
    for(auto [r,b]:zAt[q])freeZ[r]&=~b;
}
int score(int q) {
    int a=highest[taken[zAt[q][1].row]&61];
    int b=highest[taken[zAt[q][2].row]&59];
    int c=highest[taken[zAt[q][0].row]&62];
    return 36*a+6*b+c;
}
bool loses(int q) {
    if(q<h && score(q)>rootKey)return true;
    for(auto [r,b]:zAt[q])
        for(int mask=taken[r]&7;mask;mask&=mask-1)
            if(score(Z[r][__builtin_ctz(mask)])>rootKey)return true;
    return false;
}
void impose(int q) {
    // The leading digit is the maximum slot of a partner at root slot 1.
    for(int t=5;t>rootKey/36;--t)if(t!=1) {
        if(q<h)removeQ(Z[zAt[q][1].row][t]);
        if((q<h)==(t<3))removeQ(Z[zAt[q][t%3].row][1]);
    }
}
int choose() {
    int best=-1, size=7;
    for(int i=0;i<9;++i)for(U a=odd[i];a;a&=a-1) {
        int r=i*64+__builtin_ctzll(a);
        int k=__builtin_popcount(freeZ[r]);
        if(k<size){best=r;size=k;}
    }
    if(best<0||!size) fail("illegal split");
    return best;
}
void proveLeaf(int depth,int label) {
    int P[40], p=0, left=limit-depth;
    // An even external check is private iff seen exactly once.
    // Number incidences, saturating at two. tick never wraps on this input.
    tick+=4;
    for(int i=0;i<9;++i)for(U a=odd[i];a;a&=a-1) {
        int r=i*64+__builtin_ctzll(a);
        int mask=freeZ[r];
        if(!mask){++emptyRow;return;}
        if(seen[r]>=tick)continue;
        if(p==left){++packed;return;}
        P[p++]=r;
        for(;mask;mask&=mask-1) {
            auto [x,y]=nbr[r][__builtin_ctz(mask)];
            seen[x]=tick+(seen[x]>=tick);
            seen[y]=tick+(seen[y]>=tick);
        }
    }
    if(!p) {
        ++zeros;
        if(label){
            ++hits;
            printf("LOGICAL");
            for(int j=0;j<depth;++j)printf(" %d",current[j]);
            puts("");
        }
        return;
    }
    int extra=left-p, demand=0;
    for(int j=0;j<p;j++) {
        int r=P[j], low=2;
        for(int m=freeZ[r];m;m&=m-1) {
            auto [x,y]=nbr[r][__builtin_ctz(m)];
            int cost=((seen[x]==tick)&!(odd[x/64]>>(x%64)&1))
                    +((seen[y]==tick)&!(odd[y/64]>>(y%64)&1));
            low=min(low,cost);
        }
        demand+=low;
        if(low>extra||demand>3*extra){++packed;return;}
    }
    fail("leaf lacks a proof");
}
void flip(int q) {
    for(auto [r,b]:zAt[q]) {
        taken[r]^=b;
        odd[r/64]^=1ULL<<(r%64);
    }
}
void visit(int q,int d,int label) {
    int split=readBit(), save=top;
    current[d-1]=q;
    label^=detector[q];
    flip(q);
    bool bad=false;
    if(d==4) {
        rootKey=score(0);
        for(int k=0;k<4;k++)bad|=loses(current[k]);
    } else if(d>4)bad=loses(q);
    if(bad){
        if(split)fail("split after symmetry cut");
        ++symmetry;
        flip(q);
        return;
    }
    removeQ(q);
    if(d>=4 && rootKey<180) {
        if(d==4)for(int k=0;k<3;k++)impose(current[k]);
        impose(q);
    }
    for(auto [r,b]:xAt[q]) {
        picked[r]|=b;
        for(int m=invalid[picked[r]];m;m&=m-1)
            removeQ(X[r][__builtin_ctz(m)]);
    }
    if(split) {
        ++splits;
        if(d>=limit)fail("split at limit");
        int r=d<=3?zAt[0][d%3].row:choose();
        if(!(odd[r/64]>>(r%64)&1))fail("split on even row");
        int opts=freeZ[r];
        while(opts){
            int i=31-__builtin_clz(opts);
            opts-=1<<i;
            int x=Z[r][i];
            visit(x,d+1,label);
            removeQ(x);
        }
    } else {
        if(d<4)fail("seed missing");
        proveLeaf(d,label);
    }
    for(auto [r,b]:xAt[q])picked[r]^=b;
    while(top>save){
        int x=undoQ[--top];
        blocked[x]=0;
        for(auto [r,b]:zAt[x])freeZ[r]|=b;
    }
    flip(q);
}
int main(int argc,char**argv){
    if(argc!=2 || !(fp=fopen(argv[1],"rb")))fail("cannot open tree");
    if(scanf("%d%d",&h,&limit)!=2||h<1||h>H||limit<4||limit>34)fail("header");
    for(int r=0;r<h;r++){
        freeZ[r]=63;
        for(int i=0;i<6;i++){
            int &q=Z[r][i];
            if(scanf("%d",&q)!=1||q<0||q>=2*h)fail("Z");
            zAt[q][i%3]={r,1<<i};
        }
        for(int i=0;i<6;i++){
            int &q=X[r][i];
            if(scanf("%d",&q)!=1||q<0||q>=2*h)fail("X");
            xAt[q][i%3]={r,1<<i};
        }
    }
    for(int r=0;r<h;r++)for(int i=0;i<6;i++){
        int q=Z[r][i];
        nbr[r][i]={zAt[q][(i+1)%3].row,zAt[q][(i+2)%3].row};
    }
    for(int q=0;q<2*h;q++)if(scanf("%d",detector+q)!=1)fail("detectors");
    for(int m=0;m<64;m++)for(int j=0;j<6;j++){
        if(m>>j&1){highest[m]=j;continue;}
        int t=m|(1<<j), k=__builtin_popcount(t);
        if(k>3||(k==3&&__builtin_popcount(t&7)>=2))invalid[m]|=1<<j;
    }
    visit(0,1,0);
    if(byteValue||getc_unlocked(fp)!=EOF||ferror(fp))fail("padding or trailing data");
    if(n!=splits+symmetry+packed+emptyRow+zeros)fail("accounting");
    printf("checked %llu splits %llu symmetry %llu empty %llu packing %llu zero_syndrome %llu logicals %llu\n",
           (unsigned long long)n,(unsigned long long)splits,(unsigned long long)symmetry,
           (unsigned long long)emptyRow,(unsigned long long)packed,(unsigned long long)zeros,(unsigned long long)hits);
    return hits?1:0;
}
'''

# Optional certificate generator, outside the trusted checker.
GENERATOR = r'''
#include <cstdint>
#include <cstdlib>
#include <cstdio>
#include <algorithm>
#include <cstring>
using namespace std;
constexpr int MX=540;
using U=uint64_t;
int n,m,h,budget;
int checks[MX][6],qubits[MX*2][3],stab[MX][6],stabq[2*MX][3],logi[2*MX];
int sel[2*MX],forbid[2*MX],cnt[MX];
long long nodes, leaves;
int avail[MX],colbit[2*MX][3];
int stackq[3000],sp;
void ban(int x){
 if(forbid[x])return;
 stackq[sp++]=x;forbid[x]=1;
 for(int i=0;i<3;i++)avail[qubits[x][i]]^=colbit[x][i];
}
void restore(int top){
 while(sp>top){
  int x=stackq[--sp];forbid[x]=0;
  for(int i=0;i<3;i++)avail[qubits[x][i]]^=colbit[x][i];
 }
}
struct Mask{
 U a[9];
 void flip(int i){a[i/64]^=1ULL<<(i%64);}
};
struct Link{int a,b;};
Link other[MX][6];
int act[MX];
unsigned marks[MX],seq;
int nU[MX];
FILE *tree;
unsigned char packed;
int nb;
long long terminal;
inline void emit(int v){
 packed|=v<<nb;
 if(++nb==8){putc_unlocked(packed,tree);nb=packed=0;}
}

#define FOR_BIT(bits,b) for(int _v=(bits),b;_v&&((b=__builtin_ctz(_v)),true);_v&=_v-1)
bool pack(Mask &sy,int depth,int &best){
 int rem=budget-depth,score=100000;
 // An even row with one incident candidate has stamp seq. A second
 // incident candidate or odd parity sets the stamp to seq+1.
 seq+=2;if(!seq){memset(marks,0,sizeof marks);seq=2;}

 int list[40],p=0;
 for(int i=0;i<9;i++){
  for(U z=sy.a[i];z;z&=z-1){
   int r=i*64+__builtin_ctzll(z);
   unsigned a=avail[r]; if(!a){return false;}
   int s=__builtin_popcount(a);
   if(s<score){score=s;best=r;}
   if(marks[r]<seq){
    if(++p>rem){return false;}
    list[p-1]=r;
    FOR_BIT(a,b){
     auto [x,y]=other[r][b];marks[x]=seq+((marks[x]>=seq)|(act[x]>>6));
     marks[y]=seq+((marks[y]>=seq)|(act[y]>>6));
    }
   }
  }
 }
 if(!p){
  best=-1;return true;
 }

 int e=rem-p;
 // Skipping an expensive test permits only additional exploration.
 if(e>=10)return true;

 int need=0;
 for(int i=0;i<p;i++){
  int r=list[i];
  int d=2;
  FOR_BIT(avail[r],b){
   auto [x,y]=other[r][b];
   int cost=(marks[x]==seq)+(marks[y]==seq);
   d=min(d,cost);
  }
  need+=d;
  if(need>e*3||d>e){return false;}
 }
 return true;
}
int rowof[2*MX][3],code[3][128],seedrank;
constexpr int first[3]={1,2,0};
int key(int q){
 int *r=rowof[q];
 return code[first[0]][act[r[first[0]]]]*36+code[first[1]][act[r[first[1]]]]*6+code[first[2]][act[r[first[2]]]];
}
bool earlier(int q){
 if(q<h&&key(q)<seedrank)return true;
 for(int j:qubits[q]){
  FOR_BIT(act[j]&7,b){
   if(key(checks[j][b])<seedrank)return true;
  }
 }
 return false;
}
// In this program the key is 215 minus the score in the checker.
// The low six bits of act hold selected slots. Bit 6 holds their parity.
void dfs(int q,int depth,int sig,Mask &sy){
 nodes++;
 int top=sp;
 ban(q);
 for(int i=0;i<3;i++){int j=qubits[q][i];act[j]^=colbit[q][i]|64;sy.flip(j);}
 sig^=logi[q];sel[depth-1]=q;
 if(depth==4){
  seedrank=key(0);
  for(int i=0;i<4;i++)if(earlier(sel[i])){emit(0);goto done;}
 }else if(depth>4&&earlier(q)){emit(0);goto done;}
 if(depth>=4&&seedrank>=36){
  for(int idx=(depth==4?0:depth-1);idx<depth;idx++){
   int x=sel[idx];
   if(x<h){
    for(int t=5;t>5-seedrank/36;t--)if(t!=1)ban(checks[rowof[x][1]][t]);
   }
   for(int t=5;t>5-seedrank/36;t--)if(t!=1&&(x<h)==(t<3))ban(checks[rowof[x][t%3]][1]);
  }
 }
 for(int u:stabq[q]){
  ++cnt[u];if(q<h)++nU[u];
  if(cnt[u]==3){
   for(int x:stab[u])ban(x);
  }else if(cnt[u]==2){
   if(nU[u]){for(int i=0;i<3;i++)ban(stab[u][i]);}
   if(nU[u]==2){for(int i=3;i<6;i++)ban(stab[u][i]);}

  }
 }
 int best;
 if(depth<=3)best=rowof[0][first[depth-1]];
 if(depth<=3||pack(sy,depth,best)){
  if(best==-1){
   terminal++;emit(0);
   if(sig){
    leaves++;
    printf("%d",sig);for(int i=0;i<depth;++i)printf(" %d",sel[i]);puts("");
   }
  }else{
   emit(1);
   unsigned options=avail[best];
   while(options){
    int b=31-__builtin_clz(options); options^=1<<b;
    int x=checks[best][b];
    dfs(x,depth+1,sig,sy);ban(x);
   }
  }
 }else emit(0);
 for(int u:stabq[q]){ --cnt[u];if(q<h)--nU[u];}
 done:

 for(int i=0;i<3;i++){int j=qubits[q][i];act[j]^=colbit[q][i]|64;sy.flip(j);}
 restore(top);
}
int main(int argc,char**argv){
 if(argc!=2)return 3;
 tree=fopen(argv[1],"wb");
 if(!tree)return 3;
 scanf("%d%d%d",&n,&m,&budget);h=n*m;
 int a[2*MX]={},b[2*MX]={};
 int input[MX][6],d[MX],perm[MX];
 for(int j=0;j<h;++j){
  d[j]=1000;perm[j]=j;
  for(int&x:input[j]){scanf("%d",&x);if(x==0)d[j]=0;}
  for(int&x:stab[j]){scanf("%d",&x);stabq[x][b[x]++]=j;}
 }
 for(int i=0;i<2*h;i++)scanf("%d",logi+i);
 for(int i=0;i<15;i++){
  int l[2*MX];fill_n(l,2*MX,1000);
  for(int j=0;j<h;j++)for(int x:input[j])l[x]=min(l[x],d[j]);
  for(int j=0;j<h;j++)for(int x:input[j])d[j]=min(d[j],l[x]+1);
 }
 // Start with the fixed labeling in the matrix inputs and order checks
 // by their distances computed above through 15 relaxation rounds.
 stable_sort(perm,perm+h,[&](int i,int j){return d[i]>d[j];});
 for(int j=0;j<h;j++){
  avail[j]=63;
  for(int i=0;i<6;i++){
   int x=checks[j][i]=input[perm[j]][i];
   colbit[x][a[x]]=1<<i;qubits[x][a[x]++]=j;
  }
 }
 for(int j=0;j<h;j++) for(int i=0;i<6;i++){
  int x=checks[j][i],p=0,xs[2];
  for(int u:qubits[x])if(u!=j)xs[p++]=u;
  other[j][i]={xs[0],xs[1]};
 }

 for(int j=0;j<h;j++)for(int b=0;b<6;b++)rowof[checks[j][b]][b%3]=j;
 for(int j=0;j<3;j++)for(int a=0;a<128;a++){
  int cs=(a&63)&~(1<<j);
  code[j][a]=cs?5-(31-__builtin_clz(cs)):5;
 }

 Mask sy={};
 dfs(0,1,0,sy);
 if(nb)putc_unlocked(packed,tree);
 if(ferror(tree)||fclose(tree))return 4;
 printf("nodes %lld zero_syndrome %lld logicals %lld\n",nodes,terminal,leaves);
}
'''

if __name__ == "__main__":
    main()
