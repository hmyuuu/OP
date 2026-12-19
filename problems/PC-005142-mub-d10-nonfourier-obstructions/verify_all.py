#!/usr/bin/env python3
"""Exact verifier for proof.md. No data files, downloads or third-party packages.
Python 3.10+. The default sweep builds an embedded single-thread C++17 kernel.
Use --python-only for the much slower literal Python sweep.
"""
import os
for name in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","RAYON_NUM_THREADS",
             "VECLIB_MAXIMUM_THREADS","MKL_NUM_THREADS"):
    os.environ[name] = "1"
import argparse
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations, product
from math import factorial, prod, gcd
from pathlib import Path
import struct
import subprocess
import tempfile

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
D = range(10)
ID = tuple(D)
NF = factorial(10)
P = 101
ROOT = [pow(32,i,P) for i in range(20)]
assert all(P%a for a in range(2,11)) and len(set(ROOT))==20 and pow(32,20,P)==1

# Aalto quaternary catalogue, matrices 1 to 10, log base i.
# https://wiki.aalto.fi/spaces/QCHmatrices/pages/63546913/BH%2B4%2B10%2Bmatrices
DATA = """\
0000000000 0000122223 0012311332 0021333112 0133202021 0202023311 0202231103 0220031231 0220210313 0322113130
0000000000 0000122223 0012311332 0021333112 0133202021 0202032201 0202220013 0220020321 0220201203 0322113130
0000000000 0000122223 0012300222 0021322002 0133213131 0202102302 0202321020 0220130022 0220302210 0322120200
0000000000 0001122233 0012301322 0020223012 0133032211 0202313102 0203221020 0220201203 0221020331 0322103120
0000000000 0001122233 0012300222 0020322311 0133213113 0202321002 0203102321 0220130202 0221302130 0322120020
0000000000 0000122223 0012301232 0021323012 0133220201 0202013321 0213203113 0220032131 0231211033 0322131310
0000000000 0000122223 0012301232 0023220311 0132023131 0201313312 0213332110 0220210133 0232101320 0321132002
0000000000 0001122233 0012300222 0020322311 0133202113 0203131321 0213023102 0221331130 0231210302 0322113020
0000000000 0001122233 0012301322 0023133112 0130322311 0203202131 0213020220 0221331103 0232110302 0321213020
0000000000 0001122233 0012301322 0023133112 0131323021 0203221013 0210313202 0220131331 0232002210 0322210130
"""
def fifth(i,j):
    r,s=i%5,j%5
    if i<5:
        return (r*s+4*(j//5)*r*r)%5
    return (-(s-r)**2*pow(4*(4*(j//5)-3),-1,5)+2*r*r)%5

# From this point every matrix stores exponents modulo 20.
H = [tuple(tuple(5*int(c) for c in row) for row in line.split())
     for line in DATA.splitlines()]
H.append(tuple(tuple(4*fifth(i,j) for j in D) for i in D))
assert len(H)==11
ALL = range(len(H))
QPERM = tuple(map(int,'0125498376'))
FPERM = tuple(map(int,'0241358697'))
QPHASE = tuple(5*int(x) for x in '0332122033')
FPHASE = [tuple([0,4,16,16,4,k,k-4,k+4,k+4,k-4]) for k in (5,15)]
def phase(h,p,z):
    return tuple(tuple((a+b)%20 for a in h[x]) for x,b in zip(p,z))
QG=phase(H[8],QPERM,QPHASE)
FG=[phase(H[10],FPERM,z) for z in FPHASE]

# Cyclotomic reduction in Z[X]/Phi_20(X), coefficient order low to high.
def reduce20(exps):
    c=[0]*20
    for e in exps:
        c[e%20]+=1
    for k in range(19,7,-1):
        for j,s in ((2,1),(4,-1),(6,1),(8,-1)):
            c[k-j]+=s*c[k]
    return tuple(c[:8])

def hadamard(h):
    return all(reduce20([x-y for x,y in zip(a,b)])==(0,)*8
               for a,b in combinations(h,2))

def unbiased(h,g):
    for a,b in product(zip(*h),zip(*g)):
        terms=[y-x for x,y in zip(a,b)]
        if reduce20(x-y for x in terms for y in terms)!=(10,)+(0,)*7:
            return False
    return True

def check_examples():
    for i,h in enumerate(H):
        assert len(h)==10 and all(len(r)==10 for r in h)
        assert not any(h[0]) and not any(r[0] for r in h)
        assert all(0<=x<20 and x%(4 if i==10 else 5)==0 for r in h for x in r)
        assert hadamard(h)
    assert hadamard(QG) and unbiased(H[2],QG)
    for g in FG:
        assert hadamard(g) and unbiased(H[10],g)
    # The upper-left cross ratio of H_3^* QG is (-4+3i)/5.
    def gaussian(a,b):
        r=[(y-x)%20 for x,y in zip(a,b)]
        assert all(t%5==0 for t in r)
        return r.count(0)-r.count(10),r.count(5)-r.count(15)
    T=[[gaussian(a,b) for b in zip(*QG)] for a in zip(*H[2])]
    def mul(a,b):
        return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
    assert mul((5,0),mul(T[0][0],T[1][1]))==mul((-4,3),mul(T[0][1],T[1][0]))
    bad=phase(H[8],QPERM,(5,)+QPHASE[1:])
    assert hadamard(bad) and not unbiased(H[2],bad)
    print("Exact Gram checks passed for 11 catalogue matrices and 3 completions.")
    print("Negative control passed. Changing one row phase by i kept orthogonality and broke MU.")

def check_product_identification():
    # After the common unitary R from the proof, the two fifth-root cases
    # are product triples. Verify the entries after clearing sqrt(5).
    # sqrt(5)=sum_x omega^(x^2) for omega=exp(2 pi i/5).
    for mat,tops,scale,qubit in ((H[10],(0,4),1,0),(FG[0],(1,2),2,5),(FG[1],(1,2),2,15)):
        for col,x in product(D,range(5)):
            u,j=divmod(col,5)
            top=4*(tops[u]*x*x+scale*j*x)
            assert (mat[x][col]-top)%20==0
            actual=[4*(3*x*x+r*x-2*r*r)+10+mat[5+r][col] for r in range(5)]
            target=[top+qubit+10*u+4*r*r for r in range(5)]
            assert reduce20(actual)==reduce20(target)
    print("Both fifth-root representatives identified exactly with product triples.")

def odd_checks():
    # Finite checks in the odd-order lemma, including the exceptional 3+7 case.
    parts=[a for k in range(1,4) for a in combinations_with_replacement([3,5,7],k)
           if sum(a)==10]
    assert parts==[(3,7),(5,5)] and (3-1)*(5-1)+7-1>10
    # All support intersection sizes for the 3-coset case.
    assert not {6-2*s for s in range(3)}.intersection([0,3,7,10])
    assert not {6-s for s in range(3)}.intersection([0,3,7,10])
    assert [k for k in range(1,10) if (3*k)%10==0]==[]
    assert all(k%2==0 for k in range(1,10) if (5*k)%10==0)
    # After ternary normalization each nonzero row has a + and a -.
    # Compatibility of every ordered pair of these 90 rows is tested.
    arcs=list(permutations(D,2))
    def tr(a,i):
        return int(i==a[0])-int(i==a[1])
    for a,b in combinations(arcs,2):
        d=[(tr(a,i)-tr(b,i))%3 for i in D]
        ok=sorted(Counter(d).values())==[1,1,8]
        assert ok==(a[0]==b[0] or a[1]==b[1] or a==b[::-1])
    for a in arcs:
        assert not any((a[0]==b[0] or a[1]==b[1]) and
                       (a[1]==b[0] or a[0]==b[1]) for b in arcs if b not in (a,a[::-1]))
    # Common per-row product in mu_7 forces the triplet coset to be 1.
    assert gcd(10,7)==gcd(3,7)==1 and sum(range(7))%7==0
    print("Odd-order lemma checks passed. Partitions 3+7 and 5+5, 4005 ternary row pairs.")

def counts(q,a):
    """Clique count with first row and column zero and second row fixed."""
    mult=(a,5-a,a,5-a) if q==4 else (2,)*5
    b=tuple(j for j,k in enumerate(mult) for _ in range(k))
    ways=factorial(9)//prod(factorial(k-(j==0)) for j,k in enumerate(mult))
    def ok(r):
        if q==4:
            return r.count(0)==r.count(2) and r.count(1)==r.count(3)
        return all(r.count(t)==2 for t in range(4))
    candidates=[]
    for tail in product(range(q),repeat=9):
        r=(0,)+tail
        if ok(r) and ok([(x-y)%q for x,y in zip(r,b)]):
            candidates.append(tuple(sum(1<<j for j,v in enumerate(r) if v==s)
                                    for s in range(q)))
    def adjacent(a,b):
        if q==4:
            x,y,z,t=a
            e,f,g,h=b
            return (((x&e)|(y&f)|(z&g)|(t&h)).bit_count()==
                    ((x&g)|(y&h)|(z&e)|(t&f)).bit_count() and
                    ((x&f)|(y&g)|(z&h)|(t&e)).bit_count()==
                    ((x&h)|(y&e)|(z&f)|(t&g)).bit_count())
        return all(sum((a[i]&b[i-j]).bit_count() for i in range(5))==2 for j in range(4))
    lower=[sum(1<<j for j in range(i) if adjacent(x,candidates[j]))
           for i,x in enumerate(candidates)]
    def cliques(mask,k):
        if k==1:
            return mask.bit_count()
        total=0
        while mask.bit_count()>=k:
            j=mask.bit_length()-1
            total+=cliques(mask & lower[j],k-1)
            mask^=1<<j
        return total
    n=cliques((1<<len(lower))-1,8)
    print("Catalogue q=%d a=%d second_rows=%d candidates=%d 8-cliques=%d"%
          (q,a,ways,len(lower),n))
    return ways*factorial(8)*n

def normal_cols(h):
    return {tuple((x-c[0])%20 for x in c) for c in zip(*h)}

def isos(h,g):
    """Find all p,q such that i -> zeta^q[i] times row p[i] of g
    yields h as a set of column rays. Normalize q[0]=0. No search cap."""
    target=normal_cols(h)
    prefix=[sorted(c[:n] for c in target) for n in range(11)]
    # The column of g mapped to the first column of h is designated c.
    # For this routine h must have first column all zero in logarithms.
    assert all(row[0]==0 for row in h)
    for c in range(len(g[0])):
        a=[tuple((x-r[c])%20 for x in r) for r in g]
        def visit(p,unused):
            if not unused:
                yield p,tuple((g[p[0]][c]-g[x][c])%20 for x in p)
                return
            for x in unused:
                s=p+(x,)
                cols=zip(*(a[i] for i in s))
                if sorted(tuple((t-v[0])%20 for t in v) for v in cols)==prefix[len(s)]:
                    yield from visit(s,unused-{x})
        yield from visit((),set(D))

def catalogue():
    groups=[]
    for i in ALL:
        h=H[i]
        for j in range(i):
            if i!=10:
                assert next(isos(h,H[j]),None) is None
        G=sorted(isos(h,h))
        assert G and len({p for p,z in G})==len(G)
        for p,z in G:
            assert normal_cols(phase(h,p,z))==normal_cols(h)
        groups.append(G)
    print("Projective stabilizer orders",*(len(g) for g in groups))
    for q,ii,params in [(4,range(10),range(1,6)),(5,[10],[2])]:
        actual=sum(counts(q,a) for a in params)
        predicted=sum(NF**2//len(groups[i]) for i in ii)
        assert all(NF**2%len(groups[i])==0 for i in ii)
        assert actual==predicted
        print("All dephased labelled matrices accounted for at q=%d, total %d"%(q,actual))
    return groups

# Reference implementation for a single alignment. It uses the same finite
# field, but a different pivot order and a packed Python integer per row.
def echelon(rows,n):
    # Add at most n multiples <=100 of normalized pivots with limbs <=100.
    # Initial limbs are at most 90*100, so they never carry into a neighbor.
    assert n*10000+30000<2**32
    fmt=struct.Struct('<%dI'%n)
    pivots={}
    for v in rows:
        for j in range(n-1,-1,-1):
            x=((v>>(32*j))&0xffffffff)%P
            if not x:
                continue
            if j in pivots:
                v+=(P-x)*pivots[j]
            else:
                mult=pow(x,-1,P)
                a=fmt.unpack(v.to_bytes(4*n,'little'))
                pivots[j]=int.from_bytes(fmt.pack(*[(s*mult)%P for s in a]),'little')
                if len(pivots)==n:
                    return None
                break
    return {j:fmt.unpack(v.to_bytes(4*n,'little')) for j,v in pivots.items()}

def packed(row):
    return sum((a%P)<<(32*i) for i,a in enumerate(row))

def kernel(rows,n):
    # None denotes full rank, an empty dict denotes zero rank.
    piv=echelon(rows,n)
    if piv is None:
        return []
    vectors=[]
    for k in range(n):
        if k not in piv:
            v=[0]*n
            v[k]=1
            for j in sorted(piv):
                if j>k:
                    v[j]=-sum(a*b for a,b in zip(piv[j][:j],v[:j]))%P
            vectors.append(v)
    return vectors

def sym(i,j):
    return max(i,j)*(max(i,j)+1)//2+min(i,j)

def py_case(i,j,p,examples=None):
    h=H[i]
    block=H[j] if j<11 else examples[j-11][0]
    nb=9 if j<11 else 4
    g=[block[k] for k in p]
    def linear_rows():
        for a,b in product(list(zip(*h))[:9],list(zip(*g))[:nb]):
            f=[y-x for x,y in zip(a,b)]
            yield packed(ROOT[(f[x]-f[y])%20] for x,y in permutations(D,2))
    V=kernel(linear_rows(),91)
    n=len(V)
    assert n>=10
    def entry(a,b):
        idx=90 if a==b else a*9+b-int(b>a)
        return [v[idx] for v in V]
    def minor_rows():
        pairs=list(combinations(D,2))
        for k in range(2025):
            x,y=pairs[(k*719%2025)//45]
            u,v=pairs[(k*719%2025)%45]
            a,b,c,d=entry(x,u),entry(y,v),entry(x,v),entry(y,u)
            yield packed(a[r]*b[s]-c[r]*d[s]+(a[s]*b[r]-c[s]*d[r] if s<r else 0)
                         for r in range(n) for s in range(r+1))
    S=kernel(minor_rows(),n*(n+1)//2)
    d=len(S)
    if not d:
        return n,0,0
    def cubic_rows():
        pos=[packed(t) for t in zip(*S)]
        neg=[packed(-a for a in t) for t in zip(*S)]
        for x,y in combinations(range(n),2):
            for k in range(n):
                r=(pos[sym(x,k)]<<(32*y*d))+(neg[sym(y,k)]<<(32*x*d))
                if r:
                    yield r
    C=kernel(cubic_rows(),n*d)
    return n,d,len(C)

def py_sweep(groups,examples):
    """Literal Python version of the full loop. Much slower than default."""
    def compose(a,b):
        return tuple(a[x] for x in b)
    def index(p):
        n=mask=0
        for i,x in enumerate(p):
            n=n*(10-i)+x-(mask & ((1<<x)-1)).bit_count()
            mask|=1<<x
        return n
    comb=list(combinations_with_replacement(ALL,2))+[(2,j) for j in range(11,14)]
    groups=groups+[group for _,group in examples]
    for i,j in comb:
        seen=bytearray(NF)
        count=0
        for u,p in enumerate(permutations(D)):
            if seen[u]:
                continue
            count+=1
            for b,_ in groups[j]:
                bp=compose(b,p)
                for a,_ in groups[i]:
                    seen[index(compose(bp,a))]=1
            n,d,c=py_case(i,j,p,examples)
            if d:
                yield 'R %d %d %s %d %d %d'%(i+1,j+1,''.join(map(str,p)),n,d,c)
        assert all(seen)
        yield 'C %d %d %d'%(i+1,j+1,count)

def monomials(group):
    """Reynolds images of Laurent monomials x^u, sum u=0, |u|_1 <= 6.
    Balanced digits -3..3 in radix 8 encode u injectively."""
    powers=[8**i for i in D]
    lookup={}
    reps=[]
    width=0
    for k in range(4):
        parts=list(combinations_with_replacement(D,k))
        for a,b in product(parts,repeat=2):
            if not set(a).isdisjoint(b):
                continue
            v=sum(powers[i] for i in a)-sum(powers[i] for i in b)
            if v in lookup:
                continue
            if k<=2:
                reps.append(v)  # include cofactors even if their own average is zero
            phases={}
            live=True
            for p,z in group:
                u=sum(powers[p[i]] for i in a)-sum(powers[p[i]] for i in b)
                t=(sum(z[i] for i in b)-sum(z[i] for i in a))%20
                if u in phases and phases[u]!=t:
                    live=False
                phases[u]=t
            assert phases[v]==0 or not live
            for u,t in phases.items():
                assert u not in lookup
                lookup[u]=(width if live else -1,t)
            width+=int(live)
    assert len(lookup)==24691 and lookup[0]==(0,0)
    return powers,lookup,reps,width

def packed_rank(rows,n):
    p=echelon(rows,n)
    return n if p is None else len(p)

def strong(h,g,autos,name,control=False):
    cols=normal_cols(g)
    group=[(p,z) for p,z in autos if normal_cols(phase(g,p,z))==cols]
    G=set(group)
    assert (ID,(0,)*10) in G and len(G)==len(group)
    for (p,z),(q,w) in product(group,repeat=2):
        assert (tuple(q[i] for i in p),
                tuple((z[i]+w[p[i]]-w[p[0]])%20 for i in D)) in G
    powers,lookup,reps,width=monomials(group)
    def rows(mats):
        generators=[[(powers[i]-powers[j],a[j]-a[i]) for i in D for j in D if i!=j]
                    for mat in mats for a in zip(*mat)]
        for v in reps:
            for terms in generators:
                r=0
                for delta,t in terms:
                    idx,s=lookup[v+delta]
                    if idx>=0:
                        r+=ROOT[(t+s)%20] << (32*idx)
                yield r
    rk=packed_rank(rows([h,g]),width)
    print("%s group=%d cofactor_orbits=%d rank=%d/%d"%(name,len(group),len(reps),rk,width))
    assert (len(group),width)==((20,1256) if control else (50,535))
    assert rk==width
    if control:
        # Removing g leaves a pair with a known unbiased vector from g.
        # Unchanged averaging group and columns, only the generators differ.
        r=packed_rank(rows([h]),width)
        print("Negative control after dropping the last basis, rank=%d/%d"%(r,width))
        assert r<width


ENGINE=r'''
// Arithmetic for the exhaustive sweep. Exponents refer to zeta_20.
// Input from Python: 14 matrices, verified row groups.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
#include <utility>
using namespace std;
using Perm = array<int,10>;
using Mat = array<Perm,10>;
constexpr int P=101, N=3628800, Max=2025;
int root[20], recip[P];
Mat H[14];
vector<Perm> group[14];
Perm ident={0,1,2,3,4,5,6,7,8,9};
Perm compose(const Perm &a,const Perm &b) {
    Perm c;
    for(int i=0;i<10;i++) c[i]=a[b[i]];
    return c;
}
int index_of(const Perm &a) { // lexicographic rank by the Lehmer code
    int used=0, ans=0;
    for(int i=0;i<9;i++){
        int less=__builtin_popcount(used & ((1<<a[i])-1));
        ans=(10-i)*ans+a[i]-less;
        used |= 1<<a[i];
    }
    return ans;
}
// Forward elimination followed by back substitution, basis vectors in columns.
// Pivot rows are normalized immediately. To avoid needless reductions,
// unpivoted entries accumulate at most 2025 products <= 10000 each.
template<int W>
int nullspace(int (*a)[W], int m, int n, int (*out)[W]){
    assert(n<=W && n<=Max);
    int piv[Max],free_col[Max],r=0,d=0;
    for(int j=0;j<n;j++){
        int u=r;
        while(u<m && a[u][j]%P==0) ++u;
        if(u==m){free_col[d++]=j; continue;}
        int mul=recip[a[u][j]%P];
        for(int k=j;k<n;k++){
            int x=a[u][k];
            a[u][k]=a[r][k];
            a[r][k]=x%P*mul%P;
        }
        for(int i=r+1;i<m;i++){
            int f=P-a[i][j]%P;
            if(f==P) continue;
            for(int k=j+1;k<n;k++) a[i][k]+=f*a[r][k];
        }
        piv[r++]=j;
    }
    if(d==0) return 0;
    for(int i=0;i<n;i++) fill_n(out[i],d,0);
    for(int u=0;u<d;u++) out[free_col[u]][u]=1;
    for(int i=r-1;i>=0;i--){
        int j=piv[i];
        for(int k=j+1;k<n;k++){
            int f=P-a[i][k];
            for(int u=0;u<d;u++) out[j][u]+=f*out[k][u];
        }
        for(int u=0;u<d;u++) out[j][u]%=P;
    }
    return d;
}
int L[81][91],K[91][91],Q[2025][Max],S[Max][Max];
int coord(int i,int j){return i==j ? 90 : 9*i+j-(j>i);}
int sym(int i,int j){if(i<j)swap(i,j);return i*(i+1)/2+j;}
int linear(const Mat &h,const Mat &g,int nb){
    for(int a=0;a<9;a++) for(int b=0;b<nb;b++){
        int f[10];
        for(int i=0;i<10;i++) f[i]=g[i][b]-h[i][a];
        int *v=L[nb*a+b];
        for(int i=0;i<10;i++)for(int j=0;j<10;j++)
            if(i!=j) *v++=root[(40+f[i]-f[j])%20];
        *v=0;
    }
    return nullspace(L,9*nb,91,K);
}
vector<pair<int,int>> pairs10;
int quadratics(int n,int rows){
    const int t=n*(n+1)/2;
    assert(t<=Max && rows<=2025);
    for(int s=0;s<rows;s++){
        // Take a dispersed subset for a quick full-rank test.
        const int k=s*719%2025;
        auto [i,j]=pairs10[k/45];
        auto [u,v]=pairs10[k%45];
        auto a=K[coord(i,u)],b=K[coord(j,v)],c=K[coord(i,v)],d=K[coord(j,u)];
        int *row=Q[s];
        for(int x=0;x<n;x++){
            for(int y=0;y<x;y++)
                *row++=(2*P*P+a[x]*b[y]+a[y]*b[x]-c[x]*d[y]-c[y]*d[x])%P;
            *row++=(P*P+a[x]*b[x]-c[x]*d[x])%P;
        }
    }
    return nullspace(Q,rows,t,S);
}
// A symmetric cubic T has slices T_i=sum_a Y_ia S_a.
// Enforce T_ijk=T_jik by incremental row reduction on Y.
int cubic(int n,int d){
    int width=n*d;
    assert(width<=Max);
    vector<vector<int>> pivot(width);
    vector<int> row(width);
    int rk=0;
    for(int i=1;i<n;i++)for(int j=0;j<i;j++)for(int k=0;k<n;k++){
        fill(row.begin(),row.end(),0);
        for(int a=0;a<d;a++){
            row[i*d+a]=S[sym(j,k)][a];
            row[j*d+a]=P-S[sym(i,k)][a];
        }
        for(int l=0;l<width;l++){
            int x=row[l]%P;
            if(!x)continue;
            if(pivot[l].empty()){
                int f=recip[x];
                for(int b=l;b<width;b++)row[b]=row[b]%P*f%P;
                pivot[l]=row;
                if(++rk==width)return 0;
                break;
            }
            int f=P-x;
            for(int b=l+1;b<width;b++)row[b]+=f*pivot[l][b];
        }
    }
    return width-rk;
}
array<int,3> test_case(int i,int j,const Perm &p){
    Mat g;
    for(int r=0;r<10;r++)g[r]=H[j][p[r]];
    int n=linear(H[i],g,j<11 ? 9 : 4),t=n*(n+1)/2;
    if(quadratics(n,min(t+5,2025))==0)return {n,0,0};
    int d=quadratics(n,2025);
    return {n,d,d?cubic(n,d):0};
}
void record(int i,int j,const Perm &p,const array<int,3>& result){
    cout<<"R "<<i+1<<" "<<j+1<<" ";
    for(int v:p)cout<<v;
    for(int v:result)cout<<" "<<v;
    cout<<"\n";
}
int main(){
    root[0]=1;
    for(int i=1;i<20;i++)root[i]=root[i-1]*32%P;
    for(int i=1;i<P;i++)for(int j=1;j<P;j++)if(i*j%P==1) recip[i]=j;
    for(int i=0;i<10;i++)for(int j=i+1;j<10;j++)pairs10.emplace_back(i,j);
    for(int i=0;i<14;i++){
        for(auto &r:H[i])for(auto &v:r){cin>>v;assert(0<=v && v<20);}
        int cnt;cin>>cnt;assert(cnt>0 && cnt<=720);
        group[i].resize(cnt);
        for(auto &p:group[i])for(int &x:p)cin>>x;
        assert(cin);
    }
    vector<unsigned char> seen(N);
    for(int i=0;i<11;i++)for(int j=i;j<14;j++){
        if(j>=11 && i!=2) continue;
        fill(seen.begin(),seen.end(),0);
        Perm p=ident;
        int u=0,count=0;
        do {
            assert(index_of(p)==u);
            if(seen[u++])continue;
            ++count;
            for(const auto &b:group[j]){
                Perm bp=compose(b,p);
                for(const auto &a:group[i])seen[index_of(compose(bp,a))]=1;
            }
            auto result=test_case(i,j,p);
            if(result[1])record(i,j,p,result);
        }while(next_permutation(p.begin(),p.end()));
        assert(u==N && find(seen.begin(),seen.end(),0)==seen.end());
        cout<<"C "<<i+1<<" "<<j+1<<" "<<count<<endl;
    }
}
'''

def native_sweep(groups,examples):
    stream=[]
    for h,G in list(zip(H,groups))+examples:
        stream.extend(' '.join(map(str,r)) for r in h)
        stream.append(str(len(G)))
        stream.extend(' '.join(map(str,p)) for p,_ in G)
    with tempfile.TemporaryDirectory(dir=Path.cwd(),prefix='mub_check_') as tmp:
        folder=Path(tmp)
        src=folder/'sweep.cpp'
        exe=folder/'sweep'
        src.write_text(ENGINE,encoding='utf8')
        env=dict(os.environ)
        subprocess.run([os.environ.get('CXX','clang++' if os.uname().sysname=='Darwin' else 'c++'),'-std=c++17','-O3',str(src),'-o',str(exe)],
                       check=True,env=env)
        result=subprocess.run([str(exe)],input='\n'.join(stream)+'\n',capture_output=True,
                              text=True,env=env,check=True)
        assert not result.stderr
    return result.stdout.splitlines()

def cycle(p):
    s=set(D)
    parts=[]
    while s:
        i=min(s)
        m=0
        while i in s:
            s.remove(i)
            i=p[i]
            m+=1
        parts.append(m)
    return tuple(sorted(parts))

def burnside(A,B):
    def centralizer(t):
        return prod(k**m*factorial(m) for k,m in Counter(t).items())
    a=Counter(cycle(p) for p,_ in A)
    b=Counter(cycle(p) for p,_ in B)
    value=sum(a[t]*b[t]*centralizer(t) for t in a)
    assert value%(len(A)*len(B))==0
    return value//(len(A)*len(B))

def coupled_rank(h,g):
    # First column and first row of h, first row of g fixed.
    # Unknowns are logarithmic increments of the other 171 entries.
    index={var:k for k,var in enumerate((u,i,j) for u in (0,1)
                 for i in range(1,10) for j in range(1-u,10))}
    assert len(index)==171
    rows=[]
    def push(terms):
        r=[0]*171
        for var,value in terms:
            if var in index:
                r[index[var]]+=value
        rows.append(packed(r))
    for u,h0 in enumerate((h,g)):
        for i,j in permutations(D,2):
            push([((u,k,a),sign*ROOT[(h0[i][a]-h0[j][a])%20])
                  for a in D for k,sign in ((i,1),(j,-1))])
    for a,b in product(D,D):
        f=[(g[i][b]-h[i][a])%20 for i in D]
        sx=sum(ROOT[e] for e in f)%P
        sy=sum(ROOT[-e] for e in f)%P
        assert sx*sy%P==10
        push([((u,i,j),sign*(sy*ROOT[f[i]]-sx*ROOT[-f[i]]))
              for i in D for u,j,sign in ((0,a,-1),(1,b,1))])
    assert len(rows)==280
    return packed_rank(rows,171)
def reduction_checks():
    # An integral combination of ten fourth roots vanishing under i->10
    # has Gaussian norm <=100. For fifth roots the analogous test uses
    # both reciprocal equations.
    assert ROOT[5]==10
    for a in range(-10,11):
        for b in range(-10,11):
            if abs(a)+abs(b)<=10 and (a+10*b)%101==0:
                assert (a,b)==(0,0)
    choices=[]
    for t in combinations_with_replacement(range(5),10):
        if all(sum(ROOT[(s*4*v)%20] for v in t)%P==0 for s in [-1,1]):
            choices.append(t)
    assert choices==[(0,0,1,1,2,2,3,3,4,4)]
    print("Reduction to F_101 verified for fourth roots and all 1001 fifth-root multisets.")
    # In F_101[r]/(r^2+8r+1), check the two off-diagonal equations are invertible.
    # Their determinant, up to sign and 10^2, is (r-1)^2-(r^-1-1)^2.
    def mul(x,y):
        a,b=x
        c,d=y
        return (a*c-b*d)%P,(a*d+b*c-8*b*d)%P
    def opposite(x):
        return (x[0]-8*x[1])%P,-x[1]%P
    f=(-1,1)
    g=opposite(f)
    det=tuple((x-y)%P for x,y in zip(mul(f,f),mul(g,g)))
    assert mul(det,opposite(det))[0]!=0
    assert mul(f,g)==(10,0) and pow(15,50,P)==P-1
    assert mul(f,f)!=mul(g,g) and 9%P!=0
    # At c=0 the disjoint supports U,V cannot both have size >=2.
    # For singleton U every pair of positions off U has a third off U.
    support_cases=0
    for t in product(range(3),repeat=10):
        u=[i for i in D if t[i]==1]
        v=[i for i in D if t[i]==2]
        if not u or not v:
            continue
        support_cases+=1
        if min(len(u),len(v))>=2:
            assert len(set(u[:2]+v[:2]))==4
        else:
            short=u if len(u)==1 else v
            assert len(set(D)-set(short))>=3
    assert support_cases==3**10-2*2**10+1
    print("Diagonal specialization determinant nonzero, %d disjoint support patterns."%support_cases)
    for name,h,g in [('Q',H[2],QG),('F+',H[10],FG[0]),('F-',H[10],FG[1])]:
        r=coupled_rank(h,g)
        print("Coupled Jacobian",name,r,"/ 171")
        assert r==171

def diagonal_checks():
    # r^2+8r+1=0, so 1/r=-8-r. Work in the quotient using (a,b)=a+b*r.
    def mul(x,y):
        a,b=x
        c,d=y
        return (a*c-b*d,a*d+b*c-8*b*d)
    r,ri=(0,1),(-8,-1)
    assert mul(r,ri)==(1,0) and mul((9,1),(1,-1))==(10,0)
    assert mul((-1,1),(-9,-1))==(10,0)
    assert mul((-1,1),(-1,1))!=mul((-9,-1),(-9,-1))
    # A partition into equal-phase classes with no disjoint unequal pairs
    # has a part of size >=9. Test all Bell partitions of ten positions.
    def parts(a):
        if len(a)==10:
            yield a
        else:
            for u in range(max(a)+2):
                yield from parts(a+[u])
    total=0
    for a in parts([0]):
        total+=1
        if max(Counter(a).values())<9:
            # pick unequal indices from two largest parts
            s,t=[u for u,_ in Counter(a).most_common(2)]
            b=a.copy()
            b.remove(s)
            b.remove(t)
            assert len(set(b))>1
    assert total==115975
    print("Diagonal obstruction checked in Q[r]/(r^2+8r+1) and on 115975 equality partitions.")

def check_sweep(groups,python_only):
    examples=blocks(groups)
    s=py_sweep(groups,examples) if python_only else native_sweep(groups,examples)
    counts=[{},{}]
    exceptions=[{},{}]
    for line in s:
        op,a,b,*data=line.split()
        i,j=int(a)-1,int(b)-1
        assert 0<=i<=j<=10 or (i==2 and 11<=j<=13)
        count=counts[j>=11]
        residual=exceptions[j>=11]
        if op=='C':
            assert (i,j) not in count
            v=int(data[0])
            assert v==burnside(groups[i],groups[j] if j<11 else examples[j-11][1])
            count[i,j]=v
        else:
            assert op=='R'
            p=tuple(map(int,data[0]))
            assert sorted(p)==list(D) and (i,j,p) not in residual
            dims=tuple(map(int,data[1:]))
            assert len(dims)==3 and dims[1]>0
            residual[i,j,p]=dims
    count,residual=counts[0],exceptions[0]
    assert len(count)==66 and len(counts[1])==3
    check_fragments(counts[1],exceptions[1],groups,examples)
    for i in ALL:
        print('Double cosets, row %2d from diagonal'% (i+1),*(count[i,j] for j in range(i,11)))
    total=sum(count.values())
    assert total==966483 and len(residual)==36
    print("All 66 counts agree with Burnside. Total %d. Zero quadratic dimension %d."%
          (total,total-len(residual)))
    histogram=Counter((d,c) for _,d,c in residual.values())
    for d,c in sorted(histogram):
        print('d2=%d d3=%d count=%d'%(d,c,histogram[d,c]))
    if not python_only:
        # Recompute all full-basis exceptions and the two genuine four-column
        # exceptions by direct Python elimination using the opposite pivot order.
        for key,dims in residual.items():
            assert py_case(*key)==dims, key
        assert py_case(0,1,ID)[1:]==(0,0)
        print("Independent Python elimination agrees on all 36 full-basis residual cases and a full-rank case.")
        for j,ps,_ in FRAG_CASES:
            p=tuple(map(int,ps))
            assert py_case(2,j,p,examples)==exceptions[1][2,j,p]
        print("Independent Python elimination agrees on both genuine four-column alignments.")
    live={k:v[2] for k,v in residual.items() if v[2]}
    expected={(i,i,ID):20 for i in ALL}
    expected[2,8,QPERM]=1
    expected[10,10,FPERM]=2
    assert live==expected
    print("Positive cubic dimensions on eleven identity alignments (all 20) and")
    for i,j,p in [(2,8,QPERM),(10,10,FPERM)]:
        print('classes %d,%d permutation %s (linear,d2,d3)=%s'%
              (i+1,j+1,''.join(map(str,p)),residual[i,j,p]))

def orbit_size(g,G):
    return len({frozenset(normal_cols(phase(g,p,z))) for p,z in G})

# Test whether four columns modelled on H_3 can occur in a third basis.
# The full stabilizer acts on all 210 column subsets. The selected columns
# may have extra monomial symmetries, so compute their stabilizers afresh.
FRAG_CASES=[(11,'0123546978','0023110002'),(13,'0124358769','0003302102')]
def blocks(groups):
    h=H[2]
    def labelled(g):
        return [tuple((x-c[0])%20 for x in c) for c in zip(*g)]
    cols=labelled(h)
    actions=[[cols.index(v) for v in labelled(phase(h,p,z))] for p,z in groups[2]]
    seen=set()
    examples=[]
    for subset in combinations(D,4):
        if subset in seen:
            continue
        orbit={tuple(sorted(s[j] for j in subset)) for s in actions}
        assert not orbit.intersection(seen)
        seen.update(orbit)
        order=subset+tuple(sorted(set(D)-set(subset)))
        b=tuple(tuple(r[j] for j in order) for r in h)
        trunc=tuple(r[:4] for r in b)
        assert all(r[0]==0 for r in trunc)
        G=sorted(isos(trunc,trunc))
        assert G and len(set(p for p,z in G))==len(G)
        assert all(normal_cols(phase(trunc,p,z))==normal_cols(trunc) for p,z in G)
        print("Four columns",subset,"orbit",len(orbit),"stabilizer",len(G),
              "alignments",burnside(groups[2],G))
        examples.append((b,G))
    assert len(seen)==210 and len(examples)==3
    return examples

def complement_rank(g,h,s):
    """Retain s columns of g, look for a vector perpendicular to them.
    Substitute the last 10-s columns of g into both flatness tests."""
    J=range(10-s)
    def dot(v,w,sign):
        return sum(ROOT[sign*((y-x)%20)] for x,y in zip(v,w))%P
    r=list(zip(*g))[s:]
    eq=[]
    for i in D:
        eq.append([ROOT[(a[i]-b[i])%20]-(u==v)
                   for u,a in enumerate(r) for v,b in enumerate(r)])
    for l in zip(*h):
        eq.append([dot(l,a,1)*dot(l,b,-1)-10*(u==v)
                   for u,a in enumerate(r) for v,b in enumerate(r)])
    X=list(combinations_with_replacement(J,2))
    idx={q:i for i,q in enumerate(X)}
    m={q:[idx[tuple(sorted((q,a)))] for a in J] for q in J}
    def rows():
        for u,v in product(J,repeat=2):
            mon=[32*(i*len(X)+j) for i in m[u] for j in m[v]]
            for f in eq:
                yield sum((a%P)<<b for a,b in zip(f,mon))
    return packed_rank(rows(),len(X)**2),len(X)**2

def check_fragments(count,residual,groups,examples):
    h=H[2]
    for j,(_,group) in enumerate(examples,11):
        assert count[2,j]==burnside(groups[2],group)
    assert sum(count.values())==1380 and len(residual)==10
    print("Four-column exceptions (type, permutation, linear, d2, d3)")
    for (_,j,p),dims in residual.items():
        print(j-10,''.join(map(str,p)),*dims)
    expected={(2,j,ID):20 for j in range(11,14)}
    for j,ps,zs in FRAG_CASES:
        p=tuple(map(int,ps))
        z=tuple(5*int(x) for x in zs)
        expected[2,j,p]=1
        assert residual[2,j,p]==(55,1,1)
        g=phase(examples[j-11][0],p,z)
        assert hadamard(g) and unbiased(h,[r[:4] for r in g])
        r,n=complement_rank(g,h,4)
        print("Type %d no fifth orthogonal unbiased ray, complement rank %d/%d"%(j-10,r,n))
        assert (r,n)==(441,441)
        rc,nc=complement_rank(g,h,3)
        print("Control keeping only three of the four rays, rank %d/%d"%(rc,nc))
        assert rc<nc
    assert {key:d[2] for key,d in residual.items() if d[2]}==expected
    print("PASS. Sharp maximum of four rays with the class 3 pattern. Neither frame extends.")

def continuous_example():
    # Verify an entire two-parameter family through H_3. Group each row
    # inner product by the ordered pair of Laurent exponents in u and v.
    h=H[2]
    def mask(i,j):
        middle=i in (2,3,4,9)
        a=(i in (7,8) and j>=4) or (middle and j in (5,8))
        b=(i in (5,6) and j>=4) or (middle and j in (6,7))
        return int(a),int(b)
    assert all(mask(i,j)==(0,0) for i in D for j in D if j<4 or i==0)
    assert mask(7,4)==(1,0) and mask(5,4)==(0,1)
    for i,j in combinations(D,2):
        sums={}
        for k in D:
            a,b=mask(i,k)
            c,d=mask(j,k)
            sums.setdefault((a-c,b-d),[]).append(h[i][k]-h[j][k])
        assert all(reduce20(xs)==(0,)*8 for xs in sums.values())
    print("Two-parameter Hadamard family through class 3 verified coefficient by coefficient.")

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--python-only',action='store_true',help='full reference sweep without a compiler (very slow)')
    args=parser.parse_args()
    print("PC-5142. Exact verification in dimension ten. F_101, zeta_20 -> 32.")
    odd_checks()
    check_examples()
    check_product_identification()
    continuous_example()
    groups=catalogue()
    diagonal_checks()
    reduction_checks()
    print("Beginning full alignment sweep (%s)." % ('Python' if args.python_only else 'embedded C++17'),flush=True)
    check_sweep(groups,args.python_only)
    assert orbit_size(QG,groups[2])==36
    assert all(orbit_size(g,groups[10])==1 for g in FG)
    assert normal_cols(FG[0])!=normal_cols(FG[1])
    strong(H[2],QG,groups[2],"Quaternary",True)
    for s,g in zip(['+i','-i'],FG):
        strong(H[10],g,groups[10],"Fifth roots "+s)
    print("Third-basis counts by fixed ordered pair class",*(36 if i==2 else 1 if i==8 else 2 if i==10 else 0 for i in ALL))
    print("PASS. Each triple with two incident transitions of the specified types is strongly unextendible.")

if __name__=='__main__':
    main()
