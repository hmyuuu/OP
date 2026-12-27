#!/usr/bin/env python3
"""Exact finite checks for the inverse-linear obstruction. Python 3.10+, stdlib."""
import os
import sys
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[key] = "1"
if not __debug__:
    raise SystemExit("Optimization mode is disabled for this verifier.")

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import lcm, prod

def check(test, message):
    if not test:
        raise ValueError(message)

def negative(label, f):
    try:
        f()
    except ValueError as error:
        print("Negative control rejected:", label, "-", error)
        return
    raise RuntimeError("negative control was accepted: " + label)

def numerical():
    q, z = F(9, 8), F(3, 8)
    odd = z / (1 - z*z/6)
    even = z*z / (2*(1 - z*z/12))
    check((odd, even) == (F(48,125), F(18,253)), "series bounds")
    check(2-q-2*odd-q*even == F(6821,253000), "strictness constant")
    print("Series certificate: O <=", odd, "D_e <=", even,
          "slack >=", 2-q-2*odd-q*even)
    print("T ray: n, lambda, new F-1, Petkov F-1")
    for n in (2, 3, 5, 11, 12, 20, 50, 100):
        lam = F(1, 8*n)
        gap = lam/(1-lam)
        old = F(4, 5*n*2**n)
        check(gap == F(1, 8*n-1), "T conversion")
        check(9*n*lam == q and 3*n*lam == z, "T budget")
        check((gap > old) == (n >= 3), "gap comparison")
        print(n, lam, gap, old)

# Gaussian integers, represented by pairs of ordinary integers.
def mul(a,b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]

def local_tables():
    units = ((0,0), (1,0), (0,1))
    for eta in (-1, 1):
        rows = []
        for a in units:
            line = ""
            for b in units:
                r,s = mul(a,b)
                x = (1+eta*r, eta*s)
                y = (a[0]+b[0], a[1]+b[1])
                check(x != (0,0) or y != (0,0), "zero cell")
                if x == (0,0):
                    line += "B"
                else:
                    matches = [p for p,u in zip("ZXY",units) if y == mul(x,u)]
                    check(len(matches) == 1, "unexpected ratio")
                    line += matches[0]
            rows.append(line)
        check(rows == (["ZXY","XBY","YYY"] if eta == -1
                       else ["ZXY","XXX","YXB"]), "two-line table")
        print("Two-line table eta =", eta, " / ".join(rows))

def lagrangians(d):
    """Reduced echelon bases in bit order x_0,...,x_{d-1},z_0,...,z_{d-1}."""
    for piv in combinations(range(2*d),d):
        candidates = []
        for p in piv:
            row = [1 << p]
            for j in range(p+1,2*d):
                if j not in piv:
                    row += [v | (1 << j) for v in row]
            candidates.append(row)
        def extend(rows):
            if len(rows) == d:
                yield tuple(rows)
                return
            for u in candidates[len(rows)]:
                if all(((u & (v >> d)) ^ ((u >> d) & v)).bit_count() % 2 == 0
                       for v in rows):
                    yield from extend(rows+[u])
        yield from extend([])

def pauli_rows(d):
    """All pure signed stabilizers as sparse Pauli expectations.

    Site zero is the output. Inputs are transposed for the Choi contraction.
    Base-four digits 0,1,2,3 stand for I,X,Y,Z, respectively.
    """
    mask = (1 << d)-1
    label, ycount, transpose = [], [], []
    for a in range(4**d):
        x, z = a & mask, a >> d
        label.append(sum((0,1,3,2)[((x >> j)&1)+2*((z >> j)&1)] << (2*j)
                         for j in range(d)))
        ycount.append((x & z).bit_count())
        transpose.append((-1)**((x & z) >> 1).bit_count())
    for basis in lagrangians(d):
        # Hermitian P(x,z) = i^(#Y) X^x Z^z.
        group = [(0,1)]
        for b in basis:
            more = []
            for a,sign in group:
                phase = (ycount[a]+ycount[b]-ycount[a^b]+2*((a >> d)&b).bit_count())%4
                check(phase in (0,2), "noncommuting basis")
                more.append((a^b, sign if phase == 0 else -sign))
            group += more
        base = [(label[a], sign*transpose[a]) for a,sign in group]
        for signs in range(1 << d):
            yield [(p, -v if (k & signs).bit_count()%2 else v)
                   for k,(p,v) in enumerate(base)]

def scaled(values):
    den = lcm(*(x.denominator for x in values))
    return den, [int(den*x) for x in values]

def bits(i):
    return 1 << i

class Grid:
    def __init__(self,n):
        self.n, self.N = n, 4**n
        self.cells = range(self.N)
        self.p = [tuple((v >> (2*i)) & 3 for i in range(n)) for v in self.cells]
        self.U = [sum(bits(i) for i,p in enumerate(row) if not p) for row in self.p]
        self.subsets = range(1 << n)
        self.full = [v for v in self.cells if not self.U[v]]
        self.partial = [v for v in self.cells if self.U[v]]
        self.ext = [[x for x in self.full if all(not p or p==q for p,q
                    in zip(self.p[v],self.p[x]))] for v in self.cells]
        self.lines = [[] for _ in self.cells]
        self.updates = []
        for i in range(n):
            step = 4**i
            for v in self.cells:
                if self.U[v] & bits(i):
                    a,b,c = v+step, v+2*step, v+3*step
                    self.lines[v].append((i,a,b,c))
                    for k in range(4):
                        self.updates.append((4*v+k,4*a+k,4*b+k,4*c+k))
        self.squares = []
        for x in self.full:
            for i,j in combinations(range(n),2):
                v = x - (self.p[x][i] << (2*i))
                w = x - (self.p[x][j] << (2*j))
                base = v - (self.p[x][j] << (2*j))
                self.squares.append((v,w, self.ext[base]))
        self.counts = Counter()

    def project(self, sparse):
        t = [0]*(4*self.N)
        for p,v in sparse:
            t[p] = v
        # A fixed axis contributes I + P. Free axes contribute I.
        for src,a,b,c in self.updates:
            k = t[src]
            t[a] += k
            t[b] += k
            t[c] += k
        mass = t[::4]
        output = [0]*self.N
        for v,h in enumerate(mass):
            x,y,z = t[4*v+1:4*v+4]
            check(h>=0 and abs(x)+abs(y)+abs(z) in (0,h), "partial output")
            if x or y or z:
                output[v] = (x+2*y+3*z)//h
            elif h and not self.U[v]:
                raise ValueError("nonpure full output")
        aligned = {}
        for v in self.partial:
            if not mass[v] or output[v]:
                continue
            for i,a,b,c in self.lines[v]:
                if sorted((output[a],output[b],output[c])) == [1,2,3]:
                    check(v not in aligned and mass[a]==mass[b]==mass[c]==mass[v],
                          "aligned pairing or norm")
                    aligned[v] = (i,a,b,c)
            if v not in aligned:
                check(any(output[x]<0 and mass[x]>=mass[v] for x in self.ext[v]),
                      "bad completion")
                self.counts["other"] += 1
        self.counts["aligned"] += len(aligned)
        for v,w,square in self.squares:
            if v in aligned and w in aligned:
                check(sum(output[x]<0 for x in square)==1, "bad corner")
                self.counts["intersections"] += 1
        return mass,output,aligned

class Trial:
    """Clear denominators once, then run all branch tests over integers."""
    def __init__(self,g,rows,name,two=False):
        self.g, self.name = g,name
        n = g.n
        weights = [tuple(F(x,sum(row)) for x in row) for row in rows]
        m = list(map(min,weights))
        pattern = [0,1,2] if two else [0,0,1]
        mean = [sum(x*y for x,y in zip(sorted(w,reverse=True),pattern))
                for w in weights]
        d = F(9,8)/sum(t/h**2 for t,h in zip(mean,m))
        lam = [t*d for t in mean]
        costs = [p*d for p in pattern]
        q = sum(l/h**2 for l,h in zip(lam,m))
        z = sum(l/h for l,h in zip(lam,m))
        check(q == F(9,8) and max(costs)<=z, "profile budget")
        self.q,self.z = q,z
        self.cone = q-z
        for w,l in zip(weights,lam):
            check(sum(x*x for x in w)<(1-l)**2, "nonphysical input")
            check(all(sum(x*y for x,y in zip(w,p))>=l for p in permutations(costs)),
                  "orbit witness")
        C,cc = scaled(costs)
        self.c = [C]+cc+[2*C-x for x in reversed(cc)]  # indexed by signed axes
        self.C = C
        ratio = {(i,a,b,c):lam[i]/sum(weights[i][k]*costs[p-1]
                                    for k,p in enumerate((a,b,c)))
                 for i in range(n) for a,b,c in permutations((1,2,3))}
        self.R = lcm(*(x.denominator for x in ratio.values()))
        self.r = {k:int(v*self.R) for k,v in ratio.items()}
        def subprod(values,U):
            return prod((x for i,x in enumerate(values) if U & bits(i)), start=F(1))
        self.lamden,self.sign = scaled([subprod([-l for l in lam],U)
                                        for U in g.subsets])
        self.minprod = [subprod(m,U) for U in g.subsets]
        odd = sum(subprod([l/h for l,h in zip(lam,m)],U)
                  for U in g.subsets if U.bit_count()%2)
        even = sum(subprod([l/h for l,h in zip(lam,m)],U)
                   for U in g.subsets if U and not U.bit_count()%2)
        self.odd = odd
        self.gap = 2-q-2*odd-(q-z)*even
        check(self.gap>0,"final bracket")
        W,self.w = scaled([prod(weights[i][p-1] if p else F(1)
                               for i,p in enumerate(row)) for row in g.p])
        # Independent contraction against the original Pauli expansion of
        # tensor_i (tau_i - lambda_i I/2) and W on the output.
        direct = []
        for row in g.p:
            factor = prod(weights[i][p-1] if p else 1-lam[i] for i,p in enumerate(row))
            for y in [F(1)]+[x-1 for x in costs]:
                direct.append(factor*y)
        self.dden,self.direct = scaled(direct)
        self.scale = W*self.C*self.R*self.lamden
        self.excess = self.tight = self.strict = 0

    def test(self,sparse,mass,out,aligned):
        g,C,R = self.g,self.C,self.R
        residual = [R]*g.N
        for v,(i,a,b,c) in aligned.items():
            r = self.r[i,out[a],out[b],out[c]]
            residual[v] = 0
            residual[a] -= r
            residual[b] -= r
            residual[c] -= r
        plus,minus = [0]*(1<<g.n),[0]*(1<<g.n)
        B = beta = 0
        for v,h in enumerate(mass):
            if not h:
                continue
            U = g.U[v]
            term = self.w[v]*h*self.c[out[v]]*residual[v]
            if term>=0:
                plus[U] += term
            else:
                minus[U] -= term
            if not U and out[v]<0:
                beta += self.w[v]*h*C*R
                B += term
        H,X = plus[0]-B,minus[0]
        self.excess += (X>0)
        check(X*self.cone.denominator <= beta*self.cone.numerator, "intersection")
        check(B*self.z.denominator >= (2*self.z.denominator-self.z.numerator)*beta,
              "bad cost")
        J = 0
        for U in g.subsets:
            num,den = self.minprod[U].numerator,self.minprod[U].denominator
            check(plus[U]*num*self.z.denominator <=
                  den*((H+B)*self.z.denominator+beta*self.z.numerator),
                  "positive part")
            check(minus[U]*num<=den*X, "negative part")
            J += self.sign[U]*(plus[U]-minus[U])
        raw = sum(val*self.direct[p] for p,val in sparse)
        check(J*self.dden == raw*self.scale, "regrouped vs direct")
        check(J>=0, "negative witness")
        self.tight += (J==0)
        # An output-input Bell factor has three perfect two-site Pauli
        # correlations. Test the unnormalized strictness bound independently.
        if not out[0] and not any(sum((p & 3)!=0 and
                (p >> 2) in (4**i,2*4**i,3*4**i) for p,v in sparse)==3
                for i in range(g.n)):
            mprod = self.minprod[-1]
            check(J*253000*mprod.denominator >=
                  6821*self.scale*mprod.numerator, "strictness margin")
            self.strict += 1
        check(J*self.odd.denominator*self.gap.denominator >= self.lamden*(
              (self.odd.denominator-self.odd.numerator)*H*self.gap.denominator
              +self.gap.numerator*beta*self.odd.denominator), "last inequality")

def exhaustive(n):
    g = Grid(n)
    inputs = [(1,2,3),(4,1,3),(2,5,3)][:n]
    trials = [Trial(g,[(1,1,1)]*n,"T"), Trial(g,inputs,"unequal"),
              Trial(g, inputs,"two nonzero costs",True)]
    count = 0
    for sparse in pauli_rows(n+1):
        data = g.project(sparse)
        for trial in trials:
            trial.test(sparse,*data)
        count += 1
    check(count == (0,60,1080,36720)[n], "stabilizer count")
    print("Inputs",n,"signed Choi states",count,"aligned cells",g.counts["aligned"],
          "other cells",g.counts["other"],"intersections",g.counts["intersections"])
    for trial in trials:
        print(" ",trial.name, "q",trial.q,"z",trial.z,"zero witness",trial.tight,
              "positive excess",trial.excess,"strictness tests",trial.strict)
    if n==2:
        check(trials[0].excess>0 and g.counts["intersections"]>0, "collision coverage")
        negative("omit all overlap corrections",
                 lambda: check(trials[0].excess==0, "positive excess found"))

def main():
    numerical()
    local_tables()
    # Deliberately wrong facet for the identity channel on the one-input T corner.
    # The Bell stabilizer II,XX,-YY,ZZ has all plus signs after input transpose.
    r = F(8,21)
    target = next(row for row in pauli_rows(2) if dict(row)=={0:1,5:1,10:1,15:1})
    def bell_test(c):
        co = [1,-1,-1,-1+c]
        value = sum(v*co[p%4]*([1,r,r,r][p//4]) for p,v in target)
        check(value>=0, "identity violates the proposed facet with value "+str(value))
    bell_test(F(3,8))
    negative("replace true facet by octahedron plane", lambda: bell_test(0))
    for n in (1,2,3):
        exhaustive(n)
    print("PASS: all finite checks and both negative controls.")

if __name__ == "__main__":
    main()
