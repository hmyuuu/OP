#!/usr/bin/env python3
"""PC-2258. Python 3.9+. Run with the unchanged Zenodo 7117711 dataset2.zip."""
from fractions import Fraction as Q
from itertools import combinations
from collections import defaultdict
from pathlib import Path
from decimal import Decimal as D, getcontext, Inexact
getcontext().prec = 80
getcontext().traps[Inexact] = True
import csv
import itertools
import hashlib
import io
import sys
import zipfile

def check(ok, msg):
    if not ok:
        raise ValueError(msg)

if not __debug__:
    raise RuntimeError("Run without -O")

# Outward-rounded intervals. Endpoints are integer multiples of 10^-16.
S = 10**16

class I:
    __slots__ = 'l', 'h'

    def __init__(self, lo, hi):
        self.l = lo
        self.h = hi

    def __add__(self, b):
        if isinstance(b, int):
            return I(self.l + S*b, self.h + S*b)
        return I(self.l + b.l, self.h + b.h)
    __radd__ = __add__

    def __neg__(self):
        return I(-self.h, -self.l)

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return -self + b

    def __mul__(self, b):
        if isinstance(b, int):
            return I(self.l*b, self.h*b) if b>=0 else I(self.h*b, self.l*b)
        v = (self.l*b.l, self.l*b.h, self.h*b.l, self.h*b.h)
        return I(min(v)//S, -(-max(v)//S))
    __rmul__ = __mul__

    def inv(self):
        check(self.l>0, 'positive divisor')
        return I(S*S//self.h, -(-S*S//self.l))

    def sq(self):
        w = self*self
        return I(max(0, w.l), w.h)

    def mag(self):
        return max(self.h, -self.l)

def iv(a,b=None):
    a,b = Q(a), Q(b if b is not None else a)
    check(a <= b, "interval order")
    return I((a*S)//1, -((-b*S)//1))

B = Q(5,4)
C = B*B

def f(x):
    if x >= C:
        return 0
    return x**-6 - 28*C**-6 + 48*C**-7*x - 21*C**-8*x*x

def f1(x):
    return -6*x**-7+48*C**-7-42*C**-8*x if x<C else 0

def f2(x):
    return 42*x**-8-42*C**-8 if x<C else 0

def deriv(u):
    a,b = Q(u.l,S), Q(u.h,S)
    check(a>Q(1,4),'core clearance')
    return iv(f1(a),f1(b)), iv(f2(b),f2(a))

noise = I(-10**6,10**6)       # 10^-10
tilt = I(-10**11,10**11)      # 10^-5
tiny = I(-10**5,10**5)        # 10^-11
ainv2 = (1+2*noise).inv().sq()
pins = [(k,sign*(iv(B) if k==2 else iv(1))) for k in range(3) for sign in (1,-1)]

def derivatives(x,y,z):
    g = [tiny for _ in range(3)]
    h = [[tiny for _ in range(3)] for _ in range(3)]
    for k,(axis,c) in enumerate(pins):
        d = [v+noise for v in (x,y,z)]
        d[axis] = d[axis]-c
        if k==4:
            d[axis] = d[axis]+tilt
        p,r = deriv(sum(v.sq() for v in d)*ainv2)
        p,r = 2*p*ainv2, 4*r*ainv2.sq()
        if k==4:
            dt = -p*d[2]
        for i in range(3):
            g[i] = g[i]+p*d[i]
            for j in range(3):
                h[i][j] = h[i][j]+r*(d[i].sq() if i==j else d[i]*d[j])+(p if i==j else 0)
    return g,h,dt

def grid(lo,hi,step):
    # integers in thousandths
    for i in range(lo,hi,step):
        yield iv(Q(i,1000),Q(min(i+step,hi),1000))

def transverse(h,margin):
    for i in (0,1):
        check(h[i][i].l-h[i][1-i].mag()>margin*S, 'transverse Hessian')

def axial_test():
    w = iv('-.001','.001')
    for z in grid(-250,250,1):
        g,h,dt = derivatives(w,w,z)
        transverse(h,60)
        m = min(abs(z.l),abs(z.h))
        M = z.mag()
        gz = g[2] if z.l>=0 else -g[2]
        if m>=S//100 and M<=21*S//100:
            check(gz.h < 0,'inner sign')
        if m>=22*S//100:
            check(gz.l > 0,'outer sign')
        if M<=S//100:
            check(h[2][2].h < -20*S,'saddle curvature')
        if m>=21*S//100 and M<=22*S//100:
            for j in range(3):
                check(h[j][j].l-sum(h[j][l].mag() for l in range(3) if l!=j)>50*S,'well Hessian')
                check(h[j][j].h+sum(h[j][l].mag() for l in range(3) if l!=j)<300*S,'well upper')
            if z.l>0:
                check(-7*S<dt.l and dt.h<-5*S, 'upper derivative')
            else:
                check(dt.mag()==0,'lower derivative')
    for z in list(grid(-250,-180,5))+list(grid(180,250,5)):
        v = iv('-.04','.04')
        transverse(derivatives(v,v,z)[1], 1)
    print('PASS prism, two wells, saddle, -7 < signed splitting derivative < -5')

def bound_at(box, upper, eps):
    # Uniform absolute error bound for the squared normalized distance is eps.
    val = 0
    for axis,c in enumerate((Q(1),Q(1),B)):
        for sign in (1,-1):
            q = 0
            for j,(lo,hi) in enumerate(box):
                a = sign*c if axis==j else 0
                if upper:
                    q += max(0,lo-a,a-hi)**2
                else:
                    q += max(abs(lo-a),abs(hi-a))**2
            val += f(q-eps if upper else q+eps)
    return val + (Q(1,10**11) if upper else -Q(1,10**11))

def global_test():
    eps = Q('0.00005')
    def visit(box):
        if all(box[j][1]<=Q('.04') for j in (0,1)) and box[2][0]>=Q('.18') and box[2][1]<=Q('.25'):
            return 0
        if bound_at(box,False,eps)>Q('1.94'):
            return 1
        k = max(range(3),key=lambda j:box[j][1]-box[j][0])
        a,b = box[k]
        check(b-a>Q('0.00001'), 'global energy separation')
        m = (a+b)/2
        return sum(visit(box[:k]+[(l,h)]+box[k+1:]) for l,h in [(a,m),(m,b)])
    # Subdivision along the faces of the exempt well boxes.
    c = list(map(Q,['0','.04','.45']))
    d = list(map(Q,['0','.18','.25','.45']))
    cuts = [list(zip(r,r[1:])) for r in (c,c,d)]
    count = sum(visit(list(b)) for b in itertools.product(*cuts))
    check(bound_at([(Q(0),Q(0))]*2+[(Q('.216'),Q('.216'))],True,eps)<Q('1.925'),'well test')
    check(bound_at([(Q('-.001'),Q('.001'))]*2+[(Q('-.01'),Q('.01'))],False,eps)>Q('2.25'),'saddle test')
    print('PASS global separation,',count,'rational boxes outside well neighborhoods')

def constants():
    for sign in (1,-1):
        q0 = sign*iv('.216079')
        g = derivatives(iv(0),iv(0),q0)[0]
        check(sum(v.mag() for v in g)<S//500, 'root refinement')
    a = iv('-.00004','.00004')
    # Comparison with diagonal matrix by quadratic forms
    lo = Q('189.7')**2*Q('87.18')
    hi = Q('190.4')**2*Q('87.70')
    for sign in (1,-1):
        h = derivatives(a,a,sign*iv('.216079')+a)[1]
        for i in range(3):
            r = sum(h[i][j].mag() for j in range(3) if i!=j)
            check(h[i][i].l-r > (Q('189.7') if i<2 else Q('87.18'))*S and
                  h[i][i].h+r < (Q('190.4') if i<2 else Q('87.70'))*S, 'diagonal bounds')
    check(hi/lo < 1+Q('.014'), 'log determinant')
    check(abs(f1(Q('.9')))<20 and f2(Q('.9'))<100, 'derivative bounds')
    check(Q('1.06')**2 + 2*Q('.2')**2 + Q('.00005') < Q('1.1')**2 and
          25*f(Q('1.1')**2)>2, 'wall guard')
    check(62*(Q('1.62')/Q('.98'))**12<30000 and f((Q('.174')/Q('.6'))**2)>2*10**6, 'Gibbs tails')
    check(2*Q('.025')**2>Q('.03125')**2 and Q('.03')*37/36<Q('.03125'), 'shell coverage')
    check(6*164**2+2+7+6*320**2+2 < 10**18//(4*10**10), 'pigeonhole')
    check((Q('.03')-Q('1e-8'))>Q('.025') and 2*Q('0.025')**2>(Q('.03125')+Q('1e-8'))**2,'pin jitter')
    check((Q('.45')**2*2+Q('1.70')**2)<Q('3.31'),'distance envelope')
    print('PASS curvature prefactor, pin coverage, population and energy inequalities')

# Measurement units here are 10^-8 epsilon. The per-atom archive grid is 10^-10.
DEN = 10**8
ERR = 1000
TEMPS = {488:1024,509:512,558:256,617:128}
SHA = '6ffe2b2c8086cbe83daac4d40316976f4e1115eccff0366a55427bfeb284c18d'
CUTS = (10000,100000,1000000)
# edge window and maximum energy error in fitting one signed log odds times T
TESTS = ((1000000,50000),(10000000,200000),(40000000,2000000))
MASSES = (1200,5250)
SEPARATION = 10000  # 10^-4, strict exclusion below this distance

def member(t,mass):
    return 'nebdf_0.%d_%05d.csv' % (t,mass)

def rows(z,t,mass):
    with z.open(member(t,mass)) as fp, io.TextIOWrapper(fp, encoding='ascii', newline='') as src:
        for r in csv.DictReader(src):
            g,i,j = (int(r[k]) for k in ('glass','Index 1','Index 2'))
            check(1<=g<=TEMPS[t] and i<j and D(r['Tprep'])*1000==t, 'key')
            def energy(k):
                x = D(r[k])*1200*DEN
                check(x==int(x),'energy grid')
                return int(x)
            u,v = energy('$e_1$'),energy('$e_2$')
            a,b,d = (D(r[k]) for k in ('forward barriers','reverse barriers','asymmetry'))
            check(abs(a-b-d)<D('1e-10'), 'barrier identity')
            pr = D(r['PR'])
            freq = min(int(r[k]) for k in ('Frequency 1>2','Frequency 2>1'))
            ok = (int(r['n_intermediates'])==0 and min(a,b)>=D('.01') and
                  D(r['euclidean distance'])>=D('.1') and d>0 and v>u and
                  abs(d*DEN-(v-u))<=200 and 1<=pr<=20 and freq>=1)
            yield (g,i,j),(u,v,d,ok,pr<=10 and freq>=3)

def read_data(z,t):
    def read_table(m):
        table = {}
        for key,row in rows(z,t,m):
            check(key not in table,'duplicate key')
            table[key] = row
        print('  CSV',member(t,m),'rows',len(table))
        return table
    a,b = map(read_table,MASSES)
    gross = sum(abs(d*DEN-(v-u))>10000 for u,v,d,_,_ in b.values())
    keys = sorted(a.keys() & b.keys())
    energies,edges = {},[]
    # Include unmatched and unscreened rows for BOTH exclusion and normalization.
    for table in (a,b):
        for (g,i,j),(u,v,*_) in table.items():
            for k,e in ((i,u),(j,v)):
                check(energies.setdefault((g,k),e)==e,'node energy')
    for key in keys:
        g,i,j = key
        u,v,d,ok,strict = a[key]
        check(b[key][:3]==(u,v,d), 'repeated endpoints')
        if ok and b[key][3]:
            edges.append((g,i,j,v-u,strict and b[key][4]))
    return (len(a),len(b),len(keys),gross,len(edges)),edges,energies

def low(edges):
    return tuple((len(h),len(set(h))) for x in CUTS
                 for h in [[g for g,i,j,d,s in edges if ERR<d<=x-ERR]])

def forced(e,tol):
    n = len(e)
    if min(abs(a-b) for a,b in combinations(e,2))<SEPARATION:
        return False
    y = [a-b for a,b in zip(e,e[1:]+e[:1])]
    if n==3:
        return True
    check(n in (4,5),'bad cycle length')
    return min(abs(y[k]+y[(k+2)%n]) for k in range(n))>2*(tol+ERR)

def merge(lines,p):
    s = set(p)
    while True:
        for c in lines:
            if len(s & c)>=2:
                lines.remove(c)
                s.update(c)
                break
        else:
            lines.append(s)
            return

def graph_test(edges,E,window,tol):
    graphs = defaultdict(lambda:defaultdict(set))
    for g,i,j,d,_ in edges:
        if d+ERR<=window:
            graphs[g][i].add(j)
            graphs[g][j].add(i)
    sizes = []
    witnesses = []
    packing = 0
    for g,A in sorted(graphs.items()):
        lines,used,cycles = [],set(),[]
        def visit(p):
            nonlocal packing
            if len(p)>=3 and p[1]<p[-1] and p[0] in A[p[-1]]:
                en = [E[g,v] for v in p]
                if forced(en,tol):
                    merge(lines,p)
                    cycles.append(p)
                    pairs = {tuple(sorted((i,j))) for i,j in zip(p,p[1:]+p[:1])}
                    if not pairs & used:
                        packing += 1
                        used.update(pairs)
            if len(p)<5:
                for j in sorted(A[p[-1]]):
                    if j>p[0] and j not in p:
                        visit(p+[j])
        for v in sorted(A):
            visit([v])
        line = max(lines,key=len,default=set())
        sizes.append((len(line),g))
        if len(line)>=16:
            witnesses.append((g,line,[p for p in cycles if line.issuperset(p)]))
    stats = tuple(sum(n>=k for n,g in sizes) for k in (3,4,8,16))+(max(sizes,default=(0,))[0],packing)
    return stats,witnesses

def excluded_ids(E):
    # In energy order the nearest other ID in the same glass must be adjacent.
    nodes = sorted(E,key=lambda k:(k[0],E[k]))
    bad = set()
    for a,b in zip(nodes,nodes[1:]):
        if a[0]==b[0] and abs(E[b]-E[a])<SEPARATION:
            bad.update([a,b])
    return bad

W = 10**36
def decay(y,temp):
    # Return integer bounds on W*exp(-y/temp). y>=0, temp in the same energy units.
    check(y>=0,'exponential sign')
    n = 2**48
    d = n*temp
    lo = W*max(d-y,0)//d
    hi = -((-W*d)//(d+y))
    for _ in range(48):
        lo = lo*lo//W
        hi = -((-hi*hi)//W)
    return lo,hi

def catalog(clean,E,temp):
    groups = defaultdict(dict)
    for (g,i),e in E.items():
        groups[g][i]=e
    graphs=defaultdict(lambda:defaultdict(set))
    for g,i,j,d,_ in clean:
        if d+ERR<=40000000:
            graphs[g][i].add(j)
            graphs[g][j].add(i)
    count = hit = total = peak = 0
    for g,A in graphs.items():
        paths=[]
        for i in A:
            for j,k in combinations(sorted(A[i]),2):
                if j>i:
                    paths.extend((i,j,l,k) for l in A[j]&A[k] if l>i)
        if not paths:
            continue
        energy=groups[g]
        base=min(energy.values())
        hi={i:decay(v-base,temp)[1] for i,v in energy.items()}
        lo={i:decay(energy[i]-base+2*ERR,temp)[0] for i in A}
        Z=sum(hi.values())
        scores=[]
        for p in paths:
            a,b,c,d=p
            num=max(0,lo[a]*lo[c]-hi[b]*hi[d],lo[b]*lo[d]-hi[a]*hi[c])
            score=(10**12*8*num**2)//(Z*sum(hi[v] for v in p)**3)
            if score:
                scores.append((-score,p))
        used=set()
        subtotal=0
        for neg,p in sorted(scores):
            if not used.intersection(p):
                used.update(p)
                subtotal -= neg
                count += 1
        hit += subtotal>0
        total += subtotal
        peak=max(peak,subtotal)
    return count,hit,total,peak

# Columns: packed cycles, glass IDs, total score, maximum per-glass score
SCORES = {
  488: ((515,177,169421439624,54828284140),(749,218,36933457472,11562030827)),
  509: ((558,153,150795856103,40649861734),(769,185,29106892593,7758438604)),
  558: ((186,83,39448411492,32391393621),(226,90,8138105294,4317530405)),
  617: ((47,32,41380229944,19597839878),(56,37,3713646707,958343178))
}

# Regression targets only. All reported values come from the CSVs.
OBS = {
488: ((38027,38027,38027,1,28800), ((15,11),(131,81),(1407,295)),
      ((8,6),(57,45),(694,210)), (1,1,0,0,4,1), (55,50,4,1,16,158),
      (114,98,11,0,14,316), (68,62,7,0,14,149)),
509: ((41342,41342,41342,3,29731), ((16,12),(168,84),(1398,246)),
      ((6,6),(74,58),(597,178)), (0,0,0,0,0,0), (44,40,6,0,10,119),
      (111,99,11,1,16,289), (52,47,4,0,8,106)),
558: ((20692,20579,20555,3,13297), ((6,5),(64,43),(686,149)),
      ((2,2),(14,12),(154,74)), (0,0,0,0,0,0), (17,17,1,0,12,39),
      (42,40,1,0,9,82), (10,10,0,0,5,14)),
617: ((11841,11841,11841,0,6772), ((4,4),(39,21),(378,95)),
      ((2,2),(9,8),(57,31)), (0,0,0,0,0,0), (9,6,0,0,4,11),
      (19,17,0,0,6,19), (2,1,0,0,4,2))
}

LOOPS = [[23,35,44,42],[23,36,45,40],[23,40,83,42],[35,43,69,48],
         [35,44,85,48],[40,48,85,83],[42,46,86,83],[44,63,93,85],
         [46,63,93,86],[48,69,93,85]]
SQ_PATH = [11,16,13,19]

def certificate(data,cycles,k,window,tol):
    lines,edge_sizes,residuals = [],[],[]
    for p in cycles:
        check(3<=len(p)<=5 and len(p)==len(set(p)), 'simple cycle')
        y = [data[i] for i in p]
        increments = [b-a for a,b in zip(y,y[1:]+y[:1])]
        edge_sizes.extend(map(abs,increments))
        check(max(edge_sizes) + ERR <= window, 'window')
        if len(p)>3:
            residuals.extend(abs(d+increments[(j+2)%len(p)]) for j,d in enumerate(increments))
        check(forced(y,tol),'rectangle allowed')
        merge(lines,p)
    check(max(map(len,lines))>=k, 'line too small')
    return max(edge_sizes),min(residuals,default=None)

def compact_cycles(line,cycles):
    # The search may find redundant loops. Keep a reproducible certificate.
    paths = sorted(cycles,key=lambda p:(len(p),p))
    for k in reversed(range(len(paths))):
        others = paths[:k]+paths[k+1:]
        lines = []
        for p in others:
            merge(lines,p)
        if line in lines:
            paths = others
    return paths

def replay_line(g,cycles,k,edges,E,window,tol):
    # Check the certificate directly against ALL recorded IDs and the screened
    # edges, independently of the adjacent-pair exclusion used for the search.
    ids = sorted(set().union(*cycles))
    energy = {i:e for (a,i),e in E.items() if a==g}
    closest = min(abs(energy[i]-e) for i in ids for j,e in energy.items() if i!=j)
    check(closest>=SEPARATION,'witness failed all-ID exclusion')
    seen = {(i,j) for a,i,j,d,_ in edges if a==g and d+ERR<=window}
    check(all(tuple(sorted((i,j))) in seen for p in cycles
              for i,j in zip(p,p[1:]+p[:1])), 'missing witness edge')
    relative = {i:energy[i]-energy[ids[0]] for i in ids}
    largest,residual = certificate(relative,cycles,k,window,tol)
    print('    glass',g,'min separation from any other ID (1e-8 units)',closest)
    print('    max edge',largest,'min residual (cycles longer than triangles)',residual,
          'threshold',2*(tol+ERR),'(1e-8 units)')
    print('    relative energies (ID: 1e-8 units)',relative)
    print('    cycles',cycles)
    return relative

def interval_exp(x):
    # Taylor bounds for exp(-x), x in [0,2]
    check(0<=x<=2,'Taylor domain')
    term = total = Q(1)
    for i in range(1,25):
        term *= -x/i
        total += term
    return total-term*x/25,total

def square_test(sq):
    for x in (0,1234567,10**7,2*10**7):
        lo,hi = decay(x,10**7)
        a,b = interval_exp(Q(x,10**7))
        check(lo<=W*b and hi>=W*a, 'independent exponential enclosures disagree')
    # Relative to the first vertex, use up to two edge errors.
    l,r = [Q(1)],[Q(1)]
    for k in SQ_PATH[1:]:
        l.append(interval_exp(Q(sq[k]+2*ERR,10**7))[0])
        r.append(interval_exp(Q(sq[k]-2*ERR,10**7))[1])
    det = (l[0]*l[2]-r[1]*r[3])/sum(r)**2
    check(det>0 and 8*det**2>Q('0.2'),'conditional entropy loss')
    gap = abs(sq[11]+sq[13]-sq[16]-sq[19])
    check(Q(gap-2*ERR,2*10**7)>Q('1.55'),'odds loss')
    print('PASS strict square, energy-only binary fit at T=0.1: log odds error > 1.55, conditional KL > 0.2 nat')
    # A perfect 2-by-2 product with a zero rectangle residual must fail as evidence.
    try:
        certificate({0:0,1:10000000,2:30000000,3:20000000},[[0,1,2,3]],4,*TESTS[-1])
    except ValueError as e:
        check(str(e)=='rectangle allowed','unexpected failure')
        print('PASS negative control rejected an additive rectangle as an obstruction')
    else:
        raise ValueError('negative control accepted')

def grid_lower(n,k):
    # Largest p on a 10^-4 grid with Pr_p[X>=k] <= 1/240.
    base = 10000
    den = base**n
    def small(p):
        q = base-p
        term,acc = q**n,0
        for j in range(k):
            acc += term
            term = term*(n-j)*p//((j+1)*q)
        return 240*acc >= 239*den
    lo,hi = 0,base
    while hi-lo>1:
        mid=(lo+hi)//2
        if small(mid):
            lo=mid
        else:
            hi=mid
    check(small(lo) and (hi==base or not small(hi)), 'binomial inversion')
    return lo

def audit(z,t,n):
    print('Tf=0.%d, prepared glasses %d' % (t,n))
    head,edges,E = read_data(z,t)
    strict = [r for r in edges if r[-1]]
    pairs,tight = low(edges),low(strict)
    check((head,pairs,tight)==OBS[t][:3], 'row audit and low windows '+str(t))
    print('  matched, gross discrepancies (05250), primary screened:',head[2:])
    print('  windows 1e-4/1e-3/1e-2 (pairs, glasses):',pairs,'strict',tight)
    check(all(0<h<=g<=n and h<=b<=a for (a,g),(b,h) in zip(pairs,tight)), 'count order')
    print('  lower hit probabilities in 1e-4 units:',[grid_lower(n,g) for a,g in pairs])
    print('  observed pairs/volume (exact):',', '.join(str(Q(a*9,8000*n)) for a,g in pairs))

    bad = excluded_ids(E)
    clean = [r for r in edges if (r[0],r[1]) not in bad and (r[0],r[2]) not in bad]
    print('  all endpoint IDs',len(E),'excluded at distance <1e-4',len(bad),
          'remaining primary edges before W cut',len(clean))
    labels = ('W=T=0.01 delta=0.05','W=T=0.1 delta=0.02','W=T=0.4 delta=0.05',
              'W=T=0.4 delta=0.05 strict')
    for index,(window,tol) in enumerate((*TESTS,TESTS[-1])):
        selected = [r for r in clean if r[-1]] if index==3 else clean
        stats,found = graph_test(selected,E,window,tol)
        print('  graph',labels[index],stats)
        check(stats==OBS[t][3+index], 'graph '+str(t)+' '+labels[index])
        if t==488 and index==1:
            check(len(found)==1 and len(found[0][1])==16, 'missing W=T=0.1 line')
            g,line,cycles = found[0]
            replay_line(g,compact_cycles(line,cycles),16,edges,E,window,tol)
            print('  PASS W=T=0.1 delta=0.02: 16 states after all-ID exclusions')
        if t==509 and index==2:
            check(any(g==477 and len(line)==16 for g,line,_ in found), 'glass 477')
            replay_line(477,LOOPS,16,edges,E,window,tol)
            print('  PASS W=T=0.4 delta=0.05: 16 states after all-ID exclusions')
        if t==488 and index==3:
            square_test(replay_line(119,[SQ_PATH],4,strict,E,window,tol))

    # Keep the unfiltered union E in the partition sum, even for removed IDs.
    for j,(T,temp) in enumerate((('0.1',10**7),('0.4',4*10**7))):
        score = catalog(clean,E,temp)
        check(score==SCORES[t][j], 'catalog KL '+str(t)+' T='+T)
        m,h,total,peak = score
        check(0<h<=min(m,n) and peak<=total<=peak*h,'score totals')
        print('  W=0.4 T='+T,'rectangles',m,'glasses',h,'score',total,'peak',peak,
              'mean KL lower bound in 1e-8 nats',total//(n*10000))

def main():
    if len(sys.argv)==1:
        root = Path(__file__).resolve().parent
        path = root/'dataset2.zip'
        if not path.is_file():
            path = root/'raw'/'dataset2.zip'
    elif len(sys.argv)==3 and sys.argv[1] in ('--raw-zip','--archive'):
        path = Path(sys.argv[2])
    else:
        raise SystemExit('Usage: python3 verify_all.py [--raw-zip dataset2.zip]')
    if not path.is_file():
        raise SystemExit('Missing archive. Download https://zenodo.org/records/7117711/files/dataset2.zip '
                         'and run verify_all.py --raw-zip PATH')
    with path.open('rb') as fp:
        digest = hashlib.sha256()
        for chunk in iter(lambda: fp.read(1024*1024), b''):
            digest.update(chunk)
        check(digest.hexdigest()==SHA,'archive SHA-256 mismatch: '+digest.hexdigest())
        print('PASS Zenodo 7117711 dataset2.zip',fp.tell(),'bytes SHA-256',digest.hexdigest())
        fp.seek(0)
        with zipfile.ZipFile(fp) as z:
            names = [name for name in z.namelist() if '/' not in name and name.endswith('.csv')]
            expected = [member(t,m) for t in TEMPS for m in MASSES]
            check(sorted(names)==sorted(expected),'expected eight original CSV members')
            print('Raw replay. Graph tuple: glasses forcing >=3, >=4, >=8, >=16, max states, edge-disjoint cycles.')
            print('Assume correct minima and saddles, signed energy error <=1e-5. Energy-only, one-coordinate tests.')
            print('Catalog KL: product fits on selected squares, normalized over all recorded IDs per glass.')
            print('Assume error <=1e-5 per vertex up to a common shift. Score and peak in 1e-12 nats.')
            for t,n in TEMPS.items():
                audit(z,t,n)
    print('PASS eight CSVs, low windows, graph tests and catalog KL bounds at both probes')
    axial_test()
    global_test()
    constants()
    print('PASS')

if __name__=='__main__':
    main()
