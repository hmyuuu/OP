#!/usr/bin/env python3
"""Independent finite checks of PC-5543, issue 4449. Python 3.10+, standard library.
Run with no options for the mathematics. --pinned-dir checks bytes without
importing or executing submitted code. --controls expects each fault to fail.
--mutate NAME runs one faulty check and should exit with status 1.
"""
import argparse
import hashlib
import json
import math
import re
import sys
import zlib
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import permutations, product
from pathlib import Path

PIN = 'f8ac9cb4cac6b4d1305fc49159c22ea3633cce3b'
# Public Git blob identifiers for the pin. No submission content is needed.
BLOBS = {
    'AI_TRAJECTORY.md': 'eef1bc4eaeced4a26fb17112bf0949eb78c1e5c1',
    'README.md': '365607930e4b6eee70ecdc7038cd93fb38a29cf7',
    'REVIEW.md': 'cd409bfbabf769cfad84fc532226ac1e5d74a8e4',
    'SHA256SUMS.txt': 'b287c1f7459f9858e2a9eb8811ddbb83dd572cc0',
    'check_critical.py': '0ed2be69833cf8693783b5c04e6caed46350423f',
    'independent/AUDIT.md': '07de4cda0a364112b5167a6d16f830cdc2930391',
    'independent/BOUNDARY.md': '252d82f7d01c0009825c861926a5fda64b0b2108',
    'independent/check_excursions.py': 'b6a14b83e35203f3116b2ae710b3d1d00a94fe5a',
    'independent/check_splits.py': '756eb7319f6e8c0afcef229c8c76aa09954c3d0d',
    'output/pdf/PC5543.pdf': '02a71476bd94ceacdd4fa5ae5f3ee06bac7e6274',
    'paper/collision.tex': '7d43c3b818b6586f119ab319a0147ad508bf9f2a',
    'paper/critical.tex': 'f054ae2fd8a20faf0b715b0c99c855629caf3444',
    'paper/fluctuations.tex': 'b0d8b41aff2decd3f7f10a5c3230e33a0d27e140',
    'paper/samples.tex': '82de284883ed7c7c7dd8be974d7bfd1ec2af1f60',
    'paper/strips.tex': '0ecbae859b933e6233c65eb8f507a767061503ac',
    'trace/ai_trajectory.jsonl': '60ce9e7da116a0cd6ab9fe3d54fe555d0c455aca',
}


class Mismatch(Exception):
    pass


def equal(actual, expected, label):
    if actual != expected:
        raise Mismatch(f"{label} got {actual}, expected {expected}")


def check_files(root):
    data = {}
    for name, digest in BLOBS.items():
        p = root
        for part in name.split('/'):
            p = p / part
            equal(p.is_symlink(), False, f"symlink {name}")
        b = p.read_bytes()
        h = hashlib.sha1(b'blob %d\0' % len(b) + b).hexdigest()
        equal(h, digest, name)
        data[name] = b
    rows = data['SHA256SUMS.txt'].decode().splitlines()
    equal(len(rows), 8, 'manifest rows')
    for line in rows:
        digest, name = line.split()
        equal(hashlib.sha256(data[name]).hexdigest(), digest, name)
    # Small structural cross-check for this known pdfTeX file only.
    pages = 0
    for payload in re.findall(rb'\bstream\r?\n(.*?)\r?\nendstream',
                              data['output/pdf/PC5543.pdf'], re.S):
        try:
            raw = zlib.decompress(payload)
        except zlib.error:
            continue
        pages += len(re.findall(rb'/Type\s*/Page\b', raw))
    equal(pages, 23, 'page objects')
    events = list(map(json.loads, data['trace/ai_trajectory.jsonl'].splitlines()))
    dates = [e['timestamp'] for e in events]
    equal(dates, sorted(dates), 'trace chronology')
    equal(len(set(e['session_id'] for e in events)), 4, 'sessions')
    equal(Counter(e['event_type'] for e in events),
          dict(assistant_message=3, tool_call=44, tool_output=34), 'event counts')
    print(f"pin {PIN}   16 Git blobs, 8 SHA-256 entries, {pages} pages, {len(events)} events in 4 sessions")


def cycles(p):
    seen = set()
    count = 0
    for i in range(len(p)):
        if i not in seen:
            count += 1
            while i not in seen:
                seen.add(i)
                i = p[i]
    return count


def compose(p, q):
    return tuple(p[i] for i in q)


def solve(a, b):
    rows = [list(map(Q, row)) + [Q(x)] for row, x in zip(a, b)]
    # All Gram matrices here are positive definite.
    for i, row in enumerate(rows):
        pivot = row[i]
        row[:] = [v / pivot for v in row]
        for j, r in enumerate(rows):
            if j != i and r[i]:
                r[:] = [v-r[i]*w for v, w in zip(r, row)]
    return [row[-1] for row in rows]


@cache
def haar_weights(d, columns):
    """Coefficients of the twirl of a tensor of column projectors."""
    perms = list(permutations(range(len(columns))))
    gram, hits = [], []
    for p in perms:
        inverse = tuple(p.index(i) for i in range(len(p)))
        gram.append([d**cycles(compose(inverse, q)) for q in perms])
        hits.append(all(columns[i] == columns[p[i]] for i in range(len(p))))
    return tuple(zip(perms, solve(gram, hits)))


def output_moment(d, columns, outcomes):
    return sum(w for p, w in haar_weights(d, columns)
               if all(outcomes[i] == outcomes[p[i]] for i in range(len(p))))


def purity(columns):
    # Tr of the global permutation against a partial swap on one leg.
    partial = tuple(i ^ 1 for i in range(len(columns)))
    return sum(w * 2**(cycles(p) + cycles(compose(p, partial)))
               for p, w in haar_weights(4, columns))


def haar(fault):
    for d in (4, 5, 8):
        for b, z in product((0, 1), repeat=2):
            # Input and test projectors are identical or orthogonal.
            exy = d*d * output_moment(d, (0, 1-b), (0, 1-z))
            equal(exy-1, Q((d*b-1)*(d*z-1), d*d-1), 'two-copy cut')
        for same in (False, True):
            # Besides the identical basis, test a mixed basis. Within its
            # first two rows use the real Hadamard basis, with unit norm.
            cols = (0, int(not same))
            for rotate in (False, True):
                def test(i, j):
                    vectors = []
                    def vec(x, mixed):
                        if mixed and rotate and x < 2:
                            return (1, (-1)**x) + (0,)*(d-2)
                        return tuple(int(x == k) for k in range(d))
                    for h in (i, j):
                        vectors.extend([vec(h, False), vec(h, True)])
                    dot = [[sum(x*y for x,y in zip(u,v)) for v in vectors] for u in vectors]
                    def trace(p):
                        return math.prod(Q(dot[k][v], dot[k][k]) for k,v in enumerate(p))
                    return sum(w*trace(p) for p,w in haar_weights(d, cols*2))
                zz = Q(d-int(rotate), d)
                ey = 1 + (d*int(same)-1)*(d*zz-1)/(d*d-1)
                ey2 = d*d*sum(test(i,j) for i in range(d) for j in range(d))
                var = ey2-ey**2
                equal(0 <= var <= Q(48,d), True, 'cut variance inequality')
                if same and not rotate:
                    equal(ey-1, Q(d-1,d+1), 'Haar mean')
                    equal(var, Q(4*d*d*(d-1),(d+1)**2*(d+2)*(d+3)), 'Haar variance')
        # Haar third empirical moment and its square via simplex integrals.
        def simplex(*orders):
            k = sum(orders)
            return Q(d**k * math.prod(map(math.factorial, orders)), math.prod(range(d,d+k)))
        equal(simplex(3), Q(6*d*d,(d+1)*(d+2)), 'third moment')
        equal((simplex(6)+(d-1)*simplex(3,3))/d,
              Q(d**4*(720*d+36*d*(d-1)), math.prod(range(d,d+6))), 'sixth moment')
    p = purity((0,0))
    p2, pp = [purity((0,0,i,i)) for i in (0,1)]
    v, cov = 4*(p2-p*p), 4*(pp-p*p)
    equal((2*p-1,v,cov), (Q(3,5),Q(12,175),Q(2,175)), 'Bloch moments')
    vout = (v+(0 if fault == 'independent-columns' else 3)*cov)/4
    equal(vout, Q(9,350), 'output radius variance')
    equal(2*v/9, Q(8,525), 'time one')
    h = Q(1,3)+p*Q(5,9)
    bounds = [2*h*h*x for x in (v,vout,v+vout)]
    equal(bounds, [Q(56,675), Q(21,675), Q(77,675)], 'projection bounds')
    print("Haar Gram solves at orders 2 and 4, 12 collision variances, simplex moments OK")
    print(f"R mean {2*p-1}, variance {v}, distinct-column covariance {cov}, output variance {vout}")
    print("time-one bound", 2*v/9, "projection h", h, "bounds", *bounds)


def local(fault):
    # Explicit pair indices for Tr(F) and Tr(full_swap F) after a twist.
    # Pauli (x,z) maps i to i^x with sign (-1)^(z.i), up to global phase.
    for mask, x, z in product(range(4), repeat=3):
        tr, st = 0, 0
        for i,j in product(range(4), repeat=2):
            diff = (i ^ j ^ x) & mask
            a,b = i ^ diff, j ^ diff
            sign = (-1)**((diff & z).bit_count())
            tr += sign * ((i,j) == (a,b))
            st += sign * ((j,i) == (a,b))
        ab = solve([[16,4],[4,16]], [tr,st])
        if mask == 0:
            expect = [1,0]
        elif mask == 3:
            expect = [Q(4,15),Q(-1,15)] if x|z else [0,1]
        elif (x|z)&mask:
            expect = [Q(8,15),Q(2 if fault == 'twist-sign' else -2,15)]
        else:
            expect = [Q(2,5)]*2
        equal(ab, expect, 'local swap coefficients')
        equal(sum(map(abs,ab)) <= 1, True, 'column norm')
    for gamma in (Q(0), Q(1,25), Q(1,2), Q(1)):
        dist = [1-3*gamma/4]+[gamma/4]*3
        labels = [sum(dist[a]*dist[a^b] for a in range(4)) for b in range(4)]
        theta = 3*(2*gamma-gamma**2)/4
        equal(labels, [1-theta]+[theta/3]*3, 'relative Pauli distribution')
        scale = 5
        tilt = (dist[0]**2+3*dist[1]**2*scale**2)/labels[0]
        equal(tilt, 1+3*(scale**2-1)*gamma**2/(16*labels[0]), 'equal-site tilt')
    poly = [30, -11 if fault == 'score' else -12, 1]
    square = [0]*5
    for j,k in product(range(3), repeat=2):
        square[j+k] += poly[j]*poly[k]
    coeff = [0]+[a-b for a,b in zip(square+[0],[0]+square)]
    margin = sum(c*math.factorial(k) for k,c in enumerate(coeff))
    equal(margin, 12, 'exponential score margin')
    print("64 twisted swap traces, relative-label probabilities and equal-site tilt OK, score margin", margin)


def cones(fault):
    # Physical supports on a line. Multiply integer masses by 5 per processed
    # pair, including inactive pairs. Test singleton and diagonal events
    # against the method of images for the killed interval walk.
    v = {1 << 9: 1}
    den = 1
    for t in range(1,10):
        for i in range(10-t, 10+t, 2):
            u = defaultdict(int)
            edge = 3 << i
            for state, mass in v.items():
                if state & edge:
                    rest = state & ~edge
                    for lab,mult in ((1,1),(2,1),(3,3)):
                        u[rest | (lab << i)] += mass*mult
                else:
                    u[state] += mass*5
            v = u
            den *= 5
        by_size = Counter()
        for state, mass in v.items():
            by_size[state.bit_count()] += mass
        equal(sum(by_size.values()), den, 'cone mass')
        diag = sum(Q(mass, den*3**j) for j,mass in by_size.items())
        single = Q(by_size[1], den)
        r = t-1
        a = b = 0
        for j in range(1,t+1):
            image = math.comb(2*r, r+j+1)
            count = math.comb(2*r, r+j-1) - (0 if fault == 'no-killing' else image)
            mass = count*Q(4,25)**r
            a += mass * Q(4,15)*(1-Q(1,4**j))
            b += mass * Q(8*j, 5*4**j)
        equal((a,b), (diag,single), f'cone depth {t}')
        if not fault:
            print(f"line t={t}  a={diag}  b={single}")
    # Solve (I-K)f=g directly for each payoff, rather than summing a Green row.
    # Write p=1/4 for the bounded characteristic root. L=25(I-K).
    # L(1)=9, L(p^j)=0, L(j p^j)=15 p^j,
    # L(j^2 p^j)=(30j-17)p^j. Enforce f(0)=0.
    p = Q(1,4)
    equal(17*p-4*(1+p*p), 0, 'characteristic root')
    def fa(j):
        return Q(4,15)*25*((1-p**j)/9-j*p**j/15)
    def fb(j):
        return Q(8,5)*25*(Q(j*j,30)+Q(17*j,450))*p**j
    equal((fa(0),fb(0)), (0,0), 'absorbing boundary')
    for j in range(1,25):
        for f, g in ((fa,Q(4,15)*(1-p**j)),(fb,Q(8*j,5)*p**j)):
            equal(17*f(j)-4*f(j-1)-4*f(j+1), 25*g, 'Poisson equation')
    at, bt = fa(1), fb(1)
    equal((at,bt), (Q(4,9),Q(32,45)), 'Green sums')
    a0 = 0 if fault == 'no-time-zero' else Q(1,3)
    lin, quad = Q(3,2)*(2*at+a0), Q(3,4)*bt
    equal(lin, Q(11,6), 'boundary coefficient')
    equal(quad, Q(8,15), 'bulk coefficient')
    log2 = Q(3,4)-Q(3,2)**2/2
    equal((log2,quad+log2), (Q(-3,8),Q(19,120)), 'quadratic log corrections')
    equal(Q(4,15)*Q(25,9)*(1-p), Q(5,9), 'surviving interval coefficient')
    print("Green sums", at, bt, "exponents", lin, quad, "log corrections", log2, quad+log2)


def swap_mean(n, depth, gamma, omit=False):
    # Pull back d*sum_x |xx><xx|. The first twirl is computed from
    # I+x Z⊗Z per site. Continue in the basis of partial swaps only.
    x = (1-gamma)**2
    v = {0: Q(1)}
    for t in reversed(range(depth)):
        for i in range(t%2,n,2):
            edge = (1<<i) | (1<<((i+1)%n))
            u = defaultdict(Q)
            for mask, mass in v.items():
                k = (mask & edge).bit_count()
                if t == depth-1:
                    y = Q(1) if omit else x
                    s = (2*y+y*y)/15
                    a,b = 1-s, 4*s
                else:
                    # Pulling noise through k swaps independently replaces
                    # each by x F + (1-x)I/2. Twirl the surviving sites.
                    a = b = 0
                    for j in range(k+1):
                        w = math.comb(k,j)*x**j*((1-x)/2)**(k-j)
                        a += w*(1,Q(2,5),0)[j]
                        b += w*(0,Q(2,5),1)[j]
                rest = mask & ~edge
                u[rest] += mass*a
                u[rest | edge] += mass*b
            v = u
    return sum(v.values())-1


@cache
def orbit(m, s):
    return min(((s << j) | (s >> (m-j))) & ((1<<m)-1) for j in range(m))


@cache
def row_counts(m, s):
    # Given an active gate, assign one of the three possible output
    # supports. Group by rotations and number of double outputs.
    sites = [j for j in range(m) if s>>j & 1]
    counts = Counter()
    for choice in product((1,2,3), repeat=len(sites)):
        dest = 0
        for j, choice_j in zip(sites, choice):
            if choice_j & 1:
                dest |= 1 << j
            if choice_j & 2:
                dest |= 1 << ((j+1)%m)
        counts[orbit(m,dest),choice.count(3)] += 1
    return counts


def reverse_curve(n, depth, gamma, fast=False):
    # Start at diagonal observables on the noisy output and work backwards.
    # Terminal test against |0> has probability 1/5 per last active pair.
    m, x = n//2, (1-gamma)**2
    zero = float if fast else Q
    orbits = Counter(orbit(m,k) for k in range(1,1<<m))
    v, end, transitions = {}, {}, {}
    for s, mult in orbits.items():
        h = s.bit_count()
        v[s] = mult*(2*x+x*x)**h
        end[s] = zero(1)/5**h
        table = defaultdict(zero)
        for (dest,both), count in row_counts(m,s).items():
            table[dest] += count * 3**both * x**(h+both) / 5**h
        transitions[s] = list(table.items())
    for _ in range(depth-1):
        u = defaultdict(zero)
        for s, mass in v.items():
            for dest, prob in transitions[s]:
                u[dest] += mass*prob
        v = u
    return sum(mass*end[s] for s,mass in v.items())


def periodic(fault):
    cases = 0
    for n, depth in product((2,4,6,8),(1,2,3,5)):
        for gamma in (Q(0),Q(1,2*n),Q(1,7),Q(1)):
            mean = swap_mean(n,depth,gamma,omit=fault=='no-final-noise')
            equal(mean, reverse_curve(n,depth,gamma), f'periodic n={n} L={depth} gamma={gamma}')
            cases += 1
    print(f"{cases} exact periodic mean comparisons including gamma=1 as a channel check")
    # Ground truth here is only the displayed finite diagnostic, to 9 places.
    observations = {
        0.10: (163930257,210259160,221856586,223519771,222611963,221252277,219991992,218932428),
        0.25: (657604612,763228361,779946970,767815845,749132628,731447747,716716080,704948970),
    }
    for alpha, vals in observations.items():
        result = []
        for n, match in zip(range(6,21,2), vals):
            rate, depth = alpha/n, 5*n
            mean = reverse_curve(n,depth,rate,True)
            val = math.log(mean)-n*depth*math.log1p(-.75*rate*(2-rate))
            equal(round(val*1e9), match, f'diagnostic n={n} alpha={alpha}')
            result.append(f'{val:.9f}')
        print("reversed log(m/w) alpha", alpha, "n=6:2:20", *result)


def transpose(a):
    return list(zip(*a))


def mm(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in transpose(b)] for row in a]


def mixture(fault):
    # Direct two-qubit density matrices vs a sum over actual Pauli paths.
    # The real representative XZ differs from Y only by a phase.
    ix = range(4)
    rho = [[Q(i == 0 and j == 0) for j in ix] for i in ix]
    def conj(g, x):
        return mm(mm(g,x), transpose(g))
    def gate(v):
        norm = sum(x*x for x in v)
        return [[int(i==j)-Q(2*v[i]*v[j],norm) for j in ix] for i in ix]
    a,b = gate([1,2,3,4]), gate([2,-1,0,4])
    def diag(x):
        return [x[i][i] for i in ix]
    def channel(r, bit, gamma):
        # Restore both diagonal blocks of the chosen qubit from their mean.
        return [[(1-gamma)*r[i][j] + (gamma*(r[i][j]+r[i^bit][j^bit])/2
                 if not ((i^j)&bit) else 0) for j in ix] for i in ix]
    def paths(r,g):
        for x,z in product(ix,repeat=2):
            weight = (x|z).bit_count()
            prob = (1-3*g/4)**(2-weight)*(g/4)**weight
            yield prob, [[r[i^x][j^x]*(-1)**(((i^j)&z).bit_count())
                          for j in ix] for i in ix]
    def norm(y):
        return 4*sum(t*t for t in y)
    for g in (Q(0), Q(1,5), Q(2,3)):
        r = rho
        for u in [a,b]:
            r = channel(channel(conj(u,r),1,g),2,g)
        q = diag(r)
        ideal = diag(conj(b,conj(a,rho)))
        beta = (1-3*g/4)**4
        prob = [0]*4
        residual = [0]*4
        w = 0
        for i,(p1,s) in enumerate(paths(conj(a,rho),g)):
            for j,(p2,t) in enumerate(paths(conj(b,s),g)):
                pp = p1*p2
                w += pp**2
                for k in ix:
                    prob[k] += pp*t[k][k]
                    if i or j:
                        residual[k] += pp*(t[k][k]-Q(1,4))
        equal(prob, q, 'Pauli mixture')
        equal(w,(1-3*(2*g-g*g)/4)**4,'coincidence weight')
        equal(norm(residual), norm([q[k]-Q(1,4)-beta*(ideal[k]-Q(1,4))
                                    for k in ix]), 'removed zero history')
        score = [4*y-1 for y in q]
        c = norm(q)-1
        equal(sum(score), 0, 'uniform mean')
        equal(sum(t*t for t in score)/4, c, 'uniform second moment')
        law = [Q(1,4)]*4 if fault == 'uniform-shots' else q
        equal(sum(p*z for p,z in zip(law,score)), c, 'self-score mean')
    print('Two-layer density evolution, 256 histories per rate, residual and both score laws OK')


def cuts(fault):
    # Deterministic rational orthogonal gates and signed Pauli permutations.
    d = 4
    indices = range(d)
    eye = [[Q(i==j) for j in indices] for i in indices]
    def reflection(h):
        v = [1+h,2-h,3,4+h]
        return [[eye[i][j]-Q(2*v[i]*v[j],sum(x*x for x in v))
                 for j in indices] for i in indices]
    def pauli(j):
        x, z = [(1,2),(0,3),(3,1),(2,0)][j]
        return [[(-1)**((z&b).bit_count())*eye[a^x][b] for b in indices] for a in indices]
    def step(g,x):
        return mm(mm(g,x),transpose(g))
    def split(x,scalar):
        u = sum(x[k][k] for k in indices)/d
        return [[u*eye[i][j] if scalar else x[i][j]-u*eye[i][j]
                 for j in indices] for i in indices]
    count = 0
    for k, empty in product(range(5),(False,True)):
        gates = [reflection(h) for h in range(k+1)]
        if empty:
            gates[-1] = eye
        rho = [[Q(i==j==0) for i in indices] for j in indices]
        terms = {0:rho}
        full = rho
        for j,g in enumerate(gates):
            full = step(g,full)
            new = {}
            for mask,w in terms.items():
                y = step(g,w)
                for bit in range(2):
                    u = split(y,bit)
                    new[mask | (bit<<j)] = mm(pauli(j),u) if j<k else u
            terms = new
            if j<k:
                full = mm(pauli(j),full)
        for x in indices:
            equal(sum(t[x][x] for t in terms.values()), full[x][x], 'all projections')
        for j in range(k+1):
            # Form the overlap directly from separate prefix states, then
            # a suffix product on the maximally mixed input, without R.
            left = right = eye
            for h in range(j):
                left = mm(gates[h],left)
                right = mm(pauli(h),mm(gates[h],right))
            inner = sum(left[i][0]*right[i][0] for i in indices)
            ratio = eye
            for h in range(j,k):
                ratio = step(gates[h+1],mm(pauli(h),ratio))
            for x in indices:
                retained = [t for mask,t in terms.items() if mask>>j & 1]
                if fault == 'drop-empty-cut' and j==k and empty and k>0:
                    retained = []
                equal(d*sum(t[x][x] for t in retained), inner*ratio[x][x],
                      f'idle strip k={k} j={j} empty={empty}')
            count += 1
        # Empty-final-strip cross terms between scalar and traceless vanish.
        if empty:
            for mask in range(1<<k):
                a,b = terms[mask],terms[mask | (1<<k)]
                equal(sum(a[x][x]*b[x][x] for x in indices), 0, 'terminal orthogonality')
    print(f"{count} exact rational per-cut identities, reconstruction and empty-strip orthogonality OK")


def quartets(fault):
    # One error per path, eight candidate strips. Distinct scalar test
    # factors for original and replaced clean strips make missing monomials
    # detectable. Sum the difference product before regrouping.
    size = 8
    expected = 0
    for q in product(range(size), repeat=4):
        clean = set(range(size))-set(q)
        weights = math.prod(j+1 for j in q)
        ordinary = math.prod((i+2)**4 for i in clean)
        difference = math.prod((i+2)**4-(i+1)**4 for i in clean)
        dirty = math.prod((i+2)**(4-q.count(i)) for i in set(q))
        expected += weights * (ordinary-difference) * dirty
    total = 0
    for mask in range(1,1<<size):
        factors = [i+1 if (mask>>i)&1 else i+2 for i in range(size)]
        path_sum = 0
        for j in range(size):
            if (mask>>j)&1:
                continue
            if fault == 'restrict-unselected' and mask.bit_count()+1 != size:
                continue
            path_sum += (j+1)*math.prod(factors[:j]+factors[j+1:])
        total += (-1)**(mask.bit_count()+1)*path_sum**4
    equal(total, expected, 'clean-strip regrouping')
    print("4096 labelled quartets regrouped over 255 nonempty replacement sets OK")


CHECKS = (local, haar, cones, periodic, mixture, cuts, quartets)
FAULTS = {
    'twist-sign': local, 'score': local, 'independent-columns': haar,
    'no-killing': cones, 'no-time-zero': cones, 'no-final-noise': periodic,
    'uniform-shots': mixture,
    'drop-empty-cut': cuts, 'restrict-unselected': quartets,
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pinned-dir', type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--mutate', choices=FAULTS)
    group.add_argument('--controls', action='store_true')
    args = parser.parse_args()
    if args.pinned_dir:
        check_files(args.pinned_dir)
    if args.mutate:
        FAULTS[args.mutate](args.mutate)
        print("unexpected surviving fault", args.mutate)
        return 0
    for check in CHECKS:
        check(None)
    print('PASS independent finite checks')
    if args.controls:
        for name,check in FAULTS.items():
            try:
                check(name)
            except Mismatch as exc:
                print(f"EXPECTED FAIL {name}   {exc}")
            else:
                raise Mismatch('undetected mutation '+name)
        print(f"PASS rejected {len(FAULTS)}/{len(FAULTS)} mutations")
    return 0


if __name__ == '__main__':
    try:
        sys.exit(main())
    except (Mismatch, OSError) as exc:
        print('FAIL', exc, file=sys.stderr)
        sys.exit(1)

