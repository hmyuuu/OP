#!/usr/bin/env python3
"""Exact replay for PC-014811, using only the Python standard library.

No external inputs, network, numerical optimization, or floating-point arithmetic.
Index order in the activator is shield pair then key pair.
"""
from fractions import Fraction as Q
from collections import defaultdict
from itertools import permutations, product
from math import comb, gcd
import sys


def require(condition, message):
    if not condition:
        raise ValueError(message)


def reject(label, check, expected):
    try:
        check()
    except ValueError as err:
        require(str(err) == expected, "unexpected cause for " + label)
        print("  REJECTED", label, "-", err)
        return
    raise ValueError("accepted a negative control: " + label)


# Sparse rational/integer matrices represented by {(row,col): entry}.
def clean(a):
    return {ij: v for ij, v in a.items() if v}


def add(*args):
    z = defaultdict(int)
    for k, a in args:
        for ij, v in a.items():
            z[ij] += k * v
    return clean(z)


def mul(a, b):
    rows = defaultdict(list)
    for (i, j), v in b.items():
        rows[i].append((j, v))
    out = defaultdict(int)
    for (i, j), v in a.items():
        for k, w in rows[j]:
            out[i, k] += v*w
    return clean(out)


def tr(a):
    return sum(v for (i, j), v in a.items() if i == j)


def check_psd(a, dim):
    """All blocks by graph search. Integer congruence with GCD rescaling."""
    nbr = [set() for _ in range(dim)]
    for (i, j), v in a.items():
        require(0 <= i < dim and 0 <= j < dim and a.get((j, i), 0) == v,
                "matrix symmetry or index")
        nbr[i].add(j)
    visited, rank = set(), 0
    for b in range(dim):
        if b in visited:
            continue
        queue = [b]
        visited.add(b)
        for i in queue:
            for j in sorted(nbr[i] - visited):
                queue.append(j)
                visited.add(j)
        m = [[a.get((i, j), 0) for j in queue] for i in queue]
        while m:
            p, *v = m[0]
            require(p >= 0 and (p or not any(v)), "PSD pivot")
            if p:
                rank += 1
                m = [[p*x - v[i]*v[j] for j, x in enumerate(row[1:])]
                     for i, row in enumerate(m[1:])]
                g = gcd(*(gcd(*row) for row in m)) if m else 0
                if g > 1:
                    m = [[x//g for x in row] for row in m]
            else:
                m = [row[1:] for row in m[1:]]
    return rank


def state(den=396):
    # Build directly on basis vectors. All entries are multiplied by 4*396.
    labels = list(product(range(8), range(8), range(2), range(2)))
    ix = {a: i for i, a in enumerate(labels)}
    ident, raw, pt_exp = {}, defaultdict(int), defaultdict(int)
    P = [defaultdict(Q) for _ in range(4)]
    for j, (a, b, r, s) in enumerate(labels):
        ident[j, j] = 1
        raw[j, j] += 4
        raw[ix[b, a, r, s], j] += 4
        if r == s:
            for t in range(2):
                raw[ix[a, b, t, t], j] += 4
                raw[ix[b, a, t, t], j] -= 5
        # 4[(I-Phi8)(I+F2) + 9 Phi8(I-F2)].
        pt_exp[j, j] += 4
        pt_exp[ix[a, b, s, r], j] += 4
        if a == b:
            for c in range(8):
                pt_exp[ix[c, c, r, s], j] += 4
                pt_exp[ix[c, c, s, r], j] -= 5
        for k in range(4):
            sign = 1 if k < 2 else -1
            for x, y, f in [(a, b, 1), (b, a, sign)]:
                if k % 2:
                    P[k][ix[x, y, r, s], j] += Q(f, 2)
                if r == s:
                    for t in range(2):
                        P[k][ix[x, y, t, t], j] += Q(f*(-1)**k, 4)
    raw = clean(raw)
    require(tr(raw) == 4*den, "state trace")
    pt = {}
    for (i, j), v in raw.items():
        a, b, r, s = labels[i]
        c, d, u, w = labels[j]
        pt[ix[a, d, r, w], ix[c, b, u, s]] = v
    require(pt == clean(pt_exp), "partial transpose identity")
    require((check_psd(raw, 256), check_psd(pt, 256)) == (172, 190),
            "state or PPT rank")
    P = list(map(clean, P))
    for i, j in product(range(4), repeat=2):
        require(mul(P[i], P[j]) == (P[i] if i == j else {}), "sectors")
    require(add(*[(1, p) for p in P]) == ident, "resolution")
    require(list(map(tr, P)) == [36, 108, 28, 84], "sector sizes")
    require(raw == add(*zip((6, 8, 18, 0), P)), "spectrum")
    p = tuple(tr(mul(raw, z)) / Q(4*den) for z in P)
    require(p == tuple(Q(i, 22) for i in [3, 12, 7, 0]), "sector weights")

    def law(x, y):
        z = {ix[a, b, r, s]: u*v for (a, r), u in x.items()
             for (b, s), v in y.items()}
        norm = sum(v*v for v in z.values())
        return tuple(sum(v*z.get(i, 0)*z.get(j, 0) for (i,j), v in E.items())
                     / Q(norm) for E in P)

    A = law({(0,0):1}, {(0,0):1})
    B = law({(0,0):1, (1,1):1}, {(1,0):1, (0,1):-1})
    require(A == (Q(1,2), Q(1,2), 0, 0) and B == (0, Q(3,4), Q(1,4), 0),
            "product seeds")
    t = Q(3,17)
    s = [t*a+(1-t)*b for a,b in zip(A,B)]
    require([pi/si for pi,si in zip(p,s) if si] == [Q(17,11),Q(17,22),Q(17,11)],
            "heralded ratios")
    # One-bit upper dual and matching relaxed test.
    v = (Q(2,3), Q(1,3), 1, 0)
    require(all(sum(a*x for a,x in zip(seed,v)) == Q(1,2) for seed in [A,B]),
            "one-bit constraints")
    require(sum(a*x for a,x in zip(p,v)) == Q(13,22), "one-bit power")
    require(all(pi - Q(3,11)*a - Q(6,11)*b == r
                for pi,a,b,r in zip(p,A,B,[0,0,Q(2,11),0])), "one-bit dual")
    # Independently assemble the moment from R and the reflected Bell test.
    # Both sides are affine in z and k*z, so endpoint checks suffice.
    for k in (Q(3), Q(453,347)):
        z = 1/k
        direct = defaultdict(Q)
        for j,(a,b,r,s) in enumerate(labels):
            direct[j,j] = 1
            # 2*Phi-I interchanges 00,11 and negates 01,10.
            rr,ss,sgn = (1-r,1-s,1) if r == s else (r,s,-1)
            direct[ix[a,b,rr,ss],j] += sgn*z*(1+k)/2
            direct[ix[b,a,rr,ss],j] += sgn*z*(1-k)/2
        diag = (1+z,1-z,1+k*z,1-k*z)
        require(clean(direct) == add(*zip(diag,P)), "moment expansion")
        require(all(sum(a*x for a,x in zip(seed,diag)) <= 1 for seed in (A,B)),
                "seed moment")
        if k == 3:
            require(tuple(d/2 for d in diag) == v, "relaxed test")
    print("256 x 256 state and Bob transpose PSD, ranks 172 and 190")
    print("sector probabilities (3,12,7,0)/22, product seeds and ratios OK")
    print("one-bit comparison 13/22, heralded condition number 2")


def two_copy(cross=1):
    # Vectorize Z with row (a,b), column (c,d). Compare the actual Bob
    # transpose of (2I-F)^tensor2 to four times the quadratic form of (6).
    direct = defaultdict(int)
    gram = defaultdict(int)
    index = {t:i for i,t in enumerate(product(range(8),repeat=4))}
    traces = defaultdict(list)
    for (a,b,c,d), j in index.items():
        for r,s,u,v,m in [(a,b,c,d,4),(c,b,a,d,-2),
                          (a,d,c,b,-2),(c,d,a,b,1)]:
            direct[index[r,s,c,d],index[a,b,u,v]] += m
        gram[j,j] = 4
        if a == c:
            traces[1,b,d].append(j)
        if b == d:
            traces[2,a,c].append(j)
        if a == c and b == d:
            traces[0,0,0].append(j)
    for label, entries in traces.items():
        for i,j in product(entries, repeat=2):
            gram[i,j] += -2 if label[0] else cross
    require(clean(direct) == clean(gram), "rank-two form")
    print("two-copy Werner transpose equals partial-trace form on all 4096 coordinates")


# Finite upper bounds for a completed bit. Every type is included.
WEIGHTS = {
    48: {0:464, 6:3520, 7:185439, 11:455522, 12:74123, 15:159987,
         16:64342, 20:12698, 21:345},
    55: {0:222, 6:9967, 7:27791, 10:27638, 11:215033, 15:233741,
         19:32648, 20:15907, 24:71, 25:840},
}


def dual(n, weights, target):
    require(all(w >= 0 and 0 <= l <= n for l,w in weights.items()), "dual sign")
    scale = 10**7
    # q_l uses l factors of A and n-l factors of B. Denominator 4^n.
    D = 4**n
    N = 22**n
    totals = {l:0 for l in weights}
    mass = excess = 0
    for i in range(n+1):
        for k in range(n-i+1):
            p = comb(n,i)*comb(n-i,k)*3**i*7**k*12**(n-i-k)
            mass += p
            cover = 0
            for l,w in weights.items():
                if i <= l and k <= n-l:
                    q = comb(l,i)*comb(n-l,k)*2**l*3**(n-l-k)
                    totals[l] += q
                    cover += w*q
            excess += max(0, p*D*scale - cover*N)
    require(mass == N and all(s == D for s in totals.values()), "type masses")
    u = Q(sum(weights.values()),2*scale)+Q(excess, D*scale*N)
    require(u < target, "dual upper bound")
    print("n=%d bit test power < %s (outward cap %s)" %
          (n,target,Q(1+(10**10*u).__floor__(),10**10)))
    return u


def ln_bounds(x):
    # ln x = 2*atanh((x-1)/(x+1)), with a geometric tail bound.
    require(x > 0, "log domain")
    y = (x-1)/(x+1)
    r = abs(y)
    m = 26
    s = 2*sum(y**(2*j+1)/(2*j+1) for j in range(m))
    t = 2*r**(2*m+1)/((2*m+1)*(1-r*r))
    return s-t, s+t


def rate(k, low, high, digits):
    def poly(x):
        return 7*k - 9 - (15+9*k)*x - 22*k*x*x
    # Cross-multiplication check as a degree <= 2 polynomial identity.
    for x in [Q(0), Q(1,10), Q(1,5)]:
        require(poly(x) == 3*(1-x)*(1+k*x) - 12*(1+x)*(1+k*x)
                + 7*k*(1-x*x), "stationarity polynomial")
    l, h = Q(0), 1/k
    require(1 < k <= 3 and poly(l)>0>poly(h), "root bracket")
    for _ in range(80):
        mid = (l+h)/2
        if poly(mid) > 0:
            l = mid
        else:
            h = mid
    require(0 < l < h < 1/k and poly(l)>0>poly(h), "interior maximum")
    if k == 3:
        require((22*l+7)**2 < 137 < (22*h+7)**2, "quadratic root")
        # Exact equality in the quadratic field Q[sqrt(137)].
        # Verify that the likelihood ratios times q reproduce p.
        # 11 u^2 + 7 u = 2 and x = 3/(11(1+u)).
        # After clearing denominators these are degree <= 2 identities.
        for u in (Q(0),Q(1),Q(2)):
            a = Q(3,11)/(1+u)
            f = 11*u*u+7*u-2
            require(22*(1+u)*a/2 == 3 and
                    2*(1+u)*(22*(1-u)*(3-a)/4-12) == -3*f and
                    2*(1+u)*(22*(1+3*u)*(1-a)/4-7) == 3*f, "optimizer")
    else:
        require(Q(51429007,10**10)<l<h<Q(51429008,10**10), "small root")
    def numerator(a,b,side):
        return (3*ln_bounds(1+a)[side]+12*ln_bounds(1-b)[side]+
                7*ln_bounds(1+k*a)[side])
    den_l, den_h = ln_bounds(Q(2))
    val_l = numerator(l,h,0)/(22*den_h)
    val_h = numerator(h,l,1)/(22*den_l)
    require(den_l > 0 and Q(low,10**digits) < val_l < val_h < Q(high,10**digits),
            "log enclosure")
    print("k=%s: %s < L(k) < %s" % (k, Q(low,10**digits), Q(high,10**digits)))


# Numerical data from Gao, Zenodo 24663540, certificates/cert-8.json.
# Lexicographic permutations acting on (input A,input B,output A,output B).
COEFF = (30744,-1827,-1512,0,0,584,54547920,7192584,-40563432,17089443,
         -74628288,108149328,-40563432,-74628288,134943480,-115620624,
         80325128,-115354512,17089443,108149328,-115620624,295319304,
         -115354512,-21094920)
DEN = 504000000


def auxiliary(coeff=COEFF, wrong_pt=False):
    b,e = Q(121,200), Q(26129,12600)
    t = b*e/(8+e-b)
    require(t == Q(53,400) and (1+t)/(1-t) == Q(453,347), "Werner ratio")
    require(0 < b < 1 and e > 0 and 8*t > 1, "local CP and NPT")
    basis = list(product(range(8),repeat=4))
    def idx(x):
        i,j,k,l = x
        return ((i*8+j)*8+k)*8+l
    # J directly from local Choi matrices I-bF and I+e|Omega><Omega|.
    u,v,w = (DEN*x for x in (-b,e,-b*e))
    require(all(x.denominator == 1 for x in (u,v,w)), "integer scale")
    J = defaultdict(int)
    for j,(a,c,r,s) in enumerate(basis):
        J[j,j] += DEN
        J[idx((r,c,a,s)),j] += int(u)
        if c == s:
            for z in range(8):
                J[idx((a,z,r,z)),j] += int(v)
                J[idx((r,z,a,z)),j] += int(w)
    # Build K from permutation matrices and transpose input B.
    K = defaultdict(int)
    require(len(coeff)==24, "coefficient count")
    for p,m in zip(permutations(range(4)),coeff):
        if m:
            for col in basis:
                i,j,k,l = (col[h] for h in p)
                a,c,r,s = col
                K[idx((i,c,k,l)),idx((a,j,r,s))] += m
    K = clean(K)
    J = clean(J)
    def compress(Z):
        z = defaultdict(int)
        for (i,j),m in Z.items():
            a,c,r,s = basis[i]
            h,g,t,f = basis[j]
            if a == c and h == g:
                z[8*r+s,8*t+f] += m
        return clean(z)
    R = defaultdict(int)
    for a,c in product(range(8),repeat=2):
        R[8*a+c,8*a+c] += DEN*(8+e-b)
        R[8*a+c,8*c+a] -= DEN*b*e
    require(compress(J) == R, "Choi output")
    require(compress(K) == R, "certificate matching")
    PT = {}
    for (i,j),m in K.items():
        if wrong_pt:
            PT[i,j] = m
        else:
            PT[(j//64)*64+i%64,(i//64)*64+j%64] = m
    ranks = (check_psd(PT,4096), check_psd(add((1,J),(1,K)),4096),
             check_psd(add((1,J),(-1,K)),4096))
    require(ranks == (4096,4096,4032), "auxiliary ranks")
    print("4096 x 4096 auxiliary Choi checks, ranks PT(K), J+K, J-K =", ranks)
    print("matched t = 53/400, antisymmetric/symmetric ratio 453/347")


def main():
    print("PC-014811  |  exact arithmetic")
    state()
    two_copy()
    cap48 = Q(984779,10**6)
    cap55 = Q(989843,10**6)
    dual(48,WEIGHTS[48],cap48)
    dual(55,WEIGHTS[55],cap55)
    require(cap48 < 1-Q(3,200) and cap55 < 1-Q(1,100), "one percent claims")
    rate(Q(3),76304522426,76304522427,12)
    rate(Q(453,347),23316710692,23316710693,15)
    auxiliary()
    print("Negative controls")
    reject("wrong normalization",lambda: state(395),"state trace")
    reject("omitted total trace term",lambda: two_copy(0),"rank-two form")
    reject("empty cover",lambda: dual(48,{},cap48),"dual upper bound")
    reject("false rate ceiling",lambda: rate(Q(3),0,76,3),"log enclosure")
    reject("changed identity coefficient",
           lambda: auxiliary((COEFF[0]+1,)+COEFF[1:]),"certificate matching")
    reject("omitted input transpose",lambda: auxiliary(wrong_pt=True),"PSD pivot")
    print("PASS: exact finite checks and all six negative controls")


if __name__ == "__main__":
    if len(sys.argv) > 1:
        raise SystemExit("usage: python3 verify_all.py")
    main()
