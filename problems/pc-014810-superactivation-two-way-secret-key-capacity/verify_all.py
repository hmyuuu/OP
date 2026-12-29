#!/usr/bin/env python3
"""Offline PC-14810 checks. Uses only integer and rational arithmetic."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product, permutations
from math import gcd, isqrt
import sys


class Invalid(Exception):
    pass


def require(test, message):
    if not test:
        raise Invalid(message)


def negative(label, callback):
    try:
        callback()
    except Invalid as failure:
        print("REJECT", label, "-", failure)
    else:
        raise RuntimeError("negative control passed: " + label)


def psd_rank(mat):
    """Integer Schur complements, scaled by positive factors only."""
    a = [list(r) for r in mat]
    require(list(zip(*a)) == [tuple(r) for r in a], "not symmetric")
    rank = 0
    for k, row in enumerate(a):
        pivot = row[k]
        require(pivot >= 0, "negative pivot")
        if not pivot:
            require(not any(row[k:]), "nonzero row at null pivot")
            continue
        rank += 1
        for i in range(k+1, len(a)):
            r = a[i]
            r[k+1:] = [pivot*x-r[k]*y for x,y in zip(r[k+1:],row[k+1:])]
        scale = gcd(*(x for r in a[k+1:] for x in r[k+1:]))
        if scale > 1:
            for i in range(k+1, len(a)):
                a[i][k+1:] = [x//scale for x in a[i][k+1:]]
    return rank


# Coefficients only, from Das, Baeuml and Horodecki, (S75)-(S76).
M = (88,77,16,24,24,16,380,40,-288,128,-525,760,
     -288,-525,884,-876,612,-756,128,760,-876,2060,-756,-172)


def werner_certificate(m=M):
    # Generate all nonzero deltas from the free indices, not a sample of blocks.
    d = range(8)
    basis = list(product(d,repeat=4))
    j, q, gt = (defaultdict(int) for _ in range(3))
    for r in basis:
        i,y,k,l = r
        for a,e,u in [(i,k,5),(k,i,-3)]:
            j[r,(a,y,e,l)] += 40*u*18
            if y == l:
                for b in d:
                    j[r,(a,b,e,b)] += 40*u*37
    for pi,v in zip(permutations(range(4)),m):
        inv = tuple(pi.index(i) for i in range(4))
        for x in basis:
            i,b,k,l = x
            a,y,e,f = (x[t] for t in inv)
            q[(i,y,k,l),(a,b,e,f)] += v
            gt[(a,b,k,l),(i,y,e,f)] += v

    def on_bell(T):
        out = defaultdict(int)
        for (r,(a,b,e,f)),v in T.items():
            if a == b:
                out[r,e,f] += v
        return {h:v for h,v in out.items() if v}
    bell = on_bell(j)
    require(bell == on_bell(q), "Choi matching failed")
    for k,l,e,f in basis:
        val = sum(bell.get(((i,i,k,l),e,f),0) for i in d)
        want = 40*37*(23*((k,l)==(e,f))-3*((k,l)==(f,e)))
        require(val == want, "Werner output mismatch")
    require(8*5>3 and 5>3 and 18>0 and 37>0, "local CP")
    ranks = []
    for sign in (1,-1,0):
        mat = defaultdict(int)
        if sign:
            mat.update(j)
            for h,v in q.items():
                mat[h] += sign*v
        else:
            mat.update(gt)
        blocks = defaultdict(list)
        weight = {}
        for r in basis:
            w = tuple(2*(r[int(bool(sign))]==i)-r.count(i) for i in d)
            weight[r] = w
            blocks[w].append(r)
        require(all(weight[r]==weight[c] for (r,c),v in mat.items() if v),
                "coupling between blocks")
        ranks.append(sum(psd_rank([[mat.get((r,c),0) for c in B] for r in B])
                         for B in blocks.values()))
    require(ranks == [4096,4032,4096], "certificate ranks")
    print("PASS  Werner certificate, all blocks, ranks", *ranks)


def w(n,a,b,active):
    # Independent explicit matrix-unit transitions for the normalized
    # traceless observable sqrt(n/2)(|0><1|+|1><0|), or for the identity.
    # Sparse maps without the scalar sqrt(n/2).
    def move(i):
        return (1-i if i<2 else None) if active else i
    total = 0
    for i,j in product(range(n),repeat=2):
        k = move(i)
        if k is None:
            continue
        for x,y,v in [(k,j,1),(j,k,b)]:
            z = move(x)
            if z is not None:
                total += v*(((z,y)==(i,j))+a*((y,z)==(i,j)))
    result = Q(total,4)*(Q(n,2) if active else 1)
    req = Q(n*n+(a+b)*n+(not active)*a*b*n*n,4)
    require(result == req,"projector trace formula")
    return result


def harmonic(l,m):
    # 2lm/(l+m) is an exact lower bound on the square-root kernel.
    return 2*l*m/(l+m) if l+m else Q(0)


def modes(d):
    r = 3*d-2
    norm = 2*(d+1)*r
    lam = {(1,1):Q(2),(1,-1):2-Q(4,d),(-1,1):Q(0),(-1,-1):4+Q(4,d)}
    for i,j in [(0,0),(0,1),(1,0),(1,1)]:
        c = total = Q(0)
        bound = {1:Q(0),-1:Q(0)}
        retained = opposite = Q(0)
        for (a,b),(s,t) in product(lam,repeat=2):
            wt = w(d,a,s,i)*w(2,b,t,j)/norm
            l,m = lam[a,b],lam[s,t]
            total += l*wt
            c += a*b*s*t*l*wt
            bound[a*b*s*t] += wt*harmonic(l,m)
            if (a,b,s,t)==(1,1,1,1) or (
                    i and j and a==b and s==t and a!=s):
                retained += min(l,m)*wt
            if not i and j and a*b*s*t==-1 and wt and l*m:
                require(a==s==1 and t==-b, "unexpected transition")
                opposite += wt
        require(total==1,"normalization")
        want = [Q(1),-Q(d-2,r),Q(d-2,(d+1)*r),Q(d+2,(d+1)*r)][2*i+j]
        require(c==want,"correlation formula")
        if i:
            promised = (Q(2*d*d+2*d,norm) if j else Q(3*d*(d+2),2*norm))
            require(bound[1]>=retained==promised>=2*c, "positive sign mode")
        elif j:
            # Verify the only active opposite sign transition and its coefficient.
            require(opposite==Q(d,2*r) and
                    bound[-1] == opposite*harmonic(Q(2),2-Q(4,d)),
                    "opposite sign mode")
        else:
            require(bound[1]==1 and bound[-1]==0,"identity mode")


def tensor_checks():
    # Normalization and c, multiplied by d*Z_d, have degree <=3.
    # The retained and opposite weights times Z_d have degree <=2.
    # More distinct points than the polynomial degrees, plus analytic
    # sign checks on d-3. No inference of an inequality from sampling.
    for d in range(3,13):
        modes(d)
        for t in [Q(0),Q(3,23),Q(1,2)]:
            weights = {(a,b):w(d,a,b,1) for a,b in product((1,-1),repeat=2)}
            corr = sum(a*b*(1-t*a)*v for (a,b),v in weights.items())/(d*(d-t))
            require(corr==-t/(d-t) and weights[1,-1]+weights[-1,1]==Q(d*d,2),
                    "Werner sector weights")
    # Coefficients in x=d-3 of the lower-bound gaps after clearing denominators.
    # shield: 3d(d+2)-8(d-2), joint: 2d^2+2d-4(d+2).
    for fun,coeff in [(lambda d:3*d*(d+2)-8*(d-2),(37,16,3)),
                      (lambda d:2*d*d+2*d-4*(d+2),(4,10,2))]:
        require(all(c>=0 for c in coeff) and all(
            fun(3+x)==sum(c*x**i for i,c in enumerate(coeff)) for x in range(3)),
            "polynomial gap")
    # Averaging the two sech^2 ratios, after denominators clear,
    # gives (1+t^2)-(1-t^2)^2 = t^2(3-t^2).
    for t in range(5):
        require((1+t)**2+(1-t)**2-2*(1-t*t)**2==2*t*t*(3-t*t),
                "kernel polynomial")
    # Rational enclosure, no rounded square roots.
    hi = Q(isqrt(3*10**8)+1,10**4)
    low = Q(1607,1400)
    require(hi**2>3 and 16/(7+4*hi)>low>1,"kappa_8")
    p=Q(49,250)
    require(4*low*p>(1-p)+(low-1)*(1-p)**2,"filter ceiling")
    require(3*Q(3,4)>=2 and Q(1,3)>Q(1,2)**2,"dimension bounds")
    print("PASS  mode identities, tensor kernel, eta_8 + Werner ceiling < 49/250")


def erasure(p):
    # Reconstruct the flagged 9 by 9 state and evaluate D-c on Z directions.
    # On this subspace H has no transitions between unequal supported
    # eigenvalues, so the kernel is rational, including for the mutation.
    ix = list(product(range(3),repeat=2))
    def entry(i,j):
        if i in ((0,0),(1,1)) and j in ((0,0),(1,1)):
            return p/2
        return (1-p)/4 if i==j and i.count(2)==1 else Q(0)
    require(sum(entry(i,i) for i in ix)==1,"flagged normalization")
    require(sum(entry(i,i) for i in ix if 2 not in i)==p,"flagged success")
    z=(1,-1,0)
    def gap(x,y):
        h={i:x*z[i[0]]+y*z[i[1]] for i in ix}
        term=Q(0)
        for i in ix:
            for j in ix:
                if entry(i,j):
                    eigen=(1-p)/4 if 2 in i else p
                    term+=h[i]*h[j]*entry(i,j)**2/(4*eigen)
        return term-sum(x*y*z[i]*z[j]*entry((i,j),(i,j)) for i,j in ix)
    n,t = p.numerator,p.denominator
    require(0<n<t,"invalid probability")
    a,b = gap(1,0),gap(0,1)
    c=(gap(1,1)-a-b)/2
    matrix=[[8*t*a,8*t*c],[8*t*c,8*t*b]]
    require(matrix==[[t-n,-4*n],[-4*n,t-n]],"Pauli form")
    return psd_rank([[int(v) for v in row] for row in matrix])


def bell_source(beta=Q(5,2)):
    d = 8
    z = 2*(d+1)*(3*d-2)
    def raw(i,j,k,l,x,y,s,t):
        # Shield indices ij,kl and key indices xy,st
        ident = int((i,j)==(k,l))
        swap = int((i,j)==(l,k))
        return ((ident+swap)*int((x,y)==(s,t))
                +(2*ident-beta*swap)*Q((x==y and s==t),2))
    # Full entries in the unrotated basis. Test positivity by independent
    # projector expansions with nonnegative coefficients.
    a = defaultdict(int)
    b = defaultdict(int)
    out = defaultdict(int)
    for i,j,k,l in product(range(d),repeat=4):
        ident = int((i,j)==(k,l))
        swap = int((i,j)==(l,k))
        w0 = 23*ident-3*swap
        phi = Q(i==j and k==l,d)
        if j==l:
            a[i,k] += w0
        for x,y,s,t in product(range(2),repeat=4):
            u = int((x,y)==(s,t))
            f = int((x,y)==(t,s))
            h = Q(x==y and s==t,2)
            v = raw(i,j,k,l,x,y,s,t)
            spec = Q(ident+swap,2)*(2*(u-h)+(2-Q(4,d))*h)
            spec += Q(ident-swap,2)*(4+Q(4,d))*h
            require(v==spec,"eta spectral expansion")
            pt = raw(i,l,k,j,x,t,s,y)
            require(pt==(ident-phi)*(u+f)+(d+1)*phi*(u-f),"eta PPT")
            if j==l and y==t:
                b[i,x,k,s] += v
            out[x,y,s,t] += w0*v/(1448*z*d*d)
    require(2-Q(4,d)>=0 and 23-3>0 and 23-3*d<0,"spectrum signs")
    for i,k in product(range(d),repeat=2):
        require(a[i,k]==Q(1448,d)*(i==k),"Werner marginal")
        for x,s in product(range(2),repeat=2):
            require(b[i,x,k,s]==Q(z,2*d)*((i,x)==(k,s)),"eta marginal")
    for (x,y,s,t),v in out.items():
        require(v == (40*((x,y)==(s,t))+81*Q(x==y and s==t,2))/1019392,
                "Bell contraction")
    # The real tensor Pauli label permutations and signs are Hilbert-Schmidt
    # orthogonal and their simultaneous action preserves I and swap.
    for x,z1,y,z2 in product(range(d),repeat=4):
        inner = sum((-1)**(((z1^z2)&k).bit_count())*((k^x)==(k^y)) for k in range(d))
        require(inner == d*((x,z1)==(y,z2)),"Bell basis")
    p = sum(out[x,y,x,y] for x,y in product(range(2),repeat=2))*d*d
    require(p==Q(241,15928),"match probability")
    print("PASS  Choi marginals, spectra, PPT, matched Bell probability",p)
    return p


def check_cnot():
    # Directly simulate both bilateral CNOTs on all 16 pairs of Bell labels.
    # Each amplitude here is in units of 1/2.
    for x,z,u,v in product(range(2),repeat=4):
        after = defaultdict(int)
        for i,j in product(range(2),repeat=2):
            after[i,i^x,j^i,(j^u)^(i^x)] += (-1)**(z*i+v*j)
        for i,b,j,c in product(range(2),repeat=4):
            val = (-1)**((z^v)*i+v*j) if (b,c)==(i^x,j^u^x) else 0
            require(val==after[i,b,j,c],"CNOT Bell amplitudes")


def recurrence(p):
    check_cnot()
    # No truncation of the recurrence weights. Round only the overall yield DOWN.
    scale = 10**28
    keep = p.numerator*scale//p.denominator
    a,b,c,d = 121,40,40,40
    for i in range(1,17):
        weights = (a*a+b*b,2*a*b,c*c+d*d,2*c*d)
        total = sum(weights)
        require(total==(a+b)**2+(c+d)**2, "acceptance probability")
        keep = keep*total//(2*(a+b+c+d)**2)
        a=weights[0]
        b,c,d=sorted(weights[1:])
        require(a>d>=c>=b>0, "Bell ordering")
        if i in (12,13):
            # QFI/4 for H=Z_A+Z_B, local variance sum = 2.
            require((2*(a-b)**2>(a+b)*total)==(i==13),"Fisher crossing")
    # Enclose each probability and certify -log_2 p_i <= k_i/256 by powers.
    tails = (27,1803,1611,1123)
    grid = 10**10
    num = 0
    for l,k in zip((a,b,c,d),tails):
        low = l*grid//total
        require((low**256 << k)>grid**256, "log bound")
        num += (low+1)*k
    upper = Q(num,256*grid)
    yield_low = Q(keep,scale)
    require(upper < Q(443,1000) and yield_low > Q(29,10**12), "yield or entropy")
    require(yield_low*(1-upper)>Q(16,10**12), "joint rate")
    print("PASS  QFI witness after round 13, Bell entropy <",upper)
    print("PASS  retained fraction >=",yield_low,"and rate > 16/10^12")


def main():
    werner_certificate()
    tensor_checks()
    require(erasure(Q(1,5))==1,"erasure boundary")
    print("PASS  flagged erasure boundary 1/5")
    recurrence(bell_source())
    negative("matching coefficient +1",lambda:werner_certificate((M[0]+1,)+M[1:]))
    negative("indefinite block",lambda:psd_rank([[2,3],[3,2]]))
    negative("activator swap coefficient",lambda:bell_source(Q(249,100)))
    negative("erasure p=201/1000",lambda:erasure(Q(201,1000)))
    negative("unearned yield",lambda:recurrence(Q(241,15928*2)))
    print("ALL CHECKS PASSED (5 negative controls rejected)")


if __name__ == "__main__":
    if sys.version_info < (3,10):
        raise SystemExit("Python 3.10+ required")
    main()

