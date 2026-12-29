#!/usr/bin/env python3
"""Finite certificates for PC-14816. Python 3 standard library, no external inputs.

Use explicit checks even under python -O. All real enclosures are rational.
The asymptotic arguments and quoted operational theorems are in proof.md.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import comb
import sys


def check(predicate, reason):
    if not predicate:
        raise ValueError(reason)


controls = []


def reject(reason, function, *args):
    try:
        function(*args)
    except ValueError as exc:
        check(str(exc) == reason, "unexpected rejection: " + str(exc))
        controls.append(reason)
        print("  rejected:", reason)
        return
    raise ValueError("accepted corrupted certificate: " + reason)


# Interval operations [a,b], with rational endpoints. ln(y) is computed by
# summing 2 atanh((y-1)/(y+1)), bounding the positive tail geometrically.
def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def scale(c, x):
    a, b = F(c) * x[0], F(c) * x[1]
    return min(a, b), max(a, b)


def point(c):
    return F(c), F(c)


@lru_cache(None)
def ln_unit(y):
    check(1 <= y <= 2, "range reduction")
    u = (y - 1) / (y + 1)
    p, total = u, F(0)
    for j in range(20):
        total += 2 * p / (2*j+1)
        p *= u*u
    return total, total + 2*p/(41*(1-u*u))


@lru_cache(None)
def log2(x):
    x = F(x)
    check(x > 0, "log domain")
    e = x.numerator.bit_length() - x.denominator.bit_length()
    y = x / F(2)**e
    if y < 1:
        y *= 2
        e -= 1
    a, b = ln_unit(y)
    c, d = ln_unit(F(2))
    return e+a/d, e+b/c


def entropy(x):
    check(0 <= x <= 1, "entropy domain")
    if x == 0 or x == 1:
        return point(0)
    return add(scale(-x, log2(x)), scale(x-1, log2(1-x)))


def box(x, places=10):
    s = 10**places
    low, high = x[0]*s//1, -((-x[1]*s)//1)

    def fmt(v):
        a, b = divmod(abs(v), s)
        return ("-" if v < 0 else "") + str(a) + "." + str(b).zfill(places)
    return "["+fmt(low)+", "+fmt(high)+"]"


# Sparse real matrices. No entries are silently dropped by thresholding.
def put(M, i, j, z):
    total = M.get((i, j), 0) + z
    if total:
        M[i, j] = total
    else:
        M.pop((i, j), None)


def plus(A, B, factor=1):
    M = A.copy()
    for (i, j), z in B.items():
        put(M, i, j, factor*z)
    return M


def times(A, z):
    return {key: z*a for key, a in A.items() if z*a}


def trans(A):
    return {(j, i): a for (i, j), a in A.items()}


def product(A, B):
    rows, C = {}, {}
    for (i, j), a in B.items():
        rows.setdefault(i, []).append((j, a))
    for (i, j), a in A.items():
        for k, b in rows.get(j, ()):
            put(C, i, k, a*b)
    return C


def eye(n):
    return {(i, i): F(1) for i in range(n)}


def trace(A):
    return sum(a for (i, j), a in A.items() if i == j)


def projector(A, rank, reason):
    check(A == trans(A) and product(A, A) == A and trace(A) == rank, reason)


def psd(A, n, reason):
    # Exact symmetric elimination on a private copy. A zero pivot requires
    # a zero row in the remaining Schur complement.
    check(A == trans(A), reason)
    M = [[F(A.get((i, j), 0)) for j in range(n)] for i in range(n)]
    for i in range(n):
        p = M[i][i]
        check(p >= 0, reason)
        if not p:
            check(not any(M[i][i:]), reason)
        else:
            for j in range(i+1, n):
                for k in range(i+1, n):
                    M[j][k] -= M[j][i]*M[i][k]/p


def outer(v):
    return {(i, j): F(a*b) for i, a in enumerate(v) for j, b in enumerate(v) if a*b}


def pt(A, b):
    return {((i//b)*b+j%b, (j//b)*b+i%b): z for (i, j), z in A.items()}


def marginal(A, b, keep_alice):
    M = {}
    for (i, j), z in A.items():
        a, x = divmod(i, b)
        c, y = divmod(j, b)
        if keep_alice and x == y:
            put(M, a, c, z)
        if not keep_alice and a == c:
            put(M, x, y, z)
    return M


def check_pairs():
    # Eq. (5) via two copies with reversed labels. The equal masses are
    # af and bc. Verify the scalar Cauchy/AM-GM bounds without radicals.
    count = 0
    for a in range(6):
        for b in range(6):
            for c in range(6):
                for f in range(6):
                    for z in range(6):
                        if z*z > a*f or a+b+c+f == 0:
                            continue
                        if a*f:
                            # The determinant test after projection of two
                            # copies onto opposite label strings.
                            r2, s2 = F(b*c,a*f), F(z*z,a*f)
                            check((z**4 > a*b*c*f) == (s2*s2 > r2),
                                  "reversed pair condition")
                        if z**4 <= a*b*c*f:
                            check(4*z*z <= (a+f)*(b+c), "pair sum")
                        if min(a,b,c,f) > 0:
                            # u^2 and v^2 equal two roots. Work with fourth powers.
                            u4, v4 = F(f*c, a*b), F(f*b, a*c)
                            check(u4*v4*a*a == f*f and u4*b*b == v4*c*c, "filter balance")
                        count += 1
    # Feasible 4x4 example for the sufficient inequality, good overlap 3/4.
    M = {(0,0):4, (1,1):1, (2,2):1, (3,3):4, (0,3):3, (3,0):3}
    psd(M, 4, "bad recurrence input")
    for l in range(1, 25):
        s, r = F(3,4), F(1,4)
        e = r**l/(1+r**l)
        key = add(scale(1-e, add(point(1), scale(-1, entropy((1+s**l)/2)))),
                  scale(-1, entropy(e)))
        if key[0] > 0:
            break
    check(key[0] > 0, "recurrence positivity")
    print("Pairs:", count, "mass/coherence tuples, recurrence l =", l, "rate", box(key))
    # A nonuniform diagonal with fourth-root pair inequalities saturated.
    # p_ii = a_i^4, p_ij = b_ij^4. The sum includes both orientations.
    for m in range(2, 12):
        a = [1+(i*i+3*i)%5 for i in range(m)]
        good = sum(x**4 for x in a)
        bad = off = 0
        for i in range(m):
            for j in range(m):
                if i != j:
                    u, v = (i+3*j)%4, (j+3*i)%4
                    bad += u**4
                    off += a[i]*a[j]*u*v
        check(off**2 <= (m-1)*good*bad, "ordered-pair contraction")
        for power in range(1, 7):
            D, S = m**power, (good+bad)**power
            P = good**power
            check((D-1)*P*(S-P) <= D*P*S and P**2 <= D*P*S, "power ceiling")
    # The largest constant in the Cauchy step cannot be reduced for flat masses.
    m = 5
    certify_cauchy(m, m-1)
    reject("weakened Cauchy coefficient", certify_cauchy, m, m-2)
    M[0,3] = M[3,0] = 5
    reject("bad recurrence input", psd, M, 4, "bad recurrence input")


def certify_cauchy(m, coefficient):
    good, bad = m, m*(m-1)
    check(bad**2 <= coefficient*good*bad, "weakened Cauchy coefficient")


def check_majorant(d, factor):
    # Uniform Schmidt vector, restricted to the diagonal subspace.
    P = times(outer([1]*d), F(1,d))
    S = times(eye(d), F(1,d))
    psd(plus(times(S, factor), P, -1), d, "undersized Schmidt majorant")


def bound(d, x, z):
    return add(scale(x, log2(1/z)), log2(1+z*d*x))


def check_bounds():
    for d in (2, 3, 4, 8, 11):
        check_majorant(d, d)
        # Compare n copies of a Bell state to its dephasing after adjoining
        # a k-dimensional Bell pair. Work on the correlated support.
        for n in range(1,4):
            k, c = 2, d
            M = k*d**n
            if M > 70:
                continue
            P = times(outer([1]*M),F(1,M))
            sep = times(eye(M), F(1,M))
            psd(plus(times(sep,k*c**n),P,-1),M,"finite comparison")
            q0, q = trace(product(P,sep)), trace(product(P,P))
            check(q0==F(1,M) and q==1 and q<=k*c**n*q0 and q0*q0*M<=1,
                  "finite overlap")
    reject("undersized Schmidt majorant", check_majorant, 4, F(399,100))
    # Noncommuting Jordan example. rho=|+><+|, sigma=diag(7/8,1/8).
    # Delta has eigenvalues +/-5/8. S=G here on a two-level local space.
    rho = times(outer([1,1]), F(1,2))
    sig = {(0,0):F(7,8), (1,1):F(1,8)}
    H = plus(rho, sig, -1)
    x = F(5,8)
    check(product(H,H) == times(eye(2), x*x), "Jordan square")
    check(product(rho,sig) != product(sig,rho), "noncommuting sample")
    G = times(plus(eye(2), H, 1/x), F(1,2))
    projector(G, 1, "Jordan projector")
    for z in (F(1,7), F(1,2), F(1)):
        dom = plus(sig, G, z*2*x)
        mix = plus(times(sig,1-z), rho, z)
        psd(plus(dom,mix,-1), 2, "skew order")
    # (11), (12) for an exactly normalised Choi pair and a singular probe.
    # J=I/4 and J'=J+diag(t,-t,-t,t).
    t = F(1,16)
    J = times(eye(4), F(1,4))
    diff = {(i,i): t*s for i,s in enumerate((1,-1,-1,1))}
    N = plus(J, diff)
    psd(N,4,"Choi positivity")
    check(marginal(N,2,True) == times(eye(2),F(1,2)), "Choi marginal")
    check(trace(product(diff,diff)) <= 2*(2*t)**2, "trace square")
    for weights in [(F(2),F(0)), (F(1,2),F(3,2)), (F(1),F(1))]:
        a, b = weights
        # diagonal filter with squared entries a,b
        W = (a,a,b,b)
        chi = sum((W[i]*diff[i,i])**2/(W[i]*J[i,i]) for i in range(4) if W[i])
        check(chi == (4*t)**2, "probe bound")
    # (12a) in a channel slice with nonuniform full-rank J, and a
    # perturbation not commuting with J. Here Tr_B D_0 = 0.
    J = {(0,0):F(1,16),(1,1):F(7,16),(2,2):F(1,4),(3,3):F(1,4)}
    Ji = {key:1/z for key,z in J.items()}
    D0 = {(0,3):F(1,32),(3,0):F(1,32)}
    psd(plus(J,D0),4,"perturbed channel")
    check(not marginal(D0,2,True) and marginal(J,2,True)==times(eye(2),F(1,2)),
          "normalized Choi slice")
    G = product(product(D0,Ji),D0)
    Y = marginal(G,2,True)
    check(Y=={(0,0):F(1,256),(1,1):F(1,64)}, "partial trace comparison")
    for a in [F(0), F(2,3), F(1), F(2)]:
        W = (a,a,2-a,2-a)
        chi = sum(W[i]*v*v/J[j,j] for (i,j),v in D0.items() if W[i]*W[j])
        full = a*Y[0,0]+(2-a)*Y[1,1]
        check(chi<=full<=2*Y[1,1]<=4*F(1,32)**2*16, "refined Choi estimate")
    # Derivative after positive denominators are cleared.
    trials = 0
    for d in (2,3,4,8,16,128):
        for x in [F(i,16) for i in range(17)] + [1-F(1,d), F(1,10000)]:
            z = F(1) if d*(1-x) <= 1 else 1/(d*(1-x))
            B = bound(d,x,z)
            formula = (add(scale(x, log2(d)),scale(x-1,log2(1-x)))
                       if d*(1-x) >= 1 else log2(1+d*x))
            check(max(B[0],formula[0]) <= min(B[1],formula[1]), "bound formula")
            check(B[1]-B[0] < F(1,10**16), "log precision")
            for j in range(1,10):
                w = F(j,9)
                slope = d*x/(1+w*d*x)-x/w
                check(slope*w*(1+w*d*x) == x*(d*(1-x)*w-1), "stationary identity")
                check(slope*(w-z) >= 0 and B[0] <= bound(d,x,w)[1], "minimum")
                trials += 1
            linear = scale(x,add(log2(d),(1/ln_unit(F(2))[1],1/ln_unit(F(2))[0])))
            check(B[0] <= linear[1], "linear envelope")
    print("Bounds: exact order and singular-probe checks,", trials, "optimizer comparisons")
    x = F(1,10000)
    print("  d=8 x=1/10000, 2B =",box(scale(2,bound(8,x,1/(8*(1-x))))))
    print("  lambda=1/16, (11)",box(scale(2,log2(1+32*x*x))),
          "(12)",box(scale(2,log2(1+256*x*x))),
          "(12a) a=2",box(scale(2,log2(1+64*x*x))))
    for d in (2,3,5):
        # flagged state on two orthogonal Bob sectors
        P = times(outer([1 if i//(2*d)==i%(2*d) else 0 for i in range(2*d*d)]), F(1,d))
        Z = {(d,d): F(1)}
        projector(P,1,"flag projector")
        check(not product(P,Z), "orthogonal flags")
        check(trace(times(P,x)) + trace(times(Z,x)) == 2*x, "flagged norm")
    for t in (F(1,16), F(1,8), F(1,4)):
        mix = plus(times(eye(2), F(1,2)), {(0,1):t,(1,0):t})
        psd(mix,2,"Bell mixture")
        gap = add(point(1),scale(-1,entropy(F(1,2)+t)))
        check(gap[0] >= 2*t*t/ln_unit(F(2))[0], "binary curvature")


def check_geometry():
    # A commuting two-qubit direction (even diagonal, zero partial trace)
    # and an orthogonal off-diagonal perturbation in the Choi slice.
    v = {(i,i): F(sign,2) for i,sign in enumerate((1,-1,-1,1))}
    b = {(0,3):F(1,2),(3,0):F(1,2),(1,2):F(1,2),(2,1):F(1,2)}
    o = times(eye(4), F(1,4))
    r = F(1,16)
    check(trace(product(v,b)) == 0 and trace(product(v,v)) == trace(product(b,b)) == 1,
          "orthogonal directions")
    check(not marginal(v,2,True) and not marginal(b,2,True), "slice directions")
    for i in range(2,14):
        s, h = F(i,32), F(1,32)
        w = times(b, r*h/(s+h))
        y = plus(plus(o,v,s),w)
        up, down = plus(o,v,s+h), plus(o,v,s-h)
        left, right = plus(o,w,(s+h)/h), plus(o,w,-(s-h)/h)
        for A in (y,up,down,left,right):
            psd(A,4,"physical ray")
        for A in (left,right):
            diff = plus(A,o,-1)
            check(trace(product(diff,diff)) <= r*r, "free radius")
        check(plus(times(up,s/(s+h)),left,h/(s+h)) == y, "upper mixture")
        check(plus(times(y,(s-h)/s),right,h/s) == down, "lower mixture")
        # Independent check of the local cone interpolation.
        centre = times(v,s)
        x0 = plus(plus(o,centre),b,r/8)
        e = times(b,r/4)
        t = F(1,10)
        x1 = plus(x0, plus(centre,e),t)
        z = plus(plus(x0,centre,-1),e,-1)
        check(plus(x1,z,t) == times(x0,1+t), "cone interpolation")
        check(trace(product(plus(z,o,-1),plus(z,o,-1))) < r*r, "cone residual")
    # A staircase g(s)/s on the unit interval gives the exact weighted sum.
    steps = [(F(i,20), F(i,200)) for i in range(1,20)]
    g = lambda x: x*sum(delta for s,delta in steps if s < x)
    check(sum(((g(s)+s*delta)-g(s))/s for s,delta in steps) == g(F(1)), "jump sum")
    print("Geometry: both Choi-slice interpolations, cone identity, weighted jump sum")


def shields(k):
    m = k*k
    V, H, L = {}, {}, {}
    for a in range(m):
        L[a*m+a,a*m+a] = F(1)
        for b in range(m):
            w = (-1)**(bin(a & b).count("1"))
            V[a*m+b,b*m+a] = F(w)
            H[a*m+a,b*m+b] = F(w,k)
    return V, H, L


def build(k, q, flip=False):
    m = k*k
    V, H, L = shields(k)
    I = eye(m*m)
    check(product(V,V)==I and product(H,H)==L and product(L,H)==H, "shield squares")
    check(pt(V,m)==times(H,k) and pt(H,m)==times(V,F(1,k)), "shield transpose")
    if flip:
        H[0,0] *= -1

    # Flatten from (Akey,Bkey,Ashield,Bshield) into physical local order.
    def idx(key, i):
        a, b = divmod(i,m)
        return (key//2*m+a)*(2*m) + key%2*m+b

    def sector(i, j, diag, off):
        S = {}
        for u in (i,j):
            for (a,b), z in diag.items():
                put(S,idx(u,a),idx(u,b),z/2)
        for (a,b), z in off.items():
            put(S,idx(i,a),idx(j,b),z/2)
            put(S,idx(j,b),idx(i,a),z/2)
        return S

    A, B = sector(0,3,I,V), sector(1,2,L,H)
    projector(A,m*m,"agreement projector")
    projector(B,m,"error projector")
    check(not product(A,B),"sector orthogonality")
    omega = plus(times(A,q/(m*m)), B,(1-q)/m)
    check(trace(omega)==1 and q>0 and 1-q>0, "weights")
    check(pt(omega,2*m)==omega, "PPT invariance")
    for side in (True,False):
        check(marginal(omega,2*m,side)==times(eye(2*m), F(1,2*m)), "Choi normalization")
    probs = [F(0)]*4
    for (i,j), z in omega.items():
        a, b = divmod(i,2*m)
        c, d = divmod(j,2*m)
        if a//m == c//m or b//m == d//m:
            check(i == j, "dephased separability")
        if i == j:
            probs[(a//m)*2+b//m] += z
    check(probs == [q/2,(1-q)/2,(1-q)/2,q/2], "key probabilities")
    t = F(1,256)
    S = plus(times(omega,1-t),eye(4*m*m),t/(4*m*m))
    check(pt(S,2*m)==S and trace(S)==1,"noisy PPT")
    # Verify the entropy lower estimate independently from the full
    # nonzero spectral multiplicities plus the white-noise floor.
    def spectral_entropy(dephased):
        r = 2 if dephased else 1
        floor = t/(4*m*m)
        counts = [(r*m*m,q/(r*m*m)),(r*m,(1-q)/(r*m)),
                  (4*m*m-r*(m*m+m),F(0))]
        value = point(0)
        mass = F(0)
        for count, old in counts:
            eig = (1-t)*old + floor
            mass += count*eig
            value = add(value,scale(-count*eig,log2(eig)))
        check(mass == 1,"spectral trace")
        return value
    HA = add(spectral_entropy(True),scale(-1,spectral_entropy(False)))
    check(HA[0] > 1-t-entropy(t)[0], "dephasing lower estimate")
    rate = add(HA,scale(-1,entropy((1-t)*(1-q)+t/2)))
    check(rate[0] > F(1,25),"noisy positive key")
    print("  shield",m,"local",2*m,"rank",m*m+m,"DW at 1/256",box(rate),
          "endpoint jump <=",box(entropy(1-q)))


def certify_interval(target):
    t = F(1,256)
    err = (1-t)/3 + t/2
    check(err==F(171,512),"error endpoint")
    lb = add(add(point(1-t),scale(-1,entropy(t))),scale(-1,entropy(err)))
    check(lb[0] > target, "overstated interval bound")
    print("  uniform analytic lower bound",box(lb),">",target)


def check_ppt():
    print("Hadamard family:")
    for k in (2,4):
        build(k, F(k,k+1))
    certify_interval(F(1,25))
    reject("overstated interval bound",certify_interval,F(41,1000))
    reject("error projector",build,2,F(2,3),True)
    reject("PPT invariance",build,2,F(3,4))


def filter_check(a,b,c,ratio):
    # Pythagorean parameters make even the vector and filter rational.
    v = [F(b,c),0,0,F(a,c)]
    p = F(a*a,c*c)
    psi = outer(v)
    projector(psi,1,"ancilla purity")
    difference = plus(psi, {(0,0):1}, -1)
    check(product(difference,difference)=={(0,0):p,(3,3):p} and trace(difference)==0,
          "ancilla distance")
    check(0 <= ratio <= 1, "illegal filter")
    op = {(0,0):ratio,(1,1):ratio,(2,2):1,(3,3):1}
    out = product(product(op,psi),op)
    bell = times(outer([1,0,0,1]),F(1,2))
    check(out == times(bell,2*p), "incorrect Bell filter")
    # Exact finite binomial lower tail and its variance bound.
    m = 1//p + 1
    n = 4*m
    tail = sum(F(comb(n,j))*(2*p)**j*(1-2*p)**(n-j) for j in range(n//m))
    check(tail <= 2*p*(1-2*p)/(n*(2*p-1/F(m))**2), "success tail")
    # Commuting mixed helper, third local level is the flag.
    tau = times(outer([1,0,0,0,1,0,0,0,0]),F(1,2))
    flag = {(8,8):F(1)}
    check(not product(tau,flag) and trace(tau)==1 and product(tau,tau)==tau,
          "commuting alternative")
    check(trace(times(tau,p))+trace(times(flag,p))==2*p, "flag distance")


def check_blocks():
    for a,b,c in ((3,4,5),(5,12,13),(8,15,17),(7,24,25)):
        filter_check(a,b,c,F(a,b))
    reject("incorrect Bell filter", filter_check, 3,4,5,F(3,5))
    for m in range(1,19):
        for l in range(m,23):
            check(F(l-m,l*m) == F(1,m)-F(1,l), "common block")
        for a in range(80,117):
            for c in (a-4,a,a+5):
                for ebits in (0,3,25):
                    required = max((a+m-1)//m, c//m+ebits)
                    check(required*m >= a and required >= c//m+ebits, "resource supply")
                    check((required-1)*m<a or required-1<c//m+ebits, "rounding minimality")
    for z in (F(1,32),F(1,256),F(1,4096)):
        cost = scale(4,add(scale(z,log2(8)),entropy(z)))
        for m in (1,2,8,16):
            # Linear coefficients of the one-sided rate comparison in (20).
            check(scale(F(1,m)+3,scale(m,cost))==scale(3*m+1,cost),"conversion prefactor")
            if cost[1] < F(1,m):
                check(m*cost[1] < 1,"ebit budget")
    # Bell dephasing comparison behind the exponent implication.
    for k in (2,3,5,8):
        P = times(outer([1]*k), F(1,k))
        psd(plus(eye(k),P,-1),k,"dephasing domination")
    print("Helpers: pure filters, exact binomial tails, commuting flags, block budgets")


def main():
    print("PC-14816 | finite certificates | rational arithmetic")
    check_pairs()
    check_bounds()
    check_geometry()
    check_ppt()
    check_blocks()
    check(len(set(controls)) == 7, "negative control count")
    print("PASS | 7 negative controls rejected | asymptotic proof in proof.md")


if __name__ == "__main__":
    if len(sys.argv) != 1:
        raise SystemExit("usage: python3 verify_all.py")
    main()

