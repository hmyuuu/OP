#!/usr/bin/env python3
"""Reproduce the finite-time results for PC-6536, with no data files."""
import sys
import math
from fractions import Fraction as Q
from itertools import product

if sys.flags.optimize:
    raise SystemExit("Run without -O or -OO.")

def check(ok, why):
    if not ok:
        raise ValueError(why)


def mask(d):
    return ((1 << (2*d)) - 1)//3


def charge(x, m):
    # The low digit occurs first. 0,1,2,3 stand for ++,--,+-,-+.
    off = (x >> 1) & mask(m)
    return off.bit_count() - 2*(x & off).bit_count()


def transition(x, edges, bits):
    # Product of the kick pairs between successive digits, with D removed.
    # A,B = 2**bits,1, D=A*A+1. Return (exponent of 2, exponent of i).
    y = (x ^ (x >> 2))
    low = mask(edges)
    f = (y >> 1) & low
    n = f.bit_count()
    equal = edges - ((y | f) & low).bit_count()
    return bits*(2*equal+n), (n + 2*(f & y).bit_count()) & 3


def transform(re, im, d, C, S, D):
    """Apply V tensor power d to a split Gaussian integer vector in place."""
    for j in range(d):
        h = 4**j
        for base in range(0, len(re), 4*h):
            for a in range(base, base+h):
                b, c, e = a+h, a+2*h, a+3*h
                u, v = re[a]+re[b], re[c]+re[e]
                w, z = im[a]+im[b], im[c]+im[e]
                pr, qr = D*u+C*v, D*v+C*u
                pi, qi = D*w+C*z, D*z+C*w
                dr, er = S*(im[c]-im[e]), S*(im[a]-im[b])
                di, ei = S*(re[c]-re[e]), S*(re[a]-re[b])
                re[a], re[b], re[c], re[e] = pr+dr, pr-dr, qr+er, qr-er
                im[a], im[b], im[c], im[e] = pi-di, pi+di, qi-ei, qi+ei


def triangular(m):
    return m*(m+1)//2


def moments(N, bits=2):
    """Rows of integer cosine coefficients for C_t(h0), denominators D^(t*t)."""
    A = 1 << bits
    C, S, D = A*A-1, 2*A, A*A+1
    powers = [D**j for j in range(N*N+1)]
    # Keep only balanced bath inputs needed at larger m.
    cache = {}
    def trimmed(x, k):
        while k and (x & 2) == 0:
            k -= 1
            x >>= 2
        while k and not (x & (2 << (2*k-2))):
            k -= 1
        if k == 0:
            return 1, 0
        if x & 1:
            x ^= mask(k)
        return cache[k, x % (4**k)], triangular(k)

    # B_m scaled by D^(m+1)^2
    blocks = [None, [0, -S*S*C*C]]
    for m in range(2, N):
        d = m-2
        total = [0]*(m+1)
        # End phases summed over the two equal spins, normalized on
        # each side. The endpoint factors are scaled by D squared.
        L = [(C*D, -S*C), (C*D, S*C), (S*S, 0), (-S*S, 0)]
        for sign in (1, -1):
            end = 2 if sign == 1 else 3
            R = L if sign == 1 else [(x if j<2 else -x, -y)
                                      for j, (x, y) in enumerate(L)]
            size = 4**d
            if d == 0:
                # (1/2) sum_{u,v} exp(-2iJ(u+sign*v)) |K_uv|^2
                re, im = [C*C*D - sign*S*S*C], [0]
            else:
                re, im = [0]*size, [0]*size
                for x in range(size):
                    if charge(x, d):
                        continue
                    val, den = trimmed(x, d)
                    e, phase = transition(x, d-1, bits)
                    f = (val << e)*powers[triangular(d)-den]
                    a,b = L[x & 3]
                    u,v = R[x >> (2*d-2)]
                    p, q = a*u-b*v, a*v+b*u
                    if phase & 1:
                        p, q = -q, p
                    if phase >= 2:
                        f = -f
                    re[x], im[x] = f*p, f*q
                transform(re, im, d, C, S, D)
            upper = end << (2*m-2)
            for x, I in enumerate(re):
                if d:
                    check(I % 2 == 0, "nonintegral averaged numerator")
                    I //= 2
                check(im[x] == 0, "nonreal influence")
                full = upper + (x << 2) + 2
                k = abs(1+sign+charge(x,d))
                if k == 0 and m <= N-2:
                    cache[m, full] = I
                e, phase = transition(full, m-1, bits)
                check(not (phase & 1), "unmatched kick phase")
                total[k] += (I*I << e) * (sign if phase else -sign)
            del re, im
        blocks.append([z*S*S for z in total])
    if N == 14 and bits == 2:
        ranks(trimmed, powers)
    rows = []
    for t in range(N+1):
        row = [0]*max(t, 1)
        row[0] = C**t * powers[t*t-t]
        for m in range(1,t):
            k = t-1-m
            factor = (k+1)*C**k*powers[t*t-(m+1)**2-k]
            for j, val in enumerate(blocks[m]):
                row[j] += factor*val
        rows.append(row)
    return rows, D


def direct_four():
    """Independent state-vector trace at 5 sites. exp(2ih0)=(3+4i)/5."""
    length, dim = 5, 32
    bond, kick = 17**length, 17**length
    base = []
    for x in range(dim):
        r,i = (3,4) if x & 1 else (5,0)
        for j in range(length):
            if ((x >> j) ^ (x >> ((j+1) % length))) & 1:
                r,i = 15*r-8*i, 8*r+15*i
            else:
                r,i = 17*r, 17*i
        base.append([(r,i),(-i,r),(-r,-i),(i,-r)])
    raw = [0]*5
    for hs in product(range(4), repeat=4):
        gate = [base[x][sum(h for j,h in enumerate(hs,1) if x & (1 << j)) % 4]
                for x in range(dim)]
        for y in range(dim):
            re,im = [0]*dim,[0]*dim
            re[y] = 1
            for t in range(1,5):
                for x,(a,b) in enumerate(gate):
                    u,v = re[x],im[x]
                    re[x], im[x] = a*u-b*v,b*u+a*v
                for j in range(length):
                    bit = 1 << j
                    for x in range(dim):
                        if x & bit:
                            continue
                        z = x+bit
                        a,b,c,d = re[x],im[x],re[z],im[z]
                        re[x],im[x],re[z],im[z] = 4*a+d,4*b-c,4*c+b,4*d-a
                raw[t] += sum((1-2*((x^y)&1))*(a*a+b*b)
                              for x,(a,b) in enumerate(zip(re,im)))
    return [Q(1)]+[Q(raw[t], dim*4**4*((5*bond)**2*kick)**t) for t in range(1,5)]


def evaluate(row, x):
    u,v = 1,x
    val = 0
    for c in row:
        val += c*u
        u,v = v,2*x*v-u
    return val


def check_direct(rows,D):
    direct = direct_four()
    for t, val in enumerate(direct):
        check(val*D**(t*t) == evaluate(rows[t],Q(3,5)),
              "direct ring disagreement at t=%d" % t)
    print("Direct Gaussian-integer ring trace agrees at t = 0,...,4.")
    try:
        check(Q(rows[3][0],D**9) == Q(15,17)**3, "fresh-field substitution")
    except ValueError as exc:
        print("Negative control rejected:", exc, "at t = 3")
    else:
        raise ValueError("negative control accepted")



def det(mat):
    a = [row[:] for row in mat]
    n = len(a)
    old,sign = 1,1
    for i in range(n-1):
        if not a[i][i]:
            p = next((p for p in range(i+1,n) if a[p][i]), None)
            if p is None:
                return 0
            a[i],a[p] = a[p],a[i]
            sign = -sign
        pivot = a[i][i]
        for k in range(i+1,n):
            for j in range(i+1,n):
                a[k][j],rem = divmod(a[k][j]*pivot-a[k][i]*a[i][j],old)
                check(rem == 0, "Bareiss inexact division")
        old = pivot
    return sign*a[-1][-1]


def reduced(m):
    n = len(m)-1
    return [[m[abs(i-j)]+m[n-i-j] for j in range(n//2+1)]
            for i in range(n//2+1)]


def determinants(m):
    mat = reduced(m)
    sub = [[x-row[-1]-y+mat[-1][-1] for x,y in zip(row[:-1],mat[-1])]
           for row in mat[:-1]]
    return det(mat), 2*det(sub)


def polynomial_product(a,b):
    c = [0]*(len(a)+len(b)-1)
    for i,u in enumerate(a):
        if u:
            for j,v in enumerate(b):
                c[i+j] += u*v
    return c


def interpolate(vals):
    # Newton forward differences on consecutive integers starting at zero
    p, basis, fac = [0]*len(vals), [1], 1
    for i in range(len(vals)):
        c, r = divmod(vals[0],fac)
        check(r == 0,"noninteger polynomial")
        for j,v in enumerate(basis):
            p[j] += c*v
        basis = polynomial_product(basis,[-i,1])
        vals = [y-x for x,y in zip(vals,vals[1:])]
        fac *= i+1
    return p


def cheb_to_power(cs):
    cur,prev = [1], []
    out = [0]*len(cs)
    for i,c in enumerate(cs):
        for j,v in enumerate(cur):
            out[j] += c*v
        nxt = [0]+[v*(1 if i==0 else 2) for v in cur]
        for j,v in enumerate(prev):
            nxt[j] -= v
        cur,prev = nxt,cur
    return out


def positive(poly):
    # P((u-1)/(u+1)) (1+u)^deg. Test coefficients for u>=0.
    q = [poly[-1]]
    for k,v in enumerate(reversed(poly[:-1]),1):
        q = [b-a+v*math.comb(k,j) for j,(a,b) in enumerate(zip(q+[0],[0]+q))]
    def visit(q, left):
        if min(q) > 0:
            return
        check(left and q[0]>0 and q[-1]>0, "positivity failed")
        n = len(q)-1
        # Split u in [0,1] and [1,infinity] by substituting
        # u=v/(1+v) and u=1+v, respectively.
        a,b = [0]*(n+1),[0]*(n+1)
        for i,val in enumerate(q):
            for j in range(i+1):
                b[j] += val*math.comb(i,j)
            for j in range(n-i+1):
                a[i+j] += val*math.comb(n-i,j)
        visit(a,left-1)
        visit(b,left-1)
    visit(q,22)


def float_seed(data, scale, order):
    # Only a guess. All bounds on the resulting integer polynomial
    # are subsequently checked without floating-point arithmetic.
    L = 4*order
    y = []
    for k in range(L):
        x = math.cos((k+0.5)*math.pi/L)
        a = reduced([evaluate(row,x) for row in data])
        for i,row in enumerate(a):
            row.append(1.)
            for j in range(i):
                factor = row[j]/a[j][j]
                for p in range(j,len(row)):
                    row[p] -= factor*a[j][p]
        v = [0.]*len(a)
        for i in reversed(range(len(a))):
            v[i] = (a[i][-1]-sum(a[i][j]*v[j] for j in range(i+1,len(a))))/a[i][i]
        y.append(.5/sum(v))
    return [round(scale*(1 if j==0 else 2)/L *
                  sum(z*math.cos((k+0.5)*j*math.pi/L) for k,z in enumerate(y)))
            for j in range(order)]


def optimal(rows,D):
    n = len(rows)-1
    denom = D**(n*n)
    data = [[c*D**(n*n-t*t) for c in row] for t,row in enumerate(rows)]
    p,q = determinants([row[0] for row in data])
    plain = Q(p,q*denom)
    deg = (n//2+1)*(n-1)
    values = [determinants([evaluate(row,x) for row in data]) for x in range(deg+1)]
    num,den = (interpolate(list(col)) for col in zip(*values))
    den = [v*denom for v in den]
    g = math.gcd(*(num+den))
    num,den = [u//g for u in num],[v//g for v in den]
    grid = 10**12
    seed = float_seed([[v/denom for v in row] for row in data],grid,160)
    delta = 10**5
    pred = polynomial_product(cheb_to_power(seed),den)
    for sign in [-1,1]:
        poly = [sign*x for x in pred]
        for j,z in enumerate(den):
            poly[j] += delta*z - sign*grid*num[j]
        positive(poly)
    return plain, Q(seed[0]-delta,grid), Q(seed[0]+delta,grid)



def taper(M,n):
    u = [(j+1)*(M-j) for j in range(M)]
    return [sum(a*b for a,b in zip(u,u[k:])) for k in range(n+1)]


# A proposed conditional stationary mass in the Chebyshev basis, /10^10.
# Guessed using a cosine fit below the positive-definiteness threshold.
# Only rational polynomial positivity tests determine acceptance.
PLATEAU = [
    7273900000, -2656391669, -699361401, -35059331, -45434621,
    -143281046, -138301487, -75984619, -25561314, -3653317, 1977438,
    403391, -5133140, -7603878, -5644270, -3145312, -1396858, -659519,
    -299212, 141105, 509539, 539196, 265870, 71219, -4023, -119968,
    -227627, -225410, -207873, -126666, -68170, -20636, 4149, 27350,
    33549, 24440, 9636, 1397, -8678, -13295, -14981, -14830, -11407,
    -7425, -3780, -1398, 317, 1284, 1157, 687, 72, -528, -944, -1014,
    -1112, -872, -704, -397, -248, -72, -8, 34, 11, -1
]


def extension(rows, D, M, plateau):
    n = len(rows)-1
    a = taper(M,n)
    common = math.lcm(*a)*D**(n*n)
    data = [[v*(common//(a[t]*D**(t*t))) for v in row]
            for t,row in enumerate(rows)]
    if plateau:
        positive(cheb_to_power(PLATEAU))
        check(Q(PLATEAU[0],10**10)==Q(72739,100000),"wrong plateau")
    def halves(x):
        h = evaluate(PLATEAU,x) if plateau else 0
        m = [evaluate(row,x)*10**10-h*(common//a[j]) for j,row in enumerate(data)]
        anti = [[m[abs(i-j)]-m[n-i-j] for j in range((n+1)//2)]
                for i in range((n+1)//2)]
        return reduced(m),anti
    for mat in halves(0):
        for k in range(1,len(mat)+1):
            check(det([r[:k] for r in mat[:k]])>0, "taper fails at x=0")
    d = (n//2+1)*max(n-1,len(PLATEAU)-1 if plateau else 0)
    pairs = [[det(mat) for mat in halves(x)] for x in range(d+1)]
    for vals in zip(*pairs):
        positive(interpolate(list(vals)))
    print("Positive deconvolved conditional Toeplitz matrices. Constant tail from t =",M,
          "with mean", "0.72739" if plateau else "0")



def rank_mod(matrix, p):
    """Number of unit pivots. Each pivot certifies one more independent row."""
    basis = {}
    for row in matrix:
        for j,u in enumerate(row):
            if not u:
                continue
            if j not in basis:
                inv = pow(u,-1,p)
                basis[j] = [v*inv % p for v in row[j+1:]]
                break
            row[j+1:] = [(v-u*w) % p for v,w in zip(row[j+1:],basis[j])]
    return len(basis)


def ranks(trimmed,powers):
    p = 1009
    bits = [0,3,2,1]
    cross = [[(-16)**((u & v).bit_count()) for v in bits] for u in bits]
    for b,goal in enumerate([12,40,152,596,2242], start=2):
        d = 2*b
        classes = {k: [] for k in range(-b,b+1)}
        for i in range(4**b):
            classes[charge(i,b)].append(i)
        def entry(i,j):
            val, e = trimmed(i+(j << d), d)
            return (val*powers[triangular(d)-e]*cross[i >> (d-2)][j&3]) % p
        vals = []
        for k in range(0,b+1):
            # For the largest blocks only a submatrix is needed.
            def indices(h, right=False):
                return sorted(classes[h], key=lambda x:(not (x & (1 << (d-1 if right else 1))), (7919*x)%65537))[:512]
            v = indices(-k,True)
            vals.append(rank_mod(([entry(i,j) for j in v] for i in indices(k)),p))
        total = 2*sum(vals)-vals[0]
        check(total >= goal, "rank witness")
        print("Influence length",d+2,"unit pivots by charge",vals,"rank >=",total)



def decimals(x, places, up=False):
    n = x*10**places
    v = -((-n.numerator)//n.denominator) if up else n.numerator//n.denominator
    return str(v//10**places) + "." + str(v%10**places).zfill(places)


def cone():
    print("kicks, width, 1000*z, 10^7*lambda, boundary error upper bound")
    for t,n,k,l in [(14,11,4868,25815222),(24,17,3453,19909341),
                    (64,39,2360,15544860),(100,57,2088,14478771),
                    (236,123,1736,13095097),(264,137,1700,12952407),
                    (1000,491,1410,11783926),(1024,503,1405,11763357),
                    (10000,4753,1177,10799937)]:
        z,h = Q(k,1000),Q(l,10**7)
        check(h>1 and z>1 and n%2 and h-1/h>=Q(8,17)*(z-1/z),"bad cone")
        err = 4*h**(2*t-2)/((1-h**-4)*z**(2*n))
        check(err < Q(1,1000),"large boundary error")
        print(t,n,k,l,decimals(err,9,True))


def test_window(a):
    w = [116,39,49,59,67,71,74,74,74,71,67,59,49,39,116]
    check(sum(w)==1024, "wrong delay distribution")
    B = sum(x*y*a[abs(i-j)] for i,x in enumerate(w)
            for j,y in enumerate(w))/1024**2
    check(B < Q(730122,10**6), "early energy")
    n,t,shots = 137,264,6625
    locations = n*t+(2*n-1)*(t-1)+n+1
    check(locations == 108105 and locations*Q(8,10**8)<Q(9,1000),"location budget")
    expo = shots*Q(4,100)**2/2
    check(sum(expo**k/math.factorial(k) for k in range(15)) > 200, "confidence")
    error = Q(1,20)
    threshold = Q(11,100)
    check(2*Q(45,100)-B-error > threshold > Q(5,100)+error,"test overlap")
    print("Early energy <=",decimals(B,10,True))
    print("Persistent alternative implies late average >=",decimals(Q(9,10)-B,10))
    print("Shots",shots,"locations/shot <=",locations,"total <=",locations*shots)
    print("Window 236..264, threshold 0.11, error <= 0.05, confidence >= 0.99")


def main():
    cone()
    rows,D = moments(14)
    check_direct(rows,D)
    print("t, C(t) rounded down to 12 places; each error < 1e-12")
    a = [Q(row[0],D**(t*t)) for t,row in enumerate(rows)]
    for t,x in enumerate(a):
        print(t,decimals(x,12))
    check(Q(71205287,10**8)<a[14]<Q(71205288,10**8),"moment 14")
    extension(rows,D,236,False)
    extension(rows,D,236,True)
    print("N, uniform filter, average-only optimum (both down to 9 places), conditional optimum interval")
    for n in (4,8,12,14):
        u = sum(a[abs(i-j)] for i in range(n+1) for j in range(n+1))/(n+1)**2
        plain,lo,hi = optimal(rows[:n+1],D)
        check(0<lo<hi<plain<u<1,"bad bounds")
        print(n,decimals(u,9),decimals(plain,9),decimals(lo,9),decimals(hi,9,True))
    check(Q(7275474,10**7)<lo<hi<Q(7275477,10**7),"optimum")
    test_window(a)
    print("PASS")


if __name__ == "__main__":
    main()
