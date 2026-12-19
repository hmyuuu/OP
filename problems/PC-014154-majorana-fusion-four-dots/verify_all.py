#!/usr/bin/env python3
"""Deterministic four-dot calculation. All certificate arithmetic is integer or rational."""
from fractions import Fraction as F
from math import factorial, isqrt, comb, gcd

if not __debug__:
    raise SystemExit("Please run without -O")

def check(condition, what):
    if not condition:
        raise ArithmeticError(what)

Q = 10**24             # fixed point
N = 25                 # order of the state in local time
D = 12                 # order of the controls in local time
M = 10                 # total degree in the four static offsets
T = 6                  # time for each turn
W = 4                  # time for release
VAR = F(9, 32)         # variance of scaled sum/difference offsets
S = 10**12             # auxiliary weights

def roots(x, scale=S):
    """Upper bound for scale * sqrt(x)."""
    return 1 + isqrt(x.numerator * scale**2 // x.denominator)

def atan_inv(n):
    return sum(F((-1)**i, (2*i+1)*n**(2*i+1)) for i in range(30))

PI = 16*atan_inv(5) - 4*atan_inv(239)
G = PI*isqrt(63*10**60)/(8*T*10**30)
OMEGA = PI/(4*T)

def trig(a):
    c, s, term = F(0), F(0), F(1)
    for k in range(36):
        if k % 2:
            s += term
            term *= -a/(k+1)
        else:
            c += term
            term *= a/(k+1)
    return s, c

def control(arm, k):
    # Integer polynomial coefficients for x,z at time k+u, 0<=u<=1.
    if k >= 2*T:
        x = [round(Q*G*(2*T+W-k)/W), round(-Q*G/W)] + [0]*(D-1)
        return (x,[0]*(D+1)) if arm == 'F' else ([0]*(D+1),x)
    sign = 1 if k < T or arm == 'F' else -1
    a = OMEGA*(k if sign == 1 else 2*T-k)
    s, c = trig(a)
    x, z = [], []
    for i in range(D+1):
        x.append(round(Q*G*s))
        z.append(round(Q*G*c))
        s, c = c*sign*OMEGA/(i+1), -s*sign*OMEGA/(i+1)
    return x, z

def indices(n):
    for i in range(n+1):
        for j in range(n-i+1):
            for k in range(n-i-j+1):
                yield (i,j,k,n-i-j-k)

def moment(n):
    if n % 2:
        return F(0)
    if n == 0:
        return F(1)
    return (n-1)*VAR*moment(n-2)

def mono2(a):
    w = F(1)
    for n in a:
        w *= moment(2*n)
    return w

def graph():
    alphas = [a for n in range(M+1) for a in indices(n)]
    loc = {a:4*j for j,a in enumerate(alphas)}
    rows = []
    for a in alphas:
        def source(i):
            b = list(a)
            if not b[i]:
                return -1
            b[i] -= 1
            return loc[tuple(b)]
        w2 = roots(mono2(a))
        for p in range(2):
            for b in range(2):
                i = loc[a]+2*p+b
                l,r = source(p),source(2+p)
                left = -1 if l < 0 else l+2*p+1-b
                right = -1 if r < 0 else r+2*p+b
                bulk = 0 if sum(a)%2 else 1-2*b
                rows.append((i, bulk, bulk*(1-2*p), left, right,
                             w2, sum(a)==M))
    return alphas, rows

ALPHA, ROWS = graph()
SIZE = len(ROWS)

def blank():
    r = [0]*(SIZE+1)   # sentinel last entry always zero
    return r, [0]*(SIZE+1)

def amplitudes(n):
    a=[F(1),F(1,2)]
    for k in range(1,n):
        a.append((a[k]/2+(k-1)*a[k-1])/(k+1))
    return [v*(-1)**(j//2) for j,v in enumerate(a)]

A = amplitudes(M)

def initial():
    state = blank()
    for j,(a,b,c,d) in enumerate(ALPHA):
        if b==d==0:
            state[0][4*j+a%2] = round(Q*A[a]*A[c]/(10+5*G)**(a+c))
    return state

def time_matrix():
    den = 1
    for j in range(1,2*N+2):
        den = den*j//gcd(den,j)
    return den,[[den//(j+k+1)*(2 if j!=k else 1)
                 for k in range(j+1)] for j in range(N+1)]

DEN, HILBERT = time_matrix()

def integrated_abs(r, v):
    # Cauchy-Schwarz in time. Both input columns are scaled by Q.
    value = 0
    for j, row in enumerate(HILBERT):
        x,y = r[j],v[j]
        value += sum(w*(x*a+y*b) for w,a,b in zip(row,r,v))
    return isqrt(value//DEN)+1

def step(state, arm, k, normal):
    x,z = control(arm,k)
    width = 1 if k >= 2*T else D
    real,imag = [state[0]], [state[1]]
    box = gauss = 0
    for n in range(N+1):
        r, v = real[n], imag[n]
        rr, vv = [0]*(SIZE+1), [0]*(SIZE+1)
        # H is minus the real generator used in the recurrence.
        if n < N:
            divisor = Q*(n+1)
            coefs = [(real[n-j],imag[n-j],x[j],z[j])
                     for j in range(1,min(n,width)+1)]
        tail = sum(2*abs(x[j])+abs(z[j]) for j in range(max(1,N-n),width+1))
        if n==N:
            tail += 2*Q+2*abs(x[0])+abs(z[0])
        for i,b,h,l,t,w2,top in ROWS:
            if n < N:
                f,j = i^2,i^3
                diag = 2*b*Q+h*z[0]
                ar = (diag*r[i]+x[0]*(r[f]-normal*r[j])+(Q//10)*(r[l]+r[t]))
                ai = (diag*v[i]+x[0]*(v[f]-normal*v[j])+(Q//10)*(v[l]+v[t]))
                for ra,va,xc,zc in coefs:
                    ar += h*zc*ra[i]+xc*(ra[f]-normal*ra[j])
                    ai += h*zc*va[i]+xc*(va[f]-normal*va[j])
                rr[i] = -ai//divisor
                vv[i] = ar//divisor
            if tail or n==N:
                mass = abs(r[i])+abs(v[i])
                extra = Q//5 if n==N and not top else 0
                box += (mass*(tail+extra)+n)//(n+1)
                gauss += (mass*w2*(tail+3*extra)+n)//(n+1)
        if n < N:
            real.append(rr)
            imag.append(vv)
    out = tuple([sum(row) for row in zip(*part)] for part in (real,imag))
    for i,b,h,l,t,w2,top in ROWS:
        if top:
            mass = integrated_abs([r[i] for r in real], [v[i] for v in imag])
            box += mass*(Q//5)
            u = ALPHA[i//4]
            p = (i//2)%2
            # Two omitted monomials with exponents u+e_p and u+e_(2+p).
            gauss += mass*w2*(Q//10)*sum(roots((2*u[j]+1)*VAR) for j in (p,2+p))//S + 1
    return out, (F(box,Q**2), F(gauss,Q**2*S))

def polynomials(state, arm, cut=False):
    # Coefficients scaled by 2*Q^2. At cut, fail joint Majorana test.
    # At end, physical oo (centered for F), leakage, and 1 - fidelity.
    r,v = state
    p = [{} for _ in range(1 if cut else 3)]
    for j,a in enumerate(ALPHA):
        for l in range(j+1):
            b = ALPHA[l]
            off = sum(a)%2
            if off != sum(b)%2:
                continue
            c = tuple(ai+bi for ai,bi in zip(a,b))
            i,h = 4*j,4*l
            m = 1 if j==l else 2
            d = [m*(r[i+k]*r[h+k]+v[i+k]*v[h+k]) for k in range(4)]
            if off:
                failure = 2*sum(d)
            elif arm=='R':
                failure = 2*(d[1]+d[2])
            else:
                failure = m*((r[i]-r[i+2])*(r[h]-r[h+2])+
                             (v[i]-v[i+2])*(v[h]-v[h+2]))
                if cut:
                    failure += m*((r[i+1]-r[i+3])*(r[h+1]-r[h+3])+
                                  (v[i+1]-v[i+3])*(v[h+1]-v[h+3]))
            if cut:
                vals = (failure,)
            else:
                odd = 2*(d[2]+d[3]) - (sum(d) if arm=='F' else 0)
                leak = 2*(sum(d) if off else d[1]+d[3])
                infid = 2*sum(d) if off else (leak+failure if arm=='F' else leak+2*d[2])
                vals = (odd,leak,infid)
            for row,val in zip(p,vals):
                row[c] = row.get(c,0)+val
    return p

def avg(poly):
    # moment(n)*32**(n/2) is integral for even n
    fac = {n:int(moment(n)*32**(n//2)) for n in range(0,2*M+1,2)}
    total = 0
    for (i,j,k,l),v in poly.items():
        if (i|j|k|l)%2 == 0:
            total += v*fac[i]*fac[j]*fac[k]*fac[l]*32**(M-(i+j+k+l)//2)
    return F(total,32**M*2*Q*Q)

def rotate(state):
    """Convert each parity sector to final local energy eigenbases."""
    loc = {a:4*i for i,a in enumerate(ALPHA)}
    rotated = ([0]*(SIZE+1), [0]*(SIZE+1))
    box = gauss = 0
    for i,_,_,_,_,w2,_ in ROWS:
        p,b = (i//2)%2, i%2
        u = ALPHA[i//4]
        c = (b+sum(u))%2
        n = M-sum(u)+1
        mass = abs(state[0][i])+abs(state[1][i])
        box += F(mass,Q*10**n)
        largest = max(u[p],u[2+p])
        factor = moment(2*(largest+n))/moment(2*largest)
        gauss += F(mass*w2*roots(factor), Q*10**n*S**2)
        for j in range(n):
            for k in range(n-j):
                a = list(u)
                a[p] += j
                a[2+p] += k
                sign = (-1)**(j*(1-b)+k*(1-c))
                w = sign*A[j]*A[k]/10**(j+k)
                t = loc[tuple(a)]+2*p+(b^(j%2))
                for part,out in zip(state,rotated):
                    out[t] += round(w*part[i])
    return rotated, (box,gauss)

def prep_errors():
    return F(8,100)**(M+1), F(8,100)**(M+1)*roots(moment(2*M+2))/S

def add(a,b):
    return tuple(x+y for x,y in zip(a,b))


def triangle(n):
    # Bernstein coefficient transform for each quadrant of the diamond.
    fac = [factorial(j) for j in range(n+1)]
    for i in range(n+1):
        for j in range(n-i+1):
            for si in ((1,-1) if i else (1,)):
                for sj in ((1,-1) if j else (1,)):
                    weights = []
                    for a in range(i+1):
                        for b in range(j+1):
                            w = fac[i]//fac[i-a]*(fac[j]//fac[j-b])*fac[n-a-b]
                            weights.append((a,b,w*si**a*sj**b))
                    yield (si*i,sj*j),weights

def uniform(poly, degree=10):
    # Tensor product of triangular patches, with an absolute tail.
    tail = 0
    columns = {}
    for (i,j,k,l),v in poly.items():
        if i+j>degree or k+l>degree:
            tail += abs(v)
        elif v:
            columns.setdefault((i,j),[]).append((k,l,v))
    maps = list(triangle(degree))
    low = high = vlo = vhi = None
    def vertex(pt):
        return abs(pt[0])+abs(pt[1]) in (0,degree) and not (pt[0] and pt[1])
    for left,weights in maps:
        mid = [[0]*(degree+1) for _ in range(degree+1)]
        for i,j,w in weights:
            for k,l,v in columns.get((i,j),()):
                mid[k][l] += w*v
        for right,weights2 in maps:
            c = sum(w*mid[k][l] for k,l,w in weights2)
            if low is None or c<low:
                low = c
            if high is None or c>high:
                high = c
            if vertex(left) and vertex(right):
                pt = tuple(j//degree for j in left+right)
                if vlo is None or c<vlo:
                    vlo,pl = c,pt
                if vhi is None or c>vhi:
                    vhi,ph = c,pt
    f = factorial(degree)**2
    den = 2*Q**2*f
    return (F(low-f*tail,den), F(high+f*tail,den),
            F(vlo+f*tail,den), pl, F(vhi-f*tail,den), ph)

def sqrt_up(x):
    return F(roots(x,10**18),10**18)

def interval(lo,hi,eps,center):
    if center:
        err = eps+eps*eps/2
        return F(1,2)+lo-err,F(1,2)+hi+err
    return (max(F(0),lo-2*sqrt_up(max(lo,0))*eps),
            hi+2*sqrt_up(max(hi,0))*eps+eps**2)

def bounds(poly, errors, center):
    b,g = errors
    base = avg(poly)
    a = interval(base,base,g,center)
    l,h,vl,pl,vh,ph = uniform(poly)
    u = interval(l,h,b,center)
    low_witness = interval(vl,vl,b,center)[1]
    high_witness = interval(vh,vh,b,center)[0]
    return a,u,(low_witness,pl,high_witness,ph)


def check_remainders():
    # Scalar bounds also used in the proof.
    check((N,D,M,T,W,Q) == (25,12,10,6,4,10**24), "constants changed")
    check(SIZE == 4*comb(M+4,4), "monomial count")
    check(F(16,5**61)+F(4,239**61) < F(1,10**39), "Machin remainder")
    check(F(314,100)<PI<F(315,100) and F(51,100)<G<F(53,100), "pulse scale")
    check(F(8,5)**36/factorial(36) < F(1,10**33), "trig remainder")
    check(F(14,100)**13/factorial(13)+F(20,Q) < F(1,10**20), "local control error")
    check(max(r[5] for r in ROWS) < 46*S and (2*M+1)*VAR < 9, "norm factors")
    count = 2*SIZE*(N*(2*T+W)+comb(M+2,2)+1)
    check(F(46*count,Q)+F(3*(2*T+W),10**20)<F(1,10**12), "roundoff budget")
    print("Scalar checks passed. State roundoff and control approximation allowance 1e-12.")

def fock_checks():
    # Site 1 is the low bit. Ordered Fock products use increasing site index.
    def bit_sign(m,i):
        return 1-2*((m>>i)&1)

    def basis(p,b,c):
        # Twice a normalized ket. p,b,c are bits, 0 standing for sign +.
        v = [0]*16
        for m,sgn in [(0,1),(3,-1),(12,-1),(15,1)]:
            h = m^(6*p)
            v[h] = sgn*(-1)**p*bit_sign(h,0)**b*bit_sign(h,3)**c
        return v

    def apply_pair(w,m,i,create_i,j,create_j,amp):
        for k,create in ((i,create_i),(j,create_j)):
            if (m>>k)&1 == create:
                return
            amp *= (-1)**bin(m & ((1<<k)-1)).count("1")
            m ^= 1<<k
        w[m] += amp

    def act(v,params):
        B,z,x,y,*delta = params
        w = [0]*16
        for m,amp in enumerate(v):
            w[m] -= sum(bit_sign(m,k)*d for k,d in enumerate(delta))*amp
            for i in range(3):
                t,g = (2*(x+y),2*(x-y)) if i==1 else (2*B-z,2*B+z)
                # Twice the centered Hamiltonian, in fermion creation/annihilation form.
                apply_pair(w,m,i,0,i+1,1,t*amp)
                apply_pair(w,m,i+1,0,i,1,t*amp)
                apply_pair(w,m,i,0,i+1,0,g*amp)
                apply_pair(w,m,i+1,1,i,1,g*amp)
        return w

    for p in range(2):
        for b in range(2):
            for c in range(2):
                v = basis(p,b,c)
                check(sum(a*a for a in v)==4, "ket")
                for m,a in enumerate(v):
                    if a:
                        check(bit_sign(m,0)*bit_sign(m,1)==(-1)**p
                              and bit_sign(m,2)*bit_sign(m,3)==(-1)**p,"parities")
                for d in range(8):
                    pars = [int(k==d) for k in range(8)]
                    B,z,x,y,d1,d2,d3,d4 = pars
                    s = (-1)**p
                    terms = [(-((-1)**b+(-1)**c)*(2*B+s*z),v),
                             (-2*x,basis(1-p,b,c)),(2*y,basis(1-p,1-b,1-c)),
                             (-d1-s*d2,basis(p,1-b,c)),(-d4-s*d3,basis(p,b,1-c))]
                    check(act(v,pars)==[sum(t*w[k] for t,w in terms) for k in range(16)],
                          "fermionic Hamiltonian mismatch")
    print("All 64 Fock-space column checks passed, including the normal-only link signs.")

def floor9(x):
    return x.numerator*10**9//x.denominator

def decimal9(n):
    return ("-" if n<0 else "")+str(abs(n)//10**9)+"."+str(abs(n)%10**9).zfill(9)

def up(x):
    return decimal9(-floor9(-x))

def down(x):
    return decimal9(floor9(x))

def show(pair):
    return "["+down(pair[0])+", "+up(pair[1])+"]"

def demand(arm,q,infidelity):
    if arm=='F':
        check(F("0.49382")<q[0]<=q[1]<F("0.50376"), "crossed probability")
    else:
        check(0<=q[0]<=q[1]<F("0.0000462"), "reference probability")
    check(infidelity < F("0.00029"), "target state")

def controls():
    # With the middle link absent all terms preserve P_L.
    # A dephased equal mixture passes the histogram but has fidelity 1/2.
    for name,p,f,reason in [("link absent",F(0),F(1),"crossed probability"),
                            ("dephased mixture",F(1,2),F(1,2),"target state")]:
        try:
            demand("F",(p,p),f)
        except ArithmeticError as err:
            check(str(err)==reason,"unexpected reason for rejection")
            print("Negative control rejected ("+name+"), failed "+reason+".")
        else:
            raise ArithmeticError("negative control passed")

def run(arm,normal):
    state = initial()
    err = add(prep_errors(),(F(1,10**12),)*2)
    print("\n"+("normal" if normal else "balanced")+" / "+arm,flush=True)
    for k in range(2*T+W):
        state,e = step(state,arm,k,normal)
        err = add(err,e)
        if k == 2*T-1:
            cut = polynomials(state,arm,True)[0]
            prep = bounds(cut,err,False)
            print("state error at 12 (box, rms) <=",up(err[0]),up(err[1]))
    rot,e = rotate(state)
    err = add(err,e)
    print("state error at 16 (box, rms) <=",up(err[0]),up(err[1]))
    results = [prep]+[bounds(poly,err,j==0 and arm=='F')
                      for j,poly in enumerate(polynomials(rot,arm))]
    for label,(a,u,w) in zip(("pair error","P(oo)","leakage","infidelity"),results):
        print(label.ljust(11),"Gaussian",show(a)," box",show(u))
        check(0<=a[0]<=a[1]<=1 and 0<=u[0]<=u[1]<=1,"probability enclosure")
    a,u,w = results[1]
    print("P(oo) at",w[1],"<=",up(w[0])," and at",w[3],">=",down(w[2]))
    check(results[0][1][1]<F("0.0034"),"pairing at release")
    demand(arm,u,results[3][1][1])
    check(w[2] <= u[1] and w[0]>=u[0], "witness order")
    check(u[1]-w[2] < (F("0.000008") if arm=="F" else F("0.00000004")), "max gap")
    if arm=="F":
        check(w[0]-u[0] < F("0.000008"), "min gap")
    # Gaussian intervals rounded out to the limits quoted in the note.
    limits = {(1,"F"): ("0.499377","0.499388","0.000202","0.000212"),
              (1,"R"): ("0.00000804","0.00000811","0.0000102","0.0000103"),
              (0,"F"): ("0.499419","0.499425","0.00000658","0.0000157"),
              (0,"R"): ("0.000000643","0.000000656","0.00000471","0.00000479")}
    lo,hi,lm,im = map(F,limits[normal,arm])
    check(lo<a[0]<=a[1]<hi and results[2][0][1]<lm and results[3][0][1]<im,
          "Gaussian claims")
    return results

def operational(all_results):
    q = {(n,a):result[1][1] for (n,a),result in all_results.items()}
    gap = min(q[n,'F'][0]-q[n,'R'][1] for n in (0,1))
    check(gap>F("0.49377"), "uniform separation")
    print("\nIdeal readout, box separation >=",down(gap))
    loss = F("0.01")+F("0.015")
    for normal in (1,0):
        for arm in 'FR':
            l = all_results[normal,arm][2][1][1]
            lo,hi = q[normal,arm]
            if arm=="F":
                check(lo-l-loss>F(".468") and hi+l+loss<F(".530"),"F counts")
            else:
                check(hi+l+loss<F(".026"),"R counts")
    check(2*20000*F(".015")**2==9 and sum(F(9**n,factorial(n)) for n in range(30))>8000,
          "finite sample error")
    print("Readout example passed for 20000 shots per arm and failure probability < 0.0005.")
    extra = 2*16**2*F(7,2000)**2
    check(extra==F(".006272") and gap-2*extra>F(".48122"),"extra control noise")
    print("Additional intrachain noise, ideal readout separation >=",down(gap-2*extra))

if __name__ == "__main__":
    check_remainders()
    fock_checks()
    controls()
    operational({(n,a): run(a,n) for n in (1,0) for a in "FR"})
    print("PASS")
