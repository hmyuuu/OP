"""PC-008935. Exact, offline checks of the finite statements in proof.md.
All populations and data below are synthetic. No third-party dependencies.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from functools import lru_cache

class Failed(Exception):
    pass

def require(condition, tag):
    if not condition:
        raise Failed(tag)

# Gaussian rationals (also used for unnormalized Fock amplitudes).
ONE = (1, 0)
ZERO = (0, 0)
I = (0, 1)
def mul(x, y):
    a, b = x
    c, d = y
    return (a*c-b*d, a*d+b*c)

def plus(x, y):
    return (x[0]+y[0], x[1]+y[1])

def scale(t, x):
    return (t*x[0], t*x[1])

def star(x):
    return (x[0], -x[1])

def total(xs):
    a = b = 0
    for u, v in xs:
        a += u
        b += v
    return (a, b)

def prod(xs):
    out = ONE
    for x in xs:
        out = mul(out, x)
    return out

roots = (ONE, I, (-1, 0), (0, -1))

def ordered(seq):
    """Sign of the exterior product into increasing order and its label."""
    if len(set(seq)) < len(seq):
        return 0, ()
    inv = sum(a > b for j, b in enumerate(seq) for a in seq[:j])
    return (-1)**inv, tuple(sorted(seq))

def harmonic(arms, mutation=""):
    # Output difference in one arm, before exterior multiplication, is
    # (phase*c_u^+ c_v + conjugate*c_v^+ c_u) / (# paths).
    # Four disjoint local splitters have no initial path division.
    d = len(arms)
    split = 4 if d == 2 else 1
    out = defaultdict(lambda: ZERO)
    for angles in product(range(4), repeat=d):
        ph = [roots[k] for k in angles]
        coeff = star(prod(ph))
        if mutation == "phase":
            coeff = mul(coeff, mul(ph[0], ph[0]))
        for choice in product(range(2), repeat=d):
            left = [a[b] for a, b in zip(arms, choice)]
            right = [a[1-b] for a, b in zip(arms, choice)]
            s, l = ordered(left)
            t, r = ordered(right)
            if not s*t:
                continue
            if mutation == "exchange":
                t = 1
            z = prod(star(p) if b else p for p, b in zip(ph, choice))
            out[l, r] = plus(out[l, r], scale(s*t, mul(coeff, z)))
    gain = split**d - int(mutation == "gain")
    fac = F(gain, 4**d * split**d)
    result = {k:scale(fac, z) for k, z in out.items() if z != ZERO}
    a, l = ordered([p[0] for p in arms])
    b, r = ordered([p[1] for p in arms])
    wanted = {(l, r):(a*b, 0)} if a*b else {}
    require(result == wanted, "exterior harmonic")
    return result

def optical_checks(mutation=""):
    # Test the rectangular isometry on a finite input set with untruncated
    # recoils. Integer path amplitudes here have common divisor sqrt(8).
    for q in (-2, 0, 1):
        for alpha, beta in product(roots, repeat=2):
            cols = []
            for k in range(-2, 3):
                col = defaultdict(lambda: ZERO)
                for label, move, z in (("A", q, alpha), ("B", -q, beta)):
                    for s in (-1, 1):
                        col[label,k,s] = plus(col[label,k,s], ONE)
                        key = (label,k-move,s)
                        col[key] = plus(col[key], scale(s,z))
                cols.append(col)
            for j, x in enumerate(cols):
                for k, y in enumerate(cols):
                    inner = total(mul(star(a), y.get(i, ZERO)) for i,a in x.items())
                    require(inner == (8*(j == k), 0), "path isometry")
    count = 0
    for p,r,q in product(range(-2,3), repeat=3):
        harmonic(((p,p+q),(r,r-q)), mutation)
        count += 1
    harmonic(((0,4),(1,5),(2,6),(3,7)), mutation)
    harmonic(((1,6),(0,4),(2,5),(3,7)), mutation)
    return count

def dicke(phases, n):
    """Unnormalized wavefunction. Pair i is created in order 2i,2i+1."""
    return {sum(3 << (2*i) for i in S):prod(phases[i] for i in S)
            for S in combinations(range(len(phases)), n)}

def annihilate(psi, modes):
    out = {}
    for b, amp in psi.items():
        s = 1
        for i in modes:
            bit = 1 << i
            if not (b & bit):
                break
            if (b & (bit-1)).bit_count() % 2:
                s = -s
            b ^= bit
        else:
            out[b] = scale(s,amp)
    return out

def inner(x,y):
    return total(mul(star(a), y.get(k,ZERO)) for k,a in x.items())

def addvec(out,x,weight):
    for b,a in x.items():
        out[b] = plus(out.get(b,ZERO), mul(weight,a))

def blocks_check(mutation=""):
    # Full pair matrix from CAR, independently of the phase formula.
    m,n = 4,2
    z = (ONE, I, (-1,0), (0,-1))
    psi = dicke(z,n)
    momenta = (1,-1,2,-2,3,-3,4,-4)
    pairs = list(combinations(range(2*m),2))
    N = comb(m,n)
    require(inner(psi,psi) == (N,0), "state norm")
    vec = {a:annihilate(psi,a) for a in pairs}
    row = {a:momenta[a[0]] for a in pairs}
    K = {a:sum(momenta[i] for i in a) for a in pairs}
    rho,c = F(n,m), F(n*(m-n),m*(m-1))
    g = {}
    for a,b in product(pairs,repeat=2):
        value = scale(F(1,N),inner(vec[b],vec[a]))
        if a == b:
            target = (rho if K[a]==0 else F(n*(n-1),m*(m-1)),0)
        elif K[a] == K[b] == 0:
            target = scale(c,mul(z[a[0]//2],star(z[b[0]//2])))
        else:
            target = ZERO
        require(target == value, "Fock block")
        g[a,b] = value
    shifts = range(-8,9)
    seen = Counter()
    for q in shifts:
        used, made = set(), set()
        for b in pairs:
            p,r = (momenta[i] for i in b)
            for a in pairs:
                i,j = (momenta[t] for t in a)
                if (i,j) != (p+q,r-q):
                    continue
                require(a not in made and b not in used,"partial permutation")
                made.add(a)
                used.add(b)
                seen[a,b] += 1
    for a,b in product(pairs,repeat=2):
        require(seen[a,b] == int(K[a]==K[b]), "shift coverage")
    # Apply each exact-mean mask, including normalization and Hermitization.
    for a,b in product(pairs,repeat=2):
        def entry(i,j):
            w = sum(int(row[i]-row[j]==q) for q in shifts)
            x = star(g[i,j]) if mutation=="transpose" else g[i,j]
            return scale(F(w*len(shifts),n*len(shifts))*seen[i,j], x)
        h = scale(F(1,2),plus(entry(a,b),star(entry(b,a))))
        require(h == scale(F(1,n),g[a,b]), "matrix convention")
    return len(pairs),len(set(K.values())),sum(seen.values())

def difference_check(mutation=""):
    # Integers only. The exhaustive difference count is the certificate.
    # No primality, irreducibility or primitive element assertion is needed.
    p = 1031
    D = p*p+p+1
    x,y,z = 1,0,0
    S = []
    for j in range(D):
        if z == 0:
            S.append(j)
        x,y,z = 3*z % p,(x+z) % p,y
    require(len(S) == p+1,"mask length")
    if mutation=="shift":
        S[-1] = (S[-1]+1) % D
    seen = bytearray(D)
    for u in S:
        for v in S:
            if u!=v:
                j = (u-v)%D
                require(seen[j]==0,"difference multiplicity")
                seen[j]=1
    require(seen.count(1)==D-1 and not seen[0],"difference multiplicity")
    # W=-L,...,L, N=2n. Every nonzero character sum has square modulus p.
    L = (D-1)//4
    n = L//2
    require(4*L+1<=D and L==2*n,"padding")
    E2 = F(D*D*p,4*n*n*len(S)**2)
    require(E2 < F(1,64),"mask error")
    # True normalized spectrum on zero and nonzero COM sectors.
    c = F(n*(L-n),L*(L-1))
    lead = F(1,L) + F(L-1,n)*c
    other = max((F(1,2)-c)/n,F(n-1,L*(L-1)))
    # For a coherent synthetic input, interval lower bounds after both
    # forward error and the inverse certificate are positive.
    require(lead-2*F(1,8)>F(1,4) and lead-other-4*F(1,8)>0,"certified gap")
    return D,len(S),L,n,E2,lead,other


def expansion_check(mutation=""):
    # Auxiliary G=(Z/4)^3, used only for a finite Fourier identity.
    G = list(product(range(4),repeat=3))
    V = len(G)
    def add(x,y,t=1):
        return tuple((a+t*b)%4 for a,b in zip(x,y))
    zero = (0,0,0)
    A = {zero,(1,0,0),(0,1,0),(1,2,0)}
    A |= {add(zero,x,-1) for x in A}
    B = {add(x,y) for x,y in product(A,repeat=2)}
    require((len(A),len(B))==(7,14),"ball ratio")
    @lru_cache(None)
    def cos(h,x):
        return (1,0,-1,0)[sum(a*b for a,b in zip(h,x))%4]
    def sums(h,S):
        return sum(cos(h,x) for x in S)
    numer = {h:sums(h,A)*sums(h,B) for h in G}
    f = {k:v for k,v in numer.items() if v}
    den = V*len(A)
    require(min(f.values())<0 and sum(map(abs,f.values()))**2<=2*den**2,
            "nontrivial Fourier test")
    def plateau(g):
        return F(sum(add(g,x) in B for x in A),len(A))
    for g in G:
        require(plateau(g)==F(sum(w*cos(h,g) for h,w in f.items()),den),
                "Fourier inversion")
    X = [x for x in product(range(-1,2),repeat=3)
         if x>tuple(-v for v in x)]
    m = len(X)
    n = m//2
    # Store twice the vector and  den^2 times its signed mass.
    terms = Counter()
    for a,u in f.items():
        terms[tuple(2*cos(a,x) for x in X)] += 2*u*den
        for b,v in f.items():
            h,k = add(a,b),add(a,b,-1)
            for s in (-1,1):
                z = tuple(cos(h,x)+s*cos(k,x) for x in X)
                terms[z] -= s*u*v
    pos,neg = Counter(),Counter()
    for z,w in terms.items():
        require(max(map(abs,z))<=2,"phase mean")
        (pos if w>=0 else neg)[z]+=abs(w)
    unit = den*den
    require(sum(pos.values())<=8*unit and sum(neg.values())+unit<=8*unit,
            "mixture mass")
    c = F(n*(m-n),m*(m-1))
    def kernel(t,i,j):
        return F(sum(w*z[i]*z[j] for z,w in t.items()),4*unit)
    edge,hidden = 0,0
    for i,j in combinations(range(m),2):
        d,s = add(X[i],X[j],-1),add(X[i],X[j])
        a,b = plateau(d),plateau(s)
        u,v = kernel(pos,i,j),kernel(neg,i,j)
        require(u-v==a+b-a*b,"reflected plateau")
        hi = c*(v+1)/8
        lo = c*u/8
        if mutation=="weight":
            hi = c*(v+F(3,4))/8
        if d in A or s in A:
            edge += 1
            require(hi==lo,"oracle equality")
        elif hi!=lo:
            hidden += 1
    require(hidden>0 and edge>0,"separating example")
    require((18*3)<2**6 and 2**6<2**8,"ball growth constants")
    return len(A),len(B),edge,hidden

def transfer(psi,m,reverse=False):
    """Unnormalized m A or m A^dagger applied by direct CAR."""
    out = {}
    for i,j in product(range(m),range(m,2*m)):
        if reverse:
            i,j=j,i
        for b,z in annihilate(psi,[2*j,2*j+1]).items():
            if b & (3 << (2*i)):
                continue
            # Insert the two adjacent modes in creation order.
            final = b | (3 << (2*i))
            out[final] = plus(out.get(final,ZERO),z)
    return out

def angle_check(mutation=""):
    m,n = 3,3
    M=2*m
    labels = [list(combinations(range(2*M),d)) for d in (1,2,3)]
    N=comb(M,n)
    data, second, a2 = [],[],[]
    for phase in (ONE,I):
        gram = Counter()
        J2 = 0
        A2 = ZERO
        for s in (1,-1):
            psi = dicke((ONE,)*m+(scale(s,phase),)*m,n)
            require(inner(psi,psi)==(N,0),"angular norm")
            for d,slots in enumerate(labels,1):
                vec=[annihilate(psi,a) for a in slots]
                for i,j in product(range(len(slots)),repeat=2):
                    a,b=inner(vec[i],vec[j])
                    if a or b:
                        gram[d,i,j,0]+=a
                        gram[d,i,j,1]+=b
            x,y=transfer(psi,m),transfer(psi,m,True)
            J2+=inner(x,x)[0]+inner(y,y)[0]-2*inner(y,x)[0]
            A2=plus(A2,inner(y,x))
        data.append(gram)
        second.append(F(J2,2*N*m*m*n*n))
        a2.append(scale(F(1,2*N*m*m*n*n),A2))
    require(data[0]==data[1],"complete equality through order three")
    terms = (m-1)**2 if mutation!="Pauli" else m*m
    u = F(terms*comb(M-4,n-2),n*n*N)
    require(a2==[(u,0),(-u,0)] and second[1]-second[0]==4*u,
            "chiral splitting")
    require(second[0]==F(2*m-n,n*(2*m-1)),"real fluctuation")
    return [len(s)**2 for s in labels],second,a2[0][0]

def overlap_check(mutation=""):
    # Check each ordered product b_i^+ b_j b_k^+ b_l on EVERY input
    # determinant of four slots, including unpaired fermions. Compare
    # bare fermionic operations with the local readout prescription.
    def car(b,word):
        sign=1
        for k,is_create in reversed(word):
            modes=(2*k,2*k+1) if is_create else (2*k+1,2*k)
            for a in reversed(modes):
                bit=1<<a
                if bool(b & bit)==is_create:
                    return None
                if (b & (bit-1)).bit_count()%2:
                    sign=-sign
                b ^= bit
        return b,sign

    def local(b,word):
        for k in range(4):
            w=[s for a,s in word if a==k]
            if not w:
                continue
            if any(i==j for i,j in zip(w,w[1:])):
                return None
            mask=3<<(2*k)
            start=0 if w[-1] else mask
            if mutation=="empty" and len(w)==2 and not w[0]:
                start=mask
            if b & mask != start:
                return None
            b=(b & ~mask) | (mask if w[0] else 0)
        return b,1

    count=0
    for a in product(range(4),repeat=4):
        word=list(zip(a,(True,False,True,False)))
        for b in range(256):
            require(car(b,word)==local(b,word),"local pair reduction")
            count+=1
    # Overlapping real templates X=(1,1,1,1)/2, Y=(1,1,-1,-1)/2.
    # H_ij=i(Y_i X_j-X_i Y_j).
    y=(1,1,-1,-1)
    H={(i,j):(0,F(y[i]-y[j],4)) for i,j in product(range(4),repeat=2)}
    require(sum(z[1]**2 for z in H.values())==2,"helicity norm")
    mass=sum(abs(z[1]) for z in H.values())
    psi=dicke((ONE,I,(-1,0),I),2)
    Jpsi={}
    for (i,j),c in H.items():
        for b,amp in psi.items():
            t=car(b,[(i,True),(j,False)])
            if t:
                dest,sign=t
                Jpsi[dest]=plus(Jpsi.get(dest,ZERO),scale(sign,mul(c,amp)))
    est=ZERO
    for (i,j),u in H.items():
        for (k,l),v in H.items():
            uv=mul(u,v)
            if uv==ZERO:
                continue
            prob=abs(u[1])*abs(v[1])/mass**2
            coeff=scale(mass**2*prob/abs(uv[0]),uv)
            for b,amp in psi.items():
                t=local(b,[(i,True),(j,False),(k,True),(l,False)])
                if t:
                    dest,_=t
                    est=plus(est,prod((coeff,amp,star(psi.get(dest,ZERO)))))
    require(est==inner(Jpsi,Jpsi) and est[0]>0,"weighted helicity")
    return count, F(est[0],4*len(psi))

def composite_check(mutation=""):
    # Exact projected product over four opposite-momentum slots, including
    # a relative phase, and explicit action of the composite annihilator.
    v=(ONE,(0,2),(-2,0),(0,-1))
    t=sum(mul(z,star(z))[0] for z in v)
    n=2
    psi=dicke(v,n)
    bpsi={}
    for i,z in enumerate(v):
        addvec(bpsi,annihilate(psi,[2*i,2*i+1]),star(z))
    ratio = F(inner(bpsi,bpsi)[0],t*n*inner(psi,psi)[0])
    low = 1-F((n-1)*max(mul(z,star(z))[0] for z in v),t)
    require(low<=ratio<=1,"composite bound")
    prev=dicke(v,n-1)
    amp2=F(mul(inner(prev,bpsi),inner(bpsi,prev))[0],
           n*t*inner(psi,psi)[0]*inner(prev,prev)[0])
    require(amp2>=low and amp2<=ratio,"projected overlap")
    # Independent two-block PSD completion saturating the tail inequality.
    a,b=F(9,25),F(4,25)
    cross=F(6,25)
    bound=b if mutation=="tail" else (b+F(1,25)*13)/2
    require(a*b==cross*cross and bound*(bound-b)>=cross*cross,"tail norm")
    return low,amp2,ratio

def shot_check(mutation=""):
    # log(x)=2 atanh((x-1)/(x+1)), with a geometric remainder after
    # range reduction into [1,2]. All inequalities use exact fractions.
    def bounds(x):
        u = (x-1)/(x+1)
        require(0<=u<=F(1,3),"log reduction")
        p = 12
        lower = 2*sum(u**(2*k+1)/(2*k+1) for k in range(p))
        return lower,lower+2*u**(2*p+1)/((2*p+1)*(1-u*u))
    m,n,D,mu=2000,500,4000,1000
    eps,delta=F(1,10),F(1,20)
    B=F(16*D,n)
    var=64*F(D,n)**2*F(mu,D)
    x=2*comb(m,2)/delta
    e=0
    while x>2:
        x/=2
        e+=1
    lo,hi=bounds(x)
    a,b=bounds(F(2))
    factor=2*(var+2*B*eps/3)/eps**2
    count=3757810-int(mutation=="round")
    require(count-1<factor*(lo+e*a)<factor*(hi+e*b)<count,"shot ceiling")
    # log(2/delta) = 5 log(2) + log(5/4).
    u,v=bounds(F(5,4))
    factor=2*2**2/eps**2
    require(2951<factor*(5*a+u)<factor*(5*b+v)<2952,"single channel")
    require(1533<512*(4*a+u)<512*(4*b+v)<1534,"helicity sign test")
    return count,2952,1534

def main():
    print("PC-008935 | exact synthetic checks | no experimental data")
    trials = optical_checks()
    print("PASS path isometry, exterior phase filters:",trials,"two-port cases + 2 four-port cases")
    size,sectors,covered=blocks_check()
    print(f"PASS 8 input modes: {size} pair labels, {sectors} sectors, {covered} ordered within-sector entries")
    print("PASS matrix, channel and sign-test shot bounds, rational log enclosures:",shot_check())
    D,t,L,n,e2,a,b=difference_check()
    print(f"PASS difference mask: D={D}, shifts={t}, W=[-{L},{L}], n={n}")
    print(f"PASS every nonzero difference once; error^2 <= {e2} < 1/64")
    print(f"PASS synthetic spectral benchmark: lead={a}, runner-up={b}, certified lead>1/4, gap>0")
    u,v,r,s=expansion_check()
    print(f"PASS reflected Fourier construction: balls={u},{v}, matched edges={r}, unequal hidden edges={s}")
    k,w,f=angle_check()
    print(f"PASS angular mixtures: {k} complex entries equal at orders 1,2,3; Re<A^2>/n^2 = +/-{f}")
    print(f"PASS <J^2>/n^2 real={w[0]}, chiral={w[1]}, difference={w[1]-w[0]}")
    count,hel=overlap_check()
    print(f"PASS {count} local reductions and overlapping-template <J^2>/n^2={hel}")
    l,h,q=composite_check()
    print(f"PASS composite projection: {l} <= {h} <= {q} <= 1; sharp PSD tail example")
    controls = [
        (optical_checks,"phase","exterior harmonic"),
        (optical_checks,"gain","exterior harmonic"),
        (optical_checks,"exchange","exterior harmonic"),
        (blocks_check,"transpose","matrix convention"),
        (shot_check,"round","shot ceiling"),
        (difference_check,"shift","difference multiplicity"),
        (expansion_check,"weight","oracle equality"),
        (angle_check,"Pauli","chiral splitting"),
        (overlap_check,"empty","local pair reduction"),
        (composite_check,"tail","tail norm"),
    ]
    for check,name,tag in controls:
        try:
            check(name)
        except Failed as exc:
            require(str(exc)==tag,"wrong rejection reason for "+name)
            print("REJECT",name,"|",tag)
        else:
            raise Failed("mutation escaped: "+name)
    print(f"PASS all checks and {len(controls)} negative controls")

if __name__=="__main__":
    main()
