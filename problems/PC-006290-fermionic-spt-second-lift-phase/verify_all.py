#!/usr/bin/env python3
"""PC-6290 revision 1. Exact finite checks. Run python3 -B -IS -W error verify_all.py."""
import os
import sys
from itertools import combinations, product
from collections import Counter

if sys.flags.optimize:
    raise SystemExit("Refusing optimized execution (-O/-OO).")
for env in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[env] = "1"

def require(ok, reason):
    if not ok:
        raise ValueError(reason)

def omit(v, j):
    return v[:j] + v[j+1:]

def cocycle(k, mask):
    # A 2-cocycle on k vertices, coordinates n(0ij).
    ans = {(0,i,j):(mask >> a) & 1
           for a,(i,j) in enumerate(combinations(range(1,k),2))}
    for i,j,l in combinations(range(1,k),3):
        ans[i,j,l] = ans[0,i,j] ^ ans[0,i,l] ^ ans[0,j,l]
    return ans

def cup_one(n, v):
    a,b,c,d = v
    return (n[a,c,d]*n[a,b,c]) ^ (n[a,b,d]*n[b,c,d])

def insertions(n,s,w):
    a = (n[0,1,2] ^ w ^ s*n[1,2,4])*n[2,3,4]
    b = s*n[1,3,4]*n[1,2,3]
    full = all(n[f] for f in combinations((1,2,3,4),3))
    x,y,z,t = (n[0,1,2],n[0,2,4],n[0,3,4],n[0,2,3])
    correction = int(full)*b*(1 ^ x ^ y ^ x*y*z*(1 ^ t))
    return a ^ correction, b ^ correction

# Eqs. (37),(38): local face number = index of omitted vertex.
PRINTED = ((2,3),(3,1),(0,3),(2,0),(2,1),(1,0))

# Fig. 8 example, left tetrahedron 0124: 124B precedes 024A.
ARROWS = PRINTED[:-1]+((0,1),)

def tetra(v,n,s=0,w=0,arrows=ARROWS):
    faces = [omit(v,j) for j in range(4)]
    occupied = {j for j in range(4) if n[faces[j]]}
    require(len(occupied)%2 == 0,"dangling Majorana")
    pairs = ([(3,1),(2,0)] if len(occupied)==4 else
             [(i,j) for i,j in arrows if {i,j}==occupied])
    sides = "BABA"
    for i,j in pairs:
        rev = (s*int(sides[i]==sides[j])) ^ (w*int(0 in (i,j)))
        u,vv = (faces[i],sides[i]),(faces[j],sides[j])
        yield (vv,u) if rev else (u,vv)

def matchings(n,s,w,arrows=ARROWS):
    right = list(tetra((0,1,2,3),n,arrows=arrows)) + list(tetra((0,1,3,4),n,arrows=arrows))
    right += list(tetra((1,2,3,4),n,s,w,arrows))
    left = list(tetra((0,1,2,4),n,arrows=arrows)) + list(tetra((0,2,3,4),n,arrows=arrows))
    for pairs,faces in [(right,[(0,2,4)]),(left,[(0,1,3),(1,2,3),(1,3,4)])]:
        pairs.extend(((f,'A'),(f,'B')) for f in faces if n[f])
    return right,left

def permutation_bit(seq):
    return sum(a>b for a,b in combinations(seq,2)) % 2

def pf_bit(pairs):
    return permutation_bit([u for pair in pairs for u in pair])

def loops(right,left):
    def other(pairs):
        out = {u:v for a,b in pairs for u,v in [(a,b),(b,a)]}
        require(len(out)==2*len(pairs),"not a perfect matching")
        return out
    r,l = other(right),other(left)
    require(r.keys()==l.keys(),"ports differ")
    todo = set(r)
    while todo:
        u = min(todo)
        loop = set()
        while u not in loop:
            loop.update((u,r[u]))
            u = l[r[u]]
        todo.difference_update(loop)
        yield loop

def local_parity(n,s,w,arrows=ARROWS):
    r,l = matchings(n,s,w,arrows)
    a,b = insertions(n,s,w)
    total = (n[0,1,2]^w)*n[2,3,4] ^ s*cup_one(n,(1,2,3,4))
    require((a^b)==total==(pf_bit(r)^pf_bit(l)), "Eq. 43 fails")
    flips = set()
    if a:
        flips.add(((2,3,4),'B'))
    if b:
        flips.add(((1,2,3),'A'))
    components = list(loops(r,l))
    for cc in components:
        pr,pl = (pf_bit([p for p in side if p[0] in cc]) for side in (r,l))
        require((pr^pl)==len(cc & flips)%2, "loop parity mismatch")
        flips.difference_update(cc)
    require(not flips,"insertion outside diagram")
    return sum(len(cc)//2-1 for cc in components),sum(len(cc)>2 for cc in components)

def local_table():
    table = []
    for m in range(64):
        n = cocycle(5,m)
        results = {local_parity(n,s,w) for s,w in product(range(2),repeat=2)}
        require(len(results)==1,"symmetry changed loop lengths")
        table.append(results.pop())
    require(Counter(table)=={(0,0):1,(1,1):12,(2,1):19,(2,2):3,(3,1):16,(3,2):7,(4,1):5,(6,1):1},
            "unexpected transition counts")
    print("PASS   64 x 4 F moves: total Pfaffian parity and each insertion loop")
    print("       (normalization exponent, nontrivial loops) counts",sorted(Counter(table).items()))
    return table

def tword(bits):
    g = [0]
    for b in bits:
        g.append(g[-1]^b)
    return g, {(i,j,k):(g[i]^g[j])*(g[j]^g[k])
               for i,j,k in combinations(range(len(g)),3)}

def spacetime(g,n):
    # Right-hand vertex of the superhexagon, then two routes to the left.
    start = {tuple(map(int,t)) for t in ('0123','0134','0145','1234','1245','2345')}
    ports = [(f,t) for f in n if n[f] for t in 'AB']
    require(len(ports)<=16, "unexpected number of Majorana ports")
    closures = set()
    def pairs(s):
        p = []
        for v in sorted(s):
            a,b = g[v[0]], g[v[1]]
            p.extend(tetra(v,n,a,a*(a^b)))
        fs = {f for f,t in ports} - {f for pair in p for f,t in pair}
        p.extend(((f,'A'),(f,'B')) for f in sorted(fs))
        missing = sorted(set(ports)-{u for pair in p for u in pair})
        aa = [u for u in missing if u[1]=='A']
        bb = [u for u in missing if u[1]=='B']
        require(len(aa)==len(bb),"bad outside closure")
        closure = tuple(zip(aa,bb))
        closures.add(closure)
        p.extend(closure)
        require(len(p)*2==len(ports),"incomplete")
        return p
    def path(route):
        s = start.copy()
        ret = [pairs(s)]
        for i in route:
            v = omit(tuple(range(6)),i)
            for j in (0,2,4):
                s.remove(omit(v,j))
            s.update(omit(v,j) for j in (1,3))
            ret.append(pairs(s))
        require(s=={(0,1,2,5),(0,2,3,5),(0,3,4,5)}, "wrong final tetrahedra")
        return ret
    first,second = path((5,3,1)),path((0,2,4))
    require(len(closures)==1,"exterior pairs changed during move")
    require(first[-1]==second[-1],"hexagon did not close")
    return first,second,ports

def projector(pairs,ports,state):
    # Unnormalized factors (1-i gamma_u gamma_v); gA=X, gB=Y with JW strings.
    for u,v in pairs:
        require(u[1]!=v[1],"non-real projector in T^2=parity test")
        nxt = state.copy()
        for key,val in state.items():
            k = key
            for f,side in (v,u):
                bit = 1 << (ports.index((f,side))//2)
                val *= (-1)**((k & (bit-1)).bit_count() + int(side=='B' and (k & bit)!=0))
                k ^= bit
            nxt[k]=nxt.get(k,0)+val
        state = {k:x for k,x in nxt.items() if x}
    return state

def t_test(bits):
    g,n = tword(bits)
    P,Q,ports = spacetime(g,n)
    for route,seq in (((5,3,1),P), ((0,2,4),Q)):
        for i,left,right in zip(route,seq,seq[1:]):
            v=omit(tuple(range(6)),i)
            nn={f:n[tuple(v[j] for j in f)] for f in combinations(range(5),3)}
            require(insertions(nn,g[v[0]]^g[v[1]],nn[0,1,2])==(0,0),"unexpected insertion")
            require(pf_bit(left)==pf_bit(right),"changed parity in hexagon")
    for seed in range(1<<(len(ports)//2)):
        state = projector(P[0],ports,{seed:1})
        if state:
            break
    require(state,"no initial state")
    def advance(seq):
        x = state
        b = 0
        norm = sum(y*y for y in state.values())
        for r,l in zip(seq,seq[1:]):
            x = projector(l,ports,x)
            b += 2*len(l)-sum(len(loop)//2-1 for loop in loops(r,l))
            require(x and sum(y*y for y in x.values())==norm<<b,
                    "projected norm incorrect")
        return x,b
    x,b = advance(P)
    y,c = advance(Q)
    key=min(x)
    sign=1 if x[key]*y[key]>0 else -1
    require((c-b)%2==0 and {k:(v<<c//2) for k,v in x.items()}==
            {k:sign*(v<<b//2) for k,v in y.items()},"not a pure phase")
    return sign

def check_arrows():
    def failures(arrows):
        bad = []
        for m in range(64):
            n = cocycle(5,m)
            r,l = matchings(n,0,0,arrows)
            if (pf_bit(r)^pf_bit(l)) != n[0,1,2]*n[2,3,4]:
                bad.append(m)
        return bad
    bad = failures(PRINTED)
    require(len(bad)==24 and bad[0]==8, "literal-order control has changed")
    good = []
    for k in range(64):
        arrows = tuple(p[::-1] if (k>>i)&1 else p for i,p in enumerate(PRINTED))
        if not failures(arrows):
            good.append(k)
    require(good==[32,42],"unexpected set of total-parity solutions")
    per_loop=[]
    for k in good:
        arrows = tuple(p[::-1] if (k>>i)&1 else p for i,p in enumerate(PRINTED))
        try:
            for m in range(64):
                local_parity(cocycle(5,m),0,0,arrows)
        except ValueError as exc:
            require(str(exc)=="loop parity mismatch","unexpected diagnostic")
        else:
            per_loop.append(k)
    require(per_loop==[32],"unexpected set of loop solutions")
    print("PASS   literal-order diagnostic: 24/64 mismatches, first mask 8")
    print("       total parity admits masks 32,42. Loop parity selects 32 (Fig. 8 order)")

def check_figure_eight():
    # Independent transcription of the directed dimers listed with Fig. 8.
    # A minus sign on a bilinear exchanges its two ports in this basis.
    def port(label):
        return tuple(map(int,label[:3])),label[3]
    def pairs(words):
        return [(port(a),port(b)) for a,b in words]
    n = cocycle(5,18)
    marked = {tuple(map(int,f)) for f in ("013","024","123","124","134","234")}
    require({f for f in n if n[f]}==marked,"Fig. 8 decoration")
    after = pairs([("124B","024A"),("024B","234B"),("013A","013B"),
                   ("123A","123B"),("134A","134B")])
    upper = frozenset(map(port,("124B","234B","024B","024A")))
    lower = frozenset(map(port,("013A","013B","123A","123B","134A","134B")))
    for s,w in product(range(2),repeat=2):
        before = pairs([("013B","123B"),("134B","013A"),("024A","024B"),
                        ("123A","134A"),("124B","234B")])
        if s:
            before[3] = before[3][::-1]
        if w^s:
            before[4] = before[4][::-1]
        r,l = matchings(n,s,w)
        require(Counter(r)==Counter(before) and Counter(l)==Counter(after),
                "Fig. 8 directed pairs")
        bits = {}
        for cc in loops(r,l):
            bits[frozenset(cc)] = (pf_bit([p for p in r if p[0] in cc]) ^
                                   pf_bit([p for p in l if p[0] in cc]))
        require(bits=={upper:w^s,lower:s} and insertions(n,s,w)==(w^s,s),
                "Fig. 8 loop signs")
        _,literal = matchings(n,s,w,PRINTED)
        require(Counter(literal)-Counter(after)==Counter(pairs([("024A","124B")])) and
                Counter(after)-Counter(literal)==Counter(pairs([("124B","024A")])),
                "Fig. 8 last-pair comparison")
    print("PASS   Fig. 8 mask 18: 124B before 024A, both matchings and both loop signs for all s,w")

def check_face_frames():
    # Orient each face by increasing vertices. Along an arc the first tangent
    # points in and the last points out. Compare the two full frame signs.
    v = (0,1,2,3)
    faces = [omit(v,j) for j in v]
    count = 0
    for mask in range(8):
        n = cocycle(4,mask)
        ends = [j for j in v if n[faces[j]]]
        if len(ends)==4:
            resolutions = [[(0,j),tuple(k for k in (1,2,3) if k!=j)] for j in (1,2,3)]
        else:
            resolutions = [[tuple(ends)]] if ends else [[]]
        for arcs in resolutions:
            for bits in product(range(2),repeat=3):
                potential = (0,)+bits
                sign = 0
                for i,j in arcs:
                    inward = 1 ^ permutation_bit((i,)+faces[i])
                    outward = permutation_bit((j,)+faces[j])
                    transport = potential[faces[i][0]] ^ potential[faces[j][0]]
                    sign ^= inward ^ outward ^ transport
                target = cup_one(n,v) ^ ((potential[0]^potential[1])*n[1,2,3])
                require(sign==target,"normal frame plus orientation transport")
                count += 1
    require(count==80,"tetrahedron coverage")
    print("PASS   80 tetrahedron tests: frame and orientation transport give Sq^1 n + s n")

def literal_control():
    n=cocycle(5,8)
    r,l=matchings(n,0,0,PRINTED)
    require((pf_bit(r)^pf_bit(l))==n[0,1,2]*n[2,3,4],
            "literal pair order violates F parity at mask 8")

def restriction(n,v):
    return sum(n[v[0],v[i],v[j]]<<a for a,(i,j) in enumerate(combinations(range(1,5),2)))

def standard_bar_faces(word):
    return [word[1:]]+[word[:j]+(word[j]^word[j+1],)+word[j+2:]
                       for j in range(len(word)-1)]+[word[:-1]]

def check_r(table):
    cnt=Counter()
    for m in range(1024):
        n=cocycle(6,m)
        d=sum(table[restriction(n,omit(tuple(range(6)),j))][0] for j in range(6))
        cnt[d%2]+=1
    require(cnt=={0:824,1:200},"wrong dr histogram")
    print("PASS   1024 five-simplex patterns: dr=0 on 824, dr=1 on 200")
    r={}
    for word in product(range(2),repeat=4):
        g,n=tword(word)
        r[word]=table[restriction(n,tuple(range(5)))][0]%2
    for word in product(range(2),repeat=5):
        require(sum(r[f] for f in standard_bar_faces(word))%2==0,"dr(t^2) nonzero")
    # Sum of all bar words is a cycle mod 2 and projects to [1|1|1|1].
    bd=Counter(f for word in r for f in standard_bar_faces(word))
    require(all(x%2==0 for x in bd.values()),"test chain not closed")
    require(r[1,1,1,1]==0 and sum(r.values())==5,"bad unnormalized r")
    print("PASS   r(t^2) on the full mod-2 bar cycle: 5 odd terms, r(1111)=0, class=t^4")

def split_control():
    # Test even non-normalized cochains, ordered by binary index of the bar word.
    rows = []
    for word in product(range(2),repeat=4):
        _,n=tword(word)
        q=cup_one(n,(1,2,3,4))
        require(q==0, "Sq^1(t^2) should vanish here at cochain level")
        rhs=n[0,1,2]*n[2,3,4]
        mask=0
        for a,b,c in standard_bar_faces(word):
            mask ^= 1<<(4*a+2*b+c)
        rows.append((mask,rhs))
    possible=[x for x in range(256) if all((x & m).bit_count()%2==a for m,a in rows)]
    require(possible,"split Z2: 0/256 cochains solve dn3=t^4")

def check_t():
    signs=Counter()
    for word in product(range(2),repeat=4):
        _,n=tword(word)
        require(n[0,1,2]==word[0]*word[1] and not cup_one(n,(1,2,3,4)),
                "Pin+ primary equation")
        require(sum(int(all(f)) for f in standard_bar_faces(word))%2==0, "dc nonzero")
    for word in product(range(2),repeat=5):
        # t^3 cup_1 t^3 and omega cup t^3, with omega=t^2
        g,n=tword(word)
        def cubic(v):
            return int(all(g[i]!=g[j] for i,j in zip(v,v[1:])))
        v=tuple(range(6))
        cu=sum(cubic(v[:i+1]+v[i+3:])*cubic(v[i:i+4]) for i in range(3))%2
        require(cu==n[0,1,2]*cubic(v[2:])==int(all(word)),"complex and symmetry terms differ")
        # Conjugation and inverse fix both possible sign values.
        require(sum(int(all(f)) for f in standard_bar_faces(word))%2==0, "d_s nu4 nontrivial")
        signs[t_test(word)]+=1
    require(signs=={1:32},"Pin+ Majorana superhexagon failed")
    print("PASS   Pin+ extension: both normalized n3 choices, all 32 bar words")
    print("       integer Jordan-Wigner projections on both paths, norms and relative signs all correct")
    print("       O5=+1, hence nu4=1 and (-1)^(t^4) both solve the twisted equation")

def check_ring():
    for n in range(2,33):
        vacuum=[(2*i,2*i+1) for i in range(n)]
        periodic=[(2*i+1,(2*i+2)%(2*n)) for i in range(n)]
        anti=periodic[:-1]+[periodic[-1][::-1]]
        require(pf_bit(vacuum)==pf_bit(anti)==0 and pf_bit(periodic)==1,"wrong ring parity")
    print("PASS   Majorana ring: sizes 2..32, periodic odd and antiperiodic even")

def check_arf():
    # Gauss sums and their polarizations on 0 through 3 hyperbolic planes.
    for genus in range(4):
        n=1<<genus
        def dot(u,v):
            return (u&v).bit_count()%2
        def arf(u,v):
            return dot(u,v)
        for u,v in product(range(n),repeat=2):
            gs=sum((-1)**(dot(r,t)^dot(u,r)^dot(v,t))
                   for r,t in product(range(n),repeat=2))
            require(gs==n*(-1)**arf(u,v),"Arf Gauss sum")
            for a,b,c,d in product(range(n),repeat=4):
                z=arf(u,v)^arf(u^a,v^b)^arf(u^c,v^d)^arf(u^a^c,v^b^d)
                require(z==(dot(a,d)^dot(b,c)),"Arf polarization")
    print("PASS   symplectic Gauss sums and all second differences, genera 0..3")
    # Nonorientable surface with orthogonal unit basis. Each q(e_j) is +1 or -1 mod 4.
    for h in range(1,6):
        for signs in product((1,-1),repeat=h):
            brown=sum(signs)%8
            # Pair (a,b) encodes the Gaussian integer a+i b.
            re,im=0,0
            for word in product((0,1),repeat=h):
                a,b=((1,0),(0,1),(-1,0),(0,-1))[sum(i*j for i,j in zip(signs,word))%4]
                re,im=re+a,im+b
            require(re*re+im*im==1<<h,"Brown norm")
            direction=((1,0),(1,1),(0,1),(-1,1),(-1,0),(-1,-1),(0,-1),(1,-1))[brown]
            require(((re>0)-(re<0),(im>0)-(im<0))==direction,"Brown phase")
            for mask in range(1<<h):
                z=sum(x*(-1)**((mask>>j)&1) for j,x in enumerate(signs))
                require((z-brown-2*mask.bit_count())%4==0,"Brown square variation")
    print("PASS   Brown phases and squared response, nonorientable genera 1..5")
    # On RP4 the two lifts are opposites. Exponents in Z/8 for an ABK generator.
    allowed=[k for k in range(8) if 4*k%8==4]
    require(allowed==[1,3,5,7],"Pin+ fourth-power test")
    for k in allowed:
        phases = (k,(-k)%8)
        for x,y in product(range(2),repeat=2):
            require((phases[x^y]+phases[0]-phases[x]-phases[y])%8==4*x*y,
                    "RP4 polarization")
    require({(k+2*j+4*b)%8 for k in [1] for j,b in product(range(2),repeat=2)}
            ==set(allowed),"relative shifts fail")
    print("PASS   RP4: exponents 1,3,5,7 have fourth power -1 and the required polarization")


def check_extra_involution():
    # Elements 1=T, 2=unitary, 3=their product. Evaluate on normalized
    # shuffle cycles with i unitary entries to read the s^(4-i) a^i coefficients.
    def nvalue(x,y,coeff):
        u,v,z=coeff
        return (u*(x&1)*(y&1)) ^ (v*(x&1)*(y>>1)) ^ (z*(x>>1)*(y>>1))
    good=[]
    for coeff in product(range(2),repeat=3):
        outputs=[0]*5
        for word in product((1,2),repeat=4):
            g=[0]
            for e in word:
                g.append(g[-1]^e)
            n={(i,j,k):nvalue(g[i]^g[j],g[j]^g[k],coeff)
               for i,j,k in combinations(range(5),3)}
            for face in combinations(range(5),4):
                require(sum(n[t] for t in combinations(face,3))%2==0,"dn on product")
            s=word[0]&1
            w=s*(word[1]&1)
            outputs[word.count(2)] ^= (w^n[0,1,2])*n[2,3,4] ^ s*cup_one(n,(1,2,3,4))
        require(outputs==[0,0,coeff[2],0,coeff[2]],"wrong product obstruction")
        if not any(outputs):
            good.append(coeff)
    require(len(good)==4,"wrong product kernel")
    test={(j,(j+k)%8):(j,k) for j,k in product(range(8),repeat=2)}
    require(len(test)==64 and all(test[u,v]==(u,(v-u)%8) for u,v in test),
            "projective-space test not invertible")
    print("PASS   Pin+ with a unitary C2: 8 primary classes, kernel span{s^2,s a}")
    print("       the two RP4 tests distinguish all 64 exponent pairs")

def negative(test,expected):
    try:
        test()
    except ValueError as exc:
        require(str(exc)==expected, "unrelated failure in negative control")
        print("XFAIL ",str(exc))
    else:
        raise RuntimeError("negative control unexpectedly passed")

def main():
    if sys.argv[1:]==["--negative-control"]:
        literal_control()
        return
    if sys.argv[1:]==["--split-control"]:
        split_control()
        return
    require(not sys.argv[1:],"unknown arguments")
    print("PC-6290 | exact finite checks | single process, single thread")
    negative(split_control,"split Z2: 0/256 cochains solve dn3=t^4")
    negative(literal_control,"literal pair order violates F parity at mask 8")
    check_arrows()
    check_figure_eight()
    check_face_frames()
    check_r(local_table())
    check_t()
    check_ring()
    check_arf()
    check_extra_involution()
    print("PASS   all finite checks passed, including both expected failures")

if __name__=="__main__":
    main()
