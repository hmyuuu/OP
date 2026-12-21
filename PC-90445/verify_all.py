#!/usr/bin/env python3
"""Exact, deterministic finite tests. Run with python3 -I -S -B -W error verify_all.py."""
import sys

if sys.flags.optimize:
    raise SystemExit("Refusing optimized execution. Run without -O or -OO.")


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def reject(label, test):
    try:
        test()
    except ArithmeticError as error:
        print(f"negative control ({label}) rejected: {error}")
    else:
        raise RuntimeError(f"negative control survived: {label}")


def bits(x):
    while x:
        bit = x & -x
        yield bit.bit_length() - 1
        x ^= bit


def xor(items):
    out = 0
    for a in items:
        out ^= a
    return out


def unit(n):
    return [1 << i for i in range(n)]


def apply(rows, values):
    return [xor(values[j] for j in bits(row)) for row in rows]


def transpose(rows, width):
    result = [0] * width
    for i, row in enumerate(rows):
        for j in bits(row):
            result[j] |= 1 << i
    return result


def pivots(rows):
    basis = {}
    for a in rows:
        while a:
            j = a.bit_length() - 1
            if j not in basis:
                basis[j] = a
                break
            a ^= basis[j]
    return basis


def inverse(rows):
    n = len(rows)
    a = [r | (1 << (i+n)) for i, r in enumerate(rows)]
    for i in range(n):
        j = next((j for j in range(i,n) if a[j] >> i & 1), None)
        require(j is not None, "singular matrix")
        a[i], a[j] = a[j], a[i]
        for k in range(n):
            if k != i and a[k] >> i & 1:
                a[k] ^= a[i]
    return [r >> n for r in a]


def multiply(a, b):
    return xor(a << j for j in bits(b))


def remainder(a, modulus):
    while a.bit_length() >= modulus.bit_length():
        a ^= modulus << (a.bit_length()-modulus.bit_length())
    return a


def reverse(a, n):
    return sum(1 << (n-1-i) for i in bits(a))


def times4(a,b):
    return remainder(multiply(a,b), 7)


def toom(a,b):
    # Equal power-of-three lengths, with coefficients in GF(4).
    if len(a) == 1:
        return [times4(a[0], b[0])]
    n = len(a)//3

    def evaluate(v, point):
        if point == 4:
            return v[2*n:]
        return [v[i] ^ times4(point,v[i+n] ^ times4(point,v[i+2*n]))
                for i in range(n)]

    products = [toom(evaluate(a,t), evaluate(b,t)) for t in range(5)]
    out = [0]*(6*n-1)
    for j, row in enumerate(zip(*products)):
        # Subtract the X^4 term, then use 1+(X+t)^3 for interpolation.
        out[4*n+j] ^= row[4]
        for t in range(4):
            v = row[t] ^ times4(row[4], t)  # t^4=t
            t2 = times4(t,t)
            for i, c in enumerate((1 ^ times4(t2,t), t2, t, 1)):
                out[n*i+j] ^= times4(c,v)
    return out


def binary_product(a,b):
    n = 1
    while n < max(a.bit_length(), b.bit_length()):
        n *= 3
    ab = toom([(a>>i)&1 for i in range(n)], [(b>>i)&1 for i in range(n)])
    require(max(ab) <= 1, "nonbinary product")
    return sum(x << i for i,x in enumerate(ab))


def test_reciprocal():
    total = 0
    for s,M in ((3,11), (4,19), (5,37), (8,283)):
        require(M.bit_length() == s+1, "bad modulus")
        mask = (1<<s)-1
        rev = reverse(M,s+1)
        inv = 1
        for j in range(1,s):
            inv ^= multiply(rev,inv) & (1<<j)
        require(multiply(rev,inv)&mask == 1, "reciprocal")
        for a in range(1<<s):
            for b in unit(s):
                P = binary_product(a,b)
                q = reverse(binary_product(reverse(P,2*s),inv)&mask, s)
                actual = P ^ binary_product(q,M)
                require(actual == remainder(multiply(a,b),M), "fixed product")
                total += 1
    print(f"Toom-3 and reversed-quotient reduction: {total} fixed-multiplier basis tests")


def gf(a,b,s):
    return remainder(multiply(a,b), {1:3,2:7,3:11,4:19,5:37}[s])


def normalized(j,x,s):
    def p(y):
        v = 1
        for a in range(1<<j):
            v = gf(v,y^a,s)
        return v

    return next(t for t in range(1<<s) if gf(t,p(1<<j),s) == p(x))


def fft(v, s, offset=0):
    if len(v)==1:
        return v
    n = len(v)//2
    c = normalized(n.bit_length()-1,offset,s)
    left = [a ^ gf(c,b,s) for a,b in zip(v,v[n:])]
    right = [a ^ b for a,b in zip(left,v[n:])]
    return fft(left,s,offset) + fft(right,s,offset+n)


def test_fft():
    for s in range(1,6):
        q = 1<<s
        for k in range(q):
            coeff = [int(i==k) for i in range(q)]
            actual = fft(coeff,s)
            for y in range(q):
                v = 1
                for j in bits(k):
                    v = gf(v,normalized(j,y,s),s)
                require(actual[y] == v, "additive transform")
    print("additive FFT: every degree-ordered basis element over GF(2^s), s=1..5")


def subset_table(a, d, upper=False):
    a = a[:]
    for b in unit(d):
        for i in range(1<<d):
            if bool(i&b) != upper:
                a[i] ^= a[i^b]
    return a


def shared_map(u, v, r):
    s = (u-1).bit_length()
    b0 = (v+u*s-1)//(u*s)
    t = r*s*b0
    columns = []
    for col in range(t):
        symbol, i = divmod(col,r*s)
        poly = [0]*(1<<s)
        poly[i//s] = 1<<(i%s)
        vals = fft(poly,s)
        columns.append(sum(((vals[j%u] >> ((j//u)%s))&1) << j
                           for j in range(v) if j//(u*s) == symbol))
    return transpose(columns,v),t


def solve_subset(C, t, f, target):
    # Each f entry is a symbolic parity of all original inputs.
    rows = [(C[j], f[j]) for j in target]
    sol = [0]*t
    chosen = []
    for j in range(t):
        k = len(chosen)
        i = next((i for i in range(k,len(rows)) if rows[i][0]>>j & 1),None)
        if i is None:
            continue
        rows[i],rows[k] = rows[k],rows[i]
        a,b = rows[k]
        for i,(x,y) in enumerate(rows):
            if i != k and x>>j & 1:
                rows[i] = (x^a,y^b)
        chosen.append(j)
    require(len(chosen)==len(rows), "failed interpolation rank")
    for j,(_,v) in zip(chosen,rows):
        sol[j] = v
    return sol


def evaluation(coeff, d, k, depth, stats):
    # Scaled toy thresholds let both recombination and early stops occur.
    if d < 7 or k <= 0:
        return subset_table(coeff,d)
    w = 5 if d>=10 else 4
    u = d-w
    out = [0]*(1<<d)
    for i in range(w+1):
        r = k-i
        if r<0:
            continue
        group = [j for j in range(1<<w) if j.bit_count()==i]
        v = len(group)
        f = [[coeff[(S<<w)+j] for S in range(1<<u)] for j in group]
        C,t = shared_map(u,v,r)
        if 2*t>v or 2*r>=u or v<3:
            vals = [subset_table(row,u) for row in f]
            stats[0] += 1
        else:
            stats[1] += 1
            stats[2] = max(stats[2],depth)
            stats[3] += int(t>0)
            shared = [[0]*(1<<u) for _ in range(t)]
            residual = [[0]*(1<<(u-1)) for _ in range(v)]
            for S in range(1<<u):
                if S.bit_count()>r:
                    continue
                column = [row[S] for row in f]
                need = [j for j in range(v) if S>>(j%u)&1]
                sol = solve_subset(C,t,column,need)
                for j,c in enumerate(sol):
                    shared[j][S] = c
                for j,x in enumerate(apply(C,sol)):
                    bit = 1<<(j%u)
                    val = column[j]^x
                    if S&bit:
                        require(val==0, "omitted variable survived")
                    else:
                        residual[j][(S&(bit-1)) | ((S>>1)&-bit)] = val
            sh = [evaluation(row,u,r,depth+1,stats) for row in shared]
            re = [evaluation(row,u-1,r,depth+1,stats) for row in residual]
            vals = [[0]*(1<<u) for _ in group]
            for y in range(1<<u):
                for j,x in enumerate(apply(C,[row[y] for row in sh])):
                    bit = 1<<(j%u)
                    vals[j][y] = x ^ re[j][(y&(bit-1)) | ((y>>1)&-bit)]
        for j,row in zip(group,vals):
            for y,x in enumerate(row):
                out[(y<<w)+j] = x
    for y in range(1<<u):
        out[y<<w:(y+1)<<w] = subset_table(out[y<<w:(y+1)<<w],w)
    return out


def test_evaluation():
    for d,k in ((10,4),(13,4)):
        coeff = [1<<i if i.bit_count()<=k else 0 for i in range(1<<d)]
        stats = [0,0,0,0]
        actual = evaluation(coeff,d,k,1,stats)
        require(actual == subset_table(coeff,d), "evaluation mismatch")
        require(stats[0] and stats[3], "inactive branch")
        if d==13:
            require(stats[2]>=2, "no nested split")
        print(f"evaluation d={d} k={k}: {sum(map(bool,coeff))} columns, "
              f"{stats[0]} direct groups, {stats[1]} splits, {stats[3]} with shared bits")


def action(a):
    return ((a&5)<<1) | ((a&10)>>1)


def mul(x,y):
    # (a,t)*(b,u) in the ordinary semidirect coordinates.
    a,t = divmod(x,2)
    b,u = divmod(y,2)
    return 2*(a ^ (action(b) if t else b))+(t^u)


def gi(x):
    return mul(x&1,x&~1) | (x&1)


G = 32
STEPS = [11,21,2,2,1,1,8,8]
DELTA = len(STEPS)
RANK = 2


def aug_pair(f):
    return [((r&85)<<1) | ((r&170)>>1) for r in f]


def label_to_block(C):
    return [sum(1<<(j*G+x) for j in bits(row)) for row in C for x in range(G)]


def shifted(f, right=False):
    return [sum(1 << (j*G+(mul(x,gi(STEPS[j])) if right else mul(gi(STEPS[j]),x)))
                for j in bits(row)) for row in aug_pair(f) for x in range(G)]


def factor(f,right=False):
    # First two labels pivot at endpoint 0, next two at endpoint 1.
    r = RANK
    F0i = inverse([a & 3 for a in f])
    C = apply(F0i,[(1<<i) ^ (a&~3) for i,a in enumerate(f)])+unit(DELTA)[r:]
    Mstar = [(x>>r)&3 for x in apply(aug_pair(f),C)]
    normalize = label_to_block(inverse(Mstar))
    W = apply(normalize,apply(shifted(f,right),label_to_block(C)))
    U = [(a>>(r*G)) & ((1<<(r*G))-1) for a in W]
    V = [a ^ (b<<(r*G)) for a,b in zip(W,U)]
    return C,U,V


def address(a,h):
    return mul(h,2*a)


def poly_matrix(U):
    d = 2*RANK
    # Evaluate on [empty set] at each H address to get the B-linear coefficients.
    indices = [[r*G+address(a,h) for r in range(RANK) for h in range(2)] for a in range(16)]
    coeff = [[sum(((U[i]>>k)&1)<<j for j,k in enumerate(indices[0])) for i in group]
             for group in indices]
    return transpose_poly([subset_table([row[j] for row in coeff],4,True)
                           for j in range(d)])


def transpose_poly(data):
    return [list(x) for x in zip(*data)]


def coordinates(x):
    return [[x[j*G+address(a,h)] for j in range(RANK) for h in range(2)]
            for a in range(16)]


def flatten(data):
    v = [0]*(RANK*G)
    for a,row in enumerate(data):
        for j,k in enumerate(row):
            v[(j//2)*G+address(a,j%2)] = k
    return v


def zeta(data, upper=True):
    return transpose_poly([subset_table(list(col),4,upper) for col in zip(*data)])


def ranked(M, v, indices):
    # All output bits here are symbolic linear forms on the original input.
    inds = set(indices)
    d = 2*RANK
    def transform(data):
        for bit in unit(4):
            for j in inds:
                if j&bit:
                    require((j^bit) in inds,"index set not downward closed")
                    for i in range(5):
                        data[j][i] = [x^y for x,y in zip(data[j][i],data[j^bit][i])]
        return data

    def by_rank(values):
        return transform({S:[values[S][:] if i==S.bit_count() else [0]*d
                             for i in range(5)] for S in inds})

    A,B = by_rank(M), by_rank(v)
    products = {}
    for S in inds:
        products[S] = []
        for i in range(5):
            out = [0]*d
            for j in range(i+1):
                out = [x^y for x,y in zip(out,apply(A[S][j],B[S][i-j]))]
            products[S].append(out)
    result = transform(products)
    return {S: result[S][S.bit_count()] for S in inds}


def extract_inverse(U, method, z=2):
    # Full basis simultaneously, including both low and high tails.
    d = 2*RANK
    n = len(U)
    x = unit(n)
    Vinv = inverse(U)
    M = poly_matrix(Vinv)
    Q = poly_matrix(U)[0]
    require(Q != unit(d) and apply(Q,Q)==unit(d), "quotient period")
    a = (4-z+1)//2
    tail = [s for s in range(16) if s.bit_count()<a]
    pol = zeta(coordinates(x))
    low = ranked(M,pol,tail)
    u0 = flatten(zeta([low.get(s,[0]*d) for s in range(16)]))
    w = [v^b for v,b in zip(x,apply(U,u0))]
    require(all(not any(row) for i,row in enumerate(zeta(coordinates(w)))
                if i.bit_count()<a), "low residual")

    def lift(v):
        return flatten([apply(inverse(Q), row) for row in coordinates(v)])

    count = z * (2 if method=="power" else 1)
    va,vb = w,[0]*n
    for _ in range(count):
        Tb = apply(U, vb if method=="power" else lift(vb))
        va,vb = vb,[x^y for x,y in zip(va,Tb)]
    v = vb if method=="power" else lift(vb)
    e = [u^y for u,y in zip(w,apply(U,v))]
    high = zeta(coordinates(e))
    require(all(not any(row) for i,row in enumerate(high)
                if i.bit_count()<a+z), "high residual")
    high_indices = [j for j in range(16) if j.bit_count()<=4-a-z]
    Mt = [transpose(mat,d) for mat in M]
    basis = [unit(16*d)[s*d:(s+1)*d] for s in range(16)]
    dual = ranked(Mt,basis,high_indices)
    dual_rows = [row for s in range(16) for row in dual.get(s,[0]*d)]
    comp = [x for s in range(16) for x in high[s^15]]
    out = apply(transpose(dual_rows,16*d),comp)
    u1 = flatten(zeta([out[(s^15)*d:((s^15)+1)*d] for s in range(16)]))
    total = [a0^a1^a2 for a0,a1,a2 in zip(u0,v,u1)]
    require(total == Vinv and apply(U,total)==x, "inverse disagrees with elimination")
    return total, len(pivots(e))


def test_inverse(f):
    C,U,V = factor(f)
    require(apply(f,C)==unit(2),"systematic label map")
    ranks = []
    for method in ("power","quotient"):
        for z in (1,2):
            T,rank = extract_inverse(U,method,z)
            ranks.append(rank)
    require(min(ranks[0],ranks[2],ranks[3])>0, "missing high-tail coverage")
    print(f"order-32 semidirect pivot {f}: inverse weight {sum(r.bit_count() for r in T)}, "
          f"high residual ranks {ranks}")
    return T


F = [253,166]
J = [253,186]


def test_group():
    require(all(mul(gi(x),x)==0 and mul(x,gi(x))==0 for x in range(G)),
            "group inverse")
    require(all(mul(mul(x,y),z)==mul(x,mul(y,z))
                for x in range(G) for y in range(G) for z in range(G)), "associativity")
    require(all(gi(x)==STEPS[j^1] for j,x in enumerate(STEPS)),"step pairs")
    require(any(mul(x,y)!=mul(y,x) for x in STEPS for y in STEPS),"abelian test group")
    reached = {0}
    for _ in range(G):
        reached |= {mul(s,a) for s in STEPS for a in reached}
    require(len(reached)==G, "step list does not generate")
    print("group law: order 32, all 32768 triples, inverse pairs, noncommutativity, generation")

def additions(matrix, controls, targets):
    return [(controls[j],targets[i]) for i,row in enumerate(matrix) for j in bits(row)]


def line_circuit(f, T, right, omit_pass=False):
    C,U,V = factor(f,right)
    p = len(U)
    n = G*DELTA
    if right:
        # The right matrix uses inverse steps under address inversion.
        # Run the group-algebra inverse on the conjugated left action.
        invert_labels = [j*G+gi(x) for j in range(RANK) for x in range(G)]
        Uleft = apply([U[i] for i in invert_labels],[1<<i for i in invert_labels])
        Tleft, rank = extract_inverse(Uleft,"quotient")
        require(rank>0,"trivial right residual")
        T = apply([Tleft[i] for i in invert_labels],[1<<i for i in invert_labels])
    require(apply(U,T)==unit(p),"bad pivot inverse")
    require(all((a>>p)&((1<<p)-1)==0 for a in V), "V touches target")
    src = list(range(n,n+p))
    tmp = list(range(n+p,n+2*p))
    dst = list(range(n+2*p,n+3*p))
    inject = additions(V,range(n),src)
    copy = list(zip(src,tmp))
    adder = copy + additions(T,tmp,dst) + copy
    read = list(zip(dst,range(p,2*p)))
    run = adder + read + adder[::-1]
    ops = inject + run + inject[::-1] + ([] if omit_pass else run)
    local = unit(n+3*p)
    for a,b in ops:
        local[b] ^= local[a]
    expected = unit(n+3*p)
    for i,extra in enumerate(apply(T,V)):
        expected[p+i] ^= extra
    require(local == expected,"shear or dirty bank incorrect")
    require(all(((row&3)==1<<i) for i,row in enumerate(C[:2])) and
            C[2:] == unit(DELTA)[2:], "expected systematic example")
    c_ops = additions([row^(1<<i) for i,row in enumerate(label_to_block(C))],
                      range(n),range(n))
    if not right:
        ops = [(b,a) for a,b in reversed(ops)]
        c_ops = [(b,a) for a,b in reversed(c_ops)]
    return ops+c_ops


def kernel(f):
    return [(1<<j) | sum(((a>>j)&1)<<i for i,a in enumerate(f))
            for j in range(2,DELTA)]


def physical(a,b,x):
    return (a*DELTA+b)*G+x


def native_checks():
    hx,hz = [],[]
    for i in range(2):
        for j in range(2):
            dest,cols,rows = (hx,F,kernel(J)) if i==j else (hz,kernel(F),J)
            for x in range(G):
                for u in cols:
                    for v in rows:
                        mask = 0
                        for aa in bits(u):
                            for bb in bits(v):
                                a,b = aa^i,bb^j
                                y = mul(STEPS[aa],x) if i else x
                                y = mul(y,STEPS[bb]) if j else y
                                mask ^= 1<<physical(a,b,y)
                        dest.append(mask)
    return hx,hz


def css(hx,hz):
    # Each X check accumulates the Z incidence columns of its support.
    require(not any(apply(hx,transpose(hz,DELTA*DELTA*G))),"noncommuting checks")


def masks():
    xm,zm = 0,0
    for a in range(DELTA):
        for b in range(DELTA):
            mask = ((1<<G)-1)<<physical(a,b,0)
            if a<4 and a//2!=b//2:
                xm |= mask
            if b<4 and a//2!=1-b//2:
                zm |= mask
    return xm,zm


def check_span(rows, mask):
    require(all(a&~mask==0 for a in rows), "outside expected stabilizer")
    require(len(pivots(rows)) == mask.bit_count(), "missing stabilizer")


def test_block(T):
    n = DELTA*DELTA*G
    hx,hz = native_checks()
    css(hx,hz)
    xm,zm = masks()
    require(not xm&zm and xm.bit_count()==len(hx) and zm.bit_count()==len(hz),
            "input coordinates")
    k = n-len(hx)-len(hz)
    require(k==(DELTA-2*RANK)**2*G, "encoded dimension")
    reject("broken CSS check",lambda: css([hx[0]^(hz[0]&-hz[0])]+hx[1:],hz))
    reject("dropped second pass",lambda: line_circuit(F,T,False,True))
    X,Z = unit(n),unit(n)
    clock = [int(xm>>i&1) for i in range(n)]
    gates = xm.bit_count()
    for right,local in ((False,line_circuit(F,T,False)), (True,line_circuit(J,None,True))):
        for index in range(DELTA):
            line = [physical(index,j,x) if right else physical(j,index,x)
                    for j in range(DELTA) for x in range(G)]
            used = set(line)
            bank = [j for j in range(n) if j not in used][:3*RANK*G]
            wire = line+bank
            for i,j in local:
                a,b = wire[i],wire[j]
                require(a!=b, "overlapping gate")
                X[b] ^= X[a]
                Z[a] ^= Z[b]
                clock[a] = clock[b] = max(clock[a],clock[b])+1
                gates += 1
    require(apply(X,transpose(Z,n))==unit(n), "lost symplectic pairing")
    check_span(apply(hx,Z),xm)
    check_span(apply(hz,X),zm)
    print(f"finite Tanner instance: n={n}, k={k}, ranks=({len(hx)},{len(hz)}), "
          f"max check weight={max(a.bit_count() for a in hx+hz)}, "
          f"max combined degree={max(a.bit_count() for a in transpose(hx+hz,n))}")
    print(f"symbolic H+CNOT encoder: {gates} gates, scheduled depth {max(clock)}, "
          f"{n} wires, both stabilizer spans and all Pauli pairings verified")

def choose(n,k):
    z = 1
    for i in range(1,k+1):
        z = z*(n+1-i)//i
    return z


def toy_volumes():
    # Keep exact integer volumes. Bucket by peeled-weight sum and omission count.
    # Apply the actual ceil-padding formula with scaled cutoffs.
    m,w0,w,limit,D = 200,2,18,6,20
    k = m//2-D
    require(w0+limit <= D//2, "toy gap precondition")
    level = {(0,0): 1<<w0}  # number of tasks
    total_bad = 0
    for j in range(1,limit+1):
        require(level, 'empty toy level')
        children = {}
        reached = {}
        bad = 0
        for (p,o),number in level.items():
            u = m-w0-j*w-o
            s = (u-1).bit_length()
            for i in range(w+1):
                v = choose(w,i)
                r = k-p-i
                if r<0:
                    continue
                vol = (number*v)<<u
                reached[p+i] = reached.get(p+i,0)+vol
                if u-2*r<D:
                    require(4*(p+i) <= 2*j*w-D,"insufficient downward deviation")
                    bad += vol
                    continue
                t = r*s*((v+u*s-1)//(u*s))
                if v < 100 or 2*t>=v:
                    continue
                for key,n in (((p+i,o),t),((p+i,o+1),v)):
                    if n:
                        children[key] = children.get(key,0)+number*n
        for p,count in reached.items():
            require(count <= (choose(j*w,p)<<(m-j*w)), "volume bound")
        tail = sum(choose(j*w,p) for p in range(j*w+1) if 4*p<=2*j*w-D)
        require(bad<=tail<<(m-j*w), "bad group tail")
        total_bad += bad
        level = children
    require(total_bad>0, "toy example missed gap stop")
    print(f"exact branch volumes: {limit} levels, binomial domination and gap stops verified")


def large_parameters():
    # Only integer parameter inequalities, never allocate exponential arrays here.
    for e in (32,48,64,96,128,192,256):
        m = 1<<e
        L = (m+1).bit_length()
        w0,w = 3*L,10*L
        z = 1<<(((512**2*m*L-1).bit_length()+1)//2)
        require(z*z >= 512**2*m*L > (z//2)**2,"width rounding")
        D = z//2
        Jmax = (64*m*L+D-1)//D
        require(D*D>=128**2*m*L and z<m, "width hypothesis")
        require(2*(w0+Jmax)<=D and 2*(w0+(w+1)*Jmax)<=m,"path budget")
        require(D*D >= 8*Jmax*w*10*L, "binomial exponent")
        require(Jmax*(w+1)*m**8<=1<<w, "small group budget")
    require(5**2 < 3**3, "Toom exponent")
    print("integer cutoff inequalities: 7 dimensions m=2^e, e from 32 through 256")


def main():
    toy_volumes()
    large_parameters()
    test_reciprocal()
    test_fft()
    test_evaluation()
    test_group()
    T = test_inverse(F)
    test_inverse(J)
    test_block(T)
    print("PASS: finite algebra and parameter checks only")


if __name__ == "__main__":
    main()

