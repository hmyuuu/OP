#!/usr/bin/env python3
"""Exact checks for the OP-0085 partial result. Python 3.10+, no imports from the proposal."""
import itertools
import json
import math
import struct
import sys
from array import array
from collections import Counter, defaultdict, deque
from functools import lru_cache
from pathlib import Path
from zipfile import ZipFile


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def bits(x):
    while x:
        v = x & -x
        yield v.bit_length() - 1
        x -= v


def rank(vectors):
    piv = {}
    for x in vectors:
        while x:
            i = x.bit_length()
            if i not in piv:
                piv[i] = x
                break
            x ^= piv[i]
    return len(piv)


def graph6(s):
    n = ord(s[0]) - 63
    a = [0]*n
    seq = (int(b) for c in s[1:] for b in f'{ord(c)-63:06b}')
    for i in range(n):
        for j in range(i):
            if next(seq):
                a[i] |= 1 << j
                a[j] |= 1 << i
    return tuple(a)


Q10, Q11, R1, R2, R3, R4, STAR, OTHER = map(graph6, [
    r'I`GO\|}~w', 'JGCOOL^Nv~_', 'K`?GOGBJy~F~', 'K@?H?_JPo^u^',
    'K?D__SWGwNs{', 'K@?GOGBJx~z|', 'K????B?KGR_v', 'Kp@QHUK}Bvr~'])
TYPES = [Q10, Q11, Q10+(0,), R1, R2, R3, R4, Q11+(0,), Q10+(0,0), Q10+(2048,1024)]
CORE = [10, 11, 10, 12, 12, 12, 12, 11, 10, 10]
PICK = [0, 1, 0, 6, 2, 3, 3, 1, 0, 0]


def graphs(z, file, n):
    out = []
    for line in z.read(file).splitlines():
        a = tuple(map(int, line.split()))
        require(len(a) == n, 'graph size')
        for i, v in enumerate(a):
            require(0 <= v < 1 << n and not (v >> i & 1), 'loop or range')
            require(all(a[j] >> i & 1 for j in bits(v)), 'asymmetry')
        seen = 1
        for _ in range(n):
            for i in bits(seen):
                seen |= a[i]
        require(seen == (1<<n)-1, 'not connected')
        out.append(a)
    return out


def attach(a, w):
    return tuple(v | (((w >> i) & 1) << len(a)) for i, v in enumerate(a)) + (w,)


def zvalues(a):
    z = [0]
    for v in a:
        z += [x ^ v for x in z]
    return z


def eqs(a, i):
    # Pauli order Z, Y, X throughout contraction checks
    return 1 << i, (1 << i) ^ a[i], a[i]


def reads(a, word):
    require(len(word) == len(a) and set(word) <= set('XYZ'), 'setting syntax')
    rows = [eqs(a, i)['ZYX'.index(t)] for i, t in enumerate(word)]
    return [x for x in range(1, 1<<len(a)) if all((x&r).bit_count()%2 == 0 for r in rows)]


def verifies(a, words):
    return len(words) == 3 and rank(x for w in words for x in reads(a, w)) == len(a)


def lc(a, i):
    N = a[i]
    return tuple(v ^ (N ^ (1 << j)) if N >> j & 1 else v for j,v in enumerate(a))


def contract(a, i, t):
    if t == 1:
        a = lc(a, i)
    elif t == 2 and a[i]:
        j = next(bits(a[i]))
        a = lc(lc(lc(a, j), i), j)
    return tuple((v & ((1<<i)-1)) | (v>>(i+1)<<i) for j,v in enumerate(a) if j != i)


def colorable(a):
    colors = [0]*3
    def visit(rest):
        if not rest:
            return True
        i = max(bits(rest), key=lambda j: (sum(bool(v&a[j]) for v in colors), (rest&a[j]).bit_count()))
        for k,v in enumerate(colors):
            if a[i] & v:
                continue
            colors[k] |= 1 << i
            if visit(rest ^ (1<<i)):
                return True
            colors[k] = v
            if not v:
                break
        return False
    return visit((1<<len(a))-1)


def walk_witness(a, word):
    for c in word:
        j = ord(c)-97
        require(0 <= j < len(a), 'bad LC index')
        a = lc(a, j)
    require(colorable(a), 'failed 3-colouring')


def find_coloring(a):
    seen = {a}
    todo = deque([a])
    while todo:
        g = todo.popleft()
        if colorable(g):
            return True
        for i in range(len(g)):
            h = lc(g, i)
            if h not in seen:
                todo.append(h)
                seen.add(h)
    return False


# One bit for each x in F_2^n. Table entry r has bit x = r dot x.
@lru_cache(None)
def tables(n):
    mask = (1 << (1 << n)) - 1
    r = [0]
    for i in range(n):
        b = mask // ((1 << (1 << i)) + 1) << (1 << i)
        r += [x ^ b for x in r]
    return r


def layers(cols):
    # masks of words of each total weight, truncated after weight six
    r = tables(len(cols))
    lay = [(1 << (1 << len(cols))) - 1] + [0]*6
    for u, v, _ in cols:
        b = r[u] | r[v]
        lay = [(x & ~b) | (y & b) for x,y in zip(lay, [0]+lay)]
    return lay[2:]


def structures(a):
    # Nonzero local linear forms, indexed by their kernel axis X,Z,Y.
    n = len(a)
    cols = tuple((v, 1<<i, (1<<i)^v) for i,v in enumerate(a))
    lay = layers(cols)
    r = tables(n)
    labels = []
    images = defaultdict(list)
    for i, triple in enumerate(cols):
        # Counts of nonidentity letters on the kernel axis.
        support = r[triple[0]] | r[triple[1]]
        lab = tuple(tuple((t & support & ~r[u]).bit_count() for t in lay) for u in triple)
        labels.append(lab)
        for p,q,k in itertools.permutations(range(3)):
            images[lab[p],lab[q],lab[k]].append((1<<i, triple[p], triple[q]))
    keys = tuple(tuple(sorted(t)) for t in labels)
    return labels, keys, cols, images, lay


def choose_order(cols, keys):
    # Order affects speed only. Prefer rare signatures and linear dependencies.
    n = len(cols)
    pending = list(range(n))
    order = []
    scores = [keys.count(q) * (6, 2, 1)[len(set(q))-1] for q in keys]
    span = 1
    table = tables(n)
    while pending:
        def cost(j):
            return scores[j] << (4 * sum(not ((span>>v)&1) for v in cols[j]))
        i = min(pending, key=cost)
        pending.remove(i)
        order.append(i)
        for v in cols[i][:2]:
            shifted = span
            for j in bits(v):
                b = 1<<j
                m = table[b]
                shifted = ((shifted & m)>>b) | ((shifted & ~m)<<b)
            span |= shifted
    return order


def countmaps(A, B, aut):
    """Count automorphisms, or test for one equivalence when aut is false."""
    lab, keys, cols, _, layerA = A
    _, _, _, options, layerB = B
    n = len(cols)
    order = choose_order(cols, keys)
    ranges = [options[lab[i]] for i in order]
    # Pre-eliminate source columns. Repeat exactly those operations on images.
    ops = []
    piv = [0]*n
    for i in order:
        pair = []
        for x in cols[i][:2]:
            reducers = []
            while x:
                h = x.bit_length()-1
                if not piv[h]:
                    piv[h] = x
                    break
                x ^= piv[h]
                reducers.append(h)
            pair.append((reducers, h if x else -1))
        ops.append(pair)
    paired = sum(map(len, ranges)) > 2*n+5
    if paired:
        r = tables(n)
        @lru_cache(None)
        def rel(target,u,v,s,t):
            masks = layerB if target else layerA
            return tuple((r[x]&r[y]&b).bit_count() for x in (u,v) for y in (s,t) for b in masks)
        pred = [[rel(False,*cols[order[j]][:2],*cols[order[k]][:2])
                 for k in range(j)] for j in range(n)]
    path = [None]*n

    def search(j, used, img, stop):
        if j == n:
            return 1
        cnt = 0
        items = ranges[j]
        if j < stop:
            i = order[j]
            items = [(1<<i,*cols[i][:2])]
        for bit,u,v in items:
            if used & bit:
                continue
            if paired:
                if any(rel(True,u,v,*path[k]) != pred[j][k] for k in range(j)):
                    continue
                path[j] = (u,v)
            q = img.copy()
            for x,(red,pivot) in zip((u,v),ops[j]):
                for k in red:
                    x ^= q[k]
                if pivot >= 0:
                    q[pivot] = x
                elif x:
                    break
            else:
                cnt += search(j+1, used|bit, q, stop)
                if cnt and stop >= 0:
                    return 1
                if cnt > 100:
                    return 101
        return cnt

    if not aut:
        return bool(search(0,0,[0]*n,0))
    v = search(0,0,[0]*n,-1)
    if v <= 100:
        return v
    # Large group. Multiply successive orbit sizes with earlier sites fixed pointwise.
    v = 1
    for j in range(n):
        opts = ranges[j]
        c = 0
        for item in opts:
            ranges[j] = [item]
            c += search(0,0,[0]*n,j)
        ranges[j] = opts
        v *= c
    return v


def equivalent(a, b):
    if len(a) != len(b):
        return False
    A, B = structures(a), structures(b)
    return sorted(A[1]) == sorted(B[1]) and countmaps(A,B,False)


def check_mass(graphs_n, n, expected):
    groups = defaultdict(list)
    total = 0
    size = 6**n * math.factorial(n)
    for a in graphs_n:
        A = structures(a)
        key = tuple(sorted(A[1]))
        for b in groups[key]:
            require(not countmaps(A, structures(b), False), 'duplicate LC class')
        groups[key].append(a)
        s = countmaps(A, A, True)
        require(s and size%s == 0, 'bad group order')
        total += size//s
    require(total == expected, 'incomplete connected mass')
    print(f'n={n:2}  connected classes {len(graphs_n):5}   labelled mass {total}', flush=True)


# A few direct witnesses for extensions where the colouring walk found none.
SPECIAL = {
    (39824,1790): 'ZZXXXXZZZZZZ XXXXXYYXYXYX YZZZZZYZXYXY',
    (39957,2035): 'YYXXYYYXYZXX XXZYXXYXXXYX ZZZXXXXZZZZZ',
    (39984,1774): 'ZZXXXXZZYZZY ZYYXZZZXXYXY YXXZXYXYYXZX',
    (40456,745): 'YXXXYXXXXXXY YYZZZXXYZXYZ ZXZYXZZYZYXY',
    (40456,1190): 'ZYYZYZXYYYZY YXXYYYYYZYYX ZXXXXXZZZZZX',
}
EXTRA = [(STAR, 'ZZZZZXXZYYYZ XXXXXZZXZZZX ZZXXXXXXXZZZ'),
         (OTHER, 'YXYYXYZYZXYY YYXXZZZXZZYX ZZZXZXXZXZXX')]


def exact_group(a, X, Z, size):
    # Fix active axes and require identity elsewhere. Every compatible
    # group in an extension block must span this entire solution space.
    rows = []
    for i, v in enumerate(a):
        b = 1<<i
        if X & b:
            rows.append(v ^ (Z & b))
        elif Z & b:
            rows.append(b)
        else:
            rows.extend((v,b))
    require(rank(rows) == len(a)-size, 'incomplete compatible group')


def triple(a, z, reader, first, table):
    # Entries are x vectors. Bit 15 ends a colour class.
    n = len(a)
    mask = (1<<n)-1
    basis = []
    covered = 0
    size = classes = 0
    forbid = X = Z = 0
    for i in range(n):
        v = first if not i else next(reader)
        b = v & 32767
        require(0 < b <= mask, 'invalid generator')
        y = z[b]
        require((X & y) == (Z & b), 'incompatible Paulis')
        X |= b
        Z |= y
        basis.append(b)
        size += 1
        forbid |= table[b]
        if v & 32768:
            exact_group(a,X,Z,size)
            size = 0
            covered |= ~forbid
            classes += 1
            X = Z = forbid = 0
    require(1 <= classes <= 3 and not X and rank(basis) == n, 'invalid triple')
    return covered if classes == 3 else -1


def special_check(a, n, i, w):
    if n == 11 and (i,w) in SPECIAL:
        require(verifies(a, SPECIAL[i,w].split()), 'bad direct triple')
        return 0
    for j,b in enumerate((Q10,Q11,R1,R2,R3,R4,STAR,OTHER),1):
        if equivalent(a,b):
            return j if j <= 6 else 0
    raise ValueError('unclassified extension')


def batches(z, bases, n):
    data = array('H', z.read(f'batch{n}.bin'))
    if sys.byteorder == 'big':
        data.byteswap()
    reader = iter(data)
    table = tables(n)
    unc = Counter()
    blocks = single = 0
    for i,a in enumerate(bases):
        az = zvalues(a)
        remaining = (1<<(1<<n))-2  # connected extensions have nonempty neighbourhood
        while (first := next(reader)):
            remaining &= ~triple(a, az, reader, first, table)
            blocks += 1
        while (w := next(reader)):
            require(w < 1<<n and remaining>>w & 1, 'bad leftover index')
            g = attach(a, w)
            first = next(reader)
            if first:
                triple(g, zvalues(g), reader, first, tables(n+1))
            else:
                unc[special_check(g,n,i,w)] += 1
            single += 1
            remaining ^= 1<<w
        require(not remaining, 'uncovered extension')
    require(next(reader,None) is None, 'trailing batch data')
    print(f'n={n+1:2}  extensions {len(bases)*((1<<n)-1):8}   blocks {blocks:7}   individual {single:5}   reserved {sum(unc[k] for k in unc if k)}', flush=True)


def rank_witness(z, vs, table):
    X = Z = forbidden = 0
    for x in vs:
        require(0 < x < len(z), 'bad rank label')
        y = z[x]
        require((X & y) == (Z & x), 'bad rank witness')
        X |= x
        Z |= y
        forbidden |= table[x]
    require(rank(vs) == len(vs), 'dependent rank witness')
    return forbidden


def image_table(a):
    ans = []
    for j,v in enumerate(a):
        t = (v,1<<j,v^(1<<j))
        for x,y in itertools.permutations(t,2):
            ans.append((1<<j,x,y))
    return ans


def match_map(a, instructions, target):
    used = 0
    X = []
    Y = []
    for j in instructions:
        bit,x,y = target[j]
        require(not (used&bit), 'repeated target')
        used |= bit
        X.append(x)
        Y.append(y)
    # Images of a_i, e_i are X_i, Y_i. All relations must hold.
    require(len(X) == len(a) and len(target) == 6*len(a), 'wrong map size')
    for v,x in zip(a,X):
        while v:
            x ^= Y[v.bit_length()-1]
            v ^= 1 << (v.bit_length()-1)
        require(not x, 'invalid local equivalence')


def bound_step(z, n, bases):
    table = tables(n)
    data = z.read(f'bounds{n}.bin')
    p = m = 0
    five = kept = 0
    reads4 = struct.Struct('<4H')
    reads5 = struct.Struct('<5H')
    out = []
    if n < 13:
        out = graphs(z, f'small{n+1}.txt', n+1)
        targets = list(map(image_table, out))
        maps = z.read(f'map{n+1}.bin')
    for a in bases:
        az = zvalues(a)
        left = (1<<(1<<n))-2
        if n == 11:
            require(data[p] in (4,5), 'missing dimension-four bound')
        while (k := data[p]):
            require(k in (4,5), 'bad dimension tag')
            vs = (reads4 if k == 4 else reads5).unpack_from(data,p+1)
            p += 1+2*k
            forbidden = rank_witness(az, vs, table)
            if k == 5:
                five += 1
                left = 0
                require(data[p] == 0, 'trailing rank witnesses')
                break
            left &= forbidden
        p += 1
        for w in bits(left):
            g = attach(a,w)
            if n < 13:
                idx = maps[m] + 256*maps[m+1]
                match_map(g, maps[m+2:m+n+3], targets[idx])
                m += n+3
            else:
                out.append(g)
            kept += 1
    require(p == len(data) and (n >= 13 or m == len(maps)), 'trailing rank data')
    print(f'n={n:2}  rank bases {len(bases):5}   direct >=5 {five:5}   remaining extensions {kept:6}   next list {len(out):5}', flush=True)
    return out


def survivor_set(a, data, core, j):
    n = len(a)
    require(0 <= j < core <= n and len(data) == 1<<n, 'bad residual input')
    mask = (1<<n)-1
    part = (1<<core)-1
    count = 0
    possible = set()
    for w, item in enumerate(data):
        g = attach(a,w)
        if isinstance(item,str):
            walk_witness(g,item)
            continue
        # Each successful contraction imposes one homogeneous equation on t.
        require(type(item) is dict, 'bad constraint list')
        allowed = (1<<(2<<n)) - (1<<(1<<n))  # x_v = 1
        for symbol,path in item.items():
            k,axis = divmod(ord(symbol)-65,3)
            require(0 <= k <= n, 'bad contraction site')
            walk_witness(contract(g,k,axis),path)
            allowed &= ~tables(n+1)[eqs(g,k)[axis]]
        if allowed:
            zz = zvalues(g)
            for v in bits(allowed):
                x,y = v&mask, zz[v]&mask
                s = x|y
                # Restriction of a zero-nullity word on the residual base.
                forms = [(a[i] if x>>i&1 else 0) ^ (y & (1<<i)) for i in bits(s)]
                if rank(forms) < len(forms):
                    continue
                possible.add((x,y))
                if s>>j&1:
                    count += 1
                    require(s&part == 1<<j, 'mixed support on distinguished site')
    require(count > 0, 'empty positive control')
    return len(possible)


def core_checks(z):
    for i,(a,c,j) in enumerate(zip(TYPES,CORE,PICK)):
        require(not any(v>>c for v in a[:c]), 'not a component')
        require(all(find_coloring(contract(a[:c],j,t)) for t in range(3)), 'distinguished contraction')
        data = json.loads(z.read(f'c{i}.json'))
        p = survivor_set(a, data, c, j)
        print(f'case {i}   core {c:2}   site {j}   neighbourhoods {1<<len(a):4}   surviving restrictions {p:3}',flush=True)


def adjoin(pivots, vectors):
    q = pivots.copy()
    for x in vectors:
        while x:
            h = x.bit_length()-1
            if not q[h]:
                q[h] = x
                break
            x ^= q[h]
    return q


def cover_prefix(pool, full):
    # Find a short covering prefix. This is just a search order.
    left = full
    prefix = []
    while left:
        item = max(pool, key=lambda item: (left & item[1]).bit_count())
        require(left & item[1], 'lift family misses a neighbourhood')
        left &= ~item[1]
        prefix.append(item)
    return prefix


def lift_check(a, data):
    n = 14
    t = tables(n)
    full = (1<<(1<<n))-1
    z = zvalues(a)
    first, second, last = data
    def mask(b):
        require(len(b) == 4, 'wrong dimension in lift family')
        return full ^ rank_witness(z,b,t)
    for family in (first, second):
        left = full
        for b in family:
            left &= ~mask(b)
        require(not left, 'incomplete lift family')
    pool = [(b,mask(b)) for b in last]
    candidates = cover_prefix(pool,full) + pool
    for u in first:
        P = adjoin([0]*n,u)
        for v in second:
            Q = adjoin(P,v)
            need = full
            for w,m in candidates:
                if not (m & need):
                    continue
                R = adjoin(Q,w)
                if R.count(0) > 4:
                    continue
                for d in last[:40]:
                    if 0 not in adjoin(R,d):
                        need &= ~m
                        break
                if not need:
                    break
            require(not need, 'third lift has an uncovered neighbourhood')
    return len(first)*len(second)


def check_four(z, g):
    reps = (0,2,5,6,8,14,18)
    require(len(g) == 19, 'rank-14 list length')
    for a in g:
        require(any(equivalent(a,g[i]) for i in reps), 'missing rank-14 type')
    for i in reps:
        fam = json.loads(z.read(f'lift{i}.json'))
        count = lift_check(g[i],fam)
        print(f'14-site row {i:2}   first/second pairs {count:4}   all third neighbourhoods covered',flush=True)


def negatives(z):
    def reject(name, f):
        try:
            f()
        except ValueError:
            print('rejected ' + name,flush=True)
            return
        raise AssertionError('negative control passed: '+name)
    reject('omitted connected class',lambda: check_mass([],2,6))
    reject('duplicate class',lambda: check_mass([(2,1),(2,1)],2,6))
    reject('dependent rank vectors',lambda:rank_witness(zvalues(Q10),(1,1,1,1),tables(10)))
    reject('incompatible generators',lambda:rank_witness(zvalues((2,1)),(1,2),tables(2)))
    reject('wrong local map',lambda: match_map(Q10, [0]*10, image_table(Q10)))
    reject('empty LC path on Q10',lambda:walk_witness(Q10,''))
    reject('corrupt cover block',lambda: triple(Q10,zvalues(Q10),iter([32769]*9),32769,tables(10)))
    reject('three copies of one setting',lambda:require(verifies(STAR,['X'*12]*3),'deficient'))
    reject('proper subgroup of the fixed-axis space',lambda:exact_group((0,0),3,0,1))
    reject('incomplete lift pool',lambda:cover_prefix([(1,1)],3))
    bad = json.loads(z.read('c0.json'))
    bad[3] = {}
    reject('removed contraction constraints',lambda:survivor_set(Q10,bad,10,0))


def main():
    with ZipFile(Path(__file__).with_name('certificates.zip')) as z:
        print('OP-0085 / exact partial theorem')
        print('1. Connected mass and small covers')
        all_states, connected = [1],[0]
        for n in range(1,12):
            all_states.append(all_states[-1]*((1<<n)+1))
            cnt = all_states[n] - sum(math.comb(n-1,i-1)*connected[i]*all_states[n-i] for i in range(1,n))
            connected.append(cnt)
            if n == 1:
                continue
            g = graphs(z,f'graphs{n}.txt',n)
            check_mass(g,n,cnt)
            if n <= 7:
                require(all(find_coloring(a) for a in g), 'small graph cover')
        print('2. Connected extensions and three-setting certificates')
        for a,text in EXTRA:
            require(verifies(a,text.split()), 'extra triple')
        for n in range(7,12):
            batches(z,graphs(z,f'graphs{n}.txt',n),n)
        print('3. Rank-five reduction')
        for n in range(11,14):
            g = bound_step(z,n,g)
        require(not bound_step(z,14,g),'possible 15-site survivor')
        print('4. Residual restrictions')
        core_checks(z)
        print('5. Weight-four case')
        check_four(z,g)
        print('6. Negative controls')
        negatives(z)
        print('PASS. If s >= 5 then n - r >= 13. All states through 17 sites have s <= 4.')
        print('At 18 sites s >= 5 would force r = 5 and minimum weight >= 5. Existence remains undecided.')


if __name__ == '__main__':
    main()
