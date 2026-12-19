#!/usr/bin/env python3
"""Finite certificates for PC-9986. Python 3.8+, standard library only.

No file or network access. All tests use integer or rational arithmetic.
"""
from fractions import Fraction as Q
from itertools import combinations, product

if not __debug__:
    raise SystemExit("Run without -O or -OO.")


class Rejected(Exception):
    pass


def require(test, reason):
    if not test:
        raise Rejected(reason)


def negative(label, operation, reason):
    try:
        operation()
    except Rejected as error:
        require(str(error) == reason, "unexpected negative-control failure")
        print("REJECTED as expected |", label, "|", reason)
        return
    raise Rejected("bad control accepted: " + label)


# Exact endpoints, including the last-measurement coin probabilities.
ROWS = [
    (3, "0.199666", "0.226324"),
    (4, "0.273874", "0.030424"),
    (5, "0.327377", "0"),
    (6, "0.354554", "0"),
    (7, "0.369281", "0"),
    (8, "0.378337", "0"),
    (9, "0.384376", "0"),
    (10, "0.388637", "0"),
    (11, "0.391771", "0"),
    (12, "0.394153", "0"),
    (13, "0.396009", "0"),
    (14, "0.397486", "0"),
    (15, "0.398682", "0"),
    (16, "0.399665", "0"),
]


def local(p):
    s = 1 - p
    q = (3*s - 1)/2
    t = (3*s*s - 1)/2
    require(0 < t <= q*q <= q < 1, "coin probabilities")
    require(q + (1-q)/3 == s, "single-wire mixture")
    require(q*q - t == 3*p*p/4, "seed domination")
    require(t <= s*s and (s*s-t)/2 == (1-s*s)/4, "pair PPT")
    require((1+3*s*s)/4 == (1+t)/2, "Bell lower bound")
    return s, q, t


def terminal(s, w):
    a, b, c = s*(1+s)/2, s*(1-s)/2, (1-s*s)/4
    require((c+a, c, c-b) == ((1+s)**2/4, (1-s*s)/4, (1-s)**2/4),
            "measurement expansion")
    require(0 <= w < 1 and w <= a*s*s, "measurement positivity")
    require(4*c >= b*(1+s)**2, "measurement norm")
    u = (4*c + a*(1-s*s) - b*(1+s*s))/2
    require(2*u == 1-s**3 and u >= b*s, "residual formula")
    require(u >= 0 and u*u >= (a*s*s-w)**2 + (b*s)**2, "terminal PPT certificate")


SCALE = 10**14


def upper(x):
    """Round upwards. This avoids doubling rational bit counts each layer."""
    y = Q(-((-x.numerator*SCALE)//x.denominator), SCALE)
    require(x <= y < x + Q(1, SCALE), "incorrect outward rounding")
    return y


def solve_rows(d, q, t, w):
    # Certify rational upper bounds for h, v and B, then independently
    # back substitute into *every row* of (3) at the overestimated v's.
    L = d-1
    h = Q(0)
    v, B = [Q(0)], [Q(0)]
    for i in range(1, L):
        ph = h*(2-h)
        v.append(upper(t+(q*q-t)*ph))
        h = upper(t+(q-t)*ph)
        require(0 < v[i] <= h <= 1, "edge recurrence")
        prev = B[i-1]
        B.append(upper(v[i] + 4*q*q*prev/(1-prev)))
        require(prev <= B[i] < 1, "interior slope")
    require(B[-1]*(1+3*w) < 1-w, "terminal slope")

    # D_i = intercept[i] + slope[i] F_{i+1} for z = 1 + J z.
    slope = [Q(0), v[1]]
    intercept = [Q(0), Q(1)]
    for i in range(2, L):
        u, b = intercept[-1], slope[-1]
        intercept.append(1 + 2*q*(u + b*(1+u)/(1-b)))
        slope.append(v[i] + 4*q*q*b/(1-b))
        require(slope[-1] <= B[i], "scalar elimination")
    F, D = [Q(0)]*(L+1), [Q(0)]*L
    k = (1+3*w)/(1-w)
    F[L] = (1+2*w/(1-w)+k*intercept[-1])/(1-k*slope[-1])
    for i in range(L-1, 0, -1):
        D[i] = intercept[i] + slope[i]*F[i+1]
        if i > 1:
            F[i] = (1+intercept[i-1]+2*q*F[i+1])/(1-slope[i-1])
    H = (1+2*D[-1])/(1-w)
    require(min(F[2:]+D[1:]+[H]) > 0, "positive vector")
    for i in range(1, L):
        require(D[i] == 1+2*q*D[i-1]+v[i]*F[i+1], "downward row")
    for i in range(2, L):
        require(F[i] == 1+D[i-1]+2*q*F[i+1], "upward row")
    require(F[L] == 1+D[-1]+2*w*H and H == 1+2*D[-1]+w*H, "top rows")
    return 1-w-B[-1]*(1+3*w)


def lower_test(d, p):
    """At smaller noise, round down. Even these favorable slopes must fail."""
    s, q, t = local(p)
    h = B = Q(0)
    for _ in range(1, d-1):
        ph = h*(2-h)
        v = -upper(-(t+(q*q-t)*ph))
        h = -upper(-(t+(q-t)*ph))
        B = -upper(-(v+4*q*q*B/(1-B)))
        if B >= 1:
            return "slope >= 1"
    # A universal w would have to be below this rational upper bound.
    w_max = (1-B)/(1+3*B)
    rad = (1-s**3)**2-s**4*(1-s)**2
    lhs = s**3+s**4-2*w_max
    require(lhs > 0 and lhs*lhs > rad >= 0, "universal w still possible")
    return "w_min > graph limit"


def fixed_rows():
    print("Depth | p | w | floor(10^8 times slack) | obstruction at p - 10^-6")
    for d, p, w in ROWS:
        s, q, t = local(Q(p))
        terminal(s, Q(w))
        gap = solve_rows(d, q, t, Q(w))
        print(d, p, w, gap*10**8//1, lower_test(d,Q(p)-Q(1,10**6)), sep=" | ")


def uniform(p, h):
    _, q, t = local(p)
    require(0 < h < 1 and 2*q < 1, "uniform range")
    ph = h*(2-h)
    hgap = h-(t+(q-t)*ph)
    v = t+(q*q-t)*ph
    vgap = (1-2*q)**2-v
    require(hgap > 0, "uniform h supersolution")
    require(vgap > 0, "uniform cone slack")
    D = ((1-2*q)+v/(1-2*q))/2
    require(2*q+D < 1 and v+2*q*D < D, "uniform positive vector")
    print("All depths | p =", p, "| h slack =", hgap, "| v slack =", vgap)


def uniform_lower():
    p, h = Q("0.40695026"), Q("0.08938976")
    _, q, t = local(p)
    ph = h*(2-h)
    require(2*q < 1 and 0 < h < t+(q-t)*ph, "lower fixed-point comparison")
    require(t+(q*q-t)*ph > (1-2*q)**2, "lower limiting slope")
    print("Forward graph | limiting threshold in (0.40695026, 0.40695027)")


def bits(mask):
    while mask:
        b = mask & -mask
        yield b.bit_length()-1
        mask ^= b


def component(root, edges, mask):
    seen = 1 << root
    changed = True
    while changed:
        old = seen
        for i in bits(mask):
            a, b, _ = edges[i]
            pair = (1 << a) | (1 << b)
            if seen & pair:
                seen |= pair
        changed = seen != old
    return seen


def choices(active, q, t):
    if not active:
        return [(0, 1-t), (3, t)]
    return [(0, (1-q)**2), (1, q*(1-q)), (2, q*(1-q)), (3, q*q)]


def pop(x):
    return bin(x).count("1")


def graph_check():
    # Two first-layer gates feed BOTH middle gates. At the top there
    # are two parallel horizontal possibilities. Their union is replaced
    # by one equivalent edge. Both local minima may have a common ancestor.
    _, q, t = local(Q("0.274"))
    w = 1-(1-Q("0.0302"))**2
    es = [(0,2,1), (0,3,1), (1,2,1), (1,3,1),
          (2,4,1), (2,5,1), (3,4,1), (3,5,1), (4,5,0)]
    outcomes = {}
    for (a,pa),(b,pb) in product(choices(False,q,t), repeat=2):
        opts = choices(bool(a or b),q,t)
        for (c,pc),(d,pd),(e,pe) in product(opts,opts,[(0,1-w),(1,w)]):
            mask = a | (b<<2) | (c<<4) | (d<<6) | (e<<8)
            outcomes[mask] = pa*pb*pc*pd*pe
    require(sum(outcomes.values()) == 1, "graph normalization")
    v = t+(q*q-t)*t*(2-t)
    h = t+(q-t)*t*(2-t)
    require(sum(pr for m,pr in outcomes.items() if m & 48 == 48) == v,
            "second-layer joint edge probability")
    require(sum(pr for m,pr in outcomes.items() if m & 240 == 240) > v*v,
            "example must have dependent minima")
    # For each nonempty marked set compare its actual probability of
    # being connected with the sum of tree costs with all leaves marked.
    trees = []
    for mask in range(1, 1 << len(es)):
        if pop(mask) > 5:
            continue
        indeg, outdeg, deg = [0]*6,[0]*6,[0]*6
        vertices = 0
        weight = Q(1)
        for j in bits(mask):
            a,b,vertical = es[j]
            vertices |= (1<<a) | (1<<b)
            deg[a] += 1
            deg[b] += 1
            if vertical:
                outdeg[a] += 1
                indeg[b] += 1
            else:
                weight *= w
        if pop(mask)+1 != pop(vertices) or component(a,es,mask) != vertices:
            continue
        for j in range(4):
            if indeg[j]:
                weight *= q**outdeg[j]
            elif outdeg[j]:
                weight *= t if j < 2 else (h if outdeg[j] == 1 else v)
        leaves = sum(1<<j for j in range(6) if deg[j]==1)
        trees.append((vertices,leaves,weight))
    checks = 0
    for marks in range(1,64):
        if pop(marks) < 2:
            continue
        root = next(bits(marks))
        true = sum(pr for m, pr in outcomes.items()
                   if marks & ~component(root,es,m) == 0)
        bound = sum(c for vs,ls,c in trees if not (marks & ~vs or ls & ~marks))
        require(true <= bound, "marked-tree union bound")
        checks += 1
    print("Dependent graph |", len(outcomes), "outcomes |", len(trees),
          "trees |", checks, "marked-set bounds")



def span(rows):
    result = [0]
    for r in rows:
        result += [x ^ r for x in result]
    return result


def parity(x):
    return pop(x) % 2


def triorthogonal(Hrows, Lrows):
    rows = Hrows+Lrows
    require(len(set(span(rows))) == 1 << len(rows), "row independence")
    require(all(not parity(x) for x in Hrows) and all(parity(x) for x in Lrows),
            "even and odd rows")
    require(all(not parity(x & y) for x,y in combinations(rows,2)), "pair overlap")
    require(all(not parity(x & y & z) for x,y,z in combinations(rows,3)), "triple overlap")


def magic_check():
    # m=6, one even check, two odd rows with overlapping support on
    # the check. Fixed phase S_0 CZ_{1,5}. Integer masks use bit 0 first.
    Hrows, Lrows = [0b001111], [0b010011, 0b101100]
    triorthogonal(Hrows,Lrows)
    H, L = span(Hrows), span(Lrows)
    N = 64
    K = len(L)

    def fixed(x):
        return 2*(x&1) + 4*((x>>1)&1)*((x>>5)&1)

    def phase(y, x):
        return (pop(y ^ x)+fixed(y ^ x)) % 8

    # Recover B_y(h,x) directly from the ratio of four complex phases
    # in Z[omega], using integer exponents modulo eight.
    def cross(y, x):
        diff = (phase(y,x^H[1])-phase(y,x)-phase(y,H[1])+phase(y,0))%8
        require(diff in (0,4), "ratio outside signed phases")
        return diff//4

    def diag(y, x):
        # For these rows the diagonal B_raw(h,h)=wt(h)/2 is even,
        # the extension on the logical block is zero, and S_0 contributes.
        return parity(y & x) ^ (x & 1)

    def space(y, E):
        table = {}
        for a,l in enumerate(L):
            for h in H:
                x = l ^ h
                if (x & E) or cross(y,x):
                    continue
                val = diag(y,x)
                require(a not in table or val == table[a], "ambiguous diagonal")
                table[a] = val
        require(0 in table and len(table) in (1,2,4), "logical subspace")
        return table

    f = {}
    for y in range(N):
        if y in f:
            continue
        beta = space(y,0)
        b = next(b for b in range(K)
                 if all(parity(b & a) == value for a,value in beta.items()))
        for a,l in enumerate(L):
            f[y ^ l] = b ^ a
    require(all(list(f.values()).count(b) == N//K for b in range(K)),
            "unbalanced extension")

    def coherence(y, E, a, b, syndrome):
        # Sum unnormalized off-diagonal density entry over hidden phase
        # errors. Averaging kills exactly terms disagreeing on E.
        # omega^4=-1, and 1,omega,omega^2,omega^3 form a rational basis.
        coeff = [0]*4
        for i,j in product(range(2), repeat=2):
            x, z = L[a]^H[i], L[b]^H[j]
            if (x ^ z) & E:
                continue
            power = (phase(y,x)-phase(y,z) + 4*syndrome*(i^j)) % 8
            coeff[power%4] += 1 if power < 4 else -1
        return coeff

    counts = [0,0,0]
    collisions = Q(0)
    inverse_size = Q(0)
    zeros = 0
    for E in range(N):
        shifts = span([1<<i for i in bits(E)])
        for y in range(N):
            beta = space(y,E)
            r = 2 - (len(beta).bit_length()-1)
            counts[r] += 1
            # All completions must agree on V(y,E).
            values = [f[y^e] for e in shifts]
            require(all(parity(val&a) == sign
                        for val in values for a,sign in beta.items()), "subcube diagonal")
            require(len(set(values)) <= 2**r, "affine list")
            collisions += Q(values.count(f[y]), len(values))
            inverse_size += Q(1, 2**r)
            for a,b in combinations(range(K),2):
                if a^b not in beta:
                    for syndrome in (0,1):
                        require(not any(coherence(y,E,a,b,syndrome)), "forbidden coherence")
                        zeros += 1
    # E uniform gives p=1/2. Cube both sides of 2^(-k/3) to stay rational.
    collisions /= N*N
    inverse_size /= N*N
    require(inverse_size <= collisions and collisions**3 <= Q(1,K),
            "collision estimate")
    require(all(counts) and zeros > 0, "nontrivial magic instance")
    print("Magic projection | r=0,1,2 counts =", counts,
          "| exact zero coherences =", zeros)
    print("p = 1/2 | E[2^-r] =", inverse_size, "| collision =", collisions,
          "| collision^3 <= 1/4")


def fifteen_to_one():
    # The even rows evaluate four linear coordinates at the 15 nonzero
    # points of F_2^4. The logical row is constant. B_0(H,G)=0.
    rows = [sum(1 << (i-1) for i in range(1,16) if i & (1 << j))
            for j in range(4)]
    logical = (1 << 15)-1
    triorthogonal(rows,[logical])
    H, G = span(rows), span(rows+[logical])
    require(all(pop(x&h)%4 == 0 for x in G for h in H), "15-site phase")
    seen = set()
    hist = {1:0, 2:0, 4:0, 8:0, 16:0}
    failed = [0]*15
    for y in range(1<<15):
        if y in seen:
            continue
        seen.update(y^g for g in G)
        candidates = [logical^h for h in H
                      if all(not parity(y&(logical^h)&u) for u in rows)]
        require(len(candidates) in hist, "logical representatives")
        hist[len(candidates)] += 1
        # V(y,{i}) is zero iff EVERY allowed representative uses i.
        forced = logical
        for x in candidates:
            forced &= x
        for i in bits(forced):
            failed[i] += 1
    require(len(seen)==32768 and list(hist.values())==[448,420,140,15,1],
            "15-site coset enumeration")
    require(failed == [322]*15 and sum(failed)==4830, "15-site singleton count")
    print("15-to-1 | cosets by number of representatives =", hist,
          "| r=1 singleton pairs =", sum(failed), "of", 1024*15)


def main():
    fixed_rows()
    uniform(Q("0.40695027"), Q("0.08938973"))
    uniform_lower()
    graph_check()
    magic_check()
    fifteen_to_one()
    negative("reduce w at depth 3", lambda: terminal(Q("0.8003"), Q("0.226")),
             "terminal PPT certificate")
    negative("increase w at depth 3",
             lambda: solve_rows(3,*local(Q("0.1997"))[1:],Q("0.227")),
             "terminal slope")
    negative("wrong uniform bound", lambda: uniform(Q("0.406951"),Q("0.09")),
             "uniform cone slack")
    # Three even rows with pairwise even but odd triple overlap.
    negative("odd triple", lambda: triorthogonal([15,51,85],[128]), "triple overlap")
    print("PASS | finite certificates and exhaustive examples | 4 negative controls")


if __name__ == "__main__":
    main()

