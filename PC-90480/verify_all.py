#!/usr/bin/env python3
"""Finite certificate for the lower bounds in proof.md, Python 3.9+.
Usage: python3 verify_all.py
       python3 verify_all.py --dump   # list the public trees in plain text
Only the policy proposals use floating point. All accept/reject arithmetic
for rates and interval comparisons is integer arithmetic.
"""
import base64
from functools import lru_cache
from math import comb as C, log2
import sys
import zlib

if not __debug__:
    raise SystemExit("re-run without -O")

def require(test, msg):
    if not test:
        raise ValueError(msg)

S = 10**13
FINE = 10**31
def log_series(a, b):
    # Lower bound on FINE ln(a/b) for b <= a <= 2 b.
    require(0 < b <= a <= 2*b, "log domain")
    t = (a-b)*FINE//(a+b)
    u = t*t//FINE
    v = t
    s = 0
    for j in range(1, 62, 2):
        s += v//j
        v = v*u//FINE
    return 2*s

LN2 = log_series(2, 1)

@lru_cache(maxsize=100000)
def lg(a):
    # log2(a) in [lg(a),lg(a)+2] / S
    require(a > 0, "nonpositive argument")
    e = a.bit_length()-1
    b = 1 << e
    if a == b:
        return e*S
    u = log_series(a, b)
    lo = u*S//(LN2+10000)
    require((lo+2)*LN2 >= (u+10000)*S, "log interval")
    return e*S+lo

def logratio(a, b):
    return 0 if a == b else lg(a)-lg(b)-2

def hcount(counts):
    t = sum(counts)
    require(t > 0 and min(counts) >= 0, "entropy weights")
    return sum(w*logratio(t, w) for w in counts if w)//t

@lru_cache(None)
def lc(n, k):
    return lg(C(n,k))

def stop(n, m, l):
    return max(0, max(lc(n,m),lc(n,m-l))-lc(n,l)-2)

@lru_cache(None)
def weights(x, l, i):
    require(0 <= i <= x and 0 <= l <= x, "bad hypergeometric arguments")
    w = tuple((r, C(i,r)*C(x-i,l-r))
              for r in range(max(0,l-x+i), min(l,i)+1))
    require(sum(v for r,v in w) == C(x,l), "Vandermonde")
    return w

def flip(n, m, l):
    return n-m+l

def quantize(vals):
    t = sum(vals)
    return [round((a/t)*10**11) for a in vals]

def propose(rows, k, den):
    # Each row is (i, ((r,weight),...), lower expected child and log q score).
    # Exponentiated updates, solely to find a rational trial law.
    if len(rows) == 1:
        return [1]
    data = []
    for i,w,v in rows:
        a = [(i-r,t/den) for r,t in w]
        data.append((a,v/(den*S)))
    init = [v-sum(p*log2(p) for _,p in a) for a,v in data]
    best = max(init)
    pi = [2.0**(v-best) for v in init]
    for step in range(36):
        y = [0.0]*(k+1)
        for u,(a,_) in zip(pi,data):
            for j,p in a:
                y[j] += u*p
        logs = [log2(max(t,1.e-100)) for t in y]
        gain = [v-sum(p*logs[j] for j,p in a) for a,v in data]
        shift = max(gain)
        nxt = [u*2.0**(v-shift) for u,v in zip(pi,gain)]
        s = sum(nxt)
        pi = [t/s for t in nxt]
        if step and s > 0.9999999:
            break
    return quantize(pi)

def lower(rows, k, den, pi):
    require(len(pi)==len(rows) and all(type(v) is int and v>=0 for v in pi)
            and sum(pi)>0, "bad split law")
    hist = [0]*(k+1)
    total = 0
    for mass,(i,w,v) in zip(pi,rows):
        total += mass*v
        for r,t in w:
            hist[i-r] += mass*t
    require(sum(hist)==den*sum(pi), "survivor distribution")
    return hcount(hist) + total//sum(hist)

def soft_value(n, x, l, d, q, children):
    den = C(x,l)
    rows = []
    for i in range(max(0,x-n+d),min(x,d)+1):
        w = weights(x,l,i)
        score = 0
        for r,t in w:
            if r not in q:
                break
            a,b = children[r]
            left,right = a[i],b[x-i]
            if left is None or right is None:
                break
            score += t*(left+right+q[r])
        else:
            rows.append((i,w,score))
    if not rows:
        return None
    k = x-l
    pi = propose(rows,k,den)
    # Also try a point mass. The argmax below uses only integers.
    point = max(hcount([t for _,t in w])+v//den for _,w,v in rows)
    return max(point, lower(rows,k,den,pi))

def check_action(n, m, l, f, d, i):
    require(0 < l <= m <= n and f in (0,1), "invalid orientation or sector")
    x = flip(n,m,l) if f else m
    require(0 < d < n and 0 <= i <= d and 0 <= x-i <= n-d, "illegal cut")
    return x

def within_sector(n, x, l, v):
    k = x-l
    require(v <= lc(n,k)+2-lc(x,k), "sector ceiling exceeded")
    return v

@lru_cache(None)
def vector(n, m, l):
    # m is PUBLIC nominal weight. Entry u is for PRIVATE actual weight u.
    require(0 <= l <= m <= n, "invalid reference")
    if l == 0:
        return tuple(lc(n,u) for u in range(n+1))
    if 2*m > n+l:
        g = vector(n,flip(n,m,l),l)
        return (None,)*l + g[l:][::-1]
    act = SOFT.get((n,m,l))
    if act is None:
        return (None,)*l + tuple(stop(n,u,l) for u in range(l,n+1))
    f,d,i = act
    x = check_action(n,m,l,f,d,i)
    q = {}
    children = {}
    for r,t in weights(x,l,i):
        q[r] = logratio(t,C(x,l))
        children[r] = vector(d,i,r), vector(n-d,x-i,l-r)
    g = (None,)*l + tuple(soft_value(n,u,l,d,q,children) for u in range(l,n+1))
    require(g[x] is not None, "nominal protocol unavailable")
    for u in range(l,n+1):
        if g[u] is not None:
            within_sector(n,u,l,g[u])
    return (None,)*l + g[l:][::-1] if f else g

@lru_cache(None)
def block(n, m, l):
    require(0 <= l <= m <= n, "invalid sector")
    return within_sector(n,m,l,public_value(n,m,l))

def public_value(n, m, l):
    if l == 0:
        return lc(n,m)
    if m == n or m == l:
        return 0
    if 2*m > n+l:
        return block(n,flip(n,m,l),l)
    act = HARD.get((n,m,l))
    val = stop(n,m,l)
    if act is None:
        return val
    f,d,i = act
    if f == 2:
        return max(val,vector(n,m,l)[m])
    if f == 3:
        require(m-l==1, "one-survivor action")
        a,b = divmod(n,m)
        return max(val,((m-b)*lg(a)+b*lg(a+1))//m)
    x = check_action(n,m,l,f,d,i)
    v = sum(t*(block(d,i,r)+block(n-d,x-i,l-r)) for r,t in weights(x,l,i))
    return max(val,v//C(x,l))

def unpack(packed, soft):
    data = zlib.decompress(base64.b64decode(packed))
    size,rem = divmod(len(data),6)
    require(not rem and size > 0, "record length")
    out = {}
    for n,m,l,f,d,i in zip(*(data[u*size:(u+1)*size] for u in range(6))):
        require((n,m,l) not in out and 0 < l <= m < n and 2*m <= n+l, "bad index")
        if f < 2:
            check_action(n,m,l,f,d,i)
        else:
            require(not soft and f in (2,3) and d==i==0 and (f!=3 or m==l+1),
                    "bad terminal")
        out[n,m,l] = f,d,i
    return out

def bern(coef,h,d):
    # Bernstein coefficients in loss probability h/d.
    m = len(coef)-1
    return sum(C(m,l)*h**l*(d-h)**(m-l)*c for l,c in enumerate(coef))//d**m

def root(n,m):
    return [block(n,m,l)//n for l in range(m+1)]

def pretty(v):
    return f"{v//S}.{v%S:013d}"

@lru_cache(None)
def upper(h,d):
    # Tangent to H((1-p)x)-x H(p) in x at a rational point.
    if h==0:
        return S
    if h==d:
        return 0
    p = h/d
    u = p**(p/(1-p))
    b = 10**12
    a = round(b*u/(1+(1-p)*u))
    require(0 < a < b and 0 < h < d, "tangent domain")
    y = (d-h)*a
    t = d*b-y
    intercept = -logratio(t,d*b)
    slope = -((d-h)*logratio(y,t)//d)-hcount([h,d-h])
    return intercept + max(0,slope)

def four(c,d,prior):
    # Tangent -H(loss) at the output distribution at c/d.
    loss = [sum(prior[m]*C(m,l)*c**l*(d-c)**(m-l)*d**(4-m)
                for m in range(l,5)) for l in range(5)]
    require(sum(loss)==sum(prior)*d**4,"four-site law")
    logs = [logratio(v,sum(loss)) for v in loss]
    single = (None,0,hcount([1,2]),S,-S)
    # Elevate the terms of degrees m to Bernstein degree 4.
    out = []
    for j in range(5):
        total = 0
        for m,weight in enumerate(prior):
            for l in range(max(0,j+m-4), min(j,m)+1):
                v = lc(4,m) if not l else single[m] if l==1 else 0
                total += weight*C(m,l)*C(4-m,j-l)*(v+logs[l])
        out.append((hcount(prior)+total//(C(4,j)*sum(prior)))//4)
    return out

def margin(co,h,d,u,v):
    m = len(co)-1
    second = max(abs(a-2*b+c) for a,b,c in zip(co,co[1:],co[2:]))
    k = m*(m-1)*second
    err = (k+8*d*d-1)//(8*d*d)
    return min(10000*(bern(co,h,d)-err)-RATIO*u,
               10000*(bern(co,h+1,d)-err)-RATIO*v)

RATIO = 9514

def intervals(polys):
    d = 1000
    priors = [
        (104,306,352,198,41), (134,330,329,171,35),
        (160,345,310,151,34), (183,355,295,134,33),
        (187,357,292,132,33)]
    parts = []
    for h in range(900):
        u,v = upper(h,d),upper(h+1,d)
        if h<50:
            # Fixed input 1/2, reverse coherent information.
            a = h+1
            ent_hi = -((a*logratio(a,2*d)+(2*d-a)*logratio(2*d-a,2*d))//(2*d))
            gap = 10000*(S-ent_hi)-RATIO*max(u,v)
        else:
            candidates = []
            if h<450:
                candidates.extend(four(2*h+1,2*d,q) for q in priors)
            if h>=400:
                candidates.extend(polys.values())
            gap = max(margin(co,h,d,u,v) for co in candidates)
        parts.append((gap,h))
    gap,h = min(parts)
    print("minimum certified cell margin",pretty(gap//10000),"on cell",h,"of",d)
    require(gap>0, "uniform finite-cell test")
    g = 10000*(lg(3)//30)-RATIO*upper(9,10)
    require(g>0,"rail test")
    print("rail margin at 9/10",pretty(g//10000))
    print("certified uniform ratio >",RATIO,"/ 10000 on 0 < p < 1")

def negative_tests():
    for name,fn in [
        ("overfilled cut",lambda: check_action(9,4,1,0,2,3)),
        ("negative mass",lambda: lower([(0,((0,1),),0)]*2,0,1,[-1,2])),
        ("excess sector rate",lambda: within_sector(8,4,1,4*S)),
        ("obsolete midpoint",lambda: midpoint(303*S//1000))]:
        try:
            fn()
        except ValueError:
            print("negative control rejected:",name)
        else:
            raise RuntimeError("negative control accepted")

def midpoint(v):
    require(v > 30767*S//100000 and v > 3049031682*S//10**10, "midpoint floor")

def check_thirteen():
    # Conditional on a fixed first cut D (site symmetry).
    # Weight per S, lost site and second cut is proportional to
    # 24/(36*4) for the middle count, or 1/(1*6) for the extremes.
    from collections import Counter, defaultdict
    from itertools import combinations
    sites = frozenset(range(8))
    first = frozenset(range(4))
    groups = defaultdict(Counter)
    for choice in combinations(sites,4):
        occupied = frozenset(choice)
        i = len(occupied & first)
        if i%2:
            continue
        for e in occupied:
            held = occupied-{e}
            j = len(held & first)
            decoded = j+j%2
            require(i==decoded,"count decoding")
            bad = first if i-j else sites-first
            for pair in combinations(bad,2):
                sub = frozenset(pair)
                if i==2 and len(occupied & sub)!=1:
                    continue
                r = len(occupied & sub)-len(held & sub)
                require(r==int(e in sub),"loss localization")
                good = (bad-sub) if r else sub
                def symbol(z,count):
                    return (z-bad,z & good) if count==2 else None
                raw = symbol(occupied,i)
                require(raw==symbol(held,decoded),"key disagreement")
                groups[e,bad,sub,r][raw] += 1
    require(len(groups)==48 and all(len(c)==13 and set(c.values())=={1}
            for c in groups.values()), "key not uniform given Eve and transcript")
    print("eight sites: 48 conditional classes, 13 equiprobable symbols each")

@lru_cache(None)
def old_upper(n,m,l):
    # Upward bound on the unrestricted hard splitting recurrence for n<=8.
    if l == 0:
        return lc(n,m)+2
    if m==n or l==m:
        return 0
    ans = max(0, max(lc(n,m),lc(n,m-l))+2-lc(n,l))
    for x in (m,n-m+l):
        den = C(x,l)
        for i in range(1,x):
            for d in range(i,n-x+i+1):
                total = sum(t*(old_upper(d,i,r)+old_upper(n-d,x-i,l-r))
                            for r,t in weights(x,l,i))
                ans = max(ans,(total+den-1)//den)
    return ans

def main():
    if sys.argv[1:] == ['--dump']:
        print('table n m l f d i')
        for name,tab in [('soft',SOFT),('hard',HARD)]:
            for key,act in sorted(tab.items()):
                print(name,*key,*act)
        return
    negative_tests()
    check_thirteen()
    require(old_upper(8,4,1) < lg(12)+100 < lg(13), "old recurrence")
    print("eight-site hard recurrence upper", pretty(old_upper(8,4,1)))
    print("policy rows (soft, hard)",len(SOFT),len(HARD))
    small = vector(9,4,1)[4]
    require(small>4224*S//1000, "small protocol")
    print("n=9 m=4 one-loss lower",pretty(small))
    polys = {(n,m):root(n,m) for n,m in ROOTS}
    print("sector ceiling checks passed for evaluated public and private splits")
    for (n,m),co in polys.items():
        print("midpoint",n,m,pretty(bern(co,1,2)))
    midpoint(bern(polys[192,76],1,2))
    require(upper(1,2) < 321929*S//10**6, "upper benchmark")
    intervals(polys)
    print("PASS")

# Public policies. Six transposed unsigned byte columns n,m,l,f,d,i.
ROOTS = [[192, 74], [192, 76], [192, 78], [192, 79], [192, 80], [192, 81], [192, 82], [192, 84], [192, 86], [192, 88]]
SOFT = unpack("""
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
""", True)

HARD = unpack("""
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
Bc/TwfI6jt/z8IrxIoXylN33bLWRwmcry+vtSMUe0XA9oRLCjyl9E7e/uYk9/Bf0P5+ubkB1JLu7m3iyu7kp6v91sbtYP325
hULuYPB2+3qmEON5dtsaDvQN+yyldFCRo+74QshPnFOMLLIqHajhaWjMBvue+lCUasHk6VdLgOLVhaATQkPHnMKgDpddjMdk
qMBQT/bH1XmpN7e3Jc3i0aRQ1uU/OsAu94kkeVb93b0yf8eTQgq3f/byOxX776/2qs9ZpY7UBiCLZSMDvRoGw0kwHOBf+vi3
3Yz6RlMxI/UE+NbellDwQhaT3qTgv2kxnU4dDE9u13dqyhj/TZjXh8Jw+Q1ynq2Kb79dfbctv908f7n9XuwuXz//odyLNwdh
fVvIF/BVt0LNorBlS/mPZY6EHlrTTcWzu/L4deve3Tp3t+Hd7bP7L2OBGkNbHt4SG26rGWpf3Rv1/E6+KF++kC9/oIfMy7fy
HVrxXh0HJ/3GGVX8XO7rT9arb3eX5IfsYTVYGFaDBlD+xfcwAq9/fPUGVb6TP4n38sMPH7Udo6jS4kXHMFSHVTYvBxQ8vL1+
57wmX0rpH17rTW3OC+el873zKnj96jUdk6Su2xd3L198//LV69evX31B3a9foRPbN69/lG/k2w/vPspP8vNbKX9R83Q6qn3P
H2/evf3pza8fv3z47f3vP/1N/AHUj+i7/OkNf+vDz/KXD1J+kb/J37W/+fjlk/gs/i7+gaKfyCX99EF+LD99+vXzl5/F3z7/
Qez7E+XeocOU8R6VcF1ffpbydxD1j4bz+uXPT/KPX3/5U77/p7i7424s71/vf/rw/uPy0/Lz8ufPv3z69frL4rfD78/22R83
f//yj9/+65s/r96V//z5X+//58X/Wre3d7cvivuX5nvxEenPBWoJUUvxoJYvppbn33E9q+bl++pUaGLJR0I4DtXz+cuK6rkz
9Xz58zeq547r+Q4VPb9bPXZN6Fp9XH2afHaoQTefv3z92y0qevUH6nxQ0bPn35X/j4sIhJrK3375/de7L4/V9Iyqun3+8KuO
8w49e+98OHy8/pR//qSr+lpX9a5ZlaLSs2+5rvUdxWrVovePzhvnLdV1xXz78Gmt6iLxMHX9/UFd336D2jbPN83r9eaH1z/+
8ObHtySj73RtH49r+1ujtv8Wprabb77mCtG87fZuq7Xje6jFYxVKWVcoUeGvkG2pK5T/Ev8Dff3Pr6nKHR31wiy9/bdVSlVl
pTZfSOL/QSCuf2oT8H/HRMZ8
""", False)

if __name__ == "__main__":
    main()
