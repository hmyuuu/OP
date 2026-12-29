#!/usr/bin/env python3
"""PC-15487. Exact finite checks of the formulas in proof.md. Standard library only."""
from itertools import product, combinations
from fractions import Fraction

def check(condition, *context):
    if not condition:
        raise AssertionError(context)

def words(length, alphabet="01"):
    return ["".join(w) for w in product(alphabet, repeat=length)]

def dp(x, y):
    """Full recurrence, two rows. Independent of the fast distance routine."""
    row = list(range(len(y) + 1))
    for i, c in enumerate(x, 1):
        prev, row = row, [i]
        for j, b in enumerate(y, 1):
            row.append(min(prev[j] + 1, row[-1] + 1, prev[j-1] + (c != b)))
    return row[-1]

def bit_ed(x, y):
    """Bit-vector unit edit distance. Bit 0 corresponds to x[0]."""
    if not x:
        return len(y)
    masks = {}
    for i, c in enumerate(x):
        masks[c] = masks.get(c, 0) | (1 << i)
    score = len(x)
    high = 1 << (score - 1)
    mask = (high << 1) - 1
    pos, neg = mask, 0
    for c in y:
        eq = masks.get(c, 0)
        v = eq | neg
        h = (((eq & pos) + pos) ^ pos) | eq
        plus, minus = neg | ~(h | pos), pos & h
        score += bool(plus & high) - bool(minus & high)
        plus, minus = (plus << 1) | 1, minus << 1
        pos = (minus | ~(v | plus)) & mask
        neg = v & plus
    return score

def variation(offsets):
    return sum(max(b - a, 0) for a, b in zip([0] + offsets, offsets + [0]))

def chain_score(x, y, charge=True):
    """Enumerate all ordered match subsets, including the empty chain."""
    n = len(x)
    best = 0
    for length in range(1, n+1):
        for ix in combinations(range(n), length):
            for iy in combinations(range(n), length):
                if all(x[i] == y[j] for i, j in zip(ix, iy)):
                    fee = variation([j-i for i, j in zip(ix, iy)]) if charge else 0
                    best = max(best, length - fee)
    return best

def changes(x):
    return sum(a != b for a, b in zip(x, x[1:]))

def exceptions(x, y):
    return sum(c not in "01" for c in x+y)

def hamming(x, y):
    return sum(a != b for a, b in zip(x, y))

def step_error(x):
    # Hamming distance to either orientation, allowing constant words.
    v = x.count("0")
    best = min(v, len(x)-v)
    for c in x:
        v += 1 if c == "1" else -1
        best = min(best, v, len(x)-v)
    return best

def equalize(a, b, guard=True):
    if len(a) < len(b):
        b1, a1 = equalize(b, a, guard)
        return a1, b1
    g = 4 * len(a)
    sep = "0"*g + "1"*g + "0"*g if guard else ""
    return a + sep, b + sep + "0"*(len(a)-len(b))

def panel(a, g):
    border = "0"*g + "1"*g
    return border + a + border

def guarded(a, b, p, guards=True):
    g = 2*len(a) if guards else 0
    return "0"*p + panel(a, g) + "0"*p, "1"*p + panel(b, g) + "1"*p

def build(a, b, k, extra=0, mutation=None):
    """The marker is #. Input symbol 2, if any, belongs to the source."""
    m = len(a)
    check(0 < m == len(b) and 0 <= k <= m and "#" not in a+b)
    g, r, length = 2*m, 10*m, 40*m
    h = 4*g+m
    w = h+2*r
    s = 2*length + 4*g + k + (mutation == "shift")
    n = 841*m + extra
    x, y = ["0"]*n, ["1"]*n
    for start in (0, 8*s):
        if start and mutation == "right":
            continue
        x[start:start+length] = "#"*length
        y[start+s:start+s+length] = "#"*length
    x[4*s:4*s+h] = panel(a, g)
    y[5*s:5*s+h] = panel(b, g)
    if mutation != "shield":
        y[4*s-r:4*s-r+w] = "#"*w
        x[5*s-r:5*s-r+w] = "#"*w
    check(len(x) == len(y) == n, "layout overflow")
    return "".join(x), "".join(y)

def sparse(z, r, extra=0, bumper=True):
    t = len(z)
    check(1 <= r <= t//2)
    a = "2"*r + "0"*(3*t-r) + z.replace("1", "2")
    a += ("2" if bumper else "1")*r + "1"*(2*t-r + extra)
    b = "1"*(2*t) + "2"*r + "1"*(2*t-r) + "0"*(2*t + extra)
    return a, b

def test_small():
    pairs = chains = 0
    for alphabet, limit in (("01", 6), ("012", 4)):
        for n in range(limit+1):
            for m in range(n+1):
                for x, y in product(words(n, alphabet), words(m, alphabet)):
                    e = dp(x, y)
                    check(bit_ed(x, y) == bit_ed(y, x) == e, "bit DP", x, y)
                    pairs += 1
                    d = n-e
                    if n == m:
                        r = exceptions(x, y)
                        check(max(changes(x), changes(y)) <= 2*d+1+2*r, "changes", x,y)
                        if n <= 4:
                            check(chain_score(x, y) == d, "chain", x, y)
                            chains += 1
                    if alphabet != "01" or not m:
                        continue
                    tail = x[n-m:]
                    prefix = x[:n-m]
                    if d < m:
                        check(changes(prefix)+bool(prefix) < 2*(d+1), "prefix", x,y)
                        check(changes(x)+1 <= 4*d+3, "long", x,y)
                    if changes(x)+1 >= 2*m:
                        check(d == m, "saturation", x,y)
                    check(max(changes(tail), changes(y)) <= 2*d+1, "suffix", x,y)
                    if n == m:
                        for t in range(1, n):
                            check(hamming(x[:-t], x[t:]) <= t+2*d, "shift", x,y,t)
                        check(step_error(x) <= 36*d, "step", x,y)
                        extreme = changes(x) <= 1 and hamming(x, y) == n
                    else:
                        extreme = changes(x) == changes(y) == 0 and x[0] != y[0]
                    check((d == 0) == extreme, "extremum", x,y)
    print(f"Scalar vs bit DP and structural bounds: {pairs} pairs")
    print(f"Explicit match-chain enumeration: {chains} equal-length pairs")

def test_pads():
    eq_count = pad_count = 0
    for alphabet, limit in (("01", 5), ("012", 3)):
        for n in range(limit+1):
            for m in range(n+1):
                for a, b in product(words(n, alphabet), words(m, alphabet)):
                    e = dp(a, b)
                    x, y = equalize(a,b)
                    check(len(x) == len(y) == 13*n and bit_ed(x,y) == e+n-m,
                          "equalization", a,b)
                    eq_count += 1
                    if n == m and n:
                        for p in (0, 1, 2*n, 9*n+1):
                            x,y = guarded(a,b,p)
                            check(bit_ed(x,y) == e+2*p, "guards", a,b,p)
                            pad_count += 1
    print(f"Length equalization: {eq_count} pairs")
    print(f"Two-sided guard identity: {pad_count} cases")

def test_sparse():
    count = 0
    for t in range(2, 11):
        for r in range(1, t//2+1):
            for z in words(t):
                a,b = sparse(z,r,t%6)
                check(exceptions(a,b) == 3*r + z.count("1"), "sparse count")
                check(len(a)-bit_ed(a,b) == max(0,r-z.count("1")), "sparse", z,r)
                count += 1
    print(f"Sparse weight identity: {count} cases")

def test_search():
    # Per-address amplitudes in units of 1/sqrt(q). Negate marked
    # amplitudes and reflect around their new mean, using rationals.
    count = 0
    for log_q in range(9):
        q = 1 << log_q
        rounds = 1
        while rounds**2 < 4*q:
            rounds *= 2
        for k in range(q+1):
            marked = other = Fraction(1)
            total = Fraction(0)
            for _ in range(rounds):
                check(k*marked**2 + (q-k)*other**2 == q, "norm", q,k)
                total += k*marked**2 / q
                mean = ((q-k)*other - k*marked)/q
                marked,other = 2*mean+marked, 2*mean-other
            success = (Fraction(k,q) + total/rounds)/2
            check(success >= Fraction(1,8) if k else success == 0, "search", q,k)
            count += 1
    print(f"Exact rational search probabilities: {count} cases")

def test_inequalities():
    # Exhaust the scalar charging inequalities for small integer offsets.
    count = 0
    for v,t in product(range(-64,65), repeat=2):
        check(v+max(0,-v)+max(0,t-v) >= max(0,t), "left", v,t)
        check(max(0,-v)+max(0,v-t) >= max(0,-t), "right", v,t)
        count += 1
    print(f"Anchor endpoint inequalities: {count} offset pairs")

def test_isolation():
    # Normalize the two costs to 0 (orthogonal) and 1 (otherwise).
    # Bits mark orthogonal pairs. Check both ends of the alignment sandwich
    # for all matrices with at most one active column, sizes 2 through 4.
    count = 0
    for n in range(2,5):
        for bits in range(1 << (n*n)):
            active = {i % n for i in range(n*n) if (bits >> i) & 1}
            if len(active) > 1:
                continue
            def price(i,j):
                return 1 - ((bits >> ((i%n)*n+j)) & 1)
            structured = min(sum(price(j+s,j) for j in range(n)) for s in range(n+1))
            partial = min(n-k + sum(price(i,j) for i,j in zip(ix,iy))
                          for k in range(n+1) for ix in combinations(range(2*n), k)
                          for iy in combinations(range(n), k))
            check(structured == partial == n-len(active), "isolation", n,bits)
            count += 1
    for h in range(1,513):
        den = 1 << (h-1).bit_length()
        # Probability of exactly one survivor is h*(den-1)^(h-1)/den^h.
        check(8*h*(den-1)**(h-1) >= den**h, "isolation probability", h)
    print(f"Isolated-column alignment bounds: {count} matrices, 512 probability checks")

def test_layout():
    total = hits = dense = 0
    for alphabet, limit in (("01", 4), ("012", 2)):
        for m in range(1, limit+1):
            for a,b in product(words(m, alphabet), repeat=2):
                e = dp(a,b)
                for k in range(m+1):
                    x,y = build(a,b,k)
                    score = len(x)-bit_ed(x,y)
                    check(score == max(0, m-e-k), "layout", a,b,k,score,e)
                    check(exceptions(x,y) == 218*m + exceptions(a,b), "marker count")
                    check(len(x) == 841*m, "length")
                    radius = 10*m
                    check(all(c not in y[max(0,i-radius):i+radius+1]
                              for i,c in enumerate(x)), "band", a,b,k)
                    if m == 1 and alphabet == "01":
                        check(dp(x,y) == len(x)-score, "independent full DP")
                        dense += 1
                    hits += score > 0
                    total += 1
    print(f"Shifted construction: {total} cases, {hits} positive, {dense} full scalar DP")
    # Verify absence of every match in the claimed band for a padded example.
    x,y = build("0101", "1010", 1, extra=107)
    for i, c in enumerate(x):
        check(c not in y[max(0,i-40):i+41], "band",i)
    check(len(x)-bit_ed(x,y) == 1, "extra padding")
    # Compose both reductions and check a full threshold search.
    a,b = "10","1"
    u,v = equalize(a,b)
    lo,hi = 0,len(u)
    trials = 0
    while lo < hi:
        k = (lo+hi)//2
        x,y = build(u,v,k)
        if bit_ed(x,y) == len(x):
            hi = k
        else:
            lo = k+1
        trials += 1
    check(len(u)-lo-abs(len(a)-len(b)) == dp(a,b), "composed reduction")
    print(f"Empty band, extra padding and composed search: passed ({trials} tests in search)")

def negative_controls():
    """Each mutant must fail its particular equality on an actual witness."""
    failed = []
    def reject(label, observed, target):
        check(observed != target, "mutant survived", label)
        failed.append(label)
        print(f"REJECT {label} (mutant {observed}, required {target})")
    reject("free shift on 01/10", chain_score("01","10",False), 2-dp("01","10"))
    reject("one copy of deficit in transition bound", changes("0101") <= 1+(4-dp("0101","1000")), True)
    reject("ignore saturated subsequence case", changes("01010101")+1 <= 4*(8-dp("01010101","1"))+3, True)
    x,y = equalize("10","1",False)
    reject("remove equalizing separator", dp(x,y), dp("10","1")+1)
    x,y = guarded("1","0",1,False)
    reject("remove panel guards",dp(x,y),dp("1","0")+2)
    x,y = sparse("01",1,bumper=False)
    reject("remove reverse-shift protection",len(x)-dp(x,y),0)
    for mode in ("shield","right","shift"):
        x,y = build("0","0",0,mutation=mode)
        reject("alter layout "+mode, len(x)-bit_ed(x,y),1)
    check(len(failed) >= 5)
    print(f"Negative controls rejected: {len(failed)}/{len(failed)}")

if __name__ == "__main__":
    print("PC-15487 | deterministic integer and rational checks")
    test_small()
    test_search()
    test_pads()
    test_sparse()
    test_inequalities()
    test_isolation()
    test_layout()
    negative_controls()
    print("PASS")
