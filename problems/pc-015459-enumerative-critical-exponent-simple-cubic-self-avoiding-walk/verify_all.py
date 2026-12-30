"""Deterministic finite audits for PC-15459. No file or network input."""
from fractions import Fraction as F
from itertools import product

ORIGIN = (0, 0, 0)
STEPS = (1, -1, 2, -2, 3, -3)


class Rejected(Exception):
    pass


def check(test, label):
    if not test:
        raise Rejected(label)


def move(p, d):
    q = list(p)
    q[abs(d) - 1] += 1 if d > 0 else -1
    return tuple(q)


def sites(w, root=ORIGIN):
    out = [root]
    for d in w:
        out.append(move(out[-1], d))
    return out


def flip(w):
    return tuple(-d if abs(d) == 1 else d for d in w)


def rev(w):
    return tuple(-d for d in reversed(w))


def bridge(w, strict_end=False):
    p = sites(w)
    check(len(set(p)) == len(p), "self-contact")
    check(all(0 < a[0] <= p[-1][0] for a in p[1:]), "bridge levels")
    if strict_end:
        check(all(a[0] < p[-1][0] for a in p[:-1]), "last level")
    return p[-1]


def levels(w):
    a = [0]
    for d in w:
        a.append(a[-1] + (d if abs(d) == 1 else 0))
    return a


def last(a, v):
    return len(a) - 1 - a[::-1].index(v)


def arms(w):
    x = levels(w)
    cut = last(x, min(x))
    return (1,) + rev(w[:cut]), w[cut:]


def join(left, right):
    check(left[:1] == (1,), "arm step")
    return rev(left[1:]) + right


def peel(w, first=False):
    x = levels(w)
    check(w and min(x[1:]) > 0, "strict arm")
    h = max(x)
    i = x.index(h) if first else last(x, h)
    tail = flip(w[i:])
    a = levels(tail)
    check((not tail or min(a[1:]) > 0) and max(a) < h, "strict tail")
    return w[:i], tail, h


def unfold(w):
    flat = ()
    hs = []
    while w:
        b, w, h = peel(w)
        flat += b
        hs.append(h)
    check(all(a > b for a, b in zip(hs, hs[1:])), "decreasing")
    return flat, hs


def fold(w, hs):
    x = levels(w)
    start = height = 0
    word = ()
    for j, h in enumerate(hs):
        height += h
        stop = last(x, height)
        piece = w[start:stop]
        word += flip(piece) if j % 2 else piece
        start = stop
    check(start == len(w), "unfold split")
    return word


def cyclesave(w):
    p = sites(w)
    check(len(w) >= 2 and p[-1] == ORIGIN and len(set(p)) == len(w), "cycle")
    x = [a[0] for a in p[:-1]]
    i = x.index(min(x))
    j = x.index(max(x)) if max(x) != min(x) else (i + 1) % len(w)
    rot = w[i:] + w[:i]
    m = (j - i) % len(w)
    a, b = (1,) + rot[:m], (1,) + rev(rot[m:])
    bridge(a)
    bridge(b)
    return a + b, (len(a), len(b), i)


def cycleload(w, data):
    a, b, i = data
    check(len(w) == a + b and w[0] == w[a] == 1, "cycle lengths")
    rot = w[1:a] + rev(w[a+1:])
    return rot[-i:] + rot[:-i]


def save_stack(w):
    stack = [ORIGIN]
    edges = []
    saved = []
    meta = []
    for d in w:
        q = move(stack[-1], d)
        if q not in stack:
            stack.append(q)
            edges.append(d)
            continue
        i = stack.index(q)
        flat, data = cyclesave(tuple(edges[i:]) + (d,))
        saved.extend(flat)
        meta.append((i, data))
        del stack[i+1:]
        del edges[i:]
    bridge(edges)
    out = tuple(edges + saved)
    check(len(out) == len(w) + 2 * len(meta), "erasure cost")
    return out, (len(edges), meta)


def load_stack(out, record, forward=False):
    p, meta = record
    w = out[:p]
    loops = []
    for i, data in meta:
        q = p + sum(data[:2])
        loops.append((i, cycleload(out[p:q], data)))
        p = q
    check(p == len(out), "stack length")
    for i, loop in (loops if forward else reversed(loops)):
        check(0 <= i <= len(w), "insertion site")
        w = w[:i] + loop + w[i:]
    return w


def save_arm(w, threshold, connector):
    prefix = ()
    cuts = []
    while w:
        b, tail, _ = peel(w)
        if len(b) <= threshold:
            raw = tail + connector + b
            body, record = save_stack(raw)
            hits = len(set(sites(tail)) & set(sites(connector + b, sites(tail)[-1])))
            check(len(record[1]) < hits, "hit count")
            return prefix + body, (cuts, (len(tail), len(connector), len(b), record))
        prefix += b
        cuts.append(len(b))
        w = tail
    return prefix, (cuts, None)


def load_arm(w, data):
    cuts, more = data
    start = 0
    parts = []
    for size in cuts:
        parts.append(w[start:start+size])
        start += size
    arm = con = ()
    if more is not None:
        t, q, b, record = more
        raw = load_stack(w[start:], record)
        check(len(raw) == t + q + b, "reordered lengths")
        con = raw[t:t+q]
        arm = raw[t+q:] + flip(raw[:t])
    else:
        check(start == len(w), "arm exhausted")
    for part in reversed(parts):
        arm = part + flip(arm)
    return arm, con


def enumerate_walks(n, w=(), p=ORIGIN, visited=None):
    if visited is None:
        visited = {ORIGIN}
    yield w
    if len(w) == n:
        return
    for d in STEPS:
        q = move(p, d)
        if q not in visited:
            visited.add(q)
            yield from enumerate_walks(n, w + (d,), q, visited)
            visited.remove(q)


def audit_walks():
    count = [0] * 8
    bridges = [0] * 8
    loops = erased = 0
    for w in enumerate_walks(7):
        count[len(w)] += 1
        x = levels(w)
        if not w or min(x[1:]) > 0 and max(x) == x[-1]:
            bridges[len(w)] += 1
        l, r = arms(w)
        a, ha = unfold(l)
        b, hb = unfold(r)
        check(bridge(a+b)[0] >= max(x) - min(x), "range transfer")
        check(join(fold(a, ha), fold(b, hb)) == w, "two arms")
        # A scaled-down encoding with a unit connector and exact padding.
        left, dl = save_arm(l, 4, (1,))
        right, dr = save_arm(r, 4, (1,))
        g = len(w) + 20 - len(left) - len(right)
        check(g >= 0, "padding budget")
        out = left + right + (1,) * g
        bridge(out)
        check(len(out) == len(w) + 20, "output length")
        t = len(left)
        ll, pl = load_arm(out[:t], dl)
        rr, pr = load_arm(out[t:len(out)-g], dr)
        check(join(ll, rr) == w, "word recovery")
        for con, data in ((pl, dl), (pr, dr)):
            check(con == (() if data[1] is None else (1,)), "connector recovery")
            if data[1]:
                erased += len(data[1][-1][1])
        p = sites(w)[-1]
        if sum(map(abs, p)) == 1:
            d = next(d for d in STEPS if move(p, d) == ORIGIN)
            cycle = w + (d,)
            flat, rec = cyclesave(cycle)
            check(cycleload(flat, rec) == cycle, "rooted cycle")
            loops += 1
    check(count == [1, 6, 30, 150, 726, 3534, 16926, 81390], "cubic counts")
    check(erased > 0, "exercise full erasure codec")
    print("SAW counts n=0..7", *count)
    print("Bridge counts n=0..7", *bridges)
    print("Two-arm and padded codec round trips", sum(count),
          "rooted cycles", loops, "erasures", erased)


def audit_pairs():
    half, bs = [], []
    for w in enumerate_walks(5):
        x = levels(w)
        if not w or min(x[1:]) > 0:
            half.append((w, max(x)))
            if w and x[-1] == max(x):
                bs.append((w, max(x)))
    total = active = max_erasures = 0
    for t, h in half:
        root = sites(t)[-1]
        for b, height in bs:
            if height < h:
                continue
            for p in ((1,), (1, 2, 1)):
                raw = t + p + b
                out, record = save_stack(raw)
                bridge(out)
                check(load_stack(out, record) == raw, "pair recovery")
                j = len(set(sites(t)) & set(sites(p+b, root)))
                num = len(record[1])
                check(num <= j - 1, "pair hits")
                total += 1
                active += int(num > 0)
                max_erasures = max(max_erasures, num)
    check(active and max_erasures >= 2, "nontrivial pairs")
    print("Tail/bridge/connector cases", total, "with erasure", active,
          "maximum erasures", max_erasures)


# Two different bridges of the same length and endpoint for geometric tests.
BLOCKS = ((1, 2, 3), (1, 3, 2))


def pair(i, j, reflect=True):
    a, b = BLOCKS[i], BLOCKS[j]
    if reflect:
        b = tuple(-d if abs(d) != 1 else d for d in b)
    w = a + b
    check(bridge(w) == (2, 0, 0), "pair displacement")
    check(all(max(abs(y), abs(z)) <= 3 for _, y, z in sites(w)), "pair tube")
    return w


def run(axis, d, seed):
    m, rem = divmod(d - 18, 2)
    check(m >= 0, "front padding")
    w = (1,) * 9
    for j in range(m):
        w += pair((seed+j) % 2, (seed+j//2) % 2)
    w += (1,) * (9 + rem)
    check(bridge(w, True) == (d, 0, 0), "axis progress")
    return tuple((1 if a > 0 else -1) * (1 + (abs(a)-1+axis) % 3) for a in w)


def box(s):
    return product(range(32*s, 33*s), range(16*s, 17*s), range(16*s, 17*s))


def stage(s, v, seed, straight=False):
    runs = [(0, 16*s), (1, v[1]), (2, v[2]), (0, v[0] - 16*s)]
    w = ()
    for q, (axis, d) in enumerate(runs):
        w += (axis+1,) * d if straight else run(axis, d, q + seed)
    check(bridge(w, True) == v, "stage displacement")
    return w


def audit_stages():
    check(len({pair(i, j) for i, j in product(range(2), repeat=2)}) == 4,
          "independent choices")
    count = 0
    for s in (3, 4, 5):
        for j, v in enumerate(box(s)):
            stage(s, v, j)
            count += 1
    # Fix the later word. Average over the earlier box exactly.
    s = 2
    initial = [stage(s, v, 0, True) for v in box(s)]
    later = stage(2*s, (128, 64, 64), 2)
    target = set(sites(initial[0] + later))
    total = 0
    shifts = [sites(w)[-1] for w in initial]
    for p in sites(later):
        translated = [tuple(a + b for a, b in zip(v, p)) for v in shifts]
        check(len(set(translated)) == s**3, "point probabilities")
        total += sum(q in target for q in translated)
    joint = sum(len(set(sites(later, v)) & target) for v in shifts)
    check(total == joint > 0 and total <= len(target)*(len(later)+1), "averaging")
    for w in initial:
        bridge(w + later, True)
    print("Four-run stages", count, "previous displacements", len(shifts),
          "exact mean hits", F(total, s**3))


def balances(a, b):
    # n^a budget and n^b terminal scale. Last-stage and terminal exponents.
    check(2 - a - 3*b <= a, "terminal balance")
    check(1 + 2*b - 4*a <= a, "stage balance")


def fixed_constants():
    a, b = F(7, 19), F(8, 19)
    balances(a, b)
    check(2 - a - 3*b == 1 + 2*b - 4*a == a, "tight powers")
    check(F(2, 5) - a == F(3, 95), "improvement")
    check(a / (1-a) == F(7, 12), "susceptibility power")
    # exp(8) > 2592, exp(2) > 6 by lower Taylor sums.
    for z, lower in ((8, 2592), (2, 6)):
        term = total = F(1)
        for j in range(1, 21):
            term *= F(z, j)
            total += term
        check(total > lower, "Taylor lower bound")
    check(3*6*2**2*6**2 == 2592 and 8+12+3 <= 100, "block cost")
    check(4*(2*17+8) <= 200 and 4*200*17//2 == 6800, "runs")
    check(2*6**4 > 7**4, "geometric ratio")
    check(6800*7 + 64*4 + 134 < 50000, "weight constant")
    check(F(1, 3)+16*2 <= 33 and 201*8 == 1608, "geometric sum")
    check(68 + 1608*2*33 + 4 <= 107000, "contact constant")
    check(2*107000 < 220000, "Markov cutoff")
    check(1+800+880000 < 2**32, "length budget")
    # Bounds on record field count and log weights per unit of X^7.
    check(16+2+4*440000 <= 1761000, "record fields")
    c1 = 1761000*20*2
    c2 = 2*50000 + 2 + 100 + 2*(1+880000)
    c3 = 75000000
    check(c1 == 70440000 and c2 <= 2000000 and c1+c2 <= c3, "finite constant")
    check(16*19-4 == 300 and c3*(2**7) == 9600000000, "length conversion")
    print("Exact powers", a, b, "gain", F(2, 5)-a, "scalar bounds OK")
    print("Finite-scale log constant", c3, "converted constant", c3*128)


def audit_scale(k, pad_power=14):
    X = 1 << k
    n, r, M, H = X**19 // k, (X**7+k-1)//k, X**12, X**8
    prev = X**6
    length = 67*prev
    cost = 134*prev
    hits = F(length + 1)
    sum_u, sum_inverse = F(0), F(0)
    for j in range(1, 2*k+1):
        s = X**6 << j
        u = 1 << max(0, (3*j - 2*k + 3)//4)
        L = u**6+1
        check(2*prev == s and L <= s and u <= X, "run feasibility")
        check(X**4*s**3 <= H**3*u**4 <= H**3 + 16*X**4*s**3, "rounding")
        # Worst-case stage bound uses only h >= u^2.
        q = 200*s*u**4
        length += q
        cost += F(6800*s, u) + 64*L
        hits += F((n+1)*(q+1), prev**3)
        sum_u += F(u**4, s**2)
        sum_inverse += F(s, u)
        prev = s
    check(prev == H, "last scale")
    hits += F((n+1)*(M+1), H**3)
    check(sum_u*X**12 <= 33 and sum_inverse <= 7*X**7, "sums")
    check(cost <= 50000*X**7 and length <= 400*M, "connector bounds")
    check(hits*k <= 107000*X**7 and 2*hits <= 220000*r, "hit bound")
    check((n+1)//M <= 2*r and k*r <= 2*X**7, "records")
    check(n + X**pad_power + 2 <= X**20, "record range")
    check(1+800*M+880000*r <= X**pad_power, "padding capacity")
    check(X**pad_power <= X**14, "padding weight")


def negative(name, expected, test):
    try:
        test()
    except Rejected as err:
        if str(err) != expected:
            raise
        print("REJECT", name, "->", expected)
        return
    raise RuntimeError("surviving mutation: " + name)


def wrong_root():
    w = (-1, 2, 1, -2)
    out, (a, b, i) = cyclesave(w)
    check(cycleload(out, (a, b, 0)) == w, "cycle root")


def wrong_replay():
    w = (1, 1, 1, 1, 2, -1, -1, -1) + (1,)*4
    out, rec = save_stack(w)
    check(load_stack(out, rec) == w and len(rec[1]) == 3, "nested control")
    check(load_stack(out, rec, forward=True) == w, "replay order")


def wrong_box():
    projected = {(x, y, 0) for x, y, z in box(3)}
    check(len(projected) == 3**3, "translation support")


def main():
    fixed_constants()
    cases = list(range(16, 81)) + [96, 128, 256]
    for k in cases:
        audit_scale(k)
    print("Dyadic budgets verified at", len(cases), "k values, largest", max(cases))
    audit_walks()
    audit_pairs()
    audit_stages()
    negative("first maximum", "strict tail", lambda: peel((1, 2), True))
    negative("omit pair reflection", "pair displacement", lambda: pair(0, 1, False))
    negative("forget cyclic offset", "cycle root", wrong_root)
    negative("insert loops forwards", "insertion site", wrong_replay)
    negative("flatten displacement box", "translation support", wrong_box)
    negative("reduce scale exponent", "terminal balance",
             lambda: balances(F(7, 19), F(79, 190)))
    negative("raise scale exponent", "stage balance",
             lambda: balances(F(7, 19), F(81, 190)))
    negative("shrink padding", "padding capacity", lambda: audit_scale(16, 12))
    negative("inflate padding", "padding weight", lambda: audit_scale(16, 15))
    print("PASS finite audits and all 9 negative controls")


if __name__ == "__main__":
    main()
