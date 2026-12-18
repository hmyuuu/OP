"""Backtracking search for cyclotomic d1u maps f: Z_d -> (F_q, +).

Structure: e = d/h, K = <e> <= Z_d (order h), zeta in F_q^* of order h (h | q-1).
Write x = eps + j*e (0 <= eps < e, 0 <= j < h). Set f(x) = c_eps * zeta^j, c_eps in F_q^*.
Then f(x+a) - f(x) = lambda_{eps,a} * zeta^j, with lambda_{eps,a} = c_{eps'} zeta^{j'} - c_eps,
where eps + a = eps' + j' e (mod d). f is d1u iff, for every a != 0, the e values
lambda_{eps,a} are nonzero and lie in distinct cosets of <zeta> in F_q^*.
This "iff" needs h >= 2. The case h = 1 is NOT a general d1u search: it forces c_eps != 0,
and a general d1u map may take the value 0.

Usage: python cyclo.py d q h [max_solutions]
Output: JSON lines; f given as F_q elements in coordinates over F_p (B = Z_p^k).
"""
import sys, json, itertools, time


def find_primitive_poly(p, k):
    # monic degree-k polynomial over F_p whose root generates F_q^*; coefficients low->high
    q = p ** k
    for coeffs in itertools.product(range(p), repeat=k):
        poly = list(coeffs) + [1]
        if poly[0] == 0:
            continue
        # compute powers of x modulo poly
        cur = [0] * k
        cur[0] = 1
        seen = set()
        ok = True
        for i in range(1, q):
            # multiply cur by x
            top = cur[-1]
            cur = [0] + cur[:-1]
            cur = [(cur[t] - top * poly[t]) % p for t in range(k)]
            tup = tuple(cur)
            if tup == tuple([1] + [0] * (k - 1)) and i < q - 1:
                ok = False
                break
        if ok and tuple(cur) == tuple([1] + [0] * (k - 1)):
            return poly
    raise ValueError("no primitive polynomial")


class GF:
    def __init__(self, p, k):
        self.p, self.k, self.q = p, k, p ** k
        poly = find_primitive_poly(p, k) if k > 1 else None
        # exp table: exp[i] = g^i as coordinate tuple; element index = integer encoding
        self.exp = []
        if k == 1:
            g = next(g for g in range(2, p) if len({pow(g, i, p) for i in range(p - 1)}) == p - 1) if p > 2 else 1
            for i in range(p - 1):
                self.exp.append(pow(g, i, p))
        else:
            cur = [1] + [0] * (k - 1)
            for i in range(self.q - 1):
                self.exp.append(sum(c * p ** t for t, c in enumerate(cur)))
                top = cur[-1]
                cur = [0] + cur[:-1]
                cur = [(cur[t] - top * poly[t]) % p for t in range(k)]
        self.log = {v: i for i, v in enumerate(self.exp)}
        assert len(self.log) == self.q - 1

    def coords(self, v):
        return [(v // self.p ** t) % self.p for t in range(self.k)]

    def sub(self, u, v):  # u - v, integer encodings
        cu, cv = self.coords(u), self.coords(v)
        return sum(((a - b) % self.p) * self.p ** t for t, (a, b) in enumerate(zip(cu, cv)))


def search(d, q, h, max_sol=1, time_limit=1e9):
    p = next(r for r in range(2, q + 1) if q % r == 0)
    k = 0
    t = q
    while t > 1:
        t //= p
        k += 1
    F = GF(p, k)
    assert (q - 1) % h == 0 and d % h == 0
    e = d // h
    ncos = (q - 1) // h
    # zeta = g^{(q-1)/h}; elements as log values; c_eps stored as log values
    zl = (q - 1) // h
    # precompute for each a, eps: (eps', j')
    trans = {}
    for a in range(1, d):
        trans[a] = [((eps + a) % d % e, (eps + a) % d // e) for eps in range(e)]
    # subtraction in log form: lam = c_{eps'} * zeta^{j'} - c_eps
    subtab = {}
    for x in range(q - 1):
        for y in range(q - 1):
            v = F.sub(F.exp[x], F.exp[y])
            subtab[(x, y)] = None if v == 0 else F.log[v]
    # constraints indexed by the max eps index involved, for incremental checking
    cons_by_last = [[] for _ in range(e)]
    for a in range(1, d):
        for eps in range(e):
            ep, jp = trans[a][eps]
            cons_by_last[max(eps, ep)].append((a, eps, ep, jp))
    sols = []
    c = [None] * e
    used = {}  # (a, coset) -> count
    t0 = time.time()
    nodes = [0]

    def rec(i):
        if len(sols) >= max_sol or time.time() - t0 > time_limit:
            return
        if i == e:
            sols.append(list(c))
            return
        cand = [0] if i == 0 else range(q - 1)
        for v in cand:
            nodes[0] += 1
            c[i] = v
            added = []
            ok = True
            for (a, eps, ep, jp) in cons_by_last[i]:
                lam = subtab[((c[ep] + jp * zl) % (q - 1), c[eps])]
                if lam is None:
                    ok = False
                    break
                key = (a, lam % ncos)
                if used.get(key, 0):
                    ok = False
                    break
                used[key] = 1
                added.append(key)
            if ok:
                rec(i + 1)
            for key in added:
                used[key] = 0
            c[i] = None
            if len(sols) >= max_sol:
                return

    rec(0)
    out = []
    for s in sols:
        f = []
        for x in range(d):
            eps, j = x % e, x // e
            f.append(F.coords(F.exp[(s[eps] + j * zl) % (q - 1)]))
        out.append(f)
    return out, nodes[0], time.time() - t0, F


if __name__ == "__main__":
    d, q, h = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    if h < 2 or d % h or (q - 1) % h:
        sys.exit("need h >= 2, h | d and h | q-1")
    ms = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    tl = float(sys.argv[5]) if len(sys.argv) > 5 else 1e9
    sols, nodes, dt, F = search(d, q, h, ms, tl)
    B = [F.p] * F.k
    print(json.dumps({"d": d, "q": q, "h": h, "B": B, "found": len(sols), "nodes": nodes,
                      "seconds": round(dt, 2), "complete": dt < tl, "f": sols[0] if sols else None}))
