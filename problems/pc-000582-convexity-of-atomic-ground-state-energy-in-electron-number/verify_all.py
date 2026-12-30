"""PC-582. Exact algebra and constants accompanying proof.md. No data input."""
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, comb
from collections import defaultdict


class Rejected(Exception):
    pass


def check(condition, where):
    if not condition:
        raise Rejected(where)


# Each row is in units chosen in proof.md. Powers clear positive roots.
def constants(change=""):
    # n^3 delta >= a from n >= b, by coefficients in x=n-b.
    for a, b in [(F(3, 8), 1), (F(1, 2), 2)]:
        coeff = [b*(2*b+1)-2*a*(b+1)**2, 4*b+1-4*a*(b+1), 2-2*a]
        check(min(coeff) >= 0, "gap polynomial")
    # m <= n, n >= 1, Z >= 32 n^4, so 2 n^4/Z <= 1/16.
    b = F(5, 4)
    check((b*b-1)/(b-1) == F(9, 4) and 1/(16*(b-1)) == F(1, 4),
          "charge comparison")
    check(F(9, 4)+F(1, 4) <= 3 and F(9, 4)-1+F(1, 4)+F(1, 16) <= 2,
          "reference trace")
    check(1-2*F(4, 7)+F(2, 5) == F(9, 35), "kinetic integral")
    check(F(9, 35)**3 * (3*3**2)**2 >= 8, "kinetic constant via pi>3")
    near = 13 if change == "kernel" else 14
    check((8*F(22, 7))**4 <= near**5, "Young kernel")
    check(near**5 * 2**6 <= 33**5 and 33+4 <= 7**2, "global density")
    check(1+1+F(1, 2) > F(7, 3), "log bound")
    check(33+F(9, 2) <= 40 and 9 <= 40, "band density")
    check(near**5 * 12**3 <= (70-6)**5, "mixed density")
    # Short-range powers n^(3/5) n^(-6/5) n^(3/5), long n^3 n^-3.
    check(F(3, 2)*F(2, 5)-F(6, 5)+F(3, 5) == 0, "mixed scaling")
    # Coefficients of p,h,1 in absolute form bound, Eq. (9).
    residual = 17 if change == "loss" else 18
    check(max(3+3+6+F(7, 2), 14+F(7, 2), F(7, 2)) <= residual,
          "excitation coefficient")
    cost = F(3, 2)+residual
    check(cost+18 == F(75, 2) and 2*cost+18 == 57, "closed shell costs")
    charge = 399 if change == "closure" else 400
    check(charge*F(3, 8) >= 2*75, "closure charge")
    # Edge ranges, n>=2, d>=D*n^2, hence n/d<=1/(2D).
    D = 500000
    check(10**6*F(1, 2) >= D and 2*D >= 150, "edge gap")
    grad = 1+F(30, D)
    check(20*6**2 <= 30**2 and grad**2 <= 2, "cluster gradient")
    check(grad**2/2+F(1, 2)+F(3, 10**6) <= F(3, 2), "cluster U")
    check(1-F(3, 2*D) >= F(9, 10), "inactive gap")
    check(9+12 <= 33, "active energy")
    # (11): K <= 3 + 2 A/(0.9 d), 1 <= A/(0.9 d) on B.
    check((21*3+51+21*2)*F(10, 9) <= 2000, "lower bad block")
    check(F(6*17*7, 2)+21*7+51 <= 900, "upper fixed degree")
    check(24+900*F(10, 9) <= 2000, "upper bad block")
    # The integral of 1+log(n/t) over 0<t<n equals 2n.
    weight = 399 if change == "band" else 400
    check((40+4*40*2)*F(10, 9) <= weight, "weighted pair estimate")
    check(max(comb(k+r, r) for k in range(4) for r in range(3)) == 10,
          "wedge norm")
    same, cubic, pair = 2*12**2, 2*4*70, 2*4**2*comb(3, 2)
    check((same, cubic, pair) == (288, 560, 96), "coupling channels")
    check(same+cubic+pair <= 1000 and same+cubic+10*weight <= 5000,
          "coupling sums")
    check(F(2000, 2*D) <= F(1, 2) and 2*5000 <= 5*2000, "Schur range")
    check(2*2000*5000 <= 2*10**7, "Schur error")
    check(2*12*(4+2)*3+1000 == 1432, "transport")
    err = F(1432, D)+F(2*10**7, D*D)
    check(err <= F(3, 1000), "uniform error")
    check(F(5, 2)+F(1, 8) == F(21, 8), "radial cap")
    check(F(3, 10)**2 * 4*F(21, 8) < 1, "two objects")
    check(9/(3*F(21, 8)) == F(8, 7) and (1+F(2, 30))**2 < F(8, 7),
          "three objects")
    loss = 4*F(3, 1000)
    target = F(1, 45) if change == "margin" else F(1, 50)
    check(F(3, 10)-loss >= F(1, 4) and F(1, 30)-loss >= target,
          "curvature margin")
    return err


def comparison():
    """Example only. The theorem uses no upper cutoff on n."""
    n = 20
    def count(s):
        return s*(s+1)*(2*s+1)//3
    def gap(s):
        return F(1, 2*s*s)-F(1, 2*(s+1)**2)
    m, c0 = count(n), count(n-1)
    check((m, c0) == (5740, 4940), "counts")
    old_close = ceil(2*F(n*(n+1)*(n*n+n+1), 3)/gap(n))
    check(old_close == 1014343025, "379 sufficient condition")
    def component(j):
        s = n-1 if j == c0 else n
        sigma = s-1+F(j-count(s-1), 2*s*s)
        return 2*j*comb(j, 2)*sigma/gap(s)
    for j in (c0+1, m-1):
        check(12*n*n*(component(j-1)+component(j+1)) > 10**19,
              "390 sufficient condition")
    check(120*n*n*n*m*m*(m-1)/gap(n) > 10**19, "789 sufficient condition")
    z1, z2 = 400*n**4, 10**6*n**5
    check((z1, z2) == (64000000, 3200000000000), "new thresholds")
    return z1, z2


# Bivariate polynomials in n and ell, with exact integer coefficients.
def add(*polys):
    out = defaultdict(int)
    for poly in polys:
        for k, v in poly.items():
            out[k] += v
    return {k: v for k, v in out.items() if v}


def mul(*polys):
    out = {(0, 0): 1}
    for p in polys:
        nxt = defaultdict(int)
        for (i, j), x in out.items():
            for (s, t), y in p.items():
                nxt[i+s, j+t] += x*y
        out = dict(nxt)
    return add(out)


def c(x):
    return {(0, 0): x}


def radial(change=""):
    n, ell = {(1, 0): 1}, {(0, 1): 1}
    j, alpha = add(n, mul(c(-1), ell), c(-1)), add(mul(c(2), ell), c(1))
    def step(offset, direction):
        i = add(j, c(offset))
        if direction == 0:
            return add(mul(c(2), i), alpha, c(1))
        if direction == 1:
            return mul(c(-1), add(i, c(1)))
        return mul(c(-1), add(i, alpha, c(int(change == "laguerre"))))
    check(step(0, 0) == mul(c(2), n), "one-step return")
    paths = []
    for path in product((-1, 0, 1), repeat=3):
        if sum(path) == 0:
            paths.append(mul(*(step(sum(path[:j0]), d)
                               for j0, d in enumerate(path))))
    rhs = mul(c(4), n, add(mul(c(5), n, n), c(1),
                           mul(c(-3), ell, add(ell, c(1)))))
    check(len(paths) == 7 and add(*paths) == rhs, "Laguerre returns")
    return len(paths)

# Formal field expansion for 2W with real symmetric occupied contractions.
# b_x^*,b_y^*,h_x^*,h_y^* are 1,2,3,4. Negative codes annihilate.
def adj(word):
    return tuple(-i for i in reversed(word))


def wick(out, word, coeff=1, contractions=(), contract=True):
    for i, (a, b) in enumerate(zip(word, word[1:])):
        if a < 0 < b:
            left, right = word[:i], word[i+2:]
            wick(out, left+(b, a)+right, -coeff, contractions, contract)
            if contract and (-a >= 3) == (b >= 3):
                check(-a >= 3, "occupied contraction")
                wick(out, left+right, coeff, contractions+(tuple(sorted((-a, b))),), True)
            return
    # Canonicalize the two same-kind lists and symmetrize x <-> y.
    for flip in (False, True):
        def rename(q):
            return ((q-1)^1)+1 if flip else q
        con = tuple(sorted(tuple(sorted(map(rename, pair))) for pair in contractions))
        plus = [rename(t) for t in word if t > 0]
        minus = [rename(-t) for t in word if t < 0]
        if any(len(set(row)) != len(row) for row in (plus, minus)):
            continue
        inv = sum(a > b for row in (plus, minus) for a, b in combinations(row, 2))
        out[(con, tuple(sorted(plus)), tuple(sorted(minus)))] += (-1)**inv*coeff


def expansion(change=""):
    lhs, rhs = defaultdict(int), defaultdict(int)
    cx, cy = (-1, 3), (-2, 4)
    for word in product(adj(cx), adj(cy), cy, cx):
        wick(lhs, word)
    xx, yy, xy = (3, 3), (4, 4), (3, 4)
    wick(rhs, (), 1, (xx, yy))
    wick(rhs, (), -1, (xy, xy))
    for word in product(adj(cx), cx):
        wick(rhs, word, 2, (yy,), False)
    for word in product(adj(cx), cy):
        wick(rhs, word, 2 if change == "exchange" else -2, (xy,), False)
    terms = [(1, (1, 2, -2, -1)), (1, (3, 4, -4, -3)),
             (2 if change == "direct" else -2, (1, 4, -4, -1)),
             (2, (1, 3, -4, -2))]
    for coeff, word in [(2, (1, 2, 4, -1)),
                        (2 if change == "hole" else -2, (3, 2, 4, -3)),
                        (2 if change == "double" else 1, (1, 3, 2, 4))]:
        terms.extend([(coeff, word), (coeff, adj(word))])
    for coeff, word in terms:
        wick(rhs, word, coeff)
    check(all(lhs[key] == rhs[key] for key in set(lhs) | set(rhs)), "Wick expansion")
    return sum(x != 0 for x in lhs.values())


# Exterior-algebra calculations in the occupation basis, independent of wick().
def apply_word(mask, word):
    sign = 1
    for q in reversed(word):
        bit = 1 << (abs(q)-1)
        if bool(mask & bit) == (q > 0):
            return 0, 0
        sign *= (-1)**((mask & (bit-1)).bit_count())
        mask ^= bit
    return mask, sign


def two_form(change=""):
    # Check the polarized identity for every ordered pair of basis two-forms.
    # Six labels suffice to realize all overlaps, with spectator occupations.
    pairs = list(combinations(range(1, 7), 2))
    total = 0
    for u, v in product(pairs, repeat=2):
        # c(u)c*(v) - c*(v)c(u) - <u,v> + dGamma(v u^T)
        terms = [(1, adj(u)+v), (-1, v+adj(u)), (-int(u == v), ())]
        for (i, l), (j, m) in product([v, v[::-1]], [u, u[::-1]]):
            if l == m:
                s = (1 if i < l else -1)*(1 if j < m else -1)
                terms.append((-s if change == "blocking" else s, (i, -j)))
        for mask in range(64):
            out = defaultdict(int)
            for coeff, word in terms:
                target, sign = apply_word(mask, word)
                out[target] += sign*coeff
            check(not any(out.values()), "polarized CAR")
            total += 1
    return total


def square_norm(vec):
    return sum(v*v for v in vec.values())


def apply_sum(vec, terms):
    out = defaultdict(int)
    for m, amp in vec.items():
        for word, coeff in terms.items():
            target, sign = apply_word(m, word)
            if sign:
                out[target] += sign*coeff*amp
    return out


def weighted(change=""):
    # 4 particle + 4 hole modes. The active species has 3 active modes.
    # Compare an explicit sum over excited determinants with (14).
    tests = 0
    for active in [(1, 2, 3), (5, 6, 7)]:
        modes = tuple(range(1, 9))
        inactive = tuple(i for i in modes if i not in active)
        cost = {i: (0 if i in active else 2*i+1) for i in modes}
        raw, rows = {}, defaultdict(dict)
        for particles, holes in product(combinations(modes[:4], 2),
                                        combinations(modes[4:], 2)):
            word = particles+holes
            coeff = (sum((j+2)*i for j, i in enumerate(word)) % 17)-8
            raw[word] = coeff
            ia = tuple(i for i in word if i in inactive)
            aa = tuple(i for i in word if i in active)
            parity = sum(i in active and j in inactive for i, j in combinations(word, 2))
            rows[ia][aa] = coeff*(-1)**parity
        for k in range(4):
            g = {sum(1 << (i-1) for i in v): (-1)**idx*(idx+2)
                 for idx, v in enumerate(combinations(active, k))}
            direct = F(0)
            for target, amp in apply_sum(g, raw).items():
                den = sum(cost[i] for i in modes if target & (1 << (i-1)))
                direct += F(amp*amp, den)
            scalar, linear, quad = F(0), F(0), F(0)
            for ia, form in rows.items():
                den = sum(cost[i] for i in ia)
                deg = len(next(iter(form)))
                scalar += F(square_norm(form)*square_norm(g), den)
                # For degree 2 use all one-index contractions, for degree 1
                # the only contraction needed is the one-form itself.
                vectors = []
                if deg == 1:
                    vectors.append(form)
                elif deg == 2:
                    for l in active:
                        col = {}
                        for (i, j), coeff in form.items():
                            if j == l:
                                col[(i,)] = coeff
                            if i == l:
                                col[(j,)] = -coeff
                        vectors.append(col)
                    quad += F(square_norm(apply_sum(g, {adj(w): c for w, c in form.items()})), den)
                for vec in vectors:
                    linear += F(square_norm(apply_sum(g, {adj(w): c for w, c in vec.items()})), den)
            check(direct == scalar-linear+(0 if change == "pair" else quad),
                  "weighted decomposition")
            tests += 1
    return tests


def run():
    err = constants()
    print("PC-582 | Partial Result | exact arithmetic")
    print("PASS  scalar constants for bounds (1)-(17)")
    print("PASS  n^2 times scaled reduction error <=", err, "< 3/1000")
    print("PASS  n=20 comparison | new closure and edge charges =", *comparison())
    print("PASS  radial polynomials in n,ell | three-step paths =", radial())
    print("PASS  formal normal ordering | nonzero symmetrized terms =", expansion())
    print("PASS  polarized two-form identity | basis checks =", two_form())
    print("PASS  weighted four-creation decomposition | sectors =", weighted())
    controls = [(constants, "kernel", "Young kernel"),
                (constants, "loss", "excitation coefficient"),
                (constants, "closure", "closure charge"),
                (constants, "band", "weighted pair estimate"),
                (constants, "margin", "curvature margin"),
                (radial, "laguerre", "Laguerre returns"),
                (expansion, "exchange", "Wick expansion"),
                (expansion, "direct", "Wick expansion"),
                (expansion, "hole", "Wick expansion"),
                (expansion, "double", "Wick expansion"),
                (two_form, "blocking", "polarized CAR"),
                (weighted, "pair", "weighted decomposition")]
    for test, name, reason in controls:
        try:
            test(name)
        except Rejected as exc:
            check(str(exc) == reason, "unexpected failure for "+name)
            print("REJECT", name, "|", reason)
        else:
            raise Rejected("mutation survived: "+name)
    print("PASS  negative controls rejected =", len(controls))
    print("Analytic operator arguments require review. No Lean verdict.")


if __name__ == "__main__":
    run()
