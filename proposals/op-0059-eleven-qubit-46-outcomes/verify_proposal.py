#!/usr/bin/env python3
"""Checks for: can an optimal measurement of eleven identical qubits have only 46 outcomes?

Python 3 standard library only, single-threaded, a few seconds.
  python3 -I verify_proposal.py                    run all checks (exit 0 = all passed)
  python3 -I verify_proposal.py --candidate FILE   test an antipodal candidate in exact arithmetic
FILE is JSON: {"lines": [[a,b,c],...], "weights": ["p/q",...]}. Line i stands for the two outcomes
+-(a,b,c)/|(a,b,c)|, and weight i is the total weight of that pair. Entries are rational.
Exit 0 only if the candidate is an exact solution with at most 46 outcomes.
"""
import json, sys
from decimal import Decimal, getcontext
from fractions import Fraction as F
from math import comb, factorial, isqrt

getcontext().prec = 80
COUNT = [0, 0]


def check(name, ok, note=""):
    COUNT[0] += 1
    COUNT[1] += bool(ok)
    print(("PASS  " if ok else "FAIL  ") + name + (f"  [{note}]" if note else ""))


# ---------------------------------------------------------------- the conjectured formula
def formula(N):
    h = N // 2
    return min(1 + (2 + (N + 1) ** 2) // 3, 4 + 2 * h + 2 * ((2 * h * h) // 3))


def formula_by_counting(N):
    """least n with 3n-3 >= (N+1)^2, or least even n with 3n/2-3 >= number of even equations"""
    n = next(n for n in range(1, 999) if 3 * n - 3 >= (N + 1) ** 2)
    e = sum(2 * l + 1 for l in range(0, N + 1, 2))
    k = next(k for k in range(1, 999) if 3 * k - 3 >= e)
    return min(n, 2 * k)


def fisher(N):
    s = N // 2
    return (s + 1) ** 2 if N % 2 == 0 else (s + 1) * (s + 2)


# ---------------------------------------------------------------- exact antipodal test (integer/rational lines)
def moment(a, b, c):
    """uniform average of x^a y^b z^c on the unit sphere"""
    if a % 2 or b % 2 or c % 2:
        return F(0)
    df = lambda k: 1 if k <= 0 else k * df(k - 2)
    return F(df(a - 1) * df(b - 1) * df(c - 1), df(a + b + c + 1))


def exact_antipodal(lines, weights, N):
    """True iff pairs +-v/|v| with total pair weights solve every equation through degree N.
    The top even degree D implies all lower even degrees; odd degrees cancel in pairs."""
    L = [tuple(F(t) for t in v) for v in lines]
    W = [F(w) for w in weights]
    if len(L) != len(W) or any(w <= 0 for w in W) or any(not any(v) for v in L):
        return False
    for i, u in enumerate(L):
        for v in L[:i]:
            if all(u[a] * v[b] == u[b] * v[a] for a, b in ((0, 1), (0, 2), (1, 2))):
                return False                      # repeated line
    D = N - N % 2
    q = [sum(t * t for t in v) ** (D // 2) for v in L]
    return all(sum(w * v[0] ** a * v[1] ** b * v[2] ** (D - a - b) / r for v, w, r in zip(L, W, q))
               == moment(a, b, D - a - b) for a in range(D + 1) for b in range(D + 1 - a))


# ---------------------------------------------------------------- high-precision kernel test
def legendre(L, x):
    p = [Decimal(1), x]
    for k in range(1, L):
        p.append(((2 * k + 1) * x * p[k] - k * p[k - 1]) / (k + 1))
    return p


def defect(P, W, N):
    """sum_l (2l+1) sum_ij w_i w_j P_l(x_i.x_j), l=1..N, plus (sum w - 1)^2.  Zero iff solved."""
    S = [Decimal(0)] * (N + 1)
    for i, x in enumerate(P):
        for j in range(i + 1):
            y = P[j]
            p = legendre(N, x[0] * y[0] + x[1] * y[1] + x[2] * y[2])
            f = W[i] * W[j] * (1 if i == j else 2)
            for l in range(1, N + 1):
                S[l] += f * p[l]
    return sum((2 * l + 1) * S[l] for l in range(1, N + 1)) + (sum(W) - 1) ** 2


PI = Decimal("3.14159265358979323846264338327950288419716939937510582097494459230781640628620899862803")


def cosd(x):
    x = abs(x) % (2 * PI)
    s = t = Decimal(1)
    k = 0
    while abs(t) > Decimal("1e-85"):
        k += 2
        t *= -x * x / (k * (k - 1))
        s += t
    return s


def ring(z, n, half):
    """n points at height z, azimuth 2 pi j/n, shifted by half a step if half"""
    r = (1 - z * z).sqrt()
    ph = [2 * PI * j / n + (PI / n if half else 0) for j in range(n)]
    return [(r * cosd(t), r * cosd(t - PI / 2), z) for t in ph]


def prl_table():
    """the explicit solutions for N = 4, 6, 7 of Latorre, Pascual and Tarrach; weights c^2/(N+1)"""
    d = Decimal
    poles = [(d(0), d(0), d(1)), (d(0), d(0), d(-1))]
    z = 1 / d(5).sqrt()
    yield 4, poles + ring(z, 4, 0) + ring(-z, 4, 1), [d(5) / 12] * 2 + [d(25) / 48] * 8
    r = d(30).sqrt()
    a, b = (13 + 2 * r).sqrt() / 7, (13 - 2 * r).sqrt() / 7
    yield 6, poles + ring(a, 4, 0) + ring(-a, 4, 1) + ring(-b, 4, 0) + ring(b, 4, 1), \
        [d(14) / 45] * 2 + [7 * (410 + r) / 7200] * 8 + [7 * (410 - r) / 7200] * 8
    q, r = (d(3) / 35).sqrt(), d(105).sqrt()
    a, b = (1 + 3 * q).sqrt() / 2, (1 - 3 * q).sqrt() / 2
    yield 7, poles + ring(a, 5, 0) + ring(-a, 5, 1) + ring(-b, 5, 0) + ring(b, 5, 1), \
        [d(10) / 27] * 2 + [(147 + r) / 405] * 10 + [(147 - r) / 405] * 10


def icosahedral_group():
    """60 rotations as Decimal matrices, generated by a 5-fold and a 3-fold rotation"""
    g = (1 + Decimal(5).sqrt()) / 2
    n = (1 + g * g).sqrt()
    k = (Decimal(0), 1 / n, g / n)                 # 5-fold axis through the vertex (0, 1, g)
    c = (g - 1) / 2                                # cos 72 degrees
    r = (1 - c * c).sqrt()
    K = ((0, -k[2], k[1]), (k[2], 0, -k[0]), (-k[1], k[0], 0))
    A = tuple(tuple(c * (i == j) + r * K[i][j] + (1 - c) * k[i] * k[j] for j in range(3)) for i in range(3))
    B = tuple(tuple(Decimal(v) for v in r) for r in ((0, 1, 0), (0, 0, 1), (1, 0, 0)))
    mul = lambda X, Y: tuple(tuple(sum(X[i][k] * Y[k][j] for k in range(3)) for j in range(3)) for i in range(3))
    key = lambda X: tuple(int((v * 10 ** 6).to_integral_value()) for r in X for v in r)
    G = {key(B): B}
    todo = [B]
    while todo and len(G) < 200:
        X = todo.pop()
        for Y in (A, B):
            Z = mul(X, Y)
            if key(Z) not in G:
                G[key(Z)] = Z
                todo.append(Z)
    return list(G.values())


def orbit(G, v):
    n = sum(t * t for t in v).sqrt()
    out = {}
    for g in G:
        p = tuple(sum(g[i][k] * v[k] for k in range(3)) / n for i in range(3))
        out[tuple(int((t * 10 ** 20).to_integral_value()) for t in p)] = p
    return list(out.values())


# ---------------------------------------------------------------- exact proof that 48 outcomes suffice for N = 11
class Iv:
    """closed interval with rational end points"""
    def __init__(s, a, b=None):
        s.a, s.b = F(a), F(a if b is None else b)

    def _c(o):
        return o if isinstance(o, Iv) else Iv(o)

    def __add__(s, o):
        o = Iv._c(o)
        return Iv(s.a + o.a, s.b + o.b)
    __radd__ = __add__

    def __neg__(s):
        return Iv(-s.b, -s.a)

    def __sub__(s, o):
        return s + (-Iv._c(o))

    def __rsub__(s, o):
        return Iv._c(o) - s

    def __mul__(s, o):
        o = Iv._c(o)
        v = (s.a * o.a, s.a * o.b, s.b * o.a, s.b * o.b)
        return Iv(min(v), max(v))
    __rmul__ = __mul__

    def inv(s):
        assert s.a > 0 or s.b < 0
        return Iv(1 / s.b, 1 / s.a)


# moments of p = x^4+y^4+z^4 and q = x^6+y^6+z^6 on the sphere
MP, MQ = 3 * moment(4, 0, 0), 3 * moment(6, 0, 0)
MPP = 3 * moment(8, 0, 0) + 6 * moment(4, 4, 0)
MPQ = 3 * moment(10, 0, 0) + 6 * moment(6, 4, 0)
VAR, COV = MPP - MP ** 2, MPQ - MP * MQ


def octahedral_pair(u):
    """Two orbits with total weights W1, W2 that match 1, p, q, p^2, pq.  Returns data as intervals."""
    u = Iv._c(u)
    W1 = (1 + VAR * u * u).inv()
    W2 = 1 - W1
    out = []
    for dp in (VAR * u, -u.inv()):
        p, q = MP + dp, MQ + (COV / VAR) * dp
        e2 = (1 - p) * F(1, 2)                         # x^2, y^2, z^2 are roots of T^3 - T^2 + e2 T - e3
        e3 = (q - 1 + 3 * e2) * F(1, 3)
        disc = e2 * e2 - 4 * e2 * e2 * e2 - 4 * e3 + 18 * e2 * e3 - 27 * e3 * e3
        out.append((p, q, e2, e3, disc))
    (a, b) = out
    # J = xyz(x^2-y^2)(y^2-z^2)(z^2-x^2) has J^2 = e3*disc.  Mirror images give opposite signs of J.
    gap = W1 * W1 * a[3] * a[4] - W2 * W2 * b[3] * b[4]
    return W1, W2, a, b, gap


def certify_48(lo, hi):
    """True iff the intermediate value theorem gives an exact 24+24 point solution for u in (lo, hi)"""
    s = [octahedral_pair(x)[4] for x in (lo, hi)]
    if not (s[0].b < 0 < s[1].a or s[1].b < 0 < s[0].a):
        return False
    W1, W2, a, b, _ = octahedral_pair(Iv(lo, hi))
    pos = [W1, W2, a[2], a[3], a[4], b[2], b[3], b[4], a[0] - b[0]]
    return all(v.a > 0 for v in pos)


def points_48():
    """the 48 directions and weights in 80-digit arithmetic (cross-check of the exact proof)"""
    D = Decimal
    f = lambda v: D(v.numerator) / D(v.denominator)
    m, n, s2, k = f(MP), f(MQ), f(VAR), f(COV / VAR)

    def data(u):
        W1 = 1 / (1 + s2 * u * u)
        r = []
        for W, dp in ((W1, s2 * u), (1 - W1, -1 / u)):
            p, q = m + dp, n + k * dp
            e2 = (1 - p) / 2
            e3 = (q - 1 + 3 * e2) / 3
            r.append((W, e2, e3, e3 * (e2 ** 2 - 4 * e2 ** 3 - 4 * e3 + 18 * e2 * e3 - 27 * e3 ** 2)))
        return r, r[0][0] ** 2 * r[0][3] - r[1][0] ** 2 * r[1][3]

    def bisect(g, a, b):
        sa = g(a) > 0
        for _ in range(260):
            c = (a + b) / 2
            a, b = (c, b) if (g(c) > 0) == sa else (a, c)
        return a
    u = bisect(lambda t: data(t)[1], D("6.0247744093"), D("6.0247744094"))
    P, W = [], []
    for hand, (w, e2, e3, _) in enumerate(data(u)[0]):
        g = lambda t: ((t - 1) * t + e2) * t - e3
        r = (1 - 3 * e2).sqrt()
        cut = [D(0), (1 - r) / 3, (1 + r) / 3, D(1)]
        x, y, z = (bisect(g, cut[i], cut[i + 1]).sqrt() for i in range(3))
        for t, parity in (((x, y, z), 0), ((y, z, x), 0), ((z, x, y), 0), ((y, x, z), 1), ((x, z, y), 1), ((z, y, x), 1)):
            for b in range(8):
                if (parity + bin(b).count("1") + hand) % 2 == 0:
                    P.append(tuple(-v if b >> i & 1 else v for i, v in enumerate(t)))
                    W.append(w / 24)
    return P, W


def harmonic_invariants(L):
    """number of independent harmonics of each degree fixed by the 24 cube rotations (characters)"""
    chi = lambda l: (2 * l + 1, (-1) ** l, (1, 0, -1)[l % 3], (1, 1, -1, -1)[l % 4])
    return [(chi(l)[0] + 9 * chi(l)[1] + 8 * chi(l)[2] + 6 * chi(l)[3]) // 24 for l in range(L + 1)]


def det(M):
    M = [r[:] for r in M]
    d = F(1)
    for i in range(len(M)):
        k = next((k for k in range(i, len(M)) if M[k][i]), None)
        if k is None:
            return F(0)
        if k != i:
            M[i], M[k] = M[k], M[i]
            d = -d
        d *= M[i][i]
        for r in range(i + 1, len(M)):
            f = M[r][i] / M[i][i]
            M[r] = [x - f * y for x, y in zip(M[r], M[i])]
    return d


def six_invariants(t, s):
    """1, p, q, p^2, J, pq at the rational sphere point with stereographic parameters t, s"""
    n = 1 + t * t + s * s
    x, y, z = 2 * t / n, 2 * s / n, (n - 2) / n
    p, q = x ** 4 + y ** 4 + z ** 4, x ** 6 + y ** 6 + z ** 6
    J = x * y * z * (x * x - y * y) * (y * y - z * z) * (z * z - x * x)
    return [F(1), p, q, p * p, J, p * q]


# ---------------------------------------------------------------- numerical data
MCLAREN_R = ("0.15478419452303494580788577942208154035668081921202493363500302",
             "-0.15901704447047399617129554180136649000339111948174539514780085")
BEST23 = [(-.8948784, .0913806, -.4368549), (.7456484, .6658822, .0246856), (.1645717, -.8682976, .467948),
          (.8011506, .3271832, -.5011077), (-.6280687, .6587481, .4142228), (-.7420327, -.4294962, -.5147043),
          (-.2864289, -.4991261, -.8178212), (.1177093, -.7929799, -.5977686), (.4078734, .2223218, -.8855576),
          (.1764521, -.9750321, -.1348225), (-.9794222, -.2013015, -.0144868), (-.3716863, -.8485754, -.3765223),
          (-.931334, .1836257, .3144813), (-.6769034, .1742684, .715145), (-.6074829, .532002, -.5898631),
          (.3038756, -.4144348, -.8578481), (.1408669, -.461967, .8756386), (-.0164075, -.0578658, -.9981895),
          (.8966495, -.4362354, .0756202), (.2453479, .9602163, -.133376), (.3089959, .6819412, -.6629311),
          (-.5741415, .8097663, -.1209962), (.5359655, -.0197115, .8440098)]
BEST23_W = [.04263654, .03601707, .046483, .0409893, .04520433, .04150643, .04545416, .03994523, .04458951, .0395738,
            .04458951, .046483, .03647553, .03647553, .04545416, .03996282, .04150643, .04263654, .03996283, .03867623,
            .03601706, .03994523, .04253146]


def signs(v):
    """distinct lines obtained from v by permutations and sign changes"""
    out = set()
    for p in {(v[i], v[j], v[3 - i - j]) for i in range(3) for j in range(3) if i != j}:
        for s in range(8):
            w = tuple(-t if s >> k & 1 else t for k, t in enumerate(p))
            out.add(max(w, tuple(-t for t in w)))
    return sorted(out)


def candidate(path):
    d = json.load(open(path))
    L, W = d["lines"], d["weights"]
    ok = 2 * len(L) <= 46 and exact_antipodal([[F(str(t)) for t in v] for v in L], [F(str(w)) for w in W], 11)
    print(f"{2 * len(L)} outcomes:", "EXACT SOLUTION with at most 46 outcomes" if ok else "rejected")
    return 0 if ok else 1


def main():
    print("--- A. The conjectured formula and the counting rule")
    vals = {N: formula(N) for N in range(2, 16)}
    print("      N: n =", ", ".join(f"{N}: {n}" for N, n in vals.items()))
    check("formula equals its unknowns-versus-equations rule for N = 2..40",
          all(formula(N) == formula_by_counting(N) for N in range(2, 41)))
    check("formula gives 46 at N = 11; Fisher bound is 42", vals[11] == 46 and fisher(11) == 42)
    check("N = 11, 23 antipodal pairs: 66 unknowns, 66 equations",
          3 * 23 - 3 == 66 == sum(2 * l + 1 for l in range(0, 11, 2)))
    check("N = 11, 46 free directions: 135 unknowns, 144 equations", 3 * 46 - 3 == 135 and 12 ** 2 == 144)

    print("--- B. Fisher equality n = 42 is impossible at N = 11 (exact)")
    # equality forces 21 equal-weight lines with K(t) = 3P1+7P3+11P5 = 0 between different lines
    x = F(3, 7)
    P1, P3, P5 = x, (5 * x ** 3 - 3 * x) / 2, (63 * x ** 5 - 70 * x ** 3 + 15 * x) / 8
    check("kernel is (21/8) t (33 t^4 - 30 t^2 + 5)", 3 * P1 + 7 * P3 + 11 * P5 == F(21, 8) * x * (33 * x ** 4 - 30 * x ** 2 + 5))
    # t^2 = 0 or (15 +- 2 sqrt15)/33.  21 + 2(a r+ + b r-) = 21^2/3 forces a = b and a*30/33 = 63
    a = F(21 * 21 - 63, 6) * F(33, 30)
    check("pair count would be 693/10, not an integer", a == F(693, 10) and a.denominator != 1 and isqrt(15) ** 2 != 15)

    print("--- C. Known solutions")
    for N, P, C in prl_table():
        e = defect(P, [c / (N + 1) for c in C], N)
        check(f"PRL solution N = {N} with {len(P)} outcomes = formula", len(P) == vals[N] and abs(e) < Decimal("1e-70"),
              f"defect {abs(e):.0e}, 80-digit arithmetic")
    G = icosahedral_group()
    g = (1 + Decimal(5).sqrt()) / 2
    V, Fc = orbit(G, (Decimal(0), Decimal(1), g)), orbit(G, (Decimal(1),) * 3)
    P, W = V + Fc, [Decimal(5) / 168] * 12 + [Decimal(9) / 280] * 20
    check("N = 9: icosahedron + dodecahedron, 32 outcomes = formula",
          len(G) == 60 and len(P) == 32 == vals[9] and abs(defect(P, W, 9)) < Decimal("1e-70"))
    leb = [((1, 0, 0), F(4, 315)), ((1, 1, 0), F(64, 2835)), ((1, 1, 1), F(27, 1280)), ((1, 1, 3), F(14641, 725760))]
    L50 = [(v, 2 * w) for s, w in leb for v in signs(s)]
    L, LW = [v for v, _ in L50], [w for _, w in L50]
    check("N = 11: Lebedev rule with 50 outcomes, exact rational test", 2 * len(L) == 50 and exact_antipodal(L, LW, 11))

    print("--- D. Exact existence proof: 48 outcomes suffice at N = 11")
    check("cube rotations fix one harmonic in degrees 0,4,6,8,9,10 and none in the other degrees up to 11",
          harmonic_invariants(11) == [1, 0, 0, 0, 1, 0, 1, 0, 1, 1, 1, 0])
    pts = [(F(1, 2), F(1, 3)), (F(1, 5), F(2, 3)), (F(3, 4), F(1, 7)), (F(2, 5), F(5, 7)), (F(1, 9), F(4, 5)), (F(6, 7), F(1, 4))]
    check("1, p, q, p^2, J, pq are independent, so they span these six", det([six_invariants(*t) for t in pts]) != 0)
    check("moments: var p = 16/525, cov(p,q) = 16/385", (VAR, COV) == (F(16, 525), F(16, 385)))
    t = octahedral_pair(F(6))
    W1, W2, a, b = (t[0].a, t[1].a, t[2], t[3])
    p1, q1, p2, q2 = a[0].a, a[1].a, b[0].a, b[1].a
    check("parametrisation matches 1, p, q, p^2, pq identically (tested at u = 6)",
          (W1 + W2, W1 * p1 + W2 * p2, W1 * q1 + W2 * q2, W1 * p1 ** 2 + W2 * p2 ** 2, W1 * p1 * q1 + W2 * p2 * q2)
          == (1, MP, MQ, MPP, MPQ))
    lo, hi = F("6.0247744093"), F("6.0247744094")
    ok = certify_48(lo, hi)
    check("sign change on 6.0247744093 < u < 6.0247744094 gives two free orbits, 24 + 24 = 48", ok,
          "weights near 0.019783 and 0.021884")

    P, W = points_48()
    gap = min(sum((x - y) ** 2 for x, y in zip(p, q)).sqrt() for i, p in enumerate(P) for q in P[:i])
    e = defect(P, W, 11)
    check("cross-check: explicit coordinates satisfy all equations through degree 11",
          len(P) == 48 and gap > Decimal("0.4") and min(W) > 0 and abs(e) < Decimal("1e-70"),
          f"defect {abs(e):.0e}, least distance {gap:.4f}")

    print("--- E. The formula fails at N = 14 (McLaren 1963, 72 outcomes)")
    R = orbit(G, (Decimal(MCLAREN_R[0]), Decimal(MCLAREN_R[1]), Decimal(1)))
    # the stored point uses vertices (0, 1, +-golden ratio) and cyclic shifts, as here
    P, W = V + R, [Decimal(125) / 10080] * 12 + [Decimal(143) / 10080] * 60
    e = defect(P, W, 14)
    check("72 directions satisfy all equations through degree 14; formula says 76",
          len(P) == 72 < vals[14] == 76 and abs(e) < Decimal("1e-55"), f"high-precision check, defect {abs(e):.0e}")
    e15 = defect(P, W, 16)
    check("control: the same set fails at degree 16", e15 > Decimal("1e-3"), f"defect {e15:.3f}")

    print("--- F. Negative controls: each false claim must be rejected")
    P, W = [], []
    for v, w in zip(BEST23, BEST23_W):
        v = [Decimal(str(t)) for t in v]
        n = sum(t * t for t in v).sqrt()
        P += [tuple(t / n for t in v), tuple(-t / n for t in v)]
        W += [Decimal(str(w)) / 2] * 2
    e = defect(P, W, 11)
    check("best 46-direction set found numerically is not a solution", Decimal("0.0468") < e < Decimal("0.0470"), f"defect {e:.5f}")
    check("the exact test rejects it too", not exact_antipodal([[F(str(t)) for t in v] for v in BEST23], [F(str(w)) for w in BEST23_W], 11))
    bad = LW[:]
    bad[0] += F(1, 10 ** 12)
    bad[1] -= F(1, 10 ** 12)
    check("Lebedev rule with one weight moved by 1e-12 is rejected", not exact_antipodal(L, bad, 11))
    check("Lebedev rule is rejected at N = 13", not exact_antipodal(L, LW, 13))
    check("a repeated line is rejected", not exact_antipodal(L + [L[0]], LW[1:] + [LW[0] / 2] * 2, 11))
    check("a negative weight is rejected", not exact_antipodal(L, [-LW[0]] + LW[1:], 11))
    check("the 48-point certificate fails on a bracket without a root", not certify_48(F("6.0247744094"), F("6.0247744095")))
    W1, W2, a, b, _ = octahedral_pair(Iv(lo, hi))
    same = W1 * W1 * a[3] * a[4]
    check("two orbits of the same handedness fail: the degree-9 moment is not zero", same.a > 0, "sum of two terms of equal sign")
    e = defect(list(V) + Fc, [Decimal(1) / 32] * 32, 9)
    check("N = 9 with equal weights is rejected", e > Decimal("1e-4"), f"defect {e:.1e}")

    print(f"\nALL {COUNT[0]} CHECKS PASSED" if COUNT[0] == COUNT[1] else f"\n{COUNT[0] - COUNT[1]} OF {COUNT[0]} CHECKS FAILED")
    print("Scope: benchmarks only. Whether 46 outcomes suffice at N = 11 is not decided.")
    return 0 if COUNT[0] == COUNT[1] else 1


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--candidate":
        sys.exit(candidate(sys.argv[2]))
    sys.exit(main())
