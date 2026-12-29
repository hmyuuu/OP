#!/usr/bin/env python3
"""Exact checks for proof.md (OP-0082: which half of n spins feels a field?).

Python 3 standard library only.      python3 -I -B verify_all.py
Every check decides an inequality or identity between integers / Fractions.  Floating point is
used only to PROPOSE certificates (paths, test functions); each proposal is rounded to exact
binary fractions and then tested in integer arithmetic.  Nothing is accepted from a float comparison.
Section numbers in the labels refer to proof.md.
"""
import itertools, math, sys
from fractions import Fraction as F
from math import comb

FAILED = []


def check(label, ok):
    ok = bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {label}")
    if not ok:
        FAILED.append(label)


# ------------------------------------------------------------------ rational enclosures
def exp_iv(x):
    """Rational (lo, hi) with lo <= e^x <= hi."""
    x = F(x)
    if x < 0:
        lo, hi = exp_iv(-x)
        return 1 / hi, 1 / lo
    k = 0
    while x > F(1, 2):
        x /= 2
        k += 1
    x = F(math.floor(x * 2 ** 200), 2 ** 200), F(math.ceil(x * 2 ** 200), 2 ** 200)
    out = []
    for v, up in zip(x, (0, 1)):
        s = t = F(1)
        for i in range(1, 30):
            t = t * v / i
            t = F(math.ceil(t * 2 ** 200) if up else math.floor(t * 2 ** 200), 2 ** 200)
            s += t
        out.append(s + (2 * t if up else 0))
    lo, hi = out
    for _ in range(k):
        lo, hi = F(math.floor(lo * lo * 2 ** 200), 2 ** 200), F(math.ceil(hi * hi * 2 ** 200), 2 ** 200)
    return lo, hi


def log_iv(x):
    """Rational (lo, hi) with lo <= log x <= hi, for x > 0; float guess, checked by exp_iv."""
    x = F(x)
    g = F(math.log(x))
    e = F(1, 10 ** 12)
    lo, hi = g - e, g + e
    if not (exp_iv(lo)[1] <= x <= exp_iv(hi)[0]):
        raise ArithmeticError("log enclosure")
    return lo, hi


def sqrt_iv(x, b=120):
    x = F(x)
    r = math.isqrt(math.floor(x * 4 ** b))
    return F(r, 2 ** b), F(r + 2, 2 ** b)


def pi_iv():
    def atan_inv(m):
        s, t, n, sg = F(0), F(1, m), 1, 1
        for _ in range(60):
            s += sg * t / n
            t /= m * m
            n += 2
            sg = -sg
        return s, t / n
    a, ea = atan_inv(5)
    b, eb = atan_inv(239)
    v, e = 16 * a - 4 * b, 16 * ea + 4 * eb
    return v - e, v + e


def conv(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] += x * y
    return r


# ------------------------------------------------------------------ 1. reduction to a chain
def matmul(A, B):
    Bt = list(zip(*B))
    return [[sum(x * y for x, y in zip(r, c) if x and y) for c in Bt] for r in A]


def reduction_checks(n, bad=False):
    """Johnson-scheme facts of Lemma 1 for all up sets {1..h}."""
    k = n // 2
    X = [frozenset(c) for c in itertools.combinations(range(n), k)]
    N = len(X)
    I = [[F(i == j) for j in range(N)] for i in range(N)]
    A = [[F(len(x & y) == k - 1) for y in X] for x in X]
    ev = [(k - j) ** 2 - j for j in range(k + 1)]
    E = []
    for j in range(k + 1):
        P = I
        for i in range(k + 1):
            if i != j:
                P = matmul(P, [[(A[a][b] - ev[i] * (a == b)) / (ev[j] - ev[i]) for b in range(N)] for a in range(N)])
        E.append(P)
    ok = all(sum(E[j][a][a] for a in range(N)) == comb(n, j) - (comb(n, j - 1) if j else 0) for j in range(k + 1))
    ok &= all(sum(comb(n, i) - (comb(n, i - 1) if i else 0) for i in range(l + 1)) == comb(n, l) for l in range(k + 1))
    zero = lambda M: not any(any(r) for r in M)
    tri = norm = attained = True
    for h in range(n + 1):
        D = [F(len(x & set(range(h)))) - F(h, 2) for x in X]
        ME = [[[D[a] * E[j][a][b] for b in range(N)] for a in range(N)] for j in range(k + 1)]
        for i in range(k + 1):
            for j in range(k + 1):
                if abs(i - j) != 1:
                    tri &= zero(matmul(E[i], ME[j]))
        for j in range(k):
            J = k - j                                   # link j joins spin J and spin J-1
            B = matmul(matmul(E[j], ME[j + 1]), ME[j])
            vals = set()
            for a in range(h % 2, h + 1, 2):
                for b in range((n - h) % 2, n - h + 1, 2):
                    J1, J2 = F(a, 2), F(b, 2)
                    if abs(J1 - J2) <= J - 1 and J <= J1 + J2:
                        vals.add((J * J - (J1 - J2) ** 2) * ((J1 + J2 + 1) ** 2 - J * J) / (4 * (4 * J * J - 1)))
            g2 = F(J * J * ((k + 1) ** 2 - J * J), 4 * (4 * J * J - 1))
            if bad:
                g2 = g2 * F(9, 10)
            norm &= all(v <= g2 for v in vals)
            P = B
            for v in vals:
                P = matmul(P, [[B[a][b] - v * (a == b) for b in range(N)] for a in range(N)])
            norm &= zero(P)                             # spectrum of B is inside {0} + vals
            if h == k:
                P = B
                for v in vals - {g2}:
                    P = matmul(P, [[B[a][b] - v * (a == b) for b in range(N)] for a in range(N)])
                attained &= g2 in vals and not zero(P)
    return ok, tri, norm, attained


# ------------------------------------------------------------------ 5. path for the lower bound on c
def flow(G, v, s, dt):
    """float: exp(dt*A) on levels 0..s+1, (A v)_l = g_{l-1} v_{l-1} - g_l v_{l+1}."""
    c = v[:s + 2]
    o = c[:]
    for k in range(1, 80):
        h = dt / k
        e = [0.0] * (s + 2)
        for i in range(s + 1):
            x = G[i] * h
            e[i + 1] += x * c[i]
            e[i] -= x * c[i + 1]
        c = e
        o = [x + y for x, y in zip(o, c)]
        if max(map(abs, c)) < 1e-22:
            break
    return o


def propose_path(X, hmax):
    """float proposal: go backward from the profile 1-(1-Q)^3, closing a link when its top level empties."""
    q = [math.exp(.5 * math.log(2 * math.pi) + (l + .5) * math.log(X) - X - math.lgamma(l + 1)) for l in range(X + 2)]
    shut = [l >= X - .5 or q[l] >= 1 for l in range(X + 2)]
    fr = shut.index(True)
    P = [1.0 if s else x * (3 - 3 * x + x * x) for x, s in zip(q, shut)]
    U = [0.0 if s else (1 - x) ** 3 for x, s in zip(q, shut)]
    a = [math.sqrt(P[0])] + [math.sqrt(P[l] - P[l - 1] if l < fr - 20 else U[l - 1] - U[l]) for l in range(1, fr + 1)]
    G = [math.sqrt(i + 1) for i in range(fr + 1)]
    seq = []
    for s in range(fr - 1, -1, -1):
        while True:
            b = flow(G, a, s, -hmax)
            if b[s + 1] > 0:
                seq.append((s, hmax, b, a))
                a = b
                continue
            lo, hi = 0.0, hmax
            for _ in range(70):
                m = (lo + hi) / 2
                lo, hi = (m, hi) if flow(G, a, s, -m)[s + 1] > 0 else (lo, m)
            b = flow(G, a, s, -lo)
            b[s + 1] = 0.0
            seq.append((s, lo, b, a))
            a = b[:s + 1]
            break
    s, h, b, a1 = seq[-1]
    seq[-1] = (s, h, [1.0, 0.0], a1)
    return seq[::-1]


def verify_path(seq, eta, B=500):
    """Exact check of condition (1) on a piecewise cubic amplitude path.  Return (time, final cumulative sums)."""
    to = lambda x: int(F(x) * (1 << B))
    Lmax = len(seq[-1][3]) + 1
    Glo = [math.isqrt((i + 1) << 80) for i in range(Lmax)]          # lower bounds for sqrt(i+1), times 2^40
    Gf = [math.sqrt(i + 1) for i in range(Lmax)]
    en, ed = (1 + F(eta)).as_integer_ratio()
    total, prev = F(0), [1 << B]
    for s, dt, a0, a1 in seq:
        n = s + 2
        if [to(x) for x in a0] != (prev + [0] * n)[:n]:
            raise ValueError("path is not continuous")
        prev = [to(x) for x in a1]
        total += F(dt) * en / ed

        def der(a):
            e = [0.0] * n
            for i in range(s + 1):
                e[i + 1] += Gf[i] * a[i]
                e[i] -= Gf[i] * a[i + 1]
            return e
        C, sq, fl = [], [], []
        for y0, y1, e0, e1 in zip(a0, a1, der(a0), der(a1)):        # Bernstein coefficients of a cubic
            b = (to(y0), to(y0) + to(e0 * dt / 3), to(y1) - to(e1 * dt / 3), to(y1))
            if min(b) < 0:
                raise ValueError("negative amplitude")
            c = (b[0], 3 * b[1], 3 * b[2], b[3])                    # scaled by binomials: product = convolution
            C.append(c)
            sq.append(conv(c, c))
            fl.append([2 * x for x in conv(c, (3 * (b[1] - b[0]), 6 * (b[2] - b[1]), 3 * (b[3] - b[2])))])
        M = [sum(x) for x in zip(*sq)]
        Md = [sum(x) for x in zip(*fl)]
        nu = max(F(abs(x), comb(5, i)) for i, x in enumerate(Md)) / min(F(x, comb(6, i)) for i, x in enumerate(M))
        nu = math.ceil(nu * (1 << 60))                              # |M'|/M <= nu/2^60
        front, rear = [None] * n, [None] * n
        P, Q = [0] * 7, [0] * 6
        for l in range(n - 1, 0, -1):
            P, Q = [x + y for x, y in zip(P, sq[l])], [x + y for x, y in zip(Q, fl[l])]
            front[l - 1] = (P, Q)
        P, Q = [0] * 7, [0] * 6
        for l in range(n - 1):
            P, Q = [x + y for x, y in zip(P, sq[l])], [x + y for x, y in zip(Q, fl[l])]
            rear[l] = (P, Q)
        dn, dd = F(dt).as_integer_ratio()
        for l in range(s + 1):
            cap, K, R = conv(C[l], C[l + 1]), 2 * Glo[l] * dn * en << 20, ed * dd
            for A, Ad in (front[l], rear[l]):
                if all(K * c >= ((abs(u) << 60) + nu * x) * R for c, u, x in zip(cap, conv(Ad, (1, 1)), A)):
                    break
            else:
                raise ValueError(f"flux bound violated at link {l}, stage {s}")
    m = sum(x * x for x in prev)
    cum, out = 0, []
    for x in prev:
        cum += x * x
        out.append(F(cum, m))
    return total, out


def endpoint_gap(X, cum):
    """Upper bound on the extra time to go from the path's end to the exact profile 1-(1-Q_l)_+^3 (Lemma 3)."""
    rX = math.isqrt(X)
    assert rX * rX == X
    p_lo, p_hi = pi_iv()
    e_lo, e_hi = exp_iv(-X)
    c_lo, c_hi = sqrt_iv(2 * p_lo)[0] * e_lo * rX, sqrt_iv(2 * p_hi)[1] * e_hi * rX
    f = len(cum) - 1
    lo, hi = [], []
    for l in range(f + 1):
        w = F(X ** l, math.factorial(l))
        lo.append(c_lo * w)
        hi.append(c_hi * w)
    ph = lambda q: q * (3 - 3 * q + q * q)
    if not ((lo[f] > 1 or 2 * f >= 2 * X - 1) and hi[f - 1] < 1 and 2 * f - 2 < 2 * X - 1):
        raise ValueError("front position")
    Pl, Ph = [ph(q) for q in lo[:f]] + [F(1)], [ph(q) for q in hi[:f]] + [F(1)]
    worst = F(0)
    for l in range(f):
        D = max(abs(cum[l] - Pl[l]), abs(cum[l] - Ph[l]))
        a = min(cum[l] - (cum[l - 1] if l else 0), Pl[l] - (Ph[l - 1] if l else 0))
        b = min(cum[l + 1] - cum[l], Pl[l + 1] - Ph[l])
        if a <= 0 or b <= 0:
            raise ValueError("endpoint")
        worst = max(worst, D * D / (4 * (l + 1) * a * b))
    return sqrt_iv(worst)[1]


# ------------------------------------------------------------------ 6. explicit profile: constants
class Iv:
    """Rational interval."""
    def __init__(s, a, b=None):
        s.a, s.b = F(a), F(a if b is None else b)

    def __add__(s, o):
        o = o if isinstance(o, Iv) else Iv(o)
        return Iv(s.a + o.a, s.b + o.b)

    def __neg__(s):
        return Iv(-s.b, -s.a)

    def __sub__(s, o):
        return s + (-(o if isinstance(o, Iv) else Iv(o)))

    def __mul__(s, o):
        o = o if isinstance(o, Iv) else Iv(o)
        v = [s.a * o.a, s.a * o.b, s.b * o.a, s.b * o.b]
        return Iv(min(v), max(v))

    def inv(s):
        if s.a <= 0:
            raise ZeroDivisionError
        return Iv(1 / s.b, 1 / s.a)


def small_t_check(V0, steps=40, tmax=F(1, 5)):
    """Lemma 5, region t <= 1/5: R(1-t-R/3) >= (1+0.51 t om)/(4-om) for both ends R, om = 1/w^2 <= 1, t om <= 1/V0."""
    for i in range(steps):
        t = Iv(tmax * i / steps, tmax * (i + 1) / steps)
        for j in range(steps):
            om = Iv(F(j, steps), F(j + 1, steps))
            if t.a * om.a > F(1, V0):
                continue
            tom = Iv(t.a * om.a, min(t.b * om.b, F(1, V0)))
            tw = Iv(0, sqrt_iv(t.b * tom.b)[1])                      # t/w = sqrt(t * t om)
            Rhi = (Iv(F(1, 2)) - om * (Iv(24) * (Iv(1) - tw)).inv()).inv()
            hb = t * (Iv(2) * (Iv(1) - tw)).inv()
            Rlo = Iv(2) * (Iv(1) - tw) * (Iv(1) - hb * F(1, 2))
            rhs = (Iv(1) + tom * F(51, 100)) * (Iv(4) - om).inv()
            for R in (Rhi, Rlo):
                if (R * (Iv(1) - t - R * F(1, 3))).a < rhs.b:
                    return False
    return True


def kappa_bound(V0, steps=2000):
    """Lemma 5, t >= 1/5: upper bound of 1/(4t) + (V/V_l) max(0, r(t-1) + r^2 t/3), valid for every V >= V0."""
    lam = F(1, 12 * V0)                                              # log q <= 1/(24 m), m >= V/2
    best = F(0)
    T = 40
    h = F(T * 1, steps)
    t = F(1, 5)
    while t < T:
        dt = h / 20 if t < 4 else h * 5
        u = t + dt
        r = Iv(1 / (exp_iv(u / 2)[1] - 1), 1 / (exp_iv(t / 2 - lam)[0] - 1))
        ti = Iv(t, u)
        z = (r * (ti - 1) + r * r * ti * F(1, 3)).b
        s = sqrt_iv(u / V0)[1]
        fac = 1 / (1 - s) if 2 * s <= 1 else F(2)
        best = max(best, 1 / (4 * t) + fac * max(F(0), z))
        t = u
    # t >= T, sqrt(t/V) <= 1/2: 1/V_l <= 2/V;  r <= 1.1 e^{-t/2}, and t e^{-t/2} decreases
    e = exp_iv(F(-T, 2))[1]
    best = max(best, F(1, 4 * T) + 2 * F(11, 10) * e * T * (1 + F(1, 2)))
    # t >= V/4: V_l >= 1/2, log q <= 1/12:  V * 2 * (3/2) * 1.2 t e^{-t/2} <= 0.9 V^2 e^{-V/8}, decreasing in V >= 16
    best = max(best, F(1, V0) + F(9, 10) * V0 * V0 * exp_iv(F(-V0, 8))[1])
    return best


def homotopy_sup(steps=1500):
    """Lemma 6: sup over y>0 of U log(1/U) / (2 y (1-U)), U = 1 - e^{-2 y^2}."""
    y0, y1 = F(1, 20), F(2)
    x = 2 * y0 * y0
    best = max(y0 * log_iv(1 / x)[1] / (1 - x), 1 / (2 * y1))        # y <= 1/20 and y >= 2
    a = y0
    while a < y1:
        b = a + (y1 - y0) / steps
        ea, eb = exp_iv(-2 * a * a), exp_iv(-2 * b * b)
        Ua, Ub = 1 - ea[1], 1 - eb[0]                                # enclosure of U on [a,b]
        # U/(1-U) increases, log(1/U)/y decreases
        best = max(best, Ub / (1 - Ub) * log_iv(1 / Ua)[1] / (2 * a))
        a = b
    return best


# ------------------------------------------------------------------ 7. test function for the upper bound on c
BITS = 500


def flow_int(G, v, s, dt, sign):
    """Fixed-point exp(sign*dt*A) on levels 0..s+1 (a proposal only; it is not trusted)."""
    n, d = dt.as_integer_ratio()
    q = 60 + d.bit_length() - 1
    n *= sign
    c, o, k = v[:s + 2], v[:s + 2], 1
    while True:
        e = [0] * (s + 2)
        for i in range(s + 1):
            e[i + 1] += G[i] * c[i]
            e[i] -= G[i] * c[i + 1]
        c = [(x * n >> q) // k for x in e]
        o = [x + y for x, y in zip(o, c)]
        k += 1
        if max(map(abs, c)) < 16:
            return o


def rho_upper(L):
    """Upper bounds of rho_l = sum_{i<l} 1/(2 sqrt(i+1)) + z, z = lim (sqrt(m+1/2) - sum_{i<=m} 1/(2 sqrt i))."""
    m, s = 4000, F(0)
    for i in range(1, m + 1):
        s += F(math.isqrt(4 ** 60 // i), 2 ** 61)                    # lower bound of 1/(2 sqrt i)
    z = sqrt_iv(F(2 * m + 1, 2))[1] - s + F(1, 10 ** 6)              # tail < 1e-6, see Lemma 7(a)
    out = [z]
    for i in range(1, L + 1):
        out.append(out[-1] + sqrt_iv(F(1, 4 * i))[1])
    return [F(math.ceil(x * 2 ** 80), 2 ** 80) for x in out]


def f_test(u, m, W):
    """f(u) = int_{-inf}^u (1/2) (W-|v-m|)_+^2 dv."""
    x = u - m
    if x <= -W:
        return F(0)
    if x <= 0:
        return (W + x) ** 3 / 6
    return W ** 3 / 3 - max(W - x, F(0)) ** 3 / 6


def certify_dual(gates, S0, m, W, hmax, tol, t0=.0625, sab=None):
    """Return (V, steps): V >= E f(rho_l - S0) for every admissible trajectory of the limit chain at time S0."""
    L, ONE = len(gates), 1 << BITS
    G = [math.isqrt((i + 1) << 120) for i in range(L + 1)]
    Gup = [math.isqrt((i + 1) << 80) + 1 for i in range(L + 1)]
    rho = rho_upper(L)
    a, As, T = [ONE], [], []
    for s in range(L):
        e = gates[s + 1] if s + 1 < L else float(S0)
        a = a + [0]
        As.append(a)
        T.append((gates[s], e))
        a = flow_int(G, a, s, e - gates[s], 1)
    fv = [f_test(r - S0, m, W) for r in rho]
    bump = W ** 3 / 3 - fv[L]                                        # so that every closed level is covered too
    if sab == "coupling":
        Gup = [x * 101 // 100 for x in Gup]
    wanted = fv
    if sab == "terminal":
        fv = [x * F(999, 1000) for x in fv]
    b, Bs = [int(x * 2 ** 100) * y >> 100 for x, y in zip(fv, a)], [None] * L
    for s in range(L - 1, -1, -1):
        Bs[s] = b
        b = flow_int(G, b, s, T[s][1] - T[s][0], -1)[:s + 1]
    PB = 90                                                          # phi is stored as integer / 2^PB
    kap = 1 << (PB - 20)
    tolI = F(tol)
    need = [math.ceil(x * 2 ** PB) for x in wanted]
    steps, later, rlater = 0, None, L                                           # later = phi just after the current node
    for s in range(L - 1, -1, -1):
        lo, hi = T[s]
        n = s + 2
        cache = {}

        def node(t):
            if t in cache:
                return cache[t]
            a = flow_int(G, As[s], s, t - lo, 1) if t > lo else As[s]
            b = flow_int(G, Bs[s], s, hi - t, -1) if t < hi else Bs[s]
            op = t == lo
            k = n - 1 if op else n
            p = [(b[i] << PB) // a[i] if a[i] else 0 for i in range(k)]
            d = [0] * n                                              # derivative of phi, scaled 2^PB
            da = [0] * n
            for i in range(s + 1):
                da[i + 1] += G[i] * a[i] >> 60
                da[i] -= G[i] * a[i + 1] >> 60
            for i in range(k - 1):
                w = b[i + 1] * a[i] - b[i] * a[i + 1]
                if a[i]:
                    d[i] -= ((G[i] * w >> 60) << PB) // (a[i] * a[i])
                if a[i + 1]:
                    d[i + 1] -= ((G[i] * w >> 60) << PB) // (a[i + 1] * a[i + 1])
            if op:
                p.append(p[-1])
                d[-1] = d[-2] // 2
            if t == S0:
                p = [x + 2 for x in p]
            cache[t] = (p, d, a, da)
            return cache[t]
        stack = [(lo if s else t0, hi)]
        while stack:
            x0, x1 = stack.pop()
            q = try_step(node(x0), node(x1), x1 - x0, s, Gup, kap, tolI, PB, rlater) if x1 - x0 <= hmax else None
            if q is None:
                if x1 - x0 < 1e-4:
                    raise ValueError(f"no certificate near t={x0:.4f}")
                y = (x0 + x1) / 2
                stack += [(x0, y), (y, x1)]
                continue
            left, right, rlater = q
            steps += 1
            # phi may only drop when time increases through a node; closed levels carry the top value
            if later is None:
                if not all(r >= z for r, z in zip(right, need)):
                    raise ValueError("terminal condition")
            else:
                rr = right + [right[-1]] * (len(later) - len(right))
                if not all(x >= y for x, y in zip(rr, later)):
                    raise ValueError("jump of the wrong sign")
            later = left
    # start: mass above level 0 at time t0 is at most sin^2 t0 <= t0^2
    p0, p1 = later[0], later[1]
    V = (F(p0) + F(max(0, p1 - p0)) * F(t0) ** 2) / 2 ** PB
    return V + tolI * S0 + max(bump, 0) + F(1, 10 ** 9), steps


def try_step(L0, L1, dt, s, Gup, kap, tol, PB, rlater):
    """Exact test of  -phi_l' + tol >= sum of g |dphi| alpha_{l+-1}/alpha_l  for cubic phi, alpha on one step."""
    n = s + 2
    p0, d0, a0, e0 = L0
    p1, d1, a1, e1 = L1
    dn, dd = dt.as_integer_ratio()
    third = lambda x: x * dn // (3 * dd)
    # far behind the front (levels < r) phi is the constant kap; r may only grow with time
    r = min(rlater, n - 1)
    while r and any(3 * Gup[r - 1] * abs(p[r]) * a[r] * tol.denominator > (a[r - 1] * tol.numerator << (PB + 40))
                    for p, a in ((p0, a0), (p1, a1))):
        r -= 1
    ph = [(kap,) * 4] * r
    for l in range(r, n):
        ph.append(tuple(kap + x for x in (p0[l], p0[l] + third(d0[l]), p1[l] - third(d1[l]), p1[l])))
    lo = max(r - 1, 0)
    al = {}
    for l in range(lo, n):
        c = (a0[l], a0[l] + third(e0[l]), a1[l] - third(e1[l]), a1[l])
        if min(c) < 0 or c[3] <= 0:
            return None
        al[l] = (c[0], 3 * c[1], 3 * c[2], c[3])
    K = 3 * dn                                                       # everything is multiplied by dt
    F_ = {}
    for l in range(lo, n - 1):
        b, c = ph[l], ph[l + 1]
        df = (abs(c[0] - b[0]), 3 * abs(c[1] - b[1]), 3 * abs(c[2] - b[2]), abs(c[3] - b[3]))
        F_[l] = (conv(df, al[l + 1]), conv(df, al[l]))
    tn, td = tol.as_integer_ratio()
    for l in range(lo, n):
        b = ph[l]
        x, y, z = b[0] - b[1], b[1] - b[2], b[2] - b[3]              # -phi'/3 in Bernstein form of degree 2
        lhs = conv((3 * x, 3 * (x + 2 * y), 3 * (2 * y + z), 3 * z), al[l])
        tt = conv((1, 3, 3, 1), al[l])
        up, dw = F_.get(l), F_.get(l - 1)
        for i in range(7):
            R = 0
            if up:
                R += Gup[l] * up[0][i]
            if dw:
                R += Gup[l - 1] * dw[1][i]
            if (((lhs[i] * dd) << 40) + (((tn * dn * tt[i]) << (PB + 40)) // td)) < R * dn:
                return None
    return [b[0] for b in ph], [b[3] for b in ph], r


def late_error(S0, m, W, L):
    """Lemma 9: sum_{l>=l0} h_l (h_l^2+h_{l-1}^2)/12 + (W/8) h_{l0-1}^2, h_l = 1/(2 sqrt(l+1))."""
    # l0 = first l with rho_{l+1} > S0 + m - W;  rho_l <= sqrt(l+1/2) + 1/1000 for l >= 20 (Lemma 7(a))
    c = S0 + m - W
    l0 = 20
    while (c - F(1, 1000)) ** 2 >= l0 + F(3, 2):
        l0 += 1
    if l0 == 20:
        raise ValueError("S0 too small")
    s, M = F(0), 20000
    for l in range(l0, M):
        s += F(math.isqrt(4 ** 40 // (l + 1)) + 1, 2 ** 41) * (F(1, 4 * (l + 1)) + F(1, 4 * l)) / 12
        s = F(math.ceil(s * 2 ** 80), 2 ** 80)
    return s + sqrt_iv(F(1, M - 1))[1] / 24 + W / 32 / l0, l0


def rayleigh_mean_lower(q, m, W, cells=1500):
    """Lower bound of E f(q-Y) for P(Y>y) = e^{-2y^2}.  With g(y) = 1-e^{-2y^2} it equals int_0^inf f'(q-y) g(y) dy."""
    top = q - m + W
    h = top / cells
    fp = lambda y: max(W - abs(q - y - m), F(0)) ** 2 / 2
    r = lambda x: F(math.floor(x * 2 ** 100), 2 ** 100)
    s = F(0)
    e0 = (F(1), F(1))
    for i in range(cells):
        y0, y1 = h * i, h * (i + 1)
        e1 = exp_iv(-2 * y1 * y1)
        mass = f_test(q - y0, m, W) - f_test(q - y1, m, W)           # int of f'(q-y) over the cell
        g0 = 1 - e0[1]
        # int (g - g(y0)) >= h * (chord)/2 where g is concave (y >= 1/2), >= h * (tangent)/2 where convex
        inc = F(0)
        if y0 >= F(1, 2):
            inc = max(F(0), e0[0] - e1[1]) * h / 2
        elif y1 <= F(1, 2):
            inc = 4 * y0 * e0[0] * h * h / 2
        s = r(s + mass * g0 + min(fp(y0), fp(y1)) * inc)
        e0 = e1
    return s


# opening times of the links in the proposed test function (floats, not trusted)
GATES = [
    0, 0.37586602485711024, 0.70114382476797987, 0.97526385699564577, 1.2179008888465803,
    1.438317853437822, 1.641707681341859, 1.8313758686667325, 2.0096297609850251, 2.1781851749794718,
    2.3383733846126993, 2.4912577775806719, 2.6377056434300523, 2.7784355216139311, 2.9140500970640857,
    3.0450599594398895, 3.1719012833953615, 3.2949493050518104, 3.4145288037954997, 3.5309223986905405,
    3.6443772163497266, 3.7551103215746746, 3.863313190594778, 3.9691554302787568, 4.0727878936088926,
    4.1743453045067218, 4.2739484787922049, 4.3717062092451551, 4.4677168690765274, 4.562069777994596,
    4.6548463673641152, 4.7461211749598613, 4.8359626950131407, 4.9244341053125069, 5.0115938898338612,
    5.0974963725974289, 5.1821921760840111, 5.2657286155229839, 5.3481500386385097, 5.4294981189691987,
    5.509812109625484, 5.5891290632904909, 5.6674840233765966, 5.7449101905000299, 5.8214390678071757,
    5.8971005881616465, 5.9719232257630512, 6.045934094403397, 6.1191590342615969, 6.1916226888805728,
    6.2633485737550885, 6.3343591377742738, 6.404675818604276, 6.4743190929580434, 6.5433085225773455,
    6.6116627966426371, 6.6793997712278586, 6.7465365063271658, 6.8130893008983486, 6.8790737262922068,
    6.9445046583686034, 7.0093963085373225, 7.0737622539062235, 7.1376154666696161, 7.2009683428270401,
    7.2638327302859311, 7.3262199563717623, 7.3881408547447176, 7.4496057917035579, 7.5106246918439563,
    7.5712070630294672, 7.6313620206286954, 7.6910983109704736, 7.7504243339702166, 7.8093481648836471,
    7.8678775751490981, 7.9260200522853292, 7.9837828188181623, 8.0411728502159026, 8.098196891820109,
    8.154861474764532, 8.2111729308808616, 8.2671374065953902, 8.322760875825292, 8.3780491518877547,
    8.4330078984387029, 8.4876426394612121, 8.5419587683268166, 8.5959615559553821, 8.6496561581018714,
    8.7030476218004758, 8.7561408909992817, 8.8089408114205838, 8.8614521346847006, 8.9136795217374516,
    8.9656275456241215, 9.0173006936552493, 9.0687033690123293, 9.1198398918439114, 9.1707144999052055,
    9.2213313487963351, 9.2716945118564773, 9.321807979772311, 9.3716756599605535, 9.4213013757843456,
    9.47068886566327, 9.5198417821354866, 9.5687636909289449, 9.6174580700957097, 9.6659283092605595,
    9.7141777090303965, 9.7622094806068969, 9.8100267456390089, 9.8576325363464878, 9.9050297959395301,
    9.9522213793530909, 9.9992100543083176, 10.04599850270707, 10.092589322359405, 10.138985029038048,
    10.185188058848402, 10.231200770897638, 10.277025450242043, 10.322664311087744, 10.368119500216716,
    10.413393100607362, 10.458487135216407, 10.503403570887896, 10.548144322353178, 10.592711256285838,
    10.637106195374868, 10.681330922379489, 10.725387184129861, 10.769276695438132, 10.813001142885595,
    10.856562188452813, 10.899961472960939, 10.943200619294167, 10.986281235374937, 11.029204916865794,
    11.071973249573903, 11.114587811536905, 11.157050174771731, 11.199361906670994, 11.241524571035445,
    11.283539728734485, 11.325408937991151, 11.367133754292754, 11.40871572993251, 11.450156413193607,
    11.491457347191414, 11.532620068395538, 11.573646104858721, 11.614536974184363, 11.655294181270056,
    11.695919215868431, 11.736413550011106, 11.77677863534463, 11.817015900429965, 11.857126748058663,
    11.897112552639522, 11.936974657709262, 11.976714373619236, 12.016332975447494, 12.055831701182489,
    12.095211750219633, 12.134474282206847, 12.173620416269429, 12.212651230637244, 12.251567762690758,
    12.290371009434649, 12.329061928400408, 12.367641438971724, 12.406110424119174, 12.444469732523729,
    12.482720181061627, 12.520862557617443, 12.558897624185875, 12.596826120218045, 12.634648766163393,
    12.672366267154146, 12.709979316776241, 12.747488600867648, 12.784894801283178, 12.822198599563228,
    12.859400680443677, 12.896501735144065, 12.933502464372364, 12.970403580986563, 13.007205812256874,
    13.043909901675946, 13.080516610270717, 13.117026717376069, 13.153441020838823, 13.189760336630284,
    13.225985497856655, 13.262117353168703, 13.29815676458538, 13.334104604760295, 13.369961753734074,
    13.405729095230587, 13.441407512568738, 13.476997884274912, 13.512501079492923, 13.547917953298109,
    13.583249342029594, 13.61849605875967, 13.653658889020289, 13.688738586905581, 13.72373587166339,
    13.758651424880874, 13.79348588835718, 13.828239862741636, 13.862913906998784, 13.897508538742148,
    13.93202423545816, 13.966461436619159, 14.00082054666254, 14.035101938790236, 14.069305959520584,
    14.103432933903511, 14.13748317128965, 14.171456971525501, 14.205354631429834, 14.23917645139241,
    14.272922741923804, 14.306593829976599, 14.340190064852727, 14.373711823511131, 14.407159515092854,
    14.440533584490522, 14.473834514803862, 14.507062828544766, 14.540219087483884, 14.573303891066498,
    14.606317873367088, 14.639261698600714, 14.672136055261401, 14.704941649013932, 14.737679194521093,
    14.770349406443684, 14.802952989899318, 14.835490630708518, 14.867962985787747, 14.900370674067217,
    14.932714268314774, 14.964994288234521, 14.997211195179359, 15.029365388771497, 15.061457205664675,
    15.093486920609106, 15.125454749896148, 15.157360857169262, 15.189205361491359, 15.220988347461788,
    15.252709877079901, 15.284370002960953, 15.315968782425832, 15.34750629191368, 15.37898264110706,
    15.410397986120101, 15.44175254108181, 15.473046587457407, 15.504280480492573, 15.535454652243617,
    15.566569610774737, 15.59762593525994, 15.628624266923, 15.659565295974721, 15.690449744955057,
    15.721278349142921, 15.75205183494087, 15.782770897356086, 15.813436177862283, 15.844048244020769,
    15.874607572249296, 15.905114535044314, 15.93556939378449, 15.965972297976279, 15.996323291455274,
    16.026622325648702, 16.056869279553393, 16.087063985613558, 16.117206260217213, 16.147295937096931,
    16.177332901546038, 16.20731712307699, 16.237248683988458, 16.267127801305719, 16.296954839751283,
    16.326730313817642, 16.356454877665776, 16.38612930245656, 16.41575444179583, 16.445331187166421,
    16.474860416417176, 16.50434293944592, 16.533779445998697, 16.563170460878325, 16.592516311706706,
    16.621817113670751, 16.651072774412366, 16.680283020474086, 16.709447444608927, 16.738565570973865,
    16.767636932944786, 16.796661156238688, 16.825638038444048, 16.854567615204804, 16.883450203441907,
    16.91228641336982, 16.941077123827693, 16.969823419570368, 16.998526494370275, 17.02718752946263,
    17.055807562137815, 17.084387363101552, 17.112927342603886, 17.141427503587199, 17.169887455013289,
    17.198306490443741, 17.226683726754359, 17.255018286870111, 17.283309500229628, 17.311557087139612,
    17.33976129019192, 17.367922919340952, 17.396043288388832, 17.424124039486127, 17.452166876660797,
    17.480173254663651, 17.508144088982046, 17.536079559838658, 17.563979072425152, 17.591841406594948,
    17.619665045763327, 17.647448625179628, 17.675191395413329, 17.702893571036139, 17.730556440296876,
    17.758182158259274, 17.785773232440601, 17.813331819079966, 17.840859044243544, 17.868354602869452,
    17.895816837417286, 17.923243352300073, 17.950632015472422, 17.977982001959663, 18.005294430714045,
    18.032572216637565, 18.059819039906454, 18.087037763559156, 18.11422902054991, 18.141390789652984,
    18.168519417902896, 18.195611794151212, 18.22266757308752, 18.249689995062951, 18.2766843828846,
    18.303654835731695, 18.330601232346741, 18.357519070835526, 18.38440300785529, 18.411251879301165,
    18.438070826097327, 18.464867550793638, 18.49164502560275, 18.518397948095977, 18.545118350618829,
    18.571805933732772, 18.59847047709615, 18.625120217301944, 18.651749727543571, 18.678347464031948,
    18.704916245147057, 18.731471811851772, 18.75801435393802, 18.7845266563717, 18.811013712530439,
    18.837496350377197, 18.863958087282015, 18.890390657742209, 18.91682672426472, 18.943232314692928,
    18.969633751366541, 18.996018808028875, 19.022394402204167, 19.04876004786593, 19.075117761739691,
    19.101469053817944, 19.127815701009471, 19.154159607556469, 19.180502850161904, 19.206847697206104,
    19.233196635427117, 19.259552401071645, 19.285918016879091, 19.312296836287672, 19.338692596643416,
    19.365109483746931, 19.391552210815636, 19.418026115976467, 19.444537283860665, 19.471092698957378,
    19.4977004414229, 19.524369940554298, 19.551112307998885, 19.577940783455716, 19.604871342735802,
    19.631923546350865, 19.659121755347144, 19.686496928020283, 19.714089374781757, 19.741953175730341,
    19.770163670213339, 19.798831093133639, 19.828127876007258, 19.858351134857969, 19.890098500395997,
    19.924991476116286]


# ------------------------------------------------------------------ 4. the exact value of T(4)
class Q23:
    """Numbers a + b sqrt2 + c sqrt3 + d sqrt6 with rational a, b, c, d."""
    def __init__(s, a=0, b=0, c=0, d=0):
        s.v = tuple(map(F, (a, b, c, d)))

    def __add__(s, o):
        return Q23(*(x + y for x, y in zip(s.v, o.v)))

    def __mul__(s, o):
        a, b, c, d = s.v
        e, f, g, h = o.v
        return Q23(a * e + 2 * b * f + 3 * c * g + 6 * d * h, a * f + b * e + 3 * c * h + 3 * d * g,
                   a * g + c * e + 2 * b * h + 2 * d * f, a * h + d * e + b * g + c * f)

    def __eq__(s, o):
        return s.v == o.v

    def iv(s):
        r = [Iv(1), Iv(*sqrt_iv(2)), Iv(*sqrt_iv(3)), Iv(*sqrt_iv(6))]
        t = Iv(0)
        for x, y in zip(s.v, r):
            t = t + y * x
        return t


def t4_checks(end_shift=0):
    g0, g1 = Q23(0, 0, F(1, 3)), Q23(0, 0, 0, F(1, 3))                # couplings 1/sqrt3, sqrt(2/3)
    dot = lambda x, y: x[0] * y[0] + x[1] * y[1] + x[2] * y[2]
    one, zero = Q23(1), Q23()
    axis, e = (g1, zero, g0), (g0, zero, g1 * Q23(-1))
    p = (g1, g0, zero)                                               # after link 0 turned by arccos sqrt(2/3)
    q = (Q23(0, 0, 0, F(1, 6)), Q23(0, F(1, 2)), Q23(0, 0, F(1, 3) + end_shift))   # sqrt(1/6), sqrt(1/2), sqrt(1/3)
    ok = g0 * g0 + g1 * g1 == one and dot(axis, axis) == one and dot(p, p) == one and dot(q, q) == one
    ok = ok and dot(axis, p) == dot(axis, q)                         # same circle around the conserved axis
    ok = ok and dot(p, e) == p[1] * g1                               # tan(start angle) = sqrt(2/3)
    ok = ok and dot(q, e) * Q23(3) == q[1] * Q23(-1)                 # tan(end angle) = -1/3
    # cos(tau) = <p_perp, q_perp>/(5/9) > -1/2, hence both dual minors stay positive
    c = (dot(p, e) * dot(q, e) + p[1] * q[1]) * Q23(F(9, 5))
    return ok and c.iv().a > F(-1, 2) and c.iv().b < 1


def main():
    print("1. Reduction to a chain (Lemma 1, exact linear algebra)")
    for n in (2, 4, 6):
        ok, tri, norm, att = reduction_checks(n)
        check(f"n={n}: dimensions d_j and cumulative weights C(n,l)/C(n,n/2)", ok)
        check(f"n={n}: every up set couples only neighbouring levels j, j+1", tri)
        check(f"n={n}: every coupling is at most g_j; the half set h=n/2 attains all g_j", norm and att)

    print("\n2. Exact value T(4) = sqrt3 arccos sqrt(2/3) + arctan sqrt(2/3) + arctan(1/3) (Theorem 2)")
    check("n=4: the two-stage path ends exactly at the target and the dual minors stay positive", t4_checks())

    print("\n3. Lower bound on c (Theorem 3)")
    X0 = 144
    seq = propose_path(X0, .02)
    eta = F(1, 2000)
    Tp, cum = verify_path(seq, eta)
    gap = endpoint_gap(X0, cum)
    check(f"early path: {len(seq)} cubic pieces, flux bound holds on every link at all times", True)
    check(f"early path reaches the profile 1-(1-Q)^3 at X=144 in time {float(Tp + gap):.6f} < 11.2235", Tp + gap < F(112235, 10 ** 4))
    check("Lemma 5, region t <= 1/5 (interval grid)", small_t_check(143))
    kb = kappa_bound(143)
    check(f"Lemma 5, region t >= 1/5: loss constant {float(kb):.4f} <= 1.3", kb <= F(13, 10))
    # case 2 of Lemma 5: ((w+1/2)/w)^2 (3+2 sqrt3)(l+1)M'/(M(n-l+1)) >= 9 for w <= 1.3, M' >= M >= 143
    c2 = (F(18, 13)) ** 2 * (3 + 2 * sqrt_iv(3)[0]) * (1 - F(8, 10) / 143) / (1 + F(18, 10) / 143)
    check(f"Lemma 5, link next to the front: {float(c2):.3f} >= 9", c2 >= 9)
    hs = homotopy_sup()
    check(f"Lemma 6: supremum {float(hs):.5f} <= 0.6156", hs <= F(6156, 10 ** 4))
    loss = F(13, 20) * (1 + F(13, 1430)) * 4 / 12
    low = 4 * (12 - Tp - gap) - loss - 2 * log_iv(3)[1] * hs
    check(f"liminf sqrt(n)(pi-T(n)) >= {float(low):.5f} > 1.5", low > F(3, 2))

    print("\n4. Upper bound on c (Theorem 4)")
    S0, m, W = 20, F(-142096875, 10 ** 8), F(20865, 10 ** 4)
    V, steps = certify_dual(GATES, S0, m, W, .03, F(1, 25000))
    E, l0 = late_error(F(S0), m, W, 0)
    cu = F(219, 100)
    mean = rayleigh_mean_lower(cu / 4, m, W)
    check(f"test function: {steps} cubic pieces, quadratic form <= 0 at all times, start value V = {float(V):.6f}", True)
    print(f"       late-time error E = {float(E):.6f} (first level {l0}); mean of f at c=2.19: {float(mean):.6f}")
    check("V + E < mean of f under the final law at c = 2.19, so limsup sqrt(n)(pi-T(n)) <= 2.19", V + E < mean)

    print("\n5. Negative controls (each must be rejected)")

    def rejected(fn, *a, **k):
        try:
            fn(*a, **k)
        except ValueError as err:
            return str(err)
        return ""
    _, _, norm, _ = reduction_checks(4, bad=True)
    check("couplings g_j^2 reduced by 10% (n=4)", not norm)
    check("T(4) path with a wrong end point", not t4_checks(F(1, 100)))
    r = rejected(verify_path, seq, F(-1, 1000))
    check(f"early path run 0.1% too fast: {r}", r)
    s5 = list(seq)
    s, dt, a0, a1 = s5[300]
    s5[300] = (s, dt, a0, [x * (1 + 1e-3 * (i % 2)) for i, x in enumerate(a1)])
    r = rejected(verify_path, s5, eta)
    check(f"one node of the early path changed by 0.1%: {r}", r)
    s6 = list(seq)
    del s6[200]
    r = rejected(verify_path, s6, eta)
    check(f"one piece of the early path deleted: {r}", r)
    check("Lemma 5 inequality is false on the larger region t <= 1/2", not small_t_check(143, 20, F(1, 2)))
    check("loss constant 1.2 and supremum 0.6 are not accepted", kb > F(12, 10) and hs > F(6, 10))
    r = rejected(certify_dual, GATES, S0, m, W, .04, F(1, 50000), sab="terminal")
    check(f"test function with end values lowered by 0.1%: {r}", r)
    r = rejected(certify_dual, GATES, S0, m, W, .04, F(1, 50000), sab="coupling")
    check(f"test function against couplings 1% too large: {r}", r)
    check("the certificate does not prove c <= 2.17", not V + E < rayleigh_mean_lower(F(217, 400), m, W))
    check("the certificate does not prove c >= 1.6", not low > F(8, 5))

    print()
    if FAILED:
        print(f"{len(FAILED)} CHECK(S) FAILED")
        return 1
    print("ALL CHECKS PASSED: 1.5 < liminf <= limsup <= 2.19.  Existence of the limit is NOT decided.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
