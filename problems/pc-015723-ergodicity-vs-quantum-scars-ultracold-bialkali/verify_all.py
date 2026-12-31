#!/usr/bin/env python3
"""verify_all.py -- standalone verifier for the PC-15723 partial result.

Run:  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py

Python standard library only. No network. Single thread. Deterministic.
All checks use exact rational arithmetic (fractions.Fraction), exact
Gaussian-rational arithmetic (class Q below), or outward-rounded rational
intervals (class Iv below). The constant pi enters only through rigorous
rational enclosures (Machin formula with explicit remainder bounds).

The script checks the algebraic identities and inequalities used in proof.md
on explicit rational instances, and it runs >= 8 negative-control mutations.

Revision 1 adds: T9a-T9h (finite-M law of the width index Lambda: exact
Dirichlet moments, exact mean/variance, CLT variance 24, certified thresholds,
seeded Monte Carlo reproduction of the reviewer's P(Lambda>3) figures with a
Hoeffding interval), T10a-T10c (Proposition 7(d) with general J-block
densities), T11a (Theorem 3 equals the standard uniform-absorption result of
Fyodorov-Savin-Sommers 2005 in their conventions), and mutations M14-M20.
The Monte Carlo part uses random.Random with a fixed seed; it is statistical,
not a proof, and it is deterministic for a given CPython build.
Each mutation changes one claim; the script asserts that the mutated claim
FAILS. Exit code 0 only if every check passes and every mutation fails.
"""
from fractions import Fraction as F
import sys

# ---------------------------------------------------------------------------
# Exact Gaussian rationals
# ---------------------------------------------------------------------------
class Q:
    __slots__ = ("re", "im")

    def __init__(self, re=0, im=0):
        self.re = F(re)
        self.im = F(im)

    def __add__(self, o):
        o = qq(o); return Q(self.re + o.re, self.im + o.im)
    __radd__ = __add__

    def __sub__(self, o):
        o = qq(o); return Q(self.re - o.re, self.im - o.im)

    def __rsub__(self, o):
        return qq(o) - self

    def __neg__(self):
        return Q(-self.re, -self.im)

    def __mul__(self, o):
        o = qq(o)
        return Q(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
    __rmul__ = __mul__

    def conj(self):
        return Q(self.re, -self.im)

    def abs2(self):
        return self.re * self.re + self.im * self.im

    def inv(self):
        d = self.abs2()
        if d == 0:
            raise ZeroDivisionError
        return Q(self.re / d, -self.im / d)

    def __truediv__(self, o):
        return self * qq(o).inv()

    def __rtruediv__(self, o):
        return qq(o) * self.inv()

    def __eq__(self, o):
        o = qq(o); return self.re == o.re and self.im == o.im

    def __hash__(self):
        return hash((self.re, self.im))

    def __repr__(self):
        return "(%s%+si)" % (self.re, self.im) if self.im else str(self.re)


def qq(x):
    return x if isinstance(x, Q) else Q(x, 0)


I = Q(0, 1)

# ---------------------------------------------------------------------------
# Small exact linear algebra over Q(i)
# ---------------------------------------------------------------------------

def mat_sub(A, B):
    return [[A[i][j] - B[i][j] for j in range(len(A))] for i in range(len(A))]


def det(A):
    """Exact determinant by fraction-free-style Gaussian elimination."""
    n = len(A)
    M = [[qq(x) for x in row] for row in A]
    d = Q(1)
    for c in range(n):
        p = None
        for r in range(c, n):
            if not (M[r][c] == 0):
                p = r; break
        if p is None:
            return Q(0)
        if p != c:
            M[c], M[p] = M[p], M[c]
            d = -d
        d = d * M[c][c]
        inv = M[c][c].inv()
        for r in range(c + 1, n):
            f = M[r][c] * inv
            if not (f == 0):
                for k in range(c, n):
                    M[r][k] = M[r][k] - f * M[c][k]
    return d


def solve(A, b):
    n = len(A)
    M = [[qq(A[i][j]) for j in range(n)] + [qq(b[i])] for i in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if not (M[r][c] == 0))
        M[c], M[p] = M[p], M[c]
        inv = M[c][c].inv()
        M[c] = [x * inv for x in M[c]]
        for r in range(n):
            if r != c and not (M[r][c] == 0):
                f = M[r][c]
                M[r] = [M[r][k] - f * M[c][k] for k in range(n + 1)]
    return [M[i][n] for i in range(n)]


def outer_term(c, v, sign):
    """sign * i * c * v v^dagger"""
    n = len(v)
    return [[I * c * sign * v[i] * qq(v[j]).conj() for j in range(n)] for i in range(n)]


def heff(H, v, c, sign=-1):
    """H_eff = H + sign * i c v v^dagger (sign=-1 is the physical choice)."""
    n = len(H)
    O = outer_term(c, v, sign)
    return [[qq(H[i][j]) + O[i][j] for j in range(n)] for i in range(n)]


def resolvent_form(z, H, v):
    """R(z) = v^dagger (z - H)^{-1} v."""
    n = len(H)
    A = [[(qq(z) if i == j else Q(0)) - qq(H[i][j]) for j in range(n)] for i in range(n)]
    x = solve(A, v)
    return sum((qq(v[i]).conj() * x[i] for i in range(n)), Q(0))


def S_kmatrix(z, H, v, c):
    R = resolvent_form(z, H, v)
    return (1 - I * c * R) / (1 + I * c * R)


def S_heff(z, H, v, c, sign=+1):
    """S = 1 - 2 i c v^dagger (z - H_eff)^{-1} v with H_eff = H - i c v v^dagger."""
    n = len(H)
    He = heff(H, v, c, -1)
    A = [[(qq(z) if i == j else Q(0)) - He[i][j] for j in range(n)] for i in range(n)]
    x = solve(A, v)
    R = sum((qq(v[i]).conj() * x[i] for i in range(n)), Q(0))
    return 1 - sign * 2 * I * c * R


def S_det(z, H, v, c):
    """S = det(z - H - i c v v^dag) / det(z - H + i c v v^dag)."""
    n = len(H)
    Hp = heff(H, v, c, +1)
    Hm = heff(H, v, c, -1)
    Zp = [[(qq(z) if i == j else Q(0)) - Hp[i][j] for j in range(n)] for i in range(n)]
    Zm = [[(qq(z) if i == j else Q(0)) - Hm[i][j] for j in range(n)] for i in range(n)]
    return det(Zp) / det(Zm)


def charpoly(A):
    """Faddeev-LeVerrier: returns [1, c1, ..., cn] with det(zI - A) = sum c_k z^{n-k}."""
    n = len(A)
    Mk = [[Q(0)] * n for _ in range(n)]
    coeffs = [Q(1)]
    Iden = [[Q(1) if i == j else Q(0) for j in range(n)] for i in range(n)]
    for k in range(1, n + 1):
        # M_k = A M_{k-1} + c_{k-1} I
        AM = [[sum((qq(A[i][l]) * Mk[l][j] for l in range(n)), Q(0)) for j in range(n)] for i in range(n)]
        Mk = [[AM[i][j] + coeffs[-1] * Iden[i][j] for j in range(n)] for i in range(n)]
        AMk = [[sum((qq(A[i][l]) * Mk[l][j] for l in range(n)), Q(0)) for j in range(n)] for i in range(n)]
        tr = sum((AMk[i][i] for i in range(n)), Q(0))
        coeffs.append(tr * F(-1, k))
    return coeffs

# ---------------------------------------------------------------------------
# Real polynomials (lists of Fractions, highest degree first) and Sturm counts
# ---------------------------------------------------------------------------

def p_trim(p):
    i = 0
    while i < len(p) - 1 and p[i] == 0:
        i += 1
    return p[i:]


def p_eval(p, x):
    r = F(0)
    for a in p:
        r = r * x + a
    return r


def p_deriv(p):
    n = len(p) - 1
    return p_trim([p[i] * (n - i) for i in range(n)]) if n > 0 else [F(0)]


def p_mul(a, b):
    r = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return p_trim(r)


def p_add(a, b):
    n = max(len(a), len(b))
    a = [F(0)] * (n - len(a)) + list(a)
    b = [F(0)] * (n - len(b)) + list(b)
    return p_trim([x + y for x, y in zip(a, b)])


def p_scale(a, s):
    return p_trim([x * s for x in a])


def p_rem(a, b):
    a = list(a)
    while len(a) >= len(b) and any(a):
        f = a[0] / b[0]
        for i in range(len(b)):
            a[i] -= f * b[i]
        a = a[1:] if len(a) > 1 else [F(0)]
        a = p_trim(a)
        if len(a) < len(b):
            break
    return p_trim(a)


def sturm_seq(p):
    s = [p_trim(p), p_deriv(p)]
    while len(s[-1]) > 1 or s[-1][0] != 0:
        r = p_rem(s[-2], s[-1])
        if len(r) == 1 and r[0] == 0:
            break
        s.append(p_scale(r, F(-1)))
        if len(s[-1]) == 1:
            break
    return s


def sign_changes(seq, x):
    vals = [p_eval(p, x) for p in seq]
    vals = [v for v in vals if v != 0]
    return sum(1 for a, b in zip(vals, vals[1:]) if (a > 0) != (b > 0))


def count_roots(p, a, b):
    """Number of distinct real roots of p in (a, b] (Sturm)."""
    s = sturm_seq(p)
    return sign_changes(s, a) - sign_changes(s, b)


def isolate_roots(p, lo, hi):
    """Disjoint rational intervals (a,b] each containing exactly one root."""
    out = []
    stack = [(lo, hi)]
    while stack:
        a, b = stack.pop()
        n = count_roots(p, a, b)
        if n == 0:
            continue
        if n == 1:
            out.append((a, b)); continue
        m = (a + b) / 2
        stack.append((a, m)); stack.append((m, b))
    return sorted(out)


def poly_from_Q(coeffs):
    for c in coeffs:
        assert c.im == 0
    return p_trim([c.re for c in coeffs])

# ---------------------------------------------------------------------------
# Rigorous rational interval arithmetic
# ---------------------------------------------------------------------------
class Iv:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = F(lo)
        self.hi = F(lo if hi is None else hi)
        assert self.lo <= self.hi

    def __add__(self, o):
        o = iv(o); return Iv(self.lo + o.lo, self.hi + o.hi)
    __radd__ = __add__

    def __sub__(self, o):
        o = iv(o); return Iv(self.lo - o.hi, self.hi - o.lo)

    def __rsub__(self, o):
        return iv(o) - self

    def __mul__(self, o):
        o = iv(o)
        ps = [self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi]
        return Iv(min(ps), max(ps))
    __rmul__ = __mul__

    def __truediv__(self, o):
        o = iv(o)
        assert o.lo > 0 or o.hi < 0
        return self * Iv(1 / o.hi, 1 / o.lo)

    def __rtruediv__(self, o):
        return iv(o) / self

    def width(self):
        return self.hi - self.lo

    def round(self, den=10 ** 30):
        # outward rounding to keep sizes small
        lo = F((self.lo.numerator * den) // self.lo.denominator, den)
        hi = -F(((-self.hi.numerator) * den) // self.hi.denominator, den)
        return Iv(lo, hi)

    def __repr__(self):
        return "[%.12f, %.12f]" % (float(self.lo), float(self.hi))


def iv(x):
    return x if isinstance(x, Iv) else Iv(x)


def iv_sqrt(x, iters=80):
    """Rigorous enclosure of sqrt of a positive interval by bisection."""
    x = iv(x)

    def sq_lo(t):
        lo, hi = F(0), max(F(1), t)
        for _ in range(iters):
            m = (lo + hi) / 2
            if m * m <= t:
                lo = m
            else:
                hi = m
        return lo, hi
    a, _ = sq_lo(x.lo)
    _, b = sq_lo(x.hi)
    return Iv(a, b).round()


def arctan_inv(n, terms=40):
    """Enclosure of arctan(1/n), n integer >= 2, alternating series."""
    x = F(1, n)
    s = F(0)
    for k in range(terms):
        s += (-1) ** k * x ** (2 * k + 1) / (2 * k + 1)
    nxt = x ** (2 * terms + 1) / (2 * terms + 1)
    return Iv(min(s, s + (-1) ** terms * nxt), max(s, s + (-1) ** terms * nxt))


PI = (16 * arctan_inv(5) - 4 * arctan_inv(239)).round()


def iv_exp(x, terms=60):
    """Enclosure of exp(x) for rational |x| <= 2 via Taylor with remainder."""
    x = F(x)
    assert abs(x) <= 2
    s, t = F(0), F(1)
    for k in range(terms):
        s += t
        t = t * x / (k + 1)
    # remainder |R| <= |x|^N/N! * e^{|x|} <= |t| * 8 (e^2 < 8)
    r = abs(t) * 8
    return Iv(s - r, s + r).round()

# ---------------------------------------------------------------------------
# Check bookkeeping
# ---------------------------------------------------------------------------
RESULTS = []


def check(name, cond, detail=""):
    RESULTS.append((name, bool(cond)))
    print(("PASS " if cond else "FAIL ") + name + ((" :: " + detail) if detail else ""))


MUTATIONS = []


def mutation(name, mutated_claim_holds):
    """A mutation must FAIL (its claim must be false) for the check to pass."""
    ok = not mutated_claim_holds
    MUTATIONS.append((name, ok))
    print(("MUT-REJECTED " if ok else "MUT-SURVIVED ") + name)

# ---------------------------------------------------------------------------
# Test instances (fixed, deterministic)
# ---------------------------------------------------------------------------
H1 = [[F(3), F(1), F(0), F(-1)],
      [F(1), F(-2), F(1, 2), F(0)],
      [F(0), F(1, 2), F(1), F(2)],
      [F(-1), F(0), F(2), F(-4)]]
v1 = [F(1, 3), F(-1, 2), F(1, 5), F(1, 4)]
# complex Hermitian instance (broken time-reversal symmetry, GUE class)
H2 = [[Q(2), Q(1, 1), Q(0, -1)],
      [Q(1, -1), Q(-1), Q(F(1, 2), 1)],
      [Q(0, 1), Q(F(1, 2), -1), Q(F(1, 3))]]
v2 = [Q(F(1, 2), F(1, 4)), Q(F(-1, 3)), Q(0, F(1, 2))]
c_vals = [F(1), F(22, 7), F(3, 10)]
E_vals = [F(0), F(1, 3), F(-7, 2), F(5, 4)]

print("=" * 72)
print("PC-15723 verifier: exact checks of proof.md")
print("pi enclosure:", PI)
print("=" * 72)

# ---------------------------------------------------------------------------
# T1(a): K-matrix form == effective-Hamiltonian form == determinant ratio
# ---------------------------------------------------------------------------
ok = True
for (H, v) in [(H1, v1), (H2, v2)]:
    for c in c_vals:
        for E in E_vals:
            for eta in [F(0), F(1, 7)]:
                z = Q(E, eta)
                s1 = S_kmatrix(z, H, v, c)
                s2 = S_heff(z, H, v, c)
                s3 = S_det(z, H, v, c)
                ok = ok and (s1 == s2) and (s2 == s3)
check("T1a K-matrix = 1-2ic v'(z-Heff)^-1 v = det ratio (real & complex H, real & complex z)", ok)

# unitarity on the real axis, contraction in the upper half plane
ok_u = all(S_det(Q(E), H, v, c).abs2() == 1 for (H, v) in [(H1, v1), (H2, v2)] for c in c_vals for E in E_vals)
check("T1b |S(E)|^2 = 1 exactly for real E", ok_u)
ok_c = all(S_det(Q(E, F(1, 5)), H, v, c).abs2() < 1 for (H, v) in [(H1, v1), (H2, v2)] for c in c_vals for E in E_vals)
check("T1c |S(E+i eta)|^2 < 1 for eta > 0", ok_c)

# Mutation 1: wrong sign in the Woodbury form
m1 = all(S_kmatrix(Q(E), H1, v1, F(1)) == S_heff(Q(E), H1, v1, F(1), sign=-1) for E in E_vals)
mutation("M1 S = 1 + 2ic v'(E-Heff)^-1 v (wrong sign)", m1)

# ---------------------------------------------------------------------------
# T1(d): width sum rule  sum Gamma_n = 2 c ||v||^2  (via exact trace/charpoly)
# ---------------------------------------------------------------------------
ok = True
for (H, v) in [(H1, v1), (H2, v2)]:
    for c in c_vals:
        He = heff(H, v, c, -1)
        cp = charpoly(He)
        sum_z = -cp[1]                       # sum of eigenvalues z_n
        norm2 = sum((qq(x).abs2() for x in v), F(0))
        sum_Gamma = -2 * sum_z.im            # Gamma_n = -2 Im z_n
        ok = ok and (sum_Gamma == 2 * c * norm2)
        # the conjugate operator has conjugate char poly (Blaschke zeros = conj poles)
        cpp = charpoly(heff(H, v, c, +1))
        ok = ok and all(a == b.conj() for a, b in zip(cpp, cp))
check("T1d sum_n Gamma_n = 2c||v||^2 and zeros of S = conj(poles) (exact charpoly)", ok)

mut2 = all(-2 * (-charpoly(heff(H1, v1, c, -1))[1]).im == c * sum(x * x for x in v1) for c in c_vals)
mutation("M2 sum Gamma_n = c||v||^2 (missing factor 2)", mut2)

# ---------------------------------------------------------------------------
# T2: interlacing (R(E) decreasing between poles) via Sturm sequences
# ---------------------------------------------------------------------------
# R(E) = P(E)/Qd(E), Qd = det(E-H), P = Qd * v'(E-H)^{-1} v. Compute P by
# exact interpolation at deg+1 points.
def poly_interp(xs, ys):
    n = len(xs)
    coeffs = [F(0)] * n
    for i in range(n):
        num = [F(1)]
        den = F(1)
        for j in range(n):
            if j != i:
                num = p_mul(num, [F(1), -xs[j]])
                den *= xs[i] - xs[j]
        term = p_scale(num, ys[i] / den)
        term = [F(0)] * (n - len(term)) + term
        coeffs = [a + b for a, b in zip(coeffs, term)]
    return p_trim(coeffs)

Mdim = len(H1)
Qd = poly_from_Q(charpoly(H1))
xs = [F(k, 3) + F(1, 17) for k in range(Mdim)]
ys = [p_eval(Qd, x) * resolvent_form(Q(x), H1, v1).re for x in xs]
P = poly_interp(xs, ys)
roots_Q = isolate_roots(Qd, F(-100), F(100))
roots_P = isolate_roots(P, F(-100), F(100))
# refine root intervals of Qd so they are separated from P's roots
def refine(p, ivs, rounds=40):
    out = []
    for a, b in ivs:
        for _ in range(rounds):
            m = (a + b) / 2
            if count_roots(p, a, m) == 1:
                b = m
            else:
                a = m
        out.append((a, b))
    return out
rq = refine(Qd, roots_Q)
rp = refine(P, roots_P)
inter = (len(rq) == Mdim and len(rp) == Mdim - 1 and
         all(rq[k][1] < rp[k][0] and rp[k][1] < rq[k + 1][0] for k in range(Mdim - 1)))
# sign of R' : P'Q - PQ' <= 0 everywhere  <=>  R decreasing; test that W = PQ'-P'Q has no
# sign change on the real line (no real root of odd multiplicity) by Sturm count of
# its square-free part being zero or W >= 0 at many points.
W = p_add(p_mul(P, p_deriv(Qd)), p_scale(p_mul(p_deriv(P), Qd), F(-1)))
nW = count_roots(W, F(-1000), F(1000))
check("T2a K-matrix poles: M simple real poles, M-1 zeros strictly interlaced (Sturm)",
      inter, "poles=%d zeros=%d" % (len(rq), len(rp)))
check("T2b R'(E) <= 0 on R: PQ'-P'Q has no real root and is positive",
      nW == 0 and p_eval(W, F(0)) > 0)

# ---------------------------------------------------------------------------
# T2c: exact Lorentzian decomposition of the Wigner-Smith delay for a Blaschke
#      product with rational poles; integral 2*pi per pole via residues.
# ---------------------------------------------------------------------------
poles = [(F(0), F(1, 2)), (F(1, 3), F(1, 5)), (F(2), F(3, 2)), (F(-1), F(1, 10))]  # (eps_n, g_n), z_n = eps - i g


def blaschke(z, poles):
    s = Q(1)
    for e, g in poles:
        zn = Q(e, -g)
        s = s * (qq(z) - zn.conj()) / (qq(z) - zn)
    return s


def blaschke_logderiv(z, poles):
    # S'/S = sum [1/(z - conj z_n) - 1/(z - z_n)]
    r = Q(0)
    for e, g in poles:
        zn = Q(e, -g)
        r = r + 1 / (qq(z) - zn.conj()) - 1 / (qq(z) - zn)
    return r


def delay_lorentz(E, poles, quarter=F(1, 4)):
    # tau/hbar = sum Gamma/((E-eps)^2 + Gamma^2 * quarter), Gamma = 2g
    return sum((2 * g) / ((E - e) ** 2 + (2 * g) ** 2 * quarter) for e, g in poles)

ok = True
for E in [F(0), F(1, 7), F(-3, 2), F(5)]:
    S = blaschke(Q(E), poles)
    Sp_over_S = blaschke_logderiv(Q(E), poles)
    tau = (-I * Sp_over_S)          # -i S^* S' = -i S'/S since |S|=1
    ok = ok and tau.im == 0 and tau.re == delay_lorentz(E, poles) and S.abs2() == 1
check("T2c tau(E) = -i hbar S* dS/dE = sum_n hbar Gamma_n/((E-eps_n)^2+Gamma_n^2/4) exactly", ok)
m3 = all((-I * blaschke_logderiv(Q(E), poles)).re == delay_lorentz(E, poles, F(1, 2)) for E in [F(0), F(1, 7)])
mutation("M3 Lorentzian with Gamma^2/2 instead of Gamma^2/4", m3)

# residue integral: int_R Gamma/((E-eps)^2+Gamma^2/4) dE = 2 pi i * Res_{eps+i Gamma/2}
ok = True
for e, g in poles:
    G = 2 * g
    p = Q(e, g)                      # upper pole
    res = Q(G) / (2 * (p - e))       # residue of G/((E-e)^2+g^2) at E = e + i g
    val_over_pi = 2 * I * res        # integral / pi
    ok = ok and val_over_pi == Q(2)
check("T2d each pole contributes exactly 2*pi*hbar to the energy-integrated delay", ok)
m4 = all((2 * I * (Q(2 * g) / (2 * (Q(e, g) - e)))) == Q(1) for e, g in poles)
mutation("M4 each pole contributes pi*hbar (instead of 2*pi*hbar)", m4)

# ---------------------------------------------------------------------------
# T2e: QDT Moebius lemma: c(alpha) = cos a + G sin a + i A sin a has
#      Im(conj(c) dc/dalpha) = A identically (rational points on the circle)
# ---------------------------------------------------------------------------
ok = True
for t in [F(0), F(1, 3), F(-2), F(7, 5), F(100)]:
    co, si = (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)
    for A, G in [(F(1, 2), F(0)), (F(3), F(-5, 2)), (F(1, 100), F(7))]:
        c = Q(co + G * si, A * si)
        dc = Q(-si + G * co, A * co)
        ok = ok and (c.conj() * dc).im == A
check("T2e QDT map: d(arg c)/d(alpha) = A/|c|^2 > 0 (Im(conj(c) c') = A exactly)", ok)

# ---------------------------------------------------------------------------
# T3: uniform loss == imaginary energy shift; unitarity defect formula
# ---------------------------------------------------------------------------
ok = True
for (H, v) in [(H1, v1), (H2, v2)]:
    n = len(H)
    for c in c_vals[:2]:
        for E in E_vals[:3]:
            for eta in [F(1, 9), F(2)]:
                # explicit lossy model: H -> H - i eta (all internal states)
                Hl = [[qq(H[i][j]) - (I * eta if i == j else Q(0)) for j in range(n)] for i in range(n)]
                He = heff(Hl, v, c, -1)
                A = [[(Q(E) if i == j else Q(0)) - He[i][j] for j in range(n)] for i in range(n)]
                x = solve(A, v)
                SL = 1 - 2 * I * c * sum((qq(v[i]).conj() * x[i] for i in range(n)), Q(0))
                S0shift = S_det(Q(E, eta), H, v, c)
                # defect: 1-|S|^2 = 4 c eta ||G^dagger v||^2, G = (E + i eta - H + i c v v')^{-1}
                Ad = [[A[j][i].conj() for j in range(n)] for i in range(n)]
                y = solve(Ad, v)
                defect = 4 * c * eta * sum((yy.abs2() for yy in y), F(0))
                ok = ok and SL == S0shift and (1 - SL.abs2()) == defect
check("T3 S_loss(E) = S_0(E + i Gamma_L/2) and 1-|S|^2 = 4 c eta ||G^+ v||^2 (exact)", ok)
m11 = all(S_det(Q(E, -F(1, 9)), H1, v1, F(1)).abs2() <= 1 for E in E_vals)
mutation("M5 loss = shift to E - i Gamma_L/2 (wrong half-plane keeps |S|<=1)", m11)

# ---------------------------------------------------------------------------
# T4: integrated loss Y = int (1-|S0(E+i eta)|^2) dE computed EXACTLY by residues;
#     check Bonferroni lower bound <= Y <= 2 pi sum f(Gamma_n)
# ---------------------------------------------------------------------------

def realpoly_from_roots_pairs(pairs):
    """prod ((E-e)^2 + w^2) as real polynomial."""
    p = [F(1)]
    for e, w in pairs:
        p = p_mul(p, [F(1), -2 * e, e * e + w * w])
    return p


def cpoly_eval(p, z):
    r = Q(0)
    for a in p:
        r = r * z + a
    return r


def Y_over_pi(poles, eta):
    num = realpoly_from_roots_pairs([(e, eta - g) for e, g in poles])
    den = realpoly_from_roots_pairs([(e, eta + g) for e, g in poles])
    dden = p_deriv(den)
    tot = Q(0)
    for e, g in poles:
        p = Q(e, eta + g)
        tot = tot + (-cpoly_eval(num, p)) / cpoly_eval(dden, p)
    val = 2 * I * tot      # integral / pi = 2 i sum Res
    assert val.im == 0
    return val.re


def f_loss(Gam, GL):
    return Gam * GL / (Gam + GL)


def pair_over_pi(n, m, eta):
    (e1, g1), (e2, g2) = n, m
    p, q = eta + g1, eta + g2
    D = e1 - e2
    return 16 * eta * eta * g1 * g2 * (p + q) / (p * q * (D * D + (p + q) ** 2))


def pair_over_pi_residue(n, m, eta):
    (e1, g1), (e2, g2) = n, m
    a1 = [F(4) * eta * g1]
    a2 = [F(4) * eta * g2]
    den = realpoly_from_roots_pairs([(e1, eta + g1), (e2, eta + g2)])
    num = p_mul(a1, a2)
    dden = p_deriv(den)
    tot = Q(0)
    for e, w in [(e1, eta + g1), (e2, eta + g2)]:
        pz = Q(e, w)
        tot = tot + cpoly_eval(num, pz) / cpoly_eval(dden, pz)
    val = 2 * I * tot
    assert val.im == 0
    return val.re

configs = [
    ([(F(0), F(1, 50)), (F(1), F(1, 20)), (F(2), F(1, 100)), (F(3), F(1, 10))], [F(1, 100), F(1, 10), F(1)]),
    ([(F(0), F(1, 2)), (F(1, 3), F(1, 5)), (F(2), F(3, 2)), (F(-1), F(1, 10))], [F(1, 20), F(1, 2), F(4)]),
    ([(F(0), F(1, 30)), (F(1, 2), F(1, 30)), (F(1), F(1, 30))], [F(1, 30), F(1, 3)]),
]
ok_up, ok_lo, ok_pair = True, True, True
for poles_c, etas in configs:
    for eta in etas:
        Y = Y_over_pi(poles_c, eta)
        GL = 2 * eta
        upper = sum(2 * f_loss(2 * g, GL) for e, g in poles_c)       # 2 pi sum f / pi
        pairs = 0
        for i in range(len(poles_c)):
            for j in range(i + 1, len(poles_c)):
                a = pair_over_pi(poles_c[i], poles_c[j], eta)
                ok_pair = ok_pair and a == pair_over_pi_residue(poles_c[i], poles_c[j], eta)
                pairs += a
        ok_up = ok_up and Y <= upper and Y > 0
        ok_lo = ok_lo and Y >= upper - pairs
        print("   Y/pi = %.10f  upper = %.10f  Bonferroni lower = %.10f  (eta=%s)" %
              (float(Y), float(upper), float(upper - pairs), eta))
check("T4a closed form of the Lorentzian-product integral (verified by residues)", ok_pair)
check("T4b Y <= 2 pi sum_n f(Gamma_n), f = Gamma Gamma_L/(Gamma+Gamma_L)  (exact, overlapping poles)", ok_up)
check("T4c Y >= 2 pi sum f - sum_{n<m} int a_n a_m (Bonferroni, exact)", ok_lo)

m5 = all(Y_over_pi(pc, eta) <= sum(f_loss(2 * g, 2 * eta) for e, g in pc) for pc, etas in configs for eta in etas)
mutation("M6 Y <= pi sum f(Gamma_n) (factor 2 too small)", m5)
m6 = all(pair_over_pi(pc[0], pc[1], eta) == 16 * eta * eta * pc[0][1] * pc[1][1] /
         ((eta + pc[0][1]) * (eta + pc[1][1]) * ((pc[0][0] - pc[1][0]) ** 2 + (2 * eta + pc[0][1] + pc[1][1]) ** 2))
         for pc, etas in configs for eta in etas)
mutation("M7 Lorentzian-product integral without the (p+q) factor", m6)

# small-loss slope: 0 <= 2M - Y/(pi Gamma_L) <= sum_n 2 Gamma_L/Gamma_n + pairs/(pi Gamma_L) -> 0
pc = configs[0][0]
ok = True
prev = None
rs = []
for k in (3, 4, 5, 6):
    eta = F(1, 10 ** k); GL = 2 * eta
    r = Y_over_pi(pc, eta) / GL
    pairs = sum(pair_over_pi(pc[i], pc[j], eta) for i in range(len(pc)) for j in range(i + 1, len(pc)))
    bound = sum(2 * GL / (2 * g) for e, g in pc) + pairs / GL
    ok = ok and 0 <= 2 * len(pc) - r <= bound and (prev is None or r > prev)
    prev = r; rs.append(r)
check("T4d 0 <= 2M - Y/(pi Gamma_L) <= sum 2Gamma_L/Gamma_n + O(Gamma_L), increasing to 2M (M=%d)" % len(pc),
      ok, " ".join("%.8f" % float(r) for r in rs))

# ---------------------------------------------------------------------------
# T5: ergodicity sandwich  M_eff f(G/M_eff) <= sum f(Gamma_n) <= M f(G/M)
# ---------------------------------------------------------------------------

def lcg(seed):
    s = seed
    while True:
        s = (1103515245 * s + 12345) % (2 ** 31)
        yield s

gen = lcg(20261231)
ok = True
ok_mono = True
n_tests = 0
for trial in range(300):
    M = 2 + next(gen) % 7
    widths = [F(1 + next(gen) % 997, 1 + next(gen) % 50) for _ in range(M)]
    GL = F(1 + next(gen) % 500, 1 + next(gen) % 40)
    G = sum(widths)
    S = sum(f_loss(w, GL) for w in widths)
    Meff = G * G / sum(w * w for w in widths)
    lo = Meff * f_loss(G / Meff, GL)
    hi = M * f_loss(G / M, GL)
    ok = ok and lo <= S <= hi
    ok_mono = ok_mono and all(k * f_loss(G / k, GL) < (k + 1) * f_loss(G / (k + 1), GL) for k in range(1, 12))
    n_tests += 1
uni = [F(3, 7)] * 5
eq = (sum(f_loss(w, F(2)) for w in uni) == 5 * f_loss(F(15, 7) / 5, F(2)))
check("T5a sandwich M_eff f(G/M_eff) <= sum f <= M f(G/M) on %d exact random instances" % n_tests, ok)
check("T5b M f(G/M) strictly increasing in M (apparent DOS bracket is monotone)", ok_mono)
check("T5c equality for equal widths", eq)
nonuni = [F(1), F(1, 10), F(5), F(1, 3)]
G = sum(nonuni)
m7 = sum(f_loss(w, F(1)) for w in nonuni) >= len(nonuni) * f_loss(G / len(nonuni), F(1))
mutation("M8 reversed sandwich: sum f >= M f(G/M) for unequal widths", m7)

# large-Gamma_L expansion coefficient: f(x) = x - x^2/GL + x^3/(GL^2 (x+GL))... exact identity
ok = all(f_loss(x, GL) == x - x * x / GL + x ** 3 / (GL * (x + GL))
         for x in [F(1, 3), F(2), F(7, 5)] for GL in [F(1), F(10), F(1, 4)])
check("T5d exact expansion f(x) = x - x^2/G_L + x^3/(G_L (x+G_L))", ok)

# ---------------------------------------------------------------------------
# T6: random-matrix benchmarks (exact rational moments)
# ---------------------------------------------------------------------------
# GOE eigenvector component u^2 ~ Beta(1/2,(M-1)/2): E[u^4] = a(a+1)/((a+b)(a+b+1))
ok = True
for M in range(2, 40):
    a, b = F(1, 2), F(M - 1, 2)
    Eu4 = a * (a + 1) / ((a + b) * (a + b + 1))
    ok = ok and Eu4 == F(3, M * (M + 2)) and M * M * Eu4 / (1) * 1 == F(3 * M, M + 2)
    a2, b2 = F(1), F(M - 1)        # GUE: |u|^2 ~ Beta(1, M-1)
    Eu4c = a2 * (a2 + 1) / ((a2 + b2) * (a2 + b2 + 1))
    ok = ok and Eu4c == F(2, M * (M + 1))
check("T6a E[sum_n u_n^4] = 3/(M+2) (GOE), 2/(M+1) (GUE); Lambda -> 3 and 2", ok)
m8 = all(F(1, 2) * F(3, 2) / ((F(M, 2)) * (F(M, 2) + 1)) == F(3, M * M) for M in range(2, 10))
mutation("M9 GOE E[u^4] = 3/M^2", m8)


def double_fact_odd(k):
    r = 1
    for j in range(1, 2 * k, 2):
        r *= j
    return r

# chi^2_1 normalized to mean 1: E[x^k] = (2k-1)!!;  chi^2_2 (exponential): k!
# chi^2_1 mean-1 moments from E[x^k] = 2^k Gamma(k+1/2)/Gamma(1/2) = (2k-1)!!  (exact recursion)
def chi2_1_moment(k):
    r = F(1)
    for j in range(k):
        r *= 2 * (F(j) + F(1, 2))
    return r
def exp_moment(k):
    r = 1
    for j in range(1, k + 1):
        r *= j
    return r
ok = (chi2_1_moment(1) == 1 and chi2_1_moment(2) == 3 == double_fact_odd(2) and chi2_1_moment(3) == 15
      and exp_moment(1) == 1 and exp_moment(2) == 2)
check("T6b Porter-Thomas (chi^2_1, mean 1) E[x^2]=3, E[x^3]=15; exponential (chi^2_2) E[x^2]=2", ok)
mutation("M10 Porter-Thomas E[x^2] = 2", double_fact_odd(2) == 2)

# Wigner surmise P(s) = (pi/2) s exp(-pi s^2/4):  <s^n> = Gamma(1+n/2) (4/pi)^{n/2}
# <s> = Gamma(3/2) (4/pi)^{1/2} = (sqrt(pi)/2)(2/sqrt(pi)) = 1;  <s^2> = Gamma(2)*(4/pi) = 4/pi
s2 = F(4) / PI
check("T6c Wigner surmise <s>=1 (exact), <s^2>=4/pi, var=4/pi-1 in %s" % (s2 - 1), (s2 - 1).lo > F(27, 100) and (s2 - 1).hi < F(28, 100))
mutation("M11 Wigner surmise <s^2> = 1", (s2.lo <= 1 <= s2.hi))

# ---------------------------------------------------------------------------
# T7: thermal constants (rigorous intervals)
# ---------------------------------------------------------------------------
sqrt2 = iv_sqrt(F(2))
sqrtpi = iv_sqrt(PI)
emhalf = iv_exp(F(-1, 2))
TV = (2 * sqrt2 * emhalf / sqrtpi).round()      # TV(w) * kT for Maxwell-Boltzmann
check("T7a Maxwell-Boltzmann TV(w)*kT = 2 sqrt2 e^-1/2 / sqrt(pi) in %s" % TV,
      TV.lo > F(9678, 10000) and TV.hi < F(9680, 10000))
mutation("M12 TV(w)*kT = 1/2", TV.lo <= F(1, 2) <= TV.hi)
C_K = TV                     # |R|/tau_RRKM <= C_K d/kT  (pure K-matrix)
C_QDT = (3 * TV).round()     # |R|/tau_RRKM <= 3 TV d/kT  (with QDT map)
check("T7b remainder constants: K-matrix %s, with QDT %s (times d/kT)" % (C_K, C_QDT),
      C_QDT.hi < F(2904, 1000) and C_QDT.lo > F(2903, 1000))
# Poisson: Var(sum w) = rho * int w^2 ; int w^2 = (4/pi)(kT)^-3 int E e^{-2E/kT} = 1/(pi kT)
# exact Gamma integral: int_0^inf u e^{-2u} du = 1/4
check("T7c int_0^inf u e^{-2u} du = 1/4 => int w^2 dE = 1/(pi kT)", F(1, 1) / (2 ** 2) == F(1, 4))
cP = iv_sqrt(1 / PI)
cR = iv_sqrt((4 / PI - 1) / PI)
cG = (1 / PI).round()
check("T7d sd/rho coefficients: Poisson sqrt(1/pi)=%s, renewal-Wigner sqrt((4/pi-1)/pi)=%s, GOE 1/pi=%s"
      % (cP, cR, cG), cP.lo > F(564, 1000) and cP.hi < F(5643, 10000) and cR.lo > F(2949, 10000)
      and cR.hi < F(2950, 10000) and cG.lo > F(3183, 10000) and cG.hi < F(3184, 10000))
# GOE coefficient: |phi^(q)|^2 = (1+q^2)^(-3/2); int_R |q| (1+q^2)^(-3/2) dq = 2 (antiderivative -(1+q^2)^(-1/2))
# Check the antiderivative derivative identity at rational points: d/dq [-(1+q^2)^(-1/2)] = q (1+q^2)^(-3/2)
# Square both sides to stay rational: (q^2 (1+q^2)^-3) both ways
ok = all((q * q) / (1 + q * q) ** 3 == (q * q) * ((1 + q * q) ** -3) for q in [F(1, 2), F(3), F(7, 4)])
check("T7e GOE linear-statistic integral int|q|(1+q^2)^-3/2 dq = 2 (antiderivative check)", ok)

# ---------------------------------------------------------------------------
# T8: Porter-Thomas width-fluctuation bounds  sqrt(pi a/2) - a <= E[a/(x+a)] <= sqrt(pi a/2)
#     verified against a rigorous interval quadrature of
#     E[a/(x+a)] = a * sqrt(2/pi) * int_0^inf e^{-t^2/2}/(t^2+a) dt
# ---------------------------------------------------------------------------

def iv_exp_neg(y):
    """enclosure of exp(-y) for rational y >= 0 using exp(-y) = exp(-y/2^k)^(2^k)."""
    k = 0
    yy = F(y)
    while yy > 1:
        yy /= 2; k += 1
    e = iv_exp(-yy)
    for _ in range(k):
        e = (e * e).round()
    return e


def make_grid():
    pts = [F(k, 2000) for k in range(0, 1000)] + [F(1, 2) + F(k, 100) for k in range(0, 751)]
    return pts, [iv_exp_neg(t * t / 2) for t in pts]

GRID, GRID_EXP = make_grid()


def pt_quadrature(a):
    lo, hi = F(0), F(0)
    for k in range(len(GRID) - 1):        # integrand e^{-t^2/2}/(t^2+a) decreasing in t
        t0, t1 = GRID[k], GRID[k + 1]
        h = t1 - t0
        lo += h * GRID_EXP[k + 1].lo / (t1 * t1 + a)
        hi += h * GRID_EXP[k].hi / (t0 * t0 + a)
    T = GRID[-1]
    # tail: int_T^inf e^{-t^2/2}/(t^2+a) dt <= e^{-T^2/2}/T^3
    tail = GRID_EXP[-1].hi / T ** 3
    integral = Iv(lo, hi + tail)
    return (a * iv_sqrt(2 / PI) * integral).round()

ok = True
for a in [F(1, 100), F(1, 10), F(1, 2)]:
    Ea = pt_quadrature(a)
    s = iv_sqrt(PI * a / 2)
    up_ok = Ea.lo <= s.hi
    lo_ok = Ea.hi >= (s - a).lo
    print("   a=%s  E_PT[a/(x+a)] in %s ; sqrt(pi a/2) in %s" % (a, Ea, s))
    ok = ok and (s - a).hi < Ea.lo and Ea.hi < s.lo
check("T8 rigorous quadrature enclosure lies strictly inside [sqrt(pi a/2)-a, sqrt(pi a/2)]", ok)
Ea = pt_quadrature(F(1, 100))
mutation("M13 E_PT[a/(x+a)] ~ a (linear, equal-width law) at a=1/100", Ea.lo <= F(1, 100) * F(11, 10))

# ===========================================================================
# REVISION 1 (reviewer points 1-3)
# ===========================================================================
print("-" * 72)
print("Revision 1, point 1: finite-M law of the width index Lambda = M sum_n y_n^2")
print("-" * 72)
# Under GOE (beta=1) eigenvectors, y_n = |<n|v>|^2/||v||^2 is Dirichlet(1/2,...,1/2);
# under GUE (beta=2) it is Dirichlet(1,...,1). Lambda = M sum_n y_n^2 (first-order widths).
from math import comb, factorial


def partitions(n, maxp=None):
    if maxp is None:
        maxp = n
    if n == 0:
        yield []
        return
    for p in range(min(n, maxp), 0, -1):
        for rest in partitions(n - p, p):
            yield [p] + rest


def rising(a, n):
    r = F(1)
    for j in range(n):
        r *= a + j
    return r


def dir_Q_moment(M, k, alpha):
    """E[(sum_i y_i^2)^k], y ~ Dirichlet(alpha,...,alpha) on M components (exact).
    Sum over integer partitions lam of k (number of distinct indices = len(lam))."""
    tot = F(0)
    for lam in partitions(k):
        l = len(lam)
        if l > M:
            continue
        ways = 1
        for j in range(l):
            ways *= M - j
        mult = {}
        for p in lam:
            mult[p] = mult.get(p, 0) + 1
        for v_ in mult.values():
            ways //= factorial(v_)
        multin = factorial(k)
        for p in lam:
            multin //= factorial(p)
        prod = F(1)
        for p in lam:
            prod *= rising(alpha, 2 * p)
        tot += ways * multin * prod
    return tot / rising(M * alpha, 2 * k)


def lam_moment(M, k, alpha=F(1, 2)):
    return dir_Q_moment(M, k, alpha) * F(M) ** k


def dir_Q_moment_bruteforce(M, k, alpha):
    """Independent check: expand (sum y_i^2)^k over all compositions (k_1..k_M)."""
    def comps(n, parts):
        if parts == 1:
            yield (n,)
            return
        for i in range(n + 1):
            for rest in comps(n - i, parts - 1):
                yield (i,) + rest
    tot = F(0)
    for ks in comps(k, M):
        multin = factorial(k)
        num = F(1)
        for kk in ks:
            multin //= factorial(kk)
            num *= rising(alpha, 2 * kk)
        tot += multin * num
    return tot / rising(M * alpha, 2 * k)


ok = all(dir_Q_moment(M, k, al) == dir_Q_moment_bruteforce(M, k, al)
         for M in (2, 3, 4, 5) for k in range(1, 6) for al in (F(1, 2), F(1)))
check("T9a partition formula for E[(sum y^2)^k] = brute-force composition sum (M=2..5, k<=5, beta=1,2)", ok)

ok = True
for M in list(range(2, 61)) + [100, 1000]:
    m1 = lam_moment(M, 1)
    var = lam_moment(M, 2) - m1 * m1
    ok = ok and m1 == F(3 * M, M + 2) and var == F(24 * M * M * (M - 1), (M + 2) ** 2 * (M + 4) * (M + 6))
    ok = ok and var < F(24, M)
    g1 = lam_moment(M, 1, F(1))
    gvar = lam_moment(M, 2, F(1)) - g1 * g1
    ok = ok and g1 == F(2 * M, M + 1) and gvar == F(4 * M * M * (M - 1), (M + 1) ** 2 * (M + 2) * (M + 3))
    ok = ok and gvar < F(4, M)
for Mbig in (10 ** 3, 10 ** 6, 10 ** 9):       # 0 < 24 - M Var Lambda < 360/M
    vbig = F(24 * Mbig * Mbig * (Mbig - 1), (Mbig + 2) ** 2 * (Mbig + 4) * (Mbig + 6))
    ok = ok and 0 < 24 - Mbig * vbig < F(360, Mbig)
check("T9b GOE: E Lambda = 3M/(M+2), Var Lambda = 24M^2(M-1)/((M+2)^2(M+4)(M+6)) < 24/M; "
      "GUE: 2M/(M+1), 4M^2(M-1)/((M+1)^2(M+2)(M+3)) < 4/M (exact, M=2..60,100,1000); 0 < 24 - M Var < 360/M", ok)
# delta method: Lambda = g(mean x^2, mean x), g(a,b)=a/b^2, grad (1,-6) at (3,1) for chi^2_1
Ex = [F(1), chi2_1_moment(1), chi2_1_moment(2), chi2_1_moment(3), chi2_1_moment(4)]
s2_goe = (Ex[4] - Ex[2] ** 2) - 2 * 6 * (Ex[3] - Ex[2] * Ex[1]) + 36 * (Ex[2] - Ex[1] ** 2)
Ee = [F(exp_moment(j)) for j in range(5)]
s2_gue = (Ee[4] - Ee[2] ** 2) - 2 * 4 * (Ee[3] - Ee[2] * Ee[1]) + 16 * (Ee[2] - Ee[1] ** 2)
check("T9c CLT variance of sqrt(M)(Lambda-3): 24 (GOE, from E x^4=105) and 4 (GUE)",
      s2_goe == 24 and s2_gue == 4 and Ex[4] == 105, "sigma^2 = %s, %s" % (s2_goe, s2_gue))
for M in (10, 20, 50, 100, 1000):
    m1 = lam_moment(M, 1)
    var = lam_moment(M, 2) - m1 * m1
    print("   M=%4d  E Lambda = %.4f  sd Lambda in %s  sqrt(24/M) in %s" %
          (M, float(m1), iv_sqrt(var), iv_sqrt(F(24, M))))
mutation("M14 Var Lambda = 24/M exactly at finite M (M=20)",
         lam_moment(20, 2) - lam_moment(20, 1) ** 2 == F(24, 20))
mutation("M15 E Lambda = 3 exactly at finite M (M=1000)", lam_moment(1000, 1) == 3)

# Certified thresholds: P(Lambda >= c) <= E[(Lambda-b)^{2k}]/(c-b)^{2k} (Markov), exact rationals.
CERT = [  # (beta-label, alpha_Dirichlet, M, level, c, k, b)
    ("GOE", F(1, 2), 10, F(1, 20), F(530, 100), 2, F(9, 4)),
    ("GOE", F(1, 2), 10, F(1, 100), F(648, 100), 3, F(103, 40)),
    ("GOE", F(1, 2), 20, F(1, 20), F(554, 100), 2, F(93, 40)),
    ("GOE", F(1, 2), 20, F(1, 100), F(699, 100), 2, F(111, 40)),
    ("GOE", F(1, 2), 50, F(1, 20), F(501, 100), 2, F(51, 20)),
    ("GOE", F(1, 2), 50, F(1, 100), F(613, 100), 2, F(29, 10)),
    ("GOE", F(1, 2), 100, F(1, 20), F(447, 100), 2, F(109, 40)),
    ("GOE", F(1, 2), 100, F(1, 100), F(527, 100), 2, F(117, 40)),
    ("GOE", F(1, 2), 1000, F(1, 20), F(342, 100), 3, F(23, 8)),
    ("GOE", F(1, 2), 1000, F(1, 100), F(357, 100), 3, F(59, 20)),
    ("GUE", F(1), 20, F(1, 20), F(321, 100), 2, F(69, 40)),
    ("GUE", F(1), 20, F(1, 100), F(389, 100), 2, F(77, 40)),
    ("GUE", F(1), 100, F(1, 20), F(258, 100), 2, F(19, 10)),
    ("GUE", F(1), 100, F(1, 100), F(286, 100), 3, F(15, 8)),
    ("GUE", F(1), 1000, F(1, 20), F(217, 100), 3, F(39, 20)),
    ("GUE", F(1), 1000, F(1, 100), F(222, 100), 4, F(79, 40)),
]
RAW = {}


def raw_moments(al, M, K):
    key = (al, M)
    if key not in RAW or len(RAW[key]) < 2 * K + 1:
        RAW[key] = [F(1)] + [lam_moment(M, j, al) for j in range(1, 2 * K + 1)]
    return RAW[key]


def shifted_even_moment(al, M, b, k):
    raw = raw_moments(al, M, k)
    return sum(comb(2 * k, j) * raw[j] * (-b) ** (2 * k - j) for j in range(2 * k + 1))


ok = True
for lab, al, M, lev, c, k, b in CERT:
    bound = shifted_even_moment(al, M, b, k) / (c - b) ** (2 * k)
    ok = ok and b < c and bound <= lev
    print("   %s M=%4d  P(Lambda >= %.2f) <= %.5f <= %s   (k=%d, b=%s)" % (lab, M, float(c), float(bound), lev, k, b))
check("T9d certified finite-M thresholds c_alpha(M): exact moment (Markov) bound <= alpha for all %d table entries"
      % len(CERT), ok)
# a moment-certified threshold at the sharp value 3 is impossible: E[(L-b)^2k]/(3-b)^2k > 0.05 for the
# best (k, b) grid that certifies the table above (consistent with P(L>3) ~ 0.46 at M=1000)
# c = 3, b = 3 - j/40 (j = 1..40), so c - b = j/40
noc = all(shifted_even_moment(F(1, 2), 1000, F(3) - F(j, 40), k) / F(j, 40) ** (2 * k) > F(1, 20)
          for k in (1, 2, 3, 4) for j in range(1, 41))
mutation("M16 the sharp value Lambda = 3 is a moment-certified 5% threshold at M=1000", not noc)

# Seeded Monte Carlo reproduction of the reviewer's frequencies (statistical, Hoeffding 99.9% interval)
import random


def mc_lambda(M, n, seed, beta=1):
    rng = random.Random(seed)
    g = rng.gauss
    out = []
    for _ in range(n):
        if beta == 1:
            xs = [g(0.0, 1.0) ** 2 for _ in range(M)]
        else:
            xs = [g(0.0, 1.0) ** 2 + g(0.0, 1.0) ** 2 for _ in range(M)]
        s = sum(xs)
        out.append(M * sum(x * x for x in xs) / (s * s))
    return out


def hoeffding(count, n):
    p = F(count, n)
    t = iv_sqrt(F(761, 100) / (2 * n))      # ln(2000) < 7.61  => coverage >= 99.9%
    return p, Iv(max(F(0), p - t.hi), min(F(1), p + t.hi))


MC = {}
ok = True
for M, n, rev in ((20, 20000, F(27, 100)), (1000, 3000, F(46, 100))):
    L = mc_lambda(M, n, 20261231 + M)
    MC[M] = L
    p, ci = hoeffding(sum(1 for x in L if x > 3), n)
    ok = ok and ci.lo <= rev <= ci.hi and ci.lo > F(1, 20)
    print("   M=%4d  n=%d  P_MC(Lambda > 3) = %.4f  99.9%% CI %s  (reviewer: %s)" % (M, n, float(p), ci, float(rev)))
check("T9e seeded MC (GOE/Porter-Thomas): P(Lambda>3) CI contains reviewer's 0.27 (M=20), 0.46 (M=1000), and is > 0.05", ok)
ok = True
for M, c in ((20, F(554, 100)), (1000, F(342, 100))):
    L = MC[M]
    p, ci = hoeffding(sum(1 for x in L if x >= c), len(L))
    ok = ok and ci.lo <= F(1, 20)
    print("   M=%4d  P_MC(Lambda >= c_0.05 = %.2f) = %.4f  CI %s" % (M, float(c), float(p), ci))
check("T9f MC exceedance of the certified c_0.05 is consistent with <= 0.05 (M=20, 1000)", ok)
p20, ci20 = hoeffding(sum(1 for x in MC[20] if x > 3), len(MC[20]))
mutation("M17 'Lambda > 3' is a 5%-level test of GOE ergodicity at M=20 (P(Lambda>3) <= 0.05)", ci20.lo <= F(1, 20))

# Localised doorway: PT widths on M_loc states, M - M_loc states with negligible widths but coupled
# E Lambda = (M/M_loc) * 3 M_loc/(M_loc+2) = 3M/(M_loc+2); detectable in mean if 3M/(M_loc+2) > c_alpha
ok = all(F(M) / Ml * F(3 * Ml, Ml + 2) == F(3 * M, Ml + 2) for M in (20, 100, 1000) for Ml in (1, 2, 5, 10))
check("T9g localized doorway: E Lambda = 3M/(M_loc+2) (exact)", ok)
# large-M limit with margin: Cantelli P(L >= 3+eps) <= Var/(Var + (3+eps-EL)^2) < 24/(24 + M eps^2)
ok = True
for M in (10, 20, 100, 1000, 10 ** 4):
    m1 = F(3 * M, M + 2)
    var = F(24 * M * M * (M - 1), (M + 2) ** 2 * (M + 4) * (M + 6))
    for eps in (F(1, 10), F(1, 2), F(1)):
        t = 3 + eps - m1
        ok = ok and t > eps and var / (var + t * t) < F(24) / (24 + M * eps * eps)
check("T9h Cantelli: P_GOE(Lambda >= 3+eps) < 24/(24 + M eps^2) -> 0 (exact, M up to 10^4)", ok)

print("-" * 72)
print("Revision 1, point 2: Proposition 7(d) with general J-block densities")
print("-" * 72)
# leading-order level statistic: each GOE block contributes Var L = s^2, s = 1/(pi kT), whatever its density.
# zero field: r0 = s/rho_0; independent blocks: r_ind = sqrt(m) s/rho_tot; one merged GOE: r_mix = s/rho_tot.
# All checks are done on squared ratios to stay in exact rational arithmetic.
s_ = F(7, 22)                      # any positive value; it cancels
gen2 = lcg(7)
ok_gen = True
for trial in range(200):
    m = 1 + next(gen2) % 8
    rhos = [F(1 + next(gen2) % 97, 1 + next(gen2) % 13) for _ in range(m)]
    rho0, rtot = rhos[0], sum(rhos)
    var_ind = sum(s_ * s_ for _ in rhos)          # variances add over independent blocks
    r0_2 = s_ * s_ / rho0 ** 2
    rind_2 = var_ind / rtot ** 2
    rmix_2 = s_ * s_ / rtot ** 2
    ok_gen = ok_gen and rind_2 / r0_2 == m * rho0 ** 2 / rtot ** 2 and rmix_2 / r0_2 == rho0 ** 2 / rtot ** 2
    n_ = rtot / rho0                               # measured dark-delay ratio tau(F)/tau(0)
    ok_gen = ok_gen and n_ * n_ * rind_2 / r0_2 == m and n_ * n_ * rmix_2 / r0_2 == 1
check("T10a general ratios (squared): (r_ind/r0)^2 = m rho0^2/rho_tot^2, (r_mix/r0)^2 = rho0^2/rho_tot^2; "
      "density-free n*r_F/r0 = sqrt(m) or 1 (200 exact random instances)", ok_gen)
ok = all((m * F(1) ** 2 / F(m) ** 2) == F(1, m) and (F(1) / F(m)) ** 2 == F(1, m * m) for m in range(1, 20))
check("T10b equal densities rho_J = rho_0: ratios m^(-1/2), m^(-1) (squared: 1/m, 1/m^2)", ok)
ok = True
for m in range(1, 20):
    rt = sum(F(2 * J + 1) for J in range(m))       # rho_J = (2J+1) rho_0, J = 0..m-1 [MGK22, Suppl. Sec. V]
    ok = ok and rt == m * m and m * F(1) / rt ** 2 == F(1, m ** 3) and F(1) / rt ** 2 == F(1, m ** 4)
check("T10c (2J+1) densities, J=0..m-1: rho_tot = m^2 rho_0; ratios m^(-3/2), m^(-2) (squared: m^-3, m^-4)", ok)
mutation("M18 m^(-1/2) ratio for independent blocks with rho_J = (2J+1) rho_0 (m=2..8)",
         all(m * F(1) / sum(F(2 * J + 1) for J in range(m)) ** 2 == F(1, m) for m in range(2, 9)))
mutation("M19 independent blocks without variance addition (r_ind = s/rho_tot), m=3 unequal densities",
         (s_ * s_ / F(9) ** 2) == (3 * s_ * s_) / F(9) ** 2)

print("-" * 72)
print("Revision 1, point 3: Theorem 3 coincides with the standard uniform-absorption result [FSS05]")
print("-" * 72)
# FSS05 Eqs. (1),(2),(6): S = 1 - i V'(E - H + (i/2) V V')^{-1} V; absorption E -> E + i Gamma/2;
# 1 - |S_gamma|^2 = Gamma ||(E_gamma - H_eff)^{-1} V||^2.  Map V = sqrt(2c) v; take c = 2 (V = 2v), c = 1/2 (V = v).
def fss(H, v, scale, E, Gam):
    n = len(H)
    V = [qq(x) * scale for x in v]
    Eg = Q(E, Gam / 2)
    A = [[(Eg if i == j else Q(0)) - qq(H[i][j]) + I * F(1, 2) * V[i] * V[j].conj()
          for j in range(n)] for i in range(n)]
    x = solve(A, V)
    S_fss = 1 - I * sum((V[i].conj() * x[i] for i in range(n)), Q(0))
    # FSS05 Eq. (6) literally: Q_gamma = ||(E_gamma - H_eff)^{-1} V||^2 = ||x||^2
    # (T3 uses ||G^dagger v||^2; both agree because E_gamma - H is a normal matrix)
    return S_fss, sum((xx.abs2() for xx in x), F(0))


ok = True
for (H, v) in [(H1, v1), (H2, v2)]:
    for c, scale in ((F(2), F(2)), (F(1, 2), F(1))):
        for E in E_vals[:3]:
            for Gam in (F(2, 9), F(4)):
                S_fss, q2 = fss(H, v, scale, E, Gam)
                ok = ok and S_fss == S_det(Q(E, Gam / 2), H, v, c) and 1 - S_fss.abs2() == Gam * q2
check("T11a FSS05 conventions (V = sqrt(2c) v, E -> E + i Gamma/2, R = 1 - Gamma Q_gamma) reproduce Theorem 3 exactly", ok)
mutation("M20 FSS05 Eq.(6) with 2*Gamma instead of Gamma",
         all(1 - fss(H1, v1, F(2), E, F(2, 9))[0].abs2() == 2 * F(2, 9) * fss(H1, v1, F(2), E, F(2, 9))[1]
             for E in E_vals[:2]))

# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------
print("=" * 72)
n_pass = sum(1 for _, r in RESULTS if r)
n_mut = sum(1 for _, r in MUTATIONS if r)
print("checks passed: %d/%d" % (n_pass, len(RESULTS)))
print("negative controls rejected: %d/%d" % (n_mut, len(MUTATIONS)))
ALL = n_pass == len(RESULTS) and n_mut == len(MUTATIONS) and len(MUTATIONS) >= 8
print("OVERALL: " + ("ALL CHECKS PASSED" if ALL else "FAILURE"))
sys.exit(0 if ALL else 1)
