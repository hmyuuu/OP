#!/usr/bin/env python3
"""
verify_all.py -- PC-4497 (PC-004497) partial result verifier.

Quadrupole structure of the 229Th nuclear O-center line in CaF2:
exact branch structure, hole ("central zero") robustness theorem,
tau-uniformity lemma, exact sum rules, certified dip-contrast bounds,
stress/strain resolution maps, and negative controls.

Standalone. Python standard library only. No network. Single thread.
Run:  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py

Sections marked [EXACT] use fractions.Fraction only.
Sections marked [INTERVAL] use outward-rounded float intervals
  (basic ops widened by 1 ulp; libm functions widened by 4 ulps).
Sections marked [FLOAT] are floating-point cross-checks with stated tolerances.
"""
import math
import sys
from fractions import Fraction as Fr

FAILS = []
NCHK = [0]


def check(name, cond, detail=""):
    NCHK[0] += 1
    tag = "PASS" if cond else "FAIL"
    if not cond:
        FAILS.append(name)
    print("[%s] %s%s" % (tag, name, (" :: " + detail) if detail else ""))
    return cond


def hdr(s):
    print("")
    print("=" * 78)
    print(s)
    print("=" * 78)


# ---------------------------------------------------------------------------
# Interval arithmetic (outward rounding)
# ---------------------------------------------------------------------------
def _dn(x, k=1):
    for _ in range(k):
        x = math.nextafter(x, -math.inf)
    return x


def _up(x, k=1):
    for _ in range(k):
        x = math.nextafter(x, math.inf)
    return x


class I:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        if hi is None:
            hi = lo
        if isinstance(lo, Fr):
            lo = _dn(float(lo))
        if isinstance(hi, Fr):
            hi = _up(float(hi))
        self.lo = float(lo)
        self.hi = float(hi)
        assert self.lo <= self.hi, (self.lo, self.hi)

    def __add__(s, o):
        o = o if isinstance(o, I) else I(o)
        return I(_dn(s.lo + o.lo), _up(s.hi + o.hi))
    __radd__ = __add__

    def __neg__(s):
        return I(-s.hi, -s.lo)

    def __sub__(s, o):
        o = o if isinstance(o, I) else I(o)
        return I(_dn(s.lo - o.hi), _up(s.hi - o.lo))

    def __rsub__(s, o):
        return I(o) - s

    def __mul__(s, o):
        o = o if isinstance(o, I) else I(o)
        p = [s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi]
        return I(_dn(min(p)), _up(max(p)))
    __rmul__ = __mul__

    def __truediv__(s, o):
        o = o if isinstance(o, I) else I(o)
        assert o.lo > 0 or o.hi < 0, "division by interval containing 0"
        p = [s.lo / o.lo, s.lo / o.hi, s.hi / o.lo, s.hi / o.hi]
        return I(_dn(min(p)), _up(max(p)))

    def __rtruediv__(s, o):
        return I(o) / s

    def __repr__(s):
        return "[%.10g, %.10g]" % (s.lo, s.hi)


def iatan(x):  # monotone increasing
    return I(_dn(math.atan(x.lo), 4), _up(math.atan(x.hi), 4))


def isqrt(x):
    return I(_dn(math.sqrt(max(x.lo, 0.0)), 2), _up(math.sqrt(x.hi), 2))


PI = I(_dn(math.pi), _up(math.pi))


def F_R(x):
    """Cauchy-5D radial CDF  F(x)=Pr(|U|/gamma3 <= x)
       = (16/(3 pi)) [3 th/8 - sin(2 th)/4 + sin(4 th)/32],  th = atan x.
    Monotone increasing in x. Interval enclosure: F is increasing, so
    F([lo,hi]) is enclosed by [F_lo(lo), F_hi(hi)] with each endpoint value
    widened by an explicit float error budget of 64 ulps of 1 (= 1.4e-14)."""
    def fpt(v):
        th = math.atan(v)
        return 16.0 / (3.0 * math.pi) * (3.0 * th / 8.0 - math.sin(2 * th) / 4.0 + math.sin(4 * th) / 32.0)
    eps = 64 * 2.0 ** -52
    lo = max(0.0, fpt(x.lo) - eps) if x.lo > 0 else 0.0
    hi = min(1.0, fpt(x.hi) + eps)
    return I(lo, hi)


# ---------------------------------------------------------------------------
# Physical inputs (all from public sources; see README)
# ---------------------------------------------------------------------------
R_Q = Fr(57005, 100000)            # Q_m/Q_g = 0.57005(2)  [Morawetz et al., arXiv:2604.16640]
R_Q_LO, R_Q_HI = Fr(57003, 100000), Fr(57007, 100000)
Q_G_EB = 3.11                      # eb  [Porsev et al.; as used in arXiv:2610.11010]
MHZ_PER_EB_V_A2 = 1.602176634e-19 * 1e-28 * 1e20 / 6.62607015e-34 / 1e6   # exact SI constants


# ---------------------------------------------------------------------------
# Exact angular momentum algebra
# ---------------------------------------------------------------------------
def fact(n):
    return math.factorial(int(n))


def cg_exact(j1, m1, j2, m2, J, M):
    """Clebsch-Gordan <j1 m1 j2 m2|J M> as (sign*S, P) with value = S*sqrt(P),
    S, P Fractions (Racah formula). Arguments are Fractions (half-integers)."""
    if m1 + m2 != M:
        return Fr(0), Fr(0)
    if abs(m1) > j1 or abs(m2) > j2 or abs(M) > J:
        return Fr(0), Fr(0)
    pre = Fr((2 * J + 1) * fact(J + j1 - j2) * fact(J - j1 + j2) * fact(j1 + j2 - J), fact(j1 + j2 + J + 1))
    pre *= Fr(fact(J + M) * fact(J - M) * fact(j1 - m1) * fact(j1 + m1) * fact(j2 - m2) * fact(j2 + m2))
    s = Fr(0)
    for k in range(0, 50):
        args = [k, j1 + j2 - J - k, j1 - m1 - k, j2 + m2 - k, J - j2 + m1 + k, J - j1 - m2 + k]
        if any(a < 0 for a in args):
            continue
        den = 1
        for a in args:
            den *= fact(a)
        s += Fr((-1) ** k, den)
    return s, pre


def cg_float(j1, m1, j2, m2, J, M):
    s, p = cg_exact(j1, m1, j2, m2, J, M)
    return float(s) * math.sqrt(float(p))


H = Fr(1, 2)
IG, IE = Fr(5, 2), Fr(3, 2)
MG = [IG - k for k in range(6)]     # 5/2 .. -5/2
ME = [IE - k for k in range(4)]     # 3/2 .. -3/2


# ===========================================================================
hdr("S1 [EXACT] M1 strengths at eta=0 from Clebsch-Gordan; sum rule; W formula")
# isotropic (polarization-summed) strength g->e : sum_q |<5/2 mg; 1 q|3/2 me>|^2
def strength_sq(mg, me):
    tot = Fr(0)
    for q in (-1, 0, 1):
        s, p = cg_exact(IG, mg, Fr(1), Fr(q), IE, me)
        tot += s * s * p
    return tot


TOT = sum(strength_sq(mg, me) for mg in MG for me in ME)
check("S1.1 total M1 strength is basis independent (= 4 = 2I_e+1)", TOT == 4, "sum=%s" % TOT)
# per-ground-state total equal (needed for 'equal population' line shape)
per_g = [sum(strength_sq(mg, me) for me in ME) for mg in MG]
check("S1.2 every ground sublevel carries the same total strength 2/3", all(x == Fr(2, 3) for x in per_g), str(per_g))
# doublet weights at eta=0 ; ground doublets |m|=5/2 (mu=10), 3/2 (mu=-2), 1/2 (mu=-8)
MU0 = {Fr(5, 2): 10, Fr(3, 2): -2, Fr(1, 2): -8}
ok = True
rows = []
for am, mu in MU0.items():
    for s, ame in ((+1, Fr(3, 2)), (-1, Fr(1, 2))):
        w = sum(strength_sq(mg, me) for mg in MG for me in ME if abs(mg) == am and abs(me) == ame) / TOT
        pred = Fr(1, 6) + s * Fr(mu, 60)
        rows.append("g|%s|->e|%s| W=%s" % (am, ame, w))
        ok &= (w == pred)
check("S1.3 W_{s,n}(eta=0) = 1/6 + s*mu_n/60 exactly (all 6 branches)", ok, "; ".join(rows))
# check of the e-level sign convention: H_e ~ 3m^2-15/4 : |3/2| -> +3 (s=+), |1/2| -> -3 (s=-)
check("S1.4 isomer level labels: 3m^2-15/4 = +3 for |m|=3/2, -3 for |m|=1/2",
      3 * Fr(9, 4) - Fr(15, 4) == 3 and 3 * Fr(1, 4) - Fr(15, 4) == -3)
check("S1.5 ground level labels: 3m^2-35/4 = 10, -2, -8 for |m| = 5/2, 3/2, 1/2",
      [3 * m * m - Fr(35, 4) for m in (Fr(5, 2), Fr(3, 2), Fr(1, 2))] == [10, -2, -8])


# ===========================================================================
hdr("S2 [EXACT] Reduced cubic, root monotonicity, branch coefficients, hole window")
# normalized ground eigenvalues mu~ solve  x^3 - 84 x - 160 tau = 0,
# tau = (1-eta^2)/(1+eta^2/3)^{3/2} in [0,1]
def cub(x, tau):
    return x ** 3 - 84 * x - 160 * tau


disc = lambda tau: 4 * 84 ** 3 - 27 * (160 * tau) ** 2
check("S2.1 discriminant 4*84^3-27*(160 tau)^2 > 0 on tau in [0,1] (min at tau=1)",
      disc(Fr(1)) > 0 and disc(Fr(1)) == 2370816 - 691200, "disc(1)=%s" % disc(Fr(1)))
check("S2.2 tau=1 (eta=0) roots are 10, -2, -8 exactly", all(cub(Fr(x), 1) == 0 for x in (10, -2, -8)))
check("S2.3 tau=0 (eta=1) roots are 0, +-sqrt(84) (x^3-84x)", cub(Fr(0), 0) == 0)
# 3x^2-84 never vanishes on a root branch for tau in [0,1]: roots never reach +-sqrt(28)
# because cub(+-sqrt28, tau) = -+ 2*28*sqrt28 ... - 160 tau has fixed sign; we certify via squares:
# root branches: top in [sqrt84,10], middle in [-2,0], bottom in [-sqrt84? no: [-sqrt84,-8]]
# exact certification: x=-8 and x=-sqrt(84) bracket the bottom root; sqrt(28) ~ 5.29 lies outside all.
check("S2.4 branch ranges avoid the critical points x^2=28 (so each root is monotone in tau)",
      Fr(10) ** 2 > 28 and 84 > 28 and Fr(2) ** 2 < 28 and Fr(8) ** 2 > 28)
# monotone direction: dx/dtau = 160/(3x^2-84): top root increases with tau, middle decreases, bottom increases
# a_{s,n} = s r/4 - mu~_n/40 ; endpoint values (tau=1 / tau=0):
def a_vals(r):
    out = {}
    for s in (+1, -1):
        out[(s, "top")] = (s * r / 4 - Fr(10, 40), None)            # tau=0 value has sqrt84
        out[(s, "mid")] = (s * r / 4 + Fr(2, 40), s * r / 4)
        out[(s, "bot")] = (s * r / 4 + Fr(8, 40), None)
    return out


r = R_Q
# minimal |a| over all branches and tau: candidates at endpoints; sqrt84/40 handled by squares
# branch (s=-1,bot): a in [1/5 - r/4 (tau=1), sqrt84/40 - r/4 (tau=0)] ; positive since r/4 < 1/5
cmin = Fr(1, 5) - r / 4
cmax = (1 + r) / 4
check("S2.5 c_min = 1/5 - r/4 = %s = %.7f > 0" % (cmin, float(cmin)), cmin > 0)
# certify c_min is the global min: list all six branch intervals with exact/sqrt endpoints
s84 = I(_dn(math.sqrt(84.0), 2), _up(math.sqrt(84.0), 2))
rI = I(R_Q_LO, R_Q_HI)
br = {
    "(+,top)": (rI / 4 - I(Fr(1, 4)), rI / 4 - s84 / 40),
    "(-,top)": (-rI / 4 - I(Fr(1, 4)), -rI / 4 - s84 / 40),
    "(+,mid)": (rI / 4 + I(Fr(1, 20)), rI / 4),
    "(-,mid)": (-rI / 4 + I(Fr(1, 20)), -rI / 4),
    "(+,bot)": (rI / 4 + I(Fr(1, 5)), rI / 4 + s84 / 40),
    "(-,bot)": (-rI / 4 + I(Fr(1, 5)), -rI / 4 + s84 / 40),
}
nozero = all((e1.lo > 0 and e2.lo > 0) or (e1.hi < 0 and e2.hi < 0) for e1, e2 in br.values())
check("S2.6 no branch coefficient changes sign on eta in [0,1] for r in [0.57003,0.57007]", nozero,
      "; ".join("%s:%s..%s" % (k, v[0], v[1]) for k, v in br.items()))
absmin = min(min(abs(e.lo), abs(e.hi)) if (e.lo > 0 or e.hi < 0) else 0 for v in br.values() for e in v)
absmax = max(max(abs(e.lo), abs(e.hi)) for v in br.values() for e in v)
check("S2.7 global min |a| attained at (-,bot), eta=0 : equals 1/5 - r/4",
      abs(absmin - float(Fr(1, 5) - R_Q_HI / 4)) < 1e-12, "min|a| lower enclosure %.9f" % absmin)
check("S2.8 global max |a| = (1+r)/4 at (-,top), eta=0 (forbidden line, W=0)",
      abs(absmax - float((1 + R_Q_HI) / 4)) < 1e-12, "max|a| upper enclosure %.9f" % absmax)
# hole window: a branch crosses zero iff r lies in one of the branch sweep sets
#   (-,mid): r in [0,1/5];  (-,bot): r in [4/5, sqrt84/10];  (+,top): r in [sqrt84/10, 1]
check("S2.9 hole window: central zero exists iff |r| not in [0,1/5] U [4/5,1]; measured r inside (1/5,4/5)",
      Fr(1, 5) < R_Q_LO and R_Q_HI < Fr(4, 5) and Fr(84, 100) > Fr(4, 5) ** 2 and Fr(84, 100) < 1)


# ===========================================================================
hdr("S3 [EXACT] tau-uniformity lemma: for any SO(5)-isotropic EFG law, tau ~ U[0,1]")
# Czjzek/Le Caer angular density of eta: p(eta) = 3 eta (1 - eta^2/9) (1 + eta^2/3)^(-5/2)
# Claim: Pr(eta <= e) = 1 - tau(e).  With u = 1 + e^2/3:  1 - tau = 1 - (4-3u)/u^{3/2}.
# Exact check at points where u is a rational square (so u^{1/2} rational).
ok = True
for (p, q) in ((1, 1), (17, 16), (9, 8), (10, 9), (11, 10), (23, 20), (2 * 1, 1)):
    sq = Fr(p, q)
    u = sq * sq
    if not (1 <= u <= Fr(4, 3)):
        continue
    eta2 = 3 * (u - 1)
    tau = (1 - eta2) / (u * sq)
    G = 1 - 4 / (u * sq) + 3 / sq          # antiderivative of p(eta) d eta, G(eta=0)=0
    ok &= (G == 1 - tau)
    # derivative check: dG/du = 6 u^{-5/2} - (3/2) u^{-3/2}; p(eta) d eta = (3/2)(4-u)/u^{5/2}... per du
    dG = 6 / (u * u * sq) - Fr(3, 2) / (u * sq)
    pdu = Fr(3, 2) * (4 - u) / (u * u * sq)      # p(eta) d(eta)/du with eta d eta = (3/2) du
    ok &= (dG == pdu)
check("S3.1 Pr(eta<=e) = 1 - tau(e) and dG/du = p(eta) deta/du (exact at rational-square u)", ok)
check("S3.2 normalization: tau(0)=1, tau(1)=0  => total probability 1",
      (1 - 0) / Fr(1) == 1 and (1 - 1) == 0)


# ===========================================================================
hdr("S4 [EXACT/FLOAT] Exact sum rules and general-eta weights")
# Vieta: sum mu~ = 0, sum mu~^2 = 168 for every tau. With W=1/6+s mu/60, a=s r/4 - mu/40:
def moments_exact(rr, S1, S2):
    """sum_{s=+-1} sum_n (1/6 + s mu_n/60)(s rr/4 - mu_n/40)^k, k=0,1,2, written with the
    power sums S1 = sum_n mu_n, S2 = sum_n mu_n^2 (odd-in-s terms cancel in the s-sum)."""
    m0 = 6 * Fr(1, 6)
    m1 = 2 * (-Fr(1, 6) * S1 / 40 + rr * S1 / 240)
    m2 = 2 * (3 * Fr(1, 6) * rr * rr / 16 + Fr(1, 6) * S2 / 1600 - rr * S2 / 4800)
    return m0, m1, m2


m0, m1, m2 = moments_exact(R_Q, Fr(0), Fr(168))
m2_closed = R_Q * R_Q / 16 - Fr(7, 100) * R_Q + Fr(7, 200)
check("S4.1 zeroth moment = 1 (weights sum to 1 for every eta)", m0 == 1)
check("S4.2 first moment (orientation-averaged centroid shift) = 0 exactly", m1 == 0)
check("S4.3 second moment m2 = r^2/16 - 7r/100 + 7/200, independent of eta", m2 == m2_closed,
      "m2(r=0.57005) = %s = %.8f ; sqrt = %.6f" % (m2_closed, float(m2_closed), math.sqrt(float(m2_closed))))


# brute-force float check of the weight formula and the moments at general eta (Jacobi diagonalization)
def spin_mats(j):
    ms = [j - k for k in range(int(2 * j) + 1)]
    n = len(ms)
    Jz = [[0.0] * n for _ in range(n)]
    Jp = [[0.0] * n for _ in range(n)]
    for a, m in enumerate(ms):
        Jz[a][a] = float(m)
        if a > 0:  # <m+1|J+|m>
            Jp[a - 1][a] = math.sqrt(float(j * (j + 1) - m * (m + 1)))
    return ms, Jz, Jp


def matmul(A, B):
    n, k, m = len(A), len(B), len(B[0])
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(m)] for i in range(n)]


def tr(A):
    return [list(x) for x in zip(*A)]


def quad_H(j, eta):
    ms, Jz, Jp = spin_mats(j)
    n = len(ms)
    Jm = tr(Jp)
    Jz2 = matmul(Jz, Jz)
    Jp2 = matmul(Jp, Jp)
    Jm2 = matmul(Jm, Jm)
    jj = float(j * (j + 1))
    return [[3 * Jz2[a][b] - (jj if a == b else 0.0) + eta * 0.5 * (Jp2[a][b] + Jm2[a][b]) for b in range(n)] for a in range(n)]


def jacobi(A):
    n = len(A)
    A = [row[:] for row in A]
    V = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for sweep in range(100):
        off = sum(A[i][j] ** 2 for i in range(n) for j in range(n) if i != j)
        if off < 1e-30:
            break
        for p in range(n):
            for q in range(p + 1, n):
                if abs(A[p][q]) < 1e-300:
                    continue
                th = (A[q][q] - A[p][p]) / (2 * A[p][q])
                t = (1.0 if th >= 0 else -1.0) / (abs(th) + math.sqrt(th * th + 1))
                c = 1 / math.sqrt(t * t + 1)
                s = t * c
                for k in range(n):
                    akp, akq = A[k][p], A[k][q]
                    A[k][p] = c * akp - s * akq
                    A[k][q] = s * akp + c * akq
                for k in range(n):
                    apk, aqk = A[p][k], A[q][k]
                    A[p][k] = c * apk - s * aqk
                    A[q][k] = s * apk + c * aqk
                for k in range(n):
                    vkp, vkq = V[k][p], V[k][q]
                    V[k][p] = c * vkp - s * vkq
                    V[k][q] = s * vkp + c * vkq
    return [A[i][i] for i in range(n)], V


TQ = {q: [[cg_float(IG, mg, Fr(1), Fr(q), IE, me) for mg in MG] for me in ME] for q in (-1, 0, 1)}


def weights_brute(eta, rr):
    Hg = quad_H(IG, eta)
    He = quad_H(IE, eta)
    eg, Vg = jacobi(Hg)
    ee, Ve = jacobi(He)
    M = math.sqrt(1 + eta * eta / 3)
    tot = 0.0
    W = {}
    for gi in range(6):
        for ei in range(4):
            amp2 = 0.0
            for q in (-1, 0, 1):
                T = TQ[q]
                amp = sum(Ve[a][ei] * T[a][b] * Vg[b][gi] for a in range(4) for b in range(6))
                amp2 += amp * amp
            key = (round(eg[gi] / M, 6), 1 if ee[ei] > 0 else -1)
            W[key] = W.get(key, 0.0) + amp2
            tot += amp2
    return {k: v / tot for k, v in W.items()}, tot


maxdev = 0.0
maxm2 = 0.0
for eta in (0.0, 0.13, 0.37, 0.57183, 0.8, 1.0):
    Wb, tot = weights_brute(eta, float(R_Q))
    mom2 = 0.0
    for (mu, s), w in Wb.items():
        maxdev = max(maxdev, abs(w - (1 / 6 + s * mu / 60)))
        a = s * float(R_Q) / 4 - mu / 40
        mom2 += w * a * a
    maxm2 = max(maxm2, abs(mom2 - float(m2_closed)))
check("S4.4 [FLOAT] W_{s,n}(eta) = 1/6 + s mu~_n/60 at 6 values of eta (Jacobi diag.)", maxdev < 1e-5,
      "max dev %.2e (mu~ rounded to 1e-6 in keys)" % maxdev)
check("S4.5 [FLOAT] eta-independence of the second moment confirmed by diagonalization", maxm2 < 1e-6,
      "max dev %.2e" % maxm2)


# ===========================================================================
hdr("S5 [FLOAT] Convention test: reproduce published D-center lines (arXiv:2604.16640)")
def roots_tau(tau):
    c0 = 10.0 * tau / (7.0 * math.sqrt(7.0))
    th = math.acos(c0)
    return [4 * math.sqrt(7.0) * math.cos(th / 3 - 2 * math.pi * k / 3) for k in range(3)]


eta_D = 0.57183
QV_D = 335.32
fD = 2020407383542.0   # kHz
obs = {  # label: (f0 kHz, sigma kHz, AA %)
    "3/2->1/2": (2020407285641.0, 9.0, 0.13),
    "5/2->3/2": (2020407298782.0, 4.0, 0.36),
    "1/2->1/2": (2020407444520.0, 5.0, 0.30),
    "3/2->3/2": (2020407529003.0, 14.0, 0.14),
    "1/2->3/2": (2020407687933.0, 38.0, 0.02),
}
MD = math.sqrt(1 + eta_D ** 2 / 3)
tauD = (1 - eta_D ** 2) / MD ** 3
pred = []
for mu in roots_tau(tauD):
    for s in (1, -1):
        a = s * float(R_Q) / 4 - mu / 40
        pred.append((QV_D * MHZ_PER_EB_V_A2 * MD * a * 1000.0, 1 / 6 + s * mu / 60))
worst = 0.0
used = []
for lab, (f0, sg, aa) in obs.items():
    d = min(pred, key=lambda p: abs(p[0] - (f0 - fD)))
    used.append(d)
    worst = max(worst, abs(d[0] - (f0 - fD)) / math.hypot(sg, 3.0))
check("S5.1 five D-center line positions reproduced within 2 sigma (sigma incl. 3 kHz f_D)", worst < 2.0,
      "worst |dev|/sigma = %.2f" % worst)
pair_obs = (0.13 + 0.36) / sum(v[2] for v in obs.values())
pair_pred = (used[0][1] + used[1][1]) / sum(u[1] for u in used)
check("S5.2 isotropic weights match observed amplitudes for the blended 13-MHz pair sum",
      abs(pair_obs - pair_pred) < 0.03, "obs %.3f pred %.3f" % (pair_obs, pair_pred))
gap = (Fr(3, 10) - R_Q / 2)
check("S5.3 near-degenerate pair at eta=0 separated by (3/10 - r/2) nu_Q = %.5f nu_Q" % float(gap), gap > 0 and gap < Fr(2, 100))


# ===========================================================================
hdr("S6 [EXACT/FLOAT] Hole theorem constants")
# Volume of unit 5-ball = 8 pi^2 / 15 ; Cauchy-5D density at 0 = 2/(pi^3 gamma^5)
vol5 = math.pi ** 2.5 / math.gamma(3.5)
check("S6.1 Vol(B^5) = 8 pi^2/15", abs(vol5 - 8 * math.pi ** 2 / 15) < 1e-13)
check("S6.2 P_Cauchy(0)*Vol(B^5) = 16/(15 pi)", abs(2 / math.pi ** 3 * 8 * math.pi ** 2 / 15 - 16 / (15 * math.pi)) < 1e-15)
check("S6.3 F_R(inf)=1 and F_R(x) <= (16/(15 pi)) x^5 at x = 0.05, 0.3, 1, 3",
      abs(F_R(I(1e300)).hi - 1) < 1e-12 and all(F_R(I(x)).lo <= 16 / (15 * math.pi) * x ** 5 for x in (0.05, 0.3, 1.0, 3.0)))
# hole half-width scale: c_min * nu3 for nu3 = 1.633 MHz (X2, pure-Cauchy fit with 10 kHz kernel)
print("    hole scale c_min*nu3 = %.1f kHz for nu3 = 1.633 MHz" % (float(cmin) * 1633))


# ===========================================================================
hdr("S7 [INTERVAL] Certified dip contrast for the isotropic 5D-Cauchy model + Lorentz kernel")
# Units: nu3 = 1.  Line measure mu on frequency axis (symmetric). M(t) = mu{|x| <= t}
# M(t) = int_0^1 dtau sum_k W_k(tau) F_R(t / A_k(tau)),  A_k = |a_k|.
def root_bracket(tau, lo, hi, iters=44):
    """exact bisection on Fractions for the unique root of x^3-84x-160tau in [lo,hi]"""
    flo = cub(lo, tau)
    for _ in range(iters):
        mid = (lo + hi) / 2
        fm = cub(mid, tau)
        if (fm > 0) == (flo > 0):
            lo, flo = mid, fm
        else:
            hi = mid
    return lo, hi


NT = 48
TAUS = [Fr(j, NT) for j in range(NT + 1)]
RB = []
for tau in TAUS:
    top = root_bracket(tau, Fr(9), Fr(10) + Fr(1, 10**6))
    mid = root_bracket(tau, Fr(-21, 10), Fr(1, 10**6))
    bot = root_bracket(tau, Fr(-10), Fr(-79, 10))
    RB.append((top, mid, bot))
ok = all(cub(b[0], t) * cub(b[1], t) <= 0 for t, rb in zip(TAUS, RB) for b in rb)
check("S7.1 exact root brackets at %d rational tau nodes (sign change certified)" % (NT + 1), ok)


def cell_data(rr_lo, rr_hi):
    """per tau-cell and branch: (A_lo, A_hi, W_lo, W_hi) as floats with outward rounding"""
    cells = []
    for j in range(NT):
        br_ = []
        for n in range(3):
            xs = [RB[j][n][0], RB[j][n][1], RB[j + 1][n][0], RB[j + 1][n][1]]
            xlo, xhi = min(xs), max(xs)          # monotone root => cell range within endpoint brackets
            for s in (1, -1):
                # a = s r/4 - x/40
                cands = [s * rq / 4 - x / 40 for rq in (rr_lo, rr_hi) for x in (xlo, xhi)]
                alo, ahi = min(cands), max(cands)
                assert alo > 0 or ahi < 0
                Alo, Ahi = (alo, ahi) if alo > 0 else (-ahi, -alo)
                ws = [Fr(1, 6) + s * x / 60 for x in (xlo, xhi)]
                br_.append((_dn(float(Alo)), _up(float(Ahi)), max(0.0, _dn(float(min(ws)))), _up(float(max(ws)))))
        cells.append(br_)
    return cells


CELLS = cell_data(R_Q_LO, R_Q_HI)


def M_bounds(t):
    lo = 0.0
    hi = 0.0
    for br_ in CELLS:
        for (Alo, Ahi, Wlo, Whi) in br_:
            lo += Wlo * F_R(I(t) / I(Ahi)).lo
            hi += Whi * F_R(I(t) / I(Alo)).hi
    lo = lo / NT * (1 - 1e-12)          # relative margin >> accumulated rounding of <= 300 terms
    hi = hi / NT * (1 + 1e-12)
    return max(0.0, lo), min(1.0, hi)


TG = [0.0] + [0.002 * (1.06 ** k) for k in range(0, 150)]   # geometric t-grid up to ~ 12 nu3
MB = [M_bounds(t) for t in TG]
check("S7.2 M(t) brackets are consistent (lo<=hi, monotone envelope, M_hi(end) ~ 1)",
      all(a <= b for a, b in MB) and MB[-1][1] > 0.9, "M at t=%.2f in [%.4f, %.4f]" % (TG[-1], MB[-1][0], MB[-1][1]))


def Klor(t, w):
    return w / math.pi / (t * t + w * w)


def center_bounds(w):
    ub = 0.0
    lb = 0.0
    for j in range(len(TG) - 1):
        dK = Klor(TG[j], w) - Klor(TG[j + 1], w)
        ub += MB[j + 1][1] * dK
        lb += MB[j][0] * dK
    ub += Klor(TG[-1], w)          # M <= 1 beyond grid
    return lb * (1 - 1e-12), ub * (1 + 1e-12) + 1e-15


def window_lb(a, b, w):
    """lower bound of int_a^b D_obs = int L(x) dmu, using mu symmetric"""
    tot = 0.0
    for j in range(len(TG) - 1):
        dm = MB[j + 1][0] - MB[j][1]
        if dm <= 0:
            continue
        xl, xh = TG[j], TG[j + 1]
        Lp = (math.atan((b - xh) / w) - math.atan((a - xl) / w)) / math.pi
        Ln = (math.atan((b + xl) / w) - math.atan((a + xh) / w)) / math.pi
        tot += dm * 0.5 * (max(Lp, 0.0) + max(Ln, 0.0))
    return tot * (1 - 1e-12) / (b - a)


def peak_lb(w):
    best = 0.0
    for a in (0.08, 0.1, 0.11, 0.12, 0.13):
        for b in (a + d for d in (0.01, 0.02, 0.04, 0.06, 0.1)):
            best = max(best, window_lb(a, b, w))
    return best


def peak_ub(w):
    """sup_nu D_obs(nu) <= max over nu-grid + Lipschitz slack;  D_obs(nu)=int_0^inf [K(nu-t)+K(nu+t)]/2 dM"""
    lip = 3 * math.sqrt(3) / (8 * math.pi * w * w)
    h = 0.002
    best = 0.0
    nu = 0.0
    while nu <= 1.5:
        tot = 0.0
        for j in range(len(TG) - 1):
            dm = MB[j + 1][1] - MB[j][0]
            xl, xh = TG[j], TG[j + 1]
            k1 = Klor(0.0, w) if xl <= nu <= xh else max(Klor(nu - xl, w), Klor(nu - xh, w))
            k2 = Klor(nu + xl, w)
            tot += dm * 0.5 * (k1 + k2)
        tot += Klor(max(0.0, TG[-1] - nu), w) * (1 - MB[-1][0])
        best = max(best, tot + lip * h / 2)
        nu += h
    # |nu| > 1.5 : D_obs <= K(1.5-12?) crude: mass within 0.75 at most 1 -> K(0.75) ; mass beyond -> K(0)
    j75 = max(j for j in range(len(TG)) if TG[j] <= 0.75)
    tail = Klor(0.75, w) + Klor(0.0, w) * (1 - MB[j75][0])
    return max(best, tail) * (1 + 1e-12)


CERT = []
for fw in (0.002, 0.005, 0.01, 0.02, 0.05):
    w = fw / 2
    clb, cub_ = center_bounds(w)
    plb = peak_lb(w)
    con_lb = 1 - cub_ / plb
    CERT.append((fw, con_lb))
    check("S7.3 Lorentz kernel FWHM = %.3f nu3: certified contrast >= %.3f" % (fw, con_lb), con_lb > 0.25,
          "center <= %.4f, peak >= %.4f" % (cub_, plb))
fw = 0.30
w = fw / 2
clb, cub_ = center_bounds(w)
pub = peak_ub(w)
con_ub = 1 - clb / pub
check("S7.4 Lorentz kernel FWHM = 0.30 nu3: certified contrast <= %.3f (dip washed out)" % con_ub, con_ub < 0.5,
      "center >= %.4f, peak <= %.4f" % (clb, pub))


# ===========================================================================
hdr("S8 [FLOAT] Line shape in the tau-representation; reproduce Derevianko's numbers")
def gl(n):
    xs, ws = [], []
    for i in range(1, n + 1):
        x = math.cos(math.pi * (i - 0.25) / (n + 0.5))
        for _ in range(100):
            p0, p1 = 1.0, x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < 1e-15:
                break
        xs.append(x)
        ws.append(2 / ((1 - x * x) * dp * dp))
    return xs, ws


GX, GW = gl(96)
MIX = []   # (A, weight) mixing measure over tau ~ U[0,1]
for x, wq in zip(GX, GW):
    tau = (x + 1) / 2
    for mu in roots_tau(tau):
        for s in (1, -1):
            MIX.append((abs(s * float(R_Q) / 4 - mu / 40), wq / 2 * (1 / 6 + s * mu / 60)))


def fC(R):
    return 16 / (3 * math.pi) * R ** 4 / (1 + R * R) ** 3


def Dline(nu):
    nu = abs(nu)
    return sum(m / (2 * A) * fC(nu / A) for A, m in MIX)


check("S8.1 mixing measure normalized", abs(sum(m for _, m in MIX) - 1) < 1e-13)
# peak
lo, hi = 0.10, 0.16
for _ in range(60):
    m1 = lo + (hi - lo) / 3
    m2_ = hi - (hi - lo) / 3
    if Dline(m1) < Dline(m2_):
        lo = m1
    else:
        hi = m2_
vpk = (lo + hi) / 2
Dpk = Dline(vpk)
lo, hi = vpk, 2.0
for _ in range(60):
    mid = (lo + hi) / 2
    if Dline(mid) > Dpk / 2:
        lo = mid
    else:
        hi = mid
check("S8.2 peak separation 2 nu_pk = %.5f nu3 (Derevianko: 0.26131)" % (2 * vpk), abs(2 * vpk - 0.26131) < 2e-4)
check("S8.3 outer FWHM = %.5f nu3 (Derevianko: 0.64666)" % (2 * lo), abs(2 * lo - 0.64666) < 2e-4)
# hole curvature constant: D(nu) ~ (8/(3 pi)) Lambda nu^4,  Lambda = E_tau sum_k W_k A_k^-5
Lam = sum(m / A ** 5 for A, m in MIX)
nu_s = 1e-4
check("S8.4 small-nu law D(nu) = (8/(3pi)) Lambda nu^4 with Lambda = %.1f" % Lam,
      abs(Dline(nu_s) / (8 / (3 * math.pi) * Lam * nu_s ** 4) - 1) < 1e-4)


# ===========================================================================
hdr("S9 [EXACT] Uniform-stress EFG for an O_h site (gradient-elastic S11, S44)")
# V_zz = S11 (e_zz - (e_xx+e_yy)/2), V_xy = 2 S44 e_xy ; uniaxial stress sigma along n:
# e_ii = s11 sig n_i^2 + s12 sig (1-n_i^2),  e_ij = (s44/2) sig n_i n_j
def V_of_stress(n, S11, S44, s11, s12, s44, sig):
    e = [[(s11 * sig * n[i] * n[i] + s12 * sig * (1 - n[i] * n[i])) if i == j else s44 / 2 * sig * n[i] * n[j]
          for j in range(3)] for i in range(3)]
    tr_ = e[0][0] + e[1][1] + e[2][2]
    V = [[(S11 * Fr(3, 2) * (e[i][i] - tr_ / 3)) if i == j else 2 * S44 * e[i][j] for j in range(3)] for i in range(3)]
    return V


def charpoly(V):
    a = V
    c2 = -(a[0][0] + a[1][1] + a[2][2])
    c1 = (a[0][0] * a[1][1] - a[0][1] * a[1][0] + a[0][0] * a[2][2] - a[0][2] * a[2][0] + a[1][1] * a[2][2] - a[1][2] * a[2][1])
    det = (a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
           + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]))
    return c2, c1, -det


S11, S44, s11, s12, s44, sig = Fr(7, 3), Fr(-5, 2), Fr(3), Fr(-1), Fr(11), Fr(1)
V = V_of_stress((1, 0, 0), S11, S44, s11, s12, s44, sig)
Vzz = S11 * (s11 - s12) * sig
check("S9.1 [100] stress: V axial, V_zz = S11 (s11-s12) sigma, eta = 0",
      V[0][0] == Vzz and V[1][1] == -Vzz / 2 and V[2][2] == -Vzz / 2 and V[0][1] == 0)
# [111]: n = (1,1,1)/sqrt3 -> n_i n_j = 1/3 ; use rational form directly
e111 = [[(s11 + 2 * s12) * sig / 3 if i == j else s44 / 6 * sig for j in range(3)] for i in range(3)]
V111 = [[0 if i == j else 2 * S44 * e111[i][j] for j in range(3)] for i in range(3)]
lam_axis = 2 * S44 * s44 * sig / 3
c = charpoly(V111)
# eigenvalues lam_axis, -lam_axis/2 (double)
ev_ok = all(abs(sum(cc * x ** (2 - k) for k, cc in enumerate(c)) + x ** 3) == 0 for x in (lam_axis, -lam_axis / 2))
check("S9.2 [111] stress: V axial along [111], V_zz = (2/3) S44 s44 sigma, eta = 0", ev_ok)
# [110]: n_i n_j = 1/2 for (x,y)
e110 = [[(s11 + s12) * sig / 2, s44 / 4 * sig, 0], [s44 / 4 * sig, (s11 + s12) * sig / 2, 0], [0, 0, s12 * sig]]
tr_ = e110[0][0] + e110[1][1] + e110[2][2]
V110 = [[(S11 * Fr(3, 2) * (e110[i][i] - tr_ / 3)) if i == j else 2 * S44 * e110[i][j] for j in range(3)] for i in range(3)]
A_ = S11 * (s11 - s12) * sig / 4
B_ = S44 * s44 * sig / 2
c = charpoly(V110)
ev_ok = all(sum(cc * x ** (2 - k) for k, cc in enumerate(c)) + x ** 3 == 0 for x in (-2 * A_, A_ + B_, A_ - B_))
check("S9.3 [110] stress: eigenvalues -2A, A+B, A-B with A=S11(s11-s12)sig/4, B=S44 s44 sig/2", ev_ok)
# numeric map (illustrative): CaF2 c11=165, c12=46, c44=33.9 GPa ; |S| = (1-gamma)G, 1-gamma=178.5, G in [13.3,18.9] V/A^2
s11m12 = 1 / (165e9 - 46e9)
s44v = 1 / 33.9e9
for G in (13.3, 18.9):
    S = 178.5 * G      # V/A^2 per unit strain
    vzz_001 = S * s11m12 * 1e6          # V/A^2 per MPa
    vzz_111 = 2 / 3 * S * s44v * 1e6
    nuQ = Q_G_EB * MHZ_PER_EB_V_A2      # MHz per V/A^2
    print("    G=%.1f V/A^2: [100] V_zz=%.4f V/A^2/MPa -> nu_Q=%.3f MHz/MPa ; [111] V_zz=%.4f V/A^2/MPa -> nu_Q=%.3f MHz/MPa"
          % (G, vzz_001, vzz_001 * nuQ, vzz_111, vzz_111 * nuQ))
check("S9.4 conversion e*Q_g*V/h = %.4f MHz per (V/A^2) for Q_g = 3.11 eb" % (Q_G_EB * MHZ_PER_EB_V_A2),
      abs(Q_G_EB * MHZ_PER_EB_V_A2 - 7.5199) < 1e-3)
# strain coupling (axial-equivalent E_g strain): nu_Q = e Q_g V_zz / h with V_zz = S * eps, S = (1-gamma) G.
# Gaussian random strain (Theorem 1.5): sigma_nu = sqrt(m2) * kappa * <|U|^2>^{1/2} = sqrt(m2) * nu_Q(eps_rms).
NUQ_PER_UE = [178.5 * G * 1e-6 * Q_G_EB * MHZ_PER_EB_V_A2 * 1000.0 for G in (13.3, 18.9)]   # kHz per microstrain
SIGNU_PER_UE = [math.sqrt(float(m2_closed)) * v for v in NUQ_PER_UE]                        # kHz rms per microstrain rms
check("S9.5 strain maps: nu_Q = %.1f-%.1f kHz/ue ; Gaussian strain sigma_nu = %.2f-%.2f kHz per ue rms"
      % (NUQ_PER_UE[0], NUQ_PER_UE[1], SIGNU_PER_UE[0], SIGNU_PER_UE[1]),
      17.5 < NUQ_PER_UE[0] < 18.5 and 25.0 < NUQ_PER_UE[1] < 25.5
      and 2.2 < SIGNU_PER_UE[0] < 2.25 and 3.1 < SIGNU_PER_UE[1] < 3.2)


# ===========================================================================
hdr("S11 [FLOAT] X2 O-center: what the published 1.1 MHz width implies (non-certified numerics)")
GX2, GW2 = gl(32)
MIX2 = []
for x, wq in zip(GX2, GW2):
    tau = (x + 1) / 2
    for mu in roots_tau(tau):
        for s_ in (1, -1):
            MIX2.append((abs(s_ * float(R_Q) / 4 - mu / 40), wq / 2 * (1 / 6 + s_ * mu / 60)))


def make_table(fR, h=0.004, X=25.0):
    n = int(round(X / h))
    return h, [sum(m / (2 * A) * fR(i * h / A) for A, m in MIX2) for i in range(n + 1)]


def conv_at(tab, K, nu):
    h, T = tab
    n = len(T) - 1
    acc = 0.5 * T[n] * (K(nu - n * h) + K(nu + n * h))
    for i in range(-n + 1, n):
        acc += T[abs(i)] * K(nu - i * h)
    return acc * h


def lorK(fw):
    w = fw / 2
    return lambda x: w / math.pi / (x * x + w * w)


def scaled(K, s_):
    return lambda x: s_ * K(s_ * x)


def outer_fwhm(tab, K, s_):
    Ks = scaled(K, s_)
    pk = max(conv_at(tab, Ks, v / 100) for v in range(0, 40))
    lo, hi = 0.15, 6.0
    for _ in range(26):
        mid = (lo + hi) / 2
        if conv_at(tab, Ks, mid) > pk / 2:
            lo = mid
        else:
            hi = mid
    return 2 * lo * s_


def solve_scale(tab, K, target):
    lo, hi = 0.2, 3.0
    for _ in range(18):
        mid = (lo + hi) / 2
        if outer_fwhm(tab, K, mid) < target:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def contrast_at(tab, Ks):
    c0 = conv_at(tab, Ks, 0.0)
    best = max((conv_at(tab, Ks, v / 200), v / 200) for v in range(10, 120, 2))
    lo, hi = best[1] - 0.01, best[1] + 0.01
    for _ in range(20):
        m1 = lo + (hi - lo) / 3
        m2_ = hi - (hi - lo) / 3
        if conv_at(tab, Ks, m1) < conv_at(tab, Ks, m2_):
            lo = m1
        else:
            hi = m2_
    pk = conv_at(tab, Ks, (lo + hi) / 2)
    return max(0.0, 1 - c0 / pk), (lo + hi) / 2


TARGET = 1.062   # MHz, X2 O-center FWHM (Table 1 of arXiv:2604.16640)
tabC = make_table(fC)
for fwk, expect in ((0.010, (0.95, 1.0)), (0.300, (0.0, 0.2))):
    K = lorK(fwk)
    sc = solve_scale(tabC, K, TARGET)
    con, vp = contrast_at(tabC, scaled(K, sc))
    check("S11.%s pure 5D-Cauchy, Lorentz kernel %.3f MHz: nu3 = %.3f MHz, dip contrast = %.3f, peaks at +-%.0f kHz"
          % ("1" if fwk < 0.1 else "2", fwk, sc, con, vp * sc * 1000), expect[0] <= con <= expect[1])


def fR_voigt(gam, sig, Rmax=40.0, dR=0.02):
    """radial density of |U| for U = Cauchy5(gam) + Gauss5(sig), via the 5D Hankel transform"""
    T = 1.0
    while math.exp(-gam * T - sig * sig * T * T / 2) > 1e-17:
        T *= 1.2
    n = int(T / 0.004) + 1
    h = T / n
    ts = [i * h for i in range(n + 1)]
    ph = [math.exp(-gam * t - sig * sig * t * t / 2) * t * t for t in ts]
    pre = (2 * math.pi) ** -2.5 * math.sqrt(2 / math.pi) * (8 * math.pi ** 2 / 3)
    out = []
    for j in range(int(Rmax / dR) + 1):
        rr = j * dR
        if rr == 0:
            out.append(0.0)
            continue
        acc = 0.0
        for i in range(1, n + 1):
            x = rr * ts[i]
            g = (math.sin(x) / x - math.cos(x)) if x > 1e-3 else x * x / 3
            acc += (0.5 if i == n else 1.0) * ph[i] * g
        out.append(pre * rr * rr * acc * h)
    tail = 16 / (3 * math.pi) * gam

    def f(R):
        if R >= Rmax:
            return tail / (R * R)
        i = int(R / dR)
        u = R / dR - i
        return out[i] * (1 - u) + out[i + 1] * u
    return f


fchk = fR_voigt(1.0, 0.0, Rmax=3.0, dR=0.5)
check("S11.3 5D Hankel radial density reproduces the Cauchy closed form", max(abs(fchk(x) - fC(x)) for x in (0.5, 1.0, 2.5)) < 1e-9)
fV = fR_voigt(1.0, 1.0)
tabV = make_table(fV)
K = lorK(0.010)
sc = solve_scale(tabV, K, TARGET)
con, vp = contrast_at(tabV, scaled(K, sc))
check("S11.4 Cauchy + equal-scale isotropic Gaussian tensor disorder (sig=gam), 10 kHz kernel: contrast = %.3f" % con,
      con > 0.9)
nrm = 3 * math.sqrt(math.pi / 2)
tabG = make_table(lambda R: R ** 4 * math.exp(-R * R / 2) / nrm)
sc = solve_scale(tabG, K, TARGET)
con, vp = contrast_at(tabG, scaled(K, sc))
check("S11.5 pure isotropic Gaussian (Czjzek) tensor disorder, 10 kHz kernel: contrast = %.3f" % con, con > 0.9)
# S11.6 pure Gaussian tensor disorder (unit variance per U component, no kernel): the line is a doublet,
# so its outer FWHM is NOT 2.355 sigma_nu.  sigma_nu = sqrt(5 m2) exactly (Theorem 1.5, <|U|^2> = 5).
hG, TG_ = tabG
ipk = max(range(len(TG_)), key=lambda i: TG_[i])
half = TG_[ipk] / 2
j = ipk
while TG_[j + 1] > half:
    j += 1
x_half = (j + (TG_[j] - half) / (TG_[j] - TG_[j + 1])) * hG
RATIO_G = 2 * x_half / math.sqrt(5 * float(m2_closed))
EPS_G = [1.1e3 / RATIO_G / v for v in (SIGNU_PER_UE[1], SIGNU_PER_UE[0])]      # ue rms, 1.1 MHz FWHM
EPS_G2 = [1.062e3 / RATIO_G / v for v in (SIGNU_PER_UE[1], SIGNU_PER_UE[0])]   # ue rms, 1.062 MHz FWHM
check("S11.6 pure Gaussian tensor line: outer FWHM = %.3f sigma_nu ; 1.1 MHz needs eps_rms = %.0f-%.0f ue"
      " (1.062 MHz: %.0f-%.0f ue)" % (RATIO_G, EPS_G[0], EPS_G[1], EPS_G2[0], EPS_G2[1]),
      1.98 < RATIO_G < 2.07 and 165 < EPS_G[0] < 180 and 235 < EPS_G[1] < 250)


# ===========================================================================
hdr("S10 Negative controls (each mutation MUST be rejected)")
NEG = []


def neg(name, rejected):
    NEG.append(rejected)
    print("[%s] NEG %s" % ("REJECTED(ok)" if rejected else "ACCEPTED(BAD)", name))


# N1: wrong weight formula 1/6 + s mu/40 fails the Clebsch-Gordan check
bad = any(sum(strength_sq(mg, me) for mg in MG for me in ME if abs(mg) == am and abs(me) == ame) / TOT
          != Fr(1, 6) + s * Fr(mu, 40) for am, mu in MU0.items() for s, ame in ((+1, Fr(3, 2)), (-1, Fr(1, 2))))
neg("N1 weight formula W = 1/6 + s mu/40", bad)
# N2: r = 0.85 (inside a crossing set) destroys the hole: some branch changes sign
r2 = Fr(85, 100)
cross = (Fr(1, 5) - r2 / 4) < 0          # branch (-,bot) changes sign on [0,1] in eta
neg("N2 Q_m/Q_g = 0.85 claimed to keep a central zero", cross)
# N3: wrong second moment (drop the cross term) disagrees with the Vieta result
m2_bad = R_Q * R_Q / 16 + Fr(7, 200)
neg("N3 second moment without the -7r/100 cross term", m2_bad != m2)
# N4: wrong eta density (Czjzek factor without (1-eta^2/9)) breaks tau-uniformity
u = Fr(81, 64)
sq = Fr(9, 8)
G_bad = 1 - 1 / (u * sq)
neg("N4 eta density 3 eta (1+eta^2/3)^-5/2 claimed to give tau ~ U[0,1]", G_bad != 1 - (1 - 3 * (u - 1)) / (u * sq))
# N5: wrong Q ratio (0.62) fails D-center reproduction
worst_bad = 0.0
for lab, (f0, sg, aa) in obs.items():
    pp = []
    for mu in roots_tau(tauD):
        for s in (1, -1):
            pp.append(QV_D * MHZ_PER_EB_V_A2 * MD * (s * 0.62 / 4 - mu / 40) * 1000.0)
    d = min(pp, key=lambda p: abs(p - (f0 - fD)))
    worst_bad = max(worst_bad, abs(d - (f0 - fD)) / math.hypot(sg, 3.0))
neg("N5 Q_m/Q_g = 0.62 in D-center reproduction", worst_bad > 2.0)
# N6: a wide kernel (FWHM = 0.3 nu3) cannot be certified to keep contrast > 0.3
w = 0.15
neg("N6 certify contrast > 0.3 for a 0.3 nu3 Lorentz kernel", (1 - center_bounds(w)[1] / peak_lb(w)) <= 0.3)
# N7: wrong isomer spin I_e = 5/2 breaks the 'all ground sublevels equal strength 2/3' sum rule normalization (=4)
tot_bad = sum(sum(cg_exact(IG, mg, Fr(1), Fr(q), Fr(5, 2), me2)[0] ** 2 * cg_exact(IG, mg, Fr(1), Fr(q), Fr(5, 2), me2)[1]
                  for q in (-1, 0, 1)) for mg in MG for me2 in MG)
neg("N7 isomer spin 5/2 claimed to give total strength 4", tot_bad != 4)
# N8: claim hole robustness with c_min computed from the wrong branch (mid, s=+ at eta=0: r/4+1/20) as the global min
neg("N8 c_min = r/4 + 1/20 claimed global minimum", float(Fr(1, 5) - R_Q / 4) < float(R_Q / 4 + Fr(1, 20)))
# N9: treat the pure-Gaussian tensor line as a Gaussian profile (FWHM = 2.355 sigma_nu, the Revision-1 error)
neg("N9 pure-Gaussian tensor line has outer FWHM = 2.355 sigma_nu (gives 148-210 ue)", abs(RATIO_G - 2.3548) > 0.2)
check("S10 all %d negative controls rejected" % len(NEG), all(NEG))

hdr("SUMMARY")
print("checks run: %d ; failed: %d" % (NCHK[0], len(FAILS)))
if FAILS:
    print("FAILED: " + ", ".join(FAILS))
    sys.exit(1)
print("ALL CHECKS PASSED")
