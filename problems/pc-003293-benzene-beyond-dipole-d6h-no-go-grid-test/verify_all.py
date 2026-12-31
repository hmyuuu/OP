#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
verify_all.py -- PC-3293 (PC-003293): selectivity of benzene's beyond-dipole
magneto-optical cross-response beta_xz near 290 eV.

Contributor: Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

Standalone, zero-network, single-threaded, Python-stdlib only.
All algebra is exact (fractions.Fraction and the field Q(sqrt 3)).
All physical numbers are rational intervals with outward rounding.

Run:  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py

Sections
  A  exact D6h group, character table, decompositions, selection rules
  B  exact A2g projection of the plane-wave coupling x^ e^{iky}.p, degrees 0..9,
     against the closed Bessel form (Theorem 1)
  C  flux form factor F(x)=2J1(x)/x as the disk average of e^{iky}
  D  localized-core identities and exact one-centre radial integrals (Prop. 4, 5)
  E  rational-interval numbers: k(omega), h(kR), predicted |dL/L_MD|,
     contrast bounds, comparison with by-eye readings of Bonafe et al. Fig. 6
  F  negative controls: each mutation must make at least one check fail
"""
import sys
from fractions import Fraction as Fr
from math import factorial, comb

# ----------------------------------------------------------------------------
# Mutation switch (negative controls). MUT is a set of active mutation names.
# ----------------------------------------------------------------------------
MUT = set()


def m(name):
    return name in MUT


# ----------------------------------------------------------------------------
# Exact arithmetic in Q(sqrt3)
# ----------------------------------------------------------------------------
class Q3:
    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a = Fr(a)
        self.b = Fr(b)

    def __add__(self, o):
        o = q3(o)
        return Q3(self.a + o.a, self.b + o.b)

    __radd__ = __add__

    def __neg__(self):
        return Q3(-self.a, -self.b)

    def __sub__(self, o):
        return self + (-q3(o))

    def __rsub__(self, o):
        return q3(o) - self

    def __mul__(self, o):
        o = q3(o)
        return Q3(self.a * o.a + 3 * self.b * o.b, self.a * o.b + self.b * o.a)

    __rmul__ = __mul__

    def __eq__(self, o):
        o = q3(o)
        return self.a == o.a and self.b == o.b

    def __hash__(self):
        return hash((self.a, self.b))

    def iszero(self):
        return self.a == 0 and self.b == 0

    def rational(self):
        assert self.b == 0
        return self.a

    def __repr__(self):
        return "Q3(%s,%s)" % (self.a, self.b)


def q3(x):
    return x if isinstance(x, Q3) else Q3(x, 0)


S3H = Q3(0, Fr(1, 2))  # sqrt(3)/2
HALF = Q3(Fr(1, 2), 0)

# ----------------------------------------------------------------------------
# 3x3 matrices over Q3
# ----------------------------------------------------------------------------


def mat(rows):
    return tuple(tuple(q3(x) for x in r) for r in rows)


def mmul(A, B):
    return tuple(tuple(sum((A[i][k] * B[k][j] for k in range(3)), Q3()) for j in range(3)) for i in range(3))


def mT(A):
    return tuple(tuple(A[j][i] for j in range(3)) for i in range(3))


def mkey(A):
    return tuple((x.a, x.b) for r in A for x in r)


def mdet(A):
    a = A
    return (a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
            - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]))


def mtrace(A):
    return A[0][0] + A[1][1] + A[2][2]


def mvec(A, v):
    return tuple(sum((A[i][k] * v[k] for k in range(3)), Q3()) for i in range(3))


I3 = mat([[1, 0, 0], [0, 1, 0], [0, 0, 1]])


def gen_group():
    if m("C4v_group"):
        C = mat([[0, -1, 0], [1, 0, 0], [0, 0, 1]])            # 90 deg (wrong group)
    else:
        C = mat([[HALF, -S3H, 0], [S3H, HALF, 0], [0, 0, 1]])   # 60 deg about z
    C2y = mat([[-1, 0, 0], [0, 1, 0], [0, 0, -1]])             # C2 about y (through C atoms)
    INV = mat([[-1, 0, 0], [0, -1, 0], [0, 0, -1]])
    gens = [C, C2y, INV]
    G = {mkey(I3): I3}
    frontier = [I3]
    while frontier:
        nf = []
        for g in frontier:
            for h in gens:
                p = mmul(g, h)
                k = mkey(p)
                if k not in G:
                    G[k] = p
                    nf.append(p)
        frontier = nf
    return [G[k] for k in sorted(G)]


# Carbon sites (unit radius) in Bonafe's orientation: C atoms on the y axis.
SITES = [(Q3(0), Q3(1), Q3(0)), (S3H, HALF, Q3(0)), (S3H, -HALF, Q3(0)),
         (Q3(0), Q3(-1), Q3(0)), (-S3H, -HALF, Q3(0)), (-S3H, HALF, Q3(0))]


def element_type(g):
    """Return (det, cls) with cls in E,C6,C3,C2,C2p(atoms),C2pp(bonds) for the proper part."""
    d = mdet(g).rational()
    gp = tuple(tuple(x * d for x in r) for r in g)
    tr = mtrace(gp).rational()
    if tr == 3:
        return d, "E"
    if tr == 2:
        return d, "C6"
    if tr == 0:
        return d, "C3"
    assert tr == -1
    if gp[2][2] == 1:
        return d, "C2"
    # in-plane two-fold axis u: u u^T = (gp + I)/2 ; through an atom iff p^T M p = 1
    M = tuple(tuple((gp[i][j] + I3[i][j]) * HALF for j in range(3)) for i in range(3))
    for p in SITES:
        val = sum((p[i] * M[i][j] * p[j] for i in range(3) for j in range(3)), Q3())
        if val == 1:
            return d, "C2p"
    return d, "C2pp"


D6 = {  # classes: E, C6, C3, C2, C2p (through atoms), C2pp (through bond midpoints)
    "A1": {"E": 1, "C6": 1, "C3": 1, "C2": 1, "C2p": 1, "C2pp": 1},
    "A2": {"E": 1, "C6": 1, "C3": 1, "C2": 1, "C2p": -1, "C2pp": -1},
    "B1": {"E": 1, "C6": -1, "C3": 1, "C2": -1, "C2p": 1, "C2pp": -1},
    "B2": {"E": 1, "C6": -1, "C3": 1, "C2": -1, "C2p": -1, "C2pp": 1},
    "E1": {"E": 2, "C6": 1, "C3": -1, "C2": -2, "C2p": 0, "C2pp": 0},
    "E2": {"E": 2, "C6": -1, "C3": -1, "C2": 2, "C2p": 0, "C2pp": 0},
}
IRREPS = [n + p for n in ["A1", "A2", "B1", "B2", "E1", "E2"] for p in ["g", "u"]]


def chi(irrep, g):
    d, c = element_type(g)
    base = D6[irrep[:2]][c]
    if m("char_A1_instead_A2") and irrep == "A2g":
        base = D6["A1"][c]
    return base if irrep[2] == "g" else d * base


def decompose(G, charfun):
    out = {}
    for ir in IRREPS:
        s = sum((chi(ir, g) * charfun(g) for g in G), Fr(0))
        n = s / len(G)
        assert n.denominator == 1, (ir, n)
        if n:
            out[ir] = int(n)
    return out


def fmt_dec(dct):
    return " + ".join(("%d%s" % (v, k) if v != 1 else k) for k, v in sorted(dct.items(), key=lambda t: IRREPS.index(t[0])))


# ----------------------------------------------------------------------------
# Polynomials in x, y (planar fields) with Q3 coefficients
# ----------------------------------------------------------------------------


def padd(P, Q, c=1):
    R = dict(P)
    for k, v in Q.items():
        R[k] = R.get(k, Q3()) + v * c
        if R[k].iszero():
            del R[k]
    return R


def pmul(P, Q):
    R = {}
    for (a, b), v in P.items():
        for (c, d), w in Q.items():
            k = (a + c, b + d)
            R[k] = R.get(k, Q3()) + v * w
    return {k: v for k, v in R.items() if not v.iszero()}


def pscale(P, c):
    return {k: v * c for k, v in P.items() if not (v * c).iszero()}


def ppow(P, n):
    R = {(0, 0): Q3(1)}
    for _ in range(n):
        R = pmul(R, P)
    return R


X = {(1, 0): Q3(1)}
Y = {(0, 1): Q3(1)}
ONE = {(0, 0): Q3(1)}


def psubst(P, lx, ly):
    """P(x', y') with x' = lx (poly), y' = ly (poly)."""
    R = {}
    deg = max([a + b for (a, b) in P] + [0])
    px = [ONE]
    py = [ONE]
    for _ in range(deg):
        px.append(pmul(px[-1], lx))
        py.append(pmul(py[-1], ly))
    for (a, b), v in P.items():
        R = padd(R, pscale(pmul(px[a], py[b]), v))
    return R


def field_act(g, V):
    """(gV)(r) = M V(M^{-1} r), in-plane block; M^{-1} = M^T."""
    Mi = mT(g)
    lx = padd(pscale(X, Mi[0][0]), pscale(Y, Mi[0][1]))
    ly = padd(pscale(X, Mi[1][0]), pscale(Y, Mi[1][1]))
    Vx = psubst(V[0], lx, ly)
    Vy = psubst(V[1], lx, ly)
    return (padd(pscale(Vx, g[0][0]), pscale(Vy, g[0][1])),
            padd(pscale(Vx, g[1][0]), pscale(Vy, g[1][1])))


def project(G, irrep, V):
    acc = ({}, {})
    for g in G:
        c = chi(irrep, g)
        if c == 0:
            continue
        W = field_act(g, V)
        acc = (padd(acc[0], W[0], c), padd(acc[1], W[1], c))
    n = Fr(D6[irrep[:2]]["E"], len(G))   # d_Gamma / |G|
    return (pscale(acc[0], n), pscale(acc[1], n))


def feq(V, W):
    return padd(V[0], W[0], -1) == {} and padd(V[1], W[1], -1) == {}


R2 = padd(pmul(X, X), pmul(Y, Y))


def zpow(n):
    """(x+iy)^n -> (Re, Im) as polynomials."""
    re, im = ONE, {}
    for _ in range(n):
        re, im = padd(pmul(re, X), pmul(im, Y), -1), padd(pmul(re, Y), pmul(im, X))
    return re, im


def bessel_A2g_prediction(n):
    """Degree-n part of the A2g projection of x^ (iky)^n/n!, divided by (ik)^n.
    m=0  : r^{2j}/(2^n j!(j+1)!) (y,-x),                n = 2j+1
    m=+-6: +2|c_j| [ 6 r^{2j} (Im z^5, Re z^5) + 2j r^{2j-2} Re(z^6) (-y,x) ],
           n = 5+2j, c_j = (-1)^j / (2^{6+2j} j! (6+j)!)  (coefficient of x^{6+2j} in J_6;
           the factor i^{1-n} = (-1)^j from (ik)^n-normalisation cancels the sign of c_j)
    (m=+-12 starts at degree 11.)"""
    V = ({}, {})
    if n % 2 == 0:
        return V
    j = (n - 1) // 2
    den = 2 ** n * factorial(j) * factorial(j + 1)
    if m("J1_coeff"):
        den = 2 ** n * factorial(j) * factorial(j)
    c0 = Fr(1, den)
    r2j = ppow(R2, j)
    V = (padd(V[0], pscale(pmul(r2j, Y), c0)), padd(V[1], pscale(pmul(r2j, X), -c0)))
    if n >= 5 and not m("drop_m6"):
        jj = (n - 5) // 2
        # (ik)^n-normalised coefficient: 2 i^{1-n} c_j = 2 (-1)^jj c_j = 2/(2^{6+2jj} jj! (6+jj)!) > 0
        cj = -Fr(1, 2 ** (6 + 2 * jj) * factorial(jj) * factorial(6 + jj))
        re5, im5 = zpow(5)
        re6, _ = zpow(6)
        t1 = (pscale(pmul(ppow(R2, jj), im5), 6), pscale(pmul(ppow(R2, jj), re5), 6))
        V = (padd(V[0], t1[0], -2 * cj), padd(V[1], t1[1], -2 * cj))
        if jj >= 1:
            base = pscale(pmul(ppow(R2, jj - 1), re6), 2 * jj)
            t2 = (pscale(pmul(base, Y), -1), pmul(base, X))
            V = (padd(V[0], t2[0], -2 * cj), padd(V[1], t2[1], -2 * cj))
    return V


# ----------------------------------------------------------------------------
# Rational intervals
# ----------------------------------------------------------------------------
class Iv:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = Fr(lo)
        self.hi = Fr(lo if hi is None else hi)
        assert self.lo <= self.hi

    def __add__(s, o):
        o = iv(o)
        return Iv(s.lo + o.lo, s.hi + o.hi)

    __radd__ = __add__

    def __neg__(s):
        return Iv(-s.hi, -s.lo)

    def __sub__(s, o):
        return s + (-iv(o))

    def __rsub__(s, o):
        return iv(o) - s

    def __mul__(s, o):
        o = iv(o)
        p = [s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi]
        return Iv(min(p), max(p))

    __rmul__ = __mul__

    def inv(s):
        assert s.lo > 0 or s.hi < 0
        return Iv(1 / s.hi, 1 / s.lo)

    def __truediv__(s, o):
        return s * iv(o).inv()

    def __rtruediv__(s, o):
        return iv(o) * s.inv()

    def __pow__(s, n):
        r = Iv(1)
        for _ in range(n):
            r = r * s
        return r


def iv(x):
    return x if isinstance(x, Iv) else Iv(x)


def dstr(q, n, up):
    s = 10 ** n
    num = q.numerator * s
    v = -((-num) // q.denominator) if up else num // q.denominator
    sign = "-" if v < 0 else ""
    v = abs(v)
    return "%s%d.%0*d" % (sign, v // s, n, v % s)


def ivs(I, n=6):
    return "[%s, %s]" % (dstr(I.lo, n, False), dstr(I.hi, n, True))


# ----------------------------------------------------------------------------
# External constants (verified online, see proof.md, section 0)
# ----------------------------------------------------------------------------
def hbarc_eV_A():
    """NIST: hbar c = 197.326 980 4... MeV fm (exact, truncated) = 1973.269 804... eV A"""
    if m("hbarc_typo"):
        return Iv(Fr("1937.269804"), Fr("1937.269805"))
    return Iv(Fr("1973.269804"), Fr("1973.269805"))


A0_A = Iv(Fr("0.529177210462"), Fr("0.529177210626"))  # NIST 2022: 0.529 177 210 544(82) A, +-1 sigma
H_EV_FS = Iv(Fr("4.135667696"), Fr("4.135667697"))     # NIST: h = 4.135 667 696... e-15 eV s (exact, truncated)
R_C_A = Iv(Fr("1.37"), Fr("1.42"))                     # ring radius = C-C bond; 1.399 A (arXiv:2609.16441) inside

# ----------------------------------------------------------------------------
# Checks
# ----------------------------------------------------------------------------
CHECKS = []


def check(fn):
    CHECKS.append(fn)
    return fn


_G_CACHE = {}


def group():
    key = frozenset(x for x in MUT if x in ("C4v_group",))
    if key not in _G_CACHE:
        _G_CACHE[key] = gen_group()
    return _G_CACHE[key]


@check
def A1_group_and_table():
    G = group()
    if len(G) != 24:
        return False, "group order %d (expected 24)" % len(G)
    # orthonormality of the 12 characters
    for a in IRREPS:
        for b in IRREPS:
            s = sum((chi(a, g) * chi(b, g) for g in G), 0)
            if s != (24 if a == b else 0):
                return False, "orthogonality fails for %s,%s" % (a, b)
    return True, "|D6h| = 24; 12 characters orthonormal (complete table)"


@check
def A2_basis_function_labels():
    G = group()
    checks = {
        "z (A2u)": (lambda g: g[2][2].rational(), {"A2u": 1}),
        "(x,y) (E1u)": (lambda g: (g[0][0] + g[1][1]).rational(), {"E1u": 1}),
        "Rz (A2g)": (lambda g: mdet(g).rational() * g[2][2].rational(), {"A2g": 1}),
        "(x2-y2,xy) (E2g)": (lambda g: ((g[0][0] + g[1][1]) * (g[0][0] + g[1][1])
                                        + (g[0][0] * g[0][0] + 2 * g[0][1] * g[1][0] + g[1][1] * g[1][1])).rational() / 2 - 1,
                             {"E2g": 1}),
    }
    out = []
    for name, (cf, exp) in checks.items():
        d = decompose(G, cf)
        if d != exp:
            return False, "%s decomposes as %s" % (name, fmt_dec(d))
        out.append(name)
    return True, "basis labels confirmed: " + ", ".join(out)


def site_rep(local):
    """character of a set of site functions: sum over fixed sites of local(g, p)."""
    def cf(g):
        s = Fr(0)
        for p in SITES:
            gp = mvec(g, p)
            if all((gp[i] - p[i]).iszero() for i in range(3)):
                s += local(g, p)
        return s
    return cf


def tang(p):
    return (-p[1], p[0], Q3(0))


def dot(u, v):
    return sum((u[i] * v[i] for i in range(3)), Q3())


ZHAT = (Q3(0), Q3(0), Q3(1))


def site_reps():
    G = group()
    core = decompose(G, site_rep(lambda g, p: Fr(1)))
    rad = decompose(G, site_rep(lambda g, p: dot(p, mvec(g, p)).rational()))
    tan = decompose(G, site_rep(lambda g, p: dot(tang(p), mvec(g, tang(p))).rational()))
    if m("pi_star_active"):
        piz = decompose(G, site_rep(lambda g, p: abs(dot(ZHAT, mvec(g, ZHAT)).rational())))
    else:
        piz = decompose(G, site_rep(lambda g, p: dot(ZHAT, mvec(g, ZHAT)).rational()))
    return G, core, rad, tan, piz


def mult_in_product(G, target, a, b_dict):
    """multiplicity of target in a (x) (sum b_dict)"""
    s = Fr(0)
    for g in G:
        cb = sum(v * chi(k, g) for k, v in b_dict.items())
        s += chi(target, g) * chi(a, g) * cb
    return s / len(G)


@check
def A3_site_representations():
    G, core, rad, tan, piz = site_reps()
    exp_core = {"A1g": 1, "B1u": 1, "E1u": 1, "E2g": 1}
    exp_tan = {"A2g": 1, "B2u": 1, "E1u": 1, "E2g": 1}
    exp_pi = {"A2u": 1, "B2g": 1, "E1g": 1, "E2u": 1}
    if core != exp_core or rad != exp_core or tan != exp_tan or piz != exp_pi:
        return False, "core=%s rad=%s tan=%s pz=%s" % (fmt_dec(core), fmt_dec(rad), fmt_dec(tan), fmt_dec(piz))
    return True, ("C1s = %s ; radial p_r = %s ; tangential p_t = %s ; p_z(pi) = %s"
                  % (fmt_dec(core), fmt_dec(rad), fmt_dec(tan), fmt_dec(piz)))


@check
def A4_final_state_selection_table():
    G, core, rad, tan, piz = site_reps()
    lz_active = [v for v in IRREPS if mult_in_product(G, "A2g", v, core) > 0]
    x_active = [v for v in IRREPS if mult_in_product(G, "E1u", v, core) > 0]
    sigma = [v for v in IRREPS if v in rad or v in tan]
    pi = [v for v in IRREPS if v in piz]
    lz_sigma = [v for v in sigma if v in lz_active]
    x_sigma = [v for v in sigma if v in x_active]
    ok = (lz_sigma == ["A2g", "B2u", "E1u", "E2g"]
          and x_sigma == ["A1g", "A2g", "B1u", "B2u", "E1u", "E2g"]
          and not any(v in lz_active for v in pi)
          and not any(v in x_active for v in pi)
          and sorted(lz_sigma) == sorted(tan))
    return ok, ("sigma* virtuals reachable from C1s by L_z (A2g states): %s ; by x (E1u): %s ; "
                "pi* (%s) reachable by neither; L_z-dark but x-bright: %s"
                % (lz_sigma, x_sigma, ",".join(pi), [v for v in x_sigma if v not in lz_sigma]))


@check
def A5_no_go_ED_EQ_into_Lz():
    G = group()
    eq = "A2g" if m("EQ_is_A2g") else "E2g"
    a = mult_in_product(G, "A1g", "A2g", {eq: 1})
    b = mult_in_product(G, "A1g", "A2g", {"E1u": 1})
    c = mult_in_product(G, "A1g", "A2g", {"A2g": 1})
    ok = (a == 0 and b == 0 and c == 1)
    return ok, "<L_z(A2g) x Q_xy(E2g)>_A1g = %s ; <L_z x x(E1u)>_A1g = %s ; <L_z x L_z>_A1g = %s" % (a, b, c)


@check
def A6_D2h_subduction():
    G = group()
    sub = [g for g in G if all(g[i][j].iszero() for i in range(3) for j in range(3) if i != j)]
    if len(sub) != 8:
        return False, "D2h subgroup order %d" % len(sub)

    def d2h(g):
        a, b, c = g[0][0].rational(), g[1][1].rational(), g[2][2].rational()
        B1g = a * b if not m("D2h_labels") else a * c
        return {"Ag": 1, "B1g": B1g, "B2g": a * c, "B3g": b * c, "Au": a * b * c, "B1u": c, "B2u": b, "B3u": a}

    def restrict(ir):
        out = {}
        for lab in ["Ag", "B1g", "B2g", "B3g", "Au", "B1u", "B2u", "B3u"]:
            n = sum((chi(ir, g) * d2h(g)[lab] for g in sub), 0) / Fr(8)
            if n:
                out[lab] = n
        return out
    ra, re = restrict("A2g"), restrict("E2g")
    xy_ok = all(d2h(g)["B1g"] == g[0][0].rational() * g[1][1].rational() for g in sub)
    ok = ra == {"B1g": 1} and re == {"Ag": 1, "B1g": 1} and xy_ok
    def f(d):
        return " + ".join(("%s" % k) if v == 1 else ("%s%s" % (v, k)) for k, v in d.items())
    return ok, "A2g -> %s ; E2g -> %s ; so L_z and Q_xy share B1g of D2h" % (f(ra), f(re))


@check
def B1_A2g_projection_vs_Bessel_degrees_0_to_9():
    G = group()
    lines = []
    for n in range(0, 10):
        V = (pscale(ppow(Y, n), Fr(1, factorial(n))), {})
        P = project(G, "A2g", V)
        pred = bessel_A2g_prediction(n)
        if not feq(P, pred):
            return False, "degree %d: projection != Bessel prediction" % n
        lines.append(n)
    # A1g projection vanishes identically (no reflection-even C6-invariant part)
    for n in range(0, 8):
        V = (pscale(ppow(Y, n), Fr(1, factorial(n))), {})
        if not feq(project(G, "A1g", V), ({}, {})):
            return False, "A1g part nonzero at degree %d" % n
    return True, "A2g part of x^ (iky)^n/n! equals the J1 (m=0) + J6 (m=+-6) Bessel form for n=0..9; A1g part = 0"


@check
def B2_degree1_is_exactly_MD_plus_EQ():
    G = group()
    V = (Y, {})                         # x^ y  (coefficient of ik)
    A2 = project(G, "A2g", V)
    E2 = project(G, "E2g", V)
    fac = Fr(1, 2) if not m("MD_factor_1") else Fr(1)
    md = (pscale(Y, fac), pscale(X, -fac))   # (ik)*fac*(y,-x) = -(ik)*fac*L_z field
    eq = (pscale(Y, Fr(1, 2)), pscale(X, Fr(1, 2)))
    lz = (pscale(Y, -1), X)
    ok = feq(A2, md) and feq(E2, eq) and feq((padd(A2[0], E2[0]), padd(A2[1], E2[1])), (Y, {})) and feq(project(G, "A2g", lz), lz)
    return ok, "ik y p_x = -(ik/2) L_z [A2g, = magnetic dipole] + (ik/2)(y p_x + x p_y) [E2g, = electric quadrupole]"


@check
def B3_even_orders_are_ungerade():
    G = group()
    INV = [g for g in G if mdet(g) == -1 and mtrace(g) == -3][0]
    for n in range(0, 8):
        V = (pscale(ppow(Y, n), Fr(1, factorial(n))), {})
        W = field_act(INV, V)
        sign = 1 if n % 2 == 1 else -1
        if not feq(W, (pscale(V[0], sign), {})):
            return False, "parity wrong at n=%d" % n
    return True, "operator x^ y^n p_x is gerade for odd n and ungerade for even n (no A2g part at even n)"


@check
def C1_flux_form_factor():
    # disk average of y^{2j} over radius r: r^{2j} C(2j,j)/(4^j (j+1))  (direct polar integral)
    ok = True
    for j in range(0, 8):
        # integral_0^1 rho^{2j+1} d rho * (1/2pi) int sin^{2j} = 1/(2j+2) * C(2j,j)/4^j, times 2 (area pi)
        avg = Fr(2, 2 * j + 2) * Fr(comb(2 * j, j), 4 ** j)
        if m("disk_moment"):
            avg = Fr(1, 2 * j + 2) * Fr(comb(2 * j, j), 4 ** j)
        series_term = Fr((-1) ** j) * avg / factorial(2 * j)        # (i)^{2j} avg / (2j)!
        Fj = Fr((-1) ** j, 4 ** j * factorial(j) * factorial(j + 1))  # 2J1(x)/x coefficient
        if series_term != Fj:
            ok = False
    return ok, "disk average of e^{iky} over radius r = 2J1(kr)/(kr) = F(kr) (8 series orders exact)"


# ---------------- D: localized core ------------------------------------------
def poly3_mul(P, Q):
    R = {}
    for k1, v in P.items():
        for k2, w in Q.items():
            k = (k1[0] + k2[0], k1[1] + k2[1], k1[2] + k2[2])
            R[k] = R.get(k, Q3()) + v * w
    return {k: v for k, v in R.items() if not v.iszero()}


def poly3_add(P, Q, c=1):
    R = dict(P)
    for k, v in Q.items():
        R[k] = R.get(k, Q3()) + v * c
        if R[k].iszero():
            del R[k]
    return R


def poly3_d(P, ax):
    R = {}
    for k, v in P.items():
        if k[ax] > 0:
            kk = list(k)
            kk[ax] -= 1
            R[tuple(kk)] = R.get(tuple(kk), Q3()) + v * k[ax]
    return {k: v for k, v in R.items() if not v.iszero()}


@check
def D1_Lz_on_offcentre_spherical_orbital():
    # phi = |r - R_a|^{2q}, q=1,2 ; check (x d_y - y d_x) phi = (X d_y - Y d_x) phi
    x = {(1, 0, 0): Q3(1)}
    y = {(0, 1, 0): Q3(1)}
    z = {(0, 0, 1): Q3(1)}
    for p in SITES[:2]:
        X0, Y0 = p[0] * 2, p[1] * 2   # radius 2
        dx = poly3_add(x, {(0, 0, 0): X0}, -1)
        dy = poly3_add(y, {(0, 0, 0): Y0}, -1)
        rho2 = poly3_add(poly3_add(poly3_mul(dx, dx), poly3_mul(dy, dy)), poly3_mul(z, z))
        for q in (1, 2):
            phi = rho2 if q == 1 else poly3_mul(rho2, rho2)
            lhs = poly3_add(poly3_mul(x, poly3_d(phi, 1)), poly3_mul(y, poly3_d(phi, 0)), -1)
            rhs = poly3_add({k: v * X0 for k, v in poly3_d(phi, 1).items()},
                            {k: v * Y0 for k, v in poly3_d(phi, 0).items()}, -1)
            if poly3_add(lhs, rhs, -1) != {}:
                return False, "identity fails"
    return True, "L_z(origin) phi(|r-R_a|) = (R_a x p)_z phi exactly (on-site rho x p phi = 0)"


def sph_avg(a, b, c):
    """<x^a y^b z^c> over the unit sphere."""
    if a % 2 or b % 2 or c % 2:
        return Fr(0)

    def df(n):
        r = 1
        while n > 1:
            r *= n
            n -= 2
        return r
    return Fr(df(a - 1) * df(b - 1) * df(c - 1), df(a + b + c + 1))


def radint(n, s):
    """int_0^inf rho^n e^{-s rho} d rho = n!/s^{n+1}"""
    return Fr(factorial(n)) / Fr(s) ** (n + 1)


def ang_int(mono, rpow, s):
    """int d^3rho  mono(rho_x,rho_y,rho_z) * rho^rpow * e^{-s rho}  / pi  (mono a dict (a,b,c)->coef)"""
    tot = Fr(0)
    for (a, b, c), coef in mono.items():
        d = a + b + c
        tot += coef * sph_avg(a, b, c) * 4 * radint(d + rpow + 2, s)
    return tot


@check
def D2_one_centre_integrals():
    # local frame: r = radial (x), t = tangential (y). s = zeta + beta (common radial factor)
    ok = True
    for s in [Fr(5), Fr(6), Fr(15, 2), Fr(17, 2)]:
        P0 = ang_int({(0, 2, 0): 1}, -1, s)                    # int rho_t (rho_t/rho) e^{-s rho}
        P2 = ang_int({(0, 2, 0): 1}, 1, s)                     # ... * rho^2
        Dd = ang_int({(2, 2, 0): 1}, -1, s)                    # int (rho_r rho_t)(rho_r rho_t/rho) e^{-s rho}
        # s, p_r channels with L_z and rho_r L_z (integrands odd in rho_t) and p_t with rho_r L_z (odd in rho_r)
        Pr = sum(abs(ang_int({mono: 1}, -1, s)) for mono in [(0, 1, 0), (1, 1, 0), (2, 1, 0), (1, 2, 0)])
        expP0 = Fr(8) / s ** 4
        expP2 = Fr(160) / s ** 6
        expD = Fr(32) / s ** 6 if not m("radial_integral") else Fr(16) / s ** 6
        if not (P0 == expP0 and P2 == expP2 and Dd == expD and Pr == 0):
            ok = False
        # p-channel moment and d/p ratio
        if P2 / P0 != Fr(20) / s ** 2 or Dd / P0 != (Fr(4) / s ** 2 if not m("radial_integral") else Fr(2) / s ** 2):
            ok = False
    # STO normalisations: N_p^2 = beta^5/pi for rho_t e^{-beta rho}; N_d^2 = 2 gamma^7/(3 pi) for rho_r rho_t e^{-gamma rho}
    for b in [Fr(1), Fr(3, 2), Fr(2)]:
        npi = b ** 5 if not m("sto_norm") else b ** 3
        if npi * ang_int({(0, 2, 0): 1}, 0, 2 * b) != 1:
            ok = False
        if (2 * b ** 7 / 3) * ang_int({(2, 2, 0): 1}, 0, 2 * b) != 1:
            ok = False
    return ok, ("<p_t|L_z|1s_a> ~ 8pi/s^4 ; <p_t|rho^2 L_z|1s_a>/<p_t|L_z|1s_a> = 20/s^2 ; "
                "<d_rt|rho_r L_z|1s_a>/<p_t|L_z|1s_a> = (4/s^2)(c_d/c_p) ; p_r, s, l>=3 channels give 0")


@check
def D3_core_residual_norms():
    # phi = e^{-zeta rho}; |d_t phi|^2 = zeta^2 (rho_t^2/rho^2) e^{-2 zeta rho}
    ok = True
    for z in [Fr(5), Fr(6)]:
        n0 = z * z * ang_int({(0, 2, 0): 1}, -2, 2 * z)
        n1 = z * z * ang_int({(2, 2, 0): 1}, -2, 2 * z)
        mu = z * z * ang_int({(0, 2, 0): 1}, 0, 2 * z) / n0
        ok &= (n0 == Fr(1, 3) / z) and (n1 == Fr(1, 5) / z ** 3) and (mu == Fr(3) / z ** 2)
    return ok, "||d_t phi||^2 = pi/(3 zeta), ||rho_r d_t phi||^2 = pi/(5 zeta^3), <rho^2>_{d_t phi} = 3/zeta^2"


# ---------------- E: numbers -------------------------------------------------
def kR(omega_eV, RA=R_C_A):
    k = Iv(omega_eV) / hbarc_eV_A()
    return k, k * RA


def h_interval(x):
    """h(x) = 2J1(x)/x - 1 = sum_{j>=1} (-1)^j (x/2)^{2j}/(j!(j+1)!) ; alternating, terms decreasing for 0<x<2."""
    assert x.hi < 2
    t1 = x * x / 8
    t2 = (x ** 4) / 192
    if m("sign_h"):
        return Iv(t1.lo, (t1 + t2).hi)
    lo = -t1.hi
    hi = (-t1 + t2).hi
    return Iv(lo, hi)


@check
def E1_photon_wavevector():
    k283, _ = kR(283)
    ok = abs(Fr("0.144") - (k283.lo + k283.hi) / 2) < Fr("0.001") and abs(k283.hi - Fr("0.1434")) < Fr("0.0001")
    return ok, "k(283 eV) = %s 1/A (arXiv:2609.16441 quotes 0.144)" % ivs(k283, 5)


@check
def E2_form_factor_and_predicted_ratio():
    ok = True
    lines = []
    for w in [270, 278, 290]:
        k, x = kR(w)
        h = h_interval(x)
        ok &= h.hi < 0
        RB = R_C_A / A0_A
        # p-channel factor 1 + 20/(s^2 R^2), s >= 5 (bohr^-1)  -> at most 1 + 20/(25 R^2)
        pf = 1 + Iv(0, (Fr(20) / (25 * RB.lo * RB.lo)))
        rat = Iv(-h.hi, -h.lo) * pf
        lines.append("%d eV: kR=%s h(kR)=%s |dL/L_MD| in %s" % (w, ivs(x, 4), ivs(h, 5), ivs(rat, 4)))
        ok &= rat.hi < Fr("0.0065")
    return ok, " ; ".join(lines)


def p_moment_bound(RBmin):
    """B with <r^4>_w/<r^2>_w <= B R^2 for the positive p-channel weight w = rho_t^2/rho e^{-s rho},
    s >= 5 bohr^-1 (moments decrease with s):  <r^4>/<r^2> <= R^2 + 4<rho_r^2> + 2<rho^2> + <rho^4>/R^2."""
    s = Fr(5)
    P0 = ang_int({(0, 2, 0): 1}, -1, s)
    mr2 = ang_int({(2, 2, 0): 1}, -1, s) / P0
    m2 = ang_int({(0, 2, 0): 1}, 1, s) / P0
    m4 = ang_int({(0, 2, 0): 1}, 3, s) / P0
    return 1 + (4 * mr2 + 2 * m2 + m4 / RBmin ** 2) / RBmin ** 2


def contrast_needed():
    # by-eye readings of Bonafe et al. Fig. 6 (bottom right), stated as generous intervals
    red278, red289 = Iv(3, 5), Iv(14, 17)
    ang278, ang289 = Iv(114, 122), Iv(108, 118)
    Cobs = (red289 / ang289) / (red278 / ang278)
    # omega-scaling of the exact theory: (289/278)^2 from h ~ omega^2, times (289/278)^2 allowance
    # for the unknown omega-power in the plotted normalisation of the two curves
    f = (Iv(289) / 278) ** 4
    RBmin = (R_C_A.lo / A0_A.hi)
    RBmax = (R_C_A.hi / A0_A.lo)
    B = p_moment_bound(RBmin)
    k, _ = kR(289, Iv(R_C_A.hi))
    kb = k * A0_A                                  # bohr^-1
    xb = kb * RBmax
    tau = (xb * xb / 24) * B                       # relative O(k^4) remainder, p channel
    fmax = f * (1 + tau) / (1 - tau)
    q = Cobs.lo / fmax.hi
    dneed = (q - 1) / (q + 1)                      # need (1+d)/(1-d) >= q
    coef = Fr(8) / (25 * RBmin)                    # leading d-channel: delta_d <= 8/(R s^2 lambda), s >= 5
    # O(k^4) d-channel remainder (|rho_r rho_t^2/rho| <= rho^2, r <= R+rho), relative to leading p, times lambda
    s5 = Fr(5)
    num = sum(comb(4, j) * RBmax ** (4 - j) * radint(4 + j, s5) for j in range(5))
    taud = (kb * kb).hi / 24 * Fr(4) * num / (RBmin ** 2 * Fr(8) / s5 ** 4)
    coef_tot = coef + taud
    lam_max = coef_tot / dneed
    return Cobs, fmax, dneed, coef_tot, lam_max, B, tau


@check
def E3_contrast_requires_dominant_onsite_d():
    Cobs, fmax, dneed, coef, lam, B, tau = contrast_needed()
    ok = (Cobs.lo > Fr(5, 2) and fmax.hi < Fr(6, 5) and dneed > Fr(3, 10) and lam < Fr(2, 5)
          and B < Fr(3, 2) and tau.hi < Fr(1, 200))
    return ok, ("observed contrast C >= %s (by eye); <r^4>/<r^2> <= %s R^2; O(k^4) tau <= %s; "
                "exact-theory factor <= %s; needs |delta| >= %s; |delta| <= %s/lambda  =>  lambda <= %s bohr"
                % (dstr(Cobs.lo, 3, False), dstr(B, 4, True), dstr(tau.hi, 5, True), dstr(fmax.hi, 4, True),
                   dstr(dneed, 3, False), dstr(coef, 4, True), dstr(lam, 3, True)))


@check
def E4_time_domain_magnitude():
    obs = Iv(Fr("0.15"), Fr("0.30")) / Iv(Fr("6.5"), Fr("7.0"))   # FMC-MD peak / L_z peak, by eye
    k, x = kR(290)
    RB = R_C_A / A0_A
    pred = (x * x / 8) * (1 + Iv(0, Fr(20) / (25 * RB.lo * RB.lo)))
    factor = obs.lo / pred.hi
    ok = factor > Fr(3)
    return ok, ("by-eye |FMC-MD|/|L_z| at the L_z maximum in %s ; exact D6h core prediction <= %s ; ratio >= %s"
                % (ivs(obs, 4), dstr(pred.hi, 5, True), dstr(factor, 2, False)))


@check
def E5_fourier_resolution_note():
    res = H_EV_FS / Fr("0.2")
    ok = res.lo > 20 and res.hi < 21
    return ok, "2*pi*hbar / (0.2 fs) = %s eV (window shown in Fig. 6 vs. 12 eV peak spacing)" % ivs(res, 2)


# ----------------------------------------------------------------------------
MUTATIONS = [
    ("char_A1_instead_A2", "use the A1g character where A2g is required"),
    ("C4v_group", "replace the C6 generator by a C4 rotation"),
    ("MD_factor_1", "magnetic-dipole term without the factor 1/2"),
    ("J1_coeff", "wrong J1 series denominator 2^n j! j!"),
    ("drop_m6", "omit the m=+-6 Bessel harmonics"),
    ("EQ_is_A2g", "pretend the xy quadrupole is A2g"),
    ("pi_star_active", "treat site p_z functions as sigma_h-even"),
    ("hbarc_typo", "hbar c digits transposed (1937.27 eV A)"),
    ("sign_h", "flux form-factor correction with the wrong sign"),
    ("sto_norm", "wrong 2p STO normalisation beta^3/pi"),
    ("radial_integral", "d-channel radial integral halved"),
    ("disk_moment", "disk average missing its factor 2"),
    ("D2h_labels", "B1g of D2h mislabelled as xz"),
]


def run_all(verbose):
    results = []
    for fn in CHECKS:
        try:
            ok, msg = fn()
        except Exception as e:  # a mutation may break an internal assertion: counts as failure
            ok, msg = False, "exception: %s" % type(e).__name__
        results.append((fn.__name__, ok, msg))
    return results


def main():
    print("PC-3293 verifier: beyond-dipole magneto-optical cross-response of D6h benzene")
    print("exact arithmetic: Fraction, Q(sqrt3); intervals: rational, outward rounded")
    print()
    MUT.clear()
    base = run_all(True)
    allok = True
    for name, ok, msg in base:
        print("[%s] %s" % ("PASS" if ok else "FAIL", name))
        print("       " + msg)
        allok &= ok
    print()
    print("negative controls (each must FAIL at least one check):")
    nctl_ok = True
    ncaught = 0
    for mname, desc in MUTATIONS:
        MUT.clear()
        MUT.add(mname)
        res = run_all(False)
        failed = [n for n, ok, _ in res if not ok]
        caught = len(failed) > 0
        nctl_ok &= caught
        ncaught += 1 if caught else 0
        print("  [%s] %-20s %s -> failing: %s" % ("CAUGHT" if caught else "MISSED", mname, desc,
                                                ", ".join(failed) if failed else "none"))
    MUT.clear()
    print()
    print("checks passed: %d/%d ; negative controls caught: %d/%d"
          % (sum(1 for _, ok, _ in base if ok), len(base), ncaught, len(MUTATIONS)))
    if allok and nctl_ok:
        print("ALL VERIFICATIONS PASSED")
        return 0
    print("VERIFICATION FAILED")
    return 1


if __name__ == "__main__":
    sys.exit(main())
