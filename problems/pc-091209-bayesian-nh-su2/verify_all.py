#!/usr/bin/env python3
"""Exact / certified verifier for OP-0036: R_phys = R_NH for two Bell pairs.

Python 3 standard library only.  Single-threaded.  No floating point is used in
any decision.  Two kinds of arithmetic occur:
  * Poly : exact polynomials over Q.  Radicals and i are generators with an
           exact rewriting rule (r2^2 = 2, I^2 = -1, ...).
  * Iv   : intervals with rational end points, always rounded outward.
Exit status 0 means that every check and every negative control passed.
"""
import sys
from fractions import Fraction as Q
from itertools import product
from math import isqrt

COUNT = 0


def check(name, ok):
    global COUNT
    if not ok:
        print("FAIL  " + name)
        sys.exit(1)
    COUNT += 1
    print("ok    " + name)


# --------------------------------------------------------------------------
# exact polynomials
# --------------------------------------------------------------------------
class Poly:
    RULES = {}                       # var -> Poly equal to var^2
    __slots__ = ("d",)

    def __init__(self, d=None):
        self.d = d if d is not None else {}

    @staticmethod
    def of(x):
        if isinstance(x, Poly):
            return x
        x = Q(x)
        return Poly({(): x}) if x else Poly()

    def __add__(self, o):
        o = Poly.of(o)
        d = dict(self.d)
        for m, c in o.d.items():
            s = d.get(m, 0) + c
            if s:
                d[m] = s
            else:
                d.pop(m, None)
        return Poly(d)
    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -c for m, c in self.d.items()})

    def __sub__(self, o):
        return self + (-Poly.of(o))

    def __rsub__(self, o):
        return Poly.of(o) - self

    def __mul__(self, o):
        o = Poly.of(o)
        d, todo = {}, []
        for m1, c1 in self.d.items():
            for m2, c2 in o.d.items():
                e = dict(m1)
                for v, k in m2:
                    e[v] = e.get(v, 0) + k
                bad = next((v for v in e if v in Poly.RULES and e[v] > 1), None)
                if bad is None:
                    m = tuple(sorted(e.items()))
                    d[m] = d.get(m, 0) + c1 * c2
                else:
                    e[bad] -= 2
                    if not e[bad]:
                        del e[bad]
                    todo.append((bad, tuple(sorted(e.items())), c1 * c2))
        r = Poly({m: c for m, c in d.items() if c})
        for v, m, c in todo:
            r = r + Poly({m: c}) * Poly.RULES[v]
        return r
    __rmul__ = __mul__

    def __truediv__(self, k):
        return self * (1 / Q(k))

    def zero(self):
        return not self.d

    def __eq__(self, o):
        return (self - o).zero()
    __hash__ = None


def V(n):
    return Poly({((n, 1),): Q(1)})


def psum(it):
    r = Poly()
    for x in it:
        r = r + x
    return r


r2, r3, r5, I = V("r2"), V("r3"), V("r5"), V("I")
nu, fa, Fb = V("nu"), V("fa"), V("Fb")
Poly.RULES = {
    "r2": Poly.of(2), "r3": Poly.of(3), "r5": Poly.of(5), "I": Poly.of(-1),
    "nu": (5 - r5) / 10,             # nu = 1/sqrt(1+G^2), G golden ratio
    "Fb": (1 - fa * fa) / 3,         # normalisation f_a^2 + 3 F_b^2 = 1
}
r6 = r2 * r3


def dot(x, y):
    return psum(a * b for a, b in zip(x, y))


def cross(x, y):
    return [x[1]*y[2]-x[2]*y[1], x[2]*y[0]-x[0]*y[2], x[0]*y[1]-x[1]*y[0]]


def frob(S, T):
    return psum(S[i][j] * T[i][j] for i in range(3) for j in range(3))


D3 = [[Q(int(i == j)) for j in range(3)] for i in range(3)]

# --------------------------------------------------------------------------
print("== 1. The channel state in the real (magic) basis ==")
s0 = [[1, 0], [0, 1]]
sx = [[0, 1], [1, 0]]
sy = [[0, -I], [I, 0]]
sz = [[1, 0], [0, -1]]


def col(U):
    """(1 x U)|Phi> as a 4-vector, index 2*retained + sent."""
    return [Poly.of(U[s][a]) * r2 / 2 for a in range(2) for s in range(2)]


def conj(p):
    return Poly({m: (-c if dict(m).get("I") else c) for m, c in p.d.items()})


E = [col(s0)] + [[-I * z for z in col(S)] for S in (sx, sy, sz)]
check("E_0=|Phi>, E_j=-i(1 x sigma_j)|Phi> is an orthonormal basis",
      all(psum(conj(E[a][k]) * E[b][k] for k in range(4)) == int(a == b)
          for a in range(4) for b in range(4)))
c, s = V("c"), V("s")
n = [V("n0"), V("n1"), V("n2")]
U = [[c * s0[i][j] - I * s * (n[0]*sx[i][j] + n[1]*sy[i][j] + n[2]*sz[i][j])
      for j in range(2)] for i in range(2)]
vv = [c] + [s * x for x in n]
lhsU = col(U)
check("(1 x U)|Phi> = c E_0 + s n.E  with U = c - i s n.sigma",
      all(lhsU[k] == psum(vv[a] * E[a][k] for a in range(4)) for k in range(4)))
# depolarised part: (id x [Tr(.) 1/2]) |Phi><Phi| = 1/4
Phi = col(s0)
ok = True
for a, t, a2, t2 in product(range(2), repeat=4):
    red = psum(Phi[2*a+k] * Phi[2*a2+k] for k in range(2))
    ok &= (red * Q(int(t == t2), 2) == Q(int(a == a2 and t == t2), 4))
check("(id x Tr(.)1/2)|Phi><Phi| = 1/4, so one pair is |v><v|/2 + 1/8", ok)

# --------------------------------------------------------------------------
print("== 2. Prior moments A, B_i as quadratic forms on all 16 dimensions ==")
X = [[V("X%d%d" % (i, j)) for j in range(4)] for i in range(4)]
a = X[0][0]
u = [X[0][i] + X[i][0] for i in (1, 2, 3)]
p = [X[0][i] - X[i][0] for i in (1, 2, 3)]
q = [X[2][3] - X[3][2], X[3][1] - X[1][3], X[1][2] - X[2][1]]
S = [[(X[i][j] + X[j][i]) / 2 for j in (1, 2, 3)] for i in (1, 2, 3)]
tau = S[0][0] + S[1][1] + S[2][2]
d = [[S[i][j] - tau * D3[i][j] / 3 for j in range(3)] for i in range(3)]
norm2 = psum(X[i][j] * X[i][j] for i in range(4) for j in range(4))
check("|X|^2 = a^2 + tau^2/3 + |u|^2/2 + |d|^2 + |p|^2/2 + |q|^2/2",
      norm2 == a*a + tau*tau/3 + dot(u, u)/2 + frob(d, d) + dot(p, p)/2 + dot(q, q)/2)


def dblfact(k):
    return 1 if k <= 0 else k * dblfact(k - 2)


def sphere(e):
    """Average of n0^e0 n1^e1 n2^e2 over the unit sphere."""
    if any(k % 2 for k in e):
        return Q(0)
    return Q(dblfact(e[0]-1) * dblfact(e[1]-1) * dblfact(e[2]-1), dblfact(sum(e) + 1))


def average(P, axis=None):
    """Prior average.  Radial moments <c^i s^j> become symbols m_ij, and
    <phi c^i s^j> become symbols g_ij (when multiplied by theta_axis)."""
    out = Poly()
    for m, co in P.d.items():
        e = dict(m)
        i, j = e.pop("c", 0), e.pop("s", 0)
        k = [e.pop("n%d" % r, 0) for r in range(3)]
        if axis is not None:
            k[axis] += 1
        w = sphere(k)
        if w:
            sym = V(("m" if axis is None else "g") + "%d%d" % (i, j)) if (i + j or axis is not None) else Poly.of(1)
            out = out + Poly({tuple(sorted(e.items())): co * w}) * sym
    return out


w2, w1, w0 = V("w2"), V("w1"), V("w0")      # eta^2, eta(1-eta)/4, (1-eta)^2/16
two = psum(vv[i] * vv[j] * X[i][j] for i in range(4) for j in range(4))
two = two * two
one = psum(z * z for z in [psum(vv[i]*X[i][j] for i in range(4)) for j in range(4)]
           + [psum(X[i][j]*vv[j] for j in range(4)) for i in range(4)])
rho = w2 * two + w1 * one + w0 * norm2      # <X| rho_theta |X>
half = {"w2": Q(1, 4), "w1": Q(1, 16), "w0": Q(1, 64)}
check("weights at eta=1/2: trace of rho = 1",
      half["w2"] + 8 * half["w1"] + 16 * half["w0"] == 1)

m40, m22, m04, m20, m02 = (V(z) for z in ("m40", "m22", "m04", "m20", "m02"))
g11, g31, g13 = V("g11"), V("g31"), V("g13")
MOM = {
    "Aaa": w2*m40 + 2*w1*m20 + w0,
    "Aab": w2*m22/3,
    "Abb": w2*m04/9 + 2*w1*m02/9 + w0/3,
    "av": 2*w2*m22/3 + w1*(m20 + m02/3) + w0,
    "ad": 2*w2*m04/15 + 2*w1*m02/3 + w0,
    "ap": w1*(m20 + m02/3) + w0,
    "aq": 2*w1*m02/3 + w0,
    "ba": w2*g31/3 + w1*g11/3,
    "bb": w2*g13/9 + w1*g11/9,
    "bd": 2*w2*g13/15 + w1*g11/3,
    "bq": w1*g11/3,
}


def Aform(C, a, tau, u, d, p, q):
    return (C["Aaa"]*a*a + 2*C["Aab"]*a*tau + C["Abb"]*tau*tau + C["av"]*dot(u, u)/2
            + C["ad"]*frob(d, d) + C["ap"]*dot(p, p)/2 + C["aq"]*dot(q, q)/2)


def Bform(C, t, a, tau, u, d, p, q, sign=1):
    dt = [dot(d[i], t) for i in range(3)]
    return (2*dot(t, u)*(C["ba"]*a + C["bb"]*tau) + 2*C["bd"]*dot(u, dt)
            + sign*C["bq"]*dot(t, cross(p, q)))


check("<X|A|X> equals the block formula (all 16 dimensions)",
      average(rho) == Aform(MOM, a, tau, u, d, p, q))
Bs = [average(rho, ax) for ax in range(3)]
unit = lambda ax: [Q(int(k == ax)) for k in range(3)]
SIGN = next((sg for sg in (1, -1)
             if Bs[0] == Bform(MOM, unit(0), a, tau, u, d, p, q, sg)), None)
check("<X|B_i|X> equals the block formula for i=x,y,z (sign of p,q coupling: %s)" % SIGN,
      SIGN is not None and all(Bs[ax] == Bform(MOM, unit(ax), a, tau, u, d, p, q, SIGN)
                               for ax in range(3)))
check("NEGATIVE CONTROL: the opposite p,q sign is rejected",
      not Bs[0] == Bform(MOM, unit(0), a, tau, u, d, p, q, -SIGN))

# --------------------------------------------------------------------------
print("== 3. Radial integrals ==")
x, sn, cs = V("x"), V("S"), V("C")


def ddx(P, k):
    """d/dx of a polynomial in x, S=sin(kx), C=cos(kx)."""
    out = Poly()
    for m, co in P.d.items():
        e = dict(m)
        for v, dv in (("x", Poly.of(1)), ("S", k * cs), ("C", -k * sn)):
            if e.get(v):
                f = dict(e)
                f[v] -= 1
                if not f[v]:
                    del f[v]
                out = out + Poly({tuple(sorted(f.items())): co * e[v]}) * dv
    return out


ok = True
for k in (2, 4):
    F1 = x*x*sn/k + 2*x*cs/k**2 - 2*sn/k**3
    F2 = -x*x*x*cs/k + 3*x*x*sn/k**2 + 6*x*cs/k**3 - 6*sn/k**4
    ok &= ddx(F1, k) == x*x*cs and ddx(F2, k) == x*x*x*sn
check("antiderivatives of x^2 cos(kx) and x^3 sin(kx), k=2,4", ok)


def radial(P, inv=lambda z: 1 / z):
    """Moments for the uniform ball of radius R = P/4 where P = pi.
    sin2R=1, cos2R=0, sin4R=0, cos4R=-1."""
    R = P / 4
    n3 = 3 * inv(R * R * R)
    C2 = n3 * (R * R / 2 - Q(1, 4))
    C4 = -n3 * R / 8
    S2 = n3 * (3 * R * R / 4 - Q(3, 8))
    S4 = n3 * (R * R * R / 4 - 3 * R / 32)
    return {"m20": (1 + C2)/2, "m02": (1 - C2)/2, "m40": (3 + 4*C2 + C4)/8,
            "m04": (3 - 4*C2 + C4)/8, "m22": (1 - C4)/8,
            "g11": S2/2, "g31": S2/4 + S4/8, "g13": S2/4 - S4/8}


Poly.RULES["cc"] = 1 - V("ss")*V("ss")               # cos^2 = 1 - sin^2
cc, ss = V("cc"), V("ss")
C2, S2 = cc*cc - ss*ss, 2*cc*ss
C4, S4 = C2*C2 - S2*S2, 2*C2*S2
check("power-reduction formulas hold modulo cos^2+sin^2=1",
      cc*cc == (1+C2)/2 and ss*ss == (1-C2)/2
      and cc*cc*cc*cc == (3+4*C2+C4)/8 and ss*ss*ss*ss == (3-4*C2+C4)/8
      and cc*cc*ss*ss == (1-C4)/8 and cc*ss == S2/2
      and cc*cc*cc*ss == S2/4 + S4/8 and cc*ss*ss*ss == S2/4 - S4/8)

# --------------------------------------------------------------------------
print("== 4. The sum-of-squares identity ==")
t = [V("t0"), V("t1"), V("t2")]
lam, mu, kap, pa, pb, rr = (V(z) for z in ("lam", "mu", "kap", "pa", "pb", "rr"))


def squares(C, lam, mu, kap, pa, pb, rr, t, a, tau, u, d, p, q, sign):
    """List of (weight(s), vector) such that the form is a sum of squares.
    Returned as list of polynomials (each a nonnegative term) and the list of
    raw linear expressions that must vanish on the measurement support."""
    dt = [dot(d[i], t) for i in range(3)]
    tu = [[(t[i]*u[j] + t[j]*u[i])/2 - dot(t, u)*D3[i][j]/3 for j in range(3)] for i in range(3)]
    e0 = pa*a + pb*tau - dot(t, u)/6
    e2 = [[2*kap*d[i][j] - tu[i][j] for j in range(3)] for i in range(3)]
    e1 = cross(t, u)
    va = [t[i]*a - pa*u[i] for i in range(3)]
    vb = [t[i]*tau - 3*pb*u[i] for i in range(3)]
    vd = [dt[i] - Q(5, 3)*kap*u[i] for i in range(3)]
    # Sym([t]_x d)
    td = [cross(t, [d[0][j], d[1][j], d[2][j]]) for j in range(3)]   # td[j][i]
    ed = [[(td[j][i] + td[i][j])/2 for j in range(3)] for i in range(3)]
    tp, tq = dot(t, p), dot(t, q)
    wq = [z - sign*rr*y for z, y in zip(cross(t, p), q)]
    wp = [z + sign*rr*y for z, y in zip(cross(t, q), p)]
    Z1 = 2*C["av"] - 5*mu
    terms = [6*lam*e0*e0, Q(5, 2)*mu*frob(e2, e2), Z1*dot(e1, e1)/4,
             C["Aaa"]*dot(va, va) + 2*C["Aab"]*dot(va, vb) + C["Abb"]*dot(vb, vb),
             Q(3, 2)*C["ad"]*dot(vd, vd), C["ad"]*frob(ed, ed),
             C["ap"]*tp*tp/2, C["aq"]*tq*tq/2,
             C["ap"]*dot(wq, wq)/2, C["aq"]*dot(wp, wp)/2]
    flat = [e0, tp, tq] + e1 + va + vb + vd + wq + wp
    flat += [z for r in e2 for z in r] + [z for r in ed for z in r]
    return terms, flat


def Yform(C, lam, mu, kap, pa, pb, rr, a, tau, u, d, p, q):
    return (6*lam*(pa*a + pb*tau)*(pa*a + pb*tau) + 10*mu*kap*kap*frob(d, d)
            + dot(u, u)*(C["Aaa"]*pa*pa + 6*C["Aab"]*pa*pb + 9*C["Abb"]*pb*pb
                         + Q(25, 6)*C["ad"]*kap*kap)
            + rr*rr*(C["aq"]*dot(p, p) + C["ap"]*dot(q, q))/2)


# free parameters; the stationarity relations define b's and a_v
FREE = {k: V(k) for k in ("Aaa", "Aab", "Abb", "ad", "ap", "aq")}
FREE["av"] = (lam + 10*mu)/3
FREE["ba"] = ((FREE["Aaa"] + lam)*pa + 3*FREE["Aab"]*pb)/2
FREE["bb"] = ((3*FREE["Abb"] + lam)*pb + FREE["Aab"]*pa)/2
FREE["bd"] = (10*mu*kap + 5*FREE["ad"]*kap)/4
FREE["bq"] = rr*(FREE["ap"] + FREE["aq"])/2
terms, _ = squares(FREE, lam, mu, kap, pa, pb, rr, t, a, tau, u, d, p, q, SIGN)
target = (dot(t, t)*Aform(FREE, a, tau, u, d, p, q)
          - 2*Bform(FREE, t, a, tau, u, d, p, q, SIGN)
          + Yform(FREE, lam, mu, kap, pa, pb, rr, a, tau, u, d, p, q))
check("|t|^2 A - 2 t.B + Y = sum of squares (identity in t, X, all parameters)",
      target == psum(terms))
check("NEGATIVE CONTROL: dropping the |t x u|^2 term breaks the identity",
      not target == psum(terms[:2] + terms[3:]))
badC = dict(FREE)
badC["bd"] = FREE["bd"] * Q(1001, 1000)
check("NEGATIVE CONTROL: a 0.1% change of b_d breaks the identity",
      not (dot(t, t)*Aform(badC, a, tau, u, d, p, q)
           - 2*Bform(badC, t, a, tau, u, d, p, q, SIGN)
           + Yform(badC, lam, mu, kap, pa, pb, rr, a, tau, u, d, p, q)) == psum(terms))
# trace of Y = sum of Y over an orthonormal basis of R^16
trY = Poly()
Yall = Yform(FREE, lam, mu, kap, pa, pb, rr, a, tau, u, d, p, q)
for m, co in Yall.d.items():
    xs = [(v, k) for v, k in m if v[0] == "X"]
    if len(xs) == 1 and xs[0][1] == 2:
        trY = trY + Poly({tuple(z for z in m if z[0][0] != "X"): co})


def traceY(C, lam, mu, kap, pa, pb, rr):
    return (6*lam*(pa*pa + 3*pb*pb) + 50*mu*kap*kap
            + 6*(C["Aaa"]*pa*pa + 6*C["Aab"]*pa*pb + 9*C["Abb"]*pb*pb)
            + 25*C["ad"]*kap*kap + 3*rr*rr*(C["ap"] + C["aq"]))


check("closed formula for Tr Y", trY == traceY(FREE, lam, mu, kap, pa, pb, rr))

# --------------------------------------------------------------------------
print("== 5. The 17-outcome POVM ==")
G = (1 + r5)/2
ico = []
for s1, s2_ in product((1, -1), repeat=2):
    base = [Poly(), s1*nu, s2_*nu*G]
    for sh in range(3):
        ico.append([base[(i - sh) % 3] for i in range(3)])
tet = [[z*r3/3 for z in v] for v in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))]
check("12 icosahedron and 4 tetrahedron directions are unit vectors",
      len(ico) == 12 and all(dot(v, v) == 1 for v in ico + tet))


def design(dirs, deg):
    for e in product(range(deg + 1), repeat=3):
        if 0 < sum(e) <= deg:
            acc = Poly()
            for v in dirs:
                z = Poly.of(1)
                for i in range(3):
                    for _ in range(e[i]):
                        z = z * v[i]
                acc = acc + z
            if not acc / len(dirs) == sphere(e):
                return False
    return True


octa = [[Poly.of(sg*int(i == k)) for i in range(3)] for k in range(3) for sg in (1, -1)]
check("icosahedron is a spherical 5-design; tetrahedron is a 2-design",
      design(ico, 5) and design(tet, 2))
check("NEGATIVE CONTROL: octahedron is not a 4-design", not design(octa, 4))


def psi(v):
    """Components (a,tau,u,d) of psi_n = f_a E00 + F_b sum Eii + sqrt3 v_n + sqrt5 d_n."""
    return (fa, 3*Fb, [r6*z for z in v],
            [[r5*r6/2*(v[i]*v[j] - D3[i][j]/3) for j in range(3)] for i in range(3)])


def overlap(v):                                   # <psi_n | X>
    A0, T0, U0, D0 = psi(v)
    return A0*a + T0*tau/3 + dot(U0, u)/2 + frob(D0, d)


def antiseed(v):                                  # <X| S_n |X>
    pq = cross(v, q)
    pn = dot(p, v)
    w = [p[i] - pn*v[i] - SIGN*pq[i] for i in range(3)]
    return dot(w, w)/4


def povm(dirs):
    z = a*a + tau*tau/3 - (fa*a + Fb*tau)*(fa*a + Fb*tau)         # t = 0
    z = z + psum(overlap(v)*overlap(v) for v in dirs)/len(dirs)   # t = r0 n
    return z + psum(Q(3, 4)*antiseed(v) for v in tet)             # t = r1 n


check("1+12+4 outcomes sum to the identity on all 16 dimensions", povm(ico) == norm2)
check("NEGATIVE CONTROL: octahedral directions do not give a POVM", not povm(octa) == norm2)

# complementary slackness: every square vanishes on the support
Z3, Z33 = [Poly()]*3, [[Poly()]*3]*3
sf = r5*kap*r6/6                       # r0/sqrt6, r0 = sqrt5*kap
okz = True
for v in ico:
    A0, T0, U0, D0 = psi(v)
    _, fl = squares(FREE, lam, mu, kap, sf*fa, sf*Fb, rr, [r5*kap*z for z in v],
                    A0, T0, U0, D0, Z3, Z3, SIGN)
    okz &= all(z.zero() for z in fl)
check("all squares vanish at (t,psi)=(r0 n, psi_n), 12 directions", okz)
h = [V("h0"), V("h1"), V("h2")]
okz = True
for v in tet:
    P0 = [h[i] - dot(h, v)*v[i] for i in range(3)]              # any p orthogonal to n
    Q0 = [SIGN*z for z in cross(v, P0)]
    _, fl = squares(FREE, lam, mu, kap, pa, pb, rr, [rr*z for z in v],
                    Poly(), Poly(), Z3, Z33, P0, Q0, SIGN)
    okz &= all(z.zero() for z in fl)
    # S_n is the projector on the span of (p, +-n x p): it fixes these vectors
    w = [P0[i] - SIGN*cross(v, Q0)[i] for i in range(3)]
    okz &= dot(w, w)/4 == dot(P0, P0)/2 + dot(Q0, Q0)/2
check("all squares vanish on the antisymmetric seeds, 4 directions", okz)
_, fl = squares(FREE, lam, mu, kap, sf*fa, sf*Fb, rr, Z3, 3*Fb, -3*fa, Z3, Z33, Z3, Z3, SIGN)
check("all squares vanish at t=0 on the vector orthogonal to f", all(z.zero() for z in fl))
_, fl = squares(FREE, lam, mu, kap, sf*fa, sf*Fb, rr, [2*r5*kap*z for z in ico[0]],
                *psi(ico[0]), Z3, Z3, SIGN)
check("NEGATIVE CONTROL: the doubled radius 2 r0 is not on the support",
      not all(z.zero() for z in fl))

# direct physical risk of the POVM with free f, r0, r1
GEN = {k: V(k) for k in MOM}
r0v, r1v = V("r0"), V("r1")
risk = Poly()
for v in ico:
    comp = psi(v) + (Z3, Z3)
    risk = risk + (r0v*r0v*Aform(GEN, *comp) - 2*r0v*Bform(GEN, v, *comp, SIGN))/12
for v in tet:
    ax = [[Q(int(i == k)) for i in range(3)] for k in range(3)]
    for e in ax:                                   # sum of P-projected axes = projector trace
        P0 = [e[i] - v[i]*dot(e, v) for i in range(3)]
        Q0 = [SIGN*z for z in cross(v, P0)]
        comp = (Poly(), Poly(), Z3, Z33, P0, Q0)
        risk = risk + Q(3, 4)*(r1v*r1v*Aform(GEN, *comp) - 2*r1v*Bform(GEN, v, *comp, SIGN))


def DN(C, fa, Fb, q6, q5):
    D = (C["Aaa"]*fa*fa + 6*C["Aab"]*fa*Fb + 9*C["Abb"]*Fb*Fb + 3*C["av"] + 5*C["ad"])
    N = 2*q6*(C["ba"]*fa + 3*C["bb"]*Fb) + 4*q5*C["bd"]
    return D, N


D, N = DN(GEN, fa, Fb, r6, r5)
check("POVM cost = r0^2 D - 2 r0 N + 3 r1^2 (ap+aq) - 12 r1 bq",
      risk == r0v*r0v*D - 2*r0v*N + 3*r1v*r1v*(GEN["ap"] + GEN["aq"]) - 12*r1v*GEN["bq"])


# --------------------------------------------------------------------------
print("== 6. Certified numbers ==")
BITS = 400


def down(z):
    return Q((z.numerator << BITS) // z.denominator, 1 << BITS)


def up(z):
    return -down(-z)


class Iv:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        hi = lo if hi is None else hi
        self.lo, self.hi = down(Q(lo)), up(Q(hi))

    @staticmethod
    def of(z):
        return z if isinstance(z, Iv) else Iv(z)

    def __add__(self, o):
        o = Iv.of(o)
        return Iv(self.lo + o.lo, self.hi + o.hi)
    __radd__ = __add__

    def __neg__(self):
        return Iv(-self.hi, -self.lo)

    def __sub__(self, o):
        return self + (-Iv.of(o))

    def __rsub__(self, o):
        return Iv.of(o) - self

    def __mul__(self, o):
        o = Iv.of(o)
        z = [self.lo*o.lo, self.lo*o.hi, self.hi*o.lo, self.hi*o.hi]
        return Iv(min(z), max(z))
    __rmul__ = __mul__

    def __truediv__(self, o):
        o = Iv.of(o)
        if o.lo <= 0 <= o.hi:
            raise ZeroDivisionError("interval contains zero")
        return self * Iv(1/o.hi, 1/o.lo)

    def __rtruediv__(self, o):
        return Iv.of(o) / self

    def pos(self):
        return self.lo > 0

    def neg(self):
        return self.hi < 0


def isq(k):
    z = isqrt(k << (2*BITS))
    return Iv(Q(z, 1 << BITS), Q(z + 1, 1 << BITS))


def atan_inv(k, terms=400):
    acc = sum(Q((-1)**j, (2*j + 1) * k**(2*j + 1)) for j in range(terms))
    err = Q(1, (2*terms + 1) * k**(2*terms + 1))
    return Iv(acc - err, acc + err)


PI = 16*atan_inv(5) - 4*atan_inv(239)


def dec(iv, k=30):
    """Leading decimals shared by both interval end points."""
    z = (iv.lo * 10**k).__floor__()
    assert z == (iv.hi * 10**k).__floor__(), "digits not certified"
    sg = "-" if z < 0 else ""
    z = abs(z)
    return "%s%d.%0*d" % (sg, z // 10**k, k, z % 10**k)


check("pi enclosure 3.14159265358979323846..., width < 1e-100",
      PI.lo > Q(314159265358979323846, 10**20) and PI.hi < Q(314159265358979323847, 10**20)
      and PI.hi - PI.lo < Q(1, 10**100))
RAD = radial(PI)


def coeffs(w):
    env = dict(RAD)
    env.update({k: Iv.of(z) for k, z in w.items()})
    out = {}
    for name, P in MOM.items():
        acc = Iv(0)
        for m, co in P.d.items():
            z = Iv(co)
            for v, k in m:
                for _ in range(k):
                    z = z * env[v]
            acc = acc + z
        out[name] = acc
    return out


def dual(C, k):
    """Dual parameters as functions of kappa."""
    mu = 2*C["bd"]/(5*k) - C["ad"]/2
    lam = 3*C["av"] - 10*mu
    M11, M12, M21, M22 = C["Aaa"] + lam, 3*C["Aab"], C["Aab"], 3*C["Abb"] + lam
    det = M11*M22 - M12*M21
    pa = (2*C["ba"]*M22 - 2*C["bb"]*M12)/det
    pb = (2*C["bb"]*M11 - 2*C["ba"]*M21)/det
    rr = 2*C["bq"]/(C["ap"] + C["aq"])
    return lam, mu, pa, pb, rr


def Gfun(C, k):
    _, _, pa, pb, _ = dual(C, k)
    return 6*(pa*pa + 3*pb*pb) - 5*k*k


def positive(C, k):
    lam, mu, pa, pb, rr = dual(C, k)
    return {"lambda": lam, "mu": mu, "2av-5mu": 2*C["av"] - 5*mu, "Aaa": C["Aaa"],
            "Aaa*Abb-Aab^2": C["Aaa"]*C["Abb"] - C["Aab"]*C["Aab"],
            "ad": C["ad"], "ap": C["ap"], "aq": C["aq"]}


def root(C, lo, hi, steps=260):
    lo, hi = Q(lo), Q(hi)
    slo = Gfun(C, Iv(lo))
    shi = Gfun(C, Iv(hi))
    assert (slo.pos() and shi.neg()) or (slo.neg() and shi.pos())
    for _ in range(steps):
        mid = (lo + hi)/2
        g = Gfun(C, Iv(mid))
        if not (g.pos() or g.neg()):
            break
        if g.pos() == slo.pos():
            lo = mid
        else:
            hi = mid
    return Iv(lo, hi)


C = coeffs(half)
tr = C["Aaa"] + 3*C["Abb"] + 3*C["av"] + 5*C["ad"] + 3*C["ap"] + 3*C["aq"]
check("Tr A encloses 1", tr.lo <= 1 <= tr.hi and tr.hi - tr.lo < Q(1, 10**90))
K0 = Iv(Q(1258, 10000), Q(1259, 10000))
gl, gh = Gfun(C, Iv(K0.lo)), Gfun(C, Iv(K0.hi))
check("G changes sign on [0.1258,0.1259]: a root kappa* exists (IVT)",
      (gl.pos() and gh.neg()) or (gl.neg() and gh.pos()))
lamI, muI, paI, pbI, rrI = dual(C, K0)
detI = (C["Aaa"] + lamI)*(3*C["Abb"] + lamI) - 3*C["Aab"]*C["Aab"]
check("G is continuous there: the 2x2 determinant is > 0 on the whole bracket", detI.pos())
pos = positive(C, K0)
check("all SOS weights are > 0 on the whole bracket [0.1258,0.1259]",
      all(z.pos() for z in pos.values()))
for k_, z in pos.items():
    print("        %-14s >= %s" % (k_, dec(Iv(z.lo), 8)))
K = root(C, Q(1258, 10000), Q(1259, 10000))
check("refined bracket for kappa* has width < 1e-60 and a certified sign change",
      K.hi - K.lo < Q(1, 10**60)
      and Gfun(C, Iv(K.lo)).pos() != Gfun(C, Iv(K.hi)).pos()
      and (Gfun(C, Iv(K.lo)).neg() or Gfun(C, Iv(K.hi)).neg()))
lamI, muI, paI, pbI, rrI = dual(C, K)
S5, S6 = isq(5), isq(6)
r0I = S5*K
faI, FbI = S6*paI/r0I, S6*pbI/r0I
check("estimates lie in the ball: 0 < r1 < r0 < pi/4",
      rrI.pos() and (r0I - rrI).pos() and (PI/4 - r0I).pos())
NH = PI*PI/80 - traceY(C, lamI, muI, K, paI, pbI, rrI)/3
D, N = DN(C, faI, FbI, S6, S5)
PHYS = PI*PI/80 + (r0I*r0I*D - 2*r0I*N + 3*rrI*rrI*(C["ap"]+C["aq"]) - 12*rrI*C["bq"])/3
check("lower (NH dual) and upper (POVM) enclosures overlap, both width < 1e-50",
      NH.lo <= PHYS.hi and PHYS.lo <= NH.hi and NH.hi - NH.lo < Q(1, 10**50)
      and PHYS.hi - PHYS.lo < Q(1, 10**50))
for nm, z in (("kappa*", K), ("r0", r0I), ("r1", rrI), ("f_a", faI), ("sqrt3 F_b", isq(3)*FbI),
              ("lambda", lamI), ("mu", muI), ("R_phys=R_NH", NH)):
    print("        %-14s = %s..." % (nm, dec(z)))


# quartic for kappa, exact elimination identity
k_ = V("kap")
Csym = 3*GEN["av"] + 5*GEN["ad"]
L = Csym*k_ - 4*GEN["bd"]                               # kappa*lambda
M11, M22 = GEN["Aaa"]*k_ + L, 3*GEN["Abb"]*k_ + L
Det = M11*M22 - 3*GEN["Aab"]*GEN["Aab"]*k_*k_
Pa = GEN["ba"]*M22 - 3*GEN["bb"]*GEN["Aab"]*k_
Pb = GEN["bb"]*M11 - GEN["ba"]*GEN["Aab"]*k_
# phi_a = 2 kappa Pa/Det and phi_b = 2 kappa Pb/Det solve the linear system
check("phi=2 kappa P/Det solves the stationarity system; quartic is 5 Det^2=24(Pa^2+3Pb^2)",
      M11*Pa + 3*GEN["Aab"]*k_*Pb == GEN["ba"]*Det and
      GEN["Aab"]*k_*Pa + M22*Pb == GEN["bb"]*Det)


def evalP(P, env):
    acc = Iv(0)
    for m, co in P.d.items():
        z = Iv(co)
        for v, k in m:
            for _ in range(k):
                z = z*env[v]
        acc = acc + z
    return acc


quart = 5*Det*Det - 24*(Pa*Pa + 3*Pb*Pb)
deg = max(dict(m).get("kap", 0) for m in quart.d)
env = dict(C)
env["kap"] = K
z = evalP(quart, env)
check("the quartic has degree 4 in kappa and its enclosure at kappa* contains 0",
      deg == 4 and z.lo <= 0 <= z.hi and z.hi - z.lo < Q(1, 10**50))

print("== 7. Root-free two-sided bound (rational dual point, rational POVM) ==")
kr = Q(int(K.lo * 10**15), 10**15)
la, m_, pa_, pb_, r_ = dual(C, Iv(kr))
LOW = PI*PI/80 - traceY(C, la, m_, Iv(kr), pa_, pb_, r_)/3
check("rational kappa gives a strictly feasible dual point",
      all(z.pos() for z in positive(C, Iv(kr)).values()))
# rational point on f_a^2 + 3 F_b^2 = 1 :  f_a=(1-3w^2)/(1+3w^2), F_b=2w/(1+3w^2)
w = FbI / (1 + faI)
w = Q(int(w.lo * 10**15), 10**15)
fr, Fr = (1 - 3*w*w)/(1 + 3*w*w), 2*w/(1 + 3*w*w)
check("rational f is exactly normalised", fr*fr + 3*Fr*Fr == 1)
r0r, r1r = Q(int(r0I.lo*10**15), 10**15), Q(int(rrI.lo*10**15), 10**15)
D, N = DN(C, Iv(fr), Iv(Fr), S6, S5)
UPP = PI*PI/80 + (r0r*r0r*D - 2*r0r*N + 3*r1r*r1r*(C["ap"]+C["aq"]) - 12*r1r*C["bq"])/3
check("LOW <= R_NH <= R_phys <= UPP with UPP - LOW < 1e-28",
      LOW.lo <= UPP.hi and UPP.hi - LOW.lo < Q(1, 10**28))
print("        LOW >= %s" % dec(Iv(LOW.lo), 34))
print("        UPP <= %s" % dec(Iv(UPP.hi + Q(1, 10**34)), 34))
check("NEGATIVE CONTROL: a claimed gap of 1e-6 (or 1e-20) is refuted",
      UPP.hi - LOW.lo < Q(1, 10**20))
D1, N1 = DN(C, Iv(1), Iv(0), S6, S5)
W1 = PI*PI/80 - (N1*N1/D1 + 12*C["bq"]*C["bq"]/(C["ap"]+C["aq"]))/3
check("NEGATIVE CONTROL: the POVM with f=(1,0) is strictly worse by > 1e-4",
      (W1 - UPP - Q(1, 10**4)).pos())
bad = dual(C, Iv(Q(7, 100)))
check("NEGATIVE CONTROL: kappa=0.07 is not dual feasible (lambda < 0)", bad[0].neg())
bad = dual(C, Iv(Q(127, 1000)))
Lb = PI*PI/80 - traceY(C, bad[0], bad[1], Iv(Q(127, 1000)), bad[2], bad[3], bad[4])/3
check("NEGATIVE CONTROL: kappa=0.127 is feasible but gives a strictly smaller bound",
      bad[0].pos() and bad[1].pos() and (LOW - Lb).pos())

print("== 8. Same theorem at other visibilities eta (ball radius pi/4) ==")
for j in range(1, 10):
    eta = Q(j, 10)
    Ce = coeffs({"w2": eta**2, "w1": eta*(1 - eta)/4, "w0": (1 - eta)**2/16})
    # find a bracket for kappa by scanning rational cells
    found = None
    prev = None
    for i in range(1, 1200):
        kk = Q(i, 2000)
        lam_, mu_, *_ = dual(Ce, Iv(kk))
        if lam_.pos() and mu_.pos():
            g = Gfun(Ce, Iv(kk))
            if prev is not None and prev[1].pos() != g.pos() and (g.pos() or g.neg()):
                found = (prev[0], kk)
                break
            prev = (kk, g)
    ok = found is not None
    if ok:
        Ke = root(Ce, *found, steps=120)
        gs = (Gfun(Ce, Iv(Ke.lo)), Gfun(Ce, Iv(Ke.hi)))
        ok = (gs[0].pos() and gs[1].neg()) or (gs[0].neg() and gs[1].pos())
        ok &= all(z.pos() for z in positive(Ce, Ke).values())
        l_, mm, x_, y_, rq = dual(Ce, Ke)
        ok &= (PI/4 - S5*Ke).pos() and (PI/4 - rq).pos()
        ok &= ((Ce["Aaa"] + l_)*(3*Ce["Abb"] + l_) - 3*Ce["Aab"]*Ce["Aab"]).pos()
        val = PI*PI/80 - traceY(Ce, l_, mm, Ke, x_, y_, rq)/3
    check("eta=%s: certificate positive, R_phys=R_NH=%s..." % (eta, dec(val, 15) if ok else "?"), ok)

print("ALL %d CHECKS PASSED: R_phys = R_NH = %s..." % (COUNT, dec(NH, 30)))
