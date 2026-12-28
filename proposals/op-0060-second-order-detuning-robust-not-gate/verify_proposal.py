#!/usr/bin/env python3
"""Verifier for: Can phase control beat the best known second-order detuning-robust NOT gate?

Python 3 standard library only, single thread, a few seconds.
  python3 -I verify_proposal.py                    default checks, exit 0 if all pass
  python3 -I verify_proposal.py --candidate FILE   screen a proposed faster pulse

PROVED here (rational interval arithmetic, no floating point):
  * the area equation has one root k in (0,1), and T* lies in a printed rational interval;
  * the first-order and identity benchmarks close exactly.
CHECKED in floating point: area formula against direct propagation, noise orders, Pontryagin signs.
NOT decided here: whether T* is the minimum.
Candidate file: JSON {"segments": [[length, amplitude, phase], ...]}, amplitude in [0,1].
"""
import cmath, json, math, sys
from fractions import Fraction as Q

FAILED = []
def check(name, ok, info=""):
    print(("PASS  " if ok else "FAIL  ") + name + (f"  [{info}]" if info else ""))
    if not ok: FAILED.append(name)

# ---------------------------------------------------------------- rational intervals
DEN = 10**40
def down(x): return Q(math.floor(x * DEN), DEN)
def up(x): return Q(math.ceil(x * DEN), DEN)
class I:
    def __init__(s, a, b=None): s.a, s.b = Q(a), Q(a if b is None else b); assert s.a <= s.b
    def __add__(s, o): o = iv(o); return I(down(s.a + o.a), up(s.b + o.b))
    __radd__ = __add__
    def __neg__(s): return I(-s.b, -s.a)
    def __sub__(s, o): return s + (-iv(o))
    def __rsub__(s, o): return iv(o) + (-s)
    def __mul__(s, o):
        o = iv(o); p = [s.a*o.a, s.a*o.b, s.b*o.a, s.b*o.b]; return I(down(min(p)), up(max(p)))
    __rmul__ = __mul__
    def __truediv__(s, o):
        o = iv(o); assert o.a > 0 or o.b < 0
        p = [s.a/o.a, s.a/o.b, s.b/o.a, s.b/o.b]; return I(down(min(p)), up(max(p)))
def iv(x): return x if isinstance(x, I) else I(x)
def isqrt_iv(x):
    assert x.a >= 0
    lo = math.isqrt(math.floor(x.a * DEN * DEN)); hi = math.isqrt(math.ceil(x.b * DEN * DEN)) + 1
    return I(Q(lo, DEN), Q(hi, DEN))
def atan_pt(x):
    """atan of a rational 0 <= x <= 1/2: alternating series, enclosed by two partial sums"""
    assert 0 <= x <= Q(1, 2)
    s, p, n, x2 = I(0), I(x), 0, iv(x) * iv(x)
    while True:
        t = p / (2*n + 1); s = s + t if n % 2 == 0 else s - t
        p = p * x2; n += 1
        if p.b < Q(1, 10**38): return I(s.a - p.b, s.b + p.b)
PI = 16 * atan_pt(Q(1, 5)) - 4 * atan_pt(Q(1, 239))
def atan_iv(x):
    """atan for 0 <= x <= 1 through atan x = 2 atan(x / (1 + sqrt(1 + x^2)))"""
    y = x / (1 + isqrt_iv(1 + x * x)); return 2 * I(atan_pt(y.a).a, atan_pt(y.b).b)
def acos_iv(x):
    """arccos for 0 <= x < 1"""
    return 2 * atan_iv(isqrt_iv((1 - x) / (1 + x)))

def area_eq(k):
    k = iv(k); return (1 - k) * isqrt_iv(4 - (1 + k) * (1 + k)) - k * isqrt_iv(4 - k * k) - PI / 2
def certify():
    lo, hi = Q(3, 100), Q(4, 100)
    if not (area_eq(lo).a > 0 and area_eq(hi).b < 0): return None
    while hi - lo > Q(1, 10**25):
        m = (lo + hi) / 2; v = area_eq(m)
        if v.a > 0: lo = m
        elif v.b < 0: hi = m
        else: break
    k = I(lo, hi); return k, 4 * acos_iv((1 + k) / 2) + 4 * acos_iv(k / 2) + PI

# ---------------------------------------------------------------- floating-point pulse model
# segment = (length, amplitude, phase); H = (amp/2)(cos ph X + sin ph Y) + (delta/2) Z
def mul(A, B): return [[sum(A[i][m]*B[m][j] for m in range(2)) for j in range(2)] for i in range(2)]
def step(l, a, ph, d):
    w = math.hypot(a, d); c = math.cos(w*l/2); s = l/2 if w == 0 else math.sin(w*l/2)/w
    return [[c - 1j*d*s, -1j*a*s*cmath.exp(-1j*ph)], [-1j*a*s*cmath.exp(1j*ph), c + 1j*d*s]]
def prop(seg, d):
    U = [[1, 0], [0, 1]]
    for l, a, ph in seg: U = mul(step(l, a, ph, d), U)
    return U
def cross(a, b): return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])
GL = None
def gauss(n=20):
    out = []
    for i in range(1, n+1):
        x = math.cos(math.pi*(i-.25)/(n+.5))
        for _ in range(50):
            p0, p1 = 1., x
            for m in range(2, n+1): p0, p1 = p1, ((2*m-1)*x*p1-(m-1)*p0)/m
            dp = n*(x*p1-p0)/(x*x-1); x -= p1/dp
        out.append((x, 2/((1-x*x)*dp*dp)))
    return out
def curve(seg):
    """r(T), vector area and final tangent of the error curve r' = U0^+ Z U0 (Gauss quadrature)"""
    global GL
    GL = GL or gauss()
    U = [[1, 0], [0, 1]]; r = (0., 0., 0.); A = [0., 0., 0.]
    def tang(V):
        a, b, c, d = V[0][0], V[0][1], V[1][0], V[1][1]
        p = abs(a)**2 - abs(c)**2; q = a.conjugate()*b - c.conjugate()*d if isinstance(a, complex) else complex(a*b - c*d)
        return (q.real, -q.imag, p)
    def rint(l, a, ph, V, upto):   # integral of the tangent over [0,upto] in this segment
        s = [0., 0., 0.]
        for x, w in GL:
            v = tang(mul(step((x+1)/2*upto, a, ph, 0), V))
            for i in range(3): s[i] += w/2*upto*v[i]
        return s
    for l, a, ph in seg:
        for x, w in GL:
            t = (x+1)/2*l; v = tang(mul(step(t, a, ph, 0), U)); s = rint(l, a, ph, U, t)
            c = cross([r[i]+s[i] for i in range(3)], v)
            for i in range(3): A[i] += w/2*l*c[i]
        s = rint(l, a, ph, U, l); r = tuple(r[i]+s[i] for i in range(3)); U = mul(step(l, a, ph, 0), U)
    return r, A, tang(U)
def err(seg, d):
    """distance of U(d) from U(0), global phase kept"""
    A, B = prop(seg, d), prop(seg, 0); return math.sqrt(sum(abs(A[i][j]-B[i][j])**2 for i in range(2) for j in range(2)))
def is_pi_flip(seg, tol): U = prop(seg, 0); return abs(U[0][0]) < tol and abs(U[1][1]) < tol
def screen(seg, tol=1e-9):
    if not seg or any(l <= 0 or a < 0 or a > 1 or not all(map(math.isfinite, (l, a, p))) for l, a, p in seg):
        return False, "inadmissible segment (need length > 0 and 0 <= amplitude <= 1)"
    r, A, _ = curve(seg); T = sum(s[0] for s in seg)
    res = dict(T=T, closure=max(map(abs, r)), area=max(map(abs, A)), flip=abs(prop(seg, 0)[0][0]))
    return res["closure"] < tol and res["area"] < tol and is_pi_flip(seg, tol), res
def five(k):
    p, q = math.acos((1+k)/2), math.acos(k/2)
    return [(p, 1., math.pi), (p+q, 1., 0.), (2*q+math.pi, 1., math.pi), (p+q, 1., 0.), (p, 1., math.pi)]

# ---------------------------------------------------------------- exact Q(sqrt3) arithmetic for small cases
class S3:
    def __init__(s, a, b=0): s.a, s.b = Q(a), Q(b)
    def __add__(s, o): return S3(s.a+o.a, s.b+o.b)
    def __sub__(s, o): return S3(s.a-o.a, s.b-o.b)
    def __mul__(s, o): return S3(s.a*o.a+3*s.b*o.b, s.a*o.b+s.b*o.a)
    def zero(s): return s.a == 0 and s.b == 0
COS = {0: S3(1), 1: S3(0, Q(1, 2)), 2: S3(Q(1, 2)), 3: S3(0), 4: S3(Q(-1, 2)), 5: S3(0, Q(-1, 2)), 6: S3(-1)}
def cos30(n): n %= 12; return COS[n if n <= 6 else 12-n]
def sin30(n): return cos30(n - 3)
def planar_exact(arcs):
    """arcs = [(sign, n)] unit arcs of angle n*30 deg. Returns end point, heading, and signed area = A0 + pi*A1."""
    h = 0; x = y = S3(0); A0 = S3(0); A1 = Q(0)
    for s, n in arcs:
        sg = S3(s); cx, cy = x - sg*sin30(h), y + sg*cos30(h); h += s*n
        nx, ny = cx + sg*sin30(h), cy - sg*cos30(h)
        A0 = A0 + S3(Q(1, 2))*(cx*(ny - y) - cy*(nx - x)); A1 += Q(s*n, 12); x, y = nx, ny
    return x, y, h % 12, A0, A1

def main():
    print("== A. Certified value of the single-axis benchmark ==")
    cert = certify(); check("area equation changes sign on [0.03, 0.04]", cert is not None)
    k, T = cert
    # both terms of the left side decrease in k on (0,1): derivative signs are explicit, so the root is unique
    check("area equation is positive at k=0 and negative at k=1", area_eq(0).a > 0 and area_eq(1).b < 0)
    print(f"      k  in [{float(k.a):.17f}, {float(k.b):.17f}]\n      T* in [{float(T.a):.15f}, {float(T.b):.15f}], width < {float(T.b-T.a):.1e}")
    check("13.4514573048 < T* < 13.4514573049", Q("13.4514573048") < T.a and T.b < Q("13.4514573049"))
    TP = T / PI; check("T*/pi = 4.28173...", Q("4.28173") < TP.a and TP.b < Q("4.28174"))
    check("2 pi < T*", (2*PI).b < T.a)

    print("== B. The benchmark pulse, independent propagation ==")
    kf = float(k.a); z = five(kf); ok, r = screen(z)
    check("closed curve, zero vector area, pi flip, |drive| <= 1", ok, f"closure {r['closure']:.1e}, area {r['area']:.1e}")
    check("total time equals the certified T*", abs(r["T"] - float(T.a)) < 1e-12)
    e = [err(z, d)/d**3 for d in (4e-2, 2e-2, 1e-2)]
    check("U(delta) - U(0) is cubic in delta", max(e)/min(e) < 1.05 and e[-1] > .1, "error/delta^3 = " + ", ".join(f"{x:.4f}" for x in e))
    published = [1.02542, 3.60288, 9.84858, 12.426, 13.4515]; c = 0; mine = []
    for s in z: c += s[0]; mine.append(c)
    check("switching times equal those printed in PRA 98, 012301", all(abs(a-b) < 6e-5 for a, b in zip(mine, published)))
    check("published two-axis search value 4.28 agrees within its 0.005 time step", abs(float(TP.a) - 4.28) < .005)

    print("== C. Pontryagin conditions for the benchmark (floating point) ==")
    # planar costates: M = c0 + P y - Q x - a (x^2+y^2)/2, H = p.v + M u; solve M=0 at the switches by symmetry Q-form
    pts = []; h = x = y = 0.
    for (l, _, ph) in z:
        s = 1 if ph == 0. else -1; arc = []
        for j in range(401):
            q = h + s*l*j/400; arc.append((s, q, x+(math.sin(q)-math.sin(h))/s, y-(math.cos(q)-math.cos(h))/s))
        pts.append(arc); _, h, x, y = arc[-1]
    # heading starts along +x and the curve is symmetric under y -> -y with reversal, so P = 0
    (x1, y1), (x2, y2) = pts[1][0][2:], pts[2][0][2:]
    a = 1.; q1, q2 = a*(x1*x1+y1*y1)/2, a*(x2*x2+y2*y2)/2; Qm = -(q1-q2)/(x1-x2); c0 = Qm*x1 + q1
    M = lambda X, Y: c0 - Qm*X - a*(X*X+Y*Y)/2
    sgn = 1 if pts[0][200][0]*M(*pts[0][200][2:]) > 0 else -1
    inner = min(sgn*s*M(X, Y) for arc in pts for s, _, X, Y in arc[1:-1])
    check("switching function vanishes at all four switches", max(abs(M(*arc[0][2:])) for arc in pts[1:]) < 1e-12)
    check("drive sign follows the switching function on all five arcs", inner > 0, f"min on interior grid {inner:.1e}")
    H = [sgn*(-a*Y*math.cos(q) + (Qm + a*X)*math.sin(q) + s*M(X, Y)) for arc in pts for s, q, X, Y in arc]
    check("Pontryagin Hamiltonian is constant and positive", max(H)-min(H) < 1e-11 and min(H) > 0, f"H = {H[0]:.6f}")

    print("== D. Small cases, exact in Q(sqrt 3) ==")
    x, y, h, A0, A1 = planar_exact([(-1, 2), (1, 10), (-1, 2)])
    check("first-order NOT pulse of time 7 pi/3 closes exactly and flips", x.zero() and y.zero() and h == 6)
    check("  ... but its signed area is not zero, so it is not second order", not A0.zero() or A1 != 0, f"area = {float(A0.a)+float(A0.b)*3**.5+float(A1)*math.pi:.4f}")
    x, y, h, A0, A1 = planar_exact([(1, 12), (-1, 12)])
    check("two opposite circles, time 4 pi: exact second-order identity", x.zero() and y.zero() and h == 0 and A0.zero() and A1 == 0)

    print("== E. Negative controls (each must be rejected) ==")
    P = math.pi
    check("reject k = 0.04", not screen(five(.04))[0])
    check("reject the first-order 7 pi/3 pulse", not screen([(P/3, 1, P), (5*P/3, 1, 0.), (P/3, 1, P)])[0])
    check("reject a bare pi pulse", not screen([(P, 1, 0.)])[0])
    check("reject the identity 4 pi pulse as a NOT gate", not screen([(2*P, 1, 0.), (2*P, 1, P)])[0])
    check("reject amplitude 1.01 with shorter arcs", not screen([(l/1.01, 1.01, p) for l, _, p in z])[0])
    check("reject one wrong phase", not screen(z[:1] + [(z[1][0], 1., .01)] + z[2:])[0])
    check("reject a uniformly shortened pulse", not screen([(l*.999, a_, p) for l, a_, p in z])[0])
    check("area-equation interval excludes zero at k = 0.0374 and 0.0375", area_eq(Q("0.0374")).a > 0 and area_eq(Q("0.0375")).b < 0)
    rot = [(l, a_, p + .7) for l, a_, p in z]
    check("positive control: common phase offset is accepted", screen(rot)[0])
    print("\nOpen question NOT decided here: whether any admissible pulse has T < T*.")
    print("RESULT:", "ALL CHECKS PASSED" if not FAILED else f"{len(FAILED)} FAILED"); return 1 if FAILED else 0

def candidate(path):
    seg = [tuple(map(float, s)) for s in json.load(open(path))["segments"]]; ok, r = screen(seg); print(r)
    Ts = float(certify()[1].a); better = ok and r["T"] < Ts - 1e-7
    print("numerically second-order robust pi flip:", ok, "| shorter than T*:", better)
    print("This is floating-point screening. A claim also needs an interval or exact existence proof."); return 0 if better else 1
if __name__ == "__main__":
    sys.exit(candidate(sys.argv[2]) if len(sys.argv) == 3 and sys.argv[1] == "--candidate" else main())
