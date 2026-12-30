"""PC-13065. Offline exact certificates. Python standard library only."""
from fractions import Fraction as F
from itertools import permutations
from math import isqrt


class Failed(Exception):
    pass


def need(ok, why):
    if not ok:
        raise Failed(why)


# All polynomial coefficients are integers or fractions, keys are sorted
# monomials. Each variable has a one-character name.
class Poly(dict):
    def __init__(self, x=0):
        if isinstance(x, dict):
            super().__init__((k, v) for k, v in x.items() if v)
        elif isinstance(x, str):
            super().__init__({x: F(1)})
        else:
            super().__init__({"": F(x)} if x else {})

    def __add__(self, x):
        d = dict(self)
        for k, v in Poly(x).items():
            d[k] = d.get(k, 0) + v
        return Poly(d)

    __radd__ = __add__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, x):
        return self + (-x)

    def __rsub__(self, x):
        return -self + x

    def __mul__(self, x):
        d = {}
        for k, v in self.items():
            for j, w in Poly(x).items():
                m = ''.join(sorted(k+j))
                d[m] = d.get(m, 0) + v*w
        return Poly(d)

    __rmul__ = __mul__

    def __pow__(self, n):
        v = Poly(1)
        for _ in range(n):
            v = v*self
        return v

    def coeff(self, key, degree):
        return Poly({k.replace(key, ''): v for k, v in self.items()
                     if k.count(key) == degree})


def portal(bad=""):
    # Units v=1, w=v/f, l and h are squared eigenmasses in these units.
    c, s, w, l, h, z = map(Poly, "cswlhz")
    x = c*z + F(1, 2)*c**2*z**2
    y = s*z + F(1, 2)*w*s**2*z**2
    twice = l*(c*x+s*y)**2 + h*(-s*x+c*y)**2
    k = c**3 + (-1 if bad == "cubic" else 1)*w*s**3
    need(twice.coeff("z", 3) == l*(c**2+s**2)*k, "portal cubic")
    heavy = c*s*(w*s-c)
    if bad == "quartic":
        heavy = c*s*(w*s+c)
    need(4*twice.coeff("z", 4) == l*k**2 + h*heavy**2, "portal quartic")


def rates(bad=""):
    a, b, p, x, y = map(Poly, "abpxy")
    for e in [-1, 1]:
        d = e*(a**2+b**2-p**2)
        # Expand squared chiral amplitudes (one real component).
        u, w = b*x+a*y, a*x+b*y
        q = d*(u**2+w**2)+4*e*a*b*u*w
        L = d*(a**2+b**2)+4*e*a**2*b**2
        N = 2*e*a*b*(2*(a**2+b**2)-p**2)
        if bad == ("top" if e == 1 else "higgs"):
            N = -N
        det = (b**2-a**2)**2*(d**2-4*a**2*b**2)
        if bad == "mass gap":
            det = (b**2+a**2)**2*(d**2-4*a**2*b**2)
        need(L*q == (L*y+N*x)**2 + det*x**2,
             "top completion" if e == 1 else "Higgs completion")


def variance(bad=""):
    # Shift the middle charge to zero and eliminate the middle probability.
    x, z, g, k = map(Poly, "xzgk")
    direct = g**2*x+k**2*z-(g*x-k*z)**2
    extreme = g**2*x*(1-x)+k**2*z*(1-z)
    cross = (-2 if bad == "gap" else 2)*g*k*x*z
    need(direct == extreme+cross, "gap decomposition")
    # A neutral insertion can align the radial derivative at fixed mass.
    n = Poly("n")
    first, second = 1+F(1, 2)*n, -F(1, 2)*n
    need(first+second == Poly(1) and n*first+(n+2)*second == Poly(0),
         "neutral insertion cancellation")


# Gaussian rationals. No built-in complex numbers or floating point.
class Z:
    __slots__ = ("r", "i")

    def __init__(self, r=0, i=0):
        self.r, self.i = F(r), F(i)

    def __eq__(self, x):
        x = asz(x)
        return self.r == x.r and self.i == x.i

    def __add__(self, x):
        x = asz(x)
        return Z(self.r+x.r, self.i+x.i)

    __radd__ = __add__

    def __neg__(self):
        return Z(-self.r, -self.i)

    def __sub__(self, x):
        return self + (-x)

    def __rsub__(self, x):
        return -self + x

    def __mul__(self, x):
        x = asz(x)
        return Z(self.r*x.r-self.i*x.i, self.r*x.i+self.i*x.r)

    __rmul__ = __mul__

    def __truediv__(self, x):
        x = asz(x)
        v = self*x.bar()
        return Z(v.r/x.sq(), v.i/x.sq())

    def bar(self):
        return Z(self.r, -self.i)

    def sq(self):
        return self.r**2+self.i**2


def asz(x):
    return x if isinstance(x, Z) else Z(x)


T = range(3)
pairs = [(0, 1), (0, 2), (1, 2)]


def mat(f):
    return [[asz(f(i, j)) for j in T] for i in T]


def diag(x):
    return mat(lambda i, j: x[i] if i == j else 0)


I = diag([1]*3)


def pin(A):
    return diag([A[i][i] for i in T])


def adj(A):
    return mat(lambda i, j: A[j][i].bar())


def plus(A, B, t=1):
    return mat(lambda i, j: A[i][j]+B[i][j]*t)


def mul(A, B):
    return mat(lambda i, j: sum(A[i][k]*B[k][j] for k in T))


def rotate(U, A):
    return mul(mul(U, A), adj(U))


def off2(A):
    return sum(A[i][j].sq() for i in T for j in T if i != j)


def inverse(A):
    def co(i, j):
        a, b = (i+1) % 3, (i+2) % 3
        c, d = (j+1) % 3, (j+2) % 3
        return A[a][c]*A[b][d]-A[a][d]*A[b][c]
    det = sum(A[0][j]*co(0, j) for j in T)
    return mat(lambda i, j: co(j, i)/det)


def givens(i, j, t):
    t = asz(t)
    G = diag([1]*3)
    G[i][i] = G[j][j] = Z((1-t.sq())/(1+t.sq()))
    G[i][j] = 2*t/(1+t.sq())
    G[j][i] = -G[i][j].bar()
    return G


def ckm():
    phase = Z(200, -129)/Z(200, 129)
    V = mul(givens(1, 2, F(2092416, 10**8)),
            mul(givens(0, 2, phase*F(186601, 10**8)),
                givens(0, 1, F(11396625, 10**8))))
    need(mul(V, adj(V)) == I, "CKM unitarity")
    need((V[0][0]*V[1][1]*V[0][1].bar()*V[1][0].bar()).i > 0,
         "nonzero CP invariant")
    return V


# Input intervals in millionths, transcribed from PDG 2025 Eq. (12.27).
BOX = [[(974190, 974510), (224330, 225690), (3647, 3822)],
       [(224190, 225550), (973330, 973650), (41140, 42620)],
       [(8410, 8770), (40430, 41880), (999084, 999147)]]
FLOORS = (F("0.001705272391"), F("0.052035532291"), F("0.057151349464"))


def box(V, bad=""):
    for i in T:
        for j in T:
            lo, hi = (F(x, 10**6) for x in BOX[i][j])
            need(lo**2 <= V[i][j].sq() <= hi**2, "CKM magnitudes")
            need((i != j and hi < F(23, 100)) or (i == j and lo > F(97, 100)),
                 "box dominance")
    d = [1-F(BOX[i][i][1], 10**6)**2 for i in T]
    need(d[2] < d[0] < d[1], "ordering")
    vals = (min(d), min(d[i]+d[j] for i, j in pairs),
            min(d[i]+4*d[j] for i in T for j in T if i != j))
    claimed = FLOORS if bad != "box" else FLOORS[:2]+(F("0.0572"),)
    need(all(v >= c for v, c in zip(vals, claimed)), "overstated box bound")
    need(vals == claimed and max(vals) < F(1, 2), "uniform bounds")


# q order here is also the chosen mass-row assignment. K is the
# anti-Hermitian Cayley parameter, given in trillionths.
DATA = {
    (0, 0, 1): ([5525, -5535, 10], [(34133, -918), (384430140, -850231511),
                                    (10461058118, 37762)], "0.001763671509026"),
    (2, 1, 0): ([3428249, -5997456, 2598159],
                [(56772481774, -45590676), (-784080887, -839108495),
                 (10602144149, 41997574)], "0.052493903537468"),
    (3, 2, 0): ([5480359, -7638006, 2191945],
                [(56755002215, -64562978), (-591556459, -843294024),
                 (10548534448, -2531783)], "0.057871914886348")
}


def witness(q, bad=""):
    ds, up, _ = DATA[q]
    den = 10**12
    K = diag([Z(0, F(a, den)) for a in ds])
    for (i, j), (a, b) in zip(pairs, up):
        if bad == "stationarity" and (i, j) == (0, 2):
            a += 10**5
        K[i][j] = Z(a, b)/den
        K[j][i] = -K[i][j].bar()
    U = mul(plus(I, K), inverse(plus(I, K, -1)))
    need(mul(U, adj(U)) == I, "Cayley unitarity")
    return U


def global_bound(V, q, bad=""):
    U = witness(q, bad)
    W = mul(adj(V), U)
    A, B = rotate(U, diag(q)), rotate(W, diag(q))
    S = off2(A)+off2(B)
    cap = F(3, 50)
    need(S < cap, "trial upper bound")
    for M in (U, W):
        for i in T:
            need(sum(M[i][j].sq() for j in T if q[i] == q[j]) > F(22, 25),
                 "trial assignment")
    # Other assignments have larger column-impurity lower bounds.
    d = [1-V[i][i].sq() for i in T]
    need(min(V[i][i].sq() for i in T) > F(97, 100)**2, "assignment dominance")
    for p in set(permutations(q)):
        if p == q or (q == (2, 1, 0) and p == (0, 1, 2)):
            continue
        if q == (0, 0, 1):
            lower = d[p.index(1)]
        else:
            lower = d[p.index(q[0])] + q[1]**2*d[p.index(0)]
        need(lower > S, "discarded assignment")
    H = plus(pin(A), rotate(V, pin(B)))
    G = rotate(adj(U), H)
    need(G == adj(G), "Hermitian gradient")
    # G0 retains entire equal-charge blocks. Max off-diagonal row
    # radius in any block of size 2 is bounded by 1/1000.
    radius = F(1, 1000)
    beta = F(9, 5) if bad != "slope" else F(2)
    err2 = F(0)
    for i in T:
        for j in T:
            if q[i] == q[j]:
                if i != j:
                    need(G[i][j].sq() <= radius**2, "block radius")
            else:
                err2 += G[i][j].sq()
                if q[i] > q[j]:
                    need(G[i][i].r-G[j][j].r-2*radius >= beta*(q[i]-q[j]),
                         "block slope")
    need(err2 < F(1, 10**20), "gradient residual")
    gamma = beta-16*cap
    need(gamma == F(21, 25), "positive curvature")
    lo = F(DATA[q][2])
    if bad == "minimum":
        lo += F(1, 10**15)
    need(lo < S-err2/gamma <= S < lo+F(1, 10**15), "global enclosure")
    need(S < F(1, 4), "right spectrum completion")
    return DATA[q][2]


def tomography(V, bad=""):
    # Exact synthetic two-sector data, with a nontrivial CKM phase.
    q = (3, 2, 0)
    U = witness(q)
    c, t = F(399, 401), F(1, 100)
    Y = []
    for Ux, R, r, mass in [
        (U, givens(0, 2, Z(2, -1)/33), (5, 2, 0), (2, 1270, 173000)),
        (mul(adj(V), U), givens(1, 2, Z(1, 3)/29), (4, 3, 3), (5, 95, 4200))
    ]:
        D = diag(mass)
        # Work directly entry by entry in the weak charge basis first.
        M = mul(mul(adj(Ux), D), R)
        def nth(n):
            def coef(i, j):
                e = q[i]+r[j]
                if n == 1:
                    return c+t*e
                return 2*c*t*e+t*t*e*(e-1)
            return mul(mul(Ux, mat(lambda i, j: M[i][j]*coef(i, j))), adj(R))
        G, G2 = nth(1), nth(2)
        if bad == "phase" and not Y:
            G[1][1] += Z(0, 1)
        if bad == "rotation" and not Y:
            G[0][1] += Z(0, 1)
        # Reconstruct scaled generators without using t in the inversion.
        X = mat(lambda i, j: G[i][j]-c*D[i][j])
        need(all(X[i][i].i == 0 for i in T), "diagonal reality")
        m = mass
        O = mat(lambda i, j: (m[j]*X[i][j]-m[i]*X[j][i].bar()) /
                (m[j]**2-m[i]**2) if i != j else 0)
        P = mat(lambda i, j: (m[j]*X[j][i].bar()-m[i]*X[i][j]) /
                (m[j]**2-m[i]**2) if i != j else 0)
        Y.append((D, X, G2, O, P, Ux, R, r))
    diff = plus(mul(V, Y[1][3]), mul(Y[0][3], V), -1)
    C = mat(lambda i, j: diff[i][j]/V[i][j])
    a = [C[i][0]-C[0][0] for i in T]
    b = [-C[0][j] for j in T]
    need(all(C[i][j].i == 0 and C[i][j] == a[i]-b[j] for i in T for j in T),
         "shared left generator")
    for row, (D, X, G2, O, P, Ux, R, r) in zip((a, b), Y):
        A = plus(O, diag(row))
        B = plus(P, diag([X[i][i]/D[i][i]-row[i] for i in T]))
        shift = rotate(U, diag(q))[0][0]*t
        need(plus(A, I, shift) == rotate(Ux, diag([t*v for v in q])) and
             plus(B, I, -shift) == rotate(R, diag([t*v for v in r])), "inverse recovery")
        def L(K):
            return plus(mul(A, K), mul(K, B))
        need(L(D) == X, "linear contacts")
        base = plus(L(X), X, 2*c)
        second = plus(base, X, -t)
        if bad == "contact":
            second = plus(second, X, t)
        need(second == G2, "double contacts")
        need(X[0][1] != 0 and (base[0][1]-G2[0][1])/X[0][1] == t,
             "single contact calibration")
        need(sum(X[i][i]/D[i][i] for i in T) == t*(sum(q)+sum(r)), "trace test")


def decimal_down(x, places):
    n = x*10**places
    k = n.numerator//n.denominator
    return str(k//10**places)+"."+str(k % 10**places).zfill(places)


def atan_bounds(n):
    a = sum(F((-1)**k, (2*k+1)*n**(2*k+1)) for k in range(12))
    return a, a+F(1, 25*n**25)


def sensitivity(bad=""):
    # Outward bounds for pi, sqrt(lambda), and illustrative thresholds.
    al, ah = atan_bounds(5)
    bl, bh = atan_bounds(239)
    pl, ph = 16*al-4*bh, 16*ah-4*bl
    need(F("3.14159265358979") < pl < ph < F("3.14159265358980"), "pi enclosure")
    v, h, heavy = 246, 125, 500
    c, s, t = F(399, 401), F(40, 401), F(1, 100)
    k = c**3+s*s*t
    l = k*k+F(heavy, h)**2*c*c*s*s*(c-t)**2
    need(c*c+s*s == 1 and (k-c**3)/(1-c*c) == t, "portal inversion")
    need(F("0.98521141") < k < F("0.98521142") and F("1.12357118") < l < F("1.12357119"),
         "portal benchmark")
    target = FLOORS[2]*t*t/12
    # Brackets are for partial widths in GeV, not branching fractions.
    data = [
        ("uc", "0.002", "1.27", "1.893", -10),
        ("ut", "0.002", "173", "9.258", -8),
        ("ct", "1.27", "173", "9.241", -8),
        ("ds", "0.005", "0.095", "1.050", -12),
        ("db", "0.005", "4.2", "2.066", -9),
        ("sb", "0.095", "4.2", "2.063", -9)
    ]
    out = []
    for name, a0, b0, sig, exp in data:
        a, b = F(a0), F(b0)
        e = 1 if b > h else -1
        d = e*(a*a+b*b-h*h)
        need(d > 2*a*b and (b > a+h if e == 1 else h > a+b), "kinematics")
        lam = d*d-4*a*a*b*b
        L = d*(a*a+b*b)+4*e*a*a*b*b
        N = 2*e*a*b*(2*(a*a+b*b)-h*h)
        om = (b*b-a*a)**2*lam/L
        need(L > abs(N) and om == L-N*N/L, "rate positivity")
        den = 10**18
        n = isqrt((lam.numerator*den**2)//lam.denominator)
        sl, sh = F(n, den), F(n+1, den)
        need(sl*sl <= lam < sh*sh, "root enclosure")
        norm = 1/(32*b**3) if e == 1 else F(3, 8*h**3)
        if bad == "spin" and e == 1:
            norm *= 2
        z = norm*om*target/v**2
        unit = F(10)**exp
        need(F(sig)*unit < z*sl/ph <= z*sh/pl < (F(sig)+F("0.001"))*unit,
             "width bracket")
        out.append(name+" "+sig+"e"+str(exp))
    return ", ".join(out)


def main():
    portal()
    rates()
    print("PASS  symbolic portal derivatives and both chiral rate completions")
    variance()
    print("PASS  variance decomposition and neutral-insertion counterexample")
    V = ckm()
    box(V)
    print("PASS  exact unitary CP-violating benchmark inside all nine input intervals")
    print("PASS  uniform lower bounds", *(decimal_down(x, 12) for x in FLOORS))
    for q in DATA:
        lo = global_bound(V, q)
        print("PASS  q =", q, "global minimum in (L,L+1e-15), L =", lo)
    tomography(V)
    print("PASS  complex inverse, trace, second contacts and single-contact calibration")
    result = sensitivity()
    print("PASS  k3 in (0.98521141,0.98521142), k4 in (1.12357118,1.12357119)")
    print("PASS  partial-width thresholds (GeV), lower ends, one last unit wide")
    print("      "+result)
    trials = [
        (portal, "cubic", "portal cubic"),
        (portal, "quartic", "portal quartic"),
        (rates, "higgs", "Higgs completion"),
        (rates, "top", "top completion"),
        (rates, "mass gap", "Higgs completion"),
        (variance, "gap", "gap decomposition"),
        (lambda b: box(V, b), "box", "overstated box bound"),
        (lambda b: global_bound(V, (3, 2, 0), b), "slope", "block slope"),
        (lambda b: global_bound(V, (3, 2, 0), b), "stationarity", "gradient residual"),
        (lambda b: global_bound(V, (3, 2, 0), b), "minimum", "global enclosure"),
        (lambda b: tomography(V, b), "phase", "diagonal reality"),
        (lambda b: tomography(V, b), "rotation", "shared left generator"),
        (lambda b: tomography(V, b), "contact", "double contacts"),
        (sensitivity, "spin", "width bracket")
    ]
    for test, mutation, reason in trials:
        try:
            test(mutation)
        except Failed as exc:
            need(str(exc) == reason, "wrong rejection for "+mutation)
            print("REJECT", mutation, "->", reason)
        else:
            raise Failed("mutation survived: "+mutation)
    print("PASS  all positive checks and", len(trials), "negative controls")


if __name__ == "__main__":
    main()
