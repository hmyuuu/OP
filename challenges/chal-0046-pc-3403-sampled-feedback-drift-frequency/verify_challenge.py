#!/usr/bin/env python3
"""Verifier for the challenge to Physics Commons PC-3403.

Claim. PC-3403 asks for a maximum sampling period Delta_max as a function of
measurement strength kappa, feedback gain g and nominal convergence rate lam.
For a held command no such positive function exists once g >= 3*lam: the drift
frequency Omega is a missing argument.

Plant.  S = controlled qubit, R = monitored qubit.
  H0 = Omega Z_S/2,  damping sqrt(gam)|0><1| on S,  monitored sqrt(kappa) Z_R.
  Law: H_u = g (y X_S - x Y_S)/2, with (x,y,z) the Bloch vector of S.
  Target: S in |0>.  Infidelity v = (1-z)/2.

Python standard library only.  Every decision uses exact rationals or outward
rounded integer intervals.  No floating point number enters a check.
"""
from fractions import Fraction as F
import random
import sys

if not __debug__:
    raise SystemExit("run without -O")

N_OK = 0


def check(name, ok):
    global N_OK
    print(("PASS  " if ok else "FAIL  ") + name)
    if not ok:
        print("RESULT: CHALLENGE NOT CONFIRMED")
        sys.exit(1)
    N_OK += 1


def rejected(name, claim):
    """A negative control passes when the false claim evaluates to False."""
    check("control rejected: " + name, claim is False)


# ---------------------------------------------------------------- intervals
P = 2400
ONE = 1 << P


class I:
    """Closed interval [lo, hi] / 2**P, rounded outward."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi

    @staticmethod
    def of(q):
        q = F(q)
        n = q.numerator << P
        return I(n // q.denominator, -((-n) // q.denominator))

    def __add__(self, o):
        return I(self.lo + o.lo, self.hi + o.hi)

    def __sub__(self, o):
        return I(self.lo - o.hi, self.hi - o.lo)

    def __mul__(self, o):
        c = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return I(min(c) >> P, -((-max(c)) >> P))

    def scale(self, q):
        """Multiply by an exact rational."""
        a, b = self.lo * q.numerator, self.hi * q.numerator
        if a > b:
            a, b = b, a
        return I(a // q.denominator, -((-b) // q.denominator))

    def gt(self, q):
        q = F(q)
        return self.lo * q.denominator > q.numerator << P

    def lt(self, q):
        q = F(q)
        return self.hi * q.denominator < q.numerator << P

    def show(self, d=6):
        s = 10 ** d
        return "[%.*f, %.*f]" % (d, (self.lo * s // ONE) / s,
                                 d, -((-self.hi * s) // ONE) / s)


def held_bin(R, z, gam, g, Om, h, kap=F(0)):
    """Exact mean Bloch evolution of S during one bin with a held command.

    Let w = x+iy = w0 q(s), R = |w0|^2 and q = a+ib.  Then
      a' = -D a - Om b - g z,  b' = Om a - D b,  z' = gam(1-z) + g R a,
    D = gam/2 + 2 kap, a(0)=1, b(0)=0.  Taylor series with a tail bound.
    Returns intervals for |q(h)|^2 and z(h).
    """
    D = gam / 2 + 2 * kap
    m = h * max(D + abs(Om) + g, 2 * gam + g)       # inf-norm bound of h*M
    t = [I.of(1), I.of(0), z, I.of(1)]
    s = list(t)
    n, size = 0, F(1)
    Dh, Oh, gh, ch = D * h, Om * h, g * h, gam * h
    while True:
        n += 1
        a, b, zz, one = t
        t = [(a.scale(-Dh) + b.scale(-Oh) + zz.scale(-gh)).scale(F(1, n)),
             (a.scale(Oh) + b.scale(-Dh)).scale(F(1, n)),
             ((one - zz).scale(ch) + (R * a).scale(gh)).scale(F(1, n)),
             I.of(0)]
        s = [p + q for p, q in zip(s, t)]
        # tail after term n is < 2 m^(n+1)/(n+1)! once n+2 > 2m
        size = F(int(size * m / n * (1 << (P + 40))) + 1, 1 << (P + 40))
        if n + 2 > 2 * m and size * m * (1 << (P - 8)) < 1:
            break
    e = I(-(1 << 9), 1 << 9)
    a, b, zz = s[0] + e, s[1] + e, s[2] + e
    return a * a + b * b, zz


def pure(t):
    """Rational pure state: |w0| = 2t/(1+t^2), z = (1-t^2)/(1+t^2)."""
    r, z = 2 * t / (1 + t * t), (1 - t * t) / (1 + t * t)
    return I.of(r * r), I.of(z)


def loop(t, bins, gam, g, Om, h):
    R, z = pure(t)
    out = []
    for _ in range(bins):
        q2, z = held_bin(R, z, gam, g, Om, h)
        R = R * q2
        out.append((I.of(1) - z).scale(F(1, 2)))
    return out


# --------------------------------------------- exact Gaussian-rational matrices
class C:
    __slots__ = ("r", "i")

    def __init__(self, r, i=0):
        self.r, self.i = F(r), F(i)

    def __add__(s, o): return C(s.r + o.r, s.i + o.i)
    def __sub__(s, o): return C(s.r - o.r, s.i - o.i)
    def __mul__(s, o): return C(s.r*o.r - s.i*o.i, s.r*o.i + s.i*o.r)
    def __eq__(s, o): return s.r == o.r and s.i == o.i
    def conj(s): return C(s.r, -s.i)


def mm(A, B):
    return [[sum((A[i][k] * B[k][j] for k in range(len(B))), C(0))
             for j in range(len(B[0]))] for i in range(len(A))]


def ad(A, B): return [[a + b for a, b in zip(p, q)] for p, q in zip(A, B)]
def sc(c, A): return [[c * a for a in p] for p in A]
def dg(A): return [[A[j][i].conj() for j in range(len(A))] for i in range(len(A[0]))]
def tr(A): return sum((A[i][i] for i in range(len(A))), C(0))


def kron(A, B):
    return [[A[i][j] * B[k][l] for j in range(len(A)) for l in range(len(B))]
            for i in range(len(A)) for k in range(len(B))]


Id = [[C(1), C(0)], [C(0), C(1)]]
X = [[C(0), C(1)], [C(1), C(0)]]
Y = [[C(0), C(0, -1)], [C(0, 1), C(0)]]
Z = [[C(1), C(0)], [C(0), C(-1)]]
SM = [[C(0), C(1)], [C(0), C(0)]]                    # |0><1|


def diss(L, rate, rho):
    LL = mm(dg(L), L)
    A = mm(mm(L, rho), dg(L))
    B = ad(mm(LL, rho), mm(rho, LL))
    return sc(C(rate), ad(A, sc(C(F(-1, 2)), B)))


def comm(H, rho):
    return sc(C(0, -1), ad(mm(H, rho), sc(C(-1), mm(rho, H))))


def rand_state(n, rng):
    A = [[C(rng.randint(-5, 5), rng.randint(-5, 5)) for _ in range(n)] for _ in range(n)]
    M = mm(A, dg(A))
    M = ad(M, [[C(int(i == j)) for j in range(n)] for i in range(n)])
    return sc(C(1 / tr(M).r), M)


def bloch(rho, S=(X, Y, Z)):
    return [tr(mm(s, rho)).r for s in S]


def generator(rho, Om, gam, g, cmd, kS, kR, sign=1):
    """Mean generator on S (2x2) or SR (4x4) for a given command (cx, cy)."""
    big = len(rho) == 4
    up = (lambda A: kron(A, Id)) if big else (lambda A: A)
    H = ad(sc(C(Om / 2), up(Z)),
           ad(sc(C(sign * g * cmd[1] / 2), up(X)), sc(C(-sign * g * cmd[0] / 2), up(Y))))
    out = ad(comm(H, rho), diss(up(SM), gam, rho))
    if kS:
        out = ad(out, diss(up(Z), kS, rho))
    if big:
        out = ad(out, diss(kron(Id, Z), kR, rho))
    return out


UP = [kron(s, Id) for s in (X, Y, Z)]


def main():
    rng = random.Random(3403)

    print("A. Plant and nominal continuous-time law (exact matrices)")
    ok1 = ok2 = ok3 = ok4 = True
    wrong_sign = True
    for _ in range(12):
        Om, gam, g, kS, kR = [F(rng.randint(1, 40), rng.randint(1, 9)) for _ in range(5)]
        rho = rand_state(2, rng)
        cx, cy = F(rng.randint(-9, 9), 10), F(rng.randint(-9, 9), 10)
        x, y, z = bloch(rho)
        D = gam / 2 + 2 * kS
        ok1 &= bloch(generator(rho, Om, gam, g, (cx, cy), kS, 0)) == [
            -D*x - Om*y - g*cx*z, Om*x - D*y - g*cy*z, gam*(1-z) + g*(cx*x + cy*y)]
        big = rand_state(4, rng)
        x, y, z = bloch(big, UP)
        dz = bloch(generator(big, Om, gam, g, (x, y), 0, kR), UP)[2]
        ok2 &= dz == gam*(1-z) + g*(x*x + y*y)
        dz_bad = bloch(generator(big, Om, gam, g, (x, y), 0, kR, sign=-1), UP)[2]
        wrong_sign &= dz_bad >= gam*(1-z)
        # innovation of the monitored qubit R: L rho + rho L - 2<L> rho
        ZR = kron(Id, Z)
        inn = lambda r: ad(ad(mm(ZR, r), mm(r, ZR)), sc(C(-2 * tr(mm(ZR, r)).r), r))
        ok3 &= tr(inn(big)) == C(0)
        a, b = rand_state(2, rng), rand_state(2, rng)
        im = inn(kron(a, b))
        ok3 &= all(im[2*i][2*j] + im[2*i+1][2*j+1] == C(0) for i in range(2) for j in range(2))
        p = F(rng.randint(1, 9), 10)
        diag = [[C(p), C(0)], [C(0), C(1 - p)]]
        ok4 &= bloch(generator(diag, Om, gam, g, (F(0), F(0)), kS, 0))[2] == gam*(1-(2*p-1))
    check("held-command Bloch equations match the Lindblad generator", ok1)
    check("nominal law: d<v>/dt = -gam v - g|w|^2/2 on correlated SR states, any Omega, kappa", ok2)
    check("monitoring R has zero-mean innovation and leaves S unchanged on product states", ok3)
    check("diagonal states decay at exactly gam: the nominal rate is lam = gam", ok4)

    print("B. No positive Delta_max(kappa, g, lam) for a held command")
    th = F(9, 2)
    s, term = F(0), th
    for n in range(1, 25):
        s += term
        term = -term * th * th / ((2*n) * (2*n + 1))
    err = abs(term)
    c_lo, c_hi = -(s + err) / th, -(s - err) / th
    check("c = -sin(9/2)/(9/2) lies in (0.21722, 0.21723)", F(21722, 10**5) < c_lo and c_hi < F(21723, 10**5))
    c = F(21722, 10**5)
    check("local growth needs only g/lam > 1/(2c), below 2.3019", 1 / (2*c) < F(23019, 10**4))
    # worst case over g >= 3 gam, 0 < gh <= 1/2 is g = 3 gam, gh = 1/2
    check("margin c - (gam/g)(1/2 + gh/4) >= 0.0088 for g >= 3 gam, gh <= 1/2",
          c - F(1, 3) * (F(1, 2) + F(1, 8)) >= F(88, 10**4))
    # |q(h)| >= exp(-gam h/2) - gh >= 1 - gam h/2 - gh
    check("coherence cannot vanish: |q(h)| >= 1 - 1/12 - 1/2 > 0", 1 - F(1, 12) - F(1, 2) > 0)

    def growth_ok(gam, g, h, theta, R, u, cc):
        q2, _ = held_bin(R, I.of(1 - u), gam, g, theta / h, h)
        low = 1 + h * (cc*g - gam/2 - gam*g*h/4 - g*(1 + g*h)**2 * u)
        return low <= 0 or q2.gt(low * low)

    ok = True
    cnt = 0
    for g in (F(3), F(5), F(8), F(30)):
        for gh in (F(1, 2), F(1, 5), F(1, 50)):
            for u in (F(1, 10**6), F(1, 100), F(1, 10), F(1, 2), F(3, 2)):
                for mix in (F(1), F(1, 3)):
                    ok &= growth_ok(F(1), g, gh / g, th, I.of(mix * u * (2 - u)), u, c)
                    cnt += 1
    check("growth bound |q| >= 1 + h[cg - gam/2 - gam g h/4 - g(1+gh)^2(1-z)] at %d points" % cnt, ok)

    print("C. Two plants with equal kappa, g, lam and Delta, opposite outcomes")
    gam, g, h, t = F(1), F(8), F(1, 20), F(1, 2000)
    bad = loop(t, 240, gam, g, F(90), h)
    good = loop(t, 240, gam, g, F(0), h)
    print("      lam=1, g=8, Delta=1/20, kappa arbitrary, initial infidelity < 2.6e-7")
    print("      Omega=90: infidelity after 100 bins", bad[99].show(), " after 240 bins", bad[-1].show())
    vstar = (c - gam/(2*g) - gam*h/4) / (1 + g*h)**2 / 2
    print("      proved floor for limsup infidelity: %.4f" % float(vstar))
    check("Omega=90: start below 2.6e-7", ((I.of(1) - pure(t)[1]).scale(F(1, 2))).lt(F(26, 10**8)))
    check("Omega=90: infidelity stays above 0.33 for all bins 120 to 240", all(v.gt(F(33, 100)) for v in bad[119:]))
    check("Omega=90: it exceeds the proved floor", bad[-1].gt(vstar))
    # e^{-gam h} < 1 - gam h + (gam h)^2/2
    fac = 1 - gam*h + (gam*h)**2 / 2
    contract = lambda vs, f: all((b - a.scale(f)).hi <= 0 for a, b in zip(vs, vs[1:]))
    check("Omega=0: every bin multiplies the infidelity by at most 1 - Delta + Delta^2/2 < 1", contract(good, fac))
    check("Omega=0: infidelity below 1e-11 after 240 bins", good[-1].lt(F(1, 10**11)))

    print("D. Directly monitored qubit (sqrt(kappa) Z on S itself): one-step mean infidelity")
    R, z = pure(F(1, 200))
    v0 = (I.of(1) - z)
    up = down = True
    for kap in (F(1, 4), F(1), F(4)):
        for Om, grows in ((F(4500), True), (F(0), False)):
            _, z1 = held_bin(R, z, F(1), F(8), Om, F(1, 1000), kap)
            v1 = I.of(1) - z1
            if grows:
                up &= v1.lo > v0.hi
            else:
                down &= v1.hi < v0.lo
    check("Omega=4500, Delta=1/1000: mean infidelity grows for kappa = 1/4, 1, 4", up)
    check("Omega=0, same kappa, g, lam, Delta: mean infidelity falls", down)

    print("E. A rule that includes the drift works for this plant")
    ok = True
    for Om in (F(0), F(10), F(90), F(450)):
        hh = 1 / (Om + F(1, 2) + 8)
        f = 1 - hh + hh*hh/2
        for u in (F(1, 10**6), F(1, 10), F(1), F(19, 10)):
            for mix in (F(1), F(1, 4)):
                _, z1 = held_bin(I.of(mix*u*(2-u)), I.of(1 - u), F(1), F(8), Om, hh)
                ok &= ((I.of(1) - z1) - I.of(u * f)).hi <= 0
    check("Delta = 1/(|Omega| + lam/2 + g): one-bin factor at most 1 - Delta + Delta^2/2 at 32 points", ok)

    print("F. Negative controls (false claims that must be rejected)")
    rejected("a feedback law with the opposite sign keeps the nominal bound", wrong_sign)
    rejected("the plant with Omega=0 also stays above 0.33", all(v.gt(F(33, 100)) for v in good[119:]))
    rejected("the plant with Omega=90 contracts in every bin", contract(bad, fac))
    rejected("the growth constant 0.2173 is allowed (true c is smaller)", c_lo >= F(2173, 10**4))
    q2, _ = held_bin(*pure(F(1, 10**4)), F(1), F(2), F(9, 2) * 100, F(1, 100))
    rejected("coherence also grows at g = 2 lam, below the threshold", q2.gt(1))
    q2, _ = held_bin(*pure(F(1, 10**4)), F(1), F(8), F(3, 2) * 100, F(1, 100))
    rejected("coherence also grows when the drift turns only 1.5 rad per bin", q2.gt(1))
    _, z1 = held_bin(*pure(F(1, 200)), F(1), F(8), F(90), F(1, 20))
    rejected("the drift-aware rule could be stretched to Delta=1/20 at Omega=90",
             ((I.of(1) - z1) - (I.of(1) - pure(F(1, 200))[1]).scale(fac)).hi <= 0)
    d0 = [[C(F(2, 3)), C(0)], [C(0), C(F(1, 3))]]
    dz = bloch(generator(d0, F(7), F(1), F(8), (F(0), F(0)), F(1), 0))[2]
    rejected("the nominal rate is 1.01 lam on diagonal states", dz >= F(101, 100) * (1 - bloch(d0)[2]))

    print("%d checks passed" % N_OK)
    print("Scope: held command, the plant above; not a claim about other interpolation rules.")
    print("RESULT: CHALLENGE CONFIRMED")


if __name__ == "__main__":
    main()
