#!/usr/bin/env python3
"""Exact check for the challenge to PC-425 (closed milestone, stale record line).

Standard library only.  Every decision uses Fraction arithmetic in Q(kappa, i),
with kappa^2 = 3168/20857.  Floats are used for display only.

judge() re-implements the rules printed in the public task statement.  It is
not the registered check.py, which is in a gated package.  Section 2 compares
it with the two exact verdicts that the registered checker published.

Run: python3 -I -B verify_challenge.py
"""
import sys
from fractions import Fraction as F
from math import comb, isqrt

A = F(3168, 20857)          # kappa^2
M = 1 + A                   # K^2
D = 1 + 2 * A
RECORD = F(6336, 20857)     # record line of the task
N_CHECKS = 0


def check(label, ok, note=""):
    global N_CHECKS
    if not ok:
        print("FAIL  " + label)
        print("RESULT: CHALLENGE NOT CONFIRMED")
        sys.exit(1)
    N_CHECKS += 1
    print(f"[{N_CHECKS:02d}] PASS  {label}" + (f"  {note}" if note else ""))


def dec(x, digits=18):
    """Truncated decimal text of a nonnegative Fraction."""
    q = x.numerator * 10**digits // x.denominator
    return f"{q // 10**digits}.{q % 10**digits:0{digits}d}"


# ---------------------------------------------------------------- Q(kappa, i)
class Z:
    """(a + b kappa) + i (c + d kappa)."""
    __slots__ = ("v",)

    def __init__(self, a=0, b=0, c=0, d=0):
        self.v = (F(a), F(b), F(c), F(d))

    def __add__(self, o):
        return Z(*(x + y for x, y in zip(self.v, o.v)))

    def __sub__(self, o):
        return Z(*(x - y for x, y in zip(self.v, o.v)))

    def __mul__(self, o):
        if not isinstance(o, Z):
            return Z(*(x * o for x in self.v))
        a, b, c, d = self.v
        e, f, g, h = o.v
        return Z(a*e + A*b*f - c*g - A*d*h, a*f + b*e - c*h - d*g,
                 a*g + A*b*h + c*e + A*d*f, a*h + b*g + c*f + d*e)

    __rmul__ = __mul__

    def conj(self):
        a, b, c, d = self.v
        return Z(a, b, -c, -d)

    def re(self):
        return self.v[:2]

    def im(self):
        return self.v[2:]

    def zero(self):
        return not any(self.v)


KAPPA, I = Z(0, 1), Z(0, 0, 1)
IK = I * KAPPA


def sign(p):
    """Exact sign of p[0] + p[1] kappa."""
    a, b = p
    sa, sb = (a > 0) - (a < 0), (b > 0) - (b < 0)
    if sa == sb or sb == 0:
        return sa
    if sa == 0:
        return sb
    return sa if a*a > A*b*b else sb     # equality needs kappa rational


def quotient(p, q):
    a, b = p
    c, d = q
    n = c*c - A*d*d
    return ((a*c - A*b*d) / n, (b*c - a*d) / n)


# --------------------------------------------------------------- field model
# The z components carry a factor K = sqrt(M).  They are stored without it.
def dot(u, v):
    return u[0].conj()*v[0] + u[1].conj()*v[1] + M*(u[2].conj()*v[2])


def beam_fields(t, te, tm):
    tx, ty = t
    s = (-ty, tx)
    e = (te*s[0] + tm*IK*tx, te*s[1] + tm*IK*ty, tm*(-1))
    g = (tm*s[0] - te*IK*tx, tm*s[1] - te*IK*ty, te)
    return e, g


def add(u, v):
    return tuple(x + y for x, y in zip(u, v))


def model(beams):
    """N, E, G, and E^dag (D_x E)/(iK), same for G."""
    parts = [beam_fields(*b) for b in beams]
    E = add(parts[0][0], parts[1][0])
    G = add(parts[0][1], parts[1][1])
    dE = add(*(tuple(x*b[0][0] for x in p[0]) for b, p in zip(beams, parts)))
    dG = add(*(tuple(x*b[0][0] for x in p[1]) for b, p in zip(beams, parts)))
    N = Z()
    for _, te, tm in beams:
        N = N + te.conj()*te + tm.conj()*tm
    return N.re(), E, G, dot(E, dE), dot(G, dG)


def judge(beams, record=RECORD):
    """Rules of the public task statement: validity, score, record test."""
    for t, te, tm in beams:
        if t[0]**2 + t[1]**2 != 1:
            return dict(valid=False, why="direction is not a unit vector")
        if te.zero() and tm.zero():
            return dict(valid=False, why="beam has zero amplitude")
    if beams[0][0] == beams[1][0]:
        return dict(valid=False, why="directions are equal")
    N, E, G, cE, cG = model(beams)
    g = [x.conj() for x in G]
    Q = (E[1]*g[2] - E[2]*g[1], E[2]*g[0] - E[0]*g[2], E[0]*g[1] - E[1]*g[0])
    if not all(q.zero() for q in Q):
        return dict(valid=False, why="complex Poynting vector is not zero")
    # D_x E = iK * sum t_x E_j, so Re(E* . D_x E) = -K Im(cE).
    if any(cE.im()) or any(cG.im()):
        return dict(valid=False, why="x intensity gradient is not zero")
    c = cE.re()
    if sign(c) == 0:
        return dict(valid=False, why="spin-curl force is zero")
    if sign(c) < 0:
        c = (-c[0], -c[1])
    rho = quotient((2*c[0], 2*c[1]), N)
    better = sign((rho[0] - record, rho[1])) > 0
    return dict(valid=True, rho=rho, milestone="L3" if better else "below L3",
                improves_record=better)


def node_pair(c, s):
    """Magnetic-node pair G = 0 with t = (c, +s), (c, -s)."""
    return [((c, s), Z(c), Z(0, 0, 0, s)), ((c, -s), Z(-c), Z(0, 0, 0, s))]


def R(c):
    return 4*M*c*(1 - c*c)*(A + M*c*c) / (A + (1 - A)*c*c)


def wins(v):
    return v["valid"] and v["milestone"] == "L3" and v["improves_record"]


# -------------------------------------------------- polynomials in (u, r)
def pmul(p, q):
    out = {}
    for (i, j), x in p.items():
        for (k, l), y in q.items():
            out[i+k, j+l] = out.get((i+k, j+l), 0) + x*y
    return {k: v for k, v in out.items() if v}


def padd(*terms):
    out = {}
    for w, p in terms:
        for k, v in p.items():
            out[k] = out.get(k, 0) + w*v
    return {k: v for k, v in out.items() if v}


def prod(*ps):
    out = {(0, 0): F(1)}
    for p in ps:
        out = pmul(out, p)
    return out


ONE, U_, R_ = {(0, 0): F(1)}, {(1, 0): F(1)}, {(0, 1): F(1)}


def lin(a, b, x):
    return padd((F(a), ONE), (F(b), x))


Y_, RP, RM = lin(1, -1, U_), lin(1, 1, R_), lin(1, -1, R_)
P1, P2 = lin(D, 1, R_), lin(1, D, R_)
POWER = padd((A, prod(Y_, RP, RM, RM)), (1, prod(U_, R_, P1, P1)), (1, prod(U_, P2, P2)))
MFAC = padd((M, prod(U_, RP, RP)), (4*A*M, prod(U_, R_)), (A, prod(RM, RM)))
WFAC = padd((1, prod(MFAC, MFAC)), (16*A**3, prod(R_, RM, RM)))


def peval(p, u, r):
    return sum(v * u**i * r**j for (i, j), v in p.items())


def low_branch(bound2):
    """bound2 * (2N)^2 - 16 u (1-u)^2 m^2 r^2 W ; >= 0 means rho^2 <= bound2."""
    return padd((F(bound2), prod(POWER, POWER)),
                (-16*M*M, prod(U_, Y_, Y_, R_, R_, WFAC)))


def high_branch(factor2=1):
    """>= 0 means rho^2 <= factor2 * R(sqrt u)^2."""
    top, bot = lin(A, M, U_), lin(A, 1 - A, U_)
    return padd((F(factor2), prod(top, top, POWER, POWER)),
                (-1, prod(bot, bot, R_, R_, WFAC)))


def moebius(deg, lo, hi):
    """Coefficients of x^i after x = (lo + hi t)/(1 + t), or x = lo + t."""
    rows = []
    for i in range(deg + 1):
        row = [F(0)]*(deg + 1)
        for j in range(i + 1):
            if hi is None:
                row[j] += comb(i, j) * F(lo)**(i-j)
            else:
                for k in range(deg - i + 1):
                    row[j+k] += comb(i, j)*F(lo)**(i-j)*F(hi)**j*comb(deg-i, k)
        rows.append(row)
    return rows


def coefficient_signs(p, u_range, r_range):
    du, dr = max(i for i, _ in p), max(j for _, j in p)
    X, Y = moebius(du, *u_range), moebius(dr, *r_range)
    grid = [[F(0)]*(dr + 1) for _ in range(du + 1)]
    for (i, j), v in p.items():
        for a, x in enumerate(X[i]):
            if x:
                for b, y in enumerate(Y[j]):
                    grid[a][b] += v*x*y
    flat = [x for row in grid for x in row]
    return (sum(x > 0 for x in flat), sum(x == 0 for x in flat), sum(x < 0 for x in flat))


def family(c, s, l, t):
    """General zero-flux amplitudes for r = |lambda|^2 != 1, lambda = l + i t."""
    r = l*l + t*t
    lam = Z(l, 0, t)
    U = KAPPA*(s*(1 - r))
    return U, I*lam*(-c*(D + r)), lam*U*(-1), I*(c*(1 + D*r)), r


def as_beams(c, s, U, h, V, v):
    half = F(1, 2)
    return [((c, s), (U + h)*half, (V + v)*half), ((c, -s), (U - h)*half, (V - v)*half)]


def circle(q):
    q = F(q)
    return (1 - q*q)/(1 + q*q), 2*q/(1 + q*q)


def main():
    print("PC-425: closed milestone and stale record line. Exact arithmetic in Q(kappa, i).\n")

    print("1. Record line of the task")
    n1, n2 = F(155, 100), F(133, 100)
    cos2 = (n1**2 - n2**2)/(n1**2 + n2**2)
    check("kappa^2 = (n1/n2)^2 sin^2(theta) - 1 = 3168/20857", (n1/n2)**2*(1 - cos2) - 1 == A)
    pair = [((F(1), F(0)), Z(1), Z()), ((F(-1), F(0)), Z(), Z(-1))]
    v0 = judge(pair)
    check("published TE/TM pair is valid and scores 6336/20857",
          v0["valid"] and v0["rho"] == (RECORD, 0), "= " + dec(RECORD, 12))
    check("published pair does not improve the record", not wins(v0))

    print("\n2. Re-implemented rules against published verdicts of the registered checker")
    c466, s466 = F(1060885, 1766557), F(1412532, 1766557)
    b466 = [((c466, s466), Z(0, 0, -c466), Z(0, s466)), ((c466, -s466), Z(0, 0, c466), Z(0, s466))]
    v466 = judge(b466)
    pub466 = F(7511401690625097072956349717456773448000, 3425929424523226971040157446773064350157)
    check("#466 witness: exact score equals the published objective_exact",
          wins(v466) and v466["rho"] == (pub466, 0), dec(pub466))
    d1 = (F(14483682402836223343927256581953, 24117837267420994896935105029985),
          F(19284527956669650508812914194504, 24117837267420994896935105029985))
    d2 = (F(18835815202823816265804565931160, 31364891415456703499541091804801),
          F(-25079243990767760200287861852001, 31364891415456703499541091804801))
    te, tm = 23358594358232017413587777763719, 31101169813114753834726110476247
    b4182 = [(d1, Z(te), Z(0, 0, 0, tm)), (d2, Z(-te), Z(0, 0, 0, tm))]
    v4182 = judge(b4182)
    pub4182 = F(
        int("151188625080080537857124317835615836999141286531014577145815352255484608808"
            "338975125664460984190171392322016284031604222639096940594273512701542989693"
            "24187333901975626299797327854888106043904314545"),
        int("689567114965397804680396240388169155128688245284589093872645042596318868102"
            "578129750249643608180328865907075252582842682706172962297376484283473528551"
            "6528440208628174612771642067443736523829311657"))
    check("#4182 witness: exact score equals the published objective_exact",
          wins(v4182) and v4182["rho"] == (pub4182, 0), dec(pub4182))
    gain = pub4182 - pub466
    check("#4182 exceeds #466 by less than 1e-14", 0 < gain < F(1, 10**14), f"{float(gain):.3e}")

    print("\n3. The global maximum of the scoped problem")
    # Degree of the identities: 4 in the angle (9 angles suffice), 6 in l and in t (7 values).
    angles = [circle(F(k, 5)) for k in range(1, 10)]
    ok = True
    for c, s in angles:
        for l in range(-3, 4):
            for t in range(-3, 4):
                U, h, V, v, r = family(c, s, F(l), F(t))
                b = as_beams(c, s, U, h, V, v)
                N, E, G, _, _ = model(b)
                lam = Z(l, 0, t)
                ok &= all((e - lam*g.conj()).zero() for e, g in zip(E, G))
                ok &= (2*N[0], N[1]) == (peval(POWER, c*c, r), 0)
                ok &= dot(E, E).v == (r*s*s*M*peval(MFAC, c*c, r), 0, 0, 0)
                (e1, _), (e2, _) = (beam_fields(*x) for x in b)
                delta = dot(e1, e1) - dot(e2, e2)
                ok &= delta.v == (0, -4*A*c*s*M*r*(1 - r)*t, 0, 0)
    check("zero-flux family E = lambda G*: field, power and force identities", ok,
          "(441 exact points, more than the degree)")
    ok = True
    for c, s in angles:
        N, E, G, cE, _ = model(node_pair(c, s))
        ok &= all(g.zero() for g in G) and quotient((2*cE.re()[0], 2*cE.re()[1]), N) == (R(c), 0)
    check("magnetic-node pair has G = 0 and signed score R(c)", ok)
    check("branch |lambda| = 1, c > 0: (2 m c(1-c^2))^2 <= 16 m^2/27 < 4", 16*M*M/27 < 4)
    check("branch |lambda| = 1, c = 0: bound 2 kappa^2 equals the record line", 2*A == RECORD,
          "(best value for opposite beams)")
    low, high, pivot = low_branch(4), high_branch(), F(1, 16)
    for name, p, ur, want in (("rho <= 2,          0 <= c^2 <= 1/16", low, (0, pivot), (36, 6, 0)),
                              ("rho <= R(c), 1/16 <= c^2 <  1   ", high, (pivot, 1), (30, 0, 0))):
        for rr in ((0, 1), (1, None)):
            got = coefficient_signs(p, ur, rr)
            check(f"{name}, r in [{rr[0]},{rr[1] or 'inf'}): coefficients (+,0,-) = {got}", got == want)
    check("R(3/5) > 2, so the maximum is on the magnetic-node branch", R(F(3, 5)) > 2)

    # d/du log(R^2) = 1/u - 2/(1-u) + 2m/(a+mu) - 2(1-a)/(a+(1-a)u)
    y, p, q = Y_, lin(A, M, U_), lin(A, 1 - A, U_)
    num = padd((1, prod(y, p, q)), (-2, prod(U_, p, q)), (2*M, prod(U_, y, q)), (-2*(1 - A), prod(U_, y, p)))
    cubic = (10036224, 142186176, -11616527, -1274934675)
    scale = num[0, 0] / cubic[0]
    check("R'(c) has the sign of -1274934675u^3 - 11616527u^2 + 142186176u + 10036224",
          scale > 0 and num == {(i, 0): scale*x for i, x in enumerate(cubic)})
    f = lambda u: sum(x*u**i for i, x in enumerate(cubic))
    signs = [x > 0 for x in cubic]
    check("the cubic has exactly one root u* in (0,1)",
          sum(a != b for a, b in zip(signs, signs[1:])) == 1 and f(F(0)) > 0 > f(F(1)))
    B = 240
    lo, hi = 0, 1 << B
    while hi - lo > 1:
        mid = (lo + hi)//2
        if f(F(mid, 1 << B)**2) > 0:
            lo = mid
        else:
            hi = mid
    lo, hi = F(lo, 1 << B), F(hi, 1 << B)
    rlo = 4*M*lo*(1 - hi*hi)*(A + M*lo*lo)/(A + (1 - A)*hi*hi)
    rhi = 4*M*hi*(1 - lo*lo)*(A + M*hi*hi)/(A + (1 - A)*lo*lo)
    a17, b17 = F(219251501121347877, 10**17), F(219251501121347878, 10**17)
    check("maximum rho* lies in #466's interval [2.19251501121347877, 2.19251501121347878]",
          a17 < rlo < rhi < b17, dec(rlo, 24))
    check("#466 is below rho* by less than 1e-14", 0 < rlo - pub466 and rhi - pub466 < F(1, 10**14),
          f"{float(rhi - pub466):.3e}")
    room = rhi - pub4182
    check("#4182 is below rho* by less than 1e-30", 0 < rlo - pub4182 and room < F(1, 10**30), f"{float(room):.3e}")

    print("\n4. The scoring rule still gives L3 below the known maximum")
    v = judge(node_pair(F(3, 5), F(4, 5)))
    check("(3/5, +-4/5) pair: L3 and improves_record, but below #466",
          wins(v) and v["rho"] == (F(1211321280, 552481073), 0) and v["rho"][0] < pub466, dec(v["rho"][0], 12))
    n = next(k for k in range(200, 1, -1) if R(F(2*k, k*k + 1)) > RECORD)
    c, s = F(2*n, n*n + 1), F(n*n - 1, n*n + 1)
    v = judge(node_pair(c, s))
    check(f"weak pair c = {c}: L3 and improves_record", wins(v), dec(v["rho"][0], 12))
    check("weak pair is more than 7 times below rho*", 7*v["rho"][0] < rlo, f"ratio {float(rlo/v['rho'][0]):.3f}")
    scores = set()
    for k in range(3, n + 1):
        w = judge(node_pair(F(2*k, k*k + 1), F(k*k - 1, k*k + 1)))
        if wins(w) and w["rho"][0] < pub466:
            scores.add(w["rho"][0])
    check("all pairs c = 2k/(k^2+1), k = 3 to the weak pair: L3, below #466", len(scores) == n - 2, f"{len(scores)} pairs")
    check("record raised to #466's score: #4182 still gets L3", wins(judge(b4182, pub466)))
    cap = F(21925150112134788, 10**16)
    check("record set to the certified cap 2.1925150112134788: above rho*, so L3 is closed",
          rhi < cap and not wins(judge(b4182, cap)) and not wins(judge(b466, cap)))

    print("\n5. Negative controls (each must be rejected)")
    good = node_pair(F(3, 5), F(4, 5))

    def rejected(label, beams, why):
        r = judge(beams)
        check("rejected: " + label, not r["valid"] and r["why"] == why, "(" + r.get("why", "") + ")")

    rejected("TE amplitude changed by 1e-30",
             [(good[0][0], good[0][1] + Z(F(1, 10**30)), good[0][2]), good[1]], "complex Poynting vector is not zero")
    rejected("TM sign flipped", [(good[0][0], good[0][1], good[0][2]*(-1)), good[1]], "complex Poynting vector is not zero")
    rejected("direction (3/5, 4/5 + 1e-30)", [((F(3, 5), F(4, 5) + F(1, 10**30)),) + good[0][1:], good[1]],
             "direction is not a unit vector")
    rejected("equal directions", [good[0], (good[0][0],) + good[1][1:]], "directions are equal")
    rejected("one empty beam", [good[0], (good[1][0], Z(), Z())], "beam has zero amplitude")
    # Zero flux holds, but the x axis is turned away from the bisector.
    c, s = F(3, 5), F(4, 5)
    U, h, V, w, _ = family(c, s, F(1, 2), F(1, 3))
    rc, rs = F(5, 13), F(12, 13)
    turned = [((rc*x - rs*y, rs*x + rc*y), te_, tm_) for (x, y), te_, tm_ in as_beams(c, s, U, h, V, w)]
    rejected("zero-flux pair with an x intensity gradient", turned, "x intensity gradient is not zero")
    check("false bound rho <= 1.9 on 1/16 <= c^2 < 1 is refuted by R(3/5)", R(F(3, 5)) > F(19, 10))
    bad = coefficient_signs(high_branch(F(99, 100)), (pivot, 1), (0, 1))
    bad2 = coefficient_signs(high_branch(F(99, 100)), (pivot, 1), (1, None))
    check("false bound rho^2 <= 0.99 R(c)^2 fails the coefficient test", bad[2] + bad2[2] > 0,
          f"({bad[2] + bad2[2]} negative)")
    g = lambda u: f(u) - 2*cubic[1]*u        # sign error in the linear term
    check("cubic with a wrong linear sign does not bracket u*", not g(lo*lo) * g(hi*hi) < 0)

    print(f"\nChecks passed: {N_CHECKS}")
    print("RESULT: CHALLENGE CONFIRMED")


if __name__ == "__main__":
    main()
