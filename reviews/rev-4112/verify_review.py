#!/usr/bin/env python3
"""Independent numerical audit of Physics Commons issue 4112. Python 3.10+, stdlib.
No network or file writes. Optionally read a local pinned directory. No submitted
code is imported or executed. See review.md for the non-computational arguments.
"""
import argparse
from fractions import Fraction as F
from hashlib import sha1
from itertools import product
import json
import math
from pathlib import Path

# All proof calculations use outward-rounded integer endpoints in units 10^-70.
# The only floats are in the separately labelled diagnostic sample replication.
S = 10**70


class Failure(Exception):
    pass


def check(condition, reason):
    if not condition:
        raise Failure(reason)


def up(n, d):
    return -((-n) // d)


class I:
    __slots__ = ("l", "h")

    def __init__(self, l, h):
        if l > h:
            raise ValueError("empty interval")
        self.l, self.h = l, h

    def __neg__(self):
        return I(-self.h, -self.l)

    def __add__(self, b):
        b = iv(b)
        return I(self.l+b.l, self.h+b.h)

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-iv(b))

    def __rsub__(self, a):
        return iv(a) + (-self)

    def __mul__(self, b):
        if isinstance(b, int) and b >= 0:
            return I(self.l*b, self.h*b)
        b = iv(b)
        vals = (self.l*b.l, self.l*b.h, self.h*b.l, self.h*b.h)
        return I(min(vals)//S, up(max(vals), S))

    __rmul__ = __mul__

    def __truediv__(self, b):
        b = iv(b)
        if b.l <= 0:
            raise ValueError("denominator must be positive")
        return I((self.l*S)//(b.h if self.l >= 0 else b.l),
                 up(self.h*S, b.l if self.h >= 0 else b.h))

    def __rtruediv__(self, a):
        return iv(a)/self

    def __lt__(self, b):
        return self.h < iv(b).l

    def __gt__(self, b):
        return self.l > iv(b).h

    def sqrt(self):
        return I(math.isqrt(self.l*S), math.isqrt(self.h*S)+1)

    def show(self, digits=18):
        return "[" + fmt(self.l, digits) + ", " + fmt(self.h, digits, True) + "]"


def iv(x):
    if isinstance(x, I):
        return x
    if isinstance(x, int):
        return I(x*S, x*S)
    a, b = F(x).as_integer_ratio()
    return I(a*S//b, up(a*S, b))


def fmt(raw, digits, ceil=False):
    d = 10**digits
    a = up(raw*d, S) if ceil else (raw*d)//S
    return f"{'-' if a < 0 else ''}{abs(a)//d}.{abs(a)%d:0{digits}d}"


def rounded(x, digits, ceil=False):
    a, b = fmt(x.l, digits, ceil), fmt(x.h, digits, ceil)
    check(a == b, f"rounding straddled {a} vs {b}")
    return a


def atan_unit(n):
    # 100 terms at 1/n, then at most the next (positive) term.
    total = sum(iv(F((-1)**k, (2*k+1)*n**(2*k+1))) for k in range(100))
    return total + I(0, up(S, 201*n**201))


PI = 16*atan_unit(5) - 4*atan_unit(239)


def exp(x):
    x = iv(x)
    if x < 0:
        return 1/exp(-x)
    check(x.l >= 0 and x < 64, "exp range")
    y = x/1024
    term = total = iv(1)
    for k in range(1, 38):
        term = term*y/k
        total += term
    # y < 1/16, successive terms shrink by more than a factor 2.
    total += I(0, (2*term*y/38).h)
    for _ in range(10):
        total *= total
    return total


def log_small(x):
    # log(x) = 2 atanh(t), 0 <= t <= 1/3 (allow outward rounding).
    t = (iv(x)-1)/(iv(x)+1)
    check(t.l >= 0 and t < F(34, 100), "log range")
    term, total = t, iv(0)
    for j in range(80):
        total += term/(2*j+1)
        term *= t*t
    return 2*(total + I(0, 2*term.h))


def cube_root_four():
    a, b = S, 2*S
    while b-a > 1:
        mid = (a+b)//2
        if mid**3 < 4*S**3:
            a = mid
        else:
            b = mid
    return I(a, b)


def beta_series(z, n):
    """F(z) from the binomial expansion of the incomplete beta integral."""
    check(z.l >= 0 and z.h <= S//2, "beta range")
    term = total = iv(1)
    for k in range(1, n+1):
        term = term*z*(3*k-1)/(3*k)
        total += term/(3*k+1)
    return total + I(0, 2*(term*z).h)


def cardy():
    # B(1/3,1/3) = 6 * (1/2)^(1/3) * F(1/2), by reflection.
    c = cube_root_four()/beta_series(iv(1)/2, 240)
    q = exp(-5*PI/2)
    check(0 < q < F(1, 16), "nome range")
    check(8*q-16*q*q > 0 and 1-8*q > 0, "log expansions")
    a = F(2, 3)/4
    b = F(2, 3)*F(5, 6)/7
    t = 16*a
    second = 4-8*t-t*t/2+256*b
    third = 44*t+8*t*t+t**3/3
    check((a, b, second) == (F(1, 6), F(5, 63), F(-4, 7)), "series coefficients")
    bound = iv(second)+iv(third)*q+256*b*16*q/(1-16*q)
    check(bound < 0, "Cardy remainder")
    check(rounded(q, 12, True) == "0.000388203204" and
          rounded(bound, 10, True) == "-0.3743555284" and
          rounded(c, 15, True) == "1.426348255625320", "Cardy ceilings")
    print("pi", PI.show(24), "q0", q.show(22))
    print("C0", c.show(22), "log U/q^2 majorant", bound.show(22))
    # Independent spot checks of the strict Cardy gap. Bound the infinite
    # product after 12 factors by 1 - sum(8*q^(2n-1)), n >= 13.
    for m in [F(5, 2), 3, 4, 6, 10, 15]:
        q = exp(-PI*m)
        odd, p = q, iv(1)
        for _ in range(12):
            z = (1+odd*q)/(1+odd)
            for _ in range(3):
                z *= z
            p *= z
            odd *= q*q
        p *= I((1-8*odd/(1-q*q)).l, S)
        f = beta_series(16*q*p, 36)
        # ratio cubed = p F^3, factor the difference of cubes to avoid
        # approximating the cube root. 0<r<1 gives (1-r^3)/3 <= 1-r.
        gap3 = 1-p*f*f*f
        check(0 < gap3 < 1, f"Cardy spot M={m}")
        gap = gap3/I((3-3*gap3).l, 3*S)  # r >= 1-gap3
        print(f"  M={m} 1-C/(C0 exp(-pi M/3))", gap.show(48))
    return c


R = 998034
OUTER = 1004466
IN, OUT = 995799, 1006701
MICRO = 10**6


def halfwidth(a, b, radius):
    # a,b,radius in units 1/(2000*10^6). Use the chord and arcsin,
    # with integer comparisons before any rounding of angular bounds.
    t = (4200*2000)**2 - max(abs(a-radius), abs(b-radius))**2
    if t <= 0:
        return iv(0)
    z2 = iv(F(t, 4*b*radius))
    check(z2 < F(1, 100000), "asin range")
    term = total = z2.sqrt()
    for j in range(1, 13):
        term = term*z2*(2*j-1)**2/(2*j*(2*j+1))
        total += term
    return 2*(total + I(0, 2*(term*z2).h))


def cover(n):
    check((IN, OUT, R, OUTER) == (MICRO-4201, MICRO+2500+4201, IN+2235, OUT-2235),
          "annulus")
    gaps = []
    for j in range(2000):
        a = 2000*IN+j*(OUT-IN)
        b = a+OUT-IN
        g = sum(halfwidth(a, b, 2000*r) for r in (R, OUTER)) - PI/n
        check(g > 0, f"cover fails in cell {j}, margin {g.show()}")
        gaps.append(g)
    return I(min(g.l for g in gaps), min(g.h for g in gaps))


def moduli():
    # Work in physical longitudinal distance at the inner radius. The
    # factor of two for the mirrored half cancels the full vertical height.
    dt = iv("0.004202")
    radius = iv(R)/MICRO
    width = (radius/2-dt-iv("0.000002"))/400
    check(width > 0, "positive width")
    ticks = [100]
    for _ in range(245):
        ticks.append((103*ticks[-1])//100)
    ticks[0] = 0
    check(ticks[1] == 103 and ticks[-1] == 117153 and
          all(a < b for a,b in zip(ticks, ticks[1:])), "grid")
    result = []
    min_sep = min_rad = S
    for tick in ticks[1:]:
        e = iv(tick)/MICRO
        b = (e*(2+e)).sqrt()*401/800
        pad = dt*(1+e)+iv("0.002502")
        shift = pad+2*dt*b
        dx = radius*(1+e)/2
        check((radius/2+b+pad+iv("0.004201")+iv("0.000001")) +
              iv("0.006432") < 2, "finite witness box")
        total, prev = iv(0), None
        for j in range(400):
            x = width*j-shift
            check(x > 0 or x < 0, "ambiguous height branch")
            min_sep = min(min_sep, max(x.l, -x.h))
            u = x/dx if x > 0 else iv(0)
            rad = (1-u)*(1+u)
            min_rad = min(min_rad, rad.l)
            check(rad > 0, "ambiguous radical")
            h = pad+b*rad.sqrt()
            check(h > 0 and (prev is None or h.h <= prev.l or
                  (x < 0 and prev.l == h.l and prev.h == h.h)), "nonmonotone strips")
            prev = h
            total += width/h
        result.append(total)
    check(all(a > b for a,b in zip(result, result[1:])), "profile order")
    print("245 thresholds, 98000 strip evaluations, 435610 labelled quads")
    print("minimum |physical shift difference| >=", fmt(min_sep, 16),
          "minimum radicand >=", fmt(min_rad, 16))
    return ticks, result


def cost(ticks, mods, c):
    probs, active = [iv(0)], []
    for m in mods:
        if m > F(5, 2):
            p = c*exp(-PI*m/3)+iv("1e-15")
            check(0 < p < 1, "crossing probability range")
            active.append(m)
        else:
            check(m < F(5, 2), "ambiguous cutoff")
            p = iv(1)
        check(p.l >= probs[-1].h, "p sequence")
        probs.append(p)
    check(len(active) == 240 and rounded(active[-1], 6) == "2.516853" and
          rounded(active[0], 6, True) == "40.260697", "active moduli")
    print("active 1..240, Mlow[1]", mods[0].show(), "Mlow[240]", mods[239].show(),
          "Mlow[241]", mods[240].show())
    # Summation by parts: the base term is included by setting p_(T+1)=1.
    # Pay exp(-lambda eta_k) on each probability increment p_(k+1)-p_k.
    weights = [exp(-490*iv(a)/MICRO) for a in ticks]
    check(all(a > b for a,b in zip(weights, weights[1:])) and weights[-1] > 0,
          "tilt differences")
    total = sum(w*(b-a) for w,a,b in zip(weights, probs, probs[1:]+[iv(1)]))
    check(rounded(total, 14, True) == "0.00001007463239", "tilted sum")
    print("tilted sum", total.show(25))
    rows = []
    for i in (1,25,50,75,100,125,150,175,245):
        row = (i, ticks[i], rounded(mods[i-1], 6),
               "1.000000000000" if probs[i].l == S else rounded(probs[i], 12, True))
        print("  i, eta*10^6, Mlow floor, p ceiling =", *row)
        rows.append(row)
    return total, rows


def contraction(total, mu):
    rho = 1778*exp(iv(mu)*490)*total
    check(rho < 1, "rho not below one "+rho.show())
    return rho


def exponent(mu):
    factor = 1+mu*F(400, 401)
    # Strict comparison to 17/12500, even without logarithm enclosures.
    check(factor.numerator**12500 > 401**17*factor.denominator**12500,
          "exact power test fails for mu="+str(mu))
    gamma = log_small(factor)/(8*log_small(2)+log_small(F(401, 256)))
    check(gamma > F(17, 12500), "gamma not strictly above threshold")
    return gamma


def toy(disjoint=True):
    # Count by choosing one of the minimal open witnesses of each type.
    # 0 costs a cyclic edge, 3 costs a singleton and 10 costs no vertices.
    options = [(0, (1 << v)|(1 << ((v+1)%6))) for v in range(6)]
    options += [(3, 1 << v) for v in range(6)]+[(10,0)]
    unions = {a|b|c for (i,a),(j,b),(k,c) in product(options, repeat=3)
              if i+j+k <= 12 and (not disjoint or not (a&b or a&c or b&c))}
    def count(masks):
        return sum(any(m & z == m for m in masks) for z in range(64))
    c1 = count([m for i,m in options if i == 0])
    c2 = count([m for i,m in options if i == 3])
    bad = count(unions)
    check((c1,c2,bad) == (46,63,42), f"toy counts {c1},{c2},{bad}")
    z = exp(1)*(c1+(c2-c1)*exp(F(-3,4))+(64-c2)*exp(F(-5,2)))/64
    rhs = z*z*z
    check(rhs > F(42,64) and rounded(rhs+iv("0.00000000005"),10) == "12.1403693471",
          "toy rhs")
    print("toy p1=46/64 p2=63/64 P(B)=42/64 RHS", rhs.show())


def sample_checks():
    # These floating-point spot checks are diagnostics only. In the ellipse
    # grid use complex affine coordinates, not a unit vector and its normal.
    pi = math.pi
    def polar(t):
        return complex(math.cos(t), math.sin(t))
    angles = [k*pi/3 for k in range(6)]
    worst = max(min(abs((0.995799+0.010902*j/50)*polar(k*pi/(20*889))-w)
                    for w in (0.998034, 1.004466*polar(pi/889)))
                for j,k in product(range(51), range(21)))
    check(round(worst,12) == 0.004197991901, "cover sample")
    print(f"diagnostic cover: 1071 positions, maximum {worst:.12f}")
    for e, count, slack in [(0.0005,1390,.000570236982),(.002,1346,.000580717839),
                            (.01,1256,.000624695483),(.05,1120,.000816321873)]:
        dt = .004202
        b = .50125*math.sqrt(e*(2+e))
        pad = .002502+dt*(1+e)
        shift = pad+2*b*dt
        step = .494813/400
        slacks = []
        for d, i, j in product((.998034, 1., 1.004466), angles, angles):
            x, y = dt*polar(i), d+dt*polar(j)
            if not 1 <= abs(y-x) <= 1.0025:
                continue
            for f, sign, v in product((0,.2,.5,.8,1.2,pi/2,pi-.5,pi),
                                      (1,-1), (1,1j,-1,-1j)):
                t = complex((1+e)*math.cos(f), sign*math.sqrt(e*(2+e))*math.sin(f))
                z = (x+y+t*(y-x))/2+.002501*v
                a = abs(z.real-d/2)*.998034/d
                if a <= 400*step:
                    dist = max(0, min(399, int(a/step))*step-shift)
                    h = pad+b*math.sqrt(1-(2*dist/(.998034*(1+e)))**2)
                    slacks.append(h-abs(z.imag))
        print(f"diagnostic ellipse: eta={e} n={len(slacks)} min={min(slacks):.12f}")
        check(len(slacks) == count and round(min(slacks),12) == slack, "ellipse sample")


def hex_check():
    """Check the finite Hex dichotomy with all four corners included."""
    for n in range(1,5):
        moves = [(1,0),(-1,0),(0,1),(0,-1),(-1,1),(1,-1)]
        board = set(product(range(n),repeat=2))
        adj = {(i,j): {(i+a,j+b) for a,b in moves} & board for i,j in board}

        def crosses(sites, axis):
            seen = {p for p in sites if p[axis] == 0}
            todo = list(seen)
            while todo:
                p = todo.pop()
                if p[axis] == n-1:
                    return True
                new = (adj[p] & sites)-seen
                todo.extend(new)
                seen.update(new)
            return False

        count = 0
        for mask in range(1 << (n*n)):
            opened = {p for p in board if mask & (1 << (p[0]*n+p[1]))}
            lr = crosses(opened,0)
            check(lr != crosses(board-opened,1), "Hex dichotomy")
            count += lr
        check(count*2 == 1 << (n*n), "rhombus probability")
        print(f"Hex n={n}: {count}/{2**(n*n)} open LR, opposite closed TB in complement")


def pin_check(directory, rows):
    # Read data only. Use Git blob IDs from the tree at the stated commit.
    ids = {
        "verify.py": "7d70655a770b9a7d2ea2d4918496940989fa849c",
        "proof.md": "87f1800c047d962d79bcabfe6d71952faab02270",
        "verify.sh": "86ea84b2a896ce996f958842c25a99a4be0baf99",
        "certificate.json": "e2e8e726282cc74880a614ad47f96370edcc6578",
        "check_output.txt": "be35586c0e17e5c5d2ca76bf8ca3e55a89d43394",
    }
    data = {}
    for name, expected in ids.items():
        path = directory/name
        check(not path.is_symlink() and path.is_file(), "missing or symlink "+name)
        blob = path.read_bytes()
        digest = sha1(b"blob %d\0" % len(blob)+blob).hexdigest()
        check(digest == expected, "pin mismatch "+name)
        if name.endswith((".json", ".txt")):
            data[name] = json.loads(blob, parse_float=F)
    cert = data["certificate.json"]["certificate"]
    table = [(e["i"], e["eta"]*MICRO, e["M_lower"], e["p_upper"])
             for e in cert["sample_profile"]]
    check(table == rows, "profile mismatch")
    check(data["check_output.txt"]["rho_upper"] == cert["rho_upper"] == "0.99869533",
          "rho mismatch")
    print("PASS read-only pin comparison: 5 digests and all 9 profile rows")


def reject(name, fn, expected):
    try:
        fn()
    except Failure as error:
        if not str(error).startswith(expected):
            raise
        print(f"EXPECTED FAIL {name}: {error}")
        return
    raise Failure("mutation survived: "+name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pinned-dir", type=Path)
    args = parser.parse_args()
    print("PC-8524 / #4112 independent verification, Python standard library")
    g = cover(889)
    check(rounded(g, 10) == "0.0000023588", "margin")
    print("2000 cover cells, minimum certified margin", g.show(24))
    c = cardy()
    total, rows = cost(*moduli(), c)
    mu = F(8206, MICRO)
    rho = contraction(total, mu)
    gamma = exponent(mu)
    check(rounded(rho, 8, True) == "0.99869533" and rounded(gamma,7) == "0.0013600"
          and rounded(1+gamma,7) == "1.0013600", "final roundings")
    print("rho", rho.show(24), "gamma", gamma.show(24))
    print("1+gamma", (1+gamma).show(24), "excess over 1.00136",
          (gamma-iv(".00136")).show(24))
    toy()
    hex_check()
    sample_checks()
    if args.pinned_dir:
        pin_check(args.pinned_dir, rows)
    reject("N=888", lambda: cover(888), "cover fails")
    reject("mu=0.008209", lambda: contraction(total,F(8209,MICRO)), "rho not below")
    reject("mu=0.008205", lambda: exponent(F(8205,MICRO)), "exact power")
    reject("reuse witnesses", lambda: toy(False), "toy counts 46,63,63")
    reject("rounded strict comparison", lambda:
           check(iv("1.0013600") > iv("1.00136"), "equal decimals"), "equal decimals")
    print("PASS numerical inequalities and 5 negative controls")


if __name__ == "__main__":
    main()
