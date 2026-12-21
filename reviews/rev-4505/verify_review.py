#!/usr/bin/env python3
"""Offline independent checks for PC-1362 #4505. Standard library, Python >=3.9.

Run python3 -B verify_review.py. Optional --pinned-dir DIR checks the eight
published files against the fixed manifest and trace. Never executes their code.
--mutate NAME runs a single negative control and should exit 1.
"""
import argparse
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import product
import json
from math import comb, isqrt, prod
from pathlib import Path
import sys


class Rejected(Exception):
    pass


def require(ok, what):
    if not ok:
        raise Rejected(what)


def provenance(folder):
    def read(name):
        file = folder / name
        require(file.is_file() and not file.is_symlink(), "missing or linked " + name)
        return file.read_bytes()

    manifest = read("SHA256SUMS")
    require(sha256(manifest).hexdigest() ==
            "536e9b764fd3af354f5eabe62987d5dc773ab2bfc142cdf0de0c0c1344a216de",
            "manifest differs from pin")
    files = {}
    for entry in manifest.decode().splitlines():
        digest, name = entry.split()
        files[name] = read(name)
        require(sha256(files[name]).hexdigest() == digest, "digest " + name)
    snapshots = set()
    runs = 0
    for line in files["trace.jsonl"].splitlines():
        rec = json.loads(line)
        if rec["event"] == "technical snapshot":
            name = rec["name"]
            require(rec["text"].encode() == files[name] and
                    sha256(files[name]).hexdigest() == rec["sha256"], "snapshot " + name)
            snapshots.add(name)
        if rec["event"] == "reproduction":
            require(rec["exit"] == 0 and rec["output"].encode() == files["checks.txt"]
                    and rec["script_sha256"] == sha256(files["check.py"]).hexdigest(),
                    "trace replay")
            runs += 1
    require((len(files), len(snapshots), runs) == (7, 5, 2), "trace counts")
    print("PASS pin, seven digests, five snapshots and two archived outputs")


# Condition on everything except the two outside groups in each layer.
# Local spins in order are (left neighbour, i, i+1, right neighbour).
def exchange(s, chi):
    a, b, c, d = s
    return a, chi*c, chi*b, d


@lru_cache(None)
def conditional(s, h, bad=False):
    n = 1 + h  # outer bond multiplicity for central parity h
    active = [s[i]*s[i+1] == (2*h-1) for i in (0, 2)]
    # Numerators on common denominator 4**(2*n), indexed by all outer labels.
    return tuple(prod((1 + 2*bit if active[j//n] and not bad else 2)
                      for j, bit in enumerate(bits))
                 for bits in product((0, 1), repeat=2*n))


@lru_cache(None)
def local_gibbs(s, h):
    # Direct exp(-H) times 2 per label, enumerated by the number of
    # high active labels. Central bonds are held fixed in both directions.
    n = 1+h
    active = [k for k in range(2*n)
              if s[2*(k//n)]*s[2*(k//n)+1] == (-1)**(1-h)]
    return [2**(2*n-len(active))*3**sum(bits[k] for k in active)
            for bits in product((0, 1), repeat=2*n)]


def joint(mutation):
    patterns = list(product((-1, 1), repeat=4))
    cases = 0
    for h, a, b in product((0, 1), patterns, patterns):
        aa = exchange(a, 1)
        bb = exchange(b, 1 if mutation == "unsigned" else -1)
        require(exchange(aa, 1) == a and exchange(bb, -1) == b, "signed involution")
        for old, new in ((a, aa), (b, bb)):
            require(old[1]*old[2] == new[1]*new[2], "central weights")
        # Joint row after one tick. Check each marginal by summing over the other.
        u, v = conditional(aa, h), conditional(bb, h, mutation == "fair-outer")
        den = 4**(2*(h+1))
        row = [x*y for x in u for y in v]
        rev = [x*y for x in conditional(a, h) for y in conditional(b, h, mutation == "fair-outer")]
        require(sum(row) == sum(rev) == den**2, "joint row sums")
        # Detailed balance is an identity of two outer products. Checking the
        # two factors with fixed normalization proves all old/new label pairs.
        require(row == [x*y for x in local_gibbs(aa, h) for y in local_gibbs(bb, h)]
                and rev == [x*y for x in local_gibbs(a, h) for y in local_gibbs(b, h)],
                "joint Gibbs flux")
        require([sum(row[j:j+len(v)]) for j in range(0, len(row), len(v))] ==
                [den*x for x in u] and
                [sum(row[j::len(v)]) for j in range(len(v))] == [den*y for y in v],
                "shared marginal")
        cases += 1
    return f"{cases} joint spin/parity cases, both conditional flux factors and marginals"


def spin_test(mutation):
    # Backward generator on point observables, without forward mass propagation.
    n = 6
    states = list(product((-1, 1), repeat=n))
    moments = {}
    for s in states:
        edges = [s[i]*s[(i+1) % n] for i in range(n)]
        active = [(1+(-1)**i*z)//2 for i, z in enumerate(edges)]
        c = [sum(s[i]*s[(i+d) % n] for i in range(n)) for d in range(1, n)]
        alt = sum((-1)**i*z for i, z in enumerate(edges))
        count = sum((2-i%2)*f for i, f in enumerate(active))
        require(4*count == 3*n+c[0]+3*alt, "energy multiplicities")
        moments[s] = c + [alt]
    for chi in (1, -1):
        r = F(8, 7) if chi == 1 else F(6, 5)
        for s in states:
            values = moments[s]
            deriv = [0]*n
            hazards = [0]*n
            for i in range(n):
                j, left = (i+1) % n, (i-1) % n
                swapped = list(s)
                swapped[i], swapped[j] = chi*s[j], chi*s[i]
                events = [(tuple(swapped), 1, [left, j]),
                          (s, F(11+i, 10), [i])]
                for sign in (-1, 1):
                    events.append((s[:i]+(sign,)+s[i+1:], r/2, [left, i]))
                for new, rate, refreshed in events:
                    for k in range(n):
                        deriv[k] += rate*(moments[new][k]-values[k])
                        if k in refreshed:
                            hazards[k] += rate
                        else:
                            require(s[k]*s[(k+1) % n] == new[k]*new[(k+1) % n],
                                    "unrefreshed group changed activity")
            for i, hazard in enumerate(hazards):
                require(hazard == 2*r+(1 if mutation == "lost-exchange" else 2)
                        + F(11+i, 10), "residual lifetime")
            require(deriv[-1] == -(2*r+2)*values[-1], "alternating mode")
            for i, x in enumerate(values[:-1]):
                neighbours = [values[j] for j in (i-1, i+1) if 0 <= j < n-1]
                rhs = 2*chi*sum(neighbours) - 2*(r+len(neighbours))*x
                require(deriv[i] == rhs, "finite separation generator")
    for b in (2, 3):
        # Direct sum over spins, with labels integrated by their partition weights.
        w = (F(3, 2)**b + F(1, 2)**b)/2
        mass = {s:w**sum(2-i%2 for i in range(n)
                        if s[i]*s[(i+1) % n] == (-1)**i) for s in states}
        p, q = (w*w-1)/(w*w+1), (w-1)/(w+1)
        edges = [p, -q]*3
        for d in range(1, n):
            for i in range(n):
                observed = sum(m*s[i]*s[(i+d) % n] for s, m in mass.items())/sum(mass.values())
                arc = (edges*2)[i:i+d]
                rest = (edges*2)[i+d:i+n]
                pred = prod(arc) if mutation == "unconditioned" else (
                    (prod(arc)+prod(rest))/(1+prod(edges)))
                require(observed == pred, "conditioned Gibbs arc")
    return "six-site backward closure on 128 spin/sign cases, nonunit resets, 60 Gibbs arcs"


# Positive rational series. Round only the endpoints used in exp, to keep
# denominators small. No reliance on binary floating point or the submitted I.
def log_bounds(m):
    # -log(1 - 1/m)
    s = sum(F(1, j*m**j) for j in range(1, 161))
    return s, s + F(1, 161*m**160*(m-1))


def exp_bounds(x, y):
    require(0 <= x <= y <= 4, "exp domain")
    base = 10**36
    a = F((x*base)//1, base)
    b = F(-((-y*base)//1), base)
    def partial(z):
        term = total = F(1)
        for k in range(1, 77):
            term *= z/k
            total += term
        return total, term
    low, _ = partial(a)
    high, last = partial(b)
    high += last*b/77/(1-b/78)
    return F((low*base)//1, base), F(-((-high*base)//1), base)


def enclose(pair, digits):
    a, b = pair
    n = 10**digits
    return f"[{a*n//1}, {-((-b*n)//1)}] / {n}"


def temperatures(mutation):
    a, b = log_bounds(2)
    c, d = log_bounds(3)
    l3, h3 = a+c, b+d
    require(0 < 3*l3/4-b < 3*h3/4-a < F(1, 7), "bath log mean")
    def partition(z):
        u, v = exp_bounds(c*z, d*z)
        g, h = exp_bounds(a*z, b*z)
        return (u+1/h)/2, (v+1/g)/2

    x = F(1, 8)
    unit = 10**27
    y = F(isqrt(5*unit**2), unit)-2
    yy = y+F(1, unit)
    require(y*y+4*y < 1 < yy*yy+4*yy, "positive root")
    rs = []
    for lo, hi, left in [(x, x, 20937289496), (y, yy, 27830366719)]:
        lower, upper = F(left, 10**10), F(left+1, 10**10)
        require(2 < lower < upper < 3 and
                partition(lower)[1] < (1+lo)/(1-lo) <=
                (1+hi)/(1-hi) < partition(upper)[0], "Gibbs temperature brackets")
        u, v = exp_bounds(l3*lower, h3*upper)
        rl, rh = l3*(u/(1+u)-F(3, 4)), h3*(v/(1+v)-F(3, 4))
        require(0 < rl <= rh < F(1, 4), "thermal increment")
        rs.append((rl, rh))
    def f(q):
        return (1+q)/(1+q*q)
    def p(q):
        return 2*q/(1+q*q)
    factor = 1 if mutation == "one-even" else 2
    def abs_det(j, z):
        return factor*rs[0][j]*rs[1][j]*(1+x)*(1+z)*(f(z)-f(x))
    small, big = abs_det(0, y), abs_det(1, yy)
    require(6905843 < small*10**9 <= big*10**9 < 6905844, "label determinant")
    rows = [(factor*r*(1+p(z)), r*(1+z)) for z, (_, r) in zip((x, yy), rs)]
    inv = max(map(sum, zip(*rows)))/small
    require(all(0 < t < 1 for row in rows for t in row) and inv < 400,
            "inverse infinity norm")
    require(F(1, 7)*(1+3)+F(1, 4)*6 < 10, "uniform H")
    def numerator(q):
        return q*(1+4*q-q*q)
    def denom(q):
        return 2*(1+3*q*q)
    kx = numerator(x)/denom(x)
    ratio = numerator(y)/denom(yy)/kx, numerator(yy)/denom(y)/kx
    require(2155092442 < ratio[0]*10**9 <= ratio[1]*10**9 < 2155092443,
            "edge ratio")
    require(x*(1-4*x-x*x)/denom(x) > 0 and 0 < p(y)*y < p(yy)*yy < 1,
            "edge signs")
    return ("both beta brackets, det L "+enclose((-big, -small), 9)+
            f", ||inverse||_inf < {1+inv//1}, K- ratio "+enclose(ratio, 9))


def cubic(mutation):
    # Perturb the coefficients, then compare against the unperturbed factored
    # polynomial. This bounds a whole box independently of local inverses.
    delta = F(1, 10**18)
    eps = 400 * 3**7 * 6 * delta * 10
    require(eps == F(6561, 125000000000000) < F(1, 10**9), "epsilon")
    radius = 3*eps
    if mutation == "wide-box":
        radius *= 10**6
    nodes = [F(1, 6), F(1, 4), F(1, 3)]
    h = F(1, 1000)
    el, eh = exp_bounds(1, 1)
    require(1/el**2 < nodes[0]-h and nodes[-1]+h < 1/eh and
            all(y-x > 2*h for x, y in zip(nodes, nodes[1:])), "rate intervals")
    s = sum(nodes)
    t = sum(x*x for x in nodes)
    e2 = radius*(2*s+radius+1)/2
    e3 = radius*(3*s*s+3*s*radius+radius**2+3*(s+t+radius)+2)/6
    zmax = nodes[-1]+h
    err = radius*zmax**2+e2*zmax+e3
    signed = [side*(-1)**i * prod(x+side*h-y for y in nodes)
              for i, x in enumerate(nodes) for side in (-1, 1)]
    require(min(signed) > err, "cubic sign margin")
    require(min(signed) == h*(F(1, 12)**2-h*h) and err < F(2551, 10**13),
            "reported margin")
    return (f"epsilon {eps}, min |P0| {min(signed)}, "
            "max polynomial error < 2.551e-10")


def edge_test(mutation):
    # Exact rational trigonometric arguments t = tan(theta/2). Use the
    # half-angle recurrence T_j=cos((j+1/2)theta)/cos(theta/2).
    # The sum over j even/odd follows from their common two-step recurrence.
    for q, sign in product((F(1, 8), F(1, 5), F(9, 37)), (1, -1)):
        p = 2*q/(1+q*q)
        v, A = p*q, (p-q)/2
        for tangent in (F(0), F(1, 3), F(1), F(4), F(11)):
            C = (1-tangent*tangent)/(1+tangent*tangent)
            z = 2*(1-C)
            T = [1, 2*C-1]
            for j in range(2):
                T.append(2*C*T[-1]-T[-2])
            step = 4*C*C-2
            even, odd = [(T[i]-v*(T[i+2]-step*T[i]))/(1+v*step+v*v)
                         for i in (0, 1)]
            actual = A*even-sign*v*odd
            pred = ((1+v)*(A-sign*v)+v*(sign-A)*z)/((1+v)**2-v*z*(4-z))
            require(actual == pred, "cosine transform")
        # Fold the full-line walk across -1/2. Its leading image mass is
        # sum a_j. Its order 1/t term is sum a_j*(1/32-(j*j+(j+1)**2)/16).
        # a_{2k}=A*(-v)^k, a_{2k+1}=-sign*v*(-v)^k.
        m0, m1, m2 = 1/(1+v), -v/(1+v)**2, -v*(1-v)/(1+v)**3
        lead = (A-sign*v)*m0
        require(lead == q*(1-4*sign*q-q*q)/(2*(1+3*q*q)), "edge constant")
        moment = A*(8*m2+4*m1+m0)-sign*v*(8*m2+12*m1+5*m0)
        coeff = lead/32-moment/16
        slope = (v*(sign-A)+4*v*lead)/(1+v)**2
        require(coeff == slope/(2 if mutation == "double-slope" else 4)-lead/32,
                "Gaussian second moment")
    return "30 rational cosine tests and six image-walk leading/subleading pairs"


def nonsingular(matrix):
    for j in range(len(matrix)):
        k = next((i for i in range(j, len(matrix)) if matrix[i][j]), None)
        if k is None:
            return False
        matrix[j], matrix[k] = matrix[k], matrix[j]
        for i in range(j+1, len(matrix)):
            scale = matrix[i][j]/matrix[j][j]
            matrix[i] = [a-scale*b for a, b in zip(matrix[i], matrix[j])]
    return True


def jets(mutation):
    # After triangular elimination of t*exp(-2t), take two evaluations at
    # zero, two at T, one at 2T. T = D log(2) makes the matrix rational.
    for base, nums, weights in [(6, range(7, 12), [F(1, 5)]*5),
                                (32, [48, 40, 36, 34, 33], [F(1, 2**j) for j in range(1, 6)])]:
        nums = list(nums)
        if mutation == "duplicate-rate":
            nums[-1] = nums[0]
        mat = [[w*F(-a, base)**k/F(2**(a*m))
                for a, w in zip(nums, weights)]
               for m, k in [(0, 0), (0, 1), (1, 0), (1, 1), (2, 0)]]
        if mutation == "zero-value":
            mat[0] = [F(0)]*5
        require(nonsingular(mat), "jet rank")
    for j in (5, 8, 12):
        counts = [0]*(j+1)
        for k in range(1, 2**j+1):
            level = (k & -k).bit_length()
            counts[min(j, level-1)] += 1
        require(counts == [2**a for a in reversed(range(j))]+[1], "dyadic counts")
        # At zero the original derivative of order k is a finite sum of
        # geometric series, from expanding (1 + 2^-i)^k.
        for k in range(5):
            exact = sum(F(comb(k, a), 2**(a+1)-1) for a in range(k+1))
            approx = sum(F(c, 2**j)*(1+F(1, 2**(i+1)))**k
                         for i, c in enumerate(counts[:-1]))
            if mutation != "missing-tail":
                approx += F(1, 2**j)*F(3, 2)**k
            require(0 <= approx-exact <= F(1, 2**j)*(F(3, 2)**k-1),
                    "tail mass/jet bound")
    return "two exact 5x5 mixed jet ranks, three dyadic truncations through order four"


def walk(p, q, chi):
    # Uniformize the reflecting walk at rate 4, including the boundary self-loop.
    # After n steps starting from distance 1 only the first n+1 sites matter.
    n = 180
    v = p*q
    values = [(-v)**(j//2)*((p-q)/2 if j % 2 == 0 else -chi*v) for j in range(n+1)]
    initial = []
    while values:
        initial.append(values[0])
        values = [((values[i-1] if i else values[0])+values[i+1])/2
                  for i in range(len(values)-1)]
    out = []
    for t in (1, 2, 3):
        prob = D(-4*t).exp()
        ans = D(0)
        for j, value in enumerate(initial):
            ans += prob*value
            prob = prob*(4*t)/(j+1)
        require(prob/(1-D(4*t)/(n+2)) < D("1e-110"), "walk truncation")
        out.append(ans)
    return out


def invert_means(means, nodes):
    s, b, c = [3*a for a in means]
    e = (s*s-b)/2
    f = (c-s*b+e*s)/3
    def poly(z):
        return z*(z*(z-s)+e)-f
    roots = []
    for x in nodes:
        lo, hi = x-D(".001"), x+D(".001")
        require(poly(lo)*poly(hi) < 0, "numerical bracket")
        for _ in range(230):
            middle = (lo+hi)/2
            if poly(lo)*poly(middle) <= 0:
                hi = middle
            else:
                lo = middle
        roots.append((lo+hi)/2)
    return roots


def example(mutation):
    # Numerical cross-check only. Solve using unscaled energy residuals.
    with localcontext() as ctx:
        ctx.prec = 78
        ln2, ln3 = D(2).ln(), D(3).ln()
        bath = 3*ln3/4-ln2
        delta = D("1e-18")
        nodes = (D(1)/6, D(1)/4, D(1)/3)
        def means(group):
            return [sum(z**k for z in group)/3 for k in (1, 2, 3)]
        base = [means(nodes)]*2
        preps = []
        for q in (D(1)/8, D(5).sqrt()-2):
            p = 2*q/(1+q*q)
            l, h = D(2), D(3)
            for _ in range(250):
                z = (l+h)/2
                if (D("1.5")**z+D(".5")**z)/2 < (1+q)/(1-q):
                    l = z
                else:
                    h = z
            R = ln3*(1/(1+D(3)**(-z))-D(".75"))
            preps.append((p, q, R, {s:walk(p, q, s) for s in (1, -1)}))

        def G(prep, k, shifts, B):
            p, q, R, reflected = prep
            value = D(0)
            for sign, u, (even, odd) in zip((1, -1), shifts, (B, base)):
                decay = (-2*k*(1+u)).exp()
                fast = decay*D(-2*k).exp()
                adj = reflected[sign][k-1]*decay
                alt = (p+q)/2*fast
                memory = (1+p)/2*even[k-1] + (1+q)/4*odd[k-1]
                value += bath*(adj+3*alt)/4 + R*fast*memory
            return value

        worst = D(0)
        largest = D(0)
        for shifts in ((D(0), delta), (delta, D(0))):
            wanted = [[], []]
            for k in (1, 2, 3):
                equations = []
                for prep in preps:
                    p, q, R, _ = prep
                    target = G(prep, k, (D(0), D(0)), base)
                    residual = target-G(prep, k, shifts, base)
                    u = 0 if mutation == "omit-shift" else shifts[0]
                    equations.append(((1+p)/2, (1+q)/4,
                                      residual*D(k*(4+2*u)).exp()/R))
                (a, b, r), (c, d, s) = equations
                for parity, correction in enumerate(((r*d-b*s)/(a*d-b*c),
                                                      (a*s-c*r)/(a*d-b*c))):
                    require(abs(correction) < D("5.2488e-11"), "mean deviation")
                    wanted[parity].append(base[parity][k-1]+correction)
            roots = [invert_means(w, nodes) for w in wanted]
            largest = max(largest, max(abs(z.ln()-x.ln())
                                       for group in roots for z, x in zip(group, nodes)))
            realized = [means(group) for group in roots]
            for prep, k in product(preps, (1, 2, 3)):
                worst = max(worst, abs(G(prep, k, shifts, realized)
                                       - G(prep, k, (D(0), D(0)), base)))
        require(worst < D("1e-60"), "three-time energy residual")
        return (f"numerical A/B reconstruction, max label rate change {largest:.5E}, "
                f"max of 12 absolute residuals {worst:.4E}")


SUITES = (joint, spin_test, edge_test, temperatures, cubic, jets, example)
CONTROLS = {
    "unsigned": (joint, "signed involution"),
    "fair-outer": (joint, "joint Gibbs flux"),
    "lost-exchange": (spin_test, "residual lifetime"),
    "unconditioned": (spin_test, "conditioned Gibbs arc"),
    "double-slope": (edge_test, "Gaussian second moment"),
    "one-even": (temperatures, "label determinant"),
    "wide-box": (cubic, "cubic sign margin"),
    "duplicate-rate": (jets, "jet rank"),
    "zero-value": (jets, "jet rank"),
    "missing-tail": (jets, "tail mass/jet bound"),
    "omit-shift": (example, "three-time energy residual"),
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pinned-dir", type=Path)
    parser.add_argument("--mutate", choices=CONTROLS)
    args = parser.parse_args()
    if args.pinned_dir:
        provenance(args.pinned_dir)
    if args.mutate:
        test, _ = CONTROLS[args.mutate]
        print("SURVIVED", args.mutate, test(args.mutate))
        return
    for test in SUITES:
        print("PASS", test(None))
    for name, (test, reason) in CONTROLS.items():
        try:
            test(name)
        except Rejected as exc:
            if str(exc) != reason:
                raise
            print("EXPECTED FAIL", name, "-", exc)
        else:
            raise Rejected("mutation survived: "+name)
    print(f"PASS {len(SUITES)} independent suites and {len(CONTROLS)} negative controls")


if __name__ == "__main__":
    try:
        main()
    except Rejected as exc:
        print("FAIL", exc)
        sys.exit(1)
