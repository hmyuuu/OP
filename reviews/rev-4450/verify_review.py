#!/usr/bin/env python3
"""Independent dyadic check of #4450. Python >= 3.9, standard library only.

Default: compute the entire scalar certificate, auxiliary inequalities and
negative controls. --pinned-dir DIR also checks the eight original hashes.
--replay additionally runs a hash-checked copy in a disposable /tmp directory
provided by the caller, and compares individual coefficient enclosures.
No network, original files or trace data are needed for the default run.
"""
import argparse
import hashlib
import itertools
import json
import subprocess
import sys
from fractions import Fraction as Rat
from math import factorial, isqrt
from pathlib import Path


PIN = "7e5015b01b909ce5537fa80f7b6c2948a5163033"
MANIFEST = "403c18ee2b92ba3352681e445c72517dab14485ffac12f821f5a160e9349bbdf"
FILES = {"check.py", "checks.txt", "README.md", "proof.md", "review.md",
         "log.md", "trace.jsonl"}
RADIUS, JLOW = Rat(71, 20), Rat(1503, 625)
RATES = (2, 96, 90, 35, 4)
BINS, DEG = 96, 256
BITS = 1536
ONE = 1 << BITS


class Failure(Exception):
    pass


def need(ok, reason):
    if not ok:
        raise Failure(reason)


def reject(label, f):
    try:
        f()
    except Failure as err:
        print("REJECTED", label, "-", err)
        return
    raise Failure("undetected mutation " + label)


def ceil(a, b):
    return -((-a) // b)


class Box:
    """Closed interval with both endpoints scaled by ONE."""
    __slots__ = ("l", "u")

    def __init__(self, l, u):
        need(l <= u, "reversed endpoints")
        self.l, self.u = l, u

    @staticmethod
    def of(n):
        if isinstance(n, Box):
            return n
        need(isinstance(n, (int, Rat)), "inexact input")
        a, b = ONE * n.numerator, n.denominator
        return Box(a // b, ceil(a, b))

    def __add__(self, other):
        y = Box.of(other)
        return Box(self.l + y.l, self.u + y.u)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.u, -self.l)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        if isinstance(other, int):
            a, b = self.l * other, self.u * other
            return Box(min(a, b), max(a, b))
        y = Box.of(other)
        ends = (self.l*y.l, self.l*y.u, self.u*y.l, self.u*y.u)
        return Box(min(ends) >> BITS, -((-max(ends)) >> BITS))

    __rmul__ = __mul__

    def __truediv__(self, n):
        if isinstance(n, int):
            need(n > 0, "division by nonpositive integer")
            return Box(self.l // n, ceil(self.u, n))
        y = Box.of(n)
        need(y.l > 0, "division by interval containing zero or negative")
        return Box((self.l << BITS) // (y.u if self.l >= 0 else y.l),
                   ceil(self.u << BITS, y.l if self.u >= 0 else y.u))

    def sqrt(self):
        need(self.l >= 0, "negative radicand")
        return Box(isqrt(self.l << BITS), isqrt(self.u << BITS) + 1)

    def positive(self):
        return Box(max(0, self.l), max(0, self.u))

    def decimal(self, digits=16):
        scale = 10**digits
        def write(v):
            a, b = divmod(abs(v), scale)
            return ("-" if v < 0 else "") + f"{a}.{b:0{digits}d}"
        return "[" + write((scale*self.l) // ONE) + ", " + write(ceil(scale*self.u, ONE)) + "]"


unit = Box.of(1)
between = Box(0, ONE)


def bessel(n, x):
    # Starting with [0,1] at index M includes both consecutive truncations
    # M-1 and M. Alternation is only needed from the tail onward.
    M = 180
    need(x > 0 and x*x < 4*M*(M+n), "Bessel tail")
    arg = Box.of(x*x/4)
    val = between
    for k in range(M, 0, -1):
        val = 1 - (arg*val)/(k*(n+k))
    return val * Rat((x/2)**n, factorial(n))


def decay(x):
    # Enclose exp(-x/2^32) by Taylor polynomials of degree 63 and 64.
    y = x / (1 << 32)
    need(0 <= y.l <= y.u < ONE, "Taylor reduction")
    e = between
    for k in range(64, 0, -1):
        e = 1 - (y*e)/k
    for _ in range(32):
        e = e*e
    return e


# Polynomials are lists of coefficients in ascending order.
def add(*terms):
    out = [Box.of(0)] * max(map(len, terms))
    for p in terms:
        for k, c in enumerate(p):
            out[k] = out[k] + c
    return out


def product(*terms):
    p = [unit]
    for t in terms:
        q = [Box.of(0)] * (len(p)+len(t)-1)
        for i, a in enumerate(p):
            for j, b in enumerate(t):
                q[i+j] = q[i+j] + a*b
        p = q
    return p


def deriv(p):
    return [k*p[k] for k in range(1, len(p))]


def wronskian(p, q):
    return add(product(deriv(p), q), product([-1], p, deriv(q)))


def at_one(p, target):
    val = sum(p) - target
    need(val.l <= 0 <= val.u, "wrong untilted variance at z=1")


def rational_equation(a, X, offset=0):
    # D=1/T, A=DV, B=DW. Build each by clearing the five factors
    # BEFORE any series arithmetic. X is indexed starting at mode 1.
    factors = [[p+1, -p] for p in RATES]
    D = product(*factors)
    A = product([1-a-sum(X)], D)
    raw = Box.of(RADIUS**2/2)
    B = product([raw-sum(n*n*x for n, x in enumerate(X, 1))], D)
    for i, x in enumerate(X):
        rest = product(*(factors[:i]+factors[i+1:]))
        A = add(A, product([x], rest))
        B = add(B, product([(i+1+offset)**2*x], rest))
    at_one(D, 1)
    at_one(A, 1-a)
    at_one(B, raw)
    need(A[0].l > 0 and B[0].l > 0, "nonpositive variance at zero")
    # U F' = (C + d E) F, d=a h^2/2, F=sqrt(B/A) exp(-dD/A)/D.
    U = product([2], D, B, A, A)
    C = add(product([-2], deriv(D), B, A, A),
            product(D, A, wronskian(B, A)))
    E = product([-2], D, B, wronskian(D, A))
    need(len(U) == 21 and len(C) == len(E) == 20, "ODE dimensions")
    print("V(0)", (A[0]/D[0]).decimal(), "W(0)", (B[0]/D[0]).decimal())
    return U, C, E, D[0]/A[0], (B[0]/A[0]).sqrt()/D[0]


def masses():
    # Apply each geometric filter in turn, using (1+p) new[k] =
    # old[k] + p new[k-1]. This is independent of the ODE for F.
    t = [unit] + [Box.of(0)]*DEG
    for p in RATES:
        prev = Box.of(0)
        for i, term in enumerate(t):
            prev = t[i] = (term + p*prev)/(1+p)
    need(0 < sum(t).l <= sum(t).u < ONE, "truncated mass")
    return t


def crossings(ode, d):
    U, C, E, iv, scale = ode
    f = [scale*decay(d*iv)]
    rhs = [c+d*e for c, e in zip(C, E)]
    # n U_0 F_n = sum_{j=1..min(20,n)} (rhs_{j-1}-(n-j)U_j) F_{n-j}.
    # All terms in each dot product are accumulated in units of ONE^-2.
    # Establish positivity of each interval, without clipping the recurrence.
    need(f[0].l > 0 and U[0].l > 0, "nonpositive initial condition")
    for n in range(1, DEG+1):
        lo = hi = 0
        for j in range(1, min(20, n)+1):
            k = n-j
            x, y, v = rhs[j-1], U[j], f[k]
            left, right = x.l-k*y.u, x.u-k*y.l
            lo += left * (v.l if left >= 0 else v.u)
            hi += right * (v.u if right >= 0 else v.l)
        need(lo > 0, f"positivity unresolved for F[{n}]")
        coeff = Box(lo // (n*U[0].u), ceil(hi, n*U[0].l))
        need(coeff.l > 0, "insufficient dyadic precision")
        f.append(coeff)
    return f


def enclose_table(table, values, label):
    if table is None:
        return
    scale, lows, highs = table
    need(len(lows) == len(highs) == len(values), "table lengths")
    for i, v in enumerate(values):
        need(lows[i]*ONE <= v.l*scale and v.u*scale <= highs[i]*ONE,
             f"{label}[{i}] outside submitted interval")


def sum_bin(t, f, weight, mult=1):
    return weight*sum((x-mult*y).positive() for x, y in zip(t, f))


def threshold(v, target=Rat(11, 1000)):
    need(v.l*target.denominator > ONE*target.numerator,
         f"{v.decimal(12)} does not certify > {target}")


def rice_check(a, X, pi, observed):
    # Reconstruct the k=0 term at h=1 directly from a Gaussian density,
    # an absolute first moment, the circumference and the mass of the tilt.
    v, w, tilt = 1-a, Box.of(RADIUS**2/2), unit
    for n, (x, p) in enumerate(zip(X, RATES), 1):
        loss = (p*x)/(1+p)
        v -= loss
        w -= n*n*loss
        tilt /= 1+p
    density = decay(a/(2*v))/(2*pi*v).sqrt()
    velocity = (2*w/pi).sqrt()
    full = (2*pi)*tilt*density*velocity
    discrepancy = 2*observed-full
    need(discrepancy.l <= 0 <= discrepancy.u, "inconsistent Gaussian crossing moment at k=0")


def lower_bound(tables, pi):
    def root_test(x):
        need(x*x < 8 and bessel(0, x).l > 0, "first-zero lower test failed")
    root_test(JLOW)
    J = [bessel(n, RADIUS) for n in range(6)]
    need(J[0].u < 0, "circle sign")
    print("J0(jlow)", bessel(0, JLOW).decimal(), "J0(r)", J[0].decimal())
    a, X = J[0]*J[0], [2*x*x for x in J[1:]]
    ode, t = rational_equation(a, X), masses()
    print("sum T[0:257]", sum(t).decimal())
    enclose_table(next(tables), t, "T")
    normal = Box.of(Rat(7, 11)).sqrt()/BINS
    prob = doubled = first = Box.of(0)
    widest = 0
    for i in range(BINS, 5*BINS):
        d = a*Rat(i*i, 2*BINS**2)
        f = crossings(ode, d)
        if i == BINS:
            rice_check(a, X, pi, f[0])
            reject("quarter-count in place of half", lambda: rice_check(a, X, pi, f[0]/2))
        total = Box.of(RADIUS)/(2*(1-a)).sqrt()*decay(d/(1-a))
        need(sum(f).u < total.l, "truncated crossing mass exceeds unmarked expectation")
        enclose_table(next(tables), f, f"F at i={i}")
        widest = max(widest, max(z.u-z.l for z in f))
        weight = normal*decay(Box.of(Rat((i+1)**2, 2*BINS**2)))
        prob += sum_bin(t, f, weight)
        doubled += sum_bin(t, f, weight, 2)
        first += sum_bin(t[:1], f[:1], weight)
        if (i+1) % BINS == 0:
            print("sum (5) through", (i+1)//BINS, prob.decimal())
    need(widest*10**20 < ONE, "independent interval widths")
    print("F coefficients", 4*BINS*(DEG+1), "max width < 2^" + str(widest.bit_length()-BITS))
    conversion = Rat(4)/(RADIUS-JLOW)**2
    nu = prob*conversion
    print("certified expression 4*(5)/(r-2.4048)^2", nu.decimal())
    threshold(prob, Rat(367628, 10**8))
    threshold(nu, Rat(1121, 100000))
    threshold(nu)
    need(Rat(11, 1000) > 79*Rat(139, 10**6), "baseline ratio")
    print("PASS lower bound including strict > 0.01121 and > 79 times baseline")
    reject("jlow=2.405", lambda: root_test(Rat(481, 200)))
    reject("use (n+1)^2 for changed modes", lambda: rational_equation(a, X, 1))
    reject("replace half-count by full count", lambda: threshold(doubled*conversion))
    reject("retain only k=0", lambda: threshold(first*conversion))
    reject("drop one folded-normal sign", lambda: threshold(nu/2))
    reject("raise target to 0.01122", lambda: threshold(nu, Rat(1122, 100000)))


def comparison():
    # Machin formula with alternating rational remainders.
    def atan_inv(n):
        s = sum(Rat((-1)**i, (2*i+1)*n**(2*i+1)) for i in range(36))
        return Box.of(s) + between*Rat(1, 73*n**73)

    pi = 16*atan_inv(5) - 4*atan_inv(239)
    need(3*ONE < pi.l and 7*pi.u < 22*ONE, "pi bounds")

    def normal_tail(t):
        # Integral of exp(-x^2/2) from 0 to t, expanded at zero.
        need(0 < t.l and t.u < 4*ONE, "normal tail series")
        y = t*t/2
        s = between/161
        for k in range(79, -1, -1):
            s = unit/(2*k+1) - (s*y)/(k+1)
        return unit/2 - t*s/(2*pi).sqrt()

    r, t = Rat(19, 5), Box.of(Rat(67, 20))
    j = bessel(0, r)
    x = t/(1-j*j).sqrt()
    val = (normal_tail(t) - Box.of(r)/Box.of(2).sqrt()*normal_tail(x)) * (32/r**2)
    need(j.u < 0 and 1000*x.l > 3659*ONE, "baseline arguments")
    threshold(val, Rat(139, 10**6))
    print("Ingremeau-Rivera unrounded expression r=3.8, T=3.35", val.decimal())
    return pi


def matchings(exits):
    """Partial pairings. Unpaired exits reach the physical boundary."""
    if not exits:
        yield ()
        return
    yield from matchings(exits[1:])
    for i in range(1, len(exits)):
        for rest in matchings(exits[1:i] + exits[i+1:]):
            yield ((exits[0], exits[i]),) + rest


def loops(n, edges):
    # Degrees <= 2, with parallel edges allowed. Each cycle adds one
    # independent redundant edge, including a cycle of length two.
    reps = list(range(n))
    result = 0
    for i, j in edges:
        a, b = reps[i], reps[j]
        if a == b:
            result += 1
        else:
            reps = [a if r == b else r for r in reps]
    return result


def polynomial_checks():
    # For n>=4 the tail of exp(1) starting at 1/4! has ratio <=1/5.
    e_upper = sum(Rat(1, factorial(i)) for i in range(4)) + Rat(5, 4*24)
    need(e_upper < Rat(11, 4) and (e_upper/4)**8 < Rat(1, 10), "eta for R>=2")
    need(Rat(1, factorial(4)) < Rat(1, 10), "eta for R=1")
    need(2*707**2 < 1000**2 and 174**2 > 3*100**2 and 707-174 > 500,
         "covariance triangle bound")
    need(2*3 > 4 and 8**2*3 < 16**2, "density or interior moment bound")
    # Coefficients of R^2 and R in (6), after removing pi*eta.
    def budget(area, perimeter, final):
        need(area**2 >= 8**2*3 and area >= 0, "two determinant terms")
        need(perimeter >= 2*(2+2), "missing boundary charge at R=1")
        need(4*(area+perimeter) <= final, "window scaling of claimed bound")
    budget(16, 8, 96)
    # Units sqrt(2)/R. Crossings = sqrt(2)*R. Half of these times 4/R^2.
    def window(center, radius):
        need(center-radius <= 0 and center+radius >= 4*Rat(1, 2),
             "interval misses a window-bias endpoint")
    window(1, 1)
    # Interior saddle and boundary cut/join. Birth/death costs at most one
    # by the local normal forms and has no exterior matching to enumerate.
    for n, left, right, count in [(4, ((0,1), (2,3)), ((0,3), (1,2)), 10),
                                  (2, ((0,1),), (), 2)]:
        changes = [loops(n, ext+right)-loops(n, ext+left)
                   for ext in matchings(tuple(range(n)))]
        need(len(changes) == count and max(map(abs, changes)) == 1, "surgery bound")
        print(f"exit count {n}, outside matchings {count}, signed changes {sorted(set(changes))}")
    print("PASS eta, covariance, moment, event and window constants")
    for r in (1, 2, 5, 10, 100):
        m = 4*r+1
        eta = Rat(r**(4*r), factorial(4*r))
        need(2*m+1 == 8*r+3 and eta < Rat(1, 10), "sample polynomial size")
        need(all(Rat(r**k, factorial(k)) <= eta for k in (m-1, m, m+1)), "sample jets")
        rad = Box.of(2).sqrt()/r + Box.of(96*Rat(22, 7)*eta)
        print(f"R={r}, m={m}, inputs={2*m+1}, radius using 22/7 {rad.decimal(10)}")
    reject("delete boundary term", lambda: budget(16, 0, 96))
    reject("use 95 with unchanged 16+8 budget", lambda: budget(16, 8, 95))
    reject("remove midpoint correction", lambda: window(0, 1))


def check_pin(path):
    def read(name):
        file = path/name
        need(not file.is_symlink(), "links are not pinned files")
        return file.read_bytes()

    data = read("SHA256SUMS")
    need(hashlib.sha256(data).hexdigest() == MANIFEST, "manifest mismatch")
    pinned = {}
    print("commit", PIN)
    print("SHA256SUMS", MANIFEST)
    for line in data.decode("ascii").splitlines():
        digest, name = line.split()
        need(name in FILES, "unknown file")
        blob = read(name)
        need(hashlib.sha256(blob).hexdigest() == digest, "hash mismatch " + name)
        print("OK", name, digest)
        pinned[name] = blob
    need(set(pinned) == FILES, "incomplete pin")
    trace = [json.loads(line) for line in pinned["trace.jsonl"].splitlines()]
    snapshots = [a for a in trace if a["event"] == "technical snapshot"]
    for a in snapshots:
        need(hashlib.sha256(a["text"].encode()).hexdigest() == a["sha256"], "trace hash")
    latest = {a["name"]: a["text"].encode() for a in snapshots}
    need(all(pinned[n] == b for n, b in latest.items()), "latest snapshots")
    replayed = [a for a in trace if a["event"] == "reproduction"]
    need(all(a["output"].encode() == pinned["checks.txt"] and a["exit"] == 0
             and a["script_sha256"] == hashlib.sha256(pinned["check.py"]).hexdigest()
             for a in replayed), "recorded output")
    print("trace records", len(trace), "snapshots", len(snapshots), "reproductions", len(replayed))
    return pinned


# Only used on request after authenticating the complete pin. Feed the
# already-verified bytes over stdin. Keep the submitted stdout separate.
DRIVER = """
import sys, json
ns = {"__name__": "pinned"}
exec(compile(sys.stdin.buffer.read(), "check.py", "exec"), ns)
if sys.argv[1] == "capture":
    original = ns["pgf"]
    def observe(*args):
        pair = original(*args)
        print(json.dumps((ns["Q"], *pair)), file=sys.stderr)
        return pair
    ns["pgf"] = observe
else:
    ns["K"] = 0
ns["main"]()
"""


def replay(path, pinned):
    need(path.is_absolute() and ".." not in path.parts and
         (path.parts[1:2] == ("tmp",) and len(path.parts) > 2 or
          path.parts[1:3] == ("private", "tmp") and len(path.parts) > 3),
         "use an absolute disposable /tmp copy for --replay")
    def run(mode):
        return subprocess.run([sys.executable, "-IBS", "-c", DRIVER, mode],
                              input=pinned["check.py"], capture_output=True, cwd=path,
                              timeout=300)
    result = run("capture")
    need(result.returncode == 0 and result.stdout == pinned["checks.txt"], "replay mismatch")
    print("Observed replay stdout (unchanged pgf results)")
    print(result.stdout.decode(), end="")
    raw = result.stderr.splitlines()
    need(len(raw) == 1+4*BINS, "unexpected table count")
    mutant = run("K=0")
    print("Pinned in-memory K=0 control stdout")
    print(mutant.stdout.decode(), end="")
    need(mutant.returncode == 1 and mutant.stderr.rstrip().endswith(b"AssertionError")
         and b"result.lo*1000" in mutant.stderr and b"nu at least" in mutant.stdout,
         "K=0 mutation failed for an unexpected reason or survived")
    print("REJECTED pinned K=0, exit 1 at final threshold assertion")
    return map(json.loads, raw)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pinned-dir", type=Path)
    parser.add_argument("--replay", action="store_true")
    args = parser.parse_args()
    need(not args.replay or args.pinned_dir is not None, "--replay requires --pinned-dir")
    tables = itertools.repeat(None)
    if args.pinned_dir:
        pinned = check_pin(args.pinned_dir)
        if args.replay:
            tables = replay(args.pinned_dir, pinned)
    print("Independent calculation, dyadic bits", BITS)
    pi = comparison()
    lower_bound(tables, pi)
    if args.replay:
        need(next(tables, None) is None, "unconsumed tables")
        print("PASS all", (DEG+1)*(1+4*BINS), "independent intervals inside submitted intervals")
    polynomial_checks()
    print("PASS numerical checks and negative controls. See review.md for the analytic arguments.")


if __name__ == "__main__":
    try:
        main()
    except Failure as exc:
        sys.exit("FAIL " + str(exc))

