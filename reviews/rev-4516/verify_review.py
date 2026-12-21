#!/usr/bin/env python3
"""Independent PC-677 / #4516 finite checks. Python 3.9+, standard library.

No network, file writes or imports from the submission. --pinned-dir reads
the eight files in pc-677-timed-visits to check integrity and trace consistency.
--test-pinned also sends four mutations of the hash-checked source to isolated
interpreter subprocesses via stdin. The original files are never changed.
The independent controls exercise the same predicates as the positive cases.
"""
import argparse
from bisect import bisect_right
import hashlib
import json
import subprocess
import sys
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import product
from math import exp, isclose, log, tanh
from pathlib import Path
from random import Random

MANIFEST = "71fc41fda8b72717ddfcc5518d4f2f8cb6d0dec5b6edaa005227adb4f06aae5b"
C = F(129, 64)
ONE = F(1)


class Mismatch(AssertionError):
    pass


def require(condition, reason):
    if not condition:
        raise Mismatch(reason)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def inspect_pins(folder, test):
    def read(name):
        path = folder / name
        require(not path.is_symlink() and path.is_file(), "need regular file " + name)
        return path.read_bytes()

    manifest = read("SHA256SUMS")
    require(digest(manifest) == MANIFEST, "unexpected pinned manifest")
    print("Manifest SHA256", MANIFEST)
    files = {}
    for row in manifest.decode().splitlines():
        checksum, name = row.split()
        files[name] = read(name)
        require(digest(files[name]) == checksum, name + " hash")
        print("OK", checksum, name)
    records = [json.loads(row) for row in files["trace.jsonl"].splitlines()]
    notes, snapshots, runs, latest = 0, 0, 0, {}
    for x in records:
        if x["event"] == "derivation note":
            require(digest(x["text"].encode()) == x["sha256"], "derivation note hash")
            notes += 1
        if x["event"] == "technical snapshot":
            data = x["text"].encode()
            require(digest(data) == x["sha256"], "trace snapshot hash")
            latest[x["name"]] = data
            snapshots += 1
        if x["event"] == "reproduction":
            require(x["exit"] == 0 and x["script_sha256"] == digest(files["check.py"])
                    and x["output"].encode() == files["checks.txt"], "trace reproduction")
            runs += 1
    require((len(records), notes, snapshots, len(latest), runs) == (32, 6, 8, 5, 2), "trace counts")
    require(all(files[k] == v for k, v in latest.items()), "last snapshots")
    print("PASS trace: 32 entries, 6 notes, 8 snapshot digests, 5 final files, 2 recorded runs")
    if test:
        pinned_mutations(files["check.py"].decode(), records[8]["text"])
    return files["checks.txt"].decode().splitlines()


def pinned_mutations(source, earlier):
    cases = [
        ("restore trace line 9 metric defect", 53, "tr(rev)", "rev", 53),
        ("reverse the damping correction", 40, "/a**", "*a**", 47),
        ("omit transition-mean derivative", 102, "gp+lam", "lam", 107),
        ("halve the decoded odd value", 113, "0.5*log", "0.25*log", 130),
    ]
    for name, line, old, new, fail in cases:
        lines = source.splitlines(True)
        require(lines[line-1].count(old) == 1, "mutation anchor")
        lines[line-1] = lines[line-1].replace(old, new)
        test = "".join(lines)
        if line == 53:
            require(test == earlier, "previous snapshot reproduction")
        result = subprocess.run([sys.executable, "-I", "-B", "-"], input=test,
                                capture_output=True, text=True, timeout=30)
        print(name, "exit", result.returncode)
        print(result.stdout, end="")
        print(result.stderr, end="")
        require(result.returncode == 1 and f"line {fail}," in result.stderr
                and result.stderr.strip().endswith("AssertionError"), "unexpected result for "+name)
    print("PASS 4/4 submitted-code mutants rejected at the expected assertions")


def dot(v, w):
    return sum((a*b for a, b in zip(v, w)), F(0))


def transpose(a):
    return [list(col) for col in zip(*a)]


def matvec(a, v):
    return [dot(row, v) for row in a]


def matmul(a, b):
    return transpose([matvec(a, v) for v in transpose(b)])


def basis(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]


def toeplitz(lags):
    return [[lags[abs(i-j)] for i in range(len(lags))] for j in range(len(lags))]


def solve(a, b):
    """Exact LDL^T and two triangular solves, also certifying strict positivity."""
    n, L, D = len(a), basis(len(a)), []
    require(a == transpose(a), "nonsymmetric matrix")
    for i in range(n):
        for j in range(i+1):
            x = a[i][j] - sum(L[i][k]*D[k]*L[j][k] for k in range(j))
            if i == j:
                require(x > 0, "nonpositive LDL pivot")
                D.append(x)
            else:
                L[i][j] = x / D[j]
    y, z = [], [F(0)]*n
    for i in range(n):
        y.append(b[i] - dot(L[i][:i], y))
    for i in reversed(range(n)):
        z[i] = y[i]/D[i] - sum(L[j][i]*z[j] for j in range(i+1, n))
    require(matvec(a, z) == b, "LDL residual")
    return z


def oscillator(lags, a, fault=""):
    """Split off the DC atom first. Realize only the residual in dimension m-1."""
    m = len(lags)
    E = toeplitz([v*(a**j if fault == "damping" else a**(-j))
                  for j, v in enumerate(lags)])
    h = solve(E, [ONE]*m)
    S = sum(h)
    atom = ONE/S
    K = [[v-atom for v in row] for row in E]
    require(matvec(K, h) == [0]*m and h[0] == h[-1] != 0, "residual null vector")
    if m == 1:
        require(K == [[0]] and S == 1, "scalar atom")
        return S, a
    n = m-1
    metric = [row[:n] for row in K[:n]]
    solve(metric, [ONE]*n)
    unit = basis(n)
    orbit = unit + [[-x/h[-1] for x in h[:-1]]]
    require(matmul(matmul(orbit, metric), transpose(orbit)) == K, "residual covariance")
    shift = transpose(orbit[1:])
    require(matmul(matmul(transpose(shift), metric), shift) == metric, "metric shift")
    # In the residual cyclic basis, the inverse sends e0 to the time-reflected
    # residual recurrence and e_j to e_(j-1). Reflect the orbit about e0.
    inverse = transpose([orbit[-1][::-1]] + unit[:-1])
    require(matmul(shift, inverse) == unit, "inverse recurrence")
    reflected = [[-v for v in unit[0]]]
    for _ in range(n-1):
        reflected.append(matvec(inverse, reflected[-1]))
    A = transpose(reflected)
    if fault == "parity":
        A = [[-v for v in row] for row in unit]
    require(matmul(A, A) == unit and matvec(A, unit[0]) == reflected[0]
            and matmul(matmul(transpose(A), metric), A) == metric, "readout reflection")
    require(matmul(matmul(A, shift), A) == inverse, "rotation reversed incorrectly")
    v = unit[0]
    for k, desired in enumerate(lags):
        require(a**k*(atom + dot(metric[0], v)) == desired, "wrong damped covariance")
        v = matvec(shift, v)
    return S, a**m*(atom + dot(metric[0], v))


def log_interval(a):
    """Rational enclosure for -log(a) from a positive atanh series."""
    t = (1-a)/(1+a)
    require(0 < t < 1, "log domain")
    low = 2*sum(t**j/j for j in range(1, 24, 2))
    return low, low + 2*t**25/(25*(1-t*t))


def check_cap(m, r, a, S, alpha, u, fault=""):
    d = 2*u*u
    c = d*(1-r)/(1+r)
    total = d+(m-1)*c
    cap = d+alpha*(total-d)
    charged = (1-alpha)*d+alpha*d*S
    lo, hi = log_interval(a)
    target = max(0, total-cap)/((m-1)*C)
    cost = (1-alpha)*c + alpha*lo*u*u*S
    if fault == "boundary":
        charged = d
    require(charged <= cap, "cap exceeded")
    require(charged + (m-1)*cost >= total, "stopped bound violated")
    require(target == (1-alpha)*c/C and target <= cost/C
            and cost/C <= target+alpha*hi*u*u*S/C, "cap interpolation")
    require(c/C-target == min(c, (cap-d)/(m-1))/C, "shortfall")


def gram_tests():
    count = caps = mixtures = 0
    for m, r in product((1, 2, 3, 4, 5, 7, 8, 9, 12), (F(1,10), F(1,2), F(4,5))):
        target = [r**k for k in range(m)]
        quad = sum(solve(toeplitz(target), [ONE]*m))
        require(quad == 1+(m-1)*(1-r)/(1+r), "unconditional Gaussian KL")
        for a in (F(7,8), F(99,100), F(999999,1000000)):
            S, nxt = oscillator(target, a)
            p = r/a
            require(S == 1+(m-1)*(1-p)/(1+p) and 1 <= S <= quad, "axis weight")
            expected = a if m == 1 else r**m + a**m*(1-p*p)
            require(nxt == expected > r**m, "first unmatched covariance")
            if m >= 2:
                for alpha, u in product((F(0), F(1,3), F(4,5), ONE), (ONE, F(-7,10))):
                    check_cap(m, r, a, S, alpha, u)
                    caps += 1
            count += 1
    for m, a in product((2, 3, 6, 10), (F(19,20), F(999,1000))):
        oscillator([(3*F(-3,5)**k + F(1,4)**k)/4 for k in range(m)], a)
        mixtures += 1
    print(f"PASS rational LDL and DC-atom split: {count} AR, {mixtures} mixtures, {caps} cap tests")


def examples(pinned):
    require(F(2,3)/C == F(128,387), "full rate")
    print("PASS exact C=129/64, intensity=256/129, full rate=128/387, D8=20/3")
    for j, a in enumerate((F(99,100), F(9999,10000), F(999999,1000000))):
        S, nxt = oscillator([F(1,2)**k for k in range(8)], a)
        lo, hi = (v*S/C for v in log_interval(a))
        require(nxt > F(69,100) and (j != 2 or hi < F(2,1000000)), "eight-visit claims")
        values = []
        for x, y, places in ((2*S, 2*S, 8), (lo, hi, 9), (nxt, nxt, 7)):
            scaled = round(x*10**places)
            require(scaled-F(1,2) < x*10**places <= y*10**places < scaled+F(1,2),
                    "rounding interval")
            values.append(f"{Decimal(scaled).scaleb(-places):.{places}f}")
        if pinned:
            for label, val in zip(("B", "rate", "next covariance"), values):
                require(label+"="+val in pinned[j+2], "pinned numeric text")
        print(f"PASS a={a} B={values[0]} rate={values[1]} lag8={values[2]} (rational enclosures)")


def ou_grid(q, n, u, fault=""):
    # Exact n-substep path KL including its initial term, by the *joint*
    # stationary OU covariance. q is the one-substep correlation.
    r = q**n
    g = [u*(q**i+q**(n-i))/(1+r) for i in range(n+1)]
    if fault == "constant":
        g = [u]*(n+1)
    diff = [x+y for x, y in zip(g, reversed(g))]
    path = dot(diff, solve(toeplitz([q**k for k in range(n+1)]), diff))/2
    require(path-2*u*u == 2*u*u*(1-r)/(1+r), "OU bridge loses information")


def ou_tests():
    for q, n, u in product((F(1,3), F(3,4), F(99,100)), (2, 5, 11), (ONE, F(-7,10))):
        ou_grid(q, n, u)
    # Independent Simpson error check. The integrand is a pure exponential.
    # Every pair of mesh cells has the same Simpson/exact integral ratio.
    with localcontext() as ctx:
        ctx.prec = 55
        largest = Decimal(0)
        for r, u in product(map(Decimal, ("0.1", "0.5", "0.8", "0.975")),
                            map(Decimal, ("1", "-0.7"))):
            lam = -r.ln()
            z = 2*lam/2048
            ratio = z*(1+4*z.exp()+(2*z).exp())/(3*((2*z).exp()-1))
            c = 2*u*u*(1-r)/(1+r)
            largest = max(largest, abs(c*(ratio-1)))
            require(lam*u*u > c, "constant cost")
        require(largest < Decimal("1e-11"), "Simpson tolerance")
        print(f"PASS 18 joint OU path KLs, 8 Simpson checks, max discretization error {largest:.4E}")


def arc(z, base, excess):
    # Integral of a symmetric unit-mass smooth bump supported in [1/4,3/4].
    if z <= .25:
        fraction = 0.
    elif z >= .75:
        fraction = 1.
    else:
        s = 2*z-.5
        left, right = exp(-1/s), exp(-1/(1-s))
        fraction = left/(left+right)
    return base*z + excess*fraction


def clocks(fault=""):
    a, b = F(1,32), F(7,16)
    bases = [b-a, 2*a, b-a, 1-2*b]
    require(bases == [F(k,64) for k in (26, 4, 26, 8)], "phase lengths")
    require(sum(bases)+1+2*F(1,128) == C and 4/C == F(256,129), "stationary mean")
    for odds, t in product((F(1,4), F(7,2), F(1000)), (F(1,10), ONE, F(10**6))):
        x, y = t*odds/(1+odds), t/(1+odds)
        require(x+y == t and x/y == odds, "flank inverse")
        marks = (x, F(1,256), y, F(3,256))
        backward = marks if fault == "flanks" else (y, marks[1], x, marks[3])
        for i, j in enumerate((2, 1, 0, 3)):
            base = float(bases[i])
            total = base+float(marks[i])
            times = [arc(k/128, base, float(marks[i])) for k in range(129)]
            require(all(x < y for x, y in zip(times, times[1:])), "clock monotonicity")
            for k, value in enumerate(times):
                opposite = arc(1-k/128, base, float(backward[j]))
                require(isclose(value+opposite, total, rel_tol=4e-15), "clock fails reversal")
    # Nonuniform operational occupation, local cost and clock values.
    weights = [F(1,4), F(1,2), F(1,4)]
    W, f = [ONE, F(3,2), F(65,16)], [F(0), F(3), F(7)]
    require(dot(weights, W) == C, "test clock mean")
    occupied = [p*w/C for p, w in zip(weights, W)] if fault != "tilt" else weights
    require(dot(occupied, [v/w for v, w in zip(f, W)]) == dot(weights, f)/C,
            "wrong physical occupation")


def decode(ticks):
    """Decode tanh(Y) as a rational number from complete anonymous gaps."""
    result = []
    for p, i, q in zip(ticks, ticks[1:], ticks[2:]):
        if 16 < i < 20 and min(p, q) > 104:
            result.append(F(p-q, p+q-208))
    return result


def cycle_tests(fault=""):
    # Physical times in units of 1/256. Two different odd paths on one
    # periodic even environment. Midpoint sampling integrates exactly here.
    T = [64, 256, 448]
    H, J = [3, 1, 2], [2, 3, 1]
    visits = [224+t+h for t, h in zip(T, H)]
    lengths = [v+32+j for v, j in zip(visits, J)]
    P = sum(lengths)
    require(F(P, 3*256) == C, "period")
    exits = [sum(lengths[:i])+visits[i] for i in range(3)]
    between = [b-a for a, b in zip(exits, exits[1:]+[exits[0]+P])]
    require(sum(between) == P, "exit partition")
    rates = [F(2), F(9), F(3)]
    charges = [F(n,256)*r for n, r in zip(between, rates)]
    sigma = dot(between, rates)/P
    event_mean = sum(charges)/3 if fault != "exit" else dot(charges, between)/P
    require(event_mean == C*sigma, "length-biased exits")
    for m in (2, 3, 5, 10):
        blocks = [sum(charges[(i+j)%3] for j in range(m-1)) for i in range(3)]
        require(sum(blocks)/3 == (m-1)*C*sigma, "multiple exit segments")
    tests, indices = 0, {}
    for shares in ((1, 3, 2), (3, 2, 1)):
        times, starts = [], []
        for i in range(12):
            h = i%3
            s = P*(i//3) + sum(lengths[:h])
            left = 104 + T[h]*shares[h]//4
            starts.append(s)
            times.extend((s, s+left, s+left+16+H[h], s+visits[h]))
        for w in (1, 174, 350, 637, 1058, P, 2*P+81):
            count = 0
            for j in range(P):
                # The window starts at j+1/2 and ends at j+w+1/2.
                t = times[bisect_right(times, j):bisect_right(times, j+w)]
                gaps = [b-a for a, b in zip(t, t[1:])]
                keep = [i for i, s in enumerate(starts) if j < s and s+visits[i%3] <= j+w]
                if fault == "crop":
                    keep = [i for i, s in enumerate(starts) if j < s <= j+w]
                truth = [F(shares[i%3]-2, 2) for i in keep]
                require(decode(gaps) == truth, "partial visit admitted")
                require(decode(gaps[::-1]) == [-v for v in reversed(truth)], "reverse crop")
                require(keep == indices.setdefault((j, w), keep), "odd-dependent selection")
                count += len(truth)
                tests += 1
            require(count == sum(max(w-v, 0) for v in visits), "Palm count formula")
    print(f"PASS smooth clock samples, physical tilt, exit partition, {tests} exact time windows")


def crop_audit():
    # Reconstruct the submitted seeded data to distinguish the number of
    # crops checked from the number of crops actually containing a huge gap.
    rng = Random(677)
    all_crops = huge = 0
    err = 0.0
    for _ in range(60):
        large = []
        for i, y in enumerate((-2., -1.2, 0., 1.3, 1., 2.)):
            T = 10**6 if i == 2 else exp(rng.gauss(-.5, 1))
            rng.gauss(0, 1)
            rng.gauss(0, 1)
            L, R = [13/32 + T*(1+sign*tanh(y))/2 for sign in (1, -1)]
            require(abs((L+R)-(13/16+T)) <= 1e-14*(13/16+T), "flank sum error")
            err = max(err, abs(.5*log((L-13/32)/(R-13/32))-y))
            large.extend(4*i+offset for offset, gap in ((0,L),(2,R)) if gap > 100000)
        require(large == [8, 10], "huge gap positions")
        for i in range(24):
            for k in range(i+1,25):
                all_crops += 1
                huge += any(i <= z < k for z in large)
    require((all_crops, huge) == (18000, 10320) and err < 2e-11, "crop audit")
    print(f"PASS seeded lists: {all_crops} crops, {huge} contain a gap >100000, max inverse error {err:.3g}")


def mutations():
    lags = [F(1,2)**k for k in range(5)]
    a = F(99,100)
    S, _ = oscillator(lags, a)
    cases = [
        ("multiply instead of undoing damping", "wrong damped covariance",
         lambda: oscillator(lags, a, "damping")),
        ("negate every quadrature", "rotation reversed incorrectly",
         lambda: oscillator(lags, a, "parity")),
        ("allow r > exp(-epsilon)", "nonpositive LDL pivot",
         lambda: oscillator(lags, F(1,3))),
        ("hold OU mean constant", "OU bridge loses information",
         lambda: ou_grid(F(3,4), 5, ONE, "constant")),
        ("replace microscopic B by observed d", "stopped bound violated",
         lambda: check_cap(5, F(1,2), a, S, ONE, ONE, "boundary")),
        ("omit odd flank swap", "clock fails reversal", lambda: clocks("flanks")),
        ("omit W occupation weight", "wrong physical occupation", lambda: clocks("tilt")),
        ("keep unfinished final visit", "partial visit admitted", lambda: cycle_tests("crop")),
        ("sample exits in proportion to length", "length-biased exits", lambda: cycle_tests("exit")),
    ]
    for name, reason, case in cases:
        try:
            case()
        except Mismatch as exc:
            require(str(exc) == reason, f"unexpected failure for {name}: {exc}")
            print(f"REJECTED {name} -> {exc}")
        else:
            raise Mismatch("surviving mutant: "+name)
    print(f"PASS {len(cases)}/{len(cases)} independent mutants rejected for the expected reason")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pinned-dir", type=Path, help="optional read-only pc-677-timed-visits directory")
    parser.add_argument("--test-pinned", action="store_true", help="run four in-memory mutations of verified code")
    args = parser.parse_args()
    if args.test_pinned and not args.pinned_dir:
        parser.error("--test-pinned needs --pinned-dir")
    pinned = inspect_pins(args.pinned_dir, args.test_pinned) if args.pinned_dir else None
    gram_tests()
    examples(pinned)
    ou_tests()
    clocks()
    cycle_tests()
    crop_audit()
    mutations()
    print("PASS independent finite checks (analytical arguments reviewed separately)")


if __name__ == "__main__":
    main()
