#!/usr/bin/env python3
"""Independent finite checks for PC-90512 / #4451, Python 3.9+ stdlib.

No network. Default runs only the independent checks and mutation controls.
--pinned-dir DIR additionally authenticates the supplied files, checks the
trace and replays only the digest-verified diagnostic in a temporary copy.
--mutant NAME runs a single deliberately wrong variant (exit 1 on rejection).
"""
import argparse
import hashlib
import json
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial as fac
from pathlib import Path

PIN = '7fe27073566128435b2c2639b14a22a48ad48ec2'
MANIFEST = 'f00e5ce73265d570ca8219d8766bf593ea78c38b4a476f4af4177a172e3181ea'
HALF = Q(1, 2)
CASES = [
    # label, real dimension, 2 beta + 1, s, t, maximum degree
    ('RP2', 2, 0, '1/4', '3/5', 8), ('RP3', 3, 0, '2/5', '6/5', 8),
    ('CP3', 6, 1, '1', '2', 8), ('HP2', 8, 3, '1', '5/2', 8),
    ('OP2', 16, 7, '3', '4', 8), ('RP7', 7, 0, '2', '41/20', 8),
    ('S1', 1, 0, '1/5', '99/100', 8), ('S4', 4, 3, '1/100', '7/2', 8),
    ('CP2', 4, 1, '1/8', '1/4', 8), ('RP7-close', 7, 0, '2', '2001/1000', 4),
]
MUTANTS = {'reflection': 'Rodrigues', 'diameter': 'order-one', 'odd-lower': 'reflected',
           'no-tilt': 'parity', 'gaussian': 'product', 'all-positive': 'RP14',
           'double-a': 'gap', 'large-remainder': 'gap'}


class Rejected(Exception):
    pass


def need(ok, reason):
    if not ok:
        raise Rejected(reason)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def probe(tmp):
    # Obtain the raw midpoint estimates independently of the PASS messages.
    # The only external code loaded is the previously authenticated copy.
    samples = [(d, q, j, s, t) for _, d, q, s, t, top in CASES[:6]
               for j in range(1, top+1)] + [(14, 0, 2, '2/5', '9/10')]
    driver = (
        "import json, runpy, sys\n"
        "from fractions import Fraction\n"
        "fn = runpy.run_path('check.py')['coeff']\n"
        "for d,q,j,s,t in json.load(sys.stdin):\n"
        "    print(json.dumps(fn(d,(q-1)/2,j,float(Fraction(s)),float(Fraction(t)),16384)))"
    )
    run = subprocess.run([sys.executable, '-I', '-S', '-B', '-c', driver], cwd=tmp,
                         input=json.dumps(samples), text=True, capture_output=True,
                         timeout=90, check=True)
    rows = [json.loads(line) for line in run.stdout.splitlines()]
    need(len(rows) == len(samples) and not run.stderr, 'probe output')
    errors = []
    for (d, q, j, s, t), row in zip(samples, rows):
        need(len(row) == 3, 'probe row')
        targets = (geodesic(d, q, j, Q(s)), geodesic(d, q, j, Q(t)),
                   chordal(d, q, j, Q(t)))
        for value, (lo, hi) in zip(row, targets):
            errors.append(max(lo-Q(value), Q(value)-hi, 0))
    need(max(errors) < Q(1, 10**7), 'midpoint estimates versus independent intervals')
    print('PASS %d raw midpoint estimates, max distance outside intervals %.10g (tolerance 1e-7)'
          % (len(errors), float(max(errors))))


def replay(root):
    manifest = (root / 'SHA256SUMS').read_bytes()
    need(sha(manifest) == MANIFEST, 'manifest digest')
    files = {}
    for line in manifest.decode().splitlines():
        digest, name = line.split()
        path = root / name
        need(not path.is_symlink(), 'unexpected link')
        files[name] = path.read_bytes()
        need(sha(files[name]) == digest, name + ' digest')
    print('pin', PIN, 'manifest SHA-256', MANIFEST)
    print('PASS authenticated manifest and', len(files), 'files')
    trace = [json.loads(line) for line in files['trace.jsonl'].splitlines()]
    snapshots = [r for r in trace if 'text' in r]
    runs = [r for r in trace if 'output' in r]
    for r in snapshots:
        need(sha(r['text'].encode()) == r['sha256'], 'snapshot digest')
    for r in snapshots[-5:]:
        need(files[r['name']] == r['text'].encode(), 'final snapshot')
    for r in runs:
        need(r['script_sha256'] == sha(files['check.py']) and r['exit'] == 0
             and r['output'].encode() == files['checks.txt'], 'trace run')
    print('PASS trace records=%d snapshot hashes=%d final snapshots=5 recorded runs=%d'
          % (len(trace), len(snapshots), len(runs)))
    with tempfile.TemporaryDirectory(dir='/tmp', prefix='review4451-replay-') as tmp:
        script = Path(tmp) / 'check.py'
        script.write_bytes(files['check.py'])
        proc = subprocess.run([sys.executable, '-I', '-S', '-B', 'check.py'], cwd=tmp,
                              capture_output=True, timeout=90)
        print('--- isolated replay (-I -S -B check.py), stdout verbatim ---')
        print(proc.stdout.decode(), end='')
        need(proc.returncode == 0 and not proc.stderr, 'replay status/stderr')
        need(proc.stdout == files['checks.txt'], 'replay transcript')
        print('--- exit 0, empty stderr, byte-identical ---')
        probe(tmp)
        # Change only a disposable second copy. Require an assertion failure
        # at the intended comparison, not a crash or an unrelated failure.
        wrong = files['check.py'].replace(b'a=(t/s)', b'a=2*(t/s)')
        need(wrong != files['check.py'], 'missing replay mutation')
        (Path(tmp) / 'mutated.py').write_bytes(wrong)
        fail = subprocess.run([sys.executable, '-I', '-S', '-B', 'mutated.py'], cwd=tmp,
                              capture_output=True, text=True, timeout=90)
        need(fail.returncode == 1 and 'line 50, in stress' in fail.stderr
             and fail.stderr.rstrip().endswith('AssertionError'), 'replay mutation')
        print('--- submitted checker with doubled a (exit 1), stdout and stderr verbatim ---')
        print(fail.stdout, end='')
        print(fail.stderr, end='')
    print('--- disposable directory removed ---')


def rising(a, n):
    return math.prod(a + k for k in range(n))


def jacobi(d, q, j):
    # P_j^(alpha,beta)(1-2y) in y=sin^2(theta), terminating 2F1.
    a, b = Q(d, 2), Q(q+1, 2)
    return [Q(rising(a, j) * rising(-j, m) * rising(j+a+b-1, m),
              fac(j) * fac(m) * rising(a, m)) for m in range(j+1)]


def moment(poly, a, b, i, k):
    # Expectation of P(y) y^i (1-y)^k, y ~ Beta(a,b).
    return sum(c * Q(rising(a, m+i) * rising(b, k), rising(a+b, m+i+k))
               for m, c in enumerate(poly))


def test_rodrigues(mutant):
    count = 0
    for _, d, q, _, _, top in CASES:
        a, b = Q(d, 2), Q(q+1, 2)
        for j in range(1, top+1):
            p = jacobi(d, q, j)
            for n in range(top+3):
                f = Q(comb(n, j), rising(a+b, n+j))
                pos = f * rising(b, n) * rising(a, j)
                sign = 1 if mutant == 'reflection' else (-1)**j
                ref = sign * f * rising(a, n) * rising(b, j)
                need(moment(p, a, b, 0, n) == pos and moment(p, a, b, n, 0) == ref,
                     f'Rodrigues D={d}, j={j}, n={n}: wrong endpoint sign or weight')
                count += 2
    print('PASS exact Jacobi monomial identities incl. zeros:', count)


def arctan_bounds(n):
    # Alternating series, 80 terms is a lower sum.
    low = sum(Q((-1)**k, (2*k+1)*n**(2*k+1)) for k in range(80))
    return low, low + Q(1, 161*n**161)


def pi_bounds():
    a, b = arctan_bounds(5)
    c, d = arctan_bounds(239)
    den = 10**95
    return (Q((16*a-4*d)*den // 1, den), Q((16*b-4*c)*den // 1 + 1, den))


PI = pi_bounds()
ANGLE = (PI[0]/2, PI[1]/2)


@lru_cache(None)
def power(x, v):
    """Outward decimal grid enclosure of x^v by integer powers."""
    v = Q(v)
    if v.denominator == 1:
        return x**int(v), x**int(v)
    a = x**v.numerator
    n, scale = v.denominator, 10**32
    target = (a.numerator * scale**n) // a.denominator
    lo, hi = 0, 1 << ((target.bit_length()+n-1)//n)
    while hi-lo > 1:
        mid = (hi+lo)//2
        if mid**n <= target:
            lo = mid
        else:
            hi = mid
    return Q(lo, scale), Q(hi, scale)


def scale_interval(pair, c):
    a, b = pair
    return (a*c, b*c) if c >= 0 else (b*c, a*c)


def positive_product(x, y):
    need(x[0] >= 0 and y[0] >= 0, 'positive interval required')
    return x[0]*y[0], x[1]*y[1]


@lru_cache(None)
def zeta_scaled(m):
    # Coefficients of z cos z / sin z = 1 - 2 sum zeta(2r)(z/pi)^(2r).
    need(m >= 2 and m % 2 == 0, 'zeta index')
    return (Q((-1)**(m//2), fac(m+1)) - Q((-1)**(m//2), fac(m)))/2 - sum(
        Q((-1)**(k//2), fac(k+1))*zeta_scaled(m-k) for k in range(2, m, 2))


def test_series():
    # Compose the binomial integral for arcsin with the cosh series,
    # independently of the second-order ODE.
    size = 13
    def product(p, q):
        return [sum(p[i]*q[k-i] for i in range(k+1)) for k in range(size)]
    arc = [Q(comb(2*k, k), 4**k*(2*k+1)) for k in range(size)]
    squared = [0] + product(arc, arc)[:-1]
    powers = [[1]+[0]*(size-1)]
    for _ in range(size-1):
        powers.append(product(powers[-1], squared))
    for u in (Q(3,100), Q(3,5), Q(1), Q(3)):
        p = [sum(powers[k][n]*(2*u)**(2*k)/fac(2*k) for k in range(n+1))
             for n in range(size)]
        for n in range(1, size):
            direct = u*u*math.prod(r*r+u*u for r in range(1,n))/(fac(n)*rising(HALF,n))
            need(p[n] == direct, 'arcsin/cosh product coefficients')
    # With positive coefficients the omitted tail at z is at most
    # z^1901 cosh(pi*u). Bound coth(pi*u) by 1+1/(pi*u), and exp(pi)<24.
    err = 2*Q(49,50)**1901*(1+Q(100,9))
    rel = Q(39,40)**1901*24**3
    need(max(err, rel) < Q(1,10**15), 'two-end truncation')
    print('PASS 48 exact cosh coefficients, truncation alone < 1e-15 on the 20 cases')


def both_moments(n, v, mutant):
    # Expand product(k^2 + u^2), 1 <= k < n. Split 1/sinh into exponentials.
    p = [1]
    for k in range(1, n):
        p = [k*k*a+b for a, b in zip(p+[0], [0]+p)]
    factor = Q(2*(1 if mutant == 'diameter' else 2**v),
               fac(n)*rising(HALF, n)*fac(v-1))
    total = reflected = Q(0)
    for k, coeff in enumerate(p):
        m = v+2*k+2
        val = factor * coeff * fac(m-1) * zeta_scaled(m)
        total += val
        reflected += val/2**m
    return total-reflected, reflected


def test_moments(mutant):
    need(both_moments(1, 2, mutant) == (1, Q(1, 15)), 'order-one v=2 normalization')
    count = 0
    for n in range(1, 17):
        vals = {v: both_moments(n, v, mutant) for v in range(2, 13, 2)}
        for t, (lt, bt) in vals.items():
            # Square (7). Only pi remains transcendental, in the denominator.
            g = Q((n-HALF)**(t+1)*fac(n-1)**4,
                  (rising(HALF, n)*fac(n+t//2-1))**2)
            need((lt*fac(n)/rising(t//2, n))**2 >= g/PI[0] and
                 g/PI[1] >= Q(1, 2*(t+2)**t), 'Gaussian/gamma bound')
            for s in range(2, t, 2):
                ls, bs = vals[s]
                a_hi = Q(t, s)/PI[0]**(t-s)
                A_lo = Q(t, s)*2**(t-s)/PI[1]**(t-s)
                B_hi = a_hi*2**(t-s)*Q(t+2, s+2)
                if mutant == 'odd-lower':
                    a_hi *= 2**(t-s)
                need(lt > B_hi*ls, 'ascending tilt')
                need(a_hi*bs < bt < A_lo*bs, f'reflected bounds n={n}, s={s}, t={t}')
                count += 1
    print('PASS order-one (1,1/15), exact even-exponent triples for (5):', count,
          'and squared (7):', 16*6)
    # Probe the extremal data of the inequalities used for the even step.
    # Set s=1,t=2, Ls=Rs=1, A=1 in rescaled units, Lt=B, Rt=1.
    gain = Q(1, 4)
    B = Q(1) if mutant == 'no-tilt' else Q(4, 3)
    need(B-1 >= gain*B, 'parity step cannot retain gain 1/4 with B=A')
    # q_1(1) = pi/sinh(pi). Upper bound from a partial product, lower
    # bound using exp(pi)<24. e in (8/3,11/4) by the factorial series.
    if mutant == 'gaussian':
        upper_q = math.prod(Q(k*k, k*k+1) for k in range(1, 4))
        need(upper_q >= Q(4, 11), 'product q_1(1) <= 9/25 < 4/11 < exp(-1)')
    else:
        z = PI[1]
        exp_upper = sum(z**k/fac(k) for k in range(12)) + z**12/fac(12)/(1-z/13)
        need(exp_upper < 24 and 2*PI[0]/exp_upper > Q(3, 8)**2, 'product bound at n=u=1')
    print('PASS parity boundary and q_1(1) Gaussian check')
    ratios = [math.exp((t+1)/2*math.log(n-.5)+2*math.lgamma(n)-math.lgamma(n+.5)
                       -math.lgamma(n+t/2)+math.log(2)/2+t/2*math.log(t+2))
              for n in range(1, 16) for t in (.2, 1., 3., 7.)]
    need(min(ratios) > 1, 'log-gamma grid')
    print('PASS log-gamma diagnostics: 60, min ratio %.10g' % min(ratios))


ORDER = 256
SCALE = 10**520


def taylor_scales():
    # Integer enclosures of SCALE * h^k/k!, h = pi/2.
    lo = hi = SCALE
    yield lo, hi
    l, r = ANGLE
    for k in range(1, ORDER+1):
        lo = lo*l.numerator // (k*l.denominator)
        hi = -((-hi*r.numerator) // (k*r.denominator))
        yield lo, hi


SCALES = list(taylor_scales())


@lru_cache(None)
def derivatives(p, q):
    """d^k[sin(theta)^p cos(theta)^q] at zero, in integers."""
    w = p+q
    row = [0]*(w+1)
    row[p] = 1
    result = []
    for _ in range(ORDER):
        result.append(row[0])
        nxt = [0]*(w+1)
        for i, a in enumerate(row):
            if i:
                nxt[i-1] += i*a
            if i < w:
                nxt[i+1] -= (w-i)*a
        row = nxt
    need(not any(result[:p]), 'order of vanishing')
    return result


@lru_cache(None)
def integral(p, q, v):
    # Integral over [0,1] of z^-v sin(hz)^p cos(hz)^q, h = pi/2.
    # The l1 norm of the differentiated coefficients grows by at
    # most p+q each time. The integrated Taylor error is thus bounded
    # by (h*(p+q))^ORDER / (ORDER! * (ORDER+1-v)).
    need(p+1 > v and ORDER > p, 'nonintegrable test')
    lo = hi = 0
    for k, coeff in enumerate(derivatives(p, q)):
        if coeff:
            l, r = SCALES[k]
            if coeff < 0:
                l, r = r, l
            num = coeff*v.denominator
            den = (k+1)*v.denominator-v.numerator
            lo += l*num // den
            hi -= (-r*num) // den
    err = Q((p+q)**ORDER*SCALES[ORDER][1], ORDER+1-v)
    return (lo-err)/SCALE, (hi+err)/SCALE


@lru_cache(None)
def geodesic(d, q, j, v):
    lo = hi = 0
    for m, c in enumerate(jacobi(d, q, j)):
        a, b = scale_interval(integral(d-1+2*m, q, v), c)
        lo, hi = lo+a, hi+b
    # Return the angular integral in the convention of the submitted test.
    l, r = ANGLE if v <= 1 else ANGLE[::-1]
    a, b = power(l, 1-v)[0], power(r, 1-v)[1]
    return min(lo*a, lo*b), max(hi*a, hi*b)


@lru_cache(None)
def beta(a, b):
    if b.denominator == 1:
        value = Q(fac(int(b)-1), rising(a, int(b)))
        return value, value
    need(b == HALF, 'unexpected beta parameter')
    # Shift B(a,1/2) to B(z,1/2) and use Cauchy-Schwarz twice:
    # 1/sqrt(z) <= Gamma(z)/Gamma(z+1/2) <= sqrt(z+1/2)/z.
    z = a+32
    ratio = Q(rising(a+HALF, 32), rising(a, 32))
    return (ratio*power(PI[0]/z, HALF)[0],
            ratio*power(PI[1]*(z+HALF), HALF)[1]/z)


@lru_cache(None)
def chordal(d, q, j, t):
    a, b = (d-t)/2, Q(q+1, 2)
    ratio = moment(jacobi(d, q, j), a, b, 0, 0)
    check = Q(rising(t/2, j)*rising(b, j), fac(j)*rising(a+b, j))
    need(ratio == check and ratio > 0, 'chordal Jacobi coefficient')
    return scale_interval(beta(a, b), ratio/2)


def parameters(s, t, mutant):
    a = (power(PI[1], s-t)[0], power(PI[0], s-t)[1])
    c = positive_product(power(Q(2), -HALF), power(t+2, -1-t/2))
    return (scale_interval(a, (t/s)*(2 if mutant == 'double-a' else 1)),
            scale_interval(c, (t-s)*(64 if mutant == 'large-remainder' else 1)))


def test_angular(mutant):
    neg = geodesic(14, 0, 2, Q(2, 5))
    need(neg[1] < 0 and neg[1]-neg[0] < Q(1, 10**24), 'negative control missing')
    if mutant == 'all-positive':
        need(neg[0] >= 0, 'RP14 degree 2 upper bound %.12g < 0' % float(neg[1]))
    print('PASS RP14 degree 2, s=2/5: %.14g (rounded, enclosure width < 1e-24)'
          % float(neg[0]))
    count = 0
    for name, d, q, sx, tx, top in CASES:
        s, t = Q(sx), Q(tx)
        a, c = parameters(s, t, mutant)
        margins = []
        for j in range(1, top+1):
            x = geodesic(d, q, j, s)
            y = geodesic(d, q, j, t)
            w = chordal(d, q, j, t)
            need(min(x[0], y[0], w[0]) > 0, 'sample sign ' + name)
            need(max(x[1]-x[0], y[1]-y[0]) < Q(1, 10**24), 'wide interval')
            lower = y[0] - a[1]*x[1] - c[1]*w[1]
            upper = y[1] - a[0]*x[0] - c[0]*w[0]
            if lower <= 0:
                need(upper < 0, 'inconclusive enclosure')
                raise Rejected('gap %s j=%d upper bound %.10g < 0'
                               % (name, j, float(upper)))
            margins.append((lower, j))
            count += 1
        margin, degree = min(margins)
        print('PASS %-9s s=%s t=%s j=1..%d  min lower endpoint %.10g at j=%d'
              % (name, sx, tx, top, float(margin), degree))
    print('PASS rational angular enclosures:', count,
          'positive comparisons (48 submitted + 28 extra), displayed values rounded')


def independent(mutant):
    test_rodrigues(mutant)
    test_series()
    test_moments(mutant)
    test_angular(mutant)


def controls():
    for name, keyword in MUTANTS.items():
        p = subprocess.run([sys.executable, '-I', '-S', '-B', str(Path(__file__).resolve()),
                            '--mutant', name], capture_output=True, text=True, timeout=90)
        need(p.returncode == 1 and not p.stderr and
             p.stdout.startswith('REJECT '+keyword),
             f'{name}: unexpected control outcome {p.returncode} {p.stdout} {p.stderr}')
        print(f'--mutant {name} (exit {p.returncode})')
        print(p.stdout, end='')
    print('PASS all %d mutants failed for the intended reasons' % len(MUTANTS))


def main():
    args = argparse.ArgumentParser(description=__doc__)
    group = args.add_mutually_exclusive_group()
    group.add_argument('--pinned-dir', type=Path)
    group.add_argument('--mutant', choices=MUTANTS)
    opt = args.parse_args()
    if opt.mutant:
        # A mutant runs just the affected group. Suppress intermediate PASS
        # lines so stdout of a failed control consists of the rejection.
        import contextlib
        import io
        test = (test_rodrigues if opt.mutant == 'reflection' else test_moments
                if opt.mutant in ('diameter', 'odd-lower', 'no-tilt', 'gaussian')
                else test_angular)
        with contextlib.redirect_stdout(io.StringIO()):
            test(opt.mutant)
        print('SURVIVED', opt.mutant)
        return
    print('Python', sys.version.split()[0])
    if opt.pinned_dir:
        replay(opt.pinned_dir)
    print('--- independent finite checks ---')
    independent(None)
    print('--- failing controls, child stdout verbatim ---')
    controls()


if __name__ == '__main__':
    try:
        main()
    except Rejected as exc:
        print('REJECT', exc)
        sys.exit(1)
