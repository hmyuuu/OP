#!/usr/bin/env python3
"""Independent checks for Physics Commons 3506. Python 3.10+.

Default checks use only exact standard-library arithmetic, with negative controls.
--pinned-dir points to a PC-90394 release or its parent. Only reads and hashes.
--models adds optional NumPy diagnostics. No submission code is imported.
--mutate NAME runs a single intentionally failing test (exit 1).
"""
import argparse
import hashlib
import math
import sys
from fractions import Fraction as F
from itertools import product
from pathlib import Path

PINS = {
    "README.md": "924a469acb5c29f4c725744fe9889af453d84ef405f7307be7ae414bd801368d",
    "check_output.txt": "8bc4b6cb8b59b5d6cee0880aa1fe3105d5f033c83aaf6e7303f0e6670df49306",
    "log.md": "cbbf6394ee6593330b0a5fd400a601fc39f84a39efa02aa0eec18ab5cdf034f2",
    "submission/solution.md": "e96a122104cb04c28e35c120058e86ba745afe82a97ae379ca2cd814b640fd90",
    "submission/verify.py": "f6a0161f83aa4bfd496bb69e7871709221598e9a4230718b3468601396bdc527",
}
HALF = F(1, 2)
TRIAL = F(4529, 5000000)
UPPER = F(425629, 10**7)


class Rejected(Exception):
    pass


def need(ok, message):
    if not ok:
        raise Rejected(message)


def pins(root):
    if (root / 'PC-90394').is_dir():
        root /= 'PC-90394'
    for name, expected in PINS.items():
        path = root / name
        need(path.resolve().is_relative_to(root.resolve()), "outside supplied directory")
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        need(digest == expected, "wrong content for " + name)
        print("SHA256", digest, name)


def sqrt_pair(x, digits=45):
    """Outward bounds from an integer square root, including exact squares."""
    x = F(x)
    scale = 10**digits
    k = math.isqrt(x.numerator * scale**2 // x.denominator)
    lo, hi = F(k, scale), F(k+1, scale)
    need(lo**2 <= x < hi**2, "root enclosure")
    return lo, hi


def enclose(pair, digits):
    scale = 10**digits
    a, b = pair
    need(0 <= a <= b, "reversed or negative interval")
    def fmt(k):
        return f"{k//scale}.{k%scale:0{digits}d}"
    return "[" + fmt(a*scale//1) + ", " + fmt(-((-b*scale)//1)) + "]"


s6lo, s6hi = sqrt_pair(6)
EPS = F(49, 2) - 10*s6hi, F(49, 2) - 10*s6lo


def alg(e):
    return 24*e - 32*e*e


def dk(e, s, tighten=False):
    # tighten uses the extra factor cos(alpha_max) <= 1-e at small e.
    b = (1-e if tighten else 1)*e/(1-3*e)
    return 4*(s+b)**2 + 10*e


def leakage(e, mode):
    a = alg(e)
    if mode == 'alg':
        return a, a
    b = tuple(dk(e, s) for s in sqrt_pair(2*e))
    return tuple(min(a, x) for x in b) if mode == 'min' else b


def residual(e, mode):
    # Gap at the top endpoint minus (2-ell)*(1/2+eps).
    # Its sign agrees with eta-eps on the working interval.
    l, h = leakage(e, mode)
    need(0 <= e <= F(1, 50) and 0 <= l <= h and e+h < HALF, "compression domain")
    return (1+2*e-(2-l)*(HALF+EPS[1]), 1+2*e-(2-h)*(HALF+EPS[0]))


def bracket(test, left, right, n=100):
    """Certified bisection for a continuous increasing function."""
    need(test(left)[1] < 0 < test(right)[0], "bad initial signs")
    for _ in range(n):
        mid = (left+right)/2
        a, b = test(mid)
        if b < 0:
            left = mid
        elif a > 0:
            right = mid
        else:
            raise Rejected("unresolved sign")
    need(test(left)[1] < 0 < test(right)[0], "final signs")
    return left, right


def trial(e, u, tighten=False):
    need(0 <= e <= F(1, 1000), "trial outside small-error interval")
    need(u > 0 and u*u >= 2*e, "radical majorant too small")
    ell = dk(e, u, tighten)
    need(e+ell < HALF, "inadmissible compression")
    # Prove the upper endpoint is strictly below the two-orbital benchmark.
    r = (1+2*e)/(2-ell)-HALF
    need(0 < r < EPS[0], "trial reaches or exceeds benchmark")
    return (49-2*r)**2-2400


def atan_inv(n):
    # Alternating series for atan(1/n).
    p = sum(F((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(36))
    return p, p+F(1, 73*n**73)


def exp_pos(x):
    # Positive series through term 84. The tail ratios are <= x/86.
    need(0 < x < 10, "exp range")
    term = total = F(1)
    for i in range(1, 85):
        term *= x/i
        total += term
    return total, total + term*x/85/(1-x/86)


def area(c):
    a, b = atan_inv(5)
    d, e = atan_inv(239)
    pi = (16*a-4*e, 16*b-4*d)
    # Round the exponent outwards before taking powers to keep integers small.
    z = [1+2*x*y/c for x, y in zip(pi, sqrt_pair(2))]
    k = 10**32
    low = exp_pos(F(z[0]*k//1, k))[0]
    high = exp_pos(F(-((-z[1]*k)//1), k))[1]
    return 1/(4*high), 1/(4*low)


def ratio(x, y):
    return x[0]/y[1], x[1]/y[0]


def round_check(pair, printed):
    half_unit = F(1, 2*10**len(printed.split('.')[1]))
    need(F(printed)-half_unit < pair[0] <= pair[1] < F(printed)+half_unit,
         "rounding failure for " + printed)


def check_numbers():
    print("eps*", enclose(EPS, 27))
    round_check(EPS, '0.00510257216821901803')
    curves = [("mean", lambda e: 8*e*(1-e), '0.0406122874039'),
              ("DK", lambda e: leakage(e, 'dk')[0], '0.0961415288878'),
              ("algebraic", alg, '0.12162857227')]
    for name, f, decimal in curves:
        bounds = (f(EPS[0]), leakage(EPS[1], 'dk')[1] if name == 'DK' else f(EPS[1]))
        round_check(bounds, decimal)
        if name == 'mean':
            need(bounds[1] < F('.0406123'), 'mean ceiling')
        if name == 'DK':
            need(bounds[1] < F('.096142') < alg(EPS[0]), 'pointwise ceiling')
        print(name, "at eps*", enclose(bounds, 19))
    base, even = area(1), area(2)
    print("area simple bound |C|=1", enclose(base, 24))
    print("area simple bound |C|=2", enclose(even, 24))
    round_check(base, '0.0000127234954607')
    roots = {}
    for mode in ('dk', 'alg', 'min'):
        roots[mode] = bracket(lambda e: residual(e, mode), F(0), F(1, 1000))
        print(mode, "root", enclose(roots[mode], 27))
    r = roots['min']
    need(roots['dk'] == r and leakage(r[1], 'dk')[1] < alg(r[0]), "wrong active branch")
    need(TRIAL < r[0] < r[1] < F('.000905823873267759') < even[0], "DK ordering")
    need(F('.0007232') < roots['alg'][0] and roots['alg'][1] < F('.0007233'), "alg root")
    round_check(r, '0.000905823873267759')
    round_check(roots['alg'], '0.000723216575779896')
    for label, value, rounded in [('DK/area', ratio(r, base), '71.19'),
                                  ('alg/area', ratio(roots['alg'], base), '56.84'),
                                  ('eps*/DK', ratio(EPS, r), '5.63')]:
        round_check(value, rounded)
        print(label, enclose(value, 13))
    margin = trial(TRIAL, UPPER)
    need(margin > 0 and UPPER**2 == F('.00181160045641'), "square test")
    print("rational DK square margin", margin)
    e0 = F(7232, 10**7)
    t = (1+2*e0)/(2-alg(e0))-HALF
    need(0 < t < EPS[0] and (49-2*t)**2 > 2400, "algebraic certificate")
    print("rational algebraic square margin", (49-2*t)**2-2400)
    cutoff = lambda e: tuple(e+x-HALF for x in leakage(e, 'min'))
    gate = bracket(cutoff, F('.02'), F('.024'))
    print("E+ell*=1/2 at", enclose(gate, 21))
    need(cutoff(F('.0239'))[0] > 0, "cutoff countercheck")
    need(leakage(F('.09'), 'min')[1] < 2 < leakage(F('.10'), 'min')[0], "eta pole")
    print("L248: 0.0239 fails the gate; L289: eta has a pole between 0.09 and 0.10")
    q = F('.000905823873267759')
    need(residual(q, 'min')[0] > 0, "rounded-up endpoint check")
    need(2*q+(q/(1-3*q))**2 < 1, "angle sum")
    m = trial(q, sqrt_pair(2*q)[1], True)
    need(m > 0, "angle refinement")
    print("extra angle estimate certifies even the rounded-up endpoint, square margin",
          enclose((m, m), 14))
    for l, e in [('.1400', '.03385'), ('.1877', '.04547'), ('.2348', '.05746')]:
        x = F(l)/F(e)
        print("reported pair", l, e, "L/E", enclose((x, x), 8))


def shifts(max_mode=1):
    for a, b in product(range(-max_mode, max_mode+1), repeat=2):
        sa, sb = (-1)**(a % 2), (-1)**(b % 2)
        need(1+sa == 2*(a == 0) and 1+sb == 2*(b == 0), "uncancelled harmonic")
        need(1+sa+sb+sa*sb == 4*(a == b == 0), "wrong constant mode")
        need((1+sa)+(1+sb)-1+sa*sb == 1+sa+sb+sa*sb, "cut identity")


def corner_bounds(point_coeff=24):
    # Degree-two polynomials without constants, in the basis E,E^2.
    e = (1, 0)
    loss = (2*4, -(4**2))  # 1 - (1-4E)^2
    def combine(*items):
        return tuple(sum(a*x[i] for a, x in items) for i in (0, 1))
    mean = combine((HALF, loss), (2*2, e))
    four = combine((2, loss), (4, e))
    point = combine((1, four), (3+1, e))
    need(mean == (8, -8), "mean coefficients")
    need(point == (point_coeff, -32), "four-corner leakage coefficients")
    # Coefficients of E and of the squared sine estimate respectively.
    cut = (2, 2)
    shift_cost = (3+1, 0)
    need(combine((2, cut), (2, e), (1, shift_cost)) == (10, 4), "DK constants")
    need(combine((4, e), (1, shift_cost)) == (8, 0), "3-plane constant")
    # Cross-multiplied identities have degree at most two in each variable.
    for x, y in product((F(0), F(1, 50), F(1, 23)), (F(0), F(1, 20), F(1, 7))):
        err = (x+y/4)/(1-y/2)
        need((1-2*x-y)/(2-y) == HALF-err and (1+2*x)/(2-y) == HALF+err,
             "compression endpoints")


def cut_test(second, error, strict=False):
    need(second < error if strict else second <= error,
         f"cut inequality failed for second={second} and E={error}")


def even_cut(strict=False):
    # For d=(sin x, sin y, cos x cos y), |d|^2=1+sin^2 x sin^2 y.
    # Check on rational unit-circle points. The identity is proved in review.md.
    for x, y in product(range(-5, 6), repeat=2):
        u, v = F(1-x*x, 1+x*x), F(1-y*y, 1+y*y)
        a, b = F(2*x, 1+x*x), F(2*y, 1+y*y)
        need(a*a+b*b+(u*v)**2 == 1+(a*b)**2, "even model")
    # Work in Q(sqrt(2)). Both extrema deviate equally at scale sqrt(2)-1.
    # The four corners have longitudinal signs uv. At the north pole the
    # transverse Jacobian sign is also uv.
    degree = sum(u*v for u, v in product((-1, 1), repeat=2) if u*v > 0)
    need(degree == 2, "wrong degree")
    # Pairs encode a + b sqrt(2). The comparison below is between equal pairs.
    a, b = -1, 1
    low, high = (HALF-a, -b), (2*b-HALF, a)
    cut = (HALF-a, -b)
    need(low == high == cut, "even-C endpoint equality")
    cut_test(cut, low, strict)


def zero_control(apply_cut=False):
    # Four distinct characters. Orthogonality of columns at half-period shifts.
    pairs = list(product((0, 1), repeat=2))
    columns = [[F((-1)**(a*i+b*j), 2) for a, b in pairs] for i, j in pairs]
    for i, v in enumerate(columns):
        for j, w in enumerate(columns):
            need(sum(a*b for a, b in zip(v, w)) == (i == j), "C=0 Gram matrix")
    mean_diag = [F(1, len(pairs))]*4
    need(1-sum(mean_diag[:2]) == HALF and mean_diag[3] == F(1, 4), "C=0 leakage")
    if apply_cut:
        # Averaging the first two orthogonal projectors gives weights 1/2, 1/2.
        error = max(abs(sum(a*a for a in w)-1) for w in columns)
        cut_test(F(1, len(columns[:2])), error)


MUTATIONS = {
    'harmonic': lambda: shifts(2),
    'strict-cut': lambda: even_cut(True),
    'drop-chern': lambda: zero_control(True),
    'point-constant': lambda: corner_bounds(23),
    'small-sqrt': lambda: trial(TRIAL, F(425628, 10**7)),
    'overclaim': lambda: trial(F('.0009059'), F('.042566')),
    'rounded-root': lambda: trial(F('.000905823873267759'),
                                  sqrt_pair(2*F('.000905823873267759'))[1]),
    'mean-ceiling': lambda: need(8*EPS[0]*(1-EPS[0]) <= F('.0406122'), 'mean RHS exceeds cap'),
    'point-ceiling': lambda: need(leakage(EPS[0], 'min')[0] <= F('.096141'), 'point RHS exceeds cap'),
}


def models():
    """Optional independent diagnostics via sampled matrices and triangular loops."""
    import numpy as np
    n = 48
    j = np.arange(n)*2*np.pi/n
    x, y = np.meshgrid(j, j, indexing="ij")
    u, v, a, b = np.cos(x), np.cos(y), np.sin(x), np.sin(y)
    tol = 2e-11

    def spectrum(h):
        values, vectors = np.linalg.eigh(h)
        values[..., -1] -= 1
        w = vectors[..., -1:]
        p = w @ w.conj().swapaxes(-1, -2)
        q = np.roll(p, -1, axis=0)
        r = np.roll(p, -1, axis=1)
        z = np.roll(q, -1, axis=1)
        def phase(i, j, k):
            t = (i @ j @ k).trace(axis1=-1, axis2=-2)
            need(t.real.min() > 0, "triangle branch")
            return np.angle(t).sum()
        c = (phase(p, q, z)+phase(p, z, r))/(2*np.pi)
        return np.abs(values).max(), c, w[..., 0], p.mean((0, 1))

    for degree in (1, -1, 2, -2):
        odd = abs(degree) == 1
        h = np.zeros((n, n, 4, 4), dtype=complex)
        if odd:
            dx, dy, dz = -(3+2*v)*a, (3+2*u)*b, np.sqrt(6)*(1-u-v-u*v)
            scale, i = 1/(5+np.sqrt(24)), n//2
            e = float(EPS[1])
        else:
            dx, dy, dz = a, b, u*v
            scale, i = np.sqrt(2)-1, n//4
            e = 0.5-scale
        h[..., 0, 0], h[..., 1, 1] = 0.5+scale*dz, 0.5-scale*dz
        h[..., 0, 1] = scale*(dx-1j*np.sign(degree)*dy)
        h[..., 1, 0] = h[..., 0, 1].conj()
        # Two different spectators. Cross block norm <= 1/250 globally.
        h[..., 0, 2] = h[..., 2, 0] = a*b/250
        h[..., 1, 3] = h[..., 3, 1] = u*v/250
        cap = e+1/250
        err, c, w, pbar = spectrum(h)
        need(err <= cap+tol and abs(c-degree) < tol, "model spectral or Chern diagnostic")
        avg = h.mean((0, 1))
        opposite = (i+n//2) % n
        cuts = []
        for axis in (0, 1):
            m = h.mean(axis)
            need(np.max(np.abs((h+np.roll(h, n//2, axis=axis))/2 -
                               np.expand_dims(m, axis))) < tol, "cut quadrature")
            eig = np.linalg.eigvalsh(m)[:, -2]
            need(abs(eig.min()-e) < tol and abs(eig[i]-e) < tol, "cut minimum")
            cuts.append(m)
        need(np.linalg.eigvalsh(avg)[-4] <= cap, "fourth eigenvalue")
        pole = np.linalg.eigh(cuts[0][i])[1][:, -1]
        opp = np.linalg.eigh(cuts[0][opposite])[1][:, -2:]
        three = np.linalg.svd(np.column_stack((pole, opp)), full_matrices=False)
        U3 = three[0][:, three[1] > 1e-10]
        U2 = np.linalg.qr(np.column_stack((w[i, i], w[opposite, opposite])))[0]
        def tail(U):
            return np.linalg.norm(w @ (np.eye(4)-U @ U.conj().T).T, axis=-1)**2
        t2, t3 = tail(U2), tail(U3)
        L = np.linalg.eigvalsh(pbar)[:2].sum()
        ell = float(leakage(F(str(cap)), 'min')[1])
        need(t3.max() <= 8*cap and 0 < L <= t2.mean()+tol <= 8*cap*(1-cap)+tol,
             "3-plane or mean diagnostic")
        need(t2.max() <= ell, "2-plane diagnostic")
        desc = 'compression gate closed'
        if cap + ell < HALF:
            h2 = U2.conj().T @ h @ U2
            gap = np.linalg.eigvalsh(h2)
            need((gap[..., 1]-gap[..., 0]).min() >= 1-2*cap-ell-tol, "gap")
            z = h2.trace(axis1=-1, axis2=-2)[..., None, None]
            hhat = (2*h2-z*np.eye(2))/(2-ell) + np.eye(2)/2
            new_e, new_c, _, _ = spectrum(hhat)
            eta = (1+2*cap)/(2-ell)-0.5
            need(abs(c-new_c) < tol and float(EPS[0])-tol <= new_e <= eta+tol, "compression")
            desc = f"Ehat_grid={new_e:.9f} eta={eta:.9f} Chat={new_c:+.0f}"
        print(f"N=4 C_grid={c:+.0f} E_grid={err:.9f} E_cap={cap:.9f} L_grid={L:.9g} "
              f"max2={t2.max():.9g} max3={t3.max():.9g} {desc}")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--pinned-dir', type=Path)
    p.add_argument('--mutate', choices=MUTATIONS)
    p.add_argument('--models', action='store_true')
    args = p.parse_args()
    if args.pinned_dir:
        pins(args.pinned_dir)
    if args.mutate:
        MUTATIONS[args.mutate]()
        print("UNEXPECTED ACCEPT", args.mutate)
        return 0
    shifts()
    corner_bounds()
    even_cut()
    zero_control()
    print("PASS Fourier cancellations, corner coefficients, even-C equality and C=0 control")
    check_numbers()
    if args.models:
        models()
    for name, fn in MUTATIONS.items():
        try:
            fn()
        except Rejected as exc:
            print("EXPECTED REJECTION", name, "-", exc)
        else:
            raise Rejected("mutation survived: " + name)
    print(f"PASS independent checks and {len(MUTATIONS)} negative controls")
    return 0


if __name__ == '__main__':
    try:
        sys.exit(main())
    except (Rejected, OSError) as err:
        print("REJECTED", err, file=sys.stderr)
        sys.exit(1)
