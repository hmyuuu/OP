#!/usr/bin/env python3
"""Verifier for proof.md (OP-0072, partial result).

  Theorem 1.  n(4) = 13: no sequence of 11 or fewer pulses cancels errors
              through order 4, and a published 13-pulse sequence does.
  Theorem 2.  No palindromic sequence of 13 pulses cancels errors through order 6.

Needs Python 3 and numpy.  Single thread.  No other file is read.
    uv run --no-project --with numpy python -I -B verify_all.py
    ... verify_all.py --palindrome15     (extra long run: palindromes of 15 pulses)

Exact parts use integers, Gaussian rationals and cyclotomic integers.
The box search uses double precision with explicit margins (proof.md, section 5).
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import itertools
import math
import random
import sys
from collections import defaultdict
from fractions import Fraction

import numpy as np

if not __debug__:
    raise SystemExit("run without -O: the checks must stay active")

PASS = 0


def check(name, ok):
    global PASS
    if not ok:
        print("FAIL  " + name)
        raise SystemExit(1)
    PASS += 1
    print("ok %2d  %s" % (PASS, name), flush=True)


# =====================================================================
# 1. Exact algebra: product expansion, path sums, reduced path sums
# =====================================================================
class Gauss:
    """Gaussian rationals."""
    __slots__ = ("re", "im")

    def __init__(self, re, im=0):
        self.re, self.im = Fraction(re), Fraction(im)

    def __add__(self, o):
        return Gauss(self.re + o.re, self.im + o.im)

    def __mul__(self, o):
        return Gauss(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    def __neg__(self):
        return Gauss(-self.re, -self.im)

    def conj(self):
        return Gauss(self.re, -self.im)

    def __eq__(self, o):
        return self.re == o.re and self.im == o.im


def expand(units, maxdeg, one, add, mul, neg):
    """Coefficients c_ij of a^i a*^j in [U(phi_N)...U(phi_1)]_11 with b set to 1.
    units: list of (e^{i phi_k}, e^{-i phi_k}).  Row-vector recursion from the left
    end of the reversed product; proof.md section 1 explains why the order is
    irrelevant for the set of solvable lengths."""
    r0, r1 = {(0, 0): one}, {}
    for z, zc in units:
        n0, n1 = {}, {}

        def put(d, key, v):
            if key[0] + key[1] <= maxdeg:
                d[key] = add(d[key], v) if key in d else v
        for (i, j), v in r0.items():
            put(n0, (i + 1, j), v)
            put(n1, (i, j), mul(v, z))
        for (i, j), v in r1.items():
            put(n0, (i, j), neg(mul(v, zc)))
            put(n1, (i, j + 1), v)
        r0, r1 = n0, n1
    return r0


def parities(types):
    """Stay number t (1-based) at position k gives a iff k+t is even.
    types: tuple of 'a'/'s' (a or a*).  Returns the required parity of each k_t."""
    return [(t if c == "a" else t + 1) % 2 for t, c in enumerate(types, 1)]


def path_sum(N, types):
    """All stays k_1<...<k_d of the given types, as (k_1,...,k_d)."""
    par = parities(types)
    return [ks for ks in itertools.combinations(range(1, N + 1), len(types))
            if all(k % 2 == e for k, e in zip(ks, par))]


def type_words(i, j):
    for pos in itertools.combinations(range(i + j), i):
        yield tuple("a" if t in pos else "s" for t in range(i + j))


def reduced_terms(N, i, j):
    """Unmerged reduced form of the coefficient of a^i a*^j.
    Returns a list of (coefficient, (k_1,...,k_d)); the k's need not be ordered.
    The sum over the first stay is replaced by minus the complementary sum when
    that has fewer terms; the same for the last stay (uses the degree-1 equations)."""
    if i + j == 1:
        return [(1, (k,)) for k in range(1, N + 1) if k % 2 == (1 if i else 0)]
    out = []
    for types in type_words(i, j):
        par = parities(types)
        cls = [k for k in range(1, N + 1)]
        for inner in itertools.combinations(range(1, N + 1), len(types) - 2):
            if any(k % 2 != e for k, e in zip(inner, par[1:-1])):
                continue
            A = [k for k in cls if k % 2 == par[0] and k < inner[0]]
            Ac = [k for k in cls if k % 2 == par[0] and k >= inner[0]]
            B = [k for k in cls if k % 2 == par[-1] and k > inner[-1]]
            Bc = [k for k in cls if k % 2 == par[-1] and k <= inner[-1]]
            s = 1
            if len(Ac) < len(A):
                A, s = Ac, -s
            if len(Bc) < len(B):
                B, s = Bc, -s
            for k1 in A:
                for kd in B:
                    out.append((s, (k1,) + inner + (kd,)))
    return out


def merged(N, terms):
    """Monomials {exponent vector: integer}, using u_k * conj(u_k) = 1."""
    d = defaultdict(int)
    for c, ks in terms:
        e = [0] * N
        for t, k in enumerate(ks):
            e[k - 1] += 1 if t % 2 == 0 else -1
        d[tuple(e)] += c
    return {e: c for e, c in d.items() if c}


def eliminate(N, terms):
    """Polynomial in independent symbols u_k (even slots) and v_k (odd slots) after
    substituting u_N = -(other odd-position u), u_{N-1} = -(other even-position u)."""
    subs = {N: [k for k in range(1, N, 2)], N - 1: [k for k in range(2, N - 1, 2)]}
    d = defaultdict(int)
    for c, ks in terms:
        us, vs = ks[0::2], tuple(sorted(ks[1::2]))
        choice, sign = [], 1
        for k in us:
            if k in subs:
                choice.append(subs[k])
                sign = -sign
            else:
                choice.append([k])
        for pick in itertools.product(*choice):
            d[tuple(sorted(pick)), vs] += c * sign
    return {k: c for k, c in d.items() if c}


def reduction_is_exact(N, i, j):
    full = [(1, ks) for types in type_words(i, j) for ks in path_sum(N, types)]
    return eliminate(N, full) == eliminate(N, reduced_terms(N, i, j))


def path_formula_is_exact(N, maxdeg, rng):
    """c_ij = (-1)^((N-d)/2) * sum over stays of u_{k1} conj(u_{k2}) u_{k3} ...
    tested in Gaussian rationals for random rational phases."""
    z = []
    for _ in range(N):
        t = Fraction(rng.randint(-9, 9), rng.randint(1, 9))
        z.append(Gauss((1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)))
    # E[k] = exp(i A_{k+1}),  A_k = sum_{l<k} (-1)^(l-1) phi_l
    E = [Gauss(1)]
    for l in range(1, N + 1):
        E.append(E[-1] * (z[l - 1] if l % 2 else z[l - 1].conj()))
    u = [E[k - 1] * E[k] * E[N].conj() for k in range(1, N + 1)]
    co = expand([(x, x.conj()) for x in z], maxdeg, Gauss(1),
                lambda x, y: x + y, lambda x, y: x * y, lambda x: -x)
    if any((i + j) % 2 == 0 for i, j in co):
        return False
    for d in range(1, maxdeg + 1, 2):
        for i in range(d + 1):
            s = Gauss(0)
            for types in type_words(i, d - i):
                for ks in path_sum(N, types):
                    m = Gauss(1)
                    for t, k in enumerate(ks):
                        m = m * (u[k - 1] if t % 2 == 0 else u[k - 1].conj())
                    s = s + m
            if ((N - d) // 2) % 2:
                s = -s
            if not s == co.get((i, d - i), Gauss(0)):
                return False
    return True


# ---- cyclotomic integers, for the published 13-pulse sequence
def cyclotomic(m):
    p = [-1] + [0] * (m - 1) + [1]
    for d in range(1, m):
        if m % d == 0:
            q = cyclotomic(d)
            out = [0] * (len(p) - len(q) + 1)
            for i in range(len(out) - 1, -1, -1):
                out[i] = p[i + len(q) - 1]
                for j, c in enumerate(q):
                    p[i + j] -= out[i] * c
            assert not any(p)
            p = out
    return p


def cyclotomic_order(nums, den, cap):
    """Largest r <= cap with all coefficients of degree <= r equal to zero;
    phases nums[k]*pi/den.  Elements: integer vectors of length M = 2*den
    (group ring), reduced modulo the cyclotomic polynomial for the zero test."""
    M = 2 * den
    f = cyclotomic(M)

    def is_zero(v):
        v = list(v)
        for i in range(M - 1, len(f) - 2, -1):
            c = v[i]
            if c:
                for j, x in enumerate(f):
                    v[i - len(f) + 1 + j] -= c * x
        return not any(v)

    one = (1,) + (0,) * (M - 1)
    co = expand([(k % M, -k % M) for k in nums], cap, one,
                lambda x, y: tuple(a + b for a, b in zip(x, y)),
                lambda x, k: tuple(x[(i - k) % M] for i in range(M)),
                lambda x: tuple(-a for a in x))
    bad = [i + j for (i, j), v in co.items() if not is_zero(v)]
    return (min(bad) - 1) if bad else cap


# =====================================================================
# 2. Box search
# =====================================================================
ABS = 1e-8       # bounds the rounding error of every single row quantity
REL = 1e-11      # bounds the relative rounding error of the row combinations
GROW = 1e-11     # every new half-width is enlarged by this
SLACK = 1e-9     # disc slack
HROW = 0.75      # a row is used only if all its half-widths are at most this
RIDGE = 0.3


class System:
    """Equations Re F_c = 0 (and Im F_c = 0) for angles theta_1..theta_n.
    F_c = sum_t coef_t exp(i e_t . theta) - target_c."""

    def __init__(self, N, degree, palindrome=False, drop=(), merged_rows=None):
        self.N, self.pal = N, palindrome
        m = N // 2
        self.n = n = m if palindrome else N
        self.keys, self.E, self.C = [], [], []
        for d in range(1, degree + 1, 2):
            for i in range(d + 1):
                if (i, d - i) in drop:
                    continue
                mono = merged_rows[i, d - i] if merged_rows else merged(N, reduced_terms(N, i, d - i))
                if palindrome:       # theta_{N+1-k} = -theta_k, middle angle 0
                    q = defaultdict(int)
                    for e, c in mono.items():
                        g = [e[k] - e[N - 1 - k] for k in range(m)]
                        lead = next((x for x in g if x), 0)
                        q[tuple(-x for x in g) if lead < 0 else tuple(g)] += c
                    mono = {e: c for e, c in q.items() if c}
                self.keys.append((i, d - i))
                self.E.append(np.array(list(mono), dtype=float).reshape(len(mono), n))
                self.C.append(np.array(list(mono.values()), dtype=float))
        self.target = np.zeros(len(self.keys), dtype=complex)
        iu = [(a, b) for a in range(n) for b in range(a + 1)]
        self.ia = np.array([a for a, b in iu])
        self.ib = np.array([b for a, b in iu])
        self.diag = np.array([a == b for a, b in iu])
        self.G = []
        for E, C in zip(self.E, self.C):
            # columns: value, gradient factors, second-order factors
            half = np.where(self.diag, 0.5, 1.0)
            self.G.append(np.hstack([C[:, None], C[:, None] * E,
                                     C[:, None] * E[:, self.ia] * E[:, self.ib] * half]))
        self.used = np.array([np.any(E != 0, axis=0) for E in self.E])
        # positions 1..N as signed variables, for the two closing conditions
        if palindrome:
            self.var = np.array([k if k < m else (0 if k == m else N - 1 - k) for k in range(N)])
            self.sgn = np.array([1.0 if k < m else (0.0 if k == m else -1.0) for k in range(N)])
        else:
            self.var, self.sgn = np.arange(N), np.ones(N)

    # ---------------------------------------------------------- closing discs
    def closing(self, x, h):
        """Sum of odd-position units = 0 and sum of even-position units = 0.
        Contracts x, h in place; returns the mask of boxes that stay."""
        keep = np.ones(len(x), bool)
        px = x[:, self.var] * self.sgn
        ph = h[:, self.var] * np.abs(self.sgn)
        wide = ph >= math.pi / 2
        rad = np.where(wide, 1.0, np.sin(np.minimum(ph, math.pi / 2)))
        cen = np.where(wide, 0.0, np.cos(np.minimum(ph, math.pi / 2))) * np.exp(1j * px)
        for par in (0, 1):
            pos = np.arange(par, self.N, 2)
            sc, sr = cen[:, pos].sum(1), rad[:, pos].sum(1)
            keep &= np.abs(sc) <= sr + SLACK
            for k in pos:
                if self.sgn[k] != 1.0:
                    continue
                v = self.var[k]
                c, r = cen[:, k] - sc, sr - rad[:, k] + SLACK     # u_k lies in this disc
                a = np.abs(c)
                live = h[:, v] > 0
                keep &= ~(live & ((a - r > 1) | (a + r < 1)))
                ok = live & (a > 1e-3)
                cs = np.where(ok, (1 + a * a - r * r) / (2 * np.where(ok, a, 1.0)) - SLACK, -2.0)
                ok &= cs > -1
                w = np.arccos(np.clip(cs, -1, 1)) + SLACK
                ang = np.angle(c)
                full = h[:, v] >= math.pi
                new = ok & full & (w < math.pi)
                dl = ang - x[:, v]
                dl = dl - 2 * math.pi * np.round(dl / (2 * math.pi))
                arc = ok & ~full & (np.abs(dl) + w + h[:, v] < 2 * math.pi - SLACK)
                lo = np.maximum(-h[:, v], dl - w)
                hi = np.minimum(h[:, v], dl + w)
                keep &= ~(arc & (lo > hi))
                arc &= lo <= hi
                nx = np.where(new, ang, np.where(arc, x[:, v] + (lo + hi) / 2, x[:, v]))
                nh = np.where(new, w, np.where(arc, (hi - lo) / 2 + GROW, h[:, v]))
                nh = np.minimum(nh, np.where(new, nh, h[:, v] + GROW))
                x[:, v], h[:, v] = nx, nh
        return keep

    # --------------------------------------------------- second-order rows
    def rows(self, x, h):
        """Scaled rows V + L.t + sum Q_ab t_a t_b + rho, |rho| <= T, t in [-1,1]^n."""
        B, n = len(x), self.n
        nq = len(self.ia)
        nr = len(self.keys) * (1 if self.pal else 2)
        R = np.zeros((B, nr, 1 + n + nq))
        T = np.zeros((B, nr))
        scale2 = h[:, self.ia] * h[:, self.ib]
        r = 0
        for c, (E, C, G) in enumerate(zip(self.E, self.C, self.G)):
            allowed = (h[:, self.used[c]] <= HROW).all(1)
            z = np.exp(1j * (x @ E.T))
            re, im = z.real @ G, z.imag @ G
            rem = ((h @ np.abs(E).T) ** 3) @ np.abs(C) / 6 + ABS
            # derivative of exp(i e.x): i e z ; second order: -e e z
            blocks = [(re[:, :1] - self.target[c].real, -im[:, 1:1 + n] * h, -re[:, 1 + n:] * scale2)]
            if not self.pal:
                blocks.append((im[:, :1] - self.target[c].imag, re[:, 1:1 + n] * h, -im[:, 1 + n:] * scale2))
            size = rem + sum(np.abs(b[2]).sum(1) for b in blocks)
            s = np.where(allowed, 1 / size, 0.0)
            for b in blocks:
                R[:, r] = np.hstack(b) * s[:, None]
                T[:, r] = rem * s
                r += 1
        return R, T

    def linear(self, x, h):
        """Uses combinations y.F = 0.  Contracts x, h; returns the stay mask."""
        n = self.n
        R, T = self.rows(x, h)
        F, J = R[:, :, 0], R[:, :, 1:1 + n]
        Jt = J.transpose(0, 2, 1)
        A = Jt @ J + RIDGE * np.eye(n)
        Y = np.linalg.solve(A, Jt)                         # any numbers are allowed here
        t0 = -(Y @ F[:, :, None])
        lam = F + (J @ t0)[:, :, 0]
        Y = np.concatenate([Y, lam[:, None, :]], axis=1)   # last row: exclusion test
        Z = Y @ R
        aY = np.abs(Y)
        w = (aY @ T[:, :, None])[:, :, 0]
        size = np.abs(R).sum(2) + T
        w += REL * ((aY @ size[:, :, None])[:, :, 0] + 1)
        L = Z[:, :, 1:1 + n]
        idx = np.arange(n)
        L[:, idx, idx] -= 1.0
        Q = Z[:, :, 1 + n:]
        dq = Q[:, :, self.diag]
        mid = Z[:, :, 0] + dq.sum(2) / 2
        w += np.abs(L).sum(2) + np.abs(Q).sum(2) - np.abs(dq).sum(2) / 2
        if not (np.isfinite(mid).all() and np.isfinite(w).all()):
            raise ArithmeticError("non-finite bound")       # never drop a box because of a NaN
        keep = np.abs(mid[:, n]) <= w[:, n]
        lo = np.maximum(-1.0, -mid[:, :n] - w[:, :n])
        hi = np.minimum(1.0, -mid[:, :n] + w[:, :n])
        live = h > 0
        keep &= ~(live & (lo > hi)).any(1)
        x += np.where(live, h * (lo + hi) / 2, 0.0)
        h[:] = np.where(live, np.minimum(h * (hi - lo) / 2 + GROW, h + GROW), 0.0)
        return keep

    # --------------------------------------------------------------- driver
    def start(self):
        """Whole search space after fixing the free rotations and conjugation."""
        n = self.n
        x, h = np.zeros((1, n)), np.full((1, n), math.pi)
        x[0, 1], h[0, 1] = math.pi / 2, math.pi / 2 + GROW   # conjugation: theta_2 in [0, pi]
        if not self.pal:
            # q_1 = theta_2 := 0, so conjugation acts on the next even position
            x[0, 1], h[0, 1] = 0.0, 0.0
            if n >= 5:
                x[0, 3], h[0, 3] = math.pi / 2, math.pi / 2 + GROW
            j = 2 * ((n // 2 + 1) // 2)                      # a middle odd position := 0
            x[0, j], h[0, j] = 0.0, 0.0
        return x, h

    def choose(self, h):
        """Index of the variable to split (any choice is valid)."""
        n = self.n
        even = np.zeros(n, bool)
        even[1::2] = True
        inner = ~even
        inner[0] = False
        if not self.pal:
            inner[n - 1] = False
        hq = np.where(even, h, 0)
        hp = np.where(inner, h, 0)
        k = h.argmax(1)
        k = np.where(hp.max(1) > 0.2, hp.argmax(1), k)
        k = np.where(hq.max(1) > 0.2, hq.argmax(1), k)
        return k

    def search(self, box=None, batch=2048, max_boxes=None, hmin=1e-3, seed=None):
        """Returns (excluded, boxes, smallest width, surviving box or None)."""
        x, h = box if box is not None else self.start()
        stack = [(x.copy(), h.copy())]
        size = len(x)
        count, small = 0, math.pi
        while stack:
            xs, hs, got = [], [], 0
            while stack and got < batch:
                a, b = stack.pop()
                if got + len(a) > batch:
                    cut = got + len(a) - batch
                    stack.append((a[:cut], b[:cut]))
                    a, b = a[cut:], b[cut:]
                xs.append(a)
                hs.append(b)
                got += len(a)
            x, h = np.concatenate(xs), np.concatenate(hs)
            count += len(x)
            if not (np.isfinite(x).all() and np.isfinite(h).all() and np.abs(x).max() < 20):
                raise ArithmeticError("box out of range")
            k = self.closing(x, h)
            x, h = x[k], h[k]
            if not len(x):
                continue
            before = h.sum(1)
            k = self.linear(x, h)
            x, h, before = x[k], h[k], before[k]
            if not len(x):
                continue
            wide = h.max(1)
            small = min(small, wide.min())
            if small < hmin:
                j = wide.argmin()
                return False, count, small, (x[j], h[j])
            if max_boxes and count > max_boxes:
                return False, count, small, None
            again = h.sum(1) < 0.9 * before          # good progress: contract once more
            if again.any():
                stack.append((x[again], h[again]))
            x, h = x[~again], h[~again]
            if len(x):
                j = self.choose(h)
                i = np.arange(len(x))
                half = h[i, j] / 2
                x2, h2 = x.copy(), h.copy()
                x[i, j] -= half
                x2[i, j] += half
                h[i, j] = h2[i, j] = half + GROW
                stack.append((x, h))
                stack.append((x2, h2))
        return True, count, small, None


# =====================================================================
# 3. Tests of the box search itself
# =====================================================================
def keeps_planted_solution(S, rng, trials, boxes_per_trial=64):
    """Shift the right-hand sides so that a random closed configuration is an exact
    solution.  No box that contains it may be removed, and contraction must keep it."""
    n, m = S.n, S.N // 2
    for _ in range(trials):
        # closed polygons, by random choice and Newton-free completion
        def polygon(c):
            while True:
                t = rng.uniform(0, 2 * math.pi, c - 2)
                s = -np.exp(1j * t).sum()
                if 1e-2 < abs(s) < 1.99:
                    g = math.acos(abs(s) / 2)
                    return np.concatenate([t, [np.angle(s) + g, np.angle(s) - g]])
        star = np.zeros(S.N)
        star[0::2], star[1::2] = polygon(m + 1), polygon(m)
        S.target = np.array([(C * np.exp(1j * (E @ star))).sum() for E, C in zip(S.E, S.C)])
        h = 10 ** rng.uniform(-3, 0.4, (boxes_per_trial, n))
        x = star + h * rng.uniform(-1, 1, h.shape)
        for _round in range(3):
            if not S.closing(x, h).all():
                return False
            d = x - star
            d -= 2 * math.pi * np.round(d / (2 * math.pi))
            if not (np.abs(d) <= h + 1e-9).all():
                return False
            if not S.linear(x, h).all():
                return False
            d = x - star
            d -= 2 * math.pi * np.round(d / (2 * math.pi))
            if not (np.abs(d) <= h + 1e-9).all():
                return False
    S.target = np.zeros(len(S.keys), dtype=complex)
    return True


def taylor_bound_holds(S, rng, trials):
    """The scaled rows enclose the true values at random points of random boxes."""
    n = S.n
    h = 10 ** rng.uniform(-3, math.log10(HROW), (trials, 1)) * rng.uniform(0.3, 1, (trials, n))
    x = rng.uniform(0, 2 * math.pi, (trials, n))
    t = rng.choice([-1.0, 1.0, 0.0], (trials, n)) * rng.uniform(0.9, 1, (trials, n))
    R, T = S.rows(x, h)
    model = R[:, :, 0] + (R[:, :, 1:1 + n] * t[:, None, :]).sum(2) \
        + (R[:, :, 1 + n:] * (t[:, S.ia] * t[:, S.ib])[:, None, :]).sum(2)
    r = 0
    worst = 0.0
    for E, C in zip(S.E, S.C):
        val = np.exp(1j * ((x + h * t) @ E.T)) @ C
        # recover the scale from the remainder
        rem = ((h @ np.abs(E).T) ** 3) @ np.abs(C) / 6 + ABS
        for part in ((val.real,) if S.pal else (val.real, val.imag)):
            s = T[:, r] / rem
            err = np.abs(model[:, r] - part * s)
            if not (err <= T[:, r] * (1 + 1e-9) + 1e-9).all():
                return False, worst
            worst = max(worst, (err / T[:, r]).max())
            r += 1
    return True, worst


def thetas(phases):
    N = len(phases)
    A = [0.0]
    for l in range(1, N + 1):
        A.append(A[-1] + (phases[l - 1] if l % 2 else -phases[l - 1]))
    return np.array([A[k - 1] + A[k] - A[N] for k in range(1, N + 1)])


# =====================================================================
U13a = ([0, 9, 42, 11, 8, 37, 2, 37, 8, 11, 42, 9, 0], 24)
U5a = ([0, 5, 2, 5, 0], 6)
U25a = ([0, 5, 2, 5, 0, 11, 4, 1, 4, 11, 2, 7, 4, 7, 2, 11, 4, 1, 4, 11, 0, 5, 2, 5, 0], 6)


def main():
    long_run = "--palindrome15" in sys.argv[1:]
    print("A. Exact algebra")
    rng = random.Random(72)
    check("path formula for c_ij, degrees 1 and 3, N = 3,5,7,9,11 (Gaussian rationals)",
          all(path_formula_is_exact(N, 3, rng) for N in (3, 5, 7, 9, 11) for _ in range(2)))
    check("path formula for c_ij, degrees 1, 3 and 5, N = 7 and 13 (Gaussian rationals)",
          path_formula_is_exact(7, 5, rng) and path_formula_is_exact(13, 5, rng))
    check("reduced degree-3 sums equal the path sums modulo the degree-1 equations, N = 5..13",
          all(reduction_is_exact(N, i, 3 - i) for N in (5, 7, 9, 11, 13) for i in range(4)))
    check("reduced degree-5 sums equal the path sums modulo the degree-1 equations, N = 13",
          all(reduction_is_exact(13, i, 5 - i) for i in range(6)))

    print("B. Upper bound: published sequence U13a, exact cyclotomic arithmetic")
    check("U13a (13 pulses) cancels errors through order 4 and not order 6",
          cyclotomic_order(U13a[0], U13a[1], 6) == 4)
    check("control values: U5a has order 2, U25a has order 8",
          cyclotomic_order(U5a[0], U5a[1], 4) == 2 and cyclotomic_order(U25a[0], U25a[1], 10) == 8)

    print("C. Tests of the box arithmetic")
    nr = np.random.default_rng(12407)
    S11 = System(11, 3)
    P13 = System(13, 5, palindrome=True)
    ok, worst = taylor_bound_holds(S11, nr, 5000)
    check("N=11 second-order model encloses 5000 sampled values (largest error/bound %.3f)" % worst, ok)
    ok, worst = taylor_bound_holds(P13, nr, 5000)
    check("palindromic N=13 model encloses 5000 sampled values (largest error/bound %.3f)" % worst, ok)
    check("N=11: 12800 boxes around planted solutions are kept, and the solution stays inside",
          keeps_planted_solution(S11, nr, 200))

    print("D. Lower bound for order 4 (Theorem 1)")
    # N=1: c_10 has modulus 1.  N=3: the only even position gives |c_01| = 1.
    one_term = len(reduced_terms(3, 0, 1)) == 1 and len(reduced_terms(1, 1, 0)) == 1
    check("N=1 and N=3: one degree-1 coefficient is a single unit number", one_term)
    # N=5: q = (1,-1); the reduced a*^3 sum is a single unit number.
    r5 = merged(5, reduced_terms(5, 0, 3))
    check("N=5: with degree 1 cancelled, the a*^3 coefficient is a single unit number",
          len(r5) == 1 and abs(list(r5.values())[0]) == 1)
    for N in (7, 9):
        ok, cnt, small, _ = System(N, 3).search()
        check("N=%d: order 4 excluded (%d boxes, smallest width %.3f)" % (N, cnt, small), ok)
    ok, cnt, small, _ = S11.search()
    check("N=11: order 4 excluded, all phases free (%d boxes, smallest width %.3f)" % (cnt, small), ok)

    print("E. Palindromes of 13 pulses at order 6 (Theorem 2)")
    ok, cnt, small, _ = P13.search()
    check("N=13 palindromic: order 6 excluded (%d boxes, smallest width %.3f)" % (cnt, small), ok)
    if long_run:
        ok, cnt, small, _ = System(15, 5, palindrome=True).search()
        check("N=15 palindromic: order 6 excluded (%d boxes, smallest width %.3f)" % (cnt, small), ok)

    print("F. Controls (searches 16, 17, 20, 21 must NOT exclude; 22 must exclude)")
    ok, cnt, small, _ = System(11, 1).search()
    check("N=11 with only the degree-1 equations: a box survives", not ok and small < 1e-3)
    ok, cnt, small, _ = System(11, 3, drop=((2, 1), (1, 2))).search()
    check("N=11 without the two mixed degree-3 equations: a box survives", not ok and small < 1e-3)
    # U13a solves order 4.  The same code must keep it, for all phases free and palindromic.
    th = thetas([k * math.pi / U13a[1] for k in U13a[0]])
    S13 = System(13, 3)
    res = max(abs((C * np.exp(1j * (E @ th))).sum()) for E, C in zip(S13.E, S13.C))
    check("U13a solves the reduced N=13 order-4 equations (largest residual %.1e)" % res, res < 1e-12)
    good = True
    for w in (0.02, 0.1, 0.3, 0.6):
        x = th[None, :] + w * nr.uniform(-1, 1, (200, 13))
        h = np.full((200, 13), w)
        good &= bool(S13.closing(x, h).all() and S13.linear(x, h).all())
    check("N=13, order 4: 800 boxes around U13a are all kept", good)
    ok, cnt, small, box = S13.search(box=(th[None, :] + 0.05, np.full((1, 13), 0.1)))
    check("N=13, order 4, search near U13a: a box survives", not ok and small < 1e-3)
    ok, cnt, small, box = System(13, 3, palindrome=True).search()
    check("N=13 palindromic, order 4, full search: a box survives", not ok and small < 1e-3)
    ok, cnt, small, _ = System(13, 5).search(box=(th[None, :] + 0.02, np.full((1, 13), 0.04)))
    check("N=13, order 6, search near U13a: excluded, because U13a stops at order 4", ok)
    bad = list(U13a[0])
    bad[6] += 1
    check("U13a with one phase changed by pi/24 loses order 4", cyclotomic_order(bad, 24, 4) < 4)
    broken = reduced_terms(11, 3, 0)
    broken = [(-broken[0][0], broken[0][1])] + broken[1:]
    full = [(1, ks) for types in type_words(3, 0) for ks in path_sum(11, types)]
    check("a wrong sign in one reduced term is detected by the exact comparison",
          eliminate(11, full) != eliminate(11, broken))

    print("RESULT: ALL %d CHECKS PASSED" % PASS)
    print("Proved: n(4) = 13. Hence n(r) >= 13 for every r >= 4, in particular 13 <= n(6) <= 25.")
    print("Proved: no palindromic sequence of 13 pulses cancels errors through order 6.")
    if long_run:
        print("Proved: no palindromic sequence of 15 pulses cancels errors through order 6.")
    print("Not decided: whether some sequence of 13 to 23 pulses reaches order 6.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
