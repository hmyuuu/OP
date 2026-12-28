#!/usr/bin/env python3
"""Exact check of the PC-1552 challenge (standard library, single thread, no network).

Source: J. Wiersig and S. Rotter, Rep. Prog. Phys. 89, 067501 (2026),
doi:10.1088/1361-6633/ae75a2, arXiv:2603.10614v2.

Everything is rebuilt from the paper's matrices W, H0 and H1. The quoted
closed forms are only compared with the result. Numbers are Fractions, or
pairs of Fractions for complex values. Units: hbar = 1, incoming photon flux = 1.

Two facts keep every matrix rational:
  * W enters only as W ... W^dagger, so its factor sqrt(gamma/2) appears squared.
  * For a ring chain, a diagonal similarity moves V_k V_k^* to one side
    (entries |V_k|^2 and 1). It changes neither the end-ring LDOS nor S.
"""
from fractions import Fraction as F


class C:
    """Gaussian rational number."""
    __slots__ = ("re", "im")

    def __init__(self, re=0, im=0):
        self.re, self.im = F(re), F(im)

    def __add__(self, o): return C(self.re + o.re, self.im + o.im)
    def __sub__(self, o): return C(self.re - o.re, self.im - o.im)
    def __mul__(self, o):
        return C(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
    def conj(self): return C(self.re, -self.im)
    def abs2(self): return self.re ** 2 + self.im ** 2
    def inv(self):
        n = self.abs2()
        return C(self.re / n, -self.im / n)
    def __eq__(self, o): return self.re == o.re and self.im == o.im


ZERO, ONE = C(0), C(1)


def mul(a, b):
    out = []
    for row in a:
        line = []
        for j in range(len(b[0])):
            s = ZERO
            for k, x in enumerate(row):
                s = s + x * b[k][j]
            line.append(s)
        out.append(line)
    return out


def dag(a): return [[a[i][j].conj() for i in range(len(a))] for j in range(len(a[0]))]
def scale(a, z): return [[x * z for x in r] for r in a]
def add(a, b): return [[x + y for x, y in zip(r, s)] for r, s in zip(a, b)]
def eye(n): return [[ONE if i == j else ZERO for j in range(n)] for i in range(n)]
def is_zero(a): return all(x == ZERO for r in a for x in r)


def inverse(a):
    n = len(a)
    m = [list(r) + e for r, e in zip(a, eye(n))]
    for c in range(n):
        p = next(r for r in range(c, n) if not m[r][c] == ZERO)
        m[c], m[p] = m[p], m[c]
        q = m[c][c].inv()
        m[c] = [x * q for x in m[c]]
        for r in range(n):
            if r != c:
                f = m[r][c]
                m[r] = [x - f * y for x, y in zip(m[r], m[c])]
    return [r[n:] for r in m]


def need(ok, message):
    if not ok:
        raise AssertionError(message)


# ---------- models (omega measured from the ring frequency omega_0) ----------

def chain(v2, gamma, kappa=F(0)):
    """Ring chain; ring 1 meets the waveguide. v2 = squared couplings |V_k|^2."""
    n = len(v2) + 1
    h = [[ZERO] * n for _ in range(n)]
    for i in range(n):
        h[i][i] = C(0, -(kappa + (gamma if i == 0 else 0)) / 2)
    for k, x in enumerate(v2):
        h[k][k + 1], h[k + 1][k] = C(x), ONE
    return h


def green(h): return inverse(scale(h, C(-1)))


def qfi_transmission(h, gamma, site):
    """4|dS/d(eps)|^2 with dS = -2i W^dag G |j><j| G W, Eqs. (3), (17), (74)."""
    g = green(h)
    return 16 * (gamma / 2) ** 2 * (g[0][site] * g[site][0]).abs2()


def qfi_ldos(h, site):
    """16 pi^2 rho_j^2 = 16 (Im G_jj)^2, Eq. (34). Lossless case only."""
    return 16 * green(h)[site][site].im ** 2


def pole_decay_if_ep(h, rate):
    """Prove that h is one full-order Jordan block at -i*rate."""
    n = len(h)
    nil = add(h, scale(eye(n), C(0, rate)))
    p = eye(n)
    for _ in range(n - 1):
        p = mul(p, nil)
    need(not is_zero(p), "nilpotent part has too low an order: not a full EP")
    need(is_zero(mul(p, nil)), "eigenvalues do not coalesce: not an EP")
    return rate


def matched_ratio(ep, regular, factor, comparison):
    """ep, regular = (QFI, decay rate). Needs equal decay and the stated ratio."""
    need(ep[1] == regular[1], "decay rates are not matched")
    need(ep[0] == factor * regular[0], f"ratio is {ep[0] / regular[0]}, not {factor}")
    print(f"  {comparison}: {ep[0]} / {regular[0]} = {factor} at decay rate {ep[1]}")


def no_ep_gain(ep, regular):
    """The universal reading of the card: an EP never beats a regular mode."""
    need(ep <= regular, f"counterexample: EP {ep} > regular {regular}")


def isolated(c, kappa=F(0)):
    """One ring with waveguide coupling c: (QFI, decay rate)."""
    return qfi_transmission(chain([], c, kappa), c, 0), (c + kappa) / 2


def main():
    g = F(1)                                   # unit: gamma = 1

    print("1. Lossless rings at matched decay rate, gamma = 1")
    h2 = chain([F(1, 16)], g)
    ep2 = qfi_transmission(h2, g, 1), pole_decay_if_ep(h2, F(1, 4))
    need(ep2[0] == qfi_ldos(h2, 1) == 1024, "Eq. (56)")
    need(isolated(F(1, 2))[0] == 256, "Eq. (57)")
    matched_ratio(ep2, isolated(F(1, 2)), F(4), "second-order EP / isolated mode")
    h3 = chain([F(2, 27), F(1, 108)], g)
    ep3 = qfi_transmission(h3, g, 2), pole_decay_if_ep(h3, F(1, 6))
    need(ep3[0] == qfi_ldos(h3, 2) == 4096, "Eq. (67)")
    need(isolated(F(1, 3))[0] == 576, "Eq. (69)")
    matched_ratio(ep3, isolated(F(1, 3)), F(64, 9), "third-order EP / isolated mode")

    print("2. Ring with a partial mirror: EP (rho > 0) against DP (rho = 0)")

    def mirror(rho, tau):
        need(rho ** 2 + tau ** 2 == 1, "mirror is not lossless")
        w = [[ONE, ZERO], [C(rho), C(tau)]]                    # times sqrt(1/2)
        h = [[C(0, F(-1, 2)), ZERO], [C(0, -rho), C(0, F(-1, 2))]]
        hsys = add(h, scale(mul(w, dag(w)), C(0, F(1, 2))))
        need(is_zero(add(hsys, scale(dag(hsys), C(-1)))), "closed system not Hermitian")
        gr = green(h)
        q = mul(dag(w), mul(dag(gr), mul([[ZERO, ONE], [ONE, ZERO]], mul(gr, w))))
        q = scale(q, C(-1))                                    # Eq. (23), 2 * 1/2 = 1
        tr, det = (q[0][0] + q[1][1]).re, (q[0][0] * q[1][1] - q[0][1] * q[1][0]).re
        top = 4 * (1 + rho)                                    # claimed ||Q||
        hit = [s for s in (top, -top) if s * s - tr * s + det == 0]
        need(hit and all(abs(tr - s) <= top for s in hit), "Eq. (73) norm")
        return 4 * top ** 2

    dp = mirror(F(0), F(1))
    for rho, tau in ((F(3, 5), F(4, 5)), (F(1), F(0))):
        need(mirror(rho, tau) == dp * (1 + rho) ** 2, "Eq. (73)")
        print(f"  rho = {rho}: {mirror(rho, tau)} / {dp} = {(1 + rho) ** 2}")

    print("3. Lossless two rings: the unbounded QFI is on the regular side")
    # QFI = 4 x^2/det^4 with x = |V|^2 and det linear in x, so 5 points fix it. Use 8.
    for k in range(8):
        v2 = F(1, 16) / 4 ** k
        need(qfi_transmission(chain([v2], g), g, 1) == 4 / v2 ** 2, "Eq. (55)")
    for k in (0, 1, 2, 3):
        v2 = F(1, 16) / 4 ** k
        print(f"  |V| = gamma/{4 * 2 ** k}: QFI = {4 / v2 ** 2}" + ("  (EP)" if k == 0 else ""))

    print("4. Uniform internal loss kappa: the matched-decay comparison changes sign")

    def lossy(kappa):
        h = chain([F(1, 16)], g, kappa)
        rate = pole_decay_if_ep(h, F(1, 4) + kappa / 2)
        reg, reg_rate = isolated(F(1, 2), kappa)
        need(rate == reg_rate, "total decay rates differ")
        return qfi_transmission(h, g, 1), reg

    # Both are const/(polynomial in kappa of degree 8 or 4), so 9 points fix them. Use 12.
    for n in range(12):
        k = F(n, 20)
        a, b = lossy(k)
        need(a == 1024 / (1 + 2 * k) ** 8, "Eq. (77)")
        need(b == 16 / (F(1, 2) + k) ** 4, "Eq. (78)")
        need(a / b == 4 / (1 + 2 * k) ** 4, "ratio")
    for k in (F(0), F(1, 10), F(2071, 10000), F(2072, 10000), F(1, 2)):
        a, b = lossy(k)
        print(f"  kappa/gamma = {float(k):.4f}: EP/isolated = {float(a / b):.6f}")
    need(lossy(F(2071, 10000))[0] > lossy(F(2071, 10000))[1], "below kappa_c")
    need(lossy(F(2072, 10000))[0] < lossy(F(2072, 10000))[1], "above kappa_c")
    print("  ratio = 4/(1 + 2 kappa/gamma)^4, so kappa_c = (sqrt(2) - 1) gamma/2")
    for k in (F(1, 10), F(1, 2)):                              # Eqs. (79), (80)
        x = (1 + k) * k / 4
        best = qfi_transmission(chain([x], g, k), g, 1)
        need(best == 4 / (k ** 2 * (1 + k) ** 2), "Eq. (80)")
        need(all(qfi_transmission(chain([x * s], g, k), g, 1) < best
                 for s in (F(1, 2), F(9, 10), F(11, 10), F(2))), "Eq. (79)")

    print("5. Fixed kappa = 1 and freely tuned waveguide coupling (reading of Fig. 5b)")
    ep = lambda c: qfi_transmission(chain([c ** 2 / 16], c, F(1)), c, 1)
    iso = lambda c: isolated(c, F(1))[0]
    # 4 - iso = 4[(c+1)^4 - 16c^2]/(c+1)^4 >= 0. d(log ep)/dc = (12 - 2c)/(c(c+2)).
    need(ep(F(6)) == F(729, 256) and iso(F(1)) == 4, "peak values")
    need(all(ep(c) < ep(F(6)) for c in (F(1), F(5), F(7), F(20))), "EP peak")
    need(all(iso(c) < 4 for c in (F(1, 2), F(9, 10), F(11, 10), F(3))), "isolated peak")
    print("  best EP = 729/256 = 2.847656, best isolated mode = 4")

    print("6. Negative controls: each wrong input must be rejected")
    controls = [
        ("card read as 'an EP never beats a regular mode'",
         lambda: no_ep_gain(ep2[0], isolated(F(1, 2))[0])),
        ("opposite slogan 'an EP always wins' (kappa/gamma = 1/2)",
         lambda: no_ep_gain(*reversed(lossy(F(1, 2))))),
        ("isolated ring with unmatched decay (coupling gamma)",
         lambda: matched_ratio(ep2, isolated(F(1)), F(4), "bad")),
        ("wrong enhancement factor 2",
         lambda: matched_ratio(ep2, isolated(F(1, 2)), F(2), "bad")),
        ("|V| = gamma/3 presented as an EP",
         lambda: pole_decay_if_ep(chain([F(1, 9)], g), F(1, 4))),
        ("two uncoupled equal modes presented as an EP",
         lambda: pole_decay_if_ep([[C(0, F(-1, 4)), ZERO], [ZERO, C(0, F(-1, 4))]], F(1, 4))),
        ("frequency shift placed in the upper ring",
         lambda: need(qfi_transmission(h2, g, 0) == 1024, "QFI is 0 there")),
    ]
    for name, bad in controls:
        try:
            bad()
        except AssertionError as e:
            print(f"  rejected: {name} [{e}]")
        else:
            raise SystemExit(f"FAIL: control was accepted: {name}")

    print(f"PASS: all exact checks hold and {len(controls)} of {len(controls)} negative controls were rejected")


if __name__ == "__main__":
    main()
