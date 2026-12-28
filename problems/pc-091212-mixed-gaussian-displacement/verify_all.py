#!/usr/bin/env python3
"""Exact verifier for OP-0038 (mixed Gaussian displacement metrology), partial result.

Standard library only, one thread.  All arithmetic is exact (fractions.Fraction).
Square roots occur in two places only and are replaced by rigorous rational bounds.
Random points have a fixed seed.  They test the identities and inequalities of
proof.md on instances; the general statements are proved in proof.md.
"""
from fractions import Fraction as F
from math import isqrt
import random

rng = random.Random(38)
COUNT = 0


def check(name, ok):
    global COUNT
    if not ok:
        raise SystemExit("FAIL  " + name)
    COUNT += 1
    print("PASS  " + name)


# ---------- exact linear algebra ----------
def eye(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]


def mul(A, B):
    Bt = list(zip(*B))
    return [[sum((x * y for x, y in zip(r, c)), F(0)) for c in Bt] for r in A]


def add(A, B, s=1):
    return [[x + s * y for x, y in zip(r, q)] for r, q in zip(A, B)]


def scal(c, A):
    return [[c * x for x in r] for r in A]


def tr(A):
    return sum(A[i][i] for i in range(len(A)))


def T(A):
    return [list(r) for r in zip(*A)]


def inv(A):
    n = len(A)
    M = [list(r) + e for r, e in zip(A, eye(n))]
    for i in range(n):
        p = next(k for k in range(i, n) if M[k][i] != 0)
        M[i], M[p] = M[p], M[i]
        d = M[i][i]
        M[i] = [x / d for x in M[i]]
        for k in range(n):
            if k != i and M[k][i] != 0:
                c = M[k][i]
                M[k] = [x - c * y for x, y in zip(M[k], M[i])]
    return [r[n:] for r in M]


def posdef(A):
    """Positive definiteness by exact symmetric elimination."""
    A = [list(r) for r in A]
    n = len(A)
    for i in range(n):
        if A[i][i] <= 0:
            return False
        for k in range(i + 1, n):
            c = A[k][i] / A[i][i]
            A[k] = [x - c * y for x, y in zip(A[k], A[i])]
    return True


def rnd(lo=-3, hi=3, d=7):
    return F(rng.randint(lo * d, hi * d), d)


def sqrt_bounds(x, scale=10 ** 30):
    x = F(x)
    k = isqrt(x.numerator * scale * scale // x.denominator)
    return F(k, scale), F(k + 1, scale)


# ordering of quadratures below: (x_1..x_m, p_1..p_m)
def omega(m):
    Z = [[F(0)] * (2 * m) for _ in range(2 * m)]
    for i in range(m):
        Z[i][m + i], Z[m + i][i] = F(1), F(-1)
    return Z


def random_unitary(m):
    """Rational U = X + iY through the Cayley transform, as the real matrix
    [[X,-Y],[Y,X]] (orthogonal and symplectic)."""
    A = [[F(0)] * m for _ in range(m)]
    B = [[F(0)] * m for _ in range(m)]
    for i in range(m):
        B[i][i] = rnd(-2, 2)
        for j in range(i):
            A[i][j] = rnd(-1, 1)
            A[j][i] = -A[i][j]
            B[i][j] = B[j][i] = rnd(-1, 1)
    G = [A[i] + [-x for x in B[i]] for i in range(m)] + [B[i] + A[i] for i in range(m)]
    I = eye(2 * m)
    return mul(inv(add(I, G, -1)), add(I, G))


def Hm(m, h11, h12, h22):
    Z = [[F(0)] * (2 * m) for _ in range(2 * m)]
    for i in range(m):
        Z[i][i], Z[i][m + i], Z[m + i][i], Z[m + i][m + i] = h11, h12, h12, h22
    return Z


def info(K, H, mean):
    """2 mean^T K mean + (1/2) Tr (K H)^2."""
    KH = mul(K, H)
    n = len(K)
    q = sum(mean[i] * K[i][j] * mean[j] for i in range(n) for j in range(n))
    return 2 * q + tr(mul(KH, KH)) / 2


def ab(nu, z):
    al, be = 1 / (nu + z), z / (1 + nu * z)
    return (al + be) / 2, (al - be) / 2


# ================= 1. seeds =================
def section_seeds():
    for m in (2, 3):
        for _ in range(3):
            nu = 1 + F(rng.randint(1, 40), 10)
            s, T0 = nu * nu - 1, nu + 1 / nu
            z = [F(rng.randint(1, 12), 12) for _ in range(m)]
            O = random_unitary(m)
            D = [[F(0)] * (2 * m) for _ in range(2 * m)]
            Dk = [[F(0)] * (2 * m) for _ in range(2 * m)]
            for i in range(m):
                a, b = ab(nu, z[i])
                D[i][i], D[m + i][m + i] = z[i], 1 / z[i]
                Dk[i][i], Dk[m + i][m + i] = a + b, a - b
                assert (nu - s * a) ** 2 - (s * b) ** 2 == 1 and a >= b >= 0 and b <= 1 / (2 * nu)
            M, Om = mul(T(O), mul(D, O)), omega(m)
            K = mul(T(O), mul(Dk, O))
            I = eye(2 * m)
            W = add(scal(nu, I), scal(s, K), -1)
            ok = mul(O, T(O)) == I and mul(mul(O, Om), T(O)) == Om
            ok &= mul(mul(M, Om), M) == Om and mul(K, add(scal(nu, I), M)) == I
            ok &= mul(mul(W, Om), W) == Om
            Wi = inv(W)
            Zm = add(scal(T0, I), add(W, Wi), -1)
            ok &= Zm == mul(Wi, mul(add(W, scal(1 / nu, I), -1), add(scal(nu, I), W, -1)))
            ok &= posdef(Zm)
            if not ok:
                return False
    return True


# ================= 2. master identity =================
def one_mode(a, b, cs, sn, c2, s2, t, ta, r2):
    """One-mode objective g and dark value d; (cs,sn)=(cos,sin)psi, (c2,s2)=(cos,sin)2phi."""
    d = (t * t + ta * ta) * (a * a + b * b) + 4 * t * ta * a * b
    g = (t * t * (a * a + b * b) + 4 * t * ta * a * b * cs
         + ta * ta * (a * a + b * b * (cs * cs - sn * sn)) + 2 * r2 * (a + b * (cs * c2 + sn * s2)))
    return g, d


def section_master():
    controls = 0
    for m in (2, 2, 2, 3, 3, 4):
        nu = 1 + F(rng.randint(1, 40), 10)
        h1 = F(rng.randint(1, 9), 5)
        h2 = h1 * F(rng.randint(-10, 9), 10)
        t, ta = (h1 + h2) / 2, (h1 - h2) / 2
        q = [F(rng.randint(0, 9), 9) for _ in range(m)]
        abz = [ab(nu, x) for x in q]
        O = random_unitary(m)
        X = [r[:m] for r in O[:m]]
        Y = [r[:m] for r in O[m:]]
        Dk = [[F(0)] * (2 * m) for _ in range(2 * m)]
        for i, (a, b) in enumerate(abz):
            Dk[i][i], Dk[m + i][m + i] = a + b, a - b
        K = mul(T(O), mul(Dk, O))
        u = F(rng.randint(-8, 8), 5)
        cphi, sphi = (1 - u * u) / (1 + u * u), 2 * u / (1 + u * u)
        c2, s2 = cphi ** 2 - sphi ** 2, 2 * cphi * sphi
        r = F(rng.randint(1, 9), 4)
        mean = [F(0)] * (2 * m)
        mean[0], mean[m] = r * cphi, r * sphi
        f = info(K, Hm(m, h1, F(0), h2), mean)
        # A = U^* a U and B = U^* b conj(U), imaginary parts
        ImA = [[sum(abz[i][0] * (X[i][k] * Y[i][l] - Y[i][k] * X[i][l]) for i in range(m)) for l in range(m)] for k in range(m)]
        ImB = [[-sum(abz[i][1] * (X[i][k] * Y[i][l] + Y[i][k] * X[i][l]) for i in range(m)) for l in range(m)] for k in range(m)]
        Phi, split, var1, var2 = F(0), F(0), F(0), F(0)
        for i, (a, b) in enumerate(abz):
            xi, et = X[i][0], -Y[i][0]            # conj(U_i1) = sqrt(p) e^{i psi/2}
            p = xi * xi + et * et
            pc, ps = xi * xi - et * et, 2 * xi * et   # p cos psi, p sin psi
            g_dummy, d = one_mode(a, b, F(1), F(0), c2, s2, t, ta, F(0))
            Phi += d - 8 * t * ta * a * b * et * et + 2 * r * r * (a * p + b * (pc * c2 + ps * s2))
            var1 += b * ps
            if p:
                g, _ = one_mode(a, b, pc / p, ps / p, c2, s2, t, ta, r * r)
                split += p * g + (1 - p) * d
                var2 += p * (b * ps / p) ** 2
            else:
                split += d
        Phi -= 2 * ta * ta * var1 ** 2
        rest = 2 * ta * ta * (sum(x * x for R in ImA for x in R) + sum(x * x for R in ImB for x in R) - ImB[0][0] ** 2)
        rest += 8 * t * ta * sum(abz[i][0] * abz[i][1] * Y[i][j] ** 2 for i in range(m) for j in range(1, m))
        if not (Phi - f == rest and rest >= 0 and ImB[0][0] ** 2 == var1 ** 2):
            return False, 0
        V = var2 - var1 ** 2
        if not (Phi == split + 2 * ta * ta * V and 0 <= V <= 1 / (4 * nu * nu)):
            return False, 0
        controls += (Phi != split)      # the variance term cannot be dropped
    return True, controls


# ================= 3. isotropic-complement theorem (v_perp^T H v_perp = 0) =================
def graph_state(w, G):
    m = len(w)
    N = [[w[i] if i == j else F(0) for j in range(m)] for i in range(m)]
    Ni = [[1 / w[i] if i == j else F(0) for j in range(m)] for i in range(m)]
    R = mul(N, G)
    Q = add(Ni, mul(G, R))
    return [N[i] + R[i] for i in range(m)] + [T(R)[i] + Q[i] for i in range(m)], R, Q


def cov_from_W(W, H, nu):
    s = nu * nu - 1
    K = scal(1 / s, add(scal(nu, eye(len(W))), W, -1))
    return info(K, H, [F(0)] * len(W))


def section_graph():
    n = 0
    while n < 12:
        m = 2 + n % 3
        nu = F(rng.randint(3, 8))
        s, T0 = nu * nu - 1, nu + 1 / nu
        w = [F(rng.randint(4, 12), 6) for _ in range(m)]
        G = [[F(0)] * m for _ in range(m)]
        for i in range(m):
            for j in range(i + 1):
                G[i][j] = G[j][i] = F(rng.randint(-5, 5), 12)
        W, R, Q = graph_state(w, G)
        if not posdef(add(scal(nu, eye(2 * m)), W, -1)):
            continue
        a, b = rnd(), rnd()
        coupled = cov_from_W(W, Hm(m, a, b, F(0)), nu)
        prod = F(0)
        for k in range(m):
            cc = w[k] * Q[k][k] - 1        # c'^2 of the pure one-mode replacement
            if not (cc >= R[k][k] ** 2 and w[k] + Q[k][k] <= T0):
                return False
            # sign average with mean R_kk; the objective is affine in c at fixed c^2
            H1 = Hm(1, a, b, F(0))
            val = [cov_from_W([[w[k], c], [c, Q[k][k]]], H1, nu) for c in (R[k][k], R[k][k] + 1, F(0))]
            # c^2 enters only as 2 b^2 c^2 / (2 s^2): replace R_kk^2 by cc
            prod += val[0] + b * b * (cc - R[k][k] ** 2) / (s * s)
        if coupled != prod:
            return False
        n += 1
    return True


# ================= 4. problem example =================
def section_example():
    nu, s = F(2), F(3)
    # scaled objective for Tr H = 0, h1 = 1, phi = pi/4, with sigma = s m |v|^2:
    # (s^2/2) g = nu*sigma + (s+2)/2 + X^2 + sigma*Y - (nu+sigma) sqrt(1+X^2+Y^2)
    for _ in range(20):
        q = F(rng.randint(10, 20), 10)
        S, R = (q - 1 / q) / 2, (q + 1 / q) / 2
        u = rnd()
        cs, sn = (1 - u * u) / (1 + u * u), 2 * u / (1 + u * u)
        r2 = F(rng.randint(1, 9), 7)
        g, _ = one_mode((nu - R) / s, S / s, cs, sn, F(0), F(1), F(0), F(1), r2)
        sig = s * r2
        if s * s / 2 * g != nu * sig + (s + 2) / 2 + (S * cs) ** 2 + sig * S * sn - (nu + sig) * R:
            return False
    Sb, Rb = F(3, 4), F(5, 4)
    out = {}
    for m in (1, 4):
        sig = s * m * F(2, 25)
        L, const = nu + sig, nu * sig + (s + 2) / 2
        # convex in X^2 at fixed Y, hence maximum at X=0 or on the circle S=Sb
        ystar = sig / 2                    # circle: Sb^2 - Y^2 + sig Y - L Rb
        assert 0 <= ystar <= Sb
        circle = F(2, 9) * (const + Sb ** 2 - ystar ** 2 + sig * ystar - L * Rb)
        lo, hi = sqrt_bounds(L * L - sig * sig)   # X=0: max of sig Y - L sqrt(1+Y^2)
        if m == 4:
            assert L * L - sig * sig == F(14, 5) ** 2 and sig / F(14, 5) <= Sb
            lo = hi = F(14, 5)
        else:
            assert F(2, 9) * (const - lo) < circle
        out[m] = max(circle, F(2, 9) * (const - hi))
        if m == 4:
            out["circle4"] = circle
    C = max(F(1, 9), F(1, 8))            # R^2 - 2R is convex, so its maximum is at R=1 or R=5/4
    a, b = ab(nu, F(1, 3))
    attained = one_mode(a, b, F(0), F(1), F(0), F(1), F(0), F(1), F(8, 25))[0]
    ok = C == F(1, 8) and out[4] == F(9, 25) == attained and out["circle4"] == F(1681, 5000)
    ok &= 4 * out[1] == F(841, 1250) and 3 * C + out[4] == F(147, 200)
    ok &= 3 * C + F(8, 25) == F(139, 200) and 4 * (C + 2 * F(2, 25) / nu) == F(41, 50)
    print("      C = %s, F_1(sqrt4 v) = %s, F_4 = %s, bright homodyne only = %s" % (C, out[4], 3 * C + out[4], out["circle4"]))
    return ok


# ================= 5. traceless H, 1 < nu <= 2 =================
def section_traceless():
    """Test point of the proof: b* = sum p b, same Y, chosen X."""
    for _ in range(60):
        m = rng.choice((2, 3, 4))
        nu = 1 + F(rng.randint(1, 20), 20)
        s = nu * nu - 1
        abz = [ab(nu, F(rng.randint(0, 12), 12)) for _ in range(m)]
        ws = [rng.randint(1, 9) for _ in range(m)]
        p = [F(x, sum(ws)) for x in ws]
        ang = []
        for _ in range(m):
            u = rnd()
            ang.append(((1 - u * u) / (1 + u * u), 2 * u / (1 + u * u)))
        u = rnd()
        c2, s2 = (1 - u * u) / (1 + u * u), 2 * u / (1 + u * u)
        r2 = F(rng.randint(1, 30), 10)
        Y = sum(p[i] * abz[i][1] * ang[i][1] for i in range(m))
        Xb = sum(p[i] * abz[i][1] * ang[i][0] for i in range(m))
        bs = sum(p[i] * abz[i][1] for i in range(m))
        Phi = sum(a * a + b * b for a, b in abz) + 2 * r2 * (sum(p[i] * abz[i][0] for i in range(m)) + c2 * Xb + s2 * Y) - 2 * Y * Y
        root_hi = sqrt_bounds(1 + s * s * bs * bs)[1]
        a_lo = (nu - root_hi) / s
        x_lo = sqrt_bounds(bs * bs - Y * Y)[0] if bs * bs > Y * Y else F(0)
        gl = a_lo ** 2 + bs ** 2 + 2 * r2 * (a_lo + abs(c2) * x_lo + s2 * Y) - 2 * Y * Y
        C = 1 / (2 * nu * nu)
        if any(a * a + b * b > C for a, b in abz) or Phi > gl + (m - 1) * C + F(1, 10 ** 20):
            return False
    return True


# ================= 6. threshold =================
def two_m_v2(nu, h1, h2):
    Sb, Rb = (nu * nu - 1) / (2 * nu), (nu * nu + 1) / (2 * nu)
    return h1 * h1 * Sb - (h1 * h1 + h2 * h2) / 2 + h1 * (h1 - h2) * Rb


def hom(nu, h1, h2, r2, c2, s2, cs, sn):
    """Ideal homodyne along e(psi/2) on the bright output."""
    a = b = 1 / (2 * nu)
    return one_mode(a, b, cs, sn, c2, s2, (h1 + h2) / 2, (h1 - h2) / 2, r2)[0]


def section_threshold():
    """At threshold strength no sampled one-mode seed beats the best homodyne.
    The homodyne maximum is bounded below by an exact rational angle grid, so a
    small explicit grid allowance is used: derivative in psi <= Lip."""
    grid = []
    for k in range(-240, 241):
        for u in (F(k, 240),):
            c, s_ = (1 - u * u) / (1 + u * u), 2 * u / (1 + u * u)
            grid += [(c, s_), (-c, -s_)]
    # adjacent grid angles differ by at most 2*(1/240) (psi = 2 arctan u)
    for _ in range(4):
        nu = 1 + F(rng.randint(2, 40), 10)
        h1, h2 = F(1), F(rng.randint(-10, 9), 10)
        t, ta = (h1 + h2) / 2, (h1 - h2) / 2
        r2 = two_m_v2(nu, h1, h2) / 2
        if r2 <= 0:
            r2 = F(1, 100)
        u = rnd()
        c2, s2 = (1 - u * u) / (1 + u * u), 2 * u / (1 + u * u)
        best = max(hom(nu, h1, h2, r2, c2, s2, *e) for e in grid)
        bm = 1 / (2 * nu)
        # second derivative bound gives max - best <= Lip2 * h^2 / 2, h = half spacing
        lip2 = 4 * t * ta * bm * bm + 4 * ta * ta * bm * bm + 2 * r2 * bm
        allow = lip2 * F(1, 240) ** 2 / 2
        for z in (F(0), F(1, 40), F(1, 10), F(3, 10), F(6, 10), F(1)):
            a, b = ab(nu, z)
            for e in grid[::8]:
                if one_mode(a, b, *e, c2, s2, t, ta, r2)[0] > best + allow:
                    return False
    return True


def section_threshold_algebra():
    """Exact chain of the radial estimate (proof.md, section 6)."""
    for _ in range(200):
        nu = 1 + F(rng.randint(1, 80), 10)
        h1, h2 = F(1), F(rng.randint(-10, 10), 10)
        mu, ka, ta = (h1 ** 2 + h2 ** 2) / 2, (h1 ** 2 - h2 ** 2) / 2, (h1 - h2) / 2
        Sb, Rb = (nu * nu - 1) / (2 * nu), (nu * nu + 1) / (2 * nu)
        thr = two_m_v2(nu, h1, h2)
        sig = (nu * nu - 1) * max(thr, F(1, 50)) / 2
        q = 1 + (nu - 1) * F(rng.randint(0, 19), 20)     # S = sinh(log q), S <= Sb
        S, R = (q - 1 / q) / 2, (q + 1 / q) / 2
        dR = Rb - R
        M = max(F(0), sig - (ka + 2 * ta * ta) * Sb)      # guaranteed lower bound of |M|
        drop = mu * (Sb ** 2 - S ** 2 - nu * dR) - sig * dR + (Sb - S) * M - S * ka * dR
        if not (Rb - Sb == 1 / nu and nu - Rb == Sb and drop >= 0):
            return False
    return True


# ================= 7. limits of a stronger, pointwise claim =================
def section_pointwise():
    res = []
    for nu, w, g, a, d in ((F(6), (F(1, 4), F(4)), F(2, 5), F(1), F(1)),
                           (F(6), (F(1, 4), F(4)), F(2, 5), F(1), F(9, 10))):
        T0 = nu + 1 / nu
        W, _, _ = graph_state(list(w), [[F(0), g], [g, F(0)]])
        assert posdef(add(scal(nu, eye(4)), W, -1))
        assert mul(mul(W, omega(2)), W) == omega(2)
        two = cov_from_W(W, Hm(2, a, F(0), d), nu)
        best = F(0)
        for x in w:
            # value is convex in c^2 on [0, x(T0-x)-1]: take the two ends
            def val(c2):
                Q, s = (1 + c2) / x, nu * nu - 1
                return (a * a * (nu - x) ** 2 + d * d * (nu - Q) ** 2 + 2 * a * d * c2) / (2 * s * s)
            best += max(val(F(0)), val(x * (T0 - x) - 1))
        res.append(two - best)
    print("      excess at fixed bright-quadrature spectrum: %s and %s" % tuple(res))
    return all(x > 0 for x in res)


def main():
    print("OP-0038 exact verification (single thread, standard library)")
    check("1  pure seeds: K=(nu+M)^-1, W=nu-(nu^2-1)K pure, W+W^-1 <= nu+1/nu", section_seeds())
    ok, ctl = section_master()
    check("2a master identity f = Phi - (explicit nonnegative loss), m=2,3,4", ok)
    check("2b control: the variance term in Phi cannot be dropped (%d of 6 points)" % ctl, ctl > 0)
    check("3  v_perp^T H v_perp = 0: coupled value = average of product values, m=2,3,4", section_graph())
    check("4  problem example certified: F_4 = 147/200", section_example())
    check("5  Tr H = 0, nu <= 2: comparison point beats Phi-(m-1)C (60 points)", section_traceless())
    check("6a threshold: exact radial estimate (200 points)", section_threshold_algebra())
    check("6b threshold: homodyne beats sampled seeds at threshold strength", section_threshold())
    ex = two_m_v2(F(2), F(1), F(-1)) / (2 * F(2, 25))
    m0 = -(-ex.numerator // ex.denominator)
    check("6c control: example has m0 = %d; at m=4 homodyne is NOT optimal (1681/5000 < 9/25)" % m0,
          m0 == 15 and F(1681, 5000) < F(9, 25))
    check("7  control: pointwise version of the claim is false for det H > 0", section_pointwise())
    print("ALL %d CHECKS PASSED" % COUNT)


if __name__ == "__main__":
    main()
