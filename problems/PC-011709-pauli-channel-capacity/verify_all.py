"""Exact pure-stdlib verifier for PC-11709 (generalized Pauli channel capacity).

Uses Python 3.10+ standard library only, zero external packages, zero floating
point, and deterministic output (no timing prints).

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -B -IS -W error verify_all.py
  python3 -B -IS -W error verify_all.py --fail-control
"""

from fractions import Fraction as F
from functools import cache
from itertools import permutations, product
from math import isqrt
import sys

if not __debug__:
    sys.exit("Verification requires assertions. Run without -O.")

if len(sys.argv) == 1:
    FAIL_CONTROL = False
elif len(sys.argv) == 2 and sys.argv[1] == "--fail-control":
    FAIL_CONTROL = True
else:
    sys.exit(f"Usage: {sys.argv[0]} [--fail-control]")


# ------------------------------------------- Rigorous rational interval engine
SCALE = 10**73


def down(x):
    return F((x * SCALE) // 1, SCALE)


def up(x):
    return -down(-x)


@cache
def lnp(x):
    """Rigorous interval for ln(x) on [1, 2] via 2*atanh((x-1)/(x+1)) + tail."""
    assert 1 <= x <= 2
    z = F(x - 1, x + 1)
    m = 80
    s = sum(2 * z ** (2 * j + 1) / (2 * j + 1) for j in range(m))
    tail = 2 * z ** (2 * m + 1) / ((2 * m + 1) * (1 - z * z))
    return down(s), up(s + tail)


L2, U2 = lnp(2)


def nlog(x):
    """Rigorous interval for -ln(x) on (0, 1]."""
    assert 0 < x <= 1
    k = 0
    while x < 1:
        x *= 2
        k += 1
    lo, hi = lnp(x)
    return k * L2 - hi, k * U2 - lo


def iv_entropy(intervals):
    """Rigorous interval for -sum_i x_i ln(x_i) in nats, given intervals for x_i > 0."""
    lo = sum(a * nlog(b)[0] for a, b in intervals)
    hi = sum(b * nlog(a)[1] for a, b in intervals)
    return lo, hi


def iv_log_ratio(num, den):
    """Rigorous interval for ln(num / den) with num >= den > 0."""
    assert num >= den > 0
    lo, hi = nlog(F(den, num))
    return lo, hi


def iv_sqrt(lo, hi):
    assert 0 <= lo <= hi
    return F(isqrt((lo * SCALE * SCALE) // 1), SCALE), F(1 + isqrt((hi * SCALE * SCALE) // 1), SCALE)


def fmt_dec(x, digits=20):
    a = (x * 10**digits) // 1
    return ("-" if a < 0 else "") + str(abs(a) // 10**digits) + "." + str(abs(a) % 10**digits).zfill(digits)


def fmt_iv(iv, digits=20):
    a, b = iv
    return f"[{fmt_dec(a, digits)}, {fmt_dec(b + F(1, 10**digits), digits)}]"


# ------------------------------------------- Exact cyclotomic field Q(omega_d)
# For odd prime d, represent x in Q[w]/(1 + w + ... + w^{d-1}) as tuple of length d-1.
def make_cyclo(d):
    assert d in (3, 5)
    deg = d - 1
    ZERO = (F(0),) * deg
    ONE = (F(1),) + (F(0),) * (deg - 1)

    def add(a, b):
        return tuple(x + y for x, y in zip(a, b))

    def sub(a, b):
        return tuple(x - y for x, y in zip(a, b))

    def neg(a):
        return tuple(-x for x in a)

    def scale(a, s):
        return tuple(x * s for x in a)

    def mul(a, b):
        raw = [F(0)] * (2 * deg - 1)
        for i, ai in enumerate(a):
            if ai:
                for j, bj in enumerate(b):
                    if bj:
                        raw[i + j] += ai * bj
        # Reduce powers >= d-1 using w^d = 1 and w^{d-1} = -(1 + w + ... + w^{d-2})
        red = [F(0)] * d
        for i, c in enumerate(raw):
            red[i % d] += c
        top = red[-1]
        return tuple(red[i] - top for i in range(deg))

    def pow_w(k):
        k %= d
        if k < deg:
            v = [F(0)] * deg
            v[k] = F(1)
            return tuple(v)
        return (F(-1),) * deg

    def conj(a):
        out = [F(0)] * deg
        for i, c in enumerate(a):
            if c:
                pw = pow_w(-i)
                for j in range(deg):
                    out[j] += c * pw[j]
        return tuple(out)

    def real_part(a):
        s = add(a, conj(a))
        assert all(x == 0 for x in s[1:])
        return s[0] / 2

    def norm_sq(a):
        p = mul(a, conj(a))
        assert all(x == 0 for x in p[1:])
        return p[0]

    def is_zero(a):
        return all(x == 0 for x in a)

    return {
        "d": d,
        "deg": deg,
        "ZERO": ZERO,
        "ONE": ONE,
        "add": add,
        "sub": sub,
        "neg": neg,
        "scale": scale,
        "mul": mul,
        "pow_w": pow_w,
        "conj": conj,
        "real": real_part,
        "norm_sq": norm_sq,
        "is_zero": is_zero,
    }


C3 = make_cyclo(3)
C5 = make_cyclo(5)


# ------------------------------------ Exact Q(i*sqrt(3)) for qutrit witnesses
# (a, b) represents a + i*sqrt(3)*b
def q3_mul(x, y):
    return (x[0] * y[0] - 3 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def q3_conj(x):
    return (x[0], -x[1])


def q3_norm(x):
    return x[0] * x[0] + 3 * x[1] * x[1]


# ----------------------------------------- Generalized Pauli channel utilities
def require_cp(lam):
    """Validate strict CP interior and return Weyl probabilities."""
    d = len(lam) - 1
    s = sum(lam)
    if not (-F(1, d - 1) < s < 1 + d * min(lam)):
        raise ValueError(f"Spectrum violates strict CP interior: lam={lam}, sum={s}")
    p = [(1 + (d - 1) * s) / (d * d)] + [(1 + d * l - s) / (d * d) for l in lam]
    assert min(p) > 0 and p[0] + (d - 1) * sum(p[1:]) == 1
    return p


def weyl_matrix(cf, x, z):
    """W_{x,z} = X^x Z^z with X|k>=|k+1>, Z|k>=w^k|k>."""
    d = cf["d"]
    M = [[cf["ZERO"] for _ in range(d)] for _ in range(d)]
    for k in range(d):
        M[(k + x) % d][k] = cf["pow_w"](z * k)
    return M


def mat_mul_c(cf, A, B):
    n = len(A)
    out = [[cf["ZERO"] for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for k in range(n):
            aik = A[i][k]
            if not cf["is_zero"](aik):
                for j in range(n):
                    bkj = B[k][j]
                    if not cf["is_zero"](bkj):
                        out[i][j] = cf["add"](out[i][j], cf["mul"](aik, bkj))
    return out


def mat_dag_c(cf, A):
    n = len(A)
    return [[cf["conj"](A[j][i]) for j in range(n)] for i in range(n)]


def mat_trace_c(cf, A):
    acc = cf["ZERO"]
    for i in range(len(A)):
        acc = cf["add"](acc, A[i][i])
    return acc


def channel_from_dephasing(cf, lam, rho):
    """Exact channel directly from axis-dephasing projectors D_a(rho)."""
    d = cf["d"]
    tr = mat_trace_c(cf, rho)
    # Depolarizing base: tr(rho) * I/d * (1 - sum(lam))
    depol = cf["scale"](tr, (1 - sum(lam)) / d)
    out = [[depol if i == j else cf["ZERO"] for j in range(d)] for i in range(d)]

    # Axis 0: Z-dephasing
    for k in range(d):
        out[k][k] = cf["add"](out[k][k], cf["scale"](rho[k][k], lam[0]))

    # Axes 1+s: eigenbasis of X Z^s, D_s(rho) = (1/d) sum_{r=0}^{d-1} (X Z^s)^r rho (X Z^s)^{-r}
    for s in range(d):
        coeff = lam[1 + s] / d
        if coeff == 0:
            continue
        W = weyl_matrix(cf, 1, s)
        Wr = [[cf["ONE"] if i == j else cf["ZERO"] for j in range(d)] for i in range(d)]
        for _ in range(d):
            term = mat_mul_c(cf, mat_mul_c(cf, Wr, rho), mat_dag_c(cf, Wr))
            for i in range(d):
                for j in range(d):
                    out[i][j] = cf["add"](out[i][j], cf["scale"](term[i][j], coeff))
            Wr = mat_mul_c(cf, Wr, W)
    return out


def mu_hat(cf, mu, u):
    d = cf["d"]
    acc = cf["ZERO"]
    for s, ms in enumerate(mu):
        acc = cf["add"](acc, cf["scale"](cf["pow_w"](s * u), ms / d))
    return acc


# ------------------------------------ Part 1: exact Weyl & off-diagonal checks
def verify_weyl_and_offdiag(cf, lam):
    d = cf["d"]
    require_cp(lam)
    # Identity fixed
    I_mat = [[cf["ONE"] if i == j else cf["ZERO"] for j in range(d)] for i in range(d)]
    assert channel_from_dephasing(cf, lam, I_mat) == I_mat
    # All d^2 - 1 nonidentity Weyl operators
    for x, z in product(range(d), repeat=2):
        if x == 0 and z == 0:
            continue
        W = weyl_matrix(cf, x, z)
        LW = channel_from_dephasing(cf, lam, W)
        line = 0 if x == 0 else 1 + (z * pow(x, -1, d)) % d
        target = [[cf["scale"](W[i][j], lam[line]) for j in range(d)] for i in range(d)]
        assert LW == target
    # Off-diagonal formula: Lambda(|k+x><k|) = sum_t mu_hat(x*t) |k+t+x><k+t| for x != 0
    mu = lam[1:]
    mh = [mu_hat(cf, mu, u) for u in range(d)]
    for x in range(1, d):
        for k in range(d):
            E = [[cf["ONE"] if (i == (k + x) % d and j == k) else cf["ZERO"] for j in range(d)] for i in range(d)]
            LE = channel_from_dephasing(cf, lam, E)
            exp = [[cf["ZERO"] for _ in range(d)] for _ in range(d)]
            for t in range(d):
                exp[(k + t + x) % d][(k + t) % d] = mh[(x * t) % d]
            assert LE == exp


def part1_weyl_action():
    print("== Part 1: Exact Weyl action & off-diagonal identity ==")
    l3 = (F(19, 50), F(7, 20), F(-6, 25), F(-1, 4))
    verify_weyl_and_offdiag(C3, l3)
    print("  d=3 over Q(w_3): I fixed, 8/8 nonidentity Weyl operators, 6/6 off-diagonal units PASS")
    l5 = (F(9, 25), F(33, 100), F(-1, 5), F(-1, 5), F(-1, 5), F(-1, 5))
    verify_weyl_and_offdiag(C5, l5)
    print("  d=5 over Q(w_5): I fixed, 24/24 nonidentity Weyl operators, 20/20 off-diagonal units PASS")
    print("PASS  Part 1 exact Weyl and off-diagonal identities")


# -------------------- Part 2: algebraic verification of Theorems 1 & 2
def hessian_d3_symbolic(lam):
    """Return exact 4x4 real symmetric matrices (M_kappa, M_nu) for Q = kappa*M_kappa + nu*M_nu.

    Built directly from channel_from_dephasing on tangent vectors Re/Im |1>, |2>.
    """
    l0 = lam[0]
    basis = [
        (1, C3["ONE"]),
        (1, C3["sub"](C3["pow_w"](1), C3["pow_w"](2))),  # i*sqrt(3)
        (2, C3["ONE"]),
        (2, C3["sub"](C3["pow_w"](1), C3["pow_w"](2))),  # i*sqrt(3)
    ]
    # Normalize squared norms in exact arithmetic (|1|^2 = 1, |i*sqrt(3)|^2 = 3)
    # Build X = Lambda(A) and Y = Lambda(B) directly from the projector definition.
    mu = lam[1:]
    mh = [mu_hat(C3, mu, u) for u in range(3)]
    X_direct = []
    X_formula = []
    norms = []
    for idx, amp in basis:
        phi = [C3["ZERO"], C3["ZERO"], C3["ZERO"]]
        phi[idx] = amp
        norms.append(C3["norm_sq"](amp))
        A = [[C3["ZERO"] for _ in range(3)] for _ in range(3)]
        A[idx][0] = amp
        A[0][idx] = C3["conj"](amp)
        X = channel_from_dephasing(C3, lam, A)
        # Verify zero Z-diagonal (axis stationarity)
        assert all(C3["is_zero"](X[i][i]) for i in range(3))
        X_direct.append(X)
        # Theorem 1 formula for X_ij
        Xf = [[C3["ZERO"] for _ in range(3)] for _ in range(3)]
        for i in range(3):
            for j in range(3):
                if i == j:
                    continue
                t1 = C3["mul"](phi[(i - j) % 3], mh[((i - j) * j) % 3])
                t2 = C3["mul"](C3["conj"](phi[(j - i) % 3]), mh[((i - j) * i) % 3])
                Xf[i][j] = C3["add"](t1, t2)
        assert X == Xf
        X_formula.append(Xf)

    # Gram matrices in the orthogonal basis {e_1, i*sqrt(3)*e_1, e_2, i*sqrt(3)*e_2}
    # with squared norms W^{-1} = diag(1, 3, 1, 3).
    Mk = [[F(0)] * 4 for _ in range(4)]
    Mn = [[F(0)] * 4 for _ in range(4)]
    for p in range(4):
        for q in range(4):
            s0 = F(0)
            s1 = F(0)
            for i in range(3):
                for j in range(3):
                    if i == j:
                        continue
                    term = C3["real"](C3["mul"](C3["conj"](X_direct[p][i][j]), X_direct[q][i][j]))
                    if i == 0 or j == 0:
                        s0 += term
                    else:
                        s1 += term
            # Diagonal Y term: -tr[(ln rho0) Y] = lambda*L*N = kappa*lambda^2*N
            y_term = l0 * l0 * norms[p] if p == q else F(0)
            Mk[p][q] = y_term - s0 / 2
            Mn[p][q] = -s1 / 2
    # Check exact Y diagonal from channel_from_dephasing
    for p, (idx, amp) in enumerate(basis):
        B = [[C3["ZERO"] for _ in range(3)] for _ in range(3)]
        B[idx][idx] = (norms[p], F(0))
        B[0][0] = (-norms[p], F(0))
        Y = channel_from_dephasing(C3, lam, B)
        assert Y[0][0] == (-l0 * norms[p], F(0))
        assert Y[idx][idx] == (l0 * norms[p], F(0))
        other = 3 - idx
        assert C3["is_zero"](Y[other][other])

    # Convert to orthonormal basis using metric W = diag(1, 1/3, 1, 1/3):
    # M_orth = W^{1/2} M W^{1/2}; check (M_orth - C I)^2 = R I <=> M W M - 2CM + (C^2-R)W^{-1} = 0!
    Winv = [F(1), F(3), F(1), F(3)]
    W = [F(1), F(1, 3), F(1), F(1, 3)]
    l, a, b, c = lam
    m = (a + b + c) / 3
    V = ((a - b) ** 2 + (b - c) ** 2 + (c - a) ** 2) / 18
    T = (2 * a - b - c) * (2 * b - a - c) * (2 * c - a - b) / 54
    ck = l * l - m * m - V
    cn = -V
    rk = 4 * m * m * V
    rkn = 4 * m * T
    rn = V * V

    def mat_w_mul(A, B):
        return [[sum(A[i][k] * W[k] * B[k][j] for k in range(4)) for j in range(4)] for i in range(4)]

    # Coefficients of kappa^2, kappa*nu, nu^2 in (M - CI) W (M - CI) - R W^{-1} == 0
    Ak = [[Mk[i][j] - (ck * Winv[i] if i == j else 0) for j in range(4)] for i in range(4)]
    An = [[Mn[i][j] - (cn * Winv[i] if i == j else 0) for j in range(4)] for i in range(4)]
    Akk = mat_w_mul(Ak, Ak)
    Ann = mat_w_mul(An, An)
    AkAn = mat_w_mul(Ak, An)
    AnAk = mat_w_mul(An, Ak)
    for i in range(4):
        for j in range(4):
            d_ij = Winv[i] if i == j else F(0)
            assert Akk[i][j] == rk * d_ij
            assert Ann[i][j] == rn * d_ij
            assert AkAn[i][j] + AnAk[i][j] == rkn * d_ij
    return Mk, Mn, (m, V, T)


def q3_params(lam):
    l, a, b, c = lam
    m = (a + b + c) / 3
    V = ((a - b) ** 2 + (b - c) ** 2 + (c - a) ** 2) / 18
    T = (2 * a - b - c) * (2 * b - a - c) * (2 * c - a - b) / 54
    return m, V, T


def sigma3_bounds(lam, drop_T=False):
    l, a, b, c = lam
    m, V, T = q3_params(lam)
    if drop_T:
        T = F(0)
    nu = F(3, 1) / (1 - l)
    assert l > 0
    kl, ku = [x / l for x in iv_log_ratio(1 + 2 * l, 1 - l)]
    r_lo = 4 * kl * kl * m * m * V + nu * nu * V * V + min(4 * k * nu * m * T for k in (kl, ku))
    r_hi = 4 * ku * ku * m * m * V + nu * nu * V * V + max(4 * k * nu * m * T for k in (kl, ku))
    assert 0 <= r_lo <= r_hi
    s_lo, s_hi = iv_sqrt(r_lo, r_hi)
    hs = [k * (l * l - m * m - V) - nu * V for k in (kl, ku)]
    return min(hs) - s_hi, max(hs) - s_lo


def part2_theorems_1_and_2():
    print("== Part 2: Exact algebraic Theorems 1 & 2 and Commons benchmarks ==")
    # Generic CP tuple (Counterexample 1)
    l_gen = (F(19, 50), F(7, 20), F(-6, 25), F(-1, 4))
    _, _, params = hessian_d3_symbolic(l_gen)
    for perm in permutations(l_gen[1:]):
        assert q3_params((l_gen[0],) + perm) == params
    print("  d=3 generic CP: Theorem 1 matrix & Theorem 2 (M-CI)^2=RI exact over Q[kappa, nu]; S_3 invariant")

    # Admissible CP tuple with lambda_Z = 0 (kappa(0) = 3, nu = 3)
    l_zero = (F(0), F(3, 10), F(0), F(-3, 10))
    require_cp(l_zero)
    Mk, Mn, _ = hessian_d3_symbolic(l_zero)
    W = [F(1), F(1, 3), F(1), F(1, 3)]
    Winv = [F(1), F(3), F(1), F(3)]
    M_tot = [[3 * Mk[i][j] + 3 * Mn[i][j] for j in range(4)] for i in range(4)]
    A1 = [[M_tot[i][j] + (F(27, 100) * Winv[i] if i == j else F(0)) for j in range(4)] for i in range(4)]
    A2 = [[M_tot[i][j] + (F(9, 100) * Winv[i] if i == j else F(0)) for j in range(4)] for i in range(4)]
    for i in range(4):
        for j in range(4):
            assert sum(A1[i][k] * W[k] * A2[k][j] for k in range(4)) == 0
    print("  d=3 lambda_Z=0 CP tuple (0, 3/10, 0, -3/10): kappa(0)=3, nu=3 exact eigenvalues -27/100, -9/100")

    # Commons d=3 benchmark: (9/25, -9/50, 33/100, -6/25)
    l_c3 = (F(9, 25), F(-9, 50), F(33, 100), F(-6, 25))
    require_cp(l_c3)
    axes_c3 = [iv_entropy([(x, x) for x in [(1 + 2 * lv) / 3, (1 - lv) / 3, (1 - lv) / 3]]) for lv in l_c3]
    assert axes_c3[0][1] < min(ax[0] for ax in axes_c3[1:])
    sig_c3 = sigma3_bounds(l_c3)
    assert F("-0.01464924259") < sig_c3[0] <= sig_c3[1] < F("-0.01464924257")
    print(f"  Commons d=3 benchmark: unique best axis 9/25, sigma_3 = {fmt_iv(sig_c3, 14)}")

    # Commons d=5 benchmark: (9/25, 33/100, -1/5, -1/5, -1/5, -1/5), phi = |1> + |4>
    l_c5 = (F(9, 25), F(33, 100), F(-1, 5), F(-1, 5), F(-1, 5), F(-1, 5))
    require_cp(l_c5)
    axes_c5 = [iv_entropy([(x, x) for x in [(1 + 4 * lv) / 5] + [(1 - lv) / 5] * 4]) for lv in l_c5]
    assert axes_c5[0][1] < min(ax[0] for ax in axes_c5[1:])
    # Compute exact Q(phi)/N for phi = (0, 1, 0, 0, 1): mu_hat(0) = -47/500, mu_hat(u!=0) = 53/500
    m0 = sum(l_c5[1:]) / 5
    m1 = (l_c5[1] - l_c5[2]) / 5
    assert m0 == F(-47, 500) and m1 == F(53, 500)
    phi = (F(0), F(1), F(0), F(0), F(1))
    norm_phi = sum(x * x for x in phi)
    s0 = F(0)
    s1 = F(0)
    for i in range(5):
        for j in range(5):
            if i == j:
                continue
            a = phi[(i - j) % 5] * (m0 if ((i - j) * j) % 5 == 0 else m1)
            b = phi[(j - i) % 5] * (m0 if ((i - j) * i) % 5 == 0 else m1)
            xij2 = (a + b) ** 2
            if i == 0 or j == 0:
                s0 += xij2
            else:
                s1 += xij2
    # Cross-check X_ij directly against channel_from_dephasing over Q(w_5)
    A5 = [[C5["ZERO"] for _ in range(5)] for _ in range(5)]
    for k in (1, 4):
        A5[k][0] = C5["ONE"]
        A5[0][k] = C5["ONE"]
    X5 = channel_from_dephasing(C5, l_c5, A5)
    assert all(C5["is_zero"](X5[i][i]) for i in range(5))
    s0_dir = F(0)
    s1_dir = F(0)
    for i in range(5):
        for j in range(5):
            if i == j:
                continue
            val = C5["norm_sq"](X5[i][j])
            if i == 0 or j == 0:
                s0_dir += val
            else:
                s1_dir += val
    assert s0 == s0_dir and s1 == s1_dir
    lam5 = l_c5[0]
    kl5, ku5 = [x / lam5 for x in iv_log_ratio(1 + 4 * lam5, 1 - lam5)]
    nu5 = F(5, 1) / (1 - lam5)
    c_k = (lam5 * lam5 * norm_phi - s0 / 2) / norm_phi
    c_n = -s1 / (2 * norm_phi)
    q5_vals = [k * c_k + nu5 * c_n for k in (kl5, ku5)]
    q5_iv = (min(q5_vals), max(q5_vals))
    assert F("-0.04544016297") < q5_iv[0] <= q5_iv[1] < F("-0.04544016295")
    print(f"  Commons d=5 benchmark: unique best axis 9/25, Q(|1>+|4>)/2 = {fmt_iv(q5_iv, 14)}")
    print("PASS  Part 2 algebraic Theorems 1 & 2 and benchmarks")


# ------------------------------- Witness certification (exact Q(i*sqrt(3)))
def charpoly_q3(lam, vec):
    p = require_cp(lam)
    w = [(F(1), F(0)), (F(-1, 2), F(1, 2)), (F(-1, 2), F(-1, 2))]
    n = sum(q3_norm(a) for a in vec)
    M = [[(F(0), F(0)) for _ in range(3)] for _ in range(3)]
    for x, z in product(range(3), repeat=2):
        prob = p[(2 + (x * z) % 3) if x else int(bool(z))]
        v = [q3_mul(vec[(i - x) % 3], w[(z * (i - x)) % 3]) for i in range(3)]
        for i, j in product(range(3), repeat=2):
            prod_ij = q3_mul(v[i], q3_conj(v[j]))
            M[i][j] = (M[i][j][0] + prob * prod_ij[0] / n, M[i][j][1] + prob * prod_ij[1] / n)
    assert all(M[i][j] == q3_conj(M[j][i]) for i, j in product(range(3), repeat=2))
    a, b, c = (M[i][i][0] for i in range(3))
    u, v_e, t = M[0][1], M[1][2], M[2][0]
    assert a + b + c == 1
    q = a * b + b * c + c * a - q3_norm(u) - q3_norm(v_e) - q3_norm(t)
    r = a * b * c + 2 * q3_mul(q3_mul(u, v_e), t)[0] - a * q3_norm(v_e) - b * q3_norm(t) - c * q3_norm(u)
    return (F(1), F(-1), q, -r)


def isolate_cubic_roots(poly):
    def P(x):
        return ((x - 1) * x + poly[2]) * x + poly[3]

    pairs = []
    for i in range(10000):
        a, b = F(i, 10000), F(i + 1, 10000)
        if P(a) == 0:
            pairs.append((a, a))
        elif P(a) * P(b) < 0:
            for _ in range(225):
                c = (a + b) / 2
                if P(c) == 0:
                    a = b = c
                    break
                if P(a) * P(c) < 0:
                    b = c
                else:
                    a = c
            assert P(a) * P(b) <= 0
            pairs.append((a, b))
    assert len(pairs) == 3 and all(0 < a <= b < 1 and b - a < F(1, 10**69) for a, b in pairs)
    assert all(pairs[i][1] < pairs[i + 1][0] for i in (0, 1))
    return pairs


def certify_witness(label, lam, vec, expected_poly):
    p = require_cp(lam)
    poly = charpoly_q3(lam, vec)
    assert poly == expected_poly, f"{label}: poly mismatch {poly} != {expected_poly}"
    eigs = isolate_cubic_roots(poly)
    S = iv_entropy(eigs)
    axes = [iv_entropy([(x, x) for x in [(1 + 2 * lv) / 3, (1 - lv) / 3, (1 - lv) / 3]]) for lv in lam]
    H = axes[0]
    assert H[1] < min(ax[0] for ax in axes[1:])
    gap = (H[0] - S[1], H[1] - S[0])
    bits = (min(x / y for x in gap for y in (L2, U2)), max(x / y for x in gap for y in (L2, U2)))
    sig = sigma3_bounds(lam)
    print(f"  {label}: Weyl weights = {[str(x) for x in p]}")
    print(f"    charpoly = {tuple(str(x) for x in poly)}")
    print(f"    S (nats) = {fmt_iv(S, 22)}")
    print(f"    H_min (nats) = {fmt_iv(H, 22)}")
    print(f"    gap (bits) = {fmt_iv(bits, 14)}")
    print(f"    sigma_3 = {fmt_iv(sig, 14)}")
    return eigs, S, H, gap, bits, sig


def part3_counterexample1_and_ball():
    print("== Part 3: Counterexample 1 (sigma_3 < 0) and explicit open ball ==")
    lam = (F(19, 50), F(7, 20), F(-6, 25), F(-1, 4))
    vec = ((F(500), F(0)), (F(-4), F(-51)), (F(0), F(51)))
    exp_poly = (
        F(1),
        F(-1),
        F(304363376450873, 1058325703260000),
        -F(5638524438816100779, 234262158292773100000),
    )
    eigs, S, H, gap, bits, sig = certify_witness("Counterexample 1", lam, vec, exp_poly)
    assert F("0.96291736550959877") < S[0] <= S[1] < F("0.96291736550959878")
    assert F("0.96454965174851417") < H[0] <= H[1] < F("0.96454965174851418")
    assert bits[0] > F("0.00235489") and sig[1] < F("-0.04752114")

    # Explicit open ball: ||delta_lambda||_inf < 10^{-7}
    delta = F(1, 10**7)
    s = sum(lam)
    cp_slack = min(s + F(1, 2), 1 + 3 * min(lam) - s)
    assert cp_slack == F(1, 100) and cp_slack > 7 * delta
    # Check the witness output and ALL four axis outputs exceed 3/20 (even after trace-norm shift 16*delta/3)
    axis_eigs = [ev for lv in lam for ev in ((1 + 2 * lv) / 3, (1 - lv) / 3)]
    min_ax_ev = min(axis_eigs)
    assert min_ax_ev == F(1, 6)
    assert eigs[0][0] > F(3, 20) and min_ax_ev > F(3, 20)
    # Since nlog(3/20) = -ln(3/20), upper bound < 2 implies ln(3/20) > -2 => |1 + ln x| < 1 on [3/20, 1]
    assert nlog(F(3, 20))[1] < 2
    assert eigs[0][0] - F(16, 3) * delta > F(3, 20)
    assert min_ax_ev - F(16, 3) * delta > F(3, 20)
    # Max entropy gap loss across witness and any best axis: 2 * (16*delta/3) * 1 = 32*delta/3 nats
    nat_loss = F(32, 3) * delta
    ball_bits_lo = (gap[0] - nat_loss) / U2
    assert ball_bits_lo > F(235, 100000)
    print(f"  Open ball ||dlam||_inf < 1e-7: CP slack={cp_slack} > 7e-7, min eig across witness & all 4 axes > 3/20 (axes min 1/6), |1+ln x| < 1, min gap > {fmt_dec(ball_bits_lo, 8)} bits")
    print("PASS  Part 3 Counterexample 1 and open ball")


def part4_counterexample2_positive_curvature():
    print("== Part 4: Counterexample 2 (sigma_3 > 0, beaten by finite superposition) ==")
    lam = (F(33, 100), F(81, 250), F(-7, 100), F(-19, 100))
    vec = ((F(30), F(0)), (F(-3), F(5)), (F(-6), F(-4)))
    exp_poly = (
        F(1),
        F(-1),
        F(1778545199, 5940750000),
        -F(31882477480699, 1189635187500000),
    )
    _, S, H, _, bits, sig = certify_witness("Counterexample 2", lam, vec, exp_poly)
    assert sig[0] > F("0.00130827") and sig[1] < F("0.00130828")
    assert F("0.996560990643155128") < S[0] <= S[1] < F("0.996560990643155129")
    assert H[0] > F("0.997053195104282297")
    assert bits[0] > F("0.0007101")
    print("PASS  Part 4 Counterexample 2 (positive curvature does NOT imply global optimality)")


# ------------------------- Part 5: exact 2-copy Lemma 3 block-diagonality
def part5_two_copy_blocks():
    print("== Part 5: Exact 2-copy (n=2, d=3) Lemma 3 block-diagonality ==")
    lam = (F(19, 50), F(7, 20), F(-6, 25), F(-1, 4))
    p = require_cp(lam)
    probs = {(x, z): p[(2 + (x * z) % 3) if x else int(bool(z))] for x, z in product(range(3), repeat=2)}

    # Entry of single-copy Lambda(|a><b|) at (i,j) in C3
    def chan1(i, j, a, b):
        if (i - j - a + b) % 3 != 0:
            return C3["ZERO"]
        x = (i - a) % 3
        acc = C3["ZERO"]
        for z in range(3):
            acc = C3["add"](acc, C3["scale"](C3["pow_w"](z * (a - b)), probs[(x, z)]))
        return acc

    def chan2(i, j, a, b):
        return C3["mul"](chan1(i[0], j[0], a[0], b[0]), chan1(i[1], j[1], a[1], b[1]))

    states = list(product(range(3), repeat=2))
    origin = (0, 0)
    # Tangent basis: 16 real vectors indexed by (ket a != |00>, phase in {1, w-w^2})
    imag = C3["sub"](C3["pow_w"](1), C3["pow_w"](2))
    basis = [(a, ph) for a in states[1:] for ph in (C3["ONE"], imag)]
    supports = [tuple(pos for pos, val in enumerate(a) if val != 0) for a, _ in basis]
    assert len(basis) == 16
    assert sum(1 for s in supports if s == (0,)) == 4
    assert sum(1 for s in supports if s == (1,)) == 4
    assert sum(1 for s in supports if s == (0, 1)) == 8

    # Exact linear outputs X_u = Lambda(|a><00| ph + |00><a| conj(ph))
    X_out = []
    for a, ph in basis:
        cph = C3["conj"](ph)
        d = {}
        for i in states:
            for j in states:
                val = C3["add"](C3["mul"](ph, chan2(i, j, a, origin)), C3["mul"](cph, chan2(i, j, origin, a)))
                if not C3["is_zero"](val):
                    d[(i, j)] = val
        # Zero diagonal (stationarity)
        assert all(i != j for i, j in d)
        X_out.append(d)

    # Diagonal weights of R^{tensor 2}: site value is 0 (r0) or 1 (r1), so (count of r1) in {0, 1, 2}.
    def wt(s):
        return (s[0] != 0) + (s[1] != 0)

    # Check exact zero for ALL cross-support pairs (u, v) in:
    # (a) Y-term diagonal (coefficient of ln r0 vs ln r1 for each pair of eigenvalue weights)
    # (b) X-term Gram entries grouped by EVERY unordered pair (wt(i), wt(j))
    for u in range(16):
        au, phu = basis[u]
        for v in range(16):
            if supports[u] == supports[v]:
                continue
            av, phv = basis[v]
            # (a) Y-term: diagonal of Lambda(phu*conj(phv)*|au><av|)
            c_ph = C3["mul"](phu, C3["conj"](phv))
            for i in states:
                y_ii = C3["real"](C3["mul"](c_ph, chan2(i, i, au, av)))
                assert y_ii == 0, f"nonzero Y cross term {u},{v},{i}"
            # (b) X-term grouped by (wt(i), wt(j))
            by_pair = {}
            for key, xu in X_out[u].items():
                if key in X_out[v]:
                    pair = tuple(sorted((wt(key[0]), wt(key[1]))))
                    val = C3["real"](C3["mul"](C3["conj"](xu), X_out[v][key]))
                    by_pair[pair] = by_pair.get(pair, F(0)) + val
            assert all(val == 0 for val in by_pair.values()), f"nonzero X cross term {u},{v}: {by_pair}"

    # Verify exact equality of both |S| = 1 blocks with single-copy (Mk, Mn)
    # Note: for r = diag(r0, r1, r1), g(r0^2, r0*r1) = g(r0, r1)/r0, g(r0*r1, r1^2) = g(r0, r1)/r1,
    # g(r0*r1, r0*r1) = 1/(r0*r1), g(r1^2, r1^2) = 1/r1^2; summing over spectator probability (r0 + 2*r1 = 1)
    # yields exactly single-copy weights g(r0, r1) = kappa/lambda and 1/r1 = nu/3!
    r0 = (1 + 2 * lam[0]) / 3
    r1 = (1 - lam[0]) / 3
    Mk1, Mn1, _ = hessian_d3_symbolic(lam)
    # Map single-copy order (1,0),(1,1),(2,0),(2,1) -> 2-copy indices for S={0} and S={1}
    for name, sup in (("S={0}", (0,)), ("S={1}", (1,))):
        idxs = [u for u in range(16) if supports[u] == sup]
        # Verify order matches ((1,0)/1, (1,0)/im, (2,0)/1, (2,0)/im) or ((0,1)/1, ...)
        for p in range(4):
            up_i = idxs[p]
            au, phu = basis[up_i]
            n_p = C3["norm_sq"](phu)
            for q in range(4):
                vq_i = idxs[q]
                # Decompose X-gram into coefficient of g(r0, r1) (pair weights (0,1)/(1,2)) and 1/r1 (pair (1,1)/(2,2))
                k_coeff = F(0)
                n_coeff = F(0)
                for key, xu in X_out[up_i].items():
                    if key in X_out[vq_i]:
                        val = C3["real"](C3["mul"](C3["conj"](xu), X_out[vq_i][key]))
                        pair = tuple(sorted((wt(key[0]), wt(key[1]))))
                        if pair == (0, 1):
                            k_coeff += val / r0
                        elif pair == (1, 2):
                            k_coeff += val / r1
                        elif pair == (1, 1):
                            n_coeff += val / r0
                        elif pair == (2, 2):
                            n_coeff += val / r1
                        else:
                            assert val == 0, f"unexpected pair {pair}"
                # Compute singleton 2-copy Y-diagonal directly from chan2:
                # since ln(r_i) = (2 - wt(i)) * L + 2*ln(r1) and tr(Y) = 0,
                # -tr(Y ln R^{tensor 2}) = -L * sum_i (2 - wt(i)) * y_ii = kappa * (-lambda * sum_i (2 - wt(i)) * y_ii).
                av, phv = basis[vq_i]
                c_ph = C3["mul"](phu, C3["conj"](phv))
                y_sum = F(0)
                y_tr = F(0)
                for st in states:
                    r_st = (r0 ** (2 - wt(st))) * (r1 ** wt(st))
                    y_ii = C3["real"](C3["mul"](c_ph, chan2(st, st, au, av))) - (n_p * r_st if p == q else F(0))
                    y_tr += y_ii
                    y_sum += (2 - wt(st)) * y_ii
                assert y_tr == 0
                y_coeff = -lam[0] * y_sum
                # Here g(r0, r1) = L / (r0 - r1) = kappa and 1/r1 = 3/(1-lambda) = nu.
                assert y_coeff - k_coeff / 2 == Mk1[p][q], f"{name} Mk mismatch at {p},{q}"
                assert -n_coeff / 2 == Mn1[p][q], f"{name} Mn mismatch at {p},{q}"
    print("  16x16 tangent space split 4 + 4 + 8: ALL cross-support Y & X entries exactly 0")
    print("  Both singleton blocks S={0}, S={1} equal single-copy (M_kappa, M_nu) identically")
    print("PASS  Part 5 exact 2-copy Lemma 3 block-diagonality")


# ---------------------------------------------- Part 6: negative controls
def part6_controls():
    print("== Part 6: Admissible CP & rejection controls ==")
    # 1. Depolarizing CP channel: Q == 0 identically
    l_dep = (F(1, 5), F(1, 5), F(1, 5), F(1, 5))
    require_cp(l_dep)
    Mk, Mn, _ = hessian_d3_symbolic(l_dep)
    # Note: for depolarizing, l^2 = m^2, V = 0 => M_kappa == 0, M_nu == 0!
    assert all(x == 0 for row in Mk for x in row)
    assert all(x == 0 for row in Mn for x in row)
    print("  CONTROL  depolarizing CP (1/5, 1/5, 1/5, 1/5): M_kappa = M_nu = 0 identically")

    # 2. Siudzinska same-sign CP channel: sigma_3 > 0, witness loses to best axis
    l_siud = (F(19, 50), F(1, 5), F(1, 5), F(1, 5))
    exp_siud = (F(1), F(-1), F(749362889, 2626562500), -F(11115477707, 443232421875))
    _, _, _, _, siud_bits, siud_sig = certify_witness("Siudzinska control", l_siud, ((F(32), F(0)), (F(1), F(0)), (F(0), F(0))), exp_siud)
    assert siud_sig[0] > F("0.2866465") and siud_bits[1] < F("-0.000403")

    # 3. Missing-T control on Commons d=3 benchmark
    l_c3 = (F(9, 25), F(-9, 50), F(33, 100), F(-6, 25))
    s_full = sigma3_bounds(l_c3, drop_T=False)
    s_noT = sigma3_bounds(l_c3, drop_T=True)
    assert s_full[1] < F("-0.0146") and s_noT[1] < F("-0.0458")
    assert s_full[0] - s_noT[1] > F("0.0311")
    print(f"  CONTROL  missing-T on Commons d=3: full {fmt_iv(s_full, 8)} vs no-T {fmt_iv(s_noT, 8)} (error > 0.0311)")

    # 4. Non-CP rejection control
    l_bad = (F(3, 10), F(1, 5), F(-3, 10), F(-9, 20))
    rejected = False
    try:
        require_cp(l_bad)
    except ValueError:
        rejected = True
    assert rejected
    print("  CONTROL  non-CP tuple (3/10, 1/5, -3/10, -9/20) rejected by require_cp")

    if FAIL_CONTROL:
        assert siud_bits[0] > 0, "Siudzinska control state cannot beat best axis as expected"

    print("PASS  Part 6 controls")


def main():
    part1_weyl_action()
    part2_theorems_1_and_2()
    part3_counterexample1_and_ball()
    part4_counterexample2_positive_curvature()
    part5_two_copy_blocks()
    part6_controls()
    print("SUMMARY: ALL PASS")


if __name__ == "__main__":
    main()
