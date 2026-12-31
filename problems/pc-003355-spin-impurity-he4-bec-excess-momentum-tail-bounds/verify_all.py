#!/usr/bin/env python3
# verify_all.py -- PC-3355 (Physics Commons PC-003355) partial-result verifier.
# Contributor: Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
#
# Standalone. Python standard library only. No network. Single thread. Deterministic output.
# Run:  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
#
# Section tags used in the output:
#   [EXACT]     exact rational (fractions.Fraction) arithmetic
#   [INTERVAL]  rigorous enclosure: IEEE-754 floats with outward widening after every
#               composite expression, or Fraction intervals
#   [DECIMAL]   40-digit decimal arithmetic on digitised figure data (data are inputs, not theorems)
#   [NUMERICAL] non-certified Monte Carlo of a model; reported as evidence only
# Exit code 0 iff every main check passes AND every negative-control mutation fails.

import sys, math, random
from fractions import Fraction as Fr
from decimal import Decimal as Dc, getcontext

getcontext().prec = 40
N_PASS = 0
N_FAIL = 0


def check(tag, name, ok, detail=""):
    global N_PASS, N_FAIL
    if ok:
        N_PASS += 1
    else:
        N_FAIL += 1
    print(("PASS" if ok else "FAIL") + " " + tag + " " + name + ((" :: " + detail) if detail else ""))
    return ok


def fmt(x, n=4):
    return ("%." + str(n) + "g") % float(x)


# ---------------------------------------------------------------------------------------------
# Rigorous floating enclosure helpers. Every composite expression below has at most 8 IEEE
# operations on positive numbers, so its relative rounding error is < 8*2^-53 < 2^-49. We widen
# by 2^-44, which is a strict over-estimate.
EPS = 2.0 ** -44


def dn(x):
    return x * (1.0 - EPS) if x > 0 else x * (1.0 + EPS)


def up(x):
    return x * (1.0 + EPS) if x > 0 else x * (1.0 - EPS)


# ---------------------------------------------------------------------------------------------
# pi as a rigorous Fraction interval (Machin: pi = 16 atan(1/5) - 4 atan(1/239)).
def atan_inv_interval(n, terms):
    s = Fr(0)
    for k in range(terms):
        s += Fr((-1) ** k, (2 * k + 1) * n ** (2 * k + 1))
    rem = Fr(1, (2 * terms + 1) * n ** (2 * terms + 1))  # alternating series remainder bound
    return s - rem, s + rem


a5 = atan_inv_interval(5, 30)
a239 = atan_inv_interval(239, 12)
PI_LO = 16 * a5[0] - 4 * a239[1]
PI_HI = 16 * a5[1] - 4 * a239[0]


def isqrt_frac(q, scale=10 ** 30):
    """Return (lo, hi) Fractions with lo <= sqrt(q) <= hi, for Fraction q >= 0."""
    num = q * scale * scale
    lo_int = math.isqrt(num.numerator // num.denominator)
    hi_int = lo_int + 1
    return Fr(lo_int, scale), Fr(hi_int, scale)


print("=" * 96)
print("PC-3355 verifier: excess momentum tails of spin impurities co-expanding with a He* BEC")
print("=" * 96)

# =============================================================================================
# S0. Constants (CODATA 2022 and NIST AWIC, verified online; see README) and model inputs
# =============================================================================================
print("\n[S0] constants and derived scales")
H_PLANCK = Fr("6.62607015e-34")            # exact (SI)
KB = Fr("1.380649e-23")                     # exact (SI)
A0 = (Fr("5.29177210544e-11") - Fr("1.64e-21"), Fr("5.29177210544e-11") + Fr("1.64e-21"))  # +-2 sigma
U_AMU = (Fr("1.66053906892e-27") - Fr("1.04e-36"), Fr("1.66053906892e-27") + Fr("1.04e-36"))
AR_HE4 = (Fr("4.00260325413") - Fr("1.2e-10"), Fr("4.00260325413") + Fr("1.2e-10"))
# m(He*) := A_r(4He) u, widened by a relative 1e-6 (covers any internal-excitation mass shift < 3.7 keV)
M_LO = AR_HE4[0] * U_AMU[0] * (1 - Fr(1, 10 ** 6))
M_HI = AR_HE4[1] * U_AMU[1] * (1 + Fr(1, 10 ** 6))
HBAR_LO = H_PLANCK / (2 * PI_HI)
HBAR_HI = H_PLANCK / (2 * PI_LO)
A_BB_A0 = 142                               # a_BB = a_IB ~= 142 a0 (Cayla et al., PRL 130, 153401)
A_LO_UM = A_BB_A0 * A0[0] * 10 ** 6         # micrometres
A_HI_UM = A_BB_A0 * A0[1] * 10 ** 6
# hbar/m in um^2/ms: (m^2/s)*1e12*1e-3
HM_LO = HBAR_LO / M_HI * 10 ** 9
HM_HI = HBAR_HI / M_LO * 10 ** 9
check("[INTERVAL]", "pi enclosure width < 1e-30", PI_HI - PI_LO < Fr(1, 10 ** 30),
      "pi in [%s, %s]" % (str(Dc(PI_LO.numerator) / Dc(PI_LO.denominator))[:22], str(Dc(PI_HI.numerator) / Dc(PI_HI.denominator))[:22]))
check("[INTERVAL]", "hbar/m(4He) in um^2/ms", Fr("15.8") < HM_LO < HM_HI < Fr("15.9"),
      "[%s, %s]" % (fmt(HM_LO, 10), fmt(HM_HI, 10)))
check("[INTERVAL]", "a_BB = 142 a0 in nm", Fr("7.514") < A_LO_UM * 1000 < A_HI_UM * 1000 < Fr("7.515"),
      "%s nm" % fmt(A_LO_UM * 1000, 8))
HM = float((HM_LO + HM_HI) / 2)
A_UM = float((A_LO_UM + A_HI_UM) / 2)
HBAR = float((HBAR_LO + HBAR_HI) / 2)
KB_F = float(KB)

# =============================================================================================
# S1. Theorem 2 (Castin-Dum energy invariant) -- exact rational identity checks
# =============================================================================================
print("\n[S1] Theorem 2: d/dt [ sum_i lamdot_i^2/w_i^2 + 2/Lambda ] = 0 on Castin-Dum orbits")


def invariant_derivative(lam, lamd, w2, mutate=False):
    L = lam[0] * lam[1] * lam[2]
    if mutate:
        acc = [w2[i] / (lam[i] * lam[i]) for i in range(3)]     # wrong ODE: Lambda dropped
    else:
        acc = [w2[i] / (lam[i] * L) for i in range(3)]          # Castin-Dum after release
    Ld = L * sum(lamd[i] / lam[i] for i in range(3))
    return sum(2 * lamd[i] * acc[i] / w2[i] for i in range(3)) - 2 * Ld / (L * L)


rng = random.Random(3355)


def rand_q():
    return Fr(rng.randint(1, 997), rng.randint(1, 499))


ok = all(invariant_derivative([rand_q() for _ in range(3)], [rand_q() for _ in range(3)],
                              [rand_q() for _ in range(3)]) == 0 for _ in range(200))
check("[EXACT]", "invariant derivative is identically 0 (200 random rational states)", ok)

# Theorem 3 algebra: TF force bound at the edge equals m R_i lamddot_i, and
# sum_i (m R_i lamdot_i)^2 = 4 m mu sum_i (lamdot_i/w_i)^2 / 2  -> |dp| <= sqrt(4 m mu).
ok = True
for _ in range(200):
    lam = [rand_q() for _ in range(3)]
    w2 = [rand_q() for _ in range(3)]
    m, mu = rand_q(), rand_q()
    L = lam[0] * lam[1] * lam[2]
    R2 = [2 * mu / (m * w2[i]) for i in range(3)]               # TF radii squared
    for i in range(3):
        # |F_i| max inside cloud = m w_i^2 (lam_i R_i)/(lam_i^2 L); compare squares with (m R_i lamddot_i)^2
        Fmax2 = (m * w2[i] * lam[i]) ** 2 * R2[i] / (lam[i] ** 2 * L) ** 2
        rhs2 = (m * w2[i] / (lam[i] * L)) ** 2 * R2[i]
        ok &= (Fmax2 == rhs2)
    lamd_inf = [rand_q() for _ in range(3)]
    s = sum(m * m * R2[i] * lamd_inf[i] ** 2 for i in range(3))
    ok &= (s == 2 * m * mu * sum(lamd_inf[i] ** 2 / w2[i] for i in range(3)))
check("[EXACT]", "edge force = m R_i lamddot_i and sum (m R_i lamdot_i)^2 = 2 m mu sum (lamdot_i/w_i)^2", ok)

# Theorem 4: isotropic d-dim reduction. lamdot^2 = (2/d) w^2 (1 - lam^-d) solves lamddot = w^2/lam^(d+1);
# and v P_d(v) = 1 - (1-v)^d with P_1 = 1, P_2 = 2 - v, P_3 = 3 - 3v + v^2.
ok = True
for d in (1, 2, 3):
    for _ in range(50):
        lam, w2 = rand_q() + 1, rand_q()
        # d/dt lamdot^2 = 2 lamdot lamddot ; d/dt [(2/d) w^2 (1-lam^-d)] = 2 w^2 lam^(-d-1) lamdot
        ok &= (2 * (w2 / lam ** (d + 1)) == Fr(2, d) * w2 * d * lam ** (-d - 1))
PD = {1: lambda v: 1, 2: lambda v: 2 - v, 3: lambda v: 3 - 3 * v + v * v}
for d in (1, 2, 3):
    for _ in range(50):
        v = rand_q()
        ok &= (v * PD[d](v) == 1 - (1 - v) ** d)
check("[EXACT]", "isotropic energy integral and polynomials P_d (d=1,2,3)", ok)


# =============================================================================================
# S2. Theorem 4: eta_d = int_0^1 (1-u^d)^(-1/2) du = int_0^1 2/sqrt(P_d(w^2)) dw  (monotone in w)
# =============================================================================================
print("\n[S2] Theorem 4: momentum amplification eta_d for isotropic d-dim Thomas-Fermi expansion")


def eta_enclosure(P, n=2 ** 18):
    # f(w) = 2/sqrt(P(w^2)) is nondecreasing on [0,1] (P decreasing there): left/right Riemann sums
    h = 1.0 / n
    los = []
    his = []
    prev = dn(2.0 / up(math.sqrt(up(P(0.0)))))
    prev_up = up(2.0 / dn(math.sqrt(dn(P(0.0)))))
    for j in range(1, n + 1):
        w = j * h                      # exact (n is a power of two)
        q = P(w * w)
        f_dn = dn(2.0 / up(math.sqrt(up(q))))
        f_up = up(2.0 / dn(math.sqrt(dn(q))))
        los.append(prev)
        his.append(f_up)
        prev = f_dn
    # math.fsum is correctly rounded (relative error <= 2^-53); multiplication by h=2^-k is exact
    return dn(math.fsum(los) * h), up(math.fsum(his) * h)


def P3(v):
    return 3.0 - 3.0 * v + v * v


def P2(v):
    return 2.0 - v


def P1(v):
    return 1.0


# monotonicity of P_d on [0,1]: P3'(v) = -3 + 2v < 0, P2' = -1 < 0, P1 const -> f nondecreasing
E1 = eta_enclosure(P1, 2 ** 10)
E2 = eta_enclosure(P2)
E3 = eta_enclosure(P3)
check("[INTERVAL]", "eta_1 = 2", E1[0] <= 2.0 <= E1[1], "[%.9f, %.9f]" % E1)
check("[INTERVAL]", "eta_2 = pi/2 (method cross-check)", E2[0] <= float(PI_LO) / 2 and float(PI_HI) / 2 <= E2[1],
      "[%.7f, %.7f]" % E2)
check("[INTERVAL]", "eta_3 = B(1/3,1/2)/3 enclosure width < 1e-5", E3[1] - E3[0] < 1e-5, "[%.7f, %.7f]" % E3)
G = math.gamma
eta3_gamma = G(1 / 3) * G(0.5) / (3 * G(5 / 6))
check("[NUMERICAL]", "Gamma-function form Gamma(1/3)Gamma(1/2)/(3Gamma(5/6)) lies in eta_3 enclosure",
      E3[0] - 1e-12 <= eta3_gamma <= E3[1] + 1e-12, "%.10f" % eta3_gamma)


# =============================================================================================
# S3. Certified enclosure of the Castin-Dum asymptotics for the experimental trap
# =============================================================================================
print("\n[S3] Certified Castin-Dum enclosure: c_i = lamdot_i(inf)/w_i, eta_i = lamdot_i(inf) int_0^inf dt/lam_i^2")


def castin_dum_enclosure(r2, stages):
    """r2[i] = (w_i/w_ref)^2 as (lo,hi). Time unit 1/w_ref. Monotone first-order enclosure.
    Valid because lam_j are nondecreasing (lamdot_j(0)=0, lamddot_j>0), hence
    lamddot_i = r2_i/(lam_i Lambda) is nonincreasing in time."""
    Ll = [1.0] * 3
    Lu = [1.0] * 3
    Vl = [0.0] * 3
    Vu = [0.0] * 3
    Jl = [0.0] * 3
    Ju = [0.0] * 3
    for (h, nsteps) in stages:
        hh = 0.5 * h * h
        for _ in range(nsteps):
            PLl = dn(Ll[0] * Ll[1] * Ll[2])
            Aup = [up(r2[i][1] / dn(Ll[i] * PLl)) for i in range(3)]
            Le = [up(Lu[i] + h * Vu[i] + hh * Aup[i]) for i in range(3)]
            PLe = up(Le[0] * Le[1] * Le[2])
            Alo = [dn(r2[i][0] / up(Le[i] * PLe)) for i in range(3)]
            for i in range(3):
                Jl[i] = dn(Jl[i] + dn(h / up(Le[i] * Le[i])))
                Ju[i] = up(Ju[i] + up(h / dn(Ll[i] * Ll[i])))
                Ll[i] = dn(Ll[i] + h * Vl[i] + hh * Alo[i])
                Vl[i] = dn(Vl[i] + h * Alo[i])
                Vu[i] = up(Vu[i] + h * Aup[i])
                Lu[i] = Le[i]
    # tail t > t1: lam_j(s) >= Ll_j + Vl_j s  =>  int lamddot_i <= r2_i /(Ll_i Vl_i prod_{j!=i} Ll_j)
    vinf = []
    Jinf = []
    for i in range(3):
        others = 1.0
        for j in range(3):
            if j != i:
                others = others * Ll[j]
        vt = up(r2[i][1] / dn(Ll[i] * Vl[i] * others))
        vmax = up(Vu[i] + vt)
        vinf.append((Vl[i], vmax))
        Jinf.append((dn(Jl[i] + dn(1.0 / up(Lu[i] * vmax))), up(Ju[i] + up(1.0 / dn(Ll[i] * Vl[i])))))
    return vinf, Jinf


STAGES = [(2.0 ** -14, 2 ** 16), (2.0 ** -10, 2 ** 16), (2.0 ** -6, 2 ** 16), (2.0 ** -2, 2 ** 15)]
# experiment: (110, 400, 420) Hz, reference w_y
r2_exp = [(dn(0.275 ** 2), up(0.275 ** 2)), (1.0, 1.0), (dn(1.05 ** 2), up(1.05 ** 2))]
r_exp = [(dn(0.275), up(0.275)), (1.0, 1.0), (dn(1.05), up(1.05))]
vinf, Jinf = castin_dum_enclosure(r2_exp, STAGES)
C_EXP = [(dn(vinf[i][0] / r_exp[i][1]), up(vinf[i][1] / r_exp[i][0])) for i in range(3)]
ETA_EXP = [(dn(vinf[i][0] * Jinf[i][0]), up(vinf[i][1] * Jinf[i][1])) for i in range(3)]
s_lo = sum(dn(c[0] * c[0]) for c in C_EXP)
s_hi = sum(up(c[1] * c[1]) for c in C_EXP)
for i, ax in enumerate("xyz"):
    print("    axis %s: c = [%.5f, %.5f]   eta = [%.5f, %.5f]" % (ax, C_EXP[i][0], C_EXP[i][1], ETA_EXP[i][0], ETA_EXP[i][1]))
check("[INTERVAL]", "enclosure of sum_i c_i^2 contains the exact value 2 (Theorem 2 cross-check)",
      dn(s_lo) <= 2.0 <= up(s_hi), "[%.6f, %.6f]" % (s_lo, s_hi))
check("[INTERVAL]", "all enclosures narrower than 2e-3", all(c[1] - c[0] < 2e-3 for c in C_EXP + ETA_EXP))
check("[INTERVAL]", "eta_i > 1 on every axis (thermal momenta are amplified, not damped)",
      all(e[0] > 1.0 for e in ETA_EXP))
# isotropic cross-check against S2
vinf_i, Jinf_i = castin_dum_enclosure([(1.0, 1.0)] * 3, STAGES)
eta_iso = (dn(vinf_i[0][0] * Jinf_i[0][0]), up(vinf_i[0][1] * Jinf_i[0][1]))
c_iso = vinf_i[0]
check("[INTERVAL]", "isotropic: c = sqrt(2/3) inside enclosure", c_iso[0] <= math.sqrt(2.0 / 3.0) <= c_iso[1],
      "[%.6f, %.6f]" % c_iso)
check("[INTERVAL]", "isotropic: ODE enclosure of eta overlaps eta_3 quadrature enclosure",
      eta_iso[0] <= E3[1] and E3[0] <= eta_iso[1], "[%.5f, %.5f]" % eta_iso)


# =============================================================================================
# S4. Thomas-Fermi scales for the data sets, and Theorem 3 kick bound in physical units
# =============================================================================================
print("\n[S4] Thomas-Fermi scales (inputs: trap 110/400/420 Hz, a = 142 a0)")
TWO_PI = float(PI_LO + PI_HI)
W = [TWO_PI * f for f in (0.110, 0.400, 0.420)]          # rad/ms


def tf_from_N(N):
    wbar = (W[0] * W[1] * W[2]) ** (1.0 / 3.0)
    aho = math.sqrt(HM / wbar)
    mu = 0.5 * wbar * (15.0 * N * A_UM / aho) ** 0.4      # mu/hbar in 1/ms
    n0 = mu / (4 * math.pi * HM * A_UM)
    return mu, n0


def scales_from_n0(n0):
    mu = 4 * math.pi * HM * A_UM * n0                      # 1/ms
    xi = 1.0 / math.sqrt(2.0 * mu / HM)                    # um
    R = [math.sqrt(2.0 * mu * HM) / w for w in W]          # um
    kedge = [C_EXP[i][1] / xi for i in range(3)]           # um^-1 (upper ends)
    return mu, xi, R, kedge


MU45, N045 = tf_from_N(4.5e5)
mu_, XI45, R45, KE45 = scales_from_n0(N045)
MU_NK = MU45 * 1e3 * HBAR / KB_F * 1e9
print("    N_BEC=4.5e5: n0 = %.3f um^-3, mu/kB = %.1f nK, xi = %.4f um, R = (%.1f, %.2f, %.2f) um"
      % (N045, MU_NK, XI45, R45[0], R45[1], R45[2]))
print("    far-field TF edges k_edge,i <= (%.3f, %.3f, %.3f) um^-1 ; sqrt(2)/xi = %.3f um^-1"
      % (KE45[0], KE45[1], KE45[2], math.sqrt(2) / XI45))
check("[DECIMAL]", "TF n0(N=4.5e5) agrees with paper's density scale (20-35 um^-3) and xi ~ 0.4 um",
      20 < N045 < 35 and 0.35 < XI45 < 0.5)
check("[DECIMAL]", "fit window [2,6] um^-1 lies at k xi in [0.8, 2.7] (not the Tan regime k xi >> 1)",
      0.8 < 2 * XI45 < 0.95 and 2.5 < 6 * XI45 < 2.7, "k xi in [%.3f, %.3f]" % (2 * XI45, 6 * XI45))


# Bogoliubov depletion v_k^2 relative to its 1/k^4 asymptote, homogeneous, at k xi = x: exact rational
def bog_ratio(x2):
    # eps = x^2 (units mu), E = sqrt(eps(eps+2)), v^2 = (eps+1)/(2E) - 1/2, asymptote 1/(4 eps^2)
    eps = Fr(x2)
    E2 = eps * (eps + 2)
    Elo, Ehi = isqrt_frac(E2)
    v2_lo = (eps + 1) / (2 * Ehi) - Fr(1, 2)
    v2_hi = (eps + 1) / (2 * Elo) - Fr(1, 2)
    return v2_lo * 4 * eps * eps, v2_hi * 4 * eps * eps


br = bog_ratio(Fr(XI45 * 2) ** 2)
check("[INTERVAL]", "in-trap Bogoliubov depletion at k=2 um^-1 is < 45% of its C/k^4 asymptote",
      br[1] < Fr(45, 100), "ratio in [%.4f, %.4f]" % (float(br[0]), float(br[1])))

# =============================================================================================
# S5. Window sum rules (Theorem 1) and digitised data of Cayla et al. (figures read from the
#     arXiv:2204.10697v2 vector PDFs; coordinates are PDF points)
# =============================================================================================
print("\n[S5] Theorem 1 (window sum rules) applied to digitised data")
# Theorem 1 identities, exact: int_{k1}^{k2} 4 pi k^2 (A/k^4) dk = 4 pi A (1/k1 - 1/k2);
#                               int 4 pi k^2 (hbar^2 k^2/2m) (A/k^4) dk = (hbar^2/2m) 4 pi A (k2-k1)


def window_count_coeff(k1, k2):     # coefficient of 4 pi A
    return Fr(1) / k1 - Fr(1) / k2


def window_energy_coeff(k1, k2):    # coefficient of (hbar^2/2m) 4 pi A
    return Fr(k2) - Fr(k1)


def riemann_check(fn_coeff, power, k1, k2, n=4000):
    # midpoint Riemann sum of k^power over [k1,k2] in exact rationals vs closed form, error O(1/n^2)
    h = Fr(k2 - k1, n)
    s = sum((k1 + (j + Fr(1, 2)) * h) ** power for j in range(n)) * h
    return abs(s - fn_coeff(k1, k2)) < Fr(1, 10 ** 5)


check("[EXACT]", "sum-rule coefficient (number) 1/k1-1/k2 vs exact Riemann sum on [2,6]",
      riemann_check(window_count_coeff, -2, 2, 6, 400))
check("[EXACT]", "sum-rule coefficient (energy)  k2-k1     vs exact Riemann sum on [2,6]",
      riemann_check(window_energy_coeff, 0, 2, 6, 400))
FRAC_PER_A = 4 * float(PI_LO + PI_HI) / 2 * float(window_count_coeff(2, 6))       # um
E_PER_A_nK = (HBAR ** 2 / (2 * float(M_LO + M_HI) / 2) / KB_F * 1e9 * 1e12) * 4 * math.pi * float(window_energy_coeff(2, 6))  # nK um

# ---- Fig. 4(a): A_I vs N_I at N_BEC = 5.5e5 ; Fig. 4(b): A_I vs n_BEC at N_I = 770 ----
F4A_X = (Fr("74.084"), Fr("448.346"), 2000)      # x pixel of N_I=0 and N_I=2000
F4A_Y = (Fr("192.041"), Fr("38.007"), 200)       # y pixel of A=0 and A=200
F4A_PTS = [("140.516", "170.711"), ("200.304", "154.267"), ("273.378", "124.774"), ("406.241", "47.895")]
F4B_X = (Fr("80.724"), Fr("448.346"), 3)         # n_BEC = 0 and 3e13 cm^-3
F4B_Y = (Fr("413.336"), Fr("233.63"), 100)
F4B_PTS = [("229.471", "321.58"), ("307.095", "314.323"), ("407.309", "280.273")]
F5A_X = (Fr("81.93"), Fr("455.578"), 3000)
F5A_Y = (Fr("204.096"), Fr("25.1"), 1000)
F5A_PTS = [("113.067", "185.637"), ("134.988", "139.631"), ("165.938", "133.876"), ("272.054", "112.981"),
           ("356.063", "74.852"), ("404.699", "47.93")]
F5A_RED = ("94.385", "197.943")


def lin(cal, v):
    p0, p1, val = cal
    return (Fr(v) - p0) / (p1 - p0) * val


def contact_A_per_impurity(n0_um3):
    # C_BI/((2 pi)^3 N_I) = (32/5) pi^2 a^2 n0 / (8 pi^3) = 4 a^2 n0 / (5 pi)    [um^-1]
    return 4 * A_UM ** 2 * n0_um3 / (5 * math.pi)


MU55, N055 = tf_from_N(5.5e5)
print("    Fig4a (N_BEC=5.5e5, TF n0=%.2f um^-3; in-trap contact A_c/N_I = %.3e um^-1):" % (N055, contact_A_per_impurity(N055)))
ratios = []
fr4a = []
for (x, y) in F4A_PTS:
    NI = lin(F4A_X, x)
    AI = lin(F4A_Y, y)
    r = float(AI / NI)
    ratios.append(r / contact_A_per_impurity(N055))
    fr4a.append(r * FRAC_PER_A)
    print("      N_I=%7.1f  A_I=%7.2f um^-1  A_I/N_I=%.4f  window fraction=%.3f  E_window/N_I=%.0f nK  excess over contact=%.0f"
          % (float(NI), float(AI), r, r * FRAC_PER_A, r * E_PER_A_nK, ratios[-1]))
print("    Fig4b (N_I=770):")
for (x, y) in F4B_PTS:
    n13 = lin(F4B_X, x)
    AI = lin(F4B_Y, y)
    n0 = float(n13) * 10.0        # 1e13 cm^-3 = 10 um^-3
    r = float(AI) / 770
    ratios.append(r / contact_A_per_impurity(n0))
    print("      n_BEC=%.3f um^-3  A_I=%6.2f  A_I/N_I=%.4f  window fraction=%.3f  excess over contact=%.0f"
          % (n0, float(AI), r, r * FRAC_PER_A, ratios[-1]))
check("[DECIMAL]", "impurity tail exceeds in-trap contact by factor 150-400 at every Fig.4 point",
      all(150 < q < 400 for q in ratios), "min %.0f, max %.0f" % (min(ratios), max(ratios)))
check("[DECIMAL]", "Fig4a: impurity window fraction 4pi(A_I/N_I)(1/2-1/6) in [0.25, 0.45]",
      all(0.25 < f < 0.45 for f in fr4a), ", ".join("%.3f" % f for f in fr4a))
print("    Fig5a (N_BEC=4e5): BEC tail per impurity")
b_per = []
for (x, y) in F5A_PTS:
    NI = lin(F5A_X, x)
    AB = lin(F5A_Y, y)
    b_per.append(float(AB / NI))
    print("      N_I=%7.1f  A_BEC=%7.1f  A_BEC/N_I=%.3f  BEC atoms in window per impurity=%.2f  energy/N_I=%.0f nK"
          % (float(NI), float(AB), b_per[-1], b_per[-1] * FRAC_PER_A, b_per[-1] * E_PER_A_nK))
NIr = lin(F5A_X, F5A_RED[0])
ABr = lin(F5A_Y, F5A_RED[1])
print("      f_I=0.05%% point: N_I=%.1f A_BEC=%.1f A_BEC/N_I=%.3f" % (float(NIr), float(ABr), float(ABr / NIr)))
check("[DECIMAL]", "BEC tail carries >= 1 bath atom per impurity in [2,6] um^-1 (all Fig.5a points)",
      all(b * FRAC_PER_A > 1.0 for b in b_per), "min %.2f" % (min(b_per) * FRAC_PER_A))
# Corollary 3b: in TF hydrodynamics every bath atom ends at |k| <= max_i k_edge,i. Count the bath atoms of the
# fitted tail that lie beyond that support, per impurity, for N_BEC = 4e5 (Fig. 5a).
MU40, N040 = tf_from_N(4.0e5)
_, XI40, _, KE40 = scales_from_n0(N040)
KMAX40 = max(KE40)
beyond = [4 * math.pi * b * (1.0 / KMAX40 - 1.0 / 6.0) for b in b_per]
e_beyond = [b * (E_PER_A_nK / 4.0) * (6.0 - KMAX40) for b in b_per]
MU40_NK = MU40 * 1e3 * HBAR / KB_F * 1e9
print("    N_BEC=4e5: mu/kB=%.1f nK, max k_edge=%.3f um^-1; bath atoms per impurity beyond TF support: %s ; their energy per impurity (units of mu): %s"
      % (MU40_NK, KMAX40, ", ".join("%.2f" % x for x in beyond), ", ".join("%.2f" % (x / MU40_NK) for x in e_beyond)))
check("[DECIMAL]", "Fig5a: >= 1 bath atom per impurity lies outside the TF hydrodynamic support (Cor. 3b)",
      all(x > 1.0 for x in beyond), "min %.2f" % min(beyond))

# ---- Fig. 6: rho_I(k)/N_I, four impurity numbers, N_BEC = 4.5e5 ----
FIG6_RAW = {
    'NI650': [(81.4116, 48.4816), (113.308, 44.5041), (137.131, 47.5502), (156.153, 50.5539), (171.989, 50.015), (185.555, 51.6403), (197.419, 51.8978), (207.963, 52.8571), (217.451, 57.1204), (226.074, 57.9648), (233.978, 63.4709), (241.274, 64.7241), (248.048, 65.9937), (254.37, 72.611), (260.297, 75.23), (265.874, 79.2321), (271.142, 84.4667), (276.132, 91.6195), (280.873, 97.4112), (285.388, 103.371), (289.698, 106.617), (293.82, 114.448), (297.77, 119.73), (301.563, 123.681), (305.209, 126.258), (308.72, 130.975), (312.106, 136.749), (315.375, 137.982), (318.535, 148.993), (321.594, 149.982), (324.556, 152.988), (327.429, 151.819), (330.217, 156.306), (332.926, 155.016), (335.559, 156.361), (338.121, 160.854), (340.616, 165.002), (343.047, 179.761), (345.417, 179.869), (347.729, 171.067), (349.986, 173.027), (352.191, 179.129), (354.346, 190.483), (356.452, 192.907), (358.513, 187.284), (360.53, 188.315), (362.505, 188.121), (364.44, 186.027), (366.336, 197.654), (368.194, 210.672), (370.017, 191.808), (371.806, 200.517), (373.562, 195.888), (375.285, 203.734), (376.978, 203.08), (378.641, 199.696), (380.276, 188.587), (381.882, 193.56), (383.462, 200.665), (385.016, 208.533), (386.545, 209.223), (388.05, 193.178), (389.531, 206.18), (390.99, 190.965), (392.426, 202.736), (393.841, 200.388), (395.235, 197.477), (396.609, 194.4), (397.963, 197.125), (399.298, 203.082), (400.615, 205.756), (401.913, 199.919), (403.194, 197.545), (404.458, 200.367), (405.706, 198.821), (406.937, 196.738), (408.152, 198.634), (409.352, 193.888), (410.537, 203.319), (411.707, 202.426), (412.863, 197.815), (414.006, 199.583), (415.134, 197.27), (416.249, 193.411), (417.352, 188.797), (418.441, 198.362), (419.518, 192.876), (420.584, 208.256), (421.637, 192.755), (422.679, 201.975), (423.709, 193.355), (424.728, 192.022), (425.737, 195.556), (426.735, 194.845), (427.722, 196.085), (428.699, 194.684), (429.667, 196.259), (430.624, 194.56)],
    'NI1400': [(81.4116, 46.6997), (113.308, 49.7501), (137.131, 48.4442), (156.153, 52.3995), (171.989, 54.998), (185.555, 56.5453), (197.419, 57.3467), (207.963, 57.9362), (217.451, 58.0146), (226.074, 61.5643), (233.978, 62.2816), (241.274, 67.7441), (248.048, 64.7254), (254.37, 69.3339), (260.297, 76.2061), (265.874, 78.2341), (271.142, 85.0784), (276.132, 85.9671), (280.873, 91.9839), (285.388, 98.2201), (289.698, 104.982), (293.82, 109.273), (297.77, 115.66), (301.563, 119.988), (305.209, 125.758), (308.72, 128.164), (312.106, 135.772), (315.375, 137.338), (318.535, 142.121), (321.594, 143.94), (324.556, 144.562), (327.429, 149.227), (330.217, 166.646), (332.926, 162.219), (335.559, 163.065), (338.121, 164.255), (340.616, 164.503), (343.047, 167.679), (345.417, 175.246), (347.729, 174.537), (349.986, 178.245), (352.191, 180.087), (354.346, 185.859), (356.452, 186.045), (358.513, 194.108), (360.53, 186.461), (362.505, 199.694), (364.44, 194.648), (366.336, 190.805), (368.194, 195.511), (370.017, 197.351), (371.806, 205.776), (373.562, 199.183), (375.285, 197.906), (376.978, 194.495), (378.641, 212.171), (380.276, 201.388), (381.882, 206.511), (383.462, 214.488), (385.016, 195.43), (386.545, 208.763), (388.05, 203.206), (389.531, 212.859), (390.99, 198.226), (392.426, 204.542), (393.841, 196.977), (395.235, 198.969), (396.609, 205.562), (397.963, 211.106), (399.298, 203.033), (400.615, 199.717), (401.913, 202.942), (403.194, 209.698), (404.458, 199.227), (405.706, 208.443), (406.937, 204.73), (408.152, 208.133), (409.352, 203.916), (410.537, 205.838), (411.707, 204.485), (412.863, 204.533), (414.006, 210.137), (415.134, 201.878), (416.249, 205.027), (417.352, 200.156), (418.441, 208.376), (419.518, 210.242), (420.584, 207.165), (421.637, 207.611), (422.679, 208.213), (423.709, 209.796), (424.728, 210.862), (425.737, 202.976), (426.735, 207.06), (427.722, 209.051), (428.699, 206.606), (429.667, 208.017), (430.624, 204.968)],
    'NI1500': [(81.4116, 43.3866), (113.308, 38.2615), (137.131, 38.8503), (156.153, 42.296), (171.989, 44.4435), (185.555, 43.9682), (197.419, 47.239), (207.963, 49.2913), (217.451, 54.1039), (226.074, 56.1816), (233.978, 61.7297), (241.274, 65.468), (248.048, 71.191), (254.37, 78.0289), (260.297, 80.5928), (265.874, 88.0492), (271.142, 97.6519), (276.132, 102.514), (280.873, 105.852), (285.388, 110.745), (289.698, 114.592), (293.82, 118.979), (297.77, 120.642), (301.563, 126.224), (305.209, 125.174), (308.72, 126.212), (312.106, 131.183), (315.375, 133.143), (318.535, 137.544), (321.594, 138.383), (324.556, 140.368), (327.429, 141.788), (330.217, 147.046), (332.926, 147.633), (335.559, 161.762), (338.121, 152.727), (340.616, 159.445), (343.047, 153.607), (345.417, 160.52), (347.729, 164.418), (349.986, 164.083), (352.191, 172.431), (354.346, 169.259), (356.452, 173.191), (358.513, 171.845), (360.53, 186.147), (362.505, 180.259), (364.44, 188.244), (366.336, 187.226), (368.194, 192.017), (370.017, 194.107), (371.806, 192.774), (373.562, 195.767), (375.285, 197.81), (376.978, 200.03), (378.641, 188.146), (380.276, 202.901), (381.882, 198.755), (383.462, 203.071), (385.016, 196.255), (386.545, 203.396), (388.05, 200.691), (389.531, 198.5), (390.99, 200.058), (392.426, 207.491), (393.841, 197.899), (395.235, 200.372), (396.609, 200.186), (397.963, 210.176), (399.298, 212.079), (400.615, 190.756), (401.913, 204.511), (403.194, 205.105), (404.458, 201.551), (405.706, 204.547), (406.937, 205.242), (408.152, 204.942), (409.352, 203.141), (410.537, 215.043), (411.707, 205.867), (412.863, 205.666), (414.006, 203.265), (415.134, 201.892), (416.249, 205.794), (417.352, 207.052), (418.441, 206.848), (419.518, 206.711), (420.584, 204.543), (421.637, 209.936), (422.679, 206.838), (423.709, 211.723), (424.728, 209.183), (425.737, 204.149), (426.735, 206.37), (427.722, 203.486), (428.699, 210.453), (429.667, 207.16), (430.624, 209.448)],
    'NI2050': [(81.4116, 52.4818), (113.308, 52.3765), (137.131, 53.999), (156.153, 56.7059), (171.989, 55.395), (185.555, 53.6417), (197.419, 58.7683), (207.963, 59.1328), (217.451, 60.3047), (226.074, 64.6149), (233.978, 64.9029), (241.274, 66.4676), (248.048, 69.229), (254.37, 71.3346), (260.297, 74.3312), (265.874, 77.3741), (271.142, 80.4251), (276.132, 86.7883), (280.873, 93.084), (285.388, 95.828), (289.698, 101.259), (293.82, 106.762), (297.77, 110.452), (301.563, 114.971), (305.209, 121.917), (308.72, 130.722), (312.106, 125.607), (315.375, 132.223), (318.535, 136.97), (321.594, 141.337), (324.556, 144.345), (327.429, 141.56), (330.217, 147.817), (332.926, 148.592), (335.559, 152.625), (338.121, 152.951), (340.616, 158.631), (343.047, 171.758), (345.417, 168.705), (347.729, 171.727), (349.986, 171.448), (352.191, 176.208), (354.346, 177.757), (356.452, 178.89), (358.513, 183.046), (360.53, 184.093), (362.505, 181.902), (364.44, 183.397), (366.336, 187.615), (368.194, 189.195), (370.017, 194.038), (371.806, 195.781), (373.562, 193.287), (375.285, 197.445), (376.978, 204.307), (378.641, 204.029), (380.276, 203.756), (381.882, 198.146), (383.462, 212.615), (385.016, 203.083), (386.545, 204.782), (388.05, 212.203), (389.531, 212.955), (390.99, 203.396), (392.426, 200.295), (393.841, 206.564), (395.235, 211.166), (396.609, 212.844), (397.963, 199.166), (399.298, 210.038), (400.615, 210.773), (401.913, 210.425), (403.194, 218.401), (404.458, 205.493), (405.706, 202.355), (406.937, 212.903), (408.152, 205.368), (409.352, 207.22), (410.537, 207.132), (411.707, 207.756), (412.863, 211.739), (414.006, 210.219), (415.134, 210.056), (416.249, 213.409), (417.352, 208.026), (418.441, 213.708), (419.518, 209.7), (420.584, 207.422), (421.637, 211.301), (422.679, 210.093), (423.709, 205.536), (424.728, 205.106), (425.737, 212.735), (426.735, 207.014), (427.722, 211.989), (428.699, 210.827), (429.667, 214.035), (430.624, 208.026)],
}
X0, XDEC = Dc("212.825"), Dc("431.099") - Dc("212.825")       # x of k=10^0 and per-decade length
Y5, YDEC = Dc("232.012"), (Dc("232.012") - Dc("72.194")) / 3  # y of rho=1e-5 and per-decade length
check("[DECIMAL]", "Fig6 y-calibration: intermediate ticks 178.739 (1e-4), 125.467 (1e-3) within 0.002 pt",
      abs(Y5 - YDEC - Dc("178.739")) < Dc("0.002") and abs(Y5 - 2 * YDEC - Dc("125.467")) < Dc("0.002"))


def fig6_series(raw, x0=X0, xdec=XDEC):
    out = []
    for (x, y) in raw:
        k = Dc(10) ** ((Dc(repr(x)) - x0) / xdec)
        r = Dc(10) ** (Dc(-5) + (Y5 - Dc(repr(y))) / YDEC)
        out.append((k, r))
    return out


def bins_ok(series):
    return all(abs((k - Dc("0.05")) / Dc("0.1") - ((k - Dc("0.05")) / Dc("0.1")).to_integral_value()) < Dc("0.02")
               for k, r in series)


FIG6 = {name: fig6_series(raw) for name, raw in FIG6_RAW.items()}
check("[DECIMAL]", "Fig6 x-calibration: all 392 markers sit on bin centres 0.05+0.1j um^-1 (|dev|<0.002)",
      all(bins_ok(s) for s in FIG6.values()))
D6 = {}
for name, s in FIG6.items():
    bgv = [r for k, r in s if Dc(7) <= k <= Dc(10)]
    bg = sum(bgv) / len(bgv)
    dk = Dc("0.1")
    fourpi = Dc(4) * Dc(repr(float(PI_LO + PI_HI) / 2))
    S = sum(fourpi * k * k * (r - bg) * dk for k, r in s if k < 7)
    S_raw = sum(fourpi * k * k * r * dk for k, r in s)
    core = sum(r for k, r in s if k < Dc("0.6")) / len([1 for k, r in s if k < Dc("0.6")])
    def frac(lo):
        return sum(fourpi * k * k * (r - bg) * dk for k, r in s if Dc(lo) <= k < 7) / S
    D6[name] = dict(bg=bg, S=S, S_raw=S_raw, core=core / S, f2=frac("2.0"), f35=frac("3.5"), f45=frac("4.5"))
    print("    %-7s plotted integral=%.3f  bg=%.2e N_I um^3  self-normalised: core=%.4f um^3  P(k>=2)=%.3f  P(k>=3.5)=%.4f  P(k>=4.5)=%.4f"
          % (name, float(S_raw), float(bg), float(core / S), float(D6[name]['f2']), float(D6[name]['f35']), float(D6[name]['f45'])))
check("[DECIMAL]", "Fig6 plotted rho_I/N_I integrates to 0.6-0.8, not 1 (normalisation caveat, see proof.md)",
      all(Dc("0.6") < d['S_raw'] < Dc("0.8") for d in D6.values()))

# =============================================================================================
# S6. [NUMERICAL] mean-field + thermal impurity Monte Carlo (non-certified evidence)
# =============================================================================================
print("\n[S6] NUMERICAL (not certified): classical thermal impurities in the Castin-Dum TF potential, N_BEC=4.5e5")


def cd_table(tmax=60.0):
    lam = [1.0, 1.0, 1.0]
    dl = [0.0, 0.0, 0.0]
    t = 0.0
    dt = 0.002
    tab = []

    def acc(l):
        L = l[0] * l[1] * l[2]
        return [W[i] ** 2 / (l[i] * L) for i in range(3)]
    while t < tmax:
        tab.append((t, lam[:]))
        k1l, k1d = dl, acc(lam)
        l2 = [lam[i] + dt / 2 * k1l[i] for i in range(3)]
        d2 = [dl[i] + dt / 2 * k1d[i] for i in range(3)]
        k2l, k2d = d2, acc(l2)
        l3 = [lam[i] + dt / 2 * k2l[i] for i in range(3)]
        d3 = [dl[i] + dt / 2 * k2d[i] for i in range(3)]
        k3l, k3d = d3, acc(l3)
        l4 = [lam[i] + dt * k3l[i] for i in range(3)]
        d4 = [dl[i] + dt * k3d[i] for i in range(3)]
        k4l, k4d = d4, acc(l4)
        lam = [lam[i] + dt / 6 * (k1l[i] + 2 * k2l[i] + 2 * k3l[i] + k4l[i]) for i in range(3)]
        dl = [dl[i] + dt / 6 * (k1d[i] + 2 * k2d[i] + 2 * k3d[i] + k4d[i]) for i in range(3)]
        t += dt
        if t > 1:
            dt = min(0.02, dt * 1.002)
    tab.append((t, lam[:]))
    return tab


TAB = cd_table()


def mc_impurities(T_nK, Np, seed, n0, force_scale=1.0):
    mu = 4 * math.pi * HM * A_UM * n0
    kT = KB_F * T_nK * 1e-9 / HBAR * 1e-3                 # 1/ms
    R = [math.sqrt(2 * mu * HM) / w for w in W]
    xi = 1.0 / math.sqrt(2.0 * mu / HM)
    kedge = [C_EXP[i][1] / xi for i in range(3)]
    sig = math.sqrt(kT * HM)                               # um/ms
    beta = mu / kT
    r_ = random.Random(seed)
    ks = []
    worst = 0.0
    for _ in range(Np):
        while True:   # density: uniform inside TF ellipsoid, Boltzmann halo exp(-(V-mu)/kT) outside
            u = [r_.gauss(0, 1) for _ in range(3)]
            nr = math.sqrt(u[0] ** 2 + u[1] ** 2 + u[2] ** 2)
            rr = r_.random() * 4.0
            wt = 1.0 if rr < 1 else math.exp(-beta * (rr * rr - 1))
            if r_.random() < (rr * rr / 16.0) * wt:
                break
        x = [R[i] * u[i] / nr * rr for i in range(3)]
        v = [r_.gauss(0, sig) for _ in range(3)]
        v0 = v[:]

        def force(x, l):
            L = l[0] * l[1] * l[2]
            s = (x[0] / (l[0] * R[0])) ** 2 + (x[1] / (l[1] * R[1])) ** 2 + (x[2] / (l[2] * R[2])) ** 2
            if s >= 1:
                return [0.0, 0.0, 0.0]
            return [force_scale * W[i] ** 2 * x[i] / (l[i] ** 2 * L) for i in range(3)]
        t0, l0 = TAB[0]
        F = force(x, l0)
        for j in range(1, len(TAB)):
            t1, l1 = TAB[j]
            hstep = t1 - t0
            v = [v[i] + 0.5 * hstep * F[i] for i in range(3)]
            x = [x[i] + hstep * v[i] for i in range(3)]
            F = force(x, l1)
            v = [v[i] + 0.5 * hstep * F[i] for i in range(3)]
            t0 = t1
        kk = [vi / HM for vi in v]
        dk = [abs(v[i] - v0[i]) / HM / kedge[i] for i in range(3)]
        worst = max(worst, max(dk))
        ks.append(math.sqrt(kk[0] ** 2 + kk[1] ** 2 + kk[2] ** 2))
    return ks, worst, xi


def binom_upper(c, n, conf=0.99):
    # one-sided Clopper-Pearson upper bound by bisection (floats; numerical)
    if c >= n:
        return 1.0
    lo, hi = c / n, 1.0
    for _ in range(60):
        p = 0.5 * (lo + hi)
        cdf = sum(math.comb(n, j) * p ** j * (1 - p) ** (n - j) for j in range(c + 1))
        if cdf > 1 - conf:
            lo = p
        else:
            hi = p
    return hi


# normalisation-free shape statistics of the data (background-subtracted, Fig. 6)
def shape_stats_data(series):
    bgv = [r for k, r in series if Dc(7) <= k <= Dc(10)]
    bg = sum(bgv) / len(bgv)

    def P(lo, hi):
        return sum(k * k * (r - bg) for k, r in series if Dc(lo) < k < Dc(hi))
    return float(P("2", "3") / P("0.2", "1.0")), float(P("4", "6") / P("2", "3"))


DSTAT = {name: shape_stats_data(sr) for name, sr in FIG6.items()}
for name in DSTAT:
    print("    data %-7s  Q = P[2,3]/P[0.2,1] = %.3f   R = P[4,6]/P[2,3] = %.3f" % ((name,) + DSTAT[name]))
DQ_MAX = max(v[0] for v in DSTAT.values())
DQ_MIN = min(v[0] for v in DSTAT.values())
DR_MIN = min(v[1] for v in DSTAT.values())
check("[DECIMAL]", "data: Q in [0.6, 1.8] and R in [0.09, 0.40] for all four Fig.6 sets",
      all(0.6 < v[0] < 1.8 and 0.09 < v[1] < 0.40 for v in DSTAT.values()), "Q_max=%.3f R_min=%.3f" % (DQ_MAX, DR_MIN))

MC = {}
for T in (1, 25, 50, 75, 100, 150, 200, 300):
    Np = 500
    ks, worst, xi = mc_impurities(T, Np, 1000 + T, N045)
    c01 = sum(1 for q in ks if 0.2 <= q < 1.0)
    c23 = sum(1 for q in ks if 2.0 <= q < 3.0)
    c46 = sum(1 for q in ks if 4.0 <= q < 6.0)
    Q = c23 / max(1, c01)
    pu = binom_upper(c46, c23 + c46)          # 99% upper bound on c46/(c23+c46)
    Ru = pu / (1 - pu) if pu < 1 else float("inf")
    excluded_Q = (Q > 1.2 * DQ_MAX) or (Q < DQ_MIN / 1.2)   # 20% margin for Monte Carlo noise
    excluded_R = Ru < DR_MIN
    MC[T] = dict(worst=worst, Q=Q, Ru=Ru, ex=(excluded_Q or excluded_R))
    why = ("Q" if excluded_Q else "") + ("+" if (excluded_Q and excluded_R) else "") + ("R" if excluded_R else "")
    print("    T=%3d nK: Q=%.3f  R=%.4f (99%% upper %.4f)  max|dk_i|/k_edge,i=%.3f  -> %s"
          % (T, Q, c46 / max(1, c23), Ru, worst, ("excluded by " + why) if MC[T]['ex'] else "NOT excluded"))
check("[NUMERICAL]", "Theorem 3 holds on every simulated trajectory: |dk_i| <= k_edge,i",
      all(MC[T]['worst'] <= 1.0 + 1e-3 for T in MC))
check("[NUMERICAL]", "no impurity temperature 1-300 nK reproduces both data shape statistics Q and R",
      all(MC[T]['ex'] for T in MC))


# =============================================================================================
# S7. Negative controls: each mutation MUST make its check fail
# =============================================================================================
print("\n[S7] negative controls (each mutated claim must FAIL)")
NEG_OK = 0
NEG_TOTAL = 0


def neg(name, mutated_claim_holds):
    global NEG_OK, NEG_TOTAL
    NEG_TOTAL += 1
    if not mutated_claim_holds:
        NEG_OK += 1
        print("NEG-OK  %-78s -> mutated claim fails, as required" % name)
    else:
        print("NEG-BAD %-78s -> mutated claim PASSES (verifier not discriminating)" % name)


rng = random.Random(7)
neg("N1 Castin-Dum ODE without 1/Lambda keeps invariant",
    all(invariant_derivative([rand_q() for _ in range(3)], [rand_q() for _ in range(3)],
                             [rand_q() for _ in range(3)], mutate=True) == 0 for _ in range(20)))
neg("N2 invariant constant 3 instead of 2", dn(s_lo) <= 3.0 <= up(s_hi))
neg("N3 eta_3 = pi/2 (2D value) claimed for 3D", E3[0] <= float(PI_HI) / 2 <= E3[1])
neg("N4 wrong polynomial P_3 = 3-3v+2v^2", all(v * (3 - 3 * v + 2 * v * v) == 1 - (1 - v) ** 3
                                             for v in [rand_q() for _ in range(10)]))
E2bad = eta_enclosure(lambda v: 2.0 - 0.9 * v, 2 ** 12)
neg("N5 mis-specified 2D integrand still encloses pi/2", E2bad[0] <= float(PI_LO) / 2 <= E2bad[1])
neg("N6 Fig6 x-calibration decade length 210 pt still gives bin centres",
    all(bins_ok(fig6_series(raw, X0, Dc(210))) for raw in FIG6_RAW.values()))
neg("N7 contact compared without (2pi)^3 still shows excess 150-400",
    all(150 < q / (2 * math.pi) ** 3 < 400 for q in ratios))
neg("N8 a_BB = 1420 a0 (x10) still gives excess 150-400",
    all(150 < q / 100 < 400 for q in ratios))
neg("N9 window count formula 4piA(k2-k1) matches Riemann sum", riemann_check(window_energy_coeff, -2, 2, 6, 400))
ksB, worstB, _ = mc_impurities(100, 60, 4242, N045, force_scale=1.5)
neg("N10 mean-field force x1.5 still obeys kick bound", worstB <= 1.0 + 1e-3)
neg("N11 hot model (T=300 nK) excluded by the tail statistic R alone", MC[300]['Ru'] < DR_MIN)
neg("N12 Bogoliubov '<45% of asymptote' claim moved to k=6 um^-1 (k xi = 2.66)",
    bog_ratio(Fr(XI45 * 6) ** 2)[1] < Fr(45, 100))

print("\n" + "=" * 96)
print("main checks: %d passed, %d failed ; negative controls: %d/%d failed as required"
      % (N_PASS, N_FAIL, NEG_OK, NEG_TOTAL))
ALL_OK = (N_FAIL == 0 and NEG_OK == NEG_TOTAL and NEG_TOTAL >= 8)
print("RESULT: " + ("ALL CHECKS PASSED" if ALL_OK else "VERIFICATION FAILED"))
print("=" * 96)
sys.exit(0 if ALL_OK else 1)
