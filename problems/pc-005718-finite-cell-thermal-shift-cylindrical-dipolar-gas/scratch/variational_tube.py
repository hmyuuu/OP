#!/usr/bin/env python3
"""
scratch/variational_tube.py -- PC-5718 revision, NON-RIGOROUS cross-check.

Floating-point, Python stdlib only, single thread, no network.
Referenced by proof.md Sec. 6.4.  The rigorous (interval) certificate for
the two-mode model is in verify_all.py, Section D.  This script adds a
richer axial ansatz (cosine series up to J harmonics) as a cross-check.

Model (proof.md Sec. 6.3): quasi-1D extended Gross-Pitaevskii energy per
particle, Gaussian transverse profile with FIXED width sigma^2 = U * l_perp^2,
dipoles along z (perpendicular to the tube axis x), LHY term with
Q5 ~ 1 + 3 eps_dd^2 / 2.  Units: length r0 = 3 a_dd, energy eps0 = hbar^2/(m r0^2).

Run: python3 -I -B scratch/variational_tube.py
"""
import math

# CODATA 2022 / NIST (same values as verify_all.py)
H = 6.62607015e-34
U_AMU = 1.66053906892e-27
A0 = 5.29177210544e-11
M_DY = 161.9268056 * U_AMU
ADD_A0 = 129.2
R0 = 3 * ADD_A0 * A0
HBAR = H / (2 * math.pi)
OMEGA = 2 * math.pi * 5050.0
L2 = HBAR / (M_DY * OMEGA * R0 ** 2)      # (l_perp / r0)^2
N1 = 300 / 40.0                            # atoms per r0
ADD = 1.0 / 3.0                            # a_dd / r0
A_UNIT = 1.0 / (3 * ADD_A0)                # one Bohr radius in r0
U = 2.25                                   # fixed width sigma^2 / l_perp^2
S2 = U * L2
LAM = 20.0                                 # period (r0); k* = 2 pi / LAM
K = 2 * math.pi / LAM


def eE1(x):
    """e^x E1(x), x > 0, from the integral int_0^inf e^-t/(x+t) dt
    (composite Simpson on [0, 60] with 6000 panels; tail < 1e-26)."""
    n, T = 6000, 60.0
    h = T / n
    s = 0.0
    for i in range(n + 1):
        t = i * h
        w = 1 if i in (0, n) else (4 if i % 2 else 2)
        s += w * math.exp(-t) / (x + t)
    return s * h / 3


QCACHE = {}


def Qf(q):
    if q not in QCACHE:
        QCACHE[q] = q * eE1(q)
    return QCACHE[q]


def Vt(j, a):
    """Quasi-1D Fourier transform of the interaction at wavevector j*K."""
    q = (j * K) ** 2 * S2 / 2
    D = 0.5 if j == 0 else 0.5 - 1.5 * Qf(q)
    return 2.0 / S2 * (a + ADD * D)


def lam_lhy(a):
    eps = ADD / a
    g = 4 * math.pi * a
    gq = 32 / (3 * math.sqrt(math.pi)) * g * a ** 1.5 * (1 + 1.5 * eps ** 2)
    return 4.0 / 25.0 * gq * N1 ** 1.5 / (math.pi * S2) ** 1.5


def chi_inv_rpa(a):
    """RPA chi^-1(k*) of the uniform state = e'(0)/2."""
    return 0.5 * (K * K / 2 + 2 * N1 * Vt(1, a) + 7.5 * lam_lhy(a))


def bisect(f, lo, hi, it=60):
    flo = f(lo)
    for _ in range(it):
        m = 0.5 * (lo + hi)
        if (f(m) < 0) == (flo < 0):
            lo, flo = m, f(m)
        else:
            hi = m
    return 0.5 * (lo + hi)


# ---------------- two-mode ansatz psi = sqrt(n)(cos t + sqrt2 sin t cos kx)
def e2prime(x, a):
    c = math.sqrt(1 - x)
    return (K * K / 2 + 2 * N1 * Vt(1, a) * (1 - 2 * x) + N1 / 2 * x * Vt(2, a)
            + lam_lhy(a) * 3.75 * (2 * (1 - x) ** 2 - x * x) / c)


# ---------------- multi-harmonic ansatz psi = sum_j c_j cos(j k x)
J = 10
MGRID = 96
XS = [LAM * i / MGRID for i in range(MGRID)]
COS = [[math.cos(j * K * x) for x in XS] for j in range(2 * J + 1)]


def energy(c, a):
    psi = [sum(c[j] * COS[j][i] for j in range(J + 1)) for i in range(MGRID)]
    n = [p * p for p in psi]
    sc = N1 / (sum(n) / MGRID)
    n = [v * sc for v in n]
    kin = 0.5 * sum((j * K) ** 2 * c[j] ** 2 / 2 for j in range(1, J + 1)) * sc / N1
    nq = [sum(n[i] * COS[q][i] for i in range(MGRID)) / MGRID for q in range(2 * J + 1)]
    inter = (0.5 * nq[0] ** 2 * Vt(0, a) + sum(nq[q] ** 2 * Vt(q, a) for q in range(1, 2 * J + 1))) / N1
    lhy = lam_lhy(a) * sum((v / N1) ** 2.5 for v in n) / MGRID
    nmax, nmin = max(n), min(n)
    return kin + inter + lhy, 2 * nq[1] / N1, (nmax - nmin) / (nmax + nmin)


def minimize(a, c):
    step = [0.02] * (J + 1)
    e = energy(c, a)[0]
    for _ in range(2000):
        for j in range(1, J + 1):
            for d in (step[j], -step[j]):
                c2 = c[:]
                c2[j] += d
                e2 = energy(c2, a)[0]
                if e2 < e - 1e-16:
                    c, e = c2, e2
                    break
            else:
                step[j] *= 0.5
        if max(step[1:]) < 1e-8:
            break
    return c, energy(c, a)


def contrast_mh(a_a0):
    c0 = [1.0, 0.3] + [0.0] * (J - 1)
    _, (e, c1, cmm) = minimize(a_a0 * A_UNIT, c0)
    return c1, cmm


def main():
    print("(l_perp/r0)^2 = %.6f, U = %.4f, sigma^2/r0^2 = %.4f" % (L2, U, S2))
    print("Q(k*) = %.6f, Q(2k*) = %.6f" % (Qf(K * K * S2 / 2), Qf(4 * K * K * S2 / 2)))
    astar = bisect(lambda aa: chi_inv_rpa(aa * A_UNIT), 20.0, 30.0)
    print("RPA instability a_* = %.4f a0" % astar)
    xc = (1 - math.sqrt(1 - 0.08)) / 2
    a2m = bisect(lambda aa: e2prime(xc, aa * A_UNIT), 20.0, astar)
    print("two-mode: C1 = 0.4 at a = %.4f a0 ; a_* - a = %.4f a0 ; chi_RPA^-1 there = %.3e eps0"
          % (a2m, astar - a2m, chi_inv_rpa(a2m * A_UNIT)))
    print("multi-harmonic (J=%d) scan:" % J)
    for aa in (23.5, 24.0, 24.3, 24.5, 24.7, 24.8, 24.85, 24.95, 25.2):
        c1, cmm = contrast_mh(aa)
        print("  a = %.2f a0 : C1 = %.4f , C_mm = %.4f , chi_RPA^-1 = %+.3e eps0"
              % (aa, c1, cmm, chi_inv_rpa(aa * A_UNIT)))
    a1 = bisect(lambda aa: contrast_mh(aa)[0] - 0.4, 24.0, 24.8, it=18)
    am = bisect(lambda aa: contrast_mh(aa)[1] - 0.4, 24.0, 24.8, it=18)
    print("multi-harmonic: C1 = 0.4 at a = %.3f a0 (a_* - a = %.3f a0); C_mm = 0.4 at a = %.3f a0 (a_* - a = %.3f a0)"
          % (a1, astar - a1, am, astar - am))
    print("mean-field functional depends on (n1D, k*, sigma) only: the same numbers hold for every N at fixed n1D.")


if __name__ == "__main__":
    main()
