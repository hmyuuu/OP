#!/usr/bin/env python3
"""PC-1422. A receiver that detects no light can meet the stated comparison.

Offline, standard library, one thread. Unit of length: sigma, the standard
deviation of the Gaussian image intensity. Every verdict uses Fractions.
Floating point appears only in the quadrature cross-check of section 1
and in printed decimals.
"""
from fractions import Fraction as Q
import math

PI2_LO, PI2_HI = Q(98696, 10000), Q(98697, 10000)   # brackets pi^2


def require(ok, what):
    if not ok:
        raise SystemExit("FAIL | " + what)


def must_fail(ok, what):
    if ok:
        raise SystemExit("FAIL | control passed: " + what)
    print("  control rejected:", what)


def info_upper(s):
    """Upper bound on direct-imaging Fisher information per photon.

    p_s(x) = phi(x) exp(-s^2/8) cosh(s x/2), centroid known.
    F = E[(x^2/4) tanh^2(s x/2)] - s^2/16, tanh^2 u <= u^2 and
    E[x^4] = 3 + 3 s^2/2 + s^4/16 give F <= (s^2/16)(E[x^4] - 1).
    """
    return s * s / 16 * (2 + 3 * s * s / 2 + s**4 / 16)


def info_quadrature(s, half=12.0, n=4000):
    """Simpson integral of (d ln p/ds)^2 p, plus the norm and mean score."""
    h, f, norm, mean = 2 * half / n, 0.0, 0.0, 0.0
    for i in range(n + 1):
        x = -half + i * h
        w = (1 if i in (0, n) else 4 if i % 2 else 2) * h / 3
        p = 0.5 * (math.exp(-(x - s / 2)**2 / 2)
                   + math.exp(-(x + s / 2)**2 / 2)) / math.sqrt(2 * math.pi)
        score = x / 2 * math.tanh(s * x / 2) - s / 4
        f, norm, mean = f + w * p * score**2, norm + w * p, mean + w * p * score
    return f, norm, mean


def constant_worst(s1, s2):
    return ((s2 - s1) / 2)**2


def direct_crb_min(n, s2):
    """Smallest 1/(N F) allowed on (0, s2]. info_upper increases with s."""
    return 1 / (n * info_upper(s2))


def bound(n, info, s1, s2, pi2):
    """Bayesian Cramer-Rao bound for the cos^2 prior on [s1, s2]."""
    return 1 / (n * info + 4 * pi2 / (s2 - s1)**2)


def show(x):
    return f"{float(x):.6e}"


def main():
    n = 10**6
    quantum = Q(4, n)                       # 4 sigma^2 / N
    print("PC-1422 | lengths in sigma, N =", n, "incident photons")

    print("1. Direct-imaging information per photon, centroid known")
    for s in (Q(1, 50), Q(1, 20), Q(39, 500), Q(2, 25), Q(1, 5)):
        f, norm, mean = info_quadrature(float(s))
        up = float(info_upper(s))
        require(abs(norm - 1) < 1e-10 and abs(mean) < 1e-10, "density or score")
        require(0.95 * up < f < up, "quadrature against the analytic bound")
        print(f"  s = {float(s):.3f}: quadrature {f:.8e} < bound {up:.8e}")
    f = info_quadrature(0.08)[0]
    must_fail(f <= float(info_upper(Q(2, 25))) / 2, "bound halved")

    print("2. Interval and budget of the registered Lean milestone, [0.02, 0.08]")
    s1, s2 = Q(1, 50), Q(2, 25)
    const, crb = constant_worst(s1, s2), direct_crb_min(n, s2)
    require(const == Q(9, 10000), "constant risk")
    require(const < crb, "constant against locally unbiased direct imaging")
    print("  constant 0.05, zero light: worst MSE =", show(const))
    print("  locally unbiased direct imaging: MSE at every s >=", show(crb))
    print(f"  ratio >= {float(crb / const):.4f}")
    require(const > 10 * quantum, "Lean clause must reject the constant")
    print("  Lean limit 10*(4/N) =", show(10 * quantum), "-> constant rejected there")
    must_fail(constant_worst(Q(1, 50), Q(1, 5)) < direct_crb_min(n, Q(1, 5)),
              "same claim on the wide interval [0.02, 0.2]")

    print("3. Narrower declared interval, [0.078, 0.080]")
    t1, t2 = Q(39, 500), Q(2, 25)
    w = t2 - t1
    const2, clip = constant_worst(t1, t2), w * w
    require(const2 == quantum / 4, "constant is a quarter of 4/N")
    require(clip == quantum, "any clipped estimate is within 4/N")
    require(clip < direct_crb_min(n, t2), "clipped estimate against direct imaging")
    print("  quantum Cramer-Rao value 4/N =", show(quantum))
    print("  constant 0.079: worst MSE =", show(const2), "= 1/4 of it")
    print("  any estimate clipped to the interval, any loss or offset: MSE <=", show(clip))
    print("  locally unbiased direct imaging: MSE at every s >=", show(direct_crb_min(n, t2)))
    must_fail(constant_worst(s1, s2) <= quantum, "quantum claim on [0.02, 0.08]")

    print("4. Proposed worst-case tests")
    accepted = Q(1425, 10**8)               # bound reported in issue 3883
    for a, b in ((s1, s2), (t1, t2)):
        bd = bound(n, info_upper(b), a, b, PI2_HI)      # rounded down
        bq_lo = bound(n, Q(1, 4), a, b, PI2_HI)
        bq_hi = bound(n, Q(1, 4), a, b, PI2_LO)
        c = constant_worst(a, b)
        require(bq_hi < c and bd < c, "constant must fail both tests")
        require(c / bq_hi > PI2_LO, "no-signal ratio exceeds pi^2")
        print(f"  [{float(a):.3f}, {float(b):.3f}]: B_D >= {show(bd)}, B_Q >= {show(bq_lo)},"
              f" constant/B_Q > {float(c / bq_hi):.3f}")
    bd = bound(n, info_upper(s2), s1, s2, PI2_HI)
    bq = bound(n, Q(1, 4), s1, s2, PI2_HI)
    require(accepted < bd and accepted < 4 * bq, "accepted sorter result must pass")
    print("  issue 3883 bound", show(accepted), f"= {float(accepted / bd):.4f} B_D,"
          f" {float(accepted / bq):.4f} B_Q -> passes with tolerance 4")
    must_fail(constant_worst(s1, s2) < bd, "constant under the repaired direct test")
    must_fail(10 * accepted < bd, "sorter bound inflated tenfold")
    print("PASS | the stated comparison admits a receiver with zero transmission")


if __name__ == "__main__":
    main()
