#!/usr/bin/env python3
"""Independent verifier for the challenge to PC-1223 (Python 3 standard library only).

Run:  python3 -I -B verify_challenge.py

Card:   PC-1223, excess modulation-proportional ellipticity noise (PVLAS-FE).
Source: Ejlli et al., arXiv:2005.12913v1, the only source listed on the card.

Source model, TeX label eq:SRIN (s = sigma^2, h = eta_0^2):
    S_RIN = N * sqrt((s + h/2)^2 + (h/2)^2) / eta_0
Units: S, N and k in 1/sqrt(Hz). eta_0 and sigma are dimensionless.

Arithmetic: parts A-C use exact fractions; square roots are compared by squaring.
Part D compares base-10 logarithms. Decimal.log10 is correctly rounded, and every
comparison keeps a margin that is far larger than the rounding error.
Part D uses coordinates read from the vector graphics in the arXiv source package.
"""
import hashlib
import sys
from decimal import Decimal, getcontext
from fractions import Fraction as Q

getcontext().prec = 50
passed = failed = rejected = accepted = 0


def section(title):
    print("\n" + title)


def check(ok, text):
    global passed, failed
    passed, failed = passed + bool(ok), failed + (not ok)
    print(("  [PASS] " if ok else "  [FAIL] ") + text)


def control(claim_holds, text):
    """A deliberately false claim. The same tests must reject it."""
    global rejected, accepted
    rejected, accepted = rejected + (not claim_holds), accepted + bool(claim_holds)
    print(("  [REJECTED as required] " if not claim_holds else "  [WRONGLY ACCEPTED] ") + text)


def g(s, h):
    """(S_RIN / N)^2 from the source equation."""
    return ((s + h / 2) ** 2 + (h / 2) ** 2) / h


def excess2(s, h):
    """(S_RIN / linear law)^2, linear law = N * eta_0 / sqrt(2)."""
    return g(s, h) / (h / 2)


# ---------------------------------------------------------------- numbers
N = Q(3, 10 ** 7)                    # measured RIN at 50 kHz (card and source)
K, DK = Q(16, 10 ** 6), Q(3, 10 ** 6)  # k = (1.6 +- 0.3)e-5 (card and source)
S_CARD, S_FIG = Q(1, 10 ** 7), Q(2, 10 ** 7)  # sigma^2: card; source noise-budget figure

STATEMENT = (
    "In heterodyne optical polarimetry (as implemented in the PVLAS-FE apparatus between crossed "
    "polarizers of extinction ratio sigma^2 ~ 10^{-7}), a static or low-frequency optical ellipticity is "
    "detected by beating it against a known carrier ellipticity of amplitude eta_0 oscillating at nu_m "
    "approx 50 kHz produced by a resonant fused-silica photoelastic modulator (PEM) and demodulating the "
    "transmitted intensity. Standard noise modeling predicts a sensitivity degradation at large modulation "
    "depth eta_0 >> sigma^2 proportional to eta_0 times the laser relative intensity noise (RIN) spectral "
    "density at nu_m, measured independently as N_RIN(50 kHz) approx 3 x 10^{-7} / sqrt(Hz). "
    "Experimentally, however, the wide-band ellipticity noise floor exhibits an unexplained linear "
    "contribution S_Psi = k eta_0 with k = (1.6 +- 0.3) x 10^{-5} / sqrt(Hz), about 50 times larger than "
    "laser RIN accounts for. Identify and quantitatively model the physical mechanism (such as an intrinsic "
    "PEM effect) generating this excess modulation-proportional noise.")

print("PC-1223 challenge verifier")
section("0. Card text (live catalogue, read 2026-12-29)")
check(hashlib.sha256(STATEMENT.encode()).hexdigest()
      == "b0d48685a1d523785a8b9ea61f9f15a6e12d7d573f2b0247453adb41ab9289da",
      "embedded statement matches the SHA-256 of the live card statement")
check("sensitivity degradation at large modulation depth eta_0 >> sigma^2 proportional to eta_0" in STATEMENT
      and "about 50 times larger than laser RIN accounts for" in STATEMENT,
      "both disputed clauses are in the statement")

# ---------------------------------------------------------------- A
section("A. Regime: the source model does not grow like eta_0 for eta_0 >> sigma^2")
grid = [Q(a, b) for a, b in ((1, 7), (2, 5), (3, 2), (5, 1), (11, 3))]
check(all(h * g(s, h) == s * s + s * h + h * h / 2 for s in grid for h in grid),
      "identity (S/N)^2 = s^2/h + s + h/2  (degree 2 in s and h; 5 x 5 grid is enough)")
check(all((g(s, b) - g(s, a)) * a * b == (b - a) * (a * b / 2 - s * s)
          for s in grid for a in grid for b in grid),
      "identity g(b) - g(a) = (b - a)(1/2 - s^2/(ab)): S falls while eta_0^4 < 2 sigma^4, then rises")
check(3760 ** 4 < 2 / S_CARD ** 2 < 3761 ** 4,
      "sigma^2 = 1e-7: the minimum is at eta_0 = 2^(1/4) sigma, between 3760 and 3761 times sigma^2")
check(2659 ** 4 < 2 / S_FIG ** 2 < 2660 ** 4,
      "sigma^2 = 2e-7: the minimum is between 2659 and 2660 times sigma^2")
steps = [10, 30, 100, 300, 1000, 3000]
check(all(g(S_CARD, (c2 * S_CARD) ** 2) < g(S_CARD, (c1 * S_CARD) ** 2) for c1, c2 in zip(steps, steps[1:])),
      "the predicted noise falls at every step eta_0/sigma^2 = 10, 30, 100, 300, 1000, 3000")
r = g(S_CARD, (100 * S_CARD) ** 2) / g(S_CARD, (1000 * S_CARD) ** 2)
check(Q(95, 10) ** 2 < r < 10 ** 2,
      "from 100 to 1000 sigma^2 the noise falls by a factor between 9.5 and 10; the card says it rises 10 times")
check(excess2(S_CARD, (100 * S_CARD) ** 2) > 1414 ** 2,
      "at eta_0 = 100 sigma^2 the model is more than 1414 times above the linear law")
check(excess2(S_CARD, (1000 * S_CARD) ** 2) == 221,
      "at eta_0 = 1000 sigma^2 it is sqrt(221) = 14.9 times above the linear law")
check(excess2(S_CARD, 100 * S_CARD) == Q(10202, 10000) < Q(1011, 1000) ** 2,
      "repair: at eta_0 = 10 sigma the linear law holds within 1.1 percent")

# ---------------------------------------------------------------- B
section("B. Total standard noise model with the source parameters")
E, KB = Q(1602176634, 10 ** 28), Q(1380649, 10 ** 29)      # exact SI values
QE, RES, IDARK = Q(7, 10), Q(10 ** 6), Q(25, 10 ** 15)     # A/W, Ohm, A/sqrt(Hz)


def total2(s, h, power, temp):
    shot = 2 * E / (QE * power) * (s + h / 2) / h
    johnson = 4 * KB * temp / RES / ((QE * power) ** 2 * h)
    dark = IDARK ** 2 / ((QE * power) ** 2 * h)
    return shot + johnson + dark + N ** 2 * g(s, h)


for temp in (Q(273), Q(320)):   # the source gives no temperature; bracket it
    P8 = Q(8, 1000)
    a = total2(S_FIG, Q(1), P8, temp) - E / (QE * P8) - N ** 2 * (S_FIG + Q(1, 2))
    eta4 = 2 * a / N ** 2        # S^2 = a/h + const + N^2 h/2, minimum at h^2 = 2a/N^2
    check(Q(103, 10000) ** 4 < eta4 < Q(108, 10000) ** 4,
          "T = %d K: total minimum at eta_0 in (0.0103, 0.0108); the source says about 1e-2" % temp)
    check(eta4 > (50000 * S_FIG) ** 4, "T = %d K: this is more than 50000 sigma^2" % temp)

# ---------------------------------------------------------------- C
section("C. Slope: k = 1.6e-5 and 'about 50 times' do not fit together")
check(all(g(Q(0), h) == h / 2 for h in grid), "large-eta_0 limit: S_RIN = N eta_0 / sqrt(2), not N eta_0")
check(53 < K / N < 54, "k / N is 53.3: 'about 50' divides k by N and omits the factor 1/sqrt(2)")
check(75 ** 2 < K ** 2 / (N ** 2 / 2) < 76 ** 2, "k divided by the slope that laser RIN accounts for is 75.4")
check(61 ** 2 < (K - DK) ** 2 / (N ** 2 / 2), "even k - 1 standard error gives a ratio above 61")
check(Q(113, 10 ** 7) ** 2 < K ** 2 / 2 < Q(114, 10 ** 7) ** 2,
      "a fitted RIN parameter 1.6e-5 means a slope of 1.13e-5; the ratio is then again 53.3")
# Independent demodulation: intensity s + h/2 + (h/2)cos 2x, noise a cos x + b cos 3x.
# cos 2x cos x -> (1/2) cos x ; cos 2x cos 3x -> (1/2) cos x (in-phase parts).
in_a, in_b = Q(1, 2) + Q(1, 2) * Q(1, 2), Q(1, 2) * Q(1, 2)
check(in_a == Q(3, 4) and K ** 2 / (N ** 2 * (in_a ** 2 + in_b ** 2)) > 67 ** 2,
      "coherent demodulation instead (coefficient 3/4, or sqrt(10)/4 with equal noise at 3 nu_m): still above 67")

# ---------------------------------------------------------------- D
section("D. The source's own figures (vector coordinates; unit = 1/10 point)")


def lg(x):
    x = Q(x)
    return (Decimal(x.numerator) / Decimal(x.denominator)).log10()


def axis(v, v0, v1, e0, e1):
    """log10 of a plotted value from its coordinate and two labelled grid lines."""
    v, v0, v1 = Decimal(v), Decimal(v0), Decimal(v1)
    return e0 + (e1 - e0) * (v - v0) / (v1 - v0)


def X1(v): return axis(v, "648.801", "3645", -5, -1)        # file Noise_25_Hz
def Y1(v): return axis(v, "476.199", "1946.2", -9, -5)
def X2(v): return axis(v, "710", "6378.8", -5, -1)          # file Fig5bis
def Y2(v): return axis(v, "568.801", "3970", -12, -4)


TOL = Decimal("0.01")                                        # 2.3 percent in value
A25 = Q(199, 10 ** 9)                                        # fitted constant noise at 25 Hz
half = Q(1, 10) ** 2                                         # h at eta_0 = 0.1

y = Y2("2175.0")                                             # RIN curve at eta_0 = 1e-5
model = (lg(N ** 2 * g(S_FIG, Q(1, 10 ** 10)))) / 2
check(abs(y - model) < TOL, "noise budget, RIN curve at eta_0 = 1e-5: read 6.0e-9, equals the model within 2.3 percent")
check(y - lg(N ** 2 * Q(1, 10 ** 10) / 2) / 2 > lg(2700),
      "there (eta_0 = 50 sigma^2) the plotted RIN noise is more than 2700 times the linear law")
x = X2("3130.0")                                             # lowest point of the RIN curve
check(abs(x - lg(2 * S_FIG ** 2) / 4) < Decimal("0.03") and x > lg(2500 * S_FIG),
      "its lowest point is at eta_0 = 5.1e-4 (model 5.3e-4), more than 2500 sigma^2")

yc = Y1("971.199")                                           # calculated curve at eta_0 = 0.1, 5 mW
calc = lg(total2(S_FIG, half, Q(5, 1000), Q(300))) / 2
check(abs(yc - calc) < TOL, "25 Hz panel, calculated curve at eta_0 = 0.1: read 2.22e-8, equals the model with 1/sqrt(2)")
yf = Y1("1616.2")                                            # authors' fit at eta_0 = 0.1
check(lg(K / 10) - yf > Decimal("0.09"), "authors' fit at eta_0 = 0.1: read 1.27e-6, but the card's k eta_0 alone is 1.6e-6")


def fit2(slope):                                             # slope^2 h + A^2 + calculated remainder
    rest = total2(S_FIG, half, Q(5, 1000), Q(300)) - N ** 2 * g(S_FIG, half)
    return lg(slope ** 2 * half + A25 ** 2 + rest) / 2


check(fit2(Q(121, 10 ** 7)) < yf - Decimal("0.0068") and yf + Decimal("0.0068") < fit2(Q(128, 10 ** 7)),
      "the fit curve has slope between 1.21e-5 and 1.28e-5 (reading error 2.5 units)")
check(lg(K - DK) < lg(Q(121, 10 ** 7)) + lg(2) / 2 and lg(Q(128, 10 ** 7)) + lg(2) / 2 < lg(K + DK),
      "sqrt(2) times that slope lies inside the fitted RIN parameter (1.6 +- 0.3)e-5")
low = [("1081.2", "1602.5"), ("1256.2", "1496.2"), ("1471.2", "1442.5"), ("1836.2", "1345.0"), ("2002.5", "1315.0")]
check(all(Y1(b[1]) < Y1(a[1]) for a, b in zip(low, low[1:])) and X1(low[0][0]) > lg(180 * S_FIG)
      and Y1(low[0][1]) - Y1(low[-1][1]) > lg(5),
      "first five data points, eta_0 = 3.8e-5 (over 180 sigma^2) to 6.4e-4: measured noise falls more than 5 times")
xl, yl, bar_low, bar_top = X1("3415.0"), Y1("1495.0"), Y1("1478.8"), Y1("1508.8")
check(xl + lg(K) > bar_top + Decimal("0.05"),
      "last data point (eta_0 = 0.049): k eta_0 = 7.9e-7 is above the error bar 5.3e-7 to 6.5e-7")
eta_l = Q(10 ** xl)
check(bar_low < lg(K ** 2 / 2 * eta_l ** 2 + A25 ** 2) / 2 < bar_top,
      "with slope 1.6e-5/sqrt(2) and the fitted constant the same point is reproduced: 5.9e-7")

# ---------------------------------------------------------------- controls
section("Negative controls (each false claim must be rejected)")
control(g(S_CARD, (1000 * S_CARD) ** 2) > g(S_CARD, (100 * S_CARD) ** 2),
        "'RIN noise grows from eta_0 = 100 sigma^2 to 1000 sigma^2'")
control(excess2(S_CARD, (1000 * S_CARD) ** 2) < Q(11, 10) ** 2,
        "'the linear law holds within 10 percent at eta_0 = 1000 sigma^2'")
control(g(S_CARD, (100 ** 2) * S_CARD) < g(S_CARD, (10 ** 2) * S_CARD),
        "'the noise still falls from eta_0 = 10 sigma to 100 sigma' (the repaired regime must survive)")
control(g(Q(0), (1000 * S_CARD) ** 2) < g(Q(0), (100 * S_CARD) ** 2),
        "'perfect polarizers (sigma = 0) show the same defect' (the defect must need sigma)")
control(2 / S_CARD ** 2 < 10 ** 4, "'the turnover is within a factor 10 of sigma^2'")
control(K ** 2 / (N ** 2 / 2) < 60 ** 2, "'k is less than 60 times the laser-RIN slope'")
control(abs(yc - lg(N ** 2 * half) / 2) < TOL, "'the calculated curve has slope N, without 1/sqrt(2)'")
control(fit2(K) < yf + Decimal("0.0068"), "'the authors fit curve has slope 1.6e-5'")
control(abs(axis("2175.0", "568.801", "3970", -11, -3) - model) < TOL,
        "'the model also matches if the figure axis is misread by one decade'")
control(hashlib.sha256(STATEMENT.replace("eta_0 >> sigma^2", "eta_0 >> sigma").encode()).hexdigest().startswith("b0d48685"),
        "'the live card already says eta_0 >> sigma'")

print("\nChecks passed: %d, failed: %d. Negative controls rejected: %d, wrongly accepted: %d."
      % (passed, failed, rejected, accepted))
if failed or accepted:
    print("RESULT: CHALLENGE NOT CONFIRMED")
    sys.exit(1)
print("RESULT: CHALLENGE CONFIRMED")
