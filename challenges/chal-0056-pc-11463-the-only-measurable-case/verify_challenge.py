#!/usr/bin/env python3
"""Independent verifier for the challenge to PC-11463.

Claim: the card's only "measurable" operating point (u = 0.0025, n-doped silicon)
needs a silicon disk with a rim speed near 2.6 km/s. Force balance alone then puts
a MEAN tension of 5.4 GPa on every diameter of the 12 cm disk.

Only the Python standard library is used. All numbers are exact rationals. Pi is a
certified rational interval. Every inequality is decided with exact arithmetic.
Run: python3 -I -B verify_challenge.py
"""
from fractions import Fraction as F
import random
import sys

PASS = FAIL = CONTROLS = 0


def check(name, ok, info=""):
    global PASS, FAIL
    PASS += bool(ok)
    FAIL += not ok
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"\n         {info}" if info else ""))


def control(name, false_claim, info=""):
    """A negative control passes only if the false claim is rejected."""
    global CONTROLS
    CONTROLS += 1
    check(f"control {CONTROLS}: rejected: {name}", not false_claim, info)


# ---------- interval arithmetic for positive intervals ----------
class I:
    def __init__(self, lo, hi=None):
        self.lo, self.hi = F(lo), F(lo if hi is None else hi)
        assert 0 < self.lo <= self.hi

    def __mul__(self, o):
        o = o if isinstance(o, I) else I(o)
        return I(self.lo * o.lo, self.hi * o.hi)
    __rmul__ = __mul__

    def __truediv__(self, o):
        o = o if isinstance(o, I) else I(o)
        return I(self.lo / o.hi, self.hi / o.lo)

    def __rtruediv__(self, o):
        return I(o) / self

    def within(self, a, b):
        return F(a) <= self.lo and self.hi <= F(b)

    def show(self, scale=1, digits=5):
        return f"{float((self.lo + self.hi) / 2 / F(scale)):.{digits}g}"


def arctan_inv(n, terms=30):
    """Enclose arctan(1/n) between two consecutive partial sums."""
    s, out = F(0), []
    for k in range(terms):
        s += F((-1) ** k, (2 * k + 1) * n ** (2 * k + 1))
        out.append(s)
    return min(out[-2:]), max(out[-2:])


a5, a239 = arctan_inv(5), arctan_inv(239)
PI = I(16 * a5[0] - 4 * a239[1], 16 * a5[1] - 4 * a239[0])


# ---------- polynomials in x = r/R, as coefficient lists ----------
def ev(p, x):
    return sum(c * x ** k for k, c in enumerate(p))


def integ(p, a, b):
    return sum(c * (b ** (k + 1) - a ** (k + 1)) / (k + 1) for k, c in enumerate(p))


def hoop(sr):
    """Radial equilibrium of a rotating disk in units of rho*v^2:
    sigma_theta = d(x*sigma_r)/dx + x^2.  No elastic law is used."""
    st = [c * (k + 1) for k, c in enumerate(sr)]
    st += [F(0)] * (3 - len(st))
    st[2] += 1
    return st


# ---------- inputs, as stated by the card and its sources ----------
NM, GPA, MPA = F(1, 10 ** 9), F(10 ** 9), F(10 ** 6)
DIAM = F(12, 100)                # m, card and both papers
FREQ = F(7000)                   # rev/s, card
W_SI = F(35, 10) * 10 ** 14      # rad/s, n-Si plasma frequency (2020 paper)
W_AU = F(137, 100) * 10 ** 16    # rad/s, Au plasma frequency (2020 paper)
U_SI, U_AU = F(25, 10 ** 4), F(64, 10 ** 6)          # card
GAP_MIN, GAP_MAX = 3 * NM, 10 * NM                   # card
WS_SI = F(247, 100) * 10 ** 14   # rad/s, n-Si surface-plasmon frequency (2021 paper)
HU_MEAN, HU_SD, HU_MAX = F(28, 10) * GPA, F(12, 10) * GPA, F(69, 10) * GPA   # Hu 1982
LAPPED_MAX = F(4, 10) * GPA                                                 # Hu 1982
V_ROTOR = F(303)                 # m/s, fastest silicon rotor of Frechette et al. 2000
V_TURBO = F(500)                 # m/s, their figure for conventional turbomachinery

print("A. Geometry and the card's velocity parameter")
check("pi enclosed to better than 1e-40", PI.hi - PI.lo < F(1, 10 ** 40)
      and PI.within(F(314159265358979, 10 ** 14), F(314159265358980, 10 ** 14)))
rho = 8 * F(28085, 1000) * F(166053907, 10 ** 35) / (F(5431020511, 10 ** 19)) ** 3
check("silicon density from the lattice constant is 2329 kg/m^3", abs(rho - 2329) < 1,
      f"8 atoms x 28.085 u / a^3 = {float(rho):.1f}")
v = PI * DIAM * FREQ
check("rim speed at 7000 rev/s is 2639 m/s", v.within(2638, 2640), f"pi*D*f = {v.show()} m/s")
u_si, u_au = v / (GAP_MIN * W_SI), v / (GAP_MIN * W_AU)
check("full rim speed and the smallest gap give the card's u for n-Si",
      u_si.within(F(245, 10 ** 5), F(255, 10 ** 5)), f"u = {u_si.show()} (card 0.0025)")
check("the same speed and gap give the card's u for gold",
      u_au.within(F(635, 10 ** 7), F(645, 10 ** 7)), f"u = {u_au.show()} (card 6.4e-5)")
v_need = (U_SI - F(5, 10 ** 5)) * GAP_MIN * W_SI
check("u = 0.0025 (rounded) needs v > 2570 m/s anywhere in the 3-10 nm gap range",
      v_need > 2570, f"least v = {float(v_need):.1f} m/s, with no use of the rotation rate")

print("\nB. Tension in the spinning disk, from force balance only")
half = integ([F(0), F(0), F(1)], F(0), F(1)) * 2      # int r^2 dr * int_0^pi sin = 2/3
check("half-disk balance: mean tension across a diameter = rho*v^2/3", half / 2 == F(1, 3),
      "centrifugal force (2/3)*rho*w^2*R^3*h over the cut area 2*R*h")
rng, ok, n = random.Random(11463), True, 200
for _ in range(n):                                    # arbitrary internal stress states
    q = [F(rng.randint(-50, 50), rng.randint(1, 20)) for _ in range(6)]
    sr = [(q + [F(0)])[k] - (q[k - 1] if k else 0) for k in range(7)]   # (1-x)*q(x)
    ok &= ev(sr, F(1)) == 0 and integ(hoop(sr), F(0), F(1)) == F(1, 3)
check(f"mean is exactly 1/3 for {n} arbitrary equilibrium stress fields with a free rim", ok,
      "so it does not depend on elasticity, anisotropy or residual stress")
ok = True
for nu in (F(0), F(64, 1000), F(262, 1000), F(28, 100), F(1, 2)):
    sr = [(3 + nu) / 8, F(0), -(3 + nu) / 8]
    ok &= hoop(sr) == [(3 + nu) / 8, F(0), -(1 + 3 * nu) / 8] and integ(hoop(sr), F(0), F(1)) == F(1, 3)
check("the textbook isotropic disk solution obeys the same balance", ok)
ok = all((1 - b ** 3) / (3 * (1 - b)) > F(1, 3) for b in (F(k, 100) for k in range(1, 100)))
check("a free central hole only raises the mean tension", ok)
mean = v * v * rho * F(1, 3)
check("mean tension at 7000 rev/s exceeds 5.4 GPa", mean.lo > F(54, 10) * GPA, f"{mean.show(GPA)} GPa")
centre = v * v * rho * F(3, 8)
check("isotropic centre tension exceeds 6 GPa for every Poisson ratio >= 0", centre.lo > 6 * GPA,
      f"at least {centre.show(GPA)} GPa in all in-plane directions")
mean_u = rho * v_need ** 2 / 3
check("u = 0.0025 alone (rounded down, any stated gap) needs a mean tension above 5.1 GPa",
      mean_u > F(51, 10) * GPA, f"{float(mean_u / GPA):.3f} GPa")

print("\nC. Comparison with measured silicon")
check("the MEAN tension is over 1.9 times Hu's mean strength for polished silicon",
      mean.lo > F(19, 10) * HU_MEAN, f"{mean.show(HU_MEAN, 4)} x 2.8 GPa")
check("it is more than two standard deviations above that mean", mean.lo > HU_MEAN + 2 * HU_SD,
      f"{float((mean.lo - HU_MEAN) / HU_SD):.2f} standard deviations")
check("it is over 13 times the strength of lapped silicon", mean.lo > 13 * LAPPED_MAX,
      f"{mean.show(LAPPED_MAX, 4)} x 0.4 GPa")
r1, r2 = v * v / V_ROTOR ** 2, v * v / V_TURBO ** 2
check("the load is over 75 times that of a 303 m/s silicon rotor", r1.lo > 75, f"{r1.show(1, 4)} x")
check("the load is over 27 times that at 500 m/s", r2.lo > 27, f"{r2.show(1, 4)} x")
u303, u500 = V_ROTOR / (GAP_MIN * W_SI), V_TURBO / (GAP_MIN * W_SI)
check("at 3 nm, 303 m/s gives u < 3e-4 and 500 m/s gives u < 5e-4", u303 < F(3, 10 ** 4) and u500 < F(5, 10 ** 4),
      f"u = {float(u303):.3g} and {float(u500):.3g}")
v2_max = 3 * HU_MEAN / rho
check("a mean tension of 2.8 GPa is already reached below 1900 m/s (u < 0.0019)",
      v2_max < 1900 ** 2 and F(1900) / (GAP_MIN * W_SI) < F(19, 10 ** 4),
      f"v = {float(v2_max) ** .5:.0f} m/s")

print("\nD. The 2021 follow-up does not repair the operating point")
v_wrong = 2 * PI * FREQ * DIAM
check("its '~5300 m/s' uses the diameter in place of the radius", v_wrong.within(5250, 5350),
      f"2*pi*f*D = {v_wrong.show()} m/s; the rim moves at {v.show()} m/s")
gap = F(30) / (F(15, 10 ** 5) * WS_SI)
check("its pair (30 m/s, u = 1.5e-4) needs a gap below 0.9 nm", gap < F(9, 10) * NM,
      f"gap = {float(gap / NM):.3f} nm; the stated range is 3 to 10 nm")
u3, u10 = F(30) / (WS_SI * GAP_MIN), F(30) / (WS_SI * GAP_MAX)
check("at 3 and 10 nm, 30 m/s gives u about 4.0e-5 and 1.2e-5",
      F(40, 10 ** 6) < u3 < F(41, 10 ** 6) and F(12, 10 ** 6) < u10 < F(13, 10 ** 6))
gap_f = I(F(4, 10 ** 4) * WS_SI) / (2 * PI)
check("its level spacing 4e-4 is 15.7 GHz, over 5 times the 2.88 GHz it quotes for the NV",
      gap_f.lo > 5 * F(288, 100) * 10 ** 9 and gap_f.within(F(157, 10) * 10 ** 9, F(158, 10) * 10 ** 9),
      f"{gap_f.show(10 ** 9)} GHz")
t100 = 100 / gap_f
check("its own time scale (N = 100 is 6.36 ns) confirms this reading",
      t100.within(F(6355, 10 ** 12), F(6365, 10 ** 12)), f"{t100.show(NM)} ns")

print("\nE. Negative controls: false claims that must be rejected")
v_rpm = v / 60
u_rpm = v_rpm / (GAP_MIN * W_SI)
control("7000 rev/min also gives u = 0.0025", u_rpm.hi >= F(245, 10 ** 5),
        f"it gives v = {v_rpm.show(1, 4)} m/s, u = {u_rpm.show(1, 3)}")
control("7000 rev/min on n-Si beats the gold case that the card excludes", u_rpm.hi >= U_AU)
control("a wider gap reaches u = 0.0025 at lower speed", U_SI * GAP_MAX * W_SI <= U_SI * GAP_MIN * W_SI,
        f"10 nm needs {float(U_SI * GAP_MAX * W_SI):.0f} m/s")
stress = []
for d in (F(12, 100), F(6, 100), F(42, 10000)):       # same rim speed, other diameters
    omega = 2 * v / d
    stress.append(omega * omega * rho * (d / 2) ** 2 * F(1, 3))
control("a smaller disk at the same rim speed has less tension", any(s.hi < F(54, 10) * GPA for s in stress))
control("the tension is only a peak value and the mean is below 2.8 GPa", mean.lo < HU_MEAN)
control("the 5300 m/s of the follow-up is the rim speed", v.within(5250, 5350))
s303 = rho * V_ROTOR ** 2 / 3
control("this test would also forbid the 303 m/s rotor that really ran", s303 > LAPPED_MAX,
        f"its mean tension is {float(s303 / MPA):.0f} MPa, so the test allows it")
s_rpm = v_rpm * v_rpm * rho * F(1, 3)
control("this test would also forbid the 12 cm disk at 7000 rev/min", s_rpm.hi > LAPPED_MAX,
        f"its mean tension is {s_rpm.show(MPA, 3)} MPa")
bad = hoop([F(3, 8)])                                  # radial stress not zero at the rim
control("the 1/3 result holds without a free rim", integ(bad, F(0), F(1)) == F(1, 3))
control("5.4 GPa exceeds every strength value ever measured on silicon", mean.lo > HU_MAX,
        "Hu's best single value is 6.9 GPa; the challenge does not claim more")

print(f"\nChecks passed: {PASS}/{PASS + FAIL} (including {CONTROLS} negative controls)")
if FAIL:
    print("RESULT: CHALLENGE NOT CONFIRMED")
    sys.exit(1)
print("RESULT: CHALLENGE CONFIRMED")
