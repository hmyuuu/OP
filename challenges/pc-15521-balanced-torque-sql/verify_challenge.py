#!/usr/bin/env python3
"""PC-15521. Offline check of the added torque PSD for two homodyne phases.

All tests use rational arithmetic. Decimals are for display only.
Units set hbar = 1. The symmetrized vacuum PSD is 1/2 per quadrature
with variance integrated against d(angular frequency)/(2*pi).
"""

from fractions import Fraction as F


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def show(x):
    return f"{x}  ({float(x):.9f})"


def verify_phase(q, g2, re_d, im_d, sql, bath):
    """Check the covariance formula against the two vacuum transfer functions."""
    half = F(1, 2)
    d2 = re_d**2 + im_d**2
    # X_out = X, Y_out = Y + G*theta. Read Y_out + q*X_out
    # and divide by G. The torque noise driving the oscillator is G*X.
    s_imp = half * (1 + q**2) / g2
    s_ba = half * g2
    s_cross = half * q
    det = s_imp * s_ba - s_cross**2
    # Input-referred error = D*theta_imp + torque_ba.
    referred = d2 * s_imp
    cross_term = 2 * re_d * s_cross
    diagonal = referred + s_ba
    added = diagonal + cross_term

    # Direct propagation from independent vacuum quadratures:
    # the coefficients of X and Y are (G^2 + q*D)/G and D/G.
    x_psd = half * ((g2 + q * re_d)**2 + (q * im_d)**2) / g2
    y_psd = half * (re_d**2 + im_d**2) / g2
    require(added == x_psd + y_psd, "vacuum propagation disagrees")
    require(det == F(1, 4), "meter does not saturate the uncertainty relation")
    require(referred == s_ba, "input-referred terms are unequal")
    require(0 <= bath < min(referred, s_ba), "bath dominates")
    require(added >= abs(im_d), "dissipative floor violated")
    gain2 = 1 / (1 + q**2)
    require(gain2 > F(99, 100), "squared relative angular gain is too low")

    print(f"q = {q}")
    print(f"  squared relative angular gain = {show(gain2)}")
    print(f"  noise determinant = {det}")
    print(f"  referred imprecision = backaction = {show(s_ba)}")
    print(f"  diagonal sum / SQL = {show(diagonal / sql)}")
    print(f"  cross term / SQL = {show(cross_term / sql)}")
    print(f"  added PSD / SQL = {show(added / sql)}")
    print(f"  direct vacuum propagation / SQL = {show((x_psd + y_psd) / sql)}")
    return referred, s_ba, added


def main():
    # One stable, weakly damped librator. The two runs differ only in phase.
    inertia, omega = F(40100), F(1)
    omega0_sq, damping = F(40499, 40100), F(40, 40100)
    re_d = inertia * (omega0_sq - omega**2)
    im_d = -inertia * damping * omega
    sql = F(401)
    require(re_d**2 + im_d**2 == sql**2, "SQL normalization")
    # At zero bath temperature the independent symmetrized bath PSD
    # remains |Im D|. It is separate from the measurement-added PSD.
    bath = abs(im_d)
    print("PC-15521 | double-sided symmetrized torque power spectra")
    print(f"D = {re_d} - {abs(im_d)}i")
    print(f"SQL = {sql}, independent zero-temperature bath / SQL = {show(bath / sql)}")
    reference = verify_phase(F(0), sql, re_d, im_d, sql, bath)
    require(reference[2] == sql, "uncorrelated benchmark failed")

    q = F(40, 399)
    g2 = sql * F(401, 399)
    print(f"Common G^2 for the two rotated readouts = {g2}")
    low = verify_phase(-q, g2, re_d, im_d, sql, bath)
    high = verify_phase(q, g2, re_d, im_d, sql, bath)
    require(low[:2] == high[:2], "diagonal terms changed")
    require(low[2] < sql < high[2], "expected the two PSDs to straddle the SQL")
    require((high[2] - low[2]) / sql == F(80, 401), "wrong phase contrast")
    print("PASS | identical balanced terms, added PSD below and above the SQL")


if __name__ == "__main__":
    main()
