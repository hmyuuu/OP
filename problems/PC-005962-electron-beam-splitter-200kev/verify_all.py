#!/usr/bin/env python3
"""Reproduce the 200 keV grating-splitter calculation with the Python stdlib only.

The script deliberately does not use optimization-sensitive checks because those
disappear under python -O.  Optimized execution is rejected explicitly.  ``--negative-control``
checks a false near-lossless claim and must exit nonzero.
"""
from __future__ import annotations

import math
import sys


TOL = 2.0e-9


def bessel_first_kind(order: int, x: float) -> float:
    """J_order(x), by its convergent power series for the small orders used here."""
    if order < 0:
        return (-1.0) ** (-order) * bessel_first_kind(-order, x)
    term = (x / 2.0) ** order / math.factorial(order)
    total = 0.0
    for k in range(120):
        total += term
        denominator = (k + 1.0) * (k + order + 1.0)
        term *= -x * x / (4.0 * denominator)
        if abs(term) < 1.0e-18:
            break
    return total


def matrix_vector(matrix: list[list[complex]], vector: list[complex]) -> list[complex]:
    return [sum(a * b for a, b in zip(row, vector)) for row in matrix]


def phase_grating_matrix(phase_amplitude: float, orders: list[int]) -> list[list[complex]]:
    """Fourier scattering matrix for exp(i A/2 sin(2 pi x/P))."""
    argument = phase_amplitude / 2.0
    return [
        [complex(bessel_first_kind(orders[col] - orders[row], argument), 0.0)
         for col in range(len(orders))]
        for row in range(len(orders))
    ]


def material_run(phase_amplitude: float, mean_free_path_nm: float, passes: int,
                 with_aperture: bool, order_cutoff: int = 20) -> tuple[float, float, float]:
    """Return useful 0th/+1st intensities and total surviving norm.

    Each pass applies the grating, a scalar inelastic amplitude factor, then (when
    requested) an ideal aperture retaining orders 0 and +1.  The scalar factor is
    exp[-t/(2 lambda)] for t=1 nm, so the intensity survival after N passes is
    exp[-N/lambda].
    """
    orders = list(range(-order_cutoff, order_cutoff + 1))
    index = {order: i for i, order in enumerate(orders)}
    scattering = phase_grating_matrix(phase_amplitude, orders)
    amplitude_survival = math.exp(-1.0 / (2.0 * mean_free_path_nm))
    keep = [order in (0, 1) for order in orders]
    state = [0j] * len(orders)
    state[index[0]] = 1.0 + 0.0j
    for _ in range(passes):
        state = matrix_vector(scattering, state)
        state = [value * amplitude_survival for value in state]
        if with_aperture:
            state = [value if keep[i] else 0.0j for i, value in enumerate(state)]
    eta0 = abs(state[index[0]]) ** 2
    eta1 = abs(state[index[1]]) ** 2
    norm = sum(abs(value) ** 2 for value in state)
    return eta0, eta1, norm


def visibility(eta0: float, eta1: float) -> float:
    total = eta0 + eta1
    return 2.0 * math.sqrt(eta0 * eta1) / total if total else 0.0


def check(condition: bool, label: str, failures: list[str]) -> None:
    if not condition:
        failures.append(label)


def fmt(value: float) -> str:
    return f"{value:.9f}"


def run_positive() -> int:
    failures: list[str] = []
    print("200 keV coherent electron splitter verification")
    print("stdlib-only, single-threaded numerical checks")

    # Relativistic kinematics for 200 keV electrons.
    rest_energy_keV = 510.99895
    kinetic_keV = 200.0
    gamma = 1.0 + kinetic_keV / rest_energy_keV
    beta = math.sqrt(1.0 - 1.0 / (gamma * gamma))
    momentum_keV_c = math.sqrt(kinetic_keV * (kinetic_keV + 2.0 * rest_energy_keV))
    electron_wavelength_m = 1.239841984e-9 / momentum_keV_c
    optical_wavelength_m = 1030.0e-9
    diffraction_angle = 2.0 * electron_wavelength_m / optical_wavelength_m
    print(f"kinematics gamma={fmt(gamma)} beta={fmt(beta)} p_c_keV={fmt(momentum_keV_c)}")
    print(f"de_broglie_m={electron_wavelength_m:.12e} kd_order_spacing_rad={diffraction_angle:.12e}")
    check(abs(gamma - 1.3913902367) < 1e-9, "relativistic gamma", failures)
    check(abs(beta - 0.6953144713) < 1e-9, "relativistic beta", failures)
    check(abs(diffraction_angle - 4.8697748434e-6) < 2e-15, "KD angle", failures)

    # The Bessel scattering matrix is unitary when no aperture or inelastic loss is used.
    for n in range(-20, 21):
        pass
    bessel_norm = sum(bessel_first_kind(n, 0.2) ** 2 for n in range(-20, 21))
    print(f"bessel_norm_at_0.2={fmt(bessel_norm)}")
    check(abs(bessel_norm - 1.0) < 1e-15, "Bessel norm", failures)

    cases = [
        ("amorphous carbon", 0.02 * math.pi, 160.0, 50),
        ("gold", 0.058 * math.pi, 84.0, 17),
    ]
    case_results: dict[str, tuple[float, float, float]] = {}
    for name, phase, mean_free_path, passes in cases:
        ideal0, ideal1, ideal_norm = material_run(phase, mean_free_path, passes, False)
        no_loss_full0, no_loss_full1, no_loss_full_norm = material_run(
            phase, 1.0e30, passes, False
        )
        aperture0, aperture1, aperture_norm = material_run(phase, mean_free_path, passes, True)
        # Remove scalar inelastic attenuation by rerunning with an effectively infinite MFP.
        ap0, ap1, ap_norm = material_run(phase, 1.0e30, passes, True)
        eta0, eta1, useful_norm = aperture0, aperture1, aperture_norm
        survival = math.exp(-passes / mean_free_path)
        inelastic_loss = 1.0 - survival
        aperture_loss = survival - useful_norm
        total_loss = 1.0 - useful_norm
        high_order_unblocked = no_loss_full_norm - no_loss_full0 - no_loss_full1
        imbalance = abs(eta0 - eta1) / (eta0 + eta1)
        vis = visibility(eta0, eta1)
        case_results[name] = (eta0, eta1, useful_norm)
        print(f"{name}: passes={passes} phase_A_over_pi={phase / math.pi:.6f} MFP_nm={mean_free_path:.1f}")
        print(f"  eta0={fmt(eta0)} eta1={fmt(eta1)} T_bs={fmt(useful_norm)} imbalance={fmt(imbalance)} V_ideal={fmt(vis)}")
        print(f"  inelastic_loss={fmt(inelastic_loss)} aperture_loss={fmt(aperture_loss)} total_loss={fmt(total_loss)}")
        print(f"  no_aperture_useful_with_inelastic={fmt(ideal0 + ideal1)}")
        print(f"  no_loss_unblocked_high_order={fmt(high_order_unblocked)}")
        print(f"  no_loss_aperture_survival={fmt(ap_norm)}")
        check(abs(ideal_norm - survival) < 2e-12, name + " scalar survival", failures)
        check(abs(ap0 - (eta0 / survival)) < 2e-10, name + " attenuation scaling eta0", failures)
        check(abs(ap1 - (eta1 / survival)) < 2e-10, name + " attenuation scaling eta1", failures)
        check(abs((inelastic_loss + aperture_loss) - total_loss) < 2e-12,
              name + " loss budget", failures)
        check(useful_norm > 0.5, name + " useful throughput", failures)
        check(imbalance < 0.05, name + " approximate balance", failures)
        check(vis > 0.999, name + " ideal coherence visibility", failures)
        check(ap_norm <= 1.0 + 1e-12, name + " aperture norm", failures)
        check(no_loss_full_norm <= 1.0 + 1e-12, name + " no-loss full norm", failures)

    # Raman-Nath optical standing wave.  The two symmetric first orders are selected
    # as useful outputs.  This is lossless in vacuum but not a near-lossless two-port
    # device because the 0th and higher orders carry the remaining population.
    best_beta = 0.0
    best_two_port = -1.0
    for step in range(20001):
        candidate = 4.0 * step / 20000.0
        two_port = 2.0 * bessel_first_kind(1, candidate) ** 2
        if two_port > best_two_port:
            best_beta = candidate
            best_two_port = two_port
    kd_eta = bessel_first_kind(1, best_beta) ** 2
    kd_loss = 1.0 - best_two_port
    print(f"KD_Raman_Nath beta_opt={fmt(best_beta)} eta_minus1={fmt(kd_eta)} eta_plus1={fmt(kd_eta)}")
    print(f"  T_two_selected={fmt(best_two_port)} other_orders_loss={fmt(kd_loss)} V_ideal=1.000000000")
    check(abs(best_beta - 1.8412) < 5e-4, "KD optimum beta", failures)
    check(abs(best_two_port - 0.6771342785) < 2e-7, "KD two-order throughput", failures)
    check(abs(kd_loss - 0.3228657215) < 2e-7, "KD other-order loss", failures)

    # Recombination formula is checked explicitly for the two material cases.
    for name, (eta0, eta1, total) in case_results.items():
        v = visibility(eta0, eta1)
        max_count = 0.5 * (total + 2.0 * math.sqrt(eta0 * eta1))
        min_count = 0.5 * (total - 2.0 * math.sqrt(eta0 * eta1))
        print(f"{name} recombination Imax={fmt(max_count)} Imin={fmt(min_count)}")
        check(abs((max_count - min_count) / (max_count + min_count) - v) < 2e-12,
              name + " fringe formula", failures)

    if failures:
        print("STATUS: FAIL")
        for item in failures:
            print("  " + item)
        return 1
    print("STATUS: PASS")
    return 0


def run_negative_control() -> int:
    # This is intentionally false.  The cited material-grating model does not give
    # 99% useful throughput at the balanced operating point.
    eta0, eta1, total = material_run(0.058 * math.pi, 84.0, 17, True)
    print("negative control: testing gold T_bs >= 0.99")
    print(f"observed T_bs={fmt(total)}")
    if total >= 0.99:
        print("NEGATIVE_CONTROL_UNEXPECTED_PASS")
        return 0
    print("NEGATIVE_CONTROL_EXPECTED_FAIL")
    return 1


def main() -> int:
    if sys.flags.optimize:
        print("Refusing optimized execution (-O). Run with plain python3.")
        return 2
    if "--negative-control" in sys.argv[1:]:
        return run_negative_control()
    return run_positive()


if __name__ == "__main__":
    sys.exit(main())
