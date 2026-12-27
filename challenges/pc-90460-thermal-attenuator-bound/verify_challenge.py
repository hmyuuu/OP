"""Offline, exact-arithmetic verification of the PC-90460 benchmark comparison."""

from fractions import Fraction as R
from math import isqrt


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def sqrt_exact(x):
    root = R(isqrt(x.numerator), isqrt(x.denominator))
    require(root * root == x, "The discriminant must be a rational square")
    return root


def phi_power(x, m):
    """Return 2**(m phi(x)) for phi(x) = x log2(x), including phi(0) = 0."""
    k = m * x
    require(x >= 0 and k.denominator == 1, "Invalid scaled entropy argument")
    return x ** int(k) if x else R(1)


def g_power(x, m):
    """Return 2**(m g(x)) as a rational number."""
    return phi_power(1 + x, m) / phi_power(x, m)


def ln_bounds(x, terms=24):
    """Bound ln(x) with the atanh series and a geometric tail, for 1 <= x <= 2."""
    require(1 <= x <= 2, "Logarithm outside reduced range")
    z = (x - 1) / (x + 1)
    # Each omitted denominator is at least 2*terms+1.
    partial = 2 * sum(z ** k / k for k in range(1, 2 * terms, 2))
    tail = 2 * z ** (2 * terms + 1) / ((2 * terms + 1) * (1 - z * z))
    return partial, partial + tail


def log_rate(power, m):
    """Enclose log2(power)/m. All operations, including division, are rational."""
    require(power >= 1 and m > 0, "Expected a nonnegative rate")
    exponent = power.numerator.bit_length() - power.denominator.bit_length()
    if power < 2 ** exponent:
        exponent -= 1
    a, b = ln_bounds(power / 2 ** exponent)
    c, d = ln_bounds(R(2))
    return (exponent + a / d) / m, (exponent + b / c) / m


def show(name, bounds):
    """Round outwards on a grid of 10**(-12)."""
    lo, hi = bounds
    scale = 10 ** 12
    left, right = lo * scale // 1, -(-hi * scale // 1)
    require(0 <= lo <= hi and right - left <= 1, "Insufficient precision")
    print(f"{name:<24} [{left // scale}.{left % scale:012d}, "
          f"{right // scale}.{right % scale:012d}]")


def main():
    eta, nu, n = R(9, 10), R(2), R(3)
    v = (1 - eta) * nu
    require(0 < v < eta and nu < eta / (1 - eta), "Wrong thermal-loss branch")
    require(2 * v + 1 - eta == (1 - eta) * (2 * nu + 1), "Noise mismatch")

    # Pirandola, arXiv:2610.08786v2, Table I and Eqs. (10)-(14).
    y = eta * n + v
    length = 1 + n + y
    delta = sqrt_exact(length**2 - 4 * eta * n * (n + 1))
    t = (length - delta) / 2
    u, w = n - t, y - t
    require((t, u, w) == (R(12, 5), R(3, 5), R(1, 2)), "Unexpected parameters")
    finite10 = (phi_power(t, 10) * phi_power(length - t, 10)
                / phi_power(n, 10) / phi_power(y, 10)
                / g_power(u, 10) / g_power(w, 10))
    require(finite10 == R(3**75 * 5**15, 2**6 * 29**29), "Factorization failed")

    # Pirandola, Laurenza, Ottaviani and Banchi (2017), Eqs. (23)-(25).
    plob = 1 / ((1 - eta) * eta**int(nu) * g_power(nu, 1))
    require(plob == R(4000, 2187), "Unexpected PLOB factor")

    # Sharma et al., arXiv:1708.07257v3, Eqs. (6.1) and (11.2)-(11.3).
    a = (delta + (1 - eta) * (n - nu) - 1) / 2
    b = (delta - (1 - eta) * (n - nu) - 1) / 2
    require((a, b) == (u, w), "Entropy arguments disagree")
    lower10 = g_power(y, 10) / g_power(a, 10) / g_power(b, 10)
    eta0 = eta - v
    require(eta >= R(1, 2) and eta0 > 0, "Theorem 46 does not apply")
    second = (1 / eta0 - 1) * y
    require(second == R(87, 70), "Wrong twisted bound argument")
    old70 = g_power(y, 70) / g_power(second, 70)

    # The strict comparison needs only integer powers and cross multiplication.
    require(1 < lower10 < finite10 < 2**7 < plob**10 < 2**9,
            "Lower, finite-energy and PLOB bounds out of order")
    require(2**63 < old70, "Original bound must exceed 9/10")
    lower = log_rate(lower10, 10)
    old = log_rate(old70, 70)
    finite = log_rate(finite10, 10)
    published = log_rate(plob, 1)
    improvement = (old[0] - finite[1], old[1] - finite[0])
    for bounds, displayed in [(lower, "0.298458"), (old, "0.979145")]:
        require(all(abs(x - R(displayed)) < R(1, 2000000) for x in bounds),
                "Card rounding mismatch")
    require(finite[1] < R("0.681967") and improvement[0] > R("0.297178"),
            "Insufficient improvement")

    print(f"PC-90460   eta={eta}   nu={nu}   N_S={n}")
    print(f"v={v}   y={y}   L={length}   sqrt(discriminant)={delta}")
    print(f"t={t}   L-t={length - t}   u={u}   w={w}   eta0={eta0}")
    print("2^(10 F) = 3^75 * 5^15 / (2^6 * 29^29)")
    print(f"2^PLOB = {plob}")
    print("Exact comparison   I_th < F < 7/10 < PLOB < 9/10 < U4")
    print("Outward enclosures in qubits per channel use")
    show("Thermal lower bound", lower)
    show("Card U4", old)
    show("PLOB 2017", published)
    show("Finite-energy F", finite)
    show("U4 minus F", improvement)
    print("PASS   A strictly tighter upper bound predates PC-90460.")


if __name__ == "__main__":
    main()
