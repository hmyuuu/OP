#!/usr/bin/env python3
"""Exact checks for the PC-16115 challenge. Standard library only, one thread.

Claim: for m >= 3 qubits and D = 2^m, the state (1-e) I/D + e |W_m><W_m| is not
fully separable whenever e > k/(D+k), with k = sqrt(2m/(m-1)).
The card uses k = sqrt(3) for every m >= 3. The new k is smaller for m >= 4.

Witness, with g = 2/(m(m-1)) and b = sqrt(g):
  H = |0..0><0..0|  -  b * sum_{i != j} |i><j|  +  g * |E2><E2| ,
  |i> = one excitation at site i,  |E2> = sum_{i<j} |ij>.

Numbers x + y*sqrt(g) are stored as pairs of Fractions, so every sign is exact.
"""
import random
import sys
from decimal import Decimal, getcontext
from fractions import Fraction as Fr

getcontext().prec = 50
FAILED = []


def report(name, ok, note=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f": {note}" if note else ""))
    if not ok:
        FAILED.append(name)


def sign(x, y, g):
    """Exact sign of x + y*sqrt(g), g > 0 rational."""
    if x >= 0 and y >= 0:
        return int(x > 0 or y > 0)
    if x <= 0 and y <= 0:
        return -1
    d = x * x - y * y * g
    return (d > 0) - (d < 0) if x > 0 else (d < 0) - (d > 0)


def witness(m, a=Fr(1), bscale=Fr(1), gscale=Fr(1)):
    """Sparse H: {(S,T): (x, y)} for the entry x + y*sqrt(g). S, T are bit masks."""
    g = Fr(2, m * (m - 1))
    H = {(0, 0): (a, Fr(0))}
    one = [1 << i for i in range(m)]
    two = [1 << i | 1 << j for i in range(m) for j in range(i)]
    for s in one:
        for t in one:
            if s != t:
                H[s, t] = (Fr(0), -bscale)
    for s in two:
        for t in two:
            H[s, t] = (g * gscale, Fr(0))
    return g, H


def noisy_value(m, H, eps, support):
    """Tr(H rho), rho = (1-eps) I/D + eps |psi><psi|, psi uniform on `support`."""
    D, n = 2 ** m, len(support)
    out = []
    for c in (0, 1):
        tr = sum(v[c] for (s, t), v in H.items() if s == t)
        ex = sum(H.get((s, t), (0, 0))[c] for s in support for t in support)
        out.append((1 - eps) * tr / D + eps * ex / n)
    return out


def w_support(m):
    return [1 << i for i in range(m)]


def product_value(m, H, z):
    """<phi|H|phi> for phi = prod_i (|0> + z_i |1>), z_i = (re, im) rational."""
    amp = {}

    def amplitude(mask):
        if mask not in amp:
            r = (Fr(1), Fr(0))
            for i in range(m):
                if mask >> i & 1:
                    r = (r[0] * z[i][0] - r[1] * z[i][1], r[0] * z[i][1] + r[1] * z[i][0])
            amp[mask] = r
        return amp[mask]

    x = y = Fr(0)
    for (s, t), (hx, hy) in H.items():
        p, q = amplitude(s), amplitude(t)
        re = p[0] * q[0] + p[1] * q[1]          # imaginary parts cancel, H is symmetric
        x += hx * re
        y += hy * re
    return x, y


def detected(m, eps):
    g, H = witness(m)
    x, y = noisy_value(m, H, eps, w_support(m))
    return sign(x, y, g) < 0


def kappa(m):
    return (Decimal(2 * m) / (m - 1)).sqrt()


def bound(k, m):
    return k / (2 ** m + k)


print("1. The witness is nonnegative on every product vector")
# Coefficient identity: H as a form in conj(z)^S z^T equals
#   1 - b*s + g*|e2|^2,  s = |sum z|^2 - sum |z_i|^2,  and  2*e2 = (sum z)^2 - sum z_i^2.
for m in range(3, 8):
    g, H = witness(m)
    form = {(0, 0): (Fr(1), Fr(0))}
    for i in range(m):
        for j in range(m):
            k = (1 << i, 1 << j)
            x, y = form.get(k, (Fr(0), Fr(0)))
            form[k] = (x, y - 1 + (i == j))      # -b|sum z|^2 + b sum|z_i|^2
    form = {k: v for k, v in form.items() if v != (0, 0)}
    pairs = [1 << i | 1 << j for i in range(m) for j in range(i)]
    for s in pairs:
        for t in pairs:
            form[s, t] = (g, Fr(0))
    square = {}
    for i in range(m):
        for j in range(m):
            k = tuple(sorted((i, j)))
            square[k] = square.get(k, 0) + 1     # (sum z)^2
    for i in range(m):
        square[i, i] -= 1                        # minus sum z_i^2
    twice_e2 = {(j, i): 2 for i in range(m) for j in range(i)}
    ok = form == H and {k: v for k, v in square.items() if v} == twice_e2
    report(f"polynomial identities m={m}", ok)
print("   Then 2|e2| >= s by the triangle inequality. If s <= 0 the form is >= 1.")
print("   If s >= 0 the form is >= 1 - b*s + g*s^2/4 = (1 - b*s/2)^2 >= 0, since b^2 = g.")

rng = random.Random(16115)
low, trials = None, 0
for m in (3, 4, 5):
    g, H = witness(m)
    for _ in range(150):
        z = [(Fr(rng.randint(-30, 30), 12), Fr(rng.randint(-30, 30), 12)) for _ in range(m)]
        x, y = product_value(m, H, z)
        trials += 1
        if sign(x, y, g) < 0:
            low = (m, z)
report("independent matrix evaluation on random product vectors", low is None, f"{trials} exact trials")

print("\n2. Exact threshold of the witness")
for m in range(3, 13):
    g, H = witness(m)
    tx = sum(v[0] for (s, t), v in H.items() if s == t)
    ex = [sum(H[s, t][c] for s in w_support(m) for t in w_support(m) if (s, t) in H) / m for c in (0, 1)]
    k2 = Fr(tx) ** 2 / (ex[1] ** 2 * g)          # k = Tr H / |<W|H|W>|
    ok = tx == 2 and ex[0] == 0 and ex[1] < 0 and k2 == Fr(2 * m, m - 1) and (k2 < 3 if m > 3 else k2 == 3)
    report(f"m={m:2d}", ok, f"k^2 = {k2}; new {bound(kappa(m), m):.7f}, card {bound(Decimal(3).sqrt(), m):.7f}")

print("\n3. States the card leaves undecided, certified as not fully separable")
for m, eps in ((4, Fr(19, 200)), (5, Fr(1, 21)), (6, Fr(6, 250)), (8, Fr(3, 500))):
    below_card = eps * eps * (2 ** m) ** 2 < 3 * (1 - eps) ** 2
    report(f"m={m}, e={eps}", below_card and detected(m, eps), "below the card's bound and Tr(H rho) < 0")

print("\n4. Agreement with published tables")
v4 = bound(kappa(4), 4)
report("Ohst et al. Table 1, W (4 qubits) 0.0926", round(v4, 4) == Decimal("0.0926"), f"{v4:.7f}")
report("Girardin et al. Table II, W4 full sep. 0.093", round(v4, 3) == Decimal("0.093"))
report("card at m=4 differs from both", round(bound(Decimal(3).sqrt(), 4), 3) == Decimal("0.098"),
       f"{bound(Decimal(3).sqrt(), 4):.7f}")
v5 = bound(kappa(5), 5)
report("Ohst et al. W (5 qubits) lower bound 0.046956 is respected", Decimal("0.046956") < v5, f"{v5:.7f}")

print("\n5. Range where this matters, against the accepted solution #8137")


def issue8137(m):
    return 4 * (2 * (Decimal(4).ln() + 3 * m * Decimal(1 + 4 * m).ln())).sqrt() / (Decimal(5) ** m - 1).sqrt()


first = next(m for m in range(4, 200) if issue8137(m) < bound(kappa(m), m))
report("W_m bound is the smaller of the two for 4 <= m <= M", all(issue8137(m) > bound(kappa(m), m) for m in range(4, first)),
       f"M = {first - 1}")

print("\n6. Negative controls (each false claim must be rejected)")


def rejects(name, false_claim):
    report("rejects: " + name, not false_claim)


rejects("detection just below the threshold, m=4, e=0.0925", detected(4, Fr(37, 400)))
rejects("improvement over the card at m=3, e=0.1779", detected(3, Fr(1779, 10000)))
g, H = witness(4)
rejects("detection of the product state |0000>", sign(*noisy_value(4, H, Fr(1), [0]), g) < 0)
rejects("detection of the maximally mixed state", sign(*noisy_value(4, H, Fr(0), [0]), g) < 0)
# Near b*s = 2 (equal z, close to 0.639) the true witness is almost zero,
# so a witness that claims more must go negative there.
z4 = [(Fr(16, 25), Fr(0))] * 4
for name, kw in (("witness with b raised by 5%", {"bscale": Fr(21, 20)}),
                 ("witness with g lowered by 10%", {"gscale": Fr(9, 10)})):
    g, H = witness(4, **kw)
    rejects(name + " is still nonnegative", sign(*product_value(4, H, z4), g) >= 0)
g, H = witness(4)
report("same test vector accepts the true witness", sign(*product_value(4, H, z4), g) >= 0)
rejects("card constant sqrt(3) equals the W_4 threshold", Fr(8, 3) == 3)

print()
if FAILED:
    print("RESULT: FAIL", FAILED)
    sys.exit(1)
print("RESULT: PASS (all checks hold, all negative controls rejected)")
