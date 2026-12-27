"""Reproduce PC-90194's benchmark offline with the Python 3 standard library.

The integer comparisons are exact. Decimal arithmetic supplies display values.
Optional inputs are public source files described in sources.md.
"""

import argparse
from datetime import date
from decimal import Decimal, localcontext
from hashlib import sha256
import json
from pathlib import Path


PAPER_SHA256 = "d826f8ebe18596419871100e79611868dff2a45a4aa157433c58e6f49a234d82"
FIELD_SHA256 = {
    "statement": "557cff63240ff6871df9ff896ced63954ac72be5a33e40f2e606abbbd5b9622a",
    "best_known": "8244a13667a6804a93d51f87b4a7b2c31d8d0ef3a0ee5e3c690735e7d6ff90a6",
}


def require(condition, message):
    if not condition:
        raise SystemExit("FAIL - " + message)


def check_files(paper, snapshot):
    if paper is not None:
        require(sha256(paper.read_bytes()).hexdigest() == PAPER_SHA256,
                "PDF differs from the pinned preprint")
        print("PASS - pinned preprint SHA-256")
    if snapshot is not None:
        with snapshot.open(encoding="utf-8") as source:
            cards = json.load(source)["problems"]
        matches = [card for card in cards if card["id"] == "PC-090194"]
        require(len(matches) == 1, "expected exactly one PC-090194")
        card = matches[0]
        require((card["checked"], card["status"]) == ("2026-12-17", "open"),
                "listing date or status has changed")
        for field, digest in FIELD_SHA256.items():
            require(sha256(card[field].encode("utf-8")).hexdigest() == digest,
                    field + " has changed since the audit")
        print("PASS - PC-090194 status, check date and both field digests")


def compare_g(a, b, c, d):
    """Sign of g2(a/b) - c/d from exact powers, for positive integers."""
    # 2^(b*g2(a/b)) = (a+b)^(a+b) / (a^a b^b).
    left = (a + b) ** ((a + b) * d)
    right = (a ** a * b ** b) ** d * 2 ** (b * c)
    return (left > right) - (left < right)


def entropy(x):
    """Thermal entropy in nats."""
    if x == 0:
        return Decimal(0)
    return (x + 1) * (x + 1).ln() - x * x.ln()


def inverse_entropy(y):
    lo, hi = Decimal(0), Decimal(1)
    while entropy(hi) < y:
        hi *= 2
    for _ in range(155):
        mid = (lo + hi) / 2
        if entropy(mid) < y:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def check_example():
    # K = 1 and tau = 1/2 give g2(K) = g2(tau/(1-tau)) = 2.
    # The old bound is g2((g2^-1(4)+1)/2) - 2. Since g2 increases,
    # g2(27/5)>4 makes its inner argument strictly smaller than 16/5.
    require(compare_g(1, 1, 2, 1) == 0, "g2(1)")
    require(compare_g(27, 5, 4, 1) > 0, "inverse entropy bracket")
    require(compare_g(16, 5, 10, 3) < 0, "old bound below 4/3")
    require(compare_g(1, 2, 4, 3) > 0, "reported minimum above 4/3")
    print("PASS - exact integers give old bound < 4/3 < g2(1/2) bits per mode")

    with localcontext() as ctx:
        ctx.prec = 60
        n, k, tau, nb = 2, Decimal(1), Decimal("0.5"), Decimal(0)
        ln2 = Decimal(2).ln()
        s = entropy(k)
        old_arg = inverse_entropy(s + entropy(tau / (1 - tau)))
        old = (entropy(tau * old_arg + tau) - entropy(tau / (1 - tau))) / ln2
        # Corollary 1.2 uses per-mode entropy in nats and the signal first.
        reported = entropy(tau * inverse_entropy(s) + (1 - tau) * nb) / ln2
        target = entropy(tau * k) / ln2
        require(abs(reported - target) < Decimal("1e-43"), "specialization")
        print("Example with n = 2, tau = 1/2, K = 1, vacuum environment")
        print(f"Input entropy in bits per mode       {s / ln2:.12f}")
        print(f"De Palma Eq. (33) in bits per mode  {old:.12f}")
        print(f"Corollary 1.2 in bits per mode      {reported:.12f}")
        print(f"Increase in bits per mode           {reported - old:.12f}")
        print(f"Thermal output in bits for n = 2    {n * target:.12f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--paper", type=Path, help="pinned OpenAI paper.pdf")
    parser.add_argument("--snapshot", type=Path, help="commons_founding.json")
    args = parser.parse_args()
    check_files(args.paper, args.snapshot)
    release, checked = date(2026, 10, 6), date(2026, 12, 17)
    require(release < checked, "dates out of order")
    print(f"Recorded release date {release} precedes card check {checked} "
          f"by {(checked - release).days} days.")
    check_example()
    print("PASS - record comparison only. The preprint proof was not reverified.")


if __name__ == "__main__":
    main()
