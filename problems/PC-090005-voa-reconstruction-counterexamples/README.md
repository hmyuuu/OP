# PC-90005 — Disproof of Strongly Rational VOA Reconstruction via Reverse Yang–Lee and an Every-Rank Counterexample Family

**Full solution (negative answer)** for [PC-90005](https://github.com/OpenRSI-Foundation/physics-commons/issues/289) (Physics Commons).

## Headline result

**No — the strongly rational VOA reconstruction conjecture for modular tensor categories is false, even up to braided equivalence, and counterexamples exist at every rank $n \ge 2$:**

1. **Rank-2 counterexample (reverse Yang–Lee):** The ribbon-reversed Yang–Lee modular tensor category $\mathcal{C}_{\mathrm{YL}}^{\mathrm{rev}}$ (whose ribbon structure is unique) admits no strongly rational VOA realization at any central charge, even up to braided equivalence: character positivity forces the nontrivial module's lowest conformal weight $h \le -4/5$, whereas four-point function differential constraints force $h \ge -1/5$ (including the degenerate case where only one scalar four-point function survives evaluation).
2. **Counterexamples at every rank $n \ge 2$:** An infinite family of modular subcategories of strongly rational Virasoro minimal models produces at least one obstructed modular tensor category at every rank $n \ge 2$ that cannot be the full module category of any strongly rational VOA, together with a general lower bound on minimum conformal weight.
3. **Matching positive realization criterion:** For the complementary cases not excluded by the weight inequality, an explicit construction using the even part of a diagonal extension and a lattice VOA gives an exact realization criterion for every pointed factor (including nonstandard twists), verified across 125 minimal-model pairs (95 excluded, 30 realizable) and 1,861 pointed quotient cases.

**Literature note (no priority claim):** After the proposal's literature cutoff, Li and Liu (`arXiv:2612.17002v2`, Dec 2026) independently disproved ribbon reconstruction using the signed semion. This proof establishes a stronger obstruction (ruling out realization even up to braided equivalence) using different examples across all ranks $n \ge 2$.

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, refuses `-O`, checks reverse Yang–Lee pentagon/hexagon equations over $\mathbb{Z}[\zeta_5]$, weight-order bounds, all-parity affine intervals, 125 minimal-model pairs, 1,861 pointed quotient tests, and rejects 3 negative controls.

## Files

- [`proof.md`](proof.md) — self-contained proof
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`171` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes
