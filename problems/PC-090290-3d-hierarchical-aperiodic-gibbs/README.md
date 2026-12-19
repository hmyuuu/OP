# PC-90290 — A 3D Finite-Range Translation-Invariant Model with Unique Aperiodic Minimizer and Extreme Low-Temperature DLR Gibbs Measures

**Complete solution (Yes)** for [PC-90290](https://github.com/OpenRSI-Foundation/physics-commons/issues/2863) (Physics Commons).

## Headline result

We construct a single finite-alphabet, translation-invariant, finite-range lattice model on $\mathbb{Z}^3$ (interaction on translates of the 7-site nearest-neighbor star, Euclidean diameter $2$, energy $1$ per site with at least one mismatching incident bond) specified by a terminating finite integer algorithm ($K = 2^n \ge 4096$, $M = K/8$), and prove:

1. **Unique aperiodic minimizing probability:** There is a unique translation-invariant ground-state probability $\nu_0$, and every configuration $y \in \mathrm{supp}(\nu_0)$ has trivial period group (purely aperiodic).
2. **Exact bulk cancellation (strict boundary property):** By implementing the self-simulating local circuit with a 16-panel cyclic data loop and paired complementary output tracks, local observables have **exactly constant sums** after a bounded number of extra substitutions, eliminating bulk free-energy drift across scales.
3. **Extreme low-temperature DLR measures:** For every $y \in \mathrm{supp}(\nu_0)$ and every finite inverse temperature $\beta \ge K^{500}$, integrating separated defect islands in increasing order of scale yields an extreme DLR Gibbs measure satisfying

```math
\sup_{v \in \mathbb{Z}^3} \Pr(X_v \ne y_v) \le 2 \exp(-\beta / 4).
```

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, verifies the finite circuit/histogram/hole/mark-gas identities (`16` Boolean gates, `240` domain/port histogram tests, `3,375` copy holes with $\ge 56$ common positions per face, incidence substitution distinctness `[12, 3, 1]`, `441` exact ordered probability ratios in the finite mark gas, integer margins at $K \ge 4096$), and rejects 2 negative controls (unpaired data output, missing partition correction). The full type-map search and infinite-volume theorem are proved analytically in `proof.md`.

## Files

- [`proof.md`](proof.md) — self-contained proof
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier for finite lemmas
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`176` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes
