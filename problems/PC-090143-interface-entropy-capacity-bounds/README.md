# PC-90143 — Folded-CFT Rate Bound ($2 e^2 \le c_\Sigma k$) and Sharp Classical Holographic Wall Bounds ($`k > e`$) for Conformal-Interface Capacity of Entanglement

**Partial result** for [PC-90143](https://github.com/OpenRSI-Foundation/physics-commons/issues/1783) (Physics Commons).

## Headline result

Writing $e = c_{\mathrm{eff}}$, $k = c_{\mathrm{cap}}$, and $`c_\Sigma = c_L + c_R`$ for the entanglement entropy and capacity of entanglement across a single conformal interface, we prove two rigorous partial results:

1. **Non-replica folded-CFT lower bound:** Under conformal strip excision with standard sewing and finiteness (no replica analytic continuation required), for interacting theories and unequal central charges alike,

```math
2 e^2 \le c_\Sigma k,
```
   also valid with an averaged lower limit in place of $k$ (and saturated at the homogeneous cut). We also exhibit an abstract heat-evolution family saturating this bound with $`k < e`$, clarifying why coarse strip estimates alone cannot prove $k \ge e$.
2. **Strict $`k > e`$ and sharp quantitative bounds for classical Einstein domain walls:** For classical holographic Einstein walls (including asymmetric walls and multi-scalar turning trajectories), we prove strict $`k > e`$. In the symmetric single-scalar case with $B = e/c_{LR}$, $u = B - 1$, $a = \min(u, \pi/2)$,

```math
B - \min\{a + \cos a - 1,\ A_*\} \le \frac{k}{e} < B, \qquad 0.406637418866 < A_* < 0.406637418867 \le \frac{4}{9},
```
   in particular $k/e \ge 2 - \cos u$ for $0 \le u \le \pi/2$, with sharp small- $u$ gap order and sharp large- $u$ additive constant $`A_*`$ in the scalar response problem.

Settling $k \ge e$ for arbitrary unitary conformal interfaces (KST Eq. (4)) remains open.

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, verifies exact symbolic Ricci/Einstein combinations, stable Schur correction, near-transparent tail & Janus identities, spectral recurrence on `225` nodes certifying `406637418866/10^12 < A_* < 406637418867/10^12`, and rejects **3 negative controls**.

## Files

- [`proof.md`](proof.md) — self-contained proof
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`129` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes
