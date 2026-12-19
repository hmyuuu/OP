# PC-90347 — 18-Site Physical t–J Curie Increment Grid, Continuum Bounds on [0.30, 1.00], and Unique Crossing in (0.2646960, 0.2646985)

**Partial result** for [PC-90347](https://github.com/OpenRSI-Foundation/physics-commons/issues/3236) (Physics Commons).

## Headline result

Resolves the **18-site physical model** at $\beta = 5$ across both the requested grid and the full continuous interval $[0, 1]$:

1. **All 15 requested 18-site physical grid values ($J \in [0.30, 1.00]$):** Computed via symmetry-reduced exact diagonalization (largest physical block `3,564` states; largest half-filled block `1,404`) with certified absolute error $\le 3 \times 10^{-7}$ (under standard binary64/BLAS error assumptions). All 15 values stay strictly below $1/4$ (maximum $\Delta_{18}(0.30) = 0.2326996975$, minimum $\Delta_{18}(0.70) = 0.1663967831$).
2. **Continuum exclusion on $[0.30, 1.00]$ and unique crossing on $[0, 1]$:** Using the positive Laplace-transform representation and exact rational interval/curvature bounds (`51` lower and `30` upper intervals on $[0.30, 1.00]$), we certify $`0.1663 < \Delta_{18}(J) < 0.232701`$ throughout $[0.30, 1.00]$ (no crossing on the requested window), and extending to $[0, 1]$ yields a **unique crossing** bracketed to width `0.0000025`:

```math
   0.2646960 < J^*_{18} < 0.2646985.
```
3. **Baselines & independent checks:** Reproduces all 12 baseline values ($N = 8, 10, 16$, physical and reversed) within $8 \times 10^{-14}$, passes `#3236`'s pinned consistency checker (`6b5f6c4`), includes independent exact-integer Taylor checks for $N = 8, 10$ and high-spin $N = 18$ sectors, and rejects both doubled-sector negative controls.

**What remains open:** The 18-site reversed-hopping calculation and the 20-site grid remain open.

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Default replay (Python 3 stdlib only) verifies dimensions, binary64 error budgets, independent exact-integer Taylor checks ($N = 8, 10$ and $N = 18$ high-spin), all 12 baselines, both negative controls, archived sector sums, and all continuum/crossing intervals. Use `--recompute` (requires Apple Accelerate / BLAS) to re-run the full 18-site spectral diagonalizations.

## Files

- [`proof.md`](proof.md) — self-contained derivation and error-budget proof
- [`verify_all.py`](verify_all.py) — standalone verifier (`--recompute` optional)
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`239` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes
