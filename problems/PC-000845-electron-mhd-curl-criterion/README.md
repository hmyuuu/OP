# PC-845 — Curl-of-Current Besov Continuation Criterion and Restricted Large-Data Global Regularity for 3D Resistive Electron-MHD

**Partial result** for [PC-845](https://github.com/OpenRSI-Foundation/physics-commons/issues/14) (Physics Commons).

## Headline result

For the 3D resistive electron-MHD equation $B_t + \mathrm{curl}(J \times B) = \eta \Delta B$, $`J = \mathrm{curl}\,B`$, $`\mathrm{div}\,B = 0`$ on $\Omega = \mathbb{R}^3$ or $\mathbb{T}^3$ ($`\eta > 0`$):

1. **Curl-of-current continuation criterion (Theorem 1, Eq. (1)):** A smooth solution on $[0, T)$ continues smoothly past $T$ whenever

```math
   \int_0^T d(t)\,dt < \infty, \qquad d(t) = \sup_{j \in \mathbb{Z}} 2^{2j}\|P_j B(t)\|_\infty \asymp \|\mathrm{curl}\,J(t)\|_{\dot B^0_{\infty,\infty}},
```
   and in particular whenever $`\int_0^T \|\mathrm{curl}\,J(t)\|_\infty\,dt < \infty`$ (yielding both $`\int_0^T \|\nabla^2 B\|_\infty\,dt < \infty`$ and a uniform $H^4$ bound). This settles the E-MHD question posed in Remark 3 of Dai and Oh (`arXiv:2407.04314v2`, `doi:10.1007/s00021-026-01066-x`) and the second partial target in `#14`, closing the gap from $`\|\nabla J\|_\infty`$ to $`\|\mathrm{curl}\,J\|_{\dot B^0_{\infty,\infty}}`$ via a moving spatial radius tracked by local fourth-derivative energy and Ohmic dissipation (with a static obstruction in §6 showing why pointwise comparison fails).
2. **Restricted large-data global regularity (Theorems 2–3, §§7–8):**
   - **2½D data (Theorem 2):** Global regularity for a restricted class of $2\frac{1}{2}$-dimensional data allowing arbitrarily large vertical amplitude and arbitrarily large initial vertical current norm.
   - **Slowly varying 3D data (Theorem 3):** Global Schwartz-data solutions on $\mathbb{R}^3$ built from planar profiles varying sufficiently slowly in the third direction, with small 3D perturbations ($O(\sqrt{\varepsilon})$ residual in $H^4$).

**What remains open:** Unconditional global regularity versus finite-time singularity for general smooth data (including general axisymmetric and $2\frac{1}{2}$-D data), as well as the coupled fluid equation and zero resistivity.

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, verifies exact symbolic identities for all 15 fourth partials, commutator orders, weighted interpolation and $M^5$ threshold algebra, flux divergence / slow-residual scaling, and rejects 3 negative controls.

## Files

- [`proof.md`](proof.md) — self-contained proof (§§1–8)
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`150` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes
