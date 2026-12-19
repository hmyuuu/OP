# PC-90338 — Moving-Level Mean Limits, $O_{\Pr}(\log\log K)$ Maximum Localization, and Cubic-Map Reduction for Random Phase Band Matrices

**Partial result** for [PC-90338](https://github.com/OpenRSI-Foundation/physics-commons/issues/3126) (Physics Commons).

## Headline result

For the random phase band matrix ensemble of `#3126` ($M = W^2$, band width $W$, scaling $s = W^{2/5}$, $K = M/s^3$, $E(z) = 2 + s^{-2}(b + az)$, principal interval count $D(z)$ with $n = \lfloor W^{1/5}\rfloor$):

1. **Moving-level mean limits (Theorem, Eq. (1)):** For every fixed real $z$, $\mathbb{E} N(z) \to e^{-z}$ and $n \mathbb{E} D(z) \to e^{-z}$, achieving $o(1/K)$ precision for the normalized cumulative law at the moving threshold via an arbitrarily high finite-order bandwidth expansion at growing tilt, interpolation across bandwidths to eliminate complex-tilt loss, and local Fourier inversion.
2. **Reduction to Gumbel / single-interval non-clustering (Eq. (2)):** Consequently, the Gumbel maximum law alone for this ensemble at all specified thresholds would imply the full joint Poisson assertion; equivalently, the sole remaining condition is $n\mathbb{E}(D(z)-1)_+ \to 0$ for every fixed $z$, and $\liminf \Pr(N(z)=0) \ge \exp(-e^{-z})$.
3. **Sharpened maximum localization (§§11–14, Eq. (25)):** Improves `#3126`'s $o_{\Pr}(\log K)$ localization in the rescaled coordinate to $`Z_{\max} = O_{\Pr}(\log\log K)`$ with explicit two-sided bounds (including a lower-tail bound via graph resistance estimates).
4. **Finite cubic-map reduction (§15):** Reduces the remaining non-clustering condition (2) to a sufficient inequality on rational integrals of finite cubic maps (distinguishing the proved bounded ratio (27) from the open sharp bound (39)).

**What remains open:** Proving $n\mathbb{E}(D(z)-1)_+ \to 0$ (equivalently excluding clustered extremes within a single interval, or establishing the sharp cubic-map integral inequality (39)).

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, checks exact walk counts, genus-1 and genus-2 core enumerations, inclusion-exclusion at 2,187 lattice displacements, marked-gap polynomials, heat Laurent identity through order 40, bandwidth interpolation, 1,239 ballot convolutions, and rejects 3 negative controls.

## Files

- [`proof.md`](proof.md) — self-contained proof (§§1–15)
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`244` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes
