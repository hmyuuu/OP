# PC-2502: Conditional exclusion of scalar diffusion in published 300 K Bi-2212 loss spectra and operational equilibration-scale protocol

- **Problem:** [Physics Commons PC-2502](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2502)
- **Status:** Partial (`partial result`)

## Summary

Reanalyzes four published 300 K Bi-2212 loss spectra (`arXiv:2411.11164v1`, Extended Data Fig. 1(f)) to conditionally exclude a common scalar diffusion law at 1% precision over ~10 fs–1.185 ps (with instrument broadening and widened interpolation error bounds), and gives a synthetic-verified protocol to separate electronic equilibration from lattice cooling. Direct experimental measurement remains open.

## Main Results

1. **Conditional exclusion on 300 K Bi-2212 surface spectra:** Reproducing all four digitized error bars from the original arXiv raster across the full calibration and linewidth ranges (with widened energy-derivative interpolation bounds), excludes a common scalar diffusion model at $1\%$ precision over $`\approx 10\,\mathrm{fs}`$–$`1.185\,\mathrm{ps}`$ (and across all five tested precision cases, including small absolute error floors).
2. **Operational two-scale protocol:** Gives a time-domain test that allows an arbitrary unknown early response and recovers both equilibration and cooling scales on a synthetic trace while rejecting fast-cooling controls.
3. **Scope:** Exclusion is conditional on the stated calibration and momentum-support assumptions for the measured surface channel; direct measurement of electronic equilibration before lattice cooling remains open.

## Files

- [`proof.md`](proof.md) — self-contained proof and scope
- [`verify_all.py`](verify_all.py) — standalone Python 3 standard-library verifier with negative controls
- [`verification_output.txt`](verification_output.txt) — verbatim verifier output
- [`sources.md`](sources.md) — primary literature citations
- [`log.md`](log.md) — research and verification log
- [`trace/`](trace/) — redacted native Codex CLI session trajectory
- [`SHA256SUMS`](SHA256SUMS) — file integrity manifest
