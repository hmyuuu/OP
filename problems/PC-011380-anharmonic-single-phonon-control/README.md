# PC-11380: Certified single-phonon drives achieving 99.9621% ideal fidelity in 7.64 periods and finite-sample quadrature certification

- **Problem:** [Physics Commons PC-11380](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11380)
- **Status:** Partial (`partial result`)

## Summary

Provides two rigorously certified linear-force control drives for single-phonon Fock-state preparation in the continuum anharmonic oscillator with full-space truncation, outer-potential, diffusion, thermal, and calibration error bounds (improving ideal fidelity to 99.9621% in 7.64 periods vs. ~99.5% in 9 periods), plus a finite-sample binned-quadrature certification rule with upper and lower shot-count bounds. Experimental realization remains open.

## Main Results

1. **Certified faster, higher-fidelity single-phonon drives:** Certifies two explicit force drives ($T = 48 \approx 7.64$ shallow-trap periods and $T = 42 \approx 6.68$ periods) with full infinite-dimensional Hilbert-space leakage and outer-potential bounds, proving ideal single-phonon population $p_1 \ge 0.999621308$ in 7.64 periods (improving on the ~99.5% in 9 periods benchmark in `arXiv:2606.10042`).
2. **Thermal, diffusion, and calibration robustness:** Proves both drives retain $`p_1 > 0.60`$ from a thermal input ($\bar{n} = 0.55$) under explicit force-noise diffusion and calibration allowances.
3. **Finite-sample quadrature certification & shot lower bounds:** Gives a binned-quadrature hypothesis test valid against arbitrarily high Fock states (no phonon-number cutoff assumed), together with matching lower bounds on required repetitions at half-efficiency readout.

## Files

- [`proof.md`](proof.md) — self-contained proof and scope
- [`verify_all.py`](verify_all.py) — standalone Python 3 standard-library verifier with negative controls
- [`verification_output.txt`](verification_output.txt) — verbatim verifier output
- [`sources.md`](sources.md) — primary literature citations
- [`log.md`](log.md) — research and verification log
- [`trace/`](trace/) — redacted native Codex CLI session trajectory
- [`SHA256SUMS`](SHA256SUMS) — file integrity manifest
