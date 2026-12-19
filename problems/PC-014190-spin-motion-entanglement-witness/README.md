# PC-14190: Exact spin-motion entanglement thresholds and phase-sensitive witness succeeding where all second-moment tests fail

- **Problem:** [Physics Commons PC-14190](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14190)
- **Status:** Partial (`partial result`)

## Summary

Derives exact entanglement thresholds for a two-level system coupled by a longitudinal force to a thermally occupied, diffusing center-of-mass oscillator (over arbitrary bounded-speed rotating-frame paths and over static-gradient spin-inversion trains), and constructs a 3-setting local phase-sensitive witness certifying negativity $`> 0.0343`$ where a 4-state separable mixture matches every first and second moment. Experimental realization remains open.

## Main Results

1. **Exact pulse-optimized & spin-inversion entanglement thresholds:** Derives exact separability thresholds for a noisy spin-dependent force model across both unconstrained rotating-frame trajectories and static-gradient spin-inversion trains, showing why naive rate ratios mislead at high thermal occupation.
2. **Phase-sensitive witness beating all second-moment tests:** Constructs a 3-setting local spin-and-quadrature witness certifying entanglement negativity $`> 0.0343`$ at a worked design point even with finite readout blur, and exhibits an explicit 4-state separable mixture that reproduces every first and second moment of spin and motion (ruling out any covariance-only witness).
3. **Readout-noise limit & scope:** Derives the readout-noise threshold where the optimized witness loses signal; joint experimental demonstration on a single apparatus remains open.

## Files

- [`proof.md`](proof.md) — self-contained proof and scope
- [`verify_all.py`](verify_all.py) — standalone Python 3 standard-library verifier with negative controls
- [`verification_output.txt`](verification_output.txt) — verbatim verifier output
- [`sources.md`](sources.md) — primary literature citations
- [`log.md`](log.md) — research and verification log
- [`trace/`](trace/) — redacted native Codex CLI session trajectory
- [`SHA256SUMS`](SHA256SUMS) — file integrity manifest
