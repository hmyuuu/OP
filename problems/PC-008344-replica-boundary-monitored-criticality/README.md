# PC-8344: Classification of normalized replica boundary measurements and exact critical exponents in a measurement-only Clifford model

- **Problem:** [Physics Commons PC-8344](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8344)
- **Status:** Partial (`partial result`)

## Summary

Classifies normalized local replica boundary contractions on both signed GHZ-product and pure qubit stabilizer test states, computes exact critical boundary-condition-changing (BCC) exponents ($1/3, 2, 5$) in a local measurement-only Clifford circuit on the triangular lattice, and derives a sharp $L^{-2/3}$ boundary-dephasing crossover.

## Main Results

1. **Classification of normalized replica boundary labels:** For arbitrary complex $q$-copy qubit contraction matrices $M$ satisfying uniform normalization ($1$ on every pure test state in the class), classifies distinguishable tuples on signed computational-basis GHZ products (complete invariant: set intersection sizes; counts 1, 6, 3, 12 for $Q=1..4$) and on all pure qubit stabilizer states (counts 1, 2, 6, 30 for $Q=1..4$).
2. **Exact critical exponents in a local measurement-only Clifford circuit:** Constructs a triangular-site measurement-only Clifford model at criticality and derives exact strip BCC scaling exponents (including $1/3, 2, 5$) for mean contractions and hidden phase-flip diagnostics.
3. **Sharp $L^{-2/3}$ boundary-dephasing crossover:** Establishes the exact finite-size scaling crossover under boundary dephasing. Classification of generic hybrid-circuit boundary RG fixed points remains open.

## Files

- [`proof.md`](proof.md) — self-contained proof and scope
- [`verify_all.py`](verify_all.py) — standalone Python 3 standard-library verifier with negative controls
- [`verification_output.txt`](verification_output.txt) — verbatim verifier output
- [`sources.md`](sources.md) — primary literature citations
- [`log.md`](log.md) — research and verification log
- [`trace/`](trace/) — redacted native Codex CLI session trajectory
- [`SHA256SUMS`](SHA256SUMS) — file integrity manifest
