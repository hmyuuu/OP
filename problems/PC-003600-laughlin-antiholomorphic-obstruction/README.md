# PC-3600: Mixed-chirality isometric quasielectron CFT construction and curvature/decay obstruction for strictly antiholomorphic insertions

- **Problem:** [Physics Commons PC-3600](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3600)
- **Status:** Partial (`partial result`)

## Summary

Constructs a mixed-chirality CFT quasielectron insertion on the continuum sphere (with flat bulk limit) achieving exact charge, electronic analyticity, anyonic braiding monodromy, and asymptotically vanishing residual Berry phase without plasma-screening assumptions, and proves a quantitative obstruction restricting strictly antiholomorphic constructions.

## Main Results

1. **Mixed-chirality sphere construction without plasma screening:** Computes exact finite-flux density and Berry connection from one-particle matrices on the sphere (empty correlator equals the exact Laughlin state), achieving the required charge, electronic analyticity, braid monodromy, and vanishing statistical Berry contribution (direct 4-electron amplitudes agree with the matrix formula to 55 decimal places).
2. **Exact projected disk benchmark:** Evaluates the projected disk Berry phase via exact rational sums (no Monte Carlo), certifying a range bound around 0.96424 turns at 7 electrons and radius $4\ell$.
3. **Obstruction for strictly antiholomorphic states:** Proves both a core-occupation lower bound on the next orbital and a broader mean-density decay obstruction under locally uniform Aharonov–Bohm curvature, showing mixed coordinate dependence cannot be gauged away. Strictly antiholomorphic insertion into the unchanged Laughlin correlator remains open.

## Files

- [`proof.md`](proof.md) — self-contained proof and scope
- [`verify_all.py`](verify_all.py) — standalone Python 3 standard-library verifier with negative controls
- [`verification_output.txt`](verification_output.txt) — verbatim verifier output
- [`sources.md`](sources.md) — primary literature citations
- [`log.md`](log.md) — research and verification log
- [`trace/`](trace/) — redacted native Codex CLI session trajectory
- [`SHA256SUMS`](SHA256SUMS) — file integrity manifest
