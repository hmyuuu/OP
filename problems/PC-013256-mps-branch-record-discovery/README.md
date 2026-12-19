# PC-13256: Polynomial-time bounded-interval MPS branch record discovery and sampling, imperfect-record stability, and general tensor-network hardness

- **Problem:** [Physics Commons PC-13256](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13256)
- **Status:** Partial (`partial result`)

## Summary

Gives a polynomial-time algorithm to discover a complete common refinement of exact bounded-interval spatial records directly from a 1D MPS and sample branches to TV error $\epsilon$ in time polynomial in $\log(1/\epsilon)$ (without listing branches or knowing local bases), proves quantitative stability for imperfect records, and establishes conditional $\mathrm{NP} \ne \mathrm{RP}$ hardness for general compact tensor networks.

## Main Results

1. **Poly-time MPS record discovery & branch sampling (§§1–3):** Given an explicit 1D MPS, discovers a complete common refinement of all exact bounded-interval records (or certifies none exists) without requiring observables, local bases, or a branch-count bound, and samples branches within TV error $\epsilon$ in time polynomial in $n, D, \log(1/\epsilon)$.
2. **Imperfect-record stability (§§4–5):** Proves quantitative compatibility, orthogonal-decomposition, and coarsened-law bounds without assuming a minimum branch weight, plus full ideal-ensemble recovery (including two-copy records) under a spectral-gap assumption.
3. **General tensor-network hardness:** Proves that extending branch discovery/sampling to arbitrary compact tensor networks is hard under $\mathrm{NP} \ne \mathrm{RP}$, even when all branches are product states. Generic long-time branch persistence remains open.

## Files

- [`proof.md`](proof.md) — self-contained proof and scope
- [`verify_all.py`](verify_all.py) — standalone Python 3 standard-library verifier with negative controls
- [`verification_output.txt`](verification_output.txt) — verbatim verifier output
- [`sources.md`](sources.md) — primary literature citations
- [`log.md`](log.md) — research and verification log
- [`trace/`](trace/) — redacted native Codex CLI session trajectory
- [`SHA256SUMS`](SHA256SUMS) — file integrity manifest
