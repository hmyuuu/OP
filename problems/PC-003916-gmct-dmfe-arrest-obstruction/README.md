# PC-3916: Finite-level arrest scaling, infinite-order diagonal GMCT obstruction, and first nonequilibrium density coefficient

- **Problem:** [Physics Commons PC-3916](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3916)
- **Status:** Partial (`partial result`)

## Summary

Resolves what survives the large-dimensional limit of wavevector-dependent diagonal GMCT: proves both finite closures recover the DMFE arrest-density scaling from level 3 onward, proves their controlled infinite-order resummation yields strictly positive diffusion at every finite rescaled density (ruling out exact DMFE recovery via diagonal GMCT alone), and recovers the first nonequilibrium density coefficient of all three target kernels by retaining off-diagonal pair propagation.

## Main Results

1. **Finite-level arrest scaling:** Proves that both specified finite GMCT closures support a nonzero plateau at the DMFE arrest-density scale $\mu = \rho V_d / d$ from closure level 3 onward.
2. **Infinite-order diagonal GMCT obstruction:** Proves that the controlled infinite-order resummation of wavevector-dependent diagonal GMCT predicts strictly positive diffusion at every finite rescaled density $\mu$ and disagrees with the exact DMFE memory kernel already at equilibrium (explicit smooth-profile check: GMCT $58595/58786$ vs. DMFE $125/77$), proving diagonal GMCT alone cannot recover the exact DMFE.
3. **First nonequilibrium density coefficient:** Retaining full off-diagonal two-particle propagation recovers the exact first nonequilibrium density coefficient of all three target DMFE kernels. The full finite-density nonequilibrium derivation remains open.

## Files

- [`proof.md`](proof.md) — self-contained proof and scope
- [`verify_all.py`](verify_all.py) — standalone Python 3 standard-library verifier with negative controls
- [`verification_output.txt`](verification_output.txt) — verbatim verifier output
- [`sources.md`](sources.md) — primary literature citations
- [`log.md`](log.md) — research and verification log
- [`trace/`](trace/) — redacted native Codex CLI session trajectory
- [`SHA256SUMS`](SHA256SUMS) — file integrity manifest
