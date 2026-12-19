# PC-2237: Sign-definite suppressing vertex bounds for three-mode SrTiO3 and controlled weak-coupling pairing onset shift

- **Problem:** [Physics Commons PC-2237](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2237)
- **Status:** Partial (`partial result`)

## Summary

Proves that the omitted crossed and end-vertex pairing diagrams have strictly suppressing sign for the full three-mode SrTiO₃ interaction (at zero external frequency and all lowest-Matsubara combinations at $`T > 0`$), establishes quantitative finite-temperature lower bounds (lowering the normalized trial-gap Rayleigh quotient by $`> 1.08`$ at $`10^{17}\,\mathrm{cm}^{-3}`$ and $`2\,\mathrm{K}`$), and solves the controlled weak-coupling onset shift (showing $b/d \in (88, 96)$ and $d \to 0$ linearly in $k_F$). The physical self-consistent onset shift remains open.

## Main Results

1. **Suppressing sign & quantitative three-mode bounds:** Proves that the omitted crossed interaction and both end-vertex corrections are pointwise suppressing in the singlet gap kernel at zero external frequency and all four lowest-Matsubara combinations at $`T > 0`$ under causal dressed normal lines and bubble screening. For free lines and dynamical RPA/Lindhard screening at $`10^{17}\,\mathrm{cm}^{-3}`$, the crossed diagram contributes $`< -4.28`$ (static), $`< -3.59`$ at $`2\,\mathrm{K}`$, and lowers a normalized trial-gap Rayleigh quotient by $`> 1.08`$.
2. **Controlled weak-coupling onset shift:** Including the virtual pair iteration and normal-state feedback in the weak-coupling polar limit, proves the two-line vertex extension changes the leading onset logarithm from $1/(g^2 b)$ to $1/(g^2 d)$ with $`0 < d < b`$, where $d$ vanishes linearly in dimensionless $k$ while $b$ approaches a constant; at the GW crossing the corrected eigenvalue approaches $(\sqrt{5} - 1)/2$, and at $`10^{17}\,\mathrm{cm}^{-3}`$ the three-mode ratio satisfies $`88 < b/d < 96`$.
3. **Scope:** The fully self-consistent physical onset shift at finite coupling remains open.

## Files

- [`proof.md`](proof.md) — self-contained proof and scope
- [`verify_all.py`](verify_all.py) — standalone Python 3 standard-library verifier with negative controls
- [`verification_output.txt`](verification_output.txt) — verbatim verifier output
- [`sources.md`](sources.md) — primary literature citations
- [`log.md`](log.md) — research and verification log
- [`trace/`](trace/) — redacted native Codex CLI session trajectory
- [`SHA256SUMS`](SHA256SUMS) — file integrity manifest
