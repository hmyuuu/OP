# PC-6536: Certified finite-time kicked Ising spin-memory bounds, influence-matrix bond-rank obstruction, and competing spectral models

- **Problem:** [Physics Commons PC-6536](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6536)
- **Status:** Partial (`partial result`)

## Summary

Establishes certified finite-size boundary-error bounds on the disorder- and site-averaged infinite-temperature spin memory $C_L(t)$ of the disordered kicked Ising chain, proves exact influence-matrix bond-dimension lower bounds up to 14 kicks, proves a stationary memory upper bound $`p < 0.7275477`$, and constructs competing positive spectral models matching all 14 lags.

## Main Results

1. **Certified finite-size boundary-error bounds:** Proves explicit finite-size error upper bounds for $C_L(t)$ across open and periodic chains from $t = 14$ kicks (width 11, error $\le 1.58129 \times 10^{-4}$) up to $t = 10{,}000$ kicks (width 4,753, error $\le 5.43795 \times 10^{-4}$).
2. **Exact influence-matrix rank obstruction:** Certifies exact charge-sector pivot ranks of the classical influence matrix, showing that exact influence-matrix representation at 12 to 14 time slices requires bond dimension $\ge 2{,}242$ (distinguishing exact influence-matrix rank from approximate scalar recovery).
3. **Stationary memory bound & competing spectral models:** Proves an upper bound $`p < 0.7275477`$ on any persistent stationary memory weight compatible with the exact 14-kick thermodynamic correlations, and constructs two explicit positive spectral models matching all 14 lags (one localized, one decaying), quantifying what finite-time data can and cannot discriminate. End-to-end quantum advantage and asymptotic localization remain open.

## Files

- [`proof.md`](proof.md) — self-contained proof and scope
- [`verify_all.py`](verify_all.py) — standalone Python 3 standard-library verifier with negative controls
- [`verification_output.txt`](verification_output.txt) — verbatim verifier output
- [`sources.md`](sources.md) — primary literature citations
- [`log.md`](log.md) — research and verification log
- [`trace/`](trace/) — redacted native Codex CLI session trajectory
- [`SHA256SUMS`](SHA256SUMS) — file integrity manifest
