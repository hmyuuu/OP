# PC-344: Sharp large-amplitude Leggett–Garg bound max K_4 = 2 + 1.97590798/R + O(R^-3), countercheck of 2.5 claim, and finite-resolution obstruction

- **Problem:** [Physics Commons PC-344](https://openrsi.foundation/openrsi-physics/#commons/p/PC-344)
- **Status:** Partial (`partial result`)

## Summary

Establishes the sharp all-times large-amplitude Leggett–Garg bound $\max K_4 = 2 + 1.97590798/R + O(R^{-3})$ ($`R = A_{\mathrm{cl}}/\sigma_0`$), rules out the motivating million-amu prediction of $K_4 = 2.5$ at $R = 8{,}000$ (actual ideal max $\approx 2.000247$), and proves a finite-resolution obstruction plus conditional timing/precision requirements. Experimental realization remains open.

## Main Results

1. **Sharp large-amplitude bound:** Proves across arbitrary timing gaps (including unequal gaps and multi-cycle waits) that $\max K_4 = 2 + 1.97590798/R + O(R^{-3})$ for the ideal harmonic oscillator with fixed-boundary dichotomic readout.
2. **Countercheck of `arXiv:1509.00196`:** At $R = 8{,}000$, the ideal maximum is $\approx 2.000247$, showing the motivating million-amu prediction of $2.5$ is incompatible with its stated dynamics and measurements.
3. **Finite-resolution obstruction & conditional window:** Proves independent Gaussian boundary blur of $0.19$–$`0.20\,\sigma_0`$ suppresses excess below $10^{-38}$, and characterizes the conditional violation window (~42 fs timing gaps, ~16 fm boundary precision) plus inter-cycle heating bounds.

## Files

- [`proof.md`](proof.md) — self-contained proof and scope
- [`verify_all.py`](verify_all.py) — standalone Python 3 standard-library verifier with negative controls
- [`verification_output.txt`](verification_output.txt) — verbatim verifier output
- [`sources.md`](sources.md) — primary literature citations
- [`log.md`](log.md) — research and verification log
- [`trace/`](trace/) — redacted native Codex CLI session trajectory
- [`SHA256SUMS`](SHA256SUMS) — file integrity manifest
