# PC-2584: Coherent control of an Andreev spin qubit in purified planar germanium

- **Problem page:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-2584
- **Status:** Partial result (finite-ramp control theorem for planar Ge Andreev spin Ramsey interferometry, sharp high-frequency transfer and readout-tradeoff bounds, phase-dependent Zeeman calibration criterion, and Ramsey noise thresholds; no physical purified-Ge experiment performed)
- **Verification:** `python3 -B -IS -W error verify_all.py` reproduces `verification_output.txt` byte-for-byte; `python3 -O verify_all.py` exits non-zero as designed.

## Summary of Results

1. **Finite-ramp control theorem ($`0 < F < D`$):** In the single-harmonic odd-doublet model with longitudinal frequency range $D = 4 E_{\mathrm{SO}}/h$, for **every** prescribed monotone phase ramp of finite duration (with time-reversed return), a suitable static effective field yields unit ideal Ramsey contrast at any chosen dwell splitting $`0 < F < D`$, with leading resonator spin separation at least $\lambda^2 (D/2)\sqrt{1 - (F/D)^2}$ ($\ge 10.205\ \mathrm{MHz}$ for the fitted Ge parameters). Three explicit finite-ramp waveforms ($T = 1, 2, 5\ \mathrm{ns}$) achieve certified ideal spin-flip probability $`> 0.999999999`$ (versus $1.17\%$ at the instantaneous-switch field for $T = 5\ \mathrm{ns}$).
2. **Sharp high-frequency transfer obstruction ($`F > D`$):** For $`F > D`$, single-visit spin transfer is sharply bounded by $(D/F)^2$ for arbitrary monotone ramp shapes. At the $11.5\ \mathrm{GHz}$ operating point of the InAs reference experiment, a single phase excursion transfers at most $1.46\%$, requiring at least $13$ excursions for inversion (rising to $27$ when maintaining $\ge 10.2\ \mathrm{MHz}$ resonator separation).
3. **Robustness, noncoplanar calibration, and Ramsey noise thresholds:** Extends the calibration existence guarantee to reproducible vector distortions up to $30\ \mathrm{MHz}$ and phase-dependent Zeeman terms (allowing unequal outward/return durations), and quantifies sharp RMS noise thresholds separating spin coherence from parity loss.

## Files

- `proof.md` — Self-contained proofs, pulse tables, readout/noise analysis, and literature comparison.
- `verify_all.py` — Standalone Python 3 standard-library verifier using exact rational arithmetic and certified error bounds (including a failing half-period negative control).
- `verification_output.txt` — Verbatim stdout from `python3 -B -IS -W error verify_all.py`.
- `sources.md` — Primary literature links.
- `log.md` — Research and verification log.
- `trace/` — Sanitized run summary.
- `SHA256SUMS` — File integrity checksums.
