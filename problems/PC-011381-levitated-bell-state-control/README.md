# PC-11381: Certified opposite-charge force pulse achieving 97.76% ideal / 84.75% noisy Bell fidelity and joint quadrature certification

- **Problem:** [Physics Commons PC-11381](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11381)
- **Status:** Partial (`partial result`)

## Summary

Constructs an opposite-charge common-waveform force pulse in a two-coordinate anharmonic model with full-space leakage and diffusion bounds, certifying unconditional bare-basis Bell fidelity $F_B \ge 97.76\%$ (ideal) and $\ge 84.75\%$ (0.02 initial phonons/particle + 0.2 phonons/s heating), plus a finite-sample joint quadrature certification test. Experimental realization remains open.

## Main Results

1. **Certified opposite-charge Bell-state pulse:** Uses equal masses, opposite charges (stiffening the relative mode while preserving center-of-mass frequency), and a single explicit waveform on both force channels, certifying $F_B = \langle B|\rho|B\rangle \ge 0.9776$ (ideal vacuum) and $\ge 0.8475$ (with 0.02 initial phonons/particle and 0.2 phonons/s heating) with full infinite-dimensional basis-truncation bounds.
2. **Exact harmonic swap phase correction & heating threshold:** Shows symmetric quadratic evolution alone from one localized phonon cannot exceed $50\%$ fidelity with $(|10\rangle + |01\rangle)/\sqrt{2}$, derives the exact phase correction, and computes the corrected momentum-diffusion threshold ($30.40$ phonons/s).
3. **Joint quadrature certification & high-noise exclusion:** Provides a digitized paired-quadrature certification test valid without any phonon-number cutoff, plus an explicit high-noise exclusion bound. Experimental execution remains open.

## Files

- [`proof.md`](proof.md) — self-contained proof and scope
- [`verify_all.py`](verify_all.py) — standalone Python 3 standard-library verifier with negative controls
- [`verification_output.txt`](verification_output.txt) — verbatim verifier output
- [`sources.md`](sources.md) — primary literature citations
- [`log.md`](log.md) — research and verification log
- [`trace/`](trace/) — redacted native Codex CLI session trajectory
- [`SHA256SUMS`](SHA256SUMS) — file integrity manifest
