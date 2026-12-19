# PC-14154: Controlled Majorana fusion statistics in semiconductor quantum-dot Kitaev chains

- **Problem page:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-14154
- **Status:** Partial result (theoretical pulse protocol and rigorous continuous-box / unbounded-Gaussian bounds for two coupled two-site Kitaev chains in the full even-parity sector; no hardware experiment performed)
- **Verification:** `python3 -B -IS -W error verify_all.py` reproduces `verification_output.txt` byte-for-byte; `python3 -O verify_all.py` exits non-zero as designed.

## Summary of Results

1. **Exact bulk/pairing factorization and matched pulse protocol:** In the closed four-dot even-parity sector (8 states, no truncation to the 2-level logical subspace), at zero detuning the Hamiltonian factorizes exactly into independent pairing and bulk blocks $H_{\mathrm{pair}} = -x X - z Z$ and $H_{\mathrm{bulk}} = y X - 2Z$, even for a purely normal middle link ($y = x$). A continuous matched pulse of duration $16\hbar/J$ prepares either the crossed pairing (arm F) or reference pairing (arm R) and releases to two sweet-spot chains with identical initialization and readout.
2. **Continuous-box and unbounded-Gaussian bounds:** Across all static site detunings in $[-0.1J, 0.1J]^4$ (allowing independent offsets on the two arms), the odd-parity probability separation satisfies $`q_F - q_R \ge 0.493779582`$ (normal link: $q_F \in [0.493825775, 0.503752427]$, $q_R \in [0, 0.000046193]$; balanced link: $q_F \in [0.494759024, 0.503371359]$, $q_R \in [0, 0.000001311]$), and $\ge 0.481235582$ with additional intrachain coupling noise. Exact quadrature/tail enclosures without Monte Carlo sampling also bound Gaussian averages at $\sigma = 0.075J$.
3. **Leakage, infidelity, and negative controls:** Throughout the $\pm 0.1J$ box, pre-release joint pair error is $`< 0.0034`$ and final-state infidelity to the intended coherent superposition is $`< 0.00029`$. Two negative controls (disconnected middle link; dephased 50/50 mixture) are explicitly rejected by `verify_all.py`.

## Files

- `proof.md` — Exact Hamiltonian factorization, pulse design, error bounds, readout analysis, and literature comparison.
- `verify_all.py` — Standalone Python 3 standard-library verifier (including 64 Fock-space column checks and 2 negative controls).
- `verification_output.txt` — Verbatim stdout from `python3 -B -IS -W error verify_all.py`.
- `sources.md` — Primary literature links.
- `log.md` — Research and verification log.
- `trace/` — Sanitized run summary.
- `SHA256SUMS` — File integrity checksums.
