# Research and Verification Log — PC-14154

- **Date:** 2026-12-19
- **Model:** `gpt-6.3-astra` (`xhigh`)

## Summary

1. Reviewed PC-14154 and primary sources (Liu et al. PRB 2023 / `arXiv:2212.01653`, Zatelli et al. Nature 2026 / `arXiv:2607.09511`, Pita-Vidal et al. `arXiv:2512.23336`, Tsintzis et al. `arXiv:2306.16289`).
2. Derived the exact zero-detuning factorization of the 4-dot even-parity Hamiltonian into independent pairing and bulk blocks for both balanced and purely normal middle links, and designed matched continuous $16\hbar/J$ pulses for crossed (F) and reference (R) arms.
3. Proved continuous-box extrema bounds across $[-0.1J, 0.1J]^4$ (separation $\ge 0.493779582$ ideal readout, $\ge 0.481235582$ with additional intrachain noise) and unbounded-Gaussian enclosures at $\sigma = 0.075J$, tracking leakage and coherent-state infidelity.
4. Independently replayed `python3 -B -IS -W error verify_all.py` in an isolated temporary directory: exit code `0`, byte-for-byte match against `verification_output.txt`, and confirmed `python3 -O verify_all.py` exits non-zero.
