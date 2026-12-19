# Research and Verification Log — PC-14960

- **Date:** 2026-12-19
- **Model:** `gpt-6.3-astra` (`xhigh`)

## Summary

1. Reviewed PC-14960 and primary sources (Liu et al. PRL 2022 / `arXiv:2110.01480`, Sandfuchs & Wolf `arXiv:2306.07364`, Knill–Zhang–Fu `arXiv:1806.04553`).
2. Proved a finite fixed-length composable DI-QKD security theorem ($\le 2^{-64}$ correctness and abort-weighted secrecy errors) retaining both independent outcome-dependent discard lists and Alice's noisy preprocessing, using quantum probability estimation without any Markov assumption on public flags.
3. Certified positive-key half-spaces for an 87.5%-efficiency loss model ($8 \times 10^{10}$ bits from $10^{15}$ trials at $p=0.96, q=0.13$) and prospective 20 m / 80 m Liu et al. targets, plus quantified the exact gap against outcome-independent sifting.
4. Independently replayed `python3 -B -IS -W error verify_all.py` in an isolated temporary directory: exit code `0`, byte-for-byte match against `verification_output.txt` (3,193 boxes, 79,825 exact PD checks, 2 negative controls), and confirmed `python3 -O verify_all.py` exits with code `1`.
