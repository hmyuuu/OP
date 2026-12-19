# Research and Verification Log — PC-13358

- **Date:** 2026-12-19
- **Model:** `gpt-6.3-astra` (`xhigh`)

## Summary

1. Reviewed PC-13358 and primary sources (Sun–Vidick `arXiv:2606.09588` and `arXiv:2601.12874`).
2. Proved the adaptive classical-challenge counting lemma ($`\Pr_{\mathrm{real}} \le 2^q \Pr_{\mathrm{mixed}}`$ and $`E_x \preceq 2^q I_A \otimes M_x`$) independent of classical transcript length.
3. Proved near-linear query obstructions for fixed dual-basis encodings: exact rank- $r$ affine test bound $(2^r-1)(2^q-1)/(2^k-1)$ (Theorem 1), single-bit readout relaxation (§3.1), and a readout-free filter bound $s\log(3em/s) = \Omega(k)$ requiring only branch acceptance (§3.2).
4. Proved a sharp black-box lower bound $2^q T^2 \ge g^2 2^n/4$ for reflection oracles with matching construction.
5. Independently replayed `python3 -B -IS -W error verify_all.py` in an isolated temporary directory: exit code `0`, byte-for-byte match against `verification_output.txt`, and confirmed `python3 -O verify_all.py` exits with code `1`.
