# Research and Verification Log — PC-14700

- **Date:** 2026-12-19
- **Model:** `gpt-6.3-astra` (`xhigh`)

## Summary

1. Reviewed PC-14700, primary sources (Kapourniotis et al. `arXiv:2510.03227`, Ollivier `arXiv:2607.03983`, Fujii & Hayashi `arXiv:1610.05216`), and distinct open issue `#2877` (documented without claiming priority).
2. Constructed a receive-and-measure blind verified delegation protocol using a 1,023-qubit punctured degree-2 Reed–Muller CSS code, randomized $\mathbb{Z}/8$ equatorial angle splitting, a Clifford-only honest server, and graph-state stabilizer verification.
3. Proved the arbitrary-state measurement reduction lemma (conditional on one compromised child's exposed setting and forged bit), composable security ($\le 3\cdot 2^{-\lambda}$ distinguishing advantage), and a positive physical noise threshold $`p_* > 0`$ under the local stochastic compromise model.
4. Independently replayed `python3 -B -IS -W error verify_all.py` in an isolated temporary directory: exit code `0`, byte-for-byte match against `verification_output.txt`, and confirmed `python3 -O verify_all.py` exits with code `1`.
