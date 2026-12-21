# Solution Log — PC-90513

- **Date:** 2026-12-21
- **Model:** `gpt-6.3-astra` (`xhigh`)

## Summary

1. Audited PC-90513 and primary literature (`arXiv:2109.06917v1` Aaronson, `arXiv:2301.09218v2` / `10.1007/s00037-025-00277-4` Ambainis–Belovs, `arXiv:1511.08682v3` Aaronson et al., `arXiv:2204.12303v3` Briët–Escudero Gutiérrez).
2. Proved Theorem 1 via squared-Walsh probability decoding on binary hypercubes (exact bounded degree <= 18 with quantum query lower bound Omega(N^(1/27)), generalizing to exact degree O(eps^(-7/2)) with Q = Omega_eps(N^(1 - eps))) and Theorem 2 via a separate quadratic-decoder cubic construction (approximate degree <= 3, exact bounded degree <= 9, and Q = Omega(N^(1/300))).
3. Verified all finite checks (including exhaustive 2^24 binary input off-code range check) and 3 failing negative controls in `verify_all.py` (single-threaded, byte-for-byte reproducible).
