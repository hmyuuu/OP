# Research and Verification Log — PC-7320

- **Date:** 2026-12-21
- **Model:** `gpt-6.3-astra` (`xhigh`)

## Summary

1. Audited `arXiv:1701.05410`, `arXiv:1703.09346`, `doi:10.1103/hdh6-r1gy`, `arXiv:2106.14858`, and `doi:10.1038/s42254-021-00335-0`.
2. Certified the 5 nm cobalt conservative bias window (`145.624–507.916 µT`), zero-gas Gilbert growth rate (`0.00277667–0.00277668 s^-1`), nonlinear confinement through 319 axial periods, and 69% residual-spin threshold.
3. Replayed `verify_all.py` single-threaded under `-B -IS -W error` (byte-for-byte match with `verification_output.txt`, negative controls and `-O` rejected).
