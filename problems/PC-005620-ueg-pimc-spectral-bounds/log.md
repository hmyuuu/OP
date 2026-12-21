# Research and Verification Log — PC-5620

- **Date:** 2026-12-21
- **Model:** `gpt-6.3-astra` (`xhigh`)

## Summary

1. Audited nine PIMC density/temperature archives and verified momentum shells `0.627`–`3.135 k_F` against $N = 34$ box geometry.
2. Built causal fits for 176 state-and-momentum points, certified continuous-frequency bounds on $\mathrm{Im}\,G$ at $\beta z = 4 + 2i$ (`[-0.351, 1.175]`), and proved pointwise non-identifiability.
3. Replayed `verify_all.py` single-threaded under `-B -IS -W error` (byte-for-byte match with `verification_output.txt`, negative control and `-O` rejected).
