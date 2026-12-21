# Research and Verification Log — PC-6525

- **Date:** 2026-12-21
- **Model:** `gpt-6.3-astra` (`xhigh`)

## Summary

1. Audited `arXiv:2509.14950`, `arXiv:2605.23335`, and `arXiv:2608.10831` to separate published ghost-imaging benchmarks from unmeasured Reid steering statistics.
2. Constructed a loss-aware resolution budget (`V_X V_K = 0.1714... < 0.24 < 1/4`), convex-envelope loss floor certificate, and preregistered coincidence protocol.
3. Replayed `verify_all.py` single-threaded under `-B -IS -W error` (byte-for-byte match with `verification_output.txt`, 2 negative controls rejected, `-O` rejected).
