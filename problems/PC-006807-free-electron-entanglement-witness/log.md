# Research and Verification Log — PC-6807

- **Date:** 2026-12-21
- **Model:** `gpt-6.3-astra` (`xhigh`)

## Summary

1. Downloaded and checksum-verified the Figure 2c maps from `doi:10.5281/zenodo.18762359` and audited `arXiv:2201.09183`, `arXiv:2505.03707`, and `arXiv:2604.22974`.
2. Proved conditional quantum vs. separable fit bounds across the coupling interval alongside a minimum `1.38%` mismatch control for all quantum states under the broad model, and derived a sharp prospective two-mode witness with unequal arm strengths and out-of-window outcome accounting.
3. Replayed `verify_all.py` single-threaded under `-B -IS -W error` (byte-for-byte match with `verification_output.txt`, 2 negative controls and `-O` rejected).
