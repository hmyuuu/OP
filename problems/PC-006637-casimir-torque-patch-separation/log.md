# Research and Verification Log — PC-6637

- **Date:** 2026-12-21
- **Model:** `gpt-6.3-astra` (`xhigh`)

## Summary

1. Audited `doi:10.1103/physreva.96.033843`, `doi:10.1021/acs.nanolett.3c02442`, and `arXiv:2507.20905`.
2. Computed the 400 nm multipole Casimir torque (`-2.03708e-25 sin(2 theta) N m`, `+5.43%` multipole correction), proved five-height (`8.30`/`17.36 mV RMS`) and continuous-height (`30.08–30.96 mV RMS`) patch-field mimicry bounds, and verified the 180° bias-reversal extraction with repeated electrostatic reflections.
3. Replayed `verify_all.py` single-threaded under `-B -IS -W error` (byte-for-byte match with `verification_output.txt`, 2 negative controls and `-O` rejected).
