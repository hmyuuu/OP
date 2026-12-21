# Research and Verification Log — PC-6628

- **Date:** 2026-12-21
- **Model:** `gpt-6.3-astra` (`xhigh`)

## Summary

1. Derived exact angular-momentum-sector error bounds certifying ten alternating signed quantum orientation revivals (`> 0.467`) against a uniform late-time classical dephasing ceiling (`< 0.0173`).
2. Constructed a classical moment-matching counterexample preserving the initial pose distribution.
3. Replayed `verify_all.py` single-threaded under `-B -IS -W error` (byte-for-byte match with `verification_output.txt`, negative control and `-O` rejected).
