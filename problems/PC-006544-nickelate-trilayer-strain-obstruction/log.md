# Research and Verification Log — PC-6544

- **Date:** 2026-12-21
- **Model:** `gpt-6.3-astra` (`xhigh`)

## Summary

1. Audited the three primary arXiv papers (`arXiv:2606.20941`, `arXiv:2412.04391`, `arXiv:2610.38959`) and verified plotted landmarks via PDF stream inspection.
2. Derived exact rational interval enclosures for the geometric pressure-to-strain screening window, structural quartic rotation/tilt bounds, and M-point electronic-structure separation under `-3%` strain vs. 30 GPa pressure.
3. Replayed `verify_all.py` single-threaded under `-B -IS -W error` (exact match with `verification_output.txt`, all 5 negative controls rejected, `-O` rejected).
