# Work log — PC-90399

All timestamps are UTC (2026-12-19).

- **10:36Z–10:39Z:** Read proposal `#1443` and pinned v1.1 checker/frontier `JiachenTu/physics-commons-su2-slice-selective@42238be8`. Verified all 8 reference waveform hashes and checker self-test.
- **10:39Z–10:44Z:** Exploited time symmetry (`N = 512` uniform slices, dyadic integer quantization $A = 2^{24}$) and sequential quadratic programming with adaptive passband/stopband constraint refinement to improve all 8 reference points simultaneously in both duration and energy.
- **10:44Z–10:47Z:** Ran all 8 final JSON waveforms through the official pinned v1.1 checker (all 8 accepted), built standalone stdlib exact-integer continuum verifier `verify_all.py` proving $F_{\mathrm{gate}} \ge 0.997016$ and $F_z \ge 0.995015$ over all continuous boxes with 2 negative controls, and verified clean replay byte-for-byte.
- **10:48Z:** Replayed `verify_all.py` independently in `/tmp` (`-B -IS -W error`, byte-identical), packaged all 8 JSON waveforms with GitHub GFM-safe MathJax, sanitized trajectory (`134` records), and sealed `SHA256SUMS`.
