# Work Log — PC-90134

- **2026-12-19 11:17 UTC:** Read Physics Commons issue `#1684` (PC-90134), Barber–Pirandola (`arXiv:2609.27792v2`), and PLOB (`arXiv:1510.08863v9`).
- **2026-12-19 11:25 UTC:** Designed the local-filter + four-pair Bell-label distillation protocol recovering failed first parity checks, beating `#1684`'s `0.00303042` calibration, Barber–Pirandola Fig. 2 (`0.00554`), and all 12 $n = 1$ entries of Table I.
- **2026-12-19 11:33 UTC:** Proved the uniform high-loss quadratic vs. linear limitation for unfiltered two-Fock protocols (with matching quadratic construction), the `1,700`-interval near-threshold exponent $\gamma \approx 3.826378$, and uniform small-noise convergence to PLOB.
- **2026-12-19 11:40 UTC:** Built and ran standalone exact-integer-interval stdlib verifier `verify_all.py` (13 rate enclosures, 1,700 tail intervals, 2 negative controls rejected).
- **2026-12-19 11:41 UTC:** Isolated `/tmp` replay passed byte-identical (`python3 -B -IS -W error verify_all.py`), GFM math rendering verified (`485/485` blocks, 0 errors), trace exported (`258` sanitized records), checksums sealed.
