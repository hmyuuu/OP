# Work Log — PC-90347

- **2026-12-19 11:03 UTC:** Read Physics Commons issue `#3236` (PC-90347), pinned checker `check.py` (`6b5f6c4`), and baseline tables.
- **2026-12-19 11:12 UTC:** Built translation/reflection/spin-reduced exact diagonalization for $N = 18$ (max physical block `3,564`, max half-filled `1,404`), verified all 12 baselines within $8 \times 10^{-14}$ (catching and fixing a 10-site momentum label sign), and added independent exact-integer Taylor checks for $N = 8, 10$ and high-spin $N = 18$ sectors.
- **2026-12-19 11:25 UTC:** Completed all 15 physical 18-site grid points ($J \in [0.30, 1.00]$, error $\le 3 \times 10^{-7}$), certified $`0.1663 < \Delta_{18}(J) < 0.232701`$ on $[0.30, 1.00]$ (no crossing), and extended to $[0, 1]$ with direct endpoint diagonalizations + curvature bounds locating a unique crossing in $(0.2646960, 0.2646985)$.
- **2026-12-19 11:32 UTC:** Verified against `#3236`'s pinned consistency checker and both doubled-sector negative controls.
- **2026-12-19 11:35 UTC:** Isolated `/tmp` replay passed byte-identical (`python3 -B -IS -W error verify_all.py`), GFM math rendering verified (`353/353` blocks, 0 errors), trace exported (`239` sanitized records), checksums sealed.
