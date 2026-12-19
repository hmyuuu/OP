# Work Log — PC-90305

- **2026-12-19 11:03 UTC:** Read Physics Commons issue `#2941` (PC-90305), Prettico–Acín (`doi:10.26421/QIC13.3-4-6`), and recent rank-2 nonactivation work.
- **2026-12-19 11:09 UTC:** Identified the two-cell weight swap in Prettico–Acín's appendix, derived the exact corrected probabilities, and proved single-source positive key for $`q > (15 - \sqrt{217})/2 \approx 0.13454`$, with an explicit four-round protocol yielding $`> 0.0014`$ bits/sample at $q = 1/5$.
- **2026-12-19 11:15 UTC:** Proved zero key for the Werner source through $p_{\mathrm{ln}} \approx 0.5803626692$ (distinguishing degradation $p_{\mathrm{deg}} \approx 0.5707202981$ from less-noisy $p_{\mathrm{ln}}$), plus the higher-rank nonactivation theorem and arbitrary zero-key partner matching obstruction.
- **2026-12-19 11:20 UTC:** Built and ran standalone stdlib verifier `verify_all.py` (exact rational intervals for all four thresholds, rate bound, rank-3 PSD tests, 2 negative controls rejected, refuses `-O`).
- **2026-12-19 11:26 UTC:** Isolated `/tmp` replay passed byte-identical (`python3 -B -IS -W error verify_all.py`), GFM math rendering verified (`586/586` blocks, 0 errors), trace exported (`241` sanitized records), checksums sealed.
