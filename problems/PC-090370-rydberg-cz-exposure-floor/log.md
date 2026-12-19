# Work log — PC-90370

All timestamps are UTC (2026-12-19).

- **10:36Z–10:42Z:** Read proposal `#3314` (`2.480079` baseline) and `arXiv:2611.07388v2` (`2.931287735220` global benchmark). Reduced the two independent complex controls to fixed-drive polynomial inequalities clocked by accumulated exposure.
- **10:42Z–10:53Z:** Developed the half-exposure witness $V(x, z)$ odd under joint-sector negation $J$ at $x = h$, comparing both halves of an arbitrary (not necessarily time-symmetric) pulse at midpoint exposure $C/2$. Pushed numerical bounds from `2.7787` to `2.868` to `2.912`, then certified $`C > 2.931288`$ in exact integer SOS arithmetic.
- **10:53Z–10:57Z:** Extended the exact integer SOS certificate to $`C > 2.931542`$ (`+0.000254264780` above the global benchmark), cross-checked full complex monomial expansion independently, verified negative control rejection, and reproduced identical output across 3 Python installations.
- **11:02Z:** Replayed `verify_all.py` independently in `/tmp` (`-B -IS -W error`, byte-identical), packaged with GitHub GFM-safe MathJax, sanitized trajectory, and sealed `SHA256SUMS`.
