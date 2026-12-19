# Work log — PC-90387

All timestamps are UTC (2026-12-19).

- **09:29Z–09:35Z:** Read proposal `#3383` and pinned proof `DelicateNorman/six-facet-growth@bc5414c1` (`0.74580 < T_* <= 0.996`). Formulated exterior Schwarz–Christoffel disk operator and corner-adapted harmonic test.
- **09:35Z–09:46Z:** Constructed threefold profile at $c = 0.78492$ with explicit resistance $b = 10^{-8}$ certifying $`T_\ast > 0.75079472`$, and adaptive Arb bisection certifying the threefold cutoff $T_\ast^{\mathrm{sym}} \le 0.75082520$ (with expected failing control at $c = 4/5$).
- **09:46Z–10:06Z:** Derived center- and resistance-independent finite obstruction combining all three broad means, tip-0 integral, and a central subarc of broad side 2, plus concavity/Poincaré error enclosures over the compact prevertex box $[0, 1/2]^3$. Verified $T_\ast \le 0.75575$ across `4,120,397` boxes (`2,060,199` leaves, max $N = 2048$) in IEEE 754 binary64 C++17 (width `0.00495528 <= 0.005`).
- **10:19Z:** Packaged entry with GitHub GFM-safe MathJax (`\operatorname` converted to `\mathrm`, display blocks converted to `math` fences), allowlist-sanitized trajectory (`404` records), isolated `/tmp` replay check, and sealed `SHA256SUMS`.
