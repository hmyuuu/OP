# Sources · PC-90091

- **Proposal #1167:** https://github.com/OpenRSI-Foundation/physics-commons/issues/1167 — *Exact distance of the `[[1080, 4]]` bivariate bicycle code `BB_1080_4`*.
- **Closed submission #2068 (`needs-changes`):** https://github.com/OpenRSI-Foundation/physics-commons/issues/2068 — overlapping algebraic observations (ranks, odd-degree parity, block structure) and exclusion through weight 30; its review requested a stronger exclusion and an independently checkable branch certificate, both delivered here.
- **Frozen DistQLDPC Tier 5 inputs (commit `fae495bce77d6fff2cbb308aaca0676b45c8e98e`):**
  - `Hx`: https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/tier5/BB_1080_4_34to48_Hx.txt (SHA-256 `07a8c382a2274214d734458812d4820aaa989eee43479bca47d9b22b493e21b2`)
  - `Hz`: https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/tier5/BB_1080_4_34to48_Hz.txt (SHA-256 `d71244b60ae08179b5dfe6ad05baec8bf64aa232aaa87212abee8b3fdc62f88e`)
  - GH-146 weight-48 $X$ witness: https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/optimization/experiments/GH-146/witnesses/renamed-2026-11-07/BB_1080_4_34to48.X.w48.txt
  - GH-225 prior runs (`[34, 48]`): https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/optimization/experiments/GH-225/lb-push/REPRODUCTION.md
- **DistQLDPC README:** https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/README.md (odd-row branching, stabilizer overlap, and disjoint packing background).
