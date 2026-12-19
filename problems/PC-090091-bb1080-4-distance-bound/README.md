# PC-90091 · Certified lower bound $36 \le d_X = d_Z \le 48$ for `[[1080, 4]]` `BB_1080_4`

- **Problem:** [PC-90091](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90091) — *Exact distance of the `[[1080, 4]]` bivariate bicycle code `BB_1080_4`*
- **Status:** Partial result (tightens the certified interval from `[34, 48]` to **`[36, 48]`**; exact distance in `{36, 38, 40, 42, 44, 46, 48}` remains open)
- **Scope:** Frozen DistQLDPC Tier 5 matrices `BB_1080_4_34to48_{Hx,Hz}.txt` at commit `fae495bce77d6fff2cbb308aaca0676b45c8e98e`.

## Headline results

- **Certified interval:** **`36 <= d_X = d_Z = d <= 48`** (excluding all logical codewords of weight $\le 34$ in a single independently checkable branch tree, then stepping to 36 by odd column-weight parity; dual involution transfers $d_X = d_Z$; published weight-48 $X$ and $Z$ witnesses confirm the upper bound).
- **Full branch certificate:** `4,907,573,465` checked nodes (`1,307,215,502` splits, `96,816,253` symmetry exclusions, `19,325,625` empty-row exclusions, `3,484,215,316` packing exclusions, and `769` zero-syndrome leaves — **0 logicals**, all stabilizers).
- **Second-half-only case:** Closed independently by splitting into three $180\times 180$ blocks, each having nullity 12 and minimum nonzero kernel weight `66` (`180` minimum-weight vectors per block), justifying first-half anchoring and translation symmetry.
- **Comparison with prior work:** Does not rely on DistQLDPC's uncertified exclusion through 32. Explicitly builds beyond closed submission [#2068](https://github.com/OpenRSI-Foundation/physics-commons/issues/2068) (`needs-changes`, overlapping algebraic observations and exclusion through weight 30), delivering both the stronger weight-34 exclusion and the independently replayable branch-tree certificate requested in its review.

## Binary proof certificate (`tree34.bin`)

The full preorder bit-tree `tree34.bin` is omitted from this repository because of its size (`613,446,684` bytes, ~585 MiB):

- **SHA-256:** `5752d8b8f318fa06e8df9e23c30298c3d1f45f04447259518a4c9b3a3d1f3935`
- **Full offline regeneration & verification** (Python 3 stdlib + C++17 compiler, single-threaded, ~16 min generate + ~14–15 min check):

  ```sh
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -B -IS -W error verify_all.py
  ```

- **Verify an existing `tree34.bin`:** `python3 -B -IS -W error verify_all.py --tree /path/to/tree34.bin`
- **Fast sanity, witness, block, control, and corruption-mutation checks (~few seconds):**

  ```sh
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -B -IS -W error verify_all.py --controls-only
  ```

Both ordinary Python and `python3 -O` reproduce [verification_output.txt](verification_output.txt) byte for byte (all `1,359` bytes; `0` `assert` statements).

## Files

- [proof.md](proof.md) — algebraic setup, branching/pruning soundness proofs, and binary tree format
- [verify_all.py](verify_all.py) — standalone matrix audit, embedded C++17 tree generator & independent proof reader, pure-Python reference, controls, and corruption mutations
- [verification_output.txt](verification_output.txt) — verbatim full-replay output (`4,907,573,465` nodes)
- [input_rows.txt](input_rows.txt) — sparse rows of frozen `Hx` and `Hz` (exact SHA-256 verified against upstream)
- [GH146.txt](GH146.txt) — published weight-48 $X$ witness support
- [sources.md](sources.md) — frozen inputs, prior issues, and references
- [log.md](log.md) — work log and audit summary
- [trace/](trace/) — sanitized timestamped AI research trajectory
- [SHA256SUMS](SHA256SUMS) — file checksums
