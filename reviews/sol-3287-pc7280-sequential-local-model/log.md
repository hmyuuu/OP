# Work log — Review of #3287 (PC-7280)

All timestamps are UTC.

- **2026-12-19T09:18Z–09:28Z:** Fetched `DelicateNorman/pc-281-pentagon` at commit `f9a323bc58a308ca440eab1bb053a2c298c798dc` (archive SHA-256 `6fc2e0920c739dab2eb4498c66f1b1499736f9a1b995a61da5d14b0865975390`), verified all 10 Git blob IDs, 3 tree OIDs, and commit object hash against GitHub metadata.
- Replayed `submission/certify.py`, `submission/trees.py`, and `submission/recompute.py` in README order (`python3 -IB`, Python 3.12.14, NumPy 2.5.5, SymPy 1.14.0, mpmath 1.3.0, single-threaded BLAS/OpenMP). Exact 579-byte match with `check_output.txt` (`6c583a266bfb2cb3760c2745a45212a82b051b8d471e36cefeaef216ca26ce80`).
- Opened and checked primary sources: PC-7280, PC-281, Barrett `quant-ph/0107045v2`, Gallego et al. `1308.0477v2`, Hirsch et al. `1606.02215`, Renner `2309.12290`, Sekatski–Pauwels `2512.15656v1`, and comparison issues `#2324` and `#2339`.
- Built independent verification script `verify_review.py` covering exact Werner/partial-transpose spectrum, cyclotomic moments, exact rotation check of (10), rational/Sturm minorant proof that $F > 1/3000$ on the full disk (second gap $> 64/823875$), 15 table `+1` mutations, 441 polygon lifts + 512-step path, 70,756 forward adaptive-instrument comparisons across $v \in \lbrace 0.37, 0, 0.33333333, 0.3656 \rbrace$, continuous-outcome semicircle quadrature, and 5 in-memory mutations against the pinned scripts.
- **2026-12-19T09:34Z:** Packaged public review entry (without redistributing third-party files or commit metadata), refactored `verify_review.py` to support standalone execution plus optional `--pinned-dir` hash/replay/mutation checks, replayed cleanly, and sealed `SHA256SUMS`.
- Verdict: **Confirmed correct**.
