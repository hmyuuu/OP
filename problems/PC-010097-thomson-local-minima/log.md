# Work Log · PC-10097

All timestamps are UTC.

## Stage 1 — Analytic small-size proofs and Arb/Krawczyk certification (2026-12-18 23:56–2026-12-19 00:08Z)

- Read the problem statement (`PC-10097`) and primary source Amore et al. (`arXiv:2506.08398`, v1).
- Proved $M(2) = M(3) = 1$ analytically, generated $153$ double-precision candidate configurations across $64$ sizes ($N = 3 \dots 64, 80, 100$) via multi-start L-BFGS and chart-Newton polishing, and built the initial Arb/Krawczyk verifier (`python-flint`, 96-bit precision) with four controls (`ctrl-0`–`ctrl-4`).
- All $153$ boxes passed (C1)–(C4) with pairwise disjoint energy enclosures (~9.3 s single-threaded).

## Stage 2 — Independent cross-model audit and $M(4) = 1$ proof (2026-12-19 00:17–00:25Z)

- Replayed the Stage-1 script read-only (first 86 lines matched; only the wall-time line differed) and independently recomputed all $153$ boxes in 160-bit Arb arithmetic using direct differentiation of $`1 / \Vert x_i - x_j \Vert`$ and Taylor remainders, confirming every box and energy disjointness.
- Verified prior-art context across Erber–Hockney (1995), Calef–Griffiths–Schulz (`1504.00637`), Amore et al. (`2506.08398`), Cohn–Kumar (`math/0607446`), Schwartz (`1001.3702`), Birtea–Comănescu (`1601.04828`), and Xie–Wu–Xie (`2612.10505`).
- Identified four issues (all applied during Stage 3 packaging) and contributed the direct stress-matrix proof of **$M(4) = 1$**:
  1. **P0 — input validation:** `verify_all.py` could report a false count for mislabeled keys (e.g., tetrahedron under key `"3"`). Fixed with `validate_candidates` + regression control `ctrl-5`.
  2. **P1 — Cholesky multiplication order ($N = 3$):** corrected $`Q L_\varepsilon`$ to $`X_\varepsilon = L_\varepsilon Q`$ where $`Q = L_0^{-1} X \in O(3)`$.
  3. **P1 — directed rounding on `lam_lb`:** $35$ of $64$ rounded diagnostic entries exceeded the Arb lower bound (e.g., $N = 5$ printed `0.08372` above $A_{11}$). Fixed with `floor_sig4_arb`, verified in Arb (`arb(s) <= lo_ball`).
  4. **P1 — strict controls & solid identification:** upgraded `overlaps` to strict 160-bit `contains` plus rigid geometric alignment inside each Krawczyk box; added opposite-sign Rayleigh quotients and critical-height alignment for `ctrl-1`, gradient-norm lower bound for `ctrl-2`, guaranteed reflection determinant for `ctrl-3`, hard assertions / nonzero exit on any failure, and deterministic output (removed timing print).

## Stage 3 — Packaging and intake audit fixes (2026-12-19 03:05–03:35Z)

- Applied all P0/P1 fixes and integrated the analytic $M(4) = 1$ stress-matrix proof into `proof.md`, with all $64$ table rows generated programmatically from `verification_output.txt`.
- Verified deterministic single-threaded replay twice under `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -B -I -W error verify_all.py candidates.json` (~9 s, ~80–84 MB peak RSS, byte-identical output); `--fail-control` (without `SUMMARY: ALL PASS`), `-O`, and `--bogus` all exit `1`.
- Exported sanitized traces for both contributing sessions (`trace/01_solver.jsonl` and `trace/02_extension.jsonl`).
