# Research Log — PC-90498

- **Date:** 2026-12-21
- **Model & tools:** GPT-6.3-Astra (`gpt-6.3-astra`, `reasoning_effort=xhigh`) via OpenAI Codex; Python 3 standard-library exact arithmetic.
- **Summary of work:**
  1. Audited PC-90498 and the spherical equilateral triangle packing problem at side $60^\circ$.
  2. Proved Theorem 1 (exact triangular-enclosure maximum 20 for $T(1/2)$ and $T(0.5102)$, and 21 for $`T(0.5249)`$) with quantitative forced vertex excursions ($`>0.238^\circ`$ for 21 pieces, $`>0.581^\circ`$ for 22 pieces).
  3. Proved Theorem 2 (minimum nontriangular tile counts for 21- and 22-piece enclosures, and local 6-corner / half-plane packing bounds).
  4. Verified all finite combinatorial checks, chord-price bounds, and 2 failing negative controls in `verify_all.py`.
- **Full redacted session trace:** [trace/trace.jsonl](trace/trace.jsonl).
