# Research Log — PC-90456

- **Date:** 2026-12-21
- **Model & tools:** GPT-6.3-Astra (`gpt-6.3-astra`, `reasoning_effort=xhigh`) via OpenAI Codex; Python 3 standard-library exact arithmetic.
- **Summary:** Constructed a deterministic polynomial-time estimator succeeding on $\ge 3/56$ of inputs for every $n$ at $(1/4, 1/24)$ (and $\approx 12.294\%$ asymptotically with optimized constant), proved fixed-parity and adaptive-bit query barriers plus a deterministic-reduction barrier for all $`b < 1`$, and verified all exhaustive checks and 3 negative controls in `verify_all.py`.
- **Full redacted session trace:** [trace/trace.jsonl](trace/trace.jsonl).
