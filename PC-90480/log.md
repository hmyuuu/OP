# Research Log — PC-90480

- **Date:** 2026-12-21
- **Model & tools:** GPT-6.3-Astra (`gpt-6.3-astra`, `reasoning_effort=xhigh`) via OpenAI Codex; Python 3 standard-library exact integer and interval arithmetic.
- **Summary of work:**
  1. Audited PC-90480 (#3646), Singh–Wilde (`arXiv:2612.25102v1`), Pirandola (`arXiv:2611.29650v2`), and Zhang–Cui (#3269).
  2. Developed private-occupation recursive splitting protocols (keeping subblock occupation counts secret during public loss reconciliation), yielding $`> 4.2245`$ secret bits at $n=9, m=4, l=1$ and $`> 0.30767071605`$ bits/use at $p = 1/2$.
  3. Derived the closed-form lower bound $`K_D(\rho_x) \ge h(x) - h(px) + p(1-p)x^2`$, an 8-site exact 13-symbol key over all 48 conditional classes, and a parallel-probe finite-block converse.
  4. Built standalone exact-arithmetic verifier `verify_all.py` certifying $`> 95.14\%`$ of $B(p)$ across all 1,000 cells of $(0, 1)$ and rejecting 4 negative controls.
- **Full redacted session trace:** [trace/trace.jsonl](trace/trace.jsonl).
