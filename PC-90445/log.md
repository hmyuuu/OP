# Research Log — PC-90445

- **Date:** 2026-12-21
- **Model & tools:** GPT-6.3-Astra (`gpt-6.3-astra`, `reasoning_effort=xhigh`) via OpenAI Codex; Python 3 standard-library exact arithmetic.
- **Summary:** Improved Zhu et al. (`arXiv:2612.26879v1`) Eq. (46) gate count by reducing middle rounds from $O(\sqrt{m}\log m)$ to $O(\sqrt{m\log m})$ while keeping logarithmic depth, linear distance, constant rate, and ancilla-free coherent encoding; proved a matching $\Omega(\sqrt{m\log m})$ single-interval barrier; verified a 2,048-qubit noncommutative group encoder across all 512 logical inputs and 2 negative controls in `verify_all.py`.
- **Full redacted session trace:** [trace/trace.jsonl](trace/trace.jsonl).
