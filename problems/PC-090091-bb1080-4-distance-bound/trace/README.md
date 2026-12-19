# Research Provenance · PC-90091

This entry records the sanitized trajectory of the AI research session that produced the proof, embedded generator/checker, controls, and full weight-34 exclusion run:

| File | Role | Records | Breakdown by `kind` | UTC timestamp span |
| :--- | :--- | ---: | :--- | :--- |
| [trace.jsonl](trace.jsonl) | Matrix audit, search design, proof-tree generation, independent checking, and controls (`gpt-6.3-astra`, `xhigh`) | 260 | `assistant`: 20, `tool_call`: 123, `tool_result`: 117 | `2026-12-19T08:10:36.331Z` – `2026-12-19T08:38:44.196Z` |

All timestamps are monotonically non-decreasing UTC strings. Exported with an allowlist-only sanitizer that drops system prompts, local environment metadata, personal paths, emails, and verbose/raw payloads (775 records dropped during export). Subsequent full-replay review checks, the `#2068` acknowledgment, and GitHub MathJax formatting are recorded in [log.md](../log.md).
