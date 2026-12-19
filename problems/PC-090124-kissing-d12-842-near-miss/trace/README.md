# Research Provenance · PC-90124

This entry records the sanitized trajectory of the AI research session that produced the improved 842-point configuration, PD obstruction certificates, and verifier:

| File | Role | Records | Breakdown by `kind` | UTC timestamp span |
| :--- | :--- | ---: | :--- | :--- |
| [trace.jsonl](trace.jsonl) | Optimization, exact scanning, PD certificate generation, and verifier authoring (`gpt-6.3-astra`, `xhigh`) | 324 | `assistant`: 13, `tool_call`: 164, `tool_result`: 147 | `2026-12-19T08:10:31.801Z` – `2026-12-19T08:34:49.292Z` |

All timestamps are monotonically non-decreasing UTC strings. Exported with an allowlist-only sanitizer that drops system prompts, local environment metadata, personal paths, emails, and verbose/raw payloads (929 records dropped during export). Subsequent review checks and GitHub MathJax formatting are recorded in [log.md](../log.md).
