# Research Provenance · PC-11709

This entry combines two contributing AI sessions, both exported with an allowlist-only sanitizer that drops local environment metadata, personal paths, emails, and verbose/raw payloads:

| File | Role | Records | Breakdown by `kind` | UTC timestamp span |
| :--- | :--- | ---: | :--- | :--- |
| [01_solver.jsonl](01_solver.jsonl) | Initial exploration through `23:48:29Z` (later Stage-1 derivation/write events were dropped by the allowlist exporter; Claude Code, Opus 5.5, `xhigh`) | 13 | `tool_call`: 7, `tool_result`: 5, `assistant`: 1 | `2026-12-18T23:45:00.584Z` – `2026-12-18T23:48:29.586Z` |
| [02_extension.jsonl](02_extension.jsonl) | Independent audit, identified fixes, pure-stdlib rational interval engine, open-ball proof, and Theorem 4 counterexample (Codex CLI, `gpt-6.3-astra`, `xhigh`) | 92 | `assistant`: 7, `tool_call`: 45, `tool_result`: 40 | `2026-12-19T00:03:29.942Z` – `2026-12-19T00:10:32.941Z` |

All timestamps in both files are monotonically non-decreasing UTC strings. Records contain `<tool-path>` (in `01_solver.jsonl`), `<redacted>` and `<tz>` placeholders (in `02_extension.jsonl`) where paths, emails, timezone names, or sensitive tokens were removed during sanitization, minor non-identifying command output (`ls -l` group names `staff`/`wheel`, local file modification times, and `/tmp/pc11709*` scratch paths), and in `02_extension.jsonl` tool-emitted citation marker characters (U+E200–U+E202) from web-retrieval responses. Dropped-record counts during allowlist export: 119 from the Claude session log and 336 from the Codex rollout.

Neither trace includes the final packaging step, which applied the audit corrections and consolidated all exact checks into the single pure-stdlib `verify_all.py`.
