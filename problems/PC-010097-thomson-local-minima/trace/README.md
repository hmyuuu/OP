# Research Provenance · PC-10097

This entry combines two contributing AI sessions, both exported with an allowlist-only sanitizer that drops local environment metadata, personal paths, emails, timezone names, and verbose/raw payloads:

| File | Role | Records | Breakdown by `kind` | UTC timestamp span |
| :--- | :--- | ---: | :--- | :--- |
| [01_solver.jsonl](01_solver.jsonl) | Analytic $M(2) = M(3) = 1$, candidate search, and initial Arb/Krawczyk verifier (Claude Code, Opus 5.5, `xhigh`) | 29 | `tool_call`: 15, `tool_result`: 14 | `2026-12-18T23:56:34.428Z` – `2026-12-19T00:08:44.819Z` |
| [02_extension.jsonl](02_extension.jsonl) | Independent 160-bit audit, identified P0/P1 fixes, rigid solid alignment, and analytic $M(4) = 1$ stress-matrix proof (Codex CLI, `gpt-6.3-astra`, `xhigh`) | 104 | `assistant`: 8, `tool_call`: 50, `tool_result`: 46 | `2026-12-19T00:17:58.809Z` – `2026-12-19T00:25:50.549Z` |

All timestamps in both files are monotonically non-decreasing UTC strings. Records include `<redacted>` and `<tool-path>` placeholders where sensitive tokens or local paths were removed during sanitization, minor non-identifying command output (`ls -l`/`ls -la` group name `staff` and local file timestamps, one Python compiler build tag `Clang`, and `/tmp/pc10097-referee.*` scratch paths), and in `02_extension.jsonl` tool-emitted citation marker characters (U+E200–U+E202) from web-retrieval responses. Note that the analytic $M(4) = 1$ stress-matrix proof originated in the Stage-2 referee session's `literature.md`, which appears in truncated form in `02_extension.jsonl`. Dropped-record counts during allowlist export: 167 from the Claude session log and 357 from the Codex rollout.

Neither trace includes the final packaging step, which applied the P0/P1 fixes, integrated $M(4) = 1$, and generated the deterministic `verification_output.txt`.
