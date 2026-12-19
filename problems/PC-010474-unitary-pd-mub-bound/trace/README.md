# Research Provenance · PC-10474

This entry combines two contributing AI sessions, both exported with an allowlist-only sanitizer that drops local environment metadata, personal paths, emails, and verbose/raw payloads:

| File | Role | Records | Breakdown by `kind` | UTC timestamp span |
| :--- | :--- | ---: | :--- | :--- |
| [01_solver.jsonl](01_solver.jsonl) | Proof derivation and initial SymPy/FLINT verification (Claude Code, Opus 5.5, `xhigh`) | 25 | `tool_call`: 13, `tool_result`: 11, `assistant`: 1 | `2026-12-18T23:24:21.874Z` – `2026-12-18T23:36:29.128Z` |
| [02_referee_verifier.jsonl](02_referee_verifier.jsonl) | Independent audit, corrections, pure-stdlib Bareiss verifier, full spectrum, and separation witness (Codex CLI, `gpt-6.3-astra`, `xhigh`) | 72 | `assistant`: 6, `tool_call`: 36, `tool_result`: 30 | `2026-12-18T23:37:30.232Z` – `2026-12-18T23:43:22.797Z` |

All timestamps in both files are monotonically non-decreasing UTC strings. Records include `<redacted>` placeholders where local paths or sensitive tokens were removed during sanitization, and `02_referee_verifier.jsonl` retains tool-emitted citation marker characters (U+E200–U+E202) from web-retrieval responses as well as minor non-identifying command output (`ls -la` local timestamps and group name, a Python compiler build string, and `/tmp/referee-PC10474-*` scratch paths). Note that `01_solver.jsonl` contains 25 records because Claude session logs store streaming/snapshot events dropped by the allowlist exporter (161 records dropped); `02_referee_verifier.jsonl` dropped 276 records.

Neither trace contains the final packaging step, which consolidated the exact checks into the single pure-stdlib `verify_all.py`.
