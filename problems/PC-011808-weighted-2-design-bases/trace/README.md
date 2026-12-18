# Research provenance · PC-11808

[trace.jsonl](trace.jsonl) holds 520 timestamped, allowlist-sanitized records spanning
`2026-12-18T11:43:32.682Z` to `2026-12-18T17:49:19.074Z` (UTC), exported from the Claude Code research session
and sanitized to remove private/device information. Each line is one record: a user prompt, an assistant message,
a tool call, or a tool result excerpt. It covers the research session through step 19; subsequent completion of the
d = 20 exact search and pre-submission documentation/provenance corrections (step 20) are recorded in
[log.md](../log.md).

Removed: model reasoning, system messages, context-compaction summaries, device/environment/process probes,
orchestration details, routine status nudges, and unrelated repository-scaffolding turns. All problem-solving steps,
mathematical steering prompts, and original UTC timestamps are preserved. Redacted: home folders, workspace paths,
temporary paths, user names, e-mail addresses, IDs and tokens. Long commands and results are cut.

The full session is kept privately and can be provided on request. See the [log](../log.md),
[proof](../proof.md) and [check](../verify_all.py).
