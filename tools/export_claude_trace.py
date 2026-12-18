#!/usr/bin/env python3
"""Export selected, redacted activity from a Claude Code session transcript (JSONL).

Usage:
    python3 -IS tools/export_claude_trace.py SESSION.jsonl OUT.jsonl [--since ISO_TIME] [--until ISO_TIME]
                                             [--redact TERM ...]

Kept: user requests, assistant messages, tool calls (tool name, description, command or target) and the first
part of each tool result, all with timestamps. Dropped: model reasoning, system reminders, background-task
notices, the context-compaction summary, and session-orchestration tools (their calls are kept as one line).
Redacted: the home folder, temporary paths, e-mail addresses, IDs (UUIDs and long letter-digit strings), access
tokens, and every TERM given with --redact. Always run tools/check_entry.py on the result before publishing.
"""
import json
import re
import sys
from pathlib import Path

MAX_USER, MAX_TEXT, MAX_CMD, MAX_RESULT = 2000, 1500, 1200, 500
ORCHESTRATION_PREFIXES = ("mcp" + "__", "ToolSearch", "SendMessage", "ListAgents")


def make_redactor(extra):
    home = str(Path.home())
    rules = [
        (re.escape(home), "~"),
        (r"/private/tmp/[^\s'\"]*|/private/var/folders/[^\s'\"]*|/var/folders/[^\s'\"]*", "<tmp>"),
        (r"[A-Za-z0-9._%+-]+@[A-Za-z0-9-]+(?:\.[A-Za-z0-9-]+)*\.[A-Za-z]{2,}", "<email>"),
        (r"gh[pousr]_[A-Za-z0-9]{20,}|github_pat_[A-Za-z0-9_]{20,}|sk-[A-Za-z0-9_-]{20,}|xox[abp]-[A-Za-z0-9-]{10,}", "<token>"),
        (r"\b[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}\b", "<id>"),
        (r"\b(?=[A-Za-z0-9]*[A-Za-z])(?=[A-Za-z0-9]*[0-9])[A-Za-z0-9]{24,}\b", "<id>"),
        (r"/Users/[^/\s'\"]+|/home/[^/\s'\"]+", "~"),
    ] + [(re.escape(t), "<redacted>") for t in extra]
    compiled = [(re.compile(p, re.I if p in [re.escape(t) for t in extra] else 0), r) for p, r in rules]

    def redact(s):
        for pat, rep in compiled:
            s = pat.sub(rep, s)
        return s
    return redact


def clip(s, n):
    return s if len(s) <= n else s[:n] + " …[%d chars cut]" % (len(s) - n)


def strip_reminders(s):
    return re.sub(r"<system-reminder>.*?</system-reminder>", "", s, flags=re.S).strip()


def tool_summary(name, inp):
    if name == "Bash":
        return {"description": inp.get("description", ""), "command": clip(inp.get("command", ""), MAX_CMD)}
    if name in ("Write",):
        return {"file": inp.get("file_path", ""), "chars": len(inp.get("content", ""))}
    if name in ("Edit", "Read", "NotebookEdit"):
        return {"file": inp.get("file_path", "")}
    if name == "WebFetch":
        return {"url": inp.get("url", ""), "prompt": clip(inp.get("prompt", ""), 300)}
    if name == "WebSearch":
        return {"query": inp.get("query", "")}
    if name == "Monitor":
        return {"description": inp.get("description", ""), "command": clip(inp.get("command", ""), MAX_CMD)}
    if name == "Agent":
        return {"description": inp.get("description", "")}
    return {"fields": sorted(inp.keys())}


def result_text(content):
    if isinstance(content, str):
        return content
    if isinstance(content, list):
        return "\n".join(b.get("text", "") for b in content if isinstance(b, dict) and b.get("type") == "text")
    return ""


def main():
    args = sys.argv[1:]
    opts = {"--since": None, "--until": None}
    extra = []
    for key in list(opts):
        if key in args:
            i = args.index(key)
            opts[key] = args[i + 1]
            del args[i:i + 2]
    while "--redact" in args:
        i = args.index("--redact")
        extra.append(args[i + 1])
        del args[i:i + 2]
    if len(args) != 2:
        sys.exit(__doc__)
    src, dst = Path(args[0]), Path(args[1])
    redact = make_redactor(extra)
    names, skipped_ids, out = {}, set(), []
    for line in src.open():
        try:
            r = json.loads(line)
        except json.JSONDecodeError:
            continue
        if r.get("type") not in ("user", "assistant") or r.get("isSidechain"):
            continue
        ts = r.get("timestamp", "")
        if (opts["--since"] and ts < opts["--since"]) or (opts["--until"] and ts > opts["--until"]):
            continue
        msg, rec = r.get("message", {}), []
        content = msg.get("content")
        if r["type"] == "user":
            if r.get("isCompactSummary"):
                rec.append({"kind": "note", "text": "context compaction summary (omitted)"})
            elif r.get("isMeta"):
                continue
            elif isinstance(content, str):
                t = strip_reminders(content)
                if t and not t.startswith("<" + "task-notification>"):
                    rec.append({"kind": "user_request", "text": clip(t, MAX_USER)})
            elif isinstance(content, list):
                for b in content:
                    if b.get("type") == "text":
                        t = strip_reminders(b.get("text", ""))
                        if t and not t.startswith("<" + "task-notification>"):
                            rec.append({"kind": "user_request", "text": clip(t, MAX_USER)})
                    elif b.get("type") == "tool_result":
                        tid = b.get("tool_use_id")
                        if tid in skipped_ids:
                            continue
                        rec.append({"kind": "tool_result", "tool": names.get(tid, "?"), "error": bool(b.get("is_error")),
                                    "text": clip(strip_reminders(result_text(b.get("content"))), MAX_RESULT)})
        else:
            for b in content if isinstance(content, list) else []:
                if b.get("type") == "text" and b.get("text", "").strip():
                    rec.append({"kind": "assistant", "text": clip(b["text"].strip(), MAX_TEXT)})
                elif b.get("type") == "tool_use":
                    name = b.get("name", "")
                    names[b.get("id")] = name
                    if name.startswith(ORCHESTRATION_PREFIXES):
                        skipped_ids.add(b.get("id"))
                        rec.append({"kind": "tool_call", "tool": "session orchestration", "note": "details excluded"})
                    else:
                        rec.append(dict({"kind": "tool_call", "tool": name}, **tool_summary(name, b.get("input", {}))))
        for x in rec:
            out.append({k: redact(v) if isinstance(v, str) else v for k, v in dict({"time": ts}, **x).items()})
    dst.parent.mkdir(parents=True, exist_ok=True)
    with dst.open("w") as fh:
        for x in out:
            fh.write(json.dumps(x, ensure_ascii=False) + "\n")
    print("wrote %d records to %s" % (len(out), dst))


if __name__ == "__main__":
    main()
