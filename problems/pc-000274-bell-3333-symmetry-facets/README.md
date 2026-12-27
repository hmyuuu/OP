# PC-274: Sharp Stabilizer Bound ($s \le 24$) and Complete Census of All 147 Outcome-Separating $(2,3,3)$ Bell Facet Classes with $s \ge 5$

Partial result for [Physics Commons PC-274](https://openrsi.foundation/openrsi-physics/commons/p/PC-000274/).

## Files
- `proof.md`: Complete proof, subgroup coverage argument, exact double-description census, and literature comparison.
- `verify_all.py`: Self-contained exact integer Python verifier (single-threaded, ~44s, zero external dependencies).
- `verification_output.txt`: Complete stdout including all 147 exact $7\times 7$ facet representatives.
- `trace.jsonl`: Redacted Codex CLI session trace (`gpt-6.3-astra`).

## Reproducibility
```bash
python3 verify_all.py
```
