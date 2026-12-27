# PC-859: Sharp Cut Bounds for Transitive Quadratic Phases and Symmetry Obstructions for AME(8,4)

Partial result for [Physics Commons PC-859](https://openrsi.foundation/openrsi-physics/commons/p/PC-000859/).

## Files
- `proof.md`: Complete proof (Theorems 1–2, Corollary, literature comparison).
- `verify_all.py`: Self-contained exact pure-Python verifier (no external dependencies, ~14s single-threaded).
- `verification_output.txt`: Recorded stdout of `python3 verify_all.py`.
- `trace.jsonl`: Redacted Codex CLI session trace (`gpt-6.3-astra`).

## Reproducibility
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -I -S -B verify_all.py
```
