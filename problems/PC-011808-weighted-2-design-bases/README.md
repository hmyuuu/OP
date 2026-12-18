# PC-11808 · Partial result: weighted projective 2-designs from 32, 32 and 62 orthonormal bases in d = 20, 21, 33

Huai-Ming Yu (Independent researcher, [hmyuuu](https://github.com/hmyuuu)) · Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou), [QingyunQian](https://github.com/QingyunQian))

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11808) · [Proof](proof.md) ·
[Check output](verification_output.txt) · [Log](log.md) · [Sources](sources.md) · [Redacted activity](trace/README.md)

**Result.** $m(20)\le32$, $m(21)\le32$, $m(33)\le62$. Here m(d) is the least number of orthonormal bases in an exact
weighted projective 2-design in $\mathbb C^d$. The best earlier bounds are 33, 38 and 68. Each design is the
Roy–Scott construction from an explicit differentially 1-uniform map $f:\mathbb Z_d\to\mathbb Z_q$ (q = 31, 31, 61).
The lower bound $m(d)\ge d+1$ is not improved.

| d | published record | #2999 (accepted) | this work |
|---|---|---|---|
| 20 | 33 | 47 | **32** |
| 21 | 38 | 47 | **32** |
| 33 | 68 | 75 | **62** |

Not improvements: 80 bases for d = 34 and 98 for d = 38 (#2999 gives 75 for d = 34 and 83 for d = 38; a p = d − 1 variant noted during the Codex review, checked numerically only, gives 39 for d = 20 and 75 for d = 38).
Restricted negative result (about the construction only, not a lower bound on m(20)): for d = 20 there is no
d1u map from an abelian group of order 20 into an abelian group of order ≤ 22 (exact search plus a 2-torsion
count), so the Roy–Scott construction needs at least 24 indexed bases there
([proof.md §6](proof.md#6-searches-for-d1u-maps-restricted-negative-results)).

## Reproduce

Python 3.10 or later, standard library only. About 20 seconds.

```sh
python3 -IS verify_all.py
```

The script checks every map in `submission/` and the control in `controls/`. For each map it runs four stages.
Stages 1 and 2 are exact: the d1u test and the frame potential as a fraction. Stages 3 and 4 are floating-point
checks of the same identity. It also checks the 2p+1 construction of #2999 for the comparison table.
Compare with [verification_output.txt](verification_output.txt). The proof that the exact stages decide the
design equation is [proof.md §2](proof.md#2-exact-criterion).

## Files

- `submission/`: the maps (JSON: `{"A": [d], "B": [q], "f": [[f(0)], [f(1)], ...]}`). `controls/`: one map with
  one value changed; it must fail.
- `verify_all.py`, `verification_output.txt`: the check and its verbatim output.
- `proof.md`, `sources.md`, `log.md`: proof, sources, work log (steps 1–20, including the corrections from two
  independent reviews in steps 16 and 18).
- Search code: `cyclo.py`, `cyclo.c` (cyclotomic family), `d1u_exact.c` (exact search), `d1u_sat.py`,
  `d1u_sym.py`, `run_sat.py`, `sym_sweep.py` (SAT), `d1u_ls.c`, `sweep_ls.py` (local search),
  `search_fourier.py`, `sparse_*.py`, `structured_*.py` (unequal weights), `table.py` (comparison table).
  These need numpy, scipy, python-sat or jax. Build the C programs with `cc -O3 -o d1u_exact d1u_exact.c`.
- `runs/`: raw search outputs (`exact/`, `exact14/`, `cyclo_complete.txt`, `long_sat/`, SAT and local-search logs).
- `extras/`: the earlier numpy checkers (`verify.py`, full moment matrix; `sidon_check.py`; `check_qian.py`;
  `design.py`, `test_rs.py`), their output `check_output.txt`, and the earlier README (`README_previous.md`).
  Run them from this folder, for example `python extras/verify.py submission/d20_F31_cyclotomic.json`.
- `trace/`: selected redacted activity from the AI session. `SHA256SUMS`: file hashes.

## Credits and tools

AI-assisted research with Claude Code (Claude Opus 5.5). Independent reviews by Codex (gpt-6.3-astra) and
Antigravity (Gemini). The p = d−1 variant of the #2999 construction is due to the Codex review.

Text and data CC BY 4.0. Code Apache-2.0.
