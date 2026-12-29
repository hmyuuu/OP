# OP-0088: 16-state GUPB in C³ ⊗ C³ ⊗ C⁴

**Status: full solution. The answer is no.** The proof is computer-assisted and has not been peer reviewed.

No 16 mutually orthogonal product vectors in C³ ⊗ C³ ⊗ C⁴ form a genuinely unextendible product basis. This holds for all complex vectors.
With the known upper bound 23 it gives **17 ≤ m_min(3,3,4) ≤ 23**. Sizes 17 to 22 remain open.

## Idea of the proof

1. At 16 rows the counting bound is tight. The orthogonality graphs G_A, G_B, G_C partition K₁₆ and have degrees 4, 4, 7.
2. In C³, two non-parallel rows have only parallel common neighbours. With 4-connectivity this leaves exactly 25 graphs for G_A.
3. For each G_A the program builds all possible G_B, row by row. The remaining edges form G_C, which must obey a rule on 4-cycles in C⁴.
4. All 25 searches end before 16 rows. They visit 3,668,700 patterns, and none has more than 14 rows.

## Reproduce

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B verify_all.py --jobs 4
~~~

This needs Python 3.8 or newer and only the standard library. The measured cost was about 6 CPU-minutes, or about 1.5 minutes with 6 processes on a 10-core Mac.
`--jobs 1` uses a single process. The exit status is 0 only if all checks and all negative controls behave as stated. The output does not depend on `--jobs`.

## Files

| File | Content |
|---|---|
| `proof.md` | Complete proof, scope, coverage argument and references |
| `verify_all.py` | Standalone verifier with the embedded certificate and negative controls |
| `verification_output.txt` | Saved output of `verify_all.py` |
| `crosscheck/` | Optional separate C++ search with fewer pruning rules. The proof does not need it. |

## Contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

AI-assisted: the proof and the code were produced with an AI agent (Claude).
