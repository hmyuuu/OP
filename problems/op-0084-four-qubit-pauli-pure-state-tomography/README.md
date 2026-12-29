# OP-0084: 76 ≤ m(4) ≤ 88

**Status: Partial Result.** The question "is $m(4)\le87$?" is not decided.

$m(4)$ is the smallest number of four-qubit Pauli strings (identity counted) whose exact averages identify every pure state.

| | Before | Proved here |
|---|---|---|
| Upper bound | 99 (88 was numerical only) | **88** |
| Lower bound | 71 | **76** |

## Main results

1. **88 strings are enough.** An explicit 88-string set has an exact integer certificate. The certificate combines a sum of squares with the $3\times3$ minors of a rank-two matrix. The older method used only one consequence of these minors and stopped at 99.
2. **75 strings are never enough.** Three exhaustive three-qubit searches give local bounds. A first-moment, second-moment and parity count then excludes 75 strings or fewer. The proof does not need the published three-qubit value 31; it proves that lower bound again.

The exact value is one of 76, …, 88. Numerical searches suggest 88, but that is not a proof.

## Reproduce

```
python3 -I -B verify_all.py
```

- Python 3.10 or later, standard library only. `certificate.json` must be in the same folder.
- Run time is about 65 seconds on one core of an Apple M4. Exit code 0 means that every check passed.
- All accept/reject decisions use integer or rational arithmetic.
- The negative controls include altered certificates, a removed string, a false symmetry, a wrong relation, and searches that must find a solution when a bound is relaxed.

## Files

| File | Content |
|---|---|
| `proof.md` | complete proof, scope, open part, references |
| `verify_all.py` | standalone exact verifier with negative controls |
| `certificate.json` | the 88 strings, 2 symmetry generators, 1948 relation multipliers, 95 integer Gram blocks |
| `verification_output.txt` | saved output of `verify_all.py` |

The folder `work/` holds exploratory scripts. The proof does not use it.

## Tools

Claude Code (`claude-opus-5-6`). Exploration used C, NumPy, SciPy (HiGHS) and CVXPY (Clarabel). Not peer reviewed.

## Contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
