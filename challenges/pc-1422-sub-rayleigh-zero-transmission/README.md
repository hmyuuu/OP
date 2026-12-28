# CHAL-0032 · PC-1422

**Recommendation: challenge the statement.** PC-1422 asks a receiver to beat ideal direct imaging in separation error, and to come within a tolerance of the quantum bound. The solver chooses the interval of separations. A receiver with zero transmission can meet both targets by always reporting the middle of that interval.

| Interval (units of σ, N = 10⁶) | Zero-light receiver, worst MSE | Locally unbiased direct imaging | Quantum Cramér–Rao value |
|---|---:|---:|---:|
| [0.02, 0.08], used by the Lean checker | 9.0e-4 | ≥ 1.244e-3 | 4e-6 |
| [0.078, 0.080] | 1.0e-6 | ≥ 1.244e-3 | 4e-6 |

The registered Lean target does not have this defect. It compares worst-case errors over a fixed interval, for every direct-imaging estimator. The proposed fix gives the prose the same rule. It keeps the accepted sorter result and rejects every receiver without signal.

- [challenge.md](challenge.md): the issue draft
- [sources.md](sources.md): sources, conventions, derivations and duplicate checks
- [log.md](log.md): redacted account of the work
- [verify_challenge.py](verify_challenge.py) and [verification_output.txt](verification_output.txt): exact check and saved output

## Reproduce offline

Python 3.9 or later, standard library only, one thread, under one second.

```sh
python3 -IBS -W error verify_challenge.py | diff -u verification_output.txt -
```

The command should print nothing. Verdicts use exact fractions and also hold under `python3 -O`. Floating point appears only in the quadrature cross-check and in printed decimals.

## Scope

- This is a defect in the prose statement and in `still_open`. It is not a checker exploit, and no accepted result is disputed.
- The direct-imaging column is the Cramér–Rao limit for locally unbiased estimates. Direct imaging that may also use the interval can report the same constant. The card does not say which reading applies, and the verdict depends on it.
- The upheld challenge #6267 found the same kind of loophole in PC-2923. The draft says so. A maintainer may see this as an extension of that report.
- Nothing has been posted. The contributor must decide on the licence and the two credit boxes, which are left unchecked.

STATUS: READY_TO_CHALLENGE
