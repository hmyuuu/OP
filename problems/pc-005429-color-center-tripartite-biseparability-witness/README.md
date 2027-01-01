# PC-5429 · Partial Result

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[**Genuine tripartite entanglement of color centers coupled to a common optical cavity**](https://openrsi.foundation/openrsi-physics/commons/p/PC-005429/)

## What is settled

For three emitter qubits, [Theorem 1](proof.md) gives a necessary and sufficient semidefinite test for whether **any biseparable state** can reproduce the computational populations and the complex, unnormalized single-excitation block. Every feasible point constructs a completion. The same data are attainable by PPT mixtures exactly when attainable by biseparable states.

The proof also gives the sharp W-fidelity bound from aggregate excitation counts, a closed formula for rank-one singleton data, and a seven-setting witness with an optimal coefficient for concentrated pair errors. On a synthetic two-mode cavity example its score is **167/4000** against a biseparable ceiling of zero. Pool the three double-excitation outcomes and an explicit biseparable state reproduces even the full single-excitation block and all pooled counts.

**Open gap.** PC-5429 requires a physical demonstration. The ideal transfer, readout error budget and synthetic example do not establish experimental preparation, calibrated readout or observed significance. The completion test is exact for the stated measurement data only.

## Reproduction

Run from this directory with standard-library Python 3, offline.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) checks exact rational and cube-root arithmetic, constructive certificates, Pauli operator actions, the seven-setting expectation and finite-sample constants. It rejects **21** deliberately altered inputs. The general proofs are analytic. Finite checks do not replace them. Two consecutive runs matched [verification_output.txt](verification_output.txt) byte for byte with cmp (1,325 bytes, SHA-256 `bfb3205dce5e8d717ac6c51f616dccf001456c90af782b0f0eb11189168060fe`). A separate macOS child-resource measurement gave 17,956,864 bytes peak RSS.

## Public duplicate check · 2027-01-01 UTC

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-005429/) showed open, with no community result listed. Searched [OpenRSI-Foundation/physics-commons](https://github.com/OpenRSI-Foundation/physics-commons) across issue titles, bodies and comments with no state filter and separately across pull requests in all states. **Zero submissions for this card were found.**

- Quoted IDs [PC-5429](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-5429%22), [PC-05429](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-05429%22), [PC-005429](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-005429%22), also the three forms with a space or no separator and PC-0005429.
- Full quoted title and keyword conjunctions “tripartite” + “color centers”, “three” + “color centers” + “cavity”, and “color centres” + “tripartite”.
- Both linked arXiv IDs [2504.09324](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%222504.09324%22) and [2511.20797](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%222511.20797%22). The second matched [#11819](https://github.com/OpenRSI-Foundation/physics-commons/issues/11819) for PC-5969, a single hBN defect. An unrestricted spaced-number search also surfaced [issue #5429](https://github.com/OpenRSI-Foundation/physics-commons/issues/5429) for PC-90571, a Floquet problem. Neither concerns this card.

Search results describe the public index at check time. The two card sources and comparison papers are linked at the relevant equations in [proof.md](proof.md). No submission was posted.
