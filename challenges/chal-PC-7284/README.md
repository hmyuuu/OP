# PC-7284 · A missing hypothesis in the feedback guarantee

**Finding.** The [problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7284) applies a half-dimension guarantee to feedback on a plant with several coupling operators. [The cited theorem](https://arxiv.org/pdf/0705.1372v2#page=14) assumes one monitored operator. The distinction changes whether feedback can protect a three-dimensional subspace in a five-level system.

The counterexample uses 16 independent vacuum channels. A protected subspace would force certain pairs of coupling amplitudes to have real inner products. The only possible three-dimensional subspaces left by the rank constraint all give an imaginary part of 2 for an explicit pair. The contradiction holds throughout the [diffusive Markovian feedback model](https://arxiv.org/pdf/1102.3098v3#page=5), including arbitrary allowed readout mixing and arbitrary Hermitian feedback and static controls.

**Scope.** This corrects the card's account of a prior result. The broader control problem remains open in the cases beyond this argument. No claim is made about counting feedback, coherent controllers, checker behavior or a new record.

## Reproduce the checks

Run from this directory with Python 3 and the standard library. The verifier runs offline and makes no file changes.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -I -B verify_challenge.py
```

Compare stdout with [verification_output.txt](verification_output.txt). The verifier checks the coupling identity on a full Hermitian basis, the coefficients for every compressed spectrum, the dimension bounds and the last pairing for all free coordinates. The analytical arguments about pure states and subspace intersections are in [challenge.md](challenge.md). No random search or numerical tolerance enters the result.

## Review materials

- [challenge.md](challenge.md) is the self-contained issue draft with the proposed correction.
- [sources.md](sources.md) records the versioned card, papers and prior submission.
- [log.md](log.md) gives a redacted action record and duplicate checks.

The package is local. No issue was filed. The draft leaves licensing and credit permissions for the contributor to decide. The audit log is a summary, and no raw session export is included.

STATUS: READY_TO_CHALLENGE
