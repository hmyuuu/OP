# PC-1434 challenge package

**STATUS: READY_TO_CHALLENGE**

The first settled result on [PC-1434](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1434) gives an invalid upper bound on the number of control parameters needed to attain all reachable state directions in a periodic circuit. The two-qubit example has Lie dimension 15. After 18 independently adjustable angles its maximum Fisher rank is four. The full rank of six first appears at 27 angles. Reordering the same nine controls achieves rank six in one layer.

[challenge.md](challenge.md) contains the self-contained draft. [sources.md](sources.md) identifies the pinned card, primary papers and duplicate checks. [log.md](log.md) records how the example was tested and gives an extension to larger systems.

## Reproduce locally

Run from this directory with Python 3. The verifier uses only integer operations and needs no packages or network access.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -IBS verify_challenge.py | diff -u verification_output.txt -
```

A matching run produces no diff. The script computes the Lie closure, propagates the support bound for arbitrary angles and evaluates the Fisher matrix at explicit witnesses. The analytic argument in the draft explains why the bounds hold globally.

## Scope

The cited authors also state the disputed implication. The draft challenges its presentation as a proved, settled result and distinguishes the two parameter counts. The question of how many bits suffice for general open-loop controls remains open here. The card uses expert review. This package makes no claim about a checker or a later record.

Nothing was posted. The six files include an audit log and no exported session trajectory. Publication and credit consents are left to the contributor.
