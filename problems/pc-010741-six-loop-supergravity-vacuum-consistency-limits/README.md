# Six-loop supergravity and the limits of vacuum consistency

**[PC-10741](https://openrsi.foundation/openrsi-physics/commons/p/PC-010741/) · Partial Result**

## Contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

At the candidate dimension \(13/3\), consider undotted six-loop vacua with scalar Gram numerators and the one-loop degree bound. Two results constrain the proposed [vacuum consistency relations](https://arxiv.org/pdf/1804.09311).

* **A sign obstruction.** Every nonzero candidate has a nonzero individual four-loop hard restriction at \(D=5\). Its angular integral converges. With a common weak Euclidean sign, the sum therefore has a pole below the required four-loop dimension \(11/2\). Even with arbitrary signs, imposing the two-loop degree bound separately on every graph leaves only zero.
* **The five-loop ratio leaves all nine cubic cut coordinates free.** The 24-dimensional invariant cubic ansatz can reproduce any combination of the cube and crossed cube while cancelling the premature three-loop residue at \(16/3\). In the verified finite system, fixing the five-loop target \(C+3W\) and that cancellation leaves 15 affine parameters. The proof gives a single-graph numerator attaining both conditions.

The physical amplitude has not been identified with this ansatz. The example is untested against the summed four-loop condition. **The exact six-loop critical dimension and physical pole coefficient remain undetermined.**

## Verification

[proof.md](proof.md) gives the definitions, analytic arguments, explicit numerator and scope. [verify_all.py](verify_all.py) rebuilds the graph census, polynomial kernels and lower-loop integration-by-parts systems using single-threaded Python standard-library rational arithmetic, with no network or data files.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

The run checks 11 graph classes, 11,094 five-loop pivots and the explicit numerator. All nine negative controls are rejected. [verification_output.txt](verification_output.txt) is the exact stdout. The analytic proof and applicability to supergravity require separate review.

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-010741/) was open on 2026-12-30. Searches in the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) for PC-10741, PC-010741 and PC-0010741 returned no matches. The proof acknowledges prior scalar-graph work.
