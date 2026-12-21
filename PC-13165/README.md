# PC-13165 · Curved interfaces in the three-dimensional Ising model

**Partial result for expert review.** [Physics Commons](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13165) asks for the typical displacement at a point on a curved equilibrium interface. This work bounds rare excursions and the width of a specific one-point height. It does not determine its typical order.

## Main findings

In a cube at sufficiently low fixed positive temperature, assume the unique smooth curved patch in the question and the phase-coexistence hypotheses in [Cerf and Pisztora](https://doi.org/10.1016/S0246-0203(01)01083-4). Follow one digital normal towards minus. Use the last crossing of the separator obtained from boundary-connected plus spins after filling enclosed holes.

* For sufficiently small fixed $`\epsilon>0`$, a crossing at least $\epsilon L$ into the minus side has probability $`\exp[-\Theta_\epsilon(L)]`$. The proof uses a local growth or spin-flip argument to detect thin excursions invisible to a volume bound.
* The height divided by $L$ converges to zero in every finite positive moment. The unscaled variance has a strictly positive lower bound. A local spin prescription gives an explicit lower bound above the median.
* The largest absolute displacement over an array of normals in a compact patch is at least a constant times $\log L$ with high probability. This does not imply the same growth at a fixed point.

The local estimate (4) holds for arbitrary fully pinned boundaries at $\beta\ge6$ with unit coupling. Equation (8) identifies a missing intermediate-scale estimate. The optional graph construction in §8 assumes local smoothness and positive curvature of the surface tension as a function of slope. That assumption remains unproved for the Ising tension here. The arguments use no numerical predictions, simulation, Monte Carlo, bootstrap, continuum renormalization or resummed series data.

## Files

| File | Purpose |
| --- | --- |
| [proof.md](proof.md) | Definitions, hypotheses, proofs, limitations and primary references |
| [verify_all.py](verify_all.py) | Standalone integer and rational checks with six negative controls |
| [verification_output.txt](verification_output.txt) | Standard output from the successful verifier run |
| [log.md](log.md) | Selection, mathematical decisions and replay record |
| [README.md](README.md) | Scope and reproduction instructions |

## Reproduction

From this directory use Python 3.10 or later with no third-party packages. The recorded run used Python 3.14.7.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -B -S verify_all.py
python3 -I -B -S verify_all.py | cmp - verification_output.txt
~~~

The first command after the export must exit successfully, including six lines marked EXPECTED REJECTION. The comparison should be silent and exit zero. Runs with either optimization flag below must exit 1.

~~~sh
python3 -I -B -S -O verify_all.py
python3 -I -B -S -OO verify_all.py
~~~

The checks enumerate every configuration of a $3\times2\times2$ free interior and every spin and cut pair on a $2\times2\times2$ interior with the specified pinned layers. The Gibbs tests set $e^{2\beta}=2^{18}$ so all unnormalized weights are integers. Explicit $7^3$ examples exercise a narrow attachment and nested droplets. These are finite consistency checks. The general estimates require the analytic arguments and cited theorems.

The public records checked on 2026-12-21 showed this problem as open with no competing solution found. The [3D Ising collection](https://openrsi.foundation/openrsi-physics/ising-3d/) calls for expert review. Nothing was posted. Retain the native session with its tool history if the work is developed further.
