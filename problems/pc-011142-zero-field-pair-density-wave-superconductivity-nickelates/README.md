# Zero-field pairing momentum in a two-orbital nickelate bilayer

**Partial Result** for [Physics Commons PC-011142](https://openrsi.foundation/openrsi-physics/commons/p/PC-011142/) (PC-11142). This addresses part (i) in a specified mean-field model. Part (ii) remains open.

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main result

A local maximum of the pair susceptibility at zero momentum can coexist with a standing wave that beats **every uniform gap**. The example uses a deformed [four-band high-pressure model of La₃Ni₂O₇](https://arxiv.org/pdf/2305.15564). The distinction matters because a small-momentum expansion alone would miss this instability.

* **Equivalent layers.** For local, orbital-diagonal interlayer singlets with cooperative quadratic costs, replacing any periodic complex gaps by uniform root-mean-square gaps cannot raise the grand potential. The comparison holds at arbitrary gap size and all positive temperatures.
* **Biased layers.** At $T=.020$, layer potentials $\pm.120$ and $\mu=0$ in the model energy units, keep both orbitals itinerant and allow a planar-orbital rung singlet. The two cases below differ by a factor $r$ applied to both mixed-orbital hoppings.

| Hoppings | Normal electrons per Ni | Certified conclusion |
|---|---|---|
| Published ratios, $r=1$ | 1.493–1.509 | The unique maximum over all continuous pair momenta is at zero. This is a linear-response result. |
| Reduced mixing, $r=.35$ | 1.309–1.326 | Zero is a strict local maximum, yet $\chi(\pi/10,0)>.937$ and $\chi(0)<.888$. A period-20 cosine beats all uniform gaps for inverse cost $\lambda\in[.925,.935]$. |

The nonlinear conclusion follows from an upper bound of .923 on the uniform electronic gain derivative with respect to squared gap. A sign-changing stationary gap with nodes exists in the period-20 cell. The proof leaves the globally optimal texture and wavevector undetermined.

The comparison holds at fixed chemical potential. The change in filling is material to its interpretation. The reduced hopping ratio, bias and effective pairing cost have no established experimental calibration here. There is no claim of observed PDW order or of a solution to the interacting material. The [proof](proof.md) gives the assumptions, derivation, error bounds, prior work and open gaps.

## Verification

Run from this directory with Python 3 and its standard library.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

[verify_all.py](verify_all.py) uses integer fixed point with explicit error bounds and rational arithmetic, one thread and no network. It encloses the continuous Brillouin-zone integrals and frequency tails, checks the full-momentum comparison and the unbounded uniform-gap range, and requires eight negative controls to fail. The analytic arguments are given in the proof. [verification_output.txt](verification_output.txt) contains stdout for a successful run.

## Public status check

The [canonical card](https://openrsi.foundation/openrsi-physics/commons/p/PC-011142/) listed the problem as open on 2026-12-30. Searches of the public Physics Commons issues returned no matches for [PC-11142](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%22PC-11142%22), [PC-011142](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%22PC-011142%22) or [PC-0011142](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%22PC-0011142%22). These searches cannot establish priority.

