# Macroscopic tunneling of a metastable Bose-mixture droplet into a gas

**Partial Result · [PC-8406 (PC-008406)](https://openrsi.foundation/openrsi-physics/commons/p/PC-008406/) · 30 December 2026**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Finding

In an illustrative free-space potassium-39 mixture, the selected tunneling window spans **about 11 to 27 atoms above the fold**, out of roughly 115,000. Only six three-body recombinations suffice to leave that window from its upper edge. Under the loss floor and tunneling-rate envelope in [the proof](proof.md), the probability of a tunneling exit there is **below 9 per million passages**. Restricting to larger actions makes the bound much smaller.

| Dimensionless action band | Upper bound per passage with doubled prefactor |
|---|---:|
| 8–24 | 0.000009 |
| 12–24 | 0.000000215 |
| 16–24 | 0.00000000476 |

These conditional upper bounds apply to a passive passage. No exit data were used. They allow unknown alignment of the threshold with integer atom counts. The benchmark takes the rounded physical scales and loss coefficient from [the original model](https://arxiv.org/pdf/1506.08419), using the recalculated breathing coefficients. With the original rounded breathing coefficients the first bound becomes 9.26 per million. The lower action cut of 8 is marginal for semiclassics. No validity cutoff or physical prefactor bound has been established by these calculations.

## What the result adds

* A computer-assisted proof locates a positive radial fold of the continuum locked-density field at scaled atom number **18.65005519417…**, certifies its constrained stability change and separates it from the zero of the energy. It includes the infinite tail, the sixth moment that sets recombination, and the breathing inertia. The latter is **2335.625** to the shown precision in the normalization derived from continuity, about 4.27% higher than the earlier estimate. Section 2 checks the normalization independently using the linearized field equations.
* A scale variation and the sharp Sobolev inequality give a lower bound on the loss integral for any stationary local minimum. A discrete competing-risk bound uses this floor without interpolating atom loss by a smooth trajectory. In the weak-attraction scaling with a fixed loss coefficient, dilution shrinks the best fixed-band escape ceiling as the detuning to the power 3/2.
* The timing bounds distinguish an exit from a visible expansion. A passive sweep in the benchmark is extremely unlikely even to accumulate one radian of model breathing phase in the selected band. This casts doubt on applying a stationary rate during that sweep. Section 5 describes how to test the action law with labeled events, population guarding and a separate mode-frequency calibration.

## What remains open

The model does not establish the actual hazard during a driven, lossy passage. A dynamically changing profile, component imbalance, thermal activation, imperfect atom counts and delayed detection all matter. The stationary proof is local and concerns the single locked field. The rate estimate assumes the leading cubic model with an explicit multiplier. The bounds exclude no process outside the specified window. Establishing an above-threshold event sample and testing its dependence on atom number remain experimental tasks.

## Reproduce

Read [proof.md](proof.md) for definitions, assumptions, derivations, the verification argument and sources. Run [verify_all.py](verify_all.py) from this directory with Python 3.10 or later.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The expected stdout is [verification_output.txt](verification_output.txt). To compare without writing another file, run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp verification_output.txt -
```

The program uses standard-library integer and rational arithmetic in one process, with no network access or input files. It checks the differential-equation enclosures and numerical inequalities, then requires eight specific negative controls to fail. The analytical implications and physical assumptions are documented in the proof and remain subject to review.

## Public checks

On 30 December 2026 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-008406/) listed the problem as open. Searches of [the public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) across titles, bodies and comments for `PC-8406`, `PC-08406`, `PC-008406` and the phrase “metastable Bose-mixture droplet” returned no matches. The literature comparison in the proof identifies the claims advanced here. A search cannot guarantee priority. No submission was made.

