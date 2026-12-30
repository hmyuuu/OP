# PC-11338 · Angular bounds from Euclidean lattice inputs

**Status — Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Physics Commons problem PC-11338](https://openrsi.foundation/openrsi-physics/commons/p/PC-011338/) asks for a first-principles calculation of inclusive one- and two-point energy correlators at a few GeV.

## Result

The [proof](proof.md) derives angular bounds from [lattice vacuum polarization](https://arxiv.org/pdf/2511.01623#page=28), a [lattice pion charge radius](https://arxiv.org/abs/2006.05431), analyticity and massive event kinematics. It gives the sharp minimum two-pion fraction in a specified relaxation with one Euclidean integral, and a dual characterization for multiple integrals. The numerical bounds assume isospin-symmetric three-flavor QCD and the simultaneous input ranges in section 8. Those ranges have no assigned confidence level.

For the broad response $7R(s)\,ds/((s+2)(s+9))$ with $s=Q^2$ in GeV², the one-point coefficient in $(1-a_{\mathcal E}P_2)/(4\pi)$ is at least **−0.482**. At least **9.13%** of the normalized ordered-pair EEC lies at angles of 90° or more, including at least **0.60%** exactly back-to-back. Self-pairs enter the normalization.

The response has long tails. Restricting it to **1–3 GeV** leaves only a $7.6\times10^{-9}$ certified back-to-back floor. Two explicit examples in the relaxation agree on all spacelike polarizations and the pion form factor yet differ by more than 0.74 in the EEC bin $-0.4\le\cos\chi\le-0.3$.

The full QCD angular distribution remains open. This analysis uses published extrapolations. It generates no new gauge ensembles and supplies no detector-inserted QCD measurement or collider-ready differential prediction.

## Verification

Run the following in this directory with Python 3.8 or newer.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) is offline, single-threaded and standard-library only. Exact fractions and outward-rounded intervals check the finite bounds, a saturation example, the common spectrum and angular ambiguity. Ten deliberate mutations must fail. [verification_output.txt](verification_output.txt) records stdout verbatim. The verifier does not audit the underlying lattice measurements or prove the physical hypotheses.

On 2026-12-30 the canonical card displayed open status. Searches of the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) for PC-11338, PC-011338 and PC-0011338 found no matches in titles, bodies or comments.
