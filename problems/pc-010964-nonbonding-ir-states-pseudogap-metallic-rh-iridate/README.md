# PC-10964 · Testing a nonbonding Ir explanation of the Rh pseudogap

**Status — Partial Result**

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

A single residual line shape fails a quantitative test on the
[published 15% Rh photoemission curves](https://arxiv.org/pdf/1907.01247#page=6)
under the metallic ordering assumption in [the proof](proof.md).
The microscopic origin in the material remains open.

* **Spectra.** If each itinerant contribution rises weakly through three
  specified energy observables, adding one common nonnegative Ir shape
  with adjustable intensity forces two normalized losses to sum to at
  most one. The digitized X and crossing pair gives **1.212**. The lower
  bound remains above one when each window mean and each zero level
  varies by three pixels. This is a sensitivity test on a figure.
  Two residual shapes fit the reduced observations.
* **Exact random supercell.** For all 1,140 placements of three Rh ions
  on a 20-site model, 14 independent Ir combinations cancel direct
  hopping into Rh. Only 2–8 span invariant Ir-only states. Their mean
  unfolded spectrum is zero at X and has mass 2/19 at zero energy at
  the clean crossing. A large projection at X can therefore coexist
  with zero separate spectral weight.
* **Large samples.** Exact Ir-only eigenstates disappear with high
  probability for generic diagonal hopping in the noninteracting
  model. With local interactions a spectral-moment inequality bounds
  the weight of any additive contribution supported on the direct
  hopping kernel. At the illustrative ratios β = 3/4 and U/t = 6 the
  asymptotic upper bound is 0.69605 per site per pseudospin.

The calculation uses a projected doublet and illustrative parameters.
It does not isolate a residual band in the actual compound, reproduce
the full measured line shapes, or eliminate disorder and short-range
antiferromagnetic correlations. The bounds allow mixed or dispersive
Ir resonances.

## Verification

Run with Python 3.10 or later in this directory.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) is a single-threaded, standard-library,
offline verifier using integers and rational numbers. It checks the
transcribed coordinates' consequences, error-box extrema, supercell
subspaces and resolvents, local probabilities on a 41-site neighbourhood,
and numerical bounds. It rejects 11 negative controls. The expected
exit code is zero and [verification_output.txt](verification_output.txt)
contains the exact standard output. The figure transcription procedure,
assumptions, analytic proofs and unresolved questions are in
[proof.md](proof.md).

## Public record

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-010964/)
was marked open. Searches of public
[Physics Commons issues](https://github.com/OpenRSI-Foundation/physics-commons/issues)
found no match for PC-10964, PC-010964, PC-0010964 or “nonbonding Ir”.
These searches do not establish priority.

