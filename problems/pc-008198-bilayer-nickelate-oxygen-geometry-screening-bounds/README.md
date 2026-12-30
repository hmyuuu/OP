# Which oxygen patterns could hide superconducting stiffness in a bilayer nickelate film?

**Partial Result** for [PC-8198 / PC-008198](https://openrsi.foundation/openrsi-physics/commons/p/PC-008198/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Finding

A finite film can carry current from one end to the other while screening very little magnetic flux. **Where the weak regions lie can matter even at fixed local stiffness values, area fractions and spatial period.** The calculation bounds that effect for two winding models based on the [reported two-coil apparatus](https://doi.org/10.1093/nsr/nwag151).

In a constructed pair of 5 mm square films, 1% of every cell has the same very low, finite stiffness. The other 99% has approximately the conventional 26 K BKT jump stiffness. Both films have an uninterrupted strong path along the same direction.

| Arrangement of weak material | Certified fraction of the bare real signal screened |
|---|---:|
| One centered disk per cell | Over 33% |
| Bands running across the film | Under 4.1% in magnitude |

The numbers are **model bounds**. No such oxygen map was measured. The calculation includes magnetic fields leaking around the film and allows unequal coil distances.

## Test against the published trace

[Supplementary Fig. S6](https://pmc-oa-opendata.s3.amazonaws.com/PMC13218385.1/nwag151_supplemental_file.docx) gives a normalized real signal within about 2% of its plateau near 26 K. The reported 23 K marker uses the imaginary component. The analysis assumes a calibrated absolute shielding fraction of at most 5% at 26 K. This requires a bare reference, adequate alignment, a known footprint and linear response. The published normalized trace alone cannot establish all of these conditions.

Under those assumptions, the results give three ways to test candidate explanations.

* **Isolated oxygen defects.** Even completely inactive patches leave over 10% shielding if each fits inside the inner two thirds of a disjoint disk of radius at most 10 μm and the surrounding material retains the benchmark stiffness. This excludes that geometry under the 5% limit. The proof also gives spatially weighted bounds for maps of finite contrast.
* **Uniform phase stiffness.** A uniform film with dissipative-to-inductive admittance ratio at most one must have less than 8.4% of the 26 K jump stiffness. Intrinsic phase fluctuations that keep the stiffness low remain viable.
* **Straight step weak links.** For the ideal periodic Josephson model with 250 nm pitch, the line critical current would need to be below 0.493 A/m. The proof derives bounds at two other pitches and specifies the bias and geometry assumptions.

The result addresses the link between transport and screening. The underlying paper does not establish that the coil trace belongs to either named transport sample. The calculation neither recovers a pairing temperature from resistance nor identifies which oxygen sites control the transition. Deciding whether oxygen dominates the total width still requires matched oxygen, structural and coherence data on the high-onset films.

## Files and reproduction

* [proof.md](proof.md) gives the data audit, physical assumptions, proofs, comparison with prior work, calculations and a same-film test.
* [verify_all.py](verify_all.py) is a standalone, offline, single-process Python 3.9+ verifier using integer and rational enclosures.
* [verification_output.txt](verification_output.txt) contains the complete standard output, including eight deliberately failing mutations. Successful rejection of all eight is required.

From this directory, run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

To compare the resulting bytes with the record, run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The verifier integrates the low-frequency kernels with exact polynomial arithmetic, encloses their tails analytically and checks 4,385 gap cells for each winding. The input plot coordinates are transcribed in the source. The paper, instrument calibration and analytical lemmas require independent review.

## Public status check

On 2026-12-30 the live card showed open status. Searches in the public Physics Commons repository returned no matching issues for [PC-8198](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-8198%22), [PC-08198](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-08198%22) or [PC-008198](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-008198%22). This check does not establish priority. The proposed contribution is the finite-film exclusion test and matched spatial construction, with prior experimental and numerical work distinguished in the proof.

