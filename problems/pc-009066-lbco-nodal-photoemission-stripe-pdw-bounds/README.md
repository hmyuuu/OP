# What the nodal spectra of one-eighth-doped LBCO can resolve

**Partial Result · PC-9066 · PC-009066**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

At the most nodal published cut, **over 17% of the signal at the marker nearest the chemical potential must come from inside ±20 meV**, even without knowing the width of a single Gaussian energy response. This tests a hard spectral gap. A broad pole displaced below the chemical potential can satisfy the bound.

The calculation uses 140 marker heights from four unsymmetrized EDCs at 21 ± 2 K in [the experimental supplement, Fig. S4a](https://static-content.springer.com/esm/art%3A10.1038%2Fnphys1159/MediaObjects/41567_2009_BFnphys1159_MOESM6_ESM.pdf). It allows a 1.5 meV zero-point offset and a chosen error of 10 plot units per marker, roughly 3% of peak height. This is a sensitivity test on plotted data. Raw counts and statistical uncertainties were unavailable.

* If the 18 meV resolution is Gaussian FWHM, the positive-energy wing on **each** cut rules out a 42 meV damping floor for static stripe Hamiltonians under the stated assumptions. Applying the same phenomenological linewidth to every folded state is a testable choice.
* With a fitted wider response of about 25.08 meV FWHM, two explicit period-eight models with magnetic stripes and pure PDW pairing each match all 140 markers within that tolerance. One has an undamped zero-energy arc. The other has a d-wave-like projected splitting. Their occupied profiles differ by less than 7 plot units at all energies on the four cuts at 42 meV damping.

The extra blur has no independent calibration. The constructions use flexible momentum-dependent bond fields and impose the splitting in one model. They establish an ambiguity of near-node data in this class. They do not select a microscopic state, fit the whole Fermi surface or determine the minority superconducting fraction.

## Files and reproduction

| File | Contents |
|---|---|
| [proof.md](proof.md) | Data extraction, inequalities, spectral witnesses, Hamiltonian construction, assumptions and error analysis |
| [verify_all.py](verify_all.py) | Standalone verifier with the transcribed marker coordinates, rational model parameters and nine negative controls |
| [verification_output.txt](verification_output.txt) | Exact standard output of the verification command |

Run in this directory with Python 3. The reference run used Python 3.14.7. No packages, network, external data or worker processes are required.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The verifier uses rational arithmetic and bounded fixed-point evaluation. A successful run rejects all nine mutations before printing PASS. The graph transcription and physical assumptions require separate review. Section 1 of the proof gives the PDF fingerprint, object, tick coordinates and selection rule.

## Scope check

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-009066/) showed open. Searches of [the public repository](https://github.com/OpenRSI-Foundation/physics-commons/issues) in titles, bodies and comments returned no matches for the three quoted spellings PC-9066, PC-09066 and PC-009066. A separate LBCO search included a [different card on interlayer coupling](https://github.com/OpenRSI-Foundation/physics-commons/issues/11862). The search is dated and cannot establish priority. Nothing was submitted online.
