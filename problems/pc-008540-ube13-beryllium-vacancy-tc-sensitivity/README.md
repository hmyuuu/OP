# PC-8540 · Be vacancies, U 5f occupation and superconductivity in UBe₁₃

**Partial Result** for [PC-008540](https://openrsi.foundation/openrsi-physics/commons/p/PC-008540/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main finding

The full 0.88 to 0.65 K shift can be produced in a two-orbital scattering model **with or without a change in the mean 5f occupation on either neighboring U**. An equal level shift changes each modeled count by about 0.721 electrons. A hopping change leaves both counts fixed and changes the coherence between sites. Both produce the same transition. These are conditional constructions, not measured occupation changes.

The model also rules out possibilities. The following results use a clean reference at the higher transition temperature and interpret the [source study's vacancy estimate](https://doi.org/10.1103/85bz-sslm) as at most 0.013 missing Be per U.

* **Magnetic evidence.** The red and green [Fig. S2(a) curves](https://arxiv.org/pdf/2609.19678#page=11) admit a common moment and Weiss temperature with one relative constant offset, to within 0.51% of each plotted curve over 200–300 K. If the difference at 300 K were entirely from independent changed U ground multiplets, it would need more than 9.47 U sites per vacancy. Each cage vacancy directly touches only two.
* **Loss of pairing attraction.** With positive additive local attraction, a fixed normal propagator and a clean logarithmic prefactor up to 100 K, removing even all attraction on the 11 nearest-neighbor U bonds incident on the two sites falls short of the full shift. Extending the response one U shell farther permits an explicit fit. This is a variational bound that allows a nonuniform gap.
* **Elastic scattering.** For a constant-magnitude gap, one active channel per defect fails for the full shift if the participating Sommerfeld coefficient exceeds 0.809781 J mol⁻¹ K⁻². At the 1.1 benchmark, one channel can explain the smaller red–green shifts of roughly 0.14 K in calorimetry and 0.12 K in transport. The paper's full span and the pair singled out for microscopy are different comparisons.
* **A test of the two-orbital explanation.** For the specified spherical model at 0.012 vacancies per U and the 1.1 benchmark, the full shift requires less than 26.5% of the original active-orbital spectral weight at the Fermi energy to remain locally in the wide-band resonant-level realization. Section 5 also gives two separated intervals of compatible phase-sum charge. Relating that charge to a uranium occupation requires additional assumptions.

The [proof and data analysis](proof.md) state the hypotheses, derive the bounds, give the two Hamiltonian changes and describe how to test them. No defect DFT plus dynamical mean-field calculation or material-specific mechanism identification is claimed. The vacancy dose, participating density of states, impurity matrix elements and irreducible pairing response still require independent determination.

## Reproduction

Run in this directory using Python 3.9 or newer.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) uses only the standard library in one process, offline. The [recorded stdout](verification_output.txt) is the exact output of that command. The final lines require nine deliberate mutations to be rejected for their expected reasons. Numerical enclosures concern specified inputs and the published drawing. They do not measure experimental uncertainty. Appendix A documents the vector-coordinate extraction. Appendix B explains the arithmetic and dependencies.

## Scope of the priority check

On 2026-12-30 the live card was open. Read-only searches of [Physics Commons issues](https://github.com/OpenRSI-Foundation/physics-commons/issues) returned no match for PC-8540, PC-08540 or PC-008540. A UBe13 search found [a different problem about Th substitution](https://github.com/OpenRSI-Foundation/physics-commons/issues/11154). The source and related literature are linked in the proof. This limited search cannot certify priority. The proposed contributions concern the specific data reanalysis, support and channel inequalities, and charge-resolved two-center inverse problem. Nothing was posted.
