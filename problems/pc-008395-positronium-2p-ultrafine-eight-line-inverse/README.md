# PC-8395 · Resolving the positronium 2P ultrafine interval

**PC-008395 · Partial Result · 2026-12-30**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**The experimental value remains open.** This work establishes what a specified set of microwave line centers could determine in a static crossed-field model. Every spectrum used in the verification is synthetic. The 74 kHz example is an injected test value.

## Main result

A magnetic field makes the spin-changing line visible but shifts the levels one wants to measure. A transverse electric field, including a motional field, also shifts the initial state. The proposed experiment selects one triplet-like 2S eigenstate and records three linear microwave polarizations at a common field pair.

The [proof](proof.md) derives an inverse from eight frequencies. It recovers the field-free singlet minus weighted triplet interval while fitting the transverse Stark coupling and three independent magnetic matrix elements. A spin-independent axial shift must be separately bounded. A contraction argument proves existence, local uniqueness and error bounds over a specified neighborhood of spectra near 400 G. The argument makes no use of a QED prior on the interval.

* **What six lines miss.** Two models can give exactly the same six frequencies and intervals over 74.68 kHz apart when one magnetic coupling ratio can differ from unity by ±40 ppm. Two additional lines remove this ambiguity within the certified neighborhood.
* **Precision needed.** For the example data, with the axial shift uncertain by ±0.1 kHz, the eight-line worst-case radius crosses 37 kHz between 2361 and 2362 Hz of total error per line. With both magnetic ratios known to ±10 ppm about unity, the six-line threshold lies between 8617 and 8618 Hz. These sharp bounds assume independent rectangular input errors at the specified data. No experimental uncertainty has been achieved here.
* **A check between scans.** An unused strong line in one polarization and a selected line in another share the leading Stark shift. The exact difference is positive and below 622 Hz throughout the wide eight-line domain. This prediction tests consistency once measurement and model errors are included.
* **Why centers matter.** An ideal Lorentzian example shifts one visible maximum by 51.423 kHz. A ten-sample discriminator bounds the modeled neighbor bias below 0.25 kHz under explicit assumptions. Its worst-case noise cost is high.

The main experimental gaps are preparation of the required spin state, matching the rest-frame fields and velocity classes across scans, controlling shifts outside the assumed Hamiltonian, and achieving the total line errors. The separate complex-pole and profile estimates cover only their stated models. The analysis does not establish experimental feasibility or claim a new measured bound.

## Reproduce

Run from this directory with Python 3.9 or newer. The [verifier](verify_all.py) uses only the standard library and one thread. It reads no input files, accesses no network and uses rational and outward-rounded interval arithmetic.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The full expected stdout is in [verification_output.txt](verification_output.txt). To compare without writing another file, run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

A successful run rejects all eight negative controls. The verifier independently generates and isolates eigenvalues, checks the inverse certificates, bounds transition strengths and pole shifts, tests the unused line, and evaluates the precision thresholds. The proof supplies the mathematical derivations and distinguishes those checks from the assumptions about physical spectra.

## Relation to the open problem

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-008395/) was open and required new measurements when checked on 2026-12-30. A search of [public repository issues](https://github.com/OpenRSI-Foundation/physics-commons/issues) across titles, bodies and comments under PC-8395, PC-08395 and PC-008395 returned no direct match. A broader positronium search found other topics. The search cannot establish priority conclusively.

The [2025 spin-changing experiment](https://doi.org/10.1103/trnb-hgr6) discussed unresolved components and limitations of extracting their strengths. The [2026 triplet measurement](https://doi.org/10.1103/668h-zh4w) still reported a 0.48 MHz statistical uncertainty. Neither supplies the matched spectra required here. The contribution is the specific inverse, its failure with fewer inputs, and quantitative checks for a future experiment. Related theory and experimental sources are linked in the proof.
