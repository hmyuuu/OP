# PC-10314 · Backward proton DVCS

**Status — Partial Result**

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

[Proof and assumptions](proof.md) · [Live problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010314/)

The strict massless six-quark hard current is transverse at every order. For interior outgoing fractions its projected graphs have a common Feynman continuation to signed incoming fractions. Through one loop, an exhaustive power count controls simultaneous limits of fractions and loop parameters. Using the [published positive-fraction open-index pole identity](https://arxiv.org/pdf/2406.19994), the proof extends the cancellation against both three-quark operator counterterms to the signed convolution, including intersecting crossovers.

For an outgoing distribution amplitude bounded by $C(y_1y_2y_3)^\alpha$, $1/2<\alpha\le1$, the outgoing endpoint strip of width $\delta$ costs $O(\delta^\eta)$ for every $0<\eta<2\alpha-1$. The incoming transition distribution amplitude may contain smooth nonzero crossover values and the one-sided powers specified in §1 of the proof. The strip estimate applies to the vanishing power terms at their indicated faces. Smooth nonzero crossover values can contribute at leading order through the Feynman distribution.

The physical factorization conjecture remains open. This work does not establish the required regularity of proton matrix elements, suppress soft spectators, rule out Glauber exchange, or control the full longitudinal amplitude.

## Verification

From this directory with Python 3.10 or newer, run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[Verifier](verify_all.py) · [Captured stdout](verification_output.txt)

The single-threaded verifier uses exact integers and only the standard library, with no network or data files. It checks the light-cone spin masks, 288 labeled Born trees and 9,528 labeled one-loop cases. All 94,608 ray tests on nonempty masks pass. Seven mutations fail the required inequalities, including omission of fluctuation-pair powers and weakening the endpoint weights. These failures diagnose the bound, without implying divergence of a summed physical amplitude.

The computation verifies the finite lemmas in §§4–5. The analytic continuation, integration bounds and use of the external pole identity require the written argument. No partonic loop coefficients are fitted or recomputed numerically.

## Public record

The [canonical card](https://openrsi.foundation/openrsi-physics/commons/p/PC-010314/) showed open status on 2026-12-30. Searches of the public [Physics Commons issues](https://github.com/OpenRSI-Foundation/physics-commons/issues) under `PC-10314`, `PC-010314`, `PC-0010314` and the terms “backward” and “DVCS” returned no competing match.
