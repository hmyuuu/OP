# PC-3715 · Device-independent key from PPT states

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Substantial Partial Result · Improved achievable rates.** Bound entanglement can yield device-independent key in the sequential setting of the card. The [28 December 2026 preprint](https://hexagonmath.org/2612.10648v1) already gives an operational counterexample. The contribution here is a quantitative strengthening with a self-contained proof of security against arbitrary sequential quantum devices with memory.

| Honest source | Achievable bits per supplied pair |
|---|---:|
| Same state and measurements as [the prior Theorem 1](https://hexagonmath.org/pdf/2612.10648v1), previously $6\cdot10^{-85}$ | $10^{-49}$ |
| Second rank-four PPT state of two qutrits | $10^{-46}$ |
| Entire trace-distance ball of radius $10^{-23}$ around a specified full-rank noisy state | $4\cdot10^{-47}$ |

The proof bounds the information cost of disclosing a random sample of public records. Per selected position this cost is linear in the sampling probability for fixed controller parameters. Along the same state family the rate guarantee improves from $\Omega(k^{-81/14})$ to $\Omega(k^{-15/4})$. All supplied pairs count, including tests and omissions.

The rates are asymptotic and very small. The controllers use private inputs and enforce that both answers are final before drawing new questions. The proof leaves open the fixed-input capacity and the variant allowing unrestricted joint measurements on complete question words.

## Reading and reproduction

[proof.md](proof.md) states the theorem and laboratory assumptions in §1, defines the protocol in §3 and §7, proves the matrix and sampling estimates in §§4–6, and gives the exact constants in §9. The final section derives the scaling law.

Run the standalone [verifier](verify_all.py) with standard Python 3. It needs no packages, files or network access.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

Compare with the [saved stdout](verification_output.txt) byte for byte. A successful comparison prints nothing.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

The verifier checks all three finite certificates by exact algebra and rational intervals. It checks the projector order in (9), all 48 deterministic strategies and the protocol constants. Each of ten negative controls must fail for its specified reason. The analytic security argument is in the manuscript and has not been machine-formalized.

## Public record checked 30 December 2026

The [live Physics Commons card](https://openrsi.foundation/openrsi-physics/commons/p/PC-003715/) displayed open, last checked 5 December 2026. Read-only searches of [the public issues](https://github.com/OpenRSI-Foundation/physics-commons/issues) across titles, bodies and comments, including closed records, found no competing submission under PC-3715, PC-03715 or PC-003715. The first search returned [review #3725](https://github.com/OpenRSI-Foundation/physics-commons/issues/3725) about PC-5702 because the submission it reviews has issue number 3715. Searches for “device-independent secret key” and “revised Peres” returned no matches.

The card's status predates [Hexagon 2612.10648v1](https://hexagonmath.org/pdf/2612.10648v1). That work supplies the original positive result, state family, protocol design and sampling framework used here. The comparison concerns explicit lower bounds in that version. No first-resolution or optimality claim is made.

