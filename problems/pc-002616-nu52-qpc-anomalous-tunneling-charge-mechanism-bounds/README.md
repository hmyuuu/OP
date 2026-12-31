# PC-2616: tunneling charge above e/4 at nu = 5/2

- **Problem:** PC-2616 (PC-002616), https://openrsi.foundation/openrsi-physics/commons/p/PC-002616/
- **Classification:** Partial Result
- **Sole contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

The card asks whether `e/2` tunneling, correlated `e/4` tunneling, or edge dynamics explains the excess charge. This work tests all three against the published data of Dolev et al. (arXiv:0911.3023). It does not identify the microscopic mechanism.

1. **`e/2` tunneling is not enough.** If the largest tunneling charge is `Q`, the extracted charge obeys `e* <= Q/t`. All six published points with `t > 0.85` at ~10 mK exceed the `e/2` ceiling (combined 5.4 sigma if the errors are independent).
2. **Scaling crossovers are not enough.** For a fixed tunneling amplitude, `T^2 G(T)` cannot decrease. So a channel can lose at most a factor 2.73 from 46 to 76 mK. The data need at least 13.
3. **The accepted fit gets its temperature dependence from its amplitudes.** The model of Carrega et al. (arXiv:1102.5666) is reproduced within 0.04e. With amplitudes frozen it gives 0.41e at 86 mK. The measured value is 0.26e.
4. **Some topological orders are excluded for that scenario.** Leading, mound-like `e/2` tunneling is impossible for the Pfaffian, PH-Pfaffian and K = 8 orders under the same renormalisation rules. The anti-Pfaffian needs `g_n > 5/2`.
5. **The published 0.15e at high bias comes from using the local transmission.** With the integrated current, `e*` falls from 0.96e to 0.31e and stays above `e/4`.
6. **Simple heating fits, then fails.** Pure `e/4` tunneling plus about 0.5 mK of heating fits the 10 and 46 mK data with one parameter. It fails at 76 mK and at high bias. Heating that saturates is still possible.

Correlated tunneling of several `e/4` charges is still possible. It needs charges above `e/2`, and its amplitude must fall with temperature and saturate with voltage. A cross-correlation measurement can separate it from heating (`proof.md`, Section 5).

## Limits

- The noise relation used is proved only for chiral edges. It is assumed for edges with upstream modes.
- The tunneling theory is lowest order.
- The data are digitised from figures. The calibration of `t` cannot be checked independently.
- Result 2 assumes that the constriction setting was the same at 46 and 76 mK.
- I found no earlier publication of these results, but the literature search was not exhaustive.

`proof.md`, Section 7, gives the full list.

## Files

- `proof.md`: theorems, proofs, data tables, gaps, references
- `verify_all.py`: verifier, standard library only, data embedded, no network
- `verification_output.txt`: its exact output

## Run

    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py

It takes about 3 seconds: 33 checks, 12 of them negative controls. Part A uses exact rational arithmetic. The other parts use floating point with stated tolerances, not interval arithmetic. The proofs of Theorems 1 and 2 are analytic; the script tests them on grids.
