# PC-13065 · A sharp lower bound on flavor-changing Higgs and top decays

**Status — Partial Result**

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What follows from a single flavon

Consider a tree-level Froggatt–Nielsen model with one complex singlet, a restricted scalar portal and one nonnegative additive power per Yukawa entry. If the three left-handed quark charges are distinct integers, quark mixing forces a minimum amount of flavor change. Arbitrary right-handed rotations cannot eliminate it.

Let $\mathcal W$ be the dimensionless weighted sum of the four flavor-changing Higgs widths and two top widths defined in [the proof](proof.md), Eqs. (1) and (4). For $0<\kappa_V<1$ and any unitary CKM matrix within the magnitude intervals in Section 6,

$$
 \mathcal W\ \ge\ 0.052035532291
 \left(\frac{\kappa_3-\kappa_V^3}{1-\kappa_V^2}\right)^2 .
$$

For left charges $(3,2,0)$ the uniform coefficient improves to $0.057151349464$. At one exactly specified complex CKM matrix the optimal coefficient for these charges is between $0.057871914886348$ and $0.057871914886349$. Optimality allows unrestricted complex coefficients and free integer right charges. The small interval measures computational precision.

The proof also gives a necessary and sufficient test using phase-resolved Yukawas, predicts the higher local Higgs contacts, and exhibits an extra operator that can erase the bound. The charges and fundamental coefficients remain inputs. The result does not establish which dynamics nature uses or provide a joint fit.

## Verification

Run from this directory with Python 3.9 or later.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[The verifier](verify_all.py) uses only the standard library, one thread and no network. It checks polynomial identities, exact rational certificates for three global minima, a complex reconstruction example and interval bounds on illustrative widths. All positive checks pass and **14 negative controls** fail as intended. [Expected stdout](verification_output.txt) is provided for byte comparison. The analytic inequalities and existence proof are in [proof.md](proof.md).

## Public record

The [live problem PC-013065](https://openrsi.foundation/openrsi-physics/commons/p/PC-013065/) and the [public catalogue](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/problems/index.csv) listed the problem as open when checked on 2026-12-30. Searches of [Physics Commons issues](https://github.com/OpenRSI-Foundation/physics-commons/issues) for `PC-13065`, `PC-013065`, `PC-0013065` and the title phrase returned no matching issue. This check cannot establish research priority. Section 10 compares the proposed result with related work.

