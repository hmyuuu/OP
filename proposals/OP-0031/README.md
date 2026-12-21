# Transmission eigenvalues at a cloak’s material pole

This is a local draft of one Physics Commons **[New problem]** issue. It asks whether the complex interior transmission spectrum of a fixed Drude–Lorentz cloak accumulates at its positive-real-part pole. The target is [Cakoni, Hovsepyan and Vogelius, *Journal de Mathématiques Pures et Appliquées* 182 (2024), 285–318](https://doi.org/10.1016/j.matpur.2023.12.001), Conjecture 3.2 in the [matching manuscript](https://arxiv.org/pdf/2304.09461#page=7).

## Contents

- [proposal.md](proposal.md) follows the [Physics Commons issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml). It gives the full transmission problem, quantifiers and standards for either answer.
- [sources.md](sources.md) traces the equations to the primary article, records the access limits and checks two papers that cite it.
- [log.md](log.md) records the search and duplicate checks, including related proposals and the distinction in each case.
- [verify_all.py](verify_all.py) and [verification_output.txt](verification_output.txt) contain an offline test and its exact console output.

## Reproduce

From this directory with Python 3.8 or later, run

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -I -B -S verify_all.py
~~~

The script reads the adjacent proposal. It uses only the standard library and exits nonzero for a baseline failure or a missed negative control. Its text checks are specific to this draft. An intentional change of notation can require updating a corresponding check.

The script verifies the template and key formulas, checks the pole equation and radial Jacobian with exact fractions, and evaluates three independently located sample points in the paper’s two-dimensional setting. A local Taylor expansion and a separate fourth-order Runge–Kutta integration must both give small normalized boundary mismatches. Twelve invalid controls must be rejected. The printed frequencies are rounded for display. The full inputs are in the script.

These checks cannot certify an eigenvalue, an infinite sequence or a literature search. The proposed problem needs a proof or rigorous counterexample. The uniqueness assessment is dated and subject to indexing delays.

## Before any public use

Nothing was posted. The draft leaves contributor identity, licensing and credit consent for the authorized proposer. No consent is inferred. No public materials or trajectory link was created. The search log records checks. It contains no session export.
