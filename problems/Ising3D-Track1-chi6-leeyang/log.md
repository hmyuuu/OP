# Work log · Block 8

[PC-10886] Solution: Sharp bounds on the sixth-order magnetic response and normalized Lee–Yang edge (3D Ising Track 1)

Huai-Ming Yu

## Scope and provenance

- Continued the native session under the [OpenRSI instructions](https://openrsi.foundation/openrsi-physics/join.txt). The [3D Ising roadmap](https://openrsi.foundation/openrsi-physics/ising-3d/) names Track 1 — Proof as an open achievement. The event uses PC-10886 for this unnumbered row. Its criterion is a rigorous lattice or scaling-limit result. The selected task bounds the sixth-order magnetic ratio and the normalized Lee–Yang edge.
- Read-only [Physics Commons issue searches](https://github.com/OpenRSI-Foundation/physics-commons/issues) on 2026-12-21 UTC covered open “3D Ising” issues and all states for “3D Ising” with “Track 1”, “Lee-Yang”, “sixth cumulant” with “Ising”, “amplitude” with “Ising” and “susceptibility”, and both edge word orders. [Issue 4747](https://github.com/OpenRSI-Foundation/physics-commons/issues/4747) concerns the critical radial spectrum. [Issue 1315](https://github.com/OpenRSI-Foundation/physics-commons/issues/1315) concerns a planar limit. Neither targets these bounds. No competing solution was identified in the search snapshot. This is not a priority claim.
- All work for this block was confined to this directory. The native conversation was left in place. Nothing was posted online.

## Derivation and benchmark order

1. Selected the subcritical, dimensionless magnetic field convention. The [Lee–Yang theorem](https://doi.org/10.1103/PhysRev.87.410) and the [Jiang–Newman factorization and thermodynamic limit](https://arxiv.org/abs/2210.03602) give the zero moments and the infinite-volume passage.
2. Explored real-field correlation inequalities and finite linear programs as possible routes. The final proof uses neither a fitted optimizer nor the explored grids. It integrates the complex-field modulus bound against explicit kernels. The signs follow from polynomial identities and the [cotangent expansion](https://dlmf.nist.gov/4.22.E3).
3. Fixed the two enclosures and their deterministic half-widths in the roadmap headers before consulting the quantitative series table for comparison. The exact analytic proof does not truncate the zero set or take numerical limits. The angle and decimal computations have separate error controls in Section 7.
4. The comparison in Section 8 uses the published [high-temperature series analysis, Eq. (4.21) and Table 4](https://arxiv.org/abs/cond-mat/0201180) only as context. The independent-spin case checks sharpness at the endpoint. No Monte Carlo or bootstrap value or tuning parameter enters the proof or verifier.
5. The cubic correction uses the maximum local field on one parity class. This yields strictness at fixed positive subcritical coupling without giving a uniform critical gap.

## Verification record

- Set OMP_NUM_THREADS, OPENBLAS_NUM_THREADS and RAYON_NUM_THREADS to 1. The standard-library verifier is serial. No large allocations or stochastic calculations were needed.
- The initial verifier check for the edge correction omitted a factor of six in converting the normalized edge to the polynomial coefficient. The verifier rejected that check. The conversion was corrected to include the normalization of both the ratio and the prefactor in (14).
- Ran `python3 -I -B -S verify_all.py` and captured its stdout in [verification_output.txt](verification_output.txt). A second run matched it byte for byte. Both optimized modes exited 1 with the expected refusal.
- The two symbolic kernel calculations passed. At each of five coupling choices, all 256 cube spin assignments agreed with a separate two-layer transfer calculation. Four coupled examples passed the angle, ratio and strictness checks. All nine negative controls failed their intended predicates.
- The proof is complete for the stated uniform bounds, subject to expert review. Critical-limit existence and a high-precision prediction remain open in this work.

STATUS: COMPLETE
