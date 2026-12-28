# Sources for PC-12691

## Record under review

- [Physics Commons catalogue](https://openrsi.foundation/openrsi-physics/data/commons_founding.json), `no = 12691`, `id = PC-012691`. Snapshot marked `2026-12-24T09:56:37Z`, downloaded 28 December 2026.
- Status `partially_resolved`, verification `expert`, literature check dated 5 December 2026.
- SHA-256 of the UTF-8 `statement` field: `0b89bd327bda0c49c8b427c6631755f73419815985b81bd52d567cfeff009bb6`.
- The raw ratio appears in both `statement` and `still_open`.

## Papers

The arXiv PDFs were read. The journal PDFs were not opened, so page numbers refer to arXiv. Publication dates come from Crossref, except for Karsa et al., where the journal reference comes from the arXiv record.

| Paper | Version read | Used for |
| --- | --- | --- |
| Assouly, Dassonneville, Peronnin, Bienfait, Huard, *Quantum advantage in microwave quantum radar*, Nat. Phys. 19, 1418 (29 June 2023) | arXiv:2211.05684v2 | p. 1: exponent as a limit, and the classical, pairwise and optimal exponents. p. 2, Eq. (1): exponent from signal means and deviations. p. 4: κ = 3.02(8)·10⁻², N_S = 3.53(4)·10⁻², N_N = 10.8(3) |
| Angeletti, Shi, Lakshmanan, Vitali, Zhuang, Phys. Rev. Applied 20, 024030 (11 August 2023) | arXiv:2303.18206v1 | p. 3: exponent as a limit. Eq. (8): coherent-state exponent |
| Tan et al., Phys. Rev. Lett. 101, 253601 (18 December 2008) | arXiv:0810.0534v1 | p. 3: Eq. (6) and the convergence sentence, coherent-state moments, Eqs. (11)–(14), Fig. 1 parameters |
| Karsa, Fletcher, Spedalieri, Pirandola, Rep. Prog. Phys. 87, 094001 (2024) | arXiv:2310.06049v3 | p. 6: Eqs. (15)–(17), 6 dB and 3 dB factors |

The first, second and fourth papers are listed on the card.

## Conventions

- `N_N` in Assouly et al. is the card's `N_B`.
- `E_cl = κN_S/(4N_B)` is the bright-noise form. The exact coherent-state exponent, `κN_S(√(N_B+1) − √N_B)²`, is smaller. Using the larger value makes the ceiling higher and the challenge harder to pass.
- With the central parameter values, `E_cl` evaluates to 2.47·10⁻⁵ here. The paper reports 2.1(1)·10⁻⁵. The verifier uses the formula and the rounded parameters as a witness point. It does not re-derive the paper's calibrated value, and a lower ceiling would only make the false passes easier.

## Prior reports

Searched all issue states in `OpenRSI-Foundation/physics-commons` on 28 December 2026. See `log.md`. No report of this defect was found. Related but different:

- #4834, accepted partial result on this card. Not affected.
- #4530 and #6219, challenges on PC-1420. They concern the background convention and a reported ratio.
- #2112, challenge on PC-385. It concerns the listed remaining question.
