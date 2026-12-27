# Sources and duplicate check

Accessed on 28 December 2026 in Taipei, 27 December UTC. All times below use UTC.

## Problem and scope

- [Physics Commons PC-6810](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6810) is the public page. I read the complete statement from the [public catalogue](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) at `problems[]` where `id == "PC-006810"`. The snapshot reported `generated = 2026-12-24T09:56:37Z`, 11,261 cards, and `checked = 2026-12-01` on this card. The statement permits inter-pass spatial transformations without defining an external storage mode. The entry point specifically asks for two lossy pixels. The card lists expert review and includes solution #6984.
- The [repository index](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/problems/index.csv) was used for screening. GitHub returned blob identifier `48346333279831f10af2b812dad610ffda90f71a`. The [challenge form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/challenge-problem.yml) had blob identifier `1d207e444a630d8ad3f532a50a5e47de800b13b1`.
- This concerns the admissible probe paths. No ranking, chronology of a record, checker verdict or hidden data is needed.

## Primary papers opened directly

1. S. A. Koppell, Y. Israel, A. J. Bowman, B. B. Klopfer and M. A. Kasevich, [Transmission Electron Microscopy at the Quantum Limit](https://arxiv.org/pdf/2201.09183). [Preprint](https://arxiv.org/abs/2201.09183) posted 23 January 2022. [Publication record](https://cris.tau.ac.il/en/publications/transmission-electron-microscopy-at-the-quantum-limit/) gives *Applied Physics Letters* **120**, 190502, 9 May 2022, DOI 10.1063/5.0086148. Figure 1 on page 2 distinguishes interferometry and microscopy. Section IV on page 5 discusses inter-pass transformations, the spatial variation of tolerable damage and adaptation between probes.
2. S. A. Koppell and M. A. Kasevich, [Optimal Dose-Limited Phase Estimation without Entanglement](https://arxiv.org/pdf/2203.10137). The [version history](https://arxiv.org/abs/2203.10137) gives 18 March 2022 for v1 and 22 November 2024 for v2. See equation (9) on page 2 and Section III, especially Figure 1 on page 3. A chain interferometer can couple a reference path back into a specimen path. Its single-phase dose efficiency uses expected incident encounters. Our comparison derives both values from scratch for the phase difference, with expected inelastic events charged per pixel. Conversion from incident encounters to expected losses multiplies by $1-\eta$ for each pixel.

The papers establish the physical context. The example does not attribute the numerical gap or the two-pixel formulas to either paper.

## Prior work and issue history

Qingyun Qian submitted [issue #6984](https://github.com/OpenRSI-Foundation/physics-commons/issues/6984) on 24 December 2026. The [pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/69d0def3f40cfad8504e9e9ee1e415abccb56a3c/problems/PC-006810-result/proof.md) distinguishes storage from compulsory specimen encounters and specifies local contrast estimation. Its [public check](https://github.com/QingyunQian/OpenProblemHunter/blob/69d0def3f40cfad8504e9e9ee1e415abccb56a3c/problems/PC-006810-result/check.py) evaluates a long train of amplitudes. The finite example here uses one extra mode and 15 passes. I read the [intake](https://github.com/OpenRSI-Foundation/physics-commons/issues/6984#issuecomment-8046703521) and [acceptance](https://github.com/OpenRSI-Foundation/physics-commons/issues/6984#issuecomment-8056295657) comments. The latter records AI-checked acceptance on 25 December. Neither specifies a card amendment.

I searched `OpenRSI-Foundation/physics-commons` issues with all states included and repeated the two primary searches separately for open and closed issues. The GitHub search connector implements all states by omitting the state filter.

| Search | Open | Closed |
|---|---:|---:|
| [`is:issue "PC-6810"`](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-6810%22) | 0 | 1, solution #6984 |
| [`is:issue "PC-6810" "[Challenge]"`](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-6810%22%20%22%5BChallenge%5D%22) | 0 | 0 |

Title searches combining the challenge tag with `PC-6810` or `6810` also returned zero. Searches for the padded identifier, for challenge titles containing `inter-pass`, and for the challenge label with `multipass` or `lossless reference` found no match. A comment search for `PC-6810` returned #6984 only. I found no earlier challenge or maintainer fix for this ambiguity.
