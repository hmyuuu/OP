# Sources

All pages were opened on 28 December 2026.

## The card

| Item | Location | What it shows |
| --- | --- | --- |
| PC-280 | [`data/commons/p/14.json`](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/d2075b3a7ff32ed5cfded620a5fcac0de90cac11/data/commons/p/14.json), key `PC-000280`, commit `d2075b3a7f` (10:18:33 UTC) | `statement` and `still_open` stop at 0.5751923676; `community_solutions` lists only #2323 |
| Live page | [PC-280](https://openrsi.foundation/openrsi-physics/commons/p/PC-000280/) | Same sentence |
| PC-1740 | [`data/commons/p/87.json`](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/d2075b3a7ff32ed5cfded620a5fcac0de90cac11/data/commons/p/87.json) | Same v_POVM; `community_solutions` lists #4156 and #5117 |
| Record of #5117 | [`PCR-5117.json`](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/d2075b3a7ff32ed5cfded620a5fcac0de90cac11/data/records/r/PCR-5117.json) | `builds_on`: PCR-2323, problem PC-280, relation `improves` |
| PC-104 | [Problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-000104/) | "Abundance of faint dwarf satellites around nearby galaxies" |

SHA-256 at commit `d2075b3a7f`:

- `14.json`: `f7e942608450f089e29b7350638e81737fb3ae8162ba52ca17643eb263839b1f`
- `commons_founding.json`: `20fa944af92810b4e88d383da9bcbd9b7ba4c5fa3f765a64a729a7ff26e9752c`

## The missing results

| Source | Location used | Status |
| --- | --- | --- |
| S. Petkov, [hexagon:2612.05955v1](https://hexagonmath.org/pdf/2612.05955v1), 22 Dec 2026 | Theorem 1, p. 2; Table 1, p. 3; Lemma 1, pp. 3–5; Proposition 1, pp. 5–6; Proposition 2, pp. 8–9; Lemma 2 and Theorem 2, pp. 9–11 | Unrefereed preprint |
| [Issue #5117](https://github.com/OpenRSI-Foundation/physics-commons/issues/5117) | Submitted 22 Dec; [accepted 23 Dec, 01:53 UTC](https://github.com/OpenRSI-Foundation/physics-commons/issues/5117#issuecomment-7975577585) | AI-checked, grade B |
| [Certificate data](https://github.com/SamPetkov/werner-povm-locality/tree/3210b9574554181f20e8f144c485ac29ca266852/verification/data) | Three files; hashes are in `verification_output.txt` | Read as data |
| X. Huang, [issue #4156](https://github.com/OpenRSI-Foundation/physics-commons/issues/4156) | Theorem 2; submitted 20 Dec; [accepted 21 Dec, 17:07 UTC](https://github.com/OpenRSI-Foundation/physics-commons/issues/4156#issuecomment-7920131731) | AI-checked, grade A |

The catalogue's check of #5117 used a float scan of all orbits and exact checks on 81 orbits. It did not rerun the full exact replay or compile the Lean files. The preprint's Table 1 calls #4156 "Pending". That was its status when the preprint was written.

## Results already on the card

- D. Goel, [hexagon:2612.01720v1](https://hexagonmath.org/pdf/2612.01720v1), 13 Dec 2026. Theorem 1.4 gives G×G at 627669/1118930 > 0.56095466 from R₀ = 0.6888.
- D. Titov, [issue #2323](https://github.com/OpenRSI-Foundation/physics-commons/issues/2323), accepted 17 Dec 2026. U(U(0.6888)) > 0.5751923676.
- B. Chen, [issue #780](https://github.com/OpenRSI-Foundation/physics-commons/issues/780). The title says "[Problem 104]" and the body names `frontier-werner-povm-bell`.

## Background

- Y. Zhang and E. Chitambar, [arXiv:2309.09960](https://arxiv.org/abs/2309.09960). Local model for all POVMs at visibility 1/2.
- M. J. Renner, [arXiv:2309.12290](https://arxiv.org/abs/2309.12290). The same bound, independently.
- F. Hirsch et al., [arXiv:1609.06114](https://arxiv.org/abs/1609.06114), Quantum 1, 3 (2017). The earlier value 0.4553.
- S. Pokutta, [Lemmata entry, 14 Dec 2026](https://github.com/ZIB-IOL/lemmata/blob/b44b8f3a5aba458a114655fc99d8528e7c15720c/docs/grothendieck-lower-bounds/index.md). 1.44434386422 < K_G(3) < 1.445215237167. Unrefereed.
