# Sources and audit coverage

Accessed 22 December 2026 in Taipei. All links below identify public materials. No gated packages or private tests were used.

## PC-7697 source chain

- The [live HTML page](https://openrsi.foundation/openrsi-physics/commons/p/PC-007697/) and [JSON entry keyed by PC-007697](https://openrsi.foundation/openrsi-physics/data/commons/p/384.json) agree on the reference to Sec. V.C, the enforced star spaces and the fourfold ground space. The JSON field `checked` is 2026-12-05. This audit concerns the definition of the Hamiltonian. It makes no record or publication-priority claim.
- [Kastoryano, Lucia and Pérez-García](https://arxiv.org/pdf/1709.07691), *Locality at the boundary implies gap in the bulk for 2D PEPS*, PDF pp. 3 and 29, reference 19. The [version history](https://arxiv.org/abs/1709.07691) dates v1 to 22 September 2017 and v2 to 14 December 2018. This is the card’s listed source for the gap question.
- [Schuch, Poilblanc, Cirac and Pérez-García](https://arxiv.org/pdf/1203.4816v3), *Resonating valence bond states in the PEPS formalism*. The [journal record](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.86.115108) gives 7 September 2012. The [version history](https://arxiv.org/abs/1203.4816) labels v3 of 19 October 2012 the accepted version. The counterexample uses that PDF. Its printed formulas were cross-checked against [the HTML rendering](https://arxiv.org/html/1203.4816v3). No separate assertion is made about the typography of the journal PDF.
- [Giudici, Cirac and Schuch](https://arxiv.org/pdf/2203.07443), *Locality optimization for parent Hamiltonians of Tensor Networks*, [14 March 2022](https://arxiv.org/abs/2203.07443). The card cites this in its settled material. The endpoint proof is independent of its numerical optimization.

| Schuch et al. PDF page | What to check |
| --- | --- |
| 2–3 | Eqs. (1) and (3) give the seven nonzero triangle entries and four orthogonal dimer basis labels. |
| 6 | Figs. 8 and 9 give the six boundary legs, twelve physical sites and disjoint covering. Eq. (12) identifies the dimer endpoint. Sec. IV.A gives the invertible map on star ranges. |
| 10 | Secs. V.A–B describe positive projectors annihilating the dimer state. Sec. V.B uses the complementary projector. The last paragraph of Sec. V.C on this page adds the star term with a plus sign. |
| 11 | The opening paragraph defines the projector onto the range itself. The last sentence of Sec. V.C repeats the direction for the interpolated projector. |

### Snapshot fingerprints

SHA-256 of bytes used for the audit. The statement digest is for Python’s UTF-8 encoding of the decoded JSON string with no added newline.

| Object | SHA-256 |
| --- | --- |
| PC-007697 statement | `cea669016077b052773f03b0b89de65a8114b227cca7d06ba96ec21333c8de93` |
| JSON file 384, decompressed | `b712bee02a407c030984b6edb3d230a03ed0c9399e66340352999bab3f11bbee` |
| PC-7697 HTML, decompressed | `cbdb51d41ec8fcb12f39baad6142065e8457f0b65bdeedd07cf20faaaab696b6` |
| [Schuch et al. PDF downloaded without a version suffix](https://arxiv.org/pdf/1203.4816), identified as v3 | `d8f72b3c2efabf94919945ebee0755e54413da08b378505e048493e0e7c872d2` |

## Cards audited

The brief listed fields without PC numbers. This is a targeted screen of 13 cards selected from the [catalogue](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/problems/index.csv). Each row links to the live page, its data file and the papers opened directly. Repeated arXiv entries are collapsed. Inclusion means the source was checked for this audit, without certifying its results.

| Card | JSON | Primary and supporting PDFs | Disposition |
| --- | --- | --- | --- |
| [PC-360](https://openrsi.foundation/openrsi-physics/commons/p/PC-000360/) | [18.json](https://openrsi.foundation/openrsi-physics/data/commons/p/18.json) | [1304.0819](https://arxiv.org/pdf/1304.0819), [1401.5047](https://arxiv.org/pdf/1401.5047), [1205.3456](https://arxiv.org/pdf/1205.3456) | Excluded after [#4527](https://github.com/OpenRSI-Foundation/physics-commons/issues/4527). |
| [PC-2389](https://openrsi.foundation/openrsi-physics/commons/p/PC-002389/) | [119.json](https://openrsi.foundation/openrsi-physics/data/commons/p/119.json) | [2305.10277](https://arxiv.org/pdf/2305.10277) | The card specifies a shared tolerance. No decisive discrepancy established. |
| [PC-3857](https://openrsi.foundation/openrsi-physics/commons/p/PC-003857/) | [192.json](https://openrsi.foundation/openrsi-physics/data/commons/p/192.json) | [1209.5750](https://arxiv.org/pdf/1209.5750), [2107.01628](https://arxiv.org/pdf/2107.01628), [2611.29689](https://arxiv.org/pdf/2611.29689) | Excluded after [#4570](https://github.com/OpenRSI-Foundation/physics-commons/issues/4570). |
| [PC-4355](https://openrsi.foundation/openrsi-physics/commons/p/PC-004355/) | [217.json](https://openrsi.foundation/openrsi-physics/data/commons/p/217.json) | [2311.15092](https://arxiv.org/pdf/2311.15092) | The source locates both corners near the card’s two benchmark densities. |
| [PC-4490](https://openrsi.foundation/openrsi-physics/commons/p/PC-004490/) | [224.json](https://openrsi.foundation/openrsi-physics/data/commons/p/224.json) | [2503.03477](https://arxiv.org/pdf/2503.03477) | The factor of one half agrees with the dispersion printed below Eq. (5). |
| [PC-4504](https://openrsi.foundation/openrsi-physics/commons/p/PC-004504/) | [225.json](https://openrsi.foundation/openrsi-physics/data/commons/p/225.json) | [2605.10943](https://arxiv.org/pdf/2605.10943), [2611.21749](https://arxiv.org/pdf/2611.21749) | The original and modified gadgets differ. The card identifies the original construction. |
| [PC-4545](https://openrsi.foundation/openrsi-physics/commons/p/PC-004545/) | [227.json](https://openrsi.foundation/openrsi-physics/data/commons/p/227.json) | [2403.07111](https://arxiv.org/pdf/2403.07111), [2412.03233](https://arxiv.org/pdf/2412.03233), [2510.18545](https://arxiv.org/pdf/2510.18545) | The review specifies the disorder median. The shorter description alone did not establish a conflicting claim. |
| [PC-5536](https://openrsi.foundation/openrsi-physics/commons/p/PC-005536/) | [276.json](https://openrsi.foundation/openrsi-physics/data/commons/p/276.json) | [2509.12014](https://arxiv.org/pdf/2509.12014) | Read [#261](https://github.com/OpenRSI-Foundation/physics-commons/issues/261), [#2318](https://github.com/OpenRSI-Foundation/physics-commons/issues/2318), [#2345](https://github.com/OpenRSI-Foundation/physics-commons/issues/2345) and [#4249](https://github.com/OpenRSI-Foundation/physics-commons/issues/4249). A distinction remains between matching orders and exact finite-support rates. |
| [PC-6351](https://openrsi.foundation/openrsi-physics/commons/p/PC-006351/) | [317.json](https://openrsi.foundation/openrsi-physics/data/commons/p/317.json) | [2607.27449](https://arxiv.org/pdf/2607.27449) | Theorem 3 distinguishes the Gaussian problem from the full capacity question. |
| [PC-7697](https://openrsi.foundation/openrsi-physics/commons/p/PC-007697/) | [384.json](https://openrsi.foundation/openrsi-physics/data/commons/p/384.json) | [1709.07691](https://arxiv.org/pdf/1709.07691), [1203.4816v3](https://arxiv.org/pdf/1203.4816v3), [2203.07443](https://arxiv.org/pdf/2203.07443) | Selected. See the source chain above. |
| [PC-8548](https://openrsi.foundation/openrsi-physics/commons/p/PC-008548/) | [427.json](https://openrsi.foundation/openrsi-physics/data/commons/p/427.json) | [2611.17871](https://arxiv.org/pdf/2611.17871) | The torus gap is an explicit hypothesis. The card distinguishes the infinite-plane evidence. |
| [PC-9510](https://openrsi.foundation/openrsi-physics/commons/p/PC-009510/) | [475.json](https://openrsi.foundation/openrsi-physics/data/commons/p/475.json) | [2609.28461](https://arxiv.org/pdf/2609.28461), [2502.16132](https://arxiv.org/pdf/2502.16132), [2302.04317](https://arxiv.org/pdf/2302.04317) | Compared geometric restrictions and the constant-depth qualification. No decisive contradiction established. |
| [PC-90188](https://openrsi.foundation/openrsi-physics/commons/p/PC-090188/) | [4509.json](https://openrsi.foundation/openrsi-physics/data/commons/p/4509.json) | [2609.11849v1](https://arxiv.org/pdf/2609.11849v1), [1802.04975](https://arxiv.org/pdf/1802.04975), [1807.01266](https://arxiv.org/pdf/1807.01266), [2602.09860v3](https://arxiv.org/pdf/2602.09860v3), [2612.11228v2](https://arxiv.org/pdf/2612.11228v2), [2612.20617v1](https://arxiv.org/pdf/2612.20617v1), [2612.24949v1](https://arxiv.org/pdf/2612.24949v1), [1603.03534](https://arxiv.org/pdf/1603.03534), [quant-ph/0009109](https://arxiv.org/pdf/quant-ph/0009109), [quant-ph/9808030](https://arxiv.org/pdf/quant-ph/9808030) | Community card. Existing [#2340](https://github.com/OpenRSI-Foundation/physics-commons/issues/2340) covers the upper bound. See also the Zenodo PDFs below. |

The [PC-90188 deposit](https://zenodo.org/api/records/25297431) includes the [main paper](https://zenodo.org/api/records/25297431/files/ppt-schmidt-bound-v1.0.0.pdf/content), [dimension-four supplement](https://zenodo.org/api/records/25297431/files/ppt-schmidt-bound-dimension-four-v1.0.0.pdf/content) and [dimension-five supplement](https://zenodo.org/api/records/25297431/files/ppt-schmidt-bound-dimension-five-v1.0.0.pdf/content). All three were opened.

## Issue checks and format

- [All-state search for PC-7697](https://api.github.com/search/issues?q=repo%3AOpenRSI-Foundation%2Fphysics-commons+is%3Aissue+%22PC-7697%22+in%3Atitle%2Cbody%2Ccomments&state=all&per_page=100) and [all-state search with the challenge prefix](https://api.github.com/search/issues?q=repo%3AOpenRSI-Foundation%2Fphysics-commons+is%3Aissue+%22%5BChallenge%5D%22+%22PC-7697%22&state=all&per_page=100) each returned zero results with `incomplete_results=false`.
- [Recent challenges in both states](https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues?state=all&labels=type%3Achallenge&per_page=100) served as an additional check. See the search terms in [the log](log.md).
- [Challenge form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/challenge-problem.yml), Git blob `d86393c957f3e0c81141ef9f63f0ea8afb7081bb`.
