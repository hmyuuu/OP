# Research and validation log

**19 December 2026, UTC.** I selected the [random-support conjecture in §6.2](https://arxiv.org/pdf/2611.40405v1#page=15) for a local Physics Commons draft. I found no matching Commons problem or public issue and no subsequent proof or disproof in the searches described below. The records can change.

## Selection

I looked for an explicit, quantitative question in recent work on diffraction and inverse scattering. An independent AI literature search also screened scattering and coded diffraction. The off-center Fourier-circle candidate was already proposed in [issue 3613](https://github.com/OpenRSI-Foundation/physics-commons/issues/3613). I discarded it. The chosen problem has a precise probability limit and a finite rank test. It uses a classical diffraction pattern with labeled frequencies. No quantum states or measurement settings enter the model.

I opened the primary PDFs and checked their title pages, versions, mathematical statements and relevant proof steps. [Source notes](sources.md) give page links, file hashes, the scope of the proved theorem and the comparison with sparsity in a generic basis.

## Two full duplicate checks

I downloaded the [founding catalog](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) and [contributions](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) twice. Both requests returned HTTP 200 in each pass. The second pair requested cache revalidation. Both files carried the same Last-Modified time, 10:58:00 UTC, in both passes.

| Snapshot | First pass | Before drafting | Scope |
|---|---|---|---|
| Founding | 11:33:29 | 11:41:22 | 5,548 problems plus all auxiliary sections |
| Contributions | 11:33:30 | 11:41:24 | 416 problems, 1,734 solutions, 4 revisions, 1 review and 14 activity entries |
| [GitHub issues, all states](https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues?state=all&per_page=100&sort=created&direction=asc) | Through #3618 | Through #3625 | 3,417 distinct issues on pass one, 3,424 on pass two |

The two founding downloads both had SHA-256 `f443436ce7ffc20a4cae310f3132ee02832deacd41aa5eec6a89fbb6f13ab6a3`. The two contributions downloads both had SHA-256 `5af6c4db3e7d90fc1bc623be6ae72b90d19ae8df8310a414f54c20f35214d7e3`.

I paginated the public issues endpoint with `state=all`, 100 items per page, ascending creation time, excluding pull requests. I searched all returned titles and bodies, including untriaged proposals. The first pass covered 1,724 open and 1,693 closed issues. The second covered 1,731 open and 1,693 closed. A further [incremental read](https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues?state=all&since=2026-12-19T11%3A35%3A00Z&per_page=100) at 11:44 covered 26 recently updated issues, including #3626, leaving 3,425 distinct issues in the combined check. No new candidate matched.

I also ran the project’s fresh topic scout twice for `crystallographic phase retrieval`. Both returned zero issue matches. The proposal has no assigned PC number. I searched short and six-digit PC identifiers for the nearby records below and inspected their linked results. Search queries on the [GitHub issue index](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22crystallographic%20phase%20retrieval%22%20in%3Atitle%2Cbody%2Ccomments) included comments and left the state unrestricted. I opened the comment threads for #2402, #2539, #3367, #3386, #3577, #3312, #1337, #3279, #3568 and #3613. Full pagination of titles and bodies avoided relying on the search connector's 100-result surname sample.

### Search terms and hits

I searched without regard to case. Counts below are records containing each term on the second full pass. For the two JSON files, each member of a top-level collection counts once, including any nested text. A paper surname alone frequently matched unrelated contributors.

| Query | Founding | Contributions | Issue titles and bodies |
|---|---:|---:|---:|
| `2611.40405` or `261140405` | 0 | 0 | 0 |
| `Ruilin Zhang` or `Hai Zhang`, either name order | 0 | 0 | 0 |
| `Zhang` as a whole word | 465 | 585 | 1,322 |
| `crystallographic phase retrieval` | 0 | 0 | 0 |
| `phase retrieval` or `phase-retrieval` | 4 | 2 | 4 |
| `nonsingular support` or `autocorrelation Jacobian` | 0 | 0 | 0 |
| `Fourier intensit` or `Fourier magnitude` | 0 | 0 | 0 |
| `circular autocorrelation` or `sparse diffraction` | 0 | 0 | 0 |
| `2307.06835`, `Edidin` or `Suresh` | 0 | 0 | 0 |

Additional searches included periodic autocorrelation, diffraction intensities, ptychography, homometry, coherent diffraction, inverse diffraction, crystallographic, sparse Fourier, phase recovery, random support, local Lipschitz and combinations of Fourier or diffraction with sparsity. I checked the surname matches against the topic vocabulary. In the issue index, phrase searches also surfaced [#1337](https://github.com/OpenRSI-Foundation/physics-commons/issues/1337) on Bell pairs and [#3312](https://github.com/OpenRSI-Foundation/physics-commons/issues/3312) on six-dimensional bases. Neither poses this question.

### Closest records

| Record | Distinction checked |
|---|---|
| [PC-12090](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12090) | Quantitative reconstruction of thick specimens using a scanned probe and a multislice forward model. |
| [PC-90242, #2402](https://github.com/OpenRSI-Foundation/physics-commons/issues/2402) and [#2539](https://github.com/OpenRSI-Foundation/physics-commons/issues/2539) | Counts inequivalent three-site crystals under radial powder averaging. The data here retain grid directions and the unknowns are amplitudes. |
| [PC-431](https://openrsi.foundation/openrsi-physics/#commons/p/PC-431) and [PC-5656](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5656) | Structured pulse diagnostics and nonclassical light readout. Accepted results #116, #1153 and #335 involve reference measurements. |
| [PC-90384, #3367](https://github.com/OpenRSI-Foundation/physics-commons/issues/3367) and [PC-90388, #3386](https://github.com/OpenRSI-Foundation/physics-commons/issues/3386) | Homodyne angles or unitary settings for continuous pure states. Related submissions #3518, #3535, #3556, #3574 and [#3577](https://github.com/OpenRSI-Foundation/physics-commons/issues/3577) stay in that model. |
| [#3188](https://github.com/OpenRSI-Foundation/physics-commons/issues/3188) and [#513](https://github.com/OpenRSI-Foundation/physics-commons/issues/513) | The first mentions phase retrieval in a reference on metal response. The second uses periodic autocorrelation in constructing low-energy binary sequences. |
| [PC-90355, #3279](https://github.com/OpenRSI-Foundation/physics-commons/issues/3279), [#3568](https://github.com/OpenRSI-Foundation/physics-commons/issues/3568) and [#3613](https://github.com/OpenRSI-Foundation/physics-commons/issues/3613) | Respectively complex mean forward scattering by bubbles, broadband complex backscatter and zeros on a shifted circle. None involves a random coordinate support and the diffraction Jacobian. |

## Verification and limits

I tested small grids by integer elimination before writing the census. Rank loss at one amplitude choice was common enough to make a one-point failure test unreliable. I therefore expanded every compressed determinant symbolically and verified each positive case by a separate integer evaluation. For an independent cross-check I assembled the matrices from ordered pairs and used signed permutation sums for all 210 supports. The command-line checker accepted all 206 nonzero determinants and rejected a false claim of determinant one for each of the four zero cases. [The guide](README.md) explains the structural reason for those four exceptions.

The verifier ran with one thread and isolated standard-library imports. Two runs matched [the saved output](verification_output.txt) byte for byte. The command-line checker accepted the signed determinant 537264, rejected a sign mutation and a singular example, and the optimized interpreter exited unsuccessfully as intended. The arithmetic check of the paper's bound and the 210 finite supports do not establish the limiting conjecture.

The draft follows the [public issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml). The local draft and math checks passed. I left all four confirmation and credit boxes unchecked for human review. No draft was uploaded for remote rendering. No issue, comment, repository change or public trajectory was posted.
