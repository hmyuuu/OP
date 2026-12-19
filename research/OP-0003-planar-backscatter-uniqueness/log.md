# Research and verification log

**19 December 2026, UTC.** One local draft. No issue, comment, public repository change or other publication was made.

## Selection and literature check

I read the brief first. An independent research assistant screened inverse-scattering papers while I searched the catalogs and the literature on wavefront shaping, super-resolution and diffraction. I selected the explicitly open far-field question in Guo and Liu. It has a specified forward operator, a single yes/no answer, and a useful exact obstruction to proposed witnesses. I restricted the statement to the planar case already present in the paper. The independent variable is the illumination direction together with the wavenumber. No initial pressure or quantum state is to be recovered.

I checked each [cited PDF](sources.md) directly, including the primary arXiv version, and compared each ID, title and cited passage. Searches included the title and author names, `multi-frequency backscattering uniqueness contrast`, `inverse backscattering sound speed`, `planar dielectric refractive index uniqueness`, `nonuniqueness Helmholtz backscatter` and `harmonic moments`, including searches after April and August 2026. The Kerr, interior-cavity and additive-potential results have different hypotheses or measurements. The full journal revision was inaccessible, so the source map distinguishes its abstract from the arXiv theorem. I found no global result or counterexample for this exact problem. The search cannot establish absence from the entire literature.

## Live Commons check

I downloaded both public feeds on three passes. The response times were 10:19:16, 10:26:14 and 10:29:42 for the [founding feed](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) and 10:19:09, 10:26:17 and 10:29:44 for the [contributions feed](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json). Both reported last modification at 10:10:30. The content hashes matched across all three passes.

| Feed | Records | SHA-256 |
| --- | --- | --- |
| `commons_founding.json` | 5,548 problems | `3cd0af9bf8b1f420c483822bdb9b7ca43fe206c812db76998aacdf5e59088e08` |
| `commons_contributions.json` | 416 problems and 1,734 solutions, plus revisions, reviews and activity | `5af6c4db3e7d90fc1bc623be6ae72b90d19ae8df8310a414f54c20f35214d7e3` |

The feeds overlap. Each includes 400 problem numbers at or above 90000. The fresh ID lookup for OP-0003 returned no indexed card, accepted result or issue on each pass. This local draft has no assigned PC number, so the substantive check used the actual record text.

For [GitHub](https://github.com/OpenRSI-Foundation/physics-commons/issues), I first ran repository searches with both states included, including `"2604.25583"`, `"backscattering" OR "backscatter" OR "back-scattering" OR "monostatic"`, `"Yukun Guo" OR "Xiaodong Liu" OR "Guo"`, `"Liu" "scattering"` and `"far-field pattern" OR "inverse medium" OR "inverse obstacle" OR "Helmholtz equation"`. I then bypassed search limits by paging through the complete public REST listings. The GET paths below show the first page of each listing.

```text
/repos/OpenRSI-Foundation/physics-commons/issues?per_page=100&state=all&sort=created&direction=asc&page=1
/repos/OpenRSI-Foundation/physics-commons/issues/comments?per_page=100&page=1
```

Pages continued through the first short page. Transient connection errors were retried on the same page. The issue listing excludes pull requests. Comments were searched conservatively across the whole repository. Subsequent requests used `since` set to the previous pass’s start time for each endpoint, merging by numeric record ID.

| Pass | Issues | Comments |
| --- | --- | --- |
| Initial listing, 10:20:51–10:25:36 | 3,349 through #3550 | 11,388 |
| Before drafting, 10:26:19–10:26:22 | 3,354 through #3555 | 11,388 |
| Refresh, 10:29:46–10:29:47 | 3,356 through #3557, including 1,670 open and 1,686 closed | 11,388 |

### Searches of complete records

I normalized case, accents, common dash variants and whitespace. Catalog searches covered all top-level sections, including source and outcome fields. GitHub searches covered titles and bodies, with comment text checked separately. Counts below give matching records for each term group. They overlap.

| Term or group | Founding | Contributions | Issues | Comments |
| --- | ---: | ---: | ---: | ---: |
| `2604.25583` or `ae963b` | 0 | 0 | 0 | 0 |
| `quantitative direct sampling` | 0 | 0 | 0 | 0 |
| Yukun Guo or Xiaodong Liu, either name order | 0 | 0 | 0 | 0 |
| Guo as a whole word | 25 | 13 | 36 | 1 |
| Liu as a whole word | 125 | 104 | 223 | 14 |
| Backscatter, retro-scatter or monostatic, including space and hyphen variants | 16 | 3 | 4 | 4 |
| Inverse scattering variants, inverse medium or obstacle problems, far-field patterns, data or amplitudes | 14 | 1 | 1 | 1 |
| Helmholtz | 11 | 3 | 7 | 2 |
| Nearby recovery or uniqueness wording around refractive index, dielectric properties, inhomogeneities, sound speed, plane waves, far field, scattering amplitude or multifrequency | 44 | 4 | 9 | 2 |

No input contained `multi-frequency backscattering`, `inverse backscattering` or `backscattering data`, with common spacing and hyphen variants. Nearby Guo and Liu surnames occurred in work on twist maps, magnetic reconnection and charged modes. I also searched the IDs and surnames of the four contextual papers, including Cakoni, Vogelius, El Maddah, Lassas, Liimatainen, Pohjola, Tyni, Liu, Hu, Zhang, Zheng and Zou. The only contextual ID match was [#350](https://github.com/OpenRSI-Foundation/physics-commons/issues/350), which cites the Kerr paper in work on PC-001938, optical power and band gaps.

### Closest records inspected

I compared statements, result summaries and relevant issue threads and checked padded and unpadded PC numbers in the all-state listing.

| Record | Distinction |
| --- | --- |
| [PC-014783](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14783) | Compares backscattering from fabrication defects in a valley-Hall waveguide. |
| [PC-012090](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12090) | Inverts multislice electron diffraction intensities from a scan. |
| [PC-090211, #2187](https://github.com/OpenRSI-Foundation/physics-commons/issues/2187), [#2392](https://github.com/OpenRSI-Foundation/physics-commons/issues/2392) | Joint recovery of a 3D sound speed and an initial pressure from a passive trace. |
| [PC-090254, #1281](https://github.com/OpenRSI-Foundation/physics-commons/issues/1281), [#2645](https://github.com/OpenRSI-Foundation/physics-commons/issues/2645), [#2673](https://github.com/OpenRSI-Foundation/physics-commons/issues/2673) | Optimizes rigid cylinder layouts for a discrete scattering-energy benchmark. |
| [PC-090355, #3279](https://github.com/OpenRSI-Foundation/physics-commons/issues/3279), [#3389](https://github.com/OpenRSI-Foundation/physics-commons/issues/3389) | Infers five bubble centers in 3D from the orientation-averaged forward amplitude. |
| [PC-090374, #3362](https://github.com/OpenRSI-Foundation/physics-commons/issues/3362), [#3435](https://github.com/OpenRSI-Foundation/physics-commons/issues/3435), [#3442](https://github.com/OpenRSI-Foundation/physics-commons/issues/3442), [#3440](https://github.com/OpenRSI-Foundation/physics-commons/issues/3440) | Recovers a radial index from unlabeled monochromatic rainbow angles in geometrical optics. |

**Finding.** No matching problem, solution or pending issue was found in the inspected snapshots.

## Local validation

The [live new-problem form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) had blob SHA `9a5cb369b79f56574f3d901474a7c4d3b5271283`. The draft uses all twelve headings and leaves confirmation and consent unchecked. I used local MathJax lint, issue validation and a local GitHub-flavored Markdown render. No draft was transmitted for online rendering.

The verifier ran with Python 3.14.7, isolated mode, disabled site initialization and warnings as errors. The three requested thread variables were set to 1. A second run matched [the saved output](verification_output.txt) byte for byte. Optimized mode refused to run. External JSON examples returned 1 for a forbidden quadrupole, 0 for an undecided radial difference and 2 for an invalid denominator. The exact calculations check integral identities and the limitations of the witness screen. They do not settle the open problem.
