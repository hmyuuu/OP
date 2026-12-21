# OP-0031 search and verification log

All times below are UTC on 21 December 2026. The work crossed midnight in Taipei. I read the assigned brief first, confined local work to the permitted locations and made no public submission. I used read-only searches and downloads. The three requested thread limits were set to 1 for local commands.

## Selection and source checks

- **15:49–15:54** — Read the [submission form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) and [contribution guidance](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/CONTRIBUTING.md). Screened Fourier super-resolution, focusing in scattering media, non-scattering and interior transmission spectra. Set aside broad stability questions with unclear thresholds and an ellipse exception where reflection appeared to exchange the exceptional mode with a covered one.
- **15:54–16:00** — Selected the named pole-accumulation conjecture. Checked Elsevier PII, Crossref, institutional peer-review classification, matching arXiv text, the quantitative hypotheses, weak formulation and the normal-derivative convention. [Source audit](sources.md) documents what was directly accessible. Checked both records returned by the OpenAlex citing-works query. Repeated targeted searches for a resolution around 16:09.
- **15:55–16:18** — Searched both issue states with the GitHub connector and public REST API. Rechecked the primary identifiers, surnames and closest topic terms around 16:11 and 16:18. No new relevant matches appeared.

## Live catalogues

Byte counts below refer to uncompressed JSON. I used the website's live [public source commit](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/189302807de5630d1e746be837e976127fda4b39/data) from 15:55:07. The site's corresponding HTTP responses showed a last modification time of 15:55:52. Initial website transfers were truncated. I searched the full JSON files from the repository, resumed the website downloads by byte range, verified the gzip streams and parsed the complete site copies. Repeating the searches on the site copies gave identical counts.

| Live feed | Bytes | Git blob ID | Parsed scope |
|---|---:|---|---|
| [Founding](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 26,694,904 | 537e908d6b6c3e2cd5b768b3dc793cf7e6e6cae0 | 5,701 problems plus all other sections |
| [Contributions](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 10,135,311 | b92124117891aecb737aa0fda5daacb6935f746f | 569 problems, 2,232 solutions, 4 revisions, 1 review and activity |
| [Additional catalogue](https://openrsi.foundation/openrsi-physics/data/commons.json) | 772,063 | 37546a050f20146baab969437c40c7e88ce5b9cc | 85 benchmark problems |

All three site downloads matched the listed Git blob IDs computed over the complete uncompressed contents with Git's blob header. The Founding feed's internal generation time was 17 December 2026, 20:44:03 UTC. Both core feeds' activity dates were 21 December.

I searched each record's complete serialized content, including sources, with Unicode normalization, case folding and dash normalization. Counts refer to matching records per feed. The same problem can appear in both feeds. The additional catalogue returned zero for each row.

| Search | Founding | Contributions |
|---|---:|---:|
| 10.1016/j.matpur.2023.12.001 or matpur.2023.12.001 | 0 | 0 |
| 2304.09461 | 0 | 0 |
| Far field broadband approximate cloaking | 0 | 0 |
| Cakoni | 2 | 2 |
| Hovsepyan | 1 | 1 |
| Vogelius | 1 | 1 |
| transmission followed by eigen, allowing spaces or hyphens | 4 | 4 |
| cloak, including cloaking | 4 | 2 |
| Drude–Lorentz in either order, allowing spaces or hyphens | 0 | 0 |
| inverse scattering | 15 | 2 |
| non-scattering, including unhyphenated substring matches | 10 | 2 |

I also screened combinations of Helmholtz, pole, accumulation, dispersive, eigenvalue, transmission spectrum and invisibility. The surname hits were PC-90461 and PC-90467. The remaining transmission-eigenvalue matches were PC-90211 and PC-3085, a coherent transport problem. Both comparison papers' identifiers and the additional surname Lassas returned no matches in the two core catalogues.

## GitHub issues

Repository [OpenRSI-Foundation/physics-commons](https://github.com/OpenRSI-Foundation/physics-commons/issues). The [live issues endpoint](https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues?state=all&per_page=3) included #4764 at 15:56 UTC. I used the [issue search endpoint](https://api.github.com/search/issues) with state=all, per_page=100 and query prefix **repo:OpenRSI-Foundation/physics-commons is:issue**. Search covered both states by omitting any restriction to one state. The connector used the same prefix with no state filter. Each REST group below joined the quoted terms with OR. All reported incomplete_results=false and fit on one page.

| Search group | Matches |
|---|---:|
| “10.1016/j.matpur.2023.12.001”, “matpur.2023.12.001”, “2304.09461”, “broadband approximate cloaking” | 0 |
| “Drude-Lorentz”, “Cakoni”, “Hovsepyan”, “Vogelius” | 11 |
| “transmission eigenvalue”, “transmission eigenvalues”, “cloaking”, “cloak”, “dispersive cloak” | 8 |
| “Drude”, “non-scattering”, “inverse scattering”, “nonscattering” | 33 |

Together these returned **45 distinct issues**, 29 open and 16 closed. I screened the titles and inspected the relevant statements and references. Individual connector queries gave 6 Cakoni hits, 6 Hovsepyan, 5 Vogelius, 2 cloaking, 5 transmission eigenvalues and 1 Drude–Lorentz. Neither primary identifier matched. I also checked the two comparison DOIs and arXiv IDs (zero), Lassas (two backscatter-related hits), “material pole”, “transformation optics” and spelling variants. One Drude–Lorentz hit, [#3090](https://github.com/OpenRSI-Foundation/physics-commons/issues/3090), concerns excitonic coherence.

## Closest records and distinctions

| Record | What the existing question asks |
|---|---|
| [PC-3618](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3618) | Lower bounds on real-band scattering over admissible device designs. The proposed shell is fixed and its complex spectrum is the unknown. |
| [PC-90254 / #1281](https://github.com/OpenRSI-Foundation/physics-commons/issues/1281), [#2645](https://github.com/OpenRSI-Foundation/physics-commons/issues/2645) | Construct and evaluate rigid-cylinder acoustic cloak layouts on a discrete real-frequency grid. |
| [PC-90461 / #3613](https://github.com/OpenRSI-Foundation/physics-commons/issues/3613), [#4186](https://github.com/OpenRSI-Foundation/physics-commons/issues/4186) | Vanishing of a planar domain's Fourier transform on an off-center circle. Several surnames coincide. |
| [PC-90467 / #3677](https://github.com/OpenRSI-Foundation/physics-commons/issues/3677) | A real refractive-index threshold for exact standing-wave transparency in three dimensions. |
| [PC-90439 / #3568](https://github.com/OpenRSI-Foundation/physics-commons/issues/3568), [PC-90509 / #3775](https://github.com/OpenRSI-Foundation/physics-commons/issues/3775) | Uniqueness of a medium from real-frequency scattering data, with frequency-independent unknowns. |
| [PC-90211 / #2187](https://github.com/OpenRSI-Foundation/physics-commons/issues/2187) | Joint recovery of sound speed and pressure from a passive trace. |
| [PC-9138](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9138), [PC-407](https://openrsi.foundation/openrsi-physics/#commons/p/PC-407) | Infinitely many outgoing resonances for rough potentials in odd dimensions and bulk–edge correspondence in non-Hermitian photonics, respectively. Neither asks about finite accumulation of this interior spectrum. |

## Numerical and draft checks

I used the angular orders and parameters in §4.2. I searched for small complex determinant values by Newton iteration with a centered real difference of step $10^{-7}$ for the derivative. The starting points were $\kappa-(1-0.5i)s$ with $s=0.09,1.3/64,2/169$ for $n=1,7,12$, respectively. Different starts gave other candidates, so the samples carry no claim of branch identification.

The checker uses the resulting test points, with no root search at replay time. It evaluates the Bessel series through term 40 and propagates the shell solution by order-24 Taylor expansions on 16 and 32 subintervals. It separately integrates the unexpanded radial equation by 1,024 classical Runge–Kutta steps. The mismatch is the absolute outer determinant divided by the product of the two Euclidean boundary-vector norms. The script also tests the reflected frequencies and rejects offsets of $10^{-4}$ in the real part. All three distances decrease, but that finite observation establishes no limiting result.

I captured standard output in [verification_output.txt](verification_output.txt) and compared it byte for byte with a second run under Python optimization. The two transcripts agreed, including all 12 control rejections.

**Decision.** No duplicate or later resolution was found in the checked sources. The draft is ready for proposer review. No issue, comment or public artifact was created.
