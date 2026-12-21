# OP-0023 · Search and verification log

21 December 2026, UTC. Read-only online research. No issue, comment, upload or public link was created.

## Selection and open status

- **08:38–08:40.** Read the task brief first. Retrieved the [current issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) and [contribution guidance](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/CONTRIBUTING.md). Searched 2025–2026 arXiv results for flat bands on periodic graphs, tight-binding Chern limits and explicit conjectures on band crossings.
- **08:40–08:42.** Read [Guo’s PDF](https://arxiv.org/pdf/2610.21462v2#page=33) and [the 2025 Fibonacci–Hall paper](https://arxiv.org/pdf/2506.01122#page=4). Selected the former because Conjecture 1 has an exact strict inequality with all quantifiers stated. Checked [Guo–Zworski](https://arxiv.org/pdf/2605.08481v2#page=5) directly for the perturbative regime and endpoint. The direct PDF text was available when a screenshot request failed.
- **08:41–08:43.** Searched the web and arXiv full text for both titles, both IDs, and combinations of “infinite Chern band”, “periodic band inversion”, “Conjecture 1”, “Guo”, “Zworski”, “gap”, “proof”, “ground state” and “band touching”. Included searches after 28 October 2026. Also searched “trapped Harper-Hofstadter”, “harmonic trap”, “single particle”, “flux”, “ground state degeneracy” and “trap center”. Read the related [single-particle discussion](https://arxiv.org/pdf/1602.07523v2#page=6). No resolution of the full conjecture was found. Absence from indexed results cannot exclude unpublished or very recent work.
- **08:44–08:51.** Checked the abstract version histories and primary PDF version stamps. The unversioned Guo–Zworski PDF identified itself as v2. Separate downloads from the versioned and canonical URLs were byte-identical and contained the expected title, authors and arXiv ID. [Source notes](sources.md) give the exact page checks and derivations.

## Live Physics Commons catalogs

The full JSON of both public data files was obtained through the foundation’s live GitHub repository, parsed and searched. Re-fetching at [commit 346a690](https://github.com/OpenRSI-Foundation/openrsi-physics/commit/346a690dae43560a788d67d799db7d4512f1dbf2) returned identical content for each. Website responses had the same 08:39:46 UTC modification time. The catalogs overlap, so their row counts should not be added.

| Live file | Pinned copy | Bytes | Problem records | Git blob ID |
|---|---|---:|---:|---|
| [commons_founding.json](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | [source](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/346a690dae43560a788d67d799db7d4512f1dbf2/data/commons_founding.json) | 26,089,597 | 5,667 | `f132a058708e3c7e16d96005b43ca6168d423c71` |
| [commons_contributions.json](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | [source](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/346a690dae43560a788d67d799db7d4512f1dbf2/data/commons_contributions.json) | 9,474,752 | 535 | `4ba579148b08071b486f024ce6016939a5222ba0` |

The initial website transfers were interrupted. I repeated the founding request and recovered the last segment of contributions with an HTTP range request, checking the matching entity tag and overlap. By 08:56 UTC both complete website files had been parsed, matched to the Git blob IDs above and searched independently with the same counts. The SHA-256 digests of the uncompressed website files were `989cb5b2339a6c67235c1fc9058eed7cb69d493400ca303823f8093e86e1b15e` for founding and `eab4dd30655285250506ed3fb4d822c4db7dc4125dc5bdf734efe1225f344454` for contributions.

Counts below are **occurrences anywhere in the raw file / distinct problem records**. The first count includes auxiliary material such as solution entries. The second scans each entire problem object, including sources and checker descriptions. Matching was case-insensitive. Names were separate words, the dots in IDs were literal and the main band phrases allowed hyphens or whitespace and the indicated plurals. I reviewed matching titles, checked topical intersections and read the closest statements.

| Query | Founding | Contributions |
|---|---:|---:|
| Each of 2610.21462 and 2605.08481 | 0 / 0 | 0 / 0 |
| Guo | 44 / 29 | 28 / 8 |
| Zworski | 11 / 6 | 1 / 0 |
| Each of Tyler Guo, infinite Chern, periodic band inversion | 0 / 0 | 0 / 0 |
| Chern band(s) | 17 / 4 | 17 / 4 |
| Band splitting | 1 / 1 | 0 / 0 |
| Band inversion | 2 / 2 | 0 / 0 |
| Berry curvature | 1 / 1 | 0 / 0 |
| Bloch band(s) | 23 / 9 | 2 / 1 |
| First or lowest two bands, optionally with Bloch | 0 / 0 | 0 / 0 |
| Harper | 11 / 4 | 7 / 2 |
| Hofstadter | 8 / 3 | 4 / 1 |
| Each of band touching, band separation, lowest Bloch | 0 / 0 | 0 / 0 |
| Dirac point(s) | 4 / 3 | 0 / 0 |
| Chern | 235 / 64 | 87 / 6 |

Neither Guo nor Zworski co-occurred with the word Chern in any problem object. Further searches included “two lowest bands”, “harmonic trap” with “lattice”, “magnetic flux” with “ground state”, and “band gap” with “Bloch”. Background-paper checks found no occurrence of 1602.07523, 2506.01122 or Jagannathan. Ozawa, Price and Carusotto matched 13, 15 and 2 founding problem records and 1, 5 and 0 contribution problem records respectively. The relevant Carusotto overlap concerns lasers.

## GitHub issues, all states

Used GitHub issue search against [OpenRSI-Foundation/physics-commons](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue) from 08:40 to 08:51 UTC. The connector represents **state=all** by omitting its optional open/closed filter. Each query used `repo:OpenRSI-Foundation/physics-commons is:issue` with a quoted term and a limit of 100. No query reached the limit. Repeated the main ID, surname and topic searches with `in:title,body,comments`. Both states were returned for broad terms. Counts are per query, so the same issue may appear repeatedly.

| Quoted term or combination | Open | Closed |
|---|---:|---:|
| [2610.21462](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%222610.21462%22) or [2605.08481](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%222605.08481%22), each also checked with v2 | 0 | 0 |
| Guo | 40 | 21 |
| Zworski | 1 | 1 |
| Each of Tyler Guo, Guo + Zworski, infinite Chern, infinite Chern band, periodic band inversion | 0 | 0 |
| [Chern band](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%22Chern+band%22) | 7 | 12 |
| Chern in title | 6 | 9 |
| Band splitting | 2 | 3 |
| Band inversion | 2 | 0 |
| Band touching | 2 | 0 |
| Band separation | 2 | 2 |
| Berry curvature | 0 | 2 |
| Bloch band | 7 | 7 |
| Dirac point | 0 | 1 |
| Each of first two bands, two lowest bands, lowest Bloch, trapped Harper, ground state simplicity | 0 | 0 |
| Harper | 3 | 4 |
| Hofstadter | 1 | 3 |
| Guo + Chern | 0 | 1 |
| Each of Zworski + Chern, Guo + Hofstadter, harmonic trap + lattice | 0 | 0 |
| Ozawa, Price, Carusotto respectively | 6, 29, 0 | 8, 21, 2 |
| Each of Jagannathan, 2506.01122, 1602.07523 | 0 | 0 |

### Closest records reviewed

- [PC-850 / #18](https://github.com/OpenRSI-Foundation/physics-commons/issues/18) optimizes the trace-condition excess in finite-range two-band Hamiltonians. This proposal fixes a single infinite-dimensional fiber and asks about multiplicity.
- [PC-90317 / #2935](https://github.com/OpenRSI-Foundation/physics-commons/issues/2935), [PC-90377 / #3377](https://github.com/OpenRSI-Foundation/physics-commons/issues/3377) and [PC-90394 / #3408](https://github.com/OpenRSI-Foundation/physics-commons/issues/3408) ask for flatness optima over range-one models. [PC-90511 / #3788](https://github.com/OpenRSI-Foundation/physics-commons/issues/3788) optimizes a Chern number by hopping range.
- [PC-90057 / #965](https://github.com/OpenRSI-Foundation/physics-commons/issues/965) asks for almost-sure constancy of a spectral dimension for the one-dimensional critical Harper operator. [PC-430](https://openrsi.foundation/openrsi-physics/#commons/PC-430) concerns nonlinear edge lasers. [PC-14385](https://openrsi.foundation/openrsi-physics/#commons/PC-14385) asks for an experimental vacuum-induced graphene phase.
- The Guo/Chern issue [#1885](https://github.com/OpenRSI-Foundation/physics-commons/issues/1885) concerns nonlinear disordered photonics. The Zworski results [#2525](https://github.com/OpenRSI-Foundation/physics-commons/issues/2525) and [#2531](https://github.com/OpenRSI-Foundation/physics-commons/issues/2531) concern scattering resonances.

**Disposition.** No duplicate was found by paper, author, physical model or mathematical target. This is a dated search result.

## Calculation and controls

Single-threaded environment throughout, with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1`. An exploratory floating-point bisection on squares of side 10, 12, 14 and 16 located thresholds. The reported certificate recomputes four inertia counts from scratch using integers at side 14. Only the exact calculation supports the printed bounds.

As a separate implementation check, I compared the banded integer algorithm with dense rational elimination on the doubled real matrix, using the opposite site ordering. Counts agreed for all 96 combinations of three box sizes (sides 2, 4, 6), four fluxes (multiples of π/2), two boundary comparisons and four shifts. The shifts in units of 10⁻⁸ were −125894569, −116129313, −31112233 and 31112233. This development test is separate from the standalone replay.

The [replay instructions](README.md) describe the finite-to-infinite comparison. The [captured output](verification_output.txt) includes 13 rejected perturbations covering the flux, endpoint sign, claimed eigenvalue, sample, tail, section heading, parameter range, inequality, phase, source, gap and consent. The 12 heading labels match the GitHub form in order. A second run reproduced the transcript byte for byte. A successful replay validates the local checks only. No all-parameter solution is claimed.
