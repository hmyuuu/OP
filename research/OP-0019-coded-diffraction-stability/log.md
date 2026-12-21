# OP-0019 audit log

## Scope and boundary

- Review target: one crisp optics and photonics open problem explicitly posed in a 2025--2026 arXiv paper.
- Files read from the permitted source locations: `BRIEF.md`, the prior `proposal.md`, `sources.md`, `verify_all.py`, `verification_output.txt`, the primary PDF, the three Commons JSON snapshots and their HTTP headers.
- Files written here: `proposal.md`, `sources.md`, `README.md`, `log.md`, `verify_all.py` and `verification_output.txt` only.
- No public issue, comment, pull request, repository file or other online material was created.

## Candidate and source audit

1. The candidate was selected from Cai, Jin, Wu and Xia, *Stable Recovery and Benign Overparameterized Landscapes for Phase Retrieval from Coded Diffraction Patterns*, arXiv:2609.30825v1, stamped 25 September 2026. The local PDF has 38 pages and matches the title, author order and identifier.
2. Direct PDF review confirmed the Fraunhofer/CDP model on pp. 2 and 5, Assumption 1 on p. 5, the fixed truth convention on p. 6, Theorem 2 and its `log^4(2n)` squared lower bound on p. 7, the stable-recovery conversion in Corollary 3 on pp. 7--8, the closing proof estimates on pp. 16--18, and the first open question on p. 36.
3. The statement keeps only the first question in §VIII. It expands Theorem 2's constants into `b`, `B`, `c`, `K` and `N`, keeps the truth fixed before the masks, and makes the PSD candidate uniformity explicit.
4. The adjacent PDFs were opened directly through arXiv. `2509.10300v2` studies PhaseLift noise error, `2608.02450v1` proves logarithmic-mask noiseless PhaseLift recovery, and `2610.18021v1` studies local Gauss--Newton convergence. None proves the proposed dimension-independent global lower slope.

## Uniqueness audit

The prior run fetched the required JSON snapshots on 19 December 2026. Their saved headers report HTTP 200 responses and the JSON metadata reports 5,562 founding problems, 430 contribution-problem records and 85 entries in `commons.json`. The case-insensitive string-field searches used these exact queries:

- `coded diffraction`, `phase retrieval`, `wavefront`, `inverse scattering`, `super-resolution`
- exact identifier `2609.30825`
- author surnames `Cai`, `Jin`, `Wu`, `Xia`

The search counts were as follows. Counts are matching strings, so common surnames can occur in unrelated records.

| snapshot | coded diffraction | phase retrieval | wavefront | inverse scattering | super-resolution | 2609.30825 |
|---|---:|---:|---:|---:|---:|---:|
| `commons_founding.json` | 1 | 6 | 21 | 19 | 8 | 0 |
| `commons_contributions.json` | 1 | 4 | 2 | 0 | 0 | 0 |
| `commons.json` | 0 | 0 | 0 | 0 | 0 | 0 |

The sole coded-diffraction hit is solution #3577 for PC-90388, and it concerns a different infinite-dimensional pure-state tomography problem with unimodular Fourier patterns. The nearest optics records were opened and compared individually. The proposed problem has a fixed finite-dimensional truth, random bounded masks, shared-mask Fourier dependence, logarithmically many masks and a global PSD-secant inequality, so it is distinct from those records.

The prior live issue search used `OpenRSI-Foundation/physics-commons`, `state=all`, and the same topic, identifier and surname queries. It produced the nearby issue links recorded in `sources.md`, including #3706, #3386/#3577, #131 and #3814. A fresh API retry in this packaging run failed at DNS resolution for `api.github.com`, so no new live result is claimed here. The saved prior search and the dated HTTP-200 snapshots are the evidence used for this local package.

## Verifier audit

- Copied the prior verifier and ran it with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1`.
- Confirmed exact rational checks for the eight-atom law, direct-versus-lifted intensity, expected Gram identity, deterministic design, PSD witness, erased-pixel witness and union probabilities.
- Confirmed deliberate negative controls reject an invalid real-only law, a unitary-DFT normalization, an over-large lower-bound claim, a positive bound on an erased pixel, a missing form heading, a changed baseline exponent, a changed denominator and a mistyped arXiv identifier.
- The added source controls reject a missing adjacent PDF link and a changed `state=all` filter. The package control checks the README reproduction command and the log's stated limits and disposition.
- After adding the source and package controls, the generated stdout was compared with the final `verification_output.txt` using `cmp` and was byte-for-byte identical.
- `verify_all.py` imports only Python standard-library modules and compiles with `python3 -m py_compile`.

The verifier tests finite examples only. It does not settle the open probability theorem and does not replace expert review.

## Final local disposition

All six deliverables are present, the form and finite checks pass, the output is reproducible, and no online submission was made. The package is `STATUS: READY_TO_PROPOSE` subject to the human confirmation checkboxes in `proposal.md`.
