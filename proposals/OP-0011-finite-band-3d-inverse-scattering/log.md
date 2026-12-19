# OP-0011 · Research and verification log

**19 December 2026.** I read the supplied brief first. I used public read-only sources, the [current problem form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) and [contribution guidance](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/CONTRIBUTING.md). No issue, comment, message to a third party or public upload was made. This log summarizes the research. No agent session was exported.

## Selection and open status

1. I screened recent arXiv results on phase-only wavefront design, Fourier super-resolution, and inverse scattering. The phase-mask depth question in [Girouard and Quesada, arXiv:2508.20010](https://arxiv.org/abs/2508.20010), [PDF p. 6](https://arxiv.org/pdf/2508.20010#page=6), already appeared in [issue #131](https://github.com/OpenRSI-Foundation/physics-commons/issues/131). I excluded it. The ID alone found that issue even though both catalog scans had zero ID hits.
2. I selected the exact finite-band implication in [Qiu, Xu and Zhao, §5, p. 12](https://arxiv.org/pdf/2610.14978#page=12). I checked both angular variables, all wavenumbers in the band, the real Schwartz class and the conditional result against the primary PDFs. [Source notes](sources.md) record the checks. The newer paper restates an earlier question and explicitly identifies its status.
3. Web and full-text literature searches included the exact title, `2610.14978`, `Schwartz potentials scattering amplitudes frequency interval uniqueness`, `Question 1.4.7 scattering amplitudes`, `finite-band Schwartz far-field Qiu`, `inverse scattering nonuniqueness finite energy interval Schrödinger potentials`, `transparent potentials` and `Novikov Henkin Corollary 2.5a Fourier ball`. I looked for proofs as well as counterexamples. I found no resolution for arbitrary real potentials in this class. Single-energy transparency, higher-frequency stability under exponential decay and finite-radius measurements change the hypotheses.

## Live duplicate check

I fetched both public JSON files from the Physics Commons website. Counts refer to the retrieved snapshots, which can change independently of GitHub.

| Snapshot | Coverage | Bytes | SHA-256 |
|---|---|---:|---|
| [Founding](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | Generated 2026-12-17 20:44:03 UTC, 5,557 problems plus ancillary sections | 24,263,196 | `dfc1fc6969e82d1fd393fbbd9e325ed0f58fc620fb9e5affc67005e3f744cf2f` |
| [Contributions](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | Activity updated 2026-12-19, 425 problems, 1,752 solutions, four revisions, one review and activity metadata | 7,539,330 | `5c074698d02667ddb287e71376a57712cd5fbba7662555d5d1b65d5b81b9e254` |

**Method.** I searched all sections, serializing each list member or dictionary entry with its key, including nested sources, statements, titles, evidence and results. I normalized Unicode with NFKC, case-folded, unified dash variants and collapsed whitespace. I counted records once per term using whole-word boundaries for text and literal substrings for identifiers. I also screened combinations of scattering, Schwartz, Helmholtz, recovery, far field, wavenumber and potential terms.

For [GitHub issues](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue) I used the GitHub search connector scoped to `OpenRSI-Foundation/physics-commons` with `is:issue` and each quoted search term. **All states** were included (`state=all` semantics). The connector restricts to open or closed only when a state filter is supplied, so I left it unset. The results contained both. GitHub tokenizes punctuation differently from the local scan. The two catalog columns and the two issue columns are independent counts.

| Search | Founding | Contributions | Open issues | Closed issues |
|---|---:|---:|---:|---:|
| 2610.14978 | 0 | 0 | 0 | 0 |
| Schwartz potentials | 0 | 0 | 0 | 0 |
| Schwartz potential | 0 | 0 | 0 | 1 |
| inverse scattering | 13 | 0 | 9 | 1 |
| potential scattering | 2 | 0 | 2 | 2 |
| scattering amplitude | 18 | 2 | 10 | 9 |
| far-field | 16 | 8 | 21 | 5 |
| multiple wavenumbers | 0 | 0 | 0 | 0 |
| finite-band | 5 | 5 | 19 | 31 |
| scattering data | 8 | 2 | 4 | 3 |
| Qiu | 12 | 7 | 7 | 3 |
| Xu | 35 | 20 | 45 | 39 |
| Zhao | 30 | 24 | 32 | 37 |
| Dong Qiu, Xiang Xu, Yue Zhao (each separately) | 0 | 0 | 0 | 0 |
| 2103.07667 | 0 | 0 | 0 | 0 |
| 10.1070/RM1987v042n03ABEH001419 | 0 | 0 | 0 | 0 |
| Novikov | 0 | 0 | 3 | 2 |
| Henkin, Khenkin, Bhowmik, Pusti (each separately) | 0 | 0 | 0 | 0 |
| Ray | 343 | 46 | 130 | 62 |

Additional terms in both searches included `inverse potential`, `Fourier-ball`, `far field`, `farfield`, `scattering amplitudes`, `Fourier transform of the potential`, `1.4.7`, `Schwartz class`, `Schwartz functions`, `wavenumber`, `backscattering`, `multi-frequency`, `Lippmann-Schwinger`, `Feldman`, `Salo`, `Uhlmann` and `Chernoff`. GitHub searches combining `"Schwartz" "scattering"` and `"Schwartz" "potential"` returned 2 and 10 issues respectively. The common word `Ray` hit the 100-result limit. I partitioned it by creation date before December 10, December 10–15 inclusive, the 16th, the 17th, the 18th, and from the 19th onward. The counts were 10, 25, 36, 48, 48 and 25, all below the limit. The combined search for the selected problem and its background returned 538 distinct issues, 313 open and 225 closed. I screened their titles and bodies for related formulations and inspected the close matches below.

## Nearest matches

| Record | Decisive difference |
|---|---|
| [#3568](https://github.com/OpenRSI-Foundation/physics-commons/issues/3568) | Only planar backscatter at all positive frequencies, with compact contrast multiplied by $k^2$. The proposal uses independent 3D angles over a bounded band and a fixed additive potential. |
| [#3279 / PC-90355](https://github.com/OpenRSI-Foundation/physics-commons/issues/3279) | Orientation-averaged forward data for five point scatterers. The unknown is a finite configuration. |
| [#3613](https://github.com/OpenRSI-Foundation/physics-commons/issues/3613) | Vanishing of a planar indicator transform on an off-center complex circle. It has no pair of 3D total fields. |
| [#3706](https://github.com/OpenRSI-Foundation/physics-commons/issues/3706) | Local stability of a finite diffraction-intensity map on random supports. |
| [#777](https://github.com/OpenRSI-Foundation/physics-commons/issues/777) | The singular `Schwartz potential` hit concerns a comparison potential in a crystal-stability calculation. |
| [PC-1127](https://openrsi.foundation/openrsi-physics/#commons/PC-1127) and [PC-9138](https://openrsi.foundation/openrsi-physics/#commons/PC-9138) | Counting or existence of resonances for compactly supported potentials. |
| [PC-3618](https://openrsi.foundation/openrsi-physics/#commons/PC-3618) and [PC-12090](https://openrsi.foundation/openrsi-physics/#commons/PC-12090) | Passive electromagnetic suppression bounds and multislice electron ptychography, respectively. |
| [PC-1568](https://openrsi.foundation/openrsi-physics/#commons/PC-1568) | Time-dependent statistics of a one-dimensional nonlinear Schrödinger field. |

**Finding.** No duplicate located in the three required sources on the search date. This is a dated search result, subject to indexing delays and differently phrased entries.

## Local checks

I used one process at a time for computations with `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1` and `RAYON_NUM_THREADS=1`. The [verifier](verify_all.py) ran with `python3 -I -B verify_all.py > verification_output.txt`. I compared a fresh run byte for byte with the [captured output](verification_output.txt). I also passed the example through standard input and ran every invalid fixture separately in both direct and standard-input modes. Each of the 42 invalid invocations exited 1 with its expected diagnostic. The exact shell calculation tests a false inference from first-order data. General injectivity remains an expert-reviewed research question.
