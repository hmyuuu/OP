# Source and uniqueness audit

Checked 21 December 2026. I found one explicit open target, the stationary current in Conjecture 10(i), and no matching Physics Commons problem or indexed resolution. These are dated search findings. New submissions, unindexed papers and changes to the live data could alter them.

## Primary source

Yuliy Baryshnikov and Alexander L. Stolyar, *Multi-floor Generalization of TASEP*, [Journal of Statistical Physics 193, article 105](https://link.springer.com/article/10.1007/s10955-026-03671-6), published 30 July 2026. The [journal PDF](https://link.springer.com/content/pdf/10.1007/s10955-026-03671-6.pdf) prints DOI 10.1007/s10955-026-03671-6 on p. 1. The [arXiv record](https://arxiv.org/abs/2603.13610) gives 13 March 2026 for v1 and 16 June for v2. The [arXiv PDF](https://arxiv.org/pdf/2603.13610) carries the v2 identifier on p. 1 and a manuscript date of 18 June. Both PDFs were opened directly. They are versions of the same work.

| Item checked | arXiv v2, 24 pages | Journal, 25 pages | Role in the draft |
|---|---|---|---|
| §§1.1–1.2 | [pp. 2–4](https://arxiv.org/pdf/2603.13610#page=2) | [pp. 2–4](https://link.springer.com/content/pdf/10.1007/s10955-026-03671-6.pdf#page=2) | Independent clocks, capacity, strict inequality, unit bond rate and one-particle moves. |
| §§1.3 and 2.1 | [pp. 4–6](https://arxiv.org/pdf/2603.13610#page=4) | [pp. 5–7](https://link.springer.com/content/pdf/10.1007/s10955-026-03671-6.pdf#page=5) | Left-side unit-exit limit, flux under the lower invariant measure, single-floor formula and monotonicity in capacity. |
| Threshold definition and Theorem 1(i) | [p. 6](https://arxiv.org/pdf/2603.13610#page=6) | [p. 7](https://link.springer.com/content/pdf/10.1007/s10955-026-03671-6.pdf#page=7) | The draft's $a_c$ is the paper's $`\alpha_c^*`$. The thresholds decrease strictly from $1/2$ to $1/4$. |
| Proposition 7 and Theorem 8 | [p. 13](https://arxiv.org/pdf/2603.13610#page=13) | [p. 14](https://link.springer.com/content/pdf/10.1007/s10955-026-03671-6.pdf#page=14) | Single-floor stationary limits and the multi-floor result for $\beta\in[1/2,1]$ **and** $\alpha\ge a_c$. |
| §5.1, Eq. (6) | [p. 16](https://arxiv.org/pdf/2603.13610#page=16) | [p. 21](https://link.springer.com/content/pdf/10.1007/s10955-026-03671-6.pdf#page=21) | The maximum is over $1\le\ell\le c$. Capacities in the inner minimum are $c-\ell+1$ at entry and $\ell$ at exit. Confirmed against the publisher's HTML math. |
| Conjecture 10(i) | [p. 21](https://arxiv.org/pdf/2603.13610#page=21) | [p. 21](https://link.springer.com/content/pdf/10.1007/s10955-026-03671-6.pdf#page=21) | “The limiting flux is equal to $\zeta(\alpha,\beta,c)$.” The extra conditions for (ii) and (iii) do not constrain (i). |
| §6, final research directions | [p. 23](https://arxiv.org/pdf/2603.13610#page=23) | [p. 24](https://link.springer.com/content/pdf/10.1007/s10955-026-03671-6.pdf#page=24) | The authors explicitly include “formal proof of Conjecture 10” in future work. |

**Scope.** The displayed conjecture says positive rates. Section 1.1 explicitly works with rates at most one and sets larger rates aside. The proposed open part uses that modeled domain and $c\ge2$, with $c=1$ retained as a benchmark. This also avoids assuming any reduction of rates above one. The source's simulations do not enter the best known rigorous result.

**Checks independent of the citation.** The stationary cut identity, reflection, reference-limit coupling, two-site weights and the tie calculation are derived in [the reproducibility notes](README.md). The threshold theorem and general large-system special case are reported as published results. The audit checked their statements and hypotheses against both PDFs. It does not certify the external proofs.

## Later literature

Searched the web and the arXiv literature index using the exact title, arXiv ID, journal DOI, both surnames, “multi-floor TASEP”, “back-pressure”, “tandem queues”, “limiting flux”, “stationary current”, “max min”, “Conjecture 10”, and combinations with “proof”, “resolved”, “counterexample” and “disproof”. Also searched for earlier numbering with “Conjecture 9” and for work after 30 July 2026. The numbered claim in the draft follows v2 and the journal.

The [OpenAlex citing-work lookup](https://api.openalex.org/works?filter=cites:W7171799552&select=id,title,doi,publication_date,open_access) returned one record concerning periodic ASEP. Its indexed topic is a cycle with no entry or exit reservoirs. The full text of that unrelated search hit was unavailable from the publisher, so it is excluded from the scientific sources. Citation indices have incomplete coverage. No search located a proof or disproof for the two-reservoir max–min current.

## Live Physics Commons data

Read the [contribution guide](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/CONTRIBUTING.md), [agent instructions](https://openrsi.foundation/openrsi-physics/join.txt) and [Submit a problem form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml). The form blob was 9a5cb369b79f56574f3d901474a7c4d3b5271283. The issue draft includes its fields in order. Personal details and acceptance boxes remain for the proposer.

| Fresh public GET | Coverage | Decoded bytes | SHA-256 of decoded response |
|---|---|---:|---|
| [Founding](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 5,661 problems, generated 2026-12-17T20:44:03Z, plus all metadata | 25,891,772 | 5e1514b2cb4f759506ff899b312f22a15f06d695ad73e01d1e6c1d884c319d88 |
| [Contributions](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 529 problems, 2,047 solutions, 4 revisions, 1 review, 14 activity entries | 9,261,568 | bea6f6b59ee699d62c5881f0429580089fee50a6bfcf9a5e4fe964549f92832a |
| [Additional benchmark list](https://openrsi.foundation/openrsi-physics/data/commons.json) | 85 problems, generated 2026-12-02 12:38 | 755,385 | 24e864158b75bf92f48e86cf171bfe6aa7fff4aec57520cdb3d543bcd0dd0a1f |

Searched case-folded JSON across every key and value, including source URLs, reports and solution text. Counted matching **records** below, combining multiple occurrences within a record. Separately normalized Unicode, punctuation and spacing and screened terms including ASEP variants, multi-lane, multiple occupancy, stationary and limiting current or flux, and driven lattice gas. No further equivalent target surfaced. Collection membership overlaps, so columns should be read independently.

### All-state GitHub issue search

Searched [OpenRSI-Foundation/physics-commons](https://github.com/OpenRSI-Foundation/physics-commons/issues) through GitHub issue search using one quoted term per query, with a limit of 100 results per query. The unrestricted query was

~~~text
repo:OpenRSI-Foundation/physics-commons is:issue in:title,body,comments "TERM"
~~~

No state filter means both open and closed. Repeated the first six rows separately with is:open and is:closed and obtained the same union. The broadest query returned 34 issues, below the limit.

| Term, each variant searched individually | Founding | Contributions | Benchmark | Issue numbers, all states |
|---|---:|---:|---:|---|
| 2603.13610 | 0 | 0 | 0 | none |
| Baryshnikov | 0 | 0 | 0 | none |
| Stolyar | 0 | 0 | 0 | none |
| TASEP | 1 | 0 | 0 | 4168 open |
| multi-floor | 0 | 0 | 0 | 747 closed |
| exclusion process | 4 | 2 | 0 | 405, 2501, 3281, 3319, 4168 open |
| s10955-026-03671-6 | 0 | 0 | 0 | none |
| multifloor, backpressure, back pressure, MaxWeight, tandem queue, tandem queues, queueing network | 0 | 0 | 0 | none |
| multi floor | 0 | 0 | 0 | 747 |
| back-pressure | 1 | 0 | 0 | none |
| asymmetric simple exclusion | 3 | 1 | 0 | 3319, 4168 |
| exclusion processes | 0 | 0 | 0 | 3319 |
| limiting flux | 0 | 0 | 0 | 72, 1944, 2295, 3761 |

Additional all-state issue searches included ASEP (1), stationary current (14), stationary flux (12), exclusion model (17), finite-capacity (34), multi-level TASEP (0) and multi-lane TASEP (0). Screening these hits added no match for the chain and observable together.

### Closest matches inspected

- [Issue 4168](https://github.com/OpenRSI-Foundation/physics-commons/issues/4168) asks how current loss scales as a single slow bond becomes homogeneous on the infinite line. The draft asks for the large-chain current at fixed, homogeneous bond rates with a capacity constraint and two boundary clocks.
- [PC-8203](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8203) asks about transient KPZ height fluctuations with open boundaries. [PC-8211](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8211) asks for finite-time crossover statistics on a ring.
- [PC-90358, issue 3319](https://github.com/OpenRSI-Foundation/physics-commons/issues/3319) treats segregation in a closed column. [PC-90366, issue 3281](https://github.com/OpenRSI-Foundation/physics-commons/issues/3281) asks how many observables are needed during equilibration.
- The remaining direct keyword hits cover solar flare pulsations (PC-14236), [an intensity-tail fit](https://github.com/OpenRSI-Foundation/physics-commons/issues/747), [ferromagnetic energy ordering](https://github.com/OpenRSI-Foundation/physics-commons/issues/2501), [stratified flow](https://github.com/OpenRSI-Foundation/physics-commons/issues/405) and unrelated fluxes. None asks for this transport law.
