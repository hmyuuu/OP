# Source audit

Checked 20 December 2026 in Taipei. The mathematical references below use the printed page numbers of the PDFs opened directly. I checked the cited statements against the papers. I did not independently reprove the published theorems.

## Primary source

Janko Gravner, Alexander Holroyd, Sangchul Lee and David Sivakoff, *Polluted Modified Bootstrap Percolation*. [arXiv record](https://arxiv.org/abs/2503.15746) · [version 1 PDF](https://arxiv.org/pdf/2503.15746v1) · [journal DOI](https://doi.org/10.1214/25-ECP713).

The record and first-page arXiv stamp give **2503.15746v1**, math.PR, 19 March 2025. The date printed below the author list is 21 March 2025. The 11-page arXiv PDF downloaded for this check had SHA-256 `643418bbecb62918338500122cf5817b8e0bb7d3809c1b8c068aecdb45126ad5`.

| Location in the arXiv PDF | What was checked |
|---|---|
| [§1, p. 1](https://arxiv.org/pdf/2503.15746v1#page=1) | Independent three-state initialization, permanence of occupied and closed sites, and the need for an occupied neighbor along each coordinate axis. |
| [§1, p. 2, paragraph below Figure 1](https://arxiv.org/pdf/2503.15746v1#page=2) | The authors write, “It is unclear whether such a power can be removed, and we leave this as a natural open question.” The preceding sentence identifies a power of the double logarithm in the lower bound. The same paragraph describes the obstruction from narrow strips. |
| [Theorem 1.1, p. 2, (1.2)](https://arxiv.org/pdf/2503.15746v1#page=2) | With $L=\log(1/p)$, some $`C>0`$ suffices for $q\ge Cp^2/L$ to imply eventual occupation probability tending to **zero** as $q\to0$. The displayed limit uses $q$, and the hypothesis forces $p\to0$. |
| [Theorem 1.2, p. 3, (1.3)](https://arxiv.org/pdf/2503.15746v1#page=3) | For $`q\le p^2/[L(\log L)^4]`$, eventual occupation probability tends to **one** as $p\to0$. The abstract compresses the exponent. The displayed theorem gives the fourth power. |
| [§3, p. 6](https://arxiv.org/pdf/2503.15746v1#page=6) and [Lemma 3.3, p. 8](https://arxiv.org/pdf/2503.15746v1#page=8) | Box side $\lfloor nL/p\rfloor$, (G4) strip height $\lfloor n^2/p\rfloor$, closed count at most $n/4$, and $n=\lfloor\log L\rfloor$. The lemma uses $q\le p^2/(Ln^4)$. The proposal uses Theorem 1.2's unrounded denominator. |

Equation (1.1) on p. 2 concerns the ordinary two-neighbor rule. Two opposite neighbors alone never suffice in this proposal. The constant-factor formulation and its monotonicity argument are the draft's explicit interpretation of the source's prose question. The strip calculation and finite examples in the accompanying notes are independent deductions.

[Crossref's record](https://api.crossref.org/works/10.1214/25-ECP713) confirms the journal publication in *Electronic Communications in Probability* **30** (2025), 1–10. The publisher's PDF endpoint returned HTML. The DOI identifies the publication only. All page, equation and theorem references were verified in the directly opened arXiv PDF.

## Search for a later resolution

The [OpenAlex record](https://api.openalex.org/works/W4413288235) reported two citations. Its [expanded citing-works query](https://api.openalex.org/works?filter=cites:W4413288235&include_xpac=true&select=id,title,doi,publication_date,locations) returned both. The default query returned only the second paper below.

- Boštjan Brešar, Jaka Hedžet and Michael A. Henning, *On polluted bootstrap percolation in Cartesian grids*, 23 June 2025. [Record](https://arxiv.org/abs/2506.18345) · [PDF, p. 1](https://arxiv.org/pdf/2506.18345#page=1). The task is extremal seed placement on finite grids using a count of neighbors. There is no small-density conclusion for the directional rule on the infinite square lattice.
- Zihao Fang, Janko Gravner and David Sivakoff, *Two-stage Bootstrap Percolation*, 20 September 2025. [Record](https://arxiv.org/abs/2509.16541) · [PDF, pp. 1–3](https://arxiv.org/pdf/2509.16541#page=2). Their second stage permits state 1 to become state 2. Page 2 discusses fixed obstacles as background and cites the 2025 result. The two-stage conclusions on p. 3 do not supply the missing constant for the fixed-obstacle model.

A [title search](https://api.openalex.org/works?filter=title.search:polluted%20bootstrap%20percolation&select=id,title,publication_year,doi&per_page=60) also surfaced Google DeepMind's [formalization of v1](https://github.com/google-deepmind/formal-papers-2025/tree/6ef2753ce1aa0af97ab518e696ca3cd9f6a75421/arxiv/2503.15746). The [actual Lean statement, lines 778–783](https://github.com/google-deepmind/formal-papers-2025/blob/6ef2753ce1aa0af97ab518e696ca3cd9f6a75421/arxiv/2503.15746/Papers/arxiv_2503_15746/LowerBound.lean#L778-L783), retains the fourth power. I inspected the statement only. I did not run Lean.

## Other papers screened

- Yusuke Watanabe, [arXiv:2612.02542](https://arxiv.org/abs/2612.02542), 1 December 2026. [PDF, p. 2, Conjecture 1](https://arxiv.org/pdf/2612.02542#page=2). Rejected because [Physics Commons issue #1709](https://github.com/OpenRSI-Foundation/physics-commons/issues/1709) asks the same covering question.
- Wanfang Chen and Jiabao Yang, [arXiv:2612.28216](https://arxiv.org/abs/2612.28216), 17 December 2026. [PDF, pp. 3–5](https://arxiv.org/pdf/2612.28216#page=3). The introduction answers earlier threshold questions for the stated fixed-parameter cases. Those answered cases were excluded.

## Submission format

The [Physics Commons issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/419fe547f1b97175ace182b79f5fb3507b1e5205/.github/ISSUE_TEMPLATE/submit-problem.yml) was compared with the live version. The [contribution guide](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/CONTRIBUTING.md) distinguishes problems with a recent open source from newly posed questions. The draft uses the first form. The title is on the first line, followed by the twelve form headings in order.
