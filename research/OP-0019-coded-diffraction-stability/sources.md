# Evidence for the coded diffraction stability question

## Primary source

Jian-Feng Cai, Zhibo Jin, Tong Wu and Ruizhe Xia, *Stable Recovery and Benign Overparameterized Landscapes for Phase Retrieval from Coded Diffraction Patterns*. The [arXiv record](https://arxiv.org/abs/2609.30825v1) lists v1 on 25 September 2026. The [38-page PDF](https://arxiv.org/pdf/2609.30825v1) has the same title, author order, identifier and version on p. 1. The [DOI](https://doi.org/10.48550/arXiv.2609.30825) identifies the preprint. No journal publication is assumed.

On [p. 36, §VIII](https://arxiv.org/pdf/2609.30825v1#page=36), the authors explicitly ask “are the logarithmic factors intrinsic, or can one obtain a dimension-independent lower isometry constant?” The draft takes this first question alone. It spells out the quantifiers using Theorem 2. Only the coefficient in its conclusion changes.

| PDF location | Check against the draft |
|---|---|
| [§I, p. 2](https://arxiv.org/pdf/2609.30825v1#page=2) | The optical approximation is Fraunhofer diffraction. One mask produces a whole pattern of correlated Fourier intensities. |
| [§II-A, p. 5, (5)–(6)](https://arxiv.org/pdf/2609.30825v1#page=5) | $`F^*F=nI`$, $m=nL$, $`a_{\ell k}=D_\ell^* f_k`$. Cyclicity of trace gives $`\mathrm{tr}(aa^*H)=a^*Ha`$. Substitution of $`xx^*`$ gives the measured intensity. Reversing the Fourier sign just permutes the frequencies. $Q$ abbreviates the left side of (11). |
| [Assumption 1, p. 5, (7)–(8)](https://arxiv.org/pdf/2609.30825v1#page=5) | Independent entries across pixels and masks, symmetry in law, zero first and second complex moments, absolute moments of orders two and four equal to 1 and 2, bounded magnitude. The four nonzero atoms have mass $1/8$ each. The remaining mass is at zero. Since $`2=\mathbb E\lvert d\rvert^4\le M^2\mathbb E\lvert d\rvert^2`$, restricting to $M\ge\sqrt2$ drops no law. |
| [§II-B, p. 6](https://arxiv.org/pdf/2609.30825v1#page=6) | The unit truth is independent of the masks. The logarithm is natural. |
| [Theorem 2, p. 7, (9)–(11)](https://arxiv.org/pdf/2609.30825v1#page=7) | For each $\omega\ge1$ the constants depend only on $M,\omega$. The interval endpoints multiply $\log n$. The size condition is eventually automatic since $\log^4(2n)/n\to0$. Failure is at most $Cn^{-\omega}$. Uniformity covers the entire positive semidefinite cone for this truth. The denominator is $\log^4(2n)$ in the **squared** inequality. |
| [Theorem 2 proof, pp. 16–18](https://arxiv.org/pdf/2609.30825v1#page=16) | Checked the closing argument against the exponent and probability. After absorption in (60), (61) costs $\sqrt{\Gamma_{n,m}}$ in norm. The normal part is controlled by its trace in (62). Orthogonality gives a factor $\Gamma_{n,m}$ after squaring. Equation (48) puts this at order $\log^4(2n)$. Taking the lower mask multiplier large absorbs the exponential failure term into the polynomial one. |
| [Corollary 3, pp. 7–8, (12)–(13)](https://arxiv.org/pdf/2609.30825v1#page=8) | Two residuals of norm at most $\delta$ give $`\|\mathcal A(X-X_\star)\|_2\le2\delta`$. Thus a lower coefficient $`s>0`$ in the squared bound gives error at most $2\delta/\sqrt{s nL}$. Taking $s=c_0/\log^4(2n)$ recovers the stated loss. Taking $s=c$ gives the proposed consequence. |

These checks establish what the paper states and verify the displayed conversions. The general probability theorem is cited work. The offline tests independently check finite instances.

## Literature screened for overlap or resolution

These papers were checked directly against their arXiv records and PDFs. They are background for the search and supply no additional hypotheses for the proposal.

- Meng Huang, Jinming Wen and Ran Zhang, [*Recovery Performance of PhaseLift for Phase Retrieval from Coded Diffraction Patterns*](https://arxiv.org/abs/2509.10300), v2, 13 October 2025. The [PDF, pp. 1 and 5](https://arxiv.org/pdf/2509.10300#page=5) concerns error estimates for PhaseLift. Its discussion of the noiseless mask count predates the next paper.
- Gao Huang and Song Li, [*PhaseLift for Coded Diffraction Patterns: Optimal Sampling Rate*](https://arxiv.org/abs/2608.02450), v1 submitted 3 August 2026. The [PDF, pp. 1 and 3](https://arxiv.org/pdf/2608.02450#page=3) reports noiseless recovery with logarithmically many masks. Uniqueness at zero residual alone supplies no dimension-independent slope against all positive semidefinite competitors. The title page is dated 4 August, while the arXiv stamp and record give 3 August.
- Meng Huang and Tianjiao Wang, [*The Gauss–Newton Method for Phase Retrieval from Coded Diffraction Patterns*](https://arxiv.org/abs/2610.18021), v1, 13 October 2026. The [PDF, pp. 1 and 3](https://arxiv.org/pdf/2610.18021#page=3) addresses an iterative method with resampled or fixed data and local convergence conditions. It does not provide the global bound posed here.

The web and research-index searches recorded in [the audit log](log.md) found no subsequent proof or disproof of the exact assertion. Index coverage and the state of a live repository can change.

## Commons records

The [issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) supplied the heading order. The live [founding collection](https://openrsi.foundation/openrsi-physics/data/commons_founding.json), [contributions](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json), [additional list](https://openrsi.foundation/openrsi-physics/data/commons.json) and [repository issues](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue) were searched independently.

| Nearby record | Decisive distinction |
|---|---|
| [Issue #3706](https://github.com/OpenRSI-Foundation/physics-commons/issues/3706) | One unmasked pattern, random known support, real amplitudes and generic local Jacobian rank. Here the signal is fixed, the masks are random and the bound is global over matrix candidates. |
| [Issue #3386](https://github.com/OpenRSI-Foundation/physics-commons/issues/3386) and [solution #3577](https://github.com/OpenRSI-Foundation/physics-commons/issues/3577) for [PC-90388](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90388) | Stable pure-state tomography on an infinite-dimensional space. The Fourier example in #3577 uses unimodular masks. Unit modulus forces fourth moment 1, excluding it from (7). Its fixed number of settings and uniformity over signals also differ. This solution accounts for the single coded-diffraction phrase in each required JSON file. |
| [PC-90384](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90384) and [PC-5656](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5656) | Quadrature ambiguities and nonclassical pulse measurements. Neither asks for this random-mask stability estimate. |
| [PC-431](https://openrsi.foundation/openrsi-physics/#commons/p/PC-431) and [solution #1153](https://github.com/OpenRSI-Foundation/physics-commons/issues/1153) | Attosecond vector-field diagnostics and affine intensities with a reference. The proposed measurements are homogeneous in intensity. |
| [PC-12090](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12090) and [PC-6526](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6526) | Multislice electron ptychography and heralded electron preparation, respectively. Both have different forward models and experimental targets. |
| [Issue #131](https://github.com/OpenRSI-Foundation/physics-commons/issues/131) and [issue #3814](https://github.com/OpenRSI-Foundation/physics-commons/issues/3814) | Universal synthesis with phase planes and Fourier mixers. They concern implementing a transformation, while this question concerns estimating an incident field from intensities. |

## Uniqueness search record

The prior review run fetched the three required Commons snapshots and retained their HTTP headers beside the review package. The snapshots were served with HTTP 200 on 19 December 2026. Their JSON metadata reports 5,562 founding problems, 430 contribution-problem records and 85 entries in the additional list. The search was case-insensitive over every string field in each file. The query set was `coded diffraction`, `phase retrieval`, `wavefront`, `inverse scattering`, `super-resolution`, `2609.30825`, and each of `Cai`, `Jin`, `Wu`, and `Xia`.

The exact arXiv identifier `2609.30825` has zero matches in all three snapshots. The only `coded diffraction` match is in solution #3577 for PC-90388, where it refers to a finite family of unimodular Fourier patterns inside a different infinite-dimensional tomography problem. The other topic matches are distinct optics, microscopy or nonlinear-wave records. Surname matches are common-name matches and do not contain this identifier or this four-author CDP stability statement. The cited nearest records in the Commons table above were opened individually.

The GitHub issue search used repository `OpenRSI-Foundation/physics-commons`, `state=all`, and the same topic, identifier and surname queries. It returned the nearby issue links listed above, with no issue matching the complete random-mask, PSD-secant, dimension-independent lower-isometry assertion. A fresh API refresh during this packaging retry was blocked by the sandbox DNS resolver, so the saved 19 December snapshots and the prior live issue search are the evidence for this audit. No issue, comment or other online material was posted.

## Direct PDF audit

The primary PDF and the three adjacent arXiv PDFs named above were opened through their direct `/pdf/` endpoints. The primary local copy is 38 pages and carries the arXiv stamp `2609.30825v1 [cs.IT] 25 Sep 2026`. The adjacent PDFs identify `2509.10300v2` on 13 October 2025, `2608.02450v1` on 3 August 2026 (the title page says 4 August), and `2610.18021v1` on 13 October 2026. Their abstracts and model sections support the distinctions stated above. No claim in the proposal treats an adjacent paper as a proof of the proposed bound.
