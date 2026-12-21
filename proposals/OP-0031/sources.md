# Sources and verification

Checked on 21 December 2026 UTC, spanning 21–22 December in Taipei. The proposal rests on one published article.

## Primary article

Fioralba Cakoni, Narek Hovsepyan and Michael S. Vogelius, [Far field broadband approximate cloaking for the Helmholtz equation with a Drude-Lorentz refractive index](https://doi.org/10.1016/j.matpur.2023.12.001), *Journal de Mathématiques Pures et Appliquées* **182** (February 2024), 285–318.

- [Crossref](https://api.crossref.org/works/10.1016/j.matpur.2023.12.001) returns a journal article with that DOI, title, author order, month, volume, page range and Elsevier PII S0021782423001526. The DOI resolved to the Elsevier record for that PII. The [Elsevier article API](https://api.elsevier.com/content/article/pii/S0021782423001526) independently returned the title, DOI, journal and cover month. The [Rutgers institutional record](https://www.researchwithnj.com/en/publications/far-field-broadband-approximate-cloaking-for-the-helmholtz-equati-2/) indexed by web search identifies the contribution as peer-reviewed.
- The [published introduction](https://www.sciencedirect.com/science/article/abs/pii/S0021782423001526) explicitly says “we conjecture that a sequence of complex transmission eigenvalues accumulate at a point” and identifies the symmetric pair on the boundary, with imaginary part $-1/2$. Publisher text indexed under that PII also gives the opening of Theorem 3.1, its threshold, the pole formula and the equivalence of the two transmission problems. The direct ScienceDirect page and accepted-manuscript requests returned HTTP 403. The indexed publisher excerpts, metadata and directly opened full author manuscript are distinguished here because the paginated version of record was unavailable for a line-by-line comparison.
- The [arXiv record](https://arxiv.org/abs/2304.09461) and [full manuscript](https://arxiv.org/pdf/2304.09461) agree with the journal record and available excerpts on title, author order, physical setup and the conjecture. The last author's middle initial is omitted on arXiv. Version 1 was submitted on 19 April 2023. [OpenAlex W4389398218](https://api.openalex.org/works/W4389398218) lists both the DOI and this arXiv location. All page numbers and numbered locators below refer to the full manuscript.

## Audit of the statement

| Location | Checked against the manuscript |
|---|---|
| [§2, p. 4, (2.1)–(2.3)](https://arxiv.org/pdf/2304.09461#page=4) | The radial map sends $\varepsilon$ to 1 and fixes 2. Dispersion is additive in physical coordinates with denominator $k_\varepsilon^2-k^2-ik$. |
| [p. 6, (2.11) and Theorem 3.1](https://arxiv.org/pdf/2304.09461#page=6) | The physical shell has a soft inner boundary and matching value and conormal derivative at 2. Parts (i) and (ii) give the axis exclusion and negative-conjugate symmetry. Part (iii) assumes $k_\varepsilon>1/\sqrt2$ and proves discreteness in the open complement of a compact region. The region's boundary contains $\kappa$. |
| [p. 7, Conjecture 3.2](https://arxiv.org/pdf/2304.09461#page=7) | The conjecture asks whether $\kappa$ is a limit point for (2.11). The other pole follows by symmetry. The formulation with every positive radius is precisely the limit-point condition. |
| [§4.1, pp. 9–10, (4.1) and Remark 4.1](https://arxiv.org/pdf/2304.09461#page=9) | Only the shell field is pulled back. The ball field remains defined through the origin. The coefficient becomes $1+\lvert\det DF\rvert/D(k)$ and the outer derivatives agree. The stated weak solution spaces and traces are those following (4.1). |
| [§4.2, pp. 13–15](https://arxiv.org/pdf/2304.09461#page=13) | For $d=2$, $\varepsilon=1/2$, $k_\varepsilon=2$, the authors plot the determinant for $n=1,7,12$. Their discussion of roots indexed by increasing angular order is stronger than the named limit-point conjecture. The draft asks only the latter. |

For clarity the draft fixes $0<\varepsilon<1$, the radius range in which the inner ball is expanded to the unit ball. The paper introduces $\varepsilon$ as a small positive parameter. It is held fixed in this spectral question. No broadband growth condition is assumed.

### Independent algebra

The radial image radius is $\rho(r)=(r+2-2\varepsilon)/(2-\varepsilon)$. The radial stretch is $\rho'(r)$ and each of the $d-1$ tangential stretches is $\rho(r)/r$. Multiplication gives the displayed $J_d$. Thus $\int_\varepsilon^2 J_d(r)r^{d-1}\,dr=(2^d-1)/d$. Completing the square gives $D(k)=k_\varepsilon^2-1/4-(k+i/2)^2$, so the roots are simple, distinct and off both axes. Conjugating the equations sends $k$ to $-\overline{k}$. These identities also check the sign and the use of the Jacobian in the numerator.

In two dimensions substituting a single angular harmonic gives

$$
r^2 y''+ry'+\left[k^2r^2+\frac{k^2 r(r+2-2\varepsilon)}{(2-\varepsilon)^2 D(k)}-n^2\right] y=0.
$$

This agrees with the radial equation after (4.10). Normalize $y(\varepsilon)=0$, $y'(\varepsilon)=1$. For the regular ball field use $b(r)=n!J_n(kr)/k^n$ for the nonzero test frequencies, where $J_n$ here means the Bessel function. The two outer equations are dependent exactly when $b(2)y'(2)-b'(2)y(2)=0$. This removes the inner constraint from the authors' three-row determinant. The normalizations and sample values in the script are independent calculations.

## Search for a later resolution

I searched the title, DOI, surname combinations, “Conjecture 3.2”, “finite accumulation point of transmission eigenvalues”, Drude–Lorentz poles, dispersive cloaking and frequency-dependent interior transmission spectra in general web and scholarly full-text search. I also checked the [OpenAlex forward-citation query](https://api.openalex.org/works?filter=cites:W4389398218) and opened both papers it returned.

1. Narek Hovsepyan, [On the distribution of Born transmission eigenvalues in the complex plane](https://doi.org/10.3233/ASY-231868), *Asymptotic Analysis* **136** (2024), 27–60. The [published PDF, pp. 27–30](https://journals.sagepub.com/doi/pdf/10.3233/ASY-231868#page=1) and [matching arXiv:2304.09470](https://arxiv.org/abs/2304.09470) study a first-order approximation. Its discreteness result concerns a different spectral problem.
2. Fioralba Cakoni, Narek Hovsepyan, Matti Lassas and Michael Vogelius, [On the Lack of External Response of a Nonlinear Medium in the Second-Harmonic Generation Process](https://doi.org/10.1137/24M1669700), *SIAM Journal on Mathematical Analysis* **57**(2) (2025), 1370–1405. The [publisher record](https://epubs.siam.org/doi/full/10.1137/24M1669700) and [matching manuscript, arXiv:2401.00998](https://arxiv.org/pdf/2401.00998) concern coupled fields at the fundamental and its second harmonic.

I found no proof or counterexample for the full dispersive shell in these searches. Index coverage and citation lag limit that conclusion.
