# Evidence for the finite-copy mixed Gaussian sensing problem

Checked 28 December 2026, Asia/Taipei. The published paper asks for optimal few-copy readout. The proposed equality tests a particular attainable strategy in the mixed single-mode case. No source is being credited with asserting that equality.

## Published source

Javier Navarro, Simon Morelli, Mikel Sanz and Mohammad Mehboudi, “On super additivity of Fisher information in fully Gaussian metrology,” *Quantum Science and Technology* **11** (4), 0450f4 (2026), IOP Publishing. **[10.1088/2058-9565/aec629](https://doi.org/10.1088/2058-9565/aec629)**.

- The [publisher record](https://iopscience.iop.org/article/10.1088/2058-9565/aec629) identifies single-anonymous peer review. The [journal PDF](https://iopscience.iop.org/article/10.1088/2058-9565/aec629/pdf) lists revision on 29 October, acceptance on 24 November and publication on 4 December 2026.
- The [Crossref record](https://api.crossref.org/works/10.1088/2058-9565/aec629) returns the same DOI, title, volume, issue, article identifier and online date. [arXiv:2512.20534v2](https://arxiv.org/abs/2512.20534v2) links the same published DOI. The first preprint appeared on 23 December 2025, so an October 2026 response can predate journal publication.
- The opened journal PDF has an IOP cover sheet, so printed page $p$ is PDF page $p+1$ in the downloaded file. The following locations use **printed** pagination.

| Location | What it establishes |
|---|---|
| p. 2, section 2, Eq. (3) | The Gaussian outcome convention gives ordinary covariance $(\sigma+M)/2$. |
| p. 3, Eqs. (5)–(8) and following paragraph | The two information terms have factors $2$ and $1/2$. The supremum includes homodyne limits. The paragraph allows “a pure covariance matrix” for the measurement. |
| pp. 3–5, Result 1, Eqs. (12)–(16) | For copies of a single mode, displacement-only and covariance-only optima are additive. The pure-seed decomposition on p. 4 yields inverse eigenvalues $(\nu+z)^{-1}$ and $z/(1+\nu z)$. |
| pp. 5–6, Result 2, Eqs. (17)–(19) and Fig. 1 | Optimizing the two terms separately gives an upper bound. A real linear optical network concentrates the mean. The strategy in Eq. (19) uses a mean-optimal measurement on the displaced output. |
| p. 7, section 8 (Discussion), last two lines | “It is still an open problem to find the optimal global Gaussian strategies in the limit of few copies.” |
| p. 12, Appendix C | Simultaneous one-copy optimality of both contributions eliminates any advantage from measuring copies jointly. |

## Scope of the literature check

I found no proof or counterexample for the proposed **mixed**, identical-copy, fixed-measurement equality. That is a bounded literature assessment. In particular, the source's asymptotic argument alone cannot certify any finite- $m$ optimum.

- Anonymous, [*One bright mode is enough: exact finite-copy Gaussian Fisher information for pure single-mode models*](https://www.evidencepress.org/releases/finite-copy-gaussian-metrology/), Evidence Press, 31 October 2026, v1.0.0-candidate. Theorem 1 as summarized there assumes a pure family, with normalized covariance $I_2$ and a traceless covariance derivative. Its limitations and first suggested project explicitly identify mixed single-mode families as unresolved. This is an unrefereed claim. The proposal uses $`\nu>1`$ throughout and requires no result from that manuscript.
- Jiaxin Liu, Zuoxian Wang and Danyue Ma, [*Gaussian Fisher Information Is Superadditive*](https://arxiv.org/pdf/2610.02625), 2 October 2026, p. 1, including the discussion of Ref. [42]. Their Bell-homodyne advantage uses unequal mode widths and a parameter encoded in the widths. Here all input copies have the same symplectic eigenvalue and both moments change.
- Leonardo A. M. Souza, Enrico Russo, Gerardo Adesso and Rosario Lo Franco, [*Fisher-Efficiency Optimization of Multimode Gaussian Measurements*](https://arxiv.org/pdf/2611.39052), PDF dated 1 December 2026, p. 1. Their robust design maximizes the minimum efficiency over perturbation directions. The present objective fixes one direction $(v,H)$ and optimizes its absolute information.
- [*A fully Gaussian quantum Stein's lemma*](https://arxiv.org/abs/2609.40307), 30 September 2026, concerns asymptotic hypothesis testing. Its operational objective differs from finite-copy local parameter estimation.

The [OpenAlex journal record](https://api.openalex.org/works/https://doi.org/10.1088/2058-9565/aec629) and the [preprint lookup](https://api.openalex.org/works/https://doi.org/10.48550/arXiv.2512.20534) both gave `W7117236173`. The [citing-works query](https://api.openalex.org/works?filter=cites:W7117236173&per_page=100) returned 12 records, all dated 2026. I screened all 12 by title and checked abstracts or text for the relevant entries. The three closest are the first three items above. Four others address [Barankin bounds](https://arxiv.org/abs/2609.10157), [continuous monitoring](https://arxiv.org/abs/2607.15978), [Doppler metrology](https://doi.org/10.1088/2058-9565/ae77e9) or [regional quantum field information](https://arxiv.org/abs/2612.10065). The remaining five concern geometry, field theory or cosmology. Crossref reported zero incoming references at retrieval, so the search also used OpenAlex and direct topic searches.

Selected web and full-text queries covering 2024–2026, including the period before the paper appeared, were

- `2024..2026 "Gaussian measurements" optimal Fisher information simultaneous "displacement" variance multiple identical copies finite homodyne two-copy Gaussian estimation one mode`
- `"2512.20534" Gaussian estimation other citations 2026 -site:arxiv.org/abs/2512.20534`
- `"finite-copy" "Gaussian Fisher information" mixed single-mode displaced 2026 "bright" mode`
- `"optimal global Gaussian" "finite" "Navarro" 2026 estimation few copies Fisher information super-additivity`
- `"super additivity of Fisher information" "Gaussian" 2026 mixed finite copy Fisher-optimal "measurement" after:2026-10-31`
- `"Gaussian Fisher information" finite copies mixed signals Gaussian measurements optimal bright mode superadditive`

## Exact benchmark derivation

This calculation is supplemental. It checks that optimizing the bright output matters even at four copies. It leaves the optimization over coupled Gaussian seeds open.

At $\nu=2$, $H=\mathrm{diag}(1,-1)$, write the one-mode mean derivative as $(\sqrt c,\sqrt c)^\top$. Let $a=1/(2+z)$, $b=z/(1+2z)$, $s=a+b$, $t=a-b$, $g=ab$. For an angle $\phi$ of the eigenvector belonging to $a$, put $r=t\sin(2\phi)$. Direct evaluation of the trace gives

```math
J_c=2c(s+r)+\tfrac12(a^2+b^2)-\tfrac12r^2,\qquad -t\le r\le t.
```

For fixed $z$, choose $r=\min(t,2c)$. The resulting two branches admit exact certificates.

1. When $t\ge2c$, the value is $2cs+s^2/2-g+2c^2$ with $s=(1+3g)/2$. This is convex in $g$. On $0\le z\le1$, $g=z/(2+5z+2z^2)$ increases and $t$ decreases. Thus it suffices to check $z=0$, where the value is $c+1/8+2c^2$, and the switch to the other branch.
2. When $t\le2c$, the value is $4ca+g$. For a proposed upper bound $B$, the residual multiplied by $(2+z)(1+2z)$ is $2Bz^2+(5B-8c-1)z+2B-4c$. The script checks its positive leading coefficient and nonpositive discriminant. This also covers the switch.

| Role | $c$ | Exact maximum $B$ | Attaining $(z,\sin(2\phi))$ |
|---|---:|---:|---|
| Dark | $0$ | $1/8$ | $(0,0)$ |
| One uncombined input | $1/25$ | $841/5000$ | $(0,4/25)$ |
| Bright after combining four | $4/25$ | $9/25$ | $(1/3,1)$ |

Consequently the best independent readout on the inputs gives $841/1250$. Mean-aligned homodyne on the bright output gives $8/25$ there, hence $139/200$ including three dark outputs. The finite squeezed seed gives $9/25+3/8=147/200$. The separate-term bound gives $4(2/25+1/8)=41/50$. The difference $17/200$ is room in an upper bound, with no assertion of an achievable improvement.

## Preparation log

1. Read the brief and retrieved the current public issue form. Looked for an explicit unresolved metrology question in a refereed journal. Excluded the unequal-frequency thermal-mode conjecture after locating a counterexample in the literature.
2. Checked the journal PDF and DOI, then screened citing works. Restricted the question to mixed probes after finding the pure-probe claim. Reoptimized the complete bright-mode objective to avoid testing the weaker displacement-only prescription.
3. Compared the identifiers, author names and scope against both live catalogs and open and closed GitHub issues. The queries and overlap decisions are in [duplicate_check.md](duplicate_check.md).
4. Used exploratory two-copy numerical checks to look for simple counterexamples. The final benchmark uses only exact fractions. Recomputed the four-copy Fisher information in the original input coordinates and checked the negative controls. The transcript in [verification_output.txt](verification_output.txt) is the standard run of [verify_proposal.py](verify_proposal.py).
