# Sources and open-status review

Checked 28 December 2026 in Asia/Taipei. The question is the sharp value of $\mathcal R^{\mathrm{NH}}_4$ for $d=3$ in the paper below. I found no determination of that value in the sources screened. This conclusion is limited to the indexed literature and records available at the time of the check.

## Peer-reviewed source and DOI verification

Aritra Das, Lorcán O. Conlon, Jun Suzuki, Simon K. Yung, Ping K. Lam and Syed M. Assad, [*Holevo Cramér-Rao bound: How close can we get without entangling measurements?*](https://doi.org/10.22331/q-2025-09-30-1867), **Quantum 9**, 1867 (30 September 2025). Published DOI **10.22331/q-2025-09-30-1867**.

The DOI resolver led to the [journal record](https://quantum-journal.org/papers/q-2025-09-30-1867/). Its DOI, authors, date, volume, article number and BibTeX agree. The journal [describes its peer review](https://quantum-journal.org/about/). I opened its [38-page PDF](https://quantum-journal.org/papers/q-2025-09-30-1867/pdf/) and checked the matching [author version](https://arxiv.org/abs/2405.09622v2). The latter supplies a second search identifier. The journal article is the source of the open question.

### Evidence from the published PDF

The page links below use printed page numbers. Short quotations preserve words and mathematical content with typography normalized.

- [Page 4, Eqs. (4)–(5)](https://quantum-journal.org/papers/q-2025-09-30-1867/pdf/#page=4) gives the NH block inequality, the condition “$`L_{jk}=L_{kj}`$ Hermitian” and the two local unbiasedness constraints.
- [Page 5, Eq. (6)](https://quantum-journal.org/papers/q-2025-09-30-1867/pdf/#page=5) defines the Holevo objective with the trace norm of the entrywise imaginary part. At the chosen origin the common squared-mean subtraction vanishes.
- [Page 6, Eqs. (9)–(12)](https://quantum-journal.org/papers/q-2025-09-30-1867/pdf/#page=6) first optimizes over points of a model and then over models with the same parameter count. The text specifies full rank. Eq. (12) treats the distinct most-informative measurement cost.
- [Page 7, Theorem 1](https://quantum-journal.org/papers/q-2025-09-30-1867/pdf/#page=7) gives “$\mathcal R_n^{\mathrm{NH}}\le n$”. Thus the dimension-three, four-parameter case has upper bound four.
- [Page 10, Fig. 4 and adjacent text](https://quantum-journal.org/papers/q-2025-09-30-1867/pdf/#page=10) separates random models, coordinate subsets and analytic examples. The general search allows arbitrary independent derivatives. [Appendix F, Table 1, p. 31](https://quantum-journal.org/papers/q-2025-09-30-1867/pdf/#page=31) gives 3.2365 for the restricted four-coordinate Gell-Mann search at the maximally mixed qutrit.
- [Page 13, Section 4, first paragraph](https://quantum-journal.org/papers/q-2025-09-30-1867/pdf/#page=13) explicitly states “The value of $\mathcal R^{\mathrm{NH}}_4$ for qutrits remains an open problem” and reports 3.25 in connection with Fig. 4. Neither decimal is used as a proved global optimum.

The proposal takes a supremum because faithful states and independent derivatives form an open domain. This retains the paper's sharp-constant question without presuming existence of a maximizer. Only the state and first derivatives enter the two costs. Any admissible tuple gives a positive local affine model since $`\lambda_{\min}(\rho)>0`$ and $`\|\sum_i\theta_iD_i\|`$ is continuous at zero. Conversely each regular differentiable model gives such a tuple at a point after translation. Strict positivity also ensures a positive Holevo denominator by the response constraints and Hilbert–Schmidt Cauchy–Schwarz.

## Citation and follow-up screening, 2024–2026

I screened the 13 entries in the journal's [Cited by list](https://quantum-journal.org/papers/q-2025-09-30-1867/) from Crossref and ADS, updated 26 December 2026. They include the preprint and publication of one Bayesian paper separately, and older work. I followed up the closest matches using abstracts, articles or specific PDF sections. The list alone cannot establish open status.

| Record examined | What distinguishes it from $R_{3,4}$ |
| --- | --- |
| S. K. Yung et al., [Phys. Rev. Research 6, 033315 (2024)](https://doi.org/10.1103/PhysRevResearch.6.033315), [abstract](https://arxiv.org/abs/2407.12466) | Compares bounds in two-parameter estimation. |
| A. Candeloro, Z. Pazhotan and M. G. A. Paris, [Quantum Sci. Technol. 9, 045045 (2024)](https://doi.org/10.1088/2058-9565/ad7498), [abstract](https://arxiv.org/abs/2403.07106) | Studies dimension and incompatibility with two- and three-parameter unitary encodings. |
| A. Das et al., [Nature Communications 17, 1821 (2026)](https://www.nature.com/articles/s41467-026-68529-7) | Estimates parameters of a measurement device. The optimization here concerns unknown states. |
| F. Albarelli, D. Branford and J. Rubio, [Quantum 10, 2192 (2026)](https://doi.org/10.22331/q-2026-08-13-2192), also [arXiv:2511.16645](https://arxiv.org/abs/2511.16645) | A Bayesian comparison involving a prior and a pretty good measurement. |
| S. Imai, J. Yang and L. Pezzè, [arXiv:2602.12097](https://arxiv.org/abs/2602.12097) | Hierarchy of saturation conditions for unitary encoding. |
| K. Yamagata and W. Ikeura, [arXiv:2611.19814, Section 7.5 and Table V](https://arxiv.org/pdf/2611.19814#page=26) | Certifies gaps above NH in two **eight**-parameter qutrit models. The quantity compared to NH is the optimal measurement cost. |
| K. Yamagata, [arXiv:2612.19789](https://arxiv.org/abs/2612.19789) | Gives a block metric framework and comparisons of bounds, including a three-parameter separation. No sharp four-parameter qutrit ratio was located. |
| L. Eriksson, [*Sharp Collective Enhancement, Universal Single-Copy Bounds, and Exact All-Regime Nagaoka-Hayashi Separation in Quantum Metrology*, AIRR v1, 17 December 2026](https://airr.science/papers/ARR-2026-6X01RG9HCM8SDAQN/versions/v1/) | The record labels this work unrefereed. I opened its PDF. The full orthonormal tomography case uses eight qutrit directions. On p. 4, Eqs. (8)–(9), the special model has $`2d_1d_2+d_2^2-1=7`$ directions for $`(d_1,d_2)=(1,2)`$. Theorem 4 on p. 5 concerns that family. The comparisons on p. 25 also involve the most-informative cost. |
| [Formal result record on orthonormal tomography](https://www.trureturing.org/research/das-et-al-2025-onb-tomography-holevo-ratio/) | The stated scope is all $d^2-1$ orthonormal directions. Even a proof for those directions leaves the extremum over four arbitrary qutrit tangents undetermined. |

The remaining citation titles concern accelerated detectors, a [quantum uncertainty review](https://arxiv.org/abs/2606.07747), [finite-copy gap persistence](https://arxiv.org/abs/2208.07386), interferometry, photonic sensing in biosystems, [Gaussian measurements](https://arxiv.org/abs/2610.02625), [Bayesian losses](https://arxiv.org/abs/2610.28070) and [gravitational redshift](https://arxiv.org/abs/2608.00550). None of the screened records identified a matching sharp upper and lower bound for the present supremum.

Representative additional search strings were

- `"four-parameter" qutrit "Holevo" Nagaoka-Hayashi ratio 2026 qutrit model Das bound`
- `"qutrits" "3.25" Nagaoka "Das" estimation qutrit quantum enhancement ratio four parameters`
- `"qutrit" "Nagaoka" "3.618" Holevo bound`
- `"Nagaoka-Hayashi" "collective enhancement" Das sharp qutrit "ratio" after:2026-01-01`
- `"10.22331/q-2025-09-30-1867" ratio "Nagaoka" 2026 quantum estimation collective maximum`
- `"2405.09622" "qutrit" multiparameter gap "Nagaoka" -site:alphaxiv.org -site:arxiv.org`

The separate `duplicate_check.md` records catalog and issue results. The general dimension conjecture and full tomography subcase were excluded as targets. The four-parameter question has its own explicit open statement in the published paper.

## Preparation record and benchmark provenance

This is a summary of the work on 28 December 2026. The [current issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) has the twelve fields requested in the brief. Its file name differs from the one given there. Publication and personal credit choices are left for the proposer.

1. Located the qutrit question in the journal PDF, checked the definition against its local version, then compared it with later results and the public catalogs. The restricted table and the discussion give different numerical benchmarks.
2. Developed a separate Gram matrix certificate for the draft. Three embedded Pauli estimators and one coherence between levels 1 and 3 give a real $Z$ at $\rho=\mathrm{diag}(t^2,t^2,1)/(1+2t^2)$. Defining the tangent matrices from the gradients of the squared Gram contraction makes the NH lower certificate valid against every locally unbiased estimator. This derivation and its limiting lower bound are part of this package, with no claim of publication, priority or independent peer review.
3. The draft gives the full proof. To check its last step, set $s^2=1-s$. The numerator and denominator after cancellation of $t^2/N$ become $15+5s+5(1-s)t^2$ and $5+3(1-s)t^2$. Their ratio tends to $3+s$. The limiting state is excluded. The finite states already imply the supremum lower bound.
4. Implemented the rational checker and tested two corruptions. The code realizes a complex number $a+ib$ as a real block with rows $(a,-b)$ and $(b,a)$. It checks the unnormalized matrix identities first, then the normalized local conditions. In the unnormalized identities the degrees are at most two in $s$ and five in $t$. For the pairing, $G$ has degree one in $t$, $F$ has degree at most two after the displayed multiplication, and $X_j$ has degree at most two. In $`\mathrm{Tr}(G^2 X_i X_j)`$ the only degree-two entries of $X_j$ occur at $(3,3)$, where $G^2$ has constant weight. Thus three distinct rational $s$ values and six distinct rational $t$ values suffice for the polynomial equalities by interpolation. Positivity of $c_i$ follows directly from the formulas in the draft. No finite grid establishes the global optimum.
5. The benchmark $s=3/5$, $t=1$ gives a certified lower bound of $13/4$ without assuming anything about which example produced Fig. 4. Taking $s=55/89$, $t=1/100$ gives $`1432865129/396039077>3.6179`$. No equality claim for either individual optimum is needed.

Run `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -I -B -S verify_proposal.py`. The saved standard output is in `verification_output.txt`.
