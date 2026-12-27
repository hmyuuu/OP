# Source record for the PPT phase-estimation problem

Checked 28 December 2026, Asia/Taipei. The question is the fixed-generator inequality in Conjecture 1 of [1]. The first construction already attains the proposed value for every ancilla dimension. No proof of the universal ceiling or strict counterexample surfaced in the searches below.

## Primary source and published DOI

**[1]** Károly F. Pál, Géza Tóth, Erika Bene and Tamás Vértesi, [Bound entangled singlet-like states for quantum metrology](https://doi.org/10.1103/PhysRevResearch.3.023101), *Physical Review Research* **3**, 023101 (2021). Published 10 May 2021, corrected 8 June 2021. The [APS article record](https://journals.aps.org/prresearch/abstract/10.1103/PhysRevResearch.3.023101), [Crossref journal metadata](https://api.crossref.org/works/10.1103/PhysRevResearch.3.023101), [author-hosted published PDF](https://www.gtoth.eu/Publications/PRR21.pdf) and [arXiv:2002.12409v4](https://arxiv.org/abs/2002.12409v4) agree on the journal identifier **10.1103/PhysRevResearch.3.023101**. The APS correction concerns a name in Ref. 8. The PDF records acceptance on 29 March 2021.

| Location in the opened APS PDF | Evidence used |
| --- | --- |
| [023101-1](https://www.gtoth.eu/Publications/PRR21.pdf#page=1), Eq. (1), Observation 1, Eqs. (2)–(3) | Ordered-pair QFI convention, achieved value $16\sqrt d/(1+\sqrt d)$ and generator $`Z_A+Z_B`$ with identities on the two ancillas. The partition is $AA':BB'$. |
| [023101-2](https://www.gtoth.eu/Publications/PRR21.pdf#page=2), Conjecture 1 | The assertion ends with “the quantum Fisher information given in Eq. (2) is maximal.” The quantifier covers bipartite PPT states at local size $2d$ for Eq. (3). |
| [023101-4](https://www.gtoth.eu/Publications/PRR21.pdf#page=4), Eqs. (17), (19)–(20), (23)–(26) | The variance ceiling, separable maximum 8 and first-family density matrix. The distinct optimization over Hamiltonians in Eq. (22) is outside this question. |
| [023101-5](https://www.gtoth.eu/Publications/PRR21.pdf#page=5), Eqs. (27)–(35), (37)–(40) | A flat unitary exists at every $d$ via the Fourier matrix. Nonzero eigenvalues are $p/d^2$ and $(1-p)/d$ with multiplicities $d^2$ and $d$. The state is invariant under transposing $BB'$. Each populated $v_{ij}$ couples only to its unpopulated partner, with matrix element 2. |
| [023101-6](https://www.gtoth.eu/Publications/PRR21.pdf#page=6), Eqs. (41)–(43) | The correction to four times the second moment vanishes for this construction. This is a property of its support. |
| [023101-10](https://www.gtoth.eu/Publications/PRR21.pdf#page=10), Sec. VII B | The authors conclude “we conjecture that these states are optimal for metrology among PPT states.” Their evidence includes numerical optimization and two distinct families with the same performance. |

Both quotations above come from [1]. The strict exclusion of $16$ for any finite PPT probe in the draft is an elementary consequence of support and positivity, included as a check. It is weaker than Conjecture 1.

## Earlier benchmark and recent checks

**[2]** Géza Tóth and Tamás Vértesi, [Quantum States with a Positive Partial Transpose are Useful for Metrology](https://doi.org/10.1103/PhysRevLett.120.020506), *Physical Review Letters* **120**, 020506 (12 January 2018). [PDF, p. 020506-2, Eq. (4)](https://www.gtoth.eu/Publications/PRL18_pptmetro.pdf#page=2) has equal multiplicities of the two signs in even local dimensions. Its dimension variable denotes the full local size, here $2d$. [Table II, p. 020506-3](https://www.gtoth.eu/Publications/PRL18_pptmetro.pdf#page=3) describes probes “found numerically in two-qudit systems”. The checker compares the five even-size entries with the analytic value by rational rounding intervals.

**[3]** Árpád Lukács, Róbert Trényi, Tamás Vértesi and Géza Tóth, [Iterative optimization in quantum metrology and entanglement theory using semidefinite programming](https://doi.org/10.1088/2058-9565/ae24a6), *Quantum Science and Technology* **11**, 015042 (20 January 2026). The [IOP publication](https://iopscience.iop.org/article/10.1088/2058-9565/ae24a6) and [Crossref](https://api.crossref.org/works/10.1088/2058-9565/ae24a6) give 2026, while the arXiv journal-reference field says 2025. The [v5 PDF, p. 17, Appendix D, following Eq. (D41)](https://arxiv.org/pdf/2206.02820v5#page=17) calls the agreement “a strong indication that the method found the global maximum”. Appendix E, Eqs. (E1)–(E2), fixes the probe and relaxes the Hamiltonian constraints. Its upper bound cannot certify a maximum over all PPT probes for the prescribed generator.

**[4]** Beatrix C. Hiesmayr, Christopher Popp and Tobias C. Sutter, [Bipartite bound entanglement](https://doi.org/10.1142/S0219749925300037), *International Journal of Quantum Information* **23** (05), 2530003 (14 July 2025). The [author PDF, Sec. 5.5, pp. 38–39](https://arxiv.org/pdf/2406.13491#page=38) calls the probes “maximally useful” in connection with Eq. (86), $`F_Q\le4\mathrm{Var}_\rho(H)`$. Its right side depends on the state. An equal incoherent mixture of $00$ and $11$ with fixed ancillas is separable and has $4\mathrm{Var}(H)=16$ and zero QFI. Saturating the variance bound for selected states therefore leaves the comparison over the PPT set open.

### Other follow-ups screened

- Róbert Trényi, Árpád Lukács, Paweł Horodecki, Ryszard Horodecki, Tamás Vértesi and Géza Tóth, [Activation of metrologically useful genuine multipartite entanglement](https://doi.org/10.1088/1367-2630/ad1e93), *New Journal of Physics* **26**, 023034 (2024). [PDF p. 30, Supplement, Eqs. (S34)–(S35)](https://arxiv.org/pdf/2203.05538v5#page=30) discusses a support condition for variance saturation and multicopy generators. The fixed-size PPT inequality is absent.
- The [2025 Krylov shadow tomography paper](https://doi.org/10.1103/PhysRevLett.134.110802) and [2026 experiment](https://doi.org/10.1126/sciadv.aef4342) estimate the QFI of supplied probes. [Hamiltonian control in a many-body model](https://doi.org/10.3390/metrology6010017) optimizes controlled dynamics. None of these objectives supplies the required PPT ceiling.
- Yunkai Wang, Peixue Wu, Graeme Smith and Sisi Zhou, [Private Correlations Certify Sensing Capability](https://arxiv.org/abs/2608.10377) (2026 preprint). [Appendix A.3, pp. 9–10](https://arxiv.org/pdf/2608.10377#page=9) discusses [1] explicitly. Their results give lower bounds on locally accessible sensing with channel assistance. The proposed problem permits joint readout.
- Haobo Ma and Wenlin Zhang, [2026 record on the second family](https://api.datacite.org/dois/10.5281/zenodo.23970199). The DataCite abstract concerns existence in all dimensions after Eq. (69) of [1], Sec. V. It reports the same $B_d$ and describes properties of that family. This deposit is a related claim checked for overlap only. The proposal rests on the published Conjecture 1 and the first family of [1].

### Search coverage and limitations

The [OpenAlex citing-works response](https://api.openalex.org/works?filter=cites:W3098282216&per_page=100&select=id,doi,title,publication_year) returned 27 records, 21 dated 2024–2026. The [work record](https://api.openalex.org/works/https://doi.org/10.1103/PhysRevResearch.3.023101) displayed a count of 29. I cross-checked the retrieved titles against the [Semantic Scholar DOI graph](https://api.semanticscholar.org/graph/v1/paper/DOI:10.1103/PhysRevResearch.3.023101?fields=title,citations.title,citations.year,citations.externalIds) (22 entries) and [OpenCitations](https://api.opencitations.net/index/v2/citations/doi:10.1103/PhysRevResearch.3.023101) (21 links). These sets overlap and preprints can carry earlier dates. An additional broad OpenAlex search was rate-limited. The search relied on the successful citing-work requests, paper texts and independent web searches.

Queries included `"global optimality among PPT states" optimal bound arxiv 2026`, `"PPT singlets" 2026 "quantum Fisher" optimal solved proof bound`, `"10.1103/PhysRevResearch.3.023101" "conjecture" metrology 2026 upper bounds conjecture proof arxiv` and `"PPT" "metrological gain" 2026 PPT singlets optimization Fisher information upper bound theorem metrology after:2025-01-01`. The result is a dated literature assessment. Indexing gaps and unindexed work remain possible.

## Checker derivation

In [1], Eq. (25), take $`U_{ij}=(-1)^{\mathrm{popcount}(i\,\&\,j)}/\sqrt d`$ for powers of two. The script scales $`\rho_*`$ by $2d\sqrt d(1+\sqrt d)$ to obtain $`R=C+X+\sqrt d\,P`$. Here $C$ contains the entire $00,11$ sector, $P$ projects onto the $01ii,10ii$ coordinates, and $X$ holds their off-diagonal signs. All three arrays are integer matrices.

The checker verifies real symmetry, $C^2=2C$, $P^2=P$, $PX=X$, $CP=0$, $X^2=dP$ and $`\mathrm{Tr}\,X=0`$. Hence $C$ and $`X+\sqrt d\,P`$ are positive with orthogonal supports. It checks invariance of $C+X$ and $P$ under the full partial transpose separately. It verifies the symmetric logarithmic derivative equation for $L=-iK$ by testing $RK+KR=2[H,R]$, then checks $-\mathrm{Tr}(RK^2)/\mathrm{Tr}(R)=B_d$ by cross multiplication. Coefficient checks are sufficient even for square $d$.

For the more general violation test in `proposal.md`, take $`L_{rs}=2\dot\rho_{rs}/(\lambda_r+\lambda_s)`$ on positive denominators and zero otherwise. The derivative vanishes within the kernel. Expanding $\mathrm{Tr}(\rho(X-L)^2)$ yields the witness inequality, including for singular probes.

Run `python3 verify_proposal.py` to reproduce `verification_output.txt`. The boundary $d=1$ lies outside the proposed range. The independent command `python3 verify_proposal.py --negative-control` exits 1 because the Bell probe has a partial-transpose principal minor of $-1/4$. The default run requires that rejection. Neither run optimizes over arbitrary states.

## Preparation record

Codex read the brief and the [live problem submission template](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml), located the explicit conjecture in the published paper, checked its normalization and bibliographic metadata, screened follow-ups and searched both catalogs and all issue states. It then restated the question, implemented the exact benchmarks and tested the rejection path. The search queries and near matches are recorded in `duplicate_check.md`. This is a local draft. No public materials were uploaded or issue filed.
