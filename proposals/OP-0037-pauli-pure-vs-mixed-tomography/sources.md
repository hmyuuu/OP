# Evidence for the Pauli tomography question

Checked 28 December 2026, Asia/Taipei (27 December UTC). The published anchor is [1]. The sharpest partial results located for the implication are in [3], a preprint. I found no proof or disproof for arbitrary Pauli subsets. Page numbers and quotations below refer to the indicated **author PDFs**, whose pagination can differ from the journal articles.

## 1. Published origin of the question

Chao Zhang, Xuanran Zhu and Bei Zeng, “Variational approach to unique determinedness in pure-state tomography,” *Physical Review A* **109**(2), 022425 (20 February 2024). [Published DOI 10.1103/PhysRevA.109.022425](https://doi.org/10.1103/PhysRevA.109.022425) · [APS](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.109.022425) · [Crossref metadata](https://api.crossref.org/works/10.1103/PhysRevA.109.022425) · [arXiv record](https://arxiv.org/abs/2305.10811).

The APS listing, Crossref journal-article record and arXiv journal reference agree. Crossref names the American Physical Society as publisher and points to the same APS DOI. The author manuscript has a leading “A” in its title.

* [PDF v2, pp. 2–3, §II, Definitions 1 and 2](https://arxiv.org/pdf/2305.10811v2#page=2) quantify over every pure target. Page 3 gives the rank and eigenvalue-count tests for every nonzero Hermitian kernel element.
* [PDF p. 5, §IV and Table I](https://arxiv.org/pdf/2305.10811v2#page=5) reports “all UDP schemes are also UDA” in the discussion of **algorithmic search results**. The four- and five-qubit rows report 106 and 393 observables for the smallest examples found, including the identity. No global minimum or exact higher-qubit classification follows from the searches.
* [PDF p. 8, §VI](https://arxiv.org/pdf/2305.10811v2#page=8) qualifies the observation explicitly. “However, the mathematical proof of this property needs to be further investigated.”

## 2. A related state-specific question

Jiahui Wu, Zheng An, Chao Zhang, Xuanran Zhu, Shilin Huang and Bei Zeng, “Investigating pure state uniqueness in tomography via optimization,” *Physical Review A* **112**(6), 062421 (9 December 2025). [Published DOI 10.1103/p7kb-k52j](https://doi.org/10.1103/p7kb-k52j) · [APS](https://journals.aps.org/pra/abstract/10.1103/p7kb-k52j) · [Crossref metadata](https://api.crossref.org/works/10.1103/p7kb-k52j) · [arXiv record](https://arxiv.org/abs/2501.00327).

The APS listing and Crossref journal-article metadata confirm the article number and DOI. The [PDF v1, p. 1, abstract](https://arxiv.org/pdf/2501.00327v1#page=1) asks when “a given pure state can be uniquely determined”. [Page 2, Definitions 2 and 3](https://arxiv.org/pdf/2501.00327v1#page=2) fixes that target. Showing that one target has no pure competitor and does have a mixed competitor leaves open whether other pure states collide with each other under the same scheme.

## 3. Explicit open statement and exact partial results

Hengjian Li, Baisong Sun and Bei Zeng, “Quartic Certificates for Pure-State Tomography with Pauli Measurements,” [arXiv:2610.12320v1](https://arxiv.org/abs/2610.12320v1), 8 October 2026. This is a preprint. References [24] and [25] on p. 12 identify the two journal articles above.

* [PDF pp. 2–4, Eqs. (6), (7) and (20)](https://arxiv.org/pdf/2610.12320v1#page=2) give the rank and inertia tests and identify the kernel as the real span of the omitted strings. On [p. 4, Eqs. (23)–(25)](https://arxiv.org/pdf/2610.12320v1#page=4), four distinct mutually commuting strings with product $\pm I$ support a witness of rank $2^{n-2}$.
* [Page 8, Theorems 1 and 2](https://arxiv.org/pdf/2610.12320v1#page=8) guarantee UDA if no such quartet is omitted for $n\ge3$. For three qubits Theorem 2 states that “universal UDP and universal UDA are equivalent.” [Page 9, Eq. (63)](https://arxiv.org/pdf/2610.12320v1#page=9) counts 945 minimal failing sets. Equations (66)–(69) contrast two four-qubit omissions that both contain a quartet.
* [Page 10, Theorem 3, Eq. (73)](https://arxiv.org/pdf/2610.12320v1#page=10) treats every pairwise commuting omitted support by reducing it to a diagonal problem. The commuting condition applies to the **omitted** observables.
* [Page 11, §VI, paragraph 2](https://arxiv.org/pdf/2610.12320v1#page=11) states “The central open question is whether UDP implies UDA for every Pauli measurement scheme.” The remaining supports contain a commuting quartet and at least one noncommuting pair.

## Follow-up search, 2024–2026

The [OpenAlex cited-by query for the 2024 paper](https://api.openalex.org/works?filter=cites:W4391971186&select=id,title,publication_date,doi&per_page=100) returned three records. Its arXiv version resolved to the same OpenAlex work. I examined all three.

| Record | Scope and disposition |
| --- | --- |
| T. Feng et al., [Two measurement bases are asymptotically informationally complete for any pure state tomography](https://arxiv.org/abs/2501.17061), 2025 | A construction for algebraic pure states and asymptotic approximation. It does not characterize every subset of Pauli observables. |
| M. Gil de Oliveira et al., [Informationally complete orbital-angular-momentum tomography with intensity measurements](https://doi.org/10.1103/48bj-bm8b), *Physical Review Applied* **24**, 024031 (2025) | Two spatial intensity measurements on fixed-order optical modes. |
| Wu et al. [2] | Tests uniqueness for a fixed state. The difference in quantifiers is decisive here. |

The [cited-by query for the October 2026 preprint](https://api.openalex.org/works?filter=cites:W7221157524&select=id,title,publication_date,doi&per_page=100) returned zero records. Coverage is incomplete. In particular, [3] cites [1] directly and did not appear in that first result list. An additional OpenAlex query for citations to [2] hit the shared quota. I searched by title, identifiers, author names and problem wording independently.

Selected web and literature queries included

* `"Pauli" "UDP" "UDA" tomography measurement schemes`
* `"Pauli" "unique determinedness" "tomography" UDP Pauli conjecture mixed states quantum 2026 2025 2024 counterexample solution`
* `"Investigating pure state uniqueness" "tomography" 2026 UDA qubits Wu Pauli after:2025-12-09 site:arxiv.org`
* `"Pauli" "UDP" "UDA" pure state tomography 2026 counterexample separation "Pauli measurement" uniqueness after:2026-10-08`
* `"Pauli" "universal UDA" rank-two kernel conjecture 2026 new proof after:2026-10-09`
* `"2610.12320" arxiv counterexample new result Pauli conjecture 2026 tomography solution after:2026-10-11`
* `"Quartic Certificates for Pure-State Tomography" proof separation conjecture 2026 counterexample -site:arxiv.org -site:emergentmind.com`

Two further checks were [Grewal et al., arXiv:2601.04444v2](https://arxiv.org/abs/2601.04444v2), on approximate pure-state estimation with near-optimal resources, and [Kajisa, arXiv:2610.34696](https://arxiv.org/abs/2610.34696), on a factorized optimization problem with generic pure-state injectivity. Neither supplies the universal implication or a separating Pauli support. The open-status finding is limited to the public records available at the search date.

## What the checker independently verifies

Use `python3 verify_proposal.py` for the regression suite. The separate command `python3 verify_proposal.py --negative-control` deliberately exits 1. All arithmetic uses integers.

1. For two qubits a commuting pair $P,Q$ has four joint spectral projectors $(I\pm P)(I\pm Q)/4$, each of trace one by Pauli orthogonality. Hence $P+Q$ hides a pure pair. Without such a pair the square of a kernel element is the sum of the squared coefficients times $I$. Enumerating all $2^{15}$ masks gives $1,15,60,80,30,6$ successful omissions of sizes zero through five, respectively.
2. For three qubits the checker enumerates commuting triples, completes each by the unsigned label of $PQR$ and keeps the lexicographically last completion to avoid duplicates. For $W=P+Q+R+PQR$ it retains the product sign and verifies $W^3=16W$, $\mathrm{Tr}(W)=0$, $\mathrm{Tr}(W^2)=32$. These force one eigenvalue of each sign and six zeros. The program verifies the 945 witnesses. Sufficiency when none occurs comes from [3].
3. For four qubits set $`F=\{IIZ,IZI,ZII,ZZZ\}`$, $T_4=F\otimes I$ and $`T_8=F\otimes\{I,Z\}`$, with juxtaposition denoting concatenation. The code reproduces [3, Eqs. (66)–(69)]. It also adjoins $XXXX$ to each support as an independent noncommuting test. For $D$ in the span of $T_4$, $D+tXXXX$ squares to $D^2+t^2I$ and anticommutes with $YXXX$, hence has inertia $(8,8)$ for $t\ne0$. For $t=0$ every nonzero $D$ has both signs repeated at least twice because of the identity factor. The larger support still hides the two basis states $|0000\rangle,|1110\rangle$. This collision is the failing negative control.
4. A separate two-qubit example checks the quantifiers. Keep the identity and all strings containing $X$ or $Y$. They determine every off-diagonal entry. For $v=(4,1,1,1)^{\mathsf T}$, the pure state $vv^{\mathsf T}/19$ has no pure competitor since three nonzero off-diagonal entries recover each diagonal via $`\rho_{ij}\rho_{ki}/\rho_{kj}=\rho_{ii}`$ for distinct indices. Adding $\mathrm{diag}(-3,1,1,1)/19$ preserves the data and trace and gives a positive definite matrix by its leading minors. Yet $|00\rangle$ and $|11\rangle$ also collide. This example separates the two notions for one target while failing the hypothesis of the proposed problem.

## Redacted activity log

On 28 December 2026 (Taipei), Codex read the brief and public issue form, screened alternative subjects for existing entries, checked APS and Crossref metadata, inspected the author PDFs and follow-ups, and searched the live catalogs and GitHub issues. It drafted the question and wrote a standard-library checker. A separate subset enumeration corrected an initial two-qubit count before the final runs. The recorded tests include an intentional failure. No proposal or files were posted online.
