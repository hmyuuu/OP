# Source and open-status record

Checked on 28 December 2026 in Taipei (27 December UTC). The target is the two-qutrit case of the equal-distance optimization, with both sets of marginals constrained. The literature search found an attaining basis and no proof of global optimality or larger feasible value.

## Published source

Jakub Czartowski and Karol Życzkowski, [Bipartite quantum measurements with optimal single-sided distinguishability](https://quantum-journal.org/papers/q-2021-04-26-442/), *Quantum* **5**, 442 (26 April 2021). Canonical DOI [10.22331/q-2021-04-26-442](https://doi.org/10.22331/q-2021-04-26-442).

- The publisher's record and [Crossref registration](https://api.crossref.org/works/10.22331/q-2021-04-26-442) agree on title, DOI, date, volume and article number. Crossref identifies a journal article. [Quantum's editorial description](https://quantum-journal.org/about/) confirms peer review.
- The [publisher's full text](https://quantum-journal.org/papers/q-2021-04-26-442/pdf/) and [arXiv record](https://arxiv.org/abs/2010.14868) identify arXiv:2010.14868v3. I checked the text and printed page numbers in the [25-page PDF](https://arxiv.org/pdf/2010.14868v3). Two preliminary pages precede printed p. 1.

### Evidence in the PDF

| Printed page | Locator | Evidence and scope |
| --- | --- | --- |
| [3](https://arxiv.org/pdf/2010.14868v3#page=5) | Eq. (4) and preceding definition | The distance includes the factor $1/2$. The equal-prior binary Helstrom success probability is $(1+D)/2$. |
| [4](https://arxiv.org/pdf/2010.14868v3#page=6) | Sec. 3.1, Eq. (6) | The authors require one constant across all distinct pairs, “the same for both subsystems”. The equation uses general $N$ before specializing to qubits. |
| [7–8](https://arxiv.org/pdf/2010.14868v3#page=9) | Sec. 3.2, Theorem 2, Eqs. (17)–(19) | A symmetric informationally complete (SIC) set generates an orthonormal basis. The qualifier “Within this family” precedes the optimization of the leading Schmidt weight. |
| [8](https://arxiv.org/pdf/2010.14868v3#page=10) | Eq. (20), immediately before Conjecture 3 | The authors write “we may conjecture that this value is the optimal among all bases.” The candidate for distinct labels is $((N-2)\sqrt{N+1}+2)/N^{3/2}$. |
| [9](https://arxiv.org/pdf/2010.14868v3#page=11) | Sec. 4, Proposition 7, Eq. (24) | An explicit two-qutrit basis realizes this value. The proposition displays a matrix. Its use of the word “optimal” does not supply the unrestricted upper bound. |
| [10](https://arxiv.org/pdf/2010.14868v3#page=12) | Sec. 5.1, Eqs. (25)–(26) | The local effects are the reduced states divided by $N$. The authors give a linear reconstruction rule. |
| [14–16](https://arxiv.org/pdf/2010.14868v3#page=16) | Appendix A, Eqs. (34)–(42) | The ansatz treats the directions orthogonal to the SIC ray equally. Maximizing the leading weight under this assumption leaves other Schmidt forms untested. |
| [17–18](https://arxiv.org/pdf/2010.14868v3#page=19) | Appendix C, Eqs. (47)–(50) | The symmetric qutrit example yields the checker's cyclic triples, up to order and the ket/bra convention. |

Conjecture 3 uses a shorthand with a single marginal symbol. The draft fixes the two-sided optimization explicitly defined by Eq. (6). It makes no claim about optimizations that constrain just one side. Conjectures 5 and 6 concern existence and the connection to SICs across dimensions. The proposed problem only asks for an upper bound at $N=3$, where the requisite SIC is explicit.

### Exact reduction and independent checks

Substituting $N=3$ in Eq. (18) gives $\lambda_{\max}=25/27$. Equation (17) therefore has amplitude $5/\sqrt{27}$ along the SIC ray and $-1/\sqrt{27}$ along each complementary direction in the conjugate Schmidt basis. Vectorizing $`(6P_i-I_3)/\sqrt{27}`$ gives exactly these amplitudes. Squaring the matrix gives $`(24P_i+I_3)/27`$ and the other marginal is its transpose. Thus every difference has spectrum $`\{0,\pm4/(3\sqrt3)\}`$ on each side.

The weaker strict upper bound in the draft is an elementary comparison derived here. For $`R_i=\rho_i^A`$, completeness gives $`\sum_i R_i=3I_3`$ and

```math
\sum_{i<j}\mathrm{Tr}(R_iR_j)=\frac{27-\sum_i\mathrm{Tr}(R_i^2)}{2}\ge9.
```

On dividing by 36, some overlap is at least $1/4$. For pure projectors $P,Q$, diagonalizing their difference on the two-dimensional span gives $D(P,Q)^2=1-\mathrm{Tr}(PQ)$. Joint convexity of the squared norm, with independent pure decompositions of $R,S$, gives $D(R,S)^2\le1-\mathrm{Tr}(RS)$. At $L=\sqrt3/2$ every overlap must equal $1/4$ and all reductions must be pure. This contradicts orthogonality of the nine product vectors as explained in the draft. The unresolved interval for an improvement is $`16/27<L^2<3/4`$.

For the checker, a traceless Hermitian three-by-three matrix $H$ has its positive eigenvalue sum equal to the magnitude of its negative eigenvalue sum. At least one of these sums has at most one nonzero term. Hence $`\|H\|_1/2=\|H\|_\infty`$. Choose the sign of $H$ to make the determinant nonnegative. Its largest absolute eigenvalue is the largest nonnegative root of

```math
x^3-Ax-B=0,\qquad A=\mathrm{Tr}(H^2)/2,\qquad B=|\det H|.
```

Unless $H=0$ this polynomial has one positive root. Two such cubics either coincide, have no common positive root, or admit a single rational candidate obtained by subtraction for rational $A,B$. The program tests the candidate exactly. It compares the root to $\sqrt y$ by checking the sign of $\sqrt y(y-A)-B$ before squaring any nonnegative quantities. The test with two unequal spectra at distance $4/5$ checks that full-rank differences are allowed. That test uses a single pair of states, so it gives no basis counterexample.

## Citation and follow-up review, 2024–2026

I screened the 13 entries in the [journal's cited-by list](https://quantum-journal.org/papers/q-2021-04-26-442/) and the 14 records returned by [Semantic Scholar's DOI citation lookup](https://api.semanticscholar.org/graph/v1/paper/DOI:10.22331/q-2021-04-26-442/citations?fields=title,year,externalIds&limit=500). These lists overlap. The publisher dates its citation feeds to 26–27 November 2026. The following were the closest matches by system, criterion or construction.

1. Flavio Del Santo, Jakub Czartowski, Karol Życzkowski and Nicolas Gisin, [Iso-entangled bases and joint measurements](https://doi.org/10.1103/PhysRevResearch.6.023085), *Physical Review Research* **6**, 023085 (23 April 2024), [arXiv:2307.06998](https://arxiv.org/abs/2307.06998). The classification applies to iso-entangled two-qubit bases.
2. Jef Pauwels, Cyril Branciard, Alejandro Pozas-Kerstjens and Nicolas Gisin, [Symmetric localizable multipartite quantum measurements from Pauli orbits](https://doi.org/10.1103/ltz4-vx18), *Physical Review A* **113**, 052432 (14 May 2026), [arXiv:2509.01851](https://arxiv.org/abs/2509.01851), first posted 2 September 2025. [Sec. VI, pp. 8–9, Eqs. (37)–(38) and (49)](https://arxiv.org/pdf/2509.01851v2#page=8) describes the earlier construction in terms of maximal distinguishability and cites [1] of the draft as its Ref. 17. The section derives a group representation and recovers the qutrit example. It supplies no inequality for all complex orthonormal bases. The distinction matters because the introductory description of the objective can read like an optimality claim.
3. Jef Pauwels and Nicolas Gisin, [Multiqubit Elegant Joint Measurement](https://doi.org/10.1103/hm9n-mkb3), *Physical Review Letters* **136**, 190201 (14 May 2026), [arXiv:2509.01852](https://arxiv.org/abs/2509.01852), first posted 2 September 2025. Their [Tunable Families of Multiqubit Elegant Joint Measurements](https://arxiv.org/abs/2607.16020) (v2, 3 November 2026) also concerns single-qubit marginal geometry.
4. Elna Svegborn, Jef Pauwels, Nicolas Gisin and Alejandro Pozas-Kerstjens, [Uncountably many inequivalent maximally entangled measurements for two qutrits](https://arxiv.org/abs/2607.16396) (preprint, 17 July 2026). [Page 1](https://arxiv.org/pdf/2607.16396#page=1) explicitly links their SIC construction to the source as Ref. 12. All basis states are maximally entangled, so all marginals equal $I_3/3$ and $L=0$.
5. Related 2026 studies address [localization under entanglement restrictions](https://arxiv.org/abs/2601.02660) and [two-qubit joint measurements](https://arxiv.org/abs/2602.04173). Neither of these results determines the two-qutrit optimum in Eq. (6).

Additional web and full-text literature searches included these queries.

- `"single-sided distinguishability" "conjecture" Czartowski thesis optimal generalized quantum measurements qutrit optimality single-sided open`
- `"qutrit" "elegant joint measurement" generalization "qutrits" 2026 symmetries after:2024-01-01`
- `"single-sided distinguishability" equidistant local states measurements two qutrits trace distance Czartowski EJM maximal Schmidt SIC`
- `Elegant joint measurements dimension three local distinguishability SIC qutrits extremal tetrahedral equivalent marginal bases`

**Assessment.** The published conjecture is the explicit open-status source. The later papers provide context and checks for superseding results. No resolution surfaced in the public sources searched. Citation lists and search indexes can omit recent work.

## Preparation record

1. Read the supplied brief and checked the current [issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml). Its filename is `submit-problem.yml`. The draft preserves the twelve requested headings. Licensing and personal credit choices remain for the proposer.
2. Screened alternative measurement questions, then selected the published two-qutrit optimization. Matched the DOI to the publisher and Crossref and checked the PDF against the mathematical statement.
3. Reviewed the citing literature and screened the two public catalogs and both GitHub issue states. Search terms, counts and neighboring problems are recorded in `duplicate_check.md`.
4. Reconstructed the basis from the SIC rays. Ran `python3 verify_proposal.py` with one thread, compared the output with an optimized Python run and tested the optional JSON input on valid and malformed examples. The saved transcript covers the default run.
5. Prepared this local draft package. No issue, attachment or other material was posted.
