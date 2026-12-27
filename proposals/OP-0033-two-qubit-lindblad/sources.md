# OP-0033 · Sources and open-status review

Checked 28 December 2026 in Taipei (27 December UTC). The question concerns full coherent control of an open system with a fixed dissipator. No estimation task, unknown parameter or measurement model is involved.

## 1. Paper posing the conjecture

Emanuel Malvetti, “Provably Time-Optimal Cooling of Markovian Quantum Systems,” *2024 IEEE 63rd Conference on Decision and Control (CDC)*, Milan, Italy, 16–19 December 2024, pp. 761–768. [Published DOI 10.1109/CDC56724.2024.10885805](https://doi.org/10.1109/CDC56724.2024.10885805) · [IEEE document](https://ieeexplore.ieee.org/document/10885805/) · [Crossref record](https://api.crossref.org/works/10.1109/CDC56724.2024.10885805).

Crossref returned a proceedings article with publisher IEEE, the matching author, title, page range, event and IEEE resource number 10885805. Its DOI is indexed in lowercase. [OpenAlex W4407950090](https://api.openalex.org/works/https://doi.org/10.1109/CDC56724.2024.10885805) associates the published DOI with [arXiv:2403.05285v1](https://arxiv.org/abs/2403.05285v1). The [IEEE Control Systems Society Conference Editorial Board](https://ieeecss.org/committee/conference-editorial-board-ceb) describes the review of regular CDC papers. The [CDC 2024 call](https://cdc2024.ieeecss.org/about/call-for-papers/) also specifies individual review of invited papers.

### Text and numbering checked in the author PDF

The open [nine-page author manuscript](https://arxiv.org/pdf/2403.05285) is dated 8 March 2024. Page numbers below refer to that PDF. The proceedings span eight pages, so no identification of manuscript page numbers with IEEE pagination is assumed.

| PDF location | Evidence |
| --- | --- |
| [p. 2, §III, (R), Remark 3.1 and (C)](https://arxiv.org/pdf/2403.05285#page=2) | The reduced system uses diagonal populations, the squared moduli of conjugated jumps, and convexification of the velocities at a fixed spectrum. |
| [p. 6, §VI.A.2, Conjecture 6.3](https://arxiv.org/pdf/2403.05285#page=6) | The model has one jump $`\sigma_-\otimes I_2`$. The display asserts $`\mathrm{conv}(\mathrm{derv}(\lambda))=\mathrm{conv}(\{-L_P\lambda:P\in S_4\})`$ for the whole simplex. |
| [pp. 6–7, Lemma 6.4 and following paragraph](https://arxiv.org/pdf/2403.05285#page=6) | The permutation hull has the stated four hexagons and four triangles at positive, distinct populations. Regarding the triangular bounds for general controls, the author writes, “So far we only have numerical evidence for this claim.” |
| [p. 7, §VI.C, Lemma 6.6](https://arxiv.org/pdf/2403.05285#page=7) | The necessary bounds are $J_{ij}\ge0$, $(J+J^\top)\mathbf{1}=\mathbf{1}$ and $J_{ii}\le1/4$. They leave a gap, illustrated below. |
| [p. 8, §VIII.B](https://arxiv.org/pdf/2403.05285#page=8) and [p. 9, §IX](https://arxiv.org/pdf/2403.05285#page=9) | The cooling construction explicitly takes the equality as a hypothesis. The conclusion singles out “a conjecture on the spin-spin system.” |

## 2. Journal foundation for the model

Emanuel Malvetti, Frederik vom Ende, Gunther Dirr and Thomas Schulte-Herbrüggen, “Reachability, Coolability, and Stabilizability of Open Markovian Quantum Systems with Fast Unitary Control,” *SIAM Journal on Control and Optimization* **63**(1), S53–S81 (2025). [Published DOI 10.1137/23M1594467](https://doi.org/10.1137/23M1594467) · [SIAM](https://epubs.siam.org/doi/10.1137/23M1594467) · [Crossref record](https://api.crossref.org/works/10.1137/23M1594467).

Crossref confirms the publisher, title, authors, journal, volume, issue and pages. The online date is 5 December 2024 and the print date is 28 February 2025. Crossref reference key `ref42` identifies the CDC paper by title, preprint ID and published DOI. The deposited reference list postdates the [August 2023 manuscript](https://arxiv.org/abs/2308.00561v1).

* [Manuscript p. 5, Eqs. (2.2)–(2.3)](https://arxiv.org/pdf/2308.00561#page=5) gives the diagonal projection and $-L_U=J(U)-\mathrm{diag}(J(U)^\top\mathbf{1})$ with the all-ones vector made explicit. [Lemma B.2, p. 29](https://arxiv.org/pdf/2308.00561#page=29) identifies the row and column sums. The proposal writes the flux componentwise to avoid any ambiguity about normalization.
* [Manuscript p. 7, Theorem 2.4](https://arxiv.org/pdf/2308.00561#page=7), headed “Equivalence Theorem,” relates full trajectories to reduced spectra and provides approximate lifting. The relaxation discussion on that page explains approximation on compact time intervals. This theorem supplies the control interpretation. It does not settle which velocities permutations generate.

## 3. Restatement in the author’s dissertation

Emanuel Malvetti, *Reduced Control Systems & Quantum Control Theory*, Technische Universität München, TUM School of Natural Sciences, dissertation submitted 9 July and accepted 26 September 2024 ([title page](https://mediatum.ub.tum.de/doc/1748004/document.pdf#page=1)).

* [Printed pp. 164–165, §6.4](https://mediatum.ub.tum.de/doc/1748004/document.pdf#page=192) state the same equality as Conjecture 6.4.3 and the facet formula as Lemma 6.4.4.
* [Printed p. 168, §6.6](https://mediatum.ub.tum.de/doc/1748004/document.pdf#page=196) reads, “Assuming Conjecture 6.4.3 implies that the system is quasi-classical.” This is the author’s restatement. It postdates the preprint and predates the conference.

## 4. Follow-up search, 2024–2026

[OpenAlex direct citations](https://api.openalex.org/works?filter=cites:W4407950090) returned two records. One is the SIAM paper above. The other is E. Malvetti, [Optimal Control of a Markovian Qubit with Unitary Control](https://arxiv.org/pdf/2404.09279), 14 April 2024. Its bibliography on PDF p. 26 contains the CDC preprint under [Mal24]. Its optimization is for a single qubit. Neither source gives a proof or a violating two-qubit control. The CDC Crossref record reported one incoming reference. The indexes differ in coverage.

A [second search of papers citing either of these works](https://api.openalex.org/works?filter=cites:W4405082650%7CW4394867944,from_publication_date:2024-01-01&select=id,title,doi,ids,publication_date&per_page=100) returned 17 records including the CDC paper. I screened the titles and checked the scope of the following related records.

| Paper | Scope relative to the conjecture |
| --- | --- |
| A. Aroch, S. Kallush and R. Kosloff, [Optimal Control of thermally noisy quantum gates in a multilevel system](https://arxiv.org/abs/2512.00782) (2025) | Gate control under thermal noise. The objective differs from equality of spectral velocity sets. |
| Y. Wang and D. Thakkar, [The Geometry of Dissipative Complexity](https://arxiv.org/abs/2608.27330) (2026) | Decomposition of dynamical Lie wedges and dissipation strength. No determination of this permutation hull. |
| A. Fernández de Bobadilla, M. Hontarenko, G. Müller-Rigat and K. Życzkowski, [Reachable sets under Kolmogorov dynamics in the probability simplex](https://arxiv.org/abs/2609.38382) (2026) | Reachability with normalized classical generators. The proposed problem restricts rates to those from the unitary orbit of a fixed jump. |
| Y. Wang, [Lie-Wedge Stratification and Pure-State Stabilizability in Single-Channel Qubit Control](https://arxiv.org/abs/2610.00046) (2026) | Single-qubit stabilization. |
| A. Fernández de Bobadilla, [Time-optimal unital dynamics for a single qubit](https://arxiv.org/abs/2612.35614) (2026) | One qubit with unital dynamics. The proposed jump acts on four levels and is nonunital. |

Web and scholarly full-text searches also used `"Provably time-optimal cooling" Malvetti citation Lindblad 2026 site:arxiv.org -inurl:2403.05285`, `"Malvetti" "achievable derivatives" "spin-spin" solve conjecture two qubits after:2025-01-01` and `Lindblad fast unitary control reduced system achievable derivatives control eigenvalue cooling Malvetti two qubits permutation polytope 2025 2026`. No proof or counterexample to the specified equality surfaced. Indexing delays and unpublished results remain possible.

## 5. Model and verification notes

Changing the convention for $\sigma_-$ by exchanging the two first-qubit labels conjugates $V$ by a permutation. Both hulls are unchanged. A global phase of $U$ also cancels. The question concerns the velocities at each $\lambda$ separately. Requiring a decomposition of an entire generator with the same weights for every spectrum would be stronger.

The benchmark uses $\lambda=(4,3,2,1)/10$. For the normal $h=(4,1,0,0)$, the maximum score of a permutation is $9/10$. The deliberately relaxed matrix

```math
J_*=\frac14
\begin{pmatrix}
0&3&1&0\\
0&0&1&0\\
0&0&0&2\\
0&0&0&1
\end{pmatrix}
```

passes Lemma 6.6 and yields $`v_*=(11,-7,-2,-2)/40`$, so $`h\cdot v_*=37/40`$. Yet any $A$ with these entrywise squared moduli has $`(A^2)_{13}=A_{12}A_{23}\ne0`$ in one-based indexing. Every physical $A$ squares to zero. This negative control demonstrates why a solver must certify the unitary.

The checker reconstructs supporting planes from triples of distinct matching velocities after dropping the last coordinate, which is fixed by conservation. It also evaluates exact squared moduli for matrices with Gaussian integer entries divided by a common square root. It tests all descending spectra with entries in multiples of $1/12$ plus the benchmark. The tests give finite evidence only.

## Preparation record

Redacted AI work summary, 28 December 2026 (Taipei). I read the brief and live issue form, discarded a star-routing candidate already listed in Physics Commons, then located the published spin-pair conjecture. I cross-checked the DOI records, read the relevant manuscript and dissertation passages, screened citations and compared the statement against the live catalogs and GitHub issues. I derived the relaxed matrix above and checked its separating gap independently of the facet formula. The resulting draft and test log are local. No issue was posted.
