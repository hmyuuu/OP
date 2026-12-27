# Source and verification notes

Reviewed on 28 December 2026 in Taipei. The target is $H_4^g(3)$, the infimum of generalized compatibility visibility over **four arbitrary finite POVMs on one qutrit**. The question specializes the candidate in [1] to the first dimension proposed there. The formula in the issue combines that candidate with the fixed-family calculation below.

## 1. Published source of the open question

Sébastien Designolle, [Most incompatible measurements and sum-of-squares optimisation](https://doi.org/10.1088/1367-2630/ae72ba), *New Journal of Physics* **28** (6), 064509, published online 9 June 2026. DOI `10.1088/1367-2630/ae72ba`. [IOP PDF](https://iopscience.iop.org/article/10.1088/1367-2630/ae72ba/pdf) · [Crossref record](https://api.crossref.org/works/10.1088/1367-2630/ae72ba) · [Author version](https://arxiv.org/abs/2509.10381v4).

The Crossref record identifies an IOP journal article and matches the author, title, volume, article number and online date on the published PDF. The paper records receipt on 7 January, revision on 19 May and acceptance on 26 May 2026. The journal DOI also appears in the author record. These page numbers use the printed pages of the opened IOP PDF, which has one extra cover sheet.

- Page 2, Eqs. (2), (4) and (5), distinguishes the depolarizing model from generalized noise. Page 3, Eqs. (6)–(7), defines the infimum at fixed dimension separately from the one at fixed outcome count.
- Page 7, §5.2, Eq. (41), gives $(k+d-2+\sqrt{(k-1)(d-1)+1})/(kd)$ as a universal lower bound on $H_k^g(d)$. Substitution gives $(5+\sqrt7)/12$. Page 8, §5.3, Eq. (42), explains its steering application. Table 1(b) on that page reports **steering robustness**, so its entries cannot be read directly as visibilities.
- Page 10, §6.2, after Eq. (49), asks whether the hierarchy is tight and identifies as a potential consequence that complete bases are “among the most incompatible sets of d + 1 measurements in dimension d”. Page 11, §7, points to “complete sets of MUBs, starting in dimension d = 3”. These are candidate extremizers. The paper supplies neither a proof of this extremality nor the proposed equality as a numbered conjecture.

## 2. Published source of the benchmark

Sébastien Designolle, Paul Skrzypczyk, Florian Fröwis and Nicolas Brunner, [Quantifying Measurement Incompatibility of Mutually Unbiased Bases](https://doi.org/10.1103/PhysRevLett.122.050402), *Physical Review Letters* **122** (5), 050402, 6 February 2019. DOI `10.1103/PhysRevLett.122.050402`. [Crossref record](https://api.crossref.org/works/10.1103/PhysRevLett.122.050402) · [Opened author PDF, v3](https://arxiv.org/pdf/1805.09609v3) · [Version history and journal DOI](https://arxiv.org/abs/1805.09609).

Crossref identifies the APS journal article. Its lowercase DOI spelling resolves to the same identifier. The page numbers below refer to the author PDF, including its appendices.

- Page 2, Eqs. (4), (7) and (9), defines the noise threshold and relates the spectral bound to depolarization.
- Page 3, Table I, row $k=4$, column $d=3$, gives $v=(1+3\sqrt5)/16$. Near Eq. (11) the authors write “we prove this tightness analytically by providing an explicit parent POVM”. Page 9, Appendix D, Eq. (D2), gives the basis construction for odd prime powers.
- For this rank-one family, $vP+(1-v)I_3/3$ dominates $`[v+(1-v)/3]P`$. Hence $c=(1+2v)/3=(3+\sqrt5)/8$ is feasible under generalized noise. The matching upper bound follows from the independent trace argument in the draft. This conversion alone is only a one-sided implication for general families.

## 3. Subsequent numerical work

Sébastien Designolle and Máté Farkas, [$k$-fold unbiased measurements and maximal incompatibility](https://arxiv.org/abs/2609.20728v1), arXiv:2609.20728v1, 17 September 2026. [Opened PDF](https://arxiv.org/pdf/2609.20728v1).

Page 8, Table I, row $k=4$, column $n=3$, lists $0.64656$ through level four. Immediately after Conjecture 10, Eq. (24), the paper says “The values in Table I can also be transferred to the dimension-bounded problem”. See also p. 24, Table III, for the numerical qualification. The indices matter. The hierarchy supplies a lower estimate via a universal parent, and the conjecture concerns its limit. A conjectured limit of that construction does not determine the optimum over all qutrit parents. In particular, the estimate is below $c$ and gives no counterexample.

## 4. Nearby exact result

David Ganz, [Sharp universal incompatibility of three four-outcome quantum measurements](https://hexagonmath.org/2612.00398v1), Hexagon 2612.00398v1, 4 December 2026. [Opened PDF](https://hexagonmath.org/pdf/2612.00398v1).

Page 2, Theorem 1.2, begins “Every triple of four-outcome measurements on a finite-dimensional Hilbert space” and gives $\chi_3^g(4)=(1+\cos(\pi/9))/3$. Theorem 1.3 concerns the hierarchy for those parameters. Neither swapping the number of settings with the number of outcomes nor restricting the dimension converts that result to $H_4^g(3)$. Both [3] and [4] are treated as preprints.

## Citation and open-status review

[OpenAlex citations to the 2026 article](https://api.openalex.org/works?filter=cites:W4414596641&per_page=50&select=id,doi,title,publication_date) yielded five records. [3] is the direct follow-up. The four other records cover [conditional-gradient entanglement estimation](https://arxiv.org/abs/2612.22907), [four or six binary qubit measurements](https://arxiv.org/abs/2612.36545), [matrix-cube constants for binary tests](https://doi.org/10.5281/zenodo.25341391) and [two definitions of steering dimension](https://arxiv.org/abs/2612.35833). None claims the four-qutrit-POVM bound. The repository record is included only to document the citation screen.

[The 2024–2026 citation query for the 2019 paper](https://api.openalex.org/works?filter=cites:W2804077795,from_publication_date:2024-01-01,to_publication_date:2026-12-28&per_page=200&select=id,doi,title,publication_date) returned 47 records. Titles were screened and relevant scopes checked. In particular, [random measurements](https://arxiv.org/abs/2507.20600) concerns typical white-noise behavior. [Two-qutrit isotropic steering](https://doi.org/10.5281/zenodo.24978588) concerns the white-noise threshold of a fixed state. [State-restricted incompatibility](https://arxiv.org/abs/2612.34682) restricts the states available to detect incompatibility. A related [linear programming study](https://arxiv.org/pdf/2506.03045) reports depolarizing robustness in its qutrit example, §4.2, Table 4.

Direct searches supplemented citation indexing with `"qutrit" "most incompatible" four qutrit measurements MUB generalised robustness d=3 steering 2026 general noise k=4 0.6545`, `"four" "qutrit measurements" robustness 4 measurements incompatibility generalised MUB 2025 2026 quantum steering complete optimality Designolle results`, `"steering robustness" "qutrits" 4 MUBs 0.527864 maximum upper bounds 2026 "measurements" generalised` and `"Designolle" "universal" "hierarchy" incompatibility convergence Ganz value fixed outcomes December 2026 upper bound 3-UM`. This caught [4] outside the five indexed citations.

**Finding.** No proof or counterexample for this exact fixed-dimension, arbitrary-noise question was located in the checked literature or the issue records. Recent and unindexed results may be missing. The benchmark is settled, while the comparison with all POVMs is the proposed problem.

## Reproducing the verification

Run `python3 -I -B verify_proposal.py` with Python 3 and no third-party packages. All checks use exact arithmetic. The field has basis $1,\omega,\sqrt5,\omega\sqrt5$ with $\omega^2=-1-\omega$. Reality forces the two coefficients containing $\omega$ to vanish. Opposite signs in $a+b\sqrt5$ are handled by comparing $a^2$ and $5b^2$.

The enumerated matrices $S_j$ have trace 4 and squared trace moment $\mathrm{Tr}(S_j^2)=8$. Nine have determinant zero and characteristic polynomial $z(z-2)^2$. The other 72 have determinant one and characteristic polynomial $(z-1)(z-L)(z-M)$ with $L,M=(3\pm\sqrt5)/2$. On the latter strings the checker uses

```math
G_j=\frac{(S_j-I_3)(S_j-MI_3)}{24(L-1)(L-M)} .
```

It checks positivity by all seven principal minors, verifies normalization and all marginals, then checks the dual choice $X=P$, $Y=LI_3$. The three negative controls raise the asserted visibility by $1/1000$, lower $Y$ by $I_3/1000$, and submit the equality witness as a strict counterexample. Each must fail for its specified reason.

For proposed counterexamples run `python3 -I -B verify_proposal.py --witness < witness.json`. Supply an object with keys `E`, `X` and `Y`. The first two are lists of four outcome lists of matrices with matching sizes between 1 and 9. The third is a single matrix. Matrices are three rows of three entries, each an integer, a rational string, or four such coefficients in the field basis above. A successful exit requires the strict trace inequality and every dual matrix inequality. A rejection rules out only that certificate.

For fixed effects, the parent program is strictly feasible at small positive visibility using $`G_j=I_3/|J|`$. Semidefinite duality therefore gives a separating witness if its optimum is strictly below $c$. The nine-outcome reduction in the issue uses convexity at fixed visibility. Neither argument restricts a proof to projective measurements.

## Redacted work log

1. Read the brief, checked the repository form and screened the four excluded topics. Retrieved and searched both catalogs and the open and closed issue records.
2. Compared the printed definitions and bounds in [1] with the noise model in [2]. Checked subsequent work by parameters, identifying the distinction between three four-outcome measurements and four measurements on a qutrit.
3. Constructed the finite spectral parent and trace witness, implemented exact field arithmetic, and ran the positive and negative controls. Tested the JSON path separately with a boundary witness, a failed dual constraint, a non-Hermitian matrix and a normalization error.
4. Prepared the local draft and supporting records. No proposal, files or consent were submitted online.
