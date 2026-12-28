# [New problem] Can six measurement bases reveal every two-qubit marginal of three qubits?

### Field

Quantum tomography — the fewest measurement settings that determine all two-qubit reduced states.

### Statement

Three qubits are in an unknown state $\rho$, pure or mixed. A **setting** is an orthonormal basis of $\mathbb C^8$. Measuring $\rho$ in the basis $`\phi_1,\ldots,\phi_8`$ gives the probabilities $`\langle\phi_a|\rho|\phi_a\rangle`$. The basis vectors may be entangled across all three qubits. Each setting acts on one copy of $\rho$, and there are no extra qubits. The list of settings is chosen in advance. Assume the probabilities are known exactly.

A list of settings is **sufficient** if its probabilities fix the three two-qubit marginals $\rho_{12}$, $\rho_{13}$ and $\rho_{23}$ for every state $\rho$. It need not fix $\rho$ itself.

**Is there a sufficient list of six settings?**

There is an equivalent linear form. Let $\mathcal S$ be the real span of the 36 Pauli strings that act on one or two of the three qubits. Six orthonormal bases $`\lbrace\phi_{ia}\rbrace_{a=1}^{8}`$ are sufficient exactly when

```math
\mathcal S\subseteq\mathrm{span}_{\mathbb R}\lbrace |\phi_{ia}\rangle\langle\phi_{ia}| : i=1,\ldots,6,\ a=1,\ldots,8\rbrace .
```

A complete answer gives six such bases or proves that none exist. Let $M_{\min}$ be the smallest sufficient number. Five settings are too few and seven are enough (see below). The answer therefore fixes $M_{\min}$ as 6 or 7.

### Best known result

```math
6\le M_{\min}\le 7 .
```

**Published benchmark: nine.** Hansenne et al. [1] (2025) show that $3^k$ local settings determine all $k$-qubit marginals of any number of qubits. In their schemes each qubit has one fixed axis per setting. For pairs this gives nine settings, which is the minimum of that class. They do not consider bases outside that class.

**Seven settings are enough.** I found no published statement of this bound. It was derived for this proposal and checked in exact arithmetic. Six of the settings use feed-forward: one qubit is measured first, and its outcome selects the Pauli axes of the other two. Let $q=1,2,3$, with the qubit labels $q+1$ and $q+2$ taken cyclically.

| Settings | Measure qubit $q$ along | Outcome $+$: axes of $q+1$, $q+2$ | Outcome $-$: axes of $q+1$, $q+2$ |
| --- | --- | --- | --- |
| three, one per $q$ | $Z$ | $X$, $Z$ | $Y$, $Y$ |
| three, one per $q$ | $X$ | $Z$, $X$ | $Y$, $Y$ |
| one | all three qubits along $Y$ | | |

Each setting is an orthonormal basis of eight product vectors. The reason they suffice is a count.

- The traceless parts of the 56 projectors span 49 dimensions.
- Their three-body parts span $6\times2+1=13$ dimensions.
- So at least $49-13=36$ dimensions contain no three-body part. These lie in $\mathcal S$, which has dimension 36. Hence all of $\mathcal S$ is covered.

**Five settings are too few.** One basis supplies at most $8-1=7$ independent numbers beyond normalization, and $`5\times7=35<36`$.

**Known methods do not exclude six.** Huang, Yang and Zhou [2] (preprint, October 2026) study the same minimum for general sets of observables and arbitrary global bases. Their Theorem 1 sharpens the count. At six settings it requires $36\le35+\alpha$, where $\alpha\ge6$ is the largest number of independent commuting operators in $\mathcal S$. The condition holds, so six survives. They write that tighter bounds for general target spaces remain "an open question". Neither [1] nor [2] treats this three-qubit case.

**Numerical evidence only.** Searches over six arbitrary bases found no solution. The error can be made small, but only while the reconstruction coefficients grow without any sign of a limit. The same program finds seven-basis solutions with bounded coefficients.

### Why it matters

Two-body marginals fix the energy of every Hamiltonian with pair interactions, and changing the measurement setting can be costly in experiments [1]. For two qubits the minimum is known: five bases, reached by mutually unbiased bases [3]. Three qubits is the first case where the marginals are less than the full state. The answer would show whether entangled measurements can beat the seven feed-forward settings, or whether an obstruction exists beyond the known bounds.

### How an answer can be checked

**For six settings,** submit 48 vectors with entries in an explicit number field. A program checks that they form six orthonormal bases. It then checks that each of the 36 Pauli strings is a real combination of the 48 projectors. Both checks are exact linear algebra. A rigorous computer-assisted existence proof near a numerical solution is also acceptable.

A small floating-point error is not enough. The searches above reach small errors with very large coefficients, which may be only a limit that no actual six bases attain.

**For impossibility,** prove that no six orthonormal bases satisfy the inclusion. The proof must cover entangled bases. A proof for product bases, feed-forward schemes or stabilizer bases is a useful partial result.

The attached `verify_proposal.py` certifies the bracket $`6\le M_{\min}\le7`$, the nine-setting benchmark and the two-qubit case, with negative controls. It does not decide the question.

### Sources

1. K. Hansenne, R. Qu, L. T. Weinbrenner, C. de Gois, H. Wang, Y. Ming, Z. Yang, P. Horodecki, W. Gao and O. Gühne, [Optimal Overlapping Tomography](https://doi.org/10.1103/t6qb-kdcp), *Physical Review Letters* **135**, 060801 (2025). Author manuscript: [arXiv:2408.05730](https://arxiv.org/abs/2408.05730), section "Optimality beyond Pauli measurements" and Eq. (3).
2. Y. Huang, M. Yang and D. L. Zhou, [Minimal Projective Measurement Settings for Estimating Multiple Observables](https://arxiv.org/abs/2610.36525), preprint (27 October 2026), Eq. (5), Theorem 1 and Section III C. It states that tighter lower bounds for general target spaces are open.
3. S. Bandyopadhyay, P. O. Boykin, V. Roychowdhury and F. Vatan, [A New Proof for the Existence of Mutually Unbiased Bases](https://doi.org/10.1007/s00453-002-0980-7), *Algorithmica* **34**, 512–528 (2002). Author manuscript: [arXiv:quant-ph/0103162](https://arxiv.org/abs/quant-ph/0103162). It gives the $d+1$ count for full state determination and bases that reach it for $d=2^m$.

### Materials

Local draft with `sources.md`, `duplicate_check.md`, `verify_proposal.py` and `verification_output.txt`. No public upload.

### Tools used

Claude (Anthropic), web and arXiv searches, Crossref, GitHub search, Poppler, Python 3 standard library for the verifier, NumPy and SciPy for the exploratory search.

### AI trajectory

The preparation record in `sources.md` and the search log in `duplicate_check.md` summarize the AI-assisted work. No public trajectory is linked.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [x] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
