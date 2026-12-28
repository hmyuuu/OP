# [New problem] Can 26 rank-one outcomes identify every pure state of three qubits?

### Field

Quantum tomography — minimal measurements that identify an unknown pure state.

### Statement

A rank-one measurement on three qubits is a list of nonzero vectors $`\phi_1,\ldots,\phi_n\in\mathbb C^8`$ with

```math
\sum_{j=1}^{n}|\phi_j\rangle\langle\phi_j|=I .
```

On a pure state $\psi$, outcome $j$ has probability $`p_j(\psi)=|\langle\phi_j|\psi\rangle|^2`$. The measurement **identifies every pure state** if equal probabilities for all $j$ force two unit vectors to be equal up to a global phase. The probabilities are known exactly. No pure state may be excluded, not even a set of measure zero. The vectors need not be product vectors.

**Is there a rank-one measurement with $n=26$ outcomes that identifies every pure state in $\mathbb C^8$?**

A complete answer either gives such a measurement or proves that none exists. If none exists, the minimum number is 27.

The normalization is not a real restriction. Let $`a_1,\ldots,a_n`$ be any vectors whose intensities $`|\langle a_j|x\rangle|^2`$ determine every $x\in\mathbb C^8$ up to a global phase. Then $`S=\sum_j|a_j\rangle\langle a_j|`$ is invertible and $`\phi_j=S^{-1/2}a_j`$ is a valid measurement. The question is therefore the 26-vector phase retrieval problem in dimension eight.

### Best known result

Let $n_1(d)$ be the minimum number of rank-one outcomes in dimension $d$. For three qubits the known range is

```math
24\le n_1(8)\le 27 .
```

- **Lower bound.** Heinosaari, Mazzarella and Wolf [1] show that at least 23 independent observables are needed. This means at least 24 outcomes. Theorem 5.2 of Wang and Xu [2] also gives 24.
- **Published upper bound.** Any generic choice of $4d-4=28$ vectors works [3].
- **Best upper bound.** Kim [4] gives 27 explicit vectors. This 2026 manuscript is not peer reviewed. The verifier supplied here certifies the 27 vectors independently, in exact arithmetic.
- **Without the rank-one condition, 26 outcomes suffice.** Theorem 3 of [1] gives 25 observables for $d=8$. Its Proposition 3 converts them into a measurement with 26 outcomes, whose elements may have higher rank.

Kim [4, Section 10] names $d=8$ as the first dimension where the minimum is open, and names 26 as the first question. Huang and Kim [5] proved $n_1(4)=11$ in 2026. They state that the exact minimum remains open in general for $d\ge6$, apart from $d=2^k+1$. I found no later result for $d=8$.

### Why it matters

The count tells how few detector outcomes can identify an arbitrary pure state. Rank-one outcomes are the finest ones, since no further refinement is possible. A negative answer would show that this fineness costs at least one extra outcome for three qubits. A positive answer would improve the best known measurement. Existing obstructions do not decide the case: the topological bounds in [1,2] stop at 24, and the argument in [4] that excludes $4d-6$ outcomes when $d-2$ is a power of two gives no contradiction at $d=8$.

### How an answer can be checked

Two distinct states have equal probabilities exactly when there is a nonzero Hermitian matrix $Q$ of rank at most two with

```math
\langle\phi_j|Q|\phi_j\rangle=0\qquad(j=1,\ldots,n).
```

**For a positive answer,** submit 26 vectors with rational or algebraic entries. Also submit an exact certificate that no such $Q$ exists. It can be a real-root count for a polynomial system or a sum-of-squares identity. A program can check it. A failed numerical search for $Q$ is not a proof.

**For a negative answer,** prove that every list of 26 vectors in $\mathbb C^8$ admits such a $Q$. The proof must use the rank-one condition, because 26 outcomes of higher rank suffice. Excluding a special family, such as product vectors or vectors on one curve, is only a partial result.

Raising the lower bound to 25 or 26 is a useful partial result. So is a certified 26-outcome measurement, even if smaller numbers stay open.

The verifier certifies the known constructions with 11, 19 and 27 vectors in dimensions 4, 6 and 8. It also shows that removing any one of the 12 non-real sample points from the 27 vectors destroys the property. It does not decide the question.

### Sources

1. T. Heinosaari, L. Mazzarella and M. M. Wolf, [Quantum tomography under prior information](https://doi.org/10.1007/s00220-013-1671-8), *Communications in Mathematical Physics* **318**, 355–374 (2013). Author manuscript: [arXiv:1109.5478](https://arxiv.org/abs/1109.5478), Proposition 3, Theorems 3 and 6, Figure 3.
2. Y. Wang and Z. Xu, [Generalized phase retrieval: measurement number, matrix recovery and beyond](https://doi.org/10.1016/j.acha.2017.09.003), *Applied and Computational Harmonic Analysis* **47**, 423–446 (2019). Author manuscript: [arXiv:1605.08034](https://arxiv.org/abs/1605.08034). The introduction says the minimum for complex vectors remains open. Theorem 5.2 gives the lower bound.
3. A. Conca, D. Edidin, M. Hering and C. Vinzant, [An algebraic characterization of injectivity in phase retrieval](https://doi.org/10.1016/j.acha.2014.06.005), *Applied and Computational Harmonic Analysis* **38**, 346–356 (2015). Author manuscript: [arXiv:1312.0158](https://arxiv.org/abs/1312.0158).
4. M. Kim, [Complex phase retrieval with 4d−5 measurements: a complete classification of dimensions](https://github.com/rkka02/phase-retrieval-4d-5), manuscript and code (August 2026), Sections 9 and 10. States the 26-outcome question for $d=8$.
5. M. Huang and J. Kim, [Phase retrieval in C⁴ requires exactly eleven measurements](https://arxiv.org/abs/2607.27719), arXiv:2607.27719v3 (2026), Section 4.

### Materials

Local draft with `sources.md`, `duplicate_check.md`, `verify_proposal.py` and `verification_output.txt`. No public upload.

### Tools used

Claude (Anthropic), web and arXiv searches, Crossref, Semantic Scholar, GitHub search, Poppler, Python 3 standard library for the verifier, python-flint for exploration.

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
