# [New problem] If Pauli measurements distinguish all pure states, must they also exclude mixed alternatives?

### Field

Quantum information and computation — quantum measurement and state tomography

### Statement

For any integer $n\ge 1$, let $\mathcal P_n$ consist of all tensor products of $n$ factors from the single-qubit identity $I$ and Pauli matrices $X,Y,Z$, with no overall phases. Choose any fixed subset $S\subseteq\mathcal P_n$ containing the identity. For a density matrix $\rho$ (positive semidefinite with trace one), the data are exactly

```math
M_S(\rho)=\bigl(\mathrm{Tr}(P\rho)\bigr)_{P\in S}.
```

Only these expectation values are supplied. A pure state is a rank-one density matrix. Define two properties of **the whole measurement scheme**.

* **UDP** (uniquely determined among pure states) holds if any two pure states with equal data are equal.
* **UDA** (uniquely determined among all states) holds if, for every pure $\rho$ and every density matrix $\sigma$, equality $`M_S(\rho)=M_S(\sigma)`$ implies $\rho=\sigma$.

**Prove or disprove that UDP implies UDA for every $n$ and $S$.** A counterexample must distinguish *every* pair of different pure states while allowing at least one pure state to share its data with a mixed state.

### Best known result

Zhang, Zhu and Zeng [1, 2024] found numerical agreement in variational tests, including four- and five-qubit schemes with 106 and 393 strings respectively, counting the identity. Wu et al. [2, 2025] study uniqueness for a specified target. Other pure states can still collide in that setting.

Write $T=\mathcal P_n\setminus S$ for the omitted strings. Li, Sun and Zeng [3, October 2026 preprint, Theorems 1–3] prove equivalence for three qubits and for pairwise commuting $T$ at any size. For $n\ge3$, UDA holds if $T$ contains no four distinct pairwise commuting strings whose product is $\pm I$. At three qubits, omitting any such quartet already destroys UDP.

For one qubit, omitting a Pauli hides its two eigenstates. For two qubits, any two commuting distinct omitted strings have a rank-two sum, since their four joint eigenspaces each have dimension one. Otherwise the omitted strings pairwise anticommute, so each nonzero real combination squares to a positive scalar times $I$ and has two eigenvalues of each sign. Thus any separation requires **at least four qubits**, at least two noncommuting omissions and a commuting quartet as above. Section VI of [3] explicitly leaves this case open.

### Why it matters

If the implication holds, a scheme that separates all pure states lets an experimenter recover any pure target by finding a positive semidefinite, trace-one matrix matching the data. This is a convex feasibility problem [1,3]. A counterexample would show that even perfect data can leave ambiguity unless one imposes purity during reconstruction.

### How an answer can be checked

Pauli orthogonality makes the Hermitian kernel $K=\mathrm{span}_{\mathbb R}T$. Every $H\in K$ is traceless. Let $n_+(H)$ and $n_-(H)$ count strictly positive and strictly negative eigenvalues with multiplicity. By [1, §II] and [3, Eqs. (6), (7), (20)], the question is equivalent to asking whether

```math
\bigl(\forall\,0\ne H\in K,\quad\mathrm{rank}(H)\ge3\bigr)
\quad\Longrightarrow\quad
\bigl(\forall\,0\ne H\in K,\quad\min\{n_+(H),n_-(H)\}\ge2\bigr).
```

The positive and negative parts of a nonzero kernel element have equal trace. Normalizing them gives indistinguishable states, both pure at rank two and one pure when one sign occurs just once. Conversely, if $\rho$ is pure, $\rho-\sigma$ is nonpositive on the orthogonal complement of its state vector, so it has at most one positive eigenvalue. If $\sigma$ is pure too, the same argument bounds the negative count by one.

* A proof must cover arbitrary $n$ and $T$. It suffices to show that any such span containing a matrix with exactly one positive eigenvalue also contains a nonzero rank-two matrix, possibly a different one.
* A disproof can give $n,T$ and exact real algebraic coefficients for a witness with one positive and at least two negative eigenvalues, together with a proof excluding rank two **throughout** $K$. Check the witness by exact inertia. For the exclusion, set $`H=\sum_{P\in T} a_P\,P`$ with real coefficients and impose $`\sum_P a_P^2=1`$. Prove that the real and imaginary parts of all $3\times3$ minors cannot vanish simultaneously. A checkable algebraic certificate or a rigorous structural argument suffices. Testing sampled coefficients cannot certify this exclusion.

### Sources

1. C. Zhang, X. Zhu and B. Zeng, [Variational approach to unique determinedness in pure-state tomography](https://doi.org/10.1103/PhysRevA.109.022425), *Physical Review A* **109**, 022425 (2024). See [Table I](https://arxiv.org/pdf/2305.10811v2#page=5) and [§VI](https://arxiv.org/pdf/2305.10811v2#page=8) of the author manuscript.
2. J. Wu et al., [Investigating pure state uniqueness in tomography via optimization](https://doi.org/10.1103/p7kb-k52j), *Physical Review A* **112**, 062421 (2025). [Definitions 2–3](https://arxiv.org/pdf/2501.00327v1#page=2).
3. H. Li, B. Sun and B. Zeng, [Quartic Certificates for Pure-State Tomography with Pauli Measurements](https://arxiv.org/abs/2610.12320v1), preprint (8 October 2026). [Open question, §VI, p. 11](https://arxiv.org/pdf/2610.12320v1#page=11).

### Materials

The local review package contains `verify_proposal.py`, `verification_output.txt`, `sources.md` and `duplicate_check.md`. Running `python3 verify_proposal.py` checks finite examples only. No public upload has been made.

### Tools used

OpenAI Codex, web and literature search, Crossref, OpenAlex, GitHub search and Python 3 standard library.

### AI trajectory

See the redacted activity log in `sources.md` and the query records in `duplicate_check.md` in the review package.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [x] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
