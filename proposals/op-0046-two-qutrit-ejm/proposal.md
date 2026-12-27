# [New problem] Is the two-qutrit elegant joint measurement optimal for equal local trace distances?

### Field

Quantum information · Quantum measurement and state tomography

### Statement

Choose any orthonormal basis $`\{|\psi_i\rangle\}_{i=1}^{9}`$ of $`\mathbb C^3_A\otimes\mathbb C^3_B`$. Its nine rank-one projectors define a projective measurement. Write

```math
\rho_i^A=\mathrm{Tr}_B(|\psi_i\rangle\langle\psi_i|),\qquad
\rho_i^B=\mathrm{Tr}_A(|\psi_i\rangle\langle\psi_i|),\qquad
D(R,S)=\tfrac12\mathrm{Tr}\sqrt{(R-S)^\dagger(R-S)}.
```

Require a **single** value $L$ such that for every $`1\le i<j\le9`$,

```math
D(\rho_i^A,\rho_j^A)=D(\rho_i^B,\rho_j^B)=L.
```

**Prove or disprove that every such basis satisfies $L\le 4/(3\sqrt3)$.** All 72 distances must agree. The basis may have arbitrary complex coefficients and the nine states may have different Schmidt spectra. The question imposes no covariance or symmetry assumption beyond the distance constraints.

This is the $N=3$ case of the optimization in Eq. (6) of [1], with the candidate optimum from Eq. (20) and Conjecture 3.

### Best known result

Czartowski and Życzkowski [1] (2021, Theorem 2 and Appendix C) attain the proposed bound. Here is a compact version of the construction. Take the nine unit vectors obtained by cyclically shifting $(1,-\omega^k,0)^T/\sqrt2$ for $k=0,1,2$, with $\omega=e^{2\pi i/3}$. Their projectors $P_i$ satisfy $`\mathrm{Tr}(P_iP_j)=1/4`$ for $i\ne j$. Use the coefficient matrices

```math
X_i=\frac{6P_i-I_3}{3\sqrt3},\qquad
|\psi_i\rangle=\sum_{a,b=0}^2 (X_i)_{ab}|a\rangle_A|b\rangle_B.
```

Then $`\mathrm{Tr}(X_i^\dagger X_j)=\delta_{ij}`$, $`\rho_i^A=(24P_i+I_3)/27`$ and $`\rho_i^B=(\rho_i^A)^T`$. Each difference of distinct projectors has eigenvalues $0,\pm\sqrt3/2$. Thus $L=(8/9)(\sqrt3/2)=4/(3\sqrt3)$.

The optimization in Appendix A of [1] assumes a particular Schmidt form. Pauwels et al. [2] (2026, Sec. VI) recover the qutrit construction from Pauli orbits. I found no proof of the upper bound over arbitrary bases or a counterexample.

An elementary comparison gives $`L<\sqrt3/2`$. Indeed, $`\sum_i\rho_i^A=3I_3`$, so the mean of $`\mathrm{Tr}(\rho_i^A\rho_j^A)`$ over distinct pairs is at least $1/4$, with equality only if all the marginals are pure. The inequality $D(R,S)^2\le 1-\mathrm{Tr}(RS)$ follows by convexity of squared trace distance applied to pure-state decompositions. Equality at $L=\sqrt3/2$ would force nine product vectors with all their $A$ factors pairwise nonorthogonal. Their $B$ factors would have to be mutually orthogonal in dimension three.

### Why it matters

If two equally likely basis labels are announced as the alternatives, an observer holding either qutrit can guess the label with optimal probability $(1+L)/2$ [1, Eq. (4)]. The same construction gives a tomographically complete local measurement with effects $\rho_i^A/3$ [1, Sec. 5.1]. The bound would determine the best uniform binary discrimination probability compatible with a single joint basis.

### How an answer can be checked

A proof must cover every admissible basis. A disproof may give nine exact vectors, verify their Gram matrix is $I_9$, and certify a common $L$ with $`27L^2>16`$. Approximate equality of distances alone cannot certify a counterexample.

For each traceless Hermitian $3\times3$ difference $H$, half its trace norm equals its largest absolute eigenvalue. Thus the distance equals $L$ exactly when $LI_3\pm H$ are both positive semidefinite and at least one is singular. Principal minors and determinants give a finite polynomial test, including for full-rank differences. A proof by polynomial infeasibility should supply a reproducible certificate.

The accompanying Python checker verifies the benchmark, tests negative controls and accepts candidate bases with Eisenstein integer entries up to a common normalization. A general proof or a certificate in a different number field requires independent review.

### Sources

1. Jakub Czartowski and Karol Życzkowski, [Bipartite quantum measurements with optimal single-sided distinguishability](https://doi.org/10.22331/q-2021-04-26-442), *Quantum* **5**, 442 (26 April 2021). [PDF, p. 8, Conjecture 3](https://arxiv.org/pdf/2010.14868v3#page=10). Equation (6) on printed p. 4 specifies both subsystems.
2. Jef Pauwels, Cyril Branciard, Alejandro Pozas-Kerstjens and Nicolas Gisin, [Symmetric localizable multipartite quantum measurements from Pauli orbits](https://doi.org/10.1103/ltz4-vx18), *Physical Review A* **113**, 052432 (14 May 2026). [Section VI](https://arxiv.org/pdf/2509.01851#page=8).

### Materials

Local draft package with `sources.md`, `duplicate_check.md`, `verify_proposal.py` and `verification_output.txt`. No public upload.

### Tools used

OpenAI Codex, web and literature search, GitHub issue search, Crossref, Semantic Scholar, pdftotext and Python 3 standard library.

### AI trajectory

See “Preparation record” in `sources.md` for the public research steps and `duplicate_check.md` for the search log. The exact computations are reproducible with `python3 verify_proposal.py`.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [x] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
