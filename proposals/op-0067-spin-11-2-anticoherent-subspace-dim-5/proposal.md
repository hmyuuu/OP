# [New problem] Can a spin-11/2 have a five-dimensional subspace of anticoherent states?

### Field

Quantum metrology and quantum estimation — optimal mixed probe states for rotations about an unknown axis.

### Statement

Let $J_x,J_y,J_z$ be the spin operators of one spin $j$. A subspace $V$ of the $(2j+1)$-dimensional state space is **anticoherent** if every state in it has zero mean spin. This is the same as

```math
P\,J_x\,P=P\,J_y\,P=P\,J_z\,P=0 ,
```

where $P$ is the projector on $V$. Let $k_{\max}(j)$ be the largest dimension of such a subspace.

**For $j=11/2$, is there an anticoherent subspace of dimension 5?**

Dimension 4 exists. Dimension 6 is impossible. So $k_{\max}(11/2)$ is 4 or 5. An answer is an explicit five-dimensional subspace, or a proof that none exists.

**Concrete form.** Find five linearly independent vectors in $\mathbb C^{12}$ such that $\langle\psi_a|J_z|\psi_b\rangle=0$ and $\langle\psi_a|J_-|\psi_b\rangle=0$ for all $a,b$, or prove that they do not exist.

### Best known result

| $j$ | 2 | 5/2 | 3 | 7/2 | 4 | 9/2 | 5 | **11/2** |
|---|---|---|---|---|---|---|---|---|
| largest subspace known | 2 | 2 | 3 | 3 (numerical) | 3 | 4 | 4 | **4** |
| proved upper bound | 2 | 2 | 3 | 3 | 3 | 4 | 4 | **5** |

- **The bound $k\le\lfloor j\rfloor$** was proved by Serrano-Ensástiga et al. [1]. They also searched numerically. Their Fig. 2 shows dimension 4 at $j=11/2$, below the bound of 5. The values in the figure are numerical results, not proved maxima.
- **An older statement does not agree.** Corollary 2 of [2] gives the largest dimension as $\lfloor j+1\rfloor$. This contradicts the bound of [1]. So the published papers do not give the exact value.
- **New here: dimension $j$ is impossible at the integer spins $j=4,\dots,10$.** The proof is in `sources.md`. It closes $j=4$ and $j=5$. It uses equality in the bound, so it does not apply to half-integer $j$. Therefore $j=11/2$ is the smallest spin at which the proved bound and the largest known subspace differ.

**A subspace of dimension 4 at $j=11/2$.** It is spanned by these vectors (not normalized, written as $|m\rangle$):

```math
\begin{aligned}
&2\,|\tfrac{11}2\rangle+|\tfrac52\rangle+\sqrt7\,|{-\tfrac72}\rangle, &
&\sqrt7\,|\tfrac72\rangle-|{-\tfrac52}\rangle+2\,|{-\tfrac{11}2}\rangle,\\
&\sqrt8\,|\tfrac92\rangle-\sqrt{11}\,|\tfrac32\rangle+\sqrt{35}\,|{-\tfrac32}\rangle, &
&-\sqrt{35}\,|\tfrac32\rangle+\sqrt{11}\,|{-\tfrac32}\rangle+\sqrt8\,|{-\tfrac92}\rangle .
\end{aligned}
```

**Numerical evidence.** I minimized the sum of squares of all conditions. For $k=5$ at $j=11/2$, I used 5346 random starts and 5008 starts with a cyclic symmetry. None reached zero. Every batch of starts gave the same smallest value, about 0.0636. For $k=4$ at $j=9/2$ and $j=5$, every start reached zero. I therefore expect the answer "no". This is evidence, not a proof.

**Why known arguments do not settle it.** The bound comes from two linear identities for the tensor components of $P$. At $j=11/2$ and $k=5$ they leave free room. Linear programming with all recoupling identities and with time reversal also allows $k=5$. A count of equations does not decide either: there are 75 real equations for 70 real parameters, but the subspace of dimension 3 at $j=3$ exists although it has 27 equations for 24 parameters.

### Why it matters

A probe for a small rotation about an unknown axis is optimal only if it has zero mean spin. For a mixed probe this must hold on the whole support of $\rho$ [1]. So $k_{\max}$ limits how mixed an optimal probe can be:

```math
\mathrm{Tr}\,\rho^2\ \ge\ 1/k_{\max}(j).
```

At $j=11/2$ the limit is 1/4 or 1/5. Anticoherent subspaces can also protect a spin from unwanted rotations [3]. The same paper says that the scaling of the largest anticoherence order with the spin is not known in general. An exact value where the simple bound fails would show which further constraint is active.

### How an answer can be checked

**A subspace.** Submit five vectors with exact entries and run

`python3 -I verify_proposal.py --candidate FILE`

The program accepts sums of rational multiples of square roots, real or complex. It checks all conditions and the linear independence exactly. Other algebraic numbers need an exact check of the same equations. A small numerical residual is not enough.

**A proof that 5 is impossible.** It must cover all complex five-dimensional subspaces. Suitable evidence is a written proof, an exact infeasibility certificate, or a verified interval computation.

**Partial results.** Useful steps are: exclude all subspaces with a cyclic symmetry, or improve $k\le\lfloor j\rfloor$ for all large half-integer $j$.

The default run needs only the Python standard library and takes less than a second. It checks the known subspaces, the bound and the certificates for $j=4,\dots,10$. Fourteen negative controls are rejected. It does not decide the question.

### Sources

1. E. Serrano-Ensástiga, C. Chryssomalakos and J. Martin, [Quantum metrology of rotations with mixed spin states](https://doi.org/10.1103/PhysRevA.111.022435), *Physical Review A* **111**, 022435 (2025). Read in part as [arXiv:2404.15548v3](https://arxiv.org/abs/2404.15548): Sections III, V and VI, Fig. 2 and Appendix D.
2. R. Pereira and C. Paul-Paddock, [Anticoherent subspaces](https://doi.org/10.1063/1.4986413), *Journal of Mathematical Physics* **58**, 062107 (2017). Read in part as [arXiv:1610.05841v2](https://arxiv.org/abs/1610.05841): Section 5.
3. C. Chryssomalakos, A. G. Flores-Delgado, E. Guzmán-González and L. Hanotel, [Protecting quantum states via the super-Zeno effect and anticoherence](https://doi.org/10.1103/mrmh-yrmh), *Physical Review A* **113**, L060404 (2026). Read in part as [arXiv:2606.04681](https://arxiv.org/abs/2606.04681).

I found no solution in the literature (searched 29 December 2026). The question at $j=11/2$, the exclusion of $k=j$ and the explicit subspace above are mine. The sources do not pose this question in these words.

### Materials

`proposal.md`, `sources.md` (proofs and search code), `duplicate_check.md`, `verify_proposal.py`, `verification_output.txt`. Pinned public links are to be added when the issue is posted.

### Tools used

Claude Code (`claude-opus-5-6`) for the literature check, duplicate screening, derivations, numerical search and verifier. NumPy and SciPy for the search. The verifier needs only the Python 3 standard library.

### AI trajectory

Link to the redacted session trace is to be added when the issue is posted.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
