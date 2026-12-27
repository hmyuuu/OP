# Can six forward calls transpose an unknown qutrit gate?

**Literature check, 28 December 2026.** For one exact, deterministic output channel in fixed causal order, the evidence leaves two possible minimum costs, six and seven. The data may enter before the first call. Every call used to prepare an oracle-dependent state counts.

## Published question and lower bound

Tatsuki Odake, Satoshi Yoshida and Mio Murao, [Analytical Lower Bound on Query Complexity for Transformations of Unknown Unitary Operations](https://doi.org/10.1103/drp2-rzzw), *Physical Review Letters* **135**, 230603 (5 December 2025). The APS record and [Crossref record](https://api.crossref.org/works/10.1103/drp2-rzzw) agree on authors, title, DOI, journal, volume, article number and date. Crossref classifies this peer-reviewed Letter as a journal article published by the American Physical Society in issue 23. The [author manuscript](https://arxiv.org/abs/2405.07625v4) lists the same journal reference and DOI.

- [Published paper, p. 230603-3, Corollary 3, Eq. (4)](https://harvest.aps.org/v2/journals/articles/10.1103/drp2-rzzw/fulltext#page=3) gives a lower bound of four forward calls in dimension two and $d+3$ in dimension $d\ge 3$ for transposition. The conclusion on p. 230603-5 explicitly leaves attainment of the transposition bound for future work. The qutrit case is the first dimension beyond the tight qubit result.
- [Supplement, Appendix B.2, Eqs. (B12)–(B26)](https://arxiv.org/pdf/2405.07625v4#page=12) explains the improvement over the local derivative test. That test alone gives $d+1$. Averaging contributions from the first two calls over the unknown unitary gives, for $d=3$, $N-4\ge 1+(8-12/2)/8=5/4$. Integrality gives $N\ge 6$. The same calculation ends at Eq. (58) in the [HTML version](https://arxiv.org/html/2405.07625v4).

## Seven calls and the scope of the matching bounds

Yu-Ao Chen, [A Catalytic Algorithm for Transposing Unknown Qutrit Unitaries with Tight Query Bounds](https://arxiv.org/abs/2610.12664v1), preprint, 8 October 2026.

- [Theorem 1 and Eqs. (2)–(11)](https://arxiv.org/pdf/2610.12664v1#page=2) give a three-call preparation independent of the input, followed by four calls that apply $U^\top$ and return the prepared state uncorrelated with the data. The first use costs seven. Eq. (15) records the polynomial identity underlying the exact check.
- [Theorems 3 and 4](https://arxiv.org/pdf/2610.12664v1#page=3) require at least four processing calls and, **if processing uses four**, at least three preparation calls, even when the prepared state can be consumed. A six-call candidate could use one preparation call and five processing calls, or use the data from the outset. [Discussion, p. 4](https://arxiv.org/pdf/2610.12664v1#page=4) identifies this remaining single-use gap separately from the memory question.

## Numerical evidence and later work

Dmitry Grinko, Satoshi Yoshida, Mio Murao and Maris Ozols, [Sequential quantum processes with group symmetries](https://arxiv.org/abs/2510.07100v3), preprint, 8 October 2025, revised 16 December 2026. [Tables 1–2 and their captions, pp. 12–13](https://arxiv.org/pdf/2510.07100#page=12) report average channel fidelity $0.998243$ for six calls at $d=3$. The nonlinear search gives lower estimates and the six-call semidefinite programming value is heuristic. Neither certifies a strict upper bound below one. [Appendix B.1](https://arxiv.org/pdf/2510.07100#page=25) gives a symmetry reduction for a possible rigorous optimization.

Yu-Ao Chen, [Multi-Copy Inversion of an Unknown Qubit Unitary](https://arxiv.org/abs/2612.39346v1), preprint, 23 December 2026. The [discussion on p. 6](https://arxiv.org/pdf/2612.39346v1#page=6) still describes seven calls as sufficient for qutrit transposition. Its asymptotic theorem concerns batches of qubit inversions.

Web and arXiv literature searches combined “qutrit transposition”, “six queries”, “six-query”, “unitary transposition”, “d+3”, “0.998243”, “quantum comb” and “2610.12664”, including searches for work after October 2026. I found no six-call construction or proof excluding all six-call protocols. This assessment depends on the public literature available on the check date.

## How the seven-call certificate works

Run `python3 -BIS -W error verify_proposal.py` in the draft directory. The verifier implements a version of Chen's construction in tensor coordinates. The following argument explains why its finite polynomial checks suffice, including for inputs entangled with a reference.

**Preparation.** Write $\mathrm{vec}(A)$ for a vector of all entries of $A$ in a fixed order. Use the normalized program

```math
c(U)=\frac{1}{\sqrt{10}}\left(1\oplus\mathrm{vec}(U\otimes\overline U)\right).
```

The second block has squared norm nine. This is an equivalent way to store Chen's program since $U\otimes\overline U$ splits into the scalar and adjoint representations. Prepare the two branches coherently with weights $1/10$ and $9/10$. Route the same three forward calls through either the normalized fully antisymmetric three-qutrit vector or one half of a normalized nine-dimensional Bell pair, with its second qutrit encoded by the antisymmetric isometry $`A_{ab,j}=\epsilon_{abj}/\sqrt2`$. The script checks invariance of the first vector and $(U\otimes U)A=A\overline U$ on the other branch. Known isometries encode and decode the flags and spaces. All three registers meet the oracle in both branches. This uses no controlled oracle.

**Fixed gates.** A family of input vectors and a family of proposed outputs admit a single isometry between their spans exactly when all their pairwise inner products agree. Indeed, the squared norm of any finite linear combination is then preserved. This makes the map well defined and linear. Pad both spaces into a common finite space and extend orthonormal bases to obtain a unitary. Here the indices of the vectors are the oracle and the input basis column. Matching pairs with different oracles is crucial.

For each orthogonal block the verifier uses a constant real tensor $S$ and the map $K(U)=\sqrt{w}(L(U)\otimes I)S U^\top$. Each sign in the code specifies one factor of $L$, either $U$ or $\overline U$. A query adds a leading $U$ factor on the designated qutrit. For $X=U^\dagger V$ the inner products across the blocks are

```math
K(U)^\dagger K(V)=\overline U\,R(X)V^\top,\qquad
R(X)=\sum_b w_b S_b^\dagger(L_b(X)\otimes I)S_b ,
```

where now $K$ stacks the blocks. For the initial map $\psi\mapsto\psi\otimes c(U)$ the corresponding $R(X)$ is $(1+|\mathrm{Tr}(X)|^2)\overline X/10$. The three comparisons produce the gates of the two-call encoder $`E(U)=G_2(U\otimes I)G_1(U\otimes I)G_0`$.

| Gate | Source and destination families | Tensor formulas in [Chen, supplement](https://arxiv.org/pdf/2610.12664v1#page=17) |
| --- | --- | --- |
| $G_0$ | Initial map to the first pre-query family | (S52)–(S54), (S58), (S62), (S64)–(S67) |
| $G_1$ | After the first query to just before the second | (S73)–(S80), (S85) |
| $G_2$ | After the second query to the midpoint $\Phi(U)$ | (S8)–(S9), (S89)–(S90) |

The code uses full tensor coordinates even for symmetric or traceless subspaces. The proof only needs finite memory. The identity for $R$ certifies each gate independently of any assumed representation decomposition. The coefficient checks replace $\overline X$ by the cofactor matrix and multiply lower-degree terms by powers of $\det X=1$ to reach a common degree. Equality in the nine formal variables then suffices on all of $\mathrm{SU}(3)$.

**Return path.** The last check verifies $J\Phi(U)=\Phi(U^\dagger)U^\top$ as a polynomial identity. The fixed unitary $J$ exchanges the first two blocks with their tensor factors reversed and uses negative swap on the last. Applying $E(U^\dagger)^\dagger$ now requires two more forward calls and yields $U^\top\psi\otimes c(U^\dagger)$. A fixed transposition of the vectorized matrix, with exchange of the tensor factors if needed, restores $c(U)$. Equivalently, the matrix for $c(U^\dagger)$ is $U^\dagger\otimes U^\top$. Transposing both matrices and exchanging them gives $U\otimes\overline U$. Discarding the program also gives the requested channel. This proves the benchmark with $3+2+2=7$ calls.

**Scope and controls.** The analytic inequalities (B21)–(B26) are imported. The script evaluates the bound from (B21) and (B24) before the final relaxation in (B26), and checks integer ceilings for $d=2,3,4,5$. As a small independent example it enumerates the contractions in the Haar second moment for the circuit that simply applies $U$ once. This reproduces the $2/d^2$ transposition fidelity in Grinko et al., Table 2, for $d=2,3$. The two mutations preserve normalization. Changing a relative phase in the first encoding passes the first comparison and fails the next on a cyclic permutation. Replacing negative swap with positive swap fails the midpoint identity even at the identity matrix. These are failures of the specified certificate. The program neither optimizes six-call fidelity nor excludes any general class of six-call circuits.

## Preparation record

On 28 December 2026 in Taipei, the AI-assisted literature check traced the open question to the published Letter, checked its metadata and compared the later one-use, catalytic and numerical results. The red shading of the six-call Table 2 entry was checked against the caption in the rendered PDF. The catalog and GitHub searches are recorded in `duplicate_check.md`. The benchmark was reimplemented using exact cross-Gram tests, exercised with both mutations and replayed locally. This record summarizes the research steps. It contains no raw session transcript.
