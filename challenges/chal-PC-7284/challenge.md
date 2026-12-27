# [Challenge] PC-7284: The half-dimension feedback guarantee needs a single monitored operator

### Problem

[PC-7284](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7284) · Decoupling criteria and feedback realizability in nonlinear Markovian quantum systems

### Challenge type

Statement is ambiguous or differs from its source

### Description

The statement permits several field couplings $L_j$. Its “Known partial results” paragraph attributes to Ticozzi and Viola a guarantee that fully tunable Markovian feedback “always generates” a Schrödinger-picture decoherence-free subspace of at least half the system dimension. The cited theorem treats **one monitored operator**. With several independent fields, even unrestricted diffusive Markovian feedback can fail to protect that many dimensions.

**Suggested replacement**

> For a single monitored operator in the ideal homodyne feedback master equation, Ticozzi and Viola proved that arbitrary Hermitian feedback and static control Hamiltonians allow a decoherence-free subspace of dimension at least $\lceil d/2\rceil$ in the Schrödinger picture.

This correction concerns the stated prior result. The problem's separate input-output definition and its broader classification question can stand.

### Evidence and references

[Ticozzi and Viola, Theorem 5, p. 14](https://arxiv.org/pdf/0705.1372v2#page=14) explicitly restrict the setting to a single observable. Definition 11 and Eq. (37) on p. 11 specify the controls and the single jump. [Version 2 appeared 11 March 2008](https://arxiv.org/abs/0705.1372v2), with [journal publication in October 2008](https://api.crossref.org/works/10.1109/TAC.2008.929399).

**Counterexample.** Take five levels, $H=0$, independent vacuum fields, and $E_{ab}=|a\rangle\langle b|$. Use the following 16 couplings. In each of the first three families, $b=1,\ldots,5$.

```math
E_{3b},\qquad 2E_{4b},\qquad 2E_{5b},\qquad
B+iC,\quad B=E_{33},\quad C=E_{13}+E_{31}.
```

The claimed guarantee requires three protected dimensions. Allow arbitrary static Hamiltonians and the full diffusive feedback model of [Chia and Wiseman, Eq. (43), p. 5](https://arxiv.org/pdf/1102.3098v3#page=5), [published 26 July 2011](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.84.012120). In units $\hbar=1$ the two vectors of closed-loop jumps are

```math
L-iMF,\qquad (I-M^\dagger M)^{1/2}F.
```

Here $L$ stacks the couplings, $F$ stacks arbitrary Hermitian feedback operators and $M$ specifies the readout.

On a decoherence-free subspace, every jump $J$ must act as a scalar. The purity derivative for each pure code state is $`-2\sum_J\|(J-\langle J\rangle)\psi\|^2`$. Vanishing for every superposition forces scalar action. Take any three-dimensional subspace $S$ of the protected space. For traceless Hermitian $X,Y$ supported on $S$ we then have $\mathrm{Tr}(XJ)=\mathrm{Tr}(YJ)=0$ for each jump. Put $`\ell_X=(\mathrm{Tr}(XL_j))_j`$ and $`f_X=(\mathrm{Tr}(XF_k))_k`$. The two jump conditions give $`\ell_X=iMf_X`$ and $`M^\dagger M f_X=f_X`$. Thus $`\ell_X^\dagger\ell_Y=f_X^\top f_Y`$ is real. Expanding the inner product gives

```math
0=\mathrm{Im}(\ell_X^\dagger\ell_Y)
=\mathrm{Im}\,\mathrm{Tr}(DXY)
 + b(X)c(Y)-c(X)b(Y),
```

where $D=\mathrm{diag}(0,0,1,4,4)$, $b(X)=\mathrm{Tr}(BX)$ and $c(X)=\mathrm{Tr}(CX)$. Each row of matrix units contributes to the first term via $`\sum_b \overline{X_{ba}}Y_{ba}=(XY)_{aa}`$.

The last two terms together have rank at most two as a real alternating form. Diagonalize the compression of $D$ to $S$. Each unequal pair of eigenvalues contributes a separate rank-two block to the first term, on the real and imaginary off-diagonal directions. Its upper entry is $`\lambda_i-\lambda_j`$ in the basis $`E_{ij}+E_{ji},i(E_{ji}-E_{ij})`$. A nonscalar triple has at least two unequal pairs. Hence cancellation requires a scalar compression.

By dimension, $S$ intersects both coordinate triples $(1,2,3)$ and $(3,4,5)$ nontrivially. Their Rayleigh quotients force the scalar to be 1, and the first intersection then contains $e_3$. Projection of $S$ onto the first three coordinates is injective since the last two have eigenvalue 4. It is therefore onto. Choose $w=e_1+z\in S$ with $`z\in\mathrm{span}(e_4,e_5)`$. Set

```math
X=E_{33}-ww^\dagger/\|w\|^2,\qquad
Y=e_3w^\dagger+we_3^\dagger .
```

Both are traceless on $S$. The first term vanishes, yet $(b(X),c(X))=(1,0)$ and $(b(Y),c(Y))=(0,2)$. The imaginary part must be zero but equals **2**. Thus no readout or feedback choice in this model protects three dimensions.

### Exploit submission

Not applicable. This is a statement correction.

### Affected submission

None. [#7461](https://github.com/OpenRSI-Foundation/physics-commons/issues/7461) treats its instantaneous homodyne result as single-port.

### AI trajectory

`log.md` contains the local audit record. `verify_challenge.py` and `verification_output.txt` give the exact arithmetic checks. No session export is attached.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent. No number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
