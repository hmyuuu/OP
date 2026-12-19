# [New problem] Can six phase masks and five fixed Fourier mixers realize every four-mode unitary?

### Field

Optics and photonics — phase-only wavefront shaping, multi-plane light conversion

### Statement

Four coherent optical modes carry complex amplitudes in a fixed port order. Each of five identical lossless mixers applies the normalized discrete Fourier transform

```math
F_{jk}=\tfrac12\exp\!\left[-2\pi i(j-1)(k-1)/4\right],
\qquad 1\le j,k\le4.
```

Six independently programmable phase masks, including the input and output masks, have the form $`D_m=\mathrm{diag}(e^{i\phi_{m1}},\ldots,e^{i\phi_{m4}})`$ with unrestricted real phases. The input encounters $D_1$ first. No extra modes, port permutations or adjustable mixers are available.

**Does every complex $4\times4$ matrix $U$ with $U^\dagger U=I_4$ admit the following exact factorization?**

```math
U=D_6 F D_5 F D_4 F D_3 F D_2 F D_1 .
```

A common phase can be absorbed into one mask. Count masks at a single fixed depth. A yes answer makes the minimum universal mask count six. A no answer makes it seven.

### Best known result

Álvarez-Vizoso and Barral (3 November 2026, [1], pp. 4 and 8) bound the minimum by $6\le M_{\min}\le7$. Five masks cannot swap ports 3 and 4 while fixing the others. Seven suffice by an exact factorization. The swap itself **is** reachable with six masks ([1], note 74), so the five-mask obstruction does not settle this question.

Pereira et al. (2 June 2025, [2], Sec. III) reported high-accuracy numerical fits for the corresponding depth, including four modes. The exact claim quantifies over the entire unitary group.

One useful check for counterexamples is that **all 24 port permutations work at six masks**. Here is a short verification. Put $\zeta=e^{i\pi/4}$ and $H=\mathrm{diag}(\zeta^{k^2})_{k=0}^3$. Direct multiplication gives $HFHFH=\zeta F$ and $H^\dagger F H^\dagger F H^\dagger=\zeta^{-1}F^\dagger$. Append $F^3$ with identity masks and absorb the scalar to obtain $I$ and $F^2$. Take these and the swap from [1] as seeds. Cyclic shifts on either side can be absorbed by reindexing the end mask and adding a linear phase ramp to its neighbor. Applying the four shifts independently on each side gives 4, 4 and 16 distinct permutations respectively, disjoint across the three seeds.

### Why it matters

A universal six-mask design would remove one phase plane and one Fourier mixing stage from the proven seven-mask design for arbitrary four-mode wavefront control [1]. A negative answer would establish seven as the minimum for a device programmable for all targets, even with perfect components and continuous phase control [1, 2].

### How an answer can be checked

For **yes**, provide a proof covering every target, including zero entries and degenerate cases. For example, give a factorization and verify its product, phase constraints and coverage. For **no**, exhibit an exactly specified unitary and prove infeasibility for all phases, or give a general proof of non-surjectivity.

For a checkable negative certificate, write each mask entry as $x+iy$ with $x^2+y^2=1$. The real and imaginary parts of the matrix equality give 32 real polynomial equations in 24 such pairs. An exact algebraic target permits verification by polynomial identities. For example, if $f_j=0$ lists all constraints, the identity $`-1=\sum_k s_k^2+\sum_j h_j f_j`$ with real polynomial coefficients specified exactly certifies impossibility. A reviewer can expand it and verify $U^\dagger U=I_4$. Other rigorous proofs require expert review. Finite fits, failed searches and full local Jacobian rank cannot decide global coverage.

### Sources

1. Javier Álvarez-Vizoso and David Barral, [*Universality of Layered Programmable Decompositions by Fourier Absorption*](https://arxiv.org/pdf/2510.19397v3), 3 November 2026. Page 4 following Eq. (6) states “Universality with six masks remains an open question” (see also Eq. (1), note 74 and Eqs. (8)–(10)).
2. Luciano Pereira et al., [*Minimum optical depth multiport interferometers for approximating arbitrary unitary operations and pure states*](https://doi.org/10.1103/PhysRevA.111.062603), Physical Review A **111**, 062603 (2025), [author PDF](https://arxiv.org/pdf/2002.01371v5), Sec. III.

The [maintainer's explanation on issue #131](https://github.com/OpenRSI-Foundation/physics-commons/issues/131#issuecomment-7670424232) concerns the already refuted $N+1$ claim for all even dimensions and a possible five-mask distance question. This proposal asks about exact coverage at $N=4$ with $N+2$ masks.

### Materials

No public materials linked.

### Tools used

OpenAI Codex, web and GitHub search, and Python standard-library exact arithmetic.

### AI trajectory

No public trajectory linked. A local research log accompanies this draft.

### Contributors

[Contributor name] | [Affiliation] | | | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
