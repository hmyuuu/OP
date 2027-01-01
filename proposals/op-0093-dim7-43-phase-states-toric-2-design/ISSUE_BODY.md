TITLE: [New problem] Can 43 equal-amplitude states in dimension seven reproduce the second moment of random phases?

### Field

Quantum information theory, quantum measurement and state designs

### Statement

Consider a seven-level system with a fixed computational basis. A phase state has the form

$$
|u_a\rangle=7^{-1/2}\sum_{j=1}^7 z_{aj}|j\rangle,\qquad |z_{aj}|=1.
$$

**Can 43 distinct phase rays reproduce the following moments under uniform sampling?** Require the identity for all $i,j,k,l\in\{1,\ldots,7\}$.

$$
\frac{1}{43}\sum_{a=1}^{43} z_{ai}z_{aj}\overline{z_{ak}z_{al}}
= \mathbf{1}\big[\operatorname{sort}(i,j)=\operatorname{sort}(k,l)\big].
$$

The pairs on the right are multisets, so repeated indices count. The target is the second moment of the projector when the seven phases are independent and uniform on the unit circle. This is the size-43 projective toric 2-design question of [1, §5, p. 16]. Allow arbitrary complex phases and impose no group structure.

### Best known result

Iosue et al. [1, 3 December 2024, Propositions 2.13–2.14 and Corollary 3.7] give the lower bound 43, force uniform weights at equality and exclude the subgroup case. Their Singer construction attains the corresponding bound $d(d-1)+1$ for $d=3,4,5,6$. Three equally spaced phases work at $d=2$. Dimension seven is the first gap.

To see why 43 is special, form a matrix with one row per ray and columns given by the constant 1 and the 42 ordered ratios $z_i\overline{z_j}$ with $i\ne j$. Scale each row by the square root of its sampling probability. The moment equations say precisely that the columns are orthonormal. At equality the matrix is square, so each row has norm one and every weight is $1/43$. The inner product of two unscaled rows is $49|\langle u_a|u_b\rangle|^2-6$. Thus **all 903 pairwise squared overlaps must equal $6/49$**, and this alone suffices for 43 phase states by reversing the square-matrix argument.

A 48-state upper bound follows from the cyclic Sidon construction [1, Proposition 3.5, and 2]. Take $z_{aj}=\exp(2\pi i a s_j/48)$ for $0\le a<48$ and $s=(0,1,3,15,20,38,42)$. All 42 ordered differences of distinct marks are distinct modulo 48, so the columns are orthogonal Fourier modes. A finite check for this proposal also rules out subgroup or coset constructions below 48. In that case the columns are characters up to scaling, so the seven coordinate characters relative to the first must have 42 distinct ordered differences in the dual group. For orders 43 through 47, test the five cyclic groups plus $\mathbb Z_2\times\mathbb Z_{22}$ and $\mathbb Z_3\times\mathbb Z_{15}$. Translate one mark to zero and extend subsets in increasing order, discarding any repeated difference. No seven-mark set survives.

The 2026 Singer–Zauner theorem [3] excludes complex equiangular tight frames only in the strict gap $43<N<49$ here. It leaves the endpoint 43 untouched. The 48-state design need not be equiangular.

### Why it matters

A positive answer would give a minimal exact sampler of random phases and a 43-outcome POVM with effects $(7/43)|u_a\rangle\langle u_a|$ [1, 4]. Mixing the sampler with a uniform computational-basis draw with probabilities $7/8$ and $1/8$, respectively, would also reproduce the Haar second moment with just 50 rays [1, §4.1]. A negative answer would settle the paper's all-dimensions saturation question by providing a counterexample.

### How an answer can be checked

Fix $z_{a1}=z_{1j}=1$ using row and column phases. Write the remaining 252 complex entries as 504 real variables. For a yes answer, submit exact algebraic coordinates with isolating data or a rigorous existence proof. Check the 252 unit circles and the 903 equations $|\sum_j\overline{z_{aj}}z_{bj}|^2=6$ for $a<b$. These polynomial equalities have rational coefficients, so any real solution admits a real algebraic witness by real closed field transfer.

For a no answer, prove this system infeasible over the reals. For example, for residuals $f_r$ of the equations, a certificate $-1=\sum_s h_s^2+\sum_r g_r f_r$ can be checked by exact polynomial expansion. A general proof needs expert review. A search over a fixed phase alphabet or a small numerical residual cannot decide the unrestricted question.

### Sources

1. J. T. Iosue, T. C. Mooney, A. Ehrenberg and A. V. Gorshkov, [Projective toric designs, quantum state designs, and mutually unbiased bases](https://doi.org/10.22331/q-2024-12-03-1546), Quantum **8**, 1546 (2024). [Published PDF](https://quantum-journal.org/papers/q-2024-12-03-1546/pdf/), pp. 8, 10 and 16, in particular the open question under “Minimal projective toric designs”. [arXiv:2311.13479](https://arxiv.org/abs/2311.13479).
2. J. Jasper and D. G. Mixon, [Nearly tight weighted 2-designs in complex projective spaces of every dimension](https://doi.org/10.1109/SampTA64769.2025.11133524), SampTA (2025). See [arXiv:2501.14938](https://arxiv.org/abs/2501.14938), §3 and Table 1, row 7, for the Bose parameters.
3. M. Fickus, J. Jasper and D. G. Mixon, [The Singer–Zauner gap for equiangular tight frames](https://arxiv.org/abs/2605.28738), Theorem 1 (2026).
4. Z. Yang, D. Chen and H. Zhu, [Optimal Shadow Estimation with Minimal Measurement Settings](https://doi.org/10.1103/g4lh-56r1), Physical Review Letters **137**, 140804 (2026). See also [arXiv:2606.20003](https://arxiv.org/abs/2606.20003), supplementary discussion of phase designs.

### Materials

No public materials link. The explicit 48-state construction above can be checked directly.

### Tools used

OpenAI Codex, Python standard library, GitHub API, Crossref, journal and arXiv searches, pdftotext.

### AI trajectory

README.md, “Preparation record” (redacted summary).

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [x] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
