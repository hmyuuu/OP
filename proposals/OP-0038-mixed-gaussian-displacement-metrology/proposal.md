# [New problem] Is displacement concentration optimal for finitely many mixed Gaussian probes?

### Field

Quantum Estimation and Quantum Metrology

### Statement

A sensor encodes one real parameter in both the mean and the noise of a light beam. Given identical copies, an interferometer can concentrate the entire change of mean into one output. Can a joint Gaussian measurement across the outputs extract more Fisher information than optimizing each output separately?

Use $[q,p]=i$ and twice the ordinary covariance (vacuum $I_2$). Near $\theta=0$ take a single-mode Gaussian state with mean $d_\theta=\theta v$ and covariance $`\sigma_\theta=\nu I_2+\theta H`$, where $`\nu>1`$, $v\in\mathbb R^2$ is nonzero, and $H$ is a nonzero real symmetric $2\times2$ matrix. This defines a physical mixed state for sufficiently small $|\theta|$. Take $m\ge2$ independent identical copies, with quadratures ordered by mode. With $\mathbf 1_m$ the column of ones, write $`v_m=\mathbf 1_m\otimes v`$, $`H_m=I_m\otimes H`$ and $`\Omega_m=I_m\otimes\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)`$.

Consider fixed Gaussian measurements with real symmetric seed covariance $`M>0`$ satisfying $M+i\Omega_m\succeq0$. The classical outcome has mean $\theta v_m$ and ordinary covariance $`(I_m\otimes\sigma_\theta+M)/2`$. The seed may depend on the operating point but is held fixed in taking derivatives. Include ideal homodyne limits in the supremum. With $K=(\nu I_{2m}+M)^{-1}$ define the optimal total classical Fisher information

```math
F_m(\nu,v,H)=\sup_M\left\{2v_m^\top K v_m+
\tfrac12\mathrm{Tr}\big[(K H_m)^2\big]\right\}.
```

Use the same definition for one copy, allowing zero mean derivative. Put $C=F_1(\nu,0,H)$. **Prove or refute**, for every such model and every finite $m\ge2$,

```math
F_m(\nu,v,H)=(m-1)C+F_1(\nu,\sqrt m\,v,H).
```

The right side is attainable in the limiting sense. Apply $R\otimes I_2$ with $R$ real orthogonal and first row $\mathbf 1_m^\top/\sqrt m$. This preserves $H_m$ and sends $v_m$ to $`(\sqrt m\,v,0,\ldots,0)`$. Optimize the full one-mode objective on the first (bright) output and the covariance term on each remaining (dark) output. The question is whether coupling these outputs can improve the result. Optimizing the bright output for the mean alone can lose information.

### Best known result

Navarro, Morelli, Sanz and Mehboudi [1] prove additivity when only one moment changes. Their Eqs. (17)–(19) and covariance additivity give the upper bound $`F_m\le m(C+2\|v\|^2/\nu)`$ and a construction with $`F_m/m\to C+2\|v\|^2/\nu`$ as $m\to\infty$. Section 8 leaves finite-copy optimality open. The equality above is a specific test of that question with the bright measurement reoptimized. An unrefereed follow-up [2] reports an exact solution for pure single-mode families and explicitly leaves the mixed case open.

For $\nu=2$, $v=(1/5,1/5)^\top$, $H=\mathrm{diag}(1,-1)$ and $m=4$, the accompanying exact calculation gives $4F_1=841/1250$. Concentration with homodyne along the mean derivative and optimal dark measurements gives $139/200$. Optimizing the bright measurement raises this to $147/200$, while the separate-term upper bound is $41/50$.

### Why it matters

An affirmative answer would reduce a collective optical measurement design to two one-mode optimizations for any number of copies. A counterexample would identify information that the concentration scheme of [1] leaves inaccessible even with individually optimized detectors.

### How an answer can be checked

A proof must bound every physical joint seed, including the limiting cases. For a disproof, give explicit $\nu,v,H,m$ and a physical seed, with a certified strict gap above the **optimized** right side. A numerical search alone cannot certify the one-mode maxima.

One can restrict to pure seeds because extra parameter-independent Gaussian noise cannot increase Fisher information [1, section 2]. In one mode the inverse covariance factor is

```math
K=U\,\mathrm{diag}\left((\nu+z)^{-1},\,z/(1+\nu z)\right)U^\top,
\qquad U\in\mathrm{SO}(2),\quad 0\le z\le1.
```

For algebraic input data, both one-mode maxima can thus be certified by polynomial inequalities on a compact domain after clearing positive denominators. For several modes use one such diagonal pair per mode and a general orthogonal symplectic mixer. A checker can verify the mixer identities, the achieved information and an exact or interval-certified gap. A universal proof requires mathematical review.

### Sources

1. J. Navarro, S. Morelli, M. Sanz and M. Mehboudi, [On super additivity of Fisher information in fully Gaussian metrology](https://doi.org/10.1088/2058-9565/aec629), *Quantum Science and Technology* **11**, 0450f4 (4 December 2026), sections 2, 4–5 and 8. [Published PDF](https://iopscience.iop.org/article/10.1088/2058-9565/aec629/pdf) · [Author version](https://arxiv.org/abs/2512.20534).
2. Anonymous, [One bright mode is enough](https://www.evidencepress.org/releases/finite-copy-gaussian-metrology/), Evidence Press, 31 October 2026, v1.0.0-candidate. Unrefereed, pure probes only.

### Materials

Local companion files `sources.md`, `duplicate_check.md`, `verify_proposal.py` and `verification_output.txt`. Run `python3 verify_proposal.py` with the standard library.

### Tools used

OpenAI Codex, web and literature search, Crossref, OpenAlex, GitHub read-only searches, PDF text extraction and Python 3 exact rational arithmetic.

### AI trajectory

See [Preparation log](sources.md#preparation-log) in the companion materials for a summary of source selection, scope changes and verification.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [x] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
