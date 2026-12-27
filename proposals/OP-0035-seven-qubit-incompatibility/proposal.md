# [New problem] Are the seven spin measurements along a cube’s axes and body diagonals maximally incompatible?

### Field

Quantum information — quantum measurement, joint measurability and qubit steering

### Statement

A detector can replace its output by a fair coin toss with probability $1-\eta$. What is the largest retained fraction $\eta$ for which **every set of seven binary qubit measurements** admits a single joint measurement?

For $i=1,\ldots,7$, let $`E_{i,+},E_{i,-}`$ be positive semidefinite $2\times2$ complex matrices with $`E_{i,+}+E_{i,-}=I`$. Set $`E_{i,a}(\eta)=\eta E_{i,a}+(1-\eta)I/2`$ for $`a\in\{-1,1\}`$ and $0\leq\eta\leq1$. A joint measurement consists of matrices $G_s\succeq0$ indexed by $`s\in\{-1,1\}^7`$ with

```math
\sum_s G_s=I,\qquad \sum_{s:s_i=a}G_s=E_{i,a}(\eta)\quad\text{for all }i,a.
```

Let $\gamma(2,7)$ be the infimum over all such seven-tuples of their largest jointly measurable $\eta$.

**Prove or refute**

```math
\gamma(2,7)=\frac{3}{4+\sqrt{3}}.
```

The candidate consists of sharp spin measurements $(I\pm u\cdot\sigma)/2$, where $\sigma$ is the vector of Pauli matrices. Take the three coordinate unit vectors and the four body diagonals with unit directions

```math
\frac{(1,1,1)}{\sqrt3},\quad \frac{(1,-1,-1)}{\sqrt3},\quad
\frac{(-1,1,-1)}{\sqrt3},\quad \frac{(-1,-1,1)}{\sqrt3}.
```

Equivalently [2, 3], prove or disprove the following inequality for arbitrary $`x_1,\ldots,x_7\in\mathbb R^3`$, allowing unequal lengths and zero vectors. Write $`L=\sum_i\|x_i\|_2`$ and $`M=\max_{s\in\{-1,1\}^7}\|\sum_i s_i x_i\|_2`$. The claim is

```math
3L\ \leq\ (4+\sqrt3)M.
```

Indeed, $\gamma(2,7)^{-1}=\max_{M\leq1}L$. The three coordinate vectors and the four **unnormalized** sign triples above give $L=3+4\sqrt3$ and $M^2=27$, so equality is attainable in the proposed inequality.

### Best known result

In 2017 Bavaresco et al. [1] reported a numerical upper bound of $0.5234$ for seven projective qubit settings. In 2026 Bluhm et al. [2] gave the signed-sum formulation. Nechita and Laurent [3] obtained exact values for four and six settings. In a 23 December 2026 preprint, Maley [4, Theorems 7.1–7.2] reports

```math
\sqrt{2131/7875}<\gamma(2,7)\leq 3/(4+\sqrt3)\simeq 0.52337289.
```

The upper endpoint is exact for the cube. Maley also reports that the cube is locally optimal. If a tuple beats it, a global maximizer of $L/M$ must have one of 102 possible patterns of signs attaining $M$. Section 7.3 of [4] leaves that possibility open.

[PC-12419](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12419) minimizes over arbitrary outcome counts with trace-weighted noise. Here the output is binary and the replacement coin is fair. An improvement using three or more outcomes could lower the unrestricted threshold while leaving the cube optimal among binary measurements.

### Why it matters

The answer would set the best noise tolerance of a steering test on a two-qubit Werner state with seven binary projective settings [1, 3]. It would determine whether the cubic arrangement achieves that limit or whether different axes retain incompatibility under more noise.

### How an answer can be checked

A positive answer needs a proof covering every real $3\times7$ matrix with columns $x_i$. For a computer-assisted proof, provide independently checkable certificates and justify coverage, including degeneracies. A negative answer needs just one strict violation. The 128 signed sums reduce to 64 by simultaneous sign reversal. Rational coordinates suffice by continuity, and clearing denominators gives an integer witness.

The accompanying checker verifies a joint measurement at the cube threshold and the matching upper bound for those axes. It also accepts candidate counterexamples as seven integer triples. The benchmark only certifies this one arrangement.

### Sources

1. J. Bavaresco et al., [Most incompatible measurements for robust steering tests](https://doi.org/10.1103/PhysRevA.96.022110), *Physical Review A* **96**, 022110 (2017), [Table I, row 7](https://arxiv.org/pdf/1704.02994v3#page=7).
2. A. Bluhm et al., [Inclusion constants for free spectrahedra with applications to quantum incompatibility](https://doi.org/10.1093/imrn/rnag255), *International Mathematics Research Notices* **2026** (23), rnag255 (2026), [author manuscript, Proposition 6.12, Eq. (42)](https://arxiv.org/pdf/2512.17706v1#page=46).
3. I. Nechita and M. Laurent, [Most incompatible dichotomic qubit measurements](https://arxiv.org/abs/2612.36545v1), preprint (22 December 2026), Proposition 2.3, Lemma 2.4 and Corollary 2.8.
4. A. J. Maley, [Extremal Binary Qubit Measurements](https://doi.org/10.5281/zenodo.25576216), preprint (23 December 2026), pp. 24–27, especially §7.3 and Table 1.

### Materials

Local draft package with `verify_proposal.py`, `verification_output.txt`, `sources.md` and `duplicate_check.md`. No public upload.

### Tools used

OpenAI Codex, web and GitHub search, OpenAlex, publisher and archive records, PDF text extraction and Python 3 standard library.

### AI trajectory

See the redacted action summary in `sources.md` under “Preparation record”.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [x] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
