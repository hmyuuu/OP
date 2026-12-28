# [New problem] Can an optimal measurement of three identical qutrits have only 20 outcomes?

### Field

Quantum information · Quantum estimation and quantum measurement

### Statement

A source prepares three copies of an unknown pure qutrit state $\psi=|\psi\rangle\langle\psi|$, drawn uniformly (Haar measure) from the unit vectors of $\mathbb C^3$. One joint measurement acts on all three copies. Outcome $r$ announces a pure state $\phi_r$. The score is the mean fidelity $`\mathbb E\sum_r \mathrm{Tr}(E_r\psi^{\otimes 3})\langle\phi_r|\psi|\phi_r\rangle`$. Its maximum is $2/3$ [1].

Only the symmetric subspace $\mathrm{Sym}^3(\mathbb C^3)$, of dimension 10, matters. A measurement on it with $n$ nonzero effects $E_r$ and distinct guesses attains $2/3$ exactly when

```math
E_r=10\,w_r\,(|\phi_r\rangle\langle\phi_r|)^{\otimes 3},\qquad w_r>0,\qquad
\sum_{r=1}^{n} w_r\,(|\phi_r\rangle\langle\phi_r|)^{\otimes 3}=\frac{1}{10}\,\Pi_{\mathrm{sym}} .
```

Here $\Pi_{\mathrm{sym}}$ is the projector onto $\mathrm{Sym}^3(\mathbb C^3)$. The condition says that the weighted rays form a projective 3-design in $\mathbb C^3$.

**Does a solution with $n=20$ distinct rays exist?** Prove that none exists, or give one. The weights may be unequal and no symmetry is assumed. Since 19 outcomes are impossible and 21 are possible (see below), the answer fixes the minimum number of outcomes: 20 or 21.

### Best known result

**Published lower bound.** Acín, Latorre and Pascual [1] (2000, Sec. 6) prove $n\ge18$ for three copies of a spin-1 system. They also show that 18 cannot be reached, so $n\ge19$. They leave the minimum undetermined.

**Published upper bound.** Bilyk et al. [2] (2022, Sec. 5.2.11) give a weighted projective 3-design with 21 rays in $\mathbb C^3$. It joins two standard qutrit measurements. Let $\omega=e^{2\pi i/3}$.

- Nine rays form a symmetric informationally complete set (SIC): the cyclic shifts of $(0,1,-\omega^k)/\sqrt2$ for $k=0,1,2$. Each has weight $2/45$.
- Twelve rays form four mutually unbiased bases: the standard basis and $(1,\omega^{a+b},\omega^{4a+2b})/\sqrt3$ for $`a,b\in\lbrace0,1,2\rbrace`$. Each has weight $1/20$.

An earlier numerical table [3] lists 22 for the same quantity, so numerical minima here need care.

**Lower bound $n\ge20$, derived for this proposal.** I found no published proof. The argument is short and needs independent review.

Write $`z_{rs}=\langle\phi_s|\phi_r\rangle`$. The polynomials of bidegree $(2,1)$ on the unit sphere of $\mathbb C^3$ form a space $V$ of dimension 18. Its reproducing kernel is $K=30z(|z|^2-2/5)$. Exactness of the design makes the matrix $`\sqrt{w_rw_s}\thinspace K(\phi_r,\phi_s)`$ a projection of rank 18. Suppose $n=19$. Then this projection equals $I-\xi\xi^\dagger$ for a unit vector $\xi$. Let $A$ be the set of rays with $\xi_r\ne0$.

1. Choose phases so that $`\xi_r>0`$ on $A$. For distinct rays in $A$, the number $`z_{rs}(|z_{rs}|^2-2/5)`$ is real and nonzero, so $z_{rs}$ is real. Hence $A$ lies in a real form $\mathbb R^3\subset\mathbb C^3$. Also $|A|\ge3$, because $`\sum_A\sqrt{w_r}\thinspace\xi_r\overline{f(\phi_r)}=0`$ for all $f\in V$, and one or two distinct rays admit no such relation.
2. Take a ray $\phi_s$ outside $A$. Then $w_s=1/18$ and every other $|z_{rs}|^2$ is 0 or $2/5$. The second-moment identity gives total weight $1/4$ to the rays orthogonal to $\phi_s$. Since $`w_r=(1-\xi_r^2)/18`$, the number of these rays minus their $\xi^2$ mass equals $9/2$. So their $\xi^2$ mass is exactly $1/2$.
3. Suppose $A$ spans $\mathbb C^3$ and $\phi_s$ is not real up to phase. Only one real ray is orthogonal to $\phi_s$. By step 2 it is some $a\in A$ with $\xi_a^2=1/2$. Two different such rays would exhaust $A$, against $|A|\ge3$. So all nonreal rays are orthogonal to the same $a$. Real rays satisfy $|\phi^T\phi|^2=1$. Therefore $`\sum_r w_r|\langle a|\phi_r\rangle|^2|\phi_r^T\phi_r|^2=\sum_r w_r|\langle a|\phi_r\rangle|^2=1/3`$. The design must give the Haar average $1/6$. This is a contradiction. If all rays are real, $`\sum_r w_r|\phi_r^T\phi_r|^2=1`$, but the Haar average is $1/2$.
4. Suppose $A$ spans a plane with unit normal $m$. Every ray outside $A$ is again orthogonal to one fixed $a\in A$: a ray along $m$ would be orthogonal to all of $A$, giving mass 1 instead of $1/2$. So $|\langle a|\phi\rangle|^2|\langle m|\phi\rangle|^2$ vanishes on every ray, although its Haar average is positive. This is a contradiction. A one-dimensional span would force $|A|=1$.

For $n=20$ the complementary projection has rank 2. Its entries need not have common phases, so step 1 fails.

**Numerical evidence only.** Least-squares searches with free rays and weights reached residual $10^{-30}$ at $n=21$. At $n=20$, 470 random starts gave a best squared residual of $0.0231$, reached repeatedly. This suggests that 21 is the minimum. It is not a proof.

### Why it matters

The number of outcomes is the size of the classical record needed for optimal estimation, and the question of its minimum goes back to [4] for qubits and [1] for higher spin. For two qutrit copies the minimum is known: the nine-outcome SIC [1]. Three copies is the first qutrit case where the general bound is not reached, so it tests whether joining the SIC and the unbiased bases is the most economical optimal design.

### How an answer can be checked

**Existence.** Submit 20 rays and 20 positive weights in an explicit number field. A program checks distinctness and the 100 complex moment identities

```math
\sum_{r} w_r\,\phi_r^{\alpha}\,\overline{\phi_r^{\beta}}=\delta_{\alpha\beta}\,\frac{\alpha!}{60},\qquad |\alpha|=|\beta|=3 .
```

These are 100 real equations. Twenty rays and weights, modulo $SU(3)$, have 92 real parameters. The system is overdetermined, so a small floating-point residual is not a certificate.

**Nonexistence.** Submit a proof, or a reproducible certificate that this polynomial system has no solution with positive weights. Exact sums-of-squares certificates and interval branch-and-bound with complete coverage are both suitable. A proof that covers only symmetric or equal-weight sets is a partial result.

The supplied `verify_proposal.py` checks the 21-outcome benchmark, the identities used for $n\ge20$, two smaller cases and negative controls, all in exact arithmetic. It also accepts candidates with entries in $\mathbb Q(\omega)$ and rational weights. Candidates in other fields and nonexistence proofs need separate review.

### Sources

1. A. Acín, J. I. Latorre and P. Pascual, [Optimal generalized quantum measurements for arbitrary spin systems](https://doi.org/10.1103/PhysRevA.61.022113), *Physical Review A* **61**, 022113 (2000). [arXiv:quant-ph/9904056](https://arxiv.org/abs/quant-ph/9904056). Section 6 gives the three-copy bound. The introduction says that cases beyond two copies "still need further ingenuity to get rigorous bounds".
2. D. Bilyk, A. Glazyrin, R. Matzke, J. Park and O. Vlasiuk, [Optimal measures for p-frame energies on spheres](https://doi.org/10.4171/rmi/1329), *Revista Matemática Iberoamericana* **38**, 1129–1160 (2022). [arXiv:1908.00885](https://arxiv.org/abs/1908.00885). Section 5.2.11 gives the 21 rays and weights.
3. D. Hughes and S. Waldron, [Spherical (t,t)-designs with a small number of vectors](https://doi.org/10.1016/j.laa.2020.08.010), *Linear Algebra and its Applications* **608**, 84–106 (2021). [Author preprint](https://www.math.auckland.ac.nz/~waldron/Preprints/Numerical-t-designs/numerical-t-designs.pdf), Table 2. The abstract says: "Little is known about the minimal number of vectors".
4. J. I. Latorre, P. Pascual and R. Tarrach, [Minimal optimal generalized quantum measurements](https://doi.org/10.1103/PhysRevLett.81.1351), *Physical Review Letters* **81**, 1351–1354 (1998). [arXiv:quant-ph/9803066](https://arxiv.org/abs/quant-ph/9803066).
5. Z. Cheng and D. Yu, [Positive cubature on S²: low-degree rigidity and uniform bounds](https://arxiv.org/abs/2609.40210), preprint (30 September 2026). Recent context: it settles the qubit analogue for seven and nine copies and describes the minimum for general degree as an open problem. It does not treat qutrits.

### Materials

Local draft package: `sources.md`, `duplicate_check.md`, `verify_proposal.py` and `verification_output.txt`. Nothing has been uploaded.

### Tools used

Claude (Anthropic) as an AI research agent, web and literature search, Crossref, OpenAlex, Semantic Scholar, GitHub issue search, Python 3 standard library for the exact checks, NumPy and SciPy for the exploratory search.

### AI trajectory

No public trajectory is attached yet. `sources.md` contains a preparation record. The exact checks can be repeated with `python3 -I verify_proposal.py`.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [x] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
