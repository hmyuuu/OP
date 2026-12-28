# Sources and open-status record

Checked on 28 December 2026 (UTC+8). Target: the bound $F(M)\le(4-2\sqrt2)F_{\mathrm{sep}}$ for four modes and all Gaussian measurements.

## 1. Peer-reviewed source that raises the question

Marina F. B. Cenni, Ludovico Lami, Antonio Acín, Mohammad Mehboudi, *Thermometry of Gaussian quantum systems using Gaussian measurements*, **Quantum 6, 743** (23 June 2022), [10.22331/q-2022-06-23-743](https://doi.org/10.22331/q-2022-06-23-743).

- Crossref: type `journal-article`, container *Quantum*, volume 6, page 743, date 2022-06-23. Title and all four authors match. The publisher page was opened and agrees.
- Text read: arXiv:2110.02098v4 (22 pages). The publisher page lists v3 as the published version and notes that v4 may differ.
- PDF p. 9, Sec. 3.2, Eq. (47): asks whether the joint optimum equals the local optimum for a product of modes. The authors prove it for identical covariance matrices. For the general case they “conjecture this is generally true, however, a rigorous proof is missing currently”.
- PDF p. 11, conclusion: proving Eq. (47) “remains an open question”.

This source motivates the problem. It does **not** state the constant $4-2\sqrt2$.

## 2. Second peer-reviewed source

Javier Navarro, Simon Morelli, Mikel Sanz, Mohammad Mehboudi, *On super additivity of Fisher information in fully Gaussian metrology*, **Quantum Science and Technology 11, 0450f4** (2026), [10.1088/2058-9565/aec629](https://doi.org/10.1088/2058-9565/aec629).

- Crossref: type `journal-article`, volume 11, issue 4, article 0450f4. Title and authors match.
- Text read: arXiv:2512.20534 (HTML). Result 1 proves additivity for identical copies when only one moment changes. Appendix B extends it to models with one common symplectic eigenvalue. Unequal widths are not covered.

## 3. Source that states the remaining gap (preprint)

Jiaxin Liu, Zuoxian Wang, Danyue Ma, *Gaussian Fisher Information Is Superadditive*, [arXiv:2610.02625](https://arxiv.org/abs/2610.02625), v1, 2 October 2026. Only v1 was listed when checked. Text read: arXiv HTML with supplement.

| Locator | Content used |
| --- | --- |
| Abstract, Eqs. (2)–(4) | Fisher information, separate optimum, Bell homodyne value. Equality fails for unequal thermal modes; the thermal gain peaks at 12.699 percent. |
| Sec. S6, Prop. 1 | Bell value is at most $4-2\sqrt2$ times the separate optimum for two modes. |
| Sec. S6, Prop. 2 | Two-mode passive networks with homodynes and no ancilla. |
| Sec. S6, Prop. 3 and corollary | Three-mode passive networks, including two modes with one vacuum ancilla. |
| Sec. S6, “N modes” | Numerical tests at three, four and five modes. Squeezed ancillas searched in eight three-mode cases only. |
| Sec. S6, after Eq. (S33) | “For $N'\ge4$, Proposition 1 rests on one algebraic lemma”. |

The gap stated in [3] concerns passive networks, vacuum ancillas and homodyne detection. The proposal allows **all** Gaussian $M$. This is a stronger question, and the proposal says so by listing the passive case as a partial result.

## 4. Later and adjacent work

| Work | Why it does not settle the problem |
| --- | --- |
| [Lean refutation of Eq. (47)](https://github.com/the-omega-institute/trureturing/pull/12624), merged 4 October 2026 | One two-mode witness against equality. No upper bound. The script reproduces its two exact values, 153/400 and 1493661/3857296. |
| Zixuan He, [10.5281/zenodo.25033213](https://doi.org/10.5281/zenodo.25033213), December 2026 | Exact optimum over all Gaussian measurements for one fixed thermal pair. The abstract says other choices are not classified. The script reproduces the value 1089/2704. |
| [arXiv:2611.39052](https://arxiv.org/abs/2611.39052) | Worst-direction efficiency relative to quantum Fisher information. A different figure of merit. |
| [arXiv:2610.38671](https://arxiv.org/abs/2610.38671) | Homodyne against heterodyne near Gaussian states. |
| [10.5281/zenodo.23837733](https://doi.org/10.5281/zenodo.23837733) | Identical copies of pure single-mode families. |
| [10.5281/zenodo.25035790](https://doi.org/10.5281/zenodo.25035790), [10.5281/zenodo.25030578](https://doi.org/10.5281/zenodo.25030578) | Passive multiparameter sensing; energy-limited detectors. |

The last five rows were read **as abstracts or project summaries only**. Zenodo refused automated page requests, so its abstracts came from the DataCite registry.

**Assessment.** I found no proof or counterexample for four modes. The field is moving quickly: several related records appeared in December 2026. Repeat the search just before posting.

## 5. Short derivations used in the proposal

**Separate optimum.** For one mode, a pure measurement is $\mathrm{diag}(r,1/r)$ up to rotation. Put $D=\nu^2+1+\nu(r+1/r)$. Then

```math
\frac12\left[\frac1{(\nu+r)^2}+\frac1{(\nu+1/r)^2}\right]
=\frac12\left[\frac1{\nu^2}+\frac{\alpha}{D}+\frac{\beta}{D^2}\right],\qquad
\alpha=-\frac{2}{\nu^2},\quad \beta=\frac{(\nu^2-1)^2}{\nu^2}\ge0 .
```

This is convex in $1/D$. Its maximum is at an end, $r=1$ or $r\to\infty$. These ends give $1/(\nu+1)^2$ and $1/(2\nu^2)$. Mode-by-mode Fisher informations add.

**Pure measurements suffice.** Every allowed $M$ equals a pure one plus a positive semidefinite matrix. The extra part is parameter-independent Gaussian noise on the outcome. Processing data cannot raise Fisher information.

**Elimination of the responses.** $D$ is a multiple of the identity on each mode, so $F=\frac12\sum_{ij}\mu_i\mu_j\lVert W_{ij}\rVert_{\mathrm F}^2$.

**Benchmark.** With $\nu_c=1+\sqrt2$, $\nu=(1,\nu_c)$ and $\mu=(1,\nu_c^2)$: $F_{\mathrm{Bell}}=((1+\nu_c^2)/(1+\nu_c))^2=4$ and $F_{\mathrm{sep}}=(1+\nu_c^2)/2=2+\sqrt2$.

**Edge case.** A smooth physical family that touches $\nu_i=1$ has $\mu_i=0$ there. The benchmark is therefore a limit of physical families with $\nu_1\to1$. The matrix inequality is stated on the closed set, which does not change its truth.

## 6. Floating-point search (exploration only)

For fixed widths and $M$, the best response vector is the top eigenvector of $\Gamma^{1/2}K\Gamma^{1/2}$. I maximised this eigenvalue with BFGS over all pure $M$ (20 real parameters at four modes), from random starts, one thread per process.

| Modes | Widths | Local runs | Largest ratio | Minus ceiling |
| --- | --- | ---: | ---: | ---: |
| 2 | free | 229 | 1.171539 | -3.4e-5 |
| 3 | free | 112 | 1.171253 | -3.2e-4 |
| 4 | free | 67 | 1.171341 | -2.3e-4 |
| 4 | $(\nu_c,\nu_c,1,1)$ | 64 | 1.171490 | -8.3e-5 |
| 4 | $(\nu_c,\nu_c,\nu_c,1)$ | 66 | 1.171472 | -1.0e-4 |
| 4 | $(\nu_c,1,1,1)$ | 66 | 1.171515 | -5.8e-5 |
| 4 | $(\nu_c,1.5,1.5,1)$ | 57 | 1.171525 | -4.8e-5 |
| 5 | free | 46 | 1.171136 | -4.4e-4 |

The search did not converge to the ceiling exactly, because the supremum needs infinite squeezing. It is not part of `verify_proposal.py` and proves nothing.

## 7. Preparation record

1. Read the brief, the project rules and the live issue form.
2. First candidate, **dropped**: whether spins 4 and 9/2 have a two-dimensional second-order anticoherent subspace (from [10.1103/PhysRevA.111.022435](https://doi.org/10.1103/PhysRevA.111.022435)). The abstract of [10.5281/zenodo.25147678](https://doi.org/10.5281/zenodo.25147678) states a proof that neither exists.
3. Second candidate, **dropped**: the yes/no conjecture Eq. (47) of [1]. It is false.
4. Third candidate, **dropped**: the largest two-mode thermal gain. Reference [3] answers it for Bell homodyne.
5. Selected the four-mode ceiling, because [3] states that the case is unproved.
6. Wrote the exact script, fixed one wrongly chosen control constant, and tested it with three deliberate code mutations. All three made the run fail. Candidate mode was tested on one valid and four invalid files.
7. Nothing was posted online.
