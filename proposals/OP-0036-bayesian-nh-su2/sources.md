# Sources and verification notes

Checked on 2026-12-28 (Asia/Taipei). The proposed question isolates the **fixed Bell** series in Figure 2 of [1]. The authors also optimized probes in that paper. Their two series have different numerical residuals.

## 1. Published numerical study and open status

Leo Bia and Christos N. Gagatsos, “Saturating the Bayesian Nagaoka-Hayashi bound within numerical precision for the depolarization SU(2) rotation channel,” *Physical Review A* **114** (5), 052401 (2 November 2026). [Published DOI 10.1103/p7vp-vyxf](https://doi.org/10.1103/p7vp-vyxf) · [APS article](https://journals.aps.org/pra/abstract/10.1103/p7vp-vyxf) · [Crossref record](https://api.crossref.org/works/10.1103/p7vp-vyxf) · [arXiv:2607.15398v2](https://arxiv.org/abs/2607.15398v2).

The DOI resolved to APS. The title, author pair, volume, issue, article number and publication date agree with the journal and Crossref records. This peer-reviewed journal article is the primary source. Page locators below refer to the [opened eight-page author PDF](https://arxiv.org/pdf/2607.15398v2), revised 5 November 2026.

| PDF page | Location | What it establishes |
|---|---|---|
| 2–3 | Eqs. (2)–(4), (7)–(9) | Weighted quadratic risk, the prior moments and the fixed-probe relaxation. The order in Eq. (9) is SLD, NH, physical optimum, prior. |
| 4 | Eqs. (15)–(18) | Rotation with generator $\theta\cdot\sigma$ without a half-angle, a volume prior with equal weights, and a Choi matrix of trace two. Divide that matrix by two for one actual Bell-pair output. |
| 5 | Eq. (29), Sec. VI opening | The Schur matrix has an identity corner. The experiment takes $R=\pi/4$. The Bell input marginal is fixed at $I/2^k$. |
| 6 | Sec. VI, paragraph on Fig. 2 | At $k=2$, $\lambda=0.5$, the text reports “$9.6\times10^{-6}$ for the Bell probe” on the 21-point estimate grid. The corresponding optimized-probe difference is $6.6\times10^{-6}$. The sweep used 106 grid sizes between 5 and 200. |
| 6 | Same paragraph after the refinement tests | The authors write “we do not prove attainment.” On tested grids of size at least 170 they report discrepancies below $10^{-6}$. These are numerical observations with discretization and solver error. |
| 7 | Fig. 2 caption and Sec. VII | Open circles denote the fixed Bell series. The discussion identifies this family as a test case for NH attainability. |

The precise question in the draft selects one instance already tested in [1]. It does not attribute a theorem or a separately numbered conjecture to the authors. A general proof for arbitrary $k$, optimization over inputs and sequential protocols are outside its scope.

## 2. Published Bayesian bound

Jun Suzuki, “Bayesian Nagaoka-Hayashi Bound for Multiparameter Quantum-State Estimation Problem,” *IEICE Transactions on Fundamentals of Electronics, Communications and Computer Sciences* **E107.A** (3), 510–518 (1 March 2024). [Published DOI 10.1587/transfun.2023TAP0014](https://doi.org/10.1587/transfun.2023TAP0014) · [J-STAGE article](https://www.jstage.jst.go.jp/article/transfun/E107.A/3/E107.A_2023TAP0014/_article/-char/en) · [Crossref record](https://api.crossref.org/works/10.1587/transfun.2023TAP0014) · [arXiv:2302.14223v2](https://arxiv.org/abs/2302.14223v2).

The DOI resolved to J-STAGE. Its citation metadata and Crossref agree on the issue and pages. Crossref normalizes the DOI suffix to lowercase. The issue date is used here. In the [opened author PDF](https://arxiv.org/pdf/2302.14223v2), p. 4, Lemmas 2–3 and Theorem 4, Eq. (16), impose Hermitian $X_j$, Hermitian symmetric blocks $`L_{jk}=L_{kj}`$ and $L\succeq XX^\dagger$. Page 5, Proposition 5, states “The Bayesian Nagaoka-Hayashi bound is semidefinite programming.” The conclusion on p. 7 calls for analysis of achievability. With constant $W=I_3/3$ the linear terms reduce to those in the draft.

## 3. Follow-up check, 2024–2026

The following are scope checks. The two journal articles above supply the mathematical problem and bound.

- **2024.** Jianchao Zhang and Jun Suzuki, [Bayesian Logarithmic Derivative Type Lower Bounds for Quantum Estimation](https://arxiv.org/abs/2405.10525), derive further lower bounds on Bayesian NH. A lower estimate for NH does not construct a realizing measurement. Jesús Rubio, [First-principles construction of symmetry-informed quantum metrologies](https://doi.org/10.1103/PhysRevA.110.L030401), treats symmetry-informed scalar estimation. Here all three components enter one joint decision.
- **2025–2026.** Francesco Albarelli, Dominic Branford and Jesús Rubio, [Measurement incompatibility in Bayesian multiparameter quantum estimation](https://doi.org/10.22331/q-2026-08-13-2192), *Quantum* **10**, 2192 (2026), [first posted in 2025](https://arxiv.org/abs/2511.16645). They bound the penalty relative to individual estimation. A factor-of-two bound leaves the equality with NH undecided.
- **2026.** Ke-Han Zhao, Koichi Yamagata and Jun Suzuki, [Bayesian Gill-Massar Bound](https://arxiv.org/abs/2607.07031), establish attainability for qubit **state** models. The measured state here has dimension 16 even though the channel acts on a qubit. Jianchao Zhang, Koichi Yamagata and Jun Suzuki, [Bayesian Monotone Metrics for Multiparameter Quantum Estimation](https://arxiv.org/abs/2607.01685), compare families of lower bounds.
- **Direct citation.** Francesco Albarelli, Stefano Chessa and Jesús Rubio, [Measurement incompatibility in Bayesian quantum estimation beyond quadratic loss](https://arxiv.org/abs/2610.28070), [PDF p. 7, ref. 31](https://arxiv.org/pdf/2610.28070#page=7), cite [1] by its arXiv ID. Their result bounds incompatibility for additional losses. It gives neither the equality certificate nor a strict separation for the fixed probe.
- **Adverse evidence checked.** Qihang Wang, [Bayesian Weak Commutativity Does Not Guarantee Attainability of the Nagaoka–Hayashi Bound](https://zenodo.org/records/23489570) (20 October 2026, unrefereed repository record). This reported counterexample uses four discrete preparations, two parameters and a four-level state. It cautions against inferring tightness from symmetry alone. Its ensemble differs from the continuous three-parameter, two-Bell model. It is included only to check for a possible prior refutation.

### Search coverage and limits

Searched by full title, DOI, arXiv ID and combinations including `"Bayesian Nagaoka-Hayashi" attainment tight Suzuki 2026 gap "Bell" -Bia`, `"Bayesian" "Nagaoka–Hayashi" tightness estimation bound attainment proof counterexample 2025 2026 SU(2) noise` and `"Bayesian Nagaoka-Hayashi" gap "Bayesian" estimation "attainability" after:2026-11-01 before:2026-12-29`. Full-text literature queries included `"2607.15398" "Gagatsos"` and `"Saturating the Bayesian Nagaoka-Hayashi" Bia`. The citation lists for [1] and [2] were checked through [Semantic Scholar for Bia and Gagatsos](https://api.semanticscholar.org/graph/v1/paper/DOI:10.1103/p7vp-vyxf?fields=title,citations.title,citations.externalIds) and [Semantic Scholar for Suzuki](https://api.semanticscholar.org/graph/v1/paper/DOI:10.1587/transfun.2023TAP0014?fields=title,citations.title,citations.externalIds), which returned 1 and 12 entries respectively. The [Quantum paper's citing list](https://quantum-journal.org/papers/q-2026-08-13-2192/) provided another cross-check.

The [OpenAlex record for the primary article](https://api.openalex.org/works/W7169783671) counted two citations. Its citing-list endpoint was rate-limited, so the second entry could not be identified from that count. Crossref and OpenCitations returned zero for the primary DOI. Counts vary by indexing coverage. **No proof or refutation of this exact case was found** in the sources checked. The search reflects the records accessible on the date above.

## 4. Independent checks in the accompanying program

The following derivations support the checker. They are not numerical results attributed to [1].

In the orthonormal basis $e_0=|\Phi\rangle$, $`e_j=(I\otimes(-i\sigma_j))|\Phi\rangle`$ for $1\le j\le3$, let $`v=(\cos r,\sin r\,n)`$, with $`r=\|\theta\|`$ and $n=\theta/r$ away from the origin. Each output is $\tau=I_4/8+vv^\mathsf{T}/2$ and $\rho=\tau\otimes\tau$. Its mean swap expectation is $\mathrm{Tr}(\tau^2)=7/16$. Averaging the two independently would change this number.

With radial density $3r^2/R^3$ define $C_m=\mathbb E\cos(mr)$ and $`S_m=\mathbb E[r\sin(mr)]`$. Integration by parts at $R=\pi/4$ gives

```math
C_2=\frac{3}{2R}-\frac{3}{4R^3},\quad
C_4=-\frac{3}{8R^2},\quad
S_2=\frac32 C_2,\quad S_4=\frac34(1+C_4).
```

For example, $`\mathbb E[\cos^2 r\sin^2 r]=(1-C_4)/8`$ and $`\mathbb E[r\cos^3 r\sin r]=S_2/4+S_4/8`$. Odd angular moments vanish. The nonzero angular averages are $\mathbb E n_i^2=1/3$, $\mathbb E n_i^4=1/5$ and $`\mathbb E n_i^2 n_j^2=1/15`$ for $i\ne j$. Consequently $A,B_i$ depend affinely on just $`C_2,C_4`$.

The checker encloses $R$ using Machin's formula and alternating-series remainders. It checks the four corners of an outward-rounded rational rectangle for $`C_2,C_4`$ and encloses $R^2/5$ separately. All operations use integers or fractions.

- For a lower bound, $`L_{ii}\succeq X_i^2`$ and $A\succ0$ reduce the separate minima to the symmetric logarithmic derivative (SLD) equations $`AH_i+H_iA=2B_i`$. Completing the square gives a risk shift $`-\sum_i\mathrm{Tr}(B_i H_i)/3`$. The minimum of affine functionals is concave in the moments, so its lowest corner value bounds the shift below throughout the rectangle.
- For an upper bound, on each pair measure the four orthonormal vectors $(1,x,y,xy)/2$ with $x,y=\pm1$ in the phased basis. Fix the 16 estimates using the posterior-mean formula evaluated at the rectangle center. The program checks that each estimate belongs to the ball. This fixed strategy has affine risk shift, bounded above by its largest corner value. Its projectors give $`L_{ij}=X_iX_j`$ and a vanishing Schur complement.
- At full depolarization the first moments vanish, so zero estimates and zero relaxed blocks attain the prior risk. Three negative controls detect wrong normalization, independent prior averaging in $A$ and a negative Schur diagonal.

The interval in `verification_output.txt` is an outer benchmark. The lower endpoint uses SLD and the upper endpoint uses a specific physical strategy. The code does not reproduce the grid optimization in [1] or infer an NH gap.

## AI trajectory

Codex read the brief, compared the current GitHub form, screened published metrology questions and selected the fixed-probe data in Figure 2. It verified the DOI records, read the author PDFs, checked related work and searched both catalogs and open and closed issues. It translated the experiment to normalized output states, derived rational moment checks, ran the standalone Python script and prepared the local draft. No issue was submitted. The consent boxes are reserved for the proposer.
