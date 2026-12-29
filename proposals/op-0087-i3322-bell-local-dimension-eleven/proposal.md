# [New problem] Can local dimension eleven beat 1/4 in the I3322 Bell test?

### Field

Quantum foundations · Bell nonlocality · device-independent dimension witnesses

### Statement

Alice and Bob each choose one of three binary measurements, without communication. They share any density operator $\rho$ on $\mathbb C^{11}\otimes\mathbb C^{11}$. For $x,y\in\{1,2,3\}$, let $0\le A_x,B_y\le I$ be the local effects for outcome 1. The other effects are their complements. Write $p_{xy}=\operatorname{Tr}[\rho(A_x\otimes B_y)]$, $a_x=\operatorname{Tr}[\rho(A_x\otimes I)]$ and $b_y=\operatorname{Tr}[\rho(I\otimes B_y)]$. Use the normalization with local bound zero,

$$
I_{3322}=-a_2-b_1-2b_2+p_{11}+p_{12}+p_{21}+p_{22}
-p_{13}+p_{23}-p_{31}+p_{32}.
$$

**Is there a strategy with $I_{3322}>1/4$?**

Smaller spaces embed by padding. Complex matrices, arbitrary binary POVMs and shared randomness are allowed. There is no postselection. Write $\beta_d$ for the maximum with both local dimensions at most $d$. A negative answer means $\beta_{11}=1/4$ and makes twelve the first local dimension that beats the qubit value. A positive answer needs only one example.

### Best known result

Pál and Vértesi [1] reported in 2010 that their numerical search first beat $1/4$ at $12\times12$. Pauwels [2] separated the unrestricted supremum from fixed-dimension thresholds. Falconi [3], in the 28 December 2026 revision, proves $\beta_6=1/4$ and gives a rational twelve-dimensional strategy above $0.25006$. The first crossing is therefore between 7 and 12 inclusive. The same preprint bounds aligned open chains of length at most eleven by $0.2499$. Its proof leaves cycles and states without that alignment outside the chain argument.

For the specific maximum asked about here, the accompanying exact checks give

$$
\frac14\ \le\ \beta_{11}\ \le\ \frac{62719}{250000}=0.250876.
$$

The lower endpoint comes from a maximally entangled pair of qubits. The upper endpoint follows from a dimension-independent inequality proved in the supporting notes. Neither endpoint test decides strict improvement.

### Why it matters

If the answer is negative, any score above $1/4$ certifies Schmidt number at least twelve from six binary measurements, and the twelve-dimensional example makes this sharp [2, 3]. A positive answer would reveal a way to beat the qubit value outside the short open chains that motivated the dimension-twelve threshold [1, 3].

### How an answer can be checked

**Yes.** Submit a nonzero amplitude matrix and six projectors of size at most eleven, or an equally rigorous state and effect certificate. Check the dimensions, positivity and normalization, then evaluate the displayed expression with an exact strictly positive margin over $1/4$. The accompanying Python checker accepts complex entries in $\mathbb Q(i,\sqrt3)$ for the pure-state, projector format.

**No.** Prove that the Bell operator formed from the displayed coefficients is bounded above by $I/4$ for every choice of six projectors on the stated local spaces. The score is affine in each effect separately, so projectors suffice. A top eigenvector attains the best score for fixed projectors. A computer-assisted proof must justify all reductions, cover all parameter cases including degeneracies, and provide exact or outward-rounded certificates. Independent review must check the analytic coverage. A search over chain strategies or a rounded optimum of $0.250000$ cannot exclude a strict improvement.

### Sources

1. K. F. Pál and T. Vértesi, *Maximal violation of a bipartite three-setting, two-outcome Bell inequality using infinite-dimensional quantum systems*, Phys. Rev. A **82**, 022116 (26 August 2010). [Journal DOI](https://doi.org/10.1103/PhysRevA.82.022116) · [Author text, §§III and V](https://arxiv.org/pdf/1006.3032).
2. J. Pauwels, *The quantum supremum of the $I_{3322}$ Bell inequality is not attained in finite dimension*, 30 August 2026. [Preprint, §VI on exact thresholds](https://arxiv.org/pdf/2608.29734).
3. M. Falconi, *The maximum of the $I_{3322}$ Bell inequality up to local dimension six is $1/4$*, 28 December 2026. [Preprint v2 and ancillary certificates](https://arxiv.org/abs/2612.40716v2) · [Full text, Theorems 10 and 18 and §11](https://arxiv.org/pdf/2612.40716v2).

### Materials

Local draft package with sources.md, duplicate_check.md, verify_proposal.py and verification_output.txt. No public upload.

### Tools used

OpenAI Codex, public web and arXiv search, GitHub search and Python 3. The verifier uses only the standard library.

### AI trajectory

See the redacted work record in sources.md. No raw session transcript is included.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [x] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
