# [Challenge] PC-90531 has a pre-proposal counterexample to full-rank MI–NH gap persistence

### Problem

PC-90531

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-090531/) says “Open: no solution is known.” Its **Best known result** discusses block symmetry, SLD persistence, qubit exactness and numerical evidence. It misses a public counterexample to the very implication asked about, already available on **13 December 2026**, before both [proposal #3778](https://github.com/OpenRSI-Foundation/physics-commons/issues/3778) on 19 December and the card’s 21 December literature check.

Jinfu Gu’s Theorem 1 gives a faithful eight-dimensional model with two independent tangents, the same positive cost at both copy counts, a strict one-copy MI–NH gap and equality at two copies. The paper is an unrefereed public preprint. Its counterexample can be checked independently below.

The verification report nested under [#5344](https://github.com/OpenRSI-Foundation/physics-commons/issues/5344) already identifies Gu as earlier work. The omission is specifically in the card’s literature record and open-status claim. The later six-level example in #5344 is distinct. Please preserve its credit and that of [#4722](https://github.com/OpenRSI-Foundation/physics-commons/issues/4722). Neither later submission is needed to establish the error at the check date.

**Proposed fix.** Add Gu’s first edition to Sources. Replace the open-status sentence and lead the best-known record with the following text.

> The implication is false. Gu (public preprint, 13 December 2026, Theorem 1) gives a two-parameter model at I₈/8 with a fixed positive cost, strict MI > NH at one copy and MI = NH at two copies, using total locally unbiased costs. The counterexample predates the 21 December literature check. See also the later six-level construction in #5344 and the restricted persistence results in #4722.

After verification, mark the universal question resolved in the negative and remove the claim of literature-confirmed openness. Keep the question itself and its normalization unchanged.

### Evidence and references

- [First-edition PDF](https://raw.githubusercontent.com/gjf-web/Jinfu-Gu-Research/b7acd73c39a88a6e9182a329470eae20f53c1aa6/papers/two-copy-estimation.pdf), Jinfu Gu, *A full-rank model that attains the Nagaoka–Hayashi bound only after a second copy becomes available*, 13 December 2026. Page 1, §1 reads “We give a negative answer for MI versus NH.” Page 2, immediately after Theorem 1 reads “These are total locally unbiased costs without multiplying by 𝑀.” The [publication commit](https://github.com/gjf-web/Jinfu-Gu-Research/commit/b7acd73c39a88a6e9182a329470eae20f53c1aa6) contains the dated landing page, PDF and matching checksum.
- [Conlon et al., arXiv:2208.07386v4](https://arxiv.org/pdf/2208.07386v4#page=18), 24 November 2026, p. 18, Table II, MI row and NH column, says “S ≻ 0 remains open”. That earlier entry distinguishes the question from the SLD and Holevo comparisons. [Conlon et al., arXiv:2008.02612v2](https://arxiv.org/pdf/2008.02612v2#page=3), 15 July 2021, p. 3, Eq. (5), gives the block constraint.
- [Card data](https://openrsi.foundation/openrsi-physics/data/commons/p/4526.json), entry `PC-090531`, checked 2026-12-21. Compare `status`, `best_known` and `sources` with the later verification report. [Acceptance of the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3778#issuecomment-7912592619) was on 21 December 2026.

**Counterexample.** Use zero-based matrix units. Put

```math
T=\sqrt3 E_{01}+2E_{12}+\sqrt3 E_{23},\quad
A_1=(T+T^*)/2,\quad A_2=(T-T^*)/(2i),
```

```math
S_\theta=\frac{I_4+\theta_1 A_1+\theta_2 A_2}{4}
\otimes\frac{I_2+\theta_2\mathrm{diag}(1,-1)/10}{2}.
```

At zero the state is $I_8/8$. Both factors have trace one. For $|\theta_i|\le 1/10$ the quantum perturbation inside the numerator has operator norm at most $`2\sqrt5/10<1`$ by the Hilbert–Schmidt bound. The classical perturbation has norm at most $1/100$. The normalized trace Gram matrix of the scores $8D_i$ is $\mathrm{diag}(5/4,63/50)$, so the tangents are independent. Define

```math
\delta=1/100,\quad J=\mathrm{diag}(0,\delta),\quad
f=(2+\sqrt3)/4,\quad
g=151/120+(\sqrt6+\sqrt{30})/10,\quad W=(gI_2+2J)^2.
```

For this single positive definite cost the conclusion is

```math
C_{\rm MI}^{(1)}>C_{\rm NH}^{(1)},\qquad
C_{\rm MI}^{(2)}=C_{\rm NH}^{(2)}=2g+2\delta.
```

Run `python3 verify_challenge.py` in the accompanying materials. The script checks the finite identities and inequalities exactly, including three negative controls. The following argument explains why these checks cover arbitrary POVMs.

<details>
<summary>Independent check of Gu’s certificate, pp. 2–5</summary>

**Support and unbiasedness.** For the nominal state and its derivatives write $`H_{ij}=\mathrm{Tr}(D_j X_i)`$ and $`V_{ij}=\mathrm{Tr}(\rho L_{ij})`$. In either class let $h(U)$ be the supremum of $2\langle U,H\rangle_F-\mathrm{tr}V$ with the mean and response constraints temporarily removed. Actual measurements give first and second moments in the NH cone by positivity of the augmented moment matrix. Completing the square in each output gives $`h_{\rm MI}(U)=\max_F\mathrm{tr}(U^T U F)`$ for classical Fisher matrices $F$, using outputs $U$ times the score.

A rank-one refinement increases Fisher information in PSD order. At a faithful state the refined Fisher set is compact and convex. It is a slice and projection of the convex hull of pairs consisting of a pure state and its score outer product, with mean state fixed to $\rho$. Indeed, a rank-one effect $E_a$ gives an ensemble member via $`\rho^{1/2}E_a\rho^{1/2}=p_a|\psi_a\rangle\langle\psi_a|`$, and the map is invertible. The score components are expectations of $\rho^{-1/2}D_j\rho^{-1/2}$. Thus finite ensembles suffice. Independent tangents give a positive Fisher matrix. The score estimator and classical covariance inequality give $`C_{\rm MI}=\min_F\mathrm{tr}(WF^{-1})`$, diverging at singularity. Strict convexity gives a unique minimizing matrix $`F_*`$. Differentiation along feasible segments shows that it maximizes support for $`U=B F_*^{-1}`$, where $B=\sqrt W$. Here $`h_{\rm MI}(U)=C_{\rm MI}`$.

Scaling unbiased outputs by $B$ sets their response to $B$ and cost to $\mathrm{tr}V$. Equality of supports gives equality of costs since $`2\langle U,B\rangle_F=2C_{\rm MI}`$. For a strictly larger NH support take an improving point $(H',V')$ and mix it with the scaled score estimator, with small weight $t$ on that point. Center and multiply by $`B[B+t(H'-B)]^{-1}`$. These operations preserve the NH cone by congruence and restore response $B$. Centering changes the second moment only at order $t^2$. The scaled score second moment is $`BF_*^{-1}B`$. The derivative of the corrected cost at zero is

```math
\mathrm{tr}(V'-BF_*^{-1}B)-2\langle U,H'-B\rangle_F<0.
```

Undoing the scaling gives strict improvement with the required unbiasedness.

**Quantum blocks.** Compression of the augmented matrix or the effects to common invariant blocks preserves the objective. Direct sums give the converse. Reading the independent classical bits adds $MJ$ to the Fisher matrix of an averaged quantum measurement. In either support problem translating outputs by $U$ times the bit score adds $M\mathrm{tr}(U^TUJ)$, so strict support gaps persist.

For a maximally mixed quantum block of dimension $d$ and diagonal $U$, let $`T_U=U_{11}A_1+iU_{22}A_2`$ with $`A_j=dD_j`$ on the normalized block. Set $`X=X_1+iX_2`$ and $`Y=L_{11}+L_{22}`$. The NH objective times $d$ is $`2\Re\mathrm{tr}(T_U^*X)-\mathrm{tr}Y`$, with $`Y\succeq XX^*,X^*X`$. These two inequalities suffice. In the $(1,\pm i)$ basis the off-diagonal slack vanishes on choosing $`L_{11}-L_{22}+2iL_{12}=X^2`$ by Hermitian real and imaginary parts. This keeps $`L_{12}=L_{21}=L_{12}^*`$.

A diagonal $P=\mathrm{diag}(p_j)$ in $[0,I]$ certifies optimality if

```math
T_U=PX+X(I-P),\qquad P(Y-XX^*)=(I-P)(Y-X^*X)=0.
```

Indeed, lower bound a competitor’s trace by weighting the two inequalities with $P,I-P$. Completing squares subtracts $`\sum_{ij}(1+p_i-p_j)|X'_{ij}-X_{ij}|^2`$ from the certified value $\mathrm{tr}Y$. Equality also requires both complementary products to vanish.

**Isotropic contact.** For $U=I$, one spin has $n=3$ and the two-spin sum decomposes into $n=0,2,4,6$ by angular momentum addition, with $n$ twice the spin. The upper ladder entries are $t_j=\sqrt{(j+1)(n-j)}$. The zero-spin block contributes zero. In order $n=2,3,4,6$ use radii

```math
2\sqrt2/3,\quad(1+\sqrt3)/2,\quad(4+2\sqrt6)/5,\quad(2\sqrt{10}+4\sqrt3)/5.
```

Set the upper shift entries $`x_j=r_n`$, except the outer two at $n=6$ equal $\sqrt6$. Take $`Y_{jj}=\max(x_{j-1}^2,x_j^2)`$ with missing entries zero and no off-diagonals. Start $p_0=1$ and set $`p_{j+1}=1+p_j-t_j/x_j`$. The script checks primal and dual conditions.

For $\phi=2\pi k/(n+1)$, $0\le k\le n$, use effects $`uu^*/(n+1)`$ with $`u_j=v_j e^{ij\phi}`$, $v_j=1$ except the two endpoints for $n=6$ where $`v_j=\sqrt6/r_6`$. Complete with diagonal residual effects. Fourier orthogonality gives completeness and isotropic Fisher information. The checked identity $`\sum_j t_jv_jv_{j+1}=r_n\|v\|^2`$ gives score $r_n e^{i\phi}$ and the residual scores vanish. The raw score sum equals $\mathrm{tr}Y$. Dividing the trace sums by $2\cdot4$ and $2\cdot16$ gives $f$ and $g$ per coordinate. Thus at two copies $F_2=gI+2J=B$, and support at $U=I$ proves both costs equal $\mathrm{tr}B$.

At one copy the quantum trace maximizer is uniquely $fI$. For a rank-one attaining atom $\psi$ with complex output $z$, the two nonnegative residuals are $`\|P^{1/2}(z-X)\psi\|^2`$ and $`\|(I-P)^{1/2}(\bar z-X^*)\psi\|^2`$. Their weighted sum is the support deficit. The interior multipliers are strictly between zero and one. Vanishing gives $`z\psi_j=r_3\psi_{j+1}`$ and $`\bar z\psi_{j+1}=r_3\psi_j`$ on every edge. Each nonzero atom is a phase vector. Completeness at entry $(0,2)$ kills the second harmonic, forcing isotropy.

**One-copy direction.** Complex conjugation and a bit flip reflect parameter two, so uniqueness forces $`F_*=\mathrm{diag}(b_1,b_2+\delta)`$ with quantum part $`\mathrm{diag}(b_1,b_2)`$. Let $`k_i=U_{ii}^2`$. A quarter spin rotation swaps the quantum entries. If $`k_1<k_2`$, comparison with the swap forces $`b_1\le b_2`$, the trace bound gives $b_1\le f$, and comparison with $fI$ gives $b_2\ge f$. For equal weights trace uniqueness gives both equal to $f$. Both cases contradict

```math
\sqrt{k_1/k_2}=\frac{g(b_2+\delta)}{(g+2\delta)b_1}\ge R_0=\frac{g(f+\delta)}{(g+2\delta)f}>1.
```

Hence $`k_1>k_2`$. The reversed comparison gives $b_1\ge f$, $b_2\le f$, so the ratio of the positive entries of $U$ is in $(1,R_0]$, with $`R_0<1+2\delta`$. Up to a common scale, $`T_U=T+\eta T^*`$ with $`0<\eta=(U_{11}-U_{22})/(U_{11}+U_{22})<\delta`$. Common rescaling multiplies both supports by the same positive square.

**Strict obstruction.** Put $x=\sqrt3/(1+p)$, $y=\eta\sqrt3/(1-p)$, $z=1/(1-p)$, $w=\eta/p$, $a=xw/y-z$. Choose $p\in(1/4,3/10)$ with $q=x^2-z^2+w^2-y^2=0$. The endpoint signs are opposite throughout the interval of $\eta$, since each endpoint expression is affine in $\eta^2$. Take

```math
X=\begin{pmatrix}0&x&0&0\\y&0&z&0\\0&w&0&x\\a&0&y&0\end{pmatrix},\qquad P=\mathrm{diag}(1,1-p,p,0).
```

For $\lambda=x^2-y^2-a^2$, the corner $`a=(1-3p)/[p(1-p)(1+p)]`$ decreases from $16/15$ on the bracket. Hence $`\lambda\ge 300/169-3/4900-256/225>0`$. The script verifies stationarity and $`XX^*-X^*X=\mathrm{diag}(\lambda,-q,q,-\lambda)`$. After clearing denominators these are polynomial identities of bidegree at most $(4,2)$, so the exact $5\times3$ grid suffices. Use $`Y=XX^*+\lambda E_{33}=X^*X+\lambda E_{00}`$. The square weights fix every maximizing entry except $(3,0)$. Complementarity forces the two slacks onto the last and first coordinates. The $(2,0)$ entry of the commutator forces $xw=y(z+X'_{30})$, fixing that last entry too.

If a POVM attained this support, its finite score outcomes would give a normal dilation $`N=\left(\begin{smallmatrix}X&C\\D&L\end{smallmatrix}\right)`$ by compressing the diagonal outcome operator with the isometry of stacked square-root effects. Both $`NN^*`$ and $`N^*N`$ compress to $Y$. Thus $C=\sqrt\lambda |3\rangle\langle v|$ and $D=\sqrt\lambda |u\rangle\langle0|$ for unit vectors $u,v$. Project the upper-right normality equation onto rows 1 and 2. It requires $y|1\rangle\langle u|=y|2\rangle\langle v|$, impossible since $`y>0`$. Compactness makes the gap strict. The support argument gives the asserted one-copy cost inequality.

</details>

**Non-sensitivity check.** All evidence is public. The counterexample is already in the cited preprint. This expert-review card has no machine checker. No hidden test, private answer key or unpublished solution is disclosed.

### Exploit submission

Not applicable.

### Affected submission

None. This concerns the literature record at intake.

### AI trajectory

`log.md` contains a condensed audit trail. A full redacted session export is pending.

### Contributors

Huai-Ming Yu | Independent researcher | | | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
