# Review of PC-90437, submission #4109

**Verdict — Found a gap or error.** The main upper bound survives review. At half a bit on each input the bound is **0.811278124459… bits**, closing **75.488750216…%** of the gap from 1 to 0.75. The sharp sufficient conditions, the mixed direct sums, both Rényi formulas and the explicit qutrit obstruction also survive. These are partial results. The unrestricted erasure conjecture remains undecided by this submission.

I would retain those results after revision. The claimed exact fourth-order stability in §7.3 has no general sign proof, its coefficient omits the perturbation amplitudes, its numerical example is inaccurate, and its rank assertion fails on the very inputs in the submitted verifier. Proposition 7.3(2) integrates with a divergent weight. The implication has a short repair below. Several priority and coverage statements need correction.

**Scope and pin.** I read `TARGET.md` first. I compared [issue #4109](https://github.com/OpenRSI-Foundation/physics-commons/issues/4109) to the [pinned materials](https://github.com/H-Freax/physics-commons-submissions/tree/7dbc6182d325e7bca3cf53fb16865f4527b3f2d2/PC-90437). Line numbers L refer to [submission/solution.md](https://github.com/H-Freax/physics-commons-submissions/blob/7dbc6182d325e7bca3cf53fb16865f4527b3f2d2/PC-90437/submission/solution.md) and V to [submission/verify.py](https://github.com/H-Freax/physics-commons-submissions/blob/7dbc6182d325e7bca3cf53fb16865f4527b3f2d2/PC-90437/submission/verify.py). I checked Git blob IDs against the fetched bytes for the proof, both scripts and saved output. The proof and submission script have blob IDs `d1e29327ee1a489913b70dd1b0820321e8120006` and `9dbf381179dc1c400bce172f565c172277934b65`. I left the original sources unchanged. Nothing was posted.

## 1. Findings that affect the verdict

### L290–294 and V742–757 — the near-erasure claim

Write $a=1-e$ with $`0<e<1`$, and take real $\eta$ sufficiently small that $`\eta^2 |b_i|^2<ae`$ for both letters. These are the conditions for the displayed states to have rank two. The endpoints admit no such nonzero coherence. For the half-difference,

```math
 \det\Delta=\frac{a\eta^2}{8}(|b_0|^2-|b_1|^2).
```

Thus the rank is **two** whenever the magnitudes match, including the submitted $`b_0=b_1=1`$. The nonzero leading two-by-two minor fixes the lower bound on rank. Rank alone would not exclude a decomposition into signed rank-one blocks. A valid argument for this example uses irreducibility. Each conditional state has a different one-dimensional kernel, spanned by the opposite signal basis vector. A commuting projection must preserve both axes and therefore the third. Both nonzero coherences force all three diagonal entries of the projection to agree. This places the example outside Henry's signed rank-one block hypothesis.

L293 is correct with $L(p,p)=p$. In a positive two-by-two block the entropy change from an off-diagonal $z$ is $-|z|^2 J(p,q)/\ln 2+O(|z|^4)$, where

```math
 J(p,q)=\int_0^\infty\frac{ds}{(s+p)(s+q)}=1/L(p,q).
```

This follows by diagonalizing the block and taking the continuous limit at coincidence. For the average, rotate the two equal-weight signal axes so only one couples to the erasure axis, with amplitude $`\eta\sqrt{|b_0|^2+|b_1|^2}/2`$. The difference of the average and conditional entropy shifts is exactly L293. The bracket equals $`J(a,e)-J(a,2e)>0`$.

**What the next order requires.** Give the two channels separate scales $x,y$ and vectors $b,c$. On each parity the support is fixed near zero, with seven occupied basis vectors. Positive spectra on these supports imply real analyticity. Independent phase changes remove the phases of each coherence. With either scale zero the ordinary BEC flag gives $`I_{\oplus}=I_1 I_2`$ identically. Thus the gap has leading possible term $x^2 y^2$. Independent relabeling of either input preserves the gap, so the coefficient has the form

```math
 C(e,f)\,\frac{|b_0|^2+|b_1|^2}{2}\,
            \frac{|c_0|^2+|c_1|^2}{2}.
```

This follows because the degree-two dependence on each side is a symmetric linear combination of squared magnitudes. Setting $x=y=\eta$ gives a remainder $O(\eta^6)$. This argument alone supplies no sign for $C$. Rescaling both coherences on the first side by 2 multiplies the coefficient by 4 even for two noncommuting channels. If one vector is zero, equality persists exactly. Excluding the latter degenerate case still leaves the universal strict sign unproved.

**Independent value at the submitted point.** At $(e,f)=(3/10,1/2)$ and all four amplitudes equal to one, I get the rational enclosure

```math
 0.19719682778238489230 < C < 0.19719682778238489231 .
```

The quotient at $\eta=10^{-3}$ is 0.19719661580222… in 75-digit arithmetic. At $10^{-8}$ it is 0.19719682778238487…. V756 divides a difference of order $2\cdot10^{-13}$ by $10^{-12}$. The replay returns 0.196898 and only checks that this exceeds 0.1. Rounding error is amplified by about $10^{12}$. The discrepancy from the Taylor coefficient is already visible at the fourth decimal place. A single positive sample cannot certify the order of vanishing or a sign over all parameters.

The enclosure uses the following independent calculation, implemented in `quartic` and `certify_quartic`. Write the parity state on its support as $D+E$, with $D$ diagonal at zero and $E=xU+yV+xyW$. For trace-preserving perturbations, the entropy difference in nats is the integral over $`s>0`$ of the log determinant difference for $sI+D+E$ and $sI+D$. Differentiate in the perturbation and use the integral for the logarithm to see this. The average-state entropy is additive and has no mixed term. To compute the negative of the mean parity-state entropy, average over both parities and take the coefficient of $x^2y^2$ in

```math
 \frac1{\ln2}\sum_{k=2}^4\frac{(-1)^k}{k}
 \int_0^\infty\mathrm{Tr}\!\left[((sI+D)^{-1}E)^k\right]ds .
```

Uniform smallness of the resolvent perturbation on the fixed support and integrable $O((1+s)^{-2})$ tails justify extraction. Subtract the product of the two L293 slopes. Closed walks of that bidegree give rational weights. Each integral of reciprocal linear factors reduces by partial fractions, with equal nodes giving $a^{1-k}/(k-1)$. For logarithms, binary scaling and 42 terms of the atanh series give rational bounds with omitted tail at most $2z^{85}/(85(1-z^2))$ for $0\le z\le1/3$. A separate high-precision eigensolver checks the entropy quotients. This certifies the selected example only.

### L274–284 — Mellin reduction

Parts (1) and (3) pass. **Part (2) has the wrong weight as written.** Put $`F_A(t)=\|(tI+A)^{-1/2}X(tI+A)^{-1/2}\|_p^p`$, and define $`F_B,F_C`$ with $Y$ and $X\otimes Y$ for $C=A\otimes B$. After replacing $B$ by $B/s$ with $Y$ fixed, the two integrands before $dt/t$ become

```math
 s^p(1+1/t)^{-p}F_C(st),\qquad
 s^p F_A(t)F_B(s/t).
```

For scalar $A=B=X=Y=1$, $p=2,\alpha=1$, the left integrand is at least $1/36$ throughout $1\le t\le2,\ s\ge1$. The right is identical in this example. The prescribed $s^{\alpha-1}ds$ produces two infinite integrals.

**Repair.** Cancel $s^p$ first, equivalently use $s^{\alpha-p-1}ds$ on the unscaled inequality, or scale $Y$ to $Y/s$ as well. Let $`J_A=\int_0^\infty t^{\alpha-1}F_A(t)dt`$, and similarly for $B,C$. Using $u=st$ on the left and $u=s/t$ on the right yields

```math
 B(p-\alpha,\alpha)J_C\ \ge\ J_AJ_B.
```

The remaining left factor is $\int_0^\infty t^{p-\alpha-1}(1+t)^{-p}dt$. All integrals converge for $`0<\alpha<p`$ by positive definiteness and decay at infinity. Tonelli applies. Divide by the squared beta factor, then choose $\alpha=1$ when $`p>1`$. The implication requires the premise at every required even order to infer the entropy conjecture. A proof at infinity alone cannot do that. Positivity of Mellin transforms also supplies no reverse pointwise implication by inversion.

## 2. Proof audit by line

Throughout, $A$ is an average, $X$ its half-difference, $n=2m$, $I=1-H$, and $G(u)=1-h_2((1-\sqrt u)/2)$. Lines containing only headings, separators or repeated statements are grouped with their arguments.

### L1–35 and L37–113 — setup and Theorem 1

- **L5–12.** Independence and uniformity give two equiprobable terms per parity. Expanding the sum and difference cancels the two cross terms and gives $A\otimes B,X\otimes Y$. In bits the information inequality is exactly equivalent to the entropy inequality. The original conjecture uses nats.
- **L16–33.** The mathematics in the summary is assessed below. Restrict the novelty claims, delete the asserted necessity of a specific proof method, and correct the remaining domain and stability language. Use $c(0)$ by continuity also in summaries.
- **L39–59.** A zero expectation under the positive average forces zero under both states, hence both annihilate that vector. Restricting to the average support preserves all traces used. Congruence gives the stated order bounds. $A_s$ is Hermitian, similar to $R_sX$, bounded at zero and $O(1/s)$ at infinity. All moments converge, including for singular signals. Dimension one forces $X=0$.
- **L63–72.** Differentiation under the resolvent integral works locally for $`|t|<1`$ since $A\pm tX\succeq(1-|t|)A$. The second derivative has two resolvents. Expanding the inverse square gives $n-1$ at exponent $n-2$ after averaging signs. The surviving traces are nonnegative. Tonelli and two integrations give $`1/[n(n-1)]`$. Entropy continuity and monotone convergence handle $t\uparrow1$. The alternating harmonic sum normalizes the weights.
- **L74–82.** The first derivative has $n$ cyclically identical insertions. Substituting $`sR_s=I-D_s`$ leaves $`(n-1)\int\mathrm{Tr}(A_s^n)=n\int\mathrm{Tr}(D_s A_s^n)`$. The extra resolvent in the second trace gives $n+1$ insertions, including both endpoints. After the same substitution the two- $D_s$ sum equals the latter expression. The boundary terms behave as $O(s)$ at zero and $O(s^{1-n}),O(s^{-n})$ at infinity.
- **L84–90.** The sum over insertions, taken before discarding entries, is a divided difference of the increasing odd power $x^{n+1}$. Its diagonal value is $(n+1)x^n$. The diagonal order bound gives $`\kappa^2 M_n\ge M_{n+2}`$. The case $\kappa=0$ is immediate.
- **L92–100.** Swapping spectral indices uses Hermiticity. The two substitutions give $u^r/((1-u)a+ub)$ and its denominator reversal. Reflecting about $1/2$ gives the stated density including the factor $1/2$. Both functions decrease towards the midpoint. Their covariance is nonnegative, also when $a=b$.
- **L102–108.** Schatten Hölder followed by integral Hölder gives the two displayed powers. The normalization $\int\mathrm{Tr}D_s^n=1/(n-1)$ uses $\mathrm{Tr}A=1$. All constants cancel to give $`M_2^m\le M_{2m}`$.
- **L110–113.** To justify the square-root domain explicitly, $`M_2^2\le M_4\le\kappa^2M_2`$ gives $0\le M_2\le\kappa^2\le1$. Taylor expansion, or integrating the geometric series for the binary second derivative, now yields $`G(M_2)\le I\le c(\kappa)M_2\le M_2`$. A BSC has moments $(1-2p)^{2m}$, a BEC has constant moments $1-\epsilon$. Both equality checks pass.

### L117–163 — Theorems 2 and 3

- **L119–130.** The divided logarithm is $F_2(\tfrac12\ln(a/b))/\sqrt{ab}$, with limit $1/a$. Tensor eigenvalues multiply. Reversing the first pair of indices leaves the squared weights unchanged and symmetrizes the sum and difference of arguments.
- **L131–135.** The product for $\sinh$ gives locally uniformly convergent derivative series dominated by summable multiples of $j^{-2}$ and $j^{-4}$. Convexity and $g(0)=0$ imply $g(u)\le u g(u+v)/(u+v)$ and the corresponding bound for $v$. Adding proves superadditivity. Midpoint convexity, exponentiation and AM–GM prove the desired inequality. Commutation on either side makes every supported bracket vanish.
- **L141–152.** The chain rule leaves a nonnegative classical conditional entropy even with quantum memory. The other branch follows from $`I_\oplus\ge G(M_{2,\oplus})\ge G(M_{2,1}M_{2,2})\ge G(I_1 I_2)`$. Monotonicity follows from positive series coefficients.
- **L154–158.** Duality gives $`H_\oplus^\perp=1-s_1-s_2+H_\oplus`$ for the pair of dual inputs. Applying the preceding branch gives the third one with the stated sign. Subtracting the minimum from $`s_1+s_2`$ gives L143.
- **L160–163.** The half-bit value is $2-\frac34\log_2 3$. Remaining gap $0.06127812445913$, closed fraction $75.48875021635\%$. Rounding to 75.49% or 75.5% is correct. At zero entropy that input is perfectly recoverable and the output has the other entropy. At entropy one that input carries no information and the output entropy is one. The stated branches attain these values. The SSA comparison is sound as a baseline. Priority needs qualification below.

### L167–208 — Theorems 4 and 5

- **L169–182.** With $`P=c(\kappa_1)c(\kappa_2)`$, $`m_*=I_1I_2/P\le M_{2,\oplus}\le1`$. Thus $`I_\oplus\ge m_*c(\sqrt{m_*})`$, sufficient when $`P\le c(\sqrt{m_*})`$. No division by a vanishing information is needed. The series $`c(k)=\sum_m w_m k^{2m-2}`$ proves strict increase. The symmetric threshold solves $c(k)^2=c(0)$, uniquely. $c(0)=0.72134752044448\ldots$, its square root $0.84932180028802\ldots$, and $`k_*=0.84427282513318729\ldots`$. The paper's ten-place value is accurate. V15's longer value ending in 107 should agree with the bisection result ending in 133.
- **L25, L174, L182 and README.** The exact two-sided Löwner comparison factor is $`(1+k_*)/(1-k_*)=11.842973628144997\ldots`$, from $`\pm X\preceq k_*A`$. This is a bound on generalized eigenvalues on the joint support. Ordinary sorted-eigenvalue ratios alone are insufficient. The paper's 11.84297 is safe as a sufficient cutoff. The rounded 11.843 is for display only. Used literally it exceeds the threshold and gives $c(k)^2-c(0)\approx 2.65845\cdot10^{-7}$. This says nothing adverse about the underlying conjecture.
- **L176, L184–186.** The dual right side is $`1-s_1s_2`$. L155 then gives exactly the desired inequality. Henry's scope also includes pairs of arbitrary-dimensional signed rank-one-block systems. The ranges overlap, and neither set of hypotheses is a general replacement for the other.
- **L33 and issue Notes.** Failure of the product test does **not** require both norms to exceed $`k_*`$. For both averages take $\mathrm{diag}(0.1,0.9)$, with half-differences $0.24\sigma_x$ and $0.297\sigma_x$. These are positive definite signal pairs, irreducible and noncommuting. Their norms are $0.8,0.99$. The respective sides of L171 are $`0.808095163545>0.739640407811`$. In the usual dual the normalized off-diagonal block is the product of the two support isometries, unitary here since both signals have full support. Thus both dual norms are 1. Neither signal difference has rank one, and there is no common nontrivial block decomposition. These qubits fall outside the listed tests despite one norm below threshold. Describe the residual set by failure of the sufficient conditions.
- **L192–199.** Orthogonal input-independent flags contribute the same classical flag entropy to the two terms of each conditional entropy. The check channel preserves those flags. The displayed affine decomposition follows. It would require modification for input-dependent mixing weights.
- **L201–204.** On support substitute $s=\lambda t$ in each commuting block. This gives $\delta^n/\lambda^{n-1}$ and the moment product. The weighted covariance equals half the average of $`(a_m-a_j)(b_m-b_j)`$ over two independent weight indices. It is nonnegative and absolutely integrable since both sequences are decreasing and bounded.
- **L206–208.** The dual-classical case works. To remove a possible ambiguity about taking duals twice, a classical output $y$ gives a flagged pure pair proportional to $(\sqrt{p(y|0)},\pm\sqrt{p(y|1)})$, with common flag probability $(p(y|0)+p(y|1))/2$. Each pure pair has a commuting dual after phase choice, with two matrices $(I\pm r\sigma_x)/2$ for overlap $r$. Equivalently apply L155 directly to duals of a classical channel and the second channel's dual, using the entropy-preserving flagged symmetrization on the latter. Hirche–Reeb explicitly distinguish double-dual entropy from literal channel equality. The attribution at L208 needs correction.

### L212–244 — Theorem 6

- **L214–225.** The powers and constants match the uniform binary sandwiched down and optimized Petz up definitions, with inverse powers on the support. The remark is on PDF page 7 in arXiv v1. In L225 the comparison is with BECs matched to the respective Rényi inputs. A fixed erasure probability does not in general equal that Rényi entropy.
- **L229–233.** Odd powers of the half-difference cancel. Trace cyclicity makes the three quadratic terms equal even without commutation. With $T=\mathrm{Tr}(AB^2)$ in L229 notation this gives $Q=(1+3T)/4$. Tensor factorization of $T$ yields $`Q_\oplus=1/4+(4Q_1-1)(4Q_2-1)/12`$. The support of the tensor average is the tensor of the supports.
- **L235–244.** With $`a_i=\mathrm{Tr}(U_i^2V_i)`$ and $`b_i=\mathrm{Tr}(U_iV_i^2)`$, $`R_i=1+3(a_i+b_i)/2`$. The joint classical weights are $1/4$ before cube roots. Cubing each parity block restores that factor. The cross terms pair as $`a_1a_2+b_1b_2`$ and $`b_1a_2+a_1b_2`$, giving $`R_+=1+(R_1-1)(R_2-1)/3`$. Both formulas pass exact rational trace tests with singular signals. On a BEC, $Q=1-3\epsilon/4$ and $R=1+3\epsilon$, recovering union and product erasure probabilities respectively.

### L248–296 — structural claims and scope

- **L252–256.** For a cyclic word of length $n$, expand all resolvents as Laplace integrals. Integrating out $s$ gives $1/\sum t_k$. Substitute $`t_k=r u_k/\lambda_{i_k}`$. The Jacobian is $`r^{n-1}/\prod\lambda_{i_k}`$, and the reciprocal sum contributes $`1/(r\sum u_k/\lambda_{i_k})`$. The radial gamma integral yields $`(n-2)!/(\sum u_k\mu_{j_k})^{n-1}`$. Multiplication by $n-1$ gives the uniform Dirichlet density $(n-1)!$. Finite word sums and positive spectral minima justify the calculation. The kernels must initially share the **same** permutation.
- **L258–263.** Both traces are correct. The leading minors of the plus state are $1/500,49/250000,27893/250000000$, and those of the minus state are $3/500,237/50000,18931/50000000$. The smallest eigenvalues are $0.00116115368413\ldots$ and $0.00245762322184\ldots$. The descending partial sums before the common total are $(0.55,0.998,0.999)$ and $(0.448,0.7235,0.999)$. All inputs are interior. I grouped words by letter counts and averaged distinct assignments using exact fractions. The symmetric values are $-0.861154577126402091\ldots$ and $+0.288089558742315490\ldots$. This proves Proposition 7.1, including the signs. Higher dimensions follow by adjoining positive zero-signal blocks and rescaling the original pair by a common positive weight.
- **L265.** I independently obtained two exact witnesses for the additional numerical observations. For $\overline\Psi_4$ take $A=\mathrm{diag}(1,100)/101$, $X=((100,1),(1,-100))/20000$ and $u=(2,4,2,32)/40$ majorizing $v=(3,3,2,32)/40$. The symmetric difference is about $-1.14432\cdot10^{-12}$. For the alignment test use the same pair in both kernels, $A=\mathrm{diag}(1,27,545)/573$, $X=((-3,-5,1),(-5,1,-4),(1,-4,2))/5730$ and $u=(1,11,1,5721)/5734$. The common-permutation covariance is about $-9.17770\cdot10^{-13}$. Both pairs pass exact positivity tests. These failures rule out the proposed unrestricted pointwise lemmas. They neither imply an integrated violation nor force every future proof to use one parameter.
- **L269–274.** Even-order supermultiplicativity suffices by the same weighted covariance argument as L204. The hypothesis for general Hermitians and real $`p>1`$ is stronger than needed. This is a one-way reduction. The beta normalization at $\alpha=1$ is correct. Label power-weighted positivity conjectural, since the reported searches do not establish it.
- **L276–280.** In a common product eigenbasis the diagonal entries obey $`M_R(t)_{ia}=M_L(\mu_a t)_{ia}`$. Multiplicative measure is invariant under this coordinatewise change. Each integral converges for $`p>0`$, and at 1 the scalar answer is $`\ln(\lambda_i\mu_a)/(\lambda_i\mu_a-1)`$ with value 1 at coincidence. The next step requires the weight correction in §1 above.
- **L281–284.** For fixed $t$, $R(t)$ is a tensor product of two Hermitian sandwiches. Its norm is attained on a product eigenvector, an essential justification for the first equality of L284. Interchange the two suprema. For product vectors minimize $1+ab+bt+a/t$ at $t=\sqrt{a/b}$. On the left minimize $1+c+t+c/t$ at $t=\sqrt c$. Substituting $c=ab$ and enlarging to arbitrary unit vectors proves the asserted infinity comparison.
- **L286, L290–296.** The analytic perturbation audit is in §1. The GPU and search reports are addressed below. Section 7 combines propositions, a conjecture, and numerical observations. The description as seven fully certified theorems is misleading.

## 3. Primary sources and comparison with prior results

I opened each of L302–307 directly, including the full Henry paper. Dates below distinguish the order of public submissions from the validity of any priority claim.

1. **L302.** [Hirche and Reeb, arXiv v2](https://arxiv.org/pdf/1706.09752), [journal record](https://doi.org/10.1109/TIT.2018.2842180) and [Crossref metadata](https://api.crossref.org/works/10.1109/TIT.2018.2842180). Title, volume 64(7), pages 4739–4757 and year 2018 match. Equation (73) is Conjecture VII.2. Lemma IV.1 gives the transforms, (43) the entropy complement, and (46)–(47) the symmetry used here. Examples IV.2–3 cover pure-state duals and erasure channels. **Remark VII.3 explicitly concerns the lower bound.** The corresponding both-dual upper case follows by the same duality. Remark VII.4 discusses erasure self-duality. Cite the equations for the general identity.
2. **L303.** [Hirche, arXiv v1](https://arxiv.org/pdf/2004.14408) and [publication record](https://arxiv.org/abs/2004.14408). Section II, especially (4), reviews the classical extremal bounds. ISIT 2020, pp. 2297–2302 matches. This is background for classical combining.
3. **L304.** [Hirche, Guan and Tomamichel, arXiv v1](https://arxiv.org/pdf/2305.02589) and [ISIT 2023 record](https://api.crossref.org/works/10.1109/ISIT54713.2023.10206941), pp. 204–209. Propositions V.3–4, (V.13)–(V.14), establish orders 2 and 1/2. The order-three remark follows V.4 on page 7, contrary to L27 and L214's page 11. V.5 includes the order-three equality. The reciprocal-order duality is given by (IV.3) and the discussion after (V.8). V.6 is the erasure conjecture.
4. **L305.** [Hirche, arXiv v1](https://arxiv.org/pdf/2508.19951), §4, p. 8. The BISO result is classical. It proposes quantum extensions as a direction for work. It provides no priority determination for 2026.
5. **L306.** [Henry, Zenodo record](https://zenodo.org/records/23925454), [DataCite](https://api.datacite.org/dois/10.5281/zenodo.23925454) and [full manuscript](https://zenodo.org/api/records/23925454/files/Henry_Hirche_Reeb_Zenodo_23925454.pdf/content), 4 November 2026. The PDF retrieved through the public record API is 384545 bytes and matches the deposited MD5 `40fa5399839da7a4c55fffefeef200b4`. Theorem 1.1 and Corollaries 6.1–2 give the asymmetric qubit class, two rank-one-block factors and a rank-one-block factor paired with appropriate gauge-balanced blocks. Remark 6.3 specifies limits. Theorem 3.1 gives exactly the qubit kernel property in L256. The submission discloses using just metadata and abstract, which missed the extent of the overlap.
6. **L307.** [Problem #3561](https://github.com/OpenRSI-Foundation/physics-commons/issues/3561), its [acceptance](https://github.com/OpenRSI-Foundation/physics-commons/issues/3561#issuecomment-7873752943) and the [pinned calibration script](https://github.com/QingyunQian/OpenProblemHunter/blob/35ad7a6e1860c4c69c4143529eefa64ba904f279/proposals/quantum-erasure-upper-bound-information-combining/verify.py) agree on the question, uniform independent inputs and bit units. The script checks calibrations and candidate counterexamples. The [intake comment](https://github.com/OpenRSI-Foundation/physics-commons/issues/4109#issuecomment-7877671474) correctly leaves a positive proof to review.

### Priority and duplicate search

**Henry already supplies most of the machinery.** In [Henry's paper](https://zenodo.org/api/records/23925454/files/Henry_Hirche_Reeb_Zenodo_23925454.pdf/content), multiply his $M_n$ by $n-1$ to obtain the submitted normalization. Lemma 5.1, (29)–(33), proves the exact expansion, monotonicity and the measure formula $`M_n=\int t^n\,d\mu`$ for the normalized moments with $0\le t\le\kappa$. Thus quantitative monotonicity follows immediately. The mass away from zero is $`-L'(0+)=\mathrm{Tr}(A\,\mathbf1_{X\ne0})\le1`$ for his positive-part function, where the projection means the support of $X$. Indeed the positive and negative spectral subspaces contribute their two traces, and the compression of $-A$ to the kernel has no positive part. Complete to probability at zero and use Jensen on $t^2$ for the power bound. The sandwich follows. The new direct proof can be credited as an alternative derivation.

Henry's Proposition 2.2 at $n=2$ is the symmetrized two-factor scalar integral inequality of L130–132 with the arithmetic mean. Summing with $`|X_{ij}|^2|Y_{ab}|^2`$ gives Theorem 2, including arbitrary Hermitians. The geometric-mean intermediate inequality is a useful refinement. Henry (17) already supplies L253 word by word, and the proof following (34) uses the same covariance transfer. Consequently the explicit entropy curve and sufficient tests follow in a few steps from Henry plus binary duality. I found no explicit statement there of the full three-branch curve, the numerical threshold, the unrestricted mixed partner theorem or the qutrit witness. Label these explicit consequences or extensions and qualify “first” and “strictly beyond.” The calculations do not establish an absolute literature record.

**There is a direct earlier match to Theorem 6(1).** The [October 2026 issue and completion history](https://github.com/the-omega-institute/trureturing/issues/15115) lead to [the October 11 merge](https://github.com/the-omega-institute/trureturing/commit/bcb25c259cf7d9e938443ad5f71ec7648520658f) and its [actual Lean source](https://github.com/the-omega-institute/trureturing/blob/bcb25c259cf7d9e938443ad5f71ec7648520658f/D5/S3/Quantum/Information/RenyiInformationCombiningOrderThree.lean#L632-L811). I inspected the claim at line 261, the moment lemmas at 632 and 751, the output expression at 787 and the conclusion at 801. The [derivation](https://www.trureturing.org/research/hirche-guan-tomamichel-2023-renyi-order-three-equality/) states $`Q_\oplus=(4Q_1Q_2-Q_1-Q_2+1)/3`$, identical to L222 after expanding and converting nats to bits. I did not run a Lean build. This is publicly dated mathematical prior art regardless of formal build status. For Theorem 6(2), duality in the 2023 source sends $Q_i^\perp$ to $R_i/4$ and $Q_\oplus^\perp$ to $R_+/4$, yielding L224 immediately. I did not locate the same standalone direct Petz computation in that Lean file.

**Commons chronology.** Searches for PC-90437 and “information combining” across open and closed issues found #4109 at 2026-12-20 00:27:51 UTC and [#4176](https://github.com/OpenRSI-Foundation/physics-commons/issues/4176) at 06:47:38 UTC. Its [pinned proof](https://github.com/DTitovAI/physics-commons-research/blob/3a55dd179dc27199b9f6cdbb6f55786035984211/pc-90437-parity/proof.md) states $`I_\oplus\ge I_1 I_2-(3/25)\min(I_1 I_2,s_1s_2)`$, giving 0.78 bits at the benchmark and a sufficient symmetric norm cutoff of 0.8. It cites #4109. This is a later overlapping submission with a stronger stated benchmark and a different argument. I did not adjudicate its proof here. [#3048](https://github.com/OpenRSI-Foundation/physics-commons/issues/3048) addresses the opposite extremum. I found no earlier Commons solution duplicating the complete submission. I also checked the [QIQCOP record](https://qiqc-op.com/problem/op_d2e499b973f792e7/), arXiv and web results for the erasure conjecture, order-three identities, resolvent moments and BKM bounds. A negative search result cannot establish priority.

## 4. Computation, evidence limits and requested revisions

**Replay.** [Saved submission output](https://github.com/H-Freax/physics-commons-submissions/blob/7dbc6182d325e7bca3cf53fb16865f4527b3f2d2/PC-90437/check_output.txt) and local runs both report six successful modules. Python 3.14.7 with `-B -I -W error` returned 0 in the disposable copy. The recorded final replay took 0.532 s versus 1.639 s in the submission. Differences in the commuting residual (2.274 vs 1.705 in units of $10^{-13}$) and the two Rényi residuals (5.662 vs 2.554 in $10^{-15}$, 6.661 vs 5.551 in $10^{-16}$) are immaterial. The separate proposer script also passed. All disposable copies, including the retrieved Henry paper, were removed.

| Submitted lines | What the check establishes and what needs attention |
|---|---|
| V121–332 | Floating Jacobi rotations, support cutoffs and 96-node finite-window quadrature give numerical diagnostics. There is no interval error bound or explicit nonconvergence failure after the sweep cap. |
| V377–465 | Three 30-term series checks, one double-IBP example at three orders and 60 state tests. V391 truncates a purported upper tail at 399, omitting positive terms. For BEC(1/2) the shortfall is 0.0004516889 bits, well over the allowance. Use $`M_{60}(1-\sum_{m=1}^{30}w_m)`$ with separate quadrature error control. This flaw does not alter the analytic expansion. |
| V477–552 | A 41-by-41 scalar grid, 60 product trials, a commuting example, the half-bit value and 60 random upper-bound tests. No finite grid proves the universal statements. |
| V554–622 | Bisection, 50 contractive pairs and 24 mixed pairs. No general dual construction or test of the whole information-dependent region. |
| V625–681 | Sixteen full-rank pairs. The independent rational tests include a singular average and singular pure signals. |
| V684–740 | Exact Sylvester and kernel-sign checks. V737 checks sums only. The independent verifier also checks positivity of the coordinates and sorted partial sums. |
| V742–805 | One erasure perturbation and ten small Mellin cases at order one with sampled norm maxima. No quartic limit, no weight check and no certified continuum supremum. |
| V817–877 | `valid: true` reports completion of assertions. It cannot establish general inequalities, historical novelty or GPU counts. |

**Search claims.** The [work log](https://github.com/H-Freax/physics-commons-submissions/blob/7dbc6182d325e7bca3cf53fb16865f4527b3f2d2/PC-90437/log.md) reports $12{,}544+960=13{,}504$ GPU trajectories. The arithmetic agrees. The [pinned trajectory](https://github.com/H-Freax/physics-commons-submissions/blob/7dbc6182d325e7bca3cf53fb16865f4527b3f2d2/PC-90437/trace/trajectory.jsonl) is a single JSON record with 40 transcript messages spanning 00:19:09–00:25:28 UTC on December 20. It contains truncated entries and starts after the main searches in the log. The pin lacks the GPU search programs, full run records and per-run outputs. I could not independently verify the 1,600 Hermitian trials, 400 extreme trials, 440 weighted trials, all GPU configurations, the claimed maxima from $-1.13\cdot10^{-5}$ to $-5.58\cdot10^{-9}$, the displayed 1.0000000000 ratio or the zero-violation counts. In particular log L33 lists orders 2 and 4 while proof L286 adds 1. Describe these as author reports. The [README](https://github.com/H-Freax/physics-commons-submissions/blob/7dbc6182d325e7bca3cf53fb16865f4527b3f2d2/PC-90437/README.md) lists an issue draft absent from the submitted file set. Replace “full” for the trace and remove the issue note's assertion that no counterexample exists.

**Reproduction.** The adjacent [verify_review.py](verify_review.py) needs only the standard library. Run `python3 -I -B -W error verify_review.py` for independent checks. Add `--pinned-dir PATH` pointing to the supplied PC-90437 or submission directory for hash-checked replay and two deliberately corrupted temporary copies. The order-three denominator mutation failed at V676. Removing the symmetric 0,2 coherence preserved physicality but failed at V740. All ten independent false controls were rejected, including the printed Mellin weight and claimed quartic value. Each `--mutate NAME` also returned 1 when run individually. [verification_output.txt](verification_output.txt) contains the replay streams, mutation failures, independent results and proposer calibration. The script redistributes no pinned files.

**Disposition.** Retain the valid partial bounds and exact obstruction, correct L280, and either prove a properly quantified fourth-order theorem or limit it to the verified example. Correct the rank, threshold wording, residual domain, citations, priority and computational scope before accepting the submission as written.

VERDICT: Found a gap or error
