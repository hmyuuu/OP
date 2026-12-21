# PC-6807 | What the two-electron walk can certify

**Partial result.** I obtain a separability witness on a reduction of two deposited coincidence maps and a sharp two-mode version for a new experiment. I have no experimental certification of entanglement. In fact a control observable rules out exact agreement with the selected maps even for an arbitrary quantum state in the specified model.

## Results at a glance

Let the laser-off populations be fixed at the empirical values in Table A below. Compare the predicted, cropped, normalized laser-on map with Table B in total variation (TV, half the sum of the absolute probability differences). Minimize over the state and over **any independent distribution of common coupling magnitudes in $[0,0.57]$** in the model below. Write $`d_Q,d_{\rm PPT},d_S`$ for the infima for all states, positive-partial-transpose states and separable states, respectively. The bounds proved here are

```math
0.01380<d_Q<0.01502<0.01708<d_{\rm PPT}\le d_S<0.01904.
```

In particular a physical state comes closer than every separable state by more than 0.00206 TV. Only a small change in the allowed discrepancy separates the two explanations. With a narrower calibration constraint $0.55\le g\le0.57$, the all-state example still works and $`d_{\rm PPT}>0.02430`$. The narrower constraint is a sensitivity test. The experiment reports drive inhomogeneity.

A different comparison first averages each table with its simultaneous energy reflection. It gives $`d_Q^{\rm even}<0.00270`$ and $`d_{\rm PPT}^{\rm even}>0.00840`$ over the broad interval. This checks whether the separation survives discarding directional information. These are different optimization problems. A fit of the averaged maps need not fit the original maps.

For a future experiment confined at input to two adjacent sidebands in each of two arms, there is a much simpler test. Let $D$ be the probability of equal indices with the laser off. Among coincidences back in the same two-mode windows with the laser on, put $C=2\Pr(\text{equal})-1$. **Every separable input satisfies $C\le D$** under the common-phase assumptions below, even with unknown common amplitude fluctuations. Section 6 gives the exact stronger interval, an attainable minimum negativity and a finite-sample test. The existing maps do not have the required two-mode input preparation.

## 1. Source, data reduction and scope

[Tziperman et al., Nature Physics (2026)](https://doi.org/10.1038/s41567-026-03254-y) report strong pair correlations. Their [public preprint, v2](https://arxiv.org/abs/2505.03707v2), Fig. 2c, Fig. 3, Methods and Eqs. S4–S14 and S19–S22, describes the walk, random optical phase and restricted state fit. The reported fitted negativity around 7% did not establish a significant departure from separability. I use a different objective, two settings, a selected energy subset and no fitted phase ansatz. My TV bounds do not estimate or correct that fitted percentage.

The numerical inputs come from the [authors' Figure 2c data and code, Zenodo v1](https://doi.org/10.5281/zenodo.18762359). I used the complete stored NPY member ending in `Data/fig_2c/coincidence_maps_2c.npy` and checked the analysis code in the same deposit. The full ZIP transfer timed out after the needed members. The Figure 2c byte range was retrieved again and matched. The NPY member has 247936 bytes, CRC32 `0557084c` and SHA-256

`9f78d98fcb0e645ee81be6f71ae1e94a2108ea7a3e06ff9504d6e08da542b030`.

Here is the complete reduction. Use zero-based indices. Take planes $(0,0),(0,1)$ of the $(2,2,88,88)$ array, labelled off and 1 mW in the deposit's plotting function. The nominal 1 mW selection uses scan names containing 0_8mW. Multiply the first plane by 3848476 and the second by 13235064 and round entries to nearest integers. In both cases the error before rounding is below $10^{-8}$ in these scaled units per cell. The sums reproduce the multipliers. These are integer weights for reproducing probabilities. They supply no independent-trial count here.

For each axis retain indices $11i+r$, $`0\le i<8`$, $`r\in\{3,4,5,6,7\}`$. Sum the $5\times5$ entries at each pair of coarse indices. The resulting tables A and B have sums 864186 and 2941026. Normalize each separately to get $`p_*,q_*`$. The Appendix prints both tables. The verifier also accepts the original ZIP or the extracted NPY as an optional argument and checks the reduction from bytes.

The motivation is that, in a commensurate walk, position within a sideband spacing is invariant. Selecting central residues retains the region around half-integer sidebands, including strong off-diagonal peaks of the coincidence map. I explored several widths and optimized the scores on these data. All quoted fit comparisons are deterministic and exploratory.

**Physical qualifications.** This uses exactly 11 detector pixels per photon as a hypothesis. The analysis code's experimental scale gives $11\cdot59/(513\cdot1.20373\cdot1.05)\simeq1.00094$ photon energies, and the separate 88-point plotting grid from $-4$ to $4$ gives $88/87$ for 11 steps. Neither equality to one nor perfect alignment is established. The deposit's processing includes recentering, transposition averaging, cropping and normalization. I impose the finite input support below, use an infinite output walk before cropping, and omit extra blurring. I do not fit missing input tails, setting-dependent shifts, varying acceptance, backgrounds, laser-state dependence or detector response. The cap 0.57 is a chosen envelope motivated by the nominal 0.56 in preprint Eq. S22. It has no confidence level here. The nonzero $d_Q$ shows why discrepancies on this scale matter. It gives no attribution of the discrepancies to any particular physical mechanism.

## 2. Subsystems, exchange and the observable

Use orthogonal channel spaces $A,B$ with one electron in each, locally addressable before the walk. In this sector the map

```math
 |i\rangle_A|j\rangle_B\ \longmapsto\
 a^\dagger_{Ai} a^\dagger_{Bj}|{\rm vac}\rangle
```

is isometric by the canonical anticommutators. A reversed ordering produces a common sign. Local number-preserving bilinears act as the two ordinary matrix algebras and commute across arms. Spin and any unobserved internal labels may be traced locally. Thus antisymmetrization of a product across the arms costs no entanglement in this test. Selecting one particle per arm must be justified independently of the basis choice, with multipair and loss contamination controlled. Randomly exchanging the two labels in a table cannot make a separable state pass as entangled when the walk and selection are symmetric, since averaging with the swapped state preserves separability. Sorting two energies from one beam does not establish the required arms. The public maps alone do not verify this subsystem assignment.

On the bilateral ladder use the amplitude from $i$ to $x$

```math
 U_{xi}(g,\phi)=J_{x-i}(2g)e^{-{\rm i}(x-i)\phi},\qquad
 J_n(2g)=\sum_{h\ge0}\frac{(-1)^h g^{2h+n}}{h!(h+n)!}\quad(n\ge0),
 \quad J_{-n}=(-1)^nJ_n.
```

Indeed these coefficients come from multiplying the exponential series of $`\exp[g(z-z^{-1})]`$, of unit modulus on the unit circle. Fourier transformation gives a unitary convolution. A common phase convention shift has no effect. Both arms see the same $g$ and $\phi$. Assume $\phi$ is uniform conditional on $g$ and independent of the input, and $g$ has a state-independent law. The input on the selected residues is supported on $i,j=0,\ldots,7$. For exactly commensurate shifts, residue projection commutes with the walk. Tracing over the retained residues gives a genuine $8\times8$ bipartite state on which the same walk acts. Local projection and trace preserve separability. This explains precisely when the reduction can be used on a finer ladder.

Use $a=8i+j$ to flatten an input cell, and $k=8x+y$ for an output cell in the crop. Write $`p_a=\rho_{aa}`$ and $`u_{ka}=J_{x-i}(2g)J_{y-j}(2g)`$. Uniform common-phase integration keeps exactly input pairs of equal index sum. Order the 140 rectangles by $(d,i,j)$ with $1\le d\le7$, $`0\le i,j<8-d`$. For each let

```math
 a=(i,j+d),\quad b=(i+d,j),\quad e=(i,j),\quad f=(i+d,j+d).
```

Indices in formulas can be flattened as above. With $`c_{ab}=\mathrm{Re}\rho_{ab}`$, the unnormalized probabilities in the crop are

```math
 y_k(g)=\sum_a p_a u_{ka}^2+
 2\sum_{\rm rectangles} c_{ab} u_{ka}u_{kb}.                  \tag{1}
```

Average $y$ over the coupling law **before** normalization, let $`M=\sum_k\mathbb E y_k`$ and $q=\mathbb E y/M$ for $`M>0`$. In particular $M\le1$. The empirical input and output of the optimization are $`p=p_*`$ and the target $`q_*`$. No real-state restriction is needed for the lower bounds. Simultaneous reflection of both input indices about $3.5$ reflects the outputs as well, because changing both Bessel orders to their negatives leaves each surviving product in (1) invariant. This justifies the alternative reflected comparison.

**Why a diagonal convolution alone is insufficient.** In the preprint's S9–S14 argument, averaging the product of the local probabilities over a single common phase generally differs from multiplying their phase averages. For example take the product of $(|0\rangle+|1\rangle)/\sqrt2$ in both arms. The $(0,0)$ probability exceeds the diagonal convolution by $`J_0(2g)^2J_1(2g)^2/2`$ from the $(0,1),(1,0)$ rectangle. The completely dephased product has the same populations and no such term. Independent local phase randomization would remove it. This observation refers to the common-phase model and the cited preprint equations. It makes no assumption that every version of the article makes the same claim.

## 3. A separability witness with explicit model-error terms

Let $\Gamma$ be transposition on arm B in the energy basis. A convex combination of product states stays positive after this operation, since transposition preserves positivity on one arm. This is the [Peres criterion](https://arxiv.org/abs/quant-ph/9604005). Put $\mathcal N(\rho)=\mathrm{Tr}(\rho^\Gamma)_-$, the sum of absolute negative eigenvalues as in [Vidal and Werner](https://arxiv.org/abs/quant-ph/0102117).

For a real score $w\in[-1,1]^{64}$ fix $`\theta=w\cdot q_*`$ and $v=w-\theta\mathbf1$. Form

```math
 D_i=\sum_k v_k u_{ki}^2,\qquad B_{ab}=\sum_k v_k u_{ka}u_{kb}.
```

The index on $D$ is a flattened cell. Here and below a reflected test uses the reflected target and input. For each rectangle select either the **direct** pair $(a,b)$ or the **crossed** pair $(e,f)$ and a positive number $t$. Start $H=D$. Add $|B_{ab}|t$ and $|B_{ab}|/t$ at the two selected cells in order.

For a direct pair, the charge minus $`2B_{ab}c_{ab}`$ is the expectation on $\rho$ of the matrix with block

```math
 \begin{pmatrix} |B_{ab}|t&-B_{ab}\\ -B_{ab}&|B_{ab}|/t\end{pmatrix},
```

which is positive semidefinite. For a crossed pair take the expectation on $\rho^\Gamma$, using $`(\rho^\Gamma)_{ef}=\rho_{ab}`$. If $Z$ is the sum of the crossed blocks in their actual positions, $Z\ge0$. By decomposing $\rho^\Gamma$ into positive and negative parts we obtain

```math
 v\cdot y(g)\le H(g)\cdot p + \|Z(g)\|_{\rm op}\mathcal N(\rho).  \tag{2}
```

The norm is at most the maximum absolute row sum, by applying the eigenvalue equation at a largest component. If every charge is direct, (2) holds without any negativity term for every physical input. In particular this control tests the measurement model itself.

Suppose uniformly over the allowed amplitudes that

```math
 H\cdot p_*\le-\eta,\qquad
 \max H-\min H\le L_0,\qquad \|Z\|_{\rm op}\le K.
```

With $`\epsilon_0={\rm TV}(p,p_*)`$ and $`\epsilon_1={\rm TV}(q,q_*)`$, averaging (2) yields the witness

```math
 \eta\ \le\ L_0\epsilon_0+2\epsilon_1+K\mathcal N(\rho). \tag{3}
```

Indeed, the change in a mean is at most the score range times TV, by splitting a zero-sum difference into its positive and negative parts. The left side of averaged (2) is $M(w\cdot q-\theta)\ge-2\epsilon_1$. No assumed collection probability is used except $`0<M\le1`$. Other systematic errors can enter $\epsilon_i$ only if bounded in these conditional distributions. A norm bound on errors in unnormalized probabilities generally needs a success-probability correction.

The following conservative rational constants work. The exact procedure producing them is given next. The first row is a control for all states.

| Score | Amplitude | $\eta$ | $L_0$ | $K$ |
|---|---|---:|---:|---:|
| ODD | $[0,0.57]$ | 0.02760 | 2.001 | 0 |
| RAW | $[0,0.57]$ | 0.03416 | 2.001 | 0.63 |
| EVEN, reflected tables | $[0,0.57]$ | 0.01680 | 2.001 | 10 |
| NARROW | $[0.55,0.57]$ | 0.04860 | 1.5 | 10 |

The certified margins strictly exceed those in the table. With $\epsilon_0=0$ and either $K=0$ or PPT, half the corresponding margin gives each asserted strict lower bound, including for infima. For example any state at the fixed populations with on error at most 0.016 in the broad model must have $`\mathcal N>(0.03416-0.032)/0.63>0.00342`$. The physical example below makes this condition nonvacuous. It does not show that experimental errors satisfy it.

### Reproducible dual construction

ODD is $`\mathbf1_{x\ge4}+\mathbf1_{y\ge4}-1`$. Divide the three other printed score matrices by 1000. For EVEN replace each weight table $T$ by $T+T^{\rm rev}$ where rev reverses both axes, then normalize. Denote the relevant unnormalized input table by $A'$. Use ratio caps $l=1,4,3,2$ respectively in the displayed order. For a candidate ordered pair $(i,j)$ with $`A'_i>0`$ use

```math
 t=\mathrm{clip}_{[1/l,l]}
 \left(\frac{\lfloor1000\sqrt{A'_j/A'_i}\rfloor}{1000}\right).
```

For $A'_i=0$ use $l$ if $`A'_j>0`$, otherwise 1. Use whichever pair gives the smaller $`tA'_i+A'_j/t`$, preferring direct at a tie. ODD always uses direct. All choices are fixed before varying $g$.

Here are details of the continuous-interval certificate. Truncate the Bessel series in powers of $g$ through degree 14, writing $g=0.57u$. The absolute coefficient sum at degree $n$ in the exponential construction, evaluated at $g$, is bounded by $(2g)^n/n!$. Thus the tail is bounded by

```math
 \frac{1.14^{15}}{15!}\frac1{1-1.14/16}<10^{-10}.
```

Since an exact unitary entry has modulus at most one, changing four factors costs at most $`(1+10^{-10})^4-1<5\cdot10^{-10}`$ per product. Every product in $D,B$ has even polynomial parity by the equal-sum rule. In $s=u^2$ the degree is at most 28. Error on each entry of $D,B$ is at most $\delta=128\cdot 5\cdot10^{-10}$ since $|v_k|\le2$. A cell has at most seven direct and seven crossed neighbors, by fixed sum and fixed difference respectively. Put

```math
 e_H=(1+14l)\delta,\qquad e_Z=14(l+1)\delta.
```

Map the squared interval to $`s=s_{\min}+(1-s_{\min})x`$ with $`s_{\min}=(g_{\min}/0.57)^2`$. For a resulting polynomial $`\sum_{j=0}^{28}a_jx^j`$ use the numbers

```math
 b_r=\sum_{j=0}^r a_j\frac{\binom rj}{\binom{28}j},\qquad 0\le r\le28 .
```

They represent the polynomial as $`\sum_r b_r\binom{28}r x^r(1-x)^{28-r}`$ by the binomial theorem. These weights form a probability distribution. At each $r$ form $H_r^+$ from the coefficients $D_r$ by charging the absolute values of the corresponding $B$ coefficients. Form $Z_r^+$ as a vector of row bounds by adding the crossed charges and an extra absolute coefficient at both ends of each crossed pair. Convexity of absolute value bounds $H$ from above by the Bernstein average of $H_r^+$ plus $e_H$. Below, $H\ge D$, so the average of $D_r$ minus $\delta$ suffices. The certificate therefore uses

```math
 \min_r(-H_r^+\cdot p_*)-e_H,\quad
 \max_r(\max H_r^+-\min D_r)+e_H+\delta,\quad
 \max_r\max Z_r^+ + e_Z
```

as lower margin, upper span and upper negativity coefficient. For ODD the last bound is exactly zero. The verifier tests the table with integers and rational numbers, including the square-root floors via integer square roots. There is no grid interpolation assumption.

## 4. Upper bounds and independent controls

For each quantum example put the printed off-diagonals on the ordered rectangles and their transposes, the normalized input table on the diagonal and zero elsewhere. The full state decomposes into blocks of fixed index sum. Zero-population rows are checked to vanish. On each remaining block the verifier successively checks a positive leading pivot and replaces the rest by its Schur complement. Completing a square at each step proves positivity. Normalization is immediate. The main example uses $g=0.55$ and has $\rho_{(3,4),(4,3)}=-0.051132820$, whose square exceeds $`p_{(3,3)}p_{(4,4)}`$. The partial transpose has a negative principal minor. The reflected example uses $g=0.557$ with the reflected input.

For the separable upper bound a tile $(h,s,u,v)$ in the Appendix denotes rectangle number $h$ starting at zero, $z=s/10^9$, and ratios $r=R(u),t=R(v)$ with $R(n)=n/12$ for positive $n$ and $R(n)=-12/n$ for negative $n$. Give its cells $a,b,e,f$ weights

```math
 |z|(r,1/r,t,1/t)
```

and its direct coherence $z$. Both diagonal products are $z^2$, so the nonnegative amplitude array of square roots has determinant zero when arranged in the local $2\times2$ square. It is a product vector. A local sign gives the desired coherence sign. Uniformly averaging equal local phases $|i\rangle\mapsto e^{{\rm i} i\phi}|i\rangle$ on both sides keeps exactly the direct coherence and diagonals. This is a separable, subnormalized state. The verifier subtracts all tile populations from $`p_*`$ and checks nonnegative residuals, supplied by basis products. The drive law assigns masses $53/500,447/500$ to $0,0.57$. This is an allowed mathematical competitor in the broad class.

For each construction the verifier sums (1) with the truncated amplitudes. A bound on the $\ell^1$ output error is

```math
 E=64\cdot 5\cdot10^{-10}\left(1+2\sum_{ab}|c_{ab}|\right).
```

If the computed vector is nonnegative and has mass $`\widetilde M>E`$, the conditional TV error is at most $E/(\widetilde M-E)$ by adding and subtracting the same vector at the other normalization. The checked upper bounds include this error. Replacing the main central coherence by $1/2$ fails positivity. Requiring PPT of the unmodified example also fails, independently of the witness search.

The ODD test already forces an on-map discrepancy over 1.38% TV at the fixed populations regardless of entanglement. It measures the imbalance between opposite halves of the detector. Assigning arbitrarily small counting errors to all cells would lead to rejection of the measurement model, including its entangled alternatives. The reduction, the off-support assumption and the independent-drive hypothesis must be validated before applying (3) to infer beam entanglement.

## 5. Prospective finite-sample use of the eight-mode test

Freeze the reduction, all allocation choices, $w,\theta$, the valid drive interval and acquisition rules before new data. Require independent accepted pairs from fixed off and on distributions as modeled, with independently established support, stable arm identification, and no unmodeled setting-dependent acceptance. For tables $\widehat p,\widehat q$ from $`n_0,n_1`$ new accepted pairs, define

```math
 U=\max_r H_r^+\cdot\widehat p+e_H,\qquad
 V=\min(0,w\cdot\widehat q-\theta-b_1),\qquad
 b_j=R_j\sqrt{\frac{\log(30/\alpha)}{2n_j}},
 \quad (R_0,R_1)=(L_0,2).
```

Here the $H_r^+$ include the score denominators. Reject PPT if $`V>U+b_0`$. In fact the positive excess divided by $`K>0`$ is a lower confidence bound on negativity.

To see this, for a bounded variable of range length $R$ the second derivative of its log moment generating function is a variance under exponential reweighting, at most $R^2/4$ by comparison with squared deviation from the midpoint. Integrating twice after centering bounds the log moment generating function by $t^2R^2/8$. Independence and the exponential Markov inequality optimized over $t$ give one-sided sample-mean error probability at most $\exp(-2nb^2/R^2)$. The 29 coefficient scores each have range bounded by $L_0$ by the very same span test. Union bound these 29 upper estimates and one lower estimate of the on mean. Except with probability $\alpha$, the true averaged right side of (2) is at most $U+b_0+K\mathcal N$, and its left side is at least $V$ because $`0<M\le1`$.

For example use NARROW, $\alpha=0.01$ and $10^6$ accepted pairs per setting. At the main constructed state and coupling the population version of the gap before radii is at least $0.0486-2(0.01502)$. The opposite one-sided deviations also obey the union bound, so power is at least 0.99 since $`2(b_0+b_1)`$ is smaller than this gap. This is a mathematical power example. It does not establish a rate of accepted pairs or any of the acquisition hypotheses for the deposit.

## 6. Sharp two-mode test for a separate experiment

An alternative addresses the single-excitation target in [Ran et al., heralded entanglement transfer](https://arxiv.org/abs/2604.22974), especially the branch heralded by both atomic systems being in their ground states. The following analysis applies to any source with the same two-mode preparation conditions, including a locally filtered Coulomb source. Keep adjacent modes $0,1$ in each arm **before** the analyzer, and verify one electron per arm. Filtering only the two output energies does not enforce this input condition. A local filter may herald a conditional state, but cannot create entanglement from a separable input. Selecting the joint single-excitation subspace coherently would be a different, nonlocal operation and is not assumed.

Let $p_{ij}$ be the four off probabilities,

```math
 D=p_{00}+p_{11},\quad Z_0=2D-1,\quad
 b=\min(\sqrt{p_{00}p_{11}},\sqrt{p_{01}p_{10}}),
 \quad x=\mathrm{Re}\rho_{01,10}.
```

For the on setting analyze the same two output modes in each arm. Score a double return $+1$ for equal indices, $-1$ for unequal, and let $C$ be the conditional mean. Allow arbitrary independent-of-input fluctuations of the common amplitude. Keep the common phase uniform as in Section 2.

**Exact interval.** With the populations fixed and unrestricted common drive law, the attainable separable values of this single conditional mean are precisely

```math
 \min(Z_0,-2b)\ \le C\le\ \max(Z_0,2b).                \tag{4}
```

This discards information about the success probability. In particular $C\le D$ since $Z_0\le D$ and $`2b\le p_{00}+p_{11}`$. With a calibrated drive law the interval instead has endpoints $\lambda Z_0\pm2(1-\lambda)b$ with $\lambda$ below.

**Proof.** Put $`a=J_0(2g), h=J_1(2g), s=a^2+h^2`$. The single-arm return matrix is

```math
 K_\phi=\begin{pmatrix} a&-h e^{{\rm i}\phi}\\
 h e^{-{\rm i}\phi}&a\end{pmatrix},\qquad K_\phi^\dagger K_\phi=sI.
```

The double-return probability at this amplitude is $s^2$ for every input. Conjugating $\mathrm{diag}(1,-1)$ by this matrix gives diagonal entries $\pm(a^2-h^2)$ and off-diagonals $-2ah e^{\pm{\rm i}\phi}$. Multiply the two local observables, average over phase and divide by the overall success probability. Assuming it is positive gives

```math
 C=\lambda Z_0+(1-\lambda)2x,\qquad
 \lambda=\frac{\mathbb E (a^2-h^2)^2}{\mathbb E s^2}\in[0,1]. \tag{5}
```

PPT and positivity require $|x|\le b$. Conversely every real $x$ in this range is achieved by a separable state with those populations. For $x\ne0$ on the pair $01,10$ use the single tile of Section 4, with ratios $`\sqrt{p_{01}/p_{10}}`$ and $`\sqrt{p_{00}/p_{11}}`$. The budgets hold by the two inequalities. For $x=0$ use a diagonal state. The endpoint $\lambda=1$ occurs at $g=0$. At $g=3/4$ the alternating series gives $`0<J_0(1.5)<J_1(1.5)`$, while at zero their order is reversed. Throughout this interval $`J_0(2g)\ge1-g^2>0`$. Continuity supplies a balanced setting with $\lambda=0$ and all intermediate values. This proves sharpness.

For known $`\lambda<1`$, recover $x=(C-\lambda Z_0)/(2(1-\lambda))$. Values $`|x|>\sqrt{p_{01}p_{10}}`$ contradict the model. Otherwise the **attained minimum negativity** from $p,C,\lambda$ is

```math
 \max\left(0,\frac{\sqrt{(p_{00}-p_{11})^2+4x^2}-D}{2}\right).
```

Indeed the transpose restricted to $00,11$ has off-diagonal modulus at least $|x|$. Its least Rayleigh quotient bounds the least full eigenvalue from above. The state with just that real coherence between $01,10$ before transposition is positive and attains the result. For $\lambda=1$ the data require $C=Z_0$ and allow a diagonal input. The common phase cannot resolve the imaginary part of the coherence in this setting.

**Tolerance and a count target.** If the unfiltered input has mass $`\ell<1`$ outside the two-mode product window, projection and renormalization change its outcome law by at most $\sqrt\ell$ in TV. To prove this, purify the state, project the purification and normalize. The overlap is $\sqrt{1-\ell}$, so the difference of the two pure projectors has eigenvalues $\pm\sqrt\ell$ on their span. Any event probability changes by at most that amount. Conditioning the measured outcomes on return probability $`m>0`$ enlarges the TV bound to at most $\sqrt\ell/m$ provided the projected return has positive probability. Indeed on the accepted set the sum of absolute differences plus the absolute success-mass difference is at most twice the original TV. Thus for a separable state $C\le D+2\sqrt\ell/m$, where $D$ is measured conditionally in the off window. Independent bounds on $\ell$ and $m$ would be needed to use this correction.

For exact input support, freeze the simple test $`\widehat C-\widehat D>1/4`$. Take 256 independent accepted pairs per setting with stable preparation and the specified acceptance. The range lengths are 2 and 1. Applying the preceding exponential argument to the difference of independent means bounds the false-positive probability by $`\exp[-2(256)(1/4)^2/5]<0.01`$. For the ideal heralded plus state $(|01\rangle+|10\rangle)/\sqrt2$ and $g=0.55$, Eq. (5) gives acceptance greater than 0.547 and $`C>0.679`$ with $D=0$. The miss probability is at most $`\exp[-2(256)(0.4)^2/5]<10^{-6}`$. The verifier brackets both Bessel values by alternating partial sums and checks the exponential inequalities by rational lower bounds for the positive series. These are projected performance guarantees under the stated hypotheses. No such trials are claimed.

### Unequal drives and a test that counts every herald

The inequality in (4) remains **necessary** when the two arm strengths differ and both are in $[0,0.57]$, even with arbitrary relative phase offsets. Assume the common phase is still uniform conditional on the strengths and offsets, independently of the fixed state. In each arm $j$ define $`z_j=(a_j^2-h_j^2)/s_j`$ and $`t_j=2a_jh_j/s_j`$. On this interval $`a_j\ge1-g_j^2>g_j\ge h_j\ge0`$ by the series, so $`z_j,t_j\ge0`$ and $`z_j^2+t_j^2=1`$. At fixed settings the double-return probability is $`s_A s_B`$ and the conditional correlation is

```math
 z_Az_B Z_0 + 2t_A t_B\mathrm{Re}(e^{{\rm i}\Delta}\rho_{01,10})
```

for the signed phase difference $\Delta$. By Cauchy–Schwarz the two nonnegative coefficients $`z_Az_B,t_A t_B`$ sum to at most one. For PPT states this is a convex combination of $Z_0$, a point in $[-2b,2b]$, and zero. Averaging with the success weights preserves (4). The upper bound $C\le D$ follows as before. A restriction on the signs matters because flipping just one arm can turn unequal labels into equal ones.

There is also a version without conditioning on return. Record $S=+1$ for equal returns, $-1$ for unequal returns, and **zero for every other heralded trial**. Require an independent herald before the setting, exact two-mode inputs and reliable classification, including equal versus unequal returns. Then $\mathbb E S\le D$ for separable states since $`s_A s_B\le1`$ and $D\ge0$. This unnormalized inequality even survives correlations between drive parameters and a classical source label if every label has a separable conditional state, the off and on ensembles have identical label weights and the conditional common phase is uniform. This last null concerns the conditional states. It does not reduce to testing the averaged state if a device can access a hidden label.

With 512 independent heralds per setting, reject for $`\widehat S-\widehat D>0.2`$. The preceding tail formula gives size below 0.001. At the same ideal plus state and equal $g=0.55$, $`\mathbb E S>0.547\cdot0.679>0.37`$, giving miss probability below 0.003. Out-of-window events are kept in this calculation. Uncontrolled misclassification or selective losses within the return window still require separate bounds.

## 7. What remains open

The [quantum-limit microscopy analysis by Koppell et al.](https://doi.org/10.1063/5.0086148) motivates electron metrology. The [argon photo-double-ionization study](https://doi.org/10.1103/x7zf-dx8m) uses time-domain interference, and the [atomic-pair proposal](https://arxiv.org/abs/2604.22974) supplies a theoretical heralded target. None of these is used as a run of either test. The new comparison here is a certified interval for distances to a **specified projection of measured histograms** after allowing every separable state in the stated model. It is not a universal limit on the beam or an inference from a best-fit state. I make no priority claim.

A demonstration still requires physical channel preparation, calibrated common modulation, verified input support or a leakage budget, a validated acceptance and detector model and fresh uncertainty-controlled measurements. The source's conclusions about the absence of significant experimental evidence are not overturned.

## Appendix. Complete integer certificate

All cell arrays are row-major. The amplitudes, ratios, scales and index order are specified above. The accompanying Python 3 standard-library verifier evaluates this certificate offline without optimization or floating-point decisions on any inequality. Run `python3 verify_all.py` for the embedded tables, or append the original archive or NPY path for the data audit. The captured output uses the no-argument form. The two intentional failures are checked by explicit exceptions. No search routine or solver is trusted.

### A

```text
0 0 43 598 657 280 1363 2583
0 34 58 945 1434 4466 6971 1228
43 58 354 6343 44561 28619 3964 300
598 945 6343 12712 266671 40920 1545 700
657 1434 44561 266671 10770 3876 734 677
280 4466 28619 40920 3876 518 75 161
1363 6971 3964 1545 734 75 72 60
2583 1228 300 700 677 161 60 62
```

### B

```text
14 126 888 2871 5011 5603 7163 6505
126 718 3738 16358 38442 31033 18397 6245
888 3738 17598 72974 192092 109679 30135 5281
2871 16358 72974 184420 372810 174337 34301 5020
5011 38442 192092 372810 222784 84706 15859 2755
5603 31033 109679 174337 84706 19380 3679 1201
7163 18397 30135 34301 15859 3679 758 360
6505 6245 5281 5020 2755 1201 360 216
```

### RAW

```text
42 642 1000 -625 1000 994 990 1000
642 969 1000 -362 1000 848 866 864
1000 1000 1000 -375 1000 878 892 893
-625 -362 -375 -1000 368 235 266 132
1000 1000 1000 368 1000 1000 1000 1000
994 848 878 235 1000 1000 999 1000
990 866 892 266 1000 999 995 1000
1000 864 893 132 1000 1000 1000 1000
```

### EVEN

```text
1000 1000 1000 -474 312 1000 1000 1000
1000 1000 1000 -229 415 1000 1000 1000
1000 1000 1000 -219 400 1000 1000 1000
-474 -229 -219 -1000 -164 400 415 312
312 415 400 -164 -1000 -219 -229 -474
1000 1000 1000 400 -219 1000 1000 1000
1000 1000 1000 415 -229 1000 1000 1000
1000 1000 1000 312 -474 1000 1000 1000
```

### NARROW

```text
-42 -76 90 -1000 1000 914 -1000 1000
-76 -281 -87 -1000 787 568 -1000 595
90 -87 135 -1000 827 630 -980 667
-1000 -1000 -1000 -1000 1000 758 -845 828
1000 787 827 1000 800 948 -713 1000
914 568 630 758 948 1000 -686 1000
-1000 -1000 -980 -845 -713 -686 -1000 646
1000 595 667 828 1000 1000 646 1000
```

### Main coherences in billionths

```text
0 -29914 -28037 658249 -294007 -2790950 63052 -29982 60227 605708
951039 620452 -444852 -1960894 -28014 605995 3573403 -4114482 3972728 -1060703
455575 658664 947264 -4113039 -51132820 9855252 59544 -828620 -295512 623925
3971145 9858052 1026873 712806 29127 -2791416 -446288 -1061425 52905 712806
-5175 121422 61762 -1962305 454396 -828620 27646 119635 -69360 -3980
-61495 527963 -1522178 -2189404 9620066 -60966 705757 -799418 5556001 1386204
-2553320 527889 -802026 1637520 -13974667 -1530348 354769 -1521524 5585588 -13947758
-6987236 464958 -696101 -2184318 1387351 -1534696 404978 848505 -83958 9619621
-2557905 349756 -696101 -60557 163250 -628673 904192 -586156 -2842649 -6331179
903891 836483 -2968356 4268406 -917548 -585003 -2995883 721973 3730325 -717884
-2859674 4291779 3718636 -1697037 -828620 -6337989 -931786 -738697 -828620 507444
602867 144411 1524657 -2589798 141801 954548 -1095948 -3093511 1540449 -1067390
1765236 -476528 -2581604 -3125504 -460491 809201 89710 -406691 492216 -408215
-2433988 -732427 494055 -755993 -308835 165193 -485508 -493374 303604 182010
```

### Reflected coherences in millionths

```text
0 0 0 0 0 0 0 0 0 0
4 -143 -2910 0 0 0 3139 555 6524 -143
0 0 4 555 -54657 555 4 0 0 -143
6524 555 3139 0 0 0 -2910 -143 4 0
0 0 0 0 0 0 0 0 0 0
0 0 0 665 1 0 0 576 2537 -667
665 0 576 -5698 10009 2537 0 0 2537 10009
-5698 576 0 665 -667 2537 576 0 0 1
665 0 0 0 0 0 0 0 -704 390
0 -1393 115 2464 -704 0 115 9199 115 0
-704 2464 115 -1393 0 390 -704 0 0 0
0 0 6516 -7476 0 -3227 1046 6516 6516 1046
-3227 0 -7476 6516 0 0 0 0 2243 0
-5527 0 2243 0 0 0 0 0 0 -1511
```

### Separable tiles

```text
[3,47132,60,48] [14,-12439,-48,48] [29,232859,-72,-384] [71,-520721,16,72]
[17,-12943497,36,-192] [21,27699,-48,36] [29,86460,-96,-384] [10,316572,-24,12]
[6,-299336,48,12] [44,-13056,36,-18] [45,-15506,-16,16] [26,45029,16,-60]
[35,-1131792,18,-48] [24,-98620,12,-16] [31,-2388834,-48,24] [23,-914871,-36,-120]
[23,-12703792,-36,-192] [42,-515014,-48,-16] [38,45022,-16,-60] [22,335419,24,12]
[16,546178,12,-16] [42,-269372,-36,12] [12,-1073407,-24,12] [25,-1877835,48,18]
[27,-238842,16,12] [25,-512203,48,24] [57,-306347,-24,-192] [37,-155955,-48,24]
[3,60250,48,48] [66,298431,-24,36] [36,-1073414,24,12] [27,-431911,12,12]
[20,-16661,-36,-18] [62,-442645,18,-384] [21,45165,-60,36] [44,-3803,24,-18]
[6,-269177,36,-16] [27,-17553,16,16] [17,-1114065,48,-192] [31,-2020389,-60,24]
[76,-520721,-16,72] [45,-240317,-16,12] [25,-3911953,60,24] [5,-205980,-18,-60]
[23,-1140289,-48,-192] [84,6364,12,-24] [42,-30190,-48,12] [2,-12439,48,48]
[31,-1892679,-60,18] [57,-1021088,-24,-384] [82,-11246,12,-192] [35,-205280,18,-60]
[48,27771,12,12] [48,41657,12,16] [43,-11213,16,48] [37,-159570,-36,24]
[13,-10028,-16,48] [70,-17929,12,-384] [22,944821,24,-16] [21,105907,-48,48]
[30,9004367,-24,-24] [11,89142,96,-384] [19,-271071,48,36] [17,-705152,36,-120]
[10,876932,-24,-16] [37,-406728,-48,36] [81,297219,24,36] [57,-414386,-18,-384]
[18,9004670,24,-24] [5,-1131232,-18,-48] [3,70897,48,36] [19,-290921,48,24]
[56,3934,12,120] [11,229250,72,-384] [6,-246015,48,-16] [62,-278717,24,-192]
[72,-11246,12,-192] [24,-6380918,12,-18] [10,93313,-18,-16] [45,-432375,12,12]
[19,-160544,36,36] [43,-568440,16,36] [62,-1048090,24,-384] [13,-569612,-16,36]
```
