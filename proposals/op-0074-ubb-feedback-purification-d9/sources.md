# Proofs and literature notes for #12482 (OP-0074)

Rates are in units of $\gamma$. Write $\tau=\gamma t$, put $\lambda_0\ge\cdots\ge\lambda_{D-1}$, and use a dot for $d/d\tau$. The initial eigenvalues are strictly decreasing and positive. We take the supremum over predictable UBB controls of $\liminf_{t\to\infty}[-\log \mathbb E L(t)]/(\gamma t)$. Expectations here average over measurement records. A mixture in the finite problem specifies time fractions.

## 1. The 2011 result and the question it leaves

Combes and Wiseman [6] already report **quadratic scaling**. The following locations refer to [arXiv:1105.0961v2](https://arxiv.org/abs/1105.0961v2), the version identified as published in the arXiv record.

- [Sections IV A–B](https://arxiv.org/pdf/1105.0961#page=10) give the exact UBB impurity equation (29), summarize the earlier bounds (32) and construct a protocol that permutes the state eigenvalues before applying the quantum Fourier transform (QFT).
- [Section IV C, pp. 13–14](https://arxiv.org/pdf/1105.0961#page=13) distinguishes the analytical lower bound $2(D+1)/3$ in (45), the QFT upper estimate $4/[1-\cos(2\pi/D)]\sim 2D^2/\pi^2$ in (48)–(49), and the numerical results in Fig. 14. Fitting only the quadratic term gives $0.19D^2$ in (50). The abstract and introduction already identify $O(D^2)$ as attainable.
- [Section VI, pp. 16–18](https://arxiv.org/pdf/1105.0961#page=16) changes the optimization. Just after (55), the authors use the binary state $\rho_2$ to bound the speed-up for a four-level example. The [paragraph spanning the two columns of p. 17](https://arxiv.org/pdf/1105.0961#page=17) describes a nonexhaustive numerical search for $2\le D\le10$. It explicitly assumes that the agreement between the binary prediction and the QFT simulations extends to other complementary bases. This lets the authors optimize a single matrix element. They report $D^2/2$ for even $D$ and $(D-1)^2/2$ for odd $D$ in connection with [Fig. 19](https://arxiv.org/pdf/1105.0961#page=18). The figure labels the objective as asymptotic speed-up. The conversion from a matrix element to that objective is the assumption at issue here.

To see the distinction, put $w_{ij}=|X_{ij}|^2$ in a UBB eigenframe of the state. Equation (29) gives

```math
-\frac{\dot L}{L}
=8\,\frac{\sum_{i<j} w_{ij}\lambda_i\lambda_j}
          {\sum_{i<j}\lambda_i\lambda_j}
\le 8\max_{i<j} w_{ij}.
```

The fictitious state in [6, Sec. IV C 2] is $\rho_2=\operatorname{diag}(1-\Delta',\Delta',0,\ldots,0)$ with the same impurity in the high-purity regime. Putting its two nonzero eigenvalues on a heaviest edge makes the inequality an equality. The odd-dimensional trend gives $32=8\cdot4$ at $D=9$. We use the trend as reported, without assuming an exact maximizing matrix exists with that weight. A small tail can contribute very little to the instantaneous impurity while constraining its future decay. The next section quantifies this effect for **every** UBB control. The relevant approximation is the binary substitution in IV C 2 and VI, distinct from the truncation for commuting measurements in Sec. III.

## 2. A full-rank obstruction independent of eigenvalue gaps

For a complex Hadamard matrix $H$ (entries of modulus one and $H^\dagger H=DI$), the equally spaced levels $x_r=r-(D-1)/2$ can be assigned to its rows in any order. In the state's eigenframe,

```math
X_{ij}=\frac1D\sum_r x_r\overline{H_{ri}}H_{rj},\qquad
A=\frac{D^2-1}{24},\qquad W(I)=\sum_{\substack{i<j\\i,j\in I}} w_{ij}.
```

Unbiasedness gives $X_{ii}=0$ and $\langle X\rangle=0$. Every row of $w$ sums to $(X^2)_{ii}=D^{-1}\sum_r x_r^2=2A$, taking $w_{ii}=0$. The total edge weight is $DA$. Removing any $q$ vertices with index set $J$ leaves $(D-2q)A+W(J)$. In particular **every** set of size $D-1$ has weight $(D-2)A$.

**Lemma.** Let $P_I=\prod_{i\in I}\lambda_i$ and $e_m=\sum_{|I|=m}P_I$. Pathwise, including at repeated eigenvalues,

```math
\dot e_m=-8\sum_{|I|=m}W(I)P_I. \tag{1}
```

*Proof.* Use the sum of principal minors of order $m$, a polynomial invariant under unitary basis changes. At each Itô step freeze a current UBB eigenframe before the increment. The diagonal drift is $-2\sum_jw_{ij}(\lambda_i-\lambda_j)$, the diagonal noise vanishes, and $d\rho_{ij}\,d\rho_{ji}=2w_{ij}(\lambda_i+\lambda_j)^2d\tau$ for $i\ne j$. In the determinant expansion at a diagonal matrix only diagonal drifts and transpositions of two noise entries survive. For a pair in $I$ the sum of those contributions is

```math
2w_{ij}\big[(\lambda_i-\lambda_j)^2-(\lambda_i+\lambda_j)^2\big]
P_{I\setminus\{i,j\}}\,d\tau=-8w_{ij}P_I\,d\tau.
```

If exactly one endpoint belongs to $I$, its drift cancels against the drift for the minor with the endpoints exchanged. This proves (1) without division by a gap or an eigenvalue. Unitary changes of frame leave $e_m$ unchanged. ∎

For $m=2$ this recovers [6, Eq. (29)] because $2e_2=L$. For $m=D$ it gives $\det\rho(\tau)=\det\rho(0)e^{-8DA\tau}$, so rank cannot drop at finite time. For $D\ge3$ set $m=D-1$ to obtain

```math
e_{D-1}(\tau)=e_{D-1}(0)e^{-8(D-2)A\tau}.
```

Since $\sum_i\lambda_i^2\le\lambda_0$, we have $\lambda_i\le1-\lambda_0\le L$ for $i>0$. Each term in $e_{D-1}$ contains at least $D-2$ such factors and any remaining factor is at most one. Thus $e_{D-1}\le D L^{D-2}$ and

```math
L(\tau)\ge\left(\frac{e_{D-1}(0)}{D}\right)^{1/(D-2)}
             e^{-8A\tau},\qquad S(D)\le8A=\frac{D^2-1}{3}. \tag{2}
```

The prefactor is positive and independent of the record. Taking the expectation therefore gives the same bound on the mean. In fact rank at least $D-1$ suffices for (2).

**Nine levels.** $W(I)=70/3$ for $|I|=8$, hence $e_8(\tau)=e_8(0)e^{-560\tau/3}$. A rate of $32$ would require $7\cdot32=224>560/3$ in the exponent of the seventh power of the mean impurity, contradicting (2). Equivalently $\mathbb E L\ge(e_8(0)/9)^{1/7}e^{-80\tau/3}$. At rank two $e_8(0)=0$, so the argument has no positive prefactor. Taking a rank-two limit first loses the constraint. This explains why an instantaneous estimate can exceed the asymptotic ceiling.

**Four-level cross-check.** Equation (55) of [6] has a pair of weight one. The binary rate on that pair is $8$, whereas (2) gives at most $5$ for full rank. The verifier tests both calculations with the same basis. This distinction does not require extrapolating a trend in $D$.

**Comparison with [5].** The determinant alone gives $\det\rho\le L^{D-1}$ and hence $S\le 8DA/(D-1)=D(D+1)/3$, or $30$ at $D=9$. This agrees with the unit-efficiency specialization of the determinant bound in [5, Eqs. (1), (4)–(5), (13), (15)]. Their accumulated action is $2\gamma t$, their variance is $2A$, and the moment order here is one. The extra UBB information used for (2) is the constancy of every row sum, which fixes $e_{D-1}$ as well as the determinant.

## 3. Equivalence to a finite mixture

Use $W(M)$ for the weight of the first $M$ columns in an ordered triple (Hadamard matrix, level assignment, column order). Let $\mathcal C$ be the convex hull of the resulting arrays $w$, and put

```math
v=\max_{w\in\mathcal C}\ \min_{2\le M\le D}\frac{W(M)}{M-1}.
```

The matrix set is closed in a compact torus, and there are finitely many permutations. Its image and the convex hull are compact in finite dimensions. A maximum exists and Carathéodory's theorem gives finite mixtures. Applied to the seven prefix weights alone at $D=9$, this gives a certificate with at most eight triples whenever the inequalities are feasible.

**Theorem.** $S(D)=8v$ for any fixed full-rank initial state with simple spectrum.

### Necessity

At a simple spectrum, second-order perturbation of the eigenvalues gives

```math
\dot\lambda_i=\sum_{j\ne i}w_{ij}
\left[-2(\lambda_i-\lambda_j)+2\frac{(\lambda_i+\lambda_j)^2}{\lambda_i-\lambda_j}\right]
=8\sum_{j\ne i}w_{ij}\frac{\lambda_i\lambda_j}{\lambda_i-\lambda_j}. \tag{3}
```

There is no diagonal noise. For $F_M=\sum_{i<M}\log\lambda_i$ each internal pair contributes $-8w_{ij}$ and each crossing pair contributes $8w_{ij}\lambda_j/(\lambda_i-\lambda_j)\ge0$ with $i<M\le j$. Thus $\dot F_M\ge-8W(M)$ between collisions.

**Ties.** Here is an integrated justification that also covers protocols with spectral degeneracies. For an integer $p\ge1$, replace $F_M$ by

```math
F_{M,p}=\frac1p\log Z,\qquad Z=\sum_{|I|=M}P_I^p=e_M(\rho^p).
```

This smooth function on positive matrices has zero diffusion in a UBB frame. Give each $I$ probability $P_I^p/Z$. In (3), an internal pair contributes $-8w_{ij}\Pr(i,j\in I)$ to $\dot F_{M,p}$. Pair the terms with exactly one endpoint by writing their common other indices as $K$. For $a=\lambda_i$, $b=\lambda_j$ their combined contribution is

```math
\frac{8w_{ij}P_K^p}{Z}\,ab\,\frac{a^{p-1}-b^{p-1}}{a-b}\ge0.
```

The quotient extends continuously at $a=b$ (it is zero for $p=1$). The matrix Itô drift of $F_{M,p}$ is continuous in a fixed diagonal frame, so the identity extends to tied spectra by taking diagonal perturbations in that frame. Full rank at finite times follows from (1).

Integrate $\dot F_{M,p}\ge-8\mathbb E_I W(I)$. As $p\to\infty$, $F_{M,p}\to F_M$ and the subset weights concentrate uniformly on the products of maximal value. The limiting distribution is exactly that of the first $M$ positions when ties in decreasing order are broken uniformly. The **same** random ordering works for all $M$. Since $0\le W(I)\le DA$, bounded convergence gives

```math
F_M(\tau)\ge F_M(0)-8\int_0^\tau W_u(M)\,du
```

with tie-averaged prefix weights. On any fixed record the time average is in $\mathcal C$. For at least one $M$ its prefix weight is at most $(M-1)v$. Since $F_M(\tau)\le(M-1)\log\lambda_1(\tau)$, this gives

```math
L(\tau)\ge\lambda_1(\tau)\ge
\left(\min_{2\le M\le D} e^{F_M(0)/(M-1)}\right)e^{-8v\tau}.
```

The minimum makes the constant independent of the record and time. Hence $S(D)\le8v$.

### Sufficiency

For a feasible averaged array write $r_0=0$, $r_i=\sum_{j<i}w_{ij}$ and $B_m=\sum_{i=1}^m r_i=W(m+1)\ge mv$ (also $B_0=0$).

1. **Order the rates.** Minimize $\sum_i r_i^2$ over the compact feasible set. If $r_i>r_{i+1}$, the constraint at $i$ must be slack, since $B_i=iv$ implies $r_i\le v\le r_{i+1}$. Swap those two labels with small probability $h$. Only $B_i$ changes, falling by $\delta=h(r_i-r_{i+1}+w_{i,i+1})>0$. This transfers $\delta$ from $r_i$ to $r_{i+1}$, decreasing the objective while preserving feasibility. Thus $r_1\le\cdots\le r_{D-1}$ and $r_1\ge v$.
2. **Separate the rates.** Mix in weight $\varepsilon\in(0,1)$ of the uniform average over column permutations of a single basis. Its off-diagonal weights are $b=2A/(D-1)$ and its rates are $ib$. For the new averaged array, $r_1\ge(1-\varepsilon)v$ and $r_{i+1}-r_i\ge\varepsilon b$, including $i=0$.
3. **Prepare large gaps.** First use the uniform average. Write $y_i=\log\lambda_i$, and let $g=y_i-y_{i+1}$ be a smallest adjacent gap. Put $\phi(d)=1/(1-e^{-d})$. In (3) the pair contributes $8b(2\phi(g)-1)$ to $\dot g$. Each outside index above or below the pair subtracts $8b[\phi(d)-\phi(d+g)]$, where $d$ is its distance in log coordinates from the nearer endpoint. On each side the distances are at least $g,2g,\ldots$ in order. Convexity and monotonicity of $\phi$ bound the sum of the brackets on each side by $\sum_{k\ge1}[\phi(kg)-\phi((k+1)g)]=\phi(g)-1$. Thus every minimizing gap grows at least at rate $8b$, as does the minimum almost everywhere. Any finite target gap is reached in finite time.
4. **Use finite switching.** For any instantaneous array $u$ in a region with all gaps at least $G>0$, (3) gives

```math
|-\dot y_i-8r_i(u)|\le E_G=\frac{16A}{e^G-1}.
```

Indeed each ratio differs from its large-gap limit by at most $1/(e^G-1)$ and the row sum is $2A$. Choose $E_G<4\varepsilon b$. Prepare gaps larger than $G+1$. In the preparation stage the uniform averaged evolution can be approximated on that finite interval by cycling its finitely many arrays. On a neighborhood of the averaged path the vector fields are bounded and Lipschitz since gaps stay positive. Linearity in the array gives a one-cycle error $O(h^2)$ for period $h$, hence $O(h)$ accumulated error on the fixed interval by the Lipschitz estimate. Targeting $G+2$ leaves room for this approximation.

Now repeat the mixture from step 2 with period $h$, using its probabilities as fractions of each cycle. Choose $2h(16A+E_G)<1$. No gap can shrink by one during a cycle starting above $G+1$, since $|\dot y_i|\le16A+E_G$ until the first exit. At cycle end every gap has increased by at least $h(8\varepsilon b-2E_G)>0$. This proves invariance for all cycles without an infinite-time averaging assumption. Over each cycle $-y_1$ grows by at least $h[8(1-\varepsilon)v-E_G]$. The partial-cycle error is bounded and $L\le2(1-\lambda_0)\le2(D-1)\lambda_1$. The array schedule gives deterministic eigenvalue dynamics under feedback tracking the eigenframe. Taking $\varepsilon$ arbitrarily small and $G$ sufficiently large proves $S(D)\ge8v$. ∎

The result concerns a supremum. A finite mixture at the boundary certifies that rates arbitrarily close to it are feasible. For $D=2$ the sole weight is $1/4$ and $S(2)=2$. For $D\ge3$, $W(D-1)=(D-2)A$ forces $v\le A$, while the $M=D$ constraint at $v=A$ is automatic.

**Two disjoint sets at $D=9$.** Removing the last four columns gives $W(5)=A+W(\text{last four})$. Thus $M=4,5$ require mean weights at least $3A=10$ on both the first and the last four. At least one triple must have their sum at least $20$. Ruling this out universally would prove strict inequality. Finding such a triple alone would leave the other constraints to check.

## 4. A proved large-$D$ lower bound

Let $H_{rk}=e^{2\pi i rk/D}$ and assign the levels in order of increasing even indices followed by decreasing odd indices, subtracting $(D-1)/2$ from each index. This reorders **measurement levels on rows**. In [6, Sec. IV] the QFT uses the usual level order and permutes **state eigenvalues on columns**. In particular its bound (48) is specific to those Fourier weights.

For the row order here, put $c_1=|D^{-1}\sum_{r=0}^{D-1}x_r e^{2\pi i r/D}|^2$. Consecutive columns all have this weight. Taking the natural column order, every prefix contains a path with $M-1$ such edges. Section 3 gives $S(D)\ge8c_1$.

For $u\in[0,1]$ define $f(u)=2\min(u,1-u)-1/2$. The uncentered row indices are $2r$ for $r<\lceil D/2\rceil$ and $2(D-r)-1$ thereafter. Hence $|x_r/D-f(r/D)|=1/(2D)$ for both parities. Riemann sums give

```math
\lim_{D\to\infty}\frac{1}{D^2}\sum_{r=0}^{D-1} x_r e^{2\pi i r/D}
=\int_0^1 f(u)e^{2\pi i u}\,du
=2\int_0^{1/2}(2u-1/2)\cos(2\pi u)\,du
=-\frac{2}{\pi^2}.
```

Thus $c_1/D^2\to4/\pi^4$ and

```math
\liminf_{D\to\infty}\frac{S(D)}{(D^2-1)/3}\ \ge\ \frac{96}{\pi^4}
=0.98553\ldots .
```

This is a proof for full-rank initial states. The limiting constant is for the construction and need not be optimal. It implies at least 98.5% of the ceiling for all sufficiently large $D$.

## 5. Finite examples and numerical evidence

**$D=9$ (certified).** The row levels are $(-4,-2,0,2,4,3,1,-1,-3)$. The verifier constructs the weights in $\mathbb Q(e^{2\pi i/9})$, checks that they depend only on cyclic distance, proves $c_1>26337/8000$ and checks all seven inequalities with that rational threshold. Hence $26.337<8c_1\le S(9)\le80/3$. Numerically $8c_1\approx26.337041$.

**$D=3,4$.** At three levels every edge has weight $1/3$. At four levels use $F_2\otimes F_2$ with levels $(3/2,1/2,-1/2,-3/2)$ and column order $(0,2,3,1)$, where $F_d$ denotes the unnormalized Fourier matrix.

**$D=5$.** All complex Hadamards of this order are equivalent to $F_5$ by Haagerup's theorem as quoted in [3]. Row and column phases leave weights unchanged. Each nonzero column difference permutes the fifth roots, so the heaviest possible edge is the largest $c_1$ over the 120 level orders. For a permutation $x$ of $(-2,-1,0,1,2)$ let $R_j=\sum_k x_k x_{k+j\bmod 5}$. Expanding the modulus gives $25c_1=10-(R_1+R_2)/2+(R_1-R_2)\sqrt5/2$. Since $R_1+R_2=-5$, the verifier compares the rational coefficients of $\sqrt5$ exactly. The maximum $c_1=(25+11\sqrt5)/50<1$ bounds $v$ above by the $M=2$ constraint and below by the path construction. Hence $S(5)=4+44\sqrt5/25$.

**$D=6,7$.** The function `example` in `verify_proposal.py` gives the complete certificates. At six levels use $F_2\otimes F_3$ with two assignments $\pm1/2+\{2,0,-2\}$ and $\pm3/2+\{1,0,-1\}$ and their specified orders, each for half the time. At seven levels use a sixth-root matrix with one level assignment, averaging a column order and its reverse. The checker verifies each matrix and every constraint.

**Exploratory results from the original submission.** The reported joint search at nine levels gave $v/A\approx0.9906195$ in the best of five seeded runs, or a candidate rate near $26.4165$. For the two sets of four, 10,002 starts near the Fourier matrix and 2,143 random starts gave the same best sum to six decimals, $19.828835$. The displayed Fourier construction gives about $19.828707$. At $D=8,10$ the search reached $v/A=1$ within rounding, and at $D=11$ it reached $0.99305$. These are historical floating-point results. The revised verifier checks the explicit Fourier example and the exact small-dimensional certificates. It does not rerun those searches.

## 6. Literature audit

Numbering follows the proposal. Equation and figure numbers refer to the linked preprints.

| Source | Relevance to this problem |
|---|---|
| [1] J. Combes, H. M. Wiseman, K. Jacobs and A. J. O'Connor, [Phys. Rev. A **82**, 022307 (2010)](https://doi.org/10.1103/PhysRevA.82.022307), [arXiv:1005.4230v2](https://arxiv.org/pdf/1005.4230) | Measurement-only rate (23), UBB equation (25), lower bound (28), large-$D$ upper estimate (39)–(41). The discussion predates [6]. |
| [2] A. Shabani and K. Jacobs, [Phys. Rev. Lett. **101**, 230403 (2008)](https://doi.org/10.1103/PhysRevLett.101.230403), [arXiv:0803.2705v2](https://arxiv.org/pdf/0803.2705) | Strong feedback near purity with broader choices of control. Equation (12) has the pair dynamics used in (3) in a particular example. |
| [3] W. Tadej and K. Życzkowski, [Open Syst. Inf. Dyn. **13**, 133–177 (2006)](https://doi.org/10.1007/s11080-006-8220-2), [arXiv:quant-ph/0512154v2](https://arxiv.org/pdf/quant-ph/0512154) | Section 5.5 reports Haagerup's order-five theorem. Section 5.9.1, Eq. (127), describes the four-parameter Fourier family at order nine. The order-five result is cited through this guide. |
| [4] J. Combes and K. Jacobs, [Phys. Rev. Lett. **96**, 010504 (2006)](https://doi.org/10.1103/PhysRevLett.96.010504), [arXiv:quant-ph/0508007](https://arxiv.org/abs/quant-ph/0508007) | Earlier rapid state reduction protocol and achievable speed-up. |
| [5] J. Liu, Z. Wang, F. Li and D. Ma, [Efficiency-Induced Freezing in Quantum-State Purification](https://arxiv.org/pdf/2607.07434), arXiv:2607.07434v2 (2026) | Primarily treats measurement loss. Its full-rank determinant comparison also applies at unit efficiency, as explained in section 2 above. |
| [6] J. Combes and H. M. Wiseman, [Maximum Information Gain in Weak or Continuous Measurements of Qudits: Complementarity Is Not Enough](https://doi.org/10.1103/PhysRevX.1.011012), Phys. Rev. X **1**, 011012 (2011), [arXiv:1105.0961v2](https://arxiv.org/pdf/1105.0961) | Primary source checked for this revision. See sections 1–2 above for the different roles of Figs. 14 and 19 and section 4 for the different level assignment. |

**Measurement-only convention.** The exponential rate in [1, Eq. (23)] and [6, Eq. (20)] holds for every fixed full-rank initial state. In the measurement basis the unnormalized fixed-observable update is $B=K\rho(0)K^\dagger$ with diagonal $K$ under a common reference measure, and record density $\operatorname{Tr} B$ relative to it. The mean impurity integrates $2e_2(B)/\operatorname{Tr}B$. If $aI\le\rho(0)\le bI$ with $a>0$, then $aKK^\dagger\le B\le bKK^\dagger$. Ordered eigenvalue monotonicity bounds the integrand above and below by positive constant multiples of the maximally mixed one. This preserves its exponent.

For completeness the maximally mixed exponent can be checked without truncating the spectrum. With $\tau=\gamma t$, the integrated signal $y$ for level $x_r$ has Gaussian density $g_r$ of mean $2\sqrt{2}x_r\tau$ and variance $\tau$ (the fixed-level signal follows from the measurement equation, or [6, Sec. III A] after rescaling). The record density is $\sum_r g_r/D$ and the posterior weights are $g_i/\sum_r g_r$. Thus

```math
\mathbb E L=\frac{2}{D}\int_{\mathbb R}
\frac{\sum_{i<j}g_i(y)g_j(y)}{\sum_r g_r(y)}\,dy.
```

Each pair divided by the denominator is at most $\sqrt{g_i g_j}/2$, whose integral is $e^{-(x_i-x_j)^2\tau}/2$. For a lower bound take a fixed-width interval centered at the midpoint of two adjacent means. For large $\tau$ those two densities are the largest there, and their minimum is bounded below by a positive constant times $\tau^{-1/2}e^{-\tau}$. The corresponding pair divided by the denominator is at least that minimum divided by $D$. These two estimates give exponent one in $\tau$.

**Scope of the search.** The earlier screening was supplemented on 30 December 2026 with searches for rapid purification, unbiased or complementary bases, QFT feedback, higher-dimensional speed-up and full-rank purification bounds. The 2011 work corrects the original account of the scaling literature. I found no resolution of the nine-level equality in the sources checked. This is a limited literature finding.

## 7. Candidate format for a "yes" answer

The checker takes a JSON file. This abbreviated schema shows one component of a mixture. Supply nine complete rows and probabilities summing to one.

```json
{
  "D": 9,
  "n": 9,
  "protocol": [
    {
      "probability": "1/2",
      "matrix": [[0, 0, "... 9 entries per row, 9 rows ..."]],
      "levels": ["-4", "-2", "0", "2", "4", "3", "1", "-1", "-3"],
      "order": [0, 1, 2, 3, 4, 5, 6, 7, 8]
    }
  ]
}
```

- `n` fixes the root of unity $`\zeta=e^{2\pi i/n}`$.
- A matrix entry that is an integer $e$ means $`\zeta^e`$.
- A matrix entry that is a list `["c0","c1",...]` means $`\sum_kc_k\zeta^k`$ with rational $`c_k`$.
- `levels[r]` is the level of row $r$. `order` lists the columns from the largest eigenvalue to the smallest.
- Probabilities are rational strings that sum to 1. Use integer or fractional strings. JSON floating-point numbers are rejected.

The checker tests in exact arithmetic that every entry has modulus 1, that the columns are orthogonal, and that all seven conditions hold.

For a candidate, run `python3 -I -B verify_proposal.py --candidate FILE`. Equality is tested by cyclotomic reduction. For nonzero real differences the checker uses rational enclosures and rejects unresolved signs. The checker supports rational probabilities and a shared cyclotomic field with $1\le n\le5000$. Other exact proofs are welcome.

The default command is `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_proposal.py`. Part D evaluates the principal-minor Itô drift before the cancellations in (1), with rational arithmetic on $F_2\otimes F_2$ and $F_3\otimes F_3$. The second example tests the universal law with a different basis from the nine-level lower bound. No check presumes a matrix producing the reported $32$. The finite checks illustrate the identities. The universal and limiting claims rely on the proofs above.
