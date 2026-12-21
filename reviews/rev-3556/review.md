# Review of PC-90384, submission #3556

**Confirmed correct as a partial result.** I found no mathematical gap or incorrect numerical bound. The distinction that matters is which objects are separated. All translates of the seed must have pairwise mutually singular **modular** laws on **each** old line. The resulting partners have equal **full real** laws. Only the upper bounds give conclusions about the unrestricted problem.

I reviewed [issue #3556](https://github.com/OpenRSI-Foundation/physics-commons/issues/3556), the [pinned submission](https://github.com/DelicateNorman/pc-90384-height/tree/52714bb6b50319d991ed539dc96e335452ca2441) by Xinglang Zhang and Zhiqing Cui, and the prior work below. All proof line numbers refer to the [pinned Markdown](https://github.com/DelicateNorman/pc-90384-height/blob/52714bb6b50319d991ed539dc96e335452ca2441/submission/proof.md). The [eight-page PDF](https://github.com/DelicateNorman/pc-90384-height/blob/52714bb6b50319d991ed539dc96e335452ca2441/proof.pdf) has the same statements and argument, one section per page. The issue and guide describe the same scope. There is no official problem checker.

## What the result establishes

| Claim | Finding |
|---|---|
| Four distinct lines and $K=3^b$, $b\ge1$ | There are $2^b$ orthonormal Schwartz partners exchanged in pairs by reflection. Each costs $`<2628\pi F`$, where $`F=\max(K/\mu_1,K^2/\mu_2)`$ counts the first two gaps **with multiplicity**. |
| Lower bounds for four lines | For separated balanced rows each energy is $\ge\pi F/6$, even with free choice of exceptional line. For any separated pair, arbitrary offsets and coefficients give $\ge\pi/\mu_1$ per state. |
| Fixed exceptional line, $m\ge2$ old lines, finite $H$ | For $B^2=\max(K^2H,K/\nu)$ the balanced lower bound is $\pi B^2/3$. Some balanced construction costs $`<146\pi m^2 B^2`$. Every separated pair with $J$ available offsets costs at least $\max(\pi J^2H/2,\pi/\nu)$ per state. |
| Four old lines and a fifth exceptional line | The height estimates (10) and both asymptotic orders are valid. Neither example gives a lower bound on arbitrary exact partners. |

The matching orders are for the infimum within the indicated model, with constants allowed to depend on $m$. Attainment is proved for the **height**. The energy comparison requires no energy minimizer.

## Line-by-line mathematical audit

### Pages 1–2. Statements and hypotheses

- **1–16.** The oscillator form uses $[Q,P]=i$ and no factor $1/2$. A nonzero rescaling of a line representative just rescales the outcome. All six sines are positive. The upper and lower constants are derived below from (4) and (5).
- **18.** In the first example $\mu_1=\sin\varepsilon$ and $\mu_2=\sin(\pi/4-\varepsilon)$ stays bounded below by $\sin(\pi/8)$. In the second there are two edges of sine $\sin\varepsilon$. The orders stated follow from $\sin\varepsilon\asymp\varepsilon$. The ratio of the first scale to the second is of order $\max(1/K,\varepsilon)$.
- **20–22.** The comparison with earlier work is accurate. See the source audit below.
- **28–37.** A positively oriented basis of a covolume-one lattice gives an $SL(2,\mathbb R)$ matrix with inverse sending its vectors to integer columns. The converse uses the inverse image of $\mathbb Z^2$. With two independent old lines, $H\ge1$, and $`\nu>0`$. Lines 141–151 justify the use of a minimum. The separation condition applies even to available offsets whose coefficient is zero.
- **39–58.** The shifts in a row commute since they lie on one line. The number of offsets is $K$, while the number of rows is $2^b$. Equations (4) and (5) have different quantifiers. For the optimized pair upper bound one may take $b=1$, hence $B^2=\max(9H,3/\nu)$. Together with $J\ge2$ in (5) this gives the claimed pair comparison when $J$ is free.

### Page 3. Why fragmented supports still cost energy

- **64–68.** Hermite rotations preserve the form and its domain. After rotation the seed is in $H^1(\mathbb R)$ with a continuous locally absolutely continuous representative. Directly from the displayed Weyl action,

```math
  W_{az}^*(Q,P)^tW_{az}=(Q,P)^t+\ell a(-z_2,z_1)^t.
```

  Thus the shift of $X_p$ is $\ell a\det(z,p)$ and its modular shift in turns is $a\det(z,p)$, including the sign. The argument shift in position has the opposite sign to the shift of the position mean. Since $\ell^2=2\pi$, the modular map in the rotated reading is $x\mapsto |p|x/\ell\bmod 1$.
- **68.** Pulling disjoint carriers back along this map gives disjoint real densities almost everywhere. Continuity excludes simultaneous nonzero values even at a single point. On the zero set, derivatives vanish at differentiability points that are accumulation points of zeros. Isolated zeros are countable. This deals also with positive-measure boundaries. Both the $Q$ and $P$ form products vanish almost everywhere in the rotated representation, which suffices by form invariance. No operator-domain assumption on $P^2$ is needed.
- **70–75.** A nonzero interval of length $L$ contributes strictly positive density on its image by the linear change of variable and periodization. An image covering the circle would contradict singularity for $J\ge2$. Otherwise the $J$ circular translates are disjoint up to endpoints. Their common length is at most $1/J$. For the closest two offsets, the same length is at most the shorter center distance $`\|\delta D\|_{\mathbb R/\mathbb Z}\le\delta|D|`$. These are bounds for each component individually. They survive taking suprema over subintervals, so even an initially unbounded component is excluded.
- **75–78.** Each component has finite endpoints and zero traces. Its length is bounded by both $\ell/(J|p|)$ and $\ell\delta d(z,p)$. The kinetic energy per unit mass on it is at least $\pi^2/L^2$ by the interval Dirichlet inequality. Sum over the countably many components, using unit total mass, and then maximize the bounds from the individual rotations. Since $\pi^2/\ell^2=\pi/2$, $`\max_i|p_i|^2\ge H`$ and $`\min_i d(z,p_i)=\nu`$, this gives exactly (6). The maxima can occur on different lines.
- **80–84.** Put $h'=W_{\bar a z}h$. The same packets are $`W_{(a_j-\bar a)z}h'`$ and have the same separation and minimum offset distance. Form orthogonality turns the output energy into a weighted sum. In the conjugation formula above the linear term averages to zero because $`\sum_j w_j(a_j-\bar a)=0`$. The quadratic coefficient is $\ell^2|z|^2=2\pi$. This proves (7) with $E(h')$, even with nonzero original means.

### Page 4. Weights, displacement cost and spacing

- **90–95.** Finite pairwise singularity permits simultaneous disjoint full-measure carriers. Measuring a carrier on any old line gives the corresponding coefficient weight, so equality of the full laws implies equality of the two weight vectors. For the two-row isometry $C$ with $`CC^*=I`$, $`C^*C`$ is a projection, hence $2w_j\le1$. Consequently $\sum w_j^2\le1/2$. The independent-copy variance formula gives $\mathrm{Var}(a)\ge\delta^2/4$. Applying (6) to the centered seed in (7) gives both $\pi J^2H/2$ and

```math
  \frac{\pi}{2}\left(\frac{1}{\delta^2\nu^2}+\delta^2\right)\ge\frac{\pi}{\nu}.
```

  This proves (5) without assuming equispaced offsets or strictly positive weights.
- **97.** Each digit row has norm one and the two signs have inner product $-1/4+1/2-1/4=0$. Reduction modulo three determines the lowest digit uniquely. Induction gives $3^b$ distinct indices in the interval with that many integers, so no terms collide. The tensor rows are orthonormal and have common columnwise moduli. Old-line densities are the sum of the packet densities times these weights. In the $X_z$ representation a factor has squared modulus $1/2+\sin^2(3^j\ell tx)$ independent of sign. This gives equality for every real spectral argument. Reflection sends $W_v$ to $W_{-v}$, hence sends $\sigma$ to $-\sigma$ for even $h$. There are no fixed sign strings.
- **99–103.** The mean index is zero and its variance is $\tfrac12\sum_{j=0}^{b-1}9^j=(K^2-1)/16$. Multiplication by $2\pi t^2$ gives (8). The packing term is $\pi K^2H/2$. Combining the other term of (6) with (8) yields

```math
  \frac{\pi}{2t^2\nu^2}+\frac{\pi(K^2-1)t^2}{8}
  \ \ge\ \frac{\pi\sqrt{K^2-1}}{2\nu}\ \ge\ \frac{\pi K}{3\nu},
```

  since $K\ge3$. Thus the lower half of (4) follows.
- **107–114.** The interval for $ktD_i$ has length $A/2$. From $B^2\ge K/\nu$, $`A\ge |p_i|/B=8me_i`$. In particular $`A/2>e_i`$, eliminating zero before counting returns. There are at most $\lfloor A+e_i\rfloor$ relevant positive integers, each removing length at most $2e_i$. The bad fraction is at most $`4e_i(1+e_i/A)\le(17/4)e_i<5e_i`$ for $m\ge2$. Since $e_i\le1/(8mK)$ the union costs less than $`5(K-1)/(8K)<5/8`$. Closed bad intervals leave a step with strict inequalities, without independence assumptions. All differences $`1\le k<K`$ are covered.

### Page 5. Physical-frame Zak packet

- **120.** A shortest nonzero lattice vector $a$ is primitive and has $|a|\le\sqrt H$. At least one $p_i$ is independent of it, so $1\le|\det(a,p_i)|\le |a|\sqrt H$. Extend by Bézout, orient positively and subtract the nearest integer multiple of $a$ from $c$. Then $`|c|^2\le |a|^2/4+1/|a|^2\le5H/4<4H`$.
- **122–126.** For $S=[a\ c]^{-1}$, a proper-rotation SVD and reciprocal dilation implement $`U^*X_pU=X_{Sp}`$. The scalar dilation can be chosen by the usual unitary change of variable, and rotations are diagonal phases in the Hermite basis. They commute with parity and preserve Schwartz space. Parseval in $u$ followed by summation of the position cells gives unitarity of $Z$, including the $\sqrt\ell$ normalization. Replacing the summation index $n$ by $n+v_2$ gives the positive $v_2 u$ phase. The Weyl half-phase gives $`(-1)^{v_1v_2}`$. Differentiating the Fourier series shows $Q=\ell s+i\partial_u/\ell$, $P=-i\partial_s/\ell$ on the interior test packets.
- **128–129.** Set $x=S^t y$. Then $y=[a\ c]^t x$ has each coordinate bounded by $`2\sqrt{2H}\rho\le\sqrt2/(12mK)<1/2`$, so there is no lost mass and the determinant-one substitution preserves norm. Compact support away from all seams gives rapid decay of the inverse Fourier coefficients uniformly with every $s$ derivative. Inversion gives a Schwartz function, even because simultaneous sign reversal in $(s,u)$ implements reflection. The physical half-width is $`|v_i\cdot y|=|p_i\cdot x|\le\sqrt2 |p_i|\rho<e_i/2`$ by $`2\cdot16^2<24^2`$. Combining the two radii with (9) gives mutual singularity in every required reading.
- **131–135.** The operator column transforms by $S^t$. Here $`S^te_1=(c_2,-c_1)^t`$ and $\nabla_y F=S\nabla G$. The identity $`S^tJ_0S=J_0`$ removes the derivative distortion. Real and imaginary contributions have zero real cross term. These give the two terms of the displayed seed form. The potential part is $`<2\pi H`$ using $`|s|<1/2`$. The normalized cosine in one coordinate has derivative norm squared $\pi^2/(4\rho^2)$, so two coordinates with the factor $1/(2\pi)$ give $\pi/(4\rho^2)=144\pi m^2 B^2$. Smooth real even approximation follows from $H^1_0$ density, symmetrization and normalization. Each approximant remains inside the same open square, preserving exact separation. With $t\le B/K$ the displacement is at most $\pi B^2/8$. In units of $\pi m^2B^2$ the limiting total is bounded by

```math
  144+\frac{2/K^2+1/8}{m^2}\le\frac{41497}{288}<146.
```

  Thus a smooth seed can be chosen with strict room in (4). Finite Weyl sums preserve its Schwartz regularity.

### Page 6. Lattice criterion and the two gaps

- **141.** Necessity of integral determinants follows in oriented lattice coordinates. Conversely choose a pair with absolute determinant $`q>0`$. By Cramer's rule all vectors lie in the lattice obtained by dividing that pair's basis by $q$. Their integer span is a discrete full-rank subgroup. A basis of the span consists of integer combinations of the vectors, so its area $d$ is a positive integer by bilinearity. Replacing one basis vector by its $1/d$ multiple yields a covolume-one superlattice.
- **143–151.** Taking absolute determinants loses no condition since signs are immaterial to integrality. The two-line optimum is attained at $`r_1=r_2=1/\sqrt{d_{12}}`$. For at least three lines, eliminating $`r_j,r_k`$ from three products gives the displayed positive value of $r_i^2$. Under cap $C$ all integer entries are bounded by $\lfloor C d_{ij}\rfloor$. Rechecking every product and the cap makes the finite enumeration sufficient as well as necessary. If feasible, any one finite cap leaves a nonempty finite set of candidates below or at that cap, proving attainment. This uses exact comparisons.
- **153–157.** The closest pair forces $H\ge1/\alpha$. The three unit areas simultaneously solve the three equations with positive lengths. Sine addition gives $`r_i^2=d_{jk}/(d_{ij}d_{ik})\le1/d_{ij}+1/d_{ik}\le2/\alpha`$. The estimate only uses a feasible triple, without assuming its optimality.
- **159–161.** Delete an endpoint of a closest edge. Then $\nu=\mu_1$ and every surviving edge is at least $\mu_2$, also when tied. Hence $B^2\le2F$, and $146\cdot3^2\cdot2=2628$. Conversely, if the two smallest edges both disappear, they share the deleted vertex, and the sine between the two other ends is at most their sum. Otherwise at least one survives. Thus $\alpha\le2\mu_2$ and $K^2H\ge K^2/(2\mu_2)$. Since $\mu_1=\min(\nu,\alpha)$, either $K/\nu$ or $K^2H$ also dominates $K/\mu_1$. This proves $B^2\ge F/2$ and the coefficient $\pi/6$. For a general paired output (5) gives at least $\max(2\pi/\alpha,\pi/\nu)\ge\pi/\mu_1$.

### Pages 7–8. Arithmetic and scope

- **167–178.** Distinctness excludes $r=0,1,\infty$. For lattice representatives, the signed identity

```math
  [1,3][2,4]-[1,4][2,3]=[1,2][3,4]
```

  makes each of $D,A,D-A$, up to the common reduction factor and sign, a product of two integer minors. For squared cap $C$ each minor has magnitude $\le C$. Thus $L\le C^2$. A prime dividing a reduced entry divides some nonzero minor, so $`P_*\le C`$. The closest pair gives $1/\alpha\le C$.
- **178–182.** The components of a nonzero third-line vector along the first two lines are nonzero. Scale both together to normalize the absolute area to one. In the frame $a,c,a+c$, the ratio of a fourth vector $x a+y c$ is $y/x$, giving the direction $Da+Ac$. The six absolute minors of the proposed scaled vectors are three copies of $L$ and $|A|,D,|A-D|$. The first three squared lengths are $\le2L/\alpha$. The fourth is at most $(D+|A|)^2(2/\alpha)/L\le8L/\alpha$. This supplies feasibility and the rest of (10).
- **184–186.** Any cross ratio involving $\pi$ and three distinct rational projective slopes is a nonconstant rational Möbius function of $\pi$. Its inverse would make $\pi$ algebraic if the value were algebraic. Thus the only possible deletion is slope $\pi$. Both sequences tend to the distinct slopes $0,\infty,1,2,\pi$, so eventually $\alpha,\nu$ are uniformly positive. In the prime family $(A,D)=(2N+1,N)$, hence $L=2N+1$ and $`P_*\ge N`$. Equation (10) gives $H=\Theta(L)$.
- **187–193.** The four minors in the ratio are $2n^2-n-1,-(n^2+n+1),n^2,-n(n+3)$ in numerator-then-denominator order. The numerator after sign cancellation, $U(n)$, is $-1\bmod n$, and $U(-3)=20\cdot7=140$. Thus $\gcd(U(n),n^3(n+3))=\gcd(U(n),n+3)$ divides 140. The reduced denominator is at least $n^4/140$, and all three reduced entries are $O(n^4)$. The standard integer lattice has squared cap at most $7n^2$ for $n\ge2$, so (10) forces $H=\Theta(\sqrt L)$. With $m=4$, $K\ge3$, $H\ge1$ and $\nu$ bounded below, $K^2H$ controls $B^2$ uniformly in $b$ in both families.
- **199–212.** The scope statements are correct. Even for one old reading a narrow compactly supported packet and its translation by one modular period can have disjoint real supports and identical modular laws. The method with one exceptional line cannot cover $0,1,\infty,\pi,\pi^2$. Every four-subset has a nonconstant rational function of $\pi$ as cross ratio. No claim of impossibility for unrestricted states follows. The cited finite tests are diagnostics, with the continuous and asymptotic assertions proved analytically.

## Sources opened directly and duplicate search

I opened the cited versions, including the linked issue bodies. The [Commons hash route](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90384) showed a JavaScript shell in the web reader. I checked the [published problem record in the site's source](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/0531da47574cddb22cad93caf60d784dea44c4cc/commons/p/PC-090384/index.html) and the [original proposal #3367](https://github.com/OpenRSI-Foundation/physics-commons/issues/3367) directly. The record lists #3518, #3535 and #3556. The earlier automated acceptance report was not used to establish a theorem.

| Source and pinpoint | What it supports and where it stops |
|---|---|
| [Fang and Hou, v1 §5.4, p. 12](https://arxiv.org/pdf/2612.01046v1#page=12) | Their general construction gives $L^2$ partners. They explicitly leave finite oscillator energy and Schwartz regularity unresolved by that argument. This is the right motivation. |
| [Carmeli et al., v1 Prop. 4, pp. 6–7](https://arxiv.org/pdf/1411.6874v1#page=6) | The proposition and its symplectic reduction cover any three rotated quadratures. They do not provide the joint cost estimate here. |
| [Andreys and Jaming, v1 Cor. II.3 and (II.11)–(II.12), p. 8](https://arxiv.org/pdf/1501.03905v1#page=8) | Zak localization separates finitely many components for rational cotangents. The cited result is support separation in that class. The extra direction and energy accounting require additional arguments. |
| [Zhang and Cui, #3367 note §§5–6, lines 125–169](https://github.com/DelicateNorman/finite-energy-homodyne/blob/4a91e1fd6598535bb9f6602fe3bd450eb78c1d59/proof.md#L125-L169) | Same Weyl sign, Zak cell, pullback of arcs, form and change-of-frame conventions. The earlier explicit two-packet lattice budget is $\pi/2+16\pi m^2L^2$ with that note's integer length parameter. |
| [Titov #3518](https://github.com/OpenRSI-Foundation/physics-commons/issues/3518), [construction §§1–2](https://github.com/DTitovAI/physics-commons-research/blob/80b331e3133b4fc8374cef1c82a1e3400f033eaf/pc-90384-four-quadratures/proof.md), [energy lines 3–19](https://github.com/DTitovAI/physics-commons-research/blob/80b331e3133b4fc8374cef1c82a1e3400f033eaf/pc-90384-four-quadratures/energy.md#L3-L19) | Earlier one-exception construction, balanced ternary cosine rows and the same index variance. With angles fixed the width is proportional to $1/(3^b-1)$ so the energy budget is $O(9^b)$. |
| [Yu and Qian #3535](https://github.com/OpenRSI-Foundation/physics-commons/issues/3535), [pinned proof §§1–5](https://github.com/hmyuuu/OP/blob/ab3c43e0d453f5f3c39448506868776a531a3608/problems/PC-090384-homodyne-quadruple-energy-obstruction/proof.md#L9-L194) | Their (2) requires separation of the two satellites on only one old line for a pair. Their §5 already gives the sine products. The adapted physical cell is in §4. For (7), four bad fractions cost at most $4(2/9+1/45)=44/45$. Potential, derivative and displacement cost respectively $`<1,324,\le50`$ in units $\pi/\mu$, verifying the cited $`<375\pi/\mu`$ pair comparison. |
| [Zhang and Cui #3525](https://github.com/OpenRSI-Foundation/physics-commons/issues/3525), energy paragraph | With Titov's prescribed $w=\lambda D_-/(4L)$ and $\lambda=1/(4ND_+)$, the interval length is $`2Lw\ell/\lvert v\rvert`$. Squaring the ratio of $\pi$ to this length gives $`32\pi\lvert v\rvert^2N^2(D_+/D_-)^2`$. This uses fixed widths. |
| [Zhang and Cui #3547](https://github.com/OpenRSI-Foundation/physics-commons/issues/3547), five-line example | The slope $2+1/N$ and denominator obstruction appear here already. $R^4\ge N$ and a central arc of length below half a turn give the earlier $`>2\pi\sqrt N`$ cost. The new prime-divisor obstruction is stronger for primes, and the second family separates the two orders. |

**Prior art finding, 2026-12-21.** GitHub issue searches for `PC-90384` across repositories and within Physics Commons returned the proposal, two earlier solutions, two reviews and this submission. Broader Commons searches for homodyne and quadrature/Schwartz terms and GitHub code searches for the title and angular gaps gave no additional matching theorem. The earlier posts #3518, #3525, #3535 and #3547 opened at 09:42, 09:50, 10:02 and 10:19 UTC on December 19, before #3556 at 10:29 UTC. Their overlap is acknowledged.

I also searched the web and arXiv by finite quadratures, oscillator energy, homodyne partners, fractional Fourier phase retrieval, rational cross ratios and Zak separation. Nearby results on [position and a different additional observable](https://arxiv.org/abs/2612.01251) and [continuous versus discrete Pauli pairs](https://arxiv.org/abs/2410.12065) address different questions. I found no earlier duplicate of the two-gap estimate with a separated-model converse, or of the joint height and spacing comparison with both arithmetic growth examples. This is a bounded search. The original four-line existence theorem, the row construction, the adapted cell and the first example's slopes should not be credited as new to #3556.

## Replay and independent checks

The supplied review directory contained `TARGET.md`. I read it first and obtained all nine linked submission files through read-only GitHub calls at commit `52714bb6b50319d991ed539dc96e335452ca2441`. I checked their Git blob IDs, extracted the PDF text, inspected the guide, style, log and 35-event JSONL record, and read both scripts before execution. The selected record is consistent with the change to summing long runs of intervals. It cannot authenticate a full working history, working time or contribution shares.

I ran the unmodified [height checks](https://github.com/DelicateNorman/pc-90384-height/blob/52714bb6b50319d991ed539dc96e335452ca2441/submission/heights.py) and [packet checks](https://github.com/DelicateNorman/pc-90384-height/blob/52714bb6b50319d991ed539dc96e335452ca2441/submission/packets.py) twice in a disposable directory. Both times the combined stdout matched the [pinned transcript](https://github.com/DelicateNorman/pc-90384-height/blob/52714bb6b50319d991ed539dc96e335452ca2441/check_output.txt) byte for byte. I used Python 3.12.14 in place of the authors' 3.12.3, with assertions enabled. The system interpreter lacked mpmath. I checked the temporary 1.3.0 wheel against PyPI's SHA-256 and imported it from that copy, without installing it. From the replay directory the commands were

```sh
python3.12 -I -B -S submission/heights.py
python3.12 -I -B -S -c 'import sys,runpy;sys.path.insert(0, "mpmath.whl");runpy.run_path("submission/packets.py",run_name="__main__")'
```

**Audit of the submitted diagnostics**

- `heights.py` lines 20–41 derive the axis and diagonal lengths from the first three areas. The two divisibility tests are the outstanding minors involving line four. Lines 44–80 use a positive triangular basis reduction. The shear changes $e$ by multiples of $f$, so $`0\le e<f`$ is appropriate. The bounds on the third column enforce $`0<dy,fx-ey\le C`$. Dividing each remaining integer column by its gcd only decreases its length. The fourth primitive ray is fixed by the displayed slope equation. Lines 83–117 give 96 base frames, 51 slopes and 43 feasible cases. The independent table agreed for every slope, including all eight misses.
- `heights.py` lines 120–146 check 10 primes and 500 integral examples. The first scaled representatives have pair minors divisible by the prime before dividing by $\sqrt p$ and squared lengths at most $10p$ afterward. In the second family the largest squared length is at most $7n^2$. Lines 149–192 compare **squared** gap formulas, so the factor two becomes four. There are $\binom{10}{4}\cdot4\cdot4=3360$ marked cases and seven tied quadruples.
- `packets.py` lines 9–48 enclose positive roots by scaled integer square roots. The chosen shifts have numerators $1,N,N-1,N+1$ over $\sqrt{N^2+1}$ and the minimum angular sine is $1/\sqrt{N^2+1}$ for $N\ge3$. Here $H=2$, by the standard square lattice and the prime obstruction for ratio $-1$. For a return integer $j$ the enlarged interval has width $(j+e)/\mathrm{low}-(j-e)/\mathrm{high}$ before clipping, affine in $j$. The long-run sum overcounts overlaps and boundary portions, which is safe for an upper bound. The floor at the lower limit can add a harmless extra integer. The final factor two divides by the sampled half-window.
- Lines 51–68 give the rounded extrema $0.0000002763$ and $0.0990492643$ across 24 budgets. Both are bounds from the algorithm, not measurements of the true union in all cases. At $K=9,N=3$ the enlarged diagonal spacing $`40/(32K)>1/K`$ is impossible. Lines 71–132 sample a Laurent polynomial supported on exactly $K$ consecutive possible frequencies, so the $K$-point inverse transform has no aliasing. The 65-digit computation reproduces Gram residuals below $10^{-59}$ and variances $1/2,5,91/2$. The common-modulus spot check at $\pi/7$ is supplemented here by exact coefficient identities.

**Independent verifier.** [verify_review.py](verify_review.py) uses only the Python standard library and contains no pinned source files. [verification_output.txt](verification_output.txt) records the actual replay, checks and failing controls. Run `python3 -I -B -S verify_review.py`. The optional `--pinned-dir DIR` checks Git blob IDs for the Markdown, both scripts and expected output, without executing any supplied code. `--table` prints the independently calculated heights. The independent algorithms include the following.

1. For opposite absolute minors $(a,f),(b,e),(c,d)$ in lexicographic minor order, factor $(af,be,cd)=g(|A-D|,D,|A|)$ with $g\le C^2/L$. Reconstruct the four lengths from these factors. This gave the same 51 rows as the submitted `by_areas` function. For slope $-5$, take $(5,0),(0,5),(1,1),(1,-5)$ all divided by $\sqrt5$. The maximum squared length is $26/5$ and only the last minor fails, at $-6/5$. The true minimum is 6.
2. Expand the Laurent products over $\mathbb Z[\sqrt2]$ after multiplying by $2^b$. Check all lags of the squared modulus, as well as Gram, weights, reflection and variance, through $b=5$. Other checks cover non-symmetric frame matrices, a wrapped four-lobe reading and 320 weight vectors with nonzero seed mean.
3. Use rational $q=t/\sqrt{N^2+1}$. Since $B^4=\max(4K^4,K^2(N^2+1))$, the time window and every fourth power of a margin are rational. Direct tests of all modular differences certify 28 witnesses, including four cases with $N=10^{40}$. A separate 60-digit sweep repeats the two rounded extrema. The witness tests use exact arithmetic and the sweep is numerical.
4. Test 2,000 integral examples, all 12 possible cancellation divisors, the prime examples and the marked quadruples. A further double tie with angular scale about $10^{-40}$ tests the second-gap convention.

All 11 mutations failed for their intended reasons, both in the suite and in separate processes with exit code 1. For example, `python3 -I -B -S verify_review.py --mutant flip-phase` changes both outer columns. Gram, parity and all weights survive, but the exceptional modulus fails at lag 4. Checking only adjacent shifts would miss the $k=7$ collision for $q=2/7,K=9,N=3$. Other controls reverse the Weyl shift, lose the transpose, ignore wrapping or centering, change the variance, omit a minor, reduce the cancellation allowance to 70, discard ties or enlarge the cell. These controls test the implementation and proof ingredients. Universal validity follows from the argument above.

## Gap and editorial notes

**No repair required.** Two optional clarifications would make the proof easier to audit.

- At line 103 cite **(6) and (8)** together and show the two-term AM–GM inequality above. The $1/\nu$ term uses both the kinetic and displacement costs.
- At line 128 rename the cell function $F(y)$ to $\Phi(y)$ to distinguish it from the four-direction energy scale $F$ on line 13.

Any summary should retain the words “separated balanced” for the matching two-gap lower bound and the full modular separation condition for the arbitrary-pair converse. The general finite-list existence problem remains outside this result.

VERDICT: Confirmed correct
