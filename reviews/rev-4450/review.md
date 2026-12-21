# Independent review of Physics Commons #4450 · PC-11717

**Verdict — Confirmed correct for the two claims submitted.** The normalized random plane wave count satisfies $`\nu>0.011`$. The finite polynomial prescription gives the error in (1) at every positive integer radius. This is a partial result on the value of $\nu$. The high-dimensional Gaussian integrals have not been evaluated here.

Reviewed on 21 December 2026. The scope is [Denis Titov’s submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/4450) at [commit 7e5015b01b909ce5537fa80f7b6c2948a5163033](https://github.com/DTitovAI/physics-commons-research/tree/7e5015b01b909ce5537fa80f7b6c2948a5163033/pc-11717-marked-circles). Line references below are to that commit. I used the [official problem card at a fixed revision](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/0531da47574cddb22cad93caf60d784dea44c4cc/commons/p/PC-011717/index.html) to read the statement behind the [interactive page](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11717). It specifies the centered field, unit wavenumber, domains wholly in the disk, and $4\pi$ times density per area. The issue claims an improvement and an effective finite integral scheme. Neither identifies the constant with a percolation prediction.

## Findings at a glance

| Quantity | Independent outward enclosure or finding |
|---|---|
| Right side of (5), a lower bound on the empty-circle probability | $`[0.0036762886186979,\,0.0036762886186980]`$ |
| Right side of (5) multiplied by $4/(3.55-2.4048)^2$ | $`[0.0112126150520343,\,0.0112126150520344]`$ |
| Earlier stated lower bound in the same units | $0.000139$ in [Ingremeau–Rivera, Thm. 1.1](https://arxiv.org/pdf/1803.02228#page=2). Even $`0.011>79(0.000139)=0.010981`$. |
| Polynomial model | Degree $4R+1$, $8R+3$ real normal inputs. Center $4\mathbb E C_m(R)/R^2+\sqrt2/R$, radius $\sqrt2/R+96\pi R^{4R}/(4R)!$. |
| Replay | Unmodified stdout matched all 251 bytes of `checks.txt`. All 98,945 independent coefficient intervals were contained in the corresponding submitted intervals. |
| Negative controls | One submitted-code mutation failed its final assertion. All ten independent mutations were rejected for the expected reasons. |
| Priority | I found no earlier PC-11717 solution or stronger rigorous numerical lower bound in the searches below. That conclusion is limited to the records searched. |

The first two intervals enclose **expressions used as lower bounds**. Their right endpoints give no upper bound on the actual probability or on $\nu$.

## Proof audit, Theorem 1

The source is [proof.md, lines 5–98](https://github.com/DTitovAI/physics-commons-research/blob/7e5015b01b909ce5537fa80f7b6c2948a5163033/pc-11717-marked-circles/proof.md#L5-L98).

**5–21. Normalization and scope.** Write $c=\lim \mathbb E N(R)/(\pi R^2)$. Then $\nu=4\pi c=\lim 4\mathbb E N(R)/R^2$. The spectral measure is uniform on a circle, hence atomless, of finite fourth moment, and spanning the plane. [Nazarov–Sodin, Thm. 1](https://arxiv.org/pdf/1507.02017#page=3) gives the requisite mean limit for zero components. The loop/domain identification is checked below. Alternatively the averaging inequalities at lines 138–142 prove existence directly by taking a liminf and a limsup. Faber–Krahn makes the ratios bounded.

**25. Simultaneous sign and containment.** The circular spectrum gives the Helmholtz equation by differentiation, and the covariance of $(f,\nabla f)$ is $\mathrm{diag}(1,1/2,1/2)$. Smoothness and absence of critical zeros follow as in lines 102–123, then by exhaustion. Averaging each plane wave gives $J_0(r)$ times its value at the center. One can take a common probability-one set on rational centers and extend by continuity. A continuous nonvanishing circle has a strict constant sign, so its average is nonzero. Since $`J_0(r)<0`$, the center is nonzero and has opposite sign. A connected sign domain containing the center cannot meet or cross that circle. This proves the part of [Ingremeau–Rivera, Lemma 2.2](https://arxiv.org/pdf/1803.02228#page=4) used here directly from the sign, without needing a numerical second zero.

**27–32. Charge all centers to one domain.** Good centers form an open set by compactness of the test circle. For each $x\in G_D$, *every* $y\in D$ satisfies $`|y-x|<r`$. Thus $`D+(-G_D)\subset B_r`$. Regularity gives finitely many smooth boundary charts for the compact boundary of this bounded domain. The restriction of $f$ is a sign-definite Dirichlet eigenfunction of eigenvalue 1, hence the first one by orthogonality to the positive ground state. [Faber–Krahn in the plane](https://arxiv.org/pdf/1308.4422#page=1) gives $1\ge \pi j^2/|D|$ by comparison with the equal-area disk. [Brunn–Minkowski, e.g. Christ (1.1)](https://arxiv.org/pdf/1206.1965#page=1) gives

```math
\sqrt{|G_D|}\le\sqrt{|D-G_D|}-\sqrt{|D|}\le\sqrt\pi(r-j).
```

The argument allows holes in $D$ and disconnected $G_D$. It applies to nonempty $G_D$, and the asserted area bound is trivial otherwise. The sign test implies $`j<r`$.

**34–39, equation (2).** For $`R>r`$ the center integral over $B_{R-r}$ has mean $\pi(R-r)^2p$ by Tonelli and stationarity. Every contributing domain is contained in $B_R$ and is charged at most $\pi(r-j)^2$ even when it contains many good centers. Divide by $\pi R^2$ and take the limit to obtain $p\le (r-j)^2\nu/4$. Solving for $\nu$ gives $4p/(r-j)^2$ as a lower bound. Replacing $j$ by the smaller $2.4048$ enlarges the denominator and preserves the inequality.

**43–49. Conditional field.** Projecting the circular spectral integral on the orthonormal real angular harmonics gives the displayed Fourier–Bessel law, including the $\sqrt2$. The nonconstant modes use Gaussian directions orthogonal to $Z$. Fixed-radius Bessel coefficients decay factorially, so every angular derivative series converges absolutely almost surely. With $\mathrm{Var}(f)=1$ the residual variance is $1-a$. Angular differentiation is $r$ times unit tangential differentiation and removes the constant term, giving $r^2/2$. For $`h>0`$ the average is negative, so zero avoidance is exactly $`\max Y<|J_0(r)|h`$. This couples all positive heights monotonically. Reflection of the field handles negative heights.

**51–64, equation (3).** Given $h$, smoothness and bounded point densities exclude multiple zeros almost surely. For instance on the event of bounded second derivative, a double zero forces a grid value within $O(\delta^2)$ of zero among $O(1/\delta)$ sites. Then send the derivative bound to infinity. Simple zeros on the circle are finite and even. For each $k$,

```math
\mathbb E[b_k\,1_{\{M_h=0\}}]\ge
\max(0,\mathbb E b_k-\mathbb E[b_k M_h]/2).
```

This follows pointwise before taking the positive part of the expectation. Summing uses $`\sum_{k\ge0} b_k=1`$, and discarding $`k>256`$ is safe. No independence of a mark and the crossings is assumed.

**68–76. Gaussian change of measure.** Each radial energy $`(A_n^2+B_n^2)/2`$ is exponential of mean one. The tilt by $\exp(-(1-z)S)$ multiplies the normalizing mass by $v_n$ for each two-coordinate pair and changes each component variance to $v_n$. Each pair at a fixed angle enters the value and velocity in orthogonal directions with squared lengths $X_n$ and $n^2X_n$. The value and derivative are therefore independent under the tilted Gaussian law. Subtracting the original contributions of just those five modes gives $V,W$ with the full unmarked tail retained. Both are positive even at $z=0$.

**76–83, equation (4).** With $d=ah^2/2$, the integrated half-intensity under the original unnormalized tilt is

```math
T\,\frac{2\pi}{2}\frac{e^{-d/V}}{\sqrt{2\pi V}}\sqrt{\frac{2W}{\pi}}
=T\sqrt{W/V}\,e^{-d/V}.
```

The one-dimensional Rice hypotheses hold by smoothness, positive point variances and simplicity, also under the absolutely continuous tilt. Cutting the circle at a deterministic angle costs no endpoint atom. See [Azaïs–Wschebor, Thm. 2.1](https://arxiv.org/pdf/math/0503475#page=3). At $z=1$ this gives $r e^{-d/(1-a)}/\sqrt{2(1-a)}$ and finite first moment. Thus both series of expectations converge absolutely in the unit disk, dominated by their unweighted sums. The displayed closed forms are analytic near zero using the positive square root there. Real equality on a right neighborhood fixes every coefficient. This step requires no claim about a global complex branch. The positive part acts **after** extraction.

**87–94, equation (5).** On each bin use the actual conditional probability at its left endpoint as a lower bound and then (3). The folded density is smallest at the right endpoint and $`\sqrt{2/\pi}>\sqrt{7/11}`$. Width $1/96$, indices $96$ through $479$, and the omitted tails outside $[1,5]$ all have the stated direction. Monotonicity of $B$ would be unnecessary. The independent intervals above verify both strict decimals at line 94.

**96–98. Numerical lemmas.** Successive absolute Bessel terms have ratio $`x^2/[4(l+1)(l+1+n)]`$, below one from the stated tail onward. The even and odd partial sums bracket the result. On $`0<x\le2.4048`$, the first two terms of $J_1$ give the positive stated lower bound. Together with $`J'_0=-J_1`$, $`J_0(2.4048)>0`$ rules out any earlier root. I obtained

```math
0.0000132682843010\le J_0(2.4048)\le0.0000132682843011,\qquad
-0.3864723512824524\le J_0(3.55)\le-0.3864723512824523.
```

The geometric expansion for $v_n$ gives $`[z^k]\,zT'/T=\sum_n(p_n/(1+p_n))^k`$ for $k\ge1$. Differentiating $\log F=\log T+(\log W-\log V)/2-d/V$ gives exactly the sign and factor $`-dk[z^k](1/V)`$. Multiplying by $F$ recovers the triangular recurrence. The two exponential bounds follow from $1-u\le e^{-u}$ and $1+u\le e^u$ for $u=x/2^{110}$, with $`u<1`$.

## Submitted verifier and independent arithmetic

I inspected all eight files, including [the verifier](https://github.com/DTitovAI/physics-commons-research/blob/7e5015b01b909ce5537fa80f7b6c2948a5163033/pc-11717-marked-circles/check.py). The files came from the exact commit through GitHub’s read-only file API. All Git blob IDs matched the bytes received. The SHA-256 of `SHA256SUMS` was `403c18ee2b92ba3352681e445c72517dab14485ffac12f821f5a160e9349bbdf` and all seven entries matched. See [verification_output.txt](verification_output.txt) for the hashes, direct stdout, observed replay, and controls.

| `check.py` lines | Audit |
|---|---|
| 1–10 | Exact integers and fractions throughout. The units $10^{-130}$, truncation at 256, bin count per unit 96, radius, root bound and five rates match the proof. |
| 12–35, 46–49 | Addition and negation preserve intervals. Products take all four corners. Floors and negated floors round outward for either sign. The reciprocal reverses positive endpoints, with scale $Q^2$. Integer square roots bracket scaled roots, with a safe extra unit above. |
| 36–44 | The exponent argument is checked in $[0,128]$. Both bases stay positive and 110 squarings yield the required powers. |
| 51–63 | Factorials have the correct two indices. The tail test covers all calls. Geometric powers start at 1. |
| 65–73 | For input $U$, reciprocal $I$ has $`I_k=-I_0\sum_{i=1}^k U_i I_{k-i}`$. Weighting the same products by $i$ gives $[z^k]zU'/U$. Both constant denominators are checked positive. |
| 75–89 | With the previous coefficients nonnegative, minimize a product by using the lower multiplier and choosing the other endpoint by its sign, and analogously maximize it. Division by $kQ$ is outward. Only series known nonnegative by (4) are clipped. |
| 91–99 | Display floors at ten decimals. Signs and $`j_{\rm lo}^2<8`$ are checked. I ran with assertions enabled as specified in the README. |
| 100–116 | Only the constant term subtracts the old variance contribution. The derivative increment has $n^2$. The mass uses one factor $1/(1+p_n)$ per pair. |
| 117–128 | The initial coefficient uses $`T_0\sqrt{W_0/V_0}\exp(-d/V_0)`$. The inverse-series derivative multiplies each coefficient by its own index, including a zero constant. |
| 129–142 | Each bin uses the lower $T_k$ and upper $F_k$, clipped per mark. The resulting nonnegative lower value may safely be treated as a point in the next multiplication. Folded density uses the next endpoint. The peak-width check concerns $F_k$. The exact final test compares integers before any display rounding. |

### Different coefficient calculation

[verify_review.py](verify_review.py) runs on the standard library alone. It uses 1,536 fractional binary bits and outward rounding. For $J_n$ it evaluates nested term ratios enclosing truncations 179 and 180. For $e^{-x}$ it encloses the degree 63 and 64 alternating Taylor sums at $x/2^{32}$ and squares 32 times. For $T$ it applies each geometric factor successively via $`(1+p)t^{new}_k=t^{old}_k+p\,t^{new}_{k-1}`$. The retained mass is in $[0.6639383344577255,0.6639383344577256]$.

For crossings, clear the five denominators **before expanding**. Put $`D=\prod_n(1+p_n-p_n z)`$, $A=DV$, $B=DW$ and $[P,Q]=P'Q-PQ'$. Then $F=D^{-1}\sqrt{B/A}\exp(-dD/A)$. It obeys

```math
UF'=(C+dE)F,\quad
U=2DBA^2,\quad C=-2D'BA^2+DA[B,A],\quad E=-2DB[D,A].
```

Here $U$ has degree at most 20, and $C,E$ at most 19. Coefficient matching gives

```math
 nU_0 F_n=\sum_{j=1}^{\min(20,n)}
 (C_{j-1}+dE_{j-1}-(n-j)U_j)F_{n-j}.
```

The independent calculation divides each accumulated interval by positive $nU_0$ and checks strict positivity at every step, with no clipping of the recurrence. It checks $z=1$ identities, the $k=0$ crossing normalization at $h=1$, and every truncated crossing mass against its unmarked expectation. The computed $V(0)$ is about $0.02363636$ and $W(0)$ about $0.22809051$.

A separate observed run wrapped the original `pgf` to record its returned endpoints unchanged. The comparison checked containment for 257 mass and $384\times257=98{,}688$ crossing coefficients individually. The greatest independent crossing width was below $2^{-374}$. The original direct run and the observed run each matched `checks.txt` byte for byte. The default standalone run produced identical common output.

### Failure controls and reproduction

* Setting the submitted module’s $K$ to zero in memory returned exit 1 at the strict threshold assertion, after printing a bound of $0.0000001962$.
* In the independent check, quarter-counting violated the Gaussian moment, using $(n+1)^2$ violated the untilted variance, and $j_{\rm lo}=2.405$ failed the sign test. Full-counting, keeping only $k=0$, dropping one height sign, and testing $0.01122$ each failed the claimed strict bound.
* For Theorem 2 the checks rejected omitting boundary events, reducing 96 to 95 **with the same unrefined $16+8$ budget**, and removing the center shift while keeping the half-width. These controls test the derivation. They do not prove optimality of any constant.

Run `python3 -IBS verify_review.py` for the independent checks. With the eight original files in an absolute disposable directory under `/tmp`, add `--pinned-dir "$copy" --replay` for hash checks, the observed replay, the submitted-code mutation and table comparisons. Omitting `--replay` only adds pin validation to the independent run. The program never downloads files or deletes a caller’s directory. I removed the review’s disposable copy after the checks. The recorded absolute path in the transcript is historical.

The [selected trace](https://github.com/DTitovAI/physics-commons-research/blob/7e5015b01b909ce5537fa80f7b6c2948a5163033/pc-11717-marked-circles/trace.jsonl) has 18 records. All seven embedded snapshots passed their own hashes. The latest snapshots match the corresponding files and both recorded reproductions match the pinned output. The earlier proof draft has its own hash. I also checked the exploratory scans using their common Bessel function in memory. They agree to the displayed exploratory precision, including $0.0086628$, $0.0109021144$ and $0.0115027$ at the default last mesh. Those scans are outside the certificate. The reported JavaScript value agrees numerically with the independent result. The selected record does not supply that full run or establish a complete history.

## Proof audit, Theorem 2

The source is [proof.md, lines 100–144](https://github.com/DTitovAI/physics-commons-research/blob/7e5015b01b909ce5537fa80f7b6c2948a5163033/pc-11717-marked-circles/proof.md#L100-L144). These are analytic checks. The script checks the constants and local combinatorics, with sample radii as additional tests.

**102–106. Coupling and dimension.** With probability measure $d\phi/(2\pi)$ and independent real isonormal processes, the two covariance integrands add to $\cos(u\cdot(x-y))$. Its mean is $J_0(|x-y|)$. In the Taylor polynomial the cosine part uses the constant and the two modes at each positive even frequency up to $m-1$, and the sine part uses both modes at each odd frequency up to $m$. The count is $1+2m=8R+3$. Each frequency occurs already at its own degree and the top term is nontrivial almost surely. Writing sine and cosine as Laurent polynomials in $e^{i\phi}$ makes integration extraction of a constant coefficient. The only basis normalization besides 1 is $\sqrt2$, so real polynomial coefficients are algebraic linear combinations of the inputs.

**108–112. Uniform jet error.** Differentiating in $\ell$ unit directions introduces $`i^\ell\prod_j(u\cdot v_j)`$ and leaves a Taylor truncation of order $m-\ell$. The integral remainder of $e^{iy}$ on the real axis has modulus at most $|y|^{m+1-\ell}/(m+1-\ell)!$. The squared $L^2$ norms of the real and imaginary errors add exactly. The standard deviation is bounded by the stated pointwise remainder, with no extra $\sqrt2$. The three exponents are $4R+2,4R+1,4R$. Starting at $4R$, each successive ratio is $`R/(k+1)<1`$. The same isometry bounds each field jet by one. Absolute convergence in mean of the compact Taylor majorants follows, for example, by summing the absolute monomial majorants of degree $k$ using $(2R)^k/k!$ up to a fixed factor, also after any fixed differentiation. Compact exhaustion supplies smooth versions.

For $R=1$, $\eta=1/24$. For $R\ge2$, integrating $\log x$ below the factorial sum gives $(4R)!\ge(4R/e)^{4R}$. Thus $`\eta\le(e/4)^{4R}\le(e/4)^8<1/10`$, using $`e<11/4`$. This also proves decay.

**116–121. Nondegeneracy including the polynomial endpoint.** At time zero the value is independent of the gradient and the arclength derivative has variance $1/2$. In $L^2$, the perturbation of a unit linear combination has norm at most $\sqrt3\eta$ by Cauchy–Schwarz, with $\sqrt2\eta$ enough on the boundary. The perturbed standard deviation is at least $`1/\sqrt2-\sqrt3/10>0.533>1/2`$. Hence in dimension $q=2$ or $3$ the Gaussian density is at most $`(2/\pi)^{q/2}<1`$. No independence of $P_m-f$ from $f$ is required.

**123. Transversality.** At each parameter point the covariance rank is exactly the span dimension of the representing vectors for the values in the two-copy real Hilbert space. Project onto a basis of their span there. Surjectivity persists on a neighborhood by continuity of a nonzero minor. A finite subcover and the sum of these finite-dimensional spans give one finite Gaussian vector with full evaluation rank everywhere. Conditional on the orthogonal remainder, the total map in this vector and the cylinder variables is a smooth submersion. Its zero set is smooth. A regular value of the projection of this zero set to the Gaussian vector makes the fixed-vector slice transverse to zero, by the linearized equation. Sard and absolute continuity exclude all exceptional vectors, then Fubini removes the conditioning.

Apply this argument on every stratum. For the three-entry map all faces have dimension below three, so they contain no zero. For the two-entry boundary map, time endpoints have dimension below two. In particular a boundary event has nonzero normal derivative. The remaining zeros are isolated and cannot accumulate even on an excluded face, by continuity and compactness. This addresses the correlated interpolation, including locations where the time derivative may have zero variance.

**125. Determinants and conditional moments.** At a zero, the first Jacobian row has just the time entry. Expansion gives $`|g_t||\det H_xg|`$ in the interior and $`|g_t||g_{ss}|`$ on the side. Conditioning a centered Gaussian vector on zero values leaves centered residuals and reduces its covariance in the positive semidefinite order, even if the residuals are singular. With $\sigma_t\le\eta$ and $`\sigma_{ij}\le1+\eta<2`$, each product satisfies

```math
\mathbb E|g_t H_{ij}H_{kl}|
\le \sigma_t(\mathbb E H_{ij}^4\,\mathbb E H_{kl}^4)^{1/4}
\le4\sqrt3\,\eta .
```

All moments here may be conditional. This includes the repeated mixed partial. The two terms cost at most $`8\sqrt3\eta<16\eta`$. Along the circle, $`g_{ss}=\tau^TH_xg\,\tau-R^{-1}\partial_{\rm out}g`$. Its standard deviation is at most $2+2/R\le4$. Cauchy–Schwarz gives $4\eta$ for the boundary determinant. The arclength parameter supplies the full $2\pi R$ measure only once.

**127. Expected counts.** For each sample with transverse zeros, disjoint inverse charts take small target balls once apiece. Outside the charts compactness bounds the target away from zero. Thus the normalized small-ball Jacobian integral converges to the number of events. Fatou gives the required **upper** bound on the expectation. For fixed target $y$, conditional jet means are linear in $y$ with uniformly bounded coefficients, and conditional covariance is continuous and bounded by Gaussian regression and the uniform inverse covariance bound. Absolute determinant moments are continuous even at singular residual covariance by using its continuous positive square root and a common Gaussian. Uniform polynomial moment bounds justify passing to the limiting deterministic integral. This proves the required bound without any assumption about two-point densities.

**129. Interior and side moves.** Because $g_t\ne0$, solve locally for time at an interior event. Its Hessian is $`-H_xg/g_t`$ there. The Morse normal forms give a single oval birth or death, or a change between the two local pairings of four exits. The exterior pairs some exits and sends the others to the disk boundary. With zero exterior pairs there is no closed loop, with one pair there can be zero or one, and with two pairs there are one or two. In each case the change is at most one. The verifier enumerates all ten partial matchings, even allowing the extra pairing that planarity might preclude.

On the side, solve for **inward normal distance** $q(s,t)$ using the nonzero normal derivative. At the event $q_s=0$, $q_{ss}\ne0$, $q_t\ne0$. The part $q\ge0$ of the local graph either gains or loses a small boundary arc or switches between a joined strand and two strands ending on the boundary. Only the joined strand can close a loop through the exterior, and only if its two exits are connected there. The two exterior matchings verify this directly. The reverse move has the opposite sign.

Choose disjoint small neighborhoods with transverse exits at the event time, hence also for nearby times. Elsewhere on the zero set one can solve $g_t+\nabla g\cdot v=0$ with velocities tangent along the physical boundary and along the artificial exit cuts by transversality. Patching by a partition of unity preserves that linear equation. Flow transports the exterior pairings. Simultaneous changes may be made successively in this diagram and their absolute effects added. This is enough even when two events affect the same global loop.

**130–134. Endpoints and (6).** A regular compact zero component is a Jordan curve. A collar just inside belongs to a single bounded sign domain. Conversely a bounded sign domain has a unique outer boundary curve, since its compact regular boundary consists of finitely many disjoint simple closed curves and the domain is connected. The Jordan interiors are disjoint or nested. Inner holes do not increase the multiplicity of this correspondence. A curve in the disk encloses its interior there by convexity. If a contained domain has its outer curve on the rim at even one point, that point must be a tangency, excluded almost surely at fixed radius. This gives $C(f,R)=N(R)$ and the polynomial endpoint count is $C_m(R)$.

On a unit time interval the expected counts are bounded by $16\eta\pi R^2$ and $4\eta(2\pi R)$. Therefore

```math
\mathbb E|C_m(R)-N(R)|\le(16\pi R^2+8\pi R)\eta\le24\pi R^2\eta .
```

The last relaxation uses precisely $R\ge1$.

**138–142. Two window inequalities.** Put $A_R=\mathbb E N(R)$ and let $M_R$ count compact loops meeting the test disk. Averaging centers over $B_T$, $`T>R`$, gives

```math
\pi T^2 A_R\le \pi R^2 A_{T+R},\qquad
\pi T^2\mathbb E M_R\ge \pi R^2 A_{T-R}.
```

For the first inequality each contained loop allows a subset of the centers covering any one of its points. For the second, covering a chosen point of a loop inside $B_{T-R}$ allows a whole area $\pi R^2$ of centers in $B_T$. This is a deterministic per-loop inequality and needs no choice of stationary random anchors. The boundary restriction has unit variance and independent derivative of variance $1/2$, hence intensity $1/(\pi\sqrt2)$ by Rice. Each meeting but uncontained compact loop costs at least two transverse intersections. Noncompact curves can only increase the available crossing count. Tangencies disappear by the fixed-center transversality argument and Fubini. Thus $`\mathbb E M_R\le A_R+R/\sqrt2`$.

Dividing by $\pi T^2$ and taking limits yields $`A_R\le c\pi R^2\le A_R+R/\sqrt2`$. Even without assuming existence, the first inequality bounds the liminf of the area density below by $A_R/(\pi R^2)$ and the second bounds its limsup above by that quantity plus $1/(\pi\sqrt2 R)$. Their difference tends to zero. Multiplying the window inequality by $4/R^2$ puts the bias in $[0,2\sqrt2/R]$. Its midpoint is **positive** $\sqrt2/R$. The normalized error from (6) is at most $96\pi\eta$. The triangle inequality proves (1), including the shift and both constants.

**144. Effective integration.** For a regular nonconstant polynomial take its square-free part $Q$ and a direction $v$ outside the finite union of bad directions annihilating an irreducible factor over $\mathbb C$. Modulo each such factor, $D_v Q$ is its derivative times the other factors, so the degree drop and square-freeness give coprimality. Each oval has an extremum of the coordinate perpendicular to $v$, hence contributes at least one distinct common zero. Bézout bounds the number by $m(m-1)\le m^2$. A nonzero constant has none. The identically zero polynomial is exceptional.

The exceptional set is closed by projection over the compact disk or rim. It is Gaussian-null from the endpoint argument and therefore Lebesgue-null by the strictly positive input density. One can assign any bounded count there for integration. The two tests use $`P=P_x=P_y=0`$ on the closed disk or $`P=-yP_x+xP_y=0`$ on the rim. Algebraic coefficients allow exact quantifier elimination over real closed fields. On an unflagged closed box, segment interpolation and the regular flow make the count constant. A compatible semialgebraic triangulation at the rational center identifies the components missing the marked rim. See [Basu, §§2.1 and 3.5](https://arxiv.org/pdf/1409.1534#page=30).

For example the omitted contribution outside $[-L,L]^q$ with $q=2m+1$ is bounded by $2qm^2e^{-L^2/2}$ by a union bound and Gaussian Chernoff. Within the cube the flagged boxes lie in a shrinking neighborhood of a compact null set. Their volume tends to zero. Bound the density on each box by its coordinatewise extrema with increasingly precise rational enclosures. The good-box sum converges by uniform continuity, and the bad-box uncertainty vanishes by the $m^2$ cap. Shared box faces have zero measure. Choose $R$ first, then the tail and mesh tolerances, and stop once the computed total interval is sufficiently small. This establishes termination in principle. The large small- $R$ bounds, e.g. a radius above 13 at $R=1$, are consistent with the statement.

## Citation and priority audit

I opened the five cited arXiv records and their full papers directly. The problem card, pinned materials, issue and earlier submission were also read directly. The following distinctions matter for the comparison.

| Submitted source | What it supports |
|---|---|
| [Nazarov–Sodin, *Random Complex Zeroes and Random Nodal Lines*, §§4.2–4.3, Thm. 5.7](https://arxiv.org/pdf/1003.4237#page=19) | The circular spectral model, plane-wave scaling limit and spherical harmonic context. Theorem 5.7 is a spherical result. The direct stationary theorem for the mean limit is [their later Thm. 1](https://arxiv.org/pdf/1507.02017#page=3). The submitted comparison uses the survey as context. |
| [Ingremeau–Rivera, eqs. (1)–(4), Thm. 1.1 and Lemmas 2.1–2.2](https://arxiv.org/pdf/1803.02228) | Same $J_0$ covariance, same $4\pi$, same enclosed-domain count. Lemma 2.1 uses even crossings and conditional Rice. Lemma 2.2 uses the sign argument. Their final area allowance is $\pi r^2/4$. The submitted change to $\pi(r-j)^2$ and the separate marks both matter. |
| [Beliaev–Muirhead, Thm. 1.13 and Remark 1.14](https://arxiv.org/pdf/1702.02134#page=12) | Their mesh count converges in normalized expectation. The finite comparison with the continuous count has a constant depending on the model, lattice, region and $\delta$, times $\epsilon^{2-\delta}$. This is a different approximation with an unspecified prefactor. |
| [Beliaev–Kereta, *On Bogomolny-Schmit conjecture*, conclusion](https://arxiv.org/pdf/1310.2747#page=5) | Reports numerical evidence near $0.0589$ versus $0.0624$ for the percolation model. Neither figure is a rigorous lower bound or an input to (2)–(6). |
| [Beliaev–McAuley–Muirhead, Thm. 1.9 and Remark 1.18](https://arxiv.org/pdf/1807.10209#page=7) | Relates level and excursion counts to critical point intensities. Their level-zero comparison is per area, with $1.1\times10^{-5}$ the rounded Ingremeau–Rivera bound after division by $4\pi$. Bounds at nonzero levels cannot be transferred to zero without further argument. |
| [Issue #947](https://github.com/OpenRSI-Foundation/physics-commons/issues/947) and [its pinned proof, §§1–3](https://github.com/DTitovAI/physics-commons-research/blob/38fde23d1862ca34f48fa9194d5f34e2ae20a03e/pc-1617-rooted/proof.md) | Uses a typical point, reciprocal domain volume, and control of the boundary and critical values for a local-limit problem in $d\ge3$. The present proof needs none of its diameter estimates. |

For a numerical cross-check of the comparison, let $\Psi$ be the upper standard normal tail. I reevaluated the [original paper’s last expression](https://arxiv.org/pdf/1803.02228#page=5) at $r=3.8$, $T=3.35$,

```math
\frac{32}{r^2}\left[\Psi(T)-\frac r{\sqrt2}\Psi\!\left(T/\sqrt{1-J_0(r)^2}\right)\right]
\in[0.0001433909876540,0.0001433909876541].
```

The independent code uses Machin’s identity with alternating arctangent tails and the integrated normal Taylor series. This verifies the conservative *stated* bound $0.000139$. The 79-fold comparison uses that published statement. The new certificate also comfortably exceeds the unrounded expression.

### Checks for overlap and duplicate solutions

* I searched the [Physics Commons repository](https://github.com/OpenRSI-Foundation/physics-commons) across open and closed records for `PC-11717`, `PC-011717`, `nodal-domain density`, `nodal count`, `Nazarov` with `Sodin`, `Bogomolny` with `Schmit`, and `plane wave` with `nodal`. Only #4450 matched the unpadded identifier. The card showed no earlier community solution. I inspected [#4069](https://github.com/OpenRSI-Foundation/physics-commons/issues/4069) on one-arm and mixing estimates for the same field and [#2111](https://github.com/OpenRSI-Foundation/physics-commons/issues/2111) on the cutoff in #947. Neither gives the present count bound or polynomial enclosure.
* Web and arXiv searches covered both names for the constant, the authors of the earlier lower bound, monochromatic connectivity, spherical harmonics, effective approximation, interpolation and component counts. [De Courcy-Ireland–Eswarathasan, Thm. 1.4, Cor. 1.5 and §6](https://arxiv.org/pdf/2005.07179#page=3) adapt circle estimates for topology-specific proportions. [Their p. 6](https://arxiv.org/pdf/2005.07179#page=6) explicitly converts the earlier count bound by $4\pi$. [Aronovitch et al.](https://arxiv.org/pdf/1110.1521) on the card address the right isosceles triangle. I found no comparable stronger total-density bound there.
* Window averaging has precedent in [Nazarov–Sodin, Lemma 1 and §6.2.1](https://arxiv.org/pdf/1507.02017#page=30). [Kurlberg–Wigman, Prop. 1.1](https://arxiv.org/pdf/1707.00766#page=3) give an $O(R)$ expected-count error for squares. [Beliaev–Muirhead–Rivera](https://arxiv.org/pdf/1811.08169#page=9) use Gaussian interpolation for topological events. [Beliaev–McAuley–Muirhead, Lemmas 1–2](https://arxiv.org/pdf/2303.07823#page=9) address stability and the unit change in counts near critical points. These precedents limit any broad novelty claim about averaging or topology changes. I found no duplication of the marked coefficient bound or this explicit Taylor coupling with its constants.

## Gaps and editorial notes

**No correctness gap identified.** The following clarifications would help readers. None changes a conclusion.

1. At proof line 5, explicitly say “centered” as in the problem. Lines 43–49 and 102–106 already implement that law.
2. At line 96, write $`0<x\le2.4048`$ for strict positivity of $J_1$. At zero $J_1(0)=0$, which does not affect monotonicity.
3. At lines 123–129, a sentence on the inward-distance graph and transverse artificial cuts would make the boundary and simultaneous-event argument easier to follow. The argument above supplies it.
4. At line 144, one may explicitly declare a bounded convention on singular inputs and give the cube-tail formula above. In the submitted comparison, adding the later stationary theorem beside the 2010 survey would sharpen the citation.
5. At `check.py` line 98, `assert __debug__` itself disappears under optimization. The README already requires assertions enabled. A direct runtime refusal under `-O` would make accidental misuse easier to detect.

The certificate and the effective enclosure support the submitted partial claim. Priority remains a literature-search finding. No external comments or other changes were posted.

VERDICT: Confirmed correct
