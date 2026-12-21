# Review of PC-90512 · submission #4451

**Verdict — Confirmed correct.** The two constants in (1) hold simultaneously, in every nonconstant degree and for every Borel probability in the stated range. I found no gap. The positive chordal term gives uniqueness at the larger exponent. The claim of improvement is supportable for the explicit inequality. The implication and sharp projective thresholds already appear in [Daniel Duncan, Theorem 1 and Lemma 1](https://zenodo.org/records/24961652/files/geodesic-energies.pdf?download=1).

Reviewed on 2026-12-21. The [submitted issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/4451) matches the supplied `TARGET.md` body. I used [commit 7fe27073566128435b2c2639b14a22a48ad48ec2](https://github.com/DTitovAI/physics-commons-research/tree/7fe27073566128435b2c2639b14a22a48ad48ec2/pc-90512-energy-comparison). All proof line numbers below refer to that version. Only `TARGET.md` was present in the target directory. I obtained the eight pinned files by read-only GitHub requests, compared their Git blob IDs to the tree and commit, and checked all seven manifest entries. No online comments or other changes were made.

## Result under review

Use invariant probability $\sigma$, geodesic distance $\theta$ of diameter $\pi/2$, and real dimension $D=m,2m,4m,16$ on the real, complex, quaternionic and octonionic projective spaces, respectively. The first three have $m\ge2$ and the last is the Cayley plane. Let $`E_v,H_v`$ denote the excess over the respective Haar energies for $\theta^{-v},(\sin\theta)^{-v}$. Assume $`0<s<t<D`$ and $E_s(\nu)\ge0$ for **all** probabilities $\nu$. Then for every $\mu$,

```math
 E_t(\mu)\ \ge\ aE_s(\mu)+cH_t(\mu),\qquad
 a=\frac ts\pi^{s-t},\qquad
 c=\frac{t-s}{\sqrt2\,(t+2)^{1+t/2}}.
```

The same proof applies on a round sphere of dimension $D\ge1$ with half the usual polar angle as distance. Both $E$ terms always use the same intrinsic distance. The role of $H_t$ is to give a strictly positive lower bound away from Haar. No sharpness assertion is needed.

## Line-by-line audit of the [proof](https://github.com/DTitovAI/physics-commons-research/blob/7fe27073566128435b2c2639b14a22a48ad48ec2/pc-90512-energy-comparison/proof.md)

### Definitions and endpoint expansions

**Lines 7–23.** The quantifiers agree with [the accepted question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090512/). Near the diagonal the volume element is comparable to $\theta^{D-1}d\theta$ and $\sin\theta\sim\theta$. The two Haar baselines are finite for $`v<D`$. All differences are defined even for infinite competitor energy. The claim about earlier work is accurate, with the source conventions detailed below.

**Lines 27–37, equation (2).** Write $x=\cos^2\theta$, $r=2\theta=\arccos(2x-1)$, $w=x^\beta(1-x)^\alpha$, $\alpha=D/2-1$ and $\beta=-1/2,0,1,3$. Both parameters exceed $-1$. Substitution gives $`|w\,dx|=2\sin^{D-1}\theta\cos^{2\beta+1}\theta\,d\theta`$. In particular the angular program computes $D_j/2$. The [shifted Rodrigues formula](https://dlmf.nist.gov/18.5#ii) gives

```math
 wP_j^{(\alpha,\beta)}(2x-1)
 =\frac{(-1)^j}{j!}\partial_x^j\!\left[x^{j+\beta}(1-x)^{j+\alpha}\right].
```

All endpoint terms through derivative $j-1$ vanish, since the smallest remaining endpoint powers are $`1+\alpha,1+\beta>0`$. After $j$ integrations by parts, $x^n$ gives $\binom nj B(n+\beta+1,j+\alpha+1)$ and $(1-x)^n$ gives $(-1)^j\binom nj B(j+\beta+1,n+\alpha+1)$. Below $j$ both derivatives vanish, including the constant for $`j>0`$. The weights and the reflection sign are correct.

**Lines 39–48.** Expanding the two coshes cancels the increasing exponential in $r$ and leaves $e^{-ur}\sinh(\pi u)$. Since $\pi-r=2\arcsin\sqrt{x}$, the first function is analytic at zero by evenness. For $z=2\arcsin\sqrt{x}$ one has $z'=1/\sqrt{x(1-x)}$. Substitution into $y=\cosh(uz)$ gives the displayed differential equation. Its coefficient of $x^n$ gives $`(n+1)(n+1/2)p_{n+1}=(n^2+u^2)p_n`$. Thus $p_0=1$, $p_1=2u^2$, all coefficients are positive, and the series has radius one by the ratio test. Monotone convergence from below gives sum $\cosh(\pi u)$ at one.

**Lines 48–56, equation (3).** Iteration gives

```math
 p_n=\frac{u^2\prod_{k=1}^{n-1}(k^2+u^2)}{n!(1/2)_n}.
```

Divide by the [Euler product for sinh(pi u)](https://dlmf.nist.gov/4.36#E1). The finite factors leave $((n-1)!)^2$, the denominator contributes $\pi u$, and the remaining reciprocal product begins at $k=n$. This gives exactly $`c_n u q_n`$. For fixed $n$, $q_n$ is bounded by one and is $\pi u/\sinh(\pi u)$ times a polynomial.

**Lines 56–68, equation (4).** The Mellin weight for $e^{-ur}$ is $2^v u^{v-1}/\Gamma(v)$ because $r=2\theta$. The extra $u$ in (3) gives $u^v$. The discarded constant has integrand factor $(1-e^{-\pi u})/\sinh(\pi u)$, bounded at zero and exponentially small at infinity. The positive reflected sum has factor at most

```math
 e^{-\pi u}\frac{\cosh(\pi u)-1}{\sinh(\pi u)}
 =e^{-\pi u}\tanh(\pi u/2).
```

The positive ascending sum equals $e^{-ur}$ plus the reflected sum minus the nonnegative constant. Its integral is finite off the diagonal and in weighted $L^1$, since near $x=1$ the power is $`\alpha-v/2>-1`$. Tonelli applies separately to the nonnegative parts. Multiplication by a fixed bounded Jacobi polynomial is then justified by absolute integrability. No cancellation of two infinite terms occurs. For $j\ge1$ the decomposition $`D_j=L_j-(-1)^jR_j`$ follows with finite positive $`L_j,R_j`$.

### Separation and constants

**Lines 72–82, equation (5).** Set $\delta=t-s$, $A=2^\delta a$ and $B=A(t+2)/(s+2)$. Thus $`B>A>a>0`$. For an integrable positive reference density normalized to a probability, let $`h=w_1/w_0`$ and $f(u)=u^\delta$. The difference of normalized expectations is $`\mathrm{Cov}_0(f,h)/\mathbb E_0 h`$. Twice that covariance is the expectation of $(f(U)-f(V))(h(U)-h(V))$ for independent reference draws. This proves both orders. All cross moments used here exist by the fixed- $n$ exponential decay and $`s>0`$.

**Lines 84–88.** The product $`q_n/q_1=\prod_{k<n}(1+u^2/k^2)`$ is nondecreasing. With $y=\pi u$ the logarithmic derivative in $y$ of $q_1e^y/(1+y)$ is

```math
 \frac{1}{y(1+y)}-\frac{2}{e^{2y}-1}>0
```

by the strict quadratic Taylor lower bound on the exponential. The reference integral is
$J(v)=\Gamma(v+1)(v+2)/\pi^{v+1}$. Consequently $`\ell_n(t)/\ell_n(s)\ge 2^\delta\Gamma(s)J(t)/(\Gamma(t)J(s))=B`$. The factor $v+2$ is essential to this gain.

**Line 90.** Against $u^s e^{-\pi u}$ the reflected density has decreasing ratio $q_n$. Against $u^s e^{-2\pi u}$ its ratio $q_ne^{\pi u}$ is increasing by the previous calculation. For a reference rate $\lambda$, the resulting coefficient ratio is $(t/s)(2/\lambda)^\delta$. Rates $\pi,2\pi$ therefore give the upper bound $A$ and lower bound $a$, respectively. Positive summation with the two corresponding beta weights preserves the three inequalities.

**Lines 92–100, equation (6).** Suppress $j$ and write $`D_v=D_j(\theta^{-v})`$, $`L_v=L_j(v)`$ and $`R_v=R_j(v)`$. Put $g=1-A/B=\delta/(t+2)$. The following decompositions make every sign explicit.

```math
\begin{aligned}
 D_t-aD_s-g L_t
 &=\tfrac AB(L_t-BL_s)+(AR_s-R_t)+(A-a)D_s
 &&\text{for even }j,\\
 &=\tfrac AB(L_t-BL_s)+(A-a)L_s+(R_t-aR_s)
 &&\text{for odd }j .
\end{aligned}
```

All terms are nonnegative. Only the even case uses the premise $D_s\ge0$ proved below. Odd degree needs the **lower** bound on $R_t$. These formulas verify both the residual fraction and the leading constant.

**Lines 104–111, first half of (7).** Convexity bounds $k^{-2}$ above by the integral of $z^{-2}$ on its unit interval centered at $k$. Summation and $\log(1+z)\le z$ give $-\log q_n\le u^2/(n-1/2)$, also at $n=1$. The Gaussian moment is

```math
 \int_0^\infty u^t e^{-u^2/(n-1/2)}du
 =\tfrac12(n-1/2)^{(t+1)/2}\Gamma((t+1)/2).
```

Upon division by $`h_n=(t/2)_n/n!`$, use $(1/2)_n=\Gamma(n+1/2)/\sqrt\pi$ and [gamma duplication](https://dlmf.nist.gov/5.5#E5). The factor $`2^{t-1}\Gamma(t/2)\Gamma((t+1)/2)/(\sqrt\pi\,\Gamma(t))`$ is one. Thus

```math
 \frac{\ell_n(t)}{h_n}\ge
 \frac{(n-1/2)^{(t+1)/2}\Gamma(n)^2}{\Gamma(n+1/2)\Gamma(n+t/2)} .
```

**Lines 110–113, second half of (7).** For $X$ gamma distributed with shape $y$ and unit rate, $\mathbb E\sqrt X\le\sqrt y$ and $\psi(y)=\mathbb E\log X\le\log y$. Apply the first at $n$ and integrate the second from $n$ to $n+t/2$. The last display is bounded below by

```math
 \sqrt{\frac{n-1/2}{n}}
 \left(\frac{n-1/2}{n+t/2}\right)^{t/2}
 \ \ge\ \frac{1}{\sqrt2\,(t+2)^{t/2}} .
```

Both ratios attain their minimum over integers $n\ge1$ at one. The positive series for $(1-x)^{-t/2}$ is integrable against $w$ because $`t<D`$. Dropping its constant and applying (2) termwise proves $`L_j(t)\ge D_j((\sin\theta)^{-t})/[\sqrt2(t+2)^{t/2}]`$. The $n=j$ term already gives strict positivity of this last Jacobi integral. Multiplying by $g$ gives exactly $c$. As $t\downarrow s$, $a\to1$ and $c\to0$.

### Harmonic analysis and arbitrary probabilities

**Line 117, common normalization.** Put $Z=B(\beta+1,\alpha+1)$. For a radial kernel $F$ in the variable $x$, the operator with measure $\sigma$ has degree- $j$ multiplier

```math
 \lambda_j(F)=\frac{D_j(F)}{Z P_j^{(\alpha,\beta)}(1)},\qquad
 P_j^{(\alpha,\beta)}(1)=(\alpha+1)_j/j!>0 .
```

Indeed the harmonic projection kernel equals $`m_j P_j(2x-1)/P_j(1)`$, where $m_j$ is the dimension of the eigenspace. Radial integration at a fixed center gives the formula first for polynomials. Polynomials are dense in $`L^1(w\,dx)`$ and the row and column integrals of the absolute kernel difference are both its weighted $L^1$ norm divided by $Z$. The Schur bound therefore passes the multipliers to integrable kernels in operator norm. This handles $v\ge D/2$ as well. See [Bilyk–Grabner, §§2–3](https://arxiv.org/pdf/2410.22104#page=3) and [Anderson et al., Theorem 2.8](https://arxiv.org/pdf/2204.04015#page=16).

**Line 117, necessity and sufficiency.** A nonzero real degree- $j$ harmonic $Y$ for $j\ge1$ is bounded and mean zero. For $`0<|\eta|<1/\|Y\|_\infty`$, $(1+\eta Y)\sigma$ is a probability with excess $`\eta^2\lambda_j(\theta^{-s})\|Y\|_2^2`$. The premise forces $D_j(\theta^{-s})\ge0$. For bounded probability density $f$, the constant projection is one. The excess for $F$ equals $`\sum_{j\ge1}\lambda_j(F)\|\Pi_j f\|_2^2`$ by completeness and orthogonality. The series converges absolutely by bounded multipliers and Parseval. Apply (6) and (7) degree by degree with the common positive factor. This proves (1) for such densities.

**Line 119, smoothing.** For finite intrinsic $t$-energy, $\mu$ has no atoms. Average each point over its $\epsilon$-ball with respect to normalized volume. The resulting density is bounded by the reciprocal of a ball volume and the smoothed laws converge weakly to $\mu$. If the original distance $`d>4\epsilon`$, the new distance is at least $`d-2\epsilon>d/2`$. If $`0<d\le4\epsilon`$, for each first perturbed point the second ball lies within radius $6\epsilon$ of that point. The radial integral there is bounded by $C\int_0^{6\epsilon} r^{D-1-t}dr=O(\epsilon^{D-t})$. Dividing by the lower ball-volume bound $c_0\epsilon^D$ and averaging the first point gives $C'\epsilon^{-t}\le C'4^t d^{-t}$. These estimates hold for all sufficiently small $\epsilon$ on a fixed compact space. Dependence of the auxiliary constants on the space disappears on taking the limit.

For the other two kernels use $\theta^{-s}\le(\pi/2)^{t-s}\theta^{-t}$ and $\theta^{-t}\le(\sin\theta)^{-t}\le(\pi/2)^t\theta^{-t}$. Off the diagonal all three ball averages converge by continuity, including at the cut locus. Fubini for the nonnegative integrands and dominated convergence against $\mu\otimes\mu$ give convergence of all three energies. With infinite intrinsic $t$-energy the left side is $+\infty$, as is $H_t$. All coefficients are positive and the baselines finite, so the extended inequality is well defined.

**Line 119, equality for the chordal gap.** If $H_t=0$ then intrinsic $t$-energy is finite by the same comparison. Retain any one unit harmonic $Y$ of positive degree in the nonnegative expansion for the smoothings. In the limit,

```math
 H_t(\mu)\ge\lambda_j((\sin\theta)^{-t})\left|\int Y\,d\mu\right|^2.
```

The multiplier is strictly positive, so all such moments vanish. One can verify uniform density directly. The kernels $x^N$ normalized to have row integral one are finite sums of zonal harmonics. Their normalized mass outside any fixed radius $\rho\in(0,\pi/2)$ is bounded by
$\sigma(B_{\rho/2})^{-1}(\cos^2\rho/\cos^2(\rho/2))^N$. Hence their operators approximate continuous functions uniformly. This also proves the density used in the paper without needing a rate of heat convergence. Equality of all harmonic moments and the common mass now force $\mu=\sigma$. The reverse implication follows immediately.

**Line 123, spheres.** With geodesic angle $2\theta$ the radial weight has $\alpha=\beta=D/2-1$. In (2) the beta integrals coincide by reflection. Since $`e^{-\pi u}<1`$ for $`u>0`$, $`\ell_n(v)>b_n(v)>0`$ for every $n\ge1$. The even differences and odd sums are strictly positive. The density and smoothing arguments at exponent $s$ give the premise, then (1) follows. At $D=1$ the parameters are both $-1/2$, and $`P_j(\cos(2\theta))/P_j(1)=\cos(2j\theta)`$ gives the ordinary circle projection. There is no division by $\alpha+\beta+1$ here.

## Primary sources and priority

I opened the problem, submission, and cited papers directly. The mathematical dependency on outside results is limited to classical identities and the harmonic framework. The new proof works without assuming the sharp threshold theorem.

* **Problem and scope.** The [linked app](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90512), [canonical static page](https://openrsi.foundation/openrsi-physics/commons/p/PC-090512/), [public card data](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/main/data/commons/p/4525.json) and [revised issue #3731](https://github.com/OpenRSI-Foundation/physics-commons/issues/3731) identify the same question. I compared the card statement with the issue statement. The title mentions spheres, while the body specifies only the four projective families. The [revision request](https://github.com/OpenRSI-Foundation/physics-commons/issues/3731#issuecomment-7889099491) and [acceptance](https://github.com/OpenRSI-Foundation/physics-commons/issues/3731#issuecomment-7898278796) explain the restriction. The [#4451 acknowledgment](https://github.com/OpenRSI-Foundation/physics-commons/issues/4451#issuecomment-7904799290) confirms expert review. The catalog's open status is administrative evidence only.
* **Motivation.** [Open problems UP24](https://arxiv.org/abs/2504.04845), [§5, p. 10, Grabner's Question 5.1](https://arxiv.org/pdf/2504.04845#page=10) asks about positive starting exponents for distances equivalent to geodesic distance. That setting is broader. The qualification in the submission's `review.md` line 3 is appropriate.
* **Spectral theory.** [Bilyk and Grabner](https://arxiv.org/abs/2410.22104), [§2, equations (1), (2), (4)–(7), §3, (14) and Theorems 3–4](https://arxiv.org/pdf/2410.22104#page=3) support the parameters, radial law and coefficient criterion. Their $\kappa$ is one on projective spaces and $1/2$ on usual spheres. The angle form of the radial law fixes $Z$ directly. [§6, Theorem 8, Remarks 6–7 and Corollary 1](https://arxiv.org/pdf/2410.22104#page=18) distinguish the negative and zero starting cases, the conjectured extension, and chordal positivity. The proof under review supplies its own limit argument.
* **Projective intervals.** [Bilyk, Matzke and Nathe](https://arxiv.org/abs/2409.16508), [Theorem 1.3, p. 6](https://arxiv.org/pdf/2409.16508#page=6) give sufficient lower endpoints $m-2,2m-3,4m-5,7$ and uniqueness up to the integrability cutoff. Their [equation (9.1)](https://arxiv.org/pdf/2409.16508#page=35) also confirms the projection formula with diameter $\pi$.
* **Spheres.** [Bilyk and Dai](https://arxiv.org/abs/1612.08442), [Theorem 1.1(i), p. 2](https://arxiv.org/pdf/1612.08442#page=2) give uniqueness for the required powers in all spherical dimensions $d\ge1$ on taking their $\delta=-v$. Halving the distance multiplies the energy by $2^v$.
* **Closest prior art.** [Duncan, Zenodo v1](https://zenodo.org/records/24961652) is a preprint dated 7 December 2026 and published on the record on 8 December. The [downloaded PDF](https://zenodo.org/records/24961652/files/geodesic-energies.pdf?download=1) has 488,556 bytes, record MD5 `a27bf5949af4ec3b11bd5a8264ebbe42` and trace-matching SHA-256 `0b6baec91850d0b5d984a23a5607c7e787ef4b1acf578712a5cffa5d84424af5`. See also the [companion repository](https://github.com/Vexpatrix/geodesic-energies/tree/b15507c165d7fc64fa89f9a674121b158ff3833b). Theorem 1 on p. 2 gives the unique minimizer throughout the sharp interval with lower endpoints $(m-3)/2,m-2,2m-3,3$. His distance is $2\theta$, so for $`v>0`$ his kernel is $2^{-v}\theta^{-v}/v$ and his $z=1-x$. This positive rescaling preserves minimizers at each exponent. Lemma 1 on pp. 2–3 already gives positive odd modes and propagation from each nonnegative even mode. Its argument uses two cuts and a possible mode-dependent sign change. The degree-uniform estimate in §3.1 concerns a ratio at the critical exponent. Neither step states the simultaneous two-exponent estimate with the chordal term in (1). His Theorem 2 also explains the danger of extending the problem to other metrics.
* **Additional checks.** [Anderson, Dostert, Grabner, Matzke and Stepaniuk](https://arxiv.org/pdf/2204.04015#page=16) give the addition formula and study chordal and Green energies. [Beltrán et al.](https://arxiv.org/pdf/2612.00172) address asymptotic energy on embedded submanifolds. [Damelin and Nathe](https://arxiv.org/pdf/2410.01489) address subharmonic kernels. I found no matching two-gap lower bound in these comparisons.

**Duplicate search.** I searched [Physics Commons issues](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=repo%3AOpenRSI-Foundation%2Fphysics-commons+%22PC-90512%22+in%3Atitle%2Cbody%2Ccomments) across both states, including comments, under `PC-90512`, `PC-090512`, `90512` and combinations of geodesic, Riesz, Haar, projective, chordal and Duncan. The relevant hits were #3731 and #4451. I also searched web and arXiv literature for geodesic Riesz energy gaps, exponent propagation, chordal comparisons and Jacobi coefficient estimates, and inspected the public problem entry. I found no earlier equivalent quantitative claim. This search cannot establish absolute priority or exclude unindexed work. Credit for qualitative propagation belongs to earlier work.

## Reproduction and numerical checks

The [submitted diagnostic](https://github.com/DTitovAI/physics-commons-research/blob/7fe27073566128435b2c2639b14a22a48ad48ec2/pc-90512-energy-comparison/check.py) is a finite stress test. The argument above establishes the universal claim. Run `python3 -I -S -B verify_review.py` for the independent checks, or append `--pinned-dir DIR` with the eight pinned files to verify hashes, replay in a fresh disposable copy, compare raw estimates and exercise a mutation of the original checker. The default run requires only the standard library and contains no pinned source files. See [verification_output.txt](verification_output.txt) for the complete replay and child-process results.

**Provenance.** The manifest SHA-256 is `f00e5ce73265d570ca8219d8766bf593ea78c38b4a476f4af4177a172e3181ea`. The original `python3 -B check.py` on Python 3.14.7 and the isolated replay both exited zero with empty stderr. Both produced exactly the submitted 284 bytes, SHA-256 `732ce5696f1f886309d3251c67b4318ee629f854fd14fe00cbc8edcc487f60ab`. The verifier also passed without the pin. The temporary path appearing in the traceback is specific to this run.

**Submitted code and accompanying notes**

| Lines | Check and outcome |
|---|---|
| `check.py` 4–24 | The generalized binomial product and the power recurrence are correct. The grid has five interior $x$ values and four positive $u$ values. The cosh relative error test at $2\cdot10^{-12}$ and combined absolute error test at $10^{-12}$ passed. Positivity bounds each discarded tail by $z^{1901}\cosh(\pi u)$. For the combined error use $2(0.98)^{1901}(1+100/9)$ via $\coth y\le1+1/y$. For the first cosh relative error use $(0.975)^{1901}24^3$ via $`e^\pi<24`$. Both truncation bounds are below $10^{-15}$ before rounding. |
| `check.py` 26–40 | The coefficients match the [Jacobi binomial formula](https://dlmf.nist.gov/18.5#E8) at $\cos 2\theta$. The Jacobian is $2\pi z^3$ for $\theta=(\pi/2)z^4$. The integer conversion of $2\beta+1$ is exact for the tested spaces. The common factor $1/2$ relative to $D_j$ cancels in the ratio. |
| `check.py` 42–54 | Both constants match (1). All 48 positive tests passed at 16,384 midpoints, plus the degree-two negative control. The independent angular intervals establish the signs. Across 147 estimates from 49 calls, the maximum distance outside the corresponding interval was below $6.2\cdot10^{-9}$. This measures distance to an interval, and does not bound the error inside a wider chordal interval. |
| `check.py` 55–64 | The grid has $15\cdot4=60$ gamma comparisons. Independent log-gamma evaluation gives a minimum ratio above 1.19. The documented command keeps assertions enabled. Avoid `-O` since it also removes `assert __debug__`. |
| Submitted `review.md` 10–16 | For $n=1,v=2$, the ascending coefficient is $`8\int_0^\infty u^3/\sinh(\pi u)\,du`$. Odd exponential rates yield $96(1-2^{-4})\zeta(4)/\pi^4=1$. The extra $e^{-\pi u}$ gives even rates and $96\cdot2^{-4}\zeta(4)/\pi^4=1/15$. Omitting $2^v$ divides both by four. The comments on the tilt, parity, smoothing and limit of constants agree with the derivation. |
| `README.md` 5–7, `log.md` 5–9, `trace.jsonl` 1–17 | Seven embedded snapshot digests check, the last five match the pinned files, and the earlier proof lacks the final sphere paragraph. Both recorded runs have the pinned script hash, zero status and matching output. The card digest in record 1 matches the public card serialized in its field order with two-space indentation and no trailing newline. The trace is expressly selective. Local consistency does not authenticate unrecorded work or chronology. |

### Independent method in [verify_review.py](verify_review.py)

1. I used the [terminating Jacobi hypergeometric polynomial](https://dlmf.nist.gov/18.5#E7) in $y=\sin^2\theta$. Exact normalized beta moments verify 1,640 instances of (2), including the zeros. Direct composition of the integrated binomial series for arcsine with cosh verifies 48 coefficients independently of the ODE.
2. Expanding $\prod_{k=1}^{n-1}(k^2+u^2)$ and integrating the odd and even exponential sums gives rational values for both moments when $v$ is even. I generated $\zeta(2r)/\pi^{2r}$ from the [partial fractions of cotangent](https://dlmf.nist.gov/4.22#E3) and division of the sine and cosine series. With Machin's identity and alternating arctangent bounds for $\pi$, this verifies 240 triples in (5) for $n=1,\ldots,16$ and all pairs among $2,4,\ldots,12$, plus 96 squared comparisons in (7).
3. For geodesic coefficients I directly integrated the angular polynomial times the singular power, independently of both (4) and the submitted midpoint rule. For $h=\pi/2$, substitute $\theta=hz$. Each trigonometric monomial is $\sin^p(hz)\cos^q(hz)$ with $p\ge D-1$. Differentiating in the angle preserves $p+q$, and the sum of absolute coefficients grows by at most a factor $p+q$ per derivative. The derivatives below $p$ vanish at zero. Integrating the Taylor polynomial through degree 255 against $z^{-v}$ is legitimate termwise. Before multiplication by $h^{1-v}$, the integrated remainder is at most

```math
 \frac{[h(p+q)]^{256}}{256!\,(257-v)}.
```

   Integer rounding encloses each term outward. Rational powers are bracketed by integer power comparisons. For the chordal angular integral, put $a_0=(D-t)/2$, $b_0=\beta+1$. Direct beta moments give

```math
 \tfrac12 B(a_0,b_0)\frac{(t/2)_j(b_0)_j}{j!(a_0+b_0)_j}.
```

   For integer $b_0$ the beta factor is rational. For $b_0=1/2$ the verifier shifts $a_0$ by 32 and bounds $\Gamma(z)/\Gamma(z+1/2)$ between $1/\sqrt z$ and $\sqrt{z+1/2}/z$ by Cauchy–Schwarz at $z$ and $z+1/2$. The signs and margins use the intervals before conversion to display decimals.
4. All 48 submitted comparisons and 28 additional ones passed, including $S^1$ with $t=0.99$, $S^4$, $\mathbb{CP}^2$ and $\mathbb{RP}^7$ with $t-s=0.001$. The smallest certified lower endpoint among the 48 exceeds $5.34\cdot10^{-5}$ in angular units, at $\mathbb{OP}^2$, degree 8. At $\mathbb{RP}^{14}$, $s=0.4$, degree 2, the angular integral rounds to $-0.00086223715295219$. The enclosure has width below $10^{-24}$. This negative case violates the premise and correctly detects an unconditional positivity assertion.

### Mutation controls

Changing $a$ to $2a$ in a separate copy of the submitted checker caused the intended assertion at line 50 to fail with exit 1. Each independent control below also ran in a separate process. The parent checks exit 1 and the expected rejection message. A crash, unrelated failure or surviving mutation fails the audit.

| `--mutant` | Deliberate error | Witness |
|---|---|---|
| `reflection` | Remove $(-1)^j$ | Exact moment, $D=2$, $j=n=1$ |
| `diameter` | Omit $2^v$ | $n=1,v=2$ normalization |
| `odd-lower` | Use $A$ for the lower reflected bound | $n=1,s=2,t=4$ |
| `no-tilt` | Keep the gain after replacing $B$ by $A$ | Even algebra with $`L_s=R_s=1`$, $`L_t=R_t=A`$, gain $1/4$. This tests the inference from those weakened bounds. |
| `gaussian` | Replace $n-1/2$ by $n$ | $`q_1(1)\le9/25<4/11<e^{-1}`$ from the first three factors |
| `all-positive` | Require unconditional positivity | Negative real projective degree-two control above |
| `double-a` | Double the leading coefficient | $\mathbb{RP}^2$, degree 1, upper bound for the mutated gap below $-0.026$ |
| `large-remainder` | Multiply $c$ by 64 | Same mode, upper bound below $-0.62$ |

## Gap and editorial notes

No mathematical correction is required. Three optional clarifications would ease checking.

* At line 117, display $1/(ZP_j(1))$ and the one-sentence $L^1$ approximation argument above to make the common multiplier explicit for singular kernels.
* At line 119, specify **nonconstant** when retaining a projection and state $\theta^{-t}\le(\sin\theta)^{-t}$ before treating $H_t=0$. The preceding cancellation of constants and the elementary sine inequality already justify both points.
* In the title or opening attribution, describe the contribution as a quantitative comparison of excess energies. The factor $a$ can be below one, for example $a=2/\pi$ at $s=1,t=2$, so the leading term alone does not assert monotonicity of the unscaled excess. The submission's displayed inequality is unambiguous. Keep Duncan's priority and the intrinsic metric restriction visible.

VERDICT: Confirmed correct
