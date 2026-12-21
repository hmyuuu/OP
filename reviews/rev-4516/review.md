# Review of PC-677, submission #4516

**Recommendation — accept the partial analytical result.** Both theorems hold under the stated assumptions. The sole correction I recommend concerns the description of the crop test. The proof, numerical bounds and code outcomes survive review. I found no duplicate of the combined result in the sources checked.

[Issue #4516](https://github.com/OpenRSI-Foundation/physics-commons/issues/4516) by Denis Titov, [pinned directory](https://github.com/DTitovAI/physics-commons-research/tree/c35175e6530f70e0e5d73d61a21ba83251007f2d/pc-677-timed-visits), [proof with line numbers](https://github.com/DTitovAI/physics-commons-research/blob/c35175e6530f70e0e5d73d61a21ba83251007f2d/pc-677-timed-visits/proof.md). Review date 2026-12-22 in Taipei. All line numbers below refer to this commit.

| Data and assumptions | Sharp compatible microscopic rate | Finding |
|---|---|---|
| Any common finite crossing depth, even with a bounded visible-path horizon and arbitrarily fine retained levels | $0$ | Exact matching at every positive sufficiently small damping. No ergodic zero-rate minimizer once a whole asymmetric visit is specified. |
| Full stationary record of both original levels, including anonymous event times | $c/C$ | Attained. Labelled refinements retaining these levels have the same optimum. |
| $m\ge2$ visits, intervening gaps, known intensity and §6 stopped likelihood assumptions | $`[D_m-b_*]_+/((m-1)C)`$ for $`b_*\ge d`$ | Infeasible for $`b_*<d`$. The cap constrains the **entire microscopic visit** under equal entry weighting. |

Here $u\ne0$, $`0<r<1`$, $d=2u^2$, $c=d(1-r)/(1+r)$, $D_m=d+(m-1)c$ and $C=129/64$. The mechanism is that an odd hidden state can carry substantial initial reversal divergence while dissipating very slowly. The observable full record keeps producing new divergence at rate $c/C$. Matching any preassigned finite block allows the model to change with the depth.

**Scope.** The [official card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-677), [direct statement at PC-000677](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/0531da47574cddb22cad93caf60d784dea44c4cc/data/commons/p/33.json) and [founding data](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) support a partial answer to the crossing-law, higher-order and refinement questions. The checker concerns a rational finite-state realization for one all-even noisy Poisson flip law at $f/\gamma=2,\ \eta=1/2$. The checker label provides no mathematical test of this construction. Its admissible class allows smooth degenerate diffusions, asymmetric stationary measures under a fixed physical involution, arbitrarily slow mixing and growth of dimension with depth. No score, general inverse solution, uniform ellipticity result, or mechanical Langevin extension follows.

## Detailed proof checks

### Observation, sampling and KL

**Lines 7–25.** With even position, reversing the path swaps crossing directions and carries gaps with their endpoints. The rule uses actual crossings. The order of quantifiers is essential. A single target works for every depth, with a new family of compatible models allowed at each depth. Zero at every finite depth gives no common zero-rate model. The refinements here use distinct levels in $(-1,1)$ and bounded depth in the refined event sequence.

**Lines 29–41, (1).** Start with the stationary two-sided Gaussian law at cycle starts. Each AR covariance is positive definite by independent innovations with positive variance. The four bare lengths in units of $1/64$ are $26,4,26,8$. Write $`V_i=L_i+I_i+R_i`$ and $`A_i=V_i+O_i`$. Then

```math
V_i=7/8+T_i+G(H_i),\qquad A_i=1+T_i+G(H_i)+G(J_i).
```

Both entire sequences are independent of $Y$. The lognormal mean is one and symmetry gives $\mathbb E G=1/128$, hence $\mathbb E A_i=129/64$, visit intensity $64/129$ and crossing intensity $256/129$. The stationary expectation of a shifted functional is $`\mathbb E_{\rm start}\int_0^{A_0} f(\tau_s\omega)\,ds/C`$. Translation shifts the two ends of the integral by equal expected amounts by cycle stationarity. Invariant sets restrict to invariant sets of the ergodic section shift. Correlations across cycles cause no renewal assumption.

**Lines 43–47.** $F(y)/F(-y)=e^{2y}$. Together with $`T=L+R-2l>0`$ this gives the claimed inverse, with $Z=\log T+1/2$. The two short gaps invert independently by the strictly increasing $G$. The smooth inverse has nonsingular derivative on the open support since $`T>0`$ and $`F'>0`$. Both flanks have unbounded support. The short ranges $(4,5)/64$ and $(8,9)/64$ distinguish $I$ from $O$ and from the long gaps. A previous $I$ gives the prior $H$ and changes the prediction of the next $I$ at its designated phase. This rules out first-order semi-Markov behavior on the crossing labels. A decoded vector of entire cycles can itself have a Markov description.

**Lines 49–53, (2).** In a reversed visit string the $Y$ block changes sign and order, the even blocks reverse, and the inter-visit $J$ block has the appropriate index offset. Independence, stationarity and reversibility of the even blocks remove their KL. The initial Gaussian contributes $(2u)^2/2$. For the same preceding value $y$, the conditional means are $ry\pm(1-r)u$ with variance $1-r^2$. Thus each further term is $2u^2(1-r)^2/(1-r^2)=c$. Equivalently $D_m=2u^2{\bf1}^\top G^{-1}{\bf1}$ for the AR covariance. This is an event-weighted divergence.

### Diffusion and reversal

**Lines 57–65.** At $-b,-a,a,b$ the derivative of the cosine is nonzero, and $W=1$ near each join. Directions and order follow from increasing phase. The smooth bump integrals supply exactly the four excess lengths. $Y,Z,H$ update only on $O$, where the clock uses $J$. $J$ updates only on $I$, where it uses $H$. In particular the $J$ used in $O_i$ is the one after the $I_i$ update. This harmless indexing gives the desired independent stationary sequence. A nonnegative symmetric gate squared and integrated produces the prescribed unit transition, with reflected parameter $1-s'$. The reflected pair of flank bumps and odd $Y$ make $W(\Theta z)=W(z)$.

**Lines 67–69.** Inverse additive time change gives drift divided by $W$ and diffusion amplitude divided by $\sqrt W$. No stochastic change of spatial coordinates occurs. Smooth, flat gates allow the models to join even where the transition mean has different endpoint derivatives. The explicit operational dynamics exist globally and $s(t)\le t$. Over each revolution the linear Gaussian transition has contraction norm strictly below one and full innovation covariance on the hidden coordinates. A stationary recursion driven by independent innovations, with conditional bridges, gives an ergodic section process. The suspension gives ergodicity for the continuous flow. Operational phase is uniform, with phase-dependent hidden mean for the attaining model. The physical invariant measure is $W\pi/C$ since $\pi W=C$. This also recovers length bias at a stationary origin.

**Lines 71–75.** For test functions $h,k$ the adjoint identity is

```math
\int h(\mathcal L k/W)\,W\,d\pi/C
=\int k(\mathcal L^*h/W)\,W\,d\pi/C .
```

Apply the involution after this adjoint. The phase drift returns to the forward drift. It is important that the involution preserve $W$ even though it can change $\pi$. The symmetric even OU updates contribute zero. For an active block put $q=ds'/ds$. The physical drift difference is $q\Delta b/W$ and covariance per unit time is $`2\lambda q\,{\rm Id}/W`$. The conditional KL density is $q|\Delta b|^2/(4\lambda W)$, extended by zero at $q=0$. The shift is in the noisy range and bounded for each fixed model, including at section starts. The minimal Brownian shift can be recovered on the active block from its coordinate martingale, so the drift cost is an equality. Bounded-horizon exponential integrability follows immediately. The initial log ratio is affine in Gaussian coordinates at each phase with bounded coefficients, integrable also after multiplication by $W$ since $W$ grows at most like a constant times $1+e^Z$. It disappears after division by time. Integration against $W\pi/C$ gives cost per revolution divided by $C$.

### Complete record

**Lines 79–84.** A crop discards partial gaps at the window ends. A complete triple with the middle gap in the $I$ range corresponds exactly to four events of a visit. The rule works on anonymous times and commutes with reversal. Relative to a stationary origin, visit starts are sums of $A_i$ minus the random origin offset, and ends add $V_i$. Consequently bias, offset, inclusion, first selected index and count depend only on independent even data and an auxiliary uniform variable. Inclusion of one *flank* alone would not have this property. Selected visits are consecutive. Given their count, shift invariance of $Y$ therefore gives the original Gaussian block. Count is reversal invariant. Integrating allowed starts gives

```math
\mathbb E N_t=C^{-1}\mathbb E_{\rm start}(t-V_0)_+,\qquad
D(\text{extraction}\Vert\text{reversed extraction})
=c\,\mathbb E N_t+(d-c)\Pr(N_t>0).
```

Divide by $t$ and apply dominated convergence to $`(1-V_0/t)_+`$. Data processing gives the lower bound even as a liminf for any compatible realization.

**Lines 86–97, (4).** With $\lambda=-\log r$, subtracting $g$ leaves stationary OU fluctuations. End means $u$ and correlation $r$ give the correct section process. Physical reversal replaces $g(s')$ by $-g(1-s')=-g(s')$, yielding $\Delta b=2(g'+\lambda g)$. Since $g''=\lambda^2g$, the integrand is $(gg'/\lambda+g^2)'$. The endpoint derivatives are $\pm\lambda u\tanh(\lambda/2)$ with opposite signs, giving $2u^2\tanh(\lambda/2)=c$. A constant mean costs $`\lambda u^2>c`$ by $`\tanh z<z`$ for $`z>0`$. Independently the stationary OU bridge interpolates the endpoint mean difference $2u$ by

```math
2u\,\frac{\sinh(\lambda s')+\sinh(\lambda(1-s'))}{\sinh\lambda}=2g(s').
```

The conditioned bridge laws coincide. Thus the only new KL per cycle is the Gaussian transition contribution, attaining $c/C$.

### Finite-depth alternatives

**Lines 101–111, (5).** At fixed $m$ positivity of $E=G_\epsilon$ persists for small $\epsilon$ by continuity. For the dual vector $h$ the basis coefficients are $E^{-1}{\bf1}$, so $`\|h\|^2=S_\epsilon`$. The domain list $`v_0,\ldots,v_{m-2},h`$ and image list $`v_1,\ldots,v_{m-1},h`$ have equal Gram matrices including the mixed products. A zero linear combination maps to zero by preservation of squared norm. Equal dimensions of orthogonal complements allow extension. A fixed vector pairs equally with each $`Q^iv_0=v_i`$, hence is proportional to $h$. The axis weight is $1/S_\epsilon$.

**Lines 113–120.** Cyclicity implies multiplicity at most one for eigenvalue $-1$ as well, since the powers of $Q$ project onto only one line in that space. A spare dimension therefore suffices for a $\pi$ rotation. In a rotation plane use the projection of $v_0$ as the first direction and flip that direction. This makes $A\Omega A=-\Omega$, $`Av_0=-v_0`$ and $Ah=-h$. The total dimension is at most $m+1$ before optional padding. For centered drift $M=-\epsilon {\rm Id}+\Omega$, $M+M^\top=-2\epsilon {\rm Id}$, giving invariant covariance identity and innovation covariance $(1-e^{-2\epsilon}){\rm Id}$. The lag- $k$ covariance is $`e^{-\epsilon k}E_{0k}=G_{0k}`$ for $`k<m`$. Gaussianity upgrades this to the whole block law. Physical reversal conjugates $M^\top$ back to $M$ and changes $\mu$ to $-\mu$. Since $\Omega\mu=0$, the drift difference is $2\epsilon\mu$. The two costs are $\epsilon u^2 S_\epsilon$ per transition and $2u^2 S_\epsilon$ for the state at readout. For $m=1$ only the axis is needed.

**Lines 122–126, (6).** Set $a_0=e^{-\epsilon}$, $`p=r/a_0<1`$. For $m\ge2$ the vector $E^{-1}{\bf1}$ has endpoints $1/(1+p)$ and interior entries $(1-p)/(1+p)$. Multiplication by $E$ checks this directly. Its sum is $1+(m-1)(1-p)/(1+p)$, also valid for $m=1$. Thus $`d\le 2u^2S_\epsilon\le D_m`$ and $`2u^2S_\epsilon\to D_m`$. The rate tends to zero at fixed depth. Each positive damping preserves ergodicity, whereas zero damping conserves the fixed-axis component. Independence of the three even processes gives exact joint cycle laws.

**Lines 128–135.** With the entire microscopic state retained, the Markov chain rule over unit segments has a common initial KL plus $n$ copies of one expected conditional KL by stationarity. Zero asymptotic rate forces finite initial divergence and zero conditional term. Relative entropy on increasing window fields then stays finite even on the one-sided path space. Distinct stationary ergodic path laws are singular there by continuous-time averaging of a distinguishing bounded cylinder test. Continuous-time averaging avoids any assumption of ergodicity for the unit-time shift. Equality of microscopic laws would imply equality of reversal-compatible visit Palm laws, contradicting $`d>0`$. This nonattainment argument applies once asymmetric data are imposed.

**Lines 137–141.** A $k$-gap word needs at most $k+2$ cycles. Each allowed event phase occurs once per cycle, giving the sum of start-phase probabilities divided by $C$. Any horizon $t$ intersects at most $\lceil t\rceil+2$ cycles because $A_i\ge1$. The same list contains the cycle determining the stationary tilt. Within an arc each excess is determined by its duration, so the fixed integrated bump gives the entire strictly increasing time map and its inverse. Thus cycles determine exact visible paths, including all intermediate first hits. Extra interior levels add deterministic phase locations, twice per cycle, with no increase in the cycle bound at fixed word depth. For a finite collection choose the maximum required cycle depth. For full labelled refinements project to the retained original levels. No joint observations at unbounded time separations or anonymous superposition with new levels are asserted.

### Stopped likelihood and sharp cap

**Lines 143–156, (7).** The assumptions are strong enough. The first visit is distributed under the entry Palm law. Pairing an entry with its exit pushes that law to the exit Palm law with the same intensity by stationary point transport. For an $m$-block, the reverse start corresponds to the last forward exit. Index shift by $m-1$ preserves Palm weights even for correlated durations. Therefore the reversed first microscopic visit contributes exactly $B$.

For clarity, realize entry sampling by summing over entries in a unit time interval and dividing the expectation by the intensity. For each term the inclusion indicator is known by the paired exit. Strong Markov at that exit therefore gives the continuation kernel from the actual endpoint, without a bias toward the next gap. The same reasoning holds under the reversed law. With finite $B$ its continuation kernel is needed only where the first-visit laws permit comparison. Infinite $B$ makes (7) vacuous. The identifiable stopping sections ensure the same subsequent-exit path rule in both laws.

For the time $\tau$ to the $(m-1)$-st following exit, the stopped fields at $\tau\wedge n$ increase to the stopped path field up to $\tau$ by continuity and almost sure finiteness under the relevant laws. Relative entropy increases to its value on the generated field. The nonnegative cost integrals increase to the full integral. No unbounded-time Novikov assumption is needed. If $e_i$ are consecutive exits, the partition identity is

```math
\sigma=\mathbb E f(0)
=\mathbb E\sum_i {\bf1}_{e_i\le0<e_{i+1}} f(0)
=C^{-1}\mathbb E_{\rm exit}\int_0^{e_1} f(t)\,dt
```

with $e_0=0$ in the Palm expectation. The last equality follows from stationary integration over possible exit times and Tonelli. This argument uses stationary cost density and bi-infinite visits. There are exactly $m-1$ segments after the first exit. Chain rule and data processing give $D_m^{\rm obs}\le B+(m-1)C\sigma$. A volume-almost-everywhere drift statement alone would not justify applying the stopped inequality at hits.

**Lines 158–164, (8).** One-visit data processing gives $B\ge d$. Equation (7) and nonnegativity give the claimed lower bound. At an entry the section is unweighted by duration. The whole readout block stays frozen through the visit, including the even quadratures of the slow modes. Frozen $Z,H$ are even and $J$ has a stationary symmetric OU update on $I$. The physical time map on the microscopic visit has an inverse obtained by integrating $1/W$, and commutes with reversal. Only the initial readout block contributes, giving $B=d$ or $B=2u^2S_\epsilon$. The bounded shifts and explicit smooth section dynamics justify the stopped assumptions for both witnesses, including their product.

**Lines 166–173.** Weight the two independent scalar outputs by $\sqrt\alpha,\sqrt{1-\alpha}$ and scale their means by these same factors. The readout has mean $(\alpha+1-\alpha)u$ and covariance $(\alpha+1-\alpha)G$. This is Gaussian superposition. Costs add in operational coordinates and physical averaging gives the same divisor $C$. Consequently

```math
 B=\alpha\,2u^2S_\epsilon+(1-\alpha)d\le \alpha D_m+(1-\alpha)d=b_*,
 \qquad C\sigma\longrightarrow(1-\alpha)c=(D_m-b_*)/(m-1).
```

Here $`\alpha=(b_*-d)/(D_m-d)`$ on $[d,D_m]$. At $d$ the full witness attains the bound. At and above $D_m$ the slow witness gives infimum zero, with nonattainment as above. The proof needs no assertion of attainment in the interior. Subtracting (8) from $c/C$ gives $`\min\{c,(b_*-d)/(m-1)\}/C`$ exactly. Along any family tending to zero rate, (7) implies $\liminf B\ge D_m$.

## Replay, independent arithmetic and controls

[Submitted verifier](https://github.com/DTitovAI/physics-commons-research/blob/c35175e6530f70e0e5d73d61a21ba83251007f2d/pc-677-timed-visits/check.py), [expected output](https://github.com/DTitovAI/physics-commons-research/blob/c35175e6530f70e0e5d73d61a21ba83251007f2d/pc-677-timed-visits/checks.txt), [internal review](https://github.com/DTitovAI/physics-commons-research/blob/c35175e6530f70e0e5d73d61a21ba83251007f2d/pc-677-timed-visits/review.md).

I retrieved the submission at the exact Git commit through read-only GitHub requests. All seven SHA-256 entries matched. In the disposable copy, `python3 -I -B check.py` on Python 3.14.7 exited 0. Output matched `checks.txt` byte for byte, 547 bytes. The [transcript](verification_output.txt) includes the replay, source fingerprints, failing mutations and independent runs. No third-party source files accompany this review.

The [independent verifier](verify_review.py) runs offline with `python3 -I -B verify_review.py`. Adding `--pinned-dir /path/to/pc-677-timed-visits` checks the manifest against a fixed digest, hashes each file and audits trace consistency and reported decimals. Adding `--test-pinned` also runs four changes to the verified script in memory through isolated subprocesses. It leaves the supplied files untouched.

* **`check.py` lines 1–57.** Assertions are required. Positive pivots, inverse identity, shift isometry, fixed vector, lag recovery and reflection tests are sound for the examples. In the nonorthogonal basis the metric check needs a transpose. With $P$ the index reversal, $PQP=Q^{-1}$ on $`v_1,\ldots,v_{m-1},h`$ by the shift and symmetry of the dual coefficients. These span in the tested cases. Consequently $-PQ^{m-1}$ reverses the shift and negates $v_0,h$. The proof's spectral argument is independent of this implementation.
* **Lines 59–92.** The loops cover $8\cdot3\cdot3=72$ AR cases and four non-AR cases. The matrix and cap comparisons use fractions. The log-rate inequality at line 78 uses floating point with slack $10^{-12}$. My procedure solves by rational $LDL^\top$, subtracts the rank-one matrix $\mathbf1\mathbf1^\top/S_\epsilon$ from $E$, builds the shift in the remaining $m-1$ dimensions, and maps its forward orbit to the negative inverse orbit for reflection. It verifies 81 AR blocks, eight mixed-sign blocks and 576 cap cases including negative $u$. For $`z=(1-a_0)/(1+a_0)`$ the first 12 positive terms of $2\mathrm{atanh}z$ bound $\epsilon$ from below, with tail at most $`2z^{25}/[25(1-z^2)]`$. These rational intervals certify the rounded rates.
* **Lines 94–109.** The integrand is proportional to $e^{2\lambda s'}$. Composite Simpson with 2048 cells has ratio to the exact integral $`z(1+4e^z+e^{2z})/[3(e^{2z}-1)]`$ with $z=2\lambda/2048$. Across the eight examples the largest absolute discretization error is about $2.3242\cdot10^{-13}$, inside $10^{-11}$. Even the fourth-derivative bound $4(2.31)(2\cdot2.31)^4/(180\cdot2048^4)$ is below $1.4\cdot10^{-12}$. The independent test also subtracts initial KL from the joint Gaussian path KL on 18 rational OU grids. Every difference equals $c$ exactly.
* **Lines 111–145.** The decoder can omit the flank-range guard on valid complete gap lists because all $I$ gaps with neighbors already have long flanks. Maximum seeded inverse error was $1.11\cdot10^{-14}$ against $2\cdot10^{-11}$. Separately I integrated all origin cells of a periodic rational timing example with two different odd paths and seven horizons. All 21,672 windows passed the count, censoring and signed reversal checks. The analytical argument above covers correlated Gaussian cycles and unbounded waits.
* **`README.md` lines 3–16, `review.md` lines 5–11 and 23–30, `log.md` and `trace.jsonl`.** Scope and example agree with the proof. All six embedded note digests, eight snapshot digests, five latest snapshots, two recorded runs and twelve independently retrieved source hashes checked out. The [trace](https://github.com/DTitovAI/physics-commons-research/blob/c35175e6530f70e0e5d73d61a21ba83251007f2d/pc-677-timed-visits/trace.jsonl) is selective by disclosure. Digest agreement verifies consistency, without establishing completeness or authorship.

For $u=1,r=1/2$, $D_m=2+(m-1)2/3$ and $c/C=128/387$. At depth eight $D_8=20/3$. For $m\ge2$ the fixed-vector relation yields $`v_m=v_0-pv_1+pv_{m-1}`$. Thus the next covariance is $r^m+a_0^m(1-p^2)$, compared with target $1/256$ at $m=8$.

| $a_0$ | Microscopic $B$ | Rate | Lag eight |
|---|---:|---:|---:|
| 0.99 | 6.60402685 | 0.016464543 | 0.6912809 |
| 0.9999 | 6.66604440 | 0.000165368 | 0.7532565 |
| 0.999999 | 6.66666044 | 0.000001654 | 0.7538998 |

The last rate is strictly below $0.000002$ and all three next covariances exceed $0.69$. The finite models diverge from the target just beyond the required depth.

**Negative controls.** Restoring the trace's earlier metric error, reversing the damping correction, dropping $g'$ and halving the decoder each gave exit 1 at the anticipated assertion, respectively lines 53, 47, 107 and 130. The separate verifier rejected all nine of its own mutations with the specified failure reasons. These cover damping, parity, positivity, constant OU mean, replacing $B$ by $d$, missing flank swap, physical tilt, partial visits and length-weighted exit sampling.

**Editorial correction, `check.py` line 140 and `checks.txt` line 7.** The 18,000 crops are $60\cdot24\cdot25/2$ nonempty contiguous lists, each checked in both directions. Only 10,320 contain a gap above 100,000. In each 24-gap parent the two enormous gaps occupy zero-based indices 8 and 10. The number containing either is $9\cdot16+11\cdot14-9\cdot14=172$. Suggested wording is “Checked 18,000 crops in both directions, including 10,320 containing a gap above 100,000.” This changes no estimate, proof or pass condition. For clarity at proof line 164, “the frozen Gaussian block with odd scalar readout” would also avoid suggesting every coordinate is odd. Lines 113 and 164 already specify the mixed parities.

## Citation and duplicate audit

I opened all seven cited arXiv records and their primary PDFs. Each identifier, author attribution and subject matches. The following checks cover the uses in the issue and the author's `review.md` lines 13–21.

| Direct source and locator | What the source supports |
|---|---|
| [Fritz and Seifert, 2603.05170v2](https://arxiv.org/pdf/2603.05170), Eqs. (5), (12), (18) | Transition frequencies and times supply a bound without requiring Markovian events in their overdamped setting. The odd hidden modes and degenerate clock here fall outside that argument. |
| [Dieball and Godec, 2412.02675v3](https://arxiv.org/pdf/2412.02675), p. 8, milestoned observables | Coarse graining can fail to commute with reversal. In #4516 the direct event map and cropped triple test explicitly commute. |
| [Seifert, 2512.07772](https://arxiv.org/pdf/2512.07772), Box 2 | Reviews Markovian events, memory and snippet-based bounds. Only microscopic exit states serve as restart points here. |
| [Blom, Song, Vouga, Godec and Makarov, 2310.06833v2](https://arxiv.org/pdf/2310.06833), pp. 1–4 | Memory truncation and naive reversal can create misleading waiting-time terms. The present proof uses exact observed path reversal. |
| [Da Costa and Pavliotis, 2212.05125v3](https://arxiv.org/pdf/2212.05125), Eq. (3), Theorem 4.1, §6.2 | Background for diffusion reversal, noisy range and quadratic drift cost. Their short-time involution expression would retain an asymmetric initial-law divergence. This submission defines a long-time rate and derives the needed conditional cost directly. |
| [van der Meer, Degünther and Seifert, 2211.17032](https://arxiv.org/pdf/2211.17032), p. 2, general setup | Time-resolved snippets with Markovian endpoints can include non-Markovian events. Nothing in (7) requires a restart from the visible label alone. |
| [Dobrynin and Stroujkova, 2611.24898](https://arxiv.org/pdf/2611.24898), pp. 2–5 and supplement S7 | The finite-state sensor has even reversal and can need hidden dissipation despite a reversible observation. The specific checker parameters come from the official task listing. |

### Earlier submissions

I checked the [official catalogue](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) and its [public repository copy](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/main/data/commons_contributions.json). The catalogue has five earlier PC-677 solutions. GitHub title/body searches covered open and closed issues for PC-677, PC-000677, and combinations of timing, waiting, entropy, odd variables, depth and dissipation.

* [Soga #13](https://github.com/OpenRSI-Foundation/physics-commons/issues/13), [pinned proof lines 10–50](https://github.com/gawakkyu0603-bit/physics/blob/d1f468aa0b0337474f00d851468ba93e28e20269/OpenRSI-Physics/physics-commons-pc677/proof.md#L10-L50). Already obtains zero short-data cost and full-record attainment. The sensor is chosen for a prescribed onset depth, short data are reversal symmetric, and a conserved odd sign permits a nonergodic zero-rate match. The fixed asymmetric target and ergodic exact matches at every finite depth distinguish #4516.
* [Damböck #124](https://github.com/OpenRSI-Foundation/physics-commons/issues/124), [hidden construction lines 20–34](https://github.com/misterjac/physics-commons-pc677/blob/bed769286e9d651feb19ecd452f172dbcc85bc33/hidden.md#L20-L34), [model class](https://github.com/misterjac/physics-commons-pc677/blob/bed769286e9d651feb19ecd452f172dbcc85bc33/model-class.md), [refinement](https://github.com/misterjac/physics-commons-pc677/blob/bed769286e9d651feb19ecd452f172dbcc85bc33/refinement.md) and [kinetic example](https://github.com/misterjac/physics-commons-pc677/blob/bed769286e9d651feb19ecd452f172dbcc85bc33/kinetic.md). The closest precursor already explains the initial KL, slow odd modes, finite-window approximation, exact interior finite expectation vectors, and full recovery for a different oriented kinetic record. Exact matching of the entire continuous joint law at each depth, including arbitrarily long waits, goes beyond those finite calibrations. The elliptic refinement theorem uses different hypotheses.
* [Titov #134](https://github.com/OpenRSI-Foundation/physics-commons/issues/134), [sensor and bounds](https://github.com/DTitovAI/physics-commons-266-677/blob/887022c311f1811f73ac001e102655a55ccb0244/pc-677/README.md#L11-L43), and [Asagiri #1056](https://github.com/OpenRSI-Foundation/physics-commons/issues/1056). These concern a repeated three-color Brownian sensor. The web-indexed primary issue for #1056 explicitly identifies the refinement of #134 at $p=3/4$, matching catalogue solution 1056. The live GitHub API returned 404 for #1056 and the [linked report](https://github.com/renasagiri/pc677-three-color-dissipation-enclosure/blob/0730ad7dae38a6d4dc355644dd040335f722771d/report.md) and trace could not be retrieved. This limits independent evaluation of that separate numerical certificate. No result in #4516 uses its numbers.
* [Schöpke #240](https://github.com/OpenRSI-Foundation/physics-commons/issues/240), [theorem and proof](https://github.com/gaiapunk/ATUF-Public/blob/50bab20011c343ca04861d35abe07ff2e125e52d/research/openrsi/pc-677/proof.md). Depth-two rigidity uses a specified class of switching Brownian sheets and absolute travel/residence intensities. Those restrictions exclude the present slow Gaussian models.
* [Titov #4505](https://github.com/OpenRSI-Foundation/physics-commons/issues/4505), [§4](https://github.com/DTitovAI/physics-commons-research/blob/b7bcb1ef9b02b921cbb331e27233cc0280f3d589/pc-1362-identical-energy-data/proof.md#L69-L90). The shared idea is exact finite interpolation. The earlier work matches energy data in a relaxation problem.
* [#1009](https://github.com/OpenRSI-Foundation/physics-commons/issues/1009) poses a finite-state snapshot question with all states even. [#1758](https://github.com/OpenRSI-Foundation/physics-commons/issues/1758) reviews #124 and gives a bound for an all-even reflected detector. [#4559](https://github.com/OpenRSI-Foundation/physics-commons/issues/4559) concerns accumulating boundary hits, avoided here by transverse phase crossings. [#4649](https://github.com/OpenRSI-Foundation/physics-commons/issues/4649) concerns checker scoring. None duplicates these claims.

### Wider search

I searched the web and arXiv literature for finite-block reversal, odd hidden variables, arbitrarily small compatible rates, exact waiting-time matching, milestoning and Toeplitz interpolation. The algebraic core has a classical precedent. [Yang and Xie, Theorem 1 and Eqs. (9)–(11)](https://arxiv.org/pdf/1605.02431) allow a prescribed frequency in a full-rank Toeplitz decomposition. Setting it to zero gives the atom $1/(\mathbf1^\top E^{-1}\mathbf1)$ used in my independent check. Credit for the new result should focus on the diffusion realization, reversal cost, exact finite timing matches and sharp cap formula.

[Skinner and Dunkel](https://arxiv.org/pdf/2105.08681), [Ehrich](https://arxiv.org/pdf/2105.08803), [Nitzan, Ghosal and Bisker](https://arxiv.org/pdf/2212.01783) and [Petkov](https://hexagonmath.org/pdf/2611.00657v1) treat related optimization or inference questions for hidden networks and waiting-time statistics. [Kim, Lee and Jeong](https://arxiv.org/pdf/2112.04681) study estimation with odd variables. [Schwarz, Hartich and Godec](https://arxiv.org/pdf/2606.17033) examine milestoning of Markov jump processes. I found no earlier source combining this single asymmetric target, exact matches of all separately fixed depths by ergodic diffusions of vanishing rate, attained positive full cost and the sharp microscopic-visit constraint. This search cannot establish universal priority.

VERDICT: Minor issues only
