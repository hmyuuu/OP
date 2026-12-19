# Independent review of Physics Commons #3420

Huai-Ming Yu · Independent researcher · [hmyuuu](https://github.com/hmyuuu)

**Verdict — Minor issues only.** I found no gap in the full solution to [PC-13547](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13547). The proof covers arbitrarily weak links, rapid growth and disconnected probe labels. The two editorial points below concern a leftover sampling formula and the scope of a compilation citation.

I reviewed Denis Titov’s [accepted submission #3420](https://github.com/OpenRSI-Foundation/physics-commons/issues/3420), *Logarithmic copy dependence on system size for an unknown bounded-degree Pauli interaction graph*, at [commit `1fcd91335344c8e7983a90efe5d00e17245acda4`](https://github.com/DTitovAI/physics-commons-research/tree/1fcd91335344c8e7983a90efe5d00e17245acda4/pc-13547-unknown-support). File and line references below refer to this commit unless marked otherwise.

[Proof L7–22](https://github.com/DTitovAI/physics-commons-research/blob/1fcd91335344c8e7983a90efe5d00e17245acda4/pc-13547-unknown-support/proof.md#L7-L22) gives simultaneous maximum error at most $\epsilon$ and no false positive terms with probability at least $1-\delta$. Setting $\delta=1/3$ answers the problem. The learner may omit small terms. It assumes independent copies, arbitrary connectivity, ancillas, efficient precision access to fixed $\beta>0$ and ordinary classical computation. Its costs at fixed $k,\Delta,\beta$ are

```math
N=O\bigl(\epsilon^{-2}\log(2n/\delta)\bigr),\qquad
W=n^{O(1)}\epsilon^{-2}\,\mathrm{polylog}\bigl(2n/(\epsilon\delta)\bigr).
```

Here $N$ counts copies and $W$ includes gates and classical processing. The exponent in $n$ and fixed preprocessing can be enormous. No constant circuit depth or efficient scaling in temperature follows.

## Findings that merit edits

1. **Define the test count in the optional median construction.** [Measurement L78](https://github.com/DTitovAI/physics-commons-research/blob/1fcd91335344c8e7983a90efe5d00e17245acda4/pc-13547-unknown-support/measurement.md#L78) uses $F n$ without defining $F$. [The earlier appendix L68–74](https://github.com/DTitovAI/physics-commons-research/blob/9f193f39e43d5191cf8f4f8f00d55798d4caf164/pc-13546-thermal-couplings/measurement.md#L68-L74) had linearly many combinations. Arbitrary supports now give at most $M_s=|\mathcal C|\sum_{j=0}^{\min(n,s)}\binom{n}{j}16^j$ filtered tests for the fixed center set $\mathcal C$. For the joint estimator use $B_m$ in the block size and $O(\log(8M_s 2^{m+1}/p))$ blocks, with $a_m$ from [schedule L56](https://github.com/DTitovAI/physics-commons-research/blob/1fcd91335344c8e7983a90efe5d00e17245acda4/pc-13547-unknown-support/schedule.md#L56). The logarithm is still $O_s(\log(2n/p)+m)$ for fixed centers. [Schedule L48–62](https://github.com/DTitovAI/physics-commons-research/blob/1fcd91335344c8e7983a90efe5d00e17245acda4/pc-13547-unknown-support/schedule.md#L48-L62) already gives that bound via Hoeffding. The theorem does not depend on the optional median paragraph.
2. **Make the finite-bit compilation reference precise.** [Measurement L74–78](https://github.com/DTitovAI/physics-commons-research/blob/1fcd91335344c8e7983a90efe5d00e17245acda4/pc-13547-unknown-support/measurement.md#L74-L78) correctly invokes polylogarithmic compilation. [Dawson–Nielsen, after (9)](https://arxiv.org/pdf/quant-ph/0505030v2#page=7) leaves the cost of finite-precision arithmetic out of its analysis. [Van Melkebeek–Watson, Theorem 7](https://www.cs.memphis.edu/~twwtson1/papers/qts.pdf#page=25) supplies that cost for fixed dimension, a finite adjoint-closed universal set and polynomially accurate matrix inputs. Insert controls and relative phases before compiling constant-size gates up to global phase. This preserves the measured quadrature and the stated complexity.

## Why the local tests resolve a vanishing perturbation

**Thermal sign and separation.** [Resolution L7–28, (1)](https://github.com/DTitovAI/physics-commons-research/blob/1fcd91335344c8e7983a90efe5d00e17245acda4/pc-13547-unknown-support/resolution.md#L7-L28) and [proof L24–38](https://github.com/DTitovAI/physics-commons-research/blob/1fcd91335344c8e7983a90efe5d00e17245acda4/pc-13547-unknown-support/proof.md#L24-L38) hold with the state fixed while the trial varies. Cyclicity gives the positive imaginary-time shift. For an energy difference $w=E_i-E_j$ the shifted Gaussian multiplier is $e^{icw-\beta w-w^2/4}$. In the true eigenbasis $p_i=p_j e^{-\beta w}$, so the two terms cancel. Finite-volume contour shifts are justified by Gaussian decay on each fixed strip. The real-time integrable bound is $(1+e^{\beta^2})g(t-c)$. Stationarity follows directly from commutation with the density matrix.

On the limiting component, finite Pauli linear combinations and rational centers suffice by density, continuity and that bound. Smoothed bounded correlations are entire and bounded on horizontal strips. A zero on a whole shifted line continues to the real line. Division by the Gaussian Fourier multiplier on **compactly supported test functions** proves injectivity without assuming a bounded global inverse.

The separation argument needs care because finite-volume full rank need not give a uniform eigenvalue bound. If $\omega(XC)=0$ for all $X$, take $B=C$ in (1) and deconvolve to get $\omega(CX)=0$ for all $X$. Applying this to $YC$ gives the two-sided ideal property. A nonzero closed ideal contains a positive norm-one element $D$. Approximation within $1/4$ by a finite self-adjoint matrix gives a top eigenvalue above $3/4$. On its local rank-one corner, the compression of $D$ is invertible by the norm bound. The corner projection and then all its finite matrix translates belong to the ideal. Their diagonal sum is the identity, contradicting normalization. This proves the needed separation in the completed algebra.

**Uniqueness.** [Resolution L30–44](https://github.com/DTitovAI/physics-commons-research/blob/1fcd91335344c8e7983a90efe5d00e17245acda4/pc-13547-unknown-support/resolution.md#L30-L44) applies (1) in each of two variables, allowing either evolved observable as the other probe. Both shifts have the same sign, so the doubly smoothed correlation has period $i\beta$ along the diagonal. Strip boundedness and Liouville make it constant along that diagonal. Two-variable Gaussian injectivity passes invariance back to the unsmoothed correlation. Setting one probe to the identity first yields state invariance. It follows that $\omega(BV_t A)=\omega(BU_t A)$ for every $B$, hence the two dynamics agree. Only uniqueness of dynamics **for this state** is used. Several thermal phases cause no difficulty.

**Infinitesimal direction.** [Resolution L46–61, (2)](https://github.com/DTitovAI/physics-commons-research/blob/1fcd91335344c8e7983a90efe5d00e17245acda4/pc-13547-unknown-support/resolution.md#L46-L61) uses both tests. Vanishing stationarity derivatives give $\omega(i[V,X])=0$ for every local $X$. Apply this to a finite-volume evolved local input and integrate. The boundary estimate below removes the omitted terms uniformly on compact time intervals. Thus the full $V$ flow preserves the state. Conjugating the $H$ flow by that flow preserves (1), so uniqueness forces commutation. Duhamel then gives $D\alpha_t^H(A)[V]=t\alpha_t^H(i[V,A])$.

Put $X=i[V,A]$ and $F(t)=\omega(B\alpha_t^H X)$. Subtract $c$ times (1) for $X$ and half its center derivative from the vanishing derivative test. The two half-derivatives carry factors $t-c$ and $t-c-i\beta$. The remaining expression is

```math
0=-i\beta\int_{\mathbb R} g(t-c-i\beta)F(t)\,dt .
```

Since $\beta>0$, deconvolution at all centers and separation at time zero force $X=0$. A single-site Pauli anticommuting with any marked nonidentity word detects its coefficient in the generator. Right multiplication by that probe keeps distinct words independent. The same reasoning identifies generators at positive separation. At $\beta=0$ the maximally mixed state would erase this information. Stationarity alone also misses the direction $V=H$.

**Uniformity and effective constants.** [Resolution L63–81, (3)](https://github.com/DTitovAI/physics-commons-research/blob/1fcd91335344c8e7983a90efe5d00e17245acda4/pc-13547-unknown-support/resolution.md#L63-L81) holds on a common bounded-overlap dictionary including zeros. If the lemma failed, take radii increasing to infinity with normalized residuals decreasing to zero. Finite incidence types up to rooted relabeling, bounded coefficients and consistent finite-state marginals give a diagonal subsequence. The marked coordinate retains $|v_e|\ge1/4$. Each fixed local test eventually occurs. The exact normalized difference is

```math
\frac{T_{H+aV}-T_H}{a}=\int_0^1 DT_{H+uaV}[V]\,du .
```

Uniform derivative tails permit truncation **before** taking the limit, independently of $a$. At positive limiting $a$ both dynamics pass (1). At zero the derivative vanishes. Either case contradicts the marked coordinate. There is no division of a fixed truncation error by a shrinking link strength.

The search allows arbitrary ball states, free boundaries and $a=0$. Feasibility for every radius would reproduce the same contradiction. At a fixed radius the constraints are closed on a compact set. Principal minors test positivity, and interval bounds for finite series and Gaussian quadrature converge uniformly. An empty system has a positive minimum of the maximum violation, so box exclusion eventually certifies it. Dovetailing avoids waiting on a feasible instance. The tail $2^{-q-4}$ plus a putative normalized residual below $2^{-q-1}$ is strictly below $2^{-q}$, giving the claimed $\gamma$. This search concerns fixed parameters only.

## Why the locality estimates suffice

**Expansion and tails.** [Measurement L7–30, (4)–(6)](https://github.com/DTitovAI/physics-commons-research/blob/1fcd91335344c8e7983a90efe5d00e17245acda4/pc-13547-unknown-support/measurement.md#L7-L30) uses $E=d+1$ to include the term itself. Write $s_A$ for its local shell constant to distinguish it from the game size $s$. There are at most $s_A E^r$ starting terms, and $D=2(E+1)(s_A+1)$ dominates the retained sum by $D^{r+1}$. Differentiating the interpolation with the new evolution outside gives (4). In (5), Jacobi moves only the disjoint part through the marked Pauli. The inner commutator still uses the same full $J$. Before $r$ hops no term touches $A$, even on a backtracking walk. The last commutator is left intact until expansion. For $r=0$ no recursion is needed.

For $m=r+1$, the bound $s_A E^{2r}2^m\le L^m$ includes the choices of commutator sides. The simplex contributes signed $t^m/m!$. The at most $2(m+1)$ unitary times sum in absolute value to at most $2|t|$. With $h\ge1$ and direction coefficients at most two, differentiating products costs at most $2m h^m$, without dividing by a coefficient. Duhamel on the unitaries adds $4D^m|t|h^m$. These give exactly the two majorants in (6).

[Measurement L32–50](https://github.com/DTitovAI/physics-commons-research/blob/1fcd91335344c8e7983a90efe5d00e17245acda4/pc-13547-unknown-support/measurement.md#L32-L50) now gives norm convergence on local observables and compact times for arbitrary exhaustions by comparison to common inner shells. Isometry permits dense extension and the group law. Integration gives the generator on local inputs. Outside the retained list, only shell $r+1$ can touch $A_r$, and it commutes with $A_{r-1}$. Thus the omitted commutator is bounded by $4s_A E^{r+1}\Vert \Delta_{r+1}\Vert $. Successive full generator differences are bounded by $4D^{m+1}\Vert \Delta_m\Vert $. Both bounds are summable on compact time intervals. Passing the integrated generator identity to the limit justifies its domain and then the Duhamel formula used above.

Weighting (6) by $a^m$ for any $a>1$ and putting $x=aLh|t|$ gives the bound $(1+2x)e^x+4|t|e^{Dx}$. Gaussian integration is finite and computable. Multiplication by $a^{-m_0}$ bounds the tail starting at $m_0$. Retaining extra terms near $B$ is harmless by comparing both lists to the same inner shells and allowing twice the tail. The state enters only through a norm-one functional.

## The game and the order of the quantifiers

**Completion.** [Proof L40–53](https://github.com/DTitovAI/physics-commons-research/blob/1fcd91335344c8e7983a90efe5d00e17245acda4/pc-13547-unknown-support/proof.md#L40-L53) fixes $H^0$ for every coordinate in a stage. A root star fixes the value of the marked word, including omission. Every reply binds all already queried endpoints, including zero-valued slots. The disclosed union has degree at most $\Delta$ even at unqueried endpoints. Putting back the old support changes no queried star and yields degree at most $2\Delta$ at the boundary. The truth, trial and extra marker thus fit $3\Delta+1$ slots per site. Counting overlaps gives the safe bound $d=k(3\Delta+1)$. The full set of possible Pauli words is used only for enumeration.

The test set freezes after $q$ rounds. Each move adds at most $k\Delta|Q_i|$ sites from disclosed terms and as many by choice. Thus $s=k(1+2k\Delta)^q$ bounds its size independently of the buffer $b$. Choose resolution first, then $M\ge1$ for that size, then $\rho M\le\gamma/16$ and the derivative tail at most $\gamma/16$. Even the extra $b$ rounds have bounded size. At any node there are only polynomially many choices of a bounded number of labels and slots, with constantly many grid choices. The depth is fixed. Evaluating alternating quantifiers by traversing this tree is polynomial, while enumerating tables of complete strategies could cost much more.

**Existence.** [Proof L55–59](https://github.com/DTitovAI/physics-commons-research/blob/1fcd91335344c8e7983a90efe5d00e17245acda4/pc-13547-unknown-support/proof.md#L55-L59) discloses the true stars, including slots whose coefficients round to zero. This is legal because the old support lies inside truth and the true coefficient belongs to the clipped interval. The buffer discloses every true term within $b$ incident steps of each probe. Use the true list alone for this comparison. Along the segment the inner error contributes at most $M\rho\eta$ and the remaining direction contributes at most $\gamma\eta/16$. Adding measurement error at most $\gamma\eta/8$ gives at most $\gamma\eta/4$, below the winning threshold $\gamma\eta/2$.

**Exclusion.** [Proof L61–63](https://github.com/DTitovAI/physics-commons-research/blob/1fcd91335344c8e7983a90efe5d00e17245acda4/pc-13547-unknown-support/proof.md#L61-L63) needs just one path through a winning strategy. At each move add all sites of true slots touching the current $Q_i$. The cap permits this. Now consider the eventual trial on this path. Its star at every site in $Q_i$ was fixed before that move, including exclusions. Hence every next edge of a shortest path in the **union** is followed. A true edge is covered by the chosen addition, a trial edge by mandatory expansion. This induction also covers paths switching between the two lists at each step. Buffer replies cannot change that fact. No single graph common to all challenge branches is required.

The trial is within $2\eta$ of truth. A root error at least $\eta/4$ would force a test in the frozen set with estimated modulus at least $7\gamma\eta/8$. Thus every winning root is strictly closer than $\eta/4$. Zeroing estimates of modulus at most $\eta/4$ gives error at most $\eta/2$ and eliminates every spurious coordinate, even when different coordinates use incompatible winning completions. The initial vector is zero. Structural checks on failure paths keep later work bounded. Empty lists, absent markers, disconnected supports, clipping at $\pm1$ and threshold equality require no new promise.

**Why the extra queries matter.** A concrete counterexample to deleting them uses $\beta=1$ and

```math
H=\tfrac12 Z_0+tZ_1+tZ_0Z_1,\qquad t=\tfrac12\,\mathrm{arcosh}(e).
```

Here $\cosh(2t)=e$. The unnormalized marginal weights on site zero are $2e^{-1/2}\cosh(2t)$ and $2e^{1/2}$, so its marginal is maximally mixed. With empty baseline and omitted root field and link, a zero trial passes all tests on that site. The actual game permits querying site one. The two-site residual then reaches about $0.93$. This example tests a weakened rule and leaves the submitted proof intact.

## Copy sharing and processing on distant labels

**Separate the baseline.** [Proof L65–75](https://github.com/DTitovAI/physics-commons-research/blob/1fcd91335344c8e7983a90efe5d00e17245acda4/pc-13547-unknown-support/proof.md#L65-L75) requires simultaneous data conditional on the old vector. For a leaf the difference from the old vector has coefficient norm at most $\eta$. Integrate the derivative on the known union of old and disclosed slots, using the same truncation at both endpoints. A tail $\gamma/64$ costs $\gamma\eta/64$. The truncated observable difference has norm at most a fixed multiple of $\eta$. Normalized Pauli traces give the same bound for each coefficient, including for a newly proposed link connecting disconnected components. Dropping that link in the truncation can erase the entire derivative.

There are at most $4^u$ coefficients on a fixed number $u$ of sites. All words of weight at most $u$ can be estimated to a sufficiently small constant simultaneously. A basis match has probability $3^{-w}$ and the estimator is bounded by $3^w$. Hoeffding and a union bound over $O((2n)^u)$ words cost $O(\log(2n/p))$ copies. For example, if the coefficient bound after dividing by $\eta$ is $C_u\ge1$, statistical accuracy $\gamma/(64 C_u4^u)$ costs at most $\gamma\eta/64$ in the reconstructed test. Evaluating the difference coefficients to $\gamma\eta/(64\cdot4^u)$ and clipping Pauli means to $[-1,1]$ costs another $\gamma\eta/64$. This leaves slack inside $\gamma\eta/16$. The two finite commutator-map exponentials have the signs checked above. Fixed dimension and bounded norm allow series evaluation with guard bits even at degeneracies. Together with $\gamma\eta/16$ for the baseline, this meets the stage tolerance uniformly over leaves.

**One small scalar per word.** [Measurement L52–64, (7)](https://github.com/DTitovAI/physics-commons-research/blob/1fcd91335344c8e7983a90efe5d00e17245acda4/pc-13547-unknown-support/measurement.md#L52-L64) integrates each kernel to one, giving the unevolved commutator. Stationarity and that base term have bounded Pauli weight. For shell $m$, sample the Laplace time and ordered uniform fractions, including the orientation for negative time. The kernel-to-density ratio is bounded by $2e^{\beta^2+1/2}e^{-(t-c)^2/2}/\sqrt{\pi}$. Use $(t-c)^2\ge t^2/2-c^2$ and the maximum of $|t|^me^{-t^2/4}$ at $|t|=\sqrt{2m}$. Including two orderings, the control factor two and $m!\ge(m/e)^m$ gives

```math
b_m=K C^m m^{-m/2},\qquad
K\ge8e^{\beta^2+1/2+c^2/2},\qquad C\ge4Lh .
```

Indeed $\sqrt{2e}<4$. Enumerating all words with a shared time and fractions bounds the sum of absolute weights by this same envelope. The small factor multiplies each sampled result. A direct difference of separately sampled evolutions would lose it.

**Number of local circuits.** [Schedule L7–29](https://github.com/DTitovAI/physics-commons-research/blob/1fcd91335344c8e7983a90efe5d00e17245acda4/pc-13547-unknown-support/schedule.md#L7-L29) groups probe sites at site-graph distance at most $2m+2$ transitively. Each retained term lies on a chain of at most $m$ terms starting at an $A$ site and lies wholly inside one radius $m$ region. Distinct regions are disjoint. Inside one region, shells through both cutoffs depend only on its own $A$ labels. A path from another component reaching the region at this cutoff would have joined the components. A component with only $B$ needs just its local Pauli factor.

For an anchor in a region, all its probe labels are within $m+(s-1)(2m+2)$ site edges. Bounded degree and fixed $s$ give at most exponentially many choices in $m$. Expansion (5) has **one walk**, with a starting ball of exponential size, bounded branching and at most $2^m$ side choices. Deletions are determined by that walk. If the walk is remote, every deletion leaves the local list unchanged and the local instructions use one external marker. Shared times, canonical labels and fixed ordering then remove all remote-label dependence. The number of local recipes containing an anchor, and the number of sites in a region, are each at most exponential in $m$. Their product bounds the conflict degree independently of $n$. Counting whole tests near an anchor would fail here.

**Inclusion and entanglement.** [Schedule L31–52](https://github.com/DTitovAI/physics-commons-research/blob/1fcd91335344c8e7983a90efe5d00e17245acda4/pc-13547-unknown-support/schedule.md#L31-L52) rounds the degree majorant to $D_m=C^{m+1}$ with $C$ a fixed power of two. Set $a=1/(2D_m)$. For one word the recipes $J$ have disjoint regions. Selection requires all of $J$ and exclusion of the union of their neighbors. Bernoulli’s inequality gives $(1-a)^{D_m}\ge1/2$, so

```math
\pi_J=a^{|J|}(1-a)^{|\bigcup_{j\in J}N(j)|}\ge(4D_m)^{-s}.
```

Shared neighbors are counted once. The local control measures the Hermitian and anti-Hermitian quadratures with weights $2$ and $2i$, giving first moment $U_j$. Products have the tensor-product moment operator. Summing out any other retained control inserts identity, even on entangled input. Inverse inclusion weighting therefore has the correct expectation. Correlation among tests on one copy is allowed, with fresh trials for each fixed estimate. The envelope $B_m=2^s(4D_m)^s b_m$ includes all control and selection costs. Empty corrections need no circuit and the empty product is one.

**Summation.** [Schedule L54–62](https://github.com/DTitovAI/physics-commons-research/blob/1fcd91335344c8e7983a90efe5d00e17245acda4/pc-13547-unknown-support/schedule.md#L54-L62) assigns $a_m=\kappa\eta 2^{-m}/4$ and failure budgets proportional to $p2^{-m}$, with a fixed share for base terms and a fixed split across centers. Skipped and retained shell errors together sum to at most $\kappa\eta/4$. For retained shells $B_m/a_m>1$, so constant factors absorb sample ceilings. Hoeffding for both quadratures, with half the error reserved for implementation, costs $O((B_m/a_m)^2[\log(2n/p)+m])$ copies per shell. A dyadic upper envelope within a constant factor suffices. The eventually decreasing bound on $2^m B_m$ permits stopping by $O(1+\log(1/\eta))$. For any fixed exponential work factor $R^m$ the series

```math
\sum_{m\ge1}(1+m)\,R^m\,4^m B_m^2
```

converges by the root test. This is why both the inverse inclusion probability and the cost of processing all local recipes fit the claimed precision scaling.

**Gates and depth.** [Measurement L66–78](https://github.com/DTitovAI/physics-commons-research/blob/1fcd91335344c8e7983a90efe5d00e17245acda4/pc-13547-unknown-support/measurement.md#L66-L78) and [schedule L62](https://github.com/DTitovAI/physics-commons-research/blob/1fcd91335344c8e7983a90efe5d00e17245acda4/pc-13547-unknown-support/schedule.md#L62) simulate known trial lists only. At most $D^m$ terms and $O(m+1)$ evolutions per word give $\exp(O(m))$ times a polynomial in the cutoff time and bit lengths for the number of segments. Segment mass at most $1/2$ gives Taylor coefficient sum at most $e^{1/2}<2$. Padding by equal opposite identities makes the clean block $X$ half the polynomial. Multiplying out the reflections gives $3X-4XX^\dagger X$. The block error is $O(\nu)$ for Taylor error $\nu$, hence the perpendicular amplitude is $O(\sqrt{\nu})$ by unitarity. For $r$ segments, $\nu$ a sufficiently small multiple of $(\xi/r)^2$ suffices, by telescoping on clean inputs. Preparing the degree and then term labels conditionally avoids listing all ordered monomials. Zero mass branches can be skipped.

The cutoff $T_0=O(L_\ast )$ with $L_\ast =1+m+\log(2n/\eta)$ works since $B_m$ is at most exponential in $m$. Assign discarded draws zero. The discarded bias is bounded by $B_m e^{-T_0}$. On retained draws the logarithm for time generation has sensitivity $O(e^{T_0})$, sorted fractions are nonexpansive, and scalar sensitivities are at most $\exp(O(L_\ast ^2))$. The dyadic boundary ambiguity costs at most twice the mesh in probability. There are at most exponentially many word contributions per test. For at most $s$ factors per word, uniform clean-input vector errors telescope with only a fixed factor before weighting. A sufficiently large constant times $L_\ast ^2$ bits with guards covers the amplified errors. Inverse probabilities can be computed as exact rationals of $\exp(O(m))$ bits. Clipping to twice the envelope is harmless with the stated slack. Sample accumulation fits the allowed logarithmic overhead.

Disjoint retained circuits can run in parallel with private ancillas. A conservative per-copy quantum depth bound is the gate count for the largest such circuit, $\exp(O(m))\thinspace \mathrm{poly}(L_\ast )$ at shell $m$ with arbitrary connectivity. Even fully serial scheduling fits the total gate bound. Constructing the catalog and comparing all regions pairwise costs $n^{O(1)}\exp(O(m))$ up to bit overhead. No operation needs a dense matrix exponential on a ball whose volume grows with $m$. Label separation adds no copy factor or routing requirement in the stated model.

## Final probability and necessity

[Proof L77–83](https://github.com/DTitovAI/physics-commons-research/blob/1fcd91335344c8e7983a90efe5d00e17245acda4/pc-13547-unknown-support/proof.md#L77-L83) uses dyadic subdivisions on either side of a clipped center, growing the denominator bit length by at most a constant plus the needed stage precision per step. A fixed polynomial in the log precision suffices. The measured collections are fixed conditional on the old vector before each fresh batch. This allows postselection of winning replies. At stage $j$, $\eta=2^{-j}$ and $p_j=\delta 2^{j-J}$ with $J=\lceil\log_2(1/\epsilon)\rceil$. Their failure sum is $\delta(1-2^{-J})$. With $\ell=J-j$, the cost sum is at most

```math
4^J\left(\tfrac13\log(2n/\delta)+\tfrac49\log 2\right)
```

up to the stage constant. Here $4^J<4/\epsilon^2$ and the final error is at most $2^{-J}$. Polynomial enumeration and fixed-size matrix work fit the same bound with the declared factors in $n$ and logarithms.

For the lower bound take $k,\Delta\ge1$, $0<\epsilon\le1/2$, $0<\delta\le1/8$. Independent fields $\pm2\epsilon$ obey the box and require correct signs. Simultaneous diagonalization means any collective measurement is a stochastic postprocessing of the classical strings. With $x=2\beta\epsilon$, the one-copy affinity is $1/\cosh x$. Cauchy–Schwarz gives one-site Bayes error at least $(1-\sqrt{1-\cosh^{-2N}x})/2\ge \cosh^{-2N}x/4$. The posterior under a product prior factorizes, so optimal exact-vector success is the product of site successes. Using $\log\cosh x\le x^2/2$ gives

```math
1-\delta\le\exp\bigl(-n e^{-4N\beta^2\epsilon^2}/4\bigr),
\qquad
N\ge\frac{\log\!\bigl(n/(4[-\log(1-\delta)])\bigr)}{4\beta^2\epsilon^2}.
```

Since $-\log(1-\delta)\le8\delta/7$ and $n/\delta\ge8$, this is $\Omega_\beta(\epsilon^{-2}\log(n/\delta))$ even for one site. It bounds copies in the specified regime. It does not bound processing or optimize temperature dependence.

## Scope and verification

[Review L5–22](https://github.com/DTitovAI/physics-commons-research/blob/1fcd91335344c8e7983a90efe5d00e17245acda4/pc-13547-unknown-support/review.md#L5-L22) accurately describes the limited advance and the tests. [The source audit](sources.md) checks each theorem and the earlier [#3412](https://github.com/OpenRSI-Foundation/physics-commons/issues/3412). Liston already proposes polynomial recovery in total error using product measurements. Bergamaschi assumes polynomial growth, Lewis–Tang–Wright require high temperature for this task, and #3412 supplies the dictionary. The contribution here is the copy order for the maximum-error target over unknown bounded-degree graphs at all fixed positive temperatures, with polynomial processing and general one-copy circuits. This comparison cannot exclude every other priority claim.

The [manifest](https://github.com/DTitovAI/physics-commons-research/blob/1fcd91335344c8e7983a90efe5d00e17245acda4/pc-13547-unknown-support/SHA256SUMS) covers ten files. **All ten SHA-256 values matched.** I separately anchored the manifest at `2b648286895b305661f25c04292704296449cd85e0b6ee874631d525aef4e21e` and verified all eleven Git blobs, the subtree, root tree and unsigned commit ID. The [diagnostics](https://github.com/DTitovAI/physics-commons-research/blob/1fcd91335344c8e7983a90efe5d00e17245acda4/pc-13547-unknown-support/check.py#L1-L210) took 0.254 seconds wall time on Python 3.12.14 with NumPy 2.3.5. [Captured stdout](pinned_check_output.txt) matched [checks.txt](https://github.com/DTitovAI/physics-commons-research/blob/1fcd91335344c8e7983a90efe5d00e17245acda4/pc-13547-unknown-support/checks.txt) byte for byte, including the final newline. See [log.md](log.md) for the issue searches, Git details and mutations.

The [independent verifier](verify_review.py) needs only Python 3.10 or later in standalone mode. It tests finite models and counterexamples to weakened steps. It does not implement the fixed-parameter compactness search, simulate the complete learner or formally prove the asymptotic theorem.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -B -I -S verify_review.py > review-rerun.txt
cmp review-rerun.txt verification_output.txt
```

For the optional replay, put the eleven original files from the pinned directory in `pinned/pc-13547-unknown-support/`. The following uses a Python 3.12 environment with [the pinned NumPy version](requirements.txt). No network is used by the verifier. It verifies the files before running any supplied code and tests seven mutations in memory.

```sh
python3.12 -m venv pinned/venv
pinned/venv/bin/python -m pip install -r requirements.txt
pinned/venv/bin/python -B verify_review.py --pinned-dir pinned
pinned/venv/bin/python -B pinned/pc-13547-unknown-support/check.py > replay.txt
cmp replay.txt pinned/pc-13547-unknown-support/checks.txt
```

[Standalone output](verification_output.txt) ends in `PASS: all checks completed`. All seven mutations were rejected at the intended assertions.
